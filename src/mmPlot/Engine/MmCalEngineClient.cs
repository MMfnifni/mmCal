using System.Collections.Concurrent;
using System.Diagnostics;
using System.Reflection;
using System.Security.Cryptography;
using System.IO;
using mmPlot.Diagnostics;
using mmPlot.Model;

namespace mmPlot.Engine;

internal sealed class MmCalEngineClient : IAsyncDisposable
{
    private const string EngineResourceName = "mmPlot.Engine.mmCal.Engine.exe";

    private readonly ConcurrentDictionary<ulong, TaskCompletionSource<McepFrame>> _pending = new();
    private readonly ConcurrentDictionary<ulong, RequestTrace> _requestTraces = new();
    private readonly SessionEventLog _eventLog;
    private readonly long _documentId;
    private int? _lastProcessId;
    private readonly SemaphoreSlim _writeLock = new(1, 1);
    private readonly SemaphoreSlim _operationLock = new(1, 1);
    private readonly SemaphoreSlim _lifecycleLock = new(1, 1);
    private readonly CancellationTokenSource _shutdown = new();
    private Process? _process;
    private Stream? _readStream;
    private Stream? _writeStream;
    private Task? _readLoop;
    private Task? _errorLoop;
    private CancellationTokenSource? _processLifetime;
    private long _nextRequestId;
    private bool _disposed;

    public EngineHello? Hello { get; private set; }
    public long DocumentId => _documentId;
    public int? ProcessId => _process is { HasExited: false } process ? process.Id : _lastProcessId;
    public event Action<string>? Diagnostic;

    public MmCalEngineClient(SessionEventLog eventLog, long documentId)
    {
        _eventLog = eventLog;
        _documentId = documentId;
    }

    private void Log(string category, string message)
    {
        var pid = ProcessId?.ToString() ?? "-";
        _eventLog.Write(category, $"[doc={_documentId} engine={pid}] {message}");
    }

    public async Task StartAsync(CancellationToken cancellationToken = default)
    {
        ObjectDisposedException.ThrowIf(_disposed, this);
        await _lifecycleLock.WaitAsync(cancellationToken).ConfigureAwait(false);
        try
        {
            ObjectDisposedException.ThrowIf(_disposed, this);
            if (_process is not null)
                return;
            await StartProcessAsync(cancellationToken).ConfigureAwait(false);
        }
        finally
        {
            _lifecycleLock.Release();
        }
    }

    public async Task ForceRestartAsync(CancellationToken cancellationToken = default)
    {
        ObjectDisposedException.ThrowIf(_disposed, this);
        await _lifecycleLock.WaitAsync(cancellationToken).ConfigureAwait(false);
        try
        {
            ObjectDisposedException.ThrowIf(_disposed, this);
            await StopProcessAsync(
                new IOException("mmCal.Engine was forcibly restarted.")).ConfigureAwait(false);
            await StartProcessAsync(cancellationToken).ConfigureAwait(false);
        }
        finally
        {
            _lifecycleLock.Release();
        }
    }

    private async Task StartProcessAsync(CancellationToken cancellationToken)
    {
        using var startup = CancellationTokenSource.CreateLinkedTokenSource(cancellationToken, _shutdown.Token);
        var enginePath = await ResolveEnginePathAsync(startup.Token).ConfigureAwait(false);
        startup.Token.ThrowIfCancellationRequested();
        var process = new Process
        {
            StartInfo = new ProcessStartInfo
            {
                FileName = enginePath,
                Arguments = "--stdio",
                UseShellExecute = false,
                RedirectStandardInput = true,
                RedirectStandardOutput = true,
                RedirectStandardError = true,
                CreateNoWindow = true,
                WorkingDirectory = Path.GetDirectoryName(enginePath)!
            },
            EnableRaisingEvents = true
        };

        if (!process.Start())
            throw new InvalidOperationException("Failed to start mmCal.Engine.");

        _lastProcessId = process.Id;
        Log("ENGINE", $"mmCal.Engine process started; pid={process.Id}");
        var lifetime = new CancellationTokenSource();
        var readStream = process.StandardOutput.BaseStream;
        var writeStream = process.StandardInput.BaseStream;
        _process = process;
        _readStream = readStream;
        _writeStream = writeStream;
        _processLifetime = lifetime;
        _readLoop = ReadLoopAsync(readStream, lifetime.Token);
        _errorLoop = ErrorLoopAsync(process, lifetime.Token);

        try
        {
            startup.CancelAfter(TimeSpan.FromSeconds(10));
            var frame = await RequestAsync(McepMessageType.Hello, [], startup.Token).ConfigureAwait(false);
            RequireType(frame, McepMessageType.HelloResult);
            Hello = McepProtocol.DecodeHello(frame.Payload);
        }
        catch (Exception exception)
        {
            await StopProcessAsync(
                new IOException("mmCal.Engine failed during startup.")).ConfigureAwait(false);
            if (exception is OperationCanceledException && !cancellationToken.IsCancellationRequested
                && !_shutdown.IsCancellationRequested)
                throw new TimeoutException("mmCal.Engine did not respond to Hello within 10 seconds.", exception);
            throw;
        }
    }

    public async Task<PlotScene> BuildPlotAsync(
        ulong objectId,
        string expression,
        string variable,
        double xMinimum,
        double xMaximum,
        double yMinimum,
        double yMaximum,
        double viewportWidthMm,
        double viewportHeightMm,
        ushort plotPoints = 100,
        byte angleUnit = 0,
        CancellationToken cancellationToken = default)
    {
        await _operationLock.WaitAsync(cancellationToken).ConfigureAwait(false);
        try
        {
            var payload = McepProtocol.BuildPlotPayload(
                objectId, expression, variable,
                xMinimum, xMaximum, yMinimum, yMaximum,
                viewportWidthMm, viewportHeightMm,
                plotPoints, angleUnit);

            var request = await SendRequestAsync(
                McepMessageType.BuildPlot, payload, cancellationToken).ConfigureAwait(false);
            McepFrame frame;
            try
            {
                frame = await request.Completion.WaitAsync(cancellationToken).ConfigureAwait(false);
            }
            catch (OperationCanceledException) when (cancellationToken.IsCancellationRequested)
            {
                // managed側の待機だけを取り消すと，native workerが計算中のまま残ってしまう。
                // Engineへ実計算の取消しを要求し，対象requestが終端responseへ到達してから
                // 次のBuildPlotを送る。
                await CancelAndDrainAsync(request.RequestId, request.Completion).ConfigureAwait(false);
                throw;
            }

            if (frame.Type == McepMessageType.Error)
                throw new McepException(McepProtocol.DecodeError(frame.Payload));
            RequireType(frame, McepMessageType.PlotResult);
            return McepProtocol.DecodePlotResult(frame.Payload);
        }
        finally
        {
            _operationLock.Release();
        }
    }

    public async Task<PlotScene> BuildParametricPlotAsync(
        ulong objectId,
        string xExpression,
        string yExpression,
        string parameter,
        string lower,
        string upper,
        double xMinimum,
        double xMaximum,
        double yMinimum,
        double yMaximum,
        double viewportWidthMm,
        double viewportHeightMm,
        ushort plotPoints = 100,
        byte angleUnit = 0,
        CancellationToken cancellationToken = default)
    {
        await _operationLock.WaitAsync(cancellationToken).ConfigureAwait(false);
        try
        {
            var payload = McepProtocol.BuildParametricPlotPayload(
                objectId, xExpression, yExpression, parameter, lower, upper,
                xMinimum, xMaximum, yMinimum, yMaximum,
                viewportWidthMm, viewportHeightMm,
                plotPoints, angleUnit);

            var request = await SendRequestAsync(
                McepMessageType.BuildParametricPlot, payload, cancellationToken).ConfigureAwait(false);
            McepFrame frame;
            try
            {
                frame = await request.Completion.WaitAsync(cancellationToken).ConfigureAwait(false);
            }
            catch (OperationCanceledException) when (cancellationToken.IsCancellationRequested)
            {
                await CancelAndDrainAsync(request.RequestId, request.Completion).ConfigureAwait(false);
                throw;
            }

            if (frame.Type == McepMessageType.Error)
                throw new McepException(McepProtocol.DecodeError(frame.Payload));
            RequireType(frame, McepMessageType.PlotResult);
            return McepProtocol.DecodePlotResult(frame.Payload);
        }
        finally
        {
            _operationLock.Release();
        }
    }

    public async Task<string> NormalizeExpressionAsync(
        string expression,
        CancellationToken cancellationToken = default)
    {
        await _operationLock.WaitAsync(cancellationToken).ConfigureAwait(false);
        try
        {
            var frame = await RequestAsync(
                McepMessageType.NormalizeExpression,
                McepProtocol.NormalizeExpressionPayload(expression),
                cancellationToken).ConfigureAwait(false);
            RequireType(frame, McepMessageType.NormalizeExpressionResult);
            return McepProtocol.DecodeNormalizeExpressionResult(frame.Payload);
        }
        finally
        {
            _operationLock.Release();
        }
    }

    public async Task<GraphicsExportResult> ExportGraphicsAsync(
        GraphicsExportRequest request,
        CancellationToken cancellationToken = default)
    {
        await _operationLock.WaitAsync(cancellationToken).ConfigureAwait(false);
        try
        {
            var payload = McepProtocol.ExportGraphicsPayload(request);
            var pending = await SendRequestAsync(
                McepMessageType.ExportGraphics, payload, cancellationToken).ConfigureAwait(false);
            McepFrame frame;
            try
            {
                frame = await pending.Completion.WaitAsync(cancellationToken).ConfigureAwait(false);
            }
            catch (OperationCanceledException) when (cancellationToken.IsCancellationRequested)
            {
                await CancelAndDrainAsync(pending.RequestId, pending.Completion).ConfigureAwait(false);
                throw;
            }

            if (frame.Type == McepMessageType.Error)
                throw new McepException(McepProtocol.DecodeError(frame.Payload));
            RequireType(frame, McepMessageType.ExportGraphicsResult);
            return McepProtocol.DecodeGraphicsExportResult(frame.Payload);
        }
        finally
        {
            _operationLock.Release();
        }
    }

    public Task<GeometryMutationResult> ClearGeometryAsync(
        CancellationToken cancellationToken = default) =>
        MutateGeometryAsync(McepProtocol.GeometryClearPayload(), cancellationToken);

    public Task<GeometryMutationResult> AddFreePointAsync(
        ulong objectId,
        string xSource,
        string ySource,
        CancellationToken cancellationToken = default) =>
        MutateGeometryAsync(
            McepProtocol.GeometryFreePointPayload(
                GeometryMutationOperation.AddFreePoint, objectId, xSource, ySource),
            cancellationToken);

    public Task<GeometryMutationResult> UpdateFreePointAsync(
        ulong objectId,
        string xSource,
        string ySource,
        CancellationToken cancellationToken = default) =>
        MutateGeometryAsync(
            McepProtocol.GeometryFreePointPayload(
                GeometryMutationOperation.UpdateFreePoint, objectId, xSource, ySource),
            cancellationToken);

    public Task<GeometryMutationResult> AddMidpointAsync(
        ulong objectId,
        ulong firstPointId,
        ulong secondPointId,
        CancellationToken cancellationToken = default) =>
        MutateGeometryAsync(
            McepProtocol.GeometryBinaryObjectPayload(
                GeometryMutationOperation.AddMidpoint, objectId, firstPointId, secondPointId),
            cancellationToken);

    public Task<GeometryMutationResult> AddSegmentAsync(
        ulong objectId,
        ulong startPointId,
        ulong endPointId,
        CancellationToken cancellationToken = default) =>
        MutateGeometryAsync(
            McepProtocol.GeometryBinaryObjectPayload(
                GeometryMutationOperation.AddSegment, objectId, startPointId, endPointId),
            cancellationToken);

    public Task<GeometryMutationResult> AddLineAsync(
        ulong objectId,
        ulong firstPointId,
        ulong secondPointId,
        CancellationToken cancellationToken = default) =>
        MutateGeometryAsync(
            McepProtocol.GeometryBinaryObjectPayload(
                GeometryMutationOperation.AddLine, objectId, firstPointId, secondPointId),
            cancellationToken);

    public Task<GeometryMutationResult> AddExplicitLineAsync(
        ulong objectId,
        GeometryPointValue first,
        GeometryPointValue second,
        CancellationToken cancellationToken = default) =>
        MutateGeometryAsync(
            McepProtocol.GeometryExplicitLinePayload(objectId, first, second),
            cancellationToken);

    public Task<GeometryMutationResult> AddCircleByCenterRadiusAsync(
        ulong objectId,
        ulong centerPointId,
        string radiusSource,
        CancellationToken cancellationToken = default) =>
        MutateGeometryAsync(
            McepProtocol.GeometryCircleRadiusPayload(
                GeometryMutationOperation.AddCircleCenterRadius, objectId, centerPointId, radiusSource),
            cancellationToken);

    public Task<GeometryMutationResult> AddCircleByCenterPointAsync(
        ulong objectId,
        ulong centerPointId,
        ulong pointId,
        CancellationToken cancellationToken = default) =>
        MutateGeometryAsync(
            McepProtocol.GeometryBinaryObjectPayload(
                GeometryMutationOperation.AddCircleCenterPoint,
                objectId,
                centerPointId,
                pointId),
            cancellationToken);

    public Task<GeometryMutationResult> UpdateMidpointAsync(
        ulong objectId,
        ulong firstPointId,
        ulong secondPointId,
        CancellationToken cancellationToken = default) =>
        MutateGeometryAsync(
            McepProtocol.GeometryBinaryObjectPayload(
                GeometryMutationOperation.UpdateMidpoint, objectId, firstPointId, secondPointId),
            cancellationToken);

    public Task<GeometryMutationResult> UpdateSegmentAsync(
        ulong objectId,
        ulong startPointId,
        ulong endPointId,
        CancellationToken cancellationToken = default) =>
        MutateGeometryAsync(
            McepProtocol.GeometryBinaryObjectPayload(
                GeometryMutationOperation.UpdateSegment, objectId, startPointId, endPointId),
            cancellationToken);

    public Task<GeometryMutationResult> UpdateLineAsync(
        ulong objectId,
        ulong firstPointId,
        ulong secondPointId,
        CancellationToken cancellationToken = default) =>
        MutateGeometryAsync(
            McepProtocol.GeometryBinaryObjectPayload(
                GeometryMutationOperation.UpdateLine, objectId, firstPointId, secondPointId),
            cancellationToken);

    public Task<GeometryMutationResult> UpdateCircleByCenterRadiusAsync(
        ulong objectId,
        ulong centerPointId,
        string radiusSource,
        CancellationToken cancellationToken = default) =>
        MutateGeometryAsync(
            McepProtocol.GeometryCircleRadiusPayload(
                GeometryMutationOperation.UpdateCircleCenterRadius, objectId, centerPointId, radiusSource),
            cancellationToken);

    public Task<GeometryMutationResult> UpdateCircleByCenterPointAsync(
        ulong objectId,
        ulong centerPointId,
        ulong pointId,
        CancellationToken cancellationToken = default) =>
        MutateGeometryAsync(
            McepProtocol.GeometryBinaryObjectPayload(
                GeometryMutationOperation.UpdateCircleCenterPoint, objectId, centerPointId, pointId),
            cancellationToken);

    public Task<GeometryMutationResult> EraseGeometryCascadeAsync(
        ulong objectId,
        CancellationToken cancellationToken = default) =>
        MutateGeometryAsync(McepProtocol.GeometryErasePayload(objectId), cancellationToken);

    public Task<GeometryQueryResult> QueryIntersectionsAsync(
        ulong firstObjectId,
        ulong secondObjectId,
        CancellationToken cancellationToken = default) =>
        QueryGeometryAsync(
            McepProtocol.GeometryQueryPayload(
                GeometryQueryOperation.Intersection, firstObjectId, secondObjectId),
            cancellationToken);

    public Task<GeometryQueryResult> QueryTangentsThroughPointAsync(
        ulong pointObjectId,
        ulong circleObjectId,
        CancellationToken cancellationToken = default) =>
        QueryGeometryAsync(
            McepProtocol.GeometryQueryPayload(
                GeometryQueryOperation.TangentThroughPoint, pointObjectId, circleObjectId),
            cancellationToken);

    public Task<GeometryQueryResult> QueryFormulaIntersectionsAsync(
        string firstExpression,
        string secondExpression,
        string variable,
        PlotViewRange range,
        CancellationToken cancellationToken = default) =>
        QueryGeometryAsync(
            McepProtocol.FormulaIntersectionQueryPayload(
                firstExpression, secondExpression, variable, range),
            cancellationToken);

    public Task<GeometryQueryResult> QueryFormulaFeaturesAsync(
        GeometryQueryOperation operation,
        string expression,
        string variable,
        PlotViewRange range,
        CancellationToken cancellationToken = default) =>
        QueryGeometryAsync(
            McepProtocol.FormulaFeatureQueryPayload(operation, expression, variable, range),
            cancellationToken);

    public Task<GeometryQueryResult> QueryFormulaPointAtXAsync(
        string expression,
        string variable,
        string coordinate,
        PlotViewRange range,
        CancellationToken cancellationToken = default) =>
        QueryGeometryAsync(
            McepProtocol.FormulaPointAtXQueryPayload(expression, variable, coordinate, range),
            cancellationToken);

    public Task<GeometryQueryResult> QueryFormulaGeometryIntersectionsAsync(
        string expression,
        string variable,
        ulong geometryObjectId,
        PlotViewRange range,
        CancellationToken cancellationToken = default) =>
        QueryGeometryAsync(
            McepProtocol.FormulaGeometryIntersectionQueryPayload(
                expression, variable, geometryObjectId, range),
            cancellationToken);

    public Task<GeometryQueryResult> QueryExplicitLineIntersectionsAsync(
        GeometryLineGeometry line,
        LineSupportInput target,
        PlotViewRange range,
        CancellationToken cancellationToken = default) =>
        QueryGeometryAsync(
            McepProtocol.ExplicitLineIntersectionQueryPayload(line, target, range),
            cancellationToken);

    public Task<GeometryQueryResult> QueryLinearFunctionConstructionAsync(
        IReadOnlyList<LinearFunctionConstraintInput> constraints,
        PlotViewRange searchRange,
        CancellationToken cancellationToken = default) =>
        QueryGeometryAsync(
            McepProtocol.LinearFunctionConstructionQueryPayload(constraints, searchRange),
            cancellationToken);

    public Task<GeometryQueryResult> QueryCirclesFromThreeConstraintsAsync(
        IReadOnlyList<CircleThreeConstraintInput> constraints,
        PlotViewRange searchRange,
        CancellationToken cancellationToken = default) =>
        QueryGeometryAsync(
            McepProtocol.CircleThreeConstraintsQueryPayload(constraints, searchRange),
            cancellationToken);
    public Task<GeometryQueryResult> QueryCircleCenterTangentAsync(
        CircleCenterTangentInput input,
        PlotViewRange searchRange,
        CancellationToken cancellationToken = default) =>
        QueryGeometryAsync(
            McepProtocol.CircleCenterTangentQueryPayload(input, searchRange),
            cancellationToken);


    private async Task<GeometryMutationResult> MutateGeometryAsync(
        byte[] payload,
        CancellationToken cancellationToken)
    {
        await _operationLock.WaitAsync(cancellationToken).ConfigureAwait(false);
        try
        {
            var frame = await RequestAsync(
                McepMessageType.GeometryMutation, payload, cancellationToken).ConfigureAwait(false);
            RequireType(frame, McepMessageType.GeometryMutationResult);
            return McepProtocol.DecodeGeometryMutationResult(frame.Payload);
        }
        finally
        {
            _operationLock.Release();
        }
    }

    private async Task<GeometryQueryResult> QueryGeometryAsync(
        byte[] payload,
        CancellationToken cancellationToken)
    {
        await _operationLock.WaitAsync(cancellationToken).ConfigureAwait(false);
        try
        {
            var request = await SendRequestAsync(
                McepMessageType.GeometryQuery, payload, cancellationToken).ConfigureAwait(false);
            McepFrame frame;
            try
            {
                frame = await request.Completion.WaitAsync(cancellationToken).ConfigureAwait(false);
            }
            catch (OperationCanceledException) when (cancellationToken.IsCancellationRequested)
            {
                await CancelAndDrainAsync(request.RequestId, request.Completion).ConfigureAwait(false);
                throw;
            }

            if (frame.Type == McepMessageType.Error)
                throw new McepException(McepProtocol.DecodeError(frame.Payload));
            RequireType(frame, McepMessageType.GeometryQueryResult);
            return McepProtocol.DecodeGeometryQueryResult(frame.Payload, frame.Flags);
        }
        finally
        {
            _operationLock.Release();
        }
    }

    public async Task<bool> CancelAsync(ulong targetRequestId, CancellationToken cancellationToken = default)
    {
        var writer = new McepPayloadWriter();
        writer.WriteUInt64(targetRequestId);
        var frame = await RequestAsync(McepMessageType.Cancel, writer.ToArray(), cancellationToken).ConfigureAwait(false);
        RequireType(frame, McepMessageType.CancelResult);
        var reader = new McepPayloadReader(frame.Payload);
        var echoedId = reader.ReadUInt64();
        var accepted = reader.ReadByte() != 0;
        reader.RequireEnd();
        if (echoedId != targetRequestId)
            throw new InvalidDataException("MCEP CancelResult target request ID mismatch.");
        return accepted;
    }

    public async Task PingAsync(CancellationToken cancellationToken = default)
    {
        var frame = await RequestAsync(McepMessageType.Ping, [], cancellationToken).ConfigureAwait(false);
        RequireType(frame, McepMessageType.Pong);
    }

    public async ValueTask DisposeAsync()
    {
        if (_disposed)
            return;
        _disposed = true;

        // 起動中はHello待ちが_lifecycleLockを保持する。ロック取得に先立って取り消す。
        _shutdown.Cancel();
        await _lifecycleLock.WaitAsync().ConfigureAwait(false);
        try
        {
            if (_process is { HasExited: false } process)
            {
                using var timeout = new CancellationTokenSource(TimeSpan.FromSeconds(1));
                try
                {
                    var frame = await RequestAsync(McepMessageType.Shutdown, [], timeout.Token).ConfigureAwait(false);
                    RequireType(frame, McepMessageType.ShutdownAck);
                    await process.WaitForExitAsync(timeout.Token).ConfigureAwait(false);
                }
                catch
                {
                    try { process.Kill(entireProcessTree: true); }
                    catch { }
                }
            }

            await StopProcessAsync(
                new IOException("mmCal.Engine client was disposed.")).ConfigureAwait(false);
        }
        finally
        {
            _lifecycleLock.Release();
            _shutdown.Dispose();
            _writeLock.Dispose();
            _operationLock.Dispose();
            _lifecycleLock.Dispose();
        }
    }

    private readonly record struct PendingRequest(
        ulong RequestId,
        Task<McepFrame> Completion);

    private readonly record struct RequestTrace(
        McepMessageType Type,
        long StartedTimestamp,
        string Detail);

    private async Task<PendingRequest> SendRequestAsync(
        McepMessageType type,
        byte[] payload,
        CancellationToken cancellationToken)
    {
        var writeStream = _writeStream;
        var process = _process;
        if (writeStream is null || process is null || process.HasExited)
            throw new InvalidOperationException("mmCal.Engine is not running.");

        var requestId = unchecked((ulong)Interlocked.Increment(ref _nextRequestId));
        var completion = new TaskCompletionSource<McepFrame>(TaskCreationOptions.RunContinuationsAsynchronously);
        if (!_pending.TryAdd(requestId, completion))
            throw new InvalidOperationException("Duplicate MCEP request ID.");

        var detail = DescribeRequest(type, payload);
        try
        {
            await _writeLock.WaitAsync(cancellationToken).ConfigureAwait(false);
            try
            {
                Log(
                    "MCEP TX",
                    $"#{requestId} {type} {detail} payload={payload.Length} B");
                _requestTraces[requestId] = new RequestTrace(
                    type, Stopwatch.GetTimestamp(), detail);
                await McepProtocol.WriteFrameAsync(
                    writeStream,
                    new McepFrame(type, 0, requestId, payload),
                    cancellationToken).ConfigureAwait(false);
            }
            finally
            {
                _writeLock.Release();
            }

            return new PendingRequest(requestId, completion.Task);
        }
        catch (Exception exception)
        {
            _pending.TryRemove(requestId, out _);
            _requestTraces.TryRemove(requestId, out _);
            Log("MCEP FAIL", $"#{requestId} {type}: {exception.GetType().Name}: {exception.Message}");
            throw;
        }
    }

    private async Task<McepFrame> RequestAsync(
        McepMessageType type,
        byte[] payload,
        CancellationToken cancellationToken)
    {
        var request = await SendRequestAsync(type, payload, cancellationToken).ConfigureAwait(false);
        try
        {
            var frame = await request.Completion.WaitAsync(cancellationToken).ConfigureAwait(false);
            if (frame.Type == McepMessageType.Error)
                throw new McepException(McepProtocol.DecodeError(frame.Payload));
            return frame;
        }
        catch
        {
            _pending.TryRemove(request.RequestId, out _);
            throw;
        }
    }

    private async Task CancelAndDrainAsync(ulong targetRequestId, Task<McepFrame> targetCompletion)
    {
        using var timeout = new CancellationTokenSource(TimeSpan.FromSeconds(2));
        try
        {
            await CancelAsync(targetRequestId, timeout.Token).ConfigureAwait(false);

            // 取消しが受理された場合でも，先に計算が完了した場合でも，元のrequestが
            // Engine workerから実際に抜けるまではoperation lockを解放しない。
            // これにより，一時的なBusy responseの発生を防ぐ。
            await targetCompletion.WaitAsync(timeout.Token).ConfigureAwait(false);
        }
        catch (OperationCanceledException) when (timeout.IsCancellationRequested)
        {
            ReportDiagnostic($"Timed out while cancelling MCEP request {targetRequestId}.");
        }
        catch (McepException exception)
        {
            ReportDiagnostic(
                $"Cancel {targetRequestId}: {exception.Error.Category}/{exception.Error.Code}: {exception.Error.Message}");
        }
        catch (Exception exception)
        {
            ReportDiagnostic($"Cancel {targetRequestId}: {exception.Message}");
        }
    }

    private async Task ReadLoopAsync(Stream readStream, CancellationToken cancellationToken)
    {
        Exception? failure = null;
        try
        {
            while (!cancellationToken.IsCancellationRequested)
            {
                var frame = await McepProtocol.ReadFrameAsync(readStream, cancellationToken).ConfigureAwait(false);
                if (frame is null)
                {
                    failure = new EndOfStreamException("mmCal.Engine closed its output stream.");
                    break;
                }

                var response = frame.Value;
                if (_requestTraces.TryRemove(response.RequestId, out var trace))
                {
                    var elapsed = Stopwatch.GetElapsedTime(trace.StartedTimestamp).TotalMilliseconds;
                    Log(
                        "MCEP RX",
                        $"#{response.RequestId} {response.Type} <- {trace.Type} {DescribeResponse(response)} payload={response.Payload.Length} B elapsed={elapsed:F3} ms");
                }
                else
                {
                    Log(
                        "MCEP RX",
                        $"#{response.RequestId} {response.Type} payload={response.Payload.Length} B (no matching trace)");
                }

                if (_pending.TryRemove(response.RequestId, out var completion))
                    completion.TrySetResult(response);
                else
                    ReportDiagnostic($"Unexpected MCEP response for request {response.RequestId}.");
            }
        }
        catch (OperationCanceledException) when (cancellationToken.IsCancellationRequested)
        {
        }
        catch (Exception exception)
        {
            failure = exception;
        }

        if (failure is not null)
        {
            Log("ENGINE", $"MCEP read loop stopped: {failure.GetType().Name}: {failure.Message}");
            foreach (var pair in _pending)
                if (_pending.TryRemove(pair.Key, out var completion))
                {
                    _requestTraces.TryRemove(pair.Key, out _);
                    completion.TrySetException(failure);
                }
        }
    }

    private async Task ErrorLoopAsync(Process process, CancellationToken cancellationToken)
    {
        try
        {
            while (!cancellationToken.IsCancellationRequested)
            {
                var line = await process.StandardError.ReadLineAsync(cancellationToken).ConfigureAwait(false);
                if (line is null)
                    break;
                Log("ENGINE STDERR", line);
                Diagnostic?.Invoke(line);
            }
        }
        catch (OperationCanceledException) when (cancellationToken.IsCancellationRequested)
        {
        }
    }

    private async Task<string> ResolveEnginePathAsync(CancellationToken cancellationToken)
    {
        var overridePath = Environment.GetEnvironmentVariable("MMCAL_ENGINE_PATH");
        if (!string.IsNullOrWhiteSpace(overridePath))
        {
            var fullPath = Path.GetFullPath(overridePath);
            if (!File.Exists(fullPath))
                throw new FileNotFoundException("MMCAL_ENGINE_PATH does not point to mmCal.Engine.", fullPath);
            return fullPath;
        }

        var assembly = Assembly.GetExecutingAssembly();
        await using var resource = assembly.GetManifestResourceStream(EngineResourceName)
            ?? throw new FileNotFoundException(
                "Embedded mmCal.Engine resource was not found. Build mmCal.Engine before mmPlot.");

        using var memory = new MemoryStream();
        await resource.CopyToAsync(memory, cancellationToken).ConfigureAwait(false);
        var bytes = memory.ToArray();
        var hash = Convert.ToHexString(SHA256.HashData(bytes));
        var directory = Path.Combine(
            Environment.GetFolderPath(Environment.SpecialFolder.LocalApplicationData),
            "mmPlot", "engine", hash[..16]);
        Directory.CreateDirectory(directory);

        var path = Path.Combine(directory, "mmCal.Engine.exe");
        if (File.Exists(path) && await FileHashMatchesAsync(path, hash, cancellationToken).ConfigureAwait(false))
            return path;

        // 同じプロセスの複数文書も並行して初回展開する。公開済みの実行ファイルを
        // 削除せず，先に展開した別の文書・プロセスとハッシュが一致すれば共有する。
        var temporaryPath = path + ".tmp-" + Guid.NewGuid().ToString("N");
        try
        {
            await File.WriteAllBytesAsync(temporaryPath, bytes, cancellationToken).ConfigureAwait(false);
            try
            {
                File.Move(temporaryPath, path);
            }
            catch (IOException) when (File.Exists(path))
            {
                if (!await FileHashMatchesAsync(path, hash, cancellationToken).ConfigureAwait(false))
                    File.Move(temporaryPath, path, overwrite: true);
            }
            return path;
        }
        finally
        {
            File.Delete(temporaryPath);
        }
    }

    private static async Task<bool> FileHashMatchesAsync(
        string path,
        string expectedHash,
        CancellationToken cancellationToken)
    {
        await using var stream = File.OpenRead(path);
        var hash = await SHA256.HashDataAsync(stream, cancellationToken).ConfigureAwait(false);
        return Convert.ToHexString(hash).Equals(expectedHash, StringComparison.OrdinalIgnoreCase);
    }

    private async Task StopProcessAsync(Exception pendingFailure)
    {
        var process = _process;
        var readStream = _readStream;
        var writeStream = _writeStream;
        var readLoop = _readLoop;
        var errorLoop = _errorLoop;
        var lifetime = _processLifetime;

        // 新規requestを直ちに拒否する。old read loopはcaptured streamだけを読むため，
        // この後に新Engineを起動してもstreamを取り違えない。
        _process = null;
        _readStream = null;
        _writeStream = null;
        _readLoop = null;
        _errorLoop = null;
        _processLifetime = null;
        Hello = null;

        foreach (var pair in _pending)
            if (_pending.TryRemove(pair.Key, out var completion))
            {
                if (_requestTraces.TryRemove(pair.Key, out var trace))
                {
                    var elapsed = Stopwatch.GetElapsedTime(trace.StartedTimestamp).TotalMilliseconds;
                    Log(
                        "MCEP ABORT",
                        $"#{pair.Key} {trace.Type} elapsed={elapsed:F3} ms reason={pendingFailure.Message}");
                }
                completion.TrySetException(pendingFailure);
            }
        _requestTraces.Clear();

        try { lifetime?.Cancel(); }
        catch { }

        if (process is { HasExited: false })
        {
            Log("ENGINE", $"Stopping mmCal.Engine; pid={process.Id}; reason={pendingFailure.Message}");
            try { process.Kill(entireProcessTree: true); }
            catch (Exception exception)
            {
                Log("ENGINE", $"Process kill failed: {exception.Message}");
            }
        }

        if (readLoop is not null)
        {
            try { await readLoop.ConfigureAwait(false); }
            catch { }
        }
        if (errorLoop is not null)
        {
            try { await errorLoop.ConfigureAwait(false); }
            catch { }
        }

        readStream?.Dispose();
        writeStream?.Dispose();
        process?.Dispose();
        lifetime?.Dispose();
    }

    private void ReportDiagnostic(string message)
    {
        Log("ENGINE", message);
        Diagnostic?.Invoke(message);
    }

    private static string DescribeRequest(McepMessageType type, byte[] payload)
    {
        try
        {
            if (type == McepMessageType.BuildPlot)
            {
                var reader = new McepPayloadReader(payload);
                var objectId = reader.ReadUInt64();
                var expression = reader.ReadString();
                var variable = reader.ReadString();
                var xMin = reader.ReadDouble();
                var xMax = reader.ReadDouble();
                var yMin = reader.ReadDouble();
                var yMax = reader.ReadDouble();
                return $"object={objectId} expr={Quote(expression)} var={variable} range=[{xMin:G8},{xMax:G8}]x[{yMin:G8},{yMax:G8}]";
            }

            if (type == McepMessageType.BuildParametricPlot)
            {
                var reader = new McepPayloadReader(payload);
                var objectId = reader.ReadUInt64();
                var xExpression = reader.ReadString();
                var yExpression = reader.ReadString();
                var parameter = reader.ReadString();
                var lower = reader.ReadString();
                var upper = reader.ReadString();
                var xMin = reader.ReadDouble();
                var xMax = reader.ReadDouble();
                var yMin = reader.ReadDouble();
                var yMax = reader.ReadDouble();
                return $"object={objectId} x={Quote(xExpression)} y={Quote(yExpression)} parameter={parameter} domain=[{Quote(lower)},{Quote(upper)}] view=[{xMin:G8},{xMax:G8}]x[{yMin:G8},{yMax:G8}]";
            }

            if (type == McepMessageType.NormalizeExpression)
            {
                var reader = new McepPayloadReader(payload);
                return $"expr={Quote(reader.ReadString())}";
            }

            if (type == McepMessageType.GeometryMutation && payload.Length != 0)
            {
                var reader = new McepPayloadReader(payload);
                var operation = (GeometryMutationOperation)reader.ReadByte();
                switch (operation)
                {
                    case GeometryMutationOperation.Clear:
                        return "operation=Clear";
                    case GeometryMutationOperation.AddFreePoint:
                    case GeometryMutationOperation.UpdateFreePoint:
                    {
                        var objectId = reader.ReadUInt64();
                        return $"operation={operation} object={objectId} x={Quote(reader.ReadString())} y={Quote(reader.ReadString())}";
                    }
                    case GeometryMutationOperation.AddMidpoint:
                    case GeometryMutationOperation.AddSegment:
                    case GeometryMutationOperation.AddLine:
                    case GeometryMutationOperation.AddCircleCenterPoint:
                    case GeometryMutationOperation.UpdateMidpoint:
                    case GeometryMutationOperation.UpdateSegment:
                    case GeometryMutationOperation.UpdateLine:
                    case GeometryMutationOperation.UpdateCircleCenterPoint:
                    {
                        var objectId = reader.ReadUInt64();
                        var first = reader.ReadUInt64();
                        var second = reader.ReadUInt64();
                        return $"operation={operation} object={objectId} first={first} second={second}";
                    }
                    case GeometryMutationOperation.AddCircleCenterRadius:
                    case GeometryMutationOperation.UpdateCircleCenterRadius:
                    {
                        var objectId = reader.ReadUInt64();
                        var center = reader.ReadUInt64();
                        var radius = reader.ReadString();
                        return $"operation={operation} object={objectId} center={center} radius={Quote(radius)}";
                    }
                    case GeometryMutationOperation.EraseCascade:
                        return $"operation={operation} object={reader.ReadUInt64()}";
                    case GeometryMutationOperation.AddExplicitLine:
                    {
                        var objectId = reader.ReadUInt64();
                        var x1 = reader.ReadString();
                        var y1 = reader.ReadString();
                        var x2 = reader.ReadString();
                        var y2 = reader.ReadString();
                        return $"operation={operation} object={objectId} p1=({Quote(x1)},{Quote(y1)}) p2=({Quote(x2)},{Quote(y2)})";
                    }
                    default:
                        return $"operation={(byte)operation}";
                }
            }

            if (type == McepMessageType.GeometryQuery && payload.Length != 0)
            {
                var reader = new McepPayloadReader(payload);
                var operation = (GeometryQueryOperation)reader.ReadByte();
                switch (operation)
                {
                    case GeometryQueryOperation.Intersection:
                    case GeometryQueryOperation.TangentThroughPoint:
                        return $"operation={operation} first={reader.ReadUInt64()} second={reader.ReadUInt64()}";
                    case GeometryQueryOperation.FormulaIntersection:
                    {
                        var first = reader.ReadString();
                        var second = reader.ReadString();
                        var variable = reader.ReadString();
                        var xMin = reader.ReadDouble();
                        var xMax = reader.ReadDouble();
                        var yMin = reader.ReadDouble();
                        var yMax = reader.ReadDouble();
                        return $"operation={operation} first={Quote(first)} second={Quote(second)} var={variable} range=[{xMin:G8},{xMax:G8}]x[{yMin:G8},{yMax:G8}]";
                    }
                    case GeometryQueryOperation.FormulaMaximum:
                    case GeometryQueryOperation.FormulaMinimum:
                    case GeometryQueryOperation.FormulaIsolated:
                    case GeometryQueryOperation.FormulaHole:
                    case GeometryQueryOperation.FormulaVerticalAsymptote:
                    case GeometryQueryOperation.FormulaDiscontinuity:
                    case GeometryQueryOperation.FormulaAsymptote:
                    case GeometryQueryOperation.FormulaExtremum:
                    {
                        var expression = reader.ReadString();
                        var variable = reader.ReadString();
                        var xMin = reader.ReadDouble();
                        var xMax = reader.ReadDouble();
                        var yMin = reader.ReadDouble();
                        var yMax = reader.ReadDouble();
                        return $"operation={operation} expr={Quote(expression)} var={variable} range=[{xMin:G8},{xMax:G8}]x[{yMin:G8},{yMax:G8}]";
                    }
                    case GeometryQueryOperation.FormulaPointAtX:
                    {
                        var expression = reader.ReadString();
                        var variable = reader.ReadString();
                        var coordinate = reader.ReadString();
                        var xMin = reader.ReadDouble();
                        var xMax = reader.ReadDouble();
                        var yMin = reader.ReadDouble();
                        var yMax = reader.ReadDouble();
                        return $"operation={operation} expr={Quote(expression)} var={variable} x={Quote(coordinate)} range=[{xMin:G8},{xMax:G8}]x[{yMin:G8},{yMax:G8}]";
                    }
                    case GeometryQueryOperation.FormulaGeometryIntersection:
                    {
                        var expression = reader.ReadString();
                        var variable = reader.ReadString();
                        var objectId = reader.ReadUInt64();
                        var xMin = reader.ReadDouble();
                        var xMax = reader.ReadDouble();
                        var yMin = reader.ReadDouble();
                        var yMax = reader.ReadDouble();
                        return $"operation={operation} expr={Quote(expression)} var={variable} geometry={objectId} range=[{xMin:G8},{xMax:G8}]x[{yMin:G8},{yMax:G8}]";
                    }
                    case GeometryQueryOperation.ExplicitLineIntersection:
                    {
                        var x1 = reader.ReadString();
                        var y1 = reader.ReadString();
                        var x2 = reader.ReadString();
                        var y2 = reader.ReadString();
                        var targetKind = (LineSupportKind)reader.ReadByte();
                        var target = targetKind switch
                        {
                            LineSupportKind.GeometryObject => $"Geometry({reader.ReadUInt64()})",
                            LineSupportKind.Formula => $"Formula({Quote(reader.ReadString())},{reader.ReadString()})",
                            _ => $"Unknown({(byte)targetKind})"
                        };
                        var xMin = reader.ReadDouble();
                        var xMax = reader.ReadDouble();
                        var yMin = reader.ReadDouble();
                        var yMax = reader.ReadDouble();
                        return $"operation={operation} line=(({Quote(x1)},{Quote(y1)}),({Quote(x2)},{Quote(y2)})) target={target} range=[{xMin:G8},{xMax:G8}]x[{yMin:G8},{yMax:G8}]";
                    }
                    case GeometryQueryOperation.CircleThreeConstraints:
                    {
                        var parts = new List<string>(3);
                        for (var i = 0; i < 3; ++i)
                        {
                            var kind = reader.ReadByte();
                            parts.Add(kind switch
                            {
                                0 => $"Point({reader.ReadUInt64()})",
                                1 => $"Tangent({reader.ReadUInt64()})",
                                2 => $"Radius({Quote(reader.ReadString())})",
                                3 => $"FormulaTangent({Quote(reader.ReadString())},{reader.ReadString()})",
                                4 => $"ExplicitLine(({Quote(reader.ReadString())},{Quote(reader.ReadString())}),({Quote(reader.ReadString())},{Quote(reader.ReadString())}))",
                                _ => $"Unknown({kind})"
                            });
                        }
                        var xMin = reader.ReadDouble();
                        var xMax = reader.ReadDouble();
                        var yMin = reader.ReadDouble();
                        var yMax = reader.ReadDouble();
                        return $"operation={operation} constraints=[{string.Join(", ", parts)}] range=[{xMin:G8},{xMax:G8}]x[{yMin:G8},{yMax:G8}]";
                    }
                    case GeometryQueryOperation.LinearFunctionConstruction:
                    {
                        string ReadSupport()
                        {
                            var supportKind = (LineSupportKind)reader.ReadByte();
                            return supportKind switch
                            {
                                LineSupportKind.GeometryObject => $"Geometry({reader.ReadUInt64()})",
                                LineSupportKind.Formula => $"Formula({Quote(reader.ReadString())},{reader.ReadString()})",
                                LineSupportKind.XAxis => "XAxis",
                                LineSupportKind.YAxis => "YAxis",
                                _ => $"UnknownSupport({(byte)supportKind})"
                            };
                        }

                        var parts = new List<string>(2);
                        for (var i = 0; i < 2; ++i)
                        {
                            var kind = (LinearFunctionConstraintKind)reader.ReadByte();
                            parts.Add(kind == LinearFunctionConstraintKind.Point
                                ? $"Point({reader.ReadUInt64()})"
                                : $"{kind}({ReadSupport()})");
                        }
                        var xMin = reader.ReadDouble();
                        var xMax = reader.ReadDouble();
                        var yMin = reader.ReadDouble();
                        var yMax = reader.ReadDouble();
                        return $"operation={operation} constraints=[{string.Join(", ", parts)}] range=[{xMin:G8},{xMax:G8}]x[{yMin:G8},{yMax:G8}]";
                    }
                    default:
                        return $"operation={(byte)operation}";
                }
            }

            if (type == McepMessageType.Cancel && payload.Length >= sizeof(ulong))
            {
                var reader = new McepPayloadReader(payload);
                return $"target=#{reader.ReadUInt64()}";
            }
        }
        catch
        {
        }
        return string.Empty;
    }

    private static string DescribeResponse(McepFrame frame)
    {
        try
        {
            if (frame.Type == McepMessageType.Error)
            {
                var error = McepProtocol.DecodeError(frame.Payload);
                return $"error={error.Category}/{error.Code} message={Quote(error.Message)}";
            }
            if (frame.Type == McepMessageType.HelloResult)
            {
                var hello = McepProtocol.DecodeHello(frame.Payload);
                return $"engine={hello.EngineVersion} protocol={hello.ProtocolMajor}.{hello.ProtocolMinor}";
            }
            if (frame.Type == McepMessageType.PlotResult)
            {
                var reader = new McepPayloadReader(frame.Payload);
                return $"object={reader.ReadUInt64()}";
            }
            if (frame.Type == McepMessageType.GeometryMutationResult)
            {
                var result = McepProtocol.DecodeGeometryMutationResult(frame.Payload);
                var states = result.ChangedObjects.Count == 0
                    ? string.Empty
                    : $" states=[{string.Join(", ", result.ChangedObjects.Select(item => $"{item.Kind}#{item.Id}:{item.Status}"))}]";
                return $"operation={result.Operation} changed={result.ChangedObjects.Count} removed={result.RemovedObjectIds.Count}{states}";
            }
            if (frame.Type == McepMessageType.GeometryQueryResult)
            {
                var result = McepProtocol.DecodeGeometryQueryResult(frame.Payload, frame.Flags);
                var degeneracy = result.HasDegenerateFamilies ? " degenerate=true" : string.Empty;
                return $"operation={result.Operation} candidates={result.Candidates.Count} quality={result.Quality}{degeneracy}";
            }
        }
        catch
        {
        }
        return string.Empty;
    }

    private static string Quote(string value)
    {
        const int limit = 160;
        var normalized = value.Replace("\r", " ", StringComparison.Ordinal)
            .Replace("\n", " ", StringComparison.Ordinal);
        if (normalized.Length > limit)
            normalized = normalized[..limit] + "…";
        return $"\"{normalized}\"";
    }

    private static void RequireType(McepFrame frame, McepMessageType expected)
    {
        if (frame.Type != expected)
            throw new InvalidDataException($"Expected MCEP {expected}, received {frame.Type}.");
    }
}
