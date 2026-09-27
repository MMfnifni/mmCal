using System.Buffers.Binary;
using System.Text;
using System.IO;
using mmPlot.Model;

namespace mmPlot.Engine;

internal enum McepMessageType : ushort
{
    Hello = 1,
    BuildPlot = 2,
    Cancel = 3,
    Ping = 4,
    Shutdown = 5,
    BuildParametricPlot = 6,
    ExportGraphics = 7,
    NormalizeExpression = 8,
    GeometryMutation = 16,
    GeometryQuery = 17,

    HelloResult = 0x8001,
    PlotResult = 0x8002,
    CancelResult = 0x8003,
    Pong = 0x8004,
    ShutdownAck = 0x8005,
    ExportGraphicsResult = 0x8007,
    NormalizeExpressionResult = 0x8008,
    GeometryMutationResult = 0x8010,
    GeometryQueryResult = 0x8011,
    Error = 0xFFFF
}

internal enum McepErrorCategory : ushort
{
    Protocol = 1,
    Syntax,
    Domain,
    Type,
    Overflow,
    Name,
    Evaluation,
    Internal,
    ResourceLimit,
    Plot,
    Busy,
    Cancelled,
    Geometry
}

[Flags]
internal enum McepCapability : ulong
{
    PlotCartesian = 1UL << 0,
    Cancellation = 1UL << 1,
    Anchors = 1UL << 2,
    ExactGeometry = 1UL << 3,
    GeometrySession = 1UL << 4,
    UnresolvedOscillation = 1UL << 5,
    GeometryQueries = 1UL << 6,
    PlotParametric = 1UL << 7,
    GraphicsExport = 1UL << 8,
    ExpressionNormalization = 1UL << 9
}


internal enum GraphicsExportFormat : byte
{
    Svg = 0,
    Eps = 1,
    Pdf = 2,
    Png = 3,
    Webp = 4
}

internal enum GraphicsExportBackground : byte
{
    White = 0,
    Transparent = 1
}

internal enum GraphicsExportObjectKind : byte
{
    Function = 0,
    Parametric = 1,
    Geometry = 2
}

internal sealed record GraphicsExportObject(
    GraphicsExportObjectKind Kind,
    ulong Id,
    uint ColorArgb,
    string? Expression = null,
    string? Variable = null,
    string? XExpression = null,
    string? YExpression = null,
    string? Parameter = null,
    string? Lower = null,
    string? Upper = null,
    bool IsHoleMarker = false);

internal sealed record GraphicsExportRequest(
    string DestinationPath,
    GraphicsExportFormat Format,
    PlotViewRange Range,
    double WidthMm,
    double HeightMm,
    ushort PlotPoints,
    byte AngleUnit,
    bool ShowGrid,
    bool ShowAxes,
    double Dpi,
    byte Antialiasing,
    GraphicsExportBackground Background,
    bool BlackOnWhite,
    IReadOnlyList<GraphicsExportObject> Objects,
    string? PdfCreatorTool = null);

internal sealed record GraphicsExportResult(string Path, ulong BytesWritten);

internal readonly record struct McepFrame(McepMessageType Type, ushort Flags, ulong RequestId, byte[] Payload);

internal sealed record EngineHello(
    string EngineVersion,
    ushort ProtocolMajor,
    ushort ProtocolMinor,
    McepCapability Capabilities,
    uint MaxFrameBytes);

internal sealed record EngineError(
    McepErrorCategory Category,
    string Code,
    string Message,
    ulong ObjectId,
    uint? SourceOffset,
    uint? SourceLength);

internal sealed class McepException(EngineError error) : Exception($"{error.Code}: {error.Message}")
{
    public EngineError Error { get; } = error;
}

internal static class McepProtocol
{
    public const ushort Major = 1;
    public const ushort Minor = 20;
    public const uint MaximumPayloadBytes = 64U * 1024U * 1024U;
    private const int HeaderBytes = 24;
    private static ReadOnlySpan<byte> Magic => "MCEP"u8;

    public static async Task WriteFrameAsync(Stream stream, McepFrame frame, CancellationToken cancellationToken)
    {
        if ((uint)frame.Payload.Length > MaximumPayloadBytes)
            throw new InvalidDataException("MCEP payload exceeds the maximum frame size.");

        var header = new byte[HeaderBytes];
        Magic.CopyTo(header);
        BinaryPrimitives.WriteUInt16LittleEndian(header.AsSpan(4), Major);
        BinaryPrimitives.WriteUInt16LittleEndian(header.AsSpan(6), Minor);
        BinaryPrimitives.WriteUInt16LittleEndian(header.AsSpan(8), (ushort)frame.Type);
        BinaryPrimitives.WriteUInt16LittleEndian(header.AsSpan(10), frame.Flags);
        BinaryPrimitives.WriteUInt64LittleEndian(header.AsSpan(12), frame.RequestId);
        BinaryPrimitives.WriteUInt32LittleEndian(header.AsSpan(20), (uint)frame.Payload.Length);

        await stream.WriteAsync(header, cancellationToken).ConfigureAwait(false);
        if (frame.Payload.Length != 0)
            await stream.WriteAsync(frame.Payload, cancellationToken).ConfigureAwait(false);
        await stream.FlushAsync(cancellationToken).ConfigureAwait(false);
    }

    public static async Task<McepFrame?> ReadFrameAsync(Stream stream, CancellationToken cancellationToken)
    {
        var header = new byte[HeaderBytes];
        var firstRead = await stream.ReadAsync(header.AsMemory(0, 1), cancellationToken).ConfigureAwait(false);
        if (firstRead == 0)
            return null;
        await stream.ReadExactlyAsync(header.AsMemory(1), cancellationToken).ConfigureAwait(false);

        if (!header.AsSpan(0, 4).SequenceEqual(Magic))
            throw new InvalidDataException("Invalid MCEP frame magic.");

        var major = BinaryPrimitives.ReadUInt16LittleEndian(header.AsSpan(4));
        var minor = BinaryPrimitives.ReadUInt16LittleEndian(header.AsSpan(6));
        if (major != Major || minor > Minor)
            throw new InvalidDataException($"Unsupported MCEP protocol version {major}.{minor}.");

        var type = (McepMessageType)BinaryPrimitives.ReadUInt16LittleEndian(header.AsSpan(8));
        var flags = BinaryPrimitives.ReadUInt16LittleEndian(header.AsSpan(10));
        var requestId = BinaryPrimitives.ReadUInt64LittleEndian(header.AsSpan(12));
        var payloadLength = BinaryPrimitives.ReadUInt32LittleEndian(header.AsSpan(20));
        if (payloadLength > MaximumPayloadBytes)
            throw new InvalidDataException("MCEP payload exceeds the maximum frame size.");

        var payload = new byte[(int)payloadLength];
        if (payload.Length != 0)
            await stream.ReadExactlyAsync(payload, cancellationToken).ConfigureAwait(false);
        return new McepFrame(type, flags, requestId, payload);
    }

    public static byte[] BuildPlotPayload(
        ulong objectId,
        string expression,
        string variable,
        double xMinimum,
        double xMaximum,
        double yMinimum,
        double yMaximum,
        double viewportWidthMm,
        double viewportHeightMm,
        ushort plotPoints,
        byte angleUnit)
    {
        var writer = new McepPayloadWriter();
        writer.WriteUInt64(objectId);
        writer.WriteString(expression);
        writer.WriteString(variable);
        writer.WriteDouble(xMinimum);
        writer.WriteDouble(xMaximum);
        writer.WriteDouble(yMinimum);
        writer.WriteDouble(yMaximum);
        writer.WriteDouble(viewportWidthMm);
        writer.WriteDouble(viewportHeightMm);
        writer.WriteUInt16(plotPoints);
        writer.WriteByte(angleUnit);
        return writer.ToArray();
    }

    public static byte[] BuildParametricPlotPayload(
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
        ushort plotPoints,
        byte angleUnit)
    {
        var writer = new McepPayloadWriter();
        writer.WriteUInt64(objectId);
        writer.WriteString(xExpression);
        writer.WriteString(yExpression);
        writer.WriteString(parameter);
        writer.WriteString(lower);
        writer.WriteString(upper);
        writer.WriteDouble(xMinimum);
        writer.WriteDouble(xMaximum);
        writer.WriteDouble(yMinimum);
        writer.WriteDouble(yMaximum);
        writer.WriteDouble(viewportWidthMm);
        writer.WriteDouble(viewportHeightMm);
        writer.WriteUInt16(plotPoints);
        writer.WriteByte(angleUnit);
        return writer.ToArray();
    }

    public static byte[] NormalizeExpressionPayload(string expression)
    {
        var writer = new McepPayloadWriter();
        writer.WriteString(expression);
        return writer.ToArray();
    }

    public static string DecodeNormalizeExpressionResult(byte[] payload)
    {
        var reader = new McepPayloadReader(payload);
        var expression = reader.ReadString();
        reader.RequireEnd();
        return expression;
    }

    public static byte[] ExportGraphicsPayload(GraphicsExportRequest request)
    {
        var writer = new McepPayloadWriter();
        writer.WriteString(request.DestinationPath);
        writer.WriteByte((byte)request.Format);
        writer.WriteDouble(request.Range.XMinimum);
        writer.WriteDouble(request.Range.XMaximum);
        writer.WriteDouble(request.Range.YMinimum);
        writer.WriteDouble(request.Range.YMaximum);
        writer.WriteDouble(request.WidthMm);
        writer.WriteDouble(request.HeightMm);
        writer.WriteUInt16(request.PlotPoints);
        writer.WriteByte(request.AngleUnit);
        writer.WriteByte(request.ShowGrid ? (byte)1 : (byte)0);
        writer.WriteByte(request.ShowAxes ? (byte)1 : (byte)0);
        writer.WriteDouble(request.Dpi);
        writer.WriteByte(request.Antialiasing);
        writer.WriteByte((byte)request.Background);
        writer.WriteByte(request.BlackOnWhite ? (byte)1 : (byte)0);
        writer.WriteUInt32(checked((uint)request.Objects.Count));
        foreach (var item in request.Objects)
        {
            writer.WriteByte((byte)item.Kind);
            writer.WriteUInt64(item.Id);
            writer.WriteUInt32(item.ColorArgb);
            switch (item.Kind)
            {
                case GraphicsExportObjectKind.Function:
                    writer.WriteString(item.Expression ?? string.Empty);
                    writer.WriteString(item.Variable ?? string.Empty);
                    break;
                case GraphicsExportObjectKind.Parametric:
                    writer.WriteString(item.XExpression ?? string.Empty);
                    writer.WriteString(item.YExpression ?? string.Empty);
                    writer.WriteString(item.Parameter ?? string.Empty);
                    writer.WriteString(item.Lower ?? string.Empty);
                    writer.WriteString(item.Upper ?? string.Empty);
                    break;
                case GraphicsExportObjectKind.Geometry:
                    break;
                default:
                    throw new ArgumentOutOfRangeException(nameof(request), "Unknown graphics export object kind.");
            }
        }
        // 旧Engine payloadとの互換のため拡張はobject列の末尾へ置く。
        // 非PDFでも穴マーカーの外観を保持する。
        if (request.PdfCreatorTool is not null
            || request.Objects.Any(item => item.IsHoleMarker))
        {
            writer.WriteString(request.PdfCreatorTool ?? string.Empty);
            var holes = request.Objects.Where(item => item.IsHoleMarker).ToArray();
            writer.WriteUInt32(checked((uint)holes.Length));
            foreach (var hole in holes)
                writer.WriteUInt64(hole.Id);
        }
        return writer.ToArray();
    }

    public static GraphicsExportResult DecodeGraphicsExportResult(byte[] payload)
    {
        var reader = new McepPayloadReader(payload);
        var path = reader.ReadString();
        var bytesWritten = reader.ReadUInt64();
        reader.RequireEnd();
        return new GraphicsExportResult(path, bytesWritten);
    }

    public static byte[] GeometryClearPayload()
    {
        var writer = new McepPayloadWriter();
        writer.WriteByte((byte)GeometryMutationOperation.Clear);
        return writer.ToArray();
    }

    public static byte[] GeometryFreePointPayload(
        GeometryMutationOperation operation,
        ulong objectId,
        string xSource,
        string ySource)
    {
        if (operation is not (GeometryMutationOperation.AddFreePoint or GeometryMutationOperation.UpdateFreePoint))
            throw new ArgumentOutOfRangeException(nameof(operation));
        var writer = new McepPayloadWriter();
        writer.WriteByte((byte)operation);
        writer.WriteUInt64(objectId);
        writer.WriteString(xSource);
        writer.WriteString(ySource);
        return writer.ToArray();
    }

    public static byte[] GeometryBinaryObjectPayload(
        GeometryMutationOperation operation,
        ulong objectId,
        ulong firstObjectId,
        ulong secondObjectId)
    {
        if (operation is not (GeometryMutationOperation.AddMidpoint
            or GeometryMutationOperation.AddSegment
            or GeometryMutationOperation.AddLine
            or GeometryMutationOperation.AddCircleCenterPoint
            or GeometryMutationOperation.UpdateMidpoint
            or GeometryMutationOperation.UpdateSegment
            or GeometryMutationOperation.UpdateLine
            or GeometryMutationOperation.UpdateCircleCenterPoint))
            throw new ArgumentOutOfRangeException(nameof(operation));
        var writer = new McepPayloadWriter();
        writer.WriteByte((byte)operation);
        writer.WriteUInt64(objectId);
        writer.WriteUInt64(firstObjectId);
        writer.WriteUInt64(secondObjectId);
        return writer.ToArray();
    }

    public static byte[] GeometryCircleRadiusPayload(
        GeometryMutationOperation operation,
        ulong objectId,
        ulong centerObjectId,
        string radiusSource)
    {
        if (operation is not (GeometryMutationOperation.AddCircleCenterRadius
            or GeometryMutationOperation.UpdateCircleCenterRadius))
            throw new ArgumentOutOfRangeException(nameof(operation));
        var writer = new McepPayloadWriter();
        writer.WriteByte((byte)operation);
        writer.WriteUInt64(objectId);
        writer.WriteUInt64(centerObjectId);
        writer.WriteString(radiusSource);
        return writer.ToArray();
    }

    public static byte[] GeometryErasePayload(ulong objectId)
    {
        var writer = new McepPayloadWriter();
        writer.WriteByte((byte)GeometryMutationOperation.EraseCascade);
        writer.WriteUInt64(objectId);
        return writer.ToArray();
    }

    public static byte[] GeometryExplicitLinePayload(
        ulong objectId,
        GeometryPointValue first,
        GeometryPointValue second)
    {
        var writer = new McepPayloadWriter();
        writer.WriteByte((byte)GeometryMutationOperation.AddExplicitLine);
        writer.WriteUInt64(objectId);
        writer.WriteString(first.X.ExactSource);
        writer.WriteString(first.Y.ExactSource);
        writer.WriteString(second.X.ExactSource);
        writer.WriteString(second.Y.ExactSource);
        return writer.ToArray();
    }

    public static byte[] GeometryQueryPayload(
        GeometryQueryOperation operation,
        ulong firstObjectId,
        ulong secondObjectId)
    {
        var writer = new McepPayloadWriter();
        writer.WriteByte((byte)operation);
        writer.WriteUInt64(firstObjectId);
        writer.WriteUInt64(secondObjectId);
        return writer.ToArray();
    }

    public static byte[] FormulaIntersectionQueryPayload(
        string firstExpression,
        string secondExpression,
        string variable,
        PlotViewRange range)
    {
        var writer = new McepPayloadWriter();
        writer.WriteByte((byte)GeometryQueryOperation.FormulaIntersection);
        writer.WriteString(firstExpression);
        writer.WriteString(secondExpression);
        writer.WriteString(variable);
        writer.WriteDouble(range.XMinimum);
        writer.WriteDouble(range.XMaximum);
        writer.WriteDouble(range.YMinimum);
        writer.WriteDouble(range.YMaximum);
        return writer.ToArray();
    }

    public static byte[] FormulaFeatureQueryPayload(
        GeometryQueryOperation operation,
        string expression,
        string variable,
        PlotViewRange range)
    {
        if (operation is not (GeometryQueryOperation.FormulaMaximum
            or GeometryQueryOperation.FormulaMinimum
            or GeometryQueryOperation.FormulaIsolated
            or GeometryQueryOperation.FormulaHole
            or GeometryQueryOperation.FormulaVerticalAsymptote
            or GeometryQueryOperation.FormulaExtremum
            or GeometryQueryOperation.FormulaDiscontinuity
            or GeometryQueryOperation.FormulaAsymptote))
            throw new ArgumentOutOfRangeException(nameof(operation));
        var writer = new McepPayloadWriter();
        writer.WriteByte((byte)operation);
        writer.WriteString(expression);
        writer.WriteString(variable);
        writer.WriteDouble(range.XMinimum);
        writer.WriteDouble(range.XMaximum);
        writer.WriteDouble(range.YMinimum);
        writer.WriteDouble(range.YMaximum);
        return writer.ToArray();
    }

    public static byte[] FormulaPointAtXQueryPayload(
        string expression,
        string variable,
        string coordinate,
        PlotViewRange range)
    {
        var writer = new McepPayloadWriter();
        writer.WriteByte((byte)GeometryQueryOperation.FormulaPointAtX);
        writer.WriteString(expression);
        writer.WriteString(variable);
        writer.WriteString(coordinate);
        writer.WriteDouble(range.XMinimum);
        writer.WriteDouble(range.XMaximum);
        writer.WriteDouble(range.YMinimum);
        writer.WriteDouble(range.YMaximum);
        return writer.ToArray();
    }

    public static byte[] FormulaGeometryIntersectionQueryPayload(
        string expression,
        string variable,
        ulong geometryObjectId,
        PlotViewRange range)
    {
        var writer = new McepPayloadWriter();
        writer.WriteByte((byte)GeometryQueryOperation.FormulaGeometryIntersection);
        writer.WriteString(expression);
        writer.WriteString(variable);
        writer.WriteUInt64(geometryObjectId);
        writer.WriteDouble(range.XMinimum);
        writer.WriteDouble(range.XMaximum);
        writer.WriteDouble(range.YMinimum);
        writer.WriteDouble(range.YMaximum);
        return writer.ToArray();
    }

    public static byte[] ExplicitLineIntersectionQueryPayload(
        GeometryLineGeometry line,
        LineSupportInput target,
        PlotViewRange range)
    {
        if (!range.IsValid)
            throw new ArgumentException("Intersection range must be finite and increasing.", nameof(range));

        var writer = new McepPayloadWriter();
        writer.WriteByte((byte)GeometryQueryOperation.ExplicitLineIntersection);
        writer.WriteString(line.First.X.ExactSource);
        writer.WriteString(line.First.Y.ExactSource);
        writer.WriteString(line.Second.X.ExactSource);
        writer.WriteString(line.Second.Y.ExactSource);
        writer.WriteByte((byte)target.Kind);
        switch (target.Kind)
        {
            case LineSupportKind.GeometryObject:
                writer.WriteUInt64(target.ObjectId
                    ?? throw new ArgumentException("Geometry target requires an object ID.", nameof(target)));
                break;
            case LineSupportKind.Formula:
                writer.WriteString(target.FormulaSource
                    ?? throw new ArgumentException("Formula target requires an expression.", nameof(target)));
                writer.WriteString(target.Variable
                    ?? throw new ArgumentException("Formula target requires a variable.", nameof(target)));
                break;
            default:
                throw new ArgumentException("Explicit-line intersection target must be a geometry object or Formula.", nameof(target));
        }
        writer.WriteDouble(range.XMinimum);
        writer.WriteDouble(range.XMaximum);
        writer.WriteDouble(range.YMinimum);
        writer.WriteDouble(range.YMaximum);
        return writer.ToArray();
    }

    public static byte[] LinearFunctionConstructionQueryPayload(
        IReadOnlyList<LinearFunctionConstraintInput> constraints,
        PlotViewRange searchRange)
    {
        if (constraints.Count != 2)
            throw new ArgumentException("Exactly two line constraints are required.", nameof(constraints));
        if (!searchRange.IsValid)
            throw new ArgumentException("Line construction search range must be finite and increasing.", nameof(searchRange));

        var writer = new McepPayloadWriter();
        writer.WriteByte((byte)GeometryQueryOperation.LinearFunctionConstruction);
        foreach (var constraint in constraints)
        {
            writer.WriteByte((byte)constraint.Kind);
            if (constraint.Kind == LinearFunctionConstraintKind.Point)
            {
                writer.WriteUInt64(constraint.PointObjectId
                    ?? throw new ArgumentException("Point constraint requires an object ID.", nameof(constraints)));
                continue;
            }

            var support = constraint.Support
                ?? throw new ArgumentException("Direction/tangent constraint requires a support.", nameof(constraints));
            writer.WriteByte((byte)support.Kind);
            switch (support.Kind)
            {
                case LineSupportKind.GeometryObject:
                    writer.WriteUInt64(support.ObjectId
                        ?? throw new ArgumentException("Geometry support requires an object ID.", nameof(constraints)));
                    break;
                case LineSupportKind.Formula:
                    writer.WriteString(support.FormulaSource
                        ?? throw new ArgumentException("Formula support requires an expression.", nameof(constraints)));
                    writer.WriteString(support.Variable
                        ?? throw new ArgumentException("Formula support requires a variable.", nameof(constraints)));
                    break;
                case LineSupportKind.XAxis:
                case LineSupportKind.YAxis:
                    break;
                default:
                    throw new ArgumentOutOfRangeException(nameof(constraints));
            }
        }

        writer.WriteDouble(searchRange.XMinimum);
        writer.WriteDouble(searchRange.XMaximum);
        writer.WriteDouble(searchRange.YMinimum);
        writer.WriteDouble(searchRange.YMaximum);
        return writer.ToArray();
    }

    public static byte[] CircleCenterTangentQueryPayload(
        CircleCenterTangentInput input,
        PlotViewRange searchRange)
    {
        if (!searchRange.IsValid)
            throw new ArgumentException("Circle search range must be finite and increasing.", nameof(searchRange));

        var writer = new McepPayloadWriter();
        writer.WriteByte((byte)GeometryQueryOperation.CircleCenterTangent);
        writer.WriteUInt64(input.CenterPointObjectId);
        writer.WriteByte((byte)input.Support.Kind);
        switch (input.Support.Kind)
        {
            case LineSupportKind.GeometryObject:
                writer.WriteUInt64(input.Support.ObjectId
                    ?? throw new ArgumentException("Geometry support requires an object ID.", nameof(input)));
                break;
            case LineSupportKind.Formula:
                writer.WriteString(input.Support.FormulaSource
                    ?? throw new ArgumentException("Formula support requires an expression.", nameof(input)));
                writer.WriteString(input.Support.Variable
                    ?? throw new ArgumentException("Formula support requires a variable.", nameof(input)));
                break;
            case LineSupportKind.XAxis:
            case LineSupportKind.YAxis:
                break;
            default:
                throw new ArgumentOutOfRangeException(nameof(input));
        }
        writer.WriteDouble(searchRange.XMinimum);
        writer.WriteDouble(searchRange.XMaximum);
        writer.WriteDouble(searchRange.YMinimum);
        writer.WriteDouble(searchRange.YMaximum);
        return writer.ToArray();
    }

    public static byte[] CircleThreeConstraintsQueryPayload(
        IReadOnlyList<CircleThreeConstraintInput> constraints,
        PlotViewRange searchRange)
    {
        if (constraints.Count != 3)
            throw new ArgumentException("Exactly three circle constraints are required.", nameof(constraints));

        var writer = new McepPayloadWriter();
        writer.WriteByte((byte)GeometryQueryOperation.CircleThreeConstraints);
        foreach (var constraint in constraints)
        {
            if (constraint.Kind == CircleThreeConstraintKind.Tangent
                && constraint.ExplicitLine is { } explicitLine)
            {
                // x/y軸など，document/GeometrySessionへ永続化しないLine primitive。
                writer.WriteByte(4);
                writer.WriteString(explicitLine.First.X.ExactSource);
                writer.WriteString(explicitLine.First.Y.ExactSource);
                writer.WriteString(explicitLine.Second.X.ExactSource);
                writer.WriteString(explicitLine.Second.Y.ExactSource);
                continue;
            }

            if (constraint.Kind == CircleThreeConstraintKind.Tangent
                && constraint.ObjectId is null)
            {
                // Formula tangentはwire上だけkind=3とし，UIでは通常のTangentとして扱う。
                writer.WriteByte(3);
                writer.WriteString(constraint.FormulaSource
                    ?? throw new ArgumentException("Formula tangent requires an expression.", nameof(constraints)));
                writer.WriteString(constraint.Variable
                    ?? throw new ArgumentException("Formula tangent requires a variable.", nameof(constraints)));
                continue;
            }

            writer.WriteByte((byte)constraint.Kind);
            switch (constraint.Kind)
            {
                case CircleThreeConstraintKind.Point:
                    writer.WriteUInt64(constraint.ObjectId
                        ?? throw new ArgumentException("Point constraint requires an object ID.", nameof(constraints)));
                    break;
                case CircleThreeConstraintKind.Tangent:
                    writer.WriteUInt64(constraint.ObjectId
                        ?? throw new ArgumentException("Tangent constraint requires an object ID.", nameof(constraints)));
                    break;
                case CircleThreeConstraintKind.Radius:
                    writer.WriteString(constraint.RadiusSource
                        ?? throw new ArgumentException("Radius constraint requires a source expression.", nameof(constraints)));
                    break;
                default:
                    throw new ArgumentOutOfRangeException(nameof(constraints));
            }
        }
        if (!searchRange.IsValid)
            throw new ArgumentException("Circle search range must be finite and increasing.", nameof(searchRange));
        writer.WriteDouble(searchRange.XMinimum);
        writer.WriteDouble(searchRange.XMaximum);
        writer.WriteDouble(searchRange.YMinimum);
        writer.WriteDouble(searchRange.YMaximum);
        return writer.ToArray();
    }

    public static EngineHello DecodeHello(byte[] payload)
    {
        var reader = new McepPayloadReader(payload);
        var result = new EngineHello(
            reader.ReadString(),
            reader.ReadUInt16(),
            reader.ReadUInt16(),
            (McepCapability)reader.ReadUInt64(),
            reader.ReadUInt32());
        reader.RequireEnd();
        return result;
    }

    public static EngineError DecodeError(byte[] payload)
    {
        var reader = new McepPayloadReader(payload);
        var category = (McepErrorCategory)reader.ReadUInt16();
        var code = reader.ReadString();
        var message = reader.ReadString();
        var objectId = reader.ReadUInt64();
        uint? offset = null;
        uint? length = null;
        if (reader.ReadByte() != 0)
        {
            offset = reader.ReadUInt32();
            length = reader.ReadUInt32();
        }
        reader.RequireEnd();
        return new EngineError(category, code, message, objectId, offset, length);
    }

    public static PlotScene DecodePlotResult(byte[] payload)
    {
        var reader = new McepPayloadReader(payload);
        var objectId = reader.ReadUInt64();
        var xMinimum = reader.ReadDouble();
        var xMaximum = reader.ReadDouble();
        var yMinimum = reader.ReadDouble();
        var yMaximum = reader.ReadDouble();
        var viewportWidthMm = reader.ReadDouble();
        var viewportHeightMm = reader.ReadDouble();

        var curveCount = checked((int)reader.ReadUInt32());
        var curves = new List<PlotCurve>(curveCount);
        for (var curveIndex = 0; curveIndex < curveCount; ++curveIndex)
        {
            var curveId = reader.ReadUInt64();
            var segmentCount = checked((int)reader.ReadUInt32());
            var segments = new List<PlotSegment>(segmentCount);
            for (var segmentIndex = 0; segmentIndex < segmentCount; ++segmentIndex)
                segments.Add(ReadSegment(reader));
            curves.Add(new PlotCurve { Id = curveId, Segments = segments });
        }

        var anchorCount = checked((int)reader.ReadUInt32());
        var anchors = new List<PlotAnchor>(anchorCount);
        for (var anchorIndex = 0; anchorIndex < anchorCount; ++anchorIndex)
        {
            var anchorId = reader.ReadUInt64();
            var kinds = reader.ReadUInt32();
            var point = reader.ReadPoint();
            var curveIdCount = checked((int)reader.ReadUInt32());
            var curveIds = new List<ulong>(curveIdCount);
            for (var curveIndex = 0; curveIndex < curveIdCount; ++curveIndex)
                curveIds.Add(reader.ReadUInt64());
            anchors.Add(new PlotAnchor { Id = anchorId, Kinds = kinds, Point = point, CurveIds = curveIds });
        }

        var unresolvedCount = checked((int)reader.ReadUInt32());
        var unresolved = new List<PlotUnresolvedInterval>(unresolvedCount);
        for (var intervalIndex = 0; intervalIndex < unresolvedCount; ++intervalIndex)
        {
            var curveId = reader.ReadUInt64();
            var reason = (PlotUnresolvedReason)reader.ReadByte();
            if (!Enum.IsDefined(reason))
                throw new InvalidDataException($"Unknown unresolved Plot reason {(byte)reason}.");
            unresolved.Add(new PlotUnresolvedInterval(
                curveId,
                reason,
                reader.ReadDouble(),
                reader.ReadDouble()));
        }

        var diagnosticsCount = reader.ReadUInt32();
        if (diagnosticsCount != 0)
            throw new InvalidDataException("MCEP diagnostics are not defined by protocol 1.2.");
        reader.RequireEnd();

        return new PlotScene
        {
            ObjectId = objectId,
            XMinimum = xMinimum,
            XMaximum = xMaximum,
            YMinimum = yMinimum,
            YMaximum = yMaximum,
            ViewportWidthMm = viewportWidthMm,
            ViewportHeightMm = viewportHeightMm,
            Curves = curves,
            Anchors = anchors,
            UnresolvedIntervals = unresolved
        };
    }

    public static GeometryMutationResult DecodeGeometryMutationResult(byte[] payload)
    {
        var reader = new McepPayloadReader(payload);
        var operation = (GeometryMutationOperation)reader.ReadByte();
        if (!Enum.IsDefined(operation))
            throw new InvalidDataException($"Unknown geometry mutation operation {(byte)operation}.");

        var removedCount = checked((int)reader.ReadUInt32());
        var removed = new List<ulong>(removedCount);
        for (var i = 0; i < removedCount; ++i)
            removed.Add(reader.ReadUInt64());

        var changedCount = checked((int)reader.ReadUInt32());
        var changed = new List<GeometryObjectSnapshot>(changedCount);
        for (var i = 0; i < changedCount; ++i)
            changed.Add(ReadGeometrySnapshot(reader));
        reader.RequireEnd();

        return new GeometryMutationResult
        {
            Operation = operation,
            RemovedObjectIds = removed,
            ChangedObjects = changed
        };
    }

    public static GeometryQueryResult DecodeGeometryQueryResult(byte[] payload, ushort flags = 0)
    {
        var reader = new McepPayloadReader(payload);
        var operation = (GeometryQueryOperation)reader.ReadByte();
        if (!Enum.IsDefined(operation))
            throw new InvalidDataException($"Unknown geometry query operation {(byte)operation}.");

        var candidateCount = checked((int)reader.ReadUInt32());
        var candidates = new List<GeometryValue>(candidateCount);
        for (var i = 0; i < candidateCount; ++i)
            candidates.Add(ReadGeometryValue(reader));
        reader.RequireEnd();

        return new GeometryQueryResult
        {
            Operation = operation,
            Candidates = candidates,
            HasDegenerateFamilies = (flags & 0x0004) != 0,
            Quality = (flags & 0x0008) != 0
                ? GeometryQueryQuality.ExactIncomplete
                : (flags & 0x0001) == 0
                    ? GeometryQueryQuality.Exact
                    : (flags & 0x0002) == 0
                        ? GeometryQueryQuality.RefinedNumeric
                        : GeometryQueryQuality.RefinedNumericIncomplete
        };
    }

    private static GeometryObjectSnapshot ReadGeometrySnapshot(McepPayloadReader reader)
    {
        var id = reader.ReadUInt64();
        var kind = (GeometryObjectKind)reader.ReadByte();
        var definitionKind = (GeometryDefinitionKind)reader.ReadByte();
        var status = (GeometryEvaluationStatus)reader.ReadByte();
        if (!Enum.IsDefined(kind) || !Enum.IsDefined(definitionKind) || !Enum.IsDefined(status))
            throw new InvalidDataException("Unknown geometry snapshot kind, definition kind, or status.");

        var dependencyCount = checked((int)reader.ReadUInt32());
        var dependencies = new List<ulong>(dependencyCount);
        for (var i = 0; i < dependencyCount; ++i)
            dependencies.Add(reader.ReadUInt64());

        var hasDefinitionSource = reader.ReadByte();
        if (hasDefinitionSource > 1)
            throw new InvalidDataException("Invalid geometry definition source marker.");
        var definitionSource = hasDefinitionSource == 0 ? null : reader.ReadString();

        var valueKind = (GeometryValueKind)reader.ReadByte();
        GeometryValue? value = valueKind == GeometryValueKind.None
            ? null
            : ReadGeometryValue(reader, valueKind);

        if (status != GeometryEvaluationStatus.Defined && value is not null)
            throw new InvalidDataException("Non-defined geometry object unexpectedly contains a value.");
        return new GeometryObjectSnapshot
        {
            Id = id,
            Kind = kind,
            DefinitionKind = definitionKind,
            Status = status,
            Dependencies = dependencies,
            DefinitionSourceExpression = definitionSource,
            Value = value
        };
    }

    private static GeometryValue ReadGeometryValue(McepPayloadReader reader)
    {
        var valueKind = (GeometryValueKind)reader.ReadByte();
        if (valueKind == GeometryValueKind.None)
            throw new InvalidDataException("Geometry query candidate cannot be empty.");
        return ReadGeometryValue(reader, valueKind);
    }

    private static GeometryValue ReadGeometryValue(
        McepPayloadReader reader,
        GeometryValueKind valueKind) => valueKind switch
    {
        GeometryValueKind.Point => new GeometryPointGeometry(ReadGeometryPoint(reader)),
        GeometryValueKind.Segment => new GeometrySegmentGeometry(
            ReadGeometryPoint(reader), ReadGeometryPoint(reader)),
        GeometryValueKind.Line => new GeometryLineGeometry(
            ReadGeometryPoint(reader), ReadGeometryPoint(reader)),
        GeometryValueKind.Circle => new GeometryCircleGeometry(
            ReadGeometryPoint(reader), ReadGeometryScalar(reader)),
        GeometryValueKind.CircleWithRadius => new GeometryCircleGeometry(
            ReadGeometryPoint(reader), ReadGeometryScalar(reader), ReadGeometryScalar(reader)),
        _ => throw new InvalidDataException($"Unknown geometry value kind {(byte)valueKind}.")
    };


    private static GeometryPointValue ReadGeometryPoint(McepPayloadReader reader) =>
        new(ReadGeometryScalar(reader), ReadGeometryScalar(reader));

    private static GeometryScalar ReadGeometryScalar(McepPayloadReader reader)
    {
        var source = reader.ReadString();
        double? approximation = reader.ReadByte() != 0 ? reader.ReadDouble() : null;
        return new GeometryScalar(source, approximation);
    }

    private static PlotSegment ReadSegment(McepPayloadReader reader)
    {
        var kind = (PlotGeometryKind)reader.ReadByte();
        if (!Enum.IsDefined(kind))
            throw new InvalidDataException($"Unknown Plot geometry kind {(byte)kind}.");

        var vertexCount = checked((int)reader.ReadUInt32());
        var vertices = new List<PlotVertex>(vertexCount);
        for (var i = 0; i < vertexCount; ++i)
        {
            var x = reader.ReadDouble();
            var y = reader.ReadDouble();
            var anchorId = reader.ReadUInt64();
            vertices.Add(new PlotVertex(x, y, anchorId == 0 ? null : anchorId));
        }

        QuadraticGeometry? quadratic = null;
        CubicGeometry? cubic = null;
        EllipseGeometry? ellipse = null;
        EllipticArcGeometry? ellipticArc = null;

        switch (kind)
        {
            case PlotGeometryKind.QuadraticBezier:
                if (reader.ReadByte() != 0)
                    quadratic = new QuadraticGeometry(reader.ReadPoint());
                break;
            case PlotGeometryKind.CubicBezier:
                if (reader.ReadByte() != 0)
                    cubic = new CubicGeometry(reader.ReadPoint(), reader.ReadPoint());
                break;
            case PlotGeometryKind.Ellipse:
                if (reader.ReadByte() != 0)
                    ellipse = new EllipseGeometry(reader.ReadPoint(), reader.ReadPoint(), reader.ReadPoint());
                break;
            case PlotGeometryKind.EllipticArc:
                if (reader.ReadByte() != 0)
                    ellipticArc = new EllipticArcGeometry(
                        reader.ReadPoint(), reader.ReadPoint(), reader.ReadPoint(),
                        reader.ReadDouble(), reader.ReadDouble());
                break;
        }

        return new PlotSegment
        {
            Kind = kind,
            Vertices = vertices,
            Quadratic = quadratic,
            Cubic = cubic,
            Ellipse = ellipse,
            EllipticArc = ellipticArc,
            LowerEndpoint = ReadEndpoint(reader),
            UpperEndpoint = ReadEndpoint(reader)
        };
    }

    private static EndpointMarker? ReadEndpoint(McepPayloadReader reader)
    {
        var kind = (EndpointMarkerKind)reader.ReadByte();
        return kind switch
        {
            EndpointMarkerKind.None => null,
            EndpointMarkerKind.Open or EndpointMarkerKind.Closed => new EndpointMarker(kind, reader.ReadPoint()),
            _ => throw new InvalidDataException($"Unknown endpoint marker kind {(byte)kind}.")
        };
    }
}

internal sealed class McepPayloadReader(byte[] bytes)
{
    private readonly ReadOnlyMemory<byte> _bytes = bytes;
    private int _offset;

    public byte ReadByte() => Take(1).Span[0];

    public ushort ReadUInt16() => BinaryPrimitives.ReadUInt16LittleEndian(Take(2).Span);

    public uint ReadUInt32() => BinaryPrimitives.ReadUInt32LittleEndian(Take(4).Span);

    public ulong ReadUInt64() => BinaryPrimitives.ReadUInt64LittleEndian(Take(8).Span);

    public double ReadDouble() => BitConverter.Int64BitsToDouble(unchecked((long)ReadUInt64()));

    public string ReadString()
    {
        var length = checked((int)ReadUInt32());
        return Encoding.UTF8.GetString(Take(length).Span);
    }

    public PlotPoint ReadPoint() => new(ReadDouble(), ReadDouble());

    public void RequireEnd()
    {
        if (_offset != _bytes.Length)
            throw new InvalidDataException("Unexpected trailing bytes in MCEP payload.");
    }

    private ReadOnlyMemory<byte> Take(int count)
    {
        if (count < 0 || count > _bytes.Length - _offset)
            throw new EndOfStreamException("Truncated MCEP payload.");
        var result = _bytes.Slice(_offset, count);
        _offset += count;
        return result;
    }
}

internal sealed class McepPayloadWriter
{
    private readonly MemoryStream _stream = new();

    public void WriteByte(byte value) => _stream.WriteByte(value);

    public void WriteUInt16(ushort value)
    {
        Span<byte> buffer = stackalloc byte[2];
        BinaryPrimitives.WriteUInt16LittleEndian(buffer, value);
        _stream.Write(buffer);
    }

    public void WriteUInt32(uint value)
    {
        Span<byte> buffer = stackalloc byte[4];
        BinaryPrimitives.WriteUInt32LittleEndian(buffer, value);
        _stream.Write(buffer);
    }

    public void WriteUInt64(ulong value)
    {
        Span<byte> buffer = stackalloc byte[8];
        BinaryPrimitives.WriteUInt64LittleEndian(buffer, value);
        _stream.Write(buffer);
    }

    public void WriteDouble(double value) => WriteUInt64(unchecked((ulong)BitConverter.DoubleToInt64Bits(value)));

    public void WriteString(string value)
    {
        var bytes = Encoding.UTF8.GetBytes(value);
        Span<byte> length = stackalloc byte[4];
        BinaryPrimitives.WriteUInt32LittleEndian(length, checked((uint)bytes.Length));
        _stream.Write(length);
        _stream.Write(bytes);
    }

    public byte[] ToArray() => _stream.ToArray();
}
