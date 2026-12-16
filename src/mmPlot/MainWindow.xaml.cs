using System.Collections.Specialized;
using System.ComponentModel;
using System.Diagnostics;
using System.IO;
using System.Globalization;
using System.Reflection;
using System.Windows;
using System.Windows.Controls;
using System.Windows.Input;
using System.Windows.Media;
using System.Windows.Threading;
using Microsoft.Win32;
using mmPlot.Diagnostics;
using mmPlot.Engine;
using mmPlot.Model;
using mmPlot.View;
using mmPlot.Localization;

namespace mmPlot;

public partial class MainWindow : Window
{
    private static readonly PlotViewRange InitialViewRange = new(-10.0, 10.0, -5.0, 5.0);

    private enum ConstructionCommandKind
    {
        None,
        Intersection,
        FeaturePoints,
        CurvePoint,
        SegmentByTwoPoints,
        LineThroughTwoPoints,
        LineParallelThroughPoint,
        LinePerpendicularThroughPoint,
        LineTangentThroughPoint,
        LineCommonTangent,
        CircleCenterTangent,
        CircleThreeConstraints
    }

    private enum RepeatableCommandKind
    {
        None,
        AddFunction,
        AddParametric,
        FreePoint,
        Segment,
        CircleCenterPoint,
        CircleCenterRadius,
        Intersection,
        FeaturePoints,
        CurvePoint,
        LineThroughTwoPoints,
        LineParallelThroughPoint,
        LinePerpendicularThroughPoint,
        LineTangentThroughPoint,
        LineCommonTangent,
        CircleCenterTangent,
        CircleThreeConstraints
    }

    private sealed class DocumentSession : IAsyncDisposable
    {
        public DocumentSession(long id, int untitledOrdinal, SessionEventLog eventLog)
        {
            Id = id;
            UntitledOrdinal = untitledOrdinal;
            Engine = new MmCalEngineClient(eventLog, id);
        }

        public long Id { get; }
        public int UntitledOrdinal { get; }
        public PlotDocument Document { get; } = new();
        public MmCalEngineClient Engine { get; }
        public DocumentUndoManager UndoManager { get; } = new(DocumentUndoManager.DefaultCapacity);
        public Dictionary<string, string> SuccessfulFormulaGroupSignatures { get; } = new(StringComparer.Ordinal);
        public string? FilePath { get; set; }
        public bool IsDirty { get; set; }
        public string? CleanFingerprint { get; set; }
        public PlotViewRange ViewRange { get; set; } = InitialViewRange;
        public bool ShowGrid { get; set; } = true;
        public bool ShowAxes { get; set; } = true;
        public ulong[] SelectedObjectIds { get; set; } = [];

        public ValueTask DisposeAsync() => Engine.DisposeAsync();
    }

    private readonly SessionEventLog _eventLog;
    private readonly List<DocumentSession> _documents = [];
    private DocumentSession _activeSession = null!;
    private long _nextDocumentId = 1;
    private int _nextUntitledOrdinal = 1;

    // MainWindowの既存実装はactive documentを前提としているため，
    // document/engine固有状態だけをsessionへ移し，このproperty群で現在sessionを投影する。
    private MmCalEngineClient _engine => _activeSession.Engine;
    private PlotDocument _document => _activeSession.Document;
    private string? _documentPath
    {
        get => _activeSession.FilePath;
        set => _activeSession.FilePath = value;
    }
    private bool _documentDirty
    {
        get => _activeSession.IsDirty;
        set => _activeSession.IsDirty = value;
    }
    private DocumentUndoManager _undoManager => _activeSession.UndoManager;
    private string? _cleanDocumentFingerprint
    {
        get => _activeSession.CleanFingerprint;
        set => _activeSession.CleanFingerprint = value;
    }
    private Dictionary<string, string> _successfulFormulaGroupSignatures =>
        _activeSession.SuccessfulFormulaGroupSignatures;

    private bool _suppressDirtyTracking;
    private bool _closingConfirmed;
    private bool _historyRestoring;
    private int _activeDocumentOperations;

    // UIスレッド上で，Engine応答の反映と履歴の記録が終わるまで同じ文書を保持する。
    // 復元のように入れ子になる操作や，連続した編集があっても最後の完了を待つ。
    private sealed class ActiveDocumentOperation : IDisposable
    {
        private readonly MainWindow _owner;

        public ActiveDocumentOperation(MainWindow owner)
        {
            _owner = owner;
            ++owner._activeDocumentOperations;
        }

        public void Dispose() => --_owner._activeDocumentOperations;
    }
    private readonly ConstructionAxisReferenceItem _xAxisReference =
        new(ulong.MaxValue - 1, ConstructionAxisKind.X);
    private readonly ConstructionAxisReferenceItem _yAxisReference =
        new(ulong.MaxValue, ConstructionAxisKind.Y);
    private SystemLogWindow? _systemLogWindow;
    private CancellationTokenSource? _plotCancellation;
    private CancellationTokenSource? _commandQueryCancellation;
    private DocumentItem? _editingItem;
    // 新規Function/Parametricはselectionせずにeditorだけを開く。
    // 通常selectionが発生するかEscapeで明示的に終了する。
    private DocumentItem? _unselectedEditingItem;
    private bool _suppressSelectionChanged;
    private string _engineInfoText = "Engine not connected";
    private PlotToolMode _toolMode = PlotToolMode.Pointer;
    private ulong? _pendingConstructionPointId;
    private ConstructionCommandKind _constructionCommand;
    private IReadOnlyList<GeometryValue> _commandCandidates = Array.Empty<GeometryValue>();
    private int _commandCandidateIndex = -1;
    // previewをクリックして選んだcandidateそのものを保持する。
    // 非同期再queryでcandidate listが差し替わっても，indexだけで先頭へ巻き戻さない。
    private GeometryValue? _selectedCommandCandidate;
    private bool _commandCandidatesMaterializable = true;
    // numeric候補はユーザ確認後のみ現在値を固定してmaterializeする。
    private bool _commandCandidatesRequireApproximateConfirmation;
    private int _commandQueryGeneration;
    private int _curvePointEditGeneration;
    private bool _loadingCommandOperands;
    private bool _loadingThreeConstraintControls;
    private bool _committingCommand;
    private int _commandNextOperandIndex;
    private int _threeConstraintNextSlot;
    private bool _loadingCircleEditor;
    private bool _loadingCircleRadiusCenterPicker;
    private bool _plotBusy;
    private bool _forceReplotPending;
    private bool _engineRestarting;
    private bool _exportInProgress;
    private RepeatableCommandKind _lastRepeatableCommand = RepeatableCommandKind.None;
    private PlotViewInteractionKind? _pendingViewportReplotInteraction;
    private PlotViewRange _pendingViewportReplotRange;
    private ulong? _pendingCircleRadiusCenterId;
    private readonly DispatcherTimer _viewReplotTimer = new()
    {
        Interval = TimeSpan.FromMilliseconds(500)
    };

    private bool AutoReplotEnabled => AutoReplotToggle.IsChecked == true;
    private ushort CurrentPlotPoints => (ushort)Math.Clamp(
        (int)Math.Round(PlotPointsSlider.Value / 50.0) * 50, 50, 1000);

    private static string L(string key) => LocalizationService.Text(key);
    private static string LF(string key, params object?[] args) => LocalizationService.Format(key, args);

    private DocumentSession CreateDocumentSession()
    {
        var session = new DocumentSession(_nextDocumentId++, _nextUntitledOrdinal++, _eventLog);
        session.Engine.Diagnostic += message => Dispatcher.InvokeAsync(() =>
        {
            if (ReferenceEquals(_activeSession, session))
                StatusText.Text = message;
        });
        return session;
    }

    private void BindActiveDocument()
    {
        ObjectList.ItemsSource = _document.Items;
        _document.Items.CollectionChanged += DocumentItems_CollectionChanged;
        foreach (var item in _document.Items)
            item.PropertyChanged += DocumentItem_PropertyChanged;
    }

    private void UnbindDocument(DocumentSession session)
    {
        session.Document.Items.CollectionChanged -= DocumentItems_CollectionChanged;
        foreach (var item in session.Document.Items)
            item.PropertyChanged -= DocumentItem_PropertyChanged;
    }

    private void SaveActiveDocumentUiState()
    {
        _activeSession.ViewRange = PlotView.Range;
        _activeSession.ShowGrid = PlotView.ShowGrid;
        _activeSession.ShowAxes = PlotView.ShowAxes;
        _activeSession.SelectedObjectIds = SelectedItems().Select(item => item.Id).ToArray();
    }

    private void ApplyViewOptions(DocumentSession session)
    {
        PlotView.ShowGrid = session.ShowGrid;
        PlotView.ShowAxes = session.ShowAxes;
        ShowGridMenuItem.IsChecked = session.ShowGrid;
        ShowAxesMenuItem.IsChecked = session.ShowAxes;
    }

    private async Task PrepareForDocumentSwitchAsync()
    {
        _viewReplotTimer.Stop();
        CancelPlot();
        _commandQueryCancellation?.Cancel();
        ++_commandQueryGeneration;

        // 時間切れで切り替えると，遅れて届いた応答が次の文書に適用されてしまう。
        while (_activeDocumentOperations != 0 || _plotBusy || _committingCommand || _engineRestarting || _historyRestoring)
            await Task.Delay(10);

        CommitEditor();
        SaveActiveDocumentUiState();
        if (_constructionCommand != ConstructionCommandKind.None)
            EndConstructionCommand();
        SetToolMode(PlotToolMode.Pointer);
    }

    private async Task ActivateDocumentAsync(DocumentSession target)
    {
        if (ReferenceEquals(_activeSession, target))
            return;

        await PrepareForDocumentSwitchAsync();
        var previous = _activeSession;
        _suppressDirtyTracking = true;
        _suppressSelectionChanged = true;
        try
        {
            UnbindDocument(previous);
            _activeSession = target;
            BindActiveDocument();

            _editingItem = null;
            _unselectedEditingItem = null;
            _lastRepeatableCommand = RepeatableCommandKind.None;
            _pendingViewportReplotInteraction = null;
            ObjectList.UnselectAll();
            ApplyViewOptions(target);
            PlotView.Range = target.ViewRange;
            UpdateRangeBoxes(target.ViewRange);
            foreach (var id in target.SelectedObjectIds)
                if (_document.Items.FirstOrDefault(item => item.Id == id) is { } item)
                    ObjectList.SelectedItems.Add(item);
        }
        finally
        {
            _suppressSelectionChanged = false;
            _suppressDirtyTracking = false;
        }

        UpdateActiveEngineUiState();
        UpdateWindowTitle();
        UpdateUndoRedoState();
        UpdateSelectionState();
        RefreshViewport();
        _eventLog.Write(
            "WINDOW",
            $"Document switch: doc={previous.Id} name={DocumentDisplayName(previous)} engine={previous.Engine.ProcessId?.ToString() ?? "-"} -> " +
            $"doc={target.Id} name={DocumentDisplayName(target)} engine={target.Engine.ProcessId?.ToString() ?? "-"}");
    }

    private void UpdateActiveEngineUiState()
    {
        var hello = _engine.Hello;
        var connected = hello is not null;
        AddObjectButton.IsEnabled = connected && !_plotBusy;
        AddFunctionButton.IsEnabled = connected && !_plotBusy;
        ForceEngineRestartMenuItem.IsEnabled = connected;
        _engineInfoText = connected
            ? $"mmCal {hello!.EngineVersion} / MCEP {hello.ProtocolMajor}.{hello.ProtocolMinor}"
            : L("EngineUnavailable");
    }

    private async Task<bool> StartActiveEngineAsync()
    {
        using var operation = new ActiveDocumentOperation(this);
        if (_engine.Hello is not null)
        {
            UpdateActiveEngineUiState();
            return true;
        }

        try
        {
            StatusText.Text = L("StartingEngine");
            await _engine.StartAsync();
            var hello = _engine.Hello!;
            if (_documents.Count == 1)
                _eventLog.InitializeHeader(hello);
            _eventLog.Write(
                "APP",
                $"Document engine ready; doc={_activeSession.Id}; pid={_engine.ProcessId?.ToString() ?? "-"}; mmCal={hello.EngineVersion}");
            UpdateActiveEngineUiState();
            StatusText.Text = L("Ready");
            return true;
        }
        catch (Exception exception)
        {
            if (_closingConfirmed)
                return false;
            if (_documents.Count == 1)
                _eventLog.InitializeHeader(null);
            _eventLog.Write("ERROR", $"Engine startup failed for document {_activeSession.Id}: {exception.GetType().Name}: {exception.Message}");
            UpdateActiveEngineUiState();
            ForceEngineRestartMenuItem.IsEnabled = true;
            StatusText.Text = exception.Message;
            UpdateUndoRedoState();
            return false;
        }
    }

    private string DocumentDisplayName(DocumentSession session) =>
        string.IsNullOrWhiteSpace(session.FilePath)
            ? $"{L("Untitled")}{session.UntitledOrdinal}"
            : Path.GetFileName(session.FilePath);

    private static string CanonicalDocumentPath(string path) => Path.GetFullPath(path);

    private DocumentSession? FindOpenDocumentByPath(string path, DocumentSession? except = null)
    {
        var canonical = CanonicalDocumentPath(path);
        return _documents.FirstOrDefault(session => !ReferenceEquals(session, except)
            && !string.IsNullOrWhiteSpace(session.FilePath)
            && string.Equals(CanonicalDocumentPath(session.FilePath!), canonical, StringComparison.OrdinalIgnoreCase));
    }

    private DocumentHistorySnapshot CaptureHistorySnapshot()
    {
        var data = MmpDocumentSerializer.CaptureItems(_document);
        return new DocumentHistorySnapshot(
            data,
            SelectedItems().Select(item => item.Id).ToArray(),
            MmpDocumentSerializer.ItemFingerprint(data));
    }

    private void RecordHistoryChange(DocumentHistorySnapshot before)
    {
        if (_historyRestoring)
            return;
        var after = CaptureHistorySnapshot();
        if (_undoManager.RecordChange(before, after))
        {
            UpdateUndoRedoState();
            _eventLog.Write(
                "UI",
                $"Undo history: undo={_undoManager.UndoCount}, redo={_undoManager.RedoCount}");
        }
    }

    private void ClearUndoHistory()
    {
        _undoManager.Clear();
        UpdateUndoRedoState();
    }

    private void UpdateUndoRedoState()
    {
        if (UndoMenuItem is null || RedoMenuItem is null)
            return;
        var enabled = !_historyRestoring && !_engineRestarting && !_plotBusy && _engine.Hello is not null;
        UndoMenuItem.IsEnabled = enabled && _undoManager.CanUndo;
        RedoMenuItem.IsEnabled = enabled && _undoManager.CanRedo;
    }

    private string DocumentFingerprint(DocumentSession session)
    {
        var range = ReferenceEquals(session, _activeSession) ? PlotView.Range : session.ViewRange;
        return MmpDocumentSerializer.Serialize(MmpDocumentSerializer.Capture(
            session.Document, range, session.ShowGrid, session.ShowAxes));
    }

    private string CurrentDocumentFingerprint() => DocumentFingerprint(_activeSession);

    private void RecalculateDocumentDirty()
    {
        _documentDirty = _cleanDocumentFingerprint is null
            || !string.Equals(CurrentDocumentFingerprint(), _cleanDocumentFingerprint, StringComparison.Ordinal);
        UpdateWindowTitle();
    }

    public MainWindow()
    {
        _eventLog = new SessionEventLog();
        _activeSession = CreateDocumentSession();
        _documents.Add(_activeSession);
        InitializeComponent();
        BindActiveDocument();
        UpdateLanguageMenuChecks();
        UpdateUndoRedoState();
        UpdateActiveEngineUiState();
        UpdateWindowTitle();
        PlotView.UserRangeChanged += PlotView_UserRangeChanged;
        PlotView.WorldClicked += PlotView_WorldClicked;
        PlotView.MiddleClickConfirmed += PlotView_MiddleClickConfirmed;
        PlotView.CandidateClicked += PlotView_CandidateClicked;
        PlotView.ObjectClicked += PlotView_ObjectClicked;
        PlotView.SelectionRequested += PlotView_SelectionRequested;
        PlotView.PointDragCompleted += PlotView_PointDragCompleted;
        PlotView.SegmentDragCompleted += PlotView_SegmentDragCompleted;
        PlotView.ConstructionAxisReferences = [_xAxisReference, _yAxisReference];
        _viewReplotTimer.Tick += ViewReplotTimer_Tick;
    }

    private void LanguageMenuItem_Click(object sender, RoutedEventArgs e)
    {
        if (sender is not MenuItem { Tag: string tag })
            return;

        var preference = tag switch
        {
            "en" => UiLanguagePreference.English,
            "ja" => UiLanguagePreference.Japanese,
            _ => UiLanguagePreference.Automatic
        };
        LocalizationService.SetPreference(preference);
        UpdateLanguageMenuChecks();

        // KindLabel/Summaryはgetterでlocalization resourceを引くため，
        // ItemsControlだけ明示的に再評価する。Documentそのものは変更しない。
        ObjectList.Items.Refresh();
        CommandFirstBox.Items.Refresh();
        CommandSecondBox.Items.Refresh();
        FeatureFormulaBox.Items.Refresh();
        CircleCenterBox.Items.Refresh();
        CirclePointBox.Items.Refresh();
        NewCircleCenterBox.Items.Refresh();
        UpdateWindowTitle();
        UpdateSelectionState();
        ApplyConstructionCommandLocalization();
        StatusText.Text = L("LanguageChanged");
    }

    private void UpdateLanguageMenuChecks()
    {
        if (LanguageAutomaticMenuItem is null)
            return;
        LanguageAutomaticMenuItem.IsChecked = LocalizationService.Preference == UiLanguagePreference.Automatic;
        LanguageEnglishMenuItem.IsChecked = LocalizationService.Preference == UiLanguagePreference.English;
        LanguageJapaneseMenuItem.IsChecked = LocalizationService.Preference == UiLanguagePreference.Japanese;
    }

    private void ApplyConstructionCommandLocalization()
    {
        switch (_constructionCommand)
        {
            case ConstructionCommandKind.FeaturePoints:
                CommandTitleText.Text = L("CommandFeatureTitle");
                CommandInstructionText.Text = L("CommandFeatureInstruction");
                break;
            case ConstructionCommandKind.Intersection:
                CommandTitleText.Text = L("CommandIntersectionTitle");
                CommandInstructionText.Text = L("CommandIntersectionInstruction");
                CommandFirstLabel.Text = L("CommandObject1");
                CommandSecondLabel.Text = L("CommandObject2");
                break;
            case ConstructionCommandKind.LineThroughTwoPoints:
                CommandTitleText.Text = L("CommandLineTwoPointsTitle");
                CommandInstructionText.Text = L("CommandLineTwoPointsInstruction");
                CommandFirstLabel.Text = L("CommandPoint1");
                CommandSecondLabel.Text = L("CommandPoint2");
                break;
            case ConstructionCommandKind.LineParallelThroughPoint:
                CommandTitleText.Text = L("CommandLineParallelTitle");
                CommandInstructionText.Text = L("CommandLineParallelInstruction");
                CommandFirstLabel.Text = L("Point");
                CommandSecondLabel.Text = L("CommandParallelTo");
                break;
            case ConstructionCommandKind.LinePerpendicularThroughPoint:
                CommandTitleText.Text = L("CommandLinePerpendicularTitle");
                CommandInstructionText.Text = L("CommandLinePerpendicularInstruction");
                CommandFirstLabel.Text = L("Point");
                CommandSecondLabel.Text = L("CommandPerpendicularTo");
                break;
            case ConstructionCommandKind.LineTangentThroughPoint:
                CommandTitleText.Text = L("CommandLineTangentTitle");
                CommandInstructionText.Text = L("CommandLineTangentInstruction");
                CommandFirstLabel.Text = L("Point");
                CommandSecondLabel.Text = L("CommandTangentTo");
                break;
            case ConstructionCommandKind.LineCommonTangent:
                CommandTitleText.Text = L("CommandCommonTangentTitle");
                CommandInstructionText.Text = L("CommandCommonTangentInstruction");
                CommandFirstLabel.Text = L("CommandTangentTo1");
                CommandSecondLabel.Text = L("CommandTangentTo2");
                break;
            case ConstructionCommandKind.CircleCenterTangent:
                CommandTitleText.Text = L("CommandCircleCenterTangentTitle");
                CommandInstructionText.Text = L("CommandCircleCenterTangentInstruction");
                CommandFirstLabel.Text = L("Center");
                CommandSecondLabel.Text = L("CommandTangentTo");
                break;
            case ConstructionCommandKind.CircleThreeConstraints:
                CommandTitleText.Text = L("CommandCircleThreeTitle");
                CommandInstructionText.Text = L("CommandCircleThreeInstruction");
                break;
        }
    }

    private async void Window_Loaded(object sender, RoutedEventArgs e)
    {
        // 初期表示でも1:1を保ったまま描画領域全体を使うよう，現在の実サイズへ合わせる。
        PlotView.Range = PlotView.FitRangeToViewport(InitialViewRange);
        _activeSession.ViewRange = PlotView.Range;
        UpdateRangeBoxes(PlotView.Range);

        if (await StartActiveEngineAsync())
        {
            // 起動時は作例をDocumentへ混ぜず，空のUntitled documentから始める。
            ObjectList.UnselectAll();
            UpdateSelectionState();
            RefreshViewport();
            _eventLog.Write("APP", $"Initial document: {DocumentDisplayName(_activeSession)}");
            SetDocumentClean(null);
            ClearUndoHistory();
        }
    }


    private void DocumentItems_CollectionChanged(object? sender, NotifyCollectionChangedEventArgs e)
    {
        if (e.OldItems is not null)
            foreach (DocumentItem item in e.OldItems)
                item.PropertyChanged -= DocumentItem_PropertyChanged;
        if (e.NewItems is not null)
            foreach (DocumentItem item in e.NewItems)
                item.PropertyChanged += DocumentItem_PropertyChanged;
        if (!_suppressDirtyTracking)
            MarkDocumentDirty();
    }

    private void DocumentItem_PropertyChanged(object? sender, PropertyChangedEventArgs e)
    {
        if (_suppressDirtyTracking || sender is not DocumentItem item)
            return;
        var semanticChange = e.PropertyName switch
        {
            nameof(DocumentItem.IsVisible) or nameof(DocumentItem.ColorArgb) => true,
            nameof(FormulaDocumentItem.FunctionName) or nameof(FormulaDocumentItem.Expression)
                or nameof(FormulaDocumentItem.Variable) when item is FormulaDocumentItem => true,
            nameof(ParametricDocumentItem.CurveName) or nameof(ParametricDocumentItem.XExpression)
                or nameof(ParametricDocumentItem.YExpression) or nameof(ParametricDocumentItem.Parameter)
                or nameof(ParametricDocumentItem.Lower) or nameof(ParametricDocumentItem.Upper)
                when item is ParametricDocumentItem => true,
            nameof(GeometryDocumentItem.Snapshot) when item is GeometryDocumentItem => true,
            _ => false
        };
        if (semanticChange)
            MarkDocumentDirty();
    }

    private void MarkDocumentDirty()
    {
        if (_documentDirty)
            return;
        _documentDirty = true;
        UpdateWindowTitle();
    }

    private void SetDocumentClean(string? path) => SetDocumentClean(_activeSession, path);

    private void SetDocumentClean(DocumentSession session, string? path)
    {
        session.FilePath = path;
        session.CleanFingerprint = DocumentFingerprint(session);
        session.IsDirty = false;
        if (ReferenceEquals(session, _activeSession))
            UpdateWindowTitle();
    }

    private void UpdateWindowTitle()
    {
        var name = DocumentDisplayName(_activeSession);
        Title = $"mmPlot — {name}{(_documentDirty ? " *" : string.Empty)}";
        RefreshWindowMenu();
    }

    private async void UndoMenuItem_Click(object sender, RoutedEventArgs e) =>
        await UndoAsync();

    private async void RedoMenuItem_Click(object sender, RoutedEventArgs e) =>
        await RedoAsync();

    private void RepeatLastCommandMenuItem_Click(object sender, RoutedEventArgs e) =>
        RepeatLastCommand();

    private Task UndoAsync() => RestoreHistorySnapshotAsync(redo: false);

    private Task RedoAsync() => RestoreHistorySnapshotAsync(redo: true);

    private async Task RestoreHistorySnapshotAsync(bool redo)
    {
        if (_historyRestoring || _engineRestarting || _activeDocumentOperations != 0
            || _plotBusy || _engine.Hello is null)
            return;

        CommitEditor();
        var snapshot = redo ? _undoManager.RedoTarget : _undoManager.UndoTarget;
        if (snapshot is null)
        {
            UpdateUndoRedoState();
            return;
        }

        var logAction = redo ? "Redo" : "Undo";
        var current = CaptureHistorySnapshot();
        _historyRestoring = true;
        UpdateUndoRedoState();
        _viewReplotTimer.Stop();
        CancelPlot();
        _commandQueryCancellation?.Cancel();
        PlotView.CancelInteraction();
        SetToolMode(PlotToolMode.Pointer);

        try
        {
            // 復元先の定義がEngineに受理されるまでは，文書と両履歴を変更しない。
            var restored = new PlotDocument();
            MmpDocumentSerializer.RestoreItems(restored, snapshot.Document);
            await ReplaceEngineGeometryAsync(restored);

            _suppressDirtyTracking = true;
            _suppressSelectionChanged = true;
            try
            {
                _editingItem = null;
                _unselectedEditingItem = null;
                ObjectList.UnselectAll();
                _successfulFormulaGroupSignatures.Clear();
                _document.Clear();
                foreach (var item in restored.Items)
                    _document.Items.Add(item);
                _document.RebuildAllocators();

                foreach (var id in snapshot.SelectedObjectIds)
                    if (_document.Items.FirstOrDefault(item => item.Id == id) is { } item)
                        ObjectList.SelectedItems.Add(item);
            }
            finally
            {
                _suppressSelectionChanged = false;
                _suppressDirtyTracking = false;
            }

            if (redo)
                _undoManager.TryRedo(current, out _);
            else
                _undoManager.TryUndo(current, out _);
            RecalculateDocumentDirty();
            UpdateSelectionState();
            RefreshViewport();
            await ForceReplotAllAsync();
            _eventLog.Write(
                "UI",
                $"{logAction}: items={_document.Items.Count}, undo={_undoManager.UndoCount}, redo={_undoManager.RedoCount}");
            StatusText.Text = L(redo ? "RedoStatus" : "UndoStatus");
        }
        catch (Exception exception)
        {
            _eventLog.Write("ERROR", $"{logAction} failed: {exception.GetType().Name}: {exception.Message}");
            StatusText.Text = exception.Message;
        }
        finally
        {
            _historyRestoring = false;
            UpdateUndoRedoState();
        }
    }

    private async Task ReplaceEngineGeometryAsync(PlotDocument replacement)
    {
        // Clearから復元完了までの間に，別の編集がEngineへ割り込まないようにする。
        var wasEnabled = IsEnabled;
        IsEnabled = false;
        try
        {
            await _engine.ClearGeometryAsync();
            try
            {
                await RestoreGeometryDefinitionsAsync(replacement, updateSnapshots: true);
            }
            catch
            {
                // 途中まで復元された図形を破棄し，変更していない文書から戻す。
                try
                {
                    await _engine.ClearGeometryAsync();
                    await RestoreGeometryDefinitionsAsync(_document, updateSnapshots: false);
                }
                catch (Exception exception)
                {
                    _eventLog.Write("ERROR", $"Geometry rollback failed: {exception.Message}");
                }
                throw;
            }
        }
        finally
        {
            IsEnabled = wasEnabled;
        }
    }

    private bool ConfirmDiscardUnsavedChanges() => ConfirmDiscardUnsavedChanges(_activeSession);

    private bool ConfirmDiscardUnsavedChanges(DocumentSession session)
    {
        if (!session.IsDirty)
            return true;
        var result = MessageBox.Show(
            this,
            LF("SaveChangesPrompt", DocumentDisplayName(session)),
            "mmPlot",
            MessageBoxButton.YesNoCancel,
            MessageBoxImage.Question);
        if (result == MessageBoxResult.Cancel)
            return false;
        if (result == MessageBoxResult.No)
            return true;
        return SaveDocument(session, false);
    }

    private async void NewDocumentMenuItem_Click(object sender, RoutedEventArgs e)
    {
        CommitEditor();
        var session = CreateDocumentSession();
        _documents.Add(session);
        await ActivateDocumentAsync(session);

        _suppressDirtyTracking = true;
        try
        {
            session.ViewRange = PlotView.FitRangeToViewport(InitialViewRange);
            PlotView.Range = session.ViewRange;
            UpdateRangeBoxes(session.ViewRange);
        }
        finally
        {
            _suppressDirtyTracking = false;
        }

        var engineStarted = await StartActiveEngineAsync();
        SetDocumentClean(session, null);
        session.UndoManager.Clear();
        UpdateUndoRedoState();
        RefreshViewport();
        if (engineStarted)
            StatusText.Text = LF("NewDocumentStatusNamed", DocumentDisplayName(session));
    }

    private async void OpenDocumentMenuItem_Click(object sender, RoutedEventArgs e)
    {
        CommitEditor();
        var dialog = new OpenFileDialog
        {
            Title = L("OpenDocumentTitle"),
            Filter = L("MmpFilter"),
            DefaultExt = ".mmp",
            CheckFileExists = true,
            Multiselect = true
        };
        if (dialog.ShowDialog(this) != true)
            return;

        foreach (var fileName in dialog.FileNames)
            await OpenDocumentPathAsync(fileName);
    }

    private async Task OpenDocumentPathAsync(string fileName)
    {
        if (FindOpenDocumentByPath(fileName) is { } alreadyOpen)
        {
            await ActivateDocumentAsync(alreadyOpen);
            StatusText.Text = L("DocumentAlreadyOpen");
            return;
        }

        DocumentSession? session = null;
        var previous = _activeSession;
        try
        {
            var json = await File.ReadAllTextAsync(fileName);
            var data = MmpDocumentSerializer.Deserialize(json);

            session = CreateDocumentSession();
            MmpDocumentSerializer.RestoreItems(session.Document, data);
            session.ViewRange = MmpDocumentSerializer.ViewRange(data);
            session.ShowGrid = data.View.ShowGrid;
            session.ShowAxes = data.View.ShowAxes;
            _documents.Add(session);
            await ActivateDocumentAsync(session);
            using var operation = new ActiveDocumentOperation(this);
            if (!await StartActiveEngineAsync())
                throw new InvalidOperationException(L("EngineNotConnected"));

            _suppressDirtyTracking = true;
            try
            {
                PlotView.Range = session.ViewRange;
                UpdateRangeBoxes(session.ViewRange);
                var restored = await RestoreGeometryToEngineAsync();
                RefreshViewport();
                ClearObjectSelection();
                await ForceReplotAllAsync();
                _eventLog.Write("FILE", $"Opened {fileName}; document={session.Id}; items={_document.Items.Count}; geometryRestored={restored}");
            }
            finally
            {
                _suppressDirtyTracking = false;
            }

            SetDocumentClean(session, CanonicalDocumentPath(fileName));
            session.UndoManager.Clear();
            UpdateUndoRedoState();
            StatusText.Text = LF("OpenedStatus", Path.GetFileName(fileName));
        }
        catch (Exception exception)
        {
            _suppressDirtyTracking = false;
            if (_closingConfirmed)
                return;
            if (session is not null)
            {
                if (ReferenceEquals(_activeSession, session))
                    await ActivateDocumentAsync(previous);
                _documents.Remove(session);
                await session.DisposeAsync();
            }
            MessageBox.Show(this, exception.Message, L("OpenFailed"), MessageBoxButton.OK, MessageBoxImage.Error);
            StatusText.Text = L("OpenFailedStatus");
        }
    }

    private void SaveDocumentMenuItem_Click(object sender, RoutedEventArgs e)
    {
        CommitEditor();
        SaveDocument(false);
    }

    private void SaveAsDocumentMenuItem_Click(object sender, RoutedEventArgs e)
    {
        CommitEditor();
        SaveDocument(true);
    }

    private void SaveAllDocumentsMenuItem_Click(object sender, RoutedEventArgs e)
    {
        CommitEditor();
        SaveActiveDocumentUiState();
        if (SaveAllDocuments())
            StatusText.Text = L("SaveAllStatus");
    }

    private bool SaveAllDocuments()
    {
        foreach (var session in _documents.ToArray())
        {
            if (!session.IsDirty)
                continue;
            if (!SaveDocument(session, false))
                return false;
        }
        return true;
    }

    private bool SaveDocument(bool saveAs) => SaveDocument(_activeSession, saveAs);

    private bool SaveDocument(DocumentSession session, bool saveAs)
    {
        if (ReferenceEquals(session, _activeSession))
            SaveActiveDocumentUiState();

        var path = session.FilePath;
        if (saveAs || string.IsNullOrWhiteSpace(path))
        {
            var dialog = new SaveFileDialog
            {
                Title = L("SaveDocumentTitle"),
                Filter = L("MmpFilter"),
                DefaultExt = ".mmp",
                AddExtension = true,
                FileName = string.IsNullOrWhiteSpace(path)
                    ? $"{DocumentDisplayName(session)}.mmp"
                    : Path.GetFileName(path)
            };
            if (dialog.ShowDialog(this) != true)
                return false;
            path = CanonicalDocumentPath(dialog.FileName);
        }
        else
        {
            path = CanonicalDocumentPath(path);
        }

        if (FindOpenDocumentByPath(path!, session) is not null)
        {
            MessageBox.Show(
                this,
                L("DocumentPathAlreadyOpen"),
                "mmPlot",
                MessageBoxButton.OK,
                MessageBoxImage.Warning);
            return false;
        }

        try
        {
            var data = MmpDocumentSerializer.Capture(
                session.Document, session.ViewRange, session.ShowGrid, session.ShowAxes);
            var json = MmpDocumentSerializer.Serialize(data);
            var directory = Path.GetDirectoryName(path!)!;
            Directory.CreateDirectory(directory);
            var tempPath = Path.Combine(directory, $".{Path.GetFileName(path)}.{Guid.NewGuid():N}.tmp");
            try
            {
                File.WriteAllText(tempPath, json);
                File.Move(tempPath, path!, true);
            }
            finally
            {
                if (File.Exists(tempPath))
                    File.Delete(tempPath);
            }
            SetDocumentClean(session, path);
            _eventLog.Write("FILE", $"Saved {path}; document={session.Id}; items={session.Document.Items.Count}");
            if (ReferenceEquals(session, _activeSession))
                StatusText.Text = LF("SavedStatus", Path.GetFileName(path));
            return true;
        }
        catch (Exception exception)
        {
            MessageBox.Show(this, exception.Message, L("SaveFailed"), MessageBoxButton.OK, MessageBoxImage.Error);
            if (ReferenceEquals(session, _activeSession))
                StatusText.Text = L("SaveFailedStatus");
            return false;
        }
    }

    private async void CloseCurrentDocumentMenuItem_Click(object sender, RoutedEventArgs e) =>
        await CloseDocumentsAsync([_activeSession], saveBeforeClose: false);

    private async void SaveAndCloseCurrentDocumentMenuItem_Click(object sender, RoutedEventArgs e) =>
        await CloseDocumentsAsync([_activeSession], saveBeforeClose: true);

    private async void CloseAllDocumentsMenuItem_Click(object sender, RoutedEventArgs e) =>
        await CloseDocumentsAsync(_documents.ToArray(), saveBeforeClose: false);

    private async void SaveAllAndCloseDocumentsMenuItem_Click(object sender, RoutedEventArgs e) =>
        await CloseDocumentsAsync(_documents.ToArray(), saveBeforeClose: true);

    private async void CloseSelectedDocumentsMenuItem_Click(object sender, RoutedEventArgs e)
    {
        var sessions = _documents.ToArray();
        var labels = sessions.Select(DocumentDialogLabel).ToArray();
        var dialog = new DocumentSelectionDialog(
            L("CloseDocumentsTitle"),
            L("CloseDocumentsInstruction"),
            L("CloseSelected"),
            L("Cancel"),
            labels,
            allowMultiple: true,
            selectedIndex: Array.IndexOf(sessions, _activeSession))
        {
            Owner = this
        };
        if (dialog.ShowDialog() != true)
            return;
        var selected = dialog.SelectedIndices.Select(index => sessions[index]).ToArray();
        await CloseDocumentsAsync(selected, saveBeforeClose: false);
    }

    private async Task CloseDocumentsAsync(IReadOnlyCollection<DocumentSession> requested, bool saveBeforeClose)
    {
        // 非同期の削除・復元を反映した後の状態で保存の要否を判定する。
        while (_activeDocumentOperations != 0 || _committingCommand || _engineRestarting || _historyRestoring)
            await Task.Delay(10);
        if (_closingConfirmed)
            return;
        var targets = requested.Where(_documents.Contains).Distinct().ToArray();
        if (targets.Length == 0)
            return;

        CommitEditor();
        SaveActiveDocumentUiState();
        foreach (var session in targets)
        {
            if (saveBeforeClose)
            {
                if (session.IsDirty && !SaveDocument(session, false))
                    return;
            }
            else if (!ConfirmDiscardUnsavedChanges(session))
            {
                return;
            }
        }

        var targetSet = targets.ToHashSet();
        var remaining = _documents.Where(session => !targetSet.Contains(session)).ToList();
        DocumentSession? replacement = null;
        if (remaining.Count == 0)
        {
            // MainWindow実装は常にactive Documentを持つ。全閉じの後だけ空の新規Documentを用意する。
            replacement = CreateDocumentSession();
            _documents.Add(replacement);
            remaining.Add(replacement);
        }

        if (targetSet.Contains(_activeSession))
        {
            var next = remaining[^1];
            await ActivateDocumentAsync(next);
            if (replacement is not null)
            {
                _suppressDirtyTracking = true;
                try
                {
                    replacement.ViewRange = PlotView.FitRangeToViewport(InitialViewRange);
                    PlotView.Range = replacement.ViewRange;
                    UpdateRangeBoxes(replacement.ViewRange);
                }
                finally
                {
                    _suppressDirtyTracking = false;
                }
                await StartActiveEngineAsync();
                SetDocumentClean(replacement, null);
            }
        }

        foreach (var session in targets)
        {
            _documents.Remove(session);
            UnbindDocument(session);
        }
        try
        {
            await Task.WhenAll(targets.Select(session => session.DisposeAsync().AsTask()));
        }
        catch (Exception exception)
        {
            _eventLog.Write("ERROR", $"Document Engine shutdown failed: {exception.Message}");
        }
        foreach (var session in targets)
            _eventLog.Write("APP", $"Document closed: {session.Id}");

        UpdateWindowTitle();
        UpdateUndoRedoState();
        RefreshViewport();
    }

    private string DocumentDialogLabel(DocumentSession session)
    {
        var dirty = session.IsDirty ? " *" : string.Empty;
        if (string.IsNullOrWhiteSpace(session.FilePath))
            return DocumentDisplayName(session) + dirty;
        return $"{DocumentDisplayName(session)}{dirty}    {session.FilePath}";
    }

    private void RefreshWindowMenu()
    {
        if (WindowMenuItem is null)
            return;

        WindowMenuItem.Items.Clear();
        // 履歴ではなく，現在open中のDocumentだけを表示する。
        // 直接shortcutはopen順の末尾10件まで。全件一覧はDocument数に関係なく常設する。
        var visible = _documents.Skip(Math.Max(0, _documents.Count - 10)).ToArray();
        var duplicateNames = _documents
            .GroupBy(DocumentDisplayName, StringComparer.CurrentCultureIgnoreCase)
            .Where(group => group.Count() > 1)
            .Select(group => group.Key)
            .ToHashSet(StringComparer.CurrentCultureIgnoreCase);

        foreach (var session in visible)
        {
            var documentNumber = _documents.IndexOf(session) + 1;
            var displayName = DocumentDisplayName(session);
            var disambiguation = duplicateNames.Contains(displayName) && !string.IsNullOrWhiteSpace(session.FilePath)
                ? $" — {Path.GetDirectoryName(session.FilePath)}"
                : string.Empty;
            var item = new MenuItem
            {
                Header = $"{documentNumber}. {displayName}{(session.IsDirty ? " *" : string.Empty)}{disambiguation}",
                IsCheckable = true,
                IsChecked = ReferenceEquals(session, _activeSession),
                Tag = session,
                ToolTip = session.FilePath
            };
            item.Click += WindowDocumentMenuItem_Click;
            WindowMenuItem.Items.Add(item);
        }

        if (WindowMenuItem.Items.Count > 0)
            WindowMenuItem.Items.Add(new Separator());

        // 子項目を常設しておく。空MenuItemだとWPFはマウスクリックでsubmenuを開かない場合がある。
        var change = new MenuItem { Header = L("MenuChangeWindow") };
        change.Click += ChangeWindowMenuItem_Click;
        WindowMenuItem.Items.Add(change);
    }

    private async void WindowDocumentMenuItem_Click(object sender, RoutedEventArgs e)
    {
        if (sender is MenuItem { Tag: DocumentSession session })
            await ActivateDocumentAsync(session);
    }

    private async void ChangeWindowMenuItem_Click(object sender, RoutedEventArgs e)
    {
        var sessions = _documents.ToArray();
        var labels = sessions.Select(DocumentDialogLabel).ToArray();
        var dialog = new DocumentSelectionDialog(
            L("WindowChangeTitle"),
            L("WindowChangeInstruction"),
            L("Select"),
            L("Cancel"),
            labels,
            allowMultiple: false,
            selectedIndex: Array.IndexOf(sessions, _activeSession))
        {
            Owner = this
        };
        if (dialog.ShowDialog() != true || dialog.SelectedIndices.Count == 0)
            return;
        await ActivateDocumentAsync(sessions[dialog.SelectedIndices[0]]);
    }

    private async void ExportDocumentMenuItem_Click(object sender, RoutedEventArgs e)
    {
        if (_exportInProgress)
            return;
        _exportInProgress = true;
        try
        {
            await ExportDocumentAsync();
        }
        catch (Exception exception)
        {
            _eventLog.Write("ERROR", $"Graphics export failed: {exception.GetType().Name}: {exception.Message}");
            MessageBox.Show(this, exception.Message, L("ExportFailed"), MessageBoxButton.OK, MessageBoxImage.Error);
            StatusText.Text = L("ExportFailedStatus");
        }
        finally
        {
            PlotView.CancelExportRangeSelection();
            _exportInProgress = false;
        }
    }

    private async Task ExportDocumentAsync()
    {
        CommitEditor();
        if (_engine.Hello is null)
        {
            MessageBox.Show(this, L("EngineNotConnected"), L("ExportTitle"), MessageBoxButton.OK, MessageBoxImage.Warning);
            return;
        }
        if ((_engine.Hello.Capabilities & McepCapability.GraphicsExport) == 0)
        {
            MessageBox.Show(this, L("EngineNoGraphicsExport"), L("ExportTitle"), MessageBoxButton.OK, MessageBoxImage.Warning);
            return;
        }

        var sourceDocument = _activeSession;
        ExportGraphicsDialogDraft? draft = null;
        PlotViewRange? rectangle = null;
        ExportGraphicsDialogSettings settings;
        while (true)
        {
            var optionsDialog = new ExportGraphicsDialog(
                PlotView.Range, CurrentPlotPoints, draft, rectangle) { Owner = this };
            if (optionsDialog.ShowDialog() != true)
                return;
            if (optionsDialog.RectangleSelectionRequested)
            {
                draft = optionsDialog.Draft;
                StatusText.Text = L("ExportSelectInstruction");
                rectangle = await PlotView.SelectExportRangeAsync();
                if (_closingConfirmed || !ReferenceEquals(sourceDocument, _activeSession))
                    return;
                StatusText.Text = rectangle is null ? L("Cancelled") : L("ExportTitle");
                continue;
            }
            if (optionsDialog.Settings is not { } chosen)
                return;
            settings = chosen;
            break;
        }

        var (filter, defaultExtension, formatName) = settings.Format switch
        {
            GraphicsExportFormat.Eps => (L("ExportFilterEps"), ".eps", "EPS"),
            GraphicsExportFormat.Pdf => (L("ExportFilterPdf"), ".pdf", "PDF"),
            GraphicsExportFormat.Png => (L("ExportFilterPng"), ".png", "PNG"),
            GraphicsExportFormat.Webp => (L("ExportFilterWebp"), ".webp", "WebP"),
            _ => (L("ExportFilterSvg"), ".svg", "SVG")
        };
        var baseName = string.IsNullOrWhiteSpace(_documentPath)
            ? L("Untitled")
            : Path.GetFileNameWithoutExtension(_documentPath);
        var fileDialog = new SaveFileDialog
        {
            Title = LF("ExportFormatTitle", formatName),
            Filter = filter + "|" + L("AllFilesFilter"),
            DefaultExt = defaultExtension,
            AddExtension = true,
            // 拡張子を補った実際の出力先に対して，この後で一度だけ上書きを確認する。
            OverwritePrompt = false,
            FileName = baseName + defaultExtension
        };
        string exportPath;
        while (true)
        {
            if (fileDialog.ShowDialog(this) != true)
                return;
            exportPath = CanonicalDocumentPath(fileDialog.FileName);
            if (!string.Equals(Path.GetExtension(exportPath), defaultExtension, StringComparison.OrdinalIgnoreCase))
                exportPath += defaultExtension;

            if (FindOpenDocumentByPath(exportPath) is not null)
            {
                MessageBox.Show(this, LF("ExportDocumentPathInUse", exportPath), L("ExportTitle"),
                    MessageBoxButton.OK, MessageBoxImage.Warning);
                continue;
            }
            if (!File.Exists(exportPath)
                || MessageBox.Show(this, LF("ExportOverwritePrompt", exportPath), L("ExportTitle"),
                    MessageBoxButton.YesNo, MessageBoxImage.Question, MessageBoxResult.No) == MessageBoxResult.Yes)
                break;
        }

        var objects = new List<GraphicsExportObject>();
        foreach (var item in _document.Items.Where(item => item.IsVisible))
        {
            switch (item)
            {
                case FormulaDocumentItem formula:
                    objects.Add(new GraphicsExportObject(
                        GraphicsExportObjectKind.Function,
                        formula.Id,
                        formula.ColorArgb,
                        Expression: formula.Expression,
                        Variable: formula.Variable));
                    break;
                case ParametricDocumentItem parametric:
                    objects.Add(new GraphicsExportObject(
                        GraphicsExportObjectKind.Parametric,
                        parametric.Id,
                        parametric.ColorArgb,
                        XExpression: parametric.XExpression,
                        YExpression: parametric.YExpression,
                        Parameter: parametric.Parameter,
                        Lower: parametric.Lower,
                        Upper: parametric.Upper));
                    break;
                case GeometryDocumentItem geometry
                    when settings.ShowPoints || geometry.IsHoleMarker
                        || geometry.Snapshot.Value is not GeometryPointGeometry:
                    objects.Add(new GraphicsExportObject(
                        GraphicsExportObjectKind.Geometry,
                        geometry.Id,
                        geometry.ColorArgb,
                        IsHoleMarker: geometry.IsHoleMarker));
                    break;
            }
        }

        var request = new GraphicsExportRequest(
            exportPath,
            settings.Format,
            settings.Range,
            settings.WidthMm,
            settings.HeightMm,
            settings.PlotPoints,
            0,
            settings.ShowGrid,
            settings.ShowAxes,
            settings.Dpi,
            settings.Antialiasing,
            settings.Background,
            settings.BlackOnWhite,
            objects,
            settings.Format == GraphicsExportFormat.Pdf
                ? $"mmPlot {Assembly.GetExecutingAssembly().GetName().Version?.ToString(3) ?? "development"}"
                : null);

        StatusText.Text = LF("ExportingStatus", formatName);
        try
        {
            var result = await _engine.ExportGraphicsAsync(request);
            _eventLog.Write("FILE", $"Exported {formatName}: {result.Path}; bytes={result.BytesWritten}; objects={objects.Count}");
            StatusText.Text = LF("ExportedStatus", Path.GetFileName(result.Path), result.BytesWritten);
        }
        catch (Exception exception)
        {
            _eventLog.Write("ERROR", $"Graphics export failed: {exception.GetType().Name}: {exception.Message}");
            MessageBox.Show(this, exception.Message, L("ExportFailed"), MessageBoxButton.OK, MessageBoxImage.Error);
            StatusText.Text = L("ExportFailedStatus");
        }
    }

    private async Task ResetDocumentAsync(bool clearItems = true)
    {
        using var operation = new ActiveDocumentOperation(this);
        _viewReplotTimer.Stop();
        CancelPlot();
        _commandQueryCancellation?.Cancel();
        PlotView.CancelInteraction();
        SetToolMode(PlotToolMode.Pointer);
        try
        {
            if (_engine.Hello is not null)
                await _engine.ClearGeometryAsync();
        }
        catch (Exception exception)
        {
            _eventLog.Write("ERROR", $"Geometry clear failed while resetting document: {exception.Message}");
        }

        if (clearItems)
        {
            _suppressDirtyTracking = true;
            try { _document.Clear(); }
            finally { _suppressDirtyTracking = false; }
        }
        _editingItem = null;
        _unselectedEditingItem = null;
        ObjectList.SelectedItems.Clear();
        UpdateSelectionState();
        RefreshViewport();
    }

    private void ExitMenuItem_Click(object sender, RoutedEventArgs e) => Close();

    private void Window_Closing(object? sender, CancelEventArgs e)
    {
        if (_closingConfirmed)
            return;

        CommitEditor();
        SaveActiveDocumentUiState();
        foreach (var session in _documents.ToArray())
        {
            if (!ConfirmDiscardUnsavedChanges(session))
            {
                e.Cancel = true;
                return;
            }
        }

        _closingConfirmed = true;
        PlotView.CancelExportRangeSelection();
        _viewReplotTimer.Stop();
        CancelPlot();
        _commandQueryCancellation?.Cancel();
        try
        {
            Task.WhenAll(_documents.Select(session => session.DisposeAsync().AsTask()))
                .GetAwaiter().GetResult();
        }
        catch { }
    }


    private void AddObjectButton_Click(object sender, RoutedEventArgs e)
    {
        var menu = AddObjectButton.ContextMenu;
        if (menu is null)
            return;
        menu.PlacementTarget = AddObjectButton;
        menu.IsOpen = true;
    }

    private void AddFunctionButton_Click(object sender, RoutedEventArgs e) =>
        InvokeRepeatableCommand(RepeatableCommandKind.AddFunction);

    private void AddFunctionObjectMenuItem_Click(object sender, RoutedEventArgs e) =>
        InvokeRepeatableCommand(RepeatableCommandKind.AddFunction);

    private void AddFunctionObject()
    {
        CommitEditor();
        SetToolMode(PlotToolMode.Pointer);

        // FunctionはCartesian y=f(x)として扱う。独立変数xはUIでは固定で，
        // 新規追加時は空の式だけを作り，そのままExpressionへ入力を移す。
        var historyBefore = CaptureHistorySnapshot();
        var item = _document.AddFormula(string.Empty, "x");
        BeginUnselectedItemEditor(item);
        RecordHistoryChange(historyBefore);
        _eventLog.Write("UI", $"Function add: {item.FunctionName}(x)");
        StatusText.Text = LF("FunctionEnterExpression", item.FunctionName);

        _ = Dispatcher.InvokeAsync(() =>
        {
            ExpressionBox.Focus();
            Keyboard.Focus(ExpressionBox);
        }, DispatcherPriority.Input);
    }

    private void AddParametricObjectMenuItem_Click(object sender, RoutedEventArgs e) =>
        InvokeRepeatableCommand(RepeatableCommandKind.AddParametric);

    private void AddParametricObject()
    {
        if (_engine.Hello is { } hello
            && !hello.Capabilities.HasFlag(McepCapability.PlotParametric))
        {
            StatusText.Text = L("ParametricUnsupported");
            return;
        }

        CommitEditor();
        SetToolMode(PlotToolMode.Pointer);

        var historyBefore = CaptureHistorySnapshot();
        var item = _document.AddParametric();
        BeginUnselectedItemEditor(item);
        RecordHistoryChange(historyBefore);
        _eventLog.Write("UI", $"Parametric add: {item.CurveName}(t)");
        StatusText.Text = LF("ParametricEnterXY", item.CurveName);

        _ = Dispatcher.InvokeAsync(() =>
        {
            ParametricXBox.Focus();
            Keyboard.Focus(ParametricXBox);
        }, DispatcherPriority.Input);
    }

    private void AddPointObjectMenuItem_Click(object sender, RoutedEventArgs e) =>
        InvokeRepeatableCommand(RepeatableCommandKind.FreePoint);

    private void AddSegmentObjectMenuItem_Click(object sender, RoutedEventArgs e) =>
        InvokeRepeatableCommand(RepeatableCommandKind.Segment);

    private void AddCircleObjectMenuItem_Click(object sender, RoutedEventArgs e) =>
        InvokeRepeatableCommand(RepeatableCommandKind.CircleCenterPoint);

    private async void DeleteItemButton_Click(object sender, RoutedEventArgs e) =>
        await DeleteSelectedItemsAsync();

    private async Task DeleteSelectedItemsAsync()
    {
        using var operation = new ActiveDocumentOperation(this);
        var selected = SelectedItems();
        if (selected.Length == 0)
            return;
        var formulaMembershipChanged = selected.Any(item => item is FormulaDocumentItem);

        CommitEditor();
        var historyBefore = CaptureHistorySnapshot();
        _eventLog.Write("UI", $"Delete: {string.Join(", ", selected.Select(DescribeDocumentItem))}");
        _suppressSelectionChanged = true;
        try
        {
            foreach (var item in selected)
            {
                if (!_document.Items.Contains(item))
                    continue;

                if (item is GeometryDocumentItem)
                {
                    var result = await _engine.EraseGeometryCascadeAsync(item.Id);
                    ApplyGeometryMutation(result);
                }
                else
                {
                    _document.Remove(item);
                }
            }

            _editingItem = null;
            StatusText.Text = selected.Length == 1
                ? L("ObjectRemoved")
                : LF("ObjectsRemoved", selected.Length);
        }
        catch (McepException exception)
        {
            StatusText.Text = $"{exception.Error.Category}/{exception.Error.Code}: {exception.Error.Message}";
        }
        catch (Exception exception)
        {
            StatusText.Text = exception.Message;
        }
        finally
        {
            _suppressSelectionChanged = false;
            UpdateSelectionState();
            RefreshViewport();
        }

        RecordHistoryChange(historyBefore);

        if (formulaMembershipChanged && AutoReplotEnabled && _engine.Hello is not null)
            await ForceReplotAllAsync();
    }

    private void ObjectList_SelectionChanged(object sender, SelectionChangedEventArgs e)
    {
        if (_suppressSelectionChanged || _constructionCommand != ConstructionCommandKind.None)
            return;

        CommitEditor();
        _unselectedEditingItem = null;
        _eventLog.Write("UI", $"Selection: {string.Join(", ", SelectedItems().Select(DescribeDocumentItem))}");
        UpdateSelectionState();
    }

    private void ObjectList_PreviewMouseLeftButtonDown(object sender, MouseButtonEventArgs e)
    {
        if (_constructionCommand == ConstructionCommandKind.None)
            return;
        var container = FindAncestor<ListBoxItem>(e.OriginalSource as DependencyObject);
        if (container?.DataContext is not DocumentItem item)
            return;
        if (TryAssignCommandOperand(item))
            e.Handled = true;
    }

    private void ObjectList_PreviewMouseRightButtonDown(object sender, MouseButtonEventArgs e)
    {
        if (_constructionCommand != ConstructionCommandKind.None)
        {
            e.Handled = true;
            return;
        }
        var container = FindAncestor<ListBoxItem>(e.OriginalSource as DependencyObject);
        if (container is null || container.IsSelected)
            return;

        _suppressSelectionChanged = true;
        try
        {
            ObjectList.UnselectAll();
            container.IsSelected = true;
        }
        finally
        {
            _suppressSelectionChanged = false;
        }
        CommitEditor();
        UpdateSelectionState();
    }

    private void ObjectList_ContextMenuOpening(object sender, ContextMenuEventArgs e)
    {
        if (_constructionCommand != ConstructionCommandKind.None)
        {
            e.Handled = true;
            return;
        }
        var selected = SelectedItems();
        var contextMenu = ObjectList.ContextMenu;
        if (contextMenu is null || contextMenu.Items.Count < 3)
            return;
        if (contextMenu.Items[0] is MenuItem replotItem)
            replotItem.IsEnabled = _engine.Hello is not null
                && selected.Any(IsPlotExpressionItem);
        if (contextMenu.Items[1] is MenuItem visibilityItem)
        {
            visibilityItem.IsEnabled = selected.Length != 0;
            visibilityItem.Header = selected.Length != 0 && selected.All(item => item.IsVisible)
                ? L("HideSelected")
                : L("ShowSelected");
        }
        if (contextMenu.Items[2] is MenuItem colorItem)
            colorItem.IsEnabled = selected.Length != 0;
    }


    private void ChangeColorMenuItem_Click(object sender, RoutedEventArgs e)
    {
        var selected = SelectedItems();
        if (selected.Length == 0)
            return;

        // 複数選択時は先頭色を初期値にし，確定色を全選択objectへ適用する。
        var dialog = new ColorPickerDialog(selected[0].ColorArgb)
        {
            Owner = this
        };
        if (dialog.ShowDialog() != true)
            return;

        var argb = dialog.SelectedArgb;
        var historyBefore = CaptureHistorySnapshot();
        _eventLog.Write(
            "UI",
            $"Color #{argb:X8}: {string.Join(", ", selected.Select(DescribeDocumentItem))}");
        foreach (var item in selected)
            item.ColorArgb = argb;
        RecordHistoryChange(historyBefore);

        // 色は描画結果そのものを変えないためEngine再plotは不要。
        RefreshViewport();
        StatusText.Text = selected.Length == 1
            ? LF("ColorChangedOne", DescribeDocumentItem(selected[0]))
            : LF("ColorChangedMany", selected.Length);
    }

    private async void ReplotSelectedMenuItem_Click(object sender, RoutedEventArgs e)
    {
        var plotItems = SelectedItems().Where(IsPlotExpressionItem).ToArray();
        if (plotItems.Length == 0)
            return;
        _eventLog.Write("UI", $"Replot selected: {string.Join(", ", plotItems.Select(DescribeDocumentItem))}");
        await PlotItemsAsync(plotItems, selectedOnly: true, force: true);
    }

    private async void ToggleVisibilityMenuItem_Click(object sender, RoutedEventArgs e)
    {
        var selected = SelectedItems();
        if (selected.Length == 0)
            return;

        var makeVisible = selected.Any(item => !item.IsVisible);
        var historyBefore = CaptureHistorySnapshot();
        _eventLog.Write("UI", $"Visibility {(makeVisible ? "show" : "hide")}: {string.Join(", ", selected.Select(DescribeDocumentItem))}");
        foreach (var item in selected)
            item.IsVisible = makeVisible;
        RecordHistoryChange(historyBefore);

        // Cartesian Function同士のCurveIntersectionはgroup Plotで付与されるため，
        // visible setが変わった時は残りのFunctionも同じ集合で再構築する。
        if (selected.Any(item => item is FormulaDocumentItem) && AutoReplotEnabled)
        {
            await ForceReplotAllAsync();
            return;
        }

        if (makeVisible)
        {
            var plotItems = selected.Where(IsPlotExpressionItem).ToArray();
            if (plotItems.Length != 0 && AutoReplotEnabled)
                await PlotItemsAsync(plotItems, selectedOnly: true, force: false);
            else
            {
                RefreshViewport();
                if (plotItems.Length != 0)
                    StatusText.Text = L("AutoReplotPaused");
            }
        }
        else
        {
            RefreshViewport();
            StatusText.Text = L("HideSelectedStatus");
        }
    }

    private void FunctionNameBox_KeyDown(object sender, KeyEventArgs e)
    {
        if (e.Key != Key.Enter)
            return;
        e.Handled = true;
        CommitEditor();
    }

    private async void ExpressionBox_KeyDown(object sender, KeyEventArgs e)
    {
        if (e.Key != Key.Enter)
            return;
        e.Handled = true;
        var formula = _editingItem as FormulaDocumentItem;
        CommitEditor();
        if (formula is not null && AutoReplotEnabled)
            await PlotItemsAsync([formula], selectedOnly: true, force: false);
        else if (formula is not null)
            StatusText.Text = L("AutoReplotPaused");
    }

    private async void VariableBox_KeyDown(object sender, KeyEventArgs e)
    {
        if (e.Key != Key.Enter)
            return;
        e.Handled = true;
        var formula = _editingItem as FormulaDocumentItem;
        CommitEditor();
        if (formula is not null && AutoReplotEnabled)
            await PlotItemsAsync([formula], selectedOnly: true, force: false);
        else if (formula is not null)
            StatusText.Text = L("AutoReplotPaused");
    }

    private async void ParametricEditor_KeyDown(object sender, KeyEventArgs e)
    {
        if (e.Key != Key.Enter)
            return;
        e.Handled = true;
        var parametric = _editingItem as ParametricDocumentItem;
        CommitEditor();
        if (parametric is not null && AutoReplotEnabled)
            await PlotItemsAsync([parametric], selectedOnly: true, force: false);
        else if (parametric is not null)
            StatusText.Text = L("AutoReplotPaused");
    }

    private async void GeometryEditor_KeyDown(object sender, KeyEventArgs e)
    {
        if (e.Key != Key.Enter)
            return;
        if (sender is ComboBox comboBox && comboBox.IsDropDownOpen)
            return;
        e.Handled = true;
        await ApplyGeometryEditorAsync();
    }

    private void CommitEditor()
    {
        switch (_editingItem)
        {
            case FormulaDocumentItem formula:
                CommitFormulaEditor(formula);
                break;
            case ParametricDocumentItem parametric:
                CommitParametricEditor(parametric);
                break;
        }
    }

    private void CommitFormulaEditor(FormulaDocumentItem formula)
    {
        var historyBefore = CaptureHistorySnapshot();
        var functionName = FunctionNameBox.Text.Trim();
        var expression = ExpressionBox.Text.Trim();
        var variable = formula.Variable;
        var oldFunctionName = formula.FunctionName;
        var oldExpression = formula.Expression;
        var oldVariable = formula.Variable;

        if (_document.IsFormulaNameAvailable(functionName, formula))
        {
            formula.FunctionName = functionName;
        }
        else if (!string.Equals(functionName, formula.FunctionName, StringComparison.Ordinal))
        {
            StatusText.Text = string.IsNullOrWhiteSpace(functionName)
                ? L("FunctionNameEmpty")
                : LF("FunctionNameUsed", functionName);
            FunctionNameBox.Text = formula.FunctionName;
        }

        var nameChanged = !string.Equals(oldFunctionName, formula.FunctionName, StringComparison.Ordinal);
        var plotInputChanged = formula.Expression != expression || formula.Variable != variable;
        if (!plotInputChanged)
        {
            if (nameChanged)
                _eventLog.Write("UI", $"Formula rename: {oldFunctionName} -> {formula.FunctionName}");
            RecordHistoryChange(historyBefore);
            return;
        }

        formula.Expression = expression;
        formula.Variable = variable;
        formula.Error = null;
        _eventLog.Write(
            "UI",
            $"Formula edit: {oldFunctionName}({oldVariable})={oldExpression} -> {formula.FunctionName}({formula.Variable})={formula.Expression}");
        if (AutoReplotEnabled)
            formula.Scene = null;
        formula.InvalidatePlotCache();
        RefreshViewport();
        RecordHistoryChange(historyBefore);
    }

    private void CommitParametricEditor(ParametricDocumentItem parametric)
    {
        var historyBefore = CaptureHistorySnapshot();
        var curveName = ParametricNameBox.Text.Trim();
        var xExpression = ParametricXBox.Text.Trim();
        var yExpression = ParametricYBox.Text.Trim();
        var lower = ParametricLowerBox.Text.Trim();
        var upper = ParametricUpperBox.Text.Trim();
        var oldCurveName = parametric.CurveName;
        var oldX = parametric.XExpression;
        var oldY = parametric.YExpression;
        var oldLower = parametric.Lower;
        var oldUpper = parametric.Upper;

        if (_document.IsParametricNameAvailable(curveName, parametric))
        {
            parametric.CurveName = curveName;
        }
        else if (!string.Equals(curveName, parametric.CurveName, StringComparison.Ordinal))
        {
            StatusText.Text = string.IsNullOrWhiteSpace(curveName)
                ? L("CurveNameEmpty")
                : LF("CurveNameUsed", curveName);
            ParametricNameBox.Text = parametric.CurveName;
        }

        var nameChanged = !string.Equals(oldCurveName, parametric.CurveName, StringComparison.Ordinal);
        var plotInputChanged = parametric.XExpression != xExpression
            || parametric.YExpression != yExpression
            || parametric.Lower != lower
            || parametric.Upper != upper;
        if (!plotInputChanged)
        {
            if (nameChanged)
                _eventLog.Write("UI", $"Parametric rename: {oldCurveName} -> {parametric.CurveName}");
            RecordHistoryChange(historyBefore);
            return;
        }

        parametric.XExpression = xExpression;
        parametric.YExpression = yExpression;
        parametric.Parameter = "t";
        parametric.Lower = lower;
        parametric.Upper = upper;
        parametric.Error = null;
        _eventLog.Write(
            "UI",
            $"Parametric edit: {oldCurveName}(t)={{{oldX},{oldY}}}, t={oldLower}..{oldUpper} -> {parametric.CurveName}(t)={{{parametric.XExpression},{parametric.YExpression}}}, t={parametric.Lower}..{parametric.Upper}");
        if (AutoReplotEnabled)
            parametric.Scene = null;
        parametric.InvalidatePlotCache();
        RefreshViewport();
        RecordHistoryChange(historyBefore);
    }

    private void UpdateSelectionState()
    {
        var selected = SelectedItems();
        SyncViewportInteractionState();
        if (selected.Length == 1)
        {
            _editingItem = selected[0];
            _unselectedEditingItem = null;
        }
        else if (selected.Length == 0
            && _unselectedEditingItem is { } unselectedEditor
            && _document.Items.Contains(unselectedEditor))
        {
            _editingItem = unselectedEditor;
        }
        else
        {
            _editingItem = null;
        }
        if (_toolMode == PlotToolMode.Point)
        {
            ShowPointCreatePanel();
        }
        else if (_toolMode == PlotToolMode.CircleRadius)
        {
            if (_editingItem is GeometryDocumentItem point
                && point.Snapshot.Value is GeometryPointGeometry)
                SetCircleRadiusCenter(point.Id);
            ShowCircleRadiusCreatePanel();
        }
        else if (_constructionCommand == ConstructionCommandKind.None)
        {
            var editorCount = selected.Length == 0 && _editingItem is not null ? 1 : selected.Length;
            LoadEditor(_editingItem, editorCount);
        }
        DeleteItemButton.IsEnabled = selected.Length != 0;
        MoveObjectUpButton.IsEnabled = CanMoveSelectedObjects(-1);
        MoveObjectDownButton.IsEnabled = CanMoveSelectedObjects(+1);
    }

    private void SyncViewportInteractionState()
    {
        PlotView.SelectedObjectIds = _constructionCommand == ConstructionCommandKind.None
            ? SelectedItems().Select(item => item.Id).ToHashSet()
            : new HashSet<ulong>();

        var operands = new HashSet<ulong>();
        if (_constructionCommand == ConstructionCommandKind.CircleThreeConstraints)
        {
            foreach (var box in ThreeConstraintObjectBoxes())
                if (box.SelectedItem is DocumentItem item)
                    operands.Add(item.Id);
        }
        else if (_constructionCommand is ConstructionCommandKind.FeaturePoints or ConstructionCommandKind.CurvePoint)
        {
            if (FeatureFormulaBox.SelectedItem is FormulaDocumentItem formula)
                operands.Add(formula.Id);
        }
        else if (_constructionCommand != ConstructionCommandKind.None)
        {
            if (CommandFirstBox.SelectedItem is DocumentItem first)
                operands.Add(first.Id);
            if (CommandSecondBox.SelectedItem is DocumentItem second)
                operands.Add(second.Id);
        }
        PlotView.ConstructionOperandIds = operands;

        var pickable = new HashSet<ulong>();
        if (_constructionCommand == ConstructionCommandKind.CircleThreeConstraints)
        {
            // 未選択の拘束欄にも，画面クリックから点・接線の種類を自動で設定できるようにする。
            foreach (var item in ThreeConstraintPointOptions().Concat(ThreeConstraintTangentOptions()))
                pickable.Add(item.Id);
        }
        else if (_constructionCommand is ConstructionCommandKind.FeaturePoints or ConstructionCommandKind.CurvePoint)
        {
            foreach (var formula in FeatureFormulaBox.Items.OfType<FormulaDocumentItem>())
                pickable.Add(formula.Id);
        }
        else if (_constructionCommand != ConstructionCommandKind.None)
        {
            foreach (var item in CommandFirstBox.Items.OfType<DocumentItem>())
                pickable.Add(item.Id);
            foreach (var item in CommandSecondBox.Items.OfType<DocumentItem>())
                pickable.Add(item.Id);
        }
        PlotView.ConstructionPickableObjectIds = pickable;
    }

    private bool CanMoveSelectedObjects(int direction)
    {
        var selected = SelectedItems();
        if (selected.Length == 0 || _constructionCommand != ConstructionCommandKind.None)
            return false;
        var selectedSet = selected.ToHashSet();
        if (direction < 0)
        {
            for (var index = 1; index < _document.Items.Count; ++index)
                if (selectedSet.Contains(_document.Items[index])
                    && !selectedSet.Contains(_document.Items[index - 1]))
                    return true;
            return false;
        }

        for (var index = _document.Items.Count - 2; index >= 0; --index)
            if (selectedSet.Contains(_document.Items[index])
                && !selectedSet.Contains(_document.Items[index + 1]))
                return true;
        return false;
    }

    private void MoveObjectUpButton_Click(object sender, RoutedEventArgs e) => MoveSelectedObjects(-1);

    private void MoveObjectDownButton_Click(object sender, RoutedEventArgs e) => MoveSelectedObjects(+1);

    private void MoveSelectedObjects(int direction)
    {
        var selected = SelectedItems();
        if (selected.Length == 0 || direction == 0)
            return;
        CommitEditor();
        var historyBefore = CaptureHistorySnapshot();

        var selectedSet = selected.ToHashSet();
        _suppressSelectionChanged = true;
        try
        {
            if (direction < 0)
            {
                for (var index = 1; index < _document.Items.Count; ++index)
                {
                    if (!selectedSet.Contains(_document.Items[index])
                        || selectedSet.Contains(_document.Items[index - 1]))
                        continue;
                    _document.Items.Move(index, index - 1);
                }
            }
            else
            {
                for (var index = _document.Items.Count - 2; index >= 0; --index)
                {
                    if (!selectedSet.Contains(_document.Items[index])
                        || selectedSet.Contains(_document.Items[index + 1]))
                        continue;
                    _document.Items.Move(index, index + 1);
                }
            }

            ObjectList.UnselectAll();
            foreach (var item in selected)
                ObjectList.SelectedItems.Add(item);
        }
        finally
        {
            _suppressSelectionChanged = false;
        }

        RefreshViewport();
        UpdateSelectionState();
        RecordHistoryChange(historyBefore);
        _eventLog.Write("UI", $"Object order {(direction < 0 ? "up" : "down")}: {string.Join(", ", selected.Select(DescribeDocumentItem))}");
    }

    private void LoadEditor(DocumentItem? item, int selectedCount)
    {
        CommandPanel.Visibility = Visibility.Collapsed;
        FormulaEditorPanel.Visibility = Visibility.Collapsed;
        ParametricEditorPanel.Visibility = Visibility.Collapsed;
        PointCreatePanel.Visibility = Visibility.Collapsed;
        CircleRadiusCreatePanel.Visibility = Visibility.Collapsed;
        ResetGeometryEditor();
        NoSelectionText.Visibility = Visibility.Collapsed;
        SelectedItemErrorText.Visibility = Visibility.Collapsed;
        SelectedItemErrorText.Text = string.Empty;

        if (selectedCount > 1)
        {
            NoSelectionText.Text = LF("ObjectsSelected", selectedCount);
            NoSelectionText.Visibility = Visibility.Visible;
            return;
        }

        switch (item)
        {
            case FormulaDocumentItem formula:
                FormulaEditorPanel.Visibility = Visibility.Visible;
                FunctionNameBox.Text = formula.FunctionName;
                ExpressionBox.Text = formula.Expression;
                VariableBox.Text = formula.Variable;
                if (formula.HasError)
                {
                    SelectedItemErrorText.Text = formula.Error;
                    SelectedItemErrorText.Visibility = Visibility.Visible;
                }
                break;
            case ParametricDocumentItem parametric:
                ParametricEditorPanel.Visibility = Visibility.Visible;
                ParametricNameBox.Text = parametric.CurveName;
                ParametricXBox.Text = parametric.XExpression;
                ParametricYBox.Text = parametric.YExpression;
                ParametricLowerBox.Text = parametric.Lower;
                ParametricUpperBox.Text = parametric.Upper;
                if (parametric.HasError)
                {
                    ParametricItemErrorText.Text = parametric.Error;
                    ParametricItemErrorText.Visibility = Visibility.Visible;
                }
                else
                {
                    ParametricItemErrorText.Text = string.Empty;
                    ParametricItemErrorText.Visibility = Visibility.Collapsed;
                }
                break;
            case GeometryDocumentItem geometry:
                LoadGeometryEditor(geometry);
                break;
            default:
                NoSelectionText.Text = L("SelectObjectToEdit");
                NoSelectionText.Visibility = Visibility.Visible;
                break;
        }
    }

    private void ResetGeometryEditor()
    {
        GeometryEditorPanel.Visibility = Visibility.Collapsed;
        FreePointEditorPanel.Visibility = Visibility.Collapsed;
        BinaryGeometryEditorPanel.Visibility = Visibility.Collapsed;
        CircleGeometryEditorPanel.Visibility = Visibility.Collapsed;
        GeometryReadOnlyText.Visibility = Visibility.Collapsed;
        GeometryReadOnlyText.Text = string.Empty;
        ApplyGeometryButton.IsEnabled = false;
    }

    private void LoadGeometryEditor(GeometryDocumentItem geometry)
    {
        GeometryEditorPanel.Visibility = Visibility.Visible;
        GeometryEditorTitle.Text = $"{geometry.KindLabel}: {geometry.Summary}";

        var points = _document.Items.OfType<GeometryDocumentItem>()
            .Where(item => item.Snapshot.Value is GeometryPointGeometry)
            .ToArray();
        FirstPointBox.ItemsSource = points;
        SecondPointBox.ItemsSource = points;
        CircleCenterBox.ItemsSource = points;
        CirclePointBox.ItemsSource = points;

        switch (geometry.Snapshot.Kind)
        {
            case GeometryObjectKind.FreePoint
                when geometry.Snapshot.Value is GeometryPointGeometry point:
                FreePointEditorPanel.Visibility = Visibility.Visible;
                PointXBox.Text = point.Point.X.ExactSource;
                PointYBox.Text = point.Point.Y.ExactSource;
                ApplyGeometryButton.IsEnabled = true;
                break;

            case GeometryObjectKind.Midpoint when geometry.Snapshot.Dependencies.Count >= 2:
                ConfigureBinaryGeometryEditor(
                    L("FirstPoint"), L("SecondPoint"),
                    geometry.Snapshot.Dependencies[0], geometry.Snapshot.Dependencies[1]);
                break;

            case GeometryObjectKind.Segment when geometry.Snapshot.Dependencies.Count >= 2:
                ConfigureBinaryGeometryEditor(
                    L("StartPoint"), L("EndPoint"),
                    geometry.Snapshot.Dependencies[0], geometry.Snapshot.Dependencies[1]);
                break;

            case GeometryObjectKind.Line when geometry.Snapshot.Dependencies.Count >= 2:
                ConfigureBinaryGeometryEditor(
                    L("FirstPoint"), L("SecondPoint"),
                    geometry.Snapshot.Dependencies[0], geometry.Snapshot.Dependencies[1]);
                break;

            case GeometryObjectKind.Circle
                when geometry.Snapshot.DefinitionKind is GeometryDefinitionKind.CircleCenterPoint
                    or GeometryDefinitionKind.CircleCenterRadius:
                ConfigureCircleGeometryEditor(geometry);
                break;

            default:
                GeometryReadOnlyText.Text =
                    L("GeometryReadOnly");
                GeometryReadOnlyText.Visibility = Visibility.Visible;
                break;
        }
    }

    private void ConfigureBinaryGeometryEditor(
        string firstLabel,
        string secondLabel,
        ulong firstPointId,
        ulong secondPointId)
    {
        BinaryGeometryEditorPanel.Visibility = Visibility.Visible;
        FirstPointLabel.Text = firstLabel;
        SecondPointLabel.Text = secondLabel;
        FirstPointBox.SelectedValue = firstPointId;
        SecondPointBox.SelectedValue = secondPointId;
        ApplyGeometryButton.IsEnabled = true;
    }

    private void ConfigureCircleGeometryEditor(GeometryDocumentItem geometry)
    {
        CircleGeometryEditorPanel.Visibility = Visibility.Visible;
        _loadingCircleEditor = true;
        try
        {
            CircleCenterBox.SelectedValue = geometry.Snapshot.Dependencies.Count >= 1
                ? geometry.Snapshot.Dependencies[0]
                : null;

            if (geometry.Snapshot.DefinitionKind == GeometryDefinitionKind.CircleCenterPoint)
            {
                CircleDefinitionBox.SelectedIndex = 0;
                CirclePointBox.SelectedValue = geometry.Snapshot.Dependencies.Count >= 2
                    ? geometry.Snapshot.Dependencies[1]
                    : null;
                CircleRadiusBox.Text = CurrentCircleRadiusSource(geometry);
            }
            else
            {
                CircleDefinitionBox.SelectedIndex = 1;
                CirclePointBox.SelectedIndex = -1;
                CircleRadiusBox.Text = !string.IsNullOrWhiteSpace(geometry.Snapshot.DefinitionSourceExpression)
                    ? geometry.Snapshot.DefinitionSourceExpression
                    : CurrentCircleRadiusSource(geometry);
            }
            UpdateCircleEditorMode();
        }
        finally
        {
            _loadingCircleEditor = false;
        }
        ApplyGeometryButton.IsEnabled = true;
    }

    private static string CurrentCircleRadiusSource(GeometryDocumentItem geometry)
    {
        if (geometry.Snapshot.Value is not GeometryCircleGeometry circle)
            return string.Empty;
        return GeometryDocumentItem.FormatRadiusSource(circle.RadiusSquared);
    }

    private void CircleDefinitionBox_SelectionChanged(object sender, SelectionChangedEventArgs e)
    {
        UpdateCircleEditorMode();
        if (_loadingCircleEditor || CircleDefinitionBox.SelectedIndex != 1
            || !string.IsNullOrWhiteSpace(CircleRadiusBox.Text))
            return;
        if (_editingItem is GeometryDocumentItem geometry)
            CircleRadiusBox.Text = CurrentCircleRadiusSource(geometry);
    }

    private void UpdateCircleEditorMode()
    {
        var radiusMode = CircleDefinitionBox.SelectedIndex == 1;
        CirclePointEditorPanel.Visibility = radiusMode ? Visibility.Collapsed : Visibility.Visible;
        CircleRadiusEditorPanel.Visibility = radiusMode ? Visibility.Visible : Visibility.Collapsed;
    }

    private async void ApplyGeometryButton_Click(object sender, RoutedEventArgs e) =>
        await ApplyGeometryEditorAsync();

    private async Task ApplyGeometryEditorAsync()
    {
        using var operation = new ActiveDocumentOperation(this);
        if (_editingItem is not GeometryDocumentItem geometry || _engine.Hello is null)
            return;

        var historyBefore = CaptureHistorySnapshot();
        _eventLog.Write("UI", $"Geometry edit apply: {DescribeDocumentItem(geometry)} kind={geometry.Snapshot.Kind}");
        try
        {
            GeometryMutationResult result;
            switch (geometry.Snapshot.Kind)
            {
                case GeometryObjectKind.FreePoint:
                {
                    var x = PointXBox.Text.Trim();
                    var y = PointYBox.Text.Trim();
                    if (x.Length == 0 || y.Length == 0)
                    {
                        StatusText.Text = L("PointCoordinatesRequired");
                        return;
                    }
                    result = await _engine.UpdateFreePointAsync(geometry.Id, x, y);
                    break;
                }

                case GeometryObjectKind.Midpoint:
                case GeometryObjectKind.Segment:
                case GeometryObjectKind.Line:
                {
                    if (FirstPointBox.SelectedValue is not ulong first
                        || SecondPointBox.SelectedValue is not ulong second)
                    {
                        StatusText.Text = L("TwoPointsRequired");
                        return;
                    }

                    result = geometry.Snapshot.Kind switch
                    {
                        GeometryObjectKind.Midpoint =>
                            await _engine.UpdateMidpointAsync(geometry.Id, first, second),
                        GeometryObjectKind.Segment =>
                            await _engine.UpdateSegmentAsync(geometry.Id, first, second),
                        GeometryObjectKind.Line =>
                            await _engine.UpdateLineAsync(geometry.Id, first, second),
                        _ => throw new InvalidOperationException(
                            "This geometry construction is not editable in this version.")
                    };
                    break;
                }

                case GeometryObjectKind.Circle:
                {
                    if (CircleCenterBox.SelectedValue is not ulong center)
                    {
                        StatusText.Text = L("CenterPointRequired");
                        return;
                    }

                    if (CircleDefinitionBox.SelectedIndex == 1)
                    {
                        var radius = CircleRadiusBox.Text.Trim();
                        if (radius.Length == 0)
                        {
                            StatusText.Text = L("RadiusRequired");
                            return;
                        }
                        result = await _engine.UpdateCircleByCenterRadiusAsync(geometry.Id, center, radius);
                    }
                    else
                    {
                        if (CirclePointBox.SelectedValue is not ulong point)
                        {
                            StatusText.Text = L("PointOnCircleRequired");
                            return;
                        }
                        result = await _engine.UpdateCircleByCenterPointAsync(geometry.Id, center, point);
                    }
                    break;
                }

                default:
                    return;
            }

            geometry.Error = null;
            ApplyGeometryMutation(result);
            RefreshViewport();
            if (FindGeometryItem(geometry.Id) is { } updated)
            {
                _editingItem = updated;
                LoadGeometryEditor(updated);
            }
            StatusText.Text = LF("GeometryUpdated", geometry.KindLabel);
            RecordHistoryChange(historyBefore);
            _eventLog.Write("UI", $"Geometry edit completed: {DescribeDocumentItem(geometry)}");
        }
        catch (McepException exception)
        {
            geometry.Error = $"{exception.Error.Category}/{exception.Error.Code}: {exception.Error.Message}";
            _eventLog.Write("ERROR", $"Geometry edit failed: {DescribeDocumentItem(geometry)} {geometry.Error}");
            StatusText.Text = geometry.Error;
        }
        catch (Exception exception)
        {
            geometry.Error = exception.Message;
            _eventLog.Write("ERROR", $"Geometry edit failed: {DescribeDocumentItem(geometry)} {exception.GetType().Name}: {exception.Message}");
            StatusText.Text = exception.Message;
        }
    }

    private Task PlotAllAsync(bool readRangeBoxes = false) =>
        PlotItemsAsync(_document.VisiblePlotItems().ToArray(), selectedOnly: false, force: false, readRangeBoxes);

    private static bool IsPlotExpressionItem(DocumentItem item) =>
        item is FormulaDocumentItem or ParametricDocumentItem;

    private static PlotScene? GetPlotScene(DocumentItem item) => item switch
    {
        FormulaDocumentItem formula => formula.Scene,
        ParametricDocumentItem parametric => parametric.Scene,
        _ => null
    };

    private static PlotScene SliceFormulaGroupScene(PlotScene groupScene, PlotCurve curve, ulong objectId)
    {
        var curveId = curve.Id;
        return new PlotScene
        {
            ObjectId = objectId,
            XMinimum = groupScene.XMinimum,
            XMaximum = groupScene.XMaximum,
            YMinimum = groupScene.YMinimum,
            YMaximum = groupScene.YMaximum,
            ViewportWidthMm = groupScene.ViewportWidthMm,
            ViewportHeightMm = groupScene.ViewportHeightMm,
            Curves = [curve],
            Anchors = groupScene.Anchors.Where(anchor => anchor.CurveIds.Contains(curveId)).ToArray(),
            UnresolvedIntervals = groupScene.UnresolvedIntervals
                .Where(interval => interval.CurveId == curveId)
                .ToArray()
        };
    }

    private static string FormulaGroupSignature(
        IReadOnlyList<FormulaDocumentItem> formulas,
        PlotViewRange range,
        Size plotSize,
        ushort plotPoints)
    {
        var builder = new System.Text.StringBuilder();
        builder.Append(range.XMinimum.ToString("R", CultureInfo.InvariantCulture)).Append('|')
            .Append(range.XMaximum.ToString("R", CultureInfo.InvariantCulture)).Append('|')
            .Append(range.YMinimum.ToString("R", CultureInfo.InvariantCulture)).Append('|')
            .Append(range.YMaximum.ToString("R", CultureInfo.InvariantCulture)).Append('|')
            .Append(plotSize.Width.ToString("R", CultureInfo.InvariantCulture)).Append('|')
            .Append(plotSize.Height.ToString("R", CultureInfo.InvariantCulture)).Append('|')
            .Append(plotPoints);
        foreach (var formula in formulas)
        {
            builder.Append('|').Append(formula.Id).Append(':')
                .Append(formula.Expression.Length).Append(':').Append(formula.Expression);
        }
        return builder.ToString();
    }

    private async Task PlotItemsAsync(
        DocumentItem[] plotItems,
        bool selectedOnly,
        bool force,
        bool readRangeBoxes = false)
    {
        if (_engine.Hello is null || _plotBusy)
            return;

        CommitEditor();
        var range = PlotView.Range;
        if (readRangeBoxes)
        {
            if (!TryReadRange(out var requestedRange) || !PlotView.FitRangeToViewport(requestedRange).IsValid)
            {
                StatusText.Text = L("InvalidPlotRange");
                return;
            }

            // Rangeの代入ではUserRangeChangedが発生しない。再描画の有無にかかわらず，
            // Enterで確定した時点でviewport比率に合わせた範囲をDocumentへ反映する。
            var previousRange = range;
            PlotView.Range = requestedRange;
            range = PlotView.Range;
            _activeSession.ViewRange = range;
            UpdateRangeBoxes(range);
            if (range != previousRange)
            {
                InvalidateViewCandidates();
                if (!_suppressDirtyTracking)
                    RecalculateDocumentDirty();
                if (selectedOnly)
                    plotItems = _document.VisiblePlotItems().ToArray();
            }
        }

        if (plotItems.Length == 0)
        {
            RefreshViewport();
            // 軸・図形だけの文書でも，交点は現在の表示範囲で絞り込む。
            if (_constructionCommand == ConstructionCommandKind.Intersection)
            {
                StatusText.Text = L("Ready");
                await RefreshCommandCandidatesAsync();
                return;
            }
            StatusText.Text = selectedOnly ? L("NoPlotSelected") : L("NoVisiblePlot");
            return;
        }

        CancelPlot();
        _plotCancellation?.Dispose();
        _plotCancellation = new CancellationTokenSource();
        var token = _plotCancellation.Token;

        _plotBusy = true;
        UpdateUndoRedoState();
        AddObjectButton.IsEnabled = false;
        AddFunctionButton.IsEnabled = false;
        StatusText.Text = L("Calculating");

        var succeeded = 0;
        var failed = 0;
        var cached = 0;
        var stopwatch = Stopwatch.StartNew();

        try
        {
            var plotSize = PlotView.GetPlotSizeMm(range);
            var handledFormulas = new HashSet<FormulaDocumentItem>();
            var statusItems = new HashSet<DocumentItem>(plotItems);
            var requestedFormulas = plotItems.OfType<FormulaDocumentItem>().ToHashSet();

            // GUIでは各Functionを独立objectとして保持するが，Plot backendは複数curveを
            // 同一requestへ渡した時にだけCurveIntersectionをsemantic sampleとして挿入する。
            // そのため表示中Functionをvariableごとにまとめて一度buildし，返ったcurveを
            // 各DocumentItemへ分配する。group buildが未対応式等で失敗した場合だけ従来の
            // 1-object BuildPlotへfallbackし，1本の不正な式が他の表示を巻き込まないようにする。
            foreach (var grouping in _document.VisibleFormulas()
                         .Where(formula => !string.IsNullOrWhiteSpace(formula.Expression)
                             && !string.IsNullOrWhiteSpace(formula.Variable))
                         .GroupBy(formula => formula.Variable, StringComparer.Ordinal))
            {
                var group = grouping.ToArray();
                if (group.Length < 2 || !group.Any(requestedFormulas.Contains))
                    continue;

                foreach (var formula in group)
                    statusItems.Add(formula);

                var groupKey = grouping.Key;
                var signature = FormulaGroupSignature(group, range, plotSize, CurrentPlotPoints);
                var keys = group.Select(formula => new FormulaPlotCacheKey(
                    formula.Expression, formula.Variable, range, plotSize.Width, plotSize.Height,
                    CurrentPlotPoints)).ToArray();
                var groupCached = !force
                    && _successfulFormulaGroupSignatures.TryGetValue(groupKey, out var previousSignature)
                    && string.Equals(previousSignature, signature, StringComparison.Ordinal)
                    && group.Select((formula, index) => formula.LastPlotKey == keys[index]).All(value => value);
                if (groupCached)
                {
                    foreach (var formula in group)
                    {
                        handledFormulas.Add(formula);
                        if (formula.HasError)
                            ++failed;
                        else if (formula.Scene is not null)
                            ++succeeded;
                        ++cached;
                    }
                    continue;
                }

                try
                {
                    var expressionSet = "{" + string.Join(",", group.Select(formula => formula.Expression)) + "}";
                    var groupedScene = await _engine.BuildPlotAsync(
                        group[0].Id,
                        expressionSet,
                        grouping.Key,
                        range.XMinimum, range.XMaximum,
                        range.YMinimum, range.YMaximum,
                        plotSize.Width, plotSize.Height,
                        plotPoints: CurrentPlotPoints,
                        cancellationToken: token);
                    if (groupedScene.Curves.Count != group.Length)
                        throw new InvalidDataException(
                            $"Grouped Plot returned {groupedScene.Curves.Count} curves for {group.Length} functions.");

                    for (var index = 0; index < group.Length; ++index)
                    {
                        var formula = group[index];
                        formula.Error = null;
                        formula.Scene = SliceFormulaGroupScene(groupedScene, groupedScene.Curves[index], formula.Id);
                        formula.LastPlotKey = keys[index];
                        handledFormulas.Add(formula);
                        ++succeeded;
                    }
                    _successfulFormulaGroupSignatures[groupKey] = signature;
                }
                catch (McepException exception)
                {
                    _successfulFormulaGroupSignatures.Remove(groupKey);
                    _eventLog.Write(
                        "PLOT",
                        $"Grouped Function plot fallback ({grouping.Key}): {exception.Error.Category}/{exception.Error.Code}: {exception.Error.Message}");
                }
                catch (InvalidDataException exception)
                {
                    _successfulFormulaGroupSignatures.Remove(groupKey);
                    _eventLog.Write("PLOT", $"Grouped Function plot fallback ({grouping.Key}): {exception.Message}");
                }
            }

            foreach (var item in plotItems)
            {
                token.ThrowIfCancellationRequested();

                switch (item)
                {
                    case FormulaDocumentItem formula when handledFormulas.Contains(formula):
                        continue;

                    case FormulaDocumentItem formula:
                    {
                        var plotKey = new FormulaPlotCacheKey(
                            formula.Expression, formula.Variable, range, plotSize.Width, plotSize.Height,
                            CurrentPlotPoints);
                        if (!force && formula.LastPlotKey == plotKey)
                        {
                            if (formula.HasError)
                                ++failed;
                            else if (formula.Scene is not null)
                                ++succeeded;
                            ++cached;
                            continue;
                        }

                        formula.Error = null;
                        if (string.IsNullOrWhiteSpace(formula.Expression)
                            || string.IsNullOrWhiteSpace(formula.Variable))
                        {
                            formula.Scene = null;
                            formula.Error = "Expression is required.";
                            formula.LastPlotKey = plotKey;
                            ++failed;
                            continue;
                        }

                        try
                        {
                            formula.Scene = await _engine.BuildPlotAsync(
                                formula.Id,
                                formula.Expression,
                                formula.Variable,
                                range.XMinimum, range.XMaximum,
                                range.YMinimum, range.YMaximum,
                                plotSize.Width, plotSize.Height,
                                plotPoints: CurrentPlotPoints,
                                cancellationToken: token);
                            formula.LastPlotKey = plotKey;
                            ++succeeded;
                        }
                        catch (McepException exception)
                        {
                            formula.Scene = null;
                            formula.Error = $"{exception.Error.Category}/{exception.Error.Code}: {exception.Error.Message}";
                            formula.LastPlotKey = plotKey;
                            ++failed;
                        }
                        break;
                    }

                    case ParametricDocumentItem parametric:
                    {
                        var plotKey = new ParametricPlotCacheKey(
                            parametric.XExpression,
                            parametric.YExpression,
                            parametric.Parameter,
                            parametric.Lower,
                            parametric.Upper,
                            range,
                            plotSize.Width,
                            plotSize.Height,
                            CurrentPlotPoints);
                        if (!force && parametric.LastPlotKey == plotKey)
                        {
                            if (parametric.HasError)
                                ++failed;
                            else if (parametric.Scene is not null)
                                ++succeeded;
                            ++cached;
                            continue;
                        }

                        parametric.Error = null;
                        if (string.IsNullOrWhiteSpace(parametric.XExpression)
                            || string.IsNullOrWhiteSpace(parametric.YExpression)
                            || string.IsNullOrWhiteSpace(parametric.Parameter)
                            || string.IsNullOrWhiteSpace(parametric.Lower)
                            || string.IsNullOrWhiteSpace(parametric.Upper))
                        {
                            parametric.Scene = null;
                            parametric.Error = "X(t), Y(t), and the parameter range are required.";
                            parametric.LastPlotKey = plotKey;
                            ++failed;
                            continue;
                        }

                        try
                        {
                            parametric.Scene = await _engine.BuildParametricPlotAsync(
                                parametric.Id,
                                parametric.XExpression,
                                parametric.YExpression,
                                parametric.Parameter,
                                parametric.Lower,
                                parametric.Upper,
                                range.XMinimum, range.XMaximum,
                                range.YMinimum, range.YMaximum,
                                plotSize.Width, plotSize.Height,
                                plotPoints: CurrentPlotPoints,
                                cancellationToken: token);
                            parametric.LastPlotKey = plotKey;
                            ++succeeded;
                        }
                        catch (McepException exception)
                        {
                            parametric.Scene = null;
                            parametric.Error = $"{exception.Error.Category}/{exception.Error.Code}: {exception.Error.Message}";
                            parametric.LastPlotKey = plotKey;
                            ++failed;
                        }
                        break;
                    }
                }
            }

            RefreshViewport();
            UpdateSelectionState();

            var segments = statusItems.Select(GetPlotScene)
                .Where(scene => scene is not null)
                .Sum(scene => scene!.Curves.Sum(curve => curve.Segments.Count));
            stopwatch.Stop();
            var cacheText = cached == 0 ? string.Empty : LF("CachedSuffix", cached);
            StatusText.Text = failed == 0
                ? LF("PlotSummarySuccess", succeeded, segments, cacheText, stopwatch.ElapsedMilliseconds)
                : LF("PlotSummaryFailed", succeeded, failed, cacheText, stopwatch.ElapsedMilliseconds);

            // Construction候補は現状Cartesian Function/Geometryのみを対象とする。
            // ParametricのGeometryQuery接続は別段階とし，既存候補だけを再評価する。
            if (_constructionCommand != ConstructionCommandKind.None)
                await RefreshCommandCandidatesAsync();
        }
        catch (OperationCanceledException)
        {
            StatusText.Text = AutoReplotEnabled
                ? L("Cancelled")
                : L("AutoReplotPaused");
        }
        catch (Exception exception)
        {
            StatusText.Text = exception.Message;
        }
        finally
        {
            _plotBusy = false;
            UpdateUndoRedoState();
            AddObjectButton.IsEnabled = true;
            AddFunctionButton.IsEnabled = true;
        }

        // 描画中の複数の F5 は，最新の設定で一度だけ再実行する。
        if (_forceReplotPending)
        {
            _forceReplotPending = false;
            await ForceReplotAllAsync();
        }
    }

    private void PointerToolButton_Click(object sender, RoutedEventArgs e) => SetToolMode(PlotToolMode.Pointer);

    private void InsertFreePointMenuItem_Click(object sender, RoutedEventArgs e) =>
        InvokeRepeatableCommand(RepeatableCommandKind.FreePoint);

    private void InsertIntersectionMenuItem_Click(object sender, RoutedEventArgs e) =>
        InvokeRepeatableCommand(RepeatableCommandKind.Intersection);

    private void InsertFeaturePointsMenuItem_Click(object sender, RoutedEventArgs e) =>
        InvokeRepeatableCommand(RepeatableCommandKind.FeaturePoints);

    private void InsertPointOnCurveMenuItem_Click(object sender, RoutedEventArgs e) =>
        InvokeRepeatableCommand(RepeatableCommandKind.CurvePoint);

    private void InsertSegmentMenuItem_Click(object sender, RoutedEventArgs e) =>
        InvokeRepeatableCommand(RepeatableCommandKind.Segment);

    private void InsertLineMenuItem_Click(object sender, RoutedEventArgs e) =>
        InvokeRepeatableCommand(RepeatableCommandKind.LineThroughTwoPoints);

    private void InsertParallelThroughPointMenuItem_Click(object sender, RoutedEventArgs e) =>
        InvokeRepeatableCommand(RepeatableCommandKind.LineParallelThroughPoint);

    private void InsertPerpendicularThroughPointMenuItem_Click(object sender, RoutedEventArgs e) =>
        InvokeRepeatableCommand(RepeatableCommandKind.LinePerpendicularThroughPoint);

    private void InsertTangentThroughPointMenuItem_Click(object sender, RoutedEventArgs e) =>
        InvokeRepeatableCommand(RepeatableCommandKind.LineTangentThroughPoint);

    private void InsertCommonTangentMenuItem_Click(object sender, RoutedEventArgs e) =>
        InvokeRepeatableCommand(RepeatableCommandKind.LineCommonTangent);

    private void InsertCircleCenterPointMenuItem_Click(object sender, RoutedEventArgs e) =>
        InvokeRepeatableCommand(RepeatableCommandKind.CircleCenterPoint);

    private void InsertCircleCenterRadiusMenuItem_Click(object sender, RoutedEventArgs e) =>
        InvokeRepeatableCommand(RepeatableCommandKind.CircleCenterRadius);

    private void InsertCircleCenterTangentMenuItem_Click(object sender, RoutedEventArgs e) =>
        InvokeRepeatableCommand(RepeatableCommandKind.CircleCenterTangent);

    private void InsertCircleThreeConstraintsMenuItem_Click(object sender, RoutedEventArgs e) =>
        InvokeRepeatableCommand(RepeatableCommandKind.CircleThreeConstraints);

    private void PointToolButton_Click(object sender, RoutedEventArgs e) =>
        InvokeRepeatableCommand(RepeatableCommandKind.FreePoint);

    private void SegmentToolButton_Click(object sender, RoutedEventArgs e) =>
        InvokeRepeatableCommand(RepeatableCommandKind.Segment);

    private void CircleToolButton_Click(object sender, RoutedEventArgs e) =>
        InvokeRepeatableCommand(RepeatableCommandKind.CircleCenterPoint);

    private void InvokeRepeatableCommand(RepeatableCommandKind command, bool remember = true)
    {
        if (remember)
            _lastRepeatableCommand = command;
        switch (command)
        {
            case RepeatableCommandKind.AddFunction:
                AddFunctionObject();
                break;
            case RepeatableCommandKind.AddParametric:
                AddParametricObject();
                break;
            case RepeatableCommandKind.FreePoint:
                SetToolMode(PlotToolMode.Point);
                break;
            case RepeatableCommandKind.Segment:
                BeginConstructionCommand(ConstructionCommandKind.SegmentByTwoPoints);
                break;
            case RepeatableCommandKind.CircleCenterPoint:
                SetToolMode(PlotToolMode.Circle);
                break;
            case RepeatableCommandKind.CircleCenterRadius:
                SetToolMode(PlotToolMode.CircleRadius);
                break;
            case RepeatableCommandKind.Intersection:
                BeginConstructionCommand(ConstructionCommandKind.Intersection);
                break;
            case RepeatableCommandKind.FeaturePoints:
                BeginConstructionCommand(ConstructionCommandKind.FeaturePoints);
                break;
            case RepeatableCommandKind.CurvePoint:
                BeginConstructionCommand(ConstructionCommandKind.CurvePoint);
                break;
            case RepeatableCommandKind.LineThroughTwoPoints:
                BeginConstructionCommand(ConstructionCommandKind.LineThroughTwoPoints);
                break;
            case RepeatableCommandKind.LineParallelThroughPoint:
                BeginConstructionCommand(ConstructionCommandKind.LineParallelThroughPoint);
                break;
            case RepeatableCommandKind.LinePerpendicularThroughPoint:
                BeginConstructionCommand(ConstructionCommandKind.LinePerpendicularThroughPoint);
                break;
            case RepeatableCommandKind.LineTangentThroughPoint:
                BeginConstructionCommand(ConstructionCommandKind.LineTangentThroughPoint);
                break;
            case RepeatableCommandKind.LineCommonTangent:
                BeginConstructionCommand(ConstructionCommandKind.LineCommonTangent);
                break;
            case RepeatableCommandKind.CircleCenterTangent:
                BeginConstructionCommand(ConstructionCommandKind.CircleCenterTangent);
                break;
            case RepeatableCommandKind.CircleThreeConstraints:
                BeginConstructionCommand(ConstructionCommandKind.CircleThreeConstraints);
                break;
            case RepeatableCommandKind.None:
                break;
        }
    }

    private void RepeatLastCommand()
    {
        if (_lastRepeatableCommand == RepeatableCommandKind.None)
        {
            StatusText.Text = L("NoRepeatableCommand");
            return;
        }
        _eventLog.Write("UI", $"Repeat command: {_lastRepeatableCommand}");
        InvokeRepeatableCommand(_lastRepeatableCommand, remember: false);
    }

    private void SetToolMode(PlotToolMode mode)
    {
        var previousMode = _toolMode;
        if (_constructionCommand != ConstructionCommandKind.None)
            EndConstructionCommand();
        _toolMode = mode;
        if (previousMode != mode)
            _eventLog.Write("UI", $"Tool: {previousMode} -> {mode}");
        _pendingConstructionPointId = null;
        PointCreatePanel.Visibility = Visibility.Collapsed;
        if (mode != PlotToolMode.CircleRadius)
        {
            _pendingCircleRadiusCenterId = null;
            CircleRadiusCreatePanel.Visibility = Visibility.Collapsed;
        }
        PlotView.ToolMode = mode;

        PointerToolButton.IsChecked = mode == PlotToolMode.Pointer;
        PointToolButton.IsChecked = mode == PlotToolMode.Point;
        SegmentToolButton.IsChecked = mode == PlotToolMode.Segment;
        CircleToolButton.IsChecked = mode is PlotToolMode.Circle or PlotToolMode.CircleRadius;
        PlotView.Cursor = mode == PlotToolMode.Pointer ? null : Cursors.Cross;

        if (mode == PlotToolMode.Point)
        {
            ShowPointCreatePanel();
            // メニュー/ツールバー/F4のいずれから呼んでも，座標入力を直ちに開始できるようにする。
            Dispatcher.BeginInvoke(DispatcherPriority.Input, new Action(() =>
            {
                NewPointXBox.Focus();
                Keyboard.Focus(NewPointXBox);
            }));
        }
        else if (mode == PlotToolMode.CircleRadius)
            ShowCircleRadiusCreatePanel();

        StatusText.Text = mode switch
        {
            PlotToolMode.Point => L("ToolPoint"),
            PlotToolMode.Segment => L("ToolSegment"),
            PlotToolMode.Line => L("ToolLine"),
            PlotToolMode.Circle => L("ToolCircle"),
            PlotToolMode.CircleRadius => L("ToolCircleRadius"),
            _ => L("Ready")
        };
    }

    private void BeginConstructionCommand(ConstructionCommandKind command)
    {
        var selectedBeforeCommand = SelectedItems();
        SetToolMode(PlotToolMode.Pointer);
        _constructionCommand = command;
        PointerToolButton.IsChecked = command != ConstructionCommandKind.SegmentByTwoPoints;
        SegmentToolButton.IsChecked = command == ConstructionCommandKind.SegmentByTwoPoints;
        MoveObjectUpButton.IsEnabled = false;
        MoveObjectDownButton.IsEnabled = false;
        _eventLog.Write("UI", $"Construction begin: {command}");
        _commandCandidates = Array.Empty<GeometryValue>();
        _commandCandidateIndex = -1;
        _selectedCommandCandidate = null;
        _commandCandidatesMaterializable = true;
        _commandCandidatesRequireApproximateConfirmation = false;
        _commandNextOperandIndex = 0;
        ++_commandQueryGeneration;

        FormulaEditorPanel.Visibility = Visibility.Collapsed;
        ParametricEditorPanel.Visibility = Visibility.Collapsed;
        GeometryEditorPanel.Visibility = Visibility.Collapsed;
        NoSelectionText.Visibility = Visibility.Collapsed;
        CommandPanel.Visibility = Visibility.Visible;
        StandardCommandOperandsPanel.Visibility = command is ConstructionCommandKind.CircleThreeConstraints
            or ConstructionCommandKind.FeaturePoints or ConstructionCommandKind.CurvePoint
            ? Visibility.Collapsed : Visibility.Visible;
        FeatureOperandsPanel.Visibility = command is ConstructionCommandKind.FeaturePoints or ConstructionCommandKind.CurvePoint
            ? Visibility.Visible : Visibility.Collapsed;
        FeatureKindLabel.Visibility = command == ConstructionCommandKind.FeaturePoints
            ? Visibility.Visible : Visibility.Collapsed;
        FeatureKindBox.Visibility = FeatureKindLabel.Visibility;
        CurvePointOperandsPanel.Visibility = command == ConstructionCommandKind.CurvePoint
            ? Visibility.Visible : Visibility.Collapsed;
        ThreeConstraintOperandsPanel.Visibility = command == ConstructionCommandKind.CircleThreeConstraints
            ? Visibility.Visible : Visibility.Collapsed;
        PlotView.CommandPreviewActive = true;
        PlotView.AllowWorldClickDuringConstruction = command == ConstructionCommandKind.SegmentByTwoPoints;
        if (PlotView.AllowWorldClickDuringConstruction)
            PlotView.Cursor = Cursors.Cross;
        PlotView.AxisPickingEnabled = command is ConstructionCommandKind.Intersection
            or ConstructionCommandKind.LineParallelThroughPoint
            or ConstructionCommandKind.LinePerpendicularThroughPoint
            or ConstructionCommandKind.CircleCenterTangent
            or ConstructionCommandKind.CircleThreeConstraints;
        PlotView.PreviewCandidates = _commandCandidates;
        PlotView.SelectedPreviewCandidateIndex = -1;

        _loadingCommandOperands = true;
        try
        {
            switch (command)
            {
                case ConstructionCommandKind.FeaturePoints:
                case ConstructionCommandKind.CurvePoint:
                {
                    CommandTitleText.Text = L(command == ConstructionCommandKind.CurvePoint
                        ? "CommandCurvePointTitle" : "CommandFeatureTitle");
                    CommandInstructionText.Text = L(command == ConstructionCommandKind.CurvePoint
                        ? "CommandCurvePointInstruction" : "CommandFeatureInstruction");
                    var formulas = _document.Items.OfType<FormulaDocumentItem>()
                        .Where(item => !string.IsNullOrWhiteSpace(item.Expression)
                            && !item.HasError && item.IsVisible)
                        .ToArray();
                    FeatureFormulaBox.ItemsSource = formulas;
                    FeatureFormulaBox.SelectedItem = selectedBeforeCommand
                        .OfType<FormulaDocumentItem>().FirstOrDefault(formulas.Contains)
                        ?? formulas.FirstOrDefault();
                    FeatureKindBox.SelectedIndex = 0;
                    if (command == ConstructionCommandKind.CurvePoint)
                        CurvePointAxisBox.SelectedIndex = 0;
                    break;
                }

                case ConstructionCommandKind.Intersection:
                {
                    CommandTitleText.Text = L("CommandIntersectionTitle");
                    CommandInstructionText.Text = L("CommandIntersectionInstruction");
                    CommandFirstLabel.Text = L("CommandObject1");
                    CommandSecondLabel.Text = L("CommandObject2");
                    var objects = IntersectionConstructionOptions();
                    CommandFirstBox.ItemsSource = objects;
                    CommandSecondBox.ItemsSource = objects;
                    PrefillCommandOperands(objects, objects, selectedBeforeCommand);
                    break;
                }

                case ConstructionCommandKind.SegmentByTwoPoints:
                case ConstructionCommandKind.LineThroughTwoPoints:
                {
                    CommandTitleText.Text = L(command == ConstructionCommandKind.SegmentByTwoPoints
                        ? "CommandSegmentTwoPointsTitle" : "CommandLineTwoPointsTitle");
                    CommandInstructionText.Text = L(command == ConstructionCommandKind.SegmentByTwoPoints
                        ? "CommandSegmentTwoPointsInstruction" : "CommandLineTwoPointsInstruction");
                    CommandFirstLabel.Text = L("CommandPoint1");
                    CommandSecondLabel.Text = L("CommandPoint2");
                    var points = PointConstructionOptions();
                    CommandFirstBox.ItemsSource = points;
                    CommandSecondBox.ItemsSource = points;
                    PrefillCommandOperands(points, points, selectedBeforeCommand);
                    break;
                }

                case ConstructionCommandKind.LineParallelThroughPoint:
                {
                    CommandTitleText.Text = L("CommandLineParallelTitle");
                    CommandInstructionText.Text = L("CommandLineParallelInstruction");
                    CommandFirstLabel.Text = L("Point");
                    CommandSecondLabel.Text = L("CommandParallelTo");
                    var points = PointConstructionOptions();
                    var supports = DirectionConstructionOptions();
                    CommandFirstBox.ItemsSource = points;
                    CommandSecondBox.ItemsSource = supports;
                    PrefillCommandOperands(points, supports, selectedBeforeCommand);
                    break;
                }

                case ConstructionCommandKind.LinePerpendicularThroughPoint:
                {
                    CommandTitleText.Text = L("CommandLinePerpendicularTitle");
                    CommandInstructionText.Text = L("CommandLinePerpendicularInstruction");
                    CommandFirstLabel.Text = L("Point");
                    CommandSecondLabel.Text = L("CommandPerpendicularTo");
                    var points = PointConstructionOptions();
                    var supports = DirectionConstructionOptions();
                    CommandFirstBox.ItemsSource = points;
                    CommandSecondBox.ItemsSource = supports;
                    PrefillCommandOperands(points, supports, selectedBeforeCommand);
                    break;
                }

                case ConstructionCommandKind.LineTangentThroughPoint:
                {
                    CommandTitleText.Text = L("CommandLineTangentTitle");
                    CommandInstructionText.Text = L("CommandLineTangentInstruction");
                    CommandFirstLabel.Text = L("Point");
                    CommandSecondLabel.Text = L("CommandTangentTo");
                    var points = PointConstructionOptions();
                    var tangents = TangentConstructionOptions();
                    CommandFirstBox.ItemsSource = points;
                    CommandSecondBox.ItemsSource = tangents;
                    PrefillCommandOperands(points, tangents, selectedBeforeCommand);
                    break;
                }

                case ConstructionCommandKind.LineCommonTangent:
                {
                    CommandTitleText.Text = L("CommandCommonTangentTitle");
                    CommandInstructionText.Text = L("CommandCommonTangentInstruction");
                    CommandFirstLabel.Text = L("CommandTangentTo1");
                    CommandSecondLabel.Text = L("CommandTangentTo2");
                    var tangents = TangentConstructionOptions();
                    CommandFirstBox.ItemsSource = tangents;
                    CommandSecondBox.ItemsSource = tangents;
                    PrefillCommandOperands(tangents, tangents, selectedBeforeCommand);
                    break;
                }

                case ConstructionCommandKind.CircleCenterTangent:
                {
                    CommandTitleText.Text = L("CommandCircleCenterTangentTitle");
                    CommandInstructionText.Text = L("CommandCircleCenterTangentInstruction");
                    CommandFirstLabel.Text = L("Center");
                    CommandSecondLabel.Text = L("CommandTangentTo");
                    var points = PointConstructionOptions();
                    var supports = CircleTangentConstructionOptions();
                    CommandFirstBox.ItemsSource = points;
                    CommandSecondBox.ItemsSource = supports;
                    PrefillCommandOperands(points, supports, selectedBeforeCommand);
                    break;
                }

                case ConstructionCommandKind.CircleThreeConstraints:
                {
                    CommandTitleText.Text = L("CommandCircleThreeTitle");
                    CommandInstructionText.Text = L("CommandCircleThreeInstruction");
                    InitializeThreeConstraintControls(selectedBeforeCommand);
                    break;
                }
            }
        }
        finally
        {
            _loadingCommandOperands = false;
        }

        if (command == ConstructionCommandKind.CircleThreeConstraints)
            _threeConstraintNextSlot = FindNextEmptyThreeConstraintSlot();
        else if (command is ConstructionCommandKind.FeaturePoints or ConstructionCommandKind.CurvePoint)
            _commandNextOperandIndex = 0;
        else
            _commandNextOperandIndex = CommandFirstBox.SelectedItem is null ? 0
                : CommandSecondBox.SelectedItem is null ? 1 : 0;
        SyncViewportInteractionState();
        UpdateCommandCandidateState();
        _ = RefreshCommandCandidatesAsync();
    }

    private static bool IsIntersectionOperand(DocumentItem item) => item switch
    {
        FormulaDocumentItem formula => formula.IsVisible && !formula.HasError && formula.Scene is not null,
        GeometryDocumentItem geometry => geometry.Snapshot.Status == GeometryEvaluationStatus.Defined
            && geometry.Snapshot.Value is GeometrySegmentGeometry or GeometryLineGeometry or GeometryCircleGeometry,
        _ => false
    };


    private DocumentItem[] IntersectionConstructionOptions()
    {
        var result = _document.Items.Where(IsIntersectionOperand).ToList();
        result.Add(_xAxisReference);
        result.Add(_yAxisReference);
        return result.ToArray();
    }

    private DocumentItem[] PointConstructionOptions() => _document.Items
        .OfType<GeometryDocumentItem>()
        .Where(item => item.Snapshot.Status == GeometryEvaluationStatus.Defined
            && item.Snapshot.Value is GeometryPointGeometry)
        .Cast<DocumentItem>()
        .ToArray();

    private DocumentItem[] DirectionConstructionOptions()
    {
        var result = _document.Items.Where(item => item switch
        {
            GeometryDocumentItem geometry => geometry.Snapshot.Status == GeometryEvaluationStatus.Defined
                && geometry.Snapshot.Value is GeometryLineGeometry,
            FormulaDocumentItem formula => !string.IsNullOrWhiteSpace(formula.Expression)
                && !string.IsNullOrWhiteSpace(formula.Variable) && !formula.HasError,
            _ => false
        }).ToList();
        result.Add(_xAxisReference);
        result.Add(_yAxisReference);
        return result.ToArray();
    }

    private DocumentItem[] TangentConstructionOptions() => _document.Items
        .Where(item => item switch
        {
            GeometryDocumentItem geometry => geometry.Snapshot.Status == GeometryEvaluationStatus.Defined
                && geometry.Snapshot.Value is GeometryCircleGeometry,
            FormulaDocumentItem formula => !string.IsNullOrWhiteSpace(formula.Expression)
                && !string.IsNullOrWhiteSpace(formula.Variable) && !formula.HasError,
            _ => false
        })
        .ToArray();

    private DocumentItem[] CircleTangentConstructionOptions()
    {
        var result = _document.Items.Where(item => item switch
        {
            GeometryDocumentItem geometry => geometry.Snapshot.Status == GeometryEvaluationStatus.Defined
                && geometry.Snapshot.Value is GeometryLineGeometry or GeometryCircleGeometry,
            FormulaDocumentItem formula => !string.IsNullOrWhiteSpace(formula.Expression)
                && !string.IsNullOrWhiteSpace(formula.Variable) && !formula.HasError,
            _ => false
        }).ToList();
        result.Add(_xAxisReference);
        result.Add(_yAxisReference);
        return result.ToArray();
    }

    private static bool IsLinearFunctionConstruction(ConstructionCommandKind command) => command is
        ConstructionCommandKind.LineThroughTwoPoints
        or ConstructionCommandKind.LineParallelThroughPoint
        or ConstructionCommandKind.LinePerpendicularThroughPoint
        or ConstructionCommandKind.LineTangentThroughPoint
        or ConstructionCommandKind.LineCommonTangent;

    private ComboBox[] ThreeConstraintTypeBoxes() =>
        [CircleConstraint1TypeBox, CircleConstraint2TypeBox, CircleConstraint3TypeBox];

    private ComboBox[] ThreeConstraintObjectBoxes() =>
        [CircleConstraint1ObjectBox, CircleConstraint2ObjectBox, CircleConstraint3ObjectBox];

    private TextBox[] ThreeConstraintRadiusBoxes() =>
        [CircleConstraint1RadiusBox, CircleConstraint2RadiusBox, CircleConstraint3RadiusBox];

    private DocumentItem[] ThreeConstraintPointOptions() => _document.Items
        .OfType<GeometryDocumentItem>()
        .Where(item => item.Snapshot.Status == GeometryEvaluationStatus.Defined
            && item.Snapshot.Value is GeometryPointGeometry)
        .Cast<DocumentItem>()
        .ToArray();

    private DocumentItem[] ThreeConstraintTangentOptions()
    {
        var result = _document.Items.Where(item => item switch
        {
            GeometryDocumentItem geometry => geometry.Snapshot.Status == GeometryEvaluationStatus.Defined
                && geometry.Snapshot.Value is GeometryLineGeometry or GeometryCircleGeometry,
            FormulaDocumentItem formula => !string.IsNullOrWhiteSpace(formula.Expression)
                && !string.IsNullOrWhiteSpace(formula.Variable) && !formula.HasError,
            _ => false
        }).ToList();
        result.Add(_xAxisReference);
        result.Add(_yAxisReference);
        return result.ToArray();
    }

    private void InitializeThreeConstraintControls(IReadOnlyList<DocumentItem> selectedBeforeCommand)
    {
        _loadingThreeConstraintControls = true;
        try
        {
            var kinds = Enum.GetValues<CircleThreeConstraintKind>();
            var typeBoxes = ThreeConstraintTypeBoxes();
            var objectBoxes = ThreeConstraintObjectBoxes();
            var radiusBoxes = ThreeConstraintRadiusBoxes();
            for (var index = 0; index < 3; ++index)
            {
                typeBoxes[index].ItemsSource = kinds;
                typeBoxes[index].SelectedIndex = -1;
                objectBoxes[index].ItemsSource = null;
                objectBoxes[index].SelectedItem = null;
                objectBoxes[index].Visibility = Visibility.Visible;
                radiusBoxes[index].Clear();
                radiusBoxes[index].Visibility = Visibility.Collapsed;
            }

            var slot = 0;
            foreach (var item in selectedBeforeCommand)
            {
                if (slot >= 3)
                    break;
                if (!TrySetThreeConstraintSlotFromItem(slot, item, advance: false))
                    continue;
                ++slot;
            }
        }
        finally
        {
            _loadingThreeConstraintControls = false;
        }
        _threeConstraintNextSlot = FindNextEmptyThreeConstraintSlot();
    }

    private bool TrySetThreeConstraintSlotFromItem(int slot, DocumentItem item, bool advance = true)
    {
        if (slot < 0 || slot >= 3)
            return false;

        CircleThreeConstraintKind kind;
        if (item is GeometryDocumentItem geometry
            && geometry.Snapshot.Status == GeometryEvaluationStatus.Defined)
        {
            if (geometry.Snapshot.Value is GeometryPointGeometry)
                kind = CircleThreeConstraintKind.Point;
            else if (geometry.Snapshot.Value is GeometryLineGeometry or GeometryCircleGeometry)
                kind = CircleThreeConstraintKind.Tangent;
            else
                return false;
        }
        else if (item is FormulaDocumentItem formula
            && !string.IsNullOrWhiteSpace(formula.Expression)
            && !string.IsNullOrWhiteSpace(formula.Variable) && !formula.HasError)
        {
            kind = CircleThreeConstraintKind.Tangent;
        }
        else if (item is ConstructionAxisReferenceItem)
        {
            kind = CircleThreeConstraintKind.Tangent;
        }
        else
        {
            return false;
        }

        var typeBoxes = ThreeConstraintTypeBoxes();
        var objectBoxes = ThreeConstraintObjectBoxes();
        var previousLoading = _loadingThreeConstraintControls;
        _loadingThreeConstraintControls = true;
        try
        {
            typeBoxes[slot].SelectedItem = kind;
            UpdateThreeConstraintSlotUi(slot);
            objectBoxes[slot].SelectedItem = item;
        }
        finally
        {
            _loadingThreeConstraintControls = previousLoading;
        }
        if (advance)
            _threeConstraintNextSlot = FindNextEmptyThreeConstraintSlot((slot + 1) % 3);
        return true;
    }

    private void UpdateThreeConstraintSlotUi(int slot)
    {
        var typeBoxes = ThreeConstraintTypeBoxes();
        var objectBoxes = ThreeConstraintObjectBoxes();
        var radiusBoxes = ThreeConstraintRadiusBoxes();
        var objectBox = objectBoxes[slot];
        var radiusBox = radiusBoxes[slot];
        var previousSelection = objectBox.SelectedItem;

        if (typeBoxes[slot].SelectedItem is not CircleThreeConstraintKind kind)
        {
            objectBox.ItemsSource = null;
            objectBox.SelectedItem = null;
            objectBox.Visibility = Visibility.Visible;
            radiusBox.Visibility = Visibility.Collapsed;
            return;
        }

        if (kind == CircleThreeConstraintKind.Radius)
        {
            objectBox.ItemsSource = null;
            objectBox.SelectedItem = null;
            objectBox.Visibility = Visibility.Collapsed;
            radiusBox.Visibility = Visibility.Visible;
            return;
        }

        var options = kind == CircleThreeConstraintKind.Point
            ? ThreeConstraintPointOptions()
            : ThreeConstraintTangentOptions();
        objectBox.ItemsSource = options;
        objectBox.Visibility = Visibility.Visible;
        radiusBox.Visibility = Visibility.Collapsed;
        if (previousSelection is not null && options.Contains(previousSelection))
            objectBox.SelectedItem = previousSelection;
        else
            objectBox.SelectedItem = null;
    }

    private int FindNextEmptyThreeConstraintSlot(int start = 0)
    {
        var typeBoxes = ThreeConstraintTypeBoxes();
        var objectBoxes = ThreeConstraintObjectBoxes();
        var radiusBoxes = ThreeConstraintRadiusBoxes();
        for (var offset = 0; offset < 3; ++offset)
        {
            var index = (start + offset) % 3;
            if (typeBoxes[index].SelectedItem is not CircleThreeConstraintKind kind)
                return index;
            if (kind == CircleThreeConstraintKind.Radius)
            {
                if (string.IsNullOrWhiteSpace(radiusBoxes[index].Text))
                    return index;
            }
            else if (objectBoxes[index].SelectedItem is null)
            {
                return index;
            }
        }
        return start % 3;
    }

    private bool TryBuildThreeConstraintInputs(
        out IReadOnlyList<CircleThreeConstraintInput> constraints,
        out string message)
    {
        var result = new List<CircleThreeConstraintInput>(3);
        var typeBoxes = ThreeConstraintTypeBoxes();
        var objectBoxes = ThreeConstraintObjectBoxes();
        var radiusBoxes = ThreeConstraintRadiusBoxes();
        var usedObjects = new Dictionary<ulong, CircleThreeConstraintKind>();

        for (var index = 0; index < 3; ++index)
        {
            if (typeBoxes[index].SelectedItem is not CircleThreeConstraintKind kind)
            {
                constraints = Array.Empty<CircleThreeConstraintInput>();
                message = LF("SelectConstraint", index + 1);
                return false;
            }

            if (kind == CircleThreeConstraintKind.Radius)
            {
                var source = radiusBoxes[index].Text.Trim();
                if (source.Length == 0)
                {
                    constraints = Array.Empty<CircleThreeConstraintInput>();
                    message = LF("EnterRadiusConstraint", index + 1);
                    return false;
                }
                result.Add(new CircleThreeConstraintInput(kind, RadiusSource: source));
                continue;
            }

            if (objectBoxes[index].SelectedItem is not DocumentItem selected)
            {
                constraints = Array.Empty<CircleThreeConstraintInput>();
                message = LF("SelectObjectConstraint", index + 1);
                return false;
            }
            if (usedObjects.TryGetValue(selected.Id, out var previousKind)
                && (kind != CircleThreeConstraintKind.Tangent
                    || previousKind != CircleThreeConstraintKind.Tangent))
            {
                constraints = Array.Empty<CircleThreeConstraintInput>();
                message = L("UseDistinctObjects");
                return false;
            }
            usedObjects.TryAdd(selected.Id, kind);

            if (kind == CircleThreeConstraintKind.Point)
            {
                if (selected is not GeometryDocumentItem pointGeometry
                    || pointGeometry.Snapshot.Value is not GeometryPointGeometry)
                {
                    constraints = Array.Empty<CircleThreeConstraintInput>();
                    message = LF("ConstraintRequiresPoint", index + 1);
                    return false;
                }
                result.Add(new CircleThreeConstraintInput(kind, pointGeometry.Id));
                continue;
            }

            if (kind == CircleThreeConstraintKind.Tangent)
            {
                if (selected is GeometryDocumentItem tangentGeometry
                    && tangentGeometry.Snapshot.Value is GeometryLineGeometry or GeometryCircleGeometry)
                {
                    result.Add(new CircleThreeConstraintInput(kind, tangentGeometry.Id));
                    continue;
                }
                if (selected is FormulaDocumentItem formula)
                {
                    result.Add(new CircleThreeConstraintInput(
                        kind, FormulaSource: formula.Expression, Variable: formula.Variable));
                    continue;
                }
                if (selected is ConstructionAxisReferenceItem axis)
                {
                    result.Add(new CircleThreeConstraintInput(
                        kind, ExplicitLine: axis.AsLineGeometry()));
                    continue;
                }

                constraints = Array.Empty<CircleThreeConstraintInput>();
                message = LF("ConstraintRequiresTangentObject", index + 1);
                return false;
            }

            constraints = Array.Empty<CircleThreeConstraintInput>();
            message = LF("ConstraintUnsupported", index + 1);
            return false;
        }

        constraints = result;
        message = string.Empty;
        return true;
    }

    private int ThreeConstraintControlIndex(object sender)
    {
        var typeBoxes = ThreeConstraintTypeBoxes();
        var objectBoxes = ThreeConstraintObjectBoxes();
        var radiusBoxes = ThreeConstraintRadiusBoxes();
        for (var index = 0; index < 3; ++index)
            if (ReferenceEquals(sender, typeBoxes[index]) || ReferenceEquals(sender, objectBoxes[index])
                || ReferenceEquals(sender, radiusBoxes[index]))
                return index;
        return -1;
    }

    private async void CircleConstraintTypeBox_SelectionChanged(object sender, SelectionChangedEventArgs e)
    {
        if (_loadingThreeConstraintControls || _constructionCommand != ConstructionCommandKind.CircleThreeConstraints)
            return;
        var index = ThreeConstraintControlIndex(sender);
        if (index < 0)
            return;
        _loadingThreeConstraintControls = true;
        try
        {
            UpdateThreeConstraintSlotUi(index);
        }
        finally
        {
            _loadingThreeConstraintControls = false;
        }
        _threeConstraintNextSlot = index;
        await RefreshCommandCandidatesAsync();
    }

    private async void CircleConstraintObjectBox_SelectionChanged(object sender, SelectionChangedEventArgs e)
    {
        if (_loadingThreeConstraintControls || _constructionCommand != ConstructionCommandKind.CircleThreeConstraints)
            return;
        var index = ThreeConstraintControlIndex(sender);
        if (index >= 0)
            _threeConstraintNextSlot = FindNextEmptyThreeConstraintSlot((index + 1) % 3);
        await RefreshCommandCandidatesAsync();
    }

    private async void CircleConstraintRadiusBox_KeyDown(object sender, KeyEventArgs e)
    {
        if (e.Key != Key.Enter || _constructionCommand != ConstructionCommandKind.CircleThreeConstraints)
            return;
        e.Handled = true;
        var index = ThreeConstraintControlIndex(sender);
        if (index >= 0)
            _threeConstraintNextSlot = FindNextEmptyThreeConstraintSlot((index + 1) % 3);
        await RefreshCommandCandidatesAsync();
    }

    private async void CircleConstraintRadiusBox_LostKeyboardFocus(object sender, KeyboardFocusChangedEventArgs e)
    {
        if (_loadingThreeConstraintControls || _constructionCommand != ConstructionCommandKind.CircleThreeConstraints)
            return;
        await RefreshCommandCandidatesAsync();
    }

    private void PrefillCommandOperands(
        IReadOnlyList<DocumentItem> firstOptions,
        IReadOnlyList<DocumentItem> secondOptions,
        IReadOnlyList<DocumentItem> selected)
    {
        var first = selected.FirstOrDefault(firstOptions.Contains);
        var second = selected.FirstOrDefault(item => !ReferenceEquals(item, first) && secondOptions.Contains(item));
        CommandFirstBox.SelectedItem = first;
        CommandSecondBox.SelectedItem = second;
    }

    private static bool TryPointConstraint(
        DocumentItem item,
        out LinearFunctionConstraintInput constraint)
    {
        if (item is GeometryDocumentItem point
            && point.Snapshot.Status == GeometryEvaluationStatus.Defined
            && point.Snapshot.Value is GeometryPointGeometry)
        {
            constraint = new LinearFunctionConstraintInput(
                LinearFunctionConstraintKind.Point, PointObjectId: point.Id);
            return true;
        }
        constraint = null!;
        return false;
    }

    private static bool TryLineSupport(DocumentItem item, out LineSupportInput support)
    {
        switch (item)
        {
            case GeometryDocumentItem geometry:
                support = new LineSupportInput(LineSupportKind.GeometryObject, ObjectId: geometry.Id);
                return true;
            case FormulaDocumentItem formula:
                support = new LineSupportInput(
                    LineSupportKind.Formula,
                    FormulaSource: formula.Expression,
                    Variable: formula.Variable);
                return true;
            case ConstructionAxisReferenceItem axis:
                support = new LineSupportInput(
                    axis.Axis == ConstructionAxisKind.X ? LineSupportKind.XAxis : LineSupportKind.YAxis);
                return true;
            default:
                support = null!;
                return false;
        }
    }

    private static bool TryCircleTangentSupport(DocumentItem item, out LineSupportInput support)
    {
        switch (item)
        {
            case GeometryDocumentItem geometry when geometry.Snapshot.Status == GeometryEvaluationStatus.Defined
                && geometry.Snapshot.Value is GeometryLineGeometry or GeometryCircleGeometry:
                support = new LineSupportInput(LineSupportKind.GeometryObject, ObjectId: geometry.Id);
                return true;
            case FormulaDocumentItem formula when !string.IsNullOrWhiteSpace(formula.Expression)
                && !string.IsNullOrWhiteSpace(formula.Variable) && !formula.HasError:
                support = new LineSupportInput(
                    LineSupportKind.Formula,
                    FormulaSource: formula.Expression,
                    Variable: formula.Variable);
                return true;
            case ConstructionAxisReferenceItem axis:
                support = new LineSupportInput(
                    axis.Axis == ConstructionAxisKind.X ? LineSupportKind.XAxis : LineSupportKind.YAxis);
                return true;
            default:
                support = null!;
                return false;
        }
    }

    private bool TryBuildCenterTangentInput(
        DocumentItem first,
        DocumentItem second,
        out CircleCenterTangentInput input,
        out string message)
    {
        input = null!;
        message = string.Empty;
        if (first is not GeometryDocumentItem centerPoint
            || centerPoint.Snapshot.Status != GeometryEvaluationStatus.Defined
            || centerPoint.Snapshot.Value is not GeometryPointGeometry)
        {
            message = L("FirstOperandPoint");
            return false;
        }
        if (!TryCircleTangentSupport(second, out var support))
        {
            message = L("CircleCenterTangentSupportRequired");
            return false;
        }
        input = new CircleCenterTangentInput(centerPoint.Id, support);
        return true;
    }

    private bool TryBuildLinearFunctionConstraints(
        DocumentItem first,
        DocumentItem second,
        out IReadOnlyList<LinearFunctionConstraintInput> constraints,
        out string message)
    {
        constraints = Array.Empty<LinearFunctionConstraintInput>();
        message = string.Empty;

        switch (_constructionCommand)
        {
            case ConstructionCommandKind.LineThroughTwoPoints:
                if (!TryPointConstraint(first, out var firstPoint)
                    || !TryPointConstraint(second, out var secondPoint))
                {
                    message = L("TwoPointObjectsRequired");
                    return false;
                }
                if (first.Id == second.Id)
                {
                    message = L("SelectDifferentPoints");
                    return false;
                }
                constraints = [firstPoint, secondPoint];
                return true;

            case ConstructionCommandKind.LineParallelThroughPoint:
            case ConstructionCommandKind.LinePerpendicularThroughPoint:
            case ConstructionCommandKind.LineTangentThroughPoint:
                if (!TryPointConstraint(first, out var point))
                {
                    message = L("FirstOperandPoint");
                    return false;
                }
                if (!TryLineSupport(second, out var support))
                {
                    message = L("SecondOperandLineReference");
                    return false;
                }
                var kind = _constructionCommand switch
                {
                    ConstructionCommandKind.LineParallelThroughPoint => LinearFunctionConstraintKind.Parallel,
                    ConstructionCommandKind.LinePerpendicularThroughPoint => LinearFunctionConstraintKind.Perpendicular,
                    _ => LinearFunctionConstraintKind.Tangent
                };
                constraints = [point, new LinearFunctionConstraintInput(kind, Support: support)];
                return true;

            case ConstructionCommandKind.LineCommonTangent:
                if (first.Id == second.Id)
                {
                    message = L("SelectDifferentTangentTargets");
                    return false;
                }
                if (!TryLineSupport(first, out var firstSupport)
                    || !TryLineSupport(second, out var secondSupport))
                {
                    message = L("TangentTargetsRequired");
                    return false;
                }
                constraints =
                [
                    new LinearFunctionConstraintInput(
                        LinearFunctionConstraintKind.Tangent, Support: firstSupport),
                    new LinearFunctionConstraintInput(
                        LinearFunctionConstraintKind.Tangent, Support: secondSupport)
                ];
                return true;

            default:
                message = L("NotLinearConstruction");
                return false;
        }
    }

    private bool TryAssignCommandOperand(DocumentItem item)
    {
        if (_constructionCommand == ConstructionCommandKind.None)
            return false;

        if (_constructionCommand is ConstructionCommandKind.FeaturePoints or ConstructionCommandKind.CurvePoint)
        {
            if (!FeatureFormulaBox.Items.Contains(item))
                return false;
            FeatureFormulaBox.SelectedItem = item;
            return true;
        }

        if (_constructionCommand == ConstructionCommandKind.CircleThreeConstraints)
        {
            var slot = Math.Clamp(_threeConstraintNextSlot, 0, 2);
            if (!TrySetThreeConstraintSlotFromItem(slot, item))
            {
                StatusText.Text = L("CircleConstraintInvalid");
                return false;
            }
            _eventLog.Write("UI", $"Construction operand: {_constructionCommand} slot={slot + 1} item={DescribeDocumentItem(item)}");
            _ = RefreshCommandCandidatesAsync();
            return true;
        }

        var firstAccepts = CommandFirstBox.Items.Contains(item);
        var secondAccepts = CommandSecondBox.Items.Contains(item);
        if (!firstAccepts && !secondAccepts)
        {
            StatusText.Text = L("InvalidCommandObject");
            return false;
        }

        var target = _commandNextOperandIndex;
        if (target == 0 && !firstAccepts)
            target = 1;
        else if (target == 1 && !secondAccepts)
            target = 0;
        if ((target == 0 && !firstAccepts) || (target == 1 && !secondAccepts))
            return false;

        _loadingCommandOperands = true;
        try
        {
            if (target == 0)
                CommandFirstBox.SelectedItem = item;
            else
                CommandSecondBox.SelectedItem = item;
        }
        finally
        {
            _loadingCommandOperands = false;
        }

        _commandNextOperandIndex = target == 0 ? 1 : 0;
        _eventLog.Write("UI", $"Construction operand: {_constructionCommand} slot={target + 1} item={DescribeDocumentItem(item)}");
        SyncViewportInteractionState();
        _ = RefreshCommandCandidatesAsync();
        return true;
    }

    private void PlotView_ObjectClicked(object? sender, PlotObjectClickEventArgs e)
    {
        if (_constructionCommand == ConstructionCommandKind.None)
            return;
        var item = _document.Items.FirstOrDefault(candidate => candidate.Id == e.ObjectId)
            ?? (e.ObjectId == _xAxisReference.Id ? _xAxisReference : null)
            ?? (e.ObjectId == _yAxisReference.Id ? _yAxisReference : null);
        if (item is not null)
            TryAssignCommandOperand(item);
    }

    private void PlotView_SelectionRequested(object? sender, PlotSelectionRequestEventArgs e)
    {
        if (_constructionCommand != ConstructionCommandKind.None)
            return;

        CommitEditor();
        _unselectedEditingItem = null;
        _suppressSelectionChanged = true;
        try
        {
            if (e.ObjectId is not { } objectId)
            {
                if (!e.ToggleSelection)
                    ObjectList.UnselectAll();
            }
            else if (_document.Items.FirstOrDefault(item => item.Id == objectId) is { } item)
            {
                if (e.ToggleSelection)
                {
                    if (ObjectList.SelectedItems.Contains(item))
                        ObjectList.SelectedItems.Remove(item);
                    else
                        ObjectList.SelectedItems.Add(item);
                }
                else
                {
                    ObjectList.UnselectAll();
                    ObjectList.SelectedItem = item;
                }
            }
        }
        finally
        {
            _suppressSelectionChanged = false;
        }

        _eventLog.Write("UI", $"Viewport selection: {string.Join(", ", SelectedItems().Select(DescribeDocumentItem))}");
        UpdateSelectionState();
    }

    private async void PlotView_PointDragCompleted(object? sender, PlotPointDragCompletedEventArgs e)
    {
        using var operation = new ActiveDocumentOperation(this);
        if (_constructionCommand != ConstructionCommandKind.None || _engine.Hello is null)
        {
            PlotView.CompletePointDragPreview();
            return;
        }
        if (FindGeometryItem(e.PointObjectId) is not { } point
            || point.Snapshot.DefinitionKind != GeometryDefinitionKind.FreePoint)
        {
            PlotView.CompletePointDragPreview();
            return;
        }

        var historyBefore = CaptureHistorySnapshot();
        var xSource = QuantizeCoordinate(e.Point.X);
        var ySource = QuantizeCoordinate(e.Point.Y);
        CancelPlot();
        _commandQueryCancellation?.Cancel();
        try
        {
            var result = await _engine.UpdateFreePointAsync(point.Id, xSource, ySource);
            ApplyGeometryMutation(result);
            RefreshViewport();
            UpdateSelectionState();
            RecordHistoryChange(historyBefore);
            StatusText.Text = LF("PointDragged", point.KindLabel, xSource, ySource);
            _eventLog.Write("UI", $"Point drag: P{point.Id} -> ({xSource},{ySource}) changed={result.ChangedObjects.Count}");
        }
        catch (McepException exception)
        {
            StatusText.Text = $"{exception.Error.Category}/{exception.Error.Code}: {exception.Error.Message}";
            _eventLog.Write("ERROR", $"Point drag failed: P{point.Id} {exception.Error.Category}/{exception.Error.Code}: {exception.Error.Message}");
        }
        catch (Exception exception)
        {
            StatusText.Text = exception.Message;
            _eventLog.Write("ERROR", $"Point drag failed: P{point.Id} {exception.GetType().Name}: {exception.Message}");
        }
        finally
        {
            PlotView.CompletePointDragPreview();
        }
    }

    private async void PlotView_SegmentDragCompleted(object? sender, PlotSegmentDragCompletedEventArgs e)
    {
        using var operation = new ActiveDocumentOperation(this);
        if (_constructionCommand != ConstructionCommandKind.None || _engine.Hello is null)
        {
            PlotView.CompleteSegmentDragPreview();
            return;
        }

        var segment = FindGeometryItem(e.SegmentObjectId);
        var first = FindGeometryItem(e.FirstPointObjectId);
        var second = FindGeometryItem(e.SecondPointObjectId);
        if (segment is null
            || segment.Snapshot.DefinitionKind != GeometryDefinitionKind.SegmentByPoints
            || first is null
            || second is null
            || first.Snapshot.DefinitionKind != GeometryDefinitionKind.FreePoint
            || second.Snapshot.DefinitionKind != GeometryDefinitionKind.FreePoint
            || first.Snapshot.Value is not GeometryPointGeometry firstOriginal
            || second.Snapshot.Value is not GeometryPointGeometry secondOriginal)
        {
            PlotView.CompleteSegmentDragPreview();
            return;
        }

        var historyBefore = CaptureHistorySnapshot();
        var firstX = QuantizeCoordinate(e.FirstPoint.X);
        var firstY = QuantizeCoordinate(e.FirstPoint.Y);
        var secondX = QuantizeCoordinate(e.SecondPoint.X);
        var secondY = QuantizeCoordinate(e.SecondPoint.Y);
        CancelPlot();
        _commandQueryCancellation?.Cancel();
        var firstApplied = false;
        try
        {
            // Engineには既存のFreePoint更新を2回送るが，UIは途中状態を描かず最後に1回だけ更新する。
            // したがってSegment本体のドラッグは視覚上・Undo上とも1操作として扱われる。
            var firstResult = await _engine.UpdateFreePointAsync(first.Id, firstX, firstY);
            ApplyGeometryMutation(firstResult);
            firstApplied = true;
            var secondResult = await _engine.UpdateFreePointAsync(second.Id, secondX, secondY);
            ApplyGeometryMutation(secondResult);
            RefreshViewport();
            UpdateSelectionState();
            RecordHistoryChange(historyBefore);
            StatusText.Text = L("Ready");
            _eventLog.Write(
                "UI",
                $"Segment drag: S{segment.Id} P{first.Id}->({firstX},{firstY}) P{second.Id}->({secondX},{secondY})");
        }
        catch (McepException exception)
        {
            if (firstApplied)
                await TryRollbackSegmentFirstPointAsync(first.Id, firstOriginal.Point);
            StatusText.Text = $"{exception.Error.Category}/{exception.Error.Code}: {exception.Error.Message}";
            _eventLog.Write(
                "ERROR",
                $"Segment drag failed: S{segment.Id} {exception.Error.Category}/{exception.Error.Code}: {exception.Error.Message}");
            // 1点目だけ更新された場合もあるため，現在のDocument/Engine状態を再描画してpreviewを捨てる。
            RefreshViewport();
            UpdateSelectionState();
        }
        catch (Exception exception)
        {
            if (firstApplied)
                await TryRollbackSegmentFirstPointAsync(first.Id, firstOriginal.Point);
            StatusText.Text = exception.Message;
            _eventLog.Write(
                "ERROR",
                $"Segment drag failed: S{segment.Id} {exception.GetType().Name}: {exception.Message}");
            RefreshViewport();
            UpdateSelectionState();
        }
        finally
        {
            PlotView.CompleteSegmentDragPreview();
        }
    }

    private async Task TryRollbackSegmentFirstPointAsync(ulong pointId, GeometryPointValue original)
    {
        try
        {
            var result = await _engine.UpdateFreePointAsync(
                pointId,
                original.X.ExactSource,
                original.Y.ExactSource);
            ApplyGeometryMutation(result);
        }
        catch (Exception rollbackException)
        {
            _eventLog.Write(
                "ERROR",
                $"Segment drag rollback failed: P{pointId} {rollbackException.GetType().Name}: {rollbackException.Message}");
        }
    }

    private async void CommandOperand_SelectionChanged(object sender, SelectionChangedEventArgs e)
    {
        if (_loadingCommandOperands || _constructionCommand == ConstructionCommandKind.None)
            return;
        _commandNextOperandIndex = ReferenceEquals(sender, CommandFirstBox) ? 1 : 0;
        SyncViewportInteractionState();
        await RefreshCommandCandidatesAsync();
    }

    private static bool IsApproximateGeometryQuery(GeometryQueryQuality quality) =>
        quality is GeometryQueryQuality.RefinedNumeric or GeometryQueryQuality.RefinedNumericIncomplete;

    private int BeginCommandQuery()
    {
        // 入力不成立で早期に戻る場合も，先行照会の結果を無効にする。
        var generation = ++_commandQueryGeneration;
        _commandQueryCancellation?.Cancel();
        _commandQueryCancellation?.Dispose();
        _commandQueryCancellation = null;

        // 再照会後の選択復元用に _selectedCommandCandidate だけ残す。
        // 中クリックによる確定もあるので，ボタンだけでなく候補自体を無効にする。
        _commandCandidates = Array.Empty<GeometryValue>();
        _commandCandidateIndex = -1;
        _commandCandidatesMaterializable = false;
        PlotView.PreviewCandidates = _commandCandidates;
        UpdateCommandCandidateState(L("Calculating"));
        return generation;
    }

    private async Task RefreshCommandCandidatesAsync()
    {
        if (_constructionCommand == ConstructionCommandKind.None || _engine.Hello is null)
            return;
        SyncViewportInteractionState();
        if (_constructionCommand is ConstructionCommandKind.FeaturePoints or ConstructionCommandKind.CurvePoint)
        {
            if (_constructionCommand == ConstructionCommandKind.CurvePoint)
                await RefreshCurvePointCandidatesAsync();
            else
                await RefreshFeatureCandidatesAsync();
            return;
        }
        if (_constructionCommand == ConstructionCommandKind.CircleThreeConstraints)
        {
            await RefreshThreeConstraintCircleCandidatesAsync();
            return;
        }
        var generation = BeginCommandQuery();
        if (CommandFirstBox.SelectedItem is not DocumentItem first
            || CommandSecondBox.SelectedItem is not DocumentItem second)
        {
            SetCommandCandidates(Array.Empty<GeometryValue>(), L("SelectBothOperands"));
            return;
        }
        if (_constructionCommand == ConstructionCommandKind.Intersection && first.Id == second.Id)
        {
            SetCommandCandidates(Array.Empty<GeometryValue>(), L("SelectDifferentObjects"));
            return;
        }
        if (_constructionCommand == ConstructionCommandKind.SegmentByTwoPoints)
        {
            if (first.Id == second.Id)
            {
                SetCommandCandidates(Array.Empty<GeometryValue>(), L("SelectDifferentPoints"));
                return;
            }
            if (first is GeometryDocumentItem firstPoint
                && second is GeometryDocumentItem secondPoint
                && firstPoint.Snapshot.Value is GeometryPointGeometry start
                && secondPoint.Snapshot.Value is GeometryPointGeometry end)
            {
                SetCommandCandidates([new GeometrySegmentGeometry(start.Point, end.Point)], L("NoSolution"));
                return;
            }
            SetCommandCandidates(Array.Empty<GeometryValue>(), L("TwoPointObjectsRequired"));
            return;
        }
        if (_constructionCommand == ConstructionCommandKind.CircleCenterTangent
            && !TryBuildCenterTangentInput(first, second, out _, out var circleTangentMessage))
        {
            SetCommandCandidates(Array.Empty<GeometryValue>(), circleTangentMessage);
            return;
        }
        if (IsLinearFunctionConstruction(_constructionCommand)
            && !TryBuildLinearFunctionConstraints(first, second, out _, out var lineMessage))
        {
            SetCommandCandidates(Array.Empty<GeometryValue>(), lineMessage);
            return;
        }

        try
        {
            IReadOnlyList<GeometryValue> candidates;
            var requiresApproximateConfirmation = false;
            if (_constructionCommand == ConstructionCommandKind.CircleCenterTangent)
            {
                if (!TryBuildCenterTangentInput(first, second, out var input, out var message))
                {
                    SetCommandCandidates(Array.Empty<GeometryValue>(), message);
                    return;
                }
                var result = await _engine.QueryCircleCenterTangentAsync(input, PlotView.Range);
                candidates = result.Candidates.Where(candidate => candidate is GeometryCircleGeometry).ToArray();
                requiresApproximateConfirmation = IsApproximateGeometryQuery(result.Quality);
            }
            else if (IsLinearFunctionConstruction(_constructionCommand))
            {
                if (!TryBuildLinearFunctionConstraints(first, second, out var constraints, out var message))
                {
                    SetCommandCandidates(Array.Empty<GeometryValue>(), message);
                    return;
                }

                var result = await _engine.QueryLinearFunctionConstructionAsync(
                    constraints, PlotView.Range);
                candidates = result.Candidates.Where(candidate => candidate is GeometryLineGeometry).ToArray();
                requiresApproximateConfirmation = IsApproximateGeometryQuery(result.Quality);
                if (result.HasDegenerateFamilies)
                {
                    StatusText.Text = candidates.Count == 0
                        ? L("LineFamilyNone")
                        : L("LineFamilyPartial");
                }
                else if (result.Quality == GeometryQueryQuality.ExactIncomplete)
                {
                    StatusText.Text = candidates.Count == 0
                        ? L(_constructionCommand == ConstructionCommandKind.LineThroughTwoPoints
                            ? "LineTwoPointsUnresolved" : "LineExactIncompleteNone")
                        : L("LineExactIncompletePartial");
                }
            }
            else if (_constructionCommand == ConstructionCommandKind.Intersection)
            {
                if (first is ConstructionAxisReferenceItem || second is ConstructionAxisReferenceItem)
                {
                    if (first is ConstructionAxisReferenceItem firstAxis
                        && second is ConstructionAxisReferenceItem secondAxis)
                    {
                        // x/y軸の組合せは原点だけ。same axisは上のsame-object検査で除外済み。
                        candidates = FilterPointCandidatesToCurrentView([
                            new GeometryPointGeometry(new GeometryPointValue(
                                new GeometryScalar("0", 0.0),
                                new GeometryScalar("0", 0.0)))
                        ]);
                    }
                    else
                    {
                        var axis = first as ConstructionAxisReferenceItem
                            ?? (ConstructionAxisReferenceItem)second;
                        var target = ReferenceEquals(axis, first) ? second : first;
                        LineSupportInput? targetInput = target switch
                        {
                            GeometryDocumentItem geometry
                                when geometry.Snapshot.Status == GeometryEvaluationStatus.Defined
                                    && geometry.Snapshot.Value is GeometrySegmentGeometry
                                        or GeometryLineGeometry or GeometryCircleGeometry
                                => new LineSupportInput(LineSupportKind.GeometryObject, ObjectId: geometry.Id),
                            FormulaDocumentItem formula
                                when !string.IsNullOrWhiteSpace(formula.Expression)
                                    && !string.IsNullOrWhiteSpace(formula.Variable)
                                    && !formula.HasError
                                => new LineSupportInput(
                                    LineSupportKind.Formula,
                                    FormulaSource: formula.Expression,
                                    Variable: formula.Variable),
                            _ => null
                        };

                        if (targetInput is null)
                        {
                            candidates = Array.Empty<GeometryValue>();
                        }
                        else
                        {
                            try
                            {
                                var exact = await _engine.QueryExplicitLineIntersectionsAsync(
                                    axis.AsLineGeometry(), targetInput, PlotView.Range);
                                candidates = FilterPointCandidatesToCurrentView(exact.Candidates);
                                requiresApproximateConfirmation = IsApproximateGeometryQuery(exact.Quality);
                            }
                            catch (McepException exception) when (
                                exception.Error.Category == McepErrorCategory.Geometry
                                && exception.Error.Code.Contains("Unresolved", StringComparison.OrdinalIgnoreCase))
                            {
                                candidates = Array.Empty<GeometryValue>();
                            }

                            // 非polynomial Formula等はexact経路で未対応でも，表示曲線と軸の
                            // 交点を失わせない。AxisもFlattenDocumentItemへ接続してある。
                            if (candidates.Count == 0)
                            {
                                candidates = ViewportIntersectionCandidates(first, second);
                                requiresApproximateConfirmation = candidates.Count != 0;
                                if (candidates.Count != 0)
                                    StatusText.Text = L("IntersectionVisibleFallback");
                            }
                        }
                    }
                }
                else if (first is GeometryDocumentItem firstGeometry && second is GeometryDocumentItem secondGeometry)
                {
                    try
                    {
                        var result = await _engine.QueryIntersectionsAsync(firstGeometry.Id, secondGeometry.Id);
                        candidates = FilterPointCandidatesToCurrentView(result.Candidates);
                        requiresApproximateConfirmation = IsApproximateGeometryQuery(result.Quality);
                    }
                    catch (McepException exception) when (
                        exception.Error.Category == McepErrorCategory.Geometry
                        && exception.Error.Code.Contains("Unresolved", StringComparison.OrdinalIgnoreCase))
                    {
                        candidates = ViewportIntersectionCandidates(first, second);
                        requiresApproximateConfirmation = candidates.Count != 0;
                        if (candidates.Count != 0)
                            StatusText.Text = L("IntersectionViewportFallback");
                    }
                }
                else if (first is FormulaDocumentItem firstFormula
                    && second is FormulaDocumentItem secondFormula
                    && string.Equals(firstFormula.Variable, secondFormula.Variable, StringComparison.Ordinal))
                {
                    // CoreのSolve結果を優先する。有限解に加え，x=a*k+b の
                    // 整数周期解族はEngine側で現在viewportへexactに有限展開する。
                    // 成功した空集合も尊重し，問合せが失敗した場合だけ表示曲線を使う。
                    var queryFailed = false;
                    try
                    {
                        var exact = await _engine.QueryFormulaIntersectionsAsync(
                            firstFormula.Expression,
                            secondFormula.Expression,
                            firstFormula.Variable,
                            PlotView.Range);
                        candidates = FilterPointCandidatesToCurrentView(exact.Candidates);
                        requiresApproximateConfirmation = IsApproximateGeometryQuery(exact.Quality);
                    }
                    catch (McepException)
                    {
                        // Exact Solveはfast pathであり，未対応・resource limit等で
                        // 表示済みcurve同士の交点まで失わせない。
                        candidates = Array.Empty<GeometryValue>();
                        queryFailed = true;
                    }
                    if (queryFailed && candidates.Count == 0)
                    {
                        candidates = ViewportIntersectionCandidates(first, second);
                        requiresApproximateConfirmation = candidates.Count != 0;
                        if (candidates.Count != 0)
                            StatusText.Text = L("IntersectionVisibleFallback");
                    }
                }
                else if ((first is FormulaDocumentItem && second is GeometryDocumentItem)
                    || (first is GeometryDocumentItem && second is FormulaDocumentItem))
                {
                    var formula = first as FormulaDocumentItem ?? (FormulaDocumentItem)second;
                    var geometry = first as GeometryDocumentItem ?? (GeometryDocumentItem)second;

                    // Formula-Line / Formula-Circleは表示polylineを近接判定せず，
                    // Coreへexact equationとして渡す。特に接線FormulaとCircleは
                    // 二重根をexactに1点として得られる。
                    if (geometry.Snapshot.Kind is GeometryObjectKind.Line or GeometryObjectKind.Circle)
                    {
                        try
                        {
                            var exact = await _engine.QueryFormulaGeometryIntersectionsAsync(
                                formula.Expression, formula.Variable, geometry.Id, PlotView.Range);
                            candidates = FilterPointCandidatesToCurrentView(exact.Candidates);
                            requiresApproximateConfirmation = IsApproximateGeometryQuery(exact.Quality);
                        }
                        catch (McepException)
                        {
                            candidates = Array.Empty<GeometryValue>();
                        }
                    }
                    else
                    {
                        candidates = Array.Empty<GeometryValue>();
                    }

                    if (candidates.Count == 0)
                    {
                        candidates = ViewportIntersectionCandidates(first, second);
                        requiresApproximateConfirmation = candidates.Count != 0;
                    }
                }
                else
                {
                    candidates = ViewportIntersectionCandidates(first, second);
                    requiresApproximateConfirmation = candidates.Count != 0;
                }
            }
            else
            {
                candidates = Array.Empty<GeometryValue>();
            }

            if (generation != _commandQueryGeneration)
                return;
            SetCommandCandidates(
                candidates,
                _constructionCommand == ConstructionCommandKind.Intersection
                    ? L("NoIntersectionView")
                    : IsLinearFunctionConstruction(_constructionCommand)
                        ? L("NoLinearFunctionSolution")
                        : _constructionCommand == ConstructionCommandKind.CircleCenterTangent
                            ? L("CircleCenterTangentNoSolution")
                            : L("NoSolution"),
                materializable: true,
                requiresApproximateConfirmation: requiresApproximateConfirmation && candidates.Count != 0);
            if (requiresApproximateConfirmation && candidates.Count != 0)
                StatusText.Text = L("ApproximateCandidateConfirmationRequired");
        }
        catch (McepException exception)
        {
            if (generation != _commandQueryGeneration)
                return;
            SetCommandCandidates(Array.Empty<GeometryValue>(), exception.Error.Message);
            StatusText.Text = $"{exception.Error.Category}/{exception.Error.Code}: {exception.Error.Message}";
        }
        catch (Exception exception)
        {
            if (generation != _commandQueryGeneration)
                return;
            SetCommandCandidates(Array.Empty<GeometryValue>(), exception.Message);
            StatusText.Text = exception.Message;
        }
    }

    private async void FeatureOperand_SelectionChanged(object sender, SelectionChangedEventArgs e)
    {
        if (_loadingCommandOperands || _constructionCommand is not
            (ConstructionCommandKind.FeaturePoints or ConstructionCommandKind.CurvePoint))
            return;
        if (_constructionCommand == ConstructionCommandKind.CurvePoint)
            ++_curvePointEditGeneration;
        await RefreshCommandCandidatesAsync();
    }

    private async Task RefreshFeatureCandidatesAsync()
    {
        var generation = BeginCommandQuery();
        if (FeatureFormulaBox.SelectedItem is not FormulaDocumentItem formula
            || FeatureKindBox.SelectedItem is not ComboBoxItem { Tag: string kind })
        {
            SetCommandCandidates(Array.Empty<GeometryValue>(), L("FeatureSelectFormula"));
            return;
        }
        var operation = kind switch
        {
            "extremum" => GeometryQueryOperation.FormulaExtremum,
            "isolated" => GeometryQueryOperation.FormulaIsolated,
            "hole" => GeometryQueryOperation.FormulaHole,
            "discontinuity" => GeometryQueryOperation.FormulaDiscontinuity,
            "asymptote" => GeometryQueryOperation.FormulaAsymptote,
            _ => throw new InvalidOperationException("Unsupported feature kind")
        };
        var cancellation = new CancellationTokenSource(TimeSpan.FromSeconds(4));
        _commandQueryCancellation = cancellation;
        try
        {
            var result = await _engine.QueryFormulaFeaturesAsync(
                operation, formula.Expression, formula.Variable, PlotView.Range, cancellation.Token);
            if (generation != _commandQueryGeneration)
                return;
            var points = operation == GeometryQueryOperation.FormulaAsymptote
                    ? result.Candidates.OfType<GeometryLineGeometry>()
                        .Cast<GeometryValue>().ToArray()
                : FilterPointCandidatesToCurrentView(result.Candidates);
            var approximate = IsApproximateGeometryQuery(result.Quality);
            SetCommandCandidates(points, L("FeatureNoPoints"),
                requiresApproximateConfirmation: approximate && points.Count != 0);
            if (result.Quality is GeometryQueryQuality.ExactIncomplete
                or GeometryQueryQuality.RefinedNumericIncomplete)
                StatusText.Text = L("FeaturePartialResults");
            else if (approximate && points.Count != 0)
                StatusText.Text = L("ApproximateCandidateConfirmationRequired");
        }
        catch (OperationCanceledException) when (cancellation.IsCancellationRequested)
        {
            if (generation == _commandQueryGeneration)
                SetCommandCandidates(Array.Empty<GeometryValue>(), L("FeatureSearchCancelled"));
        }
        catch (McepException exception)
        {
            if (generation != _commandQueryGeneration)
                return;
            SetCommandCandidates(Array.Empty<GeometryValue>(), exception.Error.Message);
            StatusText.Text = $"{exception.Error.Category}/{exception.Error.Code}: {exception.Error.Message}";
        }
        catch (Exception exception)
        {
            if (generation != _commandQueryGeneration)
                return;
            SetCommandCandidates(Array.Empty<GeometryValue>(), exception.Message);
            StatusText.Text = exception.Message;
        }
        finally
        {
            if (ReferenceEquals(_commandQueryCancellation, cancellation))
                _commandQueryCancellation = null;
            cancellation.Dispose();
        }
    }

    private async Task RefreshCurvePointCandidatesAsync()
    {
        var generation = BeginCommandQuery();
        var coordinate = CurvePointValueBox.Text.Trim();
        if (FeatureFormulaBox.SelectedItem is not FormulaDocumentItem formula
            || coordinate.Length == 0)
        {
            SetCommandCandidates(Array.Empty<GeometryValue>(), L("CurvePointSelectValue"));
            return;
        }

        var cancellation = new CancellationTokenSource(TimeSpan.FromSeconds(4));
        _commandQueryCancellation = cancellation;
        try
        {
            var result = CurvePointAxisBox.SelectedIndex == 1
                ? await _engine.QueryFormulaIntersectionsAsync(
                    formula.Expression, coordinate, formula.Variable, PlotView.Range, cancellation.Token)
                : await _engine.QueryFormulaPointAtXAsync(
                    formula.Expression, formula.Variable, coordinate, PlotView.Range, cancellation.Token);
            if (generation != _commandQueryGeneration)
                return;
            var candidates = FilterPointCandidatesToCurrentView(result.Candidates);
            var approximate = IsApproximateGeometryQuery(result.Quality);
            SetCommandCandidates(candidates, L("CurvePointNoCandidates"),
                requiresApproximateConfirmation: approximate && candidates.Count != 0);
            if (result.Quality is GeometryQueryQuality.ExactIncomplete
                or GeometryQueryQuality.RefinedNumericIncomplete)
                StatusText.Text = L("FeaturePartialResults");
        }
        catch (OperationCanceledException) when (cancellation.IsCancellationRequested)
        {
            if (generation == _commandQueryGeneration)
                SetCommandCandidates(Array.Empty<GeometryValue>(), L("FeatureSearchCancelled"));
        }
        catch (McepException exception)
        {
            if (generation != _commandQueryGeneration)
                return;
            SetCommandCandidates(Array.Empty<GeometryValue>(), exception.Error.Message);
            StatusText.Text = $"{exception.Error.Category}/{exception.Error.Code}: {exception.Error.Message}";
        }
        catch (Exception exception)
        {
            if (generation != _commandQueryGeneration)
                return;
            SetCommandCandidates(Array.Empty<GeometryValue>(), exception.Message);
            StatusText.Text = exception.Message;
        }
        finally
        {
            if (ReferenceEquals(_commandQueryCancellation, cancellation))
                _commandQueryCancellation = null;
            cancellation.Dispose();
        }
    }

    private async void CurvePointAxisBox_SelectionChanged(object sender, SelectionChangedEventArgs e)
    {
        if (_loadingCommandOperands || _constructionCommand != ConstructionCommandKind.CurvePoint)
            return;
        ++_curvePointEditGeneration;
        await RefreshCurvePointCandidatesAsync();
    }

    private async void CurvePointValueBox_TextChanged(object sender, TextChangedEventArgs e)
    {
        if (_loadingCommandOperands || _constructionCommand != ConstructionCommandKind.CurvePoint)
            return;
        _commandQueryCancellation?.Cancel();
        ++_commandQueryGeneration;
        var edit = ++_curvePointEditGeneration;
        SetCommandCandidates(Array.Empty<GeometryValue>(), L("CurvePointSelectValue"));
        await Task.Delay(300);
        if (_constructionCommand == ConstructionCommandKind.CurvePoint && edit == _curvePointEditGeneration)
            await RefreshCurvePointCandidatesAsync();
    }

    private async void CurvePointValueBox_KeyDown(object sender, KeyEventArgs e)
    {
        if (e.Key != Key.Enter || _constructionCommand != ConstructionCommandKind.CurvePoint)
            return;
        e.Handled = true;
        ++_curvePointEditGeneration;
        await RefreshCurvePointCandidatesAsync();
    }

    private async Task RefreshThreeConstraintCircleCandidatesAsync()
    {
        var generation = BeginCommandQuery();
        if (!TryBuildThreeConstraintInputs(out var constraints, out var message))
        {
            SetCommandCandidates(Array.Empty<GeometryValue>(), message);
            return;
        }

        // Engine側のFormula探索上限3秒に，IPCとmaterializeの余裕を与える。
        var cancellation = new CancellationTokenSource(TimeSpan.FromSeconds(4));
        _commandQueryCancellation = cancellation;
        try
        {
            var result = await _engine.QueryCirclesFromThreeConstraintsAsync(
                constraints, PlotView.Range, cancellation.Token);
            if (generation != _commandQueryGeneration)
                return;
            var circles = result.Candidates.Where(candidate => candidate is GeometryCircleGeometry).ToArray();
            var emptyMessage = result.HasDegenerateFamilies
                ? L("CircleFamilyNoIsolated")
                : result.Quality == GeometryQueryQuality.RefinedNumericIncomplete
                    ? L("CircleBoundedNone")
                    : L("CircleNoSolution");
            var exactCandidate = result.Quality is GeometryQueryQuality.Exact
                or GeometryQueryQuality.ExactIncomplete;
            // 数値候補も選択・作成は可能だが，commit直前に明示確認を要求する。
            SetCommandCandidates(
                circles,
                emptyMessage,
                materializable: true,
                requiresApproximateConfirmation: !exactCandidate && circles.Length != 0);
            if (!exactCandidate && circles.Length != 0)
                StatusText.Text = L("CircleNumericPreviewOnly");
            else if (result.HasDegenerateFamilies)
                StatusText.Text = circles.Length == 0
                    ? L("CircleFamilyChangeConstraint")
                    : L("CircleFamilyPartial");
            else if (result.Quality == GeometryQueryQuality.RefinedNumeric)
                StatusText.Text = L("TangentFamiliesShowing");
            else if (result.Quality == GeometryQueryQuality.RefinedNumericIncomplete)
                StatusText.Text = circles.Length == 0
                    ? L("CircleBoundedNotProof")
                    : L("CircleBoundedPartial");
        }
        catch (OperationCanceledException) when (cancellation.IsCancellationRequested)
        {
            if (generation == _commandQueryGeneration)
                SetCommandCandidates(Array.Empty<GeometryValue>(), L("CircleSearchCancelled"));
        }
        catch (McepException exception)
        {
            if (generation != _commandQueryGeneration)
                return;
            SetCommandCandidates(Array.Empty<GeometryValue>(), exception.Error.Message);
            StatusText.Text = $"{exception.Error.Category}/{exception.Error.Code}: {exception.Error.Message}";
        }
        catch (Exception exception)
        {
            if (generation != _commandQueryGeneration)
                return;
            SetCommandCandidates(Array.Empty<GeometryValue>(), exception.Message);
            StatusText.Text = exception.Message;
        }
        finally
        {
            if (ReferenceEquals(_commandQueryCancellation, cancellation))
                _commandQueryCancellation = null;
            cancellation.Dispose();
        }
    }

    private IReadOnlyList<GeometryValue> ViewportIntersectionCandidates(DocumentItem first, DocumentItem second)
    {
        var points = PlotView.FindVisibleIntersections(first, second);
        return points.Select(point => (GeometryValue)new GeometryPointGeometry(
            new GeometryPointValue(
                new GeometryScalar(QuantizeCoordinate(point.X), point.X),
                new GeometryScalar(QuantizeCoordinate(point.Y), point.Y))))
            .ToArray();
    }

    private IReadOnlyList<GeometryValue> FilterPointCandidatesToCurrentView(
        IReadOnlyList<GeometryValue> candidates)
    {
        var range = PlotView.Range;
        return candidates.Where(candidate =>
        {
            if (candidate is not GeometryPointGeometry point
                || point.Point.X.Approximation is not { } x
                || point.Point.Y.Approximation is not { } y)
                return false;
            return x >= range.XMinimum && x <= range.XMaximum
                && y >= range.YMinimum && y <= range.YMaximum;
        }).ToArray();
    }

    private void SetCommandCandidates(
        IReadOnlyList<GeometryValue> candidates,
        string? emptyMessage = null,
        bool materializable = true,
        bool requiresApproximateConfirmation = false)
    {
        // Viewport再評価やTextBoxのfocus移動で同じqueryが非同期に再発行されることがある。
        // 以前は結果が返るたびにindex=0へ戻していたため，画面で選択したcandidateと
        // OKでmaterializeするcandidateが食い違うraceがあった。exact sourceをkeyにして
        // 同じcandidateが新しい結果にも存在する限りselectionを保持する。
        var selectedKey = _selectedCommandCandidate is null
            ? null
            : CommandCandidateIdentity(_selectedCommandCandidate);

        _commandCandidates = candidates;
        _commandCandidateIndex = -1;
        _selectedCommandCandidate = null;
        if (candidates.Count != 0)
        {
            if (selectedKey is not null)
            {
                for (var index = 0; index < candidates.Count; ++index)
                {
                    if (!string.Equals(
                            CommandCandidateIdentity(candidates[index]),
                            selectedKey,
                            StringComparison.Ordinal))
                        continue;
                    _commandCandidateIndex = index;
                    break;
                }
            }

            if (_commandCandidateIndex < 0)
                _commandCandidateIndex = 0;
            _selectedCommandCandidate = candidates[_commandCandidateIndex];
        }

        _commandCandidatesMaterializable = materializable;
        _commandCandidatesRequireApproximateConfirmation = requiresApproximateConfirmation;
        PlotView.PreviewCandidates = candidates;
        PlotView.SelectedPreviewCandidateIndex = _commandCandidateIndex;
        UpdateCommandCandidateState(emptyMessage);
    }

    private static string CommandCandidateIdentity(GeometryValue candidate) => candidate switch
    {
        GeometryPointGeometry point =>
            $"P|{point.Point.X.ExactSource}|{point.Point.Y.ExactSource}",
        GeometryLineGeometry line =>
            $"L|{line.First.X.ExactSource}|{line.First.Y.ExactSource}|{line.Second.X.ExactSource}|{line.Second.Y.ExactSource}",
        GeometrySegmentGeometry segment =>
            $"S|{segment.Start.X.ExactSource}|{segment.Start.Y.ExactSource}|{segment.End.X.ExactSource}|{segment.End.Y.ExactSource}",
        GeometryCircleGeometry circle =>
            $"C|{circle.Center.X.ExactSource}|{circle.Center.Y.ExactSource}|{circle.RadiusSquared.ExactSource}",
        _ => $"{candidate.Kind}|{candidate}"
    };

    private void UpdateCommandCandidateState(string? emptyMessage = null)
    {
        var count = _commandCandidates.Count;
        if (count == 0)
            CommandSolutionText.Text = emptyMessage ?? L("NoSolution");
        else
            CommandSolutionText.Text = LF("SolutionCounter", _commandCandidateIndex + 1, count);

        var hasCandidate = _commandCandidateIndex >= 0 && _commandCandidateIndex < count;
        CommandApplyButton.IsEnabled = hasCandidate && _commandCandidatesMaterializable && !_committingCommand;
        CommandOkButton.IsEnabled = hasCandidate && _commandCandidatesMaterializable && !_committingCommand;
        PreviousSolutionButton.IsEnabled = count > 1 && !_committingCommand;
        NextSolutionButton.IsEnabled = count > 1 && !_committingCommand;
        PlotView.SelectedPreviewCandidateIndex = _commandCandidateIndex;
    }

    private void PreviousSolutionButton_Click(object sender, RoutedEventArgs e) => CycleCommandCandidate(-1);

    private void NextSolutionButton_Click(object sender, RoutedEventArgs e) => CycleCommandCandidate(1);

    private void CycleCommandCandidate(int delta)
    {
        if (_commandCandidates.Count <= 1)
            return;
        _commandCandidateIndex = (_commandCandidateIndex + delta + _commandCandidates.Count) % _commandCandidates.Count;
        _selectedCommandCandidate = _commandCandidates[_commandCandidateIndex];
        _eventLog.Write("UI", $"Construction candidate: {_constructionCommand} {_commandCandidateIndex + 1}/{_commandCandidates.Count}");
        UpdateCommandCandidateState();
    }

    private void PlotView_CandidateClicked(object? sender, PlotCandidateClickEventArgs e)
    {
        if (_constructionCommand == ConstructionCommandKind.None
            || e.CandidateIndex < 0 || e.CandidateIndex >= _commandCandidates.Count)
            return;
        _commandCandidateIndex = e.CandidateIndex;
        _selectedCommandCandidate = _commandCandidates[_commandCandidateIndex];
        _eventLog.Write("UI", $"Construction candidate clicked: {_constructionCommand} {_commandCandidateIndex + 1}/{_commandCandidates.Count}");
        UpdateCommandCandidateState();
    }

    private async void PlotView_MiddleClickConfirmed(object? sender, EventArgs e)
    {
        if (_constructionCommand == ConstructionCommandKind.None)
            return;
        await CommitCommandCandidateAsync(closeAfterCommit: true);
    }

    private async void CommandApplyButton_Click(object sender, RoutedEventArgs e) =>
        await CommitCommandCandidateAsync(closeAfterCommit: false);

    private async void CommandOkButton_Click(object sender, RoutedEventArgs e) =>
        await CommitCommandCandidateAsync(closeAfterCommit: true);

    private void CommandCancelButton_Click(object sender, RoutedEventArgs e)
    {
        _eventLog.Write("UI", $"Construction cancel: {_constructionCommand}");
        EndConstructionCommand();
    }

    private async Task CommitCommandCandidateAsync(bool closeAfterCommit)
    {
        using var operation = new ActiveDocumentOperation(this);
        if (_committingCommand || _engine.Hello is null
            || _commandCandidateIndex < 0 || _commandCandidateIndex >= _commandCandidates.Count)
            return;
        if (!_commandCandidatesMaterializable)
            return;

        // commit開始時点のcandidateを固定する。focus移動等で別のRefreshCommandCandidatesAsyncが
        // 完了しても，ユーザが実際に選んだcandidateを途中で先頭へ差し替えない。
        var candidateIndex = _commandCandidateIndex;
        var candidate = _selectedCommandCandidate ?? _commandCandidates[candidateIndex];
        var holeMarker = _constructionCommand == ConstructionCommandKind.FeaturePoints
            && FeatureKindBox.SelectedItem is ComboBoxItem { Tag: "hole" };
        var discontinuityMarker = _constructionCommand == ConstructionCommandKind.FeaturePoints
            && FeatureKindBox.SelectedItem is ComboBoxItem { Tag: "discontinuity" };

        if (_commandCandidatesRequireApproximateConfirmation)
        {
            var decision = MessageBox.Show(
                this,
                L("ApproximateConstructionConfirm"),
                L("ApproximateConstructionConfirmTitle"),
                MessageBoxButton.OKCancel,
                MessageBoxImage.Warning,
                MessageBoxResult.Cancel);
            if (decision != MessageBoxResult.OK)
                return;
            _eventLog.Write(
                "UI",
                $"Approximate construction accepted: {_constructionCommand} candidate={candidateIndex + 1}/{_commandCandidates.Count}");
        }

        var historyBefore = CaptureHistorySnapshot();
        _committingCommand = true;
        _eventLog.Write("UI", $"Construction commit: {_constructionCommand} candidate={candidateIndex + 1}/{_commandCandidates.Count} close={closeAfterCommit}");
        UpdateCommandCandidateState();
        try
        {
            if (candidate is GeometryPointGeometry point)
            {
                var openMarker = holeMarker;
                if (discontinuityMarker && FeatureFormulaBox.SelectedItem is FormulaDocumentItem source)
                {
                    try
                    {
                        var defined = await _engine.QueryFormulaPointAtXAsync(
                            source.Expression, source.Variable,
                            point.Point.X.ExactSource, PlotView.Range);
                        openMarker = !defined.Candidates.OfType<GeometryPointGeometry>().Any(value =>
                            value.Point.Y.ExactSource == point.Point.Y.ExactSource
                            || value.Point.Y.Approximation is { } actual
                                && point.Point.Y.Approximation is { } limit
                                && Math.Abs(actual - limit) <= 1e-11 * Math.Max(1, Math.Abs(limit)));
                    }
                    catch (McepException exception)
                    {
                        _eventLog.Write("UI", $"Discontinuity marker check failed: {exception.Error.Code}");
                    }
                }
                var objectId = _document.AllocateObjectId();
                var result = await _engine.AddFreePointAsync(
                    objectId, point.Point.X.ExactSource, point.Point.Y.ExactSource);
                ApplyGeometryMutation(result);
                if (openMarker && FindGeometryItem(objectId) is { } created)
                    created.IsHoleMarker = true;
                RefreshViewport();
                StatusText.Text = L(holeMarker ? "FeatureHoleCreated"
                    : discontinuityMarker ? "FeatureDiscontinuityCreated"
                    : _constructionCommand == ConstructionCommandKind.FeaturePoints
                        ? "FeaturePointCreated"
                        : _constructionCommand == ConstructionCommandKind.CurvePoint
                            ? "CurvePointCreated" : "IntersectionCreated");
            }
            else if (candidate is GeometryLineGeometry asymptote
                && _constructionCommand == ConstructionCommandKind.FeaturePoints)
            {
                var objectId = _document.AllocateObjectId();
                var result = await _engine.AddExplicitLineAsync(
                    objectId, asymptote.First, asymptote.Second);
                ApplyGeometryMutation(result);
                RefreshViewport();
                StatusText.Text = L("FeatureAsymptoteCreated");
            }
            else if (candidate is GeometrySegmentGeometry
                && _constructionCommand == ConstructionCommandKind.SegmentByTwoPoints
                && CommandFirstBox.SelectedItem is GeometryDocumentItem firstPoint
                && CommandSecondBox.SelectedItem is GeometryDocumentItem secondPoint
                && firstPoint.Id != secondPoint.Id)
            {
                var objectId = _document.AllocateObjectId();
                var result = await _engine.AddSegmentAsync(objectId, firstPoint.Id, secondPoint.Id);
                ApplyGeometryMutation(result);
                RefreshViewport();
                StatusText.Text = L("SegmentCreated");
            }
            else if (candidate is GeometryLineGeometry line
                && IsLinearFunctionConstruction(_constructionCommand))
            {
                if (!CanRepresentAsFunction(line))
                {
                    // 垂直線だけはCartesian y=f(x)へ落とせない。作図結果そのものを失わせず，
                    // document上の独立Exact Lineとして保存する。非垂直線は従来どおりFormula化する。
                    var objectId = _document.AllocateObjectId();
                    var result = await _engine.AddExplicitLineAsync(
                        objectId, line.First, line.Second);
                    ApplyGeometryMutation(result);
                    RefreshViewport();
                    StatusText.Text = L("LineCreatedGeometry");
                }
                else
                {
                    var lineExpression = LineFunctionExpression(line);
                    try
                    {
                        // GeometryQueryはpreview用にLineの二点を返すため，GUIで一次式へ戻すと
                        // b+((b+m)-b)x のような正しいが冗長な式になる。documentへ保存する前に
                        // mmCal自身の通常評価器へ一度だけ通し，canonicalな一次式へ戻す。
                        lineExpression = await _engine.NormalizeExpressionAsync(lineExpression);
                    }
                    catch (McepException exception)
                    {
                        // 簡約は表示品質の処理なので，失敗しても正しい構築結果そのものは失わせない。
                        _eventLog.Write(
                            "UI",
                            $"Line expression normalization failed: {exception.Error.Category}/{exception.Error.Code}: {exception.Error.Message}");
                    }

                    var formula = _document.AddFormula(lineExpression, "x");
                    // 非垂直線は通常の一次Formulaとして保持し，既存の編集UXを維持する。
                    await PlotItemsAsync([formula], selectedOnly: true, force: false);
                    StatusText.Text = AutoReplotEnabled
                        ? LF("LineCreated", formula.FunctionName)
                        : LF("LineCreatedPaused", formula.FunctionName);
                }
            }
            else if (candidate is GeometryCircleGeometry circle
                && _constructionCommand == ConstructionCommandKind.CircleCenterTangent)
            {
                if (CommandFirstBox.SelectedItem is not GeometryDocumentItem centerPoint)
                    throw new InvalidOperationException(L("FirstOperandPoint"));
                var circleId = _document.AllocateObjectId();
                var radiusSource = circle.PositiveRadius?.ExactSource
                    ?? $"sqrt[({circle.RadiusSquared.ExactSource})]";
                var circleResult = await _engine.AddCircleByCenterRadiusAsync(
                    circleId, centerPoint.Id, radiusSource);
                ApplyGeometryMutation(circleResult);
                RefreshViewport();
                StatusText.Text = L("CircleCenterTangentCreated");
            }
            else if (candidate is GeometryCircleGeometry threeConstraintCircle
                && _constructionCommand == ConstructionCommandKind.CircleThreeConstraints)
            {
                var centerId = _document.AllocateObjectId();
                var centerResult = await _engine.AddFreePointAsync(
                    centerId, threeConstraintCircle.Center.X.ExactSource, threeConstraintCircle.Center.Y.ExactSource);
                ApplyGeometryMutation(centerResult);

                var circleId = _document.AllocateObjectId();
                try
                {
                    var radiusSource = threeConstraintCircle.PositiveRadius?.ExactSource
                        ?? $"sqrt[({threeConstraintCircle.RadiusSquared.ExactSource})]";
                    var circleResult = await _engine.AddCircleByCenterRadiusAsync(
                        circleId, centerId, radiusSource);
                    ApplyGeometryMutation(circleResult);
                    RefreshViewport();
                    StatusText.Text = L("CircleThreeCreated");
                }
                catch
                {
                    try
                    {
                        var cleanup = await _engine.EraseGeometryCascadeAsync(centerId);
                        ApplyGeometryMutation(cleanup);
                    }
                    catch
                    {
                        // 元の例外を優先する。
                    }
                    throw;
                }
            }
            else
            {
                throw new InvalidOperationException(L("CandidateCannotMaterialize"));
            }

            if (_commandCandidatesRequireApproximateConfirmation)
                StatusText.Text = L("ApproximateConstructionAccepted");

            RecordHistoryChange(historyBefore);

            if (closeAfterCommit)
            {
                EndConstructionCommand(restoreEditor: false);
                ClearObjectSelection();
            }
        }
        catch (McepException exception)
        {
            StatusText.Text = $"{exception.Error.Category}/{exception.Error.Code}: {exception.Error.Message}";
        }
        catch (Exception exception)
        {
            StatusText.Text = exception.Message;
        }
        finally
        {
            _committingCommand = false;
            if (_constructionCommand != ConstructionCommandKind.None)
                UpdateCommandCandidateState();
        }
    }

    private static bool CanRepresentAsFunction(GeometryLineGeometry line)
    {
        if (line.First.X.Approximation is not { } x1 || line.Second.X.Approximation is not { } x2)
            return false;
        var scale = Math.Max(1.0, Math.Max(Math.Abs(x1), Math.Abs(x2)));
        return Math.Abs(x2 - x1) > 1e-12 * scale;
    }

    private static string LineFunctionExpression(GeometryLineGeometry line)
    {
        var x1 = line.First.X.ExactSource;
        var y1 = line.First.Y.ExactSource;
        var x2 = line.Second.X.ExactSource;
        var y2 = line.Second.Y.ExactSource;

        // Engineの接線queryは非垂直線をx=0,1上の二点へcanonicalizeして返す。
        // この場合は一般二点式へ戻さず，分母とx-offsetを最初から除いた形で保持する。
        // 巨大なexact tangent point同士の差商を毎回simplifyする必要がなくなる。
        if (x1 == "0" && x2 == "1")
            return $"({y1})+(({y2})-({y1}))*x";

        // 一般Lineは点傾き形をexact sourceのまま保持する。
        return $"({y1})+((({y2})-({y1}))/(({x2})-({x1})))*(x-({x1}))";
    }

    private void EndConstructionCommand(bool restoreEditor = true)
    {
        if (_constructionCommand == ConstructionCommandKind.None)
            return;
        _commandQueryCancellation?.Cancel();
        _commandQueryCancellation?.Dispose();
        _commandQueryCancellation = null;
        var endedCommand = _constructionCommand;
        _constructionCommand = ConstructionCommandKind.None;
        _eventLog.Write("UI", $"Construction end: {endedCommand}");
        ++_commandQueryGeneration;
        ++_curvePointEditGeneration;
        _commandCandidates = Array.Empty<GeometryValue>();
        _commandCandidateIndex = -1;
        _selectedCommandCandidate = null;
        _commandCandidatesMaterializable = true;
        _commandCandidatesRequireApproximateConfirmation = false;
        _commandNextOperandIndex = 0;
        _committingCommand = false;
        CommandPanel.Visibility = Visibility.Collapsed;
        StandardCommandOperandsPanel.Visibility = Visibility.Visible;
        FeatureOperandsPanel.Visibility = Visibility.Collapsed;
        ThreeConstraintOperandsPanel.Visibility = Visibility.Collapsed;
        CommandFirstBox.ItemsSource = null;
        CommandSecondBox.ItemsSource = null;
        FeatureFormulaBox.ItemsSource = null;
        _loadingThreeConstraintControls = true;
        try
        {
            foreach (var box in ThreeConstraintTypeBoxes())
                box.ItemsSource = null;
            foreach (var box in ThreeConstraintObjectBoxes())
                box.ItemsSource = null;
            foreach (var box in ThreeConstraintRadiusBoxes())
                box.Clear();
        }
        finally
        {
            _loadingThreeConstraintControls = false;
        }
        _threeConstraintNextSlot = 0;
        PlotView.CommandPreviewActive = false;
        PlotView.AllowWorldClickDuringConstruction = false;
        PlotView.Cursor = null;
        PointerToolButton.IsChecked = true;
        SegmentToolButton.IsChecked = false;
        PlotView.AxisPickingEnabled = false;
        PlotView.PreviewCandidates = Array.Empty<GeometryValue>();
        PlotView.SelectedPreviewCandidateIndex = -1;
        SyncViewportInteractionState();
        if (restoreEditor)
            UpdateSelectionState();
        else
        {
            MoveObjectUpButton.IsEnabled = CanMoveSelectedObjects(-1);
            MoveObjectDownButton.IsEnabled = CanMoveSelectedObjects(+1);
        }
    }

    private async void PlotView_WorldClicked(object? sender, PlotWorldClickEventArgs e)
    {
        using var operation = new ActiveDocumentOperation(this);
        if (_engine.Hello is null)
            return;

        _eventLog.Write("UI", $"Viewport click: tool={_toolMode} point=({e.Point.X:G12},{e.Point.Y:G12})");
        var historyBefore = CaptureHistorySnapshot();
        try
        {
            if (_constructionCommand == ConstructionCommandKind.SegmentByTwoPoints)
            {
                var chosen = FindPointNear(e.Point, 8.0);
                if (chosen is null)
                {
                    var pointId = await CreateFreePointAsync(e.Point);
                    chosen = FindGeometryItem(pointId);
                    var first = CommandFirstBox.SelectedItem;
                    var second = CommandSecondBox.SelectedItem;
                    _loadingCommandOperands = true;
                    try
                    {
                        var points = PointConstructionOptions();
                        CommandFirstBox.ItemsSource = points;
                        CommandSecondBox.ItemsSource = points;
                        CommandFirstBox.SelectedItem = first;
                        CommandSecondBox.SelectedItem = second;
                    }
                    finally
                    {
                        _loadingCommandOperands = false;
                    }
                    RecordHistoryChange(historyBefore);
                }
                if (chosen is not null)
                {
                    TryAssignCommandOperand(chosen);
                    if (CommandSecondBox.SelectedItem is null)
                        StatusText.Text = L("SelectSecondSegmentPoint");
                }
                return;
            }
            switch (_toolMode)
            {
                case PlotToolMode.Point:
                {
                    await CreateFreePointAsync(e.Point);
                    ClearObjectSelection();
                    StatusText.Text = L("PointCreated");
                    break;
                }
                case PlotToolMode.CircleRadius:
                {
                    var centerId = await FindOrCreatePointAsync(e.Point);
                    SetCircleRadiusCenter(centerId);
                    NewCircleRadiusBox.Focus();
                    StatusText.Text = L("CircleRadiusPrompt");
                    break;
                }
                case PlotToolMode.Segment:
                case PlotToolMode.Line:
                case PlotToolMode.Circle:
                    await HandleBinaryConstructionClickAsync(e.Point, _toolMode);
                    break;
            }
            RecordHistoryChange(historyBefore);
        }
        catch (McepException exception)
        {
            StatusText.Text = $"{exception.Error.Category}/{exception.Error.Code}: {exception.Error.Message}";
            _pendingConstructionPointId = null;
        }
        catch (Exception exception)
        {
            StatusText.Text = exception.Message;
            _pendingConstructionPointId = null;
        }
    }

    private void ShowPointCreatePanel()
    {
        CommandPanel.Visibility = Visibility.Collapsed;
        FormulaEditorPanel.Visibility = Visibility.Collapsed;
        ParametricEditorPanel.Visibility = Visibility.Collapsed;
        GeometryEditorPanel.Visibility = Visibility.Collapsed;
        CircleRadiusCreatePanel.Visibility = Visibility.Collapsed;
        NoSelectionText.Visibility = Visibility.Collapsed;
        PointCreatePanel.Visibility = Visibility.Visible;
    }

    private async void NewPointCoordinateBox_KeyDown(object sender, KeyEventArgs e)
    {
        if (e.Key != Key.Enter)
            return;
        e.Handled = true;
        await CreatePointFromCoordinateBoxesAsync();
    }

    private async void CreatePointButton_Click(object sender, RoutedEventArgs e) =>
        await CreatePointFromCoordinateBoxesAsync();

    private void CancelPointButton_Click(object sender, RoutedEventArgs e) =>
        SetToolMode(PlotToolMode.Pointer);

    private async Task CreatePointFromCoordinateBoxesAsync()
    {
        using var operation = new ActiveDocumentOperation(this);
        var x = NewPointXBox.Text.Trim();
        var y = NewPointYBox.Text.Trim();
        if (x.Length == 0 || y.Length == 0)
        {
            StatusText.Text = L("BothCoordinatesRequired");
            return;
        }

        var historyBefore = CaptureHistorySnapshot();
        try
        {
            await CreateFreePointAsync(x, y);
            NewPointXBox.Clear();
            NewPointYBox.Clear();
            ClearObjectSelection();
            NewPointXBox.Focus();
            RecordHistoryChange(historyBefore);
            StatusText.Text = L("PointCreated");
        }
        catch (McepException exception)
        {
            StatusText.Text = $"{exception.Error.Category}/{exception.Error.Code}: {exception.Error.Message}";
        }
        catch (Exception exception)
        {
            StatusText.Text = exception.Message;
        }
    }

    private void ShowCircleRadiusCreatePanel()
    {
        CommandPanel.Visibility = Visibility.Collapsed;
        FormulaEditorPanel.Visibility = Visibility.Collapsed;
        ParametricEditorPanel.Visibility = Visibility.Collapsed;
        GeometryEditorPanel.Visibility = Visibility.Collapsed;
        PointCreatePanel.Visibility = Visibility.Collapsed;
        NoSelectionText.Visibility = Visibility.Collapsed;
        CircleRadiusCreatePanel.Visibility = Visibility.Visible;
        RefreshCircleRadiusCenterPicker();
    }

    private GeometryDocumentItem[] PointItems() =>
        _document.Items.OfType<GeometryDocumentItem>()
            .Where(item => item.Snapshot.Status == GeometryEvaluationStatus.Defined
                && item.Snapshot.Value is GeometryPointGeometry)
            .ToArray();

    private void RefreshCircleRadiusCenterPicker()
    {
        _loadingCircleRadiusCenterPicker = true;
        try
        {
            NewCircleCenterBox.ItemsSource = PointItems();
            NewCircleCenterBox.SelectedValue = _pendingCircleRadiusCenterId;
        }
        finally
        {
            _loadingCircleRadiusCenterPicker = false;
        }
    }

    private void SetCircleRadiusCenter(ulong centerId)
    {
        _pendingCircleRadiusCenterId = centerId;
        RefreshCircleRadiusCenterPicker();
    }

    private void NewCircleCenterBox_SelectionChanged(object sender, SelectionChangedEventArgs e)
    {
        if (_loadingCircleRadiusCenterPicker)
            return;
        _pendingCircleRadiusCenterId = NewCircleCenterBox.SelectedValue is ulong id ? id : null;
    }

    private async void NewCircleCenterCoordinateBox_KeyDown(object sender, KeyEventArgs e)
    {
        if (e.Key != Key.Enter)
            return;
        e.Handled = true;
        await CreateAndUseCircleCenterAsync();
    }

    private async void CreateCircleCenterPointButton_Click(object sender, RoutedEventArgs e) =>
        await CreateAndUseCircleCenterAsync();

    private async Task CreateAndUseCircleCenterAsync()
    {
        using var operation = new ActiveDocumentOperation(this);
        var x = NewCircleCenterXBox.Text.Trim();
        var y = NewCircleCenterYBox.Text.Trim();
        if (x.Length == 0 || y.Length == 0)
        {
            StatusText.Text = L("BothCenterCoordinatesRequired");
            return;
        }

        var historyBefore = CaptureHistorySnapshot();
        try
        {
            var id = await CreateFreePointAsync(x, y);
            SetCircleRadiusCenter(id);
            NewCircleCenterXBox.Clear();
            NewCircleCenterYBox.Clear();
            NewCircleRadiusBox.Focus();
            RecordHistoryChange(historyBefore);
            StatusText.Text = L("CenterCreatedPrompt");
        }
        catch (McepException exception)
        {
            StatusText.Text = $"{exception.Error.Category}/{exception.Error.Code}: {exception.Error.Message}";
        }
        catch (Exception exception)
        {
            StatusText.Text = exception.Message;
        }
    }

    private async void NewCircleRadiusBox_KeyDown(object sender, KeyEventArgs e)
    {
        if (e.Key != Key.Enter)
            return;
        e.Handled = true;
        await CreateCircleByCenterRadiusAsync();
    }

    private async void CreateCircleRadiusButton_Click(object sender, RoutedEventArgs e) =>
        await CreateCircleByCenterRadiusAsync();

    private void CancelCircleRadiusButton_Click(object sender, RoutedEventArgs e) =>
        SetToolMode(PlotToolMode.Pointer);

    private async Task CreateCircleByCenterRadiusAsync()
    {
        using var operation = new ActiveDocumentOperation(this);
        if (_engine.Hello is null)
            return;
        if (_pendingCircleRadiusCenterId is not { } centerId)
        {
            StatusText.Text = L("SelectCenterFirst");
            return;
        }
        var radius = NewCircleRadiusBox.Text.Trim();
        if (radius.Length == 0)
        {
            StatusText.Text = L("RadiusRequired");
            return;
        }

        var historyBefore = CaptureHistorySnapshot();
        try
        {
            var objectId = _document.AllocateObjectId();
            var result = await _engine.AddCircleByCenterRadiusAsync(objectId, centerId, radius);
            ApplyGeometryMutation(result);
            RefreshViewport();
            NewCircleRadiusBox.Clear();
            SetToolMode(PlotToolMode.Pointer);
            ClearObjectSelection();
            RecordHistoryChange(historyBefore);
            StatusText.Text = L("CircleCreated");
        }
        catch (McepException exception)
        {
            StatusText.Text = $"{exception.Error.Category}/{exception.Error.Code}: {exception.Error.Message}";
        }
        catch (Exception exception)
        {
            StatusText.Text = exception.Message;
        }
    }

    private async Task HandleBinaryConstructionClickAsync(PlotPoint point, PlotToolMode mode)
    {
        var pointId = await FindOrCreatePointAsync(point);
        if (_pendingConstructionPointId is null)
        {
            _pendingConstructionPointId = pointId;
            StatusText.Text = mode switch
            {
                PlotToolMode.Circle => L("SelectCircumferencePoint"),
                PlotToolMode.Line => L("SelectSecondLinePoint"),
                _ => L("SelectSecondSegmentPoint")
            };
            return;
        }

        var first = _pendingConstructionPointId.Value;
        _pendingConstructionPointId = null;
        var objectId = _document.AllocateObjectId();
        var result = mode switch
        {
            PlotToolMode.Circle => await _engine.AddCircleByCenterPointAsync(objectId, first, pointId),
            PlotToolMode.Line => await _engine.AddLineAsync(objectId, first, pointId),
            _ => await _engine.AddSegmentAsync(objectId, first, pointId)
        };
        ApplyGeometryMutation(result);
        RefreshViewport();
        ClearObjectSelection();

        StatusText.Text = mode switch
        {
            PlotToolMode.Circle => L("CircleCreated"),
            PlotToolMode.Line => L("LineCreatedGeometry"),
            _ => L("SegmentCreated")
        };
    }

    private async Task<ulong> FindOrCreatePointAsync(PlotPoint point)
    {
        var existing = FindPointNear(point, 8.0);
        return existing?.Id ?? await CreateFreePointAsync(point);
    }

    private GeometryDocumentItem? FindPointNear(PlotPoint point, double toleranceDip)
    {
        var unitsPerDip = PlotView.WorldUnitsPerDip;
        if (!(unitsPerDip > 0.0) || !double.IsFinite(unitsPerDip))
            return null;
        var tolerance = toleranceDip * unitsPerDip;
        var tolerance2 = tolerance * tolerance;

        foreach (var item in _document.Items.OfType<GeometryDocumentItem>())
        {
            if (!item.IsVisible || item.Snapshot.Status != GeometryEvaluationStatus.Defined
                || item.Snapshot.Value is not GeometryPointGeometry geometry
                || geometry.Point.X.Approximation is not { } x
                || geometry.Point.Y.Approximation is not { } y)
                continue;
            var dx = x - point.X;
            var dy = y - point.Y;
            if (dx * dx + dy * dy <= tolerance2)
                return item;
        }
        return null;
    }

    private Task<ulong> CreateFreePointAsync(PlotPoint point) =>
        CreateFreePointAsync(QuantizeCoordinate(point.X), QuantizeCoordinate(point.Y));

    // Pointを要求する各constructionから再利用するexact座標入力経路。
    // 画面座標由来の量子化とユーザー入力Exprをここより上で分け，Coreには常にsourceをそのまま渡す。
    private async Task<ulong> CreateFreePointAsync(string xSource, string ySource)
    {
        var id = _document.AllocateObjectId();
        var result = await _engine.AddFreePointAsync(id, xSource, ySource);
        ApplyGeometryMutation(result);
        RefreshViewport();
        return id;
    }

    private string QuantizeCoordinate(double value)
    {
        var resolution = PlotView.WorldUnitsPerDip * 0.25;
        var digits = resolution > 0.0 && double.IsFinite(resolution)
            ? Math.Clamp((int)Math.Ceiling(-Math.Log10(resolution)), 0, 12)
            : 8;
        var rounded = Math.Round(value, digits, MidpointRounding.ToEven);
        if (rounded == 0.0)
            rounded = 0.0;
        var text = rounded.ToString($"F{digits}", CultureInfo.InvariantCulture);
        if (digits != 0)
            text = text.TrimEnd('0').TrimEnd('.');
        return text.Length == 0 || text == "-0" ? "0" : text;
    }

    private void ApplyGeometryMutation(GeometryMutationResult result)
    {
        if (result.RemovedObjectIds.Count != 0)
        {
            var removed = result.RemovedObjectIds.ToHashSet();
            foreach (var item in _document.Items.Where(entry => removed.Contains(entry.Id)).ToArray())
                _document.Remove(item);
        }

        foreach (var snapshot in result.ChangedObjects)
        {
            if (FindGeometryItem(snapshot.Id) is { } existing)
                existing.Snapshot = snapshot;
            else
                _document.AddGeometry(snapshot);
        }
    }

    private GeometryDocumentItem? FindGeometryItem(ulong id) =>
        _document.Items.OfType<GeometryDocumentItem>().FirstOrDefault(item => item.Id == id);

    private void InvalidateViewCandidates()
    {
        if (_constructionCommand is ConstructionCommandKind.Intersection
            or ConstructionCommandKind.FeaturePoints or ConstructionCommandKind.CurvePoint)
        {
            ++_commandQueryGeneration;
            _commandQueryCancellation?.Cancel();
            SetCommandCandidates(
                Array.Empty<GeometryValue>(),
                AutoReplotEnabled
                    ? L("UpdatingIntersections")
                    : L("UpdateIntersectionsPaused"));
        }
    }

    private void PlotView_UserRangeChanged(object? sender, PlotViewRangeChangedEventArgs e)
    {
        _activeSession.ViewRange = e.Range;
        if (!_suppressDirtyTracking)
            MarkDocumentDirty();
        CancelPlot();
        UpdateRangeBoxes(e.Range);
        InvalidateViewCandidates();

        // navigation中は既存のworld geometryを即時再利用する。ホイールやdrag入力が
        // 続いている最中に再samplingすると操作感が悪化するだけなので，
        // 500 ms無入力になってからEngineへ新しいgeometryを要求する。
        _viewReplotTimer.Stop();
        StatusText.Text = e.InteractionKind switch
        {
            PlotViewInteractionKind.Zoom => L("Zooming"),
            PlotViewInteractionKind.Resize => L("Resizing"),
            _ => L("Panning")
        };

        if (!e.InteractionCompleted)
            return;

        // navigation eventそのものは大量に発生するため記録しない。最後の操作だけ保持し，
        // debounce後に実際の再評価を開始する時点でSystem Logへ1件だけ出す。
        _pendingViewportReplotInteraction = e.InteractionKind;
        _pendingViewportReplotRange = e.Range;
        if (AutoReplotEnabled)
            _viewReplotTimer.Start();
        else
            StatusText.Text = L("AutoReplotPaused");
    }

    private async void ViewReplotTimer_Tick(object? sender, EventArgs e)
    {
        _viewReplotTimer.Stop();
        if (_engine.Hello is null || !AutoReplotEnabled)
            return;

        if (_plotBusy)
        {
            _viewReplotTimer.Start();
            return;
        }

        LogPendingViewportReplot();
        await PlotAllAsync();
    }

    private void LogPendingViewportReplot()
    {
        if (_pendingViewportReplotInteraction is not { } interaction)
            return;
        var range = _pendingViewportReplotRange;
        _eventLog.Write(
            "UI",
            $"Viewport {interaction}: X=[{range.XMinimum:G10},{range.XMaximum:G10}] Y=[{range.YMinimum:G10},{range.YMaximum:G10}]");
        _pendingViewportReplotInteraction = null;
    }

    private async void RangeBox_KeyDown(object sender, KeyEventArgs e)
    {
        if (e.Key != Key.Enter)
            return;
        e.Handled = true;
        _eventLog.Write("UI", $"Range apply: X=[{XMinBox.Text},{XMaxBox.Text}] Y=[{YMinBox.Text},{YMaxBox.Text}]");
        await PlotAllAsync(readRangeBoxes: true);
    }

    private void UpdateRangeBoxes(PlotViewRange range)
    {
        XMinBox.Text = FormatRangeValue(range.XMinimum);
        XMaxBox.Text = FormatRangeValue(range.XMaximum);
        YMinBox.Text = FormatRangeValue(range.YMinimum);
        YMaxBox.Text = FormatRangeValue(range.YMaximum);
    }

    private static string FormatRangeValue(double value) =>
        value.ToString("G5", CultureInfo.InvariantCulture);

    private void RefreshViewport()
    {
        PlotView.PlotItems = _document.VisiblePlotItems()
            .Where(item => GetPlotScene(item) is not null)
            .ToArray();
        PlotView.GeometryItems = _document.Items
            .OfType<GeometryDocumentItem>()
            .ToArray();
        PlotView.DisplayItems = _document.Items
            .Where(item => item.IsVisible
                && (item is GeometryDocumentItem || GetPlotScene(item) is not null))
            .ToArray();
    }

    private DocumentItem[] SelectedItems() =>
        ObjectList.SelectedItems.Cast<DocumentItem>().ToArray();

    private void ClearObjectSelection()
    {
        _unselectedEditingItem = null;
        _suppressSelectionChanged = true;
        try
        {
            ObjectList.UnselectAll();
        }
        finally
        {
            _suppressSelectionChanged = false;
        }
        _editingItem = null;
        UpdateSelectionState();
    }

    private void BeginUnselectedItemEditor(DocumentItem item)
    {
        // 新規Function/Parametricは入力欄を開く必要があるが，作成したobject自体は
        // selectionには入れない。selectionとeditor focusを分離して，作成直後の
        // Viewport/Object listをneutralな状態に保つ。
        _suppressSelectionChanged = true;
        try
        {
            ObjectList.UnselectAll();
        }
        finally
        {
            _suppressSelectionChanged = false;
        }

        _unselectedEditingItem = item;
        _editingItem = item;
        SyncViewportInteractionState();
        LoadEditor(item, 1);
        DeleteItemButton.IsEnabled = false;
        MoveObjectUpButton.IsEnabled = false;
        MoveObjectDownButton.IsEnabled = false;
    }


    private bool TryReadRange(out PlotViewRange range)
    {
        var xMinOk = TryReadDouble(XMinBox.Text, out var xMin);
        var xMaxOk = TryReadDouble(XMaxBox.Text, out var xMax);
        var yMinOk = TryReadDouble(YMinBox.Text, out var yMin);
        var yMaxOk = TryReadDouble(YMaxBox.Text, out var yMax);

        range = new PlotViewRange(xMin, xMax, yMin, yMax);
        return xMinOk && xMaxOk && yMinOk && yMaxOk && range.IsValid;
    }

    private static bool TryReadDouble(string text, out double value) =>
        double.TryParse(text, NumberStyles.Float, CultureInfo.CurrentCulture, out value)
        || double.TryParse(text, NumberStyles.Float, CultureInfo.InvariantCulture, out value);

    private async void PlotPointsSlider_ValueChanged(object sender, RoutedPropertyChangedEventArgs<double> e)
    {
        if (PlotPointsValueText is null)
            return;

        var value = CurrentPlotPoints;
        PlotPointsValueText.Text = $"{value}%";
        if (!IsLoaded)
            return;

        // PlotPointsはsampling密度そのものなので，全plot cacheを無効化する。
        foreach (var item in _document.Items)
        {
            if (item is FormulaDocumentItem formula)
                formula.InvalidatePlotCache();
            else if (item is ParametricDocumentItem parametric)
                parametric.InvalidatePlotCache();
        }
        _eventLog.Write("UI", $"PlotPoints: {value}%");

        if (_engine.Hello is null)
            return;
        if (!AutoReplotEnabled)
        {
            StatusText.Text = LF("PlotPointsReplot", value);
            return;
        }
        if (_plotBusy)
        {
            _viewReplotTimer.Stop();
            _viewReplotTimer.Start();
            StatusText.Text = LF("PlotPointsWaiting", value);
            return;
        }
        await PlotAllAsync();
    }

    private void SamplePointToggle_Click(object sender, RoutedEventArgs e)
    {
        PlotView.ShowSamplePoints = SamplePointToggle.IsChecked == true;
        _eventLog.Write("UI", $"SamplePoint: {(PlotView.ShowSamplePoints ? "ON" : "OFF")}");
    }

    private async void AutoReplotToggle_Click(object sender, RoutedEventArgs e)
    {
        _eventLog.Write("UI", $"Auto Replot: {(AutoReplotEnabled ? "ON" : "OFF")}");
        _viewReplotTimer.Stop();
        if (!AutoReplotEnabled)
        {
            CancelPlot();
            StatusText.Text = L("AutoReplotPaused");
            return;
        }

        if (_engine.Hello is null)
        {
            StatusText.Text = L("AutoReplotEnabled");
            return;
        }

        // Pause中に式やviewportが変わっている可能性があるため，再開時に一度だけ
        // 現在状態へ同期する。実行中requestの終了待ちは既存debounce timerへ任せる。
        if (_plotBusy)
        {
            _viewReplotTimer.Start();
            StatusText.Text = L("AutoReplotWaiting");
            return;
        }

        LogPendingViewportReplot();
        await PlotAllAsync();
    }

    private async void ReplotAllMenuItem_Click(object sender, RoutedEventArgs e)
    {
        _eventLog.Write("UI", "Replot all: View > Replot");
        await ForceReplotAllAsync();
    }

    private async void ShowAllMenuItem_Click(object sender, RoutedEventArgs e) =>
        await SetAllItemsVisibilityAsync(true);

    private async void HideAllMenuItem_Click(object sender, RoutedEventArgs e) =>
        await SetAllItemsVisibilityAsync(false);

    private async void ResetViewMenuItem_Click(object sender, RoutedEventArgs e)
    {
        CommitEditor();
        var initial = PlotView.FitRangeToViewport(InitialViewRange);
        var changed = PlotView.Range != initial;
        _viewReplotTimer.Stop();
        _pendingViewportReplotInteraction = null;
        if (changed)
        {
            CancelPlot();
            PlotView.Range = initial;
            _activeSession.ViewRange = PlotView.Range;
            InvalidateViewCandidates();
            MarkDocumentDirty();
        }
        UpdateRangeBoxes(PlotView.Range);
        StatusText.Text = L("ResetViewStatus");
        _eventLog.Write("UI", $"Reset view: changed={changed}");
        if (!changed || !AutoReplotEnabled || _engine.Hello is null)
            return;
        if (_plotBusy)
            _viewReplotTimer.Start();
        else
            await PlotAllAsync();
    }

    private void ShowAxesMenuItem_Click(object sender, RoutedEventArgs e)
    {
        _activeSession.ShowAxes = ShowAxesMenuItem.IsChecked;
        PlotView.ShowAxes = _activeSession.ShowAxes;
        MarkDocumentDirty();
        _eventLog.Write("UI", $"Axes: {(_activeSession.ShowAxes ? "ON" : "OFF")}");
    }

    private void ShowGridMenuItem_Click(object sender, RoutedEventArgs e)
    {
        _activeSession.ShowGrid = ShowGridMenuItem.IsChecked;
        PlotView.ShowGrid = _activeSession.ShowGrid;
        MarkDocumentDirty();
        _eventLog.Write("UI", $"Grid: {(_activeSession.ShowGrid ? "ON" : "OFF")}");
    }

    private async Task SetAllItemsVisibilityAsync(bool visible)
    {
        CommitEditor();
        var changed = _document.Items.Where(item => item.IsVisible != visible).ToArray();
        if (changed.Length == 0)
            return;

        var historyBefore = CaptureHistorySnapshot();
        foreach (var item in changed)
            item.IsVisible = visible;
        RecordHistoryChange(historyBefore);
        _eventLog.Write("UI", $"{(visible ? "Show" : "Hide")} all: changed={changed.Length}");

        if (!visible)
        {
            _viewReplotTimer.Stop();
            CancelPlot();
            RefreshViewport();
            StatusText.Text = L("HideAllStatus");
            return;
        }

        RefreshViewport();
        StatusText.Text = L("ShowAllStatus");
        if (!AutoReplotEnabled || _engine.Hello is null
            || !changed.Any(IsPlotExpressionItem))
            return;

        // 再表示でFunctionの組合せが変わった場合も，既存のPlot cache判定を通す。
        if (_plotBusy)
            _viewReplotTimer.Start();
        else
            await PlotAllAsync();
    }

    private static bool IsTextEditingFocus(IInputElement? focused)
    {
        // 文字編集中は Delete と Undo/Redo を入力欄に委ねる。
        if (focused is TextBox)
            return true;
        if (focused is ComboBox comboBox && comboBox.IsEditable)
            return true;
        return focused is PasswordBox;
    }

    private async void Window_PreviewKeyDown(object sender, KeyEventArgs e)
    {
        if (e.Key == Key.Escape)
        {
            e.Handled = true;
            if (PlotView.ExportRangeSelectionActive)
            {
                PlotView.CancelExportRangeSelection();
                return;
            }
            _viewReplotTimer.Stop();
            CancelPlot();
            PlotView.CancelInteraction();
            SetToolMode(PlotToolMode.Pointer);
            ClearObjectSelection();
            _eventLog.Write("UI", "Escape: current operation cancelled; selection cleared");
            StatusText.Text = L("Cancelled");
            return;
        }
        if ((Keyboard.Modifiers & ModifierKeys.Control) != 0)
        {
            if ((e.Key is Key.Z or Key.Y) && IsTextEditingFocus(Keyboard.FocusedElement))
                return;
            if (e.Key == Key.Z)
            {
                e.Handled = true;
                if ((Keyboard.Modifiers & ModifierKeys.Shift) != 0)
                    await RedoAsync();
                else
                    await UndoAsync();
                return;
            }
            if (e.Key == Key.Y)
            {
                e.Handled = true;
                await RedoAsync();
                return;
            }
            if (e.Key == Key.N)
            {
                e.Handled = true;
                NewDocumentMenuItem_Click(this, new RoutedEventArgs());
                return;
            }
            if (e.Key == Key.O)
            {
                e.Handled = true;
                OpenDocumentMenuItem_Click(this, new RoutedEventArgs());
                return;
            }
            if (e.Key == Key.E)
            {
                e.Handled = true;
                ExportDocumentMenuItem_Click(this, new RoutedEventArgs());
                return;
            }
            if (e.Key == Key.S)
            {
                e.Handled = true;
                CommitEditor();
                SaveDocument((Keyboard.Modifiers & ModifierKeys.Shift) != 0);
                return;
            }
        }

        if (e.Key == Key.Delete && Keyboard.Modifiers == ModifierKeys.None
            && _constructionCommand == ConstructionCommandKind.None
            && SelectedItems().Length != 0
            && !IsTextEditingFocus(Keyboard.FocusedElement))
        {
            e.Handled = true;
            await DeleteSelectedItemsAsync();
            return;
        }

        // F10は環境によってKey.Systemとして届く（メニューバーの既定キー）。
        var shortcutKey = e.Key == Key.System ? e.SystemKey : e.Key;
        if (shortcutKey == Key.F9 && Keyboard.Modifiers == ModifierKeys.None)
        {
            e.Handled = true;
            await SetAllItemsVisibilityAsync(true);
            return;
        }

        if (shortcutKey == Key.F10 && Keyboard.Modifiers == ModifierKeys.None)
        {
            e.Handled = true;
            await SetAllItemsVisibilityAsync(false);
            return;
        }

        if (shortcutKey == Key.F4 && Keyboard.Modifiers == ModifierKeys.None)
        {
            e.Handled = true;
            RepeatLastCommand();
            return;
        }

        if (shortcutKey != Key.F5)
            return;

        e.Handled = true;
        _eventLog.Write("UI", "Replot all: F5");
        await ForceReplotAllAsync();
    }

    private void CancelPlot()
    {
        _forceReplotPending = false;
        _plotCancellation?.Cancel();
    }

    private Task ForceReplotAllAsync()
    {
        if (_plotBusy)
        {
            _forceReplotPending = true;
            return Task.CompletedTask;
        }
        _viewReplotTimer.Stop();
        LogPendingViewportReplot();
        return PlotItemsAsync(_document.VisiblePlotItems().ToArray(), selectedOnly: false, force: true);
    }

    private async void ForceEngineRestartMenuItem_Click(object sender, RoutedEventArgs e)
    {
        if (_engineRestarting || _historyRestoring)
            return;

        CommitEditor();
        _engineRestarting = true;
        UpdateUndoRedoState();
        _eventLog.Write(
            "UI",
            $"Force Engine Restart requested; doc={_activeSession.Id}; engine={_engine.ProcessId?.ToString() ?? "-"}");
        ForceEngineRestartMenuItem.IsEnabled = false;
        _viewReplotTimer.Stop();
        CancelPlot();
        PlotView.CancelInteraction();
        SetToolMode(PlotToolMode.Pointer);
        StatusText.Text = L("ForceRestarting");

        try
        {
            await _engine.ForceRestartAsync();
            // 文書上の図形は評価済み。再送結果で同じSnapshotを設定すると未編集でもdirtyになる。
            var restored = await RestoreGeometryDefinitionsAsync(_document, updateSnapshots: false);
            var hello = _engine.Hello!;
            _engineInfoText = $"mmCal {hello.EngineVersion} / MCEP {hello.ProtocolMajor}.{hello.ProtocolMinor}";
            _eventLog.Write(
                "ENGINE",
                $"Engine restart complete; doc={_activeSession.Id}; engine={_engine.ProcessId?.ToString() ?? "-"}; " +
                $"mmCal {hello.EngineVersion}; MCEP {hello.ProtocolMajor}.{hello.ProtocolMinor}; restored={restored}");
            AddObjectButton.IsEnabled = true;
            AddFunctionButton.IsEnabled = true;
            UpdateUndoRedoState();
            RefreshViewport();
            StatusText.Text = restored == 0
                ? L("EngineRestarted")
                : LF("EngineRestartedRestored", restored);
        }
        catch (Exception exception)
        {
            _engineInfoText = L("EngineUnavailable");
            StatusText.Text = LF("EngineRestartFailed", exception.Message);
        }
        finally
        {
            _engineRestarting = false;
            ForceEngineRestartMenuItem.IsEnabled = true;
            UpdateUndoRedoState();
        }
    }

    private Task<int> RestoreGeometryToEngineAsync() =>
        RestoreGeometryDefinitionsAsync(_document, updateSnapshots: true);

    private async Task<int> RestoreGeometryDefinitionsAsync(PlotDocument source, bool updateSnapshots)
    {
        using var operation = new ActiveDocumentOperation(this);
        var items = source.Items.OfType<GeometryDocumentItem>().ToDictionary(item => item.Id);
        var pending = items.Values.Select(item => item.Snapshot).ToList();
        if (pending.Count == 0)
            return 0;

        // C# Documentがsource of truthである。Engine強制終了後はdependencyが満たされた
        // objectから順にdefinitionを再送し，GeometrySessionだけを再構築する。
        // ID順に決め打ちしないのは，既存objectを後から新しいPointへ付け替えられるためである。
        var restoredIds = new HashSet<ulong>();
        var restoredCount = 0;
        while (pending.Count != 0)
        {
            var progress = false;
            for (var index = pending.Count - 1; index >= 0; --index)
            {
                var snapshot = pending[index];
                if (snapshot.Dependencies.Any(dependency => !restoredIds.Contains(dependency)))
                    continue;

                var result = await RestoreGeometryObjectAsync(snapshot);
                if (updateSnapshots)
                {
                    foreach (var changed in result.ChangedObjects)
                        items[changed.Id].Snapshot = changed;
                }
                restoredIds.Add(snapshot.Id);
                pending.RemoveAt(index);
                ++restoredCount;
                progress = true;
            }

            if (!progress)
            {
                var ids = string.Join(", ", pending.Select(snapshot => snapshot.Id));
                throw new InvalidOperationException(
                    $"Cannot restore geometry dependency graph after Engine restart: {ids}");
            }
        }

        return restoredCount;
    }

    private Task<GeometryMutationResult> RestoreGeometryObjectAsync(GeometryObjectSnapshot snapshot)
    {
        static GeometryPointGeometry RequirePoint(GeometryObjectSnapshot value) =>
            value.Value as GeometryPointGeometry
            ?? throw new InvalidOperationException($"P{value.Id} has no exact point value to restore.");

        static GeometryLineGeometry RequireLine(GeometryObjectSnapshot value) =>
            value.Value as GeometryLineGeometry
            ?? throw new InvalidOperationException($"L{value.Id} has no exact line value to restore.");

        static ulong Dependency(GeometryObjectSnapshot value, int index) =>
            value.Dependencies.Count > index
                ? value.Dependencies[index]
                : throw new InvalidOperationException(
                    $"Geometry object {value.Id} is missing dependency {index + 1}.");

        return snapshot.DefinitionKind switch
        {
            GeometryDefinitionKind.FreePoint => RestoreFreePoint(snapshot, RequirePoint(snapshot)),
            GeometryDefinitionKind.Midpoint => _engine.AddMidpointAsync(
                snapshot.Id, Dependency(snapshot, 0), Dependency(snapshot, 1)),
            GeometryDefinitionKind.SegmentByPoints => _engine.AddSegmentAsync(
                snapshot.Id, Dependency(snapshot, 0), Dependency(snapshot, 1)),
            GeometryDefinitionKind.LineByPoints => _engine.AddLineAsync(
                snapshot.Id, Dependency(snapshot, 0), Dependency(snapshot, 1)),
            GeometryDefinitionKind.ExplicitLine => RestoreExplicitLine(snapshot, RequireLine(snapshot)),
            GeometryDefinitionKind.CircleCenterRadius => _engine.AddCircleByCenterRadiusAsync(
                snapshot.Id,
                Dependency(snapshot, 0),
                RestoreRadiusSource(snapshot)),
            GeometryDefinitionKind.CircleCenterPoint => _engine.AddCircleByCenterPointAsync(
                snapshot.Id, Dependency(snapshot, 0), Dependency(snapshot, 1)),
            _ => throw new InvalidOperationException(
                $"Geometry definition {snapshot.DefinitionKind} cannot be restored yet.")
        };
    }

    private Task<GeometryMutationResult> RestoreFreePoint(
        GeometryObjectSnapshot snapshot,
        GeometryPointGeometry point) =>
        _engine.AddFreePointAsync(
            snapshot.Id, point.Point.X.ExactSource, point.Point.Y.ExactSource);

    private Task<GeometryMutationResult> RestoreExplicitLine(
        GeometryObjectSnapshot snapshot,
        GeometryLineGeometry line) =>
        _engine.AddExplicitLineAsync(snapshot.Id, line.First, line.Second);

    private static string RestoreRadiusSource(GeometryObjectSnapshot snapshot)
    {
        if (!string.IsNullOrWhiteSpace(snapshot.DefinitionSourceExpression))
            return snapshot.DefinitionSourceExpression;
        if (snapshot.Value is GeometryCircleGeometry circle)
            return GeometryDocumentItem.FormatRadiusSource(circle.RadiusSquared);
        throw new InvalidOperationException($"C{snapshot.Id} has no exact radius source to restore.");
    }

    private void SystemLogMenuItem_Click(object sender, RoutedEventArgs e)
    {
        _eventLog.Write("UI", "Help > System Log opened");
        if (_systemLogWindow is { IsLoaded: true })
        {
            _systemLogWindow.Activate();
            return;
        }

        _systemLogWindow = new SystemLogWindow(_eventLog)
        {
            Owner = this
        };
        _systemLogWindow.Closed += (_, _) => _systemLogWindow = null;
        _systemLogWindow.Show();
    }

    private static string DescribeDocumentItem(DocumentItem item) => item switch
    {
        FormulaDocumentItem formula => $"{formula.FunctionName}({formula.Variable})",
        ParametricDocumentItem parametric => $"{parametric.CurveName}({parametric.Parameter})",
        GeometryDocumentItem geometry => geometry.KindLabel,
        _ => $"object#{item.Id}"
    };

    private void VersionMenuItem_Click(object sender, RoutedEventArgs e)
    {
        var appVersion = Assembly.GetExecutingAssembly().GetName().Version?.ToString(3) ?? "development";
        var runtime = Environment.Version;
        MessageBox.Show(
            this,
            $"mmPlot {appVersion}\n.NET {runtime}\nmmKreutzef(Daiki NIIMI)\n\n{_engineInfoText}",
            L("AboutTitle"),
            MessageBoxButton.OK,
            MessageBoxImage.Information);
    }

    private static T? FindAncestor<T>(DependencyObject? current) where T : DependencyObject
    {
        while (current is not null)
        {
            if (current is T match)
                return match;
            current = VisualTreeHelper.GetParent(current);
        }
        return null;
    }

    protected override void OnClosed(EventArgs e)
    {
        _viewReplotTimer.Stop();
        CancelPlot();
        _plotCancellation?.Dispose();
        _eventLog.Write("APP", "Main window closing");
        _engine.DisposeAsync().AsTask().GetAwaiter().GetResult();
        _eventLog.Dispose();
        base.OnClosed(e);
    }
}
