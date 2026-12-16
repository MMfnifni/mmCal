using System.Globalization;
using System.Windows;
using System.Windows.Input;
using System.Windows.Media;
using System.Windows.Threading;
using mmPlot.Model;

namespace mmPlot.View;

public enum PlotViewInteractionKind
{
    Pan,
    Zoom,
    Resize
}

public enum PlotToolMode
{
    Pointer,
    Point,
    Segment,
    Line,
    Circle,
    CircleRadius
}

public sealed class PlotWorldClickEventArgs(PlotPoint point) : EventArgs
{
    public PlotPoint Point { get; } = point;
}

public sealed class PlotCandidateClickEventArgs(int candidateIndex) : EventArgs
{
    public int CandidateIndex { get; } = candidateIndex;
}

public sealed class PlotObjectClickEventArgs(ulong objectId) : EventArgs
{
    public ulong ObjectId { get; } = objectId;
}

public sealed class PlotSelectionRequestEventArgs(ulong? objectId, bool toggleSelection) : EventArgs
{
    public ulong? ObjectId { get; } = objectId;
    public bool ToggleSelection { get; } = toggleSelection;
}

public sealed class PlotPointDragCompletedEventArgs(ulong pointObjectId, PlotPoint point) : EventArgs
{
    public ulong PointObjectId { get; } = pointObjectId;
    public PlotPoint Point { get; } = point;
}

public sealed class PlotSegmentDragCompletedEventArgs(
    ulong segmentObjectId,
    ulong firstPointObjectId,
    PlotPoint firstPoint,
    ulong secondPointObjectId,
    PlotPoint secondPoint) : EventArgs
{
    public ulong SegmentObjectId { get; } = segmentObjectId;
    public ulong FirstPointObjectId { get; } = firstPointObjectId;
    public PlotPoint FirstPoint { get; } = firstPoint;
    public ulong SecondPointObjectId { get; } = secondPointObjectId;
    public PlotPoint SecondPoint { get; } = secondPoint;
}

public sealed class PlotViewRangeChangedEventArgs(
    PlotViewRange range,
    PlotViewInteractionKind interactionKind,
    bool interactionCompleted) : EventArgs
{
    public PlotViewRange Range { get; } = range;
    public PlotViewInteractionKind InteractionKind { get; } = interactionKind;
    public bool InteractionCompleted { get; } = interactionCompleted;
}

public sealed class PlotViewport : FrameworkElement
{
    private enum HitCandidateKind : byte
    {
        Point,
        Segment,
        Line,
        Circle,
        Function,
        Parametric,
        Axis
    }

    private sealed record HitCandidate(
        ulong ObjectId,
        HitCandidateKind Kind,
        double Distance,
        double Score,
        int ZOrder,
        string Label);

    private static readonly Pen GridPen = FrozenPen(Brushes.Gainsboro, 1.0);
    private static readonly Pen AxisPen = FrozenPen(Brushes.Gray, 1.25);
    private static readonly Brush BackgroundBrush = Brushes.White;
    private static readonly Brush SelectionBrush = FrozenBrush(Color.FromArgb(105, 30, 136, 229));
    private static readonly Brush HoverBrush = FrozenBrush(Color.FromArgb(150, 30, 136, 229));
    private static readonly Brush DependencyBrush = FrozenBrush(Color.FromArgb(135, 96, 96, 96));
    private static readonly Brush ConstructionOperandBrush = FrozenBrush(Color.FromArgb(135, 123, 31, 162));
    private static readonly Brush ExportRangeBrush = FrozenBrush(Color.FromArgb(45, 30, 136, 229));
    private static readonly Pen ExportRangePen = new(Brushes.DodgerBlue, 1.5)
    {
        DashStyle = DashStyles.Dash
    };

    private IReadOnlyList<DocumentItem> _plotItems = Array.Empty<DocumentItem>();
    private IReadOnlyList<GeometryDocumentItem> _geometryItems = Array.Empty<GeometryDocumentItem>();
    private IReadOnlyList<DocumentItem> _displayItems = Array.Empty<DocumentItem>();
    private PlotViewRange _range = new(-10.0, 10.0, -5.0, 5.0);
    private bool _isPanning;
    private TaskCompletionSource<PlotViewRange?>? _exportRangeSelection;
    private bool _exportRangeDragActive;
    private Point _exportRangeStart;
    private Point _exportRangeEnd;
    private bool _middlePressPending;
    private MouseButton _panButton;
    private Point _panStartPoint;
    private PlotViewRange _panStartRange;
    private IReadOnlyList<GeometryValue> _previewCandidates = Array.Empty<GeometryValue>();
    private IReadOnlyList<ConstructionAxisReferenceItem> _constructionAxisReferences = Array.Empty<ConstructionAxisReferenceItem>();
    private int _selectedPreviewCandidateIndex = -1;
    private int _hoveredPreviewCandidateIndex = -1;
    private bool _showSamplePoints;
    private bool _showGrid = true;
    private bool _showAxes = true;
    private IReadOnlySet<ulong> _selectedObjectIds = new HashSet<ulong>();
    private IReadOnlySet<ulong> _constructionOperandIds = new HashSet<ulong>();
    private ulong? _hoveredObjectId;
    private long _lastHoverHitTestTick;
    private bool _pointerPressPending;
    private Point _pointerPressScreen;
    private ulong? _pointerDragPointId;
    private bool _isPointDragging;
    private bool _pointDragCommitPending;
    private ulong? _dragPreviewPointId;
    private PlotPoint _dragPreviewPoint;
    private ulong? _pointerDragSegmentId;
    private ulong? _pointerDragSegmentFirstPointId;
    private ulong? _pointerDragSegmentSecondPointId;
    private PlotPoint _pointerDragSegmentStartFirst;
    private PlotPoint _pointerDragSegmentStartSecond;
    private bool _isSegmentDragging;
    private bool _segmentDragCommitPending;
    private ulong? _dragPreviewSecondPointId;
    private PlotPoint _dragPreviewSecondPoint;
    private IReadOnlySet<ulong> _constructionPickableObjectIds = new HashSet<ulong>();
    private readonly DispatcherTimer _quickPickTimer;
    private IReadOnlyList<HitCandidate> _quickPickPendingCandidates = Array.Empty<HitCandidate>();
    private IReadOnlyList<HitCandidate> _quickPickCandidates = Array.Empty<HitCandidate>();
    private IReadOnlyList<HitCandidate> _lastHitCandidates = Array.Empty<HitCandidate>();
    private Point _quickPickAnchor;
    private Rect _quickPickBounds;
    private int _quickPickHoveredIndex = -1;
    private Point _quickPickLastPointer;
    private const double QuickPickDelaySeconds = 0.4;

    public event EventHandler<PlotViewRangeChangedEventArgs>? UserRangeChanged;
    public event EventHandler<PlotWorldClickEventArgs>? WorldClicked;
    public event EventHandler? MiddleClickConfirmed;
    public event EventHandler<PlotCandidateClickEventArgs>? CandidateClicked;
    public event EventHandler<PlotObjectClickEventArgs>? ObjectClicked;
    public event EventHandler<PlotSelectionRequestEventArgs>? SelectionRequested;
    public event EventHandler<PlotPointDragCompletedEventArgs>? PointDragCompleted;
    public event EventHandler<PlotSegmentDragCompletedEventArgs>? SegmentDragCompleted;

    public PlotToolMode ToolMode { get; set; } = PlotToolMode.Pointer;
    public bool CommandPreviewActive { get; set; }
    public bool AllowWorldClickDuringConstruction { get; set; }
    public bool AxisPickingEnabled { get; set; }
    public bool ShowGrid
    {
        get => _showGrid;
        set
        {
            if (_showGrid == value)
                return;
            _showGrid = value;
            InvalidateVisual();
        }
    }
    public bool ShowAxes
    {
        get => _showAxes;
        set
        {
            if (_showAxes == value)
                return;
            _showAxes = value;
            InvalidateVisual();
        }
    }
    public bool ExportRangeSelectionActive => _exportRangeSelection is not null;

    public Task<PlotViewRange?> SelectExportRangeAsync()
    {
        if (_exportRangeSelection is not null)
            throw new InvalidOperationException("An export range selection is already in progress.");
        CancelInteraction();
        _exportRangeSelection = new TaskCompletionSource<PlotViewRange?>(
            TaskCreationOptions.RunContinuationsAsynchronously);
        Focus();
        Cursor = Cursors.Cross;
        return _exportRangeSelection.Task;
    }

    public void CancelExportRangeSelection() => FinishExportRangeSelection(null);

    private void FinishExportRangeSelection(PlotViewRange? range)
    {
        var pending = _exportRangeSelection;
        if (pending is null)
            return;
        _exportRangeSelection = null;
        _exportRangeDragActive = false;
        if (IsMouseCaptured)
            ReleaseMouseCapture();
        Cursor = ToolMode == PlotToolMode.Pointer ? null : Cursors.Cross;
        InvalidateVisual();
        pending.TrySetResult(range);
    }

    public IReadOnlySet<ulong> SelectedObjectIds
    {
        get => _selectedObjectIds;
        set
        {
            _selectedObjectIds = value ?? new HashSet<ulong>();
            InvalidateVisual();
        }
    }

    public IReadOnlySet<ulong> ConstructionOperandIds
    {
        get => _constructionOperandIds;
        set
        {
            _constructionOperandIds = value ?? new HashSet<ulong>();
            InvalidateVisual();
        }
    }

    public IReadOnlySet<ulong> ConstructionPickableObjectIds
    {
        get => _constructionPickableObjectIds;
        set
        {
            _constructionPickableObjectIds = value ?? new HashSet<ulong>();
            ResetQuickPick();
        }
    }

    public bool ShowSamplePoints
    {
        get => _showSamplePoints;
        set
        {
            if (_showSamplePoints == value)
                return;
            _showSamplePoints = value;
            InvalidateVisual();
        }
    }

    public IReadOnlyList<ConstructionAxisReferenceItem> ConstructionAxisReferences
    {
        get => _constructionAxisReferences;
        set => _constructionAxisReferences = value ?? Array.Empty<ConstructionAxisReferenceItem>();
    }

    public IReadOnlyList<GeometryValue> PreviewCandidates
    {
        get => _previewCandidates;
        set
        {
            _previewCandidates = value ?? Array.Empty<GeometryValue>();
            InvalidateVisual();
        }
    }

    public int SelectedPreviewCandidateIndex
    {
        get => _selectedPreviewCandidateIndex;
        set
        {
            _selectedPreviewCandidateIndex = value;
            InvalidateVisual();
        }
    }

    public IReadOnlyList<DocumentItem> PlotItems
    {
        get => _plotItems;
        set
        {
            _plotItems = value ?? Array.Empty<DocumentItem>();
            InvalidateVisual();
        }
    }


    public IReadOnlyList<GeometryDocumentItem> GeometryItems
    {
        get => _geometryItems;
        set
        {
            _geometryItems = value ?? Array.Empty<GeometryDocumentItem>();
            InvalidateVisual();
        }
    }

    // Objects listの順序をそのままz-orderとして使う。Plot/Geometryを別々に描画すると
    // 一覧を並べ替えても種類ごとの固定前後関係が残るため，描画だけは統合順序で行う。
    public IReadOnlyList<DocumentItem> DisplayItems
    {
        get => _displayItems;
        set
        {
            _displayItems = value ?? Array.Empty<DocumentItem>();
            InvalidateVisual();
        }
    }

    public double WorldUnitsPerDip => ActualWidth > 0.0 && _range.IsValid
        ? _range.XSpan / ActualWidth
        : double.NaN;

    public PlotViewRange Range
    {
        get => _range;
        set
        {
            if (!value.IsValid)
                return;
            _range = FitRangeToViewport(value);
            InvalidateVisual();
        }
    }

    public PlotViewport()
    {
        Focusable = true;
        ClipToBounds = true;
        _quickPickTimer = new DispatcherTimer(DispatcherPriority.Input)
        {
            Interval = TimeSpan.FromSeconds(QuickPickDelaySeconds)
        };
        _quickPickTimer.Tick += (_, _) => ShowPendingQuickPick();
    }

    public void CancelInteraction()
    {
        CancelExportRangeSelection();
        _middlePressPending = false;
        _isPanning = false;
        _pointerPressPending = false;
        _isPointDragging = false;
        _isSegmentDragging = false;
        _pointDragCommitPending = false;
        _segmentDragCommitPending = false;
        _pointerDragPointId = null;
        _pointerDragSegmentId = null;
        _pointerDragSegmentFirstPointId = null;
        _pointerDragSegmentSecondPointId = null;
        _dragPreviewPointId = null;
        _dragPreviewSecondPointId = null;
        ResetQuickPick();
        if (IsMouseCaptured)
            ReleaseMouseCapture();
        Cursor = ToolMode == PlotToolMode.Pointer ? null : Cursors.Cross;
        InvalidateVisual();
    }

    public void CompletePointDragPreview()
    {
        _pointDragCommitPending = false;
        _dragPreviewPointId = null;
        InvalidateVisual();
    }

    public void CompleteSegmentDragPreview()
    {
        _segmentDragCommitPending = false;
        _dragPreviewPointId = null;
        _dragPreviewSecondPointId = null;
        InvalidateVisual();
    }

    protected override void OnMouseDown(MouseButtonEventArgs e)
    {
        base.OnMouseDown(e);

        if (_exportRangeSelection is not null)
        {
            if (e.ChangedButton == MouseButton.Right)
                CancelExportRangeSelection();
            else if (e.ChangedButton == MouseButton.Left)
            {
                Focus();
                _exportRangeStart = ClampToPlot(e.GetPosition(this));
                _exportRangeEnd = _exportRangeStart;
                _exportRangeDragActive = true;
                CaptureMouse();
                InvalidateVisual();
            }
            e.Handled = true;
            return;
        }

        if (e.ChangedButton == MouseButton.Left && TryHandleQuickPickClick(e.GetPosition(this)))
        {
            e.Handled = true;
            return;
        }

        var middlePan = e.ChangedButton == MouseButton.Middle;
        var shiftRightPan = e.ChangedButton == MouseButton.Right
            && (Keyboard.Modifiers & ModifierKeys.Shift) != 0;
        if (middlePan)
        {
            Focus();
            ResetQuickPick();
            _middlePressPending = true;
            _panButton = MouseButton.Middle;
            _panStartPoint = e.GetPosition(this);
            _panStartRange = _range;
            CaptureMouse();
            e.Handled = true;
            return;
        }

        if (!shiftRightPan)
        {
            if (e.ChangedButton == MouseButton.Left && CommandPreviewActive
                && !AllowWorldClickDuringConstruction
                && TryHitPreviewCandidate(e.GetPosition(this), out var candidateIndex))
            {
                ResetQuickPick();
                CandidateClicked?.Invoke(this, new PlotCandidateClickEventArgs(candidateIndex));
                e.Handled = true;
            }
            else if (e.ChangedButton == MouseButton.Left && CommandPreviewActive
                && CollectHitCandidates(
                    e.GetPosition(this),
                    includeParametric: false,
                    includeAxes: true,
                    constructionFilter: true).FirstOrDefault() is { } constructionCandidate)
            {
                ResetQuickPick();
                ObjectClicked?.Invoke(this, new PlotObjectClickEventArgs(constructionCandidate.ObjectId));
                e.Handled = true;
            }
            else if (e.ChangedButton == MouseButton.Left && CommandPreviewActive
                && AllowWorldClickDuringConstruction)
            {
                ResetQuickPick();
                var transform = CreateTransform(_range);
                if (transform.Scale > 0.0)
                {
                    var point = ClampToPlot(e.GetPosition(this));
                    WorldClicked?.Invoke(this, new PlotWorldClickEventArgs(ScreenToWorld(transform, point)));
                    e.Handled = true;
                }
            }
            else if (e.ChangedButton == MouseButton.Left && ToolMode == PlotToolMode.Pointer
                && !CommandPreviewActive)
            {
                if (_pointDragCommitPending || _segmentDragCommitPending)
                {
                    e.Handled = true;
                    return;
                }
                Focus();
                var screenPoint = e.GetPosition(this);
                var toggleSelection = (Keyboard.Modifiers & ModifierKeys.Shift) != 0;
                if (!toggleSelection
                    && TryHitDraggableFreePoint(screenPoint, null, out var selectedHandlePointId))
                {
                    _pointerPressPending = true;
                    _pointerPressScreen = screenPoint;
                    _pointerDragPointId = selectedHandlePointId;
                    ClearPendingSegmentDrag();
                    CaptureMouse();
                }
                else
                {
                    var candidates = CollectHitCandidates(
                        screenPoint,
                        includeParametric: true,
                        includeAxes: false,
                        constructionFilter: false);
                    if (candidates.FirstOrDefault() is { } hit)
                    {
                        SelectionRequested?.Invoke(
                            this,
                            new PlotSelectionRequestEventArgs(hit.ObjectId, toggleSelection));
                        if (!toggleSelection)
                        {
                            if (hit.Kind == HitCandidateKind.Point
                                && TryHitDraggableFreePoint(screenPoint, hit.ObjectId, out var pointId))
                            {
                                _pointerPressPending = true;
                                _pointerPressScreen = screenPoint;
                                _pointerDragPointId = pointId;
                                ClearPendingSegmentDrag();
                                CaptureMouse();
                            }
                            else if (hit.Kind == HitCandidateKind.Segment
                                && TryPrepareSegmentDrag(hit.ObjectId, screenPoint))
                            {
                                _pointerPressPending = true;
                                _pointerPressScreen = screenPoint;
                                _pointerDragPointId = null;
                                CaptureMouse();
                            }
                            else
                            {
                                _pointerDragPointId = null;
                                ClearPendingSegmentDrag();
                            }
                        }
                    }
                    else
                    {
                        _pointerDragPointId = null;
                        ClearPendingSegmentDrag();
                        if (!toggleSelection)
                            SelectionRequested?.Invoke(this, new PlotSelectionRequestEventArgs(null, false));
                    }
                }
                ResetQuickPick();
                e.Handled = true;
            }
            else if (e.ChangedButton == MouseButton.Left && ToolMode != PlotToolMode.Pointer)
            {
                ResetQuickPick();
                var transform = CreateTransform(_range);
                if (transform.Scale > 0.0)
                {
                    var point = e.GetPosition(this);
                    point.X = Math.Clamp(point.X, transform.PlotRect.Left, transform.PlotRect.Right);
                    point.Y = Math.Clamp(point.Y, transform.PlotRect.Top, transform.PlotRect.Bottom);
                    WorldClicked?.Invoke(this, new PlotWorldClickEventArgs(ScreenToWorld(transform, point)));
                    e.Handled = true;
                }
            }
            return;
        }

        Focus();
        ResetQuickPick();
        _isPanning = true;
        _panButton = e.ChangedButton;
        _panStartPoint = e.GetPosition(this);
        _panStartRange = _range;
        CaptureMouse();
        Cursor = Cursors.Hand;
        e.Handled = true;
    }

    protected override void OnMouseMove(MouseEventArgs e)
    {
        base.OnMouseMove(e);
        if (_exportRangeSelection is not null)
        {
            if (_exportRangeDragActive)
            {
                _exportRangeEnd = ClampToPlot(e.GetPosition(this));
                InvalidateVisual();
            }
            e.Handled = true;
            return;
        }
        if (_pointerPressPending && !_isPointDragging && !_isSegmentDragging
            && (_pointerDragPointId is not null || _pointerDragSegmentId is not null))
        {
            var pointerPosition = e.GetPosition(this);
            var delta = pointerPosition - _pointerPressScreen;
            if (delta.Length >= 4.0)
            {
                if (_pointerDragPointId is not null)
                    _isPointDragging = true;
                else if (_pointerDragSegmentId is not null)
                    _isSegmentDragging = true;
                ResetQuickPick();
                Cursor = Cursors.SizeAll;
            }
        }

        if (_isPointDragging && _pointerDragPointId is { } dragPointId)
        {
            var dragTransform = CreateTransform(_range);
            if (dragTransform.Scale > 0.0)
            {
                var point = e.GetPosition(this);
                point.X = Math.Clamp(point.X, dragTransform.PlotRect.Left, dragTransform.PlotRect.Right);
                point.Y = Math.Clamp(point.Y, dragTransform.PlotRect.Top, dragTransform.PlotRect.Bottom);
                _dragPreviewPointId = dragPointId;
                _dragPreviewPoint = ScreenToWorld(dragTransform, point);
                InvalidateVisual();
            }
            e.Handled = true;
            return;
        }

        if (_isSegmentDragging
            && _pointerDragSegmentId is not null
            && _pointerDragSegmentFirstPointId is { } firstPointId
            && _pointerDragSegmentSecondPointId is { } secondPointId)
        {
            var dragTransform = CreateTransform(_range);
            if (dragTransform.Scale > 0.0)
            {
                var segmentDragCurrent = e.GetPosition(this);
                segmentDragCurrent.X = Math.Clamp(segmentDragCurrent.X, dragTransform.PlotRect.Left, dragTransform.PlotRect.Right);
                segmentDragCurrent.Y = Math.Clamp(segmentDragCurrent.Y, dragTransform.PlotRect.Top, dragTransform.PlotRect.Bottom);
                var startWorld = ScreenToWorld(dragTransform, _pointerPressScreen);
                var currentWorld = ScreenToWorld(dragTransform, segmentDragCurrent);
                var segmentDragDx = currentWorld.X - startWorld.X;
                var segmentDragDy = currentWorld.Y - startWorld.Y;
                _dragPreviewPointId = firstPointId;
                _dragPreviewPoint = new PlotPoint(
                    _pointerDragSegmentStartFirst.X + segmentDragDx,
                    _pointerDragSegmentStartFirst.Y + segmentDragDy);
                _dragPreviewSecondPointId = secondPointId;
                _dragPreviewSecondPoint = new PlotPoint(
                    _pointerDragSegmentStartSecond.X + segmentDragDx,
                    _pointerDragSegmentStartSecond.Y + segmentDragDy);
                InvalidateVisual();
            }
            e.Handled = true;
            return;
        }

        if (_middlePressPending && !_isPanning)
        {
            var pointerPosition = e.GetPosition(this);
            var delta = pointerPosition - _panStartPoint;
            if (delta.Length >= 4.0)
            {
                _middlePressPending = false;
                _isPanning = true;
                Cursor = Cursors.Hand;
            }
        }
        if (!_isPanning)
        {
            var screenPoint = e.GetPosition(this);
            UpdateQuickPickHover(screenPoint);
            UpdateHover(screenPoint);
            return;
        }

        var transform = CreateTransform(_panStartRange);
        if (!(transform.Scale > 0.0))
            return;

        var current = e.GetPosition(this);
        var dx = (current.X - _panStartPoint.X) / transform.Scale;
        var dy = (current.Y - _panStartPoint.Y) / transform.Scale;
        SetRangeFromUser(TranslateRange(_panStartRange, -dx, dy), PlotViewInteractionKind.Pan, interactionCompleted: false);
        e.Handled = true;
    }

    protected override void OnMouseUp(MouseButtonEventArgs e)
    {
        base.OnMouseUp(e);
        if (_exportRangeSelection is not null)
        {
            if (e.ChangedButton == MouseButton.Left && _exportRangeDragActive)
            {
                _exportRangeEnd = ClampToPlot(e.GetPosition(this));
                var rectangle = new Rect(_exportRangeStart, _exportRangeEnd);
                _exportRangeDragActive = false;
                if (rectangle.Width >= 4.0 && rectangle.Height >= 4.0)
                {
                    var transform = CreateTransform(_range);
                    var a = ScreenToWorld(transform, rectangle.TopLeft);
                    var b = ScreenToWorld(transform, rectangle.BottomRight);
                    var selected = new PlotViewRange(a.X, b.X, b.Y, a.Y);
                    if (selected.IsValid)
                        FinishExportRangeSelection(selected);
                }
                if (IsMouseCaptured)
                    ReleaseMouseCapture();
                InvalidateVisual();
            }
            e.Handled = true;
            return;
        }
        if (e.ChangedButton == MouseButton.Left
            && (_pointerPressPending || _isPointDragging || _isSegmentDragging))
        {
            var pointDragged = _isPointDragging;
            var segmentDragged = _isSegmentDragging;
            var pointId = _pointerDragPointId;
            var worldPoint = _dragPreviewPoint;
            var segmentId = _pointerDragSegmentId;
            var firstPointId = _pointerDragSegmentFirstPointId;
            var secondPointId = _pointerDragSegmentSecondPointId;
            var secondWorldPoint = _dragPreviewSecondPoint;
            _pointerPressPending = false;
            _isPointDragging = false;
            _isSegmentDragging = false;
            _pointerDragPointId = null;
            _pointerDragSegmentId = null;
            _pointerDragSegmentFirstPointId = null;
            _pointerDragSegmentSecondPointId = null;
            if (IsMouseCaptured)
                ReleaseMouseCapture();
            Cursor = ToolMode == PlotToolMode.Pointer ? null : Cursors.Cross;
            InvalidateVisual();
            if (pointDragged && pointId is { } completedPointId && _dragPreviewPointId is not null)
            {
                _pointDragCommitPending = true;
                PointDragCompleted?.Invoke(this, new PlotPointDragCompletedEventArgs(completedPointId, worldPoint));
            }
            else if (segmentDragged
                && segmentId is { } completedSegmentId
                && firstPointId is { } completedFirstPointId
                && secondPointId is { } completedSecondPointId
                && _dragPreviewPointId is not null
                && _dragPreviewSecondPointId is not null)
            {
                _segmentDragCommitPending = true;
                SegmentDragCompleted?.Invoke(
                    this,
                    new PlotSegmentDragCompletedEventArgs(
                        completedSegmentId,
                        completedFirstPointId,
                        worldPoint,
                        completedSecondPointId,
                        secondWorldPoint));
            }
            e.Handled = true;
            return;
        }
        if (e.ChangedButton == MouseButton.Middle && _middlePressPending)
        {
            _middlePressPending = false;
            if (IsMouseCaptured)
                ReleaseMouseCapture();
            if (CommandPreviewActive)
                MiddleClickConfirmed?.Invoke(this, EventArgs.Empty);
            e.Handled = true;
            return;
        }
        if (!_isPanning)
            return;

        if (e.ChangedButton != _panButton)
            return;

        EndPan();
        e.Handled = true;
    }

    protected override void OnLostMouseCapture(MouseEventArgs e)
    {
        base.OnLostMouseCapture(e);
        if (_exportRangeSelection is not null && _exportRangeDragActive)
            CancelExportRangeSelection();
        _middlePressPending = false;
        if (_pointerPressPending || _isPointDragging || _isSegmentDragging)
        {
            _pointerPressPending = false;
            _isPointDragging = false;
            _isSegmentDragging = false;
            _pointerDragPointId = null;
            _pointerDragSegmentId = null;
            _pointerDragSegmentFirstPointId = null;
            _pointerDragSegmentSecondPointId = null;
            _dragPreviewPointId = null;
            _dragPreviewSecondPointId = null;
            Cursor = ToolMode == PlotToolMode.Pointer ? null : Cursors.Cross;
            InvalidateVisual();
        }
        if (_isPanning)
            EndPan(releaseCapture: false);
    }

    protected override void OnMouseWheel(MouseWheelEventArgs e)
    {
        base.OnMouseWheel(e);
        if (_exportRangeSelection is not null)
        {
            e.Handled = true;
            return;
        }
        ResetQuickPick();
        if (!_range.IsValid || e.Delta == 0)
            return;

        var transform = CreateTransform(_range);
        if (!(transform.Scale > 0.0))
            return;

        // ポインター位置を中心に，X・Yを同じ倍率で拡大縮小する。これにより，
        // 数学座標のX方向1単位とY方向1単位を画面上で常に同じ長さに保つ。
        var pointer = e.GetPosition(this);
        pointer.X = Math.Clamp(pointer.X, transform.PlotRect.Left, transform.PlotRect.Right);
        pointer.Y = Math.Clamp(pointer.Y, transform.PlotRect.Top, transform.PlotRect.Bottom);
        var anchor = ScreenToWorld(transform, pointer);
        var notches = e.Delta / 120.0;
        var factor = Math.Clamp(Math.Pow(0.85, notches), 0.1, 10.0);

        var range = ScaleRangeAround(_range, anchor, factor);
        if (!range.IsValid || range.XSpan < 1e-12 || range.YSpan < 1e-12)
            return;

        SetRangeFromUser(range, PlotViewInteractionKind.Zoom, interactionCompleted: true);
        e.Handled = true;
    }

    protected override void OnMouseLeave(MouseEventArgs e)
    {
        base.OnMouseLeave(e);
        if (_exportRangeSelection is not null)
            return;
        ResetQuickPick();
        if (_pointerPressPending || _isPointDragging || _isSegmentDragging || _isPanning)
            return;
        if (_hoveredObjectId is null && _hoveredPreviewCandidateIndex < 0)
            return;
        _hoveredObjectId = null;
        _hoveredPreviewCandidateIndex = -1;
        Cursor = ToolMode == PlotToolMode.Pointer ? null : Cursors.Cross;
        InvalidateVisual();
    }

    private void EndPan(bool releaseCapture = true)
    {
        if (!_isPanning)
            return;

        _isPanning = false;
        ResetQuickPick();
        Cursor = ToolMode == PlotToolMode.Pointer ? null : Cursors.Cross;
        if (releaseCapture && IsMouseCaptured)
            ReleaseMouseCapture();
        UserRangeChanged?.Invoke(this, new PlotViewRangeChangedEventArgs(_range, PlotViewInteractionKind.Pan, interactionCompleted: true));
    }

    private void SetRangeFromUser(PlotViewRange range, PlotViewInteractionKind interactionKind, bool interactionCompleted)
    {
        if (!range.IsValid)
            return;
        _range = range;
        InvalidateVisual();
        UserRangeChanged?.Invoke(this, new PlotViewRangeChangedEventArgs(range, interactionKind, interactionCompleted));
    }

    private static PlotViewRange TranslateRange(PlotViewRange range, double dx, double dy) =>
        new(
            range.XMinimum + dx,
            range.XMaximum + dx,
            range.YMinimum + dy,
            range.YMaximum + dy);

    private static PlotViewRange ScaleRangeAround(PlotViewRange range, PlotPoint anchor, double factor) =>
        new(
            anchor.X + (range.XMinimum - anchor.X) * factor,
            anchor.X + (range.XMaximum - anchor.X) * factor,
            anchor.Y + (range.YMinimum - anchor.Y) * factor,
            anchor.Y + (range.YMaximum - anchor.Y) * factor);

    /// <summary>
    /// 指定範囲を中心固定のまま現在のviewport比率へ拡張し，X/Yの表示倍率を1:1にする。
    /// </summary>
    public PlotViewRange FitRangeToViewport(PlotViewRange range) =>
        FitRangeToSize(range, ActualWidth, ActualHeight);

    protected override void OnRenderSizeChanged(SizeChangedInfo sizeInfo)
    {
        base.OnRenderSizeChanged(sizeInfo);
        if (!_range.IsValid || sizeInfo.NewSize.Width <= 1.0 || sizeInfo.NewSize.Height <= 1.0)
            return;

        PlotViewRange adjusted;
        if (sizeInfo.PreviousSize.Width > 1.0 && sizeInfo.PreviousSize.Height > 1.0)
        {
            // resize前のDIP/数学座標単位を維持する。ウィンドウを広げれば見える範囲が増え，
            // 狭めれば減るため，レターボックスを作らず描画領域全体を常に使用できる。
            var scaleX = sizeInfo.PreviousSize.Width / _range.XSpan;
            var scaleY = sizeInfo.PreviousSize.Height / _range.YSpan;
            var scale = Math.Min(scaleX, scaleY);
            adjusted = scale > 0.0 && double.IsFinite(scale)
                ? RangeFromCenterAndSpans(
                    (_range.XMinimum + _range.XMaximum) * 0.5,
                    (_range.YMinimum + _range.YMaximum) * 0.5,
                    sizeInfo.NewSize.Width / scale,
                    sizeInfo.NewSize.Height / scale)
                : FitRangeToSize(_range, sizeInfo.NewSize.Width, sizeInfo.NewSize.Height);
        }
        else
        {
            adjusted = FitRangeToSize(_range, sizeInfo.NewSize.Width, sizeInfo.NewSize.Height);
        }

        if (!adjusted.IsValid || NearlyEqual(adjusted, _range))
            return;

        _range = adjusted;
        InvalidateVisual();
        UserRangeChanged?.Invoke(
            this,
            new PlotViewRangeChangedEventArgs(_range, PlotViewInteractionKind.Resize, interactionCompleted: true));
    }

    public Size GetPlotSizeMm(PlotViewRange range)
    {
        var transform = CreateTransform(range);
        return new Size(
            Math.Max(1.0, transform.PlotRect.Width * 25.4 / 96.0),
            Math.Max(1.0, transform.PlotRect.Height * 25.4 / 96.0));
    }

    protected override void OnRender(DrawingContext drawingContext)
    {
        base.OnRender(drawingContext);
        drawingContext.DrawRectangle(BackgroundBrush, null, new Rect(RenderSize));

        if (!_range.IsValid || ActualWidth <= 1.0 || ActualHeight <= 1.0)
            return;

        var transform = CreateTransform(_range);
        if (transform.PlotRect.Width <= 0.0 || transform.PlotRect.Height <= 0.0)
            return;

        drawingContext.PushClip(new RectangleGeometry(transform.PlotRect));
        DrawGridAndAxes(drawingContext, transform);

        var previewValues = BuildPreviewGeometryValues();
        var dependencyIds = CollectSelectedDependencyIds();

        // 選択対象の依存元を先に薄く描き，その上に通常描画を重ねる。
        // hiddenな依存Pointもhandleとして見えるため，構築物を選んだ後にどこを動かせるか分かる。
        foreach (var dependencyId in dependencyIds)
        {
            if (_selectedObjectIds.Contains(dependencyId))
                continue;
            if (_geometryItems.FirstOrDefault(item => item.Id == dependencyId) is { } dependency)
                DrawDocumentHighlight(
                    drawingContext,
                    transform,
                    dependency,
                    previewValues,
                    DependencyBrush,
                    3.4,
                    DashStyles.Dash);
        }

        foreach (var operandId in _constructionOperandIds)
        {
            if (_displayItems.FirstOrDefault(item => item.Id == operandId) is { } operand)
            {
                DrawDocumentHighlight(
                    drawingContext,
                    transform,
                    operand,
                    previewValues,
                    ConstructionOperandBrush,
                    4.0,
                    DashStyles.Dash);
            }
            else if (_constructionAxisReferences.FirstOrDefault(axis => axis.Id == operandId) is { } axis)
            {
                DrawGeometryHighlight(
                    drawingContext,
                    transform,
                    axis.AsLineGeometry(),
                    ConstructionOperandBrush,
                    4.0,
                    DashStyles.Dash);
            }
        }

        foreach (var selectedId in _selectedObjectIds)
        {
            var selected = _displayItems.FirstOrDefault(item => item.Id == selectedId)
                ?? _geometryItems.FirstOrDefault(item => item.Id == selectedId);
            if (selected is not null && selected.IsVisible)
            {
                DrawDocumentHighlight(
                    drawingContext,
                    transform,
                    selected,
                    previewValues,
                    SelectionBrush,
                    5.0,
                    DashStyles.Solid);
            }
        }

        foreach (var item in _displayItems)
        {
            if (item is GeometryDocumentItem geometry)
            {
                DrawGeometryObject(
                    drawingContext,
                    transform,
                    geometry,
                    ResolveRenderGeometryValue(geometry, previewValues));
                continue;
            }

            var scene = item switch
            {
                FormulaDocumentItem formula => formula.Scene,
                ParametricDocumentItem parametric => parametric.Scene,
                _ => null
            };
            if (scene is null)
                continue;
            var pen = FrozenPen(item.ColorBrush, 1.75);
            foreach (var curve in scene.Curves)
            {
                foreach (var segment in curve.Segments)
                    DrawSegment(drawingContext, transform, segment, pen);
                if (_showSamplePoints)
                    DrawSamplePoints(drawingContext, transform, curve, item.ColorBrush);
            }
        }

        DrawSelectedDependencyHandles(drawingContext, transform, previewValues);

        if (_hoveredObjectId is { } hoveredId
            && !_selectedObjectIds.Contains(hoveredId)
            && !_constructionOperandIds.Contains(hoveredId))
        {
            var hovered = _displayItems.FirstOrDefault(item => item.Id == hoveredId);
            if (hovered is not null)
            {
                DrawDocumentHighlight(
                    drawingContext,
                    transform,
                    hovered,
                    previewValues,
                    HoverBrush,
                    2.6,
                    DashStyles.Dash);
            }
            else if (_constructionAxisReferences.FirstOrDefault(axis => axis.Id == hoveredId) is { } axis)
            {
                DrawGeometryHighlight(
                    drawingContext,
                    transform,
                    axis.AsLineGeometry(),
                    HoverBrush,
                    2.6,
                    DashStyles.Dash);
            }
        }

        DrawPreviewCandidates(drawingContext, transform);

        if (_exportRangeSelection is not null && _exportRangeDragActive)
        {
            var selected = new Rect(_exportRangeStart, _exportRangeEnd);
            if (selected.Width > 0.0 && selected.Height > 0.0)
                drawingContext.DrawRectangle(ExportRangeBrush, ExportRangePen, selected);
        }

        drawingContext.Pop();
        DrawQuickPick(drawingContext);
    }

    private Point ClampToPlot(Point point)
    {
        var rect = CreateTransform(_range).PlotRect;
        return new Point(
            Math.Clamp(point.X, rect.Left, rect.Right),
            Math.Clamp(point.Y, rect.Top, rect.Bottom));
    }

    private ViewTransform CreateTransform(PlotViewRange range)
    {
        if (!range.IsValid || ActualWidth <= 0.0 || ActualHeight <= 0.0)
            return default;

        var fitted = FitRangeToSize(range, ActualWidth, ActualHeight);
        if (!fitted.IsValid)
            return default;

        // 描画領域全体を使い，X/Yとも同じDIP/数学座標単位で描画する。
        var scale = ActualWidth / fitted.XSpan;
        if (!(scale > 0.0) || !double.IsFinite(scale))
            return default;

        return new ViewTransform(fitted, new Rect(0.0, 0.0, ActualWidth, ActualHeight), scale);
    }

    private static PlotViewRange FitRangeToSize(PlotViewRange range, double width, double height)
    {
        if (!range.IsValid || width <= 0.0 || height <= 0.0)
            return range;

        var scale = Math.Min(width / range.XSpan, height / range.YSpan);
        if (!(scale > 0.0) || !double.IsFinite(scale))
            return range;

        return RangeFromCenterAndSpans(
            (range.XMinimum + range.XMaximum) * 0.5,
            (range.YMinimum + range.YMaximum) * 0.5,
            width / scale,
            height / scale);
    }

    private static PlotViewRange RangeFromCenterAndSpans(double centerX, double centerY, double xSpan, double ySpan) =>
        new(
            centerX - xSpan * 0.5,
            centerX + xSpan * 0.5,
            centerY - ySpan * 0.5,
            centerY + ySpan * 0.5);

    private static bool NearlyEqual(PlotViewRange left, PlotViewRange right)
    {
        const double relativeTolerance = 1e-12;
        bool Close(double a, double b) =>
            Math.Abs(a - b) <= relativeTolerance * Math.Max(1.0, Math.Max(Math.Abs(a), Math.Abs(b)));

        return Close(left.XMinimum, right.XMinimum)
            && Close(left.XMaximum, right.XMaximum)
            && Close(left.YMinimum, right.YMinimum)
            && Close(left.YMaximum, right.YMaximum);
    }

    private void DrawGridAndAxes(DrawingContext dc, ViewTransform transform)
    {
        if (_showGrid)
        {
            var step = NiceStep(80.0 / transform.Scale);
            DrawVerticalGrid(dc, transform, step);
            DrawHorizontalGrid(dc, transform, step);
        }

        if (!_showAxes)
            return;

        if (transform.Range.XMinimum <= 0.0 && transform.Range.XMaximum >= 0.0)
        {
            var x = WorldToScreen(transform, new PlotPoint(0.0, 0.0)).X;
            dc.DrawLine(AxisPen,
                new Point(x, transform.PlotRect.Top),
                new Point(x, transform.PlotRect.Bottom));
        }
        if (transform.Range.YMinimum <= 0.0 && transform.Range.YMaximum >= 0.0)
        {
            var y = WorldToScreen(transform, new PlotPoint(0.0, 0.0)).Y;
            dc.DrawLine(AxisPen,
                new Point(transform.PlotRect.Left, y),
                new Point(transform.PlotRect.Right, y));
        }
    }

    private static IEnumerable<double> GridCoordinates(double minimum, double maximum, double step)
    {
        if (!(step > 0.0) || !double.IsFinite(step))
            yield break;

        // 大きな座標では value + step == value になり得る。格子番号から毎回求め，
        // 同じ double に丸められる線は一度だけ描く。
        var first = Math.Ceiling(minimum / step) * step;
        var count = Math.Min(4096.0, Math.Ceiling((maximum - minimum) / step) + 1);
        var previous = double.NegativeInfinity;
        for (var index = 0; index < count; ++index)
        {
            var value = first + index * step;
            if (!double.IsFinite(value) || value > maximum + step * 1e-9)
                yield break;
            if (value <= previous || Math.Abs(value) <= step * 1e-12)
                continue;
            previous = value;
            yield return value;
        }
    }

    private void DrawVerticalGrid(DrawingContext dc, ViewTransform transform, double step)
    {
        foreach (var x in GridCoordinates(transform.Range.XMinimum, transform.Range.XMaximum, step))
        {
            var screenX = WorldToScreen(transform, new PlotPoint(x, 0.0)).X;
            dc.DrawLine(GridPen,
                new Point(screenX, transform.PlotRect.Top),
                new Point(screenX, transform.PlotRect.Bottom));
        }
    }

    private void DrawHorizontalGrid(DrawingContext dc, ViewTransform transform, double step)
    {
        foreach (var y in GridCoordinates(transform.Range.YMinimum, transform.Range.YMaximum, step))
        {
            var screenY = WorldToScreen(transform, new PlotPoint(0.0, y)).Y;
            dc.DrawLine(GridPen,
                new Point(transform.PlotRect.Left, screenY),
                new Point(transform.PlotRect.Right, screenY));
        }
    }

    private void DrawGeometryObject(
        DrawingContext dc,
        ViewTransform transform,
        GeometryDocumentItem item,
        GeometryValue? value)
    {
        if (!item.IsVisible || item.Snapshot.Status != GeometryEvaluationStatus.Defined || value is null)
            return;

        var pen = FrozenPen(item.ColorBrush, 1.75);
        switch (value)
        {
            case GeometryPointGeometry point when TryPoint(point.Point, out var p):
                var screen = WorldToScreen(transform, p);
                dc.DrawEllipse(item.IsHoleMarker ? BackgroundBrush : item.ColorBrush,
                    item.IsHoleMarker ? pen : null, screen, 4.0, 4.0);
                break;
            case GeometrySegmentGeometry segment
                when TryPoint(segment.Start, out var a) && TryPoint(segment.End, out var b):
                DrawClippedLineSegment(dc, transform, a, b, pen);
                break;
            case GeometryLineGeometry line
                when TryPoint(line.First, out var l0) && TryPoint(line.Second, out var l1):
                DrawInfiniteLine(dc, transform, l0, l1, pen);
                break;
            case GeometryCircleGeometry circle
                when TryPoint(circle.Center, out var c) && circle.Radius is { } radius
                     && double.IsFinite(radius) && radius >= 0.0:
                var center = WorldToScreen(transform, c);
                var r = radius * transform.Scale;
                dc.DrawEllipse(null, pen, center, r, r);
                break;
        }
    }

    private Dictionary<ulong, GeometryValue?> BuildPreviewGeometryValues()
    {
        var values = new Dictionary<ulong, GeometryValue?>();
        if (_dragPreviewPointId is null && _dragPreviewSecondPointId is null)
            return values;

        var items = _geometryItems.ToDictionary(item => item.Id);
        var visiting = new HashSet<ulong>();

        GeometryValue? Resolve(ulong id)
        {
            if (values.TryGetValue(id, out var cached))
                return cached;
            if (!items.TryGetValue(id, out var item) || !visiting.Add(id))
                return null;

            GeometryValue? result;
            try
            {
                if (_dragPreviewPointId == id
                    && item.Snapshot.DefinitionKind == GeometryDefinitionKind.FreePoint)
                {
                    result = PointGeometry(_dragPreviewPoint);
                }
                else if (_dragPreviewSecondPointId == id
                    && item.Snapshot.DefinitionKind == GeometryDefinitionKind.FreePoint)
                {
                    result = PointGeometry(_dragPreviewSecondPoint);
                }
                else
                {
                    result = item.Snapshot.DefinitionKind switch
                    {
                        GeometryDefinitionKind.FreePoint => item.Snapshot.Value,
                        GeometryDefinitionKind.Midpoint => ResolveMidpoint(item),
                        GeometryDefinitionKind.SegmentByPoints => ResolveSegment(item),
                        GeometryDefinitionKind.LineByPoints => ResolveLine(item),
                        GeometryDefinitionKind.ExplicitLine => item.Snapshot.Value,
                        GeometryDefinitionKind.CircleCenterRadius => ResolveCircleCenterRadius(item),
                        GeometryDefinitionKind.CircleCenterPoint => ResolveCircleCenterPoint(item),
                        _ => item.Snapshot.Value
                    };
                }
            }
            finally
            {
                visiting.Remove(id);
            }

            values[id] = result;
            return result;
        }

        GeometryValue? ResolveMidpoint(GeometryDocumentItem item)
        {
            if (item.Snapshot.Dependencies.Count < 2
                || !TryResolvedPoint(Resolve(item.Snapshot.Dependencies[0]), out var a)
                || !TryResolvedPoint(Resolve(item.Snapshot.Dependencies[1]), out var b))
                return item.Snapshot.Value;
            return PointGeometry(new PlotPoint((a.X + b.X) * 0.5, (a.Y + b.Y) * 0.5));
        }

        GeometryValue? ResolveSegment(GeometryDocumentItem item)
        {
            if (item.Snapshot.Dependencies.Count < 2
                || !TryResolvedPointValue(Resolve(item.Snapshot.Dependencies[0]), out var a)
                || !TryResolvedPointValue(Resolve(item.Snapshot.Dependencies[1]), out var b))
                return item.Snapshot.Value;
            return new GeometrySegmentGeometry(a, b);
        }

        GeometryValue? ResolveLine(GeometryDocumentItem item)
        {
            if (item.Snapshot.Dependencies.Count < 2
                || !TryResolvedPointValue(Resolve(item.Snapshot.Dependencies[0]), out var a)
                || !TryResolvedPointValue(Resolve(item.Snapshot.Dependencies[1]), out var b))
                return item.Snapshot.Value;
            return new GeometryLineGeometry(a, b);
        }

        GeometryValue? ResolveCircleCenterRadius(GeometryDocumentItem item)
        {
            if (item.Snapshot.Dependencies.Count < 1
                || !TryResolvedPointValue(Resolve(item.Snapshot.Dependencies[0]), out var center)
                || item.Snapshot.Value is not GeometryCircleGeometry current)
                return item.Snapshot.Value;
            return new GeometryCircleGeometry(center, current.RadiusSquared);
        }

        GeometryValue? ResolveCircleCenterPoint(GeometryDocumentItem item)
        {
            if (item.Snapshot.Dependencies.Count < 2
                || !TryResolvedPointValue(Resolve(item.Snapshot.Dependencies[0]), out var center)
                || !TryResolvedPointValue(Resolve(item.Snapshot.Dependencies[1]), out var edge)
                || !TryPoint(center, out var c)
                || !TryPoint(edge, out var p))
                return item.Snapshot.Value;
            var dx = p.X - c.X;
            var dy = p.Y - c.Y;
            var radiusSquared = dx * dx + dy * dy;
            return new GeometryCircleGeometry(
                center,
                new GeometryScalar(
                    radiusSquared.ToString("G17", System.Globalization.CultureInfo.InvariantCulture),
                    radiusSquared));
        }

        foreach (var item in _geometryItems)
            _ = Resolve(item.Id);
        return values;
    }

    private static GeometryPointGeometry PointGeometry(PlotPoint point) =>
        new(new GeometryPointValue(
            ApproximateScalar(point.X),
            ApproximateScalar(point.Y)));

    private static GeometryScalar ApproximateScalar(double value) =>
        new(value.ToString("G17", System.Globalization.CultureInfo.InvariantCulture), value);

    private static bool TryResolvedPoint(GeometryValue? value, out PlotPoint point)
    {
        if (value is GeometryPointGeometry geometry && TryPoint(geometry.Point, out point))
            return true;
        point = default;
        return false;
    }

    private static bool TryResolvedPointValue(GeometryValue? value, out GeometryPointValue point)
    {
        if (value is GeometryPointGeometry geometry)
        {
            point = geometry.Point;
            return true;
        }
        point = default!;
        return false;
    }

    private static GeometryValue? ResolveRenderGeometryValue(
        GeometryDocumentItem item,
        IReadOnlyDictionary<ulong, GeometryValue?> previewValues) =>
        previewValues.TryGetValue(item.Id, out var preview) ? preview : item.Snapshot.Value;

    private HashSet<ulong> CollectSelectedDependencyIds()
    {
        var byId = _geometryItems.ToDictionary(item => item.Id);
        var dependencies = new HashSet<ulong>();

        void Visit(ulong id)
        {
            if (!byId.TryGetValue(id, out var item))
                return;
            foreach (var dependencyId in item.Snapshot.Dependencies)
            {
                if (!dependencies.Add(dependencyId))
                    continue;
                Visit(dependencyId);
            }
        }

        foreach (var selectedId in _selectedObjectIds)
            if (byId.TryGetValue(selectedId, out var selected) && selected.IsVisible)
                Visit(selectedId);
        return dependencies;
    }

    private void DrawDocumentHighlight(
        DrawingContext dc,
        ViewTransform transform,
        DocumentItem item,
        IReadOnlyDictionary<ulong, GeometryValue?> previewValues,
        Brush brush,
        double thickness,
        DashStyle dashStyle)
    {
        if (item is GeometryDocumentItem geometry)
        {
            var value = ResolveRenderGeometryValue(geometry, previewValues);
            if (value is not null)
                DrawGeometryHighlight(dc, transform, value, brush, thickness, dashStyle);
            return;
        }

        var scene = item switch
        {
            FormulaDocumentItem formula => formula.Scene,
            ParametricDocumentItem parametric => parametric.Scene,
            _ => null
        };
        if (scene is null)
            return;

        var pen = new Pen(brush, thickness) { DashStyle = dashStyle };
        pen.Freeze();
        foreach (var curve in scene.Curves)
            foreach (var segment in curve.Segments)
                DrawSegment(dc, transform, segment, pen);
    }

    private static void DrawGeometryHighlight(
        DrawingContext dc,
        ViewTransform transform,
        GeometryValue value,
        Brush brush,
        double thickness,
        DashStyle dashStyle)
    {
        var pen = new Pen(brush, thickness) { DashStyle = dashStyle };
        pen.Freeze();
        switch (value)
        {
            case GeometryPointGeometry point when TryPoint(point.Point, out var p):
                dc.DrawEllipse(null, pen, WorldToScreen(transform, p), 6.5, 6.5);
                break;
            case GeometrySegmentGeometry segment
                when TryPoint(segment.Start, out var a) && TryPoint(segment.End, out var b):
                DrawClippedLineSegment(dc, transform, a, b, pen);
                break;
            case GeometryLineGeometry line
                when TryPoint(line.First, out var l0) && TryPoint(line.Second, out var l1):
                DrawInfiniteLine(dc, transform, l0, l1, pen);
                break;
            case GeometryCircleGeometry circle
                when TryPoint(circle.Center, out var c) && circle.Radius is { } radius
                     && double.IsFinite(radius) && radius >= 0.0:
                dc.DrawEllipse(null, pen, WorldToScreen(transform, c), radius * transform.Scale, radius * transform.Scale);
                break;
        }
    }

    private void DrawSelectedDependencyHandles(
        DrawingContext dc,
        ViewTransform transform,
        IReadOnlyDictionary<ulong, GeometryValue?> previewValues)
    {
        var geometryById = _geometryItems.ToDictionary(item => item.Id);
        var handleIds = new HashSet<ulong>();
        foreach (var selectedId in _selectedObjectIds)
        {
            if (!geometryById.TryGetValue(selectedId, out var selected) || !selected.IsVisible)
                continue;
            if (selected.Snapshot.DefinitionKind == GeometryDefinitionKind.FreePoint)
                handleIds.Add(selected.Id);
            foreach (var dependencyId in selected.Snapshot.Dependencies)
            {
                if (geometryById.TryGetValue(dependencyId, out var dependency)
                    && dependency.Snapshot.DefinitionKind == GeometryDefinitionKind.FreePoint)
                    handleIds.Add(dependencyId);
            }
        }

        if (handleIds.Count == 0)
            return;
        var pen = new Pen(HoverBrush, 1.8);
        pen.Freeze();
        foreach (var id in handleIds)
        {
            if (!geometryById.TryGetValue(id, out var item))
                continue;
            if (ResolveRenderGeometryValue(item, previewValues) is not GeometryPointGeometry point
                || !TryPoint(point.Point, out var p))
                continue;
            var screen = WorldToScreen(transform, p);
            dc.DrawEllipse(BackgroundBrush, pen, screen, 5.5, 5.5);
            dc.DrawEllipse(HoverBrush, null, screen, 2.0, 2.0);
        }
    }

    private bool TryHitDraggableFreePoint(Point screenPoint, ulong? hitObjectId, out ulong pointObjectId)
    {
        pointObjectId = 0;
        var transform = CreateTransform(_range);
        if (!(transform.Scale > 0.0))
            return false;

        const double tolerance = 10.0;
        var geometryById = _geometryItems.ToDictionary(item => item.Id);
        var candidates = new List<ulong>();

        if (hitObjectId is { } hitId
            && geometryById.TryGetValue(hitId, out var hitGeometry)
            && hitGeometry.IsVisible
            && hitGeometry.Snapshot.DefinitionKind == GeometryDefinitionKind.FreePoint)
            candidates.Add(hitId);

        foreach (var selectedId in _selectedObjectIds)
        {
            if (!geometryById.TryGetValue(selectedId, out var selected) || !selected.IsVisible)
                continue;
            if (selected.Snapshot.DefinitionKind == GeometryDefinitionKind.FreePoint)
                candidates.Add(selected.Id);
            foreach (var dependencyId in selected.Snapshot.Dependencies)
            {
                if (geometryById.TryGetValue(dependencyId, out var dependency)
                    && dependency.Snapshot.DefinitionKind == GeometryDefinitionKind.FreePoint)
                    candidates.Add(dependencyId);
            }
        }

        var bestDistance = double.PositiveInfinity;
        foreach (var id in candidates.Distinct())
        {
            if (!geometryById.TryGetValue(id, out var item)
                || item.Snapshot.Value is not GeometryPointGeometry point
                || !TryPoint(point.Point, out var p))
                continue;
            var distance = (WorldToScreen(transform, p) - screenPoint).Length;
            if (distance <= tolerance && distance < bestDistance)
            {
                bestDistance = distance;
                pointObjectId = id;
            }
        }
        return pointObjectId != 0;
    }

    private bool TryHitVisibleFreePoint(Point screenPoint, out ulong pointObjectId)
    {
        pointObjectId = 0;
        var transform = CreateTransform(_range);
        if (!(transform.Scale > 0.0))
            return false;

        const double tolerance = 10.0;
        var bestDistance = double.PositiveInfinity;
        foreach (var item in _displayItems.Reverse().OfType<GeometryDocumentItem>())
        {
            if (!item.IsVisible
                || item.Snapshot.DefinitionKind != GeometryDefinitionKind.FreePoint
                || item.Snapshot.Value is not GeometryPointGeometry point
                || !TryPoint(point.Point, out var p))
                continue;
            var distance = (WorldToScreen(transform, p) - screenPoint).Length;
            if (distance <= tolerance && distance < bestDistance)
            {
                bestDistance = distance;
                pointObjectId = item.Id;
            }
        }
        return pointObjectId != 0;
    }

    private bool TryPrepareSegmentDrag(ulong segmentObjectId, Point screenPoint)
    {
        var segment = _geometryItems.FirstOrDefault(item => item.Id == segmentObjectId);
        if (segment is null
            || !CanDragSegment(segment))
            return false;

        var byId = _geometryItems.ToDictionary(item => item.Id);
        var firstId = segment.Snapshot.Dependencies[0];
        var secondId = segment.Snapshot.Dependencies[1];
        if (firstId == secondId
            || !byId.TryGetValue(firstId, out var first)
            || !byId.TryGetValue(secondId, out var second)
            || first.Snapshot.DefinitionKind != GeometryDefinitionKind.FreePoint
            || second.Snapshot.DefinitionKind != GeometryDefinitionKind.FreePoint
            || first.Snapshot.Value is not GeometryPointGeometry firstPoint
            || second.Snapshot.Value is not GeometryPointGeometry secondPoint
            || !TryPoint(firstPoint.Point, out var firstPosition)
            || !TryPoint(secondPoint.Point, out var secondPosition))
            return false;

        _pointerDragSegmentId = segmentObjectId;
        _pointerDragSegmentFirstPointId = firstId;
        _pointerDragSegmentSecondPointId = secondId;
        _pointerDragSegmentStartFirst = firstPosition;
        _pointerDragSegmentStartSecond = secondPosition;
        _pointerPressScreen = screenPoint;
        return true;
    }

    private bool CanDragSegment(GeometryDocumentItem segment)
    {
        if (segment.Snapshot.DefinitionKind != GeometryDefinitionKind.SegmentByPoints
            || segment.Snapshot.Dependencies.Count < 2)
            return false;
        var byId = _geometryItems.ToDictionary(item => item.Id);
        var firstId = segment.Snapshot.Dependencies[0];
        var secondId = segment.Snapshot.Dependencies[1];
        return firstId != secondId
            && byId.TryGetValue(firstId, out var first)
            && byId.TryGetValue(secondId, out var second)
            && first.Snapshot.DefinitionKind == GeometryDefinitionKind.FreePoint
            && second.Snapshot.DefinitionKind == GeometryDefinitionKind.FreePoint;
    }

    private void ClearPendingSegmentDrag()
    {
        _pointerDragSegmentId = null;
        _pointerDragSegmentFirstPointId = null;
        _pointerDragSegmentSecondPointId = null;
    }

    private IReadOnlyList<HitCandidate> CollectHitCandidates(
        Point screenPoint,
        bool includeParametric,
        bool includeAxes,
        bool constructionFilter)
    {
        var transform = CreateTransform(_range);
        if (!(transform.Scale > 0.0))
            return Array.Empty<HitCandidate>();

        var candidates = new List<HitCandidate>();
        var zOrder = 0;
        foreach (var item in _displayItems.Reverse())
        {
            if (!item.IsVisible
                || item is not (GeometryDocumentItem or FormulaDocumentItem or ParametricDocumentItem)
                || (!includeParametric && item is ParametricDocumentItem)
                || (constructionFilter && !_constructionPickableObjectIds.Contains(item.Id)))
            {
                ++zOrder;
                continue;
            }

            var minimumDistance = MinimumDistanceToDocumentItem(item, transform, screenPoint);
            if (!double.IsFinite(minimumDistance))
            {
                ++zOrder;
                continue;
            }

            var kind = CandidateKind(item);
            var tolerance = kind == HitCandidateKind.Point ? 10.0 : 9.0;
            if (minimumDistance <= tolerance)
            {
                var score = minimumDistance;
                // Pointの中心付近は端点編集を優先する。Segment本体は端点から少し離れた所を掴めばよい。
                if (kind == HitCandidateKind.Point)
                    score -= minimumDistance <= 4.0 ? 4.5 : 0.75;
                score += zOrder * 1e-4;
                candidates.Add(new HitCandidate(
                    item.Id,
                    kind,
                    minimumDistance,
                    score,
                    zOrder,
                    CandidateDisplayName(item)));
            }
            ++zOrder;
        }

        if (includeAxes && AxisPickingEnabled && _showAxes)
        {
            foreach (var axis in _constructionAxisReferences)
            {
                if (constructionFilter
                    && _constructionPickableObjectIds.Count != 0
                    && !_constructionPickableObjectIds.Contains(axis.Id))
                    continue;
                var paths = new List<List<Point>>();
                FlattenGeometryValue(axis.AsLineGeometry(), transform, paths);
                var minimumDistance = MinimumDistanceToPaths(paths, screenPoint);
                if (minimumDistance <= 9.0)
                {
                    candidates.Add(new HitCandidate(
                        axis.Id,
                        HitCandidateKind.Axis,
                        minimumDistance,
                        minimumDistance + 10.0,
                        int.MaxValue,
                        CandidateDisplayName(axis)));
                }
            }
        }

        return candidates
            .OrderBy(candidate => candidate.Score)
            .ThenBy(candidate => candidate.ZOrder)
            .ThenBy(candidate => candidate.ObjectId)
            .ToArray();
    }

    private double MinimumDistanceToDocumentItem(DocumentItem item, ViewTransform transform, Point screenPoint) =>
        MinimumDistanceToPaths(FlattenDocumentItem(item, transform), screenPoint);

    private static double MinimumDistanceToPaths(IReadOnlyList<List<Point>> paths, Point screenPoint)
    {
        var minimumDistance = double.PositiveInfinity;
        foreach (var path in paths)
        {
            if (path.Count == 1)
            {
                minimumDistance = Math.Min(minimumDistance, (path[0] - screenPoint).Length);
                continue;
            }
            for (var i = 1; i < path.Count; ++i)
                minimumDistance = Math.Min(
                    minimumDistance,
                    DistanceToSegment(screenPoint, path[i - 1], path[i]));
        }
        return minimumDistance;
    }

    private static string CandidateDisplayName(DocumentItem item) => item switch
    {
        FormulaDocumentItem formula => formula.FunctionName,
        ParametricDocumentItem parametric => parametric.CurveName,
        GeometryDocumentItem geometry => geometry.KindLabel,
        ConstructionAxisReferenceItem axis => axis.KindLabel,
        _ => $"object#{item.Id}"
    };

    private static HitCandidateKind CandidateKind(DocumentItem item) => item switch
    {
        GeometryDocumentItem geometry => geometry.Snapshot.Kind switch
        {
            GeometryObjectKind.FreePoint or GeometryObjectKind.Midpoint => HitCandidateKind.Point,
            GeometryObjectKind.Segment => HitCandidateKind.Segment,
            GeometryObjectKind.Line => HitCandidateKind.Line,
            GeometryObjectKind.Circle => HitCandidateKind.Circle,
            _ => HitCandidateKind.Point
        },
        FormulaDocumentItem => HitCandidateKind.Function,
        ParametricDocumentItem => HitCandidateKind.Parametric,
        ConstructionAxisReferenceItem => HitCandidateKind.Axis,
        _ => HitCandidateKind.Function
    };

    private static bool IsAmbiguous(IReadOnlyList<HitCandidate> candidates)
    {
        if (candidates.Count < 2)
            return false;
        var first = candidates[0];
        var second = candidates[1];

        // Point中心4 DIP以内ではPointを明確に優先する。ただし完全に重なったPoint同士は選択候補を出す。
        if (first.Kind == HitCandidateKind.Point
            && first.Distance <= 4.0
            && !(second.Kind == HitCandidateKind.Point && second.Distance <= 4.0))
            return false;

        return second.Score - first.Score <= 2.5
            || (first.Distance <= 2.0 && second.Distance <= 4.0);
    }

    private void UpdateQuickPickHover(Point screenPoint)
    {
        if (_isPanning || _isPointDragging || _isSegmentDragging || ToolMode != PlotToolMode.Pointer)
        {
            ResetQuickPick();
            return;
        }

        if (_quickPickCandidates.Count != 0)
        {
            _quickPickLastPointer = screenPoint;
            var hovered = QuickPickRowAt(screenPoint);
            if (_quickPickHoveredIndex != hovered)
            {
                _quickPickHoveredIndex = hovered;
                if (hovered >= 0 && hovered < _quickPickCandidates.Count)
                    _hoveredObjectId = _quickPickCandidates[hovered].ObjectId;
                InvalidateVisual();
            }
            if (_quickPickBounds.Contains(screenPoint))
                return;
            var bridge = Rect.Union(
                _quickPickBounds,
                new Rect(_quickPickAnchor.X - 12.0, _quickPickAnchor.Y - 12.0, 40.0, 40.0));
            bridge.Inflate(6.0, 6.0);
            if (bridge.Contains(screenPoint))
                return;
        }

        var candidates = CollectHitCandidates(
            screenPoint,
            includeParametric: !CommandPreviewActive,
            includeAxes: CommandPreviewActive,
            constructionFilter: CommandPreviewActive);
        _lastHitCandidates = candidates;
        if (!IsAmbiguous(candidates))
        {
            ResetQuickPick();
            return;
        }

        var limited = candidates.Take(8).ToArray();
        var sameCandidates = _quickPickPendingCandidates.Select(candidate => candidate.ObjectId)
            .SequenceEqual(limited.Select(candidate => candidate.ObjectId));
        var stationary = (screenPoint - _quickPickLastPointer).Length <= 3.0;
        _quickPickLastPointer = screenPoint;
        if (sameCandidates && stationary && _quickPickTimer.IsEnabled)
            return;

        _quickPickCandidates = Array.Empty<HitCandidate>();
        _quickPickHoveredIndex = -1;
        _quickPickPendingCandidates = limited;
        _quickPickAnchor = screenPoint;
        _quickPickTimer.Stop();
        _quickPickTimer.Start();
        InvalidateVisual();
    }

    private void ShowPendingQuickPick()
    {
        _quickPickTimer.Stop();
        if (_quickPickPendingCandidates.Count < 2)
            return;
        _quickPickCandidates = _quickPickPendingCandidates;
        _quickPickPendingCandidates = Array.Empty<HitCandidate>();
        _quickPickHoveredIndex = -1;
        const double width = 180.0;
        const double rowHeight = 24.0;
        const double padding = 4.0;
        var height = padding * 2.0 + rowHeight * _quickPickCandidates.Count;
        var x = Math.Min(_quickPickAnchor.X + 14.0, Math.Max(0.0, ActualWidth - width - 4.0));
        var y = Math.Min(_quickPickAnchor.Y + 14.0, Math.Max(0.0, ActualHeight - height - 4.0));
        _quickPickBounds = new Rect(x, y, width, height);
        InvalidateVisual();
    }

    private int QuickPickRowAt(Point screenPoint)
    {
        if (_quickPickCandidates.Count == 0 || !_quickPickBounds.Contains(screenPoint))
            return -1;
        const double rowHeight = 24.0;
        const double padding = 4.0;
        var index = (int)((screenPoint.Y - _quickPickBounds.Top - padding) / rowHeight);
        return index >= 0 && index < _quickPickCandidates.Count ? index : -1;
    }

    private bool TryHandleQuickPickClick(Point screenPoint)
    {
        if (_quickPickCandidates.Count == 0)
            return false;
        var index = QuickPickRowAt(screenPoint);
        if (index < 0)
        {
            ResetQuickPick();
            return false;
        }

        var candidate = _quickPickCandidates[index];
        if (CommandPreviewActive)
        {
            ObjectClicked?.Invoke(this, new PlotObjectClickEventArgs(candidate.ObjectId));
        }
        else
        {
            var toggleSelection = (Keyboard.Modifiers & ModifierKeys.Shift) != 0;
            SelectionRequested?.Invoke(
                this,
                new PlotSelectionRequestEventArgs(candidate.ObjectId, toggleSelection));
        }
        ResetQuickPick();
        return true;
    }

    private void ResetQuickPick()
    {
        var wasVisible = _quickPickCandidates.Count != 0;
        _quickPickTimer.Stop();
        _quickPickPendingCandidates = Array.Empty<HitCandidate>();
        _quickPickCandidates = Array.Empty<HitCandidate>();
        _quickPickHoveredIndex = -1;
        _quickPickBounds = Rect.Empty;
        if (wasVisible)
            InvalidateVisual();
    }

    private void DrawQuickPick(DrawingContext dc)
    {
        if (_quickPickCandidates.Count == 0 || _quickPickBounds.IsEmpty)
            return;

        var background = new SolidColorBrush(Color.FromArgb(245, 255, 255, 255));
        background.Freeze();
        var border = new Pen(new SolidColorBrush(Color.FromRgb(120, 120, 120)), 1.0);
        border.Freeze();
        dc.DrawRoundedRectangle(background, border, _quickPickBounds, 4.0, 4.0);

        const double rowHeight = 24.0;
        const double padding = 4.0;
        for (var i = 0; i < _quickPickCandidates.Count; ++i)
        {
            var row = new Rect(
                _quickPickBounds.Left + padding,
                _quickPickBounds.Top + padding + i * rowHeight,
                _quickPickBounds.Width - 2.0 * padding,
                rowHeight);
            if (i == _quickPickHoveredIndex)
            {
                var hover = new SolidColorBrush(Color.FromArgb(38, 30, 136, 229));
                hover.Freeze();
                dc.DrawRectangle(hover, null, row);
            }

            var candidate = _quickPickCandidates[i];
            var text = new FormattedText(
                candidate.Label,
                CultureInfo.CurrentUICulture,
                FlowDirection.LeftToRight,
                new Typeface("Segoe UI"),
                12.0,
                Brushes.Black,
                VisualTreeHelper.GetDpi(this).PixelsPerDip)
            {
                MaxTextWidth = Math.Max(10.0, row.Width - 10.0),
                Trimming = TextTrimming.CharacterEllipsis
            };
            dc.DrawText(text, new Point(row.Left + 5.0, row.Top + 4.0));
        }
    }

    private void DrawPreviewCandidates(DrawingContext dc, ViewTransform transform)
    {
        if (!CommandPreviewActive || _previewCandidates.Count == 0)
            return;

        for (var i = 0; i < _previewCandidates.Count; ++i)
        {
            var selected = i == _selectedPreviewCandidateIndex;
            var hovered = i == _hoveredPreviewCandidateIndex;
            var brush = selected ? SystemColors.HighlightBrush : hovered ? HoverBrush : Brushes.DimGray;
            var pen = new Pen(brush, selected ? 2.6 : hovered ? 2.1 : 1.4)
            {
                DashStyle = selected || hovered ? DashStyles.Solid : DashStyles.Dash
            };
            pen.Freeze();

            switch (_previewCandidates[i])
            {
                case GeometryPointGeometry point when TryPoint(point.Point, out var p):
                {
                    var screen = WorldToScreen(transform, p);
                    var radius = selected ? 6.5 : hovered ? 5.8 : 5.0;
                    dc.DrawEllipse(selected || hovered ? brush : BackgroundBrush, pen, screen, radius, radius);
                    break;
                }
                case GeometryLineGeometry line
                    when TryPoint(line.First, out var a) && TryPoint(line.Second, out var b):
                    DrawInfiniteLine(dc, transform, a, b, pen);
                    break;
                case GeometrySegmentGeometry segment
                    when TryPoint(segment.Start, out var s0) && TryPoint(segment.End, out var s1):
                    DrawClippedLineSegment(dc, transform, s0, s1, pen);
                    break;
                case GeometryCircleGeometry circle
                    when TryPoint(circle.Center, out var center) && circle.Radius is { } radius
                         && double.IsFinite(radius) && radius >= 0.0:
                    var screenCenter = WorldToScreen(transform, center);
                    dc.DrawEllipse(null, pen, screenCenter, radius * transform.Scale, radius * transform.Scale);
                    break;
            }
        }
    }

    private static bool TryPoint(GeometryPointValue point, out PlotPoint result)
    {
        if (point.X.Approximation is { } x && point.Y.Approximation is { } y
            && double.IsFinite(x) && double.IsFinite(y))
        {
            result = new PlotPoint(x, y);
            return true;
        }
        result = default;
        return false;
    }

    public IReadOnlyList<PlotPoint> FindVisibleIntersections(DocumentItem first, DocumentItem second)
    {
        var transform = CreateTransform(_range);
        if (!(transform.Scale > 0.0))
            return Array.Empty<PlotPoint>();

        var firstPaths = FlattenDocumentItem(first, transform);
        var secondPaths = FlattenDocumentItem(second, transform);
        if (firstPaths.Count == 0 || secondPaths.Count == 0)
            return Array.Empty<PlotPoint>();

        const int maximumCandidates = 256;
        const double duplicateToleranceDip = 4.0;
        var candidates = new List<Point>();
        foreach (var firstPath in firstPaths)
        {
            foreach (var secondPath in secondPaths)
            {
                for (var i = 1; i < firstPath.Count; ++i)
                {
                    var a0 = firstPath[i - 1];
                    var a1 = firstPath[i];
                    for (var j = 1; j < secondPath.Count; ++j)
                    {
                        if (!TryIntersectScreenSegments(a0, a1, secondPath[j - 1], secondPath[j], out var hit))
                            continue;
                        if (!TryAddIntersectionCandidate(
                                candidates, hit, transform.PlotRect, duplicateToleranceDip, maximumCandidates))
                            continue;
                        if (candidates.Count >= maximumCandidates)
                            goto Complete;
                    }
                }
            }
        }

    Complete:
        return candidates.Select(point => ScreenToWorld(transform, point)).ToArray();
    }

    private bool TryHitDocumentItem(
        Point screenPoint,
        bool includeParametric,
        bool includeAxes,
        out ulong objectId)
    {
        objectId = 0;
        var transform = CreateTransform(_range);
        if (!(transform.Scale > 0.0))
            return false;

        const double tolerance = 9.0;
        var bestDistance = double.PositiveInfinity;
        // Objectsの表示順序をz-orderとして扱うため，上に描かれる項目からhit testする。
        // constructionではParametricをGeometryQuery operandへまだ接続していないため除外するが，
        // Pointer選択では通常のplot objectとして選択できる。
        foreach (var item in _displayItems.Reverse()
                     .Where(item => item is GeometryDocumentItem or FormulaDocumentItem
                         || (includeParametric && item is ParametricDocumentItem)))
        {
            if (!item.IsVisible)
                continue;
            var paths = FlattenDocumentItem(item, transform);
            foreach (var path in paths)
            {
                for (var i = 1; i < path.Count; ++i)
                {
                    var distance = DistanceToSegment(screenPoint, path[i - 1], path[i]);
                    if (distance <= tolerance && distance < bestDistance)
                    {
                        bestDistance = distance;
                        objectId = item.Id;
                    }
                }
                if (path.Count == 1)
                {
                    var distance = (path[0] - screenPoint).Length;
                    if (distance <= tolerance && distance < bestDistance)
                    {
                        bestDistance = distance;
                        objectId = item.Id;
                    }
                }
            }
        }

        // 座標軸はdocument objectではないが，構築コマンド中はoperandとしてpickできる。
        // 通常のobjectと同距離ならobjectを優先し，軸が既存Formula/Pointのpickupを奪わないようにする。
        if (includeAxes && AxisPickingEnabled)
        {
            foreach (var axis in _constructionAxisReferences)
            {
                var paths = new List<List<Point>>();
                FlattenGeometryValue(axis.AsLineGeometry(), transform, paths);
                foreach (var path in paths)
                {
                    for (var i = 1; i < path.Count; ++i)
                    {
                        var distance = DistanceToSegment(screenPoint, path[i - 1], path[i]);
                        if (distance <= tolerance && distance < bestDistance)
                        {
                            bestDistance = distance;
                            objectId = axis.Id;
                        }
                    }
                }
            }
        }
        return objectId != 0;
    }

    private bool TryHitDocumentItem(Point screenPoint, out ulong objectId) =>
        TryHitDocumentItem(
            screenPoint,
            includeParametric: false,
            includeAxes: true,
            out objectId);

    private void UpdateHover(Point screenPoint)
    {
        // Curve hit-testはBezier/ellipseをscreen polylineへflattenするため，MouseMoveの全イベントで
        // 実行すると高PlotPoints時にUI側が支配的になりうる。約40 Hzに抑えて見た目の追従性と両立する。
        var now = Environment.TickCount64;
        if (now - _lastHoverHitTestTick < 25)
            return;
        _lastHoverHitTestTick = now;

        ulong? hovered = null;
        var hoveredPreviewCandidate = -1;
        if (_quickPickCandidates.Count != 0)
        {
            var index = QuickPickRowAt(screenPoint);
            if (index < 0)
                index = 0;
            if (index < _quickPickCandidates.Count)
                hovered = _quickPickCandidates[index].ObjectId;
        }
        else if (CommandPreviewActive)
        {
            if (!AllowWorldClickDuringConstruction
                && TryHitPreviewCandidate(screenPoint, out var candidateIndex))
            {
                hoveredPreviewCandidate = candidateIndex;
            }
            else if (_lastHitCandidates.FirstOrDefault() is { } constructionHit)
                hovered = constructionHit.ObjectId;
        }
        else if (ToolMode == PlotToolMode.Pointer
            && _lastHitCandidates.FirstOrDefault() is { } pointerHit)
        {
            hovered = pointerHit.ObjectId;
        }

        if (_hoveredObjectId == hovered && _hoveredPreviewCandidateIndex == hoveredPreviewCandidate)
        {
            UpdatePointerCursor(screenPoint);
            return;
        }

        _hoveredObjectId = hovered;
        _hoveredPreviewCandidateIndex = hoveredPreviewCandidate;
        UpdatePointerCursor(screenPoint);
        InvalidateVisual();
    }

    private void UpdatePointerCursor(Point screenPoint)
    {
        if (_isPanning)
        {
            Cursor = Cursors.Hand;
            return;
        }
        if (_isPointDragging || _isSegmentDragging)
        {
            Cursor = Cursors.SizeAll;
            return;
        }
        if (CommandPreviewActive)
        {
            Cursor = _hoveredPreviewCandidateIndex >= 0 || _hoveredObjectId is not null
                ? Cursors.Hand
                : AllowWorldClickDuringConstruction ? Cursors.Cross : null;
            return;
        }
        if (ToolMode != PlotToolMode.Pointer)
        {
            Cursor = Cursors.Cross;
            return;
        }

        if (TryHitDraggableFreePoint(screenPoint, _hoveredObjectId, out _))
        {
            Cursor = Cursors.SizeAll;
            return;
        }
        if (_hoveredObjectId is { } hoveredId
            && _geometryItems.FirstOrDefault(item => item.Id == hoveredId) is { } hoveredGeometry
            && hoveredGeometry.Snapshot.DefinitionKind == GeometryDefinitionKind.SegmentByPoints
            && CanDragSegment(hoveredGeometry))
        {
            Cursor = Cursors.SizeAll;
            return;
        }
        Cursor = _hoveredObjectId is not null ? Cursors.Hand : null;
    }

    private List<List<Point>> FlattenDocumentItem(DocumentItem item, ViewTransform transform)
    {
        var paths = new List<List<Point>>();
        switch (item)
        {
            case FormulaDocumentItem formula when formula.IsVisible && formula.Scene is { } formulaScene:
                foreach (var curve in formulaScene.Curves)
                    foreach (var segment in curve.Segments)
                        FlattenPlotSegment(segment, transform, paths);
                break;

            case ParametricDocumentItem parametric when parametric.IsVisible && parametric.Scene is { } parametricScene:
                foreach (var curve in parametricScene.Curves)
                    foreach (var segment in curve.Segments)
                        FlattenPlotSegment(segment, transform, paths);
                break;

            case GeometryDocumentItem geometry
                when geometry.IsVisible && geometry.Snapshot.Status == GeometryEvaluationStatus.Defined:
                FlattenGeometryValue(geometry.Snapshot.Value, transform, paths);
                break;

            case ConstructionAxisReferenceItem axis:
                FlattenGeometryValue(axis.AsLineGeometry(), transform, paths);
                break;
        }
        return paths;
    }

    private static void AddClippedPolyline(
        IReadOnlyList<PlotPoint> worldPoints,
        ViewTransform transform,
        List<List<Point>> paths)
    {
        if (worldPoints.Count == 1)
        {
            var p = worldPoints[0];
            if (p.X >= transform.Range.XMinimum && p.X <= transform.Range.XMaximum
                && p.Y >= transform.Range.YMinimum && p.Y <= transform.Range.YMaximum)
                paths.Add([WorldToScreen(transform, p)]);
            return;
        }

        for (var i = 1; i < worldPoints.Count; ++i)
        {
            if (!TryClipSegment(transform.Range, worldPoints[i - 1], worldPoints[i], out var a, out var b))
                continue;
            paths.Add([WorldToScreen(transform, a), WorldToScreen(transform, b)]);
        }
    }

    private static void FlattenPlotSegment(
        PlotSegment segment,
        ViewTransform transform,
        List<List<Point>> paths)
    {
        if (segment.Vertices.Count == 0)
            return;

        switch (segment.Kind)
        {
            case PlotGeometryKind.QuadraticBezier when segment.Quadratic is not null && segment.Vertices.Count >= 2:
            {
                var p0 = new PlotPoint(segment.Vertices[0].X, segment.Vertices[0].Y);
                var p1 = segment.Quadratic.Control;
                var p2 = new PlotPoint(segment.Vertices[^1].X, segment.Vertices[^1].Y);
                var points = new List<PlotPoint>(33);
                for (var i = 0; i <= 32; ++i)
                {
                    var t = i / 32.0;
                    var u = 1.0 - t;
                    points.Add(new PlotPoint(
                        u * u * p0.X + 2.0 * u * t * p1.X + t * t * p2.X,
                        u * u * p0.Y + 2.0 * u * t * p1.Y + t * t * p2.Y));
                }
                AddClippedPolyline(points, transform, paths);
                break;
            }
            case PlotGeometryKind.CubicBezier when segment.Cubic is not null && segment.Vertices.Count >= 2:
            {
                var p0 = new PlotPoint(segment.Vertices[0].X, segment.Vertices[0].Y);
                var p1 = segment.Cubic.Control1;
                var p2 = segment.Cubic.Control2;
                var p3 = new PlotPoint(segment.Vertices[^1].X, segment.Vertices[^1].Y);
                var points = new List<PlotPoint>(49);
                for (var i = 0; i <= 48; ++i)
                {
                    var t = i / 48.0;
                    var u = 1.0 - t;
                    points.Add(new PlotPoint(
                        u * u * u * p0.X + 3.0 * u * u * t * p1.X + 3.0 * u * t * t * p2.X + t * t * t * p3.X,
                        u * u * u * p0.Y + 3.0 * u * u * t * p1.Y + 3.0 * u * t * t * p2.Y + t * t * t * p3.Y));
                }
                AddClippedPolyline(points, transform, paths);
                break;
            }
            case PlotGeometryKind.Ellipse when segment.Ellipse is not null:
            {
                var ellipse = segment.Ellipse;
                var points = new List<PlotPoint>(129);
                for (var i = 0; i <= 128; ++i)
                {
                    var t = 2.0 * Math.PI * i / 128.0;
                    points.Add(new PlotPoint(
                        ellipse.Center.X + ellipse.CosineAxis.X * Math.Cos(t) + ellipse.SineAxis.X * Math.Sin(t),
                        ellipse.Center.Y + ellipse.CosineAxis.Y * Math.Cos(t) + ellipse.SineAxis.Y * Math.Sin(t)));
                }
                AddClippedPolyline(points, transform, paths);
                break;
            }
            case PlotGeometryKind.EllipticArc when segment.EllipticArc is not null:
            {
                var arc = segment.EllipticArc;
                var steps = Math.Clamp((int)Math.Ceiling(Math.Abs(arc.SweepRadians) / (Math.PI / 32.0)), 8, 128);
                var points = new List<PlotPoint>(steps + 1);
                for (var i = 0; i <= steps; ++i)
                {
                    var t = arc.StartRadians + arc.SweepRadians * i / steps;
                    points.Add(new PlotPoint(
                        arc.Center.X + arc.CosineAxis.X * Math.Cos(t) + arc.SineAxis.X * Math.Sin(t),
                        arc.Center.Y + arc.CosineAxis.Y * Math.Cos(t) + arc.SineAxis.Y * Math.Sin(t)));
                }
                AddClippedPolyline(points, transform, paths);
                break;
            }
            default:
                AddClippedPolyline(
                    segment.Vertices.Select(vertex => new PlotPoint(vertex.X, vertex.Y)).ToArray(),
                    transform, paths);
                break;
        }
    }

    private static void FlattenGeometryValue(
        GeometryValue? value,
        ViewTransform transform,
        List<List<Point>> paths)
    {
        switch (value)
        {
            case GeometryPointGeometry point when TryPoint(point.Point, out var p):
                AddClippedPolyline([p], transform, paths);
                break;
            case GeometrySegmentGeometry segment
                when TryPoint(segment.Start, out var a) && TryPoint(segment.End, out var b):
                AddClippedPolyline([a, b], transform, paths);
                break;
            case GeometryLineGeometry line
                when TryPoint(line.First, out var l0) && TryPoint(line.Second, out var l1):
            {
                var points = ClipInfiniteLineToRange(transform.Range, l0, l1);
                if (points is { Length: 2 })
                    AddClippedPolyline(points, transform, paths);
                break;
            }
            case GeometryCircleGeometry circle
                when TryPoint(circle.Center, out var center) && circle.Radius is { } radius
                     && double.IsFinite(radius) && radius > 0.0:
            {
                var circumferenceDip = 2.0 * Math.PI * radius * transform.Scale;
                var steps = Math.Clamp((int)Math.Ceiling(circumferenceDip / 3.0), 64, 1024);
                var points = new List<PlotPoint>(steps + 1);
                for (var i = 0; i <= steps; ++i)
                {
                    var t = 2.0 * Math.PI * i / steps;
                    points.Add(new PlotPoint(
                        center.X + radius * Math.Cos(t),
                        center.Y + radius * Math.Sin(t)));
                }
                AddClippedPolyline(points, transform, paths);
                break;
            }
        }
    }

    private static PlotPoint[]? ClipInfiniteLineToRange(PlotViewRange range, PlotPoint a, PlotPoint b)
    {
        var dx = b.X - a.X;
        var dy = b.Y - a.Y;
        if (dx == 0.0 && dy == 0.0)
            return null;

        var points = new List<PlotPoint>(4);
        void Add(double t)
        {
            var p = new PlotPoint(a.X + dx * t, a.Y + dy * t);
            if (!double.IsFinite(p.X) || !double.IsFinite(p.Y)
                || p.X < range.XMinimum - 1e-10 || p.X > range.XMaximum + 1e-10
                || p.Y < range.YMinimum - 1e-10 || p.Y > range.YMaximum + 1e-10)
                return;
            if (points.Any(existing => Math.Abs(existing.X - p.X) <= 1e-10 * Math.Max(1.0, Math.Abs(p.X))
                && Math.Abs(existing.Y - p.Y) <= 1e-10 * Math.Max(1.0, Math.Abs(p.Y))))
                return;
            points.Add(p);
        }
        if (dx != 0.0)
        {
            Add((range.XMinimum - a.X) / dx);
            Add((range.XMaximum - a.X) / dx);
        }
        if (dy != 0.0)
        {
            Add((range.YMinimum - a.Y) / dy);
            Add((range.YMaximum - a.Y) / dy);
        }
        return points.Count >= 2 ? [points[0], points[1]] : null;
    }


    private static bool TryAddIntersectionCandidate(
        List<Point> candidates,
        Point hit,
        Rect plotRect,
        double duplicateToleranceDip,
        int maximumCandidates)
    {
        if (!double.IsFinite(hit.X) || !double.IsFinite(hit.Y) || !plotRect.Contains(hit))
            return false;
        if (candidates.Any(existing => (existing - hit).Length <= duplicateToleranceDip))
            return false;
        if (candidates.Count >= maximumCandidates)
            return false;
        candidates.Add(hit);
        return true;
    }

    private static bool TryIntersectScreenSegments(Point a0, Point a1, Point b0, Point b1, out Point hit)
    {
        hit = default;
        var r = a1 - a0;
        var s = b1 - b0;
        var denominator = Cross(r, s);
        var qp = b0 - a0;
        const double epsilon = 1e-9;
        if (Math.Abs(denominator) <= epsilon)
            return false;
        var t = Cross(qp, s) / denominator;
        var u = Cross(qp, r) / denominator;
        if (t < -epsilon || t > 1.0 + epsilon || u < -epsilon || u > 1.0 + epsilon)
            return false;
        hit = a0 + r * t;
        return double.IsFinite(hit.X) && double.IsFinite(hit.Y);
    }

    private static double Cross(Vector lhs, Vector rhs) => lhs.X * rhs.Y - lhs.Y * rhs.X;

    private bool TryHitPreviewCandidate(Point screenPoint, out int candidateIndex)
    {
        candidateIndex = -1;
        if (_previewCandidates.Count == 0)
            return false;

        var transform = CreateTransform(_range);
        if (!(transform.Scale > 0.0))
            return false;

        const double tolerance = 9.0;
        var bestDistance = double.PositiveInfinity;
        for (var i = 0; i < _previewCandidates.Count; ++i)
        {
            double distance;
            switch (_previewCandidates[i])
            {
                case GeometryPointGeometry point when TryPoint(point.Point, out var p):
                    distance = (WorldToScreen(transform, p) - screenPoint).Length;
                    break;
                case GeometryLineGeometry line
                    when TryPoint(line.First, out var a) && TryPoint(line.Second, out var b):
                    distance = DistanceToInfiniteLine(
                        screenPoint, WorldToScreen(transform, a), WorldToScreen(transform, b));
                    break;
                case GeometrySegmentGeometry segment
                    when TryPoint(segment.Start, out var s0) && TryPoint(segment.End, out var s1):
                    distance = DistanceToSegment(
                        screenPoint, WorldToScreen(transform, s0), WorldToScreen(transform, s1));
                    break;
                case GeometryCircleGeometry circle
                    when TryPoint(circle.Center, out var center) && circle.Radius is { } radius
                         && double.IsFinite(radius) && radius >= 0.0:
                {
                    var screenCenter = WorldToScreen(transform, center);
                    distance = Math.Abs((screenPoint - screenCenter).Length - radius * transform.Scale);
                    break;
                }
                default:
                    continue;
            }

            if (distance <= tolerance && distance < bestDistance)
            {
                bestDistance = distance;
                candidateIndex = i;
            }
        }
        return candidateIndex >= 0;
    }

    private static double DistanceToInfiniteLine(Point point, Point a, Point b)
    {
        var direction = b - a;
        var length = direction.Length;
        if (!(length > 0.0) || !double.IsFinite(length))
            return double.PositiveInfinity;
        return Math.Abs((point.X - a.X) * direction.Y - (point.Y - a.Y) * direction.X) / length;
    }

    private static Point ClosestPointOnSegment(Point point, Point a, Point b)
    {
        var direction = b - a;
        var lengthSquared = direction.X * direction.X + direction.Y * direction.Y;
        if (!(lengthSquared > 0.0) || !double.IsFinite(lengthSquared))
            return a;
        var offset = point - a;
        var t = Math.Clamp(
            (offset.X * direction.X + offset.Y * direction.Y) / lengthSquared,
            0.0, 1.0);
        return a + direction * t;
    }

    private static double DistanceToSegment(Point point, Point a, Point b) =>
        (point - ClosestPointOnSegment(point, a, b)).Length;

    private static void DrawClippedLineSegment(
        DrawingContext dc,
        ViewTransform transform,
        PlotPoint a,
        PlotPoint b,
        Pen pen)
    {
        if (!TryClipSegment(transform.Range, a, b, out var clippedA, out var clippedB))
            return;
        dc.DrawLine(pen, WorldToScreen(transform, clippedA), WorldToScreen(transform, clippedB));
    }

    private static void DrawInfiniteLine(
        DrawingContext dc, ViewTransform transform, PlotPoint a, PlotPoint b, Pen pen)
    {
        var dx = b.X - a.X;
        var dy = b.Y - a.Y;
        if (dx == 0.0 && dy == 0.0)
            return;

        var tValues = new List<double>(4);
        if (dx != 0.0)
        {
            tValues.Add((transform.Range.XMinimum - a.X) / dx);
            tValues.Add((transform.Range.XMaximum - a.X) / dx);
        }
        if (dy != 0.0)
        {
            tValues.Add((transform.Range.YMinimum - a.Y) / dy);
            tValues.Add((transform.Range.YMaximum - a.Y) / dy);
        }

        var points = tValues
            .Select(t => new PlotPoint(a.X + dx * t, a.Y + dy * t))
            .Where(p => p.X >= transform.Range.XMinimum - 1e-12
                && p.X <= transform.Range.XMaximum + 1e-12
                && p.Y >= transform.Range.YMinimum - 1e-12
                && p.Y <= transform.Range.YMaximum + 1e-12)
            .Take(2)
            .ToArray();
        if (points.Length == 2)
            dc.DrawLine(pen, WorldToScreen(transform, points[0]), WorldToScreen(transform, points[1]));
    }

    private static bool TryClipSegment(
        PlotViewRange range,
        PlotPoint start,
        PlotPoint end,
        out PlotPoint clippedStart,
        out PlotPoint clippedEnd)
    {
        clippedStart = start;
        clippedEnd = end;
        if (!double.IsFinite(start.X) || !double.IsFinite(start.Y)
            || !double.IsFinite(end.X) || !double.IsFinite(end.Y))
            return false;

        var x0 = start.X;
        var y0 = start.Y;
        var x1 = end.X;
        var y1 = end.Y;

        static int OutCode(PlotViewRange r, double x, double y)
        {
            var code = 0;
            if (x < r.XMinimum) code |= 1;
            else if (x > r.XMaximum) code |= 2;
            if (y < r.YMinimum) code |= 4;
            else if (y > r.YMaximum) code |= 8;
            return code;
        }

        for (var iteration = 0; iteration < 12; ++iteration)
        {
            var code0 = OutCode(range, x0, y0);
            var code1 = OutCode(range, x1, y1);
            if ((code0 | code1) == 0)
            {
                clippedStart = new PlotPoint(x0, y0);
                clippedEnd = new PlotPoint(x1, y1);
                return true;
            }
            if ((code0 & code1) != 0)
                return false;

            var code = code0 != 0 ? code0 : code1;
            double x;
            double y;
            if ((code & 8) != 0)
            {
                if (y1 == y0) return false;
                var t = (range.YMaximum - y0) / (y1 - y0);
                x = x0 + (x1 - x0) * t;
                y = range.YMaximum;
            }
            else if ((code & 4) != 0)
            {
                if (y1 == y0) return false;
                var t = (range.YMinimum - y0) / (y1 - y0);
                x = x0 + (x1 - x0) * t;
                y = range.YMinimum;
            }
            else if ((code & 2) != 0)
            {
                if (x1 == x0) return false;
                var t = (range.XMaximum - x0) / (x1 - x0);
                x = range.XMaximum;
                y = y0 + (y1 - y0) * t;
            }
            else
            {
                if (x1 == x0) return false;
                var t = (range.XMinimum - x0) / (x1 - x0);
                x = range.XMinimum;
                y = y0 + (y1 - y0) * t;
            }

            if (!double.IsFinite(x) || !double.IsFinite(y))
                return false;
            if (code == code0)
            {
                x0 = x;
                y0 = y;
            }
            else
            {
                x1 = x;
                y1 = y;
            }
        }
        return false;
    }

    private static void DrawSamplePoints(
        DrawingContext dc,
        ViewTransform transform,
        PlotCurve curve,
        Brush brush)
    {
        // PlotSceneに保持された実sample vertexをそのまま表示する診断用overlay。
        // GeometryのPoint(半径4 DIP)より十分小さくし，通常描画を邪魔しない。
        const double radius = 1.6;
        foreach (var segment in curve.Segments)
        {
            foreach (var vertex in segment.Vertices)
            {
                if (vertex.X < transform.Range.XMinimum || vertex.X > transform.Range.XMaximum
                    || vertex.Y < transform.Range.YMinimum || vertex.Y > transform.Range.YMaximum)
                    continue;
                dc.DrawEllipse(brush, null, WorldToScreen(transform, vertex), radius, radius);
            }
        }
    }

    private void DrawSegment(DrawingContext dc, ViewTransform transform, PlotSegment segment, Pen pen)
    {
        switch (segment.Kind)
        {
            case PlotGeometryKind.QuadraticBezier when segment.Quadratic is not null:
                DrawQuadratic(dc, transform, segment, pen);
                break;
            case PlotGeometryKind.CubicBezier when segment.Cubic is not null:
                DrawCubic(dc, transform, segment, pen);
                break;
            case PlotGeometryKind.Ellipse when segment.Ellipse is not null:
                DrawEllipse(dc, transform, segment.Ellipse, pen);
                break;
            case PlotGeometryKind.EllipticArc when segment.EllipticArc is not null:
                DrawEllipticArc(dc, transform, segment.EllipticArc, pen);
                break;
            default:
                DrawPolyline(dc, transform, segment.Vertices, pen);
                break;
        }

        DrawEndpoint(dc, transform, segment.LowerEndpoint, pen);
        DrawEndpoint(dc, transform, segment.UpperEndpoint, pen);
    }

    private void DrawPolyline(
        DrawingContext dc,
        ViewTransform transform,
        IReadOnlyList<PlotVertex> vertices,
        Pen pen)
    {
        if (vertices.Count == 0)
            return;
        if (vertices.Count == 1)
        {
            var world = new PlotPoint(vertices[0].X, vertices[0].Y);
            if (world.X >= transform.Range.XMinimum && world.X <= transform.Range.XMaximum
                && world.Y >= transform.Range.YMinimum && world.Y <= transform.Range.YMaximum)
            {
                var point = WorldToScreen(transform, world);
                dc.DrawEllipse(pen.Brush, null, point, 2.0, 2.0);
            }
            return;
        }

        var geometry = new StreamGeometry();
        using (var context = geometry.Open())
        {
            var figureOpen = false;
            PlotPoint lastEnd = default;
            for (var i = 1; i < vertices.Count; ++i)
            {
                var start = new PlotPoint(vertices[i - 1].X, vertices[i - 1].Y);
                var end = new PlotPoint(vertices[i].X, vertices[i].Y);
                if (!TryClipSegment(transform.Range, start, end, out var clippedStart, out var clippedEnd))
                {
                    figureOpen = false;
                    continue;
                }

                var continuesFigure = figureOpen
                    && Math.Abs(lastEnd.X - clippedStart.X) <= 1e-12 * Math.Max(1.0, Math.Abs(clippedStart.X))
                    && Math.Abs(lastEnd.Y - clippedStart.Y) <= 1e-12 * Math.Max(1.0, Math.Abs(clippedStart.Y));
                if (!continuesFigure)
                    context.BeginFigure(WorldToScreen(transform, clippedStart), false, false);
                context.LineTo(WorldToScreen(transform, clippedEnd), true, false);
                lastEnd = clippedEnd;
                figureOpen = true;
            }
        }
        geometry.Freeze();
        dc.DrawGeometry(null, pen, geometry);
    }

    private void DrawQuadratic(DrawingContext dc, ViewTransform transform, PlotSegment segment, Pen pen)
    {
        if (segment.Vertices.Count < 2 || segment.Quadratic is null)
        {
            DrawPolyline(dc, transform, segment.Vertices, pen);
            return;
        }

        var geometry = new StreamGeometry();
        using (var context = geometry.Open())
        {
            context.BeginFigure(WorldToScreen(transform, segment.Vertices[0]), false, false);
            context.QuadraticBezierTo(
                WorldToScreen(transform, segment.Quadratic.Control),
                WorldToScreen(transform, segment.Vertices[^1]),
                true,
                false);
        }
        geometry.Freeze();
        dc.DrawGeometry(null, pen, geometry);
    }

    private void DrawCubic(DrawingContext dc, ViewTransform transform, PlotSegment segment, Pen pen)
    {
        if (segment.Vertices.Count < 2 || segment.Cubic is null)
        {
            DrawPolyline(dc, transform, segment.Vertices, pen);
            return;
        }

        var geometry = new StreamGeometry();
        using (var context = geometry.Open())
        {
            context.BeginFigure(WorldToScreen(transform, segment.Vertices[0]), false, false);
            context.BezierTo(
                WorldToScreen(transform, segment.Cubic.Control1),
                WorldToScreen(transform, segment.Cubic.Control2),
                WorldToScreen(transform, segment.Vertices[^1]),
                true,
                false);
        }
        geometry.Freeze();
        dc.DrawGeometry(null, pen, geometry);
    }

    private void DrawEllipse(DrawingContext dc, ViewTransform transform, mmPlot.Model.EllipseGeometry ellipse, Pen pen)
    {
        var center = WorldToScreen(transform, ellipse.Center);
        var cosineAxis = WorldVectorToScreen(transform, ellipse.CosineAxis);
        var sineAxis = WorldVectorToScreen(transform, ellipse.SineAxis);
        var matrix = new Matrix(
            cosineAxis.X, cosineAxis.Y,
            sineAxis.X, sineAxis.Y,
            center.X, center.Y);
        var geometry = new System.Windows.Media.EllipseGeometry(new Point(0, 0), 1.0, 1.0)
        {
            Transform = new MatrixTransform(matrix)
        };
        geometry.Freeze();
        dc.DrawGeometry(null, pen, geometry);
    }

    private void DrawEllipticArc(DrawingContext dc, ViewTransform transform, EllipticArcGeometry arc, Pen pen)
    {
        if (!double.IsFinite(arc.StartRadians) || !double.IsFinite(arc.SweepRadians))
            return;

        var steps = Math.Clamp((int)Math.Ceiling(Math.Abs(arc.SweepRadians) / (Math.PI / 48.0)), 2, 2048);
        var geometry = new StreamGeometry();
        using (var context = geometry.Open())
        {
            for (var i = 0; i <= steps; ++i)
            {
                var t = arc.StartRadians + arc.SweepRadians * i / steps;
                var point = new PlotPoint(
                    arc.Center.X + arc.CosineAxis.X * Math.Cos(t) + arc.SineAxis.X * Math.Sin(t),
                    arc.Center.Y + arc.CosineAxis.Y * Math.Cos(t) + arc.SineAxis.Y * Math.Sin(t));
                var screen = WorldToScreen(transform, point);
                if (i == 0)
                    context.BeginFigure(screen, false, false);
                else
                    context.LineTo(screen, true, false);
            }
        }
        geometry.Freeze();
        dc.DrawGeometry(null, pen, geometry);
    }

    private void DrawEndpoint(DrawingContext dc, ViewTransform transform, EndpointMarker? marker, Pen pen)
    {
        if (marker is null)
            return;
        var point = WorldToScreen(transform, marker.Value.Point);
        const double radius = 3.5;
        var fill = marker.Value.Kind == EndpointMarkerKind.Closed ? pen.Brush : BackgroundBrush;
        dc.DrawEllipse(fill, pen, point, radius, radius);
    }

    private static Point WorldToScreen(ViewTransform transform, PlotVertex point) =>
        WorldToScreen(transform, new PlotPoint(point.X, point.Y));

    private static PlotPoint ScreenToWorld(ViewTransform transform, Point point) =>
        new(
            transform.Range.XMinimum + (point.X - transform.PlotRect.Left) / transform.Scale,
            transform.Range.YMaximum - (point.Y - transform.PlotRect.Top) / transform.Scale);

    private static Point WorldToScreen(ViewTransform transform, PlotPoint point)
    {
        var x = transform.PlotRect.Left + (point.X - transform.Range.XMinimum) * transform.Scale;
        var y = transform.PlotRect.Top + (transform.Range.YMaximum - point.Y) * transform.Scale;
        return new Point(x, y);
    }

    private static Vector WorldVectorToScreen(ViewTransform transform, PlotPoint vector) =>
        new(vector.X * transform.Scale, -vector.Y * transform.Scale);

    private static double NiceStep(double rawStep)
    {
        if (!(rawStep > 0.0) || !double.IsFinite(rawStep))
            return 1.0;
        var power = Math.Pow(10.0, Math.Floor(Math.Log10(rawStep)));
        var normalized = rawStep / power;
        var factor = normalized <= 1.0 ? 1.0 : normalized <= 2.0 ? 2.0 : normalized <= 5.0 ? 5.0 : 10.0;
        return factor * power;
    }

    private static Pen FrozenPen(Brush brush, double thickness)
    {
        var pen = new Pen(brush, thickness);
        pen.Freeze();
        return pen;
    }

    private static Brush FrozenBrush(Color color)
    {
        var brush = new SolidColorBrush(color);
        brush.Freeze();
        return brush;
    }

    private readonly record struct ViewTransform(PlotViewRange Range, Rect PlotRect, double Scale);
}
