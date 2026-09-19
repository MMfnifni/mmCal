using System.Windows;
using System.Windows.Input;
using System.Windows.Media;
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
    private static readonly Pen GridPen = FrozenPen(Brushes.Gainsboro, 1.0);
    private static readonly Pen AxisPen = FrozenPen(Brushes.Gray, 1.25);
    private static readonly Brush BackgroundBrush = Brushes.White;

    private IReadOnlyList<DocumentItem> _plotItems = Array.Empty<DocumentItem>();
    private IReadOnlyList<GeometryDocumentItem> _geometryItems = Array.Empty<GeometryDocumentItem>();
    private IReadOnlyList<DocumentItem> _displayItems = Array.Empty<DocumentItem>();
    private PlotViewRange _range = new(-10.0, 10.0, -5.0, 5.0);
    private bool _isPanning;
    private bool _middlePressPending;
    private MouseButton _panButton;
    private Point _panStartPoint;
    private PlotViewRange _panStartRange;
    private IReadOnlyList<GeometryValue> _previewCandidates = Array.Empty<GeometryValue>();
    private IReadOnlyList<ConstructionAxisReferenceItem> _constructionAxisReferences = Array.Empty<ConstructionAxisReferenceItem>();
    private int _selectedPreviewCandidateIndex = -1;
    private bool _showSamplePoints;

    public event EventHandler<PlotViewRangeChangedEventArgs>? UserRangeChanged;
    public event EventHandler<PlotWorldClickEventArgs>? WorldClicked;
    public event EventHandler? MiddleClickConfirmed;
    public event EventHandler<PlotCandidateClickEventArgs>? CandidateClicked;
    public event EventHandler<PlotObjectClickEventArgs>? ObjectClicked;

    public PlotToolMode ToolMode { get; set; } = PlotToolMode.Pointer;
    public bool CommandPreviewActive { get; set; }
    public bool AxisPickingEnabled { get; set; }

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
    }

    public void CancelInteraction()
    {
        _middlePressPending = false;
        _isPanning = false;
        if (IsMouseCaptured)
            ReleaseMouseCapture();
        Cursor = ToolMode == PlotToolMode.Pointer ? null : Cursors.Cross;
    }

    protected override void OnMouseDown(MouseButtonEventArgs e)
    {
        base.OnMouseDown(e);

        var middlePan = e.ChangedButton == MouseButton.Middle;
        var shiftLeftPan = e.ChangedButton == MouseButton.Left
            && (Keyboard.Modifiers & ModifierKeys.Shift) != 0;
        if (middlePan)
        {
            Focus();
            _middlePressPending = true;
            _panButton = MouseButton.Middle;
            _panStartPoint = e.GetPosition(this);
            _panStartRange = _range;
            CaptureMouse();
            e.Handled = true;
            return;
        }

        if (!shiftLeftPan)
        {
            if (e.ChangedButton == MouseButton.Left && CommandPreviewActive
                && TryHitPreviewCandidate(e.GetPosition(this), out var candidateIndex))
            {
                CandidateClicked?.Invoke(this, new PlotCandidateClickEventArgs(candidateIndex));
                e.Handled = true;
            }
            else if (e.ChangedButton == MouseButton.Left && CommandPreviewActive
                && TryHitDocumentItem(e.GetPosition(this), out var objectId))
            {
                ObjectClicked?.Invoke(this, new PlotObjectClickEventArgs(objectId));
                e.Handled = true;
            }
            else if (e.ChangedButton == MouseButton.Left && ToolMode != PlotToolMode.Pointer)
            {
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
            return;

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
        _middlePressPending = false;
        if (_isPanning)
            EndPan(releaseCapture: false);
    }

    protected override void OnMouseWheel(MouseWheelEventArgs e)
    {
        base.OnMouseWheel(e);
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

    private void EndPan(bool releaseCapture = true)
    {
        if (!_isPanning)
            return;

        _isPanning = false;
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

        foreach (var item in _displayItems)
        {
            if (item is GeometryDocumentItem geometry)
            {
                DrawGeometryObject(drawingContext, transform, geometry);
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

        DrawPreviewCandidates(drawingContext, transform);

        drawingContext.Pop();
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
        var step = NiceStep(80.0 / transform.Scale);
        DrawVerticalGrid(dc, transform, step);
        DrawHorizontalGrid(dc, transform, step);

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

    private void DrawVerticalGrid(DrawingContext dc, ViewTransform transform, double step)
    {
        var first = Math.Ceiling(transform.Range.XMinimum / step) * step;
        for (var x = first; x <= transform.Range.XMaximum + step * 1e-9; x += step)
        {
            if (Math.Abs(x) <= step * 1e-12)
                continue;
            var screenX = WorldToScreen(transform, new PlotPoint(x, 0.0)).X;
            dc.DrawLine(GridPen,
                new Point(screenX, transform.PlotRect.Top),
                new Point(screenX, transform.PlotRect.Bottom));
        }
    }

    private void DrawHorizontalGrid(DrawingContext dc, ViewTransform transform, double step)
    {
        var first = Math.Ceiling(transform.Range.YMinimum / step) * step;
        for (var y = first; y <= transform.Range.YMaximum + step * 1e-9; y += step)
        {
            if (Math.Abs(y) <= step * 1e-12)
                continue;
            var screenY = WorldToScreen(transform, new PlotPoint(0.0, y)).Y;
            dc.DrawLine(GridPen,
                new Point(transform.PlotRect.Left, screenY),
                new Point(transform.PlotRect.Right, screenY));
        }
    }

    private void DrawGeometryObject(DrawingContext dc, ViewTransform transform, GeometryDocumentItem item)
    {
        if (!item.IsVisible || item.Snapshot.Status != GeometryEvaluationStatus.Defined)
            return;

        var pen = FrozenPen(item.ColorBrush, 1.75);
        switch (item.Snapshot.Value)
        {
            case GeometryPointGeometry point when TryPoint(point.Point, out var p):
                var screen = WorldToScreen(transform, p);
                dc.DrawEllipse(item.ColorBrush, null, screen, 4.0, 4.0);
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

    private void DrawPreviewCandidates(DrawingContext dc, ViewTransform transform)
    {
        if (!CommandPreviewActive || _previewCandidates.Count == 0)
            return;

        for (var i = 0; i < _previewCandidates.Count; ++i)
        {
            var selected = i == _selectedPreviewCandidateIndex;
            var brush = selected ? SystemColors.HighlightBrush : Brushes.DimGray;
            var pen = new Pen(brush, selected ? 2.6 : 1.4)
            {
                DashStyle = selected ? DashStyles.Solid : DashStyles.Dash
            };
            pen.Freeze();

            switch (_previewCandidates[i])
            {
                case GeometryPointGeometry point when TryPoint(point.Point, out var p):
                {
                    var screen = WorldToScreen(transform, p);
                    var radius = selected ? 6.5 : 5.0;
                    dc.DrawEllipse(selected ? brush : BackgroundBrush, pen, screen, radius, radius);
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

    private bool TryHitDocumentItem(Point screenPoint, out ulong objectId)
    {
        objectId = 0;
        var transform = CreateTransform(_range);
        if (!(transform.Scale > 0.0))
            return false;

        const double tolerance = 9.0;
        var bestDistance = double.PositiveInfinity;
        // Objectsの表示順序をz-orderとして扱うため，上に描かれる項目からhit testする。
        // ParametricはまだGeometryQuery operandへ接続していないため，construction中の
        // viewport pickupからは除外し，下にある選択可能objectを奪わないようにする。
        foreach (var item in _displayItems.Reverse()
                     .Where(item => item is GeometryDocumentItem or FormulaDocumentItem))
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
        if (AxisPickingEnabled)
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

    private readonly record struct ViewTransform(PlotViewRange Range, Rect PlotRect, double Scale);
}
