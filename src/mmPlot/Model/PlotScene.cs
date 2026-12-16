namespace mmPlot.Model;

public readonly record struct PlotViewRange(double XMinimum, double XMaximum, double YMinimum, double YMaximum)
{
    public bool IsValid =>
        double.IsFinite(XMinimum) && double.IsFinite(XMaximum)
        && double.IsFinite(YMinimum) && double.IsFinite(YMaximum)
        && XMinimum < XMaximum && YMinimum < YMaximum
        && double.IsFinite(XSpan) && double.IsFinite(YSpan);

    public double XSpan => XMaximum - XMinimum;
    public double YSpan => YMaximum - YMinimum;
}

public readonly record struct PlotPoint(double X, double Y);

public enum PlotGeometryKind : byte
{
    Polyline = 0,
    StraightLine = 1,
    QuadraticBezier = 2,
    CubicBezier = 3,
    Ellipse = 4,
    EllipticArc = 5,
    PiecewiseConstant = 6
}

public enum EndpointMarkerKind : byte
{
    None = 0,
    Open = 1,
    Closed = 2
}

public readonly record struct PlotVertex(double X, double Y, ulong? AnchorId);

public readonly record struct EndpointMarker(EndpointMarkerKind Kind, PlotPoint Point);

public sealed record QuadraticGeometry(PlotPoint Control);

public sealed record CubicGeometry(PlotPoint Control1, PlotPoint Control2);

public sealed record EllipseGeometry(PlotPoint Center, PlotPoint CosineAxis, PlotPoint SineAxis);

public sealed record EllipticArcGeometry(
    PlotPoint Center,
    PlotPoint CosineAxis,
    PlotPoint SineAxis,
    double StartRadians,
    double SweepRadians);

public sealed class PlotSegment
{
    public required PlotGeometryKind Kind { get; init; }
    public required IReadOnlyList<PlotVertex> Vertices { get; init; }
    public QuadraticGeometry? Quadratic { get; init; }
    public CubicGeometry? Cubic { get; init; }
    public EllipseGeometry? Ellipse { get; init; }
    public EllipticArcGeometry? EllipticArc { get; init; }
    public EndpointMarker? LowerEndpoint { get; init; }
    public EndpointMarker? UpperEndpoint { get; init; }
}

public sealed class PlotCurve
{
    public required ulong Id { get; init; }
    public required IReadOnlyList<PlotSegment> Segments { get; init; }
}

public sealed class PlotAnchor
{
    public required ulong Id { get; init; }
    public required uint Kinds { get; init; }
    public required PlotPoint Point { get; init; }
    public required IReadOnlyList<ulong> CurveIds { get; init; }
}

public enum PlotUnresolvedReason : byte
{
    OscillationResolutionLimit = 1
}

public readonly record struct PlotUnresolvedInterval(
    ulong CurveId,
    PlotUnresolvedReason Reason,
    double XMinimum,
    double XMaximum);

public sealed class PlotScene
{
    public required ulong ObjectId { get; init; }
    public required double XMinimum { get; init; }
    public required double XMaximum { get; init; }
    public required double YMinimum { get; init; }
    public required double YMaximum { get; init; }
    public required double ViewportWidthMm { get; init; }
    public required double ViewportHeightMm { get; init; }
    public required IReadOnlyList<PlotCurve> Curves { get; init; }
    public required IReadOnlyList<PlotAnchor> Anchors { get; init; }
    public required IReadOnlyList<PlotUnresolvedInterval> UnresolvedIntervals { get; init; }
}
