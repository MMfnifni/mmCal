namespace mmPlot.Model;

public enum GeometryMutationOperation : byte
{
    Clear = 0,
    AddFreePoint = 1,
    UpdateFreePoint = 2,
    AddMidpoint = 3,
    AddSegment = 4,
    AddLine = 5,
    AddCircleCenterRadius = 6,
    AddCircleCenterPoint = 7,
    EraseCascade = 8,
    UpdateMidpoint = 9,
    UpdateSegment = 10,
    UpdateLine = 11,
    UpdateCircleCenterRadius = 12,
    UpdateCircleCenterPoint = 13,
    AddExplicitLine = 14
}

public enum GeometryQueryOperation : byte
{
    Intersection = 0,
    TangentThroughPoint = 1,
    FormulaIntersection = 2,
    FormulaGeometryIntersection = 3,
    CircleThreeConstraints = 4,
    LinearFunctionConstruction = 5,
    CircleCenterTangent = 6,
    ExplicitLineIntersection = 7,
    FormulaMaximum = 8,
    FormulaMinimum = 9,
    FormulaIsolated = 10,
    FormulaHole = 11,
    FormulaVerticalAsymptote = 12,
    FormulaExtremum = 13,
    FormulaPointAtX = 14,
    FormulaDiscontinuity = 15,
    FormulaAsymptote = 16
}

public enum LinearFunctionConstraintKind : byte
{
    Point = 0,
    Parallel = 1,
    Perpendicular = 2,
    Tangent = 3
}

public enum LineSupportKind : byte
{
    GeometryObject = 0,
    Formula = 1,
    XAxis = 2,
    YAxis = 3
}

public sealed record LineSupportInput(
    LineSupportKind Kind,
    ulong? ObjectId = null,
    string? FormulaSource = null,
    string? Variable = null);

public sealed record LinearFunctionConstraintInput(
    LinearFunctionConstraintKind Kind,
    ulong? PointObjectId = null,
    LineSupportInput? Support = null);

public enum CircleThreeConstraintKind : byte
{
    Point = 0,
    Tangent = 1,
    Radius = 2
}

public sealed record CircleCenterTangentInput(
    ulong CenterPointObjectId,
    LineSupportInput Support);

public sealed record CircleThreeConstraintInput(
    CircleThreeConstraintKind Kind,
    ulong? ObjectId = null,
    string? RadiusSource = null,
    string? FormulaSource = null,
    string? Variable = null,
    GeometryLineGeometry? ExplicitLine = null);

public enum GeometryObjectKind : byte
{
    FreePoint = 0,
    Midpoint = 1,
    Segment = 2,
    Line = 3,
    Circle = 4
}

public enum GeometryDefinitionKind : byte
{
    FreePoint = 0,
    Midpoint = 1,
    SegmentByPoints = 2,
    LineByPoints = 3,
    ExplicitLine = 4,
    CircleCenterRadius = 5,
    CircleCenterPoint = 6
}

public enum GeometryEvaluationStatus : byte
{
    Defined = 0,
    Degenerate = 1,
    Unresolved = 2
}

public enum GeometryValueKind : byte
{
    None = 0,
    Point = 1,
    Segment = 2,
    Line = 3,
    Circle = 4,
    CircleWithRadius = 5
}

public sealed record GeometryScalar(string ExactSource, double? Approximation);

public sealed record GeometryPointValue(GeometryScalar X, GeometryScalar Y);

public abstract record GeometryValue(GeometryValueKind Kind);

public sealed record GeometryPointGeometry(GeometryPointValue Point)
    : GeometryValue(GeometryValueKind.Point);

public sealed record GeometrySegmentGeometry(GeometryPointValue Start, GeometryPointValue End)
    : GeometryValue(GeometryValueKind.Segment);

public sealed record GeometryLineGeometry(GeometryPointValue First, GeometryPointValue Second)
    : GeometryValue(GeometryValueKind.Line);

public sealed record GeometryCircleGeometry(
    GeometryPointValue Center,
    GeometryScalar RadiusSquared,
    GeometryScalar? PositiveRadius = null)
    : GeometryValue(GeometryValueKind.Circle)
{
    public double? Radius => PositiveRadius?.Approximation
        ?? (RadiusSquared.Approximation is { } value && value >= 0.0
            ? Math.Sqrt(value)
            : null);
}

public sealed class GeometryObjectSnapshot
{
    public required ulong Id { get; init; }
    public required GeometryObjectKind Kind { get; init; }
    public required GeometryDefinitionKind DefinitionKind { get; init; }
    public required GeometryEvaluationStatus Status { get; init; }
    public required IReadOnlyList<ulong> Dependencies { get; init; }
    public string? DefinitionSourceExpression { get; init; }
    public GeometryValue? Value { get; init; }
}

public sealed class GeometryMutationResult
{
    public required GeometryMutationOperation Operation { get; init; }
    public required IReadOnlyList<ulong> RemovedObjectIds { get; init; }
    public required IReadOnlyList<GeometryObjectSnapshot> ChangedObjects { get; init; }
}

public sealed class GeometryQueryResult
{
    public required GeometryQueryOperation Operation { get; init; }
    public required IReadOnlyList<GeometryValue> Candidates { get; init; }
    public required GeometryQueryQuality Quality { get; init; }
    public required bool HasDegenerateFamilies { get; init; }
}

public enum GeometryQueryQuality : byte
{
    Exact = 0,
    RefinedNumeric = 1,
    RefinedNumericIncomplete = 2,
    ExactIncomplete = 3
}
