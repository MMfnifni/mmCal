using System.Collections.ObjectModel;
using System.ComponentModel;
using System.Numerics;
using System.Runtime.CompilerServices;
using System.Windows.Media;
using mmPlot.Localization;

namespace mmPlot.Model;

public enum DocumentItemKind : byte
{
    Formula = 0,
    Point = 1,
    Segment = 2,
    Line = 3,
    Circle = 4,
    Arc = 5,
    Parametric = 6
}

public abstract class DocumentItem : INotifyPropertyChanged
{
    private bool _isVisible = true;
    private string? _error;
    private uint _colorArgb;
    private SolidColorBrush _colorBrush;

    protected DocumentItem(ulong id, uint colorArgb)
    {
        Id = id;
        _colorArgb = colorArgb;
        _colorBrush = CreateBrush(colorArgb);
    }

    public ulong Id { get; }
    public abstract DocumentItemKind Kind { get; }
    public abstract string Summary { get; }
    public virtual string CommandLabel => Summary;

    public virtual string KindLabel => Kind switch
    {
        DocumentItemKind.Formula => "f(x)",
        DocumentItemKind.Point => LocalizationService.Text("KindPoint"),
        DocumentItemKind.Segment => LocalizationService.Text("KindSegment"),
        DocumentItemKind.Line => LocalizationService.Text("KindLine"),
        DocumentItemKind.Circle => LocalizationService.Text("KindCircle"),
        DocumentItemKind.Arc => LocalizationService.Text("KindArc"),
        DocumentItemKind.Parametric => "p(t)",
        _ => Kind.ToString()
    };

    // WPF objectではなくARGB値を永続化する。ColorBrushは描画用cacheにすぎない。
    public uint ColorArgb
    {
        get => _colorArgb;
        set
        {
            if (_colorArgb == value)
                return;
            _colorArgb = value;
            _colorBrush = CreateBrush(value);
            OnPropertyChanged();
            OnPropertyChanged(nameof(ColorBrush));
        }
    }

    public SolidColorBrush ColorBrush => _colorBrush;

    public bool IsVisible
    {
        get => _isVisible;
        set
        {
            if (_isVisible == value)
                return;
            _isVisible = value;
            OnPropertyChanged();
        }
    }

    public string? Error
    {
        get => _error;
        set
        {
            if (_error == value)
                return;
            _error = value;
            OnPropertyChanged();
            OnPropertyChanged(nameof(HasError));
        }
    }

    public bool HasError => !string.IsNullOrWhiteSpace(Error);

    public event PropertyChangedEventHandler? PropertyChanged;

    protected void OnPropertyChanged([CallerMemberName] string? propertyName = null) =>
        PropertyChanged?.Invoke(this, new PropertyChangedEventArgs(propertyName));

    protected void OnSummaryChanged() => OnPropertyChanged(nameof(Summary));

    private static SolidColorBrush CreateBrush(uint argb)
    {
        var brush = new SolidColorBrush(Color.FromArgb(
            (byte)(argb >> 24),
            (byte)(argb >> 16),
            (byte)(argb >> 8),
            (byte)argb));
        brush.Freeze();
        return brush;
    }
}

public enum ConstructionAxisKind : byte
{
    X = 0,
    Y = 1
}

// documentへ永続化せず，construction operandとしてだけ現れる座標軸primitive。
// Geometry LineをObjectsへ増やさず，平行/直角や接線拘束から直接参照できる。
public sealed class ConstructionAxisReferenceItem : DocumentItem
{
    public ConstructionAxisReferenceItem(ulong id, ConstructionAxisKind axis)
        : base(id, 0xFF666666) => Axis = axis;

    public ConstructionAxisKind Axis { get; }
    public override DocumentItemKind Kind => DocumentItemKind.Line;
    public override string KindLabel => Axis == ConstructionAxisKind.X
        ? LocalizationService.Text("XAxis")
        : LocalizationService.Text("YAxis");
    public override string Summary => Axis == ConstructionAxisKind.X ? "y = 0" : "x = 0";
    public override string CommandLabel => $"{KindLabel} — {Summary}";

    public GeometryLineGeometry AsLineGeometry()
    {
        static GeometryScalar Scalar(string source, double value) => new(source, value);
        var origin = new GeometryPointValue(Scalar("0", 0.0), Scalar("0", 0.0));
        return Axis == ConstructionAxisKind.X
            ? new GeometryLineGeometry(
                origin,
                new GeometryPointValue(Scalar("1", 1.0), Scalar("0", 0.0)))
            : new GeometryLineGeometry(
                origin,
                new GeometryPointValue(Scalar("0", 0.0), Scalar("1", 1.0)));
    }
}

public readonly record struct FormulaPlotCacheKey(
    string Expression,
    string Variable,
    PlotViewRange Range,
    double WidthMm,
    double HeightMm,
    ushort PlotPoints);

public sealed class FormulaDocumentItem : DocumentItem
{
    private string _functionName;
    private string _expression;
    private string _variable;
    private PlotScene? _scene;
    private FormulaPlotCacheKey? _lastPlotKey;

    public FormulaDocumentItem(ulong id, string functionName, string expression, string variable, uint colorArgb)
        : base(id, colorArgb)
    {
        _functionName = functionName;
        _expression = expression;
        _variable = variable;
    }

    public override DocumentItemKind Kind => DocumentItemKind.Formula;
    public override string KindLabel => $"{FunctionName}({Variable})";
    public override string Summary => string.IsNullOrWhiteSpace(Expression)
        ? LocalizationService.Text("SummaryEmpty")
        : Expression;
    public override string CommandLabel => $"{KindLabel} — {Summary}";

    public string FunctionName
    {
        get => _functionName;
        set
        {
            if (_functionName == value)
                return;
            _functionName = value;
            OnPropertyChanged();
            OnPropertyChanged(nameof(KindLabel));
            OnPropertyChanged(nameof(CommandLabel));
        }
    }

    public string Expression
    {
        get => _expression;
        set
        {
            if (_expression == value)
                return;
            _expression = value;
            OnPropertyChanged();
            OnSummaryChanged();
            OnPropertyChanged(nameof(CommandLabel));
        }
    }

    public string Variable
    {
        get => _variable;
        set
        {
            if (_variable == value)
                return;
            _variable = value;
            OnPropertyChanged();
            OnPropertyChanged(nameof(KindLabel));
            OnPropertyChanged(nameof(CommandLabel));
        }
    }

    public FormulaPlotCacheKey? LastPlotKey
    {
        get => _lastPlotKey;
        set => _lastPlotKey = value;
    }

    public void InvalidatePlotCache() => _lastPlotKey = null;

    public PlotScene? Scene
    {
        get => _scene;
        set
        {
            if (ReferenceEquals(_scene, value))
                return;
            _scene = value;
            OnPropertyChanged();
        }
    }
}

public readonly record struct ParametricPlotCacheKey(
    string XExpression,
    string YExpression,
    string Parameter,
    string Lower,
    string Upper,
    PlotViewRange Range,
    double WidthMm,
    double HeightMm,
    ushort PlotPoints);

public sealed class ParametricDocumentItem : DocumentItem
{
    private string _curveName;
    private string _xExpression;
    private string _yExpression;
    private string _parameter;
    private string _lower;
    private string _upper;
    private PlotScene? _scene;
    private ParametricPlotCacheKey? _lastPlotKey;

    public ParametricDocumentItem(
        ulong id,
        string curveName,
        string xExpression,
        string yExpression,
        string parameter,
        string lower,
        string upper,
        uint colorArgb)
        : base(id, colorArgb)
    {
        _curveName = curveName;
        _xExpression = xExpression;
        _yExpression = yExpression;
        _parameter = parameter;
        _lower = lower;
        _upper = upper;
    }

    public override DocumentItemKind Kind => DocumentItemKind.Parametric;
    public override string KindLabel => $"{CurveName}({Parameter})";
    public override string Summary =>
        string.IsNullOrWhiteSpace(XExpression) || string.IsNullOrWhiteSpace(YExpression)
            ? "<empty>"
            : $"{{{XExpression}, {YExpression}}}, {Parameter}={Lower}..{Upper}";
    public override string CommandLabel => $"{KindLabel} — {Summary}";

    public string CurveName
    {
        get => _curveName;
        set
        {
            if (_curveName == value)
                return;
            _curveName = value;
            OnPropertyChanged();
            OnPropertyChanged(nameof(KindLabel));
            OnPropertyChanged(nameof(CommandLabel));
        }
    }

    public string XExpression
    {
        get => _xExpression;
        set
        {
            if (_xExpression == value)
                return;
            _xExpression = value;
            OnPropertyChanged();
            OnSummaryChanged();
            OnPropertyChanged(nameof(CommandLabel));
        }
    }

    public string YExpression
    {
        get => _yExpression;
        set
        {
            if (_yExpression == value)
                return;
            _yExpression = value;
            OnPropertyChanged();
            OnSummaryChanged();
            OnPropertyChanged(nameof(CommandLabel));
        }
    }

    public string Parameter
    {
        get => _parameter;
        set
        {
            if (_parameter == value)
                return;
            _parameter = value;
            OnPropertyChanged();
            OnPropertyChanged(nameof(KindLabel));
            OnSummaryChanged();
            OnPropertyChanged(nameof(CommandLabel));
        }
    }

    public string Lower
    {
        get => _lower;
        set
        {
            if (_lower == value)
                return;
            _lower = value;
            OnPropertyChanged();
            OnSummaryChanged();
            OnPropertyChanged(nameof(CommandLabel));
        }
    }

    public string Upper
    {
        get => _upper;
        set
        {
            if (_upper == value)
                return;
            _upper = value;
            OnPropertyChanged();
            OnSummaryChanged();
            OnPropertyChanged(nameof(CommandLabel));
        }
    }

    public ParametricPlotCacheKey? LastPlotKey
    {
        get => _lastPlotKey;
        set => _lastPlotKey = value;
    }

    public void InvalidatePlotCache() => _lastPlotKey = null;

    public PlotScene? Scene
    {
        get => _scene;
        set
        {
            if (ReferenceEquals(_scene, value))
                return;
            _scene = value;
            OnPropertyChanged();
        }
    }
}

public sealed class GeometryDocumentItem : DocumentItem
{
    private GeometryObjectSnapshot _snapshot;
    private bool _isHoleMarker;

    public GeometryDocumentItem(GeometryObjectSnapshot snapshot, uint colorArgb)
        : base(snapshot.Id, colorArgb) => _snapshot = snapshot;

    public override DocumentItemKind Kind => Snapshot.Kind switch
    {
        GeometryObjectKind.FreePoint or GeometryObjectKind.Midpoint => DocumentItemKind.Point,
        GeometryObjectKind.Segment => DocumentItemKind.Segment,
        GeometryObjectKind.Line => DocumentItemKind.Line,
        GeometryObjectKind.Circle => DocumentItemKind.Circle,
        _ => DocumentItemKind.Point
    };

    // Geometryでは左列をobject名，右列を現在値として表示する。
    // Formulaの「f1(x) | expression」と同じ情報構造に揃える。
    public override string KindLabel => Snapshot.Kind switch
    {
        GeometryObjectKind.FreePoint when IsHoleMarker => $"H{Id}",
        GeometryObjectKind.FreePoint => $"P{Id}",
        GeometryObjectKind.Midpoint => $"M{Id}",
        GeometryObjectKind.Segment => $"S{Id}",
        GeometryObjectKind.Line => $"L{Id}",
        GeometryObjectKind.Circle => $"C{Id}",
        _ => $"G{Id}"
    };

    public override string Summary => Snapshot.Value switch
    {
        GeometryPointGeometry point when IsHoleMarker => LocalizationService.Format(
            "SummaryHole", FormatPoint(point.Point)),
        GeometryPointGeometry point => FormatPoint(point.Point),
        GeometrySegmentGeometry segment => $"{FormatPoint(segment.Start)} – {FormatPoint(segment.End)}",
        GeometryLineGeometry line => LocalizationService.Format(
            "SummaryThrough", FormatPoint(line.First), FormatPoint(line.Second)),
        GeometryCircleGeometry circle => LocalizationService.Format(
            "SummaryCenterRadius", FormatPoint(circle.Center), FormatCircleRadius(circle)),
        _ when Snapshot.Status == GeometryEvaluationStatus.Degenerate => LocalizationService.Text("SummaryDegenerate"),
        _ => LocalizationService.Text("SummaryUnresolved")
    };

    public override string CommandLabel => $"{KindLabel} — {Summary}";

    // 座標はEngineの独立FreePoint。穴という意味と白抜き表示だけDocumentで保持する。
    public bool IsHoleMarker
    {
        get => _isHoleMarker;
        set
        {
            if (_isHoleMarker == value)
                return;
            _isHoleMarker = value;
            OnPropertyChanged();
            OnPropertyChanged(nameof(KindLabel));
            OnSummaryChanged();
            OnPropertyChanged(nameof(CommandLabel));
        }
    }

    private static string FormatPoint(GeometryPointValue point) =>
        $"({FormatScalar(point.X)}, {FormatScalar(point.Y)})";

    private static string FormatScalar(GeometryScalar scalar) =>
        string.IsNullOrWhiteSpace(scalar.ExactSource)
            ? scalar.Approximation?.ToString("G6") ?? "?"
            : scalar.ExactSource;

    private string FormatCircleRadius(GeometryCircleGeometry circle)
    {
        // Center+Radiusではユーザーが入力した半径そのものを優先して表示する。
        // radiusSquaredから逆算すると，半径2がsqrt[4]に見えるなど編集UIと食い違う。
        if (Snapshot.DefinitionKind == GeometryDefinitionKind.CircleCenterRadius
            && !string.IsNullOrWhiteSpace(Snapshot.DefinitionSourceExpression))
            return NormalizeRadiusDisplaySource(Snapshot.DefinitionSourceExpression);
        return FormatRadiusSource(circle.RadiusSquared);
    }

    public static string FormatRadiusSource(GeometryScalar radiusSquared)
    {
        var exact = FormatScalar(radiusSquared);
        if (TryFormatPerfectSquareRational(exact, out var radius))
            return radius;
        return exact is "0" or "1" ? exact : $"sqrt[{exact}]";
    }

    private static string NormalizeRadiusDisplaySource(string source)
    {
        var text = source.Trim();
        if (text.StartsWith("sqrt[", StringComparison.Ordinal)
            && text.EndsWith(']')
            && TryFormatPerfectSquareRational(text[5..^1], out var radius))
            return radius;
        return text;
    }

    private static bool TryFormatPerfectSquareRational(string text, out string radius)
    {
        radius = string.Empty;
        var slash = text.IndexOf('/');
        var numeratorText = slash >= 0 ? text[..slash] : text;
        var denominatorText = slash >= 0 ? text[(slash + 1)..] : "1";
        if (!BigInteger.TryParse(numeratorText, out var numerator)
            || !BigInteger.TryParse(denominatorText, out var denominator)
            || numerator.Sign < 0 || denominator.Sign <= 0)
            return false;

        var numeratorRoot = IntegerSquareRoot(numerator);
        var denominatorRoot = IntegerSquareRoot(denominator);
        if (numeratorRoot * numeratorRoot != numerator
            || denominatorRoot * denominatorRoot != denominator)
            return false;

        radius = denominatorRoot == BigInteger.One
            ? numeratorRoot.ToString()
            : $"{numeratorRoot}/{denominatorRoot}";
        return true;
    }

    private static BigInteger IntegerSquareRoot(BigInteger value)
    {
        if (value <= BigInteger.One)
            return value;

        var bitLength = value.GetBitLength();
        var x = BigInteger.One << (int)((bitLength + 1) / 2);
        while (true)
        {
            var next = (x + value / x) >> 1;
            if (next >= x)
                return x;
            x = next;
        }
    }
    public GeometryObjectSnapshot Snapshot
    {
        get => _snapshot;
        set
        {
            if (ReferenceEquals(_snapshot, value))
                return;
            _snapshot = value;
            OnPropertyChanged();
            OnPropertyChanged(nameof(Kind));
            OnPropertyChanged(nameof(KindLabel));
            OnSummaryChanged();
            OnPropertyChanged(nameof(CommandLabel));
        }
    }
}

public sealed class PlotDocument
{
    private static readonly uint[] DefaultColors =
    [
        0xFF1E88E5, // 青
        0xFF43A047, // 緑
        0xFFFB8C00, // 橙
        0xFF8E24AA, // 紫
        0xFF00897B, // 青緑
        0xFF6D4C41, // 茶
        0xFF3949AB, // 藍
        0xFF7CB342, // 黄緑
        0xFF00ACC1, // シアン
        0xFFF4511E  // 濃橙
    ];

    private ulong _nextObjectId = 1;
    private ulong _nextGapId = 1;
    private int _nextFormulaIndex = 1;
    private int _nextParametricIndex = 1;
    private int _nextColorIndex;

    public ObservableCollection<DocumentItem> Items { get; } = [];

    // 0 は未指定，最大の二つは作図時の X 軸と Y 軸である。
    internal static bool IsObjectId(ulong id) => id > 0 && id < ulong.MaxValue - 1;

    public ulong AllocateObjectId()
    {
        if (IsObjectId(_nextObjectId))
            return _nextObjectId++;

        // 上限直前の ID を含む文書では，予約値へ進む代わりに空き番号を探す。
        while (Items.Any(item => item.Id == _nextGapId))
            ++_nextGapId;
        return _nextGapId++;
    }

    public FormulaDocumentItem AddFormula(string expression, string variable = "x")
    {
        var item = new FormulaDocumentItem(
            AllocateObjectId(),
            AllocateFormulaName(),
            expression,
            variable,
            AllocateColor());
        Items.Add(item);
        return item;
    }

    public ParametricDocumentItem AddParametric(
        string xExpression = "",
        string yExpression = "",
        string parameter = "t",
        string lower = "0",
        string upper = "2Pi")
    {
        var item = new ParametricDocumentItem(
            AllocateObjectId(),
            AllocateParametricName(),
            xExpression,
            yExpression,
            parameter,
            lower,
            upper,
            AllocateColor());
        Items.Add(item);
        return item;
    }

    public bool IsParametricNameAvailable(string name, ParametricDocumentItem? except = null)
    {
        if (string.IsNullOrWhiteSpace(name))
            return false;
        return !Items.OfType<ParametricDocumentItem>()
            .Any(item => !ReferenceEquals(item, except)
                && string.Equals(item.CurveName, name, StringComparison.Ordinal));
    }

    public bool IsFormulaNameAvailable(string name, FormulaDocumentItem? except = null)
    {
        if (string.IsNullOrWhiteSpace(name))
            return false;
        return !Items.OfType<FormulaDocumentItem>()
            .Any(item => !ReferenceEquals(item, except)
                && string.Equals(item.FunctionName, name, StringComparison.Ordinal));
    }

    public GeometryDocumentItem AddGeometry(GeometryObjectSnapshot snapshot)
    {
        if (snapshot.Id >= _nextObjectId)
            _nextObjectId = snapshot.Id + 1;
        var item = new GeometryDocumentItem(snapshot, AllocateColor());
        Items.Add(item);
        return item;
    }

    public void Remove(DocumentItem item) => Items.Remove(item);

    public FormulaDocumentItem AddLoadedFormula(ulong id, string name, string expression, string variable, uint colorArgb, bool visible)
    {
        var item = new FormulaDocumentItem(id, name, expression, variable, colorArgb) { IsVisible = visible };
        Items.Add(item);
        return item;
    }

    public ParametricDocumentItem AddLoadedParametric(ulong id, string name, string xExpression, string yExpression, string parameter, string lower, string upper, uint colorArgb, bool visible)
    {
        var item = new ParametricDocumentItem(id, name, xExpression, yExpression, parameter, lower, upper, colorArgb) { IsVisible = visible };
        Items.Add(item);
        return item;
    }

    public GeometryDocumentItem AddLoadedGeometry(
        GeometryObjectSnapshot snapshot, uint colorArgb, bool visible, bool holeMarker = false)
    {
        var item = new GeometryDocumentItem(snapshot, colorArgb)
        {
            IsVisible = visible,
            IsHoleMarker = holeMarker
        };
        Items.Add(item);
        return item;
    }

    public void Clear() => Items.Clear();

    public void RebuildAllocators()
    {
        _nextObjectId = Items.Count == 0 ? 1 : Items.Max(item => item.Id) + 1;
        _nextGapId = 1;
        _nextFormulaIndex = NextNameIndex(Items.OfType<FormulaDocumentItem>().Select(item => item.FunctionName), 'f');
        _nextParametricIndex = NextNameIndex(Items.OfType<ParametricDocumentItem>().Select(item => item.CurveName), 'p');
        _nextColorIndex = Items.Count;
    }

    private static int NextNameIndex(IEnumerable<string> names, char prefix)
    {
        var maximum = 0;
        foreach (var name in names)
            if (name.Length > 1 && name[0] == prefix && int.TryParse(name.AsSpan(1), out var value))
                maximum = Math.Max(maximum, value);
        return maximum + 1;
    }

    public IEnumerable<FormulaDocumentItem> VisibleFormulas() =>
        Items.OfType<FormulaDocumentItem>().Where(item => item.IsVisible);

    public IEnumerable<ParametricDocumentItem> VisibleParametrics() =>
        Items.OfType<ParametricDocumentItem>().Where(item => item.IsVisible);

    public IEnumerable<DocumentItem> VisiblePlotItems() =>
        Items.Where(item => item.IsVisible && item is FormulaDocumentItem or ParametricDocumentItem);

    private string AllocateFormulaName()
    {
        while (true)
        {
            var candidate = $"f{_nextFormulaIndex++}";
            if (IsFormulaNameAvailable(candidate))
                return candidate;
        }
    }

    private string AllocateParametricName()
    {
        while (true)
        {
            var candidate = $"p{_nextParametricIndex++}";
            if (IsParametricNameAvailable(candidate))
                return candidate;
        }
    }

    private uint AllocateColor()
    {
        var color = DefaultColors[_nextColorIndex % DefaultColors.Length];
        ++_nextColorIndex;
        return color;
    }
}
