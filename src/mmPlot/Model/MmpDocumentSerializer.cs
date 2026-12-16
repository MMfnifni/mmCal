using System.Globalization;
using System.IO;
using System.Security.Cryptography;
using System.Text.Encodings.Web;
using System.Text.Json;
using System.Text.Json.Serialization;

namespace mmPlot.Model;

public sealed class MmpDocumentData
{
    [JsonRequired]
    public string Format { get; set; } = "mmPlot";
    [JsonRequired]
    public int SchemaVersion { get; set; } = 1;
    public MmpViewData View { get; set; } = new();
    [JsonRequired]
    public List<MmpItemData> Items { get; set; } = [];
}

public sealed class MmpViewData
{
    public double XMin { get; set; } = -5.0;
    public double XMax { get; set; } = 5.0;
    public double YMin { get; set; } = -5.0;
    public double YMax { get; set; } = 5.0;
    public bool ShowGrid { get; set; } = true;
    public bool ShowAxes { get; set; } = true;
}

public sealed class MmpItemData
{
    public string Type { get; set; } = "";
    public ulong Id { get; set; }
    public string Color { get; set; } = "#FF1E88E5";
    public bool Visible { get; set; } = true;
    [JsonIgnore(Condition = JsonIgnoreCondition.WhenWritingDefault)]
    public bool HoleMarker { get; set; }

    public string? Name { get; set; }
    public string? Variable { get; set; }
    public string? Expression { get; set; }

    public string? Parameter { get; set; }
    public string? X { get; set; }
    public string? Y { get; set; }
    public string? Lower { get; set; }
    public string? Upper { get; set; }

    public string? Definition { get; set; }
    public List<ulong>? Dependencies { get; set; }
    public string? Source { get; set; }
    public string? X1 { get; set; }
    public string? Y1 { get; set; }
    public string? X2 { get; set; }
    public string? Y2 { get; set; }
}

public static class MmpDocumentSerializer
{
    public const int CurrentSchemaVersion = 1;

    private static readonly JsonSerializerOptions JsonOptions = new()
    {
        WriteIndented = true,
        AllowDuplicateProperties = false,
        DefaultIgnoreCondition = JsonIgnoreCondition.WhenWritingNull,
        PropertyNamingPolicy = JsonNamingPolicy.CamelCase,
        // .mmpはHTMLへ埋め込むJSONではない。CAS式のx+1などを既定encoderの
        // x\u002B1へ変換せず，入力文字列のまま読める形で保存する。
        Encoder = JavaScriptEncoder.UnsafeRelaxedJsonEscaping
    };

    public static MmpDocumentData Capture(
        PlotDocument document, PlotViewRange range, bool showGrid, bool showAxes)
    {
        var data = CaptureItems(document);
        data.View = new MmpViewData
        {
            XMin = range.XMinimum,
            XMax = range.XMaximum,
            YMin = range.YMinimum,
            YMax = range.YMaximum,
            ShowGrid = showGrid,
            ShowAxes = showAxes
        };
        return data;
    }

    // Undo/Redoではviewportを履歴に含めない。Itemsだけを独立snapshotとして複製する。
    public static MmpDocumentData CaptureItems(PlotDocument document)
    {
        var data = new MmpDocumentData();
        foreach (var item in document.Items)
            data.Items.Add(CaptureItem(item));
        return data;
    }

    public static string Serialize(MmpDocumentData data) => JsonSerializer.Serialize(data, JsonOptions);

    // selectionやviewportを除いたDocument内容の比較用。
    public static string ItemFingerprint(MmpDocumentData data)
    {
        var bytes = JsonSerializer.SerializeToUtf8Bytes(data.Items, JsonOptions);
        return Convert.ToHexString(SHA256.HashData(bytes));
    }

    public static MmpDocumentData Deserialize(string json)
    {
        var data = JsonSerializer.Deserialize<MmpDocumentData>(json, JsonOptions)
            ?? throw new InvalidDataException("The .mmp file is empty or invalid.");
        if (!string.Equals(data.Format, "mmPlot", StringComparison.Ordinal))
            throw new InvalidDataException("This file is not an mmPlot document.");
        if (data.SchemaVersion != CurrentSchemaVersion)
            throw new InvalidDataException(
                $"Unsupported .mmp schema version {data.SchemaVersion}; this build supports version {CurrentSchemaVersion}.");
        if (data.View is null || !ViewRange(data).IsValid)
            throw new InvalidDataException("The .mmp file contains an invalid view range.");
        if (data.Items is null)
            throw new InvalidDataException("The .mmp file has no item list.");

        // 数式と図形は同じ ID 空間を使う。復元後に別の要素を更新・削除しないよう，
        // エンジンに要求を送る前に，前方参照を含む文書全体で照合する。
        var ids = new HashSet<ulong>();
        var points = new HashSet<ulong>();
        foreach (var item in data.Items)
        {
            if (item is null)
                throw new InvalidDataException("The .mmp file contains a null item.");
            if (!PlotDocument.IsObjectId(item.Id) || !ids.Add(item.Id))
                throw new InvalidDataException($"Invalid or duplicate .mmp object ID {item.Id}.");
            if (item.Type == "geometry" && item.Definition is "freePoint" or "midpoint")
                points.Add(item.Id);
        }
        foreach (var item in data.Items)
        {
            if (item.Type != "geometry")
                continue;
            var expected = ParseDefinition(item.Definition) switch
            {
                GeometryDefinitionKind.FreePoint or GeometryDefinitionKind.ExplicitLine => 0,
                GeometryDefinitionKind.CircleCenterRadius => 1,
                _ => 2
            };
            if ((item.Dependencies?.Count ?? 0) != expected ||
                item.Dependencies?.Any(id => id == item.Id || !points.Contains(id)) == true)
                throw new InvalidDataException($"Invalid point references for .mmp object {item.Id}.");
        }
        return data;
    }

    public static PlotViewRange ViewRange(MmpDocumentData data) =>
        new(data.View.XMin, data.View.XMax, data.View.YMin, data.View.YMax);

    public static void RestoreItems(PlotDocument document, MmpDocumentData data)
    {
        document.Clear();
        foreach (var item in data.Items)
        {
            var color = ParseColor(item.Color);
            switch (item.Type)
            {
                case "function":
                    document.AddLoadedFormula(
                        item.Id, item.Name ?? $"f{item.Id}", item.Expression ?? "",
                        item.Variable ?? "x", color, item.Visible);
                    break;
                case "parametric":
                    document.AddLoadedParametric(
                        item.Id, item.Name ?? $"p{item.Id}", item.X ?? "", item.Y ?? "",
                        item.Parameter ?? "t", item.Lower ?? "0", item.Upper ?? "2Pi",
                        color, item.Visible);
                    break;
                case "geometry":
                    document.AddLoadedGeometry(
                        RestoreGeometrySnapshot(item), color, item.Visible, item.HoleMarker);
                    break;
                default:
                    throw new InvalidDataException($"Unknown .mmp item type '{item.Type}'.");
            }
        }
        document.RebuildAllocators();
    }

    private static MmpItemData CaptureItem(DocumentItem item) => item switch
    {
        FormulaDocumentItem formula => new MmpItemData
        {
            Type = "function", Id = formula.Id, Color = FormatColor(formula.ColorArgb),
            Visible = formula.IsVisible, Name = formula.FunctionName, Variable = formula.Variable,
            Expression = formula.Expression
        },
        ParametricDocumentItem parametric => new MmpItemData
        {
            Type = "parametric", Id = parametric.Id, Color = FormatColor(parametric.ColorArgb),
            Visible = parametric.IsVisible, Name = parametric.CurveName, Parameter = parametric.Parameter,
            X = parametric.XExpression, Y = parametric.YExpression,
            Lower = parametric.Lower, Upper = parametric.Upper
        },
        GeometryDocumentItem geometry => CaptureGeometry(geometry),
        _ => throw new InvalidOperationException($"Cannot persist document item {item.GetType().Name}.")
    };

    private static MmpItemData CaptureGeometry(GeometryDocumentItem item)
    {
        var snapshot = item.Snapshot;
        var data = new MmpItemData
        {
            Type = "geometry", Id = item.Id, Color = FormatColor(item.ColorArgb),
            Visible = item.IsVisible, HoleMarker = item.IsHoleMarker,
            Definition = DefinitionName(snapshot.DefinitionKind),
            Dependencies = snapshot.Dependencies.ToList(), Source = snapshot.DefinitionSourceExpression
        };
        if (snapshot.DefinitionKind == GeometryDefinitionKind.FreePoint
            && snapshot.Value is GeometryPointGeometry point)
        {
            data.X1 = point.Point.X.ExactSource;
            data.Y1 = point.Point.Y.ExactSource;
        }
        else if (snapshot.DefinitionKind == GeometryDefinitionKind.ExplicitLine
            && snapshot.Value is GeometryLineGeometry line)
        {
            data.X1 = line.First.X.ExactSource;
            data.Y1 = line.First.Y.ExactSource;
            data.X2 = line.Second.X.ExactSource;
            data.Y2 = line.Second.Y.ExactSource;
        }
        return data;
    }

    private static GeometryObjectSnapshot RestoreGeometrySnapshot(MmpItemData item)
    {
        var definition = ParseDefinition(item.Definition);
        GeometryValue? value = definition switch
        {
            GeometryDefinitionKind.FreePoint => new GeometryPointGeometry(new GeometryPointValue(
                Scalar(item.X1, "free point x"), Scalar(item.Y1, "free point y"))),
            GeometryDefinitionKind.ExplicitLine => new GeometryLineGeometry(
                new GeometryPointValue(Scalar(item.X1, "line x1"), Scalar(item.Y1, "line y1")),
                new GeometryPointValue(Scalar(item.X2, "line x2"), Scalar(item.Y2, "line y2"))),
            _ => null
        };
        return new GeometryObjectSnapshot
        {
            Id = item.Id,
            Kind = GeometryKindForDefinition(definition),
            DefinitionKind = definition,
            Status = GeometryEvaluationStatus.Unresolved,
            Dependencies = item.Dependencies ?? [],
            DefinitionSourceExpression = item.Source,
            Value = value
        };
    }

    private static GeometryScalar Scalar(string? source, string label)
    {
        if (string.IsNullOrWhiteSpace(source))
            throw new InvalidDataException($"The .mmp file is missing {label}.");
        double? approximation = double.TryParse(source, NumberStyles.Float, CultureInfo.InvariantCulture, out var value)
            ? value : null;
        return new GeometryScalar(source, approximation);
    }

    private static GeometryObjectKind GeometryKindForDefinition(GeometryDefinitionKind definition) => definition switch
    {
        GeometryDefinitionKind.FreePoint => GeometryObjectKind.FreePoint,
        GeometryDefinitionKind.Midpoint => GeometryObjectKind.Midpoint,
        GeometryDefinitionKind.SegmentByPoints => GeometryObjectKind.Segment,
        GeometryDefinitionKind.LineByPoints or GeometryDefinitionKind.ExplicitLine => GeometryObjectKind.Line,
        GeometryDefinitionKind.CircleCenterRadius or GeometryDefinitionKind.CircleCenterPoint => GeometryObjectKind.Circle,
        _ => GeometryObjectKind.FreePoint
    };

    private static string DefinitionName(GeometryDefinitionKind definition) => definition switch
    {
        GeometryDefinitionKind.FreePoint => "freePoint",
        GeometryDefinitionKind.Midpoint => "midpoint",
        GeometryDefinitionKind.SegmentByPoints => "segmentByPoints",
        GeometryDefinitionKind.LineByPoints => "lineByPoints",
        GeometryDefinitionKind.ExplicitLine => "explicitLine",
        GeometryDefinitionKind.CircleCenterRadius => "circleCenterRadius",
        GeometryDefinitionKind.CircleCenterPoint => "circleCenterPoint",
        _ => throw new InvalidOperationException($"Unsupported geometry definition {definition}.")
    };

    private static GeometryDefinitionKind ParseDefinition(string? definition) => definition switch
    {
        "freePoint" => GeometryDefinitionKind.FreePoint,
        "midpoint" => GeometryDefinitionKind.Midpoint,
        "segmentByPoints" => GeometryDefinitionKind.SegmentByPoints,
        "lineByPoints" => GeometryDefinitionKind.LineByPoints,
        "explicitLine" => GeometryDefinitionKind.ExplicitLine,
        "circleCenterRadius" => GeometryDefinitionKind.CircleCenterRadius,
        "circleCenterPoint" => GeometryDefinitionKind.CircleCenterPoint,
        _ => throw new InvalidDataException($"Unknown geometry definition '{definition}'.")
    };

    private static string FormatColor(uint argb) => $"#{argb:X8}";

    private static uint ParseColor(string? text)
    {
        if (string.IsNullOrWhiteSpace(text))
            throw new InvalidDataException("The .mmp file contains an empty color.");
        var value = text.StartsWith('#') ? text[1..] : text;
        if (value.Length != 8 || !uint.TryParse(value, NumberStyles.HexNumber, CultureInfo.InvariantCulture, out var argb))
            throw new InvalidDataException($"Invalid ARGB color '{text}'.");
        return argb;
    }
}
