using System.Globalization;
using System.Windows;
using System.Windows.Controls;
using mmPlot.Engine;
using mmPlot.Model;
using mmPlot.Localization;

namespace mmPlot;

internal sealed record ExportGraphicsDialogSettings(
    GraphicsExportFormat Format,
    PlotViewRange Range,
    double WidthMm,
    double HeightMm,
    ushort PlotPoints,
    bool ShowGrid,
    bool ShowAxes,
    bool ShowPoints,
    double Dpi,
    byte Antialiasing,
    GraphicsExportBackground Background,
    bool BlackOnWhite);

internal sealed record ExportGraphicsDialogDraft(
    int FormatIndex,
    bool CustomRange,
    string XMinimum,
    string XMaximum,
    string YMinimum,
    string YMaximum,
    string Width,
    string Height,
    int CanvasModeIndex,
    string Ratio,
    double PlotPoints,
    bool ShowGrid,
    bool ShowAxes,
    bool ShowPoints,
    bool BlackOnWhite,
    bool Transparent,
    string Dpi,
    int AntialiasIndex);

public partial class ExportGraphicsDialog : Window
{
    private readonly PlotViewRange _currentRange;
    private bool _initialized;

    internal ExportGraphicsDialog(
        PlotViewRange currentRange,
        ushort plotPoints,
        ExportGraphicsDialogDraft? draft = null,
        PlotViewRange? selectedRectangle = null)
    {
        _currentRange = currentRange;
        InitializeComponent();
        SetRangeBoxes(currentRange);
        if (draft is not null)
        {
            FormatCombo.SelectedIndex = draft.FormatIndex;
            RangeCustomRadio.IsChecked = draft.CustomRange;
            RangeCurrentRadio.IsChecked = !draft.CustomRange;
            XMinimumBox.Text = draft.XMinimum;
            XMaximumBox.Text = draft.XMaximum;
            YMinimumBox.Text = draft.YMinimum;
            YMaximumBox.Text = draft.YMaximum;
            WidthBox.Text = draft.Width;
            HeightBox.Text = draft.Height;
            CanvasModeCombo.SelectedIndex = draft.CanvasModeIndex;
            RatioBox.Text = draft.Ratio;
            ExportPlotPointsSlider.Value = draft.PlotPoints;
            GridCheck.IsChecked = draft.ShowGrid;
            AxesCheck.IsChecked = draft.ShowAxes;
            PointsCheck.IsChecked = draft.ShowPoints;
            BlackOnWhiteCheck.IsChecked = draft.BlackOnWhite;
            AlphaCheck.IsChecked = draft.Transparent;
            DpiBox.Text = draft.Dpi;
            AntialiasCombo.SelectedIndex = draft.AntialiasIndex;
        }
        else
        {
            ExportPlotPointsSlider.Value = Math.Clamp((int)plotPoints, 50, 1000);
        }
        if (selectedRectangle is { } rectangle)
        {
            RangeCustomRadio.IsChecked = true;
            SetRangeBoxes(rectangle);
        }
        ExportPlotPointsValueText.Text = $"{CurrentPlotPoints}%";
        _initialized = true;
        UpdateRangeInputState();
        UpdateCanvasInputState();
        UpdateHeight();
        UpdateRasterVisibility();
    }

    private ushort CurrentPlotPoints => (ushort)Math.Clamp(
        (int)Math.Round(ExportPlotPointsSlider.Value / 50.0) * 50, 50, 1000);

    internal ExportGraphicsDialogSettings? Settings { get; private set; }
    internal ExportGraphicsDialogDraft? Draft { get; private set; }
    internal bool RectangleSelectionRequested { get; private set; }

    private static string FormatRange(double value) =>
        value.ToString("G17", CultureInfo.InvariantCulture);

    private void SetRangeBoxes(PlotViewRange range)
    {
        XMinimumBox.Text = FormatRange(range.XMinimum);
        XMaximumBox.Text = FormatRange(range.XMaximum);
        YMinimumBox.Text = FormatRange(range.YMinimum);
        YMaximumBox.Text = FormatRange(range.YMaximum);
    }

    private static bool TryReadNumber(string text, out double value) =>
        double.TryParse(text, NumberStyles.Float, CultureInfo.InvariantCulture, out value)
        || double.TryParse(text, NumberStyles.Float, CultureInfo.CurrentCulture, out value);

    private bool TrySelectedRange(out PlotViewRange range)
    {
        if (RangeCurrentRadio.IsChecked == true)
        {
            range = _currentRange;
            return range.IsValid && double.IsFinite(range.XSpan) && double.IsFinite(range.YSpan);
        }
        var xMinimumValid = TryReadNumber(XMinimumBox.Text, out var xMinimum);
        var xMaximumValid = TryReadNumber(XMaximumBox.Text, out var xMaximum);
        var yMinimumValid = TryReadNumber(YMinimumBox.Text, out var yMinimum);
        var yMaximumValid = TryReadNumber(YMaximumBox.Text, out var yMaximum);
        range = new PlotViewRange(xMinimum, xMaximum, yMinimum, yMaximum);
        return xMinimumValid && xMaximumValid && yMinimumValid && yMaximumValid
            && range.IsValid && double.IsFinite(range.XSpan) && double.IsFinite(range.YSpan);
    }

    private bool TryRatio(out double ratio)
    {
        ratio = double.NaN;
        var parts = RatioBox.Text.Replace('：', ':').Split(':');
        if (parts.Length != 2
            || !TryReadNumber(parts[0], out var width)
            || !TryReadNumber(parts[1], out var height)
            || !(width > 0.0) || !(height > 0.0)
            || !double.IsFinite(width) || !double.IsFinite(height))
            return false;
        ratio = height / width;
        return ratio > 0.0 && double.IsFinite(ratio);
    }

    private bool TryCanvasHeight(double width, PlotViewRange range, out double height)
    {
        height = double.NaN;
        switch (CanvasModeCombo.SelectedIndex)
        {
            case 1:
                if (!TryRatio(out var ratio))
                    return false;
                height = width * ratio;
                break;
            case 2:
                return TryReadNumber(HeightBox.Text, out height)
                    && height > 0.0 && double.IsFinite(height);
            default:
                if (!range.IsValid)
                    return false;
                height = width * range.YSpan / range.XSpan;
                break;
        }
        return height > 0.0 && double.IsFinite(height);
    }

    private static bool FitsRasterLimits(
        double widthMm, double heightMm, double dpi, byte antialiasing,
        GraphicsExportFormat format)
    {
        var widthPixels = widthMm * dpi / 25.4;
        var heightPixels = heightMm * dpi / 25.4;
        var maximumDimension = format == GraphicsExportFormat.Webp ? 16384.0 : 32768.0;
        return widthPixels >= 1.0 && heightPixels >= 1.0
            && widthPixels <= maximumDimension && heightPixels <= maximumDimension
            && Math.Round(widthPixels) * Math.Round(heightPixels)
                * antialiasing * antialiasing <= 128.0 * 1024.0 * 1024.0;
    }

    private ExportGraphicsDialogDraft CaptureDraft() => new(
        FormatCombo.SelectedIndex, RangeCustomRadio.IsChecked == true,
        XMinimumBox.Text, XMaximumBox.Text, YMinimumBox.Text, YMaximumBox.Text,
        WidthBox.Text, HeightBox.Text, CanvasModeCombo.SelectedIndex, RatioBox.Text,
        ExportPlotPointsSlider.Value,
        GridCheck.IsChecked == true, AxesCheck.IsChecked == true,
        PointsCheck.IsChecked == true,
        BlackOnWhiteCheck.IsChecked == true, AlphaCheck.IsChecked == true,
        DpiBox.Text, AntialiasCombo.SelectedIndex);

    private void SelectRectangleButton_Click(object sender, RoutedEventArgs e)
    {
        Draft = CaptureDraft();
        RectangleSelectionRequested = true;
        DialogResult = true;
    }

    private void RangeMode_Checked(object sender, RoutedEventArgs e)
    {
        if (_initialized)
        {
            UpdateRangeInputState();
            UpdateHeight();
        }
    }

    private void UpdateRangeInputState() =>
        CustomRangePanel.IsEnabled = RangeCustomRadio.IsChecked == true;

    private void RangeBox_TextChanged(object sender, TextChangedEventArgs e)
    {
        if (_initialized)
            UpdateHeight();
    }

    private void CanvasModeCombo_SelectionChanged(object sender, SelectionChangedEventArgs e)
    {
        if (!_initialized)
            return;
        UpdateCanvasInputState();
        UpdateHeight();
    }

    private void UpdateCanvasInputState()
    {
        HeightBox.IsReadOnly = CanvasModeCombo.SelectedIndex != 2;
        HeightBox.Background = HeightBox.IsReadOnly
            ? System.Windows.Media.Brushes.WhiteSmoke
            : System.Windows.Media.Brushes.White;
        RatioBox.IsEnabled = CanvasModeCombo.SelectedIndex == 1;
    }

    private void RatioBox_TextChanged(object sender, TextChangedEventArgs e)
    {
        if (_initialized)
            UpdateHeight();
    }

    private GraphicsExportFormat SelectedFormat()
    {
        var tag = (FormatCombo.SelectedItem as ComboBoxItem)?.Tag?.ToString();
        return tag switch
        {
            "Eps" => GraphicsExportFormat.Eps,
            "Pdf" => GraphicsExportFormat.Pdf,
            "Png" => GraphicsExportFormat.Png,
            "Webp" => GraphicsExportFormat.Webp,
            _ => GraphicsExportFormat.Svg
        };
    }

    private void FormatCombo_SelectionChanged(object sender, SelectionChangedEventArgs e)
    {
        if (_initialized)
            UpdateRasterVisibility();
    }

    private void UpdateRasterVisibility()
    {
        var format = SelectedFormat();
        RasterGroup.Visibility = format is GraphicsExportFormat.Png or GraphicsExportFormat.Webp
            ? Visibility.Visible
            : Visibility.Collapsed;
        UpdatePixelSize();
    }

    private void WidthBox_TextChanged(object sender, TextChangedEventArgs e)
    {
        if (_initialized)
            UpdateHeight();
    }

    private void UpdateHeight()
    {
        if (CanvasModeCombo.SelectedIndex == 2)
        {
            UpdatePixelSize();
            return;
        }
        if (!TrySelectedRange(out var range)
            || !TryReadNumber(WidthBox.Text, out var width)
            || !(width > 0.0) || !double.IsFinite(width)
            || !TryCanvasHeight(width, range, out var height))
        {
            HeightBox.Text = "—";
            UpdatePixelSize();
            return;
        }
        HeightBox.Text = height.ToString("G17", CultureInfo.InvariantCulture);
        UpdatePixelSize();
    }

    private void HeightBox_TextChanged(object sender, TextChangedEventArgs e)
    {
        if (_initialized)
            UpdatePixelSize();
    }

    private void DpiBox_TextChanged(object sender, TextChangedEventArgs e)
    {
        if (_initialized)
            UpdatePixelSize();
    }

    private void UpdatePixelSize()
    {
        if (!_initialized || PixelSizeText is null)
            return;
        PixelSizeText.Text = string.Empty;
        if (!TrySelectedRange(out var range)
            || !TryReadNumber(WidthBox.Text, out var width)
            || !TryCanvasHeight(width, range, out var height)
            || !TryReadNumber(DpiBox.Text, out var dpi)
            || !(width > 0.0) || width > 5000.0
            || !(height > 0.0) || height > 5000.0
            || !(dpi > 0.0) || dpi > 9600.0
            || !double.IsFinite(width) || !double.IsFinite(height) || !double.IsFinite(dpi))
            return;
        var widthPx = Math.Max(1L, (long)Math.Round(width / 25.4 * dpi));
        var heightPx = Math.Max(1L, (long)Math.Round(height / 25.4 * dpi));
        PixelSizeText.Text = LocalizationService.Format("OutputSize", widthPx, heightPx);
    }

    private void ExportPlotPointsSlider_ValueChanged(object sender, RoutedPropertyChangedEventArgs<double> e)
    {
        if (!_initialized || ExportPlotPointsValueText is null)
            return;
        ExportPlotPointsValueText.Text = $"{CurrentPlotPoints}%";
    }

    private void ExportButton_Click(object sender, RoutedEventArgs e)
    {
        ValidationText.Text = string.Empty;
        if (!TrySelectedRange(out var range))
        {
            ValidationText.Text = LocalizationService.Text("ExportRangeValidation");
            return;
        }
        if (!TryReadNumber(WidthBox.Text, out var width)
            || !(width > 0.0) || !double.IsFinite(width) || width > 5000.0)
        {
            ValidationText.Text = LocalizationService.Text("WidthValidation");
            return;
        }
        if (CanvasModeCombo.SelectedIndex == 1 && !TryRatio(out _))
        {
            ValidationText.Text = LocalizationService.Text("ExportRatioValidation");
            return;
        }
        if (!TryCanvasHeight(width, range, out var height) || height > 5000.0)
        {
            ValidationText.Text = LocalizationService.Text("HeightValidation");
            return;
        }

        var format = SelectedFormat();
        var dpi = 254.0;
        byte antialias = 2;
        var background = AlphaCheck.IsChecked == true
            ? GraphicsExportBackground.Transparent
            : GraphicsExportBackground.White;
        if (format is GraphicsExportFormat.Png or GraphicsExportFormat.Webp)
        {
            if (!TryReadNumber(DpiBox.Text, out dpi)
                || !(dpi > 0.0) || !double.IsFinite(dpi) || dpi > 9600.0)
            {
                ValidationText.Text = LocalizationService.Text("DpiValidation");
                return;
            }
            var antialiasTag = (AntialiasCombo.SelectedItem as ComboBoxItem)?.Tag?.ToString();
            antialias = antialiasTag switch { "1" => (byte)1, "4" => (byte)4, _ => (byte)2 };
            if (!FitsRasterLimits(width, height, dpi, antialias, format))
            {
                ValidationText.Text = LocalizationService.Text("ExportRasterSizeValidation");
                return;
            }
        }

        Settings = new ExportGraphicsDialogSettings(
            format, range, width, height, CurrentPlotPoints,
            GridCheck.IsChecked == true,
            AxesCheck.IsChecked == true,
            PointsCheck.IsChecked == true,
            dpi, antialias, background,
            BlackOnWhiteCheck.IsChecked == true);
        DialogResult = true;
    }
}
