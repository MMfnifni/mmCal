using System.Globalization;
using System.Windows;
using System.Windows.Controls;
using mmPlot.Engine;
using mmPlot.Model;
using mmPlot.Localization;

namespace mmPlot;

internal sealed record ExportGraphicsDialogSettings(
    GraphicsExportFormat Format,
    double WidthMm,
    double HeightMm,
    ushort PlotPoints,
    bool ShowGrid,
    bool ShowAxes,
    double Dpi,
    byte Antialiasing,
    GraphicsExportBackground Background,
    bool BlackOnWhite);

public partial class ExportGraphicsDialog : Window
{
    private readonly PlotViewRange _range;
    private bool _initialized;

    internal ExportGraphicsDialog(PlotViewRange range, ushort plotPoints)
    {
        _range = range;
        InitializeComponent();
        ExportPlotPointsSlider.Value = Math.Clamp((int)plotPoints, 50, 1000);
        ExportPlotPointsValueText.Text = $"{CurrentPlotPoints}%";
        _initialized = true;
        UpdateHeight();
        UpdateRasterVisibility();
        UpdatePixelSize();
    }

    private ushort CurrentPlotPoints => (ushort)Math.Clamp(
        (int)Math.Round(ExportPlotPointsSlider.Value / 50.0) * 50, 50, 1000);

    internal ExportGraphicsDialogSettings? Settings { get; private set; }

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
        ValidationText.Text = string.Empty;
        if (!_range.IsValid
            || !double.TryParse(WidthBox.Text, NumberStyles.Float, CultureInfo.InvariantCulture, out var width)
            || !(width > 0.0) || !double.IsFinite(width))
        {
            HeightBox.Text = "—";
            return;
        }
        var height = width * _range.YSpan / _range.XSpan;
        HeightBox.Text = height.ToString("0.###", CultureInfo.InvariantCulture);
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
        if (!double.TryParse(WidthBox.Text, NumberStyles.Float, CultureInfo.InvariantCulture, out var width)
            || !double.TryParse(HeightBox.Text, NumberStyles.Float, CultureInfo.InvariantCulture, out var height)
            || !double.TryParse(DpiBox.Text, NumberStyles.Float, CultureInfo.InvariantCulture, out var dpi)
            || !(width > 0.0) || !(height > 0.0) || !(dpi > 0.0)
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
        if (!double.TryParse(WidthBox.Text, NumberStyles.Float, CultureInfo.InvariantCulture, out var width)
            || !(width > 0.0) || !double.IsFinite(width) || width > 5000.0)
        {
            ValidationText.Text = LocalizationService.Text("WidthValidation");
            return;
        }
        var height = width * _range.YSpan / _range.XSpan;
        if (!(height > 0.0) || !double.IsFinite(height) || height > 5000.0)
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
            if (!double.TryParse(DpiBox.Text, NumberStyles.Float, CultureInfo.InvariantCulture, out dpi)
                || !(dpi > 0.0) || !double.IsFinite(dpi) || dpi > 9600.0)
            {
                ValidationText.Text = LocalizationService.Text("DpiValidation");
                return;
            }
            var antialiasTag = (AntialiasCombo.SelectedItem as ComboBoxItem)?.Tag?.ToString();
            antialias = antialiasTag switch { "1" => (byte)1, "4" => (byte)4, _ => (byte)2 };
        }

        Settings = new ExportGraphicsDialogSettings(
            format, width, height, CurrentPlotPoints,
            GridCheck.IsChecked == true,
            AxesCheck.IsChecked == true,
            dpi, antialias, background,
            BlackOnWhiteCheck.IsChecked == true);
        DialogResult = true;
    }
}
