using System.Globalization;
using System.Windows;
using System.Windows.Controls;
using System.Windows.Media;
using mmPlot.Localization;

namespace mmPlot;

public partial class ColorPickerDialog : Window
{
    private uint _selectedArgb;

    public ColorPickerDialog(uint initialArgb)
    {
        InitializeComponent();
        SelectedArgb = initialArgb;
        HexBox.Text = FormatArgb(initialArgb);
        HexBox.SelectAll();
        HexBox.Focus();
    }

    public uint SelectedArgb
    {
        get => _selectedArgb;
        private set
        {
            _selectedArgb = value;
            if (PreviewBorder is not null)
                PreviewBorder.Background = CreateBrush(value);
        }
    }

    private void PaletteButton_Click(object sender, RoutedEventArgs e)
    {
        if (sender is not Button { Tag: string text } || !TryParseArgb(text, out var argb))
            return;
        HexBox.Text = FormatArgb(argb);
        HexBox.SelectAll();
        HexBox.Focus();
    }

    private void HexBox_TextChanged(object sender, TextChangedEventArgs e)
    {
        if (TryParseArgb(HexBox.Text, out var argb))
        {
            SelectedArgb = argb;
            ValidationText.Text = "";
        }
        else
        {
            ValidationText.Text = LocalizationService.Text("ArgbValidation");
        }
    }

    private void OkButton_Click(object sender, RoutedEventArgs e)
    {
        if (!TryParseArgb(HexBox.Text, out var argb))
        {
            ValidationText.Text = LocalizationService.Text("ArgbValidation");
            HexBox.Focus();
            HexBox.SelectAll();
            return;
        }
        SelectedArgb = argb;
        DialogResult = true;
    }

    private static bool TryParseArgb(string? text, out uint argb)
    {
        argb = 0;
        var value = (text ?? "").Trim();
        if (value.StartsWith('#'))
            value = value[1..];
        if (value.Length == 6)
            value = "FF" + value;
        return value.Length == 8
            && uint.TryParse(value, NumberStyles.HexNumber, CultureInfo.InvariantCulture, out argb);
    }

    private static string FormatArgb(uint argb) => $"#{argb:X8}";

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
