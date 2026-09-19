using System.Windows;
using mmPlot.Diagnostics;
using mmPlot.Localization;

namespace mmPlot;

public partial class SystemLogWindow : Window
{
    private readonly SessionEventLog _log;

    internal SystemLogWindow(SessionEventLog log)
    {
        InitializeComponent();
        _log = log;
        RefreshLocalizedText();
        LogTextBox.Text = log.Snapshot();
        LogTextBox.CaretIndex = LogTextBox.Text.Length;
        LogTextBox.ScrollToEnd();
        _log.TextAppended += Log_TextAppended;
        LocalizationService.LanguageChanged += LocalizationService_LanguageChanged;
        Closed += (_, _) =>
        {
            _log.TextAppended -= Log_TextAppended;
            LocalizationService.LanguageChanged -= LocalizationService_LanguageChanged;
        };
    }

    private void LocalizationService_LanguageChanged(object? sender, EventArgs e) => RefreshLocalizedText();

    private void RefreshLocalizedText()
    {
        LogPathText.Text = LocalizationService.Format("SessionLogPath", _log.LogFilePath);
    }

    private void Log_TextAppended(string text)
    {
        if (!Dispatcher.CheckAccess())
        {
            _ = Dispatcher.InvokeAsync(() => Log_TextAppended(text));
            return;
        }

        LogTextBox.AppendText(text);
        LogTextBox.CaretIndex = LogTextBox.Text.Length;
        LogTextBox.ScrollToEnd();
    }

    private void CopyAllButton_Click(object sender, RoutedEventArgs e)
    {
        var text = LogTextBox.Text;
        if (text.Length != 0)
            Clipboard.SetText(text);
    }

    private void CloseButton_Click(object sender, RoutedEventArgs e) => Close();
}
