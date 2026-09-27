using System.Windows;
using System.Windows.Controls;
using System.Windows.Input;

namespace mmPlot;

public partial class DocumentSelectionDialog : Window
{
    public DocumentSelectionDialog(
        string title,
        string instruction,
        string okText,
        string cancelText,
        IReadOnlyList<string> entries,
        bool allowMultiple,
        int selectedIndex = -1)
    {
        InitializeComponent();
        Title = title;
        InstructionText.Text = instruction;
        OkButton.Content = okText;
        CancelButton.Content = cancelText;
        DocumentList.SelectionMode = allowMultiple ? SelectionMode.Extended : SelectionMode.Single;
        DocumentList.ItemsSource = entries;
        if (selectedIndex >= 0 && selectedIndex < entries.Count)
            DocumentList.SelectedIndex = selectedIndex;
        DocumentList.Focus();
    }

    public IReadOnlyList<int> SelectedIndices => DocumentList.SelectedItems
        .Cast<object>()
        .Select(item => DocumentList.Items.IndexOf(item))
        .Where(index => index >= 0)
        .ToArray();

    private void OkButton_Click(object sender, RoutedEventArgs e)
    {
        if (DocumentList.SelectedItems.Count == 0)
            return;
        DialogResult = true;
    }

    private void DocumentList_MouseDoubleClick(object sender, MouseButtonEventArgs e)
    {
        if (DocumentList.SelectionMode == SelectionMode.Single && DocumentList.SelectedItem is not null)
            DialogResult = true;
    }
}
