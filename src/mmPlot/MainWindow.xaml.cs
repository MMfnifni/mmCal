using System.Collections.Specialized;
using System.ComponentModel;
using System.Diagnostics;
using System.IO;
using System.Globalization;
using System.Reflection;
using System.Windows;
using System.Windows.Controls;
using System.Windows.Input;
using System.Windows.Media;
using System.Windows.Threading;
using Microsoft.Win32;
using mmPlot.Diagnostics;
using mmPlot.Engine;
using mmPlot.Model;
using mmPlot.View;
using mmPlot.Localization;

namespace mmPlot;

public partial class MainWindow : Window
{
    private enum ConstructionCommandKind
    {
        None,
        Intersection,
        LineThroughTwoPoints,
        LineParallelThroughPoint,
        LinePerpendicularThroughPoint,
        LineTangentThroughPoint,
        LineCommonTangent,
        CircleThreeConstraints
    }

    private readonly SessionEventLog _eventLog;
    private readonly MmCalEngineClient _engine;
    private readonly PlotDocument _document = new();
    private string? _documentPath;
    private bool _documentDirty;
    private bool _suppressDirtyTracking;
    private bool _closingConfirmed;
    private readonly ConstructionAxisReferenceItem _xAxisReference =
        new(ulong.MaxValue - 1, ConstructionAxisKind.X);
    private readonly ConstructionAxisReferenceItem _yAxisReference =
        new(ulong.MaxValue, ConstructionAxisKind.Y);
    private SystemLogWindow? _systemLogWindow;
    private CancellationTokenSource? _plotCancellation;
    private CancellationTokenSource? _commandQueryCancellation;
    private DocumentItem? _editingItem;
    private bool _suppressSelectionChanged;
    private string _engineInfoText = "Engine not connected";
    private PlotToolMode _toolMode = PlotToolMode.Pointer;
    private ulong? _pendingConstructionPointId;
    private ConstructionCommandKind _constructionCommand;
    private IReadOnlyList<GeometryValue> _commandCandidates = Array.Empty<GeometryValue>();
    private int _commandCandidateIndex = -1;
    private int _commandQueryGeneration;
    private bool _loadingCommandOperands;
    private bool _loadingThreeConstraintControls;
    private bool _committingCommand;
    private int _commandNextOperandIndex;
    private int _threeConstraintNextSlot;
    private bool _loadingCircleEditor;
    private bool _loadingCircleRadiusCenterPicker;
    private bool _plotBusy;
    private bool _engineRestarting;
    private readonly Dictionary<string, string> _successfulFormulaGroupSignatures = new(StringComparer.Ordinal);
    private ulong? _pendingCircleRadiusCenterId;
    private readonly DispatcherTimer _viewReplotTimer = new()
    {
        Interval = TimeSpan.FromMilliseconds(500)
    };

    private bool AutoReplotEnabled => AutoReplotToggle.IsChecked == true;
    private ushort CurrentPlotPoints => (ushort)Math.Clamp(
        (int)Math.Round(PlotPointsSlider.Value / 50.0) * 50, 50, 1000);

    private static string L(string key) => LocalizationService.Text(key);
    private static string LF(string key, params object?[] args) => LocalizationService.Format(key, args);

    public MainWindow()
    {
        _eventLog = new SessionEventLog();
        _engine = new MmCalEngineClient(_eventLog);
        InitializeComponent();
        UpdateLanguageMenuChecks();
        ObjectList.ItemsSource = _document.Items;
        _document.Items.CollectionChanged += DocumentItems_CollectionChanged;
        UpdateWindowTitle();
        _engine.Diagnostic += message => Dispatcher.InvokeAsync(() => StatusText.Text = message);
        PlotView.UserRangeChanged += PlotView_UserRangeChanged;
        PlotView.WorldClicked += PlotView_WorldClicked;
        PlotView.MiddleClickConfirmed += PlotView_MiddleClickConfirmed;
        PlotView.CandidateClicked += PlotView_CandidateClicked;
        PlotView.ObjectClicked += PlotView_ObjectClicked;
        PlotView.ConstructionAxisReferences = [_xAxisReference, _yAxisReference];
        _viewReplotTimer.Tick += ViewReplotTimer_Tick;
    }

    private void LanguageMenuItem_Click(object sender, RoutedEventArgs e)
    {
        if (sender is not MenuItem { Tag: string tag })
            return;

        var preference = tag switch
        {
            "en" => UiLanguagePreference.English,
            "ja" => UiLanguagePreference.Japanese,
            _ => UiLanguagePreference.Automatic
        };
        LocalizationService.SetPreference(preference);
        UpdateLanguageMenuChecks();

        // KindLabel/Summaryはgetterでlocalization resourceを引くため，
        // ItemsControlだけ明示的に再評価する。Documentそのものは変更しない。
        ObjectList.Items.Refresh();
        CommandFirstBox.Items.Refresh();
        CommandSecondBox.Items.Refresh();
        CircleCenterBox.Items.Refresh();
        CirclePointBox.Items.Refresh();
        NewCircleCenterBox.Items.Refresh();
        UpdateWindowTitle();
        UpdateSelectionState();
        ApplyConstructionCommandLocalization();
        StatusText.Text = L("LanguageChanged");
    }

    private void UpdateLanguageMenuChecks()
    {
        if (LanguageAutomaticMenuItem is null)
            return;
        LanguageAutomaticMenuItem.IsChecked = LocalizationService.Preference == UiLanguagePreference.Automatic;
        LanguageEnglishMenuItem.IsChecked = LocalizationService.Preference == UiLanguagePreference.English;
        LanguageJapaneseMenuItem.IsChecked = LocalizationService.Preference == UiLanguagePreference.Japanese;
    }

    private void ApplyConstructionCommandLocalization()
    {
        switch (_constructionCommand)
        {
            case ConstructionCommandKind.Intersection:
                CommandTitleText.Text = L("CommandIntersectionTitle");
                CommandInstructionText.Text = L("CommandIntersectionInstruction");
                CommandFirstLabel.Text = L("CommandObject1");
                CommandSecondLabel.Text = L("CommandObject2");
                break;
            case ConstructionCommandKind.LineThroughTwoPoints:
                CommandTitleText.Text = L("CommandLineTwoPointsTitle");
                CommandInstructionText.Text = L("CommandLineTwoPointsInstruction");
                CommandFirstLabel.Text = L("CommandPoint1");
                CommandSecondLabel.Text = L("CommandPoint2");
                break;
            case ConstructionCommandKind.LineParallelThroughPoint:
                CommandTitleText.Text = L("CommandLineParallelTitle");
                CommandInstructionText.Text = L("CommandLineParallelInstruction");
                CommandFirstLabel.Text = L("Point");
                CommandSecondLabel.Text = L("CommandParallelTo");
                break;
            case ConstructionCommandKind.LinePerpendicularThroughPoint:
                CommandTitleText.Text = L("CommandLinePerpendicularTitle");
                CommandInstructionText.Text = L("CommandLinePerpendicularInstruction");
                CommandFirstLabel.Text = L("Point");
                CommandSecondLabel.Text = L("CommandPerpendicularTo");
                break;
            case ConstructionCommandKind.LineTangentThroughPoint:
                CommandTitleText.Text = L("CommandLineTangentTitle");
                CommandInstructionText.Text = L("CommandLineTangentInstruction");
                CommandFirstLabel.Text = L("Point");
                CommandSecondLabel.Text = L("CommandTangentTo");
                break;
            case ConstructionCommandKind.LineCommonTangent:
                CommandTitleText.Text = L("CommandCommonTangentTitle");
                CommandInstructionText.Text = L("CommandCommonTangentInstruction");
                CommandFirstLabel.Text = L("CommandTangentTo1");
                CommandSecondLabel.Text = L("CommandTangentTo2");
                break;
            case ConstructionCommandKind.CircleThreeConstraints:
                CommandTitleText.Text = L("CommandCircleThreeTitle");
                CommandInstructionText.Text = L("CommandCircleThreeInstruction");
                break;
        }
    }

    private async void Window_Loaded(object sender, RoutedEventArgs e)
    {
        // 初期表示でも1:1を保ったまま描画領域全体を使うよう，現在の実サイズへ合わせる。
        PlotView.Range = PlotView.FitRangeToViewport(PlotView.Range);
        UpdateRangeBoxes(PlotView.Range);

        try
        {
            await _engine.StartAsync();
            var hello = _engine.Hello!;
            _eventLog.InitializeHeader(hello);
            _eventLog.Write("APP", "mmPlot session started; engine handshake complete");
            _engineInfoText = $"mmCal {hello.EngineVersion} / MCEP {hello.ProtocolMajor}.{hello.ProtocolMinor}";
            StatusText.Text = L("Ready");

            _suppressDirtyTracking = true;
            var initial = _document.AddFormula("sin[x]");
            _suppressDirtyTracking = false;
            _eventLog.Write("APP", $"Initial formula: {initial.FunctionName}({initial.Variable}) = {initial.Expression}");
            SelectSingleItem(initial);
            await PlotAllAsync();
            SetDocumentClean(null);
        }
        catch (Exception exception)
        {
            _eventLog.InitializeHeader(null);
            _eventLog.Write("ERROR", $"Engine startup failed: {exception.GetType().Name}: {exception.Message}");
            _engineInfoText = L("EngineUnavailable");
            StatusText.Text = exception.Message;
            AddObjectButton.IsEnabled = false;
            AddFunctionButton.IsEnabled = false;
        }
    }


    private void DocumentItems_CollectionChanged(object? sender, NotifyCollectionChangedEventArgs e)
    {
        if (e.OldItems is not null)
            foreach (DocumentItem item in e.OldItems)
                item.PropertyChanged -= DocumentItem_PropertyChanged;
        if (e.NewItems is not null)
            foreach (DocumentItem item in e.NewItems)
                item.PropertyChanged += DocumentItem_PropertyChanged;
        if (!_suppressDirtyTracking)
            MarkDocumentDirty();
    }

    private void DocumentItem_PropertyChanged(object? sender, PropertyChangedEventArgs e)
    {
        if (_suppressDirtyTracking || sender is not DocumentItem item)
            return;
        var semanticChange = e.PropertyName switch
        {
            nameof(DocumentItem.IsVisible) or nameof(DocumentItem.ColorArgb) => true,
            nameof(FormulaDocumentItem.FunctionName) or nameof(FormulaDocumentItem.Expression)
                or nameof(FormulaDocumentItem.Variable) when item is FormulaDocumentItem => true,
            nameof(ParametricDocumentItem.CurveName) or nameof(ParametricDocumentItem.XExpression)
                or nameof(ParametricDocumentItem.YExpression) or nameof(ParametricDocumentItem.Parameter)
                or nameof(ParametricDocumentItem.Lower) or nameof(ParametricDocumentItem.Upper)
                when item is ParametricDocumentItem => true,
            nameof(GeometryDocumentItem.Snapshot) when item is GeometryDocumentItem => true,
            _ => false
        };
        if (semanticChange)
            MarkDocumentDirty();
    }

    private void MarkDocumentDirty()
    {
        if (_documentDirty)
            return;
        _documentDirty = true;
        UpdateWindowTitle();
    }

    private void SetDocumentClean(string? path)
    {
        _documentPath = path;
        _documentDirty = false;
        UpdateWindowTitle();
    }

    private void UpdateWindowTitle()
    {
        var name = string.IsNullOrWhiteSpace(_documentPath)
            ? L("Untitled")
            : Path.GetFileName(_documentPath);
        Title = $"mmPlot — {name}{(_documentDirty ? " *" : string.Empty)}";
    }

    private bool ConfirmDiscardUnsavedChanges()
    {
        if (!_documentDirty)
            return true;
        var name = string.IsNullOrWhiteSpace(_documentPath) ? L("Untitled") : Path.GetFileName(_documentPath);
        var result = MessageBox.Show(
            this,
            LF("SaveChangesPrompt", name),
            "mmPlot",
            MessageBoxButton.YesNoCancel,
            MessageBoxImage.Question);
        if (result == MessageBoxResult.Cancel)
            return false;
        if (result == MessageBoxResult.No)
            return true;
        return SaveDocument(false);
    }

    private async void NewDocumentMenuItem_Click(object sender, RoutedEventArgs e)
    {
        CommitEditor();
        if (!ConfirmDiscardUnsavedChanges())
            return;
        await ResetDocumentAsync();
        _suppressDirtyTracking = true;
        PlotView.Range = PlotView.FitRangeToViewport(new PlotViewRange(-5.0, 5.0, -5.0, 5.0));
        UpdateRangeBoxes(PlotView.Range);
        _suppressDirtyTracking = false;
        SetDocumentClean(null);
        StatusText.Text = L("NewDocumentStatus");
    }

    private async void OpenDocumentMenuItem_Click(object sender, RoutedEventArgs e)
    {
        CommitEditor();
        if (!ConfirmDiscardUnsavedChanges())
            return;
        var dialog = new OpenFileDialog
        {
            Title = L("OpenDocumentTitle"),
            Filter = L("MmpFilter"),
            DefaultExt = ".mmp",
            CheckFileExists = true
        };
        if (dialog.ShowDialog(this) != true)
            return;

        try
        {
            var json = await File.ReadAllTextAsync(dialog.FileName);
            var data = MmpDocumentSerializer.Deserialize(json);
            await ResetDocumentAsync(clearItems: false);
            _suppressDirtyTracking = true;
            try
            {
                MmpDocumentSerializer.RestoreItems(_document, data);
                PlotView.Range = MmpDocumentSerializer.ViewRange(data);
                UpdateRangeBoxes(PlotView.Range);
                var restored = await RestoreGeometryToEngineAsync();
                RefreshViewport();
                ObjectList.SelectedItems.Clear();
                if (_document.Items.Count != 0)
                    SelectSingleItem(_document.Items[0]);
                await ForceReplotAllAsync();
                _eventLog.Write("FILE", $"Opened {dialog.FileName}; items={_document.Items.Count}; geometryRestored={restored}");
            }
            finally
            {
                _suppressDirtyTracking = false;
            }
            SetDocumentClean(dialog.FileName);
            StatusText.Text = LF("OpenedStatus", Path.GetFileName(dialog.FileName));
        }
        catch (Exception exception)
        {
            _suppressDirtyTracking = false;
            MessageBox.Show(this, exception.Message, L("OpenFailed"), MessageBoxButton.OK, MessageBoxImage.Error);
            StatusText.Text = L("OpenFailedStatus");
        }
    }

    private void SaveDocumentMenuItem_Click(object sender, RoutedEventArgs e)
    {
        CommitEditor();
        SaveDocument(false);
    }

    private void SaveAsDocumentMenuItem_Click(object sender, RoutedEventArgs e)
    {
        CommitEditor();
        SaveDocument(true);
    }

    private bool SaveDocument(bool saveAs)
    {
        var path = _documentPath;
        if (saveAs || string.IsNullOrWhiteSpace(path))
        {
            var dialog = new SaveFileDialog
            {
                Title = L("SaveDocumentTitle"),
                Filter = L("MmpFilter"),
                DefaultExt = ".mmp",
                AddExtension = true,
                FileName = string.IsNullOrWhiteSpace(path) ? $"{L("Untitled")}.mmp" : Path.GetFileName(path)
            };
            if (dialog.ShowDialog(this) != true)
                return false;
            path = dialog.FileName;
        }

        try
        {
            var data = MmpDocumentSerializer.Capture(_document, PlotView.Range);
            var json = MmpDocumentSerializer.Serialize(data);
            var directory = Path.GetDirectoryName(path!)!;
            Directory.CreateDirectory(directory);
            var tempPath = Path.Combine(directory, $".{Path.GetFileName(path)}.{Guid.NewGuid():N}.tmp");
            try
            {
                File.WriteAllText(tempPath, json);
                File.Move(tempPath, path!, true);
            }
            finally
            {
                if (File.Exists(tempPath))
                    File.Delete(tempPath);
            }
            SetDocumentClean(path);
            _eventLog.Write("FILE", $"Saved {path}; items={_document.Items.Count}");
            StatusText.Text = LF("SavedStatus", Path.GetFileName(path));
            return true;
        }
        catch (Exception exception)
        {
            MessageBox.Show(this, exception.Message, L("SaveFailed"), MessageBoxButton.OK, MessageBoxImage.Error);
            StatusText.Text = L("SaveFailedStatus");
            return false;
        }
    }

    private async void ExportDocumentMenuItem_Click(object sender, RoutedEventArgs e)
    {
        CommitEditor();
        if (_engine.Hello is null)
        {
            MessageBox.Show(this, L("EngineNotConnected"), L("ExportTitle"), MessageBoxButton.OK, MessageBoxImage.Warning);
            return;
        }
        if ((_engine.Hello.Capabilities & McepCapability.GraphicsExport) == 0)
        {
            MessageBox.Show(this, L("EngineNoGraphicsExport"), L("ExportTitle"), MessageBoxButton.OK, MessageBoxImage.Warning);
            return;
        }

        var optionsDialog = new ExportGraphicsDialog(PlotView.Range, CurrentPlotPoints) { Owner = this };
        if (optionsDialog.ShowDialog() != true || optionsDialog.Settings is not { } settings)
            return;

        var (filter, defaultExtension, formatName) = settings.Format switch
        {
            GraphicsExportFormat.Eps => (L("ExportFilterEps"), ".eps", "EPS"),
            GraphicsExportFormat.Pdf => (L("ExportFilterPdf"), ".pdf", "PDF"),
            GraphicsExportFormat.Png => (L("ExportFilterPng"), ".png", "PNG"),
            GraphicsExportFormat.Webp => (L("ExportFilterWebp"), ".webp", "WebP"),
            _ => (L("ExportFilterSvg"), ".svg", "SVG")
        };
        var baseName = string.IsNullOrWhiteSpace(_documentPath)
            ? L("Untitled")
            : Path.GetFileNameWithoutExtension(_documentPath);
        var fileDialog = new SaveFileDialog
        {
            Title = LF("ExportFormatTitle", formatName),
            Filter = filter + "|" + L("AllFilesFilter"),
            DefaultExt = defaultExtension,
            AddExtension = true,
            FileName = baseName + defaultExtension
        };
        if (fileDialog.ShowDialog(this) != true)
            return;
        var exportPath = fileDialog.FileName;
        if (!string.Equals(Path.GetExtension(exportPath), defaultExtension, StringComparison.OrdinalIgnoreCase))
            exportPath += defaultExtension;

        var objects = new List<GraphicsExportObject>();
        foreach (var item in _document.Items.Where(item => item.IsVisible))
        {
            switch (item)
            {
                case FormulaDocumentItem formula:
                    objects.Add(new GraphicsExportObject(
                        GraphicsExportObjectKind.Function,
                        formula.Id,
                        formula.ColorArgb,
                        Expression: formula.Expression,
                        Variable: formula.Variable));
                    break;
                case ParametricDocumentItem parametric:
                    objects.Add(new GraphicsExportObject(
                        GraphicsExportObjectKind.Parametric,
                        parametric.Id,
                        parametric.ColorArgb,
                        XExpression: parametric.XExpression,
                        YExpression: parametric.YExpression,
                        Parameter: parametric.Parameter,
                        Lower: parametric.Lower,
                        Upper: parametric.Upper));
                    break;
                case GeometryDocumentItem geometry:
                    objects.Add(new GraphicsExportObject(
                        GraphicsExportObjectKind.Geometry,
                        geometry.Id,
                        geometry.ColorArgb));
                    break;
            }
        }

        var request = new GraphicsExportRequest(
            exportPath,
            settings.Format,
            PlotView.Range,
            settings.WidthMm,
            settings.HeightMm,
            settings.PlotPoints,
            0,
            settings.ShowGrid,
            settings.ShowAxes,
            settings.Dpi,
            settings.Antialiasing,
            settings.Background,
            settings.BlackOnWhite,
            objects);

        StatusText.Text = LF("ExportingStatus", formatName);
        try
        {
            var result = await _engine.ExportGraphicsAsync(request);
            _eventLog.Write("FILE", $"Exported {formatName}: {result.Path}; bytes={result.BytesWritten}; objects={objects.Count}");
            StatusText.Text = LF("ExportedStatus", Path.GetFileName(result.Path), result.BytesWritten);
        }
        catch (Exception exception)
        {
            _eventLog.Write("ERROR", $"Graphics export failed: {exception.GetType().Name}: {exception.Message}");
            MessageBox.Show(this, exception.Message, L("ExportFailed"), MessageBoxButton.OK, MessageBoxImage.Error);
            StatusText.Text = L("ExportFailedStatus");
        }
    }

    private async Task ResetDocumentAsync(bool clearItems = true)
    {
        _viewReplotTimer.Stop();
        _plotCancellation?.Cancel();
        _commandQueryCancellation?.Cancel();
        PlotView.CancelInteraction();
        SetToolMode(PlotToolMode.Pointer);
        try
        {
            if (_engine.Hello is not null)
                await _engine.ClearGeometryAsync();
        }
        catch (Exception exception)
        {
            _eventLog.Write("ERROR", $"Geometry clear failed while resetting document: {exception.Message}");
        }

        if (clearItems)
        {
            _suppressDirtyTracking = true;
            try { _document.Clear(); }
            finally { _suppressDirtyTracking = false; }
        }
        _editingItem = null;
        ObjectList.SelectedItems.Clear();
        UpdateSelectionState();
        RefreshViewport();
    }

    private void ExitMenuItem_Click(object sender, RoutedEventArgs e) => Close();

    private void Window_Closing(object? sender, CancelEventArgs e)
    {
        if (_closingConfirmed)
            return;
        if (!ConfirmDiscardUnsavedChanges())
        {
            e.Cancel = true;
            return;
        }
        _closingConfirmed = true;
    }


    private void AddObjectButton_Click(object sender, RoutedEventArgs e)
    {
        var menu = AddObjectButton.ContextMenu;
        if (menu is null)
            return;
        menu.PlacementTarget = AddObjectButton;
        menu.IsOpen = true;
    }

    private void AddFunctionButton_Click(object sender, RoutedEventArgs e) => AddFunctionObject();

    private void AddFunctionObjectMenuItem_Click(object sender, RoutedEventArgs e) => AddFunctionObject();

    private void AddFunctionObject()
    {
        CommitEditor();
        SetToolMode(PlotToolMode.Pointer);

        // FunctionはCartesian y=f(x)として扱う。独立変数xはUIでは固定で，
        // 新規追加時は空の式だけを作り，そのままExpressionへ入力を移す。
        var item = _document.AddFormula(string.Empty, "x");
        _eventLog.Write("UI", $"Function add: {item.FunctionName}(x)");
        SelectSingleItem(item);
        StatusText.Text = LF("FunctionEnterExpression", item.FunctionName);

        _ = Dispatcher.InvokeAsync(() =>
        {
            ExpressionBox.Focus();
            Keyboard.Focus(ExpressionBox);
        }, DispatcherPriority.Input);
    }

    private void AddParametricObjectMenuItem_Click(object sender, RoutedEventArgs e)
    {
        if (_engine.Hello is { } hello
            && !hello.Capabilities.HasFlag(McepCapability.PlotParametric))
        {
            StatusText.Text = L("ParametricUnsupported");
            return;
        }

        CommitEditor();
        SetToolMode(PlotToolMode.Pointer);

        var item = _document.AddParametric();
        _eventLog.Write("UI", $"Parametric add: {item.CurveName}(t)");
        SelectSingleItem(item);
        StatusText.Text = LF("ParametricEnterXY", item.CurveName);

        _ = Dispatcher.InvokeAsync(() =>
        {
            ParametricXBox.Focus();
            Keyboard.Focus(ParametricXBox);
        }, DispatcherPriority.Input);
    }

    private void AddPointObjectMenuItem_Click(object sender, RoutedEventArgs e) =>
        SetToolMode(PlotToolMode.Point);

    private void AddSegmentObjectMenuItem_Click(object sender, RoutedEventArgs e) =>
        SetToolMode(PlotToolMode.Segment);

    private void AddCircleObjectMenuItem_Click(object sender, RoutedEventArgs e) =>
        SetToolMode(PlotToolMode.Circle);

    private async void DeleteItemButton_Click(object sender, RoutedEventArgs e)
    {
        var selected = SelectedItems();
        if (selected.Length == 0)
            return;
        var formulaMembershipChanged = selected.Any(item => item is FormulaDocumentItem);

        CommitEditor();
        _eventLog.Write("UI", $"Delete: {string.Join(", ", selected.Select(DescribeDocumentItem))}");
        _suppressSelectionChanged = true;
        try
        {
            foreach (var item in selected)
            {
                if (!_document.Items.Contains(item))
                    continue;

                if (item is GeometryDocumentItem)
                {
                    var result = await _engine.EraseGeometryCascadeAsync(item.Id);
                    ApplyGeometryMutation(result);
                }
                else
                {
                    _document.Remove(item);
                }
            }

            _editingItem = null;
            StatusText.Text = selected.Length == 1
                ? L("ObjectRemoved")
                : LF("ObjectsRemoved", selected.Length);
        }
        catch (McepException exception)
        {
            StatusText.Text = $"{exception.Error.Category}/{exception.Error.Code}: {exception.Error.Message}";
        }
        catch (Exception exception)
        {
            StatusText.Text = exception.Message;
        }
        finally
        {
            _suppressSelectionChanged = false;
            UpdateSelectionState();
            RefreshViewport();
        }

        if (formulaMembershipChanged && AutoReplotEnabled && _engine.Hello is not null)
            await ForceReplotAllAsync();
    }

    private void ObjectList_SelectionChanged(object sender, SelectionChangedEventArgs e)
    {
        if (_suppressSelectionChanged || _constructionCommand != ConstructionCommandKind.None)
            return;

        CommitEditor();
        _eventLog.Write("UI", $"Selection: {string.Join(", ", SelectedItems().Select(DescribeDocumentItem))}");
        UpdateSelectionState();
    }

    private void ObjectList_PreviewMouseLeftButtonDown(object sender, MouseButtonEventArgs e)
    {
        if (_constructionCommand == ConstructionCommandKind.None)
            return;
        var container = FindAncestor<ListBoxItem>(e.OriginalSource as DependencyObject);
        if (container?.DataContext is not DocumentItem item)
            return;
        if (TryAssignCommandOperand(item))
            e.Handled = true;
    }

    private void ObjectList_PreviewMouseRightButtonDown(object sender, MouseButtonEventArgs e)
    {
        if (_constructionCommand != ConstructionCommandKind.None)
        {
            e.Handled = true;
            return;
        }
        var container = FindAncestor<ListBoxItem>(e.OriginalSource as DependencyObject);
        if (container is null || container.IsSelected)
            return;

        _suppressSelectionChanged = true;
        try
        {
            ObjectList.UnselectAll();
            container.IsSelected = true;
        }
        finally
        {
            _suppressSelectionChanged = false;
        }
        CommitEditor();
        UpdateSelectionState();
    }

    private void ObjectList_ContextMenuOpening(object sender, ContextMenuEventArgs e)
    {
        if (_constructionCommand != ConstructionCommandKind.None)
        {
            e.Handled = true;
            return;
        }
        var selected = SelectedItems();
        var contextMenu = ObjectList.ContextMenu;
        if (contextMenu is null || contextMenu.Items.Count < 3)
            return;
        if (contextMenu.Items[0] is MenuItem replotItem)
            replotItem.IsEnabled = _engine.Hello is not null
                && selected.Any(IsPlotExpressionItem);
        if (contextMenu.Items[1] is MenuItem visibilityItem)
        {
            visibilityItem.IsEnabled = selected.Length != 0;
            visibilityItem.Header = selected.Length != 0 && selected.All(item => item.IsVisible)
                ? L("HideSelected")
                : L("ShowSelected");
        }
        if (contextMenu.Items[2] is MenuItem colorItem)
            colorItem.IsEnabled = selected.Length != 0;
    }


    private void ChangeColorMenuItem_Click(object sender, RoutedEventArgs e)
    {
        var selected = SelectedItems();
        if (selected.Length == 0)
            return;

        // 複数選択時は先頭色を初期値にし，確定色を全選択objectへ適用する。
        var dialog = new ColorPickerDialog(selected[0].ColorArgb)
        {
            Owner = this
        };
        if (dialog.ShowDialog() != true)
            return;

        var argb = dialog.SelectedArgb;
        _eventLog.Write(
            "UI",
            $"Color #{argb:X8}: {string.Join(", ", selected.Select(DescribeDocumentItem))}");
        foreach (var item in selected)
            item.ColorArgb = argb;

        // 色は描画結果そのものを変えないためEngine再plotは不要。
        RefreshViewport();
        StatusText.Text = selected.Length == 1
            ? LF("ColorChangedOne", DescribeDocumentItem(selected[0]))
            : LF("ColorChangedMany", selected.Length);
    }

    private async void ReplotSelectedMenuItem_Click(object sender, RoutedEventArgs e)
    {
        var plotItems = SelectedItems().Where(IsPlotExpressionItem).ToArray();
        if (plotItems.Length == 0)
            return;
        _eventLog.Write("UI", $"Replot selected: {string.Join(", ", plotItems.Select(DescribeDocumentItem))}");
        await PlotItemsAsync(plotItems, selectedOnly: true, force: true);
    }

    private async void ToggleVisibilityMenuItem_Click(object sender, RoutedEventArgs e)
    {
        var selected = SelectedItems();
        if (selected.Length == 0)
            return;

        var makeVisible = selected.Any(item => !item.IsVisible);
        _eventLog.Write("UI", $"Visibility {(makeVisible ? "show" : "hide")}: {string.Join(", ", selected.Select(DescribeDocumentItem))}");
        foreach (var item in selected)
            item.IsVisible = makeVisible;

        // Cartesian Function同士のCurveIntersectionはgroup Plotで付与されるため，
        // visible setが変わった時は残りのFunctionも同じ集合で再構築する。
        if (selected.Any(item => item is FormulaDocumentItem) && AutoReplotEnabled)
        {
            await ForceReplotAllAsync();
            return;
        }

        if (makeVisible)
        {
            var plotItems = selected.Where(IsPlotExpressionItem).ToArray();
            if (plotItems.Length != 0 && AutoReplotEnabled)
                await PlotItemsAsync(plotItems, selectedOnly: true, force: false);
            else
            {
                RefreshViewport();
                if (plotItems.Length != 0)
                    StatusText.Text = L("AutoReplotPaused");
            }
        }
        else
        {
            RefreshViewport();
            StatusText.Text = L("HideSelectedStatus");
        }
    }

    private void FunctionNameBox_KeyDown(object sender, KeyEventArgs e)
    {
        if (e.Key != Key.Enter)
            return;
        e.Handled = true;
        CommitEditor();
    }

    private async void ExpressionBox_KeyDown(object sender, KeyEventArgs e)
    {
        if (e.Key != Key.Enter)
            return;
        e.Handled = true;
        var formula = _editingItem as FormulaDocumentItem;
        CommitEditor();
        if (formula is not null && AutoReplotEnabled)
            await PlotItemsAsync([formula], selectedOnly: true, force: false);
        else if (formula is not null)
            StatusText.Text = L("AutoReplotPaused");
    }

    private async void VariableBox_KeyDown(object sender, KeyEventArgs e)
    {
        if (e.Key != Key.Enter)
            return;
        e.Handled = true;
        var formula = _editingItem as FormulaDocumentItem;
        CommitEditor();
        if (formula is not null && AutoReplotEnabled)
            await PlotItemsAsync([formula], selectedOnly: true, force: false);
        else if (formula is not null)
            StatusText.Text = L("AutoReplotPaused");
    }

    private async void ParametricEditor_KeyDown(object sender, KeyEventArgs e)
    {
        if (e.Key != Key.Enter)
            return;
        e.Handled = true;
        var parametric = _editingItem as ParametricDocumentItem;
        CommitEditor();
        if (parametric is not null && AutoReplotEnabled)
            await PlotItemsAsync([parametric], selectedOnly: true, force: false);
        else if (parametric is not null)
            StatusText.Text = L("AutoReplotPaused");
    }

    private async void GeometryEditor_KeyDown(object sender, KeyEventArgs e)
    {
        if (e.Key != Key.Enter)
            return;
        if (sender is ComboBox comboBox && comboBox.IsDropDownOpen)
            return;
        e.Handled = true;
        await ApplyGeometryEditorAsync();
    }

    private void CommitEditor()
    {
        switch (_editingItem)
        {
            case FormulaDocumentItem formula:
                CommitFormulaEditor(formula);
                break;
            case ParametricDocumentItem parametric:
                CommitParametricEditor(parametric);
                break;
        }
    }

    private void CommitFormulaEditor(FormulaDocumentItem formula)
    {
        var functionName = FunctionNameBox.Text.Trim();
        var expression = ExpressionBox.Text.Trim();
        var variable = formula.Variable;
        var oldFunctionName = formula.FunctionName;
        var oldExpression = formula.Expression;
        var oldVariable = formula.Variable;

        if (_document.IsFormulaNameAvailable(functionName, formula))
        {
            formula.FunctionName = functionName;
        }
        else if (!string.Equals(functionName, formula.FunctionName, StringComparison.Ordinal))
        {
            StatusText.Text = string.IsNullOrWhiteSpace(functionName)
                ? L("FunctionNameEmpty")
                : LF("FunctionNameUsed", functionName);
            FunctionNameBox.Text = formula.FunctionName;
        }

        var nameChanged = !string.Equals(oldFunctionName, formula.FunctionName, StringComparison.Ordinal);
        var plotInputChanged = formula.Expression != expression || formula.Variable != variable;
        if (!plotInputChanged)
        {
            if (nameChanged)
                _eventLog.Write("UI", $"Formula rename: {oldFunctionName} -> {formula.FunctionName}");
            return;
        }

        formula.Expression = expression;
        formula.Variable = variable;
        formula.Error = null;
        _eventLog.Write(
            "UI",
            $"Formula edit: {oldFunctionName}({oldVariable})={oldExpression} -> {formula.FunctionName}({formula.Variable})={formula.Expression}");
        if (AutoReplotEnabled)
            formula.Scene = null;
        formula.InvalidatePlotCache();
        RefreshViewport();
    }

    private void CommitParametricEditor(ParametricDocumentItem parametric)
    {
        var curveName = ParametricNameBox.Text.Trim();
        var xExpression = ParametricXBox.Text.Trim();
        var yExpression = ParametricYBox.Text.Trim();
        var lower = ParametricLowerBox.Text.Trim();
        var upper = ParametricUpperBox.Text.Trim();
        var oldCurveName = parametric.CurveName;
        var oldX = parametric.XExpression;
        var oldY = parametric.YExpression;
        var oldLower = parametric.Lower;
        var oldUpper = parametric.Upper;

        if (_document.IsParametricNameAvailable(curveName, parametric))
        {
            parametric.CurveName = curveName;
        }
        else if (!string.Equals(curveName, parametric.CurveName, StringComparison.Ordinal))
        {
            StatusText.Text = string.IsNullOrWhiteSpace(curveName)
                ? L("CurveNameEmpty")
                : LF("CurveNameUsed", curveName);
            ParametricNameBox.Text = parametric.CurveName;
        }

        var nameChanged = !string.Equals(oldCurveName, parametric.CurveName, StringComparison.Ordinal);
        var plotInputChanged = parametric.XExpression != xExpression
            || parametric.YExpression != yExpression
            || parametric.Lower != lower
            || parametric.Upper != upper;
        if (!plotInputChanged)
        {
            if (nameChanged)
                _eventLog.Write("UI", $"Parametric rename: {oldCurveName} -> {parametric.CurveName}");
            return;
        }

        parametric.XExpression = xExpression;
        parametric.YExpression = yExpression;
        parametric.Parameter = "t";
        parametric.Lower = lower;
        parametric.Upper = upper;
        parametric.Error = null;
        _eventLog.Write(
            "UI",
            $"Parametric edit: {oldCurveName}(t)={{{oldX},{oldY}}}, t={oldLower}..{oldUpper} -> {parametric.CurveName}(t)={{{parametric.XExpression},{parametric.YExpression}}}, t={parametric.Lower}..{parametric.Upper}");
        if (AutoReplotEnabled)
            parametric.Scene = null;
        parametric.InvalidatePlotCache();
        RefreshViewport();
    }

    private void UpdateSelectionState()
    {
        var selected = SelectedItems();
        _editingItem = selected.Length == 1 ? selected[0] : null;
        if (_toolMode == PlotToolMode.Point)
        {
            ShowPointCreatePanel();
        }
        else if (_toolMode == PlotToolMode.CircleRadius)
        {
            if (_editingItem is GeometryDocumentItem point
                && point.Snapshot.Value is GeometryPointGeometry)
                SetCircleRadiusCenter(point.Id);
            ShowCircleRadiusCreatePanel();
        }
        else if (_constructionCommand == ConstructionCommandKind.None)
        {
            LoadEditor(_editingItem, selected.Length);
        }
        DeleteItemButton.IsEnabled = selected.Length != 0;
        MoveObjectUpButton.IsEnabled = CanMoveSelectedObjects(-1);
        MoveObjectDownButton.IsEnabled = CanMoveSelectedObjects(+1);
    }

    private bool CanMoveSelectedObjects(int direction)
    {
        var selected = SelectedItems();
        if (selected.Length == 0 || _constructionCommand != ConstructionCommandKind.None)
            return false;
        var selectedSet = selected.ToHashSet();
        if (direction < 0)
        {
            for (var index = 1; index < _document.Items.Count; ++index)
                if (selectedSet.Contains(_document.Items[index])
                    && !selectedSet.Contains(_document.Items[index - 1]))
                    return true;
            return false;
        }

        for (var index = _document.Items.Count - 2; index >= 0; --index)
            if (selectedSet.Contains(_document.Items[index])
                && !selectedSet.Contains(_document.Items[index + 1]))
                return true;
        return false;
    }

    private void MoveObjectUpButton_Click(object sender, RoutedEventArgs e) => MoveSelectedObjects(-1);

    private void MoveObjectDownButton_Click(object sender, RoutedEventArgs e) => MoveSelectedObjects(+1);

    private void MoveSelectedObjects(int direction)
    {
        var selected = SelectedItems();
        if (selected.Length == 0 || direction == 0)
            return;
        CommitEditor();

        var selectedSet = selected.ToHashSet();
        _suppressSelectionChanged = true;
        try
        {
            if (direction < 0)
            {
                for (var index = 1; index < _document.Items.Count; ++index)
                {
                    if (!selectedSet.Contains(_document.Items[index])
                        || selectedSet.Contains(_document.Items[index - 1]))
                        continue;
                    _document.Items.Move(index, index - 1);
                }
            }
            else
            {
                for (var index = _document.Items.Count - 2; index >= 0; --index)
                {
                    if (!selectedSet.Contains(_document.Items[index])
                        || selectedSet.Contains(_document.Items[index + 1]))
                        continue;
                    _document.Items.Move(index, index + 1);
                }
            }

            ObjectList.UnselectAll();
            foreach (var item in selected)
                ObjectList.SelectedItems.Add(item);
        }
        finally
        {
            _suppressSelectionChanged = false;
        }

        RefreshViewport();
        UpdateSelectionState();
        _eventLog.Write("UI", $"Object order {(direction < 0 ? "up" : "down")}: {string.Join(", ", selected.Select(DescribeDocumentItem))}");
    }

    private void LoadEditor(DocumentItem? item, int selectedCount)
    {
        CommandPanel.Visibility = Visibility.Collapsed;
        FormulaEditorPanel.Visibility = Visibility.Collapsed;
        ParametricEditorPanel.Visibility = Visibility.Collapsed;
        PointCreatePanel.Visibility = Visibility.Collapsed;
        CircleRadiusCreatePanel.Visibility = Visibility.Collapsed;
        ResetGeometryEditor();
        NoSelectionText.Visibility = Visibility.Collapsed;
        SelectedItemErrorText.Visibility = Visibility.Collapsed;
        SelectedItemErrorText.Text = string.Empty;

        if (selectedCount > 1)
        {
            NoSelectionText.Text = LF("ObjectsSelected", selectedCount);
            NoSelectionText.Visibility = Visibility.Visible;
            return;
        }

        switch (item)
        {
            case FormulaDocumentItem formula:
                FormulaEditorPanel.Visibility = Visibility.Visible;
                FunctionNameBox.Text = formula.FunctionName;
                ExpressionBox.Text = formula.Expression;
                VariableBox.Text = formula.Variable;
                if (formula.HasError)
                {
                    SelectedItemErrorText.Text = formula.Error;
                    SelectedItemErrorText.Visibility = Visibility.Visible;
                }
                break;
            case ParametricDocumentItem parametric:
                ParametricEditorPanel.Visibility = Visibility.Visible;
                ParametricNameBox.Text = parametric.CurveName;
                ParametricXBox.Text = parametric.XExpression;
                ParametricYBox.Text = parametric.YExpression;
                ParametricLowerBox.Text = parametric.Lower;
                ParametricUpperBox.Text = parametric.Upper;
                if (parametric.HasError)
                {
                    ParametricItemErrorText.Text = parametric.Error;
                    ParametricItemErrorText.Visibility = Visibility.Visible;
                }
                else
                {
                    ParametricItemErrorText.Text = string.Empty;
                    ParametricItemErrorText.Visibility = Visibility.Collapsed;
                }
                break;
            case GeometryDocumentItem geometry:
                LoadGeometryEditor(geometry);
                break;
            default:
                NoSelectionText.Text = L("SelectObjectToEdit");
                NoSelectionText.Visibility = Visibility.Visible;
                break;
        }
    }

    private void ResetGeometryEditor()
    {
        GeometryEditorPanel.Visibility = Visibility.Collapsed;
        FreePointEditorPanel.Visibility = Visibility.Collapsed;
        BinaryGeometryEditorPanel.Visibility = Visibility.Collapsed;
        CircleGeometryEditorPanel.Visibility = Visibility.Collapsed;
        GeometryReadOnlyText.Visibility = Visibility.Collapsed;
        GeometryReadOnlyText.Text = string.Empty;
        ApplyGeometryButton.IsEnabled = false;
    }

    private void LoadGeometryEditor(GeometryDocumentItem geometry)
    {
        GeometryEditorPanel.Visibility = Visibility.Visible;
        GeometryEditorTitle.Text = $"{geometry.KindLabel}: {geometry.Summary}";

        var points = _document.Items.OfType<GeometryDocumentItem>()
            .Where(item => item.Snapshot.Value is GeometryPointGeometry)
            .ToArray();
        FirstPointBox.ItemsSource = points;
        SecondPointBox.ItemsSource = points;
        CircleCenterBox.ItemsSource = points;
        CirclePointBox.ItemsSource = points;

        switch (geometry.Snapshot.Kind)
        {
            case GeometryObjectKind.FreePoint
                when geometry.Snapshot.Value is GeometryPointGeometry point:
                FreePointEditorPanel.Visibility = Visibility.Visible;
                PointXBox.Text = point.Point.X.ExactSource;
                PointYBox.Text = point.Point.Y.ExactSource;
                ApplyGeometryButton.IsEnabled = true;
                break;

            case GeometryObjectKind.Midpoint when geometry.Snapshot.Dependencies.Count >= 2:
                ConfigureBinaryGeometryEditor(
                    L("FirstPoint"), L("SecondPoint"),
                    geometry.Snapshot.Dependencies[0], geometry.Snapshot.Dependencies[1]);
                break;

            case GeometryObjectKind.Segment when geometry.Snapshot.Dependencies.Count >= 2:
                ConfigureBinaryGeometryEditor(
                    L("StartPoint"), L("EndPoint"),
                    geometry.Snapshot.Dependencies[0], geometry.Snapshot.Dependencies[1]);
                break;

            case GeometryObjectKind.Line when geometry.Snapshot.Dependencies.Count >= 2:
                ConfigureBinaryGeometryEditor(
                    L("FirstPoint"), L("SecondPoint"),
                    geometry.Snapshot.Dependencies[0], geometry.Snapshot.Dependencies[1]);
                break;

            case GeometryObjectKind.Circle
                when geometry.Snapshot.DefinitionKind is GeometryDefinitionKind.CircleCenterPoint
                    or GeometryDefinitionKind.CircleCenterRadius:
                ConfigureCircleGeometryEditor(geometry);
                break;

            default:
                GeometryReadOnlyText.Text =
                    L("GeometryReadOnly");
                GeometryReadOnlyText.Visibility = Visibility.Visible;
                break;
        }
    }

    private void ConfigureBinaryGeometryEditor(
        string firstLabel,
        string secondLabel,
        ulong firstPointId,
        ulong secondPointId)
    {
        BinaryGeometryEditorPanel.Visibility = Visibility.Visible;
        FirstPointLabel.Text = firstLabel;
        SecondPointLabel.Text = secondLabel;
        FirstPointBox.SelectedValue = firstPointId;
        SecondPointBox.SelectedValue = secondPointId;
        ApplyGeometryButton.IsEnabled = true;
    }

    private void ConfigureCircleGeometryEditor(GeometryDocumentItem geometry)
    {
        CircleGeometryEditorPanel.Visibility = Visibility.Visible;
        _loadingCircleEditor = true;
        try
        {
            CircleCenterBox.SelectedValue = geometry.Snapshot.Dependencies.Count >= 1
                ? geometry.Snapshot.Dependencies[0]
                : null;

            if (geometry.Snapshot.DefinitionKind == GeometryDefinitionKind.CircleCenterPoint)
            {
                CircleDefinitionBox.SelectedIndex = 0;
                CirclePointBox.SelectedValue = geometry.Snapshot.Dependencies.Count >= 2
                    ? geometry.Snapshot.Dependencies[1]
                    : null;
                CircleRadiusBox.Text = CurrentCircleRadiusSource(geometry);
            }
            else
            {
                CircleDefinitionBox.SelectedIndex = 1;
                CirclePointBox.SelectedIndex = -1;
                CircleRadiusBox.Text = !string.IsNullOrWhiteSpace(geometry.Snapshot.DefinitionSourceExpression)
                    ? geometry.Snapshot.DefinitionSourceExpression
                    : CurrentCircleRadiusSource(geometry);
            }
            UpdateCircleEditorMode();
        }
        finally
        {
            _loadingCircleEditor = false;
        }
        ApplyGeometryButton.IsEnabled = true;
    }

    private static string CurrentCircleRadiusSource(GeometryDocumentItem geometry)
    {
        if (geometry.Snapshot.Value is not GeometryCircleGeometry circle)
            return string.Empty;
        return GeometryDocumentItem.FormatRadiusSource(circle.RadiusSquared);
    }

    private void CircleDefinitionBox_SelectionChanged(object sender, SelectionChangedEventArgs e)
    {
        UpdateCircleEditorMode();
        if (_loadingCircleEditor || CircleDefinitionBox.SelectedIndex != 1
            || !string.IsNullOrWhiteSpace(CircleRadiusBox.Text))
            return;
        if (_editingItem is GeometryDocumentItem geometry)
            CircleRadiusBox.Text = CurrentCircleRadiusSource(geometry);
    }

    private void UpdateCircleEditorMode()
    {
        var radiusMode = CircleDefinitionBox.SelectedIndex == 1;
        CirclePointEditorPanel.Visibility = radiusMode ? Visibility.Collapsed : Visibility.Visible;
        CircleRadiusEditorPanel.Visibility = radiusMode ? Visibility.Visible : Visibility.Collapsed;
    }

    private async void ApplyGeometryButton_Click(object sender, RoutedEventArgs e) =>
        await ApplyGeometryEditorAsync();

    private async Task ApplyGeometryEditorAsync()
    {
        if (_editingItem is not GeometryDocumentItem geometry || _engine.Hello is null)
            return;

        _eventLog.Write("UI", $"Geometry edit apply: {DescribeDocumentItem(geometry)} kind={geometry.Snapshot.Kind}");
        try
        {
            GeometryMutationResult result;
            switch (geometry.Snapshot.Kind)
            {
                case GeometryObjectKind.FreePoint:
                {
                    var x = PointXBox.Text.Trim();
                    var y = PointYBox.Text.Trim();
                    if (x.Length == 0 || y.Length == 0)
                    {
                        StatusText.Text = L("PointCoordinatesRequired");
                        return;
                    }
                    result = await _engine.UpdateFreePointAsync(geometry.Id, x, y);
                    break;
                }

                case GeometryObjectKind.Midpoint:
                case GeometryObjectKind.Segment:
                case GeometryObjectKind.Line:
                {
                    if (FirstPointBox.SelectedValue is not ulong first
                        || SecondPointBox.SelectedValue is not ulong second)
                    {
                        StatusText.Text = L("TwoPointsRequired");
                        return;
                    }

                    result = geometry.Snapshot.Kind switch
                    {
                        GeometryObjectKind.Midpoint =>
                            await _engine.UpdateMidpointAsync(geometry.Id, first, second),
                        GeometryObjectKind.Segment =>
                            await _engine.UpdateSegmentAsync(geometry.Id, first, second),
                        GeometryObjectKind.Line =>
                            await _engine.UpdateLineAsync(geometry.Id, first, second),
                        _ => throw new InvalidOperationException(
                            "This geometry construction is not editable in this version.")
                    };
                    break;
                }

                case GeometryObjectKind.Circle:
                {
                    if (CircleCenterBox.SelectedValue is not ulong center)
                    {
                        StatusText.Text = L("CenterPointRequired");
                        return;
                    }

                    if (CircleDefinitionBox.SelectedIndex == 1)
                    {
                        var radius = CircleRadiusBox.Text.Trim();
                        if (radius.Length == 0)
                        {
                            StatusText.Text = L("RadiusRequired");
                            return;
                        }
                        result = await _engine.UpdateCircleByCenterRadiusAsync(geometry.Id, center, radius);
                    }
                    else
                    {
                        if (CirclePointBox.SelectedValue is not ulong point)
                        {
                            StatusText.Text = L("PointOnCircleRequired");
                            return;
                        }
                        result = await _engine.UpdateCircleByCenterPointAsync(geometry.Id, center, point);
                    }
                    break;
                }

                default:
                    return;
            }

            geometry.Error = null;
            ApplyGeometryMutation(result);
            RefreshViewport();
            if (FindGeometryItem(geometry.Id) is { } updated)
            {
                _editingItem = updated;
                LoadGeometryEditor(updated);
            }
            StatusText.Text = LF("GeometryUpdated", geometry.KindLabel);
            _eventLog.Write("UI", $"Geometry edit completed: {DescribeDocumentItem(geometry)}");
        }
        catch (McepException exception)
        {
            geometry.Error = $"{exception.Error.Category}/{exception.Error.Code}: {exception.Error.Message}";
            _eventLog.Write("ERROR", $"Geometry edit failed: {DescribeDocumentItem(geometry)} {geometry.Error}");
            StatusText.Text = geometry.Error;
        }
        catch (Exception exception)
        {
            geometry.Error = exception.Message;
            _eventLog.Write("ERROR", $"Geometry edit failed: {DescribeDocumentItem(geometry)} {exception.GetType().Name}: {exception.Message}");
            StatusText.Text = exception.Message;
        }
    }

    private Task PlotAllAsync(bool readRangeBoxes = false) =>
        PlotItemsAsync(_document.VisiblePlotItems().ToArray(), selectedOnly: false, force: false, readRangeBoxes);

    private static bool IsPlotExpressionItem(DocumentItem item) =>
        item is FormulaDocumentItem or ParametricDocumentItem;

    private static PlotScene? GetPlotScene(DocumentItem item) => item switch
    {
        FormulaDocumentItem formula => formula.Scene,
        ParametricDocumentItem parametric => parametric.Scene,
        _ => null
    };

    private static PlotScene SliceFormulaGroupScene(PlotScene groupScene, PlotCurve curve, ulong objectId)
    {
        var curveId = curve.Id;
        return new PlotScene
        {
            ObjectId = objectId,
            XMinimum = groupScene.XMinimum,
            XMaximum = groupScene.XMaximum,
            YMinimum = groupScene.YMinimum,
            YMaximum = groupScene.YMaximum,
            ViewportWidthMm = groupScene.ViewportWidthMm,
            ViewportHeightMm = groupScene.ViewportHeightMm,
            Curves = [curve],
            Anchors = groupScene.Anchors.Where(anchor => anchor.CurveIds.Contains(curveId)).ToArray(),
            UnresolvedIntervals = groupScene.UnresolvedIntervals
                .Where(interval => interval.CurveId == curveId)
                .ToArray()
        };
    }

    private static string FormulaGroupSignature(
        IReadOnlyList<FormulaDocumentItem> formulas,
        PlotViewRange range,
        Size plotSize,
        ushort plotPoints)
    {
        var builder = new System.Text.StringBuilder();
        builder.Append(range.XMinimum.ToString("R", CultureInfo.InvariantCulture)).Append('|')
            .Append(range.XMaximum.ToString("R", CultureInfo.InvariantCulture)).Append('|')
            .Append(range.YMinimum.ToString("R", CultureInfo.InvariantCulture)).Append('|')
            .Append(range.YMaximum.ToString("R", CultureInfo.InvariantCulture)).Append('|')
            .Append(plotSize.Width.ToString("R", CultureInfo.InvariantCulture)).Append('|')
            .Append(plotSize.Height.ToString("R", CultureInfo.InvariantCulture)).Append('|')
            .Append(plotPoints);
        foreach (var formula in formulas)
        {
            builder.Append('|').Append(formula.Id).Append(':')
                .Append(formula.Expression.Length).Append(':').Append(formula.Expression);
        }
        return builder.ToString();
    }

    private async Task PlotItemsAsync(
        DocumentItem[] plotItems,
        bool selectedOnly,
        bool force,
        bool readRangeBoxes = false)
    {
        if (_engine.Hello is null || _plotBusy)
            return;

        CommitEditor();
        var range = PlotView.Range;
        if (readRangeBoxes)
        {
            if (!TryReadRange(out range))
            {
                StatusText.Text = L("InvalidPlotRange");
                return;
            }

            // 手入力された範囲は全体を残したまま，現在のviewport比率へ拡張する。
            // これによりX/Yの1単位を同じ長さに保ちつつ，描画面全体を使用する。
            range = PlotView.FitRangeToViewport(range);
            UpdateRangeBoxes(range);
        }

        // 表示範囲が変わると，表示中の全plot objectのcacheは無効になる。
        // 異なる数学座標範囲で生成したsceneを同一viewportへ混在させない。
        if (selectedOnly && range != PlotView.Range)
            plotItems = _document.VisiblePlotItems().ToArray();

        if (plotItems.Length == 0)
        {
            PlotView.Range = range;
            RefreshViewport();
            StatusText.Text = selectedOnly ? L("NoPlotSelected") : L("NoVisiblePlot");
            return;
        }

        _plotCancellation?.Cancel();
        _plotCancellation?.Dispose();
        _plotCancellation = new CancellationTokenSource();
        var token = _plotCancellation.Token;

        _plotBusy = true;
        AddObjectButton.IsEnabled = false;
        AddFunctionButton.IsEnabled = false;
        StatusText.Text = L("Calculating");

        var succeeded = 0;
        var failed = 0;
        var cached = 0;
        var stopwatch = Stopwatch.StartNew();

        try
        {
            var plotSize = PlotView.GetPlotSizeMm(range);
            var handledFormulas = new HashSet<FormulaDocumentItem>();
            var statusItems = new HashSet<DocumentItem>(plotItems);
            var requestedFormulas = plotItems.OfType<FormulaDocumentItem>().ToHashSet();

            // GUIでは各Functionを独立objectとして保持するが，Plot backendは複数curveを
            // 同一requestへ渡した時にだけCurveIntersectionをsemantic sampleとして挿入する。
            // そのため表示中Functionをvariableごとにまとめて一度buildし，返ったcurveを
            // 各DocumentItemへ分配する。group buildが未対応式等で失敗した場合だけ従来の
            // 1-object BuildPlotへfallbackし，1本の不正な式が他の表示を巻き込まないようにする。
            foreach (var grouping in _document.VisibleFormulas()
                         .Where(formula => !string.IsNullOrWhiteSpace(formula.Expression)
                             && !string.IsNullOrWhiteSpace(formula.Variable))
                         .GroupBy(formula => formula.Variable, StringComparer.Ordinal))
            {
                var group = grouping.ToArray();
                if (group.Length < 2 || !group.Any(requestedFormulas.Contains))
                    continue;

                foreach (var formula in group)
                    statusItems.Add(formula);

                var groupKey = grouping.Key;
                var signature = FormulaGroupSignature(group, range, plotSize, CurrentPlotPoints);
                var keys = group.Select(formula => new FormulaPlotCacheKey(
                    formula.Expression, formula.Variable, range, plotSize.Width, plotSize.Height,
                    CurrentPlotPoints)).ToArray();
                var groupCached = !force
                    && _successfulFormulaGroupSignatures.TryGetValue(groupKey, out var previousSignature)
                    && string.Equals(previousSignature, signature, StringComparison.Ordinal)
                    && group.Select((formula, index) => formula.LastPlotKey == keys[index]).All(value => value);
                if (groupCached)
                {
                    foreach (var formula in group)
                    {
                        handledFormulas.Add(formula);
                        if (formula.HasError)
                            ++failed;
                        else if (formula.Scene is not null)
                            ++succeeded;
                        ++cached;
                    }
                    continue;
                }

                try
                {
                    var expressionSet = "{" + string.Join(",", group.Select(formula => formula.Expression)) + "}";
                    var groupedScene = await _engine.BuildPlotAsync(
                        group[0].Id,
                        expressionSet,
                        grouping.Key,
                        range.XMinimum, range.XMaximum,
                        range.YMinimum, range.YMaximum,
                        plotSize.Width, plotSize.Height,
                        plotPoints: CurrentPlotPoints,
                        cancellationToken: token);
                    if (groupedScene.Curves.Count != group.Length)
                        throw new InvalidDataException(
                            $"Grouped Plot returned {groupedScene.Curves.Count} curves for {group.Length} functions.");

                    for (var index = 0; index < group.Length; ++index)
                    {
                        var formula = group[index];
                        formula.Error = null;
                        formula.Scene = SliceFormulaGroupScene(groupedScene, groupedScene.Curves[index], formula.Id);
                        formula.LastPlotKey = keys[index];
                        handledFormulas.Add(formula);
                        ++succeeded;
                    }
                    _successfulFormulaGroupSignatures[groupKey] = signature;
                }
                catch (McepException exception)
                {
                    _successfulFormulaGroupSignatures.Remove(groupKey);
                    _eventLog.Write(
                        "PLOT",
                        $"Grouped Function plot fallback ({grouping.Key}): {exception.Error.Category}/{exception.Error.Code}: {exception.Error.Message}");
                }
                catch (InvalidDataException exception)
                {
                    _successfulFormulaGroupSignatures.Remove(groupKey);
                    _eventLog.Write("PLOT", $"Grouped Function plot fallback ({grouping.Key}): {exception.Message}");
                }
            }

            foreach (var item in plotItems)
            {
                token.ThrowIfCancellationRequested();

                switch (item)
                {
                    case FormulaDocumentItem formula when handledFormulas.Contains(formula):
                        continue;

                    case FormulaDocumentItem formula:
                    {
                        var plotKey = new FormulaPlotCacheKey(
                            formula.Expression, formula.Variable, range, plotSize.Width, plotSize.Height,
                            CurrentPlotPoints);
                        if (!force && formula.LastPlotKey == plotKey)
                        {
                            if (formula.HasError)
                                ++failed;
                            else if (formula.Scene is not null)
                                ++succeeded;
                            ++cached;
                            continue;
                        }

                        formula.Error = null;
                        if (string.IsNullOrWhiteSpace(formula.Expression)
                            || string.IsNullOrWhiteSpace(formula.Variable))
                        {
                            formula.Scene = null;
                            formula.Error = "Expression is required.";
                            formula.LastPlotKey = plotKey;
                            ++failed;
                            continue;
                        }

                        try
                        {
                            formula.Scene = await _engine.BuildPlotAsync(
                                formula.Id,
                                formula.Expression,
                                formula.Variable,
                                range.XMinimum, range.XMaximum,
                                range.YMinimum, range.YMaximum,
                                plotSize.Width, plotSize.Height,
                                plotPoints: CurrentPlotPoints,
                                cancellationToken: token);
                            formula.LastPlotKey = plotKey;
                            ++succeeded;
                        }
                        catch (McepException exception)
                        {
                            formula.Scene = null;
                            formula.Error = $"{exception.Error.Category}/{exception.Error.Code}: {exception.Error.Message}";
                            formula.LastPlotKey = plotKey;
                            ++failed;
                        }
                        break;
                    }

                    case ParametricDocumentItem parametric:
                    {
                        var plotKey = new ParametricPlotCacheKey(
                            parametric.XExpression,
                            parametric.YExpression,
                            parametric.Parameter,
                            parametric.Lower,
                            parametric.Upper,
                            range,
                            plotSize.Width,
                            plotSize.Height,
                            CurrentPlotPoints);
                        if (!force && parametric.LastPlotKey == plotKey)
                        {
                            if (parametric.HasError)
                                ++failed;
                            else if (parametric.Scene is not null)
                                ++succeeded;
                            ++cached;
                            continue;
                        }

                        parametric.Error = null;
                        if (string.IsNullOrWhiteSpace(parametric.XExpression)
                            || string.IsNullOrWhiteSpace(parametric.YExpression)
                            || string.IsNullOrWhiteSpace(parametric.Parameter)
                            || string.IsNullOrWhiteSpace(parametric.Lower)
                            || string.IsNullOrWhiteSpace(parametric.Upper))
                        {
                            parametric.Scene = null;
                            parametric.Error = "X(t), Y(t), and the parameter range are required.";
                            parametric.LastPlotKey = plotKey;
                            ++failed;
                            continue;
                        }

                        try
                        {
                            parametric.Scene = await _engine.BuildParametricPlotAsync(
                                parametric.Id,
                                parametric.XExpression,
                                parametric.YExpression,
                                parametric.Parameter,
                                parametric.Lower,
                                parametric.Upper,
                                range.XMinimum, range.XMaximum,
                                range.YMinimum, range.YMaximum,
                                plotSize.Width, plotSize.Height,
                                plotPoints: CurrentPlotPoints,
                                cancellationToken: token);
                            parametric.LastPlotKey = plotKey;
                            ++succeeded;
                        }
                        catch (McepException exception)
                        {
                            parametric.Scene = null;
                            parametric.Error = $"{exception.Error.Category}/{exception.Error.Code}: {exception.Error.Message}";
                            parametric.LastPlotKey = plotKey;
                            ++failed;
                        }
                        break;
                    }
                }
            }

            PlotView.Range = range;
            RefreshViewport();
            UpdateSelectionState();

            var segments = statusItems.Select(GetPlotScene)
                .Where(scene => scene is not null)
                .Sum(scene => scene!.Curves.Sum(curve => curve.Segments.Count));
            stopwatch.Stop();
            var cacheText = cached == 0 ? string.Empty : LF("CachedSuffix", cached);
            StatusText.Text = failed == 0
                ? LF("PlotSummarySuccess", succeeded, segments, cacheText, stopwatch.ElapsedMilliseconds)
                : LF("PlotSummaryFailed", succeeded, failed, cacheText, stopwatch.ElapsedMilliseconds);

            // Construction候補は現状Cartesian Function/Geometryのみを対象とする。
            // ParametricのGeometryQuery接続は別段階とし，既存候補だけを再評価する。
            if (_constructionCommand != ConstructionCommandKind.None)
                await RefreshCommandCandidatesAsync();
        }
        catch (OperationCanceledException)
        {
            StatusText.Text = AutoReplotEnabled
                ? L("Cancelled")
                : L("AutoReplotPaused");
        }
        catch (Exception exception)
        {
            StatusText.Text = exception.Message;
        }
        finally
        {
            _plotBusy = false;
            AddObjectButton.IsEnabled = true;
            AddFunctionButton.IsEnabled = true;
        }
    }

    private void PointerToolButton_Click(object sender, RoutedEventArgs e) => SetToolMode(PlotToolMode.Pointer);

    private void InsertFreePointMenuItem_Click(object sender, RoutedEventArgs e) => SetToolMode(PlotToolMode.Point);

    private void InsertIntersectionMenuItem_Click(object sender, RoutedEventArgs e) =>
        BeginConstructionCommand(ConstructionCommandKind.Intersection);

    private void InsertSegmentMenuItem_Click(object sender, RoutedEventArgs e) => SetToolMode(PlotToolMode.Segment);

    private void InsertLineMenuItem_Click(object sender, RoutedEventArgs e) =>
        BeginConstructionCommand(ConstructionCommandKind.LineThroughTwoPoints);

    private void InsertParallelThroughPointMenuItem_Click(object sender, RoutedEventArgs e) =>
        BeginConstructionCommand(ConstructionCommandKind.LineParallelThroughPoint);

    private void InsertPerpendicularThroughPointMenuItem_Click(object sender, RoutedEventArgs e) =>
        BeginConstructionCommand(ConstructionCommandKind.LinePerpendicularThroughPoint);

    private void InsertTangentThroughPointMenuItem_Click(object sender, RoutedEventArgs e) =>
        BeginConstructionCommand(ConstructionCommandKind.LineTangentThroughPoint);

    private void InsertCommonTangentMenuItem_Click(object sender, RoutedEventArgs e) =>
        BeginConstructionCommand(ConstructionCommandKind.LineCommonTangent);

    private void InsertCircleCenterPointMenuItem_Click(object sender, RoutedEventArgs e) => SetToolMode(PlotToolMode.Circle);

    private void InsertCircleCenterRadiusMenuItem_Click(object sender, RoutedEventArgs e) =>
        SetToolMode(PlotToolMode.CircleRadius);

    private void InsertCircleThreeConstraintsMenuItem_Click(object sender, RoutedEventArgs e) =>
        BeginConstructionCommand(ConstructionCommandKind.CircleThreeConstraints);

    private void PointToolButton_Click(object sender, RoutedEventArgs e) => SetToolMode(PlotToolMode.Point);

    private void SegmentToolButton_Click(object sender, RoutedEventArgs e) => SetToolMode(PlotToolMode.Segment);

    private void CircleToolButton_Click(object sender, RoutedEventArgs e) => SetToolMode(PlotToolMode.Circle);

    private void SetToolMode(PlotToolMode mode)
    {
        var previousMode = _toolMode;
        if (_constructionCommand != ConstructionCommandKind.None)
            EndConstructionCommand();
        _toolMode = mode;
        if (previousMode != mode)
            _eventLog.Write("UI", $"Tool: {previousMode} -> {mode}");
        _pendingConstructionPointId = null;
        PointCreatePanel.Visibility = Visibility.Collapsed;
        if (mode != PlotToolMode.CircleRadius)
        {
            _pendingCircleRadiusCenterId = null;
            CircleRadiusCreatePanel.Visibility = Visibility.Collapsed;
        }
        PlotView.ToolMode = mode;

        PointerToolButton.IsChecked = mode == PlotToolMode.Pointer;
        PointToolButton.IsChecked = mode == PlotToolMode.Point;
        SegmentToolButton.IsChecked = mode == PlotToolMode.Segment;
        CircleToolButton.IsChecked = mode is PlotToolMode.Circle or PlotToolMode.CircleRadius;
        PlotView.Cursor = mode == PlotToolMode.Pointer ? null : Cursors.Cross;

        if (mode == PlotToolMode.Point)
            ShowPointCreatePanel();
        else if (mode == PlotToolMode.CircleRadius)
            ShowCircleRadiusCreatePanel();

        StatusText.Text = mode switch
        {
            PlotToolMode.Point => L("ToolPoint"),
            PlotToolMode.Segment => L("ToolSegment"),
            PlotToolMode.Line => L("ToolLine"),
            PlotToolMode.Circle => L("ToolCircle"),
            PlotToolMode.CircleRadius => L("ToolCircleRadius"),
            _ => L("Ready")
        };
    }

    private void BeginConstructionCommand(ConstructionCommandKind command)
    {
        var selectedBeforeCommand = SelectedItems();
        SetToolMode(PlotToolMode.Pointer);
        _constructionCommand = command;
        MoveObjectUpButton.IsEnabled = false;
        MoveObjectDownButton.IsEnabled = false;
        _eventLog.Write("UI", $"Construction begin: {command}");
        _commandCandidates = Array.Empty<GeometryValue>();
        _commandCandidateIndex = -1;
        _commandNextOperandIndex = 0;
        ++_commandQueryGeneration;

        FormulaEditorPanel.Visibility = Visibility.Collapsed;
        ParametricEditorPanel.Visibility = Visibility.Collapsed;
        GeometryEditorPanel.Visibility = Visibility.Collapsed;
        NoSelectionText.Visibility = Visibility.Collapsed;
        CommandPanel.Visibility = Visibility.Visible;
        StandardCommandOperandsPanel.Visibility = command == ConstructionCommandKind.CircleThreeConstraints
            ? Visibility.Collapsed : Visibility.Visible;
        ThreeConstraintOperandsPanel.Visibility = command == ConstructionCommandKind.CircleThreeConstraints
            ? Visibility.Visible : Visibility.Collapsed;
        PlotView.CommandPreviewActive = true;
        PlotView.AxisPickingEnabled = command is ConstructionCommandKind.LineParallelThroughPoint
            or ConstructionCommandKind.LinePerpendicularThroughPoint
            or ConstructionCommandKind.CircleThreeConstraints;
        PlotView.PreviewCandidates = _commandCandidates;
        PlotView.SelectedPreviewCandidateIndex = -1;

        _loadingCommandOperands = true;
        try
        {
            switch (command)
            {
                case ConstructionCommandKind.Intersection:
                {
                    CommandTitleText.Text = L("CommandIntersectionTitle");
                    CommandInstructionText.Text = L("CommandIntersectionInstruction");
                    CommandFirstLabel.Text = L("CommandObject1");
                    CommandSecondLabel.Text = L("CommandObject2");
                    var objects = _document.Items.Where(IsIntersectionOperand).ToArray();
                    CommandFirstBox.ItemsSource = objects;
                    CommandSecondBox.ItemsSource = objects;
                    PrefillCommandOperands(objects, objects, selectedBeforeCommand);
                    break;
                }

                case ConstructionCommandKind.LineThroughTwoPoints:
                {
                    CommandTitleText.Text = L("CommandLineTwoPointsTitle");
                    CommandInstructionText.Text = L("CommandLineTwoPointsInstruction");
                    CommandFirstLabel.Text = L("CommandPoint1");
                    CommandSecondLabel.Text = L("CommandPoint2");
                    var points = PointConstructionOptions();
                    CommandFirstBox.ItemsSource = points;
                    CommandSecondBox.ItemsSource = points;
                    PrefillCommandOperands(points, points, selectedBeforeCommand);
                    break;
                }

                case ConstructionCommandKind.LineParallelThroughPoint:
                {
                    CommandTitleText.Text = L("CommandLineParallelTitle");
                    CommandInstructionText.Text = L("CommandLineParallelInstruction");
                    CommandFirstLabel.Text = L("Point");
                    CommandSecondLabel.Text = L("CommandParallelTo");
                    var points = PointConstructionOptions();
                    var supports = DirectionConstructionOptions();
                    CommandFirstBox.ItemsSource = points;
                    CommandSecondBox.ItemsSource = supports;
                    PrefillCommandOperands(points, supports, selectedBeforeCommand);
                    break;
                }

                case ConstructionCommandKind.LinePerpendicularThroughPoint:
                {
                    CommandTitleText.Text = L("CommandLinePerpendicularTitle");
                    CommandInstructionText.Text = L("CommandLinePerpendicularInstruction");
                    CommandFirstLabel.Text = L("Point");
                    CommandSecondLabel.Text = L("CommandPerpendicularTo");
                    var points = PointConstructionOptions();
                    var supports = DirectionConstructionOptions();
                    CommandFirstBox.ItemsSource = points;
                    CommandSecondBox.ItemsSource = supports;
                    PrefillCommandOperands(points, supports, selectedBeforeCommand);
                    break;
                }

                case ConstructionCommandKind.LineTangentThroughPoint:
                {
                    CommandTitleText.Text = L("CommandLineTangentTitle");
                    CommandInstructionText.Text = L("CommandLineTangentInstruction");
                    CommandFirstLabel.Text = L("Point");
                    CommandSecondLabel.Text = L("CommandTangentTo");
                    var points = PointConstructionOptions();
                    var tangents = TangentConstructionOptions();
                    CommandFirstBox.ItemsSource = points;
                    CommandSecondBox.ItemsSource = tangents;
                    PrefillCommandOperands(points, tangents, selectedBeforeCommand);
                    break;
                }

                case ConstructionCommandKind.LineCommonTangent:
                {
                    CommandTitleText.Text = L("CommandCommonTangentTitle");
                    CommandInstructionText.Text = L("CommandCommonTangentInstruction");
                    CommandFirstLabel.Text = L("CommandTangentTo1");
                    CommandSecondLabel.Text = L("CommandTangentTo2");
                    var tangents = TangentConstructionOptions();
                    CommandFirstBox.ItemsSource = tangents;
                    CommandSecondBox.ItemsSource = tangents;
                    PrefillCommandOperands(tangents, tangents, selectedBeforeCommand);
                    break;
                }

                case ConstructionCommandKind.CircleThreeConstraints:
                {
                    CommandTitleText.Text = L("CommandCircleThreeTitle");
                    CommandInstructionText.Text = L("CommandCircleThreeInstruction");
                    InitializeThreeConstraintControls(selectedBeforeCommand);
                    break;
                }
            }
        }
        finally
        {
            _loadingCommandOperands = false;
        }

        if (command == ConstructionCommandKind.CircleThreeConstraints)
            _threeConstraintNextSlot = FindNextEmptyThreeConstraintSlot();
        else
            _commandNextOperandIndex = CommandFirstBox.SelectedItem is null ? 0
                : CommandSecondBox.SelectedItem is null ? 1 : 0;
        UpdateCommandCandidateState();
        _ = RefreshCommandCandidatesAsync();
    }

    private static bool IsIntersectionOperand(DocumentItem item) => item switch
    {
        FormulaDocumentItem formula => formula.IsVisible && !formula.HasError && formula.Scene is not null,
        GeometryDocumentItem geometry => geometry.Snapshot.Status == GeometryEvaluationStatus.Defined
            && geometry.Snapshot.Value is GeometrySegmentGeometry or GeometryLineGeometry or GeometryCircleGeometry,
        _ => false
    };


    private DocumentItem[] PointConstructionOptions() => _document.Items
        .OfType<GeometryDocumentItem>()
        .Where(item => item.Snapshot.Status == GeometryEvaluationStatus.Defined
            && item.Snapshot.Value is GeometryPointGeometry)
        .Cast<DocumentItem>()
        .ToArray();

    private DocumentItem[] DirectionConstructionOptions()
    {
        var result = _document.Items.Where(item => item switch
        {
            GeometryDocumentItem geometry => geometry.Snapshot.Status == GeometryEvaluationStatus.Defined
                && geometry.Snapshot.Value is GeometryLineGeometry,
            FormulaDocumentItem formula => !string.IsNullOrWhiteSpace(formula.Expression)
                && !string.IsNullOrWhiteSpace(formula.Variable) && !formula.HasError,
            _ => false
        }).ToList();
        result.Add(_xAxisReference);
        result.Add(_yAxisReference);
        return result.ToArray();
    }

    private DocumentItem[] TangentConstructionOptions() => _document.Items
        .Where(item => item switch
        {
            GeometryDocumentItem geometry => geometry.Snapshot.Status == GeometryEvaluationStatus.Defined
                && geometry.Snapshot.Value is GeometryCircleGeometry,
            FormulaDocumentItem formula => !string.IsNullOrWhiteSpace(formula.Expression)
                && !string.IsNullOrWhiteSpace(formula.Variable) && !formula.HasError,
            _ => false
        })
        .ToArray();

    private static bool IsLinearFunctionConstruction(ConstructionCommandKind command) => command is
        ConstructionCommandKind.LineThroughTwoPoints
        or ConstructionCommandKind.LineParallelThroughPoint
        or ConstructionCommandKind.LinePerpendicularThroughPoint
        or ConstructionCommandKind.LineTangentThroughPoint
        or ConstructionCommandKind.LineCommonTangent;

    private ComboBox[] ThreeConstraintTypeBoxes() =>
        [CircleConstraint1TypeBox, CircleConstraint2TypeBox, CircleConstraint3TypeBox];

    private ComboBox[] ThreeConstraintObjectBoxes() =>
        [CircleConstraint1ObjectBox, CircleConstraint2ObjectBox, CircleConstraint3ObjectBox];

    private TextBox[] ThreeConstraintRadiusBoxes() =>
        [CircleConstraint1RadiusBox, CircleConstraint2RadiusBox, CircleConstraint3RadiusBox];

    private DocumentItem[] ThreeConstraintPointOptions() => _document.Items
        .OfType<GeometryDocumentItem>()
        .Where(item => item.Snapshot.Status == GeometryEvaluationStatus.Defined
            && item.Snapshot.Value is GeometryPointGeometry)
        .Cast<DocumentItem>()
        .ToArray();

    private DocumentItem[] ThreeConstraintTangentOptions()
    {
        var result = _document.Items.Where(item => item switch
        {
            GeometryDocumentItem geometry => geometry.Snapshot.Status == GeometryEvaluationStatus.Defined
                && geometry.Snapshot.Value is GeometryLineGeometry or GeometryCircleGeometry,
            FormulaDocumentItem formula => !string.IsNullOrWhiteSpace(formula.Expression)
                && !string.IsNullOrWhiteSpace(formula.Variable) && !formula.HasError,
            _ => false
        }).ToList();
        result.Add(_xAxisReference);
        result.Add(_yAxisReference);
        return result.ToArray();
    }

    private void InitializeThreeConstraintControls(IReadOnlyList<DocumentItem> selectedBeforeCommand)
    {
        _loadingThreeConstraintControls = true;
        try
        {
            var kinds = Enum.GetValues<CircleThreeConstraintKind>();
            var typeBoxes = ThreeConstraintTypeBoxes();
            var objectBoxes = ThreeConstraintObjectBoxes();
            var radiusBoxes = ThreeConstraintRadiusBoxes();
            for (var index = 0; index < 3; ++index)
            {
                typeBoxes[index].ItemsSource = kinds;
                typeBoxes[index].SelectedIndex = -1;
                objectBoxes[index].ItemsSource = null;
                objectBoxes[index].SelectedItem = null;
                objectBoxes[index].Visibility = Visibility.Visible;
                radiusBoxes[index].Clear();
                radiusBoxes[index].Visibility = Visibility.Collapsed;
            }

            var slot = 0;
            foreach (var item in selectedBeforeCommand)
            {
                if (slot >= 3)
                    break;
                if (!TrySetThreeConstraintSlotFromItem(slot, item, advance: false))
                    continue;
                ++slot;
            }
        }
        finally
        {
            _loadingThreeConstraintControls = false;
        }
        _threeConstraintNextSlot = FindNextEmptyThreeConstraintSlot();
    }

    private bool TrySetThreeConstraintSlotFromItem(int slot, DocumentItem item, bool advance = true)
    {
        if (slot < 0 || slot >= 3)
            return false;

        CircleThreeConstraintKind kind;
        if (item is GeometryDocumentItem geometry
            && geometry.Snapshot.Status == GeometryEvaluationStatus.Defined)
        {
            if (geometry.Snapshot.Value is GeometryPointGeometry)
                kind = CircleThreeConstraintKind.Point;
            else if (geometry.Snapshot.Value is GeometryLineGeometry or GeometryCircleGeometry)
                kind = CircleThreeConstraintKind.Tangent;
            else
                return false;
        }
        else if (item is FormulaDocumentItem formula
            && !string.IsNullOrWhiteSpace(formula.Expression)
            && !string.IsNullOrWhiteSpace(formula.Variable) && !formula.HasError)
        {
            kind = CircleThreeConstraintKind.Tangent;
        }
        else if (item is ConstructionAxisReferenceItem)
        {
            kind = CircleThreeConstraintKind.Tangent;
        }
        else
        {
            return false;
        }

        var typeBoxes = ThreeConstraintTypeBoxes();
        var objectBoxes = ThreeConstraintObjectBoxes();
        var previousLoading = _loadingThreeConstraintControls;
        _loadingThreeConstraintControls = true;
        try
        {
            typeBoxes[slot].SelectedItem = kind;
            UpdateThreeConstraintSlotUi(slot);
            objectBoxes[slot].SelectedItem = item;
        }
        finally
        {
            _loadingThreeConstraintControls = previousLoading;
        }
        if (advance)
            _threeConstraintNextSlot = FindNextEmptyThreeConstraintSlot((slot + 1) % 3);
        return true;
    }

    private void UpdateThreeConstraintSlotUi(int slot)
    {
        var typeBoxes = ThreeConstraintTypeBoxes();
        var objectBoxes = ThreeConstraintObjectBoxes();
        var radiusBoxes = ThreeConstraintRadiusBoxes();
        var objectBox = objectBoxes[slot];
        var radiusBox = radiusBoxes[slot];
        var previousSelection = objectBox.SelectedItem;

        if (typeBoxes[slot].SelectedItem is not CircleThreeConstraintKind kind)
        {
            objectBox.ItemsSource = null;
            objectBox.SelectedItem = null;
            objectBox.Visibility = Visibility.Visible;
            radiusBox.Visibility = Visibility.Collapsed;
            return;
        }

        if (kind == CircleThreeConstraintKind.Radius)
        {
            objectBox.ItemsSource = null;
            objectBox.SelectedItem = null;
            objectBox.Visibility = Visibility.Collapsed;
            radiusBox.Visibility = Visibility.Visible;
            return;
        }

        var options = kind == CircleThreeConstraintKind.Point
            ? ThreeConstraintPointOptions()
            : ThreeConstraintTangentOptions();
        objectBox.ItemsSource = options;
        objectBox.Visibility = Visibility.Visible;
        radiusBox.Visibility = Visibility.Collapsed;
        if (previousSelection is not null && options.Contains(previousSelection))
            objectBox.SelectedItem = previousSelection;
        else
            objectBox.SelectedItem = null;
    }

    private int FindNextEmptyThreeConstraintSlot(int start = 0)
    {
        var typeBoxes = ThreeConstraintTypeBoxes();
        var objectBoxes = ThreeConstraintObjectBoxes();
        var radiusBoxes = ThreeConstraintRadiusBoxes();
        for (var offset = 0; offset < 3; ++offset)
        {
            var index = (start + offset) % 3;
            if (typeBoxes[index].SelectedItem is not CircleThreeConstraintKind kind)
                return index;
            if (kind == CircleThreeConstraintKind.Radius)
            {
                if (string.IsNullOrWhiteSpace(radiusBoxes[index].Text))
                    return index;
            }
            else if (objectBoxes[index].SelectedItem is null)
            {
                return index;
            }
        }
        return start % 3;
    }

    private bool TryBuildThreeConstraintInputs(
        out IReadOnlyList<CircleThreeConstraintInput> constraints,
        out string message)
    {
        var result = new List<CircleThreeConstraintInput>(3);
        var typeBoxes = ThreeConstraintTypeBoxes();
        var objectBoxes = ThreeConstraintObjectBoxes();
        var radiusBoxes = ThreeConstraintRadiusBoxes();
        var radiusCount = 0;
        var usedObjects = new HashSet<ulong>();

        for (var index = 0; index < 3; ++index)
        {
            if (typeBoxes[index].SelectedItem is not CircleThreeConstraintKind kind)
            {
                constraints = Array.Empty<CircleThreeConstraintInput>();
                message = LF("SelectConstraint", index + 1);
                return false;
            }

            if (kind == CircleThreeConstraintKind.Radius)
            {
                ++radiusCount;
                var source = radiusBoxes[index].Text.Trim();
                if (source.Length == 0)
                {
                    constraints = Array.Empty<CircleThreeConstraintInput>();
                    message = LF("EnterRadiusConstraint", index + 1);
                    return false;
                }
                result.Add(new CircleThreeConstraintInput(kind, RadiusSource: source));
                continue;
            }

            if (objectBoxes[index].SelectedItem is not DocumentItem selected)
            {
                constraints = Array.Empty<CircleThreeConstraintInput>();
                message = LF("SelectObjectConstraint", index + 1);
                return false;
            }
            if (!usedObjects.Add(selected.Id))
            {
                constraints = Array.Empty<CircleThreeConstraintInput>();
                message = L("UseDistinctObjects");
                return false;
            }

            if (kind == CircleThreeConstraintKind.Point)
            {
                if (selected is not GeometryDocumentItem pointGeometry
                    || pointGeometry.Snapshot.Value is not GeometryPointGeometry)
                {
                    constraints = Array.Empty<CircleThreeConstraintInput>();
                    message = LF("ConstraintRequiresPoint", index + 1);
                    return false;
                }
                result.Add(new CircleThreeConstraintInput(kind, pointGeometry.Id));
                continue;
            }

            if (kind == CircleThreeConstraintKind.Tangent)
            {
                if (selected is GeometryDocumentItem tangentGeometry
                    && tangentGeometry.Snapshot.Value is GeometryLineGeometry or GeometryCircleGeometry)
                {
                    result.Add(new CircleThreeConstraintInput(kind, tangentGeometry.Id));
                    continue;
                }
                if (selected is FormulaDocumentItem formula)
                {
                    result.Add(new CircleThreeConstraintInput(
                        kind, FormulaSource: formula.Expression, Variable: formula.Variable));
                    continue;
                }
                if (selected is ConstructionAxisReferenceItem axis)
                {
                    result.Add(new CircleThreeConstraintInput(
                        kind, ExplicitLine: axis.AsLineGeometry()));
                    continue;
                }

                constraints = Array.Empty<CircleThreeConstraintInput>();
                message = LF("ConstraintRequiresTangentObject", index + 1);
                return false;
            }

            constraints = Array.Empty<CircleThreeConstraintInput>();
            message = LF("ConstraintUnsupported", index + 1);
            return false;
        }

        if (radiusCount > 1)
        {
            constraints = Array.Empty<CircleThreeConstraintInput>();
            message = L("OnlyOneRadius");
            return false;
        }
        constraints = result;
        message = string.Empty;
        return true;
    }

    private int ThreeConstraintControlIndex(object sender)
    {
        var typeBoxes = ThreeConstraintTypeBoxes();
        var objectBoxes = ThreeConstraintObjectBoxes();
        var radiusBoxes = ThreeConstraintRadiusBoxes();
        for (var index = 0; index < 3; ++index)
            if (ReferenceEquals(sender, typeBoxes[index]) || ReferenceEquals(sender, objectBoxes[index])
                || ReferenceEquals(sender, radiusBoxes[index]))
                return index;
        return -1;
    }

    private async void CircleConstraintTypeBox_SelectionChanged(object sender, SelectionChangedEventArgs e)
    {
        if (_loadingThreeConstraintControls || _constructionCommand != ConstructionCommandKind.CircleThreeConstraints)
            return;
        var index = ThreeConstraintControlIndex(sender);
        if (index < 0)
            return;
        _loadingThreeConstraintControls = true;
        try
        {
            UpdateThreeConstraintSlotUi(index);
        }
        finally
        {
            _loadingThreeConstraintControls = false;
        }
        _threeConstraintNextSlot = index;
        await RefreshCommandCandidatesAsync();
    }

    private async void CircleConstraintObjectBox_SelectionChanged(object sender, SelectionChangedEventArgs e)
    {
        if (_loadingThreeConstraintControls || _constructionCommand != ConstructionCommandKind.CircleThreeConstraints)
            return;
        var index = ThreeConstraintControlIndex(sender);
        if (index >= 0)
            _threeConstraintNextSlot = FindNextEmptyThreeConstraintSlot((index + 1) % 3);
        await RefreshCommandCandidatesAsync();
    }

    private async void CircleConstraintRadiusBox_KeyDown(object sender, KeyEventArgs e)
    {
        if (e.Key != Key.Enter || _constructionCommand != ConstructionCommandKind.CircleThreeConstraints)
            return;
        e.Handled = true;
        var index = ThreeConstraintControlIndex(sender);
        if (index >= 0)
            _threeConstraintNextSlot = FindNextEmptyThreeConstraintSlot((index + 1) % 3);
        await RefreshCommandCandidatesAsync();
    }

    private async void CircleConstraintRadiusBox_LostKeyboardFocus(object sender, KeyboardFocusChangedEventArgs e)
    {
        if (_loadingThreeConstraintControls || _constructionCommand != ConstructionCommandKind.CircleThreeConstraints)
            return;
        await RefreshCommandCandidatesAsync();
    }

    private void PrefillCommandOperands(
        IReadOnlyList<DocumentItem> firstOptions,
        IReadOnlyList<DocumentItem> secondOptions,
        IReadOnlyList<DocumentItem> selected)
    {
        var first = selected.FirstOrDefault(firstOptions.Contains);
        var second = selected.FirstOrDefault(item => !ReferenceEquals(item, first) && secondOptions.Contains(item));
        CommandFirstBox.SelectedItem = first;
        CommandSecondBox.SelectedItem = second;
    }

    private static bool TryPointConstraint(
        DocumentItem item,
        out LinearFunctionConstraintInput constraint)
    {
        if (item is GeometryDocumentItem point
            && point.Snapshot.Status == GeometryEvaluationStatus.Defined
            && point.Snapshot.Value is GeometryPointGeometry)
        {
            constraint = new LinearFunctionConstraintInput(
                LinearFunctionConstraintKind.Point, PointObjectId: point.Id);
            return true;
        }
        constraint = null!;
        return false;
    }

    private static bool TryLineSupport(DocumentItem item, out LineSupportInput support)
    {
        switch (item)
        {
            case GeometryDocumentItem geometry:
                support = new LineSupportInput(LineSupportKind.GeometryObject, ObjectId: geometry.Id);
                return true;
            case FormulaDocumentItem formula:
                support = new LineSupportInput(
                    LineSupportKind.Formula,
                    FormulaSource: formula.Expression,
                    Variable: formula.Variable);
                return true;
            case ConstructionAxisReferenceItem axis:
                support = new LineSupportInput(
                    axis.Axis == ConstructionAxisKind.X ? LineSupportKind.XAxis : LineSupportKind.YAxis);
                return true;
            default:
                support = null!;
                return false;
        }
    }

    private bool TryBuildLinearFunctionConstraints(
        DocumentItem first,
        DocumentItem second,
        out IReadOnlyList<LinearFunctionConstraintInput> constraints,
        out string message)
    {
        constraints = Array.Empty<LinearFunctionConstraintInput>();
        message = string.Empty;

        switch (_constructionCommand)
        {
            case ConstructionCommandKind.LineThroughTwoPoints:
                if (!TryPointConstraint(first, out var firstPoint)
                    || !TryPointConstraint(second, out var secondPoint))
                {
                    message = L("TwoPointObjectsRequired");
                    return false;
                }
                if (first.Id == second.Id)
                {
                    message = L("SelectDifferentPoints");
                    return false;
                }
                constraints = [firstPoint, secondPoint];
                return true;

            case ConstructionCommandKind.LineParallelThroughPoint:
            case ConstructionCommandKind.LinePerpendicularThroughPoint:
            case ConstructionCommandKind.LineTangentThroughPoint:
                if (!TryPointConstraint(first, out var point))
                {
                    message = L("FirstOperandPoint");
                    return false;
                }
                if (!TryLineSupport(second, out var support))
                {
                    message = L("SecondOperandLineReference");
                    return false;
                }
                var kind = _constructionCommand switch
                {
                    ConstructionCommandKind.LineParallelThroughPoint => LinearFunctionConstraintKind.Parallel,
                    ConstructionCommandKind.LinePerpendicularThroughPoint => LinearFunctionConstraintKind.Perpendicular,
                    _ => LinearFunctionConstraintKind.Tangent
                };
                constraints = [point, new LinearFunctionConstraintInput(kind, Support: support)];
                return true;

            case ConstructionCommandKind.LineCommonTangent:
                if (first.Id == second.Id)
                {
                    message = L("SelectDifferentTangentTargets");
                    return false;
                }
                if (!TryLineSupport(first, out var firstSupport)
                    || !TryLineSupport(second, out var secondSupport))
                {
                    message = L("TangentTargetsRequired");
                    return false;
                }
                constraints =
                [
                    new LinearFunctionConstraintInput(
                        LinearFunctionConstraintKind.Tangent, Support: firstSupport),
                    new LinearFunctionConstraintInput(
                        LinearFunctionConstraintKind.Tangent, Support: secondSupport)
                ];
                return true;

            default:
                message = L("NotLinearConstruction");
                return false;
        }
    }

    private bool TryAssignCommandOperand(DocumentItem item)
    {
        if (_constructionCommand == ConstructionCommandKind.None)
            return false;

        if (_constructionCommand == ConstructionCommandKind.CircleThreeConstraints)
        {
            var slot = Math.Clamp(_threeConstraintNextSlot, 0, 2);
            if (!TrySetThreeConstraintSlotFromItem(slot, item))
            {
                StatusText.Text = L("CircleConstraintInvalid");
                return false;
            }
            _eventLog.Write("UI", $"Construction operand: {_constructionCommand} slot={slot + 1} item={DescribeDocumentItem(item)}");
            _ = RefreshCommandCandidatesAsync();
            return true;
        }

        var firstAccepts = CommandFirstBox.Items.Contains(item);
        var secondAccepts = CommandSecondBox.Items.Contains(item);
        if (!firstAccepts && !secondAccepts)
        {
            StatusText.Text = L("InvalidCommandObject");
            return false;
        }

        var target = _commandNextOperandIndex;
        if (target == 0 && !firstAccepts)
            target = 1;
        else if (target == 1 && !secondAccepts)
            target = 0;
        if ((target == 0 && !firstAccepts) || (target == 1 && !secondAccepts))
            return false;

        _loadingCommandOperands = true;
        try
        {
            if (target == 0)
                CommandFirstBox.SelectedItem = item;
            else
                CommandSecondBox.SelectedItem = item;
        }
        finally
        {
            _loadingCommandOperands = false;
        }

        _commandNextOperandIndex = target == 0 ? 1 : 0;
        _eventLog.Write("UI", $"Construction operand: {_constructionCommand} slot={target + 1} item={DescribeDocumentItem(item)}");
        _ = RefreshCommandCandidatesAsync();
        return true;
    }

    private void PlotView_ObjectClicked(object? sender, PlotObjectClickEventArgs e)
    {
        if (_constructionCommand == ConstructionCommandKind.None)
            return;
        var item = _document.Items.FirstOrDefault(candidate => candidate.Id == e.ObjectId)
            ?? (e.ObjectId == _xAxisReference.Id ? _xAxisReference : null)
            ?? (e.ObjectId == _yAxisReference.Id ? _yAxisReference : null);
        if (item is not null)
            TryAssignCommandOperand(item);
    }

    private async void CommandOperand_SelectionChanged(object sender, SelectionChangedEventArgs e)
    {
        if (_loadingCommandOperands || _constructionCommand == ConstructionCommandKind.None)
            return;
        _commandNextOperandIndex = ReferenceEquals(sender, CommandFirstBox) ? 1 : 0;
        await RefreshCommandCandidatesAsync();
    }

    private async Task RefreshCommandCandidatesAsync()
    {
        if (_constructionCommand == ConstructionCommandKind.None || _engine.Hello is null)
            return;
        if (_constructionCommand == ConstructionCommandKind.CircleThreeConstraints)
        {
            await RefreshThreeConstraintCircleCandidatesAsync();
            return;
        }
        if (CommandFirstBox.SelectedItem is not DocumentItem first
            || CommandSecondBox.SelectedItem is not DocumentItem second)
        {
            SetCommandCandidates(Array.Empty<GeometryValue>(), L("SelectBothOperands"));
            return;
        }
        if (_constructionCommand == ConstructionCommandKind.Intersection && first.Id == second.Id)
        {
            SetCommandCandidates(Array.Empty<GeometryValue>(), L("SelectDifferentObjects"));
            return;
        }
        if (IsLinearFunctionConstruction(_constructionCommand)
            && !TryBuildLinearFunctionConstraints(first, second, out _, out var lineMessage))
        {
            SetCommandCandidates(Array.Empty<GeometryValue>(), lineMessage);
            return;
        }

        var generation = ++_commandQueryGeneration;
        CommandSolutionText.Text = L("Calculating");
        CommandApplyButton.IsEnabled = false;
        CommandOkButton.IsEnabled = false;
        PreviousSolutionButton.IsEnabled = false;
        NextSolutionButton.IsEnabled = false;

        try
        {
            IReadOnlyList<GeometryValue> candidates;
            if (IsLinearFunctionConstruction(_constructionCommand))
            {
                if (!TryBuildLinearFunctionConstraints(first, second, out var constraints, out var message))
                {
                    SetCommandCandidates(Array.Empty<GeometryValue>(), message);
                    return;
                }

                var result = await _engine.QueryLinearFunctionConstructionAsync(
                    constraints, PlotView.Range);
                candidates = result.Candidates.Where(candidate => candidate is GeometryLineGeometry).ToArray();
                if (result.HasDegenerateFamilies)
                {
                    StatusText.Text = candidates.Count == 0
                        ? L("LineFamilyNone")
                        : L("LineFamilyPartial");
                }
                else if (result.Quality == GeometryQueryQuality.ExactIncomplete)
                {
                    StatusText.Text = candidates.Count == 0
                        ? L("LineExactIncompleteNone")
                        : L("LineExactIncompletePartial");
                }
            }
            else if (_constructionCommand == ConstructionCommandKind.Intersection)
            {
                if (first is GeometryDocumentItem firstGeometry && second is GeometryDocumentItem secondGeometry)
                {
                    try
                    {
                        var result = await _engine.QueryIntersectionsAsync(firstGeometry.Id, secondGeometry.Id);
                        candidates = FilterPointCandidatesToCurrentView(result.Candidates);
                    }
                    catch (McepException exception) when (
                        exception.Error.Category == McepErrorCategory.Geometry
                        && exception.Error.Code.Contains("Unresolved", StringComparison.OrdinalIgnoreCase))
                    {
                        candidates = ViewportIntersectionCandidates(first, second);
                        if (candidates.Count != 0)
                            StatusText.Text = L("IntersectionViewportFallback");
                    }
                }
                else if (first is FormulaDocumentItem firstFormula
                    && second is FormulaDocumentItem secondFormula
                    && string.Equals(firstFormula.Variable, secondFormula.Variable, StringComparison.Ordinal))
                {
                    // CoreのSolve結果を優先する。有限解に加え，x=a*k+b の
                    // 整数周期解族はEngine側で現在viewportへexactに有限展開する。
                    // 一般に有限列挙できない解集合だけ表示curve交差へfallbackする。
                    try
                    {
                        var exact = await _engine.QueryFormulaIntersectionsAsync(
                            firstFormula.Expression,
                            secondFormula.Expression,
                            firstFormula.Variable,
                            PlotView.Range);
                        candidates = FilterPointCandidatesToCurrentView(exact.Candidates);
                    }
                    catch (McepException)
                    {
                        // Exact Solveはfast pathであり，未対応・resource limit等で
                        // 表示済みcurve同士の交点まで失わせない。
                        candidates = Array.Empty<GeometryValue>();
                    }
                    if (candidates.Count == 0)
                    {
                        candidates = ViewportIntersectionCandidates(first, second);
                        if (candidates.Count != 0)
                            StatusText.Text = L("IntersectionVisibleFallback");
                    }
                }
                else if ((first is FormulaDocumentItem && second is GeometryDocumentItem)
                    || (first is GeometryDocumentItem && second is FormulaDocumentItem))
                {
                    var formula = first as FormulaDocumentItem ?? (FormulaDocumentItem)second;
                    var geometry = first as GeometryDocumentItem ?? (GeometryDocumentItem)second;

                    // Formula-Line / Formula-Circleは表示polylineを近接判定せず，
                    // Coreへexact equationとして渡す。特に接線FormulaとCircleは
                    // 二重根をexactに1点として得られる。
                    if (geometry.Snapshot.Kind is GeometryObjectKind.Line or GeometryObjectKind.Circle)
                    {
                        try
                        {
                            var exact = await _engine.QueryFormulaGeometryIntersectionsAsync(
                                formula.Expression, formula.Variable, geometry.Id, PlotView.Range);
                            candidates = FilterPointCandidatesToCurrentView(exact.Candidates);
                        }
                        catch (McepException)
                        {
                            candidates = Array.Empty<GeometryValue>();
                        }
                    }
                    else
                    {
                        candidates = Array.Empty<GeometryValue>();
                    }

                    if (candidates.Count == 0)
                        candidates = ViewportIntersectionCandidates(first, second);
                }
                else
                {
                    candidates = ViewportIntersectionCandidates(first, second);
                }
            }
            else
            {
                candidates = Array.Empty<GeometryValue>();
            }

            if (generation != _commandQueryGeneration)
                return;
            SetCommandCandidates(candidates,
                _constructionCommand == ConstructionCommandKind.Intersection
                    ? L("NoIntersectionView")
                    : IsLinearFunctionConstruction(_constructionCommand)
                        ? L("NoLinearFunctionSolution")
                        : L("NoSolution"));
        }
        catch (McepException exception)
        {
            if (generation != _commandQueryGeneration)
                return;
            SetCommandCandidates(Array.Empty<GeometryValue>(), exception.Error.Message);
            StatusText.Text = $"{exception.Error.Category}/{exception.Error.Code}: {exception.Error.Message}";
        }
        catch (Exception exception)
        {
            if (generation != _commandQueryGeneration)
                return;
            SetCommandCandidates(Array.Empty<GeometryValue>(), exception.Message);
            StatusText.Text = exception.Message;
        }
    }

    private async Task RefreshThreeConstraintCircleCandidatesAsync()
    {
        _commandQueryCancellation?.Cancel();
        _commandQueryCancellation?.Dispose();
        _commandQueryCancellation = null;
        if (!TryBuildThreeConstraintInputs(out var constraints, out var message))
        {
            SetCommandCandidates(Array.Empty<GeometryValue>(), message);
            return;
        }

        var generation = ++_commandQueryGeneration;
        CommandSolutionText.Text = L("Calculating");
        CommandApplyButton.IsEnabled = false;
        CommandOkButton.IsEnabled = false;
        PreviousSolutionButton.IsEnabled = false;
        NextSolutionButton.IsEnabled = false;
        // Engine側のFormula探索上限3秒に，IPCとmaterializeの余裕を与える。
        var cancellation = new CancellationTokenSource(TimeSpan.FromSeconds(4));
        _commandQueryCancellation = cancellation;
        try
        {
            var result = await _engine.QueryCirclesFromThreeConstraintsAsync(
                constraints, PlotView.Range, cancellation.Token);
            if (generation != _commandQueryGeneration)
                return;
            var circles = result.Candidates.Where(candidate => candidate is GeometryCircleGeometry).ToArray();
            var emptyMessage = result.HasDegenerateFamilies
                ? L("CircleFamilyNoIsolated")
                : result.Quality == GeometryQueryQuality.RefinedNumericIncomplete
                    ? L("CircleBoundedNone")
                    : L("CircleNoSolution");
            SetCommandCandidates(circles, emptyMessage);
            if (result.HasDegenerateFamilies)
                StatusText.Text = circles.Length == 0
                    ? L("CircleFamilyChangeConstraint")
                    : L("CircleFamilyPartial");
            else if (result.Quality == GeometryQueryQuality.RefinedNumeric)
                StatusText.Text = L("TangentFamiliesShowing");
            else if (result.Quality == GeometryQueryQuality.RefinedNumericIncomplete)
                StatusText.Text = circles.Length == 0
                    ? L("CircleBoundedNotProof")
                    : L("CircleBoundedPartial");
        }
        catch (OperationCanceledException) when (cancellation.IsCancellationRequested)
        {
            if (generation == _commandQueryGeneration)
                SetCommandCandidates(Array.Empty<GeometryValue>(), L("CircleSearchCancelled"));
        }
        catch (McepException exception)
        {
            if (generation != _commandQueryGeneration)
                return;
            SetCommandCandidates(Array.Empty<GeometryValue>(), exception.Error.Message);
            StatusText.Text = $"{exception.Error.Category}/{exception.Error.Code}: {exception.Error.Message}";
        }
        catch (Exception exception)
        {
            if (generation != _commandQueryGeneration)
                return;
            SetCommandCandidates(Array.Empty<GeometryValue>(), exception.Message);
            StatusText.Text = exception.Message;
        }
        finally
        {
            if (ReferenceEquals(_commandQueryCancellation, cancellation))
                _commandQueryCancellation = null;
            cancellation.Dispose();
        }
    }

    private IReadOnlyList<GeometryValue> ViewportIntersectionCandidates(DocumentItem first, DocumentItem second)
    {
        var points = PlotView.FindVisibleIntersections(first, second);
        return points.Select(point => (GeometryValue)new GeometryPointGeometry(
            new GeometryPointValue(
                new GeometryScalar(QuantizeCoordinate(point.X), point.X),
                new GeometryScalar(QuantizeCoordinate(point.Y), point.Y))))
            .ToArray();
    }

    private IReadOnlyList<GeometryValue> FilterPointCandidatesToCurrentView(
        IReadOnlyList<GeometryValue> candidates)
    {
        var range = PlotView.Range;
        return candidates.Where(candidate =>
        {
            if (candidate is not GeometryPointGeometry point
                || point.Point.X.Approximation is not { } x
                || point.Point.Y.Approximation is not { } y)
                return false;
            return x >= range.XMinimum && x <= range.XMaximum
                && y >= range.YMinimum && y <= range.YMaximum;
        }).ToArray();
    }

    private void SetCommandCandidates(IReadOnlyList<GeometryValue> candidates, string? emptyMessage = null)
    {
        _commandCandidates = candidates;
        _commandCandidateIndex = candidates.Count == 0 ? -1 : 0;
        PlotView.PreviewCandidates = candidates;
        PlotView.SelectedPreviewCandidateIndex = _commandCandidateIndex;
        UpdateCommandCandidateState(emptyMessage);
    }

    private void UpdateCommandCandidateState(string? emptyMessage = null)
    {
        var count = _commandCandidates.Count;
        if (count == 0)
            CommandSolutionText.Text = emptyMessage ?? L("NoSolution");
        else
            CommandSolutionText.Text = LF("SolutionCounter", _commandCandidateIndex + 1, count);

        var hasCandidate = _commandCandidateIndex >= 0 && _commandCandidateIndex < count;
        CommandApplyButton.IsEnabled = hasCandidate && !_committingCommand;
        CommandOkButton.IsEnabled = hasCandidate && !_committingCommand;
        PreviousSolutionButton.IsEnabled = count > 1 && !_committingCommand;
        NextSolutionButton.IsEnabled = count > 1 && !_committingCommand;
        PlotView.SelectedPreviewCandidateIndex = _commandCandidateIndex;
    }

    private void PreviousSolutionButton_Click(object sender, RoutedEventArgs e) => CycleCommandCandidate(-1);

    private void NextSolutionButton_Click(object sender, RoutedEventArgs e) => CycleCommandCandidate(1);

    private void CycleCommandCandidate(int delta)
    {
        if (_commandCandidates.Count <= 1)
            return;
        _commandCandidateIndex = (_commandCandidateIndex + delta + _commandCandidates.Count) % _commandCandidates.Count;
        _eventLog.Write("UI", $"Construction candidate: {_constructionCommand} {_commandCandidateIndex + 1}/{_commandCandidates.Count}");
        UpdateCommandCandidateState();
    }

    private void PlotView_CandidateClicked(object? sender, PlotCandidateClickEventArgs e)
    {
        if (_constructionCommand == ConstructionCommandKind.None
            || e.CandidateIndex < 0 || e.CandidateIndex >= _commandCandidates.Count)
            return;
        _commandCandidateIndex = e.CandidateIndex;
        _eventLog.Write("UI", $"Construction candidate clicked: {_constructionCommand} {_commandCandidateIndex + 1}/{_commandCandidates.Count}");
        UpdateCommandCandidateState();
    }

    private async void PlotView_MiddleClickConfirmed(object? sender, EventArgs e)
    {
        if (_constructionCommand == ConstructionCommandKind.None)
            return;
        await CommitCommandCandidateAsync(closeAfterCommit: true);
    }

    private async void CommandApplyButton_Click(object sender, RoutedEventArgs e) =>
        await CommitCommandCandidateAsync(closeAfterCommit: false);

    private async void CommandOkButton_Click(object sender, RoutedEventArgs e) =>
        await CommitCommandCandidateAsync(closeAfterCommit: true);

    private void CommandCancelButton_Click(object sender, RoutedEventArgs e)
    {
        _eventLog.Write("UI", $"Construction cancel: {_constructionCommand}");
        EndConstructionCommand();
    }

    private async Task CommitCommandCandidateAsync(bool closeAfterCommit)
    {
        if (_committingCommand || _engine.Hello is null
            || _commandCandidateIndex < 0 || _commandCandidateIndex >= _commandCandidates.Count)
            return;

        _committingCommand = true;
        _eventLog.Write("UI", $"Construction commit: {_constructionCommand} candidate={_commandCandidateIndex + 1}/{_commandCandidates.Count} close={closeAfterCommit}");
        UpdateCommandCandidateState();
        try
        {
            var candidate = _commandCandidates[_commandCandidateIndex];
            DocumentItem? created = null;

            if (candidate is GeometryPointGeometry point)
            {
                var objectId = _document.AllocateObjectId();
                var result = await _engine.AddFreePointAsync(
                    objectId, point.Point.X.ExactSource, point.Point.Y.ExactSource);
                ApplyGeometryMutation(result);
                RefreshViewport();
                created = FindGeometryItem(objectId);
                StatusText.Text = L("IntersectionCreated");
            }
            else if (candidate is GeometryLineGeometry line
                && IsLinearFunctionConstruction(_constructionCommand))
            {
                if (!CanRepresentAsFunction(line))
                    throw new InvalidOperationException(
                        L("VerticalLineNotFunction"));

                var formula = _document.AddFormula(LineFunctionExpression(line), "x");
                // 直線constructionの結果はGeometry Lineではなく通常の一次Formulaへ統一する。
                // Auto Replot停止中でも，新規Formula自身だけは現在viewportで一度描画する。
                await PlotItemsAsync([formula], selectedOnly: true, force: false);
                created = formula;
                StatusText.Text = AutoReplotEnabled
                    ? LF("LineCreated", formula.FunctionName)
                    : LF("LineCreatedPaused", formula.FunctionName);
            }
            else if (candidate is GeometryCircleGeometry circle
                && _constructionCommand == ConstructionCommandKind.CircleThreeConstraints)
            {
                var centerId = _document.AllocateObjectId();
                var centerResult = await _engine.AddFreePointAsync(
                    centerId, circle.Center.X.ExactSource, circle.Center.Y.ExactSource);
                ApplyGeometryMutation(centerResult);

                var circleId = _document.AllocateObjectId();
                try
                {
                    var radiusSource = $"sqrt[({circle.RadiusSquared.ExactSource})]";
                    var circleResult = await _engine.AddCircleByCenterRadiusAsync(
                        circleId, centerId, radiusSource);
                    ApplyGeometryMutation(circleResult);
                    RefreshViewport();
                    created = FindGeometryItem(circleId);
                    StatusText.Text = L("CircleThreeCreated");
                }
                catch
                {
                    try
                    {
                        var cleanup = await _engine.EraseGeometryCascadeAsync(centerId);
                        ApplyGeometryMutation(cleanup);
                    }
                    catch
                    {
                        // 元の例外を優先する。
                    }
                    throw;
                }
            }
            else
            {
                throw new InvalidOperationException(L("CandidateCannotMaterialize"));
            }

            if (closeAfterCommit)
            {
                EndConstructionCommand(restoreEditor: false);
                if (created is not null)
                    SelectSingleItem(created);
                else
                    UpdateSelectionState();
            }
        }
        catch (McepException exception)
        {
            StatusText.Text = $"{exception.Error.Category}/{exception.Error.Code}: {exception.Error.Message}";
        }
        catch (Exception exception)
        {
            StatusText.Text = exception.Message;
        }
        finally
        {
            _committingCommand = false;
            if (_constructionCommand != ConstructionCommandKind.None)
                UpdateCommandCandidateState();
        }
    }

    private static bool CanRepresentAsFunction(GeometryLineGeometry line)
    {
        if (line.First.X.Approximation is not { } x1 || line.Second.X.Approximation is not { } x2)
            return false;
        var scale = Math.Max(1.0, Math.Max(Math.Abs(x1), Math.Abs(x2)));
        return Math.Abs(x2 - x1) > 1e-12 * scale;
    }

    private static string LineFunctionExpression(GeometryLineGeometry line)
    {
        var x1 = line.First.X.ExactSource;
        var y1 = line.First.Y.ExactSource;
        var x2 = line.Second.X.ExactSource;
        var y2 = line.Second.Y.ExactSource;

        // Engineの接線queryは非垂直線をx=0,1上の二点へcanonicalizeして返す。
        // この場合は一般二点式へ戻さず，分母とx-offsetを最初から除いた形で保持する。
        // 巨大なexact tangent point同士の差商を毎回simplifyする必要がなくなる。
        if (x1 == "0" && x2 == "1")
            return $"({y1})+(({y2})-({y1}))*x";

        // 一般Lineは点傾き形をexact sourceのまま保持する。
        return $"({y1})+((({y2})-({y1}))/(({x2})-({x1})))*(x-({x1}))";
    }

    private void EndConstructionCommand(bool restoreEditor = true)
    {
        if (_constructionCommand == ConstructionCommandKind.None)
            return;
        _commandQueryCancellation?.Cancel();
        _commandQueryCancellation?.Dispose();
        _commandQueryCancellation = null;
        var endedCommand = _constructionCommand;
        _constructionCommand = ConstructionCommandKind.None;
        _eventLog.Write("UI", $"Construction end: {endedCommand}");
        ++_commandQueryGeneration;
        _commandCandidates = Array.Empty<GeometryValue>();
        _commandCandidateIndex = -1;
        _commandNextOperandIndex = 0;
        _committingCommand = false;
        CommandPanel.Visibility = Visibility.Collapsed;
        StandardCommandOperandsPanel.Visibility = Visibility.Visible;
        ThreeConstraintOperandsPanel.Visibility = Visibility.Collapsed;
        CommandFirstBox.ItemsSource = null;
        CommandSecondBox.ItemsSource = null;
        _loadingThreeConstraintControls = true;
        try
        {
            foreach (var box in ThreeConstraintTypeBoxes())
                box.ItemsSource = null;
            foreach (var box in ThreeConstraintObjectBoxes())
                box.ItemsSource = null;
            foreach (var box in ThreeConstraintRadiusBoxes())
                box.Clear();
        }
        finally
        {
            _loadingThreeConstraintControls = false;
        }
        _threeConstraintNextSlot = 0;
        PlotView.CommandPreviewActive = false;
        PlotView.AxisPickingEnabled = false;
        PlotView.PreviewCandidates = Array.Empty<GeometryValue>();
        PlotView.SelectedPreviewCandidateIndex = -1;
        if (restoreEditor)
            UpdateSelectionState();
        else
        {
            MoveObjectUpButton.IsEnabled = CanMoveSelectedObjects(-1);
            MoveObjectDownButton.IsEnabled = CanMoveSelectedObjects(+1);
        }
    }

    private async void PlotView_WorldClicked(object? sender, PlotWorldClickEventArgs e)
    {
        if (_engine.Hello is null)
            return;

        _eventLog.Write("UI", $"Viewport click: tool={_toolMode} point=({e.Point.X:G12},{e.Point.Y:G12})");
        try
        {
            switch (_toolMode)
            {
                case PlotToolMode.Point:
                {
                    var id = await CreateFreePointAsync(e.Point);
                    if (FindGeometryItem(id) is { } item)
                        SelectSingleItem(item);
                    StatusText.Text = L("PointCreated");
                    break;
                }
                case PlotToolMode.CircleRadius:
                {
                    var centerId = await FindOrCreatePointAsync(e.Point);
                    SetCircleRadiusCenter(centerId);
                    NewCircleRadiusBox.Focus();
                    StatusText.Text = L("CircleRadiusPrompt");
                    break;
                }
                case PlotToolMode.Segment:
                case PlotToolMode.Line:
                case PlotToolMode.Circle:
                    await HandleBinaryConstructionClickAsync(e.Point, _toolMode);
                    break;
            }
        }
        catch (McepException exception)
        {
            StatusText.Text = $"{exception.Error.Category}/{exception.Error.Code}: {exception.Error.Message}";
            _pendingConstructionPointId = null;
        }
        catch (Exception exception)
        {
            StatusText.Text = exception.Message;
            _pendingConstructionPointId = null;
        }
    }

    private void ShowPointCreatePanel()
    {
        CommandPanel.Visibility = Visibility.Collapsed;
        FormulaEditorPanel.Visibility = Visibility.Collapsed;
        ParametricEditorPanel.Visibility = Visibility.Collapsed;
        GeometryEditorPanel.Visibility = Visibility.Collapsed;
        CircleRadiusCreatePanel.Visibility = Visibility.Collapsed;
        NoSelectionText.Visibility = Visibility.Collapsed;
        PointCreatePanel.Visibility = Visibility.Visible;
    }

    private async void NewPointCoordinateBox_KeyDown(object sender, KeyEventArgs e)
    {
        if (e.Key != Key.Enter)
            return;
        e.Handled = true;
        await CreatePointFromCoordinateBoxesAsync();
    }

    private async void CreatePointButton_Click(object sender, RoutedEventArgs e) =>
        await CreatePointFromCoordinateBoxesAsync();

    private void CancelPointButton_Click(object sender, RoutedEventArgs e) =>
        SetToolMode(PlotToolMode.Pointer);

    private async Task CreatePointFromCoordinateBoxesAsync()
    {
        var x = NewPointXBox.Text.Trim();
        var y = NewPointYBox.Text.Trim();
        if (x.Length == 0 || y.Length == 0)
        {
            StatusText.Text = L("BothCoordinatesRequired");
            return;
        }

        try
        {
            var id = await CreateFreePointAsync(x, y);
            NewPointXBox.Clear();
            NewPointYBox.Clear();
            if (FindGeometryItem(id) is { } item)
                SelectSingleItem(item);
            NewPointXBox.Focus();
            StatusText.Text = L("PointCreated");
        }
        catch (McepException exception)
        {
            StatusText.Text = $"{exception.Error.Category}/{exception.Error.Code}: {exception.Error.Message}";
        }
        catch (Exception exception)
        {
            StatusText.Text = exception.Message;
        }
    }

    private void ShowCircleRadiusCreatePanel()
    {
        CommandPanel.Visibility = Visibility.Collapsed;
        FormulaEditorPanel.Visibility = Visibility.Collapsed;
        ParametricEditorPanel.Visibility = Visibility.Collapsed;
        GeometryEditorPanel.Visibility = Visibility.Collapsed;
        PointCreatePanel.Visibility = Visibility.Collapsed;
        NoSelectionText.Visibility = Visibility.Collapsed;
        CircleRadiusCreatePanel.Visibility = Visibility.Visible;
        RefreshCircleRadiusCenterPicker();
    }

    private GeometryDocumentItem[] PointItems() =>
        _document.Items.OfType<GeometryDocumentItem>()
            .Where(item => item.Snapshot.Status == GeometryEvaluationStatus.Defined
                && item.Snapshot.Value is GeometryPointGeometry)
            .ToArray();

    private void RefreshCircleRadiusCenterPicker()
    {
        _loadingCircleRadiusCenterPicker = true;
        try
        {
            NewCircleCenterBox.ItemsSource = PointItems();
            NewCircleCenterBox.SelectedValue = _pendingCircleRadiusCenterId;
        }
        finally
        {
            _loadingCircleRadiusCenterPicker = false;
        }
    }

    private void SetCircleRadiusCenter(ulong centerId)
    {
        _pendingCircleRadiusCenterId = centerId;
        RefreshCircleRadiusCenterPicker();
    }

    private void NewCircleCenterBox_SelectionChanged(object sender, SelectionChangedEventArgs e)
    {
        if (_loadingCircleRadiusCenterPicker)
            return;
        _pendingCircleRadiusCenterId = NewCircleCenterBox.SelectedValue is ulong id ? id : null;
    }

    private async void NewCircleCenterCoordinateBox_KeyDown(object sender, KeyEventArgs e)
    {
        if (e.Key != Key.Enter)
            return;
        e.Handled = true;
        await CreateAndUseCircleCenterAsync();
    }

    private async void CreateCircleCenterPointButton_Click(object sender, RoutedEventArgs e) =>
        await CreateAndUseCircleCenterAsync();

    private async Task CreateAndUseCircleCenterAsync()
    {
        var x = NewCircleCenterXBox.Text.Trim();
        var y = NewCircleCenterYBox.Text.Trim();
        if (x.Length == 0 || y.Length == 0)
        {
            StatusText.Text = L("BothCenterCoordinatesRequired");
            return;
        }

        try
        {
            var id = await CreateFreePointAsync(x, y);
            SetCircleRadiusCenter(id);
            NewCircleCenterXBox.Clear();
            NewCircleCenterYBox.Clear();
            NewCircleRadiusBox.Focus();
            StatusText.Text = L("CenterCreatedPrompt");
        }
        catch (McepException exception)
        {
            StatusText.Text = $"{exception.Error.Category}/{exception.Error.Code}: {exception.Error.Message}";
        }
        catch (Exception exception)
        {
            StatusText.Text = exception.Message;
        }
    }

    private async void NewCircleRadiusBox_KeyDown(object sender, KeyEventArgs e)
    {
        if (e.Key != Key.Enter)
            return;
        e.Handled = true;
        await CreateCircleByCenterRadiusAsync();
    }

    private async void CreateCircleRadiusButton_Click(object sender, RoutedEventArgs e) =>
        await CreateCircleByCenterRadiusAsync();

    private void CancelCircleRadiusButton_Click(object sender, RoutedEventArgs e) =>
        SetToolMode(PlotToolMode.Pointer);

    private async Task CreateCircleByCenterRadiusAsync()
    {
        if (_engine.Hello is null)
            return;
        if (_pendingCircleRadiusCenterId is not { } centerId)
        {
            StatusText.Text = L("SelectCenterFirst");
            return;
        }
        var radius = NewCircleRadiusBox.Text.Trim();
        if (radius.Length == 0)
        {
            StatusText.Text = L("RadiusRequired");
            return;
        }

        try
        {
            var objectId = _document.AllocateObjectId();
            var result = await _engine.AddCircleByCenterRadiusAsync(objectId, centerId, radius);
            ApplyGeometryMutation(result);
            RefreshViewport();
            NewCircleRadiusBox.Clear();
            SetToolMode(PlotToolMode.Pointer);
            if (FindGeometryItem(objectId) is { } item)
                SelectSingleItem(item);
            StatusText.Text = L("CircleCreated");
        }
        catch (McepException exception)
        {
            StatusText.Text = $"{exception.Error.Category}/{exception.Error.Code}: {exception.Error.Message}";
        }
        catch (Exception exception)
        {
            StatusText.Text = exception.Message;
        }
    }

    private async Task HandleBinaryConstructionClickAsync(PlotPoint point, PlotToolMode mode)
    {
        var pointId = await FindOrCreatePointAsync(point);
        if (_pendingConstructionPointId is null)
        {
            _pendingConstructionPointId = pointId;
            StatusText.Text = mode switch
            {
                PlotToolMode.Circle => L("SelectCircumferencePoint"),
                PlotToolMode.Line => L("SelectSecondLinePoint"),
                _ => L("SelectSecondSegmentPoint")
            };
            return;
        }

        var first = _pendingConstructionPointId.Value;
        _pendingConstructionPointId = null;
        var objectId = _document.AllocateObjectId();
        var result = mode switch
        {
            PlotToolMode.Circle => await _engine.AddCircleByCenterPointAsync(objectId, first, pointId),
            PlotToolMode.Line => await _engine.AddLineAsync(objectId, first, pointId),
            _ => await _engine.AddSegmentAsync(objectId, first, pointId)
        };
        ApplyGeometryMutation(result);
        RefreshViewport();

        if (FindGeometryItem(objectId) is { } item)
            SelectSingleItem(item);
        StatusText.Text = mode switch
        {
            PlotToolMode.Circle => L("CircleCreated"),
            PlotToolMode.Line => L("LineCreatedGeometry"),
            _ => L("SegmentCreated")
        };
    }

    private async Task<ulong> FindOrCreatePointAsync(PlotPoint point)
    {
        var existing = FindPointNear(point, 8.0);
        return existing?.Id ?? await CreateFreePointAsync(point);
    }

    private GeometryDocumentItem? FindPointNear(PlotPoint point, double toleranceDip)
    {
        var unitsPerDip = PlotView.WorldUnitsPerDip;
        if (!(unitsPerDip > 0.0) || !double.IsFinite(unitsPerDip))
            return null;
        var tolerance = toleranceDip * unitsPerDip;
        var tolerance2 = tolerance * tolerance;

        foreach (var item in _document.Items.OfType<GeometryDocumentItem>())
        {
            if (!item.IsVisible || item.Snapshot.Status != GeometryEvaluationStatus.Defined
                || item.Snapshot.Value is not GeometryPointGeometry geometry
                || geometry.Point.X.Approximation is not { } x
                || geometry.Point.Y.Approximation is not { } y)
                continue;
            var dx = x - point.X;
            var dy = y - point.Y;
            if (dx * dx + dy * dy <= tolerance2)
                return item;
        }
        return null;
    }

    private Task<ulong> CreateFreePointAsync(PlotPoint point) =>
        CreateFreePointAsync(QuantizeCoordinate(point.X), QuantizeCoordinate(point.Y));

    // Pointを要求する各constructionから再利用するexact座標入力経路。
    // 画面座標由来の量子化とユーザー入力Exprをここより上で分け，Coreには常にsourceをそのまま渡す。
    private async Task<ulong> CreateFreePointAsync(string xSource, string ySource)
    {
        var id = _document.AllocateObjectId();
        var result = await _engine.AddFreePointAsync(id, xSource, ySource);
        ApplyGeometryMutation(result);
        RefreshViewport();
        return id;
    }

    private string QuantizeCoordinate(double value)
    {
        var resolution = PlotView.WorldUnitsPerDip * 0.25;
        var digits = resolution > 0.0 && double.IsFinite(resolution)
            ? Math.Clamp((int)Math.Ceiling(-Math.Log10(resolution)), 0, 12)
            : 8;
        var rounded = Math.Round(value, digits, MidpointRounding.ToEven);
        if (rounded == 0.0)
            rounded = 0.0;
        var text = rounded.ToString($"F{digits}", CultureInfo.InvariantCulture);
        if (digits != 0)
            text = text.TrimEnd('0').TrimEnd('.');
        return text.Length == 0 || text == "-0" ? "0" : text;
    }

    private void ApplyGeometryMutation(GeometryMutationResult result)
    {
        if (result.RemovedObjectIds.Count != 0)
        {
            var removed = result.RemovedObjectIds.ToHashSet();
            foreach (var item in _document.Items.Where(entry => removed.Contains(entry.Id)).ToArray())
                _document.Remove(item);
        }

        foreach (var snapshot in result.ChangedObjects)
        {
            if (FindGeometryItem(snapshot.Id) is { } existing)
                existing.Snapshot = snapshot;
            else
                _document.AddGeometry(snapshot);
        }
    }

    private GeometryDocumentItem? FindGeometryItem(ulong id) =>
        _document.Items.OfType<GeometryDocumentItem>().FirstOrDefault(item => item.Id == id);

    private void PlotView_UserRangeChanged(object? sender, PlotViewRangeChangedEventArgs e)
    {
        if (!_suppressDirtyTracking)
            MarkDocumentDirty();
        _plotCancellation?.Cancel();
        UpdateRangeBoxes(e.Range);

        // Formulaを含む交点候補はcurrent-view限定である。navigation中は古い範囲の
        // 候補を確定できないよう一旦無効化し，再sampling完了後に再計算する。
        if (_constructionCommand == ConstructionCommandKind.Intersection
            && (CommandFirstBox.SelectedItem is FormulaDocumentItem
                || CommandSecondBox.SelectedItem is FormulaDocumentItem))
        {
            ++_commandQueryGeneration;
            SetCommandCandidates(
                Array.Empty<GeometryValue>(),
                AutoReplotEnabled
                    ? L("UpdatingIntersections")
                    : L("UpdateIntersectionsPaused"));
        }

        // navigation中は既存のworld geometryを即時再利用する。ホイールやdrag入力が
        // 続いている最中に再samplingすると操作感が悪化するだけなので，
        // 500 ms無入力になってからEngineへ新しいgeometryを要求する。
        _viewReplotTimer.Stop();
        StatusText.Text = e.InteractionKind switch
        {
            PlotViewInteractionKind.Zoom => L("Zooming"),
            PlotViewInteractionKind.Resize => L("Resizing"),
            _ => L("Panning")
        };

        if (!e.InteractionCompleted)
            return;

        _eventLog.Write(
            "UI",
            $"Viewport {e.InteractionKind}: X=[{e.Range.XMinimum:G10},{e.Range.XMaximum:G10}] Y=[{e.Range.YMinimum:G10},{e.Range.YMaximum:G10}]");
        if (AutoReplotEnabled)
            _viewReplotTimer.Start();
        else
            StatusText.Text = L("AutoReplotPaused");
    }

    private async void ViewReplotTimer_Tick(object? sender, EventArgs e)
    {
        _viewReplotTimer.Stop();
        if (_engine.Hello is null || !AutoReplotEnabled)
            return;

        if (_plotBusy)
        {
            _viewReplotTimer.Start();
            return;
        }

        await PlotAllAsync();
    }

    private async void RangeBox_KeyDown(object sender, KeyEventArgs e)
    {
        if (e.Key != Key.Enter)
            return;
        e.Handled = true;
        _eventLog.Write("UI", $"Range apply: X=[{XMinBox.Text},{XMaxBox.Text}] Y=[{YMinBox.Text},{YMaxBox.Text}]");
        await PlotAllAsync(readRangeBoxes: true);
    }

    private void UpdateRangeBoxes(PlotViewRange range)
    {
        XMinBox.Text = FormatRangeValue(range.XMinimum);
        XMaxBox.Text = FormatRangeValue(range.XMaximum);
        YMinBox.Text = FormatRangeValue(range.YMinimum);
        YMaxBox.Text = FormatRangeValue(range.YMaximum);
    }

    private static string FormatRangeValue(double value) =>
        value.ToString("G5", CultureInfo.InvariantCulture);

    private void RefreshViewport()
    {
        PlotView.PlotItems = _document.VisiblePlotItems()
            .Where(item => GetPlotScene(item) is not null)
            .ToArray();
        PlotView.GeometryItems = _document.Items
            .OfType<GeometryDocumentItem>()
            .Where(item => item.IsVisible)
            .ToArray();
        PlotView.DisplayItems = _document.Items
            .Where(item => item.IsVisible
                && (item is GeometryDocumentItem || GetPlotScene(item) is not null))
            .ToArray();
    }

    private DocumentItem[] SelectedItems() =>
        ObjectList.SelectedItems.Cast<DocumentItem>().ToArray();

    private void SelectSingleItem(DocumentItem item)
    {
        _suppressSelectionChanged = true;
        try
        {
            ObjectList.UnselectAll();
            ObjectList.SelectedItem = item;
        }
        finally
        {
            _suppressSelectionChanged = false;
        }
        UpdateSelectionState();
    }

    private bool TryReadRange(out PlotViewRange range)
    {
        var xMinOk = TryReadDouble(XMinBox.Text, out var xMin);
        var xMaxOk = TryReadDouble(XMaxBox.Text, out var xMax);
        var yMinOk = TryReadDouble(YMinBox.Text, out var yMin);
        var yMaxOk = TryReadDouble(YMaxBox.Text, out var yMax);

        range = new PlotViewRange(xMin, xMax, yMin, yMax);
        return xMinOk && xMaxOk && yMinOk && yMaxOk && range.IsValid;
    }

    private static bool TryReadDouble(string text, out double value) =>
        double.TryParse(text, NumberStyles.Float, CultureInfo.CurrentCulture, out value)
        || double.TryParse(text, NumberStyles.Float, CultureInfo.InvariantCulture, out value);

    private async void PlotPointsSlider_ValueChanged(object sender, RoutedPropertyChangedEventArgs<double> e)
    {
        if (PlotPointsValueText is null)
            return;

        var value = CurrentPlotPoints;
        PlotPointsValueText.Text = $"{value}%";
        if (!IsLoaded)
            return;

        // PlotPointsはsampling密度そのものなので，全plot cacheを無効化する。
        foreach (var item in _document.Items)
        {
            if (item is FormulaDocumentItem formula)
                formula.InvalidatePlotCache();
            else if (item is ParametricDocumentItem parametric)
                parametric.InvalidatePlotCache();
        }
        _eventLog.Write("UI", $"PlotPoints: {value}%");

        if (_engine.Hello is null)
            return;
        if (!AutoReplotEnabled)
        {
            StatusText.Text = LF("PlotPointsReplot", value);
            return;
        }
        if (_plotBusy)
        {
            _viewReplotTimer.Stop();
            _viewReplotTimer.Start();
            StatusText.Text = LF("PlotPointsWaiting", value);
            return;
        }
        await PlotAllAsync();
    }

    private void SamplePointToggle_Click(object sender, RoutedEventArgs e)
    {
        PlotView.ShowSamplePoints = SamplePointToggle.IsChecked == true;
        _eventLog.Write("UI", $"SamplePoint: {(PlotView.ShowSamplePoints ? "ON" : "OFF")}");
    }

    private async void AutoReplotToggle_Click(object sender, RoutedEventArgs e)
    {
        _eventLog.Write("UI", $"Auto Replot: {(AutoReplotEnabled ? "ON" : "OFF")}");
        _viewReplotTimer.Stop();
        if (!AutoReplotEnabled)
        {
            _plotCancellation?.Cancel();
            StatusText.Text = L("AutoReplotPaused");
            return;
        }

        if (_engine.Hello is null)
        {
            StatusText.Text = L("AutoReplotEnabled");
            return;
        }

        // Pause中に式やviewportが変わっている可能性があるため，再開時に一度だけ
        // 現在状態へ同期する。実行中requestの終了待ちは既存debounce timerへ任せる。
        if (_plotBusy)
        {
            _viewReplotTimer.Start();
            StatusText.Text = L("AutoReplotWaiting");
            return;
        }

        await PlotAllAsync();
    }

    private async void ReplotAllMenuItem_Click(object sender, RoutedEventArgs e)
    {
        _eventLog.Write("UI", "Replot all: View > Replot");
        await ForceReplotAllAsync();
    }

    private async void Window_PreviewKeyDown(object sender, KeyEventArgs e)
    {
        if (e.Key == Key.Escape)
        {
            e.Handled = true;
            _viewReplotTimer.Stop();
            _plotCancellation?.Cancel();
            PlotView.CancelInteraction();
            SetToolMode(PlotToolMode.Pointer);
            _eventLog.Write("UI", "Escape: current operation cancelled");
            StatusText.Text = L("Cancelled");
            return;
        }
        if ((Keyboard.Modifiers & ModifierKeys.Control) != 0)
        {
            if (e.Key == Key.N)
            {
                e.Handled = true;
                NewDocumentMenuItem_Click(this, new RoutedEventArgs());
                return;
            }
            if (e.Key == Key.O)
            {
                e.Handled = true;
                OpenDocumentMenuItem_Click(this, new RoutedEventArgs());
                return;
            }
            if (e.Key == Key.E)
            {
                e.Handled = true;
                ExportDocumentMenuItem_Click(this, new RoutedEventArgs());
                return;
            }
            if (e.Key == Key.S)
            {
                e.Handled = true;
                CommitEditor();
                SaveDocument((Keyboard.Modifiers & ModifierKeys.Shift) != 0);
                return;
            }
        }

        if (e.Key != Key.F5)
            return;

        e.Handled = true;
        _eventLog.Write("UI", "Replot all: F5");
        await ForceReplotAllAsync();
    }

    private Task ForceReplotAllAsync()
    {
        _viewReplotTimer.Stop();
        return PlotItemsAsync(_document.VisiblePlotItems().ToArray(), selectedOnly: false, force: true);
    }

    private async void ForceEngineRestartMenuItem_Click(object sender, RoutedEventArgs e)
    {
        if (_engineRestarting)
            return;

        _engineRestarting = true;
        _eventLog.Write("UI", "Force Engine Restart requested");
        ForceEngineRestartMenuItem.IsEnabled = false;
        _viewReplotTimer.Stop();
        _plotCancellation?.Cancel();
        PlotView.CancelInteraction();
        SetToolMode(PlotToolMode.Pointer);
        StatusText.Text = L("ForceRestarting");

        try
        {
            await _engine.ForceRestartAsync();
            var restored = await RestoreGeometryToEngineAsync();
            var hello = _engine.Hello!;
            _engineInfoText = $"mmCal {hello.EngineVersion} / MCEP {hello.ProtocolMajor}.{hello.ProtocolMinor}";
            _eventLog.Write("ENGINE", $"Engine restart complete; mmCal {hello.EngineVersion}; MCEP {hello.ProtocolMajor}.{hello.ProtocolMinor}; restored={restored}");
            AddObjectButton.IsEnabled = true;
            AddFunctionButton.IsEnabled = true;
            RefreshViewport();
            UpdateSelectionState();
            StatusText.Text = restored == 0
                ? L("EngineRestarted")
                : LF("EngineRestartedRestored", restored);
        }
        catch (Exception exception)
        {
            _engineInfoText = L("EngineUnavailable");
            StatusText.Text = LF("EngineRestartFailed", exception.Message);
        }
        finally
        {
            _engineRestarting = false;
            ForceEngineRestartMenuItem.IsEnabled = true;
        }
    }

    private async Task<int> RestoreGeometryToEngineAsync()
    {
        var pending = _document.Items.OfType<GeometryDocumentItem>()
            .Select(item => item.Snapshot)
            .ToList();
        if (pending.Count == 0)
            return 0;

        // C# Documentがsource of truthである。Engine強制終了後はdependencyが満たされた
        // objectから順にdefinitionを再送し，GeometrySessionだけを再構築する。
        // ID順に決め打ちしないのは，既存objectを後から新しいPointへ付け替えられるためである。
        var restoredIds = new HashSet<ulong>();
        var restoredCount = 0;
        while (pending.Count != 0)
        {
            var progress = false;
            for (var index = pending.Count - 1; index >= 0; --index)
            {
                var snapshot = pending[index];
                if (snapshot.Dependencies.Any(dependency => !restoredIds.Contains(dependency)))
                    continue;

                var result = await RestoreGeometryObjectAsync(snapshot);
                ApplyGeometryMutation(result);
                restoredIds.Add(snapshot.Id);
                pending.RemoveAt(index);
                ++restoredCount;
                progress = true;
            }

            if (!progress)
            {
                var ids = string.Join(", ", pending.Select(snapshot => snapshot.Id));
                throw new InvalidOperationException(
                    $"Cannot restore geometry dependency graph after Engine restart: {ids}");
            }
        }

        return restoredCount;
    }

    private Task<GeometryMutationResult> RestoreGeometryObjectAsync(GeometryObjectSnapshot snapshot)
    {
        static GeometryPointGeometry RequirePoint(GeometryObjectSnapshot value) =>
            value.Value as GeometryPointGeometry
            ?? throw new InvalidOperationException($"P{value.Id} has no exact point value to restore.");

        static GeometryLineGeometry RequireLine(GeometryObjectSnapshot value) =>
            value.Value as GeometryLineGeometry
            ?? throw new InvalidOperationException($"L{value.Id} has no exact line value to restore.");

        static ulong Dependency(GeometryObjectSnapshot value, int index) =>
            value.Dependencies.Count > index
                ? value.Dependencies[index]
                : throw new InvalidOperationException(
                    $"Geometry object {value.Id} is missing dependency {index + 1}.");

        return snapshot.DefinitionKind switch
        {
            GeometryDefinitionKind.FreePoint => RestoreFreePoint(snapshot, RequirePoint(snapshot)),
            GeometryDefinitionKind.Midpoint => _engine.AddMidpointAsync(
                snapshot.Id, Dependency(snapshot, 0), Dependency(snapshot, 1)),
            GeometryDefinitionKind.SegmentByPoints => _engine.AddSegmentAsync(
                snapshot.Id, Dependency(snapshot, 0), Dependency(snapshot, 1)),
            GeometryDefinitionKind.LineByPoints => _engine.AddLineAsync(
                snapshot.Id, Dependency(snapshot, 0), Dependency(snapshot, 1)),
            GeometryDefinitionKind.ExplicitLine => RestoreExplicitLine(snapshot, RequireLine(snapshot)),
            GeometryDefinitionKind.CircleCenterRadius => _engine.AddCircleByCenterRadiusAsync(
                snapshot.Id,
                Dependency(snapshot, 0),
                RestoreRadiusSource(snapshot)),
            GeometryDefinitionKind.CircleCenterPoint => _engine.AddCircleByCenterPointAsync(
                snapshot.Id, Dependency(snapshot, 0), Dependency(snapshot, 1)),
            _ => throw new InvalidOperationException(
                $"Geometry definition {snapshot.DefinitionKind} cannot be restored yet.")
        };
    }

    private Task<GeometryMutationResult> RestoreFreePoint(
        GeometryObjectSnapshot snapshot,
        GeometryPointGeometry point) =>
        _engine.AddFreePointAsync(
            snapshot.Id, point.Point.X.ExactSource, point.Point.Y.ExactSource);

    private Task<GeometryMutationResult> RestoreExplicitLine(
        GeometryObjectSnapshot snapshot,
        GeometryLineGeometry line) =>
        _engine.AddExplicitLineAsync(snapshot.Id, line.First, line.Second);

    private static string RestoreRadiusSource(GeometryObjectSnapshot snapshot)
    {
        if (!string.IsNullOrWhiteSpace(snapshot.DefinitionSourceExpression))
            return snapshot.DefinitionSourceExpression;
        if (snapshot.Value is GeometryCircleGeometry circle)
            return GeometryDocumentItem.FormatRadiusSource(circle.RadiusSquared);
        throw new InvalidOperationException($"C{snapshot.Id} has no exact radius source to restore.");
    }

    private void SystemLogMenuItem_Click(object sender, RoutedEventArgs e)
    {
        _eventLog.Write("UI", "Help > System Log opened");
        if (_systemLogWindow is { IsLoaded: true })
        {
            _systemLogWindow.Activate();
            return;
        }

        _systemLogWindow = new SystemLogWindow(_eventLog)
        {
            Owner = this
        };
        _systemLogWindow.Closed += (_, _) => _systemLogWindow = null;
        _systemLogWindow.Show();
    }

    private static string DescribeDocumentItem(DocumentItem item) => item switch
    {
        FormulaDocumentItem formula => $"{formula.FunctionName}({formula.Variable})",
        ParametricDocumentItem parametric => $"{parametric.CurveName}({parametric.Parameter})",
        GeometryDocumentItem geometry => geometry.KindLabel,
        _ => $"object#{item.Id}"
    };

    private void VersionMenuItem_Click(object sender, RoutedEventArgs e)
    {
        var appVersion = Assembly.GetExecutingAssembly().GetName().Version?.ToString(3) ?? "development";
        var runtime = Environment.Version;
        MessageBox.Show(
            this,
            $"mmPlot {appVersion}\n.NET {runtime}\nmmKreutzef(Daiki NIIMI)\n\n{_engineInfoText}",
            L("AboutTitle"),
            MessageBoxButton.OK,
            MessageBoxImage.Information);
    }

    private static T? FindAncestor<T>(DependencyObject? current) where T : DependencyObject
    {
        while (current is not null)
        {
            if (current is T match)
                return match;
            current = VisualTreeHelper.GetParent(current);
        }
        return null;
    }

    protected override void OnClosed(EventArgs e)
    {
        _viewReplotTimer.Stop();
        _plotCancellation?.Cancel();
        _plotCancellation?.Dispose();
        _eventLog.Write("APP", "Main window closing");
        _engine.DisposeAsync().AsTask().GetAwaiter().GetResult();
        _eventLog.Dispose();
        base.OnClosed(e);
    }
}
