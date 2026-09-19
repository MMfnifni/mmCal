using System.Windows;
using mmPlot.Localization;

namespace mmPlot;

public partial class App : Application
{
    protected override void OnStartup(StartupEventArgs e)
    {
        LocalizationService.Initialize();
        base.OnStartup(e);
    }
}
