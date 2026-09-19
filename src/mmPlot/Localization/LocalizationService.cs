using System.Globalization;
using System.IO;
using System.Text.Json;
using System.Windows;

namespace mmPlot.Localization;

internal enum UiLanguagePreference
{
    Automatic,
    English,
    Japanese
}

internal static class LocalizationService
{
    private sealed class SettingsData
    {
        public string Language { get; set; } = "auto";
    }

    private static readonly string SystemUiLanguage = CultureInfo.CurrentUICulture.Name;
    private static readonly string SettingsDirectory = Path.Combine(
        Environment.GetFolderPath(Environment.SpecialFolder.LocalApplicationData), "mmPlot");
    private static readonly string SettingsPath = Path.Combine(SettingsDirectory, "settings.json");

    internal static UiLanguagePreference Preference { get; private set; } = UiLanguagePreference.Automatic;
    internal static string EffectiveLanguage { get; private set; } = "en";

    internal static event EventHandler? LanguageChanged;

    internal static void Initialize()
    {
        Preference = LoadPreference();
        ApplyResources(resolveSystemLanguage: true, raiseEvent: false);
    }

    internal static void SetPreference(UiLanguagePreference preference)
    {
        Preference = preference;
        SavePreference(preference);
        ApplyResources(resolveSystemLanguage: true, raiseEvent: true);
    }

    internal static string Text(string key)
    {
        if (Application.Current?.TryFindResource(key) is string text)
            return text;
        return key;
    }

    internal static string Format(string key, params object?[] args) =>
        string.Format(CultureInfo.CurrentCulture, Text(key), args);

    private static UiLanguagePreference LoadPreference()
    {
        try
        {
            if (!File.Exists(SettingsPath))
                return UiLanguagePreference.Automatic;
            var data = JsonSerializer.Deserialize<SettingsData>(File.ReadAllText(SettingsPath));
            return (data?.Language ?? "auto").Trim().ToLowerInvariant() switch
            {
                "en" => UiLanguagePreference.English,
                "ja" => UiLanguagePreference.Japanese,
                _ => UiLanguagePreference.Automatic
            };
        }
        catch
        {
            // 設定ファイル破損でGUI起動を妨げない。次回変更時に正常なJSONで上書きする。
            return UiLanguagePreference.Automatic;
        }
    }

    private static void SavePreference(UiLanguagePreference preference)
    {
        try
        {
            Directory.CreateDirectory(SettingsDirectory);
            var value = preference switch
            {
                UiLanguagePreference.English => "en",
                UiLanguagePreference.Japanese => "ja",
                _ => "auto"
            };
            var json = JsonSerializer.Serialize(new SettingsData { Language = value }, new JsonSerializerOptions
            {
                WriteIndented = true
            });
            var temporary = SettingsPath + ".tmp";
            File.WriteAllText(temporary, json);
            File.Move(temporary, SettingsPath, overwrite: true);
        }
        catch
        {
            // 表示言語の切替自体は成功させる。設定保存失敗は致命的ではない。
        }
    }

    private static void ApplyResources(bool resolveSystemLanguage, bool raiseEvent)
    {
        var language = Preference switch
        {
            UiLanguagePreference.English => "en",
            UiLanguagePreference.Japanese => "ja",
            _ when resolveSystemLanguage && SystemUiLanguage.StartsWith("ja", StringComparison.OrdinalIgnoreCase) => "ja",
            _ => "en"
        };
        EffectiveLanguage = language;

        if (Application.Current is { } application)
        {
            var dictionaries = application.Resources.MergedDictionaries;
            for (var index = dictionaries.Count - 1; index >= 0; --index)
            {
                var source = dictionaries[index].Source?.OriginalString ?? string.Empty;
                if (source.Contains("Localization/Strings.", StringComparison.OrdinalIgnoreCase))
                    dictionaries.RemoveAt(index);
            }
            dictionaries.Add(new ResourceDictionary
            {
                Source = new Uri($"Localization/Strings.{language}.xaml", UriKind.Relative)
            });
        }

        if (raiseEvent)
            LanguageChanged?.Invoke(null, EventArgs.Empty);
    }
}
