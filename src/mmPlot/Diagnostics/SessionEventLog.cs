using System.IO;
using System.Reflection;
using System.Runtime.InteropServices;
using System.Text;
using System.Text.RegularExpressions;
using Microsoft.Win32;
using mmPlot.Engine;

namespace mmPlot.Diagnostics;

internal sealed class SessionEventLog : IDisposable
{
    private const int RetainedLogFiles = 20;

    private readonly object _gate = new();
    private readonly StringBuilder _buffer = new();
    private readonly List<string> _pendingEntries = [];
    private StreamWriter? _writer;
    private int _unflushedLines;
    private bool _headerWritten;
    private bool _disposed;

    public SessionEventLog()
    {
        LogDirectory = Path.Combine(
            Environment.GetFolderPath(Environment.SpecialFolder.LocalApplicationData),
            "mmPlot", "logs");
        LogFilePath = Path.Combine(
            LogDirectory,
            $"mmPlot-{DateTime.Now:yyyyMMdd-HHmmssfff}-pid{Environment.ProcessId}.log");
    }

    public string LogDirectory { get; }
    public string LogFilePath { get; }

    public event Action<string>? TextAppended;

    public void InitializeHeader(EngineHello? hello)
    {
        List<string> appended = [];
        lock (_gate)
        {
            if (_headerWritten || _disposed)
                return;

            TryOpenWriter();
            var header = SystemInformation.BuildHeader(hello);
            AppendCore(header);
            appended.Add(header + Environment.NewLine);

            foreach (var entry in _pendingEntries)
            {
                AppendCore(entry);
                appended.Add(entry + Environment.NewLine);
            }
            _pendingEntries.Clear();
            _headerWritten = true;
            TryFlushWriter();
        }

        foreach (var text in appended)
            TextAppended?.Invoke(text);
    }

    public void Write(string category, string message)
    {
        if (string.IsNullOrWhiteSpace(message))
            return;

        var now = DateTimeOffset.Now;
        var normalized = message.Replace("\r\n", "\n", StringComparison.Ordinal)
            .Replace('\r', '\n')
            .Replace("\n", " ", StringComparison.Ordinal);
        var entry = $"{now:yyyy-MM-dd HH:mm:ss.fff zzz} | {category,-13} | {normalized}";
        var publish = false;

        lock (_gate)
        {
            if (_disposed)
                return;
            if (!_headerWritten)
            {
                _pendingEntries.Add(entry);
                return;
            }

            AppendCore(entry);
            publish = true;
        }

        if (publish)
            TextAppended?.Invoke(entry + Environment.NewLine);
    }

    public string Snapshot()
    {
        lock (_gate)
            return _buffer.ToString();
    }

    private void AppendCore(string line)
    {
        _buffer.AppendLine(line);
        if (_writer is null)
            return;
        try
        {
            _writer.WriteLine(line);
            if (++_unflushedLines >= 8)
                TryFlushWriter();
        }
        catch
        {
            // Logging must never break the plotting session.  The in-memory copy remains usable.
            try { _writer.Dispose(); } catch { }
            _writer = null;
        }
    }

    private void TryFlushWriter()
    {
        if (_writer is null)
            return;
        try
        {
            _writer.Flush();
            _unflushedLines = 0;
        }
        catch
        {
            try { _writer.Dispose(); } catch { }
            _writer = null;
            _unflushedLines = 0;
        }
    }

    private void TryOpenWriter()
    {
        try
        {
            Directory.CreateDirectory(LogDirectory);
            RotateOldLogs();
            _writer = new StreamWriter(
                new FileStream(LogFilePath, FileMode.CreateNew, FileAccess.Write, FileShare.ReadWrite),
                new UTF8Encoding(encoderShouldEmitUTF8Identifier: false));
        }
        catch
        {
            _writer = null;
        }
    }

    private void RotateOldLogs()
    {
        try
        {
            var oldFiles = new DirectoryInfo(LogDirectory)
                .EnumerateFiles("mmPlot-*.log", SearchOption.TopDirectoryOnly)
                .OrderByDescending(file => file.CreationTimeUtc)
                .Skip(RetainedLogFiles - 1)
                .ToArray();
            foreach (var file in oldFiles)
            {
                try { file.Delete(); } catch { }
            }
        }
        catch
        {
        }
    }

    public void Dispose()
    {
        lock (_gate)
        {
            if (_disposed)
                return;
            if (!_headerWritten)
            {
                TryOpenWriter();
                var header = SystemInformation.BuildHeader(null);
                AppendCore(header);
                foreach (var entry in _pendingEntries)
                    AppendCore(entry);
                _pendingEntries.Clear();
                _headerWritten = true;
            }
            AppendCore($"{DateTimeOffset.Now:yyyy-MM-dd HH:mm:ss.fff zzz} | APP           | Session closed");
            _disposed = true;
            try { _writer?.Dispose(); } catch { }
            _writer = null;
        }
    }

    private static class SystemInformation
    {
        private const byte VerNtWorkstation = 1;

        public static string BuildHeader(EngineHello? hello)
        {
            var assembly = Assembly.GetExecutingAssembly();
            var appVersion = assembly.GetName().Version?.ToString(3) ?? "development";
            var engineVersion = hello?.EngineVersion ?? "unavailable";
            var protocol = hello is null
                ? $"client {McepProtocol.Major}.{McepProtocol.Minor}"
                : $"{hello.ProtocolMajor}.{hello.ProtocolMinor}";
            return $"mmPlot Event Log | mmPlot {appVersion} | mmCal {engineVersion} | MCEP {protocol} | .NET {Environment.Version} \nOS :- {DescribeOperatingSystem()} | Machine type :- {DescribeProcessor()}";
        }

        private static string DescribeProcessor()
        {
            if (!OperatingSystem.IsWindows())
                return $"{RuntimeInformation.ProcessArchitecture}, {RuntimeInformation.OSArchitecture}";

            try
            {
                using var key = Registry.LocalMachine.OpenSubKey(
                    @"HARDWARE\DESCRIPTION\System\CentralProcessor\0", writable: false);
                var vendor = key?.GetValue("VendorIdentifier") as string;
                var identifier = key?.GetValue("Identifier") as string;
                var name = (key?.GetValue("ProcessorNameString") as string)?.Trim();
                var family = identifier is null
                    ? null
                    : Regex.Match(identifier, @"Family\s+\d+\s+Model\s+\d+\s+Stepping\s+\d+",
                        RegexOptions.CultureInvariant | RegexOptions.IgnoreCase).Value;

                var prefix = string.Join(" ", new[] { vendor, family }
                    .Where(value => !string.IsNullOrWhiteSpace(value)));
                if (!string.IsNullOrWhiteSpace(prefix) && !string.IsNullOrWhiteSpace(name))
                    return $"{prefix}, {name}";
                if (!string.IsNullOrWhiteSpace(name))
                    return name;
                if (!string.IsNullOrWhiteSpace(identifier))
                    return identifier;
            }
            catch
            {
            }

            return RuntimeInformation.ProcessArchitecture.ToString();
        }

        private static string DescribeOperatingSystem()
        {
            if (!OperatingSystem.IsWindows())
                return $"{RuntimeInformation.OSDescription} ({ArchitectureName(RuntimeInformation.OSArchitecture)})";

            try
            {
                var version = new RtlOsVersionInfoEx
                {
                    Size = (uint)Marshal.SizeOf<RtlOsVersionInfoEx>(),
                    ServicePack = string.Empty
                };
                if (RtlGetVersion(ref version) == 0)
                {
                    var product = version.ProductType == VerNtWorkstation ? "Workstation" : "Server";
                    return $"Windows NT ({ArchitectureName(RuntimeInformation.OSArchitecture)}) {version.Major}.{version.Minor} ({product}) (Build {version.Build})";
                }
            }
            catch
            {
            }

            return $"{RuntimeInformation.OSDescription} ({ArchitectureName(RuntimeInformation.OSArchitecture)})";
        }

        private static string ArchitectureName(Architecture architecture) => architecture switch
        {
            Architecture.X64 => "x64",
            Architecture.X86 => "x86",
            Architecture.Arm64 => "ARM64",
            Architecture.Arm => "ARM",
            _ => architecture.ToString()
        };

        [DllImport("ntdll.dll", CharSet = CharSet.Unicode)]
        private static extern int RtlGetVersion(ref RtlOsVersionInfoEx versionInformation);

        [StructLayout(LayoutKind.Sequential, CharSet = CharSet.Unicode)]
        private struct RtlOsVersionInfoEx
        {
            public uint Size;
            public uint Major;
            public uint Minor;
            public uint Build;
            public uint PlatformId;

            [MarshalAs(UnmanagedType.ByValTStr, SizeConst = 128)]
            public string ServicePack;

            public ushort ServicePackMajor;
            public ushort ServicePackMinor;
            public ushort SuiteMask;
            public byte ProductType;
            public byte Reserved;
        }
    }
}
