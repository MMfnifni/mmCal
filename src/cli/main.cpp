// CLIの起動・入力ループ・表示設定
#include "approximation/approximation_context.hpp"
#include "approximation/certification_error.hpp"
#include "approximation/certified_evaluator.hpp"
#include "cli/repl_help.hpp"
#include "cli/repl_layout.hpp"
#include "cli/startup_options.hpp"
#include "error/error_message.hpp"
#include "formatting/expr_formatter.hpp"
#include "kernel/kernel_session.hpp"
#include "source/source_document.hpp"
#include "syntax/lexer.hpp"
#include "expression/array_utils.hpp"
#include "numeric/complex_decimal_approximation.hpp"
#include "numeric/decimal_approximation.hpp"
#include "../../version.h"

#include <algorithm>
#include <atomic>
#include <charconv>
#include <csignal>
#include <cstdio>
#include <cstddef>
#include <iostream>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <system_error>
#include <vector>
#if defined(__linux__) || defined(__APPLE__)
#include <signal.h>
#include <sys/ioctl.h>
#endif

#if defined(_WIN32)
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <fcntl.h>
#include <io.h>
#include <windows.h>
#elif defined(__linux__) || defined(__APPLE__)
#include <unistd.h>
#endif

namespace {

struct DisplaySettings final {
    std::optional<std::size_t> fixedDigits;
    mmcal::cli::OutputLayout layout = mmcal::cli::OutputLayout::Auto;
};

mmcal::evaluation::EvaluationCancellationToken consoleCancellation;

#if defined(_WIN32)
[[nodiscard]] std::string utf8FromWide(std::wstring_view text) {
    if (text.empty())
        return {};
    const int length = static_cast<int>(text.size());
    const int bytes = ::WideCharToMultiByte(CP_UTF8, WC_ERR_INVALID_CHARS, text.data(),
        length, nullptr, 0, nullptr, nullptr);
    if (bytes == 0)
        throw std::system_error(static_cast<int>(::GetLastError()), std::system_category());
    std::string result(static_cast<std::size_t>(bytes), '\0');
    if (!::WideCharToMultiByte(CP_UTF8, WC_ERR_INVALID_CHARS, text.data(),
        length, result.data(), bytes, nullptr, nullptr))
        throw std::system_error(static_cast<int>(::GetLastError()), std::system_category());
    return result;
}

struct ConsoleOutputEncoding final {
    UINT previous = ::GetConsoleOutputCP();
    ConsoleOutputEncoding() {
        DWORD mode = 0;
        if (previous && previous != CP_UTF8
            && (::GetConsoleMode(::GetStdHandle(STD_OUTPUT_HANDLE), &mode)
                || ::GetConsoleMode(::GetStdHandle(STD_ERROR_HANDLE), &mode)))
            ::SetConsoleOutputCP(CP_UTF8);
        else
            previous = 0;
    }
    ~ConsoleOutputEncoding() {
        if (previous && ::GetConsoleOutputCP() == CP_UTF8)
            ::SetConsoleOutputCP(previous);
    }
};

std::atomic_bool readingConsole{false};

BOOL WINAPI consoleControlHandler(DWORD controlType) {
    if (controlType != CTRL_C_EVENT && controlType != CTRL_BREAK_EVENT)
        return FALSE;
    consoleCancellation.requestCancellation();
    if (readingConsole.load()) {
        // Finish the cooked console line so its pending read cannot consume the next input.
        INPUT_RECORD enter{};
        enter.EventType = KEY_EVENT;
        enter.Event.KeyEvent.bKeyDown = TRUE;
        enter.Event.KeyEvent.wRepeatCount = 1;
        enter.Event.KeyEvent.wVirtualKeyCode = VK_RETURN;
        enter.Event.KeyEvent.uChar.UnicodeChar = L'\r';
        DWORD written = 0;
        ::WriteConsoleInputW(::GetStdHandle(STD_INPUT_HANDLE), &enter, 1, &written);
    }
    return TRUE;
}

class ConsoleCancellationScope final {
public:
    ConsoleCancellationScope() {
        consoleCancellation.reset();
        installed_ = ::SetConsoleCtrlHandler(consoleControlHandler, TRUE) != FALSE;
    }

    ConsoleCancellationScope(const ConsoleCancellationScope&) = delete;
    ConsoleCancellationScope& operator=(const ConsoleCancellationScope&) = delete;

    ~ConsoleCancellationScope() {
        if (installed_)
            static_cast<void>(::SetConsoleCtrlHandler(consoleControlHandler, FALSE));
    }

private:
    bool installed_ = false;
};
#else
void consoleInterruptHandler(int) {
    consoleCancellation.requestSignalCancellation();
}

class ConsoleCancellationScope final {
public:
    ConsoleCancellationScope() {
        consoleCancellation.reset();
#if defined(__linux__) || defined(__APPLE__)
        struct sigaction action{};
        action.sa_handler = consoleInterruptHandler;
        sigemptyset(&action.sa_mask);
        installed_ = sigaction(SIGINT, &action, &previous_) == 0;
#else
        previous_ = std::signal(SIGINT, consoleInterruptHandler);
#endif
    }

    ConsoleCancellationScope(const ConsoleCancellationScope&) = delete;
    ConsoleCancellationScope& operator=(const ConsoleCancellationScope&) = delete;

    ~ConsoleCancellationScope() {
#if defined(__linux__) || defined(__APPLE__)
        if (installed_)
            sigaction(SIGINT, &previous_, nullptr);
#else
        static_cast<void>(std::signal(SIGINT, previous_));
#endif
    }

private:
#if defined(__linux__) || defined(__APPLE__)
    struct sigaction previous_{};
    bool installed_ = false;
#else
    using SignalHandler = void (*)(int);
    SignalHandler previous_ = SIG_DFL;
#endif
};
#endif

class InputLines final {
public:
#if defined(_WIN32)
    InputLines() {
        // ファイル・パイプの 0x1A を EOF と誤認して，式の途中まで実行するのを防ぐ。
        if (!console_ && ::_fileno(stdin) >= 0)
            ::_setmode(::_fileno(stdin), _O_BINARY);
    }
#endif

    bool read(std::string& line) {
        interrupted_ = false;
#if defined(_WIN32)
        if (console_) {
            std::wstring wide;
            wchar_t buffer[1024];
            DWORD count = 0;
            do {
                readingConsole.store(true);
                ::SetLastError(ERROR_SUCCESS);
                const BOOL ok = ::ReadConsoleW(input_, buffer, 1024, &count, nullptr);
                const DWORD error = ::GetLastError();
                readingConsole.store(false);
                if (!ok || !count) {
                    interrupted_ = error == ERROR_OPERATION_ABORTED;
                    return false;
                }
                wide.append(buffer, count);
            } while (wide.back() != L'\n');
            if (wide.front() == L'\x1a')
                return false;
            wide.pop_back();
            line = utf8FromWide(wide);
        }
        else
#endif
        if (!std::getline(std::cin, line))
            return false;
        if (!line.empty() && line.back() == '\r')
            line.pop_back();
        if (firstLine_ && line.starts_with("\xEF\xBB\xBF"))
            line.erase(0, 3);
        firstLine_ = false;
        return true;
    }
    bool interrupted() const noexcept {
        return interrupted_ || consoleCancellation.cancellationRequested();
    }
private:
    bool firstLine_ = true;
    bool interrupted_ = false;
#if defined(_WIN32)
    HANDLE input_ = ::GetStdHandle(STD_INPUT_HANDLE);
    DWORD mode_ = 0;
    bool console_ = ::GetConsoleMode(input_, &mode_) != FALSE;
#endif
};

[[nodiscard]] mmcal::expression::Expr evaluateWithConsoleCancellation(
    mmcal::kernel::KernelSession& session,
    std::string_view source) {
    ConsoleCancellationScope cancellationScope;
    return session.evaluate(source, consoleCancellation);
}

[[nodiscard]] std::string displayModeName(const DisplaySettings& settings) {
    if (!settings.fixedDigits)
        return "Exact";
    return "Fixed(" + std::to_string(*settings.fixedDigits) + ")";
}

[[nodiscard]] std::string angleModeName(const mmcal::kernel::KernelSession& session) {
    return std::string{
        mmcal::mathematics::AngleSemantics::canonicalName(session.defaultAngleUnit())};
}

void setConsoleTitle(std::string_view title) {
#if defined(_WIN32)
    const std::string owned{title};
    static_cast<void>(::SetConsoleTitleA(owned.c_str()));
#elif defined(__linux__) || defined(__APPLE__)
    if (::isatty(STDOUT_FILENO))
        std::cout << "\033]0;" << title << '\a' << std::flush;
#else
    static_cast<void>(title);
#endif
}

void updateConsoleTitle(
    const mmcal::kernel::KernelSession& session,
    const DisplaySettings& settings) {
    setConsoleTitle(
        "mmCal " MMCAL_VERSION_STRING " - " + angleModeName(session) + " - "
        + displayModeName(settings) + " - Layout("
        + std::string{mmcal::cli::outputLayoutName(settings.layout)} + ")");
}

[[nodiscard]] std::size_t nextGuardDigits(std::size_t current) {
    const std::size_t growth = std::max<std::size_t>(8, current / 2);
    if (growth > std::numeric_limits<std::size_t>::max() - current)
        throw std::overflow_error("Approximation precision is too large");
    return current + growth;
}

[[nodiscard]] bool intervalIsExactZero(
    const mmcal::approximation::RealInterval& interval) noexcept {
    return interval.isPoint() && interval.lower().isZero();
}

[[nodiscard]] std::optional<mmcal::expression::Expr> fixedFromCertified(
    const mmcal::approximation::CertifiedValue& value,
    std::size_t digits) {
    using mmcal::expression::Expr;
    using mmcal::numeric::ComplexDecimalApproximation;
    using mmcal::numeric::DecimalApproximation;

    if (value.isReal()) {
        const auto decimal = DecimalApproximation::fromCertifiedInterval(
            value.asReal().lower().toRational(),
            value.asReal().upper().toRational(),
            digits);
        return decimal ? std::optional<Expr>{Expr{*decimal}} : std::nullopt;
    }

    const auto& complex = value.asComplex();
    const auto real = DecimalApproximation::fromCertifiedInterval(
        complex.real().lower().toRational(),
        complex.real().upper().toRational(),
        digits);
    const auto imaginary = DecimalApproximation::fromCertifiedInterval(
        complex.imaginary().lower().toRational(),
        complex.imaginary().upper().toRational(),
        digits);
    if (!real || !imaginary)
        return std::nullopt;

    return Expr{ComplexDecimalApproximation::fromComponents(
        *real,
        *imaginary,
        intervalIsExactZero(complex.real()),
        intervalIsExactZero(complex.imaginary()))};
}

[[nodiscard]] mmcal::expression::Expr fixedApproximation(
    const mmcal::expression::Expr& expression,
    std::size_t digits,
    const mmcal::kernel::KernelSession& session) {
    using mmcal::expression::Expr;
    using mmcal::numeric::ComplexDecimalApproximation;
    using mmcal::numeric::DecimalApproximation;

    if (expression.isArray()) {
        const auto& array = expression.asArray();
        std::vector<Expr> elements;
        elements.reserve(array.size());
        for (std::size_t i = 0; i < array.size(); ++i)
            elements.push_back(fixedApproximation(array.element(i), digits, session));
        return Expr::array(array.shape, std::move(elements));
    }
    if (expression.isList()) {
        const auto& list = expression.asList();
        std::vector<Expr> elements;
        elements.reserve(list.elements.size());
        for (const Expr& element : list.elements)
            elements.push_back(fixedApproximation(element, digits, session));
        return mmcal::expression::braceValue(std::move(elements));
    }

    if (expression.isCall()) {
        const auto& call = expression.asCall();
        const auto* definition = session.builtinRegistry().find(call.head);
        if (definition && definition->id == mmcal::evaluation::BuiltinId::UnitApplied
            && call.arguments.size() == 2 && call.arguments[1].isString()) {
            return Expr::call(call.head, {
                fixedApproximation(call.arguments[0], digits, session),
                call.arguments[1]
            });
        }
    }

    if (expression.isNumber()) {
        const auto& number = expression.asNumber();
        if (number.isReal())
            return Expr{DecimalApproximation::fromRealFixed(number.asReal(), digits)};

        const auto& complex = number.asComplex();
        return Expr{ComplexDecimalApproximation::fromComponents(
            DecimalApproximation::fromRealFixed(complex.real, digits),
            DecimalApproximation::fromRealFixed(complex.imaginary, digits),
            complex.real.isZero(),
            complex.imaginary.isZero())};
    }

    if (expression.isDecimalApproximation())
        return Expr{DecimalApproximation::fromRealFixed(
            mmcal::numeric::RealNumber{expression.asDecimalApproximation().displayedValue()},
            digits)};

    if (expression.isComplexDecimalApproximation()) {
        const auto& complex = expression.asComplexDecimalApproximation();
        return Expr{ComplexDecimalApproximation::fromComponents(
            DecimalApproximation::fromRealFixed(
                mmcal::numeric::RealNumber{complex.real().displayedValue()}, digits),
            DecimalApproximation::fromRealFixed(
                mmcal::numeric::RealNumber{complex.imaginary().displayedValue()}, digits),
            complex.realExactlyZero(),
            complex.imaginaryExactlyZero())};
    }

    const mmcal::mathematics::AngleSemantics angles{session.defaultAngleUnit()};
    const mmcal::approximation::CertifiedEvaluator certified{
        session.builtinRegistry(), session.mathRegistry(), angles};
    mmcal::approximation::ApproximationContext context{std::max<std::size_t>(digits, 1)};

    for (std::size_t attempt = 0; attempt < 16; ++attempt) {
        try {
            const auto enclosed = certified.enclose(expression, context.workingBinaryBits());
            if (!enclosed)
                return expression;
            if (const auto fixed = fixedFromCertified(*enclosed, digits))
                return *fixed;
        }
        catch (const mmcal::approximation::PrecisionInsufficient&) {
            // 表示のための精度不足なので、ガード桁だけ増やして再試行する。
        }
        catch (const mmcal::approximation::CertifiedBackendUnsupported&) {
            // :fix/--fix は表示設定であり、未対応backendを新しいエラーへ変換しない。
            return expression;
        }
        catch (const std::domain_error&) {
            // :fix/--fix は表示設定であり、未評価式へ新しいDomain/InternalErrorを導入しない。
            return expression;
        }
        context.setGuardDigits(nextGuardDigits(context.guardDigits()));
    }

    return expression;
}

[[nodiscard]] mmcal::expression::Expr displayExpression(
    const mmcal::expression::Expr& expression,
    const mmcal::kernel::KernelSession& session,
    const DisplaySettings& settings) {
    if (!settings.fixedDigits)
        return expression;
    return fixedApproximation(expression, *settings.fixedDigits, session);
}

[[nodiscard]] DisplaySettings resultDisplaySettings(
    const mmcal::kernel::KernelSession& session, DisplaySettings settings) {
    // inputForm is an explicit request to copy this result. Use its lowered
    // input head so whitespace and grouping do not affect the display policy.
    const auto* input = session.inputHistory(session.inputCount());
    if (input && session.builtinRegistry().isCallTo(*input, mmcal::evaluation::BuiltinId::InputForm)) {
        settings.fixedDigits.reset();
        settings.layout = mmcal::cli::OutputLayout::Single;
    }
    return settings;
}

[[nodiscard]] std::string formatForAutomatedDisplay(
    const mmcal::expression::Expr& expression,
    const mmcal::kernel::KernelSession& session,
    const DisplaySettings& settings) {
    const auto displayed = displayExpression(expression, session, settings);
    std::string text = mmcal::formatting::formatExpr(displayed);
    if (settings.fixedDigits)
        text = mmcal::formatting::trimRedundantFractionalZeros(text);
    return text;
}

[[nodiscard]] bool consoleOutputIsTerminal() noexcept {
#if defined(_WIN32)
    DWORD mode = 0;
    return ::GetConsoleMode(::GetStdHandle(STD_OUTPUT_HANDLE), &mode) != FALSE;
#elif defined(__linux__) || defined(__APPLE__)
    return ::isatty(STDOUT_FILENO) != 0;
#else
    return false;
#endif
}

[[nodiscard]] std::size_t consoleWidth() noexcept {
#if defined(_WIN32)
    CONSOLE_SCREEN_BUFFER_INFO info{};
    if (::GetConsoleScreenBufferInfo(::GetStdHandle(STD_OUTPUT_HANDLE), &info))
        return static_cast<std::size_t>(info.srWindow.Right - info.srWindow.Left + 1);
#elif defined(__linux__) || defined(__APPLE__)
    winsize size{};
    if (::isatty(STDOUT_FILENO) && ::ioctl(STDOUT_FILENO, TIOCGWINSZ, &size) == 0
        && size.ws_col != 0)
        return size.ws_col;
#endif
    return 100;
}

[[nodiscard]] std::string formatForInteractiveDisplay(
    const mmcal::expression::Expr& expression,
    const mmcal::kernel::KernelSession& session,
    const DisplaySettings& settings,
    std::size_t prefixWidth) {
    const auto displayed = displayExpression(expression, session, settings);
    const std::size_t width = consoleWidth();
    const std::size_t available = width > prefixWidth ? width - prefixWidth : width;
    const auto layout = settings.layout == mmcal::cli::OutputLayout::Auto
            && !consoleOutputIsTerminal()
        ? mmcal::cli::OutputLayout::Single
        : settings.layout;
    std::string text = mmcal::cli::formatReplExpression(displayed, layout, available);
    if (settings.fixedDigits)
        text = mmcal::formatting::trimRedundantFractionalZeros(text);
    return text;
}

void printInteractiveResult(
    std::ostream& output,
    std::string_view prefix,
    std::string_view formatted) {
    output << prefix;
    const std::string continuation(prefix.size(), ' ');
    for (const char character : formatted) {
        output.put(character);
        if (character == '\n')
            output << continuation;
    }
    output << '\n';
}

[[nodiscard]] std::string_view trim(std::string_view text) noexcept {
    while (!text.empty() && (text.front() == ' ' || text.front() == '\t'))
        text.remove_prefix(1);
    while (!text.empty() && (text.back() == ' ' || text.back() == '\t'))
        text.remove_suffix(1);
    return text;
}

enum class FixCommandResult { Unrecognized, Success, Invalid };

[[nodiscard]] FixCommandResult handleFixCommand(
    std::string_view line,
    DisplaySettings& settings,
    const mmcal::kernel::KernelSession& session,
    std::ostream& output,
    std::ostream& diagnostics, bool updateTitle) {
    line = trim(line);
    if (!line.starts_with(":fix"))
        return FixCommandResult::Unrecognized;
    if (line.size() > 4 && line[4] != ' ' && line[4] != '\t')
        return FixCommandResult::Unrecognized;

    std::string_view argument = trim(line.substr(4));
    if (argument.empty()) {
        output << "Display: " << displayModeName(settings) << '\n';
        return FixCommandResult::Success;
    }

    if (argument == "off") {
        settings.fixedDigits.reset();
        output << "Display: Exact\n";
        if (updateTitle)
            updateConsoleTitle(session, settings);
        return FixCommandResult::Success;
    }

    std::size_t digits = 0;
    const auto result = std::from_chars(
        argument.data(), argument.data() + argument.size(), digits);
    if (result.ec != std::errc{} || result.ptr != argument.data() + argument.size()
        || digits > 1000) {
        diagnostics << "Usage: :fix <0..1000>|off\n";
        return FixCommandResult::Invalid;
    }

    settings.fixedDigits = digits;
    output << "Display: " << displayModeName(settings) << '\n';
    if (updateTitle)
        updateConsoleTitle(session, settings);
    return FixCommandResult::Success;
}

[[nodiscard]] bool handleLayoutCommand(
    std::string_view line,
    DisplaySettings& settings,
    const mmcal::kernel::KernelSession& session,
    std::ostream& output) {
    line = trim(line);
    if (!line.starts_with(":layout"))
        return false;
    if (line.size() > 7 && line[7] != ' ' && line[7] != '\t')
        return false;

    const std::string_view argument = trim(line.substr(7));
    if (argument.empty()) {
        output << "Layout: " << mmcal::cli::outputLayoutName(settings.layout) << '\n';
        return true;
    }
    if (argument == "auto")
        settings.layout = mmcal::cli::OutputLayout::Auto;
    else if (argument == "single")
        settings.layout = mmcal::cli::OutputLayout::Single;
    else if (argument == "multi")
        settings.layout = mmcal::cli::OutputLayout::Multi;
    else {
        output << "Usage: :layout <auto|single|multi>\n";
        return true;
    }
    output << "Layout: " << mmcal::cli::outputLayoutName(settings.layout) << '\n';
    updateConsoleTitle(session, settings);
    return true;
}

[[nodiscard]] bool isExitCommand(std::string_view line) noexcept {
    line = trim(line);
    return line == ":quit" || line == ":exit";
}

[[nodiscard]] bool invalidCommandEncoding(std::string_view line) noexcept {
    if (!trim(line).starts_with(':'))
        return false;
    while (!line.empty()) {
        const auto bytes = mmcal::source::utf8ScalarLength(line);
        if (bytes == 0)
            return true;
        line.remove_prefix(bytes);
    }
    return false;
}

bool readReplExpression(InputLines& lines, std::string& source, std::ostream& output) {
    if (!lines.read(source))
        return false;
    if (trim(source).starts_with(':'))
        return true;

    std::string expected;
    bool quoted = false;
    std::string_view part = source;
    std::string next;
    for (;;) {
        bool escaped = false;
        for (std::size_t i = 0; i < part.size(); ++i) {
            const char ch = part[i];
            if (quoted) {
                if (escaped) escaped = false;
                else if (ch == '\\') escaped = true;
                else if (ch == '"') quoted = false;
                continue;
            }
            switch (ch) {
            case '"': quoted = true; break;
            case '(': expected.push_back(')'); break;
            case '[': expected.push_back(']'); break;
            case '{': expected.push_back('}'); break;
            case ')': case ']': case '}':
                if (expected.empty())
                    return true;
                // 内側の閉じ括弧を間違えても，外側の分岐中の各行を単独実行しない。
                // 括弧の種類と位置の診断は，式をまとめてからパーサーに委ねる。
                if (ch != expected.back() && expected.size() == 1) {
                    const auto tail = trim(part.substr(i + 1));
                    if (tail.starts_with(',') || tail.starts_with(';'))
                        break;
                }
                expected.pop_back();
                break;
            }
        }
        if (!quoted && expected.empty())
            return true;
        ConsoleCancellationScope cancellationScope;
        output << "...> " << std::flush;
        const bool received = lines.read(next);
        if (lines.interrupted() || (received && trim(next) == ":cancel")) {
            std::cin.clear();
            std::clearerr(stdin);
            source.clear();
            output << "Input cancelled.\n";
            return true;
        }
        if (!received) {
            output << "\nSyntaxError: Incomplete input at end of stream; expected "
                   << (quoted ? '"' : expected.back()) << ".\n";
            return false;
        }
        if (!quoted && isExitCommand(next))
            return false;
        source += '\n';
        source += next;
        part = next;
    }
}

void printInputHints(std::string_view source, std::ostream& output) {
    using mmcal::syntax::TokenKind;
    if (source.find('%') == std::string_view::npos) {
        const auto isDigit = [](char ch) { return ch >= '0' && ch <= '9'; };
        bool spacedDigits = false;
        for (auto i = source.find_first_of(" \t"); i != std::string_view::npos;) {
            const auto next = source.find_first_not_of(" \t", i);
            if (next == std::string_view::npos) break;
            if (i > 0 && isDigit(source[i - 1]) && isDigit(source[next])) {
                spacedDigits = true;
                break;
            }
            i = source.find_first_of(" \t", next);
        }
        if (!spacedDigits)
            return;
    }
    std::vector<mmcal::syntax::Token> tokens;
    try {
        tokens = mmcal::syntax::Lexer{source}.tokenize();
    } catch (const mmcal::error::CalcError&) {
        return; // The normal evaluation path emits the syntax error.
    }
    const auto decimalDigits = [](std::string_view token) {
        return token.find_first_not_of("0123456789") == std::string_view::npos;
    };
    bool grouping = false;
    bool percent = false;
    for (std::size_t i = 1; i + 1 < tokens.size(); ++i) {
        const auto& left = tokens[i - 1];
        const auto& right = tokens[i];
        if (left.kind == TokenKind::Number && right.kind == TokenKind::Number
            && left.span.end.line == right.span.begin.line) {
            const auto a = left.text(source);
            const auto b = right.text(source);
            grouping |= a.size() <= 3 && b.size() == 3 && decimalDigits(a) && decimalDigits(b);
        }
        if (right.kind == TokenKind::Percent && left.span.end.offset == right.span.begin.offset
            && (left.kind == TokenKind::Number || left.kind == TokenKind::Identifier
                || left.kind == TokenKind::RParen || left.kind == TokenKind::RBracket)) {
            const auto nextKind = tokens[i + 1].kind;
            percent |= nextKind == TokenKind::End || nextKind == TokenKind::RParen
                || nextKind == TokenKind::RBracket || nextKind == TokenKind::RBrace
                || nextKind == TokenKind::Comma;
        }
    }
    if (grouping)
        output << "Hint: Spaces between numbers mean multiplication. Join the digits for a single number.\n";
    if (percent)
        output << "Hint: An attached % multiplies by the previous result. Use /100 for a percentage or *% for the history product.\n";
}

[[nodiscard]] bool handleStatusCommand(
    std::string_view line,
    const mmcal::kernel::KernelSession& session,
    const DisplaySettings& settings,
    std::ostream& output) {
    if (trim(line) != ":status")
        return false;

    output << "Angle: " << angleModeName(session) << '\n'
           << "Display: " << displayModeName(settings) << '\n'
           << "Layout: " << mmcal::cli::outputLayoutName(settings.layout) << '\n'
           << "Evaluation: Exact-first\n"
           << "Definitions: "
           << session.environment().size() + session.userFunctions().size() << '\n'
           << "History: " << session.historySize() << '\n';
    return true;
}

[[nodiscard]] mmcal::cli::ExitCode exitCodeFor(mmcal::error::CalcErrorType type) noexcept {
    using mmcal::cli::ExitCode;
    using mmcal::error::CalcErrorType;

    switch (type) {
    case CalcErrorType::Syntax:
    case CalcErrorType::ResourceLimit:
        return ExitCode::Syntax;
    case CalcErrorType::Internal:
        return ExitCode::Internal;
    case CalcErrorType::Domain:
    case CalcErrorType::Type:
    case CalcErrorType::Overflow:
    case CalcErrorType::Name:
    case CalcErrorType::Evaluation:
        return ExitCode::Evaluation;
    }
    return ExitCode::Internal;
}

void printDiagnostics(
    const mmcal::kernel::KernelSession& session,
    std::ostream& output) {
    for (const mmcal::evaluation::EvaluationDiagnostic& diagnostic : session.diagnostics()) {
        output << (diagnostic.severity == mmcal::evaluation::DiagnosticSeverity::Warning
            ? "WARN: " : "INFO: ") << diagnostic.message;
        if (diagnostic.previousExpression)
            output << " (was "
                   << mmcal::formatting::formatExpr(*diagnostic.previousExpression) << ')';
        output << '\n';
    }
}

struct AutomatedLineResult final {
    mmcal::cli::ExitCode exitCode = mmcal::cli::ExitCode::Success;
    bool stop = false;
    bool hasDiagnostics = false;
};

[[nodiscard]] AutomatedLineResult runAutomatedLine(
    std::string_view line,
    mmcal::kernel::KernelSession& session,
    DisplaySettings& settings,
    std::ostream& output,
    std::ostream& diagnostics) {
    using namespace mmcal;

    if (invalidCommandEncoding(line)) {
        diagnostics << "SyntaxError: Invalid UTF-8 byte in command\n";
        return {cli::ExitCode::Syntax, false};
    }
    if (mmcal::cli::handleReplHelpCommand(line, session.builtinRegistry(), output)
        || handleStatusCommand(line, session, settings, output))
        return {};
    const auto fixResult = handleFixCommand(line, settings, session, output, diagnostics, false);
    if (fixResult == FixCommandResult::Invalid)
        return {cli::ExitCode::Argument, false};
    if (fixResult == FixCommandResult::Success)
        return {};

    if (isExitCommand(line))
        return {cli::ExitCode::Success, true};

    const std::string_view commandLine = trim(line);
    if (!commandLine.empty() && commandLine.front() == ':') {
        if (commandLine == ":layout" || commandLine.starts_with(":layout ")
            || commandLine.starts_with(":layout\t"))
            diagnostics << ":layout is available only in the interactive REPL.\n";
        else
            diagnostics << "Unknown command. Type :help for commands.\n";
        return {cli::ExitCode::Evaluation, false};
    }

    try {
        const expression::Expr result = evaluateWithConsoleCancellation(session, line);
        if (session.exitRequested())
            return {cli::ExitCode::Success, true};
        if (session.clearRequested()) {
            output << "Cleared\n";
            return {};
        }

        printDiagnostics(session, diagnostics);
        output << formatForAutomatedDisplay(result, session, resultDisplaySettings(session, settings)) << '\n';
        return {cli::ExitCode::Success, false, !session.diagnostics().empty()};
    }
    catch (const error::CalcError& exception) {
        diagnostics << error::errorMessage(exception) << '\n';
        return {exitCodeFor(exception.type()), false};
    }
    catch (const std::exception& exception) {
        diagnostics << error::errorMessage(
            error::CalcError{error::CalcErrorType::Internal, exception.what()}) << '\n';
        return {cli::ExitCode::Internal, false};
    }
}

[[nodiscard]] int runAutomated(
    const mmcal::cli::StartupOptions& startup,
    mmcal::kernel::KernelSession& session,
    DisplaySettings& settings) {
    using mmcal::cli::ExitCode;

    ExitCode overall = ExitCode::Success;
    const auto runLine = [&](std::string_view line, std::size_t physicalLine = 0) {
        const AutomatedLineResult result = runAutomatedLine(
            line, session, settings, std::cout, std::cerr);
        if (physicalLine && (result.exitCode != ExitCode::Success || result.hasDiagnostics))
            std::cerr << "At stdin line " << physicalLine << '\n';
        if (static_cast<int>(result.exitCode) > static_cast<int>(overall))
            overall = result.exitCode;
        return result.stop;
    };

    if (startup.inputMode == mmcal::cli::InputMode::Evaluate) {
        static_cast<void>(runLine(*startup.expression));
        return static_cast<int>(overall);
    }

    std::string line;
    InputLines lines;
    std::size_t physicalLine = 0;
    while (lines.read(line)) {
        ++physicalLine;
        if (trim(line).empty())
            continue;
        if (runLine(line, physicalLine))
            break;
    }
    return static_cast<int>(overall);
}

} // namespace

#if defined(_WIN32)
int wmain(int argc, wchar_t* argv[]) {
    ConsoleOutputEncoding consoleOutput;
#else
int main(int argc, char* argv[]) {
#endif
    using namespace mmcal;

    cli::StartupOptions startup;
    try {
#if defined(_WIN32)
        std::vector<std::string> arguments;
        for (int index = 1; index < argc; ++index)
            arguments.push_back(utf8FromWide(argv[index]));
        const std::vector<std::string_view> views(arguments.begin(), arguments.end());
        startup = cli::parseStartupOptions(views);
#else
        startup = cli::parseStartupOptions(argc, argv);
#endif
    }
    catch (const std::exception& error) {
        std::cerr << "Argument error: " << error.what() << '\n';
        cli::printUsage(std::cerr);
        return static_cast<int>(cli::ExitCode::Argument);
    }

    if (startup.showHelp) {
        cli::printUsage(std::cout);
        return 0;
    }

    if (startup.showVersion) {
        std::cout << "mmCal " MMCAL_VERSION_STRING << '\n';
        return 0;
    }

    kernel::KernelSession session;
    if (startup.angleUnit)
        session.setDefaultAngleUnit(*startup.angleUnit);

    DisplaySettings displaySettings;
    displaySettings.fixedDigits = startup.fixedDigits;
    if (startup.outputLayout)
        displaySettings.layout = *startup.outputLayout;

    if (startup.inputMode != cli::InputMode::Interactive)
        return runAutomated(startup, session, displaySettings);

    updateConsoleTitle(session, displaySettings);

    std::cout << "================================\n"
                 "  mm Calculator " MMCAL_VERSION_STRING "\n"
                 "        mmKreutzef 2021-2027\n"
                 "================================\n";

    std::string line;
    InputLines lines;
    while (true) {
        const std::size_t inputNumber = session.nextInputNumber();
        std::cout << "\nIn [" << inputNumber << "]> " << std::flush;
        if (!readReplExpression(lines, line, std::cout))
            break;
        if (trim(line).empty())
            continue;

        if (invalidCommandEncoding(line)) {
            std::cout << "SyntaxError: Invalid UTF-8 byte in command\n";
            continue;
        }
        if (cli::handleReplHelpCommand(line, session.builtinRegistry(), std::cout)
            || handleFixCommand(line, displaySettings, session, std::cout, std::cout, true)
                != FixCommandResult::Unrecognized
            || handleLayoutCommand(line, displaySettings, session, std::cout)
            || handleStatusCommand(line, session, displaySettings, std::cout))
            continue;
        if (isExitCommand(line))
            break;

        const std::string_view commandLine = trim(line);
        if (commandLine == ":cancel") {
            std::cout << "No unfinished input.\n";
            continue;
        }
        if (!commandLine.empty() && commandLine.front() == ':') {
            std::cout << "Unknown command. Type :help for commands.\n";
            continue;
        }

        try {
            printInputHints(line, std::cout);
            const expression::Expr result = evaluateWithConsoleCancellation(session, line);
            if (session.exitRequested())
                break;
            if (session.clearRequested()) {
                std::cout << "Cleared\n";
                updateConsoleTitle(session, displaySettings);
                continue;
            }

            printDiagnostics(session, std::cout);
            const std::string prefix = "Out[" + std::to_string(inputNumber) + "]> ";
            printInteractiveResult(
                std::cout, prefix,
                formatForInteractiveDisplay(
                    result, session, resultDisplaySettings(session, displaySettings), prefix.size()));
            updateConsoleTitle(session, displaySettings);
        }
        catch (const error::CalcError& exception) {
            std::cout << error::errorMessage(exception) << '\n';
        }
        catch (const std::exception& exception) {
            std::cout << error::errorMessage(
                error::CalcError{error::CalcErrorType::Internal, exception.what()}) << '\n';
        }
    }

    std::cout << "\nbye..nara...\n";
    return 0;
}
