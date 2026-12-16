// Regression tests for kernel session.
#include "kernel_session_tests.hpp"
#include "../../version.h"

#include "cli/repl_help.hpp"
#include "cli/repl_layout.hpp"
#include "cli/startup_options.hpp"
#include "error/error_message.hpp"
#include "formatting/expr_formatter.hpp"
#include "kernel/kernel_session.hpp"
#include "test_framework.hpp"
#include "test_working_directory.hpp"

#include <algorithm>
#include <array>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>

namespace mmcal::tests {
namespace {

[[nodiscard]] std::string readFile(const std::filesystem::path& path) {
    std::ifstream input(path, std::ios::binary);
    if (!input)
        throw std::runtime_error("Could not read the expected test output");
    return {std::istreambuf_iterator<char>{input}, std::istreambuf_iterator<char>{}};
}

[[nodiscard]] std::string evaluateAndFormat(
    kernel::KernelSession& session,
    std::string_view source) {
    return formatting::formatExpr(session.evaluate(source));
}

[[nodiscard]] error::CalcError evaluateError(
    kernel::KernelSession& session,
    std::string_view source) {
    try {
        static_cast<void>(session.evaluate(source));
    }
    catch (const error::CalcError& exception) {
        return exception;
    }

    throw std::logic_error("Expected CalcError was not thrown");
}

[[nodiscard]] std::size_t maximumParenthesisDepth(std::string_view text) {
    std::size_t depth = 0;
    std::size_t maximum = 0;
    for (const char character : text) {
        if (character == '(') {
            ++depth;
            maximum = std::max(maximum, depth);
        }
        else if (character == ')' && depth != 0) {
            --depth;
        }
    }
    return maximum;
}

} // namespace

void runKernelSessionTests(TestRunner& tests) {
    const TestWorkingDirectory workspace{tests};
    {
        kernel::KernelSession smoothSession;
        const auto check = [&](std::string_view source, std::string_view expected) {
            tests.expectEqual(evaluateAndFormat(smoothSession,source),std::string{expected},
                "SmoothQ: " + std::string{source});
            tests.expect(smoothSession.diagnostics().empty(),"SmoothQ emits no speculative failure warning");
        };
        check("smoothQ[x^3+sin[x],{x,-2,2},2]","True");
        check("smoothQ[abs[x],{x,0},0]","True");
        check("smoothQ[abs[x^2+1],{x,-2,2},2]","True");
        check("smoothQ[abs[sin[x]]^2,{x,-2,2},2]","True");
        check("smoothQ[abs[1/x],{x,0},0]","False");
        check("smoothQ[abs[1/x]^3,{x,0},0]","False");
        check("smoothQ[abs[x],{x,0},1]","False");
        check("smoothQ[abs[x]^3,{x,0},2]","True");
        check("smoothQ[abs[x]^3,{x,-2,2},2]","True");
        check("smoothQ[abs[x],{x,0,1},2]","True");
        check("smoothQ[abs[x],{x,-1,0},2]","True");
        check("smoothQ[abs[x],{x,-1,1},1]","False");
        check("smoothQ[1/x,{x,0},0]","False");
        check("smoothQ[x/x,{x,0},0]","False");
        check("smoothQ[1/(x^2+1),{x,-2,2},2]","True");
        check("smoothQ[1/(x^2-2),{x,-2,2},0]","False");
        check("smoothQ[1/(x^2-2),{x,-1,1},2]","True");
        check("smoothQ[log[x],{x,1,2},2]","True");
        check("smoothQ[log[x],{x,0},0]","False");
        check("smoothQ[sqrt[x],{x,0,1},0]","True");
        check("smoothQ[sqrt[x],{x,0,1},1]","False");
        check("smoothQ[sqrt[x^2],{x,0},1]","False");
        check("smoothQ[sqrt[x^2],{x,0,1},2]","True");
        check("smoothQ[sqrt[x^2],{x,-1,0},2]","True");
        check("smoothQ[sqrt[x^4],{x,0},2]","True");
        check("smoothQ[x^(3/2),{x,0},1]","True");
        check("smoothQ[x^(3/2),{x,0},2]","False");
        check("smoothQ[cbrt[x^3],{x,0},2]","True");
        check("smoothQ[cbrt[x^3],{x,-1,1},2]","True");
        check("smoothQ[sqrt[x],{x,1,2},1+1]","True");
        check("smoothQ[cases[sin[x]/x if x!=0;1 if x==0],{x,0},2]","True");
        check("smoothQ[cases[sin[x]/x if x!=0;1 if x==0],{x,-1,1},2]","True");
        check("smoothQ[cases[sin[x]/x if x!=0;2 if x==0],{x,0},0]","False");
        check("smoothQ[cases[x^2 if x!=0],{x,0},0]","False");
        check("smoothQ[cases[x^2 if x>=0;-x^2 if x<0],{x,0},1]","True");
        check("smoothQ[cases[x^2 if x>=0;-x^2 if x<0],{x,0},2]","False");
        check("smoothQ[cases[1 if x>=0;0 if x<0],{x,0},0]","False");
        check("smoothQ[cases[1 if x>=0;0 if x<0],{x,0,1},2]","True");
        check("smoothQ[cases[f[x] if x<0;x^2 if x>=0],{x,1,2},2]","True");
        check("smoothQ[{x^2,abs[x]},{x,0},1]","False");
        check("smoothQ[{},{x,-1,1},2]","True");
        check("smoothQ[log[a]+x,{x,0},2,a>0]","True");
        check("smoothQ[cases[log[a]+x if x<=0;log[a]+x if x>0],{x,0},2,a>0]","True");
        check("smoothQ[cases[x/a if x<=0;x/a if x>0],{x,0},2,a!=0]","True");
        check("smoothQ[cases[a*x if x<=0;b*x if x>0],{x,0},1,a==b]","True");
        for (const std::string source : {
            "smoothQ[f[x],{x,0},1]",
            "smoothQ[cases[exp[-1/x^2] if x!=0;0 if x==0],{x,0},1]",
            "smoothQ[cases[sin[1/x] if x!=0;0 if x==0],{x,0},0]",
            "smoothQ[cases[a*x if x<=0;b*x if x>0],{x,0},1]",
            "smoothQ[log[a]+x,{x,0},1]",
            "smoothQ[abs[x],{x,0},1,x==0]"}) {
            if (source=="smoothQ[abs[x],{x,0},1,x==0]") {check(source,"False");continue;}
            tests.expect(evaluateAndFormat(smoothSession,source).find("smoothQ[")==0,
                "SmoothQ keeps Unknown separate from False: " + source);
            tests.expect(smoothSession.diagnostics().empty(),"SmoothQ Unknown is a normal result");
        }
        static_cast<void>(smoothSession.evaluate("x:=9"));
        check("smoothQ[abs[x],{x,0},1]","False");
        check("smoothQ[abs[x],{x,0},1,x==0]","False");
        check("smoothQ[x^2,{x,0,1},2]","True");
        tests.expect(evaluateError(smoothSession,"smoothQ[x,{x,0},3]").type()==error::CalcErrorType::Domain,
            "SmoothQ does not interpret finite support as arbitrary order support");
    }
    {
        const std::array<std::string_view, 2> arguments{"--eval", "1+2"};
        const cli::StartupOptions options = cli::parseStartupOptions(arguments);
        tests.expect(
            options.inputMode == cli::InputMode::Evaluate
                && options.expression == std::optional<std::string>{"1+2"},
            "CLI: --eval selects single-expression automation mode");
    }
    {
        const std::array<std::string_view, 1> canonical{"--batch"};
        tests.expect(
            cli::parseStartupOptions(canonical).inputMode == cli::InputMode::Batch,
            "CLI: --batch selects line-oriented automation mode");
    }
    {
        const std::array<std::string_view, 1> canonical{"--version"};
        const std::array<std::string_view, 1> shortForm{"-v"};
        tests.expect(
            cli::parseStartupOptions(canonical).showVersion
                && cli::parseStartupOptions(shortForm).showVersion,
            "CLI: -v and --version select version output");
    }
    {
        const std::array<std::string_view, 2> arguments{"--layout", "multi"};
        const cli::StartupOptions options = cli::parseStartupOptions(arguments);
        tests.expect(
            options.outputLayout == std::optional<cli::OutputLayout>{cli::OutputLayout::Multi},
            "CLI: --layout selects interactive output layout");
    }
    tests.expectThrows<std::invalid_argument>([] {
        const std::array<std::string_view, 3> arguments{"--layout", "multi", "--batch"};
        static_cast<void>(cli::parseStartupOptions(arguments));
    }, "CLI: --layout is rejected for automation modes");
    tests.expectThrows<std::invalid_argument>([] {
        const std::array<std::string_view, 1> arguments{"--bach"};
        static_cast<void>(cli::parseStartupOptions(arguments));
    }, "CLI: removed --bach alias is rejected");
    tests.expectThrows<std::invalid_argument>([] {
        const std::array<std::string_view, 3> arguments{"--batch", "--eval", "1"};
        static_cast<void>(cli::parseStartupOptions(arguments));
    }, "CLI: input modes are mutually exclusive");
    tests.expectThrows<std::invalid_argument>([] {
        const std::array<std::string_view, 1> arguments{"--eval"};
        static_cast<void>(cli::parseStartupOptions(arguments));
    }, "CLI: --eval requires an expression");
    tests.expect(
        static_cast<int>(cli::ExitCode::Argument) == 2
            && static_cast<int>(cli::ExitCode::Syntax) == 3
            && static_cast<int>(cli::ExitCode::Evaluation) == 4
            && static_cast<int>(cli::ExitCode::Internal) == 5,
        "CLI: automation exit-code contract is stable");

    {
        kernel::KernelSession ruleSession;
        tests.expectEqual(
            evaluateAndFormat(ruleSession, "PlotRange:=7"),
            std::string{"7"},
            "Rule: option-like identifiers remain ordinary user symbols rather than reserved words");
        tests.expectEqual(
            evaluateAndFormat(ruleSession, "PlotRange->PlotRange+1"),
            std::string{"PlotRange -> 8"},
            "Rule: held left side is unaffected by an existing symbol definition");
        tests.expectEqual(
            evaluateAndFormat(ruleSession, "Rule[PlotRange,PlotRange+2]"),
            std::string{"PlotRange -> 9"},
            "Rule: explicit head has the same HoldFirst semantics as arrow syntax");
        tests.expect(
            evaluateError(ruleSession, "Rule:=1").type() == error::CalcErrorType::Syntax,
            "Rule: the builtin head itself remains protected");
    }

    {
        kernel::KernelSession plotNormalSession;
        tests.expectEqual(
            evaluateAndFormat(
                plotNormalSession,
                "arrayRank[toNormal[Plot[x^2,{x,-2,2}]]]"),
            std::string{"2"},
            "toNormal Plot: one continuous curve materializes as an N x 2 Array");
        tests.expectEqual(
            evaluateAndFormat(
                plotNormalSession,
                "length[toNormal[Plot[1/x,{x,-4,4}]]]"),
            std::string{"2"},
            "toNormal Plot: discontinuities preserve independent segment arrays");
        tests.expectEqual(
            evaluateAndFormat(
                plotNormalSession,
                "length[toNormal[Plot[{sin[x],cos[x]},{x,-Pi,Pi}]]]"),
            std::string{"2"},
            "toNormal Plot: multiple curves preserve curve identity");
        tests.expectEqual(
            evaluateAndFormat(
                plotNormalSession,
                "arrayRank[at[toNormal[Plot[{sin[x],cos[x]},{x,-Pi,Pi}]],0]]"),
            std::string{"2"},
            "toNormal Plot: each continuous curve remains an N x 2 Array");
        tests.expectEqual(
            evaluateAndFormat(
                plotNormalSession,
                "length[toNormal[ParametricPlot[{cos[t],sin[t]},{t,0,2Pi},PlotPoints->200]]]"
                ">length[toNormal[ParametricPlot[{cos[t],sin[t]},{t,0,2Pi},PlotPoints->100]]]"),
            std::string{"True"},
            "toNormal ParametricPlot: exact geometry is sampled on demand and honors PlotPoints density");
        tests.expectEqual(
            evaluateAndFormat(
                plotNormalSession,
                "length[toNormal[ParametricPlot[{cos[t]+cos[2t]/2,sin[t]+sin[4t]/4},{t,0,4Pi}]]]"
                "==length[toNormal[ParametricPlot[{cos[t]+cos[2t]/2,sin[t]+sin[4t]/4},{t,0,2Pi}]]]"),
            std::string{"True"},
            "toNormal ParametricPlot: proven period reduction is reflected in materialized samples");
    }

    {
        kernel::KernelSession plotSession;
        const std::filesystem::path path{"mmcal_plot_export_test.svg"};
        const std::string exported = evaluateAndFormat(
            plotSession,
            "Export[Plot[sin[x],{x,-Pi,Pi}],\"mmcal_plot_export_test.svg\"]");
        const std::string svg = readFile(path);
        tests.expect(
            exported == "\"mmcal_plot_export_test.svg\""
                && svg.find("width=\"150mm\" height=\"100mm\"") != std::string::npos
                && svg.find("data-mmcal-kind=\"curve\"") != std::string::npos
                && svg.find(">0</text>") == std::string::npos,
            "Plot/Export: canonical Plot syntax writes a fixed 150x100 mm SVG without origin labels");
    }

    {
        kernel::KernelSession plotSession;
        const std::filesystem::path path{"mmcal_plot_export_test.png"};
        const std::filesystem::path explicitPath{"mmcal_plot_explicit_png_test.dat.png"};
        const std::filesystem::path transparentPath{"mmcal_plot_transparent_png_test.png"};
        const std::filesystem::path whitePath{"mmcal_plot_white_png_test.png"};
        const std::filesystem::path webpPath{"mmcal_plot_export_test.webp"};
        const std::filesystem::path explicitWebpPath{"mmcal_plot_explicit_webp_test.dat.webp"};
        const std::string exported = evaluateAndFormat(
            plotSession,
            "Export[Plot[sin[x],{x,-Pi,Pi}],\"mmcal_plot_export_test.png\",ImageSize->{750,500},Antialiasing->4]");
        const std::string explicitExported = evaluateAndFormat(
            plotSession,
            "Export[Plot[x^2,{x,-2,2}],\"mmcal_plot_explicit_png_test.dat\",\"PNG\",DPI->254]");
        const std::string transparentExported = evaluateAndFormat(
            plotSession,
            "Export[Plot[x,{x,-1,1}],\"mmcal_plot_transparent_png_test.png\",Background->None]");
        const std::string whiteExported = evaluateAndFormat(
            plotSession,
            "Export[Plot[x,{x,-1,1}],\"mmcal_plot_white_png_test.png\",Background->White]");
        const std::string webpExported = evaluateAndFormat(
            plotSession,
            "Export[Plot[sin[x],{x,-Pi,Pi}],\"mmcal_plot_export_test.webp\",ImageSize->{300,200},Antialiasing->2,Background->None]");
        const std::string explicitWebpExported = evaluateAndFormat(
            plotSession,
            "Export[Plot[x^2,{x,-2,2}],\"mmcal_plot_explicit_webp_test.dat\",\"WEBP\",ImageSize->{150,100}]");
        const std::string png = readFile(path);
        const auto byte = [&](std::size_t offset) {
            return static_cast<unsigned char>(png[offset]);
        };
        const std::uint32_t width = png.size() >= 24
            ? (static_cast<std::uint32_t>(byte(16)) << 24u)
                | (static_cast<std::uint32_t>(byte(17)) << 16u)
                | (static_cast<std::uint32_t>(byte(18)) << 8u)
                | static_cast<std::uint32_t>(byte(19))
            : 0u;
        const std::uint32_t height = png.size() >= 24
            ? (static_cast<std::uint32_t>(byte(20)) << 24u)
                | (static_cast<std::uint32_t>(byte(21)) << 16u)
                | (static_cast<std::uint32_t>(byte(22)) << 8u)
                | static_cast<std::uint32_t>(byte(23))
            : 0u;
        const std::string webp = readFile(webpPath);
        std::uint32_t webpWidth = 0;
        std::uint32_t webpHeight = 0;
        if (webp.size() >= 25 && webp.compare(0, 4, "RIFF", 4) == 0
            && webp.compare(8, 8, "WEBPVP8L", 8) == 0
            && static_cast<unsigned char>(webp[20]) == 0x2f) {
            const std::uint32_t header = static_cast<std::uint32_t>(static_cast<unsigned char>(webp[21]))
                | (static_cast<std::uint32_t>(static_cast<unsigned char>(webp[22])) << 8u)
                | (static_cast<std::uint32_t>(static_cast<unsigned char>(webp[23])) << 16u)
                | (static_cast<std::uint32_t>(static_cast<unsigned char>(webp[24])) << 24u);
            webpWidth = (header & 0x3fffu) + 1u;
            webpHeight = ((header >> 14u) & 0x3fffu) + 1u;
        }
        tests.expect(
            exported == "\"mmcal_plot_export_test.png\""
                && explicitExported == "\"mmcal_plot_explicit_png_test.dat.png\""
                && transparentExported == "\"mmcal_plot_transparent_png_test.png\""
                && whiteExported == "\"mmcal_plot_white_png_test.png\""
                && std::filesystem::is_regular_file(explicitPath)
                && std::filesystem::is_regular_file(transparentPath)
                && std::filesystem::is_regular_file(whitePath)
                && png.size() > 64
                && png.compare(0, 8, "\x89PNG\r\n\x1a\n", 8) == 0
                && width == 750 && height == 500
                && png.find("pHYs") != std::string::npos
                && png.find("IDAT") != std::string::npos,
            "Plot/Export PNG: extension inference, explicit format, raster options, pHYs, and IDAT are wired through Export");
        tests.expect(
            webpExported == "\"mmcal_plot_export_test.webp\""
                && explicitWebpExported == "\"mmcal_plot_explicit_webp_test.dat.webp\""
                && std::filesystem::is_regular_file(explicitWebpPath)
                && webpWidth == 300 && webpHeight == 200,
            "Plot/Export WEBP: extension inference, explicit format, raster options, and LZ77 VP8L are wired through Export");
        tests.expect(
            evaluateError(plotSession,
                "Export[Plot[x,{x,-1,1}],\"bad.png\",DPI->254,ImageSize->{1500,1000}]").type()
                    == error::CalcErrorType::Domain
                && evaluateError(plotSession,
                    "Export[Plot[x,{x,-1,1}],\"bad.png\",Antialiasing->3]").type()
                    == error::CalcErrorType::Domain
                && evaluateError(plotSession,
                    "Export[Plot[x,{x,-1,1}],\"bad.png\",Background->Black]").type()
                    == error::CalcErrorType::Domain
                && evaluateError(plotSession,
                    "Export[Plot[x,{x,-1,1}],\"bad.svg\",Background->None]").type()
                    == error::CalcErrorType::Domain,
            "Plot/Export PNG: conflicting raster options, invalid option values, and raster options on vector formats are rejected");
    }

    {
        kernel::KernelSession plotSession;
        const std::filesystem::path squarePath{"mmcal_plot_options_square.svg"};
        const std::filesystem::path halfPath{"mmcal_plot_options_half.svg"};
        const std::filesystem::path rangePath{"mmcal_plot_options_range.svg"};
        const std::filesystem::path ticksTruePath{"mmcal_plot_options_ticks_true.svg"};
        const std::filesystem::path ticksFalsePath{"mmcal_plot_options_ticks_false.svg"};
        const std::filesystem::path points100Path{"mmcal_plot_options_points_100.svg"};
        const std::filesystem::path points200Path{"mmcal_plot_options_points_200.svg"};
        const std::filesystem::path pointsShowPath{"mmcal_plot_options_points_show.svg"};

        static_cast<void>(plotSession.evaluate("PlotRange:=99"));
        static_cast<void>(plotSession.evaluate("AspectRatio:=99"));
        static_cast<void>(plotSession.evaluate("Ticks:=99"));
        static_cast<void>(plotSession.evaluate("PlotPoints:=999"));
        static_cast<void>(evaluateAndFormat(
            plotSession,
            "Export[Plot[sin[x],{x,-Pi,Pi},AspectRatio->1],\"mmcal_plot_options_square.svg\"]"));
        static_cast<void>(evaluateAndFormat(
            plotSession,
            "Export[Plot[sin[x],{x,-Pi,Pi},AspectRatio->0.5],\"mmcal_plot_options_half.svg\"]"));
        static_cast<void>(evaluateAndFormat(
            plotSession,
            "Export[Plot[10x,{x,-1,1},PlotRange->{-1,1}],\"mmcal_plot_options_range.svg\"]"));
        static_cast<void>(evaluateAndFormat(
            plotSession,
            "Export[Plot[sin[x],{x,-Pi,Pi},Ticks->True],\"mmcal_plot_options_ticks_true.svg\"]"));
        static_cast<void>(evaluateAndFormat(
            plotSession,
            "Export[Plot[sin[x],{x,-Pi,Pi},Ticks->False],\"mmcal_plot_options_ticks_false.svg\"]"));
        static_cast<void>(evaluateAndFormat(
            plotSession,
            "Export[Plot[sin[x],{x,-Pi,Pi},PlotPoints->100],\"mmcal_plot_options_points_100.svg\"]"));
        static_cast<void>(evaluateAndFormat(
            plotSession,
            "Export[Plot[sin[x],{x,-Pi,Pi},PlotPoints->200],\"mmcal_plot_options_points_200.svg\"]"));
        static_cast<void>(evaluateAndFormat(
            plotSession,
            "Export[Show[Plot[sin[x],{x,-Pi,Pi},PlotPoints->100],Plot[cos[x],{x,-Pi,Pi},PlotPoints->200]],\"mmcal_plot_options_points_show.svg\"]"));

        const std::string square = readFile(squarePath);
        const std::string half = readFile(halfPath);
        const std::string ranged = readFile(rangePath);
        const std::string ticksTrue = readFile(ticksTruePath);
        const std::string ticksFalse = readFile(ticksFalsePath);
        const std::string points100 = readFile(points100Path);
        const std::string points200 = readFile(points200Path);
        const std::string pointsShow = readFile(pointsShowPath);

        tests.expect(
            square.find("width=\"150mm\" height=\"150mm\"") != std::string::npos
                && half.find("width=\"150mm\" height=\"75mm\"") != std::string::npos,
            "Plot options: AspectRatio is height/width, so 1 gives 1:1 and 0.5 gives 1:2 while keeping the 150 mm default width");
        tests.expect(
            ranged.find("clip-path=\"url(#mmcal-clip-") != std::string::npos
                && ranged.find(">-1</text>") != std::string::npos
                && ranged.find(">1</text>") != std::string::npos,
            "Plot options: explicit PlotRange fixes the y viewport without Automatic padding and clips curve geometry to the inner plot area");
        tests.expect(
            ticksTrue.find("data-mmcal-kind=\"x-tick\"") != std::string::npos
                && ticksTrue.find("data-mmcal-kind=\"y-tick\"") != std::string::npos
                && ticksTrue.find("data-mmcal-kind=\"x-tick-label\"") != std::string::npos
                && ticksFalse.find("data-mmcal-kind=\"x-tick\"") == std::string::npos
                && ticksFalse.find("data-mmcal-kind=\"y-tick\"") == std::string::npos
                && ticksFalse.find("data-mmcal-kind=\"x-tick-label\"") == std::string::npos
                && ticksFalse.find("data-mmcal-kind=\"y-tick-label\"") == std::string::npos
                && ticksFalse.find("data-mmcal-kind=\"x-axis\"") != std::string::npos
                && ticksFalse.find("data-mmcal-kind=\"y-axis\"") != std::string::npos,
            "Plot options: Ticks->False removes major ticks and their labels while preserving both axes");
        tests.expect(
            points200.size() > points100.size()
                && pointsShow.find("data-mmcal-kind=\"curve\"") != std::string::npos,
            "Plot options: PlotPoints scales non-exact coarse density and Show permits per-curve density settings");
        tests.expect(
            evaluateError(plotSession,
                "Plot[x,{x,-1,1},PlotRange->{-1,1},PlotRange->{-2,2}]").type()
                    == error::CalcErrorType::Domain
                && evaluateError(plotSession,
                    "Plot[x,{x,-1,1},Ticks->True,Ticks->False]").type()
                    == error::CalcErrorType::Domain
                && evaluateError(plotSession,
                    "Plot[x,{x,-1,1},PlotPoints->100,PlotPoints->200]").type()
                    == error::CalcErrorType::Domain
                && evaluateError(plotSession,
                    "Plot[x,{x,-1,1},UnknownPlotOption->1]").type()
                    == error::CalcErrorType::Domain,
            "Plot options: duplicate and unknown option names are rejected without reserving option symbols globally");
        tests.expect(
            evaluateError(plotSession,
                "Export[Plot[x,{x,-1,1},AspectRatio->0],\"mmcal_plot_invalid_ratio.svg\"]").type()
                    == error::CalcErrorType::Domain
                && evaluateError(plotSession,
                    "Export[Plot[x,{x,-1,1},PlotRange->{1,-1}],\"mmcal_plot_invalid_range.svg\"]").type()
                    == error::CalcErrorType::Domain
                && evaluateError(plotSession,
                    "Plot[x,{x,-1,1},Ticks->1]").type()
                    == error::CalcErrorType::Type
                && evaluateError(plotSession,
                    "Plot[x,{x,-1,1},PlotPoints->49]").type()
                    == error::CalcErrorType::Domain
                && evaluateError(plotSession,
                    "Plot[x,{x,-1,1},PlotPoints->1025]").type()
                    == error::CalcErrorType::Domain
                && evaluateError(plotSession,
                    "Plot[x,{x,-1,1},PlotPoints->10.5]").type()
                    == error::CalcErrorType::Type,
            "Plot options: invalid numeric view options, non-Boolean Ticks, and out-of-range PlotPoints are rejected");
        tests.expect(
            evaluateError(plotSession,
                "Export[Show[Plot[x,{x,-1,1},Ticks->True],Plot[x^2,{x,-1,1},Ticks->False]],\"mmcal_plot_invalid_ticks_show.svg\"]").type()
                    == error::CalcErrorType::Domain
                && evaluateError(plotSession,
                    "toNormal[Show[Plot[x,{x,-1,1},Ticks->True],Plot[x^2,{x,-1,1},Ticks->False]]]").type()
                    == error::CalcErrorType::Domain,
            "Plot options: Show consumers preserve conflicting explicit Ticks as a domain error");

    }

    {
        kernel::KernelSession plotSession;
        const std::filesystem::path circlePath{"mmcal_parametric_circle.svg"};
        const std::filesystem::path multiPath{"mmcal_parametric_multi.svg"};
        const std::filesystem::path domainPath{"mmcal_parametric_domain.svg"};
        const std::filesystem::path optionsPath{"mmcal_parametric_options.svg"};
        const std::filesystem::path ellipsePath{"mmcal_parametric_ellipse.svg"};
        const std::filesystem::path harmonicPath{"mmcal_parametric_harmonic.svg"};
        const std::filesystem::path partialCirclePath{"mmcal_parametric_partial_circle.svg"};
        const std::filesystem::path quadraticPath{"mmcal_parametric_quadratic.svg"};
        const std::filesystem::path cubicPath{"mmcal_parametric_cubic.svg"};
        const std::filesystem::path ellipseEpsPath{"mmcal_parametric_ellipse.eps"};
        const std::filesystem::path ellipsePdfPath{"mmcal_parametric_ellipse.pdf"};

        const std::string held = evaluateAndFormat(
            plotSession, "ParametricPlot[{cos[u],sin[u]},{u,0,2Pi}]");
        static_cast<void>(evaluateAndFormat(
            plotSession,
            "Export[ParametricPlot[{cos[u],sin[u]},{u,0,2Pi}],\"mmcal_parametric_circle.svg\"]"));
        static_cast<void>(evaluateAndFormat(
            plotSession,
            "Export[ParametricPlot[{{cos[u],sin[u]},{2cos[u],sin[u]}},{u,0,2Pi}],\"mmcal_parametric_multi.svg\"]"));
        static_cast<void>(evaluateAndFormat(
            plotSession,
            "Export[ParametricPlot[{u,sqrt[u]},{u,-1,4}],\"mmcal_parametric_domain.svg\"]"));
        static_cast<void>(evaluateAndFormat(
            plotSession,
            "Export[ParametricPlot[{cos[u],sin[u]},{u,0,2Pi},AspectRatio->1,Ticks->False],\"mmcal_parametric_options.svg\"]"));
        static_cast<void>(evaluateAndFormat(
            plotSession,
            "Export[ParametricPlot[{3+2cos[u]+sin[u],-1+4cos[u]-2sin[u]},{u,0,2Pi}],\"mmcal_parametric_ellipse.svg\"]"));
        static_cast<void>(evaluateAndFormat(
            plotSession,
            "Export[ParametricPlot[{cos[u]+cos[2u]/2,sin[u]+sin[4u]/4},{u,0,4Pi}],\"mmcal_parametric_harmonic.svg\"]"));
        const bool harmonicPeriodInfo = !plotSession.diagnostics().empty()
            && plotSession.diagnostics().back().severity == evaluation::DiagnosticSeverity::Info
            && plotSession.diagnostics().back().code == "ParametricPlot::period"
            && plotSession.diagnostics().back().message.find("[0, 4Pi]") != std::string::npos
            && plotSession.diagnostics().back().message.find("[0, 2Pi]") != std::string::npos;
        static_cast<void>(evaluateAndFormat(
            plotSession,
            "Export[ParametricPlot[{cos[u],sin[u]},{u,0,5Pi}],\"mmcal_parametric_partial_circle.svg\"]"));
        const bool partialCircleNotReduced = plotSession.diagnostics().empty();
        static_cast<void>(evaluateAndFormat(
            plotSession,
            "Export[ParametricPlot[{u,u^2},{u,-2,2}],\"mmcal_parametric_quadratic.svg\"]"));
        static_cast<void>(evaluateAndFormat(
            plotSession,
            "Export[ParametricPlot[{u^3-3u,u^2-1},{u,-2,2}],\"mmcal_parametric_cubic.svg\"]"));
        static_cast<void>(evaluateAndFormat(
            plotSession,
            "Export[ParametricPlot[{3+2cos[u]+sin[u],-1+4cos[u]-2sin[u]},{u,0,2Pi}],\"mmcal_parametric_ellipse.eps\"]"));
        static_cast<void>(evaluateAndFormat(
            plotSession,
            "Export[ParametricPlot[{3+2cos[u]+sin[u],-1+4cos[u]-2sin[u]},{u,0,2Pi}],\"mmcal_parametric_ellipse.pdf\"]"));

        const std::string circle = readFile(circlePath);
        const std::string multi = readFile(multiPath);
        const std::string domain = readFile(domainPath);
        const std::string options = readFile(optionsPath);
        const std::string ellipse = readFile(ellipsePath);
        const std::string harmonic = readFile(harmonicPath);
        const std::string partialCircle = readFile(partialCirclePath);
        const std::string quadratic = readFile(quadraticPath);
        const std::string cubic = readFile(cubicPath);
        const std::string ellipseEps = readFile(ellipseEpsPath);
        const std::string ellipsePdf = readFile(ellipsePdfPath);
        const auto curveCount = [](const std::string& svg) {
            std::size_t count = 0;
            std::size_t position = 0;
            while ((position = svg.find("data-mmcal-kind=\"curve\"", position)) != std::string::npos) {
                ++count;
                ++position;
            }
            return count;
        };

        tests.expect(
            held == "ParametricPlot[{cos[u], sin[u]}, {u, 0, 2Pi}]"
                && circle.find("data-mmcal-kind=\"curve\"") != std::string::npos,
            "ParametricPlot: canonical held request exports a 2D curve");
        tests.expect(
            curveCount(multi) == 2,
            "ParametricPlot: a list of coordinate pairs exports multiple independent curves");
        tests.expect(
            domain.find("data-mmcal-kind=\"curve\"") != std::string::npos,
            "ParametricPlot: coordinate domains are intersected before sampling");
        tests.expect(
            options.find("width=\"150mm\" height=\"150mm\"") != std::string::npos
                && options.find("data-mmcal-kind=\"x-tick\"") == std::string::npos
                && options.find("data-mmcal-kind=\"y-tick\"") == std::string::npos
                && options.find("data-mmcal-kind=\"x-axis\"") != std::string::npos
                && options.find("data-mmcal-kind=\"y-axis\"") != std::string::npos,
            "ParametricPlot: AspectRatio and Ticks share Plot view semantics");
        tests.expect(
            circle.find("<ellipse ") != std::string::npos
                && circle.find(" rx=\"") != std::string::npos
                && circle.find(" ry=\"") != std::string::npos
                && circle.find("vector-effect=\"non-scaling-stroke\"") == std::string::npos
                && circle.find("transform=\"matrix(") == std::string::npos,
            "ParametricPlot: complete circles bake affine scale into ellipse radii without non-scaling-stroke");
        tests.expect(
            ellipse.find("<ellipse ") != std::string::npos
                && ellipse.find("transform=\"rotate(") != std::string::npos
                && ellipse.find("transform=\"matrix(") == std::string::npos
                && ellipse.find("vector-effect=\"non-scaling-stroke\"") == std::string::npos,
            "ParametricPlot: general ellipses retain exact geometry with rotation-only SVG transforms");
        tests.expect(
            harmonicPeriodInfo
                && harmonic.find("<path ") != std::string::npos
                && harmonic.find("<ellipse ") == std::string::npos,
            "ParametricPlot: mixed harmonics reduce an exactly repeated 2Pi period without false ellipse recognition");
        tests.expect(
            partialCircleNotReduced
                && partialCircle.find("<path ") != std::string::npos
                && partialCircle.find("<ellipse ") == std::string::npos,
            "ParametricPlot: non-integral repeated spans preserve traversal topology and are not period-reduced");
        tests.expect(
            quadratic.find(" Q ") != std::string::npos
                || quadratic.find(" Q") != std::string::npos,
            "ParametricPlot: degree-two polynomial coordinates retain exact quadratic Bezier geometry");
        tests.expect(
            cubic.find(" C ") != std::string::npos
                || cubic.find(" C") != std::string::npos,
            "ParametricPlot: degree-three polynomial coordinates retain exact cubic Bezier geometry");
        tests.expect(
            ellipseEps.find("0 0 1 0 360 arc") != std::string::npos
                && ellipseEps.find("concat") != std::string::npos,
            "ParametricPlot: EPS backend owns ellipse lowering through an affine PostScript arc");
        tests.expect(
            ellipsePdf.find("%PDF-1.4") == 0
                && ellipsePdf.find("% mmCal-semantic: curve") != std::string::npos,
            "ParametricPlot: PDF backend accepts the ellipse primitive and owns its vector lowering");
        tests.expect(
            evaluateError(plotSession,
                "ParametricPlot[{cos[u],sin[u]},{u,0,2Pi},PlotRange->{-2,2}]").type()
                == error::CalcErrorType::Domain,
            "ParametricPlot: one-dimensional PlotRange is rejected until 2D range syntax is defined");

    }

    {
        kernel::KernelSession session;
        const auto svgPath = std::filesystem::path{"mmcal_plot_precision_test.svg"};
        const auto pngPath = std::filesystem::path{"mmcal_plot_round_test.png"};
        static_cast<void>(evaluateAndFormat(session,
            "Export[ListPlot[{{10^20,0},{10^20+1,1}},Joined->True],\"mmcal_plot_precision_test.svg\"]"));
        const auto translated = readFile(svgPath);
        const std::string marker = "<circle cx=\"";
        const auto left = translated.find(marker);
        const auto right = left == std::string::npos ? left : translated.find(marker, left + marker.size());
        tests.expect(right != std::string::npos
                && std::stod(translated.substr(right + marker.size()))
                    - std::stod(translated.substr(left + marker.size())) > 100.0
                && translated.find(">+1e+20</text>") != std::string::npos
                && translated.find(">0.2</text>") != std::string::npos,
            "ListPlot: translated exact points remain distinct with unique ticks and an explicit axis offset");
        static_cast<void>(evaluateAndFormat(session,
            "Export[Show[Plot[x,{x,0,1}],ListPlot[{{0,0}},Ticks->False,AspectRatio->1]],"
            "\"mmcal_plot_precision_test.svg\"]"));
        const auto mixed = readFile(svgPath);
        tests.expect(mixed.find("width=\"150mm\" height=\"150mm\"") != std::string::npos
                && mixed.find("data-mmcal-kind=\"x-tick\"") == std::string::npos,
            "Show: explicit display options on a later ListPlot apply to the combined canvas");
        static_cast<void>(evaluateAndFormat(session,
            "Export[Plot[x,{x,0,1}],\"mmcal_plot_round_test.png\",ImageSize->{100,67}]"));
        const auto raster = readFile(pngPath);
        tests.expect(raster.size() >= 24 && raster.substr(16, 8) == std::string{"\0\0\0\x64\0\0\0\x43", 8},
            "Export: an explicit 100 by 67 raster agrees with integer rounding at 17 dpi");
        tests.expect(evaluateError(session,
                "Export[Plot[x,{x,0,1}],\"mmcal_plot_round_test.png\",ImageSize->{100,100}]").type()
                    == error::CalcErrorType::Domain
                && evaluateError(session, "Export[Plot[x,{x,0,1}],\"./\",\"SVG\"]").type()
                    == error::CalcErrorType::Domain,
            "Export: mismatched raster aspect and a directory-only filename report domain errors");
    }

    {
        kernel::KernelSession listPlotSession;
        const std::filesystem::path joinedPath{"mmcal_listplot_joined.svg"};

        const std::string held = evaluateAndFormat(
            listPlotSession, "ListPlot[{1,2,3,4}]");
        const std::string normal1D = evaluateAndFormat(
            listPlotSession, "toNormal[ListPlot[{1,2,3}]]");
        const std::string normal2D = evaluateAndFormat(
            listPlotSession, "toNormal[ListPlot[{{1,2},{3,4}}]]");
        static_cast<void>(evaluateAndFormat(
            listPlotSession,
            "Export[ListPlot[{{1,2},{3,4},{5,1}},Joined->True],\"mmcal_listplot_joined.svg\"]"));

        const std::string svg = readFile(joinedPath);
        const auto countText = [](const std::string& text, std::string_view needle) {
            std::size_t count = 0;
            std::size_t position = 0;
            while ((position = text.find(needle, position)) != std::string::npos) {
                ++count;
                position += needle.size();
            }
            return count;
        };

        tests.expect(
            held == "ListPlot[{1, 2, 3, 4}]"
                && normal1D == "{{1, 0}, {2, 0}, {3, 0}}"
                && normal2D == "{{1, 2}, {3, 4}}",
            "ListPlot: one-dimensional data normalizes onto the number line and Nx2 data preserves explicit coordinates");
        tests.expect(
            svg.find("data-mmcal-kind=\"curve\"") != std::string::npos
                && countText(svg, "data-mmcal-kind=\"point\"") == 3,
            "ListPlot: Joined->True preserves point markers and adds one input-order polyline");
        tests.expect(
            evaluateError(listPlotSession,
                "ListPlot[{{1,2,3},{4,5,6}}]").type() == error::CalcErrorType::Type
                && evaluateError(listPlotSession,
                    "ListPlot[{{1},{2,3}}]").type() == error::CalcErrorType::Type
                && evaluateError(listPlotSession,
                    "ListPlot[{1,2,3},PlotPoints->200]").type() == error::CalcErrorType::Domain,
            "ListPlot: three-column, ragged, and PlotPoints inputs are rejected rather than guessed");

    }

    {
        kernel::KernelSession plotSession;
        const std::filesystem::path path{"mmcal_plot_export_test.eps"};
        const std::string exported = evaluateAndFormat(
            plotSession,
            "Export[plot[x^3-x,{x,-2,2}],\"mmcal_plot_export_test.eps\"]");
        const std::string eps = readFile(path);
        tests.expect(
            exported == "\"mmcal_plot_export_test.eps\""
                && eps.find("%!PS-Adobe-3.0 EPSF-3.0") == 0
                && eps.find("%%BoundingBox: 0 0 426 284") != std::string::npos
                && eps.find("curveto") != std::string::npos
                && eps.find("clip\n") != std::string::npos
                && eps.find("% mmCal-semantic: curve 1") != std::string::npos,
            "Plot/Export: .eps extension selects the EPS vector backend with physical canvas clipping");
    }

    {
        kernel::KernelSession plotSession;
        const std::filesystem::path requestedPath{"mmcal_plot_explicit_eps_test.dat"};
        const std::filesystem::path path{"mmcal_plot_explicit_eps_test.dat.eps"};
        const std::string exported = evaluateAndFormat(
            plotSession,
            "Export[plot[x^2,{x,-2,2}],\"mmcal_plot_explicit_eps_test.dat\",\"EPS\"]");
        const std::string eps = readFile(path);
        tests.expect(
            exported == "\"mmcal_plot_explicit_eps_test.dat.eps\""
                && !std::filesystem::exists(requestedPath)
                && eps.find("%!PS-Adobe-3.0 EPSF-3.0") == 0
                && eps.find("curveto") != std::string::npos,
            "Plot/Export: explicit EPS format appends its canonical extension instead of replacing an unrelated suffix");
    }

    {
        kernel::KernelSession plotSession;
        const std::filesystem::path path{"mmcal_plot_export_test.pdf"};
        const std::string exported = evaluateAndFormat(
            plotSession,
            "Export[plot[x^3-x,{x,-2,2}],\"mmcal_plot_export_test.pdf\"]");
        const std::string pdf = readFile(path);
        tests.expect(
            exported == "\"mmcal_plot_export_test.pdf\""
                && pdf.find("%PDF-1.4") == 0
                && pdf.find("/Title (mmCal " MMCAL_VERSION_STRING " Plot)") != std::string::npos
                && pdf.find("/Lang (ja-JP)") != std::string::npos
                && pdf.find("xref\n0 ") != std::string::npos
                && pdf.find("/Filter") == std::string::npos
                && pdf.find("% mmCal-semantic: curve 1") != std::string::npos,
            "Plot/Export: .pdf extension selects the readable native PDF 1.4 vector backend");
    }

    {
        kernel::KernelSession plotSession;
        const std::filesystem::path requestedPath{"mmcal_plot_explicit_pdf_test.svg"};
        const std::filesystem::path path{"mmcal_plot_explicit_pdf_test.svg.pdf"};
        const std::string exported = evaluateAndFormat(
            plotSession,
            "Export[plot[sin[x],{x,-Pi,Pi}],\"mmcal_plot_explicit_pdf_test.svg\",\"PDF\"]");
        const std::string pdf = readFile(path);
        tests.expect(
            exported == "\"mmcal_plot_explicit_pdf_test.svg.pdf\""
                && !std::filesystem::exists(requestedPath)
                && pdf.find("%PDF-1.4") == 0,
            "Plot/Export: explicit PDF appends .pdf, so an input name ending in .svg becomes .svg.pdf");
    }

    {
        kernel::KernelSession polynomialStepPlotSession;
        const std::filesystem::path path{"mmcal_plot_floor_x2_export_test.svg"};
        const std::string exported = evaluateAndFormat(
            polynomialStepPlotSession,
            "Export[plot[floor[x^2],{x,-Pi,Pi}],\"mmcal_plot_floor_x2_export_test.svg\"]");
        const std::string svg = readFile(path);
        tests.expect(
            exported == "\"mmcal_plot_floor_x2_export_test.svg\""
                && svg.find("data-mmcal-kind=\"curve\"") != std::string::npos
                && svg.find("data-mmcal-kind=\"curve-endpoint\"") != std::string::npos,
            "Plot/Export: polynomial floor levels stay within the algebraic refinement budget");
    }

    {
        kernel::KernelSession session;
        static_cast<void>(session.evaluate("angleMode[Deg]"));
        static_cast<void>(session.evaluate("p:=Plot[sin[x]-sin[90],{x,0,90}]"));
        static_cast<void>(session.evaluate("q:=ParametricPlot[{t,asin[t]},{t,0,1}]"));
        const auto cartesian = session.evaluate("toNormal[p]");
        const auto parametric = session.evaluate("toNormal[q]");
        static_cast<void>(session.evaluate("angleMode[Rad]"));
        tests.expect(session.evaluate("toNormal[p]") == cartesian
                && session.evaluate("toNormal[q]") == parametric,
            "Stored Cartesian and parametric curves retain direct and inverse trigonometric units");

        static_cast<void>(session.evaluate("r:=Plot[cos[x],{x,0,90}]"));
        const auto together = session.evaluate("toNormal[Show[p,r,q]]");
        static_cast<void>(session.evaluate("angleMode[Grad]"));
        tests.expect(session.evaluate("toNormal[Show[p,r,q]]") == together
                && evaluateAndFormat(session, "angleMode[]") == "Grad",
            "Show samples each curve in its saved angle unit and preserves the active unit");

        static_cast<void>(session.evaluate("l:=ListPlot[{{1,sin[100]},{2,0}}]"));
        const auto savedPlot = evaluateAndFormat(session, "inputForm[p]");
        const auto savedParametric = evaluateAndFormat(session, "inputForm[q]");
        const auto savedComposite = evaluateAndFormat(session, "inputForm[Show[{p,r},q,l]]");
        const auto savedArray = evaluateAndFormat(session, "inputForm[{p,q}]");
        kernel::KernelSession fresh;
        tests.expect(fresh.evaluate("toNormal[" + savedPlot + "]") == cartesian
                && fresh.evaluate("toNormal[" + savedParametric + "]") == parametric
                && fresh.evaluate("toNormal[" + savedComposite + "]") == session.evaluate("toNormal[Show[p,r,q,l]]")
                && fresh.evaluate("toNormal[Show[" + savedArray + "]]") == session.evaluate("toNormal[Show[p,q]]")
                && evaluateAndFormat(fresh, "inputForm[" + savedPlot + "]") == savedPlot,
            "Pasting InputForm in a fresh session restores the original units for individual curves, arrays and mixed Show");
        tests.expect(fresh.evaluate("toNormal[Plot[sin[x]-sin[90],{x,0,90},AngleUnit->Deg]]") == cartesian
                && fresh.evaluate("toNormal[ListPlot[{{1,sin[100]},{2,0}},AngleUnit->Grad]]")
                    == session.evaluate("toNormal[l]")
                && evaluateAndFormat(fresh, "angleMode[]") == "Rad",
            "Explicit AngleUnit applies during materialization while preserving the session default");
        tests.expect(evaluateError(fresh, "Plot[x,{x,0,1},AngleUnit->Deg,AngleUnit->Rad]").type()
                    == error::CalcErrorType::Domain
                && evaluateError(fresh, "ListPlot[{1,2},AngleUnit->other]").type() == error::CalcErrorType::Type,
            "Duplicate and invalid angle options report errors before evaluating the drawing request");
    }

    {
        kernel::KernelSession degreePlotSession;
        const std::filesystem::path path{"mmcal_plot_degree_export_test.svg"};
        const std::string exported = evaluateAndFormat(
            degreePlotSession,
            "Export[Show[plot[sin[x],{x,-180Deg,180Deg}]],\"mmcal_plot_degree_export_test.svg\"]");
        const std::string svg = readFile(path);
        tests.expect(
            exported == "\"mmcal_plot_degree_export_test.svg\""
                && svg.find("data-mmcal-kind=\"curve\"") != std::string::npos,
            "Plot/Export: explicit degree endpoints render through Show without endpoint compile failure");
    }

    {
        kernel::KernelSession parameterPlotSession;
        static_cast<void>(parameterPlotSession.evaluate("a:=2"));
        static_cast<void>(parameterPlotSession.evaluate("x:=7"));
        static_cast<void>(parameterPlotSession.evaluate("f[t]:=t^2"));
        tests.expectEqual(
            evaluateAndFormat(parameterPlotSession, "plot[a*x,{x,-a,a}]"),
            std::string{"plot[2x, {x, -2, 2}]"},
            "Plot: binder variable remains symbolic while session parameters materialize");
        tests.expectEqual(
            evaluateAndFormat(parameterPlotSession, "plot[f[x]+a,{x,-a,a}]"),
            std::string{"plot[x^2+2, {x, -2, 2}]"},
            "Plot: user functions and parameterized endpoints materialize under the protected binder");
    }

    {
        kernel::KernelSession historyExportSession;
        const std::filesystem::path path{"mmcal_plot_history_export_test.svg"};
        static_cast<void>(historyExportSession.evaluate("plot[x^2,{x,-2,2}]"));
        const std::string exported = evaluateAndFormat(
            historyExportSession,
            "Export[%,\"mmcal_plot_history_export_test.svg\"]");
        const std::string svg = readFile(path);
        tests.expect(
            exported == "\"mmcal_plot_history_export_test.svg\""
                && svg.find("data-mmcal-kind=\"curve\"") != std::string::npos,
            "Plot/Export: held history reference is resolved before nested argument evaluation");
    }

    {
        kernel::KernelSession showSession;
        const std::filesystem::path path{"mmcal_plot_show_export_test.svg"};
        static_cast<void>(showSession.evaluate("plot[x^2,{x,-2,2}]"));
        static_cast<void>(showSession.evaluate("plot[tan[x],{x,-Pi,Pi}]"));
        const std::string shown = evaluateAndFormat(showSession, "Show[%%,%]");
        const std::string exported = evaluateAndFormat(
            showSession,
            "Export[%,\"mmcal_plot_show_export_test.svg\",\"SVG\"]");
        const std::string svg = readFile(path);
        const bool hasFirstCurve = svg.find(
            "data-mmcal-kind=\"curve\" data-mmcal-id=\"1\"") != std::string::npos;
        const bool hasSecondCurve = svg.find(
            "data-mmcal-kind=\"curve\" data-mmcal-id=\"2\"") != std::string::npos;
        tests.expect(
            shown.find("Show[") == 0
                && shown.find("plot[x^2, {x, -2, 2}]") != std::string::npos
                && shown.find("plot[tan[x], {x, -Pi, Pi}]") != std::string::npos
                && exported == "\"mmcal_plot_show_export_test.svg\""
                && hasFirstCurve && hasSecondCurve,
            "Show/Export: history plots combine into one exported shared view");
    }

    {
        kernel::KernelSession layoutSession;
        const expression::Expr matrix = layoutSession.evaluate("{{1,2},{3,4}}");
        tests.expectEqual(
            cli::formatReplExpression(matrix, cli::OutputLayout::Single, 100),
            "{{1, 2}, {3, 4}}",
            "CLI: single layout preserves canonical one-line formatting");
        tests.expectEqual(
            cli::formatReplExpression(matrix, cli::OutputLayout::Auto, 100),
            "{\n  {1, 2},\n  {3, 4}\n}",
            "CLI: auto layout expands matrices structurally");

        const expression::Expr logarithmicSeries = layoutSession.evaluate(
            "series[Ei[x],{x,0,3}]");
        tests.expectEqual(
            cli::formatReplExpression(
                logarithmicSeries, cli::OutputLayout::Auto, 100),
            "-digamma[1] + log[x] + x + 1/4*x^2 + 1/18*x^3 + O[x^4]",
            "CLI: logarithmic SeriesData renders its log layer in human-readable form");

        const expression::Expr puiseuxSeries = layoutSession.evaluate(
            "series[sqrt[x],{x,0,2}]");
        tests.expectEqual(
            cli::formatReplExpression(
                puiseuxSeries, cli::OutputLayout::Auto, 100),
            "x^(1/2) + O[x^(5/2)]",
            "CLI: SeriesData pretty rendering respects the Puiseux denominator");

        const expression::Expr cases = layoutSession.evaluate(
            "cases[x^2 if x>=0;-x if x<0;0]");
        tests.expectEqual(
            cli::formatReplExpression(cases, cli::OutputLayout::Auto, 100),
            "cases[\n  x^2 if x >= 0;\n  -x if x < 0;\n  0\n]",
            "CLI: auto layout expands cases by branch");


        const expression::Expr numericalSolutions = layoutSession.evaluate(
            "N[solve[x^3-1==0,x,Complex],10]");
        const std::string solutionText = cli::formatReplExpression(
            numericalSolutions, cli::OutputLayout::Multi, 100);
        tests.expect(
            solutionText.find("\n\n") == std::string::npos
                && solutionText.starts_with("{\n  x == ")
                && solutionText.ends_with("\n}"),
            "CLI: multiline SolutionSet rendering has no synthetic blank lines");
    }

    {
        kernel::KernelSession helpSession;
        const std::size_t historyBefore = helpSession.historySize();
        std::ostringstream output;
        tests.expect(
            cli::handleReplHelpCommand(":help sin", helpSession.builtinRegistry(), output)
                && output.str().find("Usage:\n  sin[x]") != std::string::npos
                && output.str().find("Inputs:\n  x: A real or complex angle.")
                    != std::string::npos
                && output.str().find("Examples:\n  sin[Pi/6]  ->  1/2")
                    != std::string::npos,
            "CLI: :help sin provides description, input rules, and examples");
        tests.expectEqual(helpSession.historySize(), historyBefore,
            "CLI: :help does not consume an input-history slot");

        std::ostringstream aliasOutput;
        tests.expect(
            cli::handleReplHelpCommand(":help ln", helpSession.builtinRegistry(), aliasOutput)
                && aliasOutput.str().find("log (alias: ln)") != std::string::npos,
            "CLI: :help resolves source aliases to their canonical builtin");

        bool everyFunctionHasDetailedHelp = true;
        for (const std::string& name : helpSession.builtinRegistry().sourceFunctionNames()) {
            std::ostringstream functionOutput;
            everyFunctionHasDetailedHelp = everyFunctionHasDetailedHelp
                && cli::handleReplHelpCommand(
                    std::string{":help "} + name,
                    helpSession.builtinRegistry(),
                    functionOutput)
                && functionOutput.str().find("Usage:\n  ") != std::string::npos
                && functionOutput.str().find("Inputs:\n  ") != std::string::npos
                && functionOutput.str().find("Examples:\n  ") != std::string::npos
                && functionOutput.str().find("Detailed help is not yet available")
                    == std::string::npos;
        }
        tests.expect(everyFunctionHasDetailedHelp,
            "CLI: every source-callable builtin has curated detailed help");

        const auto helpContains = [&](std::string_view name, std::string_view expected) {
            std::ostringstream details;
            return cli::handleReplHelpCommand(
                std::string{":help "} + std::string{name},
                helpSession.builtinRegistry(), details)
                && details.str().find(expected) != std::string::npos;
        };
        tests.expect(
            helpContains("solve", "Square symbolic-coefficient linear systems")
                && helpContains("lambertw", "any integer branch")
                && helpContains("zeta", "critical strip and left half-plane")
                && helpContains("ellipticF", "no fixed |m|<1 restriction")
                && helpContains("Plot", "from 50 through 1024"),
            "CLI: help reflects current symbolic, complex, and Plot capabilities");

        std::ostringstream constantOutput;
        tests.expect(
            cli::handleReplHelpCommand(
                ":help Pi", helpSession.builtinRegistry(), constantOutput)
                && constantOutput.str().find("The exact circle constant") != std::string::npos
                && constantOutput.str().find("N[Pi, 20]") != std::string::npos,
            "CLI: :help covers predefined constants such as Pi");

        std::ostringstream indeterminateOutput;
        tests.expect(
            cli::handleReplHelpCommand(
                ":help Indeterminate", helpSession.builtinRegistry(), indeterminateOutput)
                && indeterminateOutput.str().find("not unambiguously defined")
                    != std::string::npos
                && indeterminateOutput.str().find("0/0  ->  Indeterminate")
                    != std::string::npos,
            "CLI: :help explains exceptional predefined values with examples");

        std::ostringstream typoOutput;
        tests.expect(
            cli::handleReplHelpCommand(
                ":help sdv", helpSession.builtinRegistry(), typoOutput)
                && typoOutput.str().find("Did you mean 'svd'?") != std::string::npos,
            "CLI: :help suggests a transposed function-name typo");
        std::ostringstream shorthandOutput;
        tests.expect(
            cli::handleReplHelpCommand(
                ":help qr", helpSession.builtinRegistry(), shorthandOutput)
                && shorthandOutput.str().find("Did you mean 'qrDecomposition'?")
                    != std::string::npos,
            "CLI: :help suggests a canonical decomposition name");
        tests.expectEqual(helpSession.historySize(), historyBefore,
            "CLI: constant and unknown help lookups do not consume history");
        std::ostringstream layoutHelp;
        tests.expect(
            cli::handleReplHelpCommand(
                ":help layout", helpSession.builtinRegistry(), layoutHelp)
                && layoutHelp.str().find("auto|single|multi") != std::string::npos,
            "CLI: :help documents interactive layout control");

        std::ostringstream exitHelp;
        tests.expect(
            cli::handleReplHelpCommand(
                ":help quit", helpSession.builtinRegistry(), exitHelp)
                && exitHelp.str().find("Usage: :quit") != std::string::npos
                && exitHelp.str().find("Alias: :exit") != std::string::npos,
            "CLI: :help documents :quit and :exit compatibility commands");

        std::ostringstream notHelp;
        tests.expect(!cli::handleReplHelpCommand(
            ":helper", helpSession.builtinRegistry(), notHelp),
            "CLI: :help command matching requires a token boundary");
    }

    kernel::KernelSession session;

    tests.expectEqual(evaluateAndFormat(session, "1 + 2 * 3"), std::string{"7"},
        "KernelSession: evaluates a complete input");
    tests.expectEqual(session.historySize(), std::size_t{1},
        "KernelSession: stores successful result history");
    tests.expectEqual(session.inputCount(), std::size_t{1},
        "KernelSession: counts successful inputs");
    tests.expectEqual(session.nextInputNumber(), std::size_t{2},
        "KernelSession: exposes the next input number");

    tests.expectEqual(evaluateAndFormat(session, "0.1"), std::string{"1/10"},
        "KernelSession: decimal literals are exact rationals");
    tests.expectEqual(evaluateAndFormat(session, "0.1 + 0.2 == 0.3"), std::string{"True"},
        "KernelSession: decimal arithmetic remains exact");

    tests.expectEqual(evaluateAndFormat(session, "Pi"), std::string{"Pi"},
        "KernelSession: preserves Pi as an exact symbolic constant");
    tests.expectEqual(evaluateAndFormat(session, "E"), std::string{"E"},
        "KernelSession: preserves E as an exact symbolic constant");
    tests.expectEqual(evaluateAndFormat(session, "I ^ 2"), std::string{"-1"},
        "KernelSession: lowers I to the exact imaginary-unit value");

    kernel::KernelSession angleSession;
    tests.expectEqual(evaluateAndFormat(angleSession, "angleMode[]"), std::string{"Rad"},
        "KernelSession: angleMode reports the default Radian session mode");
    tests.expectEqual(evaluateAndFormat(angleSession, "angleMode[Deg]"), std::string{"Deg"},
        "KernelSession: angleMode switches the session to Degree");
    tests.expectEqual(evaluateAndFormat(angleSession, "sin[30]"), std::string{"1/2"},
        "KernelSession: angleMode changes implicit trigonometric angle semantics");
    tests.expectEqual(evaluateAndFormat(angleSession, "angleMode[Grad]"), std::string{"Grad"},
        "KernelSession: angleMode accepts Gradian");
    tests.expectEqual(evaluateAndFormat(angleSession, "sin[100]"), std::string{"1"},
        "KernelSession: Gradian mode is used by implicit trigonometric arguments");
    tests.expect(evaluateError(angleSession, "angleMode[Pi]").type() == error::CalcErrorType::Domain,
        "KernelSession: angleMode rejects non-angle-mode symbols");
    tests.expect(evaluateError(angleSession, "Rad:=2").type() == error::CalcErrorType::Syntax,
        "KernelSession: angle-mode enumeration symbols are protected");

    tests.expectEqual(evaluateAndFormat(session, "Tau"), std::string{"Tau"},
        "KernelSession: removed Tau is no longer predefined and currently passes as a free symbol");
    tests.expectEqual(evaluateAndFormat(session, "NA"), std::string{"NA"},
        "KernelSession: removed NA is no longer predefined and currently passes as a free symbol");
    tests.expectEqual(evaluateAndFormat(session, "ESP"), std::string{"ESP"},
        "KernelSession: removed ESP is no longer predefined and currently passes as a free symbol");
    tests.expectEqual(evaluateAndFormat(session, "x + 1"), std::string{"x+1"},
        "KernelSession: an unbound symbol is temporarily preserved for symbolic work");
    tests.expectEqual(evaluateAndFormat(session, "simplify[sin[1]^2 + cos[1]^2]"), std::string{"1"},
        "KernelSession: Simplify knows the Pythagorean trigonometric identity");
    tests.expectEqual(evaluateAndFormat(session, "simplify[sin[x]^2 + cos[x]^2]"), std::string{"1"},
        "KernelSession: Pythagorean identity works for a free symbolic angle");
    kernel::KernelSession nestedPowerSession;
    tests.expectEqual(evaluateAndFormat(
        nestedPowerSession, "simplify[(((((x+5))^3)^4)^3)^4]"),
        std::string{"(x+5)^144"},
        "KernelSession: simplify flattens nested positive exact integer powers");
    tests.expectEqual(evaluateAndFormat(
        nestedPowerSession,
        "expand[(((((x+5))^3)^4)^3)^4]==expand[(x+5)^144]"),
        std::string{"True"},
        "KernelSession: expand sees the canonical flattened nested Power");

    tests.expectEqual(evaluateAndFormat(
        nestedPowerSession,
        "simplify[((((7*((5)^3-2))+(2+-2))*((((1-x))^4)^4)^4))^3]"),
        std::string{"638277381(1-x)^192"},
        "KernelSession: positive integer Power extracts and evaluates an exact product coefficient");
    tests.expectEqual(evaluateAndFormat(
        nestedPowerSession,
        "simplify[(2*x)^3]"),
        std::string{"8x^3"},
        "KernelSession: exact numeric product coefficient is powered without branch assumptions");
    tests.expectEqual(evaluateAndFormat(
        nestedPowerSession,
        "simplify[((x+1)/(x-1))^65]"),
        std::string{"(x+1)^65/(x-1)^65"},
        "KernelSession: positive integer quotient powers are not cut off at the former exponent-64 boundary");


    kernel::KernelSession elementarySession;
    tests.expectEqual(evaluateAndFormat(elementarySession, "abs[-3]"), std::string{"3"},
        "KernelSession: abs evaluates an exact negative real");
    tests.expectEqual(evaluateAndFormat(elementarySession, "abs[3 + 4I]"), std::string{"5"},
        "KernelSession: abs computes exact complex magnitude");
    tests.expectEqual(evaluateAndFormat(elementarySession, "abs[1 + I]"), std::string{"sqrt[2]"},
        "KernelSession: abs preserves an irrational exact magnitude");
    tests.expectEqual(evaluateAndFormat(elementarySession, "sign[0]"), std::string{"0"},
        "KernelSession: sign of zero is exact zero");
    tests.expectEqual(evaluateAndFormat(elementarySession, "sign[3 + 4I]"),
        std::string{"3/5+4I/5"},
        "KernelSession: complex sign is z divided by its magnitude");
    tests.expectEqual(evaluateAndFormat(elementarySession, "re[3 + 4I]"), std::string{"3"},
        "KernelSession: re extracts exact real part");
    tests.expectEqual(evaluateAndFormat(elementarySession, "im[3 + 4I]"), std::string{"4"},
        "KernelSession: im extracts exact imaginary part");
    tests.expectEqual(evaluateAndFormat(elementarySession, "conj[3 + 4I]"), std::string{"3-4I"},
        "KernelSession: conj evaluates exact complex conjugation");
    tests.expectEqual(evaluateAndFormat(elementarySession, "abs[x]"), std::string{"abs[x]"},
        "KernelSession: abs of an unconstrained symbol remains symbolic");
    tests.expectEqual(evaluateAndFormat(elementarySession, "simplify[sqrt[x^2]]"),
        std::string{"sqrt[x^2]"},
        "KernelSession: principal sqrt does not invent a PlusMinus result for unknown x");
    tests.expectEqual(evaluateAndFormat(elementarySession,
        "simplify[sqrt[x^2], element[x, Real]]"), std::string{"abs[x]"},
        "KernelSession: real assumption gives sqrt[x^2] = abs[x]");
    tests.expectEqual(evaluateAndFormat(elementarySession,
        "simplify[sqrt[x^2], x >= 0]"), std::string{"x"},
        "KernelSession: nonnegative assumption removes abs from principal sqrt");
    tests.expectEqual(evaluateAndFormat(elementarySession,
        "simplify[sqrt[x^2], x <= 0]"), std::string{"-x"},
        "KernelSession: nonpositive assumption chooses the nonnegative principal root");
    tests.expectEqual(evaluateAndFormat(elementarySession,
        "simplify[abs[x], x >= 0]"), std::string{"x"},
        "KernelSession: abs uses positive sign assumptions");
    tests.expectEqual(evaluateAndFormat(elementarySession,
        "simplify[abs[x], {element[x, Real], x >= 0}]"), std::string{"x"},
        "KernelSession: simplify accepts an assumption array");
    tests.expectEqual(evaluateAndFormat(elementarySession,
        "simplify[conj[x], element[x, Real]]"), std::string{"x"},
        "KernelSession: conjugation uses real-domain assumptions");
    tests.expectEqual(evaluateAndFormat(elementarySession, "element[Pi, Real]"), std::string{"True"},
        "KernelSession: element proves a permanent real-domain fact");
    tests.expectEqual(evaluateAndFormat(elementarySession, "element[I, Real]"), std::string{"False"},
        "KernelSession: element rejects a provably non-real value");
    tests.expectEqual(evaluateAndFormat(elementarySession, "element[x, Real]"),
        std::string{"element[x, Real]"},
        "KernelSession: unresolved element predicate remains symbolic");
    tests.expectEqual(evaluateAndFormat(elementarySession, "N[abs[Pi + I], 20]"),
        std::string{"3.2969083094756151588"},
        "KernelSession: abs uses certified complex magnitude evaluation");
    tests.expectEqual(evaluateAndFormat(elementarySession, "N[sign[Pi + I], 20]"),
        std::string{"0.95289051398868735278+0.30331447105335286402I"},
        "KernelSession: sign uses certified complex normalization");
    const error::CalcError contradictoryAssumptions = evaluateError(
        elementarySession, "simplify[abs[x], {x < 0, x > 0}]");
    tests.expect(contradictoryAssumptions.type() == error::CalcErrorType::Domain,
        "KernelSession: contradictory sign assumptions are rejected");
    for (const auto* premises : {"x<1,0<x-1", "2x>4,3x<4", "3x<4,2x>4",
             "x>=1/2,x<=1/2,x!=1/2", "x<=1/2,x!=1/2,x>=1/2",
             "x==I,x>2", "x>2,x==I", "2x<3,x==I", "x==I,2x<3",
             "x<y,x==I", "x==I,x<y", "x<=x,x==I", "x==I,x<=x",
             "x in Integer,-2<x,x<-1", "-2<x,x<-1,x in Integer",
             "x in Integer,x==Pi", "x==Pi,x in Integer",
             "x in Rational,x==sqrt[2]", "x==sqrt[2],x in Rational",
             "x>=-1,x<=1,x!=0,x!=1,x!=-1,x in Integer"}) {
        const auto source = std::string{"simplify[1,{"} + premises + "}]";
        tests.expect(evaluateError(elementarySession, source).type() == error::CalcErrorType::Domain,
            "KernelSession: contradictory exact premises " + source);
    }
    for (const auto* premises : {"x<1,0>x-1", "0>x-1,x<1", "x>=1/2,x<=1/2",
             "x in Integer,-2<x,x<=-1", "x>=-1,x<=1,x!=0,x!=1,x in Integer",
             "x in Complex,x!=1,x==I", "x==I,1!=x,x in Complex", "x<y,y==1"}) {
        const auto source = std::string{"simplify[1,{"} + premises + "}]";
        tests.expectEqual(evaluateAndFormat(elementarySession, source), std::string{"1"},
            "KernelSession: feasible exact premises " + source);
    }
    {
        const std::string expanded = evaluateAndFormat(
            session, "expand[(8x-9)^3+(8x-3)^2+1/9]");
        tests.expectEqual(
            evaluateAndFormat(session, expanded), expanded,
            "KernelSession: evaluated polynomial formatter output is a parse/evaluate/format fixed point");
        tests.expectEqual(
            evaluateAndFormat(session, "1-x"), std::string{"1-x"},
            "KernelSession: polynomial display fixed-point handling preserves simple subtraction order");
    }

    tests.expectEqual(evaluateAndFormat(session, "expand[(x + 1)^3]"), std::string{"x^3+3x^2+3x+1"},
        "KernelSession: Expand distributes a polynomial expression");
    tests.expectEqual(evaluateAndFormat(session, "expand[x^0]"), std::string{"x^0"},
        "KernelSession: Expand preserves the undefined base-zero point of a symbolic zero power");
    tests.expectEqual(evaluateAndFormat(session, "expand[(x-1)^0]"), std::string{"(x-1)^0"},
        "KernelSession: Expand does not turn a composite symbolic zero power into an everywhere-defined one");
    tests.expectEqual(evaluateAndFormat(session, "collect[x^0,x]"), std::string{"x^0"},
        "KernelSession: Collect preserves zero-power definedness through polynomial conversion");
    tests.expectEqual(evaluateAndFormat(session, "factor[x^0*(x+1)]"), std::string{"(x+1)x^0"},
        "KernelSession: Factor preserves a symbolic zero-power factor");
    tests.expectEqual(evaluateAndFormat(session, "fullSimplify[x^0*(x+1)]"),
        std::string{"(x+1)x^0"},
        "KernelSession: FullSimplify rejects algebra candidates that erase a zero-power domain hole");
    tests.expectEqual(evaluateAndFormat(session, "factor[x^2 - 1]"), std::string{"(x-1)(x+1)"},
        "KernelSession: Factor handles a univariate rational quadratic");
    tests.expectEqual(evaluateAndFormat(session, "factor[x^4 - 5*x^2 + 6]"),
        std::string{"(x^2-2)(x^2-3)"},
        "KernelSession: Factor handles a quadratic polynomial in x^m");
    tests.expectEqual(evaluateAndFormat(session, "factor[x^4-5*x^2+4]"),
        std::string{"(x-1)(x+1)(x-2)(x+2)"},
        "KernelSession: Factor does not retain a redundant numeric times-one monomial");
    tests.expectEqual(evaluateAndFormat(session, "factor[x^8+4*x^4+4]"),
        std::string{"(x^4+2)^2"},
        "KernelSession: perfect-power factor reconstruction emits canonical numeric constants");
    tests.expectEqual(evaluateAndFormat(session, "collect[(x + 1)^3, x]"), std::string{"x^3+3x^2+3x+1"},
        "KernelSession: Collect uses the shared polynomial representation");
    tests.expectEqual(evaluateAndFormat(session, "solve[x^2 == 1, x]"), std::string{"{x == 1, x == -1}"},
        "KernelSession: Solve returns an internal SolutionSet for a quadratic");
    tests.expectEqual(evaluateAndFormat(session, "solve[x^3 == -8, x]"),
        std::string{"{x == -2, x == 1-I sqrt[3], x == 1+I sqrt[3]}"},
        "KernelSession: Solve distinguishes all cube roots from principal Power");

    tests.expectEqual(evaluateAndFormat(session, "sqrt[8]"), std::string{"2sqrt[2]"},
        "KernelSession: radical normalization extracts square factors");
    tests.expectEqual(evaluateAndFormat(session, "sqrt[32]"), std::string{"4sqrt[2]"},
        "KernelSession: radical normalization avoids opaque sqrt[32] output");
    tests.expectEqual(evaluateAndFormat(session, "sqrt[2/3]"), std::string{"sqrt[6]/3"},
        "KernelSession: rational radical normalization rationalizes the denominator exactly");
    tests.expectEqual(evaluateAndFormat(session, "sqrt[-8]"), std::string{"2I sqrt[2]"},
        "KernelSession: negative rational radicals normalize on the principal complex branch");
    tests.expectEqual(evaluateAndFormat(session, "solve[x^2 - 8 == 0, x]"),
        std::string{"{x == 2sqrt[2], x == -2sqrt[2]}"},
        "KernelSession: solver roots pass through radical normalization");
    tests.expectEqual(evaluateAndFormat(session, "solve[x^2 - 32 == 0, x]"),
        std::string{"{x == 4sqrt[2], x == -4sqrt[2]}"},
        "KernelSession: solver never leaves a reducible sqrt[32] root opaque");

    tests.expectEqual(evaluateAndFormat(session, "solve[x^2 < 4, x]"),
        std::string{"{x in Real if x > -2 && x < 2}"},
        "KernelSession: strict quadratic inequality returns an exact real interval branch");
    tests.expectEqual(evaluateAndFormat(session, "solve[x^2 <= 4, x]"),
        std::string{"{x in Real if x >= -2 && x <= 2}"},
        "KernelSession: non-strict quadratic inequality includes exact endpoints");
    tests.expectEqual(evaluateAndFormat(session, "solve[x^2 > 4, x]"),
        std::string{"{x in Real if x < -2, x in Real if x > 2}"},
        "KernelSession: quadratic inequality can return a union of real branches");
    tests.expectEqual(evaluateAndFormat(session, "solve[x^2 - 8 < 0, x]"),
        std::string{"{x in Real if x > -2sqrt[2] && x < 2sqrt[2]}"},
        "KernelSession: inequality endpoints use canonical exact radicals");
    tests.expectEqual(evaluateAndFormat(session, "solve[x^3 - x > 0, x]"),
        std::string{"{x in Real if x > -1 && x < 0, x in Real if x > 1}"},
        "KernelSession: higher-degree fully split polynomials use an exact sign chart");
    tests.expectEqual(evaluateAndFormat(session, "solve[(x^2-1)*(x^2-4) >= 0, x]"),
        std::string{"{x in Real if x <= -2, x in Real if x >= -1 && x <= 1, x in Real if x >= 2}"},
        "KernelSession: high-degree non-strict sign charts merge roots into adjacent intervals");
    tests.expectEqual(evaluateAndFormat(session, "solve[x^2 < 4, x, Integer]"),
        std::string{"{x in Integer if x > -2 && x < 2}"},
        "KernelSession: inequality solution regions can be restricted to an ordered subdomain");
    const error::CalcError complexInequality = evaluateError(session, "solve[x^2 < 4, x, Complex]");
    tests.expect(complexInequality.type() == error::CalcErrorType::Domain,
        "KernelSession: ordered inequalities reject an explicit Complex search domain");

    tests.expectEqual(evaluateAndFormat(session, "solve[x^2 != 1, x]"),
        std::string{"{x in Complex if x != 1 && x != -1}"},
        "KernelSession: not-equal polynomial relations return an exact complement branch");
    tests.expectEqual(evaluateAndFormat(session, "solve[x^2 + 1 != 0, x, Real]"),
        std::string{"All"},
        "KernelSession: Real-domain knowledge removes exclusions that are provably non-real");
    tests.expectEqual(evaluateAndFormat(session, "solve[{x > 0, x < 2}, x]"),
        std::string{"{x in Real if x > 0 && x < 2}"},
        "KernelSession: one-variable relation arrays are treated as conjunctions");
    tests.expectEqual(evaluateAndFormat(session, "solve[{x^2 == 1, x > 0}, x]"),
        std::string{"{x == 1}"},
        "KernelSession: equation candidates are filtered by inequality constraints exactly");
    tests.expectEqual(evaluateAndFormat(session, "solve[(x-1)*(x^2-2) > 0, x]"),
        std::string{"{x in Real if x > -sqrt[2] && x < 1, x in Real if x > sqrt[2]}"},
        "KernelSession: higher-degree sign charts retain an irrational quadratic residual");
    tests.expectEqual(evaluateAndFormat(session, "solve[(x-1)/(x+1) > 0, x]"),
        std::string{"{x in Real if x < -1, x in Real if x > 1}"},
        "KernelSession: rational-function inequalities preserve poles in the sign chart");
    tests.expectEqual(evaluateAndFormat(session, "solve[(x-1)/(x+1) >= 0, x]"),
        std::string{"{x in Real if x < -1, x in Real if x >= 1}"},
        "KernelSession: rational-function zeros may be closed while poles remain excluded");
    tests.expectEqual(evaluateAndFormat(session, "solve[1/(x+1) < 2, x]"),
        std::string{"{x in Real if x < -1, x in Real if x > -1/2}"},
        "KernelSession: rational-function conversion combines a nonzero right-hand side safely");
    tests.expectEqual(evaluateAndFormat(session, "solve[(x-1)/(x+1) == 0, x]"),
        std::string{"{x == 1}"},
        "KernelSession: rational equations solve the numerator while preserving denominator definedness");
    tests.expectEqual(evaluateAndFormat(session, "solve[(x-1)/(x-1) == 0, x]"),
        std::string{"{}"},
        "KernelSession: rational equation cancellation does not resurrect an undefined root");

    tests.expectEqual(evaluateAndFormat(session, "expand[(x + y)^2]"),
        std::string{"x^2+2x y+y^2"},
        "KernelSession: polynomial output uses mathematical implicit multiplication");
    for (const auto input : {"x1*y", "x1*sin[x]", "x+(-3I)"}) {
        const auto value = session.evaluate(input);
        const auto text = formatting::formatExpr(value);
        tests.expect(text.find("+-") == std::string::npos
            && formatting::formatExpr(session.evaluate(text)) == text,
            "KernelSession: formatted products and imaginary terms can be reused");
    }
    tests.expectEqual(evaluateAndFormat(session, "D[" + evaluateAndFormat(session, "x1*y") + ",y]"),
        std::string{"x1"}, "KernelSession: a digit-suffixed factor stays a separate symbol");
    for (const auto coefficient : {"2Pi", "2x12"}) {
        const auto nested = expression::Expr::call(
            session.builtinRegistry().symbol(evaluation::BuiltinId::Multiply),
            {session.parseExpression(coefficient), session.parseExpression("sin[z]")});
        const auto text = formatting::formatExpr(nested);
        tests.expectEqual(text, std::string{coefficient} + " sin[z]",
            "KernelSession: substitution may leave a nested numeric-symbol product before a call");
        tests.expect(session.evaluate(text) == session.evaluate(std::string{coefficient} + "*sin[z]"),
            "KernelSession: a nested product followed by a function reparses with the same factors");
    }
    tests.expectEqual(evaluateAndFormat(session, "factor[x^2 - y^2]"),
        std::string{"(x-y)(x+y)"},
        "KernelSession: factor handles a multivariate difference of squares");
    tests.expectEqual(evaluateAndFormat(session, "factor[x^3 - y^3]"),
        std::string{"(x-y)(x^2+x y+y^2)"},
        "KernelSession: factor handles a multivariate difference of cubes");
    tests.expectEqual(evaluateAndFormat(session, "factor[x^6 - 1]"),
        std::string{"(x-1)(x+1)(x^2+x+1)(x^2-x+1)"},
        "KernelSession: factor recursively splits higher-degree univariate factors");
    tests.expectEqual(evaluateAndFormat(session, "factor[x^10+1]"),
        std::string{"(x^2+1)(x^8-x^6+x^4-x^2+1)"},
        "KernelSession: factor decomposes a positive binomial into exact cyclotomic factors");
    tests.expectEqual(evaluateAndFormat(session, "factor[x^20-1]"),
        std::string{"(x-1)(x+1)(x^2+1)(x^4+x^3+x^2+x+1)(x^4-x^3+x^2-x+1)(x^8-x^6+x^4-x^2+1)"},
        "KernelSession: factor does not leave a reducible x^10+1 residual");
    tests.expectEqual(evaluateAndFormat(session,
        "factor[(x^12+x+1)(x^12-x+1)]"),
        std::string{"(x^12-x+1)(x^12+x+1)"},
        "KernelSession: modular Q[x] factorization recovers high-degree nonlinear factors from an expanded product");
    tests.expectEqual(evaluateAndFormat(session,
        "factor[(x^68-5*x^2-x)*(8*x^33-2*x^8)]"),
        std::string{"2x^9(4x^25-1)(x^67-5x-1)"},
        "KernelSession: sparse preprocessing factors an expanded degree-101 product beyond the former degree gate");
    tests.expectEqual(evaluateAndFormat(session, "factor[x^4+4]"),
        std::string{"(x^2-2x+2)(x^2+2x+2)"},
        "KernelSession: rational binomial factoring applies the exceptional Capelli case");
    tests.expectEqual(evaluateAndFormat(session, "factor[x^9+3*x^6+3*x^3+2]"),
        std::string{"(x^3+2)(x^6+x^3+1)"},
        "KernelSession: deflation reinflates and recursively factors every exact child");
    tests.expectEqual(evaluateAndFormat(session, "factor[6*x^4+5*x^2+1]"),
        std::string{"(3x^2+1)(2x^2+1)"},
        "KernelSession: modular Q[x] factorization restores primitive integer factors and global content");
    tests.expectEqual(evaluateAndFormat(session, "factor[x^15-1]"),
        std::string{"(x-1)(x^2+x+1)(x^4+x^3+x^2+x+1)(x^8-x^7+x^5-x^4+x^3-x+1)"},
        "KernelSession: cyclotomic factoring takes priority before a partial difference-of-cubes split");
    tests.expectEqual(evaluateAndFormat(session, "factor[x^15+1]"),
        std::string{"(x+1)(x^2-x+1)(x^4-x^3+x^2-x+1)(x^8+x^7-x^5-x^4-x^3+x+1)"},
        "KernelSession: positive odd binomials retain every exact cyclotomic factor");
    tests.expectEqual(evaluateAndFormat(session, "factor[x^8+1]"),
        std::string{"x^8+1"},
        "KernelSession: an irreducible cyclotomic binomial remains unchanged");
    tests.expectEqual(evaluateAndFormat(session, "factor[2*x^3 - 3*x^2 - 8*x + 12]"),
        std::string{"(x-2)(x+2)(2x-3)"},
        "KernelSession: factor uses primitive rational-root linear factors without recursion cycles");
    tests.expectEqual(evaluateAndFormat(session,
        "factor[x^12+6x^11+87x^10+380*x^9+2895x^8+9366x^7+47881x^6+112392x^5+416880*x^4+656640*x^3+1804032x^2+1492992x+2985984]"),
        std::string{"(x^2+x+12)^6"},
        "KernelSession: factor reconstructs an exact univariate perfect polynomial power");
    tests.expectEqual(evaluateAndFormat(session,
        "factor[expand[(x^2+x+1)^65]]"),
        std::string{"(x^2+x+1)^65"},
        "KernelSession: factor perfect-power reconstruction is not cut off at exponent 64");
    {
        std::ostringstream expected;
        expected << "(x-1)(";
        for (int exponent = 256; exponent >= 0; --exponent) {
            if (exponent != 256)
                expected << '+';
            if (exponent == 0)
                expected << '1';
            else if (exponent == 1)
                expected << 'x';
            else
                expected << "x^" << exponent;
        }
        expected << ')';
        tests.expectEqual(evaluateAndFormat(session, "factor[x^257-1]"),
            expected.str(),
            "KernelSession: factor skips impossible perfect-power reconstruction for a square-free high-degree residual");
    }
    tests.expectEqual(evaluateAndFormat(session, "(12+x+x^2)^6"),
        std::string{"(x^2+x+12)^6"},
        "KernelSession: formatter displays univariate polynomial sums in descending degree order");
    tests.expectEqual(evaluateAndFormat(session, "simplify[expand[(12+x+x^2)^6]]"),
        std::string{"x^12+6x^11+87x^10+380x^9+2895x^8+9366x^7+47881x^6+112392x^5+416880x^4+656640x^3+1804032x^2+1492992x+2985984"},
        "KernelSession: polynomial formatting does not confuse coefficients ending in zero with radix prefixes");
    tests.expectEqual(evaluateAndFormat(session, "collect[x*y + x*z + y, x]"),
        std::string{"(y+z)x+y"},
        "KernelSession: collect permits polynomial coefficients containing other variables");
    tests.expectEqual(evaluateAndFormat(session, "solve[x^4 == 1, x]"),
        std::string{"{x == 1, x == -1, x == I, x == -I}"},
        "KernelSession: solve handles higher-degree binomials exactly");
    tests.expectEqual(evaluateAndFormat(session, "solve[x^5 - x == 0, x]"),
        std::string{"{x == 0, x == 1, x == -1, x == I, x == -I}"},
        "KernelSession: solve deflates exact rational roots before solving the residual factor");
    tests.expectEqual(evaluateAndFormat(session, "solve[{x + y == 3, x - y == 1}, {x, y}]"),
        std::string{"{{x == 2, y == 1}}"},
        "KernelSession: solve handles an exact multivariable linear system");

    tests.expectEqual(
        evaluateAndFormat(session, "collect[(sin[y]+1)*x^2 + (log[y]+E)*x + Phi, x]"),
        std::string{"(1+sin[y])x^2+(E+log[y])x+Phi"},
        "KernelSession: collect treats arbitrary x-free exact expressions as coefficients");
    tests.expectEqual(
        evaluateAndFormat(session, "collect[sin[z]*x*y + log[z]*x + E, {x,y}]"),
        std::string{"(sin[z]y+log[z])x+E"},
        "KernelSession: multivariable collect recursively preserves expression-valued coefficients");
    tests.expectEqual(
        evaluateAndFormat(session, "factor[sin[y]*x^2 + 2*sin[y]*x + sin[y]]"),
        std::string{"(x+1)^2sin[y]"},
        "KernelSession: factor extracts a structural function coefficient before polynomial factoring");
    tests.expectEqual(
        evaluateAndFormat(session, "factor[(a+b)*x^2 + 2*(a+b)*x + (a+b)]"),
        std::string{"(a+b)(x+1)^2"},
        "KernelSession: factor recovers an expression coefficient even after evaluation distributed it");
    kernel::KernelSession derivativeHistorySession;
    static_cast<void>(evaluateAndFormat(
        derivativeHistorySession, "integrate[x/(x^3-1),x]"));
    tests.expectEqual(evaluateAndFormat(derivativeHistorySession, "D[%,x]"),
        std::string{"x/(x^3-1)"},
        "KernelSession: held D resolves output-history snapshots before differentiation");

    tests.expectEqual(
        evaluateAndFormat(session, "solve[a*x + b == 0, x]"),
        std::string{"cases[{x == -b/a} if a != 0; All if a == 0 && b == 0; {} if a == 0 && b != 0]"},
        "KernelSession: symbolic linear solve preserves all degenerate coefficient cases");
    tests.expectEqual(
        evaluateAndFormat(session, "solve[x^2 + b*x + c == 0, x]"),
        std::string{"cases[{x == (-b+sqrt[b^2-4c])/2, x == (-b-sqrt[b^2-4c])/2} if b^2-4c != 0; {x == -b/2 (multiplicity 2)} if b^2-4c == 0]"},
        "KernelSession: symbolic quadratic solve distinguishes distinct and repeated roots exactly");
    tests.expectEqual(
        evaluateAndFormat(session, "solve[a*x^2 + b*x + c == 0, x]"),
        std::string{"cases[{x == (-b+sqrt[b^2-4a c])/(2a), x == (-b-sqrt[b^2-4a c])/(2a)} if a != 0 && b^2-4a c != 0; {x == -b/(2a) (multiplicity 2)} if a != 0 && b^2-4a c == 0; {x == -c/b} if a == 0 && b != 0; All if a == 0 && b == 0 && c == 0; {} if a == 0 && b == 0 && c != 0]"},
        "KernelSession: symbolic quadratic solve also preserves linear and constant degeneracies");

    tests.expectEqual(
        evaluateAndFormat(session, "solve[sin[y]*x + 1 == 0, x]"),
        std::string{"cases[{x == -1/sin[y]} if sin[y] != 0; {} if sin[y] == 0]"},
        "KernelSession: solver accepts parameter coefficients from entire functions and keeps zero cases");
    tests.expectEqual(
        evaluateAndFormat(session, "solve[tan[y]*x + 1 == 0, x]"),
        std::string{"cases[{x == -1/tan[y]} if tan[y] != 0; {} if tan[y] == 0] if cos[y] != 0"},
        "KernelSession: solver preserves tangent pole conditions for symbolic coefficients");
    tests.expectEqual(
        evaluateAndFormat(session, "solve[sec[y]*x + 1 == 0, x]"),
        std::string{"{x == -1/sec[y]} if cos[y] != 0"},
        "KernelSession: solver preserves secant pole conditions for symbolic coefficients");
    tests.expectEqual(
        evaluateAndFormat(session, "solve[coth[y]*x + 1 == 0, x]"),
        std::string{"cases[{x == -1/coth[y]} if coth[y] != 0; {} if coth[y] == 0] if sinh[y] != 0"},
        "KernelSession: solver preserves hyperbolic cotangent pole conditions");
    tests.expectEqual(
        evaluateAndFormat(session, "solve[atanh[y]*x + 1 == 0, x]"),
        std::string{"cases[{x == -1/atanh[y]} if atanh[y] != 0; {} if atanh[y] == 0] if 1-y^2 != 0"},
        "KernelSession: solver preserves inverse hyperbolic tangent singularities");
    tests.expectEqual(
        evaluateAndFormat(session, "solve[(a/b)*x + 1 == 0, x]"),
        std::string{"cases[{x == -1/(a/b)} if a/b != 0; {} if a/b == 0] if b != 0"},
        "KernelSession: solver carries a symbolic denominator domain condition into the solution set");

    tests.expectEqual(
        evaluateAndFormat(session, "solve[x^2 + 1 == 0, x, Real]"),
        std::string{"{}"},
        "KernelSession: solve can restrict the ambient solution domain to Real");
    tests.expectEqual(
        evaluateAndFormat(session, "solve[x^2 + 1 == 0, x, Complex]"),
        std::string{"{x == I, x == -I}"},
        "KernelSession: explicit Complex domain matches the default complex solve semantics");
    tests.expectEqual(
        evaluateAndFormat(session, "solve[x*(x-1) == 0, x, x != 0]"),
        std::string{"{x == 1}"},
        "KernelSession: solve filters exact roots using a nonzero constraint");
    tests.expectEqual(
        evaluateAndFormat(session, "solve[x^2 == 1, x, {Real, x > 0}]"),
        std::string{"{x == 1}"},
        "KernelSession: solve combines a domain and a relation constraint");
    tests.expectEqual(
        evaluateAndFormat(session, "solve[0 == 0, x, x != 0]"),
        std::string{"All if x != 0"},
        "KernelSession: universal solutions preserve a nonzero restriction");

    tests.expectEqual(
        evaluateAndFormat(session, "solve[{x + y == 3}, {x, y}]"),
        std::string{"{x == 3-y where y in Complex}"},
        "KernelSession: underdetermined rational linear systems return a parametric solution");
    tests.expectEqual(
        evaluateAndFormat(session, "solve[{x + y == 3}, {x, y}, Real]"),
        std::string{"{x == 3-y where y in Real}"},
        "KernelSession: parametric free variables inherit the requested Real domain");
    tests.expectEqual(
        evaluateAndFormat(session, "solve[{x + y == 3}, {x, y}, y != 0]"),
        std::string{"{x == 3-y where y in Complex if y != 0}"},
        "KernelSession: constraints on a free parameter remain attached to the parametric branch");

    tests.expectEqual(
        evaluateAndFormat(session, "solve[{a*x + y == 1, x + y == 2}, {x, y}]"),
        std::string{"cases[{{x == -1/(a-1), y == (2a-1)/(a-1)}} if a != 1; Unresolved if a == 1]"},
        "KernelSession: symbolic-coefficient square linear systems use an exact determinant condition");
    tests.expectEqual(
        evaluateAndFormat(session, "solve[{a*x + y == 1, x + y == 2}, {x, y}, a != 1]"),
        std::string{"{{x == -1/(a-1), y == (2a-1)/(a-1)} if a != 1}"},
        "KernelSession: a user constraint can select the nonsingular symbolic linear-system branch");
    tests.expectEqual(
        evaluateAndFormat(session,
            "solve[{a*x+y==1,x==2,z==3,w==4,v==5},{x,y,z,w,v}]"),
        std::string{"{{x == 2, y == -(2a-1), z == 3, w == 4, v == 5}}"},
        "KernelSession: five-variable system has a unique solution even when its first pivot vanishes");
    tests.expectEqual(
        evaluateAndFormat(session,
            "solve[{a*x+y==1,x+y==2,z==3,w==4,v==5},{x,y,z,w,v}]"),
        std::string{"cases[{{x == -1/(a-1), y == (2a-1)/(a-1), z == 3, w == 4, v == 5}} if a != 1; Unresolved if a == 1]"},
        "KernelSession: independent blocks retain compact exact values and one singular condition");
    tests.expectEqual(
        evaluateAndFormat(session,
            "solve[{a*x+y+v==2,x+y+z==3,y+z+w==4,z+w+v==5,x+w+v==6},{x,y,z,w,v}]"),
        std::string{"cases[{{x == -7/(a-4), y == -(-4a+2)/(a-4), z == -(a+3)/(a-4), w == -(11-a)/(a-4), v == -(-5a+6)/(a-4)}} if -(a-4) != 0; Unresolved if -(a-4) == 0]"},
        "KernelSession: dense symbolic five-variable recurrence keeps the determinant condition");
    {
        std::ostringstream source;
        source << "solve[{";
        for (int row = 0; row < 6; ++row) {
            if (row != 0)
                source << ',';
            for (int column = 0; column < 6; ++column) {
                if (column != 0)
                    source << '+';
                source << 'a' << row << column << "*x" << column;
            }
            source << "==" << row + 1;
        }
        source << "},{x0,x1,x2,x3,x4,x5}]";
        const std::string result = evaluateAndFormat(session, source.str());
        tests.expect(result.find("det[") != std::string::npos
                         && result.find("Unresolved if det[") != std::string::npos
                         && result.size() < 5000,
            "KernelSession: many independent coefficients retain exact compact determinants");
    }
    tests.expectEqual(
        evaluateAndFormat(session,
            "solve[{a*x==1,b*y==2,c*z==3,d*w==4,e*v==5},{x,y,z,w,v}]"),
        std::string{"cases[{{x == 1/a, y == 2/b, z == 3/c, w == 4/d, v == 5/e}} if a b c d e != 0; Unresolved if a b c d e == 0]"},
        "KernelSession: diagonal symbolic linear systems are not capped at four variables");
    tests.expectEqual(
        evaluateAndFormat(session,
            "solve[{a*x+y==1,b*y+z==2,c*z+w==3,d*w+v==4,e*v+u==5,f*u+t==6,g*t+s==7,h*s==8},{x,y,z,w,v,u,t,s}]"),
        std::string{"cases[{{x == (1-(2-(3-(4-(5-(6-(7-8/h)/g)/f)/e)/d)/c)/b)/a, y == (2-(3-(4-(5-(6-(7-8/h)/g)/f)/e)/d)/c)/b, z == (3-(4-(5-(6-(7-8/h)/g)/f)/e)/d)/c, w == (4-(5-(6-(7-8/h)/g)/f)/e)/d, v == (5-(6-(7-8/h)/g)/f)/e, u == (6-(7-8/h)/g)/f, t == (7-8/h)/g, s == 8/h}} if a b c d e f g h != 0; Unresolved if a b c d e f g h == 0]"},
        "KernelSession: upper-triangular symbolic linear systems scale by substitution rather than Cramer expansion");
    tests.expectEqual(
        evaluateAndFormat(session, "at[solve[x^257-1==0,x],0,x]"),
        std::string{"1"},
        "KernelSession: exact binomial solve is not capped at degree 256");
    tests.expectEqual(
        evaluateAndFormat(session, "integrate[x^1000*log[x],x]"),
        std::string{"x^1001log[x]/1001-x^1001/1002001"},
        "KernelSession: monomial-times-log integration has no artificial degree-256 cap");
    tests.expectEqual(
        evaluateAndFormat(session,
            "fullSimplify[D[integrate[tan[x]^257,x],x]-tan[x]^257,cos[x]!=0]"),
        std::string{"0"},
        "KernelSession: direct trigonometric power reduction uses the integration budget beyond order 256");
    tests.expectEqual(
        evaluateAndFormat(session,
            "fullSimplify[D[integrate[sin[x]^-257,x],x]-sin[x]^-257,sin[x]!=0]"),
        std::string{"0"},
        "KernelSession: reciprocal trigonometric power reduction uses the integration budget beyond order 256");
    for (const std::string_view function : std::array<std::string_view, 2>{"sin", "cos"}) {
        for (const int exponent : std::array<int, 4>{255, 256, 257, 258}) {
            const std::string source = "integrate[" + std::string{function}
                + "[x]^" + std::to_string(exponent) + ",x]";
            const std::string formatted = evaluateAndFormat(session, source);
            tests.expect(
                formatted.find("integrate[") == std::string::npos
                    && formatted.size() < 30'000
                    && maximumParenthesisDepth(formatted) <= 4,
                "KernelSession: sin/cos powers 255--258 materialize and format as a bounded-depth exact sum");
        }
    }
    tests.expectEqual(
        evaluateAndFormat(session, "D[x,{x,1000000}]"),
        std::string{"0"},
        "KernelSession: high-order D stops at exact zero instead of enforcing a fixed order-4096 cap");
    const std::string repeatedExp65 = evaluateAndFormat(session, "D[exp[x^2],{x,65}]");
    tests.expect(
        repeatedExp65.find("D[") == std::string::npos
            && repeatedExp65.find("exp[x^2]") != std::string::npos,
        "KernelSession: quadratic-exponential repeated D crosses the former order-64 boundary");
    const std::string repeatedLambert65 = evaluateAndFormat(session, "D[lambertw[x],{x,65}]");
    tests.expect(
        repeatedLambert65.find("D[") == std::string::npos
            && repeatedLambert65.find("lambertw[x]") != std::string::npos,
        "KernelSession: Lambert W repeated D crosses the former order-64 boundary");
    const std::string repeatedPolylog65 = evaluateAndFormat(session, "D[polylog[3,x],{x,65}]");
    tests.expect(
        repeatedPolylog65.find("D[") == std::string::npos
            && repeatedPolylog65.find("polylog[") != std::string::npos,
        "KernelSession: polylog repeated D crosses the former order-64 boundary");
    tests.expectEqual(
        evaluateAndFormat(session,
            "fullSimplify[D[integrate[sin[x]^257,x],x]-sin[x]^257]"),
        std::string{"0"},
        "KernelSession: positive sine powers above 256 use the budgeted reduction formula");
    tests.expectEqual(
        evaluateAndFormat(session,
            "fullSimplify[D[integrate[cos[x]^258,x],x]-cos[x]^258]"),
        std::string{"0"},
        "KernelSession: positive cosine powers above 256 use the budgeted reduction formula");
    tests.expectEqual(
        evaluateAndFormat(session, "solve[log[y]*x + 1 == 0, x]"),
        std::string{"cases[{x == -1/log[y]} if log[y] != 0; {} if log[y] == 0] if y != 0"},
        "KernelSession: coefficient domain conditions include the principal logarithm domain");
    tests.expectEqual(
        evaluateAndFormat(session, "solve[log[b,y]*x + 1 == 0, x]"),
        std::string{"cases[{x == -1/log[b, y]} if log[b, y] != 0; {} if log[b, y] == 0] if b != 0 && b != 1 && y != 0"},
        "KernelSession: arbitrary-base logarithm propagates base/value definedness into Solver");

    tests.expectEqual(evaluateAndFormat(session, "solve[x == 1, x]"),
        std::string{"{x == 1}"},
        "KernelSession: canonical solve uses the solver implementation");

    const error::CalcError protectedConstant = evaluateError(session, "Pi := 3");
    tests.expect(protectedConstant.type() == error::CalcErrorType::Syntax,
        "KernelSession: predefined symbolic constants are protected from assignment");
    const error::CalcError protectedBoolean = evaluateError(session, "True := 0");
    tests.expect(protectedBoolean.type() == error::CalcErrorType::Syntax,
        "KernelSession: predefined literal names are protected from assignment");
    const error::CalcError protectedIndeterminate = evaluateError(
        session, "Indeterminate := 0");
    tests.expect(protectedIndeterminate.type() == error::CalcErrorType::Syntax,
        "KernelSession: exceptional predefined values are protected from assignment");
    const error::CalcError protectedBuiltin = evaluateError(session, "sqrt := 3");
    tests.expect(protectedBuiltin.type() == error::CalcErrorType::Syntax,
        "KernelSession: source-callable builtin names are protected from assignment");
    const error::CalcError parenthesizedBuiltinCall = evaluateError(session, "sqrt(4)");
    tests.expect(parenthesizedBuiltinCall.type() == error::CalcErrorType::Syntax,
        "KernelSession: built-in function calls require square brackets");

    tests.expectEqual(evaluateAndFormat(session, "x := 3"), std::string{"3"},
        "KernelSession: evaluates assignment");
    tests.expectEqual(evaluateAndFormat(session, "x + 2"), std::string{"5"},
        "KernelSession: preserves definitions between inputs");
    tests.expectEqual(evaluateAndFormat(session, "x(4)"), std::string{"12"},
        "KernelSession: remembers variables for parenthesized multiplication");

    kernel::KernelSession historySession;
    static_cast<void>(historySession.evaluate("10"));
    static_cast<void>(historySession.evaluate("20"));
    tests.expectEqual(evaluateAndFormat(historySession, "%%"), std::string{"10"},
        "KernelSession: resolves multi-depth history");
    tests.expectEqual(evaluateAndFormat(historySession, "% + 5"), std::string{"15"},
        "KernelSession: uses history inside expressions");
    tests.expectEqual(evaluateAndFormat(historySession, "Out[-2]"), std::string{"10"},
        "KernelSession: resolves negative output history");

    kernel::KernelSession relativeInputSession;
    static_cast<void>(relativeInputSession.evaluate("7*8"));
    tests.expectEqual(evaluateAndFormat(relativeInputSession, "In[-1]"), std::string{"56"},
        "KernelSession: negative input history re-evaluates previous input");

    kernel::KernelSession atHistorySession;
    static_cast<void>(atHistorySession.evaluate("7*8"));
    static_cast<void>(atHistorySession.evaluate("3+4"));
    static_cast<void>(atHistorySession.evaluate("2^5"));
    tests.expectEqual(evaluateAndFormat(atHistorySession, "@"), std::string{"32"},
        "KernelSession: at shorthand resolves previous input");

    kernel::KernelSession repeatedAtHistorySession;
    static_cast<void>(repeatedAtHistorySession.evaluate("7*8"));
    static_cast<void>(repeatedAtHistorySession.evaluate("3+4"));
    static_cast<void>(repeatedAtHistorySession.evaluate("2^5"));
    tests.expectEqual(evaluateAndFormat(repeatedAtHistorySession, "@@"), std::string{"7"},
        "KernelSession: repeated at shorthand resolves older input");

    kernel::KernelSession deepAtHistorySession;
    static_cast<void>(deepAtHistorySession.evaluate("7*8"));
    static_cast<void>(deepAtHistorySession.evaluate("3+4"));
    static_cast<void>(deepAtHistorySession.evaluate("2^5"));
    tests.expectEqual(evaluateAndFormat(deepAtHistorySession, "@@@"), std::string{"56"},
        "KernelSession: repeated at shorthand depth matches In[-n]");

    kernel::KernelSession deepPercentHistorySession;
    static_cast<void>(deepPercentHistorySession.evaluate("7*8"));
    static_cast<void>(deepPercentHistorySession.evaluate("3+4"));
    static_cast<void>(deepPercentHistorySession.evaluate("2^5"));
    tests.expectEqual(evaluateAndFormat(deepPercentHistorySession, "%%%"), std::string{"56"},
        "KernelSession: repeated percent shorthand resolves older output");

    kernel::KernelSession emptyHistory;
    const error::CalcError historyError = evaluateError(emptyHistory, "%");
    tests.expect(historyError.type() == error::CalcErrorType::Evaluation,
        "KernelSession: missing history is an evaluation error");
    tests.expect(historyError.span().has_value(),
        "KernelSession: missing history keeps source position");
    tests.expectEqual(emptyHistory.historySize(), std::size_t{0},
        "KernelSession: failed input is not added to history");
    tests.expectEqual(emptyHistory.inputCount(), std::size_t{1},
        "KernelSession: counts failed inputs");


    kernel::KernelSession numericalSession;
    tests.expectEqual(evaluateAndFormat(numericalSession, "N[1/2]"),
        std::string{"0.50"},
        "KernelSession: N marks terminating decimals as approximate values");
    tests.expectEqual(evaluateAndFormat(numericalSession, "N[0,5]"),
        std::string{"0"},
        "KernelSession: exact-source integer zero uses exact-looking top-level display");
    tests.expectEqual(evaluateAndFormat(numericalSession, "N[2,20]"),
        std::string{"2"},
        "KernelSession: exact-source integer point uses exact-looking top-level display");
    tests.expectEqual(evaluateAndFormat(numericalSession, "N[617/500,20]"),
        std::string{"1.2340"},
        "KernelSession: terminating approximate decimals retain one provenance zero");
    tests.expectEqual(evaluateAndFormat(numericalSession, "N[I,20]"),
        std::string{"I"},
        "KernelSession: exact-source imaginary integer coefficient uses exact-looking top-level display");
    tests.expectEqual(evaluateAndFormat(numericalSession, "N[N[1/2,5],20]"),
        std::string{"0.50"},
        "KernelSession: outer N never turns a terminating approximation back into exact-looking text");
    tests.expectEqual(evaluateAndFormat(numericalSession, "N[1/3]"),
        std::string{"0.3333333333333333"},
        "KernelSession: N defaults to sixteen significant digits");
    tests.expectEqual(evaluateAndFormat(numericalSession, "N[1/3, 20]"),
        std::string{"0.33333333333333333333"},
        "KernelSession: N accepts explicit significant digits");
    tests.expectEqual(evaluateAndFormat(numericalSession, "N[Pi]"),
        std::string{"3.141592653589793"},
        "KernelSession: N invokes the certified Pi provider");
    tests.expectEqual(evaluateAndFormat(numericalSession, "N[Pi, 100]"),
        std::string{"3.141592653589793238462643383279502884197169399375105820974944592307816406286208998628034825342117068"},
        "KernelSession: Pi precision is arbitrary and certified");
    tests.expectEqual(evaluateAndFormat(numericalSession, "N[E, 30]"),
        std::string{"2.71828182845904523536028747135"},
        "KernelSession: E is certified from Exp[1], not stored machine precision");
    tests.expectEqual(evaluateAndFormat(numericalSession, "N[exp[1/3], 30]"),
        std::string{"1.39561242508608952862812531960"},
        "KernelSession: real Exp uses arbitrary-precision certified evaluation");
    tests.expectEqual(evaluateAndFormat(numericalSession, "N[log[2], 30]"),
        std::string{"0.693147180559945309417232121458"},
        "KernelSession: positive real Log uses certified arbitrary precision");
    tests.expectEqual(evaluateAndFormat(numericalSession, "N[log[10,2], 30]"),
        std::string{"0.301029995663981195213738894724"},
        "KernelSession: arbitrary-base Log uses certified change-of-base evaluation");
    tests.expectEqual(evaluateAndFormat(numericalSession, "N[arg[2 + 3 I], 30]"),
        std::string{"0.982793723247329067985710611015 Rad"},
        "KernelSession: certified atan2 evaluates a general principal Arg");
    {
        mmcal::kernel::KernelSession phases;
        const auto check = [&](const std::string& input, const std::string& expected) {
            tests.expectEqual(evaluateAndFormat(phases, input), expected,
                "KernelSession: " + input);
        };
        check("angleMode[Deg]", "Deg");
        check("N[sin[arg[2+3I]],8]", "0.83205029");
        check("N[sin[2arg[2+3I]],8]", "0.92307692");
        check("N[cos[arg[2+3I]+90 Deg],8]", "-0.83205029");
        check("N[sin[arg[2+3I]-90],8]", "-0.55470020");
        check("N[2arg[2+3I],8]", "1.9655874 Rad");
        check("arg[N[2+3I,8]]", "0.98279372 Rad");
        check("N[cis[arg[2+3I]],8]", "0.55470020+0.83205029I");
        check("N[polar[2,arg[2+3I]],8]", "1.1094004+1.6641006I");
        check("savedPhase:=N[arg[2+3I],14]", "0.98279372324733 Rad");
        check("angleMode[Grad]", "Grad");
        check("N[sin[savedPhase],8]", "0.83205029");
        check("N[sin[savedPhase/2],8]", "0.47185793");
    }
    tests.expectEqual(evaluateAndFormat(numericalSession, "N[log[1 + I], 30]"),
        std::string{"0.346573590279972654708616060729+0.785398163397448309615660845820I"},
        "KernelSession: N evaluates the principal complex logarithm");
    tests.expectEqual(evaluateAndFormat(numericalSession, "x-N[-2,5]"),
        std::string{"x+2.0"},
        "KernelSession: formatter folds subtraction of a negative DecimalApproximation");
    tests.expectEqual(evaluateAndFormat(numericalSession, "x*N[-2+3I,5]"),
        std::string{"(-2.0+3.0I)x"},
        "KernelSession: complex finite-precision coefficients keep multiplicative parentheses");
    tests.expectEqual(evaluateAndFormat(numericalSession, "x/N[-2,5]"),
        std::string{"-x/2.0"},
        "KernelSession: negative finite-precision denominators move their sign outside the quotient");
    tests.expectEqual(evaluateAndFormat(numericalSession, "x/N[-2+3I,5]"),
        std::string{"-x/(2.0-3.0I)"},
        "KernelSession: complex finite-precision denominators keep a reparsable global sign");
    tests.expectEqual(evaluateAndFormat(numericalSession, "N[-2,5]^x"),
        std::string{"(-2.0)^x"},
        "KernelSession: negative DecimalApproximation power bases retain required parentheses");
    tests.expectEqual(evaluateAndFormat(numericalSession, "x^N[-2+3I,5]"),
        std::string{"x^(-2.0+3.0I)"},
        "KernelSession: complex DecimalApproximation exponents retain required parentheses");
    tests.expectEqual(evaluateAndFormat(numericalSession, "N[exp[1 + I], 30]"),
        std::string{"1.46869393991588515713896759733+2.28735528717884239120817190670I"},
        "KernelSession: N evaluates general complex Exp without machine floating point");
    tests.expectEqual(evaluateAndFormat(numericalSession, "(-8)^(1/3)"),
        std::string{"(-8)^(1/3)"},
        "KernelSession: exact principal Power remains symbolic when no simple exact form is implemented");
    tests.expectEqual(evaluateAndFormat(numericalSession, "N[(-8)^(1/3), 30]"),
        std::string{"1.0+1.73205080756887729352744634151I"},
        "KernelSession: non-integer Power uses Exp[w principal Log[z]]");
    tests.expectEqual(evaluateAndFormat(numericalSession, "N[sqrt[2]]"),
        std::string{"1.414213562373095"},
        "KernelSession: N uses certified arbitrary-precision real sqrt");
    tests.expectEqual(evaluateAndFormat(numericalSession, "N[sqrt[2], 50]"),
        std::string{"1.4142135623730950488016887242096980785696718753769"},
        "KernelSession: sqrt precision is not tied to machine floating point");
    tests.expectEqual(evaluateAndFormat(numericalSession, "(-2)^0.5"),
        std::string{"I sqrt[2]"},
        "KernelSession: decimal one-half exponent uses principal sqrt exactly");
    tests.expectEqual(evaluateAndFormat(numericalSession, "-2^0.5"),
        std::string{"-sqrt[2]"},
        "KernelSession: unary minus remains outside power without parentheses");
    tests.expectEqual(evaluateAndFormat(numericalSession, "N[(-2)^0.5, 30]"),
        std::string{"1.41421356237309504880168872421I"},
        "KernelSession: N evaluates exact complex half power through ComplexInterval");
    tests.expectEqual(evaluateAndFormat(numericalSession, "N[sqrt[Pi], 30]"),
        std::string{"1.77245385090551602729816748334"},
        "KernelSession: certified evaluator composes Pi and sqrt");
    tests.expectEqual(evaluateAndFormat(numericalSession, "N[Pi + sqrt[2], 30]"),
        std::string{"4.55580621596288828726433210749"},
        "KernelSession: N evaluates a composed exact expression instead of per-function dispatch");
    tests.expectEqual(evaluateAndFormat(numericalSession, "sqrt[-2]"),
        std::string{"I sqrt[2]"},
        "KernelSession: negative non-square real sqrt promotes exactly to complex");
    tests.expectEqual(evaluateAndFormat(numericalSession, "sqrt[-Pi]"),
        std::string{"I sqrt[Pi]"},
        "KernelSession: domain knowledge promotes negative symbolic real sqrt to complex");
    tests.expectEqual(evaluateAndFormat(numericalSession, "sqrt[3 + 4 I]"),
        std::string{"2+I"},
        "KernelSession: exact rational complex square root uses the principal branch");
    tests.expectEqual(evaluateAndFormat(numericalSession, "sqrt[-3 - 4 I]"),
        std::string{"1-2I"},
        "KernelSession: principal complex square root keeps non-negative real part");
    tests.expectEqual(evaluateAndFormat(numericalSession, "N[sqrt[1 + I], 30]"),
        std::string{"1.09868411346780996603980119524+0.455089860562227341304357757822I"},
        "KernelSession: N certifies a general upper-half-plane complex square root");
    tests.expectEqual(evaluateAndFormat(numericalSession, "N[sqrt[-1 - I], 30]"),
        std::string{"0.455089860562227341304357757822-1.09868411346780996603980119524I"},
        "KernelSession: N certifies principal sqrt below the branch cut");
    tests.expectEqual(evaluateAndFormat(numericalSession, "sin[1]"),
        std::string{"sin[1]"},
        "KernelSession: sin remains exact and symbolic without N");
    tests.expectEqual(evaluateAndFormat(numericalSession, "cos[1]"),
        std::string{"cos[1]"},
        "KernelSession: cos remains exact and symbolic without N");
    tests.expectEqual(evaluateAndFormat(numericalSession, "tan[1]"),
        std::string{"tan[1]"},
        "KernelSession: tan remains exact and symbolic without N");
    tests.expectEqual(evaluateAndFormat(numericalSession, "sin[180 Deg]"),
        std::string{"0"},
        "KernelSession: explicit Degree special angle simplifies");
    tests.expectEqual(evaluateAndFormat(numericalSession, "cos[180 Deg]"),
        std::string{"-1"},
        "KernelSession: exact degree special angle simplifies");
    tests.expectEqual(evaluateAndFormat(numericalSession, "sin[30 Deg]"),
        std::string{"1/2"},
        "KernelSession: sin 30 degrees is exact one half");
    tests.expectEqual(evaluateAndFormat(numericalSession, "cos[60 Deg]"),
        std::string{"1/2"},
        "KernelSession: cos 60 degrees is exact one half");
    tests.expectEqual(evaluateAndFormat(numericalSession, "sin[45 Deg]"),
        std::string{"sqrt[2]/2"},
        "KernelSession: exact special angles may produce symbolic radicals");
    tests.expectEqual(evaluateAndFormat(numericalSession, "tan[45 Deg]"),
        std::string{"1"},
        "KernelSession: tan 45 degrees is exact one");
    tests.expectEqual(evaluateAndFormat(numericalSession, "tan[30 Deg]"),
        std::string{"sqrt[3]/3"},
        "KernelSession: tan 30 degrees is an exact radical");
    tests.expectEqual(evaluateAndFormat(numericalSession, "tan[135 Deg]"),
        std::string{"-1"},
        "KernelSession: tangent uses a half-turn period and correct quadrant sign");
    const error::CalcError tangentPole = evaluateError(numericalSession, "tan[90 Deg]");
    tests.expect(tangentPole.type() == error::CalcErrorType::Domain,
        "KernelSession: exact tangent pole is a domain error");
    tests.expectEqual(evaluateAndFormat(numericalSession, "sin[Pi]"),
        std::string{"0"},
        "KernelSession: bare trig arguments use Radian by default");
    tests.expectEqual(evaluateAndFormat(numericalSession, "sin[Pi Rad]"),
        std::string{"0"},
        "KernelSession: Pi Rad is recognized exactly without approximating Pi");
    tests.expectEqual(evaluateAndFormat(numericalSession, "cos[Pi Rad]"),
        std::string{"-1"},
        "KernelSession: cosine understands exact Pi radians");
    tests.expectEqual(evaluateAndFormat(numericalSession, "sin[(Pi Rad) / 6]"),
        std::string{"1/2"},
        "KernelSession: explicit angle arithmetic remains exact in turns");
    tests.expectEqual(evaluateAndFormat(numericalSession, "cos[2 * (Pi Rad)]"),
        std::string{"1"},
        "KernelSession: explicit radian angle arithmetic recognizes full turns");
    tests.expectEqual(evaluateAndFormat(numericalSession, "sin[100 Grad]"),
        std::string{"1"},
        "KernelSession: explicit Gradian is converted exactly to turns");
    tests.expectEqual(evaluateAndFormat(numericalSession, "sin[90 deg]"),
        std::string{"sin[90deg]"},
        "KernelSession: lowercase deg is an ordinary symbolic factor");
    for (const std::string_view name : {"m", "mm", "cm", "inch", "deg", "rad", "grad"}) {
        kernel::KernelSession unitSymbolSession;
        const std::string symbol{name};
        tests.expectEqual(evaluateAndFormat(unitSymbolSession, "D[3" + symbol + "^2," + symbol + "]"),
            "6" + symbol,
            "KernelSession: retired unit symbols work as differentiation variables");
        if (name != "grad") {
            static_cast<void>(evaluateAndFormat(unitSymbolSession, symbol + ":=3"));
            tests.expectEqual(evaluateAndFormat(unitSymbolSession, "2" + symbol),
                std::string{"6"},
                "KernelSession: implicit multiplication respects retired unit symbol definitions");
        }
    }
    tests.expectEqual(evaluateAndFormat(numericalSession, "grad[x^2+y^2,{x,y}]"),
        std::string{"{2x, 2y}"},
        "KernelSession: retiring the grad unit alias preserves the gradient function");

    tests.expectEqual(evaluateAndFormat(numericalSession, "sin[15 Deg]"),
        std::string{"(sqrt[6]-sqrt[2])/4"},
        "KernelSession: sin 15 degrees keeps an exact radical value");
    tests.expectEqual(evaluateAndFormat(numericalSession, "cos[75 Deg]"),
        std::string{"(sqrt[6]-sqrt[2])/4"},
        "KernelSession: cos 75 degrees keeps the matching exact radical value");
    tests.expectEqual(evaluateAndFormat(numericalSession, "sin[15 Deg] + cos[75 Deg]"),
        std::string{"(sqrt[6]-sqrt[2])/2"},
        "KernelSession: identical exact radical terms are collected algebraically");
    tests.expectEqual(evaluateAndFormat(numericalSession, "2 * sin[15 Deg]"),
        std::string{"(sqrt[6]-sqrt[2])/2"},
        "KernelSession: rational scaling reduces exact symbolic denominators");
    tests.expectEqual(evaluateAndFormat(numericalSession, "sin[75 Deg] + cos[15 Deg]"),
        std::string{"(sqrt[2]+sqrt[6])/2"},
        "KernelSession: exact trig values combine without numerical approximation");

    // Radians are the default. Only explicit Deg/Grad units convert angles through Pi.
    tests.expectEqual(evaluateAndFormat(numericalSession, "N[sin[30 Deg], 100]"),
        std::string{"0.50"},
        "KernelSession: N sees exact special-angle simplification before approximation");
    tests.expectEqual(evaluateAndFormat(numericalSession, "N[sin[1], 100]"),
        std::string{"0.8414709848078965066525023216302989996225630607983710656727517099919104043912396689486397435430526959"},
        "KernelSession: bare sin argument is certified in default Radian mode");
    tests.expectEqual(evaluateAndFormat(numericalSession, "N[cos[1], 100]"),
        std::string{"0.5403023058681397174009366074429766037323104206179222276700972553811003947744717645179518560871830893"},
        "KernelSession: bare cos argument is certified in default Radian mode");
    tests.expectEqual(evaluateAndFormat(numericalSession, "N[sin[1 Grad], 50]"),
        std::string{"0.015707317311820675753295353309906770086948450733779"},
        "KernelSession: explicit Grad is converted through certified Pi");
    tests.expectEqual(evaluateAndFormat(numericalSession, "N[sin[1 Rad], 100]"),
        std::string{"0.8414709848078965066525023216302989996225630607983710656727517099919104043912396689486397435430526959"},
        "KernelSession: explicit Rad keeps certified arbitrary precision sin backend");
    tests.expectEqual(evaluateAndFormat(numericalSession, "N[cos[1 Rad], 100]"),
        std::string{"0.5403023058681397174009366074429766037323104206179222276700972553811003947744717645179518560871830893"},
        "KernelSession: explicit Rad keeps certified arbitrary precision cos backend");
    tests.expectEqual(evaluateAndFormat(numericalSession, "N[tan[1 Rad], 100]"),
        std::string{"1.557407724654902230506974807458360173087250772381520038383946605698861397151727289555099965202242984"},
        "KernelSession: explicit Rad uses certified arbitrary precision tan backend");
    tests.expectEqual(evaluateAndFormat(numericalSession, "N[tan[1], 100]"),
        std::string{"1.557407724654902230506974807458360173087250772381520038383946605698861397151727289555099965202242984"},
        "KernelSession: bare tan argument is certified in default Radian mode");


    // Reciprocal trigonometric functions share exact angle reduction for explicit units.
    tests.expectEqual(evaluateAndFormat(numericalSession, "cot[45 Deg]"), std::string{"1"},
        "KernelSession: cot 45 degrees is exact one");
    tests.expectEqual(evaluateAndFormat(numericalSession, "cot[90 Deg]"), std::string{"0"},
        "KernelSession: cot 90 degrees is zero instead of inheriting tan's pole");
    tests.expectEqual(evaluateAndFormat(numericalSession, "sec[60 Deg]"), std::string{"2"},
        "KernelSession: sec 60 degrees is exact two");
    tests.expectEqual(evaluateAndFormat(numericalSession, "csc[30 Deg]"), std::string{"2"},
        "KernelSession: csc 30 degrees is exact two");
    tests.expect(evaluateError(numericalSession, "cot[0]").type() == error::CalcErrorType::Domain,
        "KernelSession: cot rejects a sine zero");
    tests.expect(evaluateError(numericalSession, "sec[90 Deg]").type() == error::CalcErrorType::Domain,
        "KernelSession: sec rejects a cosine zero");
    tests.expect(evaluateError(numericalSession, "csc[0]").type() == error::CalcErrorType::Domain,
        "KernelSession: csc rejects a sine zero");

    // Public inverse-trigonometric values follow the current AngleSemantics, using radians by default.
    tests.expectEqual(evaluateAndFormat(numericalSession, "asin[1/2]"), std::string{"Pi/6"},
        "KernelSession: asin one half returns Pi/6 radians exactly");
    tests.expectEqual(evaluateAndFormat(numericalSession, "acos[1/2]"), std::string{"Pi/3"},
        "KernelSession: acos one half returns Pi/3 radians exactly");
    tests.expectEqual(evaluateAndFormat(numericalSession, "atan[1]"), std::string{"Pi/4"},
        "KernelSession: atan one returns Pi/4 radians exactly");
    tests.expectEqual(evaluateAndFormat(numericalSession, "asin[sqrt[2]/2]"), std::string{"Pi/4"},
        "KernelSession: asin recognizes an exact radical special value");
    tests.expectEqual(evaluateAndFormat(numericalSession, "acos[-1/2]"), std::string{"2Pi/3"},
        "KernelSession: acos uses its principal range from zero through 180 degrees");
    tests.expectEqual(evaluateAndFormat(numericalSession, "atan[-sqrt[3]]"), std::string{"-Pi/3"},
        "KernelSession: atan preserves principal odd symmetry for exact radicals");
    tests.expectEqual(evaluateAndFormat(numericalSession, "atan2[1,1]"), std::string{"Pi/4"},
        "KernelSession: atan2 first quadrant is exact");
    tests.expectEqual(evaluateAndFormat(numericalSession, "atan2[1,-1]"), std::string{"3Pi/4"},
        "KernelSession: atan2 distinguishes the second quadrant");
    tests.expectEqual(evaluateAndFormat(numericalSession, "atan2[-1,-1]"), std::string{"-3Pi/4"},
        "KernelSession: atan2 distinguishes the third quadrant");
    tests.expectEqual(evaluateAndFormat(numericalSession, "atan2[0,-1]"), std::string{"Pi"},
        "KernelSession: atan2 uses the Arg-compatible negative-axis endpoint");
    tests.expect(evaluateError(numericalSession, "atan2[0,0]").type() == error::CalcErrorType::Domain,
        "KernelSession: atan2 is undefined at the origin");
    tests.expect(evaluateError(numericalSession, "atan2[I,1]").type() == error::CalcErrorType::Domain,
        "KernelSession: atan2 rejects exact complex coordinates without waiting for N");
    tests.expectEqual(evaluateAndFormat(numericalSession, "N[asin[1/3], 20]"),
        std::string{"0.33983690945412193710"},
        "KernelSession: asin arbitrary precision output uses radians by default");
    tests.expectEqual(evaluateAndFormat(numericalSession, "N[atan2[2,3], 20]"),
        std::string{"0.58800260354756755125"},
        "KernelSession: atan2 arbitrary precision keeps quadrant-aware radian output");

    // Complex inverse trigonometric functions use principal Log/Sqrt branches. Arg on the negative real axis is +Pi.
    tests.expectEqual(evaluateAndFormat(numericalSession, "N[asin[2], 20]"),
        std::string{"1.5707963267948966192-1.3169578969248167086I"},
        "KernelSession: complex asin follows the principal branch");
    tests.expect(evaluateError(numericalSession, "N[atan[I],20]").type() == error::CalcErrorType::Domain,
        "KernelSession: atan detects its logarithmic singularity at I");

    // Hyperbolic functions evaluate dimensionless inputs without angle-unit conversion.
    tests.expectEqual(evaluateAndFormat(numericalSession, "sinh[0]"), std::string{"0"},
        "KernelSession: sinh zero is exact zero");
    tests.expectEqual(evaluateAndFormat(numericalSession, "cosh[0]"), std::string{"1"},
        "KernelSession: cosh zero is exact one");
    tests.expectEqual(evaluateAndFormat(numericalSession, "tanh[0]"), std::string{"0"},
        "KernelSession: tanh zero is exact zero");
    tests.expectEqual(evaluateAndFormat(numericalSession, "asinh[0]"), std::string{"0"},
        "KernelSession: asinh zero is exact zero");
    tests.expectEqual(evaluateAndFormat(numericalSession, "acosh[1]"), std::string{"0"},
        "KernelSession: acosh one is exact zero");
    tests.expectEqual(evaluateAndFormat(numericalSession, "atanh[0]"), std::string{"0"},
        "KernelSession: atanh zero is exact zero");
    tests.expectEqual(evaluateAndFormat(numericalSession, "sech[0]"), std::string{"1"},
        "KernelSession: sech zero is exact one");
    tests.expect(evaluateError(numericalSession, "csch[0]").type() == error::CalcErrorType::Domain,
        "KernelSession: csch rejects a sinh zero");
    tests.expect(evaluateError(numericalSession, "coth[0]").type() == error::CalcErrorType::Domain,
        "KernelSession: coth rejects a sinh zero");
    tests.expect(evaluateError(numericalSession, "atanh[1]").type() == error::CalcErrorType::Domain,
        "KernelSession: atanh rejects its positive logarithmic pole");
    tests.expect(evaluateError(numericalSession, "atanh[-1]").type() == error::CalcErrorType::Domain,
        "KernelSession: atanh rejects its negative logarithmic pole");
    tests.expectEqual(evaluateAndFormat(numericalSession, "cosh[I Pi]"), std::string{"-1"},
        "KernelSession: cosh of I Pi reduces exactly through cosine");
    tests.expectEqual(evaluateAndFormat(numericalSession, "sinh[I Pi/2]"), std::string{"I"},
        "KernelSession: sinh of I Pi over two reduces exactly through sine");
    tests.expect(evaluateError(numericalSession, "tanh[I Pi/2]").type() == error::CalcErrorType::Domain,
        "KernelSession: tanh detects an exact complex cosh zero");

    tests.expectEqual(evaluateAndFormat(numericalSession, "N[sinh[1], 20]"),
        std::string{"1.1752011936438014569"},
        "KernelSession: sinh uses certified arbitrary precision evaluation");
    tests.expectEqual(evaluateAndFormat(numericalSession, "N[atanh[1/2], 20]"),
        std::string{"0.54930614433405484570"},
        "KernelSession: atanh uses certified arbitrary precision evaluation");
    tests.expectEqual(evaluateAndFormat(numericalSession, "N[csch[1], 20]"),
        std::string{"0.85091812823932154513"},
        "KernelSession: csch uses certified reciprocal sinh evaluation");

    tests.expectEqual(evaluateAndFormat(numericalSession, "N[acosh[-2], 20]"),
        std::string{"1.3169578969248167086+3.1415926535897932385I"},
        "KernelSession: complex acosh uses the Arg-compatible upper cut value");
    tests.expectEqual(evaluateAndFormat(numericalSession, "N[acosh[1/2+I/10^24], 20]"),
        std::string{"0.0+1.0471975511965977462I"},
        "KernelSession: acosh near the interior cut avoids pathological refinement");
    tests.expectEqual(evaluateAndFormat(numericalSession, "N[atanh[2], 20]"),
        std::string{"0.54930614433405484570-1.5707963267948966192I"},
        "KernelSession: complex atanh uses the principal Log boundary convention");

    // The Simplifier uses parity metadata instead of duplicating it in each function.
    tests.expectEqual(evaluateAndFormat(numericalSession, "cot[-x]"), std::string{"-cot[x]"},
        "KernelSession: cot oddness is simplified symbolically");
    tests.expectEqual(evaluateAndFormat(numericalSession, "sec[-x]"), std::string{"sec[x]"},
        "KernelSession: sec evenness is simplified symbolically");
    tests.expectEqual(evaluateAndFormat(numericalSession, "sinh[-x]"), std::string{"-sinh[x]"},
        "KernelSession: sinh oddness is simplified symbolically");
    tests.expectEqual(evaluateAndFormat(numericalSession, "cosh[-x]"), std::string{"cosh[x]"},
        "KernelSession: cosh evenness is simplified symbolically");
    tests.expectEqual(evaluateAndFormat(numericalSession, "N[sin[1 Rad], 37]"),
        std::string{"0.8414709848078965066525023216302989996"},
        "KernelSession: N precision is not hard-coded to 100 digits");

    const error::CalcError precisionError = evaluateError(numericalSession, "N[1/3, 0]");
    tests.expect(precisionError.type() == error::CalcErrorType::Type,
        "KernelSession: N rejects non-positive precision");
    tests.expect(precisionError.span().has_value()
        && precisionError.span()->begin.column == 8,
        "KernelSession: N precision error points to the second argument");

    kernel::KernelSession functionSession;
    tests.expectEqual(evaluateAndFormat(functionSession, "f[x]:=x+1"),
        std::string{"f[x]:=x+1"},
        "KernelSession: stores delayed user-function definition");
    tests.expectEqual(functionSession.userFunctions().size(), std::size_t{1},
        "KernelSession: exposes user-function definitions");
    tests.expectEqual(evaluateAndFormat(functionSession, "f[3]"), std::string{"4"},
        "KernelSession: evaluates user function with bracket call");
    const error::CalcError parenthesizedUserCall = evaluateError(functionSession, "f(4)");
    tests.expect(parenthesizedUserCall.type() == error::CalcErrorType::Syntax,
        "KernelSession: rejects parenthesized user-function calls");

    static_cast<void>(functionSession.evaluate("x := 100"));
    tests.expectEqual(evaluateAndFormat(functionSession, "f[2]"), std::string{"3"},
        "KernelSession: function parameter shadows global variable");
    tests.expectEqual(evaluateAndFormat(functionSession, "x"), std::string{"100"},
        "KernelSession: function call preserves shadowed global variable");

    static_cast<void>(functionSession.evaluate("a := 10"));
    static_cast<void>(functionSession.evaluate("g[t] := t + a"));
    tests.expectEqual(evaluateAndFormat(functionSession, "g[2]"), std::string{"12"},
        "KernelSession: function body can read global definitions");
    static_cast<void>(functionSession.evaluate("a := 20"));
    tests.expectEqual(evaluateAndFormat(functionSession, "g[2]"), std::string{"22"},
        "KernelSession: delayed function body observes current global values");

    static_cast<void>(functionSession.evaluate("f[x, y] := x + y"));
    tests.expectEqual(evaluateAndFormat(functionSession, "f[2, 3]"), std::string{"5"},
        "KernelSession: supports user-function overloads by arity");
    tests.expectEqual(evaluateAndFormat(functionSession, "f[3]"), std::string{"4"},
        "KernelSession: arity overload preserves existing definition");

    static_cast<void>(functionSession.evaluate("f[x] := x * 2"));
    tests.expectEqual(evaluateAndFormat(functionSession, "f[3]"), std::string{"6"},
        "KernelSession: same-arity definition replaces previous definition");

    const error::CalcError arityError = evaluateError(functionSession, "f[1, 2, 3]");
    tests.expect(arityError.type() == error::CalcErrorType::Type,
        "KernelSession: undefined user-function arity is a type error");
    tests.expect(arityError.span().has_value(),
        "KernelSession: user-function arity error keeps call position");

    const error::CalcError builtinRedefinition = evaluateError(
        functionSession,
        "sqrt[x] := x");
    tests.expect(builtinRedefinition.type() == error::CalcErrorType::Syntax,
        "KernelSession: builtin functions cannot be redefined");

    const error::CalcError builtinParameter = evaluateError(
        functionSession,
        "h[sqrt] := sqrt");
    tests.expect(builtinParameter.type() == error::CalcErrorType::Syntax,
        "KernelSession: builtin function names cannot be function parameters");

    const error::CalcError constantParameter = evaluateError(
        functionSession,
        "h[Pi] := Pi");
    tests.expect(constantParameter.type() == error::CalcErrorType::Syntax,
        "KernelSession: constants cannot be function parameters");

    tests.expectEqual(
        evaluateAndFormat(functionSession, "if[True, 1, 1 / 0]"),
        std::string{"1"},
        "KernelSession: If does not evaluate the unselected false branch");
    tests.expectEqual(
        evaluateAndFormat(functionSession, "if[False, 1 / 0, 2]"),
        std::string{"2"},
        "KernelSession: If does not evaluate the unselected true branch");

    const error::CalcError ifConditionError = evaluateError(functionSession, "if[1, 2, 3]");
    tests.expect(ifConditionError.type() == error::CalcErrorType::Type,
        "KernelSession: If requires a Boolean condition");
    tests.expect(ifConditionError.span().has_value()
        && ifConditionError.span()->begin.column == 4,
        "KernelSession: If condition error points to the condition");

    static_cast<void>(functionSession.evaluate(
        "recursiveFact[n] := if[n == 0, 1, n * recursiveFact[n - 1]]"));
    tests.expectEqual(evaluateAndFormat(functionSession, "recursiveFact[0]"), std::string{"1"},
        "KernelSession: recursive function reaches its base case");
    tests.expectEqual(evaluateAndFormat(functionSession, "recursiveFact[20]"),
        std::string{"2432902008176640000"},
        "KernelSession: recursive function evaluates through local scopes");

    kernel::KernelSession provenanceSession;
    static_cast<void>(provenanceSession.evaluate("provenanceInner[x] := log[x - x]"));
    static_cast<void>(provenanceSession.evaluate("provenanceOuter[y] := provenanceInner[y]"));
    const error::CalcError provenanceError = evaluateError(provenanceSession, "provenanceOuter[4]");
    tests.expect(provenanceError.document()
        && provenanceError.document()->inputNumber() == 1,
        "KernelSession: function-body error keeps definition input document");
    tests.expectEqual(provenanceError.sourceLabel(), std::string{"Defined at"},
        "KernelSession: function-body error labels its definition source");
    tests.expectEqual(provenanceError.trace().size(), std::size_t{2},
        "KernelSession: nested function error keeps call chain");
    tests.expect(provenanceError.trace().size() == 2
        && provenanceError.trace()[0].source.document->inputNumber() == 2
        && provenanceError.trace()[1].source.document->inputNumber() == 3,
        "KernelSession: call chain preserves inner-to-outer input order");

    const std::string provenanceMessage = error::errorMessage(provenanceError);
    tests.expect(provenanceMessage.find("Defined at In [1]") != std::string::npos,
        "KernelSession: formatted error shows definition input");
    tests.expect(provenanceMessage.find("Called from In [2]") != std::string::npos
        && provenanceMessage.find("Called from In [3]") != std::string::npos,
        "KernelSession: formatted error shows nested call sites");

    kernel::KernelSession syntaxDocumentSession;
    const error::CalcError syntaxDocumentError = evaluateError(syntaxDocumentSession, "1 + )");
    tests.expect(syntaxDocumentError.document()
        && syntaxDocumentError.document()->inputNumber() == 1,
        "KernelSession: parser errors are attached to the pending input document");
    tests.expectEqual(syntaxDocumentSession.inputCount(), std::size_t{0},
        "KernelSession: parser errors do not consume an input number");
    tests.expectEqual(syntaxDocumentSession.nextInputNumber(), std::size_t{1},
        "KernelSession: parser errors leave the next prompt number unchanged");

    const error::CalcError malformedLiteralError = evaluateError(syntaxDocumentSession, "2..2+a");
    tests.expect(malformedLiteralError.type() == error::CalcErrorType::Syntax
        && malformedLiteralError.document()
        && malformedLiteralError.document()->inputNumber() == 1,
        "KernelSession: malformed literals report the still-pending input number");
    tests.expectEqual(syntaxDocumentSession.inputCount(), std::size_t{0},
        "KernelSession: malformed literals do not consume an input number");
    tests.expectEqual(evaluateAndFormat(syntaxDocumentSession, "2+3"), std::string{"5"},
        "KernelSession: valid input after a frontend error reuses the pending number");
    tests.expectEqual(syntaxDocumentSession.inputCount(), std::size_t{1},
        "KernelSession: successfully lowered input commits the input number");

    static_cast<void>(functionSession.evaluate("loop[x] := loop[x]"));
    const error::CalcError recursionError = evaluateError(functionSession, "loop[1]");
    tests.expect(recursionError.type() == error::CalcErrorType::Evaluation,
        "KernelSession: identical recursive calls are detected as a cycle");
    tests.expect(std::string{recursionError.what()}.find("Cyclic function call") != std::string::npos,
        "KernelSession: cyclic function call reports a dedicated message");

    // Recursion with continually changing arguments evades equal-call detection, so the logical depth limit stops it.
    static_cast<void>(functionSession.evaluate("grow[x] := grow[x + 1]"));
    functionSession.setEvaluationDepthLimit(8);
    const error::CalcError depthError = evaluateError(functionSession, "grow[1]");
    tests.expect(depthError.type() == error::CalcErrorType::ResourceLimit,
        "KernelSession: changing non-terminating recursion reports the unified evaluation resource limit");
    functionSession.setEvaluationDepthLimit(1024);

    // An explicit evaluation stack avoids consuming the C++ call stack during deep user recursion.
    kernel::KernelSession deepRecursionSession;
    static_cast<void>(deepRecursionSession.evaluate(
        "countdown[n] := if[n == 0, 0, countdown[n - 1]]"));
    deepRecursionSession.setEvaluationDepthLimit(20000);
    tests.expectEqual(evaluateAndFormat(deepRecursionSession, "countdown[2000]"), std::string{"0"},
        "KernelSession: deep recursion uses the explicit evaluation stack");

    kernel::KernelSession calculusSession;
    tests.expectEqual(evaluateAndFormat(calculusSession, "D[x^2,x]"), std::string{"2x"},
        "KernelSession: D differentiates an exact polynomial");
    tests.expectEqual(evaluateAndFormat(calculusSession, "D[exp[x^2],x]"),
        std::string{"2x exp[x^2]"},
        "KernelSession: D applies the chain rule to Exp");
    tests.expectEqual(evaluateAndFormat(calculusSession, "D[log[10,x],x]"),
        std::string{"1/(x log[10])"},
        "KernelSession: D differentiates arbitrary-base log without redundant cancellation");
    tests.expectEqual(evaluateAndFormat(calculusSession, "D[sin[x],x]"),
        std::string{"cos[x]"},
        "KernelSession: D respects the default Radian angle semantics");
    tests.expectEqual(evaluateAndFormat(calculusSession, "D[asin[x],x]"),
        std::string{"1/sqrt[1-x^2]"},
        "KernelSession: inverse trig derivatives use Radian output by default");
    tests.expectEqual(evaluateAndFormat(calculusSession, "D[abs[x],x]"),
        std::string{"D[abs[x], x]"},
        "KernelSession: D does not invent a complex derivative for abs");
    static_cast<void>(calculusSession.evaluate("x := 7"));
    tests.expectEqual(evaluateAndFormat(calculusSession, "D[x^2,x]"), std::string{"2x"},
        "KernelSession: D holds its differentiation variable even when it has a value");

    kernel::KernelSession discreteSession;
    tests.expectEqual(evaluateAndFormat(discreteSession, "floor[-3/2]"), std::string{"-2"},
        "KernelSession: floor rounds exact rationals toward negative infinity");
    tests.expectEqual(evaluateAndFormat(discreteSession, "ceil[-3/2]"), std::string{"-1"},
        "KernelSession: ceil rounds exact rationals toward positive infinity");
    tests.expectEqual(evaluateAndFormat(discreteSession, "trunc[-3/2]"), std::string{"-1"},
        "KernelSession: trunc rounds exact rationals toward zero");
    tests.expectEqual(evaluateAndFormat(discreteSession, "round[5/2]"), std::string{"2"},
        "KernelSession: round uses nearest-even for exact half ties");
    tests.expectEqual(evaluateAndFormat(discreteSession, "round[3/2]"), std::string{"2"},
        "KernelSession: nearest-even rounds the other half tie to the even integer");
    tests.expectEqual(evaluateAndFormat(discreteSession, "round[125,-1]"), std::string{"120"},
        "KernelSession: round[x,n] supports negative decimal places with nearest-even ties");
    tests.expectEqual(evaluateAndFormat(discreteSession, "round[135,-1]"), std::string{"140"},
        "KernelSession: round[x,n] chooses the even neighboring decade");
    tests.expectEqual(evaluateAndFormat(discreteSession, "round[N[Pi,5],2]"), std::string{"157/50"},
        "KernelSession: approximate decimal rounding resolves only from the InformationEnclosure");
    tests.expectEqual(evaluateAndFormat(discreteSession, "bitand[-1,5]"), std::string{"5"},
        "KernelSession: bitand uses sign-extended two's-complement semantics");
    tests.expectEqual(evaluateAndFormat(discreteSession, "bitor[-8,3]"), std::string{"-5"},
        "KernelSession: bitor supports negative arbitrary integers");
    tests.expectEqual(evaluateAndFormat(discreteSession, "bitxor[-1,5]"), std::string{"-6"},
        "KernelSession: bitxor supports negative arbitrary integers");
    tests.expectEqual(evaluateAndFormat(discreteSession, "bitnot[5]"), std::string{"-6"},
        "KernelSession: bitnot is infinite two's-complement complement");
    tests.expectEqual(evaluateAndFormat(discreteSession, "bitshiftr[-3,1]"), std::string{"-2"},
        "KernelSession: bitshiftr is an arithmetic user-facing right shift");
    tests.expectEqual(evaluateAndFormat(discreteSession, "bitget[-2,100]"), std::string{"1"},
        "KernelSession: bitget observes sign extension for negative integers");
    tests.expectEqual(evaluateAndFormat(discreteSession, "bitcount[255]"), std::string{"8"},
        "KernelSession: bitcount counts set bits of nonnegative integers");
    tests.expectEqual(evaluateAndFormat(discreteSession, "bitlength[-255]"), std::string{"8"},
        "KernelSession: bitlength reports magnitude bit length");
    tests.expectEqual(evaluateAndFormat(discreteSession, "fma[2,3,4]"), std::string{"10"},
        "KernelSession: fma keeps exact arithmetic exact");
    tests.expectEqual(evaluateAndFormat(discreteSession, "clamp[N[Pi,20],3,4]"),
        std::string{"3.1415926535897932385"},
        "KernelSession: clamp resolves approximate ordering from InformationEnclosure");
    tests.expectEqual(evaluateAndFormat(discreteSession, "proj[3+4I]"), std::string{"3+4I"},
        "KernelSession: proj is identity on finite exact complex values");
    tests.expectEqual(evaluateAndFormat(discreteSession, "frac[-3/2]"), std::string{"1/2"},
        "KernelSession: frac is the mathematical fractional part in [0,1)");
    tests.expectEqual(evaluateAndFormat(discreteSession, "floor[Pi]"), std::string{"3"},
        "KernelSession: floor proves a transcendental integer part through certified intervals");
    tests.expectEqual(evaluateAndFormat(discreteSession, "frac[Pi]"), std::string{"Pi-3"},
        "KernelSession: frac keeps the exact transcendental remainder after certification");
    tests.expectEqual(evaluateAndFormat(discreteSession, "gcd[84,126,210]"), std::string{"42"},
        "KernelSession: gcd accepts multiple exact integers");
    tests.expectEqual(evaluateAndFormat(discreteSession, "lcm[6,8,9]"), std::string{"72"},
        "KernelSession: lcm accepts multiple exact integers");
    tests.expectEqual(evaluateAndFormat(discreteSession, "mod[-5,3]"), std::string{"1"},
        "KernelSession: mod uses floor-division semantics");
    tests.expectEqual(evaluateAndFormat(discreteSession, "rem[-5,3]"), std::string{"-2"},
        "KernelSession: rem uses truncation-quotient semantics");
    tests.expectEqual(evaluateAndFormat(discreteSession, "quotient[-5,3]"), std::string{"-1"},
        "KernelSession: quotient truncates integer division toward zero");

    kernel::KernelSession fullSimplifySession;
    tests.expectEqual(
        evaluateAndFormat(fullSimplifySession, "fullSimplify[x^2+2*x+1]"),
        std::string{"(x+1)^2"},
        "KernelSession: FullSimplify searches a factored equivalent with lower cost");
    tests.expectEqual(
        evaluateAndFormat(fullSimplifySession, "fullSimplify[(x+1)^1000]"),
        std::string{"(x+1)^1000"},
        "KernelSession: FullSimplify forecasts and skips an explosive expansion candidate");
    tests.expectEqual(
        evaluateAndFormat(fullSimplifySession, "fullSimplify[(x^2-1)/(x-1)]"),
        std::string{"(x^2-1)/(x-1)"},
        "KernelSession: FullSimplify does not cancel a possibly zero factor");
    tests.expectEqual(
        evaluateAndFormat(fullSimplifySession, "fullSimplify[(x^2-1)/(x-1),x!=1]"),
        std::string{"x+1"},
        "KernelSession: FullSimplify uses assumptions to justify candidate cancellation");

    kernel::KernelSession compatibilitySession;
    tests.expectEqual(evaluateAndFormat(compatibilitySession, "ln[E]"), std::string{"1"},
        "KernelSession: ln is a canonical Log alias");
    tests.expectEqual(evaluateAndFormat(compatibilitySession, "pow[2,10]"), std::string{"1024"},
        "KernelSession: pow aliases the exact Power builtin");
    tests.expectEqual(evaluateAndFormat(compatibilitySession, "fact[5]"), std::string{"120"},
        "KernelSession: fact aliases factorial evaluation");
    tests.expectEqual(evaluateAndFormat(compatibilitySession, "fract[7/3]"), std::string{"1/3"},
        "KernelSession: fract aliases the mathematical fractional-part function");
    tests.expectEqual(evaluateAndFormat(compatibilitySession, "real[3+4I]"), std::string{"3"},
        "KernelSession: real aliases re");
    tests.expectEqual(evaluateAndFormat(compatibilitySession, "imag[3+4I]"), std::string{"4"},
        "KernelSession: imag aliases im");
    tests.expectEqual(evaluateAndFormat(compatibilitySession, "mag[3+4I]"), std::string{"5"},
        "KernelSession: mag aliases abs");
    tests.expectEqual(evaluateAndFormat(compatibilitySession, "unit[3+4I]"),
        std::string{"3/5+4I/5"},
        "KernelSession: unit aliases complex sign without a duplicate implementation");

    kernel::KernelSession utilitySession;
    tests.expectEqual(evaluateAndFormat(utilitySession, "cbrt[-8]"), std::string{"-2"},
        "KernelSession: cbrt selects the real cube root for a negative real");
    tests.expectEqual(evaluateAndFormat(utilitySession, "cbrt[1/8]"), std::string{"1/2"},
        "KernelSession: cbrt preserves exact rational cube roots");
    tests.expectEqual(evaluateAndFormat(utilitySession, "cbrt[-2]"), std::string{"-cbrt[2]"},
        "KernelSession: cbrt canonicalizes odd symmetry without using principal Power");
    tests.expectEqual(evaluateAndFormat(utilitySession, "N[cbrt[2],20]"),
        std::string{"1.2599210498948731648"},
        "KernelSession: cbrt has certified numerical evaluation");
    tests.expectEqual(evaluateAndFormat(utilitySession, "hypot[3,4]"), std::string{"5"},
        "KernelSession: hypot evaluates an exact Pythagorean triple");
    tests.expectEqual(evaluateAndFormat(utilitySession, "hypot[1,1]"), std::string{"sqrt[2]"},
        "KernelSession: hypot keeps an irrational exact result as a normalized radical");
    tests.expectEqual(evaluateAndFormat(utilitySession, "cis[60 Deg]"),
        std::string{"1/2+I sqrt[3]/2"},
        "KernelSession: cis accepts an explicit Degree angle");
    tests.expectEqual(evaluateAndFormat(utilitySession, "DtoR[180]"), std::string{"Pi"},
        "KernelSession: DtoR preserves exact Pi");
    tests.expectEqual(evaluateAndFormat(utilitySession, "DtoG[90]"), std::string{"100"},
        "KernelSession: DtoG is exact rational arithmetic");
    tests.expectEqual(evaluateAndFormat(utilitySession, "RtoD[Pi]"), std::string{"180"},
        "KernelSession: RtoD recognizes exact rational Pi multiples");
    tests.expectEqual(evaluateAndFormat(utilitySession, "RtoG[Pi/2]"), std::string{"100"},
        "KernelSession: RtoG recognizes exact rational Pi multiples");
    tests.expectEqual(evaluateAndFormat(utilitySession, "GtoD[200]"), std::string{"180"},
        "KernelSession: GtoD is exact rational arithmetic");
    tests.expectEqual(evaluateAndFormat(utilitySession, "GtoR[200]"), std::string{"Pi"},
        "KernelSession: GtoR preserves exact Pi");
    tests.expectEqual(evaluateAndFormat(utilitySession, "nextpow2[9]"), std::string{"4"},
        "KernelSession: nextpow2 returns the smallest exponent whose power covers x");
    tests.expectEqual(evaluateAndFormat(utilitySession, "nextpow2[1/10]"), std::string{"-3"},
        "KernelSession: nextpow2 extends exactly to positive rationals below one");
    tests.expectEqual(evaluateAndFormat(utilitySession, "nextpow2[Pi]"), std::string{"2"},
        "KernelSession: nextpow2 can certify symbolic exact constants");
    const error::CalcError nextPow2Domain = evaluateError(utilitySession, "nextpow2[0]");
    tests.expect(nextPow2Domain.type() == error::CalcErrorType::Domain,
        "KernelSession: nextpow2 rejects nonpositive arguments");
    tests.expectEqual(evaluateAndFormat(utilitySession, "D[cbrt[x],x]"),
        std::string{"1/(3cbrt[x]^2)"},
        "KernelSession: D differentiates real cube root without rewriting it as principal Power");
    tests.expectEqual(evaluateAndFormat(utilitySession, "D[cis[x],x]"),
        std::string{"I cis[x]"},
        "KernelSession: D applies the default Radian scale to cis");

    tests.expectEqual(evaluateAndFormat(utilitySession, "solve[cbrt[y]*x+1==0,x]"),
        std::string{"cases[{x == -1/cbrt[y]} if cbrt[y] != 0; {} if cbrt[y] == 0] if y in Real"},
        "KernelSession: Solver inherits cbrt real-domain definedness from MathRegistry");

    kernel::KernelSession factorialSession;
    tests.expectEqual(evaluateAndFormat(factorialSession, "-5!"), std::string{"-120"},
        "KernelSession: factorial binds before unary minus");
    const error::CalcError negativeFactorial = evaluateError(factorialSession, "(-5)!");
    tests.expect(negativeFactorial.type() == error::CalcErrorType::Domain,
        "KernelSession: parenthesized negative factorial is undefined");

    session.clearHistory();
    tests.expectEqual(session.historySize(), std::size_t{0},
        "KernelSession: clears history independently");
    tests.expectEqual(evaluateAndFormat(session, "x"), std::string{"3"},
        "KernelSession: clearing history preserves definitions");

    session.clearDefinitions();
    tests.expectEqual(evaluateAndFormat(session, "x"), std::string{"x"},
        "KernelSession: clearing definitions leaves x as an unbound free symbol");

    functionSession.clearDefinitions();
    tests.expectEqual(functionSession.userFunctions().size(), std::size_t{0},
        "KernelSession: clearDefinitions removes user functions");
    tests.expectThrows<error::CalcError>([&] {
        static_cast<void>(functionSession.evaluate("f[1]"));
    }, "KernelSession: cleared user function is no longer callable");

    session.setEvaluationDepthLimit(2048);
    tests.expectEqual(session.evaluationDepthLimit(), std::size_t{2048},
        "KernelSession: forwards evaluation depth limit");

    // The unified EvaluationBudget is fresh for each request and classifies subsystem exhaustion consistently
    // as ResourceLimitError, separately from DomainError and unresolved results.
    kernel::KernelSession repeatedBudgetSession;
    evaluation::EvaluationLimits repeatedLimits = repeatedBudgetSession.evaluationLimits();
    repeatedLimits.maxEvaluationSteps = 1;
    repeatedBudgetSession.setEvaluationLimits(repeatedLimits);
    tests.expectEqual(evaluateAndFormat(repeatedBudgetSession, "1"), std::string{"1"},
        "EvaluationBudget: one-step request succeeds at its boundary");
    tests.expectEqual(evaluateAndFormat(repeatedBudgetSession, "2"), std::string{"2"},
        "EvaluationBudget: counters reset for every top-level request");
    tests.expectEqual(repeatedBudgetSession.lastEvaluationUsage().evaluationSteps, std::size_t{1},
        "EvaluationBudget: successful request exposes deterministic usage telemetry");

    const auto expectResourceLimit = [&](evaluation::EvaluationLimits limits,
                                         std::string_view input,
                                         std::string_view expectedMessage,
                                         std::string_view name) {
        kernel::KernelSession budgetSession;
        budgetSession.setEvaluationLimits(std::move(limits));
        const error::CalcError exception = evaluateError(budgetSession, input);
        tests.expect(exception.type() == error::CalcErrorType::ResourceLimit,
            std::string{"EvaluationBudget: "} + std::string{name} + " uses ResourceLimitError");
        tests.expect(std::string{exception.what()}.find(expectedMessage) != std::string::npos,
            std::string{"EvaluationBudget: "} + std::string{name} + " names the exhausted resource");
    };

    {
        evaluation::EvaluationLimits limits;
        limits.maxInputBytes = 2;
        expectResourceLimit(limits, "1+2", "Frontend input byte budget", "frontend input bytes");
    }
    {
        evaluation::EvaluationLimits limits;
        limits.maxEvaluationSteps = 1;
        expectResourceLimit(limits, "1+2", "Evaluation step budget", "evaluation steps");
    }
    {
        evaluation::EvaluationLimits limits;
        limits.maxEvaluationSteps = 1000;
        expectResourceLimit(limits, "D[polylog[3,x],{x,65}]",
            "Evaluation step budget", "repeated-D recurrence preflight");
    }
    {
        evaluation::EvaluationLimits limits;
        limits.maxGeneratedNodes = 0;
        expectResourceLimit(limits, "1+2", "Generated expression node budget", "generated nodes");
    }
    {
        evaluation::EvaluationLimits limits;
        limits.maxSimplificationCandidates = 0;
        expectResourceLimit(limits, "simplify[x+0]", "Simplification candidate budget", "simplification candidates");
    }
    {
        evaluation::EvaluationLimits limits;
        limits.maxSolverBranches = 0;
        expectResourceLimit(limits, "solve[x^2==1,x]", "Solver branch budget", "solver branches");
    }
    {
        evaluation::EvaluationLimits limits;
        limits.maxIntegrationCandidates = 0;
        expectResourceLimit(limits, "integrate[x,x]", "Integration candidate budget", "integration candidates");
    }
    {
        evaluation::EvaluationLimits limits;
        limits.maxCertifiedRefinements = 0;
        expectResourceLimit(limits, "N[Pi,20]", "Certified refinement budget", "certified refinements");
    }
    {
        evaluation::EvaluationLimits limits;
        limits.maxCertifiedRefinements = 0;
        expectResourceLimit(limits, "Pi<4", "Certified refinement budget", "shared comparison proof");
        expectResourceLimit(limits, "min[{Pi,4}]", "Certified refinement budget", "extremum proof propagation");
    }
    {
        evaluation::EvaluationLimits limits;
        limits.maxCertifiedRefinements = 1;
        expectResourceLimit(limits, "N[E,20]",
            "Certified refinement budget", "certified exponential series work");
    }
    {
        evaluation::EvaluationLimits limits;
        limits.maxCertifiedRefinements = 0;
        expectResourceLimit(limits, "integrate[log[x+2],{x,0,1}]",
            "Certified refinement budget", "resource propagation through integration certification");
    }
    {
        evaluation::EvaluationLimits limits;
        limits.maxDenseArrayElements = 1;
        expectResourceLimit(limits, "{1,2}", "Dense array element budget", "dense array elements");
    }
    {
        evaluation::EvaluationLimits limits;
        limits.maxDenseArrayElements = 4;
        expectResourceLimit(limits, "range[1,5]", "Dense array element budget", "range allocation preflight");
    }
    {
        evaluation::EvaluationLimits limits;
        limits.maxDenseArrayElements = 4;
        expectResourceLimit(limits, "zeros[2,3]", "Dense array element budget", "zeros allocation preflight");
    }
    {
        evaluation::EvaluationLimits limits;
        limits.maxDenseArrayElements = 8;
        expectResourceLimit(limits, "dot[{{1},{2},{3}},{{1,2,3}}]",
            "Dense array element budget", "dot output allocation preflight");
    }
    {
        evaluation::EvaluationLimits limits;
        limits.maxTemporaryMatrixElements = 0;
        expectResourceLimit(limits, "inverse[{{1,2},{3,4}}]", "Temporary matrix element budget", "matrix temporaries");
    }
    {
        evaluation::EvaluationLimits limits;
        limits.maxBigIntegerBits = 16;
        expectResourceLimit(limits, "2^100", "BigInt bit-length budget", "BigInt growth");
    }
    {
        evaluation::EvaluationLimits limits;
        limits.maxBigIntegerBits = 16;
        expectResourceLimit(limits, "65536", "BigInt bit-length budget", "exact input literal size");
    }
    {
        evaluation::EvaluationLimits limits;
        limits.maxBigIntegerBits = 16;
        expectResourceLimit(limits, "fact[100]", "BigInt bit-length budget", "factorial preflight");
    }
    {
        evaluation::EvaluationLimits limits;
        limits.maxBigIntegerBits = 1;
        expectResourceLimit(limits, "1+2", "BigInt bit-length budget", "arithmetic result growth");
    }
    {
        evaluation::EvaluationLimits limits;
        limits.maxRequestedPrecisionDigits = 10;
        expectResourceLimit(limits, "N[Pi,20]", "Requested precision budget", "requested precision");
    }
    {
        evaluation::EvaluationLimits limits;
        limits.maxRequestedPrecisionDigits = 10;
        expectResourceLimit(limits, "diff[x^2,x,1,20]",
            "Requested precision budget", "numeric derivative requested precision");
    }
    {
        evaluation::EvaluationLimits limits;
        limits.maxRequestedPrecisionDigits = 10;
        expectResourceLimit(limits, "nintegrate[x,{x,0,1},20]",
            "Requested precision budget", "numeric integral requested precision");
    }
    {
        evaluation::EvaluationLimits limits;
        limits.maxRequestedPrecisionDigits = 10;
        expectResourceLimit(limits, "diff[N[Pi,20]*x,x,1,5]",
            "Requested precision budget", "held nested N requested precision");
    }
    {
        evaluation::EvaluationLimits limits;
        limits.maxCertifiedRefinements = 0;
        expectResourceLimit(limits, "diff[x^2,x,1,20]",
            "Certified refinement budget", "numeric derivative retry accounting");
    }
    {
        evaluation::EvaluationLimits limits;
        limits.maxAlgebraicDegree = 1;
        expectResourceLimit(limits, "root[{-2,0,1},1]", "Algebraic construction degree budget", "algebraic degree");
    }
    {
        evaluation::EvaluationLimits limits;
        limits.maxAlgebraicRefinements = 0;
        expectResourceLimit(limits, "root[{-2,0,1},1]", "Algebraic refinement budget", "algebraic refinements");
    }

    kernel::KernelSession symbolicCoreSession;
    tests.expectEqual(
        evaluateAndFormat(symbolicCoreSession, "cases[1/x if x!=0; 0 if x==0]"),
        std::string{"cases[1/x if x != 0; 0 if x == 0]"},
        "KernelSession: scalar cases preserves unresolved mathematical branches");
    tests.expectEqual(
        evaluateAndFormat(symbolicCoreSession, "cases[1/0 if False; 2 if True]"),
        std::string{"2"},
        "KernelSession: cases does not evaluate a proven-false branch");
    tests.expectEqual(
        evaluateAndFormat(symbolicCoreSession,
            "simplify[cases[1/x if x!=0; 0 if x==0],x!=0]"),
        std::string{"1/x"},
        "KernelSession: cases consumes exact simplification assumptions");
    tests.expectEqual(
        evaluateAndFormat(symbolicCoreSession,
            "at[cases[x^2 if a>0;0],0]"),
        std::string{"cases[x^2 if a > 0]"},
        "KernelSession: at selects a scalar cases branch without dropping its condition");
    tests.expectEqual(
        evaluateAndFormat(symbolicCoreSession,
            "at[cases[x^2 if a>0;0],1]"),
        std::string{"0"},
        "KernelSession: at returns an explicit default cases branch value directly");
    tests.expectEqual(
        evaluateAndFormat(symbolicCoreSession,
            "simplify[at[cases[x^2 if a>0;0],0],a>0]"),
        std::string{"x^2"},
        "KernelSession: selected cases branches remain reusable with assumption-aware simplify");
    tests.expectEqual(
        evaluateAndFormat(symbolicCoreSession,
            "toNormal[at[cases[seriesData[x,0,{1,2,1},0,3,1] if a>0;0],0]]"),
        std::string{"cases[x^2+2x+1 if a > 0]"},
        "KernelSession: toNormal materializes selected cases values while preserving predicates");
    tests.expectEqual(
        evaluateAndFormat(symbolicCoreSession,
            "at[toNormal[cases[seriesData[x,0,{1,2,1},0,3,1] if a>0;0]],0]"),
        std::string{"cases[x^2+2x+1 if a > 0]"},
        "KernelSession: at and toNormal commute for scalar cases branch selection");
    tests.expectEqual(
        evaluateAndFormat(symbolicCoreSession,
            "at[sum[k*2^k,{k,0,n}],0]"),
        std::string{"cases[2+(n-1)2^(n+1) if 0 <= n]"},
        "KernelSession: at reuses conditional Sum results without discarding bound conditions");
    tests.expectEqual(
        evaluateAndFormat(symbolicCoreSession,
            "at[solve[a*x==1,x],0]"),
        std::string{"{x == 1/a} if a != 0"},
        "KernelSession: at selects a conditional SolutionSet outcome with its case condition");
    tests.expectEqual(
        evaluateAndFormat(symbolicCoreSession,
            "at[solve[a*x==1,x],1]"),
        std::string{"{} if a == 0"},
        "KernelSession: at preserves conditions on non-finite conditional SolutionSet outcomes");
    tests.expectEqual(
        evaluateAndFormat(symbolicCoreSession,
            "at[at[solve[a*x==1,x],0],0,x]"),
        std::string{"1/a"},
        "KernelSession: a selected conditional SolutionSet can be indexed again for a binding");
    tests.expectEqual(
        evaluateAndFormat(symbolicCoreSession,
            "N[cases[Pi if x!=0; E if x==0],20]"),
        std::string{"cases[3.1415926535897932385 if x != 0; 2.7182818284590452354 if x == 0]"},
        "KernelSession: N approximates cases values without numericalizing branch predicates");
    tests.expectEqual(
        evaluateAndFormat(symbolicCoreSession,
            "D[cases[x^2 if a>0;sin[x] if a<=0],x]"),
        std::string{"cases[2x if a > 0; cos[x] if a <= 0]"},
        "KernelSession: D distributes over cases only when predicates are independent of the derivative variable");
    tests.expectEqual(
        evaluateAndFormat(symbolicCoreSession,
            "D[cases[x^2 if x>0;sin[x] if x<=0],x]"),
        std::string{"cases[D[cases[x^2 if x > 0; sin[x] if x <= 0], x] if x == 0; 2x if x > 0; cos[x] if x <= 0]"},
        "KernelSession: D differentiates open pieces but preserves an unresolved boundary derivative");
    tests.expectEqual(
        evaluateAndFormat(symbolicCoreSession,
            "D[cases[x^2 if x>=0;-x if x<0],x]"),
        std::string{"cases[D[cases[x^2 if x >= 0; -x if x < 0], x] if x == 0; 2x if x >= 0; -1 if x < 0]"},
        "KernelSession: D does not assign a derivative at an unproved closed piecewise boundary");
    tests.expectEqual(
        evaluateAndFormat(symbolicCoreSession,
            "D[cases[x if x>0;-x if x<0;0],x]"),
        std::string{"cases[D[cases[x if x > 0; -x if x < 0; 0], x] if x == 0; 1 if x > 0; -1 if x < 0]"},
        "KernelSession: D does not differentiate an explicit default across strict piecewise boundaries");
    tests.expectEqual(
        evaluateAndFormat(symbolicCoreSession,
            "D[cases[x^2 if x>=0;0],x]"),
        std::string{"cases[2x if x >= 0; 0]"},
        "KernelSession: D proves the differentiable quadratic join with a zero default");
    {
        kernel::KernelSession boundarySession;
        static_cast<void>(boundarySession.evaluate("p:=D[cases[x^2 if x>=0;0],x]"));
        static_cast<void>(boundarySession.evaluate("x:=0"));
        tests.expectEqual(evaluateAndFormat(boundarySession, "p"), std::string{"0"},
            "KernelSession: the proven quadratic join has derivative zero at the boundary");
    }
    tests.expectEqual(
        evaluateAndFormat(symbolicCoreSession, "simplify[sqrt[x^2],x>1]"),
        std::string{"x"},
        "KernelSession: rational affine assumptions propagate a positive lower bound");
    tests.expectEqual(
        evaluateAndFormat(symbolicCoreSession, "simplify[sign[log[x]],x>1]"),
        std::string{"1"},
        "KernelSession: assumptions propagate the positive sign of log above one");
    tests.expectEqual(
        evaluateAndFormat(symbolicCoreSession, "simplify[sign[log[x]],{x>0,x<1}]"),
        std::string{"-1"},
        "KernelSession: assumptions propagate the negative sign of log between zero and one");
    tests.expectEqual(
        evaluateAndFormat(symbolicCoreSession, "simplify[1/log[x]-1/log[x],x>1]"),
        std::string{"0"},
        "KernelSession: log sign knowledge proves the reciprocal denominator nonzero");
    tests.expectEqual(
        evaluateAndFormat(symbolicCoreSession, "D[normal[series[exp[x],{x,0,5}]],x]"),
        std::string{"1+x+x^2/2+x^3/6+x^4/24"},
        "KernelSession: D materializes an explicitly normalized Series before differentiation");
    tests.expectEqual(
        evaluateAndFormat(symbolicCoreSession,
            "fullSimplify[D[normal[series[exp[x],{x,0,5}]],x]-normal[D[series[exp[x],{x,0,5}],x]]]"),
        std::string{"0"},
        "KernelSession: derivative of Normal[Series] agrees with Normal of the Series derivative");
    tests.expectEqual(
        evaluateAndFormat(symbolicCoreSession,
            "fullSimplify[1/(1-x)-1/(1-x),x<1]"),
        std::string{"0"},
        "KernelSession: rational affine assumptions prove shifted denominators nonzero");
    tests.expectEqual(
        evaluateAndFormat(symbolicCoreSession,
            "simplify[sqrt[(2x-3)^2],x>2]"),
        std::string{"2x-3"},
        "KernelSession: rational affine assumptions propagate through scaled affine forms");
    tests.expectEqual(
        evaluateAndFormat(symbolicCoreSession,
            "integrate[cases[x if a>0;x^2 if a<=0],x]"),
        std::string{"cases[x^2/2 if a > 0; x^3/3 if a <= 0]"},
        "KernelSession: integrate distributes over cases with variable-independent predicates");
    tests.expectEqual(
        evaluateAndFormat(symbolicCoreSession,
            "integrate[cases[x if x>0;x^2 if x<=0],x]"),
        std::string{"integrate[cases[x if x > 0; x^2 if x <= 0], x]"},
        "KernelSession: integrate preserves cases whose boundaries depend on the integration variable");
    tests.expectEqual(
        evaluateAndFormat(symbolicCoreSession,
            "limit[cases[sin[x]/x if a>0;(1-cos[x])/x^2 if a<=0],x,0]"),
        std::string{"cases[1 if a > 0; 1/2 if a <= 0]"},
        "KernelSession: limit distributes over cases with variable-independent predicates");
    tests.expectEqual(
        evaluateAndFormat(symbolicCoreSession,
            "limit[cases[sin[x]/x if x>0;(1-cos[x])/x^2 if x<=0],x,0]"),
        std::string{"Indeterminate"},
        "KernelSession: two-sided cases limits compare directional branches without evaluating singular values at the point");
    tests.expectEqual(
        evaluateAndFormat(symbolicCoreSession,
            "groebnerBasis[{x y-1,y^2-x},{x,y},Lex]"),
        std::string{"{x-y^2, y^3-1}"},
        "KernelSession: Groebner basis supports exact Lex elimination over Q[x,y]");
    tests.expectEqual(
        evaluateAndFormat(symbolicCoreSession,
            "groebnerBasis[{x y-1,y^2-x},{x,y},GrevLex]"),
        std::string{"{-y+x^2, -1+x y, -x+y^2}"},
        "KernelSession: Groebner basis supports GrevLex independently of Lex");
    tests.expectEqual(
        evaluateAndFormat(symbolicCoreSession,
            "polynomialReduce[x^2+y^2,{x-y,y^2-1},{x,y},Lex]"),
        std::string{"{{x+y, 2}, 2}"},
        "KernelSession: multivariate polynomialReduce returns exact quotients and remainder");
    tests.expectEqual(
        evaluateAndFormat(symbolicCoreSession,
            "polynomialReduce[x y-1,groebnerBasis[{x y-1,y^2-x},{x,y},Lex],{x,y},Lex]"),
        std::string{"{{y, 1}, 0}"},
        "KernelSession: polynomialReduce composes directly with a held Groebner basis call");
    tests.expectEqual(
        evaluateAndFormat(symbolicCoreSession,
            "groebnerBasis[groebnerBasis[{x y-1,y^2-x},{x,y},Lex],{x,y},Lex]"),
        std::string{"{x-y^2, y^3-1}"},
        "KernelSession: reduced Groebner basis is idempotent through direct call composition");
    tests.expectEqual(
        evaluateAndFormat(symbolicCoreSession,
            "groebnerBasis[{x-y,y-z,z^2-1},{x,y,z},Lex]"),
        std::string{"{x-z, y-z, z^2-1}"},
        "KernelSession: Groebner basis is general beyond two variables");
    tests.expectEqual(
        evaluateAndFormat(symbolicCoreSession,
            "solve[{x+y==3,x y==2},{x,y}]"),
        std::string{"{{x == 1, y == 2}, {x == 2, y == 1}}"},
        "KernelSession: nonlinear polynomial Solve uses exact Groebner elimination");
    tests.expectEqual(
        evaluateAndFormat(symbolicCoreSession,
            "solve[{x-y^2==0,y^3-1==0},{x,y}]"),
        std::string{"{{x == 1, y == 1}, {x == (-1/2+I sqrt[3]/2)^2, y == -1/2+I sqrt[3]/2}, {x == (-1/2-I sqrt[3]/2)^2, y == -1/2-I sqrt[3]/2}}"},
        "KernelSession: polynomial Solve carries algebraic roots through a shape-position basis");
    tests.expectEqual(
        evaluateAndFormat(symbolicCoreSession,
            "solve[{x-y==0,y-z==0,z^2==1},{x,y,z}]"),
        std::string{"{{x == 1, y == 1, z == 1}, {x == -1, y == -1, z == -1}}"},
        "KernelSession: polynomial Solve handles a three-variable zero-dimensional shape basis");
    tests.expectEqual(
        evaluateAndFormat(symbolicCoreSession,
            "N[solve[{x^3-3x^2-y+1==0,-x^2+y^2-1==0},{x,y}],10]"),
        std::string{"{{x == -0.7746228995, y == -1.264927127}, {x == 0.0, y == 1.0}, {x == 1.185885346, y == -1.551233076}, {x == 2.360409337, y == -2.563499998}, {x == 3.228328216, y == 3.37966020}}"},
        "KernelSession: bivariate polynomial Solve retries the alternate Lex projection when the requested order is not in shape position");
    tests.expectEqual(
        evaluateAndFormat(symbolicCoreSession,
            "N[solve[{x^3-3x^2-y+1==0,-x^2+y^2-1==0},{x,y},Real],10]"),
        std::string{"{{x == -0.7746228995, y == -1.264927127}, {x == 0.0, y == 1.0}, {x == 1.185885346, y == -1.551233076}, {x == 2.360409337, y == -2.563499998}, {x == 3.228328216, y == 3.37966020}}"},
        "KernelSession: Real bivariate polynomial Solve isolates the eliminant directly on the real axis");
    tests.expectEqual(
        evaluateAndFormat(symbolicCoreSession, "solve[{x y==0},{x,y}]"),
        std::string{"{x == 0 where y in Complex, y == 0 where x in Complex}"},
        "KernelSession: factored positive-dimensional polynomial systems split into complete free-variable branches");
    tests.expectEqual(
        evaluateAndFormat(symbolicCoreSession, "solve[{x^2-y^2==0},{x,y}]"),
        std::string{"{x == y where y in Complex, x == -y where y in Complex}"},
        "KernelSession: polynomial factorization exposes positive-dimensional linear components");
    tests.expectEqual(
        evaluateAndFormat(symbolicCoreSession, "solve[{x y==1},{x,y}]"),
        std::string{"{y == 1/x where x in Complex if x != 0}"},
        "KernelSession: one-equation polynomial systems project onto a low-degree variable with a free parameter");
    tests.expectEqual(
        evaluateAndFormat(symbolicCoreSession, "solve[{x y==1},{x,y},Real]"),
        std::string{"{y == 1/x where x in Real if x != 0}"},
        "KernelSession: Real linear projection preserves the nonzero free-parameter domain");
    tests.expectEqual(
        evaluateAndFormat(symbolicCoreSession, "solve[{x^2+y^2==1},{x,y},Real]"),
        std::string{"{y == sqrt[1-x^2] where x in Real if x >= -1 && x <= 1, y == -sqrt[1-x^2] where x in Real if x >= -1 && x <= 1}"},
        "KernelSession: Real quadratic projection derives the exact interval of a free parameter");
    tests.expectEqual(
        evaluateAndFormat(symbolicCoreSession, "solve[{y^2-x==0},{x,y},Real]"),
        std::string{"{y == sqrt[x] where x in Real if x >= 0, y == -sqrt[x] where x in Real if x >= 0}"},
        "KernelSession: Real quadratic projection keeps a one-sided radicand domain");
    tests.expectEqual(
        evaluateAndFormat(symbolicCoreSession, "solve[{x^2+y^2+z^2==1},{x,y,z},Real]"),
        std::string{"{z == sqrt[1-x^2-y^2] where x in Real, y in Real if -x^2-y^2 >= -1, z == -sqrt[1-x^2-y^2] where x in Real, y in Real if -x^2-y^2 >= -1}"},
        "KernelSession: Real quadratic projection preserves a multivariate semialgebraic parameter domain");
    tests.expectEqual(
        evaluateAndFormat(symbolicCoreSession,
            "solve[{z-x-y==0,x^2+y^2==1},{x,y,z},Real]"),
        std::string{"{{y == sqrt[1-x^2], z == x+sqrt[1-x^2]} where x in Real if x >= -1 && x <= 1, {y == -sqrt[1-x^2], z == x-sqrt[1-x^2]} where x in Real if x >= -1 && x <= 1}"},
        "KernelSession: Real positive-dimensional systems eliminate a constant-linear variable before parameter projection");
    tests.expectEqual(
        evaluateAndFormat(symbolicCoreSession,
            "solve[{z==x+y,x*y==1},{x,y,z},Real]"),
        std::string{"{{y == 1/x, z == x+1/x} where x in Real if x != 0}"},
        "KernelSession: linear elimination preserves a Real free-parameter hole from the reduced system");
    tests.expectEqual(
        evaluateAndFormat(symbolicCoreSession,
            "solve[{z==x+y,x*y==0},{x,y,z}]"),
        std::string{"{{x == 0, z == y} where y in Complex, {y == 0, z == x} where x in Complex}"},
        "KernelSession: linear elimination composes with factored positive-dimensional components");
    tests.expectEqual(
        evaluateAndFormat(symbolicCoreSession,
            "solve[{x^4+y^4==1,x^2+y^2==1},{x,y}]"),
        std::string{"{{x == 1, y == 0}, {x == -1, y == 0}, {x == 0, y == 1}, {x == 0, y == -1}}"},
        "KernelSession: non-shape zero-dimensional systems specialize exact eliminant roots recursively");
    tests.expectEqual(
        evaluateAndFormat(symbolicCoreSession,
            "solve[{x y z==1,x+y+z==3,x y+y z+z x==3},{x,y,z}]"),
        std::string{"{{x == 1, y == 1, z == 1}}"},
        "KernelSession: three-variable triangular specialization closes repeated eliminant roots");

    kernel::KernelSession failedUsageSession;
    evaluation::EvaluationLimits failedUsageLimits = failedUsageSession.evaluationLimits();
    failedUsageLimits.maxEvaluationSteps = 1;
    failedUsageSession.setEvaluationLimits(failedUsageLimits);
    static_cast<void>(evaluateError(failedUsageSession, "1+2"));
    tests.expectEqual(failedUsageSession.lastEvaluationUsage().evaluationSteps, std::size_t{1},
        "EvaluationBudget: failed request preserves usage telemetry up to the rejected operation");

    kernel::KernelSession cancelledSession;
    evaluation::EvaluationCancellationToken cancellation;
    cancellation.requestCancellation();
    error::CalcError cancellationError = [&] {
        try {
            static_cast<void>(cancelledSession.evaluate("1+2", cancellation));
        }
        catch (const error::CalcError& exception) {
            return exception;
        }
        throw std::logic_error("Expected cancellation did not stop evaluation");
    }();
    tests.expect(cancellationError.type() == error::CalcErrorType::ResourceLimit
        && std::string{cancellationError.what()}.find("cancelled by frontend") != std::string::npos,
        "EvaluationBudget: frontend cancellation uses the non-domain resource diagnostic path");

    kernel::KernelSession usageSession;
    tests.expectEqual(evaluateAndFormat(usageSession, "2+3"), std::string{"5"},
        "EvaluationBudget: telemetry probe evaluates normally");
    const evaluation::EvaluationUsage& usage = usageSession.lastEvaluationUsage();
    tests.expect(usage.evaluationSteps != 0
        && usage.generatedNodes != 0
        && usage.maximumBigIntegerBits != 0,
        "EvaluationBudget: telemetry records steps, generated nodes, and exact-number size");

    kernel::KernelSession parserBudgetSession;
    std::string hostileUnary(50'000, '-');
    hostileUnary += '1';
    tests.expect(
        evaluateError(parserBudgetSession, hostileUnary).type()
            == error::CalcErrorType::ResourceLimit,
        "KernelSession: parser resource limits stop hostile input before lowering");

    kernel::KernelSession independentReset;
    kernel::KernelSession randomControl;
    tests.expectEqual(evaluateAndFormat(independentReset, "randSeed[424242]"), std::string{"424242"},
        "KernelSession: independent reset test seeds the random stream");
    tests.expectEqual(evaluateAndFormat(randomControl, "randSeed[424242]"), std::string{"424242"},
        "KernelSession: independent reset control uses the same random seed");
    tests.expectEqual(evaluateAndFormat(independentReset, "rand[]"), evaluateAndFormat(randomControl, "rand[]"),
        "KernelSession: seeded streams agree before independent reset");
    tests.expectEqual(evaluateAndFormat(independentReset, "temporary:=17"), std::string{"17"},
        "KernelSession: independent reset test creates a temporary definition");
    independentReset.resetForIndependentEvaluation();
    tests.expectEqual(independentReset.historySize(), std::size_t{0},
        "KernelSession: independent reset clears history");
    tests.expectEqual(independentReset.inputCount(), std::size_t{0},
        "KernelSession: independent reset clears input numbering");
    tests.expectEqual(evaluateAndFormat(independentReset, "temporary"), std::string{"temporary"},
        "KernelSession: independent reset clears definitions");
    tests.expectEqual(evaluateAndFormat(independentReset, "rand[]"), evaluateAndFormat(randomControl, "rand[]"),
        "KernelSession: independent reset preserves the deterministic random stream");

    session.reset();
    tests.expectEqual(session.historySize(), std::size_t{0},
        "KernelSession: reset clears history");
    tests.expectEqual(session.inputCount(), std::size_t{0},
        "KernelSession: reset clears input numbering");
    {
        kernel::KernelSession showBraceSession;
        const auto generated = showBraceSession.evaluate("Show[table[Plot[i*x,{x,0,1}],{i,1,3}]]");
        const auto direct = showBraceSession.evaluate("Show[Plot[x,{x,0,1}],Plot[2x,{x,0,1}],Plot[3x,{x,0,1}]]");
        tests.expect(generated == direct,
            "Show expands generated graphics in table order and equals the explicit requests");
        const auto nested = showBraceSession.evaluate(
            "Show[{Plot[x,{x,0,1}],{Plot[x^2,{x,0,1}],{},ListPlot[{{0,0},{1,1}}]},Show[ParametricPlot[{t,t^2},{t,0,1}]]}]");
        const auto explicitNested = showBraceSession.evaluate(
            "Show[Plot[x,{x,0,1}],Plot[x^2,{x,0,1}],ListPlot[{{0,0},{1,1}}],ParametricPlot[{t,t^2},{t,0,1}]]");
        tests.expect(nested == explicitNested,
            "Show expands ragged braces and nested Show while preserving Plot/ListPlot payloads");
        const auto dense = showBraceSession.evaluate(
            "Show[table[Plot[(i+j)*x,{x,0,1}],{{i,1,2},{j,1,2}}]]");
        tests.expect(dense.asCall().arguments.size() == 4,
            "Show expands a dense matrix of graphics in row-major order");
        tests.expectEqual(evaluateAndFormat(showBraceSession,
            "Show[{},{Plot[x,{x,0,1}]},reshape[{}, {2,0,3}]]"),
            std::string{"Show[Plot[x, {x, 0, 1}]]"},
            "Show ignores empty brace branches without losing the first graphics request");
        const auto normalizedGenerated = showBraceSession.evaluate(
            "toNormal[Show[table[Plot[i*x,{x,0,1}],{i,1,2}]]]");
        const auto normalizedDirect = showBraceSession.evaluate(
            "toNormal[Show[Plot[x,{x,0,1}],Plot[2x,{x,0,1}]]]");
        tests.expect(normalizedGenerated == normalizedDirect,
            "table to Show toNormal matches direct graphics coordinate materialization");
        const auto equalCoordinates = showBraceSession.evaluate(
            "toNormal[Show[ListPlot[{{0,1},{1,2}}],ListPlot[{{0,3},{1,4}}]]]");
        tests.expect(equalCoordinates.isArray()
            && equalCoordinates.asArray().shape == std::vector<std::size_t>{2,2,2},
            "uniform toNormal curves are dense immediately and retain the curve axis");
        static_cast<void>(showBraceSession.evaluate(
            "storedCoordinates:=toNormal[Show[ListPlot[{{0,1},{1,2}}],ListPlot[{{0,3},{1,4}}]]]"));
        tests.expect(showBraceSession.evaluate("storedCoordinates") == equalCoordinates,
            "uniform coordinate kind and shape remain stable after storage and reevaluation");
        const auto differentCoordinates = showBraceSession.evaluate(
            "toNormal[Show[ListPlot[{{0,1},{1,2}}],ListPlot[{{0,3},{1,4},{2,5}}]]]");
        tests.expect(differentCoordinates.isList()
            && expression::commonBraceDimensions(differentCoordinates) == std::vector<std::size_t>{2},
            "different sample counts keep distinct curve arrays in a general brace");
        static_cast<void>(showBraceSession.evaluate(
            "raggedCoordinates:=toNormal[Show[ListPlot[{{0,1},{1,2}}],ListPlot[{{0,3},{1,4},{2,5}}]]]"));
        tests.expect(showBraceSession.evaluate("raggedCoordinates") == differentCoordinates,
            "ragged coordinate values remain stable after storage and reevaluation");
        const auto mixedCoordinates = showBraceSession.evaluate(
            "toNormal[Show[{ListPlot[{{0,1},{1,2}}],ParametricPlot[{t,2t},{t,0,1}],Plot[3x,{x,0,1}],ListPlot[{{2,3},{3,4}}]}]]");
        const auto individuallyOrdered = expression::braceValue({
            showBraceSession.evaluate("toNormal[ListPlot[{{0,1},{1,2}}]]"),
            showBraceSession.evaluate("toNormal[ParametricPlot[{t,2t},{t,0,1}]]"),
            showBraceSession.evaluate("toNormal[Plot[3x,{x,0,1}]]"),
            showBraceSession.evaluate("toNormal[ListPlot[{{2,3},{3,4}}]]")});
        tests.expect(mixedCoordinates == individuallyOrdered,
            "mixed Show toNormal preserves interleaved ListPlot/ParametricPlot/Plot curve order");
        tests.expectEqual(evaluateAndFormat(showBraceSession,
            "length[toNormal[Show[table[ParametricPlot[{t,i*t},{t,0,1}],{i,1,3}]]]]"),
            std::string{"3"},
            "table-generated ParametricPlot requests connect to Show and materialize all curves");
        tests.expectEqual(evaluateAndFormat(showBraceSession,
            "length[toNormal[Show[{ListPlot[{0,1}],ParametricPlot[{{t,t},{t,2t}},{t,0,1}],Plot[{x,3x},{x,0,1}]}]]]"),
            std::string{"5"},
            "mixed Show expands multi-curve requests without dropping coordinates");
        static_cast<void>(showBraceSession.evaluate("x:=7"));
        static_cast<void>(showBraceSession.evaluate("i:=99"));
        tests.expectEqual(evaluateAndFormat(showBraceSession,
            "Show[table[Plot[i*x,{x,0,1}],{i,1,2}]]"),
            std::string{"Show[Plot[x, {x, 0, 1}], Plot[2x, {x, 0, 1}]]"},
            "Show generated Plot binders and caller iterator definitions remain separate");
        static_cast<void>(showBraceSession.evaluate("counter:=0"));
        static_cast<void>(showBraceSession.evaluate(
            "Show[table[Plot[(counter:=counter+1)*x,{x,0,1}],{i,1,3}]]"));
        tests.expectEqual(evaluateAndFormat(showBraceSession,"counter"),std::string{"3"},
            "Show brace expansion does not reevaluate generated graphics payloads");
        for (const std::string_view source : {
                "Show[{}]", "Show[{{},{}}]", "Show[reshape[{}, {2,0,3}]]",
                "Show[{Plot[x,{x,0,1}],1}]", "Show[{Plot[x,{x,0,1}],{True}}]"})
            tests.expect(evaluateError(showBraceSession,source).type() == error::CalcErrorType::Type,
                "Show rejects a wholly empty collection or any non-graphics leaf");
        tests.expectEqual(evaluateAndFormat(showBraceSession,"i"),std::string{"99"},
            "Show errors leave the caller iterator definition intact");
        tests.expectEqual(evaluateAndFormat(showBraceSession,"x"),std::string{"7"},
            "Show errors restore protected Plot binder state");
        tests.expect(evaluateError(showBraceSession,
            "toNormal[Show[{Plot[x,{x,0,1},Ticks->True]},{Plot[x^2,{x,0,1},Ticks->False]}]]").type()
                == error::CalcErrorType::Domain,
            "Show brace expansion retains conflicting per-request option validation");

        for (const std::string_view source : {
                "toNormal[Show[{ListPlot[{0,1},Ticks->False],ParametricPlot[{t,t},{t,0,1},Ticks->True]}]]",
                "toNormal[Show[{Plot[x,{x,0,1},AspectRatio->1],ListPlot[{0,1},AspectRatio->2]}]]",
                "toNormal[Show[{ListPlot[{0,1},AspectRatio->0],ParametricPlot[{t,t},{t,0,1}]}]]",
                "Export[Show[{ListPlot[{0,1},Ticks->False],ParametricPlot[{t,t},{t,0,1},Ticks->True]}],\"mmcal_show_conflicting.svg\"]",
                "Export[Show[{ParametricPlot[{t,t},{t,0,1},AspectRatio->1],ListPlot[{0,1},AspectRatio->2]}],\"mmcal_show_conflicting.svg\"]"})
            tests.expect(evaluateError(showBraceSession, source).type() == error::CalcErrorType::Domain,
                "mixed Show consumers agree on conflicting or invalid global view options");

        const std::filesystem::path svgPath{"mmcal_show_braces_export_test.svg"};
        const std::filesystem::path pdfPath{"mmcal_show_braces_export_test.pdf"};
        static_cast<void>(showBraceSession.evaluate(
            "Export[Show[table[Plot[i*x,{x,0,1}],{i,1,3}]],\"mmcal_show_braces_export_test.svg\"]"));
        const std::string svg = readFile(svgPath);
        tests.expect(svg.find("data-mmcal-id=\"1\"") != std::string::npos
            && svg.find("data-mmcal-id=\"2\"") != std::string::npos
            && svg.find("data-mmcal-id=\"3\"") != std::string::npos,
            "table to Show to SVG Export retains all three independent curves");
        static_cast<void>(showBraceSession.evaluate(
            "Export[Show[table[Plot[i*x,{x,0,1}],{i,1,2}]],\"mmcal_show_braces_export_test.pdf\"]"));
        const std::string pdf = readFile(pdfPath);
        tests.expect(pdf.find("%PDF-1.4") == 0,
            "generated Show graphics reach the shared PDF Export backend");
        const auto invalidExport = evaluateError(showBraceSession,
            "Export[Show[{Plot[x,{x,0,1}],1}],\"mmcal_show_braces_export_test.svg\"]");
        const std::string unchanged = readFile(svgPath);
        tests.expect(invalidExport.type() == error::CalcErrorType::Type && unchanged == svg,
            "invalid Show leaves cannot overwrite an existing export");
        static_cast<void>(showBraceSession.evaluate(
            "Export[Show[{ListPlot[{{0,1},{1,2}},AspectRatio->1,Ticks->False],ParametricPlot[{t,2t},{t,0,1}],Plot[3x,{x,0,1}],ListPlot[{{2,3},{3,4}}]}],\"mmcal_show_braces_export_test.svg\"]"));
        const std::string mixedSvg = readFile(svgPath);
        const auto firstCurve = mixedSvg.find("data-mmcal-kind=\"point\" data-mmcal-id=\"1\"");
        const auto secondCurve = mixedSvg.find("data-mmcal-kind=\"curve\" data-mmcal-id=\"2\"");
        const auto thirdCurve = mixedSvg.find("data-mmcal-kind=\"curve\" data-mmcal-id=\"3\"");
        const auto fourthCurve = mixedSvg.find("data-mmcal-kind=\"point\" data-mmcal-id=\"4\"");
        tests.expect(firstCurve != std::string::npos && secondCurve != std::string::npos
            && thirdCurve != std::string::npos && fourthCurve != std::string::npos
            && secondCurve < thirdCurve && firstCurve < fourthCurve,
            "mixed Show SVG curve and point IDs reflect the original family order");
        tests.expect(mixedSvg.find("width=\"150mm\" height=\"150mm\"") != std::string::npos
            && mixedSvg.find("data-mmcal-kind=\"tick\"") == std::string::npos,
            "mixed Show export inherits the first ListPlot viewport and disabled ticks");
        static_cast<void>(showBraceSession.evaluate(
            "Export[Show[table[ParametricPlot[{t,i*t^2},{t,0,1}],{i,1,2}]],\"mmcal_show_braces_export_test.pdf\"]"));
        const std::string parametricPdf = readFile(pdfPath);
        tests.expect(parametricPdf.find("%PDF-1.4") == 0,
            "table-generated ParametricPlot Show reaches the PDF backend with exact curve geometry");
    }

}

} // namespace mmcal::tests
