#include "export_service_tests.hpp"
#include "../../version.h"

#include "engine/engine_protocol.hpp"
#include "engine/export_service.hpp"
#include "engine/geometry_service.hpp"
#include "test_framework.hpp"

#include <chrono>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <string>

namespace mmcal::tests {
namespace {

engine::Frame exportTwoCrossingFunctions(
    engine::ExportService& service, std::uint8_t format,
    const std::filesystem::path& destination) {
    engine::PayloadWriter writer;
    const auto utf8Destination = destination.u8string();
    writer.writeString(std::string(utf8Destination.begin(), utf8Destination.end()));
    writer.writeU8(format);
    writer.writeF64(-2.0);
    writer.writeF64(2.0);
    writer.writeF64(-2.0);
    writer.writeF64(2.0);
    writer.writeF64(100.0);
    writer.writeF64(100.0);
    writer.writeU16(100);
    writer.writeU8(0); // radians
    writer.writeU8(0); // no grid
    writer.writeU8(0); // no axes
    writer.writeF64(96.0);
    writer.writeU8(2); // antialiasing
    writer.writeU8(0); // white background
    writer.writeU8(0); // preserve curve colors
    writer.writeU32(2);
    for (const auto index : {0, 1}) {
        writer.writeU8(0); // Cartesian Function
        writer.writeU64(index + 1);
        writer.writeU32(index == 0 ? 0xffff0000u : 0xff0000ffu);
        writer.writeString(index == 0 ? "x" : "-x");
        writer.writeString("x");
    }
    if (format == 2) {
        writer.writeString("mmPlot " MMCAL_VERSION_STRING);
        writer.writeU32(0); // no independent hole markers
    }
    evaluation::EvaluationCancellationToken cancellation;
    return service.exportGraphics(format + 1, writer.bytes(), cancellation);
}

engine::Frame exportHoleMarker(
    engine::ExportService& service,
    const std::filesystem::path& destination) {
    engine::PayloadWriter writer;
    const auto utf8Destination = destination.u8string();
    writer.writeString(std::string(utf8Destination.begin(), utf8Destination.end()));
    writer.writeU8(0); // SVG
    writer.writeF64(-2.0); writer.writeF64(2.0);
    writer.writeF64(-2.0); writer.writeF64(2.0);
    writer.writeF64(100.0); writer.writeF64(100.0);
    writer.writeU16(100);
    writer.writeU8(0); writer.writeU8(0); writer.writeU8(0);
    writer.writeF64(96.0);
    writer.writeU8(2); writer.writeU8(0); writer.writeU8(0);
    writer.writeU32(1);
    writer.writeU8(2); // geometry
    writer.writeU64(3);
    writer.writeU32(0xffcc5500u);
    writer.writeString("");
    writer.writeU32(1);
    writer.writeU64(3);
    evaluation::EvaluationCancellationToken cancellation;
    return service.exportGraphics(3, writer.bytes(), cancellation);
}

std::string readFile(const std::filesystem::path& path) {
    std::ifstream stream{path, std::ios::binary};
    return {std::istreambuf_iterator<char>{stream}, std::istreambuf_iterator<char>{}};
}

} // namespace

void runExportServiceTests(TestRunner& tests) {
    engine::GeometryService geometry;
    engine::ExportService service{geometry};
    const auto unique = std::chrono::steady_clock::now().time_since_epoch().count();
    const auto temporary = std::filesystem::temp_directory_path()
        / ("mmcal-export-" + std::to_string(unique));
    const auto svgPath = temporary.string() + ".svg";
    const auto pdfPath = temporary.string() + ".pdf";
    const auto holePath = temporary.string() + "-hole.svg";

    const auto svgResult = exportTwoCrossingFunctions(service, 0, svgPath);
    const auto svg = readFile(svgPath);
    tests.expect(svgResult.type == engine::MessageType::ExportGraphicsResult
            && svg.find("d=\"M0 100 L50 50 L100 0 \" stroke=\"#ff0000\"") != std::string::npos
            && svg.find("d=\"M0 0 L50 50 L100 100 \" stroke=\"#0000ff\"") != std::string::npos,
        "mmPlot export preserves the shared Cartesian intersection vertex and per-object colors");

    const auto pdfResult = exportTwoCrossingFunctions(service, 2, pdfPath);
    const auto pdf = readFile(pdfPath);
    tests.expect(pdfResult.type == engine::MessageType::ExportGraphicsResult
            && pdf.find("/Creator (mmPlot " MMCAL_VERSION_STRING ")") != std::string::npos
            && pdf.find("<xmp:CreatorTool>mmPlot " MMCAL_VERSION_STRING "</xmp:CreatorTool>") != std::string::npos
            && pdf.find("/Producer (mmCal " MMCAL_VERSION_STRING " PDF Plotter)") != std::string::npos,
        "mmPlot PDF export brands Info and XMP Creator while retaining mmCal PDF Producer");

    engine::PayloadWriter mutation;
    mutation.writeU8(1); // independent free point
    mutation.writeU64(3);
    mutation.writeString("0");
    mutation.writeString("0");
    const auto added = geometry.mutate(4, mutation.bytes());
    const auto holeResult = exportHoleMarker(service, holePath);
    const auto hole = readFile(holePath);
    tests.expect(added.type == engine::MessageType::GeometryMutationResult
            && holeResult.type == engine::MessageType::ExportGraphicsResult
            && hole.find("<circle cx=\"50\" cy=\"50\"") != std::string::npos
            && hole.find("stroke=\"#cc5500\"") != std::string::npos
            && hole.find("fill=\"#ffffff\"") != std::string::npos,
        "mmPlot independent hole marker exports as a white centered circle with colored outline");

    std::error_code ignored;
    std::filesystem::remove(svgPath, ignored);
    std::filesystem::remove(pdfPath, ignored);
    std::filesystem::remove(holePath, ignored);
}

} // namespace mmcal::tests
