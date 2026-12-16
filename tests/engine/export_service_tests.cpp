#include "export_service_tests.hpp"
#include "../../version.h"

#include "engine/engine_protocol.hpp"
#include "engine/export_service.hpp"
#include "engine/geometry_service.hpp"
#include "graphics/graphics_scene.hpp"
#include "test_framework.hpp"
#include "test_working_directory.hpp"

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <sstream>
#include <string>
#include <vector>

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
    writer.writeU8(0); // Radians.
    writer.writeU8(0); // No grid.
    writer.writeU8(0); // No axes.
    writer.writeF64(96.0);
    writer.writeU8(2); // Antialiasing.
    writer.writeU8(0); // White background.
    writer.writeU8(0); // Preserve curve colors.
    writer.writeU32(2);
    for (const auto index : {0, 1}) {
        writer.writeU8(0); // Cartesian Function.
        writer.writeU64(index + 1);
        writer.writeU32(index == 0 ? 0xffff0000u : 0xff0000ffu);
        writer.writeString(index == 0 ? "x" : "-x");
        writer.writeString("x");
    }
    if (format == 2) {
        writer.writeString("mmPlot " MMCAL_VERSION_STRING);
        writer.writeU32(0); // No independent hole markers.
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
    writer.writeU8(0); // SVG format.
    writer.writeF64(-2.0); writer.writeF64(2.0);
    writer.writeF64(-2.0); writer.writeF64(2.0);
    writer.writeF64(100.0); writer.writeF64(100.0);
    writer.writeU16(100);
    writer.writeU8(0); writer.writeU8(0); writer.writeU8(0);
    writer.writeF64(96.0);
    writer.writeU8(2); writer.writeU8(0); writer.writeU8(0);
    writer.writeU32(1);
    writer.writeU8(2); // Geometry figure.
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

engine::Frame exportOffGridIntersections(
    engine::ExportService& service, const std::filesystem::path& destination) {
    engine::PayloadWriter writer;
    const auto utf8Destination = destination.u8string();
    writer.writeString(std::string(utf8Destination.begin(), utf8Destination.end()));
    writer.writeU8(0); // SVG format.
    writer.writeF64(-17.5); writer.writeF64(14.5);
    writer.writeF64(-9.0); writer.writeF64(10.0);
    writer.writeF64(150.0); writer.writeF64(88.0);
    writer.writeU16(100);
    writer.writeU8(0); writer.writeU8(0); writer.writeU8(0);
    writer.writeF64(96.0);
    writer.writeU8(2); writer.writeU8(0); writer.writeU8(0);
    const std::vector<std::string> sources{
        "x+1", "-.5x+4", "4-x/2", "x^3-x+3", "sin[x]"};
    writer.writeU32(static_cast<std::uint32_t>(sources.size()));
    for (std::size_t i = 0; i < sources.size(); ++i) {
        writer.writeU8(0);
        writer.writeU64(i + 1);
        writer.writeU32(0xff000000u);
        writer.writeString(sources[i]);
        writer.writeString("x");
    }
    evaluation::EvaluationCancellationToken cancellation;
    return service.exportGraphics(5, writer.bytes(), cancellation);
}

std::vector<graphics::GraphicsPointMm> svgLineVertices(
    const std::string& svg, std::uint64_t curveId) {
    const auto semantic = svg.find("data-mmcal-kind=\"curve\" data-mmcal-id=\""
        + std::to_string(curveId) + "\"");
    if (semantic == std::string::npos)
        return {};
    const auto path = svg.rfind("<path ", semantic);
    if (path == std::string::npos)
        return {};
    const auto start = svg.find("d=\"", path);
    const auto end = start == std::string::npos ? std::string::npos : svg.find('"', start + 3);
    if (end == std::string::npos || end > semantic)
        return {};
    std::istringstream commands{svg.substr(start + 3, end - start - 3)};
    std::vector<graphics::GraphicsPointMm> vertices;
    char command;
    while (commands >> command) {
        graphics::GraphicsPointMm point;
        if ((command != 'M' && command != 'L') || !(commands >> point.xMm >> point.yMm))
            return {};
        vertices.push_back(point);
    }
    return vertices;
}

} // namespace

void runExportServiceTests(TestRunner& tests) {
    const TestWorkingDirectory workspace{tests};
    engine::GeometryService geometry;
    engine::ExportService service{geometry};
    const auto directory = std::filesystem::current_path();
    const auto svgPath = directory / "crossing.svg";
    const auto pdfPath = directory / "crossing.pdf";
    const auto holePath = directory / "hole.svg";
    const auto precisePath = directory / "precise.svg";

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
    mutation.writeU8(1); // Independent free point.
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

    // Check lines with approximate on-axis vertices away from intersections and duplicate plots of the same expression.
    const auto preciseResult = exportOffGridIntersections(service, precisePath);
    const auto preciseSvg = readFile(precisePath);
    bool straight = preciseResult.type == engine::MessageType::ExportGraphicsResult;
    bool shared = straight;
    for (std::uint64_t id = 1; id <= 3; ++id) {
        const auto vertices = svgLineVertices(preciseSvg, id);
        straight = straight && vertices.size() >= 3;
        bool foundIntersection = false;
        for (const auto& point : vertices) {
            const double x = point.xMm * 32.0 / 150.0 - 17.5;
            const double y = id == 1 ? x + 1.0 : 4.0 - x / 2.0;
            const double expectedY = (10.0 - y) * 88.0 / 19.0;
            straight = straight && std::abs(point.yMm - expectedY) < 1.0e-9;
            foundIntersection = foundIntersection
                || (std::abs(x - 2.0) < 1.0e-9
                    && std::abs(point.yMm - 7.0 * 88.0 / 19.0) < 1.0e-9);
        }
        shared = shared && foundIntersection;
    }
    tests.expect(straight,
        "mmPlot SVG export keeps affine paths collinear at off-grid curve and axis intersections");
    tests.expect(shared,
        "mmPlot SVG export retains the accurate shared intersection of duplicate affine functions");
}

} // namespace mmcal::tests
