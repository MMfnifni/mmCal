#include "export_service.hpp"

#include "error/error_message.hpp"
#include "graphics/graphics_backend.hpp"
#include "graphics/graphics_scene.hpp"
#include "mathematics/angle.hpp"
#include "numeric/big_float.hpp"
#include "numeric/big_int.hpp"
#include "plot/plot_axis_layout.hpp"
#include "plot/plot_graphics_lowering.hpp"
#include "plot/plot_pipeline.hpp"
#include "plot/plot_request.hpp"
#include "plot/plot_view_transform.hpp"
#include "symbols/symbol_registry.hpp"

#include <algorithm>
#include <bit>
#include <charconv>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <limits>
#include <optional>
#include <string>
#include <string_view>
#include <system_error>
#include <utility>
#include <variant>
#include <vector>

#ifdef _WIN32
#define NOMINMAX
#include <windows.h>
#endif

namespace mmcal::engine {
namespace {

using graphics::GraphicsCircleNode;
using graphics::GraphicsColor;
using graphics::GraphicsEllipseNode;
using graphics::GraphicsFillStyle;
using graphics::GraphicsFormat;
using graphics::GraphicsLineTo;
using graphics::GraphicsMoveTo;
using graphics::GraphicsNode;
using graphics::GraphicsPathNode;
using graphics::GraphicsPointMm;
using graphics::GraphicsRectMm;
using graphics::GraphicsRenderOptions;
using graphics::GraphicsSemanticKind;
using graphics::GraphicsStrokeStyle;

constexpr double kCurveStrokeWidthMm = 1.75 * 25.4 / 96.0;
constexpr double kGridStrokeWidthMm = 1.0 * 25.4 / 96.0;
constexpr double kAxisStrokeWidthMm = 1.25 * 25.4 / 96.0;
constexpr double kPointRadiusMm = 4.0 * 25.4 / 96.0;
constexpr double kEndpointDiameterMm = 7.0 * 25.4 / 96.0;
constexpr double kGridTargetSpacingMm = 80.0 * 25.4 / 96.0;

struct ExportObject final {
    enum class Kind : std::uint8_t { Function = 0, Parametric = 1, Geometry = 2 };

    Kind kind = Kind::Function;
    std::uint64_t id = 0;
    GraphicsColor color;
    std::string expression;
    std::string variable;
    std::string xExpression;
    std::string yExpression;
    std::string parameter;
    std::string lower;
    std::string upper;
    bool holeMarker = false;
};

struct ExportRequest final {
    std::string destinationUtf8;
    GraphicsFormat format = GraphicsFormat::Svg;
    double xMinimum = 0.0;
    double xMaximum = 0.0;
    double yMinimum = 0.0;
    double yMaximum = 0.0;
    double widthMm = 150.0;
    double heightMm = 100.0;
    std::uint16_t plotPoints = 100;
    mathematics::AngleUnit angleUnit = mathematics::AngleUnit::Radian;
    bool showGrid = true;
    bool showAxes = true;
    bool blackOnWhite = false;
    GraphicsRenderOptions renderOptions;
    std::vector<ExportObject> objects;
};

[[nodiscard]] GraphicsColor decodeColor(std::uint32_t argb) noexcept {
    return GraphicsColor{
        static_cast<std::uint8_t>((argb >> 16) & 0xffu),
        static_cast<std::uint8_t>((argb >> 8) & 0xffu),
        static_cast<std::uint8_t>(argb & 0xffu),
        static_cast<std::uint8_t>((argb >> 24) & 0xffu)};
}

[[nodiscard]] GraphicsColor blackWithSameAlpha(GraphicsColor color) noexcept {
    return GraphicsColor{0, 0, 0, color.alpha};
}

[[nodiscard]] GraphicsColor flattenAgainstWhite(GraphicsColor color) noexcept {
    if (color.alpha == 255)
        return color;
    const auto blend = [alpha = static_cast<unsigned>(color.alpha)](std::uint8_t channel) {
        const unsigned value = static_cast<unsigned>(channel) * alpha
            + 255u * (255u - alpha);
        return static_cast<std::uint8_t>((value + 127u) / 255u);
    };
    return GraphicsColor{blend(color.red), blend(color.green), blend(color.blue), 255};
}

[[nodiscard]] ExportRequest decodeExportRequest(std::span<const std::uint8_t> payload) {
    PayloadReader reader{payload};
    ExportRequest request;
    request.destinationUtf8 = reader.readString();
    switch (reader.readU8()) {
    case 0: request.format = GraphicsFormat::Svg; break;
    case 1: request.format = GraphicsFormat::Eps; break;
    case 2: request.format = GraphicsFormat::Pdf; break;
    case 3: request.format = GraphicsFormat::Png; break;
    case 4: request.format = GraphicsFormat::Webp; break;
    default: throw ProtocolError{"Invalid graphics export format"};
    }
    request.xMinimum = reader.readF64();
    request.xMaximum = reader.readF64();
    request.yMinimum = reader.readF64();
    request.yMaximum = reader.readF64();
    request.widthMm = reader.readF64();
    request.heightMm = reader.readF64();
    request.plotPoints = reader.readU16();
    switch (reader.readU8()) {
    case 0: request.angleUnit = mathematics::AngleUnit::Radian; break;
    case 1: request.angleUnit = mathematics::AngleUnit::Degree; break;
    case 2: request.angleUnit = mathematics::AngleUnit::Gradian; break;
    default: throw ProtocolError{"Invalid graphics export angle unit"};
    }
    request.showGrid = reader.readU8() != 0;
    request.showAxes = reader.readU8() != 0;
    request.renderOptions.raster.dpi = reader.readF64();
    request.renderOptions.raster.antialiasing = reader.readU8();
    switch (reader.readU8()) {
    case 0: request.renderOptions.raster.background = graphics::RasterBackground::White; break;
    case 1: request.renderOptions.raster.background = graphics::RasterBackground::None; break;
    default: throw ProtocolError{"Invalid graphics export background"};
    }
    request.blackOnWhite = reader.readU8() != 0;

    const std::uint32_t objectCount = reader.readU32();
    request.objects.reserve(objectCount);
    for (std::uint32_t i = 0; i < objectCount; ++i) {
        ExportObject object;
        const auto kind = reader.readU8();
        if (kind > static_cast<std::uint8_t>(ExportObject::Kind::Geometry))
            throw ProtocolError{"Invalid graphics export object kind"};
        object.kind = static_cast<ExportObject::Kind>(kind);
        object.id = reader.readU64();
        object.color = decodeColor(reader.readU32());
        if (request.blackOnWhite)
            object.color = blackWithSameAlpha(object.color);
        if (request.format == GraphicsFormat::Pdf || request.format == GraphicsFormat::Eps)
            object.color = flattenAgainstWhite(object.color);
        switch (object.kind) {
        case ExportObject::Kind::Function:
            object.expression = reader.readString();
            object.variable = reader.readString();
            if (object.expression.empty() || object.variable.empty())
                throw ProtocolError{"Export Function source must not be empty"};
            break;
        case ExportObject::Kind::Parametric:
            object.xExpression = reader.readString();
            object.yExpression = reader.readString();
            object.parameter = reader.readString();
            object.lower = reader.readString();
            object.upper = reader.readString();
            if (object.xExpression.empty() || object.yExpression.empty() || object.parameter.empty()
                || object.lower.empty() || object.upper.empty())
                throw ProtocolError{"Export Parametric source must not be empty"};
            break;
        case ExportObject::Kind::Geometry:
            break;
        }
        request.objects.push_back(std::move(object));
    }
    if (!reader.empty()) {
        const std::string creator = reader.readString();
        if (!creator.empty()) {
            if (request.format != GraphicsFormat::Pdf || creator.size() > 128
                || std::any_of(creator.begin(), creator.end(), [](unsigned char ch) {
                    return ch < 32 || ch > 126;
                }))
                throw ProtocolError{"Invalid PDF creator tool"};
            request.renderOptions.pdf.creatorTool = creator;
        }
        const std::uint32_t holeCount = reader.readU32();
        if (holeCount > request.objects.size())
            throw ProtocolError{"Too many hole markers in graphics export"};
        for (std::uint32_t i = 0; i < holeCount; ++i) {
            const std::uint64_t id = reader.readU64();
            const auto object = std::find_if(request.objects.begin(), request.objects.end(),
                [id](const ExportObject& value) {
                    return value.id == id && value.kind == ExportObject::Kind::Geometry;
                });
            if (object == request.objects.end() || object->holeMarker)
                throw ProtocolError{"Hole marker must name one unique geometry object"};
            object->holeMarker = true;
        }
    }
    reader.requireEnd();

    if (request.destinationUtf8.empty())
        throw ProtocolError{"Graphics export destination must not be empty"};
    const bool finiteRange = std::isfinite(request.xMinimum) && std::isfinite(request.xMaximum)
        && std::isfinite(request.yMinimum) && std::isfinite(request.yMaximum);
    if (!finiteRange || !(request.xMinimum < request.xMaximum)
        || !(request.yMinimum < request.yMaximum))
        throw ProtocolError{"Graphics export requires finite increasing x/y ranges"};
    if (!(request.widthMm > 0.0) || !(request.heightMm > 0.0)
        || !std::isfinite(request.widthMm) || !std::isfinite(request.heightMm))
        throw ProtocolError{"Graphics export requires positive finite canvas dimensions"};
    if (request.widthMm > 5000.0 || request.heightMm > 5000.0)
        throw ProtocolError{"Graphics export canvas is unreasonably large"};
    if (request.plotPoints < 50 || request.plotPoints > 1024)
        throw ProtocolError{"Graphics export PlotPoints must be in the range 50..1024"};
    if (!(request.renderOptions.raster.dpi > 0.0)
        || !std::isfinite(request.renderOptions.raster.dpi)
        || request.renderOptions.raster.dpi > 9600.0)
        throw ProtocolError{"Graphics export DPI must be finite and in the range (0,9600]"};
    if (request.renderOptions.raster.antialiasing != 1
        && request.renderOptions.raster.antialiasing != 2
        && request.renderOptions.raster.antialiasing != 4)
        throw ProtocolError{"Graphics export antialiasing must be 1, 2, or 4"};
    return request;
}

[[nodiscard]] std::string doubleSource(double value) {
    char buffer[64]{};
    const auto result = std::to_chars(
        buffer, buffer + sizeof(buffer), value,
        std::chars_format::general, std::numeric_limits<double>::max_digits10);
    if (result.ec != std::errc{})
        throw ProtocolError{"Failed to encode graphics export coordinate"};
    return std::string{buffer, result.ptr};
}

[[nodiscard]] numeric::BigFloat bigFloatFromDouble(double value, std::size_t bits) {
    if (value == 0.0)
        return numeric::BigFloat::fromBigInt(numeric::BigInt{}, bits);
    const std::uint64_t raw = std::bit_cast<std::uint64_t>(value);
    const bool negative = (raw >> 63u) != 0;
    const std::uint64_t exponentBits = (raw >> 52u) & 0x7ffu;
    const std::uint64_t fraction = raw & ((std::uint64_t{1} << 52u) - 1u);
    std::uint64_t significand = fraction;
    std::int64_t exponent = 0;
    if (exponentBits == 0)
        exponent = -1074;
    else {
        significand |= std::uint64_t{1} << 52u;
        exponent = static_cast<std::int64_t>(exponentBits) - 1023 - 52;
    }
    numeric::BigInt exact = numeric::BigInt::fromUnsigned(significand);
    if (negative)
        exact = -exact;
    return numeric::BigFloat::fromDyadic(
        std::move(exact), exponent, bits, numeric::RoundingMode::NearestEven);
}

[[nodiscard]] plot::CurveRangeEstimate1D fixedRange(
    double minimum, double maximum, std::size_t precisionBits) {
    const auto lower = bigFloatFromDouble(minimum, precisionBits);
    const auto upper = bigFloatFromDouble(maximum, precisionBits);
    return plot::CurveRangeEstimate1D{
        lower, upper, lower, upper, lower, upper, 2, 0, false, false};
}

[[nodiscard]] plot::CurveViewRange2D fixedViewRange(
    const ExportRequest& request, std::size_t precisionBits) {
    return plot::CurveViewRange2D{
        fixedRange(request.xMinimum, request.xMaximum, precisionBits),
        fixedRange(request.yMinimum, request.yMaximum, precisionBits)};
}

[[nodiscard]] const char* plotStatusCode(plot::PlotPipelineStatus status) noexcept {
    switch (status) {
    case plot::PlotPipelineStatus::Success: return "Success";
    case plot::PlotPipelineStatus::EmptyRequest: return "EmptyRequest";
    case plot::PlotPipelineStatus::InvalidOptions: return "InvalidOptions";
    case plot::PlotPipelineStatus::UnsafeDiscontinuity: return "UnsafeDiscontinuity";
    case plot::PlotPipelineStatus::CompileFailed: return "CompileFailed";
    case plot::PlotPipelineStatus::SamplingFailed: return "SamplingFailed";
    case plot::PlotPipelineStatus::RangeEstimationFailed: return "RangeEstimationFailed";
    case plot::PlotPipelineStatus::ViewTransformFailed: return "ViewTransformFailed";
    case plot::PlotPipelineStatus::AdaptiveSamplingFailed: return "AdaptiveSamplingFailed";
    case plot::PlotPipelineStatus::AdaptiveSamplingResourceLimit: return "AdaptiveSamplingResourceLimit";
    case plot::PlotPipelineStatus::IntersectionFailed: return "IntersectionFailed";
    case plot::PlotPipelineStatus::SceneBuildFailed: return "SceneBuildFailed";
    case plot::PlotPipelineStatus::AxisLayoutFailed: return "AxisLayoutFailed";
    case plot::PlotPipelineStatus::GraphicsLoweringFailed: return "GraphicsLoweringFailed";
    case plot::PlotPipelineStatus::SvgRenderFailed: return "SvgRenderFailed";
    case plot::PlotPipelineStatus::DomainIntersectionFailed: return "DomainIntersectionFailed";
    case plot::PlotPipelineStatus::Cancelled: return "Cancelled";
    }
    return "Unknown";
}

[[nodiscard]] ErrorCategory calcErrorCategory(error::CalcErrorType type) noexcept {
    switch (type) {
    case error::CalcErrorType::Syntax: return ErrorCategory::Syntax;
    case error::CalcErrorType::Domain: return ErrorCategory::Domain;
    case error::CalcErrorType::Type: return ErrorCategory::Type;
    case error::CalcErrorType::Overflow: return ErrorCategory::Overflow;
    case error::CalcErrorType::Name: return ErrorCategory::Name;
    case error::CalcErrorType::Evaluation: return ErrorCategory::Evaluation;
    case error::CalcErrorType::Internal: return ErrorCategory::Internal;
    case error::CalcErrorType::ResourceLimit: return ErrorCategory::ResourceLimit;
    }
    return ErrorCategory::Internal;
}

[[nodiscard]] std::filesystem::path utf8Path(std::string_view value) {
    std::u8string text;
    text.reserve(value.size());
    for (const unsigned char ch : value)
        text.push_back(static_cast<char8_t>(ch));
    return std::filesystem::path{text};
}

[[nodiscard]] GraphicsStrokeStyle stroke(GraphicsColor color, double widthMm) {
    GraphicsStrokeStyle result;
    result.color = color;
    result.widthMm = widthMm;
    return result;
}

[[nodiscard]] GraphicsPathNode lineNode(
    GraphicsPointMm from, GraphicsPointMm to, GraphicsColor color, double widthMm) {
    GraphicsPathNode path;
    path.commands.push_back(GraphicsMoveTo{from});
    path.commands.push_back(GraphicsLineTo{to});
    path.stroke = stroke(color, widthMm);
    return path;
}

void appendBackground(graphics::GraphicsScene& scene, const ExportRequest& request) {
    if (request.renderOptions.raster.background != graphics::RasterBackground::White)
        return;

    GraphicsPathNode background;
    background.commands.push_back(GraphicsMoveTo{{0.0, 0.0}});
    background.commands.push_back(GraphicsLineTo{{request.widthMm, 0.0}});
    background.commands.push_back(GraphicsLineTo{{request.widthMm, request.heightMm}});
    background.commands.push_back(GraphicsLineTo{{0.0, request.heightMm}});
    background.commands.push_back(graphics::GraphicsClosePath{});
    background.fill = GraphicsFillStyle{GraphicsColor{255, 255, 255, 255}};
    scene.nodes.push_back(std::move(background));
}

[[nodiscard]] GraphicsPointMm mapWorld(
    const ExportRequest& request, double x, double y) noexcept {
    return {
        (x - request.xMinimum) / (request.xMaximum - request.xMinimum) * request.widthMm,
        (y - request.yMinimum) / (request.yMaximum - request.yMinimum) * request.heightMm};
}

[[nodiscard]] double niceStep(double rawStep) noexcept {
    if (!(rawStep > 0.0) || !std::isfinite(rawStep))
        return 1.0;
    const double power = std::pow(10.0, std::floor(std::log10(rawStep)));
    const double normalized = rawStep / power;
    const double factor = normalized <= 1.0 ? 1.0 : normalized <= 2.0 ? 2.0 : normalized <= 5.0 ? 5.0 : 10.0;
    return factor * power;
}

void appendGridAndAxes(graphics::GraphicsScene& scene, const ExportRequest& request) {
    const GraphicsColor grid{220, 220, 220, 255};
    const GraphicsColor axis{128, 128, 128, 255};
    const double rawXStep = (request.xMaximum - request.xMinimum)
        * kGridTargetSpacingMm / request.widthMm;
    const double rawYStep = (request.yMaximum - request.yMinimum)
        * kGridTargetSpacingMm / request.heightMm;
    const double step = niceStep(std::max(rawXStep, rawYStep));

    if (request.showGrid && step > 0.0 && std::isfinite(step)) {
        const double firstX = std::ceil(request.xMinimum / step) * step;
        std::size_t guard = 0;
        for (double x = firstX; x <= request.xMaximum + step * 1e-9 && guard < 4096; x += step, ++guard) {
            if (std::abs(x) <= step * 1e-12)
                continue;
            const double xmm = mapWorld(request, x, 0.0).xMm;
            scene.nodes.push_back(lineNode(
                {xmm, 0.0}, {xmm, request.heightMm}, grid, kGridStrokeWidthMm));
        }
        const double firstY = std::ceil(request.yMinimum / step) * step;
        guard = 0;
        for (double y = firstY; y <= request.yMaximum + step * 1e-9 && guard < 4096; y += step, ++guard) {
            if (std::abs(y) <= step * 1e-12)
                continue;
            const double ymm = mapWorld(request, 0.0, y).yMm;
            scene.nodes.push_back(lineNode(
                {0.0, ymm}, {request.widthMm, ymm}, grid, kGridStrokeWidthMm));
        }
    }

    if (!request.showAxes)
        return;
    if (request.xMinimum <= 0.0 && request.xMaximum >= 0.0) {
        const double xmm = mapWorld(request, 0.0, 0.0).xMm;
        scene.nodes.push_back(lineNode(
            {xmm, 0.0}, {xmm, request.heightMm}, axis, kAxisStrokeWidthMm));
    }
    if (request.yMinimum <= 0.0 && request.yMaximum >= 0.0) {
        const double ymm = mapWorld(request, 0.0, 0.0).yMm;
        scene.nodes.push_back(lineNode(
            {0.0, ymm}, {request.widthMm, ymm}, axis, kAxisStrokeWidthMm));
    }
}

[[nodiscard]] std::optional<GraphicsSemanticKind> semanticKind(const GraphicsNode& node) {
    return std::visit([](const auto& value) -> std::optional<GraphicsSemanticKind> {
        if (!value.semantic)
            return std::nullopt;
        return value.semantic->kind;
    }, node);
}

[[nodiscard]] bool isBlack(GraphicsColor color) noexcept {
    return color.red == 0 && color.green == 0 && color.blue == 0 && color.alpha == 255;
}

void recolorCurveNode(GraphicsNode& node, GraphicsColor color) {
    std::visit([&](auto& value) {
        if constexpr (requires { value.stroke; }) {
            if (value.stroke)
                value.stroke->color = color;
        }
        if constexpr (requires { value.fill; }) {
            if (value.fill && isBlack(value.fill->color))
                value.fill->color = color;
        }
    }, node);
}

void appendPlotCurveNodes(
    graphics::GraphicsScene& target,
    const plot::PlotScene& plotScene,
    const plot::PlotViewTransform& transform,
    const plot::PlotAxesLayout& axes,
    GraphicsColor color) {
    plot::PlotGraphicsLoweringOptions options;
    options.curveStrokeWidthMm = kCurveStrokeWidthMm;
    options.axisStrokeWidthMm = kAxisStrokeWidthMm;
    options.tickStrokeWidthMm = kGridStrokeWidthMm;
    options.endpointMarkerDiameterMm = kEndpointDiameterMm;
    options.endpointMarkerStrokeWidthMm = kCurveStrokeWidthMm;
    options.showMajorTicks = false;
    options.showMajorTickLabels = false;
    options.minimumOuterMarginMm = 0.0;

    auto lowered = plot::lowerPlotToGraphics(plotScene, axes, transform, options);
    if (!lowered || !lowered.scene)
        throw ProtocolError{"Failed to lower plot geometry for graphics export"};
    for (auto& node : lowered.scene->nodes) {
        const auto kind = semanticKind(node);
        if (!kind || (*kind != GraphicsSemanticKind::Curve
            && *kind != GraphicsSemanticKind::CurveEndpoint))
            continue;
        recolorCurveNode(node, color);
        target.nodes.push_back(std::move(node));
    }
}

[[nodiscard]] bool clipSegment(
    const ExportRequest& r,
    GeometryRenderPoint p0,
    GeometryRenderPoint p1,
    GeometryRenderPoint& out0,
    GeometryRenderPoint& out1) noexcept {
    const double dx = p1.x - p0.x;
    const double dy = p1.y - p0.y;
    double lower = 0.0;
    double upper = 1.0;
    const auto clip = [&](double p, double q) {
        constexpr double epsilon = 1e-15;
        if (std::abs(p) <= epsilon)
            return q >= 0.0;
        const double t = q / p;
        if (p < 0.0) {
            if (t > upper) return false;
            lower = std::max(lower, t);
        }
        else {
            if (t < lower) return false;
            upper = std::min(upper, t);
        }
        return lower <= upper;
    };
    if (!clip(-dx, p0.x - r.xMinimum)
        || !clip(dx, r.xMaximum - p0.x)
        || !clip(-dy, p0.y - r.yMinimum)
        || !clip(dy, r.yMaximum - p0.y))
        return false;
    out0 = {p0.x + lower * dx, p0.y + lower * dy};
    out1 = {p0.x + upper * dx, p0.y + upper * dy};
    return true;
}

[[nodiscard]] std::optional<std::pair<GeometryRenderPoint, GeometryRenderPoint>> clipInfiniteLine(
    const ExportRequest& r, GeometryRenderPoint a, GeometryRenderPoint b) {
    const double dx = b.x - a.x;
    const double dy = b.y - a.y;
    if (std::abs(dx) <= 1e-15 && std::abs(dy) <= 1e-15)
        return std::nullopt;
    std::vector<GeometryRenderPoint> hits;
    const auto add = [&](double x, double y) {
        const double eps = 1e-10 * std::max({1.0, std::abs(x), std::abs(y)});
        if (x < r.xMinimum - eps || x > r.xMaximum + eps
            || y < r.yMinimum - eps || y > r.yMaximum + eps)
            return;
        for (const auto& existing : hits) {
            if (std::abs(existing.x - x) <= eps && std::abs(existing.y - y) <= eps)
                return;
        }
        hits.push_back({x, y});
    };
    if (std::abs(dx) > 1e-15) {
        double t = (r.xMinimum - a.x) / dx;
        add(r.xMinimum, a.y + t * dy);
        t = (r.xMaximum - a.x) / dx;
        add(r.xMaximum, a.y + t * dy);
    }
    if (std::abs(dy) > 1e-15) {
        double t = (r.yMinimum - a.y) / dy;
        add(a.x + t * dx, r.yMinimum);
        t = (r.yMaximum - a.y) / dy;
        add(a.x + t * dx, r.yMaximum);
    }
    if (hits.size() < 2)
        return std::nullopt;
    double best = -1.0;
    std::pair<GeometryRenderPoint, GeometryRenderPoint> result{hits[0], hits[1]};
    for (std::size_t i = 0; i < hits.size(); ++i) {
        for (std::size_t j = i + 1; j < hits.size(); ++j) {
            const double distance = std::hypot(hits[i].x - hits[j].x, hits[i].y - hits[j].y);
            if (distance > best) {
                best = distance;
                result = {hits[i], hits[j]};
            }
        }
    }
    return result;
}

void appendGeometry(
    graphics::GraphicsScene& scene,
    const ExportRequest& request,
    const GeometryRenderSnapshot& snapshot,
    GraphicsColor color,
    bool holeMarker) {
    const GraphicsRectMm clip{0.0, 0.0, request.widthMm, request.heightMm};
    if (const auto* point = std::get_if<GeometryRenderPoint>(&snapshot.value)) {
        if (point->x < request.xMinimum || point->x > request.xMaximum
            || point->y < request.yMinimum || point->y > request.yMaximum)
            return;
        GraphicsCircleNode node;
        node.center = mapWorld(request, point->x, point->y);
        node.radiusMm = kPointRadiusMm;
        node.fill = GraphicsFillStyle{holeMarker
            ? GraphicsColor{255, 255, 255, 255} : color};
        if (holeMarker)
            node.stroke = stroke(color, kCurveStrokeWidthMm);
        node.clipRect = clip;
        scene.nodes.push_back(std::move(node));
        return;
    }
    if (const auto* segment = std::get_if<GeometryRenderSegment>(&snapshot.value)) {
        GeometryRenderPoint a, b;
        if (!clipSegment(request, segment->start, segment->end, a, b))
            return;
        auto path = lineNode(mapWorld(request, a.x, a.y), mapWorld(request, b.x, b.y), color, kCurveStrokeWidthMm);
        path.clipRect = clip;
        scene.nodes.push_back(std::move(path));
        return;
    }
    if (const auto* line = std::get_if<GeometryRenderLine>(&snapshot.value)) {
        const auto clipped = clipInfiniteLine(request, line->first, line->second);
        if (!clipped)
            return;
        auto path = lineNode(
            mapWorld(request, clipped->first.x, clipped->first.y),
            mapWorld(request, clipped->second.x, clipped->second.y),
            color, kCurveStrokeWidthMm);
        path.clipRect = clip;
        scene.nodes.push_back(std::move(path));
        return;
    }
    if (const auto* circle = std::get_if<GeometryRenderCircle>(&snapshot.value)) {
        GraphicsEllipseNode node;
        node.center = mapWorld(request, circle->center.x, circle->center.y);
        node.cosineAxis = {
            circle->radius * request.widthMm / (request.xMaximum - request.xMinimum), 0.0};
        node.sineAxis = {
            0.0, circle->radius * request.heightMm / (request.yMaximum - request.yMinimum)};
        node.stroke = stroke(color, kCurveStrokeWidthMm);
        node.clipRect = clip;
        scene.nodes.push_back(std::move(node));
    }
}

[[nodiscard]] bool atomicWrite(
    const std::filesystem::path& target,
    std::string_view bytes,
    std::uint64_t requestId,
    std::string& errorMessage) {
    std::error_code ec;
    const auto directory = target.parent_path();
    if (!directory.empty())
        std::filesystem::create_directories(directory, ec);
    if (ec) {
        errorMessage = "Failed to create export directory: " + ec.message();
        return false;
    }

    std::filesystem::path temp = target;
    temp += std::filesystem::path{".tmp-" + std::to_string(requestId)};
    {
        std::ofstream output(temp, std::ios::binary | std::ios::trunc);
        if (!output) {
            errorMessage = "Failed to open temporary export file";
            return false;
        }
        output.write(bytes.data(), static_cast<std::streamsize>(bytes.size()));
        output.flush();
        if (!output) {
            errorMessage = "Failed to write temporary export file";
            output.close();
            std::filesystem::remove(temp, ec);
            return false;
        }
    }

#ifdef _WIN32
    if (!MoveFileExW(
            temp.c_str(), target.c_str(),
            MOVEFILE_REPLACE_EXISTING | MOVEFILE_WRITE_THROUGH)) {
        const auto code = static_cast<unsigned long>(GetLastError());
        errorMessage = "Failed to replace export destination (Win32 error " + std::to_string(code) + ")";
        std::filesystem::remove(temp, ec);
        return false;
    }
#else
    std::filesystem::rename(temp, target, ec);
    if (ec) {
        errorMessage = "Failed to replace export destination: " + ec.message();
        std::filesystem::remove(temp, ec);
        return false;
    }
#endif
    return true;
}

[[nodiscard]] std::string renderStatusCode(graphics::GraphicsRenderStatus status) {
    switch (status) {
    case graphics::GraphicsRenderStatus::Success: return "Success";
    case graphics::GraphicsRenderStatus::InvalidScene: return "InvalidScene";
    case graphics::GraphicsRenderStatus::InvalidOptions: return "InvalidOptions";
    case graphics::GraphicsRenderStatus::UnsupportedFeature: return "UnsupportedFeature";
    case graphics::GraphicsRenderStatus::RenderFailed: return "RenderFailed";
    }
    return "Unknown";
}

} // namespace

Frame ExportService::exportGraphics(
    std::uint64_t requestId,
    std::span<const std::uint8_t> payload,
    const evaluation::EvaluationCancellationToken& cancellation) {
    try {
        const ExportRequest request = decodeExportRequest(payload);
        if (cancellation.cancellationRequested())
            return makeErrorFrame(requestId, ErrorDetails{
                ErrorCategory::Cancelled, "Cancelled", "Graphics export was cancelled"});

        session_.resetForIndependentEvaluation();
        session_.setDefaultAngleUnit(request.angleUnit);
        const mathematics::AngleSemantics angles{request.angleUnit};
        constexpr std::size_t precisionBits = 64;
        const auto range = fixedViewRange(request, precisionBits);
        const auto transform = plot::makePlotViewTransform(
            range, precisionBits, plot::PlotViewportMm{request.widthMm, request.heightMm});
        if (!transform)
            return makeErrorFrame(requestId, ErrorDetails{
                ErrorCategory::Plot, "Export.ViewTransformFailed", "Failed to create export view transform"});
        plot::PlotAxisLayoutOptions axisOptions;
        axisOptions.generateMajorTicks = false;
        const auto axes = plot::layoutPlotAxes(*transform, axisOptions);
        if (!axes || !axes.layout)
            return makeErrorFrame(requestId, ErrorDetails{
                ErrorCategory::Plot, "Export.AxisLayoutFailed", "Failed to create export axis layout"});

        const auto* infinity = session_.symbolRegistry().find(symbols::PredefinedSymbolId::Infinity);
        if (!infinity)
            return makeErrorFrame(requestId, ErrorDetails{
                ErrorCategory::Internal, "MissingInfinitySymbol", "Engine symbol registry has no Infinity definition"});

        graphics::GraphicsScene scene;
        scene.extent = {request.widthMm, request.heightMm};
        appendBackground(scene, request);
        appendGridAndAxes(scene, request);

        // 直交座標の函数を一括構築し，描画処理で交点の共有アンカーを精密化できるようにする。
        // 曲線の添字を元の各オブジェクトに対応させ，色と重ね順を保つ。
        std::vector<plot::PlotRequest> functionRequests;
        std::vector<const ExportObject*> functionObjects;
        const auto xMinimum = session_.parseExpression(doubleSource(request.xMinimum));
        const auto xMaximum = session_.parseExpression(doubleSource(request.xMaximum));
        const auto yMinimum = session_.parseExpression(doubleSource(request.yMinimum));
        const auto yMaximum = session_.parseExpression(doubleSource(request.yMaximum));
        for (const auto& object : request.objects) {
            if (object.kind != ExportObject::Kind::Function)
                continue;
            const auto variable = session_.parseExpression(object.variable);
            if (!variable.isSymbol())
                throw ProtocolError{"Export Function variable must be a symbol"};
            const auto expression = session_.preparePlotExpression(
                object.expression, variable.asSymbol(), &cancellation);
            std::vector<expression::Expr> expressions;
            if (expression.isArray()) {
                if (expression.asArray().rank() != 1 || expression.asArray().empty())
                    throw ProtocolError{"Export Function array must be a non-empty vector"};
                expressions = expression.asArray().materialize();
            }
            else if (expression.isList()) {
                if (expression.asList().elements.empty())
                    throw ProtocolError{"Export Function list must not be empty"};
                expressions = expression.asList().elements;
            }
            else {
                expressions.push_back(expression);
            }
            plot::PlotRequestOptions options;
            options.plotRange = plot::PlotRangeOption{yMinimum, yMaximum};
            options.plotPoints = static_cast<std::size_t>(request.plotPoints);
            for (auto& component : expressions) {
                functionRequests.push_back(plot::PlotRequest{
                    std::move(component), variable.asSymbol(), xMinimum, xMaximum, options});
                functionObjects.push_back(&object);
            }
        }
        std::optional<plot::PlotScene> jointFunctions;
        if (!functionRequests.empty()) {
            plot::PlotPipelineOptions options;
            options.viewport = {request.widthMm, request.heightMm};
            options.cancellation = &cancellation;
            options.coarseSampling.precisionBits = precisionBits;
            const auto built = plot::buildPlotGeometryPipeline(
                functionRequests, session_.builtinRegistry(), session_.mathRegistry(), angles,
                infinity->symbol, {}, options);
            if (!built) {
                const auto failedId = built.failedCurveIndex < functionObjects.size()
                    ? functionObjects[built.failedCurveIndex]->id : 0;
                return makeErrorFrame(requestId, ErrorDetails{
                    built.status == plot::PlotPipelineStatus::Cancelled
                        ? ErrorCategory::Cancelled : ErrorCategory::Plot,
                    std::string{"Export.Plot."} + plotStatusCode(built.status),
                    "Failed to build Functions for graphics export", failedId});
            }
            jointFunctions = std::move(built.output->plotScene);
        }
        std::size_t functionIndex = 0;
        for (const auto& object : request.objects) {
            if (cancellation.cancellationRequested())
                return makeErrorFrame(requestId, ErrorDetails{
                    ErrorCategory::Cancelled, "Cancelled", "Graphics export was cancelled", object.id});

            if (object.kind == ExportObject::Kind::Geometry) {
                const auto snapshot = geometryService_.renderSnapshot(object.id);
                if (!snapshot)
                    continue;
                appendGeometry(scene, request, *snapshot, object.color, object.holeMarker);
                continue;
            }

            plot::PlotPipelineOptions pipelineOptions;
            pipelineOptions.viewport = {request.widthMm, request.heightMm};
            pipelineOptions.cancellation = &cancellation;
            pipelineOptions.coarseSampling.precisionBits = precisionBits;

            if (object.kind == ExportObject::Kind::Function) {
                if (!jointFunctions || functionIndex >= jointFunctions->curves.size())
                    throw ProtocolError{"Export Function curve index is missing"};
                plot::PlotScene ownCurve;
                // 一つの式が返した複数の曲線にも，元オブジェクトの色と重ね順を適用する。
                while (functionIndex < functionObjects.size() && functionObjects[functionIndex] == &object)
                    ownCurve.curves.push_back(std::move(jointFunctions->curves[functionIndex++]));
                appendPlotCurveNodes(scene, ownCurve, *transform, *axes.layout, object.color);
                continue;
            }

            const auto parameter = session_.parseExpression(object.parameter);
            if (!parameter.isSymbol())
                throw ProtocolError{"Export Parametric parameter must be a symbol"};
            const auto xExpression = session_.preparePlotExpression(
                object.xExpression, parameter.asSymbol(), &cancellation);
            const auto yExpression = session_.preparePlotExpression(
                object.yExpression, parameter.asSymbol(), &cancellation);
            const auto lower = session_.parseExpression(object.lower);
            const auto upper = session_.parseExpression(object.upper);
            plot::PlotRequestOptions requestOptions;
            requestOptions.plotPoints = static_cast<std::size_t>(request.plotPoints);
            const plot::ParametricCurveRequest curveRequest{
                xExpression, yExpression, parameter.asSymbol(), lower, upper, std::move(requestOptions)};
            pipelineOptions.parametricViewRangeOverride = range;
            const auto built = plot::buildParametricPlotPipeline(
                curveRequest, session_.builtinRegistry(), session_.mathRegistry(), angles,
                infinity->symbol, {}, pipelineOptions);
            if (!built)
                return makeErrorFrame(requestId, ErrorDetails{
                    built.status == plot::PlotPipelineStatus::Cancelled
                        ? ErrorCategory::Cancelled : ErrorCategory::Plot,
                    std::string{"Export.ParametricPlot."} + plotStatusCode(built.status),
                    "Failed to build Parametric curve for graphics export", object.id});
            appendPlotCurveNodes(scene, built.output->plotScene, *transform, *axes.layout, object.color);
        }

        if (cancellation.cancellationRequested())
            return makeErrorFrame(requestId, ErrorDetails{
                ErrorCategory::Cancelled, "Cancelled", "Graphics export was cancelled"});

        const auto rendered = graphics::renderGraphics(scene, request.format, request.renderOptions);
        if (!rendered || !rendered.data)
            return makeErrorFrame(requestId, ErrorDetails{
                ErrorCategory::Plot,
                std::string{"Export.Render."} + renderStatusCode(rendered.status),
                "Graphics backend failed to render the export"});

        const auto path = utf8Path(request.destinationUtf8);
        std::string writeError;
        if (!atomicWrite(path, *rendered.data, requestId, writeError))
            return makeErrorFrame(requestId, ErrorDetails{
                ErrorCategory::Internal, "Export.FileWriteFailed", writeError});

        PayloadWriter writer;
        writer.writeString(request.destinationUtf8);
        writer.writeU64(static_cast<std::uint64_t>(rendered.data->size()));
        return Frame{MessageType::ExportGraphicsResult, 0, requestId, std::move(writer).takeBytes()};
    }
    catch (const error::CalcError& exception) {
        return makeErrorFrame(requestId, ErrorDetails{
            calcErrorCategory(exception.type()),
            std::string{error::calcErrorTypeName(exception.type())},
            exception.what()});
    }
    catch (const ProtocolError& exception) {
        return makeErrorFrame(requestId, ErrorDetails{
            ErrorCategory::Protocol, "InvalidExportGraphics", exception.what()});
    }
    catch (const std::exception& exception) {
        return makeErrorFrame(requestId, ErrorDetails{
            ErrorCategory::Internal, "ExportUnhandledException", exception.what()});
    }
    catch (...) {
        return makeErrorFrame(requestId, ErrorDetails{
            ErrorCategory::Internal, "ExportUnknownException", "Unknown Engine graphics export exception"});
    }
}

} // namespace mmcal::engine
