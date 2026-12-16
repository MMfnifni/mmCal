#include "plot_service.hpp"

#include "error/error_message.hpp"
#include "mathematics/angle.hpp"
#include "numeric/big_int.hpp"
#include "plot/plot_pipeline.hpp"
#include "plot/plot_request.hpp"
#include "symbols/symbol_registry.hpp"

#include <bit>
#include <charconv>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numbers>
#include <optional>
#include <string>
#include <string_view>

namespace mmcal::engine {
namespace {

enum class WireGeometryKind : std::uint8_t {
    Polyline = 0,
    StraightLine = 1,
    QuadraticBezier = 2,
    CubicBezier = 3,
    Ellipse = 4,
    EllipticArc = 5,
    PiecewiseConstant = 6
};

enum class WireEndpointMarker : std::uint8_t {
    None = 0,
    Open = 1,
    Closed = 2
};

struct BuildPlotRequest final {
    std::uint64_t objectId = 0;
    std::string expression;
    std::string variable;
    double xMinimum = 0.0;
    double xMaximum = 0.0;
    double yMinimum = 0.0;
    double yMaximum = 0.0;
    double viewportWidthMm = 0.0;
    double viewportHeightMm = 0.0;
    std::uint16_t plotPoints = 100;
    mathematics::AngleUnit angleUnit = mathematics::AngleUnit::Radian;
};

struct BuildParametricPlotRequest final {
    std::uint64_t objectId = 0;
    std::string xExpression;
    std::string yExpression;
    std::string parameter;
    std::string lower;
    std::string upper;
    double xMinimum = 0.0;
    double xMaximum = 0.0;
    double yMinimum = 0.0;
    double yMaximum = 0.0;
    double viewportWidthMm = 0.0;
    double viewportHeightMm = 0.0;
    std::uint16_t plotPoints = 100;
    mathematics::AngleUnit angleUnit = mathematics::AngleUnit::Radian;
};

[[nodiscard]] BuildPlotRequest decodeBuildPlot(std::span<const std::uint8_t> payload) {
    PayloadReader reader{payload};
    BuildPlotRequest request;
    request.objectId = reader.readU64();
    request.expression = reader.readString();
    request.variable = reader.readString();
    request.xMinimum = reader.readF64();
    request.xMaximum = reader.readF64();
    request.yMinimum = reader.readF64();
    request.yMaximum = reader.readF64();
    request.viewportWidthMm = reader.readF64();
    request.viewportHeightMm = reader.readF64();
    request.plotPoints = reader.readU16();

    switch (reader.readU8()) {
    case 0:
        request.angleUnit = mathematics::AngleUnit::Radian;
        break;
    case 1:
        request.angleUnit = mathematics::AngleUnit::Degree;
        break;
    case 2:
        request.angleUnit = mathematics::AngleUnit::Gradian;
        break;
    default:
        throw ProtocolError{"Invalid BuildPlot angle unit"};
    }
    reader.requireEnd();

    const bool finiteRanges = std::isfinite(request.xMinimum)
        && std::isfinite(request.xMaximum)
        && std::isfinite(request.yMinimum)
        && std::isfinite(request.yMaximum);
    if (!finiteRanges || !(request.xMinimum < request.xMaximum)
        || !(request.yMinimum < request.yMaximum))
        throw ProtocolError{"BuildPlot requires finite increasing x/y ranges"};
    if (!(request.viewportWidthMm > 0.0) || !(request.viewportHeightMm > 0.0)
        || !std::isfinite(request.viewportWidthMm)
        || !std::isfinite(request.viewportHeightMm))
        throw ProtocolError{"BuildPlot requires a finite positive viewport"};
    if (request.plotPoints < 50 || request.plotPoints > 1024)
        throw ProtocolError{"BuildPlot PlotPoints must be in the range 50..1024"};
    if (request.expression.empty() || request.variable.empty())
        throw ProtocolError{"BuildPlot expression and variable must not be empty"};
    return request;
}

[[nodiscard]] BuildParametricPlotRequest decodeBuildParametricPlot(
    std::span<const std::uint8_t> payload) {
    PayloadReader reader{payload};
    BuildParametricPlotRequest request;
    request.objectId = reader.readU64();
    request.xExpression = reader.readString();
    request.yExpression = reader.readString();
    request.parameter = reader.readString();
    request.lower = reader.readString();
    request.upper = reader.readString();
    request.xMinimum = reader.readF64();
    request.xMaximum = reader.readF64();
    request.yMinimum = reader.readF64();
    request.yMaximum = reader.readF64();
    request.viewportWidthMm = reader.readF64();
    request.viewportHeightMm = reader.readF64();
    request.plotPoints = reader.readU16();

    switch (reader.readU8()) {
    case 0:
        request.angleUnit = mathematics::AngleUnit::Radian;
        break;
    case 1:
        request.angleUnit = mathematics::AngleUnit::Degree;
        break;
    case 2:
        request.angleUnit = mathematics::AngleUnit::Gradian;
        break;
    default:
        throw ProtocolError{"Invalid BuildParametricPlot angle unit"};
    }
    reader.requireEnd();

    const bool finiteRanges = std::isfinite(request.xMinimum)
        && std::isfinite(request.xMaximum)
        && std::isfinite(request.yMinimum)
        && std::isfinite(request.yMaximum);
    if (!finiteRanges || !(request.xMinimum < request.xMaximum)
        || !(request.yMinimum < request.yMaximum))
        throw ProtocolError{"BuildParametricPlot requires finite increasing x/y view ranges"};
    if (!(request.viewportWidthMm > 0.0) || !(request.viewportHeightMm > 0.0)
        || !std::isfinite(request.viewportWidthMm)
        || !std::isfinite(request.viewportHeightMm))
        throw ProtocolError{"BuildParametricPlot requires a finite positive viewport"};
    if (request.plotPoints < 50 || request.plotPoints > 1024)
        throw ProtocolError{"BuildParametricPlot PlotPoints must be in the range 50..1024"};
    if (request.xExpression.empty() || request.yExpression.empty() || request.parameter.empty()
        || request.lower.empty() || request.upper.empty())
        throw ProtocolError{
            "BuildParametricPlot x/y expressions, parameter, and parameter bounds must not be empty"};
    return request;
}

[[nodiscard]] std::string doubleSource(double value) {
    char buffer[64]{};
    const auto result = std::to_chars(
        buffer, buffer + sizeof(buffer), value,
        std::chars_format::general, std::numeric_limits<double>::max_digits10);
    if (result.ec != std::errc{})
        throw ProtocolError{"Failed to encode a BuildPlot coordinate"};
    return std::string{buffer, result.ptr};
}

[[nodiscard]] double bigFloatToDouble(const numeric::BigFloat& value) {
    if (value.isZero())
        return 0.0;
    long double significand = 0.0L;
    try {
        significand = std::stold(value.significand().toString());
    }
    catch (...) {
        return value.isNegative() ? -std::numeric_limits<double>::infinity()
                                  : std::numeric_limits<double>::infinity();
    }
    const auto exponent = value.exponent();
    if (exponent < static_cast<numeric::BigFloat::exponent_type>(
            std::numeric_limits<int>::min()))
        return 0.0;
    if (exponent > static_cast<numeric::BigFloat::exponent_type>(
            std::numeric_limits<int>::max()))
        return value.isNegative() ? -std::numeric_limits<double>::infinity()
                                  : std::numeric_limits<double>::infinity();
    return static_cast<double>(std::ldexp(significand, static_cast<int>(exponent)));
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
    if (exponentBits == 0) {
        exponent = -1074;
    }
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

[[nodiscard]] plot::CurveRangeEstimate1D fixedCurveRange(
    double minimum,
    double maximum,
    std::size_t precisionBits) {
    const auto lower = bigFloatFromDouble(minimum, precisionBits);
    const auto upper = bigFloatFromDouble(maximum, precisionBits);
    return plot::CurveRangeEstimate1D{
        lower, upper, lower, upper, lower, upper, 2, 0, false, false};
}

[[nodiscard]] plot::CurveViewRange2D fixedCurveViewRange(
    const BuildParametricPlotRequest& request,
    std::size_t precisionBits) {
    return plot::CurveViewRange2D{
        fixedCurveRange(request.xMinimum, request.xMaximum, precisionBits),
        fixedCurveRange(request.yMinimum, request.yMaximum, precisionBits)};
}

[[nodiscard]] double rationalToDouble(const numeric::Rational& value) {
    try {
        const long double numerator = std::stold(value.numerator().toString());
        const long double denominator = std::stold(value.denominator().toString());
        return static_cast<double>(numerator / denominator);
    }
    catch (...) {
        return 0.0;
    }
}

void writePoint(PayloadWriter& writer, const plot::PlotEndpointPoint& point) {
    writer.writeF64(bigFloatToDouble(point.x));
    writer.writeF64(bigFloatToDouble(point.y));
}

void writeVertex(PayloadWriter& writer, const plot::PlotSceneVertex& vertex) {
    writer.writeF64(bigFloatToDouble(vertex.x));
    writer.writeF64(bigFloatToDouble(vertex.y));
    writer.writeU64(vertex.anchorId.value_or(0));
}

[[nodiscard]] WireGeometryKind wireGeometryKind(plot::PlotSegmentGeometryKind kind) {
    switch (kind) {
    case plot::PlotSegmentGeometryKind::Polyline: return WireGeometryKind::Polyline;
    case plot::PlotSegmentGeometryKind::StraightLine: return WireGeometryKind::StraightLine;
    case plot::PlotSegmentGeometryKind::QuadraticBezier: return WireGeometryKind::QuadraticBezier;
    case plot::PlotSegmentGeometryKind::CubicBezier: return WireGeometryKind::CubicBezier;
    case plot::PlotSegmentGeometryKind::Ellipse: return WireGeometryKind::Ellipse;
    case plot::PlotSegmentGeometryKind::EllipticArc: return WireGeometryKind::EllipticArc;
    case plot::PlotSegmentGeometryKind::PiecewiseConstant: return WireGeometryKind::PiecewiseConstant;
    }
    return WireGeometryKind::Polyline;
}

[[nodiscard]] WireEndpointMarker markerKind(
    bool marked,
    plot::PlotEndpointInclusion inclusion) noexcept {
    if (!marked)
        return WireEndpointMarker::None;
    return inclusion == plot::PlotEndpointInclusion::Closed
        ? WireEndpointMarker::Closed : WireEndpointMarker::Open;
}

struct WireEndpoint final {
    WireEndpointMarker marker = WireEndpointMarker::None;
    double x = 0.0;
    double y = 0.0;
};

[[nodiscard]] std::optional<WireEndpoint> segmentEndpoint(
    const plot::PlotSceneSegment& segment,
    bool lower) {
    const bool marked = lower ? segment.markLowerEndpoint : segment.markUpperEndpoint;
    if (!marked || segment.vertices.empty())
        return std::nullopt;

    const auto explicitPoint = lower ? segment.lowerEndpointPoint : segment.upperEndpointPoint;
    const auto inclusion = lower
        ? segment.sourceInterval.lowerInclusion : segment.sourceInterval.upperInclusion;
    WireEndpoint result{markerKind(true, inclusion)};

    if (explicitPoint) {
        result.x = bigFloatToDouble(explicitPoint->x);
        result.y = bigFloatToDouble(explicitPoint->y);
        return result;
    }

    // 描画への変換では，印のある孤立した標本点を塗りつぶした点として描く。
    if (segment.vertices.size() == 1) {
        result.marker = WireEndpointMarker::Closed;
        result.x = bigFloatToDouble(segment.vertices.front().x);
        result.y = bigFloatToDouble(segment.vertices.front().y);
        return result;
    }

    const auto& first = segment.vertices.front();
    const auto& last = segment.vertices.back();
    const double firstX = bigFloatToDouble(first.x);
    const double firstY = bigFloatToDouble(first.y);
    const double lastX = bigFloatToDouble(last.x);
    const double lastY = bigFloatToDouble(last.y);

    if (segment.geometryKind == plot::PlotSegmentGeometryKind::PiecewiseConstant) {
        // 標本化では両端を1/1024ずつ内側へ移すため，間の長さは1022/1024となる。
        constexpr double denominator = 1022.0;
        const double dx = lastX - firstX;
        result.x = lower ? firstX - dx / denominator : lastX + dx / denominator;
        result.y = lower ? firstY : lastY;
        return result;
    }

    if (inclusion == plot::PlotEndpointInclusion::Closed) {
        result.x = lower ? firstX : lastX;
        result.y = lower ? firstY : lastY;
        return result;
    }

    if (segment.geometryKind != plot::PlotSegmentGeometryKind::StraightLine)
        return std::nullopt;

    const double denominator =
        segment.sourceInterval.lowerInclusion == plot::PlotEndpointInclusion::Open
            && segment.sourceInterval.upperInclusion == plot::PlotEndpointInclusion::Open
        ? 1022.0
        : 1023.0;
    const double dx = lastX - firstX;
    const double dy = lastY - firstY;
    result.x = lower ? firstX - dx / denominator : lastX + dx / denominator;
    result.y = lower ? firstY - dy / denominator : lastY + dy / denominator;
    return result;
}

void writeOptionalEndpoint(
    PayloadWriter& writer,
    const plot::PlotSceneSegment& segment,
    bool lower) {
    const auto endpoint = segmentEndpoint(segment, lower);
    if (!endpoint) {
        writer.writeU8(static_cast<std::uint8_t>(WireEndpointMarker::None));
        return;
    }

    writer.writeU8(static_cast<std::uint8_t>(endpoint->marker));
    writer.writeF64(endpoint->x);
    writer.writeF64(endpoint->y);
}

void writeSegment(PayloadWriter& writer, const plot::PlotSceneSegment& segment) {
    writer.writeU8(static_cast<std::uint8_t>(wireGeometryKind(segment.geometryKind)));
    writer.writeU32(static_cast<std::uint32_t>(segment.vertices.size()));
    for (const auto& vertex : segment.vertices)
        writeVertex(writer, vertex);

    switch (segment.geometryKind) {
    case plot::PlotSegmentGeometryKind::QuadraticBezier:
        writer.writeU8(segment.quadraticControlPoint.has_value() ? 1u : 0u);
        if (segment.quadraticControlPoint)
            writePoint(writer, *segment.quadraticControlPoint);
        break;
    case plot::PlotSegmentGeometryKind::CubicBezier:
        writer.writeU8(segment.bezierControlPoints.has_value() ? 1u : 0u);
        if (segment.bezierControlPoints) {
            writePoint(writer, segment.bezierControlPoints->control1);
            writePoint(writer, segment.bezierControlPoints->control2);
        }
        break;
    case plot::PlotSegmentGeometryKind::Ellipse:
        writer.writeU8(segment.ellipseGeometry.has_value() ? 1u : 0u);
        if (segment.ellipseGeometry) {
            writePoint(writer, segment.ellipseGeometry->center);
            writePoint(writer, segment.ellipseGeometry->cosineAxis);
            writePoint(writer, segment.ellipseGeometry->sineAxis);
        }
        break;
    case plot::PlotSegmentGeometryKind::EllipticArc:
        writer.writeU8(segment.ellipticArcGeometry.has_value() ? 1u : 0u);
        if (segment.ellipticArcGeometry) {
            writePoint(writer, segment.ellipticArcGeometry->center);
            writePoint(writer, segment.ellipticArcGeometry->cosineAxis);
            writePoint(writer, segment.ellipticArcGeometry->sineAxis);
            constexpr long double tau = 2.0L * std::numbers::pi_v<long double>;
            writer.writeF64(static_cast<double>(
                rationalToDouble(segment.ellipticArcGeometry->startTurns) * tau));
            writer.writeF64(static_cast<double>(
                rationalToDouble(segment.ellipticArcGeometry->sweepTurns) * tau));
        }
        break;
    case plot::PlotSegmentGeometryKind::Polyline:
    case plot::PlotSegmentGeometryKind::StraightLine:
    case plot::PlotSegmentGeometryKind::PiecewiseConstant:
        break;
    }

    writeOptionalEndpoint(writer, segment, true);
    writeOptionalEndpoint(writer, segment, false);
}

[[nodiscard]] Frame makePlotResultFrame(
    std::uint64_t requestId,
    std::uint64_t objectId,
    const plot::PlotViewTransform& transform,
    const plot::PlotScene& scene) {
    PayloadWriter writer;
    writer.writeU64(objectId);
    writer.writeF64(bigFloatToDouble(transform.xMinimum()));
    writer.writeF64(bigFloatToDouble(transform.xMaximum()));
    writer.writeF64(bigFloatToDouble(transform.yMinimum()));
    writer.writeF64(bigFloatToDouble(transform.yMaximum()));
    writer.writeF64(transform.viewport().widthMm);
    writer.writeF64(transform.viewport().heightMm);

    writer.writeU32(static_cast<std::uint32_t>(scene.curves.size()));
    for (const auto& curve : scene.curves) {
        writer.writeU64(curve.id);
        writer.writeU32(static_cast<std::uint32_t>(curve.segments.size()));
        for (const auto& segment : curve.segments)
            writeSegment(writer, segment);
    }

    writer.writeU32(static_cast<std::uint32_t>(scene.anchors.size()));
    for (const auto& anchor : scene.anchors) {
        writer.writeU64(anchor.id);
        writer.writeU32(static_cast<std::uint32_t>(anchor.kinds));
        writer.writeF64(bigFloatToDouble(anchor.x));
        writer.writeF64(bigFloatToDouble(anchor.y));
        writer.writeU32(static_cast<std::uint32_t>(anchor.curveIds.size()));
        for (const auto curveId : anchor.curveIds)
            writer.writeU64(curveId);
    }

    writer.writeU32(static_cast<std::uint32_t>(scene.unresolvedIntervals.size()));
    for (const auto& interval : scene.unresolvedIntervals) {
        writer.writeU64(interval.curveId);
        writer.writeU8(static_cast<std::uint8_t>(interval.reason));
        writer.writeF64(bigFloatToDouble(interval.xMinimum));
        writer.writeF64(bigFloatToDouble(interval.xMaximum));
    }

    // 診断情報用の欄。現在の直接のPlot処理はEvaluationDiagnosticを出力しないが，
    // 通信形式v1には欄を設けてある。
    writer.writeU32(0);
    return Frame{MessageType::PlotResult, 0, requestId, std::move(writer).takeBytes()};
}

[[nodiscard]] std::string_view plotStatusCode(plot::PlotPipelineStatus status) noexcept {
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

[[nodiscard]] std::optional<std::pair<std::uint32_t, std::uint32_t>> wireSpan(
    const std::optional<source::SourceSpan>& span) {
    if (!span)
        return std::nullopt;
    const std::size_t begin = span->begin.offset;
    const std::size_t end = span->end.offset;
    if (begin > std::numeric_limits<std::uint32_t>::max()
        || end < begin
        || end - begin > std::numeric_limits<std::uint32_t>::max())
        return std::nullopt;
    return std::pair{
        static_cast<std::uint32_t>(begin),
        static_cast<std::uint32_t>(end - begin)};
}

} // namespace

Frame PlotService::buildPlot(
    std::uint64_t requestId,
    std::span<const std::uint8_t> payload,
    const evaluation::EvaluationCancellationToken& cancellation) {
    std::uint64_t objectId = 0;
    try {
        const BuildPlotRequest wireRequest = decodeBuildPlot(payload);
        objectId = wireRequest.objectId;
        if (cancellation.cancellationRequested())
            return makeErrorFrame(requestId, ErrorDetails{
                ErrorCategory::Cancelled, "Cancelled", "Plot request was cancelled", objectId});

        session_.resetForIndependentEvaluation();
        session_.setDefaultAngleUnit(wireRequest.angleUnit);

        const expression::Expr variableExpression = session_.parseExpression(wireRequest.variable);
        if (!variableExpression.isSymbol())
            throw ProtocolError{"BuildPlot variable must be a symbol"};
        const expression::Expr expression = session_.preparePlotExpression(
            wireRequest.expression, variableExpression.asSymbol(), &cancellation);

        std::vector<expression::Expr> expressions;
        if (expression.isArray()) {
            const auto& array = expression.asArray();
            if (array.rank() != 1 || array.size() == 0)
                throw ProtocolError{"BuildPlot expression array must be a non-empty vector"};
            expressions = array.materialize();
        }
        else if (expression.isList()) {
            if (expression.asList().elements.empty())
                throw ProtocolError{"BuildPlot expression list must not be empty"};
            expressions = expression.asList().elements;
        }
        else {
            expressions.push_back(expression);
        }

        const expression::Expr xMinimum = session_.parseExpression(doubleSource(wireRequest.xMinimum));
        const expression::Expr xMaximum = session_.parseExpression(doubleSource(wireRequest.xMaximum));
        const expression::Expr yMinimum = session_.parseExpression(doubleSource(wireRequest.yMinimum));
        const expression::Expr yMaximum = session_.parseExpression(doubleSource(wireRequest.yMaximum));

        plot::PlotRequestOptions requestOptions;
        requestOptions.plotRange = plot::PlotRangeOption{yMinimum, yMaximum};
        requestOptions.plotPoints = static_cast<std::size_t>(wireRequest.plotPoints);
        const plot::PlotRequestSet plotRequest{
            std::move(expressions),
            variableExpression.asSymbol(),
            xMinimum,
            xMaximum,
            std::move(requestOptions)};

        plot::PlotPipelineOptions pipelineOptions;
        pipelineOptions.viewport = plot::PlotViewportMm{
            wireRequest.viewportWidthMm,
            wireRequest.viewportHeightMm};
        pipelineOptions.cancellation = &cancellation;
        // 画面表示では追加の数値的な意味点探索を省き，形状の標本化を維持する。
        pipelineOptions.adaptiveSampling.preserveAxisIntersections = false;
        pipelineOptions.adaptiveSampling.preserveLocalExtrema = false;
        pipelineOptions.preserveCurveIntersections = false;

        const mathematics::AngleSemantics angles{wireRequest.angleUnit};
        const auto* infinity = session_.symbolRegistry().find(symbols::PredefinedSymbolId::Infinity);
        if (!infinity)
            return makeErrorFrame(requestId, ErrorDetails{
                ErrorCategory::Internal,
                "MissingInfinitySymbol",
                "Engine symbol registry has no Infinity definition",
                objectId});

        auto result = plot::buildPlotGeometryPipeline(
            plotRequest,
            session_.builtinRegistry(),
            session_.mathRegistry(),
            angles,
            infinity->symbol,
            {},
            pipelineOptions);
        if (!result)
            return makeErrorFrame(requestId, ErrorDetails{
                result.status == plot::PlotPipelineStatus::Cancelled
                    ? ErrorCategory::Cancelled : ErrorCategory::Plot,
                std::string{"Plot."} + std::string{plotStatusCode(result.status)},
                "Plot geometry pipeline failed",
                objectId});

        if (cancellation.cancellationRequested())
            return makeErrorFrame(requestId, ErrorDetails{
                ErrorCategory::Cancelled, "Cancelled", "Plot request was cancelled", objectId});

        const auto& output = *result.output;
        return makePlotResultFrame(requestId, objectId, output.transform, output.plotScene);
    }
    catch (const error::CalcError& exception) {
        return makeErrorFrame(requestId, ErrorDetails{
            calcErrorCategory(exception.type()),
            std::string{error::calcErrorTypeName(exception.type())},
            exception.what(),
            objectId,
            wireSpan(exception.span())});
    }
    catch (const ProtocolError& exception) {
        return makeErrorFrame(requestId, ErrorDetails{
            ErrorCategory::Protocol, "InvalidBuildPlot", exception.what(), objectId});
    }
    catch (const std::exception& exception) {
        return makeErrorFrame(requestId, ErrorDetails{
            ErrorCategory::Internal, "UnhandledException", exception.what(), objectId});
    }
    catch (...) {
        return makeErrorFrame(requestId, ErrorDetails{
            ErrorCategory::Internal, "UnknownException", "Unknown Engine exception", objectId});
    }
}

Frame PlotService::buildParametricPlot(
    std::uint64_t requestId,
    std::span<const std::uint8_t> payload,
    const evaluation::EvaluationCancellationToken& cancellation) {
    std::uint64_t objectId = 0;
    try {
        const BuildParametricPlotRequest wireRequest = decodeBuildParametricPlot(payload);
        objectId = wireRequest.objectId;
        if (cancellation.cancellationRequested())
            return makeErrorFrame(requestId, ErrorDetails{
                ErrorCategory::Cancelled, "Cancelled",
                "Parametric plot request was cancelled", objectId});

        session_.resetForIndependentEvaluation();
        session_.setDefaultAngleUnit(wireRequest.angleUnit);

        const expression::Expr parameterExpression = session_.parseExpression(wireRequest.parameter);
        if (!parameterExpression.isSymbol())
            throw ProtocolError{"BuildParametricPlot parameter must be a symbol"};
        const expression::Expr xExpression = session_.preparePlotExpression(
            wireRequest.xExpression, parameterExpression.asSymbol(), &cancellation);
        const expression::Expr yExpression = session_.preparePlotExpression(
            wireRequest.yExpression, parameterExpression.asSymbol(), &cancellation);
        const expression::Expr lower = session_.parseExpression(wireRequest.lower);
        const expression::Expr upper = session_.parseExpression(wireRequest.upper);

        plot::PlotRequestOptions requestOptions;
        requestOptions.plotPoints = static_cast<std::size_t>(wireRequest.plotPoints);
        const plot::ParametricCurveRequest plotRequest{
            xExpression,
            yExpression,
            parameterExpression.asSymbol(),
            lower,
            upper,
            std::move(requestOptions)};

        plot::PlotPipelineOptions pipelineOptions;
        pipelineOptions.viewport = plot::PlotViewportMm{
            wireRequest.viewportWidthMm,
            wireRequest.viewportHeightMm};
        pipelineOptions.parametricViewRangeOverride = fixedCurveViewRange(
            wireRequest, pipelineOptions.coarseSampling.precisionBits);
        pipelineOptions.cancellation = &cancellation;
        pipelineOptions.adaptiveSampling.preserveAxisIntersections = false;
        pipelineOptions.adaptiveSampling.preserveLocalExtrema = false;
        pipelineOptions.preserveCurveIntersections = false;

        const mathematics::AngleSemantics angles{wireRequest.angleUnit};
        const auto* infinity = session_.symbolRegistry().find(symbols::PredefinedSymbolId::Infinity);
        if (!infinity)
            return makeErrorFrame(requestId, ErrorDetails{
                ErrorCategory::Internal,
                "MissingInfinitySymbol",
                "Engine symbol registry has no Infinity definition",
                objectId});

        auto result = plot::buildParametricPlotPipeline(
            plotRequest,
            session_.builtinRegistry(),
            session_.mathRegistry(),
            angles,
            infinity->symbol,
            {},
            pipelineOptions);
        if (!result)
            return makeErrorFrame(requestId, ErrorDetails{
                result.status == plot::PlotPipelineStatus::Cancelled
                    ? ErrorCategory::Cancelled : ErrorCategory::Plot,
                std::string{"ParametricPlot."} + std::string{plotStatusCode(result.status)},
                "Parametric plot geometry pipeline failed",
                objectId});

        if (cancellation.cancellationRequested())
            return makeErrorFrame(requestId, ErrorDetails{
                ErrorCategory::Cancelled, "Cancelled",
                "Parametric plot request was cancelled", objectId});

        const auto& output = *result.output;
        return makePlotResultFrame(requestId, objectId, output.transform, output.plotScene);
    }
    catch (const error::CalcError& exception) {
        return makeErrorFrame(requestId, ErrorDetails{
            calcErrorCategory(exception.type()),
            std::string{error::calcErrorTypeName(exception.type())},
            exception.what(),
            objectId,
            wireSpan(exception.span())});
    }
    catch (const ProtocolError& exception) {
        return makeErrorFrame(requestId, ErrorDetails{
            ErrorCategory::Protocol, "InvalidBuildParametricPlot", exception.what(), objectId});
    }
    catch (const std::exception& exception) {
        return makeErrorFrame(requestId, ErrorDetails{
            ErrorCategory::Internal, "UnhandledException", exception.what(), objectId});
    }
    catch (...) {
        return makeErrorFrame(requestId, ErrorDetails{
            ErrorCategory::Internal, "UnknownException", "Unknown Engine exception", objectId});
    }
}


} // namespace mmcal::engine
