#include "geometry_service_tests.hpp"

#include "engine/engine_protocol.hpp"
#include "engine/geometry_service.hpp"
#include "test_framework.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <string>
#include <vector>

namespace mmcal::tests {
namespace {

using engine::Frame;
using engine::GeometryService;
using engine::MessageType;
using engine::PayloadReader;
using engine::PayloadWriter;

struct CircleWireValue final {
    std::string centerX;
    std::string centerY;
    std::string radiusSquared;
    std::string positiveRadius;
    bool operator==(const CircleWireValue&) const = default;
};

void skipApproximation(PayloadReader& reader) {
    if (reader.readU8() != 0)
        (void)reader.readF64();
}

std::string readScalarSource(PayloadReader& reader) {
    std::string source = reader.readString();
    skipApproximation(reader);
    return source;
}

struct LineWireValue final {
    std::string x0;
    std::string y0;
    std::string x1;
    std::string y1;
    bool operator==(const LineWireValue&) const = default;
};

struct PointWireValue final {
    std::string x;
    std::string y;
    bool operator==(const PointWireValue&) const = default;
};

double decimalOrRational(std::string_view source) {
    const auto slash = source.find('/');
    if (slash == std::string_view::npos)
        return std::stod(std::string{source});
    return std::stod(std::string{source.substr(0, slash)})
        / std::stod(std::string{source.substr(slash + 1)});
}

std::vector<PointWireValue> decodePointCandidates(const Frame& frame, std::uint8_t expectedOperation) {
    if (frame.type != MessageType::GeometryQueryResult)
        return {};
    PayloadReader reader{frame.payload};
    if (reader.readU8() != expectedOperation)
        return {};
    const std::uint32_t count = reader.readU32();
    std::vector<PointWireValue> result;
    result.reserve(count);
    for (std::uint32_t i = 0; i < count; ++i) {
        if (reader.readU8() != 1) // Point.
            return {};
        PointWireValue point;
        point.x = readScalarSource(reader);
        point.y = readScalarSource(reader);
        result.push_back(std::move(point));
    }
    reader.requireEnd();
    return result;
}

Frame formulaFeatureQuery(
    GeometryService& service, std::uint64_t requestId, std::uint8_t operation,
    std::string_view source, const std::array<double, 4>& bounds) {
    PayloadWriter payload;
    payload.writeU8(operation);
    payload.writeString(source);
    payload.writeString("x");
    for (const double value : bounds)
        payload.writeF64(value);
    evaluation::EvaluationCancellationToken cancellation;
    return service.query(requestId, payload.bytes(), cancellation);
}

Frame formulaPointAtXQuery(
    GeometryService& service, std::uint64_t requestId,
    std::string_view source, std::string_view coordinate,
    const std::array<double, 4>& bounds) {
    PayloadWriter payload;
    payload.writeU8(14);
    payload.writeString(source);
    payload.writeString("x");
    payload.writeString(coordinate);
    for (const double value : bounds)
        payload.writeF64(value);
    evaluation::EvaluationCancellationToken cancellation;
    return service.query(requestId, payload.bytes(), cancellation);
}

Frame formulaHorizontalQuery(
    GeometryService& service, std::uint64_t requestId,
    std::string_view source, std::string_view y,
    const std::array<double, 4>& bounds) {
    PayloadWriter payload;
    payload.writeU8(2);
    payload.writeString(source);
    payload.writeString(y);
    payload.writeString("x");
    for (const double value : bounds)
        payload.writeF64(value);
    evaluation::EvaluationCancellationToken cancellation;
    return service.query(requestId, payload.bytes(), cancellation);
}

std::vector<LineWireValue> decodeLineCandidates(
    const Frame& frame, std::uint8_t expectedOperation = 5) {
    if (frame.type != MessageType::GeometryQueryResult)
        return {};
    PayloadReader reader{frame.payload};
    if (reader.readU8() != expectedOperation)
        return {};
    const std::uint32_t count = reader.readU32();
    std::vector<LineWireValue> result;
    result.reserve(count);
    for (std::uint32_t i = 0; i < count; ++i) {
        if (reader.readU8() != 3) // Line.
            return {};
        LineWireValue line;
        line.x0 = readScalarSource(reader);
        line.y0 = readScalarSource(reader);
        line.x1 = readScalarSource(reader);
        line.y1 = readScalarSource(reader);
        result.push_back(std::move(line));
    }
    reader.requireEnd();
    return result;
}

std::vector<CircleWireValue> decodeCircleCandidates(
    const Frame& frame, std::uint8_t expectedOperation = 4) {
    if (frame.type != MessageType::GeometryQueryResult)
        return {};
    PayloadReader reader{frame.payload};
    if (reader.readU8() != expectedOperation)
        return {};
    const std::uint32_t count = reader.readU32();
    std::vector<CircleWireValue> result;
    result.reserve(count);
    for (std::uint32_t i = 0; i < count; ++i) {
        const std::uint8_t kind = reader.readU8();
        if (kind != 4 && kind != 5) // Circle and CircleWithRadius.
            return {};
        CircleWireValue circle;
        circle.centerX = readScalarSource(reader);
        circle.centerY = readScalarSource(reader);
        circle.radiusSquared = readScalarSource(reader);
        if (kind == 5)
            circle.positiveRadius = readScalarSource(reader);
        result.push_back(std::move(circle));
    }
    reader.requireEnd();
    return result;
}

Frame addFreePoint(
    GeometryService& service,
    std::uint64_t requestId,
    std::uint64_t objectId,
    std::string_view x,
    std::string_view y) {
    PayloadWriter payload;
    payload.writeU8(1); // AddFreePoint.
    payload.writeU64(objectId);
    payload.writeString(x);
    payload.writeString(y);
    return service.mutate(requestId, payload.bytes());
}

Frame addCircleCenterRadius(
    GeometryService& service,
    std::uint64_t requestId,
    std::uint64_t objectId,
    std::uint64_t centerId,
    std::string_view radius) {
    PayloadWriter payload;
    payload.writeU8(6); // AddCircleCenterRadius.
    payload.writeU64(objectId);
    payload.writeU64(centerId);
    payload.writeString(radius);
    return service.mutate(requestId, payload.bytes());
}


Frame axesCirclePrimitiveQuery(
    GeometryService& service,
    std::uint64_t requestId,
    std::uint64_t circleId,
    const std::array<double, 4>& bounds) {
    PayloadWriter payload;
    payload.writeU8(4); // CircleThreeConstraints. Represent the x-axis explicitly by the exact line (0,0)-(1,0).
    payload.writeU8(4);
    payload.writeString("0"); payload.writeString("0");
    payload.writeString("1"); payload.writeString("0");
    // Represent the y-axis explicitly by the exact line (0,0)-(0,1).
    payload.writeU8(4);
    payload.writeString("0"); payload.writeString("0");
    payload.writeString("0"); payload.writeString("1");
    // Circle object with exact support geometry.
    payload.writeU8(1);
    payload.writeU64(circleId);
    for (double value : bounds)
        payload.writeF64(value);
    evaluation::EvaluationCancellationToken cancellation;
    return service.query(requestId, payload.bytes(), cancellation);
}

Frame affineThreeLineQuery(
    GeometryService& service,
    std::uint64_t requestId,
    const std::array<double, 4>& bounds) {
    PayloadWriter payload;
    payload.writeU8(4); // CircleThreeConstraints mmPlot regression using two affine Formula tangencies and the x-axis. Convert Formula operations to exact lines before invoking the general algebraic solver.
    payload.writeU8(3);
    payload.writeString("-.5x+4");
    payload.writeString("x");
    payload.writeU8(3);
    payload.writeString("x+1");
    payload.writeString("x");
    payload.writeU8(4);
    payload.writeString("0"); payload.writeString("0");
    payload.writeString("1"); payload.writeString("0");
    for (double value : bounds)
        payload.writeF64(value);
    evaluation::EvaluationCancellationToken cancellation;
    return service.query(requestId, payload.bytes(), cancellation);
}

Frame threeCircleTangentQuery(
    GeometryService& service,
    std::uint64_t requestId,
    const std::array<std::uint64_t, 3>& circleIds) {
    PayloadWriter payload;
    payload.writeU8(4); // CircleThreeConstraints.
    for (const auto circleId : circleIds) {
        payload.writeU8(1); // Tangency to a circle.
        payload.writeU64(circleId);
    }
    for (double value : std::array{-15.0, 15.0, -15.0, 15.0})
        payload.writeF64(value);
    evaluation::EvaluationCancellationToken cancellation;
    return service.query(requestId, payload.bytes(), cancellation);
}

Frame affineTwoLinesRadiusQuery(
    GeometryService& service,
    std::uint64_t requestId,
    std::string_view radius,
    const std::array<double, 4>& bounds) {
    PayloadWriter payload;
    payload.writeU8(4); // CircleThreeConstraints.
    payload.writeU8(3);
    payload.writeString("-.5x+4");
    payload.writeString("x");
    payload.writeU8(3);
    payload.writeString("x+1");
    payload.writeString("x");
    payload.writeU8(2); // Radius.
    payload.writeString(radius);
    for (double value : bounds)
        payload.writeF64(value);
    evaluation::EvaluationCancellationToken cancellation;
    return service.query(requestId, payload.bytes(), cancellation);
}

Frame repeatedFormulaRadiusQuery(
    GeometryService& service,
    std::uint64_t requestId,
    std::string_view radius) {
    PayloadWriter payload;
    payload.writeU8(4); // CircleThreeConstraints.
    for (int i = 0; i < 2; ++i) {
        payload.writeU8(3); // Tangency to a Formula.
        payload.writeString("x^2");
        payload.writeString("x");
    }
    payload.writeU8(2); // Radius.
    payload.writeString(radius);
    for (double value : std::array{-2.0, 2.0, -2.0, 2.0})
        payload.writeF64(value);
    evaluation::EvaluationCancellationToken cancellation;
    return service.query(requestId, payload.bytes(), cancellation);
}

Frame pointFormulaTangentQuery(
    GeometryService& service,
    std::uint64_t requestId,
    std::uint64_t pointId,
    const std::array<double, 4>& bounds) {
    PayloadWriter payload;
    payload.writeU8(5); // LinearFunctionConstruction.
    payload.writeU8(0); payload.writeU64(pointId);
    payload.writeU8(3); // Tangent.
    payload.writeU8(1); // Formula support.
    payload.writeString("x^2");
    payload.writeString("x");
    for (double value : bounds) payload.writeF64(value);
    evaluation::EvaluationCancellationToken cancellation;
    return service.query(requestId, payload.bytes(), cancellation);
}

Frame centerFormulaTangentQuery(
    GeometryService& service,
    std::uint64_t requestId,
    std::uint64_t centerId) {
    PayloadWriter payload;
    payload.writeU8(6); // CircleCenterTangent.
    payload.writeU64(centerId);
    payload.writeU8(1); // Formula support.
    payload.writeString("x^2");
    payload.writeString("x");
    for (double value : std::array{-1.0, 1.0, -1.0, 1.0})
        payload.writeF64(value);
    evaluation::EvaluationCancellationToken cancellation;
    return service.query(requestId, payload.bytes(), cancellation);
}

Frame c4LineAxisQuery(
    GeometryService& service,
    std::uint64_t requestId,
    std::uint64_t circleId,
    const std::array<double, 4>& bounds) {
    PayloadWriter payload;
    payload.writeU8(4); // CircleThreeConstraints.
    payload.writeU8(1); // Tangency to a saved Circle.
    payload.writeU64(circleId);
    payload.writeU8(3); // Tangency to an affine Formula.
    payload.writeString("-.5x+4");
    payload.writeString("x");
    payload.writeU8(4); // Line explicitly representing the x-axis.
    payload.writeString("0"); payload.writeString("0");
    payload.writeString("1"); payload.writeString("0");
    for (double value : bounds)
        payload.writeF64(value);
    evaluation::EvaluationCancellationToken cancellation;
    return service.query(requestId, payload.bytes(), cancellation);
}

Frame twoPointLineQuery(
    GeometryService& service,
    std::uint64_t requestId,
    std::uint64_t firstPointId,
    std::uint64_t secondPointId,
    const std::array<double, 4>& bounds) {
    PayloadWriter payload;
    payload.writeU8(5); // LinearFunctionConstruction.
    payload.writeU8(0); payload.writeU64(firstPointId);
    payload.writeU8(0); payload.writeU64(secondPointId);
    for (double value : bounds) payload.writeF64(value);
    evaluation::EvaluationCancellationToken cancellation;
    return service.query(requestId, payload.bytes(), cancellation);
}

Frame pointCircleTangentQuery(
    GeometryService& service,
    std::uint64_t requestId,
    std::uint64_t pointId,
    std::uint64_t circleId,
    const std::array<double, 4>& bounds) {
    PayloadWriter payload;
    payload.writeU8(5); // LinearFunctionConstruction.
    payload.writeU8(0); payload.writeU64(pointId); // Point.
    payload.writeU8(3); // Tangent.
    payload.writeU8(0); payload.writeU64(circleId); // GeometryObject support.
    for (double value : bounds) payload.writeF64(value);
    evaluation::EvaluationCancellationToken cancellation;
    return service.query(requestId, payload.bytes(), cancellation);
}

Frame circleCommonTangentQuery(
    GeometryService& service,
    std::uint64_t requestId,
    std::uint64_t firstCircleId,
    std::uint64_t secondCircleId,
    const std::array<double, 4>& bounds) {
    PayloadWriter payload;
    payload.writeU8(5); // LinearFunctionConstruction.
    for (const std::uint64_t circleId : {firstCircleId, secondCircleId}) {
        payload.writeU8(3); // Tangent.
        payload.writeU8(0); payload.writeU64(circleId); // GeometryObject support.
    }
    for (double value : bounds) payload.writeF64(value);
    evaluation::EvaluationCancellationToken cancellation;
    return service.query(requestId, payload.bytes(), cancellation);
}

Frame pointDirectionQuery(
    GeometryService& service,
    std::uint64_t requestId,
    std::uint64_t pointId,
    bool perpendicular,
    bool yAxis,
    const std::array<double, 4>& bounds) {
    PayloadWriter payload;
    payload.writeU8(5); // LinearFunctionConstruction.
    payload.writeU8(0); payload.writeU64(pointId); // Point.
    payload.writeU8(perpendicular ? 2 : 1); // Perpendicular or parallel line.
    payload.writeU8(yAxis ? 3 : 2); // y-axis or x-axis.
    for (double value : bounds) payload.writeF64(value);
    evaluation::EvaluationCancellationToken cancellation;
    return service.query(requestId, payload.bytes(), cancellation);
}

Frame geometryIntersectionQuery(
    GeometryService& service,
    std::uint64_t requestId,
    std::uint64_t firstId,
    std::uint64_t secondId) {
    PayloadWriter payload;
    payload.writeU8(0); // Intersection.
    payload.writeU64(firstId);
    payload.writeU64(secondId);
    evaluation::EvaluationCancellationToken cancellation;
    return service.query(requestId, payload.bytes(), cancellation);
}

Frame explicitLineGeometryIntersectionQuery(
    GeometryService& service,
    std::uint64_t requestId,
    std::string_view x0,
    std::string_view y0,
    std::string_view x1,
    std::string_view y1,
    std::uint64_t geometryId,
    const std::array<double, 4>& bounds) {
    PayloadWriter payload;
    payload.writeU8(7); // ExplicitLineIntersection.
    payload.writeString(x0); payload.writeString(y0);
    payload.writeString(x1); payload.writeString(y1);
    payload.writeU8(0); // GeometryObject.
    payload.writeU64(geometryId);
    for (double value : bounds) payload.writeF64(value);
    evaluation::EvaluationCancellationToken cancellation;
    return service.query(requestId, payload.bytes(), cancellation);
}

Frame explicitLineFormulaIntersectionQuery(
    GeometryService& service,
    std::uint64_t requestId,
    std::string_view x0,
    std::string_view y0,
    std::string_view x1,
    std::string_view y1,
    std::string_view formula,
    std::string_view variable,
    const std::array<double, 4>& bounds) {
    PayloadWriter payload;
    payload.writeU8(7); // ExplicitLineIntersection.
    payload.writeString(x0); payload.writeString(y0);
    payload.writeString(x1); payload.writeString(y1);
    payload.writeU8(1); // Formula.
    payload.writeString(formula);
    payload.writeString(variable);
    for (double value : bounds) payload.writeF64(value);
    evaluation::EvaluationCancellationToken cancellation;
    return service.query(requestId, payload.bytes(), cancellation);
}

Frame repeatedParabolaCircleQuery(
    GeometryService& service,
    std::uint64_t requestId,
    std::uint64_t circleId,
    const std::array<double, 4>& bounds) {
    PayloadWriter payload;
    payload.writeU8(4); // CircleThreeConstraints.
    payload.writeU8(1); // Geometry object used as a tangency support.
    payload.writeU64(circleId);
    for (int i = 0; i < 2; ++i) {
        payload.writeU8(3); // Function tangency.
        payload.writeString("x^2");
        payload.writeString("x");
    }
    for (double value : bounds)
        payload.writeF64(value);
    evaluation::EvaluationCancellationToken cancellation;
    return service.query(requestId, payload.bytes(), cancellation);
}

} // namespace

void runGeometryServiceTests(TestRunner& tests) {
    {
        GeometryService compositionService;
        struct Example final { std::string_view source; std::string_view y; };
        for (const auto& example : std::array{
                Example{"D[sin[x],x]", "cos[1/2]"},
                Example{"integrate[2x,x]", "1/4"},
                Example{"sum[x^2,{x,1,3}]+x", "29/2"}}) {
            const auto response = formulaPointAtXQuery(compositionService, 600,
                example.source, "1/2", {-2, 2, -10, 20});
            const auto points = decodePointCandidates(response, 14);
            tests.expect(response.flags == 0 && points.size() == 1
                    && points.front() == PointWireValue{"1/2", std::string{example.y}},
                "Generating curve points from computed expressions preserves calculus and iterator control variables");
        }
        const auto approximation = formulaPointAtXQuery(compositionService, 601,
            "N[2,10]*x", "1/2", {-2, 2, -2, 2});
        tests.expect(approximation.type == MessageType::GeometryQueryResult
                && (approximation.flags & 0x0001) != 0,
            "Point generation with finite-precision coefficients reports approximate quality");
        const auto approximateCoordinate = formulaPointAtXQuery(compositionService, 602,
            "D[x^2,x]", "N[1/2,20]", {-2, 2, -2, 2});
        tests.expect(decodePointCandidates(approximateCoordinate, 14).size() == 1
                && (approximateCoordinate.flags & 0x0001) != 0,
            "Finite-precision point specifications are pre-evaluated while preserving their quality");
    }
    GeometryService service;
    const Frame point = addFreePoint(service, 1, 2, "0", "2");
    tests.expect(point.type == MessageType::GeometryMutationResult,
        "GeometryService setup creates the center point");

    // Canonicalize exact but unsimplified radius expressions retained by Center+tangent during constraint lowering
    // before passing them to the algebraic solver.
    const Frame support = addCircleCenterRadius(
        service, 2, 3, 2,
        "sqrt[((-sqrt[6]/2)^2+((-sqrt[6]/2)^2-2)^2)]");
    tests.expect(support.type == MessageType::GeometryMutationResult,
        "GeometryService setup creates the exact support Circle");

    const Frame broad = repeatedParabolaCircleQuery(
        service, 3, 3, {-10.0, 10.0, -8.0, 8.0});
    const auto broadCandidates = decodeCircleCandidates(broad);
    tests.expect((broad.flags & 0x0001u) == 0 && broadCandidates.size() == 1,
        "Circle constraint IR solves repeated polynomial tangency exactly before numeric fallback");
    tests.expect(broadCandidates.size() == 1
            && broadCandidates[0].centerX == "0"
            && broadCandidates[0].centerY == "3+sqrt[7]"
            && broadCandidates[0].radiusSquared == "11/4+sqrt[7]",
        "Circle constraint exact materialization preserves the algebraic solution");

    const Frame tiny = repeatedParabolaCircleQuery(
        service, 4, 3, {-0.1, 0.1, -0.1, 0.1});
    const auto tinyCandidates = decodeCircleCandidates(tiny);
    tests.expect((tiny.flags & 0x0001u) == 0 && tinyCandidates == broadCandidates,
        "Finite algebraic circle solutions are viewport independent");

    // Point/Line/Circle-only problems return a complete exact candidate set even at the MCEP boundary,
    // independently of the viewport and numeric fallback. The x-axis/y-axis/circle combination reproduces an mmPlot failure.
    const Frame primitiveCenter = addFreePoint(service, 5, 10, "2", "2");
    tests.expect(primitiveCenter.type == MessageType::GeometryMutationResult,
        "GeometryService primitive exact setup creates support center");
    const Frame primitiveCircle = addCircleCenterRadius(service, 6, 11, 10, "1");
    tests.expect(primitiveCircle.type == MessageType::GeometryMutationResult,
        "GeometryService primitive exact setup creates support Circle");
    const Frame axesCircle = axesCirclePrimitiveQuery(
        service, 7, 11, {-1.0, 1.0, -1.0, 1.0});
    const auto axesCircleCandidates = decodeCircleCandidates(axesCircle);
    tests.expect((axesCircle.flags & 0x0001u) == 0
            && (axesCircle.flags & 0x0004u) == 0
            && axesCircleCandidates.size() == 4,
        "GeometryService x-axis/y-axis/Circle returns four exact candidates without numeric fallback");

    // Regression for a reported nontermination. Both Functions are affine, so this is exactly
    // an Apollonius construction for three lines. Preserve the rational TTT shortcut
    // instead of invoking general AlgebraicNumber elimination.
    const Frame affineThreeLine = affineThreeLineQuery(
        service, 8, {-10.0, 10.0, -8.0, 8.0});
    const auto affineThreeLineCandidates = decodeCircleCandidates(affineThreeLine);
    tests.expect(affineThreeLine.type == MessageType::GeometryQueryResult
            && (affineThreeLine.flags & 0x0001u) == 0
            && (affineThreeLine.flags & 0x0004u) == 0
            && affineThreeLineCandidates.size() == 4,
        "GeometryService affine Formula/Formula/axis uses the exact three-line fast path");

    // The same two affine Formula supports plus a fixed Radius give four offset-line intersections in TTR.
    // Previously, duplicate IR construction/certification in the service could lose all candidates or run for a long time.
    const Frame affineRadius = affineTwoLinesRadiusQuery(
        service, 9, "2", {-10.0, 10.0, -8.0, 8.0});
    const auto affineRadiusCandidates = decodeCircleCandidates(affineRadius);
    tests.expect(affineRadius.type == MessageType::GeometryQueryResult
            && (affineRadius.flags & 0x0001u) == 0
            && (affineRadius.flags & 0x0004u) == 0
            && affineRadiusCandidates.size() == 4,
        "GeometryService affine Formula/Formula/Radius returns four exact TTR candidates");

    // Both the general Function-constraint IR and repeated-quadratic optimizer use r^2.
    // Reject r<0 before squaring, otherwise the sign is lost and a positive-radius circle is returned.
    const Frame positiveFormulaRadius = repeatedFormulaRadiusQuery(service, 31, "1");
    const Frame negativeFormulaRadius = repeatedFormulaRadiusQuery(service, 32, "-1");
    const Frame zeroFormulaRadius = repeatedFormulaRadiusQuery(service, 33, "0");
    tests.expect(decodeCircleCandidates(positiveFormulaRadius).size() == 1,
        "GeometryService repeated Formula tangency accepts positive fixed Radius");
    tests.expect(negativeFormulaRadius.type == MessageType::GeometryQueryResult
            && (negativeFormulaRadius.flags & 0x0004u) != 0
            && decodeCircleCandidates(negativeFormulaRadius).empty(),
        "GeometryService repeated Formula tangency rejects negative fixed Radius");
    tests.expect(zeroFormulaRadius.type == MessageType::GeometryQueryResult
            && (zeroFormulaRadius.flags & 0x0004u) != 0
            && decodeCircleCandidates(zeroFormulaRadius).empty(),
        "GeometryService repeated Formula tangency rejects zero fixed Radius");

    const Frame externalPoint = addFreePoint(service, 34, 40, "0", "-1");
    tests.expect(externalPoint.type == MessageType::GeometryMutationResult,
        "GeometryService external point for Formula tangent is defined");
    const auto broadFormulaLines = decodeLineCandidates(pointFormulaTangentQuery(
        service, 35, 40, {-2.0, 2.0, -2.0, 0.0}));
    const auto narrowFormulaLines = decodeLineCandidates(pointFormulaTangentQuery(
        service, 36, 40, {-0.1, 0.1, -2.0, 0.0}));
    tests.expect(broadFormulaLines.size() == 2
            && narrowFormulaLines == broadFormulaLines,
        "GeometryService finite exact Formula tangents survive a narrow viewport");

    const Frame nearCenter = addFreePoint(service, 37, 41, "0", "500001/1000000");
    tests.expect(nearCenter.type == MessageType::GeometryMutationResult,
        "GeometryService nearby Formula tangent center is defined");
    const Frame nearCircles = centerFormulaTangentQuery(service, 38, 41);
    const auto nearCircleCandidates = decodeCircleCandidates(nearCircles, 6);
    tests.expect(nearCircles.type == MessageType::GeometryQueryResult
            && nearCircleCandidates.size() == 2
            && nearCircleCandidates[0].radiusSquared != nearCircleCandidates[1].radiusSquared,
        "GeometryService preserves two circles with nearby distinct radii");

    const Frame c10Center = addFreePoint(service, 39, 42,
        "2-2sqrt[5]/3-4sqrt[2]/3", "3+2sqrt[2]/3-2sqrt[5]/3");
    const Frame c8Center = addFreePoint(service, 40, 43, "12-2sqrt[5]", "-2");
    const Frame c30Center = addFreePoint(service, 41, 44, "502/125", "-1929/250");
    tests.expect(c10Center.type == MessageType::GeometryMutationResult
            && c8Center.type == MessageType::GeometryMutationResult
            && c30Center.type == MessageType::GeometryMutationResult,
        "GeometryService C10/C8/C30 exact centers are defined");
    const Frame c10 = addCircleCenterRadius(service, 42, 45, 42, "2");
    const Frame c8 = addCircleCenterRadius(service, 43, 46, 43, "2");
    const Frame c30 = addCircleCenterRadius(
        service, 44, 47, 44, "sqrt[1026261/500000]");
    tests.expect(c10.type == MessageType::GeometryMutationResult
            && c8.type == MessageType::GeometryMutationResult
            && c30.type == MessageType::GeometryMutationResult,
        "GeometryService C10/C8/C30 exact circles are defined");
    const Frame eightCircleQuery = threeCircleTangentQuery(service, 45, {45, 46, 47});
    tests.expect(eightCircleQuery.type == MessageType::GeometryQueryResult
            && (eightCircleQuery.flags & 0x0001u) == 0
            && decodeCircleCandidates(eightCircleQuery).size() == 8,
        "GeometryService C10/C8/C30 transfers all eight exact tangent circles");


    // mmPlot commit regression: the query took milliseconds, but the wire previously returned only r^2,
    // so the GUI reconstructed sqrt[expanded r^2] and stalled during AddCircleCenterRadius.
    // Exact query candidates carry the solver's positive r through MCEP and materialize that radius directly.
    const Frame c4Center = addFreePoint(
        service, 10, 20,
        "7/2+3/2sqrt[2]-3/2sqrt[5]",
        "-3/2+3sqrt[2]+3/2sqrt[5]-3/2sqrt[2]sqrt[5]");
    tests.expect(c4Center.type == MessageType::GeometryMutationResult,
        "GeometryService C4 commit regression creates the exact support center");
    const Frame c4Circle = addCircleCenterRadius(
        service, 11, 21, 20,
        "-3/2+3sqrt[2]+3/2sqrt[5]-3/2sqrt[2]sqrt[5]");
    tests.expect(c4Circle.type == MessageType::GeometryMutationResult,
        "GeometryService C4 commit regression creates the materialized support Circle");

    const Frame c4Query = c4LineAxisQuery(
        service, 12, 21, {-3.0, 10.0, -5.0, 6.0});
    const auto c4Candidates = decodeCircleCandidates(c4Query);
    tests.expect(c4Query.type == MessageType::GeometryQueryResult
            && c4Candidates.size() == 4,
        "GeometryService C4/Line/axis returns the four exact candidates");
    tests.expect(!c4Candidates.empty()
            && !c4Candidates.back().positiveRadius.empty(),
        "GeometryService exact Circle candidate carries its positive radius across MCEP");
    if (!c4Candidates.empty() && !c4Candidates.back().positiveRadius.empty()) {
        const Frame committedCenter = addFreePoint(
            service, 13, 22, c4Candidates.back().centerX, c4Candidates.back().centerY);
        tests.expect(committedCenter.type == MessageType::GeometryMutationResult,
            "GeometryService exact candidate center materializes directly");
        const Frame committedCircle = addCircleCenterRadius(
            service, 14, 23, 22, c4Candidates.back().positiveRadius);
        tests.expect(committedCircle.type == MessageType::GeometryMutationResult,
            "GeometryService exact candidate radius materializes without rebuilding sqrt[r^2]");

        // Basic line constructions must not return to the general (m,b) Solve path.
        // In the mmPlot common-tangent regression, C4 and the materialized C18-equivalent circle have nested radicals
        // but still possess an exact finite tangent set.
        const Frame commonTangents = circleCommonTangentQuery(
            service, 15, 21, 23, {-20.0, 20.0, -20.0, 20.0});
        const auto commonTangentLines = decodeLineCandidates(commonTangents);
        tests.expect(commonTangents.type == MessageType::GeometryQueryResult
                && (commonTangents.flags & 0x0008u) == 0
                && !commonTangentLines.empty(),
            "GeometryService deep Circle/Circle common tangent stays on primitive exact geometry");

        const Frame farPoint = addFreePoint(service, 16, 24, "100", "100");
        tests.expect(farPoint.type == MessageType::GeometryMutationResult,
            "GeometryService deep tangent-through-point creates the external Point");
        const Frame pointTangents = pointCircleTangentQuery(
            service, 17, 24, 23, {-200.0, 200.0, -200.0, 200.0});
        const auto pointTangentLines = decodeLineCandidates(pointTangents);
        tests.expect(pointTangents.type == MessageType::GeometryQueryResult
                && (pointTangents.flags & 0x0008u) == 0
                && pointTangentLines.size() == 2,
            "GeometryService deep Point/Circle tangent returns both exact f(x) lines");

        const Frame twoPoints = twoPointLineQuery(
            service, 18, 20, 22, {-20.0, 20.0, -20.0, 20.0});
        const auto twoPointLines = decodeLineCandidates(twoPoints);
        tests.expect(twoPoints.type == MessageType::GeometryQueryResult
                && (twoPoints.flags & 0x0008u) == 0
                && twoPointLines.size() == 1,
            "GeometryService deep two-Point line bypasses Solve and returns one exact line");

        // Regression from an mmPlot screen report: after saving circle/parabola intersections as quadratic Roots,
        // the two-point command must still prove an exact line.
        const Frame rootPoint = addFreePoint(
            service, 180, 180, "root[{-15/4,0,1},1]", "15/4");
        const Frame centerPoint = addFreePoint(service, 181, 181, "0", "17/4");
        tests.expect(rootPoint.type == MessageType::GeometryMutationResult
                && centerPoint.type == MessageType::GeometryMutationResult,
            "GeometryService stores the screenshot's quadratic Root point and circle center");
        const Frame rootLine = twoPointLineQuery(
            service, 182, 180, 181, {-4.0751, 3.4621, 0.10472, 6.0693});
        const auto rootLines = decodeLineCandidates(rootLine);
        tests.expect(rootLine.type == MessageType::GeometryQueryResult
                && (rootLine.flags & 0x0008u) == 0
                && rootLines.size() == 1
                && rootLines.front() == LineWireValue{
                    "0", "17/4", "1", "17/4+1/15sqrt[15]"},
            "GeometryService two-Point line with quadratic Root returns the correct exact slope");

        // Vertical construction regression: a line through a point parallel to the y-axis or perpendicular to the x-axis
        // is a valid Line figure even though it cannot be represented as y=f(x).
        const Frame verticalPoint = addFreePoint(service, 19, 25, "7/3", "5/2");
        tests.expect(verticalPoint.type == MessageType::GeometryMutationResult,
            "GeometryService vertical-line regression creates the Point");
        const Frame parallelYAxis = pointDirectionQuery(
            service, 20, 25, false, true, {-10.0, 10.0, -10.0, 10.0});
        const auto parallelYAxisLines = decodeLineCandidates(parallelYAxis);
        tests.expect(parallelYAxisLines.size() == 1
                && parallelYAxisLines[0].x0 == "7/3"
                && parallelYAxisLines[0].x1 == "7/3",
            "GeometryService Point+y-axis parallel returns an exact vertical Line");
        const Frame perpendicularXAxis = pointDirectionQuery(
            service, 21, 25, true, false, {-10.0, 10.0, -10.0, 10.0});
        const auto perpendicularXAxisLines = decodeLineCandidates(perpendicularXAxis);
        tests.expect(perpendicularXAxisLines.size() == 1
                && perpendicularXAxisLines[0].x0 == "7/3"
                && perpendicularXAxisLines[0].x1 == "7/3",
            "GeometryService Point+x-axis perpendicular returns an exact vertical Line");

        // Coordinate axes are temporary construction supports. Intersection queries pass them as explicit lines
        // without requiring a saved Geometry object.
        const Frame axisCenter = addFreePoint(service, 22, 26, "0", "0");
        tests.expect(axisCenter.type == MessageType::GeometryMutationResult,
            "GeometryService axis-intersection regression creates center");
        const Frame axisCircle = addCircleCenterRadius(service, 23, 27, 26, "2");
        tests.expect(axisCircle.type == MessageType::GeometryMutationResult,
            "GeometryService axis-intersection regression creates Circle");
        const Frame xAxisCircle = explicitLineGeometryIntersectionQuery(
            service, 24, "0", "0", "1", "0", 27, {-3.0, 3.0, -3.0, 3.0});
        const auto xAxisCirclePoints = decodePointCandidates(xAxisCircle, 7);
        tests.expect(xAxisCirclePoints.size() == 2,
            "GeometryService explicit x-axis/Circle intersection returns both exact points");
        const Frame yAxisFormula = explicitLineFormulaIntersectionQuery(
            service, 25, "0", "0", "0", "1", "x^2+1", "x",
            {-3.0, 3.0, -3.0, 3.0});
        const auto yAxisFormulaPoints = decodePointCandidates(yAxisFormula, 7);
        tests.expect(yAxisFormulaPoints.size() == 1
                && yAxisFormulaPoints[0].x == "0"
                && yAxisFormulaPoints[0].y == "1",
            "GeometryService explicit y-axis/Formula intersection returns the exact point");

        // Handle intersections between circles with nested-radical centers using a bounded quadratic-extension tower,
        // rather than failing exact sign certification.
        const Frame nestedA = addFreePoint(
            service, 26, 28, "sqrt[4+2sqrt[2]]", "0");
        const Frame nestedB = addFreePoint(
            service, 27, 29, "-sqrt[4+2sqrt[2]]", "0");
        tests.expect(nestedA.type == MessageType::GeometryMutationResult
                && nestedB.type == MessageType::GeometryMutationResult,
            "GeometryService nested Circle intersection creates exact centers");
        const Frame nestedCircleA = addCircleCenterRadius(service, 28, 30, 28, "3");
        const Frame nestedCircleB = addCircleCenterRadius(service, 29, 31, 29, "3");
        tests.expect(nestedCircleA.type == MessageType::GeometryMutationResult
                && nestedCircleB.type == MessageType::GeometryMutationResult,
            "GeometryService nested Circle intersection creates exact circles");
        const Frame nestedIntersection = geometryIntersectionQuery(service, 30, 30, 31);
        const auto nestedIntersectionPoints = decodePointCandidates(nestedIntersection, 0);
        tests.expect(nestedIntersectionPoints.size() == 2,
            "GeometryService nested-radical Circle/Circle intersection returns both exact points");
    }

    const Frame minimum = formulaFeatureQuery(
        service, 201, 9, "x^2", {-2.0, 2.0, -2.0, 5.0});
    const auto minima = decodePointCandidates(minimum, 9);
    tests.expect(minimum.type == MessageType::GeometryQueryResult
            && (minimum.flags & 0x0001u) == 0
            && (minimum.flags & 0x0002u) == 0
            && minima.size() == 1
            && minima.front() == PointWireValue{"0", "0"},
        "Feature query retains exact rational quadratic extrema");

    const Frame maximum = formulaFeatureQuery(
        service, 202, 8, "-x^2", {-2.0, 2.0, -5.0, 2.0});
    const auto maxima = decodePointCandidates(maximum, 8);
    tests.expect(maximum.type == MessageType::GeometryQueryResult
            && maxima.size() == 1
            && std::abs(std::stod(maxima.front().x)) < 0.01,
        "Feature query distinguishes maximum from minimum");

    const Frame sineMaximum = formulaFeatureQuery(
        service, 205, 8, "sin[x]", {-4.0, 4.0, -2.0, 2.0});
    const auto sinePeaks = decodePointCandidates(sineMaximum, 8);
    tests.expect(sinePeaks.size() == 1 && (sineMaximum.flags & 0x0001u) == 0
            && sinePeaks.front() == PointWireValue{"Pi/2", "1"},
        "Feature query retains the exact trigonometric maximum in the current view");

    const auto bothExtrema = formulaFeatureQuery(
        service, 215, 13, "sin[x]", {-4.0, 4.0, -2.0, 2.0});
    const auto extrema = decodePointCandidates(bothExtrema, 13);
    tests.expect(extrema.size() == 2 && (bothExtrema.flags & 0x0001u) == 0
            && extrema[0] == PointWireValue{"-Pi/2", "-1"}
            && extrema[1] == PointWireValue{"Pi/2", "1"},
        "Unified extrema query retains both exact trigonometric minima and maxima");

    const Frame squaredSine = formulaFeatureQuery(
        service, 224, 13, "sin[x]^2", {-4.0, 4.0, -1.0, 2.0});
    const auto squaredSinePoints = decodePointCandidates(squaredSine, 13);
    tests.expect((squaredSine.flags & 0x0001u) == 0
            && squaredSinePoints.size() == 5
            && squaredSinePoints[0] == PointWireValue{"-Pi", "0"}
            && squaredSinePoints[1] == PointWireValue{"-Pi/2", "1"}
            && squaredSinePoints[2] == PointWireValue{"0", "0"}
            && squaredSinePoints[3] == PointWireValue{"Pi/2", "1"}
            && squaredSinePoints[4] == PointWireValue{"Pi", "0"},
        "Feature query retains exact minima and maxima of even trigonometric powers");

    const Frame cubicExtrema = formulaFeatureQuery(
        service, 225, 13, "x^3-3x", {-3.0, 3.0, -5.0, 5.0});
    const auto cubicPoints = decodePointCandidates(cubicExtrema, 13);
    tests.expect((cubicExtrema.flags & 0x0001u) == 0
            && cubicPoints.size() == 2
            && cubicPoints[0] == PointWireValue{"-1", "2"}
            && cubicPoints[1] == PointWireValue{"1", "-2"},
        "Feature query solves cubic stationary points exactly");

    const Frame quarticMinimum = formulaFeatureQuery(
        service, 226, 9, "x^4", {-2.0, 2.0, -1.0, 5.0});
    const auto quarticPoints = decodePointCandidates(quarticMinimum, 9);
    tests.expect((quarticMinimum.flags & 0x0001u) == 0
            && quarticPoints == std::vector<PointWireValue>{{"0", "0"}},
        "Feature query proves a flat quartic minimum using the fourth derivative");

    const Frame cubicInflection = formulaFeatureQuery(
        service, 227, 13, "x^3", {-2.0, 2.0, -2.0, 2.0});
    tests.expect((cubicInflection.flags & 0x0001u) == 0
            && decodePointCandidates(cubicInflection, 13).empty(),
        "Feature query excludes exact stationary inflections");

    // Check exact stationary coordinates, extremum classification, and solver composition at the actual transport boundary.
    const auto irrationalMaximum = formulaFeatureQuery(
        service, 310, 8, "x^3-x", {-3.0, 3.0, -5.0, 5.0});
    const auto irrationalMinimum = formulaFeatureQuery(
        service, 311, 9, "x^3-x", {-3.0, 3.0, -5.0, 5.0});
    const auto irrationalMaxima = decodePointCandidates(irrationalMaximum, 8);
    const auto irrationalMinima = decodePointCandidates(irrationalMinimum, 9);
    tests.expect(irrationalMaximum.flags == 0 && irrationalMaxima.size() == 1
            && irrationalMaxima.front().x == "-sqrt[3]/3"
            && irrationalMinimum.flags == 0 && irrationalMinima.size() == 1
            && irrationalMinima.front().x == "sqrt[3]/3",
        "Feature query classifies irrational cubic stationary points without losing exact coordinates");
    const auto quintic = formulaFeatureQuery(service, 312, 13, "x^5-5x", {-3.0, 3.0, -5.0, 5.0});
    tests.expect(quintic.flags == 0 && decodePointCandidates(quintic, 13)
            == std::vector<PointWireValue>{{"-1", "4"}, {"1", "-4"}},
        "Feature query solves the quartic derivative of a quintic exactly");
    const auto algebraicQuadratic = formulaFeatureQuery(
        service, 313, 9, "sqrt[2]*x^2-x", {-3.0, 3.0, -5.0, 5.0});
    const auto algebraicVertices = decodePointCandidates(algebraicQuadratic, 9);
    tests.expect(algebraicQuadratic.flags == 0 && algebraicVertices.size() == 1
            && algebraicVertices.front().x == "1/(2sqrt[2])",
        "Feature query keeps the exact vertex of an algebraic-coefficient quadratic");
    const auto piQuadratic = formulaFeatureQuery(service, 314, 9, "Pi*x^2-x", {-3.0, 3.0, -5.0, 5.0});
    const auto piVertices = decodePointCandidates(piQuadratic, 9);
    tests.expect(piQuadratic.flags == 0 && piVertices.size() == 1 && piVertices.front().x == "1/(2Pi)",
        "Feature query proves the coefficient sign of a transcendental-coefficient quadratic");
    const auto shiftedSine = formulaFeatureQuery(service, 315, 13, "sin[x]+1", {-3.0, 3.0, -1.0, 3.0});
    tests.expect(shiftedSine.flags == 0 && decodePointCandidates(shiftedSine, 13)
            == std::vector<PointWireValue>{{"-Pi/2", "0"}, {"Pi/2", "2"}},
        "Feature query connects a shifted sine to D and periodic solve");
    const auto scaledSine = formulaFeatureQuery(service, 316, 13, "2sin[x]", {-3.0, 3.0, -3.0, 3.0});
    tests.expect(scaledSine.flags == 0 && decodePointCandidates(scaledSine, 13)
            == std::vector<PointWireValue>{{"-Pi/2", "-2"}, {"Pi/2", "2"}},
        "Feature query retains exact extrema after constant multiplication");
    const auto exponentialMinimum = formulaFeatureQuery(service, 317, 9, "exp[x]-2x", {-3.0, 3.0, -5.0, 5.0});
    tests.expect(exponentialMinimum.flags == 0 && decodePointCandidates(exponentialMinimum, 9)
            == std::vector<PointWireValue>{{"log[2]", "2-2log[2]"}},
        "Feature query normalizes an exponential derivative before exact solve");
    const auto exponentialProduct = formulaFeatureQuery(service, 318, 8, "x*exp[-x]", {-3.0, 3.0, -5.0, 5.0});
    tests.expect(exponentialProduct.flags == 0 && decodePointCandidates(exponentialProduct, 8)
            == std::vector<PointWireValue>{{"1", "exp[-1]"}},
        "Feature query removes only a proved nonzero exponential factor");
    const auto rationalExponential = formulaFeatureQuery(
        service, 319, 8, "(exp[3]*x-1)/x^2", {-3.0, 3.0, -200.0, 150.0});
    const auto rationalExponentialPoints = decodePointCandidates(rationalExponential, 8);
    tests.expect(rationalExponential.flags == 0 && rationalExponentialPoints.size() == 1
            && rationalExponentialPoints.front().x == "2/exp[3]",
        "Feature query solves the derivative numerator while excluding its original pole");
    const auto flatEighth = formulaFeatureQuery(service, 320, 9, "x^8", {-2.0, 2.0, -1.0, 5.0});
    tests.expect(flatEighth.flags == 0 && decodePointCandidates(flatEighth, 9)
            == std::vector<PointWireValue>{{"0", "0"}},
        "Feature query proves a higher-order flat minimum");
    const auto cusp = formulaFeatureQuery(service, 321, 13, "abs[x]", {-2.0, 2.0, -1.0, 5.0});
    tests.expect((cusp.flags & 0x0001u) != 0 && decodePointCandidates(cusp, 13)
            == std::vector<PointWireValue>{{"0", "0"}},
        "Feature query keeps nonsmooth extrema on the domain-aware fallback path");
    const auto densePeriodic = formulaFeatureQuery(service, 322, 13, "sin[2000x]", {-4.0, 4.0, -2.0, 2.0});
    tests.expect(densePeriodic.type == MessageType::GeometryQueryResult
            && (densePeriodic.flags & 0x0008u) != 0 && (densePeriodic.flags & 0x0001u) == 0,
        "Feature query reports periodic enumeration limits instead of claiming an exact empty set");

    const auto rationalPair = formulaHorizontalQuery(
        service, 323, "(x^2-1)/(x+2)", "x-1", {-3.0, 3.0, -30.0, 30.0});
    tests.expect(rationalPair.flags == 0 && decodePointCandidates(rationalPair, 2)
            == std::vector<PointWireValue>{{"1", "0"}},
        "Formula intersection connects rational functions to existing exact solve without duplicates");
    const auto reciprocalPair = formulaHorizontalQuery(service, 324, "1/x", "x", {-3.0, 3.0, -5.0, 5.0});
    tests.expect(reciprocalPair.flags == 0 && decodePointCandidates(reciprocalPair, 2)
            == std::vector<PointWireValue>{{"-1", "-1"}, {"1", "1"}},
        "Formula intersection preserves reciprocal domain exclusions");
    const auto radicalPair = formulaHorizontalQuery(service, 325, "sqrt[x]", "x", {-3.0, 3.0, -5.0, 5.0});
    tests.expect(radicalPair.flags == 0 && decodePointCandidates(radicalPair, 2)
            == std::vector<PointWireValue>{{"0", "0"}, {"1", "1"}},
        "Formula intersection connects principal-radical solve and real branch validation");
    const auto shiftedTrigPair = formulaHorizontalQuery(service, 326, "sin[x]+1", "cos[x]+1", {-3.0, 3.0, -5.0, 5.0});
    const auto shiftedTrigPoints = decodePointCandidates(shiftedTrigPair, 2);
    tests.expect(shiftedTrigPair.flags == 0 && shiftedTrigPoints.size() == 2
            && shiftedTrigPoints[0].x == "-3Pi/4" && shiftedTrigPoints[1].x == "Pi/4",
        "Formula intersection cancels a common shift without falling back to sampled curves");
    const auto excludedRoots = formulaHorizontalQuery(service, 327, "1/x", "x", {-3.0, 3.0, -0.1, 0.1});
    tests.expect(excludedRoots.flags == 0 && decodePointCandidates(excludedRoots, 2).empty(),
        "Formula intersection returns an authoritative exact empty viewport result");
    const auto closeExactRoots = formulaHorizontalQuery(service, 328,
        "(x-1)*(x-1000000000001/1000000000000)", "0", {-3.0, 3.0, -5.0, 5.0});
    tests.expect(closeExactRoots.flags == 0 && decodePointCandidates(closeExactRoots, 2).size() == 2,
        "Formula intersection never merges distinct exact roots only 1e-12 apart");
    const auto exponentialSine = formulaFeatureQuery(service, 329, 13, "exp[x]*sin[x]", {-3.0, 3.0, -20.0, 20.0});
    tests.expect(exponentialSine.flags == 0 && decodePointCandidates(exponentialSine, 13).size() == 2,
        "Feature query connects exponential factor removal to periodic stationary-point solve");
    const auto numericTrigPair = formulaHorizontalQuery(
        service, 330, "sin[x]", "cos[2x]", {-3.0, 3.0, -2.0, 2.0});
    tests.expect((numericTrigPair.flags & 0x0001u) != 0 && decodePointCandidates(numericTrigPair, 2).size() == 3,
        "Formula intersection preserves negative and positive numerical roots after residual verification");

    const auto exactCurvePoint = formulaPointAtXQuery(
        service, 216, "x^2", "3/2", {-3.0, 3.0, -1.0, 5.0});
    const auto exactPoints = decodePointCandidates(exactCurvePoint, 14);
    tests.expect(exactPoints.size() == 1
            && exactPoints.front() == PointWireValue{"3/2", "9/4"},
        "Point on curve at x retains exact rational coordinates");

    const auto twoCurvePoints = formulaHorizontalQuery(
        service, 217, "x^2", "4", {-3.0, 3.0, -1.0, 5.0});
    const auto horizontalPoints = decodePointCandidates(twoCurvePoints, 2);
    tests.expect(horizontalPoints.size() == 2
            && std::any_of(horizontalPoints.begin(), horizontalPoints.end(), [](const auto& point) {
                return point.y == "4" && (point.x == "-2" || point.x == "-sqrt[16]/2");
            })
            && std::any_of(horizontalPoints.begin(), horizontalPoints.end(), [](const auto& point) {
                return point.y == "4" && (point.x == "2" || point.x == "sqrt[16]/2");
            }),
        "Point on curve at y enumerates both exact branches within the viewport");

    const Frame boundaryMinimum = formulaFeatureQuery(
        service, 206, 9, "sqrt[x]", {-2.0, 2.0, -1.0, 2.0});
    const auto boundaryPoints = decodePointCandidates(boundaryMinimum, 9);
    tests.expect(boundaryPoints.size() == 1
            && boundaryPoints.front() == PointWireValue{"0", "0"},
        "Feature query includes a genuine closed-domain minimum at x=0");

    const Frame cuspMinimum = formulaFeatureQuery(
        service, 207, 9, "abs[x]", {-2.0, 2.0, -1.0, 3.0});
    const auto cuspPoints = decodePointCandidates(cuspMinimum, 9);
    tests.expect(cuspPoints.size() == 1
            && std::abs(decimalOrRational(cuspPoints.front().x)) < 0.01
            && std::abs(decimalOrRational(cuspPoints.front().y)) < 0.01,
        "Feature query includes a nonsmooth local minimum");

    const Frame isolated = formulaFeatureQuery(
        service, 203, 10, "x^(1/x)", {-3.0, 3.0, -30.0, 10.0});
    const auto isolatedPoints = decodePointCandidates(isolated, 10);
    tests.expect(isolated.type == MessageType::GeometryQueryResult
            && (isolated.flags & 0x0001u) == 0
            && (isolated.flags & 0x0008u) != 0
            && isolatedPoints.size() == 2
            && isolatedPoints[0] == PointWireValue{"-1", "-1"}
            && isolatedPoints[1] == PointWireValue{"-1/2", "4"},
        "Feature query returns exact isolated domain points with partial-domain indication");

    const Frame jump = formulaFeatureQuery(
        service, 204, 10, "floor[x]", {-2.0, 2.0, -3.0, 3.0});
    tests.expect(jump.type == MessageType::GeometryQueryResult
            && decodePointCandidates(jump, 10).empty(),
        "Feature query does not treat floor jump endpoints as isolated domain points");

    const Frame removable = formulaFeatureQuery(
        service, 208, 11, "(x^2-1)/(x-1)", {-3.0, 3.0, -2.0, 5.0});
    const auto holePoints = decodePointCandidates(removable, 11);
    tests.expect(removable.type == MessageType::GeometryQueryResult
            && holePoints.size() == 1
            && holePoints.front() == PointWireValue{"1", "2"},
        "Feature query proves the hole of a cancelled rational function at (1,2)");

    const Frame zeroPowerHole = formulaFeatureQuery(
        service, 209, 11, "x^0", {-2.0, 2.0, -1.0, 2.0});
    const auto zeroPowerPoints = decodePointCandidates(zeroPowerHole, 11);
    tests.expect(zeroPowerPoints.size() == 1
            && zeroPowerPoints.front() == PointWireValue{"0", "1"},
        "Feature query represents the excluded 0^0 as an open hole marker");

    const Frame sineHole = formulaFeatureQuery(
        service, 210, 11, "sin[x]/x", {-2.0, 2.0, -2.0, 2.0});
    const auto sineHolePoints = decodePointCandidates(sineHole, 11);
    tests.expect(sineHolePoints.size() == 1
            && sineHolePoints.front() == PointWireValue{"0", "1"},
        "Feature query proves a non-polynomial removable hole");

    const Frame tangentAsymptotes = formulaFeatureQuery(
        service, 211, 12, "tan[x]", {-10.0, 10.0, -1.0, 1.0});
    const auto tangentLines = decodeLineCandidates(tangentAsymptotes, 12);
    tests.expect(tangentLines.size() == 6
            && tangentLines.front().x0 == tangentLines.front().x1
            && tangentLines.front().y0 == "0"
            && tangentLines.front().y1 == "1",
        "Feature query enumerates the six exact tangent asymptotes visible in [-10,10]");

    const Frame narrowTangent = formulaFeatureQuery(
        service, 212, 12, "tan[x]", {-1.0, 1.0, -1.0, 1.0});
    tests.expect(narrowTangent.type == MessageType::GeometryQueryResult
            && decodeLineCandidates(narrowTangent, 12).empty(),
        "Feature query clips the infinite asymptote family to the current view");

    const Frame logAsymptote = formulaFeatureQuery(
        service, 213, 12, "log[x]", {-2.0, 2.0, -1.0, 1.0});
    const auto logLines = decodeLineCandidates(logAsymptote, 12);
    tests.expect(logLines.size() == 1
            && logLines.front() == LineWireValue{"0", "0", "0", "1"},
        "Feature query includes a one-sided vertical asymptote at the log boundary");

    const Frame poleIsNotHole = formulaFeatureQuery(
        service, 214, 11, "1/(x-1)", {-2.0, 3.0, -2.0, 2.0});
    tests.expect(poleIsNotHole.type == MessageType::GeometryQueryResult
            && decodePointCandidates(poleIsNotHole, 11).empty(),
        "Feature query does not treat poles as holes");

    const auto floorJumps = formulaFeatureQuery(
        service, 218, 15, "floor[x]", {-1.5, 1.5, -3.0, 3.0});
    const auto floorSides = decodePointCandidates(floorJumps, 15);
    tests.expect(floorJumps.type == MessageType::GeometryQueryResult
            && (floorJumps.flags & 0x0001u) == 0
            && floorSides.size() == 6
            && std::find(floorSides.begin(), floorSides.end(), PointWireValue{"0", "-1"}) != floorSides.end()
            && std::find(floorSides.begin(), floorSides.end(), PointWireValue{"0", "0"}) != floorSides.end(),
        "Discontinuity query exposes exact left and right ordinates of floor steps");

    const auto ceilJumps = decodePointCandidates(formulaFeatureQuery(
        service, 219, 15, "ceil[x]", {-0.5, 0.5, -2.0, 2.0}), 15);
    tests.expect(ceilJumps.size() == 2
            && std::find(ceilJumps.begin(), ceilJumps.end(), PointWireValue{"0", "0"}) != ceilJumps.end()
            && std::find(ceilJumps.begin(), ceilJumps.end(), PointWireValue{"0", "1"}) != ceilJumps.end(),
        "Ceil jump keeps the defined left ordinate and open right ordinate");

    const auto signJumps = decodePointCandidates(formulaFeatureQuery(
        service, 220, 15, "sign[x]", {-0.5, 0.5, -2.0, 2.0}), 15);
    tests.expect(signJumps.size() == 3
            && std::find(signJumps.begin(), signJumps.end(), PointWireValue{"0", "-1"}) != signJumps.end()
            && std::find(signJumps.begin(), signJumps.end(), PointWireValue{"0", "0"}) != signJumps.end()
            && std::find(signJumps.begin(), signJumps.end(), PointWireValue{"0", "1"}) != signJumps.end(),
        "Sign jump keeps both open sides and the separately defined point");

    const auto compositeJumps = decodePointCandidates(formulaFeatureQuery(
        service, 229, 15, "floor[x]+x", {-0.5, 0.5, -2.0, 2.0}), 15);
    tests.expect(compositeJumps.size() == 2
            && std::find(compositeJumps.begin(), compositeJumps.end(),
                PointWireValue{"0", "-1"}) != compositeJumps.end()
            && std::find(compositeJumps.begin(), compositeJumps.end(),
                PointWireValue{"0", "0"}) != compositeJumps.end(),
        "A continuous summand does not erase the two exact limits of a step");

    const auto cancelledJump = decodePointCandidates(formulaFeatureQuery(
        service, 231, 15, "floor[x]*sin[x]", {-0.5, 0.5, -2.0, 2.0}), 15);
    tests.expect(cancelledJump.empty(),
        "A continuous zero factor cancels a candidate step jump at the origin");

    const auto tangentLevel = decodePointCandidates(formulaFeatureQuery(
        service, 221, 15, "floor[x^2]", {-0.5, 0.5, -1.0, 2.0}), 15);
    tests.expect(tangentLevel.empty(),
        "A tangential integer level does not create a false discontinuity");

    const auto clippedJumps = decodePointCandidates(formulaFeatureQuery(
        service, 222, 15, "floor[x]", {-0.5, 0.5, -0.5, 0.5}), 15);
    tests.expect(clippedJumps.size() == 1 && clippedJumps.front() == PointWireValue{"0", "0"},
        "Discontinuity candidates are clipped by the visible y range");

    for (std::uint8_t operation : {std::uint8_t{12}, std::uint8_t{16}}) {
        const auto lines = decodeLineCandidates(formulaFeatureQuery(
            service, 240 + operation, operation, "tan[x]/x", {-10.0, 10.0, -2.0, 2.0}), operation);
        tests.expect(lines.size() == 6 && std::none_of(lines.begin(), lines.end(), [](const auto& line) {
                return line.x0 == "0" && line.x1 == "0";
            }),
            "Feature query: tangent quotient exposes periodic asymptotes but not its origin hole");
        const auto exponential = decodeLineCandidates(formulaFeatureQuery(
            service, 260 + operation, operation, "(E^(3x)-1)/x^2",
            {-18.847, 19.467, -16.102, 14.217}), operation);
        tests.expect(std::find(exponential.begin(), exponential.end(),
                LineWireValue{"0", "0", "0", "1"}) != exponential.end(),
            "Feature query: cancelled exponential numerator retains the proven vertical asymptote");
        const auto oscillation = decodeLineCandidates(formulaFeatureQuery(
            service, 280 + operation, operation, "sin[1/x]", {-1.0, 1.0, -1.0, 1.0}), operation);
        tests.expect(std::none_of(oscillation.begin(), oscillation.end(), [](const auto& line) {
                return line.x0 == "0" && line.x1 == "0";
            }),
            "Feature query: unresolved infinite oscillation is not a vertical asymptote");
    }

    const auto reciprocalAsymptotes = decodeLineCandidates(formulaFeatureQuery(
        service, 223, 16, "1/x", {-2.0, 2.0, -2.0, 2.0}), 16);
    tests.expect(reciprocalAsymptotes.size() == 2
            && std::find(reciprocalAsymptotes.begin(), reciprocalAsymptotes.end(),
                LineWireValue{"0", "0", "0", "1"}) != reciprocalAsymptotes.end()
            && std::find(reciprocalAsymptotes.begin(), reciprocalAsymptotes.end(),
                LineWireValue{"0", "0", "1", "0"}) != reciprocalAsymptotes.end(),
        "General asymptote query combines exact vertical and horizontal lines without duplicates");

    const auto oblique = decodeLineCandidates(formulaFeatureQuery(
        service, 224, 16, "(2x^2+3)/(x+1)", {-5.0, 5.0, -10.0, 10.0}), 16);
    tests.expect(oblique.size() == 2
            && std::find(oblique.begin(), oblique.end(),
                LineWireValue{"0", "-2", "1", "0"}) != oblique.end(),
        "Rational oblique asymptote retains its exact slope and intercept");

    const auto atanAsymptotes = decodeLineCandidates(formulaFeatureQuery(
        service, 225, 16, "atan[x]", {-5.0, 5.0, -2.0, 2.0}), 16);
    tests.expect(atanAsymptotes.size() == 2,
        "Atan has two distinct symbolic horizontal asymptotes");

    const auto exponentialAsymptotes = decodeLineCandidates(formulaFeatureQuery(
        service, 230, 16, "exp[-x]", {-3.0, 3.0, -1.0, 5.0}), 16);
    tests.expect(exponentialAsymptotes.size() == 1
            && exponentialAsymptotes.front() == LineWireValue{"0", "0", "1", "0"},
        "A one-sided horizontal asymptote need not exist at both infinities");

    const auto radicalAsymptotes = decodeLineCandidates(formulaFeatureQuery(
        service, 232, 16, "sqrt[x^2+1]", {-2.0, 2.0, -2.0, 2.0}), 16);
    tests.expect(radicalAsymptotes.size() == 2
            && std::find(radicalAsymptotes.begin(), radicalAsymptotes.end(),
                LineWireValue{"0", "0", "1", "1"}) != radicalAsymptotes.end()
            && std::find(radicalAsymptotes.begin(), radicalAsymptotes.end(),
                LineWireValue{"0", "0", "1", "-1"}) != radicalAsymptotes.end(),
        "A radical can have distinct oblique asymptotes at positive and negative infinity");

    const auto polynomialAsymptotes = decodeLineCandidates(formulaFeatureQuery(
        service, 226, 16, "x^2", {-5.0, 5.0, -10.0, 10.0}), 16);
    const auto oscillatoryAsymptotes = decodeLineCandidates(formulaFeatureQuery(
        service, 227, 16, "sin[x]", {-5.0, 5.0, -2.0, 2.0}), 16);
    tests.expect(polynomialAsymptotes.empty() && oscillatoryAsymptotes.empty(),
        "Unbounded polynomial and bounded oscillation cannot pass finite residual limit proof");

    const auto outsideAsymptote = decodeLineCandidates(formulaFeatureQuery(
        service, 228, 16, "1/x+100", {-2.0, 2.0, -2.0, 2.0}), 16);
    tests.expect(outsideAsymptote.size() == 1
            && outsideAsymptote.front() == LineWireValue{"0", "0", "0", "1"},
        "Horizontal asymptotes outside the y viewport are not offered");
}

} // namespace mmcal::tests
