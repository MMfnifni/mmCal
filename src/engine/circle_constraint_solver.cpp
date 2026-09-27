#include "circle_constraint_solver.hpp"

#include "geometry/primitive_circle_constraint_ir.hpp"

#include "numeric/big_float.hpp"
#include "numeric/big_int.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <limits>
#include <memory>
#include <numbers>
#include <optional>
#include <utility>
#include <vector>

namespace mmcal::engine {
namespace {

constexpr std::size_t kConstraintCount = 3;
constexpr std::size_t kMaximumUnknowns = 6;
constexpr double kFormulaValidationTolerance = 2.0e-7;
constexpr double kLinearTolerance =
    512.0 * std::numeric_limits<double>::epsilon();
constexpr double kPrimitiveBaseTolerance =
    512.0 * std::numeric_limits<double>::epsilon();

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
    if (value.exponent() < std::numeric_limits<int>::min())
        return 0.0;
    if (value.exponent() > std::numeric_limits<int>::max())
        return value.isNegative() ? -std::numeric_limits<double>::infinity()
                                  : std::numeric_limits<double>::infinity();
    return static_cast<double>(std::ldexp(significand, static_cast<int>(value.exponent())));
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

struct FormulaValue final {
    double y = 0.0;
    double derivative = 0.0;
    double normalX = 0.0;
    double normalY = 1.0;
};

[[nodiscard]] double finiteDifferenceStep(double value) noexcept {
    const double adjacent = std::nextafter(value, std::numeric_limits<double>::infinity());
    const double ulp = std::isfinite(adjacent) ? std::abs(adjacent - value) : 0.0;
    return std::max(2.0e-6, 64.0 * ulp);
}

[[nodiscard]] double floatingResolution(double value) noexcept {
    if (!std::isfinite(value))
        return std::numeric_limits<double>::infinity();
    const double upward = std::nextafter(value, std::numeric_limits<double>::infinity());
    const double downward = std::nextafter(value, -std::numeric_limits<double>::infinity());
    double result = 0.0;
    if (std::isfinite(upward))
        result = std::max(result, std::abs(upward - value));
    if (std::isfinite(downward))
        result = std::max(result, std::abs(value - downward));
    return result;
}

class FormulaRuntime final {
public:
    explicit FormulaRuntime(const NumericCircleFormulaConstraint& formula)
        : executor_(formula.program, 80, formula.angles) {}

    [[nodiscard]] std::optional<double> value(double x) {
        if (!std::isfinite(x))
            return std::nullopt;
        const plot::PlotNumericResult result = executor_.evaluate(bigFloatFromDouble(x, 80));
        if (!result.finite())
            return std::nullopt;
        const double converted = bigFloatToDouble(result.value);
        return std::isfinite(converted) ? std::optional<double>{converted} : std::nullopt;
    }

    [[nodiscard]] std::optional<FormulaValue> valueAndDerivative(double x) {
        const auto center = value(x);
        if (!center)
            return std::nullopt;

        // Relative-to-origin steps become enormous after a translated viewport
        // (x=1e9 made the old step 2000). Use an absolute floor plus local ulps.
        const double step = finiteDifferenceStep(x);
        const auto left = value(x - step);
        const auto right = value(x + step);
        double derivative = 0.0;
        if (left && right) {
            derivative = (*right - *left) / (2.0 * step);
        }
        else if (right) {
            const auto right2 = value(x + 2.0 * step);
            derivative = right2
                ? (-3.0 * *center + 4.0 * *right - *right2) / (2.0 * step)
                : (*right - *center) / step;
        }
        else if (left) {
            const auto left2 = value(x - 2.0 * step);
            derivative = left2
                ? (3.0 * *center - 4.0 * *left + *left2) / (2.0 * step)
                : (*center - *left) / step;
        }
        else {
            return std::nullopt;
        }
        const double norm = std::hypot(1.0, derivative);
        if (!std::isfinite(derivative) || !std::isfinite(norm) || norm == 0.0)
            return std::nullopt;
        return FormulaValue{*center, derivative, -derivative / norm, 1.0 / norm};
    }

private:
    plot::BigFloatPlotExecutor executor_;
};

[[nodiscard]] bool finiteBounds(const CircleConstraintSearchBounds& bounds) noexcept {
    const double xSpan = bounds.xMaximum - bounds.xMinimum;
    const double ySpan = bounds.yMaximum - bounds.yMinimum;
    return std::isfinite(bounds.xMinimum) && std::isfinite(bounds.xMaximum)
        && std::isfinite(bounds.yMinimum) && std::isfinite(bounds.yMaximum)
        && std::isfinite(xSpan) && std::isfinite(ySpan)
        && xSpan > 0.0 && ySpan > 0.0;
}

[[nodiscard]] bool cancellationRequested(const NumericCircleSolveOptions& options) noexcept {
    return options.cancellation && options.cancellation->cancellationRequested();
}

[[nodiscard]] bool deadlineReached(
    const NumericCircleSolveOptions& options,
    std::chrono::steady_clock::time_point deadline) noexcept {
    return cancellationRequested(options) || std::chrono::steady_clock::now() >= deadline;
}

[[nodiscard]] std::optional<std::array<double, 3>> normalizedLine(
    const NumericCircleLineConstraint& line) {
    const double norm = std::hypot(line.a, line.b);
    if (!std::isfinite(norm) || norm == 0.0 || !std::isfinite(line.c))
        return std::nullopt;
    const std::array result{line.a / norm, line.b / norm, line.c / norm};
    return std::all_of(result.begin(), result.end(), [](double value) {
        return std::isfinite(value);
    }) ? std::optional{result} : std::nullopt;
}

[[nodiscard]] bool validConstraint(const NumericCircleConstraint& constraint) {
    if (const auto* point = std::get_if<NumericCirclePointConstraint>(&constraint))
        return std::isfinite(point->x) && std::isfinite(point->y);
    if (const auto* line = std::get_if<NumericCircleLineConstraint>(&constraint))
        return normalizedLine(*line).has_value();
    if (const auto* circle = std::get_if<NumericCircleCircleConstraint>(&constraint))
        return std::isfinite(circle->x) && std::isfinite(circle->y)
            && std::isfinite(circle->radius) && circle->radius > 0.0;
    if (const auto* radius = std::get_if<NumericCircleRadiusConstraint>(&constraint))
        return std::isfinite(radius->radius) && radius->radius > 0.0;
    return true;
}

[[nodiscard]] std::optional<std::array<double, 3>> canonicalLineKey(
    const NumericCircleLineConstraint& line) {
    const double divisor = std::abs(line.a) >= std::abs(line.b) ? line.a : line.b;
    if (!std::isfinite(divisor) || divisor == 0.0 || !std::isfinite(line.c))
        return std::nullopt;
    const std::array result{line.a / divisor, line.b / divisor, line.c / divisor};
    return std::all_of(result.begin(), result.end(), [](double value) {
        return std::isfinite(value);
    }) ? std::optional{result} : std::nullopt;
}

// This is deliberately an exact comparison after dominant-coefficient normalization.
// A tolerance based on |c| would merge distinct lines separated by only a few
// representable units after a large translation. Rank analysis handles merely
// near-dependent constraints; this preflight is only for truly repeated input.
[[nodiscard]] bool equivalentConstraint(
    const NumericCircleConstraint& lhs,
    const NumericCircleConstraint& rhs) {
    if (lhs.index() != rhs.index())
        return false;
    if (const auto* lhsPoint = std::get_if<NumericCirclePointConstraint>(&lhs)) {
        const auto& rhsPoint = std::get<NumericCirclePointConstraint>(rhs);
        return lhsPoint->x == rhsPoint.x && lhsPoint->y == rhsPoint.y;
    }
    if (const auto* lhsLine = std::get_if<NumericCircleLineConstraint>(&lhs)) {
        const auto left = canonicalLineKey(*lhsLine);
        const auto right = canonicalLineKey(std::get<NumericCircleLineConstraint>(rhs));
        if (!left || !right)
            return false;
        return *left == *right;
    }
    if (const auto* lhsCircle = std::get_if<NumericCircleCircleConstraint>(&lhs)) {
        const auto& rhsCircle = std::get<NumericCircleCircleConstraint>(rhs);
        return lhsCircle->x == rhsCircle.x && lhsCircle->y == rhsCircle.y
            && lhsCircle->radius == rhsCircle.radius;
    }
    if (const auto* lhsRadius = std::get_if<NumericCircleRadiusConstraint>(&lhs)) {
        return lhsRadius->radius == std::get<NumericCircleRadiusConstraint>(rhs).radius;
    }
    // Compiled programs intentionally have no semantic equality operation.
    return false;
}

[[nodiscard]] bool containsRepeatedConstraint(
    const std::vector<NumericCircleConstraint>& constraints) {
    for (std::size_t first = 0; first < constraints.size(); ++first)
        for (std::size_t second = first + 1; second < constraints.size(); ++second)
            if (equivalentConstraint(constraints[first], constraints[second]))
                return true;
    return false;
}

[[nodiscard]] double geometryScale(
    const std::vector<NumericCircleConstraint>& constraints,
    const CircleConstraintSearchBounds& bounds) {
    const double originX = bounds.xMinimum + (bounds.xMaximum - bounds.xMinimum) * 0.5;
    const double originY = bounds.yMinimum + (bounds.yMaximum - bounds.yMinimum) * 0.5;
    double result = std::max({
        1.0,
        std::abs(bounds.xMaximum - bounds.xMinimum),
        std::abs(bounds.yMaximum - bounds.yMinimum)});
    for (const auto& constraint : constraints) {
        if (const auto* point = std::get_if<NumericCirclePointConstraint>(&constraint))
            result = std::max(result, std::hypot(point->x - originX, point->y - originY));
        else if (const auto* circle = std::get_if<NumericCircleCircleConstraint>(&constraint))
            result = std::max({result, circle->radius,
                std::hypot(circle->x - originX, circle->y - originY)});
        else if (const auto* radius = std::get_if<NumericCircleRadiusConstraint>(&constraint))
            result = std::max(result, radius->radius);
        else if (const auto* line = std::get_if<NumericCircleLineConstraint>(&constraint)) {
            if (const auto normalized = normalizedLine(*line))
                result = std::max(result,
                    std::abs((*normalized)[0] * originX
                        + (*normalized)[1] * originY + (*normalized)[2]));
        }
    }
    return result;
}

[[nodiscard]] NumericCircleContactFamily lineFamily(int sign) noexcept {
    return sign > 0 ? NumericCircleContactFamily::LinePositiveSide
                    : NumericCircleContactFamily::LineNegativeSide;
}

[[nodiscard]] NumericCircleContactFamily circleFamily(
    int algebraicSign,
    double candidateRadius,
    double supportRadius) noexcept {
    if (algebraicSign > 0)
        return NumericCircleContactFamily::CircleExternal;
    return candidateRadius >= supportRadius
        ? NumericCircleContactFamily::CircleEnclosesSupport
        : NumericCircleContactFamily::CircleEnclosedBySupport;
}

[[nodiscard]] NumericCircleContact circleContact(
    const NumericCircleCandidate& candidate,
    const NumericCircleCircleConstraint& support,
    int algebraicSign) {
    NumericCircleContact result;
    result.family = circleFamily(algebraicSign, candidate.radius, support.radius);
    const double dx = support.x - candidate.centerX;
    const double dy = support.y - candidate.centerY;
    const double distance = std::hypot(dx, dy);
    if (!(distance > 0.0) || !std::isfinite(distance))
        return result;
    double direction = 1.0;
    if (algebraicSign < 0 && candidate.radius < support.radius)
        direction = -1.0;
    result.x = candidate.centerX + direction * candidate.radius * dx / distance;
    result.y = candidate.centerY + direction * candidate.radius * dy / distance;
    return result;
}

[[nodiscard]] std::size_t supportIdentity(const NumericCircleConstraint& constraint) noexcept {
    if (const auto* line = std::get_if<NumericCircleLineConstraint>(&constraint))
        return line->supportIdentity;
    if (const auto* circle = std::get_if<NumericCircleCircleConstraint>(&constraint))
        return circle->supportIdentity;
    if (const auto* formula = std::get_if<NumericCircleFormulaConstraint>(&constraint))
        return formula->supportIdentity;
    return 0;
}

[[nodiscard]] bool repeatedSupportContactsAreDistinct(
    const std::vector<NumericCircleConstraint>& constraints,
    const NumericCircleCandidate& candidate,
    double scale) {
    for (std::size_t first = 0; first < constraints.size(); ++first) {
        const std::size_t firstIdentity = supportIdentity(constraints[first]);
        if (firstIdentity == 0)
            continue;
        const NumericCircleContact& firstContact = candidate.contacts[first];
        for (std::size_t second = first + 1; second < constraints.size(); ++second) {
            if (supportIdentity(constraints[second]) != firstIdentity)
                continue;
            const NumericCircleContact& secondContact = candidate.contacts[second];
            const double tolerance = std::max({
                8.0 * candidate.uncertainty,
                64.0 * floatingResolution(firstContact.x),
                64.0 * floatingResolution(firstContact.y),
                64.0 * floatingResolution(firstContact.formulaParameter),
                64.0 * floatingResolution(secondContact.x),
                64.0 * floatingResolution(secondContact.y),
                64.0 * floatingResolution(secondContact.formulaParameter),
                scale * 2.0e-9});
            const auto* firstFormula = std::get_if<NumericCircleFormulaConstraint>(&constraints[first]);
            const auto* secondFormula = std::get_if<NumericCircleFormulaConstraint>(&constraints[second]);
            if (firstFormula && secondFormula) {
                if (!std::isfinite(firstContact.formulaParameter)
                    || !std::isfinite(secondContact.formulaParameter))
                    return false;
                if (std::abs(firstContact.formulaParameter - secondContact.formulaParameter)
                    <= tolerance)
                    return false;
                continue;
            }
            if (!std::isfinite(firstContact.x) || !std::isfinite(firstContact.y)
                || !std::isfinite(secondContact.x) || !std::isfinite(secondContact.y))
                return false;
            if (std::hypot(firstContact.x - secondContact.x, firstContact.y - secondContact.y)
                <= tolerance)
                return false;
        }
    }
    return true;
}

[[nodiscard]] double candidateDistance(
    const NumericCircleCandidate& lhs,
    const NumericCircleCandidate& rhs) noexcept {
    return std::max({
        std::abs(lhs.centerX - rhs.centerX),
        std::abs(lhs.centerY - rhs.centerY),
        std::abs(lhs.radius - rhs.radius)});
}

void appendUniqueCandidate(
    std::vector<NumericCircleCandidate>& candidates,
    NumericCircleCandidate candidate,
    double scale) {
    for (NumericCircleCandidate& existing : candidates) {
        const double roundoff = 2.0 * std::max({
            8.0 * std::numeric_limits<double>::epsilon() * scale,
            floatingResolution(candidate.centerX), floatingResolution(candidate.centerY),
            floatingResolution(candidate.radius), floatingResolution(existing.centerX),
            floatingResolution(existing.centerY), floatingResolution(existing.radius)});
        const double tolerance = std::max(
            roundoff,
            2.0 * std::max(candidate.uncertainty, existing.uncertainty));
        if (candidateDistance(existing, candidate) > tolerance)
            continue;
        if (candidate.maximumResidual < existing.maximumResidual)
            existing = std::move(candidate);
        return;
    }
    candidates.push_back(std::move(candidate));
}

void sortCandidates(std::vector<NumericCircleCandidate>& candidates) {
    std::sort(candidates.begin(), candidates.end(),
        [](const NumericCircleCandidate& lhs, const NumericCircleCandidate& rhs) {
            if (lhs.centerX != rhs.centerX)
                return lhs.centerX < rhs.centerX;
            if (lhs.centerY != rhs.centerY)
                return lhs.centerY < rhs.centerY;
            return lhs.radius < rhs.radius;
        });
}

// Point/Line/Circle/Radiusは，Q=H^2+K^2-R^2を導入すると各拘束が線形になる。
// 三本の線形式の解空間（通常は直線）をQの定義へ戻し，二次方程式だけを解く。
struct PrimitiveFrame final {
    double originX = 0.0;
    double originY = 0.0;
    double scale = 1.0;
};

[[nodiscard]] PrimitiveFrame primitiveFrame(
    const std::vector<NumericCircleConstraint>& constraints,
    const CircleConstraintSearchBounds& bounds) {
    PrimitiveFrame frame;
    std::size_t anchors = 0;
    const auto includeAnchor = [&](double x, double y) {
        const double divisor = static_cast<double>(anchors + 1);
        const double previousWeight = static_cast<double>(anchors) / divisor;
        frame.originX = frame.originX * previousWeight + x / divisor;
        frame.originY = frame.originY * previousWeight + y / divisor;
        ++anchors;
    };
    for (const auto& constraint : constraints) {
        if (const auto* point = std::get_if<NumericCirclePointConstraint>(&constraint))
            includeAnchor(point->x, point->y);
        else if (const auto* circle = std::get_if<NumericCircleCircleConstraint>(&constraint))
            includeAnchor(circle->x, circle->y);
    }
    if (anchors == 0) {
        frame.originX = bounds.xMinimum + (bounds.xMaximum - bounds.xMinimum) * 0.5;
        frame.originY = bounds.yMinimum + (bounds.yMaximum - bounds.yMinimum) * 0.5;
    }

    frame.scale = std::max(
        std::abs(bounds.xMaximum - bounds.xMinimum),
        std::abs(bounds.yMaximum - bounds.yMinimum));
    for (const auto& constraint : constraints) {
        if (const auto* point = std::get_if<NumericCirclePointConstraint>(&constraint)) {
            frame.scale = std::max(frame.scale,
                std::hypot(point->x - frame.originX, point->y - frame.originY));
        }
        else if (const auto* circle = std::get_if<NumericCircleCircleConstraint>(&constraint)) {
            frame.scale = std::max({frame.scale, circle->radius,
                std::hypot(circle->x - frame.originX, circle->y - frame.originY)});
        }
        else if (const auto* radius = std::get_if<NumericCircleRadiusConstraint>(&constraint)) {
            frame.scale = std::max(frame.scale, radius->radius);
        }
        else if (const auto* line = std::get_if<NumericCircleLineConstraint>(&constraint)) {
            if (const auto normalized = normalizedLine(*line)) {
                frame.scale = std::max(frame.scale,
                    std::abs((*normalized)[0] * frame.originX
                        + (*normalized)[1] * frame.originY + (*normalized)[2]));
            }
        }
    }
    return frame;
}

using PrimitiveFamily = geometry::PrimitiveCircleBranchFamily;
using PrimitiveConstraintIR = geometry::PrimitiveCircleConstraintIR<double>;
using LinearRow4 = geometry::PrimitiveCircleLinearRow4<double>;

[[nodiscard]] std::optional<PrimitiveConstraintIR> primitiveConstraintIR(
    const NumericCircleConstraint& constraint,
    const PrimitiveFrame& frame) {
    if (const auto* point = std::get_if<NumericCirclePointConstraint>(&constraint)) {
        const double x = (point->x - frame.originX) / frame.scale;
        const double y = (point->y - frame.originY) / frame.scale;
        return geometry::PrimitiveCirclePointIR<double>{x, y, x * x + y * y};
    }
    if (const auto* line = std::get_if<NumericCircleLineConstraint>(&constraint)) {
        const auto normalized = normalizedLine(*line);
        if (!normalized)
            return std::nullopt;
        const double localConstant = ((*normalized)[0] * frame.originX
            + (*normalized)[1] * frame.originY + (*normalized)[2]) / frame.scale;
        return geometry::PrimitiveCircleLineIR<double>{
            (*normalized)[0], (*normalized)[1], localConstant, 1.0, 1.0};
    }
    if (const auto* circle = std::get_if<NumericCircleCircleConstraint>(&constraint)) {
        const double x = (circle->x - frame.originX) / frame.scale;
        const double y = (circle->y - frame.originY) / frame.scale;
        const double radius = circle->radius / frame.scale;
        return geometry::PrimitiveCircleCircleIR<double>{
            x, y, radius, radius * radius, x * x + y * y};
    }
    if (const auto* radius = std::get_if<NumericCircleRadiusConstraint>(&constraint)) {
        return geometry::PrimitiveCircleRadiusIR<double>{radius->radius / frame.scale};
    }
    return std::nullopt;
}

[[nodiscard]] std::optional<LinearRow4> primitiveRow(
    const PrimitiveConstraintIR& constraint,
    int sign) {
    return geometry::primitiveCircleLinearRow(
        constraint, sign, 0.0, 1.0,
        [](double value, int factor) { return value * static_cast<double>(factor); },
        [](double value) { return -value; },
        [](double lhs, double rhs) { return lhs - rhs; });
}

enum class AffineSolveStatus { Success, Inconsistent, RankDeficient };

struct AffineLine4 final {
    AffineSolveStatus status = AffineSolveStatus::RankDeficient;
    std::array<double, 4> origin{};
    std::array<double, 4> direction{};
};

[[nodiscard]] AffineLine4 solveThreeLinearRows(const std::array<LinearRow4, 3>& rows) {
    std::array<std::array<double, 5>, 3> matrix{};
    for (std::size_t row = 0; row < 3; ++row) {
        double rowScale = 0.0;
        for (std::size_t column = 0; column < 4; ++column) {
            matrix[row][column] = rows[row].coefficient[column];
            rowScale = std::max(rowScale, std::abs(matrix[row][column]));
        }
        matrix[row][4] = rows[row].rhs;
        rowScale = std::max(rowScale, std::abs(matrix[row][4]));
        if (rowScale > 0.0)
            for (double& value : matrix[row])
                value /= rowScale;
    }

    std::array<int, 3> pivotColumns{-1, -1, -1};
    std::size_t rank = 0;
    for (std::size_t column = 0; column < 4 && rank < 3; ++column) {
        std::size_t pivot = rank;
        for (std::size_t row = rank + 1; row < 3; ++row)
            if (std::abs(matrix[row][column]) > std::abs(matrix[pivot][column]))
                pivot = row;
        if (std::abs(matrix[pivot][column]) <= kLinearTolerance)
            continue;
        if (pivot != rank)
            std::swap(matrix[pivot], matrix[rank]);
        const double divisor = matrix[rank][column];
        for (std::size_t current = column; current < 5; ++current)
            matrix[rank][current] /= divisor;
        for (std::size_t row = 0; row < 3; ++row) {
            if (row == rank)
                continue;
            const double factor = matrix[row][column];
            if (factor == 0.0)
                continue;
            for (std::size_t current = column; current < 5; ++current)
                matrix[row][current] -= factor * matrix[rank][current];
        }
        pivotColumns[rank] = static_cast<int>(column);
        ++rank;
    }

    for (std::size_t row = rank; row < 3; ++row) {
        double coefficientNorm = 0.0;
        for (std::size_t column = 0; column < 4; ++column)
            coefficientNorm = std::max(coefficientNorm, std::abs(matrix[row][column]));
        if (coefficientNorm <= kLinearTolerance
            && std::abs(matrix[row][4]) > kLinearTolerance)
            return {AffineSolveStatus::Inconsistent, {}, {}};
    }
    if (rank != 3)
        return {AffineSolveStatus::RankDeficient, {}, {}};

    std::array<bool, 4> isPivot{};
    for (int column : pivotColumns)
        isPivot[static_cast<std::size_t>(column)] = true;
    std::size_t freeColumn = 0;
    while (freeColumn < 4 && isPivot[freeColumn])
        ++freeColumn;
    if (freeColumn == 4)
        return {AffineSolveStatus::RankDeficient, {}, {}};

    AffineLine4 result;
    result.status = AffineSolveStatus::Success;
    result.direction[freeColumn] = 1.0;
    for (std::size_t row = 0; row < 3; ++row) {
        const std::size_t pivot = static_cast<std::size_t>(pivotColumns[row]);
        result.origin[pivot] = matrix[row][4];
        result.direction[pivot] = -matrix[row][freeColumn];
    }
    return result;
}

struct QuadraticRoots final {
    std::array<double, 2> values{};
    std::size_t count = 0;
    bool identicallyZero = false;
};

[[nodiscard]] QuadraticRoots solveQuadratic(double a, double b, double c) {
    QuadraticRoots result;
    const double coefficientScale = std::max({std::abs(a), std::abs(b), std::abs(c)});
    if (!std::isfinite(coefficientScale) || coefficientScale == 0.0) {
        result.identicallyZero = coefficientScale == 0.0;
        return result;
    }
    const double normalizedA = a / coefficientScale;
    const double normalizedB = b / coefficientScale;
    const double normalizedC = c / coefficientScale;
    if (std::abs(normalizedA) <= kLinearTolerance) {
        if (std::abs(normalizedB) <= kLinearTolerance) {
            result.identicallyZero = std::abs(normalizedC) <= kLinearTolerance;
            return result;
        }
        result.values[0] = -normalizedC / normalizedB;
        result.count = 1;
        return result;
    }

    const long double longA = normalizedA;
    const long double longB = normalizedB;
    const long double longC = normalizedC;
    long double discriminant = longB * longB - 4.0L * longA * longC;
    const long double discriminantScale =
        std::abs(longB * longB) + std::abs(4.0L * longA * longC);
    const long double discriminantTolerance =
        512.0L * std::numeric_limits<double>::epsilon() * discriminantScale;
    if (discriminant < -discriminantTolerance)
        return result;
    if (std::abs(discriminant) <= discriminantTolerance) {
        result.values[0] = static_cast<double>(-longB / (2.0L * longA));
        result.count = 1;
        return result;
    }
    discriminant = std::max(0.0L, discriminant);
    const long double root = std::sqrt(discriminant);
    const long double q = -0.5L * (longB + std::copysign(root, longB));
    result.values[0] = static_cast<double>(q / longA);
    result.values[1] = static_cast<double>(q == 0.0L
        ? (-longB - root) / (2.0L * longA) : longC / q);
    result.count = result.values[0] == result.values[1] ? 1 : 2;
    return result;
}

[[nodiscard]] std::optional<NumericCircleCandidate> validatePrimitiveCandidate(
    const std::vector<NumericCircleConstraint>& constraints,
    const PrimitiveFamily& family,
    double centerX,
    double centerY,
    double radius,
    double uncertainty,
    double scale) {
    if (!std::isfinite(centerX) || !std::isfinite(centerY) || !std::isfinite(radius)
        || !std::isfinite(radius * radius) || !(radius > 0.0))
        return std::nullopt;

    NumericCircleCandidate candidate;
    candidate.centerX = centerX;
    candidate.centerY = centerY;
    candidate.radius = radius;
    candidate.uncertainty = std::max({
        uncertainty,
        8.0 * std::numeric_limits<double>::epsilon() * scale,
        floatingResolution(centerX), floatingResolution(centerY),
        floatingResolution(radius)});

    double maximumResidual = 0.0;
    for (std::size_t index = 0; index < constraints.size(); ++index) {
        const auto& constraint = constraints[index];
        if (const auto* point = std::get_if<NumericCirclePointConstraint>(&constraint)) {
            const double residual = std::abs(
                std::hypot(centerX - point->x, centerY - point->y) - radius) / scale;
            maximumResidual = std::max(maximumResidual, residual);
            candidate.contacts[index] = NumericCircleContact{
                NumericCircleContactFamily::Point, point->x, point->y, {}};
            continue;
        }
        if (const auto* line = std::get_if<NumericCircleLineConstraint>(&constraint)) {
            const auto normalized = normalizedLine(*line);
            if (!normalized)
                return std::nullopt;
            const int sign = family.signs[index];
            const double signedDistance = (*normalized)[0] * centerX
                + (*normalized)[1] * centerY + (*normalized)[2];
            maximumResidual = std::max(maximumResidual,
                std::abs(signedDistance - static_cast<double>(sign) * radius) / scale);
            candidate.contacts[index] = NumericCircleContact{
                lineFamily(sign),
                centerX - signedDistance * (*normalized)[0],
                centerY - signedDistance * (*normalized)[1], {}};
            continue;
        }
        if (const auto* circle = std::get_if<NumericCircleCircleConstraint>(&constraint)) {
            const int sign = family.signs[index];
            const double distance = std::hypot(centerX - circle->x, centerY - circle->y);
            const double target = sign > 0
                ? radius + circle->radius : std::abs(radius - circle->radius);
            const double coincidenceTolerance = std::max({
                candidate.uncertainty,
                8.0 * std::numeric_limits<double>::epsilon() * scale,
                floatingResolution(centerX), floatingResolution(centerY),
                floatingResolution(radius), floatingResolution(circle->x),
                floatingResolution(circle->y), floatingResolution(circle->radius)});
            if (distance <= coincidenceTolerance
                && std::abs(radius - circle->radius) <= coincidenceTolerance)
                return std::nullopt;
            maximumResidual = std::max(maximumResidual, std::abs(distance - target) / scale);
            candidate.contacts[index] = circleContact(candidate, *circle, sign);
            continue;
        }
        if (const auto* fixed = std::get_if<NumericCircleRadiusConstraint>(&constraint)) {
            maximumResidual = std::max(maximumResidual, std::abs(radius - fixed->radius) / scale);
            candidate.contacts[index].family = NumericCircleContactFamily::FixedRadius;
            continue;
        }
        return std::nullopt;
    }
    const double validationTolerance = kPrimitiveBaseTolerance
        + 4.0 * candidate.uncertainty / scale;
    if (!std::isfinite(maximumResidual) || maximumResidual > validationTolerance)
        return std::nullopt;
    candidate.maximumResidual = maximumResidual;
    if (!repeatedSupportContactsAreDistinct(constraints, candidate, scale))
        return std::nullopt;
    return candidate;
}

[[nodiscard]] NumericCircleSolveResult solvePrimitiveConstraints(
    const std::vector<NumericCircleConstraint>& constraints,
    const CircleConstraintSearchBounds& bounds,
    const NumericCircleSolveOptions& options) {
    NumericCircleSolveResult result;
    result.status = NumericCircleSolveStatus::Success;
    result.complete = true;
    const PrimitiveFrame frame = primitiveFrame(constraints, bounds);
    if (!std::isfinite(frame.originX) || !std::isfinite(frame.originY)
        || !std::isfinite(frame.scale)) {
        result.status = NumericCircleSolveStatus::InvalidInput;
        result.complete = false;
        return result;
    }
    std::array<PrimitiveConstraintIR, 3> primitiveConstraints;
    for (std::size_t index = 0; index < constraints.size(); ++index) {
        const auto lowered = primitiveConstraintIR(constraints[index], frame);
        if (!lowered) {
            result.status = NumericCircleSolveStatus::InvalidInput;
            result.complete = false;
            return result;
        }
        primitiveConstraints[index] = *lowered;
    }
    const auto families = geometry::primitiveCircleBranchFamilies(primitiveConstraints);

    for (const PrimitiveFamily& family : families) {
        if (cancellationRequested(options)) {
            result.status = NumericCircleSolveStatus::Cancelled;
            result.complete = false;
            return result;
        }
        ++result.exploredFamilies;
        std::array<LinearRow4, 3> rows{};
        bool valid = true;
        for (std::size_t index = 0; index < constraints.size(); ++index) {
            const auto row = primitiveRow(primitiveConstraints[index], family.signs[index]);
            if (!row) {
                valid = false;
                break;
            }
            rows[index] = *row;
        }
        if (!valid) {
            result.status = NumericCircleSolveStatus::InvalidInput;
            result.complete = false;
            return result;
        }

        const AffineLine4 affine = solveThreeLinearRows(rows);
        if (affine.status == AffineSolveStatus::Inconsistent)
            continue;
        if (affine.status == AffineSolveStatus::RankDeficient) {
            result.degenerateFamilies = true;
            result.complete = false;
            continue;
        }

        const auto& x = affine.origin;
        const auto& v = affine.direction;
        const double a = v[0] * v[0] + v[1] * v[1] - v[2] * v[2];
        const double b = 2.0 * (x[0] * v[0] + x[1] * v[1] - x[2] * v[2]) - v[3];
        const double c = x[0] * x[0] + x[1] * x[1] - x[2] * x[2] - x[3];
        const QuadraticRoots roots = solveQuadratic(a, b, c);
        if (roots.identicallyZero) {
            result.degenerateFamilies = true;
            result.complete = false;
            continue;
        }
        for (std::size_t rootIndex = 0; rootIndex < roots.count; ++rootIndex) {
            const double parameter = roots.values[rootIndex];
            if (!std::isfinite(parameter))
                continue;
            std::array<double, 4> local{};
            for (std::size_t index = 0; index < local.size(); ++index)
                local[index] = x[index] + parameter * v[index];
            const double polynomialResidual = std::abs(
                local[0] * local[0] + local[1] * local[1]
                    - local[2] * local[2] - local[3]);
            const double derivative = std::abs(2.0 * a * parameter + b);
            const double parameterUncertainty = polynomialResidual
                / std::max(derivative, 64.0 * std::numeric_limits<double>::epsilon());
            const double directionNorm = std::max({
                std::abs(v[0]), std::abs(v[1]), std::abs(v[2])});
            const double uncertainty = frame.scale * std::max(
                8.0 * std::numeric_limits<double>::epsilon(),
                parameterUncertainty * directionNorm);
            auto candidate = validatePrimitiveCandidate(
                constraints, family,
                frame.originX + frame.scale * local[0],
                frame.originY + frame.scale * local[1],
                frame.scale * local[2], uncertainty, frame.scale);
            if (candidate)
                appendUniqueCandidate(result.candidates, std::move(*candidate), frame.scale);
        }
    }
    sortCandidates(result.candidates);
    if (result.degenerateFamilies) {
        result.solutionSet = NumericCircleSolutionSetKind::Infinite;
        result.candidates.clear();
    }
    else if (result.candidates.empty())
        result.solutionSet = NumericCircleSolutionSetKind::Empty;
    else
        result.solutionSet = NumericCircleSolutionSetKind::Finite;
    return result;
}

// Formula一本では，中心を接点法線上のsigned offset qで表す。残る各primitive拘束は
// qについて一次となるため，二式のresultantだけをtの一変数で探索する。
struct FormulaFamily final {
    int normalSign = 1;
    std::array<int, kConstraintCount> signs{};
};

[[nodiscard]] std::vector<FormulaFamily> formulaFamilies(
    const std::vector<NumericCircleConstraint>& constraints) {
    std::vector<FormulaFamily> result{{-1, {}}, {1, {}}};
    for (std::size_t index = 0; index < constraints.size(); ++index) {
        if (!std::holds_alternative<NumericCircleLineConstraint>(constraints[index])
            && !std::holds_alternative<NumericCircleCircleConstraint>(constraints[index]))
            continue;
        const std::size_t originalSize = result.size();
        result.reserve(originalSize * 2);
        for (std::size_t family = 0; family < originalSize; ++family) {
            result[family].signs[index] = -1;
            FormulaFamily positive = result[family];
            positive.signs[index] = 1;
            result.push_back(positive);
        }
    }
    return result;
}

struct OffsetEquation final {
    double a = 0.0;
    double b = 0.0;
};

[[nodiscard]] std::optional<OffsetEquation> offsetEquation(
    const NumericCircleConstraint& constraint,
    int branchSign,
    int normalSign,
    double parameter,
    const FormulaValue& formula,
    double scale) {
    if (const auto* point = std::get_if<NumericCirclePointConstraint>(&constraint)) {
        const double dx = parameter - point->x;
        const double dy = formula.y - point->y;
        return OffsetEquation{
            (dx * dx + dy * dy) / (scale * scale),
            2.0 * (formula.normalX * dx + formula.normalY * dy) / scale};
    }
    if (const auto* line = std::get_if<NumericCircleLineConstraint>(&constraint)) {
        const auto normalized = normalizedLine(*line);
        if (!normalized || branchSign == 0)
            return std::nullopt;
        return OffsetEquation{
            ((*normalized)[0] * parameter + (*normalized)[1] * formula.y
                + (*normalized)[2]) / scale,
            (*normalized)[0] * formula.normalX + (*normalized)[1] * formula.normalY
                - static_cast<double>(branchSign * normalSign)};
    }
    if (const auto* circle = std::get_if<NumericCircleCircleConstraint>(&constraint)) {
        if (branchSign == 0)
            return std::nullopt;
        const double dx = parameter - circle->x;
        const double dy = formula.y - circle->y;
        return OffsetEquation{
            (dx * dx + dy * dy - circle->radius * circle->radius) / (scale * scale),
            2.0 * (formula.normalX * dx + formula.normalY * dy
                - static_cast<double>(branchSign * normalSign) * circle->radius) / scale};
    }
    if (const auto* radius = std::get_if<NumericCircleRadiusConstraint>(&constraint))
        return OffsetEquation{-radius->radius / scale, static_cast<double>(normalSign)};
    return std::nullopt;
}

struct FormulaFamilyEvaluation final {
    FormulaValue formula;
    std::array<OffsetEquation, 2> equations{};
    double eliminant = 0.0;
    std::size_t rank = 0;
};

[[nodiscard]] std::optional<FormulaFamilyEvaluation> evaluateFormulaFamily(
    const std::vector<NumericCircleConstraint>& constraints,
    std::size_t formulaIndex,
    const FormulaFamily& family,
    double parameter,
    FormulaRuntime& runtime,
    double scale,
    const std::optional<FormulaValue>& knownFormula = std::nullopt) {
    const auto formula = knownFormula ? knownFormula : runtime.valueAndDerivative(parameter);
    if (!formula)
        return std::nullopt;

    FormulaFamilyEvaluation result;
    result.formula = *formula;
    std::size_t equationIndex = 0;
    std::array<double, 2> equationNorms{};
    for (std::size_t index = 0; index < constraints.size(); ++index) {
        if (index == formulaIndex)
            continue;
        auto equation = offsetEquation(
            constraints[index], family.signs[index], family.normalSign,
            parameter, *formula, scale);
        if (!equation || equationIndex >= result.equations.size())
            return std::nullopt;
        const double norm = std::hypot(equation->a, equation->b);
        if (!std::isfinite(norm))
            return std::nullopt;
        equationNorms[equationIndex] = norm;
        result.equations[equationIndex++] = *equation;
    }
    if (equationIndex != result.equations.size())
        return std::nullopt;

    // Use one homogeneous scale for the 2x2 system. Normalizing rows separately
    // makes a row that genuinely vanishes at a contact point discontinuous and
    // used to discard extrema such as the missing sin(x) contacts.
    const double equationScale = std::max(equationNorms[0], equationNorms[1]);
    if (equationScale > 0.0) {
        for (OffsetEquation& equation : result.equations) {
            equation.a /= equationScale;
            equation.b /= equationScale;
        }
    }
    result.eliminant = result.equations[0].a * result.equations[1].b
        - result.equations[1].a * result.equations[0].b;
    if (!std::isfinite(result.eliminant))
        return std::nullopt;
    if (equationScale == 0.0) {
        result.rank = 0;
    }
    else {
        const double determinantScale =
            std::abs(result.equations[0].a * result.equations[1].b)
            + std::abs(result.equations[1].a * result.equations[0].b);
        result.rank = std::abs(result.eliminant)
                <= kLinearTolerance * determinantScale
            ? 1u : 2u;
    }
    return result;
}

[[nodiscard]] std::optional<double> leastSquaresOffset(
    const std::array<OffsetEquation, 2>& equations) {
    const double denominator = equations[0].b * equations[0].b
        + equations[1].b * equations[1].b;
    if (!std::isfinite(denominator) || denominator == 0.0)
        return std::nullopt;
    const double numerator = equations[0].a * equations[0].b
        + equations[1].a * equations[1].b;
    const double result = -numerator / denominator;
    return std::isfinite(result) ? std::optional<double>{result} : std::nullopt;
}

struct RootInterval final {
    double left = 0.0;
    double right = 0.0;
    bool signBracket = false;
    double bestSample = 0.0;
    double bestMagnitude = std::numeric_limits<double>::infinity();
};

void appendRootInterval(
    std::vector<RootInterval>& intervals,
    RootInterval interval,
    double gridStep) {
    if (interval.right < interval.left)
        std::swap(interval.left, interval.right);
    const double center = interval.left + (interval.right - interval.left) * 0.5;
    for (RootInterval& existing : intervals) {
        const double existingCenter = existing.left + (existing.right - existing.left) * 0.5;
        if (std::abs(existingCenter - center) <= gridStep * 0.4) {
            existing.left = std::min(existing.left, interval.left);
            existing.right = std::max(existing.right, interval.right);
            existing.signBracket = existing.signBracket || interval.signBracket;
            if (interval.bestMagnitude < existing.bestMagnitude) {
                existing.bestSample = interval.bestSample;
                existing.bestMagnitude = interval.bestMagnitude;
            }
            return;
        }
    }
    intervals.push_back(interval);
}

[[nodiscard]] std::optional<double> refineFormulaRoot(
    const std::vector<NumericCircleConstraint>& constraints,
    std::size_t formulaIndex,
    const FormulaFamily& family,
    RootInterval interval,
    FormulaRuntime& runtime,
    double scale,
    const NumericCircleSolveOptions& options,
    std::chrono::steady_clock::time_point deadline) {
    const auto value = [&](double parameter) -> std::optional<double> {
        const auto evaluated = evaluateFormulaFamily(
            constraints, formulaIndex, family, parameter, runtime, scale);
        return evaluated ? std::optional<double>{evaluated->eliminant} : std::nullopt;
    };

    auto leftValue = value(interval.left);
    auto rightValue = value(interval.right);
    if (!leftValue || !rightValue)
        return std::nullopt;
    if (interval.signBracket && std::signbit(*leftValue) != std::signbit(*rightValue)) {
        double left = interval.left;
        double right = interval.right;
        for (std::size_t iteration = 0; iteration < 64; ++iteration) {
            if (deadlineReached(options, deadline))
                return std::nullopt;
            const double middle = left + (right - left) * 0.5;
            const auto middleValue = value(middle);
            if (!middleValue)
                return std::nullopt;
            if (std::abs(*middleValue) <= 1.0e-13
                || std::abs(right - left) <= 2.0e-11 * std::max(1.0, std::abs(middle)))
                return middle;
            if (std::signbit(*leftValue) != std::signbit(*middleValue)) {
                right = middle;
                rightValue = middleValue;
            }
            else {
                left = middle;
                leftValue = middleValue;
            }
        }
        return left + (right - left) * 0.5;
    }

    constexpr double golden = 0.6180339887498948482;
    double left = interval.left;
    double right = interval.right;
    double x1 = right - golden * (right - left);
    double x2 = left + golden * (right - left);
    auto y1 = value(x1);
    auto y2 = value(x2);
    if (!y1 || !y2)
        return std::nullopt;
    for (std::size_t iteration = 0; iteration < 40; ++iteration) {
        if (deadlineReached(options, deadline))
            return std::nullopt;
        if (std::abs(*y1) <= std::abs(*y2)) {
            right = x2;
            x2 = x1;
            y2 = y1;
            x1 = right - golden * (right - left);
            y1 = value(x1);
            if (!y1)
                return std::nullopt;
        }
        else {
            left = x1;
            x1 = x2;
            y1 = y2;
            x2 = left + golden * (right - left);
            y2 = value(x2);
            if (!y2)
                return std::nullopt;
        }
    }
    const double minimized = std::abs(*y1) <= std::abs(*y2) ? x1 : x2;
    const auto minimizedValue = std::abs(*y1) <= std::abs(*y2) ? y1 : y2;
    if (std::isfinite(interval.bestMagnitude) && minimizedValue
        && interval.bestMagnitude <= std::abs(*minimizedValue))
        return interval.bestSample;
    return minimized;
}

struct PolishedFormulaSolution final {
    double parameter = 0.0;
    double normalizedOffset = 0.0;
    double uncertainty = 0.0;
};

[[nodiscard]] std::optional<PolishedFormulaSolution> polishFormulaSolution(
    const std::vector<NumericCircleConstraint>& constraints,
    std::size_t formulaIndex,
    const FormulaFamily& family,
    double parameter,
    double lower,
    double upper,
    FormulaRuntime& runtime,
    double scale,
    const NumericCircleSolveOptions& options,
    std::chrono::steady_clock::time_point deadline) {
    auto evaluated = evaluateFormulaFamily(
        constraints, formulaIndex, family, parameter, runtime, scale);
    if (!evaluated)
        return std::nullopt;
    const auto initialOffset = leastSquaresOffset(evaluated->equations);
    if (!initialOffset)
        return std::nullopt;
    double offset = *initialOffset;

    double lastNorm = std::numeric_limits<double>::infinity();
    double uncertainty = std::abs(upper - lower) * scale;
    for (std::size_t iteration = 0; iteration < 18; ++iteration) {
        if (deadlineReached(options, deadline))
            return std::nullopt;
        evaluated = evaluateFormulaFamily(
            constraints, formulaIndex, family, parameter, runtime, scale);
        if (!evaluated)
            return std::nullopt;
        const double f0 = evaluated->equations[0].a + evaluated->equations[0].b * offset;
        const double f1 = evaluated->equations[1].a + evaluated->equations[1].b * offset;
        const double norm = std::hypot(f0, f1);
        if (norm <= 2.0e-12) {
            lastNorm = norm;
            uncertainty = std::max(scale * norm, scale * 2.0e-10);
            break;
        }

        const double step = std::max(
            finiteDifferenceStep(parameter),
            1.0e-8 * std::max(1.0, upper - lower));
        const auto minus = evaluateFormulaFamily(
            constraints, formulaIndex, family, parameter - step, runtime, scale);
        const auto plus = evaluateFormulaFamily(
            constraints, formulaIndex, family, parameter + step, runtime, scale);
        if (!minus || !plus)
            break;
        const double j00 = ((plus->equations[0].a + plus->equations[0].b * offset)
            - (minus->equations[0].a + minus->equations[0].b * offset)) / (2.0 * step);
        const double j10 = ((plus->equations[1].a + plus->equations[1].b * offset)
            - (minus->equations[1].a + minus->equations[1].b * offset)) / (2.0 * step);
        const double j01 = evaluated->equations[0].b;
        const double j11 = evaluated->equations[1].b;
        const double determinant = j00 * j11 - j01 * j10;
        if (!std::isfinite(determinant) || std::abs(determinant) <= 1.0e-13)
            break;
        const double deltaParameter = (-f0 * j11 + j01 * f1) / determinant;
        const double deltaOffset = (-j00 * f1 + f0 * j10) / determinant;

        bool accepted = false;
        for (double factor : {1.0, 0.5, 0.25, 0.125}) {
            const double trialParameter = std::clamp(
                parameter + factor * deltaParameter, lower, upper);
            const double trialOffset = offset + factor * deltaOffset;
            const auto trial = evaluateFormulaFamily(
                constraints, formulaIndex, family, trialParameter, runtime, scale);
            if (!trial)
                continue;
            const double trial0 = trial->equations[0].a + trial->equations[0].b * trialOffset;
            const double trial1 = trial->equations[1].a + trial->equations[1].b * trialOffset;
            if (std::hypot(trial0, trial1) < norm) {
                parameter = trialParameter;
                offset = trialOffset;
                uncertainty = scale * std::max(
                    std::abs(factor * deltaOffset),
                    std::abs(factor * deltaParameter) / std::max(1.0, upper - lower));
                accepted = true;
                break;
            }
        }
        lastNorm = norm;
        if (!accepted)
            break;
    }
    if (const auto finalValue = evaluateFormulaFamily(
            constraints, formulaIndex, family, parameter, runtime, scale)) {
        const double final0 = finalValue->equations[0].a
            + finalValue->equations[0].b * offset;
        const double final1 = finalValue->equations[1].a
            + finalValue->equations[1].b * offset;
        lastNorm = std::hypot(final0, final1);
    }
    if (!std::isfinite(parameter) || !std::isfinite(offset)
        || family.normalSign * offset <= 0.0
        || lastNorm > 2.0e-7)
        return std::nullopt;
    return PolishedFormulaSolution{parameter, offset,
        std::max(uncertainty, scale * 2.0e-10)};
}

[[nodiscard]] std::optional<NumericCircleCandidate> validateFormulaCandidate(
    const std::vector<NumericCircleConstraint>& constraints,
    std::size_t formulaIndex,
    const FormulaFamily& family,
    const PolishedFormulaSolution& solution,
    FormulaRuntime& runtime,
    double scale,
    const CircleConstraintSearchBounds& bounds) {
    const auto formula = runtime.valueAndDerivative(solution.parameter);
    if (!formula)
        return std::nullopt;
    const double signedOffset = solution.normalizedOffset * scale;
    NumericCircleCandidate candidate;
    candidate.centerX = solution.parameter + signedOffset * formula->normalX;
    candidate.centerY = formula->y + signedOffset * formula->normalY;
    candidate.radius = std::abs(signedOffset);
    candidate.uncertainty = solution.uncertainty;
    if (!std::isfinite(candidate.centerX) || !std::isfinite(candidate.centerY)
        || !std::isfinite(candidate.radius) || candidate.radius <= 0.0)
        return std::nullopt;

    const double padding = scale * 2.0;
    if (candidate.radius > scale * 4.0
        || candidate.centerX < bounds.xMinimum - padding
        || candidate.centerX > bounds.xMaximum + padding
        || candidate.centerY < bounds.yMinimum - padding
        || candidate.centerY > bounds.yMaximum + padding)
        return std::nullopt;

    double maximumResidual = 0.0;
    const double formulaDx = candidate.centerX - solution.parameter;
    const double formulaDy = candidate.centerY - formula->y;
    maximumResidual = std::max(maximumResidual,
        std::abs(std::hypot(formulaDx, formulaDy) - candidate.radius) / scale);
    maximumResidual = std::max(maximumResidual,
        std::abs(formulaDx + formulaDy * formula->derivative)
            / (scale * std::hypot(1.0, formula->derivative)));
    candidate.contacts[formulaIndex] = NumericCircleContact{
        family.normalSign > 0 ? NumericCircleContactFamily::FormulaPositiveNormal
                              : NumericCircleContactFamily::FormulaNegativeNormal,
        solution.parameter, formula->y, solution.parameter};

    for (std::size_t index = 0; index < constraints.size(); ++index) {
        if (index == formulaIndex)
            continue;
        const auto& constraint = constraints[index];
        if (const auto* point = std::get_if<NumericCirclePointConstraint>(&constraint)) {
            maximumResidual = std::max(maximumResidual,
                std::abs(std::hypot(candidate.centerX - point->x,
                    candidate.centerY - point->y) - candidate.radius) / scale);
            candidate.contacts[index] = NumericCircleContact{
                NumericCircleContactFamily::Point, point->x, point->y, {}};
        }
        else if (const auto* line = std::get_if<NumericCircleLineConstraint>(&constraint)) {
            const auto normalized = normalizedLine(*line);
            if (!normalized)
                return std::nullopt;
            const int sign = family.signs[index];
            const double signedDistance = (*normalized)[0] * candidate.centerX
                + (*normalized)[1] * candidate.centerY + (*normalized)[2];
            maximumResidual = std::max(maximumResidual,
                std::abs(signedDistance - sign * candidate.radius) / scale);
            candidate.contacts[index] = NumericCircleContact{
                lineFamily(sign),
                candidate.centerX - signedDistance * (*normalized)[0],
                candidate.centerY - signedDistance * (*normalized)[1], {}};
        }
        else if (const auto* circle = std::get_if<NumericCircleCircleConstraint>(&constraint)) {
            const int sign = family.signs[index];
            const double distance = std::hypot(
                candidate.centerX - circle->x, candidate.centerY - circle->y);
            const double target = sign > 0
                ? candidate.radius + circle->radius
                : std::abs(candidate.radius - circle->radius);
            const double coincidenceTolerance = std::max({
                candidate.uncertainty,
                8.0 * std::numeric_limits<double>::epsilon() * scale,
                floatingResolution(candidate.centerX), floatingResolution(candidate.centerY),
                floatingResolution(candidate.radius), floatingResolution(circle->x),
                floatingResolution(circle->y), floatingResolution(circle->radius)});
            if (distance <= coincidenceTolerance
                && std::abs(candidate.radius - circle->radius) <= coincidenceTolerance)
                return std::nullopt;
            maximumResidual = std::max(maximumResidual, std::abs(distance - target) / scale);
            candidate.contacts[index] = circleContact(candidate, *circle, sign);
        }
        else if (const auto* fixed = std::get_if<NumericCircleRadiusConstraint>(&constraint)) {
            maximumResidual = std::max(maximumResidual,
                std::abs(candidate.radius - fixed->radius) / scale);
            candidate.contacts[index].family = NumericCircleContactFamily::FixedRadius;
        }
        else {
            return std::nullopt;
        }
    }
    if (!std::isfinite(maximumResidual) || maximumResidual > kFormulaValidationTolerance)
        return std::nullopt;
    candidate.maximumResidual = maximumResidual;
    if (!repeatedSupportContactsAreDistinct(constraints, candidate, scale))
        return std::nullopt;
    return candidate;
}

[[nodiscard]] NumericCircleSolveResult solveOneFormulaConstraint(
    const std::vector<NumericCircleConstraint>& constraints,
    const CircleConstraintSearchBounds& bounds,
    const NumericCircleSolveOptions& options,
    std::chrono::steady_clock::time_point deadline) {
    NumericCircleSolveResult result;
    result.status = NumericCircleSolveStatus::Success;
    result.complete = false;
    const double scale = geometryScale(constraints, bounds);
    if (!std::isfinite(scale)) {
        result.status = NumericCircleSolveStatus::InvalidInput;
        return result;
    }

    std::size_t formulaIndex = constraints.size();
    const NumericCircleFormulaConstraint* formulaConstraint = nullptr;
    for (std::size_t index = 0; index < constraints.size(); ++index) {
        if (const auto* formula = std::get_if<NumericCircleFormulaConstraint>(&constraints[index])) {
            formulaIndex = index;
            formulaConstraint = formula;
            break;
        }
    }
    if (!formulaConstraint) {
        result.status = NumericCircleSolveStatus::InvalidInput;
        return result;
    }
    FormulaRuntime runtime{*formulaConstraint};
    const auto families = formulaFamilies(constraints);
    const bool repeatedPrimitiveRows = containsRepeatedConstraint(constraints);
    std::vector<std::vector<RootInterval>> intervals(families.size());
    struct Sample final {
        double parameter = 0.0;
        double value = 0.0;
        bool valid = false;
        bool rankDeficient = false;
    };
    struct RankSummary final {
        std::size_t validSamples = 0;
        std::size_t rankDeficientSamples = 0;
        std::optional<double> witnessParameter;
        std::optional<double> witnessOffset;
    };
    std::vector<std::array<Sample, 2>> history(families.size());
    std::vector<RankSummary> rankSummaries(families.size());

    const std::size_t sampleCount = std::max<std::size_t>(33, options.oneFormulaSamples | 1u);
    const double span = bounds.xMaximum - bounds.xMinimum;
    const double gridStep = span / static_cast<double>(sampleCount - 1);
    bool samplingComplete = true;
    for (std::size_t sampleIndex = 0; sampleIndex < sampleCount; ++sampleIndex) {
        if (deadlineReached(options, deadline)) {
            samplingComplete = false;
            result.searchBudgetExhausted = !cancellationRequested(options);
            break;
        }
        const double parameter = sampleIndex + 1 == sampleCount
            ? bounds.xMaximum
            : bounds.xMinimum + static_cast<double>(sampleIndex) * gridStep;
        const auto formula = runtime.valueAndDerivative(parameter);
        const bool visible = formula && formula->y >= bounds.yMinimum && formula->y <= bounds.yMaximum;
        for (std::size_t familyIndex = 0; familyIndex < families.size(); ++familyIndex) {
            Sample current;
            current.parameter = parameter;
            if (visible) {
                const auto evaluated = evaluateFormulaFamily(
                    constraints, formulaIndex, families[familyIndex], parameter,
                    runtime, scale, formula);
                if (evaluated) {
                    current.value = evaluated->eliminant;
                    current.valid = true;
                    current.rankDeficient = evaluated->rank < 2;
                    RankSummary& summary = rankSummaries[familyIndex];
                    ++summary.validSamples;
                    if (evaluated->rank < 2) {
                        ++summary.rankDeficientSamples;
                        if (!summary.witnessParameter) {
                            const auto offset = leastSquaresOffset(evaluated->equations);
                            if (offset
                                && families[familyIndex].normalSign * *offset > 0.0) {
                                summary.witnessParameter = parameter;
                                summary.witnessOffset = *offset;
                            }
                        }
                    }
                }
            }

            const Sample previous = history[familyIndex][1];
            const Sample previousPrevious = history[familyIndex][0];
            if (current.valid && previous.valid
                && !(repeatedPrimitiveRows
                    && current.rankDeficient && previous.rankDeficient)) {
                const bool signChange = std::signbit(previous.value) != std::signbit(current.value);
                if (signChange || std::abs(previous.value) <= 1.0e-8
                    || std::abs(current.value) <= 1.0e-8) {
                    const bool previousIsBest =
                        std::abs(previous.value) <= std::abs(current.value);
                    appendRootInterval(intervals[familyIndex],
                        {previous.parameter, current.parameter, signChange,
                            previousIsBest ? previous.parameter : current.parameter,
                            previousIsBest ? std::abs(previous.value) : std::abs(current.value)},
                        gridStep);
                }
            }
            if (current.valid && previous.valid && previousPrevious.valid
                && !(repeatedPrimitiveRows
                    && current.rankDeficient && previous.rankDeficient
                    && previousPrevious.rankDeficient)
                && std::abs(previous.value) <= std::abs(previousPrevious.value)
                && std::abs(previous.value) <= std::abs(current.value)
                && std::abs(previous.value) <= 5.0e-3) {
                appendRootInterval(intervals[familyIndex],
                    {previousPrevious.parameter, current.parameter, false,
                        previous.parameter, std::abs(previous.value)},
                    gridStep);
            }
            history[familyIndex][0] = previous;
            history[familyIndex][1] = current;
        }
    }

    // Repeated primitive support plus rank < 2 throughout the sampled real
    // domain proves that one equation is redundant. Validate a witness against
    // the original constraints before reporting the resulting continuous family.
    if (samplingComplete) {
        for (std::size_t familyIndex = 0; familyIndex < families.size(); ++familyIndex) {
            const RankSummary& summary = rankSummaries[familyIndex];
            if (!repeatedPrimitiveRows || summary.validSamples < 3
                || summary.rankDeficientSamples != summary.validSamples
                || !summary.witnessParameter || !summary.witnessOffset)
                continue;
            const PolishedFormulaSolution witness{
                *summary.witnessParameter, *summary.witnessOffset, scale * 2.0e-10};
            if (!validateFormulaCandidate(
                    constraints, formulaIndex, families[familyIndex], witness,
                    runtime, scale, bounds))
                continue;
            intervals[familyIndex].clear();
            result.degenerateFamilies = true;
            result.solutionSet = NumericCircleSolutionSetKind::Infinite;
        }
    }

    std::vector<std::size_t> nextInterval(families.size());
    bool workRemaining = true;
    while (samplingComplete && workRemaining) {
        workRemaining = false;
        for (std::size_t familyIndex = 0; familyIndex < families.size(); ++familyIndex) {
            if (nextInterval[familyIndex] >= intervals[familyIndex].size())
                continue;
            workRemaining = true;
            if (deadlineReached(options, deadline)) {
                result.searchBudgetExhausted = !cancellationRequested(options);
                samplingComplete = false;
                break;
            }
            const RootInterval interval = intervals[familyIndex][nextInterval[familyIndex]++];
            const auto root = refineFormulaRoot(
                constraints, formulaIndex, families[familyIndex], interval,
                runtime, scale, options, deadline);
            if (!root)
                continue;
            const auto solution = polishFormulaSolution(
                constraints, formulaIndex, families[familyIndex], *root,
                interval.left, interval.right, runtime, scale, options, deadline);
            if (!solution)
                continue;
            auto candidate = validateFormulaCandidate(
                constraints, formulaIndex, families[familyIndex], *solution,
                runtime, scale, bounds);
            if (candidate)
                appendUniqueCandidate(result.candidates, std::move(*candidate), scale);
        }
    }
    result.exploredFamilies = samplingComplete ? families.size() : 0;
    if (cancellationRequested(options))
        result.status = NumericCircleSolveStatus::Cancelled;
    sortCandidates(result.candidates);
    if (result.solutionSet == NumericCircleSolutionSetKind::Infinite)
        result.candidates.clear();
    return result;
}

[[nodiscard]] double halton(std::size_t index, unsigned base) {
    double fraction = 1.0;
    double result = 0.0;
    while (index != 0) {
        fraction /= static_cast<double>(base);
        result += fraction * static_cast<double>(index % base);
        index /= base;
    }
    return result;
}

[[nodiscard]] bool solveLinearSystem(
    std::array<std::array<double, kMaximumUnknowns>, kMaximumUnknowns> matrix,
    std::array<double, kMaximumUnknowns> rhs,
    std::size_t dimension,
    std::array<double, kMaximumUnknowns>& solution) {
    for (std::size_t column = 0; column < dimension; ++column) {
        std::size_t pivot = column;
        for (std::size_t row = column + 1; row < dimension; ++row)
            if (std::abs(matrix[row][column]) > std::abs(matrix[pivot][column]))
                pivot = row;
        if (!std::isfinite(matrix[pivot][column]) || std::abs(matrix[pivot][column]) < 1.0e-14)
            return false;
        if (pivot != column) {
            std::swap(matrix[pivot], matrix[column]);
            std::swap(rhs[pivot], rhs[column]);
        }
        const double divisor = matrix[column][column];
        for (std::size_t current = column; current < dimension; ++current)
            matrix[column][current] /= divisor;
        rhs[column] /= divisor;
        for (std::size_t row = 0; row < dimension; ++row) {
            if (row == column)
                continue;
            const double factor = matrix[row][column];
            if (factor == 0.0)
                continue;
            for (std::size_t current = column; current < dimension; ++current)
                matrix[row][current] -= factor * matrix[column][current];
            rhs[row] -= factor * rhs[column];
        }
    }
    for (std::size_t index = 0; index < dimension; ++index)
        solution[index] = rhs[index];
    return true;
}

[[nodiscard]] double squaredNorm(
    const std::array<double, kMaximumUnknowns>& values,
    std::size_t count) {
    double result = 0.0;
    for (std::size_t index = 0; index < count; ++index)
        result += values[index] * values[index];
    return result;
}

struct PreparedConstraint final {
    const NumericCircleConstraint* source = nullptr;
    std::size_t formulaIndex = std::numeric_limits<std::size_t>::max();
    std::size_t branchIndex = std::numeric_limits<std::size_t>::max();
};

class NumericCircleSystem final {
public:
    NumericCircleSystem(
        const std::vector<NumericCircleConstraint>& constraints,
        const CircleConstraintSearchBounds& bounds)
        : constraints_(constraints), bounds_(bounds), scale_(geometryScale(constraints, bounds)) {
        std::size_t formulaIndex = 0;
        std::size_t branchIndex = 0;
        for (const NumericCircleConstraint& constraint : constraints_) {
            PreparedConstraint prepared{&constraint};
            if (const auto* formula = std::get_if<NumericCircleFormulaConstraint>(&constraint)) {
                prepared.formulaIndex = formulaIndex++;
                formulas_.push_back(std::make_unique<FormulaRuntime>(*formula));
            }
            if (std::holds_alternative<NumericCircleLineConstraint>(constraint)
                || std::holds_alternative<NumericCircleCircleConstraint>(constraint))
                prepared.branchIndex = branchIndex++;
            prepared_.push_back(prepared);
            if (const auto* point = std::get_if<NumericCirclePointConstraint>(&constraint))
                anchors_.emplace_back(point->x, point->y);
            else if (const auto* circle = std::get_if<NumericCircleCircleConstraint>(&constraint))
                anchors_.emplace_back(circle->x, circle->y);
        }
        formulaCount_ = formulaIndex;
        branchCount_ = branchIndex;
        dimension_ = 3 + formulaCount_;
    }

    [[nodiscard]] bool valid() const noexcept {
        return constraints_.size() == kConstraintCount && dimension_ <= kMaximumUnknowns
            && std::isfinite(scale_);
    }
    [[nodiscard]] std::size_t dimension() const noexcept { return dimension_; }
    [[nodiscard]] std::size_t branchCount() const noexcept { return branchCount_; }
    [[nodiscard]] double scale() const noexcept { return scale_; }

    [[nodiscard]] bool residual(
        const std::array<double, kMaximumUnknowns>& variables,
        std::size_t branchMask,
        std::array<double, kMaximumUnknowns>& output,
        double* maximumOriginalResidual = nullptr) {
        const double centerX = variables[0];
        const double centerY = variables[1];
        if (!std::isfinite(variables[2]) || variables[2] < -50.0 || variables[2] > 50.0)
            return false;
        const double radius = std::exp(variables[2]);
        if (!std::isfinite(centerX) || !std::isfinite(centerY) || !std::isfinite(radius))
            return false;

        std::size_t equation = 0;
        double largest = 0.0;
        for (const PreparedConstraint& prepared : prepared_) {
            const NumericCircleConstraint& constraint = *prepared.source;
            if (const auto* point = std::get_if<NumericCirclePointConstraint>(&constraint)) {
                const double dx = centerX - point->x;
                const double dy = centerY - point->y;
                const double raw = dx * dx + dy * dy - radius * radius;
                output[equation++] = raw / (scale_ * scale_);
                largest = std::max(largest, std::abs(raw) / (scale_ * scale_));
                continue;
            }
            if (const auto* line = std::get_if<NumericCircleLineConstraint>(&constraint)) {
                const auto normalized = normalizedLine(*line);
                if (!normalized)
                    return false;
                const double sign = (branchMask & (std::size_t{1} << prepared.branchIndex)) != 0
                    ? 1.0 : -1.0;
                const double raw = (*normalized)[0] * centerX + (*normalized)[1] * centerY
                    + (*normalized)[2] - sign * radius;
                output[equation++] = raw / scale_;
                largest = std::max(largest, std::abs(raw) / scale_);
                continue;
            }
            if (const auto* circle = std::get_if<NumericCircleCircleConstraint>(&constraint)) {
                const double sign = (branchMask & (std::size_t{1} << prepared.branchIndex)) != 0
                    ? 1.0 : -1.0;
                const double dx = centerX - circle->x;
                const double dy = centerY - circle->y;
                const double target = radius + sign * circle->radius;
                const double raw = dx * dx + dy * dy - target * target;
                output[equation++] = raw / (scale_ * scale_);
                largest = std::max(largest, std::abs(raw) / (scale_ * scale_));
                continue;
            }
            if (const auto* fixed = std::get_if<NumericCircleRadiusConstraint>(&constraint)) {
                const double raw = radius - fixed->radius;
                output[equation++] = raw / scale_;
                largest = std::max(largest, std::abs(raw) / scale_);
                continue;
            }

            const double parameter = variables[3 + prepared.formulaIndex];
            const auto formula = formulas_[prepared.formulaIndex]->valueAndDerivative(parameter);
            if (!formula)
                return false;
            const double dx = centerX - parameter;
            const double dy = centerY - formula->y;
            const double normal = dx + dy * formula->derivative;
            const double distance = dx * dx + dy * dy - radius * radius;
            output[equation++] = normal / (scale_ * std::hypot(1.0, formula->derivative));
            output[equation++] = distance / (scale_ * scale_);
            largest = std::max(largest,
                std::abs(normal) / (scale_ * std::hypot(1.0, formula->derivative)));
            largest = std::max(largest, std::abs(distance) / (scale_ * scale_));
        }
        if (equation != dimension_)
            return false;
        if (maximumOriginalResidual)
            *maximumOriginalResidual = largest;
        return std::all_of(output.begin(), output.begin() + static_cast<std::ptrdiff_t>(dimension_),
            [](double value) { return std::isfinite(value); });
    }

    [[nodiscard]] std::array<double, kMaximumUnknowns> seed(
        std::size_t seedIndex,
        std::size_t branch) const {
        static constexpr std::array<unsigned, kMaximumUnknowns> primes{2, 3, 5, 7, 11, 13};
        const std::size_t index = seedIndex + branch * 131;
        std::array<double, kMaximumUnknowns> result{};
        const double xSpan = bounds_.xMaximum - bounds_.xMinimum;
        const double ySpan = bounds_.yMaximum - bounds_.yMinimum;
        result[0] = bounds_.xMinimum + halton(index + 1, primes[0]) * xSpan;
        result[1] = bounds_.yMinimum + halton(index + 1, primes[1]) * ySpan;
        const double minimumRadius = std::max(scale_ * 1.0e-3, 1.0e-8);
        const double maximumRadius = scale_ * 3.0;
        result[2] = std::log(minimumRadius)
            + halton(index + 1, primes[2]) * std::log(maximumRadius / minimumRadius);
        for (std::size_t formula = 0; formula < formulaCount_; ++formula)
            result[3 + formula] = bounds_.xMinimum
                + halton(index + 1, primes[3 + formula]) * xSpan;

        if (!anchors_.empty() && seedIndex < anchors_.size() * 4) {
            const auto& anchor = anchors_[seedIndex % anchors_.size()];
            const double angle = (std::numbers::pi * 0.5)
                * static_cast<double>(seedIndex / anchors_.size());
            const double offset = scale_ * 0.12;
            result[0] = anchor.first + std::cos(angle) * offset;
            result[1] = anchor.second + std::sin(angle) * offset;
            result[2] = std::log(std::max(offset, 1.0e-8));
        }
        return result;
    }

    [[nodiscard]] std::optional<NumericCircleCandidate> candidate(
        const std::array<double, kMaximumUnknowns>& variables,
        std::size_t branchMask) {
        std::array<double, kMaximumUnknowns> residualValues{};
        double maximumResidual = 0.0;
        if (!residual(variables, branchMask, residualValues, &maximumResidual)
            || maximumResidual > kFormulaValidationTolerance)
            return std::nullopt;

        NumericCircleCandidate candidate;
        candidate.centerX = variables[0];
        candidate.centerY = variables[1];
        candidate.radius = std::exp(variables[2]);
        candidate.maximumResidual = maximumResidual;
        candidate.uncertainty = scale_ * std::max(2.0e-9, maximumResidual * 4.0);
        const double padding = scale_ * 2.0;
        if (!(candidate.radius > scale_ * 1.0e-9) || candidate.radius >= scale_ * 4.0
            || candidate.centerX < bounds_.xMinimum - padding
            || candidate.centerX > bounds_.xMaximum + padding
            || candidate.centerY < bounds_.yMinimum - padding
            || candidate.centerY > bounds_.yMaximum + padding)
            return std::nullopt;

        for (std::size_t index = 0; index < prepared_.size(); ++index) {
            const PreparedConstraint& prepared = prepared_[index];
            const auto& constraint = *prepared.source;
            if (const auto* point = std::get_if<NumericCirclePointConstraint>(&constraint)) {
                candidate.contacts[index] = NumericCircleContact{
                    NumericCircleContactFamily::Point, point->x, point->y, {}};
            }
            else if (const auto* line = std::get_if<NumericCircleLineConstraint>(&constraint)) {
                const auto normalized = normalizedLine(*line);
                if (!normalized)
                    return std::nullopt;
                const int sign = (branchMask & (std::size_t{1} << prepared.branchIndex)) != 0
                    ? 1 : -1;
                const double signedDistance = (*normalized)[0] * candidate.centerX
                    + (*normalized)[1] * candidate.centerY + (*normalized)[2];
                if (std::abs(signedDistance - sign * candidate.radius) / scale_
                    > kFormulaValidationTolerance)
                    return std::nullopt;
                candidate.contacts[index] = NumericCircleContact{
                    lineFamily(sign),
                    candidate.centerX - signedDistance * (*normalized)[0],
                    candidate.centerY - signedDistance * (*normalized)[1], {}};
            }
            else if (const auto* circle = std::get_if<NumericCircleCircleConstraint>(&constraint)) {
                const int sign = (branchMask & (std::size_t{1} << prepared.branchIndex)) != 0
                    ? 1 : -1;
                const double distance = std::hypot(
                    candidate.centerX - circle->x, candidate.centerY - circle->y);
                const double target = sign > 0
                    ? candidate.radius + circle->radius
                    : std::abs(candidate.radius - circle->radius);
                if (std::abs(distance - target) / scale_ > kFormulaValidationTolerance)
                    return std::nullopt;
                const double coincidenceTolerance = std::max({
                    candidate.uncertainty,
                    8.0 * std::numeric_limits<double>::epsilon() * scale_,
                    floatingResolution(candidate.centerX), floatingResolution(candidate.centerY),
                    floatingResolution(candidate.radius), floatingResolution(circle->x),
                    floatingResolution(circle->y), floatingResolution(circle->radius)});
                if (distance <= coincidenceTolerance
                    && std::abs(candidate.radius - circle->radius) <= coincidenceTolerance)
                    return std::nullopt;
                candidate.contacts[index] = circleContact(candidate, *circle, sign);
            }
            else if (std::holds_alternative<NumericCircleRadiusConstraint>(constraint)) {
                candidate.contacts[index].family = NumericCircleContactFamily::FixedRadius;
            }
            else {
                const double parameter = variables[3 + prepared.formulaIndex];
                const auto formulaGeometry =
                    formulas_[prepared.formulaIndex]->valueAndDerivative(parameter);
                if (!formulaGeometry)
                    return std::nullopt;
                const double signedNormalOffset =
                    (candidate.centerX - parameter) * formulaGeometry->normalX
                    + (candidate.centerY - formulaGeometry->y) * formulaGeometry->normalY;
                candidate.contacts[index] = NumericCircleContact{
                    signedNormalOffset >= 0.0
                        ? NumericCircleContactFamily::FormulaPositiveNormal
                        : NumericCircleContactFamily::FormulaNegativeNormal,
                    parameter, formulaGeometry->y, parameter};
            }
        }

        if (!repeatedSupportContactsAreDistinct(constraints_, candidate, scale_))
            return std::nullopt;
        return candidate;
    }

private:
    const std::vector<NumericCircleConstraint>& constraints_;
    CircleConstraintSearchBounds bounds_;
    double scale_ = 1.0;
    std::size_t dimension_ = 0;
    std::size_t formulaCount_ = 0;
    std::size_t branchCount_ = 0;
    std::vector<PreparedConstraint> prepared_;
    std::vector<std::unique_ptr<FormulaRuntime>> formulas_;
    std::vector<std::pair<double, double>> anchors_;
};

[[nodiscard]] std::optional<std::array<double, kMaximumUnknowns>> localSolve(
    NumericCircleSystem& system,
    std::size_t branch,
    std::array<double, kMaximumUnknowns> variables,
    const NumericCircleSolveOptions& options,
    std::chrono::steady_clock::time_point deadline) {
    const std::size_t dimension = system.dimension();
    double damping = 1.0e-5;
    std::array<double, kMaximumUnknowns> residual{};
    for (std::size_t iteration = 0; iteration < options.maximumIterations; ++iteration) {
        if (deadlineReached(options, deadline))
            return std::nullopt;
        if (!system.residual(variables, branch, residual))
            return std::nullopt;
        const double currentNorm = squaredNorm(residual, dimension);
        if (currentNorm < 1.0e-20)
            return variables;

        std::array<std::array<double, kMaximumUnknowns>, kMaximumUnknowns> jacobian{};
        for (std::size_t column = 0; column < dimension; ++column) {
            const double step = finiteDifferenceStep(variables[column]);
            auto plus = variables;
            auto minus = variables;
            plus[column] += step;
            minus[column] -= step;
            std::array<double, kMaximumUnknowns> plusResidual{};
            std::array<double, kMaximumUnknowns> minusResidual{};
            if (!system.residual(plus, branch, plusResidual)
                || !system.residual(minus, branch, minusResidual))
                return std::nullopt;
            for (std::size_t row = 0; row < dimension; ++row)
                jacobian[row][column] = (plusResidual[row] - minusResidual[row]) / (2.0 * step);
        }

        std::array<std::array<double, kMaximumUnknowns>, kMaximumUnknowns> normal{};
        std::array<double, kMaximumUnknowns> rhs{};
        for (std::size_t row = 0; row < dimension; ++row) {
            for (std::size_t column = 0; column < dimension; ++column)
                for (std::size_t equation = 0; equation < dimension; ++equation)
                    normal[row][column] += jacobian[equation][row] * jacobian[equation][column];
            for (std::size_t equation = 0; equation < dimension; ++equation)
                rhs[row] -= jacobian[equation][row] * residual[equation];
            normal[row][row] += damping;
        }

        std::array<double, kMaximumUnknowns> delta{};
        if (!solveLinearSystem(normal, rhs, dimension, delta))
            return std::nullopt;
        bool accepted = false;
        for (double factor : {1.0, 0.5, 0.25, 0.125, 0.0625}) {
            auto trial = variables;
            for (std::size_t index = 0; index < dimension; ++index)
                trial[index] += factor * delta[index];
            std::array<double, kMaximumUnknowns> trialResidual{};
            if (!system.residual(trial, branch, trialResidual))
                continue;
            if (squaredNorm(trialResidual, dimension) < currentNorm) {
                variables = trial;
                damping = std::max(1.0e-12, damping * 0.3);
                accepted = true;
                break;
            }
        }
        if (!accepted) {
            damping = std::min(1.0e8, damping * 10.0);
            if (damping >= 1.0e7)
                return std::nullopt;
        }
    }

    if (!system.residual(variables, branch, residual)
        || squaredNorm(residual, dimension) >= 1.0e-16)
        return std::nullopt;
    return variables;
}

[[nodiscard]] NumericCircleSolveResult solveMultipleFormulaConstraints(
    const std::vector<NumericCircleConstraint>& constraints,
    const CircleConstraintSearchBounds& bounds,
    const NumericCircleSolveOptions& options,
    std::chrono::steady_clock::time_point deadline) {
    NumericCircleSystem system{constraints, bounds};
    NumericCircleSolveResult result;
    if (!system.valid())
        return result;
    result.status = NumericCircleSolveStatus::Success;
    result.complete = false;
    const std::size_t branchTotal = std::size_t{1} << system.branchCount();

    for (std::size_t seedIndex = 0; seedIndex < options.seedsPerBranch; ++seedIndex) {
        for (std::size_t branch = 0; branch < branchTotal; ++branch) {
            if (deadlineReached(options, deadline)) {
                result.searchBudgetExhausted = !cancellationRequested(options);
                if (cancellationRequested(options))
                    result.status = NumericCircleSolveStatus::Cancelled;
                sortCandidates(result.candidates);
                return result;
            }
            if (seedIndex == 0)
                ++result.exploredFamilies;
            auto solved = localSolve(
                system, branch, system.seed(seedIndex, branch), options, deadline);
            if (!solved)
                continue;
            auto candidate = system.candidate(*solved, branch);
            if (candidate)
                appendUniqueCandidate(result.candidates, std::move(*candidate), system.scale());
        }
    }
    sortCandidates(result.candidates);
    return result;
}

} // namespace

NumericCircleSolveResult solveNumericCircleConstraints(
    const std::vector<NumericCircleConstraint>& constraints,
    const CircleConstraintSearchBounds& bounds,
    const NumericCircleSolveOptions& options) {
    NumericCircleSolveResult invalid;
    if (constraints.size() != kConstraintCount || !finiteBounds(bounds)
        || options.timeBudget.count() <= 0 || options.maximumIterations == 0
        || options.seedsPerBranch == 0
        || !std::all_of(constraints.begin(), constraints.end(), validConstraint))
        return invalid;

    std::size_t formulaCount = 0;
    for (const auto& constraint : constraints)
        formulaCount += std::holds_alternative<NumericCircleFormulaConstraint>(constraint) ? 1u : 0u;
    if (cancellationRequested(options)) {
        invalid.status = NumericCircleSolveStatus::Cancelled;
        return invalid;
    }

    if (formulaCount == 0)
        return solvePrimitiveConstraints(constraints, bounds, options);

    const auto deadline = std::chrono::steady_clock::now() + options.timeBudget;
    if (formulaCount == 1)
        return solveOneFormulaConstraint(constraints, bounds, options, deadline);
    return solveMultipleFormulaConstraints(constraints, bounds, options, deadline);
}

} // namespace mmcal::engine
