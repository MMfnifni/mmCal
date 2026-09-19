#include "geometry_service.hpp"

#include "circle_constraint_solver.hpp"

#include "approximation/certified_evaluator.hpp"
#include "error/error_message.hpp"
#include "formatting/expr_formatter.hpp"
#include "symbolic/polynomial.hpp"
#include "symbolic/differentiation.hpp"
#include "symbolic/substitution.hpp"
#include "solver/solution_set.hpp"
#include "solver/polynomial_solver.hpp"
#include "solver/transcendental_solver.hpp"
#include "plot/plot_pipeline.hpp"
#include "plot/plot_program.hpp"

#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <cstdint>
#include <limits>
#include <optional>
#include <string>
#include <string_view>
#include <variant>
#include <vector>

namespace mmcal::engine {
namespace {

using expression::Expr;
using geometry::GeometryEvaluationStatus;
using geometry::GeometryMutationResult;
using geometry::GeometryMutationStatus;
using geometry::GeometryObject;
using geometry::GeometryObjectId;

// GeometryMutationは一つのmessage typeにまとめ，operationだけを増やす。
// これによりMCEP transport/framingを変えずconstruction familyを拡張できる。
enum class GeometryOperation : std::uint8_t {
    Clear = 0,
    AddFreePoint = 1,
    UpdateFreePoint = 2,
    AddMidpoint = 3,
    AddSegment = 4,
    AddLine = 5,
    AddCircleCenterRadius = 6,
    AddCircleCenterPoint = 7,
    EraseCascade = 8,
    UpdateMidpoint = 9,
    UpdateSegment = 10,
    UpdateLine = 11,
    UpdateCircleCenterRadius = 12,
    UpdateCircleCenterPoint = 13,
    AddExplicitLine = 14
};

enum class GeometryQueryOperation : std::uint8_t {
    Intersection = 0,
    TangentThroughPoint = 1,
    FormulaIntersection = 2,
    FormulaGeometryIntersection = 3,
    CircleThreeConstraints = 4,
    LinearFunctionConstruction = 5
};

enum class LinearFunctionConstraintKind : std::uint8_t {
    Point = 0,
    Parallel = 1,
    Perpendicular = 2,
    Tangent = 3
};

enum class LineSupportKind : std::uint8_t {
    GeometryObject = 0,
    Formula = 1,
    XAxis = 2,
    YAxis = 3
};

enum class WireGeometryObjectKind : std::uint8_t {
    FreePoint = 0,
    Midpoint = 1,
    Segment = 2,
    Line = 3,
    Circle = 4
};

enum class WireGeometryDefinitionKind : std::uint8_t {
    FreePoint = 0,
    Midpoint = 1,
    SegmentByPoints = 2,
    LineByPoints = 3,
    ExplicitLine = 4,
    CircleCenterRadius = 5,
    CircleCenterPoint = 6
};

enum class WireGeometryStatus : std::uint8_t {
    Defined = 0,
    Degenerate = 1,
    Unresolved = 2
};

enum class WireGeometryValueKind : std::uint8_t {
    Point = 1,
    Segment = 2,
    Line = 3,
    Circle = 4
};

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

[[nodiscard]] std::optional<double> approximateReal(
    const Expr& expression,
    const kernel::KernelSession& kernel) {
    approximation::CertifiedEvaluator evaluator{
        kernel.builtinRegistry(), kernel.mathRegistry(), kernel.angleSemantics()};
    try {
        const auto enclosed = evaluator.enclose(expression, 128);
        if (!enclosed || !enclosed->isReal())
            return std::nullopt;
        const auto& interval = enclosed->asReal();
        const double lower = bigFloatToDouble(interval.lower());
        const double upper = bigFloatToDouble(interval.upper());
        if (!std::isfinite(lower) || !std::isfinite(upper))
            return std::nullopt;
        return lower + (upper - lower) * 0.5;
    }
    catch (...) {
        return std::nullopt;
    }
}

void writeScalar(
    PayloadWriter& writer,
    const Expr& expression,
    const kernel::KernelSession& kernel) {
    writer.writeString(formatting::formatExpr(expression));
    const auto approximate = approximateReal(expression, kernel);
    writer.writeU8(approximate.has_value() ? 1u : 0u);
    if (approximate)
        writer.writeF64(*approximate);
}

void writePoint(
    PayloadWriter& writer,
    const geometry::ExactPoint2D& point,
    const kernel::KernelSession& kernel) {
    writeScalar(writer, point.x, kernel);
    writeScalar(writer, point.y, kernel);
}

[[nodiscard]] WireGeometryObjectKind wireObjectKind(geometry::GeometryObjectKind kind) {
    switch (kind) {
    case geometry::GeometryObjectKind::FreePoint: return WireGeometryObjectKind::FreePoint;
    case geometry::GeometryObjectKind::Midpoint: return WireGeometryObjectKind::Midpoint;
    case geometry::GeometryObjectKind::Segment: return WireGeometryObjectKind::Segment;
    case geometry::GeometryObjectKind::Line: return WireGeometryObjectKind::Line;
    case geometry::GeometryObjectKind::Circle: return WireGeometryObjectKind::Circle;
    }
    throw ProtocolError{"Unknown geometry object kind"};
}

[[nodiscard]] WireGeometryDefinitionKind wireDefinitionKind(const geometry::GeometryDefinition& definition) {
    if (std::holds_alternative<geometry::FreePointDefinition>(definition))
        return WireGeometryDefinitionKind::FreePoint;
    if (std::holds_alternative<geometry::MidpointDefinition>(definition))
        return WireGeometryDefinitionKind::Midpoint;
    if (std::holds_alternative<geometry::SegmentDefinition>(definition))
        return WireGeometryDefinitionKind::SegmentByPoints;
    if (std::holds_alternative<geometry::LineDefinition>(definition))
        return WireGeometryDefinitionKind::LineByPoints;
    if (std::holds_alternative<geometry::ExplicitLineDefinition>(definition))
        return WireGeometryDefinitionKind::ExplicitLine;
    if (std::holds_alternative<geometry::CircleCenterRadiusDefinition>(definition))
        return WireGeometryDefinitionKind::CircleCenterRadius;
    if (std::holds_alternative<geometry::CircleCenterPointDefinition>(definition))
        return WireGeometryDefinitionKind::CircleCenterPoint;
    throw ProtocolError{"Unknown geometry definition kind"};
}

[[nodiscard]] WireGeometryStatus wireStatus(GeometryEvaluationStatus status) {
    switch (status) {
    case GeometryEvaluationStatus::Defined: return WireGeometryStatus::Defined;
    case GeometryEvaluationStatus::Degenerate: return WireGeometryStatus::Degenerate;
    case GeometryEvaluationStatus::Unresolved: return WireGeometryStatus::Unresolved;
    }
    throw ProtocolError{"Unknown geometry evaluation status"};
}

void writeSnapshot(
    PayloadWriter& writer,
    const GeometryObject& object,
    const kernel::KernelSession& kernel) {
    writer.writeU64(object.id);
    writer.writeU8(static_cast<std::uint8_t>(wireObjectKind(object.kind)));
    writer.writeU8(static_cast<std::uint8_t>(wireDefinitionKind(object.definition)));
    writer.writeU8(static_cast<std::uint8_t>(wireStatus(object.evaluation.status)));
    writer.writeU32(static_cast<std::uint32_t>(object.dependencies.size()));
    for (const GeometryObjectId dependency : object.dependencies)
        writer.writeU64(dependency);

    // 編集UIは評価結果だけでなく「どのconstructionで定義されたか」を必要とする。
    // 現時点で追加sourceが必要なのはCenter+Radiusのradius式だけである。
    if (const auto* circle = std::get_if<geometry::CircleCenterRadiusDefinition>(&object.definition)) {
        writer.writeU8(1);
        writer.writeString(formatting::formatExpr(circle->radius));
    }
    else {
        writer.writeU8(0);
    }

    if (object.evaluation.status != GeometryEvaluationStatus::Defined
        || !object.evaluation.value) {
        writer.writeU8(0);
        return;
    }

    const auto& value = *object.evaluation.value;
    if (const auto* point = std::get_if<geometry::ExactPoint2D>(&value)) {
        writer.writeU8(static_cast<std::uint8_t>(WireGeometryValueKind::Point));
        writePoint(writer, *point, kernel);
        return;
    }
    if (const auto* segment = std::get_if<geometry::ExactSegment2D>(&value)) {
        writer.writeU8(static_cast<std::uint8_t>(WireGeometryValueKind::Segment));
        writePoint(writer, segment->start, kernel);
        writePoint(writer, segment->end, kernel);
        return;
    }
    if (const auto* line = std::get_if<geometry::ExactLine2D>(&value)) {
        writer.writeU8(static_cast<std::uint8_t>(WireGeometryValueKind::Line));
        writePoint(writer, line->first, kernel);
        writePoint(writer, line->second, kernel);
        return;
    }
    if (const auto* circle = std::get_if<geometry::ExactCircle2D>(&value)) {
        writer.writeU8(static_cast<std::uint8_t>(WireGeometryValueKind::Circle));
        writePoint(writer, circle->center, kernel);
        writeScalar(writer, circle->radiusSquared, kernel);
        return;
    }
    throw ProtocolError{"Unsupported geometry value kind"};
}

void writeGeometryValue(
    PayloadWriter& writer,
    const geometry::GeometryValue& value,
    const kernel::KernelSession& kernel) {
    if (const auto* point = std::get_if<geometry::ExactPoint2D>(&value)) {
        writer.writeU8(static_cast<std::uint8_t>(WireGeometryValueKind::Point));
        writePoint(writer, *point, kernel);
        return;
    }
    if (const auto* segment = std::get_if<geometry::ExactSegment2D>(&value)) {
        writer.writeU8(static_cast<std::uint8_t>(WireGeometryValueKind::Segment));
        writePoint(writer, segment->start, kernel);
        writePoint(writer, segment->end, kernel);
        return;
    }
    if (const auto* line = std::get_if<geometry::ExactLine2D>(&value)) {
        writer.writeU8(static_cast<std::uint8_t>(WireGeometryValueKind::Line));
        writePoint(writer, line->first, kernel);
        writePoint(writer, line->second, kernel);
        return;
    }
    if (const auto* circle = std::get_if<geometry::ExactCircle2D>(&value)) {
        writer.writeU8(static_cast<std::uint8_t>(WireGeometryValueKind::Circle));
        writePoint(writer, circle->center, kernel);
        writeScalar(writer, circle->radiusSquared, kernel);
        return;
    }
    throw ProtocolError{"Unsupported geometry query value kind"};
}

[[nodiscard]] bool inClosedRange(double value, double lower, double upper) noexcept {
    return std::isfinite(value) && value >= lower && value <= upper;
}

[[nodiscard]] Expr integerExpression(std::int64_t value) {
    return Expr{numeric::Number{numeric::BigInt{value}}};
}

[[nodiscard]] const solver::SolutionBinding* findBinding(
    const solver::SolutionBranch& branch,
    const expression::Symbol& variable) {
    for (const solver::SolutionBinding& candidate : branch.bindings) {
        if (candidate.variable.sameIdentity(variable))
            return &candidate;
    }
    return nullptr;
}

[[nodiscard]] std::optional<numeric::Rational> exactRationalValue(const Expr& value) {
    if (!value.isNumber() || !value.asNumber().isReal())
        return std::nullopt;
    return value.asNumber().asReal().toRational();
}

[[nodiscard]] Expr exactRationalExpression(const numeric::Rational& value) {
    return Expr{numeric::Number{value}};
}

[[nodiscard]] bool exactZero(const Expr& value) {
    const auto rational = exactRationalValue(value);
    return rational && rational->isZero();
}

[[nodiscard]] bool exactOne(const Expr& value) {
    const auto rational = exactRationalValue(value);
    return rational && *rational == numeric::Rational{numeric::BigInt{1}};
}

// Geometry queryの低次数式では，巨大な代数係数を通常Simplifierへ何度も戻すより，
// ASTを小さいまま組み立ててCertifiedEvaluatorに数値包囲だけを任せる方が圧倒的に安い。
// Rational同士だけはここで即時計算し，0/1の自明形も消す。
[[nodiscard]] Expr exactAdd(
    Expr lhs, Expr rhs, const evaluation::BuiltinRegistry& builtins) {
    if (exactZero(lhs))
        return rhs;
    if (exactZero(rhs))
        return lhs;
    const auto left = exactRationalValue(lhs);
    const auto right = exactRationalValue(rhs);
    if (left && right)
        return exactRationalExpression(*left + *right);
    return Expr::call(
        builtins.symbol(evaluation::BuiltinId::Add), {std::move(lhs), std::move(rhs)});
}

[[nodiscard]] Expr exactNegate(Expr value, const evaluation::BuiltinRegistry& builtins) {
    if (const auto rational = exactRationalValue(value))
        return exactRationalExpression(-*rational);
    return Expr::call(
        builtins.symbol(evaluation::BuiltinId::Negate), {std::move(value)});
}

[[nodiscard]] Expr exactSubtract(
    Expr lhs, Expr rhs, const evaluation::BuiltinRegistry& builtins) {
    if (exactZero(rhs))
        return lhs;
    if (exactZero(lhs))
        return exactNegate(std::move(rhs), builtins);
    const auto left = exactRationalValue(lhs);
    const auto right = exactRationalValue(rhs);
    if (left && right)
        return exactRationalExpression(*left - *right);
    if (lhs == rhs)
        return exactRationalExpression(numeric::Rational{numeric::BigInt{0}});
    return Expr::call(
        builtins.symbol(evaluation::BuiltinId::Subtract), {std::move(lhs), std::move(rhs)});
}

[[nodiscard]] Expr exactMultiply(
    Expr lhs, Expr rhs, const evaluation::BuiltinRegistry& builtins) {
    if (exactZero(lhs) || exactZero(rhs))
        return exactRationalExpression(numeric::Rational{numeric::BigInt{0}});
    if (exactOne(lhs))
        return rhs;
    if (exactOne(rhs))
        return lhs;
    const auto left = exactRationalValue(lhs);
    const auto right = exactRationalValue(rhs);
    if (left && right)
        return exactRationalExpression(*left * *right);
    return Expr::call(
        builtins.symbol(evaluation::BuiltinId::Multiply), {std::move(lhs), std::move(rhs)});
}

[[nodiscard]] Expr exactDivide(
    Expr numerator, Expr denominator, const evaluation::BuiltinRegistry& builtins) {
    if (exactZero(numerator))
        return exactRationalExpression(numeric::Rational{numeric::BigInt{0}});
    if (exactOne(denominator))
        return numerator;
    const auto top = exactRationalValue(numerator);
    const auto bottom = exactRationalValue(denominator);
    if (top && bottom && !bottom->isZero())
        return exactRationalExpression(*top / *bottom);
    return Expr::call(
        builtins.symbol(evaluation::BuiltinId::Divide),
        {std::move(numerator), std::move(denominator)});
}

[[nodiscard]] Expr exactSquare(Expr value, const evaluation::BuiltinRegistry& builtins) {
    if (const auto rational = exactRationalValue(value))
        return exactRationalExpression(*rational * *rational);
    return Expr::call(
        builtins.symbol(evaluation::BuiltinId::Power),
        {std::move(value), integerExpression(2)});
}

// exact rootをcanonicalizeするためだけにEvaluator全体へ戻すと，巨大なsurd係数では
// 交点一個に秒単位を費やす。Geometry queryではexact ASTそのものをsource of truthとし，
// viewport判定だけCertifiedEvaluatorで行う。
void appendRawVisiblePoint(
    std::vector<geometry::GeometryValue>& result,
    const Expr& x,
    const Expr& yExpression,
    const expression::Symbol& variable,
    kernel::KernelSession& kernel,
    double xMinimum,
    double xMaximum,
    double yMinimum,
    double yMaximum) {
    const auto xApproximation = approximateReal(x, kernel);
    if (!xApproximation || !inClosedRange(*xApproximation, xMinimum, xMaximum))
        return;

    const Expr y = symbolic::substituteSymbol(yExpression, variable, x);
    const auto yApproximation = approximateReal(y, kernel);
    if (!yApproximation || !inClosedRange(*yApproximation, yMinimum, yMaximum))
        return;

    for (const auto& existing : result) {
        const auto* point = std::get_if<geometry::ExactPoint2D>(&existing);
        if (!point)
            continue;
        const auto existingX = approximateReal(point->x, kernel);
        const auto existingY = approximateReal(point->y, kernel);
        if (existingX && existingY
            && std::abs(*existingX - *xApproximation)
                <= 1e-11 * std::max(1.0, std::abs(*xApproximation))
            && std::abs(*existingY - *yApproximation)
                <= 1e-11 * std::max(1.0, std::abs(*yApproximation)))
            return;
    }

    result.emplace_back(geometry::ExactPoint2D{x, y});
}

void appendVisiblePoint(
    std::vector<geometry::GeometryValue>& result,
    const Expr& rawX,
    const Expr& yExpression,
    const expression::Symbol& variable,
    kernel::KernelSession& kernel,
    double xMinimum,
    double xMaximum,
    double yMinimum,
    double yMaximum) {
    // Solve/substitution後の式を一度通常評価へ通し，GUIへ巨大な未整理式を
    // exact sourceとして返さない。近似値へ落とさずcanonical exact Exprを保つ。
    const Expr x = kernel.evaluate(formatting::formatExpr(rawX));
    const auto xApproximation = approximateReal(x, kernel);
    if (!xApproximation || !inClosedRange(*xApproximation, xMinimum, xMaximum))
        return;

    const Expr substitutedY = symbolic::substituteSymbol(yExpression, variable, x);
    const Expr y = kernel.evaluate(formatting::formatExpr(substitutedY));
    const auto yApproximation = approximateReal(y, kernel);
    if (!yApproximation || !inClosedRange(*yApproximation, yMinimum, yMaximum))
        return;

    for (const auto& existing : result) {
        const auto* point = std::get_if<geometry::ExactPoint2D>(&existing);
        if (!point)
            continue;
        const auto existingX = approximateReal(point->x, kernel);
        const auto existingY = approximateReal(point->y, kernel);
        if (existingX && existingY
            && std::abs(*existingX - *xApproximation)
                <= 1e-11 * std::max(1.0, std::abs(*xApproximation))
            && std::abs(*existingY - *yApproximation)
                <= 1e-11 * std::max(1.0, std::abs(*yApproximation)))
            return;
    }

    result.emplace_back(geometry::ExactPoint2D{x, y});
}

// Solveが返す周期解族 x = a k + b, k in Integer を，現在のx-rangeだけ
// exact pointへ有限展開する。接点をscreen-space polylineの距離で推測せず，
// CASが証明した解集合そのものをviewportで切るための経路である。
[[nodiscard]] std::vector<geometry::GeometryValue> solutionPointsInView(
    const solver::SolutionSet& solutions,
    const Expr& yExpression,
    const expression::Symbol& variable,
    kernel::KernelSession& kernel,
    double xMinimum,
    double xMaximum,
    double yMinimum,
    double yMaximum) {
    if (solutions.kind() != solver::SolutionSetKind::Finite || !solutions.conditions().empty())
        return {};

    constexpr std::int64_t maximumFamilyCandidates = 4096;
    std::vector<geometry::GeometryValue> result;

    for (const solver::SolutionBranch& branch : solutions.branches()) {
        if (!branch.unconditional())
            continue;
        const solver::SolutionBinding* binding = findBinding(branch, variable);
        if (!binding)
            continue;

        if (branch.freeVariables.empty()) {
            appendVisiblePoint(
                result, binding->value, yExpression, variable, kernel,
                xMinimum, xMaximum, yMinimum, yMaximum);
            continue;
        }

        if (branch.freeVariables.size() != 1
            || branch.freeVariables.front().domain != mathematics::NumericDomain::Integer)
            continue;

        const solver::SolverVariable& parameter = branch.freeVariables.front();
        const auto affine = symbolic::toExpressionPolynomial(
            binding->value, parameter.symbol,
            kernel.builtinRegistry(), kernel.mathRegistry(), kernel.angleSemantics());
        if (!affine || affine->degree() > 1)
            continue;

        const Expr offset = affine->coefficient(0);
        const Expr slope = affine->degree() == 0
            ? integerExpression(0)
            : affine->coefficient(1);
        const auto offsetApproximation = approximateReal(offset, kernel);
        const auto slopeApproximation = approximateReal(slope, kernel);
        if (!offsetApproximation || !slopeApproximation)
            continue;

        if (std::abs(*slopeApproximation) <= 1e-15) {
            const Expr x = symbolic::substituteSymbol(
                binding->value, parameter.symbol, integerExpression(0));
            appendVisiblePoint(
                result, x, yExpression, variable, kernel,
                xMinimum, xMaximum, yMinimum, yMaximum);
            continue;
        }

        const double k0 = (xMinimum - *offsetApproximation) / *slopeApproximation;
        const double k1 = (xMaximum - *offsetApproximation) / *slopeApproximation;
        const double lower = std::min(k0, k1);
        const double upper = std::max(k0, k1);
        if (!std::isfinite(lower) || !std::isfinite(upper)
            || lower < static_cast<double>(std::numeric_limits<std::int64_t>::min() / 2)
            || upper > static_cast<double>(std::numeric_limits<std::int64_t>::max() / 2))
            continue;

        // viewport境界がbinary64なので端の丸めだけを吸収する。候補自体は必ず
        // exact kを代入してからcertified approximationでrangeへ再検査する。
        const std::int64_t first = static_cast<std::int64_t>(std::ceil(lower)) - 2;
        const std::int64_t last = static_cast<std::int64_t>(std::floor(upper)) + 2;
        if (last < first || last - first + 1 > maximumFamilyCandidates)
            continue;

        for (std::int64_t k = first; k <= last; ++k) {
            const Expr x = symbolic::substituteSymbol(
                binding->value, parameter.symbol, integerExpression(k));
            appendVisiblePoint(
                result, x, yExpression, variable, kernel,
                xMinimum, xMaximum, yMinimum, yMaximum);
        }
    }

    std::sort(result.begin(), result.end(), [&](const auto& lhs, const auto& rhs) {
        const auto* left = std::get_if<geometry::ExactPoint2D>(&lhs);
        const auto* right = std::get_if<geometry::ExactPoint2D>(&rhs);
        if (!left || !right)
            return false;
        const auto lx = approximateReal(left->x, kernel);
        const auto rx = approximateReal(right->x, kernel);
        return lx && rx && *lx < *rx;
    });
    return result;
}

[[nodiscard]] std::vector<geometry::GeometryValue> solutionPointsInView(
    const Expr& solved,
    const Expr& yExpression,
    const expression::Symbol& variable,
    kernel::KernelSession& kernel,
    double xMinimum,
    double xMaximum,
    double yMinimum,
    double yMaximum) {
    if (!solved.isSolutionSet())
        return {};
    return solutionPointsInView(
        solved.asSolutionSet(), yExpression, variable, kernel,
        xMinimum, xMaximum, yMinimum, yMaximum);
}

[[nodiscard]] std::string finiteDoubleSource(double value) {
    char buffer[64];
    const auto [end, error] = std::to_chars(
        buffer, buffer + sizeof(buffer), value, std::chars_format::general, 17);
    if (error != std::errc{})
        throw ProtocolError{"Could not serialize finite viewport value"};
    return std::string{buffer, end};
}

[[nodiscard]] Expr exactDecimalFromDouble(double value, kernel::KernelSession& kernel) {
    if (!std::isfinite(value))
        throw ProtocolError{"Geometry query viewport must be finite"};
    return kernel.parseExpression(finiteDoubleSource(value));
}

// Symbolic solverでexactな有限列挙が得られない場合だけ使う数値fallback。
// frontendで表示polyline同士を交差させるのではなく，CoreのPlotProgramを同一view上で
// 再評価し，BigFloat bracket/tangency refinementで交点を求める。返却時だけdecimalへ
// materializeするため，screen sampling点そのものを交点として凍結しない。
[[nodiscard]] std::vector<geometry::GeometryValue> refinedNumericFormulaIntersections(
    kernel::KernelSession& kernel,
    const Expr& firstExpression,
    const Expr& secondExpression,
    const expression::Symbol& variable,
    double xMinimum,
    double xMaximum,
    double yMinimum,
    double yMaximum) {
    if (!(std::isfinite(xMinimum) && std::isfinite(xMaximum)
            && std::isfinite(yMinimum) && std::isfinite(yMaximum))
        || !(xMinimum < xMaximum) || !(yMinimum < yMaximum))
        return {};

    plot::PlotRequestOptions requestOptions;
    requestOptions.plotRange = plot::PlotRangeOption{
        exactDecimalFromDouble(yMinimum, kernel),
        exactDecimalFromDouble(yMaximum, kernel)};
    const Expr lower = exactDecimalFromDouble(xMinimum, kernel);
    const Expr upper = exactDecimalFromDouble(xMaximum, kernel);
    std::vector<plot::PlotRequest> requests;
    requests.push_back(plot::PlotRequest{firstExpression, variable, lower, upper, requestOptions});
    requests.push_back(plot::PlotRequest{secondExpression, variable, lower, upper, requestOptions});

    plot::PlotPipelineOptions options;
    options.coarseSampling.precisionBits = 96;
    options.coarseSampling.samplesPerInterval = 97;
    options.coarseSampling.maxTotalSamples = 8192;
    options.adaptiveSampling.maxRecursion = 12;
    options.adaptiveSampling.maxTotalSamples = 32768;
    options.adaptiveSampling.minimumSpanMm = 0.01;
    options.adaptiveSampling.landmarkToleranceMm = 0.001;
    options.intersections.refinementIterations = 64;
    options.intersections.tangencyRefinementIterations = 48;
    options.intersections.maxTangencyCandidates = 1024;
    options.intersections.maxIntersections = 512;
    options.intersections.minimumRefinementSpanMm = 1.0e-9;
    options.intersections.maximumSnapDistanceMm = 0.01;

    const auto* infinity = kernel.symbolRegistry().find("Infinity");
    if (!infinity)
        return {};
    const auto result = plot::buildPlotGeometryPipeline(
        requests, kernel.builtinRegistry(), kernel.mathRegistry(), kernel.angleSemantics(),
        infinity->symbol, {}, options);
    if (!result || !result.output || result.output->curves.empty())
        return {};

    std::vector<geometry::GeometryValue> intersections;
    std::vector<double> acceptedX;
    for (const auto& segment : result.output->curves.front().segments) {
        for (const auto& sample : segment.samples) {
            if (!sample.finite()
                || !plot::hasPlotPointTag(sample.tags, plot::PlotPointTag::CurveIntersection))
                continue;
            const double x = bigFloatToDouble(sample.x);
            const double y = bigFloatToDouble(sample.y);
            if (!inClosedRange(x, xMinimum, xMaximum)
                || !inClosedRange(y, yMinimum, yMaximum))
                continue;
            const double tolerance = 1e-12 * std::max(1.0, std::abs(x));
            if (std::any_of(acceptedX.begin(), acceptedX.end(), [&](double existing) {
                    return std::abs(existing - x) <= tolerance;
                }))
                continue;
            acceptedX.push_back(x);
            intersections.emplace_back(geometry::ExactPoint2D{
                exactDecimalFromDouble(x, kernel),
                exactDecimalFromDouble(y, kernel)});
        }
    }
    return intersections;
}

// GUIで特に多い「一次/二次のexact Formula同士」は，一般PolynomialSolverの
// coefficient proof/canonicalizationへ入る前に閉形式で処理する。
// leading coefficientがRationalで非零と確定できる場合に限定するため，
// exactnessを落とさず，適用不能なら従来solverへそのまま戻せる。
[[nodiscard]] std::optional<std::vector<geometry::GeometryValue>>
fastLowDegreeFormulaIntersections(
    const symbolic::ExpressionPolynomial& first,
    const symbolic::ExpressionPolynomial& second,
    const Expr& yExpression,
    const expression::Symbol& variable,
    kernel::KernelSession& kernel,
    double xMinimum,
    double xMaximum,
    double yMinimum,
    double yMaximum) {
    const std::size_t degree = std::max(first.degree(), second.degree());
    if (degree == 0 || degree > 2)
        return std::nullopt;

    const auto& builtins = kernel.builtinRegistry();
    Expr c = exactSubtract(first.coefficient(0), second.coefficient(0), builtins);
    Expr b = exactSubtract(first.coefficient(1), second.coefficient(1), builtins);
    // Tangent formula等の係数は「surd/surd」の見た目になりやすい。
    // Q(sqrt(r))へ閉じる場合はここで一度だけrationalizeし，以降の判別式を小さく保つ。
    if (auto canonical = geometry::canonicalQuadraticSurdExpression(b, builtins))
        b = std::move(*canonical);
    if (auto canonical = geometry::canonicalQuadraticSurdExpression(c, builtins))
        c = std::move(*canonical);

    std::vector<geometry::GeometryValue> result;
    if (degree == 1) {
        // Symbolic slopeのnonzero proof自体が高価になり得るため，ここでは
        // Rational slope差だけをfast pathにする。一般代数係数は既存solverへ戻す。
        const auto slope = exactRationalValue(b);
        if (!slope || slope->isZero())
            return std::nullopt;
        Expr x = exactDivide(exactNegate(std::move(c), builtins), std::move(b), builtins);
        appendRawVisiblePoint(
            result, x, yExpression, variable, kernel,
            xMinimum, xMaximum, yMinimum, yMaximum);
        return result;
    }

    Expr a = exactSubtract(first.coefficient(2), second.coefficient(2), builtins);
    const auto leading = exactRationalValue(a);
    if (!leading || leading->isZero())
        return std::nullopt;

    // D=b^2-4ac。aがRationalと確定しているので，a!=0の証明や
    // discriminantのzero/nonzero証明を先に要求しない。D<0ならsqrt(D)を含むrootの
    // certified real approximationが失敗するため自然に候補から落ち，D=0ならdedupされる。
    const numeric::Rational fourA = numeric::Rational{numeric::BigInt{4}} * *leading;
    Expr discriminant = exactSubtract(
        exactSquare(b, builtins),
        exactMultiply(exactRationalExpression(fourA), c, builtins),
        builtins);
    if (auto canonical = geometry::canonicalQuadraticSurdExpression(discriminant, builtins))
        discriminant = std::move(*canonical);
    Expr root = Expr::call(
        builtins.symbol(evaluation::BuiltinId::Sqrt), {std::move(discriminant)});
    Expr minusB = exactNegate(b, builtins);
    Expr denominator = exactRationalExpression(
        numeric::Rational{numeric::BigInt{2}} * *leading);

    Expr firstRoot = exactDivide(
        exactAdd(minusB, root, builtins), denominator, builtins);
    Expr secondRoot = exactDivide(
        exactSubtract(std::move(minusB), std::move(root), builtins),
        std::move(denominator), builtins);

    appendRawVisiblePoint(
        result, firstRoot, yExpression, variable, kernel,
        xMinimum, xMaximum, yMinimum, yMaximum);
    appendRawVisiblePoint(
        result, secondRoot, yExpression, variable, kernel,
        xMinimum, xMaximum, yMinimum, yMaximum);
    return result;
}

[[nodiscard]] std::vector<geometry::GeometryValue> formulaIntersections(
    kernel::KernelSession& kernel,
    std::string_view firstSource,
    std::string_view secondSource,
    std::string_view variableSource,
    double xMinimum,
    double xMaximum,
    double yMinimum,
    double yMaximum) {
    const Expr variableExpression = kernel.parseExpression(variableSource);
    if (!variableExpression.isSymbol())
        throw ProtocolError{"Formula intersection variable must be a symbol"};
    const expression::Symbol variable = variableExpression.asSymbol();
    const Expr firstExpression = kernel.parseExpression(firstSource);
    const Expr secondExpression = kernel.parseExpression(secondSource);
    const auto& builtins = kernel.builtinRegistry();

    const auto firstPolynomial = symbolic::toExpressionPolynomial(
        firstExpression, variable, builtins, kernel.mathRegistry(),
        kernel.angleSemantics(), {.maximumDegree = 64, .maximumTerms = 256});
    const auto secondPolynomial = symbolic::toExpressionPolynomial(
        secondExpression, variable, builtins, kernel.mathRegistry(),
        kernel.angleSemantics(), {.maximumDegree = 64, .maximumTerms = 256});

    const Expr relation = Expr::call(
        builtins.symbol(evaluation::BuiltinId::Equal),
        {firstExpression, secondExpression});

    // Polynomial同士はEvaluatorの一般solve dispatcherへ戻さない。
    // 一変数exact polynomial solverを直接呼び，linear/quadraticを含めて
    // Root/代数数まで同じexact経路で処理する。GUI交点の最頻出経路なので，
    // parser->solve文字列->transcendental probe等の固定費をここでは払わない。
    if (firstPolynomial && secondPolynomial) {
        // y座標は式木の短い側から作る。接線Formulaのような巨大な一次式とx^2の
        // 交点では，x^2へ代入した方がexact ASTもcertified evaluationも圧倒的に小さい。
        const Expr& yExpression = firstSource.size() <= secondSource.size()
            ? firstExpression
            : secondExpression;
        if (auto fast = fastLowDegreeFormulaIntersections(
                *firstPolynomial, *secondPolynomial, yExpression, variable, kernel,
                xMinimum, xMaximum, yMinimum, yMaximum))
            return *fast;

        const solver::SolutionSet solved = solver::solveUnivariatePolynomialRelation(
            relation, variable, builtins, kernel.mathRegistry(), kernel.angleSemantics());
        if (solved.kind() != solver::SolutionSetKind::Unresolved) {
            return solutionPointsInView(
                solved, yExpression, variable, kernel,
                xMinimum, xMaximum, yMinimum, yMaximum);
        }
    }

    // sin[u] == cos[u] は一般solveへ入れず tan[u] == 1 へexact変換する。
    // 同一affine argumentに限るのでcos[u]==0で失う解はなく，周期解族をそのまま
    // viewport内へ有限展開できる。GUIで頻出するsin/cos交点をnumeric fallbackへ落とさない。
    const auto sameArgumentSinCos = [&]() -> std::optional<solver::SolutionSet> {
        if (!firstExpression.isCall() || !secondExpression.isCall()
            || firstExpression.asCall().arguments.size() != 1
            || secondExpression.asCall().arguments.size() != 1
            || firstExpression.asCall().arguments.front() != secondExpression.asCall().arguments.front())
            return std::nullopt;
        const auto* firstFunction = kernel.mathRegistry().findFunction(firstExpression.asCall().head);
        const auto* secondFunction = kernel.mathRegistry().findFunction(secondExpression.asCall().head);
        if (!firstFunction || !secondFunction)
            return std::nullopt;
        const bool sinCos =
            (firstFunction->id == mathematics::FunctionId::Sin
                && secondFunction->id == mathematics::FunctionId::Cos)
            || (firstFunction->id == mathematics::FunctionId::Cos
                && secondFunction->id == mathematics::FunctionId::Sin);
        if (!sinCos)
            return std::nullopt;
        const auto* tangent = kernel.mathRegistry().findFunction(mathematics::FunctionId::Tan);
        if (!tangent)
            return std::nullopt;
        const Expr tangentValue = Expr::call(
            tangent->symbol, {firstExpression.asCall().arguments.front()});
        const Expr transformed = Expr::call(
            builtins.symbol(evaluation::BuiltinId::Equal),
            {tangentValue, integerExpression(1)});
        return solver::solveRealPeriodicFunctionRelation(
            transformed, variable, builtins, kernel.mathRegistry(), kernel.angleSemantics());
    }();
    if (sameArgumentSinCos && sameArgumentSinCos->kind() != solver::SolutionSetKind::Unresolved) {
        return solutionPointsInView(
            *sameArgumentSinCos, firstExpression, variable, kernel,
            xMinimum, xMaximum, yMinimum, yMaximum);
    }

    // 定数との周期函数等は既存のsymbolic solveがexactな整数parameter族を返せる。
    // ここだけは一般solveを許可し，得られたx=a*k+bをviewport内へexact展開する。
    const bool firstConstant = firstPolynomial && firstPolynomial->degree() == 0;
    const bool secondConstant = secondPolynomial && secondPolynomial->degree() == 0;
    if (firstConstant || secondConstant) {
        try {
            const std::string solveSource = "solve[(" + std::string{firstSource} + ")==((" +
                std::string{secondSource} + "))," + std::string{variableSource} + ",Real]";
            const Expr solved = kernel.evaluate(solveSource);
            auto exact = solutionPointsInView(
                solved, firstExpression, variable, kernel,
                xMinimum, xMaximum, yMinimum, yMaximum);
            if (!exact.empty())
                return exact;
            if (solved.isSolutionSet()) {
                const auto kind = solved.asSolutionSet().kind();
                if (kind == solver::SolutionSetKind::Empty
                    || kind == solver::SolutionSetKind::Universal)
                    return {};
            }
        }
        catch (...) {
            // 次のbounded numeric refinementへ落とす。
        }
    }

    // exact solverが有限列挙できない場合の第二経路。
    // WPF上の描画polyline交差ではなく，CoreのPlotProgramを96-bitで再評価して
    // bracket/tangencyをrefineする。これでも求まらない場合にのみfrontend fallbackへ進む。
    return refinedNumericFormulaIntersections(
        kernel, firstExpression, secondExpression, variable,
        xMinimum, xMaximum, yMinimum, yMaximum);
}

[[nodiscard]] std::optional<geometry::ExactLine2D> affineFormulaLine(
    kernel::KernelSession& kernel,
    std::string_view formulaSource,
    std::string_view variableSource) {
    const Expr variableExpression = kernel.parseExpression(variableSource);
    if (!variableExpression.isSymbol())
        throw ProtocolError{"Formula tangent variable must be a symbol"};
    const expression::Symbol variable = variableExpression.asSymbol();
    const Expr formulaExpression = kernel.parseExpression(formulaSource);
    const auto polynomial = symbolic::toExpressionPolynomial(
        formulaExpression, variable, kernel.builtinRegistry(), kernel.mathRegistry(),
        kernel.angleSemantics(), {.maximumDegree = 1, .maximumTerms = 64});
    if (!polynomial || polynomial->degree() > 1)
        return std::nullopt;

    Expr y0 = polynomial->coefficient(0);
    Expr y1 = y0;
    if (polynomial->degree() == 1)
        y1 = exactAdd(y0, polynomial->coefficient(1), kernel.builtinRegistry());
    return geometry::ExactLine2D{
        {integerExpression(0), std::move(y0)},
        {integerExpression(1), std::move(y1)}};
}

struct LinearDirectionSupport final {
    bool vertical = false;
    Expr slope = integerExpression(0);
};

struct LinearPointConstraint final {
    geometry::ExactPoint2D point;
};

struct LinearParallelConstraint final {
    LinearDirectionSupport direction;
};

struct LinearPerpendicularConstraint final {
    LinearDirectionSupport direction;
};

struct LinearCircleTangentConstraint final {
    geometry::ExactCircle2D circle;
};

struct LinearFormulaTangentConstraint final {
    Expr expression;
    expression::Symbol variable;
    Expr derivative;
};

using LinearFunctionConstraint = std::variant<
    LinearPointConstraint,
    LinearParallelConstraint,
    LinearPerpendicularConstraint,
    LinearCircleTangentConstraint,
    LinearFormulaTangentConstraint>;

struct LinearFunctionSolveResult final {
    std::vector<geometry::GeometryValue> candidates;
    bool degenerateFamilies = false;
    bool incomplete = false;
};

[[nodiscard]] LinearDirectionSupport lineDirection(
    const geometry::ExactLine2D& line,
    const evaluation::BuiltinRegistry& builtins) {
    Expr dx = exactSubtract(line.second.x, line.first.x, builtins);
    if (exactZero(dx))
        return LinearDirectionSupport{true, integerExpression(0)};
    Expr dy = exactSubtract(line.second.y, line.first.y, builtins);
    return LinearDirectionSupport{
        false, exactDivide(std::move(dy), std::move(dx), builtins)};
}

[[nodiscard]] Expr resolveBranchBinding(
    const solver::SolutionBranch& branch,
    const expression::Symbol& target,
    const std::optional<std::pair<expression::Symbol, Expr>>& freeSubstitution = std::nullopt) {
    const solver::SolutionBinding* binding = findBinding(branch, target);
    if (!binding)
        throw ProtocolError{"Missing linear-function solution binding"};

    Expr value = binding->value;
    if (freeSubstitution)
        value = symbolic::substituteSymbol(
            value, freeSubstitution->first, freeSubstitution->second);

    // Multi-variable solveはbindingが他のbindingを参照する場合がある。
    // 依存が浅い通常のtriangular branchを数回展開し，循環bindingはそのまま残す。
    for (std::size_t pass = 0; pass < branch.bindings.size(); ++pass) {
        bool changed = false;
        for (const solver::SolutionBinding& other : branch.bindings) {
            if (other.variable.sameIdentity(target))
                continue;
            Expr replacement = other.value;
            if (freeSubstitution)
                replacement = symbolic::substituteSymbol(
                    replacement, freeSubstitution->first, freeSubstitution->second);
            const Expr substituted = symbolic::substituteSymbol(value, other.variable, replacement);
            if (!(substituted == value)) {
                value = substituted;
                changed = true;
            }
        }
        if (!changed)
            break;
    }
    return value;
}

void appendLinearFunctionCandidate(
    std::vector<geometry::GeometryValue>& candidates,
    Expr slope,
    Expr intercept,
    kernel::KernelSession& kernel) {
    try {
        slope = kernel.evaluate(formatting::formatExpr(slope));
        intercept = kernel.evaluate(formatting::formatExpr(intercept));
        // Circle/Root系のsolve bindingでは sqrt(r)^3 のような代数的に正しいが
        // Formula表示として冗長な形が残ることがある。Q(sqrt(r))へ閉じる場合だけ
        // canonical surdへ戻し，生成する一次式を短く保つ。
        if (auto canonical = geometry::canonicalQuadraticSurdExpression(
                slope, kernel.builtinRegistry()))
            slope = std::move(*canonical);
        if (auto canonical = geometry::canonicalQuadraticSurdExpression(
                intercept, kernel.builtinRegistry()))
            intercept = std::move(*canonical);
    }
    catch (...) {
        return;
    }

    const auto slopeApproximation = approximateReal(slope, kernel);
    const auto interceptApproximation = approximateReal(intercept, kernel);
    if (!slopeApproximation || !interceptApproximation
        || !std::isfinite(*slopeApproximation) || !std::isfinite(*interceptApproximation))
        return;

    for (const geometry::GeometryValue& existing : candidates) {
        const auto* line = std::get_if<geometry::ExactLine2D>(&existing);
        if (!line)
            continue;
        const auto existingB = approximateReal(line->first.y, kernel);
        const auto existingY1 = approximateReal(line->second.y, kernel);
        if (!existingB || !existingY1)
            continue;
        const double existingM = *existingY1 - *existingB;
        const double slopeScale = std::max({1.0, std::abs(existingM), std::abs(*slopeApproximation)});
        const double interceptScale = std::max({1.0, std::abs(*existingB), std::abs(*interceptApproximation)});
        if (std::abs(existingM - *slopeApproximation) <= 1e-11 * slopeScale
            && std::abs(*existingB - *interceptApproximation) <= 1e-11 * interceptScale)
            return;
    }

    const auto& builtins = kernel.builtinRegistry();
    Expr yAtOne = exactAdd(intercept, slope, builtins);
    if (auto canonical = geometry::canonicalQuadraticSurdExpression(yAtOne, builtins))
        yAtOne = std::move(*canonical);
    candidates.emplace_back(geometry::ExactLine2D{
        {integerExpression(0), std::move(intercept)},
        {integerExpression(1), std::move(yAtOne)}});
}

void materializeLinearFunctionSolutions(
    const Expr& solved,
    const expression::Symbol& slopeSymbol,
    const expression::Symbol& interceptSymbol,
    const std::vector<expression::Symbol>& tangentParameters,
    kernel::KernelSession& kernel,
    double xMinimum,
    double xMaximum,
    LinearFunctionSolveResult& result) {
    if (!solved.isSolutionSet()) {
        result.incomplete = true;
        return;
    }

    const solver::SolutionSet& solutions = solved.asSolutionSet();
    if (solutions.kind() == solver::SolutionSetKind::Empty)
        return;
    if (solutions.kind() == solver::SolutionSetKind::Universal) {
        result.degenerateFamilies = true;
        return;
    }
    if (solutions.kind() != solver::SolutionSetKind::Finite || !solutions.conditions().empty()) {
        result.incomplete = true;
        if (solutions.kind() == solver::SolutionSetKind::Conditional)
            result.degenerateFamilies = true;
        return;
    }

    constexpr std::int64_t maximumPeriodicCandidates = 4096;
    for (const solver::SolutionBranch& branch : solutions.branches()) {
        if (!branch.unconditional()) {
            result.incomplete = true;
            continue;
        }
        if (!findBinding(branch, slopeSymbol) || !findBinding(branch, interceptSymbol)) {
            result.incomplete = true;
            continue;
        }

        if (branch.freeVariables.empty()) {
            appendLinearFunctionCandidate(
                result.candidates,
                resolveBranchBinding(branch, slopeSymbol),
                resolveBranchBinding(branch, interceptSymbol),
                kernel);
            continue;
        }

        if (branch.freeVariables.size() != 1
            || branch.freeVariables.front().domain != mathematics::NumericDomain::Integer) {
            result.degenerateFamilies = true;
            continue;
        }

        const solver::SolverVariable& parameter = branch.freeVariables.front();
        std::optional<Expr> parameterLocation;
        for (const expression::Symbol& tangentParameter : tangentParameters) {
            if (findBinding(branch, tangentParameter)) {
                parameterLocation = resolveBranchBinding(branch, tangentParameter);
                break;
            }
        }
        if (!parameterLocation) {
            result.incomplete = true;
            continue;
        }

        const auto affine = symbolic::toExpressionPolynomial(
            *parameterLocation, parameter.symbol,
            kernel.builtinRegistry(), kernel.mathRegistry(), kernel.angleSemantics(),
            {.maximumDegree = 1, .maximumTerms = 64});
        if (!affine || affine->degree() > 1) {
            result.incomplete = true;
            continue;
        }

        const Expr offset = affine->coefficient(0);
        const Expr step = affine->degree() == 0
            ? integerExpression(0)
            : affine->coefficient(1);
        const auto offsetApproximation = approximateReal(offset, kernel);
        const auto stepApproximation = approximateReal(step, kernel);
        if (!offsetApproximation || !stepApproximation) {
            result.incomplete = true;
            continue;
        }
        if (std::abs(*stepApproximation) <= 1e-15) {
            const std::pair substitution{parameter.symbol, integerExpression(0)};
            appendLinearFunctionCandidate(
                result.candidates,
                resolveBranchBinding(branch, slopeSymbol, substitution),
                resolveBranchBinding(branch, interceptSymbol, substitution),
                kernel);
            continue;
        }

        const double k0 = (xMinimum - *offsetApproximation) / *stepApproximation;
        const double k1 = (xMaximum - *offsetApproximation) / *stepApproximation;
        const double lower = std::min(k0, k1);
        const double upper = std::max(k0, k1);
        if (!std::isfinite(lower) || !std::isfinite(upper)
            || lower < static_cast<double>(std::numeric_limits<std::int64_t>::min() / 2)
            || upper > static_cast<double>(std::numeric_limits<std::int64_t>::max() / 2)) {
            result.incomplete = true;
            continue;
        }

        const std::int64_t first = static_cast<std::int64_t>(std::ceil(lower)) - 2;
        const std::int64_t last = static_cast<std::int64_t>(std::floor(upper)) + 2;
        if (last < first || last - first + 1 > maximumPeriodicCandidates) {
            result.incomplete = true;
            continue;
        }

        for (std::int64_t k = first; k <= last; ++k) {
            const std::pair substitution{parameter.symbol, integerExpression(k)};
            const Expr tangentLocation = symbolic::substituteSymbol(
                *parameterLocation, parameter.symbol, integerExpression(k));
            const auto tangentApproximation = approximateReal(tangentLocation, kernel);
            if (!tangentApproximation
                || !inClosedRange(*tangentApproximation, xMinimum, xMaximum))
                continue;
            appendLinearFunctionCandidate(
                result.candidates,
                resolveBranchBinding(branch, slopeSymbol, substitution),
                resolveBranchBinding(branch, interceptSymbol, substitution),
                kernel);
        }
    }
}

[[nodiscard]] LinearFunctionSolveResult solveLinearFunctionConstraints(
    const std::array<LinearFunctionConstraint, 2>& constraints,
    kernel::KernelSession& kernel,
    std::uint64_t requestId,
    double xMinimum,
    double xMaximum) {
    LinearFunctionSolveResult result;
    const auto& builtins = kernel.builtinRegistry();

    const std::string suffix = std::to_string(requestId);

    // Formula接線を point/circle と組み合わせる最頻出経路は，m,b,t の3変数系へ
    // 持ち込まず，接点parameter t だけの方程式へ先に消去する。
    // 例えば y=x^2 と P=(3,0) なら 6t-t^2=0 へ落ちるため，既存の
    // 一変数exact solveがそのまま使え，multivariate solveの未解決を避けられる。
    std::optional<std::size_t> singleFormulaIndex;
    for (std::size_t index = 0; index < constraints.size(); ++index) {
        if (std::holds_alternative<LinearFormulaTangentConstraint>(constraints[index])) {
            if (singleFormulaIndex) {
                singleFormulaIndex.reset();
                break;
            }
            singleFormulaIndex = index;
        }
    }
    if (singleFormulaIndex) {
        const std::size_t formulaIndex = *singleFormulaIndex;
        const std::size_t otherIndex = 1 - formulaIndex;
        const auto& formula = std::get<LinearFormulaTangentConstraint>(constraints[formulaIndex]);
        const LinearFunctionConstraint& other = constraints[otherIndex];

        // parallel/perpendicular + tangent は現行UIでは作らない。Point/Circleとの
        // 組合せだけをここでexactに一変数化し，それ以外は一般系へ戻す。
        if (std::holds_alternative<LinearPointConstraint>(other)
            || std::holds_alternative<LinearCircleTangentConstraint>(other)) {
            const Expr parameterExpression = kernel.parseExpression("mmpLineT" + suffix + "0");
            if (!parameterExpression.isSymbol())
                throw ProtocolError{"Could not allocate tangent parameter"};
            const expression::Symbol parameterSymbol = parameterExpression.asSymbol();

            Expr value = symbolic::substituteSymbol(
                formula.expression, formula.variable, parameterExpression);
            Expr slope = symbolic::substituteSymbol(
                formula.derivative, formula.variable, parameterExpression);
            Expr intercept = exactSubtract(
                value, exactMultiply(slope, parameterExpression, builtins), builtins);

            std::optional<Expr> residual;
            if (const auto* point = std::get_if<LinearPointConstraint>(&other)) {
                residual = exactSubtract(
                    exactAdd(
                        exactMultiply(slope, point->point.x, builtins),
                        intercept, builtins),
                    point->point.y, builtins);
            }
            else {
                const auto& circle = std::get<LinearCircleTangentConstraint>(other).circle;
                Expr signedDistanceNumerator = exactSubtract(
                    exactAdd(
                        exactMultiply(slope, circle.center.x, builtins),
                        intercept, builtins),
                    circle.center.y, builtins);
                residual = exactSubtract(
                    exactSquare(std::move(signedDistanceNumerator), builtins),
                    exactMultiply(
                        circle.radiusSquared,
                        exactAdd(exactSquare(slope, builtins), integerExpression(1), builtins),
                        builtins),
                    builtins);
            }

            try {
                solver::SolutionSet solutions = solver::SolutionSet::unresolved(
                    {solver::SolverVariable{parameterSymbol, mathematics::NumericDomain::Real}});

                // Polynomial residualは文字列経由の一般solveへ戻さず，既存のexact
                // univariate polynomial solverへ直接渡す。AST上の t*t と t^2 の
                // canonicalizationもこの経路で行われる。
                const auto polynomial = symbolic::toExpressionPolynomial(
                    *residual, parameterSymbol, builtins, kernel.mathRegistry(),
                    kernel.angleSemantics(), {.maximumDegree = 64, .maximumTerms = 512});
                if (polynomial) {
                    const Expr relation = Expr::call(
                        builtins.symbol(evaluation::BuiltinId::Equal),
                        {*residual, integerExpression(0)});
                    solutions = solver::solveUnivariatePolynomialRelation(
                        relation, parameterSymbol, builtins, kernel.mathRegistry(),
                        kernel.angleSemantics());
                }

                if (solutions.kind() == solver::SolutionSetKind::Unresolved) {
                    const std::string solveSource = "solve[("
                        + formatting::formatExpr(*residual) + ")==0,"
                        + parameterSymbol.name() + ",Real]";
                    const Expr solved = kernel.evaluate(solveSource);
                    if (!solved.isSolutionSet()) {
                        result.incomplete = true;
                        return result;
                    }
                    solutions = solved.asSolutionSet();
                }

                if (solutions.kind() == solver::SolutionSetKind::Empty)
                    return result;
                if (solutions.kind() == solver::SolutionSetKind::Universal) {
                    result.degenerateFamilies = true;
                    return result;
                }
                if (solutions.kind() != solver::SolutionSetKind::Finite
                    || !solutions.conditions().empty()) {
                    result.incomplete = true;
                    if (solutions.kind() == solver::SolutionSetKind::Conditional)
                        result.degenerateFamilies = true;
                    return result;
                }

                // y=0 のdummy点として既存のperiodic-family materializerを流用する。
                // Formula接点は現在のX表示範囲で有限化するというGeometryQuery契約。
                const auto roots = solutionPointsInView(
                    solutions, integerExpression(0), parameterSymbol, kernel,
                    xMinimum, xMaximum, -1.0, 1.0);
                for (const geometry::GeometryValue& rootValue : roots) {
                    const auto* root = std::get_if<geometry::ExactPoint2D>(&rootValue);
                    if (!root)
                        continue;
                    Expr candidateSlope = symbolic::substituteSymbol(
                        slope, parameterSymbol, root->x);
                    Expr candidateIntercept = symbolic::substituteSymbol(
                        intercept, parameterSymbol, root->x);
                    appendLinearFunctionCandidate(
                        result.candidates, std::move(candidateSlope),
                        std::move(candidateIntercept), kernel);
                }
                return result;
            }
            catch (const error::CalcError&) {
                throw;
            }
            catch (...) {
                result.incomplete = true;
                return result;
            }
        }
    }
    const Expr slopeExpression = kernel.parseExpression("mmpLineSlope" + suffix);
    const Expr interceptExpression = kernel.parseExpression("mmpLineIntercept" + suffix);
    if (!slopeExpression.isSymbol() || !interceptExpression.isSymbol())
        throw ProtocolError{"Could not allocate internal line-construction symbols"};
    const expression::Symbol slopeSymbol = slopeExpression.asSymbol();
    const expression::Symbol interceptSymbol = interceptExpression.asSymbol();

    std::vector<Expr> equations;
    std::vector<expression::Symbol> unknowns{slopeSymbol, interceptSymbol};
    std::vector<expression::Symbol> tangentParameters;

    auto addEquation = [&](Expr expression) {
        equations.push_back(std::move(expression));
    };

    for (std::size_t index = 0; index < constraints.size(); ++index) {
        const LinearFunctionConstraint& constraint = constraints[index];
        if (const auto* point = std::get_if<LinearPointConstraint>(&constraint)) {
            Expr lineY = exactAdd(
                exactMultiply(slopeExpression, point->point.x, builtins),
                interceptExpression, builtins);
            addEquation(exactSubtract(std::move(lineY), point->point.y, builtins));
            continue;
        }
        if (const auto* parallel = std::get_if<LinearParallelConstraint>(&constraint)) {
            if (parallel->direction.vertical)
                return result; // vertical result cannot be represented as f(x)
            addEquation(exactSubtract(
                slopeExpression, parallel->direction.slope, builtins));
            continue;
        }
        if (const auto* perpendicular = std::get_if<LinearPerpendicularConstraint>(&constraint)) {
            if (perpendicular->direction.vertical) {
                addEquation(slopeExpression); // y=const
            }
            else {
                addEquation(exactAdd(
                    exactMultiply(slopeExpression, perpendicular->direction.slope, builtins),
                    integerExpression(1), builtins));
            }
            continue;
        }
        if (const auto* circle = std::get_if<LinearCircleTangentConstraint>(&constraint)) {
            // (m*cx+b-cy)^2 = r^2*(m^2+1).  rそのものを導入しないので，
            // exact CircleのradiusSquaredをそのまま多項式系へ渡せる。
            Expr signedDistanceNumerator = exactSubtract(
                exactAdd(
                    exactMultiply(slopeExpression, circle->circle.center.x, builtins),
                    interceptExpression, builtins),
                circle->circle.center.y, builtins);
            Expr lhs = exactSquare(std::move(signedDistanceNumerator), builtins);
            Expr rhs = exactMultiply(
                circle->circle.radiusSquared,
                exactAdd(exactSquare(slopeExpression, builtins), integerExpression(1), builtins),
                builtins);
            addEquation(exactSubtract(std::move(lhs), std::move(rhs), builtins));
            continue;
        }
        if (const auto* formula = std::get_if<LinearFormulaTangentConstraint>(&constraint)) {
            const std::string parameterName = "mmpLineT" + suffix + std::to_string(index);
            const Expr parameterExpression = kernel.parseExpression(parameterName);
            if (!parameterExpression.isSymbol())
                throw ProtocolError{"Could not allocate tangent parameter"};
            const expression::Symbol parameterSymbol = parameterExpression.asSymbol();
            unknowns.push_back(parameterSymbol);
            tangentParameters.push_back(parameterSymbol);

            Expr value = symbolic::substituteSymbol(
                formula->expression, formula->variable, parameterExpression);
            Expr derivative = symbolic::substituteSymbol(
                formula->derivative, formula->variable, parameterExpression);
            addEquation(exactSubtract(slopeExpression, derivative, builtins));
            Expr tangentIntercept = exactSubtract(
                std::move(value),
                exactMultiply(slopeExpression, parameterExpression, builtins),
                builtins);
            addEquation(exactSubtract(interceptExpression, std::move(tangentIntercept), builtins));
            continue;
        }
    }

    // まずASTのまま多変数polynomial solverへ渡す。文字列へ戻す一般solveでは，
    // tangentの b=f(t)-f'(t)t に現れる t*t と t^2 がsimplifier上でまだ同類項に
    // 統合されず，parabola同士の共通接線のような本来単純な系が未解決になり得る。
    // polynomial backendはExpressionPolynomialへ正規化するため，この非対称性を避けられる。
    if (unknowns.size() >= 2) {
        std::vector<Expr> polynomialRelations;
        polynomialRelations.reserve(equations.size());
        for (const Expr& equation : equations) {
            polynomialRelations.push_back(Expr::call(
                builtins.symbol(evaluation::BuiltinId::Equal),
                {equation, integerExpression(0)}));
        }
        if (auto polynomialSolutions = solver::solvePolynomialSystem(
                polynomialRelations, unknowns, mathematics::NumericDomain::Real,
                builtins, kernel.mathRegistry(), kernel.angleSemantics());
            polynomialSolutions
            && polynomialSolutions->kind() != solver::SolutionSetKind::Unresolved) {
            materializeLinearFunctionSolutions(
                Expr::solutionSet(std::move(*polynomialSolutions)),
                slopeSymbol, interceptSymbol, tangentParameters,
                kernel, xMinimum, xMaximum, result);
            return result;
        }
    }

    std::string solveSource = "solve[{";
    for (std::size_t index = 0; index < equations.size(); ++index) {
        if (index != 0)
            solveSource += ',';
        solveSource += formatting::formatExpr(equations[index]);
        solveSource += "==0";
    }
    solveSource += "},{";
    for (std::size_t index = 0; index < unknowns.size(); ++index) {
        if (index != 0)
            solveSource += ',';
        solveSource += unknowns[index].name();
    }
    solveSource += "},Real]";

    try {
        const Expr solved = kernel.evaluate(solveSource);
        materializeLinearFunctionSolutions(
            solved, slopeSymbol, interceptSymbol, tangentParameters,
            kernel, xMinimum, xMaximum, result);
    }
    catch (const error::CalcError&) {
        throw;
    }
    catch (...) {
        result.incomplete = true;
    }
    return result;
}


[[nodiscard]] bool rationalPoint(const geometry::ExactPoint2D& point) {
    return exactRationalValue(point.x).has_value() && exactRationalValue(point.y).has_value();
}

[[nodiscard]] bool rationalLine(const geometry::ExactLine2D& line) {
    return rationalPoint(line.first) && rationalPoint(line.second);
}

struct CompiledTangentFormula final {
    plot::PlotProgram program;
};

using ThreeConstraintOperand =
    std::variant<geometry::CircleThreeConstraint, CompiledTangentFormula>;

[[nodiscard]] Expr finiteDoubleExpression(double value, kernel::KernelSession& kernel) {
    std::array<char, 64> buffer{};
    const auto converted = std::to_chars(
        buffer.data(), buffer.data() + buffer.size(), value,
        std::chars_format::general, std::numeric_limits<double>::max_digits10);
    if (converted.ec != std::errc{})
        throw ProtocolError{"Failed to format a numeric circle candidate"};
    return kernel.parseExpression(std::string_view{
        buffer.data(), static_cast<std::size_t>(converted.ptr - buffer.data())});
}

[[nodiscard]] std::optional<NumericCircleConstraint> numericSupportConstraint(
    const geometry::GeometryValue& support,
    kernel::KernelSession& kernel) {
    if (const auto* line = std::get_if<geometry::ExactLine2D>(&support)) {
        const auto x0 = approximateReal(line->first.x, kernel);
        const auto y0 = approximateReal(line->first.y, kernel);
        const auto x1 = approximateReal(line->second.x, kernel);
        const auto y1 = approximateReal(line->second.y, kernel);
        if (!x0 || !y0 || !x1 || !y1)
            return std::nullopt;
        double a = *y0 - *y1;
        double b = *x1 - *x0;
        double c = *x0 * *y1 - *x1 * *y0;
        const double norm = std::hypot(a, b);
        if (!std::isfinite(norm) || norm == 0.0)
            return std::nullopt;
        return NumericCircleLineConstraint{a / norm, b / norm, c / norm};
    }
    if (const auto* circle = std::get_if<geometry::ExactCircle2D>(&support)) {
        const auto x = approximateReal(circle->center.x, kernel);
        const auto y = approximateReal(circle->center.y, kernel);
        const auto radiusSquared = approximateReal(circle->radiusSquared, kernel);
        if (!x || !y || !radiusSquared || *radiusSquared <= 0.0)
            return std::nullopt;
        return NumericCircleCircleConstraint{*x, *y, std::sqrt(*radiusSquared)};
    }
    return std::nullopt;
}

[[nodiscard]] std::optional<NumericCircleConstraint> numericConstraint(
    const ThreeConstraintOperand& wrapped,
    const geometry::GeometrySession& geometrySession,
    kernel::KernelSession& kernel) {
    if (const auto* formula = std::get_if<CompiledTangentFormula>(&wrapped))
        return NumericCircleFormulaConstraint{formula->program, kernel.angleSemantics()};
    const auto* constraint = std::get_if<geometry::CircleThreeConstraint>(&wrapped);
    if (!constraint)
        return std::nullopt;
    if (const auto* pointConstraint = std::get_if<geometry::CirclePointConstraint>(constraint)) {
        const GeometryObject* object = geometrySession.find(pointConstraint->point);
        if (!object || object->evaluation.status != GeometryEvaluationStatus::Defined
            || !object->evaluation.value)
            return std::nullopt;
        const auto* point = std::get_if<geometry::ExactPoint2D>(&*object->evaluation.value);
        if (!point)
            return std::nullopt;
        const auto x = approximateReal(point->x, kernel);
        const auto y = approximateReal(point->y, kernel);
        if (!x || !y)
            return std::nullopt;
        return NumericCirclePointConstraint{*x, *y};
    }
    if (const auto* radius = std::get_if<geometry::CircleRadiusConstraint>(constraint)) {
        const auto value = approximateReal(radius->radius, kernel);
        if (!value || *value <= 0.0)
            return std::nullopt;
        return NumericCircleRadiusConstraint{*value};
    }
    const geometry::GeometryValue* support = nullptr;
    if (const auto* tangent = std::get_if<geometry::CircleTangentConstraint>(constraint)) {
        const GeometryObject* object = geometrySession.find(tangent->object);
        if (!object || object->evaluation.status != GeometryEvaluationStatus::Defined
            || !object->evaluation.value)
            return std::nullopt;
        support = &*object->evaluation.value;
    }
    else if (const auto* tangentGeometry =
            std::get_if<geometry::CircleTangentGeometryConstraint>(constraint)) {
        support = &tangentGeometry->support;
    }
    return support ? numericSupportConstraint(*support, kernel) : std::nullopt;
}

[[nodiscard]] bool safeExactThreeConstraintSet(
    const std::array<ThreeConstraintOperand, 3>& constraints,
    const geometry::GeometrySession& geometrySession) {
    std::size_t points = 0;
    std::size_t lines = 0;
    std::size_t radii = 0;
    for (const auto& wrapped : constraints) {
        const auto* constraint = std::get_if<geometry::CircleThreeConstraint>(&wrapped);
        if (!constraint)
            return false;
        if (const auto* pointConstraint = std::get_if<geometry::CirclePointConstraint>(constraint)) {
            const GeometryObject* object = geometrySession.find(pointConstraint->point);
            const auto* point = object
                    && object->evaluation.status == GeometryEvaluationStatus::Defined
                    && object->evaluation.value
                ? std::get_if<geometry::ExactPoint2D>(&*object->evaluation.value) : nullptr;
            if (!point || !rationalPoint(*point))
                return false;
            ++points;
            continue;
        }
        if (const auto* radius = std::get_if<geometry::CircleRadiusConstraint>(constraint)) {
            const auto value = exactRationalValue(radius->radius);
            if (!value || value->isZero())
                return false;
            ++radii;
            continue;
        }
        const geometry::GeometryValue* support = nullptr;
        if (const auto* tangent = std::get_if<geometry::CircleTangentConstraint>(constraint)) {
            const GeometryObject* object = geometrySession.find(tangent->object);
            if (object && object->evaluation.status == GeometryEvaluationStatus::Defined
                && object->evaluation.value)
                support = &*object->evaluation.value;
        }
        else if (const auto* tangentGeometry =
                std::get_if<geometry::CircleTangentGeometryConstraint>(constraint)) {
            support = &tangentGeometry->support;
        }
        const auto* line = support ? std::get_if<geometry::ExactLine2D>(support) : nullptr;
        if (!line || !rationalLine(*line))
            return false;
        ++lines;
    }
    return points == 3 || lines == 3 || (lines == 2 && radii == 1);
}

[[nodiscard]] std::vector<geometry::GeometryValue> formulaGeometryIntersections(
    kernel::KernelSession& kernel,
    const geometry::GeometrySession& geometrySession,
    std::string_view formulaSource,
    std::string_view variableSource,
    GeometryObjectId geometryId,
    double xMinimum,
    double xMaximum,
    double yMinimum,
    double yMaximum) {
    const Expr variableExpression = kernel.parseExpression(variableSource);
    if (!variableExpression.isSymbol())
        throw ProtocolError{"Formula intersection variable must be a symbol"};
    const expression::Symbol variable = variableExpression.asSymbol();

    const GeometryObject* object = geometrySession.find(geometryId);
    if (!object || object->evaluation.status != GeometryEvaluationStatus::Defined
        || !object->evaluation.value)
        return {};

    const Expr formulaExpression = kernel.parseExpression(formulaSource);
    const auto polynomial = symbolic::toExpressionPolynomial(
        formulaExpression, variable, kernel.builtinRegistry(), kernel.mathRegistry(),
        kernel.angleSemantics(), {.maximumDegree = 64, .maximumTerms = 256});

    // y=f(x) がaffineなら，一般Solveへ戻さずexact lineへlowerし，
    // GeometrySessionのline-line / line-circle算法をそのまま使う。
    // Tangent commandで生成した巨大な代数係数を含む一次式でも，二次方程式を
    // generic solverへ展開しないため高速かつ接点（二重根）をexactに扱える。
    if (polynomial && polynomial->degree() <= 1) {
        const auto transientLine = affineFormulaLine(kernel, formulaSource, variableSource);
        if (!transientLine)
            return {};
        const geometry::GeometryQueryResult exact = geometrySession.intersections(
            geometry::GeometryValue{*transientLine}, *object->evaluation.value);
        if (exact.status != geometry::GeometryQueryStatus::Success)
            return {};

        std::vector<geometry::GeometryValue> result;
        result.reserve(exact.candidates.size());
        for (const geometry::GeometryValue& candidate : exact.candidates) {
            const auto* point = std::get_if<geometry::ExactPoint2D>(&candidate);
            if (!point)
                continue;
            const auto xApproximation = approximateReal(point->x, kernel);
            const auto yApproximation = approximateReal(point->y, kernel);
            if (xApproximation && yApproximation
                && inClosedRange(*xApproximation, xMinimum, xMaximum)
                && inClosedRange(*yApproximation, yMinimum, yMaximum))
                result.push_back(candidate);
        }
        return result;
    }

    // 非affineでもpolynomial Formulaなら，文字列solveへ戻さずrelation Exprを直接作る。
    // lineでは同次数，circleでは最大2倍の次数になるため，既存64次exact solverの
    // budget内だけを受ける。これでquadratic×line/circleも常にdirect polynomial pathになる。
    if (!polynomial)
        return {};

    const auto& builtins = kernel.builtinRegistry();
    const auto binary = [&](evaluation::BuiltinId id, Expr lhs, Expr rhs) {
        return Expr::call(builtins.symbol(id), {std::move(lhs), std::move(rhs)});
    };
    const auto add = [&](Expr lhs, Expr rhs) {
        return binary(evaluation::BuiltinId::Add, std::move(lhs), std::move(rhs));
    };
    const auto subtract = [&](Expr lhs, Expr rhs) {
        return binary(evaluation::BuiltinId::Subtract, std::move(lhs), std::move(rhs));
    };
    const auto multiply = [&](Expr lhs, Expr rhs) {
        return binary(evaluation::BuiltinId::Multiply, std::move(lhs), std::move(rhs));
    };
    const auto square = [&](Expr value) {
        return binary(evaluation::BuiltinId::Power, std::move(value), integerExpression(2));
    };

    Expr relation = integerExpression(0);
    if (const auto* line = std::get_if<geometry::ExactLine2D>(&*object->evaluation.value)) {
        if (polynomial->degree() > 64)
            return {};
        const Expr lhs = subtract(
            multiply(
                subtract(variableExpression, line->first.x),
                subtract(line->second.y, line->first.y)),
            multiply(
                subtract(formulaExpression, line->first.y),
                subtract(line->second.x, line->first.x)));
        relation = Expr::call(
            builtins.symbol(evaluation::BuiltinId::Equal),
            {lhs, integerExpression(0)});
    }
    else if (const auto* circle = std::get_if<geometry::ExactCircle2D>(&*object->evaluation.value)) {
        if (polynomial->degree() > 32)
            return {};
        const Expr lhs = add(
            square(subtract(variableExpression, circle->center.x)),
            square(subtract(formulaExpression, circle->center.y)));
        relation = Expr::call(
            builtins.symbol(evaluation::BuiltinId::Equal),
            {lhs, circle->radiusSquared});
    }
    else {
        return {};
    }

    const solver::SolutionSet solved = solver::solveUnivariatePolynomialRelation(
        relation, variable, builtins, kernel.mathRegistry(), kernel.angleSemantics());
    if (solved.kind() == solver::SolutionSetKind::Unresolved)
        return {};
    return solutionPointsInView(
        solved, formulaExpression, variable, kernel,
        xMinimum, xMaximum, yMinimum, yMaximum);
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

[[nodiscard]] ErrorDetails mutationError(
    GeometryMutationStatus status,
    GeometryObjectId objectId) {
    switch (status) {
    case GeometryMutationStatus::Success:
        break;
    case GeometryMutationStatus::DuplicateId:
        return {ErrorCategory::Geometry, "Geometry.DuplicateId",
            "Geometry object ID already exists", objectId};
    case GeometryMutationStatus::NotFound:
        return {ErrorCategory::Geometry, "Geometry.NotFound",
            "Geometry object was not found", objectId};
    case GeometryMutationStatus::NotFreePoint:
        return {ErrorCategory::Geometry, "Geometry.NotFreePoint",
            "Only a free point can be updated directly", objectId};
    case GeometryMutationStatus::WrongKind:
        return {ErrorCategory::Geometry, "Geometry.WrongKind",
            "Geometry object has the wrong construction kind for this update", objectId};
    case GeometryMutationStatus::MissingDependency:
        return {ErrorCategory::Geometry, "Geometry.MissingDependency",
            "Geometry construction references a missing object", objectId};
    case GeometryMutationStatus::InvalidScalar:
        return {ErrorCategory::Geometry, "Geometry.InvalidScalar",
            "Geometry scalar must be an exact provably-real expression", objectId};
    case GeometryMutationStatus::InvalidRadius:
        return {ErrorCategory::Geometry, "Geometry.InvalidRadius",
            "Circle radius must be provably positive", objectId};
    }
    return {ErrorCategory::Internal, "Geometry.UnknownMutationStatus",
        "Unknown geometry mutation status", objectId};
}

[[nodiscard]] ErrorDetails queryError(
    geometry::GeometryQueryStatus status,
    GeometryObjectId objectId = 0) {
    switch (status) {
    case geometry::GeometryQueryStatus::Success:
        break;
    case geometry::GeometryQueryStatus::NotFound:
        return {ErrorCategory::Geometry, "Geometry.NotFound",
            "Geometry query references a missing object", objectId};
    case geometry::GeometryQueryStatus::WrongKind:
        return {ErrorCategory::Geometry, "Geometry.UnsupportedQueryOperands",
            "Geometry query does not support this object combination", objectId};
    case geometry::GeometryQueryStatus::Degenerate:
        return {ErrorCategory::Geometry, "Geometry.DegenerateQuery",
            "Geometry query has infinitely many or degenerate solutions", objectId};
    case geometry::GeometryQueryStatus::Unresolved:
        return {ErrorCategory::Geometry, "Geometry.UnresolvedQuery",
            "Geometry query could not certify the exact solution set", objectId};
    }
    return {ErrorCategory::Internal, "Geometry.UnknownQueryStatus",
        "Unknown geometry query status", objectId};
}

} // namespace

GeometryService::GeometryService()
    : geometry_(
        kernel_.builtinRegistry(),
        kernel_.mathRegistry(),
        kernel_.angleSemantics()) {}

Frame GeometryService::mutate(
    std::uint64_t requestId,
    std::span<const std::uint8_t> payload) {
    GeometryObjectId objectId = 0;
    try {
        PayloadReader reader{payload};
        const auto operation = static_cast<GeometryOperation>(reader.readU8());
        GeometryMutationResult result;
        bool removal = false;

        switch (operation) {
        case GeometryOperation::Clear:
            reader.requireEnd();
            geometry_.clear();
            break;

        case GeometryOperation::AddFreePoint: {
            objectId = reader.readU64();
            const std::string x = reader.readString();
            const std::string y = reader.readString();
            reader.requireEnd();
            result = geometry_.addFreePoint(
                objectId,
                kernel_.parseExpression(x),
                kernel_.parseExpression(y));
            break;
        }

        case GeometryOperation::UpdateFreePoint: {
            objectId = reader.readU64();
            const std::string x = reader.readString();
            const std::string y = reader.readString();
            reader.requireEnd();
            result = geometry_.updateFreePoint(
                objectId,
                kernel_.parseExpression(x),
                kernel_.parseExpression(y));
            break;
        }

        case GeometryOperation::AddMidpoint: {
            objectId = reader.readU64();
            const GeometryObjectId first = reader.readU64();
            const GeometryObjectId second = reader.readU64();
            reader.requireEnd();
            result = geometry_.addMidpoint(objectId, first, second);
            break;
        }

        case GeometryOperation::AddSegment: {
            objectId = reader.readU64();
            const GeometryObjectId start = reader.readU64();
            const GeometryObjectId end = reader.readU64();
            reader.requireEnd();
            result = geometry_.addSegment(objectId, start, end);
            break;
        }

        case GeometryOperation::AddLine: {
            objectId = reader.readU64();
            const GeometryObjectId first = reader.readU64();
            const GeometryObjectId second = reader.readU64();
            reader.requireEnd();
            result = geometry_.addLine(objectId, first, second);
            break;
        }

        case GeometryOperation::AddCircleCenterRadius: {
            objectId = reader.readU64();
            const GeometryObjectId center = reader.readU64();
            const std::string radius = reader.readString();
            reader.requireEnd();
            result = geometry_.addCircleByCenterRadius(
                objectId,
                center,
                kernel_.parseExpression(radius));
            break;
        }

        case GeometryOperation::AddCircleCenterPoint: {
            objectId = reader.readU64();
            const GeometryObjectId center = reader.readU64();
            const GeometryObjectId point = reader.readU64();
            reader.requireEnd();
            result = geometry_.addCircleByCenterPoint(objectId, center, point);
            break;
        }

        case GeometryOperation::EraseCascade:
            objectId = reader.readU64();
            reader.requireEnd();
            result = geometry_.eraseCascade(objectId);
            removal = true;
            break;

        case GeometryOperation::UpdateMidpoint: {
            objectId = reader.readU64();
            const GeometryObjectId first = reader.readU64();
            const GeometryObjectId second = reader.readU64();
            reader.requireEnd();
            result = geometry_.updateMidpoint(objectId, first, second);
            break;
        }

        case GeometryOperation::UpdateSegment: {
            objectId = reader.readU64();
            const GeometryObjectId start = reader.readU64();
            const GeometryObjectId end = reader.readU64();
            reader.requireEnd();
            result = geometry_.updateSegment(objectId, start, end);
            break;
        }

        case GeometryOperation::UpdateLine: {
            objectId = reader.readU64();
            const GeometryObjectId first = reader.readU64();
            const GeometryObjectId second = reader.readU64();
            reader.requireEnd();
            result = geometry_.updateLine(objectId, first, second);
            break;
        }

        case GeometryOperation::UpdateCircleCenterRadius: {
            objectId = reader.readU64();
            const GeometryObjectId center = reader.readU64();
            const std::string radius = reader.readString();
            reader.requireEnd();
            result = geometry_.updateCircleByCenterRadius(
                objectId, center, kernel_.parseExpression(radius));
            break;
        }

        case GeometryOperation::UpdateCircleCenterPoint: {
            objectId = reader.readU64();
            const GeometryObjectId center = reader.readU64();
            const GeometryObjectId point = reader.readU64();
            reader.requireEnd();
            result = geometry_.updateCircleByCenterPoint(objectId, center, point);
            break;
        }

        case GeometryOperation::AddExplicitLine: {
            objectId = reader.readU64();
            const std::string x1 = reader.readString();
            const std::string y1 = reader.readString();
            const std::string x2 = reader.readString();
            const std::string y2 = reader.readString();
            reader.requireEnd();
            result = geometry_.addExplicitLine(
                objectId,
                geometry::ExactPoint2D{kernel_.parseExpression(x1), kernel_.parseExpression(y1)},
                geometry::ExactPoint2D{kernel_.parseExpression(x2), kernel_.parseExpression(y2)});
            break;
        }

        default:
            throw ProtocolError{"Unknown geometry mutation operation"};
        }

        if (operation != GeometryOperation::Clear && !result)
            return makeErrorFrame(requestId, mutationError(result.status, objectId));

        PayloadWriter writer;
        writer.writeU8(static_cast<std::uint8_t>(operation));

        if (removal) {
            writer.writeU32(static_cast<std::uint32_t>(result.changedObjectIds.size()));
            for (const GeometryObjectId removed : result.changedObjectIds)
                writer.writeU64(removed);
            writer.writeU32(0);
        }
        else {
            writer.writeU32(0);
            const auto& changed = result.changedObjectIds;
            writer.writeU32(static_cast<std::uint32_t>(changed.size()));
            for (const GeometryObjectId changedId : changed) {
                const GeometryObject* object = geometry_.find(changedId);
                if (!object)
                    throw ProtocolError{"Geometry mutation returned a missing changed object"};
                writeSnapshot(writer, *object, kernel_);
            }
        }

        return Frame{
            MessageType::GeometryMutationResult,
            0,
            requestId,
            std::move(writer).takeBytes()};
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
            ErrorCategory::Protocol,
            "InvalidGeometryMutation",
            exception.what(),
            objectId});
    }
    catch (const std::exception& exception) {
        return makeErrorFrame(requestId, ErrorDetails{
            ErrorCategory::Internal,
            "Geometry.UnhandledException",
            exception.what(),
            objectId});
    }
    catch (...) {
        return makeErrorFrame(requestId, ErrorDetails{
            ErrorCategory::Internal,
            "Geometry.UnknownException",
            "Unknown Engine geometry exception",
            objectId});
    }
}

Frame GeometryService::query(
    std::uint64_t requestId,
    std::span<const std::uint8_t> payload,
    const evaluation::EvaluationCancellationToken& cancellation) {
    GeometryObjectId firstId = 0;
    try {
        if (cancellation.cancellationRequested())
            return makeErrorFrame(requestId, {
                ErrorCategory::Cancelled, "Cancelled", "Geometry query was cancelled"});
        PayloadReader reader{payload};
        const auto operation = static_cast<GeometryQueryOperation>(reader.readU8());

        std::vector<geometry::GeometryValue> candidates;
        std::uint16_t responseFlags = 0;
        if (operation == GeometryQueryOperation::FormulaIntersection) {
            const std::string firstExpression = reader.readString();
            const std::string secondExpression = reader.readString();
            const std::string variable = reader.readString();
            const double xMinimum = reader.readF64();
            const double xMaximum = reader.readF64();
            const double yMinimum = reader.readF64();
            const double yMaximum = reader.readF64();
            reader.requireEnd();
            if (firstExpression.empty() || secondExpression.empty() || variable.empty())
                throw ProtocolError{"Formula intersection requires expressions and a variable"};
            if (!std::isfinite(xMinimum) || !std::isfinite(xMaximum)
                || !std::isfinite(yMinimum) || !std::isfinite(yMaximum)
                || !(xMinimum < xMaximum) || !(yMinimum < yMaximum))
                throw ProtocolError{"Formula intersection requires finite increasing x/y ranges"};
            candidates = formulaIntersections(
                kernel_, firstExpression, secondExpression, variable,
                xMinimum, xMaximum, yMinimum, yMaximum);
        }
        else if (operation == GeometryQueryOperation::FormulaGeometryIntersection) {
            const std::string formulaExpression = reader.readString();
            const std::string variable = reader.readString();
            firstId = reader.readU64();
            const double xMinimum = reader.readF64();
            const double xMaximum = reader.readF64();
            const double yMinimum = reader.readF64();
            const double yMaximum = reader.readF64();
            reader.requireEnd();
            if (formulaExpression.empty() || variable.empty())
                throw ProtocolError{"Formula/geometry intersection requires an expression and a variable"};
            if (!std::isfinite(xMinimum) || !std::isfinite(xMaximum)
                || !std::isfinite(yMinimum) || !std::isfinite(yMaximum)
                || !(xMinimum < xMaximum) || !(yMinimum < yMaximum))
                throw ProtocolError{"Formula/geometry intersection requires finite increasing x/y ranges"};
            candidates = formulaGeometryIntersections(
                kernel_, geometry_, formulaExpression, variable, firstId,
                xMinimum, xMaximum, yMinimum, yMaximum);
        }
        else if (operation == GeometryQueryOperation::LinearFunctionConstruction) {
            std::array<LinearFunctionConstraint, 2> constraints{
                LinearPointConstraint{{integerExpression(0), integerExpression(0)}},
                LinearPointConstraint{{integerExpression(0), integerExpression(0)}}};

            const auto readDirectionSupport = [&]() -> LinearDirectionSupport {
                const auto supportKind = static_cast<LineSupportKind>(reader.readU8());
                if (supportKind == LineSupportKind::XAxis)
                    return LinearDirectionSupport{false, integerExpression(0)};
                if (supportKind == LineSupportKind::YAxis)
                    return LinearDirectionSupport{true, integerExpression(0)};

                if (supportKind == LineSupportKind::GeometryObject) {
                    const GeometryObjectId objectId = reader.readU64();
                    const GeometryObject* object = geometry_.find(objectId);
                    if (!object || object->evaluation.status != GeometryEvaluationStatus::Defined
                        || !object->evaluation.value)
                        throw ProtocolError{"Direction support is not defined"};
                    const auto* line = std::get_if<geometry::ExactLine2D>(&*object->evaluation.value);
                    if (!line)
                        throw ProtocolError{"Parallel/perpendicular support must be a Line"};
                    return lineDirection(*line, kernel_.builtinRegistry());
                }

                if (supportKind == LineSupportKind::Formula) {
                    const std::string formulaSource = reader.readString();
                    const std::string variableSource = reader.readString();
                    const auto line = affineFormulaLine(kernel_, formulaSource, variableSource);
                    if (!line)
                        throw ProtocolError{"Parallel/perpendicular Formula must be affine"};
                    return lineDirection(*line, kernel_.builtinRegistry());
                }
                throw ProtocolError{"Unknown line direction support kind"};
            };

            const auto readTangentSupport = [&]() -> LinearFunctionConstraint {
                const auto supportKind = static_cast<LineSupportKind>(reader.readU8());
                if (supportKind == LineSupportKind::GeometryObject) {
                    const GeometryObjectId objectId = reader.readU64();
                    const GeometryObject* object = geometry_.find(objectId);
                    if (!object || object->evaluation.status != GeometryEvaluationStatus::Defined
                        || !object->evaluation.value)
                        throw ProtocolError{"Tangent support is not defined"};
                    const auto* circle = std::get_if<geometry::ExactCircle2D>(&*object->evaluation.value);
                    if (!circle)
                        throw ProtocolError{"Tangent geometry support must be a Circle"};
                    return LinearCircleTangentConstraint{*circle};
                }

                if (supportKind == LineSupportKind::Formula) {
                    const std::string formulaSource = reader.readString();
                    const std::string variableSource = reader.readString();
                    const Expr variableExpression = kernel_.parseExpression(variableSource);
                    if (!variableExpression.isSymbol())
                        throw ProtocolError{"Formula tangent variable must be a symbol"};
                    const expression::Symbol variable = variableExpression.asSymbol();
                    const Expr formulaExpression = kernel_.parseExpression(formulaSource);
                    const Expr derivative = symbolic::differentiateExpression(
                        formulaExpression, variable,
                        kernel_.builtinRegistry(), kernel_.mathRegistry(), kernel_.angleSemantics());
                    return LinearFormulaTangentConstraint{
                        formulaExpression, variable, derivative};
                }

                // x/y-axisに「接する直線」は線同士の一致という退化概念になるため，
                // 軸primitiveは平行/直角とCircleの接線拘束だけに限定する。
                if (supportKind == LineSupportKind::XAxis || supportKind == LineSupportKind::YAxis)
                    throw ProtocolError{"Axes are direction references, not tangent targets"};
                throw ProtocolError{"Unknown tangent support kind"};
            };

            for (std::size_t index = 0; index < constraints.size(); ++index) {
                const auto constraintKind =
                    static_cast<LinearFunctionConstraintKind>(reader.readU8());
                switch (constraintKind) {
                case LinearFunctionConstraintKind::Point: {
                    const GeometryObjectId pointId = reader.readU64();
                    if (index == 0)
                        firstId = pointId;
                    const GeometryObject* object = geometry_.find(pointId);
                    if (!object || object->evaluation.status != GeometryEvaluationStatus::Defined
                        || !object->evaluation.value)
                        throw ProtocolError{"Point constraint is not defined"};
                    const auto* point = std::get_if<geometry::ExactPoint2D>(&*object->evaluation.value);
                    if (!point)
                        throw ProtocolError{"Point constraint requires a Point object"};
                    constraints[index] = LinearPointConstraint{*point};
                    break;
                }
                case LinearFunctionConstraintKind::Parallel:
                    constraints[index] = LinearParallelConstraint{readDirectionSupport()};
                    break;
                case LinearFunctionConstraintKind::Perpendicular:
                    constraints[index] = LinearPerpendicularConstraint{readDirectionSupport()};
                    break;
                case LinearFunctionConstraintKind::Tangent:
                    constraints[index] = readTangentSupport();
                    break;
                default:
                    throw ProtocolError{"Unknown linear-function constraint kind"};
                }
            }

            const double xMinimum = reader.readF64();
            const double xMaximum = reader.readF64();
            const double yMinimum = reader.readF64();
            const double yMaximum = reader.readF64();
            reader.requireEnd();
            if (!std::isfinite(xMinimum) || !std::isfinite(xMaximum)
                || !std::isfinite(yMinimum) || !std::isfinite(yMaximum)
                || !(xMinimum < xMaximum) || !(yMinimum < yMaximum))
                throw ProtocolError{"Linear-function construction requires finite increasing x/y ranges"};

            const LinearFunctionSolveResult solved = solveLinearFunctionConstraints(
                constraints, kernel_, requestId, xMinimum, xMaximum);
            candidates = solved.candidates;
            if (solved.degenerateFamilies)
                responseFlags |= 0x0004;
            if (solved.incomplete)
                responseFlags |= 0x0008;
        }
        else if (operation == GeometryQueryOperation::CircleThreeConstraints) {
            std::array<ThreeConstraintOperand, 3> constraints{
                geometry::CircleThreeConstraint{geometry::CircleRadiusConstraint{integerExpression(1)}},
                geometry::CircleThreeConstraint{geometry::CircleRadiusConstraint{integerExpression(1)}},
                geometry::CircleThreeConstraint{geometry::CircleRadiusConstraint{integerExpression(1)}}};
            for (std::size_t index = 0; index < constraints.size(); ++index) {
                const std::uint8_t kind = reader.readU8();
                switch (kind) {
                case 0:
                    constraints[index] = geometry::CircleThreeConstraint{
                        geometry::CirclePointConstraint{reader.readU64()}};
                    break;
                case 1:
                    constraints[index] = geometry::CircleThreeConstraint{
                        geometry::CircleTangentConstraint{reader.readU64()}};
                    break;
                case 2:
                    constraints[index] = geometry::CircleThreeConstraint{
                        geometry::CircleRadiusConstraint{kernel_.parseExpression(reader.readString())}};
                    break;
                case 3: {
                    const std::string formulaSource = reader.readString();
                    const std::string variableSource = reader.readString();
                    if (const auto line = affineFormulaLine(kernel_, formulaSource, variableSource)) {
                        constraints[index] = geometry::CircleThreeConstraint{
                            geometry::CircleTangentGeometryConstraint{geometry::GeometryValue{*line}}};
                        break;
                    }

                    const Expr variableExpression = kernel_.parseExpression(variableSource);
                    if (!variableExpression.isSymbol()) {
                        return makeErrorFrame(requestId, {
                            ErrorCategory::Geometry,
                            "Geometry.UnsupportedTangentFormula",
                            "Formula tangent variable must be a symbol",
                            0});
                    }
                    const Expr formulaExpression = kernel_.parseExpression(formulaSource);
                    auto compiled = plot::compilePlotProgram(
                        formulaExpression,
                        variableExpression.asSymbol(),
                        kernel_.builtinRegistry(),
                        kernel_.mathRegistry());
                    if (!compiled || !compiled.program) {
                        return makeErrorFrame(requestId, {
                            ErrorCategory::Geometry,
                            "Geometry.UnsupportedTangentFormula",
                            "Formula tangent must be evaluable by the real Plot program",
                            0});
                    }
                    constraints[index] = CompiledTangentFormula{std::move(*compiled.program)};
                    break;
                }
                case 4: {
                    geometry::ExactLine2D line{
                        {kernel_.parseExpression(reader.readString()), kernel_.parseExpression(reader.readString())},
                        {kernel_.parseExpression(reader.readString()), kernel_.parseExpression(reader.readString())}};
                    constraints[index] = geometry::CircleThreeConstraint{
                        geometry::CircleTangentGeometryConstraint{geometry::GeometryValue{std::move(line)}}};
                    break;
                }
                default:
                    throw ProtocolError{"Unknown three-constraint circle operand kind"};
                }
            }
            const CircleConstraintSearchBounds searchBounds{
                reader.readF64(), reader.readF64(), reader.readF64(), reader.readF64()};
            reader.requireEnd();
            if (!std::isfinite(searchBounds.xMinimum)
                || !std::isfinite(searchBounds.xMaximum)
                || !std::isfinite(searchBounds.yMinimum)
                || !std::isfinite(searchBounds.yMaximum)
                || !(searchBounds.xMinimum < searchBounds.xMaximum)
                || !(searchBounds.yMinimum < searchBounds.yMaximum))
                throw ProtocolError{"Circle search range must be finite and increasing"};
            std::vector<NumericCircleConstraint> numericConstraints;
            numericConstraints.reserve(constraints.size());
            for (const ThreeConstraintOperand& constraint : constraints) {
                auto lowered = numericConstraint(constraint, geometry_, kernel_);
                if (!lowered) {
                    return makeErrorFrame(requestId, {
                        ErrorCategory::Geometry,
                        "Geometry.UnresolvedConstraint",
                        "A circle constraint could not be evaluated as finite real geometry",
                        0});
                }
                numericConstraints.push_back(std::move(*lowered));
            }
            NumericCircleSolveOptions options;
            options.cancellation = &cancellation;
            const NumericCircleSolveResult numeric = solveNumericCircleConstraints(
                numericConstraints, searchBounds, options);
            if (numeric.status == NumericCircleSolveStatus::Cancelled) {
                return makeErrorFrame(requestId, {
                    ErrorCategory::Cancelled, "Cancelled",
                    "Circle constraint search was cancelled", 0});
            }
            if (numeric.status == NumericCircleSolveStatus::InvalidInput) {
                return makeErrorFrame(requestId, {
                    ErrorCategory::Geometry,
                    "Geometry.InvalidCircleConstraints",
                    "Circle constraint set is invalid or contains more than one Radius",
                    0});
            }

            bool materializeNumeric = true;
            const bool numericInfinite =
                numeric.solutionSet == NumericCircleSolutionSetKind::Infinite
                || numeric.degenerateFamilies;
            if (!numericInfinite && safeExactThreeConstraintSet(constraints, geometry_)) {
                std::array<geometry::CircleThreeConstraint, 3> geometryConstraints{
                    geometry::CircleRadiusConstraint{integerExpression(1)},
                    geometry::CircleRadiusConstraint{integerExpression(1)},
                    geometry::CircleRadiusConstraint{integerExpression(1)}};
                for (std::size_t index = 0; index < constraints.size(); ++index) {
                    const auto* constraint = std::get_if<geometry::CircleThreeConstraint>(&constraints[index]);
                    if (!constraint)
                        throw ProtocolError{"Unexpected exact circle constraint dispatch state"};
                    geometryConstraints[index] = *constraint;
                }
                const geometry::GeometryQueryResult exact =
                    geometry_.circlesFromThreeConstraints(geometryConstraints);
                if (exact.status == geometry::GeometryQueryStatus::Success) {
                    candidates = exact.candidates;
                    materializeNumeric = false;
                }
                else if (exact.status == geometry::GeometryQueryStatus::Degenerate) {
                    // The exact rank check is authoritative if a rounded numeric
                    // preflight happened to miss an exact dependence.
                    responseFlags |= 0x0001 | 0x0002 | 0x0004;
                    materializeNumeric = false;
                }
            }
            if (materializeNumeric) {
                responseFlags |= 0x0001;
                if (!numeric.complete)
                    responseFlags |= 0x0002;
                if (numeric.degenerateFamilies)
                    responseFlags |= 0x0004;
                candidates.reserve(numeric.candidates.size());
                for (const NumericCircleCandidate& candidate : numeric.candidates) {
                    const Expr centerX = finiteDoubleExpression(candidate.centerX, kernel_);
                    const Expr centerY = finiteDoubleExpression(candidate.centerY, kernel_);
                    const Expr radiusSquared = finiteDoubleExpression(
                        candidate.radius * candidate.radius, kernel_);
                    candidates.emplace_back(geometry::ExactCircle2D{
                        {centerX, centerY}, radiusSquared});
                }
            }
        }
        else {
            firstId = reader.readU64();
            const GeometryObjectId secondId = reader.readU64();
            reader.requireEnd();

            geometry::GeometryQueryResult result;
            switch (operation) {
            case GeometryQueryOperation::Intersection:
                result = geometry_.intersections(firstId, secondId);
                break;
            case GeometryQueryOperation::TangentThroughPoint:
                result = geometry_.tangentsThroughPoint(firstId, secondId);
                break;
            case GeometryQueryOperation::FormulaIntersection:
            case GeometryQueryOperation::FormulaGeometryIntersection:
            case GeometryQueryOperation::CircleThreeConstraints:
            case GeometryQueryOperation::LinearFunctionConstruction:
                throw ProtocolError{"Invalid specialized geometry query payload"};
            default:
                throw ProtocolError{"Unknown geometry query operation"};
            }

            if (!result)
                return makeErrorFrame(requestId, queryError(result.status, firstId));
            candidates = std::move(result.candidates);
        }

        PayloadWriter writer;
        writer.writeU8(static_cast<std::uint8_t>(operation));
        writer.writeU32(static_cast<std::uint32_t>(candidates.size()));
        for (const auto& candidate : candidates)
            writeGeometryValue(writer, candidate, kernel_);

        return Frame{
            MessageType::GeometryQueryResult,
            responseFlags,
            requestId,
            std::move(writer).takeBytes()};
    }
    catch (const error::CalcError& exception) {
        return makeErrorFrame(requestId, ErrorDetails{
            calcErrorCategory(exception.type()),
            std::string{error::calcErrorTypeName(exception.type())},
            exception.what(),
            firstId,
            wireSpan(exception.span())});
    }
    catch (const ProtocolError& exception) {
        return makeErrorFrame(requestId, ErrorDetails{
            ErrorCategory::Protocol,
            "InvalidGeometryQuery",
            exception.what(),
            firstId});
    }
    catch (const std::exception& exception) {
        return makeErrorFrame(requestId, ErrorDetails{
            ErrorCategory::Internal,
            "Geometry.QueryUnhandledException",
            exception.what(),
            firstId});
    }
    catch (...) {
        return makeErrorFrame(requestId, ErrorDetails{
            ErrorCategory::Internal,
            "Geometry.QueryUnknownException",
            "Unknown Engine geometry query exception",
            firstId});
    }
}


std::optional<GeometryRenderSnapshot> GeometryService::renderSnapshot(
    std::uint64_t objectId) const {
    const auto* object = geometry_.find(objectId);
    if (!object || object->evaluation.status != geometry::GeometryEvaluationStatus::Defined
        || !object->evaluation.value)
        return std::nullopt;

    const auto approximatePoint = [&](const geometry::ExactPoint2D& point)
        -> std::optional<GeometryRenderPoint> {
        const auto x = approximateReal(point.x, kernel_);
        const auto y = approximateReal(point.y, kernel_);
        if (!x || !y || !std::isfinite(*x) || !std::isfinite(*y))
            return std::nullopt;
        return GeometryRenderPoint{*x, *y};
    };

    const auto& value = *object->evaluation.value;
    if (const auto* point = std::get_if<geometry::ExactPoint2D>(&value)) {
        const auto p = approximatePoint(*point);
        if (!p)
            return std::nullopt;
        return GeometryRenderSnapshot{objectId, *p};
    }
    if (const auto* segment = std::get_if<geometry::ExactSegment2D>(&value)) {
        const auto start = approximatePoint(segment->start);
        const auto end = approximatePoint(segment->end);
        if (!start || !end)
            return std::nullopt;
        return GeometryRenderSnapshot{objectId, GeometryRenderSegment{*start, *end}};
    }
    if (const auto* line = std::get_if<geometry::ExactLine2D>(&value)) {
        const auto first = approximatePoint(line->first);
        const auto second = approximatePoint(line->second);
        if (!first || !second)
            return std::nullopt;
        return GeometryRenderSnapshot{objectId, GeometryRenderLine{*first, *second}};
    }
    if (const auto* circle = std::get_if<geometry::ExactCircle2D>(&value)) {
        const auto center = approximatePoint(circle->center);
        const auto radiusSquared = approximateReal(circle->radiusSquared, kernel_);
        if (!center || !radiusSquared || !std::isfinite(*radiusSquared) || *radiusSquared < 0.0)
            return std::nullopt;
        const double radius = std::sqrt(*radiusSquared);
        if (!std::isfinite(radius))
            return std::nullopt;
        return GeometryRenderSnapshot{objectId, GeometryRenderCircle{*center, radius}};
    }
    return std::nullopt;
}

} // namespace mmcal::engine
