#include "geometry_service.hpp"

#include "circle_constraint_solver.hpp"

#include "approximation/certified_evaluator.hpp"
#include "error/error_message.hpp"
#include "formatting/expr_formatter.hpp"
#include "symbolic/polynomial.hpp"
#include "symbolic/algebraic_expression.hpp"
#include "symbolic/differentiation.hpp"
#include "symbolic/limit.hpp"
#include "symbolic/substitution.hpp"
#include "mathematics/value_facts.hpp"
#include "solver/solution_set.hpp"
#include "solver/polynomial_solver.hpp"
#include "solver/transcendental_solver.hpp"
#include "solver/solver_support.hpp"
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
    LinearFunctionConstruction = 5,
    CircleCenterTangent = 6,
    ExplicitLineIntersection = 7,
    FormulaMaximum = 8,
    FormulaMinimum = 9,
    FormulaIsolated = 10,
    FormulaHole = 11,
    FormulaVerticalAsymptote = 12,
    FormulaExtremum = 13,
    FormulaPointAtX = 14,
    FormulaDiscontinuity = 15,
    FormulaAsymptote = 16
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
    Circle = 4,
    CircleWithRadius = 5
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
        writer.writeU8(static_cast<std::uint8_t>(
            circle->positiveRadius ? WireGeometryValueKind::CircleWithRadius
                                   : WireGeometryValueKind::Circle));
        writePoint(writer, circle->center, kernel);
        writeScalar(writer, circle->radiusSquared, kernel);
        if (circle->positiveRadius)
            writeScalar(writer, *circle->positiveRadius, kernel);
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
        writer.writeU8(static_cast<std::uint8_t>(
            circle->positiveRadius ? WireGeometryValueKind::CircleWithRadius
                                   : WireGeometryValueKind::Circle));
        writePoint(writer, circle->center, kernel);
        writeScalar(writer, circle->radiusSquared, kernel);
        if (circle->positiveRadius)
            writeScalar(writer, *circle->positiveRadius, kernel);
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

[[nodiscard]] std::optional<bool> positiveFixedRadius(
    const Expr& radius, const kernel::KernelSession& kernel) {
    if (const auto rational = exactRationalValue(radius))
        return rational->numerator().isPositive();
    const auto& builtins = kernel.builtinRegistry();
    const auto& mathematics = kernel.mathRegistry();
    const mathematics::ValueFacts facts = mathematics::inferValueFacts(
        radius, builtins, mathematics);
    switch (facts.sign) {
    case mathematics::RealSign::Positive: return true;
    case mathematics::RealSign::Negative:
    case mathematics::RealSign::Zero: return false;
    default: break;
    }
    if (auto algebraic = symbolic::exactAlgebraicValue(radius, builtins, mathematics)) {
        const auto zero = symbolic::AlgebraicNumber::fromRational(
            numeric::Rational{numeric::BigInt{0}});
        const auto order = zero ? algebraic->exactRealCompare(*zero) : std::nullopt;
        if (order)
            return *order == symbolic::AlgebraicOrder::Greater;
    }
    // 非代数的な半径でもcertified enclosureが0から分離できれば符号は確定する。
    // 近似値の丸めだけでは判定せず，境界が0に触れた場合は未解決とする。
    try {
        approximation::CertifiedEvaluator evaluator{
            builtins, mathematics, kernel.angleSemantics()};
        const auto enclosed = evaluator.enclose(radius, 128);
        if (enclosed && enclosed->isReal()) {
            const auto& interval = enclosed->asReal();
            if (interval.lower().isPositive()) return true;
            if (interval.upper().isNegative() || interval.upper().isZero()) return false;
        }
    }
    catch (...) {
        // 数値包囲が構成できなければqueryの未解決入力として上位へ返す。
    }
    return std::nullopt;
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

// PlotAnalysisは証明された段差の境界で連続区間へ分割済みである。端点の極限を取る前に，
// 各区間の内部で段差式を評価する。境界自体を代入すると，零でのfloor[x]が左右とも零になってしまう。
[[nodiscard]] std::optional<Expr> freezeStepsOnInterval(
    const Expr& expression, const expression::Symbol& variable,
    const Expr& interior, kernel::KernelSession& kernel) {
    if (!expression.isCall())
        return expression;
    const auto* definition = kernel.builtinRegistry().find(expression.asCall().head);
    if (definition && (definition->id == evaluation::BuiltinId::Floor
            || definition->id == evaluation::BuiltinId::Ceil
            || definition->id == evaluation::BuiltinId::Sign
            || definition->id == evaluation::BuiltinId::Trunc
            || definition->id == evaluation::BuiltinId::Round
            || definition->id == evaluation::BuiltinId::Frac)) {
        Expr evaluated = kernel.evaluate(formatting::formatExpr(
            symbolic::substituteSymbol(expression, variable, interior)));
        if (!approximateReal(evaluated, kernel))
            return std::nullopt;
        return evaluated;
    }
    std::vector<Expr> arguments;
    arguments.reserve(expression.asCall().arguments.size());
    for (const auto& argument : expression.asCall().arguments) {
        auto frozen = freezeStepsOnInterval(argument, variable, interior, kernel);
        if (!frozen)
            return std::nullopt;
        arguments.push_back(std::move(*frozen));
    }
    return Expr::rebuildCall(expression.asCall(), std::move(arguments));
}

[[nodiscard]] Expr exactSquare(Expr value, const evaluation::BuiltinRegistry& builtins) {
    if (const auto rational = exactRationalValue(value))
        return exactRationalExpression(*rational * *rational);
    return Expr::call(
        builtins.symbol(evaluation::BuiltinId::Power),
        {std::move(value), integerExpression(2)});
}

struct PolynomialExponentialFormula final {
    Expr polynomialFactor;
    Expr exponent;
};

[[nodiscard]] bool builtinCallIs(
    const Expr& expression,
    const evaluation::BuiltinRegistry& builtins,
    evaluation::BuiltinId id) {
    if (!expression.isCall())
        return false;
    const auto* definition = builtins.find(expression.asCall().head);
    return definition && definition->id == id;
}

// P(x) exp[Q(x)] は実軸上で exp[Q(x)] != 0 なので，y=0上の点を通る接線条件
//   f(t) + f'(t)(px-t) = 0
// から指数因子を厳密に除去し，
//   P(t) + (P'(t)+P(t)Q'(t))(px-t) = 0
// という多項式だけを解ける。一般solveへ巨大な積和式を渡さないためのfast path。
[[nodiscard]] std::optional<PolynomialExponentialFormula> recognizePolynomialExponentialFormula(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    Expr polynomialFactor = integerExpression(1);
    std::optional<Expr> exponent;

    const auto consumeFactor = [&](const Expr& factor) -> bool {
        if (builtinCallIs(factor, builtins, evaluation::BuiltinId::Exp)
            && factor.asCall().arguments.size() == 1) {
            if (exponent)
                return false;
            exponent = factor.asCall().arguments.front();
            return true;
        }
        polynomialFactor = exactMultiply(std::move(polynomialFactor), factor, builtins);
        return true;
    };

    if (builtinCallIs(expression, builtins, evaluation::BuiltinId::Multiply)) {
        for (const Expr& factor : expression.asCall().arguments)
            if (!consumeFactor(factor))
                return std::nullopt;
    }
    else if (!consumeFactor(expression)) {
        return std::nullopt;
    }

    if (!exponent)
        return std::nullopt;

    const symbolic::PolynomialConversionOptions budget{
        .maximumDegree = 64, .maximumTerms = 512};
    const auto polynomial = symbolic::toExpressionPolynomial(
        polynomialFactor, variable, builtins, mathematics, angles, budget);
    const auto exponentPolynomial = symbolic::toExpressionPolynomial(
        *exponent, variable, builtins, mathematics, angles, budget);
    if (!polynomial || !exponentPolynomial)
        return std::nullopt;

    return PolynomialExponentialFormula{
        std::move(polynomialFactor), std::move(*exponent)};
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
        if (point->x == x)
            return;
        if (existingX
            && std::abs(*existingX - *xApproximation)
                <= 1e-11 * std::max(1.0, std::abs(*xApproximation))
            && solver::certifiedConstantOrder(point->x, x, kernel.builtinRegistry(),
                kernel.mathRegistry(), kernel.angleSemantics()) == solver::CertifiedOrder::Equal)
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
        if (point->x == x)
            return;
        if (existingX
            && std::abs(*existingX - *xApproximation)
                <= 1e-11 * std::max(1.0, std::abs(*xApproximation))
            && solver::certifiedConstantOrder(point->x, x, kernel.builtinRegistry(),
                kernel.mathRegistry(), kernel.angleSemantics()) == solver::CertifiedOrder::Equal)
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
    double yMaximum,
    bool* incomplete = nullptr) {
    if (solutions.kind() != solver::SolutionSetKind::Finite || !solutions.conditions().empty())
        return {};

    constexpr std::int64_t maximumFamilyCandidates = 4096;
    std::vector<geometry::GeometryValue> result;

    for (const solver::SolutionBranch& branch : solutions.branches()) {
        if (!branch.unconditional()) {
            if (incomplete) *incomplete = true;
            continue;
        }
        const solver::SolutionBinding* binding = findBinding(branch, variable);
        if (!binding) {
            if (incomplete) *incomplete = true;
            continue;
        }

        if (branch.freeVariables.empty()) {
            appendVisiblePoint(
                result, binding->value, yExpression, variable, kernel,
                xMinimum, xMaximum, yMinimum, yMaximum);
            continue;
        }

        if (branch.freeVariables.size() != 1
            || branch.freeVariables.front().domain != mathematics::NumericDomain::Integer) {
            if (incomplete) *incomplete = true;
            continue;
        }

        const solver::SolverVariable& parameter = branch.freeVariables.front();
        const auto affine = symbolic::toExpressionPolynomial(
            binding->value, parameter.symbol,
            kernel.builtinRegistry(), kernel.mathRegistry(), kernel.angleSemantics());
        if (!affine || affine->degree() > 1) {
            if (incomplete) *incomplete = true;
            continue;
        }

        const Expr offset = affine->coefficient(0);
        const Expr slope = affine->degree() == 0
            ? integerExpression(0)
            : affine->coefficient(1);
        const auto offsetApproximation = approximateReal(offset, kernel);
        const auto slopeApproximation = approximateReal(slope, kernel);
        if (!offsetApproximation || !slopeApproximation) {
            if (incomplete) *incomplete = true;
            continue;
        }

        if (solver::certifiedConstantOrder(slope, integerExpression(0), kernel.builtinRegistry(),
                kernel.mathRegistry(), kernel.angleSemantics()) == solver::CertifiedOrder::Equal) {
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
            || upper > static_cast<double>(std::numeric_limits<std::int64_t>::max() / 2)) {
            if (incomplete) *incomplete = true;
            continue;
        }

        // viewport境界がbinary64なので端の丸めだけを吸収する。候補自体は必ず
        // exact kを代入してからcertified approximationでrangeへ再検査する。
        const std::int64_t first = static_cast<std::int64_t>(std::ceil(lower)) - 2;
        const std::int64_t last = static_cast<std::int64_t>(std::floor(upper)) + 2;
        if (last < first || last - first + 1 > maximumFamilyCandidates) {
            if (incomplete) *incomplete = true;
            continue;
        }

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
    double yMaximum,
    bool* incomplete = nullptr) {
    if (!solved.isSolutionSet())
        return {};
    return solutionPointsInView(
        solved.asSolutionSet(), yExpression, variable, kernel,
        xMinimum, xMaximum, yMinimum, yMaximum, incomplete);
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

// 対話的な問合せでは一般solveの予算を狭め，未対応・予算超過なら数値経路へ戻す。
// 例外が起きても次の要求へこの局所上限を持ち越さない。
class FormulaEvaluationLimits final {
public:
    explicit FormulaEvaluationLimits(kernel::KernelSession& kernel)
        : kernel_(kernel), previous_(kernel.evaluationLimits()) {
        auto limits = previous_;
        limits.maxEvaluationSteps = std::min(limits.maxEvaluationSteps, std::size_t{200'000});
        limits.maxGeneratedNodes = std::min(limits.maxGeneratedNodes, std::size_t{100'000});
        limits.maxSimplificationCandidates = std::min(limits.maxSimplificationCandidates, std::size_t{20'000});
        limits.maxSolverBranches = std::min(limits.maxSolverBranches, std::size_t{2'000});
        limits.maxCertifiedRefinements = std::min(limits.maxCertifiedRefinements, std::size_t{5'000});
        limits.maxAlgebraicDegree = std::min(limits.maxAlgebraicDegree, std::size_t{16});
        limits.maxAlgebraicRefinements = std::min(limits.maxAlgebraicRefinements, std::size_t{4'000});
        kernel_.setEvaluationLimits(limits);
    }
    ~FormulaEvaluationLimits() { kernel_.setEvaluationLimits(previous_); }
    FormulaEvaluationLimits(const FormulaEvaluationLimits&) = delete;
    FormulaEvaluationLimits& operator=(const FormulaEvaluationLimits&) = delete;
private:
    kernel::KernelSession& kernel_;
    evaluation::EvaluationLimits previous_;
};

[[nodiscard]] std::optional<Expr> solveFormulaRelation(
    kernel::KernelSession& kernel, const Expr& relation,
    const expression::Symbol& variable,
    const evaluation::EvaluationCancellationToken* cancellation) {
    if (solver::expressionNodeCount(relation, 256) > 256)
        return std::nullopt;
    FormulaEvaluationLimits limits{kernel};
    try {
        const std::string source = "solve[" + formatting::formatExpr(relation) + ","
            + formatting::formatExpr(Expr{variable}) + ",Real]";
        Expr result = cancellation ? kernel.evaluate(source, *cancellation) : kernel.evaluate(source);
        if (result.isSolutionSet())
            return result;
    }
    catch (...) {
        // 条件付き解や証明予算の停止を，解なしと解釈しない。
    }
    return std::nullopt;
}

[[nodiscard]] bool enumerableFormulaSolutions(const Expr& solved) {
    if (!solved.isSolutionSet() || !solved.asSolutionSet().conditions().empty())
        return false;
    const auto& solutions = solved.asSolutionSet();
    if (solutions.kind() == solver::SolutionSetKind::Empty)
        return true;
    return solutions.kind() == solver::SolutionSetKind::Finite
        && std::all_of(solutions.branches().begin(), solutions.branches().end(), [](const auto& branch) {
            return branch.unconditional() && (branch.freeVariables.empty()
                || (branch.freeVariables.size() == 1
                    && branch.freeVariables.front().domain == mathematics::NumericDomain::Integer));
        });
}

// 分子方程式は候補生成だけに使う。後で元の導函数へ代入し，消えた分母を再検査する。
struct FormulaFraction final { Expr numerator; Expr denominator; };

[[nodiscard]] FormulaFraction formulaFraction(
    const Expr& expression, const evaluation::BuiltinRegistry& builtins) {
    const auto one = integerExpression(1);
    if (!expression.isCall())
        return {expression, one};
    const auto& arguments = expression.asCall().arguments;
    if (builtinCallIs(expression, builtins, evaluation::BuiltinId::Negate) && arguments.size() == 1) {
        auto fraction = formulaFraction(arguments.front(), builtins);
        fraction.numerator = exactNegate(std::move(fraction.numerator), builtins);
        return fraction;
    }
    const bool add = builtinCallIs(expression, builtins, evaluation::BuiltinId::Add);
    const bool subtract = builtinCallIs(expression, builtins, evaluation::BuiltinId::Subtract);
    const bool multiply = builtinCallIs(expression, builtins, evaluation::BuiltinId::Multiply);
    const bool divide = builtinCallIs(expression, builtins, evaluation::BuiltinId::Divide);
    if ((add || subtract || multiply || divide) && !arguments.empty()) {
        auto fraction = formulaFraction(arguments.front(), builtins);
        for (std::size_t i = 1; i < arguments.size(); ++i) {
            auto next = formulaFraction(arguments[i], builtins);
            if (multiply) {
                fraction.numerator = exactMultiply(fraction.numerator, next.numerator, builtins);
                fraction.denominator = exactMultiply(fraction.denominator, next.denominator, builtins);
            }
            else if (divide) {
                fraction.numerator = exactMultiply(fraction.numerator, next.denominator, builtins);
                fraction.denominator = exactMultiply(fraction.denominator, next.numerator, builtins);
            }
            else {
                const auto left = exactMultiply(fraction.numerator, next.denominator, builtins);
                const auto right = exactMultiply(next.numerator, fraction.denominator, builtins);
                fraction.numerator = subtract ? exactSubtract(left, right, builtins) : exactAdd(left, right, builtins);
                fraction.denominator = exactMultiply(fraction.denominator, next.denominator, builtins);
            }
        }
        return fraction;
    }
    return {expression, one};
}

// 非滑らかな内部点や閉じた枝端点は，導函数の零点だけでは網羅できない。
// その場合は従来の定義域解析と数値的特徴点の経路を使う。
[[nodiscard]] bool smoothFormulaInterior(
    const Expr& expression, const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins) {
    if (!symbolic::containsSymbol(expression, variable))
        return true;
    if (expression.isSymbol())
        return expression.asSymbol().sameIdentity(variable);
    if (!expression.isCall())
        return false;
    const auto* definition = builtins.find(expression.asCall().head);
    if (!definition)
        return false;
    switch (definition->id) {
    case evaluation::BuiltinId::Add: case evaluation::BuiltinId::Subtract:
    case evaluation::BuiltinId::Negate: case evaluation::BuiltinId::Multiply:
    case evaluation::BuiltinId::Divide: case evaluation::BuiltinId::Sin:
    case evaluation::BuiltinId::Cos: case evaluation::BuiltinId::Tan:
    case evaluation::BuiltinId::Sinh: case evaluation::BuiltinId::Cosh:
    case evaluation::BuiltinId::Tanh: case evaluation::BuiltinId::Exp:
    case evaluation::BuiltinId::Log: break;
    case evaluation::BuiltinId::Power: {
        const auto& arguments = expression.asCall().arguments;
        const auto exponent = arguments.size() == 2 ? exactRationalValue(arguments[1]) : std::nullopt;
        if (!exponent || !exponent->isInteger())
            return false;
        break;
    }
    default: return false;
    }
    return std::all_of(expression.asCall().arguments.begin(), expression.asCall().arguments.end(),
        [&](const auto& argument) { return smoothFormulaInterior(argument, variable, builtins); });
}

// 特徴点の問合せは表示範囲に限定する。同じ横座標へ近づく別の区間がない場合だけ，
// 一点の集合を定義域の孤立点とする。floor[x]などの通常の跳躍端点は除外する。
[[nodiscard]] std::vector<geometry::GeometryValue> formulaFeaturePoints(
    kernel::KernelSession& kernel,
    std::string_view source,
    std::string_view variableSource,
    GeometryQueryOperation operation,
    double xMinimum, double xMaximum, double yMinimum, double yMaximum,
    const evaluation::EvaluationCancellationToken& cancellation,
    bool& incomplete,
    bool& approximate) {
    const Expr variableExpression = kernel.parseExpression(variableSource);
    if (!variableExpression.isSymbol())
        throw ProtocolError{"Feature query variable must be a symbol"};
    const auto variable = variableExpression.asSymbol();
    const Expr expression = kernel.preparePlotExpression(source, variable, &cancellation);
    const auto* infinity = kernel.symbolRegistry().find("Infinity");
    if (!infinity)
        throw ProtocolError{"Infinity symbol is unavailable"};

    plot::PlotRequestOptions requestOptions;
    requestOptions.plotRange = plot::PlotRangeOption{
        exactDecimalFromDouble(yMinimum, kernel), exactDecimalFromDouble(yMaximum, kernel)};
    const plot::PlotRequest request{
        expression, variable, exactDecimalFromDouble(xMinimum, kernel),
        exactDecimalFromDouble(xMaximum, kernel), requestOptions};
    std::vector<geometry::GeometryValue> points;
    constexpr std::size_t maximumCandidates = 256;

    if (operation == GeometryQueryOperation::FormulaHole
        || operation == GeometryQueryOperation::FormulaVerticalAsymptote
        || operation == GeometryQueryOperation::FormulaAsymptote) {
        const auto analysis = plot::analyzePlotRequest(
            request, kernel.builtinRegistry(), kernel.mathRegistry(),
            kernel.angleSemantics(), infinity->symbol);
        incomplete = analysis.domain.coverage != plot::PlotDomainCoverage::Complete;
        for (const auto& landmark : analysis.landmarks) {
            if (cancellation.cancellationRequested())
                break;
            if (landmark.confidence != plot::PlotLandmarkConfidence::Proven)
                continue;
            const bool asymptote = operation != GeometryQueryOperation::FormulaHole;
            if (asymptote) {
                bool vertical = landmark.kind == plot::PlotLandmarkKind::VerticalAsymptote;
                if (!vertical && operation == GeometryQueryOperation::FormulaAsymptote
                    && landmark.kind == plot::PlotLandmarkKind::UndefinedPoint
                    && !std::any_of(analysis.landmarks.begin(), analysis.landmarks.end(),
                        [&](const plot::PlotLandmark& other) {
                            return other.position == landmark.position
                                && other.kind == plot::PlotLandmarkKind::VerticalAsymptote
                                && other.confidence == plot::PlotLandmarkConfidence::Proven;
                        })) {
                    // 1/x+100などの複合式は，専用のPole特徴点がなくても未定義な境界を保持する場合が
                    // ある。線を追加する前に，少なくとも片側の極限の発散を証明する。
                    for (const auto direction : {
                            symbolic::LimitDirection::Left, symbolic::LimitDirection::Right}) {
                        try {
                            const Expr value = kernel.evaluate(formatting::formatExpr(
                                symbolic::limitExpression(
                                    expression, variable, landmark.position, direction,
                                    kernel.builtinRegistry(), kernel.mathRegistry(),
                                    kernel.angleSemantics(), infinity->symbol)));
                            if (value == Expr{infinity->symbol}
                                || value == kernel.evaluate(formatting::formatExpr(
                                    exactNegate(Expr{infinity->symbol}, kernel.builtinRegistry())))) {
                                vertical = true;
                                break;
                            }
                        }
                        catch (const error::CalcError& error) {
                            if (error.type() == error::CalcErrorType::ResourceLimit)
                                throw;
                        }
                    }
                }
                if (!vertical)
                    continue;
            }
            else if (landmark.kind != plot::PlotLandmarkKind::UndefinedPoint
                && landmark.kind != plot::PlotLandmarkKind::RemovableSingularity)
                continue;
            const Expr x = kernel.evaluate(formatting::formatExpr(landmark.position));
            const auto xApproximation = approximateReal(x, kernel);
            if (!xApproximation || !inClosedRange(*xApproximation, xMinimum, xMaximum))
                continue;
            const auto duplicate = std::any_of(points.begin(), points.end(), [&](const auto& value) {
                const Expr* existingX = nullptr;
                if (const auto* point = std::get_if<geometry::ExactPoint2D>(&value))
                    existingX = &point->x;
                if (const auto* line = std::get_if<geometry::ExactLine2D>(&value))
                    existingX = &line->first.x;
                if (!existingX)
                    return false;
                const auto existing = approximateReal(*existingX, kernel);
                return existing && std::abs(*existing - *xApproximation)
                    <= 1e-11 * std::max(1.0, std::abs(*xApproximation));
            });
            if (duplicate)
                continue;
            if (asymptote) {
                points.emplace_back(geometry::ExactLine2D{
                    {x, integerExpression(0)}, {x, integerExpression(1)}});
            }
            else {
                // 未定義の横座標で有限値が得られただけでは穴としない。
                // 証明された左右極限の一致を要求し，極は除外する。
                if (std::any_of(analysis.landmarks.begin(), analysis.landmarks.end(),
                        [&](const plot::PlotLandmark& other) {
                            return other.position == landmark.position
                                && other.kind == plot::PlotLandmarkKind::VerticalAsymptote
                                && other.confidence == plot::PlotLandmarkConfidence::Proven;
                        }))
                    continue;
                std::optional<Expr> left;
                std::optional<Expr> right;
                const auto limitAt = [&](symbolic::LimitDirection direction) -> std::optional<Expr> {
                    try {
                        return kernel.evaluate(formatting::formatExpr(symbolic::limitExpression(
                            expression, variable, landmark.position, direction,
                            kernel.builtinRegistry(), kernel.mathRegistry(),
                            kernel.angleSemantics(), infinity->symbol)));
                    }
                    catch (const error::CalcError& error) {
                        if (error.type() == error::CalcErrorType::ResourceLimit)
                            throw;
                        return std::nullopt;
                    }
                };
                for (const auto& interval : analysis.domain.intervals) {
                    if (interval.lower == landmark.position
                        && interval.lowerInclusion == plot::PlotEndpointInclusion::Open)
                        right = landmark.finiteLimit ? landmark.finiteLimit : limitAt(symbolic::LimitDirection::Right);
                    if (interval.upper == landmark.position
                        && interval.upperInclusion == plot::PlotEndpointInclusion::Open)
                        left = landmark.finiteLimit ? landmark.finiteLimit : limitAt(symbolic::LimitDirection::Left);
                }
                if ((!left && !right) || (left && right && *left != *right))
                    continue;
                const Expr y = kernel.evaluate(formatting::formatExpr(left ? *left : *right));
                const auto yApproximation = approximateReal(y, kernel);
                if (!yApproximation || !inClosedRange(*yApproximation, yMinimum, yMaximum))
                    continue;
                points.emplace_back(geometry::ExactPoint2D{x, y});
            }
            if (points.size() >= maximumCandidates) {
                incomplete = true;
                break;
            }
        }
        if (operation == GeometryQueryOperation::FormulaAsymptote
            && points.size() < maximumCandidates) {
            // y=m*x+bを漸近線とするには，両方の極限が有限な実数として存在する必要がある。
            // 有限の表示範囲への近似ではsin[x]などを誤判定する。
            const auto finiteLimit = [&](const Expr& target, const Expr& destination)
                -> std::optional<Expr> {
                try {
                    Expr value = kernel.evaluate(formatting::formatExpr(
                        symbolic::limitExpression(
                            target, variable, destination, symbolic::LimitDirection::TwoSided,
                            kernel.builtinRegistry(), kernel.mathRegistry(),
                            kernel.angleSemantics(), infinity->symbol)));
                    if (!approximateReal(value, kernel))
                        return std::nullopt;
                    return value;
                }
                catch (const error::CalcError& error) {
                    if (error.type() == error::CalcErrorType::ResourceLimit)
                        throw;
                    return std::nullopt;
                }
            };
            for (int direction : {1, -1}) {
                if (cancellation.cancellationRequested())
                    break;
                const Expr destination = direction > 0
                    ? Expr{infinity->symbol}
                    : exactNegate(Expr{infinity->symbol}, kernel.builtinRegistry());
                const Expr quotient = exactDivide(expression, Expr{variable}, kernel.builtinRegistry());
                const auto slope = finiteLimit(quotient, destination);
                if (!slope)
                    continue;
                const Expr residual = exactSubtract(expression,
                    exactMultiply(*slope, Expr{variable}, kernel.builtinRegistry()),
                    kernel.builtinRegistry());
                const auto intercept = finiteLimit(residual, destination);
                if (!intercept)
                    continue;
                const auto m = approximateReal(*slope, kernel);
                const auto b = approximateReal(*intercept, kernel);
                if (!m || !b)
                    continue;
                const long double yLeft = static_cast<long double>(*m) * xMinimum + *b;
                const long double yRight = static_cast<long double>(*m) * xMaximum + *b;
                if (std::max(yLeft, yRight) < yMinimum
                    || std::min(yLeft, yRight) > yMaximum)
                    continue;
                const auto duplicate = std::any_of(points.begin(), points.end(), [&](const auto& value) {
                    const auto* line = std::get_if<geometry::ExactLine2D>(&value);
                    if (!line || line->first.x != integerExpression(0)
                        || line->second.x != integerExpression(1))
                        return false;
                    return exactZero(kernel.evaluate(formatting::formatExpr(
                            exactSubtract(line->first.y, *intercept, kernel.builtinRegistry()))))
                        && exactZero(kernel.evaluate(formatting::formatExpr(
                            exactSubtract(line->second.y,
                                exactAdd(*intercept, *slope, kernel.builtinRegistry()),
                                kernel.builtinRegistry()))));
                });
                if (!duplicate)
                    points.emplace_back(geometry::ExactLine2D{
                        {integerExpression(0), *intercept},
                        {integerExpression(1), kernel.evaluate(formatting::formatExpr(
                            exactAdd(*intercept, *slope, kernel.builtinRegistry())))}});
                if (points.size() >= maximumCandidates) {
                    incomplete = true;
                    break;
                }
            }
        }
        return points;
    }

    if (operation == GeometryQueryOperation::FormulaDiscontinuity) {
        const auto analysis = plot::analyzePlotRequest(
            request, kernel.builtinRegistry(), kernel.mathRegistry(),
            kernel.angleSemantics(), infinity->symbol);
        incomplete = analysis.domain.coverage != plot::PlotDomainCoverage::Complete
            || analysis.samplingSafety != plot::PlotSamplingSafety::Safe;
        if (incomplete)
            return points; // 部分的な段差の分解では，片側全体の連続性を証明できない。
        for (const auto& landmark : analysis.landmarks) {
            if (cancellation.cancellationRequested())
                break;
            // 複合した段差式はPlotAnalysisでCandidateとされる。
            // 零との積で跳躍が消える場合があるため，特徴点の確度ではなく，
            // 以下の二つの極限で跳躍の有無を決める。
            if (landmark.kind != plot::PlotLandmarkKind::JumpDiscontinuity)
                continue;
            const Expr x = kernel.evaluate(formatting::formatExpr(landmark.position));
            const auto xApproximation = approximateReal(x, kernel);
            if (!xApproximation || !inClosedRange(*xApproximation, xMinimum, xMaximum))
                continue;
            const auto sideLimit = [&](bool left) -> std::optional<Expr> {
                for (const auto& interval : analysis.domain.intervals) {
                    const Expr& boundary = left ? interval.upper : interval.lower;
                    const Expr& opposite = left ? interval.lower : interval.upper;
                    if (boundary != landmark.position || opposite == boundary)
                        continue;
                    const auto end = approximateReal(opposite, kernel);
                    if (!end)
                        continue;
                    const double interior = (*end + *xApproximation) * 0.5;
                    if (!(left ? interior < *xApproximation : interior > *xApproximation))
                        continue;
                    try {
                        const auto frozen = freezeStepsOnInterval(expression, variable,
                            exactDecimalFromDouble(interior, kernel), kernel);
                        if (!frozen)
                            return std::nullopt;
                        Expr limit = kernel.evaluate(formatting::formatExpr(
                            symbolic::limitExpression(
                                *frozen, variable, landmark.position,
                                left ? symbolic::LimitDirection::Left
                                     : symbolic::LimitDirection::Right,
                                kernel.builtinRegistry(), kernel.mathRegistry(),
                                kernel.angleSemantics(), infinity->symbol)));
                        return approximateReal(limit, kernel) ? std::optional<Expr>{std::move(limit)}
                                                              : std::nullopt;
                    }
                    catch (const error::CalcError& error) {
                        if (error.type() == error::CalcErrorType::ResourceLimit)
                            throw;
                        return std::nullopt;
                    }
                }
                return std::nullopt;
            };
            const auto left = sideLimit(true);
            const auto right = sideLimit(false);
            if (!left || !right)
                continue; // 表示範囲の端点だけでは両側の跳躍を確定できない。
            const auto difference = kernel.evaluate(formatting::formatExpr(
                exactSubtract(*left, *right, kernel.builtinRegistry())));
            const auto separation = approximateReal(difference, kernel);
            if (!separation || *separation == 0.0)
                continue; // 整数を接するように通過する点は，跳躍なしでも分割される場合がある。
            const auto appendLimit = [&](const Expr& y) {
                if (points.size() >= maximumCandidates) {
                    incomplete = true;
                    return;
                }
                const auto approximation = approximateReal(y, kernel);
                if (!approximation || !inClosedRange(*approximation, yMinimum, yMaximum))
                    return;
                const auto duplicate = std::any_of(points.begin(), points.end(), [&](const auto& value) {
                    const auto* point = std::get_if<geometry::ExactPoint2D>(&value);
                    if (!point || point->x != x)
                        return false;
                    return point->y == y || exactZero(kernel.evaluate(formatting::formatExpr(
                        exactSubtract(point->y, y, kernel.builtinRegistry()))));
                });
                if (!duplicate)
                    points.emplace_back(geometry::ExactPoint2D{x, y});
            };
            appendLimit(*left);
            appendLimit(*right);
            // sign[x]は境界で左右とは異なる第三の縦座標を持つため，その値を維持する。
            Expr atPoint = symbolic::substituteSymbol(expression, variable, x);
            try {
                atPoint = kernel.evaluate(formatting::formatExpr(atPoint));
                if (approximateReal(atPoint, kernel))
                    appendLimit(atPoint);
            }
            catch (const error::CalcError& error) {
                if (error.type() == error::CalcErrorType::ResourceLimit)
                    throw;
            }
            if (points.size() >= maximumCandidates) {
                incomplete = true;
                break;
            }
        }
        return points;
    }

    if (operation == GeometryQueryOperation::FormulaIsolated) {
        const auto analysis = plot::analyzePlotRequest(
            request, kernel.builtinRegistry(), kernel.mathRegistry(),
            kernel.angleSemantics(), infinity->symbol);
        incomplete = analysis.domain.coverage != plot::PlotDomainCoverage::Complete;
        for (const auto& interval : analysis.domain.intervals) {
            if (cancellation.cancellationRequested())
                break;
            if (interval.lower != interval.upper
                || interval.lowerInclusion != plot::PlotEndpointInclusion::Closed
                || interval.upperInclusion != plot::PlotEndpointInclusion::Closed)
                continue;
            const bool adjacent = std::any_of(
                analysis.domain.intervals.begin(), analysis.domain.intervals.end(),
                [&](const plot::PlotInterval& other) {
                    return &other != &interval
                        && (other.lower == interval.lower || other.upper == interval.lower);
                });
            if (adjacent)
                continue;
            appendVisiblePoint(points, interval.lower, expression, variable, kernel,
                xMinimum, xMaximum, yMinimum, yMaximum);
            if (points.size() >= maximumCandidates) {
                incomplete = true;
                break;
            }
        }
        return points;
    }

    // 実数係数の二次式では，先頭係数の符号を保証して厳密な頂点を返す。
    const auto polynomial = symbolic::toExpressionPolynomial(
        expression, variable, kernel.builtinRegistry(), kernel.mathRegistry(),
        kernel.angleSemantics(), {.maximumDegree = 2, .maximumTerms = 16});
    if (polynomial && polynomial->degree() == 2) {
        const Expr& a = polynomial->coefficient(2);
        const Expr& b = polynomial->coefficient(1);
        const Expr& c = polynomial->coefficient(0);
        const auto sign = solver::certifiedConstantOrder(a, integerExpression(0),
            kernel.builtinRegistry(), kernel.mathRegistry(), kernel.angleSemantics());
        if ((sign == solver::CertifiedOrder::Less || sign == solver::CertifiedOrder::Greater)
            && mathematics::inferValueFacts(a, kernel.builtinRegistry(), kernel.mathRegistry()).exact
            && mathematics::inferValueFacts(b, kernel.builtinRegistry(), kernel.mathRegistry()).exact
            && mathematics::inferValueFacts(c, kernel.builtinRegistry(), kernel.mathRegistry()).exact
            && approximateReal(b, kernel) && approximateReal(c, kernel)) {
            const bool maximum = sign == solver::CertifiedOrder::Less;
            if (operation == GeometryQueryOperation::FormulaExtremum
                || (operation == GeometryQueryOperation::FormulaMaximum) == maximum) {
                appendVisiblePoint(points, exactDivide(exactNegate(b, kernel.builtinRegistry()),
                    exactMultiply(integerExpression(2), a, kernel.builtinRegistry()), kernel.builtinRegistry()),
                    expression, variable, kernel,
                    xMinimum, xMaximum, yMinimum, yMaximum);
            }
            approximate = false;
            return points;
        }
    }

    // 導函数の次数を小さく保てる実数係数多項式では，停留点を厳密に解く。
    // 最初の非零の高階導函数で，狭義の極値か停留変曲点かを判定する。
    const auto exactPolynomial = symbolic::toExpressionPolynomial(
        expression, variable, kernel.builtinRegistry(), kernel.mathRegistry(),
        kernel.angleSemantics(), {.maximumDegree = 9, .maximumTerms = 32});
    if (exactPolynomial && exactPolynomial->degree() >= 3
        && exactPolynomial->degree() <= 9) {
        bool realCoefficients = true;
        for (std::size_t degree = 0; degree <= exactPolynomial->degree(); ++degree)
            realCoefficients &= mathematics::inferValueFacts(exactPolynomial->coefficient(degree),
                kernel.builtinRegistry(), kernel.mathRegistry()).exact
                && approximateReal(exactPolynomial->coefficient(degree), kernel).has_value();
        if (realCoefficients) {
            const auto& builtins = kernel.builtinRegistry();
            const Expr derivative = symbolic::differentiateExpression(
                expression, variable, builtins, kernel.mathRegistry(), kernel.angleSemantics());
            const Expr stationaryEquation = Expr::call(
                builtins.symbol(evaluation::BuiltinId::Equal),
                {derivative, integerExpression(0)});
            const auto solved = solveFormulaRelation(kernel, stationaryEquation, variable, &cancellation);
            if (solved && enumerableFormulaSolutions(*solved)) {
                const auto candidates = solutionPointsInView(
                    *solved, expression, variable, kernel,
                    xMinimum, xMaximum, yMinimum, yMaximum);
                Expr higherDerivative = derivative;
                std::vector<Expr> derivatives;
                for (std::size_t order = 2; order <= exactPolynomial->degree(); ++order) {
                    higherDerivative = symbolic::differentiateExpression(
                        higherDerivative, variable, builtins,
                        kernel.mathRegistry(), kernel.angleSemantics());
                    derivatives.push_back(higherDerivative);
                }
                bool classified = true;
                for (const auto& candidate : candidates) {
                    if (cancellation.cancellationRequested()) {
                        incomplete = true;
                        return {};
                    }
                    const auto* point = std::get_if<geometry::ExactPoint2D>(&candidate);
                    if (!point) {
                        classified = false;
                        break;
                    }
                    bool resolved = false;
                    for (std::size_t index = 0; index < derivatives.size(); ++index) {
                        const Expr atRoot = symbolic::substituteSymbol(
                            derivatives[index], variable, point->x);
                        const Expr evaluated = kernel.evaluate(formatting::formatExpr(atRoot));
                        const auto value = solver::certifiedConstantOrder(evaluated, integerExpression(0),
                            builtins, kernel.mathRegistry(), kernel.angleSemantics());
                        if (value == solver::CertifiedOrder::Unknown) {
                            classified = false;
                            break;
                        }
                        if (value == solver::CertifiedOrder::Equal)
                            continue;
                        resolved = true;
                        if (index % 2 == 0) {
                            const bool maximum = value == solver::CertifiedOrder::Less;
                            if (operation == GeometryQueryOperation::FormulaExtremum
                                || (operation == GeometryQueryOperation::FormulaMaximum) == maximum)
                                points.push_back(candidate);
                        }
                        break;
                    }
                    if (!resolved || !classified)
                        break;
                }
                if (classified) {
                    incomplete = points.size() > maximumCandidates;
                    if (incomplete)
                        points.erase(points.begin() + maximumCandidates, points.end());
                    approximate = false;
                    return points;
                }
                // 分類できた厳密点は保ち，残りだけ数値的な候補で補う。
            }
        }
    }

    // 一次引数のsin/cosとその正整数冪は，厳密に周期的な極値を持つ。
    // 偶数冪では三角函数の零点も極小点となる。
    {
        const auto& builtins = kernel.builtinRegistry();
        const Expr* base = &expression;
        bool evenPower = false;
        if (builtins.isCallTo(expression, evaluation::BuiltinId::Power)
            && expression.asCall().arguments.size() == 2) {
            const auto& arguments = expression.asCall().arguments;
            const auto power = exactRationalValue(arguments[1]);
            if (power && power->isInteger()
                && power->numerator() > numeric::BigInt{0}
                && power->numerator() <= numeric::BigInt{16}) {
                base = &arguments[0];
                evenPower = (power->numerator() % numeric::BigInt{2}).isZero();
            }
        }
        const auto* function = base->isCall() && base->asCall().arguments.size() == 1
            ? builtins.find(base->asCall().head) : nullptr;
        if (function && (function->id == evaluation::BuiltinId::Sin
                || function->id == evaluation::BuiltinId::Cos)) {
            const Expr& phase = base->asCall().arguments.front();
            const auto affine = symbolic::toExpressionPolynomial(
                phase, variable, builtins, kernel.mathRegistry(), kernel.angleSemantics(),
                {.maximumDegree = 1, .maximumTerms = 8});
            const auto slope = affine && affine->degree() == 1
                ? exactRationalValue(affine->coefficient(1)) : std::nullopt;
            if (slope && !slope->isZero()) {
                const auto complement = function->id == evaluation::BuiltinId::Sin
                    ? evaluation::BuiltinId::Cos : evaluation::BuiltinId::Sin;
                const auto zeros = [&](evaluation::BuiltinId trig) ->
                    std::optional<std::vector<geometry::GeometryValue>> {
                    const Expr stationary = Expr::call(builtins.symbol(trig), {phase});
                    const Expr relation = Expr::call(
                        builtins.symbol(evaluation::BuiltinId::Equal),
                        {stationary, integerExpression(0)});
                    const auto solved = solver::solveRealPeriodicFunctionRelation(
                        relation, variable, builtins,
                        kernel.mathRegistry(), kernel.angleSemantics());
                    if (!solved || solved->kind() != solver::SolutionSetKind::Finite
                        || !solved->conditions().empty())
                        return std::nullopt;
                    return solutionPointsInView(*solved, expression, variable, kernel,
                        xMinimum, xMaximum, yMinimum, yMaximum, &incomplete);
                };
                const auto peaks = zeros(complement);
                const auto minimaAtZero = evenPower ? zeros(function->id) :
                    std::optional<std::vector<geometry::GeometryValue>>{
                        std::vector<geometry::GeometryValue>{}};
                if (peaks && minimaAtZero) {
                    bool classified = true;
                    for (const auto& candidate : *peaks) {
                        if (cancellation.cancellationRequested()) {
                            incomplete = true;
                            return {};
                        }
                        const auto* point = std::get_if<geometry::ExactPoint2D>(&candidate);
                        const auto y = point ? approximateReal(point->y, kernel) : std::nullopt;
                        if (!y || (std::abs(*y - 1.0) > 1e-8
                                && std::abs(*y + 1.0) > 1e-8)) {
                            classified = false;
                            break;
                        }
                        const bool maximum = *y > 0.0;
                        if (operation == GeometryQueryOperation::FormulaExtremum
                            || (operation == GeometryQueryOperation::FormulaMaximum) == maximum)
                            points.push_back(candidate);
                    }
                    if (classified)
                        for (const auto& candidate : *minimaAtZero) {
                            const auto* point = std::get_if<geometry::ExactPoint2D>(&candidate);
                            const auto value = point ? exactRationalValue(point->y) : std::nullopt;
                            if (!value || !value->isZero()) {
                                classified = false;
                                break;
                            }
                            if (operation != GeometryQueryOperation::FormulaMaximum)
                                points.push_back(candidate);
                        }
                    if (classified) {
                        std::sort(points.begin(), points.end(), [&](const auto& lhs, const auto& rhs) {
                            const auto& x1 = std::get<geometry::ExactPoint2D>(lhs).x;
                            const auto& x2 = std::get<geometry::ExactPoint2D>(rhs).x;
                            return approximateReal(x1, kernel).value_or(0.0)
                                < approximateReal(x2, kernel).value_or(0.0);
                        });
                        incomplete |= points.size() > maximumCandidates;
                        if (points.size() > maximumCandidates)
                            points.erase(points.begin() + maximumCandidates, points.end());
                        approximate = false;
                        return points;
                    }
                    points.clear();
                }
            }
        }
    }

    // 滑らかな函数の停留点を既存D/solveへ接続する。裸の三角函数に限らず，
    // 定数倍・定数加算，実数の位相係数，指数函数と有理式の複合も扱う。
    if (solver::expressionNodeCount(expression, 128) <= 128
        && smoothFormulaInterior(expression, variable, kernel.builtinRegistry())) {
        const auto& builtins = kernel.builtinRegistry();
        const Expr derivative = symbolic::differentiateExpression(
            expression, variable, builtins, kernel.mathRegistry(), kernel.angleSemantics());
        const Expr equation = Expr::call(builtins.symbol(evaluation::BuiltinId::Equal),
            {derivative, integerExpression(0)});
        auto solved = solveFormulaRelation(kernel, equation, variable, &cancellation);
        if (!solved || !enumerableFormulaSolutions(*solved)) {
            const auto fraction = formulaFraction(derivative, builtins);
            if (solver::expressionNodeCount(fraction.numerator, 512) <= 512) {
                const auto numerator = symbolic::toExpressionPolynomial(
                    fraction.numerator, variable, builtins, kernel.mathRegistry(), kernel.angleSemantics(),
                    {.maximumDegree = 16, .maximumTerms = 64});
                if (numerator) {
                    const Expr collected = symbolic::expressionPolynomialToCollectedExpr(
                        *numerator, variable, builtins, kernel.mathRegistry(), kernel.angleSemantics());
                    solved = solveFormulaRelation(kernel,
                        Expr::call(builtins.symbol(evaluation::BuiltinId::Equal), {collected, integerExpression(0)}),
                        variable, &cancellation);
                }
            }
        }
        if (solved && enumerableFormulaSolutions(*solved)) {
            bool enumerationIncomplete = false;
            const auto candidates = solutionPointsInView(*solved, expression, variable, kernel,
                xMinimum, xMaximum, yMinimum, yMaximum, &enumerationIncomplete);
            std::vector<geometry::GeometryValue> classifiedPoints;
            bool classified = true;
            std::vector<Expr> derivatives;
            Expr higher = derivative;
            for (std::size_t order = 2; order <= 6; ++order) {
                higher = symbolic::differentiateExpression(
                    higher, variable, builtins, kernel.mathRegistry(), kernel.angleSemantics());
                if (solver::expressionNodeCount(higher, 512) > 512)
                    break;
                derivatives.push_back(higher);
            }
            for (const auto& candidate : candidates) {
                const auto& point = std::get<geometry::ExactPoint2D>(candidate);
                // 分子の解から生成した候補を元の導函数へ戻す。消した分母が零なら除外する。
                if (!approximateReal(symbolic::substituteSymbol(derivative, variable, point.x), kernel))
                    continue;
                bool resolved = false;
                for (std::size_t index = 0; index < derivatives.size(); ++index) {
                    const Expr evaluated = kernel.evaluate(formatting::formatExpr(
                        symbolic::substituteSymbol(derivatives[index], variable, point.x)), cancellation);
                    const auto sign = solver::certifiedConstantOrder(evaluated, integerExpression(0),
                        builtins, kernel.mathRegistry(), kernel.angleSemantics());
                    if (sign == solver::CertifiedOrder::Unknown)
                        break;
                    if (sign == solver::CertifiedOrder::Equal)
                        continue;
                    resolved = true;
                    const bool maximum = sign == solver::CertifiedOrder::Less;
                    if (index % 2 == 0 && (operation == GeometryQueryOperation::FormulaExtremum
                        || (operation == GeometryQueryOperation::FormulaMaximum) == maximum))
                        classifiedPoints.push_back(candidate);
                    break;
                }
                classified &= resolved;
            }
            if (classified) {
                points = std::move(classifiedPoints);
                incomplete = enumerationIncomplete || points.size() > maximumCandidates;
                if (points.size() > maximumCandidates)
                    points.erase(points.begin() + maximumCandidates, points.end());
                approximate = false;
                return points;
            }
        }
    }

    // 通常の対話的な描画では極値アンカーを省略する。この明示的な問合せでだけ再計算し，
    // 厳密な二次Bezier曲線でも標本点を生成する。
    plot::PlotPipelineOptions options;
    options.forceSampledGeometry = true;
    options.preserveCurveIntersections = false;
    options.cancellation = &cancellation;
    options.coarseSampling.precisionBits = 96;
    options.coarseSampling.samplesPerInterval = 129;
    options.coarseSampling.maxTotalSamples = 4096;
    options.adaptiveSampling.maxTotalSamples = 16384;
    options.adaptiveSampling.maxRecursion = 11;
    options.adaptiveSampling.preserveAxisIntersections = false;
    options.adaptiveSampling.preserveLocalExtrema = true;
    options.adaptiveSampling.landmarkToleranceMm = 0.001;
    const std::vector<plot::PlotRequest> requests{request};
    const auto result = plot::buildPlotGeometryPipeline(
        requests, kernel.builtinRegistry(), kernel.mathRegistry(),
        kernel.angleSemantics(), infinity->symbol, {}, options);
    if (!result || !result.output || result.output->curves.empty()) {
        incomplete = true;
        return points;
    }
    incomplete = result.output->analyses.front().domain.coverage
        != plot::PlotDomainCoverage::Complete;
    std::vector<double> acceptedX;
    for (const auto& value : points)
        if (const auto* point = std::get_if<geometry::ExactPoint2D>(&value))
            if (const auto x = approximateReal(point->x, kernel))
                acceptedX.push_back(*x);
    for (const auto& segment : result.output->curves.front().segments) {
        const auto& samples = segment.samples;
        // 実際の定義域の閉端点は，sqrt[x]のx=0のように片側の局所極値となる場合がある。
        // 表示範囲の端や，floor[x]のように別の定義域区間に接する分割点は除く。
        const auto endpointExtremum = [&](bool lower) {
            if (samples.size() < 2)
                return;
            const auto& interval = segment.sourceInterval;
            const Expr& position = lower ? interval.lower : interval.upper;
            if (position == (lower ? request.lower : request.upper)
                || (lower ? interval.lowerInclusion : interval.upperInclusion)
                    != plot::PlotEndpointInclusion::Closed)
                return;
            const bool touchesAnotherInterval = std::any_of(
                result.output->analyses.front().domain.intervals.begin(),
                result.output->analyses.front().domain.intervals.end(),
                [&](const plot::PlotInterval& other) {
                    return other != interval
                        && (other.lower == position || other.upper == position);
                });
            if (touchesAnotherInterval)
                return;
            const auto& endpoint = lower ? samples.front() : samples.back();
            const auto& neighbor = lower ? samples[1] : samples[samples.size() - 2];
            if (!endpoint.finite() || !neighbor.finite()
                || !(operation == GeometryQueryOperation::FormulaMaximum
                    ? endpoint.y > neighbor.y
                    : operation == GeometryQueryOperation::FormulaMinimum
                        ? endpoint.y < neighbor.y : endpoint.y != neighbor.y))
                return;
            appendVisiblePoint(points, position, expression, variable, kernel,
                xMinimum, xMaximum, yMinimum, yMaximum);
        };
        if (points.size() < maximumCandidates)
            endpointExtremum(true);
        if (points.size() < maximumCandidates)
            endpointExtremum(false);
        for (std::size_t index = 1; index + 1 < samples.size(); ++index) {
            if (cancellation.cancellationRequested())
                return points;
            const auto& sample = samples[index];
            if (!sample.finite()
                || !plot::hasPlotPointTag(sample.tags, plot::PlotPointTag::LocalExtremum))
                continue;
            // 精密化したアンカーは元の粗い隣接点の間にある。停留変曲点や平坦部を除くため，
            // 傾きの向きの厳密な反転を要求する。
            const auto& left = samples[index - 1];
            const auto& right = samples[index + 1];
            if (!left.finite() || !right.finite())
                continue;
            const bool maximum = sample.y > left.y && sample.y > right.y;
            const bool minimum = sample.y < left.y && sample.y < right.y;
            const bool matches = operation == GeometryQueryOperation::FormulaMaximum
                ? maximum : operation == GeometryQueryOperation::FormulaMinimum
                    ? minimum : maximum || minimum;
            if (!matches)
                continue;
            const double x = bigFloatToDouble(sample.x);
            const double y = bigFloatToDouble(sample.y);
            if (!inClosedRange(x, xMinimum, xMaximum)
                || !inClosedRange(y, yMinimum, yMaximum))
                continue;
            const double tolerance = 1e-9 * std::max(1.0, std::abs(x));
            if (std::any_of(acceptedX.begin(), acceptedX.end(), [&](double previous) {
                    return std::abs(previous - x) <= tolerance;
                }))
                continue;
            acceptedX.push_back(x);
            points.emplace_back(geometry::ExactPoint2D{
                exactDecimalFromDouble(x, kernel), exactDecimalFromDouble(y, kernel)});
            if (points.size() >= maximumCandidates) {
                incomplete = true;
                return points;
            }
        }
    }
    return points;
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
    options.intersections.requiredResidualBits = 40;

    const auto* infinity = kernel.symbolRegistry().find("Infinity");
    if (!infinity)
        return {};
    const auto result = plot::buildPlotGeometryPipeline(
        requests, kernel.builtinRegistry(), kernel.mathRegistry(), kernel.angleSemantics(),
        infinity->symbol, {}, options);
    if (!result || !result.output || result.output->curves.empty())
        return {};

    plot::BigFloatPlotExecutor firstExecutor{
        result.output->programs[0], 96, kernel.angleSemantics()};
    plot::BigFloatPlotExecutor secondExecutor{
        result.output->programs[1], 96, kernel.angleSemantics()};
    std::vector<geometry::GeometryValue> intersections;
    std::vector<numeric::BigFloat> acceptedX;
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
            if (std::find(acceptedX.begin(), acceptedX.end(), sample.x) != acceptedX.end())
                continue;
            acceptedX.push_back(sample.x);
            Expr coordinateX = kernel.evaluate(finiteDoubleSource(x));
            Expr coordinateY = exactDecimalFromDouble(y, kernel);
            const auto rationalX = exactRationalValue(coordinateX);
            if (!rationalX)
                continue;
            const auto materializedX = numeric::BigFloat::fromRational(
                *rationalX, 96, numeric::RoundingMode::NearestEven);
            const auto firstValue = firstExecutor.evaluate(materializedX);
            const auto secondValue = secondExecutor.evaluate(materializedX);
            bool preservePrecision = !firstValue.finite() || !secondValue.finite();
            if (!preservePrecision) {
                const auto residual = numeric::subtract(firstValue.value, secondValue.value,
                    96, numeric::RoundingMode::NearestEven);
                const auto absolute = [](const numeric::BigFloat& value) {
                    return value.isNegative() ? -value : value;
                };
                auto scale = numeric::BigFloat::fromBigInt(numeric::BigInt{1}, 96);
                if (scale < absolute(firstValue.value)) scale = absolute(firstValue.value);
                if (scale < absolute(secondValue.value)) scale = absolute(secondValue.value);
                const auto tolerance = numeric::multiply(scale,
                    numeric::BigFloat::fromDyadic(numeric::BigInt{1}, -40, 96),
                    96, numeric::RoundingMode::NearestEven);
                preservePrecision = absolute(residual) > tolerance;
            }
            // doubleへの丸めで残差条件を失う急勾配の根は，精密化したdyadic座標を保つ。
            // これは数値的な近似座標であり，問合せの近似フラグは外さない。
            if (preservePrecision) {
                coordinateX = exactRationalExpression(sample.x.toRational());
                coordinateY = exactRationalExpression(sample.y.toRational());
            }
            intersections.emplace_back(geometry::ExactPoint2D{
                std::move(coordinateX), std::move(coordinateY)});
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
    double yMaximum,
    bool* approximate = nullptr,
    const evaluation::EvaluationCancellationToken* cancellation = nullptr,
    bool* incomplete = nullptr) {
    const Expr variableExpression = kernel.parseExpression(variableSource);
    if (!variableExpression.isSymbol())
        throw ProtocolError{"Formula intersection variable must be a symbol"};
    const expression::Symbol variable = variableExpression.asSymbol();
    const Expr firstExpression = kernel.preparePlotExpression(firstSource, variable, cancellation);
    const Expr secondExpression = kernel.preparePlotExpression(secondSource, variable, cancellation);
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

    // 定数との交点に限らず，有理式・根号・初等函数どうしにも既存solveを使う。
    // 元の等式を渡すことで，約分した分母や根号の枝条件をsolverへ引き継ぐ。
    if (const auto solved = solveFormulaRelation(kernel, relation, variable, cancellation)) {
        if (enumerableFormulaSolutions(*solved))
            return solutionPointsInView(*solved, firstExpression, variable, kernel,
                xMinimum, xMaximum, yMinimum, yMaximum, incomplete);
        if (solved->asSolutionSet().kind() == solver::SolutionSetKind::Universal
            && solved->asSolutionSet().conditions().empty())
            return {};
    }

    // exact solverが有限列挙できない場合の第二経路。
    // WPF上の描画polyline交差ではなく，CoreのPlotProgramを96-bitで再評価して
    // bracket/tangencyをrefineする。これでも求まらない場合にのみfrontend fallbackへ進む。
    if (approximate)
        *approximate = true;
    return refinedNumericFormulaIntersections(
        kernel, firstExpression, secondExpression, variable,
        xMinimum, xMaximum, yMinimum, yMaximum);
}

[[nodiscard]] bool exactScalarEqual(Expr lhs, Expr rhs, kernel::KernelSession& kernel);

[[nodiscard]] std::vector<geometry::GeometryValue> centerFormulaTangentCircles(
    kernel::KernelSession& kernel,
    const geometry::GeometrySession& geometrySession,
    GeometryObjectId centerId,
    std::string_view formulaSource,
    std::string_view variableSource,
    double xMinimum,
    double xMaximum,
    double yMinimum,
    double yMaximum) {
    const GeometryObject* centerObject = geometrySession.find(centerId);
    if (!centerObject || centerObject->evaluation.status != GeometryEvaluationStatus::Defined
        || !centerObject->evaluation.value)
        throw ProtocolError{"Center point is not defined"};
    const auto* center = std::get_if<geometry::ExactPoint2D>(&*centerObject->evaluation.value);
    if (!center)
        throw ProtocolError{"Center+tangent construction requires a Point center"};

    const Expr variableExpression = kernel.parseExpression(variableSource);
    if (!variableExpression.isSymbol())
        throw ProtocolError{"Formula tangent variable must be a symbol"};
    const expression::Symbol variable = variableExpression.asSymbol();
    const Expr formulaExpression = kernel.preparePlotExpression(formulaSource, variable);
    const auto& builtins = kernel.builtinRegistry();
    const Expr derivative = symbolic::differentiateExpression(
        formulaExpression, variable,
        builtins, kernel.mathRegistry(), kernel.angleSemantics());

    // C=(h,k)を中心とする円が y=f(x) に x=t で接する条件は，
    // radius vector (t-h, f(t)-k) と接線方向 (1,f'(t)) が直交すること。
    // (t-h)+(f(t)-k)f'(t)=0 を解けば，接点parameterだけの一変数問題になる。
    Expr residual = exactAdd(
        exactSubtract(variableExpression, center->x, builtins),
        exactMultiply(
            exactSubtract(formulaExpression, center->y, builtins),
            derivative,
            builtins),
        builtins);

    const std::string residualSource = formatting::formatExpr(residual);
    // residualの縦軸は元のplot y-rangeとは無関係なので，0を確実に含む固定rangeで
    // root refinementする。実際の接点がviewport内かは後段でf(t)を使って判定する。
    const auto roots = formulaIntersections(
        kernel, residualSource, "0", variableSource,
        xMinimum, xMaximum, -1.0, 1.0);

    std::vector<geometry::GeometryValue> contacts;
    contacts.reserve(roots.size());
    for (const geometry::GeometryValue& rootValue : roots) {
        const auto* root = std::get_if<geometry::ExactPoint2D>(&rootValue);
        if (!root)
            continue;
        appendRawVisiblePoint(
            contacts, root->x, formulaExpression, variable, kernel,
            xMinimum, xMaximum, yMinimum, yMaximum);
    }

    std::vector<geometry::GeometryValue> circles;
    circles.reserve(contacts.size());
    std::vector<Expr> acceptedRadiusSquared;
    acceptedRadiusSquared.reserve(contacts.size());
    for (const geometry::GeometryValue& contactValue : contacts) {
        const auto* contact = std::get_if<geometry::ExactPoint2D>(&contactValue);
        if (!contact)
            continue;
        Expr dx = exactSubtract(contact->x, center->x, builtins);
        Expr dy = exactSubtract(contact->y, center->y, builtins);
        Expr radiusSquared = exactAdd(
            exactSquare(std::move(dx), builtins),
            exactSquare(std::move(dy), builtins),
            builtins);
        const auto radiusSquaredApproximation = approximateReal(radiusSquared, kernel);
        if (!radiusSquaredApproximation || !std::isfinite(*radiusSquaredApproximation)
            || *radiusSquaredApproximation <= 0.0)
            continue;

        // 同じ接円への複数接点だけを統合する。曲線と中心の配置によっては
        // 異なる正の半径の二乗がdouble上で1e-12程度しか離れない。
        // 表示用近似の許容幅を同一円の証明に使うと実在する候補を失う。
        if (std::any_of(
                acceptedRadiusSquared.begin(), acceptedRadiusSquared.end(),
                [&](const Expr& existing) {
                    return exactScalarEqual(existing, radiusSquared, kernel);
                }))
            continue;
        acceptedRadiusSquared.push_back(radiusSquared);
        circles.emplace_back(geometry::ExactCircle2D{*center, std::move(radiusSquared)});
    }

    std::sort(circles.begin(), circles.end(), [&](const auto& lhs, const auto& rhs) {
        const auto* left = std::get_if<geometry::ExactCircle2D>(&lhs);
        const auto* right = std::get_if<geometry::ExactCircle2D>(&rhs);
        if (!left || !right)
            return false;
        const auto leftRadius = approximateReal(left->radiusSquared, kernel);
        const auto rightRadius = approximateReal(right->radiusSquared, kernel);
        return leftRadius && rightRadius && *leftRadius < *rightRadius;
    });
    return circles;
}

[[nodiscard]] std::optional<geometry::ExactLine2D> affineFormulaLine(
    kernel::KernelSession& kernel,
    std::string_view formulaSource,
    std::string_view variableSource) {
    const Expr variableExpression = kernel.parseExpression(variableSource);
    if (!variableExpression.isSymbol())
        throw ProtocolError{"Formula tangent variable must be a symbol"};
    const expression::Symbol variable = variableExpression.asSymbol();
    const Expr formulaExpression = kernel.preparePlotExpression(formulaSource, variable);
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


[[nodiscard]] std::optional<Expr> polynomialExponentialPointTangentResidual(
    const LinearFormulaTangentConstraint& formula,
    const LinearPointConstraint& point,
    const Expr& parameterExpression,
    kernel::KernelSession& kernel) {
    if (!exactZero(point.point.y))
        return std::nullopt;

    const auto& builtins = kernel.builtinRegistry();
    const auto family = recognizePolynomialExponentialFormula(
        formula.expression, formula.variable, builtins, kernel.mathRegistry(),
        kernel.angleSemantics());
    if (!family)
        return std::nullopt;

    const Expr polynomialDerivative = symbolic::differentiateExpression(
        family->polynomialFactor, formula.variable, builtins, kernel.mathRegistry(),
        kernel.angleSemantics());
    const Expr exponentDerivative = symbolic::differentiateExpression(
        family->exponent, formula.variable, builtins, kernel.mathRegistry(),
        kernel.angleSemantics());

    const auto atParameter = [&](const Expr& value) {
        return symbolic::substituteSymbol(value, formula.variable, parameterExpression);
    };
    Expr p = atParameter(family->polynomialFactor);
    Expr pPrime = atParameter(polynomialDerivative);
    Expr qPrime = atParameter(exponentDerivative);
    Expr logarithmicNumerator = exactAdd(
        std::move(pPrime),
        exactMultiply(p, std::move(qPrime), builtins),
        builtins);
    Expr horizontalOffset = exactSubtract(
        point.point.x, parameterExpression, builtins);
    return exactAdd(
        std::move(p),
        exactMultiply(
            std::move(logarithmicNumerator), std::move(horizontalOffset), builtins),
        builtins);
}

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
    const geometry::GeometrySession& geometrySession,
    kernel::KernelSession& kernel,
    std::uint64_t requestId,
    double xMinimum,
    double xMaximum) {
    LinearFunctionSolveResult result;
    const auto& builtins = kernel.builtinRegistry();

    // Point/Circleだけで閉じる直線作図は一般solveへ送らない。
    // 多段quadratic towerを含むCircleでもGeometrySessionのexact field arithmeticで
    // 直接構成し，Functionを含む場合だけ下のsymbolic solverへ残す。
    const auto consumePrimitiveLines = [&](geometry::GeometryQueryResult query) {
        if (query.status == geometry::GeometryQueryStatus::Unresolved)
            return false; // 一般solverへfallback
        if (query.status == geometry::GeometryQueryStatus::Degenerate) {
            result.degenerateFamilies = true;
            return true;
        }
        if (query.status != geometry::GeometryQueryStatus::Success) {
            result.incomplete = true;
            return true;
        }
        for (auto& candidate : query.candidates) {
            const auto* line = std::get_if<geometry::ExactLine2D>(&candidate);
            if (!line)
                continue;
            result.candidates.push_back(std::move(candidate));
        }
        return true;
    };

    if (const auto* firstPoint = std::get_if<LinearPointConstraint>(&constraints[0])) {
        if (const auto* secondPoint = std::get_if<LinearPointConstraint>(&constraints[1])) {
            if (consumePrimitiveLines(geometrySession.lineThroughPoints(
                    firstPoint->point, secondPoint->point)))
                return result;
        }
        if (const auto* secondCircle = std::get_if<LinearCircleTangentConstraint>(&constraints[1])) {
            if (consumePrimitiveLines(geometrySession.tangentsThroughPoint(
                    firstPoint->point, secondCircle->circle)))
                return result;
        }
    }
    if (const auto* firstCircle = std::get_if<LinearCircleTangentConstraint>(&constraints[0])) {
        if (const auto* secondPoint = std::get_if<LinearPointConstraint>(&constraints[1])) {
            if (consumePrimitiveLines(geometrySession.tangentsThroughPoint(
                    secondPoint->point, firstCircle->circle)))
                return result;
        }
        if (const auto* secondCircle = std::get_if<LinearCircleTangentConstraint>(&constraints[1])) {
            if (consumePrimitiveLines(geometrySession.commonTangents(
                    firstCircle->circle, secondCircle->circle)))
                return result;
        }
    }

    // Point + direction reference は2変数Solveへ送る必要がない。
    // 特に y-axis 平行，x-axis 垂直，および同一x座標の2点直線は
    // y=f(x)では表現できないが，Geometry Lineとしては完全に正当である。
    // ここでverticalも含むExactLine2Dを直接返し，GUI側で非verticalだけ
    // 従来どおり一次Functionへ，verticalはExplicitLineへmaterializeする。
    const auto directPointDirection = [&](
        const LinearPointConstraint& point,
        const LinearDirectionSupport& direction,
        bool perpendicular) -> bool {
        bool vertical = false;
        Expr slope = integerExpression(0);
        if (!perpendicular) {
            vertical = direction.vertical;
            slope = direction.slope;
        }
        else if (direction.vertical) {
            // y-axisに垂直 -> horizontal
            slope = integerExpression(0);
        }
        else if (exactZero(direction.slope)) {
            // x-axisに垂直 -> vertical
            vertical = true;
        }
        else {
            slope = exactDivide(
                integerExpression(-1), direction.slope, builtins);
        }

        geometry::ExactPoint2D second = point.point;
        if (vertical) {
            second.y = exactAdd(second.y, integerExpression(1), builtins);
        }
        else {
            second.x = exactAdd(second.x, integerExpression(1), builtins);
            second.y = exactAdd(second.y, slope, builtins);
        }
        result.candidates.emplace_back(geometry::ExactLine2D{point.point, std::move(second)});
        return true;
    };

    for (std::size_t pointIndex = 0; pointIndex < constraints.size(); ++pointIndex) {
        const auto* point = std::get_if<LinearPointConstraint>(&constraints[pointIndex]);
        if (!point)
            continue;
        const auto& other = constraints[1 - pointIndex];
        if (const auto* parallel = std::get_if<LinearParallelConstraint>(&other)) {
            directPointDirection(*point, parallel->direction, false);
            return result;
        }
        if (const auto* perpendicular = std::get_if<LinearPerpendicularConstraint>(&other)) {
            directPointDirection(*point, perpendicular->direction, true);
            return result;
        }
    }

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
                // P(x) exp[Q(x)] と y=0上の点ではexp因子を先に除去すると
                // tangent locationが純多項式になる。例えば
                // (2x-1)exp[-x/3] と (0,0) は 2t^2-t-3=0 へ落ちる。
                residual = polynomialExponentialPointTangentResidual(
                    formula, *point, parameterExpression, kernel);
                if (!residual) {
                    residual = exactSubtract(
                        exactAdd(
                            exactMultiply(slope, point->point.x, builtins),
                            intercept, builtins),
                        point->point.y, builtins);
                }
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

                std::vector<Expr> contactParameters;
                for (const solver::SolutionBranch& branch : solutions.branches()) {
                    if (!branch.unconditional())
                        continue;
                    // 有限のexact接点は画面外でも可視の接線を定める。
                    // 整数parameterを持つ周期族だけ従来どおり表示範囲で有限化する。
                    if (branch.freeVariables.empty()) {
                        if (const auto* binding = findBinding(branch, parameterSymbol))
                            contactParameters.push_back(binding->value);
                        else
                            result.incomplete = true;
                        continue;
                    }
                    const solver::SolutionSet family = solver::SolutionSet::finite(
                        {solutions.variables().begin(), solutions.variables().end()}, {branch});
                    const auto roots = solutionPointsInView(
                        family, integerExpression(0), parameterSymbol, kernel,
                        xMinimum, xMaximum, -1.0, 1.0);
                    for (const geometry::GeometryValue& rootValue : roots) {
                        if (const auto* root = std::get_if<geometry::ExactPoint2D>(&rootValue))
                            contactParameters.push_back(root->x);
                    }
                }
                for (const Expr& parameter : contactParameters) {
                    Expr candidateSlope = symbolic::substituteSymbol(
                        slope, parameterSymbol, parameter);
                    Expr candidateIntercept = symbolic::substituteSymbol(
                        intercept, parameterSymbol, parameter);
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
                return result; // 垂直な結果はf(x)として表せない。
            addEquation(exactSubtract(
                slopeExpression, parallel->direction.slope, builtins));
            continue;
        }
        if (const auto* perpendicular = std::get_if<LinearPerpendicularConstraint>(&constraint)) {
            if (perpendicular->direction.vertical) {
                addEquation(slopeExpression); // 水平線：y=const。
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



struct CompiledTangentFormula final {
    plot::PlotProgram program;
    Expr expression;
    expression::Symbol variable;
    std::size_t supportIdentity = 0;
};

using ThreeConstraintOperand =
    std::variant<geometry::CircleThreeConstraint, CompiledTangentFormula>;

// CircleThreeConstraintsの意味論はここで一度だけ式系へlowerする。
// 個別fast pathは候補生成器に留め，最終的な解の意味（半径正，重複接点，
// support circle自身の除外）はこのIRとvalidatorへ集約する。
struct CircleConstraintContactVariable final {
    std::size_t operandIndex = 0;
    std::size_t supportIdentity = 0;
    Expr expression;
    expression::Symbol symbol;
};

enum class CircleConstraintSideConditionKind : std::uint8_t {
    PositiveRadiusSquared,
    DistinctContactParameters,
    ExcludeSupportCircle
};

// 方程式を多項式化するための平方操作などで失われる幾何学的意味を，
// solver固有ロジックではなくIR上の明示的なside conditionとして保持する。
// exact / numericの両経路が同じcondition setを検証することを目的とする。
struct CircleConstraintSideCondition final {
    CircleConstraintSideConditionKind kind =
        CircleConstraintSideConditionKind::PositiveRadiusSquared;
    std::size_t firstOperand = std::numeric_limits<std::size_t>::max();
    std::size_t secondOperand = std::numeric_limits<std::size_t>::max();
};

struct CircleConstraintSupportCircle final {
    std::size_t operandIndex = 0;
    geometry::ExactCircle2D circle;
};

struct CircleConstraintSystem final {
    Expr centerX;
    Expr centerY;
    Expr radiusSquared;
    expression::Symbol centerXSymbol;
    expression::Symbol centerYSymbol;
    expression::Symbol radiusSquaredSymbol;
    std::vector<expression::Symbol> unknowns;
    std::vector<Expr> equations;
    std::vector<CircleConstraintContactVariable> contacts;
    std::vector<CircleConstraintSupportCircle> supportCircles;
    std::vector<CircleConstraintSideCondition> sideConditions;
    std::size_t formulaCount = 0;
    std::size_t maximumFormulaDegree = 0;
    bool algebraic = true;
};

enum class ExactCircleSystemStatus : std::uint8_t {
    NotApplicable,
    Complete,
    Unresolved
};

struct ExactCircleSystemResult final {
    ExactCircleSystemStatus status = ExactCircleSystemStatus::NotApplicable;
    std::vector<geometry::GeometryValue> candidates;
};

[[nodiscard]] Expr canonicalCircleScalar(Expr value, kernel::KernelSession& kernel) {
    if (auto canonical = geometry::canonicalQuadraticSurdExpression(
            value, kernel.builtinRegistry()))
        value = std::move(*canonical);
    try {
        value = kernel.evaluate(formatting::formatExpr(value));
    }
    catch (...) {
        // canonicalizationは能力拡張であり，元のexact式を失わせない。
    }
    if (auto canonical = geometry::canonicalQuadraticSurdExpression(
            value, kernel.builtinRegistry()))
        value = std::move(*canonical);
    return value;
}

[[nodiscard]] bool exactScalarEqual(
    Expr lhs,
    Expr rhs,
    kernel::KernelSession& kernel) {
    if (lhs == rhs)
        return true;
    Expr difference = exactSubtract(
        canonicalCircleScalar(std::move(lhs), kernel),
        canonicalCircleScalar(std::move(rhs), kernel),
        kernel.builtinRegistry());
    difference = canonicalCircleScalar(std::move(difference), kernel);
    return exactZero(difference);
}

[[nodiscard]] const geometry::GeometryValue* circleConstraintSupportValue(
    const geometry::CircleThreeConstraint& constraint,
    const geometry::GeometrySession& geometrySession) {
    if (const auto* tangent = std::get_if<geometry::CircleTangentConstraint>(&constraint)) {
        const GeometryObject* object = geometrySession.find(tangent->object);
        if (!object || object->evaluation.status != GeometryEvaluationStatus::Defined
            || !object->evaluation.value)
            return nullptr;
        return &*object->evaluation.value;
    }
    if (const auto* transient =
            std::get_if<geometry::CircleTangentGeometryConstraint>(&constraint))
        return &transient->support;
    return nullptr;
}

[[nodiscard]] std::optional<CircleConstraintSystem> lowerCircleConstraintSystem(
    const std::array<ThreeConstraintOperand, 3>& constraints,
    const geometry::GeometrySession& geometrySession,
    kernel::KernelSession& kernel,
    std::uint64_t requestId) {
    const auto& builtins = kernel.builtinRegistry();
    const std::string suffix = std::to_string(requestId);
    const auto makeSymbol = [&](std::string_view prefix) -> std::pair<Expr, expression::Symbol> {
        Expr value = kernel.parseExpression(std::string{prefix} + suffix);
        if (!value.isSymbol())
            throw ProtocolError{"Could not allocate internal circle-constraint symbol"};
        return {value, value.asSymbol()};
    };

    auto [hx, hxSymbol] = makeSymbol("mmpCircleHx");
    auto [ky, kySymbol] = makeSymbol("mmpCircleKy");
    auto [r2, r2Symbol] = makeSymbol("mmpCircleR2");
    CircleConstraintSystem system{
        hx, ky, r2,
        hxSymbol, kySymbol, r2Symbol,
        {hxSymbol, kySymbol, r2Symbol}, {}, {}, {}, {},
        0, 0, true};
    system.sideConditions.push_back(CircleConstraintSideCondition{
        CircleConstraintSideConditionKind::PositiveRadiusSquared});

    std::size_t tangentOrdinal = 0;
    for (std::size_t index = 0; index < constraints.size(); ++index) {
        const ThreeConstraintOperand& operand = constraints[index];
        if (const auto* formula = std::get_if<CompiledTangentFormula>(&operand)) {
            ++system.formulaCount;
            const auto polynomial = symbolic::toExpressionPolynomial(
                formula->expression, formula->variable,
                builtins, kernel.mathRegistry(), kernel.angleSemantics(),
                {.maximumDegree = 16, .maximumTerms = 256});
            if (!polynomial) {
                system.algebraic = false;
                continue;
            }
            system.maximumFormulaDegree = std::max(
                system.maximumFormulaDegree, polynomial->degree());

            Expr t = kernel.parseExpression(
                "mmpCircleT" + suffix + "_" + std::to_string(tangentOrdinal++));
            if (!t.isSymbol())
                throw ProtocolError{"Could not allocate circle tangent parameter"};
            const expression::Symbol tSymbol = t.asSymbol();
            system.unknowns.push_back(tSymbol);
            system.contacts.push_back(CircleConstraintContactVariable{
                index, formula->supportIdentity, t, tSymbol});

            Expr value = symbolic::substituteSymbol(
                formula->expression, formula->variable, t);
            Expr derivative = symbolic::differentiateExpression(
                formula->expression, formula->variable,
                builtins, kernel.mathRegistry(), kernel.angleSemantics());
            derivative = symbolic::substituteSymbol(
                derivative, formula->variable, t);

            // radius vectorと接線方向の直交条件。
            system.equations.push_back(exactAdd(
                exactSubtract(t, hx, builtins),
                exactMultiply(
                    exactSubtract(value, ky, builtins),
                    derivative, builtins),
                builtins));

            Expr dx = exactSubtract(t, hx, builtins);
            Expr dy = exactSubtract(std::move(value), ky, builtins);
            system.equations.push_back(exactSubtract(
                exactAdd(
                    exactSquare(std::move(dx), builtins),
                    exactSquare(std::move(dy), builtins),
                    builtins),
                r2, builtins));
            continue;
        }

        const auto* constraint = std::get_if<geometry::CircleThreeConstraint>(&operand);
        if (!constraint)
            return std::nullopt;

        if (const auto* pointConstraint =
                std::get_if<geometry::CirclePointConstraint>(constraint)) {
            const GeometryObject* object = geometrySession.find(pointConstraint->point);
            const auto* point = object
                    && object->evaluation.status == GeometryEvaluationStatus::Defined
                    && object->evaluation.value
                ? std::get_if<geometry::ExactPoint2D>(&*object->evaluation.value)
                : nullptr;
            if (!point)
                return std::nullopt;
            Expr px = canonicalCircleScalar(point->x, kernel);
            Expr py = canonicalCircleScalar(point->y, kernel);
            Expr dx = exactSubtract(hx, std::move(px), builtins);
            Expr dy = exactSubtract(ky, std::move(py), builtins);
            system.equations.push_back(exactSubtract(
                exactAdd(
                    exactSquare(std::move(dx), builtins),
                    exactSquare(std::move(dy), builtins),
                    builtins),
                r2, builtins));
            continue;
        }

        if (const auto* radius = std::get_if<geometry::CircleRadiusConstraint>(constraint)) {
            Expr exactRadius = canonicalCircleScalar(radius->radius, kernel);
            system.equations.push_back(exactSubtract(
                r2, exactSquare(std::move(exactRadius), builtins), builtins));
            continue;
        }

        const geometry::GeometryValue* support =
            circleConstraintSupportValue(*constraint, geometrySession);
        if (!support)
            return std::nullopt;

        if (const auto* line = std::get_if<geometry::ExactLine2D>(support)) {
            Expr x0 = canonicalCircleScalar(line->first.x, kernel);
            Expr y0 = canonicalCircleScalar(line->first.y, kernel);
            Expr x1 = canonicalCircleScalar(line->second.x, kernel);
            Expr y1 = canonicalCircleScalar(line->second.y, kernel);
            Expr a = exactSubtract(y0, y1, builtins);
            Expr b = exactSubtract(x1, x0, builtins);
            Expr c = exactSubtract(
                exactMultiply(x0, y1, builtins),
                exactMultiply(x1, y0, builtins), builtins);
            Expr signedDistance = exactAdd(
                exactAdd(
                    exactMultiply(a, hx, builtins),
                    exactMultiply(b, ky, builtins),
                    builtins),
                c, builtins);
            Expr normSquared = exactAdd(
                exactSquare(a, builtins), exactSquare(b, builtins), builtins);
            system.equations.push_back(exactSubtract(
                exactSquare(std::move(signedDistance), builtins),
                exactMultiply(r2, std::move(normSquared), builtins), builtins));
            continue;
        }

        if (const auto* circle = std::get_if<geometry::ExactCircle2D>(support)) {
            geometry::ExactCircle2D exactCircle{
                {canonicalCircleScalar(circle->center.x, kernel),
                 canonicalCircleScalar(circle->center.y, kernel)},
                canonicalCircleScalar(circle->radiusSquared, kernel)};
            system.supportCircles.push_back(CircleConstraintSupportCircle{index, exactCircle});
            system.sideConditions.push_back(CircleConstraintSideCondition{
                CircleConstraintSideConditionKind::ExcludeSupportCircle, index});
            Expr dx = exactSubtract(hx, exactCircle.center.x, builtins);
            Expr dy = exactSubtract(ky, exactCircle.center.y, builtins);
            Expr distanceSquared = exactAdd(
                exactSquare(std::move(dx), builtins),
                exactSquare(std::move(dy), builtins), builtins);
            // (d^2-r^2-R^2)^2=4r^2R^2 は外接・内接を同じexact多項式で表す。
            // coincident circleはside conditionで除外する。
            Expr radialResidual = exactSubtract(
                exactSubtract(std::move(distanceSquared), r2, builtins),
                exactCircle.radiusSquared, builtins);
            system.equations.push_back(exactSubtract(
                exactSquare(std::move(radialResidual), builtins),
                exactMultiply(
                    integerExpression(4),
                    exactMultiply(r2, exactCircle.radiusSquared, builtins),
                    builtins),
                builtins));
            continue;
        }
        return std::nullopt;
    }

    for (std::size_t first = 0; first < system.contacts.size(); ++first) {
        const auto& left = system.contacts[first];
        if (left.supportIdentity == 0)
            continue;
        for (std::size_t second = first + 1; second < system.contacts.size(); ++second) {
            const auto& right = system.contacts[second];
            if (right.supportIdentity != left.supportIdentity)
                continue;
            system.sideConditions.push_back(CircleConstraintSideCondition{
                CircleConstraintSideConditionKind::DistinctContactParameters,
                left.operandIndex, right.operandIndex});
        }
    }

    // 非多項式Functionも同じIRへlower済みだが，exact algebraic solverの対象ではない。
    // numeric solverは元のoperandから別途lowerし，同じside-condition意味論を使う。
    return system;
}

[[nodiscard]] const CircleConstraintContactVariable* findCircleContact(
    const CircleConstraintSystem& system,
    std::size_t operandIndex) {
    const auto found = std::find_if(
        system.contacts.begin(), system.contacts.end(),
        [&](const CircleConstraintContactVariable& contact) {
            return contact.operandIndex == operandIndex;
        });
    return found == system.contacts.end() ? nullptr : &*found;
}

[[nodiscard]] const geometry::ExactCircle2D* findCircleSupport(
    const CircleConstraintSystem& system,
    std::size_t operandIndex) {
    const auto found = std::find_if(
        system.supportCircles.begin(), system.supportCircles.end(),
        [&](const CircleConstraintSupportCircle& support) {
            return support.operandIndex == operandIndex;
        });
    return found == system.supportCircles.end() ? nullptr : &found->circle;
}

[[nodiscard]] bool exactCircleCandidateSideConditions(
    const CircleConstraintSystem& system,
    const solver::SolutionBranch& branch,
    Expr centerX,
    Expr centerY,
    Expr radiusSquared,
    kernel::KernelSession& kernel) {
    centerX = canonicalCircleScalar(std::move(centerX), kernel);
    centerY = canonicalCircleScalar(std::move(centerY), kernel);
    radiusSquared = canonicalCircleScalar(std::move(radiusSquared), kernel);

    for (const CircleConstraintSideCondition& condition : system.sideConditions) {
        switch (condition.kind) {
        case CircleConstraintSideConditionKind::PositiveRadiusSquared: {
            if (auto algebraic = symbolic::exactAlgebraicValue(
                    radiusSquared, kernel.builtinRegistry(), kernel.mathRegistry())) {
                const auto zero = symbolic::AlgebraicNumber::fromRational(
                    numeric::Rational{numeric::BigInt{0}});
                const auto order = zero ? algebraic->exactRealCompare(*zero) : std::nullopt;
                if (!order || *order != symbolic::AlgebraicOrder::Greater)
                    return false;
                break;
            }
            const auto radiusApproximation = approximateReal(radiusSquared, kernel);
            if (!radiusApproximation || !std::isfinite(*radiusApproximation)
                || *radiusApproximation <= 0.0)
                return false;
            break;
        }
        case CircleConstraintSideConditionKind::DistinctContactParameters: {
            const auto* left = findCircleContact(system, condition.firstOperand);
            const auto* right = findCircleContact(system, condition.secondOperand);
            if (!left || !right
                || !findBinding(branch, left->symbol)
                || !findBinding(branch, right->symbol))
                return false;
            Expr leftValue = canonicalCircleScalar(
                resolveBranchBinding(branch, left->symbol), kernel);
            Expr rightValue = canonicalCircleScalar(
                resolveBranchBinding(branch, right->symbol), kernel);
            if (exactScalarEqual(leftValue, rightValue, kernel))
                return false;
            // 接点parameterが近接していても代数的に異なれば別の接触。
            // binary64の固定閾値で棄却すると真の解を失う。
            Expr difference = canonicalCircleScalar(
                exactSubtract(leftValue, rightValue, kernel.builtinRegistry()), kernel);
            if (auto algebraic = symbolic::exactAlgebraicValue(
                    difference, kernel.builtinRegistry(), kernel.mathRegistry())) {
                const auto zero = symbolic::AlgebraicNumber::fromRational(
                    numeric::Rational{numeric::BigInt{0}});
                const auto order = zero ? algebraic->exactRealCompare(*zero) : std::nullopt;
                if (!order || *order == symbolic::AlgebraicOrder::Equal)
                    return false;
                break;
            }
            const auto l = approximateReal(leftValue, kernel);
            const auto r = approximateReal(rightValue, kernel);
            if (!l || !r || !std::isfinite(*l) || !std::isfinite(*r))
                return false;
            const double scale = std::max({1.0, std::abs(*l), std::abs(*r)});
            // exactに差を証明できないほど近い場合は，偽の二重点接触を採用しない。
            if (std::abs(*l - *r) <= 1.0e-12 * scale)
                return false;
            break;
        }
        case CircleConstraintSideConditionKind::ExcludeSupportCircle: {
            const auto* support = findCircleSupport(system, condition.firstOperand);
            if (!support)
                return false;
            if (exactScalarEqual(centerX, support->center.x, kernel)
                && exactScalarEqual(centerY, support->center.y, kernel)
                && exactScalarEqual(radiusSquared, support->radiusSquared, kernel))
                return false;
            break;
        }
        }
    }
    return true;
}

[[nodiscard]] bool numericCircleCandidateSideConditions(
    const CircleConstraintSystem& system,
    const NumericCircleCandidate& candidate,
    kernel::KernelSession& kernel) {
    for (const CircleConstraintSideCondition& condition : system.sideConditions) {
        switch (condition.kind) {
        case CircleConstraintSideConditionKind::PositiveRadiusSquared:
            if (!std::isfinite(candidate.radius) || !(candidate.radius > 0.0))
                return false;
            break;
        case CircleConstraintSideConditionKind::DistinctContactParameters: {
            if (condition.firstOperand >= candidate.contacts.size()
                || condition.secondOperand >= candidate.contacts.size())
                return false;
            const NumericCircleContact& left = candidate.contacts[condition.firstOperand];
            const NumericCircleContact& right = candidate.contacts[condition.secondOperand];
            if (!std::isfinite(left.formulaParameter)
                || !std::isfinite(right.formulaParameter))
                return false;
            const double scale = std::max({
                1.0,
                std::abs(left.formulaParameter),
                std::abs(right.formulaParameter)});
            const double tolerance = std::max(
                8.0 * candidate.uncertainty,
                2.0e-9 * scale);
            if (std::abs(left.formulaParameter - right.formulaParameter) <= tolerance)
                return false;
            break;
        }
        case CircleConstraintSideConditionKind::ExcludeSupportCircle: {
            const auto* support = findCircleSupport(system, condition.firstOperand);
            if (!support)
                return false;
            const auto sx = approximateReal(support->center.x, kernel);
            const auto sy = approximateReal(support->center.y, kernel);
            const auto sr2 = approximateReal(support->radiusSquared, kernel);
            if (!sx || !sy || !sr2 || !std::isfinite(*sx) || !std::isfinite(*sy)
                || !std::isfinite(*sr2) || *sr2 < 0.0)
                return false;
            const double candidateR2 = candidate.radius * candidate.radius;
            const double scale = std::max({
                1.0,
                std::abs(candidate.centerX), std::abs(candidate.centerY), std::abs(candidateR2),
                std::abs(*sx), std::abs(*sy), std::abs(*sr2)});
            const double tolerance = std::max(
                8.0 * candidate.uncertainty,
                2.0e-9 * scale);
            if (std::abs(candidate.centerX - *sx) <= tolerance
                && std::abs(candidate.centerY - *sy) <= tolerance
                && std::abs(candidateR2 - *sr2) <= tolerance)
                return false;
            break;
        }
        }
    }
    return true;
}

[[nodiscard]] bool sameExactCircleCandidate(
    const geometry::ExactCircle2D& lhs,
    const geometry::ExactCircle2D& rhs,
    kernel::KernelSession& kernel) {
    return exactScalarEqual(lhs.center.x, rhs.center.x, kernel)
        && exactScalarEqual(lhs.center.y, rhs.center.y, kernel)
        && exactScalarEqual(lhs.radiusSquared, rhs.radiusSquared, kernel);
}

// 共通IRを意味論のsource of truthとした上でのexact optimizer。
// 同一の二次Functionへ異なる2点で接する場合だけ，一般Groebner系を一変数Kへ
// 縮約する。返した候補は後段の共通validatorへ必ず通し，この関数自身は
// support circle除外・dedup等の意味論を持たない。

// f(x)=a(x-s)^2+v とすると，二重接触円の中心は必ず (s,v+K) にあり，
//   q^2 = K/a - 1/(2a^2),   r^2 = K/a - 1/(4a^2)
// で接点は x=s±q。第三拘束はKだけの多項式へ変換できる。
[[nodiscard]] std::optional<std::vector<geometry::GeometryValue>>
optimizeRepeatedQuadraticTangentSystem(
    const std::array<ThreeConstraintOperand, 3>& constraints,
    const geometry::GeometrySession& geometrySession,
    kernel::KernelSession& kernel,
    std::uint64_t requestId) {
    std::array<const CompiledTangentFormula*, 2> formulas{};
    std::size_t formulaCount = 0;
    const geometry::CircleThreeConstraint* thirdConstraint = nullptr;

    for (const ThreeConstraintOperand& operand : constraints) {
        if (const auto* formula = std::get_if<CompiledTangentFormula>(&operand)) {
            if (formulaCount >= formulas.size())
                return std::nullopt;
            formulas[formulaCount++] = formula;
            continue;
        }
        const auto* geometryConstraint = std::get_if<geometry::CircleThreeConstraint>(&operand);
        if (!geometryConstraint || thirdConstraint)
            return std::nullopt;
        thirdConstraint = geometryConstraint;
    }
    if (formulaCount != 2 || !thirdConstraint
        || formulas[0]->supportIdentity == 0
        || formulas[0]->supportIdentity != formulas[1]->supportIdentity
        || !formulas[0]->variable.sameIdentity(formulas[1]->variable))
        return std::nullopt;

    const auto& builtins = kernel.builtinRegistry();
    const auto polynomial = symbolic::toExpressionPolynomial(
        formulas[0]->expression, formulas[0]->variable,
        builtins, kernel.mathRegistry(), kernel.angleSemantics(),
        {.maximumDegree = 2, .maximumTerms = 16});
    if (!polynomial || polynomial->degree() != 2)
        return std::nullopt;

    const auto a = exactRationalValue(polynomial->coefficient(2));
    const auto b = exactRationalValue(polynomial->coefficient(1));
    const auto c = exactRationalValue(polynomial->coefficient(0));
    if (!a || !b || !c || a->isZero())
        return std::nullopt;

    using numeric::BigInt;
    using numeric::Rational;
    const Rational one{BigInt{1}};
    const Rational two{BigInt{2}};
    const Rational four{BigInt{4}};
    const Rational s = -*b / (two * *a);
    const Rational v = *c - (*b * *b) / (four * *a);
    const Rational inv2a = one / (two * *a);
    const Rational inv4a2 = one / (four * *a * *a);
    const Rational inv2a2 = one / (two * *a * *a);

    const auto tangentSupport = [&]() -> const geometry::GeometryValue* {
        if (const auto* tangent = std::get_if<geometry::CircleTangentConstraint>(thirdConstraint)) {
            const GeometryObject* object = geometrySession.find(tangent->object);
            if (!object || object->evaluation.status != GeometryEvaluationStatus::Defined
                || !object->evaluation.value)
                return nullptr;
            return &*object->evaluation.value;
        }
        if (const auto* transient =
                std::get_if<geometry::CircleTangentGeometryConstraint>(thirdConstraint))
            return &transient->support;
        return nullptr;
    };

    std::vector<geometry::GeometryValue> result;
    const auto appendK = [&](Expr k) {
        Expr kOverA = exactDivide(k, exactRationalExpression(*a), builtins);
        Expr qSquared = exactSubtract(kOverA, exactRationalExpression(inv2a2), builtins);
        Expr radiusSquared = exactSubtract(kOverA, exactRationalExpression(inv4a2), builtins);

        const auto q2Approx = approximateReal(qSquared, kernel);
        const auto r2Approx = approximateReal(radiusSquared, kernel);
        if (!q2Approx || !r2Approx || !std::isfinite(*q2Approx) || !std::isfinite(*r2Approx)
            || *q2Approx <= 0.0 || *r2Approx <= 0.0)
            return;

        Expr centerY = exactAdd(exactRationalExpression(v), std::move(k), builtins);
        if (auto canonical = geometry::canonicalQuadraticSurdExpression(centerY, builtins))
            centerY = std::move(*canonical);
        if (auto canonical = geometry::canonicalQuadraticSurdExpression(radiusSquared, builtins))
            radiusSquared = std::move(*canonical);

        result.emplace_back(geometry::ExactCircle2D{
            {exactRationalExpression(s), std::move(centerY)}, std::move(radiusSquared)});
    };

    if (const auto* pointConstraint =
            std::get_if<geometry::CirclePointConstraint>(thirdConstraint)) {
        const GeometryObject* pointObject = geometrySession.find(pointConstraint->point);
        const auto* point = pointObject
                && pointObject->evaluation.status == GeometryEvaluationStatus::Defined
                && pointObject->evaluation.value
            ? std::get_if<geometry::ExactPoint2D>(&*pointObject->evaluation.value)
            : nullptr;
        if (!point)
            return std::nullopt;
        const auto px = exactRationalValue(point->x);
        const auto py = exactRationalValue(point->y);
        if (!px || !py)
            return std::nullopt;

        const Rational xOffset = *px - s;
        const Rational yOffset = *py - v;
        const Rational radicand = yOffset / *a - xOffset * xOffset;
        if (radicand.numerator().isNegative())
            return std::vector<geometry::GeometryValue>{};
        const Rational baseK = yOffset + inv2a;
        Expr root = Expr::call(
            builtins.symbol(evaluation::BuiltinId::Sqrt),
            {exactRationalExpression(radicand)});
        appendK(exactSubtract(exactRationalExpression(baseK), root, builtins));
        if (!radicand.isZero())
            appendK(exactAdd(exactRationalExpression(baseK), root, builtins));
    }
    else if (const auto* radius =
            std::get_if<geometry::CircleRadiusConstraint>(thirdConstraint)) {
        // r^2=K/a-1/(4a^2) => K=a*r^2+1/(4a)
        Expr radiusSquared = exactSquare(radius->radius, builtins);
        Expr k = exactAdd(
            exactMultiply(exactRationalExpression(*a), std::move(radiusSquared), builtins),
            exactDivide(exactRationalExpression(one),
                        exactRationalExpression(four * *a), builtins),
            builtins);
        appendK(std::move(k));
    }
    else {
        const geometry::GeometryValue* support = tangentSupport();
        if (!support)
            return std::nullopt;

        const Expr kExpression = kernel.parseExpression(
            "mmpQuadraticCircleK" + std::to_string(requestId));
        if (!kExpression.isSymbol())
            throw ProtocolError{"Could not allocate quadratic-circle reduction symbol"};
        const expression::Symbol kSymbol = kExpression.asSymbol();
        Expr centerY = exactAdd(exactRationalExpression(v), kExpression, builtins);
        Expr radiusSquared = exactSubtract(
            exactDivide(kExpression, exactRationalExpression(*a), builtins),
            exactRationalExpression(inv4a2), builtins);
        Expr residual = integerExpression(0);

        if (const auto* line = std::get_if<geometry::ExactLine2D>(support)) {
            Expr lineA = exactSubtract(line->first.y, line->second.y, builtins);
            Expr lineB = exactSubtract(line->second.x, line->first.x, builtins);
            Expr lineC = exactSubtract(
                exactMultiply(line->first.x, line->second.y, builtins),
                exactMultiply(line->second.x, line->first.y, builtins), builtins);
            Expr signedDistance = exactAdd(
                exactAdd(
                    exactMultiply(lineA, exactRationalExpression(s), builtins),
                    exactMultiply(lineB, std::move(centerY), builtins), builtins),
                lineC, builtins);
            Expr normalSquared = exactAdd(
                exactSquare(lineA, builtins), exactSquare(lineB, builtins), builtins);
            residual = exactSubtract(
                exactSquare(std::move(signedDistance), builtins),
                exactMultiply(std::move(radiusSquared), std::move(normalSquared), builtins),
                builtins);
        }
        else if (const auto* circle = std::get_if<geometry::ExactCircle2D>(support)) {
            const geometry::ExactCircle2D exactCircle{
                {canonicalCircleScalar(circle->center.x, kernel),
                 canonicalCircleScalar(circle->center.y, kernel)},
                canonicalCircleScalar(circle->radiusSquared, kernel)};
            // support Circle 自身も同じ repeated-quadratic family に属する場合は，
            // algebraic coefficient を含む4次式へ膨らませない。family parameter K0 を
            // exact に復元すると，他の接円は
            //   K=(a*K0+1 ± sqrt[4*a*K0-1])/a
            // で直接得られる。x^2,x^2,Circle の典型ケースではこれにより
            // decimal由来Rationalへのfallbackを完全に避けられる。
            Expr supportXOffset = exactSubtract(exactCircle.center.x, exactRationalExpression(s), builtins);
            Expr k0 = exactSubtract(exactCircle.center.y, exactRationalExpression(v), builtins);
            Expr expectedSupportRadiusSquared = exactSubtract(
                exactDivide(k0, exactRationalExpression(*a), builtins),
                exactRationalExpression(inv4a2), builtins);
            Expr familyRadiusResidual = exactSubtract(
                exactCircle.radiusSquared, expectedSupportRadiusSquared, builtins);
            const auto canonicalX = geometry::canonicalQuadraticSurdExpression(
                supportXOffset, builtins);
            const auto canonicalRadiusResidual = geometry::canonicalQuadraticSurdExpression(
                familyRadiusResidual, builtins);
            if (canonicalX && canonicalRadiusResidual
                && exactZero(*canonicalX) && exactZero(*canonicalRadiusResidual)) {
                Expr aK0 = exactMultiply(exactRationalExpression(*a), k0, builtins);
                Expr familyDiscriminant = exactSubtract(
                    exactMultiply(integerExpression(4), aK0, builtins),
                    integerExpression(1), builtins);
                if (auto canonical = geometry::canonicalQuadraticSurdExpression(
                        familyDiscriminant, builtins))
                    familyDiscriminant = std::move(*canonical);
                const auto discriminantApprox = approximateReal(familyDiscriminant, kernel);
                if (!discriminantApprox || !std::isfinite(*discriminantApprox)
                    || *discriminantApprox < 0.0)
                    return std::vector<geometry::GeometryValue>{};

                Expr familyRoot = geometry::canonicalQuadraticSurdSquareRootExpression(
                    familyDiscriminant, builtins, kernel.mathRegistry()).value_or(
                        Expr::call(
                            builtins.symbol(evaluation::BuiltinId::Sqrt),
                            {familyDiscriminant}));
                Expr base = exactAdd(std::move(aK0), integerExpression(1), builtins);
                appendK(exactDivide(
                    exactSubtract(base, familyRoot, builtins),
                    exactRationalExpression(*a), builtins));
                appendK(exactDivide(
                    exactAdd(std::move(base), std::move(familyRoot), builtins),
                    exactRationalExpression(*a), builtins));

                std::sort(result.begin(), result.end(), [&](const auto& lhs, const auto& rhs) {
                    const auto* left = std::get_if<geometry::ExactCircle2D>(&lhs);
                    const auto* right = std::get_if<geometry::ExactCircle2D>(&rhs);
                    const auto lr = left ? approximateReal(left->radiusSquared, kernel) : std::nullopt;
                    const auto rr = right ? approximateReal(right->radiusSquared, kernel) : std::nullopt;
                    return lr && rr && *lr < *rr;
                });
                return result;
            }

            Expr dx = exactSubtract(exactRationalExpression(s), exactCircle.center.x, builtins);
            Expr dy = exactSubtract(std::move(centerY), exactCircle.center.y, builtins);
            Expr distanceSquared = exactAdd(
                exactSquare(std::move(dx), builtins),
                exactSquare(std::move(dy), builtins), builtins);
            Expr radialResidual = exactSubtract(
                exactSubtract(std::move(distanceSquared), radiusSquared, builtins),
                exactCircle.radiusSquared, builtins);
            residual = exactSubtract(
                exactSquare(std::move(radialResidual), builtins),
                exactMultiply(
                    integerExpression(4),
                    exactMultiply(radiusSquared, exactCircle.radiusSquared, builtins),
                    builtins),
                builtins);
        }
        else {
            return std::nullopt;
        }

        const auto polynomialResidual = symbolic::toRationalPolynomial(
            residual, kSymbol, builtins, {.maximumDegree = 4, .maximumTerms = 64});
        if (!polynomialResidual)
            return std::nullopt;
        const Expr equation = Expr::call(
            builtins.symbol(evaluation::BuiltinId::Equal),
            {residual, integerExpression(0)});
        const solver::SolutionSet solutions = solver::solvePolynomialEquation(
            equation, kSymbol, builtins, kernel.mathRegistry(), kernel.angleSemantics());
        if (solutions.kind() == solver::SolutionSetKind::Empty)
            return std::vector<geometry::GeometryValue>{};
        if (solutions.kind() != solver::SolutionSetKind::Finite || !solutions.conditions().empty())
            return std::nullopt;
        for (const solver::SolutionBranch& branch : solutions.branches()) {
            if (!branch.unconditional() || !branch.freeVariables.empty())
                return std::nullopt;
            const solver::SolutionBinding* binding = findBinding(branch, kSymbol);
            if (!binding)
                return std::nullopt;
            appendK(binding->value);
        }
    }

    std::sort(result.begin(), result.end(), [&](const auto& lhs, const auto& rhs) {
        const auto* left = std::get_if<geometry::ExactCircle2D>(&lhs);
        const auto* right = std::get_if<geometry::ExactCircle2D>(&rhs);
        const auto lr = left ? approximateReal(left->radiusSquared, kernel) : std::nullopt;
        const auto rr = right ? approximateReal(right->radiusSquared, kernel) : std::nullopt;
        return lr && rr && *lr < *rr;
    });
    return result;
}



[[nodiscard]] ExactCircleSystemResult solveExactCircleConstraintSystem(
    const CircleConstraintSystem& system,
    kernel::KernelSession& kernel) {
    ExactCircleSystemResult result;
    if (!system.algebraic) {
        result.status = ExactCircleSystemStatus::NotApplicable;
        return result;
    }

    // interactive Groebnerを無制限に走らせない。これは意味論ではなくsolver budget。
    // 現行backendには時間budget/cancellationが無いため，5変数以上の一般系はここでは
    // 投げない。repeated quadratic等は前段optimizerが低次元化してから処理する。
    // IR自体は次数に依存せず同一であり，backendが強化された時はこの制限だけを緩める。
    if (system.unknowns.size() > 4
        || (system.formulaCount == 1 && system.maximumFormulaDegree > 6)
        || (system.formulaCount == 2 && system.maximumFormulaDegree > 3)
        || (system.formulaCount == 3 && system.maximumFormulaDegree > 2)) {
        result.status = ExactCircleSystemStatus::Unresolved;
        return result;
    }

    if (system.equations.size() != system.unknowns.size()) {
        result.status = ExactCircleSystemStatus::Unresolved;
        return result;
    }

    const auto& builtins = kernel.builtinRegistry();
    std::vector<Expr> normalizedEquations;
    normalizedEquations.reserve(system.equations.size());
    for (const Expr& equation : system.equations) {
        Expr normalized = canonicalCircleScalar(equation, kernel);
        if (!symbolic::toMultivariateRationalPolynomial(
                normalized, builtins,
                {.maximumDegree = 14, .maximumTerms = 4096})) {
            // 現行coreのGroebner backendはQ係数。IRは代数係数を保持したままなので，
            // NumberField対応が増えた時はここだけを拡張すればよい。
            result.status = ExactCircleSystemStatus::Unresolved;
            return result;
        }
        normalizedEquations.push_back(std::move(normalized));
    }

    std::vector<Expr> relations;
    relations.reserve(normalizedEquations.size());
    for (const Expr& equation : normalizedEquations)
        relations.push_back(Expr::call(
            builtins.symbol(evaluation::BuiltinId::Equal),
            {equation, integerExpression(0)}));

    const auto solutions = solver::solvePolynomialSystem(
        relations, system.unknowns, mathematics::NumericDomain::Real,
        builtins, kernel.mathRegistry(), kernel.angleSemantics());
    if (!solutions || solutions->kind() == solver::SolutionSetKind::Unresolved) {
        result.status = ExactCircleSystemStatus::Unresolved;
        return result;
    }
    if (solutions->kind() == solver::SolutionSetKind::Empty) {
        result.status = ExactCircleSystemStatus::Complete;
        return result;
    }
    if (solutions->kind() != solver::SolutionSetKind::Finite
        || !solutions->conditions().empty()) {
        result.status = ExactCircleSystemStatus::Unresolved;
        return result;
    }

    for (const solver::SolutionBranch& branch : solutions->branches()) {
        if (!branch.unconditional() || !branch.freeVariables.empty()
            || !findBinding(branch, system.centerXSymbol)
            || !findBinding(branch, system.centerYSymbol)
            || !findBinding(branch, system.radiusSquaredSymbol)) {
            result.status = ExactCircleSystemStatus::Unresolved;
            result.candidates.clear();
            return result;
        }

        Expr centerX = canonicalCircleScalar(
            resolveBranchBinding(branch, system.centerXSymbol), kernel);
        Expr centerY = canonicalCircleScalar(
            resolveBranchBinding(branch, system.centerYSymbol), kernel);
        Expr radiusSquared = canonicalCircleScalar(
            resolveBranchBinding(branch, system.radiusSquaredSymbol), kernel);
        if (!exactCircleCandidateSideConditions(
                system, branch, centerX, centerY, radiusSquared, kernel))
            continue;

        geometry::ExactCircle2D candidate{
            {std::move(centerX), std::move(centerY)}, std::move(radiusSquared)};
        bool duplicate = false;
        for (const geometry::GeometryValue& existingValue : result.candidates) {
            const auto* existing = std::get_if<geometry::ExactCircle2D>(&existingValue);
            if (existing && sameExactCircleCandidate(*existing, candidate, kernel)) {
                duplicate = true;
                break;
            }
        }
        if (!duplicate)
            result.candidates.emplace_back(std::move(candidate));
    }

    std::sort(result.candidates.begin(), result.candidates.end(), [&](const auto& lhs, const auto& rhs) {
        const auto* left = std::get_if<geometry::ExactCircle2D>(&lhs);
        const auto* right = std::get_if<geometry::ExactCircle2D>(&rhs);
        if (!left || !right)
            return false;
        const auto lr = approximateReal(left->radiusSquared, kernel);
        const auto rr = approximateReal(right->radiusSquared, kernel);
        return lr && rr && *lr < *rr;
    });
    result.status = ExactCircleSystemStatus::Complete;
    return result;
}

bool validateExactGeneratedCandidates(
    const CircleConstraintSystem& system,
    std::vector<geometry::GeometryValue>& candidates,
    kernel::KernelSession& kernel) {
    // optimizerの候補にも共通の半径・support circle・dedup規則を適用する。
    std::vector<geometry::GeometryValue> filtered;
    filtered.reserve(candidates.size());
    for (geometry::GeometryValue& value : candidates) {
        auto* circle = std::get_if<geometry::ExactCircle2D>(&value);
        if (!circle)
            continue;
        circle->center.x = canonicalCircleScalar(std::move(circle->center.x), kernel);
        circle->center.y = canonicalCircleScalar(std::move(circle->center.y), kernel);
        circle->radiusSquared = canonicalCircleScalar(std::move(circle->radiusSquared), kernel);
        // algebraic primitive系では半径正をexact orderで判定する。
        // exact solverの候補をdouble近似だけで採否判定しない。
        bool positiveRadius = false;
        if (auto algebraic = symbolic::exactAlgebraicValue(
                circle->radiusSquared, kernel.builtinRegistry(), kernel.mathRegistry())) {
            const auto zero = symbolic::AlgebraicNumber::fromRational(numeric::Rational{numeric::BigInt{0}});
            if (zero) {
                const auto order = algebraic->exactRealCompare(*zero);
                positiveRadius = order && *order == symbolic::AlgebraicOrder::Greater;
            }
        }
        else {
            const auto rr = approximateReal(circle->radiusSquared, kernel);
            positiveRadius = rr && std::isfinite(*rr) && *rr > 0.0;
        }
        if (!positiveRadius)
            continue;

        // Formula parameterを持たないprimitive systemでは，optimizerが返した円を
        // IRの元方程式すべてへexactに再代入する。branch列挙や平方化で生じた偽解は
        // この共通certification gateを通過できない。
        if (system.formulaCount == 0) {
            bool equationsSatisfied = true;
            for (const Expr& equation : system.equations) {
                Expr residual = symbolic::substituteSymbol(
                    equation, system.centerXSymbol, circle->center.x);
                residual = symbolic::substituteSymbol(
                    residual, system.centerYSymbol, circle->center.y);
                residual = symbolic::substituteSymbol(
                    residual, system.radiusSquaredSymbol, circle->radiusSquared);
                residual = canonicalCircleScalar(std::move(residual), kernel);
                if (!exactZero(residual)) {
                    equationsSatisfied = false;
                    break;
                }
            }
            if (!equationsSatisfied)
                continue;
        }

        bool coincident = false;
        for (const CircleConstraintSupportCircle& support : system.supportCircles) {
            if (sameExactCircleCandidate(*circle, support.circle, kernel)) {
                coincident = true;
                break;
            }
        }
        if (coincident)
            continue;
        bool duplicate = false;
        for (const geometry::GeometryValue& existingValue : filtered) {
            const auto* existing = std::get_if<geometry::ExactCircle2D>(&existingValue);
            if (existing && sameExactCircleCandidate(*existing, *circle, kernel)) {
                duplicate = true;
                break;
            }
        }
        if (!duplicate)
            filtered.push_back(std::move(value));
    }
    candidates = std::move(filtered);
    return true;
}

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
    kernel::KernelSession& kernel,
    std::size_t supportIdentity = 0) {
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
        return NumericCircleLineConstraint{a / norm, b / norm, c / norm, supportIdentity};
    }
    if (const auto* circle = std::get_if<geometry::ExactCircle2D>(&support)) {
        const auto x = approximateReal(circle->center.x, kernel);
        const auto y = approximateReal(circle->center.y, kernel);
        const auto radiusSquared = approximateReal(circle->radiusSquared, kernel);
        if (!x || !y || !radiusSquared || *radiusSquared <= 0.0)
            return std::nullopt;
        return NumericCircleCircleConstraint{*x, *y, std::sqrt(*radiusSquared), supportIdentity};
    }
    return std::nullopt;
}

[[nodiscard]] std::optional<NumericCircleConstraint> numericConstraint(
    const ThreeConstraintOperand& wrapped,
    const geometry::GeometrySession& geometrySession,
    kernel::KernelSession& kernel) {
    if (const auto* formula = std::get_if<CompiledTangentFormula>(&wrapped))
        return NumericCircleFormulaConstraint{
            formula->program, kernel.angleSemantics(), formula->supportIdentity};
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
    std::size_t supportIdentity = 0;
    if (const auto* tangent = std::get_if<geometry::CircleTangentConstraint>(constraint)) {
        const GeometryObject* object = geometrySession.find(tangent->object);
        if (!object || object->evaluation.status != GeometryEvaluationStatus::Defined
            || !object->evaluation.value)
            return std::nullopt;
        support = &*object->evaluation.value;
        supportIdentity = static_cast<std::size_t>(tangent->object);
    }
    else if (const auto* tangentGeometry =
            std::get_if<geometry::CircleTangentGeometryConstraint>(constraint)) {
        support = &tangentGeometry->support;
    }
    return support ? numericSupportConstraint(*support, kernel, supportIdentity) : std::nullopt;
}

[[nodiscard]] std::vector<geometry::GeometryValue> formulaGeometryIntersectionsValue(
    kernel::KernelSession& kernel,
    const geometry::GeometrySession& geometrySession,
    std::string_view formulaSource,
    std::string_view variableSource,
    const geometry::GeometryValue& geometryValue,
    double xMinimum,
    double xMaximum,
    double yMinimum,
    double yMaximum) {
    const Expr variableExpression = kernel.parseExpression(variableSource);
    if (!variableExpression.isSymbol())
        throw ProtocolError{"Formula intersection variable must be a symbol"};
    const expression::Symbol variable = variableExpression.asSymbol();

    const Expr formulaExpression = kernel.preparePlotExpression(formulaSource, variable);
    const auto polynomial = symbolic::toExpressionPolynomial(
        formulaExpression, variable, kernel.builtinRegistry(), kernel.mathRegistry(),
        kernel.angleSemantics(), {.maximumDegree = 64, .maximumTerms = 256});

    // y=f(x) がaffineなら，一般Solveへ戻さずexact lineへlowerし，
    // GeometrySessionのline-line / line-circle算法をそのまま使う。
    if (polynomial && polynomial->degree() <= 1) {
        const auto transientLine = affineFormulaLine(kernel, formulaSource, variableSource);
        if (!transientLine)
            return {};
        const geometry::GeometryQueryResult exact = geometrySession.intersections(
            geometry::GeometryValue{*transientLine}, geometryValue);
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

    // 非affineでもpolynomial Formulaならrelation Exprを直接作る。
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
    if (const auto* line = std::get_if<geometry::ExactLine2D>(&geometryValue)) {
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
    else if (const auto* circle = std::get_if<geometry::ExactCircle2D>(&geometryValue)) {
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
    const GeometryObject* object = geometrySession.find(geometryId);
    if (!object || object->evaluation.status != GeometryEvaluationStatus::Defined
        || !object->evaluation.value)
        return {};
    return formulaGeometryIntersectionsValue(
        kernel, geometrySession, formulaSource, variableSource,
        *object->evaluation.value, xMinimum, xMaximum, yMinimum, yMaximum);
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
    // Geometry queryも通常Evaluatorと同じrequest-scoped budget/cancellationを共有する。
    // これによりAlgebraicNumber/Groebner等の深いexact backendまでMCEP Cancelが届く。
    evaluation::EvaluationBudget queryBudget{kernel_.evaluationLimits(), &cancellation};
    evaluation::EvaluationBudgetScope budgetScope{&queryBudget};
    try {
        if (cancellation.cancellationRequested())
            return makeErrorFrame(requestId, {
                ErrorCategory::Cancelled, "Cancelled", "Geometry query was cancelled"});
        PayloadReader reader{payload};
        const auto operation = static_cast<GeometryQueryOperation>(reader.readU8());

        std::vector<geometry::GeometryValue> candidates;
        std::uint16_t responseFlags = 0;
        if (operation == GeometryQueryOperation::FormulaMaximum
            || operation == GeometryQueryOperation::FormulaMinimum
            || operation == GeometryQueryOperation::FormulaExtremum
            || operation == GeometryQueryOperation::FormulaIsolated
            || operation == GeometryQueryOperation::FormulaHole
            || operation == GeometryQueryOperation::FormulaVerticalAsymptote
            || operation == GeometryQueryOperation::FormulaDiscontinuity
            || operation == GeometryQueryOperation::FormulaAsymptote) {
            const std::string expression = reader.readString();
            const std::string variable = reader.readString();
            const double xMinimum = reader.readF64();
            const double xMaximum = reader.readF64();
            const double yMinimum = reader.readF64();
            const double yMaximum = reader.readF64();
            reader.requireEnd();
            if (expression.empty() || variable.empty()
                || !std::isfinite(xMinimum) || !std::isfinite(xMaximum)
                || !std::isfinite(yMinimum) || !std::isfinite(yMaximum)
                || !(xMinimum < xMaximum) || !(yMinimum < yMaximum))
                throw ProtocolError{"Feature query requires a formula, variable, and finite increasing view"};
            bool incomplete = false;
            bool approximate = true;
            candidates = formulaFeaturePoints(
                kernel_, expression, variable, operation,
                xMinimum, xMaximum, yMinimum, yMaximum, cancellation, incomplete, approximate);
            if (cancellation.cancellationRequested())
                return makeErrorFrame(requestId, {
                    ErrorCategory::Cancelled, "Cancelled", "Feature query was cancelled"});
            if (operation == GeometryQueryOperation::FormulaIsolated
                || operation == GeometryQueryOperation::FormulaHole
                || operation == GeometryQueryOperation::FormulaVerticalAsymptote
                || operation == GeometryQueryOperation::FormulaDiscontinuity
                || operation == GeometryQueryOperation::FormulaAsymptote) {
                if (incomplete)
                    responseFlags |= 0x0008; // 点は厳密だが，定義域の網羅は不完全である。
            }
            else if (approximate) {
                responseFlags |= 0x0001; // 計算量を制限した数値的な精密化。厳密な定義域の分割が完全でも，有限の標本点からは他の極値がないことを証明できない。
                responseFlags |= 0x0002;
            }
            else if (incomplete) {
                responseFlags |= 0x0008; // 座標は厳密だが，列挙上限等で候補の網羅は未保証である。
            }
        }
        else if (operation == GeometryQueryOperation::FormulaPointAtX) {
            const std::string expressionSource = reader.readString();
            const std::string variableSource = reader.readString();
            const std::string coordinateSource = reader.readString();
            const double xMinimum = reader.readF64();
            const double xMaximum = reader.readF64();
            const double yMinimum = reader.readF64();
            const double yMaximum = reader.readF64();
            reader.requireEnd();
            if (expressionSource.empty() || variableSource.empty() || coordinateSource.empty()
                || !std::isfinite(xMinimum) || !std::isfinite(xMaximum)
                || !std::isfinite(yMinimum) || !std::isfinite(yMaximum)
                || !(xMinimum < xMaximum) || !(yMinimum < yMaximum))
                throw ProtocolError{"Point on curve requires a formula, coordinate, and finite view"};
            const Expr variable = kernel_.parseExpression(variableSource);
            if (!variable.isSymbol())
                throw ProtocolError{"Point on curve variable must be a symbol"};
            const Expr expression = kernel_.preparePlotExpression(
                expressionSource, variable.asSymbol(), &cancellation);
            const Expr x = kernel_.preparePlotExpression(
                coordinateSource, variable.asSymbol(), &cancellation);
            const Expr y = kernel_.evaluatePlotPoint(expression, variable.asSymbol(), x, &cancellation);
            const auto xApproximation = approximateReal(x, kernel_);
            const auto yApproximation = approximateReal(y, kernel_);
            if (xApproximation && yApproximation
                && inClosedRange(*xApproximation, xMinimum, xMaximum)
                && inClosedRange(*yApproximation, yMinimum, yMaximum)) {
                candidates.emplace_back(geometry::ExactPoint2D{x, y});
                if (!mathematics::inferValueFacts(x, kernel_.builtinRegistry(), kernel_.mathRegistry()).exact
                    || !mathematics::inferValueFacts(y, kernel_.builtinRegistry(), kernel_.mathRegistry()).exact)
                    responseFlags |= 0x0001; // 有限精度の入力を厳密な座標へ昇格させない。
            }
        }
        else if (operation == GeometryQueryOperation::FormulaIntersection) {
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
            bool approximate = false;
            bool incomplete = false;
            candidates = formulaIntersections(
                kernel_, firstExpression, secondExpression, variable,
                xMinimum, xMaximum, yMinimum, yMaximum, &approximate, &cancellation, &incomplete);
            if (approximate)
                responseFlags |= 0x0001 | 0x0002;
            else if (incomplete)
                responseFlags |= 0x0008;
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
        else if (operation == GeometryQueryOperation::ExplicitLineIntersection) {
            geometry::ExactLine2D explicitLine{
                {kernel_.parseExpression(reader.readString()), kernel_.parseExpression(reader.readString())},
                {kernel_.parseExpression(reader.readString()), kernel_.parseExpression(reader.readString())}};
            const auto targetKind = static_cast<LineSupportKind>(reader.readU8());

            std::optional<GeometryObjectId> targetObjectId;
            std::optional<std::pair<std::string, std::string>> targetFormula;
            if (targetKind == LineSupportKind::GeometryObject)
                targetObjectId = reader.readU64();
            else if (targetKind == LineSupportKind::Formula)
                targetFormula = std::pair{reader.readString(), reader.readString()};
            else
                throw ProtocolError{"Explicit-line intersection target must be geometry or Formula"};

            const double xMinimum = reader.readF64();
            const double xMaximum = reader.readF64();
            const double yMinimum = reader.readF64();
            const double yMaximum = reader.readF64();
            reader.requireEnd();
            if (!std::isfinite(xMinimum) || !std::isfinite(xMaximum)
                || !std::isfinite(yMinimum) || !std::isfinite(yMaximum)
                || !(xMinimum < xMaximum) || !(yMinimum < yMaximum))
                throw ProtocolError{"Explicit-line intersection requires finite increasing x/y ranges"};

            const geometry::GeometryValue explicitValue{explicitLine};
            if (targetObjectId) {
                firstId = *targetObjectId;
                const GeometryObject* object = geometry_.find(*targetObjectId);
                if (!object || object->evaluation.status != GeometryEvaluationStatus::Defined
                    || !object->evaluation.value)
                    return makeErrorFrame(requestId, queryError(
                        object ? geometry::GeometryQueryStatus::Unresolved
                               : geometry::GeometryQueryStatus::NotFound,
                        *targetObjectId));
                geometry::GeometryQueryResult exact = geometry_.intersections(
                    explicitValue, *object->evaluation.value);
                if (exact.status == geometry::GeometryQueryStatus::Success)
                    candidates = std::move(exact.candidates);
                else if (exact.status != geometry::GeometryQueryStatus::Success)
                    return makeErrorFrame(requestId, queryError(exact.status, *targetObjectId));
            }
            else {
                candidates = formulaGeometryIntersectionsValue(
                    kernel_, geometry_, targetFormula->first, targetFormula->second,
                    explicitValue, xMinimum, xMaximum, yMinimum, yMaximum);
            }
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
                    const Expr formulaExpression = kernel_.preparePlotExpression(
                        formulaSource, variable, &cancellation);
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
                constraints, geometry_, kernel_, requestId, xMinimum, xMaximum);
            candidates = solved.candidates;
            if (solved.degenerateFamilies)
                responseFlags |= 0x0004;
            if (solved.incomplete)
                responseFlags |= 0x0008;
        }
        else if (operation == GeometryQueryOperation::CircleCenterTangent) {
            firstId = reader.readU64();
            const auto supportKind = static_cast<LineSupportKind>(reader.readU8());
            std::optional<geometry::GeometryValue> support;
            std::optional<std::pair<std::string, std::string>> formulaSupport;
            if (supportKind == LineSupportKind::GeometryObject) {
                const GeometryObjectId supportId = reader.readU64();
                const GeometryObject* object = geometry_.find(supportId);
                if (!object || object->evaluation.status != GeometryEvaluationStatus::Defined
                    || !object->evaluation.value)
                    throw ProtocolError{"Tangent support is not defined"};
                if (!std::holds_alternative<geometry::ExactLine2D>(*object->evaluation.value)
                    && !std::holds_alternative<geometry::ExactCircle2D>(*object->evaluation.value))
                    throw ProtocolError{"Center+tangent support must be a Line or Circle"};
                support = *object->evaluation.value;
            }
            else if (supportKind == LineSupportKind::Formula) {
                formulaSupport = std::pair{reader.readString(), reader.readString()};
            }
            else if (supportKind == LineSupportKind::XAxis || supportKind == LineSupportKind::YAxis) {
                const bool xAxis = supportKind == LineSupportKind::XAxis;
                support = geometry::GeometryValue{geometry::ExactLine2D{
                    {integerExpression(0), integerExpression(0)},
                    xAxis
                        ? geometry::ExactPoint2D{integerExpression(1), integerExpression(0)}
                        : geometry::ExactPoint2D{integerExpression(0), integerExpression(1)}}};
            }
            else {
                throw ProtocolError{"Unknown center+tangent support kind"};
            }
            const double xMinimum = reader.readF64();
            const double xMaximum = reader.readF64();
            const double yMinimum = reader.readF64();
            const double yMaximum = reader.readF64();
            reader.requireEnd();
            if (!std::isfinite(xMinimum) || !std::isfinite(xMaximum)
                || !std::isfinite(yMinimum) || !std::isfinite(yMaximum)
                || !(xMinimum < xMaximum) || !(yMinimum < yMaximum))
                throw ProtocolError{"Circle search range must be finite and increasing"};

            if (formulaSupport) {
                const auto& [formulaSource, variableSource] = *formulaSupport;
                if (const auto line = affineFormulaLine(kernel_, formulaSource, variableSource)) {
                    const geometry::GeometryQueryResult result =
                        geometry_.circlesFromCenterAndTangent(
                            firstId, geometry::GeometryValue{*line});
                    if (!result)
                        return makeErrorFrame(requestId, queryError(result.status, firstId));
                    candidates = result.candidates;
                }
                else {
                    candidates = centerFormulaTangentCircles(
                        kernel_, geometry_, firstId, formulaSource, variableSource,
                        xMinimum, xMaximum, yMinimum, yMaximum);
                    responseFlags |= 0x0001;
                }
            }
            else {
                const geometry::GeometryQueryResult result =
                    geometry_.circlesFromCenterAndTangent(firstId, *support);
                if (!result)
                    return makeErrorFrame(requestId, queryError(result.status, firstId));
                candidates = result.candidates;
            }
        }
        else if (operation == GeometryQueryOperation::CircleThreeConstraints) {
            std::array<ThreeConstraintOperand, 3> constraints{
                geometry::CircleThreeConstraint{geometry::CircleRadiusConstraint{integerExpression(1)}},
                geometry::CircleThreeConstraint{geometry::CircleRadiusConstraint{integerExpression(1)}},
                geometry::CircleThreeConstraint{geometry::CircleRadiusConstraint{integerExpression(1)}}};
            // Formula tangentはwire上にGeometry object IDを持たないため，同一request内で
            // source+variableを照合してsupport identityを割り当てる。同じFunctionを
            // TT/TTTへ複数回指定した場合でも，各拘束は独立した接点parameterを持つ。
            std::vector<std::pair<std::string, std::string>> formulaSupports;
            bool invalidFixedRadius = false;
            bool unresolvedFixedRadius = false;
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
                case 2: {
                    Expr radius = kernel_.parseExpression(reader.readString());
                    // Radius拘束をr^2へlowerする前に符号を証明する。
                    // 負半径を二乗すると正半径の円が誤って作図されてしまう。
                    const auto positive = positiveFixedRadius(radius, kernel_);
                    if (!positive) unresolvedFixedRadius = true;
                    else if (!*positive) invalidFixedRadius = true;
                    constraints[index] = geometry::CircleThreeConstraint{
                        geometry::CircleRadiusConstraint{std::move(radius)}};
                    break;
                }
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
                    const Expr formulaExpression = kernel_.preparePlotExpression(
                        formulaSource, variableExpression.asSymbol(), &cancellation);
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
                    const auto support = std::find(
                        formulaSupports.begin(), formulaSupports.end(),
                        std::pair{formulaSource, variableSource});
                    std::size_t supportIdentity = 0;
                    if (support == formulaSupports.end()) {
                        formulaSupports.emplace_back(formulaSource, variableSource);
                        supportIdentity = formulaSupports.size();
                    }
                    else {
                        supportIdentity = static_cast<std::size_t>(support - formulaSupports.begin()) + 1;
                    }
                    constraints[index] = CompiledTangentFormula{
                        std::move(*compiled.program), formulaExpression,
                        variableExpression.asSymbol(), supportIdentity};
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
            if (invalidFixedRadius) {
                PayloadWriter writer;
                writer.writeU8(static_cast<std::uint8_t>(operation));
                writer.writeU32(0);
                return Frame{MessageType::GeometryQueryResult, 0x0004, requestId,
                    std::move(writer).takeBytes()};
            }
            if (unresolvedFixedRadius) {
                return makeErrorFrame(requestId, {
                    ErrorCategory::Geometry,
                    "Geometry.UnresolvedConstraint",
                    "The fixed circle radius could not be proved positive",
                    0});
            }
            bool solvedExactly = false;
            std::optional<CircleConstraintSystem> loweredSystem;

            // Formula tangentがaffineならwire decoding時点ですでにExactLine2Dへlower済みである。
            // その場合を含むPoint/Line/Circle/Radius-only queryは，重いCircleConstraintSystemの
            // Expr構築・再canonicalizeを先に行わずGeometrySessionへ直送する。
            // GeometrySession側がprimitive exact candidateの再認証まで所有するため，Serviceで
            // 同じ代数式をもう一度展開・AlgebraicNumber化する必要はない。
            std::array<geometry::CircleThreeConstraint, 3> geometryConstraints{
                geometry::CircleRadiusConstraint{integerExpression(1)},
                geometry::CircleRadiusConstraint{integerExpression(1)},
                geometry::CircleRadiusConstraint{integerExpression(1)}};
            bool allGeometryConstraints = true;
            for (std::size_t index = 0; index < constraints.size(); ++index) {
                const auto* constraint =
                    std::get_if<geometry::CircleThreeConstraint>(&constraints[index]);
                if (!constraint) {
                    allGeometryConstraints = false;
                    break;
                }
                geometryConstraints[index] = *constraint;
            }
            if (allGeometryConstraints) {
                geometry::GeometryQueryResult exact =
                    geometry_.circlesFromThreeConstraints(geometryConstraints);
                if (exact.status == geometry::GeometryQueryStatus::Success) {
                    candidates = std::move(exact.candidates);
                    solvedExactly = true;
                }
                else if (exact.status == geometry::GeometryQueryStatus::Degenerate) {
                    responseFlags |= 0x0004;
                    solvedExactly = true;
                }
                else {
                    // primitive-only exact geometryをnumericへ黙って落とさない。
                    return makeErrorFrame(requestId, {
                        ErrorCategory::Geometry,
                        "Geometry.ExactPrimitiveSolveFailed",
                        "Exact primitive circle constraints could not be solved exactly",
                        0});
                }
            }

            // Function parameterを本当に含む場合だけ共通CircleConstraintSystemを構築する。
            // これでaffine Formulaを2本含むTTT/TTR/TTLがgeneric algebraへ迷い込まない。
            if (!solvedExactly) {
                loweredSystem = lowerCircleConstraintSystem(
                    constraints, geometry_, kernel_, requestId);
                if (!loweredSystem) {
                    return makeErrorFrame(requestId, {
                        ErrorCategory::Geometry,
                        "Geometry.UnresolvedConstraint",
                        "A circle constraint could not be lowered to exact geometry",
                        0});
                }
            }

            // 高次元Groebnerへ入れる前に，IRの意味論を変えない低次元optimizerを試す。
            // repeated quadraticは5変数系を一変数へ縮約できるため，interactive用途では
            // こちらを先に使う。候補は必ず共通validatorへ戻す。
            if (!solvedExactly) {
                if (auto optimized = optimizeRepeatedQuadraticTangentSystem(
                        constraints, geometry_, kernel_, requestId)) {
                    candidates = std::move(*optimized);
                    validateExactGeneratedCandidates(
                        *loweredSystem, candidates, kernel_);
                    solvedExactly = true;
                }
            }

            // Polynomial/algebraic Formulaはnumeric discoveryより先にexact systemへ送る。
            // viewportは有限代数解集合の意味論へ介入しない。
            if (!solvedExactly) {
                ExactCircleSystemResult exact =
                    solveExactCircleConstraintSystem(*loweredSystem, kernel_);
                if (exact.status == ExactCircleSystemStatus::Complete) {
                    candidates = std::move(exact.candidates);
                    solvedExactly = true;
                }
            }

            if (!solvedExactly) {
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
                NumericCircleSolveResult numeric = solveNumericCircleConstraints(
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
                        "Circle constraint set is invalid",
                        0});
                }

                // solver固有の局所検証だけに依存せず，exact系と同じIR side conditionを
                // numeric候補にも再適用する。今後solver内部の重複検査を簡略化しても
                // 幾何意味論はこの層から変化しない。
                std::erase_if(numeric.candidates, [&](const NumericCircleCandidate& candidate) {
                    return !numericCircleCandidateSideConditions(*loweredSystem, candidate, kernel_);
                });

                responseFlags |= 0x0001; // 数値によるプレビュー。
                if (!numeric.complete)
                    responseFlags |= 0x0002;
                if (numeric.degenerateFamilies)
                    responseFlags |= 0x0004;

                // 数値候補はpreview専用。wire GeometryValueがExpr文字列を要求するため
                // ここではdecimalをRational表記へ詰めるが，mmPlot側では永続化を禁止する。
                // numeric quality bitが無い場合だけexact materializationを許可する。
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
            case GeometryQueryOperation::CircleCenterTangent:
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
        if (cancellation.cancellationRequested()) {
            return makeErrorFrame(requestId, ErrorDetails{
                ErrorCategory::Cancelled,
                "Cancelled",
                "Geometry query was cancelled",
                firstId,
                wireSpan(exception.span())});
        }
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
