// 記号微分D
#include "symbolic/cases.hpp"
#include "differentiation.hpp"

#include "builtins/names.hpp"
#include "error/error_message.hpp"
#include "numeric/big_int.hpp"
#include "numeric/integer_algorithms.hpp"
#include "numeric/number.hpp"
#include "numeric/rational.hpp"
#include "mathematics/assumption_parser.hpp"
#include "mathematics/definedness.hpp"
#include "mathematics/knowledge_context.hpp"
#include "simplification/simplification_context.hpp"
#include "simplification/simplifier.hpp"
#include "evaluation/evaluation_budget.hpp"
#include "evaluation/builtin_categories.hpp"
#include "evaluation/iterator_spec.hpp"
#include "expression/array_utils.hpp"
#include "expression/exact_value.hpp"
#include "symbolic/algebra_transforms.hpp"
#include "symbolic/integration.hpp"
#include "symbolic/polynomial.hpp"
#include "symbolic/risch_core.hpp"
#include "symbolic/substitution.hpp"
#include "symbolic/series.hpp"
#include "symbolic/regularity.hpp"

#include <algorithm>
#include <cstdint>
#include <limits>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace mmcal::symbolic {
namespace {

using evaluation::BuiltinId;
using expression::Expr;
using expression::exact::integer;
using expression::exact::rational;
using numeric::BigInt;
using numeric::Number;
using numeric::Rational;

[[nodiscard]] bool isHead(
    const Expr& expression,
    const evaluation::BuiltinRegistry& builtins,
    BuiltinId id) {
    return builtins.isCallTo(expression, id);
}

[[nodiscard]] Expr call(
    const evaluation::BuiltinRegistry& builtins,
    BuiltinId id,
    std::vector<Expr> arguments) {
    return Expr::call(builtins.symbol(id), std::move(arguments));
}

[[nodiscard]] Expr add(
    const evaluation::BuiltinRegistry& builtins,
    std::vector<Expr> arguments) {
    return call(builtins, BuiltinId::Add, std::move(arguments));
}

[[nodiscard]] Expr multiply(
    const evaluation::BuiltinRegistry& builtins,
    std::vector<Expr> arguments) {
    return call(builtins, BuiltinId::Multiply, std::move(arguments));
}

[[nodiscard]] Expr negate(
    const evaluation::BuiltinRegistry& builtins,
    Expr value) {
    return call(builtins, BuiltinId::Negate, {std::move(value)});
}

[[nodiscard]] Expr subtract(
    const evaluation::BuiltinRegistry& builtins,
    Expr lhs,
    Expr rhs) {
    return call(builtins, BuiltinId::Subtract, {std::move(lhs), std::move(rhs)});
}

[[nodiscard]] Expr divide(
    const evaluation::BuiltinRegistry& builtins,
    Expr numerator,
    Expr denominator) {
    return call(builtins, BuiltinId::Divide, {std::move(numerator), std::move(denominator)});
}

[[nodiscard]] Expr power(
    const evaluation::BuiltinRegistry& builtins,
    Expr base,
    Expr exponent) {
    return call(builtins, BuiltinId::Power, {std::move(base), std::move(exponent)});
}


[[nodiscard]] Expr pi(const mathematics::MathRegistry& mathematics) {
    const auto* definition = mathematics.findConstant(mathematics::ConstantId::Pi);
    if (!definition)
        error::throwCalcError(error::CalcErrorType::Internal, "Pi is not registered");
    return Expr{definition->symbol};
}

[[nodiscard]] Expr imaginaryUnit() {
    return Expr{Number::complex(numeric::RealNumber{}, numeric::RealNumber{BigInt{1}})};
}

[[nodiscard]] Expr angleConversionScale(
    BuiltinId id,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics) {
    switch (id) {
    case BuiltinId::DegreeToRadian:
        return divide(builtins, pi(mathematics), integer(180));
    case BuiltinId::DegreeToGradian:
        return divide(builtins, integer(10), integer(9));
    case BuiltinId::RadianToDegree:
        return divide(builtins, integer(180), pi(mathematics));
    case BuiltinId::RadianToGradian:
        return divide(builtins, integer(200), pi(mathematics));
    case BuiltinId::GradianToDegree:
        return divide(builtins, integer(9), integer(10));
    case BuiltinId::GradianToRadian:
        return divide(builtins, pi(mathematics), integer(200));
    default:
        error::throwCalcError(error::CalcErrorType::Internal, "Not an angle-conversion builtin");
    }
}

[[nodiscard]] bool containsVariable(const Expr& root, const expression::Symbol& variable);

[[nodiscard]] Expr simplify(
    Expr expression,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const mathematics::AssumptionSet& assumptions = {}) {
    auto scoped = assumptions;
    if (!assumptions.empty()) {
        std::vector<Expr> pending{expression};
        std::vector<expression::Symbol> bound;
        const auto appendVariable = [&](const Expr& spec) {
            if (spec.isSymbol())
                bound.push_back(spec.asSymbol());
            else if (spec.isArray() && spec.asArray().size() > 0 && spec.asArray().element(0).isSymbol())
                bound.push_back(spec.asArray().element(0).asSymbol());
        };
        while (!pending.empty()) {
            evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::EvaluationStep);
            const Expr node = std::move(pending.back());
            pending.pop_back();
            if (node.isCall()) {
                const auto& arguments = node.asCall().arguments;
                const auto* definition = builtins.find(node.asCall().head);
                if (definition && (definition->argumentEvaluation != evaluation::ArgumentEvaluation::All
                        || definition->id == BuiltinId::Sum || definition->id == BuiltinId::Product)
                    && definition->id != BuiltinId::Cases && definition->id != BuiltinId::CaseBranch
                    && arguments.size() >= 2) {
                    // 未評価の局所反復子や内側Dへ，同名の外側変数の仮定を漏らさない。
                    const std::size_t end = definition->id == BuiltinId::Derivative
                            || evaluation::isCurveDerivativeBuiltin(definition->id)
                            || definition->id == BuiltinId::Sum || definition->id == BuiltinId::Product
                            || definition->id == BuiltinId::Table
                        ? arguments.size() : 2;
                    for (std::size_t i = 1; i < end; ++i)
                        if (!mathematics::isAssumptionExpression(arguments[i], builtins))
                            appendVariable(arguments[i]);
                }
                pending.insert(pending.end(), arguments.begin(), arguments.end());
            }
            else if (node.isArray()) {
                for (std::size_t i = 0; i < node.asArray().size(); ++i)
                    pending.push_back(node.asArray().element(i));
            }
            else if (node.isList())
                pending.insert(pending.end(), node.asList().elements.begin(), node.asList().elements.end());
        }
        scoped = {};
        for (const auto& predicate : assumptions.predicates()) {
            const bool shadowed = std::any_of(bound.begin(), bound.end(), [&](const expression::Symbol& variable) {
                if (const auto* relation = std::get_if<mathematics::RelationPredicate>(&predicate))
                    return containsVariable(relation->lhs, variable) || containsVariable(relation->rhs, variable);
                return containsVariable(std::get<mathematics::DomainPredicate>(predicate).expression, variable);
            });
            if (!shadowed)
                scoped.add(predicate);
        }
    }
    return simplification::Simplifier{}.simplify(
        expression,
        simplification::SimplificationContext{builtins, mathematics, angles, scoped});
}

[[nodiscard]] bool containsVariable(
    const Expr& root,
    const expression::Symbol& variable) {
    std::vector<Expr> pending{root};
    while (!pending.empty()) {
        Expr current = std::move(pending.back());
        pending.pop_back();
        if (current.isSymbol() && current.asSymbol().sameIdentity(variable))
            return true;
        if (current.isCall()) {
            for (const Expr& argument : current.asCall().arguments)
                pending.push_back(argument);
        }
        else if (current.isArray()
            && current.asArray().storageKind() == expression::ArrayStorageKind::Generic) {
            for (const Expr& element : current.asArray().storedExpressions())
                pending.push_back(element);
        }
        else if (current.isList()) {
            for (const Expr& element : current.asList().elements)
                pending.push_back(element);
        }
    }
    return false;
}

[[nodiscard]] std::optional<mathematics::AngleUnit> explicitAngleUnit(
    const Expr& expression,
    const evaluation::BuiltinRegistry& builtins) {
    if (!isHead(expression, builtins, BuiltinId::UnitApplied))
        return std::nullopt;
    const auto& arguments = expression.asCall().arguments;
    if (arguments.size() != 2 || !arguments[1].isString())
        return std::nullopt;
    return mathematics::AngleSemantics::parseUnit(arguments[1].asString());
}

[[nodiscard]] Expr directTrigScale(
    const Expr& argument,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    mathematics::AngleUnit unit = angles.defaultUnit();
    if (const auto explicitUnit = explicitAngleUnit(argument, builtins))
        unit = *explicitUnit;

    switch (unit) {
    case mathematics::AngleUnit::Radian:
        return integer(1);
    case mathematics::AngleUnit::Degree:
        return divide(builtins, pi(mathematics), integer(180));
    case mathematics::AngleUnit::Gradian:
        return divide(builtins, pi(mathematics), integer(200));
    }
    return integer(1);
}

[[nodiscard]] Expr inverseScaledQuotient(
    Expr numerator,
    Expr denominator,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    switch (angles.defaultUnit()) {
    case mathematics::AngleUnit::Radian:
        return divide(builtins, std::move(numerator), std::move(denominator));
    case mathematics::AngleUnit::Degree:
        return divide(builtins,
            multiply(builtins, {integer(180), std::move(numerator)}),
            multiply(builtins, {pi(mathematics), std::move(denominator)}));
    case mathematics::AngleUnit::Gradian:
        return divide(builtins,
            multiply(builtins, {integer(200), std::move(numerator)}),
            multiply(builtins, {pi(mathematics), std::move(denominator)}));
    }
    return divide(builtins, std::move(numerator), std::move(denominator));
}


[[nodiscard]] std::optional<std::uint64_t> boundedNonnegativeIntegerOrder(
    const Expr& expression,
    std::uint64_t maximum = 128) {
    if (!expression.isNumber() || !expression.asNumber().isReal()
        || !expression.asNumber().asReal().isInteger())
        return std::nullopt;
    const BigInt& value = expression.asNumber().asReal().asInteger();
    if (value.isNegative())
        return std::nullopt;
    const auto order = numeric::tryToUint64(value);
    if (!order || *order > maximum)
        return std::nullopt;
    return order;
}

[[nodiscard]] Expr finiteFactorialProductForDerivative(
    const Expr& x,
    std::uint64_t order,
    bool rising,
    const evaluation::BuiltinRegistry& builtins) {
    if (order == 0)
        return integer(1);
    std::vector<Expr> factors;
    factors.reserve(static_cast<std::size_t>(order));
    for (std::uint64_t k = 0; k < order; ++k) {
        Expr offset = integer(static_cast<std::int64_t>(k));
        factors.push_back(rising
            ? add(builtins, {x, std::move(offset)})
            : subtract(builtins, x, std::move(offset)));
    }
    return multiply(builtins, std::move(factors));
}

[[nodiscard]] Expr derivativeCore(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const mathematics::AssumptionSet& assumptions = {});

[[nodiscard]] Expr unresolvedDerivative(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins) {
    return call(builtins, BuiltinId::Derivative, {expression, Expr{variable}});
}

using detail::rationalCaseValue;
using detail::rationalCaseRoots;
using detail::rationalCasePointValue;
using detail::rationalCaseJet;
using detail::rationalCaseDomain;
using detail::equalCaseValues;

[[nodiscard]] Expr simplifyCaseDerivative(
    const Expr& value, const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins, const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles, const mathematics::AssumptionSet& assumptions) {
    const simplification::SimplificationContext context{builtins, mathematics, angles, assumptions};
    const auto scalar = [&](const Expr& leaf) {
        const auto normalized = normalizeRationalExpression(leaf, variable, builtins, mathematics, angles);
        return simplification::Simplifier{}.simplify(normalized ? *normalized : leaf, context);
    };
    return value.isArray() || value.isList() ? expression::transformBraceLeaves(value, scalar) : scalar(value);
}

[[nodiscard]] bool polynomialCaseValue(
    const Expr& value, const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins, const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    if (value.isArray() || value.isList()) {
        const std::size_t size = value.isArray() ? value.asArray().size() : value.asList().elements.size();
        for (std::size_t i = 0; i < size; ++i)
            if (!polynomialCaseValue(value.isArray() ? value.asArray().element(i) : value.asList().elements[i],
                    variable, builtins, mathematics, angles))
                return false;
        return true;
    }
    const auto conversion = toExpressionPolynomialWithConditions(value, variable, builtins, mathematics, angles);
    return conversion && conversion->domainConditions.empty();
}

[[nodiscard]] Expr polynomialCaseExtension(
    const Expr& value, const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins) {
    const auto scalar = [&](const Expr& leaf) {
        if (!isHead(leaf, builtins, BuiltinId::Divide) || leaf.asCall().arguments.size() != 2)
            return leaf;
        const auto& arguments = leaf.asCall().arguments;
        const auto numerator = toRationalPolynomial(arguments[0], variable, builtins);
        const auto denominator = toRationalPolynomial(arguments[1], variable, builtins);
        if (!numerator || !denominator || denominator->isZero())
            return leaf;
        const auto quotient = risch::divideRationalPolynomialsExactly(*numerator, *denominator);
        return quotient ? polynomialToExpandedExpr(*quotient, variable, builtins) : leaf;
    };
    // 穴を埋めた多項式候補であり，採用前に元の定義域と各境界を再検証する。
    return value.isArray() || value.isList() ? expression::transformBraceLeaves(value, scalar) : scalar(value);
}

[[nodiscard]] std::optional<Expr> differentiateRationalCases(
    const Expr& expression, const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins, const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const mathematics::AssumptionSet& assumptions) {
    const auto partition = detail::partitionRealCases(expression, variable, builtins, mathematics);
    if (!partition || partition->boundaries.empty())
        return std::nullopt;
    const auto& boundaries = partition->boundaries;
    const auto& cells = partition->cells;
    const auto& active = partition->active;
    const bool ordered = partition->ordered;
    std::vector<detail::CaseBranchView> views;
    for (const Expr& branch : expression.asCall().arguments)
        views.push_back(*detail::caseBranchView(branch, builtins));
    std::vector<Expr> derivatives(views.size(), integer(0));
    for (std::size_t i = 0; i < views.size(); ++i) {
        if (!active[i])
            continue;
        if (!rationalCaseValue(*views[i].value, builtins))
            return std::nullopt;
        auto branchAssumptions = assumptions;
        if (views[i].condition) {
            const auto branchConditions = mathematics::parseAssumptions(
                *views[i].condition, builtins, mathematics);
            for (const auto& predicate : branchConditions.predicates())
                branchAssumptions.add(predicate);
        }
        const Expr rawDerivative = derivativeCore(*views[i].value, variable, builtins, mathematics, angles, branchAssumptions);
        // 有理化で消える分母の穴が条件の境界外にある場合は，元の式に残す。
        derivatives[i] = rationalCaseDomain(*views[i].value, variable, builtins, mathematics, angles, &boundaries)
            ? simplifyCaseDerivative(rawDerivative, variable, builtins, mathematics, angles, branchAssumptions)
            : simplification::Simplifier{}.simplify(rawDerivative,
                simplification::SimplificationContext{builtins, mathematics, angles, branchAssumptions});
    }
    evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::GeneratedNode,
        4 * boundaries.size() + 2 * views.size());
    std::vector<Expr> result;
    std::vector<std::optional<Expr>> boundaryDerivatives;
    bool allBoundariesSmooth = true;
    for (std::size_t i = 0; i < boundaries.size(); ++i) {
        const Expr point{Number{boundaries[i]}};
        const auto atPoint = partition->points[i];
        std::optional<Expr> certified;
        if (const auto jet = realRegularityJet(expression, variable, point, 1,
                builtins, mathematics, angles, assumptions))
            certified = (*jet)[1];
        boundaryDerivatives.push_back(certified);
        allBoundariesSmooth = allBoundariesSmooth && certified.has_value();
        if (!atPoint)
            continue; // 元の函数に欠ける点へ値を追加しない。
        const auto branchPointDerivative = certified && active[*atPoint]
            ? rationalCasePointValue(derivatives[*atPoint], variable, point, builtins, mathematics, angles)
            : std::nullopt;
        if (branchPointDerivative
            && equalCaseValues(*certified, *branchPointDerivative, builtins, mathematics, angles))
            continue;
        result.push_back(detail::makeCaseBranch(builtins,
            certified ? *certified : unresolvedDerivative(expression, variable, builtins),
            call(builtins, BuiltinId::Equal, {Expr{variable}, point})));
    }

    // ==/!=だけの条件では複素域にも有限の除外点しかない。
    // 全点が接続し，残る極・未知の係数条件もない場合だけ通常の多項式へ戻す。
    if (!ordered && allBoundariesSmooth && cells.front()
        && std::all_of(cells.begin(), cells.end(), [](const auto& cell) { return cell.has_value(); })) {
        mathematics::AssumptionSet away;
        for (const Rational& boundary : boundaries)
            away.add(mathematics::relation(mathematics::RelationKind::NotEqual,
                Expr{variable}, Expr{Number{boundary}}));
        const Expr candidate = polynomialCaseExtension(
            simplifyCaseDerivative(derivatives[*cells.front()], variable,
                builtins, mathematics, angles, away), variable, builtins);
        bool same = polynomialCaseValue(candidate, variable, builtins, mathematics, angles);
        for (std::size_t i = 0; same && i < views.size(); ++i) {
            if (!active[i])
                continue;
            same = rationalCaseDomain(*views[i].value, variable, builtins, mathematics, angles, &boundaries)
                && equalCaseValues(candidate,
                    polynomialCaseExtension(simplifyCaseDerivative(derivatives[i], variable,
                        builtins, mathematics, angles, away), variable, builtins),
                    builtins, mathematics, angles, away);
        }
        for (std::size_t i = 0; same && i < boundaries.size(); ++i) {
            const auto pointValue = rationalCasePointValue(candidate, variable, Expr{Number{boundaries[i]}},
                builtins, mathematics, angles);
            same = pointValue && equalCaseValues(*pointValue, *boundaryDerivatives[i],
                builtins, mathematics, angles);
        }
        if (same)
            return candidate;
    }
    for (std::size_t i = 0; i < views.size(); ++i)
        if (active[i])
            result.push_back(detail::makeCaseBranch(builtins, std::move(derivatives[i]),
                views[i].condition ? std::optional<Expr>{*views[i].condition} : std::nullopt));
    return detail::makeCases(builtins, std::move(result));
}

[[nodiscard]] Expr chain(
    Expr outerDerivative,
    const Expr& argument,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const mathematics::AssumptionSet& assumptions) {
    Expr innerDerivative = derivativeCore(
        argument, variable, builtins, mathematics, angles, assumptions);
    return multiply(builtins, {std::move(outerDerivative), std::move(innerDerivative)});
}

// 実変数に沿って微分できる有理式・整函数の合成だけを共役と交換する。
// logや根号の切断を横切る曲線では，形式的な複素微分を流用しない。
[[nodiscard]] bool smoothRealCurve(
    const Expr& value, const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins, std::size_t depth = 0) {
    evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::EvaluationStep);
    if (depth > 64)
        return false;
    if (!containsVariable(value, variable))
        return true;
    if (value.isSymbol())
        return true;
    if (!value.isCall())
        return false;
    const auto* definition = builtins.find(value.asCall().head);
    if (!definition)
        return false;
    const auto& arguments = value.asCall().arguments;
    switch (definition->id) {
    case BuiltinId::Add:
    case BuiltinId::Subtract:
    case BuiltinId::Negate:
    case BuiltinId::Multiply:
    case BuiltinId::Divide:
        break;
    case BuiltinId::Power:
        return arguments.size() == 2 && arguments[1].isNumber()
            && arguments[1].asNumber().isReal() && arguments[1].asNumber().asReal().isInteger()
            && smoothRealCurve(arguments[0], variable, builtins, depth + 1);
    case BuiltinId::Exp:
    case BuiltinId::Sin:
    case BuiltinId::Cos:
    case BuiltinId::Sinh:
    case BuiltinId::Cosh:
    case BuiltinId::Conj:
    case BuiltinId::Re:
    case BuiltinId::Im:
        if (arguments.size() != 1)
            return false;
        break;
    default:
        return false;
    }
    return std::all_of(arguments.begin(), arguments.end(), [&](const Expr& argument) {
        return smoothRealCurve(argument, variable, builtins, depth + 1);
    });
}

[[nodiscard]] Expr derivativeCore(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const mathematics::AssumptionSet& assumptions) {
    if (expression.isSymbol())
        return expression.asSymbol().sameIdentity(variable) ? integer(1) : integer(0);
    if (expression.isNumber() || expression.isBoolean() || expression.isString())
        return integer(0);

    if (expression.isArray()) {
        const auto& array = expression.asArray();
        expression::ArrayBuilder builder;
        builder.reserve(array.size());
        for (std::size_t i = 0; i < array.size(); ++i) {
            if (array.storedKindAt(i) == expression::ArrayStorageKind::Generic)
                builder.append(derivativeCore(
                    array.expressionAt(i), variable, builtins, mathematics, angles, assumptions));
            else
                builder.append(numeric::BigInt{0});
        }
        return Expr::array(builder.finish(array.shape));
    }
    if (expression.isList()) {
        std::vector<Expr> elements;
        elements.reserve(expression.asList().elements.size());
        for (const Expr& element : expression.asList().elements)
            elements.push_back(derivativeCore(
                element, variable, builtins, mathematics, angles, assumptions));
        return expression::braceValue(std::move(elements));
    }

    // 全スカラー成分が定数でも，配列やリストの微分では軸を保つ。
    if (!containsVariable(expression, variable))
        return integer(0);

    const auto* definition = builtins.find(expression.asCall().head);
    if (!definition)
        return unresolvedDerivative(expression, variable, builtins);
    const auto& a = expression.asCall().arguments;

    switch (definition->id) {
    case BuiltinId::Add: {
        std::vector<Expr> terms;
        terms.reserve(a.size());
        for (const Expr& term : a)
            terms.push_back(derivativeCore(term, variable, builtins, mathematics, angles, assumptions));
        return add(builtins, std::move(terms));
    }
    case BuiltinId::Subtract:
        if (a.size() == 2)
            return subtract(builtins,
                derivativeCore(a[0], variable, builtins, mathematics, angles, assumptions),
                derivativeCore(a[1], variable, builtins, mathematics, angles, assumptions));
        break;
    case BuiltinId::Negate:
        if (a.size() == 1)
            return negate(builtins,
                derivativeCore(a[0], variable, builtins, mathematics, angles, assumptions));
        break;
    case BuiltinId::Multiply: {
        std::vector<Expr> sumTerms;
        sumTerms.reserve(a.size());
        for (std::size_t i = 0; i < a.size(); ++i) {
            Expr di = derivativeCore(a[i], variable, builtins, mathematics, angles, assumptions);
            if (di.isNumber() && di.asNumber().isZero())
                continue;
            std::vector<Expr> factors;
            factors.reserve(a.size());
            for (std::size_t j = 0; j < a.size(); ++j)
                factors.push_back(i == j ? di : a[j]);
            sumTerms.push_back(multiply(builtins, std::move(factors)));
        }
        return sumTerms.empty() ? integer(0) : add(builtins, std::move(sumTerms));
    }
    case BuiltinId::Divide:
        if (a.size() == 2) {
            // 分母が微分変数に依存しない場合は quotient rule を展開しない。
            // これにより d(f/c)=f'/c をそのまま保ち、不要な c/c^2 を生成しない。
            if (!containsVariable(a[1], variable))
                return divide(builtins,
                    derivativeCore(a[0], variable, builtins, mathematics, angles, assumptions), a[1]);

            Expr du = derivativeCore(a[0], variable, builtins, mathematics, angles, assumptions);
            Expr dv = derivativeCore(a[1], variable, builtins, mathematics, angles, assumptions);
            Expr numerator = subtract(builtins,
                multiply(builtins, {std::move(du), a[1]}),
                multiply(builtins, {a[0], std::move(dv)}));
            return divide(builtins, std::move(numerator), power(builtins, a[1], integer(2)));
        }
        break;
    case BuiltinId::Power:
        if (a.size() == 2) {
            const bool baseDepends = containsVariable(a[0], variable);
            const bool exponentDepends = containsVariable(a[1], variable);
            if (!exponentDepends) {
                const auto exponent = expression::exact::realRational(a[1]);
                if (exponent && exponent->isInteger() && *exponent >= Rational{BigInt{2}}
                    && isHead(a[0], builtins, BuiltinId::Abs)
                    && a[0].asCall().arguments.size() == 1) {
                    const Expr& inner = a[0].asCall().arguments[0];
                    const mathematics::KnowledgeContext knowledge{builtins, mathematics, assumptions};
                    if (knowledge.facts(inner).isProvablyReal()) {
                        // 偶数冪は実数上でu^nに等しい。奇数冪もn>=3なら零点の傾きは0である。
                        // 不明な函数の滑らかさを推測せず，既知の滑らかな合成にだけ零点を補う。
                        if ((exponent->numerator() % BigInt{2}).isZero())
                            return derivativeCore(power(builtins, inner, a[1]), variable,
                                builtins, mathematics, angles, assumptions);
                        if (smoothRealCurve(inner, variable, builtins)) {
                            const Expr slope = multiply(builtins, {a[1],
                                power(builtins, inner, rational(*exponent - Rational{BigInt{1}})),
                                derivativeCore(inner, variable, builtins, mathematics, angles, assumptions)});
                            return detail::makeCases(builtins, {
                                detail::makeCaseBranch(builtins, slope,
                                    call(builtins, BuiltinId::Greater, {inner, integer(0)})),
                                detail::makeCaseBranch(builtins, negate(builtins, slope),
                                    call(builtins, BuiltinId::Less, {inner, integer(0)})),
                                detail::makeCaseBranch(builtins, integer(0),
                                    call(builtins, BuiltinId::Equal, {inner, integer(0)}))});
                        }
                    }
                }
                if (exponent && exponent->isInteger() && *exponent >= Rational{BigInt{3}}
                    && isHead(a[0], builtins, BuiltinId::Cbrt)
                    && a[0].asCall().arguments.size() == 1) {
                    // cbrt(u)^n (n>=3) はu=0でも微分可能である。
                    // 根の導函数を先に作ると0/0を生むため，u=cbrt(u)^3で相殺を証明する。
                    const Expr rootFactor = *exponent == Rational{BigInt{3}}
                        ? integer(1)
                        : power(builtins, a[0], rational(*exponent - Rational{BigInt{3}}));
                    return multiply(builtins, {
                        rational(*exponent / Rational{BigInt{3}}),
                        rootFactor,
                        derivativeCore(a[0].asCall().arguments[0], variable,
                            builtins, mathematics, angles, assumptions)});
                }
                Expr du = derivativeCore(a[0], variable, builtins, mathematics, angles, assumptions);
                return multiply(builtins, {
                    a[1],
                    power(builtins, a[0], subtract(builtins, a[1], integer(1))),
                    std::move(du)});
            }
            if (!baseDepends) {
                Expr dv = derivativeCore(a[1], variable, builtins, mathematics, angles, assumptions);
                return multiply(builtins, {
                    expression,
                    call(builtins, BuiltinId::Log, {a[0]}),
                    std::move(dv)});
            }

            // u^uはPowerの主値自体が定義される場所でだけ定義される。
            // その領域ではd(u^u)=u^u u'(Log[u]+1)となり，u/uを作る必要はない。不要な商は，
            // 可除に見えても意味上慎重な扱いを要する出力を残す。
            if (a[0] == a[1]) {
                Expr du = derivativeCore(a[0], variable, builtins, mathematics, angles, assumptions);
                return multiply(builtins, {
                    expression, std::move(du),
                    add(builtins, {call(builtins, BuiltinId::Log, {a[0]}), integer(1)})});
            }

            Expr du = derivativeCore(a[0], variable, builtins, mathematics, angles, assumptions);
            Expr dv = derivativeCore(a[1], variable, builtins, mathematics, angles, assumptions);
            return multiply(builtins, {
                expression,
                add(builtins, {
                    multiply(builtins, {std::move(dv), call(builtins, BuiltinId::Log, {a[0]})}),
                    divide(builtins, multiply(builtins, {a[1], std::move(du)}), a[0])
                })
            });
        }
        break;
    case BuiltinId::Cbrt:
        if (a.size() == 1)
            return divide(builtins,
                derivativeCore(a[0], variable, builtins, mathematics, angles, assumptions),
                multiply(builtins, {
                    integer(3),
                    power(builtins, call(builtins, BuiltinId::Cbrt, {a[0]}), integer(2))}));
        break;

    case BuiltinId::Hypot:
        if (a.size() == 2) {
            Expr du = derivativeCore(a[0], variable, builtins, mathematics, angles, assumptions);
            Expr dv = derivativeCore(a[1], variable, builtins, mathematics, angles, assumptions);
            return divide(builtins,
                add(builtins, {
                    multiply(builtins, {a[0], std::move(du)}),
                    multiply(builtins, {a[1], std::move(dv)})}),
                expression);
        }
        break;

    case BuiltinId::Cis:
        if (a.size() == 1) {
            const Expr scale = directTrigScale(a[0], builtins, mathematics, angles);
            const Expr& differentialArgument = explicitAngleUnit(a[0], builtins)
                ? a[0].asCall().arguments[0]
                : a[0];
            return multiply(builtins, {
                scale,
                imaginaryUnit(),
                expression,
                derivativeCore(
                    differentialArgument, variable, builtins, mathematics, angles, assumptions)});
        }
        break;

    case BuiltinId::Polar:
        if (a.size() == 2)
            return derivativeCore(
                multiply(builtins, {a[0], call(builtins, BuiltinId::Cis, {a[1]})}),
                variable, builtins, mathematics, angles, assumptions);
        break;

    case BuiltinId::DegreeToRadian:
    case BuiltinId::DegreeToGradian:
    case BuiltinId::RadianToDegree:
    case BuiltinId::RadianToGradian:
    case BuiltinId::GradianToDegree:
    case BuiltinId::GradianToRadian:
        if (a.size() == 1)
            return multiply(builtins, {
                angleConversionScale(definition->id, builtins, mathematics),
                derivativeCore(a[0], variable, builtins, mathematics, angles, assumptions)});
        break;

    case BuiltinId::Sqrt:
        if (a.size() == 1) {
            Expr derivative = divide(builtins,
                derivativeCore(a[0], variable, builtins, mathematics, angles, assumptions),
                multiply(builtins, {integer(2), call(builtins, BuiltinId::Sqrt, {a[0]})}));
            const mathematics::KnowledgeContext knowledge{builtins, mathematics, assumptions};
            if (!assumptions.empty() && knowledge.facts(Expr{variable}).isProvablyReal()
                && knowledge.facts(a[0]).isProvablyNonNegativeReal()
                && knowledge.prove(mathematics::relation(mathematics::RelationKind::Greater,
                    a[0], integer(0))) != mathematics::TruthValue::True)
                return detail::makeCases(builtins, {
                    detail::makeCaseBranch(builtins, std::move(derivative),
                        call(builtins, BuiltinId::Greater, {a[0], integer(0)})),
                    detail::makeCaseBranch(builtins, unresolvedDerivative(expression, variable, builtins))});
            return derivative;
        }
        break;

    case BuiltinId::Sin:
    case BuiltinId::Cos:
    case BuiltinId::Tan:
    case BuiltinId::Cot:
    case BuiltinId::Sec:
    case BuiltinId::Csc:
        if (a.size() == 1) {
            const Expr scale = directTrigScale(a[0], builtins, mathematics, angles);
            Expr outer = integer(1);
            switch (definition->id) {
            case BuiltinId::Sin:
                outer = call(builtins, BuiltinId::Cos, {a[0]});
                break;
            case BuiltinId::Cos:
                outer = negate(builtins, call(builtins, BuiltinId::Sin, {a[0]}));
                break;
            case BuiltinId::Tan:
                outer = power(builtins, call(builtins, BuiltinId::Sec, {a[0]}), integer(2));
                break;
            case BuiltinId::Cot:
                outer = negate(builtins,
                    power(builtins, call(builtins, BuiltinId::Csc, {a[0]}), integer(2)));
                break;
            case BuiltinId::Sec:
                outer = multiply(builtins, {
                    call(builtins, BuiltinId::Sec, {a[0]}),
                    call(builtins, BuiltinId::Tan, {a[0]})});
                break;
            case BuiltinId::Csc:
                outer = negate(builtins, multiply(builtins, {
                    call(builtins, BuiltinId::Csc, {a[0]}),
                    call(builtins, BuiltinId::Cot, {a[0]})}));
                break;
            default:
                break;
            }
            const Expr& differentialArgument = explicitAngleUnit(a[0], builtins)
                ? a[0].asCall().arguments[0]
                : a[0];
            return multiply(builtins, {
                scale,
                std::move(outer),
                derivativeCore(
                    differentialArgument, variable, builtins, mathematics, angles, assumptions)});
        }
        break;

    case BuiltinId::Asin:
    case BuiltinId::Acos:
    case BuiltinId::Atan:
        if (a.size() == 1) {
            Expr denominator = integer(1);
            if (definition->id == BuiltinId::Atan)
                denominator = add(builtins, {integer(1), power(builtins, a[0], integer(2))});
            else
                denominator = call(builtins, BuiltinId::Sqrt, {
                    subtract(builtins, integer(1), power(builtins, a[0], integer(2)))});
            Expr outer = inverseScaledQuotient(
                integer(1), std::move(denominator), builtins, mathematics, angles);
            if (definition->id == BuiltinId::Acos)
                outer = negate(builtins, std::move(outer));
            return chain(std::move(outer), a[0], variable, builtins, mathematics, angles, assumptions);
        }
        break;

    case BuiltinId::Atan2:
        if (a.size() == 2) {
            // 微分公式：atan2[y,x]'=unitScale*(x y'-y x')/(x^2+y^2)。
            Expr dy = derivativeCore(a[0], variable, builtins, mathematics, angles, assumptions);
            Expr dx = derivativeCore(a[1], variable, builtins, mathematics, angles, assumptions);
            Expr numerator = subtract(builtins,
                multiply(builtins, {a[1], std::move(dy)}),
                multiply(builtins, {a[0], std::move(dx)}));
            Expr denominator = add(builtins, {
                multiply(builtins, {a[1], a[1]}),
                multiply(builtins, {a[0], a[0]})});
            return inverseScaledQuotient(
                std::move(numerator), std::move(denominator),
                builtins, mathematics, angles);
        }
        break;

    case BuiltinId::Sinh:
        if (a.size() == 1)
            return chain(call(builtins, BuiltinId::Cosh, {a[0]}),
                a[0], variable, builtins, mathematics, angles, assumptions);
        break;
    case BuiltinId::Cosh:
        if (a.size() == 1)
            return chain(call(builtins, BuiltinId::Sinh, {a[0]}),
                a[0], variable, builtins, mathematics, angles, assumptions);
        break;
    case BuiltinId::Tanh:
        if (a.size() == 1)
            return chain(power(builtins, call(builtins, BuiltinId::Sech, {a[0]}), integer(2)),
                a[0], variable, builtins, mathematics, angles, assumptions);
        break;
    case BuiltinId::Csch:
        if (a.size() == 1)
            return chain(negate(builtins, multiply(builtins, {
                    call(builtins, BuiltinId::Csch, {a[0]}),
                    call(builtins, BuiltinId::Coth, {a[0]})})),
                a[0], variable, builtins, mathematics, angles, assumptions);
        break;
    case BuiltinId::Sech:
        if (a.size() == 1)
            return chain(negate(builtins, multiply(builtins, {
                    call(builtins, BuiltinId::Sech, {a[0]}),
                    call(builtins, BuiltinId::Tanh, {a[0]})})),
                a[0], variable, builtins, mathematics, angles, assumptions);
        break;
    case BuiltinId::Coth:
        if (a.size() == 1)
            return chain(negate(builtins,
                    power(builtins, call(builtins, BuiltinId::Csch, {a[0]}), integer(2))),
                a[0], variable, builtins, mathematics, angles, assumptions);
        break;
    case BuiltinId::Asinh:
        if (a.size() == 1)
            return chain(divide(builtins, integer(1), call(builtins, BuiltinId::Sqrt, {
                    add(builtins, {power(builtins, a[0], integer(2)), integer(1)})})),
                a[0], variable, builtins, mathematics, angles, assumptions);
        break;
    case BuiltinId::Acosh:
        if (a.size() == 1)
            return chain(divide(builtins, integer(1), multiply(builtins, {
                    call(builtins, BuiltinId::Sqrt, {subtract(builtins, a[0], integer(1))}),
                    call(builtins, BuiltinId::Sqrt, {add(builtins, {a[0], integer(1)})})})),
                a[0], variable, builtins, mathematics, angles, assumptions);
        break;
    case BuiltinId::Atanh:
        if (a.size() == 1)
            return chain(divide(builtins, integer(1),
                    subtract(builtins, integer(1), power(builtins, a[0], integer(2)))),
                a[0], variable, builtins, mathematics, angles, assumptions);
        break;
    case BuiltinId::Log:
        if (a.size() == 1)
            return divide(builtins,
                derivativeCore(a[0], variable, builtins, mathematics, angles, assumptions), a[0]);
        if (a.size() == 2) {
            // 底が微分変数に依存しない通常ケースは直接 u'/(u Log[b]) とし、
            // 後段Simplifierへ不要な Log[b]/Log[b]^2 の約分を押し付けない。
            if (!containsVariable(a[0], variable))
                return divide(
                    builtins,
                    derivativeCore(a[1], variable, builtins, mathematics, angles, assumptions),
                    multiply(builtins, {a[1], call(builtins, BuiltinId::Log, {a[0]})}));

            // 底も変数なら change-of-base へ一度だけ展開して既存規則へ委譲する。
            const Expr changeOfBase = divide(
                builtins,
                call(builtins, BuiltinId::Log, {a[1]}),
                call(builtins, BuiltinId::Log, {a[0]}));
            return derivativeCore(changeOfBase, variable, builtins, mathematics, angles, assumptions);
        }
        break;
    case BuiltinId::Log2:
    case BuiltinId::Log10:
        if (a.size() == 1) {
            const Expr base = integer(definition->id == BuiltinId::Log2 ? 2 : 10);
            return divide(
                builtins,
                derivativeCore(a[0], variable, builtins, mathematics, angles, assumptions),
                multiply(builtins, {a[0], call(builtins, BuiltinId::Log, {base})}));
        }
        break;
    case BuiltinId::Sinc:
    case BuiltinId::Cosc:
    case BuiltinId::Tanc:
        if (a.size() == 1) {
            // Cardinal三角函数は0のremovable singularityを埋めた函数である。
            // 商微分だけでは0に偽のholeを作るため，各点極限をscalar ifで明示する。
            const Expr scale = directTrigScale(a[0], builtins, mathematics, angles);
            const Expr& differentialArgument = explicitAngleUnit(a[0], builtins)
                ? a[0].asCall().arguments[0]
                : a[0];
            Expr radians = multiply(builtins, {scale, differentialArgument});

            Expr trigArgument = angles.defaultUnit() == mathematics::AngleUnit::Radian
                    && !explicitAngleUnit(a[0], builtins)
                ? radians
                : call(builtins, BuiltinId::UnitApplied, {
                    radians, Expr{std::string{"Rad"}}});
            Expr sine = call(builtins, BuiltinId::Sin, {trigArgument});
            Expr cosine = call(builtins, BuiltinId::Cos, {trigArgument});

            Expr numerator = integer(0);
            Expr zeroDerivative = integer(0);
            if (definition->id == BuiltinId::Sinc) {
                numerator = subtract(builtins,
                    multiply(builtins, {radians, std::move(cosine)}),
                    std::move(sine));
                zeroDerivative = integer(0);
            } else if (definition->id == BuiltinId::Cosc) {
                numerator = add(builtins, {
                    multiply(builtins, {radians, std::move(sine)}),
                    std::move(cosine), integer(-1)});
                zeroDerivative = divide(builtins, scale, integer(2));
            } else {
                Expr secSquared = power(builtins,
                    call(builtins, BuiltinId::Sec, {std::move(trigArgument)}), integer(2));
                numerator = subtract(builtins,
                    multiply(builtins, {radians, std::move(secSquared)}),
                    call(builtins, BuiltinId::Tan, {angles.defaultUnit() == mathematics::AngleUnit::Radian
                            && !explicitAngleUnit(a[0], builtins)
                        ? radians
                        : call(builtins, BuiltinId::UnitApplied, {radians, Expr{std::string{"Rad"}}})}));
                zeroDerivative = integer(0);
            }

            Expr ordinary = divide(builtins,
                std::move(numerator), power(builtins, radians, integer(2)));
            const Expr innerDerivative = derivativeCore(
                differentialArgument, variable, builtins, mathematics, angles, assumptions);
            ordinary = multiply(builtins, {scale, innerDerivative, std::move(ordinary)});
            zeroDerivative = multiply(builtins, {innerDerivative, std::move(zeroDerivative)});
            Expr nonzero = call(builtins, BuiltinId::NotEqual, {radians, integer(0)});
            Expr zeroCondition = call(builtins, BuiltinId::Equal, {radians, integer(0)});
            return detail::makeCases(builtins, {
                detail::makeCaseBranch(builtins, std::move(ordinary), std::move(nonzero)),
                detail::makeCaseBranch(builtins, std::move(zeroDerivative), std::move(zeroCondition))});
        }
        break;
    case BuiltinId::Sinhc:
    case BuiltinId::Tanhc:
    case BuiltinId::Expc:
        if (a.size() == 1) {
            // 非三角Cardinal函数も0での導函数を極限値として明示する。
            const Expr& u = a[0];
            Expr numerator = integer(0);
            Expr atZero = integer(0);
            if (definition->id == BuiltinId::Sinhc) {
                numerator = subtract(builtins,
                    multiply(builtins, {u, call(builtins, BuiltinId::Cosh, {u})}),
                    call(builtins, BuiltinId::Sinh, {u}));
                atZero = integer(0);
            } else if (definition->id == BuiltinId::Tanhc) {
                numerator = subtract(builtins,
                    multiply(builtins, {u, power(builtins, call(builtins, BuiltinId::Sech, {u}), integer(2))}),
                    call(builtins, BuiltinId::Tanh, {u}));
                atZero = integer(0);
            } else {
                Expr exponential = call(builtins, BuiltinId::Exp, {u});
                numerator = add(builtins, {
                    multiply(builtins, {u, exponential}),
                    negate(builtins, std::move(exponential)), integer(1)});
                atZero = divide(builtins, integer(1), integer(2));
            }
            const Expr innerDerivative = derivativeCore(
                u, variable, builtins, mathematics, angles, assumptions);
            Expr ordinary = multiply(builtins, {
                innerDerivative,
                divide(builtins, std::move(numerator), power(builtins, u, integer(2)))});
            atZero = multiply(builtins, {innerDerivative, std::move(atZero)});
            Expr nonzero = call(builtins, BuiltinId::NotEqual, {u, integer(0)});
            Expr zeroCondition = call(builtins, BuiltinId::Equal, {u, integer(0)});
            return detail::makeCases(builtins, {
                detail::makeCaseBranch(builtins, std::move(ordinary), std::move(nonzero)),
                detail::makeCaseBranch(builtins, std::move(atZero), std::move(zeroCondition))});
        }
        break;
    case BuiltinId::Erf:
    case BuiltinId::Erfc:
        if (a.size() == 1) {
            Expr scale = divide(
                builtins, integer(2), call(builtins, BuiltinId::Sqrt, {pi(mathematics)}));
            if (definition->id == BuiltinId::Erfc)
                scale = negate(builtins, std::move(scale));
            Expr exponential = call(builtins, BuiltinId::Exp, {
                negate(builtins, power(builtins, a[0], integer(2)))});
            return chain(
                multiply(builtins, {std::move(scale), std::move(exponential)}),
                a[0], variable, builtins, mathematics, angles, assumptions);
        }
        break;
    case BuiltinId::FresnelC:
    case BuiltinId::FresnelS:
        if (a.size() == 1) {
            // Fresnel C/S の定義に現れる角度は常にRadian。
            // sessionの既定角度単位へ依存させないため、内部sin/cosには明示Radを付ける。
            Expr phase = divide(
                builtins,
                multiply(builtins, {pi(mathematics), power(builtins, a[0], integer(2))}),
                integer(2));
            Expr radianPhase = call(builtins, BuiltinId::UnitApplied, {
                std::move(phase), Expr{std::string{"Rad"}}});
            Expr kernel = call(
                builtins,
                definition->id == BuiltinId::FresnelC ? BuiltinId::Cos : BuiltinId::Sin,
                {std::move(radianPhase)});
            return chain(std::move(kernel), a[0], variable, builtins, mathematics, angles, assumptions);
        }
        break;
    case BuiltinId::Hypergeometric1F1:
        if (a.size() == 3
            && !containsVariable(a[0], variable)
            && !containsVariable(a[1], variable)) {
            // d/dz M(a,b,z) = (a/b) M(a+1,b+1,z)。
            // parameter微分は別の特殊函数知識を要するため、a/bが変数に依存する場合は保持する。
            Expr shifted = call(builtins, BuiltinId::Hypergeometric1F1, {
                add(builtins, {a[0], integer(1)}),
                add(builtins, {a[1], integer(1)}),
                a[2]});
            Expr kernel = multiply(builtins, {
                divide(builtins, a[0], a[1]),
                std::move(shifted)});
            return chain(std::move(kernel), a[2], variable, builtins, mathematics, angles, assumptions);
        }
        break;
    case BuiltinId::Hypergeometric2F1:
        if (a.size() == 4
            && !containsVariable(a[0], variable)
            && !containsVariable(a[1], variable)
            && !containsVariable(a[2], variable)) {
            // 微分公式：d/dz 2F1(a,b;c;z)=(ab/c)2F1(a+1,b+1;c+1;z)。
            Expr shifted = call(builtins, BuiltinId::Hypergeometric2F1, {
                add(builtins, {a[0], integer(1)}),
                add(builtins, {a[1], integer(1)}),
                add(builtins, {a[2], integer(1)}),
                a[3]});
            Expr kernel = multiply(builtins, {
                divide(builtins, multiply(builtins, {a[0], a[1]}), a[2]),
                std::move(shifted)});
            return chain(std::move(kernel), a[3], variable, builtins, mathematics, angles, assumptions);
        }
        break;
    case BuiltinId::EllipticF:
    case BuiltinId::EllipticE:
        if (a.size() == 2 && !containsVariable(a[1], variable)) {
            // Legendreの不完全楕円積分の振幅は，セッションの角度モードと独立したラジアン量として扱
            // う。
            Expr radianAmplitude = call(builtins, BuiltinId::UnitApplied, {
                a[0], Expr{std::string{"Rad"}}});
            Expr sine = call(builtins, BuiltinId::Sin, {std::move(radianAmplitude)});
            Expr radicand = subtract(builtins, integer(1),
                multiply(builtins, {a[1], power(builtins, sine, integer(2))}));
            Expr root = call(builtins, BuiltinId::Sqrt, {std::move(radicand)});
            Expr kernel = definition->id == BuiltinId::EllipticF
                ? divide(builtins, integer(1), std::move(root))
                : std::move(root);
            return chain(std::move(kernel), a[0], variable, builtins, mathematics, angles, assumptions);
        }
        break;
    case BuiltinId::EllipticPi:
        if (a.size() == 3
            && !containsVariable(a[0], variable)
            && !containsVariable(a[2], variable)) {
            Expr radianAmplitude = call(builtins, BuiltinId::UnitApplied, {
                a[1], Expr{std::string{"Rad"}}});
            Expr sine = call(builtins, BuiltinId::Sin, {std::move(radianAmplitude)});
            Expr sineSquared = power(builtins, sine, integer(2));
            Expr characteristic = subtract(builtins, integer(1),
                multiply(builtins, {a[0], sineSquared}));
            Expr radicand = subtract(builtins, integer(1),
                multiply(builtins, {a[2], sineSquared}));
            Expr denominator = multiply(builtins, {
                std::move(characteristic), call(builtins, BuiltinId::Sqrt, {std::move(radicand)})});
            return chain(divide(builtins, integer(1), std::move(denominator)),
                a[1], variable, builtins, mathematics, angles, assumptions);
        }
        break;
    case BuiltinId::ExponentialIntegralEi:
        if (a.size() == 1) {
            Expr kernel = divide(builtins,
                call(builtins, BuiltinId::Exp, {a[0]}), a[0]);
            return chain(std::move(kernel), a[0], variable, builtins, mathematics, angles, assumptions);
        }
        break;
    case BuiltinId::SineIntegralSi:
    case BuiltinId::CosineIntegralCi:
        if (a.size() == 1) {
            // Si/Ciの定義核は常にRadian。sincはsession angle modeを持つためRadを明示し，
            // Ciのcosだけは既定がRadianなら不要なUnitAppliedを省く。
            if (definition->id == BuiltinId::SineIntegralSi) {
                Expr radian = call(builtins, BuiltinId::UnitApplied, {
                    a[0], Expr{std::string{"Rad"}}});
                // sincがremovable singularityを埋めるので Si'(0)=1 も保持できる。
                return chain(call(builtins, BuiltinId::Sinc, {std::move(radian)}),
                    a[0], variable, builtins, mathematics, angles, assumptions);
            }
            Expr radian = angles.defaultUnit() == mathematics::AngleUnit::Radian
                    && !explicitAngleUnit(a[0], builtins)
                ? a[0]
                : call(builtins, BuiltinId::UnitApplied, {
                    a[0], Expr{std::string{"Rad"}}});
            Expr kernel = divide(builtins,
                call(builtins, BuiltinId::Cos, {std::move(radian)}), a[0]);
            return chain(std::move(kernel), a[0], variable, builtins, mathematics, angles, assumptions);
        }
        break;
    case BuiltinId::LogarithmicIntegralLi:
        if (a.size() == 1) {
            Expr kernel = divide(builtins, integer(1), call(builtins, BuiltinId::Log, {a[0]}));
            return chain(std::move(kernel), a[0], variable, builtins, mathematics, angles, assumptions);
        }
        break;
    case BuiltinId::Polylog:
        if (a.size() == 2 && !containsVariable(a[0], variable)) {
            Expr numerator = integer(0);
            if (a[0].isNumber() && a[0].asNumber().isReal()
                && a[0].asNumber().asReal().toRational() == Rational{BigInt{2}}) {
                // Li_1(z)=-Log(1-z) をここで直接使い、D結果を未評価polylog[1,z]へ戻さない。
                numerator = negate(builtins, call(builtins, BuiltinId::Log, {
                    subtract(builtins, integer(1), a[1])}));
            }
            else {
                Expr lowerOrder = subtract(builtins, a[0], integer(1));
                numerator = call(builtins, BuiltinId::Polylog, {std::move(lowerOrder), a[1]});
            }
            // 厳密なC!=0なら，C*Exp(u)は定義域内で零にならない。複素数のuでも対数導函数はDuである。
            // 可除な零点の分岐をここに残すと，後続のNを妨げる。
            const auto exponentialArgument = [&](auto&& self, const Expr& value, std::size_t depth) -> std::optional<Expr> {
                if (depth > 24 || !value.isCall()) return std::nullopt;
                const auto& arguments = value.asCall().arguments;
                if (isHead(value, builtins, BuiltinId::Exp) && arguments.size() == 1) return arguments[0];
                if (isHead(value, builtins, BuiltinId::Negate) && arguments.size() == 1)
                    return self(self, arguments[0], depth + 1);
                if (isHead(value, builtins, BuiltinId::Multiply)) {
                    std::optional<Expr> result;
                    for (const auto& factor : arguments) {
                        if (const auto constant = expression::exact::realRational(factor); constant && !constant->isZero()) continue;
                        if (isHead(factor, builtins, BuiltinId::Negate) && factor.asCall().arguments.size() == 1) {
                            const auto constant = expression::exact::realRational(factor.asCall().arguments[0]);
                            if (constant && !constant->isZero()) continue;
                        }
                        const auto exponent = self(self, factor, depth + 1);
                        if (!exponent || result) return std::nullopt;
                        result = *exponent;
                    }
                    return result;
                }
                return std::nullopt;
            };
            if (const auto exponent = exponentialArgument(exponentialArgument, a[1], 0))
                return multiply(builtins, {std::move(numerator), derivativeCore(*exponent, variable, builtins, mathematics, angles, assumptions)});
            Expr kernel = divide(builtins, std::move(numerator), a[1]);
            const Expr innerDerivative = derivativeCore(
                a[1], variable, builtins, mathematics, angles, assumptions);
            Expr ordinary = multiply(builtins, {innerDerivative, std::move(kernel)});
            Expr nonzero = call(builtins, BuiltinId::NotEqual, {a[1], integer(0)});
            Expr zeroCondition = call(builtins, BuiltinId::Equal, {a[1], integer(0)});
            return detail::makeCases(builtins, {
                detail::makeCaseBranch(builtins, std::move(ordinary), std::move(nonzero)),
                detail::makeCaseBranch(builtins, innerDerivative, std::move(zeroCondition))});
        }
        break;

    case BuiltinId::LambertW:
        if ((a.size() == 1 || a.size() == 2)
            && (a.size() == 1 || !containsVariable(a[0], variable))) {
            const Expr& z = a.back();
            const Expr w = expression;
            // DLMF 4.13.4には同値な二形式がある。Exp[-W]/(1+W)はW_0(0)=0でも正則であり，
            // 人工的なx!=0とx==0のCases分岐を作らず高階微分を進められるため，記号処理で優先する。
            Expr kernel = divide(builtins,
                call(builtins, BuiltinId::Exp, {negate(builtins, w)}),
                add(builtins, {integer(1), w}));
            return multiply(builtins, {
                derivativeCore(z, variable, builtins, mathematics, angles, assumptions),
                std::move(kernel)});
        }
        break;

    case BuiltinId::Gamma:
        if (a.size() == 1) {
            Expr kernel = multiply(builtins, {
                call(builtins, BuiltinId::Gamma, {a[0]}),
                call(builtins, BuiltinId::Digamma, {a[0]})});
            return chain(std::move(kernel), a[0], variable, builtins, mathematics, angles, assumptions);
        }
        break;
    case BuiltinId::LogGamma:
        if (a.size() == 1)
            return chain(call(builtins, BuiltinId::Digamma, {a[0]}),
                a[0], variable, builtins, mathematics, angles, assumptions);
        break;
    case BuiltinId::Digamma:
        if (a.size() == 1)
            return chain(call(builtins, BuiltinId::Trigamma, {a[0]}),
                a[0], variable, builtins, mathematics, angles, assumptions);
        break;
    case BuiltinId::IncompleteBeta:
        if (a.size() == 3
            && !containsVariable(a[0], variable)
            && !containsVariable(a[1], variable)) {
            Expr xPower = power(builtins, a[2], subtract(builtins, a[0], integer(1)));
            Expr oneMinusXPower = power(builtins,
                subtract(builtins, integer(1), a[2]),
                subtract(builtins, a[1], integer(1)));
            Expr kernel = divide(builtins,
                multiply(builtins, {std::move(xPower), std::move(oneMinusXPower)}),
                call(builtins, BuiltinId::Beta, {a[0], a[1]}));
            return chain(std::move(kernel), a[2], variable, builtins, mathematics, angles, assumptions);
        }
        break;

    case BuiltinId::Beta:
    case BuiltinId::BetaLog:
        if (a.size() == 2) {
            // d log B(a,b) = da (psi(a)-psi(a+b)) + db (psi(b)-psi(a+b)).
            // Beta自体はこれへB(a,b)を掛ける。現在のBetaの正実数domainでも，
            // symbolic analytic continuation上でも同じ局所微分式を使える。
            Expr da = derivativeCore(a[0], variable, builtins, mathematics, angles, assumptions);
            Expr db = derivativeCore(a[1], variable, builtins, mathematics, angles, assumptions);
            Expr sum = add(builtins, {a[0], a[1]});
            Expr psiSum = call(builtins, BuiltinId::Digamma, {sum});
            Expr termA = multiply(builtins, {
                std::move(da),
                subtract(builtins,
                    call(builtins, BuiltinId::Digamma, {a[0]}), psiSum)});
            Expr termB = multiply(builtins, {
                std::move(db),
                subtract(builtins,
                    call(builtins, BuiltinId::Digamma, {a[1]}), std::move(psiSum))});
            Expr logarithmicDerivative = add(
                builtins, {std::move(termA), std::move(termB)});
            if (definition->id == BuiltinId::BetaLog)
                return logarithmicDerivative;
            return multiply(builtins, {
                expression, std::move(logarithmicDerivative)});
        }
        break;

    case BuiltinId::Fma:
        if (a.size() == 3) {
            // symbolic fma[a,b,c]は数学的にはa*b+c。数値評価時の単一丸め契約を
            // 微分ASTへ持ち込まず，exact algebraとして微分する。
            Expr expanded = add(builtins, {multiply(builtins, {a[0], a[1]}), a[2]});
            return derivativeCore(expanded, variable, builtins, mathematics, angles, assumptions);
        }
        break;

    case BuiltinId::Exp:
        if (a.size() == 1)
            return chain(expression, a[0], variable, builtins, mathematics, angles, assumptions);
        break;
    case BuiltinId::Expm1:
        if (a.size() == 1)
            return chain(call(builtins, BuiltinId::Exp, {a[0]}),
                a[0], variable, builtins, mathematics, angles, assumptions);
        break;
    case BuiltinId::Log1p:
        if (a.size() == 1)
            return divide(builtins,
                derivativeCore(a[0], variable, builtins, mathematics, angles, assumptions),
                add(builtins, {integer(1), a[0]}));
        break;

    case BuiltinId::SymbolicIntegral:
        if (a.size() == 2) {
            // 不定積分は原始函数代表元を意味するため、同じ積分変数での微分は被積分函数へ戻す。
            if (a[1].isSymbol() && a[1].asSymbol().sameIdentity(variable))
                return a[0];

            // Leibnizの規則：d/dx ∫_{lo(x)}^{hi(x)} f(t,x)dt=f(hi,x)hi'-f(lo,x)lo'+∫ ∂f/∂x dt。
            if (const auto iterator = evaluation::parseRangeIteratorSpec(a[1])) {
                // 移動する区分境界では，枝だけの微分は跳びの寄与を落とす。
                // 先に通常の定積分を閉じ，閉じなければ外側のDを保持する。
                const auto movingBoundary=[&](auto&& self,const Expr& value,std::size_t depth)->bool {
                    if (depth>32 || !value.isCall()) return false;
                    if (builtins.isCallTo(value,BuiltinId::Cases)) {
                        for (const auto& item:value.asCall().arguments) {
                            const auto branch=detail::caseBranchView(item,builtins);
                            if (branch && branch->condition && containsSymbol(*branch->condition,variable)
                                && containsSymbol(*branch->condition,iterator->variable)) return true;
                        }
                    }
                    if (builtins.isCallTo(value,BuiltinId::Abs) && containsSymbol(value,variable)
                        && containsSymbol(value,iterator->variable)) return true;
                    for (const auto& child:value.asCall().arguments) if (self(self,child,depth+1)) return true;
                    return false;
                };
                if (!iterator->variable.sameIdentity(variable) && movingBoundary(movingBoundary,a[0],0))
                    return unresolvedDerivative(expression,variable,builtins);
                Expr upperDerivative = derivativeCore(
                    iterator->upper, variable, builtins, mathematics, angles, assumptions);
                Expr lowerDerivative = derivativeCore(
                    iterator->lower, variable, builtins, mathematics, angles, assumptions);
                // 動かない端点では被積分函数の端点値を要求しない。
                // 0*f(lo)を作ると，f(lo)の未知の定義域が不要な未評価項を残す。
                Expr upperTerm = expression::exact::isZero(upperDerivative) ? integer(0)
                    : multiply(builtins, {substituteSymbol(a[0], iterator->variable, iterator->upper), upperDerivative});
                Expr lowerTerm = expression::exact::isZero(lowerDerivative) ? integer(0)
                    : multiply(builtins, {substituteSymbol(a[0], iterator->variable, iterator->lower), lowerDerivative});
                Expr boundary = subtract(builtins,
                    std::move(upperTerm), std::move(lowerTerm));

                // 積分記号と外側の微分記号が同名なら，被積分式内では局所変数である。
                // 端点に現れる自由記号だけが外側の変数へ依存する。
                Expr parameterDerivative = iterator->variable.sameIdentity(variable) ? integer(0)
                    : derivativeCore(a[0], variable, builtins, mathematics, angles, assumptions);
                if (parameterDerivative.isNumber() && parameterDerivative.asNumber().isZero())
                    return boundary;

                Expr remaining = call(builtins, BuiltinId::SymbolicIntegral, {
                    std::move(parameterDerivative), a[1]});
                return add(builtins, {std::move(boundary), std::move(remaining)});
            }
        }
        break;

    case BuiltinId::Limit:
        break;

    // これらは一般複素変数に関して正則でない、または現段階で
    // 厳密な微分規則を定義していない。誤ったscalar derivativeを返さない。
    case BuiltinId::Abs:
        if (a.size() == 1) {
            const mathematics::KnowledgeContext knowledge{builtins, mathematics, assumptions};
            if (!knowledge.facts(Expr{variable}).isProvablyReal())
                break;
            if (!knowledge.facts(a[0]).isProvablyReal()) {
                if (smoothRealCurve(a[0], variable, builtins)) {
                    Expr magnitude = call(builtins, BuiltinId::Sqrt, {
                        multiply(builtins, {call(builtins, BuiltinId::Conj, {a[0]}), a[0]})});
                    return derivativeCore(simplify(std::move(magnitude), builtins, mathematics,
                        angles, assumptions), variable, builtins, mathematics, angles, assumptions);
                }
                break;
            }
            Expr derivative = simplify(
                derivativeCore(a[0], variable, builtins, mathematics, angles, assumptions),
                builtins, mathematics, angles, assumptions);
            if (knowledge.prove(mathematics::relation(mathematics::RelationKind::Greater,
                    a[0], integer(0))) == mathematics::TruthValue::True)
                return derivative;
            if (knowledge.prove(mathematics::relation(mathematics::RelationKind::Less,
                    a[0], integer(0))) == mathematics::TruthValue::True)
                return negate(builtins, std::move(derivative));
            std::vector<Expr> branches{
                detail::makeCaseBranch(builtins, derivative,
                    call(builtins, BuiltinId::Greater, {a[0], integer(0)})),
                detail::makeCaseBranch(builtins, negate(builtins, derivative),
                    call(builtins, BuiltinId::Less, {a[0], integer(0)}))};
            Expr atOtherPoints = unresolvedDerivative(expression, variable, builtins);
            bool classifiedPolynomialZeros = false;
            const auto polynomial = toRationalPolynomial(a[0], variable, builtins, {16, 128});
            const auto derivativePolynomial = toRationalPolynomial(derivative, variable, builtins, {16, 128});
            if (polynomial && derivativePolynomial) {
                if (const auto roots = rationalCaseRoots(*polynomial)) {
                    classifiedPolynomialZeros = true;
                    std::vector<Rational> smoothZeros;
                    bool allSmooth = true;
                    for (const Rational& root : *roots) {
                        if (evaluatePolynomial(*derivativePolynomial, root).isZero()) {
                            if (std::find(smoothZeros.begin(), smoothZeros.end(), root) == smoothZeros.end())
                                smoothZeros.push_back(root);
                        }
                        else
                            allSmooth = false;
                    }
                    // 全零点で傾きが零と証明できた多項式だけ，零の既定枝で微分を閉じる。
                    if (allSmooth)
                        atOtherPoints = integer(0);
                    else {
                        for (const Rational& root : smoothZeros)
                            branches.push_back(detail::makeCaseBranch(builtins, integer(0),
                                call(builtins, BuiltinId::Equal, {Expr{variable}, Expr{Number{root}}})));
                    }
                }
            }
            // 内側が微分可能で，値と傾きが共に零なら絶対値の微分も零となる。
            if (!classifiedPolynomialZeros && smoothRealCurve(a[0], variable, builtins)
                && knowledge.prove(mathematics::relation(mathematics::RelationKind::Equal,
                    derivative, integer(0))) != mathematics::TruthValue::False)
                branches.push_back(detail::makeCaseBranch(builtins, integer(0),
                    call(builtins, BuiltinId::LogicalAnd, {
                        call(builtins, BuiltinId::Equal, {a[0], integer(0)}),
                        call(builtins, BuiltinId::Equal, {derivative, integer(0)})})));
            branches.push_back(detail::makeCaseBranch(builtins, std::move(atOtherPoints)));
            return detail::makeCases(builtins, std::move(branches));
        }
        break;
    case BuiltinId::Re:
    case BuiltinId::Im:
    case BuiltinId::Conj:
        if (a.size() == 1) {
            const mathematics::KnowledgeContext knowledge{builtins, mathematics, assumptions};
            if (knowledge.facts(Expr{variable}).isProvablyReal()
                && smoothRealCurve(a[0], variable, builtins))
                return call(builtins, definition->id, {
                    derivativeCore(a[0], variable, builtins, mathematics, angles, assumptions)});
        }
        break;
    case BuiltinId::Sign:
    case BuiltinId::Arg:
    case BuiltinId::GeneralizedBinomial:
    case BuiltinId::FallingFactorial:
    case BuiltinId::RisingFactorial:
        if (a.size() == 2) {
            const auto order = boundedNonnegativeIntegerOrder(a[1]);
            if (order) {
                Expr expanded = finiteFactorialProductForDerivative(
                    a[0], *order, definition->id == BuiltinId::RisingFactorial, builtins);
                if (definition->id == BuiltinId::GeneralizedBinomial)
                    expanded = divide(builtins, std::move(expanded),
                        Expr{Number{numeric::factorial(*order)}});
                return derivativeCore(
                    simplify(std::move(expanded), builtins, mathematics, angles),
                    variable, builtins, mathematics, angles, assumptions);
            }
        }
        break;

    case BuiltinId::Zeta:
    case BuiltinId::Trigamma:
    case BuiltinId::RandSeed:
    case BuiltinId::Rand:
    case BuiltinId::RandInt:
    case BuiltinId::Choice:
    case BuiltinId::RandN:
    case BuiltinId::Factorial:
    case BuiltinId::Derivative:
    case BuiltinId::Floor:
    case BuiltinId::Ceil:
    case BuiltinId::Trunc:
    case BuiltinId::Round:
    case BuiltinId::Frac:
    case BuiltinId::BitAnd:
    case BuiltinId::BitOr:
    case BuiltinId::BitXor:
    case BuiltinId::BitNot:
    case BuiltinId::BitShiftLeft:
    case BuiltinId::BitShiftRight:
    case BuiltinId::BitLength:
    case BuiltinId::BitCount:
    case BuiltinId::BitGet:
    case BuiltinId::Clamp:
    case BuiltinId::Proj:
    case BuiltinId::Gcd:
    case BuiltinId::Lcm:
    case BuiltinId::Mod:
    case BuiltinId::Rem:
    case BuiltinId::Quotient:
    case BuiltinId::IsPrime:
    case BuiltinId::NextPrime:
    case BuiltinId::PreviousPrime:
    case BuiltinId::FactorInteger:
    case BuiltinId::Totient:
    case BuiltinId::Permutation:
    case BuiltinId::Combination:
    case BuiltinId::Fibonacci:
    case BuiltinId::DiscreteFourierTransform:
    case BuiltinId::FastFourierTransform:
    case BuiltinId::InverseFourierTransform:
    case BuiltinId::Convolution:
    case BuiltinId::NextPow2:
    case BuiltinId::Sum:
    case BuiltinId::Product:
    case BuiltinId::Min:
    case BuiltinId::Max:
    case BuiltinId::Mean:
    case BuiltinId::Median:
    case BuiltinId::Mode:
    case BuiltinId::Quantile:
    case BuiltinId::Percentile:
    case BuiltinId::VariancePopulation:
    case BuiltinId::VarianceSample:
    case BuiltinId::StddevPopulation:
    case BuiltinId::StddevSample:
    case BuiltinId::GeometricMean:
    case BuiltinId::HarmonicMean:
    case BuiltinId::Rms:
    case BuiltinId::MedianAbsoluteDeviation:
    case BuiltinId::MeanAbsoluteDeviation:
    case BuiltinId::Skewness:
    case BuiltinId::KurtosisPopulation:
    case BuiltinId::KurtosisSample:
    case BuiltinId::CoefficientVariation:
    case BuiltinId::StandardError:
    case BuiltinId::ZScore:
    case BuiltinId::Iqr:
    case BuiltinId::TrimMean:
    case BuiltinId::WinsorMean:
    case BuiltinId::Winsorized:
    case BuiltinId::Covariance:
    case BuiltinId::Correlation:
    case BuiltinId::SpearmanCorrelation:
    case BuiltinId::PercentRank:
    case BuiltinId::Dimensions:
    case BuiltinId::ArrayRank:
    case BuiltinId::ArrayGet:
    case BuiltinId::Reshape:
    case BuiltinId::Identity:
    case BuiltinId::Zeros:
    case BuiltinId::Trace:
    case BuiltinId::Rows:
    case BuiltinId::Cols:
    case BuiltinId::Diag:
    case BuiltinId::VectorAdd:
    case BuiltinId::VectorSubtract:
    case BuiltinId::VectorScale:
    case BuiltinId::VectorCross:
    case BuiltinId::VectorNorm:
    case BuiltinId::VectorManhattan:
    case BuiltinId::VectorEuclidean:
    case BuiltinId::VectorNormalize:
    case BuiltinId::VectorProject:
    case BuiltinId::VectorAngle:
    case BuiltinId::VectorReflect:
    case BuiltinId::VectorReflectAxis:
    case BuiltinId::VectorSum:
    case BuiltinId::VectorInner:
    case BuiltinId::VectorOuter:
    case BuiltinId::VectorRejection:
    case BuiltinId::OrthogonalQ:
    case BuiltinId::OrthonormalQ:
    case BuiltinId::LinearIndependentQ:
    case BuiltinId::GramSchmidt:
    case BuiltinId::Gradient:
    case BuiltinId::Divergence:
    case BuiltinId::Curl:
    case BuiltinId::Laplacian:
    case BuiltinId::Jacobian:
    case BuiltinId::Hessian:
    case BuiltinId::DirectionalDerivative:
    case BuiltinId::Transpose:
    case BuiltinId::MatrixAdd:
    case BuiltinId::MatrixMultiply:
    case BuiltinId::Determinant:
    case BuiltinId::Inverse:
    case BuiltinId::Rref:
    case BuiltinId::Rank:
    case BuiltinId::SolveLinear:
    case BuiltinId::NullSpace:
    case BuiltinId::LuDecomposition:
    case BuiltinId::QrDecomposition:
    case BuiltinId::SingularValueDecomposition:
    case BuiltinId::ConditionNumber:
    case BuiltinId::LeastSquares:
    case BuiltinId::PseudoInverse:
    case BuiltinId::CharacteristicPolynomial:
    case BuiltinId::Eigenvalues:
    case BuiltinId::Eigenvectors:
    case BuiltinId::Eigensystem:
    case BuiltinId::ConjugateTranspose:
    case BuiltinId::Length:
    case BuiltinId::NumericDerivative:
    case BuiltinId::NumericIntegral:
    case BuiltinId::NumericalApproximation:
    case BuiltinId::Precision:
    case BuiltinId::Map:
    case BuiltinId::Range:
    case BuiltinId::Table:
    case BuiltinId::Accuracy:
    case BuiltinId::Explain:
    case BuiltinId::Rationalize:
    case BuiltinId::Root:
    case BuiltinId::Simplify:
    case BuiltinId::FullSimplify:
    case BuiltinId::Expand:
    case BuiltinId::Factor:
    case BuiltinId::Collect:
    case BuiltinId::Cases:
        {
            if (const auto derivative = differentiateRationalCases(
                    expression, variable, builtins, mathematics, angles, assumptions))
                return *derivative;
            std::vector<Expr> branches;
            std::vector<Expr> boundaryConditions;
            branches.reserve(a.size());
            bool safe = true;
            bool strictVariableConditionSeen = false;
            for (const Expr& branchExpression : a) {
                if (!isHead(branchExpression, builtins, BuiltinId::CaseBranch)
                    || branchExpression.asCall().arguments.empty()
                    || branchExpression.asCall().arguments.size() > 2) {
                    safe = false;
                    break;
                }
                const auto& branch = branchExpression.asCall().arguments;
                std::optional<Expr> derivativeCondition;
                if (branch.size() == 2) {
                    derivativeCondition = branch[1];
                    if (containsVariable(branch[1], variable)) {
                        if (!branch[1].isCall()) {
                            safe = false;
                            break;
                        }
                        const auto* conditionDefinition = builtins.find(branch[1].asCall().head);
                        if (!conditionDefinition
                            || branch[1].asCall().arguments.size() != 2) {
                            safe = false;
                            break;
                        }

                        // casesの各枝をそのまま微分できるのは領域内部だけである。
                        // <=/>=の閉境界では隣接枝との接続を別途証明する必要があるため，
                        // 証明できない境界には値を捏造せずD[...]を明示的に残す。
                        if (conditionDefinition->id == BuiltinId::GreaterEqual
                            || conditionDefinition->id == BuiltinId::LessEqual) {
                            const auto& conditionArguments = branch[1].asCall().arguments;
                            const BuiltinId strictId = conditionDefinition->id == BuiltinId::GreaterEqual
                                ? BuiltinId::Greater : BuiltinId::Less;
                            derivativeCondition = call(builtins, strictId, {
                                conditionArguments[0], conditionArguments[1]});
                            Expr boundary = call(builtins, BuiltinId::Equal, {
                                conditionArguments[0], conditionArguments[1]});
                            if (std::find(boundaryConditions.begin(), boundaryConditions.end(), boundary)
                                == boundaryConditions.end())
                                boundaryConditions.push_back(std::move(boundary));
                        }
                        else if (conditionDefinition->id == BuiltinId::Greater
                            || conditionDefinition->id == BuiltinId::Less) {
                            strictVariableConditionSeen = true;
                        }
                        else if (conditionDefinition->id == BuiltinId::NotEqual
                            && toExpressionPolynomial(subtract(builtins,
                                    branch[1].asCall().arguments[0],
                                    branch[1].asCall().arguments[1]),
                                variable, builtins, mathematics, angles)) {
                            // 多項式が非零である領域は開集合なので，逆行列の定義域内で
                            // 成分を微分できる。既定枝の零点には従来どおりDを残す。
                            strictVariableConditionSeen = true;
                        }
                        else {
                            // Equalや一般のNotEqualはpolylogやcardinal函数の可除特異点を
                            // 表すことがあり，孤立枝の値を微分しても周囲の函数の導函数には
                            // ならない。複合条件も境界解析を要するため未評価のまま保持する。
                            safe = false;
                            break;
                        }
                    }
                }

                if (branch.size() == 1 && !boundaryConditions.empty()) {
                    for (Expr& boundary : boundaryConditions)
                        branches.push_back(detail::makeCaseBranch(
                            builtins, unresolvedDerivative(expression, variable, builtins),
                            std::move(boundary)));
                    boundaryConditions.clear();
                }

                auto branchAssumptions = assumptions;
                if (derivativeCondition) {
                    const auto local = mathematics::parseAssumptions(*derivativeCondition, builtins, mathematics);
                    for (const auto& predicate : local.predicates())
                        branchAssumptions.add(predicate);
                }
                Expr branchDerivative = branch.size() == 1 && strictVariableConditionSeen
                    ? unresolvedDerivative(expression, variable, builtins)
                    : derivativeCore(branch[0], variable, builtins, mathematics, angles, branchAssumptions);
                if (branch.size() == 2 && isHead(branch[1], builtins, BuiltinId::NotEqual)
                    && (branchDerivative.isArray() || branchDerivative.isList())) {
                    const simplification::SimplificationContext guardedContext{
                        builtins, mathematics, angles,
                        branchAssumptions};
                    branchDerivative = expression::transformBraceLeaves(branchDerivative, [&](const Expr& leaf) {
                        const auto normalized = normalizeRationalExpression(
                            leaf, variable, builtins, mathematics, angles);
                        return simplification::Simplifier{}.simplify(
                            normalized ? *normalized : leaf, guardedContext);
                    });
                }
                // x依存の狭義不等式の後にあるdefault枝にはその境界点が含まれ得る。
                // そこでdefault値を直接微分すると，abs[x]型の非微分可能点へ偽の値を
                // 与えるため，補集合を内部と境界へ分割できない場合はD[...]を保持する。
                branches.push_back(detail::makeCaseBranch(
                    builtins, std::move(branchDerivative), std::move(derivativeCondition)));
            }
            if (safe) {
                for (Expr& boundary : boundaryConditions)
                    branches.push_back(detail::makeCaseBranch(
                        builtins, unresolvedDerivative(expression, variable, builtins),
                        std::move(boundary)));
                return detail::makeCases(builtins, std::move(branches));
            }
        }
        break;
    case BuiltinId::ImplicitDerivative:
    case BuiltinId::InverseDerivative:
    case BuiltinId::ParametricDerivative:
    case BuiltinId::SmoothQ:
    case BuiltinId::CaseBranch:
    case BuiltinId::Solve:
    case BuiltinId::GroebnerBasis:
    case BuiltinId::PolynomialReduce:
    case BuiltinId::Set:
    case BuiltinId::SetDelayed:
    case BuiltinId::Rule:
    case BuiltinId::Less:
    case BuiltinId::LessEqual:
    case BuiltinId::Greater:
    case BuiltinId::GreaterEqual:
    case BuiltinId::Equal:
    case BuiltinId::NotEqual:
    case BuiltinId::LogicalAnd:
    case BuiltinId::Element:
    case BuiltinId::If:
    case BuiltinId::History:
    case BuiltinId::InputHistory:
    case BuiltinId::OutputHistory:
    case BuiltinId::Exit:
    case BuiltinId::Clear:
    case BuiltinId::Definitions:
    case BuiltinId::Undefine:
    case BuiltinId::AngleMode:
    case BuiltinId::Series:
    case BuiltinId::SeriesCoefficient:
    case BuiltinId::SeriesCoefficients:
    case BuiltinId::SeriesTerms:
    case BuiltinId::SolutionValues:
    case BuiltinId::Residue:
    case BuiltinId::MinimalPolynomial:
        break;
    case BuiltinId::SeriesData:
        if (const auto series = parseSeriesData(expression, builtins))
            if (auto derivative = differentiateSeriesExpression(
                    *series, variable, builtins, mathematics, angles))
                return *derivative;
        break;
    case BuiltinId::Normal:
    case BuiltinId::ToNormal:
    case BuiltinId::Plot:
    case BuiltinId::ParametricPlot:
    case BuiltinId::ListPlot:
    case BuiltinId::Show:
    case BuiltinId::Export:
    case BuiltinId::UnitApplied:
        break;
    }

    return unresolvedDerivative(expression, variable, builtins);
}

[[nodiscard]] std::size_t saturatedTriangularWork(std::uint64_t order) {
    constexpr std::size_t maximum = std::numeric_limits<std::size_t>::max();
    if (order > static_cast<std::uint64_t>(maximum))
        return maximum;

    const std::size_t n = static_cast<std::size_t>(order);
    if (n == maximum)
        return maximum;
    std::size_t lhs = n;
    std::size_t rhs = n + 1;
    if ((lhs & 1U) == 0)
        lhs /= 2;
    else
        rhs /= 2;
    if (lhs != 0 && rhs > maximum / lhs)
        return maximum;
    return lhs * rhs;
}

void chargeRepeatedDerivativeWork(std::uint64_t order) {
    // 高階微分fast pathの係数漸化式は O(n^2) 個の係数更新を行う。
    // orderそのものに固定境界を置かず，実更新数をrequest budgetへ先払いして
    // 巨大orderではvector確保やBigInt生成へ入る前に停止する。
    evaluation::consumeEvaluationBudget(
        evaluation::EvaluationResource::EvaluationStep,
        saturatedTriangularWork(order));
}

void checkRationalCoefficientBits(const Rational& value) {
    evaluation::checkEvaluationBigIntegerBits(std::max(
        value.numerator().bitLength(), value.denominator().bitLength()));
}

[[nodiscard]] Expr polylogOrderShift(
    const Expr& order,
    std::uint64_t shift,
    const Expr& z,
    const evaluation::BuiltinRegistry& builtins) {
    Expr lowered = order;
    if (shift != 0) {
        if (order.isNumber() && order.asNumber().isReal()) {
            const Rational shifted = order.asNumber().asReal().toRational()
                - Rational{BigInt::fromUnsigned(shift)};
            lowered = Expr{Number{numeric::RealNumber{shifted}}};
        }
        else
            lowered = subtract(builtins, order, integer(static_cast<std::int64_t>(shift)));
    }
    if (lowered.isNumber() && lowered.asNumber().isReal()) {
        const auto rationalOrder = lowered.asNumber().asReal().toRational();
        if (rationalOrder == Rational{BigInt{1}})
            return negate(builtins, call(builtins, BuiltinId::Log, {
                subtract(builtins, integer(1), z)}));
        if (rationalOrder == Rational{BigInt{0}})
            return divide(builtins, z, subtract(builtins, integer(1), z));
    }
    return call(builtins, BuiltinId::Polylog, {std::move(lowered), z});
}

[[nodiscard]] std::optional<Expr> repeatedQuadraticExponentialDerivative(
    const Expr& expression,
    const expression::Symbol& variable,
    std::uint64_t order,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    if (order == 0)
        return std::nullopt;

    // 数値積分のaffine変換後などに生じる c*exp[q(x)] も同じ漸化式で扱う。
    // exp以外の因子は微分変数に依存しないものだけを許し，戻り値では元の
    // expression全体を共通因子として保持する。
    const Expr* exponential = nullptr;
    if (isHead(expression, builtins, BuiltinId::Exp)
        && expression.asCall().arguments.size() == 1) {
        exponential = &expression;
    }
    else if (isHead(expression, builtins, BuiltinId::Multiply)) {
        for (const Expr& factor : expression.asCall().arguments) {
            if (isHead(factor, builtins, BuiltinId::Exp)
                && factor.asCall().arguments.size() == 1
                && containsVariable(factor.asCall().arguments[0], variable)) {
                if (exponential)
                    return std::nullopt;
                exponential = &factor;
                continue;
            }
            if (containsVariable(factor, variable))
                return std::nullopt;
        }
    }
    if (!exponential)
        return std::nullopt;

    const Expr& exponent = exponential->asCall().arguments[0];
    if (!containsVariable(exponent, variable))
        return std::nullopt;

    // exact quadratic exponentではP_nを式木として微分・展開せず，
    // 係数vector上で P_(n+1)=P'_n+q'P_n を更新する。
    if (const auto q = toRationalPolynomial(
            exponent, variable, builtins, PolynomialConversionOptions{3, 16});
        q && q->degree() <= 2) {
        const Rational q0 = q->coefficient(0);
        static_cast<void>(q0);
        const Rational linear = q->coefficient(1);
        const Rational quadratic = q->coefficient(2);
        const Rational slope = Rational{BigInt{2}} * quadratic;
        chargeRepeatedDerivativeWork(order);
        std::vector<Rational> coefficients{Rational{BigInt{1}}};
        for (std::uint64_t n = 0; n < order; ++n) {
            std::vector<Rational> next(coefficients.size() + 1, Rational{BigInt{0}});
            for (std::size_t i = 0; i < coefficients.size(); ++i) {
                if (i != 0)
                    next[i - 1] += Rational{BigInt::fromUnsigned(i)} * coefficients[i];
                next[i] += linear * coefficients[i];
                next[i + 1] += slope * coefficients[i];
            }
            while (next.size() > 1 && next.back().isZero())
                next.pop_back();
            for (const Rational& coefficient : next)
                checkRationalCoefficientBits(coefficient);
            coefficients = std::move(next);
        }
        RationalPolynomial polynomial{std::move(coefficients)};
        Expr factor = polynomialToExpandedExpr(polynomial, variable, builtins);
        return multiply(builtins, {std::move(factor), expression});
    }

    Expr first = simplify(
        derivativeCore(exponent, variable, builtins, mathematics, angles),
        builtins, mathematics, angles);
    Expr second = simplify(
        derivativeCore(first, variable, builtins, mathematics, angles),
        builtins, mathematics, angles);
    Expr third = simplify(
        derivativeCore(second, variable, builtins, mathematics, angles),
        builtins, mathematics, angles);
    if (!(third.isNumber() && third.asNumber().isZero()))
        return std::nullopt;

    chargeRepeatedDerivativeWork(order);
    // 第三導函数が零であるqを持つexp[q(x)]には，P_0=1，P_(n+1)=P'_n+q'P_nを使う。
    // 共通の指数因子を外に保ち，一般の積の規則で繰り返し展開しない。
    Expr polynomial = integer(1);
    for (std::uint64_t n = 0; n < order; ++n) {
        Expr derivative = simplify(
            derivativeCore(polynomial, variable, builtins, mathematics, angles),
            builtins, mathematics, angles);
        polynomial = simplify(
            add(builtins, {
                std::move(derivative),
                multiply(builtins, {first, polynomial})}),
            builtins, mathematics, angles);
    }
    polynomial = expandExpression(polynomial, builtins, mathematics, angles, {256});
    return multiply(builtins, {std::move(polynomial), expression});
}


[[nodiscard]] std::vector<Rational> derivativeCoefficients(
    const std::vector<Rational>& coefficients) {
    if (coefficients.size() <= 1)
        return {Rational{BigInt{0}}};
    std::vector<Rational> result(coefficients.size() - 1, Rational{BigInt{0}});
    for (std::size_t i = 1; i < coefficients.size(); ++i)
        result[i - 1] = Rational{BigInt::fromUnsigned(i)} * coefficients[i];
    return result;
}

void trimPolynomialCoefficients(std::vector<Rational>& coefficients) {
    while (coefficients.size() > 1 && coefficients.back().isZero())
        coefficients.pop_back();
}

[[nodiscard]] std::vector<Rational> addCoefficientVectors(
    const std::vector<Rational>& lhs,
    const std::vector<Rational>& rhs,
    int rhsSign = 1) {
    std::vector<Rational> result(
        std::max(lhs.size(), rhs.size()), Rational{BigInt{0}});
    for (std::size_t i = 0; i < lhs.size(); ++i)
        result[i] += lhs[i];
    for (std::size_t i = 0; i < rhs.size(); ++i)
        result[i] += rhsSign > 0 ? rhs[i] : -rhs[i];
    trimPolynomialCoefficients(result);
    return result;
}

[[nodiscard]] std::vector<Rational> multiplyCoefficientVectors(
    const std::vector<Rational>& lhs,
    const std::vector<Rational>& rhs) {
    if ((lhs.size() == 1 && lhs[0].isZero())
        || (rhs.size() == 1 && rhs[0].isZero()))
        return {Rational{BigInt{0}}};
    std::vector<Rational> result(
        lhs.size() + rhs.size() - 1, Rational{BigInt{0}});
    for (std::size_t i = 0; i < lhs.size(); ++i)
        for (std::size_t j = 0; j < rhs.size(); ++j)
            result[i + j] += lhs[i] * rhs[j];
    trimPolynomialCoefficients(result);
    return result;
}

[[nodiscard]] std::vector<Rational> polynomialDerivativeCoefficients(
    const RationalPolynomial& polynomial) {
    return derivativeCoefficients(polynomial.coefficients());
}

[[nodiscard]] std::optional<Expr> repeatedExponentialTrigPolynomialDerivative(
    const Expr& expression,
    const expression::Symbol& variable,
    std::uint64_t order,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    static_cast<void>(mathematics);
    if (order == 0 || !isHead(expression, builtins, BuiltinId::Multiply)
        || angles.defaultUnit() != mathematics::AngleUnit::Radian)
        return std::nullopt;

    const Expr* exponential = nullptr;
    const Expr* trig = nullptr;
    BuiltinId trigId = BuiltinId::Sin;
    Rational scalar{BigInt{1}};
    std::vector<const Expr*> pendingFactors;
    pendingFactors.reserve(expression.asCall().arguments.size());
    for (const Expr& factor : expression.asCall().arguments)
        pendingFactors.push_back(&factor);
    while (!pendingFactors.empty()) {
        const Expr& factor = *pendingFactors.back();
        pendingFactors.pop_back();
        if (isHead(factor, builtins, BuiltinId::Multiply)) {
            for (const Expr& nested : factor.asCall().arguments)
                pendingFactors.push_back(&nested);
            continue;
        }
        if (factor.isNumber() && factor.asNumber().isReal()) {
            scalar *= factor.asNumber().asReal().toRational();
            continue;
        }
        if (!exponential && isHead(factor, builtins, BuiltinId::Exp)
            && factor.asCall().arguments.size() == 1) {
            exponential = &factor;
            continue;
        }
        if (!trig && (isHead(factor, builtins, BuiltinId::Sin)
                || isHead(factor, builtins, BuiltinId::Cos))
            && factor.asCall().arguments.size() == 1) {
            trig = &factor;
            trigId = isHead(factor, builtins, BuiltinId::Sin)
                ? BuiltinId::Sin : BuiltinId::Cos;
            continue;
        }
        return std::nullopt;
    }
    if (!exponential || !trig || scalar.isZero())
        return std::nullopt;

    const Expr& exponent = exponential->asCall().arguments[0];
    const Expr& phase = trig->asCall().arguments[0];
    if (explicitAngleUnit(phase, builtins))
        return std::nullopt;
    const auto q = toRationalPolynomial(
        exponent, variable, builtins, PolynomialConversionOptions{3, 16});
    const auto p = toRationalPolynomial(
        phase, variable, builtins, PolynomialConversionOptions{3, 16});
    if (!q || !p || q->degree() > 2 || p->degree() > 2)
        return std::nullopt;

    // e^q(A sin p + B cos p) を保ったまま
    // A_(n+1)=A'_n+q'A_n-p'B_n,
    // B_(n+1)=B'_n+q'B_n+p'A_n を有理係数vector上で更新する。
    // generic product ruleを反復しないため，式木の指数的膨張を避けられる。
    chargeRepeatedDerivativeWork(order);
    const auto qPrime = polynomialDerivativeCoefficients(*q);
    const auto pPrime = polynomialDerivativeCoefficients(*p);
    std::vector<Rational> a{trigId == BuiltinId::Sin ? scalar : Rational{BigInt{0}}};
    std::vector<Rational> b{trigId == BuiltinId::Cos ? scalar : Rational{BigInt{0}}};
    for (std::uint64_t n = 0; n < order; ++n) {
        const auto da = derivativeCoefficients(a);
        const auto db = derivativeCoefficients(b);
        auto nextA = addCoefficientVectors(da, multiplyCoefficientVectors(qPrime, a));
        nextA = addCoefficientVectors(nextA, multiplyCoefficientVectors(pPrime, b), -1);
        auto nextB = addCoefficientVectors(db, multiplyCoefficientVectors(qPrime, b));
        nextB = addCoefficientVectors(nextB, multiplyCoefficientVectors(pPrime, a));
        for (const Rational& coefficient : nextA)
            checkRationalCoefficientBits(coefficient);
        for (const Rational& coefficient : nextB)
            checkRationalCoefficientBits(coefficient);
        a = std::move(nextA);
        b = std::move(nextB);
    }

    Expr sinTerm = integer(0);
    if (!(a.size() == 1 && a[0].isZero()))
        sinTerm = multiply(builtins, {
            polynomialToExpandedExpr(RationalPolynomial{a}, variable, builtins),
            call(builtins, BuiltinId::Sin, {phase})});
    Expr cosTerm = integer(0);
    if (!(b.size() == 1 && b[0].isZero()))
        cosTerm = multiply(builtins, {
            polynomialToExpandedExpr(RationalPolynomial{b}, variable, builtins),
            call(builtins, BuiltinId::Cos, {phase})});
    Expr trigCombination = integer(0);
    if (a.size() == 1 && a[0].isZero())
        trigCombination = std::move(cosTerm);
    else if (b.size() == 1 && b[0].isZero())
        trigCombination = std::move(sinTerm);
    else
        trigCombination = add(builtins, {std::move(sinTerm), std::move(cosTerm)});
    return multiply(builtins, {exponential ? *exponential : call(builtins, BuiltinId::Exp, {exponent}),
        std::move(trigCombination)});
}

[[nodiscard]] std::optional<Expr> repeatedDirectLambertDerivative(
    const Expr& expression,
    const expression::Symbol& variable,
    std::uint64_t order,
    const evaluation::BuiltinRegistry& builtins) {
    if (order == 0
        || order > static_cast<std::uint64_t>(std::numeric_limits<std::int64_t>::max())
        || !isHead(expression, builtins, BuiltinId::LambertW))
        return std::nullopt;
    const auto& arguments = expression.asCall().arguments;
    if ((arguments.size() != 1 && arguments.size() != 2)
        || !arguments.back().isSymbol()
        || !arguments.back().asSymbol().sameIdentity(variable)
        || (arguments.size() == 2 && containsVariable(arguments[0], variable)))
        return std::nullopt;

    chargeRepeatedDerivativeWork(order - 1);
    // DLMF 4.13.4_1--4.13.4_2:
    // D^n W = exp[-n W] p_(n-1)(W)/(1+W)^(2n-1),
    // p_0=1, p_n=(1+W)p'_(n-1)+(1-n(W+3))p_(n-1).
    // 係数をexact BigIntで更新し，x=0のremovable singularityを人工的に作らない。
    std::vector<BigInt> coefficients{BigInt{1}};
    for (std::uint64_t n = 1; n < order; ++n) {
        std::vector<BigInt> next(coefficients.size() + 1, BigInt{0});
        const BigInt nBig = BigInt::fromUnsigned(n);
        const BigInt constantFactor = BigInt{1} - BigInt::fromUnsigned(3 * n);
        for (std::size_t i = 0; i < coefficients.size(); ++i) {
            const BigInt& coefficient = coefficients[i];
            next[i] += constantFactor * coefficient;
            next[i + 1] -= nBig * coefficient;
            if (i == 0)
                continue;
            const BigInt iBig = BigInt::fromUnsigned(i);
            next[i - 1] += iBig * coefficient;
            next[i] += iBig * coefficient;
        }
        for (const BigInt& coefficient : next)
            evaluation::checkEvaluationBigIntegerBits(coefficient.bitLength());
        coefficients = std::move(next);
    }

    const Expr w = expression;
    std::vector<Expr> polynomialTerms;
    polynomialTerms.reserve(coefficients.size());
    for (std::size_t i = 0; i < coefficients.size(); ++i) {
        const BigInt& coefficient = coefficients[i];
        if (coefficient.isZero())
            continue;
        Expr monomial = i == 0
            ? integer(1)
            : (i == 1 ? w : power(builtins, w, integer(static_cast<std::int64_t>(i))));
        if (coefficient == BigInt{-1})
            monomial = negate(builtins, std::move(monomial));
        else if (!(coefficient == BigInt{1}))
            monomial = multiply(builtins, {
                Expr{Number{coefficient}}, std::move(monomial)});
        polynomialTerms.push_back(std::move(monomial));
    }
    Expr polynomial = polynomialTerms.size() == 1
        ? std::move(polynomialTerms.front())
        : add(builtins, std::move(polynomialTerms));
    Expr exponential = call(builtins, BuiltinId::Exp, {
        multiply(builtins, {
            integer(-static_cast<std::int64_t>(order)), w})});
    Expr denominator = power(builtins,
        add(builtins, {integer(1), w}),
        integer(static_cast<std::int64_t>(2 * order - 1)));
    return divide(builtins,
        multiply(builtins, {std::move(polynomial), std::move(exponential)}),
        std::move(denominator));
}

[[nodiscard]] bool isAdditiveExpression(
    const Expr& expression,
    const evaluation::BuiltinRegistry& builtins) {
    return isHead(expression, builtins, BuiltinId::Add)
        || isHead(expression, builtins, BuiltinId::Subtract)
        || isHead(expression, builtins, BuiltinId::Negate);
}

void appendDerivativeLinearTerms(
    const Expr& expression,
    Rational coefficient,
    std::vector<Expr>& terms,
    const evaluation::BuiltinRegistry& builtins,
    std::size_t depth = 0) {
    if (coefficient.isZero())
        return;

    if (depth <= 64 && isHead(expression, builtins, BuiltinId::Add)) {
        for (const Expr& argument : expression.asCall().arguments)
            appendDerivativeLinearTerms(
                argument, coefficient, terms, builtins, depth + 1);
        return;
    }
    if (depth <= 64 && isHead(expression, builtins, BuiltinId::Subtract)
        && expression.asCall().arguments.size() == 2) {
        appendDerivativeLinearTerms(
            expression.asCall().arguments[0], coefficient, terms, builtins, depth + 1);
        appendDerivativeLinearTerms(
            expression.asCall().arguments[1], -coefficient, terms, builtins, depth + 1);
        return;
    }
    if (depth <= 64 && isHead(expression, builtins, BuiltinId::Negate)
        && expression.asCall().arguments.size() == 1) {
        appendDerivativeLinearTerms(
            expression.asCall().arguments[0], -coefficient, terms, builtins, depth + 1);
        return;
    }

    // exactな有理scalarだけを加法子へ分配する。一般expandを呼ばず，
    // 高階product ruleで生じる2(A-B)のような形だけを平坦化する。
    if (depth <= 64 && isHead(expression, builtins, BuiltinId::Multiply)) {
        Rational scalar = coefficient;
        const Expr* additive = nullptr;
        bool compatible = true;
        for (const Expr& factor : expression.asCall().arguments) {
            if (factor.isNumber() && factor.asNumber().isReal()) {
                scalar *= factor.asNumber().asReal().toRational();
                continue;
            }
            if (!additive && isAdditiveExpression(factor, builtins)) {
                additive = &factor;
                continue;
            }
            compatible = false;
            break;
        }
        if (compatible && additive) {
            appendDerivativeLinearTerms(
                *additive, scalar, terms, builtins, depth + 1);
            return;
        }
    }

    if (coefficient == Rational{BigInt{1}})
        terms.push_back(expression);
    else if (coefficient == Rational{BigInt{-1}})
        terms.push_back(negate(builtins, expression));
    else
        terms.push_back(multiply(builtins, {
            Expr{Number{coefficient}}, expression}));
}

[[nodiscard]] std::optional<Expr> repeatedDirectPolylogDerivative(
    const Expr& expression,
    const expression::Symbol& variable,
    std::uint64_t order,
    const evaluation::BuiltinRegistry& builtins) {
    if (order == 0
        || order > static_cast<std::uint64_t>(std::numeric_limits<std::int64_t>::max())
        || !isHead(expression, builtins, BuiltinId::Polylog)
        || expression.asCall().arguments.size() != 2)
        return std::nullopt;
    const auto& arguments = expression.asCall().arguments;
    if (containsVariable(arguments[0], variable)
        || !arguments[1].isSymbol()
        || !arguments[1].asSymbol().sameIdentity(variable))
        return std::nullopt;

    chargeRepeatedDerivativeWork(order);
    // D^n=z^-n*theta(theta-1)...(theta-n+1)，theta=z Dを使う。theta^k Li_s=Li_{s-k}であり，
    // 係数は符号付き第一種Stirling数s(n,k)となる。
    std::vector<BigInt> stirling(static_cast<std::size_t>(order + 1), BigInt{0});
    stirling[0] = BigInt{1};
    for (std::uint64_t n = 1; n <= order; ++n) {
        std::vector<BigInt> next(static_cast<std::size_t>(order + 1), BigInt{0});
        for (std::uint64_t k = 1; k <= n; ++k) {
            next[static_cast<std::size_t>(k)] =
                stirling[static_cast<std::size_t>(k - 1)]
                - BigInt::fromUnsigned(n - 1) * stirling[static_cast<std::size_t>(k)];
            evaluation::checkEvaluationBigIntegerBits(
                next[static_cast<std::size_t>(k)].bitLength());
        }
        stirling = std::move(next);
    }

    std::vector<Expr> terms;
    terms.reserve(static_cast<std::size_t>(order));
    const Expr z = arguments[1];
    for (std::uint64_t k = 1; k <= order; ++k) {
        const BigInt& coefficient = stirling[static_cast<std::size_t>(k)];
        if (coefficient.isZero())
            continue;
        Expr term = polylogOrderShift(arguments[0], k, z, builtins);
        if (!(coefficient == BigInt{1}))
            term = multiply(builtins, {Expr{Number{coefficient}}, std::move(term)});
        terms.push_back(std::move(term));
    }
    Expr ordinary = divide(
        builtins, add(builtins, std::move(terms)),
        power(builtins, z, integer(static_cast<std::int64_t>(order))));

    BigInt factorial{1};
    for (std::uint64_t k = 2; k <= order; ++k) {
        factorial *= BigInt::fromUnsigned(k);
        evaluation::checkEvaluationBigIntegerBits(factorial.bitLength());
    }
    Expr atZero = divide(
        builtins, Expr{Number{factorial}},
        power(builtins, Expr{Number{BigInt::fromUnsigned(order)}}, arguments[0]));
    return detail::makeCases(builtins, {
        detail::makeCaseBranch(builtins, std::move(ordinary),
            call(builtins, BuiltinId::NotEqual, {z, integer(0)})),
        detail::makeCaseBranch(builtins, std::move(atZero),
            call(builtins, BuiltinId::Equal, {z, integer(0)}))});
}

} // namespace

std::optional<Expr> differentiateKnownRepeatedExpression(
    const Expr& expression,
    const expression::Symbol& variable,
    std::uint64_t order,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    if (auto exponential = repeatedQuadraticExponentialDerivative(
            expression, variable, order, builtins, mathematics, angles))
        return simplify(std::move(*exponential), builtins, mathematics, angles);
    if (auto exponentialTrig = repeatedExponentialTrigPolynomialDerivative(
            expression, variable, order, builtins, mathematics, angles))
        return simplify(std::move(*exponentialTrig), builtins, mathematics, angles);
    if (auto lambert = repeatedDirectLambertDerivative(
            expression, variable, order, builtins))
        return simplify(std::move(*lambert), builtins, mathematics, angles);
    if (auto polylog = repeatedDirectPolylogDerivative(
            expression, variable, order, builtins))
        return simplify(std::move(*polylog), builtins, mathematics, angles);
    return std::nullopt;
}

Expr canonicalizeDerivativeOutput(
    const Expr& expression,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    if (!isAdditiveExpression(expression, builtins))
        return expression;

    std::vector<Expr> terms;
    appendDerivativeLinearTerms(
        expression, Rational{BigInt{1}}, terms, builtins);
    if (terms.empty())
        return integer(0);
    Expr flattened = terms.size() == 1
        ? std::move(terms.front())
        : add(builtins, std::move(terms));
    return simplify(std::move(flattened), builtins, mathematics, angles);
}

mathematics::AssumptionSet differentiationAssumptions(
    const mathematics::AssumptionSet& assumptions, const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins, const mathematics::MathRegistry& mathematics) {
    mathematics::AssumptionSet result;
    mathematics::AssumptionSet domainEvidence;
    for (const auto& predicate : assumptions.predicates()) {
        if (const auto* relation = std::get_if<mathematics::RelationPredicate>(&predicate)) {
            // x==0の点が実数でも，微分変数の周囲を実軸へ限定する根拠にはならない。
            if (relation->relation != mathematics::RelationKind::Equal)
                domainEvidence.add(predicate);
            if ((relation->relation == mathematics::RelationKind::Equal
                    || relation->relation == mathematics::RelationKind::LessEqual
                    || relation->relation == mathematics::RelationKind::GreaterEqual)
                && (containsVariable(relation->lhs, variable) || containsVariable(relation->rhs, variable)))
                continue;
        }
        else {
            domainEvidence.add(predicate);
            const auto& membership = std::get<mathematics::DomainPredicate>(predicate);
            if (membership.expression == Expr{variable}
                && (membership.domain == mathematics::NumericDomain::Integer
                    || membership.domain == mathematics::NumericDomain::Rational))
                continue;
        }
        result.add(predicate);
    }
    const mathematics::KnowledgeContext knowledge{builtins, mathematics, domainEvidence};
    if (knowledge.facts(Expr{variable}).isProvablyReal())
        result.add(mathematics::elementOf(Expr{variable}, mathematics::NumericDomain::Real));
    return result;
}

Expr differentiateExpression(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const mathematics::AssumptionSet& assumptions) {
    const auto local = differentiationAssumptions(assumptions, variable, builtins, mathematics);
    const Expr prepared = local.empty() ? expression
        : simplify(expression, builtins, mathematics, angles, local);
    return simplify(
        derivativeCore(prepared, variable, builtins, mathematics, angles, local),
        builtins, mathematics, angles, local);
}

std::optional<CurveDerivativeResult> differentiateCurveExpression(
    const Expr& expression, const expression::Symbol& dependent,
    const expression::Symbol& variable, std::uint64_t order, CurveDerivativeKind kind,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const mathematics::AssumptionSet& assumptions) {
    using mathematics::RelationKind;
    using mathematics::TruthValue;
    auto local = differentiationAssumptions(assumptions, variable, builtins, mathematics);
    if (kind == CurveDerivativeKind::Implicit)
        local = differentiationAssumptions(local, dependent, builtins, mathematics);
    mathematics::AssumptionSet conditions = assumptions;
    mathematics::AssumptionSet regular = local;
    const auto collectDomain = [&](const Expr& value) {
        const auto domain = mathematics::expressionDomainConditions(value, builtins, mathematics);
        if (!domain) return false;
        const mathematics::KnowledgeContext knowledge{builtins, mathematics, regular};
        for (const auto& predicate : domain->predicates()) {
            const auto proved = knowledge.prove(predicate);
            if (proved == TruthValue::False) return false;
            if (proved != TruthValue::True) conditions.add(predicate);
            regular.add(predicate);
        }
        return true;
    };
    const auto requireNonZero = [&](const Expr& value) {
        // 逆数の定義条件を使い，積・整数冪の非零条件を因子へ分解する。
        return collectDomain(divide(builtins, integer(1), value));
    };
    const auto unresolved = [&](auto&& self, const Expr& value) -> bool {
        evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::EvaluationStep);
        if (isHead(value, builtins, BuiltinId::Derivative)) return true;
        if (!value.isCall()) return false;
        return std::ranges::any_of(value.asCall().arguments,
            [&](const Expr& child) { return self(self, child); });
    };
    const auto differentiate = [&](const Expr& value, const expression::Symbol& symbol) {
        // 曲線の等式を偏微分の近傍の恒等式として用いない。
        return differentiateExpression(value, symbol, builtins, mathematics, angles, local);
    };
    const auto normalize = [&](Expr value) {
        // 定義域を先に記録した候補だけを，正則領域の内部で簡約する。
        const simplification::SimplificationContext context{builtins, mathematics, angles, regular};
        value = simplification::Simplifier{}.simplify(value, context);
        if (auto normalized = normalizeRationalExpression(value, variable, builtins, mathematics, angles))
            value = *normalized;
        if (kind == CurveDerivativeKind::Implicit)
            if (auto normalized = normalizeRationalExpression(value, dependent, builtins, mathematics, angles))
                value = *normalized;
        return simplification::Simplifier{}.simplify(value, context);
    };
    Expr initial = integer(0), slope = integer(0), rate = integer(1);
    if (kind == CurveDerivativeKind::Implicit) {
        Expr residual = expression;
        if (isHead(expression, builtins, BuiltinId::Equal)) {
            const auto& sides = expression.asCall().arguments;
            if (sides.size() != 2) return std::nullopt;
            conditions.add(mathematics::relation(RelationKind::Equal, sides[0], sides[1]));
            residual = subtract(builtins, sides[0], sides[1]);
        } else conditions.add(mathematics::relation(RelationKind::Equal, expression, integer(0)));
        if (!collectDomain(residual)) return std::nullopt;
        const Expr fx = differentiate(residual, variable);
        const Expr fy = differentiate(residual, dependent);
        if (unresolved(unresolved, fx) || unresolved(unresolved, fy)
            || !collectDomain(fx) || !collectDomain(fy) || !requireNonZero(fy))
            return std::nullopt;
        const Expr quotient = divide(builtins, negate(builtins, fx), fy);
        if (!collectDomain(quotient)) return std::nullopt;
        slope = normalize(quotient);
        initial = Expr{dependent};
    } else {
        Expr independent = expression;
        if (kind == CurveDerivativeKind::Parametric) {
            const auto coordinates = expression::braceChildren(expression);
            if (coordinates.size() != 2 || coordinates[0].isArray() || coordinates[0].isList()
                || coordinates[1].isArray() || coordinates[1].isList()) return std::nullopt;
            independent = coordinates[0];
            initial = coordinates[1];
        } else initial = Expr{variable};
        if (!collectDomain(independent) || !collectDomain(initial)) return std::nullopt;
        rate = differentiate(independent, variable);
        if (unresolved(unresolved, rate) || !collectDomain(rate) || !requireNonZero(rate))
            return std::nullopt;
    }
    Expr result = order == 0 ? initial
        : kind == CurveDerivativeKind::Implicit ? slope : initial;
    const std::uint64_t first = kind == CurveDerivativeKind::Implicit ? 1 : 0;
    for (std::uint64_t n = first; n < order; ++n) {
        evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::EvaluationStep);
        if (expression::exact::isZero(result)) break;
        const Expr dx = differentiate(result, variable);
        if (unresolved(unresolved, dx) || !collectDomain(dx)) return std::nullopt;
        Expr next = dx;
        if (kind == CurveDerivativeKind::Implicit) {
            const Expr dy = differentiate(result, dependent);
            if (unresolved(unresolved, dy) || !collectDomain(dy)) return std::nullopt;
            // L=partial_x+y' partial_y。y^(n+1)=L(y^n)。
            next = add(builtins, {dx, multiply(builtins, {slope, dy})});
        } else {
            // 逆函数と媒介曲線は共通のL=(1/X')d/dtを反復する。
            next = divide(builtins, dx, rate);
        }
        if (!collectDomain(next)) return std::nullopt;
        result = normalize(std::move(next));
    }
    return CurveDerivativeResult{std::move(result), std::move(conditions)};
}

} // namespace mmcal::symbolic
