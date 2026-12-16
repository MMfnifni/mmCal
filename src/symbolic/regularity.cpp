// 有限階の実変数正則性と区分境界の共通証明
#include "regularity.hpp"
#include "cases.hpp"
#include "series.hpp"
#include "differentiation.hpp"
#include "integration.hpp"
#include "substitution.hpp"
#include "algebraic_number.hpp"
#include "expression/exact_value.hpp"
#include "expression/array_utils.hpp"
#include "mathematics/definedness.hpp"
#include "mathematics/knowledge_context.hpp"
#include "mathematics/relation_builtin.hpp"
#include "simplification/simplifier.hpp"
#include "simplification/full_simplifier.hpp"
#include "simplification/simplification_context.hpp"
#include "approximation/certified_evaluator.hpp"
#include "approximation/certification_error.hpp"
#include "approximation/real_interval.hpp"
#include "evaluation/evaluation_budget.hpp"
#include "error/error_message.hpp"
#include "numeric/integer_algorithms.hpp"
#include <algorithm>
#include <span>
#include <utility>

namespace mmcal::symbolic {
namespace {
using evaluation::BuiltinId;
using expression::Expr;
using expression::exact::integer;
using numeric::BigInt;
using numeric::Number;
using numeric::Rational;
using mathematics::TruthValue;
using mathematics::RelationKind;
Expr call(const evaluation::BuiltinRegistry& b, BuiltinId id, std::vector<Expr> a) {
    return Expr::call(b.symbol(id), std::move(a));
}
Expr subtract(const evaluation::BuiltinRegistry& b, Expr a, Expr c) {
    return call(b, BuiltinId::Subtract, {std::move(a), std::move(c)});
}
Expr add(const evaluation::BuiltinRegistry& b, std::vector<Expr> a) {
    return call(b, BuiltinId::Add, std::move(a));
}
bool isHead(const Expr& e, const evaluation::BuiltinRegistry& b, BuiltinId id) {
    return b.isCallTo(e,id);
}
Expr simplify(const Expr& e, const evaluation::BuiltinRegistry& b,
    const mathematics::MathRegistry& m, const mathematics::AngleSemantics& a) {
    return simplification::Simplifier{}.simplify(e,
        simplification::SimplificationContext{b,m,a});
}
}
namespace detail {
struct RationalCasePredicate final {
    BuiltinId relation = BuiltinId::Equal;
    std::optional<bool> constant;
    RationalPolynomial polynomial;
    std::vector<RationalCasePredicate> conjunction;
};

// 条件の零点をすべて列挙できた場合だけ，区間内部と孤立境界を分ける。
// 非実根や未分離の代数根を「根なし」と解釈せず，従来の保持経路へ戻す。
[[nodiscard]] std::optional<std::vector<Rational>> rationalCaseRoots(RationalPolynomial polynomial) {
    if (polynomial.isZero() || polynomial.degree() > 16)
        return std::nullopt;
    std::vector<Rational> roots;
    while (polynomial.degree() > 0) {
        evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::EvaluationStep);
        std::optional<Rational> root;
        if (polynomial.degree() == 1)
            root = -polynomial.coefficient(0) / polynomial.coefficient(1);
        else
            root = findRationalRoot(polynomial, {4096, 1024}).root;
        if (!root)
            return std::nullopt;
        roots.push_back(*root);
        const auto quotient = divideByLinearFactor(polynomial, *root);
        if (!quotient)
            return std::nullopt;
        polynomial = *quotient;
    }
    return roots;
}

[[nodiscard]] std::optional<RationalCasePredicate> rationalCasePredicate(
    const Expr& condition, const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins, const mathematics::MathRegistry& mathematics,
    std::vector<Rational>& boundaries, bool& ordered, std::size_t depth = 0) {
    evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::EvaluationStep);
    if (depth > 64)
        return std::nullopt;
    RationalCasePredicate result;
    if (condition.isBoolean()) {
        result.constant = condition.asBoolean();
        return result;
    }
    if (!condition.isCall())
        return std::nullopt;
    const auto* definition = builtins.find(condition.asCall().head);
    if (!definition)
        return std::nullopt;
    result.relation = definition->id;
    const auto& arguments = condition.asCall().arguments;
    if (result.relation == BuiltinId::LogicalAnd) {
        for (const Expr& argument : arguments) {
            auto predicate = rationalCasePredicate(argument, variable, builtins, mathematics,
                boundaries, ordered, depth + 1);
            if (!predicate)
                return std::nullopt;
            result.conjunction.push_back(std::move(*predicate));
        }
        return result;
    }
    if (arguments.size() != 2)
        return std::nullopt;
    switch (result.relation) {
    case BuiltinId::Equal:
    case BuiltinId::NotEqual:
        break;
    case BuiltinId::Less:
    case BuiltinId::LessEqual:
    case BuiltinId::Greater:
    case BuiltinId::GreaterEqual:
        ordered = true;
        break;
    default:
        return std::nullopt;
    }
    const Expr difference = subtract(builtins, arguments[0], arguments[1]);
    const auto domain = mathematics::expressionDomainConditions(difference, builtins, mathematics);
    if (!domain || !domain->empty())
        return std::nullopt;
    const auto polynomial = toRationalPolynomial(difference, variable, builtins, {16, 128});
    if (!polynomial)
        return std::nullopt;
    result.polynomial = *polynomial;
    if (polynomial->degree() > 0) {
        const auto roots = rationalCaseRoots(*polynomial);
        if (!roots)
            return std::nullopt;
        for (const Rational& root : *roots) {
            if (std::find(boundaries.begin(), boundaries.end(), root) == boundaries.end())
                boundaries.push_back(root);
            if (boundaries.size() > 64)
                return std::nullopt;
        }
    }
    return result;
}

[[nodiscard]] bool rationalCasePredicateHolds(const RationalCasePredicate& predicate, const Rational& x) {
    evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::EvaluationStep);
    if (predicate.constant)
        return *predicate.constant;
    if (predicate.relation == BuiltinId::LogicalAnd)
        return std::all_of(predicate.conjunction.begin(), predicate.conjunction.end(),
            [&](const RationalCasePredicate& part) { return rationalCasePredicateHolds(part, x); });
    const Rational value = evaluatePolynomial(predicate.polynomial, x);
    const bool zero = value.isZero();
    const bool negative = value.numerator().isNegative();
    switch (predicate.relation) {
    case BuiltinId::Equal: return zero;
    case BuiltinId::NotEqual: return !zero;
    case BuiltinId::Less: return negative;
    case BuiltinId::LessEqual: return negative || zero;
    case BuiltinId::Greater: return !negative && !zero;
    case BuiltinId::GreaterEqual: return !negative;
    default: return false;
    }
}

[[nodiscard]] bool rationalCaseValue(
    const Expr& value, const evaluation::BuiltinRegistry& builtins, std::size_t depth) {
    evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::EvaluationStep);
    if (depth > 64)
        return false;
    if (value.isNumber())
        return true;
    if (value.isSymbol())
        return value.asSymbol().view() != "Infinity" && value.asSymbol().view() != "ComplexInfinity"
            && value.asSymbol().view() != "Indeterminate";
    if (value.isArray()) {
        for (std::size_t i = 0; i < value.asArray().size(); ++i)
            if (!rationalCaseValue(value.asArray().element(i), builtins, depth + 1))
                return false;
        return true;
    }
    if (value.isList())
        return std::all_of(value.asList().elements.begin(), value.asList().elements.end(),
            [&](const Expr& element) { return rationalCaseValue(element, builtins, depth + 1); });
    if (!value.isCall())
        return false;
    const auto* definition = builtins.find(value.asCall().head);
    if (!definition)
        return false;
    const auto& arguments = value.asCall().arguments;
    if (definition->id == BuiltinId::Power) {
        return arguments.size() == 2 && arguments[1].isNumber()
            && arguments[1].asNumber().isReal() && arguments[1].asNumber().asReal().isInteger()
            && rationalCaseValue(arguments[0], builtins, depth + 1);
    }
    if (definition->id == BuiltinId::UnitApplied)
        return arguments.size() == 2 && arguments[1].isString()
            && mathematics::AngleSemantics::parseUnit(arguments[1].asString()).has_value()
            && rationalCaseValue(arguments[0], builtins, depth + 1);
    // 有理式だけでなく，級数で局所解析性を確認できる初等函数を候補にする。
    // 対数・逆函数の枝と内側の極は，境界ごとのjet構成前に別途検査する。
    switch (definition->id) {
    case BuiltinId::Sin: case BuiltinId::Cos: case BuiltinId::Exp:
    case BuiltinId::Sinh: case BuiltinId::Cosh: case BuiltinId::Expm1:
    case BuiltinId::Log: case BuiltinId::Log1p: case BuiltinId::Atan:
    case BuiltinId::Asinh:
        return arguments.size() == 1 && rationalCaseValue(arguments[0], builtins, depth + 1);
    default:
        break;
    }
    if (definition->id != BuiltinId::Add && definition->id != BuiltinId::Subtract
        && definition->id != BuiltinId::Negate && definition->id != BuiltinId::Multiply
        && definition->id != BuiltinId::Divide)
        return false;
    return std::all_of(arguments.begin(), arguments.end(),
        [&](const Expr& argument) { return rationalCaseValue(argument, builtins, depth + 1); });
}

[[nodiscard]] std::optional<Expr> rationalCasePointValue(
    const Expr& value, const expression::Symbol& variable, const Expr& point,
    const evaluation::BuiltinRegistry& builtins, const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles, const mathematics::AssumptionSet& assumptions);

[[nodiscard]] bool analyticCaseGerm(
    const Expr& value, const expression::Symbol& variable, const Expr& point,
    const evaluation::BuiltinRegistry& builtins, const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles, const mathematics::AssumptionSet& assumptions) {
    evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::EvaluationStep);
    if (!value.isCall())
        return true;
    const auto* definition = builtins.find(value.asCall().head);
    if (!definition)
        return false;
    const auto& arguments = value.asCall().arguments;
    const auto id = definition->id;
    if (id == BuiltinId::UnitApplied)
        return analyticCaseGerm(arguments[0], variable, point, builtins, mathematics, angles, assumptions);
    const bool elementary = id == BuiltinId::Sin || id == BuiltinId::Cos || id == BuiltinId::Exp
        || id == BuiltinId::Sinh || id == BuiltinId::Cosh || id == BuiltinId::Expm1
        || id == BuiltinId::Log || id == BuiltinId::Log1p || id == BuiltinId::Atan
        || id == BuiltinId::Asinh;
    if (elementary) {
        // sin(1/x)やexp(-1/x^2)の形式級数を，解析的な延長の証拠にしない。
        Expr inner = arguments[0];
        if (isHead(inner, builtins, BuiltinId::UnitApplied))
            inner = inner.asCall().arguments[0];
        const auto innerValue = rationalCasePointValue(inner, variable, point, builtins, mathematics, angles, assumptions);
        if (!innerValue)
            return false;
        const mathematics::KnowledgeContext knowledge{builtins, mathematics, assumptions};
        if (id == BuiltinId::Log || id == BuiltinId::Log1p) {
            const Expr argument = id == BuiltinId::Log ? *innerValue : add(builtins, {*innerValue, integer(1)});
            if (knowledge.prove(mathematics::relation(mathematics::RelationKind::Greater,
                    argument, integer(0))) != mathematics::TruthValue::True)
                return false;
        }
        if ((id == BuiltinId::Atan || id == BuiltinId::Asinh)
            && !knowledge.facts(*innerValue).isProvablyReal())
            return false;
    }
    return std::all_of(arguments.begin(), arguments.end(), [&](const Expr& argument) {
        return analyticCaseGerm(argument, variable, point, builtins, mathematics, angles, assumptions);
    });
}

// 有理式・確認済みの解析的合成の有限な定数項・一次係数は左右共通である。
// 負冪や打切り次数不足を有限値として扱わず，既存の級数予算を共有する。
[[nodiscard]] std::optional<RationalCaseJet> rationalCaseJet(
    const Expr& value, const expression::Symbol& variable, const Expr& point,
    const evaluation::BuiltinRegistry& builtins, const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles, std::size_t order, const mathematics::AssumptionSet& assumptions) {
    if (order > 2 || !rationalCaseValue(value, builtins)) return std::nullopt;
    if (value.isArray() || value.isList()) {
        std::vector<Expr> constants, derivatives;
        std::vector<std::vector<Expr>> coefficientElements(order + 1);
        const std::size_t size = value.isArray() ? value.asArray().size() : value.asList().elements.size();
        evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::DenseArrayElement, (order + 3) * size);
        for (std::size_t i = 0; i < size; ++i) {
            const Expr element = value.isArray() ? value.asArray().element(i) : value.asList().elements[i];
            const auto jet = rationalCaseJet(element, variable, point, builtins, mathematics, angles, order, assumptions);
            if (!jet)
                return std::nullopt;
            constants.push_back(jet->value);
            derivatives.push_back(jet->derivative);
            for (std::size_t k = 0; k <= order; ++k)
                coefficientElements[k].push_back(jet->coefficients[k]);
        }
        std::vector<Expr> coefficients;
        for (auto& elements : coefficientElements)
            coefficients.push_back(value.isArray()
                ? Expr::array(value.asArray().shape, std::move(elements))
                : expression::braceValue(std::move(elements)));
        if (value.isArray())
            return RationalCaseJet{Expr::array(value.asArray().shape, std::move(constants)),
                Expr::array(value.asArray().shape, std::move(derivatives)), std::move(coefficients)};
        return RationalCaseJet{expression::braceValue(std::move(constants)),
            expression::braceValue(std::move(derivatives)), std::move(coefficients)};
    }
    if (!analyticCaseGerm(value, variable, point, builtins, mathematics, angles, assumptions))
        return std::nullopt;
    const auto expansion = seriesExpression(value, variable, point, order, builtins, mathematics, angles, assumptions);
    if (!expansion)
        return std::nullopt;
    const auto data = parseSeriesData(*expansion, builtins);
    if (!data || data->exponentDenominator != 1 || data->minimumExponent < 0
        || data->orderNumerator < static_cast<std::int64_t>(order + 1) || !data->logarithmicCoefficients.empty())
        return std::nullopt;
    const auto coefficient = [&](std::int64_t exponent) {
        const auto index = exponent - data->minimumExponent;
        return index >= 0 && static_cast<std::size_t>(index) < data->coefficients.size()
            ? data->coefficients[static_cast<std::size_t>(index)] : integer(0);
    };
    std::vector<Expr> coefficients;
    for (std::size_t k = 0; k <= order; ++k)
        coefficients.push_back(coefficient(static_cast<std::int64_t>(k)));
    return RationalCaseJet{coefficient(0), coefficient(1), std::move(coefficients)};
}

[[nodiscard]] std::optional<Expr> rationalCasePointValue(
    const Expr& value, const expression::Symbol& variable, const Expr& point,
    const evaluation::BuiltinRegistry& builtins, const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles, const mathematics::AssumptionSet& assumptions) {
    if (value.isArray()) {
        std::vector<Expr> elements;
        for (std::size_t i = 0; i < value.asArray().size(); ++i) {
            auto element = rationalCasePointValue(value.asArray().element(i), variable, point,
                builtins, mathematics, angles, assumptions);
            if (!element)
                return std::nullopt;
            elements.push_back(std::move(*element));
        }
        return Expr::array(value.asArray().shape, std::move(elements));
    }
    if (value.isList()) {
        std::vector<Expr> elements;
        for (const Expr& source : value.asList().elements) {
            auto element = rationalCasePointValue(source, variable, point, builtins, mathematics, angles, assumptions);
            if (!element)
                return std::nullopt;
            elements.push_back(std::move(*element));
        }
        return expression::braceValue(std::move(elements));
    }
    const auto domain = mathematics::expressionDomainConditions(value, builtins, mathematics);
    if (!domain)
        return std::nullopt;
    const mathematics::KnowledgeContext knowledge{builtins, mathematics, assumptions};
    try {
        for (const auto& predicate : domain->predicates()) {
            std::optional<mathematics::Predicate> atPoint;
            if (const auto* relation = std::get_if<mathematics::RelationPredicate>(&predicate))
                atPoint = mathematics::relation(relation->relation,
                    simplify(substituteSymbol(relation->lhs, variable, point), builtins, mathematics, angles),
                    simplify(substituteSymbol(relation->rhs, variable, point), builtins, mathematics, angles));
            else {
                const auto& membership = std::get<mathematics::DomainPredicate>(predicate);
                atPoint = mathematics::elementOf(
                    simplify(substituteSymbol(membership.expression, variable, point), builtins, mathematics, angles),
                    membership.domain);
            }
            if (knowledge.prove(*atPoint) != mathematics::TruthValue::True)
                return std::nullopt;
        }
        return simplification::Simplifier{}.simplify(substituteSymbol(value, variable, point),
            simplification::SimplificationContext{builtins, mathematics, angles, assumptions});
    }
    catch (const error::CalcError& failure) {
        if (failure.type() != error::CalcErrorType::Domain && failure.type() != error::CalcErrorType::Type)
            throw;
        return std::nullopt;
    }
}

[[nodiscard]] bool equalCaseValues(
    const Expr& lhs, const Expr& rhs, const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics, const mathematics::AngleSemantics& angles,
    const mathematics::AssumptionSet& assumptions) {
    if (lhs == rhs)
        return true;
    if (lhs.isArray() && rhs.isArray()) {
        if (lhs.asArray().shape != rhs.asArray().shape)
            return false;
        for (std::size_t i = 0; i < lhs.asArray().size(); ++i)
            if (!equalCaseValues(lhs.asArray().element(i), rhs.asArray().element(i),
                    builtins, mathematics, angles, assumptions))
                return false;
        return true;
    }
    if (lhs.isList() && rhs.isList()) {
        if (lhs.asList().elements.size() != rhs.asList().elements.size())
            return false;
        for (std::size_t i = 0; i < lhs.asList().elements.size(); ++i)
            if (!equalCaseValues(lhs.asList().elements[i], rhs.asList().elements[i],
                    builtins, mathematics, angles, assumptions))
                return false;
        return true;
    }
    if (lhs.isArray() || lhs.isList() || rhs.isArray() || rhs.isList())
        return false;
    const Expr difference = subtract(builtins, lhs, rhs);
    return expression::exact::isZero(simplification::Simplifier{}.simplify(difference,
        simplification::SimplificationContext{builtins, mathematics, angles, assumptions}));
}

[[nodiscard]] bool rationalCaseDomain(
    const Expr& value, const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins, const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const std::vector<Rational>* allowedHoles, const Expr* point, const mathematics::AssumptionSet& assumptions) {
    if (value.isArray() || value.isList()) {
        const std::size_t size = value.isArray() ? value.asArray().size() : value.asList().elements.size();
        for (std::size_t i = 0; i < size; ++i)
            if (!rationalCaseDomain(value.isArray() ? value.asArray().element(i) : value.asList().elements[i],
                    variable, builtins, mathematics, angles, allowedHoles, point, assumptions))
                return false;
        return true;
    }
    const auto domain = mathematics::expressionDomainConditions(value, builtins, mathematics);
    if (!domain)
        return false;
    const mathematics::KnowledgeContext knowledge{builtins, mathematics, assumptions};
    for (const auto& predicate : domain->predicates()) {
        if (knowledge.prove(predicate) == mathematics::TruthValue::True)
            continue;
        const auto* relation = std::get_if<mathematics::RelationPredicate>(&predicate);
        if (!relation || relation->relation != mathematics::RelationKind::NotEqual)
            return false;
        if (point) {
            const auto lhs = rationalCasePointValue(relation->lhs, variable, *point,
                builtins, mathematics, angles, assumptions);
            const auto rhs = rationalCasePointValue(relation->rhs, variable, *point,
                builtins, mathematics, angles, assumptions);
            if (lhs && rhs && knowledge.prove(mathematics::relation(relation->relation, *lhs, *rhs))
                    == mathematics::TruthValue::True)
                continue;
        }
        const auto denominator = toRationalPolynomial(subtract(builtins, relation->lhs, relation->rhs),
            variable, builtins, {64, 128});
        if (!denominator || denominator->isZero())
            return false;
        // 非零多項式の分母は，境界の十分小さい穿孔近傍で定義される。
        // 全体の条件を消す場合は，すべての除外点が補修済みの境界でなければならない。
        if (allowedHoles) {
            const auto roots = rationalCaseRoots(*denominator);
            if (!roots || !std::all_of(roots->begin(), roots->end(), [&](const Rational& root) {
                    return std::find(allowedHoles->begin(), allowedHoles->end(), root) != allowedHoles->end();
                }))
                return false;
        }
    }
    return true;
}


std::optional<RealCasePartition> partitionRealCases(
    const Expr& value, const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins, const mathematics::MathRegistry& mathematics) {
    if (!builtins.isCallTo(value, BuiltinId::Cases)) return std::nullopt;
    const auto& source = value.asCall().arguments;
    if (source.empty() || source.size() > 64) return std::nullopt;
    RealCasePartition result;
    std::vector<std::optional<RationalCasePredicate>> predicates;
    for (const Expr& branch : source) {
        const auto view = caseBranchView(branch, builtins);
        if (!view) return std::nullopt;
        if (!view->condition) predicates.push_back(std::nullopt);
        else {
            auto predicate = rationalCasePredicate(*view->condition, variable, builtins,
                mathematics, result.boundaries, result.ordered);
            if (!predicate) return std::nullopt;
            predicates.push_back(std::move(*predicate));
        }
    }
    std::sort(result.boundaries.begin(), result.boundaries.end());
    const auto select = [&](const Rational& x) -> std::optional<std::size_t> {
        for (std::size_t i = 0; i < predicates.size(); ++i)
            if (!predicates[i] || rationalCasePredicateHolds(*predicates[i], x)) return i;
        return std::nullopt;
    };
    result.active.resize(source.size(), false);
    for (std::size_t i = 0; i <= result.boundaries.size(); ++i) {
        const Rational sample = result.boundaries.empty() ? Rational{}
            : i == 0 ? result.boundaries.front() - Rational{BigInt{1}}
            : i == result.boundaries.size() ? result.boundaries.back() + Rational{BigInt{1}}
            : (result.boundaries[i - 1] + result.boundaries[i]) / Rational{BigInt{2}};
        result.cells.push_back(select(sample));
        if (result.cells.back()) result.active[*result.cells.back()] = true;
    }
    for (const Rational& point : result.boundaries) result.points.push_back(select(point));
    return result;
}

std::optional<Expr> selectRationalCaseSide(const Expr& source,
    const expression::Symbol& variable, const Expr& point, bool fromRight,
    const evaluation::BuiltinRegistry& builtins, const mathematics::MathRegistry& mathematics) {
    const auto center = expression::exact::realRational(point);
    const auto partition = partitionRealCases(source, variable, builtins, mathematics);
    if (!center || !partition) return std::nullopt;
    const auto position = std::lower_bound(partition->boundaries.begin(), partition->boundaries.end(), *center);
    std::size_t cell = static_cast<std::size_t>(position-partition->boundaries.begin());
    if (fromRight && position!=partition->boundaries.end() && *position==*center) ++cell;
    if (!partition->cells[cell]) return std::nullopt;
    return *caseBranchView(source.asCall().arguments[*partition->cells[cell]],builtins)->value;
}

} // namespace detail

namespace {

RealRegularityResult known(TruthValue value, RegularityReason reason = RegularityReason::None,
    std::optional<Expr> witness = std::nullopt) {
    return {{value, value, value}, reason, std::move(witness)};
}

bool dependsOn(const Expr& value, const expression::Symbol& variable) {
    std::vector<Expr> pending{value};
    while (!pending.empty()) {
        evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::EvaluationStep);
        const Expr current = std::move(pending.back()); pending.pop_back();
        if (current.isSymbol() && current.asSymbol().sameIdentity(variable)) return true;
        if (current.isCall())
            for (const Expr& argument : current.asCall().arguments) pending.push_back(argument);
        else if (current.isList())
            for (const Expr& argument : current.asList().elements) pending.push_back(argument);
        else if (current.isArray())
            for (std::size_t i=0;i<current.asArray().size();++i) pending.push_back(current.asArray().element(i));
    }
    return false;
}

struct RegularityContext final {
    const expression::Symbol& variable;
    const evaluation::BuiltinRegistry& builtins;
    const mathematics::MathRegistry& mathematics;
    const mathematics::AngleSemantics& angles;
    mathematics::AssumptionSet assumptions;

    RegularityContext(const expression::Symbol& x, const evaluation::BuiltinRegistry& b,
        const mathematics::MathRegistry& m, const mathematics::AngleSemantics& a,
        const mathematics::AssumptionSet& source) : variable(x), builtins(b), mathematics(m), angles(a) {
        // 点・閉境界の仮定で近傍を証明しない。変数に依存しない係数仮定だけを引き継ぐ。
        for (const auto& predicate : source.predicates()) {
            bool depends = false;
            if (const auto* r = std::get_if<mathematics::RelationPredicate>(&predicate))
                depends = dependsOn(r->lhs, x) || dependsOn(r->rhs, x);
            else depends = dependsOn(std::get<mathematics::DomainPredicate>(predicate).expression, x);
            if (!depends) assumptions.add(predicate);
        }
        assumptions.add(mathematics::elementOf(Expr{x}, mathematics::NumericDomain::Real));
    }

    Expr normalized(const Expr& e) const {
        return simplification::Simplifier{}.simplify(e,
            simplification::SimplificationContext{builtins, mathematics, angles, assumptions});
    }
};

struct Window final {
    Expr lower;
    Expr upper;
    bool point = false;
    bool includeLower = true;
    bool includeUpper = true;
};

TruthValue sameValue(const Expr& lhs, const Expr& rhs, const RegularityContext& c) {
    if (detail::equalCaseValues(lhs, rhs, c.builtins, c.mathematics, c.angles, c.assumptions))
        return TruthValue::True;
    if (lhs.isArray() && rhs.isArray()) {
        if (lhs.asArray().shape != rhs.asArray().shape) return TruthValue::False;
        bool unknown = false;
        for (std::size_t i = 0; i < lhs.asArray().size(); ++i) {
            const auto match = sameValue(lhs.asArray().element(i), rhs.asArray().element(i), c);
            if (match == TruthValue::False) return match;
            unknown |= match == TruthValue::Unknown;
        }
        return unknown ? TruthValue::Unknown : TruthValue::True;
    }
    const mathematics::KnowledgeContext knowledge{c.builtins, c.mathematics, c.assumptions};
    if (knowledge.prove(mathematics::relation(RelationKind::Equal, lhs, rhs)) == TruthValue::True)
        return TruthValue::True;
    if (knowledge.prove(mathematics::relation(RelationKind::NotEqual, lhs, rhs)) == TruthValue::True)
        return TruthValue::False;
    return TruthValue::Unknown;
}

// 分母の実零点を，exactな有理根または既存Sturm分離で確認する。
TruthValue polynomialNonzero(const RationalPolynomial& p, const Window& w) {
    const auto lo = expression::exact::realRational(w.lower);
    const auto hi = expression::exact::realRational(w.upper);
    if (!lo || !hi || p.degree() > 16) return TruthValue::Unknown;
    if (p.isZero()) return TruthValue::False;
    if ((w.includeLower && evaluatePolynomial(p, *lo).isZero())
        || (w.includeUpper && evaluatePolynomial(p, *hi).isZero())) return TruthValue::False;
    if (w.point || p.degree() == 0) return TruthValue::True;
    auto reduced = p;
    // 開端点の根はSturm区間の重なりに持ち込まずexactに除去する。
    for (const Rational& endpoint : {*lo, *hi}) {
        while (reduced.degree() > 0 && evaluatePolynomial(reduced, endpoint).isZero()) {
            const auto quotient = divideByLinearFactor(reduced, endpoint);
            if (!quotient) return TruthValue::Unknown;
            reduced = *quotient;
        }
    }
    const auto roots = RealAlgebraicNumber::isolateAll(reduced.coefficients());
    if (!roots) return TruthValue::Unknown;
    for (const auto& root : *roots) {
        evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::CertifiedRefinement);
        auto enclosure = root.isolatingInterval();
        for (std::size_t bits : {64U, 128U, 256U}) {
            if (enclosure.upper <= *lo || enclosure.lower >= *hi) break;
            if (enclosure.lower > *lo && enclosure.upper < *hi) return TruthValue::False;
            enclosure = root.refined(bits);
        }
        if (!(enclosure.upper <= *lo || enclosure.lower >= *hi)) return TruthValue::Unknown;
    }
    return TruthValue::True;
}

TruthValue proveOnWindow(const Expr& e, RelationKind relation, const Window& w,
    const RegularityContext& c) {
    const mathematics::KnowledgeContext knowledge{c.builtins, c.mathematics, c.assumptions};
    const auto global = knowledge.prove(mathematics::relation(relation, e, integer(0)));
    if (global == TruthValue::True) return global;
    if (w.point) {
        try {
            return knowledge.prove(mathematics::relation(relation,
                c.normalized(substituteSymbol(e, c.variable, w.lower)), integer(0)));
        }
        catch (const error::CalcError& failure) {
            if (failure.type() != error::CalcErrorType::Domain
                && failure.type() != error::CalcErrorType::Type) throw;
            return TruthValue::Unknown;
        }
    }
    if (relation == RelationKind::NotEqual && e.isCall()) {
        const auto& args = e.asCall().arguments;
        if ((isHead(e,c.builtins,BuiltinId::Sqrt) || isHead(e,c.builtins,BuiltinId::Cbrt)) && args.size()==1)
            return proveOnWindow(args[0],relation,w,c);
        if (isHead(e,c.builtins,BuiltinId::Power) && args.size()==2) {
            const auto exponent = expression::exact::realRational(args[1]);
            if (exponent && !exponent->isZero()) return proveOnWindow(args[0],relation,w,c);
        }
    }
    if (const auto p = toRationalPolynomial(e, c.variable, c.builtins, {16, 128})) {
        const auto nonzero = polynomialNonzero(*p, w);
        if (relation == RelationKind::NotEqual) return nonzero;
        if (relation == RelationKind::Greater && nonzero == TruthValue::True) {
            const auto lo = expression::exact::realRational(w.lower);
            const auto hi = expression::exact::realRational(w.upper);
            if (lo && hi) {
                const Rational sample = (*lo + *hi) / Rational{BigInt{2}};
                return evaluatePolynomial(*p, sample).numerator().isNegative()
                    ? TruthValue::False : TruthValue::True;
            }
        }
    }
    // 区間包含は十分条件にだけ使う。包含失敗・zero包含は反証ではない。
    try {
    evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::CertifiedRefinement);
    approximation::CertifiedEvaluator evaluator{c.builtins, c.mathematics, c.angles};
    constexpr std::size_t bits = 128;
    const auto low = evaluator.enclose(w.lower, bits);
    const auto high = evaluator.enclose(w.upper, bits);
    if (!low || !high || !low->isReal() || !high->isReal()) return TruthValue::Unknown;
    const approximation::CertifiedBinding binding{c.variable,
        approximation::CertifiedValue{approximation::hull(low->asReal(), high->asReal())}};
    const auto enclosure = evaluator.enclose(e, bits,
        std::span<const approximation::CertifiedBinding>{&binding, 1});
    if (!enclosure || !enclosure->isReal()) return TruthValue::Unknown;
    const auto& range = enclosure->asReal();
    if (relation == RelationKind::NotEqual && !range.containsZero()) return TruthValue::True;
    if (relation == RelationKind::Greater && !range.lower().isNegative()
        && !range.lower().isZero()) return TruthValue::True;
    if (relation == RelationKind::Greater && range.upper().isNegative()) return TruthValue::False;
    return TruthValue::Unknown;
    }
    catch (const approximation::PrecisionInsufficient&) { return TruthValue::Unknown; }
    catch (const approximation::CertifiedBackendUnsupported&) { return TruthValue::Unknown; }
    catch (const std::domain_error&) { return TruthValue::Unknown; }
}

RealRegularityResult analyze(const Expr&, const Window&, const RegularityContext&, std::size_t);

std::optional<Expr> absCases(const Expr& source, const RegularityContext& c) {
    Expr inner = source;
    std::optional<Expr> exponent;
    if (isHead(source, c.builtins, BuiltinId::Power)
        && source.asCall().arguments.size() == 2) {
        inner = source.asCall().arguments[0];
        exponent = c.normalized(source.asCall().arguments[1]);
    }
    if (!isHead(inner, c.builtins, BuiltinId::Abs) || inner.asCall().arguments.size() != 1)
        return std::nullopt;
    inner = inner.asCall().arguments[0];
    const mathematics::KnowledgeContext knowledge{c.builtins, c.mathematics, c.assumptions};
    if (!knowledge.facts(inner).isProvablyReal()) return std::nullopt;
    Expr positive = inner;
    Expr negative = call(c.builtins, BuiltinId::Negate, {inner});
    if (exponent) {
        positive = call(c.builtins, BuiltinId::Power, {positive, *exponent});
        negative = call(c.builtins, BuiltinId::Power, {negative, *exponent});
        const auto n = expression::exact::realRational(c.normalized(*exponent));
        if (n && n->denominator()==BigInt{1} && (n->numerator()%BigInt{2}).isZero())
            return positive;
    }
    if (knowledge.prove(mathematics::relation(RelationKind::GreaterEqual,inner,integer(0)))==TruthValue::True)
        return positive;
    if (knowledge.prove(mathematics::relation(RelationKind::LessEqual,inner,integer(0)))==TruthValue::True)
        return negative;
    return detail::makeCases(c.builtins, {
        detail::makeCaseBranch(c.builtins, positive,
            call(c.builtins, BuiltinId::GreaterEqual, {inner, integer(0)})),
        detail::makeCaseBranch(c.builtins, negative, std::nullopt)});
}

// 左右の解析的germの係数を照合する。点の値は元の枝から別に確認する。
RealRegularityResult casePoint(const Expr& source, const Expr& point,
    const RegularityContext& c, bool leftSide, bool rightSide,
    std::vector<Expr>* jet = nullptr, std::size_t requestedOrder = 2, std::size_t depth = 0) {
    if (depth > 64) return known(TruthValue::Unknown);
    const auto partition = detail::partitionRealCases(source, c.variable, c.builtins, c.mathematics);
    const auto x = expression::exact::realRational(point);
    if (!partition || !x) return known(TruthValue::Unknown);
    const auto lower = std::lower_bound(partition->boundaries.begin(), partition->boundaries.end(), *x);
    const std::size_t cell = static_cast<std::size_t>(lower - partition->boundaries.begin());
    const bool boundary = lower != partition->boundaries.end() && *lower == *x;
    const auto atPoint = boundary ? partition->points[cell] : partition->cells[cell];
    if (!atPoint) return known(TruthValue::False, RegularityReason::MissingBranch, point);
    const auto& branches = source.asCall().arguments;
    const auto value = [&](std::size_t index) -> const Expr& {
        return *detail::caseBranchView(branches[index], c.builtins)->value;
    };
    if (!boundary) {
        auto result = analyze(value(*atPoint), Window{point, point, true}, c, depth+1);
        if (jet && result.orders[requestedOrder] == TruthValue::True) {
            const auto local = detail::rationalCaseJet(value(*atPoint), c.variable, point,
                c.builtins, c.mathematics, c.angles, requestedOrder, c.assumptions);
            if (local) *jet = local->coefficients;
        }
        return result;
    }
    const auto pointValue = detail::rationalCasePointValue(value(*atPoint), c.variable, point,
        c.builtins, c.mathematics, c.angles, c.assumptions);
    if (!pointValue) {
        auto domain = analyze(value(*atPoint), Window{point, point, true}, c, depth+1);
        return domain.reason == RegularityReason::Undefined ? domain
            : known(TruthValue::Unknown, RegularityReason::UnprovedDomain, point);
    }
    std::vector<detail::RationalCaseJet> germs;
    std::vector<std::optional<std::size_t>> adjacent;
    if (leftSide) adjacent.push_back(partition->cells[cell]);
    if (rightSide) adjacent.push_back(partition->cells[cell+1]);
    for (const auto index : adjacent) {
        if (!index) return known(TruthValue::False, RegularityReason::MissingBranch, point);
        if (!detail::rationalCaseValue(value(*index), c.builtins)
            || !detail::rationalCaseDomain(value(*index), c.variable, c.builtins,
                c.mathematics, c.angles, nullptr, &point, c.assumptions))
            return known(TruthValue::Unknown, RegularityReason::UnprovedDomain, point);
        const auto germ = detail::rationalCaseJet(value(*index), c.variable, point,
            c.builtins, c.mathematics, c.angles, requestedOrder, c.assumptions);
        if (!germ) return known(TruthValue::Unknown, RegularityReason::Unsupported, point);
        germs.push_back(*germ);
    }
    if (germs.empty()) return known(TruthValue::Unknown);
    auto result = known(TruthValue::True);
    for (std::size_t k = 0; k <= requestedOrder; ++k) {
        TruthValue match = k == 0 ? sameValue(*pointValue, germs[0].coefficients[0], c)
            : TruthValue::True;
        for (const auto& germ : germs) {
            const auto current = sameValue(germs[0].coefficients[k], germ.coefficients[k], c);
            if (current == TruthValue::False) match = current;
            else if (current == TruthValue::Unknown && match != TruthValue::False) match = current;
        }
        if (match != TruthValue::True) {
            for (std::size_t j = k; j < 3; ++j) result.orders[j] = match;
            result.reason = k == 0 ? RegularityReason::Discontinuous : RegularityReason::DerivativeMismatch;
            result.witness = point;
            break;
        }
    }
    if (jet && result.orders[requestedOrder] == TruthValue::True) *jet = germs[0].coefficients;
    return result;
}

void mergeResult(RealRegularityResult& target, const RealRegularityResult& part) {
    for (std::size_t k = 0; k < 3; ++k) {
        if (part.orders[k] == TruthValue::False
            || (part.orders[k] == TruthValue::Unknown && target.orders[k] == TruthValue::True)) {
            target.orders[k] = part.orders[k]; target.reason = part.reason; target.witness = part.witness;
        }
    }
}

RealRegularityResult caseInterval(const Expr& source, const Window& w,
    const RegularityContext& c, std::size_t depth) {
    const auto partition = detail::partitionRealCases(source, c.variable, c.builtins, c.mathematics);
    const auto lo = expression::exact::realRational(w.lower);
    const auto hi = expression::exact::realRational(w.upper);
    if (!partition || !lo || !hi) return known(TruthValue::Unknown);
    auto result = known(TruthValue::True);
    for (std::size_t i = 0; i < partition->cells.size(); ++i) {
        const Rational a = i == 0 ? *lo : std::max(*lo, partition->boundaries[i - 1]);
        const Rational b = i == partition->boundaries.size() ? *hi : std::min(*hi, partition->boundaries[i]);
        if (!(a < b)) continue;
        if (!partition->cells[i])
            return known(TruthValue::False, RegularityReason::MissingBranch, Expr{Number{(a+b)/Rational{BigInt{2}}}});
        const auto view = detail::caseBranchView(source.asCall().arguments[*partition->cells[i]], c.builtins);
        mergeResult(result, analyze(*view->value,
            Window{Expr{Number{a}}, Expr{Number{b}}, false, false, false}, c, depth + 1));
    }
    for (const Rational& boundary : partition->boundaries) {
        if (boundary < *lo || boundary > *hi) continue;
        if ((boundary == *lo && !w.includeLower) || (boundary == *hi && !w.includeUpper)) continue;
        mergeResult(result, casePoint(source, Expr{Number{boundary}}, c, boundary > *lo, boundary < *hi, nullptr, 2, depth+1));
    }
    for (const auto& endpoint : {std::pair{*lo,w.includeLower}, std::pair{*hi,w.includeUpper}}) {
        if (!endpoint.second || std::binary_search(partition->boundaries.begin(), partition->boundaries.end(), endpoint.first))
            continue;
        mergeResult(result, casePoint(source, Expr{Number{endpoint.first}}, c, endpoint.first != *lo, endpoint.first != *hi, nullptr, 2, depth+1));
    }
    return result;
}

RealRegularityResult powerAtZero(const RationalPolynomial& p, const Rational& x,
    const Rational& exponent, const Expr& point, bool realCubeRoot = false, bool oneSided = false) {
    if (exponent <= Rational{}) return known(TruthValue::False, RegularityReason::Undefined, point);
    if (p.isZero()) return known(TruthValue::True);
    std::size_t multiplicity = 0;
    auto derivative = p;
    while (evaluatePolynomial(derivative, x).isZero() && derivative.degree() > 0) {
        std::vector<Rational> coefficients;
        for (std::size_t k = 1; k <= derivative.degree(); ++k)
            coefficients.push_back(derivative.coefficient(k) * Rational{BigInt::fromUnsigned(k)});
        derivative = RationalPolynomial{std::move(coefficients)};
        ++multiplicity;
    }
    const Rational leadingOrder = exponent * Rational{BigInt::fromUnsigned(multiplicity)};
    auto result = known(TruthValue::True);
    for (std::size_t k = 1; k < 3; ++k) {
        if (leadingOrder > Rational{BigInt::fromUnsigned(k)}) continue;
        // even multiplicity: principal power is a smooth factor times |x-a|^n.
        const bool evenInteger = leadingOrder.denominator() == BigInt{1}
            && (leadingOrder.numerator() % BigInt{2}).isZero();
        if ((multiplicity % 2 == 0 && evenInteger)
            || ((realCubeRoot || oneSided) && leadingOrder.denominator() == BigInt{1})) continue;
        for (std::size_t j = k; j < 3; ++j) result.orders[j] = TruthValue::False;
        result.reason = RegularityReason::DerivativeMismatch; result.witness = point;
        break;
    }
    return result;
}

RealRegularityResult analyze(const Expr& value, const Window& w,
    const RegularityContext& c, std::size_t depth) {
    evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::EvaluationStep);
    if (depth > 64) return known(TruthValue::Unknown);
    if (value.isNumber()) return known(TruthValue::True);
    if (value.isSymbol()) {
        const auto name = value.asSymbol().view();
        return name == "Infinity" || name == "ComplexInfinity" || name == "Indeterminate"
            ? known(TruthValue::False, RegularityReason::Undefined, w.lower) : known(TruthValue::True);
    }
    if (value.isArray() || value.isList()) {
        auto result = known(TruthValue::True);
        const std::size_t size = value.isArray() ? value.asArray().size() : value.asList().elements.size();
        for (std::size_t i = 0; i < size; ++i)
            mergeResult(result, analyze(value.isArray() ? value.asArray().element(i) : value.asList().elements[i], w, c, depth+1));
        return result;
    }
    if (!value.isCall()) return known(TruthValue::Unknown);
    const auto* definition = c.builtins.find(value.asCall().head);
    if (!definition) return known(TruthValue::Unknown);
    const auto id = definition->id;
    const auto& a = value.asCall().arguments;
    if (id==BuiltinId::Abs && a.size()==1) {
        const auto inner = analyze(a[0],w,c,depth+1);
        if (inner.reason==RegularityReason::Undefined || inner.reason==RegularityReason::MissingBranch)
            return inner;
    }
    if (const auto converted = absCases(value, c)) {
        if (id==BuiltinId::Power) {
            const auto inner = analyze(a[0].asCall().arguments[0],w,c,depth+1);
            if (inner.reason==RegularityReason::Undefined || inner.reason==RegularityReason::MissingBranch)
                return inner;
        }
        return analyze(*converted, w, c, depth+1);
    }
    if (id == BuiltinId::Cases)
        return w.point ? casePoint(value, w.lower, c, true, true, nullptr, 2, depth+1) : caseInterval(value, w, c, depth);
    if (id == BuiltinId::UnitApplied) {
        if (a.size()!=2 || !a[1].isString() || !mathematics::AngleSemantics::parseUnit(a[1].asString()))
            return known(TruthValue::Unknown);
        return analyze(a[0], w, c, depth+1);
    }
    const bool arithmetic = id == BuiltinId::Add || id == BuiltinId::Subtract
        || id == BuiltinId::Multiply || id == BuiltinId::Negate || id == BuiltinId::Divide;
    const bool power = id == BuiltinId::Power || id == BuiltinId::Sqrt || id == BuiltinId::Cbrt;
    const bool entire = id == BuiltinId::Sin || id == BuiltinId::Cos || id == BuiltinId::Exp
        || id == BuiltinId::Expm1 || id == BuiltinId::Sinh || id == BuiltinId::Cosh
        || id == BuiltinId::Conj || id == BuiltinId::Re || id == BuiltinId::Im;
    const bool other = id == BuiltinId::Log || id == BuiltinId::Log1p || id == BuiltinId::Atan
        || id == BuiltinId::Asinh || id == BuiltinId::Tan || id == BuiltinId::Cot
        || id == BuiltinId::Sec || id == BuiltinId::Csc;
    if (!arithmetic && !power && !entire && !other) return known(TruthValue::Unknown);
    if ((id == BuiltinId::Divide || id == BuiltinId::Power) && a.size()!=2)
        return known(TruthValue::Unknown);
    if (!arithmetic && id != BuiltinId::Power && a.size()!=1) return known(TruthValue::Unknown);
    RealRegularityResult children = known(TruthValue::True);
    const std::size_t count = power ? 1 : a.size();
    for (std::size_t i = 0; i < count; ++i) {
        const auto child = analyze(a[i], w, c, depth+1);
        if (child.reason == RegularityReason::Undefined || child.reason == RegularityReason::MissingBranch)
            return child;
        // 非滑らかな部分式の相殺・零点での改善は，親の非滑らかさを意味しない。
        for (std::size_t k = 0; k < 3; ++k)
            if (child.orders[k] != TruthValue::True) children.orders[k] = TruthValue::Unknown;
    }
    if (id == BuiltinId::Divide) {
        const auto nonzero = proveOnWindow(a[1], RelationKind::NotEqual, w, c);
        if (nonzero != TruthValue::True)
            return known(nonzero, nonzero == TruthValue::False ? RegularityReason::Undefined
                : RegularityReason::UnprovedDomain, nonzero == TruthValue::False ? std::optional<Expr>{a[1]} : std::nullopt);
    }
    if (power) {
        const auto exponent = id == BuiltinId::Power ? expression::exact::realRational(c.normalized(a[1]))
            : std::optional<Rational>{Rational{BigInt{1}, BigInt{id == BuiltinId::Sqrt ? 2 : 3}}};
        if (!exponent) return known(TruthValue::Unknown);
        if (exponent->denominator() == BigInt{1}) {
            if (exponent->numerator().isNegative() || exponent->isZero()) {
                const auto nonzero = proveOnWindow(a[0], RelationKind::NotEqual, w, c);
                if (nonzero != TruthValue::True)
                    return known(nonzero, nonzero == TruthValue::False ? RegularityReason::Undefined
                        : RegularityReason::UnprovedDomain, a[0]);
            }
            return children;
        }
        if (const auto p = toRationalPolynomial(a[0], c.variable, c.builtins, {16,128})) {
            if (p->isZero() && *exponent > Rational{}) return children;
            if (w.point) {
                const auto x = expression::exact::realRational(w.lower);
                if (x && evaluatePolynomial(*p,*x).isZero()) {
                    return powerAtZero(*p,*x,*exponent,w.lower,id==BuiltinId::Cbrt);
                }
            }
            const auto nonzero = polynomialNonzero(*p,w);
            if (nonzero == TruthValue::True) return children;
            if (*exponent > Rational{}) {
                auto result = known(TruthValue::Unknown, RegularityReason::UnprovedDomain);
                result.orders[0] = TruthValue::True;
                const auto roots = detail::rationalCaseRoots(*p);
                const auto lo = expression::exact::realRational(w.lower);
                const auto hi = expression::exact::realRational(w.upper);
                if (roots && lo && hi) {
                    result = known(TruthValue::True);
                    for (const auto& root : *roots) {
                        if (root < *lo || root > *hi || (root == *lo && !w.includeLower)
                            || (root == *hi && !w.includeUpper)) continue;
                        mergeResult(result, powerAtZero(*p,root,*exponent,Expr{Number{root}},
                            id==BuiltinId::Cbrt,root==*lo || root==*hi));
                    }
                }
                return result;
            }
            if (nonzero == TruthValue::False) return known(TruthValue::False, RegularityReason::Undefined, a[0]);
        }
        const auto positive = proveOnWindow(a[0], RelationKind::Greater, w, c);
        return positive == TruthValue::True ? children : known(TruthValue::Unknown, RegularityReason::UnprovedDomain);
    }
    if (id == BuiltinId::Log || id == BuiltinId::Log1p) {
        const Expr argument = id == BuiltinId::Log ? a[0] : add(c.builtins,{a[0],integer(1)});
        const auto positive = proveOnWindow(argument, RelationKind::Greater, w, c);
        if (positive != TruthValue::True) {
            if (proveOnWindow(argument, RelationKind::NotEqual,w,c) == TruthValue::False)
                return known(TruthValue::False, RegularityReason::Undefined, argument);
            return known(TruthValue::Unknown, RegularityReason::UnprovedDomain);
        }
    }
    if (id == BuiltinId::Atan || id == BuiltinId::Asinh) {
        const mathematics::KnowledgeContext knowledge{c.builtins,c.mathematics,c.assumptions};
        if (!knowledge.facts(a[0]).isProvablyReal()) return known(TruthValue::Unknown);
    }
    if (id == BuiltinId::Tan || id == BuiltinId::Sec || id == BuiltinId::Cot || id == BuiltinId::Csc) {
        const auto denominator = call(c.builtins,
            id == BuiltinId::Tan || id == BuiltinId::Sec ? BuiltinId::Cos : BuiltinId::Sin,{a[0]});
        const auto nonzero = proveOnWindow(denominator,RelationKind::NotEqual,w,c);
        if (nonzero != TruthValue::True)
            return known(nonzero,nonzero==TruthValue::False ? RegularityReason::Undefined : RegularityReason::UnprovedDomain);
    }
    if (children.orders != known(TruthValue::True).orders) children.reason = RegularityReason::Unsupported;
    return children;
}

} // namespace

RealRegularityResult realRegularityAt(const Expr& value, const expression::Symbol& variable,
    const Expr& point, const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics, const mathematics::AngleSemantics& angles,
    const mathematics::AssumptionSet& assumptions) {
    const RegularityContext context{variable,builtins,mathematics,angles,assumptions};
    const mathematics::KnowledgeContext knowledge{builtins,mathematics,context.assumptions};
    if (dependsOn(point,variable) || !knowledge.facts(point).isProvablyReal()) return known(TruthValue::Unknown);
    return analyze(value,Window{point,point,true},context,0);
}

RealRegularityResult realRegularityOnInterval(const Expr& value, const expression::Symbol& variable,
    const Expr& lower, const Expr& upper, const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics, const mathematics::AngleSemantics& angles,
    const mathematics::AssumptionSet& assumptions) {
    const RegularityContext context{variable,builtins,mathematics,angles,assumptions};
    const mathematics::KnowledgeContext knowledge{builtins,mathematics,context.assumptions};
    if (dependsOn(lower,variable) || dependsOn(upper,variable)
        || !knowledge.facts(lower).isProvablyReal() || !knowledge.facts(upper).isProvablyReal()
        || knowledge.prove(mathematics::relation(RelationKind::Less,lower,upper)) != TruthValue::True)
        return known(TruthValue::Unknown);
    return analyze(value,Window{lower,upper},context,0);
}

mathematics::TruthValue detail::realContinuityOnOpenInterval(const Expr& value,
    const expression::Symbol& variable, const Expr& lower, const Expr& upper,
    const evaluation::BuiltinRegistry& builtins, const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles, const mathematics::AssumptionSet& assumptions) {
    const RegularityContext context{variable,builtins,mathematics,angles,assumptions};
    const mathematics::KnowledgeContext knowledge{builtins,mathematics,context.assumptions};
    if (dependsOn(lower,variable) || dependsOn(upper,variable)
        || !knowledge.facts(lower).isProvablyReal() || !knowledge.facts(upper).isProvablyReal()
        || knowledge.prove(mathematics::relation(RelationKind::Less,lower,upper)) != TruthValue::True)
        return TruthValue::Unknown;
    return analyze(value,Window{lower,upper,false,false,false},context,0).orders[0];
}

std::optional<std::vector<Expr>> realRegularityJet(const Expr& value,
    const expression::Symbol& variable, const Expr& point, std::size_t order,
    const evaluation::BuiltinRegistry& builtins, const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles, const mathematics::AssumptionSet& assumptions) {
    if (order>2) return std::nullopt;
    const RegularityContext context{variable,builtins,mathematics,angles,assumptions};
    const auto converted = absCases(value,context);
    const Expr& source = converted ? *converted : value;
    if (builtins.isCallTo(source,BuiltinId::Cases)) {
        std::vector<Expr> jet;
        const auto result = casePoint(source,point,context,true,true,&jet,order);
        if (result.orders[order]==TruthValue::True && jet.size()==order+1) return jet;
        return std::nullopt;
    }
    if (realRegularityAt(value,variable,point,builtins,mathematics,angles,assumptions).orders[order]
        != TruthValue::True) return std::nullopt;
    const auto jet = detail::rationalCaseJet(source,variable,point,builtins,mathematics,angles,order,context.assumptions);
    return jet ? std::optional{jet->coefficients} : std::nullopt;
}

namespace {

struct ProofRange final {Expr lower;Expr upper;};

// 閉区間上の十分条件だけを合成する。標本点は反例用であり，Trueの根拠にしない。
class IntervalCalculusProof final {
public:
    IntervalCalculusProof(const expression::Symbol& variable,const Expr& lower,const Expr& upper,
        const evaluation::BuiltinRegistry& builtins,const mathematics::MathRegistry& mathematics,
        const mathematics::AngleSemantics& angles,const mathematics::AssumptionSet& assumptions)
        : variable_(variable),lower_(lower),upper_(upper),b_(builtins),m_(mathematics),a_(angles) {
        // 内側の積分iteratorは，同名の自由パラメータの点仮定をshadowする。
        for (const auto& predicate:assumptions.predicates()) {
            const auto* order=std::get_if<mathematics::RelationPredicate>(&predicate);
            if (order ? (!dependsOn(order->lhs,variable_) && !dependsOn(order->rhs,variable_)):
                !dependsOn(std::get<mathematics::DomainPredicate>(predicate).expression,variable_)) assumptions_.add(predicate);
        }
        assumptions_.add(mathematics::elementOf(Expr{variable_},mathematics::NumericDomain::Real));
        assumptions_.add(mathematics::relation(RelationKind::GreaterEqual,Expr{variable_},lower_));
        assumptions_.add(mathematics::relation(RelationKind::LessEqual,Expr{variable_},upper_));
    }
    Expr normalized(const Expr& value) const {
        return simplification::Simplifier{}.simplify(value,{b_,m_,a_,assumptions_});
    }
    Expr operation(BuiltinId id,std::vector<Expr> arguments) const {
        if (id==BuiltinId::Multiply && std::any_of(arguments.begin(),arguments.end(),expression::exact::isZero)) return integer(0);
        if (id==BuiltinId::Divide && arguments.size()==2 && expression::exact::isZero(arguments[0])
            && relation(RelationKind::NotEqual,arguments[1],integer(0))) return integer(0);
        auto context=simplification::SimplificationContext{b_,m_,a_,assumptions_};context.assumeExpressionsDefined=true;
        return simplification::Simplifier{}.simplify(call(b_,id,std::move(arguments)),context);
    }
    Expr difference(const Expr& lhs,const Expr& rhs) const {return operation(BuiltinId::Subtract,{lhs,rhs});}
    Expr product(const Expr& lhs,const Expr& rhs) const {return operation(BuiltinId::Multiply,{lhs,rhs});}
    bool relation(RelationKind kind,const Expr& lhs,const Expr& rhs) const {
        if (mathematics::KnowledgeContext{b_,m_,assumptions_}.prove(mathematics::relation(kind,lhs,rhs))==TruthValue::True) return true;
        const Expr residual=difference(lhs,rhs);
        if (exactArithmeticIdentity(residual,integer(0),b_))
            return kind==RelationKind::Equal || kind==RelationKind::LessEqual || kind==RelationKind::GreaterEqual;
        if (kind==RelationKind::Equal) return false;
        try {
            const auto enclosure=approximation::CertifiedEvaluator{b_,m_,a_}.enclose(residual,128);
            if (!enclosure || !enclosure->isReal()) return false;
            const auto& r=enclosure->asReal();
            const auto lo=r.lower().toRational(),hi=r.upper().toRational();
            if (kind==RelationKind::NotEqual) return lo>Rational{} || hi<Rational{};
            if (kind==RelationKind::Greater) return lo>Rational{};
            if (kind==RelationKind::GreaterEqual) return lo>=Rational{};
            if (kind==RelationKind::Less) return hi<Rational{};
            return hi<=Rational{};
        } catch (const approximation::PrecisionInsufficient&) {return false;}
        catch (const approximation::CertifiedBackendUnsupported&) {return false;}
        catch (const std::domain_error&) {return false;}
    }
    bool constantDefined(const Expr& value) const {
        if (dependsOn(value,variable_)) return false;
        const auto domains=mathematics::expressionDomainConditions(value,b_,m_);
        const mathematics::KnowledgeContext knowledge{b_,m_,assumptions_};
        bool proved=domains.has_value() && knowledge.facts(value).isProvablyReal();
        if (domains) for (const auto& predicate:domains->predicates()) proved&=knowledge.prove(predicate)==TruthValue::True;
        if (proved) return true;
        try {
            const auto enclosure=approximation::CertifiedEvaluator{b_,m_,a_}.enclose(value,128);
            return enclosure && enclosure->isReal();
        } catch (const approximation::PrecisionInsufficient&) {return false;}
        catch (const approximation::CertifiedBackendUnsupported&) {return false;}
        catch (const std::domain_error&) {return false;}
    }
    bool valid() const {return constantDefined(lower_) && constantDefined(upper_) && relation(RelationKind::LessEqual,lower_,upper_);}
    std::optional<ProofRange> extrema(std::vector<Expr> values) const {
        if (values.empty()) return std::nullopt;
        Expr low=values.front(),high=low;
        for (const auto& value:values) {
            if (relation(RelationKind::LessEqual,value,low)) low=value;
            else if (!relation(RelationKind::LessEqual,low,value)) return std::nullopt;
            if (relation(RelationKind::GreaterEqual,value,high)) high=value;
            else if (!relation(RelationKind::GreaterEqual,high,value)) return std::nullopt;
        }
        return ProofRange{low,high};
    }
    std::optional<ProofRange> multiplyRanges(const ProofRange& lhs,const ProofRange& rhs) const {
        return extrema({product(lhs.lower,rhs.lower),product(lhs.lower,rhs.upper),product(lhs.upper,rhs.lower),product(lhs.upper,rhs.upper)});
    }
    mathematics::AssumptionSet parameters() const {
        mathematics::AssumptionSet result;
        for (const auto& predicate:assumptions_.predicates()) {
            const auto* order=std::get_if<mathematics::RelationPredicate>(&predicate);
            if (order ? (!dependsOn(order->lhs,variable_) && !dependsOn(order->rhs,variable_)):
                !dependsOn(std::get<mathematics::DomainPredicate>(predicate).expression,variable_)) result.add(predicate);
        }
        return result;
    }
    std::optional<ProofRange> integralRange(const Expr& original,std::size_t depth) {
        const auto& args=original.asCall().arguments;
        if (args.size()!=2 || !args[1].isArray()) return std::nullopt;
        const auto& spec=args[1].asArray();
        if (spec.rank()!=1 || spec.size()!=3 || !spec.element(0).isSymbol() || !constantDefined(spec.element(1))) return std::nullopt;
        const auto dummy=spec.element(0).asSymbol();
        const bool prefix=spec.element(2)==Expr{variable_} && !dummy.sameIdentity(variable_);
        if (!prefix && !constantDefined(spec.element(2))) return std::nullopt;
        if (!dummy.sameIdentity(variable_) && dependsOn(args[0],variable_)) return std::nullopt;
        const ProofRange finish=prefix ? ProofRange{lower_,upper_}:ProofRange{spec.element(2),spec.element(2)};
        const auto hull=extrema({spec.element(1),finish.lower,finish.upper});if (!hull) return std::nullopt;
        IntervalCalculusProof inner{dummy,hull->lower,hull->upper,b_,m_,a_,parameters()};
        if (!inner.valid()) return std::nullopt;
        const auto integrand=inner.range(args[0],depth+1);if (!integrand) return std::nullopt;
        return multiplyRanges({difference(finish.lower,spec.element(1)),difference(finish.upper,spec.element(1))},*integrand);
    }
    std::optional<ProofRange> range(const Expr& original,std::size_t depth=0) {
        if (++nodes_>2048 || depth>24) return std::nullopt;
        evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::EvaluationStep);
        if (isHead(original,b_,BuiltinId::SymbolicIntegral)) return integralRange(original,depth);
        const auto containsIntegral=[&](auto&& self,const Expr& value,std::size_t level)->bool {
            if (level>24) return false;
            if (isHead(value,b_,BuiltinId::SymbolicIntegral)) return true;
            if (value.isCall()) for (const auto& child:value.asCall().arguments) if (self(self,child,level+1)) return true;
            return false;
        };
        if (!dependsOn(original,variable_) && !containsIntegral(containsIntegral,original,0))
            return constantDefined(original) ? std::optional{ProofRange{original,original}}:std::nullopt;
        if (original.isSymbol() && original.asSymbol().sameIdentity(variable_)) return ProofRange{lower_,upper_};
        // Bernstein係数は多項式の凸包を与える。元のdomain条件を先に確認する。
        const auto low=expression::exact::realRational(lower_),high=expression::exact::realRational(upper_);
        const auto domains=mathematics::expressionDomainConditions(original,b_,m_);
        if (low && high && domains && domains->empty()) {
            const auto p=toRationalPolynomial(original,variable_,b_,{16,128});
            if (p) {
                const auto choose=[](std::size_t n,std::size_t k) {
                    std::uint64_t result=1;for(std::size_t i=1;i<=k;++i) result=result*(n-i+1)/i;
                    return Rational{BigInt::fromUnsigned(result)};
                };
                const auto n=p->degree();std::vector<Rational> shifted(n+1),bernstein(n+1);
                for(std::size_t k=0;k<=n;++k) for(std::size_t i=k;i<=n;++i)
                    shifted[k]+=p->coefficient(i)*choose(i,k)*numeric::pow(*low,i-k)*numeric::pow(*high-*low,k);
                for(std::size_t j=0;j<=n;++j) for(std::size_t k=0;k<=j;++k)
                    bernstein[j]+=shifted[k]*choose(j,k)/choose(n,k);
                const auto [minimum,maximum]=std::minmax_element(bernstein.begin(),bernstein.end());
                return ProofRange{expression::exact::rational(*minimum),expression::exact::rational(*maximum)};
            }
        }
        if (!original.isCall()) return std::nullopt;
        const auto* definition=b_.find(original.asCall().head);if (!definition) return std::nullopt;
        const auto& args=original.asCall().arguments;
        if (definition->id==BuiltinId::Add || definition->id==BuiltinId::Subtract || definition->id==BuiltinId::Multiply) {
            ProofRange result{integer(definition->id==BuiltinId::Multiply ? 1:0),integer(definition->id==BuiltinId::Multiply ? 1:0)};
            for (std::size_t i=0;i<args.size();++i) {
                auto child=range(args[i],depth+1);if (!child) return std::nullopt;
                if (definition->id==BuiltinId::Subtract && i>0)
                    child=ProofRange{operation(BuiltinId::Negate,{child->upper}),operation(BuiltinId::Negate,{child->lower})};
                if (definition->id==BuiltinId::Multiply) {const auto next=multiplyRanges(result,*child);if (!next) return std::nullopt;result=*next;}
                else result={operation(BuiltinId::Add,{result.lower,child->lower}),operation(BuiltinId::Add,{result.upper,child->upper})};
            }
            return result;
        }
        if (definition->id==BuiltinId::Divide && args.size()==2) {
            const auto lhs=range(args[0],depth+1),rhs=range(args[1],depth+1);
            if (!lhs || !rhs || (!relation(RelationKind::Greater,rhs->lower,integer(0))
                && !relation(RelationKind::Less,rhs->upper,integer(0)))) return std::nullopt;
            return multiplyRanges(*lhs,{operation(BuiltinId::Divide,{integer(1),rhs->upper}),operation(BuiltinId::Divide,{integer(1),rhs->lower})});
        }
        if (definition->id==BuiltinId::Power && args.size()==2) {
            const auto base=range(args[0],depth+1);const auto exponent=expression::exact::realRational(normalized(args[1]));
            if (!base || !exponent) return std::nullopt;
            if (!exponent->isInteger()) {
                const bool negative=exponent->numerator().isNegative();
                if (!relation(negative ? RelationKind::Greater:RelationKind::GreaterEqual,base->lower,integer(0))) return std::nullopt;
                const auto lo=!negative && expression::exact::isZero(base->lower) ? integer(0):operation(BuiltinId::Power,{base->lower,args[1]});
                const auto hi=!negative && expression::exact::isZero(base->upper) ? integer(0):operation(BuiltinId::Power,{base->upper,args[1]});
                return negative ? ProofRange{hi,lo}:ProofRange{lo,hi};
            }
            const auto magnitude=numeric::tryToUint64(exponent->numerator().abs());
            if (!magnitude || *magnitude>32) return std::nullopt;
            const bool negative=exponent->numerator().isNegative();
            if (negative && !relation(RelationKind::Greater,base->lower,integer(0))
                && !relation(RelationKind::Less,base->upper,integer(0))) return std::nullopt;
            std::vector<Expr> values{operation(BuiltinId::Power,{base->lower,args[1]}),operation(BuiltinId::Power,{base->upper,args[1]})};
            if (!negative && *magnitude>0 && *magnitude%2==0
                && relation(RelationKind::LessEqual,base->lower,integer(0)) && relation(RelationKind::GreaterEqual,base->upper,integer(0))) values.push_back(integer(0));
            return extrema(std::move(values));
        }
        if ((definition->id==BuiltinId::Sin || definition->id==BuiltinId::Cos) && args.size()==1) {
            Expr raw=args[0];auto unit=a_.defaultUnit();
            if (isHead(raw,b_,BuiltinId::UnitApplied) && raw.asCall().arguments.size()==2) {
                const auto& named=raw.asCall().arguments[1];
                const auto parsed=named.isString() ? mathematics::AngleSemantics::parseUnit(named.asString())
                    : named.isSymbol() ? mathematics::AngleSemantics::parseUnit(named.asSymbol().view()):std::nullopt;
                if (!parsed) return std::nullopt;
                unit=*parsed;raw=raw.asCall().arguments[0];
            }
            const auto rawRange=range(raw,depth+1);if (!rawRange) return std::nullopt;
            const auto* piDefinition=m_.findConstant(mathematics::ConstantId::Pi);
            if (!piDefinition) return std::nullopt;
            const Expr pi{piDefinition->symbol};
            const Expr factor=unit==mathematics::AngleUnit::Radian ? integer(1):
                operation(BuiltinId::Divide,{pi,integer(unit==mathematics::AngleUnit::Degree ? 180:200)});
            const Expr phaseLow=product(rawRange->lower,factor),phaseHigh=product(rawRange->upper,factor);
            const Expr halfPi=operation(BuiltinId::Divide,{pi,integer(2)});
            const auto atPhase=[&](const Expr& phase) {
                return operation(definition->id,{a_.defaultUnit()==mathematics::AngleUnit::Radian ? phase:
                    operation(BuiltinId::UnitApplied,{phase,Expr{std::string{"Rad"}}})});
            };
            if (relation(RelationKind::GreaterEqual,phaseLow,integer(0)) && relation(RelationKind::LessEqual,phaseHigh,halfPi))
                return definition->id==BuiltinId::Sin ? ProofRange{atPhase(phaseLow),atPhase(phaseHigh)}:
                    ProofRange{atPhase(phaseHigh),atPhase(phaseLow)};
            if (definition->id==BuiltinId::Sin && relation(RelationKind::GreaterEqual,phaseLow,integer(0))
                && relation(RelationKind::LessEqual,phaseHigh,pi)) return ProofRange{integer(0),integer(1)};
            return ProofRange{integer(-1),integer(1)};
        }
        if (args.size()!=1) return std::nullopt;
        const auto child=range(args[0],depth+1);if (!child) return std::nullopt;
        switch (definition->id) {
        case BuiltinId::Negate:return ProofRange{operation(BuiltinId::Negate,{child->upper}),operation(BuiltinId::Negate,{child->lower})};
        case BuiltinId::Sin:case BuiltinId::Cos:return ProofRange{integer(-1),integer(1)};
        case BuiltinId::Exp:return ProofRange{operation(BuiltinId::Exp,{child->lower}),operation(BuiltinId::Exp,{child->upper})};
        case BuiltinId::Erf:case BuiltinId::Atan:case BuiltinId::Asinh:
            return ProofRange{operation(definition->id,{child->lower}),operation(definition->id,{child->upper})};
        case BuiltinId::Erfc:
            return ProofRange{operation(definition->id,{child->upper}),operation(definition->id,{child->lower})};
        case BuiltinId::ExponentialIntegralEi:
            if (!relation(RelationKind::Greater,child->lower,integer(0))) return std::nullopt;
            return ProofRange{operation(definition->id,{child->lower}),operation(definition->id,{child->upper})};
        case BuiltinId::Log:
            if (!relation(RelationKind::Greater,child->lower,integer(0))) return std::nullopt;
            return ProofRange{operation(BuiltinId::Log,{child->lower}),operation(BuiltinId::Log,{child->upper})};
        case BuiltinId::Sqrt:
            if (!relation(RelationKind::GreaterEqual,child->lower,integer(0))) return std::nullopt;
            return ProofRange{operation(BuiltinId::Sqrt,{child->lower}),operation(BuiltinId::Sqrt,{child->upper})};
        case BuiltinId::Abs: {
            const auto outer=extrema({operation(BuiltinId::Abs,{child->lower}),operation(BuiltinId::Abs,{child->upper})});
            if (!outer) return std::nullopt;
            return ProofRange{relation(RelationKind::LessEqual,child->lower,integer(0)) && relation(RelationKind::GreaterEqual,child->upper,integer(0)) ? integer(0):outer->lower,outer->upper};
        }
        default:return std::nullopt;
        }
    }
    bool continuous(const Expr& value) {
        return range(value).has_value() || realRegularityOnInterval(value,variable_,lower_,upper_,b_,m_,a_,assumptions_).orders[0]==TruthValue::True;
    }
    bool frontendsDefined(const Expr& value,std::size_t depth=0) {
        if (++frontendNodes_>512 || depth>24) return false;
        evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::EvaluationStep);
        if (!value.isCall()) return true;
        const auto& args=value.asCall().arguments;
        // Dの形式的なFTC/Leibniz表示は，元の積分の収束証明ではない。
        // 先に元の函数が有限・連続であることを確認してからmaterializeする。
        if (isHead(value,b_,BuiltinId::Derivative)
            && (args.empty() || !continuous(args[0]))) return false;
        for (const auto& child:args) if (!frontendsDefined(child,depth+1)) return false;
        return true;
    }
    bool premises(const mathematics::AssumptionSet& requested) {
        for (const auto& predicate:requested.predicates()) {
            if (const auto* order=std::get_if<mathematics::RelationPredicate>(&predicate)) {
                if (prove(call(b_,mathematics::builtinForRelation(order->relation),{order->lhs,order->rhs}))!=TruthValue::True) return false;
            } else {
                const auto& domain=std::get<mathematics::DomainPredicate>(predicate);
                if (!continuous(domain.expression)
                    || mathematics::KnowledgeContext{b_,m_,assumptions_}.prove(predicate)!=TruthValue::True) return false;
            }
        }
        return true;
    }
    bool zero(const Expr& value) const {
        auto context=simplification::SimplificationContext{b_,m_,a_,assumptions_};context.assumeExpressionsDefined=true;
        const Expr reduced=simplification::fullSimplify(value,context,{48});
        return expression::exact::isZero(reduced) || exactArithmeticIdentity(reduced,integer(0),b_);
    }
    bool nonnegative(const Expr& value,bool strict=false,std::size_t depth=0) {
        if (depth>3) return false;
        if (const auto enclosure=range(value);enclosure && relation(strict ? RelationKind::Greater:RelationKind::GreaterEqual,enclosure->lower,integer(0))) return true;
        if (mathematics::KnowledgeContext{b_,m_,assumptions_}.prove(mathematics::relation(strict ? RelationKind::Greater:RelationKind::GreaterEqual,value,integer(0)))==TruthValue::True) return true;
        if (realRegularityOnInterval(value,variable_,lower_,upper_,b_,m_,a_,assumptions_).orders[1]!=TruthValue::True) return false;
        const Expr derivative=differentiateExpression(value,variable_,b_,m_,a_,assumptions_);
        if (isHead(derivative,b_,BuiltinId::Derivative)) return false;
        const Expr left=normalized(substituteSymbol(value,variable_,lower_)),right=normalized(substituteSymbol(value,variable_,upper_));
        if (relation(strict ? RelationKind::Greater:RelationKind::GreaterEqual,left,integer(0)) && nonnegative(derivative,false,depth+1)) return true;
        if (relation(strict ? RelationKind::Greater:RelationKind::GreaterEqual,right,integer(0))
            && nonnegative(operation(BuiltinId::Negate,{derivative}),false,depth+1)) return true;
        // 内部停留点で値が非負，二階微分が非負なら，その点が大域最小である。
        if (!strict && realRegularityOnInterval(value,variable_,lower_,upper_,b_,m_,a_,assumptions_).orders[2]==TruthValue::True) {
            const Expr anchor=integer(0);
            if (relation(RelationKind::LessEqual,lower_,anchor) && relation(RelationKind::LessEqual,anchor,upper_)
                && relation(RelationKind::GreaterEqual,normalized(substituteSymbol(value,variable_,anchor)),integer(0))
                && zero(normalized(substituteSymbol(derivative,variable_,anchor)))) {
                const Expr second=differentiateExpression(derivative,variable_,b_,m_,a_,assumptions_);
                if (nonnegative(second,false,depth+1)) return true;
            }
        }
        return false;
    }
    TruthValue prove(const Expr& condition) {
        if (condition.isBoolean()) return condition.asBoolean() ? TruthValue::True:TruthValue::False;
        if (!condition.isCall()) return TruthValue::Unknown;
        const auto* definition=b_.find(condition.asCall().head);if (!definition) return TruthValue::Unknown;
        const auto& args=condition.asCall().arguments;
        if (definition->id==BuiltinId::LogicalAnd) {
            bool unknown=false;
            for (const auto& arg:args) {
                const auto result=prove(arg);
                if (result==TruthValue::False) return result;
                unknown|=result==TruthValue::Unknown;
            }
            return unknown ? TruthValue::Unknown:TruthValue::True;
        }
        const auto kind=[&]()->std::optional<RelationKind> {
            switch(definition->id) {case BuiltinId::Equal:return RelationKind::Equal;case BuiltinId::NotEqual:return RelationKind::NotEqual;
            case BuiltinId::Less:return RelationKind::Less;case BuiltinId::LessEqual:return RelationKind::LessEqual;
            case BuiltinId::Greater:return RelationKind::Greater;case BuiltinId::GreaterEqual:return RelationKind::GreaterEqual;default:return std::nullopt;}
        }();
        if (!kind || args.size()!=2) return TruthValue::Unknown;
        if (isHead(args[0],b_,BuiltinId::SymbolicIntegral) && isHead(args[1],b_,BuiltinId::SymbolicIntegral)) {
            const auto& lhs=args[0].asCall().arguments;const auto& rhs=args[1].asCall().arguments;
            if (lhs.size()==2 && rhs.size()==2 && lhs[1]==rhs[1] && lhs[1].isArray()) {
                const auto& spec=lhs[1].asArray();
                if (spec.rank()==1 && spec.size()==3 && spec.element(0).isSymbol()
                    && constantDefined(spec.element(1)) && constantDefined(spec.element(2))) {
                    const auto hull=extrema({spec.element(1),spec.element(2)});
                    if (hull && relation(RelationKind::Less,hull->lower,hull->upper)) {
                        IntervalCalculusProof inner{spec.element(0).asSymbol(),hull->lower,hull->upper,b_,m_,a_,parameters()};
                        const bool forward=relation(RelationKind::Less,spec.element(1),spec.element(2));
                        if (inner.valid() && inner.prove(call(b_,mathematics::builtinForRelation(forward ? *kind:mathematics::reverseRelation(*kind)),{lhs[0],rhs[0]}))==TruthValue::True)
                            return TruthValue::True;
                    }
                }
            }
        }
        if (!continuous(args[0]) || !continuous(args[1])) return TruthValue::Unknown;
        // ここで元の両辺が全区間で定義済みと証明された。Dの局所domain条件にも
        // その証明を渡すが，未確認の式へ条件を仮定して穴を消してはならない。
        for (const auto& value:args)
            if (const auto domains=mathematics::expressionDomainConditions(value,b_,m_))
                for (const auto& predicate:domains->predicates()) assumptions_.add(predicate);
        const Expr residual=difference(args[0],args[1]);
        if ((*kind==RelationKind::Equal || *kind==RelationKind::LessEqual || *kind==RelationKind::GreaterEqual) && zero(residual)) return TruthValue::True;
        if (*kind==RelationKind::Equal) {
            const Expr derivative=differentiateExpression(residual,variable_,b_,m_,a_,assumptions_);
            const auto c1=realRegularityOnInterval(residual,variable_,lower_,upper_,b_,m_,a_,assumptions_).orders[1];
            if ((c1==TruthValue::True || (c1==TruthValue::Unknown && range(derivative).has_value())) && zero(derivative))
                for (const Expr& anchor:{lower_,upper_,operation(BuiltinId::Divide,{operation(BuiltinId::Add,{lower_,upper_}),integer(2)})})
                    if (zero(normalized(substituteSymbol(residual,variable_,anchor)))) return TruthValue::True;
        }
        if (*kind==RelationKind::Greater || *kind==RelationKind::GreaterEqual)
            if (nonnegative(residual,*kind==RelationKind::Greater)) return TruthValue::True;
        if (*kind==RelationKind::Less || *kind==RelationKind::LessEqual)
            if (nonnegative(operation(BuiltinId::Negate,{residual}),*kind==RelationKind::Less)) return TruthValue::True;
        if (*kind==RelationKind::NotEqual && (nonnegative(residual,true) || nonnegative(operation(BuiltinId::Negate,{residual}),true))) return TruthValue::True;
        // 実値の反例をexact比較または保証付き包含で示す。
        for (const Expr& point:{lower_,upper_,operation(BuiltinId::Divide,{operation(BuiltinId::Add,{lower_,upper_}),integer(2)})}) {
            const Expr lhs=normalized(substituteSymbol(args[0],variable_,point)),rhs=normalized(substituteSymbol(args[1],variable_,point));
            if (!constantDefined(lhs) || !constantDefined(rhs)) continue;
            RelationKind opposite=RelationKind::NotEqual;
            switch(*kind) {case RelationKind::Equal:opposite=RelationKind::NotEqual;break;case RelationKind::NotEqual:opposite=RelationKind::Equal;break;
            case RelationKind::Greater:opposite=RelationKind::LessEqual;break;case RelationKind::GreaterEqual:opposite=RelationKind::Less;break;
            case RelationKind::Less:opposite=RelationKind::GreaterEqual;break;case RelationKind::LessEqual:opposite=RelationKind::Greater;break;}
            if (relation(opposite,lhs,rhs)) return TruthValue::False;
        }
        return TruthValue::Unknown;
    }
private:
    expression::Symbol variable_;Expr lower_,upper_;
    const evaluation::BuiltinRegistry& b_;const mathematics::MathRegistry& m_;const mathematics::AngleSemantics& a_;
    mathematics::AssumptionSet assumptions_;std::size_t nodes_=0,frontendNodes_=0;
};

// 変数の範囲はiteratorから得る。変数依存の追加仮定の下で，範囲外のanchorを使わない。
bool intervalParameterAssumptions(const mathematics::AssumptionSet& assumptions,const expression::Symbol& variable) {
    for (const auto& predicate:assumptions.predicates()) {
        if (const auto* order=std::get_if<mathematics::RelationPredicate>(&predicate)) {
            if (dependsOn(order->lhs,variable) || dependsOn(order->rhs,variable)) return false;
        } else {
            const auto& domain=std::get<mathematics::DomainPredicate>(predicate);
            if (domain.expression==Expr{variable} && (domain.domain==mathematics::NumericDomain::Real
                || domain.domain==mathematics::NumericDomain::Complex)) continue;
            if (dependsOn(domain.expression,variable)) return false;
        }
    }
    return true;
}
}

mathematics::TruthValue proveRealIntervalRelation(const Expr& condition,const expression::Symbol& variable,
    const Expr& lower,const Expr& upper,const evaluation::BuiltinRegistry& builtins,const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,const mathematics::AssumptionSet& assumptions) {
    if (!intervalParameterAssumptions(assumptions,variable)) return TruthValue::Unknown;
    IntervalCalculusProof proof{variable,lower,upper,builtins,mathematics,angles,assumptions};
    return proof.valid() ? proof.prove(condition):TruthValue::Unknown;
}

bool realCalculusFrontendsDefined(const Expr& value,const expression::Symbol& variable,
    const Expr& lower,const Expr& upper,const evaluation::BuiltinRegistry& builtins,const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,const mathematics::AssumptionSet& assumptions) {
    if (!intervalParameterAssumptions(assumptions,variable)) return false;
    IntervalCalculusProof proof{variable,lower,upper,builtins,mathematics,angles,assumptions};
    return proof.valid() && proof.frontendsDefined(value);
}

bool realCalculusAssumptionsOnInterval(const mathematics::AssumptionSet& requested,const expression::Symbol& variable,
    const Expr& lower,const Expr& upper,const evaluation::BuiltinRegistry& builtins,const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,const mathematics::AssumptionSet& assumptions) {
    if (!intervalParameterAssumptions(assumptions,variable)) return false;
    IntervalCalculusProof proof{variable,lower,upper,builtins,mathematics,angles,assumptions};
    return proof.valid() && proof.premises(requested);
}

std::optional<std::array<Expr,2>> realIntegralBounds(const Expr& value,const expression::Symbol& variable,
    const Expr& lower,const Expr& upper,const evaluation::BuiltinRegistry& builtins,const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,const mathematics::AssumptionSet& assumptions) {
    if (!intervalParameterAssumptions(assumptions,variable)) return std::nullopt;
    IntervalCalculusProof proof{variable,lower,upper,builtins,mathematics,angles,assumptions};
    if (!proof.valid()) {
        IntervalCalculusProof reverse{variable,upper,lower,builtins,mathematics,angles,assumptions};
        if (!reverse.valid()) return std::nullopt;
        const auto valueBounds=realIntegralBounds(value,variable,upper,lower,builtins,mathematics,angles,assumptions);
        return valueBounds ? std::optional{std::array<Expr,2>{reverse.operation(BuiltinId::Negate,{(*valueBounds)[1]}),reverse.operation(BuiltinId::Negate,{(*valueBounds)[0]})}}:std::nullopt;
    }
    const auto range=proof.range(value);if (!range) return std::nullopt;
    const auto width=proof.difference(upper,lower);
    return std::array<Expr,2>{proof.product(width,range->lower),proof.product(width,range->upper)};
}

bool realRiemannIntegrable(const Expr& value,const expression::Symbol& variable,
    const Expr& lower,const Expr& upper,const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,const mathematics::AngleSemantics& angles,const mathematics::AssumptionSet& assumptions) {
    if (realIntegralBounds(value,variable,lower,upper,builtins,mathematics,angles,assumptions)) return true;
    const auto lo=expression::exact::realRational(lower),hi=expression::exact::realRational(upper);
    if (!lo || !hi || !(*lo<*hi) || !intervalParameterAssumptions(assumptions,variable)) return false;
    const auto partition=detail::partitionRealCases(value,variable,builtins,mathematics);if (!partition || partition->boundaries.size()>32) return false;
    std::vector<Rational> cuts{*lo};for (const auto& cut:partition->boundaries) if (*lo<cut && cut<*hi) cuts.push_back(cut);cuts.push_back(*hi);
    const mathematics::KnowledgeContext knowledge{builtins,mathematics,assumptions};
    for (const auto& point:cuts) {
        const auto position=std::lower_bound(partition->boundaries.begin(),partition->boundaries.end(),point);const auto index=static_cast<std::size_t>(position-partition->boundaries.begin());
        const auto selected=position!=partition->boundaries.end() && *position==point ? partition->points[index]:partition->cells[index];if (!selected) return false;
        const auto branch=detail::caseBranchView(value.asCall().arguments[*selected],builtins);
        const auto actual=detail::rationalCasePointValue(*branch->value,variable,expression::exact::rational(point),builtins,mathematics,angles,assumptions);
        if (!actual || !knowledge.facts(*actual).isProvablyReal()) return false;
        const auto domain=mathematics::expressionDomainConditions(*actual,builtins,mathematics);if (!domain) return false;
        for (const auto& predicate:domain->predicates()) if (knowledge.prove(predicate)!=TruthValue::True) return false;
    }
    for (std::size_t i=1;i<cuts.size();++i) {
        const Rational sample=(cuts[i-1]+cuts[i])/Rational{BigInt{2}};
        const auto position=std::upper_bound(partition->boundaries.begin(),partition->boundaries.end(),sample);
        const auto selected=partition->cells[static_cast<std::size_t>(position-partition->boundaries.begin())];if (!selected) return false;
        const auto branch=detail::caseBranchView(value.asCall().arguments[*selected],builtins);
        if (!realIntegralBounds(*branch->value,variable,expression::exact::rational(cuts[i-1]),expression::exact::rational(cuts[i]),builtins,mathematics,angles,assumptions)) return false;
    }
    return true;
}

} // namespace mmcal::symbolic
