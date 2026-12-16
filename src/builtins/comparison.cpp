// 比較演算
#include "comparison.hpp"

#include "error/error_message.hpp"
#include "approximation/certified_evaluator.hpp"
#include "approximation/certification_error.hpp"
#include "evaluation/evaluation_budget.hpp"
#include "mathematics/value_facts.hpp"
#include "mathematics/definedness.hpp"
#include "names.hpp"
#include "mathematics/assumption_set.hpp"
#include "mathematics/knowledge_context.hpp"
#include "mathematics/predicate.hpp"
#include "numeric/decimal_approximation.hpp"
#include "numeric/complex_decimal_approximation.hpp"
#include "numeric/rational.hpp"
#include "symbolic/algebraic_expression.hpp"
#include "symbolic/algebraic_number.hpp"
#include "symbolic/polynomial.hpp"

#include <optional>
#include <array>

#include <compare>
#include <string>
#include <utility>
#include <vector>

namespace mmcal::builtins {
namespace {

using evaluation::BuiltinId;
using expression::Expr;
using expression::Symbol;

void requireBinary(std::span<const Expr> arguments, std::string_view name) {
    if (arguments.size() != 2)
        error::throwCalcError(
            error::CalcErrorType::Type,
            std::string{name} + " expects 2 arguments");
}

[[nodiscard]] Expr unresolved(
    const Symbol& head,
    const Expr& lhs,
    const Expr& rhs) {
    return Expr::call(head, {lhs, rhs});
}

struct RealBounds final {
    numeric::Rational lower;
    numeric::Rational upper;
};

struct ComplexBounds final {
    RealBounds real;
    RealBounds imaginary;
};

[[nodiscard]] std::optional<RealBounds> informationBounds(const Expr& value) {
    if (value.isNumber() && value.asNumber().isReal()) {
        const numeric::Rational exact = value.asNumber().asReal().toRational();
        return RealBounds{exact, exact};
    }
    if (value.isDecimalApproximation()) {
        const auto& approximate = value.asDecimalApproximation();
        if (!approximate.hasRigorousEnclosure())
            return std::nullopt;
        return RealBounds{approximate.informationLower(), approximate.informationUpper()};
    }
    return std::nullopt;
}

[[nodiscard]] std::optional<ComplexBounds> complexInformationBounds(const Expr& value) {
    if (value.isNumber()) {
        const auto& number = value.asNumber();
        if (number.isReal()) {
            const numeric::Rational exact = number.asReal().toRational();
            return ComplexBounds{RealBounds{exact, exact}, RealBounds{numeric::Rational{}, numeric::Rational{}}};
        }
        const auto& complex = number.asComplex();
        return ComplexBounds{
            RealBounds{complex.real.toRational(), complex.real.toRational()},
            RealBounds{complex.imaginary.toRational(), complex.imaginary.toRational()}};
    }
    if (value.isDecimalApproximation()) {
        const auto& approximate = value.asDecimalApproximation();
        if (!approximate.hasRigorousEnclosure())
            return std::nullopt;
        return ComplexBounds{
            RealBounds{approximate.informationLower(), approximate.informationUpper()},
            RealBounds{numeric::Rational{}, numeric::Rational{}}};
    }
    if (value.isComplexDecimalApproximation()) {
        const auto& approximate = value.asComplexDecimalApproximation();
        if (!approximate.real().hasRigorousEnclosure()
            || !approximate.imaginary().hasRigorousEnclosure())
            return std::nullopt;
        return ComplexBounds{
            RealBounds{approximate.realInformationLower(), approximate.realInformationUpper()},
            RealBounds{approximate.imaginaryInformationLower(), approximate.imaginaryInformationUpper()}};
    }
    return std::nullopt;
}

[[nodiscard]] bool disjoint(const RealBounds& lhs, const RealBounds& rhs) {
    return lhs.upper < rhs.lower || rhs.upper < lhs.lower;
}

[[nodiscard]] bool samePoint(const RealBounds& lhs, const RealBounds& rhs) {
    return lhs.lower == lhs.upper
        && rhs.lower == rhs.upper
        && lhs.lower == rhs.lower;
}

[[nodiscard]] std::optional<symbolic::AlgebraicNumber> algebraicValue(
    const Expr& value,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics) {
    return symbolic::exactAlgebraicValue(value, registry, mathematics);
}

[[nodiscard]] std::optional<bool> sameDenominatorRationalPolynomialIdentity(
    const Expr& lhs,
    const Expr& rhs,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics) {
    const auto divideArguments = [&](const Expr& value) -> const std::vector<Expr>* {
        if (!registry.isCallTo(value, evaluation::BuiltinId::Divide)
            || value.asCall().arguments.size() != 2)
            return nullptr;
        return &value.asCall().arguments;
    };
    const auto* left = divideArguments(lhs);
    const auto* right = divideArguments(rhs);
    if (!left || !right || !((*left)[1] == (*right)[1]))
        return std::nullopt;

    std::vector<Symbol> symbols = symbolic::collectSymbols((*left)[0]);
    for (const Symbol& symbol : symbolic::collectSymbols((*right)[0])) {
        bool found = false;
        for (const Symbol& existing : symbols)
            if (existing.sameIdentity(symbol)) { found = true; break; }
        if (!found)
            symbols.push_back(symbol);
    }
    if (symbols.size() != 1)
        return std::nullopt;
    const auto leftPolynomial = symbolic::toRationalPolynomial(
        (*left)[0], symbols.front(), registry);
    const auto rightPolynomial = symbolic::toRationalPolynomial(
        (*right)[0], symbols.front(), registry);
    if (!leftPolynomial || !rightPolynomial)
        return std::nullopt;
    // Different polynomials can agree at particular inputs. An identity
    // with a possible pole also needs to remain available to solve.
    if (leftPolynomial->coefficients() != rightPolynomial->coefficients())
        return std::nullopt;
    const auto conditions = mathematics::expressionDomainConditions(lhs, registry, mathematics);
    return conditions && conditions->empty() ? std::optional{true} : std::nullopt;
}

[[nodiscard]] std::optional<bool> algebraicOrderResult(
    const Symbol& head,
    const Expr& lhs,
    const Expr& rhs,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics) {
    const auto left = algebraicValue(lhs, registry, mathematics);
    const auto right = algebraicValue(rhs, registry, mathematics);
    if (!left || !right)
        return std::nullopt;

    const auto order = left->exactRealCompare(*right);
    if (!order)
        return std::nullopt;
    if (head.view() == names::less)
        return *order == symbolic::AlgebraicOrder::Less;
    if (head.view() == names::lessEqual)
        return *order != symbolic::AlgebraicOrder::Greater;
    if (head.view() == names::greater)
        return *order == symbolic::AlgebraicOrder::Greater;
    if (head.view() == names::greaterEqual)
        return *order != symbolic::AlgebraicOrder::Less;
    return std::nullopt;
}

} // namespace

Expr evaluateComparison(
    const Symbol& head,
    std::span<const Expr> arguments,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics) {
    requireBinary(arguments, head.view());

    const Expr& lhs = arguments[0];
    const Expr& rhs = arguments[1];

    if (head.view() == names::equal || head.view() == names::notEqual) {
        bool determined = false;
        bool equal = false;

        if (lhs == rhs) {
            if (lhs.isCall() && !mathematics::denominatorDomainConditions(lhs, registry, mathematics).empty())
                return unresolved(head, lhs, rhs);
            determined = true;
            equal = true;
        }
        else if (lhs.isNumber() && rhs.isNumber()) {
            determined = true;
            equal = lhs.asNumber() == rhs.asNumber();
        }
        else if (lhs.isBoolean() && rhs.isBoolean()) {
            determined = true;
            equal = lhs.asBoolean() == rhs.asBoolean();
        }
        else if (lhs.isString() && rhs.isString()) {
            determined = true;
            equal = lhs.asString() == rhs.asString();
        }
        else {
            if (const auto rationalIdentity = sameDenominatorRationalPolynomialIdentity(
                    lhs, rhs, registry, mathematics)) {
                determined = true;
                equal = *rationalIdentity;
            }

            const auto leftAlgebraic = determined ? std::nullopt : algebraicValue(lhs, registry, mathematics);
            const auto rightAlgebraic = algebraicValue(rhs, registry, mathematics);
            if (leftAlgebraic && rightAlgebraic) {
                if (const auto exact = leftAlgebraic->exactEquals(*rightAlgebraic)) {
                    determined = true;
                    equal = *exact;
                }
            }

            const auto leftBounds = determined ? std::nullopt : complexInformationBounds(lhs);
            const auto rightBounds = determined ? std::nullopt : complexInformationBounds(rhs);
            if (leftBounds && rightBounds) {
                if (disjoint(leftBounds->real, rightBounds->real)
                    || disjoint(leftBounds->imaginary, rightBounds->imaginary)) {
                    determined = true;
                    equal = false;
                }
                else if (samePoint(leftBounds->real, rightBounds->real)
                    && samePoint(leftBounds->imaginary, rightBounds->imaginary)) {
                    determined = true;
                    equal = true;
                }
            }
        }

        // InformationEnclosureだけで証明できない近似値や記号式の不一致を、誤ってfalseとは断定しない。
        if (!determined)
            return unresolved(head, lhs, rhs);

        return Expr{head.view() == names::equal ? equal : !equal};
    }

    if (const auto algebraic = algebraicOrderResult(
            head, lhs, rhs, registry, mathematics))
        return Expr{*algebraic};

    const auto left = informationBounds(lhs);
    const auto right = informationBounds(rhs);
    if (!left || !right)
        return unresolved(head, lhs, rhs);

    if (head.view() == names::less) {
        if (left->upper < right->lower) return Expr{true};
        if (left->lower >= right->upper) return Expr{false};
        return unresolved(head, lhs, rhs);
    }
    if (head.view() == names::lessEqual) {
        if (left->upper <= right->lower) return Expr{true};
        if (left->lower > right->upper) return Expr{false};
        return unresolved(head, lhs, rhs);
    }
    if (head.view() == names::greater) {
        if (left->lower > right->upper) return Expr{true};
        if (left->upper <= right->lower) return Expr{false};
        return unresolved(head, lhs, rhs);
    }
    if (head.view() == names::greaterEqual) {
        if (left->lower >= right->upper) return Expr{true};
        if (left->upper < right->lower) return Expr{false};
        return unresolved(head, lhs, rhs);
    }

    error::throwCalcError(
        error::CalcErrorType::Internal,
        "Unknown comparison operator");
}

std::optional<bool> proveNumericComparison(BuiltinId id, const Expr& lhs, const Expr& rhs,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::EvaluationStep);
    const std::array<Expr, 2> values{lhs, rhs};
    const Expr result = evaluateComparison(registry.symbol(id), values, registry, mathematics);
    if (result.isBoolean())
        return result.asBoolean();

    if (!mathematics::inferValueFacts(lhs, registry, mathematics).isProvablyReal()
        || !mathematics::inferValueFacts(rhs, registry, mathematics).isProvablyReal())
        return std::nullopt;

    // 厳密な超越定数にも保証された境界がある。既存の近似値にはInformationEnclosureを使い，
    // 精密化で表示桁へ置き換えない。
    const approximation::CertifiedEvaluator certified{registry, mathematics, angles};
    for (std::size_t bits = 64; bits <= 1024; bits *= 2) {
        evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::CertifiedRefinement);
        try {
            const auto left = certified.enclose(lhs, bits,
                approximation::CertifiedEvaluator::EnclosureKind::Information);
            const auto right = certified.enclose(rhs, bits,
                approximation::CertifiedEvaluator::EnclosureKind::Information);
            if (!left || !right || !left->isReal() || !right->isReal())
                break;
            const auto& l = left->asReal();
            const auto& r = right->asReal();
            if (id == BuiltinId::Less) {
                if (l.upper() < r.lower()) return true;
                if (l.lower() >= r.upper()) return false;
            }
            else if (id == BuiltinId::LessEqual) {
                if (l.upper() <= r.lower()) return true;
                if (l.lower() > r.upper()) return false;
            }
            else if (id == BuiltinId::Greater) {
                if (l.lower() > r.upper()) return true;
                if (l.upper() <= r.lower()) return false;
            }
            else if (id == BuiltinId::GreaterEqual) {
                if (l.lower() >= r.upper()) return true;
                if (l.upper() < r.lower()) return false;
            }
            else if (id == BuiltinId::Equal || id == BuiltinId::NotEqual) {
                if (l.upper() < r.lower() || r.upper() < l.lower())
                    return id == BuiltinId::NotEqual;
                if (l.lower() == l.upper() && r.lower() == r.upper() && l.lower() == r.lower())
                    return id == BuiltinId::Equal;
            }
        }
        catch (const approximation::PrecisionInsufficient& insufficient) {
            if (!insufficient.refinable()) break;
        }
        catch (const approximation::CertifiedBackendUnsupported&) {
            break;
        }
        catch (const error::CalcError& failure) {
            if (failure.type() != error::CalcErrorType::Domain) throw;
            break;
        }
    }
    return std::nullopt;
}

Expr evaluateLogicalAnd(
    std::span<const Expr> arguments,
    const evaluation::BuiltinRegistry& registry) {
    std::vector<Expr> unresolvedArguments;

    for (const Expr& argument : arguments) {
        if (!argument.isBoolean()) {
            unresolvedArguments.push_back(argument);
            continue;
        }

        if (!argument.asBoolean())
            return Expr{false};
    }

    if (unresolvedArguments.empty())
        return Expr{true};
    if (unresolvedArguments.size() == 1)
        return unresolvedArguments.front();

    return Expr::call(registry.symbol(evaluation::BuiltinId::LogicalAnd), std::move(unresolvedArguments));
}

Expr evaluateElement(
    std::span<const Expr> arguments,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics) {
    requireBinary(arguments, names::element);
    if (!arguments[1].isSymbol())
        error::throwCalcError(
            error::CalcErrorType::Type,
            "element domain must be Integer, Rational, Real, or Complex");

    mathematics::NumericDomain domain = mathematics::NumericDomain::Unknown;
    const std::string_view name = arguments[1].asSymbol().view();
    if (name == "Integer") domain = mathematics::NumericDomain::Integer;
    else if (name == "Rational") domain = mathematics::NumericDomain::Rational;
    else if (name == "Real") domain = mathematics::NumericDomain::Real;
    else if (name == "Complex") domain = mathematics::NumericDomain::Complex;
    else
        error::throwCalcError(
            error::CalcErrorType::Type,
            "element domain must be Integer, Rational, Real, or Complex");

    const mathematics::AssumptionSet assumptions;
    const mathematics::KnowledgeContext knowledge{registry, mathematics, assumptions};
    const mathematics::TruthValue truth = knowledge.prove(
        mathematics::elementOf(arguments[0], domain));
    if (truth == mathematics::TruthValue::True)
        return Expr{true};
    if (truth == mathematics::TruthValue::False)
        return Expr{false};
    return Expr::call(registry.symbol(evaluation::BuiltinId::Element),
        {arguments[0], arguments[1]});
}

} // namespace mmcal::builtins
