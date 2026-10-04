// 記号積分integrate
#include "symbolic/cases.hpp"
#include "integration.hpp"

#include "approximation/certified_evaluator.hpp"
#include "approximation/real_interval.hpp"
#include "mathematics/definedness.hpp"
#include "expression/exact_value.hpp"
#include "mathematics/knowledge_context.hpp"
#include "mathematics/trigonometric_polynomial.hpp"
#include "mathematics/value_facts.hpp"
#include "numeric/big_int.hpp"
#include "numeric/integer_algorithms.hpp"
#include "numeric/number.hpp"
#include "numeric/rational.hpp"
#include "simplification/full_simplifier.hpp"
#include "simplification/simplification_context.hpp"
#include "simplification/simplifier.hpp"
#include "evaluation/evaluation_budget.hpp"
#include "error/error_message.hpp"
#include "symbolic/differentiation.hpp"
#include "symbolic/algebraic_expression.hpp"
#include "symbolic/limit.hpp"
#include "symbolic/algebra_transforms.hpp"
#include "symbolic/polynomial.hpp"
#include "symbolic/risch_core.hpp"
#include "symbolic/risch_differential_equation.hpp"
#include "symbolic/risch_differential_reduction.hpp"
#include "symbolic/risch_expression.hpp"
#include "symbolic/risch_tower_recognizer.hpp"
#include "symbolic/substitution.hpp"
#include "symbolic/series.hpp"
#include "symbols/symbol_table.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <map>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace mmcal::symbolic {
namespace {

using approximation::CertifiedBinding;
using approximation::CertifiedEvaluator;
using approximation::CertifiedValue;
using approximation::RealInterval;
using evaluation::BuiltinId;
using expression::Expr;
using expression::exact::integer;
using expression::exact::isOne;
using expression::exact::isZero;
using expression::exact::rational;
using numeric::BigInt;
using numeric::Number;
using numeric::Rational;

constexpr std::size_t maximumIntegrationDepth = 24;
constexpr std::size_t maximumSubstitutionCandidates = 32;

// 評価ごとに範囲を限定し，厳密な保持積分をキーとする。試行した置換の失敗で，
// 別の残った部分積分を分類しない。
struct IntegrationAttemptLog final {
    std::vector<IntegrationUnresolvedReason> reasons;
};
thread_local IntegrationAttemptLog* activeIntegrationAttempts = nullptr;
class IntegrationAttemptScope final {
public:
    explicit IntegrationAttemptScope(IntegrationAttemptLog& log)
        : previous_(std::exchange(activeIntegrationAttempts,&log)) {}
    ~IntegrationAttemptScope() { activeIntegrationAttempts=previous_; }
private:
    IntegrationAttemptLog* previous_;
};

[[nodiscard]] bool isHead(
    const Expr& expression,
    const evaluation::BuiltinRegistry& builtins,
    BuiltinId id) {
    return builtins.isCallTo(expression, id);
}

[[nodiscard]] bool containsHead(
    const Expr& expression,
    const evaluation::BuiltinRegistry& builtins,
    BuiltinId id) {
    if (isHead(expression, builtins, id))
        return true;
    if (!expression.isCall())
        return false;
    for (const Expr& argument : expression.asCall().arguments)
        if (containsHead(argument, builtins, id))
            return true;
    return false;
}

[[nodiscard]] Expr call(
    const evaluation::BuiltinRegistry& builtins,
    BuiltinId id,
    std::vector<Expr> arguments) {
    return Expr::call(builtins.symbol(id), std::move(arguments));
}


[[nodiscard]] Expr simplify(
    Expr expression,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    return simplification::Simplifier{}.simplify(
        expression,
        simplification::SimplificationContext{builtins, mathematics, angles});
}

[[nodiscard]] Expr fullSimplify(
    Expr expression,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    return simplification::fullSimplify(
        expression,
        simplification::SimplificationContext{builtins, mathematics, angles},
        simplification::FullSimplificationOptions{48});
}

[[nodiscard]] Expr add(
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    std::vector<Expr> arguments) {
    return simplify(call(builtins, BuiltinId::Add, std::move(arguments)), builtins, mathematics, angles);
}

[[nodiscard]] Expr multiply(
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    std::vector<Expr> arguments) {
    return simplify(call(builtins, BuiltinId::Multiply, std::move(arguments)), builtins, mathematics, angles);
}

[[nodiscard]] Expr divide(
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    Expr numerator,
    Expr denominator) {
    if (denominator.isNumber() && denominator.asNumber().isReal()) {
        const Rational value = denominator.asNumber().asReal().toRational();
        if (value == Rational{BigInt{1}})
            return numerator;
        if (value == Rational{BigInt{-1}})
            return simplify(call(builtins, BuiltinId::Negate, {std::move(numerator)}),
                builtins, mathematics, angles);
    }
    return simplify(call(builtins, BuiltinId::Divide,
        {std::move(numerator), std::move(denominator)}), builtins, mathematics, angles);
}

[[nodiscard]] Expr subtract(
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    Expr lhs,
    Expr rhs) {
    return simplify(call(builtins, BuiltinId::Subtract,
        {std::move(lhs), std::move(rhs)}), builtins, mathematics, angles);
}

[[nodiscard]] Expr negate(
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    Expr value) {
    return simplify(call(builtins, BuiltinId::Negate, {std::move(value)}), builtins, mathematics, angles);
}

[[nodiscard]] Expr power(
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    Expr base,
    Expr exponent) {
    return simplify(call(builtins, BuiltinId::Power,
        {std::move(base), std::move(exponent)}), builtins, mathematics, angles);
}

[[nodiscard]] Expr unresolved(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins) {
    return call(builtins, BuiltinId::SymbolicIntegral, {expression, Expr{variable}});
}

void recordRischFailure(const Expr& expression,const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,risch::RischFailure failure,bool nonElementary=false,
    const char* proofExplanation=nullptr) {
    if (!activeIntegrationAttempts || failure==risch::RischFailure::None) return;
    auto disposition=IntegrationDisposition::UnsupportedByEngine;
    std::string explanation;
    if (nonElementary && failure==risch::RischFailure::NoRationalSolution) {
        disposition=IntegrationDisposition::ProvenNonElementary;
        explanation=proofExplanation ? proofExplanation : "a complete reduced Risch differential equation has no rational solution in the certified coefficient field; the hyperexponential criterion proves that no elementary antiderivative exists; a special-function antiderivative may still exist";
    } else if (failure==risch::RischFailure::NoRationalSolution) {
        disposition=IntegrationDisposition::NoRationalRdeSolution;
        explanation="the reduced Risch equation has no rational solution in its coefficient field; this alone does not decide elementary integrability or the existence of a special-function antiderivative";
    } else if (risch::isRischResourceLimit(failure)) {
        disposition=IntegrationDisposition::ResourceLimit;
        switch(failure) {
        case risch::RischFailure::DegreeLimit: explanation="the polynomial degree or integer-residue budget was exceeded"; break;
        case risch::RischFailure::TowerDepthLimit: explanation="the differential-extension depth budget was exceeded"; break;
        case risch::RischFailure::IntermediateBitLimit: explanation="the exact coefficient bit-length budget was exceeded"; break;
        case risch::RischFailure::RdeMatrixSizeLimit:
        case risch::RischFailure::MatrixSizeLimit: explanation="the exact matrix-size budget was exceeded"; break;
        case risch::RischFailure::ResidueSearchLimit: explanation="the residue root-search budget was exceeded"; break;
        case risch::RischFailure::CoefficientCountLimit: explanation="the coefficient-count budget was exceeded"; break;
        default: explanation="the exact reduction work budget was exceeded"; break;
        }
        explanation += "; no conclusion about elementary integrability was made";
    } else return;
    IntegrationUnresolvedReason reason{unresolved(expression,variable,builtins),disposition,std::move(explanation)};
    auto& reasons=activeIntegrationAttempts->reasons;
    const auto existing=std::find_if(reasons.begin(),reasons.end(),[&](const auto& r){return r.integral==reason.integral;});
    if(existing==reasons.end()) reasons.push_back(std::move(reason));
    else if (disposition==IntegrationDisposition::ProvenNonElementary
        || (existing->disposition!=IntegrationDisposition::ProvenNonElementary
            && (disposition==IntegrationDisposition::ResourceLimit || existing->disposition==IntegrationDisposition::UnsupportedByEngine)))
        *existing=std::move(reason);
}

[[nodiscard]] bool exceedsGeneratorPowerBudget(const Expr& expression,
    const expression::Symbol& generator,const evaluation::BuiltinRegistry& builtins,std::uint64_t maximum) {
    if (!expression.isCall()) return false;
    const auto& arguments=expression.asCall().arguments;
    if (isHead(expression,builtins,BuiltinId::Power) && arguments.size()==2
        && containsSymbol(arguments[0],generator)) {
        const auto exponent=expression::exact::realRational(arguments[1]);
        if (exponent && exponent->isInteger() && exponent->numerator().abs()>BigInt::fromUnsigned(maximum)) return true;
    }
    return std::ranges::any_of(arguments,[&](const auto& a){return exceedsGeneratorPowerBudget(a,generator,builtins,maximum);});
}

// 大きな被開平式を展開せず，既知の多項式の次数上限を判定する。未知の函数名や有理数・非整数の冪は，
// 上限超過ではなく未対応とする。
[[nodiscard]] std::optional<std::size_t> cappedPolynomialDegree(const Expr& expression,
    const expression::Symbol& variable,const evaluation::BuiltinRegistry& builtins,
    std::size_t cap,std::size_t depth=0) {
    if(depth>24) return std::nullopt;
    if(expression::exact::realRational(expression)) return 0;
    if(expression.isSymbol()) return expression.asSymbol().sameIdentity(variable)?std::optional<std::size_t>{1}:std::nullopt;
    if(!expression.isCall()) return std::nullopt;
    const auto& args=expression.asCall().arguments;
    const auto recurse=[&](const Expr& value){return cappedPolynomialDegree(value,variable,builtins,cap,depth+1);};
    if(isHead(expression,builtins,BuiltinId::Negate) && args.size()==1) return recurse(args[0]);
    if(isHead(expression,builtins,BuiltinId::Add) || isHead(expression,builtins,BuiltinId::Subtract)
        || isHead(expression,builtins,BuiltinId::Multiply)) {
        std::size_t degree=0;
        const bool product=isHead(expression,builtins,BuiltinId::Multiply);
        for(const auto& arg:args) {
            const auto d=recurse(arg);if(!d)return std::nullopt;
            degree=product?std::min(cap+1,degree+*d):std::max(degree,*d);
        }
        return degree;
    }
    if(isHead(expression,builtins,BuiltinId::Power) && args.size()==2) {
        const auto d=recurse(args[0]);const auto n=expression::exact::realRational(args[1]);
        if(!d || !n || !n->isInteger() || n->numerator().isNegative()) return std::nullopt;
        if(!*d || n->isZero())return 0;
        if(n->numerator()>BigInt::fromUnsigned(cap))return cap+1;
        return std::min(cap+1,*d*static_cast<std::size_t>(*numeric::tryToUint64(n->numerator())));
    }
    if(isHead(expression,builtins,BuiltinId::Divide) && args.size()==2) {
        const auto denominator=expression::exact::realRational(args[1]);
        if(denominator && !denominator->isZero())return recurse(args[0]);
    }
    return std::nullopt;
}

[[nodiscard]] bool containsVariable(
    const Expr& expression,
    const expression::Symbol& variable) {
    return containsSymbol(expression, variable);
}

[[nodiscard]] bool provablyNonZero(
    const Expr& expression,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics) {
    if (expression.isNumber())
        return !expression.asNumber().isZero();
    const mathematics::ValueFacts facts = mathematics::inferValueFacts(
        expression, builtins, mathematics);
    return facts.sign == mathematics::RealSign::Positive
        || facts.sign == mathematics::RealSign::Negative
        || facts.provablyNonReal;
}

struct FactorSplit final {
    Expr constant;
    Expr dependent;
};

[[nodiscard]] FactorSplit splitConstantFactor(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    if (!containsVariable(expression, variable))
        return FactorSplit{expression, integer(1)};

    std::vector<Expr> constants;
    std::vector<Expr> dependent;
    if (isHead(expression, builtins, BuiltinId::Multiply)) {
        for (const Expr& factor : expression.asCall().arguments) {
            if (containsVariable(factor, variable))
                dependent.push_back(factor);
            else
                constants.push_back(factor);
        }
    }
    else if (isHead(expression, builtins, BuiltinId::Negate)
        && expression.asCall().arguments.size() == 1) {
        FactorSplit inner = splitConstantFactor(
            expression.asCall().arguments[0], variable, builtins, mathematics, angles);
        inner.constant = negate(builtins, mathematics, angles, std::move(inner.constant));
        return inner;
    }
    else if (isHead(expression, builtins, BuiltinId::Divide)
        && expression.asCall().arguments.size() == 2
        && !containsVariable(expression.asCall().arguments[1], variable)) {
        FactorSplit inner = splitConstantFactor(
            expression.asCall().arguments[0], variable, builtins, mathematics, angles);
        inner.constant = divide(
            builtins, mathematics, angles,
            std::move(inner.constant), expression.asCall().arguments[1]);
        return inner;
    }
    else {
        dependent.push_back(expression);
    }

    return FactorSplit{
        constants.empty() ? integer(1)
            : multiply(builtins, mathematics, angles, std::move(constants)),
        dependent.empty() ? integer(1)
            : multiply(builtins, mathematics, angles, std::move(dependent))};
}

[[nodiscard]] std::optional<Expr> polynomialProportionalFactor(
    const Expr& lhs,
    const Expr& rhs,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    auto left = toExpressionPolynomial(
        lhs, variable, builtins, mathematics, angles, PolynomialConversionOptions{64, 256});
    auto right = toExpressionPolynomial(
        rhs, variable, builtins, mathematics, angles, PolynomialConversionOptions{64, 256});
    if (!left || !right || left->degree() != right->degree())
        return std::nullopt;

    std::optional<Expr> ratio;
    const std::size_t count = std::max(left->coefficients().size(), right->coefficients().size());
    for (std::size_t i = 0; i < count; ++i) {
        const Expr lc = left->coefficient(i);
        const Expr rc = right->coefficient(i);
        if (isZero(lc) && isZero(rc))
            continue;
        if (isZero(rc))
            return std::nullopt;
        if (!ratio) {
            ratio = divide(builtins, mathematics, angles, lc, rc);
            if (containsVariable(*ratio, variable))
                return std::nullopt;
            continue;
        }
        Expr difference = subtract(builtins, mathematics, angles,
            lc,
            multiply(builtins, mathematics, angles, {*ratio, rc}));
        if (!isZero(difference))
            return std::nullopt;
    }
    return ratio;
}

[[nodiscard]] std::optional<Expr> denominatorProportionalFactor(
    const Expr& lhs,
    const Expr& rhs,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    if (lhs == rhs)
        return integer(1);
    if (const auto polynomialRatio = polynomialProportionalFactor(
            lhs, rhs, variable, builtins, mathematics, angles))
        return polynomialRatio;

    // principal sqrtについて sqrt(k z)=sqrt(k)sqrt(z) は k>0 の実数なら大域的に安全。
    // 二次式の平方完成で生じる正のRational scaleだけをここで認める。
    if (isHead(lhs, builtins, BuiltinId::Sqrt)
        && isHead(rhs, builtins, BuiltinId::Sqrt)
        && lhs.asCall().arguments.size() == 1
        && rhs.asCall().arguments.size() == 1) {
        const auto radicandRatio = polynomialProportionalFactor(
            lhs.asCall().arguments[0], rhs.asCall().arguments[0], variable,
            builtins, mathematics, angles);
        if (radicandRatio) {
            const auto exactRatio = expression::exact::realRational(*radicandRatio);
            if (exactRatio && *exactRatio > Rational{BigInt{0}}) {
                return simplify(call(builtins, BuiltinId::Sqrt, {*radicandRatio}),
                    builtins, mathematics, angles);
            }
        }
    }

    FactorSplit left = splitConstantFactor(lhs, variable, builtins, mathematics, angles);
    FactorSplit right = splitConstantFactor(rhs, variable, builtins, mathematics, angles);
    if (isZero(right.constant))
        return std::nullopt;
    if (left.dependent == right.dependent)
        return divide(builtins, mathematics, angles, left.constant, right.constant);
    if (!isOne(left.constant) || !isOne(right.constant)) {
        if (const auto dependentRatio = denominatorProportionalFactor(
                left.dependent, right.dependent, variable,
                builtins, mathematics, angles)) {
            return multiply(builtins, mathematics, angles, {
                divide(builtins, mathematics, angles, left.constant, right.constant),
                *dependentRatio});
        }
    }
    return std::nullopt;
}

[[nodiscard]] std::optional<Expr> proportionalFactor(
    const Expr& target,
    const Expr& reference,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    const Expr left = simplify(target, builtins, mathematics, angles);
    const Expr right = simplify(reference, builtins, mathematics, angles);
    if (left == right)
        return integer(1);
    if (isZero(right))
        return std::nullopt;

    if (isHead(left, builtins, BuiltinId::Divide)
        && isHead(right, builtins, BuiltinId::Divide)
        && left.asCall().arguments.size() == 2
        && right.asCall().arguments.size() == 2) {
        const auto numeratorRatio = proportionalFactor(
            left.asCall().arguments[0], right.asCall().arguments[0], variable,
            builtins, mathematics, angles);
        if (!numeratorRatio)
            return std::nullopt;

        if (left.asCall().arguments[1] == right.asCall().arguments[1])
            return numeratorRatio;
        if (const auto denominatorRatio = denominatorProportionalFactor(
                left.asCall().arguments[1], right.asCall().arguments[1], variable,
                builtins, mathematics, angles)) {
            if (isZero(*denominatorRatio))
                return std::nullopt;
            return divide(builtins, mathematics, angles,
                *numeratorRatio, *denominatorRatio);
        }
    }

    FactorSplit lhs = splitConstantFactor(left, variable, builtins, mathematics, angles);
    FactorSplit rhs = splitConstantFactor(right, variable, builtins, mathematics, angles);
    if (isZero(rhs.constant))
        return std::nullopt;
    Expr constantRatio = divide(
        builtins, mathematics, angles, lhs.constant, rhs.constant);
    if (containsVariable(constantRatio, variable))
        return std::nullopt;

    if (lhs.dependent == rhs.dependent)
        return constantRatio;

    // 定数因子を一段剥がしたことで式形が変わった場合だけ再帰する。
    // 1/(1+(x/2)^2)/2 のようなnested constant divisionを正規化し、
    // exact polynomial denominator ratioへ到達させる。
    if (!isOne(lhs.constant) || !isOne(rhs.constant)) {
        if (const auto dependentRatio = proportionalFactor(
                lhs.dependent, rhs.dependent, variable,
                builtins, mathematics, angles)) {
            return multiply(builtins, mathematics, angles,
                {std::move(constantRatio), *dependentRatio});
        }
    }
    return std::nullopt;
}

// 大域的な相殺規則を追加せず，共通の定義域上で有理恒等式を証明する。
// 同一の不透明な呼出しは独立な形式的原子として扱う。算術的な恒等式だけを証明し，
// 対数・分岐・超越性の主張はしない。
class PrimitiveIdentityProof final {
public:
    explicit PrimitiveIdentityProof(const evaluation::BuiltinRegistry& builtins)
        : builtins_(builtins) {}

    [[nodiscard]] std::optional<Rational> factor(const Expr& target, const Expr& reference) {
        const auto lhs = parse(target);
        const auto rhs = parse(reference);
        if (!lhs || !rhs)
            return std::nullopt;
        const auto left = product(lhs->numerator, rhs->denominator);
        const auto right = product(rhs->numerator, lhs->denominator);
        if (!left || !right || right->isZero()
            || left->termCount() != right->termCount())
            return std::nullopt;
        std::optional<Rational> ratio;
        for (const PolynomialTerm& term : right->terms()) {
            const auto found = std::find_if(left->terms().begin(), left->terms().end(),
                [&](const PolynomialTerm& other) { return other.monomial == term.monomial; });
            if (found == left->terms().end())
                return std::nullopt;
            const Rational value = found->coefficient / term.coefficient;
            if (ratio && value != *ratio)
                return std::nullopt;
            ratio = value;
        }
        return ratio;
    }

    [[nodiscard]] std::optional<std::vector<Rational>> combination(
        const Expr& target, std::span<const Expr> references) {
        if (references.empty() || references.size() > 8)
            return std::nullopt;
        const auto rhs = parse(target);
        if (!rhs) return std::nullopt;
        std::vector<risch::TowerRationalFunction> columns;
        for (const auto& reference : references) {
            const auto value = parse(reference);
            if (!value) return std::nullopt;
            columns.push_back({value->numerator, value->denominator});
        }
        std::vector<expression::Symbol> variables;
        for (std::size_t i = 0; i < atoms_.size(); ++i)
            variables.push_back(symbols_.intern("__integral_atom" + std::to_string(i)));
        if (variables.empty()) return std::nullopt;
        risch::RischOptions options;
        options.maximumTowerDepth = 32;
        options.maximumHermiteDegree = 128;
        options.maximumBivariateCoefficients = 256;
        options.maximumIntermediateBits = 4096;
        options.maximumRdeMatrixEntries = 4096;
        options.maximumRdeSteps = 16384;
        options.maximumDifferentialOperations = 16384;
        risch::RationalTowerField field{std::move(variables), options};
        // これは形式的な算術の線形空間であり，微分単項式の証明ではない。
        // 有限の候補空間での失敗から，解がないとは証明できない。
        evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::IntegrationCandidate,
            references.size());
        const auto solved = field.solveConstantSpan(columns, {rhs->numerator, rhs->denominator});
        return solved ? std::optional{solved.value.value()} : std::nullopt;
    }

private:
    using Polynomial = MultivariateRationalPolynomial;
    struct Fraction final {
        Polynomial numerator;
        Polynomial denominator;
    };

    [[nodiscard]] static Polynomial constant(const Rational& value) {
        return Polynomial{{PolynomialTerm{Monomial{}, value}}};
    }

    [[nodiscard]] bool bounded(const Polynomial& value) const {
        if (value.termCount() > 256 || value.totalDegree() > 128)
            return false;
        for (const PolynomialTerm& term : value.terms())
            if (term.coefficient.numerator().bitLength() > 4096
                || term.coefficient.denominator().bitLength() > 4096)
                return false;
        return true;
    }

    [[nodiscard]] std::optional<Polynomial> product(
        const Polynomial& lhs, const Polynomial& rhs) {
        auto result = multiplyPolynomials(lhs, rhs, PolynomialConversionOptions{128, 256});
        if (!result || !bounded(*result))
            return std::nullopt;
        return result;
    }

    [[nodiscard]] std::optional<Fraction> combine(
        const Fraction& lhs, const Fraction& rhs, bool addition, bool subtract = false) {
        auto denominator = product(lhs.denominator, rhs.denominator);
        if (!denominator)
            return std::nullopt;
        if (!addition) {
            auto numerator = product(lhs.numerator, rhs.numerator);
            if (!numerator)
                return std::nullopt;
            return Fraction{std::move(*numerator), std::move(*denominator)};
        }
        const auto left = product(lhs.numerator, rhs.denominator);
        const auto right = product(rhs.numerator, lhs.denominator);
        if (!left || !right)
            return std::nullopt;
        Polynomial numerator = subtract ? subtractPolynomials(*left, *right)
            : addPolynomials(*left, *right);
        if (!bounded(numerator))
            return std::nullopt;
        return Fraction{std::move(numerator), std::move(*denominator)};
    }

    [[nodiscard]] bool exactAtom(const Expr& expression) {
        if (++nodes_ > 512 || expression.isDecimalApproximation()
            || expression.isComplexDecimalApproximation()
            || expression.isList() || expression.isArray())
            return false;
        if (expression.isCall())
            for (const Expr& argument : expression.asCall().arguments)
                if (!exactAtom(argument))
                    return false;
        return true;
    }

    [[nodiscard]] std::optional<Fraction> parse(const Expr& expression) {
        if (++nodes_ > 512)
            return std::nullopt;
        if (const auto value = expression::exact::realRational(expression))
            return Fraction{constant(*value), constant(Rational{BigInt{1}})};
        if (expression.isCall()) {
            const auto& arguments = expression.asCall().arguments;
            const bool addition = isHead(expression, builtins_, BuiltinId::Add);
            const bool multiplication = isHead(expression, builtins_, BuiltinId::Multiply);
            if (addition || multiplication) {
                Fraction result{constant(Rational{BigInt{multiplication ? 1 : 0}}),
                    constant(Rational{BigInt{1}})};
                for (const Expr& argument : arguments) {
                    const auto term = parse(argument);
                    if (!term)
                        return std::nullopt;
                    auto next = combine(result, *term, addition);
                    if (!next)
                        return std::nullopt;
                    result = std::move(*next);
                }
                return result;
            }
            if ((isHead(expression, builtins_, BuiltinId::Subtract)
                    || isHead(expression, builtins_, BuiltinId::Divide))
                && arguments.size() == 2) {
                auto lhs = parse(arguments[0]);
                auto rhs = parse(arguments[1]);
                if (!lhs || !rhs)
                    return std::nullopt;
                if (isHead(expression, builtins_, BuiltinId::Subtract))
                    return combine(*lhs, *rhs, true, true);
                if (rhs->numerator.isZero())
                    return std::nullopt;
                std::swap(rhs->numerator, rhs->denominator);
                return combine(*lhs, *rhs, false);
            }
            if (isHead(expression, builtins_, BuiltinId::Negate) && arguments.size() == 1) {
                auto result = parse(arguments[0]);
                if (result)
                    result->numerator = negatePolynomial(result->numerator);
                return result;
            }
            if (isHead(expression, builtins_, BuiltinId::Power) && arguments.size() == 2) {
                const auto exponent = expression::exact::realRational(arguments[1]);
                if (exponent && exponent->isInteger()) {
                    const auto magnitude = numeric::tryToUint64(exponent->numerator().abs());
                    auto base = parse(arguments[0]);
                    if (!magnitude || *magnitude > 64 || !base)
                        return std::nullopt;
                    if (exponent->numerator().isNegative()) {
                        if (base->numerator.isZero())
                            return std::nullopt;
                        std::swap(base->numerator, base->denominator);
                    }
                    Fraction result{constant(Rational{BigInt{1}}), constant(Rational{BigInt{1}})};
                    for (std::uint64_t n = *magnitude; n != 0; n >>= 1U) {
                        if ((n & 1U) != 0) {
                            auto next = combine(result, *base, false);
                            if (!next)
                                return std::nullopt;
                            result = std::move(*next);
                        }
                        if (n > 1) {
                            auto next = combine(*base, *base, false);
                            if (!next)
                                return std::nullopt;
                            base = std::move(next);
                        }
                    }
                    return result;
                }
            }
        }
        if (!exactAtom(expression))
            return std::nullopt;
        auto found = std::find(atoms_.begin(), atoms_.end(), expression);
        if (found == atoms_.end()) {
            if (atoms_.size() >= 32)
                return std::nullopt;
            atoms_.push_back(expression);
            found = atoms_.end() - 1;
        }
        const auto index = static_cast<std::size_t>(found - atoms_.begin());
        const auto symbol = symbols_.intern("__integral_atom" + std::to_string(index));
        return Fraction{Polynomial{{PolynomialTerm{
            Monomial{{MonomialFactor{symbol, 1}}}, Rational{BigInt{1}}}}},
            constant(Rational{BigInt{1}})};
    }

    const evaluation::BuiltinRegistry& builtins_;
    symbols::SymbolTable symbols_;
    std::vector<Expr> atoms_;
    std::size_t nodes_ = 0;
};

[[nodiscard]] std::optional<Expr> verifiedScaledPrimitive(
    const Expr& integrand,
    Expr candidate,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    try {
        candidate = simplify(std::move(candidate), builtins, mathematics, angles);
        Expr derivative = differentiateExpression(candidate, variable, builtins, mathematics, angles);
        auto ratio = proportionalFactor(
            integrand, derivative, variable, builtins, mathematics, angles);
        if (!ratio && isHead(candidate, builtins, BuiltinId::Exp)) {
            evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::IntegrationCandidate);
            if (const auto exactRatio = PrimitiveIdentityProof{builtins}.factor(integrand, derivative))
                ratio = rational(*exactRatio);
        }
        if (!ratio)
            return std::nullopt;

        // derivativeとintegrandの比例関係は structural factor / exact polynomial ratio で
        // 既に証明済み。domain-safe Simplifierが x/x を消さない場合でも、この証明は有効。
        return multiply(builtins, mathematics, angles, {*ratio, std::move(candidate)});
    } catch(const error::CalcError& failure) {
        // 試行した原始函数が未定義でも，元の被積分函数が未定義とは限らない。
        // 例えば零の部分式へのテンプレート代入が該当する。
        // 資源制限やその他のエラーは通常どおり扱う。
        if(failure.type()==error::CalcErrorType::Domain)return std::nullopt;
        throw;
    }
}

[[nodiscard]] Expr pi(
    const mathematics::MathRegistry& mathematics) {
    const auto* definition = mathematics.findConstant(mathematics::ConstantId::Pi);
    return definition ? Expr{definition->symbol} : integer(0);
}

[[nodiscard]] std::optional<Expr> integrateGenericSymbolicPowerRule(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    if (!isHead(expression, builtins, BuiltinId::Power)
        || expression.asCall().arguments.size() != 2)
        return std::nullopt;

    const auto& arguments = expression.asCall().arguments;
    if (containsVariable(arguments[1], variable)
        || expression::exact::realRational(arguments[1]))
        return std::nullopt;

    Expr baseDerivative = simplify(
        differentiateExpression(arguments[0], variable, builtins, mathematics, angles),
        builtins, mathematics, angles);
    if (containsVariable(baseDerivative, variable)
        || !provablyNonZero(baseDerivative, builtins, mathematics))
        return std::nullopt;

    // Generic parameter rule。明示的なexponent=-1は上のexact ruleでlogへ送る。
    // 記号parameterが後に-1へ特殊化される点はこのgeneric代表式の例外であり，
    // integrate[x^-1,x]自体は別規則を持つ。
    Expr nextExponent = simplify(
        add(builtins, mathematics, angles, {arguments[1], integer(1)}),
        builtins, mathematics, angles);
    Expr denominator = multiply(
        builtins, mathematics, angles, {std::move(baseDerivative), nextExponent});
    return divide(
        builtins, mathematics, angles,
        power(builtins, mathematics, angles, arguments[0], std::move(nextExponent)),
        std::move(denominator));
}

[[nodiscard]] Expr inverseAngleScale(
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    switch (angles.defaultUnit()) {
    case mathematics::AngleUnit::Radian:
        return integer(1);
    case mathematics::AngleUnit::Degree:
        return divide(builtins, mathematics, angles, integer(180), pi(mathematics));
    case mathematics::AngleUnit::Gradian:
        return divide(builtins, mathematics, angles, integer(200), pi(mathematics));
    }
    return integer(1);
}

[[nodiscard]] std::vector<Expr> primitiveTemplates(
    const Expr& u,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    std::vector<Expr> candidates;
    candidates.reserve(48);

    const auto unary = [&](BuiltinId id) {
        return call(builtins, id, {u});
    };
    const Expr one = integer(1);
    const Expr two = integer(2);

    candidates.push_back(unary(BuiltinId::Log));
    candidates.push_back(unary(BuiltinId::Exp));
    candidates.push_back(unary(BuiltinId::Sin));
    candidates.push_back(unary(BuiltinId::Cos));
    candidates.push_back(unary(BuiltinId::Tan));
    candidates.push_back(unary(BuiltinId::Cot));
    candidates.push_back(unary(BuiltinId::Sinh));
    candidates.push_back(unary(BuiltinId::Cosh));
    candidates.push_back(unary(BuiltinId::Tanh));
    candidates.push_back(unary(BuiltinId::Coth));
    candidates.push_back(unary(BuiltinId::Sec));
    candidates.push_back(unary(BuiltinId::Csc));
    candidates.push_back(unary(BuiltinId::Sech));
    candidates.push_back(unary(BuiltinId::Csch));
    candidates.push_back(unary(BuiltinId::Sqrt));
    candidates.push_back(unary(BuiltinId::Cbrt));
    candidates.push_back(unary(BuiltinId::Log1p));
    candidates.push_back(unary(BuiltinId::Expm1));
    candidates.push_back(unary(BuiltinId::Erf));
    candidates.push_back(unary(BuiltinId::Erfc));
    candidates.push_back(unary(BuiltinId::ExponentialIntegralEi));
    candidates.push_back(unary(BuiltinId::SineIntegralSi));
    candidates.push_back(unary(BuiltinId::CosineIntegralCi));
    candidates.push_back(unary(BuiltinId::LogarithmicIntegralLi));
    // D[Gamma]=Gamma Digamma, D[LogGamma]=Digamma, D[Digamma]=Trigamma。
    // reverse-chain候補へ共有して積分側でも既存の微分知識を再利用する。
    candidates.push_back(unary(BuiltinId::Gamma));
    candidates.push_back(unary(BuiltinId::LogGamma));
    candidates.push_back(unary(BuiltinId::Digamma));
    candidates.push_back(call(builtins, BuiltinId::Polylog, {integer(2), u}));
    // Li_2(-u) は log(1+u)/u 系の逆chainを一括で拾う。
    // 個別に log[1+x]/x, log[1+x^2]/x を表登録せず、Dで比例係数を決める。
    candidates.push_back(negate(builtins, mathematics, angles,
        call(builtins, BuiltinId::Polylog, {
            integer(2), negate(builtins, mathematics, angles, u)})));
    candidates.push_back(unary(BuiltinId::Asin));
    candidates.push_back(unary(BuiltinId::Acos));
    candidates.push_back(unary(BuiltinId::Atan));
    candidates.push_back(unary(BuiltinId::Asinh));
    candidates.push_back(unary(BuiltinId::Acosh));
    candidates.push_back(unary(BuiltinId::Atanh));

    // sec/cscの標準原始函数。branchを含むため必ずDで検証してから採用する。
    candidates.push_back(call(builtins, BuiltinId::Log, {
        add(builtins, mathematics, angles,
            {unary(BuiltinId::Sec), unary(BuiltinId::Tan)})}));
    candidates.push_back(negate(builtins, mathematics, angles,
        call(builtins, BuiltinId::Log, {
            add(builtins, mathematics, angles,
                {unary(BuiltinId::Csc), unary(BuiltinId::Cot)})})));

    // erf/erfcの原始函数（u自身を変数とした標準形）。合成時は比例係数をDから決める。
    const Expr sqrtPi = call(builtins, BuiltinId::Sqrt, {pi(mathematics)});
    const Expr gaussian = call(builtins, BuiltinId::Exp, {
        negate(builtins, mathematics, angles,
            power(builtins, mathematics, angles, u, two))});
    candidates.push_back(add(builtins, mathematics, angles, {
        multiply(builtins, mathematics, angles, {u, unary(BuiltinId::Erf)}),
        divide(builtins, mathematics, angles, gaussian, sqrtPi)}));
    candidates.push_back(subtract(builtins, mathematics, angles,
        multiply(builtins, mathematics, angles, {u, unary(BuiltinId::Erfc)}),
        divide(builtins, mathematics, angles, gaussian, sqrtPi)));

    // log(u)の原始函数。u'が定数の場合に比例検出で採用される。
    candidates.push_back(subtract(builtins, mathematics, angles,
        multiply(builtins, mathematics, angles, {u, unary(BuiltinId::Log)}), u));

    // 対数微分の基本Knowledge。候補をDで厳密検証してから採用するため、
    // branchを無視したglobal rewriteにはせず、局所primitiveとしてだけ使う。
    const Expr logU = unary(BuiltinId::Log);
    candidates.push_back(power(builtins, mathematics, angles, logU, two));
    candidates.push_back(call(builtins, BuiltinId::Log, {logU}));

    // log(1+u) の標準原始函数。
    Expr onePlusU = add(builtins, mathematics, angles, {one, u});
    candidates.push_back(subtract(builtins, mathematics, angles,
        multiply(builtins, mathematics, angles,
            {onePlusU, call(builtins, BuiltinId::Log, {onePlusU})}), u));

    // sqrt/cbrt/expm1 の標準原始函数。u'が定数または全体がchain-rule形ならD検証で採用する。
    candidates.push_back(multiply(builtins, mathematics, angles, {
        rational(Rational{BigInt{2}, BigInt{3}}), u, unary(BuiltinId::Sqrt)}));
    candidates.push_back(multiply(builtins, mathematics, angles, {
        rational(Rational{BigInt{3}, BigInt{4}}), u, unary(BuiltinId::Cbrt)}));
    candidates.push_back(subtract(builtins, mathematics, angles, unary(BuiltinId::Exp), u));

    // 逆三角函数の原始函数。出力角度単位のscaleを明示してRadian以外でも成立させる。
    const Expr angleScale = inverseAngleScale(builtins, mathematics, angles);
    const Expr uSquared = power(builtins, mathematics, angles, u, two);
    const Expr sqrtOneMinusSquare = call(builtins, BuiltinId::Sqrt, {
        subtract(builtins, mathematics, angles, one, uSquared)});
    candidates.push_back(add(builtins, mathematics, angles, {
        multiply(builtins, mathematics, angles, {u, unary(BuiltinId::Asin)}),
        multiply(builtins, mathematics, angles, {angleScale, sqrtOneMinusSquare})}));
    candidates.push_back(subtract(builtins, mathematics, angles,
        multiply(builtins, mathematics, angles, {u, unary(BuiltinId::Acos)}),
        multiply(builtins, mathematics, angles, {angleScale, sqrtOneMinusSquare})));
    candidates.push_back(subtract(builtins, mathematics, angles,
        multiply(builtins, mathematics, angles, {u, unary(BuiltinId::Atan)}),
        multiply(builtins, mathematics, angles, {
            divide(builtins, mathematics, angles, angleScale, two),
            call(builtins, BuiltinId::Log, {
                add(builtins, mathematics, angles, {one, uSquared})})})));

    // 逆双曲線函数。
    candidates.push_back(subtract(builtins, mathematics, angles,
        multiply(builtins, mathematics, angles, {u, unary(BuiltinId::Asinh)}),
        call(builtins, BuiltinId::Sqrt, {
            add(builtins, mathematics, angles, {uSquared, one})})));
    candidates.push_back(add(builtins, mathematics, angles, {
        multiply(builtins, mathematics, angles, {u, unary(BuiltinId::Atanh)}),
        multiply(builtins, mathematics, angles, {
            rational(Rational{BigInt{1}, BigInt{2}}),
            call(builtins, BuiltinId::Log, {
                subtract(builtins, mathematics, angles, one, uSquared)})})}));

    // 積のreverse chain用。係数はD側から求めるので1/2等をここでhard-codeしない。
    candidates.push_back(power(builtins, mathematics, angles, unary(BuiltinId::Sin), two));
    candidates.push_back(power(builtins, mathematics, angles, unary(BuiltinId::Cos), two));
    candidates.push_back(power(builtins, mathematics, angles, unary(BuiltinId::Sinh), two));
    candidates.push_back(power(builtins, mathematics, angles, unary(BuiltinId::Cosh), two));

    evaluation::consumeEvaluationBudget(
        evaluation::EvaluationResource::IntegrationCandidate,
        candidates.size());
    return candidates;
}

[[nodiscard]] std::vector<Expr> dependentSubexpressions(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins) {
    std::vector<Expr> result;
    std::vector<Expr> pending{expression};
    while (!pending.empty() && result.size() < maximumSubstitutionCandidates) {
        Expr current = std::move(pending.back());
        pending.pop_back();
        if (!containsVariable(current, variable))
            continue;

        const auto duplicate = std::find(result.begin(), result.end(), current);
        if (duplicate == result.end()) {
            evaluation::consumeEvaluationBudget(
                evaluation::EvaluationResource::IntegrationCandidate);
            result.push_back(current);
        }

        if (current.isCall()) {
            for (const Expr& argument : current.asCall().arguments)
                pending.push_back(argument);
        }
    }

    // x^4 の内部ASTには x^2 が存在しないため、u=x^2 で一発の
    // x/(1+x^4), x/sqrt[1-x^4] を従来のsubexpression探索だけでは見落としていた。
    // 変数の正整数冪が現れた場合、その真の約数冪も少数だけsubstitution候補へ加える。
    const std::vector<Expr> snapshot = result;
    for (const Expr& candidate : snapshot) {
        if (result.size() >= maximumSubstitutionCandidates
            || !isHead(candidate, builtins, BuiltinId::Power)
            || candidate.asCall().arguments.size() != 2)
            continue;

        const auto& arguments = candidate.asCall().arguments;
        if (!arguments[0].isSymbol()
            || !arguments[0].asSymbol().sameIdentity(variable))
            continue;
        const auto exponent = expression::exact::realRational(arguments[1]);
        if (!exponent || !exponent->isInteger() || exponent->numerator().isNegative())
            continue;
        const auto magnitude = numeric::tryToUint64(exponent->numerator());
        if (!magnitude || *magnitude < 4 || *magnitude > 4096)
            continue;

        for (std::uint64_t divisor = 2;
             divisor * divisor <= *magnitude && result.size() < maximumSubstitutionCandidates;
             ++divisor) {
            if ((*magnitude % divisor) != 0)
                continue;
            const auto appendPower = [&](std::uint64_t powerValue) {
                Expr generated = Expr::call(builtins.symbol(BuiltinId::Power), {
                    Expr{variable}, integer(static_cast<std::int64_t>(powerValue))});
                if (std::find(result.begin(), result.end(), generated) == result.end())
                    result.push_back(std::move(generated));
            };
            appendPower(divisor);
            if (divisor * divisor != *magnitude)
                appendPower(*magnitude / divisor);
        }
    }

    const Expr variableExpr{variable};
    if (std::find(result.begin(), result.end(), variableExpr) == result.end())
        result.push_back(variableExpr);
    return result;
}

[[nodiscard]] std::optional<Expr> tryPrimitiveLinearCombination(
    const Expr& integrand, const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics, const mathematics::AngleSemantics& angles) {
    if (!containsHead(integrand, builtins, BuiltinId::Sqrt)
        || !containsHead(integrand, builtins, BuiltinId::Log)) return std::nullopt;
    const auto nodes = dependentSubexpressions(integrand, variable, builtins);
    std::vector<Expr> roots;
    for (const auto& node : nodes) {
        if (isHead(node, builtins, BuiltinId::Sqrt) && node.asCall().arguments.size() == 1
            && containsHead(node.asCall().arguments[0], builtins, BuiltinId::Log))
            roots.push_back(node);
    }
    if (roots.empty() || roots.size() > 2) return std::nullopt;
    std::vector<Expr> candidates = roots;
    // 入力の分母因子から対数の引数を候補にする。簡約器へ分岐の書換えや平方根の符号変更の規則は追加
    // しない。
    const auto appendLog = [&](const Expr& value) {
        if (!containsVariable(value, variable) || candidates.size() >= 8) return;
        const auto candidate = call(builtins, BuiltinId::Log, {value});
        if (std::find(candidates.begin(), candidates.end(), candidate) == candidates.end())
            candidates.push_back(candidate);
    };
    const auto denominator = [&](auto&& self, const Expr& value) -> void {
        if (isHead(value, builtins, BuiltinId::Multiply)) {
            for (const auto& arg : value.asCall().arguments) self(self, arg);
            return;
        }
        if (isHead(value, builtins, BuiltinId::Divide) && value.asCall().arguments.size() == 2) {
            self(self, value.asCall().arguments[0]);
            self(self, value.asCall().arguments[1]);
            return;
        }
        if (isHead(value, builtins, BuiltinId::Power)
            && value.asCall().arguments.size() == 2) {
            self(self, value.asCall().arguments[0]); return;
        }
        if (std::find(roots.begin(), roots.end(), value) == roots.end()) appendLog(value);
    };
    for (const auto& node : nodes) {
        if (isHead(node, builtins, BuiltinId::Divide) && node.asCall().arguments.size() == 2)
            denominator(denominator, node.asCall().arguments[1]);
        if (isHead(node, builtins, BuiltinId::Power) && node.asCall().arguments.size() == 2) {
            const auto exponent = expression::exact::realRational(node.asCall().arguments[1]);
            if (exponent && exponent->numerator().isNegative()) denominator(denominator, node.asCall().arguments[0]);
        }
    }
    if (candidates.size() <= roots.size()) return std::nullopt;
    try {
        std::vector<Expr> derivatives;
        for (const auto& candidate : candidates)
            derivatives.push_back(differentiateExpression(candidate, variable, builtins, mathematics, angles));
        const auto coefficients = PrimitiveIdentityProof{builtins}.combination(integrand, derivatives);
        if (!coefficients) return std::nullopt;
        std::vector<Expr> terms;
        for (std::size_t i = 0; i < candidates.size(); ++i)
            if (!(*coefficients)[i].isZero())
                terms.push_back(multiply(builtins, mathematics, angles,
                    {rational((*coefficients)[i]), candidates[i]}));
        auto primitive = add(builtins, mathematics, angles, std::move(terms));
        const auto derivative = differentiateExpression(primitive, variable, builtins, mathematics, angles);
        const auto checked = PrimitiveIdentityProof{builtins}.factor(integrand, derivative);
        if (!checked || *checked != Rational{BigInt{1}}) return std::nullopt;
        return primitive;
    } catch (const error::CalcError& failure) {
        if (failure.type() == error::CalcErrorType::Domain) return std::nullopt;
        throw;
    }
}

[[nodiscard]] std::optional<Expr> tryReverseChainRule(
    const Expr& integrand,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    for (const Expr& u : dependentSubexpressions(integrand, variable, builtins)) {
        // まずsubexpression自身を原始函数候補としてDで検証する。
        // Gamma*DigammaやBetaのlogarithmic derivativeなど，既にDが知る函数族を
        // integrate側へ個別に二重登録せず再利用できる。
        if (auto result = verifiedScaledPrimitive(
                integrand, u, variable, builtins, mathematics, angles))
            return result;

        for (Expr candidate : primitiveTemplates(u, builtins, mathematics, angles)) {
            if (auto result = verifiedScaledPrimitive(
                    integrand, std::move(candidate), variable,
                    builtins, mathematics, angles))
                return result;
        }
    }
    return std::nullopt;
}

[[nodiscard]] std::optional<Expr> trySpecialFunctionShiftPrimitive(
    const Expr& integrand,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    // 微分側に既にあるparameter-shift公式を逆向きに使う。
    // candidateは必ずDで元のintegrandとの比例関係をexact検証してから採用する。
    for (const Expr& node : dependentSubexpressions(integrand, variable, builtins)) {
        if (!node.isCall())
            continue;
        const auto* definition = builtins.find(node.asCall().head);
        if (!definition)
            continue;
        const auto& a = node.asCall().arguments;
        std::optional<Expr> candidate;

        switch (definition->id) {
        case BuiltinId::Polylog:
            if (a.size() == 2 && !containsVariable(a[0], variable)) {
                Expr nextOrder = simplify(
                    add(builtins, mathematics, angles, {a[0], integer(1)}),
                    builtins, mathematics, angles);
                Expr primitive = call(builtins, BuiltinId::Polylog, {
                    std::move(nextOrder), a[1]});

                // D側はz=0のremovable singularityをifで埋めるが，元integrandが
                // Li_s(z) z'/z と明示している場合はそのpunctured-domain公式を直接照合する。
                Expr dz = simplify(
                    differentiateExpression(a[1], variable, builtins, mathematics, angles),
                    builtins, mathematics, angles);
                Expr kernel = multiply(builtins, mathematics, angles, {
                    node, divide(builtins, mathematics, angles, std::move(dz), a[1])});
                if (const auto ratio = proportionalFactor(
                        integrand, kernel, variable, builtins, mathematics, angles))
                    return multiply(builtins, mathematics, angles, {*ratio, std::move(primitive)});
                candidate = std::move(primitive);
            }
            break;

        case BuiltinId::Hypergeometric1F1:
            if (a.size() == 3
                && !containsVariable(a[0], variable)
                && !containsVariable(a[1], variable)) {
                Expr previousA = simplify(
                    subtract(builtins, mathematics, angles, a[0], integer(1)),
                    builtins, mathematics, angles);
                Expr previousB = simplify(
                    subtract(builtins, mathematics, angles, a[1], integer(1)),
                    builtins, mathematics, angles);
                // M(a-1,b-1,z)がparameter poleへ落ちる場合は使わない。
                if (provablyNonZero(previousA, builtins, mathematics)
                    && provablyNonZero(previousB, builtins, mathematics)) {
                    candidate = call(builtins, BuiltinId::Hypergeometric1F1, {
                        std::move(previousA), std::move(previousB), a[2]});
                }
            }
            break;

        case BuiltinId::Hypergeometric2F1:
            if (a.size() == 4
                && !containsVariable(a[0], variable)
                && !containsVariable(a[1], variable)
                && !containsVariable(a[2], variable)) {
                Expr previousA = simplify(
                    subtract(builtins, mathematics, angles, a[0], integer(1)),
                    builtins, mathematics, angles);
                Expr previousB = simplify(
                    subtract(builtins, mathematics, angles, a[1], integer(1)),
                    builtins, mathematics, angles);
                Expr previousC = simplify(
                    subtract(builtins, mathematics, angles, a[2], integer(1)),
                    builtins, mathematics, angles);
                if (provablyNonZero(previousA, builtins, mathematics)
                    && provablyNonZero(previousB, builtins, mathematics)
                    && provablyNonZero(previousC, builtins, mathematics)) {
                    candidate = call(builtins, BuiltinId::Hypergeometric2F1, {
                        std::move(previousA), std::move(previousB),
                        std::move(previousC), a[3]});
                }
            }
            break;

        case BuiltinId::IncompleteBeta:
            if (a.size() == 3
                && !containsVariable(a[0], variable)
                && !containsVariable(a[1], variable)) {
                Expr parameterSum = simplify(
                    add(builtins, mathematics, angles, {a[0], a[1]}),
                    builtins, mathematics, angles);
                if (provablyNonZero(parameterSum, builtins, mathematics)) {
                    Expr shiftedA = simplify(
                        add(builtins, mathematics, angles, {a[0], integer(1)}),
                        builtins, mathematics, angles);
                    Expr correction = multiply(builtins, mathematics, angles, {
                        divide(builtins, mathematics, angles, a[0], parameterSum),
                        call(builtins, BuiltinId::IncompleteBeta, {
                            std::move(shiftedA), a[1], a[2]})});
                    candidate = subtract(builtins, mathematics, angles,
                        multiply(builtins, mathematics, angles, {a[2], node}),
                        std::move(correction));
                }
            }
            break;

        case BuiltinId::LambertW:
            if (a.size() == 1 || (a.size() == 2 && !containsVariable(a[0], variable))) {
                // d(W+W^2/2) = W(z) z'/z。branch indexを含むW_kでも同じ。
                candidate = add(builtins, mathematics, angles, {
                    node,
                    divide(builtins, mathematics, angles,
                        power(builtins, mathematics, angles, node, integer(2)), integer(2))});
            }
            break;

        default:
            break;
        }

        if (candidate) {
            if (auto result = verifiedScaledPrimitive(
                    integrand, std::move(*candidate), variable,
                    builtins, mathematics, angles))
                return result;
        }
    }
    return std::nullopt;
}

[[nodiscard]] std::optional<Expr> integrateIncompleteBetaAffine(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    if (!isHead(expression, builtins, BuiltinId::IncompleteBeta)
        || expression.asCall().arguments.size() != 3)
        return std::nullopt;
    const auto& a = expression.asCall().arguments;
    if (containsVariable(a[0], variable) || containsVariable(a[1], variable))
        return std::nullopt;

    Expr du = simplify(
        differentiateExpression(a[2], variable, builtins, mathematics, angles),
        builtins, mathematics, angles);
    if (containsVariable(du, variable) || !provablyNonZero(du, builtins, mathematics))
        return std::nullopt;

    Expr parameterSum = simplify(
        add(builtins, mathematics, angles, {a[0], a[1]}),
        builtins, mathematics, angles);
    if (!provablyNonZero(parameterSum, builtins, mathematics))
        return std::nullopt;

    // ∫ I_u(a,b) du = u I_u(a,b) - a/(a+b) I_u(a+1,b)。
    // 現在のibetaはregularized incomplete betaなのでこの係数を使う。
    Expr shiftedA = simplify(
        add(builtins, mathematics, angles, {a[0], integer(1)}),
        builtins, mathematics, angles);
    Expr correction = multiply(builtins, mathematics, angles, {
        divide(builtins, mathematics, angles, a[0], parameterSum),
        call(builtins, BuiltinId::IncompleteBeta, {
            std::move(shiftedA), a[1], a[2]})});
    Expr primitive = subtract(builtins, mathematics, angles,
        multiply(builtins, mathematics, angles, {a[2], expression}),
        std::move(correction));
    return divide(builtins, mathematics, angles, std::move(primitive), std::move(du));
}

[[nodiscard]] std::optional<Expr> integrateLambertWLogDerivative(
    const Expr& integrand,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    for (const Expr& node : dependentSubexpressions(integrand, variable, builtins)) {
        if (!isHead(node, builtins, BuiltinId::LambertW))
            continue;
        const auto& a = node.asCall().arguments;
        if ((a.size() != 1 && a.size() != 2)
            || (a.size() == 2 && containsVariable(a[0], variable)))
            continue;
        const Expr& z = a.back();
        Expr dz = simplify(
            differentiateExpression(z, variable, builtins, mathematics, angles),
            builtins, mathematics, angles);
        if (containsVariable(dz, variable) && isZero(dz))
            continue;
        Expr kernel = multiply(builtins, mathematics, angles, {
            node, divide(builtins, mathematics, angles, dz, z)});
        const auto ratio = proportionalFactor(
            integrand, kernel, variable, builtins, mathematics, angles);
        if (!ratio)
            continue;

        Expr primitive = add(builtins, mathematics, angles, {
            node,
            divide(builtins, mathematics, angles,
                power(builtins, mathematics, angles, node, integer(2)), integer(2))});
        return multiply(builtins, mathematics, angles, {*ratio, std::move(primitive)});
    }
    return std::nullopt;
}

[[nodiscard]] std::optional<Expr> integratePolynomial(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    auto polynomial = toExpressionPolynomial(
        expression, variable, builtins, mathematics, angles,
        PolynomialConversionOptions{256, 1024});
    if (!polynomial)
        return std::nullopt;

    std::vector<Expr> terms;
    const auto coefficients = polynomial->coefficients();
    terms.reserve(coefficients.size());
    for (std::size_t exponent = 0; exponent < coefficients.size(); ++exponent) {
        if (isZero(coefficients[exponent]))
            continue;
        const std::size_t resultExponent = exponent + 1;
        Expr variableTerm{variable};
        if (resultExponent != 1)
            variableTerm = power(builtins, mathematics, angles,
                std::move(variableTerm), rational(Rational{BigInt{static_cast<std::int64_t>(resultExponent)}}));
        Expr coefficient = divide(builtins, mathematics, angles,
            coefficients[exponent],
            rational(Rational{BigInt{static_cast<std::int64_t>(resultExponent)}}));
        terms.push_back(multiply(
            builtins, mathematics, angles,
            {std::move(coefficient), std::move(variableTerm)}));
    }
    if (terms.empty())
        return integer(0);
    return add(builtins, mathematics, angles, std::move(terms));
}

[[nodiscard]] std::optional<Expr> integrateHighDegreePolynomialTimesExponential(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    if (!isHead(expression, builtins, BuiltinId::Multiply))
        return std::nullopt;

    const Expr* exponential = nullptr;
    std::vector<Expr> polynomialFactors;
    for (const Expr& factor : expression.asCall().arguments) {
        if (isHead(factor, builtins, BuiltinId::Exp)
            && factor.asCall().arguments.size() == 1
            && containsVariable(factor.asCall().arguments[0], variable)) {
            if (exponential)
                return std::nullopt;
            exponential = &factor;
        }
        else
            polynomialFactors.push_back(factor);
    }
    if (!exponential || polynomialFactors.empty())
        return std::nullopt;

    Expr polynomialExpression = polynomialFactors.size() == 1
        ? polynomialFactors.front()
        : call(builtins, BuiltinId::Multiply, std::move(polynomialFactors));
    const auto polynomial = toRationalPolynomial(
        polynomialExpression, variable, builtins, PolynomialConversionOptions{4096, 4096});
    if (!polynomial || polynomial->degree() < 8)
        return std::nullopt;
    evaluation::consumeEvaluationBudget(
        evaluation::EvaluationResource::IntegrationCandidate, polynomial->degree() + 1);

    const auto exponent = toRationalPolynomial(
        exponential->asCall().arguments[0], variable, builtins,
        PolynomialConversionOptions{2, 16});
    if (!exponent || exponent->degree() != 1)
        return std::nullopt;
    const Rational rate = exponent->coefficient(1);
    if (rate.isZero())
        return std::nullopt;

    std::vector<Rational> primitive(polynomial->degree() + 1, Rational{BigInt{0}});
    Rational next{BigInt{0}};
    for (std::size_t index = polynomial->degree() + 1; index-- > 0;) {
        const Rational derivativeContribution = index < polynomial->degree()
            ? Rational{BigInt::fromUnsigned(index + 1)} * next
            : Rational{BigInt{0}};
        primitive[index] = (polynomial->coefficient(index) - derivativeContribution) / rate;
        next = primitive[index];
    }

    std::vector<Expr> terms;
    terms.reserve(primitive.size());
    for (std::size_t exponentIndex = 0; exponentIndex < primitive.size(); ++exponentIndex) {
        if (primitive[exponentIndex].isZero())
            continue;
        std::vector<Expr> factors{Expr{Number{primitive[exponentIndex]}}};
        if (exponentIndex != 0) {
            factors.push_back(exponentIndex == 1
                ? Expr{variable}
                : power(builtins, mathematics, angles, Expr{variable},
                    integer(static_cast<std::int64_t>(exponentIndex))));
        }
        factors.push_back(*exponential);
        terms.push_back(multiply(builtins, mathematics, angles, std::move(factors)));
    }
    if (terms.empty())
        return integer(0);
    return add(builtins, mathematics, angles, std::move(terms));
}

[[nodiscard]] std::optional<Expr> integratePowerRule(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    if (!isHead(expression, builtins, BuiltinId::Power)
        || expression.asCall().arguments.size() != 2)
        return std::nullopt;

    const auto& a = expression.asCall().arguments;
    Expr exponentExpression = simplify(a[1], builtins, mathematics, angles);
    std::optional<Rational> exponent = expression::exact::realRational(exponentExpression);
    if (!exponent && isHead(exponentExpression, builtins, BuiltinId::Negate)
        && exponentExpression.asCall().arguments.size() == 1) {
        if (const auto positive = expression::exact::realRational(exponentExpression.asCall().arguments[0]))
            exponent = -*positive;
    }
    if (!exponent || containsVariable(a[1], variable))
        return std::nullopt;

    Expr baseDerivative = differentiateExpression(a[0], variable, builtins, mathematics, angles);
    if (containsVariable(baseDerivative, variable)
        || !provablyNonZero(baseDerivative, builtins, mathematics))
        return std::nullopt;

    if (*exponent == Rational{BigInt{-1}}) {
        Expr logArgument = a[0];
        if (const auto affine = toRationalPolynomial(
                a[0], variable, builtins, PolynomialConversionOptions{2, 16});
            affine && affine->degree() == 1)
            logArgument = polynomialToExpandedExpr(*affine, variable, builtins);
        return divide(builtins, mathematics, angles,
            call(builtins, BuiltinId::Log, {std::move(logArgument)}), baseDerivative);
    }

    const Rational next = *exponent + Rational{BigInt{1}};
    if (next.isZero())
        return std::nullopt;
    Expr denominator = multiply(
        builtins, mathematics, angles,
        {baseDerivative, rational(next)});
    return divide(builtins, mathematics, angles,
        power(builtins, mathematics, angles, a[0], rational(next)),
        std::move(denominator));
}

[[nodiscard]] Expr inverseAngleScale(
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles);

[[nodiscard]] Expr radiansPerInverseAngleUnit(
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    switch (angles.defaultUnit()) {
    case mathematics::AngleUnit::Radian:
        return integer(1);
    case mathematics::AngleUnit::Degree:
        return divide(builtins, mathematics, angles, pi(mathematics), integer(180));
    case mathematics::AngleUnit::Gradian:
        return divide(builtins, mathematics, angles, pi(mathematics), integer(200));
    }
    return integer(1);
}

[[nodiscard]] std::optional<std::array<Rational, 3>> exactQuadraticCoefficients(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins) {
    const auto polynomial = toRationalPolynomial(
        expression, variable, builtins, PolynomialConversionOptions{32, 128});
    if (!polynomial || polynomial->degree() != 2)
        return std::nullopt;
    return std::array<Rational, 3>{
        polynomial->coefficient(0), polynomial->coefficient(1), polynomial->coefficient(2)};
}

[[nodiscard]] Expr quadraticLinearNumerator(
    const std::array<Rational, 3>& coefficients,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    return add(builtins, mathematics, angles, {
        multiply(builtins, mathematics, angles, {
            rational(Rational{BigInt{2}} * coefficients[2]), Expr{variable}}),
        rational(coefficients[1])});
}

[[nodiscard]] std::optional<Expr> tryQuadraticReciprocal(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    Expr numerator = integer(1);
    std::optional<Expr> denominator;
    if (isHead(expression, builtins, BuiltinId::Divide)
        && expression.asCall().arguments.size() == 2
        && !containsVariable(expression.asCall().arguments[0], variable)) {
        numerator = expression.asCall().arguments[0];
        denominator = expression.asCall().arguments[1];
    }
    else if (isHead(expression, builtins, BuiltinId::Power)
        && expression.asCall().arguments.size() == 2
        && expression::exact::realRational(expression.asCall().arguments[1]) == Rational{BigInt{-1}}) {
        denominator = expression.asCall().arguments[0];
    }
    else {
        return std::nullopt;
    }

    const auto coefficients = exactQuadraticCoefficients(*denominator, variable, builtins);
    if (!coefficients || (*coefficients)[2].isZero())
        return std::nullopt;

    const Rational discriminant = (*coefficients)[1] * (*coefficients)[1]
        - Rational{BigInt{4}} * (*coefficients)[2] * (*coefficients)[0];
    Expr linear = quadraticLinearNumerator(
        *coefficients, variable, builtins, mathematics, angles);

    if (discriminant < Rational{BigInt{0}}) {
        Expr scale = call(builtins, BuiltinId::Sqrt, {rational(-discriminant)});
        Expr argument = divide(
            builtins, mathematics, angles, std::move(linear), scale);
        Expr coefficient = divide(builtins, mathematics, angles,
            multiply(builtins, mathematics, angles, {
                integer(2), radiansPerInverseAngleUnit(builtins, mathematics, angles)}),
            scale);
        return multiply(builtins, mathematics, angles, {
            std::move(numerator), std::move(coefficient),
            call(builtins, BuiltinId::Atan, {std::move(argument)})});
    }
    if (discriminant > Rational{BigInt{0}}) {
        Expr scale = call(builtins, BuiltinId::Sqrt, {rational(discriminant)});
        const bool reverse = (*coefficients)[2] < Rational{BigInt{0}};
        if (reverse)
            linear = negate(builtins, mathematics, angles, std::move(linear));
        Expr argument = divide(
            builtins, mathematics, angles, std::move(linear), scale);
        Expr coefficient = divide(builtins, mathematics, angles,
            reverse ? integer(2) : integer(-2), scale);
        return multiply(builtins, mathematics, angles, {
            std::move(numerator), std::move(coefficient),
            call(builtins, BuiltinId::Atanh, {std::move(argument)})});
    }

    Expr halfLinear = add(builtins, mathematics, angles, {
        multiply(builtins, mathematics, angles, {
            rational((*coefficients)[2]), Expr{variable}}),
        rational((*coefficients)[1] / Rational{BigInt{2}})});
    return divide(builtins, mathematics, angles,
        negate(builtins, mathematics, angles, std::move(numerator)),
        std::move(halfLinear));
}

[[nodiscard]] std::optional<Expr> tryPositiveQuarticBinomialReciprocal(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    Expr numerator = integer(1);
    const Expr* denominator = nullptr;
    if (isHead(expression, builtins, BuiltinId::Divide)
        && expression.asCall().arguments.size() == 2
        && !containsVariable(expression.asCall().arguments[0], variable)) {
        numerator = expression.asCall().arguments[0];
        denominator = &expression.asCall().arguments[1];
    }
    else if (isHead(expression, builtins, BuiltinId::Power)
        && expression.asCall().arguments.size() == 2
        && expression::exact::realRational(expression.asCall().arguments[1])
            == Rational{BigInt{-1}}) {
        denominator = &expression.asCall().arguments[0];
    }
    else {
        return std::nullopt;
    }

    const auto polynomial = toRationalPolynomial(
        *denominator, variable, builtins, PolynomialConversionOptions{4, 16});
    if (!polynomial || polynomial->degree() != 4
        || !polynomial->coefficient(1).isZero()
        || !polynomial->coefficient(2).isZero()
        || !polynomial->coefficient(3).isZero())
        return std::nullopt;

    const Rational constant = polynomial->coefficient(0);
    const Rational leading = polynomial->coefficient(4);
    if (!(constant > Rational{BigInt{0}})
        || !(leading > Rational{BigInt{0}}))
        return std::nullopt;

    // a+b*x^4 = a(1+u^4), u=(b/a)^(1/4)x と正の実scaleで標準化する。
    // 1/(1+u^4) はQ(sqrt(2))上の共役二次因子へ分け，2F1より平坦な
    // atan/log原始函数を構成する。これは正規化可能なfamily全体へのexact ruleである。
    Expr scale = call(builtins, BuiltinId::Sqrt, {
        call(builtins, BuiltinId::Sqrt, {rational(leading / constant)})});
    Expr u = multiply(builtins, mathematics, angles, {scale, Expr{variable}});
    Expr rootTwo = call(builtins, BuiltinId::Sqrt, {integer(2)});
    Expr rootTwoU = multiply(builtins, mathematics, angles, {rootTwo, u});
    Expr oneMinus = subtract(
        builtins, mathematics, angles, integer(1), rootTwoU);
    Expr onePlus = add(
        builtins, mathematics, angles, {integer(1), rootTwoU});
    Expr uSquared = power(builtins, mathematics, angles, u, integer(2));
    Expr quadraticMinus = add(builtins, mathematics, angles, {
        uSquared,
        negate(builtins, mathematics, angles, rootTwoU),
        integer(1)});
    Expr quadraticPlus = add(builtins, mathematics, angles, {
        uSquared, rootTwoU, integer(1)});

    const Expr radianScale = radiansPerInverseAngleUnit(
        builtins, mathematics, angles);
    Expr bracket = add(builtins, mathematics, angles, {
        multiply(builtins, mathematics, angles, {
            integer(-2), radianScale,
            call(builtins, BuiltinId::Atan, {std::move(oneMinus)})}),
        multiply(builtins, mathematics, angles, {
            integer(2), radianScale,
            call(builtins, BuiltinId::Atan, {std::move(onePlus)})}),
        negate(builtins, mathematics, angles,
            call(builtins, BuiltinId::Log, {std::move(quadraticMinus)})),
        call(builtins, BuiltinId::Log, {std::move(quadraticPlus)})});
    Expr normalization = multiply(builtins, mathematics, angles, {
        integer(4), rootTwo, rational(constant), scale});
    return divide(builtins, mathematics, angles,
        multiply(builtins, mathematics, angles, {
            std::move(numerator), std::move(bracket)}),
        std::move(normalization));
}

struct PolynomialDivision final {
    RationalPolynomial quotient;
    RationalPolynomial remainder;
};

[[nodiscard]] PolynomialDivision dividePolynomials(
    const RationalPolynomial& numerator,
    const RationalPolynomial& denominator) {
    std::vector<Rational> remainder = numerator.coefficients();
    std::vector<Rational> quotient(
        numerator.degree() >= denominator.degree()
            ? numerator.degree() - denominator.degree() + 1
            : 1,
        Rational{BigInt{0}});

    const auto trim = [](std::vector<Rational>& coefficients) {
        while (coefficients.size() > 1 && coefficients.back().isZero())
            coefficients.pop_back();
        if (coefficients.empty())
            coefficients.push_back(Rational{BigInt{0}});
    };
    trim(remainder);

    const Rational leading = denominator.coefficient(denominator.degree());
    while (!(remainder.size() == 1 && remainder[0].isZero())
        && remainder.size() - 1 >= denominator.degree()) {
        const std::size_t degree = remainder.size() - 1;
        const std::size_t shift = degree - denominator.degree();
        const Rational factor = remainder.back() / leading;
        quotient[shift] += factor;
        for (std::size_t i = 0; i <= denominator.degree(); ++i)
            remainder[i + shift] -= factor * denominator.coefficient(i);
        trim(remainder);
    }

    return PolynomialDivision{
        RationalPolynomial{std::move(quotient)},
        RationalPolynomial{std::move(remainder)}};
}


[[nodiscard]] RationalPolynomial multiplyPolynomials(
    const RationalPolynomial& lhs,
    const RationalPolynomial& rhs) {
    if (lhs.isZero() || rhs.isZero())
        return RationalPolynomial{};
    std::vector<Rational> coefficients(
        lhs.degree() + rhs.degree() + 1, Rational{BigInt{0}});
    for (std::size_t i = 0; i <= lhs.degree(); ++i)
        for (std::size_t j = 0; j <= rhs.degree(); ++j)
            coefficients[i + j] += lhs.coefficient(i) * rhs.coefficient(j);
    return RationalPolynomial{std::move(coefficients)};
}

[[nodiscard]] RationalPolynomial powerPolynomial(
    RationalPolynomial base,
    std::size_t exponent) {
    RationalPolynomial result{{Rational{BigInt{1}}}};
    while (exponent != 0) {
        if ((exponent & 1U) != 0)
            result = multiplyPolynomials(result, base);
        exponent >>= 1U;
        if (exponent != 0)
            base = multiplyPolynomials(base, base);
    }
    return result;
}

[[nodiscard]] RationalPolynomial addPolynomials(
    const RationalPolynomial& lhs,
    const RationalPolynomial& rhs) {
    const std::size_t count = std::max(
        lhs.coefficients().size(), rhs.coefficients().size());
    std::vector<Rational> coefficients(count, Rational{BigInt{0}});
    for (std::size_t i = 0; i < count; ++i)
        coefficients[i] = lhs.coefficient(i) + rhs.coefficient(i);
    return RationalPolynomial{std::move(coefficients)};
}

[[nodiscard]] RationalPolynomial negatePolynomial(
    const RationalPolynomial& polynomial) {
    std::vector<Rational> coefficients = polynomial.coefficients();
    for (Rational& coefficient : coefficients)
        coefficient = -coefficient;
    return RationalPolynomial{std::move(coefficients)};
}

[[nodiscard]] RationalPolynomial scalePolynomial(
    const RationalPolynomial& polynomial,
    const Rational& scale) {
    std::vector<Rational> coefficients = polynomial.coefficients();
    for (Rational& coefficient : coefficients)
        coefficient *= scale;
    return RationalPolynomial{std::move(coefficients)};
}

[[nodiscard]] RationalPolynomial polynomialGcdMonic(
    RationalPolynomial lhs,
    RationalPolynomial rhs) {
    while (!rhs.isZero()) {
        PolynomialDivision division = dividePolynomials(lhs, rhs);
        lhs = std::move(rhs);
        rhs = std::move(division.remainder);
    }
    if (lhs.isZero())
        return RationalPolynomial{{Rational{BigInt{1}}}};
    const Rational leading = lhs.coefficient(lhs.degree());
    return scalePolynomial(lhs, Rational{BigInt{1}} / leading);
}


[[nodiscard]] RationalPolynomial differentiatePolynomial(
    const RationalPolynomial& polynomial) {
    if (polynomial.degree() == 0)
        return RationalPolynomial{};
    std::vector<Rational> coefficients(polynomial.degree(), Rational{BigInt{0}});
    for (std::size_t exponent = 1; exponent <= polynomial.degree(); ++exponent)
        coefficients[exponent - 1] = polynomial.coefficient(exponent)
            * Rational{BigInt::fromUnsigned(exponent)};
    return RationalPolynomial{std::move(coefficients)};
}

struct PolynomialExtendedGcd final {
    RationalPolynomial gcd;
    RationalPolynomial lhsCoefficient;
    RationalPolynomial rhsCoefficient;
};

[[nodiscard]] PolynomialExtendedGcd polynomialExtendedGcd(
    RationalPolynomial lhs,
    RationalPolynomial rhs) {
    RationalPolynomial oldS{{Rational{BigInt{1}}}};
    RationalPolynomial s;
    RationalPolynomial oldT;
    RationalPolynomial t{{Rational{BigInt{1}}}};

    while (!rhs.isZero()) {
        PolynomialDivision division = dividePolynomials(lhs, rhs);
        RationalPolynomial nextS = addPolynomials(
            oldS, negatePolynomial(multiplyPolynomials(division.quotient, s)));
        RationalPolynomial nextT = addPolynomials(
            oldT, negatePolynomial(multiplyPolynomials(division.quotient, t)));
        lhs = std::move(rhs);
        rhs = std::move(division.remainder);
        oldS = std::move(s);
        s = std::move(nextS);
        oldT = std::move(t);
        t = std::move(nextT);
    }

    if (lhs.isZero())
        return PolynomialExtendedGcd{
            RationalPolynomial{}, RationalPolynomial{}, RationalPolynomial{}};
    const Rational inverseLeading = Rational{BigInt{1}} / lhs.coefficient(lhs.degree());
    return PolynomialExtendedGcd{
        scalePolynomial(lhs, inverseLeading),
        scalePolynomial(oldS, inverseLeading),
        scalePolynomial(oldT, inverseLeading)};
}

[[nodiscard]] std::optional<RationalPolynomial> polynomialInverseModulo(
    const RationalPolynomial& value,
    const RationalPolynomial& modulus) {
    PolynomialExtendedGcd extended = polynomialExtendedGcd(value, modulus);
    if (extended.gcd.degree() != 0 || extended.gcd.coefficient(0).isZero())
        return std::nullopt;
    PolynomialDivision reduced = dividePolynomials(extended.lhsCoefficient, modulus);
    return reduced.remainder;
}


[[nodiscard]] RationalPolynomial multiplyPolynomialByMonomial(
    const RationalPolynomial& polynomial,
    std::size_t exponent) {
    std::vector<Rational> coefficients(exponent, Rational{BigInt{0}});
    const auto source = polynomial.coefficients();
    coefficients.insert(coefficients.end(), source.begin(), source.end());
    return RationalPolynomial{std::move(coefficients)};
}

[[nodiscard]] std::optional<Rational> perfectRationalSquareRoot(const Rational& value) {
    if (value < Rational{BigInt{0}})
        return std::nullopt;
    const auto numerator = numeric::integerSqrt(value.numerator());
    const auto denominator = numeric::integerSqrt(value.denominator());
    if (!numerator.remainder.isZero() || !denominator.remainder.isZero())
        return std::nullopt;
    return Rational{numerator.root, denominator.root};
}

struct RationalFactor final {
    RationalPolynomial polynomial;
    std::size_t multiplicity = 1;
};


[[nodiscard]] bool isNonzeroConstantPolynomial(const RationalPolynomial& polynomial) {
    return polynomial.degree() == 0 && !polynomial.coefficient(0).isZero();
}

[[nodiscard]] std::optional<std::vector<RationalFactor>> factorIntoSquareFreePowers(
    RationalPolynomial polynomial) {
    if (polynomial.degree() == 0)
        return std::nullopt;

    // Yunのsquare-free decompositionをQ[x]上で行う。irreducible factorizationは不要で，
    // f = product f_i^i の各f_iだけをgcd(f,f')からexactに回収する。
    const Rational leading = polynomial.coefficient(polynomial.degree());
    polynomial = scalePolynomial(polynomial, Rational{BigInt{1}} / leading);
    RationalPolynomial repeated = polynomialGcdMonic(
        polynomial, differentiatePolynomial(polynomial));
    PolynomialDivision initial = dividePolynomials(polynomial, repeated);
    if (!initial.remainder.isZero())
        return std::nullopt;
    RationalPolynomial remaining = std::move(initial.quotient);

    std::vector<RationalFactor> factors;
    for (std::size_t multiplicity = 1;
         !isNonzeroConstantPolynomial(remaining);
         ++multiplicity) {
        if (multiplicity > polynomial.degree())
            return std::nullopt;
        RationalPolynomial shared = polynomialGcdMonic(remaining, repeated);
        PolynomialDivision distinct = dividePolynomials(remaining, shared);
        if (!distinct.remainder.isZero())
            return std::nullopt;
        if (!isNonzeroConstantPolynomial(distinct.quotient))
            factors.push_back(RationalFactor{
                std::move(distinct.quotient), multiplicity});

        remaining = std::move(shared);
        PolynomialDivision nextRepeated = dividePolynomials(repeated, remaining);
        if (!nextRepeated.remainder.isZero())
            return std::nullopt;
        repeated = std::move(nextRepeated.quotient);
    }

    if (factors.empty())
        return std::nullopt;

    RationalPolynomial reconstructed{{Rational{BigInt{1}}}};
    for (const RationalFactor& factor : factors)
        reconstructed = multiplyPolynomials(
            reconstructed, powerPolynomial(factor.polynomial, factor.multiplicity));
    if (reconstructed.degree() != polynomial.degree())
        return std::nullopt;
    for (std::size_t exponent = 0; exponent <= polynomial.degree(); ++exponent)
        if (!(reconstructed.coefficient(exponent) == polynomial.coefficient(exponent)))
            return std::nullopt;
    return factors;
}

[[nodiscard]] std::optional<std::vector<RationalFactor>> factorIntoLinearQuadratic(
    RationalPolynomial polynomial) {
    std::vector<RationalFactor> factors;
    while (polynomial.degree() > 0) {
        std::optional<Rational> root;
        if (polynomial.degree() == 1) {
            root = -polynomial.coefficient(0) / polynomial.coefficient(1);
        }
        else if (polynomial.degree() == 2) {
            const Rational a = polynomial.coefficient(2);
            const Rational b = polynomial.coefficient(1);
            const Rational c = polynomial.coefficient(0);
            const Rational discriminant = b * b - Rational{BigInt{4}} * a * c;
            if (const auto squareRoot = perfectRationalSquareRoot(discriminant))
                root = (-b + *squareRoot) / (Rational{BigInt{2}} * a);
            else {
                factors.push_back(RationalFactor{polynomial, 1});
                break;
            }
        }
        else {
            const RationalRootSearchResult search = findRationalRoot(
                polynomial, RationalRootSearchOptions{1'000'000, 200'000});
            if (search.root)
                root = *search.root;
            else
                return std::nullopt;
        }

        RationalPolynomial linear{{-*root, Rational{BigInt{1}}}};
        std::size_t multiplicity = 0;
        while (true) {
            const auto quotient = divideByLinearFactor(polynomial, *root);
            if (!quotient)
                break;
            polynomial = *quotient;
            ++multiplicity;
            if (polynomial.degree() == 0)
                break;
        }
        if (multiplicity == 0)
            return std::nullopt;
        factors.push_back(RationalFactor{std::move(linear), multiplicity});
    }
    return factors;
}


[[nodiscard]] bool samePolynomial(
    const RationalPolynomial& lhs,
    const RationalPolynomial& rhs) {
    if (lhs.degree() != rhs.degree())
        return false;
    for (std::size_t i = 0; i <= lhs.degree(); ++i)
        if (!(lhs.coefficient(i) == rhs.coefficient(i)))
            return false;
    return true;
}

[[nodiscard]] std::optional<std::vector<RationalFactor>> factorIntoRationalFactorsViaFactorEngine(
    const RationalPolynomial& polynomial,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    const Expr source = polynomialToExpandedExpr(polynomial, variable, builtins);
    const Expr factored = factorExpression(source, builtins, mathematics, angles);

    std::vector<RationalFactor> factors;
    Rational scalar{BigInt{1}};
    const auto appendFactor = [&](const Expr& factor, std::size_t multiplicity,
                                  auto&& appendFactorRef) -> bool {
        if (multiplicity == 0)
            return true;
        if (isHead(factor, builtins, BuiltinId::Multiply)) {
            if (multiplicity != 1)
                return false;
            for (const Expr& nested : factor.asCall().arguments)
                if (!appendFactorRef(nested, 1, appendFactorRef))
                    return false;
            return true;
        }
        if (isHead(factor, builtins, BuiltinId::Power)
            && factor.asCall().arguments.size() == 2) {
            const auto exponent = expression::exact::realRational(factor.asCall().arguments[1]);
            if (!exponent || !exponent->isInteger() || exponent->numerator().isNegative())
                return false;
            const auto count = numeric::tryToUint64(exponent->numerator());
            if (!count || *count == 0 || *count > 64)
                return false;
            return appendFactorRef(
                factor.asCall().arguments[0],
                multiplicity * static_cast<std::size_t>(*count),
                appendFactorRef);
        }
        if (!containsVariable(factor, variable)) {
            const auto value = expression::exact::realRational(factor);
            if (!value)
                return false;
            for (std::size_t i = 0; i < multiplicity; ++i)
                scalar *= *value;
            return true;
        }

        const auto part = toRationalPolynomial(
            factor, variable, builtins, PolynomialConversionOptions{64, 1024});
        if (!part || part->degree() == 0 || part->degree() > 12)
            return false;
        for (RationalFactor& existing : factors) {
            if (samePolynomial(existing.polynomial, *part)) {
                existing.multiplicity += multiplicity;
                return true;
            }
        }
        factors.push_back(RationalFactor{*part, multiplicity});
        return true;
    };

    if (!appendFactor(factored, 1, appendFactor) || factors.empty())
        return std::nullopt;

    RationalPolynomial reconstructed{{scalar}};
    for (const RationalFactor& factor : factors)
        reconstructed = multiplyPolynomials(
            reconstructed, powerPolynomial(factor.polynomial, factor.multiplicity));
    if (!samePolynomial(reconstructed, polynomial))
        return std::nullopt;
    return factors;
}

struct PartialFractionBasis final {
    std::size_t factorIndex = 0;
    std::size_t denominatorPower = 1;
    std::size_t numeratorExponent = 0;
};

[[nodiscard]] std::optional<std::vector<Rational>> solveRationalLinearSystem(
    std::vector<std::vector<Rational>> matrix,
    std::vector<Rational> rhs) {
    const std::size_t n = matrix.size();
    if (rhs.size() != n)
        return std::nullopt;
    for (const auto& row : matrix)
        if (row.size() != n)
            return std::nullopt;

    for (std::size_t column = 0; column < n; ++column) {
        std::size_t pivot = column;
        while (pivot < n && matrix[pivot][column].isZero())
            ++pivot;
        if (pivot == n)
            return std::nullopt;
        if (pivot != column) {
            std::swap(matrix[pivot], matrix[column]);
            std::swap(rhs[pivot], rhs[column]);
        }

        const Rational pivotValue = matrix[column][column];
        for (std::size_t j = column; j < n; ++j)
            matrix[column][j] /= pivotValue;
        rhs[column] /= pivotValue;

        for (std::size_t row = 0; row < n; ++row) {
            if (row == column || matrix[row][column].isZero())
                continue;
            const Rational factor = matrix[row][column];
            for (std::size_t j = column; j < n; ++j)
                matrix[row][j] -= factor * matrix[column][j];
            rhs[row] -= factor * rhs[column];
        }
    }
    return rhs;
}

[[nodiscard]] std::optional<Expr> tryRationalLowDegree(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles);

[[nodiscard]] std::optional<Expr> integrateInverseQuadraticPower(
    const RationalPolynomial& quadratic,
    std::size_t powerIndex,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    if (quadratic.degree() != 2 || powerIndex == 0)
        return std::nullopt;
    const Rational a = quadratic.coefficient(2);
    const Rational b = quadratic.coefficient(1);
    const Rational c = quadratic.coefficient(0);
    const Rational delta = Rational{BigInt{4}} * a * c - b * b;
    if (a.isZero() || delta.isZero())
        return std::nullopt;

    const Expr q = polynomialToExpandedExpr(quadratic, variable, builtins);
    Expr currentFraction = call(builtins, BuiltinId::Divide, {integer(1), q});
    auto current = tryRationalLowDegree(
        currentFraction, variable, builtins, mathematics, angles);
    if (!current)
        return std::nullopt;
    if (powerIndex == 1)
        return current;

    // I_k=(2ax+b)/(delta(k-1) q^(k-1))+2a(2k-3)/(delta(k-1)) I_(k-1)を使う。平方完成により，
    // 数値的な根を使わずQ上でこの漸化式を証明できる。
    for (std::size_t k = 2; k <= powerIndex; ++k) {
        const Rational km1{BigInt::fromUnsigned(k - 1)};
        Expr linear = add(builtins, mathematics, angles, {
            multiply(builtins, mathematics, angles, {
                rational(Rational{BigInt{2}} * a), Expr{variable}}),
            rational(b)});
        Expr first = divide(builtins, mathematics, angles,
            std::move(linear),
            multiply(builtins, mathematics, angles, {
                rational(delta * km1),
                power(builtins, mathematics, angles, q,
                    integer(static_cast<std::int64_t>(k - 1)))}));
        const Rational recurrence = Rational{BigInt{2}} * a
            * Rational{BigInt::fromUnsigned(2 * k - 3)} / (delta * km1);
        *current = add(builtins, mathematics, angles, {
            std::move(first),
            multiply(builtins, mathematics, angles, {
                rational(recurrence), std::move(*current)})});
    }
    return current;
}

[[nodiscard]] std::optional<Expr> integrateQuadraticPartialFraction(
    const RationalPolynomial& numerator,
    const RationalPolynomial& quadratic,
    std::size_t denominatorPower,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    if (quadratic.degree() != 2 || numerator.degree() > 1 || denominatorPower == 0)
        return std::nullopt;
    const Rational a = quadratic.coefficient(2);
    const Rational b = quadratic.coefficient(1);
    if (a.isZero())
        return std::nullopt;
    const Rational linear = numerator.coefficient(1);
    const Rational constant = numerator.coefficient(0);
    const Rational alpha = linear / (Rational{BigInt{2}} * a);
    const Rational beta = constant - alpha * b;
    const Expr q = polynomialToExpandedExpr(quadratic, variable, builtins);

    std::vector<Expr> terms;
    if (!alpha.isZero()) {
        if (denominatorPower == 1)
            terms.push_back(multiply(builtins, mathematics, angles, {
                rational(alpha), call(builtins, BuiltinId::Log, {q})}));
        else {
            const Rational exponent{BigInt{1 - static_cast<std::int64_t>(denominatorPower)}};
            terms.push_back(multiply(builtins, mathematics, angles, {
                rational(alpha / exponent),
                power(builtins, mathematics, angles, q, rational(exponent))}));
        }
    }
    if (!beta.isZero()) {
        auto inversePower = integrateInverseQuadraticPower(
            quadratic, denominatorPower, variable, builtins, mathematics, angles);
        if (!inversePower)
            return std::nullopt;
        terms.push_back(multiply(builtins, mathematics, angles, {
            rational(beta), std::move(*inversePower)}));
    }
    if (terms.empty())
        return integer(0);
    return add(builtins, mathematics, angles, std::move(terms));
}

[[nodiscard]] std::optional<Expr> integrateSquareFreeAlgebraicLog(
    const RationalPolynomial& numerator,
    const RationalPolynomial& denominator,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    if (numerator.isZero())
        return integer(0);
    if (denominator.degree() < 3)
        return std::nullopt;

    // square-free分母の留数分解はdegree個のRootと各Root上の多項式評価を生成する。
    // 固定次数で切らず，既存の代数次数budgetと概ねO(n^2)の式構築量を要求budgetへ課す。
    evaluation::checkEvaluationAlgebraicDegree(denominator.degree());
    evaluation::consumeEvaluationBudget(
        evaluation::EvaluationResource::IntegrationCandidate,
        denominator.degree() * denominator.degree());

    const RationalPolynomial derivative = differentiatePolynomial(denominator);
    if (polynomialGcdMonic(denominator, derivative).degree() != 0)
        return std::nullopt;

    // reducedなsquare-free有理函数では numerator と denominator は互いに素であり，
    // denominatorの各rootで留数分子が0になることはない。各rootごとに
    // AlgebraicNumberを四則演算のたび再canonicalizeせず，同じRoot上のexact式を保持する。
    if (polynomialGcdMonic(numerator, denominator).degree() != 0)
        return std::nullopt;

    // LRTは等しい留数をresidue polynomialごとにまとめる。公開Exprへexactに
    // materializeできたときだけ採用し，budget超過・非対応時は従来のpole別Rootへ戻す。
    risch::RischOptions lrtOptions;
    lrtOptions.maximumLrtDegree = 8;
    lrtOptions.maximumResidueDegree = 16;
    const auto lrt = risch::lazardRiobooTrager(
        risch::RationalFunction{numerator, denominator}, lrtOptions);
    if (lrt) {
        const auto materialized = risch::materializeLrtLogarithms(
            risch::RationalFunction{numerator, denominator},
            *lrt.value, variable, builtins, mathematics, angles, lrtOptions);
        if (materialized)
            return *materialized.value;
    }

    auto roots = ComplexAlgebraicNumber::isolateAll(denominator.coefficients());
    if (!roots || roots->size() != denominator.degree())
        return std::nullopt;
    if (auto canonical = ComplexAlgebraicNumber::canonicalizeAll(*roots))
        roots = std::move(canonical);

    const auto polynomialAtRootExpr = [&](const RationalPolynomial& polynomial,
                                           const Expr& rootExpr) {
        std::vector<Expr> terms;
        terms.reserve(polynomial.degree() + 1);
        for (std::size_t exponent = 0; exponent <= polynomial.degree(); ++exponent) {
            const Rational coefficient = polynomial.coefficient(exponent);
            if (coefficient.isZero())
                continue;
            Expr term{Number{coefficient}};
            if (exponent != 0) {
                Expr powerExpr = exponent == 1
                    ? rootExpr
                    : power(builtins, mathematics, angles, rootExpr,
                        integer(static_cast<std::int64_t>(exponent)));
                term = multiply(builtins, mathematics, angles, {
                    std::move(term), std::move(powerExpr)});
            }
            terms.push_back(std::move(term));
        }
        if (terms.empty())
            return integer(0);
        if (terms.size() == 1)
            return std::move(terms.front());
        return add(builtins, mathematics, angles, std::move(terms));
    };

    std::vector<Expr> terms;
    terms.reserve(roots->size());
    for (const ComplexAlgebraicNumber& root : *roots) {
        Expr rootExpr = makeCanonicalRootExpression(root, builtins);
        Expr numeratorAtRoot = polynomialAtRootExpr(numerator, rootExpr);
        Expr derivativeAtRoot = polynomialAtRootExpr(derivative, rootExpr);
        Expr residueExpr = divide(
            builtins, mathematics, angles,
            std::move(numeratorAtRoot), std::move(derivativeAtRoot));
        Expr logarithm = call(builtins, BuiltinId::Log, {
            subtract(builtins, mathematics, angles, Expr{variable}, rootExpr)});
        terms.push_back(multiply(builtins, mathematics, angles, {
            std::move(residueExpr), std::move(logarithm)}));
    }

    if (terms.empty())
        return integer(0);
    // square-free Q に対する P/Q = sum P(r)/(Q'(r)(x-r)) はexactな留数分解。
    // Rootは各rをcertifiedに識別するため，近似候補を恒等式の根拠には使わない。
    return add(builtins, mathematics, angles, std::move(terms));
}

[[nodiscard]] bool appendHermitePrimitiveTerms(
    std::vector<Expr>& primitiveTerms,
    const std::vector<RationalPolynomial>& rationalNumerators,
    const RationalPolynomial& squareFreeNumerator,
    const RationalPolynomial& factor,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    const Expr factorExpr = polynomialToExpandedExpr(factor, variable, builtins);
    for (std::size_t denominatorPower = 1;
         denominatorPower < rationalNumerators.size(); ++denominatorPower) {
        if (rationalNumerators[denominatorPower].isZero())
            continue;
        Expr rationalNumerator = polynomialToExpandedExpr(
            rationalNumerators[denominatorPower], variable, builtins);
        Expr rationalDenominator = power(
            builtins, mathematics, angles, factorExpr,
            integer(static_cast<std::int64_t>(denominatorPower)));
        primitiveTerms.push_back(divide(
            builtins, mathematics, angles,
            std::move(rationalNumerator), std::move(rationalDenominator)));
    }

    if (!squareFreeNumerator.isZero()) {
        const auto logarithmic = integrateSquareFreeAlgebraicLog(
            squareFreeNumerator, factor, variable, builtins, mathematics, angles);
        if (!logarithmic)
            return false;
        primitiveTerms.push_back(*logarithmic);
    }
    return true;
}

[[nodiscard]] bool appendSingleFactorPowerPrimitiveTerms(
    std::vector<Expr>& primitiveTerms,
    RationalPolynomial numerator,
    const RationalPolynomial& factor,
    std::size_t multiplicity,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    if (numerator.isZero())
        return true;
    if (multiplicity == 0 || factor.degree() == 0)
        return false;

    // degree 1/2ではnumeratorをf進展開して A_k/f^k へ分ける。
    // factorはYun分解由来のmonic square-free多項式だが，式はleading係数も含め一般形で書く。
    if (factor.degree() <= 2) {
        std::vector<RationalPolynomial> partialNumerators(
            multiplicity + 1, RationalPolynomial{});
        RationalPolynomial current = std::move(numerator);
        for (std::size_t powerIndex = multiplicity; powerIndex != 0; --powerIndex) {
            PolynomialDivision division = dividePolynomials(current, factor);
            partialNumerators[powerIndex] = std::move(division.remainder);
            current = std::move(division.quotient);
        }
        if (!current.isZero())
            return false;

        const Expr factorExpr = polynomialToExpandedExpr(factor, variable, builtins);
        if (factor.degree() == 1) {
            const Rational slope = factor.coefficient(1);
            if (slope.isZero())
                return false;
            for (std::size_t k = 1; k <= multiplicity; ++k) {
                if (partialNumerators[k].isZero())
                    continue;
                if (partialNumerators[k].degree() != 0)
                    return false;
                const Rational coefficient = partialNumerators[k].coefficient(0) / slope;
                if (k == 1) {
                    primitiveTerms.push_back(multiply(builtins, mathematics, angles, {
                        rational(coefficient), call(builtins, BuiltinId::Log, {factorExpr})}));
                }
                else {
                    const Rational exponent{BigInt{1 - static_cast<std::int64_t>(k)}};
                    primitiveTerms.push_back(multiply(builtins, mathematics, angles, {
                        rational(coefficient / exponent),
                        power(builtins, mathematics, angles, factorExpr, rational(exponent))}));
                }
            }
            return true;
        }

        for (std::size_t k = 1; k <= multiplicity; ++k) {
            if (partialNumerators[k].isZero())
                continue;
            const auto primitive = integrateQuadraticPartialFraction(
                partialNumerators[k], factor, k, variable, builtins, mathematics, angles);
            if (!primitive)
                return false;
            primitiveTerms.push_back(*primitive);
        }
        return true;
    }

    const RationalPolynomial derivative = differentiatePolynomial(factor);
    if (polynomialGcdMonic(factor, derivative).degree() != 0)
        return false;
    const auto inverseDerivative = polynomialInverseModulo(derivative, factor);
    if (!inverseDerivative)
        return false;

    const std::size_t hermiteWidth = factor.degree() + 1;
    evaluation::consumeEvaluationBudget(
        evaluation::EvaluationResource::IntegrationCandidate,
        (multiplicity - 1) * hermiteWidth * hermiteWidth);
    const auto reduced = risch::hermiteReduceSquareFreePower(
        std::move(numerator), factor, multiplicity, *inverseDerivative);
    if (!reduced)
        return false;
    std::vector<RationalPolynomial> rationalNumerators(
        multiplicity, RationalPolynomial{});
    for (const auto& [rationalNumerator, denominatorPower]
         : reduced.value->rationalTerms) {
        if (denominatorPower == 0 || denominatorPower >= rationalNumerators.size())
            return false;
        rationalNumerators[denominatorPower] = addPolynomials(
            rationalNumerators[denominatorPower], rationalNumerator);
    }
    return appendHermitePrimitiveTerms(
        primitiveTerms, rationalNumerators, reduced.value->squareFreeNumerator,
        factor, variable, builtins, mathematics, angles);
}

[[nodiscard]] std::optional<Expr> tryRationalFactored(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    bool allowAlgebraicFactors = false) {
    if (!isHead(expression, builtins, BuiltinId::Divide)
        || expression.asCall().arguments.size() != 2)
        return std::nullopt;

    const Expr& numeratorExpr = expression.asCall().arguments[0];
    const Expr& denominatorExpr = expression.asCall().arguments[1];
    const auto numerator = toRationalPolynomial(
        numeratorExpr, variable, builtins, PolynomialConversionOptions{256, 2048});
    const auto denominator = toRationalPolynomial(
        denominatorExpr, variable, builtins, PolynomialConversionOptions{64, 1024});
    if (!numerator || !denominator || denominator->degree() <= 2)
        return std::nullopt;
    if (denominator->degree() > 12 && !allowAlgebraicFactors)
        return std::nullopt;

    PolynomialDivision division = dividePolynomials(*numerator, *denominator);

    // degree 12を超える有理分母ではdense partial-fraction線形系を作らない。
    // Yun分解の互いに素な f_i^k をCRTで分離し，各成分を既存のlinear/quadratic
    // recurrenceまたはHermite reductionへ直接渡す。固定degreeではなく実作業量で制御する。
    if (allowAlgebraicFactors && denominator->degree() > 12) {
        std::vector<Expr> primitiveTerms;
        if (!division.quotient.isZero()) {
            Expr quotientExpr = polynomialToExpandedExpr(division.quotient, variable, builtins);
            const auto primitive = integratePolynomial(
                quotientExpr, variable, builtins, mathematics, angles);
            if (!primitive)
                return std::nullopt;
            primitiveTerms.push_back(*primitive);
        }
        if (division.remainder.isZero()) {
            if (primitiveTerms.empty())
                return integer(0);
            return add(builtins, mathematics, angles, std::move(primitiveTerms));
        }

        const Rational leading = denominator->coefficient(denominator->degree());
        RationalPolynomial normalizedDenominator = scalePolynomial(
            *denominator, Rational{BigInt{1}} / leading);
        RationalPolynomial normalizedRemainder = scalePolynomial(
            division.remainder, Rational{BigInt{1}} / leading);
        const auto factors = factorIntoSquareFreePowers(normalizedDenominator);
        if (!factors)
            return std::nullopt;

        const std::size_t width = denominator->degree() + 1;
        evaluation::consumeEvaluationBudget(
            evaluation::EvaluationResource::IntegrationCandidate, width * width);

        for (const RationalFactor& factor : *factors) {
            RationalPolynomial modulus = powerPolynomial(factor.polynomial, factor.multiplicity);
            PolynomialDivision cofactorDivision = dividePolynomials(
                normalizedDenominator, modulus);
            if (!cofactorDivision.remainder.isZero())
                return std::nullopt;
            const auto inverseCofactor = polynomialInverseModulo(
                cofactorDivision.quotient, modulus);
            if (!inverseCofactor)
                return std::nullopt;

            PolynomialDivision reducedNumerator = dividePolynomials(
                multiplyPolynomials(normalizedRemainder, *inverseCofactor), modulus);
            if (!appendSingleFactorPowerPrimitiveTerms(
                    primitiveTerms, std::move(reducedNumerator.remainder),
                    factor.polynomial, factor.multiplicity,
                    variable, builtins, mathematics, angles))
                return std::nullopt;
        }

        if (primitiveTerms.empty())
            return integer(0);
        return add(builtins, mathematics, angles, std::move(primitiveTerms));
    }

    auto factors = factorIntoLinearQuadratic(*denominator);
    if (!factors)
        factors = factorIntoRationalFactorsViaFactorEngine(
            *denominator, variable, builtins, mathematics, angles);
    if (factors && allowAlgebraicFactors) {
        for (const RationalFactor& factor : *factors) {
            if (polynomialGcdMonic(
                    factor.polynomial, differentiatePolynomial(factor.polynomial)).degree() != 0) {
                factors.reset();
                break;
            }
        }
    }
    if (!factors && allowAlgebraicFactors)
        factors = factorIntoSquareFreePowers(*denominator);
    if (!factors)
        return std::nullopt;

    std::vector<PartialFractionBasis> basis;
    for (std::size_t i = 0; i < factors->size(); ++i) {
        const std::size_t degree = (*factors)[i].polynomial.degree();
        if (degree == 0 || degree > 12 || (!allowAlgebraicFactors && degree > 2))
            return std::nullopt;
        for (std::size_t k = 1; k <= (*factors)[i].multiplicity; ++k)
            for (std::size_t j = 0; j < degree; ++j)
                basis.push_back(PartialFractionBasis{i, k, j});
    }

    const std::size_t unknowns = basis.size();
    if (unknowns != denominator->degree() || unknowns == 0)
        return std::nullopt;

    std::vector<std::vector<Rational>> matrix(
        unknowns, std::vector<Rational>(unknowns, Rational{BigInt{0}}));
    for (std::size_t column = 0; column < unknowns; ++column) {
        const auto& descriptor = basis[column];
        const RationalPolynomial divisor = powerPolynomial(
            (*factors)[descriptor.factorIndex].polynomial,
            descriptor.denominatorPower);
        PolynomialDivision quotient = dividePolynomials(*denominator, divisor);
        if (!quotient.remainder.isZero())
            return std::nullopt;
        RationalPolynomial contribution = multiplyPolynomialByMonomial(
            quotient.quotient, descriptor.numeratorExponent);
        for (std::size_t row = 0; row < unknowns; ++row)
            matrix[row][column] = contribution.coefficient(row);
    }

    std::vector<Rational> rhs(unknowns, Rational{BigInt{0}});
    for (std::size_t row = 0; row < unknowns; ++row)
        rhs[row] = division.remainder.coefficient(row);
    const auto coefficients = solveRationalLinearSystem(std::move(matrix), std::move(rhs));
    if (!coefficients)
        return std::nullopt;

    std::vector<Expr> primitiveTerms;
    if (!division.quotient.isZero()) {
        Expr quotientExpr = polynomialToExpandedExpr(division.quotient, variable, builtins);
        const auto primitive = integratePolynomial(
            quotientExpr, variable, builtins, mathematics, angles);
        if (!primitive)
            return std::nullopt;
        primitiveTerms.push_back(*primitive);
    }

    for (std::size_t factorIndex = 0; factorIndex < factors->size(); ++factorIndex) {
        const RationalFactor& factor = (*factors)[factorIndex];
        const Expr factorExpr = polynomialToExpandedExpr(factor.polynomial, variable, builtins);
        if (factor.polynomial.degree() == 1) {
            for (std::size_t k = 1; k <= factor.multiplicity; ++k) {
                Rational coefficient{BigInt{0}};
                for (std::size_t column = 0; column < basis.size(); ++column)
                    if (basis[column].factorIndex == factorIndex
                        && basis[column].denominatorPower == k)
                        coefficient += (*coefficients)[column];
                if (coefficient.isZero())
                    continue;
                if (k == 1) {
                    primitiveTerms.push_back(multiply(builtins, mathematics, angles, {
                        rational(coefficient), call(builtins, BuiltinId::Log, {factorExpr})}));
                }
                else {
                    const Rational exponent{BigInt{1 - static_cast<std::int64_t>(k)}};
                    primitiveTerms.push_back(multiply(builtins, mathematics, angles, {
                        rational(coefficient / exponent),
                        power(builtins, mathematics, angles, factorExpr, rational(exponent))}));
                }
            }
            continue;
        }

        if (factor.polynomial.degree() == 2) {
            for (std::size_t k = 1; k <= factor.multiplicity; ++k) {
                std::vector<Rational> numeratorCoefficients(2, Rational{BigInt{0}});
                for (std::size_t column = 0; column < basis.size(); ++column) {
                    if (basis[column].factorIndex == factorIndex
                        && basis[column].denominatorPower == k)
                        numeratorCoefficients[basis[column].numeratorExponent]
                            += (*coefficients)[column];
                }
                RationalPolynomial partialNumerator{std::move(numeratorCoefficients)};
                if (partialNumerator.isZero())
                    continue;
                const auto primitive = integrateQuadraticPartialFraction(
                    partialNumerator, factor.polynomial, k,
                    variable, builtins, mathematics, angles);
                if (!primitive)
                    return std::nullopt;
                primitiveTerms.push_back(*primitive);
            }
            continue;
        }

        const RationalPolynomial derivative = differentiatePolynomial(factor.polynomial);
        if (polynomialGcdMonic(factor.polynomial, derivative).degree() != 0)
            return std::nullopt;
        const auto inverseDerivative = polynomialInverseModulo(derivative, factor.polynomial);
        if (!inverseDerivative)
            return std::nullopt;

        RationalPolynomial squareFreeNumerator;
        std::vector<RationalPolynomial> rationalNumerators(
            factor.multiplicity, RationalPolynomial{});
        for (std::size_t k = 1; k <= factor.multiplicity; ++k) {
            std::vector<Rational> numeratorCoefficients(
                factor.polynomial.degree(), Rational{BigInt{0}});
            for (std::size_t column = 0; column < basis.size(); ++column) {
                if (basis[column].factorIndex == factorIndex
                    && basis[column].denominatorPower == k)
                    numeratorCoefficients[basis[column].numeratorExponent]
                        += (*coefficients)[column];
            }
            RationalPolynomial partialNumerator{std::move(numeratorCoefficients)};
            if (partialNumerator.isZero())
                continue;
            if (k == 1) {
                squareFreeNumerator = addPolynomials(squareFreeNumerator, partialNumerator);
                continue;
            }

            const std::size_t hermiteWidth = factor.polynomial.degree() + 1;
            evaluation::consumeEvaluationBudget(
                evaluation::EvaluationResource::IntegrationCandidate,
                (k - 1) * hermiteWidth * hermiteWidth);
            const auto reduced = risch::hermiteReduceSquareFreePower(
                partialNumerator, factor.polynomial, k, *inverseDerivative);
            if (!reduced)
                return std::nullopt;
            squareFreeNumerator = addPolynomials(
                squareFreeNumerator, reduced.value->squareFreeNumerator);
            for (const auto& [rationalNumerator, denominatorPower]
                 : reduced.value->rationalTerms) {
                if (denominatorPower == 0 || denominatorPower >= rationalNumerators.size())
                    return std::nullopt;
                rationalNumerators[denominatorPower] = addPolynomials(
                    rationalNumerators[denominatorPower], rationalNumerator);
            }
        }

        if (!appendHermitePrimitiveTerms(
                primitiveTerms, rationalNumerators, squareFreeNumerator,
                factor.polynomial, variable, builtins, mathematics, angles))
            return std::nullopt;
    }

    if (primitiveTerms.empty())
        return integer(0);
    // 係数は denominator * partialFraction == remainder となるexact Rational
    // linear systemを解いて得ている。これは数値推測ではなく代数恒等式なので、そのまま採用する。
    return add(builtins, mathematics, angles, std::move(primitiveTerms));
}

[[nodiscard]] std::optional<Expr> tryRationalLowDegree(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    if (!isHead(expression, builtins, BuiltinId::Divide)
        || expression.asCall().arguments.size() != 2)
        return std::nullopt;

    const Expr& numeratorExpr = expression.asCall().arguments[0];
    const Expr& denominatorExpr = expression.asCall().arguments[1];
    const auto numerator = toRationalPolynomial(
        numeratorExpr, variable, builtins, PolynomialConversionOptions{128, 512});
    const auto denominator = toRationalPolynomial(
        denominatorExpr, variable, builtins, PolynomialConversionOptions{32, 128});
    if (!numerator || !denominator
        || denominator->degree() == 0 || denominator->degree() > 2)
        return std::nullopt;

    PolynomialDivision division = dividePolynomials(*numerator, *denominator);
    std::vector<Expr> primitiveTerms;

    if (!division.quotient.isZero()) {
        Expr quotientExpr = polynomialToExpandedExpr(
            division.quotient, variable, builtins);
        const auto quotientPrimitive = integratePolynomial(
            quotientExpr, variable, builtins, mathematics, angles);
        if (!quotientPrimitive)
            return std::nullopt;
        primitiveTerms.push_back(*quotientPrimitive);
    }

    if (denominator->degree() == 1) {
        const Rational slope = denominator->coefficient(1);
        if (slope.isZero())
            return std::nullopt;
        const Rational remainder = division.remainder.coefficient(0);
        if (!remainder.isZero()) {
            // normalizeRationalFunctionがcontentを外へ出した場合でも，
            // Logの引数は元の一次多項式の展開形を使う。
            // 定数倍の違いは積分定数へ吸収できるが，2(x+3/2)より2x+3をcanonicalとする。
            Expr logArgument = polynomialToExpandedExpr(*denominator, variable, builtins);
            primitiveTerms.push_back(multiply(builtins, mathematics, angles, {
                rational(remainder / slope),
                call(builtins, BuiltinId::Log, {std::move(logArgument)})}));
        }
    }
    else {
        const Rational a = denominator->coefficient(2);
        if (a.isZero())
            return std::nullopt;
        const Rational linear = division.remainder.coefficient(1);
        const Rational constant = division.remainder.coefficient(0);
        const Rational logCoefficient = linear / (Rational{BigInt{2}} * a);
        const Rational reciprocalCoefficient = constant
            - logCoefficient * denominator->coefficient(1);

        if (!logCoefficient.isZero()) {
            primitiveTerms.push_back(multiply(builtins, mathematics, angles, {
                rational(logCoefficient),
                call(builtins, BuiltinId::Log, {denominatorExpr})}));
        }

        if (!reciprocalCoefficient.isZero()) {
            Expr reciprocal = divide(
                builtins, mathematics, angles, integer(1), denominatorExpr);
            const auto primitive = tryQuadraticReciprocal(
                reciprocal, variable, builtins, mathematics, angles);
            if (!primitive)
                return std::nullopt;
            primitiveTerms.push_back(multiply(builtins, mathematics, angles, {
                rational(reciprocalCoefficient), *primitive}));
        }
    }

    if (primitiveTerms.empty())
        return integer(0);
    return add(builtins, mathematics, angles, std::move(primitiveTerms));
}


[[nodiscard]] std::optional<Expr> rewriteForSquareRootSubstitution(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    bool& sawPrincipalRoot) {
    if (expression.isSymbol() && expression.asSymbol().sameIdentity(variable))
        return power(builtins, mathematics, angles, Expr{variable}, integer(2));

    if (!expression.isCall())
        return expression;

    if (isHead(expression, builtins, BuiltinId::Sqrt)
        && expression.asCall().arguments.size() == 1
        && expression.asCall().arguments[0].isSymbol()
        && expression.asCall().arguments[0].asSymbol().sameIdentity(variable)) {
        sawPrincipalRoot = true;
        return Expr{variable};
    }

    std::vector<Expr> arguments;
    arguments.reserve(expression.asCall().arguments.size());
    for (const Expr& argument : expression.asCall().arguments) {
        auto rewritten = rewriteForSquareRootSubstitution(
            argument, variable, builtins, mathematics, angles, sawPrincipalRoot);
        if (!rewritten)
            return std::nullopt;
        arguments.push_back(std::move(*rewritten));
    }
    return simplify(Expr::rebuildCall(expression.asCall(), std::move(arguments)),
        builtins, mathematics, angles);
}

// sqrt[q(sqrt[x])] で q がexact Rational係数の2次式なら、t=sqrt[x] により
// 2 t sqrt[q(t)] dt へ落とす。一般的な置換探索ではなく、この代数的class全体を
// 一つの局所置換則として扱う。principal sqrt/logのglobal identityは追加しない。
[[nodiscard]] std::optional<Expr> tryNestedQuadraticSquareRoot(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    if (!isHead(expression, builtins, BuiltinId::Sqrt)
        || expression.asCall().arguments.size() != 1)
        return std::nullopt;

    bool sawPrincipalRoot = false;
    auto transformed = rewriteForSquareRootSubstitution(
        expression.asCall().arguments[0], variable,
        builtins, mathematics, angles, sawPrincipalRoot);
    if (!transformed || !sawPrincipalRoot)
        return std::nullopt;

    const auto coefficients = exactQuadraticCoefficients(*transformed, variable, builtins);
    if (!coefficients)
        return std::nullopt;

    const Rational c = (*coefficients)[0];
    const Rational b = (*coefficients)[1];
    const Rational a = (*coefficients)[2];
    if (!(a > Rational{BigInt{0}}))
        return std::nullopt;

    const Expr t{variable};
    const Expr q = polynomialToExpandedExpr(
        RationalPolynomial{std::vector<Rational>{c, b, a}}, variable, builtins);
    const Expr sqrtQ = call(builtins, BuiltinId::Sqrt, {q});
    const Expr sqrtA = call(builtins, BuiltinId::Sqrt, {rational(a)});
    const Expr linear = add(builtins, mathematics, angles, {
        multiply(builtins, mathematics, angles,
            {rational(Rational{BigInt{2}} * a), t}),
        rational(b)});

    // J = integral sqrt[a t^2+b t+c] dt
    //   = (2at+b)sqrt[q]/(4a)
    //     - (b^2-4ac)/(8 a sqrt[a]) Log[2sqrt[a]sqrt[q]+2at+b]
    // はprincipal branches上の局所原始函数。定数差は表示しない。
    const Rational discriminant = b * b - Rational{BigInt{4}} * a * c;
    Expr j = divide(builtins, mathematics, angles,
        multiply(builtins, mathematics, angles, {linear, sqrtQ}),
        rational(Rational{BigInt{4}} * a));
    if (!discriminant.isZero()) {
        Expr logArgument = add(builtins, mathematics, angles, {
            multiply(builtins, mathematics, angles,
                {integer(2), sqrtA, sqrtQ}),
            linear});
        Expr logCoefficient = divide(builtins, mathematics, angles,
            rational(-discriminant),
            multiply(builtins, mathematics, angles,
                {integer(8), rational(a), sqrtA}));
        j = add(builtins, mathematics, angles, {
            std::move(j),
            multiply(builtins, mathematics, angles,
                {std::move(logCoefficient), call(builtins, BuiltinId::Log, {std::move(logArgument)})})});
    }

    // 2t = q'(t)/a - b/a。
    Expr primitiveInT = add(builtins, mathematics, angles, {
        multiply(builtins, mathematics, angles, {
            rational(Rational{BigInt{2}} / (Rational{BigInt{3}} * a)),
            q, sqrtQ}),
        multiply(builtins, mathematics, angles, {
            rational(-b / a), std::move(j)})});

    const Expr rootX = call(builtins, BuiltinId::Sqrt, {Expr{variable}});
    Expr result = substituteSymbol(primitiveInT, variable, rootX);
    return fullSimplify(std::move(result), builtins, mathematics, angles);
}

[[nodiscard]] std::optional<Expr> tryQuadraticInverseSqrt(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    Expr numerator = integer(1);
    std::optional<Expr> radicand;
    if (isHead(expression, builtins, BuiltinId::Divide)
        && expression.asCall().arguments.size() == 2
        && !containsVariable(expression.asCall().arguments[0], variable)
        && isHead(expression.asCall().arguments[1], builtins, BuiltinId::Sqrt)
        && expression.asCall().arguments[1].asCall().arguments.size() == 1) {
        numerator = expression.asCall().arguments[0];
        radicand = expression.asCall().arguments[1].asCall().arguments[0];
    }
    else if (isHead(expression, builtins, BuiltinId::Power)
        && expression.asCall().arguments.size() == 2
        && expression::exact::realRational(expression.asCall().arguments[1])
            == Rational{BigInt{-1}, BigInt{2}}) {
        radicand = expression.asCall().arguments[0];
    }
    else {
        return std::nullopt;
    }

    const auto coefficients = exactQuadraticCoefficients(*radicand, variable, builtins);
    if (!coefficients || (*coefficients)[2].isZero())
        return std::nullopt;

    const Rational a = (*coefficients)[2];
    const Rational discriminant = (*coefficients)[1] * (*coefficients)[1]
        - Rational{BigInt{4}} * a * (*coefficients)[0];
    Expr linear = quadraticLinearNumerator(
        *coefficients, variable, builtins, mathematics, angles);

    if (a > Rational{BigInt{0}} && discriminant < Rational{BigInt{0}}) {
        Expr scale = call(builtins, BuiltinId::Sqrt, {rational(-discriminant)});
        Expr argument = divide(
            builtins, mathematics, angles, std::move(linear), std::move(scale));
        Expr leadingRoot = call(builtins, BuiltinId::Sqrt, {rational(a)});
        return multiply(builtins, mathematics, angles, {
            std::move(numerator),
            divide(builtins, mathematics, angles,
                call(builtins, BuiltinId::Asinh, {std::move(argument)}),
                std::move(leadingRoot))});
    }
    if (a > Rational{BigInt{0}} && discriminant > Rational{BigInt{0}}) {
        // 実根を持つ正leading quadratic。大域的なsqrt因数分解は行わず、
        // principal式の局所原始函数候補を直接作り、Dによるexact検証に通す。
        Expr sqrtA = call(builtins, BuiltinId::Sqrt, {rational(a)});
        Expr inner = add(builtins, mathematics, angles, {
            multiply(builtins, mathematics, angles, {
                sqrtA, call(builtins, BuiltinId::Sqrt, {*radicand})}),
            multiply(builtins, mathematics, angles, {rational(a), Expr{variable}}),
            rational((*coefficients)[1] / Rational{BigInt{2}})});
        Expr candidate = multiply(builtins, mathematics, angles, {
            numerator,
            divide(builtins, mathematics, angles,
                call(builtins, BuiltinId::Log, {std::move(inner)}), sqrtA)});
        // これはsqrt因数分解ではなく、quadratic completionから直接得られる
        // principal式の局所原始函数。共通解析領域上の代表元として採用する。
        return candidate;
    }
    if (a < Rational{BigInt{0}} && discriminant > Rational{BigInt{0}}) {
        Expr scale = call(builtins, BuiltinId::Sqrt, {rational(discriminant)});
        linear = negate(builtins, mathematics, angles, std::move(linear));
        Expr argument = divide(
            builtins, mathematics, angles, std::move(linear), std::move(scale));
        Expr leadingRoot = call(builtins, BuiltinId::Sqrt, {rational(-a)});
        Expr coefficient = divide(builtins, mathematics, angles,
            radiansPerInverseAngleUnit(builtins, mathematics, angles),
            std::move(leadingRoot));
        return multiply(builtins, mathematics, angles, {
            std::move(numerator), std::move(coefficient),
            call(builtins, BuiltinId::Asin, {std::move(argument)})});
    }
    return std::nullopt;
}

// exact Rational係数の二次式 q(x)=a x^2+b x+c に対する sqrt[q(x)] の局所原始函数。
// 逆平方根は以前から扱えていたが、sqrt[q] 本体が未実装だったため
// sqrt[4-x^2], sqrt[x^2+4], sqrt[x^2-4] が不自然に未評価で残っていた。
// principal sqrt/log/asin の大域的な恒等変形は行わず、標準の平方完成公式から
// primitiveを直接構成する。
[[nodiscard]] std::optional<Expr> tryQuadraticSquareRoot(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    if (!isHead(expression, builtins, BuiltinId::Sqrt)
        || expression.asCall().arguments.size() != 1)
        return std::nullopt;

    const Expr& radicand = expression.asCall().arguments[0];
    const auto coefficients = exactQuadraticCoefficients(radicand, variable, builtins);
    if (!coefficients || (*coefficients)[2].isZero())
        return std::nullopt;

    const Rational c = (*coefficients)[0];
    const Rational b = (*coefficients)[1];
    const Rational a = (*coefficients)[2];
    const Rational discriminant = b * b - Rational{BigInt{4}} * a * c;
    Expr sqrtQ = call(builtins, BuiltinId::Sqrt, {radicand});
    Expr linear = quadraticLinearNumerator(
        *coefficients, variable, builtins, mathematics, angles);
    Expr algebraic = divide(builtins, mathematics, angles,
        multiply(builtins, mathematics, angles, {linear, sqrtQ}),
        rational(Rational{BigInt{4}} * a));

    if (a > Rational{BigInt{0}}) {
        if (discriminant.isZero())
            return algebraic;

        Expr sqrtA = call(builtins, BuiltinId::Sqrt, {rational(a)});
        Expr logArgument = add(builtins, mathematics, angles, {
            multiply(builtins, mathematics, angles,
                {integer(2), sqrtA, sqrtQ}),
            linear});
        Expr logCoefficient = divide(builtins, mathematics, angles,
            rational(-discriminant),
            multiply(builtins, mathematics, angles,
                {integer(8), rational(a), sqrtA}));
        return add(builtins, mathematics, angles, {
            std::move(algebraic),
            multiply(builtins, mathematics, angles, {
                std::move(logCoefficient),
                call(builtins, BuiltinId::Log, {std::move(logArgument)})})});
    }

    if (a < Rational{BigInt{0}} && discriminant > Rational{BigInt{0}}) {
        Expr scale = call(builtins, BuiltinId::Sqrt, {rational(discriminant)});
        Expr argument = divide(builtins, mathematics, angles,
            negate(builtins, mathematics, angles, linear), scale);
        Expr coefficient = divide(builtins, mathematics, angles,
            multiply(builtins, mathematics, angles, {
                rational(-discriminant),
                radiansPerInverseAngleUnit(builtins, mathematics, angles)}),
            multiply(builtins, mathematics, angles, {
                integer(8), rational(a),
                call(builtins, BuiltinId::Sqrt, {rational(-a)})}));
        return add(builtins, mathematics, angles, {
            std::move(algebraic),
            multiply(builtins, mathematics, angles, {
                std::move(coefficient), call(builtins, BuiltinId::Asin, {std::move(argument)})})});
    }
    return std::nullopt;
}

struct TrigArgument final {
    Expr argument;
    Expr scale;
    Expr inverseScale;
};

[[nodiscard]] std::optional<mathematics::AngleUnit> explicitAngleUnit(
    const Expr& expression,
    const evaluation::BuiltinRegistry& builtins) {
    if (!isHead(expression, builtins, BuiltinId::UnitApplied))
        return std::nullopt;
    const auto& a = expression.asCall().arguments;
    if (a.size() != 2 || !a[1].isString())
        return std::nullopt;
    return mathematics::AngleSemantics::parseUnit(a[1].asString());
}

[[nodiscard]] Expr directTrigScale(
    mathematics::AngleUnit unit,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    switch (unit) {
    case mathematics::AngleUnit::Radian:
        return integer(1);
    case mathematics::AngleUnit::Degree:
        return divide(builtins, mathematics, angles, pi(mathematics), integer(180));
    case mathematics::AngleUnit::Gradian:
        return divide(builtins, mathematics, angles, pi(mathematics), integer(200));
    }
    return integer(1);
}

[[nodiscard]] Expr directTrigInverseScale(
    mathematics::AngleUnit unit,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    switch (unit) {
    case mathematics::AngleUnit::Radian:
        return integer(1);
    case mathematics::AngleUnit::Degree:
        return divide(builtins, mathematics, angles, integer(180), pi(mathematics));
    case mathematics::AngleUnit::Gradian:
        return divide(builtins, mathematics, angles, integer(200), pi(mathematics));
    }
    return integer(1);
}

[[nodiscard]] TrigArgument trigArgument(
    const Expr& source,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    mathematics::AngleUnit unit = angles.defaultUnit();
    Expr argument = source;
    if (const auto explicitUnit = explicitAngleUnit(source, builtins)) {
        unit = *explicitUnit;
        argument = source.asCall().arguments[0];
    }
    return TrigArgument{
        std::move(argument),
        directTrigScale(unit, builtins, mathematics, angles),
        directTrigInverseScale(unit, builtins, mathematics, angles)};
}



[[nodiscard]] std::optional<Expr> integrateHighDegreePolynomialTimesTrigHyperbolic(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    if (!isHead(expression, builtins, BuiltinId::Multiply))
        return std::nullopt;

    const Expr* function = nullptr;
    BuiltinId id = BuiltinId::Sin;
    std::vector<Expr> polynomialFactors;
    for (const Expr& factor : expression.asCall().arguments) {
        if (factor.isCall() && factor.asCall().arguments.size() == 1) {
            const auto* definition = builtins.find(factor.asCall().head);
            if (definition && (definition->id == BuiltinId::Sin
                    || definition->id == BuiltinId::Cos
                    || definition->id == BuiltinId::Sinh
                    || definition->id == BuiltinId::Cosh)) {
                if (function)
                    return std::nullopt;
                function = &factor;
                id = definition->id;
                continue;
            }
        }
        polynomialFactors.push_back(factor);
    }
    if (!function || polynomialFactors.empty())
        return std::nullopt;

    Expr polynomialExpression = polynomialFactors.size() == 1
        ? polynomialFactors.front()
        : call(builtins, BuiltinId::Multiply, std::move(polynomialFactors));
    const auto polynomial = toRationalPolynomial(
        polynomialExpression, variable, builtins, PolynomialConversionOptions{4096, 4096});
    if (!polynomial || polynomial->degree() < 12)
        return std::nullopt;
    evaluation::consumeEvaluationBudget(
        evaluation::EvaluationResource::IntegrationCandidate, polynomial->degree() + 1);

    Expr source = function->asCall().arguments[0];
    Rational rate{BigInt{0}};
    if (id == BuiltinId::Sin || id == BuiltinId::Cos) {
        const TrigArgument info = trigArgument(source, builtins, mathematics, angles);
        const auto scale = expression::exact::realRational(info.scale);
        const auto affine = toRationalPolynomial(
            info.argument, variable, builtins, PolynomialConversionOptions{2, 16});
        if (!scale || !affine || affine->degree() != 1)
            return std::nullopt;
        rate = *scale * affine->coefficient(1);
    }
    else {
        const auto affine = toRationalPolynomial(
            source, variable, builtins, PolynomialConversionOptions{2, 16});
        if (!affine || affine->degree() != 1)
            return std::nullopt;
        rate = affine->coefficient(1);
    }
    if (rate.isZero())
        return std::nullopt;

    std::vector<Rational> first(polynomial->degree() + 1, Rational{BigInt{0}});
    std::vector<Rational> second(polynomial->degree() + 1, Rational{BigInt{0}});
    Rational nextFirst{BigInt{0}};
    Rational nextSecond{BigInt{0}};
    for (std::size_t index = polynomial->degree() + 1; index-- > 0;) {
        const Rational derivativeFirst = index < polynomial->degree()
            ? Rational{BigInt::fromUnsigned(index + 1)} * nextFirst
            : Rational{BigInt{0}};
        const Rational derivativeSecond = index < polynomial->degree()
            ? Rational{BigInt::fromUnsigned(index + 1)} * nextSecond
            : Rational{BigInt{0}};
        const Rational target = polynomial->coefficient(index);
        if (id == BuiltinId::Sin) {
            second[index] = (derivativeFirst - target) / rate;
            first[index] = -derivativeSecond / rate;
        }
        else if (id == BuiltinId::Cos) {
            second[index] = derivativeFirst / rate;
            first[index] = (target - derivativeSecond) / rate;
        }
        else if (id == BuiltinId::Sinh) {
            second[index] = (target - derivativeFirst) / rate;
            first[index] = -derivativeSecond / rate;
        }
        else {
            second[index] = -derivativeFirst / rate;
            first[index] = (target - derivativeSecond) / rate;
        }
        nextFirst = first[index];
        nextSecond = second[index];
    }

    const BuiltinId firstId = id == BuiltinId::Cos ? BuiltinId::Sin
        : id == BuiltinId::Cosh ? BuiltinId::Sinh : id;
    const BuiltinId secondId = id == BuiltinId::Sin ? BuiltinId::Cos
        : id == BuiltinId::Cos ? BuiltinId::Cos
        : id == BuiltinId::Sinh ? BuiltinId::Cosh : BuiltinId::Cosh;
    // firstとsecondは，それぞれsin/cosまたはsinh/coshの係数である。
    const BuiltinId actualFirstId = (id == BuiltinId::Sin || id == BuiltinId::Cos)
        ? BuiltinId::Sin : BuiltinId::Sinh;
    const BuiltinId actualSecondId = (id == BuiltinId::Sin || id == BuiltinId::Cos)
        ? BuiltinId::Cos : BuiltinId::Cosh;
    static_cast<void>(firstId);
    static_cast<void>(secondId);
    Expr firstPolynomial = polynomialToExpandedExpr(
        RationalPolynomial{std::move(first)}, variable, builtins);
    Expr secondPolynomial = polynomialToExpandedExpr(
        RationalPolynomial{std::move(second)}, variable, builtins);
    Expr firstFunction = call(builtins, actualFirstId, {source});
    Expr secondFunction = call(builtins, actualSecondId, {source});
    return add(builtins, mathematics, angles, {
        multiply(builtins, mathematics, angles, {
            std::move(firstPolynomial), std::move(firstFunction)}),
        multiply(builtins, mathematics, angles, {
            std::move(secondPolynomial), std::move(secondFunction)})});
}

[[nodiscard]] std::optional<Expr> integrateSineCosineOverArgument(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    if (!isHead(expression, builtins, BuiltinId::Divide)
        || expression.asCall().arguments.size() != 2)
        return std::nullopt;

    const auto& quotient = expression.asCall().arguments;
    if (!quotient[0].isCall() || quotient[0].asCall().arguments.size() != 1)
        return std::nullopt;
    const auto* definition = builtins.find(quotient[0].asCall().head);
    if (!definition
        || (definition->id != BuiltinId::Sin && definition->id != BuiltinId::Cos))
        return std::nullopt;

    // sin(u)/u と cos(u)/u の核は，角度単位をRadianへ正規化したSi/Ciで閉じる。
    // u'が定数の場合だけ採用し，非線形uでは余分な1/u'を記号的に持ち込まない。
    const TrigArgument info = trigArgument(
        quotient[0].asCall().arguments[0], builtins, mathematics, angles);
    if (quotient[1] != info.argument)
        return std::nullopt;

    Expr du = simplify(
        differentiateExpression(info.argument, variable, builtins, mathematics, angles),
        builtins, mathematics, angles);
    if (containsVariable(du, variable) || !provablyNonZero(du, builtins, mathematics))
        return std::nullopt;

    Expr radians = multiply(
        builtins, mathematics, angles, {info.scale, info.argument});
    Expr primitive = call(builtins,
        definition->id == BuiltinId::Sin
            ? BuiltinId::SineIntegralSi
            : BuiltinId::CosineIntegralCi,
        {std::move(radians)});
    return divide(
        builtins, mathematics, angles, std::move(primitive), std::move(du));
}

struct EllipticTrigKernel final {
    Expr parameter;
    Expr sourceArgument;
};

[[nodiscard]] std::optional<EllipticTrigKernel> matchOneMinusParameterSinSquared(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins) {
    if (!isHead(expression, builtins, BuiltinId::Subtract)
        || expression.asCall().arguments.size() != 2
        || !isOne(expression.asCall().arguments[0]))
        return std::nullopt;

    const Expr& term = expression.asCall().arguments[1];
    std::vector<std::pair<Expr, Expr>> candidates;
    if (isHead(term, builtins, BuiltinId::Multiply)
        && term.asCall().arguments.size() == 2) {
        const auto& factors = term.asCall().arguments;
        candidates.emplace_back(factors[0], factors[1]);
        candidates.emplace_back(factors[1], factors[0]);
    }
    else if (isHead(term, builtins, BuiltinId::Divide)
        && term.asCall().arguments.size() == 2
        && !containsVariable(term.asCall().arguments[1], variable)) {
        candidates.emplace_back(
            Expr::call(builtins.symbol(BuiltinId::Divide), {
                integer(1), term.asCall().arguments[1]}),
            term.asCall().arguments[0]);
    }
    else {
        candidates.emplace_back(integer(1), term);
    }

    for (const auto& [parameter, sinePower] : candidates) {
        if (containsVariable(parameter, variable)
            || !isHead(sinePower, builtins, BuiltinId::Power)
            || sinePower.asCall().arguments.size() != 2)
            continue;
        const auto exponent = expression::exact::realRational(sinePower.asCall().arguments[1]);
        if (!exponent || *exponent != Rational{BigInt{2}})
            continue;
        const Expr& sine = sinePower.asCall().arguments[0];
        if (!isHead(sine, builtins, BuiltinId::Sin)
            || sine.asCall().arguments.size() != 1)
            continue;
        return EllipticTrigKernel{parameter, sine.asCall().arguments[0]};
    }
    return std::nullopt;
}

[[nodiscard]] std::optional<Expr> integrateEllipticTrigKernel(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    BuiltinId target = BuiltinId::EllipticF;
    Expr characteristic = integer(0);
    const Expr* radicand = nullptr;
    std::optional<EllipticTrigKernel> matched;

    if (isHead(expression, builtins, BuiltinId::Sqrt)
        && expression.asCall().arguments.size() == 1) {
        target = BuiltinId::EllipticE;
        radicand = &expression.asCall().arguments[0];
        matched = matchOneMinusParameterSinSquared(*radicand, variable, builtins);
    }
    else if (isHead(expression, builtins, BuiltinId::Divide)
        && expression.asCall().arguments.size() == 2
        && isOne(expression.asCall().arguments[0])) {
        const Expr& denominator = expression.asCall().arguments[1];
        if (isHead(denominator, builtins, BuiltinId::Sqrt)
            && denominator.asCall().arguments.size() == 1) {
            target = BuiltinId::EllipticF;
            radicand = &denominator.asCall().arguments[0];
            matched = matchOneMinusParameterSinSquared(*radicand, variable, builtins);
        }
        else if (isHead(denominator, builtins, BuiltinId::Multiply)) {
            const auto& factors = denominator.asCall().arguments;
            if (factors.size() == 2) {
                for (std::size_t rootIndex = 0; rootIndex < 2; ++rootIndex) {
                    const Expr& root = factors[rootIndex];
                    if (!isHead(root, builtins, BuiltinId::Sqrt)
                        || root.asCall().arguments.size() != 1)
                        continue;
                    auto mKernel = matchOneMinusParameterSinSquared(
                        root.asCall().arguments[0], variable, builtins);
                    auto nKernel = matchOneMinusParameterSinSquared(
                        factors[1 - rootIndex], variable, builtins);
                    if (mKernel && nKernel
                        && mKernel->sourceArgument == nKernel->sourceArgument) {
                        target = BuiltinId::EllipticPi;
                        matched = std::move(mKernel);
                        characteristic = std::move(nKernel->parameter);
                        break;
                    }
                }
            }
        }
    }
    if (!matched)
        return std::nullopt;

    TrigArgument info = trigArgument(
        matched->sourceArgument, builtins, mathematics, angles);
    Expr du = differentiateExpression(info.argument, variable, builtins, mathematics, angles);
    if (containsVariable(du, variable) || !provablyNonZero(du, builtins, mathematics))
        return std::nullopt;

    Expr amplitude = isOne(info.scale)
        ? info.argument
        : multiply(builtins, mathematics, angles, {info.scale, info.argument});
    Expr primitive = target == BuiltinId::EllipticPi
        ? call(builtins, target, {
            std::move(characteristic), std::move(amplitude), matched->parameter})
        : call(builtins, target, {std::move(amplitude), matched->parameter});
    return multiply(builtins, mathematics, angles, {
        std::move(info.inverseScale),
        divide(builtins, mathematics, angles, std::move(primitive), std::move(du))});
}

[[nodiscard]] std::optional<std::uint64_t> negativeIntegerMagnitude(const Expr& expression) {
    const auto value = expression::exact::realRational(expression);
    if (!value || !value->isInteger() || !value->numerator().isNegative())
        return std::nullopt;
    return numeric::tryToUint64(-value->numerator());
}

[[nodiscard]] std::optional<std::uint64_t> positiveIntegerMagnitude(const Expr& expression) {
    const auto value = expression::exact::realRational(expression);
    if (!value || !value->isInteger() || !value->numerator().isPositive())
        return std::nullopt;
    return numeric::tryToUint64(value->numerator());
}

[[nodiscard]] std::optional<Expr> integrateReciprocalTrigPower(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    if (!isHead(expression, builtins, BuiltinId::Power)
        || expression.asCall().arguments.size() != 2)
        return std::nullopt;

    const auto& powerArguments = expression.asCall().arguments;
    const auto order = negativeIntegerMagnitude(powerArguments[1]);
    if (!order || *order == 0
        || *order >= static_cast<std::uint64_t>(std::numeric_limits<std::size_t>::max()))
        return std::nullopt;

    const Expr& base = powerArguments[0];
    if (!base.isCall() || base.asCall().arguments.size() != 1)
        return std::nullopt;
    const auto* definition = builtins.find(base.asCall().head);
    if (!definition || (definition->id != BuiltinId::Sin && definition->id != BuiltinId::Cos))
        return std::nullopt;

    const Expr& sourceArgument = base.asCall().arguments[0];
    TrigArgument info = trigArgument(sourceArgument, builtins, mathematics, angles);
    Expr du = differentiateExpression(info.argument, variable, builtins, mathematics, angles);
    if (containsVariable(du, variable) || !provablyNonZero(du, builtins, mathematics))
        return std::nullopt;
    Expr inverseScale = divide(
        builtins, mathematics, angles, std::move(info.inverseScale), std::move(du));

    // reduction formulaの仕事量は冪指数にほぼ線形なので，固定次数ではなく
    // request-scoped integration budgetで制御する。
    evaluation::consumeEvaluationBudget(
        evaluation::EvaluationResource::IntegrationCandidate,
        static_cast<std::size_t>(*order));

    const bool sine = definition->id == BuiltinId::Sin;
    const BuiltinId reciprocalId = sine ? BuiltinId::Csc : BuiltinId::Sec;
    const BuiltinId companionId = sine ? BuiltinId::Cot : BuiltinId::Tan;
    const auto same = [&](BuiltinId id) { return call(builtins, id, {sourceArgument}); };

    // 旧実装ではPowerの一般ruleが base'=const の場合しか扱えず、sin[2x]^-2 は
    // base'=2 cos[2x] が変数依存なので未評価だった。負整数冪はcsc/secの標準漸化式として
    // MathKnowledge化し、-2だけの個別hackではなく -1..-256 を同じ規則で扱う。
    std::vector<std::optional<Expr>> primitives(static_cast<std::size_t>(*order) + 1);
    if (sine) {
        primitives[1] = negate(builtins, mathematics, angles,
            call(builtins, BuiltinId::Log, {
                add(builtins, mathematics, angles, {same(BuiltinId::Csc), same(BuiltinId::Cot)})}));
        if (*order >= 2)
            primitives[2] = negate(builtins, mathematics, angles, same(BuiltinId::Cot));
    }
    else {
        primitives[1] = call(builtins, BuiltinId::Log, {
            add(builtins, mathematics, angles, {same(BuiltinId::Sec), same(BuiltinId::Tan)})});
        if (*order >= 2)
            primitives[2] = same(BuiltinId::Tan);
    }

    for (std::uint64_t n = 3; n <= *order; ++n) {
        Expr reciprocalPower = n == 2
            ? same(reciprocalId)
            : power(builtins, mathematics, angles, same(reciprocalId),
                integer(static_cast<std::int64_t>(n - 2)));
        Expr boundary = multiply(builtins, mathematics, angles,
            {std::move(reciprocalPower), same(companionId)});
        if (sine)
            boundary = negate(builtins, mathematics, angles, std::move(boundary));
        boundary = divide(builtins, mathematics, angles,
            std::move(boundary), integer(static_cast<std::int64_t>(n - 1)));
        Expr recurrence = multiply(builtins, mathematics, angles, {
            rational(Rational{BigInt::fromUnsigned(n - 2), BigInt::fromUnsigned(n - 1)}),
            *primitives[static_cast<std::size_t>(n - 2)]});
        primitives[static_cast<std::size_t>(n)] = add(
            builtins, mathematics, angles, {std::move(boundary), std::move(recurrence)});
    }

    return multiply(builtins, mathematics, angles, {
        std::move(inverseScale), *primitives[static_cast<std::size_t>(*order)]});
}


[[nodiscard]] std::optional<Expr> integrateDirectTrigPower(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    if (!isHead(expression, builtins, BuiltinId::Power)
        || expression.asCall().arguments.size() != 2)
        return std::nullopt;

    const auto& a = expression.asCall().arguments;
    const auto order = positiveIntegerMagnitude(a[1]);
    if (!order || *order < 2
        || *order >= static_cast<std::uint64_t>(std::numeric_limits<std::size_t>::max()))
        return std::nullopt;
    const Expr& base = a[0];
    if (!base.isCall() || base.asCall().arguments.size() != 1)
        return std::nullopt;
    const auto* definition = builtins.find(base.asCall().head);
    if (!definition)
        return std::nullopt;

    const BuiltinId id = definition->id;
    const bool directSinCos = id == BuiltinId::Sin || id == BuiltinId::Cos;
    if (!directSinCos
        && id != BuiltinId::Tan && id != BuiltinId::Cot
        && id != BuiltinId::Sec && id != BuiltinId::Csc)
        return std::nullopt;
    // 256次以下のsin/cos冪は既存の有限Fourier形の方が平坦なのでそちらを維持する。
    if (directSinCos && *order <= 256)
        return std::nullopt;

    const Expr& sourceArgument = base.asCall().arguments[0];
    TrigArgument info = trigArgument(sourceArgument, builtins, mathematics, angles);
    Expr du = differentiateExpression(info.argument, variable, builtins, mathematics, angles);
    if (containsVariable(du, variable) || !provablyNonZero(du, builtins, mathematics))
        return std::nullopt;
    Expr inverseScale = divide(
        builtins, mathematics, angles, std::move(info.inverseScale), std::move(du));

    // こちらも漸化式の反復回数を統一budgetへ課し，256という古いpolicy上限を持たない。
    evaluation::consumeEvaluationBudget(
        evaluation::EvaluationResource::IntegrationCandidate,
        static_cast<std::size_t>(*order));

    const auto same = [&](BuiltinId function) {
        return call(builtins, function, {sourceArgument});
    };

    std::vector<std::optional<Expr>> primitives(static_cast<std::size_t>(*order) + 1);
    if (directSinCos) {
        const bool sine = id == BuiltinId::Sin;
        const BuiltinId companion = sine ? BuiltinId::Cos : BuiltinId::Sin;
        // I_n = boundary_n + (n-1)/n I_(n-2) を入れ子ASTのまま構築すると，
        // n=257でmaterialization後の再簡約・formatter走査が二次的に膨らむ。
        // 同じ漸化式をexact Rational係数へ畳み込み，O(n)個の平坦な和を一度だけ作る。
        // これにより数学的な標準reduction formulaは変えず，256→257の表現上の崖を除く。
        std::vector<Expr> terms;
        terms.reserve(static_cast<std::size_t>(*order / 2 + 1));
        Rational recurrenceCoefficient{BigInt{1}};
        for (std::uint64_t n = *order; n >= 2; n -= 2) {
            Rational coefficient = recurrenceCoefficient
                / Rational{BigInt::fromUnsigned(n)};
            if (sine)
                coefficient = -coefficient;

            terms.push_back(multiply(builtins, mathematics, angles, {
                rational(std::move(coefficient)),
                power(builtins, mathematics, angles, same(id),
                    integer(static_cast<std::int64_t>(n - 1))),
                same(companion)}));
            recurrenceCoefficient *= Rational{
                BigInt::fromUnsigned(n - 1), BigInt::fromUnsigned(n)};
        }

        Expr basePrimitive = (*order & 1U) == 0
            ? sourceArgument
            : (sine
                ? negate(builtins, mathematics, angles, same(companion))
                : same(companion));
        terms.push_back(multiply(builtins, mathematics, angles, {
            rational(std::move(recurrenceCoefficient)), std::move(basePrimitive)}));

        return multiply(builtins, mathematics, angles, {
            std::move(inverseScale),
            add(builtins, mathematics, angles, std::move(terms))});
    }
    else if (id == BuiltinId::Tan || id == BuiltinId::Cot) {
        primitives[0] = sourceArgument;
        primitives[1] = id == BuiltinId::Tan
            ? negate(builtins, mathematics, angles,
                call(builtins, BuiltinId::Log, {same(BuiltinId::Cos)}))
            : call(builtins, BuiltinId::Log, {same(BuiltinId::Sin)});

        // tan^n = tan^(n-2)(sec^2-1),
        // cot^n = cot^(n-2)(csc^2-1) を使う標準漸化式。
        for (std::uint64_t n = 2; n <= *order; ++n) {
            Expr boundary = power(builtins, mathematics, angles, same(id),
                integer(static_cast<std::int64_t>(n - 1)));
            boundary = divide(builtins, mathematics, angles,
                std::move(boundary), integer(static_cast<std::int64_t>(n - 1)));
            if (id == BuiltinId::Cot)
                boundary = negate(builtins, mathematics, angles, std::move(boundary));
            primitives[static_cast<std::size_t>(n)] = subtract(
                builtins, mathematics, angles,
                std::move(boundary), *primitives[static_cast<std::size_t>(n - 2)]);
        }
    }
    else {
        const bool secant = id == BuiltinId::Sec;
        const BuiltinId companion = secant ? BuiltinId::Tan : BuiltinId::Cot;
        primitives[1] = secant
            ? call(builtins, BuiltinId::Log, {
                add(builtins, mathematics, angles, {same(BuiltinId::Sec), same(BuiltinId::Tan)})})
            : negate(builtins, mathematics, angles,
                call(builtins, BuiltinId::Log, {
                    add(builtins, mathematics, angles, {same(BuiltinId::Csc), same(BuiltinId::Cot)})}));
        primitives[2] = secant ? same(BuiltinId::Tan)
            : negate(builtins, mathematics, angles, same(BuiltinId::Cot));

        // sec/cscの標準 reduction formula。既存 sin^-n/cos^-n と同じ数学Knowledgeを
        // 直接函数表記にも適用し、sec^3/csc^3 を個別表で持たない。
        for (std::uint64_t n = 3; n <= *order; ++n) {
            Expr reciprocalPower = power(builtins, mathematics, angles, same(id),
                integer(static_cast<std::int64_t>(n - 2)));
            Expr boundary = multiply(builtins, mathematics, angles,
                {std::move(reciprocalPower), same(companion)});
            if (!secant)
                boundary = negate(builtins, mathematics, angles, std::move(boundary));
            boundary = divide(builtins, mathematics, angles,
                std::move(boundary), integer(static_cast<std::int64_t>(n - 1)));
            Expr recurrence = multiply(builtins, mathematics, angles, {
                rational(Rational{BigInt::fromUnsigned(n - 2), BigInt::fromUnsigned(n - 1)}),
                *primitives[static_cast<std::size_t>(n - 2)]});
            primitives[static_cast<std::size_t>(n)] = add(
                builtins, mathematics, angles, {std::move(boundary), std::move(recurrence)});
        }
    }

    return multiply(builtins, mathematics, angles, {
        std::move(inverseScale), *primitives[static_cast<std::size_t>(*order)]});
}


[[nodiscard]] std::optional<Expr> integrateAffineTrigRationalPower2F1(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    const Expr* base = nullptr;
    std::optional<Rational> exponent;
    if (isHead(expression, builtins, BuiltinId::Sqrt)
        && expression.asCall().arguments.size() == 1) {
        base = &expression.asCall().arguments[0];
        exponent = Rational{BigInt{1}, BigInt{2}};
    }
    else if (isHead(expression, builtins, BuiltinId::Power)
        && expression.asCall().arguments.size() == 2) {
        const auto& arguments = expression.asCall().arguments;
        base = &arguments[0];
        exponent = expression::exact::realRational(arguments[1]);
    }
    if (!base || !exponent || exponent->isInteger()
        || !base->isCall() || base->asCall().arguments.size() != 1)
        return std::nullopt;

    const auto* definition = builtins.find(base->asCall().head);
    if (!definition
        || (definition->id != BuiltinId::Sin && definition->id != BuiltinId::Cos))
        return std::nullopt;

    const Expr& sourceArgument = base->asCall().arguments[0];
    TrigArgument info = trigArgument(sourceArgument, builtins, mathematics, angles);
    Expr du = simplify(
        differentiateExpression(info.argument, variable, builtins, mathematics, angles),
        builtins, mathematics, angles);
    // 記号aを含むa*x+bも一般位置a!=0として扱う。a=0という退化値ではなく，
    // xへの依存が残る非affine argumentとexact zeroだけを拒否する。
    if (containsVariable(du, variable) || isZero(du))
        return std::nullopt;

    const std::size_t exponentBits = exponent->numerator().bitLength()
        + exponent->denominator().bitLength();
    evaluation::consumeEvaluationBudget(
        evaluation::EvaluationResource::IntegrationCandidate, exponentBits + 1);

    const Rational parameter =
        (Rational{BigInt{1}} - *exponent) / Rational{BigInt{2}};
    const BuiltinId companionId = definition->id == BuiltinId::Sin
        ? BuiltinId::Cos : BuiltinId::Sin;
    Expr companion = call(builtins, companionId, {sourceArgument});
    Expr hypergeometric = call(builtins, BuiltinId::Hypergeometric2F1, {
        rational(Rational{BigInt{1}, BigInt{2}}),
        rational(parameter),
        rational(Rational{BigInt{3}, BigInt{2}}),
        power(builtins, mathematics, angles, companion, integer(2))});
    Expr primitive = multiply(
        builtins, mathematics, angles, {std::move(companion), std::move(hypergeometric)});
    if (definition->id == BuiltinId::Sin)
        primitive = negate(builtins, mathematics, angles, std::move(primitive));

    // この2F1表示はsin(theta)またはcos(theta)の符号が一定である連結領域上の
    // principal-branch primitiveである。sqrt[sin(theta)]も同じ局所枝規則に含める。
    Expr inverseRate = divide(
        builtins, mathematics, angles, std::move(info.inverseScale), std::move(du));
    return multiply(builtins, mathematics, angles, {
        std::move(inverseRate), std::move(primitive)});
}


[[nodiscard]] std::optional<Expr> integrateQuarticEllipticF(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    const Expr* radicand = nullptr;
    if (isHead(expression, builtins, BuiltinId::Divide)
        && expression.asCall().arguments.size() == 2
        && isOne(expression.asCall().arguments[0])
        && isHead(expression.asCall().arguments[1], builtins, BuiltinId::Sqrt)
        && expression.asCall().arguments[1].asCall().arguments.size() == 1)
        radicand = &expression.asCall().arguments[1].asCall().arguments[0];
    if (!radicand)
        return std::nullopt;

    const auto polynomial = toRationalPolynomial(
        *radicand, variable, builtins, PolynomialConversionOptions{4, 16});
    if (!polynomial || polynomial->degree() != 4
        || polynomial->coefficient(0) != Rational{BigInt{1}}
        || !polynomial->coefficient(1).isZero()
        || !polynomial->coefficient(2).isZero()
        || !polynomial->coefficient(3).isZero()
        || polynomial->coefficient(4) != Rational{BigInt{-1}})
        return std::nullopt;

    // ellipticFのamplitudeはRadian固定。asinのsession角度単位をRadianへ戻す。
    Expr amplitude = call(builtins, BuiltinId::Asin, {Expr{variable}});
    Expr radianScale = radiansPerInverseAngleUnit(builtins, mathematics, angles);
    if (!isOne(radianScale))
        amplitude = multiply(builtins, mathematics, angles, {
            std::move(radianScale), std::move(amplitude)});
    return call(builtins, BuiltinId::EllipticF, {
        std::move(amplitude), integer(-1)});
}

struct RationalMonomialInfo final {
    Rational coefficient{BigInt{1}};
    std::uint64_t degree = 0;
};

[[nodiscard]] std::optional<RationalMonomialInfo> exactRationalMonomial(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    FactorSplit split = splitConstantFactor(
        expression, variable, builtins, mathematics, angles);
    const auto coefficient = expression::exact::realRational(split.constant);
    if (!coefficient)
        return std::nullopt;

    if (isOne(split.dependent))
        return RationalMonomialInfo{*coefficient, 0};
    if (split.dependent.isSymbol()
        && split.dependent.asSymbol().sameIdentity(variable))
        return RationalMonomialInfo{*coefficient, 1};
    if (!isHead(split.dependent, builtins, BuiltinId::Power)
        || split.dependent.asCall().arguments.size() != 2)
        return std::nullopt;
    const auto& arguments = split.dependent.asCall().arguments;
    if (!arguments[0].isSymbol()
        || !arguments[0].asSymbol().sameIdentity(variable))
        return std::nullopt;
    const auto degree = positiveIntegerMagnitude(arguments[1]);
    if (!degree)
        return std::nullopt;
    return RationalMonomialInfo{*coefficient, *degree};
}

struct OnePlusMonomialInfo final {
    Rational beta{BigInt{1}};
    std::uint64_t degree = 0;
};

[[nodiscard]] std::optional<OnePlusMonomialInfo> exactOnePlusMonomial(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    if (!isHead(expression, builtins, BuiltinId::Add)
        || expression.asCall().arguments.size() != 2)
        return std::nullopt;

    const auto& arguments = expression.asCall().arguments;
    const Expr* monomial = nullptr;
    if (isOne(arguments[0]))
        monomial = &arguments[1];
    else if (isOne(arguments[1]))
        monomial = &arguments[0];
    else
        return std::nullopt;

    const auto parsed = exactRationalMonomial(
        *monomial, variable, builtins, mathematics, angles);
    if (!parsed || parsed->degree == 0 || parsed->coefficient.isZero())
        return std::nullopt;
    return OnePlusMonomialInfo{parsed->coefficient, parsed->degree};
}

[[nodiscard]] std::optional<Expr> integrateBinomialPower2F1(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    // ∫x^m(1+beta*x^n)^p dx
    // = x^(m+1)/(m+1) 2F1(-p,(m+1)/n;1+(m+1)/n;-beta*x^n)。
    // ここではmを非負整数monomialに限定し、principal branchの既存binomial ruleを
    // numerator付きへexactに拡張する。
    const Expr* base = nullptr;
    std::optional<Rational> exponent;
    Rational outside{BigInt{1}};
    std::size_t numeratorDegree = 0;

    if (isHead(expression, builtins, BuiltinId::Sqrt)
        && expression.asCall().arguments.size() == 1) {
        base = &expression.asCall().arguments[0];
        exponent = Rational{BigInt{1}, BigInt{2}};
    }
    else if (isHead(expression, builtins, BuiltinId::Power)
        && expression.asCall().arguments.size() == 2) {
        base = &expression.asCall().arguments[0];
        exponent = expression::exact::realRational(expression.asCall().arguments[1]);
    }
    else if (isHead(expression, builtins, BuiltinId::Divide)
        && expression.asCall().arguments.size() == 2) {
        const Expr& numeratorExpr = expression.asCall().arguments[0];
        const Expr& denominator = expression.asCall().arguments[1];
        if (const auto numerator = exactRationalMonomial(
                numeratorExpr, variable, builtins, mathematics, angles)) {
            if (numerator->coefficient.isZero())
                return integer(0);
            if (numerator->degree > std::numeric_limits<std::size_t>::max())
                return std::nullopt;
            numeratorDegree = static_cast<std::size_t>(numerator->degree);
            outside = numerator->coefficient;
        }
        else {
            const auto polynomialNumerator = toRationalPolynomial(
                numeratorExpr, variable, builtins, PolynomialConversionOptions{4096, 8192});
            if (!polynomialNumerator)
                return std::nullopt;
            std::optional<std::size_t> monomialDegree;
            for (std::size_t i = 0; i <= polynomialNumerator->degree(); ++i) {
                if (polynomialNumerator->coefficient(i).isZero())
                    continue;
                if (monomialDegree)
                    return std::nullopt;
                monomialDegree = i;
                outside = polynomialNumerator->coefficient(i);
            }
            if (!monomialDegree)
                return integer(0);
            numeratorDegree = *monomialDegree;
        }

        if (isHead(denominator, builtins, BuiltinId::Sqrt)
            && denominator.asCall().arguments.size() == 1) {
            base = &denominator.asCall().arguments[0];
            exponent = Rational{BigInt{-1}, BigInt{2}};
        }
        else {
            base = &denominator;
            exponent = Rational{BigInt{-1}};
        }
    }
    if (!base || !exponent)
        return std::nullopt;

    Rational beta{BigInt{0}};
    std::uint64_t degree = 0;
    if (const auto binomial = exactOnePlusMonomial(
            *base, variable, builtins, mathematics, angles)) {
        beta = binomial->beta;
        degree = binomial->degree;
    }
    else {
        const auto polynomial = toRationalPolynomial(
            *base, variable, builtins, PolynomialConversionOptions{4096, 8192});
        if (!polynomial || polynomial->degree() < 2
            || polynomial->coefficient(0) != Rational{BigInt{1}})
            return std::nullopt;
        const std::size_t polynomialDegree = polynomial->degree();
        for (std::size_t i = 1; i < polynomialDegree; ++i)
            if (!polynomial->coefficient(i).isZero())
                return std::nullopt;
        beta = polynomial->coefficient(polynomialDegree);
        if (beta.isZero())
            return std::nullopt;
        degree = static_cast<std::uint64_t>(polynomialDegree);
    }

    const BigInt mPlusOne = BigInt::fromUnsigned(numeratorDegree) + BigInt{1};
    const BigInt degreeInteger = BigInt::fromUnsigned(degree);
    const Rational b{mPlusOne, degreeInteger};
    const Rational c = Rational{BigInt{1}} + b;
    Expr xPower = power(builtins, mathematics, angles,
        Expr{variable}, Expr{Number{degreeInteger}});
    Expr z = multiply(builtins, mathematics, angles, {
        rational(-beta), std::move(xPower)});
    Expr leading = divide(builtins, mathematics, angles,
        multiply(builtins, mathematics, angles, {
            rational(outside),
            power(builtins, mathematics, angles, Expr{variable}, Expr{Number{mPlusOne}})}),
        Expr{Number{mPlusOne}});
    return multiply(builtins, mathematics, angles, {
        std::move(leading),
        call(builtins, BuiltinId::Hypergeometric2F1, {
            rational(-*exponent), rational(b), rational(c), std::move(z)})});
}

[[nodiscard]] std::optional<Expr> integrateExponentialMonomial1F1(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    if (!isHead(expression, builtins, BuiltinId::Exp)
        || expression.asCall().arguments.size() != 1)
        return std::nullopt;

    const Expr& exponent = expression.asCall().arguments[0];
    // Multiplyだけを特別扱いしていた旧実装では -x^4 が Negate[Power[...]] のため
    // exp[-x^4] を1F1へ還元できなかった。定数因子分離はNegate/Divideも既に扱えるので、
    // exponent全体へ一律に適用する。
    FactorSplit split = splitConstantFactor(
        exponent, variable, builtins, mathematics, angles);
    if (isOne(split.dependent))
        return std::nullopt;
    Expr coefficient = std::move(split.constant);
    Expr powerExpression = std::move(split.dependent);

    // 旧実装はローカルFactorSplit::dependentへのpointerをifブロック外へ保持していたため、
    // exp[2x^3]のような係数付き指数でdangling pointerとなりsegfaultした。
    // dependent式を値として所有し、以後の解析中に寿命が切れないようにする。
    if (!isHead(powerExpression, builtins, BuiltinId::Power)
        || powerExpression.asCall().arguments.size() != 2)
        return std::nullopt;
    const auto& powerArguments = powerExpression.asCall().arguments;
    if (!powerArguments[0].isSymbol()
        || !powerArguments[0].asSymbol().sameIdentity(variable))
        return std::nullopt;
    const auto order = positiveIntegerMagnitude(powerArguments[1]);
    if (!order || *order < 2)
        return std::nullopt;

    // Gaussian exp[-a x^2] (a>0 exact Rational) は一般1F1より erf を preferred form とする。
    // sqrt[a] はprincipal exact rootで，Dにより元のintegrandへ戻る局所原始函数を構成する。
    if (*order == 2) {
        const auto exactCoefficient = expression::exact::realRational(coefficient);
        if (exactCoefficient && *exactCoefficient < Rational{BigInt{0}}) {
            const Rational positiveScale = -*exactCoefficient;
            Expr sqrtScale = call(builtins, BuiltinId::Sqrt, {rational(positiveScale)});
            Expr argument = multiply(builtins, mathematics, angles,
                {sqrtScale, Expr{variable}});
            Expr numerator = multiply(builtins, mathematics, angles, {
                call(builtins, BuiltinId::Sqrt, {pi(mathematics)}),
                call(builtins, BuiltinId::Erf, {std::move(argument)})});
            Expr denominator = multiply(builtins, mathematics, angles,
                {integer(2), std::move(sqrtScale)});
            return divide(
                builtins, mathematics, angles, std::move(numerator), std::move(denominator));
        }
    }

    // ∫ exp(c x^n) dx = x 1F1(1/n;1+1/n;c x^n)。
    // 右辺はx=0でもentireで、incomplete-Gamma表現の見かけのbranch/holeを持ち込まない。
    const Rational a{BigInt{1}, BigInt::fromUnsigned(*order)};
    const Rational b = Rational{BigInt{1}} + a;
    Expr argument = isOne(coefficient)
        ? powerExpression
        : multiply(builtins, mathematics, angles, {coefficient, powerExpression});
    return multiply(builtins, mathematics, angles, {
        Expr{variable},
        call(builtins, BuiltinId::Hypergeometric1F1,
            {rational(a), rational(b), std::move(argument)})});
}

[[nodiscard]] std::optional<Expr> integrateLogOnePlusMonomialOverX(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    if (!isHead(expression, builtins, BuiltinId::Divide)
        || expression.asCall().arguments.size() != 2)
        return std::nullopt;
    const auto& arguments = expression.asCall().arguments;
    if (!arguments[1].isSymbol()
        || !arguments[1].asSymbol().sameIdentity(variable)
        || !isHead(arguments[0], builtins, BuiltinId::Log)
        || arguments[0].asCall().arguments.size() != 1)
        return std::nullopt;

    const Expr& logarithmArgument = arguments[0].asCall().arguments[0];
    Rational beta{BigInt{0}};
    std::uint64_t degree = 0;
    if (const auto binomial = exactOnePlusMonomial(
            logarithmArgument, variable, builtins, mathematics, angles)) {
        beta = binomial->beta;
        degree = binomial->degree;
    }
    else {
        const auto polynomial = toRationalPolynomial(
            logarithmArgument, variable, builtins,
            PolynomialConversionOptions{4096, 4096});
        if (!polynomial || polynomial->degree() < 1
            || polynomial->coefficient(0) != Rational{BigInt{1}})
            return std::nullopt;
        const std::size_t polynomialDegree = polynomial->degree();
        for (std::size_t i = 1; i < polynomialDegree; ++i)
            if (!polynomial->coefficient(i).isZero())
                return std::nullopt;
        beta = polynomial->coefficient(polynomialDegree);
        if (beta.isZero())
            return std::nullopt;
        degree = static_cast<std::uint64_t>(polynomialDegree);
    }

    const BigInt degreeInteger = BigInt::fromUnsigned(degree);
    Expr xPower = power(builtins, mathematics, angles,
        Expr{variable}, Expr{Number{degreeInteger}});
    Expr z = multiply(builtins, mathematics, angles, {
        rational(-beta), std::move(xPower)});
    Expr dilogarithm = call(builtins, BuiltinId::Polylog, {
        integer(2), std::move(z)});
    return divide(builtins, mathematics, angles,
        negate(builtins, mathematics, angles, std::move(dilogarithm)),
        Expr{Number{degreeInteger}});
}

[[nodiscard]] std::optional<Expr> integrateQuadraticFresnel(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    if (!expression.isCall() || expression.asCall().arguments.size() != 1)
        return std::nullopt;
    const auto* definition = builtins.find(expression.asCall().head);
    if (!definition || (definition->id != BuiltinId::Sin && definition->id != BuiltinId::Cos))
        return std::nullopt;

    const Expr& sourceArgument = expression.asCall().arguments[0];
    TrigArgument info = trigArgument(sourceArgument, builtins, mathematics, angles);

    // Pi*x^2/2 のように二次位相全体へsymbolicな定数scaleが掛かる場合も、
    // polynomial部分だけをRational係数として解析する。旧実装はargument全体を
    // toRationalPolynomialへ渡していたためFresnelの定義形そのものを認識できなかった。
    FactorSplit phaseSplit = splitConstantFactor(
        info.argument, variable, builtins, mathematics, angles);
    Expr phaseScale = std::move(phaseSplit.constant);
    Expr polynomialArgument = std::move(phaseSplit.dependent);
    const mathematics::ValueFacts scaleFacts = mathematics::inferValueFacts(
        phaseScale, builtins, mathematics);
    if (scaleFacts.sign == mathematics::RealSign::Negative) {
        phaseScale = negate(builtins, mathematics, angles, std::move(phaseScale));
        polynomialArgument = negate(
            builtins, mathematics, angles, std::move(polynomialArgument));
    }
    else if (scaleFacts.sign != mathematics::RealSign::Positive && !isOne(phaseScale)) {
        return std::nullopt;
    }

    const auto polynomial = toRationalPolynomial(
        polynomialArgument, variable, builtins, PolynomialConversionOptions{2, 8});
    if (!polynomial || polynomial->degree() != 2 || polynomial->coefficient(2).isZero())
        return std::nullopt;

    const Rational quadratic = polynomial->coefficient(2);
    const Rational linear = polynomial->coefficient(1);
    const Rational constant = polynomial->coefficient(0);
    const bool negative = quadratic < Rational{BigInt{0}};
    const Rational magnitude = negative ? -quadratic : quadratic;

    // q x^2+l x+c = q(x+l/(2q))^2 + c-l^2/(4q)。
    // 旧実装はl=c=0だけを認識していたため、一般的なchirp位相をFresnelへ落とせなかった。
    const Rational shift = linear / (Rational{BigInt{2}} * quadratic);
    const Rational phaseOffset = constant
        - linear * linear / (Rational{BigInt{4}} * quadratic);
    Expr shiftedVariable = shift.isZero()
        ? Expr{variable}
        : add(builtins, mathematics, angles, {Expr{variable}, rational(shift)});

    Expr effectiveMagnitude = multiply(builtins, mathematics, angles,
        {info.scale, phaseScale, rational(magnitude)});
    Expr twoEffective = multiply(builtins, mathematics, angles,
        {integer(2), effectiveMagnitude});
    Expr fresnelScale = call(builtins, BuiltinId::Sqrt, {
        divide(builtins, mathematics, angles, twoEffective, pi(mathematics))});
    Expr fresnelArgument = multiply(builtins, mathematics, angles,
        {fresnelScale, shiftedVariable});
    Expr prefactor = divide(builtins, mathematics, angles, integer(1), fresnelScale);

    Expr cPart = multiply(builtins, mathematics, angles, {
        prefactor, call(builtins, BuiltinId::FresnelC, {fresnelArgument})});
    Expr sPart = multiply(builtins, mathematics, angles, {
        prefactor, call(builtins, BuiltinId::FresnelS, {fresnelArgument})});

    if (phaseOffset.isZero()) {
        if (definition->id == BuiltinId::Cos)
            return cPart;
        return negative
            ? negate(builtins, mathematics, angles, std::move(sPart))
            : std::optional<Expr>{std::move(sPart)};
    }

    // phaseOffsetはinfo.scale適用後のRadian量。session angle modeに再解釈させない。
    Expr delta = multiply(builtins, mathematics, angles,
        {info.scale, phaseScale, rational(phaseOffset)});
    Expr radianDelta = call(builtins, BuiltinId::UnitApplied, {
        std::move(delta), Expr{std::string{"Rad"}}});
    Expr cosDelta = call(builtins, BuiltinId::Cos, {radianDelta});
    Expr sinDelta = call(builtins, BuiltinId::Sin, {radianDelta});

    if (definition->id == BuiltinId::Cos) {
        Expr sineContribution = multiply(
            builtins, mathematics, angles, {std::move(sinDelta), std::move(sPart)});
        if (!negative)
            sineContribution = negate(
                builtins, mathematics, angles, std::move(sineContribution));
        return add(builtins, mathematics, angles, {
            multiply(builtins, mathematics, angles, {std::move(cosDelta), std::move(cPart)}),
            std::move(sineContribution)});
    }

    Expr sineSquareContribution = multiply(
        builtins, mathematics, angles, {std::move(cosDelta), std::move(sPart)});
    if (negative)
        sineSquareContribution = negate(
            builtins, mathematics, angles, std::move(sineSquareContribution));
    return add(builtins, mathematics, angles, {
        multiply(builtins, mathematics, angles, {std::move(sinDelta), std::move(cPart)}),
        std::move(sineSquareContribution)});
}

[[nodiscard]] Expr doubledTrigArgument(
    const Expr& source,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    if (isHead(source, builtins, BuiltinId::UnitApplied)
        && source.asCall().arguments.size() == 2) {
        return call(builtins, BuiltinId::UnitApplied, {
            multiply(builtins, mathematics, angles,
                {integer(2), source.asCall().arguments[0]}),
            source.asCall().arguments[1]});
    }
    return multiply(builtins, mathematics, angles, {integer(2), source});
}

[[nodiscard]] std::optional<Expr> rewriteSquareIdentity(
    const Expr& expression,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    if (!isHead(expression, builtins, BuiltinId::Power)
        || expression.asCall().arguments.size() != 2
        || expression::exact::realRational(expression.asCall().arguments[1]) != Rational{BigInt{2}})
        return std::nullopt;

    const Expr& base = expression.asCall().arguments[0];
    if (!base.isCall() || base.asCall().arguments.size() != 1)
        return std::nullopt;
    const auto* definition = builtins.find(base.asCall().head);
    if (!definition)
        return std::nullopt;

    const Expr& u = base.asCall().arguments[0];
    const Expr one = integer(1);
    const Expr two = integer(2);
    const auto squareOf = [&](BuiltinId id) {
        return power(builtins, mathematics, angles,
            call(builtins, id, {u}), two);
    };

    switch (definition->id) {
    case BuiltinId::Sin:
        return divide(builtins, mathematics, angles,
            subtract(builtins, mathematics, angles, one,
                call(builtins, BuiltinId::Cos, {
                    doubledTrigArgument(u, builtins, mathematics, angles)})), two);
    case BuiltinId::Cos:
        return divide(builtins, mathematics, angles,
            add(builtins, mathematics, angles, {one,
                call(builtins, BuiltinId::Cos, {
                    doubledTrigArgument(u, builtins, mathematics, angles)})}), two);
    case BuiltinId::Tan:
        return subtract(builtins, mathematics, angles, squareOf(BuiltinId::Sec), one);
    case BuiltinId::Cot:
        return subtract(builtins, mathematics, angles, squareOf(BuiltinId::Csc), one);
    case BuiltinId::Sinh:
        return divide(builtins, mathematics, angles,
            subtract(builtins, mathematics, angles,
                call(builtins, BuiltinId::Cosh, {
                    multiply(builtins, mathematics, angles, {two, u})}), one), two);
    case BuiltinId::Cosh:
        return divide(builtins, mathematics, angles,
            add(builtins, mathematics, angles, {
                call(builtins, BuiltinId::Cosh, {
                    multiply(builtins, mathematics, angles, {two, u})}), one}), two);
    case BuiltinId::Tanh:
        return subtract(builtins, mathematics, angles, one, squareOf(BuiltinId::Sech));
    case BuiltinId::Coth:
        return add(builtins, mathematics, angles, {one, squareOf(BuiltinId::Csch)});
    default:
        return std::nullopt;
    }
}

[[nodiscard]] std::optional<Expr> integrateElementaryUnary(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    if (!expression.isCall() || expression.asCall().arguments.size() != 1)
        return std::nullopt;
    const auto* definition = builtins.find(expression.asCall().head);
    if (!definition)
        return std::nullopt;

    const Expr& sourceArgument = expression.asCall().arguments[0];
    Expr differentiationArgument = sourceArgument;
    Expr derivativeScale = integer(1);
    Expr inverseDerivativeScale = integer(1);

    switch (definition->id) {
    case BuiltinId::Sin:
    case BuiltinId::Cos:
    case BuiltinId::Tan:
    case BuiltinId::Cot:
    case BuiltinId::Sec:
    case BuiltinId::Csc: {
        TrigArgument info = trigArgument(
            sourceArgument, builtins, mathematics, angles);
        differentiationArgument = std::move(info.argument);
        derivativeScale = std::move(info.scale);
        inverseDerivativeScale = std::move(info.inverseScale);
        break;
    }
    default:
        break;
    }

    Expr du = differentiateExpression(
        differentiationArgument, variable, builtins, mathematics, angles);
    if (containsVariable(du, variable) || !provablyNonZero(du, builtins, mathematics))
        return std::nullopt;
    Expr totalScale = multiply(
        builtins, mathematics, angles, {derivativeScale, du});
    if (!provablyNonZero(totalScale, builtins, mathematics))
        return std::nullopt;
    inverseDerivativeScale = divide(
        builtins, mathematics, angles, std::move(inverseDerivativeScale), du);

    const auto scaledTrig = [&](Expr primitive) {
        return multiply(builtins, mathematics, angles,
            {inverseDerivativeScale, std::move(primitive)});
    };
    const auto same = [&](BuiltinId id) {
        return call(builtins, id, {sourceArgument});
    };
    switch (definition->id) {
    case BuiltinId::Exp:
        return divide(builtins, mathematics, angles, expression, du);
    case BuiltinId::Sin:
        return scaledTrig(negate(builtins, mathematics, angles, same(BuiltinId::Cos)));
    case BuiltinId::Cos:
        return scaledTrig(same(BuiltinId::Sin));
    case BuiltinId::Tan:
        return scaledTrig(negate(builtins, mathematics, angles,
            call(builtins, BuiltinId::Log, {same(BuiltinId::Cos)})));
    case BuiltinId::Cot:
        return scaledTrig(call(builtins, BuiltinId::Log, {same(BuiltinId::Sin)}));
    case BuiltinId::Sec:
        return scaledTrig(call(builtins, BuiltinId::Log, {
            add(builtins, mathematics, angles, {same(BuiltinId::Sec), same(BuiltinId::Tan)})}));
    case BuiltinId::Csc:
        return scaledTrig(negate(builtins, mathematics, angles,
            call(builtins, BuiltinId::Log, {
                add(builtins, mathematics, angles, {same(BuiltinId::Csc), same(BuiltinId::Cot)})})));
    case BuiltinId::Sinh:
        return divide(builtins, mathematics, angles, same(BuiltinId::Cosh), du);
    case BuiltinId::Cosh:
        return divide(builtins, mathematics, angles, same(BuiltinId::Sinh), du);
    case BuiltinId::Tanh:
        return divide(builtins, mathematics, angles,
            call(builtins, BuiltinId::Log, {same(BuiltinId::Cosh)}), du);
    case BuiltinId::Coth:
        return divide(builtins, mathematics, angles,
            call(builtins, BuiltinId::Log, {same(BuiltinId::Sinh)}), du);
    case BuiltinId::Sech:
        return divide(builtins, mathematics, angles,
            call(builtins, BuiltinId::Atan, {same(BuiltinId::Sinh)}),
            multiply(builtins, mathematics, angles, {
                inverseAngleScale(builtins, mathematics, angles), du}));
    case BuiltinId::Csch:
        return divide(builtins, mathematics, angles,
            call(builtins, BuiltinId::Log, {
                call(builtins, BuiltinId::Tanh, {
                    divide(builtins, mathematics, angles, sourceArgument, integer(2))})}),
            du);
    default:
        return std::nullopt;
    }
}

[[nodiscard]] std::optional<Expr> integrateTrigFourierExpansion(
    mathematics::TrigFourierExpansion expansion,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    TrigArgument info = trigArgument(expansion.argument, builtins, mathematics, angles);
    Expr du = differentiateExpression(
        info.argument, variable, builtins, mathematics, angles);
    if (containsVariable(du, variable) || !provablyNonZero(du, builtins, mathematics))
        return std::nullopt;

    Expr inverseDerivativeScale = divide(
        builtins, mathematics, angles, std::move(info.inverseScale), std::move(du));
    std::vector<Expr> primitives;
    primitives.reserve(expansion.terms.size());

    for (const mathematics::TrigFourierTerm& term : expansion.terms) {
        if (term.frequency == 0) {
            primitives.push_back(call(builtins, BuiltinId::Multiply, {
                rational(term.coefficient), Expr{variable}}));
            continue;
        }

        Expr atom = call(builtins, term.sine ? BuiltinId::Cos : BuiltinId::Sin, {
            mathematics::scaledTrigArgumentForFrequency(
                expansion.argument, term.frequency, builtins)});
        Rational coefficient = term.coefficient
            / Rational{BigInt::fromUnsigned(static_cast<std::uint64_t>(term.frequency))};
        if (term.sine)
            coefficient = -coefficient;

        std::vector<Expr> factors;
        if (coefficient != Rational{BigInt{1}})
            factors.push_back(rational(coefficient));
        if (!isOne(inverseDerivativeScale))
            factors.push_back(inverseDerivativeScale);
        factors.push_back(std::move(atom));
        primitives.push_back(factors.size() == 1
            ? std::move(factors.front())
            : call(builtins, BuiltinId::Multiply, std::move(factors)));
    }

    if (primitives.empty())
        return integer(0);
    Expr result = primitives.size() == 1
        ? std::move(primitives.front())
        : call(builtins, BuiltinId::Add, std::move(primitives));
    return result;
}

[[nodiscard]] std::optional<Expr> integrateStandardUnary(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    if (!expression.isCall() || expression.asCall().arguments.size() != 1)
        return std::nullopt;
    const auto* definition = builtins.find(expression.asCall().head);
    if (!definition)
        return std::nullopt;

    const Expr& u = expression.asCall().arguments[0];

    // u'が非零の定数なら∫log(log(u)) dx=(u log(log(u))-li(u))/u'となる。li'=1/log(u)なので，
    // 微分で厳密に検証できる局所原始函数である。
    if (definition->id == BuiltinId::Log
        && isHead(u, builtins, BuiltinId::Log)
        && u.asCall().arguments.size() == 1) {
        const Expr& inner = u.asCall().arguments[0];
        Expr innerDerivative = simplify(
            differentiateExpression(inner, variable, builtins, mathematics, angles),
            builtins, mathematics, angles);
        if (!containsVariable(innerDerivative, variable)
            && provablyNonZero(innerDerivative, builtins, mathematics)) {
            Expr numerator = subtract(builtins, mathematics, angles,
                multiply(builtins, mathematics, angles, {inner, expression}),
                call(builtins, BuiltinId::LogarithmicIntegralLi, {inner}));
            return divide(builtins, mathematics, angles,
                std::move(numerator), std::move(innerDerivative));
        }
    }

    Expr du = differentiateExpression(u, variable, builtins, mathematics, angles);
    if (containsVariable(du, variable) || !provablyNonZero(du, builtins, mathematics))
        return std::nullopt;

    const Expr one = integer(1);
    const Expr two = integer(2);
    const Expr u2 = power(builtins, mathematics, angles, u, two);
    const auto divideByDu = [&](Expr numerator) {
        return divide(builtins, mathematics, angles, std::move(numerator), du);
    };

    switch (definition->id) {
    case BuiltinId::Log:
        return divideByDu(subtract(builtins, mathematics, angles,
            multiply(builtins, mathematics, angles, {u, expression}), u));

    case BuiltinId::Log1p: {
        Expr onePlusU = add(builtins, mathematics, angles, {one, u});
        return divideByDu(subtract(builtins, mathematics, angles,
            multiply(builtins, mathematics, angles, {
                onePlusU, call(builtins, BuiltinId::Log, {onePlusU})}), u));
    }

    case BuiltinId::Sqrt:
        return divideByDu(multiply(builtins, mathematics, angles, {
            rational(Rational{BigInt{2}, BigInt{3}}), u, expression}));

    case BuiltinId::Cbrt:
        return divideByDu(multiply(builtins, mathematics, angles, {
            rational(Rational{BigInt{3}, BigInt{4}}), u, expression}));

    case BuiltinId::Expm1:
        return divideByDu(subtract(builtins, mathematics, angles,
            call(builtins, BuiltinId::Exp, {u}), u));

    case BuiltinId::Erf:
    case BuiltinId::Erfc: {
        Expr gaussianOverSqrtPi = divide(builtins, mathematics, angles,
            call(builtins, BuiltinId::Exp, {
                negate(builtins, mathematics, angles, u2)}),
            call(builtins, BuiltinId::Sqrt, {pi(mathematics)}));
        Expr main = multiply(builtins, mathematics, angles, {u, expression});
        return divideByDu(definition->id == BuiltinId::Erf
            ? add(builtins, mathematics, angles, {std::move(main), std::move(gaussianOverSqrtPi)})
            : subtract(builtins, mathematics, angles, std::move(main), std::move(gaussianOverSqrtPi)));
    }

    case BuiltinId::FresnelC:
    case BuiltinId::FresnelS: {
        Expr phase = divide(builtins, mathematics, angles,
            multiply(builtins, mathematics, angles, {pi(mathematics), u2}), integer(2));
        Expr radianPhase = call(builtins, BuiltinId::UnitApplied, {
            std::move(phase), Expr{std::string{"Rad"}}});
        Expr oscillation = call(builtins,
            definition->id == BuiltinId::FresnelC ? BuiltinId::Sin : BuiltinId::Cos,
            {std::move(radianPhase)});
        Expr correction = divide(builtins, mathematics, angles,
            std::move(oscillation), pi(mathematics));
        Expr main = multiply(builtins, mathematics, angles, {u, expression});
        return divideByDu(definition->id == BuiltinId::FresnelC
            ? subtract(builtins, mathematics, angles, std::move(main), std::move(correction))
            : add(builtins, mathematics, angles, {std::move(main), std::move(correction)}));
    }

    case BuiltinId::Sinc:
    case BuiltinId::Cosc: {
        // cardinal trigは内部でangle operandをRadianへ変換してから sin(y)/y 等を定義する。
        // uに明示UnitAppliedがある場合は上のdu判定で未解決になるため，ここではsession既定単位だけ扱う。
        const Expr angleScale = directTrigScale(
            angles.defaultUnit(), builtins, mathematics, angles);
        Expr radians = multiply(builtins, mathematics, angles, {angleScale, u});
        Expr denominator = multiply(builtins, mathematics, angles, {angleScale, du});
        if (definition->id == BuiltinId::Sinc)
            return divide(builtins, mathematics, angles,
                call(builtins, BuiltinId::SineIntegralSi, {std::move(radians)}),
                std::move(denominator));
        Expr logRadians = call(builtins, BuiltinId::Log, {radians});
        Expr ciRadians = call(builtins, BuiltinId::CosineIntegralCi, {std::move(radians)});
        Expr primitive = subtract(builtins, mathematics, angles,
            std::move(logRadians), std::move(ciRadians));
        return divide(builtins, mathematics, angles,
            std::move(primitive), std::move(denominator));
    }

    case BuiltinId::Expc:
        // expc(u)=(Exp(u)-1)/u。Ei(u)-Log(u)は0で個別に特異だが，局所原始函数としてDで一致する。
        return divideByDu(subtract(builtins, mathematics, angles,
            call(builtins, BuiltinId::ExponentialIntegralEi, {u}),
            call(builtins, BuiltinId::Log, {u})));

    case BuiltinId::ExponentialIntegralEi:
        // 積分公式：∫Ei(u)du=u Ei(u)-Exp(u)。
        return divideByDu(subtract(builtins, mathematics, angles,
            multiply(builtins, mathematics, angles, {u, expression}),
            call(builtins, BuiltinId::Exp, {u})));

    case BuiltinId::SineIntegralSi:
    case BuiltinId::CosineIntegralCi: {
        // Si/Ciの定義核はsession angle modeではなく常にRadian。
        Expr radianU = call(builtins, BuiltinId::UnitApplied, {
            u, Expr{std::string{"Rad"}}});
        Expr correction = call(builtins,
            definition->id == BuiltinId::SineIntegralSi ? BuiltinId::Cos : BuiltinId::Sin,
            {std::move(radianU)});
        Expr main = multiply(builtins, mathematics, angles, {u, expression});
        return divideByDu(definition->id == BuiltinId::SineIntegralSi
            ? add(builtins, mathematics, angles, {std::move(main), std::move(correction)})
            : subtract(builtins, mathematics, angles, std::move(main), std::move(correction)));
    }

    case BuiltinId::LogarithmicIntegralLi: {
        // principal li(u)=Ei(Log(u))に対するbranch-safeな局所原始函数。
        // li(u^2)のようなglobal branch rewriteは使わない。
        Expr doubledLog = multiply(builtins, mathematics, angles, {
            integer(2), call(builtins, BuiltinId::Log, {u})});
        return divideByDu(subtract(builtins, mathematics, angles,
            multiply(builtins, mathematics, angles, {u, expression}),
            call(builtins, BuiltinId::ExponentialIntegralEi, {std::move(doubledLog)})));
    }

    case BuiltinId::Digamma:
        return divideByDu(call(builtins, BuiltinId::LogGamma, {u}));

    case BuiltinId::Trigamma:
        return divideByDu(call(builtins, BuiltinId::Digamma, {u}));

    case BuiltinId::LambertW: {
        // DLMF 4.13.12と同値だが z/W(z) を使わず，W=0で偽のholeを作らない形。
        // ∫W(u)du = Exp(W(u)) (W(u)^2-W(u)+1)。
        Expr w = expression;
        Expr polynomial = add(builtins, mathematics, angles, {
            power(builtins, mathematics, angles, w, integer(2)),
            negate(builtins, mathematics, angles, w),
            one});
        return divideByDu(multiply(builtins, mathematics, angles, {
            call(builtins, BuiltinId::Exp, {w}), std::move(polynomial)}));
    }

    case BuiltinId::Asin:
    case BuiltinId::Acos:
    case BuiltinId::Atan: {
        const Expr scale = inverseAngleScale(builtins, mathematics, angles);
        Expr main = multiply(builtins, mathematics, angles, {u, expression});
        Expr correction = integer(0);
        if (definition->id == BuiltinId::Atan) {
            correction = multiply(builtins, mathematics, angles, {
                divide(builtins, mathematics, angles, scale, two),
                call(builtins, BuiltinId::Log, {
                    add(builtins, mathematics, angles, {one, u2})})});
            return divideByDu(subtract(
                builtins, mathematics, angles, std::move(main), std::move(correction)));
        }
        correction = multiply(builtins, mathematics, angles, {
            scale,
            call(builtins, BuiltinId::Sqrt, {
                subtract(builtins, mathematics, angles, one, u2)})});
        return divideByDu(definition->id == BuiltinId::Asin
            ? add(builtins, mathematics, angles, {std::move(main), std::move(correction)})
            : subtract(builtins, mathematics, angles, std::move(main), std::move(correction)));
    }

    case BuiltinId::Asinh:
        return divideByDu(subtract(builtins, mathematics, angles,
            multiply(builtins, mathematics, angles, {u, expression}),
            call(builtins, BuiltinId::Sqrt, {
                add(builtins, mathematics, angles, {u2, one})})));

    case BuiltinId::Acosh:
        return divideByDu(subtract(builtins, mathematics, angles,
            multiply(builtins, mathematics, angles, {u, expression}),
            multiply(builtins, mathematics, angles, {
                call(builtins, BuiltinId::Sqrt, {
                    subtract(builtins, mathematics, angles, u, one)}),
                call(builtins, BuiltinId::Sqrt, {
                    add(builtins, mathematics, angles, {u, one})})})));

    case BuiltinId::Atanh:
        return divideByDu(add(builtins, mathematics, angles, {
            multiply(builtins, mathematics, angles, {u, expression}),
            multiply(builtins, mathematics, angles, {
                rational(Rational{BigInt{1}, BigInt{2}}),
                call(builtins, BuiltinId::Log, {
                    subtract(builtins, mathematics, angles, one, u2)})})}));

    default:
        return std::nullopt;
    }
}

[[nodiscard]] Expr integrateCore(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    std::size_t depth);

struct PowerLikeFactor final {
    Expr base;
    Rational exponent;
};

[[nodiscard]] std::optional<PowerLikeFactor> powerLikeFactor(
    const Expr& expression,
    const evaluation::BuiltinRegistry& builtins) {
    if (isHead(expression, builtins, BuiltinId::Power)
        && expression.asCall().arguments.size() == 2) {
        const auto exponent = expression::exact::realRational(expression.asCall().arguments[1]);
        if (exponent)
            return PowerLikeFactor{expression.asCall().arguments[0], *exponent};
    }
    if (isHead(expression, builtins, BuiltinId::Sqrt)
        && expression.asCall().arguments.size() == 1)
        return PowerLikeFactor{
            expression.asCall().arguments[0], Rational{BigInt{1}, BigInt{2}}};
    if (isHead(expression, builtins, BuiltinId::Cbrt)
        && expression.asCall().arguments.size() == 1)
        return PowerLikeFactor{
            expression.asCall().arguments[0], Rational{BigInt{1}, BigInt{3}}};
    return std::nullopt;
}

// f'(x) f(x)^p を式形の簡約能力に依存せず直接認識する。
// 旧reverse-chainは候補primitiveを一度Dして全体比例を調べるため、
// D[(2/3)u sqrt[u]] が複数項へ展開された場合に x sqrt[1+x^2] を見落とした。
[[nodiscard]] std::optional<Expr> tryPowerChainProduct(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    if (!isHead(expression, builtins, BuiltinId::Multiply)
        && !isHead(expression, builtins, BuiltinId::Divide))
        return std::nullopt;
    for (const Expr& subexpression : dependentSubexpressions(expression, variable, builtins)) {
        const auto factor = powerLikeFactor(subexpression, builtins);
        if (!factor || !containsVariable(factor->base, variable))
            continue;

        Expr derivative = differentiateExpression(
            factor->base, variable, builtins, mathematics, angles);
        Expr target = multiply(builtins, mathematics, angles, {
            std::move(derivative), subexpression});
        const auto ratio = proportionalFactor(
            expression, target, variable, builtins, mathematics, angles);
        if (!ratio)
            continue;

        if (factor->exponent == Rational{BigInt{-1}}) {
            Expr primitive = call(builtins, BuiltinId::Log, {factor->base});
            return multiply(builtins, mathematics, angles, {*ratio, std::move(primitive)});
        }
        const Rational next = factor->exponent + Rational{BigInt{1}};
        if (next.isZero())
            continue;
        Expr primitive = divide(builtins, mathematics, angles,
            power(builtins, mathematics, angles, factor->base, rational(next)),
            rational(next));
        return multiply(builtins, mathematics, angles, {*ratio, std::move(primitive)});
    }
    return std::nullopt;
}

[[nodiscard]] std::optional<Expr> tryPrincipalSquareRootSubstitution(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    std::size_t depth) {
    bool sawPrincipalRoot = false;
    auto transformed = rewriteForSquareRootSubstitution(
        expression, variable, builtins, mathematics, angles, sawPrincipalRoot);
    if (!transformed || !sawPrincipalRoot)
        return std::nullopt;

    // t=sqrt[x], x=t^2, dx=2t dt。rewrite helperでは作業変数に同じSymbolを再利用する。
    Expr transformedIntegrand = multiply(builtins, mathematics, angles, {
        integer(2), Expr{variable}, std::move(*transformed)});
    Expr primitive = integrateCore(
        transformedIntegrand, variable, builtins, mathematics, angles, depth + 1);
    if (containsHead(primitive, builtins, BuiltinId::SymbolicIntegral))
        return std::nullopt;

    Expr root = call(builtins, BuiltinId::Sqrt, {Expr{variable}});
    return simplify(
        substituteSymbol(primitive, variable, root), builtins, mathematics, angles);
}

[[nodiscard]] std::optional<Expr> tryDistributeProductOverSum(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    std::size_t depth) {
    if (!isHead(expression, builtins, BuiltinId::Multiply))
        return std::nullopt;
    const auto& factors = expression.asCall().arguments;
    for (std::size_t i = 0; i < factors.size(); ++i) {
        if (!isHead(factors[i], builtins, BuiltinId::Add)
            || factors[i].asCall().arguments.size() > 8)
            continue;

        std::vector<Expr> expandedTerms;
        expandedTerms.reserve(factors[i].asCall().arguments.size());
        for (const Expr& term : factors[i].asCall().arguments) {
            std::vector<Expr> product = factors;
            product[i] = term;
            expandedTerms.push_back(multiply(
                builtins, mathematics, angles, std::move(product)));
        }
        Expr expanded = add(builtins, mathematics, angles, std::move(expandedTerms));
        Expr primitive = integrateCore(
            expanded, variable, builtins, mathematics, angles, depth + 1);
        if (!isHead(primitive, builtins, BuiltinId::SymbolicIntegral))
            return primitive;
    }
    return std::nullopt;
}

struct RationalFunctionForm final {
    RationalPolynomial numerator;
    RationalPolynomial denominator;
};

[[nodiscard]] bool rationalFunctionBudgetOkay(const RationalFunctionForm& value) {
    return value.numerator.degree() <= 64 && value.denominator.degree() <= 64
        && value.numerator.coefficients().size() <= 128
        && value.denominator.coefficients().size() <= 128;
}

[[nodiscard]] std::optional<RationalFunctionForm> toRationalFunctionForm(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins) {
    const RationalPolynomial one{{Rational{BigInt{1}}}};
    if (expression.isNumber() && expression.asNumber().isReal())
        return RationalFunctionForm{
            RationalPolynomial{{expression.asNumber().asReal().toRational()}}, one};
    if (expression.isSymbol() && expression.asSymbol().sameIdentity(variable))
        return RationalFunctionForm{
            RationalPolynomial{{Rational{BigInt{0}}, Rational{BigInt{1}}}}, one};
    if (!expression.isCall())
        return std::nullopt;

    const auto* definition = builtins.find(expression.asCall().head);
    if (!definition)
        return std::nullopt;
    const auto& arguments = expression.asCall().arguments;

    const auto combine = [&](RationalFunctionForm lhs,
                             const RationalFunctionForm& rhs,
                             BuiltinId operation) -> std::optional<RationalFunctionForm> {
        RationalFunctionForm result{one, one};
        if (operation == BuiltinId::Add || operation == BuiltinId::Subtract) {
            RationalPolynomial left = multiplyPolynomials(lhs.numerator, rhs.denominator);
            RationalPolynomial right = multiplyPolynomials(rhs.numerator, lhs.denominator);
            if (operation == BuiltinId::Subtract)
                right = negatePolynomial(right);
            result.numerator = addPolynomials(left, right);
            result.denominator = multiplyPolynomials(lhs.denominator, rhs.denominator);
        }
        else if (operation == BuiltinId::Multiply) {
            result.numerator = multiplyPolynomials(lhs.numerator, rhs.numerator);
            result.denominator = multiplyPolynomials(lhs.denominator, rhs.denominator);
        }
        else if (operation == BuiltinId::Divide) {
            if (rhs.numerator.isZero())
                return std::nullopt;
            result.numerator = multiplyPolynomials(lhs.numerator, rhs.denominator);
            result.denominator = multiplyPolynomials(lhs.denominator, rhs.numerator);
        }
        else {
            return std::nullopt;
        }
        if (!rationalFunctionBudgetOkay(result))
            return std::nullopt;
        return result;
    };

    switch (definition->id) {
    case BuiltinId::Negate:
        if (arguments.size() == 1) {
            auto inner = toRationalFunctionForm(arguments[0], variable, builtins);
            if (!inner)
                return std::nullopt;
            inner->numerator = negatePolynomial(inner->numerator);
            return inner;
        }
        return std::nullopt;

    case BuiltinId::Add:
    case BuiltinId::Multiply: {
        RationalFunctionForm accumulated = definition->id == BuiltinId::Add
            ? RationalFunctionForm{RationalPolynomial{}, one}
            : RationalFunctionForm{one, one};
        for (const Expr& argument : arguments) {
            auto part = toRationalFunctionForm(argument, variable, builtins);
            if (!part)
                return std::nullopt;
            auto next = combine(
                std::move(accumulated), *part, definition->id);
            if (!next)
                return std::nullopt;
            accumulated = std::move(*next);
        }
        return accumulated;
    }

    case BuiltinId::Subtract:
    case BuiltinId::Divide:
        if (arguments.size() != 2)
            return std::nullopt;
        if (auto lhs = toRationalFunctionForm(arguments[0], variable, builtins)) {
            if (auto rhs = toRationalFunctionForm(arguments[1], variable, builtins))
                return combine(std::move(*lhs), *rhs, definition->id);
        }
        return std::nullopt;

    case BuiltinId::Power:
        if (arguments.size() == 2) {
            auto base = toRationalFunctionForm(arguments[0], variable, builtins);
            const auto exponent = expression::exact::realRational(arguments[1]);
            if (!base || !exponent || !exponent->isInteger())
                return std::nullopt;
            const BigInt& integerExponent = exponent->numerator();
            const auto magnitude = numeric::tryToUint64(
                integerExponent.isNegative() ? -integerExponent : integerExponent);
            if (!magnitude || *magnitude > 32)
                return std::nullopt;
            RationalFunctionForm result{
                powerPolynomial(base->numerator, *magnitude),
                powerPolynomial(base->denominator, *magnitude)};
            if (integerExponent.isNegative())
                std::swap(result.numerator, result.denominator);
            if (!rationalFunctionBudgetOkay(result) || result.denominator.isZero())
                return std::nullopt;
            return result;
        }
        return std::nullopt;

    default:
        return std::nullopt;
    }
}

[[nodiscard]] std::optional<Expr> normalizeRationalFunction(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    const auto form = toRationalFunctionForm(expression, variable, builtins);
    if (!form)
        return std::nullopt;
    RationalPolynomial numeratorPolynomial = form->numerator;
    RationalPolynomial denominatorPolynomial = form->denominator;
    if (!numeratorPolynomial.isZero()) {
        const RationalPolynomial gcd = polynomialGcdMonic(
            numeratorPolynomial, denominatorPolynomial);
        if (gcd.degree() > 0) {
            PolynomialDivision numeratorDivision = dividePolynomials(numeratorPolynomial, gcd);
            PolynomialDivision denominatorDivision = dividePolynomials(denominatorPolynomial, gcd);
            if (numeratorDivision.remainder.isZero() && denominatorDivision.remainder.isZero()) {
                numeratorPolynomial = std::move(numeratorDivision.quotient);
                denominatorPolynomial = std::move(denominatorDivision.quotient);
            }
        }
    }
    // Q[x]上の有理函数は分母leading coefficientを1へ正規化する。
    // これにより 216x/(216x^3-216) のような共通scalarもexactに消える。
    if (!denominatorPolynomial.isZero()) {
        const Rational scale = denominatorPolynomial.coefficient(denominatorPolynomial.degree());
        if (!(scale == Rational{BigInt{1}})) {
            std::vector<Rational> numeratorCoefficients(
                numeratorPolynomial.coefficients().begin(), numeratorPolynomial.coefficients().end());
            std::vector<Rational> denominatorCoefficients(
                denominatorPolynomial.coefficients().begin(), denominatorPolynomial.coefficients().end());
            for (Rational& coefficient : numeratorCoefficients)
                coefficient /= scale;
            for (Rational& coefficient : denominatorCoefficients)
                coefficient /= scale;
            numeratorPolynomial = RationalPolynomial{std::move(numeratorCoefficients)};
            denominatorPolynomial = RationalPolynomial{std::move(denominatorCoefficients)};
        }
    }

    Expr numerator = polynomialToExpandedExpr(numeratorPolynomial, variable, builtins);
    Expr denominator = polynomialToExpandedExpr(denominatorPolynomial, variable, builtins);
    return simplify(
        divide(builtins, mathematics, angles, std::move(numerator), std::move(denominator)),
        builtins, mathematics, angles);
}

[[nodiscard]] std::optional<Expr> rewriteWeierstrassRational(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    std::optional<Expr>& commonRawArgument,
    std::optional<Expr>& commonScale,
    std::optional<mathematics::AngleUnit>& commonUnit,
    bool& sawTrig) {
    if (!containsVariable(expression, variable))
        return expression;
    if (expression.isSymbol())
        return std::nullopt;
    if (!expression.isCall())
        return std::nullopt;

    const auto* definition = builtins.find(expression.asCall().head);
    if (!definition)
        return std::nullopt;
    if ((definition->id == BuiltinId::Sin || definition->id == BuiltinId::Cos)
        && expression.asCall().arguments.size() == 1) {
        const Expr& source = expression.asCall().arguments[0];
        TrigArgument info = trigArgument(source, builtins, mathematics, angles);
        const auto unit = explicitAngleUnit(source, builtins);
        if (commonRawArgument) {
            if (*commonRawArgument != info.argument || *commonScale != info.scale
                || commonUnit != unit)
                return std::nullopt;
        }
        else {
            commonRawArgument = info.argument;
            commonScale = info.scale;
            commonUnit = unit;
        }
        sawTrig = true;

        Expr t{variable};
        Expr t2 = power(builtins, mathematics, angles, t, integer(2));
        Expr denominator = add(builtins, mathematics, angles, {integer(1), t2});
        if (definition->id == BuiltinId::Sin)
            return divide(builtins, mathematics, angles,
                multiply(builtins, mathematics, angles, {integer(2), t}), denominator);
        return divide(builtins, mathematics, angles,
            subtract(builtins, mathematics, angles, integer(1), t2), denominator);
    }

    switch (definition->id) {
    case BuiltinId::Add:
    case BuiltinId::Subtract:
    case BuiltinId::Negate:
    case BuiltinId::Multiply:
    case BuiltinId::Divide:
    case BuiltinId::Power:
        break;
    default:
        return std::nullopt;
    }

    if (definition->id == BuiltinId::Power
        && expression.asCall().arguments.size() == 2
        && containsVariable(expression.asCall().arguments[1], variable))
        return std::nullopt;

    std::vector<Expr> arguments;
    arguments.reserve(expression.asCall().arguments.size());
    for (const Expr& argument : expression.asCall().arguments) {
        auto rewritten = rewriteWeierstrassRational(
            argument, variable, builtins, mathematics, angles,
            commonRawArgument, commonScale, commonUnit, sawTrig);
        if (!rewritten)
            return std::nullopt;
        arguments.push_back(std::move(*rewritten));
    }
    return simplify(Expr::rebuildCall(expression.asCall(), std::move(arguments)),
        builtins, mathematics, angles);
}

[[nodiscard]] std::optional<Expr> tryWeierstrassSubstitution(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    std::size_t depth) {
    std::optional<Expr> rawArgument;
    std::optional<Expr> angleScale;
    std::optional<mathematics::AngleUnit> explicitUnit;
    bool sawTrig = false;
    auto rewritten = rewriteWeierstrassRational(
        expression, variable, builtins, mathematics, angles,
        rawArgument, angleScale, explicitUnit, sawTrig);
    if (!rewritten || !sawTrig || !rawArgument || !angleScale)
        return std::nullopt;

    Expr rawDerivative = differentiateExpression(
        *rawArgument, variable, builtins, mathematics, angles);
    if (containsVariable(rawDerivative, variable))
        return std::nullopt;
    Expr thetaDerivative = multiply(
        builtins, mathematics, angles, {*angleScale, std::move(rawDerivative)});
    if (!provablyNonZero(thetaDerivative, builtins, mathematics))
        return std::nullopt;

    Expr t{variable};
    Expr measure = divide(builtins, mathematics, angles, integer(2),
        multiply(builtins, mathematics, angles, {
            thetaDerivative,
            add(builtins, mathematics, angles, {
                integer(1), power(builtins, mathematics, angles, t, integer(2))})}));
    Expr rationalIntegrand = simplify(
        multiply(builtins, mathematics, angles, {std::move(*rewritten), std::move(measure)}),
        builtins, mathematics, angles);
    if (const auto normalized = normalizeRationalFunction(
            rationalIntegrand, variable, builtins, mathematics, angles))
        rationalIntegrand = *normalized;
    Expr primitive = integrateCore(
        rationalIntegrand, variable, builtins, mathematics, angles, depth + 1);
    if (containsHead(primitive, builtins, BuiltinId::SymbolicIntegral))
        return std::nullopt;

    Expr halfRaw = divide(
        builtins, mathematics, angles, *rawArgument, integer(2));
    Expr halfAngle = halfRaw;
    if (explicitUnit) {
        const char* unitName = *explicitUnit == mathematics::AngleUnit::Degree ? "Deg"
            : (*explicitUnit == mathematics::AngleUnit::Gradian ? "Grad" : "Rad");
        halfAngle = call(builtins, BuiltinId::UnitApplied, {
            std::move(halfRaw), Expr{std::string{unitName}}});
    }
    Expr tangent = call(builtins, BuiltinId::Tan, {std::move(halfAngle)});
    return simplify(
        substituteSymbol(primitive, variable, tangent), builtins, mathematics, angles);
}

[[nodiscard]] std::optional<Expr> integrateMonomialTimesLog(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    if (!isHead(expression, builtins, BuiltinId::Multiply))
        return std::nullopt;
    const auto& factors = expression.asCall().arguments;
    if (factors.size() != 2)
        return std::nullopt;

    for (std::size_t logIndex = 0; logIndex < 2; ++logIndex) {
        const Expr& logFactor = factors[logIndex];
        const Expr& monomial = factors[1 - logIndex];
        if (!isHead(logFactor, builtins, BuiltinId::Log)
            || logFactor.asCall().arguments.size() != 1
            || !(logFactor.asCall().arguments[0].isSymbol()
                && logFactor.asCall().arguments[0].asSymbol().sameIdentity(variable)))
            continue;

        std::optional<BigInt> n;
        if (monomial.isSymbol() && monomial.asSymbol().sameIdentity(variable))
            n = BigInt{1};
        else if (isHead(monomial, builtins, BuiltinId::Power)
            && monomial.asCall().arguments.size() == 2
            && monomial.asCall().arguments[0].isSymbol()
            && monomial.asCall().arguments[0].asSymbol().sameIdentity(variable)) {
            const auto exponent = expression::exact::realRational(monomial.asCall().arguments[1]);
            if (!exponent || !exponent->isInteger() || exponent->numerator().isNegative())
                continue;
            n = exponent->numerator();
        }
        else {
            continue;
        }

        // このprimitiveは指数に対してO(1)で構成できるため，機械語整数へ縮小しない。
        const Rational m{*n + BigInt{1}};
        Expr xPower = power(builtins, mathematics, angles,
            Expr{variable}, rational(m));
        Expr first = multiply(builtins, mathematics, angles, {
            divide(builtins, mathematics, angles, xPower, rational(m)), logFactor});
        Expr second = divide(builtins, mathematics, angles,
            xPower, rational(m * m));
        return subtract(builtins, mathematics, angles, std::move(first), std::move(second));
    }
    return std::nullopt;
}


[[nodiscard]] std::optional<Expr> tryExponentialTrigProduct(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    if (!isHead(expression, builtins, BuiltinId::Multiply))
        return std::nullopt;
    const auto& factors = expression.asCall().arguments;
    if (factors.size() != 2)
        return std::nullopt;

    const Expr* exponential = nullptr;
    const Expr* trigonometric = nullptr;
    BuiltinId trigId = BuiltinId::Sin;
    for (const Expr& factor : factors) {
        if (isHead(factor, builtins, BuiltinId::Exp)
            && factor.asCall().arguments.size() == 1) {
            exponential = &factor;
            continue;
        }
        if ((isHead(factor, builtins, BuiltinId::Sin)
                || isHead(factor, builtins, BuiltinId::Cos))
            && factor.asCall().arguments.size() == 1) {
            trigonometric = &factor;
            trigId = isHead(factor, builtins, BuiltinId::Sin)
                ? BuiltinId::Sin : BuiltinId::Cos;
        }
    }
    if (!exponential || !trigonometric)
        return std::nullopt;

    const Expr& exponent = exponential->asCall().arguments[0];
    const Expr& trigSource = trigonometric->asCall().arguments[0];
    Expr exponentRate = simplify(
        differentiateExpression(exponent, variable, builtins, mathematics, angles),
        builtins, mathematics, angles);
    const TrigArgument info = trigArgument(trigSource, builtins, mathematics, angles);
    Expr trigRate = multiply(builtins, mathematics, angles, {
        info.scale,
        differentiateExpression(info.argument, variable, builtins, mathematics, angles)});
    if (containsVariable(exponentRate, variable) || containsVariable(trigRate, variable))
        return std::nullopt;

    Expr denominator = add(builtins, mathematics, angles, {
        multiply(builtins, mathematics, angles, {exponentRate, exponentRate}),
        multiply(builtins, mathematics, angles, {trigRate, trigRate})});
    if (!provablyNonZero(denominator, builtins, mathematics))
        return std::nullopt;

    Expr sine = call(builtins, BuiltinId::Sin, {trigSource});
    Expr cosine = call(builtins, BuiltinId::Cos, {trigSource});
    Expr numerator = trigId == BuiltinId::Cos
        ? add(builtins, mathematics, angles, {
            multiply(builtins, mathematics, angles, {exponentRate, cosine}),
            multiply(builtins, mathematics, angles, {trigRate, sine})})
        : subtract(builtins, mathematics, angles,
            multiply(builtins, mathematics, angles, {exponentRate, sine}),
            multiply(builtins, mathematics, angles, {trigRate, cosine}));
    // a=u', b=d(theta)/dx が定数なら、部分積分2回から得られる連立一次方程式のexact解。
    // a^2+b^2 != 0 は上で証明済みなので、D側の簡約能力に依存せず採用できる。
    return multiply(builtins, mathematics, angles, {
        *exponential,
        divide(builtins, mathematics, angles, std::move(numerator), std::move(denominator))});
}

[[nodiscard]] std::optional<Expr> tryIntegrationByParts(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    std::size_t depth) {
    if (depth >= maximumIntegrationDepth
        || !isHead(expression, builtins, BuiltinId::Multiply))
        return std::nullopt;

    const auto& factors = expression.asCall().arguments;
    if (factors.size() < 2 || factors.size() > 8)
        return std::nullopt;

    for (std::size_t selected = 0; selected < factors.size(); ++selected) {
        evaluation::consumeEvaluationBudget(
            evaluation::EvaluationResource::IntegrationCandidate);
        if (!containsVariable(factors[selected], variable))
            continue;
        if (!factors[selected].isCall())
            continue;
        const auto* selectedDefinition = builtins.find(factors[selected].asCall().head);
        if (!selectedDefinition)
            continue;
        switch (selectedDefinition->id) {
        case BuiltinId::Exp:
        case BuiltinId::Sin:
        case BuiltinId::Cos:
        case BuiltinId::Sinh:
        case BuiltinId::Cosh:
            break;
        default:
            continue;
        }

        std::vector<Expr> polynomialFactors;
        polynomialFactors.reserve(factors.size() - 1);
        for (std::size_t i = 0; i < factors.size(); ++i)
            if (i != selected)
                polynomialFactors.push_back(factors[i]);
        Expr polynomialPart = multiply(
            builtins, mathematics, angles, std::move(polynomialFactors));

        auto polynomial = toExpressionPolynomial(
            polynomialPart, variable, builtins, mathematics, angles,
            PolynomialConversionOptions{64, 256});
        if (!polynomial || polynomial->degree() == 0)
            continue;

        Expr primitiveOfSelected = integrateCore(
            factors[selected], variable, builtins, mathematics, angles, depth + 1);
        if (isHead(primitiveOfSelected, builtins, BuiltinId::SymbolicIntegral))
            continue;

        Expr derivativePolynomial = differentiateExpression(
            polynomialPart, variable, builtins, mathematics, angles);
        Expr remainderIntegrand = multiply(
            builtins, mathematics, angles,
            {std::move(derivativePolynomial), primitiveOfSelected});
        Expr remainder = integrateCore(
            remainderIntegrand, variable, builtins, mathematics, angles, depth + 1);
        if (isHead(remainder, builtins, BuiltinId::SymbolicIntegral))
            continue;

        // ∫p g = p G - ∫p' G。pは多項式で次数が下がり、Gは既に得られた原始函数。
        // この再帰自体がexact identityなので、Simplifierのdomain-safe cancellation能力には依存しない。
        Expr candidate = subtract(builtins, mathematics, angles,
            multiply(builtins, mathematics, angles,
                {polynomialPart, primitiveOfSelected}),
            std::move(remainder));
        return simplify(expandExpression(
            candidate, builtins, mathematics, angles, AlgebraTransformOptions{512}),
            builtins, mathematics, angles);
    }
    return std::nullopt;
}

struct InverseLogPowerKernel final {
    Rational coefficient;
    Expr argument;
    std::size_t power = 0;
};

[[nodiscard]] std::optional<std::size_t> positiveBoundedInteger(
    const Expr& expression,
    std::size_t maximum) {
    const auto rationalValue = expression::exact::realRational(expression);
    if (!rationalValue || !rationalValue->isInteger()
        || rationalValue->numerator().isNegative())
        return std::nullopt;
    const auto value = numeric::tryToUint64(rationalValue->numerator());
    if (!value || *value == 0 || *value > maximum)
        return std::nullopt;
    return static_cast<std::size_t>(*value);
}

[[nodiscard]] std::optional<InverseLogPowerKernel> inverseLogPowerKernel(
    const Expr& expression,
    const evaluation::BuiltinRegistry& builtins) {
    constexpr std::size_t maximumPower = 32;
    if (isHead(expression, builtins, BuiltinId::Divide)
        && expression.asCall().arguments.size() == 2) {
        const auto coefficient = expression::exact::realRational(
            expression.asCall().arguments[0]);
        const Expr& denominator = expression.asCall().arguments[1];
        if (!coefficient || !isHead(denominator, builtins, BuiltinId::Power)
            || denominator.asCall().arguments.size() != 2)
            return std::nullopt;
        const Expr& logarithm = denominator.asCall().arguments[0];
        const auto power = positiveBoundedInteger(
            denominator.asCall().arguments[1], maximumPower);
        if (!power || *power < 2
            || !isHead(logarithm, builtins, BuiltinId::Log)
            || logarithm.asCall().arguments.size() != 1)
            return std::nullopt;
        return InverseLogPowerKernel{
            *coefficient, logarithm.asCall().arguments[0], *power};
    }
    if (!isHead(expression, builtins, BuiltinId::Power)
        || expression.asCall().arguments.size() != 2)
        return std::nullopt;
    const Expr& logarithm = expression.asCall().arguments[0];
    const auto exponent = expression::exact::realRational(
        expression.asCall().arguments[1]);
    if (!exponent || !exponent->isInteger()
        || !exponent->numerator().isNegative()
        || !isHead(logarithm, builtins, BuiltinId::Log)
        || logarithm.asCall().arguments.size() != 1)
        return std::nullopt;
    const auto magnitude = numeric::tryToUint64(-exponent->numerator());
    if (!magnitude || *magnitude < 2 || *magnitude > maximumPower)
        return std::nullopt;
    return InverseLogPowerKernel{
        Rational{BigInt{1}}, logarithm.asCall().arguments[0],
        static_cast<std::size_t>(*magnitude)};
}

[[nodiscard]] Expr rischRationalFunctionToExpr(
    const risch::RationalFunction& value,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    if (value.numerator.isZero())
        return integer(0);
    Expr numerator = polynomialToExpandedExpr(value.numerator, variable, builtins);
    if (value.denominator.degree() == 0
        && value.denominator.coefficient(0) == Rational{BigInt{1}})
        return numerator;
    return divide(
        builtins, mathematics, angles, std::move(numerator),
        polynomialToExpandedExpr(value.denominator, variable, builtins));
}

[[nodiscard]] Expr differentialPolynomialToExpr(
    const risch::DifferentialPolynomial& polynomial,
    const Expr& generator,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    Expr value = rischRationalFunctionToExpr(
        polynomial.coefficient(polynomial.degree()), variable,
        builtins, mathematics, angles);
    for (std::size_t exponent = polynomial.degree(); exponent != 0; --exponent)
        value = add(builtins, mathematics, angles, {
            multiply(builtins, mathematics, angles, {value, generator}),
            rischRationalFunctionToExpr(
                polynomial.coefficient(exponent - 1), variable,
                builtins, mathematics, angles)});
    return value;
}

using RischLaurentMap = std::map<std::int64_t, risch::RationalFunction>;

constexpr std::int64_t maximumRischLaurentExponent = 64;
constexpr std::size_t maximumRischLaurentTerms = 128;

[[nodiscard]] risch::RationalFunction rischConstantFunction(
    const Rational& value) {
    return risch::RationalFunction{
        RationalPolynomial{{value}},
        RationalPolynomial{{Rational{BigInt{1}}}}};
}

[[nodiscard]] bool rischFunctionBudgetOkay(
    const risch::RationalFunction& value) {
    return !value.denominator.isZero()
        && value.numerator.degree() <= 64
        && value.denominator.degree() <= 64
        && value.numerator.coefficients().size() <= 128
        && value.denominator.coefficients().size() <= 128;
}

[[nodiscard]] std::optional<risch::RationalFunction>
toRischRationalFunction(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins) {
    const auto form = toRationalFunctionForm(expression, variable, builtins);
    if (!form || form->denominator.isZero())
        return std::nullopt;
    risch::RationalFunction result = risch::canonicalizeRationalFunction(
        risch::RationalFunction{form->numerator, form->denominator});
    if (!rischFunctionBudgetOkay(result))
        return std::nullopt;
    return result;
}

void normalizeRischLaurent(RischLaurentMap& value) {
    for (auto iterator = value.begin(); iterator != value.end();) {
        iterator->second = risch::canonicalizeRationalFunction(
            std::move(iterator->second));
        if (iterator->second.numerator.isZero())
            iterator = value.erase(iterator);
        else
            ++iterator;
    }
}

[[nodiscard]] bool rischLaurentBudgetOkay(const RischLaurentMap& value) {
    if (value.size() > maximumRischLaurentTerms)
        return false;
    for (const auto& [exponent, coefficient] : value)
        if (exponent < -maximumRischLaurentExponent
            || exponent > maximumRischLaurentExponent
            || !rischFunctionBudgetOkay(coefficient))
            return false;
    return true;
}

[[nodiscard]] std::optional<RischLaurentMap> addRischLaurent(
    RischLaurentMap lhs,
    const RischLaurentMap& rhs,
    bool subtractRight = false) {
    for (const auto& [exponent, coefficient] : rhs) {
        const risch::RationalFunction signedCoefficient = subtractRight
            ? risch::subtractRationalFunctionsExact(
                rischConstantFunction(Rational{BigInt{0}}), coefficient)
            : coefficient;
        auto [iterator, inserted] = lhs.try_emplace(
            exponent, signedCoefficient);
        if (!inserted)
            iterator->second = risch::addRationalFunctionsExact(
                iterator->second, signedCoefficient);
    }
    normalizeRischLaurent(lhs);
    if (!rischLaurentBudgetOkay(lhs))
        return std::nullopt;
    return lhs;
}

[[nodiscard]] std::optional<RischLaurentMap> multiplyRischLaurent(
    const RischLaurentMap& lhs,
    const RischLaurentMap& rhs) {
    if (lhs.empty() || rhs.empty())
        return RischLaurentMap{};
    if (lhs.size() > maximumRischLaurentTerms / rhs.size())
        return std::nullopt;
    RischLaurentMap result;
    for (const auto& [leftExponent, leftCoefficient] : lhs) {
        for (const auto& [rightExponent, rightCoefficient] : rhs) {
            const std::int64_t exponent = leftExponent + rightExponent;
            if (exponent < -maximumRischLaurentExponent
                || exponent > maximumRischLaurentExponent)
                return std::nullopt;
            const risch::RationalFunction product =
                risch::multiplyRationalFunctionsExact(
                    leftCoefficient, rightCoefficient);
            auto [iterator, inserted] = result.try_emplace(exponent, product);
            if (!inserted)
                iterator->second = risch::addRationalFunctionsExact(
                    iterator->second, product);
        }
    }
    normalizeRischLaurent(result);
    if (!rischLaurentBudgetOkay(result))
        return std::nullopt;
    return result;
}

[[nodiscard]] std::optional<RischLaurentMap> powerRischLaurent(
    RischLaurentMap base,
    const BigInt& exponent) {
    const BigInt magnitudeInteger = exponent.isNegative() ? -exponent : exponent;
    const auto magnitude = numeric::tryToUint64(magnitudeInteger);
    if (!magnitude || *magnitude > 32)
        return std::nullopt;
    RischLaurentMap result{{
        0, rischConstantFunction(Rational{BigInt{1}})}};
    std::uint64_t remaining = *magnitude;
    while (remaining != 0) {
        if ((remaining & 1U) != 0) {
            auto product = multiplyRischLaurent(result, base);
            if (!product)
                return std::nullopt;
            result = std::move(*product);
        }
        remaining >>= 1U;
        if (remaining != 0) {
            auto square = multiplyRischLaurent(base, base);
            if (!square)
                return std::nullopt;
            base = std::move(*square);
        }
    }
    if (!exponent.isNegative())
        return result;
    if (result.size() != 1 || result.begin()->second.numerator.isZero())
        return std::nullopt;
    const auto inverse = risch::divideRationalFunctionsExact(
        rischConstantFunction(Rational{BigInt{1}}), result.begin()->second);
    if (!inverse)
        return std::nullopt;
    const std::int64_t inverseExponent = -result.begin()->first;
    if (inverseExponent < -maximumRischLaurentExponent
        || inverseExponent > maximumRischLaurentExponent)
        return std::nullopt;
    return RischLaurentMap{{inverseExponent, *inverse}};
}

[[nodiscard]] std::optional<RischLaurentMap> parseRischLaurent(
    const Expr& expression,
    const expression::Symbol& generator,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    std::size_t depth = 0) {
    if (depth > 128)
        return std::nullopt;
    if (!containsSymbol(expression, generator)) {
        const auto coefficient = toRischRationalFunction(
            expression, variable, builtins);
        if (!coefficient)
            return std::nullopt;
        if (coefficient->numerator.isZero())
            return RischLaurentMap{};
        return RischLaurentMap{{0, *coefficient}};
    }
    if (expression.isSymbol()
        && expression.asSymbol().sameIdentity(generator))
        return RischLaurentMap{{
            1, rischConstantFunction(Rational{BigInt{1}})}};
    if (!expression.isCall())
        return std::nullopt;
    const auto* definition = builtins.find(expression.asCall().head);
    if (!definition)
        return std::nullopt;
    const auto& arguments = expression.asCall().arguments;

    if (definition->id == BuiltinId::Negate && arguments.size() == 1) {
        auto inner = parseRischLaurent(
            arguments[0], generator, variable, builtins, depth + 1);
        if (!inner)
            return std::nullopt;
        return addRischLaurent({}, *inner, true);
    }
    if (definition->id == BuiltinId::Add
        || definition->id == BuiltinId::Multiply) {
        RischLaurentMap accumulated;
        if (definition->id == BuiltinId::Multiply)
            accumulated.emplace(
                0, rischConstantFunction(Rational{BigInt{1}}));
        for (const Expr& argument : arguments) {
            auto part = parseRischLaurent(
                argument, generator, variable, builtins, depth + 1);
            if (!part)
                return std::nullopt;
            auto next = definition->id == BuiltinId::Add
                ? addRischLaurent(std::move(accumulated), *part)
                : multiplyRischLaurent(accumulated, *part);
            if (!next)
                return std::nullopt;
            accumulated = std::move(*next);
        }
        return accumulated;
    }
    if ((definition->id == BuiltinId::Subtract
            || definition->id == BuiltinId::Divide)
        && arguments.size() == 2) {
        auto lhs = parseRischLaurent(
            arguments[0], generator, variable, builtins, depth + 1);
        auto rhs = parseRischLaurent(
            arguments[1], generator, variable, builtins, depth + 1);
        if (!lhs || !rhs)
            return std::nullopt;
        if (definition->id == BuiltinId::Subtract)
            return addRischLaurent(std::move(*lhs), *rhs, true);
        if (rhs->size() != 1 || rhs->begin()->second.numerator.isZero())
            return std::nullopt;
        const auto inverseCoefficient = risch::divideRationalFunctionsExact(
            rischConstantFunction(Rational{BigInt{1}}),
            rhs->begin()->second);
        if (!inverseCoefficient)
            return std::nullopt;
        const std::int64_t inverseExponent = -rhs->begin()->first;
        if (inverseExponent < -maximumRischLaurentExponent
            || inverseExponent > maximumRischLaurentExponent)
            return std::nullopt;
        return multiplyRischLaurent(
            *lhs, RischLaurentMap{{inverseExponent, *inverseCoefficient}});
    }
    if (definition->id == BuiltinId::Power && arguments.size() == 2) {
        auto base = parseRischLaurent(
            arguments[0], generator, variable, builtins, depth + 1);
        const auto exponent = expression::exact::realRational(arguments[1]);
        if (!base || !exponent || !exponent->isInteger())
            return std::nullopt;
        return powerRischLaurent(std::move(*base), exponent->numerator());
    }
    return std::nullopt;
}

struct RischPrimitiveFraction final {
    RischLaurentMap numerator;
    RischLaurentMap denominator{{
        0, rischConstantFunction(Rational{BigInt{1}})}};
};

[[nodiscard]] bool rischPolynomialMapOkay(const RischLaurentMap& value) {
    return std::ranges::all_of(value, [](const auto& term) {
        return term.first >= 0;
    }) && rischLaurentBudgetOkay(value);
}

[[nodiscard]] std::optional<RischLaurentMap> powerRischPolynomial(
    RischLaurentMap base,
    std::uint64_t exponent) {
    RischLaurentMap result{{
        0, rischConstantFunction(Rational{BigInt{1}})}};
    while (exponent != 0) {
        if ((exponent & 1U) != 0) {
            auto product = multiplyRischLaurent(result, base);
            if (!product || !rischPolynomialMapOkay(*product))
                return std::nullopt;
            result = std::move(*product);
        }
        exponent >>= 1U;
        if (exponent != 0) {
            auto square = multiplyRischLaurent(base, base);
            if (!square || !rischPolynomialMapOkay(*square))
                return std::nullopt;
            base = std::move(*square);
        }
    }
    return result;
}

[[nodiscard]] std::optional<RischPrimitiveFraction> addRischPrimitiveFractions(
    const RischPrimitiveFraction& lhs,
    const RischPrimitiveFraction& rhs,
    bool subtractRight = false) {
    auto leftNumerator = multiplyRischLaurent(
        lhs.numerator, rhs.denominator);
    auto rightNumerator = multiplyRischLaurent(
        rhs.numerator, lhs.denominator);
    auto denominator = multiplyRischLaurent(
        lhs.denominator, rhs.denominator);
    if (!leftNumerator || !rightNumerator || !denominator)
        return std::nullopt;
    auto numerator = addRischLaurent(
        std::move(*leftNumerator), *rightNumerator, subtractRight);
    if (!numerator || !rischPolynomialMapOkay(*numerator)
        || !rischPolynomialMapOkay(*denominator)
        || denominator->empty())
        return std::nullopt;
    return RischPrimitiveFraction{
        std::move(*numerator), std::move(*denominator)};
}

[[nodiscard]] std::optional<RischPrimitiveFraction>
multiplyRischPrimitiveFractions(
    const RischPrimitiveFraction& lhs,
    const RischPrimitiveFraction& rhs) {
    auto numerator = multiplyRischLaurent(lhs.numerator, rhs.numerator);
    auto denominator = multiplyRischLaurent(
        lhs.denominator, rhs.denominator);
    if (!numerator || !denominator
        || !rischPolynomialMapOkay(*numerator)
        || !rischPolynomialMapOkay(*denominator)
        || denominator->empty())
        return std::nullopt;
    return RischPrimitiveFraction{
        std::move(*numerator), std::move(*denominator)};
}

[[nodiscard]] std::optional<RischPrimitiveFraction> powerRischPrimitiveFraction(
    const RischPrimitiveFraction& value,
    const BigInt& exponent) {
    const BigInt magnitudeInteger = exponent.isNegative() ? -exponent : exponent;
    const auto magnitude = numeric::tryToUint64(magnitudeInteger);
    if (!magnitude || *magnitude > 32)
        return std::nullopt;
    auto numerator = powerRischPolynomial(value.numerator, *magnitude);
    auto denominator = powerRischPolynomial(value.denominator, *magnitude);
    if (!numerator || !denominator)
        return std::nullopt;
    if (exponent.isNegative())
        std::swap(numerator, denominator);
    if (denominator->empty())
        return std::nullopt;
    return RischPrimitiveFraction{
        std::move(*numerator), std::move(*denominator)};
}

[[nodiscard]] std::optional<RischPrimitiveFraction> parseRischPrimitiveFraction(
    const Expr& expression,
    const expression::Symbol& generator,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    std::size_t depth = 0) {
    if (depth > 128)
        return std::nullopt;
    if (!containsSymbol(expression, generator)) {
        const auto coefficient = toRischRationalFunction(
            expression, variable, builtins);
        if (!coefficient)
            return std::nullopt;
        RischPrimitiveFraction result;
        if (!coefficient->numerator.isZero())
            result.numerator.emplace(0, *coefficient);
        return result;
    }
    if (expression.isSymbol()
        && expression.asSymbol().sameIdentity(generator))
        return RischPrimitiveFraction{
            RischLaurentMap{{
                1, rischConstantFunction(Rational{BigInt{1}})}},
            RischLaurentMap{{
                0, rischConstantFunction(Rational{BigInt{1}})}}};
    if (!expression.isCall())
        return std::nullopt;
    const auto* definition = builtins.find(expression.asCall().head);
    if (!definition)
        return std::nullopt;
    const auto& arguments = expression.asCall().arguments;

    if (definition->id == BuiltinId::Negate && arguments.size() == 1) {
        auto inner = parseRischPrimitiveFraction(
            arguments[0], generator, variable, builtins, depth + 1);
        if (!inner)
            return std::nullopt;
        auto numerator = addRischLaurent({}, inner->numerator, true);
        if (!numerator)
            return std::nullopt;
        inner->numerator = std::move(*numerator);
        return inner;
    }
    if (definition->id == BuiltinId::Add
        || definition->id == BuiltinId::Multiply) {
        RischPrimitiveFraction accumulated;
        if (definition->id == BuiltinId::Multiply)
            accumulated.numerator.emplace(
                0, rischConstantFunction(Rational{BigInt{1}}));
        for (const Expr& argument : arguments) {
            auto part = parseRischPrimitiveFraction(
                argument, generator, variable, builtins, depth + 1);
            if (!part)
                return std::nullopt;
            auto next = definition->id == BuiltinId::Add
                ? addRischPrimitiveFractions(accumulated, *part)
                : multiplyRischPrimitiveFractions(accumulated, *part);
            if (!next)
                return std::nullopt;
            accumulated = std::move(*next);
        }
        return accumulated;
    }
    if ((definition->id == BuiltinId::Subtract
            || definition->id == BuiltinId::Divide)
        && arguments.size() == 2) {
        auto lhs = parseRischPrimitiveFraction(
            arguments[0], generator, variable, builtins, depth + 1);
        auto rhs = parseRischPrimitiveFraction(
            arguments[1], generator, variable, builtins, depth + 1);
        if (!lhs || !rhs)
            return std::nullopt;
        if (definition->id == BuiltinId::Subtract)
            return addRischPrimitiveFractions(*lhs, *rhs, true);
        if (rhs->numerator.empty())
            return std::nullopt;
        return multiplyRischPrimitiveFractions(
            *lhs, RischPrimitiveFraction{
                rhs->denominator, rhs->numerator});
    }
    if (definition->id == BuiltinId::Power && arguments.size() == 2) {
        auto base = parseRischPrimitiveFraction(
            arguments[0], generator, variable, builtins, depth + 1);
        const auto exponent = expression::exact::realRational(arguments[1]);
        if (!base || !exponent || !exponent->isInteger())
            return std::nullopt;
        return powerRischPrimitiveFraction(*base, exponent->numerator());
    }
    return std::nullopt;
}

[[nodiscard]] risch::DifferentialPolynomial rischMapToDifferentialPolynomial(
    const RischLaurentMap& value) {
    if (value.empty())
        return {};
    const std::size_t degree = static_cast<std::size_t>(value.rbegin()->first);
    std::vector<risch::RationalFunction> coefficients(degree + 1);
    for (const auto& [exponent, coefficient] : value)
        coefficients[static_cast<std::size_t>(exponent)] = coefficient;
    return risch::DifferentialPolynomial{std::move(coefficients)};
}

[[nodiscard]] Expr differentialRationalFunctionToExpr(
    const risch::DifferentialRationalFunction& value,
    const Expr& generator,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    Expr numerator = differentialPolynomialToExpr(
        value.numerator, generator, variable,
        builtins, mathematics, angles);
    const Expr denominator = differentialPolynomialToExpr(
        value.denominator, generator, variable,
        builtins, mathematics, angles);
    if (isOne(denominator))
        return numerator;
    return divide(
        builtins, mathematics, angles,
        std::move(numerator), denominator);
}

[[nodiscard]] Expr rischLaurentToExpr(
    const std::vector<risch::ExponentialLaurentTerm>& terms,
    const Expr& generator,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    std::vector<Expr> expressions;
    expressions.reserve(terms.size());
    for (const risch::ExponentialLaurentTerm& term : terms) {
        Expr generatorPower = term.exponent == 1
            ? generator
            : power(
                builtins, mathematics, angles,
                generator, integer(term.exponent));
        expressions.push_back(multiply(
            builtins, mathematics, angles, {
                rischRationalFunctionToExpr(
                    term.coefficient, variable,
                    builtins, mathematics, angles),
                std::move(generatorPower)}));
    }
    if (expressions.empty())
        return integer(0);
    return add(builtins, mathematics, angles, std::move(expressions));
}

// Dt/tの原始函数には指数自体を使える。これは局所的な原始函数の選択であり，
// 大域的には誤りであるlog(exp(u))=uの簡約ではない。
[[nodiscard]] Expr materializeGeneratorLog(
    const Expr& expression,
    const expression::Symbol& generator,
    const Expr& exponent,
    const evaluation::BuiltinRegistry& builtins) {
    if (!expression.isCall())
        return expression;
    const auto& arguments = expression.asCall().arguments;
    if (isHead(expression, builtins, BuiltinId::Log) && arguments.size() == 1
        && arguments[0].isSymbol() && arguments[0].asSymbol().sameIdentity(generator))
        return exponent;
    std::vector<Expr> rewritten;
    for (const Expr& argument : arguments)
        rewritten.push_back(materializeGeneratorLog(argument, generator, exponent, builtins));
    return Expr::rebuildCall(expression.asCall(), std::move(rewritten));
}

[[nodiscard]] std::optional<risch::TowerRationalFunction> parseTowerRational(
    const Expr& expression, risch::RationalTowerField& field,
    const evaluation::BuiltinRegistry& builtins, std::size_t& nodes,
    std::size_t depth = 0, bool denominatorContext = false,
    risch::RischFailure* parseFailure = nullptr) {
    if (++nodes > 512 || depth > 24 || field.failure() != risch::RischFailure::None) {
        if(parseFailure) *parseFailure=field.failure()!=risch::RischFailure::None ? field.failure()
            : nodes>512 ? risch::RischFailure::CoefficientCountLimit : risch::RischFailure::TowerDepthLimit;
        return std::nullopt;
    }
    if (const auto value = expression::exact::realRational(expression)) return field.constant(*value);
    if (expression.isSymbol()) {
        for (std::size_t i = 0; i < field.variables().size(); ++i)
            if (expression.asSymbol().sameIdentity(field.variables()[i])) return field.variable(i);
        return std::nullopt;
    }
    if (!expression.isCall()) return std::nullopt;
    const auto* definition = builtins.find(expression.asCall().head);
    if (!definition) return std::nullopt;
    const auto& arguments = expression.asCall().arguments;
    const auto parse = [&](const Expr& value, bool inDenominator = false) {
        return parseTowerRational(value, field, builtins, nodes, depth + 1, inDenominator,parseFailure);
    };
    if (definition->id == BuiltinId::Negate && arguments.size() == 1) {
        const auto value = parse(arguments[0], denominatorContext);
        return value ? std::optional{field.subtract(field.constant(Rational{BigInt{0}}), *value)} : std::nullopt;
    }
    if (definition->id == BuiltinId::Add || definition->id == BuiltinId::Multiply) {
        auto result = field.constant(Rational{BigInt{definition->id == BuiltinId::Multiply ? 1 : 0}});
        for (const auto& argument : arguments) {
            const auto value = parse(argument, denominatorContext);
            if (!value) return std::nullopt;
            result = definition->id == BuiltinId::Add ? field.add(result, *value) : field.multiply(result, *value);
        }
        if (denominatorContext) field.rememberDenominator(result.numerator);
        return result;
    }
    if ((definition->id == BuiltinId::Subtract || definition->id == BuiltinId::Divide) && arguments.size() == 2) {
        const auto lhs = parse(arguments[0], denominatorContext);
        const auto rhs = parse(arguments[1], denominatorContext || definition->id == BuiltinId::Divide);
        if (!lhs || !rhs) return std::nullopt;
        return definition->id == BuiltinId::Subtract ? field.subtract(*lhs, *rhs) : field.divide(*lhs, *rhs);
    }
    if (definition->id == BuiltinId::Power && arguments.size() == 2) {
        const auto exponent = expression::exact::realRational(arguments[1]);
        if (!exponent || !exponent->isInteger()) return std::nullopt;
        if(exponent->numerator().abs()>BigInt{64}) {
            if(parseFailure) *parseFailure=risch::RischFailure::DegreeLimit;
            return std::nullopt;
        }
        const auto value = parse(arguments[0], denominatorContext || exponent->numerator().isNegative());
        if (!value) return std::nullopt;
        if (denominatorContext || exponent->numerator().isNegative()) field.rememberDenominator(value->numerator);
        const auto magnitude = numeric::tryToUint64(exponent->numerator().abs());
        const auto signedExponent = exponent->numerator().isNegative() ? -static_cast<std::int64_t>(*magnitude)
            : static_cast<std::int64_t>(*magnitude);
        return field.power(*value, signedExponent);
    }
    return std::nullopt;
}

[[nodiscard]] Expr towerRationalToExpr(
    const risch::TowerRationalFunction& value, const risch::DifferentialTower& tower,
    const evaluation::BuiltinRegistry& builtins, const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    Expr result = divide(builtins, mathematics, angles,
        polynomialToExpandedExpr(value.numerator, builtins), polynomialToExpandedExpr(value.denominator, builtins));
    for (std::size_t i = tower.depth(); i-- > 0;)
        result = substituteSymbol(result, tower.extensions()[i].generator(), tower.extensions()[i].source());
    return simplify(result, builtins, mathematics, angles);
}

[[nodiscard]] risch::RischOptions towerIntegrationOptions() {
    risch::RischOptions options;
    options.maximumTowerDepth = 3;
    options.maximumHermiteDegree = 32;
    options.maximumRdeDegree = 64;
    options.maximumBivariateCoefficients = 512;
    options.maximumIntermediateBits = 4096;
    options.maximumRdeMatrixEntries = 16384;
    options.maximumRdeSteps = 262144;
    options.maximumDifferentialOperations = 131072;
    return options;
}

[[nodiscard]] std::optional<Expr> integrateTwoLevelRisch(
    const Expr& expression,
    const risch::DifferentialTowerRecognitionResult& recognized,
    const evaluation::BuiltinRegistry& builtins, const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles, std::size_t depth) {
    std::vector<expression::Symbol> variables{recognized.tower.baseVariable()};
    for (const auto& extension : recognized.tower.extensions()) variables.push_back(extension.generator());
    risch::RationalTowerField field{variables, towerIntegrationOptions()};
    std::size_t nodes = 0;
    risch::RischFailure parseFailure=risch::RischFailure::None;
    for (std::size_t i = 0; i < recognized.tower.depth(); ++i) {
        const auto coefficient = parseTowerRational(recognized.tower.extensions()[i].differentialCoefficient(), field, builtins, nodes,0,false,&parseFailure);
        if (!coefficient) {
            recordRischFailure(expression,recognized.tower.baseVariable(),builtins,parseFailure);
            return std::nullopt;
        }
        const auto derivative = recognized.tower.extensions()[i].kind() == risch::DifferentialExtensionKind::Exponential
            ? field.multiply(*coefficient, field.variable(i + 1)) : *coefficient;
        field.setDerivative(i + 1, derivative);
    }
    const auto input = parseTowerRational(recognized.rewrittenExpression, field, builtins, nodes,0,false,&parseFailure);
    if (!input || field.failure() != risch::RischFailure::None) {
        recordRischFailure(expression,recognized.tower.baseVariable(),builtins,
            field.failure()!=risch::RischFailure::None ? field.failure() : parseFailure);
        return std::nullopt;
    }
    evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::IntegrationCandidate, nodes);

    // 上位の指数函数に関するLaurent項には，Q(x)ではなくQ(x,t1)上のRDEを使う。
    const auto& upper = recognized.tower.extensions().back();
    if (upper.kind() == risch::DifferentialExtensionKind::Exponential) {
        const auto& symbol = variables.back();
        std::optional<std::size_t> denominatorExponent;
        bool laurent = true;
        for (const auto& term : input->denominator.terms()) {
            const auto exponent = term.monomial.exponentOf(symbol);
            if (denominatorExponent && *denominatorExponent != exponent) laurent = false;
            denominatorExponent = exponent;
        }
        if (laurent && denominatorExponent) {
            std::vector<PolynomialTerm> denominatorTerms;
            for (const auto& term : input->denominator.terms())
                denominatorTerms.push_back({term.monomial.without(symbol), term.coefficient});
            std::map<std::int64_t, std::vector<PolynomialTerm>> grouped;
            for (const auto& term : input->numerator.terms())
                grouped[static_cast<std::int64_t>(term.monomial.exponentOf(symbol))
                    - static_cast<std::int64_t>(*denominatorExponent)].push_back({term.monomial.without(symbol), term.coefficient});
            std::size_t coefficientNodes = 0;
            const auto coefficient = parseTowerRational(upper.differentialCoefficient(), field, builtins, coefficientNodes);
            auto primitive = field.constant(Rational{BigInt{0}});
            std::vector<Expr> terms;
            bool complete = coefficient.has_value();
            for (const auto& [exponent, numeratorTerms] : grouped) {
                risch::TowerRationalFunction rhs{MultivariateRationalPolynomial{numeratorTerms},
                    MultivariateRationalPolynomial{denominatorTerms}};
                if (exponent == 0) {
                    Expr lower = integrateCore(towerRationalToExpr(rhs, recognized.tower, builtins, mathematics, angles),
                        recognized.tower.baseVariable(), builtins, mathematics, angles, depth + 1);
                    if (containsHead(lower, builtins, BuiltinId::SymbolicIntegral)) { complete = false; break; }
                    terms.push_back(std::move(lower));
                    continue;
                }
                if (!coefficient) { complete = false; break; }
                auto solved = field.solve(field.multiply(field.constant(Rational{BigInt{exponent}}), *coefficient), rhs, variables.size() - 1);
                if (!solved || !solved.value->exactVerified) {
                    const bool proof=solved.failure==risch::RischFailure::NoRationalSolution && field.hasCertifiedMonomials(variables.size());
                    recordRischFailure(expression,recognized.tower.baseVariable(),builtins,solved.failure,proof);
                    complete=false; break;
                }
                primitive = field.add(primitive, field.multiply(solved.value->solution, field.power(field.variable(variables.size() - 1), exponent)));
            }
            if (complete && field.failure() == risch::RischFailure::None) {
                terms.push_back(towerRationalToExpr(primitive, recognized.tower, builtins, mathematics, angles));
                return add(builtins, mathematics, angles, std::move(terms));
            }
        }
    }
    // 実際の下位係数体の塔の上で，通常のHermite簡約を行う。
    const auto reduced=field.hermiteReduce(*input,variables.size());
    if(!reduced) recordRischFailure(expression,recognized.tower.baseVariable(),builtins,reduced.failure);
    if(reduced && !reduced.value->remainder.numerator.isZero()
        && reduced.value->remainder.denominator.degree(variables.back())) {
        const auto obstruction=field.hasNonConstantResidue(reduced.value->remainder,variables.size());
        if(obstruction && *obstruction.value)
            recordRischFailure(expression,recognized.tower.baseVariable(),builtins,risch::RischFailure::NoRationalSolution,true,
                "a normal pole has a provably nonconstant differential residue; the residue criterion proves that no elementary antiderivative exists; a special-function antiderivative may still exist");
        else if(risch::isRischResourceLimit(obstruction.failure))
            recordRischFailure(expression,recognized.tower.baseVariable(),builtins,obstruction.failure);
    }
    if (reduced && reduced.value->exactVerified
        && (!reduced.value->rationalPart.numerator.isZero() || !reduced.value->logarithmicPart.empty())) {
        std::vector<Expr> terms{towerRationalToExpr(reduced.value->rationalPart,recognized.tower,builtins,mathematics,angles)};
        for (const auto& term:reduced.value->logarithmicPart)
            terms.push_back(multiply(builtins,mathematics,angles,{rational(term.coefficient),
                call(builtins,BuiltinId::Log,{towerRationalToExpr(term.argument,recognized.tower,builtins,mathematics,angles)})}));
        if (!reduced.value->remainder.numerator.isZero()) {
            auto lower=integrateCore(towerRationalToExpr(reduced.value->remainder,recognized.tower,builtins,mathematics,angles),
                recognized.tower.baseVariable(),builtins,mathematics,angles,depth+1);
            if (!containsHead(lower,builtins,BuiltinId::SymbolicIntegral)) {
                terms.push_back(std::move(lower));
                return add(builtins,mathematics,angles,std::move(terms));
            }
        } else return add(builtins,mathematics,angles,std::move(terms));
    }
    if (field.failure()!=risch::RischFailure::None) {
        recordRischFailure(expression,recognized.tower.baseVariable(),builtins,field.failure());
        return std::nullopt;
    }
    // 残った有理函数の候補には，有限探索の方針を明示的に保つ。
    const auto solution = field.solve(field.constant(Rational{BigInt{0}}), *input, variables.size());
    if (!solution || !solution.value->exactVerified) {
        recordRischFailure(expression,recognized.tower.baseVariable(),builtins,solution.failure);
        return std::nullopt;
    }
    return towerRationalToExpr(solution.value->solution, recognized.tower, builtins, mathematics, angles);
}

[[nodiscard]] std::optional<Expr> integrateExponentialDilogSpan(
    const Expr& expression, const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins, const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    if (!containsHead(expression, builtins, BuiltinId::Exp)) return std::nullopt;
    if (isHead(expression, builtins, BuiltinId::Log) && expression.asCall().arguments.size() == 1) {
        const auto& argument = expression.asCall().arguments[0];
        if (isHead(argument, builtins, BuiltinId::Add) && argument.asCall().arguments.size() == 2) {
            const auto& terms = argument.asCall().arguments;
            const Expr* exponentialTerm = isOne(terms[0]) ? &terms[1] : isOne(terms[1]) ? &terms[0] : nullptr;
            if (exponentialTerm) {
                const auto split = splitConstantFactor(*exponentialTerm, variable, builtins, mathematics, angles);
                const auto scale = expression::exact::realRational(split.constant);
                if (scale && !scale->isZero() && isHead(split.dependent, builtins, BuiltinId::Exp)
                    && split.dependent.asCall().arguments.size() == 1) {
                    const auto slope = expression::exact::realRational(differentiateExpression(
                        split.dependent.asCall().arguments[0], variable, builtins, mathematics, angles));
                    if (slope && !slope->isZero())
                        return divide(builtins, mathematics, angles, negate(builtins, mathematics, angles,
                            call(builtins, BuiltinId::Polylog, {integer(2),
                                multiply(builtins, mathematics, angles, {rational(-*scale), split.dependent})})), rational(*slope));
                }
            }
        }
    }
    symbols::SymbolTable symbols;
    const auto recognized = risch::recognizeDifferentialTower(expression, variable, symbols, builtins, mathematics, angles);
    if (!recognized.complete() || recognized.tower.depth() != 1) return std::nullopt;
    const auto& extension = recognized.tower.extensions()[0];
    if (extension.kind() != risch::DifferentialExtensionKind::Exponential
        || extension.source().asCall().arguments.size() != 1
        || extension.source().asCall().arguments[0] != Expr{variable}) return std::nullopt;
    risch::RationalTowerField field{{variable, extension.generator()}, towerIntegrationOptions()};
    const auto x = field.variable(0), t = field.variable(1), one = field.constant(Rational{BigInt{1}});
    field.setDerivative(1, t);
    std::size_t nodes = 0;
    const auto input = parseTowerRational(recognized.rewrittenExpression, field, builtins, nodes);
    if (!input) return std::nullopt;
    const auto denominator = field.add(one, t), reciprocal = field.divide(one, denominator);
    const auto logarithmicDerivative = field.divide(t, denominator);
    std::vector<risch::TowerRationalFunction> derivatives{
        one, field.multiply(field.constant(Rational{BigInt{2}}), x), logarithmicDerivative,
        field.derivative(reciprocal), field.derivative(field.multiply(x, reciprocal)),
        field.multiply(x, logarithmicDerivative)};
    const auto solved = field.solveConstantSpan(derivatives, *input);
    if (!solved) return std::nullopt;
    const Expr e = extension.source(), log = call(builtins, BuiltinId::Log, {add(builtins, mathematics, angles, {integer(1), e})});
    const Expr inverse = divide(builtins, mathematics, angles, integer(1), add(builtins, mathematics, angles, {integer(1), e}));
    std::vector<Expr> primitives{Expr{variable}, power(builtins, mathematics, angles, Expr{variable}, integer(2)), log,
        inverse, multiply(builtins, mathematics, angles, {Expr{variable}, inverse}),
        add(builtins, mathematics, angles, {multiply(builtins, mathematics, angles, {Expr{variable}, log}),
            call(builtins, BuiltinId::Polylog, {integer(2), negate(builtins, mathematics, angles, e)})})};
    std::vector<Expr> terms;
    for (std::size_t i = 0; i < primitives.size(); ++i)
        if (!solved.value->at(i).isZero()) terms.push_back(multiply(builtins, mathematics, angles,
            {rational(solved.value->at(i)), primitives[i]}));
    return add(builtins, mathematics, angles, std::move(terms));
}

[[nodiscard]] bool quadraticCoefficientWithinBudget(const risch::RationalFunction& value) {
    if (value.denominator.isZero() || value.numerator.degree() > 64 || value.denominator.degree() > 64) return false;
    for (const auto* polynomial : {&value.numerator, &value.denominator})
        for (const auto& coefficient : polynomial->coefficients())
            if (coefficient.numerator().bitLength() > 8192 || coefficient.denominator().bitLength() > 8192) return false;
    return true;
}

[[nodiscard]] std::optional<risch::QuadraticDifferentialElement> parseQuadraticElement(
    const Expr& expression, const RationalPolynomial& radicand, risch::QuadraticDifferentialField& field,
    const expression::Symbol& variable, const evaluation::BuiltinRegistry& builtins, std::size_t& nodes,
    std::size_t depth = 0) {
    if (++nodes > 512 || depth > 24) return std::nullopt;
    if (const auto rationalValue = toRischRationalFunction(expression, variable, builtins))
        return risch::QuadraticDifferentialElement{*rationalValue, {}};
    if (!expression.isCall()) return std::nullopt;
    const auto* definition = builtins.find(expression.asCall().head);
    if (!definition) return std::nullopt;
    const auto& arguments = expression.asCall().arguments;
    if ((definition->id == BuiltinId::Sqrt && arguments.size() == 1)
        || (definition->id == BuiltinId::Power && arguments.size() == 2
            && expression::exact::realRational(arguments[1]) == Rational{BigInt{1}, BigInt{2}})) {
        const auto polynomial = toRationalPolynomial(arguments[0], variable, builtins, {32, 256});
        if (!polynomial || polynomial->coefficients() != radicand.coefficients()) return std::nullopt;
        return risch::QuadraticDifferentialElement{{}, rischConstantFunction(Rational{BigInt{1}})};
    }
    const auto parse = [&](const Expr& value) { return parseQuadraticElement(value, radicand, field, variable, builtins, nodes, depth + 1); };
    const auto checked = [](risch::QuadraticDifferentialElement value) -> std::optional<risch::QuadraticDifferentialElement> {
        if (!quadraticCoefficientWithinBudget(value.rationalPart) || !quadraticCoefficientWithinBudget(value.radicalPart)) return std::nullopt;
        return value;
    };
    const risch::QuadraticDifferentialElement minusOne{rischConstantFunction(Rational{BigInt{-1}}), {}};
    if (definition->id == BuiltinId::Negate && arguments.size() == 1) {
        const auto value = parse(arguments[0]); return value ? checked(field.multiply(minusOne, *value)) : std::nullopt;
    }
    if (definition->id == BuiltinId::Add || definition->id == BuiltinId::Multiply) {
        risch::QuadraticDifferentialElement result;
        if (definition->id == BuiltinId::Multiply) result.rationalPart = rischConstantFunction(Rational{BigInt{1}});
        for (const auto& argument : arguments) {
            const auto value = parse(argument); if (!value) return std::nullopt;
            const auto next = checked(definition->id == BuiltinId::Add ? field.add(result, *value) : field.multiply(result, *value));
            if (!next) return std::nullopt;
            result = *next;
        }
        return result;
    }
    if ((definition->id == BuiltinId::Divide || definition->id == BuiltinId::Subtract) && arguments.size() == 2) {
        const auto lhs = parse(arguments[0]), rhs = parse(arguments[1]); if (!lhs || !rhs) return std::nullopt;
        if (definition->id == BuiltinId::Subtract) return checked(field.add(*lhs, field.multiply(minusOne, *rhs)));
        field.rememberLogarithmicArgument(*rhs);
        const auto inverse = field.inverse(*rhs); return inverse ? checked(field.multiply(*lhs, *inverse)) : std::nullopt;
    }
    if (definition->id == BuiltinId::Power && arguments.size() == 2) {
        const auto exponent = expression::exact::realRational(arguments[1]);
        if (!exponent || !exponent->isInteger() || exponent->numerator().abs() > BigInt{64}) return std::nullopt;
        auto base = parse(arguments[0]); if (!base) return std::nullopt;
        if (exponent->numerator().isNegative()) {
            field.rememberLogarithmicArgument(*base);
            base = field.inverse(*base);
        }
        if (!base) return std::nullopt;
        auto magnitude = *numeric::tryToUint64(exponent->numerator().abs());
        risch::QuadraticDifferentialElement result{rischConstantFunction(Rational{BigInt{1}}), {}};
        while (magnitude) {
            if (magnitude & 1) { const auto next = checked(field.multiply(result, *base)); if (!next) return std::nullopt; result = *next; }
            magnitude >>= 1;
            if (magnitude) { base = checked(field.multiply(*base, *base)); if (!base) return std::nullopt; }
        }
        return result;
    }
    return std::nullopt;
}

[[nodiscard]] std::optional<Expr> integrateQuadraticRisch(
    const Expr& expression, const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins, const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles, std::size_t depth) {
    std::optional<RationalPolynomial> radicand;
    std::optional<Expr> radical;
    bool compatible = true;
    std::size_t nodes = 0;
    const auto collect = [&](auto&& self, const Expr& value) -> void {
        if (!compatible || ++nodes > 512) { compatible = false; return; }
        if (!value.isCall()) return;
        const auto& arguments = value.asCall().arguments;
        const bool isRadical = (isHead(value, builtins, BuiltinId::Sqrt) && arguments.size() == 1)
            || (isHead(value, builtins, BuiltinId::Power) && arguments.size() == 2
                && expression::exact::realRational(arguments[1]) == Rational{BigInt{1}, BigInt{2}});
        if (isRadical && containsVariable(arguments[0], variable)) {
            const auto polynomial = toRationalPolynomial(arguments[0], variable, builtins, {32, 256});
            if (!polynomial || (radicand && polynomial->coefficients() != radicand->coefficients())) {
                const auto degree=cappedPolynomialDegree(arguments[0],variable,builtins,32);
                if(!polynomial && degree && *degree>32) recordRischFailure(expression,variable,builtins,risch::RischFailure::DegreeLimit);
                compatible=false;return;
            }
            if (!radicand) { radicand = *polynomial; radical = value; }
            return;
        }
        for (const auto& argument : arguments) self(self, argument);
    };
    collect(collect, expression);
    if (!compatible || !radicand || !radical) return std::nullopt;
    auto options = towerIntegrationOptions(); options.maximumHermiteDegree = 64;
    risch::QuadraticDifferentialField field{*radicand, options};
    if (!field.valid()) return std::nullopt;
    nodes = 0;
    const auto input = parseQuadraticElement(expression, *radicand, field, variable, builtins, nodes);
    if (!input) return std::nullopt;
    evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::IntegrationCandidate, nodes);
    const auto reduced = field.integrate(*input);
    if (!reduced || !reduced.value->exactVerified) {
        if(risch::isRischResourceLimit(reduced.failure))recordRischFailure(expression,variable,builtins,reduced.failure);
        return std::nullopt;
    }
    const auto directMaterialize = [&](const risch::QuadraticDifferentialElement& value) {
        return add(builtins, mathematics, angles, {
            rischRationalFunctionToExpr(value.rationalPart, variable, builtins, mathematics, angles),
            multiply(builtins, mathematics, angles, {rischRationalFunctionToExpr(value.radicalPart, variable, builtins, mathematics, angles), *radical})});
    };
    const auto materialize = [&](const risch::QuadraticDifferentialElement& value) {
        // 逆数の座標が多項式なら，ノルムによる有理化を取り消す。
        // 元の式は消えず共役だけが消える正則点を維持し，選択済みの平方根の分岐を保つ。
        const auto inverted = field.inverse(value);
        if (inverted && inverted->rationalPart.denominator.degree() == 0
            && inverted->radicalPart.denominator.degree() == 0
            && (value.rationalPart.denominator.degree() || value.radicalPart.denominator.degree()))
            return divide(builtins, mathematics, angles, integer(1), directMaterialize(*inverted));
        return directMaterialize(value);
    };
    std::vector<Expr> terms;
    auto rationalPrimitive = risch::solveRationalDifferentialEquation(
        rischConstantFunction(Rational{BigInt{0}}), reduced.value->rationalRemainder, options);
    terms.push_back(materialize({rationalPrimitive ? rationalPrimitive.value->solution : risch::RationalFunction{},
                                reduced.value->radicalPrimitive}));
    for (const auto& logarithm : reduced.value->logarithmicPart)
        terms.push_back(multiply(builtins, mathematics, angles, {rational(logarithm.coefficient),
            call(builtins, BuiltinId::Log, {materialize(logarithm.argument)})}));
    if (!rationalPrimitive && !reduced.value->rationalRemainder.numerator.isZero()) {
        Expr lower = integrateCore(rischRationalFunctionToExpr(reduced.value->rationalRemainder, variable, builtins, mathematics, angles),
            variable, builtins, mathematics, angles, depth + 1);
        if (containsHead(lower, builtins, BuiltinId::SymbolicIntegral)) return std::nullopt;
        terms.push_back(std::move(lower));
    }
    return add(builtins, mathematics, angles, std::move(terms));
}

[[nodiscard]] std::optional<Expr> integrateAlgebraicExtension(
    const Expr& expression,const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,std::size_t depth) {
    std::optional<RationalPolynomial> p;
    std::optional<Expr> baseSource,rootSource,transcendental;
    std::size_t order=1,nodes=0;
    bool compatible=true;
    const auto collect=[&](auto&& self,const Expr& value) -> void {
        if (++nodes>512) { compatible=false; return; }
        if (!compatible || !value.isCall()) return;
        const auto& args=value.asCall().arguments;
        std::optional<Rational> exponent;
        if (isHead(value,builtins,BuiltinId::Sqrt) && args.size()==1) exponent=Rational{BigInt{1},BigInt{2}};
        else if (isHead(value,builtins,BuiltinId::Power) && args.size()==2) exponent=expression::exact::realRational(args[1]);
        if (exponent && !exponent->isInteger() && containsVariable(args[0],variable)) {
            const auto denominator=numeric::tryToUint64(exponent->denominator());
            const auto polynomial=toRationalPolynomial(args[0],variable,builtins,{32,256});
            if (!denominator || *denominator>8 || !polynomial || (p && p->coefficients()!=polynomial->coefficients())) {
                const auto degree=cappedPolynomialDegree(args[0],variable,builtins,32);
                if(!denominator || *denominator>8 || (!polynomial && degree && *degree>32))
                    recordRischFailure(expression,variable,builtins,risch::RischFailure::DegreeLimit);
                compatible=false; return;
            }
            if (!p) { p=*polynomial; baseSource=args[0]; }
            const auto gcd=[](std::size_t a,std::size_t b){while(b){const auto r=a%b;a=b;b=r;}return a;};
            order=order/gcd(order,static_cast<std::size_t>(*denominator))*static_cast<std::size_t>(*denominator);
            if (order>8) { recordRischFailure(expression,variable,builtins,risch::RischFailure::DegreeLimit);compatible=false; return; }
            if (exponent->numerator()==BigInt{1} && *denominator==order) rootSource=value;
            return;
        }
        if ((isHead(value,builtins,BuiltinId::Log) || isHead(value,builtins,BuiltinId::Exp))
            && containsVariable(value,variable)) {
            if (transcendental && *transcendental!=value) { compatible=false; return; }
            transcendental=value;
        }
        for (const auto& arg:args) self(self,arg);
    };
    collect(collect,expression);
    if (!compatible || !p || order<2 || !baseSource) return std::nullopt;
    if (!rootSource || (isHead(*rootSource,builtins,BuiltinId::Sqrt) && order!=2)
        || (isHead(*rootSource,builtins,BuiltinId::Power)
            && expression::exact::realRational(rootSource->asCall().arguments[1])!=Rational{BigInt{1},BigInt::fromUnsigned(order)}))
        rootSource=power(builtins,mathematics,angles,*baseSource,rational(Rational{BigInt{1},BigInt::fromUnsigned(order)}));
    auto options=towerIntegrationOptions(); options.maximumHermiteDegree=64;
    std::vector<risch::RationalFunction> relation(order+1);
    relation[0]={risch::negateRationalPolynomialExact(*p),RationalPolynomial{{Rational{BigInt{1}}}}};
    relation.back()=rischConstantFunction(Rational{BigInt{1}});
    risch::AlgebraicDifferentialField field{relation,options};
    if (!field.valid()) return std::nullopt;
    using Element=risch::AlgebraicDifferentialElement;
    const auto scalar=[&](const Rational& c){return field.constant(rischConstantFunction(c));};
    const auto algebraicPower=[&](Element base,std::int64_t k)->std::optional<Element> {
        if (k < -64 || k >64) return std::nullopt;
        if (k<0) { const auto inverse=field.inverse(base); if (!inverse) return std::nullopt; base=*inverse;k=-k; }
        auto result=scalar(Rational{BigInt{1}});
        while(k && field.valid()) { if(k&1)result=field.multiply(result,base);k>>=1;if(k)base=field.multiply(base,base); }
        return field.valid()?std::optional{result}:std::nullopt;
    };
    nodes=0;
    const auto parse=[&](auto&& self,const Expr& value,std::size_t level)->std::optional<Element> {
        if (++nodes>2048 || level>32 || !field.valid()) return std::nullopt;
        if (const auto q=toRischRationalFunction(value,variable,builtins)) return field.constant(*q);
        if (!value.isCall()) return std::nullopt;
        const auto* definition=builtins.find(value.asCall().head);
        if (!definition) return std::nullopt;
        const auto& args=value.asCall().arguments;
        if (definition->id==BuiltinId::Sqrt && args.size()==1) {
            const auto q=toRationalPolynomial(args[0],variable,builtins,{32,256});
            return q && q->coefficients()==p->coefficients() && order%2==0
                ?algebraicPower(field.generator(),static_cast<std::int64_t>(order/2)):std::nullopt;
        }
        if (definition->id==BuiltinId::Power && args.size()==2) {
            const auto exponent=expression::exact::realRational(args[1]);
            if (!exponent) return std::nullopt;
            if (!exponent->isInteger()) {
                const auto q=toRationalPolynomial(args[0],variable,builtins,{32,256});
                const auto k=*exponent*Rational{BigInt::fromUnsigned(order)};
                if (!q || q->coefficients()!=p->coefficients() || !k.isInteger() || k.numerator().abs()>BigInt{64}) return std::nullopt;
                const auto n=*numeric::tryToUint64(k.numerator().abs());
                return algebraicPower(field.generator(),k.numerator().isNegative()?-static_cast<std::int64_t>(n):static_cast<std::int64_t>(n));
            }
            if (exponent->numerator().abs()>BigInt{64}) return std::nullopt;
            const auto base=self(self,args[0],level+1); if (!base) return std::nullopt;
            const auto n=*numeric::tryToUint64(exponent->numerator().abs());
            return algebraicPower(*base,exponent->numerator().isNegative()?-static_cast<std::int64_t>(n):static_cast<std::int64_t>(n));
        }
        if (definition->id==BuiltinId::Negate && args.size()==1) {
            const auto a=self(self,args[0],level+1);return a?std::optional{field.multiply(scalar(Rational{BigInt{-1}}),*a)}:std::nullopt;
        }
        if (definition->id==BuiltinId::Add || definition->id==BuiltinId::Multiply) {
            auto result=scalar(Rational{BigInt{definition->id==BuiltinId::Multiply?1:0}});
            for (const auto& arg:args) { const auto a=self(self,arg,level+1);if(!a)return std::nullopt;
                result=definition->id==BuiltinId::Add?field.add(result,*a):field.multiply(result,*a); }
            return field.valid()?std::optional{result}:std::nullopt;
        }
        if ((definition->id==BuiltinId::Subtract || definition->id==BuiltinId::Divide) && args.size()==2) {
            const auto a=self(self,args[0],level+1),b=self(self,args[1],level+1);if(!a||!b)return std::nullopt;
            if (definition->id==BuiltinId::Subtract) return field.add(*a,field.multiply(scalar(Rational{BigInt{-1}}),*b));
            const auto inverse=field.inverse(*b);return inverse?std::optional{field.multiply(*a,*inverse)}:std::nullopt;
        }
        return std::nullopt;
    };
    const auto directMaterialize=[&](const Element& value) {
        std::vector<Expr> terms;
        for (std::size_t j=0;j<value.coefficients.size();++j) {
            if (value.coefficients[j].numerator.isZero()) continue;
            auto coefficient=rischRationalFunctionToExpr(value.coefficients[j],variable,builtins,mathematics,angles);
            if (j) coefficient=multiply(builtins,mathematics,angles,{coefficient,
                j==1?*rootSource:power(builtins,mathematics,angles,*rootSource,integer(static_cast<std::int64_t>(j)))});
            terms.push_back(std::move(coefficient));
        }
        return add(builtins,mathematics,angles,std::move(terms));
    };
    const auto materialize=[&](const Element& value) {
        bool hasDenominator=false;
        for (const auto& c:value.coefficients) hasDenominator=hasDenominator || c.denominator.degree()!=0;
        if (hasDenominator) {
            const auto inverse=field.inverse(value);
            if (inverse && std::all_of(inverse->coefficients.begin(),inverse->coefficients.end(),
                [](const auto& c){return c.denominator.degree()==0;}))
                return divide(builtins,mathematics,angles,integer(1),directMaterialize(*inverse));
        }
        return directMaterialize(value);
    };
    const auto integrateCoefficient=[&](Element input)->std::optional<Expr> {
        // 有理座標にも有理函数の原始函数がある場合は，全座標を一緒に実体化する。
        // ノルムでの除算を取り消し，選択していない共役だけが消える点を維持できる。
        const auto complete=field.solve({},input);
        if(complete)return materialize(*complete.value);
        if(risch::isRischResourceLimit(complete.failure))recordRischFailure(expression,variable,builtins,complete.failure);
        if(!field.valid())return std::nullopt;
        risch::RationalFunction trace;
        if (!input.coefficients.empty()) {trace=input.coefficients[0];input.coefficients[0]={};}
        const auto solved=field.solve({},input);
        if (!solved) {
            if(risch::isRischResourceLimit(solved.failure))recordRischFailure(expression,variable,builtins,solved.failure);
            return std::nullopt;
        }
        std::vector<Expr> terms{materialize(*solved.value)};
        if (!trace.numerator.isZero()) {
            auto lower=integrateCore(rischRationalFunctionToExpr(trace,variable,builtins,mathematics,angles),variable,builtins,mathematics,angles,depth+1);
            if (containsHead(lower,builtins,BuiltinId::SymbolicIntegral)) return std::nullopt;
            terms.push_back(std::move(lower));
        }
        return add(builtins,mathematics,angles,std::move(terms));
    };
    if (!transcendental) {
        const auto input=parse(parse,expression,0);if(!input)return std::nullopt;
        evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::IntegrationCandidate,nodes);
        return integrateCoefficient(*input);
    }
    if (transcendental->asCall().arguments.size()!=1) return std::nullopt;
    const auto argument=parse(parse,transcendental->asCall().arguments[0],0);
    if (!argument) return std::nullopt;
    const bool exponential=isHead(*transcendental,builtins,BuiltinId::Exp);
    auto delta=field.derivative(*argument);
    if (!exponential) {
        const auto inverse=field.inverse(*argument);if(!inverse)return std::nullopt;
        delta=field.multiply(delta,*inverse);
    }
    using Laurent=std::map<std::int64_t,Element>;
    const auto combine=[&](const Laurent& a,const Laurent& b,bool multiplyValues)->std::optional<Laurent> {
        Laurent result=multiplyValues?Laurent{}:a;
        if (multiplyValues) {
            for (const auto& [i,u]:a) for (const auto& [j,v]:b) {
                if (i+j < -8 || i+j >8) return std::nullopt;
                result[i+j]=field.add(result[i+j],field.multiply(u,v));
            }
        } else for (const auto& [j,v]:b) result[j]=field.add(result[j],v);
        for (auto it=result.begin();it!=result.end();) {
            if(field.normalize(it->second).coefficients.empty())it=result.erase(it);else ++it;
        }
        return field.valid()?std::optional{result}:std::nullopt;
    };
    const auto parseLaurent=[&](auto&& self,const Expr& value,std::size_t level)->std::optional<Laurent> {
        if(++nodes>4096 || level>32 || !field.valid())return std::nullopt;
        if(value==*transcendental)return Laurent{{1,scalar(Rational{BigInt{1}})}};
        if(const auto c=parse(parse,value,0))return Laurent{{0,*c}};
        if(!value.isCall())return std::nullopt;
        const auto* def=builtins.find(value.asCall().head);if(!def)return std::nullopt;
        const auto& args=value.asCall().arguments;
        if(def->id==BuiltinId::Negate && args.size()==1) {
            const auto a=self(self,args[0],level+1);return a?combine(*a,Laurent{{0,scalar(Rational{BigInt{-1}})}},true):std::nullopt;
        }
        if(def->id==BuiltinId::Add || def->id==BuiltinId::Multiply) {
            Laurent result=def->id==BuiltinId::Multiply?Laurent{{0,scalar(Rational{BigInt{1}})}}:Laurent{};
            for(const auto& arg:args) {const auto a=self(self,arg,level+1);if(!a)return std::nullopt;
                const auto next=combine(result,*a,def->id==BuiltinId::Multiply);if(!next)return std::nullopt;result=*next;}
            return result;
        }
        if((def->id==BuiltinId::Divide || def->id==BuiltinId::Subtract) && args.size()==2) {
            const auto a=self(self,args[0],level+1),b=self(self,args[1],level+1);if(!a||!b)return std::nullopt;
            if(def->id==BuiltinId::Subtract) {const auto neg=combine(*b,Laurent{{0,scalar(Rational{BigInt{-1}})}},true);return neg?combine(*a,*neg,false):std::nullopt;}
            if(b->size()!=1 || (!exponential && b->begin()->first!=0))return std::nullopt;
            const auto inverse=field.inverse(b->begin()->second);if(!inverse)return std::nullopt;
            return combine(*a,Laurent{{-b->begin()->first,*inverse}},true);
        }
        if(def->id==BuiltinId::Power && args.size()==2) {
            const auto exponent=expression::exact::realRational(args[1]);
            if(!exponent || !exponent->isInteger() || exponent->numerator().abs()>BigInt{8})return std::nullopt;
            auto base=self(self,args[0],level+1);if(!base)return std::nullopt;
            if(exponent->numerator().isNegative()) {
                if(!exponential || base->size()!=1)return std::nullopt;
                const auto inverse=field.inverse(base->begin()->second);if(!inverse)return std::nullopt;
                base=Laurent{{-base->begin()->first,*inverse}};
            }
            auto k=*numeric::tryToUint64(exponent->numerator().abs());Laurent result{{0,scalar(Rational{BigInt{1}})}};
            while(k--) {const auto next=combine(result,*base,true);if(!next)return std::nullopt;result=*next;}
            return result;
        }
        return std::nullopt;
    };
    const auto input=parseLaurent(parseLaurent,expression,0);
    if(!input || !field.valid())return std::nullopt;
    evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::IntegrationCandidate,nodes);
    std::vector<Expr> terms;
    if(exponential) {
        for(const auto& [k,c]:*input) {
            if(!k) {const auto primitive=integrateCoefficient(c);if(!primitive)return std::nullopt;terms.push_back(*primitive);continue;}
            const auto solved=field.solve(field.multiply(scalar(Rational{BigInt{k}}),delta),c);
            if(!solved)return std::nullopt;
            terms.push_back(multiply(builtins,mathematics,angles,{materialize(*solved.value),
                k==1?*transcendental:power(builtins,mathematics,angles,*transcendental,integer(k))}));
        }
    } else {
        if(!input->empty() && input->begin()->first<0)return std::nullopt;
        Element higher;
        const auto highest=input->empty()?0:input->rbegin()->first;
        for(std::int64_t k=highest;k>=0;--k) {
            auto it=input->find(k);auto rhs=it==input->end()?Element{}:it->second;
            rhs=field.add(rhs,field.multiply(scalar(Rational{BigInt{-(k+1)}}),field.multiply(delta,higher)));
            if(!k) {const auto primitive=integrateCoefficient(rhs);if(!primitive)return std::nullopt;terms.push_back(*primitive);continue;}
            const auto solved=field.solve({},rhs);if(!solved)return std::nullopt;higher=*solved.value;
            terms.push_back(multiply(builtins,mathematics,angles,{materialize(higher),
                k==1?*transcendental:power(builtins,mathematics,angles,*transcendental,integer(k))}));
        }
    }
    return field.valid()?std::optional{add(builtins,mathematics,angles,std::move(terms))}:std::nullopt;
}

[[nodiscard]] std::optional<Expr> integrateSingleExtensionRisch(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    std::size_t depth) {
    if (!containsHead(expression, builtins, BuiltinId::Log)
        && !containsHead(expression, builtins, BuiltinId::Exp))
        return std::nullopt;
    symbols::SymbolTable temporarySymbols;
    const auto recognized = risch::recognizeDifferentialTower(
        expression, variable, temporarySymbols,
        builtins, mathematics, angles);
    if (!recognized.complete()) {
        if(recognized.status==risch::DifferentialTowerRecognitionStatus::ResourceLimit)
            recordRischFailure(expression,variable,builtins,risch::RischFailure::TowerDepthLimit);
        return std::nullopt;
    }
    if (recognized.tower.depth() >= 2 && recognized.tower.depth() <= 3)
        return integrateTwoLevelRisch(expression,recognized, builtins, mathematics, angles, depth);
    if (recognized.tower.depth() != 1) {
        if(recognized.tower.depth()>3) recordRischFailure(expression,variable,builtins,risch::RischFailure::TowerDepthLimit);
        return std::nullopt;
    }
    const risch::DifferentialExtension& extension =
        recognized.tower.extensions().front();
    const auto differentialCoefficient = toRischRationalFunction(
        extension.differentialCoefficient(), variable, builtins);
    if (!differentialCoefficient)
        return std::nullopt;
    risch::RischOptions options;
    options.maximumHermiteDegree = 64;
    options.maximumRdeDegree = 64;
    options.maximumRdeMatrixEntries = 16384;
    options.maximumRdeSteps = 16384;

    const auto recordResidueObstruction=[&] {
        risch::RationalTowerField field{{variable,extension.generator()},options};
        std::size_t nodes=0;
        const auto beta=parseTowerRational(extension.differentialCoefficient(),field,builtins,nodes);
        if(!beta) return;
        field.setDerivative(1,extension.kind()==risch::DifferentialExtensionKind::Exponential
            ?field.multiply(*beta,field.variable(1)):*beta);
        const auto input=parseTowerRational(recognized.rewrittenExpression,field,builtins,nodes);
        if(!input) return;
        const auto reduction=field.hermiteReduce(*input,2);
        if(!reduction) {recordRischFailure(expression,variable,builtins,reduction.failure);return;}
        const auto obstruction=field.hasNonConstantResidue(reduction.value->remainder,2);
        if(obstruction && *obstruction.value) {
            recordRischFailure(expression,variable,builtins,risch::RischFailure::NoRationalSolution,true,
                "a normal pole has a provably nonconstant differential residue; the residue criterion proves that no elementary antiderivative exists; a special-function antiderivative may still exist");
        } else if(risch::isRischResourceLimit(obstruction.failure))
            recordRischFailure(expression,variable,builtins,obstruction.failure);
    };

    Expr extensionPart = integer(0);
    risch::RationalFunction lowerFieldRemainder;
    if (extension.kind() == risch::DifferentialExtensionKind::Primitive) {
        auto parsed = parseRischPrimitiveFraction(
            recognized.rewrittenExpression, extension.generator(),
            variable, builtins);
        if (!parsed) {
            if(exceedsGeneratorPowerBudget(recognized.rewrittenExpression,extension.generator(),builtins,32))
                recordRischFailure(expression,variable,builtins,risch::RischFailure::DegreeLimit);
            return std::nullopt;
        }
        evaluation::consumeEvaluationBudget(
            evaluation::EvaluationResource::IntegrationCandidate,
            std::max<std::size_t>(
                1, parsed->numerator.size() + parsed->denominator.size()));
        const risch::DifferentialRationalFunction input{
            rischMapToDifferentialPolynomial(parsed->numerator),
            rischMapToDifferentialPolynomial(parsed->denominator)};
        const auto reduction = risch::reducePrimitiveRationalFunction(
            input,
            *differentialCoefficient, options);
        if (!reduction || !reduction.value->exactVerified
            || !reduction.value->residualPart.empty()) {
            recordRischFailure(expression,variable,builtins,reduction.failure);
            if(reduction && !reduction.value->residualPart.empty()) recordResidueObstruction();
            return std::nullopt;
        }
        std::vector<Expr> terms;
        if (!reduction.value->polynomialPart.isZero())
            terms.push_back(differentialPolynomialToExpr(
                reduction.value->polynomialPart, extension.source(), variable,
                builtins, mathematics, angles));
        for (const risch::DifferentialRationalFunction& term
             : reduction.value->rationalPart)
            terms.push_back(differentialRationalFunctionToExpr(
                term, extension.source(), variable,
                builtins, mathematics, angles));
        for (const risch::PrimitiveLogarithmicTerm& term
             : reduction.value->logarithmicPart)
            terms.push_back(multiply(
                builtins, mathematics, angles, {
                    rational(term.coefficient),
                    call(builtins, BuiltinId::Log, {
                        differentialPolynomialToExpr(
                            term.argument, extension.source(), variable,
                            builtins, mathematics, angles)})}));
        extensionPart = terms.empty()
            ? integer(0)
            : add(builtins, mathematics, angles, std::move(terms));
        lowerFieldRemainder = reduction.value->lowerFieldRemainder;
    }
    else {
        auto parsed = parseRischLaurent(
            recognized.rewrittenExpression, extension.generator(),
            variable, builtins);
        if (parsed) {
            evaluation::consumeEvaluationBudget(
                evaluation::EvaluationResource::IntegrationCandidate,
                std::max<std::size_t>(1, parsed->size()));
            std::vector<risch::ExponentialLaurentTerm> terms;
            terms.reserve(parsed->size());
            for (const auto& [exponent, coefficient] : *parsed)
                terms.push_back({exponent, coefficient});
            const auto reduction = risch::reduceExponentialLaurentPolynomial(
                terms, *differentialCoefficient, options);
            if (!reduction || !reduction.value->exactVerified) {
                bool proof=false;
                if(reduction.failure==risch::RischFailure::NoRationalSolution) {
                    risch::RationalTowerField field{{variable,extension.generator()},options};
                    std::size_t nodes=0;
                    const auto beta=parseTowerRational(extension.differentialCoefficient(),field,builtins,nodes);
                    if(beta) field.setDerivative(1,field.multiply(*beta,field.variable(1)));
                    proof=beta && field.hasCertifiedMonomials(2);
                }
                recordRischFailure(expression,variable,builtins,reduction.failure,proof);
                return std::nullopt;
            }
            extensionPart = rischLaurentToExpr(
                reduction.value->laurentPart, extension.source(), variable,
                builtins, mathematics, angles);
            lowerFieldRemainder = reduction.value->lowerFieldRemainder;
        }
        else {
            const auto fraction = parseRischPrimitiveFraction(
                recognized.rewrittenExpression, extension.generator(),
                variable, builtins);
            if (!fraction) {
                if(exceedsGeneratorPowerBudget(recognized.rewrittenExpression,extension.generator(),builtins,64))
                    recordRischFailure(expression,variable,builtins,risch::RischFailure::DegreeLimit);
                return std::nullopt;
            }
            evaluation::consumeEvaluationBudget(
                evaluation::EvaluationResource::IntegrationCandidate,
                std::max<std::size_t>(1,
                    fraction->numerator.size() + fraction->denominator.size()));
            const risch::DifferentialRationalFunction input{
                rischMapToDifferentialPolynomial(fraction->numerator),
                rischMapToDifferentialPolynomial(fraction->denominator)};
            const auto reduction = risch::reduceExponentialRationalFunction(
                input, *differentialCoefficient, options);
            if (!reduction || !reduction.value->exactVerified
                || !reduction.value->residualPart.empty()) {
                recordRischFailure(expression,variable,builtins,reduction.failure);
                if(reduction && !reduction.value->residualPart.empty()) recordResidueObstruction();
                return std::nullopt;
            }
            std::vector<Expr> terms;
            terms.push_back(rischLaurentToExpr(
                reduction.value->laurentPart, extension.source(), variable,
                builtins, mathematics, angles));
            for (const auto& term : reduction.value->rationalPart)
                terms.push_back(differentialRationalFunctionToExpr(
                    term, extension.source(), variable,
                    builtins, mathematics, angles));
            for (const auto& term : reduction.value->logarithmicPart)
                terms.push_back(multiply(builtins, mathematics, angles, {
                    rational(term.coefficient), call(builtins, BuiltinId::Log, {
                        differentialPolynomialToExpr(term.argument,
                            extension.source(), variable,
                            builtins, mathematics, angles)})}));
            for (const auto& term : reduction.value->constantFieldIntegrals) {
                const Expr integrand = rischRationalFunctionToExpr(
                    term.integrand, extension.generator(), builtins, mathematics, angles);
                Expr primitive = integrateCore(
                    integrand, extension.generator(), builtins,
                    mathematics, angles, depth + 1);
                if (containsHead(primitive, builtins, BuiltinId::SymbolicIntegral))
                    return std::nullopt;
                if (term.argument.degree() == 1
                    && term.argument.coefficient(0).numerator.isZero()
                    && risch::equivalentRationalFunctions(term.argument.coefficient(1),
                        rischConstantFunction(Rational{BigInt{1}}))
                    && isHead(extension.source(), builtins, BuiltinId::Exp)
                    && extension.source().asCall().arguments.size() == 1)
                    primitive = materializeGeneratorLog(primitive, extension.generator(),
                        extension.source().asCall().arguments[0], builtins);
                terms.push_back(substituteSymbol(primitive, extension.generator(),
                    differentialPolynomialToExpr(term.argument, extension.source(),
                        variable, builtins, mathematics, angles)));
            }
            extensionPart = add(builtins, mathematics, angles, std::move(terms));
            lowerFieldRemainder = reduction.value->lowerFieldRemainder;
        }
    }

    if (lowerFieldRemainder.numerator.isZero())
        return simplify(
            std::move(extensionPart), builtins, mathematics, angles);
    Expr lowerIntegrand = rischRationalFunctionToExpr(
        lowerFieldRemainder, variable, builtins, mathematics, angles);
    Expr lowerPrimitive = integrateCore(
        lowerIntegrand, variable, builtins, mathematics, angles, depth + 1);
    if (containsHead(lowerPrimitive, builtins, BuiltinId::SymbolicIntegral))
        return std::nullopt;
    return simplify(
        add(builtins, mathematics, angles, {
            std::move(extensionPart), std::move(lowerPrimitive)}),
        builtins, mathematics, angles);
}

[[nodiscard]] std::optional<Expr> integrateInverseLogPowerRisch(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    const auto kernel = inverseLogPowerKernel(expression, builtins);
    if (!kernel)
        return std::nullopt;
    if (kernel->coefficient.isZero())
        return std::nullopt;
    evaluation::consumeEvaluationBudget(
        evaluation::EvaluationResource::IntegrationCandidate, kernel->power);
    const auto argument = toRationalPolynomial(
        kernel->argument, variable, builtins,
        PolynomialConversionOptions{2, 4});
    if (!argument || argument->degree() != 1
        || argument->coefficient(1).isZero())
        return std::nullopt;

    const RationalPolynomial onePolynomial{{Rational{BigInt{1}}}};
    const auto coefficientFunction = [&](const Rational& coefficient) {
        return risch::RationalFunction{
            RationalPolynomial{{coefficient}}, onePolynomial};
    };
    const risch::DifferentialPolynomial numerator{{
        coefficientFunction(kernel->coefficient)}};
    const risch::DifferentialPolynomial generatorFactor{{
        coefficientFunction(Rational{BigInt{0}}),
        coefficientFunction(Rational{BigInt{1}})}};
    const risch::DifferentialDerivation derivation{
        risch::DifferentialExtensionKind::Primitive,
        risch::RationalFunction{
            RationalPolynomial{{argument->coefficient(1)}}, *argument}};
    risch::RischOptions options;
    options.maximumHermiteDegree = 8;
    options.maximumDifferentialOperations = 8192;
    const auto reduction = risch::hermiteReduceNormalDifferentialPower(
        numerator, generatorFactor, kernel->power, derivation, options);
    if (!reduction || !reduction.value->exactVerified)
        return std::nullopt;

    const Expr logarithm = call(builtins, BuiltinId::Log, {kernel->argument});
    std::vector<Expr> terms;
    terms.reserve(reduction.value->rationalTerms.size() + 1);
    for (const auto& [termNumerator, denominatorPower]
         : reduction.value->rationalTerms) {
        Expr denominator = denominatorPower == 1
            ? logarithm
            : power(
                builtins, mathematics, angles, logarithm,
                integer(static_cast<std::int64_t>(denominatorPower)));
        terms.push_back(divide(
            builtins, mathematics, angles,
            differentialPolynomialToExpr(
                termNumerator, logarithm, variable,
                builtins, mathematics, angles),
            std::move(denominator)));
    }

    const risch::DifferentialPolynomial& remainder =
        reduction.value->squareFreeNumerator;
    if (remainder.degree() != 0)
        return std::nullopt;
    const risch::RationalFunction& remainderCoefficient = remainder.coefficient(0);
    if (remainderCoefficient.numerator.degree() != 0
        || remainderCoefficient.denominator.degree() != 0)
        return std::nullopt;
    const Rational liScale = remainderCoefficient.numerator.coefficient(0)
        / remainderCoefficient.denominator.coefficient(0)
        / argument->coefficient(1);
    if (!liScale.isZero())
        terms.push_back(multiply(builtins, mathematics, angles, {
            rational(liScale),
            call(builtins, BuiltinId::LogarithmicIntegralLi, {kernel->argument})}));
    if (terms.empty())
        return integer(0);
    return add(builtins, mathematics, angles, std::move(terms));
}

[[nodiscard]] Expr integrateCore(
    const Expr& original,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    std::size_t depth) {
    evaluation::consumeEvaluationBudget(
        evaluation::EvaluationResource::IntegrationCandidate);
    if (depth > maximumIntegrationDepth) {
        recordRischFailure(original,variable,builtins,risch::RischFailure::TowerDepthLimit);
        return unresolved(original, variable, builtins);
    }

    const Expr expression = simplify(original, builtins, mathematics, angles);
    if (!containsVariable(expression, variable))
        return multiply(builtins, mathematics, angles, {expression, Expr{variable}});

    if (expression.isSymbol() && expression.asSymbol().sameIdentity(variable))
        return divide(builtins, mathematics, angles,
            power(builtins, mathematics, angles, Expr{variable}, integer(2)), integer(2));

    if (auto primitiveRisch = integrateInverseLogPowerRisch(
            expression, variable, builtins, mathematics, angles))
        return *primitiveRisch;

    // principal li(x) = Ei(Log(x)) の標準原始函数。
    // d/dx Ei(2 Log(x)) = Exp(2 Log(x))/(x Log(x)) = x/Log(x)
    // はprincipal Logの定義域で成立するため、
    // d/dx [x li(x) - Ei(2 Log(x))] = li(x)。
    // li(x^2) と書くと principal branch 上で Log(x^2)=2 Log(x) が
    // 大域的には成立しないため、branch-safeな Ei(2 Log(x)) 形を保持する。
    if (isHead(expression, builtins, BuiltinId::LogarithmicIntegralLi)
        && expression.asCall().arguments.size() == 1
        && expression.asCall().arguments[0].isSymbol()
        && expression.asCall().arguments[0].asSymbol().sameIdentity(variable)) {
        Expr x{variable};
        Expr logarithm = call(builtins, BuiltinId::Log, {x});
        Expr doubledLog = multiply(
            builtins, mathematics, angles, {integer(2), std::move(logarithm)});
        return subtract(
            builtins, mathematics, angles,
            multiply(builtins, mathematics, angles, {x, expression}),
            call(builtins, BuiltinId::ExponentialIntegralEi, {std::move(doubledLog)}));
    }

    if (auto result = integrateAffineTrigRationalPower2F1(
            expression, variable, builtins, mathematics, angles))
        return *result;

    if (isHead(expression, builtins, BuiltinId::Power)) {
        if (auto result = integrateReciprocalTrigPower(
                expression, variable, builtins, mathematics, angles))
            return *result;
        if (auto result = integrateDirectTrigPower(
                expression, variable, builtins, mathematics, angles))
            return *result;
        if (auto result = integratePowerRule(
                expression, variable, builtins, mathematics, angles))
            return *result;
        if (auto result = integrateGenericSymbolicPowerRule(
                expression, variable, builtins, mathematics, angles))
            return *result;
        if (const auto rewritten = rewriteSquareIdentity(
                expression, builtins, mathematics, angles)) {
            Expr result = integrateCore(
                *rewritten, variable, builtins, mathematics, angles, depth + 1);
            if (!isHead(result, builtins, BuiltinId::SymbolicIntegral))
                return result;
        }
    }

    // 一次sin/cos 2因子の積は積和公式だけで有限和へ落ちる。
    // rational normalization等の汎用候補より先に処理し，小さい初等入力で固定費を払わない。
    if (const auto reduced = mathematics::reduceTrigProduct(expression, builtins)) {
        Expr result = integrateCore(
            fullSimplify(*reduced, builtins, mathematics, angles),
            variable, builtins, mathematics, angles, depth + 1);
        if (!isHead(result, builtins, BuiltinId::SymbolicIntegral))
            return result;
    }

    // exp[c x^n] は構造だけで閉じるため，rational/algebraic候補探索へ入る前に処理する。
    if (auto hypergeometric = integrateExponentialMonomial1F1(
            expression, variable, builtins, mathematics, angles))
        return *hypergeometric;

    if (auto powerChain = tryPowerChainProduct(
            expression, variable, builtins, mathematics, angles))
        return *powerChain;

    if (auto polynomial = integratePolynomial(
            expression, variable, builtins, mathematics, angles))
        return *polynomial;

    if (auto normalizedRational = normalizeRationalFunction(
            expression, variable, builtins, mathematics, angles);
        normalizedRational && *normalizedRational != expression) {
        if (auto rationalQuadratic = tryRationalLowDegree(
                *normalizedRational, variable, builtins, mathematics, angles))
            return *rationalQuadratic;
        if (auto rationalFactored = tryRationalFactored(
                *normalizedRational, variable, builtins, mathematics, angles))
            return *rationalFactored;
        if (auto quartic = tryPositiveQuarticBinomialReciprocal(
                *normalizedRational, variable, builtins, mathematics, angles))
            return *quartic;
    }

    if (auto rationalQuadratic = tryRationalLowDegree(
            expression, variable, builtins, mathematics, angles))
        return *rationalQuadratic;
    if (auto rationalFactored = tryRationalFactored(
            expression, variable, builtins, mathematics, angles))
        return *rationalFactored;
    if (auto quartic = tryPositiveQuarticBinomialReciprocal(
            expression, variable, builtins, mathematics, angles))
        return *quartic;
    if (auto quadratic = tryQuadraticReciprocal(
            expression, variable, builtins, mathematics, angles))
        return *quadratic;
    if (auto quadraticRoot = tryQuadraticInverseSqrt(
            expression, variable, builtins, mathematics, angles))
        return *quadraticRoot;
    if (auto quadraticSqrt = tryQuadraticSquareRoot(
            expression, variable, builtins, mathematics, angles))
        return *quadraticSqrt;
    if (auto nestedRoot = tryNestedQuadraticSquareRoot(
            expression, variable, builtins, mathematics, angles))
        return *nestedRoot;

    if (auto sineCosineIntegral = integrateSineCosineOverArgument(
            expression, variable, builtins, mathematics, angles))
        return *sineCosineIntegral;

    if (expression.isCall()) {
        const auto* definition = builtins.find(expression.asCall().head);
        const auto& a = expression.asCall().arguments;
        if (definition) {
            switch (definition->id) {
            case BuiltinId::Cases: {
                std::vector<Expr> branches;
                branches.reserve(a.size());
                for (const Expr& branchExpression : a) {
                    if (!isHead(branchExpression, builtins, BuiltinId::CaseBranch)
                        || branchExpression.asCall().arguments.empty()
                        || branchExpression.asCall().arguments.size() > 2)
                        return unresolved(expression, variable, builtins);
                    const auto& branch = branchExpression.asCall().arguments;
                    // 条件が積分変数へ依存しない場合だけ線形にbranchへ分配する。
                    // x依存の境界を持つpiecewise積分では積分定数の整合や境界連続性が別問題になるため，
                    // 現段階では元のcasesを未解決のまま保持する。
                    if (branch.size() == 2 && containsVariable(branch[1], variable))
                        return unresolved(expression, variable, builtins);
                    Expr primitive = integrateCore(
                        branch[0], variable, builtins, mathematics, angles, depth + 1);
                    if (branch.size() == 2)
                        branches.push_back(detail::makeCaseBranch(builtins, std::move(primitive), branch[1]));
                    else
                        branches.push_back(detail::makeCaseBranch(builtins, std::move(primitive)));
                }
                return detail::makeCases(builtins, std::move(branches));
            }
            case BuiltinId::Log:
                if (auto dilog = integrateExponentialDilogSpan(expression, variable, builtins, mathematics, angles))
                    return *dilog;
                if (a.size() == 2 && !containsVariable(a[0], variable)) {
                    Expr unaryLog = call(builtins, BuiltinId::Log, {a[1]});
                    Expr primitive = integrateCore(
                        unaryLog, variable, builtins, mathematics, angles, depth + 1);
                    if (!isHead(primitive, builtins, BuiltinId::SymbolicIntegral)) {
                        return divide(builtins, mathematics, angles,
                            std::move(primitive), call(builtins, BuiltinId::Log, {a[0]}));
                    }
                }
                break;
            case BuiltinId::Add: {
                // 線形性は未評価項が残っても厳密。既知項まで巻き戻さず、
                // integrate[unknown,x] をその項だけに保持して部分結果を返す。
                std::vector<Expr> terms;
                terms.reserve(a.size());
                bool containsUnresolvedTerm = false;
                for (const Expr& term : a) {
                    Expr primitive = integrateCore(
                        term, variable, builtins, mathematics, angles, depth + 1);
                    containsUnresolvedTerm = containsUnresolvedTerm
                        || containsHead(
                            primitive, builtins, BuiltinId::SymbolicIntegral);
                    terms.push_back(std::move(primitive));
                }
                // primitive polynomialでは別次数の項がD[t]を介して結合する。
                // 各項への線形分配が部分結果になる場合だけ，全体のtowerを解く。
                if (containsUnresolvedTerm) {
                    if (auto towerRisch = integrateSingleExtensionRisch(
                            expression, variable, builtins,
                            mathematics, angles, depth))
                        return *towerRisch;
                    if (auto algebraic = integrateQuadraticRisch(expression, variable, builtins, mathematics, angles, depth))
                        return *algebraic;
                    if (auto extension = integrateAlgebraicExtension(expression, variable, builtins, mathematics, angles, depth))
                        return *extension;
                    if (auto dilog = integrateExponentialDilogSpan(expression, variable, builtins, mathematics, angles))
                        return *dilog;
                }
                return add(builtins, mathematics, angles, std::move(terms));
            }
            case BuiltinId::Subtract:
                if (a.size() == 2) {
                    Expr lhs = integrateCore(a[0], variable, builtins, mathematics, angles, depth + 1);
                    Expr rhs = integrateCore(a[1], variable, builtins, mathematics, angles, depth + 1);
                    if ((containsHead(lhs, builtins, BuiltinId::SymbolicIntegral)
                            || containsHead(rhs, builtins, BuiltinId::SymbolicIntegral))) {
                        if (auto towerRisch = integrateSingleExtensionRisch(
                                expression, variable, builtins,
                                mathematics, angles, depth))
                            return *towerRisch;
                        if (auto algebraic = integrateQuadraticRisch(expression, variable, builtins, mathematics, angles, depth))
                            return *algebraic;
                        if (auto extension = integrateAlgebraicExtension(expression, variable, builtins, mathematics, angles, depth))
                            return *extension;
                        if (auto dilog = integrateExponentialDilogSpan(expression, variable, builtins, mathematics, angles))
                            return *dilog;
                    }
                    return subtract(builtins, mathematics, angles, std::move(lhs), std::move(rhs));
                }
                break;
            case BuiltinId::Negate:
                if (a.size() == 1)
                    return negate(builtins, mathematics, angles, integrateCore(
                        a[0], variable, builtins, mathematics, angles, depth + 1));
                break;
            case BuiltinId::Multiply: {
                if (auto directExponential = integrateHighDegreePolynomialTimesExponential(
                        expression, variable, builtins, mathematics, angles))
                    return *directExponential;
                if (auto directTrigHyperbolic = integrateHighDegreePolynomialTimesTrigHyperbolic(
                        expression, variable, builtins, mathematics, angles))
                    return *directTrigHyperbolic;
                FactorSplit split = splitConstantFactor(
                    expression, variable, builtins, mathematics, angles);
                if (!isOne(split.constant) && !isOne(split.dependent)) {
                    Expr integrated = integrateCore(
                        split.dependent, variable, builtins, mathematics, angles, depth + 1);
                    return multiply(
                        builtins, mathematics, angles,
                        {split.constant, std::move(integrated)});
                }
                if (auto logProduct = integrateMonomialTimesLog(
                        expression, variable, builtins, mathematics, angles))
                    return *logProduct;
                if (auto expTrig = tryExponentialTrigProduct(
                        expression, variable, builtins, mathematics, angles))
                    return *expTrig;
                // chain-ruleで一発に閉じる式を積への分配より先に試す。
                // 例えば (3x^2+1)exp[x^3+x] は全体でexp[x^3+x]の微分だが、
                // 先に分配すると各項が未評価になり、既に持っていた積分能力を失う。
                if (auto reverse = tryReverseChainRule(
                        expression, variable, builtins, mathematics, angles))
                    return *reverse;
                if (auto distributed = tryDistributeProductOverSum(
                        expression, variable, builtins, mathematics, angles, depth))
                    return *distributed;
                // Fresnel等の特殊函数primitiveが増えるとpartsが先に成功して式を肥大化し得る。
                // exact chain-ruleとbounded distributionの双方をpartsより先に採る。
                if (auto byParts = tryIntegrationByParts(
                        expression, variable, builtins, mathematics, angles, depth))
                    return *byParts;
                break;
            }
            case BuiltinId::Divide:
                if (a.size() == 2 && !containsVariable(a[0], variable)
                    && isHead(a[1], builtins, BuiltinId::Log)
                    && a[1].asCall().arguments.size() == 1) {
                    const Expr& logArgument = a[1].asCall().arguments[0];
                    Expr argumentDerivative = simplify(
                        differentiateExpression(
                            logArgument, variable, builtins, mathematics, angles),
                        builtins, mathematics, angles);
                    if (!containsVariable(argumentDerivative, variable)
                        && provablyNonZero(argumentDerivative, builtins, mathematics)) {
                        Expr primitive = multiply(builtins, mathematics, angles, {
                            a[0],
                            call(builtins, BuiltinId::LogarithmicIntegralLi, {logArgument})});
                        return divide(builtins, mathematics, angles,
                            std::move(primitive), std::move(argumentDerivative));
                    }
                }
                if (a.size() == 2 && !containsVariable(a[0], variable)) {
                    Expr denominatorDerivative = differentiateExpression(
                        a[1], variable, builtins, mathematics, angles);
                    if (!containsVariable(denominatorDerivative, variable)
                        && provablyNonZero(denominatorDerivative, builtins, mathematics)) {
                        Expr logArgument = a[1];
                        if (const auto affine = toRationalPolynomial(
                                a[1], variable, builtins, PolynomialConversionOptions{2, 16});
                            affine && affine->degree() == 1)
                            logArgument = polynomialToExpandedExpr(*affine, variable, builtins);
                        return multiply(builtins, mathematics, angles, {
                            a[0],
                            divide(builtins, mathematics, angles,
                                call(builtins, BuiltinId::Log, {std::move(logArgument)}),
                                std::move(denominatorDerivative))});
                    }
                }
                if (a.size() == 2 && !containsVariable(a[1], variable)) {
                    Expr numerator = integrateCore(
                        a[0], variable, builtins, mathematics, angles, depth + 1);
                    return divide(
                        builtins, mathematics, angles, std::move(numerator), a[1]);
                }
                break;
            case BuiltinId::Power:
                if (auto result = integratePowerRule(
                        expression, variable, builtins, mathematics, angles))
                    return *result;
                if (auto result = integrateGenericSymbolicPowerRule(
                        expression, variable, builtins, mathematics, angles))
                    return *result;
                break;
            default:
                break;
            }
        }
    }

    if (auto ellipticTrig = integrateEllipticTrigKernel(
            expression, variable, builtins, mathematics, angles))
        return *ellipticTrig;

    if (auto fresnel = integrateQuadraticFresnel(
            expression, variable, builtins, mathematics, angles))
        return *fresnel;

    if (auto elliptic = integrateQuarticEllipticF(
            expression, variable, builtins, mathematics, angles))
        return *elliptic;

    // 高次の純binomialは後段の汎用候補探索を経ても最終的に2F1へ閉じる。
    // sqrt[1+beta*x^n] (n>=3) と 1/(1+beta*x^n) (n>=5) に限定して先に送る。
    // 低次有理函数や1/sqrt[1-x^4]はelementary / elliptic表現を優先する。
    bool preferEarlyBinomial = false;
    if (isHead(expression, builtins, BuiltinId::Sqrt)
        && expression.asCall().arguments.size() == 1) {
        if (const auto polynomial = toRationalPolynomial(
                expression.asCall().arguments[0], variable, builtins,
                PolynomialConversionOptions{4096, 8192});
            polynomial && polynomial->degree() >= 3
            && polynomial->coefficient(0) == Rational{BigInt{1}}) {
            preferEarlyBinomial = true;
            for (std::size_t i = 1; i < polynomial->degree(); ++i)
                if (!polynomial->coefficient(i).isZero()) {
                    preferEarlyBinomial = false;
                    break;
                }
        }
    }
    else if (isHead(expression, builtins, BuiltinId::Divide)
        && expression.asCall().arguments.size() == 2
        && isOne(expression.asCall().arguments[0])) {
        if (const auto polynomial = toRationalPolynomial(
                expression.asCall().arguments[1], variable, builtins,
                PolynomialConversionOptions{4096, 8192});
            polynomial && polynomial->degree() >= 5
            && polynomial->coefficient(0) == Rational{BigInt{1}}) {
            preferEarlyBinomial = true;
            for (std::size_t i = 1; i < polynomial->degree(); ++i)
                if (!polynomial->coefficient(i).isZero()) {
                    preferEarlyBinomial = false;
                    break;
                }
        }
    }
    if (preferEarlyBinomial)
        if (auto hypergeometric2F1 = integrateBinomialPower2F1(
                expression, variable, builtins, mathematics, angles))
            return *hypergeometric2F1;

    if (auto dilogarithm = integrateLogOnePlusMonomialOverX(
            expression, variable, builtins, mathematics, angles))
        return *dilogarithm;

    if (auto elementary = integrateElementaryUnary(
            expression, variable, builtins, mathematics, angles))
        return *elementary;

    if (auto standard = integrateStandardUnary(
            expression, variable, builtins, mathematics, angles))
        return *standard;

    if (auto incompleteBeta = integrateIncompleteBetaAffine(
            expression, variable, builtins, mathematics, angles))
        return *incompleteBeta;

    if (auto lambertLogDerivative = integrateLambertWLogDerivative(
            expression, variable, builtins, mathematics, angles))
        return *lambertLogDerivative;

    if (auto shifted = trySpecialFunctionShiftPrimitive(
            expression, variable, builtins, mathematics, angles))
        return *shifted;

    // 同一argumentの高次sin/cos整数冪は有限Fourier和へ厳密還元できる。
    // 汎用reverse-chain / Weierstrass / parts探索より先に処理し、
    // 明らかに有限なfamilyで候補探索コストを払わない。平方とsin*cosは既存のcompact解を優先する。
    if (auto expansion = mathematics::expandTrigMonomial(expression, builtins, 256);
        expansion && expansion->totalDegree >= 3) {
        if (auto result = integrateTrigFourierExpansion(
                std::move(*expansion), variable, builtins, mathematics, angles))
            return *result;
    }

    if (auto combined = tryPrimitiveLinearCombination(
            expression, variable, builtins, mathematics, angles))
        return *combined;

    if (auto reverse = tryReverseChainRule(
            expression, variable, builtins, mathematics, angles))
        return *reverse;

    if (auto rootSubstitution = tryPrincipalSquareRootSubstitution(
            expression, variable, builtins, mathematics, angles, depth))
        return *rootSubstitution;

    // R(sin(theta),cos(theta)) を t=tan(theta/2) で有理函数へ落とす。
    // 局所的な変数変換なのでtanのpoleを跨ぐ大域同値は主張しない。
    if (auto weierstrass = tryWeierstrassSubstitution(
            expression, variable, builtins, mathematics, angles, depth))
        return *weierstrass;

    if (auto byParts = tryIntegrationByParts(
            expression, variable, builtins, mathematics, angles, depth))
        return *byParts;

    // 旧実装ではsin/cosの二乗だけをrewriteSquareIdentityで個別処理していたため、
    // sin[2x]^6のような有限Fourier多項式へ厳密還元できる整数冪が未評価で残った。
    // 既存のcompactなreverse-chain/parts解を優先した後のfallbackとして共有TrigKnowledgeを使い、
    // sin[u]^m cos[u]^nを有限Fourier和へ落として既存の線形積分規則へ再投入する。
    // 積分器は大きな出力を明示的に要求された場合に限り256次まで展開する。
    // FullSimplify側の既定64次上限は維持し、通常の簡約で128項級の式爆発を起こさない。
    if (auto expansion = mathematics::expandTrigMonomial(expression, builtins, 256)) {
        if (auto result = integrateTrigFourierExpansion(
                std::move(*expansion), variable, builtins, mathematics, angles))
            return *result;

        // 非線形argument等で共通duを定数として抜けない場合は，従来どおり
        // Fourier式を汎用integratorへ戻す。Fresnel等への後続変換能力を失わない。
        if (const auto reduced = mathematics::reduceTrigMonomial(expression, builtins, 256)) {
            Expr result = integrateCore(
                simplify(*reduced, builtins, mathematics, angles),
                variable, builtins, mathematics, angles, depth + 1);
            if (!isHead(result, builtins, BuiltinId::SymbolicIntegral))
                return result;
        }
    }

    // 一般binomial 2F1はexactだが，atan/asinや単純reverse-chainより表現が重い。
    // したがって特殊化されたelementary substitutionをすべて試した後のfallbackに置く。
    // algebraic Root/Log全分解よりはcompactなので，該当するbinomial familyでは2F1を優先する。
    if (auto hypergeometric2F1 = integrateBinomialPower2F1(
            expression, variable, builtins, mathematics, angles))
        return *hypergeometric2F1;

    // 高次有理因子のHermite reduction / algebraic-log分解はexactだが，
    // elementary/2F1より表現が重い最終fallbackである。通常の有理部分分数では
    // 一次・二次因子だけを先に処理し，次数3以上はここまで閉じなかった場合だけ展開する。
    if (auto normalizedRational = normalizeRationalFunction(
            expression, variable, builtins, mathematics, angles);
        normalizedRational) {
        if (auto rationalAlgebraic = tryRationalFactored(
                *normalizedRational, variable, builtins, mathematics, angles, true))
            return *rationalAlgebraic;
    }
    if (auto rationalAlgebraic = tryRationalFactored(
            expression, variable, builtins, mathematics, angles, true))
        return *rationalAlgebraic;

    // 小さな標準形・部分積分・特殊函数を優先した後，単一primitive／exponential
    // extensionのexact RDEをfallbackとして使う。既存のcanonical outputを変えず，
    // heuristic候補が閉じない有理係数towerだけを補完する。
    if (auto towerRisch = integrateSingleExtensionRisch(
            expression, variable, builtins, mathematics, angles, depth))
        return *towerRisch;

    if (auto algebraic = integrateQuadraticRisch(expression, variable, builtins, mathematics, angles, depth))
        return *algebraic;
    if (auto extension = integrateAlgebraicExtension(expression, variable, builtins, mathematics, angles, depth))
        return *extension;
    if (auto dilog = integrateExponentialDilogSpan(expression, variable, builtins, mathematics, angles))
        return *dilog;

    return unresolved(original, variable, builtins);
}

[[nodiscard]] bool isInfinityExpr(
    const Expr& expression,
    const expression::Symbol& infinity) {
    return expression.isSymbol() && expression.asSymbol().sameIdentity(infinity);
}

[[nodiscard]] bool isNegativeInfinityExpr(
    const Expr& expression,
    const evaluation::BuiltinRegistry& builtins,
    const expression::Symbol& infinity) {
    return isHead(expression, builtins, BuiltinId::Negate)
        && expression.asCall().arguments.size() == 1
        && isInfinityExpr(expression.asCall().arguments[0], infinity);
}

[[nodiscard]] bool boundsAreProvablyReal(
    const Expr& lower,
    const Expr& upper,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AssumptionSet& assumptions) {
    const mathematics::KnowledgeContext knowledge{builtins, mathematics, assumptions};
    return knowledge.facts(lower).isProvablyReal()
        && knowledge.facts(upper).isProvablyReal();
}

[[nodiscard]] bool domainConditionsProven(
    const Expr& expression,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AssumptionSet& assumptions) {
    const auto conditions = mathematics::expressionDomainConditions(expression, builtins, mathematics);
    if (!conditions)
        return false;
    const mathematics::KnowledgeContext knowledge{builtins, mathematics, assumptions};
    for (const mathematics::Predicate& predicate : conditions->predicates()) {
        if (knowledge.prove(predicate) != mathematics::TruthValue::True)
            return false;
    }
    return true;
}

[[nodiscard]] bool integrandHasNoDomainConditions(
    const Expr& expression,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics) {
    const auto conditions = mathematics::expressionDomainConditions(expression, builtins, mathematics);
    return conditions && conditions->empty();
}

[[nodiscard]] bool certifyOnNumericRealInterval(
    const Expr& expression,
    const expression::Symbol& variable,
    const Expr& lower,
    const Expr& upper,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    try {
        evaluation::consumeEvaluationBudget(
            evaluation::EvaluationResource::CertifiedRefinement);
        constexpr std::size_t bits = 192;
        CertifiedEvaluator evaluator{builtins, mathematics, angles};
        const auto lowerValue = evaluator.enclose(lower, bits);
        const auto upperValue = evaluator.enclose(upper, bits);
        if (!lowerValue || !upperValue || !lowerValue->isReal() || !upperValue->isReal())
            return false;

        const RealInterval interval = approximation::hull(
            lowerValue->asReal(), upperValue->asReal());
        const CertifiedBinding binding{variable, CertifiedValue{interval}};
        return evaluator.enclose(
            expression, bits, std::span<const CertifiedBinding>{&binding, 1}).has_value();
    }
    catch (const error::CalcError&) {
        // Unified EvaluationBudgetの超過を「intervalで証明できなかった」へ
        // 読み替えない。資源diagnosticはtop-levelまでそのまま伝播させる。
        throw;
    }
    catch (...) {
        return false;
    }
}

[[nodiscard]] bool safeForDefiniteIntegral(
    const Expr& expression,
    const expression::Symbol& variable,
    const Expr& lower,
    const Expr& upper,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const mathematics::AssumptionSet& assumptions) {
    if (!boundsAreProvablyReal(lower, upper, builtins, mathematics, assumptions))
        return false;
    if (integrandHasNoDomainConditions(expression, builtins, mathematics))
        return true;
    if (domainConditionsProven(expression, builtins, mathematics, assumptions))
        return true;
    return certifyOnNumericRealInterval(
        expression, variable, lower, upper, builtins, mathematics, angles);
}

[[nodiscard]] bool rationalDenominatorHasNoRealPoleOnImproperPath(
    const Expr& expression,
    const expression::Symbol& variable,
    const Expr& lower,
    const Expr& upper,
    const evaluation::BuiltinRegistry& builtins,
    const expression::Symbol& infinity) {
    if (!isHead(expression, builtins, BuiltinId::Divide)
        || expression.asCall().arguments.size() != 2)
        return false;
    const auto denominator = toRationalPolynomial(
        expression.asCall().arguments[1], variable, builtins, {16, 128});
    if (!denominator || denominator->isZero())
        return false;
    if (denominator->degree() == 0)
        return true;

    const auto lowerValue = expression::exact::realRational(lower);
    const auto upperValue = expression::exact::realRational(upper);
    const bool lowerInfinite = isNegativeInfinityExpr(lower, builtins, infinity);
    const bool upperInfinite = isInfinityExpr(upper, infinity);
    if ((!lowerValue && !lowerInfinite) || (!upperValue && !upperInfinite))
        return false;

    auto inOpenPath = [&](const Rational& root) {
        if (!lowerInfinite && !(*lowerValue < root))
            return false;
        if (!upperInfinite && !(root < *upperValue))
            return false;
        return true;
    };

    RationalPolynomial remaining = *denominator;
    for (std::size_t count = 0; count < 16 && remaining.degree() > 0; ++count) {
        const RationalRootSearchResult search = findRationalRoot(
            remaining, RationalRootSearchOptions{200000, 10000});
        if (search.root) {
            if (inOpenPath(*search.root))
                return false;
            const auto quotient = divideByLinearFactor(remaining, *search.root);
            if (!quotient)
                return false;
            remaining = *quotient;
            continue;
        }
        if (remaining.degree() == 2) {
            const Rational a = remaining.coefficient(2);
            const Rational b = remaining.coefficient(1);
            const Rational c = remaining.coefficient(0);
            const Rational discriminant = b * b - Rational{BigInt{4}} * a * c;
            // 負の判別式なら実根なし。0は重根でRationalなので上の探索で見つかる。
            if (discriminant.numerator().isNegative())
                return true;
            return false;
        }
        return search.complete && remaining.degree() == 0;
    }
    return remaining.degree() == 0;
}

[[nodiscard]] bool inverseSqrtEndpointClass(
    const Expr& expression,
    const expression::Symbol& variable,
    const Expr& lower,
    const Expr& upper,
    const evaluation::BuiltinRegistry& builtins,
    const expression::Symbol& infinity) {
    if (isInfinityExpr(upper, infinity) || isNegativeInfinityExpr(lower, builtins, infinity))
        return false;
    if (!isHead(expression, builtins, BuiltinId::Divide)
        || expression.asCall().arguments.size() != 2)
        return false;
    const Expr& numerator = expression.asCall().arguments[0];
    const Expr& denominator = expression.asCall().arguments[1];
    if (!numerator.isNumber() || !isHead(denominator, builtins, BuiltinId::Sqrt)
        || denominator.asCall().arguments.size() != 1)
        return false;
    const auto affine = toRationalPolynomial(
        denominator.asCall().arguments[0], variable, builtins, {1, 4});
    const auto lo = expression::exact::realRational(lower);
    const auto hi = expression::exact::realRational(upper);
    if (!affine || affine->degree() != 1 || !lo || !hi)
        return false;
    const Rational slope = affine->coefficient(1);
    const Rational atLo = evaluatePolynomial(*affine, *lo);
    const Rational atHi = evaluatePolynomial(*affine, *hi);
    if (slope.numerator().isNegative())
        return atHi.isZero() && !atLo.numerator().isNegative();
    return atLo.isZero() && !atHi.numerator().isNegative();
}

[[nodiscard]] bool logarithmEndpointClass(
    const Expr& expression,
    const expression::Symbol& variable,
    const Expr& lower,
    const Expr& upper,
    const evaluation::BuiltinRegistry& builtins) {
    if (!isHead(expression, builtins, BuiltinId::Log)
        || expression.asCall().arguments.size() != 1)
        return false;
    const auto affine = toRationalPolynomial(
        expression.asCall().arguments[0], variable, builtins, {1, 4});
    const auto lo = expression::exact::realRational(lower);
    const auto hi = expression::exact::realRational(upper);
    if (!affine || affine->degree() != 1 || !lo || !hi)
        return false;
    const Rational atLo = evaluatePolynomial(*affine, *lo);
    const Rational atHi = evaluatePolynomial(*affine, *hi);
    const Rational slope = affine->coefficient(1);
    if (slope.numerator().isNegative())
        return atHi.isZero() && !atLo.numerator().isNegative();
    return atLo.isZero() && !atHi.numerator().isNegative();
}

[[nodiscard]] bool nestedLogarithmEndpointClass(
    const Expr& expression,
    const expression::Symbol& variable,
    const Expr& lower,
    const Expr& upper,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics) {
    if (!isHead(expression, builtins, BuiltinId::Log)
        || expression.asCall().arguments.size() != 1)
        return false;
    const Expr& innerLog = expression.asCall().arguments[0];
    if (!isHead(innerLog, builtins, BuiltinId::Log)
        || innerLog.asCall().arguments.size() != 1)
        return false;
    const Expr& inner = innerLog.asCall().arguments[0];
    if (!inner.isSymbol() || !inner.asSymbol().sameIdentity(variable))
        return false;

    const auto lo = expression::exact::realRational(lower);
    if (!lo || *lo != Rational{BigInt{1}})
        return false;
    if (const auto hi = expression::exact::realRational(upper))
        return *hi > Rational{BigInt{1}};
    if (!upper.isSymbol())
        return false;
    const auto* constant = mathematics.findConstant(upper.asSymbol());
    return constant && (constant->id == mathematics::ConstantId::E
        || constant->id == mathematics::ConstantId::Pi
        || constant->id == mathematics::ConstantId::Phi);
}

[[nodiscard]] bool safeForImproperIntegral(
    const Expr& expression,
    const expression::Symbol& variable,
    const Expr& lower,
    const Expr& upper,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const expression::Symbol& infinity) {
    if (integrandHasNoDomainConditions(expression, builtins, mathematics))
        return true;
    if (rationalDenominatorHasNoRealPoleOnImproperPath(
            expression, variable, lower, upper, builtins, infinity))
        return true;
    if (inverseSqrtEndpointClass(
            expression, variable, lower, upper, builtins, infinity))
        return true;
    if (logarithmEndpointClass(expression, variable, lower, upper, builtins))
        return true;
    return nestedLogarithmEndpointClass(
        expression, variable, lower, upper, builtins, mathematics);
}

[[nodiscard]] bool isNestedLogOfVariable(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins) {
    if (!isHead(expression, builtins, BuiltinId::Log)
        || expression.asCall().arguments.size() != 1)
        return false;
    const Expr& inner = expression.asCall().arguments[0];
    return isHead(inner, builtins, BuiltinId::Log)
        && inner.asCall().arguments.size() == 1
        && inner.asCall().arguments[0].isSymbol()
        && inner.asCall().arguments[0].asSymbol().sameIdentity(variable);
}

[[nodiscard]] bool isVariableTimesNestedLog(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins) {
    if (!isHead(expression, builtins, BuiltinId::Multiply)
        || expression.asCall().arguments.size() != 2)
        return false;
    const auto& factors = expression.asCall().arguments;
    return (factors[0].isSymbol() && factors[0].asSymbol().sameIdentity(variable)
            && isNestedLogOfVariable(factors[1], variable, builtins))
        || (factors[1].isSymbol() && factors[1].asSymbol().sameIdentity(variable)
            && isNestedLogOfVariable(factors[0], variable, builtins));
}

[[nodiscard]] bool isLiOfVariable(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins) {
    return isHead(expression, builtins, BuiltinId::LogarithmicIntegralLi)
        && expression.asCall().arguments.size() == 1
        && expression.asCall().arguments[0].isSymbol()
        && expression.asCall().arguments[0].asSymbol().sameIdentity(variable);
}

[[nodiscard]] bool isLogLogPrimitiveAtUnitEndpoint(
    const Expr& primitive,
    const expression::Symbol& variable,
    const Expr& endpoint,
    LimitDirection direction,
    const evaluation::BuiltinRegistry& builtins) {
    const auto point = expression::exact::realRational(endpoint);
    if (!point || *point != Rational{BigInt{1}} || direction != LimitDirection::Right)
        return false;
    if (!isHead(primitive, builtins, BuiltinId::Subtract)
        || primitive.asCall().arguments.size() != 2)
        return false;
    const auto& terms = primitive.asCall().arguments;
    return isVariableTimesNestedLog(terms[0], variable, builtins)
        && isLiOfVariable(terms[1], variable, builtins);
}

[[nodiscard]] Expr endpointPrimitiveValue(
    const Expr& primitive,
    const expression::Symbol& variable,
    const Expr& endpoint,
    LimitDirection direction,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const expression::Symbol& infinity,
    const mathematics::AssumptionSet& assumptions) {
    // lim_{x->1+}(x log(log(x)) - li(x)) = -EulerGamma = digamma(1).
    // 各項は個別に発散するため、通常の項別endpoint評価より先に組として処理する。
    if (isLogLogPrimitiveAtUnitEndpoint(primitive, variable, endpoint, direction, builtins))
        return call(builtins, BuiltinId::Digamma, {integer(1)});

    if (const auto endpointValue = expression::exact::realRational(endpoint);
        endpointValue && endpointValue->isZero()
        && (isHead(primitive, builtins, BuiltinId::SineIntegralSi)
            || isHead(primitive, builtins, BuiltinId::FresnelC)
            || isHead(primitive, builtins, BuiltinId::FresnelS))
        && primitive.asCall().arguments.size() == 1
        && primitive.asCall().arguments[0].isSymbol()
        && primitive.asCall().arguments[0].asSymbol().sameIdentity(variable))
        return integer(0);

    if (isInfinityExpr(endpoint, infinity) || isNegativeInfinityExpr(endpoint, builtins, infinity))
        return limitExpression(
            primitive, variable, endpoint, LimitDirection::TwoSided,
            builtins, mathematics, angles, infinity, assumptions);

    Expr raw = substituteSymbol(primitive, variable, endpoint);
    const auto rawConditions = mathematics::expressionDomainConditions(raw, builtins, mathematics);
    const mathematics::KnowledgeContext knowledge{builtins, mathematics, assumptions};
    bool falseCondition = false;
    if (rawConditions)
        for (const auto& predicate : rawConditions->predicates())
            falseCondition |= knowledge.prove(predicate) == mathematics::TruthValue::False;
    if (!falseCondition) {
        Expr direct = simplification::Simplifier{}.simplify(
            std::move(raw),
            simplification::SimplificationContext{builtins, mathematics, angles, assumptions});
        return direct;
    }

    return limitExpression(
        primitive, variable, endpoint, direction,
        builtins, mathematics, angles, infinity, assumptions);
}

[[nodiscard]] Expr subtractEndpointValues(
    Expr high,
    Expr low,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const expression::Symbol& infinity,
    const mathematics::AssumptionSet& assumptions,
    const Expr& unresolvedExpression,
    const expression::Symbol& variable,
    const Expr& lower,
    const Expr& upper) {
    const bool highPosInf = isInfinityExpr(high, infinity);
    const bool highNegInf = isNegativeInfinityExpr(high, builtins, infinity);
    const bool lowPosInf = isInfinityExpr(low, infinity);
    const bool lowNegInf = isNegativeInfinityExpr(low, builtins, infinity);
    if ((highPosInf && lowPosInf) || (highNegInf && lowNegInf)
        || (highPosInf && lowNegInf) || (highNegInf && lowPosInf)) {
        // 両端が無限大になる場合、符号だけではCauchy cancellationを定義しない。
        return call(builtins, BuiltinId::SymbolicIntegral, {
            unresolvedExpression, Expr::array({3}, {Expr{variable}, lower, upper})});
    }
    if (highPosInf || lowNegInf)
        return Expr{infinity};
    if (highNegInf)
        return call(builtins, BuiltinId::Negate, {Expr{infinity}});
    if (lowPosInf)
        return call(builtins, BuiltinId::Negate, {Expr{infinity}});

    Expr difference = subtract(
        builtins, mathematics, angles, std::move(high), std::move(low));
    difference = expandExpression(
        difference, builtins, mathematics, angles, AlgebraTransformOptions{1024});
    return simplification::fullSimplify(
        std::move(difference),
        simplification::SimplificationContext{builtins, mathematics, angles, assumptions},
        simplification::FullSimplificationOptions{48});
}

} // namespace

namespace {

[[nodiscard]] bool isRecognizedNoFiniteClosedFormFamily(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins) {
    // ここは「一般に積分不能」を証明する判定器ではない。
    // カタログで意図的に未評価とする代表familyだけを明示認識し、
    // 実装漏れによるUnsupportedとユーザー表示上で区別する。
    if (isHead(expression, builtins, BuiltinId::Power)
        && expression.asCall().arguments.size() == 2
        && expression.asCall().arguments[0].isSymbol()
        && expression.asCall().arguments[0].asSymbol().sameIdentity(variable)
        && expression.asCall().arguments[1].isSymbol()
        && expression.asCall().arguments[1].asSymbol().sameIdentity(variable))
        return true;

    if (isHead(expression, builtins, BuiltinId::Sin)
        && expression.asCall().arguments.size() == 1) {
        const Expr& inner = expression.asCall().arguments[0];
        if (isHead(inner, builtins, BuiltinId::Sin)
            && inner.asCall().arguments.size() == 1
            && inner.asCall().arguments[0].isSymbol()
            && inner.asCall().arguments[0].asSymbol().sameIdentity(variable))
            return true;
    }

    if (isHead(expression, builtins, BuiltinId::Exp)
        && expression.asCall().arguments.size() == 1) {
        const Expr& inner = expression.asCall().arguments[0];
        if (isHead(inner, builtins, BuiltinId::Sin)
            && inner.asCall().arguments.size() == 1
            && inner.asCall().arguments[0].isSymbol()
            && inner.asCall().arguments[0].asSymbol().sameIdentity(variable))
            return true;
    }
    return false;
}


[[nodiscard]] bool isExactZeroExpr(const Expr& expression) {
    return expression.isNumber() && expression.asNumber().isZero();
}

[[nodiscard]] bool isExactOneExpr(const Expr& expression) {
    return expression.isNumber() && expression.asNumber().isReal()
        && expression.asNumber().asReal() == numeric::RealNumber{BigInt{1}};
}

[[nodiscard]] bool proveGreaterThan(
    const Expr& lhs,
    const Expr& rhs,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AssumptionSet& assumptions) {
    return mathematics::KnowledgeContext{builtins, mathematics, assumptions}.prove(
        mathematics::relation(mathematics::RelationKind::Greater, lhs, rhs))
        == mathematics::TruthValue::True;
}

[[nodiscard]] std::optional<Expr> variablePowerExponent(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins) {
    if (expression.isSymbol() && expression.asSymbol().sameIdentity(variable))
        return integer(1);
    if (isHead(expression, builtins, BuiltinId::Power)
        && expression.asCall().arguments.size() == 2
        && expression.asCall().arguments[0].isSymbol()
        && expression.asCall().arguments[0].asSymbol().sameIdentity(variable)
        && !containsVariable(expression.asCall().arguments[1], variable))
        return expression.asCall().arguments[1];
    return std::nullopt;
}

struct GammaKernelMatch final {
    Expr outside;
    Expr nu;
    Rational mu;
    Expr scale;
};

[[nodiscard]] std::optional<GammaKernelMatch> matchPositiveHalfLineGammaKernel(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    FactorSplit outer = splitConstantFactor(
        expression, variable, builtins, mathematics, angles);

    std::vector<Expr> factors;
    if (isHead(outer.dependent, builtins, BuiltinId::Multiply))
        factors.assign(
            outer.dependent.asCall().arguments.begin(),
            outer.dependent.asCall().arguments.end());
    else
        factors.push_back(outer.dependent);

    const Expr* exponential = nullptr;
    std::optional<Expr> monomialExponent;
    for (const Expr& factor : factors) {
        if (isHead(factor, builtins, BuiltinId::Exp)
            && factor.asCall().arguments.size() == 1) {
            if (exponential)
                return std::nullopt;
            exponential = &factor;
            continue;
        }
        if (isOne(factor))
            continue;
        if (monomialExponent)
            return std::nullopt;
        monomialExponent = variablePowerExponent(factor, variable, builtins);
        if (!monomialExponent)
            return std::nullopt;
    }
    if (!exponential)
        return std::nullopt;

    const Expr& exponent = exponential->asCall().arguments[0];
    FactorSplit exponentSplit = splitConstantFactor(
        exponent, variable, builtins, mathematics, angles);
    auto muExpr = variablePowerExponent(exponentSplit.dependent, variable, builtins);
    if (!muExpr)
        return std::nullopt;
    const auto mu = expression::exact::realRational(*muExpr);
    if (!mu || !(*mu > Rational{BigInt{0}}))
        return std::nullopt;

    Expr scale = simplify(
        negate(builtins, mathematics, angles, exponentSplit.constant),
        builtins, mathematics, angles);
    Expr nu = simplify(
        add(builtins, mathematics, angles,
            {monomialExponent ? *monomialExponent : integer(0), integer(1)}),
        builtins, mathematics, angles);
    return GammaKernelMatch{std::move(outer.constant), std::move(nu), *mu, std::move(scale)};
}

[[nodiscard]] std::optional<std::pair<Expr, Expr>> matchEulerBetaKernel(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    if (!isHead(expression, builtins, BuiltinId::Multiply)
        || expression.asCall().arguments.size() != 2)
        return std::nullopt;

    const Expr oneMinusX = simplify(
        subtract(builtins, mathematics, angles, integer(1), Expr{variable}),
        builtins, mathematics, angles);
    std::optional<Expr> a;
    std::optional<Expr> b;
    for (const Expr& factor : expression.asCall().arguments) {
        if (!isHead(factor, builtins, BuiltinId::Power)
            || factor.asCall().arguments.size() != 2
            || containsVariable(factor.asCall().arguments[1], variable))
            return std::nullopt;
        const auto& args = factor.asCall().arguments;
        Expr parameter = simplify(
            add(builtins, mathematics, angles, {args[1], integer(1)}),
            builtins, mathematics, angles);
        if (args[0].isSymbol() && args[0].asSymbol().sameIdentity(variable))
            a = std::move(parameter);
        else if (simplify(args[0], builtins, mathematics, angles) == oneMinusX)
            b = std::move(parameter);
        else
            return std::nullopt;
    }
    if (!a || !b)
        return std::nullopt;
    return std::pair<Expr, Expr>{std::move(*a), std::move(*b)};
}

[[nodiscard]] bool isVariableSquareExpr(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins) {
    if (!isHead(expression, builtins, BuiltinId::Power)
        || expression.asCall().arguments.size() != 2)
        return false;
    const auto& args = expression.asCall().arguments;
    return args[0].isSymbol() && args[0].asSymbol().sameIdentity(variable)
        && args[1].isNumber() && args[1].asNumber().isReal()
        && args[1].asNumber().asReal() == numeric::RealNumber{BigInt{2}};
}

[[nodiscard]] std::optional<Expr> squaredParameter(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins) {
    if (!isHead(expression, builtins, BuiltinId::Power)
        || expression.asCall().arguments.size() != 2)
        return std::nullopt;
    const auto& args = expression.asCall().arguments;
    if (containsVariable(args[0], variable)
        || !args[1].isNumber() || !args[1].asNumber().isReal()
        || !(args[1].asNumber().asReal() == numeric::RealNumber{BigInt{2}}))
        return std::nullopt;
    return args[0];
}

[[nodiscard]] std::optional<Expr> symmetricCircleParameter(
    const Expr& radicand,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins) {
    if (!isHead(radicand, builtins, BuiltinId::Subtract)
        || radicand.asCall().arguments.size() != 2
        || !isVariableSquareExpr(radicand.asCall().arguments[1], variable, builtins))
        return std::nullopt;
    return squaredParameter(radicand.asCall().arguments[0], variable, builtins);
}

[[nodiscard]] std::optional<Expr> cauchyScaleParameter(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins) {
    if (!isHead(expression, builtins, BuiltinId::Divide)
        || expression.asCall().arguments.size() != 2
        || !isExactOneExpr(expression.asCall().arguments[0]))
        return std::nullopt;
    const Expr& denominator = expression.asCall().arguments[1];
    if (!isHead(denominator, builtins, BuiltinId::Add)
        || denominator.asCall().arguments.size() != 2)
        return std::nullopt;
    const auto& terms = denominator.asCall().arguments;
    if (isVariableSquareExpr(terms[0], variable, builtins))
        return squaredParameter(terms[1], variable, builtins);
    if (isVariableSquareExpr(terms[1], variable, builtins))
        return squaredParameter(terms[0], variable, builtins);
    return std::nullopt;
}

[[nodiscard]] std::optional<Expr> zetaMellinParameter(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    if (!isHead(expression, builtins, BuiltinId::Divide)
        || expression.asCall().arguments.size() != 2)
        return std::nullopt;
    const auto& args = expression.asCall().arguments;
    const auto exponent = variablePowerExponent(args[0], variable, builtins);
    if (!exponent)
        return std::nullopt;
    if (!isHead(args[1], builtins, BuiltinId::Subtract)
        || args[1].asCall().arguments.size() != 2
        || !isExactOneExpr(args[1].asCall().arguments[1]))
        return std::nullopt;
    const Expr& exponential = args[1].asCall().arguments[0];
    if (!isHead(exponential, builtins, BuiltinId::Exp)
        || exponential.asCall().arguments.size() != 1
        || !(exponential.asCall().arguments[0].isSymbol()
            && exponential.asCall().arguments[0].asSymbol().sameIdentity(variable)))
        return std::nullopt;
    return simplify(add(builtins, mathematics, angles, {*exponent, integer(1)}),
        builtins, mathematics, angles);
}

struct BetaReflectionKernel final {
    Expr a;
    Rational q;
};

[[nodiscard]] std::optional<BetaReflectionKernel> betaReflectionKernel(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    if (!isHead(expression, builtins, BuiltinId::Divide)
        || expression.asCall().arguments.size() != 2)
        return std::nullopt;
    const auto& args = expression.asCall().arguments;

    Expr numeratorExponent = integer(0);
    if (!isExactOneExpr(args[0])) {
        auto exponent = variablePowerExponent(args[0], variable, builtins);
        if (!exponent)
            return std::nullopt;
        numeratorExponent = std::move(*exponent);
    }

    if (!isHead(args[1], builtins, BuiltinId::Add)
        || args[1].asCall().arguments.size() != 2)
        return std::nullopt;
    const auto& denominatorTerms = args[1].asCall().arguments;
    const Expr* variablePower = nullptr;
    if (isExactOneExpr(denominatorTerms[0]))
        variablePower = &denominatorTerms[1];
    else if (isExactOneExpr(denominatorTerms[1]))
        variablePower = &denominatorTerms[0];
    if (!variablePower)
        return std::nullopt;

    auto qExpr = variablePowerExponent(*variablePower, variable, builtins);
    if (!qExpr)
        return std::nullopt;
    const auto q = expression::exact::realRational(*qExpr);
    if (!q || !(*q > Rational{BigInt{0}}))
        return std::nullopt;

    Expr a = simplify(add(builtins, mathematics, angles, {
        std::move(numeratorExponent), integer(1)}), builtins, mathematics, angles);
    return BetaReflectionKernel{std::move(a), *q};
}

struct UnitPoleKernel final {
    Expr pole;
    bool negated = false;
};

[[nodiscard]] std::optional<UnitPoleKernel> unitPoleKernel(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins) {
    if (!isHead(expression, builtins, BuiltinId::Divide)
        || expression.asCall().arguments.size() != 2
        || !isExactOneExpr(expression.asCall().arguments[0]))
        return std::nullopt;
    const Expr& denominator = expression.asCall().arguments[1];
    if (!isHead(denominator, builtins, BuiltinId::Subtract)
        || denominator.asCall().arguments.size() != 2)
        return std::nullopt;
    const auto& terms = denominator.asCall().arguments;
    if (terms[0].isSymbol() && terms[0].asSymbol().sameIdentity(variable)
        && !containsVariable(terms[1], variable))
        return UnitPoleKernel{terms[1], false};
    if (terms[1].isSymbol() && terms[1].asSymbol().sameIdentity(variable)
        && !containsVariable(terms[0], variable))
        return UnitPoleKernel{terms[0], true};
    return std::nullopt;
}

[[nodiscard]] std::optional<Expr> fermiMellinParameter(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    if (!isHead(expression, builtins, BuiltinId::Divide)
        || expression.asCall().arguments.size() != 2)
        return std::nullopt;
    const auto& args = expression.asCall().arguments;
    const auto exponent = variablePowerExponent(args[0], variable, builtins);
    if (!exponent)
        return std::nullopt;
    if (!isHead(args[1], builtins, BuiltinId::Add)
        || args[1].asCall().arguments.size() != 2)
        return std::nullopt;
    const auto& denominatorTerms = args[1].asCall().arguments;
    const Expr* exponential = nullptr;
    if (isExactOneExpr(denominatorTerms[0]))
        exponential = &denominatorTerms[1];
    else if (isExactOneExpr(denominatorTerms[1]))
        exponential = &denominatorTerms[0];
    if (!exponential || !isHead(*exponential, builtins, BuiltinId::Exp)
        || exponential->asCall().arguments.size() != 1
        || !(exponential->asCall().arguments[0].isSymbol()
            && exponential->asCall().arguments[0].asSymbol().sameIdentity(variable)))
        return std::nullopt;
    return simplify(add(builtins, mathematics, angles, {*exponent, integer(1)}),
        builtins, mathematics, angles);
}

[[nodiscard]] std::optional<std::pair<Expr, Expr>> frullaniScales(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    if (!isHead(expression, builtins, BuiltinId::Divide)
        || expression.asCall().arguments.size() != 2
        || !(expression.asCall().arguments[1].isSymbol()
            && expression.asCall().arguments[1].asSymbol().sameIdentity(variable)))
        return std::nullopt;
    const Expr& numerator = expression.asCall().arguments[0];
    if (!isHead(numerator, builtins, BuiltinId::Subtract)
        || numerator.asCall().arguments.size() != 2)
        return std::nullopt;

    const auto scaleOf = [&](const Expr& term) -> std::optional<Expr> {
        if (!isHead(term, builtins, BuiltinId::Exp)
            || term.asCall().arguments.size() != 1)
            return std::nullopt;
        FactorSplit split = splitConstantFactor(
            term.asCall().arguments[0], variable, builtins, mathematics, angles);
        if (!(split.dependent.isSymbol()
            && split.dependent.asSymbol().sameIdentity(variable)))
            return std::nullopt;
        return simplify(negate(builtins, mathematics, angles, split.constant),
            builtins, mathematics, angles);
    };
    auto first = scaleOf(numerator.asCall().arguments[0]);
    auto second = scaleOf(numerator.asCall().arguments[1]);
    if (!first || !second)
        return std::nullopt;
    return std::pair<Expr, Expr>{std::move(*first), std::move(*second)};
}

struct LogMomentKernel final {
    Expr exponent;
    std::uint64_t logPower = 0;
};

[[nodiscard]] std::optional<LogMomentKernel> logMomentKernel(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins) {
    auto logPowerOf = [&](const Expr& factor) -> std::optional<std::uint64_t> {
        if (isHead(factor, builtins, BuiltinId::Log)
            && factor.asCall().arguments.size() == 1
            && factor.asCall().arguments[0].isSymbol()
            && factor.asCall().arguments[0].asSymbol().sameIdentity(variable))
            return 1;
        if (!isHead(factor, builtins, BuiltinId::Power)
            || factor.asCall().arguments.size() != 2
            || !isHead(factor.asCall().arguments[0], builtins, BuiltinId::Log)
            || factor.asCall().arguments[0].asCall().arguments.size() != 1
            || !factor.asCall().arguments[0].asCall().arguments[0].isSymbol()
            || !factor.asCall().arguments[0].asCall().arguments[0].asSymbol().sameIdentity(variable))
            return std::nullopt;
        const auto power = expression::exact::realRational(factor.asCall().arguments[1]);
        if (!power || !power->isInteger() || !(*power >= Rational{BigInt{1}}))
            return std::nullopt;
        return numeric::tryToUint64(power->numerator());
    };

    if (auto m = logPowerOf(expression))
        return LogMomentKernel{integer(0), *m};
    if (!isHead(expression, builtins, BuiltinId::Multiply)
        || expression.asCall().arguments.size() != 2)
        return std::nullopt;

    const auto& factors = expression.asCall().arguments;
    for (std::size_t logIndex = 0; logIndex < 2; ++logIndex) {
        auto m = logPowerOf(factors[logIndex]);
        if (!m)
            continue;
        auto exponent = variablePowerExponent(factors[1 - logIndex], variable, builtins);
        if (exponent)
            return LogMomentKernel{std::move(*exponent), *m};
    }
    return std::nullopt;
}

[[nodiscard]] std::optional<Rational> reciprocalSqrtOneMinusPower(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins) {
    if (!isHead(expression, builtins, BuiltinId::Divide)
        || expression.asCall().arguments.size() != 2
        || !isExactOneExpr(expression.asCall().arguments[0]))
        return std::nullopt;
    const Expr& denominator = expression.asCall().arguments[1];
    if (!isHead(denominator, builtins, BuiltinId::Sqrt)
        || denominator.asCall().arguments.size() != 1)
        return std::nullopt;
    const Expr& radicand = denominator.asCall().arguments[0];
    if (!isHead(radicand, builtins, BuiltinId::Subtract)
        || radicand.asCall().arguments.size() != 2
        || !isExactOneExpr(radicand.asCall().arguments[0]))
        return std::nullopt;
    auto qExpr = variablePowerExponent(radicand.asCall().arguments[1], variable, builtins);
    if (!qExpr)
        return std::nullopt;
    auto q = expression::exact::realRational(*qExpr);
    if (!q || !(*q > Rational{BigInt{0}}))
        return std::nullopt;
    return q;
}

[[nodiscard]] Expr gammaExactKernelValue(
    const Expr& argument,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics) {
    if (const auto value = expression::exact::realRational(argument)) {
        if (*value == Rational{BigInt{1}})
            return integer(1);
        if (*value == Rational{BigInt{1}, BigInt{2}})
            return call(builtins, BuiltinId::Sqrt, {pi(mathematics)});
    }
    return call(builtins, BuiltinId::Gamma, {argument});
}

struct MellinBinomialKernel final {
    Expr outside;
    Expr rho;
    Rational q;
    Expr scale;
    Expr beta;
    std::optional<Expr> exponentialScale;
};

// C*x^(rho-1)*(1+d*x^q)^(-beta)*exp(-c*x^q)を認識する。収束とd>0を証明した後に限り，
// 正の軸上の置換で分数のqを正当化する。分数冪の積の書換えは使わない。
[[nodiscard]] std::optional<MellinBinomialKernel> matchMellinBinomialKernel(
    const Expr& expression, const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics, const mathematics::AngleSemantics& angles) {
    Expr outside = integer(1), exponent = integer(0), beta = integer(0);
    std::optional<Rational> q;
    std::optional<Expr> scale, exponentialScale;
    std::size_t nodes = 0;
    const auto sameQ = [&](const Rational& value) {
        if (!(value > Rational{BigInt{0}}) || (q && *q != value)) return false;
        q = value; return true;
    };
    const auto monomial = [&](const Expr& value) -> std::optional<std::pair<Expr, Rational>> {
        auto split = splitConstantFactor(value, variable, builtins, mathematics, angles);
        auto powerExpr = variablePowerExponent(split.dependent, variable, builtins);
        if (!powerExpr && (isHead(split.dependent, builtins, BuiltinId::Sqrt)
                || isHead(split.dependent, builtins, BuiltinId::Cbrt))
            && split.dependent.asCall().arguments.size() == 1
            && split.dependent.asCall().arguments[0].isSymbol()
            && split.dependent.asCall().arguments[0].asSymbol().sameIdentity(variable))
            powerExpr = rational(Rational{BigInt{1},
                BigInt{isHead(split.dependent, builtins, BuiltinId::Sqrt) ? 2 : 3}});
        if (!powerExpr) return std::nullopt;
        const auto degree = expression::exact::realRational(*powerExpr);
        if (!degree || !(*degree > Rational{BigInt{0}})) return std::nullopt;
        return std::pair{std::move(split.constant), *degree};
    };
    const auto collect = [&](auto&& self, const Expr& value, int direction) -> bool {
        if (++nodes > 128) return false;
        if (!containsVariable(value, variable)) {
            outside = direction > 0
                ? multiply(builtins, mathematics, angles, {outside, value})
                : divide(builtins, mathematics, angles, outside, value);
            return true;
        }
        if (isHead(value, builtins, BuiltinId::Multiply)) {
            for (const auto& arg : value.asCall().arguments)
                if (!self(self, arg, direction)) return false;
            return true;
        }
        if (isHead(value, builtins, BuiltinId::Divide) && value.asCall().arguments.size() == 2)
            return self(self, value.asCall().arguments[0], direction)
                && self(self, value.asCall().arguments[1], -direction);
        if (isHead(value, builtins, BuiltinId::Negate) && value.asCall().arguments.size() == 1) {
            outside = negate(builtins, mathematics, angles, outside);
            return self(self, value.asCall().arguments[0], direction);
        }
        if (isHead(value, builtins, BuiltinId::Exp) && value.asCall().arguments.size() == 1) {
            const auto term = monomial(value.asCall().arguments[0]);
            if (!term || !sameQ(term->second)) return false;
            const auto c = multiply(builtins, mathematics, angles, {integer(-direction), term->first});
            exponentialScale = exponentialScale
                ? add(builtins, mathematics, angles, {*exponentialScale, c}) : c;
            return true;
        }
        Expr base = value, powerValue = integer(direction);
        if (isHead(value, builtins, BuiltinId::Power) && value.asCall().arguments.size() == 2) {
            if (containsVariable(value.asCall().arguments[1], variable)) return false;
            base = value.asCall().arguments[0];
            powerValue = multiply(builtins, mathematics, angles,
                {integer(direction), value.asCall().arguments[1]});
        } else if ((isHead(value, builtins, BuiltinId::Sqrt) || isHead(value, builtins, BuiltinId::Cbrt))
            && value.asCall().arguments.size() == 1) {
            base = value.asCall().arguments[0];
            powerValue = rational(Rational{BigInt{direction}, BigInt{isHead(value, builtins, BuiltinId::Sqrt) ? 2 : 3}});
        }
        if (base.isSymbol() && base.asSymbol().sameIdentity(variable)) {
            exponent = add(builtins, mathematics, angles, {exponent, powerValue}); return true;
        }
        std::optional<Expr> dependent;
        bool unit = false;
        if (isHead(base, builtins, BuiltinId::Add) && base.asCall().arguments.size() == 2) {
            for (const auto& arg : base.asCall().arguments) {
                if (isExactOneExpr(arg)) unit = true;
                else dependent = arg;
            }
        } else if (isHead(base, builtins, BuiltinId::Subtract) && base.asCall().arguments.size() == 2
            && isExactOneExpr(base.asCall().arguments[0])) {
            unit = true;
            dependent = negate(builtins, mathematics, angles, base.asCall().arguments[1]);
        }
        if (!unit || !dependent) return false;
        const auto term = monomial(*dependent);
        if (!term || !sameQ(term->second) || (scale && *scale != term->first)) return false;
        scale = term->first;
        beta = subtract(builtins, mathematics, angles, beta, powerValue);
        return true;
    };
    if (!collect(collect, expression, 1) || !scale || !q) return std::nullopt;
    evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::IntegrationCandidate, nodes);
    return MellinBinomialKernel{outside,
        add(builtins, mathematics, angles, {exponent, integer(1)}), *q, *scale, beta, exponentialScale};
}

// 既存の函数を通じてGamma(a)*U(a,a+1-b,z)を返す。a-bが非整数ならDLMF 13.2.42を使う。
// 以下の整数の場合は特異なGamma/1F1項を作らず，未対応のパラメータ極限は未評価で保つ。
[[nodiscard]] std::optional<Expr> laplaceBetaValue(
    const Expr& a, const Expr& b, const Expr& z,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics, const mathematics::AngleSemantics& angles) {
    const auto av = expression::exact::realRational(a), bv = expression::exact::realRational(b);
    const auto gamma = [&](const Expr& value) { return gammaExactKernelValue(value, builtins, mathematics); };
    const auto zPower = [&](const Expr& exponent) {
        return isExactOneExpr(z) ? integer(1) : power(builtins, mathematics, angles, z, exponent);
    };
    const auto choose = [](std::uint64_t n, std::uint64_t k) {
        BigInt result{1};
        for (std::uint64_t j = 1; j <= k; ++j)
            result = result * BigInt::fromUnsigned(n-j+1) / BigInt::fromUnsigned(j);
        return result;
    };
    const auto polynomialMoment = [&](std::uint64_t n, const Expr& parameter) {
        std::vector<Expr> terms;
        for (std::uint64_t k = 0; k <= n; ++k)
            terms.push_back(divide(builtins, mathematics, angles,
                multiply(builtins, mathematics, angles, {Expr{Number{choose(n,k)}},
                    gamma(add(builtins, mathematics, angles, {parameter, integer(static_cast<std::int64_t>(k))}))}),
                zPower(add(builtins, mathematics, angles,
                    {parameter, integer(static_cast<std::int64_t>(k))}))));
        return add(builtins, mathematics, angles, std::move(terms));
    };
    if (bv && bv->isInteger() && !bv->numerator().isPositive()) {
        const auto n = numeric::tryToUint64(-bv->numerator());
        if (!n || *n > 16) return std::nullopt;
        return polynomialMoment(*n, a);
    }
    if (av && bv && av->isInteger() && bv->isInteger()
        && av->numerator().isPositive() && bv->numerator().isPositive()) {
        const auto ai = numeric::tryToUint64(av->numerator()), bi = numeric::tryToUint64(bv->numerator());
        if (!ai || !bi || *ai > 16 || *bi > 16) return std::nullopt;
        std::vector<Expr> h{divide(builtins, mathematics, angles, integer(1), z)};
        h.push_back(negate(builtins, mathematics, angles,
            multiply(builtins, mathematics, angles, {call(builtins, BuiltinId::Exp, {z}),
                call(builtins, BuiltinId::ExponentialIntegralEi, {negate(builtins, mathematics, angles, z)})})));
        for (std::uint64_t k = 2; k <= *bi; ++k)
            h.push_back(divide(builtins, mathematics, angles,
                subtract(builtins, mathematics, angles, integer(1),
                    multiply(builtins, mathematics, angles, {z, h.back()})), integer(static_cast<std::int64_t>(k-1))));
        std::vector<Expr> terms;
        for (std::uint64_t j = 0; j < *ai; ++j) {
            auto coefficient = choose(*ai-1,j);
            if ((*ai-1-j)%2) coefficient = -coefficient;
            const auto moment = j <= *bi ? h[*bi-j] : polynomialMoment(j-*bi, integer(1));
            terms.push_back(multiply(builtins, mathematics, angles, {Expr{Number{coefficient}}, moment}));
        }
        return add(builtins, mathematics, angles, std::move(terms));
    }
    if (!av || !bv || (*av-*bv).isInteger()) return std::nullopt;
    const auto difference = subtract(builtins, mathematics, angles, a, b);
    auto first = divide(builtins, mathematics, angles,
        multiply(builtins, mathematics, angles, {gamma(a),
            gamma(negate(builtins, mathematics, angles, difference)),
            call(builtins, BuiltinId::Hypergeometric1F1, {a,
                add(builtins, mathematics, angles, {difference, integer(1)}), z})}), gamma(b));
    auto second = multiply(builtins, mathematics, angles, {gamma(difference),
        zPower(negate(builtins, mathematics, angles, difference)),
        call(builtins, BuiltinId::Hypergeometric1F1, {b,
            subtract(builtins, mathematics, angles, integer(1), difference), z})});
    return add(builtins, mathematics, angles, {std::move(first), std::move(second)});
}

[[nodiscard]] std::optional<Expr> tryMellinBinomialDefiniteIntegral(
    const Expr& expression, const expression::Symbol& variable, bool halfLine, bool unitInterval,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics, const mathematics::AngleSemantics& angles,
    const mathematics::AssumptionSet& assumptions) {
    if (!halfLine && !unitInterval) return std::nullopt;
    const auto kernel = matchMellinBinomialKernel(expression, variable, builtins, mathematics, angles);
    if (!kernel) return std::nullopt;
    const auto positive = [&](const Expr& value) {
        return proveGreaterThan(value, integer(0), builtins, mathematics, assumptions);
    };
    const mathematics::KnowledgeContext knowledge{builtins, mathematics, assumptions};
    const simplification::SimplificationContext context{builtins, mathematics, angles, assumptions};
    if (!positive(kernel->rho)) return std::nullopt;
    if (unitInterval) {
        const auto endpoint = subtract(builtins, mathematics, angles, integer(1), kernel->beta);
        if (kernel->q != Rational{BigInt{1}} || kernel->scale != integer(-1)
            || !positive(endpoint) || !kernel->exponentialScale
            || !knowledge.facts(*kernel->exponentialScale).isProvablyReal()) return std::nullopt;
        return simplification::Simplifier{}.simplify(multiply(builtins, mathematics, angles, {
            kernel->outside, call(builtins, BuiltinId::Beta, {kernel->rho, endpoint}),
            call(builtins, BuiltinId::Hypergeometric1F1, {kernel->rho,
                add(builtins, mathematics, angles, {kernel->rho, endpoint}),
                negate(builtins, mathematics, angles, *kernel->exponentialScale)})}), context);
    }
    if (!positive(kernel->scale)) return std::nullopt;
    const auto a = simplification::Simplifier{}.simplify(
        divide(builtins, mathematics, angles, kernel->rho, rational(kernel->q)), context);
    std::optional<Expr> value;
    if (kernel->exponentialScale) {
        if (!positive(*kernel->exponentialScale)) return std::nullopt;
        value = laplaceBetaValue(a, kernel->beta,
            divide(builtins, mathematics, angles, *kernel->exponentialScale, kernel->scale),
            builtins, mathematics, angles);
    } else {
        const auto tail = subtract(builtins, mathematics, angles, kernel->beta, a);
        if (!positive(tail)) return std::nullopt;
        value = call(builtins, BuiltinId::Beta, {a, tail});
    }
    if (!value) return std::nullopt;
    const auto scalePower = isExactOneExpr(kernel->scale) ? integer(1)
        : power(builtins, mathematics, angles, kernel->scale, a);
    return simplification::Simplifier{}.simplify(divide(builtins, mathematics, angles,
        multiply(builtins, mathematics, angles, {kernel->outside, *value}),
        multiply(builtins, mathematics, angles, {rational(kernel->q), scalePower})), context);
}

[[nodiscard]] std::optional<Expr> tryAssumptionAwareDefiniteIntegral(
    const Expr& expression,
    const expression::Symbol& variable,
    const Expr& lower,
    const Expr& upper,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const expression::Symbol& infinitySymbol,
    const mathematics::AssumptionSet& assumptions) {
    const simplification::SimplificationContext context{
        builtins, mathematics, angles, assumptions};
    const mathematics::KnowledgeContext knowledge{builtins, mathematics, assumptions};

    const bool zeroToPositiveInfinity = isExactZeroExpr(lower)
        && isInfinityExpr(upper, infinitySymbol);
    const bool wholeReal = isNegativeInfinityExpr(lower, builtins, infinitySymbol)
        && isInfinityExpr(upper, infinitySymbol);

    // DLMF 25.5.1によるzetaのMellin表示。条件はRe(s)>1。
    if (zeroToPositiveInfinity) {
        if (auto s = zetaMellinParameter(
                expression, variable, builtins, mathematics, angles)) {
            if (proveGreaterThan(*s, integer(1), builtins, mathematics, assumptions))
                return simplification::Simplifier{}.simplify(
                    multiply(builtins, mathematics, angles, {
                        gammaExactKernelValue(*s, builtins, mathematics),
                        call(builtins, BuiltinId::Zeta, {*s})}), context);
        }

        // DLMF 25.5.3を使う。(1-2^(1-s)) zeta[s]はs=1に可除特異点を持つため，
        // その点を厳密な明示的分岐で保つ。
        if (auto s = fermiMellinParameter(
                expression, variable, builtins, mathematics, angles)) {
            if (proveGreaterThan(*s, integer(0), builtins, mathematics, assumptions)) {
                Expr generic = multiply(builtins, mathematics, angles, {
                    gammaExactKernelValue(*s, builtins, mathematics),
                    subtract(builtins, mathematics, angles, integer(1),
                        power(builtins, mathematics, angles, integer(2),
                            subtract(builtins, mathematics, angles, integer(1), *s))),
                    call(builtins, BuiltinId::Zeta, {*s})});
                return detail::makeCases(builtins, {
                    detail::makeCaseBranch(builtins,
                        call(builtins, BuiltinId::Log, {integer(2)}),
                        call(builtins, BuiltinId::Equal, {*s, integer(1)})),
                    detail::makeCaseBranch(builtins,
                        std::move(generic),
                        call(builtins, BuiltinId::NotEqual, {*s, integer(1)}))});
            }
        }

        // t=x^qへの置換後のEulerのBeta積分：int_0^inf x^(a-1)/(1+x^q) dx=Pi/(q sin(Pi a/q))，
        // 条件は0<a<q。
        if (auto kernel = betaReflectionKernel(
                expression, variable, builtins, mathematics, angles)) {
            const Expr q = rational(kernel->q);
            if (proveGreaterThan(kernel->a, integer(0), builtins, mathematics, assumptions)
                && proveGreaterThan(q, kernel->a, builtins, mathematics, assumptions)) {
                Expr ratio = simplify(
                    divide(builtins, mathematics, angles, kernel->a, q),
                    builtins, mathematics, angles);
                Expr phase = call(builtins, BuiltinId::UnitApplied, {
                    multiply(builtins, mathematics, angles, {pi(mathematics), ratio}),
                    Expr{std::string{"Rad"}}});
                return divide(builtins, mathematics, angles, pi(mathematics),
                    multiply(builtins, mathematics, angles, {
                        q, call(builtins, BuiltinId::Sin, {std::move(phase)})}));
            }
        }

        // Frullaniの公式：int_0^inf (exp(-a x)-exp(-b x))/x dx=log(b/a)，条件はa,b>0。
        if (auto scales = frullaniScales(
                expression, variable, builtins, mathematics, angles)) {
            if (proveGreaterThan(scales->first, integer(0), builtins, mathematics, assumptions)
                && proveGreaterThan(scales->second, integer(0), builtins, mathematics, assumptions))
                return call(builtins, BuiltinId::Log, {
                    divide(builtins, mathematics, angles, scales->second, scales->first)});
        }
    }

    if (auto mellin = tryMellinBinomialDefiniteIntegral(expression, variable,
            zeroToPositiveInfinity, isExactZeroExpr(lower) && isExactOneExpr(upper),
            builtins, mathematics, angles, assumptions))
        return *mellin;

    // 有限の実区間の外にある単独の記号的な極は安全である。正の端点比を使い，
    // 負の側で主値対数の分岐定数が生じることを避ける。
    if (!isInfinityExpr(lower, infinitySymbol)
        && !isInfinityExpr(upper, infinitySymbol)
        && !isNegativeInfinityExpr(lower, builtins, infinitySymbol)
        && proveGreaterThan(upper, lower, builtins, mathematics, assumptions)) {
        if (auto pole = unitPoleKernel(expression, variable, builtins)) {
            const bool below = proveGreaterThan(
                lower, pole->pole, builtins, mathematics, assumptions);
            const bool above = proveGreaterThan(
                pole->pole, upper, builtins, mathematics, assumptions);
            if (below || above) {
                Expr ratio = divide(builtins, mathematics, angles,
                    subtract(builtins, mathematics, angles, upper, pole->pole),
                    subtract(builtins, mathematics, angles, lower, pole->pole));
                Expr result = call(builtins, BuiltinId::Log, {
                    simplify(std::move(ratio), builtins, mathematics, angles)});
                if (pole->negated)
                    result = negate(builtins, mathematics, angles, std::move(result));
                return simplification::Simplifier{}.simplify(std::move(result), context);
            }
        }
    }

    // 実軸全体でのCauchy核。
    if (wholeReal) {
        if (auto scale = cauchyScaleParameter(expression, variable, builtins)) {
            if (proveGreaterThan(*scale, integer(0), builtins, mathematics, assumptions))
                return divide(builtins, mathematics, angles, pi(mathematics), *scale);
        }
    }

    // a>0での[-a,a]上の半円核と逆正弦核。端点は広義だが積分は収束する。厳密な被開平式を照合し，
    // 一般の端点安全性の判定に依存しない。
    if (isHead(lower, builtins, BuiltinId::Negate)
        && lower.asCall().arguments.size() == 1
        && upper == lower.asCall().arguments[0]
        && proveGreaterThan(upper, integer(0), builtins, mathematics, assumptions)) {
        const Expr* radicand = nullptr;
        bool reciprocalSqrt = false;
        if (isHead(expression, builtins, BuiltinId::Sqrt)
            && expression.asCall().arguments.size() == 1)
            radicand = &expression.asCall().arguments[0];
        else if (isHead(expression, builtins, BuiltinId::Divide)
            && expression.asCall().arguments.size() == 2
            && isExactOneExpr(expression.asCall().arguments[0])
            && isHead(expression.asCall().arguments[1], builtins, BuiltinId::Sqrt)
            && expression.asCall().arguments[1].asCall().arguments.size() == 1) {
            reciprocalSqrt = true;
            radicand = &expression.asCall().arguments[1].asCall().arguments[0];
        }
        if (radicand) {
            if (auto scale = symmetricCircleParameter(*radicand, variable, builtins);
                scale && *scale == upper) {
                if (reciprocalSqrt)
                    return pi(mathematics);
                return divide(builtins, mathematics, angles,
                    multiply(builtins, mathematics, angles, {
                        pi(mathematics), power(builtins, mathematics, angles, *scale, integer(2))}),
                    integer(2));
            }
        }
    }

    // DLMF 5.9.1の積分：int_0^inf exp(-z x^mu) x^(nu-1) dx=Gamma(nu/mu)/(mu z^(nu/mu))。
    // 条件はmu>0，Re(nu)>0，Re(z)>0。
    if (zeroToPositiveInfinity || wholeReal) {
        if (auto gammaKernel = matchPositiveHalfLineGammaKernel(
                expression, variable, builtins, mathematics, angles)) {
            if (proveGreaterThan(gammaKernel->nu, integer(0), builtins, mathematics, assumptions)
                && proveGreaterThan(gammaKernel->scale, integer(0), builtins, mathematics, assumptions)) {
                Expr ratio = simplification::Simplifier{}.simplify(
                    divide(builtins, mathematics, angles,
                        gammaKernel->nu, rational(gammaKernel->mu)), context);
                Expr scalePower = isExactOneExpr(gammaKernel->scale)
                    ? integer(1)
                    : power(builtins, mathematics, angles, gammaKernel->scale, ratio);
                Expr denominator = multiply(builtins, mathematics, angles, {
                    rational(gammaKernel->mu), std::move(scalePower)});
                Expr result = multiply(builtins, mathematics, angles, {
                    gammaKernel->outside,
                    divide(builtins, mathematics, angles,
                        gammaExactKernelValue(ratio, builtins, mathematics), denominator)});

                if (wholeReal) {
                    // 正の偶数整数mではexp(-a x^m)は偶函数である。
                    // 一般のx^(nu-1)には負の半軸で分岐と偶奇の解析が必要なので，
                    // 全実軸の短絡処理はnu=1に限る。
                    if (!(gammaKernel->nu == integer(1))
                        || !gammaKernel->mu.isInteger()
                        || !(gammaKernel->mu > Rational{BigInt{0}})
                        || !(gammaKernel->mu.numerator() % BigInt{2}).isZero())
                        return std::nullopt;
                    result = multiply(builtins, mathematics, angles, {integer(2), result});
                }
                return simplification::Simplifier{}.simplify(std::move(result), context);
            }
        }
    }

    // [0,1]上の対数モーメント：d^m/da^m int_0^1 x^a dx=(-1)^m m!/(a+1)^(m+1)，条件はa>-1。
    if (isExactZeroExpr(lower) && isExactOneExpr(upper)) {
        if (auto moment = logMomentKernel(expression, variable, builtins)) {
            if (proveGreaterThan(moment->exponent, integer(-1),
                    builtins, mathematics, assumptions)) {
                // 閉形式自体はlog冪次数に制限がない。旧64境界の代わりに，
                // factorial構築へ必要な実作業量を積分budgetへ直接課す。
                evaluation::consumeEvaluationBudget(
                    evaluation::EvaluationResource::IntegrationCandidate,
                    static_cast<std::size_t>(moment->logPower));
                BigInt factorial{1};
                for (std::uint64_t k = 2; k <= moment->logPower; ++k)
                    factorial *= BigInt::fromUnsigned(k);
                if (moment->logPower % 2 != 0)
                    factorial = -factorial;
                Expr next = simplify(add(builtins, mathematics, angles, {
                    moment->exponent, integer(1)}), builtins, mathematics, angles);
                const BigInt denominatorPower =
                    BigInt::fromUnsigned(moment->logPower) + BigInt{1};
                return simplification::Simplifier{}.simplify(
                    divide(builtins, mathematics, angles,
                        Expr{Number{factorial}},
                        power(builtins, mathematics, angles, next,
                            Expr{Number{denominatorPower}})),
                    context);
            }
        }

        // t=x^qで端点の代数的特異点をEulerのBeta積分へ写す。
        if (auto q = reciprocalSqrtOneMinusPower(expression, variable, builtins)) {
            Expr qExpr = rational(*q);
            Expr inverseQ = rational(Rational{BigInt{1}} / *q);
            return simplification::Simplifier{}.simplify(
                divide(builtins, mathematics, angles,
                    call(builtins, BuiltinId::Beta, {
                        inverseQ, rational(Rational{BigInt{1}, BigInt{2}})}),
                    qExpr), context);
        }
    }

    // [0,1]上のEulerのBeta積分。
    if (isExactZeroExpr(lower) && isExactOneExpr(upper)) {
        if (auto betaKernel = matchEulerBetaKernel(
                expression, variable, builtins, mathematics, angles)) {
            if (proveGreaterThan(betaKernel->first, integer(0), builtins, mathematics, assumptions)
                && proveGreaterThan(betaKernel->second, integer(0), builtins, mathematics, assumptions))
                return call(builtins, BuiltinId::Beta,
                    {std::move(betaKernel->first), std::move(betaKernel->second)});
        }
    }

    // べき函数の積分：int_0^a x^n dx=a^(n+1)/(n+1)，条件はa>0，n>-1。
    if (isExactZeroExpr(lower) && !isInfinityExpr(upper, infinitySymbol)) {
        if (auto exponent = variablePowerExponent(expression, variable, builtins)) {
            Expr next = simplification::Simplifier{}.simplify(
                add(builtins, mathematics, angles, {*exponent, integer(1)}), context);
            if (proveGreaterThan(upper, integer(0), builtins, mathematics, assumptions)
                && proveGreaterThan(*exponent, integer(-1), builtins, mathematics, assumptions)) {
                Expr numerator = isExactOneExpr(upper)
                    ? integer(1)
                    : power(builtins, mathematics, angles, upper, next);
                return simplification::Simplifier{}.simplify(
                    divide(builtins, mathematics, angles, std::move(numerator), next), context);
            }
        }
    }

    return std::nullopt;
}

[[nodiscard]] bool unresolvedNeedsDomainInformation(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AssumptionSet& assumptions) {
    if (!containsHead(expression, builtins, BuiltinId::Abs)
        && !containsHead(expression, builtins, BuiltinId::Sign))
        return false;
    const mathematics::ValueFacts facts = mathematics::inferValueFacts(
        Expr{variable}, builtins, mathematics, assumptions);
    return !facts.isProvablyReal();
}

} // namespace

std::optional<Expr> normalizeRationalExpression(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    return normalizeRationalFunction(expression, variable, builtins, mathematics, angles);
}

IntegrationResult integrateExpressionDetailed(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const mathematics::AssumptionSet& assumptions) {
    IntegrationAttemptLog attempts;
    const IntegrationAttemptScope attemptScope{attempts};
    const simplification::SimplificationContext context{
        builtins, mathematics, angles, assumptions};
    const Expr prepared = simplification::Simplifier{}.simplify(expression, context);
    if (const auto series = parseSeriesData(prepared, builtins)) {
        if (auto primitive = integrateSeriesExpression(
                *series, variable, builtins, mathematics, angles))
            return IntegrationResult{std::move(*primitive), IntegrationDisposition::Solved};
    }
    Expr primitive = integrateCore(prepared, variable, builtins, mathematics, angles, 0);

    // rule採用後のprimitiveだけをcanonical化する。derivative-backをruntime gateへ
    // 昇格させず、積分能力を維持したままformat/reparse時のAST順序を安定させる。
    primitive = simplification::Simplifier{}.simplify(primitive, context);
    if (!containsHead(primitive, builtins, BuiltinId::SymbolicIntegral))
        return IntegrationResult{std::move(primitive), IntegrationDisposition::Solved};

    const Expr directUnresolved = unresolved(prepared, variable, builtins);
    std::vector<IntegrationUnresolvedReason> reasons;
    const auto collect=[&](auto&& self,const Expr& value) -> void {
        if (!value.isCall()) return;
        if (isHead(value,builtins,BuiltinId::SymbolicIntegral)) {
            const auto found=std::find_if(attempts.reasons.begin(),attempts.reasons.end(),[&](const auto& reason){return reason.integral==value;});
            if (found!=attempts.reasons.end()) reasons.push_back(*found);
            else reasons.push_back({value,IntegrationDisposition::UnsupportedByEngine,
                "the current engine has no complete reduction for this integral; elementary integrability was not decided"});
            return;
        }
        for (const auto& argument:value.asCall().arguments) self(self,argument);
    };
    collect(collect,primitive);
    if (primitive != directUnresolved)
        return IntegrationResult{std::move(primitive), IntegrationDisposition::Partial,std::move(reasons)};
    if (unresolvedNeedsDomainInformation(
            prepared, variable, builtins, mathematics, assumptions))
        return IntegrationResult{
            std::move(primitive), IntegrationDisposition::ConditionsRequired,std::move(reasons)};
    if (!reasons.empty() && reasons.front().disposition!=IntegrationDisposition::UnsupportedByEngine) {
        const auto disposition=reasons.front().disposition;
        return IntegrationResult{std::move(primitive),disposition,std::move(reasons)};
    }
    if (isRecognizedNoFiniteClosedFormFamily(prepared, variable, builtins))
        return IntegrationResult{
            std::move(primitive), IntegrationDisposition::KnownNoFiniteClosedForm,std::move(reasons)};
    return IntegrationResult{
        std::move(primitive), IntegrationDisposition::UnsupportedByEngine,std::move(reasons)};
}

Expr integrateExpression(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const mathematics::AssumptionSet& assumptions) {
    return integrateExpressionDetailed(
        expression, variable, builtins, mathematics, angles, assumptions).expression;
}

Expr integrateExpression(
    const Expr& expression,
    const expression::Symbol& variable,
    const Expr& lower,
    const Expr& upper,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const expression::Symbol& infinitySymbol,
    const mathematics::AssumptionSet& assumptions) {
    const simplification::SimplificationContext context{
        builtins, mathematics, angles, assumptions};
    const Expr prepared = simplification::Simplifier{}.simplify(expression, context);
    if (auto known = tryAssumptionAwareDefiniteIntegral(
            prepared, variable, lower, upper, builtins, mathematics, angles,
            infinitySymbol, assumptions))
        return *known;

    Expr primitive = integrateCore(prepared, variable, builtins, mathematics, angles, 0);
    primitive = simplification::Simplifier{}.simplify(primitive, context);
    if (isHead(primitive, builtins, BuiltinId::SymbolicIntegral)) {
        return call(builtins, BuiltinId::SymbolicIntegral, {
            expression,
            Expr::array({3}, {Expr{variable}, lower, upper})});
    }

    const bool improper = isInfinityExpr(upper, infinitySymbol)
        || isNegativeInfinityExpr(lower, builtins, infinitySymbol)
        || !safeForDefiniteIntegral(
            prepared, variable, lower, upper,
            builtins, mathematics, angles, assumptions);

    if (improper) {
        if (!safeForImproperIntegral(
                prepared, variable, lower, upper,
                builtins, mathematics, infinitySymbol)) {
            return call(builtins, BuiltinId::SymbolicIntegral, {
                expression,
                Expr::array({3}, {Expr{variable}, lower, upper})});
        }
        Expr high = endpointPrimitiveValue(
            primitive, variable, upper, LimitDirection::Left,
            builtins, mathematics, angles, infinitySymbol, assumptions);
        Expr low = endpointPrimitiveValue(
            primitive, variable, lower, LimitDirection::Right,
            builtins, mathematics, angles, infinitySymbol, assumptions);
        if (isHead(high, builtins, BuiltinId::Limit)
            || isHead(low, builtins, BuiltinId::Limit)) {
            return call(builtins, BuiltinId::SymbolicIntegral, {
                expression,
                Expr::array({3}, {Expr{variable}, lower, upper})});
        }
        return subtractEndpointValues(
            std::move(high), std::move(low), builtins, mathematics, angles,
            infinitySymbol, assumptions, expression, variable, lower, upper);
    }

    Expr high = simplification::Simplifier{}.simplify(
        substituteSymbol(primitive, variable, upper),
        simplification::SimplificationContext{builtins, mathematics, angles, assumptions});
    Expr low = simplification::Simplifier{}.simplify(
        substituteSymbol(primitive, variable, lower),
        simplification::SimplificationContext{builtins, mathematics, angles, assumptions});
    return subtractEndpointValues(
        std::move(high), std::move(low), builtins, mathematics, angles,
        infinitySymbol, assumptions, expression, variable, lower, upper);
}

} // namespace mmcal::symbolic
