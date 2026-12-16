// 記号積分integrate
#include "symbolic/cases.hpp"
#include "integration.hpp"

#include "approximation/certified_evaluator.hpp"
#include "approximation/certification_error.hpp"
#include "approximation/real_interval.hpp"
#include "mathematics/definedness.hpp"
#include "symbolic/regularity.hpp"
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
#include <stdexcept>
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

// One reverse-chain search has a fixed variable, registries and angle context.
// Reuse only exact source expressions within that search; never cache candidates
// or carry results across requests, assumptions, substitutions or array leaves.
class PrimitiveVerificationCache final {
public:
    PrimitiveVerificationCache(
        const expression::Symbol& variable,
        const evaluation::BuiltinRegistry& builtins,
        const mathematics::MathRegistry& mathematics,
        const mathematics::AngleSemantics& angles)
        : variable_(variable), builtins_(builtins), mathematics_(mathematics), angles_(angles) {}

    [[nodiscard]] Expr simplifiedTarget(const Expr& source) {
        Entry* entry = findOrInsert(source);
        if (!entry)
            return simplify(source, builtins_, mathematics_, angles_);
        if (!entry->simplified)
            entry->simplified = simplify(source, builtins_, mathematics_, angles_);
        return *entry->simplified;
    }

    [[nodiscard]] FactorSplit targetFactors(const Expr& source) {
        Entry* entry = findOrInsert(source);
        if (!entry)
            return splitConstantFactor(source, variable_, builtins_, mathematics_, angles_);
        if (!entry->factors)
            entry->factors = splitConstantFactor(source, variable_, builtins_, mathematics_, angles_);
        return *entry->factors;
    }

    [[nodiscard]] std::optional<ExpressionPolynomial> targetPolynomial(const Expr& source) {
        Entry* entry = findOrInsert(source);
        if (!entry)
            return toExpressionPolynomial(source, variable_, builtins_, mathematics_, angles_,
                PolynomialConversionOptions{64, 256});
        if (!entry->polynomialConverted) {
            entry->polynomial = toExpressionPolynomial(source, variable_, builtins_, mathematics_, angles_,
                PolynomialConversionOptions{64, 256});
            // Mark a failed conversion too, but let exceptions propagate normally.
            entry->polynomialConverted = true;
        }
        return entry->polynomial;
    }

private:
    struct Entry final {
        explicit Entry(Expr expression) : source(std::move(expression)) {}
        Expr source;
        std::optional<Expr> simplified;
        std::optional<FactorSplit> factors;
        std::optional<ExpressionPolynomial> polynomial;
        bool polynomialConverted = false;
    };

    [[nodiscard]] Entry* findOrInsert(const Expr& source) {
        for (Entry& entry : entries_) {
            if (entry.source == source)
                return &entry;
        }
        constexpr std::size_t maximumTargets = 16;
        if (entries_.size() == maximumTargets)
            return nullptr;
        entries_.emplace_back(source);
        return &entries_.back();
    }

    const expression::Symbol& variable_;
    const evaluation::BuiltinRegistry& builtins_;
    const mathematics::MathRegistry& mathematics_;
    const mathematics::AngleSemantics& angles_;
    std::vector<Entry> entries_;
};

[[nodiscard]] std::optional<Expr> polynomialProportionalFactor(
    const Expr& lhs,
    const Expr& rhs,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    PrimitiveVerificationCache* cache = nullptr) {
    // Reject an ineligible candidate before expanding the invariant source.
    auto right = toExpressionPolynomial(
        rhs, variable, builtins, mathematics, angles, PolynomialConversionOptions{64, 256});
    if (!right)
        return std::nullopt;
    auto left = cache ? cache->targetPolynomial(lhs) : toExpressionPolynomial(
        lhs, variable, builtins, mathematics, angles, PolynomialConversionOptions{64, 256});
    if (!left || left->degree() != right->degree())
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
    const mathematics::AngleSemantics& angles,
    PrimitiveVerificationCache* cache = nullptr) {
    if (lhs == rhs)
        return integer(1);
    if (const auto polynomialRatio = polynomialProportionalFactor(
            lhs, rhs, variable, builtins, mathematics, angles, cache))
        return polynomialRatio;

    // principal sqrtについて sqrt(k z)=sqrt(k)sqrt(z) は k>0 の実数なら大域的に安全。
    // 二次式の平方完成で生じる正のRational scaleだけをここで認める。
    if (isHead(lhs, builtins, BuiltinId::Sqrt)
        && isHead(rhs, builtins, BuiltinId::Sqrt)
        && lhs.asCall().arguments.size() == 1
        && rhs.asCall().arguments.size() == 1) {
        const auto radicandRatio = polynomialProportionalFactor(
            lhs.asCall().arguments[0], rhs.asCall().arguments[0], variable,
            builtins, mathematics, angles, cache);
        if (radicandRatio) {
            const auto exactRatio = expression::exact::realRational(*radicandRatio);
            if (exactRatio && *exactRatio > Rational{BigInt{0}}) {
                return simplify(call(builtins, BuiltinId::Sqrt, {*radicandRatio}),
                    builtins, mathematics, angles);
            }
        }
    }

    FactorSplit left = cache ? cache->targetFactors(lhs)
        : splitConstantFactor(lhs, variable, builtins, mathematics, angles);
    FactorSplit right = splitConstantFactor(rhs, variable, builtins, mathematics, angles);
    if (isZero(right.constant))
        return std::nullopt;
    if (left.dependent == right.dependent)
        return divide(builtins, mathematics, angles, left.constant, right.constant);
    if (!isOne(left.constant) || !isOne(right.constant)) {
        if (const auto dependentRatio = denominatorProportionalFactor(
                left.dependent, right.dependent, variable,
                builtins, mathematics, angles, cache)) {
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
    const mathematics::AngleSemantics& angles,
    PrimitiveVerificationCache* cache = nullptr) {
    const Expr left = cache ? cache->simplifiedTarget(target)
        : simplify(target, builtins, mathematics, angles);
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
            builtins, mathematics, angles, cache);
        if (!numeratorRatio)
            return std::nullopt;

        if (left.asCall().arguments[1] == right.asCall().arguments[1])
            return numeratorRatio;
        if (const auto denominatorRatio = denominatorProportionalFactor(
                left.asCall().arguments[1], right.asCall().arguments[1], variable,
                builtins, mathematics, angles, cache)) {
            if (isZero(*denominatorRatio))
                return std::nullopt;
            return divide(builtins, mathematics, angles,
                *numeratorRatio, *denominatorRatio);
        }
    }

    FactorSplit lhs = cache ? cache->targetFactors(left)
        : splitConstantFactor(left, variable, builtins, mathematics, angles);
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
                builtins, mathematics, angles, cache)) {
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

    [[nodiscard]] bool zero(const Expr& value) {
        const auto fraction=parse(value);
        return fraction && fraction->numerator.isZero();
    }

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
    const mathematics::AngleSemantics& angles,
    PrimitiveVerificationCache* cache = nullptr) {
    try {
        candidate = simplify(std::move(candidate), builtins, mathematics, angles);
        Expr derivative = differentiateExpression(candidate, variable, builtins, mathematics, angles);
        auto ratio = proportionalFactor(
            integrand, derivative, variable, builtins, mathematics, angles, cache);
        if (!ratio) {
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

    // u u'は函数族によらずu^2の導函数で検証できる。
    candidates.push_back(power(builtins, mathematics, angles, u, two));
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
    PrimitiveVerificationCache cache{variable, builtins, mathematics, angles};
    for (const Expr& u : dependentSubexpressions(integrand, variable, builtins)) {
        // まずsubexpression自身を原始函数候補としてDで検証する。
        // Gamma*DigammaやBetaのlogarithmic derivativeなど，既にDが知る函数族を
        // integrate側へ個別に二重登録せず再利用できる。
        if (auto result = verifiedScaledPrimitive(
                integrand, u, variable, builtins, mathematics, angles, &cache))
            return result;

        for (Expr candidate : primitiveTemplates(u, builtins, mathematics, angles)) {
            if (auto result = verifiedScaledPrimitive(
                    integrand, std::move(candidate), variable,
                    builtins, mathematics, angles, &cache))
                return result;
        }
    }
    return std::nullopt;
}

// 入力に現れない積・商も，少数の函数部分式から生成してDで照合する。
// 算術恒等式の検証は局所primitiveの共通定義域上で行う。
[[nodiscard]] std::optional<Expr> tryGeneratedDifferentialPrimitive(
    const Expr& source, const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics, const mathematics::AngleSemantics& angles) {
    if (!containsHead(source,builtins,BuiltinId::Add)
        && !containsHead(source,builtins,BuiltinId::Subtract)) return std::nullopt;
    std::vector<Expr> atoms{Expr{variable}};
    for (const auto& node:dependentSubexpressions(source,variable,builtins)) {
        if (!node.isCall() || atoms.size()==9) continue;
        const auto* definition=builtins.find(node.asCall().head);
        if (!definition || definition->id==BuiltinId::Add || definition->id==BuiltinId::Subtract
            || definition->id==BuiltinId::Multiply || definition->id==BuiltinId::Divide
            || definition->id==BuiltinId::Negate || definition->id==BuiltinId::Power
            || definition->id==BuiltinId::Derivative || definition->id==BuiltinId::SymbolicIntegral
            || definition->id==BuiltinId::Cases) continue;
        if (std::find(atoms.begin(),atoms.end(),node)==atoms.end()) atoms.push_back(node);
    }
    std::size_t attempts=0;
    for (std::size_t i=0;i<atoms.size();++i) for (std::size_t j=i+1;j<atoms.size();++j) {
        for (const auto& candidate:{multiply(builtins,mathematics,angles,{atoms[i],atoms[j]}),
                divide(builtins,mathematics,angles,atoms[i],atoms[j]),
                divide(builtins,mathematics,angles,atoms[j],atoms[i])}) {
            if (++attempts>48) return std::nullopt;
            evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::IntegrationCandidate);
            if (auto result=verifiedScaledPrimitive(source,candidate,variable,builtins,mathematics,angles)) return result;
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
    Expr parameter;Expr sourceArgument;Expr rootScale=integer(1);bool cosine=false;
};

[[nodiscard]] std::optional<EllipticTrigKernel> matchOneMinusParameterSinSquared(
    const Expr& expression,const expression::Symbol& variable,const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,const mathematics::AngleSemantics& angles) {
    if ((!isHead(expression,builtins,BuiltinId::Add) && !isHead(expression,builtins,BuiltinId::Subtract)) || expression.asCall().arguments.size()!=2) return std::nullopt;
    const auto& terms=expression.asCall().arguments;Expr constant=integer(0);std::optional<EllipticTrigKernel> result;
    for (std::size_t i=0;i<terms.size();++i) {
        const auto term=isHead(expression,builtins,BuiltinId::Subtract) && i==1 ? negate(builtins,mathematics,angles,terms[i]):terms[i];
        if (!containsVariable(term,variable)) {constant=add(builtins,mathematics,angles,{constant,term});continue;}
        const auto split=splitConstantFactor(term,variable,builtins,mathematics,angles);
        if (result || !isHead(split.dependent,builtins,BuiltinId::Power) || split.dependent.asCall().arguments.size()!=2) return std::nullopt;
        const auto& args=split.dependent.asCall().arguments;
        if (args[1]!=integer(2) || (!isHead(args[0],builtins,BuiltinId::Sin) && !isHead(args[0],builtins,BuiltinId::Cos)) || args[0].asCall().arguments.size()!=1) return std::nullopt;
        result=EllipticTrigKernel{negate(builtins,mathematics,angles,split.constant),args[0].asCall().arguments[0],integer(1),isHead(args[0],builtins,BuiltinId::Cos)};
    }
    if (!result) return std::nullopt;
    if (isOne(constant)) return result;
    const mathematics::AssumptionSet scaleAssumptions;
    const mathematics::KnowledgeContext scaleKnowledge{builtins,mathematics,scaleAssumptions};
    if (scaleKnowledge.prove(mathematics::relation(mathematics::RelationKind::Greater,constant,integer(0)))!=mathematics::TruthValue::True) return std::nullopt;
    result->parameter=divide(builtins,mathematics,angles,result->parameter,constant);result->rootScale=call(builtins,BuiltinId::Sqrt,{constant});return result;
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
        matched = matchOneMinusParameterSinSquared(*radicand, variable, builtins, mathematics, angles);
    }
    else if (isHead(expression, builtins, BuiltinId::Divide)
        && expression.asCall().arguments.size() == 2
        && isOne(expression.asCall().arguments[0])) {
        const Expr& denominator = expression.asCall().arguments[1];
        if (isHead(denominator, builtins, BuiltinId::Sqrt)
            && denominator.asCall().arguments.size() == 1) {
            target = BuiltinId::EllipticF;
            radicand = &denominator.asCall().arguments[0];
            matched = matchOneMinusParameterSinSquared(*radicand, variable, builtins, mathematics, angles);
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
                        root.asCall().arguments[0], variable, builtins, mathematics, angles);
                    auto nKernel = matchOneMinusParameterSinSquared(
                        factors[1 - rootIndex], variable, builtins, mathematics, angles);
                    if (mKernel && nKernel && isOne(nKernel->rootScale) && mKernel->cosine==nKernel->cosine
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
    if (matched->cosine) amplitude=add(builtins,mathematics,angles,{amplitude,divide(builtins,mathematics,angles,pi(mathematics),integer(2))});
    Expr primitive = target == BuiltinId::EllipticPi
        ? call(builtins, target, {
            std::move(characteristic), std::move(amplitude), matched->parameter})
        : call(builtins, target, {std::move(amplitude), matched->parameter});
    return multiply(builtins, mathematics, angles, {
        target==BuiltinId::EllipticE ? matched->rootScale:divide(builtins,mathematics,angles,integer(1),matched->rootScale),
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
    Expr beta=integer(0);std::uint64_t degree=0;
    if (const auto direct=exactOnePlusMonomial(logarithmArgument,variable,builtins,mathematics,angles)) {
        beta=rational(direct->beta);degree=direct->degree;
    } else {
        const auto monomial=toExpressionPolynomial(logarithmArgument,variable,builtins,mathematics,angles,{4096,4096});
        if (!monomial || monomial->degree()==0 || !isOne(monomial->coefficient(0))) return std::nullopt;
        degree=static_cast<std::uint64_t>(monomial->degree());
        for (std::size_t i=1;i<degree;++i) if (!isZero(monomial->coefficient(i))) return std::nullopt;
        beta=monomial->coefficient(degree);
    }
    const BigInt degreeInteger = BigInt::fromUnsigned(degree);
    Expr xPower = power(builtins, mathematics, angles,
        Expr{variable}, Expr{Number{degreeInteger}});
    Expr z = multiply(builtins, mathematics, angles, {
        negate(builtins,mathematics,angles,beta), std::move(xPower)});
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
        if ((!isHead(factors[i], builtins, BuiltinId::Add)
                && !isHead(factors[i], builtins, BuiltinId::Subtract))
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
        // 差の符号を保って分配する。1-sin[x]^2も和と同じ線形性を使える。
        Expr expanded = simplify(
            Expr::rebuildCall(factors[i].asCall(), std::move(expandedTerms)),
            builtins, mathematics, angles);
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
    if ((definition->id == BuiltinId::Sin || definition->id == BuiltinId::Cos
            || definition->id == BuiltinId::Tan || definition->id == BuiltinId::Cot
            || definition->id == BuiltinId::Sec || definition->id == BuiltinId::Csc)
        && expression.asCall().arguments.size() == 1) {
        const Expr& source = expression.asCall().arguments[0];
        TrigArgument info = trigArgument(source, builtins, mathematics, angles);
        const auto unit = explicitAngleUnit(source, builtins);
        std::int64_t harmonic = 1;
        if (commonRawArgument) {
            // 明示単位と同じ既定単位は，実効尺度が等しければ同一の位相である。
            if (*commonScale != info.scale)
                return std::nullopt;
            if (*commonRawArgument != info.argument) {
                // 倍角拡張は実有理係数の一次位相に限定する。
                // 複素位相の定積分を，枝・区間の証明なしに新しく評価しない。
                const auto affine = toExpressionPolynomial(*commonRawArgument, variable,
                    builtins, mathematics, angles, PolynomialConversionOptions{1, 8});
                if (!affine || affine->degree() != 1
                    || !expression::exact::realRational(affine->coefficient(0))
                    || !expression::exact::realRational(affine->coefficient(1)))
                    return std::nullopt;
                const auto ratio = PrimitiveIdentityProof{builtins}.factor(
                    info.argument, *commonRawArgument);
                if (!ratio || !ratio->isInteger() || ratio->isZero()
                    || ratio->numerator().abs() > BigInt{8})
                    return std::nullopt;
                harmonic = ratio->numerator().isNegative()
                    ? -static_cast<std::int64_t>(*numeric::tryToUint64(ratio->numerator().abs()))
                    : static_cast<std::int64_t>(*numeric::tryToUint64(ratio->numerator()));
            }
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
        Expr sine = divide(builtins, mathematics, angles,
            multiply(builtins, mathematics, angles, {integer(2), t}), denominator);
        Expr cosine = divide(builtins, mathematics, angles,
            subtract(builtins, mathematics, angles, integer(1), t2), denominator);
        const Expr firstSine = sine, firstCosine = cosine;
        for (std::int64_t n = 1; n < (harmonic < 0 ? -harmonic : harmonic); ++n) {
            Expr nextSine = add(builtins, mathematics, angles, {
                multiply(builtins, mathematics, angles, {sine, firstCosine}),
                multiply(builtins, mathematics, angles, {cosine, firstSine})});
            cosine = subtract(builtins, mathematics, angles,
                multiply(builtins, mathematics, angles, {cosine, firstCosine}),
                multiply(builtins, mathematics, angles, {sine, firstSine}));
            sine = std::move(nextSine);
        }
        if (harmonic < 0) sine = negate(builtins, mathematics, angles, std::move(sine));
        switch (definition->id) {
        case BuiltinId::Sin: return sine;
        case BuiltinId::Cos: return cosine;
        case BuiltinId::Tan: return divide(builtins, mathematics, angles, sine, cosine);
        case BuiltinId::Cot: return divide(builtins, mathematics, angles, cosine, sine);
        case BuiltinId::Sec: return divide(builtins, mathematics, angles, integer(1), cosine);
        case BuiltinId::Csc: return divide(builtins, mathematics, angles, integer(1), sine);
        default: return std::nullopt;
        }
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

struct RationalTrigPhase final {
    Expr source;
    Expr raw;
    Expr scale;
    std::optional<mathematics::AngleUnit> unit;
};

[[nodiscard]] std::optional<RationalTrigPhase> rationalTrigPhase(
    const Expr& expression, const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    std::optional<RationalTrigPhase> result;
    bool compatible = true;
    std::size_t nodes = 0;
    const auto visit = [&](auto&& self, const Expr& value) -> void {
        if (!compatible || ++nodes > 128) { compatible = false; return; }
        if (!value.isCall()) return;
        const auto* definition = builtins.find(value.asCall().head);
        if (!definition) { compatible = false; return; }
        const auto id = definition->id;
        if ((id == BuiltinId::Sin || id == BuiltinId::Cos || id == BuiltinId::Tan
                || id == BuiltinId::Cot || id == BuiltinId::Sec || id == BuiltinId::Csc)
            && value.asCall().arguments.size() == 1
            && containsVariable(value, variable)) {
            const auto& source = value.asCall().arguments[0];
            const auto info = trigArgument(source, builtins, mathematics, angles);
            const auto unit = explicitAngleUnit(source, builtins);
            if (!result) result = RationalTrigPhase{source, info.argument, info.scale, unit};
            else {
                if (info.scale != result->scale) {
                    compatible = false; return;
                }
                if (info.argument != result->raw) {
                    const auto ratio = PrimitiveIdentityProof{builtins}.factor(info.argument, result->raw);
                    if (!ratio || ratio->isZero()) { compatible = false; return; }
                    // 比p/qの分母qで共通位相を細分化する。2xと3xにもxを構成できる。
                    if (ratio->denominator() > BigInt{16}) { compatible = false; return; }
                    if (ratio->denominator() != BigInt{1}) {
                        Expr raw = divide(builtins, mathematics, angles, result->raw,
                            rational(Rational{ratio->denominator()}));
                        Expr phaseSource = raw;
                        if (unit) phaseSource = call(builtins, BuiltinId::UnitApplied, {raw,
                            Expr{std::string{*unit == mathematics::AngleUnit::Degree ? "Deg"
                                : (*unit == mathematics::AngleUnit::Gradian ? "Grad" : "Rad")}}});
                        result = RationalTrigPhase{std::move(phaseSource), std::move(raw), info.scale, unit};
                    }
                }
            }
            return;
        }
        for (const auto& argument : value.asCall().arguments) self(self, argument);
    };
    visit(visit, expression);
    return compatible ? result : std::nullopt;
}

// 半角表示は証明にだけ用いる。短い候補を元の三角函数で返し，
// theta=(2k+1)Pi等で半角座標だけが発散する余分な不定点を持ち込まない。
[[nodiscard]] std::optional<Expr> tryRationalTrigPrimitive(
    const Expr& integrand, const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles, bool forParts = false) {
    const auto phase = rationalTrigPhase(integrand, variable, builtins, mathematics, angles);
    if (!phase) return std::nullopt;
    const Expr rawRate = differentiateExpression(phase->raw, variable, builtins, mathematics, angles);
    const Expr rate = multiply(builtins, mathematics, angles, {phase->scale, rawRate});
    if (containsVariable(rate, variable) || !provablyNonZero(rate, builtins, mathematics))
        return std::nullopt;
    const auto rationalize = [&](const Expr& value) -> std::optional<Expr> {
        std::optional<Expr> raw = phase->raw, scale = phase->scale;
        auto unit = phase->unit;
        bool sawTrig = false;
        auto rewritten = rewriteWeierstrassRational(value, variable, builtins, mathematics,
            angles, raw, scale, unit, sawTrig);
        if (!rewritten) return std::nullopt;
        // 有理係数の場合は次数を抑えてから恒等式を証明する。
        if (auto normalized = normalizeRationalFunction(*rewritten, variable,
                builtins, mathematics, angles)) return normalized;
        return rewritten;
    };
    const auto target = rationalize(integrand);
    if (!target) return std::nullopt;
    const Expr sine = call(builtins, BuiltinId::Sin, {phase->source});
    const Expr cosine = call(builtins, BuiltinId::Cos, {phase->source});
    const Expr tangent = call(builtins, BuiltinId::Tan, {phase->source});
    const Expr cotangent = call(builtins, BuiltinId::Cot, {phase->source});
    const auto scaled = [&](Expr value) { return divide(builtins, mathematics, angles, value, rate); };
    const auto prove = [&](const std::vector<Expr>& candidates) -> std::optional<Expr> {
        std::vector<Expr> derivatives;
        for (const auto& candidate : candidates) {
            evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::IntegrationCandidate);
            auto derivative = rationalize(differentiateExpression(candidate, variable,
                builtins, mathematics, angles));
            if (!derivative) return std::nullopt;
            if (const auto ratio = PrimitiveIdentityProof{builtins}.factor(*target, *derivative))
                return multiply(builtins, mathematics, angles, {rational(*ratio), candidate});
            derivatives.push_back(std::move(*derivative));
        }
        if (candidates.size() < 2) return std::nullopt;
        const auto coefficients = PrimitiveIdentityProof{builtins}.combination(*target, derivatives);
        if (!coefficients) return std::nullopt;
        std::vector<Expr> terms;
        for (std::size_t i = 0; i < candidates.size(); ++i)
            if (!(*coefficients)[i].isZero())
                terms.push_back(multiply(builtins, mathematics, angles,
                    {rational((*coefficients)[i]), candidates[i]}));
        return add(builtins, mathematics, angles, std::move(terms));
    };
    for (const auto& candidate : {tangent, cotangent,
            call(builtins, BuiltinId::Log, {tangent}),
            call(builtins, BuiltinId::Log, {sine}), call(builtins, BuiltinId::Log, {cosine})})
        if (auto result = prove({scaled(candidate)})) return result;
    if (auto result = prove({divide(builtins, mathematics, angles, phase->raw, rawRate),
            scaled(tangent), scaled(cotangent)})) return result;
    for (const auto& function : {sine, cosine}) {
        for (const auto sign : {-1, 1}) {
            Expr denominator = add(builtins, mathematics, angles, {integer(1),
                multiply(builtins, mathematics, angles, {integer(sign), function})});
            // 同じ分母を保つ商は，1+sin(theta)等の正則点でsec-tanより安全である。
            Expr numerator = function == sine ? cosine : sine;
            if (function == sine || forParts)
                if (auto result = prove({scaled(divide(builtins, mathematics, angles,
                        numerator, denominator))})) return result;
            if (auto result = prove({scaled(call(builtins, BuiltinId::Log, {denominator}))}))
                return result;
        }
    }
    for (std::int64_t n = 1; n <= 6; ++n)
        for (const auto& function : {cosine, sine})
            if (auto result = prove({scaled(power(builtins, mathematics, angles,
                    function, integer(-n)))})) return result;
    // 係数を固定せず，入力中の一次三角式のlogとsin/cosの有限線形空間を調べる。
    for (const auto& node : dependentSubexpressions(integrand, variable, builtins)) {
        if (!isHead(node, builtins, BuiltinId::Add) && !isHead(node, builtins, BuiltinId::Subtract))
            continue;
        const auto& arguments = node.asCall().arguments;
        if (arguments.size() != 2) continue;
        const Expr* function = nullptr;
        if (!containsVariable(arguments[0], variable)) function = &arguments[1];
        else if (!containsVariable(arguments[1], variable)) function = &arguments[0];
        if (!function) continue;
        const FactorSplit split = splitConstantFactor(*function, variable, builtins, mathematics, angles);
        if (split.dependent != sine && split.dependent != cosine && split.dependent != tangent)
            continue;
        Expr logarithm = scaled(call(builtins, BuiltinId::Log, {node}));
        if (auto result = prove({logarithm})) return result;
        if (split.dependent == sine || split.dependent == cosine)
            if (auto result = prove({scaled(split.dependent), logarithm})) return result;
    }
    return std::nullopt;
}

// 置換した根号以外に変数が残る場合は，明示した逆写像だけを用いる。
// 根号の積や入れ子の冪を大域的に平坦化しない。
[[nodiscard]] std::optional<Expr> rewriteRationalRoot(
    const Expr& expression, const Expr& root, const expression::Symbol& variable,
    const std::optional<Expr>& inverse,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    if (expression == root) return Expr{variable};
    if (!containsVariable(expression, variable)) return expression;
    if (expression.isSymbol()) return inverse;
    if (!expression.isCall()) return std::nullopt;
    const auto* definition = builtins.find(expression.asCall().head);
    if (!definition) return std::nullopt;
    switch (definition->id) {
    case BuiltinId::Add: case BuiltinId::Subtract: case BuiltinId::Negate:
    case BuiltinId::Multiply: case BuiltinId::Divide: case BuiltinId::Power: break;
    default: return std::nullopt;
    }
    std::vector<Expr> arguments;
    for (const auto& argument : expression.asCall().arguments) {
        auto rewritten = rewriteRationalRoot(argument, root, variable, inverse,
            builtins, mathematics, angles);
        if (!rewritten) return std::nullopt;
        arguments.push_back(std::move(*rewritten));
    }
    return simplify(Expr::rebuildCall(expression.asCall(), std::move(arguments)),
        builtins, mathematics, angles);
}

[[nodiscard]] std::optional<Rational> principalMonomialExponent(
    const Expr& expression, const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins) {
    if (expression.isSymbol() && expression.asSymbol().sameIdentity(variable))
        return Rational{BigInt{1}};
    if (isHead(expression, builtins, BuiltinId::Sqrt)
        && expression.asCall().arguments.size() == 1
        && expression.asCall().arguments[0] == Expr{variable})
        return Rational{BigInt{1}, BigInt{2}};
    if (isHead(expression, builtins, BuiltinId::Power)
        && expression.asCall().arguments.size() == 2
        && expression.asCall().arguments[0] == Expr{variable})
        return expression::exact::realRational(expression.asCall().arguments[1]);
    return std::nullopt;
}

[[nodiscard]] std::optional<Expr> tryBranchPreservingRootSubstitution(
    const Expr& expression, const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles, std::size_t depth) {
    if (!isHead(expression, builtins, BuiltinId::Divide)
        || expression.asCall().arguments.size() != 2) return std::nullopt;
    const auto& arguments = expression.asCall().arguments;
    const FactorSplit numerator = splitConstantFactor(arguments[0], variable,
        builtins, mathematics, angles);
    const auto p = principalMonomialExponent(numerator.dependent, variable, builtins);
    if (!p) return std::nullopt;
    for (const auto& root : dependentSubexpressions(arguments[1], variable, builtins)) {
        if (!isHead(root, builtins, BuiltinId::Power) || root.asCall().arguments.size() != 2)
            continue;
        const auto& powerArguments = root.asCall().arguments;
        const auto m = principalMonomialExponent(powerArguments[0], variable, builtins);
        const auto q = expression::exact::realRational(powerArguments[1]);
        if (!m || !m->isInteger() || *m <= Rational{BigInt{1}}
            || !q || *q <= Rational{BigInt{0}} || q->isInteger()) continue;
        const Rational alpha = *m * *q;
        const Rational k = (*p + Rational{BigInt{1}}) / alpha;
        if (!k.isInteger() || k <= Rational{BigInt{0}} || k > Rational{BigInt{8}}) continue;
        auto denominator = rewriteRationalRoot(arguments[1], root, variable, std::nullopt,
            builtins, mathematics, angles);
        if (!denominator) continue;
        const auto form = toRationalFunctionForm(*denominator, variable, builtins);
        if (!form) continue;
        Expr transformed = divide(builtins, mathematics, angles,
            power(builtins, mathematics, angles, Expr{variable}, rational(k - Rational{BigInt{1}})),
            *denominator);
        if (auto normalized = normalizeRationalFunction(transformed, variable,
                builtins, mathematics, angles)) transformed = *normalized;
        Expr primitive = integrateCore(transformed, variable, builtins, mathematics, angles, depth + 1);
        if (containsHead(primitive, builtins, BuiltinId::SymbolicIntegral)) continue;
        // u=(x^m)^q, u'=alpha*u/x。
        // C=x*x^p/u^k は p+1=alpha*k により，各許容枝で局所定数となる。
        // x^p dx=(C/alpha)u^(k-1)du は元のprincipal Powerを保った恒等式である。
        const bool extendZero = *p >= Rational{BigInt{0}}
            && !form->numerator.coefficient(0).isZero()
            && !form->denominator.coefficient(0).isZero();
        if (extendZero) {
            const Expr atZero = simplify(substituteSymbol(primitive, variable, integer(0)),
                builtins, mathematics, angles);
            primitive = subtract(builtins, mathematics, angles, primitive, atZero);
        }
        Expr coefficient = divide(builtins, mathematics, angles,
            multiply(builtins, mathematics, angles, {Expr{variable}, numerator.dependent}),
            power(builtins, mathematics, angles, root, rational(k)));
        Expr result = multiply(builtins, mathematics, angles, {
            divide(builtins, mathematics, angles, numerator.constant, rational(alpha)),
            coefficient, substituteSymbol(primitive, variable, root)});
        if (extendZero)
            result = detail::makeCases(builtins, {
                detail::makeCaseBranch(builtins, integer(0),
                    call(builtins, BuiltinId::Equal, {Expr{variable}, integer(0)})),
                detail::makeCaseBranch(builtins, std::move(result))});
        return result;
    }
    return std::nullopt;
}

[[nodiscard]] std::optional<Expr> tryAffineCbrtSubstitution(
    const Expr& expression, const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles, std::size_t depth) {
    if (!containsHead(expression, builtins, BuiltinId::Cbrt)) return std::nullopt;
    for (const auto& root : dependentSubexpressions(expression, variable, builtins)) {
        if (!isHead(root, builtins, BuiltinId::Cbrt) || root.asCall().arguments.size() != 1)
            continue;
        const Expr& radicand = root.asCall().arguments[0];
        const auto polynomial = toExpressionPolynomial(radicand, variable, builtins,
            mathematics, angles, PolynomialConversionOptions{1, 8});
        if (!polynomial || polynomial->degree() != 1) continue;
        const Expr slope = polynomial->coefficient(1), offset = polynomial->coefficient(0);
        if (!provablyNonZero(slope, builtins, mathematics)) continue;
        Expr inverse = divide(builtins, mathematics, angles,
            subtract(builtins, mathematics, angles,
                power(builtins, mathematics, angles, Expr{variable}, integer(3)), offset), slope);
        auto rewritten = rewriteRationalRoot(expression, root, variable, inverse,
            builtins, mathematics, angles);
        if (!rewritten) continue;
        Expr transformed = multiply(builtins, mathematics, angles, {*rewritten,
            divide(builtins, mathematics, angles,
                multiply(builtins, mathematics, angles, {integer(3),
                    power(builtins, mathematics, angles, Expr{variable}, integer(2))}), slope)});
        const auto normalized = normalizeRationalFunction(transformed, variable,
            builtins, mathematics, angles);
        if (!normalized) continue;
        const Expr primitive = integrateCore(*normalized, variable, builtins, mathematics, angles, depth + 1);
        if (!containsHead(primitive, builtins, BuiltinId::SymbolicIntegral))
            // cbrt(q)^3=q は実負軸を含めて成立する。元の被積分函数は変更しない。
            return simplify(substituteSymbol(primitive, variable, root), builtins, mathematics, angles);
    }
    return std::nullopt;
}

// 同一一次式のprincipalな有理冪を，共通分母Lとt=base^(1/L)で有理化する。
// (x^m)^qや実三乗根はここで平坦化せず，既存の枝を保持する経路へ残す。
[[nodiscard]] std::optional<Expr> tryCommonRationalPowerSubstitution(
    const Expr& expression, const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles, std::size_t depth) {
    std::optional<Expr> base;
    BigInt commonDenominator{1};
    bool compatible = true;
    const auto scan = [&](auto&& self, const Expr& value) -> void {
        evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::EvaluationStep);
        if (!compatible || !containsVariable(value, variable)) return;
        if (value == Expr{variable}) return;
        if (!value.isCall()) { compatible = false; return; }
        const auto* definition = builtins.find(value.asCall().head);
        if (!definition) { compatible = false; return; }
        const auto& arguments = value.asCall().arguments;
        std::optional<Rational> exponent;
        if (definition->id == BuiltinId::Sqrt && arguments.size() == 1)
            exponent = Rational{BigInt{1}, BigInt{2}};
        else if (definition->id == BuiltinId::Power && arguments.size() == 2)
            exponent = expression::exact::realRational(arguments[1]);
        if (exponent && !exponent->isInteger()) {
            const auto affine = toRationalPolynomial(arguments[0], variable, builtins, {1, 8});
            if (!affine || affine->degree() != 1 || affine->coefficient(1).isZero()
                || (base && *base != arguments[0])) { compatible = false; return; }
            base = arguments[0];
            commonDenominator = numeric::lcm(commonDenominator, exponent->denominator());
            if (commonDenominator > BigInt{32}) compatible = false;
            return;
        }
        if (definition->id != BuiltinId::Add && definition->id != BuiltinId::Subtract
            && definition->id != BuiltinId::Negate && definition->id != BuiltinId::Multiply
            && definition->id != BuiltinId::Divide
            && !(definition->id == BuiltinId::Power && exponent && exponent->isInteger())) {
            compatible = false; return;
        }
        for (const Expr& argument : arguments) self(self, argument);
    };
    scan(scan, expression);
    // L=2は既存の平方根経路へ任せ，同じ候補を繰り返さない。
    if (!compatible || !base || commonDenominator <= BigInt{2}) return std::nullopt;
    const auto affine = toRationalPolynomial(*base, variable, builtins, {1, 8});
    if (!affine) return std::nullopt;
    const Expr t{variable};
    const Expr tToL = power(builtins, mathematics, angles, t, rational(Rational{commonDenominator}));
    const Expr inverse = divide(builtins, mathematics, angles,
        subtract(builtins, mathematics, angles, tToL, rational(affine->coefficient(0))),
        rational(affine->coefficient(1)));
    const auto rewrite = [&](auto&& self, const Expr& value) -> std::optional<Expr> {
        evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::EvaluationStep);
        if (!containsVariable(value, variable)) return value;
        if (value == *base) return tToL;
        if (value == Expr{variable}) return inverse;
        if (!value.isCall()) return std::nullopt;
        const auto* definition = builtins.find(value.asCall().head);
        const auto& arguments = value.asCall().arguments;
        if (!definition) return std::nullopt;
        std::optional<Rational> exponent;
        if (definition->id == BuiltinId::Sqrt && arguments.size() == 1)
            exponent = Rational{BigInt{1}, BigInt{2}};
        else if (definition->id == BuiltinId::Power && arguments.size() == 2)
            exponent = expression::exact::realRational(arguments[1]);
        if (exponent && arguments[0] == *base) {
            const Rational scaled = *exponent * Rational{commonDenominator};
            if (!scaled.isInteger() || scaled.numerator().abs() > BigInt{32}) return std::nullopt;
            return power(builtins, mathematics, angles, t, rational(scaled));
        }
        std::vector<Expr> rewritten;
        for (const Expr& argument : arguments) {
            auto part = self(self, argument);
            if (!part) return std::nullopt;
            rewritten.push_back(std::move(*part));
        }
        return simplify(Expr::rebuildCall(value.asCall(), std::move(rewritten)), builtins, mathematics, angles);
    };
    const auto rewritten = rewrite(rewrite, expression);
    if (!rewritten) return std::nullopt;
    evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::IntegrationCandidate);
    Expr transformed = multiply(builtins, mathematics, angles, {*rewritten,
        rational(Rational{commonDenominator} / affine->coefficient(1)),
        power(builtins, mathematics, angles, t, rational(Rational{commonDenominator - BigInt{1}}))});
    const auto normalized = normalizeRationalFunction(transformed, variable, builtins, mathematics, angles);
    if (!normalized) return std::nullopt;
    Expr primitive = integrateCore(*normalized, variable, builtins, mathematics, angles, depth + 1);
    if (containsHead(primitive, builtins, BuiltinId::SymbolicIntegral)) return std::nullopt;
    const Expr root = power(builtins, mathematics, angles, *base,
        rational(Rational{BigInt{1}, commonDenominator}));
    return simplify(substituteSymbol(primitive, variable, root), builtins, mathematics, angles);
}

[[nodiscard]] std::optional<Expr> tryTangentSubstitution(
    const Expr& expression, const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles, std::size_t depth) {
    const auto phase = rationalTrigPhase(expression, variable, builtins, mathematics, angles);
    if (!phase) return std::nullopt;
    const bool cotangent = containsHead(expression, builtins, BuiltinId::Cot)
        && !containsHead(expression, builtins, BuiltinId::Tan);
    const auto coordinateHead = cotangent ? BuiltinId::Cot : BuiltinId::Tan;
    const Expr t{variable};
    const Expr onePlusSquare = add(builtins, mathematics, angles,
        {integer(1), power(builtins, mathematics, angles, t, integer(2))});
    const auto samePhase = [&](const Expr& source) {
        const auto info = trigArgument(source, builtins, mathematics, angles);
        return info.argument == phase->raw && info.scale == phase->scale;
    };
    const auto rewrite = [&](auto&& self, const Expr& value) -> std::optional<Expr> {
        evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::EvaluationStep);
        if (!containsVariable(value, variable)) return value;
        if (!value.isCall()) return std::nullopt;
        const auto* definition = builtins.find(value.asCall().head);
        if (!definition) return std::nullopt;
        const auto& arguments = value.asCall().arguments;
        if ((definition->id == BuiltinId::Tan || definition->id == BuiltinId::Cot)
            && arguments.size() == 1 && samePhase(arguments[0]))
            return definition->id == coordinateHead ? t
                : divide(builtins, mathematics, angles, integer(1), t);
        if (definition->id == BuiltinId::Power && arguments.size() == 2
            && arguments[0].isCall() && arguments[0].asCall().arguments.size() == 1) {
            const auto exponent = expression::exact::realRational(arguments[1]);
            const auto* trig = builtins.find(arguments[0].asCall().head);
            if (exponent && exponent->isInteger() && (exponent->numerator() % BigInt{2}).isZero()
                && trig && samePhase(arguments[0].asCall().arguments[0])) {
                std::optional<Expr> square;
                switch (trig->id) {
                case BuiltinId::Sin: square = divide(builtins, mathematics, angles,
                    cotangent ? integer(1) : power(builtins, mathematics, angles, t, integer(2)), onePlusSquare); break;
                case BuiltinId::Cos: square = divide(builtins, mathematics, angles,
                    cotangent ? power(builtins, mathematics, angles, t, integer(2)) : integer(1), onePlusSquare); break;
                case BuiltinId::Sec: square = cotangent ? divide(builtins, mathematics, angles, onePlusSquare,
                    power(builtins, mathematics, angles, t, integer(2))) : onePlusSquare; break;
                case BuiltinId::Csc: square = cotangent ? onePlusSquare : divide(builtins, mathematics, angles,
                    onePlusSquare, power(builtins, mathematics, angles, t, integer(2))); break;
                default: break;
                }
                if (square) return power(builtins, mathematics, angles, *square,
                    rational(*exponent / Rational{BigInt{2}}));
            }
        }
        if (definition->id != BuiltinId::Add && definition->id != BuiltinId::Subtract
            && definition->id != BuiltinId::Negate && definition->id != BuiltinId::Multiply
            && definition->id != BuiltinId::Divide && definition->id != BuiltinId::Power)
            return std::nullopt;
        if (definition->id == BuiltinId::Power && (arguments.size() != 2
            || !expression::exact::realRational(arguments[1])
            || !expression::exact::realRational(arguments[1])->isInteger())) return std::nullopt;
        std::vector<Expr> rewritten;
        for (const Expr& argument : arguments) {
            auto part = self(self, argument);
            if (!part) return std::nullopt;
            rewritten.push_back(std::move(*part));
        }
        return simplify(Expr::rebuildCall(value.asCall(), std::move(rewritten)), builtins, mathematics, angles);
    };
    const auto rewritten = rewrite(rewrite, expression);
    if (!rewritten) return std::nullopt;
    Expr rate = multiply(builtins, mathematics, angles, {phase->scale,
        differentiateExpression(phase->raw, variable, builtins, mathematics, angles)});
    if (containsVariable(rate, variable) || !provablyNonZero(rate, builtins, mathematics)) return std::nullopt;
    const auto normalized = normalizeRationalFunction(divide(builtins, mathematics, angles,
        cotangent ? negate(builtins, mathematics, angles, *rewritten) : *rewritten, onePlusSquare),
        variable, builtins, mathematics, angles);
    if (!normalized) return std::nullopt;
    evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::IntegrationCandidate);
    Expr primitive = integrateCore(*normalized, variable, builtins, mathematics, angles, depth + 1);
    if (containsHead(primitive, builtins, BuiltinId::SymbolicIntegral)) return std::nullopt;
    // atan(tan(theta))は区間を跨ぐと飛ぶ。同じ局所導函数を持つ位相を選び，
    // 元のtanの極を消した大域的な定義域拡張は主張しない。
    const auto unwrap = [&](auto&& self, const Expr& value) -> Expr {
        evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::EvaluationStep);
        if (isHead(value, builtins, BuiltinId::Atan) && value.asCall().arguments.size() == 1
            && value.asCall().arguments[0] == t)
            return multiply(builtins, mathematics, angles,
                {integer(cotangent ? -1 : 1), inverseAngleScale(builtins, mathematics, angles), phase->scale, phase->raw});
        if (value == t) return call(builtins, coordinateHead, {phase->source});
        if (!value.isCall()) return value;
        std::vector<Expr> arguments;
        for (const Expr& argument : value.asCall().arguments) arguments.push_back(self(self, argument));
        return Expr::rebuildCall(value.asCall(), std::move(arguments));
    };
    primitive = unwrap(unwrap, primitive);
    return divide(builtins, mathematics, angles, primitive, rate);
}

[[nodiscard]] std::optional<Expr> tryTrigPolynomialParts(
    const Expr& expression, const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles, std::size_t depth) {
    Expr polynomialPart = integer(1), trigPart = integer(1);
    if (isHead(expression, builtins, BuiltinId::Divide)
        && expression.asCall().arguments.size() == 2) {
        polynomialPart = expression.asCall().arguments[0];
        trigPart = divide(builtins, mathematics, angles, integer(1), expression.asCall().arguments[1]);
    } else if (isHead(expression, builtins, BuiltinId::Multiply)) {
        std::vector<Expr> polynomialFactors, trigFactors;
        for (const auto& factor : expression.asCall().arguments) {
            if (toExpressionPolynomial(factor, variable, builtins, mathematics, angles,
                    PolynomialConversionOptions{1, 16})) polynomialFactors.push_back(factor);
            else trigFactors.push_back(factor);
        }
        polynomialPart = multiply(builtins, mathematics, angles, std::move(polynomialFactors));
        trigPart = multiply(builtins, mathematics, angles, std::move(trigFactors));
    } else return std::nullopt;
    const auto polynomial = toExpressionPolynomial(polynomialPart, variable, builtins,
        mathematics, angles, PolynomialConversionOptions{1, 16});
    if (!polynomial || polynomial->degree() != 1
        || !rationalTrigPhase(trigPart, variable, builtins, mathematics, angles)) return std::nullopt;
    auto primitive = tryRationalTrigPrimitive(trigPart, variable, builtins, mathematics, angles, true);
    if (!primitive) return std::nullopt;
    const Expr remainder = integrateCore(multiply(builtins, mathematics, angles,
        {polynomial->coefficient(1), *primitive}), variable, builtins, mathematics, angles, depth + 1);
    if (containsHead(remainder, builtins, BuiltinId::SymbolicIntegral)) return std::nullopt;
    return subtract(builtins, mathematics, angles,
        multiply(builtins, mathematics, angles, {polynomialPart, *primitive}), remainder);
}

[[nodiscard]] std::optional<Expr> tryDistributeTrigQuotient(
    const Expr& expression, const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles, std::size_t depth) {
    if (!isHead(expression, builtins, BuiltinId::Divide)
        || expression.asCall().arguments.size() != 2) return std::nullopt;
    const auto& arguments = expression.asCall().arguments;
    if ((!isHead(arguments[0], builtins, BuiltinId::Add)
            && !isHead(arguments[0], builtins, BuiltinId::Subtract))
        || arguments[0].asCall().arguments.size() > 8
        || !rationalTrigPhase(arguments[1], variable, builtins, mathematics, angles))
        return std::nullopt;
    std::vector<Expr> primitives;
    for (const auto& term : arguments[0].asCall().arguments) {
        std::vector<Expr> factors = isHead(arguments[1], builtins, BuiltinId::Multiply)
            ? arguments[1].asCall().arguments : std::vector<Expr>{arguments[1]};
        Expr numerator = term;
        const auto found = std::find(factors.begin(), factors.end(), term);
        if (found != factors.end()) {
            // 線形性を適用した積分候補だけで同一因子を消す。大域Simplifierは変更しない。
            numerator = integer(1); factors.erase(found);
        }
        Expr primitive = integrateCore(divide(builtins, mathematics, angles, numerator,
            multiply(builtins, mathematics, angles, std::move(factors))),
            variable, builtins, mathematics, angles, depth + 1);
        if (containsHead(primitive, builtins, BuiltinId::SymbolicIntegral)) return std::nullopt;
        primitives.push_back(std::move(primitive));
    }
    return simplify(Expr::rebuildCall(arguments[0].asCall(), std::move(primitives)),
        builtins, mathematics, angles);
}

[[nodiscard]] std::optional<Expr> tryWeierstrassSubstitution(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    std::size_t depth) {
    const auto phase = rationalTrigPhase(expression, variable, builtins, mathematics, angles);
    if (!phase) return std::nullopt;
    std::optional<Expr> rawArgument = phase->raw;
    std::optional<Expr> angleScale = phase->scale;
    std::optional<mathematics::AngleUnit> explicitUnit = phase->unit;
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
    // 角度尺度(Pi/180等)を有理函数の係数体へ混入させず，置換の外へ出す。
    Expr measure = divide(builtins, mathematics, angles, integer(2),
        multiply(builtins, mathematics, angles, {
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
    return divide(builtins, mathematics, angles,
        substituteSymbol(primitive, variable, tangent), thetaDerivative);
}

// u=sin(theta)^2 / cos(theta)^2の有理式へ写す。u以外の変数依存が残れば不採用とする。
[[nodiscard]] std::optional<Expr> rewriteTrigSquareRational(
    const Expr& expression,
    const Expr& square,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins) {
    if (expression == square)
        return Expr{variable};
    if (!containsVariable(expression, variable))
        return expression;
    if (!expression.isCall())
        return std::nullopt;

    const auto* definition = builtins.find(expression.asCall().head);
    if (!definition)
        return std::nullopt;
    const auto& arguments = expression.asCall().arguments;
    if (definition->id == BuiltinId::Power && arguments.size() == 2
        && arguments[0] == square.asCall().arguments[0]) {
        const auto exponent = expression::exact::realRational(arguments[1]);
        if (exponent && exponent->isInteger()
            && (exponent->numerator() % BigInt{2}).isZero()) {
            return call(builtins, BuiltinId::Power, {
                Expr{variable}, rational(*exponent / Rational{BigInt{2}})});
        }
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
    std::vector<Expr> rewritten;
    rewritten.reserve(arguments.size());
    for (const Expr& argument : arguments) {
        auto value = rewriteTrigSquareRational(argument, square, variable, builtins);
        if (!value)
            return std::nullopt;
        rewritten.push_back(std::move(*value));
    }
    return Expr::rebuildCall(expression.asCall(), std::move(rewritten));
}

[[nodiscard]] std::optional<Expr> tryTrigSquareSubstitution(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    std::size_t depth) {
    std::vector<Expr> factors;
    if (isHead(expression, builtins, BuiltinId::Multiply))
        factors = expression.asCall().arguments;
    else if (isHead(expression, builtins, BuiltinId::Divide)
        && expression.asCall().arguments.size() == 2) {
        const auto& arguments = expression.asCall().arguments;
        if (isHead(arguments[0], builtins, BuiltinId::Multiply))
            factors = arguments[0].asCall().arguments;
        else
            factors.push_back(arguments[0]);
        factors.push_back(call(builtins, BuiltinId::Divide, {integer(1), arguments[1]}));
    }
    else
        return std::nullopt;
    if (std::none_of(factors.begin(), factors.end(), [&](const Expr& factor) {
            return isHead(factor, builtins, BuiltinId::Sin);
        }))
        return std::nullopt;

    // 定積分にも使うため，実変数上で実数となる位相に限定する。
    // 複素位相ではcos(theta)^2の軌跡がLogのcutを跨ぎ，端点差だけでは枝を追えない。
    mathematics::AssumptionSet realPath;
    realPath.add(mathematics::elementOf(Expr{variable}, mathematics::NumericDomain::Real));
    const mathematics::KnowledgeContext realKnowledge{builtins, mathematics, realPath};
    for (const Expr& square : dependentSubexpressions(expression, variable, builtins)) {
        if (!isHead(square, builtins, BuiltinId::Power)
            || square.asCall().arguments.size() != 2
            || expression::exact::realRational(square.asCall().arguments[1])
                != std::optional{Rational{BigInt{2}}})
            continue;
        const Expr& base = square.asCall().arguments[0];
        const bool sine = isHead(base, builtins, BuiltinId::Sin);
        if ((!sine && !isHead(base, builtins, BuiltinId::Cos))
            || base.asCall().arguments.size() != 1)
            continue;
        const Expr& source = base.asCall().arguments[0];
        const TrigArgument info = trigArgument(source, builtins, mathematics, angles);
        if (!realKnowledge.facts(info.argument).isProvablyReal())
            continue;
        Expr rawDerivative = differentiateExpression(
            info.argument, variable, builtins, mathematics, angles);
        if (containsVariable(rawDerivative, variable))
            continue;
        Expr rate = multiply(builtins, mathematics, angles, {info.scale, rawDerivative});
        if (!provablyNonZero(rate, builtins, mathematics))
            continue;
        const Expr multiplier = simplify(call(builtins, BuiltinId::Sin, {
            mathematics::scaledTrigArgumentForFrequency(source, 2, builtins)}),
            builtins, mathematics, angles);
        const auto found = std::find(factors.begin(), factors.end(), multiplier);
        if (found == factors.end())
            continue;

        std::vector<Expr> remaining;
        for (auto factor = factors.begin(); factor != factors.end(); ++factor)
            if (factor != found)
                remaining.push_back(*factor);
        auto rewritten = rewriteTrigSquareRational(
            multiply(builtins, mathematics, angles, std::move(remaining)),
            square, variable, builtins);
        if (!rewritten || !toRationalFunctionForm(*rewritten, variable, builtins))
            continue;
        Expr primitive = integrateCore(
            *rewritten, variable, builtins, mathematics, angles, depth + 1);
        if (containsHead(primitive, builtins, BuiltinId::SymbolicIntegral))
            continue;
        // d(sin(theta)^2)=theta' sin(2theta)，cosの平方では符号が反転する。
        if (!sine)
            rate = negate(builtins, mathematics, angles, std::move(rate));
        return divide(builtins, mathematics, angles,
            simplify(substituteSymbol(primitive, variable, square),
                builtins, mathematics, angles), std::move(rate));
    }
    return std::nullopt;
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

// Q'+a Q=Pを係数比較で解く。再帰探索をせず，各段で多項式次数が下がる。
[[nodiscard]] RationalPolynomial exponentialPolynomialPrimitive(
    const RationalPolynomial& polynomial, const Rational& rate) {
    std::vector<Rational> coefficients(polynomial.degree() + 1, Rational{BigInt{0}});
    for (std::size_t index = coefficients.size(); index-- > 0;) {
        const Rational derivative = index < polynomial.degree()
            ? Rational{BigInt::fromUnsigned(index + 1)} * coefficients[index + 1]
            : Rational{BigInt{0}};
        coefficients[index] = (polynomial.coefficient(index) - derivative) / rate;
    }
    return RationalPolynomial{std::move(coefficients)};
}

// P(x) Exp(a x+b) Log(c x+d)。Logの主値を合成・分解せず，元の枝を保持する。
[[nodiscard]] std::optional<Expr> tryExponentialLogProduct(
    const Expr& expression, const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    if (!isHead(expression, builtins, BuiltinId::Multiply)) return std::nullopt;
    const Expr* exponential = nullptr;
    const Expr* logarithm = nullptr;
    std::vector<Expr> factors;
    for (const auto& factor : expression.asCall().arguments) {
        if (isHead(factor, builtins, BuiltinId::Exp) && factor.asCall().arguments.size() == 1) {
            if (exponential) return std::nullopt;
            exponential = &factor;
        }
        else if (isHead(factor, builtins, BuiltinId::Log) && factor.asCall().arguments.size() == 1) {
            if (logarithm) return std::nullopt;
            logarithm = &factor;
        }
        else factors.push_back(factor);
    }
    if (!exponential || !logarithm) return std::nullopt;
    const auto exponent = toRationalPolynomial(exponential->asCall().arguments[0], variable, builtins, {1, 8});
    const auto logArgument = toRationalPolynomial(logarithm->asCall().arguments[0], variable, builtins, {1, 8});
    const auto polynomial = toRationalPolynomial(
        multiply(builtins, mathematics, angles, std::move(factors)), variable, builtins, {64, 256});
    if (!exponent || exponent->degree() != 1 || !logArgument || logArgument->degree() != 1 || !polynomial)
        return std::nullopt;
    evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::IntegrationCandidate, polynomial->degree() + 1);
    const Rational a = exponent->coefficient(1);
    const Rational root = -logArgument->coefficient(0) / logArgument->coefficient(1);
    const auto q = exponentialPolynomialPrimitive(*polynomial, a);
    // Q/(x-root)=T+Q(root)/(x-root)をsynthetic divisionで厳密に構成する。
    std::vector<Rational> quotient(q.degree(), Rational{BigInt{0}});
    Rational remainder = q.coefficient(q.degree());
    for (std::size_t index = q.degree(); index > 0; --index) {
        quotient[index - 1] = remainder;
        remainder = q.coefficient(index - 1) + root * remainder;
    }
    const auto t = exponentialPolynomialPrimitive(RationalPolynomial{std::move(quotient)}, a);
    Expr polynomialPart = subtract(builtins, mathematics, angles,
        multiply(builtins, mathematics, angles, {polynomialToExpandedExpr(q, variable, builtins), *logarithm}),
        polynomialToExpandedExpr(t, variable, builtins));
    Expr result = multiply(builtins, mathematics, angles, {*exponential, std::move(polynomialPart)});
    if (!remainder.isZero()) {
        Expr eiArgument = multiply(builtins, mathematics, angles, {
            rational(a), subtract(builtins, mathematics, angles, Expr{variable}, rational(root))});
        Expr eiTerm = multiply(builtins, mathematics, angles, {
            rational(remainder), call(builtins, BuiltinId::Exp, {rational(evaluatePolynomial(*exponent, root))}),
            call(builtins, BuiltinId::ExponentialIntegralEi, {std::move(eiArgument)})});
        result = subtract(builtins, mathematics, angles, std::move(result), std::move(eiTerm));
    }
    return result;
}

// P Exp(a x^2+b x+c)=D(Q Exp(...))+r Exp(...)。残る定数momentだけをerfで積分する。
[[nodiscard]] std::optional<Expr> tryGaussianMoments(
    const Expr& expression, const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    const Expr* exponential = nullptr;
    std::vector<Expr> factors;
    if (isHead(expression, builtins, BuiltinId::Exp)) exponential = &expression;
    else if (isHead(expression, builtins, BuiltinId::Multiply)) {
        for (const auto& factor : expression.asCall().arguments) {
            if (isHead(factor, builtins, BuiltinId::Exp)) {
                if (exponential) return std::nullopt;
                exponential = &factor;
            }
            else factors.push_back(factor);
        }
    }
    if (!exponential || exponential->asCall().arguments.size() != 1) return std::nullopt;
    const auto exponent = toRationalPolynomial(exponential->asCall().arguments[0], variable, builtins, {2, 16});
    const auto polynomial = toRationalPolynomial(
        multiply(builtins, mathematics, angles, std::move(factors)), variable, builtins, {256, 1024});
    if (!exponent || exponent->degree() != 2 || !polynomial) return std::nullopt;
    if (polynomial->degree() == 0 && exponent->coefficient(0).isZero() && exponent->coefficient(1).isZero())
        return std::nullopt; // 純Exp(a x^2)の従来のpreferred formを維持する。
    evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::IntegrationCandidate, polynomial->degree() + 1);
    const Rational a = exponent->coefficient(2), b = exponent->coefficient(1);
    std::vector<Rational> q(polynomial->degree(), Rational{BigInt{0}});
    const auto coefficient = [&](std::size_t index) { return index < q.size() ? q[index] : Rational{BigInt{0}}; };
    for (std::size_t index = polynomial->degree(); index > 0; --index)
        q[index - 1] = (polynomial->coefficient(index) - b * coefficient(index)
            - Rational{BigInt::fromUnsigned(index + 1)} * coefficient(index + 1)) / (Rational{BigInt{2}} * a);
    const Rational remainder = polynomial->coefficient(0) - b * coefficient(0) - coefficient(1);
    Expr result = multiply(builtins, mathematics, angles, {
        *exponential, polynomialToExpandedExpr(RationalPolynomial{std::move(q)}, variable, builtins)});
    if (!remainder.isZero()) {
        // a>0の場合もsqrt(-a)を使う。同じentireなerfの式がerfiに相当する。
        Expr root = call(builtins, BuiltinId::Sqrt, {rational(-a)});
        Expr centered = add(builtins, mathematics, angles, {Expr{variable}, rational(b / (Rational{BigInt{2}} * a))});
        Expr base = divide(builtins, mathematics, angles,
            multiply(builtins, mathematics, angles, {
                rational(remainder), call(builtins, BuiltinId::Exp, {
                    rational(exponent->coefficient(0) - b * b / (Rational{BigInt{4}} * a))}),
                call(builtins, BuiltinId::Sqrt, {pi(mathematics)}),
                call(builtins, BuiltinId::Erf, {
                    multiply(builtins, mathematics, angles, {root, std::move(centered)})})}),
            multiply(builtins, mathematics, angles, {integer(2), root}));
        result = add(builtins, mathematics, angles, {std::move(result), std::move(base)});
    }
    return result;
}

// 小さいexact係数式だけをNumberへ戻す。近似値，記号，特殊函数は
// この経路へ入れず，元の係数体・定義域を保った記号的な漸化式を使う。
[[nodiscard]] std::optional<Number> exactMixedCoefficient(
    const Expr& expression, const evaluation::BuiltinRegistry& builtins) {
    std::size_t nodes = 0;
    const auto evaluate = [&](auto&& self, const Expr& value, std::size_t depth) -> std::optional<Number> {
        if (++nodes > 256 || depth > 24) return std::nullopt;
        if (value.isNumber()) return value.asNumber();
        if (!value.isCall()) return std::nullopt;
        const auto* definition = builtins.find(value.asCall().head);
        if (!definition) return std::nullopt;
        const auto& args = value.asCall().arguments;
        if (definition->id == BuiltinId::Add || definition->id == BuiltinId::Multiply) {
            Number result{BigInt{definition->id == BuiltinId::Add ? 0 : 1}};
            for (const auto& child : args) {
                const auto term = self(self, child, depth + 1); if (!term) return std::nullopt;
                if (definition->id == BuiltinId::Add) result += *term; else result *= *term;
            }
            return result;
        }
        if (definition->id == BuiltinId::Negate && args.size() == 1) {
            const auto term = self(self, args[0], depth + 1);
            return term ? std::optional<Number>{-*term} : std::nullopt;
        }
        if (args.size() != 2) return std::nullopt;
        if (definition->id == BuiltinId::Power) {
            const auto exponent = expression::exact::realRational(args[1]);
            if (!exponent || exponent->denominator() != BigInt{1}) return std::nullopt;
            const auto order = numeric::tryToUint64(exponent->numerator().abs());
            const auto base = self(self, args[0], depth + 1);
            if (!order || *order > 64 || !base || (exponent->numerator().isNegative() && base->isZero()))
                return std::nullopt;
            Number result = numeric::integerPower(*base, *order);
            return exponent->numerator().isNegative() ? Number{BigInt{1}} / result : result;
        }
        if (definition->id != BuiltinId::Subtract && definition->id != BuiltinId::Divide)
            return std::nullopt;
        const auto left = self(self, args[0], depth + 1), right = self(self, args[1], depth + 1);
        if (!left || !right || (definition->id == BuiltinId::Divide && right->isZero())) return std::nullopt;
        return definition->id == BuiltinId::Subtract ? *left - *right : *left / *right;
    };
    return evaluate(evaluate, expression, 0);
}

[[nodiscard]] ExpressionPolynomial exponentialPolynomialWithConstantRate(
    const ExpressionPolynomial& polynomial, const Expr& rate,
    const evaluation::BuiltinRegistry& builtins, const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    std::vector<Expr> q(polynomial.degree() + 1, integer(0));
    if (const auto numericRate = exactMixedCoefficient(rate, builtins); numericRate && !numericRate->isZero()) {
        std::vector<Number> coefficients;
        for (const auto& coefficient : polynomial.coefficients()) {
            const auto value = exactMixedCoefficient(coefficient, builtins);
            if (!value) break;
            coefficients.push_back(*value);
        }
        if (coefficients.size() == q.size()) {
            for (std::size_t j = q.size(); j-- > 0;) {
                evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::EvaluationStep);
                const Number derivative = j + 1 < q.size()
                    ? Number{BigInt::fromUnsigned(j + 1)} * q[j + 1].asNumber() : Number{BigInt{0}};
                q[j] = Expr{(coefficients[j] - derivative) / *numericRate};
            }
            return ExpressionPolynomial{std::move(q)};
        }
    }
    for (std::size_t j = q.size(); j-- > 0;) {
        const Expr derivative = j + 1 < q.size() ? multiply(builtins, mathematics, angles,
            {integer(BigInt::fromUnsigned(j + 1)), q[j + 1]}) : integer(0);
        q[j] = divide(builtins, mathematics, angles,
            subtract(builtins, mathematics, angles, polynomial.coefficient(j), derivative), rate);
    }
    return ExpressionPolynomial{std::move(q)};
}

// 複素定数係数も含む P Exp(phi) と P Exp(phi) Log(L) の局所原始函数。
// phiは一次/二次，Log(L)付きの場合は一次まで。Ei/erfの既存意味を使う。
[[nodiscard]] std::optional<Expr> mixedExponentialPolynomialPrimitive(
    const ExpressionPolynomial& polynomial, const ExpressionPolynomial& exponent, const Expr* logarithm,
    const expression::Symbol& variable, const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics, const mathematics::AngleSemantics& angles, std::size_t depth) {
    const auto collected = [&](const ExpressionPolynomial& p) {
        return expressionPolynomialToCollectedExpr(p, variable, builtins, mathematics, angles);
    };
    const auto sum = [&](std::vector<Expr> v) { return add(builtins, mathematics, angles, std::move(v)); };
    const auto product = [&](std::vector<Expr> v) { return multiply(builtins, mathematics, angles, std::move(v)); };
    const auto quotient = [&](Expr n, Expr d) { return divide(builtins, mathematics, angles, std::move(n), std::move(d)); };
    const auto difference = [&](Expr l, Expr r) { return subtract(builtins, mathematics, angles, std::move(l), std::move(r)); };
    const Expr exponential = call(builtins, BuiltinId::Exp, {collected(exponent)});
    if (exponent.degree() <= 1) {
        Expr rate = exponent.coefficient(1);
        if (const auto exact = exactMixedCoefficient(rate, builtins)) rate = Expr{*exact};
        if (isZero(rate)) {
            Expr input = collected(polynomial);
            if (logarithm) input = product({input, *logarithm});
            Expr primitive = integrateCore(input, variable, builtins, mathematics, angles, depth + 1);
            if (containsHead(primitive, builtins, BuiltinId::SymbolicIntegral)) return std::nullopt;
            return product({exponential, std::move(primitive)});
        }
        if (!provablyNonZero(rate, builtins, mathematics)) return std::nullopt;
        const auto q = exponentialPolynomialWithConstantRate(polynomial, rate, builtins, mathematics, angles);
        if (!logarithm) return product({exponential, collected(q)});
        const auto affine = toRationalPolynomial(logarithm->asCall().arguments[0], variable, builtins, {1, 8});
        if (!affine || affine->degree() != 1) return std::nullopt;
        const Rational root = -affine->coefficient(0) / affine->coefficient(1);
        std::vector<Expr> divided(q.degree(), integer(0));
        Expr remainder = q.coefficient(q.degree());
        for (std::size_t j = q.degree(); j > 0; --j) {
            divided[j - 1] = remainder;
            remainder = sum({q.coefficient(j - 1), product({rational(root), remainder})});
        }
        const auto t = exponentialPolynomialWithConstantRate(ExpressionPolynomial{std::move(divided)},
            rate, builtins, mathematics, angles);
        Expr result = product({exponential, difference(product({collected(q), *logarithm}), collected(t))});
        if (!isZero(remainder)) {
            const Expr atRoot = sum({exponent.coefficient(0), product({rate, rational(root)})});
            const Expr eiArgument = product({rate, difference(Expr{variable}, rational(root))});
            result = difference(result, product({remainder, call(builtins, BuiltinId::Exp, {atRoot}),
                call(builtins, BuiltinId::ExponentialIntegralEi, {eiArgument})}));
        }
        return result;
    }
    if (exponent.degree() != 2 || logarithm) return std::nullopt;
    const Expr a = exponent.coefficient(2), b = exponent.coefficient(1);
    if (!provablyNonZero(a, builtins, mathematics)) return std::nullopt;
    std::vector<Expr> q(polynomial.degree(), integer(0));
    const auto coefficient = [&](std::size_t j) { return j < q.size() ? q[j] : integer(0); };
    for (std::size_t j = polynomial.degree(); j > 0; --j)
        q[j - 1] = quotient(difference(polynomial.coefficient(j), sum({product({b, coefficient(j)}),
            product({integer(BigInt::fromUnsigned(j + 1)), coefficient(j + 1)})})), product({integer(2), a}));
    const Expr remainder = difference(polynomial.coefficient(0), sum({product({b, coefficient(0)}), coefficient(1)}));
    Expr result = product({exponential, collected(ExpressionPolynomial{std::move(q)})});
    if (!isZero(remainder)) {
        const Expr root = call(builtins, BuiltinId::Sqrt, {negate(builtins, mathematics, angles, a)});
        const Expr centered = sum({Expr{variable}, quotient(b, product({integer(2), a}))});
        const Expr constant = difference(exponent.coefficient(0), quotient(
            power(builtins, mathematics, angles, b, integer(2)), product({integer(4), a})));
        result = sum({result, quotient(product({remainder, call(builtins, BuiltinId::Exp, {constant}),
            call(builtins, BuiltinId::Sqrt, {pi(mathematics)}),
            call(builtins, BuiltinId::Erf, {product({root, centered})})}), product({integer(2), root}))});
    }
    return result;
}

[[nodiscard]] std::optional<Expr> tryMixedExponentialLogTrig(
    const Expr& expression, const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins, const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles, std::size_t depth) {
    if (depth >= maximumIntegrationDepth || !isHead(expression, builtins, BuiltinId::Multiply)) return std::nullopt;
    const Expr* exponential = nullptr;
    const Expr* logarithm = nullptr;
    const Expr* trig = nullptr;
    std::vector<Expr> factors;
    for (const auto& factor : expression.asCall().arguments) {
        if (isHead(factor, builtins, BuiltinId::Exp) && factor.asCall().arguments.size() == 1) {
            if (exponential) return std::nullopt;
            exponential = &factor;
        }
        else if (isHead(factor, builtins, BuiltinId::Log) && factor.asCall().arguments.size() == 1) {
            if (logarithm) return std::nullopt;
            logarithm = &factor;
        }
        else if ((isHead(factor, builtins, BuiltinId::Sin) || isHead(factor, builtins, BuiltinId::Cos))
            && factor.asCall().arguments.size() == 1) {
            if (trig) return std::nullopt;
            trig = &factor;
        }
        else factors.push_back(factor);
    }
    if (!trig || (!exponential && !logarithm)) return std::nullopt;
    const auto p = toExpressionPolynomial(multiply(builtins, mathematics, angles, std::move(factors)),
        variable, builtins, mathematics, angles, {32, 128});
    const auto phi = toExpressionPolynomial(exponential ? exponential->asCall().arguments[0] : integer(0),
        variable, builtins, mathematics, angles, {2, 16});
    const auto info = trigArgument(trig->asCall().arguments[0], builtins, mathematics, angles);
    const Expr theta = multiply(builtins, mathematics, angles, {info.scale, info.argument});
    const auto phase = toExpressionPolynomial(theta, variable, builtins, mathematics, angles, {1, 16});
    if (!p || !phi || !phase || phase->degree() != 1) return std::nullopt;
    if (logarithm) {
        const auto l = toRationalPolynomial(logarithm->asCall().arguments[0], variable, builtins, {1, 8});
        if (!l || l->degree() != 1 || phi->degree() > 1) return std::nullopt;
    }
    if (!logarithm && phi->degree() <= 1) {
        const Expr denominator = add(builtins, mathematics, angles, {
            power(builtins, mathematics, angles, phi->coefficient(1), integer(2)),
            power(builtins, mathematics, angles, phase->coefficient(1), integer(2))});
        if (!isZero(denominator)) return std::nullopt; // 非共鳴一次式は既存の実sin/cos表示を優先する。
    }
    evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::IntegrationCandidate, 2*(p->degree() + 1));
    const Expr imaginary{Number::complex(numeric::RealNumber{BigInt{0}}, numeric::RealNumber{BigInt{1}})};
    std::vector<Expr> terms;
    for (const std::int64_t sign : {1, -1}) {
        const Expr combined = add(builtins, mathematics, angles, {expressionPolynomialToCollectedExpr(*phi,
            variable, builtins, mathematics, angles), multiply(builtins, mathematics, angles, {integer(sign), imaginary, theta})});
        const auto exponent = toExpressionPolynomial(combined, variable, builtins, mathematics, angles, {2, 32});
        if (!exponent) return std::nullopt;
        auto primitive = mixedExponentialPolynomialPrimitive(*p, *exponent, logarithm,
            variable, builtins, mathematics, angles, depth);
        if (!primitive) return std::nullopt;
        const Expr coefficient = isHead(*trig, builtins, BuiltinId::Cos) ? rational(Rational{BigInt{1}, BigInt{2}})
            : divide(builtins, mathematics, angles, integer(sign), multiply(builtins, mathematics, angles, {integer(2), imaginary}));
        terms.push_back(multiply(builtins, mathematics, angles, {coefficient, std::move(*primitive)}));
    }
    return add(builtins, mathematics, angles, std::move(terms));
}

// P Exp(u) sin(theta)/cos(theta)の循環型を，二つの多項式の係数比較で解く。
[[nodiscard]] std::optional<Expr> tryPolynomialExponentialTrig(
    const Expr& expression, const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    if (!isHead(expression, builtins, BuiltinId::Multiply)) return std::nullopt;
    const Expr* exponential = nullptr;
    const Expr* trig = nullptr;
    std::vector<Expr> factors;
    for (const auto& factor : expression.asCall().arguments) {
        if (isHead(factor, builtins, BuiltinId::Exp) && factor.asCall().arguments.size() == 1) {
            if (exponential) return std::nullopt;
            exponential = &factor;
        }
        else if ((isHead(factor, builtins, BuiltinId::Sin) || isHead(factor, builtins, BuiltinId::Cos))
            && factor.asCall().arguments.size() == 1) {
            if (trig) return std::nullopt;
            trig = &factor;
        }
        else factors.push_back(factor);
    }
    if (!exponential || !trig || factors.empty()) return std::nullopt;
    const auto p = toExpressionPolynomial(multiply(builtins, mathematics, angles, std::move(factors)),
        variable, builtins, mathematics, angles, {64, 256});
    if (!p || p->degree() == 0) return std::nullopt;
    Expr a = differentiateExpression(exponential->asCall().arguments[0], variable, builtins, mathematics, angles);
    const auto info = trigArgument(trig->asCall().arguments[0], builtins, mathematics, angles);
    Expr b = multiply(builtins, mathematics, angles, {
        info.scale, differentiateExpression(info.argument, variable, builtins, mathematics, angles)});
    if (containsVariable(a, variable) || containsVariable(b, variable)) return std::nullopt;
    Expr denominator = add(builtins, mathematics, angles, {
        power(builtins, mathematics, angles, a, integer(2)), power(builtins, mathematics, angles, b, integer(2))});
    if (!provablyNonZero(denominator, builtins, mathematics)) return std::nullopt;
    evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::IntegrationCandidate, p->degree() + 1);
    std::vector<Expr> sine(p->degree() + 2, integer(0)), cosine(p->degree() + 2, integer(0));
    const bool sineSource = isHead(*trig, builtins, BuiltinId::Sin);
    for (std::size_t index = p->degree() + 1; index-- > 0;) {
        Expr s = subtract(builtins, mathematics, angles, sineSource ? p->coefficient(index) : integer(0),
            multiply(builtins, mathematics, angles, {integer(static_cast<std::int64_t>(index + 1)), sine[index + 1]}));
        Expr c = subtract(builtins, mathematics, angles, sineSource ? integer(0) : p->coefficient(index),
            multiply(builtins, mathematics, angles, {integer(static_cast<std::int64_t>(index + 1)), cosine[index + 1]}));
        sine[index] = divide(builtins, mathematics, angles, add(builtins, mathematics, angles, {
            multiply(builtins, mathematics, angles, {a, s}), multiply(builtins, mathematics, angles, {b, c})}), denominator);
        cosine[index] = divide(builtins, mathematics, angles, subtract(builtins, mathematics, angles,
            multiply(builtins, mathematics, angles, {a, c}), multiply(builtins, mathematics, angles, {b, s})), denominator);
    }
    const auto assemble = [&](const std::vector<Expr>& coefficients, BuiltinId id) {
        std::vector<Expr> terms;
        for (std::size_t i = 0; i <= p->degree(); ++i)
            if (!isZero(coefficients[i])) terms.push_back(multiply(builtins, mathematics, angles, {
                coefficients[i], i == 0 ? integer(1)
                    : power(builtins, mathematics, angles, Expr{variable}, integer(static_cast<std::int64_t>(i)))}));
        return multiply(builtins, mathematics, angles, {
            add(builtins, mathematics, angles, std::move(terms)), call(builtins, id, {trig->asCall().arguments[0]})});
    };
    return multiply(builtins, mathematics, angles, {*exponential, add(builtins, mathematics, angles, {
        assemble(sine, BuiltinId::Sin), assemble(cosine, BuiltinId::Cos)})});
}

[[nodiscard]] std::optional<Expr> tryMixedTrigPolynomialProduct(
    const Expr& expression, const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles, std::size_t depth) {
    if (depth >= maximumIntegrationDepth || !isHead(expression, builtins, BuiltinId::Multiply))
        return std::nullopt;
    std::vector<Expr> trigFactors, otherFactors;
    for (const auto& factor : expression.asCall().arguments) {
        const Expr* base = &factor;
        if (isHead(factor, builtins, BuiltinId::Power) && factor.asCall().arguments.size() == 2)
            base = &factor.asCall().arguments[0];
        if ((isHead(*base, builtins, BuiltinId::Sin) || isHead(*base, builtins, BuiltinId::Cos))
            && base->asCall().arguments.size() == 1) {
            const auto info = trigArgument(base->asCall().arguments[0], builtins, mathematics, angles);
            if (!toExpressionPolynomial(info.argument, variable, builtins, mathematics, angles, {1, 16}))
                return std::nullopt;
            // 明示・既定単位をRadへ揃えてから位相を加減する。
            Expr normalized = call(builtins, isHead(*base, builtins, BuiltinId::Sin) ? BuiltinId::Sin : BuiltinId::Cos,
                {call(builtins, BuiltinId::UnitApplied, {
                    multiply(builtins, mathematics, angles, {info.scale, info.argument}), Expr{std::string{"Rad"}}})});
            trigFactors.push_back(base == &factor ? std::move(normalized)
                : call(builtins, BuiltinId::Power, {std::move(normalized), factor.asCall().arguments[1]}));
        }
        else otherFactors.push_back(factor);
    }
    if (trigFactors.size() < 2) return std::nullopt;
    auto reduced = mathematics::reduceMixedTrigProduct(
        call(builtins, BuiltinId::Multiply, std::move(trigFactors)), builtins, 64, 256);
    if (!reduced) return std::nullopt;
    evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::IntegrationCandidate,
        reduced->asCall().arguments.size());
    Expr remainder = multiply(builtins, mathematics, angles, std::move(otherFactors));
    const auto collectPhases = [&](auto&& self, const Expr& value) -> Expr {
        if (!value.isCall()) return value;
        if ((isHead(value, builtins, BuiltinId::Sin) || isHead(value, builtins, BuiltinId::Cos))
            && value.asCall().arguments.size() == 1) {
            const Expr& argument = value.asCall().arguments[0];
            const bool unit = isHead(argument, builtins, BuiltinId::UnitApplied);
            const Expr& raw = unit ? argument.asCall().arguments[0] : argument;
            const auto affine = toExpressionPolynomial(raw, variable, builtins, mathematics, angles, {1, 32});
            if (affine) {
                Expr phase = expressionPolynomialToCollectedExpr(*affine, variable, builtins, mathematics, angles);
                if (unit) phase = call(builtins, BuiltinId::UnitApplied, {std::move(phase), argument.asCall().arguments[1]});
                return call(builtins, isHead(value, builtins, BuiltinId::Sin) ? BuiltinId::Sin : BuiltinId::Cos,
                    {std::move(phase)});
            }
        }
        std::vector<Expr> arguments;
        for (const auto& argument : value.asCall().arguments) arguments.push_back(self(self, argument));
        return Expr::rebuildCall(value.asCall(), std::move(arguments));
    };
    std::vector<Expr> primitives;
    for (const auto& term : reduced->asCall().arguments) {
        auto primitive = integrateCore(multiply(builtins, mathematics, angles, {collectPhases(collectPhases, term), remainder}),
            variable, builtins, mathematics, angles, depth + 1);
        if (containsHead(primitive, builtins, BuiltinId::SymbolicIntegral)) return std::nullopt;
        primitives.push_back(std::move(primitive));
    }
    return add(builtins, mathematics, angles, std::move(primitives));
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
    std::size_t depth = 0, const Expr* constantRoot = nullptr) {
    if (++nodes > 512 || depth > 24) return std::nullopt;
    if (constantRoot && expression == *constantRoot)
        return risch::QuadraticDifferentialElement{{}, rischConstantFunction(Rational{BigInt{1}})};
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
    const auto parse = [&](const Expr& value) { return parseQuadraticElement(value, radicand, field, variable, builtins, nodes, depth + 1, constantRoot); };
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

// Euler置換の定数体Q(s), s^2=k。変数を含む分母は共役ノルムへ移さない。
class EulerConstantRationalIntegrator final {
    struct Scalar { Rational real, radical; };
    using Polynomial = std::vector<Scalar>;
    struct Fraction { Polynomial numerator, denominator; };
    struct Factor { Polynomial polynomial; std::size_t multiplicity; };
public:
    EulerConstantRationalIntegrator(Rational k, Expr atom, Expr root, const expression::Symbol& variable,
        const evaluation::BuiltinRegistry& builtins, const mathematics::MathRegistry& mathematics,
        const mathematics::AngleSemantics& angles)
        : k_(std::move(k)), atom_(std::move(atom)), root_(std::move(root)), variable_(variable),
          builtins_(builtins), mathematics_(mathematics), angles_(angles) {}

    [[nodiscard]] std::optional<Expr> integrate(const Expr& expression) {
        auto input = parse(expression, 0);
        if (!input || !valid_ || input->denominator.size() > 17) return std::nullopt;
        auto [whole, remainder] = divide(input->numerator, input->denominator);
        std::vector<Expr> terms;
        for (std::size_t j = 0; j < whole.size(); ++j) if (!zero(whole[j]))
            terms.push_back(product({scalar(scale(whole[j], Rational{BigInt{1}, BigInt::fromUnsigned(j + 1)})),
                power(builtins_,mathematics_,angles_,Expr{variable_},integer(BigInt::fromUnsigned(j + 1)))}));
        if (remainder.empty()) return sum(std::move(terms));
        auto remaining = input->denominator;
        std::vector<Factor> factors;
        for (auto candidate : candidates_) {
            if (candidate.size() < 2 || candidate.size() > 3) continue;
            candidate = monic(std::move(candidate));
            if (std::any_of(factors.begin(),factors.end(),[&](const Factor& f) { return equal(f.polynomial,candidate); })) continue;
            std::size_t count = 0;
            while (remaining.size() >= candidate.size()) {
                auto [q,r] = divide(remaining,candidate);
                if (!r.empty()) break;
                remaining = std::move(q); ++count;
            }
            if (count) factors.push_back({std::move(candidate),count});
        }
        if (remaining.size() > 3) return std::nullopt;
        if (remaining.size() > 1) factors.push_back({monic(remaining),1});
        if (!valid_) return std::nullopt;
        const std::size_t size = input->denominator.size() - 1;
        struct Column { std::size_t factor, exponent, power; };
        std::vector<Column> columns;
        std::vector<std::vector<Scalar>> matrix(size,std::vector<Scalar>(size + 1));
        for (std::size_t i = 0; i < factors.size(); ++i) {
            Polynomial denominator{one()};
            for (std::size_t p = 1; p <= factors[i].multiplicity; ++p) {
                denominator = multiply(denominator,factors[i].polynomial);
                const auto [basis, rest] = divide(input->denominator,denominator);
                if (!rest.empty()) return std::nullopt;
                for (std::size_t j = 0; j + 1 < factors[i].polynomial.size(); ++j) {
                    if (columns.size() == size) return std::nullopt;
                    for (std::size_t row = j; row < size; ++row)
                        matrix[row][columns.size()] = coefficient(basis,row-j);
                    columns.push_back({i,j,p});
                }
            }
        }
        if (columns.size() != size) return std::nullopt;
        for (std::size_t row = 0; row < size; ++row) matrix[row][size] = coefficient(remainder,row);
        for (std::size_t col = 0; col < size; ++col) {
            std::size_t pivot = col;
            while (pivot < size && zero(matrix[pivot][col])) ++pivot;
            if (pivot == size) return std::nullopt;
            std::swap(matrix[pivot],matrix[col]);
            const auto inverse = invert(matrix[col][col]);
            for (std::size_t j = col; j <= size; ++j) matrix[col][j] = times(matrix[col][j],inverse);
            for (std::size_t row = 0; row < size; ++row) if (row != col && !zero(matrix[row][col])) {
                const auto factor = matrix[row][col];
                for (std::size_t j = col; j <= size; ++j)
                    matrix[row][j] = minus(matrix[row][j],times(factor,matrix[col][j]));
            }
            if (!valid_) return std::nullopt;
        }
        // 行列の解からpartial fractionの恒等式をexactに再構成して照合する。
        Polynomial verified;
        for (std::size_t col = 0; col < size; ++col) {
            const auto& descriptor = columns[col];
            Polynomial denominator{one()};
            for (std::size_t p = 0; p < descriptor.power; ++p)
                denominator = multiply(denominator,factors[descriptor.factor].polynomial);
            auto basis = divide(input->denominator,denominator).first;
            basis.insert(basis.begin(),descriptor.exponent,Scalar{});
            verified = add(verified,scaled(basis,matrix[col][size]));
        }
        if (!valid_ || !equal(verified,remainder)) return std::nullopt;
        for (std::size_t col = 0; col < size; ++col) {
            if (zero(matrix[col][size])) continue;
            const auto& descriptor = columns[col];
            auto primitive = partialPrimitive(factors[descriptor.factor].polynomial,descriptor.exponent,descriptor.power);
            if (!primitive) return std::nullopt;
            terms.push_back(product({scalar(matrix[col][size]),std::move(*primitive)}));
        }
        return valid_ ? std::optional<Expr>{sum(std::move(terms))} : std::nullopt;
    }
private:
    static bool zero(const Scalar& a) { return a.real.isZero() && a.radical.isZero(); }
    static Scalar one() { return {Rational{BigInt{1}}, {}}; }
    static Scalar coefficient(const Polynomial& p,std::size_t i) { return i < p.size() ? p[i] : Scalar{}; }
    static void trim(Polynomial& p) { while (!p.empty() && zero(p.back())) p.pop_back(); }
    static bool equal(const Polynomial& a,const Polynomial& b) {
        if (a.size()!=b.size()) return false;
        for (std::size_t i=0;i<a.size();++i) if (a[i].real!=b[i].real || a[i].radical!=b[i].radical) return false;
        return true;
    }
    Scalar checked(Scalar a) {
        for (const Rational& r : {a.real,a.radical})
            if (r.numerator().bitLength()>8192 || r.denominator().bitLength()>8192) valid_=false;
        return a;
    }
    std::optional<int> realSign(const Scalar& a) const {
        const auto sign=[](const Rational& r) {return r.isZero()?0:r.numerator().isNegative()?-1:1;};
        if(a.radical.isZero()) return sign(a.real);
        if(!(k_>Rational{BigInt{0}})) return std::nullopt;
        if(a.real.isZero() || sign(a.real)==sign(a.radical)) return sign(a.radical);
        return a.real*a.real>k_*a.radical*a.radical ? sign(a.real):sign(a.radical);
    }
    Scalar plus(const Scalar& a,const Scalar& b) { return checked({a.real+b.real,a.radical+b.radical}); }
    Scalar minus(const Scalar& a,const Scalar& b) { return checked({a.real-b.real,a.radical-b.radical}); }
    Scalar times(const Scalar& a,const Scalar& b) {
        return checked({a.real*b.real+k_*a.radical*b.radical,a.real*b.radical+a.radical*b.real});
    }
    Scalar scale(const Scalar& a,const Rational& b) { return checked({a.real*b,a.radical*b}); }
    Scalar invert(const Scalar& a) {
        const Rational norm=a.real*a.real-k_*a.radical*a.radical;
        if (norm.isZero()) { valid_=false; return {}; }
        return checked({a.real/norm,-a.radical/norm});
    }
    Polynomial add(Polynomial a,const Polynomial& b) {
        a.resize(std::max(a.size(),b.size()));
        for (std::size_t j=0;j<b.size();++j) a[j]=plus(a[j],b[j]);
        trim(a);return a;
    }
    Polynomial scaled(Polynomial a,const Scalar& c) {
        for (auto& v:a) v=times(v,c);
        trim(a);return a;
    }
    Polynomial multiply(const Polynomial& a,const Polynomial& b) {
        if (a.empty() || b.empty()) return {};
        if (a.size()+b.size()>34) { valid_=false;return {}; }
        Polynomial p(a.size()+b.size()-1);
        for (std::size_t i=0;i<a.size();++i) for (std::size_t j=0;j<b.size();++j) p[i+j]=plus(p[i+j],times(a[i],b[j]));
        trim(p);return p;
    }
    std::pair<Polynomial,Polynomial> divide(Polynomial a,const Polynomial& b) {
        trim(a);
        if (b.empty()) { valid_=false;return {}; }
        Polynomial q(a.size()>=b.size()?a.size()-b.size()+1:0);
        const auto inverse=invert(b.back());
        while (valid_ && !a.empty() && a.size()>=b.size()) {
            const std::size_t shift=a.size()-b.size();const auto factor=times(a.back(),inverse);q[shift]=factor;
            for (std::size_t j=0;j<b.size();++j) a[shift+j]=minus(a[shift+j],times(factor,b[j]));
            trim(a);
        }
        trim(q);return {std::move(q),std::move(a)};
    }
    Polynomial monic(Polynomial p) { return p.empty()?p:scaled(p,invert(p.back())); }
    std::optional<Fraction> normalize(Fraction f) {
        if (!valid_ || f.denominator.empty()) return std::nullopt;
        if (f.numerator.empty()) return Fraction{{},{one()}};
        Polynomial a=f.numerator,b=f.denominator;
        while (valid_ && !b.empty()) { auto r=divide(a,b).second;a=std::move(b);b=std::move(r); }
        if (!valid_) return std::nullopt;
        const auto gcd=monic(std::move(a));
        f.numerator=divide(f.numerator,gcd).first;f.denominator=divide(f.denominator,gcd).first;
        const auto inverse=invert(f.denominator.back());
        f.numerator=scaled(std::move(f.numerator),inverse);f.denominator=scaled(std::move(f.denominator),inverse);
        return valid_?std::optional<Fraction>{std::move(f)}:std::nullopt;
    }
    std::optional<Fraction> parse(const Expr& e,std::size_t depth) {
        if (++nodes_>512 || depth>24 || !valid_) return std::nullopt;
        if (e==atom_) return Fraction{{Scalar{{},Rational{BigInt{1}}}},{one()}};
        if (const auto r=expression::exact::realRational(e)) {
            Polynomial p{{*r,{}}};trim(p);return Fraction{std::move(p),{one()}};
        }
        if (e.isSymbol() && e.asSymbol().sameIdentity(variable_)) return Fraction{{Scalar{},one()},{one()}};
        if (!e.isCall()) return std::nullopt;
        const auto& args=e.asCall().arguments;
        if (isHead(e,builtins_,BuiltinId::Negate) && args.size()==1) {
            auto v=parse(args[0],depth+1);if(v) v->numerator=scaled(std::move(v->numerator),Scalar{Rational{BigInt{-1}},{}});return v;
        }
        if (isHead(e,builtins_,BuiltinId::Power) && args.size()==2) {
            const auto n=expression::exact::realRational(args[1]);
            if (!n || !n->isInteger() || n->numerator().abs()>BigInt{16}) return std::nullopt;
            auto v=parse(args[0],depth+1);if(!v) return std::nullopt;
            if (n->numerator().isNegative()) { candidates_.push_back(v->numerator);std::swap(v->numerator,v->denominator); }
            Fraction result{{one()},{one()}};
            const auto magnitude=*numeric::tryToUint64(n->numerator().abs());
            for(std::uint64_t j=0;j<magnitude;++j) {
                auto next=normalize({multiply(result.numerator,v->numerator),multiply(result.denominator,v->denominator)});
                if(!next) return std::nullopt;
                result=std::move(*next);
            }
            return result;
        }
        const bool plusHead=isHead(e,builtins_,BuiltinId::Add), productHead=isHead(e,builtins_,BuiltinId::Multiply);
        const bool subtractHead=isHead(e,builtins_,BuiltinId::Subtract), divideHead=isHead(e,builtins_,BuiltinId::Divide);
        if (!plusHead && !productHead && !subtractHead && !divideHead) return std::nullopt;
        if ((subtractHead || divideHead) && args.size()!=2) return std::nullopt;
        Fraction result{productHead?Polynomial{one()}:Polynomial{},{one()}};
        for(std::size_t i=0;i<args.size();++i) {
            auto v=parse(args[i],depth+1);if(!v) return std::nullopt;
            if ((subtractHead || divideHead) && i==0) { result=std::move(*v);continue; }
            if (divideHead) { candidates_.push_back(v->numerator);std::swap(v->numerator,v->denominator); }
            Fraction next;
            if (productHead || divideHead) next={multiply(result.numerator,v->numerator),multiply(result.denominator,v->denominator)};
            else {
                auto rhs=multiply(v->numerator,result.denominator);
                if(subtractHead) rhs=scaled(std::move(rhs),Scalar{Rational{BigInt{-1}},{}});
                next={add(multiply(result.numerator,v->denominator),rhs),multiply(result.denominator,v->denominator)};
            }
            auto normalized=normalize(std::move(next));if(!normalized) return std::nullopt;result=std::move(*normalized);
        }
        return result;
    }
    Expr product(std::vector<Expr> v) const { return mmcal::symbolic::multiply(builtins_,mathematics_,angles_,std::move(v)); }
    Expr sum(std::vector<Expr> v) const { return mmcal::symbolic::add(builtins_,mathematics_,angles_,std::move(v)); }
    Expr quotient(Expr a,Expr b) const { return mmcal::symbolic::divide(builtins_,mathematics_,angles_,std::move(a),std::move(b)); }
    Expr scalar(const Scalar& s) const { return sum({rational(s.real),product({rational(s.radical),root_})}); }
    Expr polynomial(const Polynomial& p) const {
        std::vector<Expr> c;for(const auto& v:p)c.push_back(scalar(v));
        return expressionPolynomialToCollectedExpr(ExpressionPolynomial{std::move(c)},variable_,builtins_,mathematics_,angles_);
    }
    std::optional<Expr> partialPrimitive(const Polynomial& f,std::size_t exponent,std::size_t p) {
        const Expr value=polynomial(f);
        const auto pow=[&](Expr base,std::int64_t n) {return power(builtins_,mathematics_,angles_,std::move(base),integer(n));};
        if(f.size()==2) return p==1 ? quotient(call(builtins_,BuiltinId::Log,{value}),scalar(f[1]))
            : quotient(pow(value,1-static_cast<std::int64_t>(p)),product({scalar(f[1]),integer(1-static_cast<std::int64_t>(p))}));
        if(f.size()!=3 || exponent>1 || p>8) return std::nullopt;
        const Scalar delta=minus(f[0],times(times(f[1],f[1]),invert(scale(f[2],Rational{BigInt{4}}))));
        const Scalar discriminant=minus(times(f[1],f[1]),scale(times(f[2],f[0]),Rational{BigInt{4}}));
        const Expr linear=sum({product({scalar(scale(f[2],Rational{BigInt{2}})),Expr{variable_}}),scalar(f[1])});
        Expr inversePrimitive=integer(0);
        if(zero(discriminant)) inversePrimitive=quotient(integer(-2),linear);
        else if(const auto negativeDiscriminantSign=realSign(discriminant);negativeDiscriminantSign && *negativeDiscriminantSign<0) {
            const Expr root=call(builtins_,BuiltinId::Sqrt,{scalar(scale(discriminant,Rational{BigInt{-1}}))});
            inversePrimitive=quotient(product({integer(2),radiansPerInverseAngleUnit(builtins_,mathematics_,angles_),
                call(builtins_,BuiltinId::Atan,{quotient(linear,root)})}),root);
        }
        else if(const auto positiveDiscriminantSign=realSign(discriminant);positiveDiscriminantSign && *positiveDiscriminantSign>0) {
            const Expr root=call(builtins_,BuiltinId::Sqrt,{scalar(discriminant)});
            inversePrimitive=quotient(product({integer(-2),call(builtins_,BuiltinId::Atanh,{quotient(linear,root)})}),root);
        }
        else {
            const Expr root=call(builtins_,BuiltinId::Sqrt,{scalar(discriminant)});
            inversePrimitive=quotient(call(builtins_,BuiltinId::Log,{quotient(
                subtract(builtins_,mathematics_,angles_,linear,root),sum({linear,root}))}),root);
        }
        const Expr centered=sum({Expr{variable_},scalar(times(f[1],invert(scale(f[2],Rational{BigInt{2}}))))});
        for(std::size_t j=2;j<=p;++j) {
            if(zero(delta)) inversePrimitive=quotient(pow(centered,1-2*static_cast<std::int64_t>(j)),
                product({pow(scalar(f[2]),static_cast<std::int64_t>(j)),integer(1-2*static_cast<std::int64_t>(j))}));
            else inversePrimitive=quotient(sum({quotient(centered,pow(value,static_cast<std::int64_t>(j-1))),
                    product({integer(2*static_cast<std::int64_t>(j)-3),inversePrimitive})}),
                product({scalar(delta),integer(2*static_cast<std::int64_t>(j-1))}));
        }
        if(exponent==0) return inversePrimitive;
        const Expr derivativePrimitive=p==1 ? call(builtins_,BuiltinId::Log,{value})
            : quotient(pow(value,1-static_cast<std::int64_t>(p)),integer(1-static_cast<std::int64_t>(p)));
        return quotient(subtract(builtins_,mathematics_,angles_,derivativePrimitive,product({scalar(f[1]),inversePrimitive})),
            scalar(scale(f[2],Rational{BigInt{2}})));
    }
    Rational k_;Expr atom_,root_;const expression::Symbol& variable_;
    const evaluation::BuiltinRegistry& builtins_;const mathematics::MathRegistry& mathematics_;
    const mathematics::AngleSemantics& angles_;bool valid_=true;std::size_t nodes_=0;
    std::vector<Polynomial> candidates_;
};

// 二次定数体のEuler primitiveの区間接続は，有限の有理座標とは別の証明を要する。
// 未実装の接続を，原始函数が得られたことだけで評価済みへ昇格させない。
[[nodiscard]] bool requiresEulerConstantField(const Expr& source, const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins) {
    if (isHead(source,builtins,BuiltinId::Sqrt)) return false;
    if (isHead(source,builtins,BuiltinId::Divide) && source.asCall().arguments.size()==2
        && !containsVariable(source.asCall().arguments[0],variable)
        && isHead(source.asCall().arguments[1],builtins,BuiltinId::Sqrt)) return false;
    const auto rationalSquare=[](const Rational& r) {
        return r>Rational{BigInt{0}} && numeric::isPerfectSquare(r.numerator()) && numeric::isPerfectSquare(r.denominator());
    };
    const auto visit=[&](auto&& self,const Expr& value)->bool {
        if(!value.isCall()) return false;
        const auto& args=value.asCall().arguments;
        const auto e=isHead(value,builtins,BuiltinId::Power) && args.size()==2
            ? expression::exact::realRational(args[1]):std::nullopt;
        if ((isHead(value,builtins,BuiltinId::Sqrt) && args.size()==1) || (e && e->denominator()==BigInt{2})) {
            const auto q=toRationalPolynomial(args[0],variable,builtins,{2,32});
            if(q && q->degree()==2) {
                const Rational a=q->coefficient(2),b=q->coefficient(1),c=q->coefficient(0);
                const Rational d=b*b-Rational{BigInt{4}}*a*c;
                if(!d.isZero() && !rationalSquare(a) && !rationalSquare(c) && !rationalSquare(d)) return true;
            }
        }
        return std::any_of(args.begin(),args.end(),[&](const Expr& child){return self(self,child);});
    };
    return visit(visit,source);
}

// y^2=a x^2+b x+c の三つのEuler座標を，主値のyを保って構成する。
// 座標の定数sqrt(k)はQ(sqrt(k))(t)でexactに有理化し，既存Q(t)積分へ渡す。
[[nodiscard]] std::optional<Expr> tryEulerQuadraticSubstitution(
    const Expr& expression, const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins, const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles, std::size_t depth) {
    if (depth >= maximumIntegrationDepth) return std::nullopt;
    std::optional<RationalPolynomial> quadratic;
    std::optional<Expr> radicand;
    bool compatible = true;
    std::size_t nodes = 0;
    const auto collect = [&](auto&& self, const Expr& value) -> void {
        if (!compatible || ++nodes > 256) { compatible = false; return; }
        if (!containsVariable(value, variable)) {
            if (!expression::exact::realRational(value)) compatible = false;
            return;
        }
        if (value.isSymbol()) return;
        if (!value.isCall()) { compatible = false; return; }
        const auto& args = value.asCall().arguments;
        const bool root = isHead(value, builtins, BuiltinId::Sqrt) && args.size() == 1;
        const auto exponent = isHead(value, builtins, BuiltinId::Power) && args.size() == 2
            ? expression::exact::realRational(args[1]) : std::nullopt;
        if (root || (exponent && exponent->denominator() == BigInt{2})) {
            const auto q = toRationalPolynomial(args[0], variable, builtins, {2, 32});
            if (!q || q->degree() != 2 || (quadratic && q->coefficients() != quadratic->coefficients())
                || (exponent && exponent->numerator().abs() > BigInt{32})) { compatible = false; return; }
            if (!quadratic) { quadratic = *q; radicand = args[0]; }
            return;
        }
        if (isHead(value, builtins, BuiltinId::Power)) {
            if (!exponent || !exponent->isInteger() || exponent->numerator().abs() > BigInt{16}) {
                compatible = false; return;
            }
            self(self, args[0]); return;
        }
        if (!isHead(value, builtins, BuiltinId::Add) && !isHead(value, builtins, BuiltinId::Subtract)
            && !isHead(value, builtins, BuiltinId::Negate) && !isHead(value, builtins, BuiltinId::Multiply)
            && !isHead(value, builtins, BuiltinId::Divide)) { compatible = false; return; }
        for (const auto& arg : args) self(self, arg);
    };
    collect(collect, expression);
    if (!compatible || !quadratic || !radicand) return std::nullopt;
    const Rational a = quadratic->coefficient(2), b = quadratic->coefficient(1), c = quadratic->coefficient(0);
    const Rational discriminant = b*b - Rational{BigInt{4}}*a*c;
    if (discriminant.isZero()) return std::nullopt; // 可約な二直線は別の枝判定を要する。
    enum class Chart { Leading, Constant, Root };
    const auto rationalSquare = [](const Rational& value) {
        return value > Rational{BigInt{0}} && numeric::isPerfectSquare(value.numerator())
            && numeric::isPerfectSquare(value.denominator());
    };
    // 有理定数だけで済む座標を優先し，共役ノルムが作る見掛けの極を減らす。
    const Chart chart = rationalSquare(a) ? Chart::Leading : rationalSquare(c) ? Chart::Constant
        : rationalSquare(discriminant) ? Chart::Root : a > Rational{BigInt{0}} ? Chart::Leading
        : c > Rational{BigInt{0}} ? Chart::Constant
        : discriminant > Rational{BigInt{0}} ? Chart::Root : Chart::Leading;
    const Rational k = chart == Chart::Leading ? a : chart == Chart::Constant ? c : discriminant;
    symbols::SymbolTable temporarySymbols;
    const Expr constantAtom{temporarySymbols.intern("$EulerConstant")};
    const bool rationalConstant = k > Rational{BigInt{0}}
        && numeric::isPerfectSquare(k.numerator()) && numeric::isPerfectSquare(k.denominator());
    const Expr s = rationalConstant ? rational(Rational{numeric::integerSqrt(k.numerator()).root,
        numeric::integerSqrt(k.denominator()).root}) : constantAtom;
    const Expr sqrtK = call(builtins, BuiltinId::Sqrt, {rational(k)});
    const Expr t{variable}, y = call(builtins, BuiltinId::Sqrt, {*radicand});
    const auto sum = [&](std::vector<Expr> v) { return add(builtins, mathematics, angles, std::move(v)); };
    const auto product = [&](std::vector<Expr> v) { return multiply(builtins, mathematics, angles, std::move(v)); };
    const auto quotient = [&](Expr n, Expr d) { return divide(builtins, mathematics, angles, std::move(n), std::move(d)); };
    const auto difference = [&](Expr l, Expr r) { return subtract(builtins, mathematics, angles, std::move(l), std::move(r)); };
    const auto square = [&](Expr v) { return power(builtins, mathematics, angles, std::move(v), integer(2)); };
    Expr inverseX = integer(0), inverseY = integer(0), forward = integer(0);
    if (chart == Chart::Leading) {
        // y=t+s*x, s^2=a。
        inverseX = quotient(difference(rational(c), square(t)), difference(product({integer(2), s, t}), rational(b)));
        inverseY = sum({t, product({s, inverseX})});
        forward = difference(y, product({sqrtK, Expr{variable}}));
    }
    else if (chart == Chart::Constant) {
        // y=t*x+s, s^2=c。forwardは共役式でx=0の見掛けの穴を避ける。
        inverseX = quotient(difference(rational(b), product({integer(2), s, t})), difference(square(t), rational(a)));
        inverseY = sum({s, product({t, inverseX})});
        forward = quotient(sum({product({rational(a), Expr{variable}}), rational(b)}), sum({y, sqrtK}));
    }
    else {
        // r=(-b+s)/(2a), q(r)=0, y=t*(x-r)。
        const Expr root = quotient(difference(s, rational(b)), rational(Rational{BigInt{2}}*a));
        const Expr actualRoot = substituteSymbol(root, constantAtom.asSymbol(), sqrtK);
        inverseX = sum({root, quotient(s, difference(square(t), rational(a)))});
        inverseY = product({t, difference(inverseX, root)});
        forward = quotient(y, difference(Expr{variable}, actualRoot));
    }
    const auto rewrite = [&](auto&& self, const Expr& value, std::size_t level) -> std::optional<Expr> {
        if (level > 24) return std::nullopt;
        if (!containsVariable(value, variable)) return value;
        if (value.isSymbol()) return inverseX;
        const auto& args = value.asCall().arguments;
        if (isHead(value, builtins, BuiltinId::Sqrt)) return inverseY;
        if (isHead(value, builtins, BuiltinId::Power)) {
            const auto e = *expression::exact::realRational(args[1]);
            if (e.denominator() == BigInt{2}) return power(builtins, mathematics, angles, inverseY,
                integer(e.numerator()));
        }
        std::vector<Expr> replaced;
        for (const auto& arg : args) {
            const auto next = self(self, arg, level + 1);
            if (!next) return std::nullopt;
            replaced.push_back(*next);
        }
        return simplify(Expr::rebuildCall(value.asCall(), std::move(replaced)), builtins, mathematics, angles);
    };
    auto transformed = rewrite(rewrite, expression, 0);
    if (!transformed) return std::nullopt;
    *transformed = product({*transformed, differentiateExpression(inverseX, variable, builtins, mathematics, angles)});
    evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::IntegrationCandidate, nodes);
    std::vector<Expr> terms;
    if (rationalConstant) {
        const auto form = toRationalFunctionForm(*transformed, variable, builtins);
        if (!form || form->denominator.degree() > 32) return std::nullopt;
        const Expr value = rischRationalFunctionToExpr({form->numerator, form->denominator}, variable, builtins, mathematics, angles);
        Expr primitive = integrateCore(value, variable, builtins, mathematics, angles, depth + 1);
        if (containsHead(primitive, builtins, BuiltinId::SymbolicIntegral)) return std::nullopt;
        terms.push_back(std::move(primitive));
    }
    else {
        if (auto primitive = k > Rational{BigInt{0}}
                ? EulerConstantRationalIntegrator{k,constantAtom,sqrtK,variable,builtins,mathematics,angles}.integrate(*transformed)
                : std::nullopt)
            return substituteSymbol(*primitive,variable,forward);
        const RationalPolynomial constantRadicand{{k}};
        auto options = towerIntegrationOptions(); options.maximumHermiteDegree = 64;
        risch::QuadraticDifferentialField field{constantRadicand, options};
        nodes = 0;
        const auto value = parseQuadraticElement(*transformed, constantRadicand, field, variable, builtins, nodes, 0, &constantAtom);
        if (!value || !quadraticCoefficientWithinBudget(value->rationalPart)
            || !quadraticCoefficientWithinBudget(value->radicalPart)) return std::nullopt;
        for (const auto& [part, coefficient] : std::array<std::pair<risch::RationalFunction, Expr>, 2>{{
                {value->rationalPart, integer(1)}, {value->radicalPart, sqrtK}}}) {
            if (part.numerator.isZero()) continue;
            if (part.denominator.degree() > 32 || part.numerator.degree() > 64) return std::nullopt;
            Expr primitive = integrateCore(rischRationalFunctionToExpr(part, variable, builtins, mathematics, angles),
                variable, builtins, mathematics, angles, depth + 1);
            if (containsHead(primitive, builtins, BuiltinId::SymbolicIntegral)) return std::nullopt;
            terms.push_back(product({coefficient, std::move(primitive)}));
        }
    }
    return substituteSymbol(sum(std::move(terms)), variable, forward);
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

// Log(C L(x)^m)は元のLogを分解せず，L/ L' (Log(C L^m)-m)を使う。
// 零点を原点に置いた代表元なので，各側の有限極限に不要なLog枝を持ち込まない。
[[nodiscard]] std::optional<Expr> tryAffinePowerLogPrimitive(
    const Expr& source, const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins, const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    if (!isHead(source, builtins, BuiltinId::Log) || source.asCall().arguments.size() != 1)
        return std::nullopt;
    const Expr& argument = source.asCall().arguments[0];
    const Expr* dependent = &argument;
    if (isHead(argument, builtins, BuiltinId::Multiply)) {
        dependent = nullptr;
        for (const auto& factor : argument.asCall().arguments) {
            if (!containsVariable(factor, variable)) continue;
            if (dependent) return std::nullopt;
            dependent = &factor;
        }
        if (!dependent) return std::nullopt;
    }
    std::optional<Expr> affineExpression;
    std::size_t order = 0;
    if (isHead(*dependent, builtins, BuiltinId::Power) && dependent->asCall().arguments.size() == 2) {
        const auto parsed = expression::exact::positiveSize(dependent->asCall().arguments[1]);
        if (parsed && *parsed >= 2 && *parsed <= 16) {
            order = *parsed; affineExpression = dependent->asCall().arguments[0];
        }
    }
    if (!affineExpression) {
        const auto p = toRationalPolynomial(argument, variable, builtins, {16, 128});
        if (!p || p->degree() < 2) return std::nullopt;
        order = p->degree();
        const Rational root = -p->coefficient(order - 1)
            / (Rational{BigInt::fromUnsigned(order)} * p->coefficient(order));
        Expr candidate = subtract(builtins, mathematics, angles, Expr{variable}, rational(root));
        const auto expanded = toRationalPolynomial(multiply(builtins, mathematics, angles, {
            rational(p->coefficient(order)), power(builtins, mathematics, angles, candidate,
                integer(BigInt::fromUnsigned(order)))}), variable, builtins, {16, 128});
        if (!expanded || expanded->coefficients() != p->coefficients()) return std::nullopt;
        affineExpression = std::move(candidate);
    }
    const auto affine = toExpressionPolynomial(*affineExpression, variable, builtins, mathematics, angles, {1, 16});
    if (!affine || affine->degree() != 1 || !provablyNonZero(affine->coefficient(1), builtins, mathematics))
        return std::nullopt;
    return divide(builtins, mathematics, angles, subtract(builtins, mathematics, angles,
        multiply(builtins, mathematics, angles, {*affineExpression, source}),
        multiply(builtins, mathematics, angles, {integer(BigInt::fromUnsigned(order)), *affineExpression})),
        affine->coefficient(1));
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

    if (auto logarithm = tryAffinePowerLogPrimitive(expression, variable, builtins, mathematics, angles))
        return *logarithm;

    if (depth==0)
        if (auto generated=tryGeneratedDifferentialPrimitive(expression,variable,builtins,mathematics,angles))
            return *generated;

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
        const auto& arguments = expression.asCall().arguments;
        if (arguments.size() == 2
            && (isHead(arguments[0], builtins, BuiltinId::Add)
                || isHead(arguments[0], builtins, BuiltinId::Subtract))
            && (containsHead(arguments[0], builtins, BuiltinId::Sin)
                || containsHead(arguments[0], builtins, BuiltinId::Cos))) {
            // 三角多項式を半角tanの局所表示へ落とす前に有界な整数冪展開を試す。
            const auto expanded = expandExpressionDetailed(
                expression, builtins, mathematics, angles, AlgebraTransformOptions{128});
            if (!expanded.heldForResourceLimit && expanded.expression != expression) {
                Expr result = integrateCore(
                    expanded.expression, variable, builtins, mathematics, angles, depth + 1);
                if (!containsHead(result, builtins, BuiltinId::SymbolicIntegral))
                    return result;
            }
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

    if (auto trigSquare = tryTrigSquareSubstitution(
            expression, variable, builtins, mathematics, angles, depth))
        return *trigSquare;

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

    if (auto gaussian = tryGaussianMoments(expression, variable, builtins, mathematics, angles))
        return *gaussian;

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
                if (auto mixed = tryMixedExponentialLogTrig(
                        expression, variable, builtins, mathematics, angles, depth))
                    return *mixed;
                if (auto expTrig = tryExponentialTrigProduct(
                        expression, variable, builtins, mathematics, angles))
                    return *expTrig;
                if (auto expLog = tryExponentialLogProduct(
                        expression, variable, builtins, mathematics, angles))
                    return *expLog;
                if (auto expTrigPolynomial = tryPolynomialExponentialTrig(
                        expression, variable, builtins, mathematics, angles))
                    return *expTrigPolynomial;
                if (auto mixedTrig = tryMixedTrigPolynomialProduct(
                        expression, variable, builtins, mathematics, angles, depth))
                    return *mixedTrig;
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

    if (auto trigPrimitive = tryRationalTrigPrimitive(
            expression, variable, builtins, mathematics, angles))
        return *trigPrimitive;

    if (auto quotient = tryDistributeTrigQuotient(
            expression, variable, builtins, mathematics, angles, depth))
        return *quotient;

    if (auto trigParts = tryTrigPolynomialParts(
            expression, variable, builtins, mathematics, angles, depth))
        return *trigParts;

    if (auto mixedRoot = tryBranchPreservingRootSubstitution(
            expression, variable, builtins, mathematics, angles, depth))
        return *mixedRoot;

    if (auto realRoot = tryAffineCbrtSubstitution(
            expression, variable, builtins, mathematics, angles, depth))
        return *realRoot;

    if (auto commonRoot = tryCommonRationalPowerSubstitution(
            expression, variable, builtins, mathematics, angles, depth))
        return *commonRoot;

    if (auto rootSubstitution = tryPrincipalSquareRootSubstitution(
            expression, variable, builtins, mathematics, angles, depth))
        return *rootSubstitution;

    if (auto tangent = tryTangentSubstitution(
            expression, variable, builtins, mathematics, angles, depth))
        return *tangent;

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
    if (auto euler = tryEulerQuadraticSubstitution(
            expression, variable, builtins, mathematics, angles, depth))
        return *euler;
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

[[nodiscard]] mathematics::AssumptionSet realPathAssumptions(const mathematics::AssumptionSet& source,
    const expression::Symbol& variable) {
    mathematics::AssumptionSet result;
    for (const auto& predicate : source.predicates()) {
        const auto* relation = std::get_if<mathematics::RelationPredicate>(&predicate);
        const bool depends = relation ? containsVariable(relation->lhs,variable) || containsVariable(relation->rhs,variable)
            : containsVariable(std::get<mathematics::DomainPredicate>(predicate).expression,variable);
        if (!depends) result.add(predicate);
    }
    result.add(mathematics::elementOf(Expr{variable},mathematics::NumericDomain::Real));
    return result;
}

[[nodiscard]] bool certifyOnSubdividedRealInterval(const Expr& expression,
    const expression::Symbol& variable, const Expr& lower, const Expr& upper,
    const evaluation::BuiltinRegistry& builtins, const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    const auto lo = expression::exact::realRational(lower), hi = expression::exact::realRational(upper);
    if (!lo || !hi || !(*lo < *hi)) return false;
    struct Segment { Rational lo, hi; std::size_t depth; };
    std::vector<Segment> pending{{*lo,*hi,0}};
    std::size_t attempts = 0;
    while (!pending.empty()) {
        if (++attempts > 128) return false;
        const auto segment = pending.back(); pending.pop_back();
        if (certifyOnNumericRealInterval(expression,variable,rational(segment.lo),rational(segment.hi),builtins,mathematics,angles))
            continue;
        if (segment.depth == 7) return false;
        const Rational middle = (segment.lo + segment.hi)/Rational{BigInt{2}};
        pending.push_back({middle,segment.hi,segment.depth+1}); pending.push_back({segment.lo,middle,segment.depth+1});
    }
    return true;
}

// 数値包含が得られることと，主値の枝を跨がないことは別である。
// 実引数の規約値，又は単一の複素chartを確認してから端点差を使う。
[[nodiscard]] bool primitiveBranchChartsSafe(
    const Expr& primitive,const expression::Symbol& variable,const Expr& lower,const Expr& upper,
    const evaluation::BuiltinRegistry& builtins,const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,const mathematics::AssumptionSet& assumptions) {
    const auto path=realPathAssumptions(assumptions,variable);
    const mathematics::KnowledgeContext knowledge{builtins,mathematics,path};
    std::size_t nodes=0;
    const auto scan=[&](auto&& self,const Expr& value,std::size_t depth)->bool {
        if (++nodes>512 || depth>32) return false;
        if (!value.isCall()) return true;
        const auto& args=value.asCall().arguments;
        for (const auto& child:args) if (!self(self,child,depth+1)) return false;
        const auto* definition=mathematics.findFunction(value.asCall().head);
        auto branch=definition ? definition->branchRule:mathematics::FunctionBranchRule::SingleValued;
        const bool incompleteBeta=isHead(value,builtins,BuiltinId::IncompleteBeta);
        if (incompleteBeta) branch=mathematics::FunctionBranchRule::PrincipalHypergeometric2F1;
        if (isHead(value,builtins,BuiltinId::LogGamma)) branch=mathematics::FunctionBranchRule::PrincipalLogarithm;
        if (isHead(value,builtins,BuiltinId::Power) && args.size()==2) {
            if (knowledge.facts(args[1]).domain==mathematics::NumericDomain::Integer) return true;
            branch=mathematics::FunctionBranchRule::PrincipalPower;
        }
        if (branch==mathematics::FunctionBranchRule::SingleValued || args.empty()) return true;
        if (branch==mathematics::FunctionBranchRule::PrincipalAtan2 && containsVariable(value,variable)) return false;
        std::size_t index=0;
        if (branch==mathematics::FunctionBranchRule::PrincipalPolylogarithm
            || branch==mathematics::FunctionBranchRule::PrincipalHypergeometric2F1
            || branch==mathematics::FunctionBranchRule::PrincipalLambertW) index=args.size()-1;
        if (isHead(value,builtins,BuiltinId::EllipticPi) && args.size()==3) index=1;
        if (incompleteBeta) index=args.size()-1;
        if (branch!=mathematics::FunctionBranchRule::PrincipalPower)
            for (std::size_t i=0;i<args.size();++i)
                if (i!=index && containsVariable(args[i],variable) && !knowledge.facts(args[i]).isProvablyReal()) return false;
        const Expr& argument=args[index];
        if (!containsVariable(argument,variable) || knowledge.facts(argument).isProvablyReal()) return true;
        try {
            constexpr std::size_t bits=192;
            CertifiedEvaluator evaluator{builtins,mathematics,angles};
            const auto lo=evaluator.enclose(lower,bits),hi=evaluator.enclose(upper,bits);
            if (!lo || !hi || !lo->isReal() || !hi->isReal()) return false;
            const CertifiedBinding binding{variable,CertifiedValue{approximation::hull(lo->asReal(),hi->asReal())}};
            const auto enclosure=evaluator.enclose(argument,bits,std::span<const CertifiedBinding>{&binding,1});
            if (!enclosure) return false;
            if (enclosure->isReal()) return true;
            const auto& z=enclosure->asComplex();
            const auto rlo=z.real().lower().toRational(),rhi=z.real().upper().toRational();
            const auto ilo=z.imaginary().lower().toRational(),ihi=z.imaginary().upper().toRational();
            if (incompleteBeta)
                return (rlo>Rational{} && rhi<Rational{BigInt{1}}) || ilo>Rational{} || ihi<Rational{};
            using Branch=mathematics::FunctionBranchRule;
            switch(branch) {
            case Branch::PrincipalSquareRoot:case Branch::PrincipalPower:case Branch::PrincipalLogarithm:
            case Branch::PrincipalArgument:case Branch::PrincipalExponentialIntegral:case Branch::PrincipalCosineIntegral:
            case Branch::PrincipalLambertW:
                return rlo>Rational{} || ilo>Rational{} || ihi<Rational{};
            case Branch::PrincipalLogarithmicIntegral:
                return rlo>Rational{BigInt{1}} || ilo>Rational{} || ihi<Rational{};
            case Branch::PrincipalArcSine:case Branch::PrincipalArcCosine:case Branch::PrincipalAreaHyperbolicTangent:
                return (rlo>Rational{BigInt{-1}} && rhi<Rational{BigInt{1}}) || ilo>Rational{} || ihi<Rational{};
            case Branch::PrincipalArcTangent:case Branch::PrincipalAreaHyperbolicSine:
                return (ilo>Rational{BigInt{-1}} && ihi<Rational{BigInt{1}}) || rlo>Rational{} || rhi<Rational{};
            case Branch::PrincipalAreaHyperbolicCosine:
                return rlo>Rational{BigInt{1}} || ilo>Rational{} || ihi<Rational{};
            case Branch::PrincipalPolylogarithm:case Branch::PrincipalHypergeometric2F1:
                return rhi<Rational{BigInt{1}} || ilo>Rational{} || ihi<Rational{};
            default:return false;
            }
        } catch (const approximation::PrecisionInsufficient&) {return false;}
        catch (const approximation::CertifiedBackendUnsupported&) {return false;}
        catch (const std::domain_error&) {return false;}
    };
    return scan(scan,primitive,0);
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
    if (realRegularityOnInterval(expression,variable,lower,upper,builtins,mathematics,angles,assumptions)
            .orders[0] == mathematics::TruthValue::True)
        return true;
    if (realIntegralBounds(expression,variable,lower,upper,builtins,mathematics,angles,
            realPathAssumptions(assumptions,variable))) return true;
    if (integrandHasNoDomainConditions(expression, builtins, mathematics))
        return true;
    if (domainConditionsProven(expression, builtins, mathematics, realPathAssumptions(assumptions,variable)))
        return true;
    if (certifyOnNumericRealInterval(expression, variable, lower, upper, builtins, mathematics, angles)) return true;
    return certifyOnSubdividedRealInterval(expression,variable,lower,upper,builtins,mathematics,angles);
}

// 半角座標のpoleを跨ぐときは，中心k Piの重なり合うchartへ移る。
// 各chartを幅Pi以下に抑え，原始函数の端点差を区間ごとに足す。atanの枝定数は相殺される。
[[nodiscard]] std::optional<RealInterval> encloseContinuousRationalTrig(
    const Expr& expression, const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles, std::size_t depth = 0) {
    if (depth > 64) return std::nullopt;
    constexpr std::size_t bits = 192;
    if (!containsVariable(expression, variable)) {
        const auto value = CertifiedEvaluator{builtins, mathematics, angles}.enclose(expression, bits);
        return value && value->isReal() ? std::optional<RealInterval>{value->asReal()} : std::nullopt;
    }
    if (!expression.isCall()) return std::nullopt;
    const auto* definition = builtins.find(expression.asCall().head);
    if (!definition) return std::nullopt;
    const auto& arguments = expression.asCall().arguments;
    if ((definition->id == BuiltinId::Sin || definition->id == BuiltinId::Cos) && arguments.size() == 1) {
        const auto info = trigArgument(arguments[0], builtins, mathematics, angles);
        const auto affine = toExpressionPolynomial(info.argument, variable, builtins, mathematics, angles, {1, 16});
        if (!affine) return std::nullopt;
        const mathematics::AssumptionSet noAssumptions;
        const mathematics::KnowledgeContext knowledge{builtins, mathematics, noAssumptions};
        for (const auto& coefficient : affine->coefficients())
            if (!knowledge.facts(coefficient).isProvablyReal()) return std::nullopt;
        // 位相は実一次式で連続である。独立な[-1,1]包含を使い，相関を仮定しない。
        return RealInterval::fromRationalBounds(Rational{BigInt{-1}}, Rational{BigInt{1}}, bits);
    }
    if (definition->id == BuiltinId::Power && arguments.size() == 2) {
        const auto exponent = expression::exact::realRational(arguments[1]);
        if (!exponent || !exponent->isInteger() || exponent->numerator().abs() > BigInt{64}) return std::nullopt;
        auto base = encloseContinuousRationalTrig(arguments[0], variable, builtins, mathematics, angles, depth + 1);
        if (!base || (base->containsZero() && exponent->numerator() <= BigInt{0})) return std::nullopt;
        const std::uint64_t n = *numeric::tryToUint64(exponent->numerator().abs());
        const Rational atLo = numeric::pow(base->lower().toRational(), n);
        const Rational atHi = numeric::pow(base->upper().toRational(), n);
        const Rational lo = (n & 1U) == 0 && base->containsZero() ? Rational{BigInt{0}} : std::min(atLo, atHi);
        RealInterval result = RealInterval::fromRationalBounds(lo, std::max(atLo, atHi), bits);
        if (exponent->numerator().isNegative()) result = approximation::divide(
            RealInterval::fromRational(Rational{BigInt{1}}, bits), result, bits);
        return result;
    }
    if (definition->id != BuiltinId::Add && definition->id != BuiltinId::Subtract
        && definition->id != BuiltinId::Multiply && definition->id != BuiltinId::Divide
        && definition->id != BuiltinId::Negate) return std::nullopt;
    std::vector<RealInterval> values;
    for (const auto& argument : arguments) {
        auto value = encloseContinuousRationalTrig(argument, variable, builtins, mathematics, angles, depth + 1);
        if (!value) return std::nullopt;
        values.push_back(std::move(*value));
    }
    if (definition->id == BuiltinId::Negate && values.size() == 1) return approximation::negate(values[0]);
    if (definition->id == BuiltinId::Subtract && values.size() == 2)
        return approximation::subtract(values[0], values[1], bits);
    if (definition->id == BuiltinId::Divide && values.size() == 2) {
        if (values[1].containsZero()) return std::nullopt;
        return approximation::divide(values[0], values[1], bits);
    }
    if (definition->id == BuiltinId::Add || definition->id == BuiltinId::Multiply) {
        RealInterval result = RealInterval::fromRational(Rational{BigInt{definition->id == BuiltinId::Add ? 0 : 1}}, bits);
        for (const auto& value : values) result = definition->id == BuiltinId::Add
            ? approximation::add(result, value, bits) : approximation::multiply(result, value, bits);
        return result;
    }
    return std::nullopt;
}

[[nodiscard]] std::optional<Expr> tryConnectedWeierstrassDefinite(
    const Expr& expression, const expression::Symbol& variable,
    const Expr& lower, const Expr& upper,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const mathematics::AssumptionSet& assumptions) {
    const auto phase = rationalTrigPhase(expression, variable, builtins, mathematics, angles);
    if (!phase || !boundsAreProvablyReal(lower, upper, builtins, mathematics, assumptions)) return std::nullopt;
    const auto affine = toExpressionPolynomial(phase->raw, variable, builtins, mathematics, angles, {1, 16});
    if (!affine || affine->degree() != 1) return std::nullopt;
    const auto slope = expression::exact::realRational(affine->coefficient(1));
    if (!slope || slope->isZero()) return std::nullopt;
    const Expr rate = multiply(builtins, mathematics, angles, {phase->scale, rational(*slope)});
    const auto coordinate = [&](const Expr& point) {
        const Expr theta = multiply(builtins, mathematics, angles, {
            phase->scale, simplify(substituteSymbol(phase->raw, variable, point), builtins, mathematics, angles)});
        if (const auto ratio = PrimitiveIdentityProof{builtins}.factor(theta, pi(mathematics))) return rational(*ratio);
        return divide(builtins, mathematics, angles, theta, pi(mathematics));
    };
    const Expr from = coordinate(lower), to = coordinate(upper);
    try {
        if (!safeForDefiniteIntegral(expression, variable, lower, upper, builtins, mathematics, angles, assumptions)
            && !encloseContinuousRationalTrig(expression, variable, builtins, mathematics, angles))
            return std::nullopt; // 元のtan/cot/sec/cscの穴や真の分母poleは補完しない。
        evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::CertifiedRefinement);
        CertifiedEvaluator evaluator{builtins, mathematics, angles};
        const auto fromValue = evaluator.enclose(from, 192), toValue = evaluator.enclose(to, 192);
        if (!fromValue || !toValue || !fromValue->isReal() || !toValue->isReal()) return std::nullopt;
        const auto fromExact = expression::exact::realRational(from), toExact = expression::exact::realRational(to);
        const auto compare = [](const std::optional<Rational>& exact, const RealInterval& enclosure, const Rational& value)
            -> std::optional<int> {
            if (exact) return *exact < value ? -1 : (*exact == value ? 0 : 1);
            if (enclosure.upper().toRational() < value) return -1;
            if (enclosure.lower().toRational() > value) return 1;
            return std::nullopt;
        };
        const bool forward = fromExact && toExact ? *fromExact < *toExact
            : fromValue->asReal().upper() < toValue->asReal().lower();
        const bool backward = fromExact && toExact ? *toExact < *fromExact
            : toValue->asReal().upper() < fromValue->asReal().lower();
        if (!forward && !backward) return from == to ? std::optional<Expr>{integer(0)} : std::nullopt;
        const Expr& lo = forward ? from : to;
        const Expr& hi = forward ? to : from;
        const auto& loExact = forward ? fromExact : toExact;
        const auto& hiExact = forward ? toExact : fromExact;
        const RealInterval& loValue = forward ? fromValue->asReal() : toValue->asReal();
        const RealInterval& hiValue = forward ? toValue->asReal() : fromValue->asReal();
        const auto floor = [](const Rational& value) {
            BigInt result = value.numerator() / value.denominator();
            if (value.numerator().isNegative() && !(value.numerator() % value.denominator()).isZero()) result -= BigInt{1};
            return result;
        };
        const Rational half{BigInt{1}, BigInt{2}};
        const BigInt first = floor((loExact ? *loExact : loValue.lower().toRational()) + half);
        const BigInt last = floor((hiExact ? *hiExact : hiValue.upper().toRational()) + half);
        const auto count = numeric::tryToUint64(last - first + BigInt{1});
        if (!count || *count > 128) return std::nullopt;
        std::optional<Expr> raw = phase->raw, scale = phase->scale;
        auto unit = phase->unit;
        bool sawTrig = false;
        auto rewritten = rewriteWeierstrassRational(expression, variable, builtins, mathematics, angles, raw, scale, unit, sawTrig);
        if (!rewritten || !sawTrig) return std::nullopt;
        // 奇数中心ではt=-1/u。sin/cosの符号もこの厳密な有理置換に含まれる。
        std::array<std::optional<Expr>, 2> primitives;
        std::vector<Expr> increments;
        for (std::uint64_t index = 0; index < *count; ++index) {
            const BigInt center = first + BigInt::fromUnsigned(index);
            const Rational left = Rational{center} - half, right = Rational{center} + half;
            const auto beforeHi = compare(hiExact, hiValue, left), afterLo = compare(loExact, loValue, right);
            if (!beforeHi || !afterLo) return std::nullopt;
            if (*beforeHi <= 0 || *afterLo >= 0) continue;
            const auto loSide = compare(loExact, loValue, left), hiSide = compare(hiExact, hiValue, right);
            if (!loSide || !hiSide) return std::nullopt;
            const Expr qlo = *loSide >= 0 ? lo : rational(left);
            const Expr qhi = *hiSide <= 0 ? hi : rational(right);
            const auto chartPoint = [&](const Expr& q) {
                return simplify(call(builtins, BuiltinId::Tan, {
                    call(builtins, BuiltinId::UnitApplied, {
                        multiply(builtins, mathematics, angles, {
                            rational(half), pi(mathematics), subtract(builtins, mathematics, angles, q, rational(Rational{center}))}),
                        Expr{std::string{"Rad"}}})}), builtins, mathematics, angles);
            };
            const Expr ulo = chartPoint(qlo), uhi = chartPoint(qhi);
            const std::size_t parity = (center % BigInt{2}).isZero() ? 0 : 1;
            if (!primitives[parity]) {
                Expr rationalSource = parity == 0 ? *rewritten : substituteSymbol(*rewritten, variable,
                    divide(builtins, mathematics, angles, integer(-1), Expr{variable}));
                rationalSource = multiply(builtins, mathematics, angles, {rationalSource,
                    divide(builtins, mathematics, angles, integer(2), add(builtins, mathematics, angles, {
                        integer(1), power(builtins, mathematics, angles, Expr{variable}, integer(2))}))});
                const auto normalized = normalizeRationalFunction(rationalSource, variable, builtins, mathematics, angles);
                if (!normalized) return std::nullopt;
                Expr primitive = integrateCore(*normalized, variable, builtins, mathematics, angles, 0);
                if (containsHead(primitive, builtins, BuiltinId::SymbolicIntegral)) return std::nullopt;
                primitives[parity] = std::move(primitive);
            }
            if (realRegularityOnInterval(*primitives[parity], variable, ulo, uhi,
                    builtins, mathematics, angles, assumptions).orders[0] != mathematics::TruthValue::True
                && !certifyOnNumericRealInterval(*primitives[parity], variable, ulo, uhi, builtins, mathematics, angles))
                return std::nullopt; // chart内のLog/atan等の別の枝・穴も証明が必要である。
            evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::IntegrationCandidate);
            increments.push_back(subtract(builtins, mathematics, angles,
                simplify(substituteSymbol(*primitives[parity], variable, uhi), builtins, mathematics, angles),
                simplify(substituteSymbol(*primitives[parity], variable, ulo), builtins, mathematics, angles)));
        }
        Expr result = divide(builtins, mathematics, angles, add(builtins, mathematics, angles, std::move(increments)), rate);
        return forward ? result : negate(builtins, mathematics, angles, std::move(result));
    }
    catch (const error::CalcError& failure) {
        if (failure.type() != error::CalcErrorType::Domain) throw;
        return std::nullopt;
    }
    catch (const std::domain_error&) { return std::nullopt; }
    catch (const approximation::PrecisionInsufficient&) { return std::nullopt; }
    catch (const approximation::CertifiedBackendUnsupported&) { return std::nullopt; }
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

[[nodiscard]] bool containsDependentRadical(const Expr& value, const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins) {
    if (!value.isCall()) return false;
    const auto& args=value.asCall().arguments;
    if (isHead(value,builtins,BuiltinId::Sqrt) && args.size()==1 && containsVariable(args[0],variable)) return true;
    if (isHead(value,builtins,BuiltinId::Power) && args.size()==2 && containsVariable(args[0],variable)) {
        const auto exponent=expression::exact::realRational(args[1]);
        if(exponent && !exponent->isInteger()) return true;
    }
    return std::any_of(args.begin(),args.end(),[&](const Expr& child) {return containsDependentRadical(child,variable,builtins);});
}

[[nodiscard]] bool containsNonFiniteValue(const Expr& value) {
    if (value.isSymbol()) {
        const auto name=value.asSymbol().view();
        return name=="Infinity" || name=="ComplexInfinity" || name=="Indeterminate";
    }
    if (!value.isCall()) return false;
    return std::any_of(value.asCall().arguments.begin(),value.asCall().arguments.end(),containsNonFiniteValue);
}

// 局所原始函数の区間接続。全区間のsource証明は呼び出し側が担当する。
// 各小区間はC^0又は認証包含で証明し，有限な片側値の差だけを足す。
[[nodiscard]] std::optional<Expr> tryCertifiedFinitePrimitive(
    const Expr& primitive, const expression::Symbol& variable, const Expr& lower, const Expr& upper,
    const evaluation::BuiltinRegistry& builtins, const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles, const expression::Symbol& infinity,
    const mathematics::AssumptionSet& assumptions) {
    const auto lo = expression::exact::realRational(lower), hi = expression::exact::realRational(upper);
    if (!lo || !hi || !(*lo < *hi)) return std::nullopt;
    std::vector<Rational> cuts{*lo, *hi};
    if (const auto conditions = mathematics::expressionDomainConditions(primitive, builtins, mathematics)) {
        for (const auto& predicate : conditions->predicates()) {
            const auto* relation = std::get_if<mathematics::RelationPredicate>(&predicate);
            if (!relation || relation->relation != mathematics::RelationKind::NotEqual) continue;
            const auto p = toRationalPolynomial(subtract(builtins, mathematics, angles, relation->lhs, relation->rhs),
                variable, builtins, {16, 128});
            if (!p) continue;
            const auto roots = detail::rationalCaseRoots(*p);
            if (!roots) continue;
            for (const auto& root : *roots) if (*lo < root && root < *hi) cuts.push_back(root);
        }
    }
    std::sort(cuts.begin(), cuts.end()); cuts.erase(std::unique(cuts.begin(), cuts.end()), cuts.end());
    if (cuts.size() > 18) return std::nullopt;
    struct Segment { Rational lower, upper; std::size_t depth; };
    std::vector<Segment> pending;
    for (std::size_t i = 1; i < cuts.size(); ++i) pending.push_back({cuts[i - 1], cuts[i], 0});
    std::vector<Expr> pieces;
    std::size_t attempts = 0;
    while (!pending.empty()) {
        if (++attempts > 256) return std::nullopt;
        const auto segment = pending.back(); pending.pop_back();
        const Expr a = rational(segment.lower), b = rational(segment.upper);
        const bool closed = realRegularityOnInterval(primitive, variable, a, b, builtins, mathematics, angles, assumptions)
                .orders[0] == mathematics::TruthValue::True
            || certifyOnNumericRealInterval(primitive, variable, a, b, builtins, mathematics, angles);
        const bool open = closed || detail::realContinuityOnOpenInterval(primitive, variable, a, b,
            builtins, mathematics, angles, assumptions) == mathematics::TruthValue::True;
        if (!open) {
            if (segment.depth == 8) return std::nullopt;
            const Rational middle = (segment.lower + segment.upper) / Rational{BigInt{2}};
            pending.push_back({middle, segment.upper, segment.depth + 1});
            pending.push_back({segment.lower, middle, segment.depth + 1});
            continue;
        }
        const auto endpoint = [&](const Expr& point, LimitDirection direction) {
            return closed ? endpointPrimitiveValue(primitive, variable, point, direction,
                builtins, mathematics, angles, infinity, assumptions)
                : limitExpression(primitive, variable, point, direction, builtins, mathematics, angles, infinity, assumptions);
        };
        Expr low = endpoint(a, LimitDirection::Right), high = endpoint(b, LimitDirection::Left);
        if (containsHead(low, builtins, BuiltinId::Limit) || containsHead(high, builtins, BuiltinId::Limit)
            || isInfinityExpr(low, infinity) || isNegativeInfinityExpr(low, builtins, infinity)
            || isInfinityExpr(high, infinity) || isNegativeInfinityExpr(high, builtins, infinity)) return std::nullopt;
        pieces.push_back(subtract(builtins, mathematics, angles, std::move(high), std::move(low)));
    }
    return add(builtins, mathematics, angles, std::move(pieces));
}

[[nodiscard]] std::optional<Expr> tryFinitePiecewiseIntegral(
    const Expr& expression, const expression::Symbol& variable, const Expr& lower, const Expr& upper,
    const evaluation::BuiltinRegistry& builtins, const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles, const expression::Symbol& infinity,
    const mathematics::AssumptionSet& assumptions) {
    const auto lo = expression::exact::realRational(lower), hi = expression::exact::realRational(upper);
    if (!lo || !hi || !(*lo < *hi)) return std::nullopt;
    Expr source = expression;
    if (isHead(source, builtins, BuiltinId::Abs) && source.asCall().arguments.size() == 1) {
        const Expr value = source.asCall().arguments[0];
        if (!toRationalPolynomial(value, variable, builtins, {16, 128})) return std::nullopt;
        source = detail::makeCases(builtins, {
            detail::makeCaseBranch(builtins, negate(builtins, mathematics, angles, value),
                call(builtins, BuiltinId::Less, {value, integer(0)})), detail::makeCaseBranch(builtins, value)});
    }
    if (!isHead(source, builtins, BuiltinId::Cases)) return std::nullopt;
    const auto partition = detail::partitionRealCases(source, variable, builtins, mathematics);
    if (!partition || partition->boundaries.size() > 16) return std::nullopt;
    std::vector<Rational> cuts{*lo};
    for (const auto& point : partition->boundaries) if (*lo < point && point < *hi) cuts.push_back(point);
    cuts.push_back(*hi);
    const auto select = [&](const Rational& point, bool actualPoint) -> std::optional<Expr> {
        const auto pos = std::lower_bound(partition->boundaries.begin(), partition->boundaries.end(), point);
        const auto index = static_cast<std::size_t>(pos - partition->boundaries.begin());
        const auto chosen = actualPoint && pos != partition->boundaries.end() && *pos == point
            ? partition->points[index] : partition->cells[index];
        if (!chosen) return std::nullopt;
        return *detail::caseBranchView(source.asCall().arguments[*chosen], builtins)->value;
    };
    // 実際に選択される孤立点の値を確認する。未定義の点を別の枝で補わない。
    for (const auto& point : cuts) {
        const auto chosen = select(point, true);
        if (!chosen) return std::nullopt;
        const auto actual=detail::rationalCasePointValue(*chosen,variable,rational(point),builtins,mathematics,angles,assumptions);
        if (!actual || containsNonFiniteValue(*actual)) return std::nullopt;
    }
    std::vector<Expr> pieces;
    for (std::size_t i = 1; i < cuts.size(); ++i) {
        const auto chosen = select((cuts[i - 1] + cuts[i]) / Rational{BigInt{2}}, false);
        if (!chosen || !detail::rationalCaseValue(*chosen, builtins)) return std::nullopt;
        Expr value = integrateExpression(*chosen, variable, rational(cuts[i - 1]), rational(cuts[i]),
            builtins, mathematics, angles, infinity, assumptions);
        if (containsHead(value, builtins, BuiltinId::SymbolicIntegral) || containsHead(value, builtins, BuiltinId::Limit)
            || isInfinityExpr(value, infinity) || isNegativeInfinityExpr(value, builtins, infinity)) return std::nullopt;
        pieces.push_back(std::move(value));
    }
    return add(builtins, mathematics, angles, std::move(pieces));
}

// 反転恒等式と区間上の定義性は別々に証明する。恒等式による相殺で元の穴を埋めない。
class DefiniteReflectionContext final {
public:
    DefiniteReflectionContext(const expression::Symbol& variable, Expr lower, Expr upper,
        const evaluation::BuiltinRegistry& builtins, const mathematics::MathRegistry& mathematics,
        const mathematics::AngleSemantics& angles, const mathematics::AssumptionSet& assumptions)
        : variable_(variable), lower_(std::move(lower)), upper_(std::move(upper)), builtins_(builtins),
          mathematics_(mathematics), angles_(angles), context_{builtins,mathematics,angles,assumptions},
          knowledge_{builtins,mathematics,assumptions} {}

    [[nodiscard]] Expr normalized(Expr value) const {
        return simplification::Simplifier{}.simplify(std::move(value),context_);
    }
    [[nodiscard]] Expr plus(std::vector<Expr> values) const {
        return normalized(call(builtins_,BuiltinId::Add,std::move(values)));
    }
    [[nodiscard]] Expr times(std::vector<Expr> values) const {
        return normalized(call(builtins_,BuiltinId::Multiply,std::move(values)));
    }
    [[nodiscard]] Expr minus(Expr lhs, Expr rhs) const {
        return normalized(call(builtins_,BuiltinId::Subtract,{std::move(lhs),std::move(rhs)}));
    }
    [[nodiscard]] Expr over(Expr lhs, Expr rhs) const {
        return normalized(call(builtins_,BuiltinId::Divide,{std::move(lhs),std::move(rhs)}));
    }
    [[nodiscard]] bool relation(mathematics::RelationKind kind, const Expr& lhs, const Expr& rhs) const {
        if (knowledge_.prove(mathematics::relation(kind,lhs,rhs))==mathematics::TruthValue::True) return true;
        const Expr difference=normalized(call(builtins_,BuiltinId::Subtract,{lhs,rhs}));
        if (knowledge_.prove(mathematics::relation(kind,difference,integer(0)))==mathematics::TruthValue::True) return true;
        if (PrimitiveIdentityProof{builtins_}.zero(difference))
            return kind==mathematics::RelationKind::Equal || kind==mathematics::RelationKind::LessEqual
                || kind==mathematics::RelationKind::GreaterEqual;
        // piの有理倍同士は，近似比較ではなく正の共通因子を除いて比較する。
        if (const auto multiple=PrimitiveIdentityProof{builtins_}.factor(difference,pi(mathematics_));multiple)
            return knowledge_.prove(mathematics::relation(kind,rational(*multiple),integer(0)))==mathematics::TruthValue::True;
        for (const auto& predicate:context_.assumptions.predicates()) {
            const auto* order=std::get_if<mathematics::RelationPredicate>(&predicate);
            if (!order) continue;
            const Expr reference=minus(order->lhs,order->rhs);
            const auto factor=PrimitiveIdentityProof{builtins_}.factor(difference,reference);
            if (!factor || factor->isZero()) continue;
            const auto requested=factor->numerator().isNegative() ? mathematics::reverseRelation(kind):kind;
            if (requested==order->relation
                || (requested==mathematics::RelationKind::NotEqual && (order->relation==mathematics::RelationKind::Less || order->relation==mathematics::RelationKind::Greater))
                || (requested==mathematics::RelationKind::LessEqual && (order->relation==mathematics::RelationKind::Less || order->relation==mathematics::RelationKind::Equal))
                || (requested==mathematics::RelationKind::GreaterEqual && (order->relation==mathematics::RelationKind::Greater || order->relation==mathematics::RelationKind::Equal))) return true;
            if (knowledge_.prove(mathematics::relation(requested,reference,integer(0)))==mathematics::TruthValue::True)
                return true;
        }
        // 少数の順序前提の非負線形結合だけを証明する。厳密不等号には正の項を要する。
        if (kind!=mathematics::RelationKind::Equal) {
            std::vector<Expr> positiveReferences;std::vector<bool> strict;
            for (const auto& predicate:context_.assumptions.predicates()) {
                const auto* order=std::get_if<mathematics::RelationPredicate>(&predicate);
                if (!order) continue;
                const bool less=order->relation==mathematics::RelationKind::Less || order->relation==mathematics::RelationKind::LessEqual;
                const bool greater=order->relation==mathematics::RelationKind::Greater || order->relation==mathematics::RelationKind::GreaterEqual;
                if ((!less && !greater) || positiveReferences.size()==7) continue;
                positiveReferences.push_back(less ? minus(order->rhs,order->lhs):minus(order->lhs,order->rhs));
                strict.push_back(order->relation==mathematics::RelationKind::Less || order->relation==mathematics::RelationKind::Greater);
            }
            if (!positiveReferences.empty()) {
                positiveReferences.push_back(integer(1));strict.push_back(true);
                const bool less=kind==mathematics::RelationKind::Less || kind==mathematics::RelationKind::LessEqual;
                const bool weak=kind==mathematics::RelationKind::LessEqual || kind==mathematics::RelationKind::GreaterEqual;
                const auto provePositive=[&](const Expr& target) {
                    const auto weights=PrimitiveIdentityProof{builtins_}.combination(target,positiveReferences);
                    if (!weights) return false;
                    bool positive=false;
                    for (std::size_t i=0;i<weights->size();++i) {
                        if ((*weights)[i]<Rational{}) return false;
                        if (!(*weights)[i].isZero() && strict[i]) positive=true;
                    }
                    return weak || positive;
                };
                const Expr target=less ? times({integer(-1),difference}):difference;
                if (provePositive(target) || (kind==mathematics::RelationKind::NotEqual && provePositive(times({integer(-1),target})))) return true;
            }
        }
        // 定数境界の順序だけを保証付き包含で判定する。未知記号は評価しない。
        try {
            const auto value=CertifiedEvaluator{builtins_,mathematics_,angles_}.enclose(difference,192);
            if (value && value->isReal()) {
                const auto lo=value->asReal().lower().toRational(),hi=value->asReal().upper().toRational();
                const bool positive=lo>Rational{},negative=hi<Rational{};
                if (kind==mathematics::RelationKind::NotEqual) return positive || negative;
                if (kind==mathematics::RelationKind::Greater || kind==mathematics::RelationKind::GreaterEqual) return positive;
                if (kind==mathematics::RelationKind::Less || kind==mathematics::RelationKind::LessEqual) return negative;
            }
        }
        catch (const approximation::PrecisionInsufficient&) {}
        catch (const approximation::CertifiedBackendUnsupported&) {}
        return false;
    }
    [[nodiscard]] Expr physicalPhase(const Expr& argument) const {
        const auto info=trigArgument(argument,builtins_,mathematics_,angles_);
        return times({info.scale,info.argument});
    }

    // pi/2の整数倍の平行移動と偶奇だけを使う。任意の主値冪は分解しない。
    [[nodiscard]] std::optional<Expr> normalizeTrig(const Expr& source, std::size_t depth=0) {
        if (++normalizationNodes_>512 || depth>32) return std::nullopt;
        if (!source.isCall()) return source;
        std::vector<Expr> args;
        for (const auto& child:source.asCall().arguments) {
            auto next=normalizeTrig(child,depth+1);
            if (!next) return std::nullopt;
            args.push_back(std::move(*next));
        }
        Expr value=normalized(Expr::rebuildCall(source.asCall(),std::move(args)));
        // 反転でできるx+1-1や(x-2)^2を同じ多項式へ集める。元の式の定義性は別に確認する。
        if (containsVariable(value,variable_)) {
            if (const auto p=toExpressionPolynomial(value,variable_,builtins_,mathematics_,angles_,{8,128});p)
                value=normalized(expressionPolynomialToCollectedExpr(*p,variable_,builtins_,mathematics_,angles_));
        }
        if ((!isHead(value,builtins_,BuiltinId::Sin) && !isHead(value,builtins_,BuiltinId::Cos))
            || value.asCall().arguments.size()!=1) return value;
        Expr phase=physicalPhase(value.asCall().arguments[0]);
        auto id=isHead(value,builtins_,BuiltinId::Sin) ? BuiltinId::Sin:BuiltinId::Cos;
        bool negative=false;
        if (const auto p=toExpressionPolynomial(phase,variable_,builtins_,mathematics_,angles_,{1,32});p) {
            const Expr halfPi=over(pi(mathematics_),integer(2));
            std::optional<Rational> shift=isZero(p->coefficient(0)) ? std::optional<Rational>{Rational{}}
                : PrimitiveIdentityProof{builtins_}.factor(p->coefficient(0),halfPi);
            Expr core=times({p->coefficient(1),Expr{variable_}});
            if (!shift || !shift->isInteger()) {
                for (const auto& anchor:phaseAnchors_) {
                    const auto direction=PrimitiveIdentityProof{builtins_}.factor(p->coefficient(1),anchor.first);
                    if (!direction || (*direction!=Rational{BigInt{1}} && *direction!=Rational{BigInt{-1}})) continue;
                    const Expr offset=minus(p->coefficient(0),times({rational(*direction),anchor.second}));
                    shift=isZero(offset) ? std::optional<Rational>{Rational{}}
                        : PrimitiveIdentityProof{builtins_}.factor(offset,halfPi);
                    if (!shift || !shift->isInteger()) continue;
                    core=times({rational(*direction),plus({times({anchor.first,Expr{variable_}}),anchor.second})});
                    break;
                }
            }
            if (shift && shift->isInteger()) {
                const auto turn=*numeric::tryToUint64((shift->numerator()%BigInt{4}+BigInt{4})%BigInt{4});
                phase=std::move(core);
                if (turn==1 || turn==3) id=id==BuiltinId::Sin ? BuiltinId::Cos:BuiltinId::Sin;
                negative=isHead(value,builtins_,BuiltinId::Sin) ? turn>=2 : turn==1 || turn==2;
            }
            else if (!isZero(p->coefficient(1)) && phaseAnchors_.size()<16)
                phaseAnchors_.emplace_back(p->coefficient(1),p->coefficient(0));
        }
        if (isHead(phase,builtins_,BuiltinId::Negate) && phase.asCall().arguments.size()==1) {
            phase=phase.asCall().arguments[0];
            if (id==BuiltinId::Sin) negative=!negative;
        }
        else if (const auto p=toExpressionPolynomial(phase,variable_,builtins_,mathematics_,angles_,{1,32});
            p && isZero(p->coefficient(0)) && relation(mathematics::RelationKind::Less,p->coefficient(1),integer(0))) {
            phase=normalized(call(builtins_,BuiltinId::Negate,{phase}));
            if (id==BuiltinId::Sin) negative=!negative;
        }
        Expr argument=angles_.defaultUnit()==mathematics::AngleUnit::Radian ? phase
            : call(builtins_,BuiltinId::UnitApplied,{phase,Expr{std::string{"Rad"}}});
        Expr result=normalized(call(builtins_,id,{std::move(argument)}));
        return negative ? normalized(call(builtins_,BuiltinId::Negate,{result})):result;
    }

    // 不透明な函数・大きい冪を形式的原子へ置き，有限の有理恒等式だけを簡約する。
    [[nodiscard]] std::optional<Expr> paired(const Expr& source, const Expr& reflected) {
        auto mask=[&](auto&& self,const Expr& value,std::size_t depth)->std::optional<Expr> {
            if (++algebraNodes_>512 || depth>32) return std::nullopt;
            bool arithmetic=false;
            if (value.isCall()) {
                arithmetic=isHead(value,builtins_,BuiltinId::Add) || isHead(value,builtins_,BuiltinId::Subtract)
                    || isHead(value,builtins_,BuiltinId::Multiply) || isHead(value,builtins_,BuiltinId::Divide)
                    || isHead(value,builtins_,BuiltinId::Negate);
                if (isHead(value,builtins_,BuiltinId::Power) && value.asCall().arguments.size()==2) {
                    const auto e=expression::exact::realRational(value.asCall().arguments[1]);
                    arithmetic=e && e->isInteger() && e->numerator().abs()<=BigInt{8};
                }
                if (arithmetic) {
                    std::vector<Expr> args;
                    for (const auto& child:value.asCall().arguments) {
                        auto next=self(self,child,depth+1);if (!next) return std::nullopt;
                        args.push_back(std::move(*next));
                    }
                    return Expr::rebuildCall(value.asCall(),std::move(args));
                }
            }
            if (!value.isCall()) return value;
            auto found=std::find(atoms_.begin(),atoms_.end(),value);
            if (found==atoms_.end()) {
                if (atoms_.size()==32) return std::nullopt;
                atoms_.push_back(value);found=atoms_.end()-1;
            }
            return Expr{temporarySymbols_.intern("$ReflectionAtom"+std::to_string(found-atoms_.begin()))};
        };
        const auto left=mask(mask,source,0),right=mask(mask,reflected,0);
        if (!left || !right) return std::nullopt;
        const Expr sum=call(builtins_,BuiltinId::Add,{*left,*right});
        if (PrimitiveIdentityProof{builtins_}.zero(sum)) return integer(0);
        if (const auto constant=PrimitiveIdentityProof{builtins_}.factor(sum,integer(1))) return rational(*constant);
        auto proofContext=context_;
        proofContext.assumeExpressionsDefined=true; // 採用前に元の区間の定義性を別に確認する。
        Expr combined=sum;
        if (isHead(*left,builtins_,BuiltinId::Divide) && isHead(*right,builtins_,BuiltinId::Divide)
            && left->asCall().arguments.size()==2 && right->asCall().arguments.size()==2
            && left->asCall().arguments[1]==right->asCall().arguments[1]) {
            const auto numerator=expandExpressionDetailed(call(builtins_,BuiltinId::Add,
                {left->asCall().arguments[0],right->asCall().arguments[0]}),builtins_,mathematics_,angles_,{128});
            if (numerator.heldForResourceLimit) return std::nullopt;
            combined=call(builtins_,BuiltinId::Divide,{simplification::fullSimplify(numerator.expression,proofContext,
                simplification::FullSimplificationOptions{8}),left->asCall().arguments[1]});
        }
        const auto expanded=expandExpressionDetailed(combined,builtins_,mathematics_,angles_,{128});
        if (expanded.heldForResourceLimit) return std::nullopt;
        Expr result=simplification::fullSimplify(expanded.expression,proofContext,
            simplification::FullSimplificationOptions{8});
        for (std::size_t i=0;i<atoms_.size();++i)
            result=substituteSymbol(result,temporarySymbols_.intern("$ReflectionAtom"+std::to_string(i)),atoms_[i]);
        return normalized(std::move(result));
    }

    [[nodiscard]] bool continuous(const Expr& value, std::size_t depth=0) {
        if (++domainNodes_>512 || depth>32) return false;
        const auto shared=realRegularityOnInterval(value,variable_,lower_,upper_,builtins_,mathematics_,angles_,
            context_.assumptions).orders[0];
        if (shared==mathematics::TruthValue::True) return true;
        if (shared==mathematics::TruthValue::False) return false;
        if (!value.isCall()) return knowledge_.facts(value).isProvablyReal()
            && domainConditionsProven(value,builtins_,mathematics_,context_.assumptions);
        const auto& args=value.asCall().arguments;
        if (isHead(value,builtins_,BuiltinId::Power) && args.size()==2) {
            if (!continuous(args[0],depth+1) || containsVariable(args[1],variable_)
                || !knowledge_.facts(args[1]).isProvablyReal()
                || !domainConditionsProven(args[1],builtins_,mathematics_,context_.assumptions)) return false;
            return positive(args[0],true,depth+1)
                || (relation(mathematics::RelationKind::Greater,args[1],integer(0)) && positive(args[0],false,depth+1));
        }
        if (isHead(value,builtins_,BuiltinId::UnitApplied) && args.size()==2)
            return continuous(args[0],depth+1);
        if (isHead(value,builtins_,BuiltinId::Sqrt) && args.size()==1)
            return continuous(args[0],depth+1) && positive(args[0],false,depth+1);
        const bool arithmetic=isHead(value,builtins_,BuiltinId::Add) || isHead(value,builtins_,BuiltinId::Subtract)
            || isHead(value,builtins_,BuiltinId::Multiply) || isHead(value,builtins_,BuiltinId::Negate)
            || isHead(value,builtins_,BuiltinId::Divide);
        const bool entire=isHead(value,builtins_,BuiltinId::Sin) || isHead(value,builtins_,BuiltinId::Cos)
            || isHead(value,builtins_,BuiltinId::Exp) || isHead(value,builtins_,BuiltinId::Sinh)
            || isHead(value,builtins_,BuiltinId::Cosh) || isHead(value,builtins_,BuiltinId::Abs);
        const bool logarithm=isHead(value,builtins_,BuiltinId::Log) && args.size()==1;
        if (!arithmetic && !entire && !logarithm) return false;
        for (const auto& child:args) if (!continuous(child,depth+1)) return false;
        if (isHead(value,builtins_,BuiltinId::Divide))
            return args.size()==2 && (relation(mathematics::RelationKind::NotEqual,args[1],integer(0))
                || positive(args[1],true,depth+1));
        return !logarithm || positive(args[0],true,depth+1);
    }

private:
    [[nodiscard]] bool positive(const Expr& value,bool strict,std::size_t depth) {
        if (++signNodes_>512 || depth>32) return false;
        const auto kind=strict ? mathematics::RelationKind::Greater:mathematics::RelationKind::GreaterEqual;
        if (relation(kind,value,integer(0))) return true;
        if (const auto p=toExpressionPolynomial(value,variable_,builtins_,mathematics_,angles_,{1,32});p) {
            if (relation(kind,normalized(substituteSymbol(value,variable_,lower_)),integer(0))
                && relation(kind,normalized(substituteSymbol(value,variable_,upper_)),integer(0))) return true;
        }
        if (toRationalPolynomial(value,variable_,builtins_,{16,128})
            && realRegularityOnInterval(call(builtins_,BuiltinId::Log,{value}),variable_,lower_,upper_,builtins_,
                mathematics_,angles_,context_.assumptions).orders[0]==mathematics::TruthValue::True) return true;
        if (!value.isCall()) return false;
        const auto& args=value.asCall().arguments;
        if (isHead(value,builtins_,BuiltinId::Exp) && args.size()==1)
            return knowledge_.facts(args[0]).isProvablyReal();
        if (isHead(value,builtins_,BuiltinId::Abs) && args.size()==1 && !strict) return true;
        if (isHead(value,builtins_,BuiltinId::Sqrt) && args.size()==1)
            return positive(args[0],strict,depth+1);
        if (isHead(value,builtins_,BuiltinId::Power) && args.size()==2
            && !containsVariable(args[1],variable_) && knowledge_.facts(args[1]).isProvablyReal()) {
            if (positive(args[0],true,depth+1)) return true;
            if (!relation(mathematics::RelationKind::Greater,args[1],integer(0))) return false;
            const auto e=expression::exact::realRational(args[1]);
            if (!strict && e && e->isInteger() && (e->numerator()%BigInt{2}).isZero()
                && knowledge_.facts(args[0]).isProvablyReal()) return true;
            return !strict && positive(args[0],false,depth+1);
        }
        if (isHead(value,builtins_,BuiltinId::Multiply)) {
            for (const auto& child:args) if (!positive(child,strict,depth+1)) return false;
            return !args.empty();
        }
        if (isHead(value,builtins_,BuiltinId::Add)) {
            bool oneStrict=false;
            for (const auto& child:args) {
                if (!positive(child,false,depth+1)) return false;
                oneStrict|=positive(child,true,depth+1);
            }
            if (!strict || oneStrict) return !args.empty();
            std::vector<Expr> generators;
            for (const auto& child:args) {
                Expr base=child;
                if (isHead(base,builtins_,BuiltinId::Power) && base.asCall().arguments.size()==2
                    && !containsVariable(base.asCall().arguments[1],variable_)
                    && relation(mathematics::RelationKind::Greater,base.asCall().arguments[1],integer(0)))
                    base=base.asCall().arguments[0];
                else if (isHead(base,builtins_,BuiltinId::Sqrt) && base.asCall().arguments.size()==1)
                    base=base.asCall().arguments[0];
                else if (!isHead(base,builtins_,BuiltinId::Sin) && !isHead(base,builtins_,BuiltinId::Cos)) return false;
                generators.push_back(std::move(base));
            }
            // 非負な冪の和は，基底が同時に0にならなければ正である。
            const Expr sum=plus(generators);
            if (relation(mathematics::RelationKind::Greater,sum,integer(0))) return true;
            if (generators.size()==2 && complementary(generators[0],generators[1])) return true;
            return sum!=value && positive(sum,true,depth+1);
        }
        if ((isHead(value,builtins_,BuiltinId::Sin) || isHead(value,builtins_,BuiltinId::Cos)) && args.size()==1) {
            const Expr phase=physicalPhase(args[0]);
            const auto p=toExpressionPolynomial(phase,variable_,builtins_,mathematics_,angles_,{1,32});
            if (!p || !knowledge_.facts(phase).isProvablyReal()) return false;
            Expr low=normalized(substituteSymbol(phase,variable_,lower_));
            Expr high=normalized(substituteSymbol(phase,variable_,upper_));
            if (relation(mathematics::RelationKind::LessEqual,high,low)) std::swap(low,high);
            else if (!relation(mathematics::RelationKind::LessEqual,low,high)) return false;
            const bool sine=isHead(value,builtins_,BuiltinId::Sin);
            const Expr a=sine ? integer(0):over(normalized(call(builtins_,BuiltinId::Negate,{pi(mathematics_)})),integer(2));
            const Expr b=sine ? pi(mathematics_):over(pi(mathematics_),integer(2));
            const auto compare=strict ? mathematics::RelationKind::Less:mathematics::RelationKind::LessEqual;
            return relation(compare,a,low) && relation(compare,high,b);
        }
        return false;
    }
    [[nodiscard]] bool complementary(const Expr& left,const Expr& right) const {
        const bool pair=(isHead(left,builtins_,BuiltinId::Sin) && isHead(right,builtins_,BuiltinId::Cos))
            || (isHead(left,builtins_,BuiltinId::Cos) && isHead(right,builtins_,BuiltinId::Sin));
        if (!pair || left.asCall().arguments.size()!=1 || right.asCall().arguments.size()!=1) return false;
        const Expr a=physicalPhase(left.asCall().arguments[0]),b=physicalPhase(right.asCall().arguments[0]);
        return a==b && knowledge_.facts(a).isProvablyReal();
    }
    const expression::Symbol& variable_;Expr lower_,upper_;
    const evaluation::BuiltinRegistry& builtins_;const mathematics::MathRegistry& mathematics_;
    const mathematics::AngleSemantics& angles_;simplification::SimplificationContext context_;
    mathematics::KnowledgeContext knowledge_;symbols::SymbolTable temporarySymbols_;std::vector<Expr> atoms_;
    std::vector<std::pair<Expr,Expr>> phaseAnchors_;
    std::size_t normalizationNodes_=0,algebraNodes_=0,domainNodes_=0,signNodes_=0;
};

thread_local bool activeDefiniteReflection=false;
class DefiniteReflectionScope final {
public:
    DefiniteReflectionScope():previous_(std::exchange(activeDefiniteReflection,true)) {}
    ~DefiniteReflectionScope() {activeDefiniteReflection=previous_;}
private:bool previous_;
};

[[nodiscard]] std::optional<Expr> tryDefiniteReflection(
    const Expr& source,const expression::Symbol& variable,const Expr& lower,const Expr& upper,
    const evaluation::BuiltinRegistry& builtins,const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,const expression::Symbol& infinity,
    const mathematics::AssumptionSet& assumptions) {
    if (activeDefiniteReflection || !containsVariable(source,variable) || containsNonFiniteValue(lower)
        || containsNonFiniteValue(upper) || containsVariable(lower,variable) || containsVariable(upper,variable)) return std::nullopt;
    const auto size=[&](auto&& self,const Expr& value)->std::size_t {
        std::size_t result=1;
        if (value.isCall()) for (const auto& child:value.asCall().arguments) {
            result+=self(self,child);if (result>128) return result;
        }
        return result;
    };
    if (size(size,source)>128) return std::nullopt;
    const auto path=realPathAssumptions(assumptions,variable);
    DefiniteReflectionContext proof{variable,lower,upper,builtins,mathematics,angles,path};
    if (!boundsAreProvablyReal(lower,upper,builtins,mathematics,path)
        || !domainConditionsProven(lower,builtins,mathematics,path)
        || !domainConditionsProven(upper,builtins,mathematics,path)) return std::nullopt;
    if (!proof.relation(mathematics::RelationKind::Less,lower,upper)) {
        if (!proof.relation(mathematics::RelationKind::Less,upper,lower)) return std::nullopt;
        const auto result=tryDefiniteReflection(source,variable,upper,lower,builtins,mathematics,angles,infinity,path);
        return result ? std::optional<Expr>{proof.times({integer(-1),*result})}:std::nullopt;
    }
    const auto original=proof.normalizeTrig(source);
    const auto reflected=proof.normalizeTrig(substituteSymbol(source,variable,proof.minus(proof.plus({lower,upper}),Expr{variable})));
    if (!original || !reflected) return std::nullopt;
    const auto pair=proof.paired(*original,*reflected);
    if (!pair) return std::nullopt;
    const bool constant=!containsVariable(*pair,variable);
    const bool even=*original==*reflected;
    const auto occurrences=[&](auto&& self,const Expr& value)->std::size_t {
        if (value.isSymbol()) return value.asSymbol().sameIdentity(variable) ? 1:0;
        std::size_t result=0;
        if (value.isCall()) for (const auto& child:value.asCall().arguments) result+=self(self,child);
        return result;
    };
    const bool reduced=occurrences(occurrences,*pair)<occurrences(occurrences,*original)
        && size(size,*pair)<=128;
    if (!constant && !even && !reduced) return std::nullopt;
    if (!proof.continuous(source)) return std::nullopt;
    evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::IntegrationCandidate);
    if (constant) return proof.over(proof.times({proof.minus(upper,lower),*pair}),integer(2));
    const DefiniteReflectionScope scope;
    Expr value=even ? integrateExpression(source,variable,proof.over(proof.plus({lower,upper}),integer(2)),upper,
            builtins,mathematics,angles,infinity,path)
        : integrateExpression(*pair,variable,lower,upper,builtins,mathematics,angles,infinity,path);
    if (containsHead(value,builtins,BuiltinId::SymbolicIntegral) || containsHead(value,builtins,BuiltinId::Limit)
        || containsNonFiniteValue(value)) return std::nullopt;
    return even ? proof.times({integer(2),value}):proof.over(value,integer(2));
}

// 有限の証明で閉じる定積分族。Unknownを成功へ読み替えない。
class DefiniteExtensionScope final {
public:
    explicit DefiniteExtensionScope(bool& flag):flag_(flag),previous_(std::exchange(flag,true)) {}
    ~DefiniteExtensionScope() {flag_=previous_;}
private: bool& flag_;bool previous_;
};

[[nodiscard]] BigInt rationalFloor(const Rational& value) {
    BigInt result=value.numerator()/value.denominator();
    if (value.numerator().isNegative() && !(value.numerator()%value.denominator()).isZero()) result-=BigInt{1};
    return result;
}

[[nodiscard]] std::optional<std::pair<BigInt,BigInt>> certifiedFloors(
    const Expr& source,const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,const mathematics::AngleSemantics& angles) {
    if (const auto q=expression::exact::realRational(source)) return std::pair{rationalFloor(*q),rationalFloor(*q)};
    try {
        const auto value=CertifiedEvaluator{builtins,mathematics,angles}.enclose(source,192);
        if (!value || !value->isReal()) return std::nullopt;
        return std::pair{rationalFloor(value->asReal().lower().toRational()),rationalFloor(value->asReal().upper().toRational())};
    }
    catch (const approximation::PrecisionInsufficient&) {return std::nullopt;}
    catch (const approximation::CertifiedBackendUnsupported&) {return std::nullopt;}
}

[[nodiscard]] bool closedFiniteIntegralValue(const Expr& value,const evaluation::BuiltinRegistry& builtins) {
    return !containsHead(value,builtins,BuiltinId::SymbolicIntegral)
        && !containsHead(value,builtins,BuiltinId::Limit) && !containsNonFiniteValue(value);
}

[[nodiscard]] Expr finiteBetaValue(const Expr& a,const Expr& b,
    const evaluation::BuiltinRegistry& builtins,const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,const mathematics::AssumptionSet& assumptions = {}) {
    // 正の半整数のBetaは有限積でexactに計算し，既存の整数Wallis表示を保つ。
    const auto gammaCoefficient=[](const Expr& argument)->std::optional<std::pair<Rational,bool>> {
        const auto value=expression::exact::realRational(argument);
        if (!value || *value<=Rational{}) return std::nullopt;
        const Rational twice=*value*Rational{BigInt{2}};
        if (!twice.isInteger()) return std::nullopt;
        const auto count=numeric::tryToUint64(twice.numerator());
        if (!count || *count>256) return std::nullopt;
        const bool half=*count%2;Rational coefficient{BigInt{1}};
        for (std::uint64_t k=half ? 1:2;k+2<=*count;k+=2) coefficient*=Rational{BigInt::fromUnsigned(k),BigInt{2}};
        return std::pair{coefficient,half};
    };
    const auto left=gammaCoefficient(a),right=gammaCoefficient(b),sum=gammaCoefficient(add(builtins,mathematics,angles,{a,b}));
    if (left && right && sum) {
        const Rational factor=left->first*right->first/sum->first;
        return left->second && right->second ? multiply(builtins,mathematics,angles,{rational(factor),pi(mathematics)}):rational(factor);
    }
    const mathematics::KnowledgeContext knowledge{builtins,mathematics,assumptions};
    const auto normalized=[&](const Expr& value) {return simplification::Simplifier{}.simplify(value,simplification::SimplificationContext{builtins,mathematics,angles,assumptions});};
    const auto shifted=[&](const Expr& value)->std::pair<Expr,std::uint64_t> {
        std::vector<expression::Symbol> variables;
        const auto collect=[&](auto&& self,const Expr& term,std::size_t depth)->void {
            if (depth>16 || variables.size()>16) return;
            if (term.isSymbol() && !mathematics.findConstant(term.asSymbol()) && std::find(variables.begin(),variables.end(),term.asSymbol())==variables.end()) variables.push_back(term.asSymbol());
            else if (term.isCall()) for (const auto& arg:term.asCall().arguments) self(self,arg,depth+1);
        };
        collect(collect,value,0);
        for (const auto& symbol:variables) {
            const auto affine=toExpressionPolynomial(value,symbol,builtins,mathematics,angles,{1,128});if (!affine || affine->degree()!=1) continue;
            const auto offset=expression::exact::realRational(affine->coefficient(0));if (!offset || *offset<Rational{BigInt{1}}) continue;
            const auto amount=numeric::tryToUint64(offset->numerator()/offset->denominator());if (!amount || *amount>16) continue;
            const auto remainder=*offset-Rational{BigInt::fromUnsigned(*amount)};
            Expr base=normalized(expressionPolynomialToCollectedExpr(ExpressionPolynomial{{rational(remainder),affine->coefficient(1)}},symbol,builtins,mathematics,angles));
            if (const auto rate=expression::exact::realRational(affine->coefficient(1))) {
                const auto denominator=rate->denominator()/numeric::gcd(rate->denominator(),remainder.denominator())*remainder.denominator();
                base=normalized(call(builtins,BuiltinId::Divide,{call(builtins,BuiltinId::Add,{call(builtins,BuiltinId::Multiply,{Expr{Number{rate->numerator()*(denominator/rate->denominator())}},Expr{symbol}}),Expr{Number{remainder.numerator()*(denominator/remainder.denominator())}}}),Expr{Number{denominator}}}));
            }
            if (knowledge.prove(mathematics::relation(mathematics::RelationKind::Greater,base,integer(0)))==mathematics::TruthValue::True) return {base,*amount};
        }
        return {value,0};
    };
    const auto [baseA,shiftA]=shifted(a);const auto [baseB,shiftB]=shifted(b);
    if (shiftA+shiftB>0 && shiftA+shiftB<=16
        && knowledge.prove(mathematics::relation(mathematics::RelationKind::Greater,baseA,integer(0)))==mathematics::TruthValue::True
        && knowledge.prove(mathematics::relation(mathematics::RelationKind::Greater,baseB,integer(0)))==mathematics::TruthValue::True) {
        std::vector<Expr> numerator,denominator;
        for (std::uint64_t k=0;k<shiftA;++k) numerator.push_back(normalized(call(builtins,BuiltinId::Add,{baseA,Expr{Number{BigInt::fromUnsigned(k)}}})));
        for (std::uint64_t k=0;k<shiftB;++k) numerator.push_back(normalized(call(builtins,BuiltinId::Add,{baseB,Expr{Number{BigInt::fromUnsigned(k)}}})));
        for (std::uint64_t k=0;k<shiftA+shiftB;++k) denominator.push_back(normalized(call(builtins,BuiltinId::Add,{baseA,baseB,Expr{Number{BigInt::fromUnsigned(k)}}})));
        Expr coefficient=normalized(call(builtins,BuiltinId::Divide,{normalized(call(builtins,BuiltinId::Multiply,std::move(numerator))),normalized(call(builtins,BuiltinId::Multiply,std::move(denominator)))}));
        for (const auto& predicate:assumptions.predicates()) if (const auto* order=std::get_if<mathematics::RelationPredicate>(&predicate))
            for (const auto& side:{order->lhs,order->rhs}) if (side.isSymbol()) if (const auto reduced=normalizeRationalExpression(coefficient,side.asSymbol(),builtins,mathematics,angles)) coefficient=normalized(*reduced);
        return normalized(call(builtins,BuiltinId::Multiply,{coefficient,call(builtins,BuiltinId::Beta,{baseA,baseB})}));
    }
    const auto positiveA=expression::exact::realRational(a),positiveB=expression::exact::realRational(b);
    if (positiveA && positiveB && *positiveA>Rational{} && *positiveB>*positiveA)
        return call(builtins,BuiltinId::Beta,{b,a});
    return call(builtins,BuiltinId::Beta,{a,b});
}

class FiniteIntegralPartition final {
public:
    FiniteIntegralPartition(const expression::Symbol& variable,const Expr& lower,const Expr& upper,
        const evaluation::BuiltinRegistry& builtins,const mathematics::MathRegistry& mathematics,
        const mathematics::AngleSemantics& angles,const mathematics::AssumptionSet& assumptions)
        :variable_(variable),lower_(lower),upper_(upper),builtins_(builtins),mathematics_(mathematics),angles_(angles),
         assumptions_(assumptions),proof_(variable,lower,upper,builtins,mathematics,angles,assumptions),cuts_{lower,upper} {}
    [[nodiscard]] const std::vector<Expr>& cuts() const {return cuts_;}
    [[nodiscard]] bool addCut(Expr point) {
        point=proof_.normalized(std::move(point));
        for (const auto& cut:cuts_) if (proof_.relation(mathematics::RelationKind::Equal,point,cut)) return true;
        if (proof_.relation(mathematics::RelationKind::Less,point,lower_)
            || proof_.relation(mathematics::RelationKind::Greater,point,upper_)) return true;
        if (!proof_.relation(mathematics::RelationKind::Greater,point,lower_)
            || !proof_.relation(mathematics::RelationKind::Less,point,upper_) || cuts_.size()>=34) return false;
        for (auto i=cuts_.begin();i!=cuts_.end();++i) {
            if (proof_.relation(mathematics::RelationKind::Less,point,*i)) {cuts_.insert(i,std::move(point));return true;}
            if (!proof_.relation(mathematics::RelationKind::Greater,point,*i)) return false;
        }
        return false;
    }
    // 全零点を列挙できる族だけを使う。数値の符号標本で零点を推測しない。
    [[nodiscard]] bool roots(const Expr& source) {
        if (!containsVariable(source,variable_)) return domainConditionsProven(source,builtins_,mathematics_,assumptions_);
        if (const auto p=toExpressionPolynomial(source,variable_,builtins_,mathematics_,angles_,{1,32});p) {
            if (p->degree()==0) return domainConditionsProven(source,builtins_,mathematics_,assumptions_);
            if (!proof_.relation(mathematics::RelationKind::NotEqual,p->coefficient(1),integer(0))) return false;
            const Expr point=proof_.over(proof_.times({integer(-1),p->coefficient(0)}),p->coefficient(1));
            return mathematics::KnowledgeContext{builtins_,mathematics_,assumptions_}.facts(point).isProvablyReal() && addCut(point);
        }
        if (const auto p=toRationalPolynomial(source,variable_,builtins_,{16,128});p) {
            if (p->degree()==2) {
                const auto a=p->coefficient(2),b=p->coefficient(1),c=p->coefficient(0);
                const auto d=b*b-Rational{BigInt{4}}*a*c;
                if (d<Rational{}) return true;
                const Expr root=proof_.normalized(call(builtins_,BuiltinId::Sqrt,{rational(d)}));
                const Expr center=proof_.over(rational(-b),rational(Rational{BigInt{2}}*a));
                const Expr radius=proof_.over(root,rational(Rational{BigInt{2}}*a));
                return addCut(proof_.minus(center,radius)) && addCut(proof_.plus({center,radius}));
            }
            const auto values=detail::rationalCaseRoots(*p);
            if (!values) return false;
            for (const auto& value:*values) if (!addCut(rational(value))) return false;
            return true;
        }
        if ((isHead(source,builtins_,BuiltinId::Sin) || isHead(source,builtins_,BuiltinId::Cos))
            && source.asCall().arguments.size()==1) {
            const auto phase=toExpressionPolynomial(proof_.physicalPhase(source.asCall().arguments[0]),variable_,
                builtins_,mathematics_,angles_,{1,32});
            if (!phase || phase->degree()!=1 || !proof_.relation(mathematics::RelationKind::NotEqual,phase->coefficient(1),integer(0))) return false;
            const Expr offset=isHead(source,builtins_,BuiltinId::Cos) ? proof_.over(pi(mathematics_),integer(2)):integer(0);
            const auto index=[&](const Expr& endpoint)->std::optional<std::pair<BigInt,BigInt>> {
                const Expr value=proof_.minus(proof_.plus({proof_.times({phase->coefficient(1),endpoint}),phase->coefficient(0)}),offset);
                if (isZero(value)) return std::pair{BigInt{},BigInt{}};
                if (const auto q=PrimitiveIdentityProof{builtins_}.factor(value,pi(mathematics_))) return std::pair{rationalFloor(*q),rationalFloor(*q)};
                return certifiedFloors(proof_.over(value,pi(mathematics_)),builtins_,mathematics_,angles_);
            };
            const auto lo=index(lower_),hi=index(upper_);
            if (!lo || !hi) return false;
            const BigInt from=std::min(lo->first,hi->first)-BigInt{1},to=std::max(lo->second,hi->second)+BigInt{1};
            if (to-from>BigInt{34}) return false;
            for (BigInt k=from;k<=to;k+=BigInt{1})
                if (!addCut(proof_.over(proof_.minus(proof_.plus({proof_.times({Expr{Number{k}},pi(mathematics_)}),offset}),phase->coefficient(0)),phase->coefficient(1)))) return false;
            return true;
        }
        return false;
    }
    [[nodiscard]] bool conditionCuts(const Expr& condition,std::size_t depth=0) {
        if (depth>32) return false;
        if (!containsVariable(condition,variable_)) return true;
        if (!condition.isCall()) return false;
        const auto* head=builtins_.find(condition.asCall().head);if (!head) return false;
        const auto& a=condition.asCall().arguments;
        if (head->id==BuiltinId::LogicalAnd) {
            for (const auto& child:a) if (!conditionCuts(child,depth+1)) return false;
            return true;
        }
        if (a.size()!=2 || !relationKind(head->id)) return false;
        return roots(proof_.minus(a[0],a[1]));
    }
    [[nodiscard]] bool collect(const Expr& source,std::size_t depth=0) {
        if (++nodes_>2048 || depth>32) return false;
        if (!source.isCall()) return true;
        if (isHead(source,builtins_,BuiltinId::Cases)) {
            for (const auto& item:source.asCall().arguments) {
                const auto branch=detail::caseBranchView(item,builtins_);
                if (!branch || (branch->condition && !conditionCuts(*branch->condition,depth+1))) return false;
                // 枝の値は実際に選ばれるセルでだけ調べる。
                if (!branch->condition) break;
            }
            return true;
        }
        if (isHead(source,builtins_,BuiltinId::Abs) && source.asCall().arguments.size()==1)
            return roots(source.asCall().arguments[0]) && collect(source.asCall().arguments[0],depth+1);
        for (const auto& child:source.asCall().arguments) if (!collect(child,depth+1)) return false;
        return true;
    }
    [[nodiscard]] std::optional<bool> predicate(const Expr& source,const Expr& point,std::size_t depth=0) {
        if (depth>32) return std::nullopt;
        const Expr value=proof_.normalized(substituteSymbol(source,variable_,point));
        if (value.isBoolean()) return value.asBoolean();
        if (!value.isCall()) return std::nullopt;
        const auto* head=builtins_.find(value.asCall().head);if (!head) return std::nullopt;
        const auto& a=value.asCall().arguments;
        if (head->id==BuiltinId::LogicalAnd) {
            const bool andOp=head->id==BuiltinId::LogicalAnd;bool unknown=false;
            for (const auto& child:a) {const auto result=predicate(child,point,depth+1);if (!result) unknown=true;else if (*result!=andOp) return !andOp;}
            return unknown ? std::nullopt:std::optional<bool>{andOp};
        }
        const auto kind=relationKind(head->id);if (!kind || a.size()!=2) return std::nullopt;
        if (proof_.relation(*kind,a[0],a[1])) return true;
        mathematics::RelationKind opposite=mathematics::RelationKind::NotEqual;
        switch (*kind) {
        case mathematics::RelationKind::Equal:break;
        case mathematics::RelationKind::NotEqual:opposite=mathematics::RelationKind::Equal;break;
        case mathematics::RelationKind::Less:opposite=mathematics::RelationKind::GreaterEqual;break;
        case mathematics::RelationKind::LessEqual:opposite=mathematics::RelationKind::Greater;break;
        case mathematics::RelationKind::Greater:opposite=mathematics::RelationKind::LessEqual;break;
        case mathematics::RelationKind::GreaterEqual:opposite=mathematics::RelationKind::Less;break;
        }
        if (proof_.relation(opposite,a[0],a[1])) return false;
        return std::nullopt;
    }
    [[nodiscard]] std::optional<Expr> selected(const Expr& source,const Expr& point,std::size_t depth=0) {
        if (++selectionNodes_>4096 || depth>32) return std::nullopt;
        if (!source.isCall()) return source;
        if (isHead(source,builtins_,BuiltinId::Cases)) {
            for (const auto& item:source.asCall().arguments) {
                const auto branch=detail::caseBranchView(item,builtins_);if (!branch) return std::nullopt;
                const auto use=branch->condition ? predicate(*branch->condition,point):std::optional<bool>{true};
                if (!use) return std::nullopt;
                if (*use) return selected(*branch->value,point,depth+1);
            }
            return std::nullopt;
        }
        if (isHead(source,builtins_,BuiltinId::Abs) && source.asCall().arguments.size()==1) {
            auto child=selected(source.asCall().arguments[0],point,depth+1);if (!child) return std::nullopt;
            const Expr at=proof_.normalized(substituteSymbol(*child,variable_,point));
            if (proof_.relation(mathematics::RelationKind::GreaterEqual,at,integer(0))) return child;
            if (proof_.relation(mathematics::RelationKind::Less,at,integer(0))) return proof_.times({integer(-1),*child});
            return std::nullopt;
        }
        std::vector<Expr> args;
        for (const auto& child:source.asCall().arguments) {auto value=selected(child,point,depth+1);if (!value) return std::nullopt;args.push_back(std::move(*value));}
        // 区分を除く間は定義域の穴を消す正規化を行わない。
        return Expr::rebuildCall(source.asCall(),std::move(args));
    }
private:
    [[nodiscard]] static std::optional<mathematics::RelationKind> relationKind(BuiltinId id) {
        switch (id) {
        case BuiltinId::Equal:return mathematics::RelationKind::Equal;
        case BuiltinId::NotEqual:return mathematics::RelationKind::NotEqual;
        case BuiltinId::Less:return mathematics::RelationKind::Less;
        case BuiltinId::LessEqual:return mathematics::RelationKind::LessEqual;
        case BuiltinId::Greater:return mathematics::RelationKind::Greater;
        case BuiltinId::GreaterEqual:return mathematics::RelationKind::GreaterEqual;
        default:return std::nullopt;
        }
    }
    const expression::Symbol& variable_;Expr lower_,upper_;
    const evaluation::BuiltinRegistry& builtins_;const mathematics::MathRegistry& mathematics_;
    const mathematics::AngleSemantics& angles_;const mathematics::AssumptionSet& assumptions_;
    DefiniteReflectionContext proof_;std::vector<Expr> cuts_;std::size_t nodes_=0,selectionNodes_=0;
};

thread_local bool activeFinitePartition=false;
[[nodiscard]] std::optional<Expr> tryBoundedPiecewiseIntegral(
    const Expr& source,const expression::Symbol& variable,const Expr& lower,const Expr& upper,
    const evaluation::BuiltinRegistry& builtins,const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,const expression::Symbol& infinity,const mathematics::AssumptionSet& assumptions) {
    if (activeFinitePartition || containsNonFiniteValue(lower) || containsNonFiniteValue(upper)
        || (!containsHead(source,builtins,BuiltinId::Cases) && !containsHead(source,builtins,BuiltinId::Abs))) return std::nullopt;
    DefiniteReflectionContext proof{variable,lower,upper,builtins,mathematics,angles,assumptions};
    if (!boundsAreProvablyReal(lower,upper,builtins,mathematics,assumptions)
        || !proof.relation(mathematics::RelationKind::Less,lower,upper)) return std::nullopt;
    FiniteIntegralPartition partition{variable,lower,upper,builtins,mathematics,angles,assumptions};
    if (!partition.collect(source)) return std::nullopt;
    // 選択枝内の境界を追加してから全セルを再構成する。未選択枝は評価しない。
    bool stable=false;
    for (std::size_t pass=0;pass<8 && !stable;++pass) {
        const auto cuts=partition.cuts();
        for (std::size_t i=1;i<cuts.size();++i) {
            const auto value=partition.selected(source,proof.over(proof.plus({cuts[i-1],cuts[i]}),integer(2)));
            if (!value || !partition.collect(*value)) return std::nullopt;
        }
        stable=cuts.size()==partition.cuts().size();
    }
    if (!stable) return std::nullopt;
    for (const auto& point:partition.cuts()) {
        const auto value=partition.selected(source,point);if (!value) return std::nullopt;
        const auto defined=detail::rationalCasePointValue(*value,variable,point,builtins,mathematics,angles,assumptions);
        if (!defined || containsNonFiniteValue(*defined)) return std::nullopt;
    }
    const DefiniteExtensionScope scope{activeFinitePartition};std::vector<Expr> values;
    const auto cuts=partition.cuts();
    for (std::size_t i=1;i<cuts.size();++i) {
        const auto value=partition.selected(source,proof.over(proof.plus({cuts[i-1],cuts[i]}),integer(2)));
        if (!value) return std::nullopt;
        const Expr integral=integrateExpression(*value,variable,cuts[i-1],cuts[i],builtins,mathematics,angles,infinity,assumptions);
        if (!closedFiniteIntegralValue(integral,builtins)) return std::nullopt;
        values.push_back(integral);
    }
    return proof.plus(std::move(values));
}

thread_local bool activePeriodicIntegral=false;
[[nodiscard]] std::optional<Expr> tryPeriodicIntegral(
    const Expr& source,const expression::Symbol& variable,const Expr& lower,const Expr& upper,
    const evaluation::BuiltinRegistry& builtins,const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,const expression::Symbol& infinity,const mathematics::AssumptionSet& assumptions) {
    if (activePeriodicIntegral || containsNonFiniteValue(lower) || containsNonFiniteValue(upper)) return std::nullopt;
    DefiniteReflectionContext proof{variable,lower,upper,builtins,mathematics,angles,assumptions};
    if (!boundsAreProvablyReal(lower,upper,builtins,mathematics,assumptions)
        || !proof.relation(mathematics::RelationKind::Less,lower,upper)) return std::nullopt;
    std::vector<Expr> periods;std::size_t nodes=0;
    const auto collect=[&](auto&& self,const Expr& value,std::size_t depth)->bool {
        if (++nodes>128 || depth>32) return false;
        if (isHead(value,builtins,BuiltinId::Cases) || isHead(value,builtins,BuiltinId::CaseBranch)) {
            for (const auto& child:value.asCall().arguments) if (!self(self,child,depth+1)) return false;
            return true;
        }
        if (!containsVariable(value,variable)) return domainConditionsProven(value,builtins,mathematics,assumptions);
        if (!value.isCall()) return false;
        const auto* head=builtins.find(value.asCall().head);if (!head) return false;
        const auto& a=value.asCall().arguments;
        if ((head->id==BuiltinId::Sin || head->id==BuiltinId::Cos || head->id==BuiltinId::Tan
                || head->id==BuiltinId::Cot || head->id==BuiltinId::Sec || head->id==BuiltinId::Csc) && a.size()==1) {
            const auto phase=toExpressionPolynomial(proof.physicalPhase(a[0]),variable,builtins,mathematics,angles,{1,32});
            if (!phase || phase->degree()!=1 || !boundsAreProvablyReal(phase->coefficient(0),phase->coefficient(1),builtins,mathematics,assumptions)) return false;
            Expr rate=phase->coefficient(1);
            if (proof.relation(mathematics::RelationKind::Less,rate,integer(0))) rate=proof.times({integer(-1),rate});
            if (!proof.relation(mathematics::RelationKind::Greater,rate,integer(0)) || periods.size()==16) return false;
            periods.push_back(proof.over(proof.times({integer(2),pi(mathematics)}),rate));return true;
        }
        switch (head->id) {
        case BuiltinId::Add:case BuiltinId::Subtract:case BuiltinId::Multiply:case BuiltinId::Divide:
        case BuiltinId::Negate:case BuiltinId::Power:case BuiltinId::Abs:case BuiltinId::Sqrt:
        case BuiltinId::Exp:case BuiltinId::Log:case BuiltinId::Cases:case BuiltinId::CaseBranch:
        case BuiltinId::Equal:case BuiltinId::NotEqual:case BuiltinId::Less:case BuiltinId::LessEqual:
        case BuiltinId::Greater:case BuiltinId::GreaterEqual:case BuiltinId::LogicalAnd:break;
        default:return false;
        }
        for (const auto& child:a) if (!self(self,child,depth+1)) return false;
        return true;
    };
    if (!collect(collect,source,0) || periods.empty()) return std::nullopt;
    Expr period=periods.front();
    for (const auto& candidate:periods) {
        const auto ratio=PrimitiveIdentityProof{builtins}.factor(period,candidate);if (!ratio || ratio->isZero()) return std::nullopt;
        period=proof.times({period,Expr{Number{ratio->denominator()}}});
    }
    // 半周期は元の式の恒等性を確認したときだけ採用する。
    {
        DefiniteReflectionContext halfProof{variable,lower,upper,builtins,mathematics,angles,assumptions};
        const auto original=halfProof.normalizeTrig(source),shifted=halfProof.normalizeTrig(substituteSymbol(source,variable,proof.plus({Expr{variable},proof.over(period,integer(2))})));
        if (original && shifted && (*original==*shifted || PrimitiveIdentityProof{builtins}.zero(proof.minus(*original,*shifted))))
            period=proof.over(period,integer(2));
    }
    const Expr length=proof.minus(upper,lower);Expr quotient=proof.over(length,period),remainder=integer(0),count=integer(0);
    if (const auto ratio=PrimitiveIdentityProof{builtins}.factor(length,period)) {
        const BigInt n=rationalFloor(*ratio);if (n<BigInt{1}) return std::nullopt;
        count=Expr{Number{n}};remainder=proof.minus(length,proof.times({count,period}));
    }
    else if (mathematics::KnowledgeContext{builtins,mathematics,assumptions}.facts(quotient).domain==mathematics::NumericDomain::Integer
        && proof.relation(mathematics::RelationKind::Greater,quotient,integer(0))) count=quotient;
    else {
        const auto range=certifiedFloors(quotient,builtins,mathematics,angles);
        if (!range || range->first!=range->second || range->first<BigInt{1}) return std::nullopt;
        count=Expr{Number{range->first}};remainder=proof.minus(length,proof.times({count,period}));
    }
    if (isOne(count) && isZero(remainder)) return std::nullopt;
    const DefiniteExtensionScope scope{activePeriodicIntegral};
    // 有限な一周期の通常積分が証明できれば，その周期移送で収束性も保存される。
    const Expr cell=integrateExpression(source,variable,integer(0),period,builtins,mathematics,angles,infinity,assumptions);
    if (!closedFiniteIntegralValue(cell,builtins)) return std::nullopt;
    Expr rest=integer(0);
    if (!proof.relation(mathematics::RelationKind::Equal,remainder,integer(0))) {
        rest=integrateExpression(source,variable,lower,proof.plus({lower,remainder}),builtins,mathematics,angles,infinity,assumptions);
        if (!closedFiniteIntegralValue(rest,builtins)) return std::nullopt;
    }
    return proof.plus({proof.times({count,cell}),rest});
}


// Betaのパラメータ微分から得る対数三角moment。開区間では正の実枝，
// 端点では可積分なLog特異性であることが族の一部として証明されている。
thread_local std::size_t finiteLinearityDepth=0;
[[nodiscard]] std::optional<Expr> tryFiniteIntegralLinearity(
    const Expr& source,const expression::Symbol& variable,const Expr& lower,const Expr& upper,
    const evaluation::BuiltinRegistry& builtins,const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,const expression::Symbol& infinity,
    const mathematics::AssumptionSet& assumptions) {
    if (finiteLinearityDepth>=8 || !source.isCall()
        || (!containsHead(source,builtins,BuiltinId::Log) && !containsHead(source,builtins,BuiltinId::Sin)
            && !containsHead(source,builtins,BuiltinId::Cos) && !containsHead(source,builtins,BuiltinId::Tan)
            && !containsHead(source,builtins,BuiltinId::Cot) && !containsHead(source,builtins,BuiltinId::Sec)
            && !containsHead(source,builtins,BuiltinId::Csc))) return std::nullopt;
    Expr sum=source;std::vector<Expr> coefficients;
    std::optional<Expr> denominator;
    if (isHead(source,builtins,BuiltinId::Multiply)) {
        bool selected=false;
        for(const auto& factor:source.asCall().arguments) {
            if (!selected && (isHead(factor,builtins,BuiltinId::Add) || isHead(factor,builtins,BuiltinId::Subtract))) {sum=factor;selected=true;}
            else coefficients.push_back(factor);
        }
        if (!selected) return std::nullopt;
    } else if (isHead(source,builtins,BuiltinId::Divide) && source.asCall().arguments.size()==2) {
        sum=source.asCall().arguments[0];denominator=source.asCall().arguments[1];
    }
    if ((!isHead(sum,builtins,BuiltinId::Add) && !isHead(sum,builtins,BuiltinId::Subtract))
        || sum.asCall().arguments.size()>8) return std::nullopt;
    struct RestoreDepth final {~RestoreDepth(){--finiteLinearityDepth;}} restore;
    ++finiteLinearityDepth;
    std::vector<Expr> results;
    for (const auto& term:sum.asCall().arguments) {
        std::vector<Expr> factors=coefficients;factors.push_back(term);
        Expr piece=multiply(builtins,mathematics,angles,std::move(factors));
        if (denominator) piece=divide(builtins,mathematics,angles,piece,*denominator);
        const Expr result=integrateExpression(piece,variable,lower,upper,builtins,mathematics,angles,infinity,assumptions);
        // 個々の通常積分の収束を要求し，発散項の相殺を証明としない。
        if (containsHead(result,builtins,BuiltinId::SymbolicIntegral) || containsHead(result,builtins,BuiltinId::Limit)
            || containsNonFiniteValue(result) || containsVariable(result,variable)
            || !domainConditionsProven(result,builtins,mathematics,assumptions)) return std::nullopt;
        results.push_back(result);
    }
    return simplify(Expr::rebuildCall(sum.asCall(),std::move(results)),builtins,mathematics,angles);
}

[[nodiscard]] std::optional<Expr> tryLogTrigDefiniteIntegral(
    const Expr& source,const expression::Symbol& variable,const Expr& lower,const Expr& upper,
    const evaluation::BuiltinRegistry& builtins,const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,const mathematics::AssumptionSet& assumptions) {
    DefiniteReflectionContext proof{variable,lower,upper,builtins,mathematics,angles,assumptions};
    const Expr halfPi=proof.over(pi(mathematics),integer(2));
    const Expr logTwo=call(builtins,BuiltinId::Log,{integer(2)});
    const Expr piCubed=power(builtins,mathematics,angles,pi(mathematics),integer(3));
    const Expr j1=proof.times({integer(-1),halfPi,logTwo});
    const Expr j2=proof.plus({proof.times({halfPi,power(builtins,mathematics,angles,logTwo,integer(2))}),
        proof.over(piCubed,integer(24))});
    struct LogFactor { BuiltinId kind;Expr phase;Expr shift;Expr scale;bool absolute=false; };
    const auto matchLog=[&](const Expr& node)->std::optional<LogFactor> {
        if (!isHead(node,builtins,BuiltinId::Log) || node.asCall().arguments.size()!=1) return std::nullopt;
        Expr argument=node.asCall().arguments[0],constant=integer(1),scale=integer(1);
        if (isHead(argument,builtins,BuiltinId::Multiply)) {
            std::vector<Expr> constants,dependent;
            for (const auto& factor:argument.asCall().arguments)
                (containsVariable(factor,variable) ? dependent:constants).push_back(factor);
            if (dependent.size()!=1) return std::nullopt;
            argument=dependent.front();constant=proof.times(std::move(constants));
        }
        bool absolute=false;
        if (isHead(argument,builtins,BuiltinId::Power) && argument.asCall().arguments.size()==2) {
            scale=argument.asCall().arguments[1];argument=argument.asCall().arguments[0];
            const auto exponent=expression::exact::realRational(scale);
            if (!exponent || exponent->isZero()) return std::nullopt;
            absolute=exponent->isInteger() && (exponent->numerator()%BigInt{2}).isZero();
        }
        if (isHead(argument,builtins,BuiltinId::Abs) && argument.asCall().arguments.size()==1) {
            argument=argument.asCall().arguments[0];absolute=true;
        }
        if (!proof.relation(mathematics::RelationKind::Greater,constant,integer(0))
            || !domainConditionsProven(constant,builtins,mathematics,assumptions)) return std::nullopt;
        const auto* definition=argument.isCall() ? builtins.find(argument.asCall().head):nullptr;
        if (!definition || argument.asCall().arguments.size()!=1
            || (definition->id!=BuiltinId::Sin && definition->id!=BuiltinId::Cos && definition->id!=BuiltinId::Tan))
            return std::nullopt;
        return LogFactor{definition->id,proof.physicalPhase(argument.asCall().arguments[0]),
            isOne(constant) ? integer(0):call(builtins,BuiltinId::Log,{constant}),scale,absolute};
    };
    std::size_t terms=0;
    const auto integrateTerm=[&](auto&& self,const Expr& expression)->std::optional<Expr> {
        if (++terms>32) return std::nullopt;
        if (isHead(expression,builtins,BuiltinId::Add) || isHead(expression,builtins,BuiltinId::Subtract)) {
            std::vector<Expr> values;
            for (const auto& child:expression.asCall().arguments) {
                const auto next=self(self,child);if (!next) return std::nullopt;values.push_back(*next);
            }
            return proof.normalized(Expr::rebuildCall(expression.asCall(),std::move(values)));
        }
        if (isHead(expression,builtins,BuiltinId::Negate) && expression.asCall().arguments.size()==1) {
            const auto next=self(self,expression.asCall().arguments[0]);
            return next ? std::optional{proof.times({integer(-1),*next})}:std::nullopt;
        }
        std::vector<Expr> factors=isHead(expression,builtins,BuiltinId::Multiply)
            ? expression.asCall().arguments:std::vector<Expr>{expression};
        std::vector<LogFactor> logs;std::vector<Expr> other;
        for (const auto& factor:factors) {
            if (const auto logMatch=matchLog(factor)) logs.push_back(*logMatch);
            else if (isHead(factor,builtins,BuiltinId::Power) && factor.asCall().arguments.size()==2
                && factor.asCall().arguments[1]==integer(2)) {
                const auto powerLogMatch=matchLog(factor.asCall().arguments[0]);
                if (!powerLogMatch) other.push_back(factor);else {logs.push_back(*powerLogMatch);logs.push_back(*powerLogMatch);}
            } else other.push_back(factor);
        }
        // Jensenの実数族：a+b cos(theta) の半周期，または一周期。
        if (logs.empty() && factors.size()==1 && isHead(expression,builtins,BuiltinId::Log)) {
            const Expr argument=expression.asCall().arguments[0];
            std::vector<Expr> summands;
            const auto collect=[&](auto&& recur,const Expr& value,bool negative,std::size_t level)->bool {
                if (level>8 || summands.size()>8) return false;
                if (isHead(value,builtins,BuiltinId::Add) || isHead(value,builtins,BuiltinId::Subtract)) {
                    for (std::size_t i=0;i<value.asCall().arguments.size();++i)
                        if (!recur(recur,value.asCall().arguments[i],negative != (isHead(value,builtins,BuiltinId::Subtract) && i>0),level+1)) return false;
                } else summands.push_back(negative ? proof.times({integer(-1),value}):value);
                return true;
            };
            if (!collect(collect,argument,false,0)) return std::nullopt;
            Expr a=integer(0),b=integer(0),c=integer(0);std::optional<Expr> phase;
            for (const auto& summand:summands) {
                if (!containsVariable(summand,variable)) {a=proof.plus({a,summand});continue;}
                const auto split=splitConstantFactor(summand,variable,builtins,mathematics,angles);
                std::vector<Expr> parts=isHead(split.dependent,builtins,BuiltinId::Multiply)
                    ? split.dependent.asCall().arguments:std::vector<Expr>{split.dependent};
                std::vector<Expr> coefficient{split.constant};
                bool sine=false,sawTrig=false;
                for (const auto& part:parts) {
                    if ((isHead(part,builtins,BuiltinId::Cos) || isHead(part,builtins,BuiltinId::Sin))
                        && part.asCall().arguments.size()==1 && !sawTrig) {
                        const auto current=proof.physicalPhase(part.asCall().arguments[0]);
                        if (phase && *phase!=current) return std::nullopt;
                        phase=current;sine=isHead(part,builtins,BuiltinId::Sin);sawTrig=true;
                    }
                    else if (!containsVariable(part,variable)) coefficient.push_back(part);
                    else return std::nullopt;
                }
                if (!sawTrig) return std::nullopt;
                (sine ? c:b)=proof.plus({sine ? c:b,proof.times(std::move(coefficient))});
            }
            const Expr amplitude=isZero(c) ? call(builtins,BuiltinId::Abs,{b}):call(builtins,BuiltinId::Sqrt,{
                proof.plus({power(builtins,mathematics,angles,b,integer(2)),power(builtins,mathematics,angles,c,integer(2))})});
            if (!phase || !boundsAreProvablyReal(b,c,builtins,mathematics,assumptions)
                || !proof.continuous(a) || !proof.continuous(b) || !proof.continuous(c)
                || !proof.relation(mathematics::RelationKind::Greater,a,integer(0))
                || !proof.relation(mathematics::RelationKind::GreaterEqual,a,amplitude)) return std::nullopt;
            const auto polynomial=toExpressionPolynomial(*phase,variable,builtins,mathematics,angles,{1,32});
            if (!polynomial || !boundsAreProvablyReal(polynomial->coefficient(0),polynomial->coefficient(1),builtins,mathematics,assumptions)
                || !proof.relation(mathematics::RelationKind::Greater,polynomial->coefficient(1),integer(0)))
                return std::nullopt;
            const auto start=proof.normalized(substituteSymbol(*phase,variable,lower));
            const auto finish=proof.normalized(substituteSymbol(*phase,variable,upper));
            const Expr span=proof.minus(finish,start);
            const bool whole=proof.relation(mathematics::RelationKind::Equal,span,proof.times({integer(2),pi(mathematics)}));
            if (!whole && (!isZero(c) || !proof.relation(mathematics::RelationKind::Equal,start,integer(0))
                || !proof.relation(mathematics::RelationKind::Equal,span,pi(mathematics)))) return std::nullopt;
            return proof.times({proof.minus(upper,lower),call(builtins,BuiltinId::Log,{
                proof.over(proof.plus({a,call(builtins,BuiltinId::Sqrt,{
                    proof.minus(power(builtins,mathematics,angles,a,integer(2)),proof.plus({power(builtins,mathematics,angles,b,integer(2)),
                        power(builtins,mathematics,angles,c,integer(2))}))})}),integer(2))})});
        }
        if (logs.empty() || logs.size()>2) return std::nullopt;
        for (const auto& item:logs) if (item.phase!=logs.front().phase) return std::nullopt;
        const Expr phase=logs.front().phase;
        const auto affine=toExpressionPolynomial(phase,variable,builtins,mathematics,angles,{1,32});
        // 一般のWallis重みも，Betaの1・2階パラメータ微分として閉じる。
        // Log特異性を掛けても，指数 > -1 という絶対収束条件は変わらない。
        Expr sineExponent=integer(0),cosineExponent=integer(0);std::vector<Expr> constants;
        bool sawSine=false,sawCosine=false,weightValid=true;
        for (Expr item:other) {
            if (!containsVariable(item,variable)) {constants.push_back(item);continue;}
            Expr exponent=integer(1);
            if (isHead(item,builtins,BuiltinId::Power) && item.asCall().arguments.size()==2) {
                exponent=item.asCall().arguments[1];item=item.asCall().arguments[0];
            } else if (isHead(item,builtins,BuiltinId::Sqrt) && item.asCall().arguments.size()==1) {
                exponent=rational(Rational{BigInt{1},BigInt{2}});item=item.asCall().arguments[0];
            }
            if (isHead(item,builtins,BuiltinId::Abs) && item.asCall().arguments.size()==1) item=item.asCall().arguments[0];
            const bool sine=isHead(item,builtins,BuiltinId::Sin),cosine=isHead(item,builtins,BuiltinId::Cos);
            if ((!sine && !cosine) || item.asCall().arguments.size()!=1 || containsVariable(exponent,variable)
                || !domainConditionsProven(exponent,builtins,mathematics,assumptions)
                || !proof.relation(mathematics::RelationKind::Greater,exponent,integer(-1))
                || !proof.relation(mathematics::RelationKind::Equal,proof.physicalPhase(item.asCall().arguments[0]),phase)
                || (sine ? sawSine:sawCosine)) {weightValid=false;break;}
            (sine ? sineExponent:cosineExponent)=exponent;(sine ? sawSine:sawCosine)=true;
        }
        if (weightValid && (sawSine || sawCosine) && affine) {
            const Expr coefficient=proof.times(std::move(constants)),rate=affine->coefficient(1);
            const Expr start=proof.normalized(substituteSymbol(phase,variable,lower)),finish=proof.normalized(substituteSymbol(phase,variable,upper));
            const bool forward=proof.relation(mathematics::RelationKind::Equal,start,integer(0))
                && proof.relation(mathematics::RelationKind::Equal,finish,halfPi);
            const bool backward=proof.relation(mathematics::RelationKind::Equal,finish,integer(0))
                && proof.relation(mathematics::RelationKind::Equal,start,halfPi);
            if ((!forward && !backward) || !boundsAreProvablyReal(affine->coefficient(0),rate,builtins,mathematics,assumptions)
                || !proof.relation(mathematics::RelationKind::NotEqual,rate,integer(0))
                || !proof.continuous(coefficient) || !proof.continuous(affine->coefficient(0)) || !proof.continuous(rate)) return std::nullopt;
            const Expr a=proof.over(proof.plus({sineExponent,integer(1)}),integer(2));
            const Expr b=proof.over(proof.plus({cosineExponent,integer(1)}),integer(2)),sum=proof.plus({a,b});
            const auto polygamma=[&](const Expr& argument,bool second) {
                const auto q=expression::exact::realRational(argument);
                const auto twice=q ? *q*Rational{BigInt{2}}:Rational{};
                const auto count=q && *q>Rational{} && twice.isInteger() ? numeric::tryToUint64(twice.numerator()):std::nullopt;
                const auto countValue=count.value_or(0);
                if (countValue==0 || countValue>256) return call(builtins,second ? BuiltinId::Trigamma:BuiltinId::Digamma,{argument});
                const bool half=countValue%2;
                Expr result=second ? proof.over(power(builtins,mathematics,angles,pi(mathematics),integer(2)),integer(half ? 2:6)):
                    (half ? proof.minus(call(builtins,BuiltinId::Digamma,{integer(1)}),proof.times({integer(2),logTwo})):
                        call(builtins,BuiltinId::Digamma,{integer(1)}));
                for (std::uint64_t k=half ? 1:2;k<countValue;k+=2) {
                    const Rational t{BigInt::fromUnsigned(k),BigInt{2}};
                    result=proof.plus({result,rational(second ? -Rational{BigInt{1}}/(t*t):Rational{BigInt{1}}/t)});
                }
                return result;
            };
            const Expr psiA=polygamma(a,false),psiB=polygamma(b,false),psiSum=polygamma(sum,false);
            const auto direction=[](BuiltinId kind) {return kind==BuiltinId::Sin ? std::pair{1,0}:
                kind==BuiltinId::Cos ? std::pair{0,1}:std::pair{1,-1};};
            const auto derivativeMoment=[&](const LogFactor& f) {
                const auto [u,v]=direction(f.kind);
                return proof.over(proof.plus({proof.times({integer(u),psiA}),proof.times({integer(v),psiB}),
                    proof.times({integer(-u-v),psiSum})}),integer(2));
            };
            Expr moment=proof.plus({logs[0].shift,proof.times({logs[0].scale,derivativeMoment(logs[0])})});
            if (logs.size()==2) {
                const auto [u,v]=direction(logs[0].kind);const auto [r,s]=direction(logs[1].kind);
                const Expr covariance=proof.over(proof.plus({proof.times({integer(u*r),polygamma(a,true)}),
                    proof.times({integer(v*s),polygamma(b,true)}),proof.times({integer(-(u+v)*(r+s)),polygamma(sum,true)})}),integer(4));
                moment=proof.plus({proof.times({moment,proof.plus({logs[1].shift,proof.times({logs[1].scale,derivativeMoment(logs[1])})})}),
                    proof.times({logs[0].scale,logs[1].scale,covariance})});
            }
            return proof.over(proof.times({coefficient,integer(forward ? 1:-1),finiteBetaValue(a,b,builtins,mathematics,angles,assumptions),moment}),proof.times({integer(2),rate}));
        }
        const auto coefficient=toExpressionPolynomial(proof.times(std::move(other)),variable,builtins,mathematics,angles,{1,32});
        if (!affine || !coefficient || !boundsAreProvablyReal(affine->coefficient(0),affine->coefficient(1),builtins,mathematics,assumptions)
            || !proof.continuous(affine->coefficient(0))
            || !proof.continuous(affine->coefficient(1)) || !proof.continuous(coefficient->coefficient(0))
            || !proof.continuous(coefficient->coefficient(1))) return std::nullopt;
        const Expr rate=affine->coefficient(1);
        if (!proof.relation(mathematics::RelationKind::NotEqual,rate,integer(0))) return std::nullopt;
        const auto start=proof.normalized(substituteSymbol(phase,variable,lower));
        const auto finish=proof.normalized(substituteSymbol(phase,variable,upper));
        const bool forward=proof.relation(mathematics::RelationKind::Less,start,finish);
        const Expr phaseLow=forward ? start:finish,phaseHigh=forward ? finish:start;
        const Expr orientation=integer(forward ? 1:-1);
        const bool quarter=proof.relation(mathematics::RelationKind::Equal,phaseLow,integer(0))
            && proof.relation(mathematics::RelationKind::Equal,phaseHigh,halfPi);
        bool sineHalf=proof.relation(mathematics::RelationKind::Equal,phaseLow,integer(0))
            && proof.relation(mathematics::RelationKind::Equal,phaseHigh,pi(mathematics));
        Expr repetitions=integer(1);
        if (!quarter && !sineHalf && std::all_of(logs.begin(),logs.end(),[](const LogFactor& f){return f.absolute && f.kind==BuiltinId::Sin;})
            && coefficient->degree()==0) {
            const auto first=PrimitiveIdentityProof{builtins}.factor(phaseLow,pi(mathematics));
            const auto last=PrimitiveIdentityProof{builtins}.factor(phaseHigh,pi(mathematics));
            const auto zeroFirst=isZero(phaseLow) ? std::optional<Rational>{Rational{}}:first;
            if (!zeroFirst || !last || !zeroFirst->isInteger() || !last->isInteger() || *last<=*zeroFirst) return std::nullopt;
            repetitions=rational(*last-*zeroFirst);sineHalf=true;
        }
        if (!quarter && !sineHalf) return std::nullopt;
        if (sineHalf && (std::any_of(logs.begin(),logs.end(),[](const LogFactor& f){return f.kind!=BuiltinId::Sin;}) || coefficient->degree()!=0)) return std::nullopt;
        Expr moment=integer(0);
        if (logs.size()==1) {
            const auto& f=logs[0];
            const Expr basic=f.kind==BuiltinId::Tan ? integer(0):j1;
            moment=proof.plus({proof.times({halfPi,f.shift}),proof.times({f.scale,basic})});
            if (coefficient->degree()==1) {
                const Expr zeta3=call(builtins,BuiltinId::Zeta,{integer(3)});
                const Expr weightedSine=proof.plus({proof.times({rational(Rational{BigInt{-1},BigInt{8}}),
                    power(builtins,mathematics,angles,pi(mathematics),integer(2)),logTwo}),
                    proof.times({rational(Rational{BigInt{7},BigInt{16}}),zeta3})});
                const Expr weighted=f.kind==BuiltinId::Sin ? weightedSine:
                    (f.kind==BuiltinId::Cos ? proof.minus(proof.times({halfPi,j1}),weightedSine):
                        proof.minus(proof.times({integer(2),weightedSine}),proof.times({halfPi,j1})));
                const Expr firstMoment=proof.plus({proof.times({f.shift,proof.over(power(builtins,mathematics,angles,halfPi,integer(2)),integer(2))}),
                    proof.times({f.scale,weighted})});
                const Expr linear=proof.over(coefficient->coefficient(1),rate);
                return proof.over(proof.times({orientation,proof.plus({proof.times({proof.minus(coefficient->coefficient(0),proof.times({linear,affine->coefficient(0)})),moment}),
                    proof.times({linear,firstMoment})})}),rate);
            }
        } else {
            if (coefficient->degree()!=0) return std::nullopt;
            const auto& f=logs[0];const auto& g=logs[1];
            if ((f.kind==BuiltinId::Tan)!=(g.kind==BuiltinId::Tan)) return std::nullopt;
            const Expr first=f.kind==BuiltinId::Tan ? integer(0):j1;
            const Expr second=f.kind==g.kind ? (f.kind==BuiltinId::Tan ? proof.over(piCubed,integer(8)):j2):
                proof.minus(proof.times({halfPi,power(builtins,mathematics,angles,logTwo,integer(2))}),proof.over(piCubed,integer(48)));
            moment=proof.plus({proof.times({halfPi,f.shift,g.shift}),proof.times({first,f.shift,g.scale}),
                proof.times({first,g.shift,f.scale}),proof.times({second,f.scale,g.scale})});
        }
        return proof.over(proof.times({orientation,coefficient->coefficient(0),moment,repetitions,sineHalf ? integer(2):integer(1)}),rate);
    };
    if (!boundsAreProvablyReal(lower,upper,builtins,mathematics,assumptions)
        || !proof.relation(mathematics::RelationKind::Less,lower,upper)) return std::nullopt;
    return integrateTerm(integrateTerm,source);
}

[[nodiscard]] std::optional<Expr> tryRealCosineRootIntegral(
    const Expr& source,const expression::Symbol& variable,const Expr& lower,const Expr& upper,
    const evaluation::BuiltinRegistry& builtins,const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,const expression::Symbol& infinity,const mathematics::AssumptionSet& assumptions) {
    if (!isHead(source,builtins,BuiltinId::Sqrt) || source.asCall().arguments.size()!=1) return std::nullopt;
    const auto& radicand=source.asCall().arguments[0];
    if ((!isHead(radicand,builtins,BuiltinId::Add) && !isHead(radicand,builtins,BuiltinId::Subtract)) || radicand.asCall().arguments.size()!=2) return std::nullopt;
    DefiniteReflectionContext proof{variable,lower,upper,builtins,mathematics,angles,assumptions};
    Expr constant=integer(0),coefficient=integer(0);std::optional<Expr> phase;
    for (std::size_t i=0;i<2;++i) {
        const auto term=isHead(radicand,builtins,BuiltinId::Subtract) && i==1 ? proof.times({integer(-1),radicand.asCall().arguments[i]}):radicand.asCall().arguments[i];
        if (!containsVariable(term,variable)) {constant=proof.plus({constant,term});continue;}
        const auto part=splitConstantFactor(term,variable,builtins,mathematics,angles);
        if (phase || !isHead(part.dependent,builtins,BuiltinId::Cos) || part.dependent.asCall().arguments.size()!=1) return std::nullopt;
        phase=proof.physicalPhase(part.dependent.asCall().arguments[0]);coefficient=part.constant;
    }
    if (!phase || !proof.relation(mathematics::RelationKind::Greater,constant,integer(0)) || !isZero(proof.plus({constant,coefficient}))) return std::nullopt;
    const auto affine=toExpressionPolynomial(*phase,variable,builtins,mathematics,angles,{1,64});
    if (!affine || affine->degree()!=1 || !boundsAreProvablyReal(affine->coefficient(0),affine->coefficient(1),builtins,mathematics,assumptions)) return std::nullopt;
    Expr half=proof.over(*phase,integer(2));if (angles.defaultUnit()!=mathematics::AngleUnit::Radian) half=call(builtins,BuiltinId::UnitApplied,{half,Expr{std::string{"Rad"}}});
    const auto value=integrateExpression(call(builtins,BuiltinId::Abs,{call(builtins,BuiltinId::Sin,{half})}),variable,lower,upper,builtins,mathematics,angles,infinity,assumptions);
    if (containsHead(value,builtins,BuiltinId::SymbolicIntegral)) return std::nullopt;
    return proof.times({call(builtins,BuiltinId::Sqrt,{proof.times({integer(2),constant})}),value});
}

[[nodiscard]] std::optional<Expr> tryRadialBetaIntegral(
    const Expr& source,const expression::Symbol& variable,const Expr& lower,const Expr& upper,
    const evaluation::BuiltinRegistry& builtins,const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,const mathematics::AssumptionSet& assumptions) {
    if (containsNonFiniteValue(lower) || containsNonFiniteValue(upper)) return std::nullopt;
    DefiniteReflectionContext proof{variable,lower,upper,builtins,mathematics,angles,assumptions};
    Expr numerator=integer(1),base=integer(0),exponent=integer(0);bool found=false;
    const auto radical=[&](const Expr& term,bool reciprocal)->bool {
        Expr argument=integer(0),powerValue=integer(0);
        if (isHead(term,builtins,BuiltinId::Sqrt) && term.asCall().arguments.size()==1) {
            argument=term.asCall().arguments[0];powerValue=rational(Rational{BigInt{1},BigInt{2}});
        }
        else if (isHead(term,builtins,BuiltinId::Power) && term.asCall().arguments.size()==2) {
            argument=term.asCall().arguments[0];powerValue=term.asCall().arguments[1];
        }
        else return false;
        const auto polynomial=toRationalPolynomial(argument,variable,builtins,{2,8});
        if (!polynomial || polynomial->degree()!=2 || !polynomial->coefficient(1).isZero()
            || polynomial->coefficient(0)<=Rational{} || polynomial->coefficient(2)>=Rational{} || found) return false;
        base=argument;exponent=reciprocal ? proof.times({integer(-1),powerValue}):powerValue;found=true;return true;
    };
    if (isHead(source,builtins,BuiltinId::Divide) && source.asCall().arguments.size()==2) {
        if (!radical(source.asCall().arguments[1],true)) return std::nullopt;
        numerator=source.asCall().arguments[0];
    }
    else {
        std::vector<Expr> values=isHead(source,builtins,BuiltinId::Multiply) ? source.asCall().arguments:std::vector<Expr>{source},rest;
        for (const auto& term:values) {if (!radical(term,false)) rest.push_back(term);}
        numerator=proof.times(std::move(rest));
    }
    if (!found || containsVariable(exponent,variable) || !proof.relation(mathematics::RelationKind::Greater,exponent,integer(-1))) return std::nullopt;
    const auto radial=toRationalPolynomial(base,variable,builtins,{2,8});
    const auto polynomial=toExpressionPolynomial(numerator,variable,builtins,mathematics,angles,{16,64});
    if (!radial || !polynomial) return std::nullopt;
    const Expr scale=rational(-radial->coefficient(2)),radius=proof.normalized(call(builtins,BuiltinId::Sqrt,{
        rational(radial->coefficient(0)/(-radial->coefficient(2)))}));
    const bool centered=proof.relation(mathematics::RelationKind::Equal,lower,proof.times({integer(-1),radius})) && proof.relation(mathematics::RelationKind::Equal,upper,radius);
    const bool right=proof.relation(mathematics::RelationKind::Equal,lower,integer(0)) && proof.relation(mathematics::RelationKind::Equal,upper,radius);
    const bool left=proof.relation(mathematics::RelationKind::Equal,lower,proof.times({integer(-1),radius})) && proof.relation(mathematics::RelationKind::Equal,upper,integer(0));
    if (!centered && !right && !left) return std::nullopt;
    std::vector<Expr> values;
    for (std::size_t k=0;k<=polynomial->degree();++k) {
        if (centered && k%2) continue;
        if (!domainConditionsProven(polynomial->coefficient(k),builtins,mathematics,assumptions)) return std::nullopt;
        values.push_back(proof.times({polynomial->coefficient(k),centered ? integer(1):rational(Rational{BigInt{left && k%2 ? -1:1},BigInt{2}}),
            isOne(scale) ? integer(1):call(builtins,BuiltinId::Power,{scale,exponent}),isOne(radius) ? integer(1):call(builtins,BuiltinId::Power,{radius,proof.plus({integer(k+1),proof.times({integer(2),exponent})})}),
            finiteBetaValue(rational(Rational{BigInt::fromUnsigned(k+1),BigInt{2}}),proof.plus({exponent,integer(1)}),builtins,mathematics,angles,assumptions)}));
    }
    return proof.plus(std::move(values));
}

[[nodiscard]] std::optional<Expr> tryWallisIntegral(
    const Expr& source,const expression::Symbol& variable,const Expr& lower,const Expr& upper,
    const evaluation::BuiltinRegistry& builtins,const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,const mathematics::AssumptionSet& assumptions) {
    if (containsNonFiniteValue(lower) || containsNonFiniteValue(upper)) return std::nullopt;
    DefiniteReflectionContext proof{variable,lower,upper,builtins,mathematics,angles,assumptions};
    const FactorSplit factors=splitConstantFactor(source,variable,builtins,mathematics,angles);
    std::vector<Expr> terms=isHead(factors.dependent,builtins,BuiltinId::Multiply) ? factors.dependent.asCall().arguments:std::vector<Expr>{factors.dependent};
    Expr sine=integer(0),cosine=integer(0);std::optional<Expr> phase;bool absSine=false,absCosine=false,seenSine=false,seenCosine=false;
    for (Expr term:terms) {
        Expr exponent=integer(1);
        if (isHead(term,builtins,BuiltinId::Power) && term.asCall().arguments.size()==2) {exponent=term.asCall().arguments[1];term=term.asCall().arguments[0];}
        else if (isHead(term,builtins,BuiltinId::Sqrt) && term.asCall().arguments.size()==1) {exponent=rational(Rational{BigInt{1},BigInt{2}});term=term.asCall().arguments[0];}
        bool absolute=false;
        if (isHead(term,builtins,BuiltinId::Abs) && term.asCall().arguments.size()==1) {absolute=true;term=term.asCall().arguments[0];}
        if ((!isHead(term,builtins,BuiltinId::Sin) && !isHead(term,builtins,BuiltinId::Cos)) || term.asCall().arguments.size()!=1
            || containsVariable(exponent,variable) || !domainConditionsProven(exponent,builtins,mathematics,assumptions)
            || !proof.relation(mathematics::RelationKind::Greater,exponent,integer(-1))) return std::nullopt;
        const Expr argument=proof.physicalPhase(term.asCall().arguments[0]);
        if (phase && !proof.relation(mathematics::RelationKind::Equal,*phase,argument)) return std::nullopt;
        phase=argument;
        if (isHead(term,builtins,BuiltinId::Sin)) {if (seenSine) return std::nullopt;seenSine=true;sine=exponent;absSine=absolute;}
        else {if (seenCosine) return std::nullopt;seenCosine=true;cosine=exponent;absCosine=absolute;}
    }
    if (!phase || !domainConditionsProven(factors.constant,builtins,mathematics,assumptions)) return std::nullopt;
    const auto affine=toExpressionPolynomial(*phase,variable,builtins,mathematics,angles,{1,32});
    if (!affine || affine->degree()!=1 || !boundsAreProvablyReal(lower,upper,builtins,mathematics,assumptions)
        || !boundsAreProvablyReal(affine->coefficient(0),affine->coefficient(1),builtins,mathematics,assumptions)) return std::nullopt;
    Expr lo=proof.normalized(substituteSymbol(*phase,variable,lower)),hi=proof.normalized(substituteSymbol(*phase,variable,upper)),rate=affine->coefficient(1);
    if (proof.relation(mathematics::RelationKind::Less,rate,integer(0))) {std::swap(lo,hi);rate=proof.times({integer(-1),rate});}
    if (!proof.relation(mathematics::RelationKind::Greater,rate,integer(0))) return std::nullopt;
    const Expr halfPi=proof.over(pi(mathematics),integer(2));Expr multiplier=integer(0);
    if (proof.relation(mathematics::RelationKind::Equal,lo,integer(0)) && proof.relation(mathematics::RelationKind::Equal,hi,halfPi)) multiplier=rational(Rational{BigInt{1},BigInt{2}});
    else if (isZero(cosine) && proof.relation(mathematics::RelationKind::Equal,lo,integer(0)) && proof.relation(mathematics::RelationKind::Equal,hi,pi(mathematics))) multiplier=integer(1);
    else if (isZero(sine) && proof.relation(mathematics::RelationKind::Equal,lo,proof.times({integer(-1),halfPi})) && proof.relation(mathematics::RelationKind::Equal,hi,halfPi)) multiplier=integer(1);
    else if (((absSine && isZero(cosine)) || (absCosine && isZero(sine)))
        && proof.relation(mathematics::RelationKind::Equal,proof.minus(hi,lo),pi(mathematics))) multiplier=integer(1);
    else return std::nullopt;
    return proof.over(proof.times({factors.constant,multiplier,finiteBetaValue(
        proof.over(proof.plus({sine,integer(1)}),integer(2)),proof.over(proof.plus({cosine,integer(1)}),integer(2)),builtins,mathematics,angles,assumptions)}),rate);
}

[[nodiscard]] std::optional<Expr> tryReciprocalIntegral(
    const Expr& source,const expression::Symbol& variable,const Expr& lower,const Expr& upper,
    const evaluation::BuiltinRegistry& builtins,const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,const expression::Symbol& infinity,const mathematics::AssumptionSet& assumptions) {
    const bool halfLine=isZero(lower) && isInfinityExpr(upper,infinity);
    DefiniteReflectionContext proof{variable,lower,upper,builtins,mathematics,angles,assumptions};
    if (!halfLine && (!boundsAreProvablyReal(lower,upper,builtins,mathematics,assumptions)
        || !proof.relation(mathematics::RelationKind::Greater,lower,integer(0))
        || !proof.relation(mathematics::RelationKind::Less,lower,upper)
        || !proof.relation(mathematics::RelationKind::Equal,proof.times({lower,upper}),integer(1)) || !proof.continuous(source))) return std::nullopt;
    // 収束証明は有理函数係数の有限log多項式に限定する。
    symbols::SymbolTable local;const auto logVariable=local.intern("$ReciprocalLog");bool sawLog=false;std::size_t nodes=0;
    const auto mask=[&](auto&& self,const Expr& value)->std::optional<Expr> {
        if (++nodes>256) return std::nullopt;
        if (isHead(value,builtins,BuiltinId::Log) && value.asCall().arguments.size()==1 && value.asCall().arguments[0]==Expr{variable}) {sawLog=true;return Expr{logVariable};}
        if (!value.isCall()) return value;
        std::vector<Expr> args;for (const auto& child:value.asCall().arguments) {auto next=self(self,child);if (!next) return std::nullopt;args.push_back(*next);}
        return Expr::rebuildCall(value.asCall(),std::move(args));
    };
    const auto masked=mask(mask,source);if (!masked || !sawLog) return std::nullopt;
    const auto conversion=toExpressionPolynomialWithConditions(*masked,logVariable,builtins,mathematics,angles,{32,128});
    if (!conversion) return std::nullopt;
    const auto& logarithmic=conversion->polynomial;
    if (halfLine) for (const auto& coefficient:logarithmic.coefficients()) {
        if (isZero(coefficient)) continue;
        const auto form=toRationalFunctionForm(coefficient,variable,builtins);if (!form || form->denominator.isZero()) return std::nullopt;
        const Expr denominator=polynomialToExpandedExpr(form->denominator,variable,builtins);
        if (!rationalDenominatorHasNoRealPoleOnImproperPath(call(builtins,BuiltinId::Divide,{integer(1),denominator}),variable,integer(0),Expr{infinity},builtins,infinity)) return std::nullopt;
        std::size_t numeratorOrder=0,denominatorOrder=0;
        while (numeratorOrder<form->numerator.degree() && form->numerator.coefficient(numeratorOrder).isZero()) ++numeratorOrder;
        while (denominatorOrder<form->denominator.degree() && form->denominator.coefficient(denominatorOrder).isZero()) ++denominatorOrder;
        if (numeratorOrder<denominatorOrder || form->numerator.degree()+2>form->denominator.degree()) return std::nullopt;
    }
    const Expr inverse=proof.over(integer(1),Expr{variable});
    Expr transformed=integer(0);
    std::vector<Expr> transformedTerms;
    for (std::size_t k=0;k<=logarithmic.degree();++k) {
        const Expr coefficient=substituteSymbol(logarithmic.coefficient(k),variable,inverse);
        transformedTerms.push_back(proof.times({coefficient,call(builtins,BuiltinId::Power,{
            proof.times({integer(-1),call(builtins,BuiltinId::Log,{Expr{variable}})}),integer(k)}),proof.over(integer(1),call(builtins,BuiltinId::Power,{Expr{variable},integer(2)}))}));
    }
    transformed=proof.plus(std::move(transformedTerms));
    if (!PrimitiveIdentityProof{builtins}.zero(proof.plus({source,transformed}))) return std::nullopt;
    return integer(0);
}

[[nodiscard]] std::optional<Expr> tryFiniteExponentialParameterIntegral(
    const Expr& source,const expression::Symbol& variable,const Expr& lower,const Expr& upper,
    const evaluation::BuiltinRegistry& builtins,const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,const expression::Symbol& infinity,const mathematics::AssumptionSet& assumptions) {
    if (containsNonFiniteValue(lower) || containsNonFiniteValue(upper) || containsVariable(lower,variable) || containsVariable(upper,variable)) return std::nullopt;
    DefiniteReflectionContext proof{variable,lower,upper,builtins,mathematics,angles,assumptions};
    if (!boundsAreProvablyReal(lower,upper,builtins,mathematics,assumptions) || !proof.relation(mathematics::RelationKind::Less,lower,upper)) return std::nullopt;
    std::vector<Expr> factors=isHead(source,builtins,BuiltinId::Multiply) ? source.asCall().arguments:std::vector<Expr>{source};
    std::optional<Expr> argument;std::vector<Expr> rest;
    for (const auto& factor:factors) {
        if (isHead(factor,builtins,BuiltinId::Exp) && factor.asCall().arguments.size()==1 && containsVariable(factor,variable)) {
            if (argument) return std::nullopt;
            argument=factor.asCall().arguments[0];
        }
        else rest.push_back(factor);
    }
    if (!argument) return std::nullopt;
    const auto phase=toExpressionPolynomial(*argument,variable,builtins,mathematics,angles,{1,32});
    const auto polynomial=toExpressionPolynomial(proof.times(std::move(rest)),variable,builtins,mathematics,angles,{16,64});
    if (!phase || phase->degree()!=1 || !polynomial) return std::nullopt;
    const Expr rate=phase->coefficient(1);
    // 有限区間上の多項式×expは複素パラメータについてもentireである。
    // 裸の形式パラメータも含め，a=0を除く局所表示だけを大域値にしない。
    if (rate.isNumber() || containsNonFiniteValue(rate)
        || (!rate.isSymbol() && !mathematics::KnowledgeContext{builtins,mathematics,assumptions}.facts(rate).isProvablyComplex())
        || !domainConditionsProven(rate,builtins,mathematics,assumptions) || !domainConditionsProven(phase->coefficient(0),builtins,mathematics,assumptions)) return std::nullopt;
    std::vector<Expr> zeroTerms;
    for (std::size_t k=0;k<=polynomial->degree();++k) {
        if (!domainConditionsProven(polynomial->coefficient(k),builtins,mathematics,assumptions)) return std::nullopt;
        zeroTerms.push_back(proof.times({polynomial->coefficient(k),proof.over(proof.minus(
            call(builtins,BuiltinId::Power,{upper,integer(k+1)}),call(builtins,BuiltinId::Power,{lower,integer(k+1)})),integer(k+1))}));
    }
    const Expr zeroValue=proof.times({call(builtins,BuiltinId::Exp,{phase->coefficient(0)}),proof.plus(std::move(zeroTerms))});
    if (proof.relation(mathematics::RelationKind::Equal,rate,integer(0))) return zeroValue;
    if (proof.relation(mathematics::RelationKind::NotEqual,rate,integer(0))) return std::nullopt;
    Expr primitive=integrateCore(source,variable,builtins,mathematics,angles,0);
    if (!closedFiniteIntegralValue(primitive,builtins)) return std::nullopt;
    auto nonzero=assumptions;nonzero.add(mathematics::relation(mathematics::RelationKind::NotEqual,rate,integer(0)));
    const Expr high=endpointPrimitiveValue(primitive,variable,upper,LimitDirection::Left,builtins,mathematics,angles,infinity,nonzero);
    const Expr low=endpointPrimitiveValue(primitive,variable,lower,LimitDirection::Right,builtins,mathematics,angles,infinity,nonzero);
    if (!closedFiniteIntegralValue(high,builtins) || !closedFiniteIntegralValue(low,builtins)) return std::nullopt;
    return detail::makeCases(builtins,{
        detail::makeCaseBranch(builtins,proof.minus(high,low),call(builtins,BuiltinId::NotEqual,{rate,integer(0)})),
        detail::makeCaseBranch(builtins,zeroValue,call(builtins,BuiltinId::Equal,{rate,integer(0)}))});
}

// 元の函数の開区間連続性と，各切断点の片側極限を別々に確認する。
// 通常の広義積分であり，発散する左右の値を主値として相殺しない。
[[nodiscard]] std::optional<Expr> tryPuncturedFiniteIntegral(
    const Expr& source,const Expr& primitive,const expression::Symbol& variable,const Expr& lower,const Expr& upper,
    const evaluation::BuiltinRegistry& builtins,const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,const expression::Symbol& infinity,const mathematics::AssumptionSet& assumptions) {
    if (containsNonFiniteValue(lower) || containsNonFiniteValue(upper) || containsHead(source,builtins,BuiltinId::Cases)
        || containsHead(source,builtins,BuiltinId::Abs)) return std::nullopt;
    DefiniteReflectionContext proof{variable,lower,upper,builtins,mathematics,angles,assumptions};
    if (!boundsAreProvablyReal(lower,upper,builtins,mathematics,assumptions) || !proof.relation(mathematics::RelationKind::Less,lower,upper)) return std::nullopt;
    const auto conditions=mathematics::expressionDomainConditions(source,builtins,mathematics);if (!conditions || conditions->empty()) return std::nullopt;
    FiniteIntegralPartition partition{variable,lower,upper,builtins,mathematics,angles,assumptions};bool dependent=false;
    for (const auto& predicate:conditions->predicates()) {
        const auto* relation=std::get_if<mathematics::RelationPredicate>(&predicate);
        if (!relation || (!containsVariable(relation->lhs,variable) && !containsVariable(relation->rhs,variable))) continue;
        dependent=true;
        if (!partition.roots(proof.minus(relation->lhs,relation->rhs))) return std::nullopt;
    }
    if (!dependent) return std::nullopt;
    const auto& cuts=partition.cuts();
    std::vector<Expr> increments;
    for (std::size_t i=1;i<cuts.size();++i) {
        auto cellAssumptions = assumptions;
        cellAssumptions.add(mathematics::relation(mathematics::RelationKind::Greater, Expr{variable}, cuts[i-1]));
        cellAssumptions.add(mathematics::relation(mathematics::RelationKind::Less, Expr{variable}, cuts[i]));
        if (detail::realContinuityOnOpenInterval(source,variable,cuts[i-1],cuts[i],builtins,mathematics,angles,cellAssumptions)!=mathematics::TruthValue::True) return std::nullopt;
        // Log等の被積分函数自身は切断点で発散してよい。各開区間の
        // 原始函数が内向きの両端で有限値を持つことを個別に証明する。
        const Expr high=endpointPrimitiveValue(primitive,variable,cuts[i],LimitDirection::Left,builtins,mathematics,angles,infinity,cellAssumptions);
        const Expr low=endpointPrimitiveValue(primitive,variable,cuts[i-1],LimitDirection::Right,builtins,mathematics,angles,infinity,cellAssumptions);
        if (!closedFiniteIntegralValue(high,builtins) || !closedFiniteIntegralValue(low,builtins)) return std::nullopt;
        increments.push_back(proof.minus(high,low));
    }
    return proof.plus(std::move(increments));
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
    const mathematics::KnowledgeContext knowledge{builtins,mathematics,assumptions};
    if (knowledge.prove(mathematics::relation(mathematics::RelationKind::Greater,lhs,rhs))==mathematics::TruthValue::True) return true;
    for (const auto& predicate:assumptions.predicates()) {
        const auto* order=std::get_if<mathematics::RelationPredicate>(&predicate);if (!order) continue;
        const bool direct=order->lhs==lhs && (order->relation==mathematics::RelationKind::Greater || order->relation==mathematics::RelationKind::GreaterEqual);
        const bool reversed=order->rhs==lhs && (order->relation==mathematics::RelationKind::Less || order->relation==mathematics::RelationKind::LessEqual);
        if (!direct && !reversed) continue;
        const auto& bound=direct ? order->rhs:order->lhs;
        const bool strict=order->relation==mathematics::RelationKind::Greater || order->relation==mathematics::RelationKind::Less;
        if (knowledge.prove(mathematics::relation(strict ? mathematics::RelationKind::GreaterEqual:mathematics::RelationKind::Greater,bound,rhs))==mathematics::TruthValue::True) return true;
    }
    const Expr difference=call(builtins,BuiltinId::Subtract,{lhs,rhs});
    for (const auto& predicate:assumptions.predicates()) {
        const auto* order=std::get_if<mathematics::RelationPredicate>(&predicate);
        if (!order || (order->relation!=mathematics::RelationKind::Greater
            && order->relation!=mathematics::RelationKind::Less)) continue;
        const Expr reference=call(builtins,BuiltinId::Subtract,{order->lhs,order->rhs});
        if (const auto factor=PrimitiveIdentityProof{builtins}.factor(difference,reference);factor
            && ((order->relation==mathematics::RelationKind::Greater && *factor>Rational{})
                || (order->relation==mathematics::RelationKind::Less && *factor<Rational{}))) return true;
    }
    return false;
}

[[nodiscard]] std::optional<Expr> variablePowerExponent(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins) {
    if ((isHead(expression,builtins,BuiltinId::Sqrt) || isHead(expression,builtins,BuiltinId::Cbrt))
        && expression.asCall().arguments.size()==1 && expression.asCall().arguments[0].isSymbol()
        && expression.asCall().arguments[0].asSymbol().sameIdentity(variable))
        return rational(Rational{BigInt{1},BigInt{isHead(expression,builtins,BuiltinId::Sqrt) ? 2:3}});
    if (isExactOneExpr(expression)) return integer(0);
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

    const Expr* exponential = nullptr;int exponentialSign=1;
    Expr monomialExponent=integer(0);std::size_t nodes=0;
    const auto collect=[&](auto&& self,const Expr& factor,int sign,std::size_t depth)->bool {
        if (++nodes>128 || depth>24) return false;
        if (isOne(factor)) return true;
        if (isHead(factor,builtins,BuiltinId::Multiply)) {
            for (const auto& term:factor.asCall().arguments) if (!self(self,term,sign,depth+1)) return false;
            return true;
        }
        if (isHead(factor,builtins,BuiltinId::Divide) && factor.asCall().arguments.size()==2)
            return self(self,factor.asCall().arguments[0],sign,depth+1)
                && self(self,factor.asCall().arguments[1],-sign,depth+1);
        if (isHead(factor,builtins,BuiltinId::Exp) && factor.asCall().arguments.size()==1) {
            if (exponential) return false;
            exponential=&factor;exponentialSign=sign;return true;
        }
        const auto exponent=variablePowerExponent(factor,variable,builtins);
        if (!exponent) return false;
        monomialExponent=simplify(add(builtins,mathematics,angles,{monomialExponent,
            multiply(builtins,mathematics,angles,{integer(sign),*exponent})}),builtins,mathematics,angles);
        return true;
    };
    for (const Expr& factor:factors) if (!collect(collect,factor,1,0)) return std::nullopt;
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
        negate(builtins, mathematics, angles, multiply(builtins,mathematics,angles,{integer(exponentialSign),exponentSplit.constant})),
        builtins, mathematics, angles);
    Expr nu = simplify(
        add(builtins, mathematics, angles,
            {monomialExponent, integer(1)}),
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

// 実数と分かる辺との順序前提から，相手の単一パラメータの実数性を得る。
// 合成式の実数性から内側の記号を実数とみなす逆向き推論は行わない。
[[nodiscard]] mathematics::AssumptionSet conditionalOrderAssumptions(
    const mathematics::AssumptionSet& source,const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics) {
    auto result=source;
    const mathematics::KnowledgeContext knowledge{builtins,mathematics,result};
    for (const auto& predicate:source.predicates()) {
        const auto* order=std::get_if<mathematics::RelationPredicate>(&predicate);
        if (!order || (order->relation!=mathematics::RelationKind::Greater
            && order->relation!=mathematics::RelationKind::GreaterEqual
            && order->relation!=mathematics::RelationKind::Less
            && order->relation!=mathematics::RelationKind::LessEqual)) continue;
        if (order->lhs.isSymbol() && knowledge.facts(order->rhs).isProvablyReal())
            result.add(mathematics::elementOf(order->lhs,mathematics::NumericDomain::Real));
        if (order->rhs.isSymbol() && knowledge.facts(order->lhs).isProvablyReal())
            result.add(mathematics::elementOf(order->rhs,mathematics::NumericDomain::Real));
    }
    return result;
}

// 記号係数は証明された実数・符号条件だけを使う。数値標本で枝を選ばない。
struct ConditionalQuadraticPrimitive final {
    Expr primitive;
    Expr radicand;
    Expr leading;
    Expr offset;
    Rational exponent;
};

[[nodiscard]] std::optional<Expr> tryAffineReciprocalPower(
    const Expr& source, const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins, const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles, const mathematics::AssumptionSet& sourceAssumptions) {
    const auto assumptions=conditionalOrderAssumptions(sourceAssumptions,builtins,mathematics);
    if (!isHead(source,builtins,BuiltinId::Divide) || source.asCall().arguments.size()!=2)
        return std::nullopt;
    const auto& args=source.asCall().arguments;
    if (containsVariable(args[0],variable) || !isHead(args[1],builtins,BuiltinId::Power)
        || args[1].asCall().arguments.size()!=2
        || !domainConditionsProven(args[0],builtins,mathematics,assumptions)) return std::nullopt;
    const auto& powerArgs=args[1].asCall().arguments;
    const auto exponent=expression::exact::realRational(powerArgs[1]);
    if (!exponent || *exponent<=Rational{}) return std::nullopt;
    const auto affine=toExpressionPolynomial(powerArgs[0],variable,builtins,mathematics,angles,{1,32});
    if (!affine || affine->degree()!=1
        || !domainConditionsProven(affine->coefficient(0),builtins,mathematics,assumptions)
        || !domainConditionsProven(affine->coefficient(1),builtins,mathematics,assumptions)) return std::nullopt;
    const mathematics::KnowledgeContext knowledge{builtins,mathematics,assumptions};
    if (knowledge.prove(mathematics::relation(mathematics::RelationKind::NotEqual,
            affine->coefficient(1),integer(0)))!=mathematics::TruthValue::True) return std::nullopt;
    evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::IntegrationCandidate);
    const Rational next=Rational{BigInt{1}}-*exponent;
    if (next<Rational{})
        return divide(builtins,mathematics,angles,negate(builtins,mathematics,angles,args[0]),
            multiply(builtins,mathematics,angles,{affine->coefficient(1),rational(-next),
                power(builtins,mathematics,angles,powerArgs[0],rational(-next))}));
    const Expr primitive=next.isZero() ? call(builtins,BuiltinId::Log,{powerArgs[0]})
        : divide(builtins,mathematics,angles,power(builtins,mathematics,angles,powerArgs[0],rational(next)),rational(next));
    return multiply(builtins,mathematics,angles,{args[0],
        divide(builtins,mathematics,angles,primitive,affine->coefficient(1))});
}

[[nodiscard]] std::optional<ConditionalQuadraticPrimitive> tryConditionalQuadraticPrimitive(
    const Expr& source, const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins, const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles, const mathematics::AssumptionSet& sourceAssumptions) {
    const auto assumptions=conditionalOrderAssumptions(sourceAssumptions,builtins,mathematics);
    const auto split=splitConstantFactor(source,variable,builtins,mathematics,angles);
    if (!domainConditionsProven(split.constant,builtins,mathematics,assumptions)) return std::nullopt;
    Expr base=split.dependent,outsideFactor=split.constant;Rational exponent{BigInt{1}};
    if (isHead(base,builtins,BuiltinId::Divide) && base.asCall().arguments.size()==2
        && !containsVariable(base.asCall().arguments[0],variable)) {
        const Expr numerator=base.asCall().arguments[0];
        if (!domainConditionsProven(numerator,builtins,mathematics,assumptions)) return std::nullopt;
        outsideFactor=multiply(builtins,mathematics,angles,{outsideFactor,numerator});
        base=Expr{base.asCall().arguments[1]};exponent=Rational{BigInt{-1}};
    }
    if (isHead(base,builtins,BuiltinId::Sqrt) && base.asCall().arguments.size()==1) {
        exponent*=Rational{BigInt{1},BigInt{2}};base=Expr{base.asCall().arguments[0]};
    } else if (isHead(base,builtins,BuiltinId::Power) && base.asCall().arguments.size()==2) {
        const auto value=expression::exact::realRational(base.asCall().arguments[1]);if (!value) return std::nullopt;
        exponent*=*value;base=Expr{base.asCall().arguments[0]};
    }
    if (exponent!=Rational{BigInt{-1}} && exponent!=Rational{BigInt{-1},BigInt{2}}
        && exponent!=Rational{BigInt{1},BigInt{2}}) return std::nullopt;
    const auto polynomial=toExpressionPolynomial(base,variable,builtins,mathematics,angles,{2,64});
    if (!polynomial || polynomial->degree()!=2) return std::nullopt;
    const auto& a=polynomial->coefficient(2);const auto& b=polynomial->coefficient(1);const auto& c=polynomial->coefficient(0);
    if (expression::exact::realRational(a) && expression::exact::realRational(b)
        && expression::exact::realRational(c)) return std::nullopt;
    const mathematics::KnowledgeContext knowledge{builtins,mathematics,assumptions};
    for (const auto& coefficient:{a,b,c})
        if (!knowledge.facts(coefficient).isProvablyReal()
            || !domainConditionsProven(coefficient,builtins,mathematics,assumptions)) return std::nullopt;
    DefiniteReflectionContext proof{variable,integer(0),integer(1),builtins,mathematics,angles,assumptions};
    const bool positive=proof.relation(mathematics::RelationKind::Greater,a,integer(0));
    if (!positive && !proof.relation(mathematics::RelationKind::Less,a,integer(0))) return std::nullopt;
    const Expr shift=proof.over(b,proof.times({integer(2),a}));
    const Expr offset=proof.minus(c,proof.over(power(builtins,mathematics,angles,b,integer(2)),proof.times({integer(4),a})));
    if (!proof.relation(mathematics::RelationKind::Greater,offset,integer(0))) return std::nullopt;
    evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::IntegrationCandidate);
    const Expr magnitude=positive ? a:proof.times({integer(-1),a});
    const Expr rootA=call(builtins,BuiltinId::Sqrt,{magnitude}),rootOffset=call(builtins,BuiltinId::Sqrt,{offset});
    const Expr centered=proof.plus({Expr{variable},shift});
    const Expr argument=proof.over(proof.times({rootA,centered}),rootOffset);
    Expr primitive=integer(0);
    if (exponent==Rational{BigInt{-1}}) {
        primitive=proof.over(call(builtins,positive ? BuiltinId::Atan:BuiltinId::Atanh,{argument}),proof.times({rootA,rootOffset}));
        if (positive) primitive=proof.times({primitive,radiansPerInverseAngleUnit(builtins,mathematics,angles)});
    } else {
        Expr inverseRootPrimitive=proof.over(call(builtins,positive ? BuiltinId::Asinh:BuiltinId::Asin,{argument}),rootA);
        if (!positive) inverseRootPrimitive=proof.times({inverseRootPrimitive,radiansPerInverseAngleUnit(builtins,mathematics,angles)});
        primitive=exponent==Rational{BigInt{-1},BigInt{2}} ? inverseRootPrimitive
            : proof.over(proof.plus({proof.times({centered,call(builtins,BuiltinId::Sqrt,{base})}),
                proof.times({offset,inverseRootPrimitive})}),integer(2));
    }
    return ConditionalQuadraticPrimitive{proof.times({outsideFactor,primitive}),base,a,offset,exponent};
}

[[nodiscard]] std::optional<Expr> tryConditionalQuadraticDefiniteIntegral(
    const Expr& source,const expression::Symbol& variable,const Expr& lower,const Expr& upper,
    const evaluation::BuiltinRegistry& builtins,const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,const mathematics::AssumptionSet& sourceAssumptions) {
    const auto assumptions=conditionalOrderAssumptions(sourceAssumptions,builtins,mathematics);
    if (containsNonFiniteValue(lower) || containsNonFiniteValue(upper)
        || !boundsAreProvablyReal(lower,upper,builtins,mathematics,assumptions)) return std::nullopt;
    const auto match=tryConditionalQuadraticPrimitive(source,variable,builtins,mathematics,angles,assumptions);
    if (!match) return std::nullopt;
    DefiniteReflectionContext proof{variable,lower,upper,builtins,mathematics,angles,assumptions};
    if (!proof.relation(mathematics::RelationKind::Less,lower,upper)) {
        const Expr width=simplification::fullSimplify(proof.minus(upper,lower),
            simplification::SimplificationContext{builtins,mathematics,angles,assumptions},{16});
        if (!proof.relation(mathematics::RelationKind::Greater,width,integer(0))) return std::nullopt;
    }
    if (proof.relation(mathematics::RelationKind::Less,match->leading,integer(0))) {
        // 下向き二次式は両端の非負性から開区間の正値性を得る。
        // 逆一次冪は端点の真の極を許さない。根号の端点零は可積分である。
        const auto order=match->exponent==Rational{BigInt{-1}} ? mathematics::RelationKind::Greater:mathematics::RelationKind::GreaterEqual;
        for (const auto& endpoint:{lower,upper})
            if (!proof.relation(order,simplification::fullSimplify(
                    proof.normalized(substituteSymbol(match->radicand,variable,endpoint)),
                    simplification::SimplificationContext{builtins,mathematics,angles,assumptions},{16}),integer(0))) return std::nullopt;
    }
    const auto endpointValue=[&](const Expr& endpoint) {
        return simplification::fullSimplify(proof.normalized(substituteSymbol(match->primitive,variable,endpoint)),
            simplification::SimplificationContext{builtins,mathematics,angles,assumptions},{16});
    };
    return proof.minus(endpointValue(upper),endpointValue(lower));
}

// 正の一次尺度だけを分離し，元の開区間の実主値を保ったEuler積分へ写す。
[[nodiscard]] std::optional<Expr> tryAffineEulerBetaIntegral(
    const Expr& source,const expression::Symbol& variable,const Expr& lower,const Expr& upper,
    const evaluation::BuiltinRegistry& builtins,const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,const mathematics::AssumptionSet& sourceAssumptions) {
    const auto assumptions=conditionalOrderAssumptions(sourceAssumptions,builtins,mathematics);
    if (containsNonFiniteValue(lower) || containsNonFiniteValue(upper)
        || !boundsAreProvablyReal(lower,upper,builtins,mathematics,assumptions)) return std::nullopt;
    DefiniteReflectionContext proof{variable,lower,upper,builtins,mathematics,angles,assumptions};
    if (!proof.relation(mathematics::RelationKind::Greater,upper,lower)) {
        if (proof.relation(mathematics::RelationKind::Greater,lower,upper)) {
            const auto forward=tryAffineEulerBetaIntegral(source,variable,upper,lower,builtins,mathematics,angles,assumptions);
            if (forward) return proof.times({integer(-1),*forward});
        }
        return std::nullopt;
    }
    Expr leftExponent=integer(0),rightExponent=integer(0);bool seenLeft=false,seenRight=false;
    std::vector<Expr> outside;std::size_t nodes=0;
    const auto collect=[&](auto&& self,const Expr& value,int sign,std::size_t depth)->bool {
        if (++nodes>128 || depth>24) return false;
        if (!containsVariable(value,variable)) {
            if (!domainConditionsProven(value,builtins,mathematics,assumptions)
                || (sign<0 && !proof.relation(mathematics::RelationKind::NotEqual,value,integer(0)))) return false;
            outside.push_back(sign>0 ? value:proof.over(integer(1),value));return true;
        }
        if (isHead(value,builtins,BuiltinId::Multiply)) {
            for (const auto& term:value.asCall().arguments) if (!self(self,term,sign,depth+1)) return false;
            return true;
        }
        if (isHead(value,builtins,BuiltinId::Divide) && value.asCall().arguments.size()==2)
            return self(self,value.asCall().arguments[0],sign,depth+1)
                && self(self,value.asCall().arguments[1],-sign,depth+1);
        Expr base=value,exponent=integer(sign);
        if (isHead(base,builtins,BuiltinId::Power) && base.asCall().arguments.size()==2) {
            exponent=proof.times({integer(sign),base.asCall().arguments[1]});base=Expr{base.asCall().arguments[0]};
        } else if (isHead(base,builtins,BuiltinId::Sqrt) && base.asCall().arguments.size()==1) {
            exponent=rational(Rational{BigInt{sign},BigInt{2}});base=Expr{base.asCall().arguments[0]};
        }
        if (containsVariable(exponent,variable) || !domainConditionsProven(exponent,builtins,mathematics,assumptions)) return false;
        const auto affine=toExpressionPolynomial(base,variable,builtins,mathematics,angles,{1,32});
        if (!affine || affine->degree()!=1) return false;
        const Expr rate=affine->coefficient(1);
        const bool left=proof.relation(mathematics::RelationKind::Greater,rate,integer(0))
            && proof.relation(mathematics::RelationKind::Equal,proof.plus({affine->coefficient(0),proof.times({rate,lower})}),integer(0));
        const bool right=proof.relation(mathematics::RelationKind::Less,rate,integer(0))
            && proof.relation(mathematics::RelationKind::Equal,proof.plus({affine->coefficient(0),proof.times({rate,upper})}),integer(0));
        if (!left && !right) return false;
        const Expr scale=left ? rate:proof.times({integer(-1),rate});
        if (!domainConditionsProven(scale,builtins,mathematics,assumptions)) return false;
        if (!isOne(scale)) outside.push_back(power(builtins,mathematics,angles,scale,exponent));
        if (left) {seenLeft=true;leftExponent=proof.plus({leftExponent,exponent});}
        else {seenRight=true;rightExponent=proof.plus({rightExponent,exponent});}
        return true;
    };
    if (!collect(collect,source,1,0) || !seenLeft || !seenRight) return std::nullopt;
    const Expr a=proof.plus({leftExponent,integer(1)}),b=proof.plus({rightExponent,integer(1)});
    if (!proof.relation(mathematics::RelationKind::Greater,a,integer(0))
        || !proof.relation(mathematics::RelationKind::Greater,b,integer(0))) return std::nullopt;
    evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::IntegrationCandidate,nodes);
    const Expr width=proof.minus(upper,lower),widthExponent=proof.plus({leftExponent,rightExponent,integer(1)});
    if (!isZero(widthExponent) && !isOne(width)) outside.push_back(power(builtins,mathematics,angles,width,widthExponent));
    outside.push_back(finiteBetaValue(a,b,builtins,mathematics,angles,assumptions));
    return proof.times(std::move(outside));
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

    if (auto quadratic=tryConditionalQuadraticDefiniteIntegral(expression,variable,lower,upper,
            builtins,mathematics,angles,assumptions)) return *quadratic;
    if (auto affineBeta=tryAffineEulerBetaIntegral(expression,variable,lower,upper,
            builtins,mathematics,angles,assumptions)) return *affineBeta;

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
                evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::IntegrationCandidate);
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

bool exactArithmeticIdentity(const Expr& lhs,const Expr& rhs,const evaluation::BuiltinRegistry& builtins) {
    return PrimitiveIdentityProof{builtins}.zero(call(builtins,BuiltinId::Subtract,{lhs,rhs}));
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
    Expr primitive=integer(0);
    if (auto affine=tryAffineReciprocalPower(prepared,variable,builtins,mathematics,angles,assumptions)) primitive=*affine;
    else if (auto quadratic=tryConditionalQuadraticPrimitive(prepared,variable,builtins,mathematics,angles,assumptions)) primitive=quadratic->primitive;
    else primitive=integrateCore(prepared,variable,builtins,mathematics,angles,0);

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
    const auto pathAssumptions=realPathAssumptions(assumptions,variable);
    const simplification::SimplificationContext context{
        builtins, mathematics, angles, pathAssumptions};
    const Expr prepared = simplification::Simplifier{}.simplify(expression, context);
    const bool boundsDefined=domainConditionsProven(lower,builtins,mathematics,pathAssumptions)
        && domainConditionsProven(upper,builtins,mathematics,pathAssumptions);
    const auto lowerRational = expression::exact::realRational(lower), upperRational = expression::exact::realRational(upper);
    if (lowerRational && upperRational && *upperRational < *lowerRational)
        return negate(builtins,mathematics,angles,integrateExpression(expression,variable,upper,lower,
            builtins,mathematics,angles,infinitySymbol,assumptions));
    if (boundsDefined && !containsNonFiniteValue(lower) && !containsNonFiniteValue(upper)
        && boundsAreProvablyReal(lower,upper,builtins,mathematics,pathAssumptions)) {
        DefiniteReflectionContext order{variable,lower,upper,builtins,mathematics,angles,pathAssumptions};
        if (order.relation(mathematics::RelationKind::Greater,lower,upper))
            return negate(builtins,mathematics,angles,integrateExpression(expression,variable,upper,lower,
                builtins,mathematics,angles,infinitySymbol,pathAssumptions));
    }
    if (boundsDefined) {
        if (isHead(prepared,builtins,BuiltinId::Abs) && prepared.asCall().arguments.size()==1 && isHead(prepared.asCall().arguments[0],builtins,BuiltinId::Cases)) {
            std::vector<Expr> branches;
            for (const auto& branch:prepared.asCall().arguments[0].asCall().arguments) {
                const auto view=detail::caseBranchView(branch,builtins);if (!view) {branches.clear();break;}
                branches.push_back(detail::makeCaseBranch(builtins,call(builtins,BuiltinId::Abs,{*view->value}),view->condition ? std::optional{*view->condition}:std::nullopt));
            }
            if (!branches.empty()) return integrateExpression(detail::makeCases(builtins,std::move(branches)),variable,lower,upper,builtins,mathematics,angles,infinitySymbol,pathAssumptions);
        }
        if (auto logarithmic=tryLogTrigDefiniteIntegral(prepared,variable,lower,upper,builtins,mathematics,angles,pathAssumptions))
        {
            auto resultContext=context;resultContext.assumeExpressionsDefined=true;
            return simplification::fullSimplify(*logarithmic,resultContext,{48});
        }
        if (auto linear=tryFiniteIntegralLinearity(prepared,variable,lower,upper,builtins,mathematics,angles,infinitySymbol,pathAssumptions))
            return simplification::Simplifier{}.simplify(*linear,context);
        if (auto periodic=tryPeriodicIntegral(prepared,variable,lower,upper,builtins,mathematics,angles,infinitySymbol,pathAssumptions))
            return simplification::Simplifier{}.simplify(*periodic,context);
        if (auto cosineRoot=tryRealCosineRootIntegral(prepared,variable,lower,upper,builtins,mathematics,angles,infinitySymbol,pathAssumptions))
            return simplification::Simplifier{}.simplify(*cosineRoot,context);
        if (auto radial=tryRadialBetaIntegral(prepared,variable,lower,upper,builtins,mathematics,angles,pathAssumptions))
            return simplification::Simplifier{}.simplify(*radial,context);
        if (auto wallis=tryWallisIntegral(prepared,variable,lower,upper,builtins,mathematics,angles,pathAssumptions))
            return simplification::Simplifier{}.simplify(*wallis,context);
        if (auto reciprocal=tryReciprocalIntegral(prepared,variable,lower,upper,builtins,mathematics,angles,infinitySymbol,pathAssumptions))
            return *reciprocal;
        if (auto parameter=tryFiniteExponentialParameterIntegral(prepared,variable,lower,upper,builtins,mathematics,angles,infinitySymbol,pathAssumptions))
            return simplification::Simplifier{}.simplify(*parameter,context);
        if (auto pieces=tryBoundedPiecewiseIntegral(prepared,variable,lower,upper,builtins,mathematics,angles,infinitySymbol,pathAssumptions))
            return simplification::Simplifier{}.simplify(*pieces,context);
    }
    if (auto pieces = tryFinitePiecewiseIntegral(prepared,variable,lower,upper,builtins,mathematics,angles,infinitySymbol,
            realPathAssumptions(assumptions,variable)))
        return simplification::Simplifier{}.simplify(*pieces,context);
    if (auto symmetry=tryDefiniteReflection(prepared,variable,lower,upper,builtins,mathematics,angles,
            infinitySymbol,pathAssumptions)) return simplification::Simplifier{}.simplify(*symmetry,context);
    if (auto known = tryAssumptionAwareDefiniteIntegral(
            prepared, variable, lower, upper, builtins, mathematics, angles,
            infinitySymbol, pathAssumptions))
        return *known;

    Expr primitive = integrateCore(prepared, variable, builtins, mathematics, angles, 0);
    primitive = simplification::Simplifier{}.simplify(primitive, context);
    if (containsHead(primitive, builtins, BuiltinId::SymbolicIntegral)) {
        return call(builtins, BuiltinId::SymbolicIntegral, {
            expression,
            Expr::array({3}, {Expr{variable}, lower, upper})});
    }

    if (!primitiveBranchChartsSafe(primitive,variable,lower,upper,builtins,mathematics,angles,pathAssumptions))
        return call(builtins,BuiltinId::SymbolicIntegral,{expression,Expr::array({3},{Expr{variable},lower,upper})});

    if (boundsDefined) {
        if (auto punctured=tryPuncturedFiniteIntegral(prepared,primitive,variable,lower,upper,builtins,mathematics,angles,infinitySymbol,pathAssumptions))
            return simplification::Simplifier{}.simplify(*punctured,context);
    }

    if (requiresEulerConstantField(prepared,variable,builtins)
        && (containsHead(primitive,builtins,BuiltinId::Log) || containsHead(primitive,builtins,BuiltinId::Atanh)
            || containsHead(primitive,builtins,BuiltinId::Atan)))
        return call(builtins,BuiltinId::SymbolicIntegral,{expression,Expr::array({3},{Expr{variable},lower,upper})});

    if ((containsHead(primitive, builtins, BuiltinId::Tan) || containsHead(primitive, builtins, BuiltinId::Cot))
        && !certifyOnNumericRealInterval(primitive, variable, lower, upper, builtins, mathematics, angles)) {
        if (auto connected = tryConnectedWeierstrassDefinite(
                prepared, variable, lower, upper, builtins, mathematics, angles, assumptions))
            return simplification::Simplifier{}.simplify(*connected, context);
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
            if (detail::realContinuityOnOpenInterval(prepared,variable,lower,upper,builtins,mathematics,angles,assumptions)
                    == mathematics::TruthValue::True) {
                if (auto connected = tryCertifiedFinitePrimitive(primitive,variable,lower,upper,builtins,mathematics,angles,
                        infinitySymbol,realPathAssumptions(assumptions,variable)))
                    return simplification::Simplifier{}.simplify(*connected,context);
            }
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

    // tan/cot置換の原始函数は局所表示である。置換のpoleを跨いだ端点差を
    // 大域的な定積分とみなさない。証明できない場合は元の束縛変数を保って保持する。
    if ((containsHead(primitive, builtins, BuiltinId::Tan) || containsHead(primitive, builtins, BuiltinId::Cot))
        && !certifyOnNumericRealInterval(
            primitive, variable, lower, upper, builtins, mathematics, angles)) {
        return call(builtins, BuiltinId::SymbolicIntegral, {
            expression, Expr::array({3}, {Expr{variable}, lower, upper})});
    }
    // 根号を含む有理式のEuler/代数primitiveでは，共役ノルムやLog/Atanhの局所表示を接続確認する。
    if (containsDependentRadical(prepared,variable,builtins)
        && (containsHead(primitive,builtins,BuiltinId::Log) || containsHead(primitive,builtins,BuiltinId::Atanh))) {
        if (auto connected = tryCertifiedFinitePrimitive(primitive,variable,lower,upper,builtins,mathematics,angles,
                infinitySymbol,realPathAssumptions(assumptions,variable)))
            return simplification::Simplifier{}.simplify(*connected,context);
        return call(builtins,BuiltinId::SymbolicIntegral,{expression,Expr::array({3},{Expr{variable},lower,upper})});
    }
    try {
        Expr high = endpointPrimitiveValue(primitive,variable,upper,LimitDirection::Left,
            builtins,mathematics,angles,infinitySymbol,realPathAssumptions(assumptions,variable));
        Expr low = endpointPrimitiveValue(primitive,variable,lower,LimitDirection::Right,
            builtins,mathematics,angles,infinitySymbol,realPathAssumptions(assumptions,variable));
        if (containsHead(high,builtins,BuiltinId::Limit) || containsHead(low,builtins,BuiltinId::Limit))
            return call(builtins,BuiltinId::SymbolicIntegral,{expression,Expr::array({3},{Expr{variable},lower,upper})});
        return subtractEndpointValues(
            std::move(high), std::move(low), builtins, mathematics, angles,
            infinitySymbol, assumptions, expression, variable, lower, upper);
    }
    catch (const error::CalcError& failure) {
        // 被積分函数の安全性は既に確認済みである。候補原始函数の端点の穴を
        // 入力のDomainErrorへ読み替えず，資源制限等だけ通常どおり伝播させる。
        if (failure.type() != error::CalcErrorType::Domain)
            throw;
        return call(builtins, BuiltinId::SymbolicIntegral, {
            expression, Expr::array({3}, {Expr{variable}, lower, upper})});
    }
}

} // namespace mmcal::symbolic
