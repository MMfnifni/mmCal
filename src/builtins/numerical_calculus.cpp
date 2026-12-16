// 数値微分・保証付き数値積分
#include "numerical_calculus.hpp"

#include "approximation/approximation_context.hpp"
#include "approximation/certification_error.hpp"
#include "approximation/certified_evaluator.hpp"
#include "approximation/expression_interval.hpp"
#include "approximation/complex_interval.hpp"
#include "approximation/real_interval.hpp"
#include "error/error_message.hpp"
#include "expression/exact_value.hpp"
#include "evaluation/iterator_spec.hpp"
#include "evaluation/evaluation_budget.hpp"
#include "mathematics/definedness.hpp"
#include "numeric/big_int.hpp"
#include "numeric/integer_algorithms.hpp"
#include "numeric/complex_decimal_approximation.hpp"
#include "numeric/decimal_approximation.hpp"
#include "numeric/number.hpp"
#include "numeric/rational.hpp"
#include "numeric/rational_rounding.hpp"
#include "symbolic/differentiation.hpp"
#include "symbolic/algebra_transforms.hpp"
#include "symbolic/risch_core.hpp"
#include "symbolic/regularity.hpp"
#include "symbolic/limit.hpp"
#include "symbolic/substitution.hpp"
#include "simplification/simplification_context.hpp"
#include "simplification/simplifier.hpp"

#include <algorithm>
#include <cstddef>
#include <iterator>
#include <limits>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace mmcal::builtins {
namespace {

using approximation::CertifiedBinding;
using approximation::CertifiedEvaluator;
using approximation::CertifiedValue;
using approximation::ComplexInterval;
using approximation::RealInterval;
using evaluation::BuiltinId;
using expression::Expr;
using numeric::BigInt;
using numeric::Number;
using numeric::Rational;

constexpr std::size_t defaultDigits = 16;
constexpr std::size_t maximumSubintervals = 1U << 18;
constexpr std::size_t newtonCotesDegree = 8;
constexpr std::size_t adaptiveTaylorDegree = 16;
constexpr std::size_t adaptiveTaylorDerivativeOrder = adaptiveTaylorDegree + 1;
constexpr std::size_t maximumAdaptiveDepth = 64;

[[nodiscard]] Rational rational(std::int64_t value) {
    return Rational{BigInt{value}};
}

[[nodiscard]] Rational rationalFromSize(std::size_t value) {
    return Rational{BigInt::parse(std::to_string(value))};
}

[[nodiscard]] Rational absRational(const Rational& value) {
    return value.numerator().isNegative() ? -value : value;
}

[[nodiscard]] Rational maxAbs(const RealInterval& interval) {
    const Rational lower = absRational(interval.lower().toRational());
    const Rational upper = absRational(interval.upper().toRational());
    return lower < upper ? upper : lower;
}



[[nodiscard]] Expr simplifyExpression(
    Expr expression,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    return simplification::Simplifier{}.simplify(
        expression,
        simplification::SimplificationContext{registry, mathematics, angles});
}

[[nodiscard]] Expr addExpression(
    Expr lhs, Expr rhs,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    return simplifyExpression(
        Expr::call(registry.symbol(BuiltinId::Add), {std::move(lhs), std::move(rhs)}),
        registry, mathematics, angles);
}

[[nodiscard]] Expr subtractExpression(
    Expr lhs, Expr rhs,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    return simplifyExpression(
        Expr::call(registry.symbol(BuiltinId::Subtract), {std::move(lhs), std::move(rhs)}),
        registry, mathematics, angles);
}

[[nodiscard]] Expr multiplyExpression(
    Expr lhs, Expr rhs,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    return simplifyExpression(
        Expr::call(registry.symbol(BuiltinId::Multiply), {std::move(lhs), std::move(rhs)}),
        registry, mathematics, angles);
}

[[nodiscard]] bool containsDerivativeCall(const Expr& expression, const evaluation::BuiltinRegistry& registry) {
    if (expression.isCall()) {
        if (expression.asCall().head.sameIdentity(registry.symbol(BuiltinId::Derivative)))
            return true;
        for (const Expr& argument : expression.asCall().arguments)
            if (containsDerivativeCall(argument, registry))
                return true;
    }
    if (expression.isArray())
        for (const Expr& element : expression.asArray().storedExpressions())
            if (containsDerivativeCall(element, registry))
                return true;
    return false;
}

[[nodiscard]] CertifiedValue addValue(
    const CertifiedValue& lhs, const CertifiedValue& rhs, std::size_t bits) {
    if (lhs.isReal() && rhs.isReal())
        return CertifiedValue{approximation::add(lhs.asReal(), rhs.asReal(), bits)};
    return CertifiedValue{approximation::add(lhs.toComplex(), rhs.toComplex(), bits)};
}

[[nodiscard]] CertifiedValue scaleValue(
    const CertifiedValue& value, const Rational& factor, std::size_t bits) {
    const RealInterval scalar = RealInterval::fromRational(factor, bits);
    if (value.isReal())
        return CertifiedValue{approximation::multiply(value.asReal(), scalar, bits)};
    return CertifiedValue{approximation::multiply(
        value.asComplex(), ComplexInterval::fromReal(scalar), bits)};
}

[[nodiscard]] RealInterval inflate(const RealInterval& interval, const Rational& error, std::size_t bits) {
    return RealInterval::fromRationalBounds(
        interval.lower().toRational() - error,
        interval.upper().toRational() + error,
        bits);
}

[[nodiscard]] CertifiedValue inflate(
    const CertifiedValue& value,
    const Rational& realError,
    const Rational& imaginaryError,
    std::size_t bits) {
    if (value.isReal())
        return CertifiedValue{inflate(value.asReal(), realError, bits)};
    return CertifiedValue{ComplexInterval{
        inflate(value.asComplex().real(), realError, bits),
        inflate(value.asComplex().imaginary(), imaginaryError, bits)}};
}

[[nodiscard]] std::optional<CertifiedValue> encloseAt(
    const CertifiedEvaluator& evaluator,
    const Expr& expression,
    const expression::Symbol& variable,
    const Rational& point,
    std::size_t bits,
    CertifiedEvaluator::EnclosureKind enclosureKind) {
    const CertifiedBinding binding{
        variable,
        CertifiedValue{RealInterval::fromRational(point, bits)}};
    return evaluator.enclose(
        expression, bits, std::span<const CertifiedBinding>{&binding, 1}, enclosureKind);
}

[[nodiscard]] std::optional<CertifiedValue> encloseOn(
    const CertifiedEvaluator& evaluator,
    const Expr& expression,
    const expression::Symbol& variable,
    const Rational& lower,
    const Rational& upper,
    std::size_t bits,
    CertifiedEvaluator::EnclosureKind enclosureKind) {
    const CertifiedBinding binding{
        variable,
        CertifiedValue{RealInterval::fromRationalBounds(lower, upper, bits)}};
    return evaluator.enclose(
        expression, bits, std::span<const CertifiedBinding>{&binding, 1}, enclosureKind);
}

struct ErrorBound final {
    Rational real{BigInt{0}};
    Rational imaginary{BigInt{0}};
};

[[nodiscard]] std::vector<Rational> multiplyPolynomialByLinear(
    const std::vector<Rational>& polynomial,
    const Rational& constant,
    const Rational& linear) {
    std::vector<Rational> result(polynomial.size() + 1, Rational{BigInt{0}});
    for (std::size_t i = 0; i < polynomial.size(); ++i) {
        result[i] += polynomial[i] * constant;
        result[i + 1] += polynomial[i] * linear;
    }
    return result;
}

[[nodiscard]] Rational evaluatePolynomial(
    const std::vector<Rational>& coefficients,
    const Rational& x) {
    Rational result{BigInt{0}};
    for (std::size_t i = coefficients.size(); i-- > 0;)
        result = result * x + coefficients[i];
    return result;
}

[[nodiscard]] std::vector<Rational> antiderivative(
    const std::vector<Rational>& polynomial) {
    std::vector<Rational> result(polynomial.size() + 1, Rational{BigInt{0}});
    for (std::size_t i = 0; i < polynomial.size(); ++i)
        result[i + 1] = polynomial[i] / rationalFromSize(i + 1);
    return result;
}

struct NewtonCotesRule final {
    std::size_t degree = 0;
    std::vector<Rational> weights;
    Rational absoluteRemainderIntegral{BigInt{0}};
};

[[nodiscard]] NewtonCotesRule buildNewtonCotesRule(std::size_t degree) {
    NewtonCotesRule rule;
    rule.degree = degree;
    rule.weights.reserve(degree + 1);
    const Rational endpoint = rationalFromSize(degree);

    // Lagrange基底をexact Rational多項式として構築し、[0,m]で積分する。
    for (std::size_t i = 0; i <= degree; ++i) {
        std::vector<Rational> basis{Rational{BigInt{1}}};
        Rational denominator{BigInt{1}};
        for (std::size_t j = 0; j <= degree; ++j) {
            if (j == i)
                continue;
            basis = multiplyPolynomialByLinear(
                basis, -rationalFromSize(j), Rational{BigInt{1}});
            const BigInt difference = BigInt::parse(std::to_string(i))
                - BigInt::parse(std::to_string(j));
            denominator *= Rational{difference};
        }
        for (Rational& coefficient : basis)
            coefficient /= denominator;
        const auto integral = antiderivative(basis);
        rule.weights.push_back(evaluatePolynomial(integral, endpoint));
    }

    // 補間剰余の product(t-i) は各整数区間で符号一定。Integrate|product| dt を区間ごとにexactに積分して誤差定数を得る。
    std::vector<Rational> nodal{Rational{BigInt{1}}};
    for (std::size_t j = 0; j <= degree; ++j)
        nodal = multiplyPolynomialByLinear(
            nodal, -rationalFromSize(j), Rational{BigInt{1}});
    const auto nodalIntegral = antiderivative(nodal);
    Rational absoluteIntegral{BigInt{0}};
    for (std::size_t j = 0; j < degree; ++j) {
        const Rational a = rationalFromSize(j);
        const Rational b = rationalFromSize(j + 1);
        absoluteIntegral += absRational(
            evaluatePolynomial(nodalIntegral, b) - evaluatePolynomial(nodalIntegral, a));
    }
    rule.absoluteRemainderIntegral = std::move(absoluteIntegral);
    return rule;
}

[[nodiscard]] const NewtonCotesRule& integrationRule() {
    static const NewtonCotesRule rule = buildNewtonCotesRule(newtonCotesDegree);
    return rule;
}

[[nodiscard]] ErrorBound compositeNewtonCotesErrorBound(
    const CertifiedValue& derivativeRange,
    const Rational& totalWidth,
    std::size_t subintervals) {
    const NewtonCotesRule& rule = integrationRule();
    const Rational n = rationalFromSize(subintervals);
    const Rational h = absRational(totalWidth) / n;
    const Rational panelCount = n / rationalFromSize(rule.degree);
    const Rational coefficient = panelCount
        * numeric::pow(h, static_cast<std::uint64_t>(rule.degree + 2))
        * rule.absoluteRemainderIntegral
        / Rational{numeric::factorial(static_cast<std::uint64_t>(rule.degree + 1))};

    ErrorBound result;
    if (derivativeRange.isReal()) {
        result.real = coefficient * maxAbs(derivativeRange.asReal());
        return result;
    }
    result.real = coefficient * maxAbs(derivativeRange.asComplex().real());
    result.imaginary = coefficient * maxAbs(derivativeRange.asComplex().imaginary());
    return result;
}

[[nodiscard]] ErrorBound adaptiveTaylorErrorBound(
    const CertifiedValue& derivativeRange,
    const Rational& totalWidth) {
    // degree 16の中心Taylor多項式に対する積分剰余。
    const Rational halfWidth = absRational(totalWidth) / rational(2);
    const Rational coefficient = rational(2)
        * numeric::pow(
            halfWidth,
            static_cast<std::uint64_t>(adaptiveTaylorDegree + 2))
        / Rational{numeric::factorial(
            static_cast<std::uint64_t>(adaptiveTaylorDegree + 2))};

    ErrorBound result;
    if (derivativeRange.isReal()) {
        result.real = coefficient * maxAbs(derivativeRange.asReal());
        return result;
    }
    result.real = coefficient * maxAbs(derivativeRange.asComplex().real());
    result.imaginary = coefficient * maxAbs(derivativeRange.asComplex().imaginary());
    return result;
}

[[nodiscard]] std::optional<CertifiedValue> integrateWithPanels(
    const CertifiedEvaluator& evaluator,
    const Expr& integrand,
    const expression::Symbol& variable,
    const Rational& lower,
    const Rational& upper,
    std::size_t subintervals,
    const ErrorBound& errorBound,
    std::size_t bits,
    CertifiedEvaluator::EnclosureKind enclosureKind) {
    const NewtonCotesRule& rule = integrationRule();
    const Rational h = (upper - lower) / rationalFromSize(subintervals);
    CertifiedValue total{RealInterval::fromRational(rational(0), bits)};
    for (std::size_t panel = 0; panel < subintervals; panel += rule.degree) {
        CertifiedValue panelValue{RealInterval::fromRational(rational(0), bits)};
        const Rational a = lower + h * rationalFromSize(panel);
        for (std::size_t node = 0; node <= rule.degree; ++node) {
            const Rational x = a + h * rationalFromSize(node);
            const auto value = encloseAt(
                evaluator, integrand, variable, x, bits, enclosureKind);
            if (!value)
                return std::nullopt;
            panelValue = addValue(
                panelValue,
                scaleValue(*value, rule.weights[node], bits),
                bits);
        }
        total = addValue(total, scaleValue(panelValue, h, bits), bits);
    }
    return inflate(total, errorBound.real, errorBound.imaginary, bits);
}

[[nodiscard]] Expr buildTaylorPanelFormula(
    std::span<const Expr> derivatives,
    const Rational& width,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    const Rational halfWidth = width / rational(2);
    std::vector<Expr> terms;
    terms.reserve(adaptiveTaylorDegree / 2 + 1);
    Rational oddPower = halfWidth;
    const Rational halfWidthSquared = halfWidth * halfWidth;
    for (std::size_t order = 0; order <= adaptiveTaylorDegree; order += 2) {
        // 対称区間の積分：integral_{-h}^{h} y^order/order! dy = 2 h^(order+1)/(order+1)!。
        const Rational coefficient = rational(2) * oddPower
            / Rational{numeric::factorial(static_cast<std::uint64_t>(order + 1))};
        terms.push_back(Expr::call(registry.symbol(BuiltinId::Multiply), {
            Expr{Number{coefficient}}, derivatives[order]}));
        oddPower *= halfWidthSquared;
    }
    Expr formula = Expr::call(registry.symbol(BuiltinId::Add), std::move(terms));
    // derivative towerの全項に共通するexp/trig因子を一度だけ評価できる形へ戻す。
    return symbolic::factorExpression(formula, registry, mathematics, angles);
}

[[nodiscard]] std::optional<CertifiedValue> integrateWithTaylorPanel(
    const CertifiedEvaluator& evaluator,
    const Expr& formula,
    const expression::Symbol& variable,
    const Rational& midpoint,
    const ErrorBound& errorBound,
    std::size_t bits,
    CertifiedEvaluator::EnclosureKind enclosureKind) {
    const auto value = encloseAt(
        evaluator, formula, variable, midpoint, bits, enclosureKind);
    if (!value)
        return std::nullopt;
    return inflate(*value, errorBound.real, errorBound.imaginary, bits);
}

struct AdaptivePanel final {
    Rational lower;
    Rational upper;
    ErrorBound certifiedError;
    ErrorBound informationError;
};

struct PendingPanel final {
    Rational lower;
    Rational upper;
    std::size_t depth = 0;
};

// Dependency between interval operands can create a spurious zero. Prove
// definedness on a covering partition before differentiating the source.
void certifyIntegrandDomain(const CertifiedEvaluator& evaluator, const Expr& integrand,
    const expression::Symbol& variable, std::size_t bits) {
    std::vector<PendingPanel> pending{{rational(-1), rational(1), 0}};
    while (!pending.empty()) {
        evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::CertifiedRefinement);
        const auto panel = std::move(pending.back());
        pending.pop_back();
        try {
            if (!encloseOn(evaluator, integrand, variable, panel.lower, panel.upper, bits,
                    CertifiedEvaluator::EnclosureKind::Information))
                throw approximation::CertifiedBackendUnsupported{"unsupported integrand"};
            continue;
        }
        catch (const std::domain_error&) {
            if (panel.depth >= maximumAdaptiveDepth) throw;
        }
        catch (const approximation::PrecisionInsufficient&) {
            if (panel.depth >= maximumAdaptiveDepth)
                error::throwCalcError(error::CalcErrorType::Domain,
                    "nintegrate could not certify that the integrand is defined throughout the interval");
        }
        const auto midpoint = (panel.lower + panel.upper) / rational(2);
        static_cast<void>(encloseAt(evaluator, integrand, variable, midpoint, bits,
            CertifiedEvaluator::EnclosureKind::Information));
        pending.push_back({midpoint, panel.upper, panel.depth + 1});
        pending.push_back({panel.lower, midpoint, panel.depth + 1});
    }
}

// (P/Q)^(k) = P_k/Q^(k+1). Keep Q factored to avoid exponential growth
// of the general quotient rule when bounding the quadrature remainder.
[[nodiscard]] std::optional<Expr> rationalErrorDerivative(const Expr& source,
    const expression::Symbol& variable, const Expr& mappedPoint, const Expr& scale,
    const expression::Symbol& parameter, const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics, const mathematics::AngleSemantics& angles) {
    if (!registry.isCallTo(source, BuiltinId::Divide) || source.asCall().arguments.size() != 2)
        return std::nullopt;
    const auto& args = source.asCall().arguments;
    const auto numerator = symbolic::substituteSymbol(args[0], variable, mappedPoint);
    const auto denominator = symbolic::substituteSymbol(args[1], variable, mappedPoint);
    auto p = symbolic::toRationalPolynomial(Expr::call(registry.symbol(BuiltinId::Multiply),
        {scale, numerator}), parameter, registry, {8, 64});
    const auto q = symbolic::toRationalPolynomial(denominator, parameter, registry, {8, 64});
    if (!p || !q || q->degree() == 0) return std::nullopt;
    const Expr reciprocal = Expr::call(registry.symbol(BuiltinId::Divide),
        {expression::exact::integer(1), denominator});
    if (symbolic::realRegularityOnInterval(reciprocal, parameter, expression::exact::integer(-1),
            expression::exact::integer(1), registry, mathematics, angles).orders[0] == mathematics::TruthValue::False)
        error::throwCalcError(error::CalcErrorType::Domain,
            "nintegrate denominator vanishes in the requested interval");
    using namespace symbolic::risch;
    const auto dq = differentiateRationalPolynomialExact(*q);
    for (std::size_t order = 1; order <= newtonCotesDegree + 1; ++order) {
        evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::EvaluationStep);
        *p = subtractRationalPolynomialsExact(
            multiplyRationalPolynomialsExact(differentiateRationalPolynomialExact(*p), *q),
            scaleRationalPolynomialExact(multiplyRationalPolynomialsExact(*p, dq), rationalFromSize(order)));
    }
    return Expr::call(registry.symbol(BuiltinId::Divide), {
        symbolic::polynomialToExpandedExpr(*p, parameter, registry),
        Expr::call(registry.symbol(BuiltinId::Power), {denominator,
            expression::exact::integer(newtonCotesDegree + 2)})});
}

[[nodiscard]] bool errorWithin(
    const ErrorBound& error,
    const Rational& tolerance) {
    return error.real <= tolerance && error.imaginary <= tolerance;
}

[[nodiscard]] std::optional<std::vector<AdaptivePanel>> buildAdaptivePanels(
    const CertifiedEvaluator& evaluator,
    const Expr& errorDerivative,
    const expression::Symbol& variable,
    const Rational& lower,
    const Rational& upper,
    const Rational& totalTolerance,
    std::size_t bits,
    bool useTaylorRule) {
    constexpr std::size_t maximumPanels = maximumSubintervals / newtonCotesDegree;
    const Rational totalWidth = absRational(upper - lower);
    std::vector<PendingPanel> pending{
        PendingPanel{lower, upper, 0}};
    std::vector<AdaptivePanel> accepted;

    const auto split = [&](PendingPanel panel) {
        if (panel.depth >= maximumAdaptiveDepth
            || accepted.size() + pending.size() >= maximumPanels) {
            error::throwCalcError(
                error::CalcErrorType::ResourceLimit,
                "nintegrate adaptive certified subdivision limit exceeded");
        }
        const Rational midpoint = (panel.lower + panel.upper) / rational(2);
        // stackの後入れ先出しでも左区間から決定的に処理する。
        pending.push_back(PendingPanel{midpoint, panel.upper, panel.depth + 1});
        pending.push_back(PendingPanel{panel.lower, midpoint, panel.depth + 1});
    };

    while (!pending.empty()) {
        evaluation::consumeEvaluationBudget(
            evaluation::EvaluationResource::CertifiedRefinement);
        PendingPanel panel = std::move(pending.back());
        pending.pop_back();

        std::optional<CertifiedValue> derivativeRange;
        try {
            derivativeRange = encloseOn(
                evaluator, errorDerivative, variable,
                panel.lower, panel.upper, bits,
                CertifiedEvaluator::EnclosureKind::Certified);
        }
        catch (const std::domain_error&) {
            // 区間演算上の広い包絡だけがpole/branch境界へ触れる場合があるため，
            // まず局所化して再試行する。深さ上限まで残る境界は真の特異点として扱う。
            if (panel.depth >= maximumAdaptiveDepth)
                error::throwCalcError(
                    error::CalcErrorType::Domain,
                    "nintegrate could not certify the integrand on a persistently singular subinterval");
            split(std::move(panel));
            continue;
        }
        catch (const approximation::PrecisionInsufficient& e) {
            if (!e.refinable() || panel.depth >= maximumAdaptiveDepth) throw;
            // A wide denominator enclosure can straddle zero even when its
            // midpoint is regular. Refine spatially before increasing bits.
            static_cast<void>(encloseAt(evaluator, errorDerivative, variable,
                (panel.lower + panel.upper) / rational(2), bits, CertifiedEvaluator::EnclosureKind::Certified));
            split(std::move(panel));
            continue;
        }
        if (!derivativeRange)
            return std::nullopt;

        const Rational width = panel.upper - panel.lower;
        const ErrorBound certifiedError = useTaylorRule
            ? adaptiveTaylorErrorBound(*derivativeRange, width)
            : compositeNewtonCotesErrorBound(
                *derivativeRange, width, newtonCotesDegree);
        // 各panelへ幅比例の誤差budgetを配るため，accepted panel全体の和は
        // totalToleranceを超えない。局所的に急峻な部分だけが二分される。
        const Rational localTolerance = totalTolerance
            * absRational(width) / totalWidth;
        if (!errorWithin(certifiedError, localTolerance)) {
            split(std::move(panel));
            continue;
        }

        const auto informationDerivativeRange = encloseOn(
            evaluator, errorDerivative, variable,
            panel.lower, panel.upper, bits,
            CertifiedEvaluator::EnclosureKind::Information);
        if (!informationDerivativeRange)
            return std::nullopt;
        accepted.push_back(AdaptivePanel{
            std::move(panel.lower), std::move(panel.upper), certifiedError,
            useTaylorRule
                ? adaptiveTaylorErrorBound(*informationDerivativeRange, width)
                : compositeNewtonCotesErrorBound(
                    *informationDerivativeRange, width, newtonCotesDegree)});
    }
    return accepted;
}

[[nodiscard]] std::optional<CertifiedValue> integrateAdaptivePanels(
    const CertifiedEvaluator& evaluator,
    const Expr& integrand,
    const expression::Symbol& variable,
    std::span<const AdaptivePanel> panels,
    std::span<const Expr> taylorDerivatives,
    bool useTaylorRule,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    std::size_t bits,
    CertifiedEvaluator::EnclosureKind enclosureKind) {
    CertifiedValue total{RealInterval::fromRational(rational(0), bits)};
    std::vector<std::pair<Rational, Expr>> taylorFormulas;
    for (const AdaptivePanel& panel : panels) {
        evaluation::consumeEvaluationBudget(
            evaluation::EvaluationResource::CertifiedRefinement);
        const ErrorBound& error = enclosureKind == CertifiedEvaluator::EnclosureKind::Certified
            ? panel.certifiedError
            : panel.informationError;
        std::optional<CertifiedValue> value;
        if (useTaylorRule) {
            const Rational width = panel.upper - panel.lower;
            auto formula = std::find_if(
                taylorFormulas.begin(), taylorFormulas.end(),
                [&](const auto& entry) { return entry.first == width; });
            if (formula == taylorFormulas.end()) {
                taylorFormulas.emplace_back(
                    width,
                    buildTaylorPanelFormula(
                        taylorDerivatives, width, registry, mathematics, angles));
                formula = std::prev(taylorFormulas.end());
            }
            value = integrateWithTaylorPanel(
                evaluator, formula->second, variable,
                (panel.lower + panel.upper) / rational(2),
                error, bits, enclosureKind);
        }
        else {
            value = integrateWithPanels(
                evaluator, integrand, variable, panel.lower, panel.upper,
                newtonCotesDegree, error, bits, enclosureKind);
        }
        if (!value)
            return std::nullopt;
        total = addValue(total, *value, bits);
    }
    return total;
}

[[nodiscard]] Rational decimalTolerance(std::size_t digits) {
    std::string denominator = "1";
    denominator.append(digits + 2, '0');
    return Rational{BigInt{1}, BigInt::parse(denominator)};
}

[[nodiscard]] std::size_t nextGuardDigits(std::size_t current) {
    const std::size_t growth = std::max<std::size_t>(8, current / 2);
    if (growth > std::numeric_limits<std::size_t>::max() - current)
        error::throwCalcError(error::CalcErrorType::Overflow, "Numerical precision is too large");
    return current + growth;
}

[[nodiscard]] bool exceedsLocalGuardBudget(
    std::size_t guardDigits,
    std::size_t requestedDigits) noexcept {
    constexpr std::size_t extraGuardDigits = 256;
    return guardDigits > extraGuardDigits
        && guardDigits - extraGuardDigits > requestedDigits;
}

// Retain the source domain even when differentiation cancels a factor.
void checkDerivativePointDomain(
    const Expr& source, const expression::Symbol& variable, const Expr& point,
    const evaluation::BuiltinRegistry& registry, const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    auto domain = mathematics::expressionDomainConditions(source, registry, mathematics);
    if (!domain)
        domain = mathematics::denominatorDomainConditions(source, registry, mathematics);
    for (const auto& guard : domain->predicates()) {
        const auto* relation = std::get_if<mathematics::RelationPredicate>(&guard);
        if (!relation || relation->relation != mathematics::RelationKind::NotEqual)
            continue;
        Expr lhs = symbolic::substituteSymbol(relation->lhs, variable, point);
        Expr rhs = symbolic::substituteSymbol(relation->rhs, variable, point);
        if (approximation::containsApproximateProvenance(lhs, registry)
            || approximation::containsApproximateProvenance(rhs, registry))
            continue;
        lhs = simplifyExpression(lhs, registry, mathematics, angles);
        rhs = simplifyExpression(rhs, registry, mathematics, angles);
        if (lhs.isNumber() && rhs.isNumber() && lhs.asNumber() == rhs.asNumber())
            error::throwCalcError(error::CalcErrorType::Domain,
                "diff expression is undefined at the requested point");
    }
}

} // namespace

[[nodiscard]] std::size_t requestedSignificantDigits(const Expr& value) {
    if (value.isDecimalApproximation())
        return value.asDecimalApproximation().requestedSignificantDigits();
    if (value.isComplexDecimalApproximation()) {
        const auto& complex = value.asComplexDecimalApproximation();
        return std::min(
            complex.real().requestedSignificantDigits(),
            complex.imaginary().requestedSignificantDigits());
    }
    return 0;
}

[[nodiscard]] std::optional<Expr> finalizeNumericalCalculusApproximation(
    const CertifiedValue& certified,
    const CertifiedValue& information,
    std::size_t fractionalDigits) {
    // まずNと同じ有効桁評価でfinite-input由来の上限を検査する。
    // 情報量が要求値を下回る場合はその表示を採用し，十分な情報がある場合だけ
    // diff/nintegrate従来契約の「小数部p桁」で確定する。
    const auto limited = approximation::finalizeCertifiedApproximation(
        certified, information, fractionalDigits);
    if (!limited)
        return std::nullopt;
    const std::size_t available = requestedSignificantDigits(*limited);
    if (available != 0 && available < fractionalDigits)
        return limited;
    return approximation::finalizeCertifiedApproximationFixed(
        certified, information, fractionalDigits);
}

Expr evaluateNumericDerivative(
    std::span<const Expr> arguments,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    if (arguments.size() < 3 || arguments.size() > 4 || !arguments[1].isSymbol())
        error::throwCalcError(
            error::CalcErrorType::Type,
            "diff expects diff[expression, variable, point] with optional precision");
    const std::size_t digits = arguments.size() == 4
        ? expression::exact::positiveSize(arguments[3]).value_or(0)
        : defaultDigits;
    if (digits == 0)
        error::throwCalcError(error::CalcErrorType::Type, "diff precision must be a positive integer");
    evaluation::checkEvaluationRequestedPrecisionDigits(digits);

    const expression::Symbol variable = arguments[1].asSymbol();
    const Expr pointExpression = arguments[2];
    checkDerivativePointDomain(arguments[0], variable, pointExpression, registry, mathematics, angles);
    auto atPoint = symbolic::derivativeAtElementaryBoundary(arguments[0], variable, pointExpression,
        registry, mathematics, angles);
    if (!atPoint) {
        const Expr derivative = symbolic::differentiateExpression(
            arguments[0], variable, registry, mathematics, angles);
        if (containsDerivativeCall(derivative, registry))
            error::throwCalcError(error::CalcErrorType::Evaluation,
                "diff cannot numerically evaluate an unresolved symbolic derivative");
        atPoint = symbolic::substituteSymbol(derivative, variable, pointExpression);
    }
    CertifiedEvaluator evaluator{registry, mathematics, angles};
    approximation::ApproximationContext context{digits};
    std::size_t integerDigits = 0;
    for (;;) {
        evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::CertifiedRefinement);
        try {
            const std::size_t bits = context.workingBinaryBits();
            const auto information = evaluator.enclose(
                *atPoint, bits, CertifiedEvaluator::EnclosureKind::Information);
            const auto enclosed = evaluator.enclose(
                *atPoint, bits, CertifiedEvaluator::EnclosureKind::Certified);
            if (!information || !enclosed)
                error::throwCalcError(
                    error::CalcErrorType::Evaluation,
                    "diff point or derivative is not numerically evaluable");
            if (const auto decimal = finalizeNumericalCalculusApproximation(
                    *enclosed, *information, digits))
                return *decimal;
            if (integerDigits == 0) {
                const auto box = enclosed->toComplex();
                const Rational magnitude = std::max(maxAbs(box.real()), maxAbs(box.imaginary()));
                integerDigits = numeric::floorToInteger(magnitude).toString().size();
            }
        }
        catch (const approximation::PrecisionInsufficient& exception) {
            if (!exception.refinable())
                error::throwCalcError(
                    error::CalcErrorType::Evaluation,
                    "diff cannot resolve finite-precision input information");
        }
        catch (const approximation::CertifiedBackendUnsupported&) {
            error::throwCalcError(
                error::CalcErrorType::Evaluation,
                "diff encountered an expression unsupported by certified evaluation");
        }
        // Exact simplification after substitution can remove severe interval cancellation,
        // e.g. in a polynomial denominator very close to an excluded point.
        if (context.guardDigits() == approximation::ApproximationContext::defaultGuardDigits
            && !approximation::containsApproximateProvenance(*atPoint, registry)) {
            *atPoint = simplifyExpression(*atPoint, registry, mathematics, angles);
            if (const auto exact = expression::exact::realRational(*atPoint)) {
                if (const auto decimal = numeric::DecimalApproximation::fromCertifiedInterval(
                        *exact, *exact, digits))
                    return Expr{*decimal};
            }
        }
        const std::size_t guard = context.guardDigits();
        if (exceedsLocalGuardBudget(guard - std::min(guard, integerDigits), digits))
            error::throwCalcError(error::CalcErrorType::Evaluation,
                "diff could not certify a finite derivative at the requested point");
        context.setGuardDigits(nextGuardDigits(guard));
    }
}

Expr evaluateNumericIntegral(
    std::span<const Expr> arguments,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    if (arguments.size() < 2 || arguments.size() > 3)
        error::throwCalcError(
            error::CalcErrorType::Type,
            "nintegrate expects nintegrate[expression, {variable, lower, upper}] with optional precision");

    const auto iterator = evaluation::parseRangeIteratorSpec(arguments[1]);
    if (!iterator)
        error::throwCalcError(
            error::CalcErrorType::Type,
            "nintegrate iterator must be {variable, lower, upper}");

    const std::size_t digits = arguments.size() == 3
        ? expression::exact::positiveSize(arguments[2]).value_or(0)
        : defaultDigits;
    if (digits == 0)
        error::throwCalcError(
            error::CalcErrorType::Type,
            "nintegrate precision must be a positive integer");
    evaluation::checkEvaluationRequestedPrecisionDigits(digits);

    const expression::Symbol variable = iterator->variable;
    const Expr lowerExpression = iterator->lower;
    const Expr upperExpression = iterator->upper;

    // 任意の、実数であることが証明可能な有限の境界は、[-1,1] 内のtに正規化される：
    //   x = (a+b)/2 + ((b-a)/2)t,  dx = ((b-a)/2)dt。
    // これにより、Pi、E、根号などを使用しながらも、求積メッシュを有理数に保つことができる。
    // 逆の境界は、(b-a)の符号によって自動的に処理される。

    CertifiedEvaluator evaluator{registry, mathematics, angles};
    approximation::ApproximationContext context{digits};
    for (;;) {
        evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::CertifiedRefinement);
        const std::size_t bits = context.workingBinaryBits();
        try {
            const auto lowerValue = evaluator.enclose(lowerExpression, bits);
            const auto upperValue = evaluator.enclose(upperExpression, bits);
            if (!lowerValue || !upperValue)
                error::throwCalcError(
                    error::CalcErrorType::Evaluation,
                    "nintegrate bounds are not numerically evaluable");
            if (!lowerValue->isReal() || !upperValue->isReal())
                error::throwCalcError(
                    error::CalcErrorType::Type,
                    "nintegrate requires finite real bounds");
            break;
        }
        catch (const approximation::PrecisionInsufficient&) {
            context.setGuardDigits(nextGuardDigits(context.guardDigits()));
            if (exceedsLocalGuardBudget(context.guardDigits(), digits))
                error::throwCalcError(
                    error::CalcErrorType::Evaluation,
                    "nintegrate could not certify real finite bounds");
        }
        catch (const approximation::CertifiedBackendUnsupported&) {
            error::throwCalcError(
                error::CalcErrorType::Evaluation,
                "nintegrate bounds are unsupported by certified evaluation");
        }
        catch (const std::domain_error&) {
            error::throwCalcError(
                error::CalcErrorType::Domain,
                "nintegrate requires finite real bounds");
        }
    }

    const Expr delta = subtractExpression(
        upperExpression, lowerExpression, registry, mathematics, angles);
    if (delta.isNumber() && delta.asNumber().isZero())
        return Expr{Number{BigInt{0}}};

    // 内部専用の記号。微分と束縛では綴りではなく記号の同一性で区別する。
    const expression::Symbol parameter{"$__mmcal_nintegrate_parameter"};
    const Expr halfDelta = multiplyExpression(
        delta, Expr{Number{Rational{BigInt{1}, BigInt{2}}}},
        registry, mathematics, angles);
    const Expr midpointExpression = addExpression(
        lowerExpression, halfDelta, registry, mathematics, angles);
    const Expr mappedPoint = addExpression(
        midpointExpression,
        multiplyExpression(halfDelta, Expr{parameter}, registry, mathematics, angles),
        registry, mathematics, angles);
    const Expr transformedIntegrand = multiplyExpression(
        halfDelta,
        symbolic::substituteSymbol(arguments[0], variable, mappedPoint),
        registry, mathematics, angles);

    // 高階導函数を構築する前に，元の被積分函数を区間全体で一度評価する。
    // 1/xのように区間内に明白な特異点がある場合，導函数ASTを巨大化させる前に
    // DomainErrorへ落とす。精度不足は後段の局所上界評価へ委ねる。
    try {
        certifyIntegrandDomain(evaluator, transformedIntegrand, parameter, context.workingBinaryBits());
    }
    catch (const approximation::PrecisionInsufficient&) {
    }
    catch (const approximation::CertifiedBackendUnsupported&) {
        error::throwCalcError(
            error::CalcErrorType::Evaluation,
            "nintegrate encountered an expression unsupported by certified evaluation");
    }
    catch (const std::domain_error&) {
        error::throwCalcError(
            error::CalcErrorType::Domain,
            "nintegrate could not certify the integrand over the interval (possible singularity)");
    }

    // 中心Taylor積分は少数の点評価で高次収束する。微分towerは先に一度構築し，
    // 評価に使う偶数階と剰余階だけをexact factor化する。factor済み式を再び微分する
    // 反復はかえって積・和探索を増やすため避ける。
    std::vector<Expr> taylorDerivatives;
    taylorDerivatives.reserve(adaptiveTaylorDerivativeOrder + 1);
    taylorDerivatives.push_back(transformedIntegrand);
    bool usedKnownRepeatedTaylor = false;
    const auto rationalDerivative = rationalErrorDerivative(
        arguments[0], variable, mappedPoint, halfDelta, parameter, registry, mathematics, angles);
    bool useTaylorRule = !rationalDerivative;
    if (useTaylorRule) {
        usedKnownRepeatedTaylor = true;
        for (std::size_t order = 1; order <= adaptiveTaylorDerivativeOrder; ++order) {
            auto derivative = symbolic::differentiateKnownRepeatedExpression(
                transformedIntegrand, parameter, order,
                registry, mathematics, angles);
            if (!derivative || containsDerivativeCall(*derivative, registry)) {
                usedKnownRepeatedTaylor = false;
                break;
            }
            taylorDerivatives.push_back(std::move(*derivative));
        }
    }
    if (!usedKnownRepeatedTaylor) {
        taylorDerivatives.clear();
        taylorDerivatives.push_back(transformedIntegrand);
        for (std::size_t order = 1; order <= adaptiveTaylorDerivativeOrder; ++order) {
            if (!useTaylorRule)
                break;
            Expr derivative = symbolic::differentiateExpression(
                taylorDerivatives.back(), parameter, registry, mathematics, angles);
            derivative = symbolic::canonicalizeDerivativeOutput(
                derivative, registry, mathematics, angles);
            if (containsDerivativeCall(derivative, registry)) {
                useTaylorRule = false;
                break;
            }
            taylorDerivatives.push_back(std::move(derivative));
        }
    }

    Expr errorDerivative = transformedIntegrand;
    if (useTaylorRule) {
        if (!usedKnownRepeatedTaylor) {
            for (std::size_t order = 0; order <= adaptiveTaylorDegree; order += 2) {
                taylorDerivatives[order] = symbolic::factorExpression(
                    taylorDerivatives[order], registry, mathematics, angles);
            }
            errorDerivative = symbolic::factorExpression(
                taylorDerivatives.back(), registry, mathematics, angles);
        }
        else {
            errorDerivative = taylorDerivatives.back();
        }
        taylorDerivatives.back() = errorDerivative;
    }
    else if (rationalDerivative) {
        errorDerivative = *rationalDerivative;
    }
    else {
        // 高階Taylor towerを構築できない函数では従来の9点則を局所適応化した経路へ戻す。
        taylorDerivatives.clear();
        for (std::size_t order = 0; order < integrationRule().degree + 1; ++order)
            errorDerivative = symbolic::canonicalizeDerivativeOutput(
                symbolic::differentiateExpression(
                    errorDerivative, parameter, registry, mathematics, angles),
                registry, mathematics, angles);
        if (containsDerivativeCall(errorDerivative, registry))
            error::throwCalcError(
                error::CalcErrorType::Evaluation,
                "nintegrate requires a certifiable derivative for its adaptive error bound");
        errorDerivative = symbolic::factorExpression(
            errorDerivative, registry, mathematics, angles);
    }

    // precision誤差とquadrature誤差を分離する。
    // 17階導函数を局所区間ごとに囲い，exact Rational剰余が
    // 幅比例の局所budgetへ収まるまで二分する。全区間の単一上界にGaussianの
    // tail/center差を押し込めないため，広区間でも急峻な部分だけを細分する。
    const Rational tolerance = decimalTolerance(digits);
    for (;;) {
        evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::CertifiedRefinement);
        const std::size_t bits = context.workingBinaryBits();
        try {
            const Rational lower{BigInt{-1}};
            const Rational upper{BigInt{1}};
            const auto panels = buildAdaptivePanels(
                evaluator, errorDerivative, parameter,
                lower, upper, tolerance, bits, useTaylorRule);
            if (!panels)
                error::throwCalcError(
                    error::CalcErrorType::Evaluation,
                    "nintegrate cannot certify the required derivative over the interval");
            auto information = integrateAdaptivePanels(
                evaluator, transformedIntegrand, parameter, *panels,
                taylorDerivatives, useTaylorRule,
                registry, mathematics, angles, bits,
                CertifiedEvaluator::EnclosureKind::Information);
            auto enclosed = integrateAdaptivePanels(
                evaluator, transformedIntegrand, parameter, *panels,
                taylorDerivatives, useTaylorRule,
                registry, mathematics, angles, bits,
                CertifiedEvaluator::EnclosureKind::Certified);
            if (!information || !enclosed)
                error::throwCalcError(
                    error::CalcErrorType::Evaluation,
                    "nintegrate encountered an expression unsupported by certified evaluation");
            if (const auto decimal = finalizeNumericalCalculusApproximation(
                    *enclosed, *information, digits))
                return *decimal;
        }
        catch (const approximation::PrecisionInsufficient& exception) {
            if (!exception.refinable())
                error::throwCalcError(
                    error::CalcErrorType::Evaluation,
                    "nintegrate cannot resolve finite-precision input information");
        }
        catch (const approximation::CertifiedBackendUnsupported&) {
            error::throwCalcError(
                error::CalcErrorType::Evaluation,
                "nintegrate encountered an expression unsupported by certified evaluation");
        }
        catch (const std::domain_error&) {
            error::throwCalcError(
                error::CalcErrorType::Domain,
                "nintegrate could not certify the integrand over the interval (possible singularity)");
        }

        context.setGuardDigits(nextGuardDigits(context.guardDigits()));
        if (exceedsLocalGuardBudget(context.guardDigits(), digits))
            error::throwCalcError(
                error::CalcErrorType::Evaluation,
                "nintegrate could not certify the requested decimal precision");
    }
}

} // namespace mmcal::builtins
