#include "risch_differential_equation.hpp"

#include "numeric/big_int.hpp"
#include "numeric/integer_algorithms.hpp"
#include "numeric/rational.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <optional>
#include <span>
#include <utility>
#include <vector>

namespace mmcal::symbolic::risch {
namespace {

using numeric::BigInt;
using numeric::Rational;

[[nodiscard]] Rational one() {
    return Rational{BigInt{1}};
}

[[nodiscard]] RationalFunction constantFunction(const Rational& value) {
    return RationalFunction{
        RationalPolynomial{{value}},
        RationalPolynomial{{one()}}};
}

[[nodiscard]] RationalFunction oneFunction() {
    return constantFunction(one());
}

[[nodiscard]] bool functionWithinBudget(
    const RationalFunction& value,
    const RischOptions& options) {
    if (value.denominator.isZero()
        || value.numerator.degree() > options.maximumRdeDegree
        || value.denominator.degree() > options.maximumRdeDegree)
        return false;
    for (const RationalPolynomial* polynomial
         : {&value.numerator, &value.denominator})
        for (const Rational& coefficient : polynomial->coefficients())
            if (coefficient.numerator().bitLength() > options.maximumIntermediateBits
                || coefficient.denominator().bitLength()
                    > options.maximumIntermediateBits)
                return false;
    return true;
}

class PrimitiveBudget final {
public:
    explicit PrimitiveBudget(const RischOptions& options)
        : options_(options) {}

    bool check(
        const DifferentialPolynomial& value,
        std::size_t charge = 1) {
        if (!consume(charge))
            return false;
        if (value.degree() > options_.maximumHermiteDegree) {
            failure_ = RischFailure::DegreeLimit;
            return false;
        }
        for (const RationalFunction& coefficient : value.coefficients())
            if (!functionWithinBudget(coefficient, options_)) {
                failure_ = RischFailure::IntermediateBitLimit;
                return false;
            }
        return true;
    }

    [[nodiscard]] bool consume(std::size_t amount = 1) {
        if (failure_ != RischFailure::None)
            return false;
        if (amount > options_.maximumDifferentialOperations
                - std::min(operations_, options_.maximumDifferentialOperations)) {
            failure_ = RischFailure::DifferentialOperationLimit;
            return false;
        }
        operations_ += amount;
        return true;
    }

    void fail(RischFailure failure) {
        if (failure_ == RischFailure::None)
            failure_ = failure;
    }

    [[nodiscard]] RischFailure failure() const noexcept {
        return failure_;
    }

    [[nodiscard]] std::size_t operations() const noexcept {
        return operations_;
    }

    [[nodiscard]] bool checkCoefficient(const RationalPolynomial& value) {
        if (!consume())
            return false;
        if (value.degree() > options_.maximumRdeDegree) {
            fail(RischFailure::DegreeLimit);
            return false;
        }
        for (const Rational& coefficient : value.coefficients())
            if (coefficient.numerator().bitLength() > options_.maximumIntermediateBits
                || coefficient.denominator().bitLength() > options_.maximumIntermediateBits) {
                fail(RischFailure::IntermediateBitLimit);
                return false;
            }
        return true;
    }

private:
    const RischOptions& options_;
    std::size_t operations_ = 0;
    RischFailure failure_ = RischFailure::None;
};

[[nodiscard]] DifferentialPolynomial constantPolynomial(
    const RationalFunction& value) {
    return DifferentialPolynomial{{value}};
}

[[nodiscard]] DifferentialPolynomial onePolynomial() {
    return constantPolynomial(oneFunction());
}

[[nodiscard]] bool isOnePolynomial(const DifferentialPolynomial& value) {
    return value.degree() == 0
        && equivalentRationalFunctions(value.coefficient(0), oneFunction());
}

[[nodiscard]] DifferentialPolynomial addPolynomials(
    const DifferentialPolynomial& lhs,
    const DifferentialPolynomial& rhs,
    PrimitiveBudget& budget) {
    const std::size_t count = std::max(
        lhs.coefficients().size(), rhs.coefficients().size());
    std::vector<RationalFunction> coefficients(count);
    for (std::size_t i = 0; i < count; ++i)
        coefficients[i] = addRationalFunctionsExact(
            lhs.coefficient(i), rhs.coefficient(i));
    DifferentialPolynomial result{std::move(coefficients)};
    budget.check(result, count);
    return result;
}

[[nodiscard]] DifferentialPolynomial subtractPolynomials(
    const DifferentialPolynomial& lhs,
    const DifferentialPolynomial& rhs,
    PrimitiveBudget& budget) {
    const std::size_t count = std::max(
        lhs.coefficients().size(), rhs.coefficients().size());
    std::vector<RationalFunction> coefficients(count);
    for (std::size_t i = 0; i < count; ++i)
        coefficients[i] = subtractRationalFunctionsExact(
            lhs.coefficient(i), rhs.coefficient(i));
    DifferentialPolynomial result{std::move(coefficients)};
    budget.check(result, count);
    return result;
}

[[nodiscard]] DifferentialPolynomial multiplyPolynomials(
    const DifferentialPolynomial& lhs,
    const DifferentialPolynomial& rhs,
    PrimitiveBudget& budget) {
    if (lhs.isZero() || rhs.isZero())
        return {};
    const std::size_t coefficientCount = lhs.degree() + rhs.degree() + 1;
    std::vector<RationalFunction> coefficients(coefficientCount);
    for (std::size_t i = 0; i <= lhs.degree(); ++i)
        for (std::size_t j = 0; j <= rhs.degree(); ++j)
            coefficients[i + j] = addRationalFunctionsExact(
                coefficients[i + j],
                multiplyRationalFunctionsExact(
                    lhs.coefficient(i), rhs.coefficient(j)));
    DifferentialPolynomial result{std::move(coefficients)};
    budget.check(result, (lhs.degree() + 1) * (rhs.degree() + 1));
    return result;
}

[[nodiscard]] DifferentialPolynomial scalePolynomial(
    const DifferentialPolynomial& value,
    const RationalFunction& scale,
    PrimitiveBudget& budget) {
    std::vector<RationalFunction> coefficients;
    coefficients.reserve(value.coefficients().size());
    for (const RationalFunction& coefficient : value.coefficients())
        coefficients.push_back(multiplyRationalFunctionsExact(
            coefficient, scale));
    DifferentialPolynomial result{std::move(coefficients)};
    budget.check(result, value.coefficients().size());
    return result;
}

struct PolynomialDivision final {
    DifferentialPolynomial quotient;
    DifferentialPolynomial remainder;
    bool exact = false;
};

[[nodiscard]] PolynomialDivision dividePolynomials(
    const DifferentialPolynomial& numerator,
    const DifferentialPolynomial& denominator,
    PrimitiveBudget& budget) {
    if (denominator.isZero()) {
        budget.fail(RischFailure::ZeroDenominator);
        return {};
    }
    DifferentialPolynomial remainder = numerator;
    std::vector<RationalFunction> quotient(
        numerator.degree() >= denominator.degree()
            ? numerator.degree() - denominator.degree() + 1
            : 1);
    while (!remainder.isZero()
        && remainder.degree() >= denominator.degree()
        && budget.failure() == RischFailure::None) {
        const std::size_t shift = remainder.degree() - denominator.degree();
        const auto scale = divideRationalFunctionsExact(
            remainder.coefficient(remainder.degree()),
            denominator.coefficient(denominator.degree()));
        if (!scale) {
            budget.fail(RischFailure::ExactDivisionFailed);
            return {};
        }
        quotient[shift] = addRationalFunctionsExact(quotient[shift], *scale);
        std::vector<RationalFunction> product(shift);
        product.reserve(shift + denominator.coefficients().size());
        for (const RationalFunction& coefficient : denominator.coefficients())
            product.push_back(multiplyRationalFunctionsExact(
                coefficient, *scale));
        remainder = subtractPolynomials(
            remainder, DifferentialPolynomial{std::move(product)}, budget);
        if (!budget.consume())
            return {};
    }
    DifferentialPolynomial resultQuotient{std::move(quotient)};
    budget.check(resultQuotient);
    return {
        std::move(resultQuotient), std::move(remainder),
        budget.failure() == RischFailure::None};
}

[[nodiscard]] std::optional<DifferentialPolynomial> exactQuotient(
    const DifferentialPolynomial& numerator,
    const DifferentialPolynomial& denominator,
    PrimitiveBudget& budget) {
    PolynomialDivision division = dividePolynomials(
        numerator, denominator, budget);
    if (!division.exact || !division.remainder.isZero()) {
        budget.fail(RischFailure::ExactDivisionFailed);
        return std::nullopt;
    }
    return std::move(division.quotient);
}

[[nodiscard]] DifferentialPolynomial remainderPolynomial(
    const DifferentialPolynomial& value,
    const DifferentialPolynomial& modulus,
    PrimitiveBudget& budget) {
    return dividePolynomials(value, modulus, budget).remainder;
}

[[nodiscard]] DifferentialPolynomial monicPolynomial(
    const DifferentialPolynomial& value,
    PrimitiveBudget& budget) {
    if (value.isZero())
        return value;
    const auto inverse = divideRationalFunctionsExact(
        oneFunction(), value.coefficient(value.degree()));
    if (!inverse) {
        budget.fail(RischFailure::ExactDivisionFailed);
        return {};
    }
    return scalePolynomial(value, *inverse, budget);
}

using CoefficientRingPolynomial = std::vector<RationalPolynomial>;

void primitiveCoefficientPart(CoefficientRingPolynomial& value, PrimitiveBudget& budget) {
    while (value.size() > 1 && value.back().isZero())
        value.pop_back();
    RationalPolynomial content;
    for (const RationalPolynomial& coefficient : value) {
        if (coefficient.isZero())
            continue;
        content = content.isZero() ? monicRationalPolynomialExact(coefficient)
            : gcdRationalPolynomialsMonic(content, coefficient);
        if (!budget.checkCoefficient(content))
            return;
        if (content.degree() == 0)
            break;
    }
    if (content.isZero())
        return;
    if (content.degree() != 0)
        for (RationalPolynomial& coefficient : value) {
            auto divided = divideRationalPolynomialsExactly(coefficient, content);
            if (!divided) {
                budget.fail(RischFailure::ExactDivisionFailed);
                return;
            }
            coefficient = std::move(*divided);
        }
    BigInt commonDenominator{1};
    for (const RationalPolynomial& coefficient : value)
        for (const Rational& scalar : coefficient.coefficients())
            commonDenominator = numeric::lcm(commonDenominator, scalar.denominator());
    BigInt integerContent;
    for (const RationalPolynomial& coefficient : value)
        for (const Rational& scalar : coefficient.coefficients())
            integerContent = numeric::gcd(integerContent,
                (scalar.numerator() * (commonDenominator / scalar.denominator())).abs());
    if (!integerContent.isZero()) {
        const Rational scale{commonDenominator, integerContent};
        for (RationalPolynomial& coefficient : value) {
            coefficient = scaleRationalPolynomialExact(coefficient, scale);
            if (!budget.checkCoefficient(coefficient))
                return;
        }
    }
}

[[nodiscard]] CoefficientRingPolynomial clearCoefficientDenominators(
    const DifferentialPolynomial& value, PrimitiveBudget& budget) {
    RationalPolynomial commonDenominator{{one()}};
    for (const RationalFunction& coefficient : value.coefficients()) {
        const RationalPolynomial common = gcdRationalPolynomialsMonic(
            commonDenominator, coefficient.denominator);
        const auto quotient = divideRationalPolynomialsExactly(commonDenominator, common);
        if (!quotient) {
            budget.fail(RischFailure::ExactDivisionFailed);
            return {};
        }
        commonDenominator = multiplyRationalPolynomialsExact(*quotient, coefficient.denominator);
        if (!budget.checkCoefficient(commonDenominator))
            return {};
    }
    CoefficientRingPolynomial result;
    for (const RationalFunction& coefficient : value.coefficients()) {
        const auto quotient = divideRationalPolynomialsExactly(commonDenominator, coefficient.denominator);
        if (!quotient) {
            budget.fail(RischFailure::ExactDivisionFailed);
            return {};
        }
        result.push_back(multiplyRationalPolynomialsExact(coefficient.numerator, *quotient));
        if (!budget.checkCoefficient(result.back()))
            return {};
    }
    primitiveCoefficientPart(result, budget);
    return result;
}

[[nodiscard]] DifferentialPolynomial fractionFreeGcd(
    const DifferentialPolynomial& lhs, const DifferentialPolynomial& rhs,
    PrimitiveBudget& budget) {
    // Q[x][t]上の原始擬剰余を使い，通常の係数体での長除算で生じる大きなQ(x)の分母を避ける。
    auto first = clearCoefficientDenominators(lhs, budget);
    auto second = clearCoefficientDenominators(rhs, budget);
    if (budget.failure() != RischFailure::None)
        return {};
    const auto zeroPolynomial = [](const CoefficientRingPolynomial& value) {
        return value.size() == 1 && value.front().isZero();
    };
    while (!zeroPolynomial(second) && budget.failure() == RischFailure::None) {
        while (!zeroPolynomial(first) && first.size() >= second.size()
            && budget.failure() == RischFailure::None) {
            const std::size_t shift = first.size() - second.size();
            const RationalPolynomial common = gcdRationalPolynomialsMonic(first.back(), second.back());
            const auto leftScale = divideRationalPolynomialsExactly(second.back(), common);
            const auto rightScale = divideRationalPolynomialsExactly(first.back(), common);
            if (!leftScale || !rightScale) {
                budget.fail(RischFailure::ExactDivisionFailed);
                return {};
            }
            for (RationalPolynomial& coefficient : first) {
                coefficient = multiplyRationalPolynomialsExact(coefficient, *leftScale);
                if (!budget.checkCoefficient(coefficient))
                    return {};
            }
            for (std::size_t i = 0; i < second.size(); ++i) {
                first[i + shift] = subtractRationalPolynomialsExact(first[i + shift],
                    multiplyRationalPolynomialsExact(second[i], *rightScale));
                if (!budget.checkCoefficient(first[i + shift]))
                    return {};
            }
            primitiveCoefficientPart(first, budget);
        }
        std::swap(first, second);
    }
    if (budget.failure() != RischFailure::None)
        return {};
    std::vector<RationalFunction> coefficients;
    for (const RationalPolynomial& coefficient : first)
        coefficients.push_back(canonicalizeRationalFunction({coefficient, first.back()}));
    DifferentialPolynomial result{std::move(coefficients)};
    budget.check(result);
    return result;
}

[[nodiscard]] DifferentialPolynomial gcdPolynomial(
    DifferentialPolynomial lhs,
    DifferentialPolynomial rhs,
    PrimitiveBudget& budget) {
    if (lhs.isZero())
        return monicPolynomial(rhs, budget);
    if (rhs.isZero())
        return monicPolynomial(lhs, budget);
    if (lhs.degree() == 0 || rhs.degree() == 0)
        return onePolynomial();
    if (std::max(lhs.degree(), rhs.degree()) >= 3)
        return fractionFreeGcd(lhs, rhs, budget);
    while (!rhs.isZero() && budget.failure() == RischFailure::None) {
        PolynomialDivision division = dividePolynomials(lhs, rhs, budget);
        if (!division.exact)
            return {};
        lhs = std::move(rhs);
        rhs = std::move(division.remainder);
    }
    return monicPolynomial(lhs, budget);
}

struct ExtendedGcd final {
    DifferentialPolynomial gcd;
    DifferentialPolynomial lhsCoefficient;
};

[[nodiscard]] ExtendedGcd extendedGcd(
    DifferentialPolynomial lhs,
    DifferentialPolynomial rhs,
    PrimitiveBudget& budget) {
    DifferentialPolynomial oldS = onePolynomial();
    DifferentialPolynomial s;
    while (!rhs.isZero() && budget.failure() == RischFailure::None) {
        PolynomialDivision division = dividePolynomials(lhs, rhs, budget);
        if (!division.exact)
            return {};
        DifferentialPolynomial nextS = subtractPolynomials(
            oldS,
            multiplyPolynomials(division.quotient, s, budget),
            budget);
        lhs = std::move(rhs);
        rhs = std::move(division.remainder);
        oldS = std::move(s);
        s = std::move(nextS);
    }
    if (lhs.isZero() || budget.failure() != RischFailure::None)
        return {};
    const auto inverse = divideRationalFunctionsExact(
        oneFunction(), lhs.coefficient(lhs.degree()));
    if (!inverse) {
        budget.fail(RischFailure::ExactDivisionFailed);
        return {};
    }
    return {
        scalePolynomial(lhs, *inverse, budget),
        scalePolynomial(oldS, *inverse, budget)};
}

[[nodiscard]] DifferentialPolynomial powerPolynomial(
    DifferentialPolynomial base,
    std::size_t exponent,
    PrimitiveBudget& budget) {
    DifferentialPolynomial result = onePolynomial();
    while (exponent != 0 && budget.failure() == RischFailure::None) {
        if ((exponent & 1U) != 0)
            result = multiplyPolynomials(result, base, budget);
        exponent >>= 1U;
        if (exponent != 0)
            base = multiplyPolynomials(base, base, budget);
    }
    return result;
}

[[nodiscard]] DifferentialPolynomial formalDerivative(
    const DifferentialPolynomial& value,
    PrimitiveBudget& budget) {
    if (value.degree() == 0)
        return {};
    std::vector<RationalFunction> coefficients(value.degree());
    for (std::size_t i = 1; i <= value.degree(); ++i)
        coefficients[i - 1] = multiplyRationalFunctionsExact(
            value.coefficient(i),
            constantFunction(Rational{BigInt::fromUnsigned(i)}));
    DifferentialPolynomial result{std::move(coefficients)};
    budget.check(result, value.degree());
    return result;
}

[[nodiscard]] DifferentialPolynomial totalDerivative(
    const DifferentialPolynomial& value,
    const RationalFunction& differentialCoefficient,
    PrimitiveBudget& budget,
    DifferentialExtensionKind kind = DifferentialExtensionKind::Primitive) {
    std::vector<RationalFunction> coefficients(value.coefficients().size());
    for (std::size_t i = 0; i <= value.degree(); ++i) {
        coefficients[i] = addRationalFunctionsExact(
            coefficients[i],
            differentiateRationalFunctionExact(value.coefficient(i)));
        if (i != 0)
            coefficients[kind == DifferentialExtensionKind::Primitive ? i - 1 : i]
                = addRationalFunctionsExact(
                coefficients[kind == DifferentialExtensionKind::Primitive ? i - 1 : i],
                multiplyRationalFunctionsExact(
                    constantFunction(Rational{BigInt::fromUnsigned(i)}),
                    multiplyRationalFunctionsExact(
                        value.coefficient(i), differentialCoefficient)));
    }
    DifferentialPolynomial result{std::move(coefficients)};
    budget.check(result, value.coefficients().size() * 2);
    return result;
}

[[nodiscard]] bool samePolynomial(
    const DifferentialPolynomial& lhs,
    const DifferentialPolynomial& rhs) {
    if (lhs.degree() != rhs.degree())
        return false;
    for (std::size_t i = 0; i <= lhs.degree(); ++i)
        if (!equivalentRationalFunctions(
                lhs.coefficient(i), rhs.coefficient(i)))
            return false;
    return true;
}

[[nodiscard]] std::optional<Rational> constantValue(
    const RationalFunction& value) {
    const RationalFunction normalized = canonicalizeRationalFunction(value);
    if (normalized.denominator.isZero()
        || normalized.numerator.degree() != 0
        || normalized.denominator.degree() != 0)
        return std::nullopt;
    return normalized.numerator.coefficient(0)
        / normalized.denominator.coefficient(0);
}

[[nodiscard]] std::optional<Rational> constantMultiple(
    const DifferentialPolynomial& numerator,
    const DifferentialPolynomial& denominator) {
    std::optional<Rational> multiplier;
    const std::size_t degree = std::max(
        numerator.degree(), denominator.degree());
    for (std::size_t i = 0; i <= degree; ++i) {
        const RationalFunction& lhs = numerator.coefficient(i);
        const RationalFunction& rhs = denominator.coefficient(i);
        if (rhs.numerator.isZero()) {
            if (!lhs.numerator.isZero())
                return std::nullopt;
            continue;
        }
        const auto quotient = divideRationalFunctionsExact(lhs, rhs);
        if (!quotient)
            return std::nullopt;
        const auto value = constantValue(*quotient);
        if (!value || (multiplier && *multiplier != *value))
            return std::nullopt;
        multiplier = *value;
    }
    return multiplier;
}

struct SquareFreeFactor final {
    DifferentialPolynomial factor;
    std::size_t multiplicity = 0;
};

[[nodiscard]] std::optional<RationalPolynomial> constantCoefficientPolynomial(
    const DifferentialPolynomial& value) {
    std::vector<Rational> coefficients;
    coefficients.reserve(value.coefficients().size());
    for (const RationalFunction& coefficient : value.coefficients()) {
        const auto constant = constantValue(coefficient);
        if (!constant)
            return std::nullopt;
        coefficients.push_back(*constant);
    }
    return RationalPolynomial{std::move(coefficients)};
}

[[nodiscard]] DifferentialPolynomial differentialPolynomial(
    const RationalPolynomial& value) {
    std::vector<RationalFunction> coefficients;
    coefficients.reserve(value.coefficients().size());
    for (const Rational& coefficient : value.coefficients())
        coefficients.push_back(constantFunction(coefficient));
    return DifferentialPolynomial{std::move(coefficients)};
}

void appendConstantCoefficientFactors(
    const DifferentialPolynomial& factor,
    std::size_t multiplicity,
    std::vector<SquareFreeFactor>& result,
    PrimitiveBudget& budget) {
    const auto polynomial = constantCoefficientPolynomial(factor);
    if (!polynomial || polynomial->degree() > 64) {
        result.push_back({factor, multiplicity});
        return;
    }
    RationalPolynomialFactorOptions options;
    options.maximumFiniteFieldDegree = 64;
    options.maximumKroneckerDegree = 32;
    options.maximumCombinations = 32768;
    const RationalPolynomialFactorization factorization =
        factorRationalPolynomialOverQ(*polynomial, options);
    if (factorization.factors.size() <= 1
        || factorization.scalar != one()) {
        result.push_back({factor, multiplicity});
        return;
    }

    DifferentialPolynomial reconstructed = onePolynomial();
    std::vector<DifferentialPolynomial> exactFactors;
    exactFactors.reserve(factorization.factors.size());
    for (const RationalPolynomial& exactFactor : factorization.factors) {
        exactFactors.push_back(differentialPolynomial(exactFactor));
        reconstructed = multiplyPolynomials(
            reconstructed, exactFactors.back(), budget);
    }
    if (budget.failure() != RischFailure::None
        || !samePolynomial(reconstructed, factor)) {
        if (budget.failure() == RischFailure::None)
            budget.fail(RischFailure::CertificateFailed);
        return;
    }
    for (DifferentialPolynomial& exactFactor : exactFactors)
        result.push_back({std::move(exactFactor), multiplicity});
}

[[nodiscard]] std::optional<std::vector<SquareFreeFactor>>
squareFreeDecomposition(
    const DifferentialPolynomial& input,
    PrimitiveBudget& budget) {
    DifferentialPolynomial polynomial = monicPolynomial(input, budget);
    if (polynomial.isZero() || budget.failure() != RischFailure::None)
        return std::nullopt;
    if (polynomial.degree() == 0)
        return std::vector<SquareFreeFactor>{};
    DifferentialPolynomial repeated = gcdPolynomial(
        polynomial, formalDerivative(polynomial, budget), budget);
    auto squareFree = exactQuotient(polynomial, repeated, budget);
    if (!squareFree)
        return std::nullopt;

    std::vector<SquareFreeFactor> result;
    for (std::size_t multiplicity = 1;
         !isOnePolynomial(*squareFree)
            && budget.failure() == RischFailure::None;
         ++multiplicity) {
        DifferentialPolynomial shared = gcdPolynomial(
            *squareFree, repeated, budget);
        auto factor = exactQuotient(*squareFree, shared, budget);
        if (!factor)
            return std::nullopt;
        if (!isOnePolynomial(*factor))
            appendConstantCoefficientFactors(
                *factor, multiplicity, result, budget);
        auto nextRepeated = exactQuotient(repeated, shared, budget);
        if (!nextRepeated)
            return std::nullopt;
        *squareFree = std::move(shared);
        repeated = std::move(*nextRepeated);
        if (multiplicity >= input.degree() + 1) {
            budget.fail(RischFailure::CertificateFailed);
            return std::nullopt;
        }
    }
    if (!isOnePolynomial(repeated)) {
        budget.fail(RischFailure::CertificateFailed);
        return std::nullopt;
    }
    return result;
}

[[nodiscard]] DifferentialRationalFunction normalizedFunction(
    const DifferentialRationalFunction& input,
    PrimitiveBudget& budget) {
    if (input.denominator.isZero()) {
        budget.fail(RischFailure::ZeroDenominator);
        return {};
    }
    DifferentialPolynomial common = gcdPolynomial(
        input.numerator, input.denominator, budget);
    auto numerator = exactQuotient(input.numerator, common, budget);
    auto denominator = exactQuotient(input.denominator, common, budget);
    if (!numerator || !denominator)
        return {};
    const RationalFunction leading = denominator->coefficient(
        denominator->degree());
    const auto inverse = divideRationalFunctionsExact(oneFunction(), leading);
    if (!inverse) {
        budget.fail(RischFailure::ExactDivisionFailed);
        return {};
    }
    return {
        scalePolynomial(*numerator, *inverse, budget),
        scalePolynomial(*denominator, *inverse, budget)};
}

[[nodiscard]] DifferentialRationalFunction addFunctions(
    const DifferentialRationalFunction& lhs,
    const DifferentialRationalFunction& rhs,
    PrimitiveBudget& budget) {
    return {
        addPolynomials(
            multiplyPolynomials(lhs.numerator, rhs.denominator, budget),
            multiplyPolynomials(rhs.numerator, lhs.denominator, budget),
            budget),
        multiplyPolynomials(lhs.denominator, rhs.denominator, budget)};
}

[[nodiscard]] DifferentialRationalFunction derivativeFunction(
    const DifferentialRationalFunction& value,
    const RationalFunction& differentialCoefficient,
    PrimitiveBudget& budget,
    DifferentialExtensionKind kind = DifferentialExtensionKind::Primitive) {
    const DifferentialPolynomial numeratorDerivative = totalDerivative(
        value.numerator, differentialCoefficient, budget, kind);
    const DifferentialPolynomial denominatorDerivative = totalDerivative(
        value.denominator, differentialCoefficient, budget, kind);
    return {
        subtractPolynomials(
            multiplyPolynomials(
                numeratorDerivative, value.denominator, budget),
            multiplyPolynomials(
                value.numerator, denominatorDerivative, budget),
            budget),
        multiplyPolynomials(value.denominator, value.denominator, budget)};
}

[[nodiscard]] bool sameFunction(
    const DifferentialRationalFunction& lhs,
    const DifferentialRationalFunction& rhs,
    PrimitiveBudget& budget) {
    if (lhs.denominator.isZero() || rhs.denominator.isZero())
        return false;
    return samePolynomial(
        multiplyPolynomials(lhs.numerator, rhs.denominator, budget),
        multiplyPolynomials(rhs.numerator, lhs.denominator, budget));
}

[[nodiscard]] DifferentialPolynomial composePolynomial(
    const RationalPolynomial& value,
    const DifferentialPolynomial& argument,
    PrimitiveBudget& budget) {
    DifferentialPolynomial result;
    for (std::size_t i = value.coefficients().size(); i != 0; --i)
        result = addPolynomials(multiplyPolynomials(result, argument, budget),
            constantPolynomial(constantFunction(value.coefficient(i - 1))), budget);
    return result;
}

[[nodiscard]] bool extractConstantFieldResidue(
    const DifferentialPolynomial& numerator,
    const DifferentialPolynomial& denominator,
    const RationalFunction& differentialCoefficient,
    ExponentialRationalReduction& result,
    PrimitiveBudget& budget) {
    const auto constantDenominator = constantCoefficientPolynomial(denominator);
    const auto inverse = divideRationalFunctionsExact(oneFunction(), differentialCoefficient);
    if (!constantDenominator || !inverse)
        return false;
    const auto constantNumerator = constantCoefficientPolynomial(
        scalePolynomial(numerator, *inverse, budget));
    if (!constantNumerator)
        return false;
    result.constantFieldIntegrals.push_back({canonicalizeRationalFunction({
        *constantNumerator, multiplyRationalPolynomialsExact(*constantDenominator,
            RationalPolynomial{{Rational{}, one()}})}),
        DifferentialPolynomial{{RationalFunction{}, oneFunction()}}});
    return true;
}

[[nodiscard]] bool extractShiftedQuadraticResidue(
    const DifferentialPolynomial& numerator,
    const DifferentialPolynomial& denominator,
    const RationalFunction& differentialCoefficient,
    ExponentialRationalReduction& result,
    DifferentialPolynomial& polynomialIntegrand,
    PrimitiveBudget& budget) {
    if (denominator.degree() != 2 || numerator.degree() > 1)
        return false;
    const RationalFunction& b = denominator.coefficient(1);
    const RationalFunction& c = denominator.coefficient(0);
    const auto discriminant = constantValue(subtractRationalFunctionsExact(
        multiplyRationalFunctionsExact(constantFunction(Rational{BigInt{4}}), c),
        multiplyRationalFunctionsExact(b, b)));
    if (!discriminant || discriminant->isZero())
        return false;
    const DifferentialPolynomial argument{{
        multiplyRationalFunctionsExact(b, constantFunction(Rational{BigInt{1}, BigInt{2}})),
        oneFunction()}};
    const DifferentialPolynomial du = totalDerivative(argument,
        differentialCoefficient, budget, DifferentialExtensionKind::Exponential);
    const PolynomialDivision logarithmic = dividePolynomials(totalDerivative(denominator,
        differentialCoefficient, budget, DifferentialExtensionKind::Exponential),
        denominator, budget);
    if (!logarithmic.exact)
        return false;
    const auto& dl = logarithmic.remainder;
    const RationalFunction determinant = subtractRationalFunctionsExact(
        multiplyRationalFunctionsExact(dl.coefficient(0), du.coefficient(1)),
        multiplyRationalFunctionsExact(dl.coefficient(1), du.coefficient(0)));
    const auto logCoefficient = divideRationalFunctionsExact(
        subtractRationalFunctionsExact(
            multiplyRationalFunctionsExact(numerator.coefficient(0), du.coefficient(1)),
            multiplyRationalFunctionsExact(numerator.coefficient(1), du.coefficient(0))),
        determinant);
    const auto chainCoefficient = divideRationalFunctionsExact(
        subtractRationalFunctionsExact(
            multiplyRationalFunctionsExact(dl.coefficient(0), numerator.coefficient(1)),
            multiplyRationalFunctionsExact(dl.coefficient(1), numerator.coefficient(0))),
        determinant);
    const auto logConstant = logCoefficient ? constantValue(*logCoefficient) : std::nullopt;
    const auto chainConstant = chainCoefficient ? constantValue(*chainCoefficient) : std::nullopt;
    if (!logConstant || !chainConstant)
        return false;
    if (!logConstant->isZero()) {
        result.logarithmicPart.push_back({*logConstant, denominator});
        polynomialIntegrand = subtractPolynomials(polynomialIntegrand,
            scalePolynomial(logarithmic.quotient, constantFunction(*logConstant), budget), budget);
    }
    if (!chainConstant->isZero())
        result.constantFieldIntegrals.push_back({RationalFunction{
            RationalPolynomial{{*chainConstant}},
            RationalPolynomial{{*discriminant / Rational{BigInt{4}}, Rational{}, one()}}},
            argument});
    return true;
}

[[nodiscard]] std::optional<RationalPolynomial> specializePolynomial(
    const DifferentialPolynomial& value, const Rational& point,
    PrimitiveBudget& budget) {
    std::vector<Rational> coefficients;
    for (const RationalFunction& coefficient : value.coefficients()) {
        if (!budget.consume())
            return std::nullopt;
        const Rational denominator = symbolic::evaluatePolynomial(coefficient.denominator, point);
        if (denominator.isZero())
            return std::nullopt;
        coefficients.push_back(symbolic::evaluatePolynomial(coefficient.numerator, point) / denominator);
    }
    return RationalPolynomial{std::move(coefficients)};
}

// 特殊化は有理留数の候補を提案するだけである。受け入れる全因子を，
// 標本値ではなくQ(x)[t]上の最大公約数で後から証明する。
[[nodiscard]] std::vector<Rational> rationalResidueCandidates(
    const DifferentialPolynomial& numerator,
    const DifferentialPolynomial& denominator,
    const RationalFunction& differentialCoefficient,
    const RischOptions& options,
    PrimitiveBudget& budget) {
    if (denominator.degree() <= 1 || denominator.degree() > options.maximumLrtDegree)
        return {};
    const auto differential = totalDerivative(denominator, differentialCoefficient,
        budget, DifferentialExtensionKind::Exponential);
    constexpr std::array<std::int64_t, 7> points{0, 1, -1, 2, -2, 3, -3};
    for (const std::int64_t point : points) {
        const Rational sample{BigInt{point}};
        const auto q = specializePolynomial(denominator, sample, budget);
        const auto a = specializePolynomial(numerator, sample, budget);
        const auto dq = specializePolynomial(differential, sample, budget);
        if (budget.failure() != RischFailure::None)
            return {};
        if (!q || !a || !dq || q->degree() != denominator.degree()
            || gcdRationalPolynomialsMonic(*q,
                differentiateRationalPolynomialExact(*q)).degree() != 0)
            continue;
        const ExtendedGcd inverse = extendedGcd(
            differentialPolynomial(*dq), differentialPolynomial(*q), budget);
        if (budget.failure() != RischFailure::None)
            return {};
        if (inverse.gcd.degree() != 0)
            continue;
        const auto transformed = constantCoefficientPolynomial(remainderPolynomial(
            multiplyPolynomials(multiplyPolynomials(differentialPolynomial(*a),
                inverse.lhsCoefficient, budget),
                differentialPolynomial(differentiateRationalPolynomialExact(*q)), budget),
            differentialPolynomial(*q), budget));
        if (!transformed || budget.failure() != RischFailure::None)
            return {};
        const auto lrt = lazardRiobooTrager(RationalFunction{*transformed, *q}, options);
        if (!lrt || !lrt.value->exactVerified)
            return {};
        RationalPolynomialFactorOptions factorOptions;
        factorOptions.maximumFiniteFieldDegree = options.maximumLrtDegree;
        factorOptions.maximumKroneckerDegree = std::min<std::size_t>(16, options.maximumLrtDegree);
        factorOptions.maximumCombinations = 32768;
        const auto factors = factorRationalPolynomialOverQ(
            lrt.value->residueResultant, factorOptions);
        std::vector<Rational> result;
        for (const RationalPolynomial& factor : factors.factors)
            if (factor.degree() == 1) {
                const Rational residue = -factor.coefficient(0) / factor.coefficient(1);
                if (!residue.isZero()
                    && std::find(result.begin(), result.end(), residue) == result.end())
                    result.push_back(residue);
            }
        return result;
    }
    return {};
}

[[nodiscard]] DifferentialRationalFunction extractRationalLogResidues(
    DifferentialRationalFunction remaining,
    const RationalFunction& differentialCoefficient,
    ExponentialRationalReduction& result,
    const RischOptions& options,
    PrimitiveBudget& budget) {
    const auto candidates = rationalResidueCandidates(remaining.numerator,
        remaining.denominator, differentialCoefficient, options, budget);
    for (const Rational& candidate : candidates) {
        const DifferentialPolynomial differential = totalDerivative(remaining.denominator,
            differentialCoefficient, budget, DifferentialExtensionKind::Exponential);
        const DifferentialPolynomial factor = gcdPolynomial(remaining.denominator,
            subtractPolynomials(remaining.numerator,
                scalePolynomial(differential, constantFunction(candidate), budget), budget), budget);
        if (budget.failure() != RischFailure::None)
            break;
        if (factor.degree() == 0)
            continue;
        result.logarithmicPart.push_back({candidate, factor});
        remaining = normalizedFunction(addFunctions(remaining, {
            scalePolynomial(totalDerivative(factor, differentialCoefficient,
                budget, DifferentialExtensionKind::Exponential),
                constantFunction(-candidate), budget), factor}, budget), budget);
    }
    return remaining;
}

void reduceExponentialResidue(
    const DifferentialPolynomial& numerator,
    const DifferentialPolynomial& denominator,
    const RationalFunction& differentialCoefficient,
    ExponentialRationalReduction& result,
    DifferentialPolynomial& polynomialIntegrand,
    const RischOptions& options,
    PrimitiveBudget& budget) {
    if (extractConstantFieldResidue(numerator, denominator, differentialCoefficient,
            result, budget)
        || extractShiftedQuadraticResidue(numerator, denominator, differentialCoefficient,
            result, polynomialIntegrand, budget))
        return;
    const auto remaining = extractRationalLogResidues({numerator, denominator},
        differentialCoefficient, result, options, budget);
    const auto divided = dividePolynomials(remaining.numerator, remaining.denominator, budget);
    if (!divided.exact)
        return;
    polynomialIntegrand = addPolynomials(polynomialIntegrand, divided.quotient, budget);
    if (divided.remainder.isZero())
        return;
    if (!extractConstantFieldResidue(divided.remainder, remaining.denominator,
            differentialCoefficient, result, budget)
        && !extractShiftedQuadraticResidue(divided.remainder, remaining.denominator,
            differentialCoefficient, result, polynomialIntegrand, budget))
        result.residualPart.push_back({divided.remainder, remaining.denominator});
}

[[nodiscard]] bool verifyReduction(
    const DifferentialRationalFunction& input,
    const RationalFunction& differentialCoefficient,
    const PrimitiveRationalReduction& reduction,
    const RischOptions& options,
    DifferentialExtensionKind kind = DifferentialExtensionKind::Primitive,
    std::span<const ExponentialLaurentTerm> laurentPart = {},
    std::span<const ExponentialConstantFieldIntegral> constantFieldIntegrals = {}) {
    PrimitiveBudget budget{options};
    DifferentialRationalFunction reconstructed{
        totalDerivative(
            reduction.polynomialPart, differentialCoefficient, budget, kind),
        onePolynomial()};
    reconstructed = addFunctions(
        reconstructed,
        DifferentialRationalFunction{
            constantPolynomial(reduction.lowerFieldRemainder),
            onePolynomial()},
        budget);
    for (const DifferentialRationalFunction& term : reduction.rationalPart)
        reconstructed = addFunctions(
            reconstructed,
            derivativeFunction(term, differentialCoefficient, budget, kind),
            budget);
    for (const PrimitiveLogarithmicTerm& term : reduction.logarithmicPart) {
        DifferentialPolynomial numerator = totalDerivative(
            term.argument, differentialCoefficient, budget, kind);
        numerator = scalePolynomial(
            numerator, constantFunction(term.coefficient), budget);
        reconstructed = addFunctions(
            reconstructed,
            DifferentialRationalFunction{
                std::move(numerator), term.argument},
            budget);
    }
    for (const ExponentialLaurentTerm& term : laurentPart) {
        if (term.exponent > static_cast<std::int64_t>(options.maximumHermiteDegree)
            || term.exponent < -static_cast<std::int64_t>(options.maximumHermiteDegree))
            return false;
        const RationalFunction coefficient = addRationalFunctionsExact(
            differentiateRationalFunctionExact(term.coefficient),
            multiplyRationalFunctionsExact(
                constantFunction(Rational{BigInt{term.exponent}}),
                multiplyRationalFunctionsExact(
                    differentialCoefficient, term.coefficient)));
        std::vector<RationalFunction> numerator(1, coefficient);
        std::vector<RationalFunction> denominator(1, oneFunction());
        if (term.exponent >= 0)
            numerator.insert(numerator.begin(),
                static_cast<std::size_t>(term.exponent), RationalFunction{});
        else
            denominator.insert(denominator.begin(),
                static_cast<std::size_t>(-term.exponent), RationalFunction{});
        reconstructed = addFunctions(reconstructed, {
            DifferentialPolynomial{std::move(numerator)},
            DifferentialPolynomial{std::move(denominator)}}, budget);
    }
    for (const ExponentialConstantFieldIntegral& term : constantFieldIntegrals) {
        reconstructed = addFunctions(reconstructed, {
            multiplyPolynomials(
                totalDerivative(term.argument, differentialCoefficient, budget, kind),
                composePolynomial(term.integrand.numerator, term.argument, budget), budget),
            composePolynomial(term.integrand.denominator, term.argument, budget)}, budget);
    }
    for (const DifferentialRationalFunction& term : reduction.residualPart)
        reconstructed = addFunctions(reconstructed, term, budget);
    return budget.failure() == RischFailure::None
        && sameFunction(input, reconstructed, budget)
        && budget.failure() == RischFailure::None;
}

RischStageResult<ExponentialRationalReduction>
reduceRationalExtension(
    const DifferentialRationalFunction& input,
    const RationalFunction& differentialCoefficient,
    const RischOptions& options,
    DifferentialExtensionKind kind) {
    if (input.denominator.isZero()
        || differentialCoefficient.denominator.isZero())
        return {std::nullopt, RischFailure::ZeroDenominator};
    PrimitiveBudget budget{options};
    if (!budget.check(input.numerator) || !budget.check(input.denominator)
        || !functionWithinBudget(differentialCoefficient, options))
        return {std::nullopt, budget.failure() == RischFailure::None
            ? RischFailure::IntermediateBitLimit : budget.failure()};
    DifferentialRationalFunction normalized = normalizedFunction(input, budget);
    if (budget.failure() != RischFailure::None)
        return {std::nullopt, budget.failure()};

    PolynomialDivision polynomialDivision = dividePolynomials(
        normalized.numerator, normalized.denominator, budget);
    if (!polynomialDivision.exact)
        return {std::nullopt, budget.failure()};
    DifferentialPolynomial polynomialIntegrand =
        std::move(polynomialDivision.quotient);
    const DifferentialPolynomial properNumerator =
        std::move(polynomialDivision.remainder);

    ExponentialRationalReduction result;
    if (!properNumerator.isZero()) {
        auto factors = squareFreeDecomposition(
            normalized.denominator, budget);
        if (!factors)
            return {std::nullopt, budget.failure()};
        if (kind == DifferentialExtensionKind::Exponential) {
            // tは微分特殊因子である。Yunの重複度ブロックにx依存の通常因子が混在していても，
            // 分離する。
            std::vector<SquareFreeFactor> separated;
            for (SquareFreeFactor& entry : *factors) {
                if (entry.factor.degree() != 0
                    && entry.factor.coefficient(0).numerator.isZero()) {
                    separated.push_back({
                        DifferentialPolynomial{{RationalFunction{}, oneFunction()}},
                        entry.multiplicity});
                    std::vector<RationalFunction> coefficients(
                        entry.factor.coefficients().begin() + 1,
                        entry.factor.coefficients().end());
                    entry.factor = DifferentialPolynomial{std::move(coefficients)};
                }
                if (!isOnePolynomial(entry.factor))
                    separated.push_back(std::move(entry));
            }
            *factors = std::move(separated);
        }
        for (const SquareFreeFactor& entry : *factors) {
            DifferentialPolynomial blockDenominator = powerPolynomial(
                entry.factor, entry.multiplicity, budget);
            auto cofactor = exactQuotient(
                normalized.denominator, blockDenominator, budget);
            if (!cofactor)
                return {std::nullopt, budget.failure()};
            const ExtendedGcd inverse = extendedGcd(
                *cofactor, blockDenominator, budget);
            if (budget.failure() != RischFailure::None
                || inverse.gcd.degree() != 0)
                return {std::nullopt,
                    budget.failure() == RischFailure::None
                        ? RischFailure::CertificateFailed
                        : budget.failure()};
            DifferentialPolynomial blockNumerator = remainderPolynomial(
                multiplyPolynomials(
                    properNumerator, inverse.lhsCoefficient, budget),
                blockDenominator, budget);

            if (kind == DifferentialExtensionKind::Exponential
                && entry.factor.degree() == 1
                && entry.factor.coefficient(0).numerator.isZero()) {
                for (std::size_t i = 0; i <= blockNumerator.degree(); ++i)
                    if (!blockNumerator.coefficient(i).numerator.isZero())
                        result.laurentPart.push_back({
                            static_cast<std::int64_t>(i)
                                - static_cast<std::int64_t>(entry.multiplicity),
                            blockNumerator.coefficient(i)});
                continue;
            }

            const DifferentialDerivation derivation{
                kind,
                differentialCoefficient};
            const auto classification = classifyDifferentialPolynomial(
                entry.factor, derivation, options);
            if (!classification)
                return {std::nullopt, classification.failure};
            if (classification.value->classification
                != DifferentialPolynomialClass::Normal) {
                result.residualPart.push_back({
                    std::move(blockNumerator),
                    std::move(blockDenominator)});
                continue;
            }

            auto reduced = hermiteReduceNormalDifferentialPower(
                std::move(blockNumerator), entry.factor,
                entry.multiplicity, derivation, options);
            if (!reduced)
                return {std::nullopt, reduced.failure};
            result.steps += reduced.value->steps;
            for (auto& [numerator, power] : reduced.value->rationalTerms)
                result.rationalPart.push_back({
                    std::move(numerator),
                    powerPolynomial(entry.factor, power, budget)});

            PolynomialDivision squareFreeDivision = dividePolynomials(
                reduced.value->squareFreeNumerator, entry.factor, budget);
            if (!squareFreeDivision.exact)
                return {std::nullopt, budget.failure()};
            polynomialIntegrand = addPolynomials(
                polynomialIntegrand, squareFreeDivision.quotient, budget);
            if (squareFreeDivision.remainder.isZero())
                continue;
            const PolynomialDivision logarithmicDivision = dividePolynomials(
                totalDerivative(entry.factor, differentialCoefficient, budget, kind),
                entry.factor, budget);
            if (!logarithmicDivision.exact)
                return {std::nullopt, budget.failure()};
            const auto multiplier = constantMultiple(
                squareFreeDivision.remainder, logarithmicDivision.remainder);
            if (multiplier) {
                result.logarithmicPart.push_back({
                    *multiplier, entry.factor});
                // 指数拡大ではDq/qに多項式部分がある。真分数の留数を照合するだけでなく，
                // その部分も差し引く。
                polynomialIntegrand = subtractPolynomials(
                    polynomialIntegrand,
                    scalePolynomial(logarithmicDivision.quotient,
                        constantFunction(*multiplier), budget), budget);
            }
            else if (kind == DifferentialExtensionKind::Exponential) {
                reduceExponentialResidue(squareFreeDivision.remainder,
                    entry.factor, differentialCoefficient, result,
                    polynomialIntegrand, options, budget);
            }
            else
                result.residualPart.push_back({
                    std::move(squareFreeDivision.remainder),
                    entry.factor});
        }
    }

    if (budget.failure() != RischFailure::None)
        return {std::nullopt, budget.failure()};
    if (kind == DifferentialExtensionKind::Primitive) {
        auto polynomial = reducePrimitivePolynomial(
            polynomialIntegrand, differentialCoefficient, options);
        if (!polynomial)
            return {std::nullopt, polynomial.failure};
        result.polynomialPart = std::move(polynomial.value->polynomialPart);
        result.lowerFieldRemainder = std::move(polynomial.value->lowerFieldRemainder);
        result.steps += polynomial.value->steps;
    }
    else {
        for (std::size_t i = 0; i <= polynomialIntegrand.degree(); ++i)
            if (!polynomialIntegrand.coefficient(i).numerator.isZero())
                result.laurentPart.push_back({static_cast<std::int64_t>(i),
                    polynomialIntegrand.coefficient(i)});
        auto laurent = reduceExponentialLaurentPolynomial(
            result.laurentPart, differentialCoefficient, options);
        if (!laurent)
            return {std::nullopt, laurent.failure};
        result.laurentPart = std::move(laurent.value->laurentPart);
        result.lowerFieldRemainder = std::move(laurent.value->lowerFieldRemainder);
        result.steps += laurent.value->steps;
    }
    result.steps += budget.operations();
    result.exactVerified = verifyReduction(
        input, differentialCoefficient, result, options, kind,
        result.laurentPart, result.constantFieldIntegrals);
    if (!result.exactVerified)
        return {std::nullopt, RischFailure::CertificateFailed};
    return {std::move(result), RischFailure::None};
}

} // namespace

RischStageResult<PrimitiveRationalReduction>
reducePrimitiveRationalFunction(
    const DifferentialRationalFunction& input,
    const RationalFunction& differentialCoefficient,
    const RischOptions& options) {
    auto result = reduceRationalExtension(
        input, differentialCoefficient, options, DifferentialExtensionKind::Primitive);
    if (!result)
        return {std::nullopt, result.failure};
    return {std::move(static_cast<PrimitiveRationalReduction&>(*result.value)),
        RischFailure::None};
}

RischStageResult<ExponentialRationalReduction>
reduceExponentialRationalFunction(
    const DifferentialRationalFunction& input,
    const RationalFunction& differentialCoefficient,
    const RischOptions& options) {
    return reduceRationalExtension(
        input, differentialCoefficient, options, DifferentialExtensionKind::Exponential);
}

bool verifyExponentialRationalReduction(
    const DifferentialRationalFunction& input,
    const RationalFunction& differentialCoefficient,
    const ExponentialRationalReduction& reduction,
    const RischOptions& options) {
    return verifyReduction(input, differentialCoefficient, reduction, options,
        DifferentialExtensionKind::Exponential, reduction.laurentPart,
        reduction.constantFieldIntegrals);
}

bool verifyPrimitiveRationalReduction(
    const DifferentialRationalFunction& input,
    const RationalFunction& differentialCoefficient,
    const PrimitiveRationalReduction& reduction,
    const RischOptions& options) {
    return verifyReduction(
        input, differentialCoefficient, reduction, options);
}

} // namespace mmcal::symbolic::risch
