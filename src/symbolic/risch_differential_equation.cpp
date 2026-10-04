#include "risch_differential_equation.hpp"

#include "numeric/big_int.hpp"
#include "numeric/integer_algorithms.hpp"
#include "numeric/rational.hpp"
#include "symbolic/polynomial.hpp"

#include <algorithm>
#include <charconv>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace mmcal::symbolic::risch {
namespace {

using numeric::BigInt;
using numeric::Rational;

[[nodiscard]] Rational zero() {
    return Rational{BigInt{0}};
}

[[nodiscard]] Rational one() {
    return Rational{BigInt{1}};
}

[[nodiscard]] RationalPolynomial constantPolynomial(const Rational& value) {
    return RationalPolynomial{{value}};
}

[[nodiscard]] RationalPolynomial onePolynomial() {
    return constantPolynomial(one());
}

[[nodiscard]] RationalFunction constantFunction(const Rational& value) {
    return RationalFunction{constantPolynomial(value), onePolynomial()};
}

[[nodiscard]] bool rationalWithinBudget(
    const Rational& value,
    const RischOptions& options) {
    return value.numerator().bitLength() <= options.maximumIntermediateBits
        && value.denominator().bitLength() <= options.maximumIntermediateBits;
}

[[nodiscard]] RischFailure polynomialBudgetFailure(
    const RationalPolynomial& value,
    const RischOptions& options) {
    if (value.degree() > options.maximumRdeDegree)
        return RischFailure::DegreeLimit;
    for (const Rational& coefficient : value.coefficients())
        if (!rationalWithinBudget(coefficient, options))
            return RischFailure::IntermediateBitLimit;
    return RischFailure::None;
}

[[nodiscard]] RischFailure functionBudgetFailure(
    const RationalFunction& value,
    const RischOptions& options) {
    if (value.denominator.isZero())
        return RischFailure::ZeroDenominator;
    const RischFailure numeratorFailure = polynomialBudgetFailure(
        value.numerator, options);
    if (numeratorFailure != RischFailure::None)
        return numeratorFailure;
    return polynomialBudgetFailure(value.denominator, options);
}

class RdeBudget final {
public:
    explicit RdeBudget(const RischOptions& options)
        : options_(options) {}

    [[nodiscard]] bool charge(std::size_t amount = 1) {
        if (failure_ != RischFailure::None)
            return false;
        if (amount > options_.maximumRdeSteps - std::min(
                steps_, options_.maximumRdeSteps)) {
            failure_ = RischFailure::RdeStepLimit;
            return false;
        }
        steps_ += amount;
        return true;
    }

    [[nodiscard]] bool check(const Rational& value) {
        if (!charge())
            return false;
        if (!rationalWithinBudget(value, options_)) {
            failure_ = RischFailure::IntermediateBitLimit;
            return false;
        }
        return true;
    }

    [[nodiscard]] bool check(const RationalPolynomial& value) {
        if (!charge())
            return false;
        const RischFailure failure = polynomialBudgetFailure(value, options_);
        if (failure != RischFailure::None) {
            failure_ = failure;
            return false;
        }
        return true;
    }

    [[nodiscard]] bool check(const RationalFunction& value) {
        if (!charge())
            return false;
        const RischFailure failure = functionBudgetFailure(value, options_);
        if (failure != RischFailure::None) {
            failure_ = failure;
            return false;
        }
        return true;
    }

    [[nodiscard]] RischFailure failure() const noexcept {
        return failure_;
    }

    [[nodiscard]] std::size_t steps() const noexcept {
        return steps_;
    }

private:
    const RischOptions& options_;
    std::size_t steps_ = 0;
    RischFailure failure_ = RischFailure::None;
};

[[nodiscard]] std::optional<std::uint64_t> positiveIntegerValue(
    const Rational& value) {
    if (!value.isInteger() || !value.numerator().isPositive())
        return std::nullopt;
    const std::string text = value.numerator().toString();
    std::uint64_t result = 0;
    const auto parsed = std::from_chars(
        text.data(), text.data() + text.size(), result);
    if (parsed.ec != std::errc{} || parsed.ptr != text.data() + text.size())
        return std::nullopt;
    return result;
}

[[nodiscard]] RationalPolynomial evaluateAtResidue(
    const BivariateRationalPolynomial& value,
    const Rational& residue) {
    std::vector<Rational> coefficients(value.degreeInX() + 1, zero());
    for (std::size_t exponent = 0; exponent <= value.degreeInX(); ++exponent)
        coefficients[exponent] = evaluatePolynomial(
            value.coefficientInX(exponent), residue);
    return RationalPolynomial{std::move(coefficients)};
}

struct WeakNormalization final {
    RationalFunction coefficient;
    RationalFunction rightHandSide;
    RationalPolynomial normalizer = onePolynomial();
};

[[nodiscard]] RischStageResult<WeakNormalization> weakNormalize(
    const RationalFunction& coefficient,
    const RationalFunction& rightHandSide,
    const RischOptions& options,
    RdeBudget& budget) {
    auto hermite = hermiteReduceRationalFunction(coefficient, options);
    if (!hermite)
        return {std::nullopt, hermite.failure};
    auto residues = lazardRiobooTrager(
        hermite.value->squareFreePart, options);
    if (!residues)
        return {std::nullopt, residues.failure};

    RationalPolynomial normalizer = onePolynomial();
    for (const AlgebraicResidueLogTerm& term
         : residues.value->logarithmicTerms) {
        RationalPolynomial remaining = term.residuePolynomial;
        while (remaining.degree() != 0) {
            if (!budget.charge())
                return {std::nullopt, budget.failure()};
            const RationalRootSearchResult root = findRationalRoot(
                remaining,
                RationalRootSearchOptions{
                    options.maximumRdeResidueCandidates,
                    options.maximumRdeResidueCandidates});
            if (!root.root) {
                if (!root.complete)
                    return {std::nullopt, RischFailure::ResidueSearchLimit};
                break;
            }
            const auto quotient = divideByLinearFactor(remaining, *root.root);
            if (!quotient)
                return {std::nullopt, RischFailure::CertificateFailed};
            if (root.root->isInteger()
                && root.root->numerator().isPositive()) {
                const auto integer = positiveIntegerValue(*root.root);
                if (!integer)
                    return {std::nullopt, RischFailure::DegreeLimit};
                if (*integer > options.maximumRdeIntegerResidue)
                    return {std::nullopt, RischFailure::DegreeLimit};
                RationalPolynomial factor = evaluateAtResidue(
                    term.logArgument, *root.root);
                if (factor.isZero() || factor.degree() == 0)
                    return {std::nullopt, RischFailure::CertificateFailed};
                factor = powerRationalPolynomialExact(
                    std::move(factor), static_cast<std::size_t>(*integer));
                normalizer = multiplyRationalPolynomialsExact(
                    normalizer, factor);
                if (!budget.check(normalizer))
                    return {std::nullopt, budget.failure()};
            }
            remaining = *quotient;
        }
    }

    const RationalFunction logarithmicDerivative{
        differentiateRationalPolynomialExact(normalizer), normalizer};
    WeakNormalization result{
        subtractRationalFunctionsExact(coefficient, logarithmicDerivative),
        multiplyRationalFunctionsExact(
            rightHandSide,
            RationalFunction{normalizer, onePolynomial()}),
        std::move(normalizer)};
    if (!budget.check(result.coefficient)
        || !budget.check(result.rightHandSide))
        return {std::nullopt, budget.failure()};
    return {std::move(result), RischFailure::None};
}

struct PolynomialRde final {
    RationalPolynomial derivativeCoefficient;
    RationalPolynomial valueCoefficient;
    RationalPolynomial rightHandSide;
    RationalPolynomial denominator;
};

[[nodiscard]] RischStageResult<PolynomialRde> normalDenominator(
    const RationalFunction& coefficient,
    const RationalFunction& rightHandSide,
    RdeBudget& budget) {
    const RationalFunction normalizedCoefficient =
        canonicalizeRationalFunction(coefficient);
    const RationalFunction normalizedRightHandSide =
        canonicalizeRationalFunction(rightHandSide);
    if (normalizedCoefficient.denominator.isZero()
        || normalizedRightHandSide.denominator.isZero())
        return {std::nullopt, RischFailure::ZeroDenominator};

    const RationalPolynomial sharedDenominator = gcdRationalPolynomialsMonic(
        normalizedCoefficient.denominator,
        normalizedRightHandSide.denominator);
    const RationalPolynomial repeatedRight = gcdRationalPolynomialsMonic(
        normalizedRightHandSide.denominator,
        differentiateRationalPolynomialExact(
            normalizedRightHandSide.denominator));
    const RationalPolynomial repeatedShared = gcdRationalPolynomialsMonic(
        sharedDenominator,
        differentiateRationalPolynomialExact(sharedDenominator));
    auto denominator = divideRationalPolynomialsExactly(
        repeatedRight, repeatedShared);
    if (!denominator)
        return {std::nullopt, RischFailure::ExactDivisionFailed};

    PolynomialRde result;
    result.denominator = monicRationalPolynomialExact(*denominator);
    result.derivativeCoefficient = multiplyRationalPolynomialsExact(
        normalizedCoefficient.denominator, result.denominator);
    result.valueCoefficient = subtractRationalPolynomialsExact(
        multiplyRationalPolynomialsExact(
            normalizedCoefficient.numerator, result.denominator),
        multiplyRationalPolynomialsExact(
            normalizedCoefficient.denominator,
            differentiateRationalPolynomialExact(result.denominator)));
    const RationalPolynomial rightNumerator =
        multiplyRationalPolynomialsExact(
            multiplyRationalPolynomialsExact(
                normalizedCoefficient.denominator,
                powerRationalPolynomialExact(result.denominator, 2)),
            normalizedRightHandSide.numerator);
    auto polynomialRight = divideRationalPolynomialsExactly(
        rightNumerator, normalizedRightHandSide.denominator);
    if (!polynomialRight)
        return {std::nullopt, RischFailure::NoRationalSolution};
    result.rightHandSide = std::move(*polynomialRight);
    for (const RationalPolynomial* polynomial : {
             &result.derivativeCoefficient,
             &result.valueCoefficient,
             &result.rightHandSide,
             &result.denominator})
        if (!budget.check(*polynomial))
            return {std::nullopt, budget.failure()};
    return {std::move(result), RischFailure::None};
}

[[nodiscard]] std::ptrdiff_t degreeOrMinusOne(
    const RationalPolynomial& value) {
    return value.isZero()
        ? std::ptrdiff_t{-1}
        : static_cast<std::ptrdiff_t>(value.degree());
}

[[nodiscard]] RischStageResult<std::size_t> polynomialDegreeBound(
    const PolynomialRde& equation,
    const RischOptions& options) {
    if (equation.derivativeCoefficient.isZero())
        return {std::nullopt, RischFailure::InvalidRationalFunction};
    if (equation.rightHandSide.isZero())
        return {std::size_t{0}, RischFailure::None};
    const std::ptrdiff_t derivativeDegree =
        degreeOrMinusOne(equation.derivativeCoefficient) - 1;
    const std::ptrdiff_t valueDegree =
        degreeOrMinusOne(equation.valueCoefficient);
    const std::ptrdiff_t rightDegree =
        degreeOrMinusOne(equation.rightHandSide);
    const std::ptrdiff_t operatorDegree = std::max(
        derivativeDegree, valueDegree);
    std::ptrdiff_t bound = std::max<std::ptrdiff_t>(
        0, rightDegree - operatorDegree);

    if (!equation.valueCoefficient.isZero()
        && valueDegree == derivativeDegree) {
        const Rational resonance = -equation.valueCoefficient.coefficient(
            equation.valueCoefficient.degree())
            / equation.derivativeCoefficient.coefficient(
                equation.derivativeCoefficient.degree());
        if (resonance.isInteger() && !resonance.numerator().isNegative()) {
            const std::string text = resonance.numerator().toString();
            std::uint64_t parsedValue = 0;
            const auto parsed = std::from_chars(
                text.data(), text.data() + text.size(), parsedValue);
            if (parsed.ec != std::errc{}
                || parsed.ptr != text.data() + text.size()
                || parsedValue > options.maximumRdeDegree)
                return {std::nullopt, RischFailure::DegreeLimit};
            const std::size_t exceptional =
                static_cast<std::size_t>(parsedValue);
            bound = std::max(
                bound, static_cast<std::ptrdiff_t>(exceptional));
        }
    }
    if (bound > static_cast<std::ptrdiff_t>(options.maximumRdeDegree))
        return {std::nullopt, RischFailure::DegreeLimit};
    return {static_cast<std::size_t>(bound), RischFailure::None};
}

struct LinearPolynomialSolution final {
    RationalPolynomial polynomial;
    std::size_t rank = 0;
};

[[nodiscard]] RischStageResult<LinearPolynomialSolution>
solvePolynomialEquation(
    const PolynomialRde& equation,
    std::size_t degreeBound,
    const RischOptions& options,
    RdeBudget& budget) {
    const std::size_t columns = degreeBound + 1;
    const std::size_t derivativeOutput = equation.derivativeCoefficient.degree()
        + (degreeBound == 0 ? 0 : degreeBound - 1);
    const std::size_t valueOutput = equation.valueCoefficient.isZero()
        ? 0
        : equation.valueCoefficient.degree() + degreeBound;
    const std::size_t rows = std::max({
        derivativeOutput,
        valueOutput,
        equation.rightHandSide.degree()}) + 1;
    if (columns > std::numeric_limits<std::size_t>::max() / (rows + 1)
        || rows * (columns + 1) > options.maximumRdeMatrixEntries)
        return {std::nullopt, RischFailure::RdeMatrixSizeLimit};

    std::vector<std::vector<Rational>> matrix(
        rows, std::vector<Rational>(columns + 1, zero()));
    for (std::size_t unknown = 0; unknown < columns; ++unknown) {
        if (unknown != 0) {
            const Rational multiplier{BigInt::fromUnsigned(unknown)};
            for (std::size_t i = 0;
                 i <= equation.derivativeCoefficient.degree(); ++i)
                matrix[i + unknown - 1][unknown] +=
                    equation.derivativeCoefficient.coefficient(i) * multiplier;
        }
        if (!equation.valueCoefficient.isZero())
            for (std::size_t i = 0;
                 i <= equation.valueCoefficient.degree(); ++i)
                matrix[i + unknown][unknown] +=
                    equation.valueCoefficient.coefficient(i);
    }
    for (std::size_t row = 0; row <= equation.rightHandSide.degree(); ++row)
        matrix[row][columns] = equation.rightHandSide.coefficient(row);
    if (!budget.charge(rows * (columns + 1)))
        return {std::nullopt, budget.failure()};

    std::vector<std::size_t> pivotColumns;
    std::size_t pivotRow = 0;
    for (std::size_t column = 0;
         column < columns && pivotRow < rows; ++column) {
        std::size_t selected = pivotRow;
        while (selected < rows && matrix[selected][column].isZero())
            ++selected;
        if (selected == rows)
            continue;
        if (selected != pivotRow)
            std::swap(matrix[selected], matrix[pivotRow]);
        const Rational pivot = matrix[pivotRow][column];
        for (std::size_t entry = column; entry <= columns; ++entry) {
            matrix[pivotRow][entry] /= pivot;
            if (!budget.check(matrix[pivotRow][entry]))
                return {std::nullopt, budget.failure()};
        }
        for (std::size_t row = 0; row < rows; ++row) {
            if (row == pivotRow || matrix[row][column].isZero())
                continue;
            const Rational scale = matrix[row][column];
            for (std::size_t entry = column; entry <= columns; ++entry) {
                matrix[row][entry] -= scale * matrix[pivotRow][entry];
                if (!budget.check(matrix[row][entry]))
                    return {std::nullopt, budget.failure()};
            }
        }
        pivotColumns.push_back(column);
        ++pivotRow;
    }

    for (std::size_t row = 0; row < rows; ++row) {
        bool zeroLeft = true;
        for (std::size_t column = 0; column < columns; ++column)
            zeroLeft = zeroLeft && matrix[row][column].isZero();
        if (zeroLeft && !matrix[row][columns].isZero())
            return {std::nullopt, RischFailure::NoRationalSolution};
    }

    std::vector<Rational> coefficients(columns, zero());
    for (std::size_t row = 0; row < pivotColumns.size(); ++row)
        coefficients[pivotColumns[row]] = matrix[row][columns];
    RationalPolynomial solution{std::move(coefficients)};
    const RationalPolynomial reconstructed = addRationalPolynomialsExact(
        multiplyRationalPolynomialsExact(
            equation.derivativeCoefficient,
            differentiateRationalPolynomialExact(solution)),
        multiplyRationalPolynomialsExact(
            equation.valueCoefficient, solution));
    if (reconstructed.coefficients()
        != equation.rightHandSide.coefficients())
        return {std::nullopt, RischFailure::CertificateFailed};
    return {
        LinearPolynomialSolution{std::move(solution), pivotColumns.size()},
        RischFailure::None};
}

[[nodiscard]] bool validFunction(const RationalFunction& value) {
    return !value.denominator.isZero();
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

[[nodiscard]] DifferentialPolynomial addDifferentialPolynomials(
    const DifferentialPolynomial& lhs,
    const DifferentialPolynomial& rhs) {
    const std::size_t count = std::max(
        lhs.coefficients().size(), rhs.coefficients().size());
    std::vector<RationalFunction> coefficients(count);
    for (std::size_t i = 0; i < count; ++i)
        coefficients[i] = addRationalFunctionsExact(
            lhs.coefficient(i), rhs.coefficient(i));
    return DifferentialPolynomial{std::move(coefficients)};
}

[[nodiscard]] DifferentialPolynomial subtractDifferentialPolynomials(
    const DifferentialPolynomial& lhs,
    const DifferentialPolynomial& rhs) {
    const std::size_t count = std::max(
        lhs.coefficients().size(), rhs.coefficients().size());
    std::vector<RationalFunction> coefficients(count);
    for (std::size_t i = 0; i < count; ++i)
        coefficients[i] = subtractRationalFunctionsExact(
            lhs.coefficient(i), rhs.coefficient(i));
    return DifferentialPolynomial{std::move(coefficients)};
}

[[nodiscard]] bool differentialPolynomialWithinBudget(
    const DifferentialPolynomial& value,
    const RischOptions& options) {
    if (value.degree() > options.maximumRdeDegree)
        return false;
    for (const RationalFunction& coefficient : value.coefficients())
        if (functionBudgetFailure(coefficient, options) != RischFailure::None)
            return false;
    return true;
}

using LaurentMap = std::map<std::int64_t, RationalFunction>;

[[nodiscard]] LaurentMap normalizeLaurent(
    const std::vector<ExponentialLaurentTerm>& terms) {
    LaurentMap result;
    for (const ExponentialLaurentTerm& term : terms) {
        auto [iterator, inserted] = result.try_emplace(
            term.exponent, canonicalizeRationalFunction(term.coefficient));
        if (!inserted)
            iterator->second = addRationalFunctionsExact(
                iterator->second, term.coefficient);
    }
    for (auto iterator = result.begin(); iterator != result.end();) {
        if (iterator->second.numerator.isZero())
            iterator = result.erase(iterator);
        else
            ++iterator;
    }
    return result;
}

[[nodiscard]] std::vector<ExponentialLaurentTerm> laurentTerms(
    LaurentMap value) {
    std::vector<ExponentialLaurentTerm> result;
    result.reserve(value.size());
    for (auto& [exponent, coefficient] : value)
        result.push_back({exponent, std::move(coefficient)});
    return result;
}

} // namespace

RischStageResult<RationalRdeSolution> solveRationalDifferentialEquation(
    const RationalFunction& coefficient,
    const RationalFunction& rightHandSide,
    const RischOptions& options) {
    if (!validFunction(coefficient) || !validFunction(rightHandSide))
        return {std::nullopt, RischFailure::ZeroDenominator};
    const RationalFunction normalizedCoefficient =
        canonicalizeRationalFunction(coefficient);
    const RationalFunction normalizedRightHandSide =
        canonicalizeRationalFunction(rightHandSide);
    if (normalizedRightHandSide.numerator.isZero()) {
        RationalRdeSolution zeroSolution;
        zeroSolution.weakNormalizer = onePolynomial();
        zeroSolution.normalDenominator = onePolynomial();
        zeroSolution.exactVerified = true;
        return {std::move(zeroSolution), RischFailure::None};
    }
    const RischFailure coefficientFailure = functionBudgetFailure(
        normalizedCoefficient, options);
    if (coefficientFailure != RischFailure::None)
        return {std::nullopt, coefficientFailure};
    const RischFailure rightFailure = functionBudgetFailure(
        normalizedRightHandSide, options);
    if (rightFailure != RischFailure::None)
        return {std::nullopt, rightFailure};

    RdeBudget budget{options};
    auto weak = weakNormalize(
        normalizedCoefficient, normalizedRightHandSide, options, budget);
    if (!weak)
        return {std::nullopt, weak.failure};
    auto polynomialEquation = normalDenominator(
        weak.value->coefficient, weak.value->rightHandSide, budget);
    if (!polynomialEquation)
        return {std::nullopt, polynomialEquation.failure};
    auto bound = polynomialDegreeBound(*polynomialEquation.value, options);
    if (!bound)
        return {std::nullopt, bound.failure};
    auto polynomialSolution = solvePolynomialEquation(
        *polynomialEquation.value, *bound.value, options, budget);
    if (!polynomialSolution)
        return {std::nullopt, polynomialSolution.failure};

    RationalFunction solution{
        polynomialSolution.value->polynomial,
        multiplyRationalPolynomialsExact(
            polynomialEquation.value->denominator,
            weak.value->normalizer)};
    solution = canonicalizeRationalFunction(std::move(solution));
    if (!budget.check(solution))
        return {std::nullopt, budget.failure()};
    RationalRdeSolution result{
        std::move(solution),
        weak.value->normalizer,
        polynomialEquation.value->denominator,
        *bound.value,
        polynomialSolution.value->rank,
        budget.steps(),
        false};
    result.exactVerified = verifyRationalDifferentialEquation(
        normalizedCoefficient, normalizedRightHandSide, result);
    if (!result.exactVerified)
        return {std::nullopt, RischFailure::CertificateFailed};
    return {std::move(result), RischFailure::None};
}

bool verifyRationalDifferentialEquation(
    const RationalFunction& coefficient,
    const RationalFunction& rightHandSide,
    const RationalRdeSolution& solution) {
    if (!validFunction(coefficient) || !validFunction(rightHandSide)
        || !validFunction(solution.solution))
        return false;
    const RationalFunction reconstructed = addRationalFunctionsExact(
        differentiateRationalFunctionExact(solution.solution),
        multiplyRationalFunctionsExact(coefficient, solution.solution));
    return equivalentRationalFunctions(reconstructed, rightHandSide);
}

RischStageResult<LimitedRationalIntegral>
limitedIntegrateRationalFunction(
    const RationalFunction& input,
    const RationalFunction& differentialCoefficient,
    const RischOptions& options) {
    if (!validFunction(input) || !validFunction(differentialCoefficient))
        return {std::nullopt, RischFailure::ZeroDenominator};
    auto inputHermite = hermiteReduceRationalFunction(input, options);
    if (!inputHermite)
        return {std::nullopt, inputHermite.failure};
    auto differentialHermite = hermiteReduceRationalFunction(
        differentialCoefficient, options);
    if (!differentialHermite)
        return {std::nullopt, differentialHermite.failure};

    Rational multiplier = zero();
    const RationalFunction& inputRemainder =
        inputHermite.value->squareFreePart;
    const RationalFunction& differentialRemainder =
        differentialHermite.value->squareFreePart;
    if (!inputRemainder.numerator.isZero()) {
        if (differentialRemainder.numerator.isZero())
            return {std::nullopt, RischFailure::NoRationalSolution};
        const auto quotient = divideRationalFunctionsExact(
            inputRemainder, differentialRemainder);
        if (!quotient)
            return {std::nullopt, RischFailure::ExactDivisionFailed};
        const auto constant = constantValue(*quotient);
        if (!constant)
            return {std::nullopt, RischFailure::NoRationalSolution};
        multiplier = *constant;
    }

    const RationalFunction rationalPart = subtractRationalFunctionsExact(
        inputHermite.value->rationalPart,
        multiplyRationalFunctionsExact(
            constantFunction(multiplier),
            differentialHermite.value->rationalPart));
    LimitedRationalIntegral result{
        rationalPart, multiplier, false};
    const RationalFunction reconstructed = addRationalFunctionsExact(
        differentiateRationalFunctionExact(result.rationalPart),
        multiplyRationalFunctionsExact(
            constantFunction(result.constantMultiple),
            differentialCoefficient));
    result.exactVerified = equivalentRationalFunctions(reconstructed, input);
    if (!result.exactVerified)
        return {std::nullopt, RischFailure::CertificateFailed};
    return {std::move(result), RischFailure::None};
}

RischStageResult<PrimitivePolynomialReduction> reducePrimitivePolynomial(
    const DifferentialPolynomial& input,
    const RationalFunction& differentialCoefficient,
    const RischOptions& options) {
    if (!validFunction(differentialCoefficient))
        return {std::nullopt, RischFailure::ZeroDenominator};
    if (input.degree() > options.maximumRdeDegree)
        return {std::nullopt, RischFailure::DegreeLimit};
    const DifferentialDerivation derivation{
        DifferentialExtensionKind::Primitive, differentialCoefficient};
    DifferentialPolynomial remainder = input;
    DifferentialPolynomial antiderivative;
    std::size_t steps = 0;
    while (!remainder.isZero() && remainder.degree() != 0) {
        if (++steps > options.maximumRdeSteps)
            return {std::nullopt, RischFailure::RdeStepLimit};
        const std::size_t degree = remainder.degree();
        auto leadingIntegral = limitedIntegrateRationalFunction(
            remainder.coefficient(degree), differentialCoefficient, options);
        if (!leadingIntegral)
            return {std::nullopt, leadingIntegral.failure};
        std::vector<RationalFunction> coefficients(degree + 2);
        coefficients[degree] = leadingIntegral.value->rationalPart;
        coefficients[degree + 1] = constantFunction(
            leadingIntegral.value->constantMultiple
            / Rational{BigInt::fromUnsigned(degree + 1)});
        DifferentialPolynomial correction{std::move(coefficients)};
        auto derivative = differentiateDifferentialPolynomial(
            correction, derivation, options);
        if (!derivative)
            return {std::nullopt, derivative.failure};
        remainder = subtractDifferentialPolynomials(
            remainder, *derivative.value);
        antiderivative = addDifferentialPolynomials(
            antiderivative, correction);
        if (!differentialPolynomialWithinBudget(remainder, options)
            || !differentialPolynomialWithinBudget(antiderivative, options))
            return {std::nullopt, RischFailure::IntermediateBitLimit};
        if (!remainder.isZero() && remainder.degree() >= degree)
            return {std::nullopt, RischFailure::CertificateFailed};
    }

    PrimitivePolynomialReduction result{
        std::move(antiderivative),
        remainder.coefficient(0),
        steps,
        false};
    auto derivative = differentiateDifferentialPolynomial(
        result.polynomialPart, derivation, options);
    if (!derivative)
        return {std::nullopt, derivative.failure};
    const DifferentialPolynomial reconstructed = addDifferentialPolynomials(
        *derivative.value,
        DifferentialPolynomial{{result.lowerFieldRemainder}});
    result.exactVerified = equivalentDifferentialPolynomials(
        reconstructed, input);
    if (!result.exactVerified)
        return {std::nullopt, RischFailure::CertificateFailed};
    return {std::move(result), RischFailure::None};
}

RischStageResult<ExponentialLaurentReduction>
reduceExponentialLaurentPolynomial(
    const std::vector<ExponentialLaurentTerm>& input,
    const RationalFunction& differentialCoefficient,
    const RischOptions& options) {
    if (!validFunction(differentialCoefficient))
        return {std::nullopt, RischFailure::ZeroDenominator};
    const LaurentMap normalized = normalizeLaurent(input);
    LaurentMap antiderivative;
    RationalFunction lowerFieldRemainder;
    std::size_t steps = 0;
    for (const auto& [exponent, coefficient] : normalized) {
        if (exponent == 0) {
            lowerFieldRemainder = addRationalFunctionsExact(
                lowerFieldRemainder, coefficient);
            continue;
        }
        if (++steps > options.maximumRdeSteps)
            return {std::nullopt, RischFailure::RdeStepLimit};
        const RationalFunction rdeCoefficient =
            multiplyRationalFunctionsExact(
                constantFunction(Rational{BigInt{exponent}}),
                differentialCoefficient);
        auto solved = solveRationalDifferentialEquation(
            rdeCoefficient, coefficient, options);
        if (!solved)
            return {std::nullopt, solved.failure};
        antiderivative.emplace(exponent, solved.value->solution);
    }
    ExponentialLaurentReduction result{
        laurentTerms(std::move(antiderivative)),
        std::move(lowerFieldRemainder),
        steps,
        false};
    result.exactVerified = verifyExponentialLaurentReduction(
        input, differentialCoefficient, result);
    if (!result.exactVerified)
        return {std::nullopt, RischFailure::CertificateFailed};
    return {std::move(result), RischFailure::None};
}

bool verifyExponentialLaurentReduction(
    const std::vector<ExponentialLaurentTerm>& input,
    const RationalFunction& differentialCoefficient,
    const ExponentialLaurentReduction& reduction) {
    if (!validFunction(differentialCoefficient)
        || !validFunction(reduction.lowerFieldRemainder))
        return false;
    const LaurentMap expected = normalizeLaurent(input);
    LaurentMap reconstructed;
    for (const ExponentialLaurentTerm& term : reduction.laurentPart) {
        const RationalFunction differentiated = addRationalFunctionsExact(
            differentiateRationalFunctionExact(term.coefficient),
            multiplyRationalFunctionsExact(
                constantFunction(Rational{BigInt{term.exponent}}),
                multiplyRationalFunctionsExact(
                    differentialCoefficient, term.coefficient)));
        auto [iterator, inserted] = reconstructed.try_emplace(
            term.exponent, differentiated);
        if (!inserted)
            iterator->second = addRationalFunctionsExact(
                iterator->second, differentiated);
    }
    reconstructed[0] = addRationalFunctionsExact(
        reconstructed[0], reduction.lowerFieldRemainder);
    for (auto iterator = reconstructed.begin(); iterator != reconstructed.end();) {
        if (iterator->second.numerator.isZero())
            iterator = reconstructed.erase(iterator);
        else
            ++iterator;
    }
    if (reconstructed.size() != expected.size())
        return false;
    auto lhs = reconstructed.begin();
    auto rhs = expected.begin();
    for (; lhs != reconstructed.end(); ++lhs, ++rhs)
        if (lhs->first != rhs->first
            || !equivalentRationalFunctions(lhs->second, rhs->second))
            return false;
    return true;
}

namespace {

using SparsePolynomial = MultivariateRationalPolynomial;

[[nodiscard]] SparsePolynomial sparseConstant(const Rational& value) {
    return SparsePolynomial{{PolynomialTerm{Monomial{}, value}}};
}

[[nodiscard]] SparsePolynomial sparseMonomial(
    std::span<const expression::Symbol> variables, std::span<const std::size_t> exponents) {
    std::vector<MonomialFactor> factors;
    for (std::size_t i = 0; i < exponents.size(); ++i)
        if (exponents[i]) factors.push_back({variables[i], exponents[i]});
    return SparsePolynomial{{PolynomialTerm{Monomial{std::move(factors)}, one()}}};
}

struct ExactColumnSolution final {
    std::vector<Rational> coefficients;
    std::size_t rank = 0;
};

[[nodiscard]] RischStageResult<ExactColumnSolution> solveExactMatrix(
    std::vector<std::vector<Rational>> matrix, std::size_t columns,
    const RischOptions& options) {
    const std::size_t rows = matrix.size();
    if (rows > options.maximumRdeMatrixEntries / (columns + 1))
        return {std::nullopt, RischFailure::RdeMatrixSizeLimit};
    RdeBudget budget{options};
    if (!budget.charge(rows * (columns + 1)))
        return {std::nullopt, budget.failure()};
    std::vector<std::size_t> pivots;
    for (std::size_t column = 0; column < columns && pivots.size() < rows; ++column) {
        const std::size_t pivotRow = pivots.size();
        std::size_t selected = pivotRow;
        while (selected < rows && matrix[selected][column].isZero()) ++selected;
        if (selected == rows) continue;
        std::swap(matrix[selected], matrix[pivotRow]);
        const Rational pivot = matrix[pivotRow][column];
        for (std::size_t entry = column; entry <= columns; ++entry) {
            matrix[pivotRow][entry] /= pivot;
            if (!budget.check(matrix[pivotRow][entry]))
                return {std::nullopt, budget.failure()};
        }
        for (std::size_t row = pivotRow + 1; row < rows; ++row) {
            if (matrix[row][column].isZero()) continue;
            const Rational scale = matrix[row][column];
            for (std::size_t entry = column; entry <= columns; ++entry) {
                matrix[row][entry] -= scale * matrix[pivotRow][entry];
                if (!budget.check(matrix[row][entry]))
                    return {std::nullopt, budget.failure()};
            }
        }
        pivots.push_back(column);
    }
    for (std::size_t row = pivots.size(); row < rows; ++row)
        if (!matrix[row][columns].isZero())
            return {std::nullopt, RischFailure::NoRationalSolution};
    std::vector<Rational> result(columns, zero());
    for (std::size_t row = pivots.size(); row-- > 0;) {
        Rational value = matrix[row][columns];
        for (std::size_t column = pivots[row] + 1; column < columns; ++column) {
            value -= matrix[row][column] * result[column];
            if (!budget.check(value)) return {std::nullopt, budget.failure()};
        }
        result[pivots[row]] = std::move(value);
    }
    return {ExactColumnSolution{std::move(result), pivots.size()}, RischFailure::None};
}

[[nodiscard]] RischStageResult<ExactColumnSolution> solveSparseColumns(
    std::span<const SparsePolynomial> columns, const SparsePolynomial& rhs,
    std::span<const expression::Symbol> variables, const RischOptions& options) {
    std::map<std::vector<std::size_t>, std::vector<Rational>> rows;
    const auto accumulate = [&](const SparsePolynomial& polynomial, std::size_t column) {
        for (const auto& term : polynomial.terms()) {
            std::vector<std::size_t> key;
            for (const auto& variable : variables) key.push_back(term.monomial.exponentOf(variable));
            auto [entry, inserted] = rows.try_emplace(std::move(key));
            if (inserted) entry->second.resize(columns.size() + 1, zero());
            entry->second[column] += term.coefficient;
        }
    };
    for (std::size_t i = 0; i < columns.size(); ++i) {
        accumulate(columns[i], i);
        if (rows.size() > options.maximumRdeMatrixEntries / (columns.size() + 1))
            return {std::nullopt, RischFailure::RdeMatrixSizeLimit};
    }
    accumulate(rhs, columns.size());
    std::vector<std::vector<Rational>> matrix;
    for (auto& entry : rows) matrix.push_back(std::move(entry.second));
    return solveExactMatrix(std::move(matrix), columns.size(), options);
}

// Q(x)ではなく，実際の下位の体の塔K上で一変数Euclid法を行う。全除算をK内で実行し，
// 微分にはD(K)も含める。
class TowerPolynomialRing final {
public:
    using P = std::vector<TowerRationalFunction>;
    RationalTowerField& field;
    const RischOptions& options;
    std::size_t top;
    RischFailure error = RischFailure::None;
    std::size_t steps = 0;

    TowerPolynomialRing(RationalTowerField& f, const RischOptions& o, std::size_t index)
        : field(f), options(o), top(index) {}
    TowerRationalFunction zeroValue() { return field.constant(zero()); }
    P oneValue() { return {field.constant(one())}; }
    static void trim(P& p) {
        while (!p.empty() && p.back().numerator.isZero()) p.pop_back();
    }
    bool charge() {
        if (++steps > options.maximumDifferentialOperations) error = RischFailure::DifferentialOperationLimit;
        return failure() == RischFailure::None;
    }
    RischFailure failure() const {
        return field.failure() != RischFailure::None ? field.failure() : error;
    }
    P polynomial(const MultivariateRationalPolynomial& value) {
        P p(value.degree(field.variables()[top]) + 1, zeroValue());
        for (const auto& term : value.terms()) {
            for (std::size_t i = top + 1; i < field.variables().size(); ++i)
                if (term.monomial.exponentOf(field.variables()[i])) error = RischFailure::UnsupportedExtension;
            const auto exponent = term.monomial.exponentOf(field.variables()[top]);
            p[exponent] = field.add(p[exponent], {MultivariateRationalPolynomial{{
                {term.monomial.without(field.variables()[top]), term.coefficient}}}, sparseConstant(one())});
        }
        trim(p); return p;
    }
    TowerRationalFunction pack(const P& p) {
        auto result = zeroValue();
        auto power = field.constant(one());
        const auto variable = field.variable(top);
        for (std::size_t i = 0; i < p.size(); ++i) {
            result = field.add(result, field.multiply(p[i], power));
            if (i + 1 < p.size()) power = field.multiply(power, variable);
        }
        return result;
    }
    P add(const P& a, const P& b) {
        P p(std::max(a.size(), b.size()), zeroValue());
        for (std::size_t i = 0; i < p.size(); ++i)
            p[i] = field.add(i < a.size() ? a[i] : zeroValue(), i < b.size() ? b[i] : zeroValue());
        trim(p); charge(); return p;
    }
    P scale(P p, const TowerRationalFunction& c) {
        for (auto& coefficient : p) coefficient = field.multiply(coefficient, c);
        trim(p); charge(); return p;
    }
    P subtract(const P& a, const P& b) { return add(a, scale(b, field.constant(-one()))); }
    P multiply(const P& a, const P& b) {
        if (a.empty() || b.empty()) return {};
        if (a.size() + b.size() - 2 > options.maximumHermiteDegree) {
            error = RischFailure::DegreeLimit; return {};
        }
        P p(a.size() + b.size() - 1, zeroValue());
        for (std::size_t i = 0; i < a.size(); ++i)
            for (std::size_t j = 0; j < b.size(); ++j)
                p[i+j] = field.add(p[i+j], field.multiply(a[i], b[j]));
        trim(p); charge(); return p;
    }
    P power(P p, std::size_t k) {
        auto result = oneValue();
        while (k && failure() == RischFailure::None) {
            if (k & 1) result = multiply(result, p);
            k >>= 1;
            if (k) p = multiply(p, p);
        }
        return result;
    }
    std::pair<P,P> divide(P a, const P& b) {
        if (b.empty()) { error = RischFailure::ZeroDenominator; return {}; }
        P q(a.size() >= b.size() ? a.size() - b.size() + 1 : 0, zeroValue());
        while (!a.empty() && a.size() >= b.size() && charge()) {
            const auto oldSize = a.size(), shift = a.size() - b.size();
            auto c = field.divide(a.back(), b.back());
            q[shift] = field.add(q[shift], c);
            P product(shift, zeroValue());
            auto scaled = scale(b, c); product.insert(product.end(), scaled.begin(), scaled.end());
            a = subtract(a, product);
            if (a.size() >= oldSize) { error = RischFailure::CertificateFailed; break; }
        }
        trim(q); return {std::move(q), std::move(a)};
    }
    P exactDivide(const P& a, const P& b) {
        auto [q,r] = divide(a,b);
        if (!r.empty()) error = RischFailure::ExactDivisionFailed;
        return q;
    }
    P monic(P p) {
        return p.empty() ? p : scale(p, field.divide(field.constant(one()), p.back()));
    }
    P gcd(P a, P b) {
        while (!b.empty() && charge()) {
            auto r = divide(a,b).second; a = std::move(b); b = std::move(r);
        }
        return monic(std::move(a));
    }
    std::optional<P> inverseModulo(P a, const P& modulus) {
        P b = modulus, s = oneValue(), u;
        while (!b.empty() && charge()) {
            auto [q,r] = divide(a,b); auto next = subtract(s,multiply(q,u));
            a = std::move(b); b = std::move(r); s = std::move(u); u = std::move(next);
        }
        if (a.size() != 1 || failure() != RischFailure::None) return std::nullopt;
        return divide(scale(s,field.divide(field.constant(one()),a[0])),modulus).second;
    }
    P partial(const P& p) {
        P result;
        for (std::size_t i = 1; i < p.size(); ++i)
            result.push_back(field.multiply(p[i],field.constant(Rational{BigInt::fromUnsigned(i)})));
        trim(result); return result;
    }
    std::optional<P> asPolynomial(const TowerRationalFunction& value) {
        const auto denominator = polynomial(value.denominator);
        if (denominator.size() != 1) return std::nullopt;
        return scale(polynomial(value.numerator),field.divide(field.constant(one()),denominator[0]));
    }
    P derivative(const P& p) {
        const auto dt = asPolynomial(field.derivative(field.variable(top)));
        if (!dt || dt->size() > 2) { error = RischFailure::UnsupportedExtension; return {}; }
        P result;
        for (const auto& c : p) result.push_back(field.derivative(c));
        trim(result); return add(result,multiply(partial(p),*dt));
    }
    std::pair<P,P> fraction(const TowerRationalFunction& value,bool cancel=true) {
        auto a = polynomial(value.numerator), b = polynomial(value.denominator);
        if(cancel) {
            const auto common = gcd(a,b);
            if (!common.empty()) { a = exactDivide(a,common); b = exactDivide(b,common); }
        }
        if (b.empty()) { error = RischFailure::ZeroDenominator; return {}; }
        auto inverse = field.divide(field.constant(one()),b.back());
        return {scale(a,inverse),scale(b,inverse)};
    }
    TowerRationalFunction ratio(const P& a,const P& b) { return field.divide(pack(a),pack(b)); }
};

[[nodiscard]] std::optional<RationalFunction> towerBaseFunction(
    const TowerRationalFunction& value, const expression::Symbol& variable) {
    const auto convert = [&](const MultivariateRationalPolynomial& p) -> std::optional<RationalPolynomial> {
        std::vector<Rational> coefficients(p.degree(variable)+1,zero());
        for (const auto& term : p.terms()) {
            for (const auto& factor : term.monomial.factors())
                if (factor.variable != variable) return std::nullopt;
            coefficients[term.monomial.exponentOf(variable)] += term.coefficient;
        }
        return RationalPolynomial{std::move(coefficients)};
    };
    auto n=convert(value.numerator),d=convert(value.denominator);
    if (!n || !d || d->isZero()) return std::nullopt;
    return RationalFunction{*n,*d};
}
[[nodiscard]] TowerRationalFunction towerFromBaseFunction(
    const RationalFunction& value,RationalTowerField& field) {
    const auto convert = [&](const RationalPolynomial& p) {
        std::vector<PolynomialTerm> terms;
        for (std::size_t i=0;i<=p.degree();++i) if (!p.coefficient(i).isZero())
            terms.push_back({Monomial{{{field.variables()[0],i}}},p.coefficient(i)});
        return MultivariateRationalPolynomial{std::move(terms)};
    };
    return field.normalize({convert(value.numerator),convert(value.denominator)});
}

using TowerP = TowerPolynomialRing::P;

// 分割には全微分を使い，重複度にはpartial_tを使う。
[[nodiscard]] std::pair<TowerP,TowerP> splitTowerDenominator(
    TowerPolynomialRing& ring, const TowerP& denominator) {
    auto repeated = ring.gcd(denominator, ring.partial(denominator));
    auto current = ring.exactDivide(denominator, repeated);
    auto normal = ring.oneValue(), special = ring.oneValue();
    for (std::size_t k = 1; current.size() > 1 && ring.charge(); ++k) {
        const auto common = ring.gcd(current, repeated);
        const auto factor = ring.exactDivide(current, common);
        const auto s = ring.gcd(factor, ring.derivative(factor));
        normal = ring.multiply(normal, ring.power(ring.exactDivide(factor, s), k));
        special = ring.multiply(special, ring.power(s, k));
        repeated = ring.exactDivide(repeated, common);
        current = common;
    }
    return {std::move(normal), std::move(special)};
}

// K[t]/fで微分留数による乗算の特性多項式を求める。Newton恒等式により，
// 塔に第二の記号変数を導入しない。
[[nodiscard]] TowerP towerResidueCharacteristicPolynomial(
    TowerPolynomialRing& ring, const TowerP& residue, const TowerP& factor) {
    const auto n = factor.size() - 1;
    if (n > ring.options.maximumRdeMatrixEntries / std::max<std::size_t>(1,n)) {
        ring.error = RischFailure::RdeMatrixSizeLimit; return {};
    }
    std::vector<TowerP> matrix(n, TowerP(n, ring.zeroValue()));
    auto column = residue;
    for (std::size_t j = 0; j < n; ++j) {
        for (std::size_t i = 0; i < column.size(); ++i) matrix[i][j] = column[i];
        column.insert(column.begin(), ring.zeroValue());
        column = ring.divide(column, factor).second;
    }
    auto power = matrix;
    TowerP traces, descending{ring.field.constant(one())};
    for (std::size_t k = 1; k <= n && ring.charge(); ++k) {
        auto trace = ring.zeroValue();
        for (std::size_t i = 0; i < n; ++i) trace = ring.field.add(trace, power[i][i]);
        traces.push_back(std::move(trace));
        auto c = ring.zeroValue();
        for (std::size_t i = 1; i <= k; ++i)
            c = ring.field.add(c, ring.field.multiply(descending[k-i], traces[i-1]));
        descending.push_back(ring.field.multiply(c, ring.field.constant(-one()/Rational{BigInt::fromUnsigned(k)})));
        if (k == n) break;
        std::vector<TowerP> next(n, TowerP(n, ring.zeroValue()));
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < n; ++j)
                for (std::size_t h = 0; h < n; ++h)
                    next[i][j] = ring.field.add(next[i][j], ring.field.multiply(power[i][h], matrix[h][j]));
        power = std::move(next);
    }
    std::reverse(descending.begin(), descending.end());
    return descending;
}

// 有理数の定数根は，下位体の全単項式の係数を零にする必要がある。
// それらのQ[z]上の最大公約数から全候補を得る。整数範囲を推測したり，
// 変動する留数を定数だと断定したりしない。
[[nodiscard]] RischStageResult<RationalPolynomial> towerConstantRootPolynomial(
    TowerPolynomialRing& ring, const TowerP& polynomial) {
    auto common = ring.field.constant(one());
    for (const auto& c : polynomial)
        common = ring.field.multiply(common, {c.denominator, sparseConstant(one())});
    std::map<std::vector<std::size_t>,std::vector<Rational>> equations;
    for (std::size_t j = 0; j < polynomial.size(); ++j) {
        const auto c = ring.field.multiply(polynomial[j], common);
        if (ring.failure() != RischFailure::None) return {std::nullopt,ring.failure()};
        if (c.denominator.totalDegree()) return {std::nullopt,RischFailure::CertificateFailed};
        const auto scale = c.denominator.terms().front().coefficient;
        for (const auto& term : c.numerator.terms()) {
            std::vector<std::size_t> key;
            for (const auto& variable : ring.field.variables()) key.push_back(term.monomial.exponentOf(variable));
            auto [entry, inserted] = equations.try_emplace(std::move(key));
            if (inserted) entry->second.resize(polynomial.size(),zero());
            entry->second[j] += term.coefficient/scale;
        }
    }
    RationalPolynomial result;
    for (auto& [key,c] : equations) {
        (void)key;
        result = gcdRationalPolynomialsMonic(result,RationalPolynomial{std::move(c)});
        if (!result.degree()) break;
    }
    if (result.isZero()) return {std::nullopt,RischFailure::CertificateFailed};
    return {std::move(result),RischFailure::None};
}

[[nodiscard]] RischStageResult<TowerRationalFunction> towerWeakNormalizer(
    TowerPolynomialRing& ring, const TowerP& numerator, const TowerP& denominator) {
    const auto [normal,special] = splitTowerDenominator(ring,denominator);
    (void)special;
    const auto repeated = ring.gcd(normal,ring.partial(normal));
    const auto squareFree = ring.exactDivide(normal,repeated);
    const auto simple = ring.exactDivide(squareFree,ring.gcd(squareFree,repeated));
    auto q = ring.oneValue();
    if (simple.size() <= 1) return {ring.pack(q),ring.failure()};
    const auto other = ring.exactDivide(denominator,simple);
    const auto inverseOther = ring.inverseModulo(other,simple);
    const auto inverseD = ring.inverseModulo(ring.derivative(simple),simple);
    if (!inverseOther || !inverseD)
        return {std::nullopt,ring.failure()==RischFailure::None ? RischFailure::CertificateFailed : ring.failure()};
    auto residue = ring.divide(ring.multiply(ring.divide(numerator,simple).second,*inverseOther),simple).second;
    residue = ring.divide(ring.multiply(residue,*inverseD),simple).second;
    const auto characteristic = towerResidueCharacteristicPolynomial(ring,residue,simple);
    if (ring.failure()!=RischFailure::None) return {std::nullopt,ring.failure()};
    const auto constantRoots = towerConstantRootPolynomial(ring,characteristic);
    if (!constantRoots) return {std::nullopt,constantRoots.failure};
    auto remaining = *constantRoots.value;
    while (remaining.degree() && ring.charge()) {
        const auto root = findRationalRoot(remaining,RationalRootSearchOptions{
            ring.options.maximumRdeResidueCandidates,ring.options.maximumRdeResidueCandidates});
        if (!root.root) {
            if (!root.complete) return {std::nullopt,RischFailure::ResidueSearchLimit};
            break;
        }
        const auto rest = divideByLinearFactor(remaining,*root.root);
        if (!rest) return {std::nullopt,RischFailure::CertificateFailed};
        remaining = *rest;
        if (!root.root->isInteger() || !root.root->numerator().isPositive()) continue;
        const auto integer = positiveIntegerValue(*root.root);
        if (!integer || *integer>ring.options.maximumRdeIntegerResidue)
            return {std::nullopt,RischFailure::DegreeLimit};
        auto difference = residue;
        if (difference.empty()) difference.push_back(ring.zeroValue());
        difference[0] = ring.field.subtract(difference[0],ring.field.constant(*root.root));
        TowerPolynomialRing::trim(difference);
        const auto factor = ring.gcd(simple,difference);
        if (factor.size() <= 1) return {std::nullopt,RischFailure::CertificateFailed};
        // 同じ固有値が複数あっても，一つの因子を表し，極の重複ではない。
        while (remaining.degree() && evaluatePolynomial(remaining,*root.root).isZero()) {
            const auto quotient = divideByLinearFactor(remaining,*root.root);
            if (!quotient) return {std::nullopt,RischFailure::CertificateFailed};
            remaining = *quotient;
        }
        q = ring.multiply(q,ring.power(factor,static_cast<std::size_t>(*integer)));
    }
    if (ring.failure()!=RischFailure::None) return {std::nullopt,ring.failure()};
    return {ring.pack(q),RischFailure::None};
}

// RothsteinのSPDE：A Dq+Bq=Cの解はq=A h+r，r=B^-1 C mod Aと書ける。
// 各置換で証明済みの次数上限が下がる。
[[nodiscard]] RischStageResult<TowerP> solveTowerPolynomialEquation(
    TowerPolynomialRing& ring,TowerP A,TowerP B,TowerP C,std::size_t bound) {
    if (!ring.charge()) return {std::nullopt,ring.failure()};
    const auto common=ring.gcd(A,B);
    const auto [divided,remainder]=ring.divide(C,common);
    if (ring.failure()!=RischFailure::None) return {std::nullopt,ring.failure()};
    if (!remainder.empty()) return {std::nullopt,RischFailure::NoRationalSolution};
    A=ring.exactDivide(A,common); B=ring.exactDivide(B,common); C=divided;
    if (A.size()>1) {
        const auto inverse=ring.inverseModulo(B,A);
        if (!inverse) return {std::nullopt,ring.failure()==RischFailure::None ? RischFailure::CertificateFailed : ring.failure()};
        const auto r=ring.divide(ring.multiply(ring.divide(C,A).second,*inverse),A).second;
        if (A.size()-1>bound) {
            if (r.size()>bound+1 || !ring.subtract(C,ring.add(ring.multiply(A,ring.derivative(r)),ring.multiply(B,r))).empty())
                return {std::nullopt,ring.failure()==RischFailure::None ? RischFailure::NoRationalSolution : ring.failure()};
            return {r,RischFailure::None};
        }
        const auto nextC=ring.subtract(ring.exactDivide(ring.subtract(C,ring.multiply(B,r)),A),ring.derivative(r));
        const auto nextB=ring.add(B,ring.derivative(A));
        const auto h=solveTowerPolynomialEquation(ring,A,nextB,nextC,bound-(A.size()-1));
        if (!h) return h;
        return {ring.add(ring.multiply(A,*h.value),r),ring.failure()};
    }
    if (A.empty()) return {std::nullopt,RischFailure::CertificateFailed};
    const auto inverse=ring.field.divide(ring.field.constant(one()),A[0]);
    B=ring.scale(B,inverse); C=ring.scale(C,inverse);
    if (B.size()>1) {
        TowerP result;
        while (!C.empty() && ring.charge()) {
            if (C.size()<B.size() || C.size()-B.size()>bound)
                return {std::nullopt,RischFailure::NoRationalSolution};
            TowerP term(C.size()-B.size()+1,ring.zeroValue());
            term.back()=ring.field.divide(C.back(),B.back());
            const auto oldSize=C.size();
            C=ring.subtract(C,ring.add(ring.derivative(term),ring.multiply(B,term)));
            result=ring.add(result,term);
            if (C.size()>=oldSize) return {std::nullopt,ring.failure()==RischFailure::None ? RischFailure::CertificateFailed : ring.failure()};
        }
        return {std::move(result),ring.failure()};
    }
    const auto dt=ring.asPolynomial(ring.field.derivative(ring.field.variable(ring.top)));
    if (!dt || dt->size()>2) return {std::nullopt,RischFailure::UnsupportedExtension};
    const bool exponential=dt->size()==2 && (*dt)[0].numerator.isZero();
    const auto coefficient=B.empty()?ring.zeroValue():B[0];
    if (!exponential && coefficient.numerator.isZero()) {
        if (ring.top!=1) return {std::nullopt,RischFailure::UnsupportedExtension};
        std::vector<RationalFunction> base;
        for (const auto& c:C) {
            const auto value=towerBaseFunction(c,ring.field.variables()[0]);
            if (!value) return {std::nullopt,RischFailure::UnsupportedExtension};
            base.push_back(*value);
        }
        const auto beta=towerBaseFunction(dt->empty()?ring.zeroValue():(*dt)[0],ring.field.variables()[0]);
        if (!beta) return {std::nullopt,RischFailure::UnsupportedExtension};
        const auto reduced=reducePrimitivePolynomial(DifferentialPolynomial{base},*beta,ring.options);
        if (!reduced) return {std::nullopt,reduced.failure};
        const auto lower=limitedIntegrateRationalFunction(reduced.value->lowerFieldRemainder,*beta,ring.options);
        if (!lower) return {std::nullopt,lower.failure};
        TowerP result;
        for (const auto& c:reduced.value->polynomialPart.coefficients()) result.push_back(towerFromBaseFunction(c,ring.field));
        if (result.size()<2) result.resize(2,ring.zeroValue());
        result[0]=ring.field.add(result[0],towerFromBaseFunction(lower.value->rationalPart,ring.field));
        result[1]=ring.field.add(result[1],ring.field.constant(lower.value->constantMultiple));
        TowerPolynomialRing::trim(result);
        if (result.size()>bound+1) return {std::nullopt,RischFailure::CertificateFailed};
        return {std::move(result),ring.failure()};
    }
    // 原始拡大の段階では，同次解が次数間の自由定数を結び付ける。
    // 一意性を証明できる場合だけ三角系として解く。
    if (!exponential) {
        const auto base=towerBaseFunction(coefficient,ring.field.variables()[0]);
        if (!base || ring.top!=1) return {std::nullopt,RischFailure::UnsupportedExtension};
        const auto h=hermiteReduceRationalFunction(*base,ring.options);
        if (!h) return {std::nullopt,h.failure};
        if (h.value->rationalPart.numerator.isZero()) return {std::nullopt,RischFailure::UnsupportedExtension};
    }
    if (C.size()>bound+1) return {std::nullopt,RischFailure::NoRationalSolution};
    TowerP result(C.size(),ring.zeroValue());
    for (std::size_t k=C.size();k-- >0;) {
        auto a=coefficient,right=C[k];
        if (exponential) a=ring.field.add(a,ring.field.multiply(ring.field.constant(Rational{BigInt::fromUnsigned(k)}),(*dt)[1]));
        else if (k+1<result.size() && !dt->empty())
            right=ring.field.subtract(right,ring.field.multiply(ring.field.constant(Rational{BigInt::fromUnsigned(k+1)}),ring.field.multiply((*dt)[0],result[k+1])));
        const auto solved=ring.field.solve(a,right,ring.top);
        if (!solved) return {std::nullopt,solved.failure};
        result[k]=solved.value->solution;
    }
    TowerPolynomialRing::trim(result);
    return {std::move(result),ring.failure()};
}

} // namespace

RationalTowerField::RationalTowerField(std::vector<expression::Symbol> variables, RischOptions options)
    : variables_(std::move(variables)), options_(options) {
    if (variables_.empty() || variables_.size() > options.maximumTowerDepth + 1) {
        failure_ = RischFailure::TowerDepthLimit;
        return;
    }
    for (std::size_t i = 0; i < variables_.size(); ++i)
        if (!variables_[i].valid()
            || std::find(variables_.begin(), variables_.begin() + static_cast<std::ptrdiff_t>(i), variables_[i])
                != variables_.begin() + static_cast<std::ptrdiff_t>(i))
            failure_ = RischFailure::InvalidRationalFunction;
    derivatives_.resize(variables_.size(), constant(zero()));
    derivatives_[0] = constant(one());
    monomialCertificates_.resize(variables_.size()+1,0);
    monomialCertificates_[1] = 1;
}

TowerRationalFunction RationalTowerField::constant(const Rational& value) const {
    return {sparseConstant(value), sparseConstant(one())};
}

TowerRationalFunction RationalTowerField::variable(std::size_t index) const {
    if (index >= variables_.size()) return constant(zero());
    std::vector<std::size_t> exponents(variables_.size());
    exponents[index] = 1;
    return {sparseMonomial(variables_, exponents), sparseConstant(one())};
}

RischFailure RationalTowerField::failure() const noexcept { return failure_; }
std::span<const expression::Symbol> RationalTowerField::variables() const noexcept { return variables_; }

bool RationalTowerField::check(const Polynomial& value) {
    if (failure_ != RischFailure::None) return false;
    if (++operations_ > options_.maximumDifferentialOperations)
        failure_ = RischFailure::DifferentialOperationLimit;
    else if (value.totalDegree() > options_.maximumHermiteDegree)
        failure_ = RischFailure::DegreeLimit;
    else if (value.termCount() > options_.maximumBivariateCoefficients)
        failure_ = RischFailure::CoefficientCountLimit;
    for (const auto& term : value.terms()) {
        if (!rationalWithinBudget(term.coefficient, options_))
            failure_ = RischFailure::IntermediateBitLimit;
        for (const auto& factor : term.monomial.factors())
            if (std::find(variables_.begin(), variables_.end(), factor.variable) == variables_.end())
                failure_ = RischFailure::InvalidRationalFunction;
    }
    return failure_ == RischFailure::None;
}

RationalTowerField::Polynomial RationalTowerField::product(const Polynomial& lhs, const Polynomial& rhs) {
    if (!check(lhs) || !check(rhs)) return {};
    const auto result = multiplyPolynomials(lhs, rhs,
        PolynomialConversionOptions{options_.maximumHermiteDegree, options_.maximumBivariateCoefficients});
    if (!result) {
        failure_ = RischFailure::CoefficientCountLimit;
        return {};
    }
    (void)check(*result);
    return *result;
}

std::optional<RationalTowerField::Polynomial> RationalTowerField::quotient(
    const Polynomial& lhs, const Polynomial& rhs) {
    if (rhs.isZero() || !check(lhs) || !check(rhs)) return std::nullopt;
    const PolynomialRing ring{variables_, MonomialOrder::GrLex};
    const auto divisor = rhs.leadingTerm(ring);
    Polynomial remainder = lhs, result;
    std::size_t steps = 0;
    while (!remainder.isZero()) {
        if (++steps > options_.maximumDifferentialOperations) {
            failure_ = RischFailure::DifferentialOperationLimit;
            return std::nullopt;
        }
        const auto leading = remainder.leadingTerm(ring);
        const auto monomial = divideMonomials(leading->monomial, divisor->monomial);
        if (!monomial) return std::nullopt;
        const PolynomialTerm term{*monomial, leading->coefficient / divisor->coefficient};
        result = addPolynomials(result, Polynomial{{term}});
        remainder = subtractPolynomials(remainder, multiplyPolynomialByTerm(rhs, term));
        if (!check(remainder) || !check(result)) return std::nullopt;
    }
    return result;
}

void RationalTowerField::rememberDenominator(const Polynomial& value) {
    if (value.isZero() || value.totalDegree() == 0 || denominatorFactors_.size() >= 64) return;
    const PolynomialRing ring{variables_, MonomialOrder::GrLex};
    const auto monic = monicPolynomial(value, ring);
    if (std::none_of(denominatorFactors_.begin(), denominatorFactors_.end(), [&](const auto& existing) {
            return std::ranges::equal(existing.terms(), monic.terms()); }))
        denominatorFactors_.push_back(monic);
}

TowerRationalFunction RationalTowerField::normalize(TowerRationalFunction value) {
    if (!check(value.numerator) || !check(value.denominator)) return constant(zero());
    if (value.denominator.isZero()) {
        failure_ = RischFailure::ZeroDenominator;
        return constant(zero());
    }
    if (value.numerator.isZero()) return constant(zero());
    // 厳密な除算でだけ因子を相殺し，多変数の最大公約数について仮定しない。
    for (const auto& factor : denominatorFactors_)
        while (factor.totalDegree() <= value.numerator.totalDegree()
            && factor.totalDegree() <= value.denominator.totalDegree()) {
            auto denominator = quotient(value.denominator, factor);
            if (!denominator) break;
            auto numerator = quotient(value.numerator, factor);
            if (!numerator) break;
            value = {*numerator, *denominator};
        }
    if (auto divided = quotient(value.numerator, value.denominator))
        value = {*divided, sparseConstant(one())};
    if (value.denominator.totalDegree()) {
        const auto base=towerBaseFunction(value,variables_[0]);
        if (base) {
            const auto reduced=canonicalizeRationalFunction(*base);
            const auto convert=[&](const RationalPolynomial& p) {
                std::vector<PolynomialTerm> terms;
                for(std::size_t i=0;i<=p.degree();++i) if(!p.coefficient(i).isZero())
                    terms.push_back({Monomial{{{variables_[0],i}}},p.coefficient(i)});
                return Polynomial{std::move(terms)};
            };
            value={convert(reduced.numerator),convert(reduced.denominator)};
        } else if (!normalizingLowerCoefficients_ && variables_.size()>=2) {
            bool lower=true;
            for(std::size_t i=2;i<variables_.size();++i)
                lower=lower && !value.numerator.degree(variables_[i]) && !value.denominator.degree(variables_[i]);
            if(lower && (!value.numerator.degree(variables_[1]) || !value.denominator.degree(variables_[1]))) {
                const auto content=[&](const Polynomial& p) {
                    std::vector<std::vector<Rational>> coefficients(p.degree(variables_[1])+1,
                        std::vector<Rational>(p.degree(variables_[0])+1,zero()));
                    for(const auto& term:p.terms())
                        coefficients[term.monomial.exponentOf(variables_[1])][term.monomial.exponentOf(variables_[0])]+=term.coefficient;
                    RationalPolynomial result;
                    for(auto& c:coefficients) {
                        const RationalPolynomial coefficient{std::move(c)};
                        if(coefficient.isZero())continue;
                        result=gcdRationalPolynomialsMonic(result,coefficient);
                        if(!result.degree())break;
                    }
                    return result;
                };
                const auto common=gcdRationalPolynomialsMonic(content(value.numerator),content(value.denominator));
                if(common.degree()) {
                    std::vector<PolynomialTerm> terms;
                    for(std::size_t i=0;i<=common.degree();++i)if(!common.coefficient(i).isZero())
                        terms.push_back({Monomial{{{variables_[0],i}}},common.coefficient(i)});
                    const Polynomial factor{terms};
                    const auto n=quotient(value.numerator,factor),d=quotient(value.denominator,factor);
                    if(n && d)value={*n,*d};
                    else {failure_=RischFailure::CertificateFailed;return constant(zero());}
                }
            } else if(lower && value.numerator.degree(variables_[1])*value.denominator.degree(variables_[0])
                + value.denominator.degree(variables_[1])*value.numerator.degree(variables_[0])
                    <= options_.maximumHermiteDegree/4) {
                // Q(x)[t1]のEuclid法で，実際の下位係数の最大公約数を保証する。
                // 同じ段階への再入では厳密なヒントを使い，
                // Q(x)の係数演算は引き続きQ[x]の最大公約数で簡約する。
                // 厳密演算には大きな候補終結式は不要なので，商を保って入力の因子を相殺する。
                // RDEの極解析では必要な場所で明示的に正規化する。
                normalizingLowerCoefficients_=true;
                TowerPolynomialRing ring{*this,options_,1};
                const auto [a,b]=ring.fraction(value);
                const auto reduced=ring.ratio(a,b);
                normalizingLowerCoefficients_=false;
                if(ring.failure()!=RischFailure::None) {failure_=ring.failure();return constant(zero());}
                value=reduced;
            }
        }
    }
    const PolynomialRing ring{variables_, MonomialOrder::GrLex};
    const Rational scale = one() / value.denominator.leadingTerm(ring)->coefficient;
    const PolynomialTerm constantTerm{Monomial{}, scale};
    value.numerator = multiplyPolynomialByTerm(value.numerator, constantTerm);
    value.denominator = multiplyPolynomialByTerm(value.denominator, constantTerm);
    (void)check(value.numerator); (void)check(value.denominator);
    return value;
}

TowerRationalFunction RationalTowerField::add(const TowerRationalFunction& lhs,
                                             const TowerRationalFunction& rhs) {
    if (lhs.numerator.isZero()) return normalize(rhs);
    if (rhs.numerator.isZero()) return normalize(lhs);
    if (auto scale = quotient(lhs.denominator, rhs.denominator))
        return normalize({addPolynomials(lhs.numerator, product(rhs.numerator, *scale)), lhs.denominator});
    if (auto scale = quotient(rhs.denominator, lhs.denominator))
        return normalize({addPolynomials(product(lhs.numerator, *scale), rhs.numerator), rhs.denominator});
    return normalize({addPolynomials(product(lhs.numerator, rhs.denominator),
                                     product(rhs.numerator, lhs.denominator)),
                      product(lhs.denominator, rhs.denominator)});
}

TowerRationalFunction RationalTowerField::subtract(const TowerRationalFunction& lhs,
                                                  const TowerRationalFunction& rhs) {
    return add(lhs, {negatePolynomial(rhs.numerator), rhs.denominator});
}
TowerRationalFunction RationalTowerField::multiply(const TowerRationalFunction& lhs,
                                                  const TowerRationalFunction& rhs) {
    return normalize({product(lhs.numerator, rhs.numerator), product(lhs.denominator, rhs.denominator)});
}
TowerRationalFunction RationalTowerField::divide(const TowerRationalFunction& lhs,
                                                const TowerRationalFunction& rhs) {
    rememberDenominator(rhs.numerator);
    return normalize({product(lhs.numerator, rhs.denominator), product(lhs.denominator, rhs.numerator)});
}
TowerRationalFunction RationalTowerField::power(TowerRationalFunction value, std::int64_t exponent) {
    if (exponent > static_cast<std::int64_t>(options_.maximumHermiteDegree)
        || exponent < -static_cast<std::int64_t>(options_.maximumHermiteDegree)) {
        failure_ = RischFailure::DegreeLimit;
        return constant(zero());
    }
    if (exponent < 0) { std::swap(value.numerator, value.denominator); exponent = -exponent; }
    auto result = constant(one());
    while (exponent && failure_ == RischFailure::None) {
        if (exponent & 1) result = multiply(result, value);
        exponent >>= 1;
        if (exponent) value = multiply(value, value);
    }
    return normalize(result);
}

RationalTowerField::Polynomial RationalTowerField::partial(const Polynomial& value, std::size_t index) const {
    std::vector<PolynomialTerm> terms;
    for (const auto& term : value.terms()) {
        const auto exponent = term.monomial.exponentOf(variables_[index]);
        if (!exponent) continue;
        std::vector<MonomialFactor> factors(term.monomial.factors().begin(), term.monomial.factors().end());
        for (auto& factor : factors) if (factor.variable == variables_[index]) --factor.exponent;
        terms.push_back({Monomial{std::move(factors)}, term.coefficient * Rational{BigInt::fromUnsigned(exponent)}});
    }
    return Polynomial{std::move(terms)};
}

void RationalTowerField::setDerivative(std::size_t index, TowerRationalFunction value) {
    if (index >= derivatives_.size()) { failure_ = RischFailure::InvalidRationalFunction; return; }
    for(std::size_t i=index+1;i<variables_.size();++i)
        if(value.numerator.degree(variables_[i]) || value.denominator.degree(variables_[i]))
            failure_=RischFailure::UnsupportedExtension;
    if(value.numerator.degree(variables_[index])>1 || value.denominator.degree(variables_[index]))
        failure_=RischFailure::UnsupportedExtension;
    if(index==0 && !equivalent(value,constant(one()))) failure_=RischFailure::UnsupportedExtension;
    if(failure_!=RischFailure::None)return;
    rememberDenominator(value.denominator);
    derivatives_[index] = normalize(std::move(value));
    for (std::size_t i=index+1;i<monomialCertificates_.size();++i) monomialCertificates_[i]=0;
}
TowerRationalFunction RationalTowerField::derivative(const TowerRationalFunction& value) {
    auto numerator = constant(zero()), denominator = constant(zero());
    for (std::size_t i = 0; i < variables_.size(); ++i) {
        numerator = add(numerator, multiply({partial(value.numerator, i), sparseConstant(one())}, derivatives_[i]));
        denominator = add(denominator, multiply({partial(value.denominator, i), sparseConstant(one())}, derivatives_[i]));
    }
    const TowerRationalFunction n{value.numerator, sparseConstant(one())}, d{value.denominator, sparseConstant(one())};
    return divide(subtract(multiply(numerator, d), multiply(n, denominator)), multiply(d, d));
}
bool RationalTowerField::equivalent(const TowerRationalFunction& lhs, const TowerRationalFunction& rhs) {
    if (lhs.denominator.isZero() || rhs.denominator.isZero()) return false;
    const auto difference = subtractPolynomials(product(lhs.numerator, rhs.denominator),
                                                product(rhs.numerator, lhs.denominator));
    return check(difference) && difference.isZero();
}

RischStageResult<TowerHermiteReduction> RationalTowerField::hermiteReduce(
    const TowerRationalFunction& original, std::size_t activeVariables) {
    if (!activeVariables || activeVariables > variables_.size())
        return {std::nullopt,RischFailure::UnsupportedExtension};
    TowerPolynomialRing ring{*this,options_,activeVariables-1};
    using P=TowerPolynomialRing::P;
    const auto input=normalize(original);
    // Hermiteの恒等式では分子との互いに素な条件は不要である。Yunの簡約前に，
    // 多段の体で高価な分子と分母の最大公約数を計算しない。
    auto [a,b]=ring.fraction(input,false);
    auto [polynomial,remainder]=ring.divide(a,b);
    TowerHermiteReduction result{constant(zero()),ring.pack(polynomial),{},0,false};
    auto repeated=ring.gcd(b,ring.partial(b));
    auto current=ring.exactDivide(b,repeated);
    const auto process = [&](auto&& self,P numerator,const P& factor,std::size_t power) -> void {
        if (ring.failure()!=RischFailure::None || factor.size()<=1) return;
        const auto df=ring.derivative(factor), common=ring.gcd(factor,df);
        // 通常因子と微分特殊因子が混在する平方因子を持たない因子群を，簡約前に分離する。
        if (common.size()>1 && common.size()<factor.size()) {
            const auto normal=ring.exactDivide(factor,common);
            const auto left=ring.power(common,power),right=ring.power(normal,power);
            const auto invLeft=ring.inverseModulo(right,left), invRight=ring.inverseModulo(left,right);
            if (!invLeft || !invRight) { ring.error=RischFailure::CertificateFailed; return; }
            self(self,ring.divide(ring.multiply(numerator,*invLeft),left).second,common,power);
            self(self,ring.divide(ring.multiply(numerator,*invRight),right).second,normal,power);
            return;
        }
        if (common.size()>1) {
            result.remainder=add(result.remainder,ring.ratio(numerator,ring.power(factor,power)));
            return;
        }
        const auto inverse=ring.inverseModulo(df,factor);
        if (!inverse) { ring.error=RischFailure::NonNormalDifferentialFactor; return; }
        for (std::size_t k=power;k>1 && ring.failure()==RischFailure::None;--k) {
            // (Df)^-1を掛ける前にfを法として簡約する。fを法として相殺される大きな下位体の分母を導入
            // しない。
            auto primitive=ring.divide(ring.multiply(ring.divide(numerator,factor).second,*inverse),factor).second;
            primitive=ring.scale(primitive,constant(-one()/Rational{BigInt::fromUnsigned(k-1)}));
            result.rationalPart=add(result.rationalPart,ring.ratio(primitive,ring.power(factor,k-1)));
            numerator=ring.exactDivide(ring.add(ring.subtract(numerator,ring.multiply(factor,ring.derivative(primitive))),
                ring.scale(ring.multiply(primitive,df),constant(Rational{BigInt::fromUnsigned(k-1)}))),factor);
            ++result.normalPowerSteps;
        }
        // Qに値を持つ微分留数はc log(f)を生成する。代数定数や変動する留数を含む他の留数は，
        // 明示的に残す。
        const auto residue=ring.divide(ring.multiply(ring.divide(numerator,factor).second,*inverse),factor).second;
        if (residue.size()==1) {
            const auto candidate=towerBaseFunction(residue[0],variables_[0]);
            const auto c=candidate ? constantValue(*candidate) : std::nullopt;
            if (c && !c->isZero()) {
                auto excess=ring.divide(ring.subtract(numerator,ring.scale(df,constant(*c))),factor);
                if (excess.second.empty()) {
                    result.logarithmicPart.push_back({*c,ring.pack(factor)});
                    result.remainder=add(result.remainder,ring.pack(excess.first));
                    return;
                }
            }
        }
        result.remainder=add(result.remainder,ring.ratio(numerator,factor));
    };
    for (std::size_t multiplicity=1;current.size()>1 && multiplicity<=b.size() && ring.charge();++multiplicity) {
        const auto common=ring.gcd(current,repeated), factor=ring.exactDivide(current,common);
        if (factor.size()>1) {
            const auto denominator=ring.power(factor,multiplicity),other=ring.exactDivide(b,denominator);
            const auto inverse=ring.inverseModulo(other,denominator);
            if (!inverse) { ring.error=RischFailure::CertificateFailed; break; }
            process(process,ring.divide(ring.multiply(remainder,*inverse),denominator).second,factor,multiplicity);
        }
        repeated=ring.exactDivide(repeated,common); current=common;
    }
    if (ring.failure()!=RischFailure::None) return {std::nullopt,ring.failure()};
    result.exactVerified=verifyHermiteReduction(input,result);
    if (!result.exactVerified) return {std::nullopt,failure_==RischFailure::None ? RischFailure::CertificateFailed : failure_};
    return {std::move(result),RischFailure::None};
}

bool RationalTowerField::verifyHermiteReduction(
    const TowerRationalFunction& input,const TowerHermiteReduction& result) {
    auto reconstructed=add(derivative(result.rationalPart),result.remainder);
    for (const auto& term:result.logarithmicPart)
        reconstructed=add(reconstructed,multiply(constant(term.coefficient),divide(derivative(term.argument),term.argument)));
    return equivalent(input,reconstructed);
}

RischStageResult<TowerNormalDenominatorBound> RationalTowerField::boundNormalDenominator(
    const TowerRationalFunction& coefficient,const TowerRationalFunction& rhs,std::size_t activeVariables) {
    if (!activeVariables || activeVariables>variables_.size()) return {std::nullopt,RischFailure::UnsupportedExtension};
    TowerPolynomialRing ring{*this,options_,activeVariables-1};
    const auto a=ring.asPolynomial(coefficient);
    if (!a) return {std::nullopt,RischFailure::UnsupportedExtension};
    // 未約分の分母からも，保守的な極の上限は得られる。
    auto [n,b]=ring.fraction(rhs,false);
    const auto repeated=ring.gcd(b,ring.partial(b)), squareFree=ring.exactDivide(b,repeated);
    if (ring.gcd(squareFree,ring.derivative(squareFree)).size()>1)
        return {std::nullopt,RischFailure::NonNormalDifferentialFactor};
    // 通常因子pではaに極がなく，Dが極の次数を一つ上げる。
    // したがってord_p(y)>=-(ord_p(rhsの分母)-1)となる。
    TowerNormalDenominatorBound result{ring.pack(repeated),std::nullopt,false};
    const auto dt=ring.asPolynomial(derivative(variable(activeVariables-1)));
    if (dt && dt->size()<=2 && a->size()>1) {
        const auto valueCoefficient=ring.subtract(ring.multiply(*a,repeated),ring.derivative(repeated));
        const auto right=ring.divide(ring.multiply(n,ring.multiply(repeated,repeated)),b);
        if (right.second.empty() && valueCoefficient.size()>repeated.size())
            result.upperDegreeBound=right.first.size()>=valueCoefficient.size()
                ? right.first.size()-valueCoefficient.size() : 0;
    }
    if (ring.failure()!=RischFailure::None) return {std::nullopt,ring.failure()};
    result.exactVerified=true;
    return {std::move(result),RischFailure::None};
}

bool RationalTowerField::excludesLogarithmicDerivative(
    const TowerRationalFunction& value,std::size_t activeVariables) {
    const auto base=towerBaseFunction(value,variables_[0]);
    if (!base) return false;
    const auto reduced=hermiteReduceRationalFunction(*base,options_);
    if (!reduced) { if(isRischResourceLimit(reduced.failure)) failure_=reduced.failure; return false; }
    // 有理函数の対数導函数は単純極しか持たず，無限遠で消える。Hermite簡約の有理部分で，
    // それ以外を検出する。
    if (reduced.value->rationalPart.numerator.isZero()) return false;
    std::vector<TowerRationalFunction> columns;
    for (std::size_t i=1;i<activeVariables;++i) {
        TowerPolynomialRing ring{*this,options_,i};
        const auto dt=ring.asPolynomial(derivatives_[i]);
        if (!dt) return false;
        if (dt->size()<=1) continue;
        if (dt->size()!=2 || !(*dt)[0].numerator.isZero()) return false;
        const auto beta=towerBaseFunction((*dt)[1],variables_[0]);
        if (!beta) return false;
        const auto h=hermiteReduceRationalFunction(*beta,options_);
        if (!h) { if(isRischResourceLimit(h.failure)) failure_=h.failure; return false; }
        columns.push_back(towerFromBaseFunction(h.value->rationalPart,*this));
    }
    const auto span=solveConstantSpan(columns,towerFromBaseFunction(reduced.value->rationalPart,*this));
    if (span.failure==RischFailure::NoRationalSolution) return true;
    if (isRischResourceLimit(span.failure)) failure_=span.failure;
    return false;
}

RischStageResult<std::optional<std::int64_t>> RationalTowerField::exponentialResonance(
    const TowerRationalFunction& target,const TowerRationalFunction& beta,std::size_t activeVariables) {
    const auto f=towerBaseFunction(target,variables_[0]),b=towerBaseFunction(beta,variables_[0]);
    if (!f || !b) return {std::nullopt,RischFailure::UnsupportedExtension};
    std::vector<TowerRationalFunction> columns;
    for (std::size_t i=1;i<=activeVariables;++i) {
        std::optional<RationalFunction> candidate;
        if (i==activeVariables) candidate=b;
        else {
            TowerPolynomialRing ring{*this,options_,i};
            const auto dt=ring.asPolynomial(derivatives_[i]);
            if (!dt) return {std::nullopt,RischFailure::UnsupportedExtension};
            if (dt->size()<=1) continue;
            if (dt->size()!=2 || !(*dt)[0].numerator.isZero()) return {std::nullopt,RischFailure::UnsupportedExtension};
            candidate=towerBaseFunction((*dt)[1],variables_[0]);
        }
        if (!candidate) return {std::nullopt,RischFailure::UnsupportedExtension};
        const auto h=hermiteReduceRationalFunction(*candidate,options_);
        if (!h) return {std::nullopt,h.failure};
        columns.push_back(towerFromBaseFunction(h.value->rationalPart,*this));
    }
    const auto h=hermiteReduceRationalFunction(*f,options_);
    if (!h) return {std::nullopt,h.failure};
    const auto span=solveConstantSpan(columns,towerFromBaseFunction(h.value->rationalPart,*this));
    if (!span) {
        if (span.failure==RischFailure::NoRationalSolution)
            return {std::optional<std::int64_t>{},RischFailure::None};
        return {std::nullopt,span.failure};
    }
    const auto& m=span.value->back();
    if (!m.isInteger()) return {std::optional<std::int64_t>{},RischFailure::None};
    const auto text=m.numerator().toString();
    std::int64_t result=0;
    const auto parsed=std::from_chars(text.data(),text.data()+text.size(),result);
    if (parsed.ec!=std::errc{} || parsed.ptr!=text.data()+text.size()
        || result>static_cast<std::int64_t>(options_.maximumRdeDegree)
        || result < -static_cast<std::int64_t>(options_.maximumRdeDegree))
        return {std::nullopt,RischFailure::DegreeLimit};
    // 留数部分により，この整数も除外される場合がある。含めることは保守的な上限だが，
    // 可能性のある整数を一つでも省くと不健全となる。
    return {std::optional<std::int64_t>{result},RischFailure::None};
}

bool RationalTowerField::hasCertifiedMonomials(std::size_t activeVariables) {
    if (!activeVariables || activeVariables>variables_.size() || failure_!=RischFailure::None) return false;
    if (monomialCertificates_[activeVariables]) return monomialCertificates_[activeVariables]>0;
    const auto top=activeVariables-1;
    if (!hasCertifiedMonomials(top)) { monomialCertificates_[activeVariables]=-1; return false; }
    TowerPolynomialRing ring{*this,options_,top};
    const auto dt=ring.asPolynomial(derivatives_[top]);
    bool certified=false;
    if (dt && dt->size()<=1) {
        const auto beta=dt->empty()?constant(zero()):(*dt)[0];
        const auto integral=solve(constant(zero()),beta,top);
        certified=integral.failure==RischFailure::NoRationalSolution;
        if (isRischResourceLimit(integral.failure)) failure_=integral.failure;
    } else if (dt && dt->size()==2 && (*dt)[0].numerator.isZero()) {
        certified=excludesLogarithmicDerivative((*dt)[1],top);
    }
    monomialCertificates_[activeVariables]=certified?1:-1;
    return certified && failure_==RischFailure::None;
}

RischStageResult<TowerRdeBounds> RationalTowerField::boundRde(
    const TowerRationalFunction& coefficient,const TowerRationalFunction& rhs,std::size_t activeVariables) {
    if (activeVariables<2 || activeVariables>variables_.size()) return {std::nullopt,RischFailure::UnsupportedExtension};
    if (!hasCertifiedMonomials(activeVariables))
        return {std::nullopt,failure_==RischFailure::None ? RischFailure::UnsupportedExtension : failure_};
    TowerPolynomialRing ring{*this,options_,activeVariables-1};
    const auto dt=ring.asPolynomial(derivatives_[activeVariables-1]);
    if (!dt || dt->size()>2) return {std::nullopt,RischFailure::UnsupportedExtension};
    const bool exponential=dt->size()==2 && (*dt)[0].numerator.isZero();
    auto [an,ad]=ring.fraction(coefficient);
    const auto wn=towerWeakNormalizer(ring,an,ad);
    if (!wn) return {std::nullopt,wn.failure};
    const auto weakCoefficient=subtract(coefficient,divide(derivative(*wn.value),*wn.value));
    const auto weakRhs=multiply(*wn.value,rhs);
    auto [a,d]=ring.fraction(weakCoefficient);
    auto [c,e]=ring.fraction(weakRhs,false);
    (void)a; (void)c;
    const auto [dn,ds]=splitTowerDenominator(ring,d);
    const auto [en,es]=splitTowerDenominator(ring,e);
    if (ring.failure()!=RischFailure::None) return {std::nullopt,ring.failure()};
    if (!exponential && (ds.size()>1 || es.size()>1)) return {std::nullopt,RischFailure::UnsupportedExtension};
    const auto shared=ring.gcd(dn,en);
    const auto normal=ring.exactDivide(ring.gcd(en,ring.partial(en)),ring.gcd(shared,ring.partial(shared)));
    auto denominator=ring.pack(normal);
    const auto normalDenominator=denominator;
    auto specialDenominator=constant(one());
    const auto f=subtract(weakCoefficient,divide(derivative(denominator),denominator));
    const auto g=multiply(denominator,weakRhs);
    auto [B,A]=ring.fraction(f);
    auto C=multiply(ring.pack(A),g);
    // 証明済みの通常因子の上限を適用した後，Cは全通常因子で正則でなければならない。
    const auto [cn,cd]=ring.fraction(C);
    (void)cn;
    const auto [cNormal,cSpecial]=splitTowerDenominator(ring,cd);
    if (ring.failure()!=RischFailure::None) return {std::nullopt,ring.failure()};
    if (cNormal.size()>1) return {std::nullopt,RischFailure::NoRationalSolution};
    const auto order=[](const TowerP& p) {
        if (p.empty()) return std::numeric_limits<std::size_t>::max()/4;
        std::size_t n=0; while(n<p.size() && p[n].numerator.isZero()) ++n; return n;
    };
    if (exponential) {
        // 保証済みの超指数拡大では，モニックな微分特殊因子はtだけである。
        if (order(cSpecial)+1!=cSpecial.size()) return {std::nullopt,RischFailure::UnsupportedExtension};
        const auto common=std::min(order(A),order(B));
        if (common) {
            const auto factor=power(variable(activeVariables-1),static_cast<std::int64_t>(common));
            A.erase(A.begin(),A.begin()+static_cast<std::ptrdiff_t>(common));
            if (!B.empty()) B.erase(B.begin(),B.begin()+static_cast<std::ptrdiff_t>(common));
            C=divide(C,factor);
        }
        const auto [n,dC]=ring.fraction(C);
        auto lower=static_cast<std::int64_t>(order(n))-static_cast<std::int64_t>(order(dC))
            -static_cast<std::int64_t>(std::min(order(A),order(B)));
        lower=std::min<std::int64_t>(0,lower);
        if (order(A)==0 && !B.empty() && order(B)==0) {
            const auto resonance=exponentialResonance(divide(multiply(constant(-one()),B[0]),A[0]),(*dt)[1],activeVariables-1);
            if (!resonance) return {std::nullopt,resonance.failure};
            if (*resonance.value) lower=std::min(lower,**resonance.value);
        }
        if (-lower>static_cast<std::int64_t>(options_.maximumRdeDegree)) return {std::nullopt,RischFailure::DegreeLimit};
        const auto special=power(variable(activeVariables-1),-lower);
        specialDenominator=special;
        denominator=multiply(denominator,special);
        B=ring.subtract(B,ring.scale(A,multiply(constant(Rational{BigInt{-lower}}),(*dt)[1])));
        C=multiply(C,special);
    }
    auto polynomialC=ring.asPolynomial(C);
    if (!polynomialC) return {std::nullopt,ring.failure()==RischFailure::None ? RischFailure::UnsupportedExtension : ring.failure()};
    const auto dc=polynomialC->empty()?std::size_t{0}:polynomialC->size()-1;
    std::optional<std::size_t> degree;
    if (B.size()>A.size()) degree=dc+1>=B.size()?dc+1-B.size():0;
    else if (exponential) {
        degree=dc+1>=A.size()?dc+1-A.size():0;
        if (!B.empty() && B.size()==A.size()) {
            const auto resonance=exponentialResonance(divide(multiply(constant(-one()),B.back()),A.back()),(*dt)[1],activeVariables-1);
            if (!resonance) return {std::nullopt,resonance.failure};
            if (*resonance.value && **resonance.value>0) degree=std::max(*degree,static_cast<std::size_t>(**resonance.value));
        }
    } else if (!B.empty() && B.size()==A.size()
        && excludesLogarithmicDerivative(divide(B.back(),A.back()),activeVariables-1)) {
        degree=dc+1>=A.size()?dc+1-A.size():0;
    } else if (B.empty() && A.size()==1 && activeVariables==2) degree=dc+1;
    if (degree && *degree>options_.maximumRdeDegree) return {std::nullopt,RischFailure::DegreeLimit};
    TowerRdeBounds result{*wn.value,denominator,ring.pack(A),ring.pack(B),ring.pack(*polynomialC),degree,true,false};
    result.normalDenominator=normalDenominator;
    result.specialDenominator=specialDenominator;
    const auto total=multiply(result.weakNormalizer,result.denominator);
    result.exactVerified=equivalent(result.valueCoefficient,multiply(result.derivativeCoefficient,
        subtract(coefficient,divide(derivative(total),total))))
        && equivalent(result.rightHandSide,multiply(result.derivativeCoefficient,multiply(total,rhs)));
    if (ring.failure()!=RischFailure::None) return {std::nullopt,ring.failure()};
    if (!result.exactVerified) return {std::nullopt,RischFailure::CertificateFailed};
    return {std::move(result),RischFailure::None};
}

RischStageResult<bool> RationalTowerField::hasNonConstantResidue(
    const TowerRationalFunction& input,std::size_t activeVariables) {
    if (activeVariables<2 || !hasCertifiedMonomials(activeVariables))
        return {std::nullopt,failure_==RischFailure::None ? RischFailure::UnsupportedExtension : failure_};
    TowerPolynomialRing ring{*this,options_,activeVariables-1};
    const auto [n,d]=ring.fraction(input);
    const auto [normal,special]=splitTowerDenominator(ring,d);
    (void)special;
    if (ring.failure()!=RischFailure::None) return {std::nullopt,ring.failure()};
    if (normal.size()<=1) return {false,ring.failure()};
    const auto repeated=ring.gcd(normal,ring.partial(normal));
    if (ring.failure()!=RischFailure::None) return {std::nullopt,ring.failure()};
    if (repeated.size()>1)
        return {std::nullopt,RischFailure::UnsupportedExtension};
    const auto other=ring.exactDivide(d,normal);
    const auto inverseOther=ring.inverseModulo(other,normal);
    const auto inverseD=ring.inverseModulo(ring.derivative(normal),normal);
    const auto inversePartial=ring.inverseModulo(ring.partial(normal),normal);
    if (!inverseOther || !inverseD || !inversePartial)
        return {std::nullopt,ring.failure()==RischFailure::None ? RischFailure::CertificateFailed : ring.failure()};
    auto residue=ring.divide(ring.multiply(ring.divide(n,normal).second,*inverseOther),normal).second;
    residue=ring.divide(ring.multiply(residue,*inverseD),normal).second;
    const auto dt=ring.asPolynomial(derivatives_[activeVariables-1]);
    if (!dt) return {std::nullopt,RischFailure::UnsupportedExtension};
    // 根の体上のDは，元のK(t)上のDとは異なる。f=0の根は-D_K(f)/partial_t(f)に従って動く。
    // これを省くと，存在しない障害を判定してしまう。
    const auto lowerD=[&](const TowerP& p) {return ring.subtract(ring.derivative(p),ring.multiply(ring.partial(p),*dt));};
    auto rootD=ring.scale(ring.divide(ring.multiply(lowerD(normal),*inversePartial),normal).second,constant(-one()));
    const auto residueD=ring.divide(ring.add(lowerD(residue),ring.multiply(ring.partial(residue),rootD)),normal).second;
    if (ring.failure()!=RischFailure::None) return {std::nullopt,ring.failure()};
    return {!residueD.empty(),RischFailure::None};
}

RischStageResult<TowerRdeSolution> RationalTowerField::solve(
    const TowerRationalFunction& originalCoefficient, const TowerRationalFunction& originalRhs,
    std::size_t activeVariables) {
    const auto coefficient = normalize(originalCoefficient), rhs = normalize(originalRhs);
    if (failure_ != RischFailure::None) return {std::nullopt, failure_};
    if (activeVariables == 0 || activeVariables > variables_.size())
        return {std::nullopt, RischFailure::UnsupportedExtension};
    const auto inLowerField = [&](const Polynomial& value) {
        for (std::size_t i = activeVariables; i < variables_.size(); ++i)
            if (value.degree(variables_[i])) return false;
        return true;
    };
    if (!inLowerField(coefficient.numerator) || !inLowerField(coefficient.denominator)
        || !inLowerField(rhs.numerator) || !inLowerField(rhs.denominator))
        return {std::nullopt, RischFailure::UnsupportedExtension};
    if (rhs.numerator.isZero()) return {TowerRdeSolution{constant(zero()), 0, true,{},{}}, RischFailure::None};

    // 基礎のRDEでは，証明済みのQ(x)の分母と次数の上限を維持する。
    if (activeVariables==1) {
        const auto a=towerBaseFunction(coefficient,variables_[0]),f=towerBaseFunction(rhs,variables_[0]);
        if (!a || !f) return {std::nullopt,RischFailure::UnsupportedExtension};
        const auto solved=solveRationalDifferentialEquation(*a,*f,options_);
        if (!solved) return {std::nullopt,solved.failure};
        auto answer=towerFromBaseFunction(solved.value->solution,*this);
        if (!equivalent(add(derivative(answer),multiply(coefficient,answer)),rhs))
            return {std::nullopt,failure_==RischFailure::None ? RischFailure::CertificateFailed : failure_};
        auto normal=towerFromBaseFunction({solved.value->normalDenominator,onePolynomial()},*this);
        auto wn=towerFromBaseFunction({solved.value->weakNormalizer,onePolynomial()},*this);
        if(failure_!=RischFailure::None)return {std::nullopt,failure_};
        return {TowerRdeSolution{answer,solved.value->linearRank,true,
            std::move(normal),
            solved.value->polynomialDegreeBound,std::move(wn),constant(one())},RischFailure::None};
    }

    const auto certified=boundRde(coefficient,rhs,activeVariables);
    if (!certified && (certified.failure==RischFailure::NoRationalSolution
        || isRischResourceLimit(certified.failure) || certified.failure==RischFailure::CertificateFailed))
        return {std::nullopt,certified.failure};
    if (certified && certified.value->upperDegreeBound) {
        TowerPolynomialRing ring{*this,options_,activeVariables-1};
        const auto A=ring.asPolynomial(certified.value->derivativeCoefficient);
        const auto B=ring.asPolynomial(certified.value->valueCoefficient);
        const auto C=ring.asPolynomial(certified.value->rightHandSide);
        if (!A || !B || !C) return {std::nullopt,ring.failure()==RischFailure::None ? RischFailure::CertificateFailed : ring.failure()};
        const auto solved=solveTowerPolynomialEquation(ring,*A,*B,*C,*certified.value->upperDegreeBound);
        if (solved) {
            const auto denominator=multiply(certified.value->weakNormalizer,certified.value->denominator);
            auto answer=divide(ring.pack(*solved.value),denominator);
            if (!equivalent(add(derivative(answer),multiply(coefficient,answer)),rhs))
                return {std::nullopt,failure_==RischFailure::None ? RischFailure::CertificateFailed : failure_};
            return {TowerRdeSolution{std::move(answer),0,true,certified.value->normalDenominator,
                certified.value->upperDegreeBound,certified.value->weakNormalizer,certified.value->specialDenominator},RischFailure::None};
        }
        if (solved.failure!=RischFailure::UnsupportedExtension) return {std::nullopt,solved.failure};
    }

    // 多項式の最上位係数は，下位体内のRDEとして解く。
    // 高次数のLogやLaurent項に対する総次数4の制約を取り除く。
    {
        TowerPolynomialRing ring{*this,options_,activeVariables-1};
        const auto a=ring.asPolynomial(coefficient), f=ring.asPolynomial(rhs);
        const auto dt=ring.asPolynomial(derivatives_[activeVariables-1]);
        if (a && a->size()<=1 && f && dt && dt->size()<=2 && ring.failure()==RischFailure::None) {
            const auto lowerCoefficient=a->empty() ? constant(zero()) : (*a)[0];
            const bool exponential=dt->size()==2 && (*dt)[0].numerator.isZero();
            if (exponential || dt->size()<=1) {
                std::vector<TowerRationalFunction> coefficients(f->size(),constant(zero()));
                bool complete=true;
                if (activeVariables==2 && !exponential && lowerCoefficient.numerator.isZero()) {
                    std::vector<RationalFunction> base;
                    for (const auto& c:*f) {
                        auto q=towerBaseFunction(c,variables_[0]);
                        if (!q) { complete=false; break; } base.push_back(*q);
                    }
                    const auto beta=towerBaseFunction(dt->empty() ? constant(zero()) : (*dt)[0],variables_[0]);
                    const auto reduced=complete && beta ? reducePrimitivePolynomial(DifferentialPolynomial{base},*beta,options_)
                        : RischStageResult<PrimitivePolynomialReduction>{std::nullopt,RischFailure::UnsupportedExtension};
                    const auto lower=reduced ? solveRationalDifferentialEquation(constantFunction(zero()),reduced.value->lowerFieldRemainder,options_)
                        : RischStageResult<RationalRdeSolution>{std::nullopt,RischFailure::UnsupportedExtension};
                    complete=reduced && lower;
                    if (complete) {
                        coefficients.clear();
                        for (const auto& c:reduced.value->polynomialPart.coefficients()) coefficients.push_back(towerFromBaseFunction(c,*this));
                        if (coefficients.empty()) coefficients.push_back(constant(zero()));
                        coefficients[0]=add(coefficients[0],towerFromBaseFunction(lower.value->solution,*this));
                    }
                } else {
                    for (std::size_t k=f->size();k-- >0;) {
                        const auto index=constant(Rational{BigInt::fromUnsigned(k)});
                        auto c=lowerCoefficient, right=(*f)[k];
                        if (exponential) c=add(c,multiply(index,(*dt)[1]));
                        else if (k+1<coefficients.size() && !dt->empty())
                            right=subtract(right,multiply(constant(Rational{BigInt::fromUnsigned(k+1)}),multiply((*dt)[0],coefficients[k+1])));
                        const auto solved=solve(c,right,activeVariables-1);
                        if (!solved) { complete=false; break; }
                        coefficients[k]=solved.value->solution;
                    }
                }
                if (complete) {
                    auto answer=ring.pack(coefficients);
                    if (equivalent(add(derivative(answer),multiply(coefficient,answer)),rhs))
                        return {TowerRdeSolution{std::move(answer),0,true,{},{}},RischFailure::None};
                }
            }
        }
        if (ring.failure()!=RischFailure::None) return {std::nullopt,ring.failure()};
    }

    std::vector<Polynomial> denominators{sparseConstant(one())};
    const auto insert = [&](const Polynomial& value) {
        if (value.isZero() || !inLowerField(value) || value.totalDegree() > options_.maximumHermiteDegree/2) return;
        if (std::none_of(denominators.begin(), denominators.end(), [&](const auto& existing) {
                return std::ranges::equal(existing.terms(), value.terms()); })) denominators.push_back(value);
    };
    const auto bound=boundNormalDenominator(coefficient,rhs,activeVariables);
    if (bound) insert(bound.value->denominator.numerator);
    if (failure_!=RischFailure::None) return {std::nullopt,failure_};
    // 分母のヒントは，Exprの境界で見えた因子と冪を保つ。
    for (const auto& factor : denominatorFactors_) {
        if (denominators.size() + 1 >= options_.maximumTowerDenominatorCandidates) break;
        insert(factor);
    }
    insert(rhs.denominator);
    if (denominators.size() > options_.maximumTowerDenominatorCandidates)
        denominators.resize(options_.maximumTowerDenominatorCandidates);
    Polynomial derivationDenominator = sparseConstant(one());
    for (std::size_t i = 0; i < activeVariables; ++i)
        derivationDenominator = product(derivationDenominator, derivatives_[i].denominator);
    std::vector<Polynomial> scaledDerivatives;
    for (std::size_t i = 0; i < activeVariables; ++i) {
        const auto divided = quotient(derivationDenominator, derivatives_[i].denominator);
        if (!divided) return {std::nullopt, failure_ == RischFailure::None ? RischFailure::ExactDivisionFailed : failure_};
        scaledDerivatives.push_back(product(*divided, derivatives_[i].numerator));
    }
    const auto delta = [&](const Polynomial& value) {
        Polynomial result;
        for (std::size_t i = 0; i < activeVariables; ++i)
            result = addPolynomials(result, product(partial(value, i), scaledDerivatives[i]));
        (void)check(result);
        return result;
    };
    for (const Polynomial& denominator : denominators) {
        const Polynomial mb = product(rhs.denominator, coefficient.denominator);
        const Polynomial derivativeCoefficient = product(mb, denominator);
        const Polynomial valueCoefficient = subtractPolynomials(
            product(product(product(rhs.denominator, derivationDenominator), coefficient.numerator), denominator),
            product(mb, delta(denominator)));
        const Polynomial right = product(product(product(coefficient.denominator, derivationDenominator), rhs.numerator),
                                         product(denominator, denominator));
        if (failure_ != RischFailure::None) return {std::nullopt, failure_};
        for (const std::size_t degree : {std::size_t{1}, std::size_t{2}, std::size_t{4}}) {
            if (degree > options_.maximumTowerAnsatzDegree) continue;
            std::vector<Polynomial> basis, columns;
            std::vector<std::size_t> exponents(activeVariables);
            const auto enumerate = [&](auto&& self, std::size_t index, std::size_t remaining) -> void {
                if (index == activeVariables) { basis.push_back(sparseMonomial(variables_, exponents)); return; }
                for (std::size_t exponent = 0; exponent <= remaining; ++exponent) {
                    if (bound && bound.value->upperDegreeBound && index+1==activeVariables) {
                        const auto top=variables_[index];
                        const auto limit=static_cast<std::int64_t>(*bound.value->upperDegreeBound)
                            + static_cast<std::int64_t>(denominator.degree(top))
                            - static_cast<std::int64_t>(bound.value->denominator.numerator.degree(top));
                        if (static_cast<std::int64_t>(exponent)>limit) continue;
                    }
                    exponents[index] = exponent;
                    self(self, index + 1, remaining - exponent);
                }
            };
            enumerate(enumerate, 0, degree);
            if(basis.empty())continue;
            for (const Polynomial& monomial : basis) {
                columns.push_back(addPolynomials(product(derivativeCoefficient, delta(monomial)),
                                                 product(valueCoefficient, monomial)));
                if (!check(columns.back())) return {std::nullopt, failure_};
            }
            auto solution = solveSparseColumns(columns, right, variables_, options_);
            if (!solution) {
                if (solution.failure == RischFailure::NoRationalSolution) continue;
                return {std::nullopt, solution.failure};
            }
            Polynomial numerator;
            for (std::size_t i = 0; i < basis.size(); ++i)
                numerator = addPolynomials(numerator, multiplyPolynomialByTerm(basis[i], {Monomial{}, solution.value->coefficients[i]}));
            auto answer = normalize({std::move(numerator), denominator});
            const bool verified = equivalent(add(derivative(answer), multiply(coefficient, answer)), rhs);
            if (!verified) return {std::nullopt, failure_ == RischFailure::None ? RischFailure::CertificateFailed : failure_};
            return {TowerRdeSolution{std::move(answer), solution.value->rank, true,
                bound ? std::optional{bound.value->denominator} : std::nullopt,
                bound ? bound.value->upperDegreeBound : std::nullopt}, RischFailure::None};
        }
    }
    return {std::nullopt, RischFailure::UnsupportedExtension};
}

RischStageResult<std::vector<Rational>> RationalTowerField::solveConstantSpan(
    std::span<const TowerRationalFunction> columns, const TowerRationalFunction& rhs) {
    Polynomial common = rhs.denominator;
    for (const auto& column : columns) {
        if (quotient(common, column.denominator)) continue;
        if (quotient(column.denominator, common)) common = column.denominator;
        else common = product(common, column.denominator);
    }
    std::vector<Polynomial> cleared;
    for (const auto& column : columns) {
        const auto divided = quotient(common, column.denominator);
        if (!divided) return {std::nullopt, failure_ == RischFailure::None ? RischFailure::ExactDivisionFailed : failure_};
        cleared.push_back(product(column.numerator, *divided));
    }
    const auto divided = quotient(common, rhs.denominator);
    if (!divided) return {std::nullopt, failure_ == RischFailure::None ? RischFailure::ExactDivisionFailed : failure_};
    const auto right = product(rhs.numerator, *divided);
    if (failure_ != RischFailure::None) return {std::nullopt, failure_};
    auto solved = solveSparseColumns(cleared, right, variables_, options_);
    if (!solved) return {std::nullopt, solved.failure};
    auto reconstructed = constant(zero());
    for (std::size_t i = 0; i < columns.size(); ++i)
        reconstructed = add(reconstructed, multiply(constant(solved.value->coefficients[i]), columns[i]));
    if (!equivalent(reconstructed, rhs))
        return {std::nullopt, failure_ == RischFailure::None ? RischFailure::CertificateFailed : failure_};
    return {std::move(solved.value->coefficients), RischFailure::None};
}

QuadraticDifferentialField::QuadraticDifferentialField(RationalPolynomial radicand, RischOptions options)
    : radicand_(std::move(radicand)), options_(options) {
    if (radicand_.isZero() || polynomialBudgetFailure(radicand_, options_) != RischFailure::None) return;
    // 平方多項式が定める商は可約であり，二次体ではない。
    auto repeated = gcdRationalPolynomialsMonic(radicand_, differentiateRationalPolynomialExact(radicand_));
    auto quotient = divideRationalPolynomialsExactly(monicRationalPolynomialExact(radicand_), repeated);
    if (!quotient) return;
    auto current = *quotient;
    bool nonsquare = false;
    for (std::size_t multiplicity = 1; current.degree() && multiplicity <= radicand_.degree(); ++multiplicity) {
        auto common = gcdRationalPolynomialsMonic(current, repeated);
        const auto factor = divideRationalPolynomialsExactly(current, common);
        const auto rest = divideRationalPolynomialsExactly(repeated, common);
        if (!factor || !rest) return;
        if ((multiplicity & 1) && factor->degree()) nonsquare = true;
        current = std::move(common); repeated = *rest;
    }
    const auto& leading = radicand_.coefficient(radicand_.degree());
    if (leading.numerator() < BigInt{0}
        || !numeric::isPerfectSquare(leading.numerator())
        || !numeric::isPerfectSquare(leading.denominator())) nonsquare = true;
    if (!nonsquare) return;
    logarithmicDerivative_ = RationalFunction{
        differentiateRationalPolynomialExact(radicand_), scaleRationalPolynomialExact(radicand_, Rational{BigInt{2}})};
    valid_ = true;
}

bool QuadraticDifferentialField::valid() const noexcept { return valid_; }
QuadraticDifferentialElement QuadraticDifferentialField::add(
    const QuadraticDifferentialElement& lhs, const QuadraticDifferentialElement& rhs) const {
    return {addRationalFunctionsExact(lhs.rationalPart, rhs.rationalPart),
            addRationalFunctionsExact(lhs.radicalPart, rhs.radicalPart)};
}
QuadraticDifferentialElement QuadraticDifferentialField::multiply(
    const QuadraticDifferentialElement& lhs, const QuadraticDifferentialElement& rhs) const {
    return {addRationalFunctionsExact(multiplyRationalFunctionsExact(lhs.rationalPart, rhs.rationalPart),
                multiplyRationalFunctionsExact(multiplyRationalFunctionsExact(lhs.radicalPart, rhs.radicalPart),
                                               {radicand_, onePolynomial()})),
            addRationalFunctionsExact(multiplyRationalFunctionsExact(lhs.rationalPart, rhs.radicalPart),
                                      multiplyRationalFunctionsExact(lhs.radicalPart, rhs.rationalPart))};
}
std::optional<QuadraticDifferentialElement> QuadraticDifferentialField::inverse(
    const QuadraticDifferentialElement& value) const {
    const RationalFunction norm = subtractRationalFunctionsExact(
        multiplyRationalFunctionsExact(value.rationalPart, value.rationalPart),
        multiplyRationalFunctionsExact(multiplyRationalFunctionsExact(value.radicalPart, value.radicalPart),
                                       {radicand_, onePolynomial()}));
    if (!valid_ || norm.numerator.isZero() || functionBudgetFailure(norm, options_) != RischFailure::None)
        return std::nullopt;
    const auto real = divideRationalFunctionsExact(value.rationalPart, norm);
    const auto radical = divideRationalFunctionsExact(
        multiplyRationalFunctionsExact(constantFunction(-one()), value.radicalPart), norm);
    if (!real || !radical) return std::nullopt;
    return QuadraticDifferentialElement{*real, *radical};
}
QuadraticDifferentialElement QuadraticDifferentialField::derivative(
    const QuadraticDifferentialElement& value) const {
    return {differentiateRationalFunctionExact(value.rationalPart),
            addRationalFunctionsExact(differentiateRationalFunctionExact(value.radicalPart),
                                      multiplyRationalFunctionsExact(logarithmicDerivative_, value.radicalPart))};
}
bool QuadraticDifferentialField::equivalent(const QuadraticDifferentialElement& lhs,
                                           const QuadraticDifferentialElement& rhs) const {
    return valid_ && equivalentRationalFunctions(lhs.rationalPart, rhs.rationalPart)
        && equivalentRationalFunctions(lhs.radicalPart, rhs.radicalPart);
}

void QuadraticDifferentialField::rememberLogarithmicArgument(const QuadraticDifferentialElement& value) {
    if (!valid_ || value.radicalPart.numerator.isZero() || logarithmicArguments_.size()>=16) return;
    if (functionBudgetFailure(value.rationalPart,options_)!=RischFailure::None
        || functionBudgetFailure(value.radicalPart,options_)!=RischFailure::None) return;
    // スカラー因子は，有理的な対数導函数だけを変える。yの座標を一に正規化し，
    // 逆数形と展開形の分母のヒントを一致させる。
    const auto a=divideRationalFunctionsExact(value.rationalPart,value.radicalPart);
    if (!a) return;
    QuadraticDifferentialElement candidate{*a,constantFunction(one())};
    if (std::none_of(logarithmicArguments_.begin(),logarithmicArguments_.end(),
        [&](const auto& old){return equivalent(old,candidate);})) logarithmicArguments_.push_back(std::move(candidate));
}

RischStageResult<QuadraticIntegralReduction> QuadraticDifferentialField::integrate(
    const QuadraticDifferentialElement& input) const {
    if (!valid_) return {std::nullopt, RischFailure::UnsupportedExtension};
    for (const auto* coefficient : {&input.rationalPart, &input.radicalPart}) {
        const auto failure = functionBudgetFailure(*coefficient, options_);
        if (failure != RischFailure::None) return {std::nullopt, failure};
    }
    const auto rational = solveRationalDifferentialEquation(logarithmicDerivative_, input.radicalPart, options_);
    if (rational) {
        QuadraticIntegralReduction result{rational.value->solution, input.rationalPart, {}, false};
        result.exactVerified = verify(input, result);
        return result.exactVerified ? RischStageResult<QuadraticIntegralReduction>{std::move(result), RischFailure::None}
            : RischStageResult<QuadraticIntegralReduction>{std::nullopt, RischFailure::CertificateFailed};
    }
    if (rational.failure != RischFailure::NoRationalSolution)
        return {std::nullopt, rational.failure};

    std::vector<QuadraticDifferentialElement> logarithms;
    std::vector<QuadraticDifferentialElement> logarithmicDerivatives;
    const auto relevant=[&](const QuadraticDifferentialElement& argument) {
        const auto norm=subtractRationalFunctionsExact(multiplyRationalFunctionsExact(argument.rationalPart,argument.rationalPart),
            multiplyRationalFunctionsExact(multiplyRationalFunctionsExact(argument.radicalPart,argument.radicalPart),{radicand_,onePolynomial()}));
        return gcdRationalPolynomialsMonic(norm.numerator,input.radicalPart.denominator).degree()!=0;
    };
    for (const auto& polynomial : {onePolynomial(), RationalPolynomial{{zero(), one()}},
                                  RationalPolynomial{{one(), one()}},
                                  differentiateRationalPolynomialExact(radicand_)}) {
        QuadraticDifferentialElement argument{{polynomial, onePolynomial()}, constantFunction(one())};
        if (!relevant(argument)) continue;
        const auto inverted = inverse(argument);
        if (!inverted) continue;
        logarithms.push_back(argument);
        logarithmicDerivatives.push_back(multiply(derivative(argument), *inverted));
    }
    for (const auto& argument:logarithmicArguments_) {
        if (std::any_of(logarithms.begin(),logarithms.end(),[&](const auto& old){return equivalent(old,argument);})) continue;
        const auto inverted=inverse(argument);
        if (!inverted) continue;
        const auto d=multiply(derivative(argument),*inverted);
        // 無関係なノルムは有効な極の留数を加えず，行列を大きくするだけである。
        if (!relevant(argument)) continue;
        logarithms.push_back(argument); logarithmicDerivatives.push_back(d);
    }
    const auto repeated = gcdRationalPolynomialsMonic(input.radicalPart.denominator,
        differentiateRationalPolynomialExact(input.radicalPart.denominator));
    for (const auto& denominator : {repeated, input.radicalPart.denominator}) {
        const std::size_t degree = std::min<std::size_t>(options_.maximumRdeDegree,
            input.radicalPart.numerator.degree() + denominator.degree() + radicand_.degree() + 1);
        std::vector<RationalFunction> basis, columns;
        for (std::size_t exponent = 0; exponent <= degree; ++exponent) {
            std::vector<Rational> coefficients(exponent + 1, zero()); coefficients.back() = one();
            basis.push_back({RationalPolynomial{std::move(coefficients)}, denominator});
            columns.push_back(addRationalFunctionsExact(differentiateRationalFunctionExact(basis.back()),
                multiplyRationalFunctionsExact(logarithmicDerivative_, basis.back())));
        }
        for (const auto& value : logarithmicDerivatives) columns.push_back(value.radicalPart);
        RationalPolynomial common = input.radicalPart.denominator;
        for (const auto& column : columns) {
            const auto failure = functionBudgetFailure(column, options_);
            if (failure != RischFailure::None) return {std::nullopt, failure};
            const auto gcd = gcdRationalPolynomialsMonic(common, column.denominator);
            const auto divided = divideRationalPolynomialsExactly(common, gcd);
            if (!divided) return {std::nullopt, RischFailure::ExactDivisionFailed};
            common = multiplyRationalPolynomialsExact(*divided, column.denominator);
            const auto commonFailure = polynomialBudgetFailure(common, options_);
            if (commonFailure != RischFailure::None) return {std::nullopt, commonFailure};
        }
        std::vector<RationalPolynomial> polynomialColumns;
        std::size_t rows = 1;
        for (const auto& column : columns) {
            const auto divided = divideRationalPolynomialsExactly(common, column.denominator);
            if (!divided) return {std::nullopt, RischFailure::ExactDivisionFailed};
            polynomialColumns.push_back(multiplyRationalPolynomialsExact(column.numerator, *divided));
            rows = std::max(rows, polynomialColumns.back().degree() + 1);
        }
        const auto divided = divideRationalPolynomialsExactly(common, input.radicalPart.denominator);
        if (!divided) return {std::nullopt, RischFailure::ExactDivisionFailed};
        const auto right = multiplyRationalPolynomialsExact(input.radicalPart.numerator, *divided);
        rows = std::max(rows, right.degree() + 1);
        if (rows > options_.maximumRdeMatrixEntries / (columns.size() + 1))
            return {std::nullopt, RischFailure::RdeMatrixSizeLimit};
        std::vector<std::vector<Rational>> matrix(rows, std::vector<Rational>(columns.size() + 1, zero()));
        for (std::size_t row = 0; row < rows; ++row) {
            for (std::size_t column = 0; column < columns.size(); ++column)
                matrix[row][column] = polynomialColumns[column].coefficient(row);
            matrix[row][columns.size()] = right.coefficient(row);
        }
        const auto solved = solveExactMatrix(std::move(matrix), columns.size(), options_);
        if (!solved) {
            if (solved.failure == RischFailure::NoRationalSolution) continue;
            return {std::nullopt, solved.failure};
        }
        QuadraticIntegralReduction result{{}, input.rationalPart, {}, false};
        for (std::size_t i = 0; i < basis.size(); ++i)
            result.radicalPrimitive = addRationalFunctionsExact(result.radicalPrimitive,
                multiplyRationalFunctionsExact(constantFunction(solved.value->coefficients[i]), basis[i]));
        for (std::size_t i = 0; i < logarithms.size(); ++i) {
            const auto& coefficient = solved.value->coefficients[basis.size() + i];
            if (coefficient.isZero()) continue;
            result.logarithmicPart.push_back({coefficient, logarithms[i]});
            result.rationalRemainder = subtractRationalFunctionsExact(result.rationalRemainder,
                multiplyRationalFunctionsExact(constantFunction(coefficient), logarithmicDerivatives[i].rationalPart));
        }
        result.exactVerified = verify(input, result);
        if (!result.exactVerified) return {std::nullopt, RischFailure::CertificateFailed};
        return {std::move(result), RischFailure::None};
    }
    return {std::nullopt, RischFailure::UnsupportedExtension};
}

bool QuadraticDifferentialField::verify(const QuadraticDifferentialElement& input,
                                       const QuadraticIntegralReduction& result) const {
    if (!valid_ || result.logarithmicPart.size() > 20) return false;
    auto reconstructed = add(derivative({{}, result.radicalPrimitive}), {result.rationalRemainder, {}});
    for (const auto& term : result.logarithmicPart) {
        const auto inverted = inverse(term.argument);
        if (!inverted) return false;
        reconstructed = add(reconstructed, multiply({constantFunction(term.coefficient), {}},
            multiply(derivative(term.argument), *inverted)));
    }
    return equivalent(input, reconstructed);
}

namespace {
using AlgebraicPolynomial=std::vector<RationalFunction>;
void trimAlgebraicPolynomial(AlgebraicPolynomial& p) {
    while (!p.empty() && p.back().numerator.isZero()) p.pop_back();
}
AlgebraicPolynomial addAlgebraicPolynomials(const AlgebraicPolynomial& a,const AlgebraicPolynomial& b) {
    AlgebraicPolynomial p(std::max(a.size(),b.size()));
    for (std::size_t i=0;i<p.size();++i)
        p[i]=addRationalFunctionsExact(i<a.size()?a[i]:RationalFunction{},i<b.size()?b[i]:RationalFunction{});
    trimAlgebraicPolynomial(p); return p;
}
AlgebraicPolynomial scaleAlgebraicPolynomial(AlgebraicPolynomial p,const RationalFunction& c) {
    for (auto& q:p) q=multiplyRationalFunctionsExact(q,c);
    trimAlgebraicPolynomial(p); return p;
}
AlgebraicPolynomial multiplyAlgebraicPolynomials(const AlgebraicPolynomial& a,const AlgebraicPolynomial& b) {
    if (a.empty() || b.empty()) return {};
    AlgebraicPolynomial p(a.size()+b.size()-1);
    for (std::size_t i=0;i<a.size();++i) for (std::size_t j=0;j<b.size();++j)
        p[i+j]=addRationalFunctionsExact(p[i+j],multiplyRationalFunctionsExact(a[i],b[j]));
    trimAlgebraicPolynomial(p); return p;
}
std::optional<std::pair<AlgebraicPolynomial,AlgebraicPolynomial>> divideAlgebraicPolynomials(
    AlgebraicPolynomial a,const AlgebraicPolynomial& b,const RischOptions& options) {
    if (b.empty()) return std::nullopt;
    AlgebraicPolynomial q(a.size()>=b.size()?a.size()-b.size()+1:0);
    while (!a.empty() && a.size()>=b.size()) {
        const auto size=a.size(),shift=a.size()-b.size();
        const auto c=divideRationalFunctionsExact(a.back(),b.back());
        if (!c || functionBudgetFailure(*c,options)!=RischFailure::None) return std::nullopt;
        q[shift]=addRationalFunctionsExact(q[shift],*c);
        AlgebraicPolynomial product(shift);
        auto scaled=scaleAlgebraicPolynomial(b,multiplyRationalFunctionsExact(constantFunction(-one()),*c));
        product.insert(product.end(),scaled.begin(),scaled.end()); a=addAlgebraicPolynomials(a,product);
        if (a.size()>=size) return std::nullopt;
        for (const auto& coefficient:a) if (functionBudgetFailure(coefficient,options)!=RischFailure::None) return std::nullopt;
    }
    trimAlgebraicPolynomial(q); return std::pair{std::move(q),std::move(a)};
}
}

AlgebraicDifferentialField::AlgebraicDifferentialField(std::vector<RationalFunction> relation,RischOptions options)
    : relation_(std::move(relation)),options_(options) {
    trimAlgebraicPolynomial(relation_);
    if (relation_.size()<3 || relation_.size()-1>options_.maximumAlgebraicDegree) return;
    for (const auto& c:relation_) if (functionBudgetFailure(c,options_)!=RischFailure::None) return;
    const auto leading=divideRationalFunctionsExact(constantFunction(one()),relation_.back());
    if (!leading) return;
    relation_=scaleAlgebraicPolynomial(relation_,*leading);
    AlgebraicPolynomial py,px;
    for (std::size_t j=0;j<relation_.size();++j) {
        px.push_back(differentiateRationalFunctionExact(relation_[j]));
        if (j) py.push_back(multiplyRationalFunctionsExact(constantFunction(Rational{BigInt::fromUnsigned(j)}),relation_[j]));
    }
    valid_=true;
    const auto inversePy=inverse({py});
    if (!inversePy) { valid_=false; return; }
    generatorDerivative_=multiply({scaleAlgebraicPolynomial(px,constantFunction(-one()))},*inversePy);
    // 陰函数の微分は，実際の関係式pを零にする必要がある。
    const auto residual=add({px},multiply({py},generatorDerivative_));
    if (!equivalent(residual,{})) valid_=false;
}
bool AlgebraicDifferentialField::valid() const noexcept { return valid_ && failure_==RischFailure::None; }
std::size_t AlgebraicDifferentialField::degree() const noexcept { return relation_.empty()?0:relation_.size()-1; }
RischFailure AlgebraicDifferentialField::failure() const noexcept { return failure_; }
bool AlgebraicDifferentialField::check(const AlgebraicDifferentialElement& value) const {
    if (failure_!=RischFailure::None) return false;
    if (++operations_>options_.maximumDifferentialOperations) failure_=RischFailure::DifferentialOperationLimit;
    if (value.coefficients.size()>2*options_.maximumAlgebraicDegree+1) failure_=RischFailure::DegreeLimit;
    for (const auto& c:value.coefficients) {
        const auto error=functionBudgetFailure(c,options_);
        if (error!=RischFailure::None) failure_=error;
    }
    return failure_==RischFailure::None;
}
AlgebraicDifferentialElement AlgebraicDifferentialField::constant(const RationalFunction& value) const {
    return normalize({{value}});
}
AlgebraicDifferentialElement AlgebraicDifferentialField::generator() const {
    return {{RationalFunction{},constantFunction(one())}};
}
AlgebraicDifferentialElement AlgebraicDifferentialField::normalize(AlgebraicDifferentialElement value) const {
    if (!valid_ || !check(value)) return {};
    for (auto& c:value.coefficients) c=canonicalizeRationalFunction(std::move(c));
    trimAlgebraicPolynomial(value.coefficients);
    const auto divided=divideAlgebraicPolynomials(std::move(value.coefficients),relation_,options_);
    if (!divided) { failure_=RischFailure::ExactDivisionFailed; return {}; }
    AlgebraicDifferentialElement result{divided->second};
    if (!check(result)) return {};
    return result;
}
AlgebraicDifferentialElement AlgebraicDifferentialField::add(
    const AlgebraicDifferentialElement& a,const AlgebraicDifferentialElement& b) const {
    if (!check(a) || !check(b)) return {};
    return normalize({addAlgebraicPolynomials(a.coefficients,b.coefficients)});
}
AlgebraicDifferentialElement AlgebraicDifferentialField::multiply(
    const AlgebraicDifferentialElement& a,const AlgebraicDifferentialElement& b) const {
    if (!check(a) || !check(b)) return {};
    return normalize({multiplyAlgebraicPolynomials(a.coefficients,b.coefficients)});
}
std::optional<AlgebraicDifferentialElement> AlgebraicDifferentialField::inverse(
    const AlgebraicDifferentialElement& value) const {
    if (!valid_ || !check(value)) return std::nullopt;
    auto a=normalize(value).coefficients,b=relation_;
    AlgebraicPolynomial s{constantFunction(one())},u;
    while (!b.empty()) {
        auto division=divideAlgebraicPolynomials(a,b,options_);
        if (!division) return std::nullopt;
        auto next=addAlgebraicPolynomials(s,scaleAlgebraicPolynomial(
            multiplyAlgebraicPolynomials(division->first,u),constantFunction(-one())));
        if (!check({next})) return std::nullopt;
        a=std::move(b); b=std::move(division->second); s=std::move(u); u=std::move(next);
    }
    if (a.size()!=1 || a[0].numerator.isZero()) return std::nullopt;
    const auto scale=divideRationalFunctionsExact(constantFunction(one()),a[0]);
    if (!scale) return std::nullopt;
    auto result=normalize({scaleAlgebraicPolynomial(s,*scale)});
    if (!equivalent(multiply(value,result),constant(constantFunction(one())))) return std::nullopt;
    return result;
}
AlgebraicDifferentialElement AlgebraicDifferentialField::derivative(const AlgebraicDifferentialElement& value) const {
    const auto v=normalize(value);
    AlgebraicPolynomial dx,dy;
    for (std::size_t j=0;j<v.coefficients.size();++j) {
        dx.push_back(differentiateRationalFunctionExact(v.coefficients[j]));
        if (j) dy.push_back(multiplyRationalFunctionsExact(constantFunction(Rational{BigInt::fromUnsigned(j)}),v.coefficients[j]));
    }
    return add({dx},multiply({dy},generatorDerivative_));
}
bool AlgebraicDifferentialField::equivalent(const AlgebraicDifferentialElement& a,
    const AlgebraicDifferentialElement& b) const {
    if (!valid_ || !check(a) || !check(b)) return false;
    const auto difference=normalize({addAlgebraicPolynomials(a.coefficients,
        scaleAlgebraicPolynomial(b.coefficients,constantFunction(-one())))});
    return failure_==RischFailure::None && difference.coefficients.empty();
}

RischStageResult<AlgebraicDifferentialElement> AlgebraicDifferentialField::solve(
    const AlgebraicDifferentialElement& coefficient,const AlgebraicDifferentialElement& original) const {
    if (!valid()) return {std::nullopt,failure_==RischFailure::None?RischFailure::UnsupportedExtension:failure_};
    const auto rhs=normalize(original),a=normalize(coefficient);
    if (!check(rhs) || !check(a)) return {std::nullopt,failure_};
    // 純根号拡大の微分行列は対角になる。推測した多項式空間ではなく，各座標を完全なQ(x)のRDEへ送る。
    bool binomial=true;
    for (std::size_t j=1;j<degree();++j) if (!relation_[j].numerator.isZero()) binomial=false;
    if (binomial && a.coefficients.size()<=1) {
        const auto p=multiplyRationalFunctionsExact(constantFunction(-one()),relation_[0]);
        const auto delta=divideRationalFunctionsExact(differentiateRationalFunctionExact(p),
            multiplyRationalFunctionsExact(constantFunction(Rational{BigInt::fromUnsigned(degree())}),p));
        if (!delta) return {std::nullopt,RischFailure::UnsupportedExtension};
        AlgebraicDifferentialElement answer;
        for (std::size_t j=0;j<rhs.coefficients.size();++j) {
            const auto c=addRationalFunctionsExact(a.coefficients.empty()?RationalFunction{}:a.coefficients[0],
                multiplyRationalFunctionsExact(constantFunction(Rational{BigInt::fromUnsigned(j)}),*delta));
            const auto result=solveRationalDifferentialEquation(c,rhs.coefficients[j],options_);
            if (!result) return {std::nullopt,result.failure==RischFailure::NoRationalSolution?RischFailure::UnsupportedExtension:result.failure};
            answer.coefficients.push_back(result.value->solution);
        }
        answer=normalize(std::move(answer));
        if (!equivalent(add(derivative(answer),multiply(a,answer)),rhs))
            return {std::nullopt,failure_==RischFailure::None?RischFailure::CertificateFailed:failure_};
        return {std::move(answer),RischFailure::None};
    }
    RationalPolynomial common=onePolynomial();
    for (const auto& c:rhs.coefficients) {
        const auto gcd=gcdRationalPolynomialsMonic(common,c.denominator);
        const auto divided=divideRationalPolynomialsExactly(common,gcd);
        if (!divided) return {std::nullopt,RischFailure::ExactDivisionFailed};
        common=multiplyRationalPolynomialsExact(*divided,c.denominator);
        if (polynomialBudgetFailure(common,options_)!=RischFailure::None) return {std::nullopt,RischFailure::DegreeLimit};
    }
    const auto repeated=gcdRationalPolynomialsMonic(common,differentiateRationalPolynomialExact(common));
    for (const auto& denominator:{onePolynomial(),repeated,common}) {
        std::size_t inputDegree=0;
        for (const auto& c:rhs.coefficients) inputDegree=std::max(inputDegree,c.numerator.degree());
        const auto limit=std::min<std::size_t>(12,inputDegree+denominator.degree()+1);
        std::vector<AlgebraicDifferentialElement> basis,columns;
        for (std::size_t j=0;j<degree();++j) for (std::size_t k=0;k<=limit;++k) {
            std::vector<Rational> polynomial(k+1,zero()); polynomial.back()=one();
            AlgebraicDifferentialElement monomial; monomial.coefficients.resize(j+1);
            monomial.coefficients[j]={RationalPolynomial{polynomial},denominator};
            basis.push_back(monomial); columns.push_back(add(derivative(monomial),multiply(a,monomial)));
            if (failure_!=RischFailure::None) return {std::nullopt,failure_};
        }
        RationalPolynomial clearing=onePolynomial();
        const auto include=[&](const AlgebraicDifferentialElement& v) {
            for (const auto& c:v.coefficients) {
                const auto g=gcdRationalPolynomialsMonic(clearing,c.denominator);
                const auto q=divideRationalPolynomialsExactly(clearing,g);
                if (!q) return false;
                clearing=multiplyRationalPolynomialsExact(*q,c.denominator);
                if (polynomialBudgetFailure(clearing,options_)!=RischFailure::None) return false;
            }
            return true;
        };
        if (!include(rhs)) return {std::nullopt,RischFailure::DegreeLimit};
        for (const auto& column:columns) if (!include(column)) return {std::nullopt,RischFailure::DegreeLimit};
        std::vector<std::vector<RationalPolynomial>> cleared;
        const auto clear=[&](const AlgebraicDifferentialElement& v) {
            std::vector<RationalPolynomial> p(degree());
            for (std::size_t j=0;j<v.coefficients.size();++j) {
                const auto q=divideRationalPolynomialsExactly(clearing,v.coefficients[j].denominator);
                if (!q) return std::vector<RationalPolynomial>{};
                p[j]=multiplyRationalPolynomialsExact(v.coefficients[j].numerator,*q);
            }
            return p;
        };
        std::size_t rowsPerCoordinate=1;
        for (const auto& c:columns) {
            cleared.push_back(clear(c));
            if (cleared.back().empty()) return {std::nullopt,RischFailure::ExactDivisionFailed};
            for (const auto& p:cleared.back()) rowsPerCoordinate=std::max(rowsPerCoordinate,p.degree()+1);
        }
        const auto right=clear(rhs);
        if (right.empty()) return {std::nullopt,RischFailure::ExactDivisionFailed};
        for (const auto& p:right) rowsPerCoordinate=std::max(rowsPerCoordinate,p.degree()+1);
        const auto rows=rowsPerCoordinate*degree();
        if (rows>options_.maximumRdeMatrixEntries/(basis.size()+1)) return {std::nullopt,RischFailure::RdeMatrixSizeLimit};
        std::vector<std::vector<Rational>> matrix(rows,std::vector<Rational>(basis.size()+1,zero()));
        for (std::size_t j=0;j<degree();++j) for (std::size_t k=0;k<rowsPerCoordinate;++k) {
            const auto row=j*rowsPerCoordinate+k;
            for (std::size_t i=0;i<basis.size();++i) matrix[row][i]=cleared[i][j].coefficient(k);
            matrix[row].back()=right[j].coefficient(k);
        }
        const auto solved=solveExactMatrix(std::move(matrix),basis.size(),options_);
        if (!solved) {
            if (solved.failure==RischFailure::NoRationalSolution) continue;
            return {std::nullopt,solved.failure};
        }
        AlgebraicDifferentialElement answer;
        for (std::size_t i=0;i<basis.size();++i)
            answer=add(answer,multiply(constant(constantFunction(solved.value->coefficients[i])),basis[i]));
        answer=normalize(std::move(answer));
        if (!equivalent(add(derivative(answer),multiply(a,answer)),rhs))
            return {std::nullopt,failure_==RischFailure::None?RischFailure::CertificateFailed:failure_};
        return {std::move(answer),RischFailure::None};
    }
    return {std::nullopt,RischFailure::UnsupportedExtension};
}

} // namespace mmcal::symbolic::risch
