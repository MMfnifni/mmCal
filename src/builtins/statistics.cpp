// 統計
#include "statistics.hpp"

#include "builtins/exact_operations.hpp"
#include "builtins/array_helpers.hpp"
#include "builtins/comparison.hpp"
#include "evaluation/evaluation_budget.hpp"
#include "mathematics/value_facts.hpp"
#include "error/error_message.hpp"
#include "numeric/big_int.hpp"
#include "numeric/number.hpp"
#include "numeric/rational.hpp"
#include "simplification/expression_ordering.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <span>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

namespace mmcal::builtins {
namespace {

using evaluation::BuiltinId;
using expression::Expr;
using numeric::BigInt;
using numeric::Number;
using numeric::Rational;

[[nodiscard]] Expr integer(std::int64_t value) {
    return Expr{Number{BigInt{value}}};
}

[[nodiscard]] Expr natural(std::size_t value) {
    return Expr{Number{BigInt::parse(std::to_string(value))}};
}

[[nodiscard]] Rational rationalOf(const Expr& expression, std::string_view name) {
    if (!expression.isNumber() || !expression.asNumber().isReal())
        error::throwCalcError(error::CalcErrorType::Type,
            std::string{name} + " requires exact real values");
    return expression.asNumber().asReal().toRational();
}

// 順序や定義域の証明が不足する場合は要求全体を保持し，表示桁で並べ替えない。
struct UnprovedStatistic final {};

void requireRealData(std::span<const Expr> values, std::string_view name,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics) {
    for (const Expr& value : values) {
        evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::EvaluationStep);
        if (!mathematics::inferValueFacts(value, registry, mathematics).isProvablyReal())
            error::throwCalcError(error::CalcErrorType::Type,
                std::string{name} + " requires real numeric observations");
    }
}

[[nodiscard]] bool provedComparison(BuiltinId id, const Expr& lhs, const Expr& rhs,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    if (const auto proof = proveNumericComparison(id, lhs, rhs, registry, mathematics, angles))
        return *proof;
    throw UnprovedStatistic{};
}

void requireCondition(BuiltinId id, const Expr& value, std::string_view message,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    if (!provedComparison(id, value, integer(0), registry, mathematics, angles))
        error::throwCalcError(error::CalcErrorType::Domain, std::string{message});
}

[[nodiscard]] std::vector<Expr> scalarOrVector(
    std::span<const Expr> arguments, std::string_view name, std::size_t minimumCount = 1) {
    return detail::reductionItems(arguments, name, minimumCount);
}

[[nodiscard]] std::vector<Expr> tailData(
    std::span<const Expr> arguments, std::string_view name, std::size_t minimumCount = 1) {
    if (arguments.empty())
        error::throwCalcError(error::CalcErrorType::Type, std::string{name} + " requires a control argument");
    return detail::reductionItems(arguments.subspan(1), name, minimumCount);
}

struct PairedData final {
    std::vector<Expr> x;
    std::vector<Expr> y;
};

[[nodiscard]] PairedData pairedData(std::span<const Expr> arguments, std::string_view name) {
    if (arguments.size() == 2 && (arguments[0].isArray() || arguments[1].isArray())) {
        if (!arguments[0].isArray() || !arguments[1].isArray())
            detail::arrayTypeError(std::string{name}
                + " requires two vectors of equal length or an even list of scalar observations");
        auto x = detail::reductionItems(arguments.first(1), name);
        auto y = detail::reductionItems(arguments.subspan(1), name);
        if (x.size() != y.size())
            error::throwCalcError(error::CalcErrorType::Domain,
                std::string{name} + " requires equal non-empty sample lengths");
        return {std::move(x), std::move(y)};
    }
    if (arguments.size() < 2 || arguments.size() % 2 != 0)
        error::throwCalcError(error::CalcErrorType::Type,
            std::string{name} + " requires two vectors or an even scalar list split in half");
    const std::size_t half = arguments.size() / 2;
    return {detail::reductionItems(arguments.first(half), name),
        detail::reductionItems(arguments.subspan(half), name)};
}

[[nodiscard]] bool realLess(const Expr& lhs, const Expr& rhs,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    if (lhs == rhs) return false;
    return provedComparison(BuiltinId::Less, lhs, rhs, registry, mathematics, angles);
}

[[nodiscard]] bool realEqual(const Expr& lhs, const Expr& rhs,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    return provedComparison(BuiltinId::Equal, lhs, rhs, registry, mathematics, angles);
}

[[nodiscard]] std::vector<Expr> sortedReal(std::vector<Expr> values, std::string_view name,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    requireRealData(values, name, registry, mathematics);
    std::sort(values.begin(), values.end(), [&](const Expr& lhs, const Expr& rhs) {
        return realLess(lhs, rhs, registry, mathematics, angles);
    });
    return values;
}

[[nodiscard]] Expr addAll(
    std::vector<Expr> values,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    return exact::add(std::move(values), registry, mathematics, angles);
}

[[nodiscard]] Expr meanOf(
    const std::vector<Expr>& values,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    std::vector<Expr> copy = values;
    return exact::divide(addAll(std::move(copy), registry, mathematics, angles), natural(values.size()),
        registry, mathematics, angles);
}

[[nodiscard]] Expr powerInteger(
    Expr value,
    std::int64_t exponent,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    if (exponent == 0)
        return integer(1);
    if (exponent > 0 && exponent <= 8) {
        std::vector<Expr> factors(static_cast<std::size_t>(exponent), value);
        return exact::multiply(std::move(factors), registry, mathematics, angles);
    }
    return exact::call(BuiltinId::Power, {std::move(value), integer(exponent)},
        registry, mathematics, angles);
}

[[nodiscard]] Expr populationCentralMoment(
    const std::vector<Expr>& values,
    std::int64_t exponent,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    const Expr mean = meanOf(values, registry, mathematics, angles);
    std::vector<Expr> terms;
    terms.reserve(values.size());
    for (const Expr& value : values) {
        Expr deviation = exact::subtract(value, mean, registry, mathematics, angles);
        terms.push_back(powerInteger(std::move(deviation), exponent, registry, mathematics, angles));
    }
    return exact::divide(addAll(std::move(terms), registry, mathematics, angles), natural(values.size()),
        registry, mathematics, angles);
}

[[nodiscard]] Expr varianceOf(
    const std::vector<Expr>& values,
    bool sample,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    if (sample && values.size() < 2)
        error::throwCalcError(error::CalcErrorType::Domain, "sample variance requires at least two observations");
    const Expr mean = meanOf(values, registry, mathematics, angles);
    std::vector<Expr> squares;
    squares.reserve(values.size());
    for (const Expr& value : values) {
        Expr deviation = exact::subtract(value, mean, registry, mathematics, angles);
        squares.push_back(powerInteger(std::move(deviation), 2, registry, mathematics, angles));
    }
    const std::size_t denominator = sample ? values.size() - 1 : values.size();
    return exact::divide(addAll(std::move(squares), registry, mathematics, angles), natural(denominator),
        registry, mathematics, angles);
}

[[nodiscard]] Expr medianSorted(
    const std::vector<Expr>& sorted,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    const std::size_t n = sorted.size();
    if (n % 2 != 0)
        return sorted[n / 2];
    return exact::divide(exact::add({sorted[n / 2 - 1], sorted[n / 2]}, registry, mathematics, angles),
        integer(2), registry, mathematics, angles);
}

[[nodiscard]] std::size_t floorNonnegativeRational(const Rational& value) {
    if (value.numerator().isNegative())
        error::throwCalcError(error::CalcErrorType::Domain, "internal nonnegative rational expected");
    const BigInt q = value.numerator() / value.denominator();
    return static_cast<std::size_t>(std::stoull(q.toString()));
}

[[nodiscard]] Expr quantileSorted(
    const std::vector<Expr>& sorted,
    const Rational& p,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    const Rational zero{BigInt{0}};
    const Rational one{BigInt{1}};
    if (p < zero || p > one)
        error::throwCalcError(error::CalcErrorType::Domain, "quantile probability must be in [0, 1]");
    if (sorted.size() == 1)
        return sorted.front();

    const Rational h = p * Rational{BigInt::parse(std::to_string(sorted.size() - 1))};
    const std::size_t lower = floorNonnegativeRational(h);
    if (lower >= sorted.size() - 1)
        return sorted.back();
    const Rational fraction = h - Rational{BigInt::parse(std::to_string(lower))};
    if (fraction.isZero())
        return sorted[lower];

    Expr delta = exact::subtract(sorted[lower + 1], sorted[lower], registry, mathematics, angles);
    Expr weight{Number{fraction}};
    return exact::add({sorted[lower], exact::multiply({std::move(weight), std::move(delta)}, registry, mathematics, angles)},
        registry, mathematics, angles);
}

[[nodiscard]] Expr evaluateMedian(
    std::span<const Expr> arguments,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    auto values = sortedReal(scalarOrVector(arguments, "median"), "median", registry, mathematics, angles);
    return medianSorted(values, registry, mathematics, angles);
}

[[nodiscard]] Expr evaluateMode(std::span<const Expr> arguments) {
    const auto values = scalarOrVector(arguments, "mode");
    // 最頻値は構造的一致で数える。ハッシュが衝突しても Expr の等値判定で区別し，
    // 初出位置だけに度数を集約して，同率の最頻値を入力順に返す。
    const auto hash = [](const Expr& value) {
        return std::hash<std::string>{}(simplification::expressionOrderKey(value));
    };
    std::unordered_map<Expr, std::size_t, decltype(hash)> firstIndex;
    std::vector<std::size_t> counts(values.size(), 0);
    std::size_t maximum = 0;
    for (std::size_t i = 0; i < values.size(); ++i) {
        evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::EvaluationStep);
        const auto entry = firstIndex.try_emplace(values[i], i).first;
        maximum = std::max(maximum, ++counts[entry->second]);
    }
    if (maximum <= 1)
        return Expr::array({0}, {});

    std::vector<Expr> modes;
    for (std::size_t i = 0; i < values.size(); ++i) {
        if (counts[i] == maximum)
            modes.push_back(values[i]);
    }
    if (modes.size() == 1)
        return modes.front();
    const std::size_t modeCount = modes.size();
    return Expr::array({modeCount}, std::move(modes));
}

[[nodiscard]] Expr evaluateQuantileLike(
    std::span<const Expr> arguments,
    bool percentile,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    Rational p = rationalOf(arguments.front(), percentile ? "percentile" : "quantile");
    if (percentile) {
        const Rational hundred{BigInt{100}};
        if (p < Rational{BigInt{0}} || p > hundred)
            error::throwCalcError(error::CalcErrorType::Domain, "percentile must be in [0, 100]");
        p /= hundred;
    }
    auto values = sortedReal(tailData(arguments, percentile ? "percentile" : "quantile"),
        percentile ? "percentile" : "quantile", registry, mathematics, angles);
    return quantileSorted(values, p, registry, mathematics, angles);
}

[[nodiscard]] Expr evaluateVarianceLike(
    std::span<const Expr> arguments,
    bool sample,
    bool standardDeviation,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    auto values = scalarOrVector(arguments, sample ? (standardDeviation ? "stddevs" : "vars")
                                                   : (standardDeviation ? "stddev" : "var"), sample ? 2 : 1);
    requireRealData(values, sample ? "sample statistic" : "population statistic", registry, mathematics);
    Expr variance = varianceOf(values, sample, registry, mathematics, angles);
    if (!standardDeviation)
        return variance;
    return exact::sqrt(std::move(variance), registry, mathematics, angles);
}

[[nodiscard]] Expr evaluateGeometricMean(
    std::span<const Expr> arguments,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    auto values = scalarOrVector(arguments, "geomean");
    requireRealData(values, "geomean", registry, mathematics);
    for (const Expr& value : values)
        requireCondition(BuiltinId::GreaterEqual, value, "geomean requires nonnegative real observations",
            registry, mathematics, angles);
    Expr product = exact::multiply(values, registry, mathematics, angles);
    if (values.size() == 1)
        return product;
    if (values.size() == 2)
        return exact::sqrt(std::move(product), registry, mathematics, angles);
    if (values.size() == 3)
        return exact::call(BuiltinId::Cbrt, {std::move(product)}, registry, mathematics, angles);
    const Rational exponent{BigInt{1}, BigInt::parse(std::to_string(values.size()))};
    return exact::call(BuiltinId::Power, {std::move(product), Expr{Number{exponent}}},
        registry, mathematics, angles);
}

[[nodiscard]] Expr evaluateHarmonicMean(
    std::span<const Expr> arguments,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    auto values = scalarOrVector(arguments, "harmmean");
    requireRealData(values, "harmmean", registry, mathematics);
    std::vector<Expr> reciprocals;
    reciprocals.reserve(values.size());
    for (const Expr& value : values) {
        requireCondition(BuiltinId::NotEqual, value, "harmmean is undefined for zero observations",
            registry, mathematics, angles);
        reciprocals.push_back(exact::divide(integer(1), value, registry, mathematics, angles));
    }
    Expr denominator = addAll(std::move(reciprocals), registry, mathematics, angles);
    requireCondition(BuiltinId::NotEqual, denominator, "harmmean reciprocal sum is zero",
        registry, mathematics, angles);
    return exact::divide(natural(values.size()), std::move(denominator), registry, mathematics, angles);
}

[[nodiscard]] Expr evaluateRms(
    std::span<const Expr> arguments,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    auto values = scalarOrVector(arguments, "rms");
    requireRealData(values, "rms", registry, mathematics);
    std::vector<Expr> squares;
    squares.reserve(values.size());
    for (const Expr& value : values)
        squares.push_back(powerInteger(value, 2, registry, mathematics, angles));
    Expr meanSquare = exact::divide(addAll(std::move(squares), registry, mathematics, angles), natural(values.size()),
        registry, mathematics, angles);
    return exact::sqrt(std::move(meanSquare), registry, mathematics, angles);
}

[[nodiscard]] Expr evaluateAbsoluteDeviation(
    std::span<const Expr> arguments,
    bool fromMedian,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    auto values = scalarOrVector(arguments, fromMedian ? "mad" : "madR");
    requireRealData(values, fromMedian ? "mad" : "madR", registry, mathematics);
    Expr center = fromMedian
        ? medianSorted(sortedReal(values, "mad", registry, mathematics, angles), registry, mathematics, angles)
        : meanOf(values, registry, mathematics, angles);
    std::vector<Expr> deviations;
    deviations.reserve(values.size());
    for (const Expr& value : values) {
        Expr difference = exact::subtract(value, center, registry, mathematics, angles);
        deviations.push_back(exact::call(BuiltinId::Abs, {std::move(difference)}, registry, mathematics, angles));
    }
    if (fromMedian) {
        auto sorted = sortedReal(std::move(deviations), "mad", registry, mathematics, angles);
        return medianSorted(sorted, registry, mathematics, angles);
    }
    return meanOf(deviations, registry, mathematics, angles);
}

[[nodiscard]] Expr evaluateSkewness(
    std::span<const Expr> arguments,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    auto values = scalarOrVector(arguments, "skew", 2);
    requireRealData(values, "skew", registry, mathematics);
    Expr m2 = populationCentralMoment(values, 2, registry, mathematics, angles);
    requireCondition(BuiltinId::NotEqual, m2, "skew is undefined for zero variance",
        registry, mathematics, angles);
    Expr m3 = populationCentralMoment(values, 3, registry, mathematics, angles);
    Expr denominator = exact::multiply({m2, exact::sqrt(m2, registry, mathematics, angles)},
        registry, mathematics, angles);
    return exact::divide(std::move(m3), std::move(denominator), registry, mathematics, angles);
}

[[nodiscard]] Expr evaluateKurtosisPopulation(
    std::span<const Expr> arguments,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    auto values = scalarOrVector(arguments, "kurtp", 2);
    requireRealData(values, "kurtp", registry, mathematics);
    Expr m2 = populationCentralMoment(values, 2, registry, mathematics, angles);
    requireCondition(BuiltinId::NotEqual, m2, "kurtp is undefined for zero variance",
        registry, mathematics, angles);
    Expr m4 = populationCentralMoment(values, 4, registry, mathematics, angles);
    Expr ratio = exact::divide(std::move(m4), powerInteger(m2, 2, registry, mathematics, angles),
        registry, mathematics, angles);
    return exact::subtract(std::move(ratio), integer(3), registry, mathematics, angles);
}

[[nodiscard]] Expr evaluateKurtosisSample(
    std::span<const Expr> arguments,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    auto values = scalarOrVector(arguments, "kurts", 4);
    requireRealData(values, "kurts", registry, mathematics);
    const std::size_t n = values.size();
    Expr mean = meanOf(values, registry, mathematics, angles);
    std::vector<Expr> fourthPowers;
    fourthPowers.reserve(n);
    for (const Expr& value : values) {
        Expr d = exact::subtract(value, mean, registry, mathematics, angles);
        fourthPowers.push_back(powerInteger(std::move(d), 4, registry, mathematics, angles));
    }
    Expr s2 = varianceOf(values, true, registry, mathematics, angles);
    requireCondition(BuiltinId::NotEqual, s2, "kurts is undefined for zero variance",
        registry, mathematics, angles);
    Expr normalizedFourth = exact::divide(addAll(std::move(fourthPowers), registry, mathematics, angles),
        powerInteger(s2, 2, registry, mathematics, angles), registry, mathematics, angles);

    const BigInt nBig = BigInt::parse(std::to_string(n));
    const BigInt nm1 = BigInt::parse(std::to_string(n - 1));
    const BigInt nm2 = BigInt::parse(std::to_string(n - 2));
    const BigInt nm3 = BigInt::parse(std::to_string(n - 3));
    const Rational a{nBig * (nBig + BigInt{1}), nm1 * nm2 * nm3};
    const Rational b{BigInt{3} * nm1 * nm1, nm2 * nm3};
    Expr first = exact::multiply({Expr{Number{a}}, std::move(normalizedFourth)}, registry, mathematics, angles);
    return exact::subtract(std::move(first), Expr{Number{b}}, registry, mathematics, angles);
}

[[nodiscard]] Expr evaluateCv(
    std::span<const Expr> arguments,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    auto values = scalarOrVector(arguments, "cv");
    requireRealData(values, "cv", registry, mathematics);
    Expr mean = meanOf(values, registry, mathematics, angles);
    requireCondition(BuiltinId::NotEqual, mean, "cv is undefined for zero mean",
        registry, mathematics, angles);
    Expr sd = exact::sqrt(varianceOf(values, false, registry, mathematics, angles), registry, mathematics, angles);
    return exact::divide(std::move(sd), std::move(mean), registry, mathematics, angles);
}

[[nodiscard]] Expr evaluateStandardError(
    std::span<const Expr> arguments,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    auto values = scalarOrVector(arguments, "stderr", 2);
    requireRealData(values, "stderr", registry, mathematics);
    Expr sd = exact::sqrt(varianceOf(values, true, registry, mathematics, angles), registry, mathematics, angles);
    Expr rootN = exact::sqrt(natural(values.size()), registry, mathematics, angles);
    return exact::divide(std::move(sd), std::move(rootN), registry, mathematics, angles);
}

[[nodiscard]] Expr evaluateZScore(
    std::span<const Expr> arguments,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    requireRealData(arguments, "zscore", registry, mathematics);
    requireCondition(BuiltinId::Greater, arguments[2], "zscore requires sigma > 0",
        registry, mathematics, angles);
    return exact::divide(exact::subtract(arguments[0], arguments[1], registry, mathematics, angles),
        arguments[2], registry, mathematics, angles);
}

[[nodiscard]] Expr evaluateIqr(
    std::span<const Expr> arguments,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    auto sorted = sortedReal(scalarOrVector(arguments, "iqr", 2), "iqr", registry, mathematics, angles);
    const Expr q1 = quantileSorted(sorted, Rational{BigInt{1}, BigInt{4}}, registry, mathematics, angles);
    const Expr q3 = quantileSorted(sorted, Rational{BigInt{3}, BigInt{4}}, registry, mathematics, angles);
    return exact::subtract(q3, q1, registry, mathematics, angles);
}

[[nodiscard]] Rational trimmingFraction(const Expr& value, std::string_view name) {
    Rational p = rationalOf(value, name);
    const Rational zero{BigInt{0}};
    const Rational half{BigInt{1}, BigInt{2}};
    if (p < zero || !(p < half))
        error::throwCalcError(error::CalcErrorType::Domain,
            std::string{name} + " requires 0 <= p < 1/2");
    return p;
}

[[nodiscard]] std::size_t trimCount(const Rational& p, std::size_t n) {
    return floorNonnegativeRational(p * Rational{BigInt::parse(std::to_string(n))});
}

[[nodiscard]] Expr evaluateTrimMean(
    std::span<const Expr> arguments,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    const Rational p = trimmingFraction(arguments.front(), "trimmean");
    auto sorted = sortedReal(tailData(arguments, "trimmean"), "trimmean", registry, mathematics, angles);
    const std::size_t k = trimCount(p, sorted.size());
    if (2 * k >= sorted.size())
        error::throwCalcError(error::CalcErrorType::Domain, "trimmean removes all observations");
    std::vector<Expr> kept(sorted.begin() + static_cast<std::ptrdiff_t>(k),
        sorted.end() - static_cast<std::ptrdiff_t>(k));
    return meanOf(kept, registry, mathematics, angles);
}

[[nodiscard]] std::vector<Expr> winsorizedValues(
    std::span<const Expr> arguments,
    std::string_view name,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    const Rational p = trimmingFraction(arguments.front(), name);
    auto original = tailData(arguments, name);
    requireRealData(original, name, registry, mathematics);
    auto sorted = sortedReal(original, name, registry, mathematics, angles);
    const std::size_t k = trimCount(p, sorted.size());
    if (k == 0)
        return original;
    const Expr low = sorted[k];
    const Expr high = sorted[sorted.size() - k - 1];
    for (Expr& value : original) {
        if (realLess(value, low, registry, mathematics, angles))
            value = low;
        else if (realLess(high, value, registry, mathematics, angles))
            value = high;
    }
    return original;
}

[[nodiscard]] Expr covarianceOf(
    const std::vector<Expr>& x,
    const std::vector<Expr>& y,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    Expr mx = meanOf(x, registry, mathematics, angles);
    Expr my = meanOf(y, registry, mathematics, angles);
    std::vector<Expr> products;
    products.reserve(x.size());
    for (std::size_t i = 0; i < x.size(); ++i) {
        Expr dx = exact::subtract(x[i], mx, registry, mathematics, angles);
        Expr dy = exact::subtract(y[i], my, registry, mathematics, angles);
        products.push_back(exact::multiply({std::move(dx), std::move(dy)}, registry, mathematics, angles));
    }
    return exact::divide(addAll(std::move(products), registry, mathematics, angles), natural(x.size()),
        registry, mathematics, angles);
}

[[nodiscard]] Expr correlationOf(
    const std::vector<Expr>& x,
    const std::vector<Expr>& y,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    Expr vx = varianceOf(x, false, registry, mathematics, angles);
    Expr vy = varianceOf(y, false, registry, mathematics, angles);
    requireCondition(BuiltinId::NotEqual, vx, "correlation is undefined for zero variance", registry, mathematics, angles);
    requireCondition(BuiltinId::NotEqual, vy, "correlation is undefined for zero variance", registry, mathematics, angles);
    Expr denominator = exact::sqrt(exact::multiply({vx, vy}, registry, mathematics, angles),
        registry, mathematics, angles);
    return exact::divide(covarianceOf(x, y, registry, mathematics, angles), std::move(denominator),
        registry, mathematics, angles);
}

[[nodiscard]] std::vector<Expr> averageRanks(
    const std::vector<Expr>& values,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    std::vector<std::size_t> order(values.size());
    for (std::size_t i = 0; i < values.size(); ++i)
        order[i] = i;
    std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
        return realLess(values[a], values[b], registry, mathematics, angles);
    });

    std::vector<Expr> ranks(values.size(), integer(0));
    std::size_t begin = 0;
    while (begin < order.size()) {
        std::size_t end = begin + 1;
        while (end < order.size() && realEqual(values[order[begin]], values[order[end]], registry, mathematics, angles))
            ++end;
        const BigInt numerator = BigInt::parse(std::to_string(begin + 1 + end));
        const Expr rank{Number{Rational{numerator, BigInt{2}}}};
        for (std::size_t i = begin; i < end; ++i)
            ranks[order[i]] = rank;
        begin = end;
    }
    return ranks;
}

[[nodiscard]] Expr evaluatePercentRank(
    std::span<const Expr> arguments,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    const Expr x = arguments.front();
    requireRealData(arguments.first(1), "percentrank", registry, mathematics);
    auto sorted = sortedReal(tailData(arguments, "percentrank"), "percentrank", registry, mathematics, angles);
    if (sorted.size() == 1) {
        if (realEqual(x, sorted.front(), registry, mathematics, angles))
            return integer(0);
        error::throwCalcError(error::CalcErrorType::Domain, "percentrank x is outside the data range");
    }
    if (realLess(x, sorted.front(), registry, mathematics, angles) || realLess(sorted.back(), x, registry, mathematics, angles))
        error::throwCalcError(error::CalcErrorType::Domain, "percentrank x is outside the data range");

    for (std::size_t i = 0; i < sorted.size(); ++i) {
        if (!(realEqual(x, sorted[i], registry, mathematics, angles)))
            continue;
        std::size_t end = i + 1;
        while (end < sorted.size() && realEqual(x, sorted[end], registry, mathematics, angles))
            ++end;
        const BigInt numerator = BigInt::parse(std::to_string(i + end - 1));
        const BigInt denominator = BigInt::parse(std::to_string(2 * (sorted.size() - 1)));
        return Expr{Number{Rational{numerator, denominator}}};
    }

    for (std::size_t i = 0; i + 1 < sorted.size(); ++i) {
        if (realLess(sorted[i], x, registry, mathematics, angles) && realLess(x, sorted[i + 1], registry, mathematics, angles)) {
            Expr fraction = exact::divide(exact::subtract(x, sorted[i], registry, mathematics, angles),
                exact::subtract(sorted[i + 1], sorted[i], registry, mathematics, angles),
                registry, mathematics, angles);
            Expr position = exact::add({natural(i), std::move(fraction)}, registry, mathematics, angles);
            return exact::divide(std::move(position), natural(sorted.size() - 1), registry, mathematics, angles);
        }
    }
    return integer(1);
}

} // namespace

Expr evaluateStatistic(
    BuiltinId id,
    std::span<const Expr> arguments,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    try {
        switch (id) {
        case BuiltinId::Median:
            return evaluateMedian(arguments, registry, mathematics, angles);
        case BuiltinId::Mode:
            return evaluateMode(arguments);
        case BuiltinId::Quantile:
            return evaluateQuantileLike(arguments, false, registry, mathematics, angles);
        case BuiltinId::Percentile:
            return evaluateQuantileLike(arguments, true, registry, mathematics, angles);
        case BuiltinId::VariancePopulation:
            return evaluateVarianceLike(arguments, false, false, registry, mathematics, angles);
        case BuiltinId::VarianceSample:
            return evaluateVarianceLike(arguments, true, false, registry, mathematics, angles);
        case BuiltinId::StddevPopulation:
            return evaluateVarianceLike(arguments, false, true, registry, mathematics, angles);
        case BuiltinId::StddevSample:
            return evaluateVarianceLike(arguments, true, true, registry, mathematics, angles);
        case BuiltinId::GeometricMean:
            return evaluateGeometricMean(arguments, registry, mathematics, angles);
        case BuiltinId::HarmonicMean:
            return evaluateHarmonicMean(arguments, registry, mathematics, angles);
        case BuiltinId::Rms:
            return evaluateRms(arguments, registry, mathematics, angles);
        case BuiltinId::MedianAbsoluteDeviation:
            return evaluateAbsoluteDeviation(arguments, true, registry, mathematics, angles);
        case BuiltinId::MeanAbsoluteDeviation:
            return evaluateAbsoluteDeviation(arguments, false, registry, mathematics, angles);
        case BuiltinId::Skewness:
            return evaluateSkewness(arguments, registry, mathematics, angles);
        case BuiltinId::KurtosisPopulation:
            return evaluateKurtosisPopulation(arguments, registry, mathematics, angles);
        case BuiltinId::KurtosisSample:
            return evaluateKurtosisSample(arguments, registry, mathematics, angles);
        case BuiltinId::CoefficientVariation:
            return evaluateCv(arguments, registry, mathematics, angles);
        case BuiltinId::StandardError:
            return evaluateStandardError(arguments, registry, mathematics, angles);
        case BuiltinId::ZScore:
            return evaluateZScore(arguments, registry, mathematics, angles);
        case BuiltinId::Iqr:
            return evaluateIqr(arguments, registry, mathematics, angles);
        case BuiltinId::TrimMean:
            return evaluateTrimMean(arguments, registry, mathematics, angles);
        case BuiltinId::Winsorized: {
            auto values = winsorizedValues(arguments, "winsorR", registry, mathematics, angles);
            const std::size_t count = values.size();
            return Expr::array({count}, std::move(values));
        }
        case BuiltinId::WinsorMean: {
            auto values = winsorizedValues(arguments, "winsor", registry, mathematics, angles);
            return meanOf(values, registry, mathematics, angles);
        }
        case BuiltinId::Covariance: {
            PairedData data = pairedData(arguments, "cov");
            requireRealData(data.x, "cov", registry, mathematics);
            requireRealData(data.y, "cov", registry, mathematics);
            return covarianceOf(data.x, data.y, registry, mathematics, angles);
        }
        case BuiltinId::Correlation: {
            PairedData data = pairedData(arguments, "corr");
            requireRealData(data.x, "corr", registry, mathematics);
            requireRealData(data.y, "corr", registry, mathematics);
            return correlationOf(data.x, data.y, registry, mathematics, angles);
        }
        case BuiltinId::SpearmanCorrelation: {
            PairedData data = pairedData(arguments, "corrspearman");
            requireRealData(data.x, "corrspearman", registry, mathematics);
            requireRealData(data.y, "corrspearman", registry, mathematics);
            return correlationOf(averageRanks(data.x, registry, mathematics, angles), averageRanks(data.y, registry, mathematics, angles), registry, mathematics, angles);
        }
        case BuiltinId::PercentRank:
            return evaluatePercentRank(arguments, registry, mathematics, angles);
        default:
            break;
        }
        error::throwCalcError(error::CalcErrorType::Type, "Unsupported statistics builtin");
    }
    catch (const UnprovedStatistic&) {
        return Expr::call(registry.symbol(id), std::vector<Expr>{arguments.begin(), arguments.end()});
    }
}

} // namespace mmcal::builtins
