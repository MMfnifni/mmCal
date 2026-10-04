// 指数函数の保証付き評価
#include "certified_exponential.hpp"
#include "certified_precision.hpp"
#include "certified_series.hpp"

#include "evaluation/evaluation_budget.hpp"
#include "numeric/detail/binary_scale.hpp"

#include <algorithm>
#include <cstdint>
#include <limits>
#include <stdexcept>

namespace mmcal::approximation {
namespace {
using numeric::BigInt;
using numeric::Rational;

[[nodiscard]] Rational rational(std::int64_t n, std::int64_t d = 1) {
    return Rational{BigInt{n}, BigInt{d}};
}

struct PointExpResult final {
    RealInterval interval;
    std::size_t termsUsed = 0;
    std::size_t squarings = 0;
};

[[nodiscard]] bool preferExactSeries(const Rational& value) {
    return value.numerator().abs().bitLength() <= 16 && value.denominator().bitLength() <= 16;
}

[[nodiscard]] std::size_t requiredExpPower(std::size_t bits, std::size_t reductionBits) {
    const auto target = checkedPrecisionAdd(bits, 30, "Certified exp precision is too large");
    BigInt factorial{1};
    for (std::uint64_t m = 1;; ++m) {
        evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::CertifiedRefinement);
        factorial *= BigInt::fromUnsigned(m);
        if (m <= std::numeric_limits<std::size_t>::max() / reductionBits) {
            const auto powerBits = static_cast<std::size_t>(m) * reductionBits;
            if (powerBits >= target || factorial.bitLength() - 1 >= target - powerBits)
                return static_cast<std::size_t>(m - 1);
        }
        if (m == std::numeric_limits<std::uint64_t>::max())
            throw std::overflow_error("Certified exp series index is too large");
    }
}

// 0<=x<=1/2では正の残余和は次の項を1-x/(N+2)で割った値以下となる。部分和とこの上界は，
// ともに約分しない整数で計算する。
[[nodiscard]] PointExpResult encloseExpSeries(const Rational& x, std::size_t bits) {
    if (x.isZero())
        return {RealInterval::fromRational(rational(1), bits), 1, 0};
    const auto exponent = numeric::detail::floorLog2PositiveRatio(x.numerator(), x.denominator());
    const auto reductionBits = exponent >= -2 ? std::size_t{1}
        : static_cast<std::size_t>(-(exponent + 1));
    const auto power = requiredExpPower(bits, reductionBits);
    if (power >= std::numeric_limits<std::uint64_t>::max() - 1)
        throw std::overflow_error("Certified exp series index is too large");
    const auto end = static_cast<std::uint64_t>(power) + 1;
    const auto& a = x.numerator();
    const auto& b = x.denominator();
    const auto split = series::binarySplit(1, end, [&](std::uint64_t k) {
        return std::pair{a, b * BigInt::fromUnsigned(k)};
    });
    const auto partial = series::integerRatio(split.q + split.t, split.q, bits);
    const auto nextIndex = BigInt::fromUnsigned(end);
    const auto afterNext = BigInt::fromUnsigned(end + 1);
    const auto tail = series::integerRatio(split.p * a * afterNext,
        split.q * nextIndex * (b * afterNext - a), bits);
    const auto upper = add(partial, tail, bits);
    return {{partial.lower(), upper.upper()}, power + 1, 0};
}

[[nodiscard]] PointExpResult encloseExpPoint(Rational x, std::size_t bits) {
    const bool negative = x < rational(0);
    if (negative)
        x = -x;
    std::size_t squarings = 0;
    while (x > rational(1, 2)) {
        evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::CertifiedRefinement);
        x /= rational(2);
        squarings = checkedPrecisionAdd(squarings, 1, "Certified exp reduction is too large");
    }
    const auto workBits = checkedPrecisionAdd(checkedPrecisionAdd(bits, 32,
        "Certified exp precision is too large"), squarings, "Certified exp precision is too large");
    PointExpResult result{RealInterval::fromRational(rational(1), workBits), 0, squarings};
    if (preferExactSeries(x)) {
        result = encloseExpSeries(x, workBits);
        result.squarings = squarings;
    }
    else if (series::isDyadic(x)) {
        // exp(分割値の和)=各expの積を使う。後半の小さい分割値は少数の項で済むため，
        // 長い二進有理数の分母を，元の入力の大きさに対応する項数Nだけ累乗しない。
        series::dyadicChunks(series::exactDyadic(x), [&](const auto&, const auto&, const auto& delta) {
            const auto factor = encloseExpSeries(delta.toRational(), workBits);
            result.interval = multiply(result.interval, factor.interval, workBits);
            result.termsUsed = checkedPrecisionAdd(result.termsUsed, factor.termsUsed,
                "Certified exp term count is too large");
        });
    }
    else {
        // 大きな非二進有理数の厳密な入力は，丸めた中心値に置き換えず包含する。
        // 単調性を使って両端点の指数函数を包含する。
        const auto input = RealInterval::fromRational(x, workBits);
        const auto lower = encloseExpPoint(input.lower().toRational(), workBits);
        const auto upper = encloseExpPoint(input.upper().toRational(), workBits);
        result.interval = RealInterval{lower.interval.lower(), upper.interval.upper()};
        result.termsUsed = checkedPrecisionAdd(lower.termsUsed, upper.termsUsed,
            "Certified exp term count is too large");
    }
    for (std::size_t i = 0; i < squarings; ++i) {
        evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::CertifiedRefinement);
        result.interval = multiply(result.interval, result.interval, workBits);
    }
    if (negative)
        result.interval = divide(RealInterval::fromRational(rational(1), workBits), result.interval, workBits);
    result.interval = result.interval.roundedOutward(bits);
    return result;
}
} // namespace

CertifiedExponentialResult encloseExp(const Rational& input, std::size_t precisionBits) {
    if (precisionBits == 0)
        throw std::invalid_argument("Certified exp precision must be at least one bit");
    const auto result = encloseExpPoint(input, precisionBits);
    return {result.interval, result.termsUsed, result.squarings};
}

CertifiedExponentialResult encloseExp(const RealInterval& input, std::size_t precisionBits) {
    if (precisionBits == 0)
        throw std::invalid_argument("Certified exp precision must be at least one bit");
    const auto workBits = checkedPrecisionAdd(precisionBits, 16, "Certified exp precision is too large");
    const auto lower = encloseExpPoint(input.lower().toRational(), workBits);
    if (input.isPoint())
        return {lower.interval.roundedOutward(precisionBits), lower.termsUsed, lower.squarings};
    // exp(upper)=exp(lower)*exp(width)を使う。上向きに丸めた幅は入力区間全体を保つ。
    // 狭い区間では小さい指数補正だけで済み，二つ目の端点を全精度で計算する必要がない。
    const auto width = numeric::subtract(input.upper(), input.lower(), workBits,
        numeric::RoundingMode::TowardPositive);
    const auto correction = encloseExpPoint(width.toRational(), workBits);
    const auto upper = numeric::multiply(lower.interval.upper(), correction.interval.upper(),
        workBits, numeric::RoundingMode::TowardPositive);
    return {RealInterval{lower.interval.lower(), upper}.roundedOutward(precisionBits),
        checkedPrecisionAdd(lower.termsUsed, correction.termsUsed, "Certified exp term count is too large"),
        checkedPrecisionAdd(lower.squarings, correction.squarings, "Certified exp reduction is too large")};
}
} // namespace mmcal::approximation
