// 対数函数の保証付き評価
#include "certified_logarithm.hpp"
#include "certified_precision.hpp"
#include "certified_series.hpp"

#include "numeric/detail/binary_scale.hpp"

#include <algorithm>
#include <cstdint>
#include <optional>
#include <stdexcept>

namespace mmcal::approximation {
namespace {
using numeric::BigInt;
using numeric::Rational;
using SeriesResult = series::Enclosure;

[[nodiscard]] Rational rational(std::int64_t n, std::int64_t d = 1) {
    return Rational{BigInt{n}, BigInt{d}};
}

[[nodiscard]] Rational scalePowerOfTwo(const Rational& value, std::int64_t exponent) {
    BigInt n = value.numerator(), d = value.denominator();
    if (exponent >= 0)
        n <<= static_cast<std::size_t>(exponent);
    else {
        if (exponent == std::numeric_limits<std::int64_t>::min())
            throw std::overflow_error("Binary scale exponent is too small");
        d <<= static_cast<std::size_t>(-exponent);
    }
    return Rational{std::move(n), std::move(d)};
}

[[nodiscard]] SeriesResult logFromRatio(const Rational& t, std::size_t bits) {
    auto result = series::oddPowerSeries(t, bits, false);
    result.interval = multiply(result.interval, RealInterval::fromRational(rational(2), bits), bits);
    return result;
}

[[nodiscard]] SeriesResult encloseLogRatioDyadic(const numeric::BigFloat& t, std::size_t bits) {
    SeriesResult result{RealInterval::fromRational(rational(0), bits), 0};
    // atanh(v)-atanh(u)=atanh((v-u)/(1-uv))を使う。|u|,|v|<=1/3なので分母は正となり，
    // 増分は実数の分岐内にとどまる。
    series::dyadicChunks(t, [&](const auto& previous, const auto& next, const auto& delta) {
        const Rational ratio = previous.isZero() ? next.toRational()
            : delta.toRational() / (rational(1) - previous.toRational() * next.toRational());
        const auto piece = logFromRatio(ratio, bits);
        result.interval = add(result.interval, piece.interval, bits);
        result.termsUsed = checkedPrecisionAdd(result.termsUsed, piece.termsUsed,
            "Certified log term count is too large");
    });
    return result;
}

[[nodiscard]] SeriesResult encloseLogMantissa(const Rational& m, std::size_t bits) {
    if (m < rational(1, 2) || m > rational(2))
        throw std::invalid_argument("Log mantissa must be in [1/2,2]");
    // 1に近い場合は丸める前に厳密な差を作る。m自体を先に丸めると，微小な対数の相対精度を失う。
    const Rational t = (m - rational(1)) / (m + rational(1));
    if (series::boundedExactOperand(t))
        return logFromRatio(t, bits);
    if (series::isDyadic(t))
        return encloseLogRatioDyadic(series::exactDyadic(t), bits);
    const auto input = RealInterval::fromRational(t, bits);
    auto result = encloseLogRatioDyadic(input.lower(), bits);
    // [-1/3,1/3]では(2 atanh)'=2/(1-t^2)<=3である。tの相対丸め区間全体を対数の最終包含区間に反映す
    // る。
    const auto width = numeric::subtract(input.upper(), input.lower(), bits,
        numeric::RoundingMode::TowardPositive);
    const auto error = multiply(RealInterval{numeric::BigFloat{}, width},
        RealInterval::fromRational(rational(3), bits), bits);
    result.interval = add(result.interval, error, bits);
    return result;
}

[[nodiscard]] SeriesResult encloseLogPoint(
    const Rational& x, std::size_t bits, std::optional<SeriesResult>& log2) {
    if (x <= rational(0))
        throw std::domain_error("Real Log requires a positive argument");
    auto k = numeric::detail::floorLog2PositiveRatio(x.numerator(), x.denominator());
    if (k == std::numeric_limits<std::int64_t>::min())
        throw std::overflow_error("Certified log scale exponent is too small");
    auto mantissa = scalePowerOfTwo(x, -k);
    if (mantissa > rational(99, 70)) {
        mantissa /= rational(2);
        if (k == std::numeric_limits<std::int64_t>::max())
            throw std::overflow_error("Certified log scale exponent is too large");
        ++k;
    }
    auto result = encloseLogMantissa(mantissa, bits);
    if (k == 0)
        return result;
    if (!log2)
        log2 = encloseLogMantissa(rational(2), bits);
    result.interval = add(result.interval,
        multiply(log2->interval, RealInterval::fromRational(rational(k), bits), bits), bits);
    result.termsUsed = checkedPrecisionAdd(result.termsUsed, log2->termsUsed,
        "Certified log term count is too large");
    return result;
}
} // namespace

CertifiedLogarithmResult encloseLogPositive(const Rational& input, std::size_t precisionBits) {
    if (precisionBits == 0)
        throw std::invalid_argument("Certified Log precision must be at least one bit");
    const auto workBits = checkedPrecisionAdd(precisionBits, 32, "Certified log precision is too large");
    std::optional<SeriesResult> log2;
    const auto result = encloseLogPoint(input, workBits, log2);
    return {result.interval.roundedOutward(precisionBits), result.termsUsed};
}

CertifiedLogarithmResult encloseLogPositive(const RealInterval& input, std::size_t precisionBits) {
    if (precisionBits == 0)
        throw std::invalid_argument("Certified Log precision must be at least one bit");
    if (!input.lower().isPositive())
        throw std::domain_error("Real Log interval must be strictly positive");
    const auto workBits = checkedPrecisionAdd(precisionBits, 32, "Certified log precision is too large");
    std::optional<SeriesResult> log2;
    const auto lower = encloseLogPoint(input.lower().toRational(), workBits, log2);
    if (input.isPoint())
        return {lower.interval.roundedOutward(precisionBits), lower.termsUsed};
    const auto upper = encloseLogPoint(input.upper().toRational(), workBits, log2);
    return {RealInterval{lower.interval.lower(), upper.interval.upper()}.roundedOutward(precisionBits),
        checkedPrecisionAdd(lower.termsUsed, upper.termsUsed, "Certified log term count is too large")};
}
} // namespace mmcal::approximation
