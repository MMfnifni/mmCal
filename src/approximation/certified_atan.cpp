#include "certified_atan.hpp"
#include "certified_constants.hpp"
#include "certified_precision.hpp"
#include "certified_series.hpp"

#include <algorithm>
#include <stdexcept>

namespace mmcal::approximation {
namespace {
using numeric::BigInt;
using numeric::Rational;
using PointAtanResult = series::Enclosure;

[[nodiscard]] Rational rational(std::int64_t n, std::int64_t d = 1) {
    return Rational{BigInt{n}, BigInt{d}};
}

[[nodiscard]] PointAtanResult encloseAtanShortRational(Rational x, std::size_t bits) {
    const auto anchor = rational(1, 16);
    std::size_t multiples = 0;
    // 加法公式で小さい厳密な角度を差し引く。0<=x<=1なら最大12段階で済み，
    // すべての演算項を短く保てる。引数の縮小で平方根や全精度の丸めを導入しない。
    while (x > anchor) {
        evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::CertifiedRefinement);
        x = (x - anchor) / (rational(1) + x * anchor);
        ++multiples;
    }
    auto result = series::oddPowerSeries(x, bits, true);
    if (multiples) {
        const auto base = series::oddPowerSeries(anchor, bits, true);
        result.interval = add(result.interval,
            multiply(base.interval, RealInterval::fromRational(
                Rational{BigInt::fromUnsigned(multiples)}, bits), bits), bits);
        result.termsUsed = checkedPrecisionAdd(result.termsUsed, base.termsUsed,
            "Certified atan term count is too large");
    }
    return result;
}

[[nodiscard]] PointAtanResult encloseAtanDyadic(const numeric::BigFloat& value, std::size_t bits) {
    PointAtanResult result{RealInterval::fromRational(rational(0), bits), 0};
    // atan(v)-atan(u)=atan((v-u)/(1+uv))を使う。各分割値は正で0<=u<=v<=1なので，
    // 主値の角度の折り返しは生じない。
    series::dyadicChunks(value, [&](const auto& previous, const auto& next, const auto& delta) {
        const Rational t = previous.isZero() ? next.toRational()
            : delta.toRational() / (rational(1) + previous.toRational() * next.toRational());
        const auto piece = previous.isZero() ? encloseAtanShortRational(t, bits)
            : series::oddPowerSeries(t, bits, true);
        result.interval = add(result.interval, piece.interval, bits);
        result.termsUsed = checkedPrecisionAdd(result.termsUsed, piece.termsUsed,
            "Certified atan term count is too large");
    });
    return result;
}

[[nodiscard]] PointAtanResult encloseAtanFastPoint(const Rational& x, std::size_t bits) {
    const auto workBits = checkedPrecisionAdd(bits, 40, "Certified atan precision is too large");
    if (series::isDyadic(x)) {
        auto result = encloseAtanDyadic(series::exactDyadic(x), workBits);
        result.interval = result.interval.roundedOutward(bits);
        return result;
    }
    const auto input = RealInterval::fromRational(x, workBits);
    auto result = encloseAtanDyadic(input.lower(), workBits);
    // atan'<=1を使い，二進有理数ではない厳密な入力も中心値への置換なしで包含する。
    const auto width = numeric::subtract(input.upper(), input.lower(), workBits,
        numeric::RoundingMode::TowardPositive);
    result.interval = add(result.interval, RealInterval{numeric::BigFloat{}, width}, workBits)
        .roundedOutward(bits);
    return result;
}

[[nodiscard]] PointAtanResult encloseAtanPointPositive(const Rational& x, std::size_t bits) {
    if (x > rational(1)) {
        const auto reciprocal = encloseAtanPointPositive(rational(1) / x, bits);
        const auto pi = enclosePi(checkedPrecisionAdd(bits, 16, "Certified atan Pi precision is too large"));
        const auto halfPi = multiply(pi.interval, RealInterval::fromRational(rational(1, 2), bits), bits);
        return {subtract(halfPi, reciprocal.interval, bits),
            checkedPrecisionAdd(reciprocal.termsUsed, pi.termsUsed, "Certified atan term count is too large")};
    }
    if (bits >= 1024) {
        if (x.numerator().bitLength() <= 16 && x.denominator().bitLength() <= 16)
            return encloseAtanShortRational(x, bits);
        return encloseAtanFastPoint(x, bits);
    }
    if (x <= rational(1, 2))
        return series::oddPowerSeries(x, bits, true);
    const auto half = rational(1, 2);
    const auto transformed = (x - half) / (rational(1) + x * half);
    const auto a = series::oddPowerSeries(half, bits, true);
    const auto b = series::oddPowerSeries(transformed, bits, true);
    return {add(a.interval, b.interval, bits),
        checkedPrecisionAdd(a.termsUsed, b.termsUsed, "Certified atan term count is too large")};
}

[[nodiscard]] PointAtanResult encloseAtanPoint(const Rational& x, std::size_t bits) {
    if (x < rational(0)) {
        auto result = encloseAtanPointPositive(-x, bits);
        result.interval = negate(result.interval);
        return result;
    }
    return encloseAtanPointPositive(x, bits);
}
} // namespace

CertifiedAtanResult encloseAtan(const Rational& input, std::size_t precisionBits) {
    if (precisionBits == 0)
        throw std::invalid_argument("Certified atan precision must be at least one bit");
    const auto result = encloseAtanPoint(input, checkedPrecisionAdd(precisionBits, 24,
        "Certified atan precision is too large"));
    return {result.interval.roundedOutward(precisionBits), result.termsUsed};
}

CertifiedAtanResult encloseAtan(const RealInterval& input, std::size_t precisionBits) {
    if (precisionBits == 0)
        throw std::invalid_argument("Certified atan precision must be at least one bit");
    const auto workBits = checkedPrecisionAdd(precisionBits, 24, "Certified atan precision is too large");
    const auto lower = encloseAtanPoint(input.lower().toRational(), workBits);
    if (input.isPoint())
        return {lower.interval.roundedOutward(precisionBits), lower.termsUsed};
    const auto upper = encloseAtanPoint(input.upper().toRational(), workBits);
    return {RealInterval{lower.interval.lower(), upper.interval.upper()}.roundedOutward(precisionBits),
        checkedPrecisionAdd(lower.termsUsed, upper.termsUsed, "Certified atan term count is too large")};
}
} // namespace mmcal::approximation
