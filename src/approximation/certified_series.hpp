#pragma once

#include "certified_precision.hpp"
#include "real_interval.hpp"
#include "evaluation/evaluation_budget.hpp"
#include "numeric/detail/binary_scale.hpp"

#include <algorithm>
#include <cstdint>
#include <utility>

namespace mmcal::approximation::series {

// P/Qは項比の積，T/Qはそれらの累積積の和である。最後の最大公約数計算が級数より高価になることがある
// ため，整数は約分せず保つ。
struct Split final {
    numeric::BigInt p{1};
    numeric::BigInt q{1};
    numeric::BigInt t{};
};

template <class Ratio>
[[nodiscard]] Split binarySplit(std::uint64_t begin, std::uint64_t end, const Ratio& ratio) {
    if (begin == end)
        return {};
    if (end == begin + 1) {
        evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::CertifiedRefinement);
        auto [p, q] = ratio(begin);
        return {p, std::move(q), p};
    }
    const auto middle = begin + (end - begin) / 2;
    const auto left = binarySplit(begin, middle, ratio);
    const auto right = binarySplit(middle, end, ratio);
    return {left.p * right.p, left.q * right.q,
        left.t * right.q + left.p * right.t};
}

[[nodiscard]] inline RealInterval integerRatio(
    const numeric::BigInt& numerator, const numeric::BigInt& denominator, std::size_t bits) {
    if (denominator <= numeric::BigInt{0})
        throw std::invalid_argument("Certified series denominator must be positive");
    const auto n = numeric::BigFloat::fromBigInt(numerator,
        std::max<std::size_t>(1, numerator.bitLength()));
    const auto d = numeric::BigFloat::fromBigInt(denominator, denominator.bitLength());
    return {numeric::divide(n, d, bits, numeric::RoundingMode::TowardNegative),
        numeric::divide(n, d, bits, numeric::RoundingMode::TowardPositive)};
}

// 連続する厳密な二進有理数の分割値を使う。分割値の大きさは指数的に小さくなり，
// 演算項の長さは増えるため，高精度でも級数の厳密な積の大きさを抑えられる。
// コールバックには丸めた代用値ではなく実際の値を渡す。
template <class Consume>
void dyadicChunks(const numeric::BigFloat& value, const Consume& consume) {
    if (value.isZero())
        return;
    const auto length = value.significand().abs().bitLength();
    const auto exactBits = checkedPrecisionAdd(length, 2, "Certified bit-burst precision is too large");
    numeric::BigFloat previous;
    std::size_t chunkBits = std::min<std::size_t>(8, length);
    for (;;) {
        const auto next = value.rounded(chunkBits, numeric::RoundingMode::TowardZero);
        const auto difference = numeric::subtract(next, previous, exactBits,
            numeric::RoundingMode::NearestEven);
        if (!difference.isZero())
            consume(previous, next, difference);
        previous = next;
        if (chunkBits == length)
            return;
        chunkBits = chunkBits > length / 2 ? length : 2 * chunkBits;
    }
}

[[nodiscard]] inline bool isDyadic(const numeric::Rational& value) {
    const auto& d = value.denominator();
    return d.trailingZeroBits() == d.bitLength() - 1;
}

[[nodiscard]] inline bool boundedExactOperand(const numeric::Rational& value) {
    const auto n = value.numerator().abs().bitLength();
    const auto d = value.denominator().bitLength();
    const auto bits = std::max(n, d);
    if (bits <= 16 || n == 0)
        return true;
    // 微小な値は長い分母を持っても，少数の項で済む場合がある。
    // 演算項の長さを保証された先頭零の長さの4倍以下とし，分母のN乗の増大を要求精度で抑える。
    return d > n + 1 && bits / 4 + (bits % 4 != 0) <= d - n - 1;
}

[[nodiscard]] inline numeric::BigFloat exactDyadic(const numeric::Rational& value) {
    if (!isDyadic(value))
        throw std::invalid_argument("Certified bit-burst requires an exact dyadic value");
    return numeric::BigFloat::fromRational(value,
        std::max<std::size_t>(1, value.numerator().abs().bitLength()));
}

struct Enclosure final {
    RealInterval interval;
    std::size_t termsUsed = 0;
};

// atanとatanhは同じ奇数乗の漸化式を符号を変えて使う。|x|<=1/2では交代級数の残余を次の項で，
// 正項級数の残余をnext/(1-x^2)で抑える。停止判定に十進近似値を使わない。
[[nodiscard]] inline Enclosure oddPowerSeries(
    numeric::Rational x, std::size_t bits, bool alternating) {
    using numeric::BigInt;
    using numeric::Rational;
    const Rational one{BigInt{1}};
    const bool negative = x < Rational{};
    if (negative)
        x = -x;
    if (x > Rational{BigInt{1}, BigInt{2}})
        throw std::invalid_argument("Certified odd-power series requires |x|<=1/2");
    if (x.isZero())
        return {RealInterval::fromRational(x, bits), 0};
    const auto exponent = numeric::detail::floorLog2PositiveRatio(x.numerator(), x.denominator());
    const auto reduction = exponent >= -2 ? std::size_t{1}
        : static_cast<std::size_t>(-(exponent + 1));
    const auto target = checkedPrecisionAdd(bits, 32, "Certified series precision is too large");
    // (2N+1)r >= targetは，正の等比級数の残余を含めても保守的な判定となる。
    const auto divisor = reduction > target / 2 ? target : 2 * reduction;
    auto terms = target / divisor + (target % divisor != 0);
    if (x <= Rational{BigInt{1}, BigInt{3}})
        terms = std::min(terms, target / 3 + (target % 3 != 0));
    terms = std::max<std::size_t>(1, terms);
    if (terms > (std::numeric_limits<std::uint64_t>::max() - 1) / 2)
        throw std::overflow_error("Certified series index is too large");
    const auto end = static_cast<std::uint64_t>(terms);
    const auto& a = x.numerator();
    const auto& b = x.denominator();
    const auto a2 = a * a;
    const auto b2 = b * b;
    const auto signedA2 = alternating ? -a2 : a2;
    const auto split = binarySplit(1, end, [&](std::uint64_t k) {
        return std::pair{signedA2 * BigInt::fromUnsigned(2 * k - 1),
            b2 * BigInt::fromUnsigned(2 * k + 1)};
    });
    const auto partial = integerRatio((split.q + split.t) * a, split.q * b, bits);
    const auto nextNumerator = split.p * signedA2 * a * BigInt::fromUnsigned(2 * end - 1);
    const auto odd = BigInt::fromUnsigned(2 * end + 1);
    RealInterval interval = partial;
    if (alternating) {
        const auto next = integerRatio(nextNumerator, split.q * b * b2 * odd, bits);
        interval = hull(partial, add(partial, next, bits));
    }
    else {
        const auto tail = integerRatio(nextNumerator, split.q * b * odd * (b2 - a2), bits);
        interval = RealInterval{partial.lower(), add(partial, tail, bits).upper()};
    }
    if (negative)
        interval = negate(interval);
    return {interval, terms};
}

} // namespace mmcal::approximation::series
