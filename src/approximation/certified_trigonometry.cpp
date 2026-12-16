// 三角函数の保証付き評価
#include "certified_trigonometry.hpp"
#include "certified_precision.hpp"
#include "certified_series.hpp"

#include "approximation_context.hpp"
#include "certification_error.hpp"
#include "certified_constants.hpp"
#include "evaluation/evaluation_budget.hpp"
#include "mathematics/math_ids.hpp"
#include "mathematics/trigonometric_reduction.hpp"
#include "numeric/big_int.hpp"
#include "numeric/detail/binary_scale.hpp"
#include "numeric/rational_rounding.hpp"

#include <algorithm>
#include <limits>
#include <optional>
#include <stdexcept>
#include <utility>

namespace mmcal::approximation {
namespace {

using mathematics::FunctionId;
using mathematics::ReducedTrigAngle;
using numeric::BigFloat;
using numeric::BigInt;
using numeric::DecimalApproximation;
using numeric::Rational;
using numeric::RealNumber;

[[nodiscard]] Rational rational(std::int64_t numerator, std::int64_t denominator = 1) {
    return Rational{BigInt{numerator}, BigInt{denominator}};
}



[[nodiscard]] std::size_t nextGuardDigits(std::size_t guardDigits) {
    // guard桁数そのものを正しさの根拠にはしない。
    // 最終の10進丸めが区間両端で一致しなければ、作業precisionを増やして再試行する。
    const std::size_t growth = std::max<std::size_t>(8, guardDigits / 2);
    return checkedPrecisionAdd(guardDigits, growth, "Certified trigonometric precision is too large");
}

[[nodiscard]] BigFloat absoluteValue(const BigFloat& value) {
    return value.isNegative() ? -value : value;
}

[[nodiscard]] BigFloat absoluteUpperBound(const RealInterval& value) {
    const BigFloat lowerMagnitude = absoluteValue(value.lower());
    const BigFloat upperMagnitude = absoluteValue(value.upper());
    return lowerMagnitude > upperMagnitude ? lowerMagnitude : upperMagnitude;
}

[[nodiscard]] RealInterval symmetricInterval(const BigFloat& radius) {
    if (radius.isNegative())
        throw std::invalid_argument("Symmetric interval radius cannot be negative");
    return RealInterval{-radius, radius};
}

// Taylor の x^2 は非負なので，積の極値に必要な端点だけを外向きに計算する。
// 0 を跨ぐ区間も，左端と右端それぞれの符号で正しい組合せを選べる。
[[nodiscard]] RealInterval multiplyByNonnegativeInterval(
    const RealInterval& value, const RealInterval& nonnegative, std::size_t bits) {
    if (nonnegative.lower().isNegative())
        return multiply(value, nonnegative, bits);
    using numeric::RoundingMode;
    const BigFloat& scaleLower = value.lower().isNegative()
        ? nonnegative.upper() : nonnegative.lower();
    const BigFloat& scaleUpper = value.upper().isNegative()
        ? nonnegative.lower() : nonnegative.upper();
    return RealInterval{
        numeric::multiply(value.lower(), scaleLower, bits, RoundingMode::TowardNegative),
        numeric::multiply(value.upper(), scaleUpper, bits, RoundingMode::TowardPositive)};
}

// Taylor の分母は常に正。一般の区間除算の8回の演算を2回にできる。
[[nodiscard]] RealInterval divideByPositiveInterval(
    const RealInterval& value, const RealInterval& positive, std::size_t bits) {
    if (!positive.lower().isPositive())
        return divide(value, positive, bits);
    using numeric::RoundingMode;
    const BigFloat& divisorLower = value.lower().isNegative()
        ? positive.lower() : positive.upper();
    const BigFloat& divisorUpper = value.upper().isNegative()
        ? positive.upper() : positive.lower();
    return RealInterval{
        numeric::divide(value.lower(), divisorLower, bits, RoundingMode::TowardNegative),
        numeric::divide(value.upper(), divisorUpper, bits, RoundingMode::TowardPositive)};
}

struct TaylorSplit final {
    BigInt p{1};
    BigInt q{1};
    BigInt t{};
};

[[nodiscard]] TaylorSplit splitTaylor(
    const BigInt& numeratorSquared,
    const BigInt& denominatorSquared,
    std::uint64_t begin,
    std::uint64_t end,
    bool sine) {
    if (begin == end)
        return {};
    if (end == begin + 1) {
        evaluation::consumeEvaluationBudget(
            evaluation::EvaluationResource::CertifiedRefinement);
        const BigInt index = BigInt::fromUnsigned(begin) * BigInt{2};
        const BigInt q = denominatorSquared
            * (sine ? index : index - BigInt{1})
            * (sine ? index + BigInt{1} : index);
        return TaylorSplit{-numeratorSquared, q, -numeratorSquared};
    }
    const std::uint64_t middle = begin + (end - begin) / 2;
    const auto left = splitTaylor(numeratorSquared, denominatorSquared, begin, middle, sine);
    const auto right = splitTaylor(numeratorSquared, denominatorSquared, middle, end, sine);
    return TaylorSplit{left.p * right.p, left.q * right.q,
        left.t * right.q + left.p * right.t};
}

[[nodiscard]] CertifiedTrigEnclosure encloseSmallRationalTaylor(
    FunctionId function,
    const Rational& x,
    std::size_t precisionBits,
    bool cosineOffset = false) {
    const bool sine = function == FunctionId::Sin;
    std::size_t targetBits = checkedPrecisionAdd(
        precisionBits, 24, "Trigonometric precision is too large");
    // |x|を2の冪で抑える。階乗がこの冪を上回るため，
    // 中程度の厳密な引数ではPiによる引数の縮小をせずに二分分割法を使える。
    const Rational magnitude = x.numerator().isNegative() ? -x : x;
    const auto exponent = numeric::detail::floorLog2PositiveRatio(
        magnitude.numerator(), magnitude.denominator());
    if ((sine || cosineOffset) && exponent < 0) {
        const auto relativeBits = static_cast<std::size_t>(-(exponent + 1)) + 1;
        targetBits = checkedPrecisionAdd(targetBits, relativeBits,
            "Trigonometric relative precision is too large");
        if (cosineOffset)
            targetBits = checkedPrecisionAdd(targetBits, relativeBits,
                "Trigonometric relative precision is too large");
    }
    const auto magnitudeBits = magnitude <= rational(1) ? std::size_t{0}
        : checkedPrecisionAdd(static_cast<std::size_t>(exponent), 1,
            "Trigonometric magnitude is too large");
    const auto reductionBits = exponent >= -1 ? std::size_t{0}
        : static_cast<std::size_t>(-(exponent + 1));
    BigInt factorial = sine ? BigInt{6} : BigInt{2};
    std::uint64_t terms = 1;
    for (;;) {
        const auto degree = static_cast<std::size_t>(2 * terms + (sine ? 1 : 0));
        if (magnitudeBits && degree > std::numeric_limits<std::size_t>::max() / magnitudeBits)
            throw std::overflow_error("Trigonometric Taylor bound is too large");
        const auto target = checkedPrecisionAdd(targetBits + 1, degree * magnitudeBits,
            "Trigonometric Taylor bound is too large");
        if ((reductionBits && degree > target / reductionBits)
            || factorial.bitLength() > target - degree * reductionBits)
            break;
        evaluation::consumeEvaluationBudget(
            evaluation::EvaluationResource::CertifiedRefinement);
        if (terms >= (std::numeric_limits<std::uint64_t>::max() - 3) / 2)
            throw std::overflow_error("Trigonometric Taylor index is too large");
        const auto next = 2 * terms + (sine ? 2 : 1);
        factorial *= BigInt::fromUnsigned(next) * BigInt::fromUnsigned(next + 1);
        ++terms;
    }
    const BigInt numeratorSquared = x.numerator() * x.numerator();
    const BigInt denominatorSquared = x.denominator() * x.denominator();
    const auto split = splitTaylor(numeratorSquared, denominatorSquared, 1, terms, sine);
    const auto index = BigInt::fromUnsigned(terms) * BigInt{2};
    const BigInt initialNumerator = sine ? x.numerator() : BigInt{1};
    const BigInt initialDenominator = sine ? x.denominator() : BigInt{1};
    const auto bits = checkedPrecisionAdd(
        precisionBits, 8, "Trigonometric precision is too large");
    // P/Qは約分する必要がない。厳密な整数を方向付きで除算し，
    // 二分分割した分子と階乗の長い最大公約数計算を避ける。
    const auto partial = series::integerRatio(
        (cosineOffset ? split.t : split.q + split.t) * initialNumerator,
        split.q * initialDenominator, bits);
    const auto next = series::integerRatio(-split.p * numeratorSquared * initialNumerator,
        split.q * denominatorSquared * initialDenominator
            * (sine ? index : index - BigInt{1})
            * (sine ? index + BigInt{1} : index), bits);
    const auto adjacent = add(partial, next, bits);
    return CertifiedTrigEnclosure{
        hull(partial, adjacent).roundedOutward(precisionBits),
        static_cast<std::size_t>(terms), precisionBits};
}

struct DyadicSinCos final {
    RealInterval sine;
    RealInterval cosine;
    std::size_t termsUsed = 0;
};

[[nodiscard]] DyadicSinCos encloseDyadicSinCos(
    const Rational& x, std::size_t precisionBits) {
    const auto workBits = checkedPrecisionAdd(precisionBits, 32,
        "Trigonometric bit-burst precision is too large");
    auto sine = RealInterval::fromRational(rational(0), workBits);
    auto cosine = RealInterval::fromRational(rational(1), workBits);
    std::size_t terms = 0;
    series::dyadicChunks(series::exactDyadic(x), [&](const auto&, const auto&, const auto& delta) {
        const auto exactDelta = delta.toRational();
        const auto magnitude = exactDelta.numerator().isNegative() ? -exactDelta : exactDelta;
        const auto exponent = numeric::detail::floorLog2PositiveRatio(
            magnitude.numerator(), magnitude.denominator());
        const auto reduction = exponent >= -1 ? std::size_t{0}
            : static_cast<std::size_t>(-(exponent + 1));
        // sin(delta)=O(delta)，cos(delta)-1=O(delta^2)を使う。微小な補正を全相対精度で計算せず，
        // 共通の絶対誤差に必要な相対ビット数を各厳密な増分へ割り当てる。
        const auto available = workBits - 32;
        const auto sineReduction = std::min(available, reduction);
        const auto cosineReduction = reduction > available / 2 ? available : 2 * reduction;
        const auto s = encloseSmallRationalTaylor(FunctionId::Sin, exactDelta,
            checkedPrecisionAdd(workBits - sineReduction, 16,
                "Trigonometric increment precision is too large"));
        const auto c = encloseSmallRationalTaylor(FunctionId::Cos, exactDelta,
            checkedPrecisionAdd(workBits - cosineReduction, 16,
                "Trigonometric increment precision is too large"), true);
        const auto nextSine = add(sine,
            add(multiply(sine, c.interval, workBits),
                multiply(cosine, s.interval, workBits), workBits), workBits);
        const auto nextCosine = add(cosine,
            subtract(multiply(cosine, c.interval, workBits),
                multiply(sine, s.interval, workBits), workBits), workBits);
        sine = nextSine;
        cosine = nextCosine;
        terms = checkedPrecisionAdd(terms, checkedPrecisionAdd(s.termsUsed, c.termsUsed,
            "Trigonometric term count is too large"), "Trigonometric term count is too large");
    });
    return {sine.roundedOutward(precisionBits), cosine.roundedOutward(precisionBits), terms};
}

[[nodiscard]] CertifiedTrigEnclosure encloseDyadicTaylor(
    FunctionId function, const Rational& x, std::size_t precisionBits) {
    const auto pair = encloseDyadicSinCos(x, precisionBits);
    return {function == FunctionId::Sin ? pair.sine : pair.cosine, pair.termsUsed, precisionBits};
}

[[nodiscard]] CertifiedTrigEnclosure encloseTaylorPoint(
    FunctionId function,
    const Rational& x,
    std::size_t precisionBits) {
    if (precisionBits == 0)
        throw std::invalid_argument("Trigonometric precision must be at least one bit");
    if (function != FunctionId::Sin && function != FunctionId::Cos)
        throw std::invalid_argument("Taylor trigonometric backend supports sin/cos only");

    const Rational magnitude = x.numerator().isNegative() ? -x : x;
    // 短い有理数の演算項なら，二分分割した整数の大きさを要求精度に比例させられる。
    // 分母が巨大な二進有理数の中心は，分母のm乗を作らず，計算量を制限した区間経路で扱う。
    if (precisionBits >= 1024 && !x.isZero() && magnitude <= rational(64)
        && series::boundedExactOperand(x))
        return encloseSmallRationalTaylor(function, x, precisionBits);
    if (precisionBits >= 1024 && !x.isZero() && magnitude <= rational(64) && series::isDyadic(x))
        return encloseDyadicTaylor(function, x, precisionBits);

    // -------------------------------------------------------------------------
    // なぜBigFloatでTaylorを回してもcertifiedなのか
    // -------------------------------------------------------------------------
    // 以前はTaylorの各項と部分和を巨大なRationalとして完全exactに保持していた。
    // 証明は非常に分かりやすい一方、1000桁級では分母・分子が急激に巨大化する。
    // ここでは同じ数学的証明を RealInterval + directed rounding へ移す。

    // 各 `term` と `sum` は単一BigFloatではなく区間である。乗算・除算・加算のたびに
    // lowerを -infinity、upperを +infinity へ丸めるので、真のTaylor項と真の部分和は常にその区間内に残る。
    // したがって途中丸めが何回起きても「真値を落とさない」。

    // sin:
    //   t_0 = x
    //   t_(k+1) = -t_k*x^2 / ((2k+2)(2k+3))

    // cos:
    //   t_0 = 1
    //   t_(k+1) = -t_k*x^2 / ((2k+1)(2k+2))

    // TaylorのLagrange剰余について、sin/cosの任意階導関数の絶対値は実数全体で<=1。
    // よって現在の部分和の次のexact項を T とすれば

    //   |remainder| <= |T|

    // が成立する。`nextTerm` interval はそのexact Tを必ず含むので、区間両端の絶対値の大きい方 B は必ず |T| 以上である。
    // 従って

    //   sum + [-B, +B]

    // は、BigFloat丸め誤差とTaylor打切り誤差の両方を含んだcertified enclosureになる。

    // 「nextTermが表示上0になった」「前回値から変わらない」といったmachine-float的な停止条件は一切使わない。
    const std::size_t workBits = checkedPrecisionAdd(
        precisionBits, 32, "Trigonometric working precision is too large");
    const std::size_t thresholdBits = checkedPrecisionAdd(
        precisionBits, 16, "Trigonometric precision is too large");

    // xはRationalだが、RealInterval::fromRationalが外向きに囲うので、dyadicでなくても入力の真値は失われない。
    // 現在の呼出経路ではPi区間の中点などdyadicが主である。
    const RealInterval xInterval = RealInterval::fromRational(x, workBits);
    const RealInterval xSquared = multiply(xInterval, xInterval, workBits);
    const BigFloat threshold = RealInterval::fromRational(
        binaryPrecisionThreshold(thresholdBits), workBits).upper();

    RealInterval term = function == FunctionId::Sin
        ? xInterval
        : RealInterval::fromRational(rational(1), workBits);
    RealInterval sum = term;

    BigInt firstFactor = function == FunctionId::Sin ? BigInt{2} : BigInt{1};
    BigInt secondFactor = function == FunctionId::Sin ? BigInt{3} : BigInt{2};
    std::size_t termsUsed = 1;

    for (;;) {
        evaluation::consumeEvaluationBudget(
            evaluation::EvaluationResource::CertifiedRefinement);
        BigInt denominatorValue = firstFactor * secondFactor;
        // 整数分母をこのprecisionでexactに保持できる間は，Rationalから両端を
        // 二度除算して作る必要がない。巨大分母のみ従来の外向き区間を使う。
        const RealInterval denominator = denominatorValue.bitLength() <= workBits
            ? RealInterval::point(BigFloat::fromBigInt(denominatorValue, workBits))
            : RealInterval::fromRational(Rational{std::move(denominatorValue)}, workBits);

        RealInterval nextTerm = divideByPositiveInterval(
            multiplyByNonnegativeInterval(term, xSquared, workBits),
            denominator, workBits);
        nextTerm = negate(nextTerm);

        // exactな次項はnextTerm区間内にある。従ってこのBはTaylor剰余の安全な上界。
        const BigFloat remainderBound = absoluteUpperBound(nextTerm);
        if (remainderBound <= threshold) {
            RealInterval enclosure = add(
                sum, symmetricInterval(remainderBound), workBits);
            return CertifiedTrigEnclosure{
                enclosure.roundedOutward(precisionBits),
                termsUsed,
                precisionBits
            };
        }

        sum = add(sum, nextTerm, workBits);
        term = std::move(nextTerm);
        if (termsUsed != std::numeric_limits<std::size_t>::max())
            ++termsUsed;

        firstFactor += BigInt{2};
        secondFactor += BigInt{2};
    }
}

[[nodiscard]] CertifiedTrigEnclosure encloseFunctionAtRadianInterval(
    FunctionId function,
    const RealInterval& radians,
    std::size_t precisionBits) {
    // Degree/Grad -> radian変換ではPiがintervalなので、入力角度も [a,b] になる。
    // 同じ不確定xをinterval Taylorへ直接何度も掛けるとdependency problemで区間が膨らむ。
    // そこで中点cだけをTaylorで評価し、入力区間半径rの影響は解析的に別途足す。

    //   |sin'(x)| = |cos(x)| <= 1
    //   |cos'(x)| = |sin(x)| <= 1

    // Mean Value Theoremより sin/cosはいずれも実数全体で1-Lipschitz:

    //   |f(x)-f(c)| <= |x-c|

    // x in [a,b], c=(a+b)/2, r=(b-a)/2 なら、f(c)のcertified intervalを
    // [-r,+r]だけ拡張すれば、単調性や象限境界を仮定せずf([a,b])を必ず包含できる。
    // 区間幅が要求精度より十分狭いなら，左端のexactなdyadicだけをTaylorで評価する。
    // sin/cosは1-Lipschitzなので，入力区間幅を外向きに丸めた値だけ両側へ
    // 広げれば中点をRationalで構成しなくても包含を保てる。
    const std::size_t narrowBits = checkedPrecisionAdd(
        precisionBits, 16, "Trigonometric interval precision is too large");
    if (narrowBits <= static_cast<std::size_t>(
            std::numeric_limits<BigFloat::exponent_type>::max())) {
        const BigFloat width = numeric::subtract(
            radians.upper(), radians.lower(), narrowBits,
            numeric::RoundingMode::TowardPositive);
        const BigFloat threshold = BigFloat::fromDyadic(
            BigInt{1}, -static_cast<BigFloat::exponent_type>(narrowBits), narrowBits);
        if (width <= threshold) {
            CertifiedTrigEnclosure point = encloseTaylorPoint(
                function, radians.lower().toRational(), narrowBits);
            const RealInterval expanded = add(
                point.interval, symmetricInterval(width), narrowBits);
            return CertifiedTrigEnclosure{
                expanded.roundedOutward(precisionBits), point.termsUsed, precisionBits};
        }
    }

    const Rational lower = radians.lower().toRational();
    const Rational upper = radians.upper().toRational();
    const Rational center = (lower + upper) / rational(2);
    const Rational radius = (upper - lower) / rational(2);

    const std::size_t innerBits = checkedPrecisionAdd(
        precisionBits, 16, "Trigonometric interval precision is too large");
    CertifiedTrigEnclosure point = encloseTaylorPoint(function, center, innerBits);
    const RealInterval radiusInterval = RealInterval::fromRational(radius, innerBits);
    const BigFloat radiusUpper = radiusInterval.upper();
    RealInterval expanded = add(
        point.interval,
        symmetricInterval(radiusUpper),
        innerBits);

    return CertifiedTrigEnclosure{
        expanded.roundedOutward(precisionBits),
        point.termsUsed,
        precisionBits
    };
}

[[nodiscard]] CertifiedTrigEnclosure tangentQuotient(
    const RealInterval& radians,
    std::size_t precisionBits) {
    const std::size_t workBits = checkedPrecisionAdd(
        precisionBits, 24, "Tangent working precision is too large");
    const CertifiedTrigEnclosure sine = encloseFunctionAtRadianInterval(
        FunctionId::Sin, radians, workBits);
    const CertifiedTrigEnclosure cosine = encloseFunctionAtRadianInterval(
        FunctionId::Cos, radians, workBits);

    if (cosine.interval.containsZero())
        throw PrecisionInsufficient{
            "Tangent denominator cannot yet be proven nonzero"};

    return CertifiedTrigEnclosure{
        approximation::divide(sine.interval, cosine.interval, workBits)
            .roundedOutward(precisionBits),
        checkedPrecisionAdd(
            sine.termsUsed, cosine.termsUsed, "Tangent Taylor term count overflow"),
        precisionBits
    };
}

[[nodiscard]] unsigned quadrantModuloFour(const BigInt& value) {
    BigInt remainder = value % BigInt{4};
    if (remainder.isNegative())
        remainder += BigInt{4};
    if (remainder == BigInt{0}) return 0;
    if (remainder == BigInt{1}) return 1;
    if (remainder == BigInt{2}) return 2;
    return 3;
}

struct ReducedRadianInterval final {
    RealInterval remainder;
    unsigned quadrant = 0;
    std::size_t piTermsUsed = 0;
};

[[nodiscard]] ReducedRadianInterval reduceRadianArgument(
    const Rational& argument,
    std::size_t precisionBits) {
    if (argument.isZero()) {
        return ReducedRadianInterval{
            RealInterval::fromRational(argument, precisionBits), 0, 0};
    }

    // Payne-Hanek型に、x/(Pi/2) の最近整数kを保証区間から一意に確定する。
    // Rational x自体はexactなので、必要なPi精度は概ね|x|のbinary exponent + 出力精度。
    // 先にその分だけguardを積むことで、10^6等を低精度Piから何度も試す無駄を避ける。
    const Rational magnitude = argument.numerator().isNegative() ? -argument : argument;
    const auto binaryExponent = numeric::detail::floorLog2PositiveRatio(
        magnitude.numerator(), magnitude.denominator());
    const std::size_t magnitudeBits = binaryExponent > 0
        ? static_cast<std::size_t>(binaryExponent)
        : 0;
    std::size_t reductionBits = checkedPrecisionAdd(
        precisionBits, 40, "Trigonometric reduction precision is too large");
    reductionBits = checkedPrecisionAdd(
        reductionBits, magnitudeBits, "Trigonometric reduction precision is too large");

    for (;;) {
        evaluation::consumeEvaluationBudget(
            evaluation::EvaluationResource::CertifiedRefinement);
        const CertifiedConstantResult pi = enclosePi(reductionBits);
        const RealInterval x = RealInterval::fromRational(argument, reductionBits);
        // 外向きの除算で，全精度のPiと厳密な入力の最大公約数を求めずに同じ最近整数を証明する。
        // 引数の縮小を受け入れる前に，丸めた商の両端点から同じ象限が定まることを確認する。
        const RealInterval quotient = divide(multiply(x,
            RealInterval::fromRational(rational(2), reductionBits), reductionBits),
            pi.interval, reductionBits);
        const Rational half = rational(1, 2);
        const BigInt lowerNearest = numeric::floorToInteger(quotient.lower().toRational() + half);
        const BigInt upperNearest = numeric::floorToInteger(quotient.upper().toRational() + half);
        if (lowerNearest != upperNearest) {
            const std::size_t growth = std::max<std::size_t>(32, reductionBits / 2);
            reductionBits = checkedPrecisionAdd(
                reductionBits, growth, "Trigonometric reduction precision is too large");
            continue;
        }

        const BigInt k = lowerNearest;
        const RealInterval halfPi = multiply(
            pi.interval,
            RealInterval::fromRational(half, reductionBits),
            reductionBits);
        const RealInterval kInterval = RealInterval::fromRational(
            Rational{k}, reductionBits);
        const RealInterval multiple = multiply(halfPi, kInterval, reductionBits);
        const RealInterval remainder = subtract(x, multiple, reductionBits);

        return ReducedRadianInterval{
            remainder, quadrantModuloFour(k), pi.termsUsed};
    }
}

[[nodiscard]] std::size_t rationalMagnitudeBits(const Rational& value) {
    if (value.isZero())
        return 0;
    const Rational magnitude = value.numerator().isNegative() ? -value : value;
    const auto exponent = numeric::detail::floorLog2PositiveRatio(
        magnitude.numerator(), magnitude.denominator());
    return exponent > 0 ? static_cast<std::size_t>(exponent) : 0;
}

[[nodiscard]] ReducedRadianInterval reduceRadianInterval(
    const RealInterval& argument,
    std::size_t precisionBits) {
    const Rational lower = argument.lower().toRational();
    const Rational upper = argument.upper().toRational();
    const std::size_t magnitudeBits = std::max(
        rationalMagnitudeBits(lower), rationalMagnitudeBits(upper));

    std::size_t reductionBits = checkedPrecisionAdd(
        precisionBits, 40, "Trigonometric reduction precision is too large");
    reductionBits = checkedPrecisionAdd(
        reductionBits, magnitudeBits, "Trigonometric reduction precision is too large");

    const CertifiedConstantResult pi = enclosePi(reductionBits);
    const RealInterval x = argument.roundedOutward(reductionBits);
    const RealInterval quotient = divide(multiply(x,
        RealInterval::fromRational(rational(2), reductionBits), reductionBits),
        pi.interval, reductionBits);
    const Rational half = rational(1, 2);
    const BigInt lowerNearest = numeric::floorToInteger(quotient.lower().toRational() + half);
    const BigInt upperNearest = numeric::floorToInteger(quotient.upper().toRational() + half);
    if (lowerNearest != upperNearest) {
        // 入力区間自体がPi/4境界を跨ぐ可能性がある。ここで勝手に象限を選ばず、
        // callerにworking precisionを上げて元式の区間を狭めてもらう。
        throw PrecisionInsufficient{
            "Trigonometric argument interval does not yet determine one quadrant"};
    }

    const BigInt k = lowerNearest;
    const RealInterval halfPi = multiply(
        pi.interval,
        RealInterval::fromRational(half, reductionBits),
        reductionBits);
    const RealInterval kInterval = RealInterval::fromRational(
        Rational{k}, reductionBits);
    const RealInterval remainder = subtract(
        x, multiply(halfPi, kInterval, reductionBits), reductionBits);

    return ReducedRadianInterval{
        remainder, quadrantModuloFour(k), pi.termsUsed};
}

[[nodiscard]] CertifiedTrigEnclosure mapReducedSinCos(
    FunctionId function,
    const ReducedRadianInterval& reduced,
    std::size_t precisionBits) {
    FunctionId baseFunction = FunctionId::Sin;
    bool negative = false;

    if (function == FunctionId::Sin) {
        switch (reduced.quadrant) {
        case 0: baseFunction = FunctionId::Sin; negative = false; break;
        case 1: baseFunction = FunctionId::Cos; negative = false; break;
        case 2: baseFunction = FunctionId::Sin; negative = true; break;
        default: baseFunction = FunctionId::Cos; negative = true; break;
        }
    }
    else {
        switch (reduced.quadrant) {
        case 0: baseFunction = FunctionId::Cos; negative = false; break;
        case 1: baseFunction = FunctionId::Sin; negative = true; break;
        case 2: baseFunction = FunctionId::Cos; negative = true; break;
        default: baseFunction = FunctionId::Sin; negative = false; break;
        }
    }

    CertifiedTrigEnclosure result = encloseFunctionAtRadianInterval(
        baseFunction, reduced.remainder, precisionBits);
    result.termsUsed = checkedPrecisionAdd(
        result.termsUsed,
        reduced.piTermsUsed,
        "Trigonometric term count overflow");
    if (negative)
        result.interval = negate(result.interval);
    return result;
}

[[nodiscard]] CertifiedTrigEnclosure encloseReducedRadian(
    FunctionId function,
    const Rational& argument,
    std::size_t precisionBits) {
    if (argument.isZero()) {
        if (function == FunctionId::Sin || function == FunctionId::Tan)
            return encloseTaylorPoint(FunctionId::Sin, argument, precisionBits);
        return encloseTaylorPoint(FunctionId::Cos, argument, precisionBits);
    }

    // |x|<=1では交代Taylor級数の剰余評価が安全であり，
    // 小さい厳密な有理数を全精度のPiで縮小した中心へ変える必要がない。
    const Rational magnitude = argument.numerator().isNegative() ? -argument : argument;
    if (magnitude <= rational(1) || (precisionBits >= 1024
            && magnitude <= rational(64)
            && ((argument.numerator().abs().bitLength() <= 16
                    && argument.denominator().bitLength() <= 16) || series::isDyadic(argument)))) {
        if (function == FunctionId::Sin || function == FunctionId::Cos)
            return encloseTaylorPoint(function, argument, precisionBits);
        const std::size_t workBits = checkedPrecisionAdd(
            precisionBits, 24, "Tangent working precision is too large");
        const CertifiedTrigEnclosure sine = encloseTaylorPoint(
            FunctionId::Sin, argument, workBits);
        const CertifiedTrigEnclosure cosine = encloseTaylorPoint(
            FunctionId::Cos, argument, workBits);
        if (cosine.interval.containsZero())
            throw PrecisionInsufficient{"Tangent denominator cannot yet be proven nonzero"};
        return CertifiedTrigEnclosure{
            approximation::divide(sine.interval, cosine.interval, workBits)
                .roundedOutward(precisionBits),
            checkedPrecisionAdd(sine.termsUsed, cosine.termsUsed,
                "Tangent Taylor term count overflow"),
            precisionBits};
    }

    const ReducedRadianInterval reduced = reduceRadianArgument(argument, precisionBits);
    if (function == FunctionId::Sin || function == FunctionId::Cos)
        return mapReducedSinCos(function, reduced, precisionBits);

    const std::size_t workBits = checkedPrecisionAdd(
        precisionBits, 24, "Tangent working precision is too large");
    const CertifiedTrigEnclosure sine = mapReducedSinCos(
        FunctionId::Sin, reduced, workBits);
    const CertifiedTrigEnclosure cosine = mapReducedSinCos(
        FunctionId::Cos, reduced, workBits);
    if (cosine.interval.containsZero())
        throw PrecisionInsufficient{"Tangent denominator cannot yet be proven nonzero"};

    return CertifiedTrigEnclosure{
        approximation::divide(sine.interval, cosine.interval, workBits)
            .roundedOutward(precisionBits),
        checkedPrecisionAdd(
            sine.termsUsed, cosine.termsUsed,
            "Tangent Taylor term count overflow"),
        precisionBits};
}

[[nodiscard]] CertifiedTrigEnclosure encloseTurns(
    FunctionId function,
    const Rational& turns,
    std::size_t precisionBits) {
    if (precisionBits == 0)
        throw std::invalid_argument("Trigonometric precision must be at least one bit");

    // 周期と象限はPiを近似する前にexactなRational turn上で処理する。
    // 例えば 1000000000000000001 Deg のような巨大Degreeでも、まず整数剰余だけで周期を除去できる。
    // これは巨大radian値から近似Piを何回引くか推測するより強い。
    const ReducedTrigAngle reduced = mathematics::reduceTrigTurns(function, turns);

    // tanのreference=1/4 turnはexact pole。区間精度不足とは区別して確定できる。
    if (function == FunctionId::Tan && reduced.referenceTurns == rational(1, 4))
        throw std::domain_error("tan is undefined where cos is zero");

    // referenceTurnsは[0,1/4]なので、対応radianは 2*t*Pi。Piもscaleもintervalとして外向き演算し、角度変換そのものの誤差も包含する。
    const CertifiedConstantResult pi = enclosePi(precisionBits);
    const Rational scale = reduced.referenceTurns * rational(2);
    const RealInterval scaleInterval = RealInterval::fromRational(scale, precisionBits);
    const RealInterval radians = multiply(pi.interval, scaleInterval, precisionBits);

    CertifiedTrigEnclosure result = function == FunctionId::Tan
        ? tangentQuotient(radians, precisionBits)
        : encloseFunctionAtRadianInterval(function, radians, precisionBits);
    result.termsUsed += pi.termsUsed;
    if (reduced.negative)
        result.interval = negate(result.interval);
    return result;
}

[[nodiscard]] std::optional<DecimalApproximation> tryCertifiedDecimal(
    const RealInterval& interval,
    std::size_t fractionalDigits) {
    return DecimalApproximation::fromCertifiedInterval(
        interval.lower().toRational(),
        interval.upper().toRational(),
        fractionalDigits);
}

template <class Encloser>
[[nodiscard]] CertifiedTrigResult approximateWithRetry(
    Encloser&& encloser,
    std::size_t fractionalDigits) {
    if (fractionalDigits == 0)
        throw std::invalid_argument("Trigonometric precision must be greater than zero");

    ApproximationContext context{fractionalDigits};
    for (;;) {
        evaluation::consumeEvaluationBudget(
            evaluation::EvaluationResource::CertifiedRefinement);
        try {
            const CertifiedTrigEnclosure enclosure = encloser(context.workingBinaryBits());
            if (const auto decimal = tryCertifiedDecimal(enclosure.interval, fractionalDigits))
                return CertifiedTrigResult{*decimal, enclosure.termsUsed};
        }
        catch (const PrecisionInsufficient&) {
            // 現precisionではcosの非零性をまだ証明できないだけなので再試行する。
        }

        // 最終的な収束条件は「区間両端を要求桁へ丸めた結果が同一」であること。
        // 一致しなければ、丸め境界を跨いでいる可能性がまだ残るためprecisionを増やす。
        context.setGuardDigits(nextGuardDigits(context.guardDigits()));
    }
}

[[nodiscard]] CertifiedTrigEnclosure encloseRealSinCosInterval(
    FunctionId function,
    const RealInterval& argument,
    std::size_t precisionBits) {
    if (precisionBits == 0)
        throw std::invalid_argument("Trigonometric precision must be at least one bit");
    if (argument.isPoint())
        return encloseReducedRadian(function, argument.lower().toRational(), precisionBits);

    const Rational lower = argument.lower().toRational();
    const Rational upper = argument.upper().toRational();
    // 求積の実区間はprecisionを上げても狭まらない。全実軸の値域を
    // 保証して導函数の剰余上界へ渡し，必要な細分化は求積器が担当する。
    if (upper - lower >= rational(2))
        return {RealInterval::fromRationalBounds(rational(-1), rational(1), precisionBits),
            0, precisionBits};
    if ((lower >= rational(-4) && upper <= rational(4))
        || (precisionBits >= 1024 && lower >= rational(-64) && upper <= rational(64)))
        return encloseFunctionAtRadianInterval(function, argument, precisionBits);

    try {
        return mapReducedSinCos(function, reduceRadianInterval(argument, precisionBits), precisionBits);
    }
    catch (const PrecisionInsufficient&) {
        // 象限境界を跨ぐ短い区間にもsin/cosは連続で1-Lipschitzである。
        // exactな中点だけを縮約し，入力半径を足してから既知の値域へ交差する。
        const auto bits = checkedPrecisionAdd(precisionBits, 16,
            "Trigonometric interval precision is too large");
        auto point = encloseReducedRadian(function, (lower + upper) / rational(2), bits);
        const auto radius = RealInterval::fromRational((upper - lower) / rational(2), bits);
        const auto expanded = add(point.interval, symmetricInterval(radius.upper()), bits);
        const auto lo = std::max(rational(-1), expanded.lower().toRational());
        const auto hi = std::min(rational(1), expanded.upper().toRational());
        return {RealInterval::fromRationalBounds(lo, hi, precisionBits), point.termsUsed, precisionBits};
    }
}

} // namespace

CertifiedTrigEnclosure encloseSinRadian(
    const Rational& argument,
    std::size_t precisionBits) {
    /*
    旧実装:
        return encloseTaylorPoint(FunctionId::Sin, argument, precisionBits);

    巨大な生radian値をそのままTaylorへ渡すと必要項数が|x|に比例して爆発する。
    Pi/2の最近整数倍をcertifiedに除去し、[-Pi/4,Pi/4]近傍へ落としてから評価する。
    */
    return encloseReducedRadian(FunctionId::Sin, argument, precisionBits);
}

CertifiedTrigEnclosure encloseCosRadian(
    const Rational& argument,
    std::size_t precisionBits) {
    /* 旧実装: return encloseTaylorPoint(FunctionId::Cos, argument, precisionBits); */
    return encloseReducedRadian(FunctionId::Cos, argument, precisionBits);
}

CertifiedTrigEnclosure encloseTanRadian(
    const Rational& argument,
    std::size_t precisionBits) {
    /*
    旧実装では巨大radian intervalを直接sin/cos Taylorへ渡していた。
    reduction後の同じ小区間からsin/cosを作り、pole判定を保ったまま商を取る。
    */
    return encloseReducedRadian(FunctionId::Tan, argument, precisionBits);
}

CertifiedTrigEnclosure encloseSinRadianInterval(
    const RealInterval& argument,
    std::size_t precisionBits) {
    return encloseRealSinCosInterval(FunctionId::Sin, argument, precisionBits);
}

CertifiedTrigEnclosure encloseCosRadianInterval(
    const RealInterval& argument,
    std::size_t precisionBits) {
    return encloseRealSinCosInterval(FunctionId::Cos, argument, precisionBits);
}

CertifiedTrigEnclosure encloseTanRadianInterval(
    const RealInterval& argument,
    std::size_t precisionBits) {
    if (argument.isPoint())
        return encloseReducedRadian(
            FunctionId::Tan, argument.lower().toRational(), precisionBits);

    const Rational lower = argument.lower().toRational();
    const Rational upper = argument.upper().toRational();
    if ((lower >= rational(-4) && upper <= rational(4))
        || (precisionBits >= 1024 && lower >= rational(-64) && upper <= rational(64)))
        return tangentQuotient(argument, precisionBits);

    const ReducedRadianInterval reduced = reduceRadianInterval(argument, precisionBits);
    const std::size_t workBits = checkedPrecisionAdd(
        precisionBits, 24, "Tangent working precision is too large");
    const CertifiedTrigEnclosure sine = mapReducedSinCos(
        FunctionId::Sin, reduced, workBits);
    const CertifiedTrigEnclosure cosine = mapReducedSinCos(
        FunctionId::Cos, reduced, workBits);
    if (cosine.interval.containsZero())
        throw PrecisionInsufficient{"Tangent denominator cannot yet be proven nonzero"};
    return CertifiedTrigEnclosure{
        approximation::divide(sine.interval, cosine.interval, workBits)
            .roundedOutward(precisionBits),
        checkedPrecisionAdd(sine.termsUsed, cosine.termsUsed, "Tangent Taylor term count overflow"),
        precisionBits};
}

std::pair<RealInterval, RealInterval> encloseSinCosRadianInterval(
    const RealInterval& argument, std::size_t precisionBits) {
    if (!argument.isPoint()
        && argument.upper().toRational() - argument.lower().toRational() >= rational(2)) {
        const auto range = encloseRealSinCosInterval(FunctionId::Sin, argument, precisionBits).interval;
        return {range, range};
    }
    if (precisionBits >= 1024) {
        const Rational lower = argument.lower().toRational();
        const Rational upper = argument.upper().toRational();
        if (lower >= rational(-64) && upper <= rational(64)) {
            const auto bits = checkedPrecisionAdd(precisionBits, 32,
                "Trigonometric pair precision is too large");
            const Rational center = (lower + upper) / rational(2);
            const Rational radius = (upper - lower) / rational(2);
            const bool small = center.numerator().abs().bitLength() <= 16
                && center.denominator().bitLength() <= 16;
            const auto pair = small ? DyadicSinCos{
                encloseTaylorPoint(FunctionId::Sin, center, bits).interval,
                encloseTaylorPoint(FunctionId::Cos, center, bits).interval, 0}
                : encloseDyadicSinCos(center, bits);
            const auto error = symmetricInterval(RealInterval::fromRational(radius, bits).upper());
            return {add(pair.sine, error, bits).roundedOutward(precisionBits),
                add(pair.cosine, error, bits).roundedOutward(precisionBits)};
        }
    }

    if (argument.isPoint()) {
        const Rational radians = argument.lower().toRational();
        const Rational magnitude = radians.numerator().isNegative() ? -radians : radians;
        if (magnitude <= rational(3, 4))
            return {encloseTaylorPoint(FunctionId::Sin, radians, precisionBits).interval,
                    encloseTaylorPoint(FunctionId::Cos, radians, precisionBits).interval};

        const ReducedRadianInterval reduced = reduceRadianArgument(radians, precisionBits);
        return {mapReducedSinCos(FunctionId::Sin, reduced, precisionBits).interval,
                mapReducedSinCos(FunctionId::Cos, reduced, precisionBits).interval};
    }

    const Rational lower = argument.lower().toRational();
    const Rational upper = argument.upper().toRational();
    if ((lower >= rational(-4) && upper <= rational(4))
        || (precisionBits >= 1024 && lower >= rational(-64) && upper <= rational(64)))
        return {encloseFunctionAtRadianInterval(FunctionId::Sin, argument, precisionBits).interval,
                encloseFunctionAtRadianInterval(FunctionId::Cos, argument, precisionBits).interval};

    try {
        const ReducedRadianInterval reduced = reduceRadianInterval(argument, precisionBits);
        return {mapReducedSinCos(FunctionId::Sin, reduced, precisionBits).interval,
                mapReducedSinCos(FunctionId::Cos, reduced, precisionBits).interval};
    }
    catch (const PrecisionInsufficient&) {
        return {encloseRealSinCosInterval(FunctionId::Sin, argument, precisionBits).interval,
                encloseRealSinCosInterval(FunctionId::Cos, argument, precisionBits).interval};
    }
}

CertifiedTrigEnclosure encloseSinTurns(
    const Rational& turns,
    std::size_t precisionBits) {
    return encloseTurns(FunctionId::Sin, turns, precisionBits);
}

CertifiedTrigEnclosure encloseCosTurns(
    const Rational& turns,
    std::size_t precisionBits) {
    return encloseTurns(FunctionId::Cos, turns, precisionBits);
}

CertifiedTrigEnclosure encloseTanTurns(
    const Rational& turns,
    std::size_t precisionBits) {
    return encloseTurns(FunctionId::Tan, turns, precisionBits);
}

CertifiedTrigResult approximateSin(
    const RealNumber& argument,
    std::size_t fractionalDigits) {
    const Rational radians = argument.toRational();
    return approximateWithRetry(
        [&](std::size_t bits) { return encloseSinRadian(radians, bits); },
        fractionalDigits);
}

CertifiedTrigResult approximateCos(
    const RealNumber& argument,
    std::size_t fractionalDigits) {
    const Rational radians = argument.toRational();
    return approximateWithRetry(
        [&](std::size_t bits) { return encloseCosRadian(radians, bits); },
        fractionalDigits);
}

CertifiedTrigResult approximateTan(
    const RealNumber& argument,
    std::size_t fractionalDigits) {
    const Rational radians = argument.toRational();
    return approximateWithRetry(
        [&](std::size_t bits) { return encloseTanRadian(radians, bits); },
        fractionalDigits);
}

CertifiedTrigResult approximateSinTurns(
    const Rational& turns,
    std::size_t fractionalDigits) {
    return approximateWithRetry(
        [&](std::size_t bits) { return encloseSinTurns(turns, bits); },
        fractionalDigits);
}

CertifiedTrigResult approximateCosTurns(
    const Rational& turns,
    std::size_t fractionalDigits) {
    return approximateWithRetry(
        [&](std::size_t bits) { return encloseCosTurns(turns, bits); },
        fractionalDigits);
}

CertifiedTrigResult approximateTanTurns(
    const Rational& turns,
    std::size_t fractionalDigits) {
    return approximateWithRetry(
        [&](std::size_t bits) { return encloseTanTurns(turns, bits); },
        fractionalDigits);
}

} // namespace mmcal::approximation
