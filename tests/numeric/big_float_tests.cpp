// Regression tests for big float.
#include "big_float_tests.hpp"

#include "numeric/big_float.hpp"
#include "numeric/rounding_mode.hpp"
#include "test_framework.hpp"

#include <stdexcept>
#include <string>

namespace mmcal::tests {
namespace {

using numeric::BigFloat;
using numeric::BigInt;
using numeric::Rational;
using numeric::RoundingMode;

Rational rational(std::int64_t numerator, std::int64_t denominator = 1) {
    return Rational{BigInt{numerator}, BigInt{denominator}};
}

void expectRational(
    TestRunner& tests,
    const BigFloat& value,
    const Rational& expected,
    std::string_view name) {
    tests.expectEqual(value.toRational().toString(), expected.toString(), name);
}

void testConstructionAndNormalization(TestRunner& tests) {
    const BigFloat zero;
    tests.expect(zero.isZero(), "BigFloat: default value is zero");
    tests.expectEqual(zero.exponent(), BigFloat::exponent_type{0},
        "BigFloat: zero has canonical exponent");

    const auto normalized = BigFloat::fromDyadic(BigInt{12}, -3, 16);
    tests.expectEqual(normalized.significand().toString(), std::string{"3"},
        "BigFloat: removes powers of two from significand");
    tests.expectEqual(normalized.exponent(), BigFloat::exponent_type{-1},
        "BigFloat: normalization transfers powers of two to exponent");
    expectRational(tests, normalized, rational(3, 2),
        "BigFloat: normalized dyadic keeps exact value");

    const auto half = BigFloat::fromRational(rational(1, 2), 8);
    expectRational(tests, half, rational(1, 2),
        "BigFloat: dyadic rational converts exactly");
    tests.expectEqual(half.precisionBits(), std::size_t{8},
        "BigFloat: stores requested binary precision");

    tests.expectThrows<std::invalid_argument>([] {
        static_cast<void>(BigFloat::fromBigInt(BigInt{1}, 0));
    }, "BigFloat: rejects zero-bit precision");
}

void testRoundingModes(TestRunner& tests) {
    // 1/3 = 1.010101... * 2^-2。
    // At precision 4 bits, the lower bound is 5/16 and the upper bound is 11/32.
    expectRational(tests,
        BigFloat::fromRational(rational(1, 3), 4, RoundingMode::TowardNegative),
        rational(5, 16),
        "BigFloat: positive directed rounding downward");
    expectRational(tests,
        BigFloat::fromRational(rational(1, 3), 4, RoundingMode::TowardPositive),
        rational(11, 32),
        "BigFloat: positive directed rounding upward");
    expectRational(tests,
        BigFloat::fromRational(rational(1, 3), 4, RoundingMode::NearestEven),
        rational(11, 32),
        "BigFloat: nearest rounding for one third");

    expectRational(tests,
        BigFloat::fromRational(rational(-1, 3), 4, RoundingMode::TowardPositive),
        rational(-5, 16),
        "BigFloat: negative upward rounding moves toward positive infinity");
    expectRational(tests,
        BigFloat::fromRational(rational(-1, 3), 4, RoundingMode::TowardNegative),
        rational(-11, 32),
        "BigFloat: negative downward rounding moves toward negative infinity");

    // At precision 3, 9/8 lies exactly halfway between 1 and 5/4.
    // The retained significand 100b of 1 is even, so ties-to-even selects 1.
    expectRational(tests,
        BigFloat::fromRational(rational(9, 8), 3, RoundingMode::NearestEven),
        rational(1),
        "BigFloat: nearest-even chooses even lower midpoint");

    // 11/8 lies halfway between 5/4 (101b) and 3/2 (110b), so select the even value 3/2.
    expectRational(tests,
        BigFloat::fromRational(rational(11, 8), 3, RoundingMode::NearestEven),
        rational(3, 2),
        "BigFloat: nearest-even chooses even upper midpoint");
}

void testArithmetic(TestRunner& tests) {
    const auto threeHalves = BigFloat::fromRational(rational(3, 2), 16);
    const auto oneQuarter = BigFloat::fromRational(rational(1, 4), 16);

    expectRational(tests,
        add(threeHalves, oneQuarter, 16, RoundingMode::NearestEven),
        rational(7, 4),
        "BigFloat: exact addition");
    expectRational(tests,
        subtract(threeHalves, oneQuarter, 16, RoundingMode::NearestEven),
        rational(5, 4),
        "BigFloat: exact subtraction");
    expectRational(tests,
        multiply(threeHalves, oneQuarter, 16, RoundingMode::NearestEven),
        rational(3, 8),
        "BigFloat: exact multiplication");
    expectRational(tests,
        divide(threeHalves, oneQuarter, 16, RoundingMode::NearestEven),
        rational(6),
        "BigFloat: exact division");

    const auto one = BigFloat::fromBigInt(BigInt{1}, 16);
    const auto three = BigFloat::fromBigInt(BigInt{3}, 16);
    const auto lower = divide(one, three, 10, RoundingMode::TowardNegative);
    const auto upper = divide(one, three, 10, RoundingMode::TowardPositive);
    tests.expect(lower.toRational() < rational(1, 3),
        "BigFloat: directed division lower bound is below exact value");
    tests.expect(upper.toRational() > rational(1, 3),
        "BigFloat: directed division upper bound is above exact value");

    tests.expectThrows<std::domain_error>([&] {
        static_cast<void>(divide(one, BigFloat{}, 16, RoundingMode::NearestEven));
    }, "BigFloat: division by zero throws");
}

void testComparison(TestRunner& tests) {
    const auto a = BigFloat::fromDyadic(BigInt{3}, -1, 16);   // 1.5
    const auto b = BigFloat::fromDyadic(BigInt{6}, -2, 16);   // The same value with a different normalization at input.
    const auto c = BigFloat::fromDyadic(BigInt{7}, -2, 16);   // 1.75
    const auto negative = -a;

    tests.expect(a == b, "BigFloat: equality compares mathematical dyadic value");
    tests.expect(a < c, "BigFloat: exact positive comparison");
    tests.expect(negative < a, "BigFloat: signed comparison");
    tests.expect(BigFloat{} < a, "BigFloat: zero compares below a positive value");
    tests.expect(negative < BigFloat{}, "BigFloat: negative value compares below zero");
}

void testDirectedRoundingProperties(TestRunner& tests) {
    bool allBoundsContainExactValue = true;
    bool allNearestValuesStayInsideDirectedBounds = true;

    for (std::int64_t numerator = -31; numerator <= 31; ++numerator) {
        for (std::int64_t denominator = 1; denominator <= 23; ++denominator) {
            const Rational exact{BigInt{numerator}, BigInt{denominator}};

            for (std::size_t precision = 1; precision <= 18; ++precision) {
                const auto lower = BigFloat::fromRational(
                    exact, precision, RoundingMode::TowardNegative);
                const auto upper = BigFloat::fromRational(
                    exact, precision, RoundingMode::TowardPositive);
                const auto nearest = BigFloat::fromRational(
                    exact, precision, RoundingMode::NearestEven);

                if (lower.toRational() > exact || upper.toRational() < exact)
                    allBoundsContainExactValue = false;
                if (nearest < lower || nearest > upper)
                    allNearestValuesStayInsideDirectedBounds = false;
            }
        }
    }

    tests.expect(allBoundsContainExactValue,
        "BigFloat: directed rational conversion encloses exact values across a grid");
    tests.expect(allNearestValuesStayInsideDirectedBounds,
        "BigFloat: nearest values remain inside directed-rounding bounds");
}


void testDirectedArithmeticProperties(TestRunner& tests) {
    bool addBoundsCorrect = true;
    bool multiplyBoundsCorrect = true;
    bool divideBoundsCorrect = true;

    for (std::int64_t a = -9; a <= 9; ++a) {
        for (std::int64_t b = -9; b <= 9; ++b) {
            const auto lhs = BigFloat::fromDyadic(BigInt{a}, -3, 32);
            const auto rhs = BigFloat::fromDyadic(BigInt{b}, -2, 32);
            const Rational lhsExact = lhs.toRational();
            const Rational rhsExact = rhs.toRational();

            for (std::size_t precision = 1; precision <= 12; ++precision) {
                const auto addLower = add(
                    lhs, rhs, precision, RoundingMode::TowardNegative);
                const auto addUpper = add(
                    lhs, rhs, precision, RoundingMode::TowardPositive);
                const Rational exactSum = lhsExact + rhsExact;
                if (addLower.toRational() > exactSum || addUpper.toRational() < exactSum)
                    addBoundsCorrect = false;

                const auto mulLower = multiply(
                    lhs, rhs, precision, RoundingMode::TowardNegative);
                const auto mulUpper = multiply(
                    lhs, rhs, precision, RoundingMode::TowardPositive);
                const Rational exactProduct = lhsExact * rhsExact;
                if (mulLower.toRational() > exactProduct || mulUpper.toRational() < exactProduct)
                    multiplyBoundsCorrect = false;

                if (!rhs.isZero()) {
                    const auto divLower = divide(
                        lhs, rhs, precision, RoundingMode::TowardNegative);
                    const auto divUpper = divide(
                        lhs, rhs, precision, RoundingMode::TowardPositive);
                    const Rational exactQuotient = lhsExact / rhsExact;
                    if (divLower.toRational() > exactQuotient
                        || divUpper.toRational() < exactQuotient)
                        divideBoundsCorrect = false;
                }
            }
        }
    }

    tests.expect(addBoundsCorrect,
        "BigFloat: directed addition encloses exact dyadic sums across a grid");
    tests.expect(multiplyBoundsCorrect,
        "BigFloat: directed multiplication encloses exact dyadic products across a grid");
    tests.expect(divideBoundsCorrect,
        "BigFloat: directed division encloses exact dyadic quotients across a grid");
}

void testExtremeExponentGapAddition(TestRunner& tests) {
    constexpr std::size_t precision = 53;
    const BigFloat one = BigFloat::fromDyadic(
        BigInt{1}, 0, precision, RoundingMode::TowardZero);
    const BigFloat tinyPositive = BigFloat::fromDyadic(
        BigInt{1}, -1'000'000, precision, RoundingMode::TowardZero);
    const BigFloat tinyNegative = -tinyPositive;

    BigInt denominatorUp{1};
    denominatorUp <<= 52;
    const Rational nextAboveOne{
        denominatorUp + BigInt{1}, denominatorUp};

    BigInt denominatorDown{1};
    denominatorDown <<= 53;
    const Rational nextBelowOne{
        denominatorDown - BigInt{1}, denominatorDown};

    expectRational(tests,
        add(one, tinyPositive, precision, RoundingMode::TowardPositive),
        nextAboveOne,
        "BigFloat: huge positive exponent gap rounds upward by one representable step");
    expectRational(tests,
        add(one, tinyPositive, precision, RoundingMode::TowardNegative),
        rational(1),
        "BigFloat: huge positive exponent gap keeps exact lower endpoint");
    expectRational(tests,
        add(one, tinyPositive, precision, RoundingMode::NearestEven),
        rational(1),
        "BigFloat: huge exponent gap nearest rounding ignores sub-half-ulp tail");

    expectRational(tests,
        add(one, tinyNegative, precision, RoundingMode::TowardNegative),
        nextBelowOne,
        "BigFloat: huge negative tail rounds downward by one representable step");
    expectRational(tests,
        add(one, tinyNegative, precision, RoundingMode::TowardPositive),
        rational(1),
        "BigFloat: huge negative tail keeps exact upper endpoint");
}

void testIntegerRounding(TestRunner& tests) {
    // 13 = 1101b. At three bits it is halfway between 12 and 14; the even significand 110b selects 12.
    expectRational(tests,
        BigFloat::fromBigInt(BigInt{13}, 3, RoundingMode::NearestEven),
        rational(12),
        "BigFloat: integer midpoint uses ties-to-even");
    expectRational(tests,
        BigFloat::fromBigInt(BigInt{13}, 3, RoundingMode::TowardPositive),
        rational(14),
        "BigFloat: integer upward rounding");
    expectRational(tests,
        BigFloat::fromBigInt(BigInt{-13}, 3, RoundingMode::TowardZero),
        rational(-12),
        "BigFloat: integer rounding toward zero");
}

} // namespace

void runBigFloatTests(TestRunner& tests) {
    testConstructionAndNormalization(tests);
    testRoundingModes(tests);
    testArithmetic(tests);
    testComparison(tests);
    testDirectedRoundingProperties(tests);
    testDirectedArithmeticProperties(tests);
    testExtremeExponentGapAddition(tests);
    testIntegerRounding(tests);
}

} // namespace mmcal::tests
