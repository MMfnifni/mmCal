// Exprとcertified interval backendの共通変換
#include "expression_interval.hpp"

#include "certification_error.hpp"
#include "evaluation/evaluation_budget.hpp"
#include "expression/array_utils.hpp"

#include "mathematics/exact_trigonometry.hpp"
#include "numeric/complex_decimal_approximation.hpp"
#include "numeric/approximation_quality.hpp"
#include "numeric/decimal_approximation.hpp"
#include "numeric/integer_algorithms.hpp"
#include "numeric/real_number.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <functional>
#include <limits>
#include <stdexcept>
#include <utility>
#include <unordered_map>
#include <vector>

namespace mmcal::approximation {
namespace {

[[nodiscard]] RealInterval intervalFromDecimal(
    const numeric::DecimalApproximation& value,
    std::size_t precisionBits) {
    return RealInterval::fromRationalBounds(
        value.certifiedLower(), value.certifiedUpper(), precisionBits);
}

[[nodiscard]] RealInterval informationIntervalFromDecimal(
    const numeric::DecimalApproximation& value,
    std::size_t precisionBits) {
    return RealInterval::fromRationalBounds(
        value.informationLower(), value.informationUpper(), precisionBits);
}

[[nodiscard]] bool exactZero(const RealInterval& value) noexcept {
    return value.isPoint() && value.lower().isZero();
}

[[nodiscard]] std::optional<CertifiedValue> storedNumericInterval(
    const expression::Expr& value,
    std::size_t precisionBits,
    bool information) {
    if (value.isNumber()) {
        const auto& number = value.asNumber();
        if (number.isReal())
            return CertifiedValue{RealInterval::fromRational(
                number.asReal().toRational(), precisionBits)};

        const auto& complex = number.asComplex();
        return CertifiedValue{ComplexInterval{
            RealInterval::fromRational(complex.real.toRational(), precisionBits),
            RealInterval::fromRational(complex.imaginary.toRational(), precisionBits)}};
    }

    if (value.isDecimalApproximation()) {
        const auto& decimal = value.asDecimalApproximation();
        return CertifiedValue{information
            ? informationIntervalFromDecimal(decimal, precisionBits)
            : intervalFromDecimal(decimal, precisionBits)};
    }

    if (value.isComplexDecimalApproximation()) {
        const auto& complex = value.asComplexDecimalApproximation();
        const auto component = [&](const numeric::DecimalApproximation& part,
                                   bool exactlyZero,
                                   const numeric::Rational& informationLower,
                                   const numeric::Rational& informationUpper) {
            if (!information)
                return intervalFromDecimal(part, precisionBits);
            if (exactlyZero)
                return RealInterval::fromRational(numeric::Rational{}, precisionBits);
            return RealInterval::fromRationalBounds(
                informationLower, informationUpper, precisionBits);
        };
        return CertifiedValue{ComplexInterval{
            component(complex.real(), complex.realExactlyZero(),
                complex.realInformationLower(), complex.realInformationUpper()),
            component(complex.imaginary(), complex.imaginaryExactlyZero(),
                complex.imaginaryInformationLower(), complex.imaginaryInformationUpper())}};
    }

    return std::nullopt;
}

[[nodiscard]] bool isVerifiedApproximation(const expression::Expr& value) noexcept {
    if (value.isDecimalApproximation())
        return !value.asDecimalApproximation().hasRigorousEnclosure();
    if (!value.isComplexDecimalApproximation())
        return false;
    const auto& complex = value.asComplexDecimalApproximation();
    return !complex.real().hasRigorousEnclosure()
        || !complex.imaginary().hasRigorousEnclosure();
}

[[nodiscard]] bool containsVerifiedApproximation(
    std::span<const expression::Expr> values) {
    std::vector<const expression::Expr*> pending;
    for (const auto& value : values)
        pending.push_back(&value);
    while (!pending.empty()) {
        const expression::Expr& value = *pending.back();
        pending.pop_back();
        if (isVerifiedApproximation(value))
            return true;
        if (value.isCall())
            for (const auto& argument : value.asCall().arguments)
                pending.push_back(&argument);
    }
    return false;
}

[[nodiscard]] expression::Expr markVerified(expression::Expr value) {
    if (value.isDecimalApproximation())
        return expression::Expr{value.asDecimalApproximation().asVerifiedApproximation()};
    if (!value.isComplexDecimalApproximation())
        return value;
    const auto& complex = value.asComplexDecimalApproximation();
    return expression::Expr{numeric::ComplexDecimalApproximation::fromComponents(
        complex.real().asVerifiedApproximation(),
        complex.imaginary().asVerifiedApproximation(),
        false, false)};
}

[[nodiscard]] CertifiedValue normalizeComplex(ComplexInterval value) {
    if (value.isProvablyReal())
        return CertifiedValue{value.real()};
    return CertifiedValue{std::move(value)};
}

[[nodiscard]] CertifiedValue addValues(
    const CertifiedValue& lhs,
    const CertifiedValue& rhs,
    std::size_t precisionBits) {
    if (lhs.isReal() && rhs.isReal())
        return CertifiedValue{add(lhs.asReal(), rhs.asReal(), precisionBits)};
    return normalizeComplex(add(lhs.toComplex(), rhs.toComplex(), precisionBits));
}

[[nodiscard]] CertifiedValue subtractValues(
    const CertifiedValue& lhs,
    const CertifiedValue& rhs,
    std::size_t precisionBits) {
    if (lhs.isReal() && rhs.isReal())
        return CertifiedValue{subtract(lhs.asReal(), rhs.asReal(), precisionBits)};
    return normalizeComplex(subtract(lhs.toComplex(), rhs.toComplex(), precisionBits));
}

[[nodiscard]] CertifiedValue multiplyValues(
    const CertifiedValue& lhs,
    const CertifiedValue& rhs,
    std::size_t precisionBits) {
    if (lhs.isReal() && rhs.isReal())
        return CertifiedValue{multiply(lhs.asReal(), rhs.asReal(), precisionBits)};
    return normalizeComplex(multiply(lhs.toComplex(), rhs.toComplex(), precisionBits));
}

[[nodiscard]] CertifiedValue divideValues(
    const CertifiedValue& lhs,
    const CertifiedValue& rhs,
    std::size_t precisionBits) {
    if (lhs.isReal() && rhs.isReal())
        return CertifiedValue{divide(lhs.asReal(), rhs.asReal(), precisionBits)};
    return normalizeComplex(divide(lhs.toComplex(), rhs.toComplex(), precisionBits));
}

[[nodiscard]] std::size_t guaranteedDigits(
    const numeric::Rational& error,
    std::size_t cap);

[[nodiscard]] std::size_t intervalDigitHint(
    const RealInterval& value,
    std::size_t maximumDigits) {
    if (value.isPoint())
        return maximumDigits;

    const numeric::Rational lower = value.lower().toRational();
    const numeric::Rational upper = value.upper().toRational();
    if (lower <= numeric::Rational{} && upper >= numeric::Rational{})
        return 1;
    const numeric::Rational minimumMagnitude = lower > numeric::Rational{} ? lower : -upper;
    if (minimumMagnitude.isZero())
        return 1;
    const numeric::Rational width = upper - lower;
    return std::max<std::size_t>(1, guaranteedDigits(width / minimumMagnitude, maximumDigits));
}

[[nodiscard]] std::size_t intervalDigitHint(
    const CertifiedValue& value,
    std::size_t maximumFractionalDigits) {
    if (value.isReal())
        return intervalDigitHint(value.asReal(), maximumFractionalDigits);

    return std::min(
        intervalDigitHint(value.asComplex().real(), maximumFractionalDigits),
        intervalDigitHint(value.asComplex().imaginary(), maximumFractionalDigits));
}

[[nodiscard]] std::optional<expression::Expr> decimalAtDigits(
    const CertifiedValue& value,
    std::size_t significantDigits) {
    return value.isReal()
        ? decimalExpression(value.asReal(), significantDigits)
        : decimalExpression(value.asComplex(), significantDigits);
}

[[nodiscard]] std::optional<expression::Expr> bestDecimalExpression(
    const CertifiedValue& value,
    std::size_t maximumDigits) {
    if (maximumDigits == 0)
        return std::nullopt;
    if (const auto decimal = decimalAtDigits(value, maximumDigits))
        return decimal;

    // certified幅に対する相対桁数から候補へ跳ぶ。巨大precisionでも1桁ずつ降りない。
    const std::size_t hint = intervalDigitHint(value, maximumDigits);
    std::size_t digits = std::min(maximumDigits - 1, hint + 2);

    for (; digits > 1; --digits)
        if (const auto decimal = decimalAtDigits(value, digits))
            return decimal;
    return decimalAtDigits(value, 1);
}

[[nodiscard]] numeric::Rational absRational(const numeric::Rational& value) {
    return value.numerator().isNegative() ? -value : value;
}

[[nodiscard]] numeric::Rational maximum(
    const numeric::Rational& lhs,
    const numeric::Rational& rhs) {
    return lhs < rhs ? rhs : lhs;
}

[[nodiscard]] std::size_t guaranteedDigits(
    const numeric::Rational& error,
    std::size_t cap) {
    if (error.isZero())
        return cap;
    if (cap == 0 || error >= numeric::Rational{numeric::BigInt{1}})
        return 0;

    const std::size_t numeratorDigits = error.numerator().abs().toString().size();
    const std::size_t denominatorDigits = error.denominator().toString().size();
    if (denominatorDigits <= numeratorDigits)
        return 0;

    std::size_t candidate = std::min(cap, denominatorDigits - numeratorDigits);
    const auto exponent = static_cast<std::uint64_t>(candidate);
    const numeric::BigInt scaledNumerator = error.numerator().abs()
        * numeric::pow(numeric::BigInt{10}, exponent);
    if (scaledNumerator < error.denominator())
        return candidate;
    return candidate == 0 ? 0 : candidate - 1;
}

[[nodiscard]] std::size_t componentPrecisionCap(
    const numeric::DecimalApproximation& displayed,
    const RealInterval& information,
    std::size_t cap) {
    return numeric::precisionDigitsForBounds(displayed.displayedValue(),
        information.lower().toRational(), information.upper().toRational(), cap);
}

[[nodiscard]] std::size_t informationPrecisionCap(
    const expression::Expr& displayed,
    const CertifiedValue& information,
    std::size_t cap) {
    if (displayed.isDecimalApproximation()) {
        if (information.isReal())
            return componentPrecisionCap(
                displayed.asDecimalApproximation(), information.asReal(), cap);

        // certified truthが実数へ縮退していても，有限precision入力の
        // InformationEnclosureが虚方向へ幅を持つ場合がある。実部だけで
        // 桁上限を決めると，Pi+I*N[0,p]のような値で隠れた桁を表示してしまう。
        const ComplexInterval interval = information.asComplex();
        const auto& real = displayed.asDecimalApproximation();
        const numeric::Rational realError = maximum(
            absRational(real.displayedValue() - interval.real().lower().toRational()),
            absRational(real.displayedValue() - interval.real().upper().toRational()));
        const numeric::Rational imaginaryError = maximum(
            absRational(interval.imaginary().lower().toRational()),
            absRational(interval.imaginary().upper().toRational()));
        const auto square = [](const numeric::Rational& value) { return value * value; };
        const numeric::Rational errorSquared = square(realError) + square(imaginaryError);
        if (errorSquared.isZero())
            return cap;

        const auto minimumMagnitude = [](const RealInterval& bounds) {
            const numeric::Rational lower = bounds.lower().toRational();
            const numeric::Rational upper = bounds.upper().toRational();
            if (lower <= numeric::Rational{} && upper >= numeric::Rational{})
                return numeric::Rational{};
            return lower > numeric::Rational{} ? lower : -upper;
        };
        const numeric::Rational realMagnitude = minimumMagnitude(interval.real());
        const numeric::Rational imaginaryMagnitude = minimumMagnitude(interval.imaginary());
        const numeric::Rational magnitudeSquared =
            square(realMagnitude) + square(imaginaryMagnitude);
        if (magnitudeSquared.isZero())
            return 0;

        const numeric::Rational relativeErrorSquared = errorSquared / magnitudeSquared;
        const std::size_t doubledCap = cap > std::numeric_limits<std::size_t>::max() / 2
            ? std::numeric_limits<std::size_t>::max()
            : cap * 2;
        return std::min(cap, guaranteedDigits(relativeErrorSquared, doubledCap) / 2);
    }

    if (!displayed.isComplexDecimalApproximation())
        return cap;

    // 複素Precisionはcomponent precisionのminではない。例えば1+epsilon Iで
    // epsilon区間が0を跨いでも，whole-valueの大きさは実部1によって下から
    // 抑えられる。component minを使うとこの場合にprecision=0と誤判定し，
    // 1桁へ再量子化して実部の情報まで破壊する。
    const auto& complex = displayed.asComplexDecimalApproximation();
    const ComplexInterval interval = information.toComplex();
    const auto componentError = [](
        const numeric::DecimalApproximation& part, const RealInterval& bounds) {
        const numeric::Rational lowerError = absRational(
            part.displayedValue() - bounds.lower().toRational());
        const numeric::Rational upperError = absRational(
            part.displayedValue() - bounds.upper().toRational());
        return maximum(lowerError, upperError);
    };
    const auto minimumMagnitude = [](const RealInterval& bounds) {
        const numeric::Rational lower = bounds.lower().toRational();
        const numeric::Rational upper = bounds.upper().toRational();
        if (lower <= numeric::Rational{} && upper >= numeric::Rational{})
            return numeric::Rational{};
        return lower > numeric::Rational{} ? lower : -upper;
    };
    const auto square = [](const numeric::Rational& value) { return value * value; };

    const numeric::Rational realError = componentError(complex.real(), interval.real());
    const numeric::Rational imaginaryError = componentError(complex.imaginary(), interval.imaginary());
    const numeric::Rational errorSquared = square(realError) + square(imaginaryError);
    if (errorSquared.isZero())
        return cap;

    const numeric::Rational realMagnitude = minimumMagnitude(interval.real());
    const numeric::Rational imaginaryMagnitude = minimumMagnitude(interval.imaginary());
    const numeric::Rational magnitudeSquared =
        square(realMagnitude) + square(imaginaryMagnitude);
    if (magnitudeSquared.isZero())
        return 0;

    const numeric::Rational relativeErrorSquared = errorSquared / magnitudeSquared;
    const std::size_t doubledCap = cap > std::numeric_limits<std::size_t>::max() / 2
        ? std::numeric_limits<std::size_t>::max()
        : cap * 2;
    return std::min(cap, guaranteedDigits(relativeErrorSquared, doubledCap) / 2);
}

[[nodiscard]] std::optional<expression::Expr> decimalExpressionWithInformation(
    const RealInterval& certified,
    const RealInterval& information,
    std::size_t significantDigits) {
    const auto decimal = numeric::DecimalApproximation::fromCertifiedIntervalWithInformationSignificant(
        certified.lower().toRational(),
        certified.upper().toRational(),
        information.lower().toRational(),
        information.upper().toRational(),
        significantDigits);
    return decimal ? std::optional<expression::Expr>{expression::Expr{*decimal}}
                   : std::nullopt;
}

[[nodiscard]] std::optional<expression::Expr> decimalExpressionWithInformation(
    const ComplexInterval& certified,
    const ComplexInterval& information,
    std::size_t significantDigits) {
    const auto real = numeric::DecimalApproximation::fromCertifiedIntervalWithInformationSignificant(
        certified.real().lower().toRational(),
        certified.real().upper().toRational(),
        information.real().lower().toRational(),
        information.real().upper().toRational(),
        significantDigits);
    const auto imaginary = numeric::DecimalApproximation::fromCertifiedIntervalWithInformationSignificant(
        certified.imaginary().lower().toRational(),
        certified.imaginary().upper().toRational(),
        information.imaginary().lower().toRational(),
        information.imaginary().upper().toRational(),
        significantDigits);
    if (!real || !imaginary)
        return std::nullopt;

    const bool realInformationExactlyZero =
        exactZero(certified.real()) && exactZero(information.real());
    const bool imaginaryInformationExactlyZero =
        exactZero(certified.imaginary()) && exactZero(information.imaginary());

    // certified truthが実数でも，有限precision演算のInformationEnclosureが虚方向へ
    // 幅を持つ場合はComplexDecimalApproximationとして保持する。表示は
    // ComplexDecimalApproximation側がcertified zero componentを省略するため，
    // 0.0等の従来表記を保ったままbranch判定用の情報だけ失わずに済む。
    if (imaginaryInformationExactlyZero)
        return expression::Expr{*real};
    return expression::Expr{numeric::ComplexDecimalApproximation::fromComponents(
        *real, *imaginary, realInformationExactlyZero, false)};
}

[[nodiscard]] std::optional<expression::Expr> decimalExpressionWithInformation(
    const CertifiedValue& certified,
    const CertifiedValue& information,
    std::size_t significantDigits) {
    if (certified.isReal() && information.isReal())
        return decimalExpressionWithInformation(
            certified.asReal(), information.asReal(), significantDigits);

    // InformationEnclosureが複素方向の幅を持つなら，certified truthが実数pointへ
    // 縮退していてもその幅を捨てない。
    return decimalExpressionWithInformation(
        certified.toComplex(), information.toComplex(), significantDigits);
}

[[nodiscard]] std::optional<expression::Expr> finalizeApproximateOperation(
    const CertifiedValue& certified,
    const CertifiedValue& information,
    std::size_t sourceDigits) {
    const auto preliminary = bestDecimalExpression(certified, sourceDigits);
    if (!preliminary)
        return std::nullopt;
    const std::size_t cap = informationPrecisionCap(*preliminary, information, sourceDigits);
    if (cap == 0) {
        const bool crossesZero = information.isReal()
            ? information.asReal().containsZero()
            : information.asComplex().containsZero();
        if (crossesZero)
            return decimalExpressionWithInformation(certified, information, sourceDigits);
    }
    // precisionDigitsは「保証される桁数」であり，N[...,p]の表示桁pとは
    // 1桁ずれる。保証precision=capを保つには通常cap+1桁で丸める必要がある。
    // capそのものへ再量子化すると，exactなscale演算だけでも毎回1桁ずつ
    // information precisionを失う。元入力が要求したsourceDigitsを上限にする。
    const std::size_t displayDigits = cap >= sourceDigits
        ? sourceDigits
        : std::min(sourceDigits, cap + 1);
    return decimalExpressionWithInformation(
        certified, information, std::max<std::size_t>(displayDigits, 1));
}

void collectApproximationDigits(
    const expression::Expr& root,
    std::optional<std::size_t>& digits) {
    std::vector<const expression::Expr*> pending{&root};
    while (!pending.empty()) {
        const expression::Expr& current = *pending.back();
        pending.pop_back();

        std::optional<std::size_t> currentDigits;
        if (current.isDecimalApproximation())
            currentDigits = current.asDecimalApproximation().requestedSignificantDigits();
        else if (current.isComplexDecimalApproximation()) {
            const auto& complex = current.asComplexDecimalApproximation();
            currentDigits = std::min(
                complex.real().requestedSignificantDigits(),
                complex.imaginary().requestedSignificantDigits());
        }

        if (currentDigits && *currentDigits != 0)
            digits = digits ? std::min(*digits, *currentDigits) : currentDigits;

        if (current.isArray()) {
            const auto& array = current.asArray();
            for (std::size_t i = 0; i < array.size(); ++i) {
                switch (array.storedKindAt(i)) {
                case expression::ArrayStorageKind::DecimalApproximation: {
                    const auto valueDigits = array.decimalAt(i).requestedSignificantDigits();
                    if (valueDigits != 0)
                        digits = digits ? std::min(*digits, valueDigits) : valueDigits;
                    break;
                }
                case expression::ArrayStorageKind::ComplexDecimalApproximation: {
                    const auto& value = array.complexDecimalAt(i);
                    const auto valueDigits = std::min(
                        value.real().requestedSignificantDigits(),
                        value.imaginary().requestedSignificantDigits());
                    if (valueDigits != 0)
                        digits = digits ? std::min(*digits, valueDigits) : valueDigits;
                    break;
                }
                case expression::ArrayStorageKind::Generic:
                    pending.push_back(&array.expressionAt(i));
                    break;
                default:
                    break;
                }
            }
        }
        else if (current.isList())
            for (const expression::Expr& element : current.asList().elements)
                pending.push_back(&element);
        else if (current.isCall())
            for (const expression::Expr& argument : current.asCall().arguments)
                pending.push_back(&argument);
    }
}

} // namespace

std::optional<ComplexInterval> encloseComplexExpression(
    const expression::Expr& expression,
    std::size_t precisionBits,
    const CertifiedEvaluator& certified,
    CertifiedEvaluator::EnclosureKind enclosureKind) {
    const bool information = enclosureKind == CertifiedEvaluator::EnclosureKind::Information;
    if (expression.isDecimalApproximation())
        return ComplexInterval::fromReal(information
            ? informationIntervalFromDecimal(expression.asDecimalApproximation(), precisionBits)
            : intervalFromDecimal(expression.asDecimalApproximation(), precisionBits));

    if (expression.isComplexDecimalApproximation()) {
        const auto& value = expression.asComplexDecimalApproximation();
        if (information) {
            return ComplexInterval{
                RealInterval::fromRationalBounds(
                    value.realInformationLower(), value.realInformationUpper(), precisionBits),
                RealInterval::fromRationalBounds(
                    value.imaginaryInformationLower(), value.imaginaryInformationUpper(), precisionBits)};
        }
        return ComplexInterval{
            intervalFromDecimal(value.real(), precisionBits),
            intervalFromDecimal(value.imaginary(), precisionBits)};
    }

    const auto enclosed = certified.enclose(expression, precisionBits, enclosureKind);
    if (!enclosed)
        return std::nullopt;
    return enclosed->toComplex();
}

std::optional<expression::Expr> decimalExpression(
    const RealInterval& value,
    std::size_t significantDigits) {
    if (value.isPoint()) {
        const numeric::RealNumber exact{value.lower().toRational()};
        return expression::Expr{significantDigits == 0
            ? numeric::DecimalApproximation::fromRealFixed(exact, 0)
            : numeric::DecimalApproximation::fromRealSignificant(exact, significantDigits)};
    }

    const auto decimal = numeric::DecimalApproximation::fromCertifiedIntervalSignificant(
        value.lower().toRational(), value.upper().toRational(), significantDigits);
    return decimal ? std::optional<expression::Expr>{expression::Expr{*decimal}}
                   : std::nullopt;
}

std::optional<expression::Expr> decimalExpression(
    const ComplexInterval& value,
    std::size_t significantDigits) {
    if (value.real().isPoint() && value.imaginary().isPoint()) {
        const numeric::RealNumber exactReal{value.real().lower().toRational()};
        const numeric::RealNumber exactImaginary{value.imaginary().lower().toRational()};
        const auto real = significantDigits == 0
            ? numeric::DecimalApproximation::fromRealFixed(exactReal, 0)
            : numeric::DecimalApproximation::fromRealSignificant(exactReal, significantDigits);
        const auto imaginary = significantDigits == 0
            ? numeric::DecimalApproximation::fromRealFixed(exactImaginary, 0)
            : numeric::DecimalApproximation::fromRealSignificant(exactImaginary, significantDigits);
        if (exactZero(value.imaginary()))
            return expression::Expr{real};
        return expression::Expr{numeric::ComplexDecimalApproximation::fromComponents(
            real, imaginary, exactZero(value.real()), false)};
    }

    const auto real = numeric::DecimalApproximation::fromCertifiedIntervalSignificant(
        value.real().lower().toRational(), value.real().upper().toRational(), significantDigits);
    const auto imaginary = numeric::DecimalApproximation::fromCertifiedIntervalSignificant(
        value.imaginary().lower().toRational(), value.imaginary().upper().toRational(), significantDigits);
    if (!real || !imaginary)
        return std::nullopt;
    if (exactZero(value.imaginary()))
        return expression::Expr{*real};
    return expression::Expr{numeric::ComplexDecimalApproximation::fromComponents(
        *real, *imaginary, exactZero(value.real()), false)};
}

std::optional<expression::Expr> finalizeExactInputApproximation(
    const CertifiedValue& certified,
    std::size_t significantDigits) {
    return decimalExpressionWithInformation(certified, certified, significantDigits);
}

std::optional<expression::Expr> finalizeCertifiedApproximation(
    const CertifiedValue& certified,
    const CertifiedValue& information,
    std::size_t significantDigits) {
    return finalizeApproximateOperation(certified, information, significantDigits);
}

std::optional<expression::Expr> finalizeCertifiedApproximationFixed(
    const CertifiedValue& certified,
    const CertifiedValue& information,
    std::size_t fractionalDigits) {
    const auto fixedDecimal = [&](const RealInterval& truth, const RealInterval& info)
        -> std::optional<numeric::DecimalApproximation> {
        // exact point入力では旧diff/nintegrateと同じfixed丸めを使い，整数でも
        // 6.0 / 1.0 のように近似値であることを表示する。有限precision情報幅が
        // ある場合だけ明示InformationEnclosure版を使う。
        if (truth.isPoint() && info.isPoint()
            && truth.lower().toRational() == info.lower().toRational())
            return numeric::DecimalApproximation::fromCertifiedInterval(
                truth.lower().toRational(), truth.upper().toRational(), fractionalDigits);
        return numeric::DecimalApproximation::fromCertifiedIntervalWithInformation(
            truth.lower().toRational(), truth.upper().toRational(),
            info.lower().toRational(), info.upper().toRational(), fractionalDigits);
    };
    const auto realDecimal = [&](const RealInterval& truth, const RealInterval& info)
        -> std::optional<expression::Expr> {
        const auto value = fixedDecimal(truth, info);
        return value ? std::optional<expression::Expr>{expression::Expr{*value}} : std::nullopt;
    };

    if (certified.isReal() && information.isReal())
        return realDecimal(certified.asReal(), information.asReal());

    const ComplexInterval truth = certified.toComplex();
    const ComplexInterval info = information.toComplex();
    const auto real = fixedDecimal(truth.real(), info.real());
    const auto imaginary = fixedDecimal(truth.imaginary(), info.imaginary());
    if (!real || !imaginary)
        return std::nullopt;

    const bool realInformationExactlyZero = exactZero(truth.real()) && exactZero(info.real());
    const bool imaginaryInformationExactlyZero =
        exactZero(truth.imaginary()) && exactZero(info.imaginary());
    if (imaginaryInformationExactlyZero)
        return expression::Expr{*real};
    return expression::Expr{numeric::ComplexDecimalApproximation::fromComponents(
        *real, *imaginary, realInformationExactlyZero, false)};
}

std::optional<ApproximationContext> inferredApproximationContext(
    std::span<const expression::Expr> expressions) {
    std::optional<std::size_t> digits;
    for (const expression::Expr& expression : expressions)
        collectApproximationDigits(expression, digits);
    if (!digits)
        return std::nullopt;
    return ApproximationContext{*digits};
}

std::optional<expression::Expr> evaluateApproximateExpression(
    const expression::Expr& expression,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    const std::array<expression::Expr, 1> expressions{expression};
    auto context = inferredApproximationContext(expressions);
    if (!context)
        return std::nullopt;

    const auto operand = mathematics::splitAngleOperand(expression, builtins, angles);
    if (!operand || (expression.isCall() && expression.asCall().head.sameIdentity(
            builtins.symbol(evaluation::BuiltinId::UnitApplied))))
        return std::nullopt;
    CertifiedEvaluator evaluator{builtins, mathematics, angles};
    for (std::size_t attempt = 0; attempt < 12; ++attempt) {
        evaluation::consumeEvaluationBudget(
            evaluation::EvaluationResource::CertifiedRefinement);
        try {
            const std::size_t bits = context->workingBinaryBits();
            const auto information = evaluator.enclose(
                operand->value, bits, CertifiedEvaluator::EnclosureKind::Information);
            const auto certified = evaluator.enclose(
                operand->value, bits, CertifiedEvaluator::EnclosureKind::Certified);
            if (!certified || !information)
                return std::nullopt;
            if (const auto result = finalizeApproximateOperation(
                    *certified, *information, context->decimalDigits()))
                return operand->withUnit(*result, builtins);
        }
        catch (const PrecisionInsufficient& exception) {
            // finite-precision入力自身のInformationEnclosureがbranch/domain境界を
            // 跨ぐ場合，guardを増やしても入力情報は狭まらない。即座に未評価へ戻す。
            if (!exception.refinable())
                return std::nullopt;
        }
        catch (const CertifiedBackendUnsupported&) {
            return std::nullopt;
        }
        catch (const std::domain_error&) {
            return std::nullopt;
        }
        context->setGuardDigits(nextGuardDigits(context->guardDigits()));
    }
    return std::nullopt;
}

std::optional<expression::Expr> evaluateApproximateArithmetic(
    const expression::Expr& expression,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    if (!expression.isCall())
        return std::nullopt;
    const auto* definition = builtins.find(expression.asCall().head);
    if (!definition)
        return std::nullopt;
    const auto id = definition->id;
    if (id != evaluation::BuiltinId::Negate && id != evaluation::BuiltinId::Add
        && id != evaluation::BuiltinId::Subtract && id != evaluation::BuiltinId::Multiply
        && id != evaluation::BuiltinId::Divide)
        return std::nullopt;
    auto context = inferredApproximationContext(expression.asCall().arguments);
    if (!context)
        return std::nullopt;
    const auto measure = mathematics::splitAngleOperand(expression, builtins, angles);
    if (!measure)
        return std::nullopt;
    const auto& call = measure->value.asCall();
    if (id == evaluation::BuiltinId::Negate && call.arguments.size() == 1) {
        auto result = negateApproximateScalar(call.arguments.front());
        if (result)
            return measure->withUnit(std::move(*result), builtins);
        return std::nullopt;
    }
    if ((id == evaluation::BuiltinId::Subtract || id == evaluation::BuiltinId::Divide)
        && call.arguments.size() != 2)
        return std::nullopt;
    const bool verified = containsVerifiedApproximation(call.arguments);
    CertifiedEvaluator evaluator{builtins, mathematics, angles};
    for (std::size_t attempt = 0; attempt < 12; ++attempt) {
        evaluation::consumeEvaluationBudget(
            evaluation::EvaluationResource::CertifiedRefinement);
        try {
            const std::size_t bits = context->workingBinaryBits();
            const auto combine = [&](evaluation::BuiltinId operation,
                                     const CertifiedValue& lhs, const CertifiedValue& rhs) {
                switch (operation) {
                case evaluation::BuiltinId::Add: return addValues(lhs, rhs, bits);
                case evaluation::BuiltinId::Subtract: return subtractValues(lhs, rhs, bits);
                case evaluation::BuiltinId::Multiply: return multiplyValues(lhs, rhs, bits);
                default: return divideValues(lhs, rhs, bits);
                }
            };
            std::function<std::optional<CertifiedValue>(const expression::Expr&, bool, std::size_t)>
                encloseOperand;
            encloseOperand = [&](const expression::Expr& operand, bool information, std::size_t depth)
                -> std::optional<CertifiedValue> {
                // 既存certified scalar backendと同じ再帰上限を守る。
                if (depth > 48)
                    return std::nullopt;
                if (const auto stored = storedNumericInterval(operand, bits, information))
                    return stored;
                // Verified値を含まない部分式は既存certified backendへ委ねる。
                const std::array<expression::Expr,1> operands{operand};
                if (!containsVerifiedApproximation(operands))
                    return evaluator.enclose(operand, bits, information
                        ? CertifiedEvaluator::EnclosureKind::Information
                        : CertifiedEvaluator::EnclosureKind::Certified);
                // Verifiedの四則式だけは保存済み区間を伝播する。非線形の
                // certified consumerへVerified値を渡して保証へ昇格しない。
                if (!operand.isCall())
                    return std::nullopt;
                const auto& nested = operand.asCall();
                const auto* nestedDefinition = builtins.find(nested.head);
                if (!nestedDefinition)
                    return std::nullopt;
                const auto operation = nestedDefinition->id;
                if (operation == evaluation::BuiltinId::Negate && nested.arguments.size() == 1) {
                    const auto value = encloseOperand(nested.arguments.front(), information, depth + 1);
                    if (!value)
                        return std::nullopt;
                    return value->isReal() ? CertifiedValue{negate(value->asReal())}
                        : normalizeComplex(negate(value->asComplex()));
                }
                if (operation != evaluation::BuiltinId::Add
                    && operation != evaluation::BuiltinId::Subtract
                    && operation != evaluation::BuiltinId::Multiply
                    && operation != evaluation::BuiltinId::Divide)
                    return std::nullopt;
                if ((operation == evaluation::BuiltinId::Subtract
                        || operation == evaluation::BuiltinId::Divide)
                    && nested.arguments.size() != 2)
                    return std::nullopt;
                std::optional<CertifiedValue> result;
                for (const auto& argument : nested.arguments) {
                    const auto value = encloseOperand(argument, information, depth + 1);
                    if (!value)
                        return std::nullopt;
                    result = result ? combine(operation, *result, *value) : *value;
                }
                return result;
            };
            std::optional<CertifiedValue> truth;
            std::optional<CertifiedValue> information;
            for (const auto& operand : call.arguments) {
                const auto info = encloseOperand(operand, true, 0);
                const auto value = encloseOperand(operand, false, 0);
                if (!info || !value)
                    return std::nullopt;
                truth = truth ? combine(id, *truth, *value) : *value;
                information = information ? combine(id, *information, *info) : *info;
            }
            if (!truth || !information)
                return std::nullopt;
            if (auto result = finalizeApproximateOperation(
                    *truth, *information, context->decimalDigits())) {
                if (verified)
                    *result = markVerified(std::move(*result));
                return measure->withUnit(std::move(*result), builtins);
            }
        }
        catch (const PrecisionInsufficient& exception) {
            if (!exception.refinable())
                return std::nullopt;
        }
        catch (const CertifiedBackendUnsupported&) {
            return std::nullopt;
        }
        catch (const std::domain_error&) {
            return std::nullopt;
        }
        context->setGuardDigits(nextGuardDigits(context->guardDigits()));
    }
    return std::nullopt;
}

expression::Expr materializeApproximateArithmetic(
    const expression::Expr& expression,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    const std::array<expression::Expr,1> expressions{expression};
    if (!inferredApproximationContext(expressions))
        return expression;
    struct Frame final { expression::Expr value; bool childrenDone = false; };
    std::vector<Frame> stack{{expression}};
    std::unordered_map<const void*, expression::Expr> completed;
    while (!stack.empty()) {
        Frame frame = std::move(stack.back());
        stack.pop_back();
        if (completed.contains(frame.value.identity()))
            continue;
        evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::EvaluationStep);
        if (!frame.childrenDone) {
            if (const auto numeric = evaluateApproximateArithmetic(
                    frame.value, builtins, mathematics, angles)) {
                completed.emplace(frame.value.identity(), *numeric);
                continue;
            }
            if (frame.value.isCall()) {
                const auto* definition = builtins.find(frame.value.asCall().head);
                if (definition && definition->argumentEvaluation
                        != evaluation::ArgumentEvaluation::All) {
                    completed.emplace(frame.value.identity(), frame.value);
                    continue;
                }
            }
            if (!frame.value.isCall() && !frame.value.isArray() && !frame.value.isList()) {
                completed.emplace(frame.value.identity(), frame.value);
                continue;
            }
            stack.push_back(Frame{frame.value, true});
            const auto enqueue = [&](const auto& elements) {
                for (auto iterator = elements.rbegin(); iterator != elements.rend(); ++iterator)
                    if (!completed.contains(iterator->identity()))
                        stack.push_back(Frame{*iterator});
            };
            if (frame.value.isCall()) enqueue(frame.value.asCall().arguments);
            else if (frame.value.isList()) enqueue(frame.value.asList().elements);
            else enqueue(frame.value.asArray().storedExpressions());
            continue;
        }
        expression::Expr result = frame.value;
        if (frame.value.isCall() || frame.value.isList()) {
            const auto& elements = frame.value.isCall()
                ? frame.value.asCall().arguments : frame.value.asList().elements;
            std::vector<expression::Expr> transformed;
            transformed.reserve(elements.size());
            for (const auto& element : elements)
                transformed.push_back(completed.at(element.identity()));
            result = frame.value.isCall()
                ? expression::Expr::rebuildCall(frame.value.asCall(), std::move(transformed))
                : expression::braceValue(std::move(transformed));
            if (result.isCall())
                if (const auto numeric = evaluateApproximateArithmetic(
                        result, builtins, mathematics, angles))
                    result = *numeric;
        }
        else {
            const auto& array = frame.value.asArray();
            std::vector<std::size_t> indices;
            std::vector<expression::Expr> transformed;
            for (const auto& entry : array.expressionEntries()) {
                indices.push_back(entry.index);
                transformed.push_back(completed.at(entry.expression.identity()));
            }
            result = expression::Expr::array(array.replacedExpressions(indices, std::move(transformed)));
        }
        completed.emplace(frame.value.identity(), std::move(result));
    }
    return completed.at(expression.identity());
}

std::optional<expression::Expr> addApproximateScalars(
    std::span<const expression::Expr> expressions) {
    const auto context = inferredApproximationContext(expressions);
    if (!context)
        return std::nullopt;

    const std::size_t precisionBits = context->workingBinaryBits();
    CertifiedValue result{RealInterval::fromRational(numeric::Rational{}, precisionBits)};
    CertifiedValue information{RealInterval::fromRational(numeric::Rational{}, precisionBits)};
    for (const auto& expression : expressions) {
        const auto enclosed = storedNumericInterval(expression, precisionBits, false);
        const auto informationValue = storedNumericInterval(expression, precisionBits, true);
        if (!enclosed || !informationValue)
            return std::nullopt;
        result = addValues(result, *enclosed, precisionBits);
        information = addValues(information, *informationValue, precisionBits);
    }
    auto finalized = finalizeApproximateOperation(result, information, context->decimalDigits());
    if (finalized && containsVerifiedApproximation(expressions))
        *finalized = markVerified(std::move(*finalized));
    return finalized;
}

std::optional<expression::Expr> subtractApproximateScalars(
    const expression::Expr& lhs,
    const expression::Expr& rhs) {
    const std::array<expression::Expr, 2> expressions{lhs, rhs};
    const auto context = inferredApproximationContext(expressions);
    if (!context)
        return std::nullopt;

    const std::size_t precisionBits = context->workingBinaryBits();
    const auto left = storedNumericInterval(lhs, precisionBits, false);
    const auto right = storedNumericInterval(rhs, precisionBits, false);
    const auto informationLeft = storedNumericInterval(lhs, precisionBits, true);
    const auto informationRight = storedNumericInterval(rhs, precisionBits, true);
    if (!left || !right || !informationLeft || !informationRight)
        return std::nullopt;
    auto finalized = finalizeApproximateOperation(
        subtractValues(*left, *right, precisionBits),
        subtractValues(*informationLeft, *informationRight, precisionBits),
        context->decimalDigits());
    if (finalized && containsVerifiedApproximation(expressions))
        *finalized = markVerified(std::move(*finalized));
    return finalized;
}

std::optional<expression::Expr> multiplyApproximateScalars(
    std::span<const expression::Expr> expressions) {
    const auto context = inferredApproximationContext(expressions);
    if (!context)
        return std::nullopt;

    const std::size_t precisionBits = context->workingBinaryBits();
    CertifiedValue result{RealInterval::fromRational(
        numeric::Rational{numeric::BigInt{1}}, precisionBits)};
    CertifiedValue information{RealInterval::fromRational(
        numeric::Rational{numeric::BigInt{1}}, precisionBits)};
    for (const auto& expression : expressions) {
        const auto enclosed = storedNumericInterval(expression, precisionBits, false);
        const auto informationValue = storedNumericInterval(expression, precisionBits, true);
        if (!enclosed || !informationValue)
            return std::nullopt;
        result = multiplyValues(result, *enclosed, precisionBits);
        information = multiplyValues(information, *informationValue, precisionBits);
    }
    auto finalized = finalizeApproximateOperation(result, information, context->decimalDigits());
    if (finalized && containsVerifiedApproximation(expressions))
        *finalized = markVerified(std::move(*finalized));
    return finalized;
}

std::optional<expression::Expr> divideApproximateScalars(
    const expression::Expr& lhs,
    const expression::Expr& rhs) {
    const std::array<expression::Expr, 2> expressions{lhs, rhs};
    const auto context = inferredApproximationContext(expressions);
    if (!context)
        return std::nullopt;

    const std::size_t precisionBits = context->workingBinaryBits();
    const auto left = storedNumericInterval(lhs, precisionBits, false);
    const auto right = storedNumericInterval(rhs, precisionBits, false);
    const auto informationLeft = storedNumericInterval(lhs, precisionBits, true);
    const auto informationRight = storedNumericInterval(rhs, precisionBits, true);
    if (!left || !right || !informationLeft || !informationRight)
        return std::nullopt;

    try {
        auto finalized = finalizeApproximateOperation(
            divideValues(*left, *right, precisionBits),
            divideValues(*informationLeft, *informationRight, precisionBits),
            context->decimalDigits());
        if (finalized && containsVerifiedApproximation(expressions))
            *finalized = markVerified(std::move(*finalized));
        return finalized;
    }
    catch (const std::domain_error&) {
        return std::nullopt;
    }
}

std::optional<expression::Expr> negateApproximateScalar(
    const expression::Expr& value) {
    // 符号反転はenclosureの向きを反すだけで情報量を失わない。intervalへ
    // 戻して再丸めするとrequested precisionを1桁ずつ削るため，値型の
    // metadataと両enclosureをそのまま鏡映する。
    if (value.isDecimalApproximation())
        return expression::Expr{value.asDecimalApproximation().negated()};
    if (value.isComplexDecimalApproximation())
        return expression::Expr{value.asComplexDecimalApproximation().negated()};
    return std::nullopt;
}

std::size_t nextGuardDigits(std::size_t current) {
    const std::size_t growth = std::max<std::size_t>(8, current / 2);
    if (growth > std::numeric_limits<std::size_t>::max() - current)
        throw std::overflow_error("Approximation precision is too large");
    return current + growth;
}

} // namespace mmcal::approximation
