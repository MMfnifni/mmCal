#include "geometry_session.hpp"

#include "mathematics/value_facts.hpp"
#include "mathematics/exact_roots.hpp"
#include "numeric/number.hpp"
#include "simplification/simplification_context.hpp"
#include "simplification/simplifier.hpp"
#include "symbolic/algebraic_expression.hpp"

#include <algorithm>
#include <deque>
#include <unordered_set>
#include <utility>

namespace mmcal::geometry {
namespace {

using evaluation::BuiltinId;
using expression::Expr;
using mathematics::RealSign;
using numeric::BigInt;
using numeric::Number;
using numeric::Rational;

enum class ExactZeroState {
    Zero,
    NonZero,
    Unknown
};

enum class ExactSignState {
    Negative,
    Zero,
    Positive,
    Unknown
};

// Q(sqrt(r)) の小さなfast path。mmPlotが生成する接線はこの形に収まりやすい。
// 一般AlgebraicNumberへ持ち上げる前に二重根 D=0 を証明する用途に限定する。
struct QuadraticSurd final {
    Rational rational{BigInt{0}};
    Rational radicalCoefficient{BigInt{0}};
    Rational radicand{BigInt{0}};

    [[nodiscard]] bool hasRadical() const noexcept {
        return !radicalCoefficient.isZero();
    }
    [[nodiscard]] bool isZero() const noexcept {
        return rational.isZero() && radicalCoefficient.isZero();
    }
};

[[nodiscard]] bool sameSurdField(const QuadraticSurd& lhs, const QuadraticSurd& rhs) {
    return !lhs.hasRadical() || !rhs.hasRadical() || lhs.radicand == rhs.radicand;
}

[[nodiscard]] std::optional<QuadraticSurd> surdAdd(
    QuadraticSurd lhs,
    const QuadraticSurd& rhs) {
    if (!sameSurdField(lhs, rhs))
        return std::nullopt;
    if (!lhs.hasRadical() && rhs.hasRadical())
        lhs.radicand = rhs.radicand;
    lhs.rational += rhs.rational;
    lhs.radicalCoefficient += rhs.radicalCoefficient;
    return lhs;
}

[[nodiscard]] std::optional<QuadraticSurd> surdSubtract(
    QuadraticSurd lhs,
    const QuadraticSurd& rhs) {
    if (!sameSurdField(lhs, rhs))
        return std::nullopt;
    if (!lhs.hasRadical() && rhs.hasRadical())
        lhs.radicand = rhs.radicand;
    lhs.rational -= rhs.rational;
    lhs.radicalCoefficient -= rhs.radicalCoefficient;
    return lhs;
}

[[nodiscard]] std::optional<QuadraticSurd> surdMultiply(
    const QuadraticSurd& lhs,
    const QuadraticSurd& rhs) {
    if (!sameSurdField(lhs, rhs))
        return std::nullopt;
    const Rational radicand = lhs.hasRadical() ? lhs.radicand : rhs.radicand;
    QuadraticSurd result;
    result.radicand = radicand;
    result.rational = lhs.rational * rhs.rational
        + lhs.radicalCoefficient * rhs.radicalCoefficient * radicand;
    result.radicalCoefficient = lhs.rational * rhs.radicalCoefficient
        + lhs.radicalCoefficient * rhs.rational;
    return result;
}

[[nodiscard]] std::optional<QuadraticSurd> surdDivide(
    const QuadraticSurd& numerator,
    const QuadraticSurd& denominator) {
    if (!sameSurdField(numerator, denominator))
        return std::nullopt;
    const Rational radicand = denominator.hasRadical()
        ? denominator.radicand : numerator.radicand;
    const Rational norm = denominator.rational * denominator.rational
        - denominator.radicalCoefficient * denominator.radicalCoefficient * radicand;
    if (norm.isZero())
        return std::nullopt;
    QuadraticSurd result;
    result.radicand = radicand;
    result.rational = (numerator.rational * denominator.rational
        - numerator.radicalCoefficient * denominator.radicalCoefficient * radicand) / norm;
    result.radicalCoefficient = (numerator.radicalCoefficient * denominator.rational
        - numerator.rational * denominator.radicalCoefficient) / norm;
    return result;
}

[[nodiscard]] std::optional<QuadraticSurd> parseQuadraticSurd(
    const Expr& expression,
    const evaluation::BuiltinRegistry& builtins) {
    if (expression.isNumber() && expression.asNumber().isReal())
        return QuadraticSurd{expression.asNumber().asReal().toRational(), {}, {}};
    if (!expression.isCall())
        return std::nullopt;

    const auto& call = expression.asCall();
    const auto is = [&](BuiltinId id) { return call.head.sameIdentity(builtins.symbol(id)); };
    if (is(BuiltinId::Sqrt) && call.arguments.size() == 1) {
        const auto radicand = parseQuadraticSurd(call.arguments[0], builtins);
        if (!radicand || radicand->hasRadical())
            return std::nullopt;
        const Rational zero{BigInt{0}};
        if (radicand->rational < zero)
            return std::nullopt;
        if (radicand->rational.isZero())
            return QuadraticSurd{};
        return QuadraticSurd{{}, Rational{BigInt{1}}, radicand->rational};
    }
    if (is(BuiltinId::Negate) && call.arguments.size() == 1) {
        auto value = parseQuadraticSurd(call.arguments[0], builtins);
        if (!value)
            return std::nullopt;
        value->rational = -value->rational;
        value->radicalCoefficient = -value->radicalCoefficient;
        return value;
    }
    if ((is(BuiltinId::Add) || is(BuiltinId::Subtract)) && call.arguments.size() >= 2) {
        auto result = parseQuadraticSurd(call.arguments[0], builtins);
        if (!result)
            return std::nullopt;
        for (std::size_t i = 1; i < call.arguments.size(); ++i) {
            const auto rhs = parseQuadraticSurd(call.arguments[i], builtins);
            if (!rhs)
                return std::nullopt;
            result = is(BuiltinId::Add)
                ? surdAdd(std::move(*result), *rhs)
                : surdSubtract(std::move(*result), *rhs);
            if (!result)
                return std::nullopt;
        }
        return result;
    }
    if (is(BuiltinId::Multiply) && call.arguments.size() >= 2) {
        auto result = parseQuadraticSurd(call.arguments[0], builtins);
        if (!result)
            return std::nullopt;
        for (std::size_t i = 1; i < call.arguments.size(); ++i) {
            const auto rhs = parseQuadraticSurd(call.arguments[i], builtins);
            if (!rhs)
                return std::nullopt;
            result = surdMultiply(*result, *rhs);
            if (!result)
                return std::nullopt;
        }
        return result;
    }
    if (is(BuiltinId::Divide) && call.arguments.size() == 2) {
        const auto lhs = parseQuadraticSurd(call.arguments[0], builtins);
        const auto rhs = parseQuadraticSurd(call.arguments[1], builtins);
        if (!lhs || !rhs)
            return std::nullopt;
        return surdDivide(*lhs, *rhs);
    }
    return std::nullopt;
}

[[nodiscard]] Expr quadraticSurdExpr(
    const QuadraticSurd& value,
    const evaluation::BuiltinRegistry& builtins) {
    if (!value.hasRadical())
        return Expr{Number{value.rational}};
    Expr root = Expr::call(
        builtins.symbol(BuiltinId::Sqrt), {Expr{Number{value.radicand}}});
    Expr radical = value.radicalCoefficient == Rational{BigInt{1}}
        ? std::move(root)
        : Expr::call(builtins.symbol(BuiltinId::Multiply),
            {Expr{Number{value.radicalCoefficient}}, std::move(root)});
    if (value.rational.isZero())
        return radical;
    return Expr::call(builtins.symbol(BuiltinId::Add),
        {Expr{Number{value.rational}}, std::move(radical)});
}

[[nodiscard]] ExactSignState exactSignState(
    const Expr& value,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics) {
    const mathematics::ValueFacts facts = mathematics::inferValueFacts(
        value, builtins, mathematics);
    switch (facts.sign) {
    case RealSign::Negative: return ExactSignState::Negative;
    case RealSign::Zero: return ExactSignState::Zero;
    case RealSign::Positive: return ExactSignState::Positive;
    default: break;
    }

    // sqrt[a] 自体をAlgebraicNumberへ持ち上げられない場合でも，a>0をexactに
    // 証明できればprincipal sqrtは正である。Three ConstraintsのradiusSquaredから
    // materializeした sqrt[algebraic expression] がここへ来る。
    if (value.isCall()) {
        const auto& call = value.asCall();
        if (call.head.sameIdentity(builtins.symbol(BuiltinId::Sqrt))
            && call.arguments.size() == 1) {
            const ExactSignState radicand = exactSignState(call.arguments[0], builtins, mathematics);
            if (radicand == ExactSignState::Positive)
                return ExactSignState::Positive;
            if (radicand == ExactSignState::Zero)
                return ExactSignState::Zero;
        }
    }

    // ValueFactsだけで符号を決められない根号・Rootを含むexact式は，
    // AlgebraicNumberへ持ち上げて0とのexact orderを取る。幾何queryは
    // 近似値の符号で分岐せず，証明できた場合だけ候補を生成する。
    auto algebraic = symbolic::exactAlgebraicValue(value, builtins, mathematics);
    auto zero = symbolic::AlgebraicNumber::fromRational(Rational{BigInt{0}});
    if (!algebraic || !zero)
        return ExactSignState::Unknown;
    const auto order = algebraic->exactRealCompare(*zero);
    if (!order)
        return ExactSignState::Unknown;
    switch (*order) {
    case symbolic::AlgebraicOrder::Less: return ExactSignState::Negative;
    case symbolic::AlgebraicOrder::Equal: return ExactSignState::Zero;
    case symbolic::AlgebraicOrder::Greater: return ExactSignState::Positive;
    }
    return ExactSignState::Unknown;
}

[[nodiscard]] Expr exactNumber(Rational value) {
    return Expr{Number{std::move(value)}};
}

[[nodiscard]] Expr integer(std::int64_t value) {
    return Expr{Number{BigInt{value}}};
}


// Three-line tangency専用の小さなmultiquadratic field。
// 一般Simplifier/AlgebraicNumberへ branch ごとに持ち上げると，sqrt[2],sqrt[5] 等を
// 含むだけの3x3一次系でも秒単位になる。3本のRational lineなら必要な拡大次数は
// 最大2^3なので，Q(sqrt(d1),sqrt(d2),sqrt(d3))上で直接Cramerを行う。
struct SmallRadicalValue final {
    std::array<Rational, 8> coefficient{};
};

class SmallRadicalField final {
public:
    [[nodiscard]] SmallRadicalValue rational(Rational value) const {
        SmallRadicalValue result;
        result.coefficient[0] = std::move(value);
        return result;
    }

    [[nodiscard]] std::optional<SmallRadicalValue> squareRoot(const Rational& radicand) {
        const Rational zero{BigInt{0}};
        if (radicand < zero)
            return std::nullopt;
        if (const auto root = mathematics::exactSquareRoot(numeric::RealNumber{radicand}))
            return rational(root->toRational());

        // 新しいsqrt(d)が既存generatorの積×Rationalで表せる場合はgeneratorを増やさない。
        const std::size_t limit = std::size_t{1} << generatorCount_;
        for (std::size_t mask = 1; mask < limit; ++mask) {
            Rational product{BigInt{1}};
            for (std::size_t bit = 0; bit < generatorCount_; ++bit)
                if ((mask & (std::size_t{1} << bit)) != 0)
                    product *= generators_[bit];
            const Rational quotient = radicand / product;
            if (quotient < zero)
                continue;
            const auto root = mathematics::exactSquareRoot(numeric::RealNumber{quotient});
            if (!root)
                continue;
            SmallRadicalValue result;
            result.coefficient[mask] = root->toRational();
            return result;
        }

        if (generatorCount_ >= generators_.size())
            return std::nullopt;
        generators_[generatorCount_] = radicand;
        SmallRadicalValue result;
        result.coefficient[std::size_t{1} << generatorCount_] = Rational{BigInt{1}};
        ++generatorCount_;
        return result;
    }

    [[nodiscard]] SmallRadicalValue add(
        SmallRadicalValue lhs,
        const SmallRadicalValue& rhs) const {
        const std::size_t limit = std::size_t{1} << generatorCount_;
        for (std::size_t i = 0; i < limit; ++i)
            lhs.coefficient[i] += rhs.coefficient[i];
        return lhs;
    }

    [[nodiscard]] SmallRadicalValue subtract(
        SmallRadicalValue lhs,
        const SmallRadicalValue& rhs) const {
        const std::size_t limit = std::size_t{1} << generatorCount_;
        for (std::size_t i = 0; i < limit; ++i)
            lhs.coefficient[i] -= rhs.coefficient[i];
        return lhs;
    }

    [[nodiscard]] SmallRadicalValue negate(SmallRadicalValue value) const {
        const std::size_t limit = std::size_t{1} << generatorCount_;
        for (std::size_t i = 0; i < limit; ++i)
            value.coefficient[i] = -value.coefficient[i];
        return value;
    }

    [[nodiscard]] SmallRadicalValue multiply(
        const SmallRadicalValue& lhs,
        const SmallRadicalValue& rhs) const {
        return multiplyN(lhs, rhs, generatorCount_);
    }

    [[nodiscard]] std::optional<SmallRadicalValue> divide(
        const SmallRadicalValue& numerator,
        const SmallRadicalValue& denominator) const {
        const auto inverse = inverseN(denominator, generatorCount_);
        if (!inverse)
            return std::nullopt;
        return multiply(numerator, *inverse);
    }

    [[nodiscard]] bool isZero(const SmallRadicalValue& value) const noexcept {
        const std::size_t limit = std::size_t{1} << generatorCount_;
        for (std::size_t i = 0; i < limit; ++i)
            if (!value.coefficient[i].isZero())
                return false;
        return true;
    }

    [[nodiscard]] bool equal(
        const SmallRadicalValue& lhs,
        const SmallRadicalValue& rhs) const noexcept {
        const std::size_t limit = std::size_t{1} << generatorCount_;
        for (std::size_t i = 0; i < limit; ++i)
            if (lhs.coefficient[i] != rhs.coefficient[i])
                return false;
        return true;
    }

    [[nodiscard]] std::optional<Rational> rationalValue(
        const SmallRadicalValue& value) const {
        const std::size_t limit = std::size_t{1} << generatorCount_;
        for (std::size_t i = 1; i < limit; ++i)
            if (!value.coefficient[i].isZero())
                return std::nullopt;
        return value.coefficient[0];
    }

    [[nodiscard]] ExactSignState sign(const SmallRadicalValue& value) const {
        return signN(value, generatorCount_);
    }

    [[nodiscard]] Expr expression(
        const SmallRadicalValue& value,
        const evaluation::BuiltinRegistry& builtins) const {
        std::vector<Expr> terms;
        const std::size_t limit = std::size_t{1} << generatorCount_;
        for (std::size_t mask = 0; mask < limit; ++mask) {
            const Rational& coefficient = value.coefficient[mask];
            if (coefficient.isZero())
                continue;

            std::vector<Expr> factors;
            if (mask == 0 || coefficient != Rational{BigInt{1}})
                factors.emplace_back(Number{coefficient});
            for (std::size_t bit = 0; bit < generatorCount_; ++bit) {
                if ((mask & (std::size_t{1} << bit)) == 0)
                    continue;
                factors.emplace_back(Expr::call(
                    builtins.symbol(BuiltinId::Sqrt),
                    {Expr{Number{generators_[bit]}}}));
            }

            if (factors.size() == 1)
                terms.push_back(std::move(factors.front()));
            else
                terms.push_back(Expr::call(
                    builtins.symbol(BuiltinId::Multiply), std::move(factors)));
        }
        if (terms.empty())
            return integer(0);
        if (terms.size() == 1)
            return std::move(terms.front());
        return Expr::call(builtins.symbol(BuiltinId::Add), std::move(terms));
    }

private:
    std::array<Rational, 3> generators_{};
    std::size_t generatorCount_ = 0;

    [[nodiscard]] SmallRadicalValue multiplyN(
        const SmallRadicalValue& lhs,
        const SmallRadicalValue& rhs,
        std::size_t count) const {
        SmallRadicalValue result;
        const std::size_t limit = std::size_t{1} << count;
        for (std::size_t left = 0; left < limit; ++left) {
            if (lhs.coefficient[left].isZero())
                continue;
            for (std::size_t right = 0; right < limit; ++right) {
                if (rhs.coefficient[right].isZero())
                    continue;
                Rational coefficient = lhs.coefficient[left] * rhs.coefficient[right];
                const std::size_t overlap = left & right;
                for (std::size_t bit = 0; bit < count; ++bit)
                    if ((overlap & (std::size_t{1} << bit)) != 0)
                        coefficient *= generators_[bit];
                result.coefficient[left ^ right] += coefficient;
            }
        }
        return result;
    }

    [[nodiscard]] std::optional<SmallRadicalValue> inverseN(
        const SmallRadicalValue& value,
        std::size_t count) const {
        if (count == 0) {
            if (value.coefficient[0].isZero())
                return std::nullopt;
            SmallRadicalValue result;
            result.coefficient[0] = Rational{BigInt{1}} / value.coefficient[0];
            return result;
        }

        const std::size_t highBit = std::size_t{1} << (count - 1);
        SmallRadicalValue a;
        SmallRadicalValue b;
        for (std::size_t mask = 0; mask < highBit; ++mask) {
            a.coefficient[mask] = value.coefficient[mask];
            b.coefficient[mask] = value.coefficient[mask | highBit];
        }
        const auto aa = multiplyN(a, a, count - 1);
        auto bb = multiplyN(b, b, count - 1);
        for (std::size_t mask = 0; mask < highBit; ++mask)
            bb.coefficient[mask] *= generators_[count - 1];
        const auto norm = subtractN(aa, bb, count - 1);
        const auto inverseNorm = inverseN(norm, count - 1);
        if (!inverseNorm)
            return std::nullopt;

        const auto low = multiplyN(a, *inverseNorm, count - 1);
        auto high = multiplyN(b, *inverseNorm, count - 1);
        SmallRadicalValue result;
        for (std::size_t mask = 0; mask < highBit; ++mask) {
            result.coefficient[mask] = low.coefficient[mask];
            result.coefficient[mask | highBit] = -high.coefficient[mask];
        }
        return result;
    }

    [[nodiscard]] SmallRadicalValue subtractN(
        SmallRadicalValue lhs,
        const SmallRadicalValue& rhs,
        std::size_t count) const {
        const std::size_t limit = std::size_t{1} << count;
        for (std::size_t i = 0; i < limit; ++i)
            lhs.coefficient[i] -= rhs.coefficient[i];
        return lhs;
    }

    [[nodiscard]] ExactSignState signN(
        const SmallRadicalValue& value,
        std::size_t count) const {
        if (count == 0) {
            const Rational zero{BigInt{0}};
            if (value.coefficient[0] < zero)
                return ExactSignState::Negative;
            if (value.coefficient[0] > zero)
                return ExactSignState::Positive;
            return ExactSignState::Zero;
        }

        const std::size_t highBit = std::size_t{1} << (count - 1);
        SmallRadicalValue a;
        SmallRadicalValue b;
        for (std::size_t mask = 0; mask < highBit; ++mask) {
            a.coefficient[mask] = value.coefficient[mask];
            b.coefficient[mask] = value.coefficient[mask | highBit];
        }
        const ExactSignState aSign = signN(a, count - 1);
        const ExactSignState bSign = signN(b, count - 1);
        if (bSign == ExactSignState::Zero)
            return aSign;
        if (aSign == ExactSignState::Zero)
            return bSign; // sqrt(d)>0
        if (aSign == bSign)
            return aSign;

        // a と b*sqrt(d) が逆符号なら，|a| と |b|sqrt(d) を平方して比較できる。
        const auto aa = multiplyN(a, a, count - 1);
        auto bb = multiplyN(b, b, count - 1);
        for (std::size_t mask = 0; mask < highBit; ++mask)
            bb.coefficient[mask] *= generators_[count - 1];
        const ExactSignState magnitude = signN(subtractN(aa, bb, count - 1), count - 1);
        if (magnitude == ExactSignState::Zero)
            return ExactSignState::Zero;
        return magnitude == ExactSignState::Positive ? aSign : bSign;
    }
};

// Exact geometry generated by the three-constraint circle command commonly lives in a
// small multiquadratic field such as Q(sqrt(2), sqrt(5)).  Keep those expressions in the
// same bounded representation used by the construction solver instead of promoting a
// line-circle discriminant to the general AlgebraicNumber machinery.
[[nodiscard]] std::optional<SmallRadicalValue> parseSmallRadicalExpression(
    const Expr& expression,
    SmallRadicalField& field,
    const evaluation::BuiltinRegistry& builtins) {
    if (expression.isNumber() && expression.asNumber().isReal())
        return field.rational(expression.asNumber().asReal().toRational());
    if (!expression.isCall())
        return std::nullopt;

    const auto& call = expression.asCall();
    const auto is = [&](BuiltinId id) { return call.head.sameIdentity(builtins.symbol(id)); };
    if (is(BuiltinId::Sqrt) && call.arguments.size() == 1) {
        const auto radicand = parseSmallRadicalExpression(call.arguments.front(), field, builtins);
        const auto rational = radicand ? field.rationalValue(*radicand) : std::nullopt;
        return rational ? field.squareRoot(*rational) : std::nullopt;
    }
    if (is(BuiltinId::Negate) && call.arguments.size() == 1) {
        const auto value = parseSmallRadicalExpression(call.arguments.front(), field, builtins);
        return value ? std::optional<SmallRadicalValue>{field.negate(*value)} : std::nullopt;
    }
    if ((is(BuiltinId::Add) || is(BuiltinId::Subtract)) && call.arguments.size() >= 2) {
        auto result = parseSmallRadicalExpression(call.arguments.front(), field, builtins);
        if (!result)
            return std::nullopt;
        for (std::size_t i = 1; i < call.arguments.size(); ++i) {
            const auto rhs = parseSmallRadicalExpression(call.arguments[i], field, builtins);
            if (!rhs)
                return std::nullopt;
            result = is(BuiltinId::Add)
                ? field.add(std::move(*result), *rhs)
                : field.subtract(std::move(*result), *rhs);
        }
        return result;
    }
    if (is(BuiltinId::Multiply) && call.arguments.size() >= 2) {
        auto result = parseSmallRadicalExpression(call.arguments.front(), field, builtins);
        if (!result)
            return std::nullopt;
        for (std::size_t i = 1; i < call.arguments.size(); ++i) {
            const auto rhs = parseSmallRadicalExpression(call.arguments[i], field, builtins);
            if (!rhs)
                return std::nullopt;
            result = field.multiply(*result, *rhs);
        }
        return result;
    }
    if (is(BuiltinId::Divide) && call.arguments.size() == 2) {
        const auto numerator = parseSmallRadicalExpression(call.arguments[0], field, builtins);
        const auto denominator = parseSmallRadicalExpression(call.arguments[1], field, builtins);
        if (!numerator || !denominator)
            return std::nullopt;
        return field.divide(*numerator, *denominator);
    }
    return std::nullopt;
}

// 小さいexact一次系のrankだけを求める。除算を使わないfraction-free消去なので，
// 係数行列と拡大行列を同じ規則で比較でき，det=0を「解なし」と早合点しない。
template<std::size_t Rows, std::size_t Columns>
[[nodiscard]] std::size_t smallRadicalRank(
    const SmallRadicalField& field,
    std::array<std::array<SmallRadicalValue, Columns>, Rows> matrix) {
    std::size_t rank = 0;
    for (std::size_t column = 0; column < Columns && rank < Rows; ++column) {
        std::size_t pivot = rank;
        while (pivot < Rows && field.isZero(matrix[pivot][column]))
            ++pivot;
        if (pivot == Rows)
            continue;
        if (pivot != rank)
            std::swap(matrix[pivot], matrix[rank]);

        const SmallRadicalValue pivotValue = matrix[rank][column];
        for (std::size_t row = rank + 1; row < Rows; ++row) {
            const SmallRadicalValue factor = matrix[row][column];
            if (field.isZero(factor))
                continue;
            for (std::size_t current = column; current < Columns; ++current) {
                matrix[row][current] = field.subtract(
                    field.multiply(matrix[row][current], pivotValue),
                    field.multiply(matrix[rank][current], factor));
            }
        }
        ++rank;
    }
    return rank;
}

struct RationalLineEquation final {
    Rational a{BigInt{0}};
    Rational b{BigInt{0}};
    Rational c{BigInt{0}};
    Rational normSquared{BigInt{0}};
};

[[nodiscard]] std::optional<Rational> rationalScalar(const Expr& value) {
    if (!value.isNumber() || !value.asNumber().isReal())
        return std::nullopt;
    return value.asNumber().asReal().toRational();
}

[[nodiscard]] std::optional<RationalLineEquation> rationalLineEquation(const ExactLine2D& line) {
    const auto x0 = rationalScalar(line.first.x);
    const auto y0 = rationalScalar(line.first.y);
    const auto x1 = rationalScalar(line.second.x);
    const auto y1 = rationalScalar(line.second.y);
    if (!x0 || !y0 || !x1 || !y1)
        return std::nullopt;

    Rational a = *y0 - *y1;
    Rational b = *x1 - *x0;
    Rational c = *x0 * *y1 - *x1 * *y0;
    if (a.isZero() && b.isZero())
        return std::nullopt;

    // 同じ直線をどの二点で定義してもnormを膨らませないようscaleを落とす。
    // a!=0ならa=1，vertical/horizontalの残りはb=1に正規化する。
    const Rational scale = a.isZero() ? b : a;
    a /= scale;
    b /= scale;
    c /= scale;
    return RationalLineEquation{a, b, c, a * a + b * b};
}

[[nodiscard]] std::optional<GeometryQueryResult> circlesTangentToThreeRationalLines(
    const std::vector<ExactLine2D>& lines,
    const evaluation::BuiltinRegistry& builtins) {
    if (lines.size() != 3)
        return std::nullopt;
    std::array<RationalLineEquation, 3> equations;
    for (std::size_t i = 0; i < lines.size(); ++i) {
        const auto equation = rationalLineEquation(lines[i]);
        if (!equation)
            return std::nullopt;
        equations[i] = *equation;
    }

    SmallRadicalField field;
    std::array<SmallRadicalValue, 3> norms;
    for (std::size_t i = 0; i < norms.size(); ++i) {
        const auto root = field.squareRoot(equations[i].normSquared);
        if (!root)
            return std::nullopt;
        norms[i] = *root;
    }

    using Row = std::array<SmallRadicalValue, 3>;
    const auto determinant = [&](const std::array<Row, 3>& matrix) {
        const auto positive = field.add(
            field.add(
                field.multiply(matrix[0][0], field.multiply(matrix[1][1], matrix[2][2])),
                field.multiply(matrix[0][1], field.multiply(matrix[1][2], matrix[2][0]))),
            field.multiply(matrix[0][2], field.multiply(matrix[1][0], matrix[2][1])));
        const auto negative = field.add(
            field.add(
                field.multiply(matrix[0][2], field.multiply(matrix[1][1], matrix[2][0])),
                field.multiply(matrix[0][0], field.multiply(matrix[1][2], matrix[2][1]))),
            field.multiply(matrix[0][1], field.multiply(matrix[1][0], matrix[2][2])));
        return field.subtract(positive, negative);
    };

    struct Candidate final {
        SmallRadicalValue h;
        SmallRadicalValue k;
        SmallRadicalValue radiusSquared;
    };
    std::vector<Candidate> exactCandidates;
    exactCandidates.reserve(4);
    bool infiniteFamily = false;

    // branch符号を全部反転するとcenterは同じでsigned radiusだけが反転する。
    // そこで第1lineを+側へ固定し，得たr<0は|r|へ戻せば8 branchを4回で尽くせる。
    for (const int secondSign : {-1, 1}) {
        for (const int thirdSign : {-1, 1}) {
            const std::array<int, 3> signs{1, secondSign, thirdSign};
            std::array<Row, 3> matrix;
            std::array<SmallRadicalValue, 3> rhs;
            for (std::size_t row = 0; row < 3; ++row) {
                matrix[row][0] = field.rational(equations[row].a);
                matrix[row][1] = field.rational(equations[row].b);
                matrix[row][2] = signs[row] < 0 ? norms[row] : field.negate(norms[row]);
                rhs[row] = field.rational(-equations[row].c);
            }

            const SmallRadicalValue det = determinant(matrix);
            if (field.isZero(det)) {
                std::array<std::array<SmallRadicalValue, 4>, 3> augmented;
                for (std::size_t row = 0; row < 3; ++row) {
                    for (std::size_t column = 0; column < 3; ++column)
                        augmented[row][column] = matrix[row][column];
                    augmented[row][3] = rhs[row];
                }
                const std::size_t coefficientRank = smallRadicalRank(field, matrix);
                const std::size_t augmentedRank = smallRadicalRank(field, augmented);
                if (coefficientRank == augmentedRank)
                    infiniteFamily = true;
                continue;
            }

            std::array<SmallRadicalValue, 3> solution;
            bool solved = true;
            for (std::size_t column = 0; column < 3; ++column) {
                auto replaced = matrix;
                for (std::size_t row = 0; row < 3; ++row)
                    replaced[row][column] = rhs[row];
                const auto quotient = field.divide(determinant(replaced), det);
                if (!quotient) {
                    solved = false;
                    break;
                }
                solution[column] = *quotient;
            }
            if (!solved)
                return std::nullopt;

            ExactSignState radiusSign = field.sign(solution[2]);
            if (radiusSign == ExactSignState::Zero)
                continue;
            if (radiusSign == ExactSignState::Negative)
                solution[2] = field.negate(solution[2]);
            else if (radiusSign != ExactSignState::Positive)
                return std::nullopt;

            const auto radiusSquared = field.multiply(solution[2], solution[2]);
            bool duplicate = false;
            for (const auto& existing : exactCandidates) {
                if (field.equal(existing.h, solution[0])
                    && field.equal(existing.k, solution[1])
                    && field.equal(existing.radiusSquared, radiusSquared)) {
                    duplicate = true;
                    break;
                }
            }
            if (!duplicate)
                exactCandidates.push_back({solution[0], solution[1], radiusSquared});
        }
    }

    if (infiniteFamily)
        return GeometryQueryResult{GeometryQueryStatus::Degenerate, {}};

    std::sort(exactCandidates.begin(), exactCandidates.end(), [&](const Candidate& lhs, const Candidate& rhs) {
        for (const auto& difference : {
                field.subtract(lhs.h, rhs.h),
                field.subtract(lhs.k, rhs.k),
                field.subtract(lhs.radiusSquared, rhs.radiusSquared)}) {
            const ExactSignState sign = field.sign(difference);
            if (sign == ExactSignState::Negative)
                return true;
            if (sign == ExactSignState::Positive)
                return false;
        }
        return false;
    });

    std::vector<GeometryValue> result;
    result.reserve(exactCandidates.size());
    for (const auto& candidate : exactCandidates) {
        result.emplace_back(ExactCircle2D{
            {field.expression(candidate.h, builtins), field.expression(candidate.k, builtins)},
            field.expression(candidate.radiusSquared, builtins)});
    }
    return GeometryQueryResult{GeometryQueryStatus::Success, std::move(result)};
}

[[nodiscard]] std::optional<GeometryQueryResult> circlesTangentToTwoRationalLinesWithRadius(
    const std::vector<ExactLine2D>& lines,
    const Rational& radius,
    const evaluation::BuiltinRegistry& builtins) {
    if (lines.size() != 2 || radius <= Rational{BigInt{0}})
        return std::nullopt;

    std::array<RationalLineEquation, 2> equations;
    for (std::size_t i = 0; i < lines.size(); ++i) {
        const auto equation = rationalLineEquation(lines[i]);
        if (!equation)
            return std::nullopt;
        equations[i] = *equation;
    }

    SmallRadicalField field;
    std::array<SmallRadicalValue, 2> norms;
    for (std::size_t i = 0; i < norms.size(); ++i) {
        const auto root = field.squareRoot(equations[i].normSquared);
        if (!root)
            return std::nullopt;
        norms[i] = *root;
    }

    const Rational determinant =
        equations[0].a * equations[1].b - equations[1].a * equations[0].b;
    if (determinant.isZero()) {
        // 平行線では中心を一点に決められない。各offset branchについて拡大列との
        // 整合性をexactに調べ，一つでも整合すれば解集合は直線状の無限族である。
        for (const int firstSign : {-1, 1}) {
            for (const int secondSign : {-1, 1}) {
                const auto rhs0 = field.subtract(
                    firstSign > 0
                        ? field.multiply(field.rational(radius), norms[0])
                        : field.negate(field.multiply(field.rational(radius), norms[0])),
                    field.rational(equations[0].c));
                const auto rhs1 = field.subtract(
                    secondSign > 0
                        ? field.multiply(field.rational(radius), norms[1])
                        : field.negate(field.multiply(field.rational(radius), norms[1])),
                    field.rational(equations[1].c));
                const auto aCompatibility = field.subtract(
                    field.multiply(field.rational(equations[0].a), rhs1),
                    field.multiply(field.rational(equations[1].a), rhs0));
                const auto bCompatibility = field.subtract(
                    field.multiply(field.rational(equations[0].b), rhs1),
                    field.multiply(field.rational(equations[1].b), rhs0));
                if (field.isZero(aCompatibility) && field.isZero(bCompatibility))
                    return GeometryQueryResult{GeometryQueryStatus::Degenerate, {}};
            }
        }
        return GeometryQueryResult{GeometryQueryStatus::Success, {}};
    }

    const auto detValue = field.rational(determinant);
    std::vector<GeometryValue> result;
    result.reserve(4);
    const Rational radiusSquared = radius * radius;

    for (const int firstSign : {-1, 1}) {
        for (const int secondSign : {-1, 1}) {
            // a*h+b*k+c = s*r*sqrt(a^2+b^2)
            const auto rhs0 = field.subtract(
                firstSign > 0
                    ? field.multiply(field.rational(radius), norms[0])
                    : field.negate(field.multiply(field.rational(radius), norms[0])),
                field.rational(equations[0].c));
            const auto rhs1 = field.subtract(
                secondSign > 0
                    ? field.multiply(field.rational(radius), norms[1])
                    : field.negate(field.multiply(field.rational(radius), norms[1])),
                field.rational(equations[1].c));

            const auto hNumerator = field.subtract(
                field.multiply(rhs0, field.rational(equations[1].b)),
                field.multiply(rhs1, field.rational(equations[0].b)));
            const auto kNumerator = field.subtract(
                field.multiply(field.rational(equations[0].a), rhs1),
                field.multiply(field.rational(equations[1].a), rhs0));
            const auto h = field.divide(hNumerator, detValue);
            const auto k = field.divide(kNumerator, detValue);
            if (!h || !k)
                return std::nullopt;

            bool duplicate = false;
            for (const GeometryValue& existingValue : result) {
                const auto* existing = std::get_if<ExactCircle2D>(&existingValue);
                if (!existing)
                    continue;
                const Expr hExpr = field.expression(*h, builtins);
                const Expr kExpr = field.expression(*k, builtins);
                if (existing->center.x == hExpr && existing->center.y == kExpr
                    && existing->radiusSquared == Expr{Number{radiusSquared}}) {
                    duplicate = true;
                    break;
                }
            }
            if (!duplicate) {
                result.emplace_back(ExactCircle2D{
                    {field.expression(*h, builtins), field.expression(*k, builtins)},
                    Expr{Number{radiusSquared}}});
            }
        }
    }
    return GeometryQueryResult{GeometryQueryStatus::Success, std::move(result)};
}

[[nodiscard]] const ExactPoint2D* pointValue(const GeometryObject* object) {
    if (!object || object->evaluation.status != GeometryEvaluationStatus::Defined
        || !object->evaluation.value)
        return nullptr;
    return std::get_if<ExactPoint2D>(&*object->evaluation.value);
}

} // namespace

std::optional<Expr> canonicalQuadraticSurdExpression(
    const Expr& expression,
    const evaluation::BuiltinRegistry& builtins) {
    const auto value = parseQuadraticSurd(expression, builtins);
    if (!value)
        return std::nullopt;
    return quadraticSurdExpr(*value, builtins);
}

GeometrySession::GeometrySession(
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles)
    : builtins_(builtins), mathematics_(mathematics), angles_(angles) {}

Expr GeometrySession::normalize(Expr expression) const {
    simplification::SimplificationContext context{builtins_, mathematics_, angles_};
    return simplification::Simplifier{}.simplify(std::move(expression), context);
}

bool GeometrySession::normalizeExactReal(Expr& expression) const {
    expression = normalize(std::move(expression));
    const mathematics::ValueFacts facts = mathematics::inferValueFacts(
        expression, builtins_, mathematics_);
    return facts.exact && facts.isProvablyReal();
}

GeometryMutationResult GeometrySession::addFreePoint(
    GeometryObjectId id,
    Expr x,
    Expr y) {
    if (!normalizeExactReal(x) || !normalizeExactReal(y))
        return {GeometryMutationStatus::InvalidScalar, {}};

    return addObject(
        id,
        GeometryObjectKind::FreePoint,
        FreePointDefinition{ExactPoint2D{std::move(x), std::move(y)}},
        {});
}

GeometryMutationResult GeometrySession::addFreePoint(
    GeometryObjectId id,
    Rational x,
    Rational y) {
    return addFreePoint(id, exactNumber(std::move(x)), exactNumber(std::move(y)));
}

GeometryMutationResult GeometrySession::addMidpoint(
    GeometryObjectId id,
    GeometryObjectId first,
    GeometryObjectId second) {
    return addObject(
        id,
        GeometryObjectKind::Midpoint,
        MidpointDefinition{first, second},
        {first, second});
}

GeometryMutationResult GeometrySession::addSegment(
    GeometryObjectId id,
    GeometryObjectId start,
    GeometryObjectId end) {
    return addObject(
        id,
        GeometryObjectKind::Segment,
        SegmentDefinition{start, end},
        {start, end});
}

GeometryMutationResult GeometrySession::addLine(
    GeometryObjectId id,
    GeometryObjectId first,
    GeometryObjectId second) {
    return addObject(
        id,
        GeometryObjectKind::Line,
        LineDefinition{first, second},
        {first, second});
}

GeometryMutationResult GeometrySession::addExplicitLine(
    GeometryObjectId id,
    ExactPoint2D first,
    ExactPoint2D second) {
    if (!normalizeExactReal(first.x) || !normalizeExactReal(first.y)
        || !normalizeExactReal(second.x) || !normalizeExactReal(second.y))
        return {GeometryMutationStatus::InvalidScalar, {}};

    return addObject(
        id,
        GeometryObjectKind::Line,
        ExplicitLineDefinition{ExactLine2D{std::move(first), std::move(second)}},
        {});
}

GeometryMutationResult GeometrySession::addCircleByCenterRadius(
    GeometryObjectId id,
    GeometryObjectId center,
    Expr radius) {
    if (!normalizeExactReal(radius))
        return {GeometryMutationStatus::InvalidScalar, {}};

    const ExactSignState radiusSign = exactSignState(radius, builtins_, mathematics_);
    if (radiusSign == ExactSignState::Negative || radiusSign == ExactSignState::Zero)
        return {GeometryMutationStatus::InvalidRadius, {}};

    return addObject(
        id,
        GeometryObjectKind::Circle,
        CircleCenterRadiusDefinition{center, std::move(radius)},
        {center});
}

GeometryMutationResult GeometrySession::addCircleByCenterPoint(
    GeometryObjectId id,
    GeometryObjectId center,
    GeometryObjectId point) {
    return addObject(
        id,
        GeometryObjectKind::Circle,
        CircleCenterPointDefinition{center, point},
        {center, point});
}

GeometryMutationResult GeometrySession::updateFreePoint(
    GeometryObjectId id,
    Expr x,
    Expr y) {
    auto iterator = objects_.find(id);
    if (iterator == objects_.end())
        return {GeometryMutationStatus::NotFound, {}};
    if (iterator->second.kind != GeometryObjectKind::FreePoint)
        return {GeometryMutationStatus::NotFreePoint, {}};
    if (!normalizeExactReal(x) || !normalizeExactReal(y))
        return {GeometryMutationStatus::InvalidScalar, {}};

    iterator->second.definition = FreePointDefinition{
        ExactPoint2D{std::move(x), std::move(y)}};
    iterator->second.evaluation = evaluate(iterator->second);
    return {GeometryMutationStatus::Success, recomputeFrom(id)};
}

GeometryMutationResult GeometrySession::updateFreePoint(
    GeometryObjectId id,
    Rational x,
    Rational y) {
    return updateFreePoint(id, exactNumber(std::move(x)), exactNumber(std::move(y)));
}


GeometryMutationResult GeometrySession::updateMidpoint(
    GeometryObjectId id,
    GeometryObjectId first,
    GeometryObjectId second) {
    return replaceObjectDefinition(
        id,
        GeometryObjectKind::Midpoint,
        MidpointDefinition{first, second},
        {first, second});
}

GeometryMutationResult GeometrySession::updateSegment(
    GeometryObjectId id,
    GeometryObjectId start,
    GeometryObjectId end) {
    return replaceObjectDefinition(
        id,
        GeometryObjectKind::Segment,
        SegmentDefinition{start, end},
        {start, end});
}

GeometryMutationResult GeometrySession::updateLine(
    GeometryObjectId id,
    GeometryObjectId first,
    GeometryObjectId second) {
    return replaceObjectDefinition(
        id,
        GeometryObjectKind::Line,
        LineDefinition{first, second},
        {first, second});
}

GeometryMutationResult GeometrySession::updateCircleByCenterRadius(
    GeometryObjectId id,
    GeometryObjectId center,
    Expr radius) {
    if (!normalizeExactReal(radius))
        return {GeometryMutationStatus::InvalidScalar, {}};
    const ExactSignState radiusSign = exactSignState(radius, builtins_, mathematics_);
    if (radiusSign == ExactSignState::Negative || radiusSign == ExactSignState::Zero)
        return {GeometryMutationStatus::InvalidRadius, {}};
    return replaceObjectDefinition(
        id,
        GeometryObjectKind::Circle,
        CircleCenterRadiusDefinition{center, std::move(radius)},
        {center});
}

GeometryMutationResult GeometrySession::updateCircleByCenterPoint(
    GeometryObjectId id,
    GeometryObjectId center,
    GeometryObjectId point) {
    return replaceObjectDefinition(
        id,
        GeometryObjectKind::Circle,
        CircleCenterPointDefinition{center, point},
        {center, point});
}

GeometryQueryResult GeometrySession::intersections(
    GeometryObjectId firstId,
    GeometryObjectId secondId) const {
    const GeometryObject* firstObject = find(firstId);
    const GeometryObject* secondObject = find(secondId);
    if (!firstObject || !secondObject)
        return {GeometryQueryStatus::NotFound, {}};
    if (firstObject->evaluation.status == GeometryEvaluationStatus::Degenerate
        || secondObject->evaluation.status == GeometryEvaluationStatus::Degenerate)
        return {GeometryQueryStatus::Degenerate, {}};
    if (firstObject->evaluation.status != GeometryEvaluationStatus::Defined
        || secondObject->evaluation.status != GeometryEvaluationStatus::Defined
        || !firstObject->evaluation.value || !secondObject->evaluation.value)
        return {GeometryQueryStatus::Unresolved, {}};
    return intersections(*firstObject->evaluation.value, *secondObject->evaluation.value);
}

GeometryQueryResult GeometrySession::intersections(
    const GeometryValue& first,
    const GeometryValue& second) const {
    const auto binary = [&](BuiltinId id, Expr lhs, Expr rhs) {
        return normalize(Expr::call(
            builtins_.symbol(id), {std::move(lhs), std::move(rhs)}));
    };
    const auto add = [&](Expr lhs, Expr rhs) {
        return binary(BuiltinId::Add, std::move(lhs), std::move(rhs));
    };
    const auto subtract = [&](Expr lhs, Expr rhs) {
        return binary(BuiltinId::Subtract, std::move(lhs), std::move(rhs));
    };
    const auto multiply = [&](Expr lhs, Expr rhs) {
        return binary(BuiltinId::Multiply, std::move(lhs), std::move(rhs));
    };
    const auto divide = [&](Expr lhs, Expr rhs) {
        return binary(BuiltinId::Divide, std::move(lhs), std::move(rhs));
    };
    const auto negate = [&](Expr value) {
        return normalize(Expr::call(builtins_.symbol(BuiltinId::Negate), {std::move(value)}));
    };
    const auto square = [&](Expr value) {
        return binary(BuiltinId::Power, std::move(value), integer(2));
    };
    const auto sqrt = [&](Expr value) {
        return normalize(Expr::call(builtins_.symbol(BuiltinId::Sqrt), {std::move(value)}));
    };
    const auto signState = [&](Expr value) {
        value = normalize(std::move(value));
        return exactSignState(value, builtins_, mathematics_);
    };
    const auto cross = [&](Expr ax, Expr ay, Expr bx, Expr by) {
        return subtract(multiply(std::move(ax), std::move(by)),
            multiply(std::move(ay), std::move(bx)));
    };
    const auto pointAt = [&](const ExactLine2D& line, const Expr& t) {
        Expr dx = subtract(line.second.x, line.first.x);
        Expr dy = subtract(line.second.y, line.first.y);
        return ExactPoint2D{
            add(line.first.x, multiply(t, std::move(dx))),
            add(line.first.y, multiply(t, std::move(dy)))};
    };
    const auto segmentContainsParameter = [&](const Expr& t) -> std::optional<bool> {
        const ExactSignState lower = signState(t);
        const ExactSignState upper = signState(subtract(integer(1), t));
        if (lower == ExactSignState::Negative || upper == ExactSignState::Negative)
            return false;
        if ((lower == ExactSignState::Zero || lower == ExactSignState::Positive)
            && (upper == ExactSignState::Zero || upper == ExactSignState::Positive))
            return true;
        return std::nullopt;
    };

    struct LineOperand final {
        ExactLine2D line;
        bool isSegment = false;
    };
    const auto lineOperand = [](const GeometryValue& value) -> std::optional<LineOperand> {
        if (const auto* line = std::get_if<ExactLine2D>(&value))
            return LineOperand{*line, false};
        if (const auto* segment = std::get_if<ExactSegment2D>(&value))
            return LineOperand{ExactLine2D{segment->start, segment->end}, true};
        return std::nullopt;
    };

    const auto firstLine = lineOperand(first);
    const auto secondLine = lineOperand(second);
    const auto* firstCircle = std::get_if<ExactCircle2D>(&first);
    const auto* secondCircle = std::get_if<ExactCircle2D>(&second);

    if (firstLine && secondLine) {
        Expr rx = subtract(firstLine->line.second.x, firstLine->line.first.x);
        Expr ry = subtract(firstLine->line.second.y, firstLine->line.first.y);
        Expr sx = subtract(secondLine->line.second.x, secondLine->line.first.x);
        Expr sy = subtract(secondLine->line.second.y, secondLine->line.first.y);
        Expr qpx = subtract(secondLine->line.first.x, firstLine->line.first.x);
        Expr qpy = subtract(secondLine->line.first.y, firstLine->line.first.y);
        Expr denominator = cross(rx, ry, sx, sy);
        const ExactSignState denominatorSign = signState(denominator);
        if (denominatorSign == ExactSignState::Unknown)
            return {GeometryQueryStatus::Unresolved, {}};
        if (denominatorSign == ExactSignState::Zero) {
            const ExactSignState collinear = signState(cross(qpx, qpy, rx, ry));
            if (collinear == ExactSignState::Unknown)
                return {GeometryQueryStatus::Unresolved, {}};
            return collinear == ExactSignState::Zero
                ? GeometryQueryResult{GeometryQueryStatus::Degenerate, {}}
                : GeometryQueryResult{};
        }

        Expr t = divide(cross(qpx, qpy, sx, sy), denominator);
        Expr u = divide(cross(qpx, qpy, rx, ry), denominator);
        if (firstLine->isSegment) {
            const auto inside = segmentContainsParameter(t);
            if (!inside)
                return {GeometryQueryStatus::Unresolved, {}};
            if (!*inside)
                return {};
        }
        if (secondLine->isSegment) {
            const auto inside = segmentContainsParameter(u);
            if (!inside)
                return {GeometryQueryStatus::Unresolved, {}};
            if (!*inside)
                return {};
        }
        return {GeometryQueryStatus::Success, {GeometryValue{pointAt(firstLine->line, t)}}};
    }

    const auto lineCircle = [&](const LineOperand& line, const ExactCircle2D& circle)
        -> GeometryQueryResult {
        // mmPlotのmouse由来geometryや凍結した接線は，多くの場合すべてRationalである。
        // その場合にExprの展開・Simplifier・AlgebraicNumberを経由すると，巨大な分数係数で
        // 接線判定（二重根）だけでも極端に高コストになる。まずQ上で二次式を直接計算し，
        // 判別式の符号をRationalのexact orderだけで決める。特に接点ではD=0が即座に確定する。
        const auto rationalOf = [](const Expr& value) -> std::optional<Rational> {
            if (!value.isNumber() || !value.asNumber().isReal())
                return std::nullopt;
            return value.asNumber().asReal().toRational();
        };
        const auto x0 = rationalOf(line.line.first.x);
        const auto y0 = rationalOf(line.line.first.y);
        const auto x1 = rationalOf(line.line.second.x);
        const auto y1 = rationalOf(line.line.second.y);
        const auto cx = rationalOf(circle.center.x);
        const auto cy = rationalOf(circle.center.y);
        const auto r2 = rationalOf(circle.radiusSquared);
        if (x0 && y0 && x1 && y1 && cx && cy && r2) {
            const Rational rdx = *x1 - *x0;
            const Rational rdy = *y1 - *y0;
            const Rational rfx = *x0 - *cx;
            const Rational rfy = *y0 - *cy;
            const Rational ra = rdx * rdx + rdy * rdy;
            if (ra.isZero())
                return {GeometryQueryStatus::Degenerate, {}};

            const Rational rb = Rational{BigInt{2}} * (rfx * rdx + rfy * rdy);
            const Rational rc = rfx * rfx + rfy * rfy - *r2;
            const Rational rd = rb * rb - Rational{BigInt{4}} * ra * rc;
            const Rational zero{BigInt{0}};
            if (rd < zero)
                return {};

            if (rd.isZero()) {
                const Rational rt = -rb / (Rational{BigInt{2}} * ra);
                if (line.isSegment && (rt < zero || rt > Rational{BigInt{1}}))
                    return {};
                ExactPoint2D point{
                    exactNumber(*x0 + rt * rdx),
                    exactNumber(*y0 + rt * rdy)};
                return {GeometryQueryStatus::Success, {GeometryValue{std::move(point)}}};
            }

            // 2交点の場合も判別式の符号まではQ上で決められる。座標にsqrt(D)が必要なので，
            // ここから先だけ通常のExpr表現へ戻す。
            const Expr aExpr = exactNumber(ra);
            const Expr bExpr = exactNumber(rb);
            const Expr dExpr = exactNumber(rd);
            const Expr denominator = multiply(integer(2), aExpr);
            Expr root = sqrt(dExpr);
            std::vector<Expr> parameters;
            parameters.push_back(divide(subtract(negate(bExpr), root), denominator));
            parameters.push_back(divide(add(negate(bExpr), root), denominator));

            GeometryQueryResult result;
            for (const Expr& parameter : parameters) {
                if (line.isSegment) {
                    const auto inside = segmentContainsParameter(parameter);
                    if (!inside)
                        return {GeometryQueryStatus::Unresolved, {}};
                    if (!*inside)
                        continue;
                }
                result.candidates.emplace_back(pointAt(line.line, parameter));
            }
            return result;
        }

        // Three Constraintsから得た円の中心は，複数の独立な平方根を含み得る。
        // 例: Q(sqrt(2),sqrt(5)) の中心を持つ半径2の円と y=x+2 は接するが，
        // 単一surd fast pathでは表現できず，一般AlgebraicNumberのD=0判定が非常に重い。
        // 既存のbounded multiquadratic field（最大3 generator）で判別式を直接計算し，
        // D=0/負をexactに即決する。正のDで平方根を新たに要する場合だけ従来経路へ戻す。
        SmallRadicalField smallField;
        const auto mx0 = parseSmallRadicalExpression(line.line.first.x, smallField, builtins_);
        const auto my0 = parseSmallRadicalExpression(line.line.first.y, smallField, builtins_);
        const auto mx1 = parseSmallRadicalExpression(line.line.second.x, smallField, builtins_);
        const auto my1 = parseSmallRadicalExpression(line.line.second.y, smallField, builtins_);
        const auto mcx = parseSmallRadicalExpression(circle.center.x, smallField, builtins_);
        const auto mcy = parseSmallRadicalExpression(circle.center.y, smallField, builtins_);
        const auto mr2 = parseSmallRadicalExpression(circle.radiusSquared, smallField, builtins_);
        if (mx0 && my0 && mx1 && my1 && mcx && mcy && mr2) {
            const auto mdx = smallField.subtract(*mx1, *mx0);
            const auto mdy = smallField.subtract(*my1, *my0);
            const auto mfx = smallField.subtract(*mx0, *mcx);
            const auto mfy = smallField.subtract(*my0, *mcy);
            const auto ma = smallField.add(
                smallField.multiply(mdx, mdx), smallField.multiply(mdy, mdy));
            if (smallField.isZero(ma))
                return {GeometryQueryStatus::Degenerate, {}};

            const auto two = smallField.rational(Rational{BigInt{2}});
            const auto four = smallField.rational(Rational{BigInt{4}});
            const auto mb = smallField.multiply(two, smallField.add(
                smallField.multiply(mfx, mdx), smallField.multiply(mfy, mdy)));
            const auto mc = smallField.subtract(smallField.add(
                smallField.multiply(mfx, mfx), smallField.multiply(mfy, mfy)), *mr2);
            const auto discriminant = smallField.subtract(
                smallField.multiply(mb, mb),
                smallField.multiply(four, smallField.multiply(ma, mc)));
            const ExactSignState discriminantSign = smallField.sign(discriminant);
            if (discriminantSign == ExactSignState::Negative)
                return {};
            if (discriminantSign == ExactSignState::Zero) {
                const auto denominator = smallField.multiply(two, ma);
                const auto parameter = smallField.divide(
                    smallField.negate(mb), denominator);
                if (!parameter)
                    return {GeometryQueryStatus::Unresolved, {}};
                if (line.isSegment) {
                    const ExactSignState lower = smallField.sign(*parameter);
                    const ExactSignState upper = smallField.sign(
                        smallField.subtract(smallField.rational(Rational{BigInt{1}}), *parameter));
                    if (lower == ExactSignState::Negative || upper == ExactSignState::Negative)
                        return {};
                }
                const auto px = smallField.add(*mx0, smallField.multiply(*parameter, mdx));
                const auto py = smallField.add(*my0, smallField.multiply(*parameter, mdy));
                ExactPoint2D point{
                    smallField.expression(px, builtins_),
                    smallField.expression(py, builtins_)};
                return {GeometryQueryStatus::Success, {GeometryValue{std::move(point)}}};
            }
        }

        // Rationalではないが同一二次拡大 Q(sqrt(r)) に収まる線は，判別式だけを
        // 小さなsurd算術で計算する。mmPlotのTangentが生成した一次Formulaを再parseした
        // 場合が典型で，D=0なら一般Simplifier/AlgebraicNumberを一切起動せず接点を返せる。
        const auto sx0 = parseQuadraticSurd(line.line.first.x, builtins_);
        const auto sy0 = parseQuadraticSurd(line.line.first.y, builtins_);
        const auto sx1 = parseQuadraticSurd(line.line.second.x, builtins_);
        const auto sy1 = parseQuadraticSurd(line.line.second.y, builtins_);
        const auto scx = parseQuadraticSurd(circle.center.x, builtins_);
        const auto scy = parseQuadraticSurd(circle.center.y, builtins_);
        const auto sr2 = parseQuadraticSurd(circle.radiusSquared, builtins_);
        if (sx0 && sy0 && sx1 && sy1 && scx && scy && sr2) {
            const auto sdx = surdSubtract(*sx1, *sx0);
            const auto sdy = surdSubtract(*sy1, *sy0);
            const auto sfx = surdSubtract(*sx0, *scx);
            const auto sfy = surdSubtract(*sy0, *scy);
            if (sdx && sdy && sfx && sfy) {
                const auto dx2 = surdMultiply(*sdx, *sdx);
                const auto dy2 = surdMultiply(*sdy, *sdy);
                const auto fxDx = surdMultiply(*sfx, *sdx);
                const auto fyDy = surdMultiply(*sfy, *sdy);
                const auto fx2 = surdMultiply(*sfx, *sfx);
                const auto fy2 = surdMultiply(*sfy, *sfy);
                if (dx2 && dy2 && fxDx && fyDy && fx2 && fy2) {
                    const auto qa = surdAdd(*dx2, *dy2);
                    const auto qbHalf = surdAdd(*fxDx, *fyDy);
                    const auto qcSum = surdAdd(*fx2, *fy2);
                    if (qa && qbHalf && qcSum) {
                        QuadraticSurd two{Rational{BigInt{2}}, Rational{BigInt{0}}, Rational{BigInt{0}}};
                        QuadraticSurd four{Rational{BigInt{4}}, Rational{BigInt{0}}, Rational{BigInt{0}}};
                        const auto qb = surdMultiply(two, *qbHalf);
                        const auto qc = surdSubtract(*qcSum, *sr2);
                        if (qb && qc && !qa->isZero()) {
                            const auto b2 = surdMultiply(*qb, *qb);
                            const auto ac = surdMultiply(*qa, *qc);
                            const auto fourAc = ac ? surdMultiply(four, *ac) : std::nullopt;
                            const auto disc = b2 && fourAc ? surdSubtract(*b2, *fourAc) : std::nullopt;
                            if (disc && disc->isZero()) {
                                QuadraticSurd minusB = *qb;
                                minusB.rational = -minusB.rational;
                                minusB.radicalCoefficient = -minusB.radicalCoefficient;
                                const auto twoA = surdMultiply(two, *qa);
                                const auto parameter = twoA ? surdDivide(minusB, *twoA) : std::nullopt;
                                if (parameter) {
                                    if (line.isSegment) {
                                        // tの大小判定は一般surd orderをここでは導入しない。
                                        // Rationalなら即判定し，それ以外は既存exact predicateへ任せる。
                                        if (!parameter->hasRadical()) {
                                            const Rational zero{BigInt{0}};
                                            const Rational one{BigInt{1}};
                                            if (parameter->rational < zero || parameter->rational > one)
                                                return {};
                                        }
                                        else {
                                            const auto inside = segmentContainsParameter(
                                                quadraticSurdExpr(*parameter, builtins_));
                                            if (!inside)
                                                return {GeometryQueryStatus::Unresolved, {}};
                                            if (!*inside)
                                                return {};
                                        }
                                    }
                                    const auto tx = surdMultiply(*parameter, *sdx);
                                    const auto ty = surdMultiply(*parameter, *sdy);
                                    const auto px = tx ? surdAdd(*sx0, *tx) : std::nullopt;
                                    const auto py = ty ? surdAdd(*sy0, *ty) : std::nullopt;
                                    if (px && py) {
                                        ExactPoint2D point{
                                            quadraticSurdExpr(*px, builtins_),
                                            quadraticSurdExpr(*py, builtins_)};
                                        return {GeometryQueryStatus::Success,
                                            {GeometryValue{std::move(point)}}};
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }

        Expr dx = subtract(line.line.second.x, line.line.first.x);
        Expr dy = subtract(line.line.second.y, line.line.first.y);
        Expr fx = subtract(line.line.first.x, circle.center.x);
        Expr fy = subtract(line.line.first.y, circle.center.y);
        Expr a = add(square(dx), square(dy));
        const ExactSignState aSign = signState(a);
        if (aSign == ExactSignState::Zero)
            return {GeometryQueryStatus::Degenerate, {}};
        if (aSign != ExactSignState::Positive)
            return {GeometryQueryStatus::Unresolved, {}};

        Expr b = multiply(integer(2), add(multiply(fx, dx), multiply(fy, dy)));
        Expr c = subtract(add(square(fx), square(fy)), circle.radiusSquared);
        Expr discriminant = subtract(square(b), multiply(integer(4), multiply(a, c)));
        const ExactSignState discriminantSign = signState(discriminant);
        if (discriminantSign == ExactSignState::Negative)
            return {};
        if (discriminantSign == ExactSignState::Unknown)
            return {GeometryQueryStatus::Unresolved, {}};

        const Expr denominator = multiply(integer(2), a);
        std::vector<Expr> parameters;
        if (discriminantSign == ExactSignState::Zero) {
            parameters.push_back(divide(negate(b), denominator));
        }
        else {
            Expr root = sqrt(discriminant);
            parameters.push_back(divide(subtract(negate(b), root), denominator));
            parameters.push_back(divide(add(negate(b), root), denominator));
        }

        GeometryQueryResult result;
        for (const Expr& parameter : parameters) {
            if (line.isSegment) {
                const auto inside = segmentContainsParameter(parameter);
                if (!inside)
                    return {GeometryQueryStatus::Unresolved, {}};
                if (!*inside)
                    continue;
            }
            result.candidates.emplace_back(pointAt(line.line, parameter));
        }
        return result;
    };

    if (firstLine && secondCircle)
        return lineCircle(*firstLine, *secondCircle);
    if (firstCircle && secondLine)
        return lineCircle(*secondLine, *firstCircle);

    if (firstCircle && secondCircle) {
        Expr dx = subtract(secondCircle->center.x, firstCircle->center.x);
        Expr dy = subtract(secondCircle->center.y, firstCircle->center.y);
        Expr distanceSquared = add(square(dx), square(dy));
        const ExactSignState distanceSign = signState(distanceSquared);
        if (distanceSign == ExactSignState::Unknown)
            return {GeometryQueryStatus::Unresolved, {}};
        if (distanceSign == ExactSignState::Zero) {
            const ExactSignState radiusDifference = signState(
                subtract(firstCircle->radiusSquared, secondCircle->radiusSquared));
            if (radiusDifference == ExactSignState::Unknown)
                return {GeometryQueryStatus::Unresolved, {}};
            return radiusDifference == ExactSignState::Zero
                ? GeometryQueryResult{GeometryQueryStatus::Degenerate, {}}
                : GeometryQueryResult{};
        }

        Expr t = divide(
            add(subtract(firstCircle->radiusSquared, secondCircle->radiusSquared), distanceSquared),
            multiply(integer(2), distanceSquared));
        ExactPoint2D base{
            add(firstCircle->center.x, multiply(t, dx)),
            add(firstCircle->center.y, multiply(t, dy))};
        Expr heightSquared = subtract(
            divide(firstCircle->radiusSquared, distanceSquared), square(t));
        const ExactSignState heightSign = signState(heightSquared);
        if (heightSign == ExactSignState::Negative)
            return {};
        if (heightSign == ExactSignState::Unknown)
            return {GeometryQueryStatus::Unresolved, {}};
        if (heightSign == ExactSignState::Zero)
            return {GeometryQueryStatus::Success, {GeometryValue{std::move(base)}}};

        Expr height = sqrt(heightSquared);
        ExactPoint2D firstIntersection{
            subtract(base.x, multiply(height, dy)),
            add(base.y, multiply(height, dx))};
        ExactPoint2D secondIntersection{
            add(base.x, multiply(height, dy)),
            subtract(base.y, multiply(height, dx))};
        return {GeometryQueryStatus::Success,
            {GeometryValue{std::move(firstIntersection)}, GeometryValue{std::move(secondIntersection)}}};
    }

    return {GeometryQueryStatus::WrongKind, {}};
}

GeometryQueryResult GeometrySession::tangentsThroughPoint(
    GeometryObjectId pointId,
    GeometryObjectId circleId) const {
    const GeometryObject* pointObject = find(pointId);
    const GeometryObject* circleObject = find(circleId);
    if (!pointObject || !circleObject)
        return {GeometryQueryStatus::NotFound, {}};
    if (pointObject->evaluation.status == GeometryEvaluationStatus::Degenerate
        || circleObject->evaluation.status == GeometryEvaluationStatus::Degenerate)
        return {GeometryQueryStatus::Degenerate, {}};
    if (pointObject->evaluation.status != GeometryEvaluationStatus::Defined
        || circleObject->evaluation.status != GeometryEvaluationStatus::Defined
        || !pointObject->evaluation.value || !circleObject->evaluation.value)
        return {GeometryQueryStatus::Unresolved, {}};

    const auto* point = std::get_if<ExactPoint2D>(&*pointObject->evaluation.value);
    const auto* circle = std::get_if<ExactCircle2D>(&*circleObject->evaluation.value);
    if (!point || !circle)
        return {GeometryQueryStatus::WrongKind, {}};

    const auto binary = [&](BuiltinId id, Expr lhs, Expr rhs) {
        return normalize(Expr::call(
            builtins_.symbol(id), {std::move(lhs), std::move(rhs)}));
    };
    const auto add = [&](Expr lhs, Expr rhs) {
        return binary(BuiltinId::Add, std::move(lhs), std::move(rhs));
    };
    const auto subtract = [&](Expr lhs, Expr rhs) {
        return binary(BuiltinId::Subtract, std::move(lhs), std::move(rhs));
    };
    const auto multiply = [&](Expr lhs, Expr rhs) {
        return binary(BuiltinId::Multiply, std::move(lhs), std::move(rhs));
    };
    const auto divide = [&](Expr lhs, Expr rhs) {
        return binary(BuiltinId::Divide, std::move(lhs), std::move(rhs));
    };
    const auto square = [&](Expr value) {
        return binary(BuiltinId::Power, std::move(value), integer(2));
    };
    const auto sqrt = [&](Expr value) {
        return normalize(Expr::call(builtins_.symbol(BuiltinId::Sqrt), {std::move(value)}));
    };
    const auto signState = [&](Expr value) {
        value = normalize(std::move(value));
        return exactSignState(value, builtins_, mathematics_);
    };

    // FreePoint/Circleのmouse座標は通常Rationalである。接線作成時に巨大な分数を
    // Exprとして何度もsimplifyしてから符号判定すると，単純な距離比較にも不釣合いな
    // 時間が掛かるため，Q上で距離・内外判定とscaleを先に確定する。
    const auto rationalOf = [](const Expr& value) -> std::optional<Rational> {
        if (!value.isNumber() || !value.asNumber().isReal())
            return std::nullopt;
        return value.asNumber().asReal().toRational();
    };
    const auto px = rationalOf(point->x);
    const auto py = rationalOf(point->y);
    const auto cx = rationalOf(circle->center.x);
    const auto cy = rationalOf(circle->center.y);
    const auto r2 = rationalOf(circle->radiusSquared);
    if (px && py && cx && cy && r2) {
        const Rational rdx = *px - *cx;
        const Rational rdy = *py - *cy;
        const Rational distanceSquared = rdx * rdx + rdy * rdy;
        const Rational delta = distanceSquared - *r2;
        const Rational zero{BigInt{0}};
        if (delta < zero)
            return {};
        if (distanceSquared.isZero())
            return {GeometryQueryStatus::Unresolved, {}};

        // Query結果のLineは「接点そのもの」を二点目として保持する必要はない。
        // 非垂直接線は x=0,1 上の二点へcanonicalizeしておくと，mmPlotがf(x)へ
        // materializeした後も巨大な tangent-point 座標の比を毎回簡約せずに済む。
        // これにより後続の Formula×polynomial intersection が桁違いに軽くなる。
        const auto canonicalLineFromDirection = [&](QuadraticSurd vx, QuadraticSurd vy)
            -> std::optional<ExactLine2D> {
            if (vx.isZero()) {
                return ExactLine2D{
                    *point,
                    ExactPoint2D{point->x, exactNumber(*py + Rational{BigInt{1}})}};
            }
            const auto slope = surdDivide(vy, vx);
            if (!slope)
                return std::nullopt;
            const QuadraticSurd pointX{*px, {}, {}};
            const QuadraticSurd pointY{*py, {}, {}};
            const auto slopeTimesX = surdMultiply(*slope, pointX);
            if (!slopeTimesX)
                return std::nullopt;
            const auto intercept = surdSubtract(pointY, *slopeTimesX);
            if (!intercept)
                return std::nullopt;
            const auto yAtOne = surdAdd(*intercept, *slope);
            if (!yAtOne)
                return std::nullopt;
            return ExactLine2D{
                ExactPoint2D{exactNumber(Rational{BigInt{0}}), quadraticSurdExpr(*intercept, builtins_)},
                ExactPoint2D{exactNumber(Rational{BigInt{1}}), quadraticSurdExpr(*yAtOne, builtins_)}};
        };

        if (delta.isZero()) {
            const auto tangent = canonicalLineFromDirection(
                QuadraticSurd{-rdy, {}, {}},
                QuadraticSurd{rdx, {}, {}});
            if (!tangent)
                return {GeometryQueryStatus::Unresolved, {}};
            return {GeometryQueryStatus::Success, {GeometryValue{*tangent}}};
        }

        const Rational tangentRadicand = *r2 * delta;
        if (const auto exactRoot = mathematics::exactSquareRoot(
                numeric::RealNumber{tangentRadicand})) {
            const Rational root = exactRoot->toRational();
            const auto first = canonicalLineFromDirection(
                QuadraticSurd{-delta * rdx - root * rdy, {}, {}},
                QuadraticSurd{-delta * rdy + root * rdx, {}, {}});
            const auto second = canonicalLineFromDirection(
                QuadraticSurd{-delta * rdx + root * rdy, {}, {}},
                QuadraticSurd{-delta * rdy - root * rdx, {}, {}});
            if (!first || !second)
                return {GeometryQueryStatus::Unresolved, {}};
            return {GeometryQueryStatus::Success,
                {GeometryValue{*first}, GeometryValue{*second}}};
        }

        const auto first = canonicalLineFromDirection(
            QuadraticSurd{-delta * rdx, -rdy, tangentRadicand},
            QuadraticSurd{-delta * rdy, rdx, tangentRadicand});
        const auto second = canonicalLineFromDirection(
            QuadraticSurd{-delta * rdx, rdy, tangentRadicand},
            QuadraticSurd{-delta * rdy, -rdx, tangentRadicand});
        if (!first || !second)
            return {GeometryQueryStatus::Unresolved, {}};
        return {GeometryQueryStatus::Success,
            {GeometryValue{*first}, GeometryValue{*second}}};
    }

    Expr dx = subtract(point->x, circle->center.x);
    Expr dy = subtract(point->y, circle->center.y);
    Expr distanceSquared = add(square(dx), square(dy));
    Expr delta = subtract(distanceSquared, circle->radiusSquared);
    const ExactSignState deltaSign = signState(delta);
    if (deltaSign == ExactSignState::Negative)
        return {};
    if (deltaSign == ExactSignState::Unknown)
        return {GeometryQueryStatus::Unresolved, {}};

    if (deltaSign == ExactSignState::Zero) {
        ExactPoint2D second{
            subtract(point->x, dy),
            add(point->y, dx)};
        return {GeometryQueryStatus::Success,
            {GeometryValue{ExactLine2D{*point, std::move(second)}}}};
    }

    const ExactSignState distanceSign = signState(distanceSquared);
    if (distanceSign != ExactSignState::Positive)
        return {GeometryQueryStatus::Unresolved, {}};

    Expr radialScale = divide(circle->radiusSquared, distanceSquared);
    Expr tangentScale = divide(
        sqrt(multiply(circle->radiusSquared, delta)), distanceSquared);
    ExactPoint2D base{
        add(circle->center.x, multiply(radialScale, dx)),
        add(circle->center.y, multiply(radialScale, dy))};

    ExactPoint2D tangent1{
        subtract(base.x, multiply(tangentScale, dy)),
        add(base.y, multiply(tangentScale, dx))};
    ExactPoint2D tangent2{
        add(base.x, multiply(tangentScale, dy)),
        subtract(base.y, multiply(tangentScale, dx))};
    return {GeometryQueryStatus::Success,
        {GeometryValue{ExactLine2D{*point, std::move(tangent1)}},
         GeometryValue{ExactLine2D{*point, std::move(tangent2)}}}};
}


GeometryQueryResult GeometrySession::circlesFromThreeConstraints(
    const std::array<CircleThreeConstraint, 3>& constraints) const {
    const auto binary = [&](BuiltinId id, Expr lhs, Expr rhs) {
        return normalize(Expr::call(
            builtins_.symbol(id), {std::move(lhs), std::move(rhs)}));
    };
    const auto add = [&](Expr lhs, Expr rhs) {
        return binary(BuiltinId::Add, std::move(lhs), std::move(rhs));
    };
    const auto subtract = [&](Expr lhs, Expr rhs) {
        return binary(BuiltinId::Subtract, std::move(lhs), std::move(rhs));
    };
    const auto multiply = [&](Expr lhs, Expr rhs) {
        return binary(BuiltinId::Multiply, std::move(lhs), std::move(rhs));
    };
    const auto divide = [&](Expr lhs, Expr rhs) {
        return binary(BuiltinId::Divide, std::move(lhs), std::move(rhs));
    };
    const auto negate = [&](Expr value) {
        return normalize(Expr::call(builtins_.symbol(BuiltinId::Negate), {std::move(value)}));
    };
    const auto square = [&](Expr value) {
        return binary(BuiltinId::Power, std::move(value), integer(2));
    };
    const auto sqrt = [&](Expr value) {
        return normalize(Expr::call(builtins_.symbol(BuiltinId::Sqrt), {std::move(value)}));
    };
    const auto signState = [&](Expr value) {
        value = normalize(std::move(value));
        return exactSignState(value, builtins_, mathematics_);
    };
    const auto nonZeroState = [&](const Expr& value) {
        return signState(value);
    };

    // TTTがすべてRational lineなら，一般Expr simplificationへ入る前に小さい
    // multiquadratic fieldで直接解く。Formula tangentはx=0,1のcanonical lineへ
    // lowerされるため，mmPlotで最も頻出する三直線接円をここでms級へ落とせる。
    std::vector<ExactLine2D> rationalTangentLines;
    rationalTangentLines.reserve(3);
    bool allThreeAreLineTangents = true;
    for (std::size_t index = 0; index < constraints.size(); ++index) {
        const ExactLine2D* line = nullptr;
        if (const auto* objectTangent = std::get_if<CircleTangentConstraint>(&constraints[index])) {
            const GeometryObject* object = find(objectTangent->object);
            if (object && object->evaluation.status == GeometryEvaluationStatus::Defined
                && object->evaluation.value)
                line = std::get_if<ExactLine2D>(&*object->evaluation.value);
        }
        else if (const auto* geometryTangent =
                     std::get_if<CircleTangentGeometryConstraint>(&constraints[index])) {
            line = std::get_if<ExactLine2D>(&geometryTangent->support);
        }
        else {
            allThreeAreLineTangents = false;
            break;
        }

        if (!line || !rationalLineEquation(*line)) {
            allThreeAreLineTangents = false;
            break;
        }
        rationalTangentLines.push_back(*line);
    }
    if (allThreeAreLineTangents) {
        if (const auto fast = circlesTangentToThreeRationalLines(rationalTangentLines, builtins_))
            return *fast;
    }

    // TTR（2本のRational line + Rational radius）も一般Exprの3x3 Cramerへ
    // 入れる必要はない。offset line 2本の交点を4 branchだけ直接解く。
    // GUIではradiusを入力するたびqueryが走るため，ここが秒単位だと操作不能になる。
    std::vector<ExactLine2D> rationalRadiusLines;
    rationalRadiusLines.reserve(2);
    std::optional<Rational> fixedRationalRadius;
    bool twoLinesAndRadius = true;
    for (const auto& constraint : constraints) {
        const ExactLine2D* line = nullptr;
        if (const auto* objectTangent = std::get_if<CircleTangentConstraint>(&constraint)) {
            const GeometryObject* object = find(objectTangent->object);
            if (object && object->evaluation.status == GeometryEvaluationStatus::Defined
                && object->evaluation.value)
                line = std::get_if<ExactLine2D>(&*object->evaluation.value);
            if (!line || !rationalLineEquation(*line)) {
                twoLinesAndRadius = false;
                break;
            }
            rationalRadiusLines.push_back(*line);
            continue;
        }
        if (const auto* geometryTangent = std::get_if<CircleTangentGeometryConstraint>(&constraint)) {
            line = std::get_if<ExactLine2D>(&geometryTangent->support);
            if (!line || !rationalLineEquation(*line)) {
                twoLinesAndRadius = false;
                break;
            }
            rationalRadiusLines.push_back(*line);
            continue;
        }
        if (const auto* radius = std::get_if<CircleRadiusConstraint>(&constraint)) {
            const auto value = rationalScalar(radius->radius);
            if (!value || *value <= Rational{BigInt{0}} || fixedRationalRadius) {
                twoLinesAndRadius = false;
                break;
            }
            fixedRationalRadius = *value;
            continue;
        }
        twoLinesAndRadius = false;
        break;
    }
    if (twoLinesAndRadius && rationalRadiusLines.size() == 2 && fixedRationalRadius) {
        if (const auto fast = circlesTangentToTwoRationalLinesWithRadius(
                rationalRadiusLines, *fixedRationalRadius, builtins_))
            return *fast;
    }

    struct LinearEquation final {
        // h*x[0] + k*x[1] + r*x[2] + constant = 0
        std::array<Expr, 4> c;
    };
    struct QuadraticEquation final {
        // h^2+k^2-r^2 + h*x[0] + k*x[1] + r*x[2] + constant = 0
        std::array<Expr, 4> c;
    };
    using EquationChoice = std::variant<LinearEquation, QuadraticEquation>;

    auto pointEquation = [&](const ExactPoint2D& point) -> QuadraticEquation {
        return QuadraticEquation{{
            multiply(integer(-2), point.x),
            multiply(integer(-2), point.y),
            integer(0),
            add(square(point.x), square(point.y))}};
    };
    auto circleEquation = [&](const ExactCircle2D& circle, int branch) -> QuadraticEquation {
        Expr supportRadius = sqrt(circle.radiusSquared);
        return QuadraticEquation{{
            multiply(integer(-2), circle.center.x),
            multiply(integer(-2), circle.center.y),
            multiply(integer(-2 * branch), std::move(supportRadius)),
            subtract(add(square(circle.center.x), square(circle.center.y)), circle.radiusSquared)}};
    };
    auto lineEquation = [&](const ExactLine2D& line, int branch)
        -> std::optional<LinearEquation> {
        Expr a = subtract(line.first.y, line.second.y);
        Expr b = subtract(line.second.x, line.first.x);
        Expr c = subtract(
            multiply(line.first.x, line.second.y),
            multiply(line.second.x, line.first.y));
        Expr normSquared = add(square(a), square(b));
        const ExactSignState normSign = signState(normSquared);
        if (normSign == ExactSignState::Zero)
            return std::nullopt;
        if (normSign != ExactSignState::Positive)
            return std::nullopt;
        Expr rCoefficient = multiply(integer(-branch), sqrt(std::move(normSquared)));
        return LinearEquation{{std::move(a), std::move(b), std::move(rCoefficient), std::move(c)}};
    };

    std::size_t radiusConstraintCount = 0;
    std::array<std::vector<EquationChoice>, 3> choices;
    for (std::size_t index = 0; index < constraints.size(); ++index) {
        if (const auto* pointConstraint = std::get_if<CirclePointConstraint>(&constraints[index])) {
            const GeometryObject* object = find(pointConstraint->point);
            if (!object)
                return {GeometryQueryStatus::NotFound, {}};
            if (object->evaluation.status == GeometryEvaluationStatus::Degenerate)
                return {GeometryQueryStatus::Degenerate, {}};
            if (object->evaluation.status != GeometryEvaluationStatus::Defined
                || !object->evaluation.value)
                return {GeometryQueryStatus::Unresolved, {}};
            const auto* point = std::get_if<ExactPoint2D>(&*object->evaluation.value);
            if (!point)
                return {GeometryQueryStatus::WrongKind, {}};
            choices[index].emplace_back(pointEquation(*point));
            continue;
        }

        const auto appendTangentChoices = [&](const GeometryValue& support) -> GeometryQueryStatus {
            if (const auto* line = std::get_if<ExactLine2D>(&support)) {
                for (const int branch : {-1, 1}) {
                    const auto equation = lineEquation(*line, branch);
                    if (!equation)
                        return GeometryQueryStatus::Unresolved;
                    choices[index].emplace_back(*equation);
                }
                return GeometryQueryStatus::Success;
            }
            if (const auto* circle = std::get_if<ExactCircle2D>(&support)) {
                choices[index].emplace_back(circleEquation(*circle, -1));
                choices[index].emplace_back(circleEquation(*circle, 1));
                return GeometryQueryStatus::Success;
            }
            return GeometryQueryStatus::WrongKind;
        };

        if (const auto* tangentConstraint = std::get_if<CircleTangentConstraint>(&constraints[index])) {
            const GeometryObject* object = find(tangentConstraint->object);
            if (!object)
                return {GeometryQueryStatus::NotFound, {}};
            if (object->evaluation.status == GeometryEvaluationStatus::Degenerate)
                return {GeometryQueryStatus::Degenerate, {}};
            if (object->evaluation.status != GeometryEvaluationStatus::Defined
                || !object->evaluation.value)
                return {GeometryQueryStatus::Unresolved, {}};
            const GeometryQueryStatus status = appendTangentChoices(*object->evaluation.value);
            if (status != GeometryQueryStatus::Success)
                return {status, {}};
            continue;
        }

        if (const auto* tangentConstraint =
                std::get_if<CircleTangentGeometryConstraint>(&constraints[index])) {
            const GeometryQueryStatus status = appendTangentChoices(tangentConstraint->support);
            if (status != GeometryQueryStatus::Success)
                return {status, {}};
            continue;
        }

        const auto* radiusConstraint = std::get_if<CircleRadiusConstraint>(&constraints[index]);
        if (!radiusConstraint)
            return {GeometryQueryStatus::WrongKind, {}};
        ++radiusConstraintCount;
        if (radiusConstraintCount > 1)
            return {GeometryQueryStatus::WrongKind, {}};
        Expr radius = radiusConstraint->radius;
        if (!normalizeExactReal(radius))
            return {GeometryQueryStatus::Unresolved, {}};
        if (signState(radius) != ExactSignState::Positive)
            return {GeometryQueryStatus::Degenerate, {}};
        choices[index].emplace_back(LinearEquation{{
            integer(0), integer(0), integer(1), negate(std::move(radius))}});
    }

    const auto linearDifference = [&](const QuadraticEquation& lhs, const QuadraticEquation& rhs) {
        return LinearEquation{{
            subtract(lhs.c[0], rhs.c[0]),
            subtract(lhs.c[1], rhs.c[1]),
            subtract(lhs.c[2], rhs.c[2]),
            subtract(lhs.c[3], rhs.c[3])}};
    };
    const auto determinant2 = [&](const LinearEquation& first, const LinearEquation& second,
                                  std::size_t a, std::size_t b) {
        return subtract(
            multiply(first.c[a], second.c[b]),
            multiply(second.c[a], first.c[b]));
    };
    const auto determinant3 = [&](const std::array<LinearEquation, 3>& rows,
                                  std::array<std::size_t, 3> columns) {
        const auto term = [&](std::size_t r0, std::size_t c0,
                              std::size_t r1, std::size_t c1,
                              std::size_t r2, std::size_t c2) {
            return multiply(rows[r0].c[columns[c0]],
                multiply(rows[r1].c[columns[c1]], rows[r2].c[columns[c2]]));
        };
        return add(
            subtract(
                add(term(0,0,1,1,2,2), term(0,1,1,2,2,0)),
                term(0,2,1,1,2,0)),
            subtract(term(0,2,1,0,2,1),
                add(term(0,0,1,2,2,1), term(0,1,1,0,2,2))));
    };

    std::vector<GeometryValue> candidates;
    bool unresolved = false;
    const auto appendCandidate = [&](Expr h, Expr k, Expr radius) {
        h = normalize(std::move(h));
        k = normalize(std::move(k));
        radius = normalize(std::move(radius));
        const ExactSignState radiusSign = signState(radius);
        if (radiusSign == ExactSignState::Negative || radiusSign == ExactSignState::Zero)
            return;
        if (radiusSign != ExactSignState::Positive) {
            unresolved = true;
            return;
        }
        ExactCircle2D candidate{{std::move(h), std::move(k)}, square(radius)};
        for (const GeometryValue& existingValue : candidates) {
            const auto* existing = std::get_if<ExactCircle2D>(&existingValue);
            if (!existing)
                continue;
            const ExactSignState dx = signState(subtract(existing->center.x, candidate.center.x));
            const ExactSignState dy = signState(subtract(existing->center.y, candidate.center.y));
            const ExactSignState dr = signState(subtract(existing->radiusSquared, candidate.radiusSquared));
            if (dx == ExactSignState::Zero && dy == ExactSignState::Zero && dr == ExactSignState::Zero)
                return;
        }
        candidates.emplace_back(std::move(candidate));
    };

    const auto solveBranch = [&](const std::array<EquationChoice, 3>& branch) {
        std::vector<LinearEquation> lines;
        std::optional<QuadraticEquation> referenceQuadratic;
        for (const EquationChoice& equation : branch) {
            if (const auto* linear = std::get_if<LinearEquation>(&equation)) {
                lines.push_back(*linear);
                continue;
            }
            const auto& quadratic = std::get<QuadraticEquation>(equation);
            if (!referenceQuadratic)
                referenceQuadratic = quadratic;
            else
                lines.push_back(linearDifference(quadratic, *referenceQuadratic));
        }

        if (!referenceQuadratic) {
            if (lines.size() != 3)
                return;
            const std::array<LinearEquation, 3> rows{lines[0], lines[1], lines[2]};
            Expr determinant = determinant3(rows, {0, 1, 2});
            const ExactSignState determinantSign = nonZeroState(determinant);
            if (determinantSign == ExactSignState::Unknown) {
                unresolved = true;
                return;
            }
            if (determinantSign == ExactSignState::Zero)
                return;

            // Cramer: A*x = -d
            auto replacedRows = [&](std::size_t column) {
                std::array<LinearEquation, 3> replaced = rows;
                for (std::size_t row = 0; row < 3; ++row)
                    replaced[row].c[column] = negate(rows[row].c[3]);
                return replaced;
            };
            auto hRows = replacedRows(0);
            auto kRows = replacedRows(1);
            auto rRows = replacedRows(2);
            Expr h = divide(determinant3(hRows, {0,1,2}), determinant);
            Expr k = divide(determinant3(kRows, {0,1,2}), determinant);
            Expr r = divide(determinant3(rRows, {0,1,2}), determinant);
            appendCandidate(std::move(h), std::move(k), std::move(r));
            return;
        }

        if (lines.size() != 2)
            return;

        // 2本の一次式から3変数のうち2変数を消去し，残る1変数tで
        // h,k,rをaffine parameterizeする。平行/従属branchは候補なしとして捨てる。
        struct AffineParameterization final {
            std::array<Expr, 3> alpha;
            std::array<Expr, 3> beta;
        };
        std::optional<AffineParameterization> parameterization;
        const std::array<std::array<std::size_t, 3>, 3> pivotOrders{{
            {0, 1, 2}, {0, 2, 1}, {1, 2, 0}}};
        bool sawUnknownPivot = false;
        for (const auto& order : pivotOrders) {
            const std::size_t p = order[0];
            const std::size_t q = order[1];
            const std::size_t free = order[2];
            Expr determinant = determinant2(lines[0], lines[1], p, q);
            const ExactSignState determinantSign = nonZeroState(determinant);
            if (determinantSign == ExactSignState::Unknown) {
                sawUnknownPivot = true;
                continue;
            }
            if (determinantSign == ExactSignState::Zero)
                continue;

            const auto coefficient = [&](std::size_t row, std::size_t column) -> const Expr& {
                return lines[row].c[column];
            };
            std::array<Expr, 3> alpha{integer(0), integer(0), integer(0)};
            std::array<Expr, 3> beta{integer(0), integer(0), integer(0)};
            alpha[free] = integer(1);
            beta[free] = integer(0);

            alpha[p] = divide(
                subtract(
                    multiply(coefficient(0, q), coefficient(1, free)),
                    multiply(coefficient(0, free), coefficient(1, q))),
                determinant);
            beta[p] = divide(
                subtract(
                    multiply(coefficient(0, q), coefficient(1, 3)),
                    multiply(coefficient(0, 3), coefficient(1, q))),
                determinant);

            alpha[q] = divide(
                subtract(
                    multiply(coefficient(0, free), coefficient(1, p)),
                    multiply(coefficient(0, p), coefficient(1, free))),
                determinant);
            beta[q] = divide(
                subtract(
                    multiply(coefficient(0, 3), coefficient(1, p)),
                    multiply(coefficient(0, p), coefficient(1, 3))),
                determinant);
            parameterization = AffineParameterization{std::move(alpha), std::move(beta)};
            break;
        }
        if (!parameterization) {
            if (sawUnknownPivot)
                unresolved = true;
            return;
        }

        const auto& q = *referenceQuadratic;
        const auto& a = parameterization->alpha;
        const auto& b = parameterization->beta;
        Expr qa = subtract(add(square(a[0]), square(a[1])), square(a[2]));
        Expr qb = add(
            multiply(integer(2), subtract(
                add(multiply(a[0], b[0]), multiply(a[1], b[1])),
                multiply(a[2], b[2]))),
            add(add(multiply(q.c[0], a[0]), multiply(q.c[1], a[1])), multiply(q.c[2], a[2])));
        Expr qc = add(
            subtract(add(square(b[0]), square(b[1])), square(b[2])),
            add(add(add(multiply(q.c[0], b[0]), multiply(q.c[1], b[1])),
                    multiply(q.c[2], b[2])), q.c[3]));

        const ExactSignState qaSign = signState(qa);
        if (qaSign == ExactSignState::Unknown) {
            unresolved = true;
            return;
        }

        std::vector<Expr> roots;
        if (qaSign == ExactSignState::Zero) {
            const ExactSignState qbSign = signState(qb);
            if (qbSign == ExactSignState::Unknown) {
                unresolved = true;
                return;
            }
            if (qbSign == ExactSignState::Zero)
                return;
            roots.push_back(divide(negate(qc), qb));
        }
        else {
            Expr discriminant = subtract(square(qb), multiply(integer(4), multiply(qa, qc)));
            const ExactSignState discriminantSign = signState(discriminant);
            if (discriminantSign == ExactSignState::Unknown) {
                unresolved = true;
                return;
            }
            if (discriminantSign == ExactSignState::Negative)
                return;
            Expr denominator = multiply(integer(2), qa);
            if (discriminantSign == ExactSignState::Zero) {
                roots.push_back(divide(negate(qb), denominator));
            }
            else {
                Expr root = sqrt(discriminant);
                roots.push_back(divide(subtract(negate(qb), root), denominator));
                roots.push_back(divide(add(negate(qb), root), denominator));
            }
        }

        for (const Expr& t : roots) {
            std::array<Expr, 3> value{
                add(multiply(a[0], t), b[0]),
                add(multiply(a[1], t), b[1]),
                add(multiply(a[2], t), b[2])};
            appendCandidate(std::move(value[0]), std::move(value[1]), std::move(value[2]));
        }
    };

    for (const EquationChoice& first : choices[0])
        for (const EquationChoice& second : choices[1])
            for (const EquationChoice& third : choices[2])
                solveBranch({first, second, third});

    if (candidates.empty() && unresolved)
        return {GeometryQueryStatus::Unresolved, {}};
    return {GeometryQueryStatus::Success, std::move(candidates)};
}

GeometryMutationResult GeometrySession::eraseCascade(GeometryObjectId id) {
    if (!objects_.contains(id))
        return {GeometryMutationStatus::NotFound, {}};

    std::vector<GeometryObjectId> removal;
    std::unordered_set<GeometryObjectId> seen;
    std::deque<GeometryObjectId> queue{id};
    while (!queue.empty()) {
        const GeometryObjectId current = queue.front();
        queue.pop_front();
        if (!seen.insert(current).second)
            continue;
        removal.push_back(current);
        if (const auto iterator = dependents_.find(current); iterator != dependents_.end())
            for (const GeometryObjectId dependent : iterator->second)
                queue.push_back(dependent);
    }

    std::sort(removal.begin(), removal.end(), [&](GeometryObjectId lhs, GeometryObjectId rhs) {
        return objects_.at(lhs).constructionOrder > objects_.at(rhs).constructionOrder;
    });

    for (const GeometryObjectId current : removal) {
        const auto object = objects_.find(current);
        if (object == objects_.end())
            continue;
        for (const GeometryObjectId dependency : object->second.dependencies) {
            auto dependents = dependents_.find(dependency);
            if (dependents == dependents_.end())
                continue;
            auto& values = dependents->second;
            values.erase(std::remove(values.begin(), values.end(), current), values.end());
            if (values.empty())
                dependents_.erase(dependents);
        }
        dependents_.erase(current);
        objects_.erase(object);
    }
    return {GeometryMutationStatus::Success, std::move(removal)};
}

const GeometryObject* GeometrySession::find(GeometryObjectId id) const noexcept {
    const auto iterator = objects_.find(id);
    return iterator == objects_.end() ? nullptr : &iterator->second;
}

std::size_t GeometrySession::size() const noexcept {
    return objects_.size();
}

void GeometrySession::clear() noexcept {
    objects_.clear();
    dependents_.clear();
    nextConstructionOrder_ = 1;
}

GeometryMutationResult GeometrySession::addObject(
    GeometryObjectId id,
    GeometryObjectKind kind,
    GeometryDefinition definition,
    std::vector<GeometryObjectId> dependencies) {
    if (objects_.contains(id))
        return {GeometryMutationStatus::DuplicateId, {}};
    for (const GeometryObjectId dependency : dependencies)
        if (!objects_.contains(dependency))
            return {GeometryMutationStatus::MissingDependency, {}};

    GeometryObject object{
        id,
        kind,
        std::move(definition),
        {},
        std::move(dependencies),
        nextConstructionOrder_++};
    object.evaluation = evaluate(object);

    for (const GeometryObjectId dependency : object.dependencies)
        dependents_[dependency].push_back(id);
    objects_.emplace(id, std::move(object));
    return {GeometryMutationStatus::Success, {id}};
}


GeometryMutationResult GeometrySession::replaceObjectDefinition(
    GeometryObjectId id,
    GeometryObjectKind expectedKind,
    GeometryDefinition definition,
    std::vector<GeometryObjectId> dependencies) {
    auto iterator = objects_.find(id);
    if (iterator == objects_.end())
        return {GeometryMutationStatus::NotFound, {}};
    if (iterator->second.kind != expectedKind)
        return {GeometryMutationStatus::WrongKind, {}};
    for (const GeometryObjectId dependency : dependencies)
        if (!objects_.contains(dependency))
            return {GeometryMutationStatus::MissingDependency, {}};

    // dependency edgeはdefinitionと同時に置き換える。GUI上の再定義でも
    // dependent graphを作り直さずincrementalに更新できる。
    for (const GeometryObjectId dependency : iterator->second.dependencies) {
        auto dependentIterator = dependents_.find(dependency);
        if (dependentIterator == dependents_.end())
            continue;
        auto& values = dependentIterator->second;
        values.erase(std::remove(values.begin(), values.end(), id), values.end());
        if (values.empty())
            dependents_.erase(dependentIterator);
    }

    iterator->second.definition = std::move(definition);
    iterator->second.dependencies = std::move(dependencies);
    for (const GeometryObjectId dependency : iterator->second.dependencies)
        dependents_[dependency].push_back(id);

    iterator->second.evaluation = evaluate(iterator->second);
    return {GeometryMutationStatus::Success, recomputeFrom(id)};
}

GeometryEvaluation GeometrySession::evaluate(const GeometryObject& object) const {
    const auto binary = [&](BuiltinId id, Expr lhs, Expr rhs) {
        return normalize(Expr::call(
            builtins_.symbol(id), {std::move(lhs), std::move(rhs)}));
    };
    const auto square = [&](Expr value) {
        return binary(BuiltinId::Power, std::move(value), integer(2));
    };
    const auto difference = [&](const Expr& lhs, const Expr& rhs) {
        return binary(BuiltinId::Subtract, lhs, rhs);
    };
    const auto zeroState = [&](const Expr& value) {
        if (value.isNumber())
            return value.asNumber().isZero() ? ExactZeroState::Zero : ExactZeroState::NonZero;
        const mathematics::ValueFacts facts = mathematics::inferValueFacts(
            value, builtins_, mathematics_);
        if (facts.sign == RealSign::Zero)
            return ExactZeroState::Zero;
        if (facts.sign == RealSign::Positive || facts.sign == RealSign::Negative
            || facts.sign == RealSign::NonZero)
            return ExactZeroState::NonZero;
        const ExactSignState exact = exactSignState(value, builtins_, mathematics_);
        if (exact == ExactSignState::Zero)
            return ExactZeroState::Zero;
        if (exact == ExactSignState::Positive || exact == ExactSignState::Negative)
            return ExactZeroState::NonZero;
        return ExactZeroState::Unknown;
    };

    if (const auto* definition = std::get_if<FreePointDefinition>(&object.definition))
        return {GeometryEvaluationStatus::Defined, GeometryValue{definition->point}};

    if (const auto* definition = std::get_if<MidpointDefinition>(&object.definition)) {
        const ExactPoint2D* first = pointValue(find(definition->first));
        const ExactPoint2D* second = pointValue(find(definition->second));
        if (!first || !second)
            return {};
        ExactPoint2D midpoint{
            binary(BuiltinId::Divide,
                binary(BuiltinId::Add, first->x, second->x), integer(2)),
            binary(BuiltinId::Divide,
                binary(BuiltinId::Add, first->y, second->y), integer(2))};
        return {GeometryEvaluationStatus::Defined, GeometryValue{std::move(midpoint)}};
    }

    if (const auto* definition = std::get_if<SegmentDefinition>(&object.definition)) {
        const ExactPoint2D* start = pointValue(find(definition->start));
        const ExactPoint2D* end = pointValue(find(definition->end));
        if (!start || !end)
            return {};
        return {GeometryEvaluationStatus::Defined, GeometryValue{ExactSegment2D{*start, *end}}};
    }

    if (const auto* definition = std::get_if<LineDefinition>(&object.definition)) {
        const ExactPoint2D* first = pointValue(find(definition->first));
        const ExactPoint2D* second = pointValue(find(definition->second));
        if (!first || !second)
            return {};
        const ExactZeroState dx = zeroState(difference(second->x, first->x));
        const ExactZeroState dy = zeroState(difference(second->y, first->y));
        if (dx == ExactZeroState::Zero && dy == ExactZeroState::Zero)
            return {GeometryEvaluationStatus::Degenerate, std::nullopt};
        if (dx == ExactZeroState::Unknown && dy == ExactZeroState::Unknown)
            return {GeometryEvaluationStatus::Unresolved, std::nullopt};
        return {GeometryEvaluationStatus::Defined, GeometryValue{ExactLine2D{*first, *second}}};
    }

    if (const auto* definition = std::get_if<ExplicitLineDefinition>(&object.definition)) {
        const ExactZeroState dx = zeroState(difference(definition->line.second.x, definition->line.first.x));
        const ExactZeroState dy = zeroState(difference(definition->line.second.y, definition->line.first.y));
        if (dx == ExactZeroState::Zero && dy == ExactZeroState::Zero)
            return {GeometryEvaluationStatus::Degenerate, std::nullopt};
        if (dx == ExactZeroState::Unknown && dy == ExactZeroState::Unknown)
            return {GeometryEvaluationStatus::Unresolved, std::nullopt};
        return {GeometryEvaluationStatus::Defined, GeometryValue{definition->line}};
    }

    if (const auto* definition = std::get_if<CircleCenterRadiusDefinition>(&object.definition)) {
        const ExactPoint2D* center = pointValue(find(definition->center));
        if (!center)
            return {};
        const ExactSignState radiusSign = exactSignState(
            definition->radius, builtins_, mathematics_);
        if (radiusSign == ExactSignState::Negative || radiusSign == ExactSignState::Zero)
            return {GeometryEvaluationStatus::Degenerate, std::nullopt};
        if (radiusSign != ExactSignState::Positive)
            return {GeometryEvaluationStatus::Unresolved, std::nullopt};
        return {
            GeometryEvaluationStatus::Defined,
            GeometryValue{ExactCircle2D{*center, square(definition->radius)}}};
    }

    const auto* definition = std::get_if<CircleCenterPointDefinition>(&object.definition);
    if (!definition)
        return {};
    const ExactPoint2D* center = pointValue(find(definition->center));
    const ExactPoint2D* point = pointValue(find(definition->point));
    if (!center || !point)
        return {};

    Expr dx = difference(point->x, center->x);
    Expr dy = difference(point->y, center->y);
    Expr radiusSquared = binary(
        BuiltinId::Add, square(std::move(dx)), square(std::move(dy)));
    const ExactZeroState radiusState = zeroState(radiusSquared);
    if (radiusState == ExactZeroState::Zero)
        return {GeometryEvaluationStatus::Degenerate, std::nullopt};
    if (radiusState == ExactZeroState::Unknown)
        return {GeometryEvaluationStatus::Unresolved, std::nullopt};
    return {
        GeometryEvaluationStatus::Defined,
        GeometryValue{ExactCircle2D{*center, std::move(radiusSquared)}}};
}

std::vector<GeometryObjectId> GeometrySession::recomputeFrom(GeometryObjectId id) {
    std::vector<GeometryObjectId> affected{id};
    std::unordered_set<GeometryObjectId> seen{id};
    std::deque<GeometryObjectId> queue{id};
    while (!queue.empty()) {
        const GeometryObjectId current = queue.front();
        queue.pop_front();
        if (const auto iterator = dependents_.find(current); iterator != dependents_.end()) {
            for (const GeometryObjectId dependent : iterator->second) {
                if (!seen.insert(dependent).second)
                    continue;
                affected.push_back(dependent);
                queue.push_back(dependent);
            }
        }
    }

    std::sort(affected.begin(), affected.end(), [&](GeometryObjectId lhs, GeometryObjectId rhs) {
        return objects_.at(lhs).constructionOrder < objects_.at(rhs).constructionOrder;
    });
    for (const GeometryObjectId current : affected) {
        if (current == id)
            continue;
        auto iterator = objects_.find(current);
        if (iterator != objects_.end())
            iterator->second.evaluation = evaluate(iterator->second);
    }
    return affected;
}

} // namespace mmcal::geometry
