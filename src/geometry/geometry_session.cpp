#include "geometry_session.hpp"
#include "primitive_circle_constraint_ir.hpp"

#include "evaluation/evaluation_budget.hpp"
#include "mathematics/value_facts.hpp"
#include "mathematics/exact_roots.hpp"
#include "numeric/number.hpp"
#include "simplification/simplification_context.hpp"
#include "simplification/simplifier.hpp"
#include "simplification/expression_ordering.hpp"
#include "symbolic/algebraic_expression.hpp"
#include "symbolic/number_field.hpp"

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

// Real quadratic Root coordinates belong to a square-root field.  Convert
// them exactly so geometry operations can reuse their bounded field solver.
[[nodiscard]] std::optional<QuadraticSurd> quadraticRootSurd(
    const Expr& expression,
    const evaluation::BuiltinRegistry& builtins) {
    if (!expression.isCall())
        return std::nullopt;
    const auto& call = expression.asCall();
    if (!call.head.sameIdentity(builtins.symbol(BuiltinId::Root))
        || call.arguments.size() != 2)
        return std::nullopt;
    const auto coefficients = symbolic::rootPolynomialCoefficients(call.arguments[0]);
    const auto index = symbolic::positiveRootIndex(call.arguments[1]);
    if (!coefficients || !index)
        return std::nullopt;
    if (coefficients->size() == 2 && !(*coefficients)[1].isZero())
        return *index == 1
            ? std::optional<QuadraticSurd>{QuadraticSurd{
                -(*coefficients)[0] / (*coefficients)[1], {}, {}}}
            : std::nullopt;
    if (coefficients->size() != 3 || (*coefficients)[2].isZero())
        return std::nullopt;

    const Rational& c = (*coefficients)[0];
    const Rational& b = (*coefficients)[1];
    const Rational& a = (*coefficients)[2];
    const Rational discriminant = b * b - Rational{BigInt{4}} * a * c;
    if (discriminant < Rational{BigInt{0}})
        return std::nullopt;
    const Rational midpoint = -b / (Rational{BigInt{2}} * a);
    if (discriminant.isZero())
        return *index == 1
            ? std::optional<QuadraticSurd>{QuadraticSurd{midpoint, {}, {}}}
            : std::nullopt;
    if (*index != 1 && *index != 2)
        return std::nullopt;
    const Rational absoluteA = a < Rational{BigInt{0}} ? -a : a;
    const Rational coefficient = Rational{BigInt{1}}
        / (Rational{BigInt{2}} * absoluteA);
    return QuadraticSurd{
        midpoint, *index == 1 ? -coefficient : coefficient, discriminant};
}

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
    if (const auto root = quadraticRootSurd(expression, builtins))
        return root;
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
    if (is(BuiltinId::Power) && call.arguments.size() == 2
        && call.arguments[1].isNumber() && call.arguments[1].asNumber().isReal()) {
        const Rational exponent = call.arguments[1].asNumber().asReal().toRational();
        if (!exponent.isInteger())
            return std::nullopt;
        const BigInt& numerator = exponent.numerator();
        const BigInt zero{0};
        const BigInt one{1};
        if (numerator == zero)
            return QuadraticSurd{Rational{BigInt{1}}, {}, {}};
        auto base = parseQuadraticSurd(call.arguments[0], builtins);
        if (!base)
            return std::nullopt;

        const bool negative = numerator.isNegative();
        const BigInt magnitude = numerator.abs();
        // Geometry canonicalizationで必要な低次数だけを扱い，巨大冪で式展開しない。
        if (magnitude.bitLength() > 4)
            return std::nullopt;
        const auto count = static_cast<unsigned>(std::stoul(magnitude.toString()));
        if (count > 8)
            return std::nullopt;
        QuadraticSurd result{Rational{BigInt{1}}, {}, {}};
        for (unsigned i = 0; i < count; ++i) {
            auto multiplied = surdMultiply(result, *base);
            if (!multiplied)
                return std::nullopt;
            result = std::move(*multiplied);
        }
        if (!negative)
            return result;
        return surdDivide(
            QuadraticSurd{Rational{BigInt{1}}, {}, {}}, result);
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


[[nodiscard]] std::optional<ExactSignState> boundedRadicalSignState(
    const Expr& value,
    const evaluation::BuiltinRegistry& builtins);

[[nodiscard]] ExactSignState exactSignState(
    const Expr& value,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics) {
    // CAD geometryで頻出するQ(sqrt(d1),...)は一般AlgebraicNumberへ上げない。
    // 特にThree Constraintsのmaterialize後はsqrt[expanded r^2]になりやすく，
    // ここをroot isolationへ送るとmutation一件で秒～十秒級になる。
    if (const auto bounded = boundedRadicalSignState(value, builtins))
        return *bounded;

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
    std::array<Rational, 16> coefficient{};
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

    // 既存のmultiquadratic field内で完全平方になっている要素のprincipal
    // square rootをexactに復元する。Three Constraintsは内部ではrを持つが，
    // document化時にr^2だけがExactCircle2Dへ残るため，後続接円でこの逆変換が必要になる。
    [[nodiscard]] std::optional<SmallRadicalValue> exactSquareRoot(
        const SmallRadicalValue& value) const {
        auto root = squareRootN(value, generatorCount_);
        if (!root)
            return std::nullopt;
        if (!equalN(multiplyN(*root, *root, generatorCount_), value, generatorCount_))
            return std::nullopt;
        const ExactSignState rootSign = signN(*root, generatorCount_);
        if (rootSign == ExactSignState::Negative)
            *root = negateN(std::move(*root), generatorCount_);
        if (rootSign == ExactSignState::Unknown)
            return std::nullopt;
        return root;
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
    std::array<Rational, 4> generators_{};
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

    [[nodiscard]] bool isZeroN(
        const SmallRadicalValue& value,
        std::size_t count) const noexcept {
        const std::size_t limit = std::size_t{1} << count;
        for (std::size_t i = 0; i < limit; ++i)
            if (!value.coefficient[i].isZero())
                return false;
        return true;
    }

    [[nodiscard]] bool equalN(
        const SmallRadicalValue& lhs,
        const SmallRadicalValue& rhs,
        std::size_t count) const noexcept {
        const std::size_t limit = std::size_t{1} << count;
        for (std::size_t i = 0; i < limit; ++i)
            if (lhs.coefficient[i] != rhs.coefficient[i])
                return false;
        return true;
    }

    [[nodiscard]] SmallRadicalValue negateN(
        SmallRadicalValue value,
        std::size_t count) const {
        const std::size_t limit = std::size_t{1} << count;
        for (std::size_t i = 0; i < limit; ++i)
            value.coefficient[i] = -value.coefficient[i];
        return value;
    }

    [[nodiscard]] std::optional<SmallRadicalValue> squareRootN(
        const SmallRadicalValue& value,
        std::size_t count) const {
        const Rational zero{BigInt{0}};
        if (count == 0) {
            if (value.coefficient[0] < zero)
                return std::nullopt;
            const auto root = mathematics::exactSquareRoot(
                numeric::RealNumber{value.coefficient[0]});
            if (!root)
                return std::nullopt;
            SmallRadicalValue result;
            result.coefficient[0] = root->toRational();
            return result;
        }

        const std::size_t highBit = std::size_t{1} << (count - 1);
        SmallRadicalValue a;
        SmallRadicalValue b;
        for (std::size_t mask = 0; mask < highBit; ++mask) {
            a.coefficient[mask] = value.coefficient[mask];
            b.coefficient[mask] = value.coefficient[mask | highBit];
        }

        const auto normalizePositive = [&](SmallRadicalValue root)
            -> std::optional<SmallRadicalValue> {
            const ExactSignState state = signN(root, count);
            if (state == ExactSignState::Negative)
                root = negateN(std::move(root), count);
            else if (state == ExactSignState::Unknown)
                return std::nullopt;
            if (!equalN(multiplyN(root, root, count), value, count))
                return std::nullopt;
            return root;
        };

        // aだけの場合はsqrt(a)またはsqrt(a/d)*sqrt(d)のどちらかに限られる。
        // 実multiquadratic fieldなので2*x*y=0ならx=0またはy=0である。
        if (isZeroN(b, count - 1)) {
            if (auto low = squareRootN(a, count - 1)) {
                SmallRadicalValue result;
                for (std::size_t mask = 0; mask < highBit; ++mask)
                    result.coefficient[mask] = low->coefficient[mask];
                if (auto checked = normalizePositive(std::move(result)))
                    return checked;
            }

            SmallRadicalValue divided = a;
            const Rational& d = generators_[count - 1];
            for (std::size_t mask = 0; mask < highBit; ++mask)
                divided.coefficient[mask] /= d;
            if (auto high = squareRootN(divided, count - 1)) {
                SmallRadicalValue result;
                for (std::size_t mask = 0; mask < highBit; ++mask)
                    result.coefficient[mask | highBit] = high->coefficient[mask];
                if (auto checked = normalizePositive(std::move(result)))
                    return checked;
            }
            return std::nullopt;
        }

        // (x+y*sqrt(d))^2=a+b*sqrt(d)。
        // x^2は z^2-a*z+d*b^2/4=0 を満たすため，
        // delta=a^2-d*b^2 の平方根を下位fieldで一度だけ求めればよい。
        const auto aa = multiplyN(a, a, count - 1);
        auto dbb = multiplyN(b, b, count - 1);
        for (std::size_t mask = 0; mask < highBit; ++mask)
            dbb.coefficient[mask] *= generators_[count - 1];
        const auto delta = subtractN(aa, dbb, count - 1);
        const auto rootDelta = squareRootN(delta, count - 1);
        if (!rootDelta)
            return std::nullopt;

        for (int deltaSign : {1, -1}) {
            SmallRadicalValue z = deltaSign > 0
                ? addN(a, *rootDelta, count - 1)
                : subtractN(a, *rootDelta, count - 1);
            for (std::size_t mask = 0; mask < highBit; ++mask)
                z.coefficient[mask] /= Rational{BigInt{2}};
            auto x = squareRootN(z, count - 1);
            if (!x || isZeroN(*x, count - 1))
                continue;

            SmallRadicalValue twoX = *x;
            for (std::size_t mask = 0; mask < highBit; ++mask)
                twoX.coefficient[mask] *= Rational{BigInt{2}};
            const auto inverseTwoX = inverseN(twoX, count - 1);
            if (!inverseTwoX)
                continue;
            const auto y = multiplyN(b, *inverseTwoX, count - 1);

            SmallRadicalValue result;
            for (std::size_t mask = 0; mask < highBit; ++mask) {
                result.coefficient[mask] = x->coefficient[mask];
                result.coefficient[mask | highBit] = y.coefficient[mask];
            }
            if (auto checked = normalizePositive(std::move(result)))
                return checked;
        }
        return std::nullopt;
    }

    [[nodiscard]] SmallRadicalValue addN(
        SmallRadicalValue lhs,
        const SmallRadicalValue& rhs,
        std::size_t count) const {
        const std::size_t limit = std::size_t{1} << count;
        for (std::size_t i = 0; i < limit; ++i)
            lhs.coefficient[i] += rhs.coefficient[i];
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
    if (const auto root = quadraticRootSurd(expression, builtins)) {
        if (!root->hasRadical())
            return field.rational(root->rational);
        const auto radical = field.squareRoot(root->radicand);
        return radical
            ? std::optional<SmallRadicalValue>{field.add(
                field.rational(root->rational),
                field.multiply(field.rational(root->radicalCoefficient), *radical))}
            : std::nullopt;
    }
    if (!expression.isCall())
        return std::nullopt;

    const auto& call = expression.asCall();
    const auto is = [&](BuiltinId id) { return call.head.sameIdentity(builtins.symbol(id)); };
    if (is(BuiltinId::Sqrt) && call.arguments.size() == 1) {
        const auto radicand = parseSmallRadicalExpression(call.arguments.front(), field, builtins);
        if (!radicand)
            return std::nullopt;
        if (const auto rational = field.rationalValue(*radicand))
            return field.squareRoot(*rational);
        // materialized Circleはr^2だけを保持するため，後続作図では
        // sqrt[expanded multiquadratic square]を元のfield elementへ戻す必要がある。
        return field.exactSquareRoot(*radicand);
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
    if (is(BuiltinId::Power) && call.arguments.size() == 2
        && call.arguments[1].isNumber() && call.arguments[1].asNumber().isReal()) {
        const Rational exponentValue = call.arguments[1].asNumber().asReal().toRational();
        if (!exponentValue.isInteger())
            return std::nullopt;
        const BigInt exponentInteger = exponentValue.numerator();
        std::optional<std::int64_t> exponent64;
        for (std::int64_t candidate = -16; candidate <= 16; ++candidate) {
            if (exponentInteger == BigInt{candidate}) {
                exponent64 = candidate;
                break;
            }
        }
        if (!exponent64)
            return std::nullopt;
        const auto base = parseSmallRadicalExpression(call.arguments[0], field, builtins);
        if (!base)
            return std::nullopt;
        SmallRadicalValue result = field.rational(Rational{BigInt{1}});
        SmallRadicalValue factor = *base;
        std::uint64_t magnitude = static_cast<std::uint64_t>(
            *exponent64 < 0 ? -*exponent64 : *exponent64);
        while (magnitude != 0) {
            if ((magnitude & 1u) != 0)
                result = field.multiply(result, factor);
            magnitude >>= 1u;
            if (magnitude != 0)
                factor = field.multiply(factor, factor);
        }
        if (*exponent64 < 0)
            return field.divide(field.rational(Rational{BigInt{1}}), result);
        return result;
    }
    return std::nullopt;
}

struct SmallQuadraticExtensionValue final {
    SmallRadicalValue a;
    SmallRadicalValue b;
    SmallRadicalValue discriminant;
    bool extended = false;
};

[[nodiscard]] ExactSignState smallQuadraticExtensionSign(
    const SmallQuadraticExtensionValue& value,
    const SmallRadicalField& field);

// K(sqrt(D)) のgeneratorはDそのものではなくsquare classで決まる。
// D1/D0=s^2 (s in K) なら sqrt(D1)=s*sqrt(D0) なので，同じquadratic
// extensionとしてbasisを揃えられる。
[[nodiscard]] std::optional<SmallQuadraticExtensionValue> rebaseSmallQuadraticExtension(
    SmallQuadraticExtensionValue value,
    const SmallRadicalValue& targetDiscriminant,
    const SmallRadicalField& field) {
    if (!value.extended || field.isZero(value.b)) {
        value.extended = false;
        return value;
    }
    if (field.equal(value.discriminant, targetDiscriminant))
        return value;
    const auto ratio = field.divide(value.discriminant, targetDiscriminant);
    if (!ratio)
        return std::nullopt;
    const auto scale = field.exactSquareRoot(*ratio);
    if (!scale)
        return std::nullopt;
    value.b = field.multiply(value.b, *scale);
    value.discriminant = targetDiscriminant;
    value.extended = !field.isZero(value.b);
    return value;
}

[[nodiscard]] std::optional<SmallQuadraticExtensionValue> exactSquareRootSmallQuadraticExtension(
    const SmallQuadraticExtensionValue& value,
    const SmallRadicalField& field) {
    const auto zero = field.rational(Rational{BigInt{0}});
    const auto two = field.rational(Rational{BigInt{2}});
    const auto normalizePositive = [&](SmallQuadraticExtensionValue root)
        -> std::optional<SmallQuadraticExtensionValue> {
        const ExactSignState sign = smallQuadraticExtensionSign(root, field);
        if (sign == ExactSignState::Negative) {
            root.a = field.negate(std::move(root.a));
            root.b = field.negate(std::move(root.b));
        }
        else if (sign == ExactSignState::Unknown)
            return std::nullopt;
        return root;
    };

    if (!value.extended || field.isZero(value.b)) {
        if (const auto baseRoot = field.exactSquareRoot(value.a))
            return normalizePositive(SmallQuadraticExtensionValue{
                *baseRoot, zero, zero, false});
        if (!value.extended || field.isZero(value.discriminant))
            return std::nullopt;
        const auto ratio = field.divide(value.a, value.discriminant);
        if (!ratio)
            return std::nullopt;
        if (const auto highRoot = field.exactSquareRoot(*ratio))
            return normalizePositive(SmallQuadraticExtensionValue{
                zero, *highRoot, value.discriminant, true});
        return std::nullopt;
    }

    const auto aa = field.multiply(value.a, value.a);
    const auto bbD = field.multiply(
        field.multiply(value.b, value.b), value.discriminant);
    const auto norm = field.subtract(aa, bbD);
    const auto normRoot = field.exactSquareRoot(norm);
    if (!normRoot)
        return std::nullopt;

    for (int sign : {1, -1}) {
        auto z = sign > 0
            ? field.add(value.a, *normRoot)
            : field.subtract(value.a, *normRoot);
        const auto half = field.divide(z, two);
        if (!half)
            continue;
        const auto x = field.exactSquareRoot(*half);
        if (!x || field.isZero(*x))
            continue;
        const auto twoX = field.multiply(*x, two);
        const auto y = field.divide(value.b, twoX);
        if (!y)
            continue;
        SmallQuadraticExtensionValue root{
            *x, *y, value.discriminant, !field.isZero(*y)};
        const auto rootA = field.add(
            field.multiply(root.a, root.a),
            field.multiply(field.multiply(root.b, root.b), value.discriminant));
        const auto rootB = field.multiply(
            field.multiply(root.a, root.b), two);
        if (!field.equal(rootA, value.a) || !field.equal(rootB, value.b))
            continue;
        if (auto positive = normalizePositive(std::move(root)))
            return positive;
    }
    return std::nullopt;
}

[[nodiscard]] std::optional<SmallQuadraticExtensionValue> parseSmallQuadraticExtensionExpression(
    const Expr& expression,
    SmallRadicalField& field,
    const evaluation::BuiltinRegistry& builtins) {
    const auto zero = [&] { return field.rational(Rational{BigInt{0}}); };
    const auto one = [&] { return field.rational(Rational{BigInt{1}}); };
    if (const auto base = parseSmallRadicalExpression(expression, field, builtins))
        return SmallQuadraticExtensionValue{*base, zero(), zero(), false};
    if (!expression.isCall())
        return std::nullopt;

    const auto& call = expression.asCall();
    const auto is = [&](BuiltinId id) { return call.head.sameIdentity(builtins.symbol(id)); };
    if (is(BuiltinId::Sqrt) && call.arguments.size() == 1) {
        const auto radicand = parseSmallQuadraticExtensionExpression(
            call.arguments.front(), field, builtins);
        if (!radicand)
            return std::nullopt;
        if (const auto root = exactSquareRootSmallQuadraticExtension(*radicand, field))
            return root;
        if (radicand->extended)
            return std::nullopt;
        const ExactSignState sign = field.sign(radicand->a);
        if (sign == ExactSignState::Negative || sign == ExactSignState::Unknown)
            return std::nullopt;
        if (sign == ExactSignState::Zero)
            return SmallQuadraticExtensionValue{zero(), zero(), zero(), false};
        return SmallQuadraticExtensionValue{zero(), one(), radicand->a, true};
    }

    const auto alignPair = [&](SmallQuadraticExtensionValue lhs,
                               SmallQuadraticExtensionValue rhs)
        -> std::optional<std::pair<SmallQuadraticExtensionValue, SmallQuadraticExtensionValue>> {
        if (!lhs.extended || field.isZero(lhs.b)) {
            lhs.extended = false;
            if (rhs.extended)
                lhs.discriminant = rhs.discriminant;
            return std::pair{std::move(lhs), std::move(rhs)};
        }
        if (!rhs.extended || field.isZero(rhs.b)) {
            rhs.extended = false;
            rhs.discriminant = lhs.discriminant;
            return std::pair{std::move(lhs), std::move(rhs)};
        }
        if (field.equal(lhs.discriminant, rhs.discriminant))
            return std::pair{std::move(lhs), std::move(rhs)};
        if (auto converted = rebaseSmallQuadraticExtension(rhs, lhs.discriminant, field))
            return std::pair{std::move(lhs), std::move(*converted)};
        if (auto converted = rebaseSmallQuadraticExtension(lhs, rhs.discriminant, field))
            return std::pair{std::move(*converted), std::move(rhs)};
        return std::nullopt;
    };
    const auto commonDiscriminant = [&](const SmallQuadraticExtensionValue& lhs,
                                        const SmallQuadraticExtensionValue& rhs) {
        return lhs.extended ? lhs.discriminant : rhs.discriminant;
    };
    const auto addValues = [&](SmallQuadraticExtensionValue lhs,
                               SmallQuadraticExtensionValue rhs)
        -> std::optional<SmallQuadraticExtensionValue> {
        auto aligned = alignPair(std::move(lhs), std::move(rhs));
        if (!aligned)
            return std::nullopt;
        lhs = std::move(aligned->first);
        rhs = std::move(aligned->second);
        lhs.a = field.add(std::move(lhs.a), rhs.a);
        lhs.b = field.add(std::move(lhs.b), rhs.b);
        const bool extended = lhs.extended || rhs.extended;
        lhs.discriminant = extended ? commonDiscriminant(lhs, rhs) : zero();
        lhs.extended = extended && !field.isZero(lhs.b);
        return lhs;
    };
    const auto negateValue = [&](SmallQuadraticExtensionValue value) {
        value.a = field.negate(std::move(value.a));
        value.b = field.negate(std::move(value.b));
        return value;
    };
    const auto multiplyValues = [&](SmallQuadraticExtensionValue lhs,
                                    SmallQuadraticExtensionValue rhs)
        -> std::optional<SmallQuadraticExtensionValue> {
        auto aligned = alignPair(std::move(lhs), std::move(rhs));
        if (!aligned)
            return std::nullopt;
        lhs = std::move(aligned->first);
        rhs = std::move(aligned->second);
        const bool extended = lhs.extended || rhs.extended;
        const SmallRadicalValue d = extended ? commonDiscriminant(lhs, rhs) : zero();
        SmallQuadraticExtensionValue result;
        result.extended = extended;
        result.discriminant = extended ? d : zero();
        result.a = field.add(
            field.multiply(lhs.a, rhs.a),
            extended
                ? field.multiply(field.multiply(lhs.b, rhs.b), d)
                : zero());
        result.b = field.add(
            field.multiply(lhs.a, rhs.b),
            field.multiply(lhs.b, rhs.a));
        if (field.isZero(result.b)) {
            result.b = zero();
            result.discriminant = zero();
            result.extended = false;
        }
        return result;
    };

    if (is(BuiltinId::Negate) && call.arguments.size() == 1) {
        const auto value = parseSmallQuadraticExtensionExpression(
            call.arguments.front(), field, builtins);
        return value ? std::optional<SmallQuadraticExtensionValue>{negateValue(*value)}
                     : std::nullopt;
    }
    if ((is(BuiltinId::Add) || is(BuiltinId::Subtract)) && call.arguments.size() >= 2) {
        auto result = parseSmallQuadraticExtensionExpression(
            call.arguments.front(), field, builtins);
        if (!result)
            return std::nullopt;
        for (std::size_t i = 1; i < call.arguments.size(); ++i) {
            auto rhs = parseSmallQuadraticExtensionExpression(call.arguments[i], field, builtins);
            if (!rhs)
                return std::nullopt;
            if (is(BuiltinId::Subtract))
                *rhs = negateValue(std::move(*rhs));
            result = addValues(std::move(*result), std::move(*rhs));
            if (!result)
                return std::nullopt;
        }
        return result;
    }
    if (is(BuiltinId::Multiply) && call.arguments.size() >= 2) {
        auto result = parseSmallQuadraticExtensionExpression(
            call.arguments.front(), field, builtins);
        if (!result)
            return std::nullopt;
        for (std::size_t i = 1; i < call.arguments.size(); ++i) {
            auto rhs = parseSmallQuadraticExtensionExpression(
                call.arguments[i], field, builtins);
            if (!rhs)
                return std::nullopt;
            result = multiplyValues(std::move(*result), std::move(*rhs));
            if (!result)
                return std::nullopt;
        }
        return result;
    }
    if (is(BuiltinId::Divide) && call.arguments.size() == 2) {
        auto numerator = parseSmallQuadraticExtensionExpression(
            call.arguments[0], field, builtins);
        auto denominator = parseSmallQuadraticExtensionExpression(
            call.arguments[1], field, builtins);
        if (!numerator || !denominator)
            return std::nullopt;
        auto aligned = alignPair(std::move(*numerator), std::move(*denominator));
        if (!aligned)
            return std::nullopt;
        numerator = std::move(aligned->first);
        denominator = std::move(aligned->second);
        if (!denominator->extended) {
            const auto a = field.divide(numerator->a, denominator->a);
            const auto b = field.divide(numerator->b, denominator->a);
            if (!a || !b)
                return std::nullopt;
            auto result = *numerator;
            result.a = *a;
            result.b = *b;
            return result;
        }
        const SmallRadicalValue d = denominator->discriminant;
        const auto norm = field.subtract(
            field.multiply(denominator->a, denominator->a),
            field.multiply(field.multiply(denominator->b, denominator->b), d));
        if (field.isZero(norm))
            return std::nullopt;
        SmallQuadraticExtensionValue conjugate{
            denominator->a, field.negate(denominator->b), d, true};
        const auto multiplied = multiplyValues(*numerator, conjugate);
        if (!multiplied)
            return std::nullopt;
        const auto a = field.divide(multiplied->a, norm);
        const auto b = field.divide(multiplied->b, norm);
        if (!a || !b)
            return std::nullopt;
        return SmallQuadraticExtensionValue{*a, *b, d, !field.isZero(*b)};
    }
    return std::nullopt;
}

[[nodiscard]] ExactSignState smallQuadraticExtensionSign(
    const SmallQuadraticExtensionValue& value,
    const SmallRadicalField& field) {
    if (!value.extended || field.isZero(value.b))
        return field.sign(value.a);
    const ExactSignState dSign = field.sign(value.discriminant);
    if (dSign != ExactSignState::Positive)
        return dSign == ExactSignState::Zero ? field.sign(value.a) : ExactSignState::Unknown;
    const ExactSignState aSign = field.sign(value.a);
    const ExactSignState bSign = field.sign(value.b);
    if (bSign == ExactSignState::Zero)
        return aSign;
    if (aSign == ExactSignState::Zero)
        return bSign;
    if (aSign == ExactSignState::Unknown || bSign == ExactSignState::Unknown)
        return ExactSignState::Unknown;
    if (aSign == bSign)
        return aSign;
    const auto aa = field.multiply(value.a, value.a);
    const auto bbD = field.multiply(
        field.multiply(value.b, value.b), value.discriminant);
    const ExactSignState magnitude = field.sign(field.subtract(aa, bbD));
    if (magnitude == ExactSignState::Zero)
        return ExactSignState::Zero;
    if (magnitude == ExactSignState::Unknown)
        return ExactSignState::Unknown;
    return magnitude == ExactSignState::Positive ? aSign : bSign;
}

[[nodiscard]] Expr smallQuadraticExtensionExpression(
    const SmallQuadraticExtensionValue& value,
    const SmallRadicalField& field,
    const evaluation::BuiltinRegistry& builtins) {
    Expr aExpr = field.expression(value.a, builtins);
    if (!value.extended || field.isZero(value.b))
        return aExpr;
    Expr rootExpr = Expr::call(
        builtins.symbol(BuiltinId::Sqrt),
        {field.expression(value.discriminant, builtins)});
    const auto one = field.rational(Rational{BigInt{1}});
    Expr radicalTerm = field.equal(value.b, one)
        ? std::move(rootExpr)
        : field.equal(value.b, field.negate(one))
            ? Expr::call(builtins.symbol(BuiltinId::Negate), {std::move(rootExpr)})
            : Expr::call(
                builtins.symbol(BuiltinId::Multiply),
                {field.expression(value.b, builtins), std::move(rootExpr)});
    if (field.isZero(value.a))
        return radicalTerm;
    return Expr::call(
        builtins.symbol(BuiltinId::Add), {std::move(aExpr), std::move(radicalTerm)});
}

[[nodiscard]] SmallQuadraticExtensionValue squareSmallQuadraticExtension(
    const SmallQuadraticExtensionValue& value,
    const SmallRadicalField& field) {
    SmallQuadraticExtensionValue result;
    result.a = field.add(
        field.multiply(value.a, value.a),
        value.extended
            ? field.multiply(field.multiply(value.b, value.b), value.discriminant)
            : field.rational(Rational{BigInt{0}}));
    result.b = value.extended
        ? field.multiply(
            field.multiply(value.a, value.b),
            field.rational(Rational{BigInt{2}}))
        : field.rational(Rational{BigInt{0}});
    result.discriminant = value.discriminant;
    result.extended = value.extended && !field.isZero(result.b);
    return result;
}

struct SmallQuadraticTowerValue final {
    std::vector<SmallRadicalValue> coefficient;
};

class SmallQuadraticTowerField final {
public:
    static constexpr std::size_t kMaxQuadraticGenerators = 5;

    [[nodiscard]] std::size_t level() const noexcept { return radicands_.size(); }

    [[nodiscard]] SmallQuadraticTowerValue base(SmallRadicalValue value) const {
        SmallQuadraticTowerValue result;
        result.coefficient.resize(std::size_t{1} << level());
        result.coefficient[0] = std::move(value);
        return result;
    }

    [[nodiscard]] SmallQuadraticTowerValue rational(Rational value) const {
        return base(base_.rational(std::move(value)));
    }

    [[nodiscard]] SmallQuadraticTowerValue lift(SmallQuadraticTowerValue value) const {
        value.coefficient.resize(std::size_t{1} << level());
        return value;
    }

    [[nodiscard]] SmallQuadraticTowerValue add(
        SmallQuadraticTowerValue lhs,
        const SmallQuadraticTowerValue& rhs) const {
        lhs = lift(std::move(lhs));
        const auto liftedRhs = lift(rhs);
        for (std::size_t i = 0; i < lhs.coefficient.size(); ++i)
            lhs.coefficient[i] = base_.add(std::move(lhs.coefficient[i]), liftedRhs.coefficient[i]);
        return lhs;
    }

    [[nodiscard]] SmallQuadraticTowerValue subtract(
        SmallQuadraticTowerValue lhs,
        const SmallQuadraticTowerValue& rhs) const {
        lhs = lift(std::move(lhs));
        const auto liftedRhs = lift(rhs);
        for (std::size_t i = 0; i < lhs.coefficient.size(); ++i)
            lhs.coefficient[i] = base_.subtract(
                std::move(lhs.coefficient[i]), liftedRhs.coefficient[i]);
        return lhs;
    }

    [[nodiscard]] SmallQuadraticTowerValue negate(SmallQuadraticTowerValue value) const {
        value = lift(std::move(value));
        for (auto& coefficient : value.coefficient)
            coefficient = base_.negate(std::move(coefficient));
        return value;
    }

    [[nodiscard]] SmallQuadraticTowerValue multiply(
        const SmallQuadraticTowerValue& lhs,
        const SmallQuadraticTowerValue& rhs) const {
        return fromLevel(multiplyLevel(toLevel(lhs, level()), toLevel(rhs, level()), level()));
    }

    [[nodiscard]] std::optional<SmallQuadraticTowerValue> divide(
        const SmallQuadraticTowerValue& lhs,
        const SmallQuadraticTowerValue& rhs) const {
        const auto inverse = inverseLevel(toLevel(rhs, level()), level());
        if (!inverse)
            return std::nullopt;
        return fromLevel(multiplyLevel(toLevel(lhs, level()), *inverse, level()));
    }

    [[nodiscard]] bool isZero(const SmallQuadraticTowerValue& value) const {
        const auto lifted = lift(value);
        for (const auto& coefficient : lifted.coefficient)
            if (!base_.isZero(coefficient))
                return false;
        return true;
    }

    [[nodiscard]] bool equal(
        const SmallQuadraticTowerValue& lhs,
        const SmallQuadraticTowerValue& rhs) const {
        return isZero(subtract(lhs, rhs));
    }

    [[nodiscard]] ExactSignState sign(const SmallQuadraticTowerValue& value) const {
        return signLevel(toLevel(value, level()), level());
    }

    [[nodiscard]] std::optional<SmallQuadraticTowerValue> exactSquareRoot(
        const SmallQuadraticTowerValue& value) const {
        auto root = squareRootLevel(toLevel(value, level()), level());
        if (!root)
            return std::nullopt;
        auto result = fromLevel(std::move(*root));
        if (!equal(multiply(result, result), value))
            return std::nullopt;
        const ExactSignState state = sign(result);
        if (state == ExactSignState::Negative)
            result = negate(std::move(result));
        else if (state == ExactSignState::Unknown)
            return std::nullopt;
        return result;
    }

    [[nodiscard]] std::optional<SmallQuadraticTowerValue> adjoinSquareRoot(
        const SmallQuadraticTowerValue& radicand) {
        if (sign(radicand) != ExactSignState::Positive)
            return std::nullopt;
        return adjoinPositiveSquareRoot(radicand);
    }

    // 呼出側が実幾何からradicand>0を既にexact証明している場合の入口。
    // PPR等では d^2>0 かつ (4r^2-d^2)>0 から積の正値性が自明なので，
    // 深いquadratic towerに対して同じsign判定をもう一度再帰実行しない。
    [[nodiscard]] std::optional<SmallQuadraticTowerValue> adjoinPositiveSquareRoot(
        const SmallQuadraticTowerValue& radicand) {
        if (level() >= kMaxQuadraticGenerators)
            return std::nullopt;
        const std::size_t oldLevel = level();
        radicands_.push_back(toLevel(radicand, oldLevel));
        SmallQuadraticTowerValue generator;
        generator.coefficient.resize(std::size_t{1} << (oldLevel + 1));
        generator.coefficient[std::size_t{1} << oldLevel] =
            base_.rational(Rational{BigInt{1}});
        return generator;
    }

    [[nodiscard]] Expr expression(
        const SmallQuadraticTowerValue& value,
        const evaluation::BuiltinRegistry& builtins) const {
        return expressionLevel(toLevel(value, level()), level(), builtins);
    }

    [[nodiscard]] SmallRadicalField& baseField() noexcept { return base_; }
    [[nodiscard]] const SmallRadicalField& baseField() const noexcept { return base_; }

private:
    using LevelValue = std::vector<SmallRadicalValue>;

    SmallRadicalField base_;
    std::vector<LevelValue> radicands_;

    [[nodiscard]] LevelValue toLevel(
        const SmallQuadraticTowerValue& value,
        std::size_t targetLevel) const {
        LevelValue result(std::size_t{1} << targetLevel);
        const std::size_t copyCount = std::min(result.size(), value.coefficient.size());
        for (std::size_t i = 0; i < copyCount; ++i)
            result[i] = value.coefficient[i];
        return result;
    }

    [[nodiscard]] SmallQuadraticTowerValue fromLevel(LevelValue value) const {
        value.resize(std::size_t{1} << level());
        return SmallQuadraticTowerValue{std::move(value)};
    }

    [[nodiscard]] LevelValue addLevel(
        LevelValue lhs,
        const LevelValue& rhs,
        std::size_t currentLevel) const {
        const std::size_t count = std::size_t{1} << currentLevel;
        lhs.resize(count);
        for (std::size_t i = 0; i < count; ++i)
            lhs[i] = base_.add(std::move(lhs[i]), rhs[i]);
        return lhs;
    }

    [[nodiscard]] LevelValue subtractLevel(
        LevelValue lhs,
        const LevelValue& rhs,
        std::size_t currentLevel) const {
        const std::size_t count = std::size_t{1} << currentLevel;
        lhs.resize(count);
        for (std::size_t i = 0; i < count; ++i)
            lhs[i] = base_.subtract(std::move(lhs[i]), rhs[i]);
        return lhs;
    }

    [[nodiscard]] LevelValue negateLevel(LevelValue value, std::size_t currentLevel) const {
        value.resize(std::size_t{1} << currentLevel);
        for (auto& coefficient : value)
            coefficient = base_.negate(std::move(coefficient));
        return value;
    }

    [[nodiscard]] bool isZeroLevel(
        const LevelValue& value,
        std::size_t currentLevel) const {
        const std::size_t count = std::size_t{1} << currentLevel;
        for (std::size_t i = 0; i < count; ++i)
            if (!base_.isZero(value[i]))
                return false;
        return true;
    }

    [[nodiscard]] LevelValue lowerHalf(
        const LevelValue& value,
        std::size_t currentLevel) const {
        const std::size_t half = std::size_t{1} << (currentLevel - 1);
        LevelValue result(half);
        for (std::size_t i = 0; i < half; ++i)
            result[i] = value[i];
        return result;
    }

    [[nodiscard]] LevelValue upperHalf(
        const LevelValue& value,
        std::size_t currentLevel) const {
        const std::size_t half = std::size_t{1} << (currentLevel - 1);
        LevelValue result(half);
        for (std::size_t i = 0; i < half; ++i)
            result[i] = value[i + half];
        return result;
    }

    [[nodiscard]] LevelValue combineHalves(
        const LevelValue& low,
        const LevelValue& high,
        std::size_t currentLevel) const {
        const std::size_t half = std::size_t{1} << (currentLevel - 1);
        LevelValue result(std::size_t{1} << currentLevel);
        for (std::size_t i = 0; i < half; ++i) {
            result[i] = low[i];
            result[i + half] = high[i];
        }
        return result;
    }

    [[nodiscard]] LevelValue multiplyLevel(
        const LevelValue& lhs,
        const LevelValue& rhs,
        std::size_t currentLevel) const {
        if (currentLevel == 0)
            return LevelValue{base_.multiply(lhs[0], rhs[0])};
        const auto a = lowerHalf(lhs, currentLevel);
        const auto b = upperHalf(lhs, currentLevel);
        const auto c = lowerHalf(rhs, currentLevel);
        const auto d = upperHalf(rhs, currentLevel);
        const auto ac = multiplyLevel(a, c, currentLevel - 1);
        const auto bd = multiplyLevel(b, d, currentLevel - 1);
        const auto bdRadicand = multiplyLevel(
            bd, radicands_[currentLevel - 1], currentLevel - 1);
        const auto ad = multiplyLevel(a, d, currentLevel - 1);
        const auto bc = multiplyLevel(b, c, currentLevel - 1);
        return combineHalves(
            addLevel(ac, bdRadicand, currentLevel - 1),
            addLevel(ad, bc, currentLevel - 1),
            currentLevel);
    }

    [[nodiscard]] std::optional<LevelValue> inverseLevel(
        const LevelValue& value,
        std::size_t currentLevel) const {
        if (currentLevel == 0) {
            const auto inverse = base_.divide(
                base_.rational(Rational{BigInt{1}}), value[0]);
            return inverse ? std::optional<LevelValue>{LevelValue{*inverse}} : std::nullopt;
        }
        const auto a = lowerHalf(value, currentLevel);
        const auto b = upperHalf(value, currentLevel);
        const auto aa = multiplyLevel(a, a, currentLevel - 1);
        const auto bb = multiplyLevel(b, b, currentLevel - 1);
        const auto bbRadicand = multiplyLevel(
            bb, radicands_[currentLevel - 1], currentLevel - 1);
        const auto norm = subtractLevel(aa, bbRadicand, currentLevel - 1);
        const auto inverseNorm = inverseLevel(norm, currentLevel - 1);
        if (!inverseNorm)
            return std::nullopt;
        const auto low = multiplyLevel(a, *inverseNorm, currentLevel - 1);
        auto high = multiplyLevel(b, *inverseNorm, currentLevel - 1);
        high = negateLevel(std::move(high), currentLevel - 1);
        return combineHalves(low, high, currentLevel);
    }

    [[nodiscard]] ExactSignState signLevel(
        const LevelValue& value,
        std::size_t currentLevel) const {
        if (currentLevel == 0)
            return base_.sign(value[0]);
        const auto a = lowerHalf(value, currentLevel);
        const auto b = upperHalf(value, currentLevel);
        const ExactSignState aSign = signLevel(a, currentLevel - 1);
        const ExactSignState bSign = signLevel(b, currentLevel - 1);
        if (bSign == ExactSignState::Zero)
            return aSign;
        if (aSign == ExactSignState::Zero)
            return bSign;
        if (aSign == ExactSignState::Unknown || bSign == ExactSignState::Unknown)
            return ExactSignState::Unknown;
        if (aSign == bSign)
            return aSign;
        const auto aa = multiplyLevel(a, a, currentLevel - 1);
        const auto bb = multiplyLevel(b, b, currentLevel - 1);
        const auto bbRadicand = multiplyLevel(
            bb, radicands_[currentLevel - 1], currentLevel - 1);
        const ExactSignState magnitude = signLevel(
            subtractLevel(aa, bbRadicand, currentLevel - 1), currentLevel - 1);
        if (magnitude == ExactSignState::Zero)
            return ExactSignState::Zero;
        if (magnitude == ExactSignState::Unknown)
            return ExactSignState::Unknown;
        return magnitude == ExactSignState::Positive ? aSign : bSign;
    }

    [[nodiscard]] std::optional<LevelValue> squareRootLevel(
        const LevelValue& value,
        std::size_t currentLevel) const {
        if (currentLevel == 0) {
            const auto root = base_.exactSquareRoot(value[0]);
            return root ? std::optional<LevelValue>{LevelValue{*root}} : std::nullopt;
        }
        const auto a = lowerHalf(value, currentLevel);
        const auto b = upperHalf(value, currentLevel);
        const auto& d = radicands_[currentLevel - 1];

        const auto normalizePositive = [&](LevelValue root) -> std::optional<LevelValue> {
            const auto squared = multiplyLevel(root, root, currentLevel);
            if (!isZeroLevel(subtractLevel(squared, value, currentLevel), currentLevel))
                return std::nullopt;
            const ExactSignState state = signLevel(root, currentLevel);
            if (state == ExactSignState::Negative)
                root = negateLevel(std::move(root), currentLevel);
            else if (state == ExactSignState::Unknown)
                return std::nullopt;
            return root;
        };

        if (isZeroLevel(b, currentLevel - 1)) {
            if (const auto low = squareRootLevel(a, currentLevel - 1)) {
                LevelValue zeroHigh(std::size_t{1} << (currentLevel - 1));
                if (auto checked = normalizePositive(
                        combineHalves(*low, zeroHigh, currentLevel)))
                    return checked;
            }
            const auto inverseD = inverseLevel(d, currentLevel - 1);
            if (inverseD) {
                const auto divided = multiplyLevel(a, *inverseD, currentLevel - 1);
                if (const auto high = squareRootLevel(divided, currentLevel - 1)) {
                    LevelValue zeroLow(std::size_t{1} << (currentLevel - 1));
                    if (auto checked = normalizePositive(
                            combineHalves(zeroLow, *high, currentLevel)))
                        return checked;
                }
            }
            return std::nullopt;
        }

        const auto aa = multiplyLevel(a, a, currentLevel - 1);
        const auto bb = multiplyLevel(b, b, currentLevel - 1);
        const auto dbb = multiplyLevel(bb, d, currentLevel - 1);
        const auto delta = subtractLevel(aa, dbb, currentLevel - 1);
        const auto rootDelta = squareRootLevel(delta, currentLevel - 1);
        if (!rootDelta)
            return std::nullopt;

        LevelValue two(std::size_t{1} << (currentLevel - 1));
        two[0] = base_.rational(Rational{BigInt{2}});
        const auto inverseTwo = inverseLevel(two, currentLevel - 1);
        if (!inverseTwo)
            return std::nullopt;
        for (int deltaSign : {1, -1}) {
            auto z = deltaSign > 0
                ? addLevel(a, *rootDelta, currentLevel - 1)
                : subtractLevel(a, *rootDelta, currentLevel - 1);
            z = multiplyLevel(z, *inverseTwo, currentLevel - 1);
            const auto x = squareRootLevel(z, currentLevel - 1);
            if (!x || isZeroLevel(*x, currentLevel - 1))
                continue;
            auto twoX = addLevel(*x, *x, currentLevel - 1);
            const auto inverseTwoX = inverseLevel(twoX, currentLevel - 1);
            if (!inverseTwoX)
                continue;
            const auto y = multiplyLevel(b, *inverseTwoX, currentLevel - 1);
            if (auto checked = normalizePositive(combineHalves(*x, y, currentLevel)))
                return checked;
        }
        return std::nullopt;
    }

    [[nodiscard]] Expr expressionLevel(
        const LevelValue& value,
        std::size_t currentLevel,
        const evaluation::BuiltinRegistry& builtins) const {
        if (currentLevel == 0)
            return base_.expression(value[0], builtins);
        const auto a = lowerHalf(value, currentLevel);
        const auto b = upperHalf(value, currentLevel);
        Expr aExpr = expressionLevel(a, currentLevel - 1, builtins);
        if (isZeroLevel(b, currentLevel - 1))
            return aExpr;
        Expr bExpr = expressionLevel(b, currentLevel - 1, builtins);
        Expr dExpr = expressionLevel(
            radicands_[currentLevel - 1], currentLevel - 1, builtins);
        Expr rootExpr = Expr::call(
            builtins.symbol(BuiltinId::Sqrt), {std::move(dExpr)});
        LevelValue one(std::size_t{1} << (currentLevel - 1));
        one[0] = base_.rational(Rational{BigInt{1}});
        Expr radicalTerm = isZeroLevel(
                subtractLevel(b, one, currentLevel - 1), currentLevel - 1)
            ? std::move(rootExpr)
            : Expr::call(
                builtins.symbol(BuiltinId::Multiply),
                {std::move(bExpr), std::move(rootExpr)});
        if (isZeroLevel(a, currentLevel - 1))
            return radicalTerm;
        return Expr::call(
            builtins.symbol(BuiltinId::Add), {std::move(aExpr), std::move(radicalTerm)});
    }
};

[[nodiscard]] std::optional<SmallQuadraticTowerValue> parseSmallQuadraticTowerExpression(
    const Expr& expression,
    SmallQuadraticTowerField& field,
    const evaluation::BuiltinRegistry& builtins) {
    if (const auto base = parseSmallRadicalExpression(
            expression, field.baseField(), builtins))
        return field.base(*base);
    if (!expression.isCall())
        return std::nullopt;

    const auto& call = expression.asCall();
    const auto is = [&](BuiltinId id) { return call.head.sameIdentity(builtins.symbol(id)); };
    if (is(BuiltinId::Sqrt) && call.arguments.size() == 1) {
        auto radicand = parseSmallQuadraticTowerExpression(
            call.arguments.front(), field, builtins);
        if (!radicand)
            return std::nullopt;
        *radicand = field.lift(std::move(*radicand));
        if (const auto existing = field.exactSquareRoot(*radicand))
            return existing;
        return field.adjoinSquareRoot(*radicand);
    }
    if (is(BuiltinId::Negate) && call.arguments.size() == 1) {
        const auto value = parseSmallQuadraticTowerExpression(
            call.arguments.front(), field, builtins);
        return value ? std::optional<SmallQuadraticTowerValue>{field.negate(*value)}
                     : std::nullopt;
    }
    if ((is(BuiltinId::Add) || is(BuiltinId::Subtract)) && call.arguments.size() >= 2) {
        auto result = parseSmallQuadraticTowerExpression(
            call.arguments.front(), field, builtins);
        if (!result)
            return std::nullopt;
        for (std::size_t i = 1; i < call.arguments.size(); ++i) {
            const auto rhs = parseSmallQuadraticTowerExpression(
                call.arguments[i], field, builtins);
            if (!rhs)
                return std::nullopt;
            result = is(BuiltinId::Add)
                ? field.add(std::move(*result), *rhs)
                : field.subtract(std::move(*result), *rhs);
        }
        return field.lift(std::move(*result));
    }
    if (is(BuiltinId::Multiply) && call.arguments.size() >= 2) {
        auto result = parseSmallQuadraticTowerExpression(
            call.arguments.front(), field, builtins);
        if (!result)
            return std::nullopt;
        for (std::size_t i = 1; i < call.arguments.size(); ++i) {
            const auto rhs = parseSmallQuadraticTowerExpression(
                call.arguments[i], field, builtins);
            if (!rhs)
                return std::nullopt;
            result = field.multiply(*result, *rhs);
        }
        return field.lift(std::move(*result));
    }
    if (is(BuiltinId::Divide) && call.arguments.size() == 2) {
        const auto numerator = parseSmallQuadraticTowerExpression(
            call.arguments[0], field, builtins);
        const auto denominator = parseSmallQuadraticTowerExpression(
            call.arguments[1], field, builtins);
        if (!numerator || !denominator)
            return std::nullopt;
        return field.divide(*numerator, *denominator);
    }
    if (is(BuiltinId::Power) && call.arguments.size() == 2
        && call.arguments[1].isNumber() && call.arguments[1].asNumber().isReal()) {
        const Rational exponent = call.arguments[1].asNumber().asReal().toRational();
        if (!exponent.isInteger())
            return std::nullopt;
        std::optional<std::int64_t> exponent64;
        for (std::int64_t candidate = -8; candidate <= 8; ++candidate)
            if (exponent.numerator() == BigInt{candidate}) {
                exponent64 = candidate;
                break;
            }
        if (!exponent64)
            return std::nullopt;
        const auto base = parseSmallQuadraticTowerExpression(
            call.arguments[0], field, builtins);
        if (!base)
            return std::nullopt;
        SmallQuadraticTowerValue result = field.rational(Rational{BigInt{1}});
        SmallQuadraticTowerValue factor = *base;
        std::uint64_t magnitude = static_cast<std::uint64_t>(
            *exponent64 < 0 ? -*exponent64 : *exponent64);
        while (magnitude != 0) {
            if ((magnitude & 1u) != 0)
                result = field.multiply(result, factor);
            magnitude >>= 1u;
            if (magnitude != 0)
                factor = field.multiply(factor, factor);
        }
        if (*exponent64 < 0)
            return field.divide(field.rational(Rational{BigInt{1}}), result);
        return result;
    }
    return std::nullopt;
}

[[nodiscard]] std::optional<ExactSignState> boundedRadicalSignState(
    const Expr& value,
    const evaluation::BuiltinRegistry& builtins) {
    SmallRadicalField field;
    if (const auto bounded = parseSmallRadicalExpression(value, field, builtins))
        return field.sign(*bounded);
    if (const auto quadratic = parseSmallQuadraticExtensionExpression(value, field, builtins))
        return smallQuadraticExtensionSign(*quadratic, field);
    SmallQuadraticTowerField tower;
    if (const auto towerValue = parseSmallQuadraticTowerExpression(value, tower, builtins))
        return tower.sign(*towerValue);
    return std::nullopt;
}

[[nodiscard]] std::optional<Expr> canonicalBoundedRadicalExpression(
    const Expr& value,
    const evaluation::BuiltinRegistry& builtins) {
    SmallRadicalField field;
    const auto bounded = parseSmallRadicalExpression(value, field, builtins);
    if (!bounded)
        return std::nullopt;
    return field.expression(*bounded, builtins);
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
        SmallRadicalValue radius;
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

            // fast pathも公開前に元の3直線条件へexact再代入する。
            // Service層でExprへ戻して再評価すると，sqrt[2],sqrt[5]のような複数根号を
            // general AlgebraicNumberへ再昇格させるため，ここで同じ小体のまま認証する。
            for (std::size_t lineIndex = 0; lineIndex < equations.size(); ++lineIndex) {
                auto signedDistance = field.add(
                    field.add(
                        field.multiply(field.rational(equations[lineIndex].a), solution[0]),
                        field.multiply(field.rational(equations[lineIndex].b), solution[1])),
                    field.rational(equations[lineIndex].c));
                const auto lhs = field.multiply(signedDistance, signedDistance);
                const auto rhs = field.multiply(
                    radiusSquared, field.rational(equations[lineIndex].normSquared));
                if (!field.isZero(field.subtract(lhs, rhs)))
                    return std::nullopt;
            }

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
                exactCandidates.push_back({solution[0], solution[1], solution[2], radiusSquared});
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
            field.expression(candidate.radiusSquared, builtins),
            field.expression(candidate.radius, builtins)});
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

            // TTRもoffset-line constructionを元の距離式でexact認証する。
            const auto exactRadiusSquared = field.rational(radiusSquared);
            for (std::size_t lineIndex = 0; lineIndex < equations.size(); ++lineIndex) {
                auto signedDistance = field.add(
                    field.add(
                        field.multiply(field.rational(equations[lineIndex].a), *h),
                        field.multiply(field.rational(equations[lineIndex].b), *k)),
                    field.rational(equations[lineIndex].c));
                const auto lhs = field.multiply(signedDistance, signedDistance);
                const auto rhs = field.multiply(
                    exactRadiusSquared, field.rational(equations[lineIndex].normSquared));
                if (!field.isZero(field.subtract(lhs, rhs)))
                    return std::nullopt;
            }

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
                    Expr{Number{radiusSquared}},
                    Expr{Number{radius}}});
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

std::optional<Expr> canonicalQuadraticSurdSquareRootExpression(
    const Expr& expression,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics) {
    const auto value = parseQuadraticSurd(expression, builtins);
    if (!value)
        return std::nullopt;

    if (!value->hasRadical()) {
        const auto root = mathematics::exactSquareRoot(
            numeric::RealNumber{value->rational});
        if (!root)
            return std::nullopt;
        return Expr{Number{root->toRational()}};
    }

    const Rational norm = value->rational * value->rational
        - value->radicalCoefficient * value->radicalCoefficient * value->radicand;
    const Rational zero{BigInt{0}};
    if (norm < zero)
        return std::nullopt;
    const auto normRootValue = mathematics::exactSquareRoot(numeric::RealNumber{norm});
    if (!normRootValue)
        return std::nullopt;
    const Rational normRoot = normRootValue->toRational();
    const Rational two{BigInt{2}};

    for (const Rational& squaredRationalPart : {
            (value->rational + normRoot) / two,
            (value->rational - normRoot) / two}) {
        if (squaredRationalPart < zero)
            continue;
        const auto rationalPartValue = mathematics::exactSquareRoot(
            numeric::RealNumber{squaredRationalPart});
        if (!rationalPartValue)
            continue;
        Rational rationalPart = rationalPartValue->toRational();
        if (rationalPart.isZero())
            continue;
        Rational radicalCoefficient = value->radicalCoefficient / (two * rationalPart);
        QuadraticSurd candidate{rationalPart, radicalCoefficient, value->radicand};
        const auto squared = surdMultiply(candidate, candidate);
        if (!squared || squared->rational != value->rational
            || squared->radicalCoefficient != value->radicalCoefficient)
            continue;

        Expr candidateExpression = quadraticSurdExpr(candidate, builtins);
        const ExactSignState sign = exactSignState(candidateExpression, builtins, mathematics);
        if (sign == ExactSignState::Positive)
            return candidateExpression;
        if (sign == ExactSignState::Negative) {
            candidate.rational = -candidate.rational;
            candidate.radicalCoefficient = -candidate.radicalCoefficient;
            return quadraticSurdExpr(candidate, builtins);
        }
    }
    return std::nullopt;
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
    // Geometry constructionが生成するmultiquadratic scalarは構文だけでexact realと
    // 証明できる。一般Simplifierへ先に送ると，sqrt[expanded r^2]のdenestingで
    // 高価な代数数処理へ入るため，小fieldを最優先する。
    if (auto bounded = canonicalBoundedRadicalExpression(expression, builtins_)) {
        expression = std::move(*bounded);
        return true;
    }
    // Three Constraintsのbranch-local quadratic extension a+b*sqrt(D) も
    // Dがbounded real field内で正なら，ここでexact realと証明できる。
    // 表示式を一般Simplifierへ戻さず，queryが生成した浅い形をそのまま保存する。
    if (const auto boundedSign = boundedRadicalSignState(expression, builtins_); boundedSign)
        return *boundedSign != ExactSignState::Unknown;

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
    if (auto bounded = canonicalBoundedRadicalExpression(radius, builtins_))
        radius = std::move(*bounded);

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
    if (auto bounded = canonicalBoundedRadicalExpression(radius, builtins_))
        radius = std::move(*bounded);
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
        // Circle/Circle は3拘束円と同じ bounded quadratic-tower 上で先に解く。
        // 作図済みCircleの中心・半径が nested radical を含む場合，Exprの
        // exactSignStateへ戻すと一般AlgebraicNumber経路へ落ちて交点選択が重くなる。
        // ここでは d^2, base point, h^2 をfield arithmeticだけで計算し，
        // 最後に必要な平方根だけを1段adjoinする。
        {
            SmallQuadraticTowerField field;
            const auto parse = [&](const Expr& value) {
                return parseSmallQuadraticTowerExpression(value, field, builtins_);
            };

            const auto x0 = parse(firstCircle->center.x);
            const auto y0 = parse(firstCircle->center.y);
            const auto r0Squared = parse(firstCircle->radiusSquared);
            const auto x1 = parse(secondCircle->center.x);
            const auto y1 = parse(secondCircle->center.y);
            const auto r1Squared = parse(secondCircle->radiusSquared);
            if (x0 && y0 && r0Squared && x1 && y1 && r1Squared) {
                const auto dxValue = field.subtract(*x1, *x0);
                const auto dyValue = field.subtract(*y1, *y0);
                const auto distanceSquaredValue = field.add(
                    field.multiply(dxValue, dxValue),
                    field.multiply(dyValue, dyValue));
                const ExactSignState distanceSign = field.sign(distanceSquaredValue);
                if (distanceSign == ExactSignState::Zero) {
                    const ExactSignState radiusDifferenceSign = field.sign(
                        field.subtract(*r0Squared, *r1Squared));
                    if (radiusDifferenceSign == ExactSignState::Zero)
                        return {GeometryQueryStatus::Degenerate, {}};
                    if (radiusDifferenceSign == ExactSignState::Positive
                        || radiusDifferenceSign == ExactSignState::Negative)
                        return {};
                    // signが証明できない場合だけ従来Expr経路へfallbackする。
                }
                else if (distanceSign == ExactSignState::Positive) {
                    const auto twoDistanceSquared = field.multiply(
                        field.rational(Rational{BigInt{2}}), distanceSquaredValue);
                    const auto numerator = field.add(
                        field.subtract(*r0Squared, *r1Squared), distanceSquaredValue);
                    const auto tValue = field.divide(numerator, twoDistanceSquared);
                    const auto radiusOverDistance = field.divide(*r0Squared, distanceSquaredValue);
                    if (tValue && radiusOverDistance) {
                        const auto baseXValue = field.add(
                            *x0, field.multiply(*tValue, dxValue));
                        const auto baseYValue = field.add(
                            *y0, field.multiply(*tValue, dyValue));
                        const auto heightSquaredValue = field.subtract(
                            *radiusOverDistance, field.multiply(*tValue, *tValue));
                        const ExactSignState heightSign = field.sign(heightSquaredValue);
                        if (heightSign == ExactSignState::Negative)
                            return {};
                        if (heightSign == ExactSignState::Zero) {
                            ExactPoint2D point{
                                field.expression(baseXValue, builtins_),
                                field.expression(baseYValue, builtins_)};
                            return {GeometryQueryStatus::Success, {GeometryValue{std::move(point)}}};
                        }
                        if (heightSign == ExactSignState::Positive) {
                            auto height = field.exactSquareRoot(heightSquaredValue);
                            if (!height)
                                height = field.adjoinPositiveSquareRoot(heightSquaredValue);
                            if (height) {
                                const auto offsetX = field.multiply(*height, dyValue);
                                const auto offsetY = field.multiply(*height, dxValue);
                                ExactPoint2D firstIntersection{
                                    field.expression(field.subtract(baseXValue, offsetX), builtins_),
                                    field.expression(field.add(baseYValue, offsetY), builtins_)};
                                ExactPoint2D secondIntersection{
                                    field.expression(field.add(baseXValue, offsetX), builtins_),
                                    field.expression(field.subtract(baseYValue, offsetY), builtins_)};
                                return {GeometryQueryStatus::Success,
                                    {GeometryValue{std::move(firstIntersection)},
                                     GeometryValue{std::move(secondIntersection)}}};
                            }
                        }
                    }
                }
                // Unknown sign / tower上限超過だけ従来Expr経路へfallbackする。
            }
        }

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

GeometryQueryResult GeometrySession::lineThroughPoints(
    const ExactPoint2D& first,
    const ExactPoint2D& second) const {
    SmallQuadraticTowerField field;
    const auto parse = [&](const Expr& value) {
        return parseSmallQuadraticTowerExpression(value, field, builtins_);
    };

    const auto x0 = parse(first.x);
    const auto y0 = parse(first.y);
    const auto x1 = parse(second.x);
    const auto y1 = parse(second.y);
    if (!x0 || !y0 || !x1 || !y1)
        return {GeometryQueryStatus::Unresolved, {}};

    const auto dx = field.subtract(*x1, *x0);
    const auto dy = field.subtract(*y1, *y0);
    if (field.isZero(dx)) {
        if (field.isZero(dy))
            return {GeometryQueryStatus::Degenerate, {}};
        // Geometryとしては正しいvertical lineを返す。LinearFunctionConstruction側が
        // f(x)へ表現できない候補だけを除外する。
        return {GeometryQueryStatus::Success, {GeometryValue{ExactLine2D{first, second}}}};
    }

    const auto slope = field.divide(dy, dx);
    if (!slope)
        return {GeometryQueryStatus::Unresolved, {}};
    const auto slopeTimesX = field.multiply(*slope, *x0);
    const auto intercept = field.subtract(*y0, slopeTimesX);
    const auto yAtOne = field.add(intercept, *slope);
    return {GeometryQueryStatus::Success,
        {GeometryValue{ExactLine2D{
            {integer(0), field.expression(intercept, builtins_)},
            {integer(1), field.expression(yAtOne, builtins_)}}}}};
}

GeometryQueryResult GeometrySession::tangentsThroughPoint(
    const ExactPoint2D& point,
    const ExactCircle2D& circle) const {
    SmallQuadraticTowerField field;
    const auto parse = [&](const Expr& value) {
        return parseSmallQuadraticTowerExpression(value, field, builtins_);
    };

    const auto px = parse(point.x);
    const auto py = parse(point.y);
    const auto cx = parse(circle.center.x);
    const auto cy = parse(circle.center.y);
    if (!px || !py || !cx || !cy)
        return {GeometryQueryStatus::Unresolved, {}};

    std::optional<SmallQuadraticTowerValue> radius;
    if (circle.positiveRadius)
        radius = parse(*circle.positiveRadius);
    if (!radius) {
        const auto radiusSquaredInput = parse(circle.radiusSquared);
        if (!radiusSquaredInput)
            return {GeometryQueryStatus::Unresolved, {}};
        const ExactSignState radiusSquaredSign = field.sign(*radiusSquaredInput);
        if (radiusSquaredSign != ExactSignState::Positive)
            return radiusSquaredSign == ExactSignState::Zero
                ? GeometryQueryResult{GeometryQueryStatus::Degenerate, {}}
                : GeometryQueryResult{GeometryQueryStatus::Unresolved, {}};
        radius = field.exactSquareRoot(*radiusSquaredInput);
        if (!radius)
            radius = field.adjoinPositiveSquareRoot(*radiusSquaredInput);
    }
    if (!radius)
        return {GeometryQueryStatus::Unresolved, {}};

    const auto radiusSquared = field.multiply(*radius, *radius);
    const auto dx = field.subtract(*px, *cx);
    const auto dy = field.subtract(*py, *cy);
    const auto distanceSquared = field.add(field.multiply(dx, dx), field.multiply(dy, dy));
    const auto delta = field.subtract(distanceSquared, radiusSquared);
    const ExactSignState deltaSign = field.sign(delta);
    if (deltaSign == ExactSignState::Negative)
        return {GeometryQueryStatus::Success, {}};
    if (deltaSign == ExactSignState::Unknown)
        return {GeometryQueryStatus::Unresolved, {}};
    if (field.isZero(distanceSquared))
        return {GeometryQueryStatus::Unresolved, {}};

    const auto canonicalLineFromDirection = [&](const SmallQuadraticTowerValue& vx,
                                                 const SmallQuadraticTowerValue& vy)
        -> std::optional<ExactLine2D> {
        if (field.isZero(vx)) {
            const auto one = field.rational(Rational{BigInt{1}});
            const auto secondY = field.add(*py, one);
            return ExactLine2D{
                point,
                ExactPoint2D{point.x, field.expression(secondY, builtins_)}};
        }
        const auto slope = field.divide(vy, vx);
        if (!slope)
            return std::nullopt;
        const auto intercept = field.subtract(*py, field.multiply(*slope, *px));
        const auto yAtOne = field.add(intercept, *slope);
        return ExactLine2D{
            {integer(0), field.expression(intercept, builtins_)},
            {integer(1), field.expression(yAtOne, builtins_)}};
    };

    if (deltaSign == ExactSignState::Zero) {
        const auto tangent = canonicalLineFromDirection(field.negate(dy), dx);
        if (!tangent)
            return {GeometryQueryStatus::Unresolved, {}};
        return {GeometryQueryStatus::Success, {GeometryValue{*tangent}}};
    }

    const auto tangentRadicand = field.multiply(radiusSquared, delta);
    std::optional<SmallQuadraticTowerValue> root = field.exactSquareRoot(tangentRadicand);
    if (!root)
        root = field.adjoinPositiveSquareRoot(tangentRadicand);
    if (!root)
        return {GeometryQueryStatus::Unresolved, {}};

    const auto deltaDx = field.multiply(delta, dx);
    const auto deltaDy = field.multiply(delta, dy);
    const auto rootDx = field.multiply(*root, dx);
    const auto rootDy = field.multiply(*root, dy);

    const auto firstVx = field.subtract(field.negate(deltaDx), rootDy);
    const auto firstVy = field.add(field.negate(deltaDy), rootDx);
    const auto secondVx = field.add(field.negate(deltaDx), rootDy);
    const auto secondVy = field.subtract(field.negate(deltaDy), rootDx);

    // 作図公式そのものをexact certificationする。line direction wに対し
    // cross(w, C-P)^2 = r^2 |w|^2 が成立することを確認する。
    const auto certified = [&](const SmallQuadraticTowerValue& vx,
                               const SmallQuadraticTowerValue& vy) {
        const auto centerDx = field.subtract(*cx, *px);
        const auto centerDy = field.subtract(*cy, *py);
        const auto cross = field.subtract(
            field.multiply(vx, centerDy), field.multiply(vy, centerDx));
        const auto lhs = field.multiply(cross, cross);
        const auto normSquared = field.add(field.multiply(vx, vx), field.multiply(vy, vy));
        const auto rhs = field.multiply(radiusSquared, normSquared);
        return field.equal(lhs, rhs);
    };
    if (!certified(firstVx, firstVy) || !certified(secondVx, secondVy))
        return {GeometryQueryStatus::Unresolved, {}};

    const auto firstLine = canonicalLineFromDirection(firstVx, firstVy);
    const auto secondLine = canonicalLineFromDirection(secondVx, secondVy);
    if (!firstLine || !secondLine)
        return {GeometryQueryStatus::Unresolved, {}};
    return {GeometryQueryStatus::Success,
        {GeometryValue{*firstLine}, GeometryValue{*secondLine}}};
}

GeometryQueryResult GeometrySession::commonTangents(
    const ExactCircle2D& first,
    const ExactCircle2D& second) const {
    SmallQuadraticTowerField field;
    const auto parse = [&](const Expr& value) {
        return parseSmallQuadraticTowerExpression(value, field, builtins_);
    };

    const auto x1 = parse(first.center.x);
    const auto y1 = parse(first.center.y);
    const auto x2 = parse(second.center.x);
    const auto y2 = parse(second.center.y);
    if (!x1 || !y1 || !x2 || !y2)
        return {GeometryQueryStatus::Unresolved, {}};

    const auto parseRadius = [&](const ExactCircle2D& circle)
        -> std::optional<SmallQuadraticTowerValue> {
        if (circle.positiveRadius) {
            if (auto value = parse(*circle.positiveRadius))
                return value;
        }
        const auto squared = parse(circle.radiusSquared);
        if (!squared || field.sign(*squared) != ExactSignState::Positive)
            return std::nullopt;
        if (auto root = field.exactSquareRoot(*squared))
            return root;
        return field.adjoinPositiveSquareRoot(*squared);
    };

    const auto radius1 = parseRadius(first);
    const auto radius2 = parseRadius(second);
    if (!radius1 || !radius2)
        return {GeometryQueryStatus::Unresolved, {}};

    const auto dx = field.subtract(*x2, *x1);
    const auto dy = field.subtract(*y2, *y1);
    const auto distanceSquared = field.add(field.multiply(dx, dx), field.multiply(dy, dy));
    if (field.isZero(distanceSquared)) {
        return field.equal(*radius1, *radius2)
            ? GeometryQueryResult{GeometryQueryStatus::Degenerate, {}}
            : GeometryQueryResult{GeometryQueryStatus::Success, {}};
    }
    if (field.sign(distanceSquared) != ExactSignState::Positive)
        return {GeometryQueryStatus::Unresolved, {}};

    std::vector<GeometryValue> candidates;
    candidates.reserve(4);
    const auto one = field.rational(Rational{BigInt{1}});
    const auto minusOne = field.rational(Rational{BigInt{-1}});

    const auto appendFromNormal = [&](const SmallQuadraticTowerValue& nx,
                                      const SmallQuadraticTowerValue& ny,
                                      const SmallQuadraticTowerValue& signedRadius2) -> bool {
        // n is constructed as a unit normal. h gives n.x = h and the first circle
        // is fixed to the +r1 side. Revalidate both signed distances before exposing.
        const auto h = field.subtract(
            field.add(field.multiply(nx, *x1), field.multiply(ny, *y1)), *radius1);
        const auto normSquared = field.add(field.multiply(nx, nx), field.multiply(ny, ny));
        if (!field.equal(normSquared, one))
            return false;
        const auto firstDistance = field.subtract(
            field.add(field.multiply(nx, *x1), field.multiply(ny, *y1)), h);
        const auto secondDistance = field.subtract(
            field.add(field.multiply(nx, *x2), field.multiply(ny, *y2)), h);
        if (!field.equal(firstDistance, *radius1)
            || !field.equal(secondDistance, signedRadius2))
            return false;

        if (field.isZero(ny)) {
            const auto x = field.divide(h, nx);
            if (!x)
                return false;
            candidates.emplace_back(ExactLine2D{
                {field.expression(*x, builtins_), integer(0)},
                {field.expression(*x, builtins_), integer(1)}});
            return true;
        }

        const auto slope = field.divide(field.negate(nx), ny);
        const auto intercept = field.divide(h, ny);
        if (!slope || !intercept)
            return false;
        const auto yAtOne = field.add(*intercept, *slope);
        candidates.emplace_back(ExactLine2D{
            {integer(0), field.expression(*intercept, builtins_)},
            {integer(1), field.expression(yAtOne, builtins_)}});
        return true;
    };

    // Fix the first signed distance to +r1. s2=+1 gives the two external
    // tangents; s2=-1 gives the two internal tangents. Simultaneously flipping
    // the normal and both signs describes the same geometric lines, so these
    // two branches are complete without duplication.
    for (const auto* signValue : {&one, &minusOne}) {
        const auto signedRadius2 = field.multiply(*signValue, *radius2);
        const auto q = field.subtract(signedRadius2, *radius1);
        const auto qSquared = field.multiply(q, q);
        const auto discriminant = field.subtract(distanceSquared, qSquared);
        const ExactSignState discriminantSign = field.sign(discriminant);
        if (discriminantSign == ExactSignState::Negative)
            continue;
        if (discriminantSign == ExactSignState::Unknown)
            return {GeometryQueryStatus::Unresolved, {}};

        if (discriminantSign == ExactSignState::Zero) {
            const auto nxNumerator = field.multiply(q, dx);
            const auto nyNumerator = field.multiply(q, dy);
            const auto nx = field.divide(nxNumerator, distanceSquared);
            const auto ny = field.divide(nyNumerator, distanceSquared);
            if (!nx || !ny || !appendFromNormal(*nx, *ny, signedRadius2))
                return {GeometryQueryStatus::Unresolved, {}};
            continue;
        }

        std::optional<SmallQuadraticTowerValue> root = field.exactSquareRoot(discriminant);
        if (!root)
            root = field.adjoinPositiveSquareRoot(discriminant);
        if (!root)
            return {GeometryQueryStatus::Unresolved, {}};

        for (const auto* rootSign : {&one, &minusOne}) {
            const auto signedRoot = field.multiply(*rootSign, *root);
            const auto nxNumerator = field.subtract(
                field.multiply(q, dx), field.multiply(signedRoot, dy));
            const auto nyNumerator = field.add(
                field.multiply(q, dy), field.multiply(signedRoot, dx));
            const auto nx = field.divide(nxNumerator, distanceSquared);
            const auto ny = field.divide(nyNumerator, distanceSquared);
            if (!nx || !ny || !appendFromNormal(*nx, *ny, signedRadius2))
                return {GeometryQueryStatus::Unresolved, {}};
        }
    }

    return {GeometryQueryStatus::Success, std::move(candidates)};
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

    return tangentsThroughPoint(*point, *circle);
}



// Point/Line/Circleだけの3拘束は有限代数問題であり，numericへ落とす理由がない。
// 各接線branchを signed radius r で展開すると，未知量(h,k,r)に対して
// 「高々2本の一次式 + 1本の共通二次式」へ必ず落ちる。ここではExpr simplifierに
// rank判定を背負わせず，入力scalarをAlgebraicNumberへ一度だけ持ち上げて exact field
// arithmeticで解く。bounded/towerで表せない一般実代数数だけがこのbackendへ入り，
// 非代数的scalar(Pi等)はprimitive exact kernelの対象外としてUnresolvedを返す。
using PrimitiveAlgebraic = symbolic::AlgebraicNumber;
using PrimitiveAlgebraicOp = symbolic::AlgebraicBinaryOperation;
using PrimitiveAlgebraicOrder = symbolic::AlgebraicOrder;

[[nodiscard]] std::optional<PrimitiveAlgebraic> primitiveAlg(
    const Expr& value,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics) {
    return symbolic::exactAlgebraicValue(value, builtins, mathematics);
}

[[nodiscard]] std::optional<PrimitiveAlgebraic> primitiveAlgRational(std::int64_t value) {
    return PrimitiveAlgebraic::fromRational(Rational{BigInt{value}});
}

[[nodiscard]] std::optional<PrimitiveAlgebraic> primitiveAlgCombine(
    const PrimitiveAlgebraic& lhs,
    const PrimitiveAlgebraic& rhs,
    PrimitiveAlgebraicOp operation) {
    evaluation::checkEvaluationCancellation();
    return PrimitiveAlgebraic::combine(lhs, rhs, operation);
}

[[nodiscard]] std::optional<bool> primitiveAlgZero(const PrimitiveAlgebraic& value) {
    evaluation::checkEvaluationCancellation();
    if (const auto* element = value.arithmeticElement())
        return element->isZero();
    const auto zero = primitiveAlgRational(0);
    if (!zero)
        return std::nullopt;
    const auto comparison = value.exactRealCompare(*zero);
    if (!comparison)
        return std::nullopt;
    return *comparison == PrimitiveAlgebraicOrder::Equal;
}

[[nodiscard]] std::optional<int> primitiveAlgSign(const PrimitiveAlgebraic& value) {
    evaluation::checkEvaluationCancellation();
    if (const auto* element = value.arithmeticElement()) {
        const auto sign = element->exactSign();
        if (sign == symbolic::AlgebraicSign::Negative) return -1;
        if (sign == symbolic::AlgebraicSign::Zero) return 0;
        if (sign == symbolic::AlgebraicSign::Positive) return 1;
    }
    const auto zero = primitiveAlgRational(0);
    if (!zero)
        return std::nullopt;
    const auto comparison = value.exactRealCompare(*zero);
    if (!comparison)
        return std::nullopt;
    if (*comparison == PrimitiveAlgebraicOrder::Less)
        return -1;
    if (*comparison == PrimitiveAlgebraicOrder::Greater)
        return 1;
    return 0;
}

[[nodiscard]] std::optional<PrimitiveAlgebraic> primitiveAlgSqrt(
    const PrimitiveAlgebraic& value,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics) {
    const auto sign = primitiveAlgSign(value);
    if (!sign || *sign < 0)
        return std::nullopt;
    if (*sign == 0)
        return primitiveAlgRational(0);
    Expr expression = symbolic::makeCanonicalAlgebraicExpression(value, builtins);
    expression = Expr::call(builtins.symbol(BuiltinId::Sqrt), {std::move(expression)});
    return symbolic::exactAlgebraicValue(expression, builtins, mathematics);
}

[[nodiscard]] std::optional<GeometryQueryResult> circlesFromThreeAlgebraicPrimitives(
    const GeometrySession& session,
    const std::array<CircleThreeConstraint, 3>& constraints,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics) {
    const auto zero = primitiveAlgRational(0);
    const auto one = primitiveAlgRational(1);
    const auto two = primitiveAlgRational(2);
    const auto four = primitiveAlgRational(4);
    if (!zero || !one || !two || !four)
        return std::nullopt;

    const auto add = [](const PrimitiveAlgebraic& a, const PrimitiveAlgebraic& b) {
        return primitiveAlgCombine(a, b, PrimitiveAlgebraicOp::Add);
    };
    const auto sub = [](const PrimitiveAlgebraic& a, const PrimitiveAlgebraic& b) {
        return primitiveAlgCombine(a, b, PrimitiveAlgebraicOp::Subtract);
    };
    const auto mul = [](const PrimitiveAlgebraic& a, const PrimitiveAlgebraic& b) {
        return primitiveAlgCombine(a, b, PrimitiveAlgebraicOp::Multiply);
    };
    const auto div = [](const PrimitiveAlgebraic& a, const PrimitiveAlgebraic& b) {
        return primitiveAlgCombine(a, b, PrimitiveAlgebraicOp::Divide);
    };
    const auto neg = [&](const PrimitiveAlgebraic& a) { return sub(*zero, a); };
    const auto scale = [&](const PrimitiveAlgebraic& a, std::int64_t n) {
        const auto factor = primitiveAlgRational(n);
        return factor ? mul(a, *factor) : std::nullopt;
    };
    const auto squareAlg = [&](const PrimitiveAlgebraic& a) { return mul(a, a); };

    using PrimitiveAlgPointSupport = PrimitiveCirclePointIR<PrimitiveAlgebraic>;
    using PrimitiveAlgLineSupport = PrimitiveCircleLineIR<PrimitiveAlgebraic>;
    using PrimitiveAlgCircleSupport = PrimitiveCircleCircleIR<PrimitiveAlgebraic>;
    using PrimitiveAlgRadiusSupport = PrimitiveCircleRadiusIR<PrimitiveAlgebraic>;
    using PrimitiveAlgSupport = PrimitiveCircleConstraintIR<PrimitiveAlgebraic>;

    std::array<std::optional<PrimitiveAlgSupport>, 3> supports;

    const auto supportValue = [&](const CircleThreeConstraint& constraint)
        -> const GeometryValue* {
        if (const auto* tangent = std::get_if<CircleTangentConstraint>(&constraint)) {
            const GeometryObject* object = session.find(tangent->object);
            if (!object || object->evaluation.status != GeometryEvaluationStatus::Defined
                || !object->evaluation.value)
                return nullptr;
            return &*object->evaluation.value;
        }
        if (const auto* transient = std::get_if<CircleTangentGeometryConstraint>(&constraint))
            return &transient->support;
        return nullptr;
    };

    // 入力scalarを先に全て代数数化し，同一query内で1つのcommon NumberFieldへ埋め込む。
    // これによりsqrt[2], Root[...]等を含む複数supportでpairごとのprimitive-element構成を繰り返さない。
    std::vector<std::pair<Expr, PrimitiveAlgebraic>> inputValues;
    const auto collectInput = [&](const Expr& expression) -> bool {
        evaluation::checkEvaluationCancellation();
        for (const auto& [stored, value] : inputValues) {
            (void)value;
            if (stored == expression)
                return true;
        }
        auto algebraic = primitiveAlg(expression, builtins, mathematics);
        if (!algebraic || algebraic->domain() != symbolic::AlgebraicRootDomain::Real)
            return false;
        inputValues.emplace_back(expression, std::move(*algebraic));
        return true;
    };
    for (const CircleThreeConstraint& constraint : constraints) {
        evaluation::checkEvaluationCancellation();
        if (const auto* pointConstraint = std::get_if<CirclePointConstraint>(&constraint)) {
            const GeometryObject* object = session.find(pointConstraint->point);
            const auto* point = object && object->evaluation.status == GeometryEvaluationStatus::Defined
                    && object->evaluation.value
                ? std::get_if<ExactPoint2D>(&*object->evaluation.value) : nullptr;
            if (!point || !collectInput(point->x) || !collectInput(point->y))
                return std::nullopt;
            continue;
        }
        if (const auto* radius = std::get_if<CircleRadiusConstraint>(&constraint)) {
            if (!collectInput(radius->radius))
                return std::nullopt;
            continue;
        }
        const GeometryValue* support = supportValue(constraint);
        if (!support)
            return std::nullopt;
        if (const auto* line = std::get_if<ExactLine2D>(support)) {
            if (!collectInput(line->first.x) || !collectInput(line->first.y)
                || !collectInput(line->second.x) || !collectInput(line->second.y))
                return std::nullopt;
            continue;
        }
        if (const auto* circle = std::get_if<ExactCircle2D>(support)) {
            if (!collectInput(circle->center.x) || !collectInput(circle->center.y))
                return std::nullopt;
            // positiveRadiusがあるCircleはrだけをcommon fieldへ入れ，r^2はfield内で再構成する。
            // deep materialized radiusSquaredをもう一度AlgebraicNumber化する必要はない。
            if (circle->positiveRadius) {
                if (!collectInput(*circle->positiveRadius))
                    return std::nullopt;
            }
            else if (!collectInput(circle->radiusSquared)) {
                return std::nullopt;
            }
            continue;
        }
        return std::nullopt;
    }
    // 一般Root入力だけはquery全体を1つのcommon arithmetic fieldへ持ち上げる。
    // bounded/tower pathを通過した後なので頻度は低く，ここでは速度より演算閉包を優先する。
    // RationalとRootを別fieldのまま遅延mergeすると，固定Radiusを含むLLR等で
    // RREF中の乗除が未定義になり得るため，最後の一般代数backendでは一度だけ統一する。
    std::vector<PrimitiveAlgebraic> rawInputs;
    rawInputs.reserve(inputValues.size());
    for (const auto& [expression, value] : inputValues) {
        (void)expression;
        rawInputs.push_back(value);
    }
    if (auto common = PrimitiveAlgebraic::withCommonArithmeticField(rawInputs)) {
        if (common->size() != inputValues.size())
            return std::nullopt;
        for (std::size_t i = 0; i < inputValues.size(); ++i)
            inputValues[i].second = std::move((*common)[i]);
    }
    else {
        return std::nullopt;
    }
    const auto inputAlg = [&](const Expr& expression) -> std::optional<PrimitiveAlgebraic> {
        for (const auto& [stored, value] : inputValues)
            if (stored == expression)
                return value;
        return std::nullopt;
    };

    for (std::size_t index = 0; index < constraints.size(); ++index) {
        const auto& constraint = constraints[index];
        if (const auto* pointConstraint = std::get_if<CirclePointConstraint>(&constraint)) {
            const GeometryObject* object = session.find(pointConstraint->point);
            const auto* point = object && object->evaluation.status == GeometryEvaluationStatus::Defined
                    && object->evaluation.value
                ? std::get_if<ExactPoint2D>(&*object->evaluation.value) : nullptr;
            if (!point)
                return std::nullopt;
            const auto x = inputAlg(point->x);
            const auto y = inputAlg(point->y);
            if (!x || !y)
                return std::nullopt;
            const auto x2 = squareAlg(*x);
            const auto y2 = squareAlg(*y);
            if (!x2 || !y2)
                return std::nullopt;
            const auto norm2 = add(*x2, *y2);
            if (!norm2)
                return std::nullopt;
            supports[index] = PrimitiveAlgPointSupport{*x, *y, *norm2};
            continue;
        }
        if (const auto* radiusConstraint = std::get_if<CircleRadiusConstraint>(&constraint)) {
            const auto radius = inputAlg(radiusConstraint->radius);
            if (!radius)
                return std::nullopt;
            const auto radiusSign = primitiveAlgSign(*radius);
            if (!radiusSign)
                return std::nullopt;
            if (*radiusSign <= 0)
                return GeometryQueryResult{GeometryQueryStatus::Degenerate, {}};
            supports[index] = PrimitiveAlgRadiusSupport{*radius};
            continue;
        }

        const GeometryValue* support = supportValue(constraint);
        if (!support)
            return std::nullopt;
        if (const auto* line = std::get_if<ExactLine2D>(support)) {
            const auto x0 = inputAlg(line->first.x);
            const auto y0 = inputAlg(line->first.y);
            const auto x1 = inputAlg(line->second.x);
            const auto y1 = inputAlg(line->second.y);
            if (!x0 || !y0 || !x1 || !y1)
                return std::nullopt;
            const auto a = sub(*y0, *y1);
            const auto b = sub(*x1, *x0);
            const auto x0y1 = mul(*x0, *y1);
            const auto x1y0 = mul(*x1, *y0);
            if (!a || !b || !x0y1 || !x1y0)
                return std::nullopt;
            const auto c = sub(*x0y1, *x1y0);
            const auto a2 = squareAlg(*a);
            const auto b2 = squareAlg(*b);
            if (!c || !a2 || !b2)
                return std::nullopt;
            const auto norm2 = add(*a2, *b2);
            if (!norm2)
                return std::nullopt;
            const auto normSign = primitiveAlgSign(*norm2);
            if (!normSign)
                return std::nullopt;
            if (*normSign == 0)
                return GeometryQueryResult{GeometryQueryStatus::Degenerate, {}};
            if (*normSign < 0)
                return std::nullopt;
            const auto norm = primitiveAlgSqrt(*norm2, builtins, mathematics);
            if (!norm)
                return std::nullopt;
            supports[index] = PrimitiveAlgLineSupport{*a, *b, *c, *norm, *norm2};
            continue;
        }
        const auto* circle = std::get_if<ExactCircle2D>(support);
        if (!circle)
            return std::nullopt;
        const auto cx = inputAlg(circle->center.x);
        const auto cy = inputAlg(circle->center.y);
        if (!cx || !cy)
            return std::nullopt;
        std::optional<PrimitiveAlgebraic> radius;
        std::optional<PrimitiveAlgebraic> r2;
        if (circle->positiveRadius) {
            radius = inputAlg(*circle->positiveRadius);
            if (radius)
                r2 = squareAlg(*radius);
        }
        else {
            r2 = inputAlg(circle->radiusSquared);
            if (r2)
                radius = primitiveAlgSqrt(*r2, builtins, mathematics);
        }
        if (!radius || !r2)
            return std::nullopt;
        const auto radiusSign = primitiveAlgSign(*radius);
        if (!radiusSign)
            return std::nullopt;
        if (*radiusSign <= 0)
            return GeometryQueryResult{GeometryQueryStatus::Degenerate, {}};
        const auto cx2 = squareAlg(*cx);
        const auto cy2 = squareAlg(*cy);
        if (!cx2 || !cy2)
            return std::nullopt;
        const auto centerNorm2 = add(*cx2, *cy2);
        if (!centerNorm2)
            return std::nullopt;
        supports[index] = PrimitiveAlgCircleSupport{
            *cx, *cy, *radius, *r2, *centerNorm2};
    }

    if (!supports[0] || !supports[1] || !supports[2])
        return std::nullopt;
    const std::array<PrimitiveAlgSupport, 3> primitiveConstraints{
        *supports[0], *supports[1], *supports[2]};

    using PrimitiveAlgLinearRow4 = PrimitiveCircleLinearRow4<PrimitiveAlgebraic>;
    const auto makePrimitiveRow = [&](const PrimitiveAlgSupport& constraint, int branch)
        -> std::optional<PrimitiveAlgLinearRow4> {
        bool operationFailed = false;
        const auto requiredScale = [&](const PrimitiveAlgebraic& value, int factor) {
            const auto result = scale(value, factor);
            if (!result) {
                operationFailed = true;
                return *zero;
            }
            return *result;
        };
        const auto requiredNegate = [&](const PrimitiveAlgebraic& value) {
            const auto result = neg(value);
            if (!result) {
                operationFailed = true;
                return *zero;
            }
            return *result;
        };
        const auto requiredSubtract = [&](
            const PrimitiveAlgebraic& lhs, const PrimitiveAlgebraic& rhs) {
            const auto result = sub(lhs, rhs);
            if (!result) {
                operationFailed = true;
                return *zero;
            }
            return *result;
        };
        const auto row = primitiveCircleLinearRow(
            constraint, branch, *zero, *one,
            requiredScale, requiredNegate, requiredSubtract);
        if (!row || operationFailed)
            return std::nullopt;
        return row;
    };

    struct Candidate final {
        PrimitiveAlgebraic h;
        PrimitiveAlgebraic k;
        PrimitiveAlgebraic r;
    };
    std::vector<Candidate> candidates;
    bool infinite = false;
    bool failed = false;

    // Candidateの同値性・拘束再認証は表示Exprの一致ではなく，AlgebraicNumber上で行う。
    // primitive elementやRoot表示が異なっても数学的に同じ値なら同一候補として扱う。
    const auto equal = [&](const PrimitiveAlgebraic& a, const PrimitiveAlgebraic& b)
        -> std::optional<bool> {
        const auto difference = sub(a, b);
        return difference ? primitiveAlgZero(*difference) : std::nullopt;
    };
    const auto isZero = [&](const PrimitiveAlgebraic& value) -> std::optional<bool> {
        return primitiveAlgZero(value);
    };

    // branch列挙や平方化の途中で偽解が混入しても，公開候補へ出す直前に
    // 元のPoint/Line/Circle幾何条件へexactに再代入する。ここをsemantic authorityとする。
    const auto certifyCandidate = [&](
        const PrimitiveAlgebraic& h,
        const PrimitiveAlgebraic& k,
        const PrimitiveAlgebraic& r) -> std::optional<bool> {
        const auto r2 = mul(r, r);
        if (!r2)
            return std::nullopt;
        for (const auto& supportSlot : supports) {
            if (!supportSlot)
                return std::nullopt;
            bool satisfied = false;
            if (const auto* point = std::get_if<PrimitiveAlgPointSupport>(&*supportSlot)) {
                const auto dx = sub(h, point->x);
                const auto dy = sub(k, point->y);
                if (!dx || !dy)
                    return std::nullopt;
                const auto dx2 = mul(*dx, *dx);
                const auto dy2 = mul(*dy, *dy);
                if (!dx2 || !dy2)
                    return std::nullopt;
                auto residual = add(*dx2, *dy2);
                if (!residual)
                    return std::nullopt;
                residual = sub(*residual, *r2);
                if (!residual)
                    return std::nullopt;
                const auto zeroResidual = isZero(*residual);
                if (!zeroResidual)
                    return std::nullopt;
                satisfied = *zeroResidual;
            }
            else if (const auto* line = std::get_if<PrimitiveAlgLineSupport>(&*supportSlot)) {
                const auto ah = mul(line->a, h);
                const auto bk = mul(line->b, k);
                if (!ah || !bk)
                    return std::nullopt;
                auto numerator = add(*ah, *bk);
                if (!numerator)
                    return std::nullopt;
                numerator = add(*numerator, line->c);
                if (!numerator)
                    return std::nullopt;
                const auto numerator2 = mul(*numerator, *numerator);
                const auto rhs = mul(*r2, line->normSquared);
                if (!numerator2 || !rhs)
                    return std::nullopt;
                const auto residual = sub(*numerator2, *rhs);
                if (!residual)
                    return std::nullopt;
                const auto zeroResidual = isZero(*residual);
                if (!zeroResidual)
                    return std::nullopt;
                satisfied = *zeroResidual;
            }
            else if (const auto* fixed = std::get_if<PrimitiveAlgRadiusSupport>(&*supportSlot)) {
                const auto sameRadius = equal(r, fixed->radius);
                if (!sameRadius)
                    return std::nullopt;
                satisfied = *sameRadius;
            }
            else {
                const auto& circle = std::get<PrimitiveAlgCircleSupport>(*supportSlot);
                const auto sameX = equal(h, circle.x);
                const auto sameY = equal(k, circle.y);
                const auto sameR = equal(r, circle.radius);
                if (!sameX || !sameY || !sameR)
                    return std::nullopt;
                if (*sameX && *sameY && *sameR)
                    return false; // support円自身は接円候補ではない。

                const auto dx = sub(h, circle.x);
                const auto dy = sub(k, circle.y);
                if (!dx || !dy)
                    return std::nullopt;
                const auto dx2 = mul(*dx, *dx);
                const auto dy2 = mul(*dy, *dy);
                if (!dx2 || !dy2)
                    return std::nullopt;
                const auto distance2 = add(*dx2, *dy2);
                const auto radiusSum = add(r, circle.radius);
                const auto radiusDifference = sub(r, circle.radius);
                if (!distance2 || !radiusSum || !radiusDifference)
                    return std::nullopt;
                const auto sum2 = mul(*radiusSum, *radiusSum);
                const auto difference2 = mul(*radiusDifference, *radiusDifference);
                if (!sum2 || !difference2)
                    return std::nullopt;
                const auto externalResidual = sub(*distance2, *sum2);
                const auto internalResidual = sub(*distance2, *difference2);
                if (!externalResidual || !internalResidual)
                    return std::nullopt;
                const auto external = isZero(*externalResidual);
                const auto internal = isZero(*internalResidual);
                if (!external || !internal)
                    return std::nullopt;
                satisfied = *external || *internal;
            }
            if (!satisfied)
                return false;
        }
        return true;
    };

    const auto appendCandidate = [&](PrimitiveAlgebraic h, PrimitiveAlgebraic k, PrimitiveAlgebraic r) {
        const auto radiusSign = primitiveAlgSign(r);
        if (!radiusSign) {
            failed = true;
            return;
        }
        if (*radiusSign <= 0)
            return;

        const auto certified = certifyCandidate(h, k, r);
        if (!certified) {
            failed = true;
            return;
        }
        if (!*certified)
            return;

        for (const Candidate& existing : candidates) {
            const auto sameH = equal(h, existing.h);
            const auto sameK = equal(k, existing.k);
            const auto sameR = equal(r, existing.r);
            if (!sameH || !sameK || !sameR) {
                failed = true;
                return;
            }
            if (*sameH && *sameK && *sameR)
                return;
        }
        candidates.push_back({std::move(h), std::move(k), std::move(r)});
    };

    enum class PrimitiveAlgLinearFamilyStatus : std::uint8_t {
        OneParameter,
        Infinite,
        Inconsistent,
        Failure
    };
    struct PrimitiveAlgLinearFamilySolution final {
        PrimitiveAlgLinearFamilyStatus status;
        std::array<PrimitiveAlgebraic, 4> alpha;
        std::array<PrimitiveAlgebraic, 4> beta;
    };
    const auto linearFamilyResult = [&](PrimitiveAlgLinearFamilyStatus status) {
        return PrimitiveAlgLinearFamilySolution{
            status,
            {*zero, *zero, *zero, *zero},
            {*zero, *zero, *zero, *zero}};
    };

    // 一般AlgebraicNumber fallbackでも bounded/tower solver と同じ
    // (H,K,R,Q), Q=H^2+K^2-R^2 の3x4一次系をsemantic authorityとする。
    // 旧 Point/Circle reference quadratic 差分法はここでは使わない。
    const auto solveLinearFamily = [&](const std::array<PrimitiveAlgLinearRow4, 3>& rows)
        -> PrimitiveAlgLinearFamilySolution {
        std::array<std::array<PrimitiveAlgebraic, 5>, 3> matrix{{
            {*zero, *zero, *zero, *zero, *zero},
            {*zero, *zero, *zero, *zero, *zero},
            {*zero, *zero, *zero, *zero, *zero}}};
        for (std::size_t row = 0; row < 3; ++row) {
            for (std::size_t column = 0; column < 4; ++column)
                matrix[row][column] = rows[row].coefficient[column];
            matrix[row][4] = rows[row].rhs;
        }

        std::array<int, 4> pivotRowForColumn{-1, -1, -1, -1};
        std::size_t pivotRow = 0;
        for (std::size_t column = 0; column < 4 && pivotRow < 3; ++column) {
            evaluation::checkEvaluationCancellation();
            std::size_t pivot = pivotRow;
            for (; pivot < 3; ++pivot) {
                const auto isPivotZero = primitiveAlgZero(matrix[pivot][column]);
                if (!isPivotZero)
                    return linearFamilyResult(PrimitiveAlgLinearFamilyStatus::Failure);
                if (!*isPivotZero)
                    break;
            }
            if (pivot == 3)
                continue;
            if (pivot != pivotRow)
                std::swap(matrix[pivot], matrix[pivotRow]);

            const PrimitiveAlgebraic divisor = matrix[pivotRow][column];
            for (std::size_t current = column; current < 5; ++current) {
                const auto quotient = div(matrix[pivotRow][current], divisor);
                if (!quotient)
                    return linearFamilyResult(PrimitiveAlgLinearFamilyStatus::Failure);
                matrix[pivotRow][current] = *quotient;
            }
            for (std::size_t row = 0; row < 3; ++row) {
                if (row == pivotRow)
                    continue;
                const auto factorZero = primitiveAlgZero(matrix[row][column]);
                if (!factorZero)
                    return linearFamilyResult(PrimitiveAlgLinearFamilyStatus::Failure);
                if (*factorZero)
                    continue;
                const PrimitiveAlgebraic factor = matrix[row][column];
                for (std::size_t current = column; current < 5; ++current) {
                    const auto product = mul(factor, matrix[pivotRow][current]);
                    if (!product)
                        return linearFamilyResult(PrimitiveAlgLinearFamilyStatus::Failure);
                    const auto difference = sub(matrix[row][current], *product);
                    if (!difference)
                        return linearFamilyResult(PrimitiveAlgLinearFamilyStatus::Failure);
                    matrix[row][current] = *difference;
                }
            }
            pivotRowForColumn[column] = static_cast<int>(pivotRow);
            ++pivotRow;
        }

        for (std::size_t row = 0; row < 3; ++row) {
            bool anyCoefficient = false;
            for (std::size_t column = 0; column < 4; ++column) {
                const auto coefficientZero = primitiveAlgZero(matrix[row][column]);
                if (!coefficientZero)
                    return linearFamilyResult(PrimitiveAlgLinearFamilyStatus::Failure);
                anyCoefficient = anyCoefficient || !*coefficientZero;
            }
            if (!anyCoefficient) {
                const auto rhsZero = primitiveAlgZero(matrix[row][4]);
                if (!rhsZero)
                    return linearFamilyResult(PrimitiveAlgLinearFamilyStatus::Failure);
                if (!*rhsZero) {
                    return linearFamilyResult(PrimitiveAlgLinearFamilyStatus::Inconsistent);
                }
            }
        }
        if (pivotRow < 3) {
            return linearFamilyResult(PrimitiveAlgLinearFamilyStatus::Infinite);
        }

        std::size_t freeColumn = 4;
        for (std::size_t column = 0; column < 4; ++column) {
            if (pivotRowForColumn[column] < 0) {
                freeColumn = column;
                break;
            }
        }
        if (freeColumn == 4)
            return linearFamilyResult(PrimitiveAlgLinearFamilyStatus::Failure);

        PrimitiveAlgLinearFamilySolution result{
            PrimitiveAlgLinearFamilyStatus::OneParameter,
            {*zero, *zero, *zero, *zero},
            {*zero, *zero, *zero, *zero}};
        result.alpha[freeColumn] = *one;
        for (std::size_t column = 0; column < 4; ++column) {
            const int row = pivotRowForColumn[column];
            if (row < 0)
                continue;
            result.beta[column] = matrix[static_cast<std::size_t>(row)][4];
            const auto negative = neg(matrix[static_cast<std::size_t>(row)][freeColumn]);
            if (!negative)
                return linearFamilyResult(PrimitiveAlgLinearFamilyStatus::Failure);
            result.alpha[column] = *negative;
        }
        return result;
    };

    const auto families = primitiveCircleBranchFamilies(primitiveConstraints);
    for (const PrimitiveCircleBranchFamily& family : families) {
        evaluation::checkEvaluationCancellation();
        std::array<PrimitiveAlgLinearRow4, 3> rows{{
            {{*zero, *zero, *zero, *zero}, *zero},
            {{*zero, *zero, *zero, *zero}, *zero},
            {{*zero, *zero, *zero, *zero}, *zero}}};
        bool valid = true;
        for (std::size_t index = 0; index < primitiveConstraints.size(); ++index) {
            const auto row = makePrimitiveRow(primitiveConstraints[index], family.signs[index]);
            if (!row) {
                valid = false;
                break;
            }
            rows[index] = *row;
        }
        if (!valid) {
            failed = true;
            break;
        }

        const PrimitiveAlgLinearFamilySolution linear = solveLinearFamily(rows);

        if (linear.status == PrimitiveAlgLinearFamilyStatus::Failure) {
            failed = true;
            break;
        }
        if (linear.status == PrimitiveAlgLinearFamilyStatus::Infinite) {
            infinite = true;
            break;
        }
        if (linear.status == PrimitiveAlgLinearFamilyStatus::Inconsistent)
            continue;

        const auto& a = linear.alpha;
        const auto& b = linear.beta;
        const auto a0a0 = mul(a[0], a[0]);
        const auto a1a1 = mul(a[1], a[1]);
        const auto a2a2 = mul(a[2], a[2]);
        if (!a0a0 || !a1a1 || !a2a2) { failed = true; break; }
        auto qa = add(*a0a0, *a1a1);
        if (qa) qa = sub(*qa, *a2a2);
        if (!qa) { failed = true; break; }

        const auto a0b0 = mul(a[0], b[0]);
        const auto a1b1 = mul(a[1], b[1]);
        const auto a2b2 = mul(a[2], b[2]);
        if (!a0b0 || !a1b1 || !a2b2) { failed = true; break; }
        auto qb = add(*a0b0, *a1b1);
        if (qb) qb = sub(*qb, *a2b2);
        if (qb) qb = scale(*qb, 2);
        if (qb) qb = sub(*qb, a[3]);
        if (!qb) { failed = true; break; }

        const auto b0b0 = mul(b[0], b[0]);
        const auto b1b1 = mul(b[1], b[1]);
        const auto b2b2 = mul(b[2], b[2]);
        if (!b0b0 || !b1b1 || !b2b2) { failed = true; break; }
        auto qc = add(*b0b0, *b1b1);
        if (qc) qc = sub(*qc, *b2b2);
        if (qc) qc = sub(*qc, b[3]);
        if (!qc) { failed = true; break; }

        const auto qaZero = primitiveAlgZero(*qa);
        if (!qaZero) { failed = true; break; }
        std::vector<PrimitiveAlgebraic> roots;
        if (*qaZero) {
            const auto qbZero = primitiveAlgZero(*qb);
            if (!qbZero) { failed = true; break; }
            if (*qbZero) {
                const auto qcZero = primitiveAlgZero(*qc);
                if (!qcZero) { failed = true; break; }
                if (*qcZero) infinite = true;
                if (infinite) break;
                continue;
            }
            const auto minusQc = neg(*qc);
            const auto root = minusQc ? div(*minusQc, *qb) : std::nullopt;
            if (!root) { failed = true; break; }
            roots.push_back(*root);
        }
        else {
            const auto qb2 = mul(*qb, *qb);
            const auto qaqc = mul(*qa, *qc);
            const auto fourQaqc = qaqc ? scale(*qaqc, 4) : std::nullopt;
            const auto discriminant = qb2 && fourQaqc ? sub(*qb2, *fourQaqc) : std::nullopt;
            if (!discriminant) { failed = true; break; }
            const auto discriminantSign = primitiveAlgSign(*discriminant);
            if (!discriminantSign) { failed = true; break; }
            if (*discriminantSign < 0)
                continue;
            const auto twoQa = scale(*qa, 2);
            const auto minusQb = neg(*qb);
            if (!twoQa || !minusQb) { failed = true; break; }
            if (*discriminantSign == 0) {
                const auto root = div(*minusQb, *twoQa);
                if (!root) { failed = true; break; }
                roots.push_back(*root);
            }
            else {
                const auto sqrtD = primitiveAlgSqrt(*discriminant, builtins, mathematics);

                if (!sqrtD) { failed = true; break; }
                const auto numerator0 = sub(*minusQb, *sqrtD);
                const auto numerator1 = add(*minusQb, *sqrtD);
                const auto root0 = numerator0 ? div(*numerator0, *twoQa) : std::nullopt;
                const auto root1 = numerator1 ? div(*numerator1, *twoQa) : std::nullopt;
                if (!root0 || !root1) { failed = true; break; }
                roots.push_back(*root0);
                const auto sameRoot = equal(*root0, *root1);
                if (!sameRoot) { failed = true; break; }
                if (!*sameRoot)
                    roots.push_back(*root1);
            }
        }

        for (const PrimitiveAlgebraic& t : roots) {
            std::array<PrimitiveAlgebraic, 3> value{*zero, *zero, *zero};
            for (std::size_t index = 0; index < 3; ++index) {
                const auto at = mul(a[index], t);
                const auto coordinate = at ? add(*at, b[index]) : std::nullopt;
                if (!coordinate) { failed = true; break; }
                value[index] = *coordinate;
            }
            if (failed)
                break;
            appendCandidate(std::move(value[0]), std::move(value[1]), std::move(value[2]));

            if (failed)
                break;
        }
        if (failed || infinite)
            break;
    }
    if (failed)
        return std::nullopt;
    if(infinite)
        return GeometryQueryResult{GeometryQueryStatus::Degenerate,{}};
    std::vector<GeometryValue> result;
    result.reserve(candidates.size());
    for(const Candidate& candidate:candidates){
        const auto r2=primitiveAlgCombine(candidate.r,candidate.r,PrimitiveAlgebraicOp::Multiply);
        if(!r2)return std::nullopt;
        result.emplace_back(ExactCircle2D{
            {symbolic::makeCanonicalAlgebraicExpression(candidate.h,builtins),
             symbolic::makeCanonicalAlgebraicExpression(candidate.k,builtins)},
            symbolic::makeCanonicalAlgebraicExpression(*r2,builtins),
            symbolic::makeCanonicalAlgebraicExpression(candidate.r,builtins)});
    }
    return GeometryQueryResult{GeometryQueryStatus::Success,std::move(result)};
}

GeometryQueryResult GeometrySession::circlesFromCenterAndTangent(
    GeometryObjectId center,
    const GeometryValue& support) const {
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

    const GeometryObject* object = find(center);
    if (!object)
        return {GeometryQueryStatus::NotFound, {}};
    if (object->evaluation.status == GeometryEvaluationStatus::Degenerate)
        return {GeometryQueryStatus::Degenerate, {}};
    if (object->evaluation.status != GeometryEvaluationStatus::Defined || !object->evaluation.value)
        return {GeometryQueryStatus::Unresolved, {}};
    const auto* centerPoint = std::get_if<ExactPoint2D>(&*object->evaluation.value);
    if (!centerPoint)
        return {GeometryQueryStatus::WrongKind, {}};

    std::vector<GeometryValue> candidates;
    bool unresolved = false;
    const auto appendRadius = [&](Expr radius) {
        radius = normalize(std::move(radius));
        const ExactSignState radiusSign = signState(radius);
        if (radiusSign == ExactSignState::Zero || radiusSign == ExactSignState::Negative)
            return;
        if (radiusSign != ExactSignState::Positive) {
            unresolved = true;
            return;
        }
        ExactCircle2D candidate{*centerPoint, square(radius), radius};
        for (const GeometryValue& existingValue : candidates) {
            const auto* existing = std::get_if<ExactCircle2D>(&existingValue);
            if (!existing)
                continue;
            const ExactSignState dr = signState(subtract(existing->radiusSquared, candidate.radiusSquared));
            if (dr == ExactSignState::Zero)
                return;
        }
        candidates.emplace_back(std::move(candidate));
    };

    if (const auto* line = std::get_if<ExactLine2D>(&support)) {
        Expr a = subtract(line->first.y, line->second.y);
        Expr b = subtract(line->second.x, line->first.x);
        Expr c = subtract(
            multiply(line->first.x, line->second.y),
            multiply(line->second.x, line->first.y));
        Expr normSquared = add(square(a), square(b));
        const ExactSignState normSign = signState(normSquared);
        if (normSign == ExactSignState::Zero)
            return {GeometryQueryStatus::Degenerate, {}};
        if (normSign != ExactSignState::Positive)
            return {GeometryQueryStatus::Unresolved, {}};
        Expr signedDistanceNumerator = add(
            add(multiply(a, centerPoint->x), multiply(b, centerPoint->y)), c);
        Expr radiusSquared = divide(square(signedDistanceNumerator), normSquared);
        appendRadius(sqrt(radiusSquared));
        if (candidates.empty() && unresolved)
            return {GeometryQueryStatus::Unresolved, {}};
        return {GeometryQueryStatus::Success, std::move(candidates)};
    }

    const auto* circle = std::get_if<ExactCircle2D>(&support);
    if (!circle)
        return {GeometryQueryStatus::WrongKind, {}};

    Expr dx = subtract(centerPoint->x, circle->center.x);
    Expr dy = subtract(centerPoint->y, circle->center.y);
    Expr distanceSquared = add(square(dx), square(dy));
    Expr supportRadius = circle->positiveRadius
        ? *circle->positiveRadius
        : sqrt(circle->radiusSquared);
    const ExactSignState distanceSign = signState(distanceSquared);
    const ExactSignState supportRadiusSign = signState(supportRadius);
    if (supportRadiusSign != ExactSignState::Positive)
        return supportRadiusSign == ExactSignState::Unknown
            ? GeometryQueryResult{GeometryQueryStatus::Unresolved, {}}
            : GeometryQueryResult{GeometryQueryStatus::Degenerate, {}};
    if (distanceSign == ExactSignState::Zero)
        return {GeometryQueryStatus::Success, {}};
    if (distanceSign != ExactSignState::Positive)
        return {GeometryQueryStatus::Unresolved, {}};

    Expr distance = sqrt(distanceSquared);
    appendRadius(add(distance, supportRadius));
    appendRadius(subtract(distance, supportRadius));
    appendRadius(subtract(supportRadius, distance));
    if (candidates.empty() && unresolved)
        return {GeometryQueryStatus::Unresolved, {}};
    return {GeometryQueryStatus::Success, std::move(candidates)};
}


GeometryQueryResult GeometrySession::circlesFromThreeConstraints(
    const std::array<CircleThreeConstraint, 3>& constraints) const {
    evaluation::checkEvaluationCancellation();

    // 同じ幾何拘束集合はoperand順に関係なく同じ消去順へ入れる。
    // exact解自体が同じでもRREFのrow順で判別式のsquare class表現が
    // sqrt[18/25] / sqrt[2/9]のように変わると，公開Exprが順序依存になるためである。
    auto canonicalConstraints = constraints;
    // RadiusはMCEP/GUIからraw parse Exprのまま渡される。sqrt系は各bounded parserが
    // 直接扱えるが，Root[...]等の一般代数数はSimplifierを一度通してbuiltin identityと
    // canonical exact形を確定してから各exact backendへ渡す。これにより同じRoot値でも
    // 「既存Geometry内の値」と「Radius欄へ直接入力した値」で扱いが変わらない。
    for (auto& constraint : canonicalConstraints) {
        if (auto* radius = std::get_if<CircleRadiusConstraint>(&constraint))
            radius->radius = normalize(std::move(radius->radius));
    }
    const auto constraintOrderKey = [&](const CircleThreeConstraint& constraint) {
        std::string key = std::to_string(constraint.index());
        key.push_back(':');
        if (const auto* point = std::get_if<CirclePointConstraint>(&constraint))
            return key + std::to_string(point->point);
        if (const auto* tangent = std::get_if<CircleTangentConstraint>(&constraint))
            return key + std::to_string(tangent->object);
        if (const auto* transient = std::get_if<CircleTangentGeometryConstraint>(&constraint)) {
            const auto exprKey = [&](const Expr& value) {
                return simplification::expressionOrderKey(value);
            };
            if (const auto* point = std::get_if<ExactPoint2D>(&transient->support))
                return key + "P:" + exprKey(point->x) + ":" + exprKey(point->y);
            if (const auto* line = std::get_if<ExactLine2D>(&transient->support))
                return key + "L:" + exprKey(line->first.x) + ":" + exprKey(line->first.y)
                    + ":" + exprKey(line->second.x) + ":" + exprKey(line->second.y);
            if (const auto* circle = std::get_if<ExactCircle2D>(&transient->support))
                return key + "C:" + exprKey(circle->center.x) + ":" + exprKey(circle->center.y)
                    + ":" + exprKey(circle->radiusSquared);
            if (const auto* segment = std::get_if<ExactSegment2D>(&transient->support))
                return key + "S:" + exprKey(segment->start.x) + ":" + exprKey(segment->start.y)
                    + ":" + exprKey(segment->end.x) + ":" + exprKey(segment->end.y);
            return key;
        }
        const auto& radius = std::get<CircleRadiusConstraint>(constraint);
        return key + simplification::expressionOrderKey(radius.radius);
    };
    std::sort(canonicalConstraints.begin(), canonicalConstraints.end(),
        [&](const CircleThreeConstraint& lhs, const CircleThreeConstraint& rhs) {
            return constraintOrderKey(lhs) < constraintOrderKey(rhs);
        });

    // Primitive-only 3拘束はexact algebraic geometryとして完結させる。
    // Simplifierだけで根号式を十分に平坦化できない場合はAlgebraicNumberへ持ち上げ，
    // pivot/discriminantの判定をnumericへ逃がさない。
    // Rational/平方根で閉じる通常のCAD作図はquery全体で1つの小さいmultiquadratic fieldを共有する。
    // これが扱える式をAlgebraicNumberへ上げないことで，branchごとのroot isolationを避ける。
    // TTTがすべてRational lineなら，一般Expr simplificationへ入る前に小さい
    // multiquadratic fieldで直接解く。Formula tangentはx=0,1のcanonical lineへ
    // lowerされるため，mmPlotで最も頻出する三直線接円をここでms級へ落とせる。
    std::vector<ExactLine2D> rationalTangentLines;
    rationalTangentLines.reserve(3);
    bool allThreeAreLineTangents = true;
    for (std::size_t index = 0; index < canonicalConstraints.size(); ++index) {
        const ExactLine2D* line = nullptr;
        if (const auto* objectTangent = std::get_if<CircleTangentConstraint>(&canonicalConstraints[index])) {
            const GeometryObject* object = find(objectTangent->object);
            if (object && object->evaluation.status == GeometryEvaluationStatus::Defined
                && object->evaluation.value)
                line = std::get_if<ExactLine2D>(&*object->evaluation.value);
        }
        else if (const auto* geometryTangent =
                     std::get_if<CircleTangentGeometryConstraint>(&canonicalConstraints[index])) {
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
    for (const auto& constraint : canonicalConstraints) {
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

    // PPRは一般4変数消去へ入れる必要がない。半径rの円が2点P0,P1を通る条件は，
    // centerが「P0中心・半径r」と「P1中心・半径r」の2円の交点であることそのもの。
    // d^2=|P1-P0|^2 と Δ=4r^2-d^2 だけで 0/1/2 解をexact分類できる。
    // 多段作図でPoint座標がquadratic towerになっていても，同じtower上でこの判定と
    // 直接構成を行い，RREF / generic AlgebraicNumber / root isolationへ入れない。
    const auto fixedRadiusThroughTwoPoints = [&]() -> std::optional<GeometryQueryResult> {
        const CircleRadiusConstraint* radiusConstraint = nullptr;
        std::array<GeometryObjectId, 2> pointIds{};
        std::size_t pointCount = 0;
        for (const auto& constraint : canonicalConstraints) {
            if (const auto* point = std::get_if<CirclePointConstraint>(&constraint)) {
                if (pointCount >= pointIds.size())
                    return std::nullopt;
                pointIds[pointCount++] = point->point;
                continue;
            }
            if (const auto* radius = std::get_if<CircleRadiusConstraint>(&constraint)) {
                if (radiusConstraint)
                    return std::nullopt;
                radiusConstraint = radius;
                continue;
            }
            return std::nullopt;
        }
        if (pointCount != 2 || !radiusConstraint)
            return std::nullopt;

        SmallQuadraticTowerField field;
        const auto parse = [&](const Expr& value) {
            return parseSmallQuadraticTowerExpression(value, field, builtins_);
        };
        const auto addT = [&](SmallQuadraticTowerValue lhs,
                              const SmallQuadraticTowerValue& rhs) {
            return field.add(std::move(lhs), rhs);
        };
        const auto subT = [&](SmallQuadraticTowerValue lhs,
                              const SmallQuadraticTowerValue& rhs) {
            return field.subtract(std::move(lhs), rhs);
        };
        const auto mulT = [&](const SmallQuadraticTowerValue& lhs,
                              const SmallQuadraticTowerValue& rhs) {
            return field.multiply(lhs, rhs);
        };
        const auto divT = [&](const SmallQuadraticTowerValue& lhs,
                              const SmallQuadraticTowerValue& rhs) {
            return field.divide(lhs, rhs);
        };
        const auto scaleT = [&](const SmallQuadraticTowerValue& value, std::int64_t factor) {
            return field.multiply(value, field.rational(Rational{BigInt{factor}}));
        };
        const auto squareT = [&](const SmallQuadraticTowerValue& value) {
            return field.multiply(value, value);
        };

        struct TowerPoint final {
            SmallQuadraticTowerValue x;
            SmallQuadraticTowerValue y;
            const Expr* exactX = nullptr;
            const Expr* exactY = nullptr;
        };
        std::array<TowerPoint, 2> points;
        for (std::size_t index = 0; index < points.size(); ++index) {
            evaluation::checkEvaluationCancellation();
            const GeometryObject* object = find(pointIds[index]);
            if (!object)
                return GeometryQueryResult{GeometryQueryStatus::NotFound, {}};
            if (object->evaluation.status == GeometryEvaluationStatus::Degenerate)
                return GeometryQueryResult{GeometryQueryStatus::Degenerate, {}};
            if (object->evaluation.status != GeometryEvaluationStatus::Defined
                || !object->evaluation.value)
                return GeometryQueryResult{GeometryQueryStatus::Unresolved, {}};
            const auto* point = std::get_if<ExactPoint2D>(&*object->evaluation.value);
            if (!point)
                return GeometryQueryResult{GeometryQueryStatus::WrongKind, {}};
            const auto x = parse(point->x);
            const auto y = parse(point->y);
            if (!x || !y)
                return std::nullopt;
            points[index] = TowerPoint{*x, *y, &point->x, &point->y};
        }

        const auto radius = parse(radiusConstraint->radius);
        if (!radius)
            return std::nullopt;
        const ExactSignState radiusSign = field.sign(*radius);
        if (radiusSign == ExactSignState::Negative || radiusSign == ExactSignState::Zero)
            return GeometryQueryResult{GeometryQueryStatus::Degenerate, {}};
        if (radiusSign != ExactSignState::Positive)
            return std::nullopt;

        const auto dx = subT(points[1].x, points[0].x);
        const auto dy = subT(points[1].y, points[0].y);
        const auto distanceSquared = addT(squareT(dx), squareT(dy));
        // 同一点が2回指定された場合はPoint拘束が1本しかなく，固定半径の中心は円周上に
        // 連続無限個存在する。空集合ではなくDegenerate(infinite family)。
        if (field.isZero(distanceSquared))
            return GeometryQueryResult{GeometryQueryStatus::Degenerate, {}};

        const auto radiusSquared = squareT(*radius);
        const auto delta = subT(scaleT(radiusSquared, 4), distanceSquared);
        const ExactSignState deltaSign = field.sign(delta);
        if (deltaSign == ExactSignState::Negative)
            return GeometryQueryResult{GeometryQueryStatus::Success, {}};
        if (deltaSign == ExactSignState::Unknown)
            return std::nullopt;

        const auto two = field.rational(Rational{BigInt{2}});
        const auto midpointX = divT(addT(points[0].x, points[1].x), two);
        const auto midpointY = divT(addT(points[0].y, points[1].y), two);
        if (!midpointX || !midpointY)
            return std::nullopt;

        // PPRの公開Exprはtower係数を完全展開しない。作図公式を因数分解したまま返す方が
        // 式木が浅く，MCEP payloadと次回materializationの双方が小さい。field値は認証専用。
        const auto exprAdd = [&](Expr lhs, Expr rhs) {
            return Expr::call(builtins_.symbol(BuiltinId::Add),
                {std::move(lhs), std::move(rhs)});
        };
        const auto exprSub = [&](Expr lhs, Expr rhs) {
            return Expr::call(builtins_.symbol(BuiltinId::Subtract),
                {std::move(lhs), std::move(rhs)});
        };
        const auto exprMul = [&](Expr lhs, Expr rhs) {
            return Expr::call(builtins_.symbol(BuiltinId::Multiply),
                {std::move(lhs), std::move(rhs)});
        };
        const auto exprDiv = [&](Expr lhs, Expr rhs) {
            return Expr::call(builtins_.symbol(BuiltinId::Divide),
                {std::move(lhs), std::move(rhs)});
        };
        const auto exprSquare = [&](Expr value) {
            return Expr::call(builtins_.symbol(BuiltinId::Power),
                {std::move(value), integer(2)});
        };
        const auto exprSqrt = [&](Expr value) {
            return Expr::call(builtins_.symbol(BuiltinId::Sqrt), {std::move(value)});
        };
        const Expr dxExpr = exprSub(*points[1].exactX, *points[0].exactX);
        const Expr dyExpr = exprSub(*points[1].exactY, *points[0].exactY);
        const Expr distanceSquaredExpr = exprAdd(exprSquare(dxExpr), exprSquare(dyExpr));
        const Expr radiusSquaredExpr = field.expression(radiusSquared, builtins_);
        const Expr deltaExpr = exprSub(
            exprMul(integer(4), radiusSquaredExpr), distanceSquaredExpr);
        const Expr midpointXExpr = exprDiv(
            exprAdd(*points[0].exactX, *points[1].exactX), integer(2));
        const Expr midpointYExpr = exprDiv(
            exprAdd(*points[0].exactY, *points[1].exactY), integer(2));

        const auto makeCandidate = [&](const SmallQuadraticTowerValue&,
                                       const SmallQuadraticTowerValue&,
                                       Expr hExpr, Expr kExpr)
            -> std::optional<GeometryValue> {
            // PPRでは候補式そのものが2円交点の閉形式である。
            // midpointは垂直二等分線上，offset係数は
            //   sqrt(d^2(4r^2-d^2))/(2d^2)
            // なので，root^2=d^2(4r^2-d^2)から両点までの距離^2=r^2が恒等的に従う。
            // 深いtowerで候補ごとに同じ距離式を4回展開して再認証すると数百msを消費するため，
            // このoptimizerでは上のexact構成証明をcertificationとし，generic再代入は行わない。
            return GeometryValue{ExactCircle2D{
                {std::move(hExpr), std::move(kExpr)},
                radiusSquaredExpr,
                radiusConstraint->radius}};
        };

        if (deltaSign == ExactSignState::Zero) {
            const auto candidate = makeCandidate(
                *midpointX, *midpointY, midpointXExpr, midpointYExpr);
            if (!candidate)
                return std::nullopt;
            return GeometryQueryResult{
                GeometryQueryStatus::Success, std::vector<GeometryValue>{*candidate}};
        }

        // offset = sqrt(d^2 * (4r^2-d^2)) / (2d^2)。
        // sqrt(d^2)で正規化する形より根号生成が1回で済み，深いtowerでも安定する。
        const auto radicand = mulT(distanceSquared, delta);
        auto root = field.exactSquareRoot(radicand);
        if (!root) {
            // distanceSquared>0（異なる実点）かつdelta>0を上で証明済みなので，
            // radicand>0のsign再帰は不要。
            root = field.adjoinPositiveSquareRoot(radicand);
        }
        if (!root)
            return std::nullopt;
        const auto denominator = scaleT(distanceSquared, 2);
        const auto factor = divT(*root, denominator);
        if (!factor)
            return std::nullopt;

        const auto offsetX = mulT(dy, *factor);
        const auto offsetY = mulT(dx, *factor);
        const auto h0 = subT(*midpointX, offsetX);
        const auto k0 = addT(*midpointY, offsetY);
        const auto h1 = addT(*midpointX, offsetX);
        const auto k1 = subT(*midpointY, offsetY);
        const Expr radicandExpr = exprMul(distanceSquaredExpr, deltaExpr);
        const Expr factorExpr = exprDiv(
            exprSqrt(radicandExpr), exprMul(integer(2), distanceSquaredExpr));
        const Expr offsetXExpr = exprMul(dyExpr, factorExpr);
        const Expr offsetYExpr = exprMul(dxExpr, factorExpr);
        const auto candidate0 = makeCandidate(
            h0, k0,
            exprSub(midpointXExpr, offsetXExpr),
            exprAdd(midpointYExpr, offsetYExpr));
        const auto candidate1 = makeCandidate(
            h1, k1,
            exprAdd(midpointXExpr, offsetXExpr),
            exprSub(midpointYExpr, offsetYExpr));
        if (!candidate0 || !candidate1)
            return std::nullopt;
        std::vector<GeometryValue> result;
        result.reserve(2);
        result.push_back(*candidate0);
        // exact tangentでなければ必ず異なるが，square-root simplificationの将来変更に備えて
        // center一致をもう一度field上で確認しておく。
        if (!field.equal(h0, h1) || !field.equal(k0, k1))
            result.push_back(*candidate1);
        return GeometryQueryResult{GeometryQueryStatus::Success, std::move(result)};
    };
    if (const auto ppr = fixedRadiusThroughTwoPoints())
        return *ppr;

    // Rationalだけでなく，作図の連鎖で自然に生じる Q(sqrt(d1),...,sqrt(dn)) 上の
    // Point/Line/Circle/Radius も Expr <-> field の往復をせず直接解く。
    // 以前は1回のadd/sub/mulごとにExprへ戻してparseSmallRadicalExpressionをやり直しており，
    // materialize済みCircleを1個含むLLC/CCCだけで数分級まで膨らんでいた。
    // ここでは入力をquery開始時に一度だけ同じSmallRadicalFieldへlowerし，branch solve，
    // certification，dedupまでfield coordinateのまま完結させる。
    const auto boundedPrimitive = [&]() -> std::optional<GeometryQueryResult> {
        using Point = PrimitiveCirclePointIR<SmallRadicalValue>;
        using Line = PrimitiveCircleLineIR<SmallRadicalValue>;
        using Circle = PrimitiveCircleCircleIR<SmallRadicalValue>;
        using Radius = PrimitiveCircleRadiusIR<SmallRadicalValue>;
        using Constraint = PrimitiveCircleConstraintIR<SmallRadicalValue>;

        SmallRadicalField field;
        const auto zero = [&] { return field.rational(Rational{BigInt{0}}); };
        const auto one = [&] { return field.rational(Rational{BigInt{1}}); };
        const auto parse = [&](const Expr& value) {
            return parseSmallRadicalExpression(value, field, builtins_);
        };
        const auto positiveRoot = [&](const SmallRadicalValue& value)
            -> std::optional<SmallRadicalValue> {
            if (const auto rational = field.rationalValue(value))
                return field.squareRoot(*rational);
            return field.exactSquareRoot(value);
        };
        const auto parsePoint = [&](const ExactPoint2D& point) -> std::optional<Point> {
            const auto x = parse(point.x);
            const auto y = parse(point.y);
            if (!x || !y)
                return std::nullopt;
            return Point{*x, *y,
                field.add(field.multiply(*x, *x), field.multiply(*y, *y))};
        };
        const auto parseLine = [&](const ExactLine2D& line) -> std::optional<Line> {
            const auto x0 = parse(line.first.x);
            const auto y0 = parse(line.first.y);
            const auto x1 = parse(line.second.x);
            const auto y1 = parse(line.second.y);
            if (!x0 || !y0 || !x1 || !y1)
                return std::nullopt;
            auto a = field.subtract(*y0, *y1);
            auto b = field.subtract(*x1, *x0);
            if (field.isZero(a) && field.isZero(b))
                return std::nullopt;
            auto c = field.subtract(field.multiply(*x0, *y1), field.multiply(*x1, *y0));
            auto normSquared = field.add(field.multiply(a, a), field.multiply(b, b));
            auto norm = positiveRoot(normSquared);
            if (!norm || field.sign(*norm) != ExactSignState::Positive)
                return std::nullopt;
            return Line{std::move(a), std::move(b), std::move(c), *norm, std::move(normSquared)};
        };

        // positiveRadiusが保存されているCircleではr^2を巨大Exprから再parseしない。
        // ExactCircle2Dの契約上 positiveRadius^2 == radiusSquared はmaterialize時にcertify済みなので，
        // query内部ではrからr^2を再構成する方が高速かつ同じfield表現を保てる。
        const auto parseCircle = [&](const ExactCircle2D& circle, const GeometryObject* object)
            -> std::optional<Circle> {
            const auto x = parse(circle.center.x);
            const auto y = parse(circle.center.y);
            if (!x || !y)
                return std::nullopt;

            std::optional<SmallRadicalValue> radius;
            if (circle.positiveRadius)
                radius = parse(*circle.positiveRadius);
            if (!radius && object) {
                if (const auto* definition =
                        std::get_if<CircleCenterRadiusDefinition>(&object->definition))
                    radius = parse(definition->radius);
            }
            std::optional<SmallRadicalValue> r2;
            if (radius)
                r2 = field.multiply(*radius, *radius);
            else {
                r2 = parse(circle.radiusSquared);
                if (r2)
                    radius = positiveRoot(*r2);
            }
            if (!radius || !r2 || field.sign(*radius) != ExactSignState::Positive)
                return std::nullopt;
            return Circle{*x, *y, *radius, *r2,
                field.add(field.multiply(*x, *x), field.multiply(*y, *y))};
        };

        std::array<Constraint, 3> lowered;
        for (std::size_t index = 0; index < canonicalConstraints.size(); ++index) {
            evaluation::checkEvaluationCancellation();
            const auto& constraint = canonicalConstraints[index];
            if (const auto* pointConstraint = std::get_if<CirclePointConstraint>(&constraint)) {
                const GeometryObject* object = find(pointConstraint->point);
                if (!object)
                    return GeometryQueryResult{GeometryQueryStatus::NotFound, {}};
                if (object->evaluation.status == GeometryEvaluationStatus::Degenerate)
                    return GeometryQueryResult{GeometryQueryStatus::Degenerate, {}};
                if (object->evaluation.status != GeometryEvaluationStatus::Defined
                    || !object->evaluation.value)
                    return GeometryQueryResult{GeometryQueryStatus::Unresolved, {}};
                const auto* point = std::get_if<ExactPoint2D>(&*object->evaluation.value);
                if (!point)
                    return GeometryQueryResult{GeometryQueryStatus::WrongKind, {}};
                const auto value = parsePoint(*point);
                if (!value)
                    return std::nullopt;
                lowered[index] = *value;
                continue;
            }
            if (const auto* radiusConstraint = std::get_if<CircleRadiusConstraint>(&constraint)) {
                const auto radius = parse(radiusConstraint->radius);
                if (!radius)
                    return std::nullopt;
                const ExactSignState sign = field.sign(*radius);
                if (sign == ExactSignState::Negative || sign == ExactSignState::Zero)
                    return GeometryQueryResult{GeometryQueryStatus::Degenerate, {}};
                if (sign != ExactSignState::Positive)
                    return std::nullopt;
                lowered[index] = Radius{*radius};
                continue;
            }

            const GeometryValue* support = nullptr;
            const GeometryObject* supportObject = nullptr;
            if (const auto* tangent = std::get_if<CircleTangentConstraint>(&constraint)) {
                supportObject = find(tangent->object);
                if (!supportObject)
                    return GeometryQueryResult{GeometryQueryStatus::NotFound, {}};
                if (supportObject->evaluation.status == GeometryEvaluationStatus::Degenerate)
                    return GeometryQueryResult{GeometryQueryStatus::Degenerate, {}};
                if (supportObject->evaluation.status != GeometryEvaluationStatus::Defined
                    || !supportObject->evaluation.value)
                    return GeometryQueryResult{GeometryQueryStatus::Unresolved, {}};
                support = &*supportObject->evaluation.value;
            }
            else if (const auto* transient =
                         std::get_if<CircleTangentGeometryConstraint>(&constraint)) {
                support = &transient->support;
            }
            else {
                return GeometryQueryResult{GeometryQueryStatus::WrongKind, {}};
            }

            if (const auto* line = std::get_if<ExactLine2D>(support)) {
                const auto value = parseLine(*line);
                if (!value)
                    return std::nullopt;
                lowered[index] = *value;
                continue;
            }
            if (const auto* circle = std::get_if<ExactCircle2D>(support)) {
                const auto value = parseCircle(*circle, supportObject);
                if (!value)
                    return std::nullopt;
                lowered[index] = *value;
                continue;
            }
            return GeometryQueryResult{GeometryQueryStatus::WrongKind, {}};
        }

        // 固定半径を含むprimitive queryは，中心軌跡の交差条件だけで
        // 全branchが不可能とexactに証明できる場合，RREFへ入る前に空集合を返す。
        // GUIでradiusを変更するたびにqueryされるため，「明らかに作れない」ケースを
        // solver本体まで運ばない。平方距離だけを使いsqrtを新規生成しない。
        {
            std::vector<const Circle*> circles;
            std::vector<const Line*> lines;
            const Radius* fixed = nullptr;
            for (const auto& c : lowered) {
                if (const auto* circle = std::get_if<Circle>(&c)) circles.push_back(circle);
                else if (const auto* line = std::get_if<Line>(&c)) lines.push_back(line);
                else if (const auto* radius = std::get_if<Radius>(&c)) fixed = radius;
            }
            const auto scaleValue = [&](const SmallRadicalValue& v, int n) {
                return field.multiply(v, field.rational(Rational{BigInt{n}}));
            };
            if (fixed && circles.size() == 2) {
                const auto dx = field.subtract(circles[0]->x, circles[1]->x);
                const auto dy = field.subtract(circles[0]->y, circles[1]->y);
                const auto d2 = field.add(field.multiply(dx, dx), field.multiply(dy, dy));
                bool anyPossible = false;
                bool allProven = true;
                for (int s0 : {-1, 1}) for (int s1 : {-1, 1}) {
                    const auto a = field.add(fixed->radius, scaleValue(circles[0]->radius, s0));
                    const auto b = field.add(fixed->radius, scaleValue(circles[1]->radius, s1));
                    const auto a2 = field.multiply(a, a);
                    const auto b2 = field.multiply(b, b);
                    const auto cosineNumerator = field.subtract(d2, field.add(a2, b2));
                    const auto excess = field.subtract(
                        field.multiply(cosineNumerator, cosineNumerator),
                        scaleValue(field.multiply(a2, b2), 4));
                    const auto sign = field.sign(excess);
                    if (sign == ExactSignState::Unknown) allProven = false;
                    else if (sign != ExactSignState::Positive) anyPossible = true;
                }
                if (allProven && !anyPossible)
                    return GeometryQueryResult{GeometryQueryStatus::Success, {}};
            }
            if (fixed && circles.size() == 1 && lines.size() == 1) {
                bool anyPossible = false;
                bool allProven = true;
                for (int sl : {-1, 1}) for (int sc : {-1, 1}) {
                    auto numerator = field.add(
                        field.add(field.multiply(lines[0]->a, circles[0]->x),
                                  field.multiply(lines[0]->b, circles[0]->y)),
                        lines[0]->c);
                    numerator = field.subtract(
                        numerator,
                        field.multiply(scaleValue(fixed->radius, sl), lines[0]->norm));
                    const auto locus = field.add(
                        fixed->radius, scaleValue(circles[0]->radius, sc));
                    const auto excess = field.subtract(
                        field.multiply(numerator, numerator),
                        field.multiply(lines[0]->normSquared, field.multiply(locus, locus)));
                    const auto sign = field.sign(excess);
                    if (sign == ExactSignState::Unknown) allProven = false;
                    else if (sign != ExactSignState::Positive) anyPossible = true;
                }
                if (allProven && !anyPossible)
                    return GeometryQueryResult{GeometryQueryStatus::Success, {}};
            }
        }

        // 3拘束を (H,K,R,Q), Q=H^2+K^2-R^2 の3本の一次式へ統一する。
        // Point/Circleを一旦(h,k,r)の二次式へ戻す旧solverは，入力順序依存と
        // 「最後のsqrtがbase field外ならquery全体をfallback」の原因だった。
        using LinearRow4 = PrimitiveCircleLinearRow4<SmallRadicalValue>;
        const auto scale = [&](const SmallRadicalValue& value, std::int64_t factor) {
            return field.multiply(value, field.rational(Rational{BigInt{factor}}));
        };
        const auto makeRow = [&](const Constraint& constraint, int branch)
            -> std::optional<LinearRow4> {
            return primitiveCircleLinearRow(
                constraint, branch, zero(), one(), scale,
                [&](const SmallRadicalValue& value) { return field.negate(value); },
                [&](const SmallRadicalValue& lhs, const SmallRadicalValue& rhs) {
                    return field.subtract(lhs, rhs);
                });
        };

        // 最終quadraticのsqrt(D)だけを branch-local に拡大する。
        // Dがbase field内の平方ならbaseへ畳み，そうでなければ a+b*sqrt(D) として
        // solver内部だけで保持する。一般AlgebraicNumber/Exprへのmaterializeは候補確定後だけ。
        struct QuadraticCoordinate final {
            SmallRadicalValue a; // constant part
            SmallRadicalValue b; // sqrt(D) coefficient
        };
        struct Candidate final {
            QuadraticCoordinate h;
            QuadraticCoordinate k;
            QuadraticCoordinate radius;
            QuadraticCoordinate radiusSquared;
            SmallRadicalValue discriminant;
            bool extended = false;
        };

        const auto qBase = [&](const SmallRadicalValue& value) {
            return QuadraticCoordinate{value, zero()};
        };
        const auto qAdd = [&](QuadraticCoordinate lhs, const QuadraticCoordinate& rhs) {
            lhs.a = field.add(std::move(lhs.a), rhs.a);
            lhs.b = field.add(std::move(lhs.b), rhs.b);
            return lhs;
        };
        const auto qNegate = [&](QuadraticCoordinate value) {
            value.a = field.negate(std::move(value.a));
            value.b = field.negate(std::move(value.b));
            return value;
        };
        const auto qMultiply = [&](const QuadraticCoordinate& lhs,
                                   const QuadraticCoordinate& rhs,
                                   const SmallRadicalValue& discriminant) {
            const auto ac = field.multiply(lhs.a, rhs.a);
            const auto bdD = field.multiply(
                field.multiply(lhs.b, rhs.b), discriminant);
            return QuadraticCoordinate{
                field.add(ac, bdD),
                field.add(field.multiply(lhs.a, rhs.b), field.multiply(lhs.b, rhs.a))};
        };
        const auto qEqual = [&](const QuadraticCoordinate& lhs,
                                const QuadraticCoordinate& rhs) {
            return field.equal(lhs.a, rhs.a) && field.equal(lhs.b, rhs.b);
        };
        const auto qSign = [&](const QuadraticCoordinate& value,
                               const SmallRadicalValue& discriminant) {
            const ExactSignState aSign = field.sign(value.a);
            const ExactSignState bSign = field.sign(value.b);
            if (bSign == ExactSignState::Zero)
                return aSign;
            if (aSign == ExactSignState::Zero)
                return bSign; // sqrt(D)>0
            if (aSign == ExactSignState::Unknown || bSign == ExactSignState::Unknown)
                return ExactSignState::Unknown;
            if (aSign == bSign)
                return aSign;
            const auto aa = field.multiply(value.a, value.a);
            const auto bbD = field.multiply(
                field.multiply(value.b, value.b), discriminant);
            const ExactSignState magnitude = field.sign(field.subtract(aa, bbD));
            if (magnitude == ExactSignState::Zero)
                return ExactSignState::Zero;
            if (magnitude == ExactSignState::Unknown)
                return ExactSignState::Unknown;
            return magnitude == ExactSignState::Positive ? aSign : bSign;
        };
        const auto qExpression = [&](const QuadraticCoordinate& value,
                                     const SmallRadicalValue& discriminant,
                                     bool extended) {
            Expr aExpr = field.expression(value.a, builtins_);
            if (!extended || field.isZero(value.b))
                return aExpr;
            Expr rootExpr = Expr::call(
                builtins_.symbol(BuiltinId::Sqrt),
                {field.expression(discriminant, builtins_)});
            Expr bExpr = field.expression(value.b, builtins_);
            Expr radicalTerm = field.equal(value.b, one())
                ? std::move(rootExpr)
                : field.equal(value.b, field.negate(one()))
                    ? Expr::call(
                        builtins_.symbol(BuiltinId::Negate), {std::move(rootExpr)})
                    : Expr::call(
                        builtins_.symbol(BuiltinId::Multiply),
                        {std::move(bExpr), std::move(rootExpr)});
            if (field.isZero(value.a))
                return radicalTerm;
            return Expr::call(
                builtins_.symbol(BuiltinId::Add),
                {std::move(aExpr), std::move(radicalTerm)});
        };

        std::vector<Candidate> candidates;
        bool infiniteFamily = false;
        bool internalFailure = false;

        const auto appendCandidate = [&](QuadraticCoordinate h,
                                         QuadraticCoordinate k,
                                         QuadraticCoordinate radius,
                                         SmallRadicalValue discriminant,
                                         bool extended) {
            ExactSignState radiusSign = qSign(radius, discriminant);
            if (radiusSign == ExactSignState::Zero)
                return;
            if (radiusSign == ExactSignState::Negative)
                radius = qNegate(std::move(radius));
            else if (radiusSign != ExactSignState::Positive) {
                internalFailure = true;
                return;
            }
            Candidate candidate{
                std::move(h), std::move(k), std::move(radius), {},
                std::move(discriminant), extended};
            // 行の残差はbranch単位で検証済み。候補ごとに必要な追加条件は，
            // 接線対象そのものと一致するCircleを除外することだけ。
            for (const auto& constraint : lowered) {
                const auto* circle = std::get_if<Circle>(&constraint);
                if (circle && qEqual(candidate.h, qBase(circle->x))
                    && qEqual(candidate.k, qBase(circle->y))
                    && qEqual(candidate.radius, qBase(circle->radius)))
                    return;
            }
            candidate.radiusSquared = qMultiply(
                candidate.radius, candidate.radius, candidate.discriminant);
            // 正の半径とsupport半径を仮定すると，oriented branchは実解ごとに一意。
            // ただしdouble root等，同一branch内の重複だけはcheapに除く。
            for (const auto& existing : candidates) {
                if (existing.extended != candidate.extended
                    || !field.equal(existing.discriminant, candidate.discriminant))
                    continue;
                if (qEqual(existing.h, candidate.h)
                    && qEqual(existing.k, candidate.k)
                    && qEqual(existing.radiusSquared, candidate.radiusSquared))
                    return;
            }
            candidates.push_back(std::move(candidate));
        };

        enum class LinearFamilyStatus : std::uint8_t {
            OneParameter,
            Infinite,
            Inconsistent,
            Failure
        };
        struct LinearFamilySolution final {
            LinearFamilyStatus status = LinearFamilyStatus::Failure;
            std::array<SmallRadicalValue, 4> alpha{};
            std::array<SmallRadicalValue, 4> beta{};
        };

        // 3x4 linear systemをRREFし，rank=3なら X=beta+t*alpha を得る。
        // rank<3のconsistent branchはuniversal quadraticを加えても連続族なのでInfinite。
        const auto solveLinearFamily = [&](const std::array<LinearRow4, 3>& rows) {
            std::array<std::array<SmallRadicalValue, 5>, 3> matrix;
            for (std::size_t r = 0; r < 3; ++r) {
                for (std::size_t c = 0; c < 4; ++c)
                    matrix[r][c] = rows[r].coefficient[c];
                matrix[r][4] = rows[r].rhs;
            }

            std::array<int, 4> pivotRowForColumn{-1, -1, -1, -1};
            std::size_t pivotRow = 0;
            for (std::size_t column = 0; column < 4 && pivotRow < 3; ++column) {
                std::size_t pivot = pivotRow;
                while (pivot < 3 && field.isZero(matrix[pivot][column]))
                    ++pivot;
                if (pivot == 3)
                    continue;
                if (pivot != pivotRow)
                    std::swap(matrix[pivot], matrix[pivotRow]);
                const SmallRadicalValue divisor = matrix[pivotRow][column];
                for (std::size_t c = column; c < 5; ++c) {
                    const auto quotient = field.divide(matrix[pivotRow][c], divisor);
                    if (!quotient)
                        return LinearFamilySolution{LinearFamilyStatus::Failure};
                    matrix[pivotRow][c] = *quotient;
                }
                for (std::size_t row = 0; row < 3; ++row) {
                    if (row == pivotRow || field.isZero(matrix[row][column]))
                        continue;
                    const SmallRadicalValue factor = matrix[row][column];
                    for (std::size_t c = column; c < 5; ++c)
                        matrix[row][c] = field.subtract(
                            matrix[row][c], field.multiply(factor, matrix[pivotRow][c]));
                }
                pivotRowForColumn[column] = static_cast<int>(pivotRow);
                ++pivotRow;
            }

            for (std::size_t row = 0; row < 3; ++row) {
                bool coefficientNonzero = false;
                for (std::size_t column = 0; column < 4; ++column)
                    coefficientNonzero = coefficientNonzero || !field.isZero(matrix[row][column]);
                if (!coefficientNonzero && !field.isZero(matrix[row][4]))
                    return LinearFamilySolution{LinearFamilyStatus::Inconsistent};
            }
            if (pivotRow < 3)
                return LinearFamilySolution{LinearFamilyStatus::Infinite};

            std::size_t freeColumn = 4;
            for (std::size_t column = 0; column < 4; ++column) {
                if (pivotRowForColumn[column] < 0) {
                    freeColumn = column;
                    break;
                }
            }
            if (freeColumn == 4)
                return LinearFamilySolution{LinearFamilyStatus::Failure};

            LinearFamilySolution result;
            result.status = LinearFamilyStatus::OneParameter;
            result.alpha = {zero(), zero(), zero(), zero()};
            result.beta = {zero(), zero(), zero(), zero()};
            result.alpha[freeColumn] = one();
            for (std::size_t column = 0; column < 4; ++column) {
                const int row = pivotRowForColumn[column];
                if (row < 0)
                    continue;
                result.beta[column] = matrix[static_cast<std::size_t>(row)][4];
                result.alpha[column] = field.negate(
                    matrix[static_cast<std::size_t>(row)][freeColumn]);
            }
            return result;
        };

        const auto families = primitiveCircleBranchFamilies(lowered);
        for (const PrimitiveCircleBranchFamily& family : families) {
            evaluation::checkEvaluationCancellation();
            std::array<LinearRow4, 3> rows;
            bool valid = true;
            for (std::size_t index = 0; index < lowered.size(); ++index) {
                const auto row = makeRow(lowered[index], family.signs[index]);
                if (!row) {
                    valid = false;
                    break;
                }
                rows[index] = *row;
            }
            if (!valid)
                continue;

            const auto familySolution = solveLinearFamily(rows);
            if (familySolution.status == LinearFamilyStatus::Failure) {
                internalFailure = true;
                break;
            }
            if (familySolution.status == LinearFamilyStatus::Infinite) {
                infiniteFamily = true;
                break;
            }
            if (familySolution.status == LinearFamilyStatus::Inconsistent)
                continue;

            const auto& a = familySolution.alpha;
            const auto& b = familySolution.beta;
            // RREFの結果を元の3本の行へ一度だけ正確に代入して認証する。
            // 各行は X=b+t*a で全てのtに対し成立し，残る条件は
            // Q=H^2+K^2-R^2 の二次式のみ。その判別式から構成した根は
            // qa*t^2+qb*t+qc=0 を恒等的に満たす。候補ごとに距離式を
            // 拡大体で再展開する必要はない。
            const auto rowDot = [&](const LinearRow4& row,
                                    const std::array<SmallRadicalValue, 4>& values) {
                SmallRadicalValue sum = zero();
                for (std::size_t column = 0; column < 4; ++column) {
                    if (field.isZero(row.coefficient[column]) || field.isZero(values[column]))
                        continue;
                    sum = field.add(sum, field.multiply(row.coefficient[column], values[column]));
                }
                return sum;
            };
            bool certifiedRows = true;
            for (const LinearRow4& row : rows) {
                evaluation::checkEvaluationCancellation();
                if (!field.isZero(rowDot(row, a))
                    || !field.equal(rowDot(row, b), row.rhs)) {
                    certifiedRows = false;
                    break;
                }
            }
            if (!certifiedRows) {
                internalFailure = true;
                break;
            }
            // Q=H^2+K^2-R^2. X=beta+t*alpha を代入して高々二次を1回だけ解く。
            const auto qa = field.subtract(
                field.add(field.multiply(a[0], a[0]), field.multiply(a[1], a[1])),
                field.multiply(a[2], a[2]));
            const auto qb = field.subtract(
                scale(field.subtract(
                    field.add(field.multiply(a[0], b[0]), field.multiply(a[1], b[1])),
                    field.multiply(a[2], b[2])), 2),
                a[3]);
            const auto qc = field.subtract(
                field.subtract(
                    field.add(field.multiply(b[0], b[0]), field.multiply(b[1], b[1])),
                    field.multiply(b[2], b[2])),
                b[3]);

            const auto appendFromBaseT = [&](const SmallRadicalValue& t) {
                const SmallRadicalValue D = zero();
                appendCandidate(
                    qBase(field.add(field.multiply(a[0], t), b[0])),
                    qBase(field.add(field.multiply(a[1], t), b[1])),
                    qBase(field.add(field.multiply(a[2], t), b[2])),
                    D, false);
            };

            if (field.isZero(qa)) {
                if (field.isZero(qb)) {
                    if (field.isZero(qc))
                        infiniteFamily = true;
                    continue;
                }
                const auto root = field.divide(field.negate(qc), qb);
                if (!root) {
                    internalFailure = true;
                    break;
                }
                appendFromBaseT(*root);
                continue;
            }

            const auto discriminant = field.subtract(
                field.multiply(qb, qb), scale(field.multiply(qa, qc), 4));
            const ExactSignState discriminantSign = field.sign(discriminant);
            if (discriminantSign == ExactSignState::Negative)
                continue;
            if (discriminantSign == ExactSignState::Unknown) {
                internalFailure = true;
                break;
            }
            const auto denominator = scale(qa, 2);
            if (discriminantSign == ExactSignState::Zero) {
                const auto root = field.divide(field.negate(qb), denominator);
                if (!root) {
                    internalFailure = true;
                    break;
                }
                appendFromBaseT(*root);
                continue;
            }

            // Dがbase fieldの完全平方なら拡大を作らない。
            if (const auto rootD = positiveRoot(discriminant)) {
                const auto minusRoot = field.divide(
                    field.subtract(field.negate(qb), *rootD), denominator);
                const auto plusRoot = field.divide(
                    field.add(field.negate(qb), *rootD), denominator);
                if (!minusRoot || !plusRoot) {
                    internalFailure = true;
                    break;
                }
                appendFromBaseT(*minusRoot);
                appendFromBaseT(*plusRoot);
                continue;
            }

            // t = -qb/(2qa) +/- 1/(2qa)*sqrt(D) を branch-local extensionで保持する。
            const auto tA = field.divide(field.negate(qb), denominator);
            const auto tB = field.divide(one(), denominator);
            if (!tA || !tB) {
                internalFailure = true;
                break;
            }
            for (const int rootSign : {-1, 1}) {
                QuadraticCoordinate t{*tA, rootSign < 0 ? field.negate(*tB) : *tB};
                const auto coordinate = [&](std::size_t index) {
                    return qAdd(
                        qMultiply(qBase(a[index]), t, discriminant),
                        qBase(b[index]));
                };
                appendCandidate(
                    coordinate(0), coordinate(1), coordinate(2),
                    discriminant, true);
            }
        }

        if (infiniteFamily)
            return GeometryQueryResult{GeometryQueryStatus::Degenerate, {}};
        if (internalFailure)
            return std::nullopt;

        std::vector<GeometryValue> result;
        result.reserve(candidates.size());
        for (const auto& candidate : candidates) {
            result.emplace_back(ExactCircle2D{
                {qExpression(candidate.h, candidate.discriminant, candidate.extended),
                 qExpression(candidate.k, candidate.discriminant, candidate.extended)},
                qExpression(candidate.radiusSquared, candidate.discriminant, candidate.extended),
                qExpression(candidate.radius, candidate.discriminant, candidate.extended)});
        }
        return GeometryQueryResult{GeometryQueryStatus::Success, std::move(result)};
    };
    if (const auto bounded = boundedPrimitive())
        return *bounded;

    // Repeated exact constructions naturally form a small tower
    // K(sqrt(D0), sqrt(D1), ...), where K is the multiquadratic base field.
    // Solve primitive P/L/C/R queries directly in that tower.  This path is
    // deliberately bounded (five quadratic generators); outside that budget the
    // general AlgebraicNumber solver remains the fallback.
    const auto towerPrimitive = [&]() -> std::optional<GeometryQueryResult> {
        using T = SmallQuadraticTowerValue;
        using Point = PrimitiveCirclePointIR<T>;
        using Line = PrimitiveCircleLineIR<T>;
        using Circle = PrimitiveCircleCircleIR<T>;
        using Radius = PrimitiveCircleRadiusIR<T>;
        using Constraint = PrimitiveCircleConstraintIR<T>;
        using Row = PrimitiveCircleLinearRow4<T>;

        SmallQuadraticTowerField field;
        const auto zero = [&] { return field.rational(Rational{BigInt{0}}); };
        const auto one = [&] { return field.rational(Rational{BigInt{1}}); };
        const auto addT = [&](T lhs, const T& rhs) { return field.add(std::move(lhs), rhs); };
        const auto subT = [&](T lhs, const T& rhs) { return field.subtract(std::move(lhs), rhs); };
        const auto negT = [&](T value) { return field.negate(std::move(value)); };
        const auto mulT = [&](const T& lhs, const T& rhs) { return field.multiply(lhs, rhs); };
        const auto divT = [&](const T& lhs, const T& rhs) { return field.divide(lhs, rhs); };
        const auto scaleT = [&](const T& value, std::int64_t factor) {
            return field.multiply(value, field.rational(Rational{BigInt{factor}}));
        };
        const auto squareT = [&](const T& value) { return field.multiply(value, value); };
        const auto parseT = [&](const Expr& value) {
            return parseSmallQuadraticTowerExpression(value, field, builtins_);
        };
        const auto positiveSqrt = [&](const T& value) -> std::optional<T> {
            const ExactSignState sign = field.sign(value);
            if (sign != ExactSignState::Positive)
                return std::nullopt;
            if (auto root = field.exactSquareRoot(value))
                return root;
            return field.adjoinSquareRoot(value);
        };

        const auto parsePoint = [&](const ExactPoint2D& point) -> std::optional<Point> {
            const auto x = parseT(point.x);
            const auto y = parseT(point.y);
            if (!x || !y)
                return std::nullopt;
            return Point{*x, *y, addT(squareT(*x), squareT(*y))};
        };
        const auto parseLine = [&](const ExactLine2D& line) -> std::optional<Line> {
            const auto x0 = parseT(line.first.x);
            const auto y0 = parseT(line.first.y);
            const auto x1 = parseT(line.second.x);
            const auto y1 = parseT(line.second.y);
            if (!x0 || !y0 || !x1 || !y1)
                return std::nullopt;
            const T a = subT(*y0, *y1);
            const T b = subT(*x1, *x0);
            if (field.isZero(a) && field.isZero(b))
                return std::nullopt;
            const T c = subT(mulT(*x0, *y1), mulT(*x1, *y0));
            const T normSquared = addT(squareT(a), squareT(b));
            const auto norm = positiveSqrt(normSquared);
            if (!norm)
                return std::nullopt;
            return Line{a, b, c, *norm, normSquared};
        };
        const auto parseCircle = [&](const ExactCircle2D& circle,
                                     const GeometryObject* object) -> std::optional<Circle> {
            const auto x = parseT(circle.center.x);
            const auto y = parseT(circle.center.y);
            if (!x || !y)
                return std::nullopt;
            std::optional<T> radius;
            if (circle.positiveRadius)
                radius = parseT(*circle.positiveRadius);
            if (!radius && object) {
                if (const auto* definition =
                        std::get_if<CircleCenterRadiusDefinition>(&object->definition))
                    radius = parseT(definition->radius);
            }
            std::optional<T> r2;
            if (radius)
                r2 = squareT(*radius);
            else {
                r2 = parseT(circle.radiusSquared);
                if (r2 && field.sign(*r2) == ExactSignState::Positive)
                    radius = positiveSqrt(*r2);
            }
            if (!radius || !r2 || field.sign(*radius) != ExactSignState::Positive)
                return std::nullopt;
            return Circle{
                *x, *y, *radius, *r2, addT(squareT(*x), squareT(*y))};
        };

        std::array<Constraint, 3> lowered;
        bool hasTowerGenerator = false;
        for (std::size_t index = 0; index < canonicalConstraints.size(); ++index) {
            evaluation::checkEvaluationCancellation();
            const auto& constraint = canonicalConstraints[index];
            if (const auto* pointConstraint = std::get_if<CirclePointConstraint>(&constraint)) {
                const GeometryObject* object = find(pointConstraint->point);
                if (!object)
                    return GeometryQueryResult{GeometryQueryStatus::NotFound, {}};
                if (object->evaluation.status == GeometryEvaluationStatus::Degenerate)
                    return GeometryQueryResult{GeometryQueryStatus::Degenerate, {}};
                if (object->evaluation.status != GeometryEvaluationStatus::Defined
                    || !object->evaluation.value)
                    return GeometryQueryResult{GeometryQueryStatus::Unresolved, {}};
                const auto* point = std::get_if<ExactPoint2D>(&*object->evaluation.value);
                if (!point)
                    return GeometryQueryResult{GeometryQueryStatus::WrongKind, {}};
                const auto value = parsePoint(*point);
                if (!value)
                    return std::nullopt;
                lowered[index] = *value;
            }
            else if (const auto* radiusConstraint =
                         std::get_if<CircleRadiusConstraint>(&constraint)) {
                const auto radius = parseT(radiusConstraint->radius);
                if (!radius)
                    return std::nullopt;
                const ExactSignState sign = field.sign(*radius);
                if (sign == ExactSignState::Negative || sign == ExactSignState::Zero)
                    return GeometryQueryResult{GeometryQueryStatus::Degenerate, {}};
                if (sign != ExactSignState::Positive)
                    return std::nullopt;
                lowered[index] = Radius{*radius};
            }
            else {
                const GeometryValue* support = nullptr;
                const GeometryObject* supportObject = nullptr;
                if (const auto* tangent = std::get_if<CircleTangentConstraint>(&constraint)) {
                    supportObject = find(tangent->object);
                    if (!supportObject)
                        return GeometryQueryResult{GeometryQueryStatus::NotFound, {}};
                    if (supportObject->evaluation.status == GeometryEvaluationStatus::Degenerate)
                        return GeometryQueryResult{GeometryQueryStatus::Degenerate, {}};
                    if (supportObject->evaluation.status != GeometryEvaluationStatus::Defined
                        || !supportObject->evaluation.value)
                        return GeometryQueryResult{GeometryQueryStatus::Unresolved, {}};
                    support = &*supportObject->evaluation.value;
                }
                else if (const auto* transient =
                             std::get_if<CircleTangentGeometryConstraint>(&constraint)) {
                    support = &transient->support;
                }
                else {
                    return GeometryQueryResult{GeometryQueryStatus::WrongKind, {}};
                }
                if (const auto* line = std::get_if<ExactLine2D>(support)) {
                    const auto value = parseLine(*line);
                    if (!value)
                        return std::nullopt;
                    lowered[index] = *value;
                }
                else if (const auto* circle = std::get_if<ExactCircle2D>(support)) {
                    const auto value = parseCircle(*circle, supportObject);
                    if (!value)
                        return std::nullopt;
                    lowered[index] = *value;
                }
                else {
                    return GeometryQueryResult{GeometryQueryStatus::WrongKind, {}};
                }
            }
            hasTowerGenerator = hasTowerGenerator || field.level() != 0;
        }
        if (!hasTowerGenerator)
            return std::nullopt; // the SmallRadical path is the cheaper authority.

        const auto makeRow = [&](const Constraint& constraint, int branch) -> std::optional<Row> {
            return primitiveCircleLinearRow(
                constraint, branch, zero(), one(),
                [&](const T& value, int factor) { return scaleT(value, factor); },
                [&](const T& value) { return negT(value); },
                [&](const T& lhs, const T& rhs) { return subT(lhs, rhs); });
        };

        struct LinearFamily final {
            enum class Status { OneParameter, Inconsistent, Infinite, Failure } status =
                Status::Failure;
            std::array<T, 4> alpha;
            std::array<T, 4> beta;
        };
        const auto solveLinear = [&](const std::array<Row, 3>& rows) -> LinearFamily {
            std::array<std::array<T, 5>, 3> matrix;
            for (std::size_t row = 0; row < 3; ++row) {
                for (std::size_t column = 0; column < 4; ++column)
                    matrix[row][column] = rows[row].coefficient[column];
                matrix[row][4] = rows[row].rhs;
            }
            std::array<int, 4> pivotRowForColumn{-1, -1, -1, -1};
            std::size_t pivotRow = 0;
            for (std::size_t column = 0; column < 4 && pivotRow < 3; ++column) {
                std::size_t pivot = pivotRow;
                while (pivot < 3 && field.isZero(matrix[pivot][column]))
                    ++pivot;
                if (pivot == 3)
                    continue;
                if (pivot != pivotRow)
                    std::swap(matrix[pivot], matrix[pivotRow]);
                const T divisor = matrix[pivotRow][column];
                for (std::size_t current = column; current < 5; ++current) {
                    const auto quotient = divT(matrix[pivotRow][current], divisor);
                    if (!quotient) {
                        LinearFamily result;
                        result.status = LinearFamily::Status::Failure;
                        return result;
                    }
                    matrix[pivotRow][current] = *quotient;
                }
                for (std::size_t row = 0; row < 3; ++row) {
                    if (row == pivotRow || field.isZero(matrix[row][column]))
                        continue;
                    const T factor = matrix[row][column];
                    for (std::size_t current = column; current < 5; ++current)
                        matrix[row][current] = subT(
                            matrix[row][current],
                            mulT(factor, matrix[pivotRow][current]));
                }
                pivotRowForColumn[column] = static_cast<int>(pivotRow);
                ++pivotRow;
            }
            for (std::size_t row = 0; row < 3; ++row) {
                bool allZero = true;
                for (std::size_t column = 0; column < 4; ++column)
                    allZero = allZero && field.isZero(matrix[row][column]);
                if (allZero && !field.isZero(matrix[row][4])) {
                    LinearFamily result;
                    result.status = LinearFamily::Status::Inconsistent;
                    return result;
                }
            }
            if (pivotRow < 3) {
                LinearFamily result;
                result.status = LinearFamily::Status::Infinite;
                return result;
            }

            int freeColumn = -1;
            for (std::size_t column = 0; column < 4; ++column)
                if (pivotRowForColumn[column] < 0) {
                    freeColumn = static_cast<int>(column);
                    break;
                }
            if (freeColumn < 0) {
                LinearFamily result;
                result.status = LinearFamily::Status::Failure;
                return result;
            }
            LinearFamily result;
            result.status = LinearFamily::Status::OneParameter;
            for (auto& value : result.alpha) value = zero();
            for (auto& value : result.beta) value = zero();
            result.alpha[static_cast<std::size_t>(freeColumn)] = one();
            for (std::size_t column = 0; column < 4; ++column) {
                const int row = pivotRowForColumn[column];
                if (row < 0)
                    continue;
                result.beta[column] = matrix[static_cast<std::size_t>(row)][4];
                result.alpha[column] = negT(
                    matrix[static_cast<std::size_t>(row)]
                          [static_cast<std::size_t>(freeColumn)]);
            }
            return result;
        };

        struct Candidate final { T h; T k; T r; T r2; };
        std::vector<Candidate> candidates;
        bool infinite = false;
        bool failed = false;

        const auto certify = [&](const Candidate& candidate) {
            if (field.sign(candidate.r) != ExactSignState::Positive)
                return false;
            for (const auto& constraint : lowered) {
                evaluation::checkEvaluationCancellation();
                if (const auto* point = std::get_if<Point>(&constraint)) {
                    const T dx = subT(candidate.h, point->x);
                    const T dy = subT(candidate.k, point->y);
                    if (!field.equal(addT(squareT(dx), squareT(dy)), candidate.r2))
                        return false;
                }
                else if (const auto* line = std::get_if<Line>(&constraint)) {
                    T numerator = addT(
                        addT(mulT(line->a, candidate.h), mulT(line->b, candidate.k)),
                        line->c);
                    if (!field.equal(
                            squareT(numerator),
                            mulT(candidate.r2, line->normSquared)))
                        return false;
                }
                else if (const auto* fixed = std::get_if<Radius>(&constraint)) {
                    if (!field.equal(candidate.r, fixed->radius))
                        return false;
                }
                else {
                    const auto& circle = std::get<Circle>(constraint);
                    if (field.equal(candidate.h, circle.x)
                        && field.equal(candidate.k, circle.y)
                        && field.equal(candidate.r, circle.radius))
                        return false;
                    const T dx = subT(candidate.h, circle.x);
                    const T dy = subT(candidate.k, circle.y);
                    const T distance2 = addT(squareT(dx), squareT(dy));
                    const T sum = addT(candidate.r, circle.radius);
                    const T difference = subT(candidate.r, circle.radius);
                    if (!field.equal(distance2, squareT(sum))
                        && !field.equal(distance2, squareT(difference)))
                        return false;
                }
            }
            return true;
        };

        const auto append = [&](T h, T k, T r) {
            ExactSignState sign = field.sign(r);
            if (sign == ExactSignState::Zero)
                return;
            if (sign == ExactSignState::Negative)
                r = negT(std::move(r));
            else if (sign != ExactSignState::Positive) {
                failed = true;
                return;
            }
            Candidate candidate{
                std::move(h), std::move(k), std::move(r), {}};
            candidate.r2 = squareT(candidate.r);
            if (!certify(candidate))
                return;
            for (const auto& existing : candidates)
                if (field.equal(existing.h, candidate.h)
                    && field.equal(existing.k, candidate.k)
                    && field.equal(existing.r, candidate.r))
                    return;
            candidates.push_back(std::move(candidate));
        };

        for (const auto& family : primitiveCircleBranchFamilies(lowered)) {
            evaluation::checkEvaluationCancellation();
            std::array<Row, 3> rows;
            bool valid = true;
            for (std::size_t i = 0; i < 3; ++i) {
                const auto row = makeRow(lowered[i], family.signs[i]);
                if (!row) {
                    valid = false;
                    break;
                }
                rows[i] = *row;
            }
            if (!valid)
                continue;
            const auto linear = solveLinear(rows);
            if (linear.status == LinearFamily::Status::Failure) {
                failed = true;
                break;
            }
            if (linear.status == LinearFamily::Status::Infinite) {
                infinite = true;
                break;
            }
            if (linear.status == LinearFamily::Status::Inconsistent)
                continue;

            T qa = subT(
                addT(squareT(linear.alpha[0]), squareT(linear.alpha[1])),
                squareT(linear.alpha[2]));
            T qb = subT(
                scaleT(
                    subT(
                        addT(
                            mulT(linear.alpha[0], linear.beta[0]),
                            mulT(linear.alpha[1], linear.beta[1])),
                        mulT(linear.alpha[2], linear.beta[2])),
                    2),
                linear.alpha[3]);
            T qc = subT(
                subT(
                    addT(squareT(linear.beta[0]), squareT(linear.beta[1])),
                    squareT(linear.beta[2])),
                linear.beta[3]);

            const auto appendRoot = [&](const T& t) {
                const auto coordinate = [&](std::size_t index) {
                    return addT(mulT(linear.alpha[index], t), linear.beta[index]);
                };
                append(coordinate(0), coordinate(1), coordinate(2));
            };
            if (field.isZero(qa)) {
                if (field.isZero(qb)) {
                    if (field.isZero(qc))
                        infinite = true;
                    continue;
                }
                const auto root = divT(negT(qc), qb);
                if (!root) {
                    failed = true;
                    break;
                }
                appendRoot(*root);
                continue;
            }

            const T discriminant = subT(
                squareT(qb), scaleT(mulT(qa, qc), 4));
            const ExactSignState discriminantSign = field.sign(discriminant);
            if (discriminantSign == ExactSignState::Negative)
                continue;
            if (discriminantSign == ExactSignState::Unknown) {
                failed = true;
                break;
            }
            const T denominator = scaleT(qa, 2);
            if (discriminantSign == ExactSignState::Zero) {
                const auto root = divT(negT(qb), denominator);
                if (!root) {
                    failed = true;
                    break;
                }
                appendRoot(*root);
                continue;
            }
            auto rootDiscriminant = field.exactSquareRoot(discriminant);
            if (!rootDiscriminant)
                rootDiscriminant = field.adjoinSquareRoot(discriminant);
            if (!rootDiscriminant) {
                failed = true;
                break;
            }
            for (int sign : {-1, 1}) {
                const T signedRoot = sign < 0
                    ? negT(*rootDiscriminant) : *rootDiscriminant;
                const auto root = divT(
                    addT(negT(qb), signedRoot), denominator);
                if (!root) {
                    failed = true;
                    break;
                }
                appendRoot(*root);
            }
            if (failed)
                break;
        }

        if (infinite)
            return GeometryQueryResult{GeometryQueryStatus::Degenerate, {}};
        if (failed)
            return std::nullopt;
        std::vector<GeometryValue> result;
        result.reserve(candidates.size());
        for (const auto& candidate : candidates)
            result.emplace_back(ExactCircle2D{
                {field.expression(candidate.h, builtins_),
                 field.expression(candidate.k, builtins_)},
                field.expression(candidate.r2, builtins_),
                field.expression(candidate.r, builtins_)});
        return GeometryQueryResult{GeometryQueryStatus::Success, std::move(result)};
    };
    if (const auto tower = towerPrimitive())
        return *tower;

    // Repeated constructed circles are handled by SmallQuadraticTowerField above.
    // The former one-level SmallQuadraticExtension solver duplicated the same semantics and
    // caused an extra parse/solve pass whenever the tower path declined an input.

    // bounded/towerで表せない一般実代数数（Root等）だけを query-wide
    // AlgebraicNumber backendへ送る。primitive作図を旧Expr/reference-quadratic solverへ
    // 戻す経路は廃止し，すべて同じ(H,K,R,Q) IRとcertificationを通す。
    if (const auto algebraic = circlesFromThreeAlgebraicPrimitives(
            *this, canonicalConstraints, builtins_, mathematics_))
        return *algebraic;
    return {GeometryQueryStatus::Unresolved, {}};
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

        // Persistent CAD circles created from Three Constraints usually have a radius in a
        // small multiquadratic field.  Keep validation and r^2 materialization inside that
        // field; re-running the general Simplifier/AlgebraicNumber stack here made a single
        // AddCircleCenterRadius mutation take tens of seconds.
        SmallRadicalField field;
        if (const auto boundedRadius = parseSmallRadicalExpression(
                definition->radius, field, builtins_)) {
            const ExactSignState radiusSign = field.sign(*boundedRadius);
            if (radiusSign == ExactSignState::Negative || radiusSign == ExactSignState::Zero)
                return {GeometryEvaluationStatus::Degenerate, std::nullopt};
            if (radiusSign != ExactSignState::Positive)
                return {GeometryEvaluationStatus::Unresolved, std::nullopt};
            const auto radiusSquared = field.multiply(*boundedRadius, *boundedRadius);
            return {
                GeometryEvaluationStatus::Defined,
                GeometryValue{ExactCircle2D{
                    *center, field.expression(radiusSquared, builtins_), definition->radius}}};
        }

        SmallRadicalField extensionField;
        if (const auto extensionRadius = parseSmallQuadraticExtensionExpression(
                definition->radius, extensionField, builtins_)) {
            const ExactSignState radiusSign = smallQuadraticExtensionSign(
                *extensionRadius, extensionField);
            if (radiusSign == ExactSignState::Negative || radiusSign == ExactSignState::Zero)
                return {GeometryEvaluationStatus::Degenerate, std::nullopt};
            if (radiusSign != ExactSignState::Positive)
                return {GeometryEvaluationStatus::Unresolved, std::nullopt};
            const auto radiusSquared = squareSmallQuadraticExtension(
                *extensionRadius, extensionField);
            return {
                GeometryEvaluationStatus::Defined,
                GeometryValue{ExactCircle2D{
                    *center,
                    smallQuadraticExtensionExpression(radiusSquared, extensionField, builtins_),
                    definition->radius}}};
        }

        SmallQuadraticTowerField towerField;
        if (const auto towerRadius = parseSmallQuadraticTowerExpression(
                definition->radius, towerField, builtins_)) {
            const ExactSignState radiusSign = towerField.sign(*towerRadius);
            if (radiusSign == ExactSignState::Negative || radiusSign == ExactSignState::Zero)
                return {GeometryEvaluationStatus::Degenerate, std::nullopt};
            if (radiusSign != ExactSignState::Positive)
                return {GeometryEvaluationStatus::Unresolved, std::nullopt};
            const auto radiusSquared = towerField.multiply(*towerRadius, *towerRadius);
            return {
                GeometryEvaluationStatus::Defined,
                GeometryValue{ExactCircle2D{
                    *center,
                    towerField.expression(radiusSquared, builtins_),
                    definition->radius}}};
        }

        const ExactSignState radiusSign = exactSignState(
            definition->radius, builtins_, mathematics_);
        if (radiusSign == ExactSignState::Negative || radiusSign == ExactSignState::Zero)
            return {GeometryEvaluationStatus::Degenerate, std::nullopt};
        if (radiusSign != ExactSignState::Positive)
            return {GeometryEvaluationStatus::Unresolved, std::nullopt};
        return {
            GeometryEvaluationStatus::Defined,
            GeometryValue{ExactCircle2D{*center, square(definition->radius), definition->radius}}};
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
