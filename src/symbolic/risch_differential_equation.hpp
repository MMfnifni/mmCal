#pragma once

#include "symbolic/risch_differential_reduction.hpp"

#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

namespace mmcal::symbolic::risch {

struct RationalRdeSolution final {
    // Dy + coefficient*y = rightHandSide のQ(x)解。
    RationalFunction solution;
    RationalPolynomial weakNormalizer;
    RationalPolynomial normalDenominator;
    std::size_t polynomialDegreeBound = 0;
    std::size_t linearRank = 0;
    std::size_t steps = 0;
    bool exactVerified = false;
};

// 基礎微分体(Q(x),D=d/dx)の一階Risch微分方程式をexactに解く。
// 解なしを返すのは，weak normalization後のnormal-denominator条件が破れるか，
// 証明済み次数境界の有限線形系がinconsistentである場合だけである。
[[nodiscard]] RischStageResult<RationalRdeSolution>
solveRationalDifferentialEquation(
    const RationalFunction& coefficient,
    const RationalFunction& rightHandSide,
    const RischOptions& options = {});

[[nodiscard]] bool verifyRationalDifferentialEquation(
    const RationalFunction& coefficient,
    const RationalFunction& rightHandSide,
    const RationalRdeSolution& solution);

struct LimitedRationalIntegral final {
    // 分解の恒等式：input=D(rationalPart)+constantMultiple*differentialCoefficient。
    RationalFunction rationalPart;
    numeric::Rational constantMultiple;
    bool exactVerified = false;
};

// Primitive extensionのleading coefficientに必要なlimited integration。
[[nodiscard]] RischStageResult<LimitedRationalIntegral>
limitedIntegrateRationalFunction(
    const RationalFunction& input,
    const RationalFunction& differentialCoefficient,
    const RischOptions& options = {});

struct PrimitivePolynomialReduction final {
    // 分解の恒等式：input=D(polynomialPart)+lowerFieldRemainder。
    DifferentialPolynomial polynomialPart;
    RationalFunction lowerFieldRemainder;
    std::size_t steps = 0;
    bool exactVerified = false;
};

[[nodiscard]] RischStageResult<PrimitivePolynomialReduction>
reducePrimitivePolynomial(
    const DifferentialPolynomial& input,
    const RationalFunction& differentialCoefficient,
    const RischOptions& options = {});

struct DifferentialRationalFunction final {
    DifferentialPolynomial numerator;
    DifferentialPolynomial denominator;
};

struct PrimitiveLogarithmicTerm final {
    numeric::Rational coefficient;
    DifferentialPolynomial argument;
};

struct PrimitiveRationalReduction {
    // 分解の恒等式：input=D(polynomialPart+sum rationalPart)+sum
    // coefficient*D(argument)/argument+lowerFieldRemainder+sum residualPart。
    DifferentialPolynomial polynomialPart;
    std::vector<DifferentialRationalFunction> rationalPart;
    std::vector<PrimitiveLogarithmicTerm> logarithmicPart;
    RationalFunction lowerFieldRemainder;
    std::vector<DifferentialRationalFunction> residualPart;
    std::size_t steps = 0;
    bool exactVerified = false;
};

// Primitive extension K(t)，Dt=differentialCoefficientにおけるK(t)の
// 因数分解を使わないHermite簡約。通常の多項式の平方因子分解と
// differential normalityを分離し，証明できないspecial residueは残差に保つ。
[[nodiscard]] RischStageResult<PrimitiveRationalReduction>
reducePrimitiveRationalFunction(
    const DifferentialRationalFunction& input,
    const RationalFunction& differentialCoefficient,
    const RischOptions& options = {});

[[nodiscard]] bool verifyPrimitiveRationalReduction(
    const DifferentialRationalFunction& input,
    const RationalFunction& differentialCoefficient,
    const PrimitiveRationalReduction& reduction,
    const RischOptions& options = {});

struct ExponentialLaurentTerm final {
    std::int64_t exponent = 0;
    RationalFunction coefficient;
};

struct ExponentialLaurentReduction final {
    // 分解の恒等式：input=D(sum coefficient*t^exponent)+lowerFieldRemainder。
    std::vector<ExponentialLaurentTerm> laurentPart;
    RationalFunction lowerFieldRemainder;
    std::size_t steps = 0;
    bool exactVerified = false;
};

// Dt/t=differentialCoefficientであるexponential extensionのLaurent partを，
// 各次数の基礎体RDEへ分解してexactに還元する。
[[nodiscard]] RischStageResult<ExponentialLaurentReduction>
reduceExponentialLaurentPolynomial(
    const std::vector<ExponentialLaurentTerm>& input,
    const RationalFunction& differentialCoefficient,
    const RischOptions& options = {});

[[nodiscard]] bool verifyExponentialLaurentReduction(
    const std::vector<ExponentialLaurentTerm>& input,
    const RationalFunction& differentialCoefficient,
    const ExponentialLaurentReduction& reduction);

struct ExponentialConstantFieldIntegral final {
    // Q(u)のintegrandと，u=argument(t,x)。D(argument)*integrand(argument)
    // を元の微分体でexact検証した後だけ，既存のQ(u)積分器へ渡す。
    RationalFunction integrand;
    DifferentialPolynomial argument;
};

struct ExponentialRationalReduction final : PrimitiveRationalReduction {
    // input = D(sum laurentPart + sum rationalPart)
    //       + sum coefficient*D(argument)/argument + lowerFieldRemainder
    //       + sum D(argument)*integrand(argument) + sum residualPart。
    // constantFieldIntegralsはQ(u)上の積分へ厳密に変数変換した残差であり，
    // primitiveそのものではない。materialization時にも積分の完了を確認する。
    std::vector<ExponentialLaurentTerm> laurentPart;
    std::vector<ExponentialConstantFieldIntegral> constantFieldIntegrals;
};

// K=Q(x)，Dt/t=differentialCoefficient。一般のK(t)分母についてnormal
// Hermite reductionを行い，tのpoleはLaurent RDE，定数log residueとQ(t)
// へ変換できるresidueはそれぞれ証明付きで分離する。未証明のresidueは保持する。
[[nodiscard]] RischStageResult<ExponentialRationalReduction>
reduceExponentialRationalFunction(
    const DifferentialRationalFunction& input,
    const RationalFunction& differentialCoefficient,
    const RischOptions& options = {});

[[nodiscard]] bool verifyExponentialRationalReduction(
    const DifferentialRationalFunction& input,
    const RationalFunction& differentialCoefficient,
    const ExponentialRationalReduction& reduction,
    const RischOptions& options = {});

// Q(x,t1,...,tn)のexact sparse表現。Diは下位体に属する係数から
// 構成する。monomialの条件を証明できないtowerの探索失敗は
// UnsupportedExtensionで保持し，NoRationalSolutionとは判定しない。
struct TowerRationalFunction final {
    MultivariateRationalPolynomial numerator;
    MultivariateRationalPolynomial denominator;
};

struct TowerRdeSolution final {
    TowerRationalFunction solution;
    std::size_t rank = 0;
    bool exactVerified = false;
    // 上位変数のnormal poleに対する局所付値から得た分母境界。
    std::optional<TowerRationalFunction> normalDenominator;
    // upperDegreeBoundはweakNormalizer*normalDenominator*specialDenominator*y
    // の上位多項式次数である。heuristic経路の未証明欄は空である。
    std::optional<std::size_t> upperDegreeBound;
    std::optional<TowerRationalFunction> weakNormalizer = {};
    std::optional<TowerRationalFunction> specialDenominator = {};
};

struct TowerLogarithmicTerm final {
    numeric::Rational coefficient;
    TowerRationalFunction argument;
};
struct TowerHermiteReduction final {
    // 分解の恒等式：input=D(rationalPart)+sum c*D(argument)/argument+remainder。
    TowerRationalFunction rationalPart;
    TowerRationalFunction remainder;
    std::vector<TowerLogarithmicTerm> logarithmicPart;
    std::size_t normalPowerSteps = 0;
    bool exactVerified = false;
};
struct TowerNormalDenominatorBound final {
    TowerRationalFunction denominator;
    std::optional<std::size_t> upperDegreeBound;
    bool exactVerified = false;
};

struct TowerRdeBounds final {
    // z = weakNormalizer*y，q = denominator*z。qの多項式RDEの境界。
    TowerRationalFunction weakNormalizer;
    TowerRationalFunction denominator;
    TowerRationalFunction derivativeCoefficient;
    TowerRationalFunction valueCoefficient;
    TowerRationalFunction rightHandSide;
    std::optional<std::size_t> upperDegreeBound;
    bool certifiedMonomials = false;
    bool exactVerified = false;
    TowerRationalFunction normalDenominator = {};
    TowerRationalFunction specialDenominator = {};
};

class RationalTowerField final {
public:
    explicit RationalTowerField(std::vector<expression::Symbol> variables,
                                RischOptions options = {});
    [[nodiscard]] TowerRationalFunction constant(const numeric::Rational& value) const;
    [[nodiscard]] TowerRationalFunction variable(std::size_t index) const;
    void setDerivative(std::size_t index, TowerRationalFunction value);
    void rememberDenominator(const MultivariateRationalPolynomial& value);
    [[nodiscard]] TowerRationalFunction normalize(TowerRationalFunction value);
    [[nodiscard]] TowerRationalFunction add(const TowerRationalFunction& lhs,
                                           const TowerRationalFunction& rhs);
    [[nodiscard]] TowerRationalFunction subtract(const TowerRationalFunction& lhs,
                                                const TowerRationalFunction& rhs);
    [[nodiscard]] TowerRationalFunction multiply(const TowerRationalFunction& lhs,
                                                const TowerRationalFunction& rhs);
    [[nodiscard]] TowerRationalFunction divide(const TowerRationalFunction& lhs,
                                              const TowerRationalFunction& rhs);
    [[nodiscard]] TowerRationalFunction power(TowerRationalFunction value, std::int64_t exponent);
    [[nodiscard]] TowerRationalFunction derivative(const TowerRationalFunction& value);
    [[nodiscard]] bool equivalent(const TowerRationalFunction& lhs,
                                  const TowerRationalFunction& rhs);
    // Dy + coefficient*y = rhs。activeVariablesは下位係数体の変数数。
    // 証明済み境界の完全な還元だけがNoRationalSolutionを返す。
    // 有限候補が閉じない場合はUnsupportedExtensionで保持する。
    [[nodiscard]] RischStageResult<TowerRdeSolution> solve(
        const TowerRationalFunction& coefficient, const TowerRationalFunction& rhs,
        std::size_t activeVariables);
    [[nodiscard]] RischStageResult<TowerHermiteReduction> hermiteReduce(
        const TowerRationalFunction& input, std::size_t activeVariables);
    [[nodiscard]] bool verifyHermiteReduction(
        const TowerRationalFunction& input, const TowerHermiteReduction& result);
    // coefficientが上位変数の多項式であり，rhsの有限poleがすべてnormal
    // である範囲。下位体の分母・special poleの完全境界とは区別する。
    [[nodiscard]] RischStageResult<TowerNormalDenominatorBound> boundNormalDenominator(
        const TowerRationalFunction& coefficient, const TowerRationalFunction& rhs,
        std::size_t activeVariables);
    // 正整数留数のweak normalization，normal分母，証明できる指数の
    // special分母と次数境界。未完の共鳴境界はUnsupportedExtensionで保持する。
    [[nodiscard]] RischStageResult<TowerRdeBounds> boundRde(
        const TowerRationalFunction& coefficient, const TowerRationalFunction& rhs,
        std::size_t activeVariables);
    // 構文認識だけでは判定しない。primitiveの非可積分性，base上の
    // exponentialの対数微分との独立性を検証できた場合だけtrueとなる。
    [[nodiscard]] bool hasCertifiedMonomials(std::size_t activeVariables);
    // square-free normal poleの代数的留数を根の動きも含めて微分する。
    // 非零なら初等積分に必要なconstant-residue条件を満たさない。
    [[nodiscard]] RischStageResult<bool> hasNonConstantResidue(
        const TowerRationalFunction& reducedInput,std::size_t activeVariables);
    [[nodiscard]] RischStageResult<std::vector<numeric::Rational>> solveConstantSpan(
        std::span<const TowerRationalFunction> columns, const TowerRationalFunction& rhs);
    [[nodiscard]] RischFailure failure() const noexcept;
    [[nodiscard]] std::span<const expression::Symbol> variables() const noexcept;
private:
    using Polynomial = MultivariateRationalPolynomial;
    [[nodiscard]] bool check(const Polynomial& value);
    [[nodiscard]] Polynomial product(const Polynomial& lhs, const Polynomial& rhs);
    [[nodiscard]] std::optional<Polynomial> quotient(const Polynomial& lhs, const Polynomial& rhs);
    [[nodiscard]] Polynomial partial(const Polynomial& value, std::size_t index) const;
    [[nodiscard]] RischStageResult<std::optional<std::int64_t>> exponentialResonance(
        const TowerRationalFunction& target, const TowerRationalFunction& beta,
        std::size_t activeVariables);
    [[nodiscard]] bool excludesLogarithmicDerivative(
        const TowerRationalFunction& value, std::size_t activeVariables);
    std::vector<expression::Symbol> variables_;
    std::vector<TowerRationalFunction> derivatives_;
    std::vector<Polynomial> denominatorFactors_;
    RischOptions options_;
    RischFailure failure_ = RischFailure::None;
    std::size_t operations_ = 0;
    bool normalizingLowerCoefficients_ = false;
    std::vector<std::int8_t> monomialCertificates_;
};

// y^2=P(x)。与えられたyの枝を維持し，平方根の再選択を行わない。
struct QuadraticDifferentialElement final {
    RationalFunction rationalPart;
    RationalFunction radicalPart;
};
struct QuadraticLogarithmicTerm final {
    numeric::Rational coefficient;
    QuadraticDifferentialElement argument;
};
struct QuadraticIntegralReduction final {
    RationalFunction radicalPrimitive;
    RationalFunction rationalRemainder;
    std::vector<QuadraticLogarithmicTerm> logarithmicPart;
    bool exactVerified = false;
};
class QuadraticDifferentialField final {
public:
    explicit QuadraticDifferentialField(RationalPolynomial radicand, RischOptions options = {});
    [[nodiscard]] bool valid() const noexcept;
    [[nodiscard]] QuadraticDifferentialElement add(const QuadraticDifferentialElement& lhs,
                                                  const QuadraticDifferentialElement& rhs) const;
    [[nodiscard]] QuadraticDifferentialElement multiply(const QuadraticDifferentialElement& lhs,
                                                       const QuadraticDifferentialElement& rhs) const;
    [[nodiscard]] std::optional<QuadraticDifferentialElement> inverse(
        const QuadraticDifferentialElement& value) const;
    [[nodiscard]] QuadraticDifferentialElement derivative(const QuadraticDifferentialElement& value) const;
    [[nodiscard]] bool equivalent(const QuadraticDifferentialElement& lhs,
                                 const QuadraticDifferentialElement& rhs) const;
    void rememberLogarithmicArgument(const QuadraticDifferentialElement& value);
    [[nodiscard]] RischStageResult<QuadraticIntegralReduction> integrate(
        const QuadraticDifferentialElement& value) const;
    [[nodiscard]] bool verify(const QuadraticDifferentialElement& input,
                              const QuadraticIntegralReduction& reduction) const;
private:
    RationalPolynomial radicand_;
    RationalFunction logarithmicDerivative_;
    RischOptions options_;
    bool valid_ = false;
    std::vector<QuadraticDifferentialElement> logarithmicArguments_;
};

// Q(x)[y]/p(x,y)。一般関係式の商代数であり，可約性を証明しない場合は
// 体と断定しない。逆元はextended Euclidと積の証明が成功する元に限る。
struct AlgebraicDifferentialElement final {
    std::vector<RationalFunction> coefficients;
};
class AlgebraicDifferentialField final {
public:
    explicit AlgebraicDifferentialField(std::vector<RationalFunction> relation,
                                       RischOptions options = {});
    [[nodiscard]] bool valid() const noexcept;
    [[nodiscard]] std::size_t degree() const noexcept;
    [[nodiscard]] RischFailure failure() const noexcept;
    [[nodiscard]] AlgebraicDifferentialElement constant(const RationalFunction& value) const;
    [[nodiscard]] AlgebraicDifferentialElement generator() const;
    [[nodiscard]] AlgebraicDifferentialElement normalize(AlgebraicDifferentialElement value) const;
    [[nodiscard]] AlgebraicDifferentialElement add(const AlgebraicDifferentialElement& lhs,
                                                 const AlgebraicDifferentialElement& rhs) const;
    [[nodiscard]] AlgebraicDifferentialElement multiply(const AlgebraicDifferentialElement& lhs,
                                                      const AlgebraicDifferentialElement& rhs) const;
    [[nodiscard]] std::optional<AlgebraicDifferentialElement> inverse(
        const AlgebraicDifferentialElement& value) const;
    [[nodiscard]] AlgebraicDifferentialElement derivative(const AlgebraicDifferentialElement& value) const;
    [[nodiscard]] bool equivalent(const AlgebraicDifferentialElement& lhs,
                                 const AlgebraicDifferentialElement& rhs) const;
    // 有限有理候補の連立系。返値は商代数の微分恒等式で検証する。
    [[nodiscard]] RischStageResult<AlgebraicDifferentialElement> solve(
        const AlgebraicDifferentialElement& coefficient,
        const AlgebraicDifferentialElement& rhs) const;
private:
    [[nodiscard]] bool check(const AlgebraicDifferentialElement& value) const;
    std::vector<RationalFunction> relation_;
    AlgebraicDifferentialElement generatorDerivative_;
    RischOptions options_;
    bool valid_ = false;
    mutable RischFailure failure_ = RischFailure::None;
    mutable std::size_t operations_ = 0;
};

} // namespace mmcal::symbolic::risch
