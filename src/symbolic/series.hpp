#pragma once

#include "expression/expr.hpp"
#include "evaluation/builtin_registry.hpp"
#include "mathematics/assumption_set.hpp"
#include "mathematics/math_registry.hpp"
#include "mathematics/angle.hpp"

#include <cstdint>
#include <optional>
#include <span>
#include <vector>

namespace mmcal::symbolic {

// SeriesDataは公開ExprKindを増やさず，内部builtin head seriesData[...]で保持する。
// exponentDenominatorはPuiseux級数の指数格子1/qを表す。
// minimumExponent/orderNumeratorはその格子上の整数numeratorとして保持する。
// logarithmicCoefficients[k]はlog(x-center)^(k+1)に掛かる同一指数格子の係数列である。
// center==Infinityでは局所変数を1/xとし，指数格子・log層も(1/x)^(n/q)，log[1/x]^kとして解釈する。
struct SeriesData final {
    expression::Symbol variable;
    expression::Expr center;
    std::vector<expression::Expr> coefficients;
    std::int64_t minimumExponent = 0;
    std::int64_t orderNumerator = 1;
    std::uint32_t exponentDenominator = 1;
    std::vector<std::vector<expression::Expr>> logarithmicCoefficients;
};

[[nodiscard]] std::optional<SeriesData> parseSeriesData(
    const expression::Expr& expression,
    const evaluation::BuiltinRegistry& builtins);

[[nodiscard]] expression::Expr makeSeriesData(
    SeriesData data,
    const evaluation::BuiltinRegistry& builtins);

// SeriesDataは打切ったTaylor・Laurent・Puiseux級数の演算を扱う。四則と整数冪に加え，
// exp/log/sin/cos/sinh/cosh，主値平方根と厳密な有理数冪，
// erf/Si/Ei/Ciの局所展開をTPSAの係数漸化式と原始函数の合成で扱う。logと非整数冪は，
// 主値の分岐で展開中心の正則性を証明できる場合だけ展開する。
// 三角函数はセッションの角度モードと明示的なRad/Deg/Gradを同じ意味で扱う。
[[nodiscard]] std::optional<expression::Expr> seriesExpression(
    const expression::Expr& expression,
    const expression::Symbol& variable,
    const expression::Expr& center,
    std::size_t order,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const mathematics::AssumptionSet& assumptions = {});

// seriesCoefficient[expr,{x,a,n}]相当。既存SeriesData backendを使い，
// finite centerにおける(x-a)^nのlog^0係数だけを返す。
// 現在の打切り・branch proofで係数を構成できない場合はnullopt。
[[nodiscard]] std::optional<expression::Expr> seriesCoefficientExpression(
    const expression::Expr& expression,
    const expression::Symbol& variable,
    const expression::Expr& center,
    std::int64_t exponent,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const mathematics::AssumptionSet& assumptions = {});

// residue[expr,{x,a}]相当。pure Laurent seriesでisolated meromorphic local formを
// 証明できる場合だけ(x-a)^-1係数を返す。Puiseux/logarithmic branch pointは拒否する。
[[nodiscard]] std::optional<expression::Expr> residueExpression(
    const expression::Expr& expression,
    const expression::Symbol& variable,
    const expression::Expr& center,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const mathematics::AssumptionSet& assumptions = {});

// Taylor級数専用の密なベクトル。零始まりの添字kに局所変数t^kの係数を置く。
// Laurent・Puiseux・非零の対数層では，指数を消さずnulloptを返す。
[[nodiscard]] std::optional<expression::Expr> seriesCoefficients(const SeriesData& series);
// 全保持層を，{局所指数，対数の冪，係数}の疎な行として返す。
[[nodiscard]] expression::Expr seriesTerms(const SeriesData& series);

[[nodiscard]] expression::Expr normalSeriesExpression(
    const SeriesData& series,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles);

[[nodiscard]] expression::Expr toNormalExpression(
    const expression::Expr& expression,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles);

[[nodiscard]] std::optional<expression::Expr> differentiateSeriesExpression(
    const SeriesData& series,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles);

[[nodiscard]] std::optional<expression::Expr> integrateSeriesExpression(
    const SeriesData& series,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles);

} // namespace mmcal::symbolic
