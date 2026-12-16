#pragma once

#include "evaluation/builtin_registry.hpp"
#include "expression/expr.hpp"
#include "mathematics/angle.hpp"
#include "mathematics/assumption_set.hpp"
#include "mathematics/math_registry.hpp"

#include <cstdint>
#include <optional>

namespace mmcal::symbolic {

enum class CurveDerivativeKind { Implicit, Inverse, Parametric };

struct CurveDerivativeResult final {
    expression::Expr expression;
    mathematics::AssumptionSet conditions;
};

// 陰函数の全微分，像f(x)での局所逆函数微分，媒介曲線のdy/dxを共通Dへ接続する。
// 特異点を除く条件は式とは別に保持し，評価器がcasesとして返す。
[[nodiscard]] std::optional<CurveDerivativeResult> differentiateCurveExpression(
    const expression::Expr& expression,
    const expression::Symbol& dependent,
    const expression::Symbol& variable,
    std::uint64_t order,
    CurveDerivativeKind kind,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const mathematics::AssumptionSet& assumptions = {});

// 微分変数に関する孤立点や閉境界の仮定を，近傍の性質と取り違えない。
// 実数性と開領域の条件，変数に依存しない係数条件を微分器へ渡す。
[[nodiscard]] mathematics::AssumptionSet differentiationAssumptions(
    const mathematics::AssumptionSet& assumptions,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics);

// principal branch と現在の角度意味論を保った記号微分。
// 安全な微分則を持たない非正則函数は D[...] のまま保持する。
[[nodiscard]] expression::Expr differentiateExpression(
    const expression::Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const mathematics::AssumptionSet& assumptions = {});

// D[..., {x,n}]の各段で生じる入れ子の加減算を，exactな有理係数の
// 線形結合としてだけ平坦化する。一般expandは行わず，積やbranch構造は保つ。
[[nodiscard]] expression::Expr canonicalizeDerivativeOutput(
    const expression::Expr& expression,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles);

// 高階微分を閉形式で構成できる既知の函数族用の高速経路。二次指数函数，指数・三角多項式，LambertW，
// 変数を直接引数とするPolylogを扱い，該当しなければnulloptを返す。
[[nodiscard]] std::optional<expression::Expr> differentiateKnownRepeatedExpression(
    const expression::Expr& expression,
    const expression::Symbol& variable,
    std::uint64_t order,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles);

} // namespace mmcal::symbolic
