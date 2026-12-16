#pragma once

#include "evaluation/builtin_registry.hpp"
#include "expression/expr.hpp"
#include "expression/symbol.hpp"
#include "mathematics/angle.hpp"
#include "mathematics/assumption_set.hpp"
#include "mathematics/math_registry.hpp"
#include <optional>

namespace mmcal::symbolic {

enum class LimitDirection {
    TwoSided,
    Left,
    Right
};

// 一様分割の有界な実Riemann和を有限積分へ接続する。
[[nodiscard]] std::optional<expression::Expr> tryRiemannSumLimit(
    const expression::Expr& expression,const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,const expression::Symbol& infinitySymbol);

// 実軸上の記号極限。証明できない場合は limit[...] を保持する。
// Infinity は言語上のsentinel Symbolなので、MathRegistryの数学定数とは分離して受け取る。
// At step boundaries and principal cuts the ordinary derivative formula may
// describe only one side. Return the checked common slope if this applies.
[[nodiscard]] std::optional<expression::Expr> derivativeAtElementaryBoundary(
    const expression::Expr& source, const expression::Symbol& variable,
    const expression::Expr& point, const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics, const mathematics::AngleSemantics& angles);

[[nodiscard]] expression::Expr limitExpression(
    const expression::Expr& expression,
    const expression::Symbol& variable,
    const expression::Expr& point,
    LimitDirection direction,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const expression::Symbol& infinitySymbol,
    const mathematics::AssumptionSet& assumptions = {},
    const expression::Symbol* complexInfinitySymbol = nullptr,
    const expression::Symbol* indeterminateSymbol = nullptr);

} // namespace mmcal::symbolic
