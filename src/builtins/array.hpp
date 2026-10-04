#pragma once

#include "expression/expr.hpp"

#include <span>

namespace mmcal::evaluation { class BuiltinRegistry; }

namespace mmcal::builtins {

[[nodiscard]] expression::Expr evaluateDimensions(
    std::span<const expression::Expr> arguments);
[[nodiscard]] expression::Expr evaluateArrayRank(
    std::span<const expression::Expr> arguments);
[[nodiscard]] expression::Expr evaluateLength(
    std::span<const expression::Expr> arguments);
[[nodiscard]] expression::Expr evaluateArrayGet(
    std::span<const expression::Expr> arguments,
    const evaluation::BuiltinRegistry& builtins);
// 無条件で孤立した有限の解の枝だけを扱い，未対応の付加情報があれば出力を未評価で保つ。
[[nodiscard]] expression::Expr evaluateSolutionValues(
    std::span<const expression::Expr> arguments,
    const evaluation::BuiltinRegistry& builtins);
[[nodiscard]] expression::Expr evaluateReshape(
    std::span<const expression::Expr> arguments);

} // namespace mmcal::builtins
