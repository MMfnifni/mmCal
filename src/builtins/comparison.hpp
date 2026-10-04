#pragma once

#include "expression/expr.hpp"
#include "evaluation/builtin_registry.hpp"
#include "mathematics/math_registry.hpp"
#include "mathematics/angle.hpp"

#include <span>
#include <optional>

namespace mmcal::builtins {

[[nodiscard]] expression::Expr evaluateComparison(
    const expression::Symbol& head,
    std::span<const expression::Expr> arguments,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics);
// 厳密な代数数の比較と保証された情報区間は，この証明処理を共有する。不明は明示的に返し，
// 検証済みの候補値だけで大小関係を確定しない。
[[nodiscard]] std::optional<bool> proveNumericComparison(
    evaluation::BuiltinId id,
    const expression::Expr& lhs,
    const expression::Expr& rhs,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles);
[[nodiscard]] expression::Expr evaluateLogicalAnd(
    std::span<const expression::Expr> arguments,
    const evaluation::BuiltinRegistry& registry);
[[nodiscard]] expression::Expr evaluateElement(
    std::span<const expression::Expr> arguments,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics);

} // namespace mmcal::builtins
