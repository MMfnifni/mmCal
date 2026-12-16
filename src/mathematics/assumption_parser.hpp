#pragma once

#include "assumption_set.hpp"
#include "evaluation/builtin_registry.hpp"
#include "expression/expr.hpp"
#include "math_registry.hpp"

namespace mmcal::mathematics {

// 微分指定と衝突しない，明示的な仮定式の構造を判定する。
// 矛盾や数体系の妥当性はparseAssumptionsで検査する。
[[nodiscard]] bool isAssumptionExpression(
    const expression::Expr& expression,
    const evaluation::BuiltinRegistry& builtins);

// ユーザーが与えた比較式・domain所属を内部Predicateへ変換する。
// Simplifyと将来のRefine/Assumingで同じ解釈を共有するため、Evaluatorへ埋め込まない。
[[nodiscard]] AssumptionSet parseAssumptions(
    const expression::Expr& expression,
    const evaluation::BuiltinRegistry& builtins,
    const MathRegistry& mathematics);

} // namespace mmcal::mathematics
