#pragma once

#include "evaluation/builtin_registry.hpp"
#include "expression/expr.hpp"
#include "mathematics/angle.hpp"
#include "mathematics/math_registry.hpp"

#include <span>

namespace mmcal::builtins {

// diff[expr, x, at] / diff[expr, x, at, digits]
// 記号微分Dの結果をcertified evaluatorで点評価する数値微分。
[[nodiscard]] expression::Expr evaluateNumericDerivative(
    std::span<const expression::Expr> arguments,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles);

// nintegrate[expr, {x, a, b}] / nintegrate[expr, {x, a, b}, digits]
// certifiableな有限実区間をt∈[-1,1]へ写像し，局所interval bound付き16次中心Taylor積分
// （未対応時は9点closed Newton-Cotes）をadaptive subdivisionしてcertified enclosureを返す。
[[nodiscard]] expression::Expr evaluateNumericIntegral(
    std::span<const expression::Expr> arguments,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles);

} // namespace mmcal::builtins
