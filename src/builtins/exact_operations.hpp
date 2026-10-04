// 組込み函数向けexact演算補助
#pragma once

#include "approximation/expression_interval.hpp"
#include "evaluation/builtin_registry.hpp"
#include "expression/expr.hpp"
#include "mathematics/angle.hpp"
#include "mathematics/math_registry.hpp"
#include "simplification/simplification_context.hpp"
#include "simplification/simplifier.hpp"

#include <utility>
#include <vector>

namespace mmcal::builtins::exact {

[[nodiscard]] inline expression::Expr simplify(
    expression::Expr expression,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    return simplification::Simplifier{}.simplify(
        expression,
        simplification::SimplificationContext{registry, mathematics, angles});
}

[[nodiscard]] inline expression::Expr call(
    evaluation::BuiltinId id,
    std::vector<expression::Expr> arguments,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    const bool arithmetic = id == evaluation::BuiltinId::Add
        || id == evaluation::BuiltinId::Subtract
        || id == evaluation::BuiltinId::Multiply
        || id == evaluation::BuiltinId::Divide
        || id == evaluation::BuiltinId::Negate;
    // 配列成分等の中間計算では有限precisionを再量子化しない。
    // 同じ表示値の相殺でInformationEnclosureを失うことも避け，
    // 完成したscalar式を通常Evaluatorの区間演算へ渡して最後に丸める。
    if (arithmetic && approximation::inferredApproximationContext(arguments)) {
        if (id == evaluation::BuiltinId::Add || id == evaluation::BuiltinId::Multiply) {
            std::vector<expression::Expr> flattened;
            for (const auto& argument : arguments) {
                if (registry.isCallTo(argument, id)) {
                    const auto& nested = argument.asCall().arguments;
                    flattened.insert(flattened.end(), nested.begin(), nested.end());
                }
                else flattened.push_back(argument);
            }
            arguments = std::move(flattened);
        }
        return expression::Expr::call(registry.symbol(id), std::move(arguments));
    }
    return simplify(expression::Expr::call(registry.symbol(id), std::move(arguments)),
        registry, mathematics, angles);
}

[[nodiscard]] inline expression::Expr add(
    std::vector<expression::Expr> arguments,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    return call(evaluation::BuiltinId::Add, std::move(arguments), registry, mathematics, angles);
}

[[nodiscard]] inline expression::Expr multiply(
    std::vector<expression::Expr> arguments,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    return call(evaluation::BuiltinId::Multiply, std::move(arguments), registry, mathematics, angles);
}

[[nodiscard]] inline expression::Expr subtract(
    expression::Expr lhs,
    expression::Expr rhs,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    return call(evaluation::BuiltinId::Subtract, {std::move(lhs), std::move(rhs)},
        registry, mathematics, angles);
}

[[nodiscard]] inline expression::Expr divide(
    expression::Expr lhs,
    expression::Expr rhs,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    return call(evaluation::BuiltinId::Divide, {std::move(lhs), std::move(rhs)},
        registry, mathematics, angles);
}

[[nodiscard]] inline expression::Expr negate(
    expression::Expr value,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    return call(evaluation::BuiltinId::Negate, {std::move(value)},
        registry, mathematics, angles);
}

[[nodiscard]] inline expression::Expr sqrt(
    expression::Expr value,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    return call(evaluation::BuiltinId::Sqrt, {std::move(value)},
        registry, mathematics, angles);
}

} // namespace mmcal::builtins::exact
