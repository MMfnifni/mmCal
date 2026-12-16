// 配列shape・index検査の共通補助
#pragma once

#include "error/error_message.hpp"
#include "expression/array_utils.hpp"
#include "expression/expr.hpp"
#include "evaluation/evaluation_budget.hpp"
#include "numeric/big_int.hpp"
#include "numeric/number.hpp"
#include "mathematics/relation_builtin.hpp"

#include <charconv>
#include <cstddef>
#include <optional>
#include <span>
#include <vector>
#include <string>
#include <string_view>
#include <system_error>
#include <utility>

namespace mmcal::builtins::detail {

[[noreturn]] inline void arrayTypeError(std::string message) {
    error::throwCalcError(error::CalcErrorType::Type, std::move(message));
}

// 観測用の函数は一つのベクトルまたはスカラーの列を受け取る。
// 算術用のsum/prodはDenseLeavesを明示的に選び，矩形配列の全成分集計を維持する。
enum class ReductionShape { ObservationVector, DenseLeaves };

inline void requireObservationCount(std::size_t count, std::size_t minimum, std::string_view name) {
    if (count < minimum)
        error::throwCalcError(error::CalcErrorType::Domain, std::string{name} + " requires at least "
            + std::to_string(minimum) + (minimum == 1 ? " observation" : " observations")
            + " (received " + std::to_string(count) + ")");
}

inline void requireArithmeticData(std::span<const expression::Expr> arguments, std::string_view name,
    const evaluation::BuiltinRegistry& registry) {
    const auto reject = [&](const expression::Expr& item, std::size_t argument,
                            const expression::ArrayExpr* array, std::size_t flat) {
        const auto* head = item.isCall() ? registry.find(item.asCall().head) : nullptr;
        const bool boolean = item.isBoolean() || (head && (mathematics::relationKindForBuiltin(head->id)
            || head->id == evaluation::BuiltinId::LogicalAnd || head->id == evaluation::BuiltinId::Element));
        if (!item.isString() && !boolean && !item.isSolutionSet()) return;
        std::string location = "argument " + std::to_string(argument + 1);
        if (array) {
            std::string index;
            for (std::size_t axis = array->rank(); axis-- > 0;) {
                index = std::to_string(flat % array->shape[axis]) + (index.empty() ? "" : ",") + index;
                flat /= array->shape[axis];
            }
            location += ", zero-based index {" + index + "}";
        }
        arrayTypeError(std::string{name} + " requires arithmetic values (" + location + " is "
            + (item.isString() ? "a string" : boolean ? "a Boolean" : "a solution set") + ")");
    };
    for (std::size_t i = 0; i < arguments.size(); ++i) {
        if (!arguments[i].isArray()) {
            reject(arguments[i], i, nullptr, 0);
            continue;
        }
        const auto& array = arguments[i].asArray();
        if (array.hasExactNumberStorage()) continue;
        for (std::size_t j = 0; j < array.size(); ++j)
            reject(array.element(j), i, &array, j);
    }
}

[[nodiscard]] inline std::vector<expression::Expr> reductionItems(
    std::span<const expression::Expr> arguments, std::string_view name,
    std::size_t minimumCount = 1,
    ReductionShape shape = ReductionShape::ObservationVector) {
    if (arguments.size() == 1 && arguments.front().isArray()) {
        const auto& array = arguments.front().asArray();
        if (shape == ReductionShape::ObservationVector && array.rank() != 1)
            arrayTypeError(std::string{name}
                + " requires a rank-1 observation vector; row means use map[mean,A,1], column means use "
                  "map[mean,transpose[A],1]. To pool a matrix A, use reshape[A,{prod[dimensions[A]]}]");
        requireObservationCount(array.size(), minimumCount, name);
        evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::DenseArrayElement, array.size());
        return array.materialize();
    }
    for (const auto& argument : arguments)
        if (argument.isArray() || argument.isList())
            arrayTypeError(std::string{name} + " accepts one rectangular array or scalar observations, without mixed braces");
    requireObservationCount(arguments.size(), minimumCount, name);
    evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::DenseArrayElement, arguments.size());
    return {arguments.begin(), arguments.end()};
}

[[nodiscard]] inline const expression::ArrayExpr& requireArray(
    const expression::Expr& expression, std::string_view name) {
    if (!expression.isArray())
        arrayTypeError(std::string{name} + " expects an array");
    return expression.asArray();
}

[[nodiscard]] inline const expression::ArrayExpr& requireRank(
    const expression::Expr& expression, std::size_t rank, std::string_view name) {
    const expression::ArrayExpr& array = requireArray(expression, name);
    if (array.rank() != rank)
        arrayTypeError(std::string{name} + " expects a rank-" + std::to_string(rank) + " array");
    return array;
}

[[nodiscard]] inline const expression::ArrayExpr& requireVector(
    const expression::Expr& expression, std::string_view name) {
    return requireRank(expression, 1, name);
}

[[nodiscard]] inline const expression::ArrayExpr& requireMatrix(
    const expression::Expr& expression, std::string_view name) {
    return requireRank(expression, 2, name);
}

[[nodiscard]] inline std::optional<std::size_t> exactSizeValue(
    const expression::Expr& expression) {
    if (!expression.isNumber() || !expression.asNumber().isReal()
        || !expression.asNumber().asReal().isInteger())
        return std::nullopt;

    const numeric::BigInt& value = expression.asNumber().asReal().asInteger();
    if (value.isNegative())
        return std::nullopt;

    const std::string text = value.toString();
    std::size_t result = 0;
    const auto converted = std::from_chars(text.data(), text.data() + text.size(), result);
    if (converted.ec != std::errc{} || converted.ptr != text.data() + text.size())
        return std::nullopt;
    return result;
}

[[nodiscard]] inline std::size_t requireSize(
    const expression::Expr& expression, std::string_view name) {
    const auto value = exactSizeValue(expression);
    if (!value)
        arrayTypeError(std::string{name} + " requires a nonnegative machine-size integer");
    return *value;
}

[[nodiscard]] inline expression::Expr sizeExpr(std::size_t value) {
    return expression::Expr{numeric::Number{
        numeric::BigInt::parse(std::to_string(value))}};
}

[[nodiscard]] constexpr std::size_t matrixIndex(
    std::size_t row, std::size_t column, std::size_t columns) noexcept {
    return row * columns + column;
}

} // namespace mmcal::builtins::detail
