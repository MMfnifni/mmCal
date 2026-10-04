#pragma once

#include "expression/expr.hpp"
#include "expression/symbol.hpp"

#include <optional>
#include <vector>

namespace mmcal::evaluation {

// {variable, lower, upper} 形式の有限区間iterator。
// integrate/nintegrate/sum/product等のbinderで同じ構文規約を共有する。
struct RangeIteratorSpec final {
    expression::Symbol variable;
    expression::Expr lower;
    expression::Expr upper;
};

[[nodiscard]] inline const expression::ArrayExpr* rangeIteratorArray(
    const expression::Expr& expression) noexcept {
    if (!expression.isArray())
        return nullptr;

    const expression::ArrayExpr& array = expression.asArray();
    if (array.shape.size() != 1 || array.shape[0] != 3 || array.size() != 3)
        return nullptr;
    return &array;
}

[[nodiscard]] inline std::optional<RangeIteratorSpec> parseRangeIteratorSpec(
    const expression::Expr& expression) {
    const expression::ArrayExpr* array = rangeIteratorArray(expression);
    if (!array)
        return std::nullopt;

    const expression::Expr variable = array->element(0);
    if (!variable.isSymbol())
        return std::nullopt;

    return RangeIteratorSpec{
        variable.asSymbol(),
        array->element(1),
        array->element(2)
    };
}

// table系iterator。exact range，または{i,{value,...}}の有限値列を受ける。
struct TableIteratorSpec final {
    expression::Symbol variable;
    std::vector<expression::Expr> rangeArguments;
    std::optional<expression::Expr> values;
};

[[nodiscard]] inline const expression::ArrayExpr* tableIteratorArray(
    const expression::Expr& expression) noexcept {
    if (!expression.isArray())
        return nullptr;

    const expression::ArrayExpr& array = expression.asArray();
    if (array.rank() != 1 || array.size() < 2 || array.size() > 4)
        return nullptr;
    return &array;
}

[[nodiscard]] inline std::optional<TableIteratorSpec> parseTableIteratorSpec(
    const expression::Expr& expression) {
    std::vector<expression::Expr> elements;
    if (const auto* array = tableIteratorArray(expression))
        elements = array->materialize();
    else if (expression.isList())
        elements = expression.asList().elements;
    else
        return std::nullopt;
    if (elements.size() < 2 || elements.size() > 4)
        return std::nullopt;

    const expression::Expr variable = elements.front();
    if (!variable.isSymbol())
        return std::nullopt;

    TableIteratorSpec result;
    result.variable = variable.asSymbol();
    if (elements.size() == 2 && (elements[1].isArray() || elements[1].isList())) {
        result.values = elements[1];
        return result;
    }
    result.rangeArguments.assign(elements.begin() + 1, elements.end());
    return result;
}

} // namespace mmcal::evaluation
