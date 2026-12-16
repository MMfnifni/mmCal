// Array shape・index・reshape
#include "array.hpp"

#include "builtins/array_helpers.hpp"
#include "error/error_message.hpp"
#include "expression/array_utils.hpp"
#include "evaluation/builtin_registry.hpp"
#include "evaluation/evaluation_budget.hpp"
#include "solver/solution_set.hpp"
#include "symbolic/cases.hpp"

#include <algorithm>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace mmcal::builtins {
namespace {

using expression::ArrayExpr;
using expression::Expr;

[[nodiscard]] Expr shapeExpr(const std::vector<std::size_t>& shape) {
    std::vector<Expr> result;
    result.reserve(shape.size());
    for (const std::size_t dimension : shape)
        result.push_back(detail::sizeExpr(dimension));
    const std::size_t rank = result.size();
    return Expr::array({rank}, std::move(result));
}

[[nodiscard]] std::vector<std::size_t> requireShape(
    const Expr& expression,
    std::string_view name) {
    const ArrayExpr& shape = detail::requireVector(expression, name);
    if (shape.empty())
        detail::arrayTypeError(std::string{name} + " shape must contain at least one dimension");

    std::vector<std::size_t> dimensions;
    dimensions.reserve(shape.size());
    for (std::size_t i = 0; i < shape.size(); ++i)
        dimensions.push_back(detail::requireSize(shape.element(i), name));
    return dimensions;
}

void checkIndex(std::size_t index, std::size_t size, std::string axis) {
    if (index < size) return;
    const std::string range = size == 0 ? "there are no entries"
        : "valid zero-based indices are 0.." + std::to_string(size - 1);
    error::throwCalcError(error::CalcErrorType::Domain,
        "at index is out of range on " + axis + " (index " + std::to_string(index) + ", " + range + ")");
}

Expr extractSolutionValues(std::span<const Expr> arguments,
    const evaluation::BuiltinRegistry& builtins, evaluation::BuiltinId caller) {
    const std::string name = builtins.symbol(caller).name();
    if (!arguments.front().isSolutionSet())
        detail::arrayTypeError("solutionValues expects a SolutionSet from solve");
    const auto& solutions = arguments.front().asSolutionSet();
    std::vector<expression::Symbol> selectors;
    bool matrix = false;
    if (arguments.size() == 1) {
        for (const auto& variable : solutions.variables())
            selectors.push_back(variable.symbol);
        matrix = selectors.size() != 1;
    }
    else if (arguments[1].isSymbol())
        selectors.push_back(arguments[1].asSymbol());
    else if (arguments[1].isArray() && arguments[1].asArray().rank() == 1) {
        matrix = true;
        for (std::size_t i = 0; i < arguments[1].asArray().size(); ++i) {
            const Expr& selector = arguments[1].asArray().element(i);
            if (!selector.isSymbol())
                detail::arrayTypeError("solutionValues selectors must be solver symbols");
            selectors.push_back(selector.asSymbol());
        }
    }
    else
        detail::arrayTypeError("solutionValues expects a solver symbol or a vector of symbols");
    if (selectors.empty())
        detail::arrayTypeError("solutionValues requires at least one solver variable");
    for (std::size_t i = 0; i < selectors.size(); ++i) {
        evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::EvaluationStep);
        if (std::none_of(solutions.variables().begin(), solutions.variables().end(),
                [&](const auto& variable) { return variable.symbol.sameIdentity(selectors[i]); }))
            error::throwCalcError(error::CalcErrorType::Domain,
                name + " selector " + selectors[i].name() + " is not a solver variable");
        for (std::size_t j = 0; j < i; ++j)
            if (selectors[i].sameIdentity(selectors[j]))
                detail::arrayTypeError("solutionValues selectors must be distinct");
    }
    const auto held = [&] {
        return Expr::call(builtins.symbol(caller),
            std::vector<Expr>{arguments.begin(), arguments.end()});
    };
    if ((solutions.kind() != solver::SolutionSetKind::Finite
            && solutions.kind() != solver::SolutionSetKind::Empty)
        || !solutions.conditions().empty())
        return held();
    for (const auto& branch : solutions.branches())
        if (!branch.unconditional() || !branch.freeVariables.empty())
            return held();

    const std::vector<std::size_t> shape = matrix
        ? std::vector<std::size_t>{solutions.branches().size(), selectors.size()}
        : std::vector<std::size_t>{solutions.branches().size()};
    const std::size_t count = expression::arrayElementCount(shape);
    evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::DenseArrayElement, count);
    std::vector<Expr> values;
    values.reserve(count);
    for (const auto& branch : solutions.branches()) {
        evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::EvaluationStep);
        for (const auto& selector : selectors) {
            const auto binding = std::find_if(branch.bindings.begin(), branch.bindings.end(),
                [&](const auto& value) { return value.variable.sameIdentity(selector); });
            if (binding == branch.bindings.end())
                return held();
            values.push_back(binding->value);
        }
    }
    // 各解の枝を1行とし，重複度を同じ観測値の繰返しへ展開しない。
    return Expr::array(shape, std::move(values));
}

} // namespace

Expr evaluateSolutionValues(std::span<const Expr> arguments, const evaluation::BuiltinRegistry& builtins) {
    return extractSolutionValues(arguments, builtins, evaluation::BuiltinId::SolutionValues);
}

Expr evaluateDimensions(std::span<const Expr> arguments) {
    const Expr& value = arguments.front();
    if (!value.isArray() && !value.isList())
        detail::arrayTypeError("dimensions expects a brace value");
    return shapeExpr(expression::commonBraceDimensions(value));
}

Expr evaluateArrayRank(std::span<const Expr> arguments) {
    const Expr& value = arguments.front();
    if (!value.isArray() && !value.isList())
        detail::arrayTypeError("arrayRank expects a brace value");
    return detail::sizeExpr(expression::commonBraceDimensions(value).size());
}

Expr evaluateLength(std::span<const Expr> arguments) {
    const Expr& value = arguments.front();
    if (value.isArray())
        return detail::sizeExpr(value.asArray().shape.front());
    if (value.isList())
        return detail::sizeExpr(value.asList().elements.size());
    detail::arrayTypeError("length expects a brace value");
}

namespace {

Expr arrayGet(std::span<const Expr> arguments,
    const evaluation::BuiltinRegistry& builtins, std::size_t previousAxes) {
    if (arguments.front().isSolutionSet()) {
        const solver::SolutionSet& solutions = arguments.front().asSolutionSet();
        if (arguments.size() == 2 && arguments[1].isSymbol())
            return extractSolutionValues(arguments, builtins, evaluation::BuiltinId::ArrayGet);
        if (solutions.kind() == solver::SolutionSetKind::Conditional) {
            if (arguments.size() != 2)
                detail::arrayTypeError(
                    "at expects one case index for a conditional SolutionSet; index the selected finite result again to access a binding");
            const std::size_t index = detail::requireSize(arguments[1], "at");
            checkIndex(index, solutions.cases().size(), "solution case");

            const solver::SolutionCase& solutionCase = solutions.cases()[index];
            std::vector<solver::SolverVariable> variables(
                solutions.variables().begin(), solutions.variables().end());
            solver::SolutionSet selected = [&] {
                switch (solutionCase.outcome) {
                case solver::SolutionSetKind::Empty:
                    return solver::SolutionSet::empty(std::move(variables));
                case solver::SolutionSetKind::Finite:
                    return solver::SolutionSet::finite(
                        std::move(variables), solutionCase.branches);
                case solver::SolutionSetKind::Universal:
                    return solver::SolutionSet::universal(std::move(variables));
                case solver::SolutionSetKind::Unresolved:
                    return solver::SolutionSet::unresolved(std::move(variables));
                case solver::SolutionSetKind::Conditional:
                    break;
                }
                throw std::logic_error("Conditional SolutionCase cannot contain another conditional result");
            }();
            selected = selected.withAdditionalConditions(solutionCase.conditions);
            selected = selected.withAdditionalConditions(solutions.conditions());
            return Expr::solutionSet(std::move(selected));
        }

        if (solutions.kind() != solver::SolutionSetKind::Finite)
            error::throwCalcError(error::CalcErrorType::Type,
                "at can index only a finite or conditional solution set");
        if (arguments.size() < 2 || arguments.size() > 3)
            detail::arrayTypeError(
                "at expects a branch index and optional binding symbol for SolutionSet");

        const std::size_t index = detail::requireSize(arguments[1], "at");
        checkIndex(index, solutions.branches().size(), "solution branch");

        const solver::SolutionBranch& branch = solutions.branches()[index];
        if (arguments.size() == 2) {
            std::vector<solver::SolverVariable> variables(
                solutions.variables().begin(), solutions.variables().end());
            solver::SolutionSet selected = solver::SolutionSet::finite(
                std::move(variables), {branch});
            selected = selected.withAdditionalConditions(solutions.conditions());
            return Expr::solutionSet(std::move(selected));
        }

        if (!arguments[2].isSymbol())
            detail::arrayTypeError("at solution binding selector must be a symbol");
        const expression::Symbol variable = arguments[2].asSymbol();
        for (const solver::SolutionBinding& binding : branch.bindings)
            if (binding.variable.sameIdentity(variable))
                return binding.value;
        error::throwCalcError(error::CalcErrorType::Domain,
            "at binding selector is not a solver variable");
    }

    if (builtins.isCallTo(arguments.front(), evaluation::BuiltinId::Cases)) {
        if (arguments.size() != 2)
            detail::arrayTypeError("at expects one branch index for cases");
        const auto& branches = arguments.front().asCall().arguments;
        const std::size_t index = detail::requireSize(arguments[1], "at");
        checkIndex(index, branches.size(), "case branch");
        const auto branch = symbolic::detail::caseBranchView(branches[index], builtins);
        if (!branch)
            detail::arrayTypeError("at encountered an invalid cases branch");
        if (!branch->hasCondition())
            return *branch->value;
        return symbolic::detail::makeCases(
            builtins,
            {symbolic::detail::makeCaseBranch(
                builtins, *branch->value, *branch->condition)});
    }
    if (arguments.front().isList()) {
        const auto& list = arguments.front().asList();
        const std::size_t index = detail::requireSize(arguments[1], "at");
        checkIndex(index, list.elements.size(), "brace axis " + std::to_string(previousAxes + 1));
        if (arguments.size() == 2)
            return list.elements[index];

        std::vector<Expr> nested;
        nested.reserve(arguments.size() - 1);
        nested.push_back(list.elements[index]);
        for (std::size_t i = 2; i < arguments.size(); ++i)
            nested.push_back(arguments[i]);
        return arrayGet(nested, builtins, previousAxes + 1);
    }

    const ArrayExpr& array = detail::requireArray(arguments.front(), "at");
    if (arguments.size() < 2 || arguments.size() > array.rank() + 1)
        detail::arrayTypeError(
            "at expects between one and arrayRank[A] zero-based indices");

    std::vector<std::size_t> indices;
    indices.reserve(arguments.size() - 1);
    for (std::size_t i = 1; i < arguments.size(); ++i)
        indices.push_back(detail::requireSize(arguments[i], "at"));

    for (std::size_t dimension = 0; dimension < indices.size(); ++dimension)
        checkIndex(indices[dimension], array.shape[dimension], "array axis " + std::to_string(previousAxes + dimension + 1));

    if (indices.size() == array.rank())
        return array.element(array.flatIndex(indices));

    // row-major Arrayではprefix indexで選ばれるsubarrayは常に連続領域。
    std::size_t prefix = 0;
    for (std::size_t dimension = 0; dimension < indices.size(); ++dimension)
        prefix = prefix * array.shape[dimension] + indices[dimension];

    std::vector<std::size_t> shape(
        array.shape.begin() + static_cast<std::ptrdiff_t>(indices.size()), array.shape.end());
    const std::size_t sliceSize = expression::arrayElementCount(shape);
    const std::size_t offset = prefix * sliceSize;
    return Expr::array(array.sliced(std::move(shape), offset, sliceSize));
}

} // namespace

Expr evaluateArrayGet(std::span<const Expr> arguments, const evaluation::BuiltinRegistry& builtins) {
    return arrayGet(arguments, builtins, 0);
}

Expr evaluateReshape(std::span<const Expr> arguments) {
    const ArrayExpr& array = detail::requireArray(arguments[0], "reshape");
    std::vector<std::size_t> shape = requireShape(arguments[1], "reshape");

    std::size_t count = 0;
    try {
        count = expression::arrayElementCount(shape);
    }
    catch (const std::length_error&) {
        error::throwCalcError(error::CalcErrorType::Overflow,
            "reshape dimensions overflow the addressable element count");
    }

    if (count != array.size())
        error::throwCalcError(error::CalcErrorType::Domain,
            "reshape requires the same total element count (input " + std::to_string(array.size())
                + ", requested " + std::to_string(count) + ")");

    return Expr::array(array.reshaped(std::move(shape)));
}

} // namespace mmcal::builtins
