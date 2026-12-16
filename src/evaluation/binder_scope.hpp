#pragma once

#include "evaluation/builtin_registry.hpp"
#include "evaluation/environment.hpp"
#include "evaluation/iterator_spec.hpp"
#include "evaluation/user_function_registry.hpp"
#include "expression/array_utils.hpp"
#include "mathematics/assumption_parser.hpp"
#include "symbolic/substitution.hpp"

#include <algorithm>
#include <optional>
#include <unordered_set>
#include <vector>

namespace mmcal::evaluation::detail {

// Only the body and assumptions are in the scope of a calculus variable.
// Bounds, evaluation points, derivative orders and precision are caller expressions.
struct BindingPosition final {
    expression::Symbol variable;
    std::size_t argument;
    std::optional<std::size_t> element;
};

struct BinderScope final {
    std::vector<BindingPosition> declarations;
    std::vector<std::size_t> bodies;
};

inline BinderScope binderScope(const expression::CallExpr& call, BuiltinId id,
    const BuiltinRegistry& registry) {
    BinderScope result;
    const auto& args = call.arguments;
    if (args.size() < 2)
        return result;
    const auto addSpec = [&](std::size_t index, bool all = false) {
        const auto& spec = args[index];
        if (spec.isSymbol()) {
            result.declarations.push_back({spec.asSymbol(), index, {}});
        } else if (spec.isArray() || spec.isList()) {
            if (spec.isArray() && spec.asArray().rank() != 1)
                return;
            const auto elements = expression::braceChildren(spec);
            const auto count = all ? elements.size() : std::min<std::size_t>(elements.size(), 1);
            for (std::size_t i = 0; i < count; ++i)
                if (elements[i].isSymbol())
                    result.declarations.push_back({elements[i].asSymbol(), index, i});
        }
    };
    const auto assumptionsAtEnd = [&] {
        return args.size() > 2 && mathematics::isAssumptionExpression(args.back(), registry);
    };
    switch (id) {
    case BuiltinId::Sum:
    case BuiltinId::Product:
    case BuiltinId::Table:
        if (args.size() != 2 || !parseTableIteratorSpec(args[1]))
            return result;
        addSpec(1);
        break;
    case BuiltinId::Derivative:
    case BuiltinId::ImplicitDerivative:
    case BuiltinId::InverseDerivative:
    case BuiltinId::ParametricDerivative: {
        const auto end = args.size() - (assumptionsAtEnd() ? 1 : 0);
        for (std::size_t i = 1; i < end; ++i)
            addSpec(i);
        if (end < args.size())
            result.bodies.push_back(end);
        break;
    }
    case BuiltinId::SymbolicIntegral:
    case BuiltinId::Series:
    case BuiltinId::SmoothQ:
    case BuiltinId::IntegralBounds:
    case BuiltinId::Prove:
        if (assumptionsAtEnd())
            result.bodies.push_back(args.size() - 1);
        addSpec(1);
        break;
    case BuiltinId::Limit:
    case BuiltinId::NumericDerivative:
    case BuiltinId::NumericIntegral:
    case BuiltinId::Residue:
    case BuiltinId::SeriesCoefficient:
        addSpec(1);
        break;
    case BuiltinId::AreaBetween:
    case BuiltinId::ArcLength:
    case BuiltinId::RevolutionVolume:
    case BuiltinId::SurfaceOfRevolution: {
        const auto spec = args.size() - (assumptionsAtEnd() ? 2 : 1);
        addSpec(spec);
        for (std::size_t i = 1; i < spec; ++i)
            result.bodies.push_back(i);
        if (spec + 1 < args.size())
            result.bodies.push_back(spec + 1);
        break;
    }
    case BuiltinId::Gradient:
    case BuiltinId::Divergence:
    case BuiltinId::Curl:
    case BuiltinId::Laplacian:
    case BuiltinId::Jacobian:
    case BuiltinId::Hessian:
        addSpec(1, true);
        break;
    case BuiltinId::DirectionalDerivative:
        if (args.size() < 3)
            return result;
        addSpec(2, true);
        break;
    case BuiltinId::Solve:
        addSpec(1, true);
        if (args.size() == 3)
            result.bodies.push_back(2);
        break;
    default:
        return result;
    }
    result.bodies.push_back(0);
    return result;
}

inline bool mentionsSymbol(const expression::Expr& source, const expression::Symbol& symbol,
    const Environment* bindings = nullptr, const UserFunctionRegistry* functions = nullptr) {
    std::vector<expression::Expr> pending{source};
    std::unordered_set<const void*> visited;
    while (!pending.empty()) {
        auto value = std::move(pending.back());
        pending.pop_back();
        if (bindings && !visited.insert(value.identity()).second)
            continue;
        if (value.isSymbol()) {
            if (value.asSymbol().sameIdentity(symbol))
                return true;
            if (bindings)
                if (const auto* binding = bindings->find(value.asSymbol()))
                    pending.push_back(*binding);
        }
        if (value.isCall()) {
            const auto& args = value.asCall().arguments;
            pending.insert(pending.end(), args.begin(), args.end());
            if (functions)
                if (const auto* definition = functions->find(value.asCall().head, args.size()))
                    pending.push_back(definition->body);
        } else if (value.isList()) {
            const auto& elements = value.asList().elements;
            pending.insert(pending.end(), elements.begin(), elements.end());
        } else if (value.isArray()) {
            for (const auto& entry : value.asArray().expressionEntries())
                pending.push_back(entry.expression);
        }
    }
    return false;
}

inline void renameBinder(std::vector<expression::Expr>& args, const BinderScope& scope,
    const expression::Symbol& variable, const expression::Symbol& fresh) {
    for (const auto index : scope.bodies)
        args[index] = symbolic::substituteSymbol(args[index], variable, expression::Expr{fresh});
    for (const auto& position : scope.declarations) {
        if (!position.variable.sameIdentity(variable))
            continue;
        auto& spec = args[position.argument];
        if (position.element) {
            auto elements = expression::braceChildren(spec);
            elements[*position.element] = expression::Expr{fresh};
            spec = expression::braceValue(std::move(elements));
        } else {
            spec = expression::Expr{fresh};
        }
    }
}

// A surviving held operation must retain its distinct bound variable if changing
// it back would capture a caller symbol. A computed derivative/primitive instead
// exposes its coordinate as a free symbol and should recover the public name.
inline expression::Expr restoreBinderVariable(const expression::Expr& value,
    const expression::Symbol& fresh, const expression::Symbol& original, const BuiltinRegistry& registry) {
    if (value.isSymbol() && value.asSymbol().sameIdentity(fresh))
        return expression::Expr{original};
    if (value.isArray() || value.isList())
        return expression::transformBraceLeaves(value, [&](const expression::Expr& leaf) {
            return restoreBinderVariable(leaf, fresh, original, registry);
        });
    if (!value.isCall())
        return value;
    const auto& call = value.asCall();
    auto arguments = call.arguments;
    if (const auto* definition = registry.find(call.head)) {
        const auto scope = binderScope(call, definition->id, registry);
        const bool bindsFresh = std::any_of(scope.declarations.begin(), scope.declarations.end(),
            [&](const auto& position) { return position.variable.sameIdentity(fresh); });
        if (bindsFresh && std::any_of(scope.bodies.begin(), scope.bodies.end(),
                [&](std::size_t i) { return mentionsSymbol(call.arguments[i], original); })) {
            for (std::size_t i = 0; i < arguments.size(); ++i) {
                if (std::find(scope.bodies.begin(), scope.bodies.end(), i) != scope.bodies.end())
                    continue;
                arguments[i] = restoreBinderVariable(arguments[i], fresh, original, registry);
            }
            // Reinstall just the declarations. For example the upper endpoint in
            // {dummy, 0, callerCoordinate} is outside the dummy's scope.
            BinderScope declarationsOnly{scope.declarations, {}};
            renameBinder(arguments, declarationsOnly, fresh, fresh);
            return expression::Expr::rebuildCall(call, std::move(arguments));
        }
    }
    for (auto& argument : arguments)
        argument = restoreBinderVariable(argument, fresh, original, registry);
    return expression::Expr::rebuildCall(call, std::move(arguments));
}

} // namespace mmcal::evaluation::detail
