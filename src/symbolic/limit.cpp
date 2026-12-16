// 極限limit
#include "symbolic/cases.hpp"
#include "limit.hpp"

#include "builtins/array_vector.hpp"
#include "builtins/arithmetic.hpp"
#include "builtins/discrete_math.hpp"
#include "approximation/certified_evaluator.hpp"
#include "approximation/certification_error.hpp"
#include "builtins/polynomial_ideal.hpp"
#include "builtins/special_functions.hpp"
#include "error/error_message.hpp"
#include "mathematics/assumption_parser.hpp"
#include "mathematics/definedness.hpp"
#include "evaluation/evaluation_budget.hpp"
#include "evaluation/iterator_spec.hpp"
#include "expression/array_utils.hpp"
#include "expression/exact_value.hpp"
#include "mathematics/knowledge_context.hpp"
#include "numeric/big_int.hpp"
#include "numeric/integer_algorithms.hpp"
#include "numeric/number.hpp"
#include "numeric/rational.hpp"
#include "simplification/full_simplifier.hpp"
#include "simplification/simplification_context.hpp"
#include "simplification/simplifier.hpp"
#include "symbolic/algebra_transforms.hpp"
#include "symbolic/differentiation.hpp"
#include "symbolic/integration.hpp"
#include "symbolic/polynomial.hpp"
#include "symbolic/regularity.hpp"
#include "symbolic/series.hpp"
#include "symbolic/substitution.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <utility>
#include <vector>

namespace mmcal::symbolic {
namespace {

using evaluation::BuiltinId;
using expression::Expr;
using expression::exact::integer;
using expression::exact::isZero;
using expression::exact::rational;
using numeric::BigInt;
using numeric::Number;
using numeric::Rational;

constexpr std::size_t maximumLimitDepth = 24;
constexpr std::size_t maximumLHopitalSteps = 12;

[[nodiscard]] bool isHead(
    const Expr& expression,
    const evaluation::BuiltinRegistry& builtins,
    BuiltinId id) {
    return builtins.isCallTo(expression, id);
}

[[nodiscard]] Expr call(
    const evaluation::BuiltinRegistry& builtins,
    BuiltinId id,
    std::vector<Expr> arguments) {
    return Expr::call(builtins.symbol(id), std::move(arguments));
}

[[nodiscard]] bool sameVariable(
    const Expr& expression,
    const expression::Symbol& variable) {
    return expression.isSymbol() && expression.asSymbol().sameIdentity(variable);
}

[[nodiscard]] bool iteratorBinds(
    const Expr& expression,
    const expression::Symbol& variable) {
    const auto iterator = evaluation::parseRangeIteratorSpec(expression);
    return iterator && iterator->variable.sameIdentity(variable);
}

[[nodiscard]] bool tableIteratorBinds(
    const Expr& expression,
    const expression::Symbol& variable) {
    const auto iterator = evaluation::parseTableIteratorSpec(expression);
    return iterator && iterator->variable.sameIdentity(variable);
}

[[nodiscard]] bool derivativeSpecBinds(
    const Expr& expression,
    const expression::Symbol& variable) {
    if (sameVariable(expression, variable))
        return true;
    if (!expression.isArray() || expression.asArray().rank() != 1
        || expression.asArray().size() < 1)
        return false;
    return sameVariable(expression.asArray().element(0), variable);
}

[[nodiscard]] bool solveVariableSpecBinds(
    const Expr& expression,
    const expression::Symbol& variable) {
    if (sameVariable(expression, variable))
        return true;
    if (!expression.isArray() || expression.asArray().rank() != 1)
        return false;
    for (std::size_t i = 0; i < expression.asArray().size(); ++i)
        if (sameVariable(expression.asArray().element(i), variable))
            return true;
    return false;
}

[[nodiscard]] std::optional<Expr> materializeHeldDerivative(
    const Expr& expression,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const mathematics::AssumptionSet& inheritedAssumptions) {
    if (!isHead(expression, builtins, BuiltinId::Derivative))
        return std::nullopt;
    const auto& arguments = expression.asCall().arguments;
    if (arguments.size() < 2)
        return std::nullopt;

    auto assumptions = inheritedAssumptions;
    const bool hasAssumptions = arguments.size() >= 3
        && mathematics::isAssumptionExpression(arguments.back(), builtins);
    if (hasAssumptions) {
        const auto explicitAssumptions = mathematics::parseAssumptions(arguments.back(), builtins, mathematics);
        for (const auto& predicate : explicitAssumptions.predicates())
            assumptions.add(predicate);
    }
    const std::size_t end = arguments.size() - (hasAssumptions ? 1 : 0);
    Expr result = arguments[0];
    for (std::size_t i = 1; i < end; ++i) {
        expression::Symbol variable;
        std::uint64_t order = 1;
        if (arguments[i].isSymbol()) {
            variable = arguments[i].asSymbol();
        }
        else if (arguments[i].isArray()) {
            const auto& spec = arguments[i].asArray();
            if (spec.rank() != 1 || spec.size() != 2 || !spec.element(0).isSymbol()
                || !spec.element(1).isNumber() || !spec.element(1).asNumber().isReal()
                || !spec.element(1).asNumber().asReal().isInteger())
                return std::nullopt;
            const auto parsed = numeric::tryToUint64(
                spec.element(1).asNumber().asReal().asInteger());
            if (!parsed)
                return std::nullopt;
            variable = spec.element(0).asSymbol();
            order = *parsed;
        }
        else {
            return std::nullopt;
        }

        if (order > 1) {
            if (auto known = differentiateKnownRepeatedExpression(
                    result, variable, order, builtins, mathematics, angles)) {
                result = std::move(*known);
                continue;
            }
        }
        for (std::uint64_t derivative = 0; derivative < order; ++derivative) {
            // D本体と同様，固定orderではなくrequest-scoped budgetで実作業量を制御する。
            // exact 0へ到達した後は残りの高階微分を反復する必要がない。
            evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::EvaluationStep);
            result = differentiateExpression(result, variable, builtins, mathematics, angles, assumptions);
            if (order > 1)
                result = canonicalizeDerivativeOutput(result, builtins, mathematics, angles);
            if (result.isNumber() && result.asNumber().isZero())
                break;
        }
    }
    return result;
}

[[nodiscard]] std::optional<Expr> materializeHeldVectorCalculus(
    const Expr& expression,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    if (!expression.isCall())
        return std::nullopt;
    const auto* definition = builtins.find(expression.asCall().head);
    if (!definition)
        return std::nullopt;
    const auto& arguments = expression.asCall().arguments;

    switch (definition->id) {
    case BuiltinId::Gradient:
        return arguments.size() == 2
            ? std::optional<Expr>{mmcal::builtins::evaluateGradient(arguments, builtins, mathematics, angles)}
            : std::nullopt;
    case BuiltinId::Divergence:
        return arguments.size() == 2
            ? std::optional<Expr>{mmcal::builtins::evaluateDivergence(arguments, builtins, mathematics, angles)}
            : std::nullopt;
    case BuiltinId::Curl:
        return arguments.size() == 2
            ? std::optional<Expr>{mmcal::builtins::evaluateCurl(arguments, builtins, mathematics, angles)}
            : std::nullopt;
    case BuiltinId::Laplacian:
        return arguments.size() == 2
            ? std::optional<Expr>{mmcal::builtins::evaluateLaplacian(arguments, builtins, mathematics, angles)}
            : std::nullopt;
    case BuiltinId::Jacobian:
        return arguments.size() == 2
            ? std::optional<Expr>{mmcal::builtins::evaluateJacobian(arguments, builtins, mathematics, angles)}
            : std::nullopt;
    case BuiltinId::Hessian:
        return arguments.size() == 2
            ? std::optional<Expr>{mmcal::builtins::evaluateHessian(arguments, builtins, mathematics, angles)}
            : std::nullopt;
    case BuiltinId::DirectionalDerivative:
        return arguments.size() == 3
            ? std::optional<Expr>{mmcal::builtins::evaluateDirectionalDerivative(arguments, builtins, mathematics, angles)}
            : std::nullopt;
    default:
        return std::nullopt;
    }
}

// Limitの直接点代入専用のfree-symbol判定。
// evaluatorのHold/binderを無視した通常containsSymbolを使うと，内側LimitやTableの
// control variableまで外側のxとして数えてしまい，後段でbinderを破壊する。
[[nodiscard]] std::optional<std::size_t> geometricIteratorPosition(const expression::CallExpr& expression,const evaluation::BuiltinRegistry& builtins) {
    const auto* definition=builtins.find(expression.head);
    if (!definition || (definition->id!=BuiltinId::AreaBetween && definition->id!=BuiltinId::RevolutionVolume && definition->id!=BuiltinId::ArcLength && definition->id!=BuiltinId::SurfaceOfRevolution)) return std::nullopt;
    if (expression.arguments.size()<2) return std::nullopt;
    const auto index=expression.arguments.size()-(mathematics::isAssumptionExpression(expression.arguments.back(),builtins) ? 2:1);
    return index>0 && evaluation::parseRangeIteratorSpec(expression.arguments[index]) ? std::optional{index}:std::nullopt;
}

[[nodiscard]] bool containsFreeLimitSymbol(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins) {
    if (sameVariable(expression, variable))
        return true;
    if (expression.isCall()) {
        const auto* definition = builtins.find(expression.asCall().head);
        const auto& arguments = expression.asCall().arguments;
        if (const auto position=geometricIteratorPosition(expression.asCall(),builtins)) {
            const auto spec=evaluation::parseRangeIteratorSpec(arguments[*position]);
            if (spec->variable.sameIdentity(variable)) return containsFreeLimitSymbol(spec->lower,variable,builtins) || containsFreeLimitSymbol(spec->upper,variable,builtins);
        }
        if (definition) {
            if (definition->id == BuiltinId::Limit && arguments.size() >= 2
                && sameVariable(arguments[1], variable)) {
                for (std::size_t i = 2; i < arguments.size(); ++i)
                    if (containsFreeLimitSymbol(arguments[i], variable, builtins))
                        return true;
                return false;
            }
            if ((definition->id == BuiltinId::SymbolicIntegral
                    || definition->id == BuiltinId::NumericIntegral)
                && arguments.size() >= 2 && iteratorBinds(arguments[1], variable)) {
                const auto iterator = evaluation::parseRangeIteratorSpec(arguments[1]);
                return containsFreeLimitSymbol(iterator->lower, variable, builtins)
                    || containsFreeLimitSymbol(iterator->upper, variable, builtins);
            }
            if (definition->id == BuiltinId::Table && arguments.size() == 2
                && tableIteratorBinds(arguments[1], variable)) {
                const auto iterator = evaluation::parseTableIteratorSpec(arguments[1]);
                if (iterator->values
                    && containsFreeLimitSymbol(*iterator->values, variable, builtins))
                    return true;
                for (const Expr& bound : iterator->rangeArguments)
                    if (containsFreeLimitSymbol(bound, variable, builtins))
                        return true;
                return false;
            }
            if (definition->id == BuiltinId::Solve && arguments.size() >= 2
                && solveVariableSpecBinds(arguments[1], variable))
                return false;
            if (definition->id == BuiltinId::NumericDerivative && arguments.size() >= 2
                && sameVariable(arguments[1], variable)) {
                for (std::size_t i = 2; i < arguments.size(); ++i)
                    if (containsFreeLimitSymbol(arguments[i], variable, builtins))
                        return true;
                return false;
            }
        }
        for (const Expr& argument : arguments)
            if (containsFreeLimitSymbol(argument, variable, builtins))
                return true;
        return false;
    }
    if (expression.isArray()) {
        for (std::size_t i = 0; i < expression.asArray().size(); ++i)
            if (containsFreeLimitSymbol(expression.asArray().element(i), variable, builtins))
                return true;
        return false;
    }
    if (expression.isList()) {
        for (const Expr& element : expression.asList().elements)
            if (containsFreeLimitSymbol(element, variable, builtins))
                return true;
    }
    return false;
}

[[nodiscard]] std::optional<Expr> substituteLimitFreeSymbol(
    const Expr& expression,
    const expression::Symbol& variable,
    const Expr& value,
    const evaluation::BuiltinRegistry& builtins) {
    if (sameVariable(expression, variable))
        return value;

    if (expression.isCall()) {
        const auto* definition = builtins.find(expression.asCall().head);
        const auto& source = expression.asCall().arguments;
        if (const auto position=geometricIteratorPosition(expression.asCall(),builtins)) {
            const auto spec=evaluation::parseRangeIteratorSpec(source[*position]);
            if (spec->variable.sameIdentity(variable)) {
                auto lower=substituteLimitFreeSymbol(spec->lower,variable,value,builtins);auto upper=substituteLimitFreeSymbol(spec->upper,variable,value,builtins);
                if (!lower || !upper) return std::nullopt;
                auto args=source;args[*position]=Expr::array({3},{Expr{variable},*lower,*upper});return Expr::rebuildCall(expression.asCall(),std::move(args));
            }
        }
        if (definition) {
            // D・不定積分・Seriesはcontrol variableと結果の自由変数が同一である。
            // 未評価のまま点代入すると D[f[0],0] 等になるため，ここでは変形せず
            // Limit本体を未解決として残す。
            if (definition->id == BuiltinId::Derivative && source.size() >= 2
                && derivativeSpecBinds(source[1], variable))
                return std::nullopt;
            if (definition->id == BuiltinId::SymbolicIntegral && source.size() >= 2
                && sameVariable(source[1], variable))
                return std::nullopt;
            if (definition->id == BuiltinId::Series && source.size() >= 2
                && iteratorBinds(source[1], variable))
                return std::nullopt;

            std::vector<Expr> arguments = source;
            if (definition->id == BuiltinId::Limit && source.size() >= 2
                && sameVariable(source[1], variable)) {
                for (std::size_t i = 2; i < source.size(); ++i) {
                    auto replaced = substituteLimitFreeSymbol(source[i], variable, value, builtins);
                    if (!replaced)
                        return std::nullopt;
                    arguments[i] = std::move(*replaced);
                }
                return Expr::rebuildCall(expression.asCall(), std::move(arguments));
            }
            if ((definition->id == BuiltinId::SymbolicIntegral
                    || definition->id == BuiltinId::NumericIntegral)
                && source.size() >= 2 && iteratorBinds(source[1], variable)) {
                const auto iterator = evaluation::parseRangeIteratorSpec(source[1]);
                auto lower = substituteLimitFreeSymbol(iterator->lower, variable, value, builtins);
                auto upper = substituteLimitFreeSymbol(iterator->upper, variable, value, builtins);
                if (!lower || !upper)
                    return std::nullopt;
                arguments[1] = Expr::array({3}, {
                    Expr{iterator->variable}, std::move(*lower), std::move(*upper)});
                return Expr::rebuildCall(expression.asCall(), std::move(arguments));
            }
            if (definition->id == BuiltinId::Table && source.size() == 2
                && tableIteratorBinds(source[1], variable)) {
                const auto iterator = evaluation::parseTableIteratorSpec(source[1]);
                std::vector<Expr> spec;
                spec.reserve(iterator->rangeArguments.size() + 1);
                spec.push_back(Expr{iterator->variable});
                for (const Expr& bound : iterator->rangeArguments) {
                    auto replaced = substituteLimitFreeSymbol(bound, variable, value, builtins);
                    if (!replaced)
                        return std::nullopt;
                    spec.push_back(std::move(*replaced));
                }
                if (iterator->values) {
                    auto replaced = substituteLimitFreeSymbol(*iterator->values, variable, value, builtins);
                    if (!replaced)
                        return std::nullopt;
                    spec.push_back(std::move(*replaced));
                }
                arguments[1] = expression::braceValue(std::move(spec));
                return Expr::rebuildCall(expression.asCall(), std::move(arguments));
            }
            if (definition->id == BuiltinId::Solve && source.size() >= 2
                && solveVariableSpecBinds(source[1], variable)) {
                // solveの未知変数はrelationとconstraintsの双方を束縛する。外側Limitの
                // 同名変数を代入すると solve[0==1,0] のようにbinderを破壊する。
                return expression;
            }
            if (definition->id == BuiltinId::NumericDerivative && source.size() >= 2
                && sameVariable(source[1], variable)) {
                // ndの変数は被微分式だけを束縛する。評価点・digits側に同名の自由変数が
                // あればそこだけ外側Limitの点代入を許し，control slotは保護する。
                for (std::size_t i = 2; i < source.size(); ++i) {
                    auto replaced = substituteLimitFreeSymbol(source[i], variable, value, builtins);
                    if (!replaced)
                        return std::nullopt;
                    arguments[i] = std::move(*replaced);
                }
                return Expr::rebuildCall(expression.asCall(), std::move(arguments));
            }
        }

        std::vector<Expr> arguments;
        arguments.reserve(source.size());
        for (const Expr& argument : source) {
            auto replaced = substituteLimitFreeSymbol(argument, variable, value, builtins);
            if (!replaced)
                return std::nullopt;
            arguments.push_back(std::move(*replaced));
        }
        return Expr::rebuildCall(expression.asCall(), std::move(arguments));
    }

    if (expression.isArray()) {
        const auto& array = expression.asArray();
        std::vector<Expr> elements;
        elements.reserve(array.size());
        for (std::size_t i = 0; i < array.size(); ++i) {
            auto replaced = substituteLimitFreeSymbol(array.element(i), variable, value, builtins);
            if (!replaced)
                return std::nullopt;
            elements.push_back(std::move(*replaced));
        }
        return Expr::array(array.shape, std::move(elements));
    }
    if (expression.isList()) {
        std::vector<Expr> elements;
        elements.reserve(expression.asList().elements.size());
        for (const Expr& element : expression.asList().elements) {
            auto replaced = substituteLimitFreeSymbol(element, variable, value, builtins);
            if (!replaced)
                return std::nullopt;
            elements.push_back(std::move(*replaced));
        }
        return expression::braceValue(std::move(elements));
    }
    return expression;
}


[[nodiscard]] Expr simplify(
    Expr expression,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const mathematics::AssumptionSet& assumptions) {
    return simplification::Simplifier{}.simplify(
        expression,
        simplification::SimplificationContext{builtins, mathematics, angles, assumptions});
}

[[nodiscard]] Expr fullSimplify(
    Expr expression,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const mathematics::AssumptionSet& assumptions) {
    return simplification::fullSimplify(
        expression,
        simplification::SimplificationContext{builtins, mathematics, angles, assumptions},
        simplification::FullSimplificationOptions{48});
}

[[nodiscard]] std::optional<std::vector<expression::Symbol>> transformVariables(
    const Expr& expression) {
    if (expression.isSymbol())
        return std::vector<expression::Symbol>{expression.asSymbol()};
    if (!expression.isArray() || expression.asArray().rank() != 1
        || expression.asArray().size() == 0)
        return std::nullopt;
    std::vector<expression::Symbol> variables;
    variables.reserve(expression.asArray().size());
    for (std::size_t i = 0; i < expression.asArray().size(); ++i) {
        const Expr item = expression.asArray().element(i);
        if (!item.isSymbol())
            return std::nullopt;
        variables.push_back(item.asSymbol());
    }
    return variables;
}

[[nodiscard]] std::optional<Expr> materializeHeldAlgebraTransform(
    const Expr& expression,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    if (!expression.isCall())
        return std::nullopt;
    const auto* definition = builtins.find(expression.asCall().head);
    if (!definition)
        return std::nullopt;
    const auto& arguments = expression.asCall().arguments;

    switch (definition->id) {
    case BuiltinId::Expand:
        return arguments.size() == 1
            ? std::optional<Expr>{expandExpression(arguments[0], builtins, mathematics, angles)}
            : std::nullopt;
    case BuiltinId::Factor:
        return arguments.size() == 1
            ? std::optional<Expr>{factorExpression(arguments[0], builtins, mathematics, angles)}
            : std::nullopt;
    case BuiltinId::Collect: {
        if (arguments.size() != 2)
            return std::nullopt;
        const auto variables = transformVariables(arguments[1]);
        if (!variables)
            return std::nullopt;
        return collectExpression(arguments[0], *variables, builtins, mathematics, angles);
    }
    case BuiltinId::GroebnerBasis:
        return arguments.size() >= 2 && arguments.size() <= 3
            ? std::optional<Expr>{mmcal::builtins::evaluateGroebnerBasis(arguments, builtins)}
            : std::nullopt;
    case BuiltinId::PolynomialReduce:
        return arguments.size() >= 3 && arguments.size() <= 4
            ? std::optional<Expr>{mmcal::builtins::evaluatePolynomialReduce(arguments, builtins)}
            : std::nullopt;
    default:
        return std::nullopt;
    }
}

[[nodiscard]] std::optional<Expr> materializeHeldSeriesCall(
    const Expr& expression,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    if (!isHead(expression, builtins, BuiltinId::Series))
        return std::nullopt;
    const auto& arguments = expression.asCall().arguments;
    if (arguments.size() < 2 || arguments.size() > 3 || !arguments[1].isArray())
        return std::nullopt;
    const auto& spec = arguments[1].asArray();
    if (spec.rank() != 1 || spec.size() != 3 || !spec.element(0).isSymbol())
        return std::nullopt;
    const Expr orderExpression = spec.element(2);
    if (!orderExpression.isNumber() || !orderExpression.asNumber().isReal()
        || !orderExpression.asNumber().asReal().isInteger())
        return std::nullopt;
    const auto order = numeric::tryToUint64(orderExpression.asNumber().asReal().asInteger());
    if (!order || *order > 1024)
        return std::nullopt;

    mathematics::AssumptionSet seriesAssumptions;
    if (arguments.size() == 3)
        seriesAssumptions = mathematics::parseAssumptions(arguments[2], builtins, mathematics);
    return seriesExpression(
        arguments[0], spec.element(0).asSymbol(), spec.element(1),
        static_cast<std::size_t>(*order), builtins, mathematics, angles, seriesAssumptions);
}

[[nodiscard]] std::optional<Expr> materializeHeldNormal(
    const Expr& expression,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    if (!expression.isCall())
        return std::nullopt;
    const auto* definition = builtins.find(expression.asCall().head);
    if (!definition || (definition->id != BuiltinId::Normal
        && definition->id != BuiltinId::ToNormal)
        || expression.asCall().arguments.size() != 1)
        return std::nullopt;

    Expr argument = expression.asCall().arguments.front();
    if (auto series = materializeHeldSeriesCall(argument, builtins, mathematics, angles))
        argument = std::move(*series);

    if (definition->id == BuiltinId::ToNormal)
        return toNormalExpression(argument, builtins, mathematics, angles);
    if (const auto series = parseSeriesData(argument, builtins))
        return normalSeriesExpression(*series, builtins, mathematics, angles);
    return argument;
}

[[nodiscard]] Expr negate(
    Expr value,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const mathematics::AssumptionSet& assumptions) {
    return simplify(call(builtins, BuiltinId::Negate, {std::move(value)}),
        builtins, mathematics, angles, assumptions);
}

[[nodiscard]] Expr divide(
    Expr lhs,
    Expr rhs,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const mathematics::AssumptionSet& assumptions) {
    return simplify(call(builtins, BuiltinId::Divide, {std::move(lhs), std::move(rhs)}),
        builtins, mathematics, angles, assumptions);
}

[[nodiscard]] Expr unresolved(
    const Expr& expression,
    const expression::Symbol& variable,
    const Expr& point,
    LimitDirection direction,
    const evaluation::BuiltinRegistry& builtins) {
    std::vector<Expr> arguments{expression, Expr{variable}, point};
    if (direction == LimitDirection::Left)
        arguments.push_back(integer(-1));
    else if (direction == LimitDirection::Right)
        arguments.push_back(integer(1));
    return call(builtins, BuiltinId::Limit, std::move(arguments));
}

[[nodiscard]] bool isInfinity(const Expr& expression, const expression::Symbol& infinity) {
    return expression.isSymbol() && expression.asSymbol().sameIdentity(infinity);
}

[[nodiscard]] bool isUnaryFunctionOfVariable(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    BuiltinId id) {
    return isHead(expression, builtins, id)
        && expression.asCall().arguments.size() == 1
        && expression.asCall().arguments[0].isSymbol()
        && expression.asCall().arguments[0].asSymbol().sameIdentity(variable);
}

[[nodiscard]] bool isNegativeInfinity(
    const Expr& expression,
    const evaluation::BuiltinRegistry& builtins,
    const expression::Symbol& infinity) {
    return isHead(expression, builtins, BuiltinId::Negate)
        && expression.asCall().arguments.size() == 1
        && isInfinity(expression.asCall().arguments[0], infinity);
}

[[nodiscard]] Expr positiveInfinity(const expression::Symbol& infinity) {
    return Expr{infinity};
}

[[nodiscard]] Expr signedInfinity(
    int sign,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const expression::Symbol& infinity,
    const mathematics::AssumptionSet& assumptions) {
    if (sign >= 0)
        return positiveInfinity(infinity);
    return negate(Expr{infinity}, builtins, mathematics, angles, assumptions);
}

[[nodiscard]] bool hasAdditiveCombination(
    const Expr& expression, const evaluation::BuiltinRegistry& builtins);

[[nodiscard]] std::optional<std::size_t> localSeriesDivisionOrder(
    const Expr& expression,
    const expression::Symbol& variable,
    const Expr& point,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const mathematics::AssumptionSet& assumptions,
    std::size_t depth = 0);

[[nodiscard]] std::optional<Expr> localSeriesLimit(
    const Expr& expression,
    const expression::Symbol& variable,
    const Expr& point,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const mathematics::AssumptionSet& assumptions,
    LimitDirection direction,
    const expression::Symbol& infinity,
    std::size_t seriesOrder = 6,
    bool* incompatiblePoleDirection = nullptr) {
    if (seriesOrder != 0 && hasAdditiveCombination(expression, builtins)) {
        const auto divisionOrder = localSeriesDivisionOrder(expression, variable, point,
            builtins, mathematics, angles, assumptions);
        if (!divisionOrder || *divisionOrder > seriesOrder)
            return std::nullopt; // 打切った係数だけでは，商の極限を証明できない。
    }
    auto expanded = seriesExpression(
        expression, variable, point, seriesOrder,
        builtins, mathematics, angles, assumptions);
    if (!expanded) return std::nullopt;
    auto data = parseSeriesData(*expanded, builtins);
    if (!data || data->exponentDenominator == 0)
        return std::nullopt;

    for (std::size_t i = 0; i < data->coefficients.size(); ++i) {
        const std::int64_t exponentNumerator =
            data->minimumExponent + static_cast<std::int64_t>(i);
        const bool ordinaryNonZero = !isZero(data->coefficients[i]);
        bool logarithmicNonZero = false;
        for (const auto& layer : data->logarithmicCoefficients) {
            if (!isZero(layer[i])) {
                logarithmicNonZero = true;
                break;
            }
        }
        if (!ordinaryNonZero && !logarithmicNonZero)
            continue;
        if (exponentNumerator < 0) {
            if (logarithmicNonZero)
                return std::nullopt;
            const auto coefficient = expression::exact::realRational(data->coefficients[i]);
            if (!coefficient || coefficient->isZero())
                return std::nullopt;
            int sign = coefficient->numerator().isNegative() ? -1 : 1;
            if (direction != LimitDirection::Right) {
                // 主値の分数冪には，左側の分岐の証明を別途要する。
                if (exponentNumerator % data->exponentDenominator != 0) {
                    if (incompatiblePoleDirection) *incompatiblePoleDirection = true;
                    return std::nullopt;
                }
                const bool odd = (exponentNumerator / data->exponentDenominator) % 2 != 0;
                if (direction == LimitDirection::TwoSided && odd) {
                    if (incompatiblePoleDirection) *incompatiblePoleDirection = true;
                    return std::nullopt;
                }
                if (direction == LimitDirection::Left && odd)
                    sign = -sign;
            }
            return signedInfinity(sign, builtins, mathematics, angles, infinity, assumptions);
        }
        if (exponentNumerator == 0 && logarithmicNonZero)
            return std::nullopt;
        if (exponentNumerator == 0 && ordinaryNonZero)
            return fullSimplify(
                data->coefficients[i], builtins, mathematics, angles, assumptions);
        if (exponentNumerator > 0)
            return integer(0);
    }
    return integer(0);
}

[[nodiscard]] bool domainConditionsHold(
    const Expr& expression,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AssumptionSet& assumptions) {
    const auto conditions = mathematics::expressionDomainConditions(expression, builtins, mathematics);
    if (!conditions)
        return true;
    const mathematics::KnowledgeContext knowledge{builtins, mathematics, assumptions};
    for (const auto& predicate : conditions->predicates()) {
        if (knowledge.prove(predicate) == mathematics::TruthValue::False)
            return false;
    }
    return true;
}

[[nodiscard]] bool recoverableSpeculativeError(error::CalcErrorType type) {
    // Limit内部の点代入・Seriesは候補生成であり，特異点に当たっただけなら
    // 公開評価の失敗にせず別の証明経路へ回す。資源制限と内部不変条件は伝播する。
    switch (type) {
    case error::CalcErrorType::Domain:
    case error::CalcErrorType::Type:
    case error::CalcErrorType::Overflow:
    case error::CalcErrorType::Evaluation:
        return true;
    case error::CalcErrorType::Syntax:
    case error::CalcErrorType::Name:
    case error::CalcErrorType::Internal:
    case error::CalcErrorType::ResourceLimit:
        return false;
    }
    return false;
}

[[nodiscard]] bool gammaValuesKnownDefined(
    const Expr& expression,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const mathematics::AssumptionSet& assumptions) {
    if (!expression.isCall())
        return true;
    const auto* builtin = builtins.find(expression.asCall().head);
    if (!builtin || builtin->argumentEvaluation != evaluation::ArgumentEvaluation::All)
        return true; // 保持された本体は，このスカラー呼出しの値ではない。
    const auto& arguments = expression.asCall().arguments;
    const auto* function = mathematics.findFunction(expression.asCall().head);
    if (function && function->definednessRule == mathematics::FunctionDefinednessRule::GammaPoles) {
        if (arguments.size() != 1)
            return false;
        const Expr argument = simplify(arguments[0], builtins, mathematics, angles, assumptions);
        const mathematics::KnowledgeContext knowledge{builtins, mathematics, assumptions};
        if (!argument.isNumber()
            && knowledge.prove(mathematics::relation(
                mathematics::RelationKind::Greater, argument, integer(0)))
                != mathematics::TruthValue::True)
            return false;
        if (builtin->id == BuiltinId::LogGamma
            && knowledge.prove(mathematics::elementOf(argument, mathematics::NumericDomain::Real))
                != mathematics::TruthValue::True)
            return false;
        if (!domainConditionsHold(call(builtins, builtin->id, {argument}),
                builtins, mathematics, assumptions))
            return false;
    }
    for (const Expr& argument : arguments)
        if (!gammaValuesKnownDefined(argument, builtins, mathematics, angles, assumptions))
            return false;
    return true;
}

[[nodiscard]] bool constantGammaValuesKnownDefined(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const mathematics::AssumptionSet& assumptions) {
    if (!expression.isCall())
        return true;
    const auto* builtin = builtins.find(expression.asCall().head);
    if (!builtin || builtin->argumentEvaluation != evaluation::ArgumentEvaluation::All)
        return true;
    const auto* function = mathematics.findFunction(expression.asCall().head);
    if (function && function->definednessRule == mathematics::FunctionDefinednessRule::GammaPoles
        && !containsFreeLimitSymbol(expression, variable, builtins))
        return gammaValuesKnownDefined(expression, builtins, mathematics, angles, assumptions);
    for (const Expr& argument : expression.asCall().arguments)
        if (!constantGammaValuesKnownDefined(argument, variable,
                builtins, mathematics, angles, assumptions))
            return false;
    return true;
}

// 因子を相殺せず，定義域を広げずに，同じ穴あき領域上で入れ子の商を平坦化する。
// 級数計算が極のある分母を展開する代わりに，Gamma/Gammaの商の零点次数をまとめて判断できる。
[[nodiscard]] Expr flattenLocalQuotients(
    const Expr& expression,
    const evaluation::BuiltinRegistry& builtins,
    std::size_t depth = 0) {
    if (!expression.isCall() || depth > maximumLimitDepth)
        return expression;
    const auto* builtin = builtins.find(expression.asCall().head);
    if (!builtin || builtin->argumentEvaluation != evaluation::ArgumentEvaluation::All)
        return expression;
    std::vector<Expr> arguments;
    for (const Expr& argument : expression.asCall().arguments)
        arguments.push_back(flattenLocalQuotients(argument, builtins, depth + 1));
    if (builtin->id != BuiltinId::Multiply && builtin->id != BuiltinId::Divide)
        return Expr::rebuildCall(expression.asCall(), std::move(arguments));
    if (builtin->id == BuiltinId::Divide && arguments.size() != 2)
        return Expr::rebuildCall(expression.asCall(), std::move(arguments));

    std::vector<Expr> numerators;
    std::vector<Expr> denominators;
    for (std::size_t i = 0; i < arguments.size(); ++i) {
        const bool inverted = builtin->id == BuiltinId::Divide && i == 1;
        auto& top = inverted ? denominators : numerators;
        auto& bottom = inverted ? numerators : denominators;
        if (isHead(arguments[i], builtins, BuiltinId::Divide)
            && arguments[i].asCall().arguments.size() == 2) {
            top.push_back(arguments[i].asCall().arguments[0]);
            bottom.push_back(arguments[i].asCall().arguments[1]);
        }
        else
            top.push_back(arguments[i]);
    }
    const auto product = [&](std::vector<Expr> factors) {
        if (factors.empty()) return integer(1);
        if (factors.size() == 1) return factors.front();
        return call(builtins, BuiltinId::Multiply, std::move(factors));
    };
    Expr numerator = product(std::move(numerators));
    if (denominators.empty())
        return numerator;
    return call(builtins, BuiltinId::Divide,
        {std::move(numerator), product(std::move(denominators))});
}

[[nodiscard]] bool hasAdditiveCombination(
    const Expr& expression,
    const evaluation::BuiltinRegistry& builtins) {
    if (!expression.isCall()) return false;
    const auto* builtin = builtins.find(expression.asCall().head);
    if (!builtin) return false;
    if (builtin->id == BuiltinId::Gamma || builtin->id == BuiltinId::Digamma
        || builtin->id == BuiltinId::Trigamma)
        return false;
    if (builtin->id == BuiltinId::Add || builtin->id == BuiltinId::Subtract)
        return true;
    for (const Expr& argument : expression.asCall().arguments)
        if (hasAdditiveCombination(argument, builtins))
            return true;
    return false;
}

// 有理型函数のこれらの漸化式は，元の穴あき領域上での恒等式である。
// 証明できた整数の極だけを正則な中心1へ移す。LogGammaの対数は分岐に依存するため，
// ここでは書き換えない。
[[nodiscard]] Expr regularizeGammaPoles(
    const Expr& expression,
    const expression::Symbol& variable,
    const Expr& point,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const mathematics::AssumptionSet& assumptions,
    std::size_t depth = 0) {
    if (!expression.isCall() || depth > maximumLimitDepth)
        return expression;
    const auto* definition = builtins.find(expression.asCall().head);
    if (!definition || definition->argumentEvaluation != evaluation::ArgumentEvaluation::All)
        return expression;
    const auto& source = expression.asCall();
    std::vector<Expr> arguments;
    arguments.reserve(source.arguments.size());
    for (const Expr& argument : source.arguments)
        arguments.push_back(regularizeGammaPoles(argument, variable, point,
            builtins, mathematics, angles, assumptions, depth + 1));
    Expr result = Expr::rebuildCall(source, arguments);
    if ((definition->id != BuiltinId::Gamma && definition->id != BuiltinId::Digamma
            && definition->id != BuiltinId::Trigamma)
        || arguments.size() != 1 || !containsFreeLimitSymbol(arguments[0], variable, builtins))
        return result;
    const auto atPoint = substituteLimitFreeSymbol(arguments[0], variable, point, builtins);
    if (!atPoint)
        return result;
    const Expr center = simplify(*atPoint, builtins, mathematics, angles, assumptions);
    const auto value = expression::exact::realRational(center);
    if (!value || !value->isInteger() || value->numerator().isPositive())
        return result;
    const auto pole = numeric::tryToUint64(-value->numerator());
    // 既存のGammaの局所級数の規模を共有し，大きい移動量は保持する。
    constexpr std::uint64_t maximumShift = 256;
    if (!pole || *pole >= maximumShift)
        return result;
    const Expr shifted = simplify(call(builtins, BuiltinId::Add,
        {arguments[0], integer(static_cast<std::int64_t>(*pole + 1))}),
        builtins, mathematics, angles, assumptions);
    Expr regular = call(builtins, definition->id, {shifted});
    std::vector<Expr> factors;
    factors.reserve(static_cast<std::size_t>(*pole + 1));
    for (std::uint64_t j = 0; j <= *pole; ++j) {
        evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::EvaluationStep);
        Expr factor = simplify(call(builtins, BuiltinId::Add,
            {arguments[0], integer(static_cast<std::int64_t>(j))}),
            builtins, mathematics, angles, assumptions);
        if (definition->id != BuiltinId::Gamma) {
            if (definition->id == BuiltinId::Trigamma)
                factor = call(builtins, BuiltinId::Power, {factor, integer(2)});
            factor = call(builtins, BuiltinId::Divide, {integer(1), factor});
            if (definition->id == BuiltinId::Digamma)
                factor = call(builtins, BuiltinId::Negate, {factor});
        }
        factors.push_back(std::move(factor));
    }
    if (definition->id == BuiltinId::Gamma)
        return call(builtins, BuiltinId::Divide, {regular,
            call(builtins, BuiltinId::Multiply, std::move(factors))});
    factors.insert(factors.begin(), std::move(regular));
    return call(builtins, BuiltinId::Add, std::move(factors));
}

[[nodiscard]] bool hasUnknownVariableCall(const Expr& value, const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins) {
    if (!value.isCall()) return false;
    const auto& source = value.asCall();
    if (!builtins.find(source.head)) return containsFreeLimitSymbol(value, variable, builtins);
    return std::any_of(source.arguments.begin(), source.arguments.end(),
        [&](const Expr& argument) { return hasUnknownVariableCall(argument, variable, builtins); });
}

[[nodiscard]] std::optional<Expr> substitutedLimitCandidate(
    const Expr& expression,
    const expression::Symbol& variable,
    const Expr& point,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const mathematics::AssumptionSet& assumptions) {
    if (hasUnknownVariableCall(expression, variable, builtins)) return std::nullopt;
    try {
        auto substituted = substituteLimitFreeSymbol(
            expression, variable, point, builtins);
        if (!substituted
            || !gammaValuesKnownDefined(*substituted, builtins, mathematics, angles, assumptions)
            || !domainConditionsHold(*substituted, builtins, mathematics, assumptions))
            return std::nullopt;
        return simplify(
            std::move(*substituted), builtins, mathematics, angles, assumptions);
    }
    catch (const error::CalcError& exception) {
        if (!recoverableSpeculativeError(exception.type()))
            throw;
        return std::nullopt;
    }
}

struct LocalPolynomialBehavior final {
    std::size_t zeroOrder = 0;
    Rational leading{};
};

[[nodiscard]] std::optional<LocalPolynomialBehavior> localBehavior(
    RationalPolynomial polynomial,
    const Rational& point) {
    if (polynomial.isZero())
        return std::nullopt;

    std::size_t order = 0;
    while (evaluatePolynomial(polynomial, point).isZero()) {
        const auto quotient = divideByLinearFactor(polynomial, point);
        if (!quotient)
            return std::nullopt;
        polynomial = *quotient;
        ++order;
    }
    return LocalPolynomialBehavior{order, evaluatePolynomial(polynomial, point)};
}

[[nodiscard]] std::optional<std::size_t> localSeriesDivisionOrder(
    const Expr& expression,
    const expression::Symbol& variable,
    const Expr& point,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const mathematics::AssumptionSet& assumptions,
    std::size_t depth) {
    constexpr std::size_t maximumOrder = 6;
    if (depth > maximumLimitDepth) return std::nullopt;
    if (!expression.isCall()) return 0;
    const auto* builtin = builtins.find(expression.asCall().head);
    if (!builtin || builtin->argumentEvaluation != evaluation::ArgumentEvaluation::All)
        return std::nullopt;
    if (builtin->id == BuiltinId::Gamma || builtin->id == BuiltinId::LogGamma
        || builtin->id == BuiltinId::Digamma || builtin->id == BuiltinId::Trigamma)
        return 0;

    const auto& arguments = expression.asCall().arguments;
    const Expr* denominator = nullptr;
    std::uint64_t multiplicity = 1;
    if (builtin->id == BuiltinId::Divide && arguments.size() == 2)
        denominator = &arguments[1];
    if (builtin->id == BuiltinId::Power && arguments.size() == 2) {
        const auto exponent = expression::exact::realRational(arguments[1]);
        if (exponent && exponent->isInteger() && exponent->numerator().isNegative()) {
            const auto count = numeric::tryToUint64(-exponent->numerator());
            if (!count) return std::nullopt;
            multiplicity = *count;
            denominator = &arguments[0];
        }
    }
    std::size_t order = 0;
    if (denominator && containsFreeLimitSymbol(*denominator, variable, builtins)) {
        std::optional<std::size_t> zeroOrder;
        const auto center = expression::exact::realRational(point);
        const auto polynomial = toRationalPolynomial(*denominator, variable, builtins, {256, 2048});
        if (center && polynomial) {
            if (const auto behavior = localBehavior(*polynomial, *center))
                zeroOrder = behavior->zeroOrder;
        }
        else if (auto expanded = seriesExpression(*denominator, variable, point,
                     maximumOrder, builtins, mathematics, angles, assumptions)) {
            if (const auto data = parseSeriesData(*expanded, builtins);
                data && data->exponentDenominator != 0 && data->logarithmicCoefficients.empty()) {
                const mathematics::KnowledgeContext knowledge{builtins, mathematics, assumptions};
                for (std::size_t i = 0; i < data->coefficients.size(); ++i) {
                    if (isZero(data->coefficients[i])) continue;
                    if (knowledge.prove(mathematics::relation(mathematics::RelationKind::NotEqual,
                            data->coefficients[i], integer(0))) != mathematics::TruthValue::True)
                        break;
                    const std::int64_t exponent = data->minimumExponent + static_cast<std::int64_t>(i);
                    zeroOrder = exponent <= 0 ? 0
                        : static_cast<std::size_t>((exponent + data->exponentDenominator - 1)
                            / data->exponentDenominator);
                    break;
                }
            }
        }
        if (!zeroOrder) return std::nullopt;
        if (*zeroOrder > maximumOrder || (*zeroOrder != 0 && multiplicity > maximumOrder / *zeroOrder))
            return maximumOrder + 1;
        order = *zeroOrder * static_cast<std::size_t>(multiplicity);
    }
    for (const Expr& argument : arguments) {
        const auto childOrder = localSeriesDivisionOrder(argument, variable, point,
            builtins, mathematics, angles, assumptions, depth + 1);
        if (!childOrder) return std::nullopt;
        if (*childOrder > maximumOrder - order) return maximumOrder + 1;
        order += *childOrder;
    }
    return order;
}

[[nodiscard]] int rationalSign(const Rational& value) {
    if (value.isZero()) return 0;
    return value.numerator().isNegative() ? -1 : 1;
}

[[nodiscard]] std::optional<Expr> rationalFunctionFiniteLimit(
    const Expr& expression,
    const expression::Symbol& variable,
    const Rational& point,
    LimitDirection direction,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const expression::Symbol& infinity,
    const mathematics::AssumptionSet& assumptions) {
    Expr numerator = expression;
    Expr denominator = integer(1);
    if (isHead(expression, builtins, BuiltinId::Divide)
        && expression.asCall().arguments.size() == 2) {
        numerator = expression.asCall().arguments[0];
        denominator = expression.asCall().arguments[1];
    }

    const auto np = toRationalPolynomial(numerator, variable, builtins, {256, 2048});
    const auto dp = toRationalPolynomial(denominator, variable, builtins, {256, 2048});
    if (!np || !dp || dp->isZero())
        return std::nullopt;

    const auto nb = localBehavior(*np, point);
    const auto db = localBehavior(*dp, point);
    if (!nb || !db)
        return std::nullopt;

    if (nb->zeroOrder > db->zeroOrder)
        return integer(0);

    if (nb->zeroOrder == db->zeroOrder)
        return rational(nb->leading / db->leading);

    const std::size_t poleOrder = db->zeroOrder - nb->zeroOrder;
    int sign = rationalSign(nb->leading / db->leading);
    if (direction == LimitDirection::TwoSided && (poleOrder % 2) != 0)
        return std::nullopt;
    if (direction == LimitDirection::Left && (poleOrder % 2) != 0)
        sign = -sign;
    return signedInfinity(sign, builtins, mathematics, angles, infinity, assumptions);
}

[[nodiscard]] bool isRationalExpressionCandidate(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins) {
    if (sameVariable(expression, variable))
        return true;
    if (expression::exact::realRational(expression))
        return true;
    if (!expression.isCall())
        return false;
    const auto* definition = builtins.find(expression.asCall().head);
    if (!definition)
        return false;
    const auto& arguments = expression.asCall().arguments;
    switch (definition->id) {
    case BuiltinId::Negate:
        return arguments.size() == 1
            && isRationalExpressionCandidate(arguments[0], variable, builtins);
    case BuiltinId::Add:
    case BuiltinId::Subtract:
    case BuiltinId::Multiply:
    case BuiltinId::Divide:
        if (arguments.empty()) return false;
        for (const Expr& argument : arguments)
            if (!isRationalExpressionCandidate(argument, variable, builtins))
                return false;
        return true;
    case BuiltinId::Power:
        if (arguments.size() != 2
            || !isRationalExpressionCandidate(arguments[0], variable, builtins))
            return false;
        if (const auto exponent = expression::exact::realRational(arguments[1]))
            return exponent->isInteger();
        return false;
    default:
        return false;
    }
}

[[nodiscard]] std::optional<Expr> rationalFunctionInfiniteLimit(
    const Expr& expression,
    const expression::Symbol& variable,
    bool negativeInfinityPoint,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const expression::Symbol& infinity,
    const mathematics::AssumptionSet& assumptions) {
    // 1 + 1/x のようにAST上で単一Divideになっていない有理式も，
    // 既存のexact rational normalizerで通分してから最高次項を比較する。
    // limit専用に別の通分算法を持たず，積分器と同じ正規形を共有する。
    Expr normalized = expression;
    if (isRationalExpressionCandidate(expression, variable, builtins)) {
        if (auto rationalized = normalizeRationalExpression(
                expression, variable, builtins, mathematics, angles))
            normalized = std::move(*rationalized);
    }

    Expr numerator = normalized;
    Expr denominator = integer(1);
    if (isHead(normalized, builtins, BuiltinId::Divide)
        && normalized.asCall().arguments.size() == 2) {
        numerator = normalized.asCall().arguments[0];
        denominator = normalized.asCall().arguments[1];
    }

    const auto np = toRationalPolynomial(numerator, variable, builtins, {256, 2048});
    const auto dp = toRationalPolynomial(denominator, variable, builtins, {256, 2048});
    if (!np || !dp || np->isZero() || dp->isZero())
        return std::nullopt;

    if (np->degree() < dp->degree())
        return integer(0);

    const Rational ratio = np->coefficient(np->degree()) / dp->coefficient(dp->degree());
    if (np->degree() == dp->degree())
        return rational(ratio);

    const std::size_t degreeDifference = np->degree() - dp->degree();
    int sign = rationalSign(ratio);
    if (negativeInfinityPoint && (degreeDifference % 2) != 0)
        sign = -sign;
    return signedInfinity(sign, builtins, mathematics, angles, infinity, assumptions);
}

[[nodiscard]] std::optional<Expr> quadraticRadicalInfiniteLimit(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const expression::Symbol& infinity) {
    if (!isHead(expression, builtins, BuiltinId::Sqrt)
        || expression.asCall().arguments.size() != 1)
        return std::nullopt;
    const auto polynomial = toRationalPolynomial(
        expression.asCall().arguments[0], variable, builtins, {2, 16});
    if (!polynomial || polynomial->degree() != 2
        || rationalSign(polynomial->coefficient(2)) <= 0)
        return std::nullopt;
    // 正の二次先頭係数ならP(x)>0が十分遠方で保証され，principal sqrtは
    // ±Infinityの双方で非負の大きさInfinityへ発散する。
    return Expr{infinity};
}

[[nodiscard]] std::optional<Expr> quadraticRadicalRatioInfiniteLimit(
    const Expr& expression,
    const expression::Symbol& variable,
    bool negativeInfinityPoint,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const mathematics::AssumptionSet& assumptions) {
    if (!isHead(expression, builtins, BuiltinId::Divide)
        || expression.asCall().arguments.size() != 2)
        return std::nullopt;
    const auto& arguments = expression.asCall().arguments;

    const auto quadraticRadicand = [&](const Expr& candidate)
        -> std::optional<RationalPolynomial> {
        if (!isHead(candidate, builtins, BuiltinId::Sqrt)
            || candidate.asCall().arguments.size() != 1)
            return std::nullopt;
        auto polynomial = toRationalPolynomial(
            candidate.asCall().arguments[0], variable, builtins, {2, 16});
        if (!polynomial || polynomial->degree() != 2
            || rationalSign(polynomial->coefficient(2)) <= 0)
            return std::nullopt;
        return polynomial;
    };

    bool radicalInNumerator = false;
    std::optional<RationalPolynomial> quadratic = quadraticRadicand(arguments[0]);
    std::optional<RationalPolynomial> affine;
    if (quadratic) {
        radicalInNumerator = true;
        affine = toRationalPolynomial(arguments[1], variable, builtins, {1, 8});
    }
    else {
        quadratic = quadraticRadicand(arguments[1]);
        if (quadratic)
            affine = toRationalPolynomial(arguments[0], variable, builtins, {1, 8});
    }
    if (!quadratic || !affine || affine->degree() != 1
        || affine->coefficient(1).isZero())
        return std::nullopt;

    Expr leadingRoot = simplify(
        call(builtins, BuiltinId::Sqrt,
            {rational(quadratic->coefficient(2))}),
        builtins, mathematics, angles, assumptions);
    Expr result = radicalInNumerator
        ? divide(
            std::move(leadingRoot), rational(affine->coefficient(1)),
            builtins, mathematics, angles, assumptions)
        : divide(
            rational(affine->coefficient(1)), std::move(leadingRoot),
            builtins, mathematics, angles, assumptions);
    if (negativeInfinityPoint)
        result = negate(
            std::move(result), builtins, mathematics, angles, assumptions);
    return fullSimplify(
        std::move(result), builtins, mathematics, angles, assumptions);
}

[[nodiscard]] Expr imaginaryPi(
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const mathematics::AssumptionSet& assumptions) {
    const auto* pi = mathematics.findConstant(mathematics::ConstantId::Pi);
    Expr imaginaryUnit{Number::complex(
        numeric::RealNumber{BigInt{0}}, numeric::RealNumber{BigInt{1}})};
    return simplify(call(builtins, BuiltinId::Multiply, {
        std::move(imaginaryUnit), Expr{pi->symbol}}),
        builtins, mathematics, angles, assumptions);
}

[[nodiscard]] Expr inverseHalfTurn(
    bool negative,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const mathematics::AssumptionSet& assumptions) {
    Expr value = [&]() -> Expr {
        switch (angles.defaultUnit()) {
        case mathematics::AngleUnit::Degree:
            return integer(90);
        case mathematics::AngleUnit::Gradian:
            return integer(100);
        case mathematics::AngleUnit::Radian: {
            const auto* pi = mathematics.findConstant(mathematics::ConstantId::Pi);
            return divide(Expr{pi->symbol}, integer(2),
                builtins, mathematics, angles, assumptions);
        }
        }
        return integer(0);
    }();
    return negative
        ? negate(std::move(value), builtins, mathematics, angles, assumptions)
        : value;
}

[[nodiscard]] std::optional<Rational> affineSlopeAtInfinity(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins) {
    const auto polynomial = toRationalPolynomial(expression, variable, builtins, {1, 4});
    if (!polynomial || polynomial->degree() != 1)
        return std::nullopt;
    return polynomial->coefficient(1);
}

[[nodiscard]] std::optional<int> polynomialSignAtInfinity(
    const Expr& expression,
    const expression::Symbol& variable,
    bool negativeInfinityPoint,
    const evaluation::BuiltinRegistry& builtins) {
    const auto polynomial = toRationalPolynomial(
        expression, variable, builtins, {256, 2048});
    if (!polynomial || polynomial->isZero() || polynomial->degree() == 0)
        return std::nullopt;
    int sign = rationalSign(polynomial->coefficient(polynomial->degree()));
    if (negativeInfinityPoint && (polynomial->degree() % 2) != 0)
        sign = -sign;
    return sign;
}


[[nodiscard]] bool isExactRealRationalFunction(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins);

[[nodiscard]] bool isSignedInfinity(
    const Expr& expression,
    const evaluation::BuiltinRegistry& builtins,
    const expression::Symbol& infinity) {
    return isInfinity(expression, infinity)
        || isNegativeInfinity(expression, builtins, infinity);
}

[[nodiscard]] bool isNamedLimitSentinel(
    const Expr& expression,
    const expression::Symbol* symbol) {
    return symbol && expression.isSymbol()
        && expression.asSymbol().sameIdentity(*symbol);
}

[[nodiscard]] bool isExceptionalLimitValue(
    const Expr& expression,
    const expression::Symbol* complexInfinity,
    const expression::Symbol* indeterminate) {
    return isNamedLimitSentinel(expression, complexInfinity)
        || isNamedLimitSentinel(expression, indeterminate);
}

[[nodiscard]] bool containsLimitSentinel(
    const Expr& expression,
    const evaluation::BuiltinRegistry& builtins,
    const expression::Symbol& infinity,
    const expression::Symbol* complexInfinity,
    const expression::Symbol* indeterminate) {
    if (isSignedInfinity(expression, builtins, infinity)
        || isExceptionalLimitValue(expression, complexInfinity, indeterminate))
        return true;
    if (expression.isCall()) {
        for (const Expr& argument : expression.asCall().arguments) {
            if (containsLimitSentinel(
                    argument, builtins, infinity, complexInfinity, indeterminate))
                return true;
        }
    }
    if (expression.isArray()) {
        const auto& array = expression.asArray();
        for (std::size_t i = 0; i < array.size(); ++i) {
            if (containsLimitSentinel(
                    array.element(i), builtins, infinity, complexInfinity, indeterminate))
                return true;
        }
    }
    if (expression.isList()) {
        for (const Expr& element : expression.asList().elements) {
            if (containsLimitSentinel(
                    element, builtins, infinity, complexInfinity, indeterminate))
                return true;
        }
    }
    return false;
}

[[nodiscard]] bool isExactOne(const Expr& expression) {
    const auto value = expression::exact::realRational(expression);
    return value && *value == Rational{BigInt{1}};
}

[[nodiscard]] std::optional<Expr> infinitySeriesLimit(
    const Expr& expression,
    const expression::Symbol& variable,
    bool negativeInfinityPoint,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const expression::Symbol& infinity,
    const mathematics::AssumptionSet& assumptions) {
    Expr prepared = expression;
    if (negativeInfinityPoint) {
        Expr reflectedVariable = simplify(
            call(builtins, BuiltinId::Negate, {Expr{variable}}),
            builtins, mathematics, angles, assumptions);
        auto reflected = substituteLimitFreeSymbol(
            expression, variable, reflectedVariable, builtins);
        if (!reflected)
            return std::nullopt;
        prepared = simplify(
            std::move(*reflected), builtins, mathematics, angles, assumptions);
    }

    constexpr std::size_t kSeriesOrder = 6;
    auto expanded = seriesExpression(
        prepared, variable, Expr{infinity}, kSeriesOrder,
        builtins, mathematics, angles, assumptions);
    if (!expanded) return std::nullopt;
    auto data = parseSeriesData(*expanded, builtins);
    if (!data || data->exponentDenominator == 0)
        return std::nullopt;

    for (std::size_t i = 0; i < data->coefficients.size(); ++i) {
        const std::int64_t exponentNumerator =
            data->minimumExponent + static_cast<std::int64_t>(i);
        const bool ordinaryNonZero = !isZero(data->coefficients[i]);
        bool logarithmicNonZero = false;
        for (const auto& layer : data->logarithmicCoefficients) {
            if (i < layer.size() && !isZero(layer[i])) {
                logarithmicNonZero = true;
                break;
            }
        }
        if (!ordinaryNonZero && !logarithmicNonZero)
            continue;

        // t=1/x -> 0+なので，負次数は無限大へ発散する。
        // log層が同じ先頭次数にある場合は符号解析が必要になるため保守的に未解決とする。
        if (exponentNumerator < 0) {
            if (logarithmicNonZero)
                return std::nullopt;
            const auto coefficient = expression::exact::realRational(data->coefficients[i]);
            if (!coefficient || coefficient->isZero())
                return std::nullopt;
            return signedInfinity(
                rationalSign(*coefficient),
                builtins, mathematics, angles, infinity, assumptions);
        }
        if (exponentNumerator == 0 && logarithmicNonZero)
            return std::nullopt;
        if (exponentNumerator == 0 && ordinaryNonZero)
            return fullSimplify(
                data->coefficients[i], builtins, mathematics, angles, assumptions);
        if (exponentNumerator > 0)
            return integer(0);
    }
    return integer(0);
}

[[nodiscard]] bool isOscillatoryPeriodicBuiltin(BuiltinId id) {
    return id == BuiltinId::Sin || id == BuiltinId::Cos || id == BuiltinId::Tan;
}

[[nodiscard]] bool isExactRealRationalFunction(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins) {
    if (isHead(expression, builtins, BuiltinId::Divide)
        && expression.asCall().arguments.size() == 2) {
        const auto numerator = toRationalPolynomial(
            expression.asCall().arguments[0], variable, builtins, {256, 2048});
        const auto denominator = toRationalPolynomial(
            expression.asCall().arguments[1], variable, builtins, {256, 2048});
        return numerator && denominator && !denominator->isZero();
    }
    return toRationalPolynomial(expression, variable, builtins, {256, 2048}).has_value();
}

[[nodiscard]] std::optional<Expr> reduceExponentiallyScaledRationalProductAtInfinity(
    const Expr& expression,
    const expression::Symbol& variable,
    bool negativeInfinityPoint,
    const evaluation::BuiltinRegistry& builtins) {
    if (!isHead(expression, builtins, BuiltinId::Multiply))
        return std::nullopt;

    std::vector<Expr> exponents;
    std::vector<Expr> rationalFactors;
    for (const Expr& factor : expression.asCall().arguments) {
        if (isHead(factor, builtins, BuiltinId::Exp)
            && factor.asCall().arguments.size() == 1) {
            exponents.push_back(factor.asCall().arguments[0]);
            continue;
        }
        // exp(q(x))の減衰は任意のexact実有理函数より速い。分母も
        // 非零多項式と証明できるものだけを許し，函数係数や近似値へは広げない。
        if (!isExactRealRationalFunction(factor, variable, builtins))
            return std::nullopt;
        rationalFactors.push_back(factor);
    }
    if (exponents.empty())
        return std::nullopt;

    const std::size_t exponentCount = exponents.size();
    Expr combinedExponent = exponentCount == 1
        ? exponents.front()
        : call(builtins, BuiltinId::Add, std::move(exponents));
    const auto sign = polynomialSignAtInfinity(
        combinedExponent, variable, negativeInfinityPoint, builtins);
    if (sign && *sign < 0)
        return integer(0);

    // exp(p)exp(q)=exp(p+q)はbranch条件のないentire函数恒等式である。
    // 指数の変数依存性がexactに相殺した場合は，0*Infinityという人工的な
    // 不定形を避け，残る有理函数（および定数exp）だけを再度limitへ渡す。
    if (exponentCount < 2)
        return std::nullopt;
    const auto exponentPolynomial = toRationalPolynomial(
        combinedExponent, variable, builtins, {256, 2048});
    if (!exponentPolynomial || exponentPolynomial->degree() != 0)
        return std::nullopt;
    if (!exponentPolynomial->coefficient(0).isZero())
        rationalFactors.push_back(call(builtins, BuiltinId::Exp, {
            Expr{Number{exponentPolynomial->coefficient(0)}}}));
    if (rationalFactors.empty())
        return integer(1);
    if (rationalFactors.size() == 1)
        return rationalFactors.front();
    return call(builtins, BuiltinId::Multiply, std::move(rationalFactors));
}

// 正の実半軸でexp(P(x)) x^p log(x)^qの先頭成長をexactに比較する。
// 先頭係数の相殺，未知の枝，未確認のGamma尺度では既存kernelへ戻す。
class InfiniteGrowthProof final {
    struct GammaFactor final {Rational slope,shift,weight;};
    struct Leading final {
        Expr coefficient=integer(1);std::vector<Expr> exponential;
        Rational power{},logPower{};std::vector<GammaFactor> gamma;bool boundedOnly=false;
    };
public:
    InfiniteGrowthProof(const expression::Symbol& variable,const evaluation::BuiltinRegistry& builtins,
        const mathematics::MathRegistry& mathematics,const mathematics::AngleSemantics& angles,
        const mathematics::AssumptionSet& assumptions)
        :variable_(variable),b_(builtins),m_(mathematics),a_(angles),assumptions_(assumptions) {
        assumptions_.add(mathematics::elementOf(Expr{variable_},mathematics::NumericDomain::Real));
        assumptions_.add(mathematics::relation(mathematics::RelationKind::Greater,Expr{variable_},integer(0)));
    }
    std::optional<Expr> limit(const Expr& source,const expression::Symbol& infinity) {
        auto value=parse(source,0);if (!value || !finishGamma(*value)) return std::nullopt;
        const auto exponentialOrder=exponentialSign(value->exponential);if (!exponentialOrder) return std::nullopt;
        const int order=*exponentialOrder!=0 ? *exponentialOrder:!value->power.isZero() ? rationalSign(value->power):rationalSign(value->logPower);
        if (order<0) return integer(0);
        if (value->boundedOnly) return std::nullopt;
        if (order==0) return normalized(value->coefficient);
        const auto coefficientSign=sign(value->coefficient);if (!coefficientSign || *coefficientSign==0) return std::nullopt;
        return *coefficientSign>0 ? Expr{infinity}:op(BuiltinId::Negate,{Expr{infinity}});
    }
private:
    Expr normalized(const Expr& value) const {return simplify(value,b_,m_,a_,assumptions_);}
    Expr op(BuiltinId id,std::vector<Expr> args) const {
        if (id==BuiltinId::Power && args.size()==2 && !containsFreeLimitSymbol(args[0],variable_,b_) && !containsFreeLimitSymbol(args[1],variable_,b_))
            return normalized(builtins::evaluatePower(args,b_,m_));
        return normalized(call(b_,id,std::move(args)));
    }
    std::optional<int> sign(const Expr& value) const {
        const auto prepared=normalized(value);if (const auto r=expression::exact::realRational(prepared)) return rationalSign(*r);
        const mathematics::KnowledgeContext knowledge{b_,m_,assumptions_};
        if (!domainConditionsHold(prepared,b_,m_,assumptions_) || !knowledge.facts(prepared).isProvablyReal()) return std::nullopt;
        if (knowledge.prove(mathematics::relation(mathematics::RelationKind::Greater,prepared,integer(0)))==mathematics::TruthValue::True) return 1;
        if (knowledge.prove(mathematics::relation(mathematics::RelationKind::Less,prepared,integer(0)))==mathematics::TruthValue::True) return -1;
        return std::nullopt;
    }
    std::optional<int> exponentialSign(const std::vector<Expr>& value) const {
        for (std::size_t j=value.size();j>1;--j) {const auto current=sign(value[j-1]);if (!current) return std::nullopt;if (*current) return current;}
        return 0;
    }
    bool finishGamma(Leading& value) const {
        // 同じ正の尺度ごとに個数が釣り合うGamma比だけをDLMF 5.11.12で処理する。
        while (!value.gamma.empty()) {
            const auto slope=value.gamma.back().slope;Rational balance{},shift{};
            for (auto i=value.gamma.begin();i!=value.gamma.end();) {
                if (i->slope!=slope) {++i;continue;}balance+=i->weight;shift+=i->weight*i->shift;i=value.gamma.erase(i);
            }
            if (!balance.isZero()) return false;
            value.power+=shift;
            if (slope!=Rational{BigInt{1}} && !shift.isZero()) value.coefficient=op(BuiltinId::Multiply,{value.coefficient,op(BuiltinId::Power,{rational(slope),rational(shift)})});
        }
        return true;
    }
    bool combine(Leading& lhs,Leading rhs,const Rational& weight) const {
        const auto rhsSign=sign(rhs.coefficient);if (!rhsSign || (*rhsSign==0 && weight.numerator().isNegative())) return false;
        if (rhs.boundedOnly && weight!=Rational{BigInt{1}}) return false;
        if (!weight.isInteger() && *rhsSign<=0) return false;
        if (weight==Rational{BigInt{1}}) lhs.coefficient=op(BuiltinId::Multiply,{lhs.coefficient,rhs.coefficient});
        else if (weight==Rational{BigInt{-1}}) lhs.coefficient=op(BuiltinId::Divide,{lhs.coefficient,rhs.coefficient});
        else lhs.coefficient=op(BuiltinId::Multiply,{lhs.coefficient,op(BuiltinId::Power,{rhs.coefficient,rational(weight)})});
        lhs.exponential.resize(std::max(lhs.exponential.size(),rhs.exponential.size()),integer(0));
        for (std::size_t i=1;i<rhs.exponential.size();++i) lhs.exponential[i]=op(BuiltinId::Add,{lhs.exponential[i],op(BuiltinId::Multiply,{rational(weight),rhs.exponential[i]})});
        lhs.power+=rhs.power*weight;lhs.logPower+=rhs.logPower*weight;
        for (auto& factor:rhs.gamma) {factor.weight*=weight;lhs.gamma.push_back(factor);}lhs.boundedOnly|=rhs.boundedOnly;return true;
    }
    std::optional<int> compare(const Leading& lhs,const Leading& rhs) const {
        std::vector<Expr> difference(std::max(lhs.exponential.size(),rhs.exponential.size()),integer(0));
        for (std::size_t i=1;i<difference.size();++i) difference[i]=op(BuiltinId::Subtract,{i<lhs.exponential.size() ? lhs.exponential[i]:integer(0),i<rhs.exponential.size() ? rhs.exponential[i]:integer(0)});
        const auto order=exponentialSign(difference);if (!order || *order) return order;
        if (lhs.power!=rhs.power) return lhs.power>rhs.power ? 1:-1;
        return lhs.logPower==rhs.logPower ? 0:lhs.logPower>rhs.logPower ? 1:-1;
    }
    std::optional<Leading> gamma(const Expr& arg) const {
        const auto affine=toRationalPolynomial(arg,variable_,b_,{1,128});
        if (!affine || affine->degree()!=1 || rationalSign(affine->coefficient(1))<=0) return std::nullopt;
        Leading value;value.gamma.push_back({affine->coefficient(1),affine->coefficient(0),Rational{BigInt{1}}});return value;
    }
    std::optional<Leading> exponential(const Expr& arg) const {
        const auto polynomial=toExpressionPolynomial(arg,variable_,b_,m_,a_,{256,1024});if (!polynomial) return std::nullopt;
        for (const auto& coefficient:polynomial->coefficients()) if (containsFreeLimitSymbol(coefficient,variable_,b_) || !sign(coefficient)) return std::nullopt;
        Leading value;value.coefficient=op(BuiltinId::Exp,{polynomial->coefficient(0)});
        value.exponential.assign(polynomial->coefficients().begin(),polynomial->coefficients().end());value.exponential[0]=integer(0);return value;
    }
    std::optional<Leading> parse(const Expr& source,std::size_t depth) {
        if (++nodes_>2048 || depth>32) return std::nullopt;
        evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::EvaluationStep);
        if (!containsFreeLimitSymbol(source,variable_,b_)) {
            if (source.isNumber() && !expression::exact::realRational(source)) return std::nullopt;
            if (!domainConditionsHold(source,b_,m_,assumptions_) || !gammaValuesKnownDefined(source,b_,m_,a_,assumptions_) || !sign(source)) return std::nullopt;
            Leading value;value.coefficient=source;return value;
        }
        if (sameVariable(source,variable_)) {Leading value;value.power=Rational{BigInt{1}};return value;}
        if (!source.isCall()) return std::nullopt;
        const auto* definition=b_.find(source.asCall().head);if (!definition) return std::nullopt;const auto& args=source.asCall().arguments;
        if (definition->id==BuiltinId::Add || definition->id==BuiltinId::Subtract) {
            std::optional<Leading> result;
            for (std::size_t i=0;i<args.size();++i) {
                auto next=parse(args[i],depth+1);if (!next || !finishGamma(*next)) return std::nullopt;
                if (definition->id==BuiltinId::Subtract && i>0) next->coefficient=op(BuiltinId::Negate,{next->coefficient});
                if (isZero(next->coefficient)) continue;
                if (!result) {result=std::move(next);continue;}
                const auto order=compare(*result,*next);if (!order) return std::nullopt;
                if (*order<0) result=std::move(next);
                else if (*order==0) {
                    if (result->boundedOnly || next->boundedOnly) return std::nullopt;
                    result->coefficient=op(BuiltinId::Add,{result->coefficient,next->coefficient});
                    if (isZero(result->coefficient)) return std::nullopt;
                }
            }
            return result;
        }
        if (definition->id==BuiltinId::Negate && args.size()==1) {auto value=parse(args[0],depth+1);if (value) value->coefficient=op(BuiltinId::Negate,{value->coefficient});return value;}
        if (definition->id==BuiltinId::Multiply || (definition->id==BuiltinId::Divide && args.size()==2)) {
            Leading value;for (std::size_t i=0;i<args.size();++i) {auto next=parse(args[i],depth+1);if (!next || !combine(value,std::move(*next),Rational{BigInt{definition->id==BuiltinId::Divide && i==1 ? -1:1}})) return std::nullopt;}return value;
        }
        if ((definition->id==BuiltinId::Power && args.size()==2) || (definition->id==BuiltinId::Sqrt && args.size()==1)) {
            const auto exponent=definition->id==BuiltinId::Sqrt ? std::optional{Rational{BigInt{1},BigInt{2}}}:expression::exact::realRational(args[1]);
            if (exponent) {auto base=parse(args[0],depth+1);Leading value;if (!base || !combine(value,std::move(*base),*exponent)) return std::nullopt;return value;}
            if (!containsFreeLimitSymbol(args[0],variable_,b_) && sign(args[0])==1) return exponential(op(BuiltinId::Multiply,{call(b_,BuiltinId::Log,{args[0]}),args[1]}));
            return std::nullopt;
        }
        if (definition->id==BuiltinId::Exp && args.size()==1) return exponential(args[0]);
        if (definition->id==BuiltinId::Gamma && args.size()==1) return gamma(args[0]);
        if (definition->id==BuiltinId::Beta && args.size()==2) {
            for (std::size_t i=0;i<2;++i) {
                const auto constant=expression::exact::realRational(args[1-i]);if (!constant || rationalSign(*constant)<=0) continue;
                auto numerator=gamma(args[i]);auto denominator=gamma(op(BuiltinId::Add,{args[i],args[1-i]}));
                if (!numerator || !denominator || !combine(*numerator,std::move(*denominator),Rational{BigInt{-1}})) continue;
                numerator->coefficient=builtins::evaluateSpecialFunction(BuiltinId::Gamma,{&args[1-i],1},b_,m_,a_);return numerator;
            }
            return std::nullopt;
        }
        if (definition->id==BuiltinId::Log && args.size()==1) {
            auto base=parse(args[0],depth+1);if (!base || base->boundedOnly || !finishGamma(*base) || sign(base->coefficient)!=1) return std::nullopt;
            const auto order=exponentialSign(base->exponential);if (!order) return std::nullopt;Leading value;
            if (*order) for (std::size_t j=base->exponential.size();j>1;--j) if (!isZero(base->exponential[j-1])) {value.coefficient=base->exponential[j-1];value.power=Rational{BigInt::fromUnsigned(j-1)};return value;}
            if (!base->power.isZero()) {value.coefficient=rational(base->power);value.logPower=Rational{BigInt{1}};return value;}
            if (!base->logPower.isZero()) return std::nullopt;
            const auto constant=op(BuiltinId::Log,{base->coefficient});if (!sign(constant) || isZero(constant)) return std::nullopt;value.coefficient=constant;return value;
        }
        if ((definition->id==BuiltinId::Sin || definition->id==BuiltinId::Cos) && args.size()==1 && isExactRealRationalFunction(args[0],variable_,b_)) {Leading value;value.boundedOnly=true;return value;}
        return std::nullopt;
    }
    const expression::Symbol& variable_;const evaluation::BuiltinRegistry& b_;const mathematics::MathRegistry& m_;const mathematics::AngleSemantics& a_;
    mathematics::AssumptionSet assumptions_;std::size_t nodes_=0;
};

[[nodiscard]] bool isBoundedRealTrigFactor(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins) {
    if (!expression.isCall() || expression.asCall().arguments.size() != 1)
        return false;
    const auto* definition = builtins.find(expression.asCall().head);
    if (!definition || (definition->id != BuiltinId::Sin && definition->id != BuiltinId::Cos))
        return false;
    return isExactRealRationalFunction(expression.asCall().arguments[0], variable, builtins);
}

[[nodiscard]] std::optional<Rational> affinePlusBoundedTrigSlope(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins) {
    if (const auto polynomial = toRationalPolynomial(
            expression, variable, builtins, {1, 8});
        polynomial && polynomial->degree() <= 1)
        return polynomial->coefficient(1);
    if (isBoundedRealTrigFactor(expression, variable, builtins))
        return Rational{BigInt{0}};
    if (!expression.isCall())
        return std::nullopt;

    const auto* definition = builtins.find(expression.asCall().head);
    const auto& arguments = expression.asCall().arguments;
    if (!definition)
        return std::nullopt;
    if (definition->id == BuiltinId::Negate && arguments.size() == 1) {
        if (auto slope = affinePlusBoundedTrigSlope(arguments[0], variable, builtins))
            return -*slope;
        return std::nullopt;
    }
    if ((definition->id == BuiltinId::Add || definition->id == BuiltinId::Subtract)
        && !arguments.empty()) {
        Rational slope{BigInt{0}};
        for (std::size_t i = 0; i < arguments.size(); ++i) {
            const auto termSlope = affinePlusBoundedTrigSlope(
                arguments[i], variable, builtins);
            if (!termSlope)
                return std::nullopt;
            slope = slope + (definition->id == BuiltinId::Subtract && i == 1
                ? -*termSlope : *termSlope);
        }
        return slope;
    }
    return std::nullopt;
}

[[nodiscard]] std::optional<Expr> rationalizeQuadraticRadicalAtPositiveInfinity(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const mathematics::AssumptionSet& assumptions,
    bool scaleForLimit) {
    const auto signedRadicand = [&](const Expr& term)
        -> std::optional<std::pair<int, Expr>> {
        if (isHead(term, builtins, BuiltinId::Sqrt)
            && term.asCall().arguments.size() == 1)
            return std::pair<int, Expr>{1, term.asCall().arguments[0]};
        if (isHead(term, builtins, BuiltinId::Negate)
            && term.asCall().arguments.size() == 1) {
            const Expr& inner = term.asCall().arguments[0];
            if (isHead(inner, builtins, BuiltinId::Sqrt)
                && inner.asCall().arguments.size() == 1)
                return std::pair<int, Expr>{-1, inner.asCall().arguments[0]};
        }
        return std::nullopt;
    };

    int radicalSign = 0;
    std::optional<Expr> radicand;
    std::optional<Expr> affine;
    if (isHead(expression, builtins, BuiltinId::Subtract)
        && expression.asCall().arguments.size() == 2) {
        const Expr& lhs = expression.asCall().arguments[0];
        const Expr& rhs = expression.asCall().arguments[1];
        if (auto lhsRadical = signedRadicand(lhs)) {
            radicalSign = lhsRadical->first;
            radicand = lhsRadical->second;
            affine = simplify(
                call(builtins, BuiltinId::Negate, {rhs}),
                builtins, mathematics, angles, assumptions);
        }
        else if (auto rhsRadical = signedRadicand(rhs)) {
            radicalSign = -rhsRadical->first;
            radicand = rhsRadical->second;
            affine = lhs;
        }
        else {
            return std::nullopt;
        }
    }
    else if (isHead(expression, builtins, BuiltinId::Add)
        && expression.asCall().arguments.size() == 2) {
        const Expr& first = expression.asCall().arguments[0];
        const Expr& second = expression.asCall().arguments[1];
        if (auto firstRadical = signedRadicand(first)) {
            radicalSign = firstRadical->first;
            radicand = firstRadical->second;
            affine = second;
        }
        else if (auto secondRadical = signedRadicand(second)) {
            radicalSign = secondRadical->first;
            radicand = secondRadical->second;
            affine = first;
        }
        else {
            return std::nullopt;
        }
    }
    else {
        return std::nullopt;
    }

    if (!radicand || !affine)
        return std::nullopt;
    const Expr& radicandExpr = *radicand;
    const Expr& affineExpr = *affine;
    const auto p = toRationalPolynomial(radicandExpr, variable, builtins, {2, 16});
    const auto a = toRationalPolynomial(affineExpr, variable, builtins, {1, 8});
    if (!p || !a || p->degree() != 2 || a->degree() != 1)
        return std::nullopt;

    const Rational affineLeading = a->coefficient(1);
    if (p->coefficient(2) != affineLeading * affineLeading
        || rationalSign(affineLeading) != -radicalSign)
        return std::nullopt;

    // (-x)^2のような未簡約Powerを残すとInfinity-Infinityが再発するため，
    // 既に証明済みの有理多項式係数上でP-affine^2をexactに作る。
    std::vector<Rational> residualCoefficients(3, Rational{BigInt{0}});
    for (std::size_t exponent = 0; exponent < residualCoefficients.size(); ++exponent) {
        Rational affineSquare{BigInt{0}};
        for (std::size_t left = 0; left <= exponent; ++left)
            affineSquare = affineSquare
                + a->coefficient(left) * a->coefficient(exponent - left);
        residualCoefficients[exponent] = p->coefficient(exponent) - affineSquare;
    }
    RationalPolynomial residualPolynomial{std::move(residualCoefficients)};
    // P=affine^2で符号条件も満たす場合，principal sqrtは十分大きい正のxで
    // -radicalSign*affineそのものとなる。0/xという人工的な定義域穴を作らず，
    // このeventual identityから極限0を直接返す。
    if (residualPolynomial.isZero())
        return integer(0);
    Expr residual = polynomialToExpandedExpr(
        residualPolynomial, variable, builtins);

    Expr conjugateRadical = call(builtins, BuiltinId::Sqrt, {radicandExpr});
    if (radicalSign < 0)
        conjugateRadical = call(
            builtins, BuiltinId::Negate, {std::move(conjugateRadical)});
    Expr conjugate = simplify(
        call(builtins, BuiltinId::Subtract,
            {std::move(conjugateRadical), affineExpr}),
        builtins, mathematics, angles, assumptions);
    if (!scaleForLimit)
        return call(
            builtins, BuiltinId::Divide,
            {std::move(residual), std::move(conjugate)});

    const Expr variableExpr{variable};
    Expr variableSquared = call(
        builtins, BuiltinId::Power, {variableExpr, integer(2)});
    Expr numerator = simplify(
        divide(std::move(residual), variableExpr,
            builtins, mathematics, angles, assumptions),
        builtins, mathematics, angles, assumptions);

    Expr scaledRadicand = divide(
        radicandExpr, std::move(variableSquared),
        builtins, mathematics, angles, assumptions);
    Expr scaledRadical = call(
        builtins, BuiltinId::Sqrt, {std::move(scaledRadicand)});
    if (radicalSign < 0)
        scaledRadical = call(
            builtins, BuiltinId::Negate, {std::move(scaledRadical)});
    Expr scaledAffine = divide(
        affineExpr, variableExpr,
        builtins, mathematics, angles, assumptions);
    Expr denominator = simplify(
        call(builtins, BuiltinId::Subtract,
            {std::move(scaledRadical), std::move(scaledAffine)}),
        builtins, mathematics, angles, assumptions);
    return call(
        builtins, BuiltinId::Divide,
        {std::move(numerator), std::move(denominator)});
}

[[nodiscard]] std::optional<Expr> rationalizeQuadraticRadicalSubexpressionAtPositiveInfinity(
    const Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const mathematics::AssumptionSet& assumptions,
    bool scaleDirect) {
    if (auto direct = rationalizeQuadraticRadicalAtPositiveInfinity(
            expression, variable, builtins, mathematics, angles, assumptions, scaleDirect))
        return direct;
    if (!expression.isCall())
        return std::nullopt;

    const auto& source = expression.asCall();
    for (std::size_t i = 0; i < source.arguments.size(); ++i) {
        auto transformed = rationalizeQuadraticRadicalSubexpressionAtPositiveInfinity(
            source.arguments[i], variable,
            builtins, mathematics, angles, assumptions, false);
        if (!transformed)
            continue;
        std::vector<Expr> arguments = source.arguments;
        arguments[i] = std::move(*transformed);
        return simplify(
            Expr::rebuildCall(source, std::move(arguments)),
            builtins, mathematics, angles, assumptions);
    }
    return std::nullopt;
}

[[nodiscard]] bool limitValuesProvenDifferent(
    const Expr& lhs, const Expr& rhs, const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics, const mathematics::AssumptionSet& assumptions,
    const expression::Symbol& infinity) {
    if (lhs == rhs)
        return false;
    const mathematics::KnowledgeContext knowledge{builtins, mathematics, assumptions};
    if (lhs.isArray() || rhs.isArray()) {
        if (!lhs.isArray() || !rhs.isArray()) {
            const Expr& other = lhs.isArray() ? rhs : lhs;
            // 未束縛の記号は配列ともスカラーとも確定していない。
            return other.isList() || knowledge.facts(other).isNumeric();
        }
        if (lhs.asArray().shape != rhs.asArray().shape)
            return true;
        for (std::size_t i = 0; i < lhs.asArray().size(); ++i)
            if (limitValuesProvenDifferent(lhs.asArray().element(i), rhs.asArray().element(i),
                    builtins, mathematics, assumptions, infinity))
                return true;
        return false;
    }
    if (lhs.isList() || rhs.isList()) {
        if (!lhs.isList() || !rhs.isList())
            return knowledge.facts(lhs.isList() ? rhs : lhs).isNumeric();
        if (lhs.asList().elements.size() != rhs.asList().elements.size())
            return true;
        for (std::size_t i = 0; i < lhs.asList().elements.size(); ++i)
            if (limitValuesProvenDifferent(lhs.asList().elements[i], rhs.asList().elements[i],
                    builtins, mathematics, assumptions, infinity))
                return true;
        return false;
    }
    const bool positiveLeft = isInfinity(lhs, infinity);
    const bool positiveRight = isInfinity(rhs, infinity);
    const bool negativeLeft = isNegativeInfinity(lhs, builtins, infinity);
    const bool negativeRight = isNegativeInfinity(rhs, builtins, infinity);
    if ((positiveLeft && negativeRight) || (positiveRight && negativeLeft)
        || ((positiveLeft || negativeLeft) && rhs.isNumber())
        || ((positiveRight || negativeRight) && lhs.isNumber()))
        return true;
    return knowledge.prove(mathematics::relation(mathematics::RelationKind::NotEqual, lhs, rhs))
        == mathematics::TruthValue::True;
}

[[nodiscard]] std::optional<Expr> materializeInfiniteParameterIntegral(
    const Expr& expression,const expression::Symbol& variable,bool negative,
    const evaluation::BuiltinRegistry& builtins,const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,const expression::Symbol& infinity,const mathematics::AssumptionSet& assumptions) {
    if (!isHead(expression,builtins,BuiltinId::SymbolicIntegral)) return std::nullopt;
    const auto& args=expression.asCall().arguments;if (args.size()<2 || args.size()>3) return std::nullopt;
    const auto spec=evaluation::parseRangeIteratorSpec(args[1]);
    if (!spec || spec->variable.sameIdentity(variable) || containsFreeLimitSymbol(spec->lower,variable,builtins) || containsFreeLimitSymbol(spec->upper,variable,builtins)) return std::nullopt;
    mathematics::AssumptionSet local=assumptions;
    local.add(mathematics::elementOf(Expr{variable},mathematics::NumericDomain::Real));
    local.add(mathematics::relation(negative ? mathematics::RelationKind::Less:mathematics::RelationKind::Greater,Expr{variable},integer(0)));
    if (args.size()==3) {
        const Expr choices=detail::makeCases(builtins,{detail::makeCaseBranch(builtins,Expr{true},args[2]),detail::makeCaseBranch(builtins,Expr{false})});
        const auto partition=detail::partitionRealCases(choices,variable,builtins,mathematics);
        if (partition) {const auto selected=negative ? partition->cells.front():partition->cells.back();if (!selected || *selected!=0) return std::nullopt;}
        else if (containsFreeLimitSymbol(args[2],variable,builtins)) return std::nullopt;
        const auto explicitAssumptions=mathematics::parseAssumptions(args[2],builtins,mathematics);
        for (const auto& predicate:explicitAssumptions.predicates()) local.add(predicate);
    }
    const auto value=integrateExpression(args[0],spec->variable,spec->lower,spec->upper,builtins,mathematics,angles,infinity,local);
    return value==expression || isHead(value,builtins,BuiltinId::SymbolicIntegral) ? std::nullopt:std::optional{value};
}
[[nodiscard]] Expr materializeInfiniteParameterIntegrals(
    const Expr& value,const expression::Symbol& variable,bool negative,
    const evaluation::BuiltinRegistry& builtins,const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,const expression::Symbol& infinity,const mathematics::AssumptionSet& assumptions,std::size_t depth=0) {
    if (depth>16) return value;
    if (auto integral=materializeInfiniteParameterIntegral(value,variable,negative,builtins,mathematics,angles,infinity,assumptions)) return *integral;
    if (!value.isCall()) return value;
    const auto* definition=builtins.find(value.asCall().head);if (!definition) return value;
    switch (definition->id) {
    case BuiltinId::Add:case BuiltinId::Subtract:case BuiltinId::Multiply:case BuiltinId::Divide:
    case BuiltinId::Negate:case BuiltinId::Power:case BuiltinId::Sqrt:case BuiltinId::Exp:case BuiltinId::Log:break;
    default:return value;
    }
    auto args=value.asCall().arguments;
    for (auto& arg:args) arg=materializeInfiniteParameterIntegrals(arg,variable,negative,builtins,mathematics,angles,infinity,assumptions,depth+1);
    return Expr::rebuildCall(value.asCall(),std::move(args));
}
// 一様分割の左端・右端・中点和。密度の有界な実Riemann可積分性を確認する。
[[nodiscard]] std::optional<Expr> riemannSumCandidate(
    const Expr& expression,const expression::Symbol& variable,const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,const mathematics::AngleSemantics& angles,const expression::Symbol& infinity) {
    Expr body=integer(1);std::optional<Expr> sum;
    const auto collect=[&](auto&& self,const Expr& value,bool denominator,std::size_t depth)->bool {
        if (depth>16) return false;
        if (isHead(value,builtins,BuiltinId::Multiply)) {for (const auto& part:value.asCall().arguments) if (!self(self,part,denominator,depth+1)) return false;return true;}
        if (isHead(value,builtins,BuiltinId::Divide) && value.asCall().arguments.size()==2) return self(self,value.asCall().arguments[0],denominator,depth+1) && self(self,value.asCall().arguments[1],!denominator,depth+1);
        if (isHead(value,builtins,BuiltinId::Sum)) {if (sum || denominator) return false;sum=value;return true;}
        body=call(builtins,denominator ? BuiltinId::Divide:BuiltinId::Multiply,{body,value});return true;
    };
    if (!collect(collect,expression,false,0) || !sum || sum->asCall().arguments.size()!=2) return std::nullopt;
    const auto& args=sum->asCall().arguments;const auto iterator=evaluation::parseTableIteratorSpec(args[1]);
    if (!iterator || iterator->values || iterator->variable.sameIdentity(variable) || iterator->rangeArguments.size()<2 || iterator->rangeArguments.size()>3) return std::nullopt;
    if (iterator->rangeArguments.size()==3 && iterator->rangeArguments[2]!=integer(1)) return std::nullopt;
    const auto& index=iterator->variable;if (containsFreeLimitSymbol(body,index,builtins)) return std::nullopt;
    const auto lower=expression::exact::realRational(iterator->rangeArguments[0]);const auto upper=toRationalPolynomial(iterator->rangeArguments[1],variable,builtins,{1,128});
    if (!lower || !upper || upper->degree()!=1 || upper->coefficient(1)!=Rational{BigInt{1}}) return std::nullopt;
    const bool right=*lower==Rational{BigInt{1}} && upper->coefficient(0).isZero();
    const bool left=lower->isZero() && upper->coefficient(0)==Rational{BigInt{-1}};if (!right && !left) return std::nullopt;
    mathematics::AssumptionSet local;
    local.add(mathematics::elementOf(Expr{variable},mathematics::NumericDomain::Real));
    local.add(mathematics::relation(mathematics::RelationKind::Greater,Expr{variable},integer(0)));
    local.add(mathematics::elementOf(Expr{index},mathematics::NumericDomain::Real));
    const auto context=simplification::SimplificationContext{builtins,mathematics,angles,local};
    for (const Rational& shift:{Rational{},Rational{BigInt{right ? 1:-1},BigInt{2}}}) {
        const auto sample=call(builtins,BuiltinId::Add,{call(builtins,BuiltinId::Multiply,{Expr{variable},Expr{index}}),rational(shift)});
        const auto replaced=substituteLimitFreeSymbol(args[0],index,sample,builtins);if (!replaced) continue;
        auto density=simplification::Simplifier{}.simplify(call(builtins,BuiltinId::Multiply,{Expr{variable},body,*replaced}),context);
        if (containsFreeLimitSymbol(density,variable,builtins)) density=simplification::fullSimplify(density,context,{16});
        if (containsFreeLimitSymbol(density,variable,builtins)) if (const auto reduced=normalizeRationalExpression(density,variable,builtins,mathematics,angles)) density=simplification::Simplifier{}.simplify(*reduced,context);
        if (containsFreeLimitSymbol(density,variable,builtins)) {
            const auto candidate=simplification::Simplifier{}.simplify(substituteSymbol(density,variable,integer(1)),context);
            if (!containsFreeLimitSymbol(candidate,variable,builtins) && exactArithmeticIdentity(density,candidate,builtins) && realRiemannIntegrable(density,index,integer(0),integer(1),builtins,mathematics,angles,local)) density=candidate;
        }
        if (containsFreeLimitSymbol(density,variable,builtins) || !realRiemannIntegrable(density,index,integer(0),integer(1),builtins,mathematics,angles)) continue;
        return integrateExpression(density,index,integer(0),integer(1),builtins,mathematics,angles,infinity);
    }
    return std::nullopt;
}

// 実数の片側だけで使うLogの局所表示。複素Puiseuxの一般的な巻き数を
// 変更せず，x=a+/-t，t>0上で正の先頭係数を持つ実多項式だけを分解する。
[[nodiscard]] std::optional<Expr> realLogEndpointNormalForm(
    const Expr& source, const expression::Symbol& variable, const Expr& point,
    LimitDirection direction, const expression::Symbol& parameter,
    const evaluation::BuiltinRegistry& builtins, const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles, const mathematics::AssumptionSet& assumptions) {
    if (direction == LimitDirection::TwoSided || containsFreeLimitSymbol(point, variable, builtins))
        return std::nullopt;
    const mathematics::KnowledgeContext initial{builtins, mathematics, assumptions};
    if (!initial.facts(point).isProvablyReal()) return std::nullopt;
    std::size_t scanned = 0;
    const auto containsLog = [&](auto&& self, const Expr& value, std::size_t depth) -> bool {
        if (++scanned > 256 || depth > 24 || !value.isCall()) return false;
        if (isHead(value, builtins, BuiltinId::Log)) return true;
        for (const auto& child : value.asCall().arguments)
            if (self(self, child, depth + 1)) return true;
        return false;
    };
    if (!containsLog(containsLog, source, 0)) return std::nullopt;
    auto local = assumptions;
    local.add(mathematics::elementOf(Expr{parameter}, mathematics::NumericDomain::Real));
    local.add(mathematics::relation(mathematics::RelationKind::Greater, Expr{parameter}, integer(0)));
    const mathematics::KnowledgeContext knowledge{builtins, mathematics, local};
    const Expr mapped = simplify(call(builtins, direction == LimitDirection::Right
        ? BuiltinId::Add : BuiltinId::Subtract, {point, Expr{parameter}}), builtins, mathematics, angles, local);
    const auto substituted = substituteLimitFreeSymbol(source, variable, mapped, builtins);
    if (!substituted) return std::nullopt;
    bool changed = false, exhausted = false;
    std::size_t nodes = 0;
    const auto rewrite = [&](auto&& self, const Expr& value, std::size_t depth) -> Expr {
        if (++nodes > 256 || depth > 24) { exhausted = true; return value; }
        if (!value.isCall()) return value;
        const auto* definition = builtins.find(value.asCall().head);
        if (!definition) return value;
        // 束縛変数やheld control引数の中は変更しない。
        switch (definition->id) {
        case BuiltinId::Add: case BuiltinId::Subtract: case BuiltinId::Negate:
        case BuiltinId::Multiply: case BuiltinId::Divide: case BuiltinId::Power:
        case BuiltinId::Log: case BuiltinId::Exp: case BuiltinId::Sqrt: case BuiltinId::Cbrt:
        case BuiltinId::Sin: case BuiltinId::Cos: case BuiltinId::Sinh: case BuiltinId::Cosh:
        case BuiltinId::ExponentialIntegralEi: case BuiltinId::CosineIntegralCi:
            break;
        default: return value;
        }
        std::vector<Expr> args;
        for (const auto& child : value.asCall().arguments) args.push_back(self(self, child, depth + 1));
        Expr rebuilt = Expr::call(value.asCall().head, args);
        if (definition->id != BuiltinId::Log || args.size() != 1) return rebuilt;
        const auto p = toExpressionPolynomial(args[0], parameter, builtins, mathematics, angles, {16, 128});
        if (!p || p->isZero() || !isZero(p->coefficient(0))) return rebuilt;
        std::size_t order = 1;
        while (order <= p->degree() && isZero(p->coefficient(order))) ++order;
        if (order > p->degree()
            || knowledge.facts(p->coefficient(order)).sign != mathematics::RealSign::Positive)
            return rebuilt;
        for (const auto& coefficient : p->coefficients())
            if (!knowledge.facts(coefficient).isProvablyReal()) return rebuilt;
        evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::EvaluationStep);
        std::vector<Expr> unit;
        for (std::size_t j = order; j <= p->degree(); ++j)
            unit.push_back(simplify(call(builtins, BuiltinId::Divide,
                {p->coefficient(j), p->coefficient(order)}), builtins, mathematics, angles, local));
        const Expr normalized = simplify(call(builtins, BuiltinId::Add, {
            call(builtins, BuiltinId::Log, {p->coefficient(order)}),
            call(builtins, BuiltinId::Multiply, {integer(BigInt::fromUnsigned(order)),
                call(builtins, BuiltinId::Log, {Expr{parameter}})}),
            call(builtins, BuiltinId::Log, {expressionPolynomialToCollectedExpr(
                ExpressionPolynomial{std::move(unit)}, parameter, builtins, mathematics, angles)})}),
            builtins, mathematics, angles, local);
        changed |= normalized != rebuilt || direction == LimitDirection::Left || !isZero(point);
        return normalized;
    };
    Expr result = rewrite(rewrite, *substituted, 0);
    if (!changed || exhausted) return std::nullopt;
    return simplify(std::move(result), builtins, mathematics, angles, local);
}

bool isStepFunction(BuiltinId id) {
    return id == BuiltinId::Sign || id == BuiltinId::Floor || id == BuiltinId::Ceil
        || id == BuiltinId::Trunc || id == BuiltinId::Round || id == BuiltinId::Frac;
}

// Sign of a component of u(x)-u(a) on a punctured half-neighborhood.
// Exact polynomial coefficients also prove that a component vanishes identically.
// A truncated Taylor jet can prove the first nonzero term, never identical zero.
std::optional<int> departureSign(const Expr& arg, const expression::Symbol& variable,
    const Expr& point, bool imaginary, LimitDirection side, const evaluation::BuiltinRegistry& b,
    const mathematics::MathRegistry& m, const mathematics::AngleSemantics& angles,
    const mathematics::AssumptionSet& assumptions) {
    const auto coefficientSign = [&](const Expr& c, std::size_t k) -> std::optional<int> {
        if (!c.isNumber()) return std::nullopt;
        const auto v = imaginary ? c.asNumber().imaginaryPart() : c.asNumber().realPart();
        if (v.isZero()) return 0;
        const int sign = v.isNegative() ? -1 : 1;
        return side == LimitDirection::Left && k % 2 ? -sign : sign;
    };
    const expression::Symbol h{"$__mmcal_punctured_offset"};
    const auto shifted = substituteSymbol(arg, variable, call(b, BuiltinId::Add, {point, Expr{h}}));
    if (const auto poly = toExpressionPolynomial(shifted, h, b, m, angles, {32, 128})) {
        for (std::size_t k = 1; k <= poly->degree(); ++k) {
            const auto sign = coefficientSign(poly->coefficient(k), k);
            if (!sign || *sign) return sign;
        }
        return 0;
    }
    const auto series = seriesExpression(arg, variable, point, 4, b, m, angles, assumptions);
    const auto data = series ? parseSeriesData(*series, b) : std::nullopt;
    if (!data || data->minimumExponent < 0 || data->exponentDenominator != 1
        || !data->logarithmicCoefficients.empty()) return std::nullopt;
    for (std::size_t i = 0; i < data->coefficients.size(); ++i) {
        const auto k = static_cast<std::size_t>(data->minimumExponent) + i;
        if (!k) continue;
        const auto sign = coefficientSign(data->coefficients[i], k);
        if (!sign || *sign) return sign;
    }
    return std::nullopt;
}

// DLMF 4.23.20-27, 4.37.17-25. Continue the full expression from the
// selected side of the cut, so outer quotients can still see its first-order terms.
std::optional<Expr> inverseCutGerm(const Expr& original, BuiltinId id, const Expr& z,
    const expression::Symbol& variable, const Expr& point, LimitDirection side,
    const evaluation::BuiltinRegistry& b, const mathematics::MathRegistry& m,
    const mathematics::AngleSemantics& angles, const mathematics::AssumptionSet& assumptions,
    bool forDerivative) {
    const bool vertical = id == BuiltinId::Atan || id == BuiltinId::Asinh;
    const mathematics::KnowledgeContext knowledge{b, m, assumptions};
    if (!vertical && knowledge.facts(z).isProvablyReal())
        return original;
    const Expr i{Number::complex(numeric::RealNumber{BigInt{0}}, numeric::RealNumber{BigInt{1}})};
    Expr center = substituteSymbol(z, variable, point);
    if (vertical) center = call(b, BuiltinId::Divide, {center, i});
    const Expr coordinate = simplify(center, b, m, angles, assumptions);
    if (!knowledge.facts(coordinate).isProvablyReal()) return original;
    const auto compare = [&](mathematics::RelationKind relation, int bound) {
        return knowledge.prove(mathematics::relation(relation, coordinate, integer(bound)));
    };
    using mathematics::RelationKind;
    using mathematics::TruthValue;
    const bool acosh = id == BuiltinId::Acosh;
    const auto beyondRight = compare(RelationKind::Greater, 1);
    const auto beyondLeft = compare(RelationKind::Less, -1);
    const auto onCut = [&] {
        if (acosh) return compare(RelationKind::Less, 1);
        if (beyondRight == TruthValue::True || beyondLeft == TruthValue::True) return TruthValue::True;
        if (beyondRight == TruthValue::False && beyondLeft == TruthValue::False) return TruthValue::False;
        return TruthValue::Unknown;
    }();
    if (onCut == TruthValue::False) return original;
    const auto lip = departureSign(z, variable, point, !vertical, side, b, m, angles, assumptions);
    if (!lip) return std::nullopt;
    if (!*lip) return original;

    if (onCut == TruthValue::Unknown) return std::nullopt;
    const int sign = beyondRight == TruthValue::True ? 1 : -1;
    // On the side chosen by the point value, the ordinary derivative is
    // already valid. Keep f(a) in exactly the same form as the source.
    const int principalSide = acosh ? 1 : (vertical ? sign : -sign);
    if (forDerivative && *lip == principalSide) return original;
    const Expr pi{m.findConstant(mathematics::ConstantId::Pi)->symbol};
    const auto product = [&](Expr left, Expr right) {
        return call(b, BuiltinId::Multiply, {std::move(left), std::move(right)});
    };
    const auto add = [&](Expr left, Expr right) {
        return call(b, BuiltinId::Add, {std::move(left), std::move(right)});
    };
    const auto quotient = [&](const Expr& a, const Expr& d) {
        return call(b, BuiltinId::Divide, {a, d});
    };
    const auto quarter = inverseHalfTurn(false, b, m, angles, assumptions);
    const auto scale = angles.defaultUnit() == mathematics::AngleUnit::Radian
        ? integer(1) : quotient(product(integer(2), quarter), pi);
    if (id == BuiltinId::Atan)
        return call(b, BuiltinId::Subtract, {product(integer(*lip), quarter),
            call(b, BuiltinId::Atan, {quotient(integer(1), z)})});
    if (id == BuiltinId::Atanh)
        return add(call(b, BuiltinId::Atanh, {quotient(integer(1), z)}),
            product(integer(*lip), quotient(product(i, pi), integer(2))));
    if (id == BuiltinId::Asinh)
        return add(product(integer(*lip), call(b, BuiltinId::Acosh, {product(product(integer(-sign), i), z)})),
            product(integer(sign), quotient(product(i, pi), integer(2))));
    if (id == BuiltinId::Acosh) {
        const auto inside = compare(RelationKind::Greater, -1);
        if (inside == TruthValue::Unknown) return std::nullopt;
        if (inside == TruthValue::False)
            return add(call(b, BuiltinId::Acosh, {call(b, BuiltinId::Negate, {z})}),
                product(integer(*lip), product(i, pi)));
        return product(product(integer(*lip), i), quotient(call(b, BuiltinId::Acos, {z}), scale));
    }
    const auto height = product(scale, call(b, BuiltinId::Acosh, {product(integer(sign), z)}));
    const bool sine = id == BuiltinId::Asin;
    return add(product(integer(sine ? sign : 1 - sign), quarter),
        product(product(integer(sine ? *lip : -*lip), i), height));
}

std::optional<Expr> puncturedGerm(const Expr& value, const expression::Symbol& variable,
    const Expr& point, LimitDirection side, const evaluation::BuiltinRegistry& b,
    const mathematics::MathRegistry& m, const mathematics::AngleSemantics& angles,
    const mathematics::AssumptionSet& assumptions, bool forDerivative = false) {
    if (!value.isCall()) return value;
    const auto& source = value.asCall();
    const auto* def = b.find(source.head);
    if (!def || def->argumentEvaluation != evaluation::ArgumentEvaluation::All) return value;
    auto args = source.arguments;
    bool changed = false;
    for (auto& child : args) {
        const auto germ = puncturedGerm(child, variable, point, side, b, m, angles, assumptions, forDerivative);
        if (!germ) return std::nullopt;
        changed |= *germ != child;
        child = *germ;
    }
    const auto original = changed ? Expr::rebuildCall(source, args) : value;
    const auto id = def->id;
    if ((id == BuiltinId::Asin || id == BuiltinId::Acos || id == BuiltinId::Atan
            || id == BuiltinId::Asinh || id == BuiltinId::Acosh || id == BuiltinId::Atanh)
        && args.size() == 1 && containsFreeLimitSymbol(args[0], variable, b))
        return inverseCutGerm(original, id, args[0], variable, point, side, b, m, angles, assumptions,
            forDerivative);
    if ((id == BuiltinId::Abs || id == BuiltinId::Sqrt) && args.size() == 1) {
        // sqrt[u^2] = |u| for real u. Resolve the sign before l'Hopital can
        // recursively turn sqrt[x^2]/x into x/sqrt[x^2] and back again.
        const bool square = isHead(args[0], b, BuiltinId::Power)
            && args[0].asCall().arguments.size() == 2 && args[0].asCall().arguments[1] == integer(2);
        if (id == BuiltinId::Abs || square) {
            const auto& u = id == BuiltinId::Abs ? args[0] : args[0].asCall().arguments[0];
            if (containsFreeLimitSymbol(u, variable, b)
                && mathematics::KnowledgeContext{b, m, assumptions}.facts(u).isProvablyReal()
                && isZero(simplify(substituteSymbol(u, variable, point), b, m, angles, assumptions))) {
                const auto sign = departureSign(u, variable, point, false, side, b, m, angles, assumptions);
                if (sign && *sign) return *sign > 0 ? u : call(b, BuiltinId::Negate, {u});
            }
        }
    }
    if (id == BuiltinId::Atan2 && args.size() == 2 && containsFreeLimitSymbol(args[0], variable, b)) {
        const auto y = simplify(substituteSymbol(args[0], variable, point), b, m, angles, assumptions);
        const auto x = simplify(substituteSymbol(args[1], variable, point), b, m, angles, assumptions);
        if (isZero(y) && mathematics::KnowledgeContext{b, m, assumptions}.facts(x).isProvablyNegativeReal()) {
            const auto lip = departureSign(args[0], variable, point, false, side, b, m, angles, assumptions);
            if (!lip) return std::nullopt;
            if (*lip < 0)
                return call(b, BuiltinId::Negate, {call(b, BuiltinId::Atan2, {
                    call(b, BuiltinId::Negate, {args[0]}), args[1]})});
        }
        return original;
    }
    const bool jump = isStepFunction(id);
    const bool power = id == BuiltinId::Power && args.size() == 2;
    if (power && args[1].isNumber() && args[1].asNumber().isReal()
        && args[1].asNumber().asReal().isInteger()) return original;
    if ((!jump && !power && id != BuiltinId::Log && id != BuiltinId::Sqrt && id != BuiltinId::Arg)
        || args.empty() || (!power && args.size() != 1)
        || !containsFreeLimitSymbol(args[0], variable, b)) return original;
    const auto& z = args[0];
    const auto center = simplify(substituteSymbol(z, variable, point), b, m, angles, assumptions);
    const auto real = expression::exact::realRational(center);
    if (!real) return jump ? std::nullopt : std::optional{original};
    if (jump) {
        if (!mathematics::KnowledgeContext{b, m, assumptions}.facts(z).isProvablyReal())
            return std::nullopt;
        if (id == BuiltinId::Sign && !real->isZero()) return integer(rationalSign(*real));
        const auto departure = departureSign(z, variable, point, false, side, b, m, angles, assumptions);
        if (!departure) return std::nullopt;
        if (id == BuiltinId::Sign) return integer(*departure);
        // The nearest distinct integer or half-integer is at least 1/(2q) away.
        const std::array<Expr, 1> sample{rational(*real + Rational{BigInt{*departure},
            BigInt{4} * real->denominator()})};
        switch (id) {
        case BuiltinId::Floor: return mmcal::builtins::evaluateFloor(sample, b, m, angles);
        case BuiltinId::Ceil: return mmcal::builtins::evaluateCeil(sample, b, m, angles);
        case BuiltinId::Trunc: return mmcal::builtins::evaluateTrunc(sample, b, m, angles);
        case BuiltinId::Round: return mmcal::builtins::evaluateRound(sample, b, m, angles);
        case BuiltinId::Frac:
            return call(b, BuiltinId::Subtract, {z, mmcal::builtins::evaluateFloor(sample, b, m, angles)});
        default: return std::nullopt;
        }
    }
    if (!real->numerator().isNegative()) return original;
    if (mathematics::KnowledgeContext{b, m, assumptions}.facts(z).isProvablyReal()) return original;
    const auto lip = departureSign(z, variable, point, true, side, b, m, angles, assumptions);
    if (!lip) return std::nullopt;
    if (*lip >= 0) return original;
    // DLMF 4.2.7. Reflect into the right half-plane, keeping the full germ
    // (including higher orders) when the cut occurs inside another expression.
    const auto reflected = call(b, BuiltinId::Negate, {z});
    if (id == BuiltinId::Sqrt)
        return call(b, BuiltinId::Multiply, {
            Expr{Number::complex(numeric::RealNumber{BigInt{0}}, numeric::RealNumber{BigInt{-1}})},
            call(b, BuiltinId::Sqrt, {reflected})});
    if (id == BuiltinId::Arg)
        return call(b, BuiltinId::Subtract, {call(b, BuiltinId::Arg, {reflected}), call(b, BuiltinId::Arg, {integer(-1)})});
    const auto log = call(b, BuiltinId::Subtract, {call(b, BuiltinId::Log, {reflected}),
        imaginaryPi(b, m, angles, assumptions)});
    if (power) return call(b, BuiltinId::Exp, {call(b, BuiltinId::Multiply, {args[1], log})});
    return log;
}

[[nodiscard]] Expr limitCore(
    const Expr& expression,
    const expression::Symbol& variable,
    const Expr& point,
    LimitDirection direction,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const expression::Symbol& infinity,
    const mathematics::AssumptionSet& assumptions,
    const expression::Symbol* complexInfinity,
    const expression::Symbol* indeterminate,
    std::size_t depth) {
    if (depth > maximumLimitDepth)
        return unresolved(expression, variable, point, direction, builtins);
    // brace値の極限は成分ごとに独立である。ragged Listをgeneric substitutionへ
    // 落とすとshape判定やdefinedness境界で元式へ戻るため，Array/Listともここで明示的に扱う。
    if (expression.isArray()) {
        const auto& array = expression.asArray();
        std::vector<Expr> elements;
        elements.reserve(array.size());
        for (std::size_t i = 0; i < array.size(); ++i)
            elements.push_back(limitCore(
                array.element(i), variable, point, direction, builtins, mathematics, angles,
                infinity, assumptions, complexInfinity, indeterminate, depth + 1));
        return Expr::array(array.shape, std::move(elements));
    }
    if (expression.isList()) {
        std::vector<Expr> elements;
        elements.reserve(expression.asList().elements.size());
        for (const Expr& element : expression.asList().elements)
            elements.push_back(limitCore(
                element, variable, point, direction, builtins, mathematics, angles,
                infinity, assumptions, complexInfinity, indeterminate, depth + 1));
        return expression::braceValue(std::move(elements));
    }

    if (!containsFreeLimitSymbol(expression, variable, builtins))
        return domainConditionsHold(expression, builtins, mathematics, assumptions)
                && gammaValuesKnownDefined(expression, builtins, mathematics, angles, assumptions)
            ? expression : unresolved(expression, variable, point, direction, builtins);
    if (!isInfinity(point, infinity) && !isNegativeInfinity(point, builtins, infinity)
        && expression.isCall()) {
        auto local = assumptions;
        local.add(mathematics::elementOf(Expr{variable}, mathematics::NumericDomain::Real));
        const auto germ = [&](LimitDirection side) -> std::optional<Expr> {
            try { return puncturedGerm(expression, variable, point, side, builtins, mathematics, angles, local); }
            catch (const error::CalcError& e) {
                if (!recoverableSpeculativeError(e.type())) throw;
                return expression; // A genuine pole is handled by the existing limit rules.
            }
        };
        const auto directed = [&](const Expr& value, LimitDirection side) {
            auto onSide = local;
            onSide.add(mathematics::relation(side == LimitDirection::Left
                ? mathematics::RelationKind::Less : mathematics::RelationKind::Greater, Expr{variable}, point));
            return limitCore(simplify(value, builtins, mathematics, angles, onSide),
                variable, point, side, builtins, mathematics, angles, infinity, onSide,
                complexInfinity, indeterminate, depth + 1);
        };
        if (direction != LimitDirection::TwoSided) {
            const auto value = germ(direction);
            if (!value) return unresolved(expression, variable, point, direction, builtins);
            if (*value != expression) return directed(*value, direction);
        }
        else {
            const auto left = germ(LimitDirection::Left);
            const auto right = germ(LimitDirection::Right);
            if (!left || !right) return unresolved(expression, variable, point, direction, builtins);
            if (*left != expression || *right != expression) {
                const Expr a = directed(*left, LimitDirection::Left);
                const Expr z = directed(*right, LimitDirection::Right);
                if (!isHead(a, builtins, BuiltinId::Limit) && !isHead(z, builtins, BuiltinId::Limit)) {
                    if (a == z) return a;
                    if (indeterminate && limitValuesProvenDifferent(a,z,builtins,mathematics,local,infinity))
                        return Expr{*indeterminate};
                    // Exact symbolic constants can differ only in their imaginary part.
                    // A certified enclosure disjoint from zero suffices to disprove equality.
                    try {
                        const auto d = approximation::CertifiedEvaluator{builtins,mathematics,angles}.enclose(
                            call(builtins, BuiltinId::Subtract,{a,z}), 64,
                            approximation::CertifiedEvaluator::EnclosureKind::Information);
                        if (indeterminate && d && (!d->toComplex().real().containsZero()
                            || !d->toComplex().imaginary().containsZero())) return Expr{*indeterminate};
                    }
                    catch (const approximation::PrecisionInsufficient&) {}
                    catch (const approximation::CertifiedBackendUnsupported&) {}
                    catch (const std::domain_error&) {}
                }
                return unresolved(expression, variable, point, direction, builtins);
            }
        }
    }
    // 恒等的に未定義なGamma族の因子は，零になる乗数でも補えず，無限大と並ぶ有限項としても数えない。
    if (!isHead(expression,builtins,BuiltinId::Cases) && !constantGammaValuesKnownDefined(expression, variable,
            builtins, mathematics, angles, assumptions))
        return unresolved(expression, variable, point, direction, builtins);

    // 片側極限のassumptionでabs等が簡約されると，held Dの被微分式だけが
    // 書き換わってD自体は再dispatchされない。D[x,x]のように安全に確定できる
    // 場合だけここでmaterializeし，未対応の微分は従来どおりheldのまま残す。
    if (isHead(expression, builtins, BuiltinId::Derivative)) {
        if (auto derivative = materializeHeldDerivative(
                expression, builtins, mathematics, angles, assumptions);
            derivative && *derivative != expression)
            return limitCore(*derivative, variable, point, direction, builtins, mathematics, angles,
                infinity, assumptions, complexInfinity, indeterminate, depth + 1);
    }

    // vector calculusもHoldAllなので，直接点代入より先に既存kernelでmaterializeする。
    // 先にx->0すると grad[x^2,{x}] が grad[0,{0}] へ壊れる。
    if (auto calculus = materializeHeldVectorCalculus(
            expression, builtins, mathematics, angles);
        calculus && *calculus != expression)
        return limitCore(*calculus, variable, point, direction, builtins, mathematics, angles,
            infinity, assumptions, complexInfinity, indeterminate, depth + 1);

    // algebra変形のcontrol variableやSeriesのiteratorへ点代入する前に，
    // 公開frontendを既存kernelで一度materializeする。collect[0,0] 等の構文破壊と，
    // normal[series[...]] がLimit内だけ未接続になる非対称性を防ぐ。
    if (auto transformed = materializeHeldAlgebraTransform(
            expression, builtins, mathematics, angles);
        transformed && *transformed != expression)
        return limitCore(*transformed, variable, point, direction, builtins, mathematics, angles,
            infinity, assumptions, complexInfinity, indeterminate, depth + 1);
    if (auto normalized = materializeHeldNormal(
            expression, builtins, mathematics, angles);
        normalized && *normalized != expression)
        return limitCore(*normalized, variable, point, direction, builtins, mathematics, angles,
            infinity, assumptions, complexInfinity, indeterminate, depth + 1);

    const bool positiveInfinitePoint=isInfinity(point,infinity);
    const bool negativeInfinitePoint=isNegativeInfinity(point,builtins,infinity);
    if (positiveInfinitePoint || negativeInfinitePoint) {
        const auto integrals=materializeInfiniteParameterIntegrals(expression,variable,negativeInfinitePoint,builtins,mathematics,angles,infinity,assumptions);
        if (integrals!=expression) return limitCore(integrals,variable,point,direction,builtins,mathematics,angles,infinity,assumptions,complexInfinity,indeterminate,depth+1);
        Expr candidate=expression;
        if (negativeInfinitePoint) {
            const auto reflected=substituteLimitFreeSymbol(expression,variable,call(builtins,BuiltinId::Negate,{Expr{variable}}),builtins);
            if (reflected) candidate=simplify(*reflected,builtins,mathematics,angles,{});
        }
        if (auto value=InfiniteGrowthProof{variable,builtins,mathematics,angles,{}}.limit(candidate,infinity)) return *value;
    }

    // 変数依存条件は接近方向と有限境界を証明して枝を選ぶ。
    // それ以外は変数非依存条件だけ各枝へ分配し，孤立点への形式代入を避ける。
    if (isHead(expression, builtins, BuiltinId::Cases)) {
        if (positiveInfinitePoint || negativeInfinitePoint) {
            if (const auto partition=detail::partitionRealCases(expression,variable,builtins,mathematics)) {
                const auto selected=negativeInfinitePoint ? partition->cells.front():partition->cells.back();
                if (!selected) return unresolved(expression,variable,point,direction,builtins);
                const auto branch=detail::caseBranchView(expression.asCall().arguments[*selected],builtins);
                mathematics::AssumptionSet local=assumptions;local.add(mathematics::elementOf(Expr{variable},mathematics::NumericDomain::Real));
                const Expr edge=partition->boundaries.empty() ? integer(0):rational(negativeInfinitePoint ? partition->boundaries.front():partition->boundaries.back());
                local.add(mathematics::relation(negativeInfinitePoint ? mathematics::RelationKind::Less:mathematics::RelationKind::Greater,Expr{variable},edge));
                return limitCore(simplify(*branch->value,builtins,mathematics,angles,local),variable,point,direction,builtins,mathematics,angles,infinity,local,complexInfinity,indeterminate,depth+1);
            }
        }
        // D等の前処理で途中から現れたCasesも，同じ有限境界の判定で片側の枝を選ぶ。
        // 孤立点の枝や閉境界の値は極限へ持ち込まない。
        const auto sideLimit = [&](LimitDirection side) -> std::optional<Expr> {
            const auto value = detail::selectRationalCaseSide(expression, variable, point,
                side == LimitDirection::Right, builtins, mathematics);
            if (!value)
                return std::nullopt;
            mathematics::AssumptionSet local = assumptions;
            local.add(mathematics::elementOf(Expr{variable}, mathematics::NumericDomain::Real));
            local.add(mathematics::relation(side == LimitDirection::Right
                    ? mathematics::RelationKind::Greater : mathematics::RelationKind::Less,
                Expr{variable}, point));
            const Expr prepared = simplification::Simplifier{}.simplify(*value,
                simplification::SimplificationContext{builtins, mathematics, angles, local});
            return limitCore(prepared, variable, point, side, builtins, mathematics, angles,
                infinity, local, complexInfinity, indeterminate, depth + 1);
        };
        if (direction != LimitDirection::TwoSided) {
            if (const auto value = sideLimit(direction))
                return *value;
        }
        else {
            const auto left = sideLimit(LimitDirection::Left);
            const auto right = sideLimit(LimitDirection::Right);
            const auto completed = [&](auto&& self, const Expr& value) -> bool {
                if (isHead(value, builtins, BuiltinId::Limit)
                    || isHead(value, builtins, BuiltinId::Derivative))
                    return false;
                if (value.isCall()) {
                    for (const Expr& argument : value.asCall().arguments)
                        if (!self(self, argument))
                            return false;
                }
                else if (value.isArray()) {
                    for (std::size_t i = 0; i < value.asArray().size(); ++i)
                        if (!self(self, value.asArray().element(i)))
                            return false;
                }
                else if (value.isList()) {
                    for (const Expr& element : value.asList().elements)
                        if (!self(self, element))
                            return false;
                }
                return true;
            };
            if (left && right && completed(completed, *left) && completed(completed, *right)) {
                if (*left == *right)
                    return *left;
                if (indeterminate && limitValuesProvenDifferent(*left, *right,
                        builtins, mathematics, assumptions, infinity))
                    return Expr{*indeterminate};
            }
            if (left || right)
                return unresolved(expression, variable, point, direction, builtins);
        }
        const auto& sourceBranches = expression.asCall().arguments;
        std::vector<Expr> branches;
        branches.reserve(sourceBranches.size());
        for (const Expr& branchExpression : sourceBranches) {
            if (!isHead(branchExpression, builtins, BuiltinId::CaseBranch)
                || branchExpression.asCall().arguments.empty()
                || branchExpression.asCall().arguments.size() > 2)
                return unresolved(expression, variable, point, direction, builtins);
            const auto& branch = branchExpression.asCall().arguments;
            if (branch.size() == 2 && containsSymbol(branch[1], variable))
                return unresolved(expression, variable, point, direction, builtins);
            Expr value = limitCore(
                branch[0], variable, point, direction, builtins, mathematics, angles,
                infinity, assumptions, complexInfinity, indeterminate, depth + 1);
            if (branch.size() == 2)
                branches.push_back(detail::makeCaseBranch(builtins, std::move(value), branch[1]));
            else
                branches.push_back(detail::makeCaseBranch(builtins, std::move(value)));
        }
        return detail::makeCases(builtins, std::move(branches));
    }

    // 実引数が無限大へ走る周期三角函数は単一の極限値を持たない。
    // これは「未実装」ではなく不存在を証明できる場合なので，Evaluatorから
    // Indeterminate atomが渡されていればそれを返す。有限点の二側極限では，
    // どちらか一方で無限振動を証明できれば二側極限の不存在も確定する。
    if (expression.isCall() && expression.asCall().arguments.size() == 1) {
        const auto* definition = builtins.find(expression.asCall().head);
        if (definition && isOscillatoryPeriodicBuiltin(definition->id) && indeterminate) {
            const Expr& argument = expression.asCall().arguments[0];
            if (direction == LimitDirection::TwoSided
                && !isInfinity(point, infinity)
                && !isNegativeInfinity(point, builtins, infinity)) {
                Expr left = limitCore(argument, variable, point, LimitDirection::Left,
                    builtins, mathematics, angles, infinity, assumptions, complexInfinity,
                    indeterminate, depth + 1);
                if (isSignedInfinity(left, builtins, infinity))
                    return Expr{*indeterminate};
                Expr right = limitCore(argument, variable, point, LimitDirection::Right,
                    builtins, mathematics, angles, infinity, assumptions, complexInfinity,
                    indeterminate, depth + 1);
                if (isSignedInfinity(right, builtins, infinity))
                    return Expr{*indeterminate};
            }
            else {
                Expr inner = limitCore(argument, variable, point, direction,
                    builtins, mathematics, angles, infinity, assumptions, complexInfinity,
                    indeterminate, depth + 1);
                if (isSignedInfinity(inner, builtins, infinity))
                    return Expr{*indeterminate};
            }
        }
    }

    const bool atPositiveInfinity = isInfinity(point, infinity);
    const bool atNegativeInfinity = isNegativeInfinity(point, builtins, infinity);

    if (!atPositiveInfinity && !atNegativeInfinity) {
        const auto normalizedSide = [&](LimitDirection side) -> std::optional<Expr> {
            try {
                const expression::Symbol parameter{"$__mmcal_real_log_endpoint"};
                const auto normal = realLogEndpointNormalForm(expression, variable, point, side, parameter,
                    builtins, mathematics, angles, assumptions);
                if (!normal) return std::nullopt;
                auto local = assumptions;
                local.add(mathematics::elementOf(Expr{parameter}, mathematics::NumericDomain::Real));
                local.add(mathematics::relation(mathematics::RelationKind::Greater, Expr{parameter}, integer(0)));
                Expr result = limitCore(*normal, parameter, integer(0), LimitDirection::Right,
                    builtins, mathematics, angles, infinity, local, complexInfinity, indeterminate, depth + 1);
                if (containsFreeLimitSymbol(result, parameter, builtins)
                    || isHead(result, builtins, BuiltinId::Limit)) return std::nullopt;
                return result;
            }
            catch (const error::CalcError& exception) {
                if (!recoverableSpeculativeError(exception.type())) throw;
                return std::nullopt;
            }
        };
        if (direction != LimitDirection::TwoSided) {
            if (const auto result = normalizedSide(direction)) return *result;
        }
        else {
            const auto left = normalizedSide(LimitDirection::Left);
            const auto right = normalizedSide(LimitDirection::Right);
            if (left && right && *left == *right) return *left;
            if (left && right && indeterminate && limitValuesProvenDifferent(*left, *right,
                    builtins, mathematics, assumptions, infinity)) return Expr{*indeterminate};
        }
        try {
            Expr regularized = regularizeGammaPoles(expression, variable, point,
                builtins, mathematics, angles, assumptions);
            if (regularized != expression) {
                regularized = flattenLocalQuotients(regularized, builtins);
                // 積の極や留数には先頭項だけが必要である。
                // 加法的な相殺に既存の保護付き展開が必要な場合を除き，
                // 高階のPuiseux型Gamma係数を計算しない。
                if (!hasAdditiveCombination(expression, builtins)) {
                    try {
                        bool incompatiblePoleDirection = false;
                        if (auto value = localSeriesLimit(regularized, variable, point,
                                builtins, mathematics, angles, assumptions, direction, infinity, 0,
                                &incompatiblePoleDirection))
                            return *value;
                        if (incompatiblePoleDirection)
                            return unresolved(expression, variable, point, direction, builtins);
                    }
                    catch (const error::CalcError& exception) {
                        if (!recoverableSpeculativeError(exception.type()))
                            throw;
                    }
                }
                // +/-Infinityの項に分ける前に局所展開全体を結合し，
                // 可除なGamma/psiの極で相殺を失わないようにする。
                if (auto value = localSeriesLimit(regularized, variable, point,
                        builtins, mathematics, angles, assumptions, direction, infinity))
                    return isHead(*value, builtins, BuiltinId::Limit)
                        ? unresolved(expression, variable, point, direction, builtins) : *value;
                Expr result = limitCore(regularized, variable, point, direction,
                    builtins, mathematics, angles, infinity, assumptions,
                    complexInfinity, indeterminate, depth + 1);
                return isHead(result, builtins, BuiltinId::Limit)
                    ? unresolved(expression, variable, point, direction, builtins) : result;
            }
        }
        catch (const error::CalcError& exception) {
            if (!recoverableSpeculativeError(exception.type()))
                throw;
        }
    }

    if (expression.isCall() && expression.asCall().arguments.size() == 1) {
        const auto* function = mathematics.findFunction(expression.asCall().head);
        if (function && function->definednessRule == mathematics::FunctionDefinednessRule::GammaPoles) {
            const Expr inner = limitCore(expression.asCall().arguments[0], variable, point,
                direction, builtins, mathematics, angles, infinity, assumptions,
                complexInfinity, indeterminate, depth + 1);
            const Expr candidate = Expr::call(expression.asCall().head, {inner});
            if (!containsLimitSentinel(inner, builtins, infinity, complexInfinity, indeterminate)
                && !isHead(inner, builtins, BuiltinId::Limit)
                && domainConditionsHold(candidate, builtins, mathematics, assumptions)
                && gammaValuesKnownDefined(candidate, builtins, mathematics, angles, assumptions))
                return simplify(builtins::evaluateSpecialFunction(
                    builtins.find(expression.asCall().head)->id, {&inner, 1},
                    builtins, mathematics, angles),
                    builtins, mathematics, angles, assumptions);
            return unresolved(expression, variable, point, direction, builtins);
        }
    }

    // base->1なら，十分近くではprincipal Logのbranch cutと0を避ける。
    // 有限点でもbase^exponent=exp(exponent Log(base))へ写し，exponent単独の
    // 極限が存在しない1^Infinity型を積の極限として証明する。
    if (isHead(expression, builtins, BuiltinId::Power)
        && expression.asCall().arguments.size() == 2) {
        const Expr& base = expression.asCall().arguments[0];
        const Expr& exponent = expression.asCall().arguments[1];
        // x^(1/x)は正の実側から零へ近づく。この側ではlog[x]/xが-Infinityへ向かう。
        // 負の側では実数値が離散的にしか存在しないため，両側や左側の極限にはこの規則を使わない。
        if (direction == LimitDirection::Right && isZero(point)
            && sameVariable(base, variable)
            && isHead(exponent, builtins, BuiltinId::Divide)
            && exponent.asCall().arguments.size() == 2
            && expression::exact::realRational(exponent.asCall().arguments[0])
                == Rational{BigInt{1}}
            && sameVariable(exponent.asCall().arguments[1], variable))
            return integer(0);
        Expr baseLimit = limitCore(
            base, variable, point, direction,
            builtins, mathematics, angles, infinity, assumptions,
            complexInfinity, indeterminate, depth + 1);
        if (isExactOne(baseLimit)) {
            Expr logarithmicExponent = simplify(
                call(builtins, BuiltinId::Multiply,
                    {exponent, call(builtins, BuiltinId::Log, {base})}),
                builtins, mathematics, angles, assumptions);
            Expr exponentResult = limitCore(
                logarithmicExponent, variable, point, direction,
                builtins, mathematics, angles, infinity, assumptions,
                complexInfinity, indeterminate, depth + 1);
            if (isInfinity(exponentResult, infinity))
                return Expr{infinity};
            if (isNegativeInfinity(exponentResult, builtins, infinity))
                return integer(0);
            if (!isHead(exponentResult, builtins, BuiltinId::Limit)
                && !isExceptionalLimitValue(
                    exponentResult, complexInfinity, indeterminate)) {
                return fullSimplify(
                    call(builtins, BuiltinId::Exp, {std::move(exponentResult)}),
                    builtins, mathematics, angles, assumptions);
            }
        }
    }

    // 線形な外側構造は先に分解する。improper integralの原始函数で
    // -exp[-x] や atan[x]-atan[0] を無用に未評価へ落とさない。
    if (expression.isCall()) {
        const auto* outer = builtins.find(expression.asCall().head);
        const auto& arguments = expression.asCall().arguments;
        if (outer && outer->id == BuiltinId::Negate && arguments.size() == 1) {
            Expr inner = limitCore(arguments[0], variable, point, direction,
                builtins, mathematics, angles, infinity, assumptions, complexInfinity, indeterminate, depth + 1);
            if (isExceptionalLimitValue(inner, complexInfinity, indeterminate))
                return inner;
            if (!isHead(inner, builtins, BuiltinId::Limit))
                return negate(std::move(inner), builtins, mathematics, angles, assumptions);
        }
        if (outer && (outer->id == BuiltinId::Add || outer->id == BuiltinId::Subtract)) {
            std::vector<Expr> values;
            values.reserve(arguments.size());
            bool decomposable = true;
            bool positiveInfinitySeen = false;
            bool negativeInfinitySeen = false;
            bool boundedUnresolvedSeen = false;
            for (std::size_t i = 0; i < arguments.size(); ++i) {
                const Expr& argument = arguments[i];
                Expr value = limitCore(argument, variable, point, direction,
                    builtins, mathematics, angles, infinity, assumptions, complexInfinity, indeterminate, depth + 1);
                if (isHead(value, builtins, BuiltinId::Limit)
                    || isExceptionalLimitValue(value, complexInfinity, indeterminate)) {
                    if ((atPositiveInfinity || atNegativeInfinity)
                        && isBoundedRealTrigFactor(argument, variable, builtins)) {
                        boundedUnresolvedSeen = true;
                        continue;
                    }
                    decomposable = false;
                    break;
                }
                if (outer->id == BuiltinId::Subtract && i == 1)
                    value = negate(std::move(value), builtins, mathematics, angles, assumptions);
                positiveInfinitySeen |= isInfinity(value, infinity);
                negativeInfinitySeen |= isNegativeInfinity(value, builtins, infinity);
                values.push_back(std::move(value));
            }
            if (boundedUnresolvedSeen && !positiveInfinitySeen && !negativeInfinitySeen)
                decomposable = false;
            if (decomposable && !(positiveInfinitySeen && negativeInfinitySeen)) {
                if (positiveInfinitySeen)
                    return Expr{infinity};
                if (negativeInfinitySeen)
                    return negate(Expr{infinity}, builtins, mathematics, angles, assumptions);
                const BuiltinId combinedId = outer->id == BuiltinId::Subtract
                    ? BuiltinId::Add : outer->id;
                return simplify(call(builtins, combinedId, std::move(values)),
                    builtins, mathematics, angles, assumptions);
            }
            // 未解決項やInfinity-Infinityは，後段の局所Seriesで相殺を調べる余地を残す。
        }
        if (outer && outer->id == BuiltinId::Divide && arguments.size() == 2) {
            Expr numerator = limitCore(arguments[0], variable, point, direction,
                builtins, mathematics, angles, infinity, assumptions, complexInfinity, indeterminate, depth + 1);
            Expr denominator = limitCore(arguments[1], variable, point, direction,
                builtins, mathematics, angles, infinity, assumptions, complexInfinity, indeterminate, depth + 1);
            const bool numeratorFinite = !isHead(numerator, builtins, BuiltinId::Limit)
                && !isInfinity(numerator, infinity)
                && !isNegativeInfinity(numerator, builtins, infinity)
                && !isExceptionalLimitValue(numerator, complexInfinity, indeterminate);
            const bool denominatorFinite = !isHead(denominator, builtins, BuiltinId::Limit)
                && !isInfinity(denominator, infinity)
                && !isNegativeInfinity(denominator, builtins, infinity)
                && !isExceptionalLimitValue(denominator, complexInfinity, indeterminate);
            if (numeratorFinite && denominatorFinite && !isZero(denominator))
                return divide(std::move(numerator), std::move(denominator),
                    builtins, mathematics, angles, assumptions);

            const bool denominatorInfinite = isSignedInfinity(
                denominator, builtins, infinity);
            if (denominatorInfinite
                && (numeratorFinite
                    || isBoundedRealTrigFactor(arguments[0], variable, builtins)))
                return integer(0);

            if (isSignedInfinity(numerator, builtins, infinity)
                && denominatorFinite) {
                if (const auto finiteDenominator = expression::exact::realRational(denominator);
                    finiteDenominator && !finiteDenominator->isZero()) {
                    int sign = isNegativeInfinity(numerator, builtins, infinity) ? -1 : 1;
                    sign *= rationalSign(*finiteDenominator);
                    return signedInfinity(
                        sign, builtins, mathematics, angles, infinity, assumptions);
                }
            }

            // 共通分母が±Infinityへ走る和は項別の商へ分配し，各項の極限が
            // すべて証明できた場合だけ再結合する。bounded/xのsqueezeもここで効く。
            if (denominatorInfinite
                && (isHead(arguments[0], builtins, BuiltinId::Add)
                    || isHead(arguments[0], builtins, BuiltinId::Subtract))) {
                const bool subtraction = isHead(
                    arguments[0], builtins, BuiltinId::Subtract);
                std::vector<Expr> values;
                bool decomposable = true;
                bool positiveInfinitySeen = false;
                bool negativeInfinitySeen = false;
                for (const Expr& term : arguments[0].asCall().arguments) {
                    Expr quotient = call(
                        builtins, BuiltinId::Divide, {term, arguments[1]});
                    Expr value = limitCore(
                        quotient, variable, point, direction,
                        builtins, mathematics, angles, infinity, assumptions,
                        complexInfinity, indeterminate, depth + 1);
                    if (isHead(value, builtins, BuiltinId::Limit)
                        || isExceptionalLimitValue(
                            value, complexInfinity, indeterminate)) {
                        decomposable = false;
                        break;
                    }
                    if (subtraction && values.size() == 1)
                        value = negate(
                            std::move(value), builtins, mathematics, angles, assumptions);
                    positiveInfinitySeen |= isInfinity(value, infinity);
                    negativeInfinitySeen |= isNegativeInfinity(value, builtins, infinity);
                    values.push_back(std::move(value));
                }
                if (decomposable && !(positiveInfinitySeen && negativeInfinitySeen)) {
                    if (positiveInfinitySeen)
                        return Expr{infinity};
                    if (negativeInfinitySeen)
                        return negate(
                            Expr{infinity}, builtins, mathematics, angles, assumptions);
                    return simplify(
                        call(builtins, BuiltinId::Add, std::move(values)),
                        builtins, mathematics, angles, assumptions);
                }
            }
        }
        if (outer && outer->id == BuiltinId::Multiply) {
            // 実有理函数を引数に取るsin/cosは実軸上で絶対値1以下なので，
            // もう一方のfactorが0へ収束する2因子積はsqueeze theoremで0となる。
            if (arguments.size() == 2) {
                for (std::size_t boundedIndex = 0; boundedIndex < 2; ++boundedIndex) {
                    if (!isBoundedRealTrigFactor(arguments[boundedIndex], variable, builtins))
                        continue;
                    Expr vanishing = limitCore(arguments[1 - boundedIndex], variable, point, direction,
                        builtins, mathematics, angles, infinity, assumptions, complexInfinity,
                        indeterminate, depth + 1);
                    if (isZero(vanishing))
                        return integer(0);
                }
            }

            // すべてのfactorが有限極限へ収束する場合は通常の積へ戻す。
            // また，±Infinityとexact real rationalな非零有限因子だけから成る場合は，
            // 符号をexactに合成して無限大を確定する。0*Infinityや符号不明な有限因子は
            // 不定形として後段のSeries等へ残す。
            std::vector<Expr> values;
            values.reserve(arguments.size());
            bool unresolvedFactor = false;
            std::size_t infinityFactors = 0;
            int productSign = 1;
            bool finiteFactorsHaveKnownRealSign = true;
            bool zeroFactor = false;
            const mathematics::KnowledgeContext knowledge{
                builtins, mathematics, assumptions};
            for (const Expr& argument : arguments) {
                Expr value = limitCore(argument, variable, point, direction,
                    builtins, mathematics, angles, infinity, assumptions, complexInfinity, indeterminate, depth + 1);
                if (isHead(value, builtins, BuiltinId::Limit)
                    || isExceptionalLimitValue(value, complexInfinity, indeterminate)) {
                    unresolvedFactor = true;
                    break;
                }
                if (isInfinity(value, infinity)) {
                    ++infinityFactors;
                    continue;
                }
                if (isNegativeInfinity(value, builtins, infinity)) {
                    ++infinityFactors;
                    productSign = -productSign;
                    continue;
                }
                if (const auto rationalValue = expression::exact::realRational(value)) {
                    if (rationalValue->isZero())
                        zeroFactor = true;
                    else
                        productSign *= rationalSign(*rationalValue);
                }
                else {
                    const auto positive = knowledge.prove(mathematics::relation(
                        mathematics::RelationKind::Greater, value, integer(0)));
                    const auto negative = knowledge.prove(mathematics::relation(
                        mathematics::RelationKind::Less, value, integer(0)));
                    if (negative == mathematics::TruthValue::True)
                        productSign = -productSign;
                    else if (positive != mathematics::TruthValue::True)
                        finiteFactorsHaveKnownRealSign = false;
                }
                values.push_back(std::move(value));
            }
            if (!unresolvedFactor && infinityFactors == 0)
                return simplify(call(builtins, BuiltinId::Multiply, std::move(values)),
                    builtins, mathematics, angles, assumptions);
            if (!unresolvedFactor && infinityFactors > 0 && !zeroFactor
                && finiteFactorsHaveKnownRealSign)
                return signedInfinity(productSign,
                    builtins, mathematics, angles, infinity, assumptions);
        }
    }

    if (atPositiveInfinity || atNegativeInfinity) {
        if (auto rationalLimit = rationalFunctionInfiniteLimit(
                expression, variable, atNegativeInfinity,
                builtins, mathematics, angles, infinity, assumptions))
            return *rationalLimit;
        if (auto exponentialProduct = reduceExponentiallyScaledRationalProductAtInfinity(
                expression, variable, atNegativeInfinity, builtins)) {
            Expr result = limitCore(
                *exponentialProduct, variable, point, direction,
                builtins, mathematics, angles, infinity, assumptions,
                complexInfinity, indeterminate, depth + 1);
            if (!isHead(result, builtins, BuiltinId::Limit))
                return result;
        }
        if (isHead(expression, builtins, BuiltinId::Divide)
            && expression.asCall().arguments.size() == 2) {
            const auto numeratorSlope = affinePlusBoundedTrigSlope(
                expression.asCall().arguments[0], variable, builtins);
            const auto denominatorSlope = affinePlusBoundedTrigSlope(
                expression.asCall().arguments[1], variable, builtins);
            if (numeratorSlope && denominatorSlope && !denominatorSlope->isZero())
                return rational(*numeratorSlope / *denominatorSlope);
        }
        if (auto radicalLimit = quadraticRadicalInfiniteLimit(
                expression, variable, builtins, infinity))
            return *radicalLimit;
        if (auto radicalRatio = quadraticRadicalRatioInfiniteLimit(
                expression, variable, atNegativeInfinity,
                builtins, mathematics, angles, assumptions))
            return *radicalRatio;

        // sqrt[quadratic] +/- affine のInfinity-Infinity型は共役で有理化し，
        // xでscaleしてから通常のlimit kernelへ戻す。+Infinityではx>0が最終的に
        // 保証されるため sqrt(P)/x = sqrt(P/x^2) をbranch安全に使える。
        Expr radicalCandidate = expression;
        if (atNegativeInfinity) {
            Expr reflectedVariable = simplify(
                call(builtins, BuiltinId::Negate, {Expr{variable}}),
                builtins, mathematics, angles, assumptions);
            if (auto reflected = substituteLimitFreeSymbol(
                    expression, variable, reflectedVariable, builtins))
                radicalCandidate = simplify(
                    std::move(*reflected), builtins, mathematics, angles, assumptions);
        }
        if (auto rationalized = rationalizeQuadraticRadicalSubexpressionAtPositiveInfinity(
                radicalCandidate, variable,
                builtins, mathematics, angles, assumptions, true)) {
            Expr result = limitCore(
                *rationalized, variable, Expr{infinity}, direction,
                builtins, mathematics, angles, infinity, assumptions,
                complexInfinity, indeterminate, depth + 1);
            if (!isHead(result, builtins, BuiltinId::Limit))
                return result;
        }

        // +Infinity seriesはt=1/x, t->0+へ写す既存Series kernelを共有する。
        // 先頭Laurent/Puiseux項の相殺が有限値へ落ちる場合だけexactに確定する。
        // -Infinityはx->-xで同じkernelへ送る。
        try {
            if (auto seriesLimit = infinitySeriesLimit(
                    expression, variable, atNegativeInfinity,
                    builtins, mathematics, angles, infinity, assumptions))
                return *seriesLimit;
        }
        catch (const error::CalcError& exception) {
            if (!recoverableSpeculativeError(exception.type()))
                throw;
        }

        // 古典的な積分函数は分岐に依存するが，実軸上の漸近形は厳密に扱える。
        // Ei(x)はx->+Infinityでexp(x)/xに漸近し，x->-Infinityでは零へ向かう。
        if (isUnaryFunctionOfVariable(
                expression, variable, builtins, BuiltinId::ExponentialIntegralEi))
            return atNegativeInfinity ? integer(0) : Expr{infinity};

        // Ci(x)の主値は正の実軸で零へ向かう。負の実軸の分岐切断ではCi(-r)=Ci(r)+I Pi，r>0であり，
        // x->-Infinityの極限は厳密にI Piとなる。
        if (isUnaryFunctionOfVariable(
                expression, variable, builtins, BuiltinId::CosineIntegralCi))
            return atNegativeInfinity
                ? imaginaryPi(builtins, mathematics, angles, assumptions)
                : integer(0);
        // DLMF 6.2.14より，実軸上でSi(x)->+/-Pi/2となる。
        if (isUnaryFunctionOfVariable(
                expression, variable, builtins, BuiltinId::SineIntegralSi)) {
            Expr halfPi = divide(Expr{mathematics.findConstant(mathematics::ConstantId::Pi)->symbol},
                integer(2), builtins, mathematics, angles, assumptions);
            return atNegativeInfinity
                ? negate(std::move(halfPi), builtins, mathematics, angles, assumptions)
                : halfPi;
        }

        // DLMF 7.2.9より，Fresnel CとSはともに+Infinityで1/2へ向かい，どちらも奇函数である。
        if (isUnaryFunctionOfVariable(
                expression, variable, builtins, BuiltinId::FresnelC)
            || isUnaryFunctionOfVariable(
                expression, variable, builtins, BuiltinId::FresnelS))
            return rational(atNegativeInfinity
                ? Rational{BigInt{-1}, BigInt{2}}
                : Rational{BigInt{1}, BigInt{2}});


        // li(x)=Ei(Log(x))は正の実軸で+Infinityへ向かう。
        // 主値の枝でx->-InfinityならLog(x)=log|x|+I Piとなり，
        // |Ei(Log(x))|は|x|/|Log(x)|程度で無限に増えるが，値は複素数である。
        // mmCalにはまだDirectedInfinityがないため，実数値を作らず絶対値の非有界性を示す保守的な拡張
        // 複素数の結果としてComplexInfinityを返す。
        if (isUnaryFunctionOfVariable(
                expression, variable, builtins, BuiltinId::LogarithmicIntegralLi)) {
            if (!atNegativeInfinity)
                return Expr{infinity};
            if (complexInfinity)
                return Expr{*complexInfinity};
        }

        if (expression.isCall() && expression.asCall().arguments.size() == 1) {
            const auto* definition = builtins.find(expression.asCall().head);
            const Expr& argument = expression.asCall().arguments[0];
            if (definition) {
                if (definition->id == BuiltinId::Exp) {
                    if (const auto sign = polynomialSignAtInfinity(
                            argument, variable, atNegativeInfinity, builtins))
                        return *sign > 0 ? Expr{infinity} : integer(0);
                }
                const auto slope = affineSlopeAtInfinity(argument, variable, builtins);
                const int infinitySign = atNegativeInfinity ? -1 : 1;
                if (slope && !slope->isZero()) {
                    const int argumentSign = rationalSign(*slope) * infinitySign;
                    switch (definition->id) {
                    case BuiltinId::Exp:
                        return argumentSign > 0 ? Expr{infinity} : integer(0);
                    case BuiltinId::Log:
                        if (argumentSign > 0)
                            return Expr{infinity};
                        break;
                    case BuiltinId::Atan:
                        return inverseHalfTurn(argumentSign < 0,
                            builtins, mathematics, angles, assumptions);
                    case BuiltinId::Tanh:
                    case BuiltinId::Erf:
                        return integer(argumentSign > 0 ? 1 : -1);
                    case BuiltinId::Erfc:
                        return integer(argumentSign > 0 ? 0 : 2);
                    case BuiltinId::Asinh:
                        return signedInfinity(argumentSign,
                            builtins, mathematics, angles, infinity, assumptions);
                    case BuiltinId::Sqrt:
                        // principal sqrtは正実軸上で非負であり，
                        // 引数が+Infinityへ走る場合だけ実の+Infinityへ発散する。
                        // 負実軸側はprincipal branch上で虚方向へ発散するため，
                        // DirectedInfinityを持たない現在は未解決に残す。
                        if (argumentSign > 0)
                            return Expr{infinity};
                        break;
                    default:
                        break;
                    }
                }
            }
        }

        // ここで確定しない商は，下段の安全な点代入とL'Hopital候補へ回す。
    }

    const auto rationalPoint = expression::exact::realRational(point);
    if (rationalPoint) {
        if (rationalPoint->isZero()) {
            // 実軸上でEi(x)=gamma+log|x|+O(x)なので，対数的特異点での左右の実極限はともに-Infinity
            // となる。
            if (isUnaryFunctionOfVariable(
                    expression, variable, builtins, BuiltinId::ExponentialIntegralEi))
                return negate(Expr{infinity}, builtins, mathematics, angles, assumptions);

            // Ci(z)=gamma+Log(z)+O(z^2)を使う。右側では実数の-Infinity，
            // 左側では主値分岐の有界な項I Piが加わる。どちらの方向の極限も-Infinityであり，
            // 両側の実極限も一致する。
            if (isUnaryFunctionOfVariable(
                    expression, variable, builtins, BuiltinId::CosineIntegralCi))
                return negate(Expr{infinity}, builtins, mathematics, angles, assumptions);

            // li(x)=Ei(Log(x))は，複素主値函数では零が分岐点でも，
            // 左右いずれの実側からも原点で零へ向かう。
            if (isUnaryFunctionOfVariable(
                    expression, variable, builtins, BuiltinId::LogarithmicIntegralLi))
                return integer(0);
            // Si，Fresnel C，Fresnel Sは整な奇函数であり，零で消える。
            if (isUnaryFunctionOfVariable(
                    expression, variable, builtins, BuiltinId::SineIntegralSi)
                || isUnaryFunctionOfVariable(
                    expression, variable, builtins, BuiltinId::FresnelC)
                || isUnaryFunctionOfVariable(
                    expression, variable, builtins, BuiltinId::FresnelS))
                return integer(0);
        }

        // li(x)=Ei(Log(x))であり，t->0の左右の実側からEi(t)->-Infinityとなる。
        // したがってli(1)自体は未定義でも，x=1での左右極限と両側の実極限は-Infinityとなる。
        if (*rationalPoint == Rational{BigInt{1}}
            && isUnaryFunctionOfVariable(
                expression, variable, builtins, BuiltinId::LogarithmicIntegralLi))
            return negate(Expr{infinity}, builtins, mathematics, angles, assumptions);

        // DLMF 4.37.24: principal atanh(x)=1/2 Log((1+x)/(1-x))。
        // 実定義域(-1,1)の内側からbranch pointへ近づく一側極限だけを
        // real Infinityとして確定する。反対側はprincipal branch cut上で
        // 虚部を伴うため，現在のInfinity sentinelでは表現しない。
        if (isUnaryFunctionOfVariable(expression, variable, builtins, BuiltinId::Atanh)) {
            if (*rationalPoint == Rational{BigInt{1}}
                && direction == LimitDirection::Left)
                return Expr{infinity};
            if (*rationalPoint == Rational{BigInt{-1}}
                && direction == LimitDirection::Right)
                return negate(Expr{infinity}, builtins, mathematics, angles, assumptions);
        }

        if (auto rationalLimit = rationalFunctionFiniteLimit(
                expression, variable, *rationalPoint, direction,
                builtins, mathematics, angles, infinity, assumptions))
            return *rationalLimit;

        // principal Logの実軸右極限。左側は -Infinity + I Pi となるため、
        // 現在のInfinity sentinelで複素無限大を捏造せず未評価に残す。
        if (rationalPoint->isZero() && direction == LimitDirection::Right
            && isHead(expression, builtins, BuiltinId::Log)
            && expression.asCall().arguments.size() == 1
            && expression.asCall().arguments[0].isSymbol()
            && expression.asCall().arguments[0].asSymbol().sameIdentity(variable))
            return negate(Expr{infinity}, builtins, mathematics, angles, assumptions);

        // x^a log[x] -> 0 (x->0+, a>0)。improper integralのendpointで頻出し、
        // 実軸上の標準極限としてbranch安全に扱える。
        if (rationalPoint->isZero() && direction == LimitDirection::Right
            && isHead(expression, builtins, BuiltinId::Multiply)) {
            const auto& factors = expression.asCall().arguments;
            if (factors.size() == 2) {
                for (std::size_t logIndex = 0; logIndex < 2; ++logIndex) {
                    const Expr& logarithm = factors[logIndex];
                    const Expr& vanishing = factors[1 - logIndex];
                    if (!isHead(logarithm, builtins, BuiltinId::Log)
                        || logarithm.asCall().arguments.size() != 1
                        || !logarithm.asCall().arguments[0].isSymbol()
                        || !logarithm.asCall().arguments[0].asSymbol().sameIdentity(variable))
                        continue;
                    Rational exponent{BigInt{0}};
                    bool matched = false;
                    if (vanishing.isSymbol() && vanishing.asSymbol().sameIdentity(variable)) {
                        exponent = Rational{BigInt{1}};
                        matched = true;
                    }
                    else if (isHead(vanishing, builtins, BuiltinId::Power)
                        && vanishing.asCall().arguments.size() == 2
                        && vanishing.asCall().arguments[0].isSymbol()
                        && vanishing.asCall().arguments[0].asSymbol().sameIdentity(variable)) {
                        if (const auto value = expression::exact::realRational(vanishing.asCall().arguments[1])) {
                            exponent = *value;
                            matched = !exponent.isZero() && !exponent.numerator().isNegative();
                        }
                    }
                    if (matched)
                        return integer(0);
                }
            }
        }
    }

    // 既存の個別規則で決まらない有限点極限だけを，局所Seriesの先頭項で補完する。
    // 発散項やlog^kの定数次数が残る場合は推測せず，従来kernelへ処理を戻す。
    if (!isInfinity(point, infinity) && !isNegativeInfinity(point, builtins, infinity)) {
        try {
            if (auto seriesLimit = localSeriesLimit(
                    expression, variable, point,
                    builtins, mathematics, angles, assumptions, direction, infinity))
                return *seriesLimit;
        }
        catch (const error::CalcError& exception) {
            if (!recoverableSpeculativeError(exception.type()))
                throw;
        }
    }

    if (auto substituted = substitutedLimitCandidate(
            expression, variable, point,
            builtins, mathematics, angles, assumptions)) {
        // Infinityを部分式に残した形式代入は極限の証明ではない。
        // exp[Infinity]/Infinity等を値として漏らさず，不定形解析へ回す。
        if (!containsFreeLimitSymbol(*substituted, variable, builtins)
            && !containsLimitSentinel(
                *substituted, builtins, infinity, complexInfinity, indeterminate))
            return fullSimplify(
                std::move(*substituted), builtins, mathematics, angles, assumptions);
    }

    if (isHead(expression, builtins, BuiltinId::Divide)
        && expression.asCall().arguments.size() == 2) {
        Expr numerator = expression.asCall().arguments[0];
        Expr denominator = expression.asCall().arguments[1];
        for (std::size_t step = 0; step < maximumLHopitalSteps; ++step) {
            try {
                // 形式代入ではexp[Infinity]等がsentinelへ閉じないため，分子・分母の
                // 極限を既存kernelで証明し，0/0またはsigned Infinity/Infinityだけに適用する。
                Expr numeratorAt = limitCore(
                    numerator, variable, point, direction,
                    builtins, mathematics, angles, infinity, assumptions,
                    complexInfinity, indeterminate, depth + 1);
                Expr denominatorAt = limitCore(
                    denominator, variable, point, direction,
                    builtins, mathematics, angles, infinity, assumptions,
                    complexInfinity, indeterminate, depth + 1);
                const bool zeroOverZero = isZero(numeratorAt) && isZero(denominatorAt);
                const bool infinityOverInfinity =
                    isSignedInfinity(numeratorAt, builtins, infinity)
                    && isSignedInfinity(denominatorAt, builtins, infinity);
                if (!zeroOverZero && !infinityOverInfinity)
                    break;

                numerator = differentiateExpression(
                    numerator, variable, builtins, mathematics, angles);
                denominator = differentiateExpression(
                    denominator, variable, builtins, mathematics, angles);
                if (isHead(numerator, builtins, BuiltinId::Derivative)
                    || isHead(denominator, builtins, BuiltinId::Derivative))
                    break;
                Expr quotient = divide(numerator, denominator,
                    builtins, mathematics, angles, assumptions);
                Expr result = limitCore(
                    quotient, variable, point, direction,
                    builtins, mathematics, angles, infinity, assumptions,
                    complexInfinity, indeterminate, depth + 1);
                if (!isHead(result, builtins, BuiltinId::Limit)
                    && !isExceptionalLimitValue(
                        result, complexInfinity, indeterminate))
                    return result;
            }
            catch (const error::CalcError& exception) {
                if (!recoverableSpeculativeError(exception.type()))
                    throw;
                break;
            }
        }
    }

    if (expression.isCall()) {
        const auto* definition = builtins.find(expression.asCall().head);
        const auto& arguments = expression.asCall().arguments;
        if (definition && definition->id == BuiltinId::Multiply && arguments.size() == 2) {
            // x*log(x) -> 0 (x->0+) など、0*Infinity型の代表的な形は商へ直してL'Hopitalへ送る。
            for (std::size_t logIndex = 0; logIndex < 2; ++logIndex) {
                const Expr& logarithm = arguments[logIndex];
                const Expr& factor = arguments[1 - logIndex];
                if (!isHead(logarithm, builtins, BuiltinId::Log)
                    || logarithm.asCall().arguments.size() != 1)
                    continue;
                Expr rewritten = divide(logarithm,
                    divide(integer(1), factor, builtins, mathematics, angles, assumptions),
                    builtins, mathematics, angles, assumptions);
                Expr result = limitCore(rewritten, variable, point, direction,
                    builtins, mathematics, angles, infinity, assumptions, complexInfinity, indeterminate, depth + 1);
                if (!isHead(result, builtins, BuiltinId::Limit))
                    return result;
            }
        }
    }

    return unresolved(expression, variable, point, direction, builtins);
}

} // namespace

std::optional<Expr> tryRiemannSumLimit(const Expr& source,const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,const expression::Symbol& infinity) {
    return riemannSumCandidate(source,variable,builtins,mathematics,angles,infinity);
}

std::optional<Expr> derivativeAtElementaryBoundary(const Expr& source, const expression::Symbol& variable,
    const Expr& point, const evaluation::BuiltinRegistry& b, const mathematics::MathRegistry& m,
    const mathematics::AngleSemantics& angles) {
    if (!point.isNumber() || !point.asNumber().isReal()) return std::nullopt;
    mathematics::AssumptionSet real;
    real.add(mathematics::elementOf(Expr{variable}, mathematics::NumericDomain::Real));
    const auto left = puncturedGerm(source, variable, point, LimitDirection::Left, b, m, angles, real, true);
    const auto right = puncturedGerm(source, variable, point, LimitDirection::Right, b, m, angles, real, true);
    if (!left || !right)
        error::throwCalcError(error::CalcErrorType::Evaluation, "diff could not establish the local branch at the requested point");
    if (*left == source && *right == source) return std::nullopt;

    // Existence of f'(a) requires both one-sided difference quotients formed
    // with the source value f(a), including an isolated exceptional value.
    const Expr at = fullSimplify(substituteSymbol(source, variable, point), b, m, angles, real);
    const expression::Symbol infinity{"Infinity"};
    const auto slope = [&](const Expr& germ, LimitDirection side) {
        auto local = real;
        local.add(mathematics::relation(side == LimitDirection::Left ? mathematics::RelationKind::Less
            : mathematics::RelationKind::Greater, Expr{variable}, point));
        const Expr quotient = call(b, BuiltinId::Divide, {call(b, BuiltinId::Subtract, {germ, at}),
            call(b, BuiltinId::Subtract, {Expr{variable}, point})});
        return limitCore(simplify(quotient, b, m, angles, local), variable, point, side,
            b, m, angles, infinity, local, nullptr, nullptr, 0);
    };
    const auto lhs = slope(*left, LimitDirection::Left);
    const auto rhs = slope(*right, LimitDirection::Right);
    if (lhs == rhs && !isHead(lhs, b, BuiltinId::Limit) && !isSignedInfinity(lhs, b, infinity))
        return lhs;
    error::throwCalcError(error::CalcErrorType::Evaluation, "diff requires equal finite one-sided derivatives at the requested point");
}

Expr limitExpression(
    const Expr& expression,
    const expression::Symbol& variable,
    const Expr& point,
    LimitDirection direction,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const expression::Symbol& infinitySymbol,
    const mathematics::AssumptionSet& assumptions,
    const expression::Symbol* complexInfinitySymbol,
    const expression::Symbol* indeterminateSymbol) {
    if (direction == LimitDirection::TwoSided
        && isHead(expression, builtins, BuiltinId::Cases)
        && !isInfinity(point, infinitySymbol)
        && !isNegativeInfinity(point, builtins, infinitySymbol)) {
        // x依存Casesは点そのもののbranchを選ぶのではなく，左右から別々に
        // branchを確定して極限を比較する。境界値のclosed/open差を二側極限へ
        // 混ぜず，両側が同じと証明できた場合だけ値を返す。
        const auto directedLimit = [&](LimitDirection side) {
            mathematics::AssumptionSet directed = assumptions;
            directed.add(mathematics::elementOf(Expr{variable}, mathematics::NumericDomain::Real));
            directed.add(mathematics::relation(
                side == LimitDirection::Right
                    ? mathematics::RelationKind::Greater
                    : mathematics::RelationKind::Less,
                Expr{variable}, point));
            const Expr preparedSide = simplification::Simplifier{}.simplify(
                expression,
                simplification::SimplificationContext{builtins, mathematics, angles, directed});
            return limitCore(preparedSide, variable, point, side,
                builtins, mathematics, angles, infinitySymbol, directed,
                complexInfinitySymbol, indeterminateSymbol, 0);
        };

        Expr left = directedLimit(LimitDirection::Left);
        Expr right = directedLimit(LimitDirection::Right);
        if (!isHead(left, builtins, BuiltinId::Limit)
            && !isHead(right, builtins, BuiltinId::Limit)) {
            if (left == right)
                return left;
            if (indeterminateSymbol && limitValuesProvenDifferent(left, right,
                    builtins, mathematics, assumptions, infinitySymbol))
                return Expr{*indeterminateSymbol};
        }
    }

    mathematics::AssumptionSet local = assumptions;
    if (!isInfinity(point, infinitySymbol)
        && !isNegativeInfinity(point, builtins, infinitySymbol)
        && direction != LimitDirection::TwoSided) {
        local.add(mathematics::elementOf(Expr{variable}, mathematics::NumericDomain::Real));
        local.add(mathematics::relation(
            direction == LimitDirection::Right
                ? mathematics::RelationKind::Greater
                : mathematics::RelationKind::Less,
            Expr{variable}, point));
    }
    const Expr prepared = simplification::Simplifier{}.simplify(
        expression,
        simplification::SimplificationContext{builtins, mathematics, angles, local});
    return limitCore(prepared, variable, point, direction,
        builtins, mathematics, angles, infinitySymbol, local, complexInfinitySymbol,
        indeterminateSymbol, 0);
}

} // namespace mmcal::symbolic
