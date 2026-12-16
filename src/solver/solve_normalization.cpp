// Solve専用の副作用を持たないsemantic normalization
#include "solve_normalization.hpp"

#include "evaluation/builtin_registry.hpp"
#include "expression/array_utils.hpp"
#include "mathematics/definedness.hpp"
#include "mathematics/knowledge_context.hpp"
#include "solver_support.hpp"

#include <algorithm>
#include <utility>
#include <vector>

namespace mmcal::solver {
namespace {

using expression::Expr;
using evaluation::BuiltinId;

struct SignedTerm final {
    Expr expression;
    bool negative = false;
};

[[nodiscard]] bool closedConstant(
    const Expr& expression, const mathematics::MathRegistry& mathematics) {
    if (expression.isSymbol())
        return mathematics.findConstant(expression.asSymbol()) != nullptr;
    if (expression.isCall())
        return std::all_of(expression.asCall().arguments.begin(), expression.asCall().arguments.end(),
            [&](const auto& argument) { return closedConstant(argument, mathematics); });
    if (expression.isArray()) {
        const auto& array = expression.asArray();
        for (std::size_t i = 0; i < array.size(); ++i)
            if (!closedConstant(array.element(i), mathematics))
                return false;
        return true;
    }
    return expression.isNumber();
}

void appendTerms(
    const Expr& expression, bool negative,
    const evaluation::BuiltinRegistry& builtins,
    std::vector<SignedTerm>& terms) {
    if (builtins.isCallTo(expression, BuiltinId::Add)) {
        for (const auto& argument : expression.asCall().arguments)
            appendTerms(argument, negative, builtins, terms);
    }
    else if (builtins.isCallTo(expression, BuiltinId::Subtract)
        && expression.asCall().arguments.size() == 2) {
        appendTerms(expression.asCall().arguments[0], negative, builtins, terms);
        appendTerms(expression.asCall().arguments[1], !negative, builtins, terms);
    }
    else if (builtins.isCallTo(expression, BuiltinId::Negate)
        && expression.asCall().arguments.size() == 1)
        appendTerms(expression.asCall().arguments[0], !negative, builtins, terms);
    else
        terms.push_back({expression, negative});
}

[[nodiscard]] bool provedDefined(
    const Expr& expression,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::KnowledgeContext& knowledge) {
    const auto conditions = mathematics::expressionDomainConditions(
        expression, builtins, mathematics);
    return conditions && std::all_of(
        conditions->predicates().begin(), conditions->predicates().end(),
        [&](const auto& condition) {
            return knowledge.prove(condition) == mathematics::TruthValue::True;
        });
}

[[nodiscard]] Expr normalizeEquality(
    const Expr& expression,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const mathematics::AssumptionSet& assumptions) {
    if (expression.isArray()) {
        const auto& array = expression.asArray();
        std::vector<Expr> elements;
        elements.reserve(array.size());
        for (std::size_t i = 0; i < array.size(); ++i)
            elements.push_back(normalizeEquality(
                array.element(i), builtins, mathematics, angles, assumptions));
        return Expr::array(array.shape, std::move(elements));
    }
    if (!builtins.isCallTo(expression, BuiltinId::Equal)
        || expression.asCall().arguments.size() != 2
        || expressionNodeCount(expression, 256) > 256)
        return expression;

    const mathematics::KnowledgeContext knowledge{builtins, mathematics, assumptions};
    const auto simplify = [&](Expr value) {
        return simplifyForSolve(std::move(value), builtins, mathematics, angles, assumptions);
    };
    const auto sum = [&](const std::vector<Expr>& terms) {
        return terms.empty() ? integerExpr(0)
            : terms.size() == 1 ? terms.front()
            : simplify(builtinCall(builtins, BuiltinId::Add, terms));
    };
    const auto signedValue = [&](const SignedTerm& term) {
        return term.negative
            ? simplify(builtinCall(builtins, BuiltinId::Negate, {term.expression}))
            : term.expression;
    };

    std::vector<SignedTerm> terms;
    appendTerms(expression.asCall().arguments[0], false, builtins, terms);
    appendTerms(expression.asCall().arguments[1], true, builtins, terms);
    // 同じ項を消すときも，未定義な項を含む恒等式へ解を作らない。
    for (std::size_t i = 0; i < terms.size(); ++i) {
        if (!provedDefined(terms[i].expression, builtins, mathematics, knowledge))
            continue;
        for (std::size_t j = i + 1; j < terms.size(); ++j)
            if (terms[i].negative != terms[j].negative
                && terms[i].expression == terms[j].expression) {
                terms.erase(terms.begin() + j);
                terms.erase(terms.begin() + i);
                --i;
                break;
            }
    }

    std::vector<SignedTerm> variableTerms;
    std::vector<Expr> constantTerms;
    for (const auto& term : terms) {
        const auto facts = knowledge.facts(term.expression);
        if (closedConstant(term.expression, mathematics) && facts.exact && facts.isNumeric()
            && provedDefined(term.expression, builtins, mathematics, knowledge))
            constantTerms.push_back(signedValue(term));
        else
            variableTerms.push_back(term);
    }
    Expr constant = sum(constantTerms);

    // 共通の実指数因子は零にならない。各項から同じ因子を除けた場合だけ，
    // P(x) exp[Q(x)] の微分方程式を P(x)==0 と同じ経路へ接続する。
    if (constant.isNumber() && constant.asNumber().isZero() && !variableTerms.empty()) {
        const auto factorsOf = [&](const Expr& value) {
            return builtins.isCallTo(value, BuiltinId::Multiply)
                ? value.asCall().arguments : std::vector<Expr>{value};
        };
        for (const auto& factor : factorsOf(variableTerms.front().expression)) {
            if (!builtins.isCallTo(factor, BuiltinId::Exp)
                || knowledge.facts(factor).sign != mathematics::RealSign::Positive
                || !provedDefined(factor, builtins, mathematics, knowledge))
                continue;
            std::vector<SignedTerm> reduced;
            for (const auto& term : variableTerms) {
                auto factors = factorsOf(term.expression);
                const auto found = std::find(factors.begin(), factors.end(), factor);
                if (found == factors.end()) {
                    reduced.clear();
                    break;
                }
                factors.erase(found);
                Expr value = factors.empty() ? integerExpr(1)
                    : factors.size() == 1 ? factors.front()
                    : simplify(builtinCall(builtins, BuiltinId::Multiply, std::move(factors)));
                reduced.push_back({std::move(value), term.negative});
            }
            if (!reduced.empty()) {
                std::vector<Expr> residual;
                for (const auto& term : reduced)
                    residual.push_back(signedValue(term));
                return builtinCall(builtins, BuiltinId::Equal, {sum(residual), integerExpr(0)});
            }
        }
    }

    if (variableTerms.size() == 1) {
        Expr value = variableTerms.front().expression;
        // 既に f(x)==定数 の形なら，主値逆函数が使うtargetの表記を保つ。
        // 定数の外側の倍率や，左辺の和を整理する必要がある場合だけ移項する。
        if (value == expression.asCall().arguments[0]
            && closedConstant(expression.asCall().arguments[1], mathematics)
            && !builtins.isCallTo(value, BuiltinId::Multiply))
            return expression;
        Expr target = variableTerms.front().negative ? constant
            : simplify(builtinCall(builtins, BuiltinId::Negate, {constant}));
        // 確定した非零定数の倍率だけを除く。記号係数の零への退化は残す。
        if (builtins.isCallTo(value, BuiltinId::Multiply)) {
            std::vector<Expr> scales;
            std::vector<Expr> rest;
            for (const auto& factor : value.asCall().arguments) {
                const auto facts = knowledge.facts(factor);
                if (closedConstant(factor, mathematics) && facts.exact && facts.isNumeric()
                    && (facts.sign == mathematics::RealSign::Positive
                        || facts.sign == mathematics::RealSign::Negative)
                    && provedDefined(factor, builtins, mathematics, knowledge))
                    scales.push_back(factor);
                else
                    rest.push_back(factor);
            }
            if (!scales.empty() && !rest.empty()) {
                Expr scale = scales.size() == 1 ? scales.front()
                    : simplify(builtinCall(builtins, BuiltinId::Multiply, std::move(scales)));
                value = rest.size() == 1 ? rest.front()
                    : simplify(builtinCall(builtins, BuiltinId::Multiply, std::move(rest)));
                target = simplify(builtinCall(builtins, BuiltinId::Divide, {target, scale}));
            }
        }
        return builtinCall(builtins, BuiltinId::Equal, {std::move(value), std::move(target)});
    }

    if (variableTerms.size() == 2 && constant.isNumber() && constant.asNumber().isZero()) {
        const auto& first = variableTerms[0];
        const auto& second = variableTerms[1];
        if (first.negative != second.negative
            && builtins.isCallTo(first.expression, BuiltinId::Exp)
            && builtins.isCallTo(second.expression, BuiltinId::Exp)
            && first.expression.asCall().arguments.size() == 1
            && second.expression.asCall().arguments.size() == 1) {
            const Expr& left = first.expression.asCall().arguments.front();
            const Expr& right = second.expression.asCall().arguments.front();
            if (knowledge.facts(left).isProvablyReal() && knowledge.facts(right).isProvablyReal()
                && provedDefined(left, builtins, mathematics, knowledge)
                && provedDefined(right, builtins, mathematics, knowledge))
                return builtinCall(builtins, BuiltinId::Equal, {left, right});
        }
        const bool sinCos = (builtins.isCallTo(first.expression, BuiltinId::Sin)
                && builtins.isCallTo(second.expression, BuiltinId::Cos))
            || (builtins.isCallTo(first.expression, BuiltinId::Cos)
                && builtins.isCallTo(second.expression, BuiltinId::Sin));
        if (sinCos && first.expression.asCall().arguments.size() == 1
            && second.expression.asCall().arguments.size() == 1
            && first.expression.asCall().arguments.front() == second.expression.asCall().arguments.front()) {
            const Expr& phase = first.expression.asCall().arguments.front();
            // cos[u]==0ならsin[u]は±1であり，この方程式の解にはならない。
            if (knowledge.facts(phase).isProvablyReal()
                && provedDefined(phase, builtins, mathematics, knowledge))
                return builtinCall(builtins, BuiltinId::Equal, {
                    builtinCall(builtins, BuiltinId::Tan, {phase}),
                    integerExpr(first.negative == second.negative ? -1 : 1)});
        }
    }
    return expression;
}

[[nodiscard]] Expr canonicalizeBuiltinHeads(
    const Expr& expression,
    const evaluation::BuiltinRegistry& builtins) {
    if (expression.isCall()) {
        const auto& call = expression.asCall();
        std::vector<Expr> arguments;
        arguments.reserve(call.arguments.size());
        bool changed = false;
        for (const Expr& argument : call.arguments) {
            Expr normalized = canonicalizeBuiltinHeads(argument, builtins);
            changed = changed || !(normalized == argument);
            arguments.push_back(std::move(normalized));
        }

        expression::Symbol head = call.head;
        if (const auto* definition = builtins.find(call.head)) {
            const expression::Symbol& canonical = builtins.symbol(definition->id);
            if (!head.sameIdentity(canonical)) {
                head = canonical;
                changed = true;
            }
        }

        if (!changed)
            return expression;
        if (head.sameIdentity(call.head))
            return Expr::rebuildCall(call, std::move(arguments));
        return Expr::call(std::move(head), std::move(arguments));
    }

    if (expression.isArray()) {
        const auto& array = expression.asArray();
        std::vector<Expr> elements;
        elements.reserve(array.size());
        bool changed = false;
        for (std::size_t i = 0; i < array.size(); ++i) {
            Expr normalized = canonicalizeBuiltinHeads(array.element(i), builtins);
            changed = changed || !(normalized == array.element(i));
            elements.push_back(std::move(normalized));
        }
        return changed ? Expr::array(array.shape, std::move(elements)) : expression;
    }

    if (expression.isList()) {
        const auto& list = expression.asList();
        std::vector<Expr> elements;
        elements.reserve(list.elements.size());
        bool changed = false;
        for (const Expr& element : list.elements) {
            Expr normalized = canonicalizeBuiltinHeads(element, builtins);
            changed = changed || !(normalized == element);
            elements.push_back(std::move(normalized));
        }
        return changed ? expression::braceValue(std::move(elements)) : expression;
    }

    return expression;
}

} // namespace

expression::Expr normalizeForSolve(
    const expression::Expr& expression,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const mathematics::AssumptionSet& assumptions) {
    Expr normalized = canonicalizeBuiltinHeads(expression, builtins);
    normalized = simplifyForSolve(
        std::move(normalized), builtins, mathematics, angles, assumptions);
    // 非零因子の除去で露出した和を，次の反転経路へつなぐ。式の形が変わらなければ止める。
    for (std::size_t pass = 0; pass < 4; ++pass) {
        Expr next = normalizeEquality(normalized, builtins, mathematics, angles, assumptions);
        if (next == normalized)
            break;
        normalized = std::move(next);
    }
    return normalized;
}

} // namespace mmcal::solver
