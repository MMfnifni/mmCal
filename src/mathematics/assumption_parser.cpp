// 仮定式の解析
#include "assumption_parser.hpp"

#include "error/error_message.hpp"
#include "evaluation/evaluation_budget.hpp"
#include "definedness.hpp"
#include "knowledge_context.hpp"
#include "relation_builtin.hpp"

#include <optional>
#include <string_view>
#include <vector>

namespace mmcal::mathematics {
namespace {

using evaluation::BuiltinId;
using expression::Expr;

[[nodiscard]] std::optional<NumericDomain> domainFromExpr(const Expr& expression) {
    if (!expression.isSymbol())
        return std::nullopt;
    const std::string_view name = expression.asSymbol().view();
    if (name == "Integer") return NumericDomain::Integer;
    if (name == "Rational") return NumericDomain::Rational;
    if (name == "Real") return NumericDomain::Real;
    if (name == "Complex") return NumericDomain::Complex;
    return std::nullopt;
}


void addChecked(
    Predicate predicate,
    AssumptionSet& result,
    const evaluation::BuiltinRegistry& builtins,
    const MathRegistry& mathematics) {
    const KnowledgeContext knowledge{builtins, mathematics, result};
    if (const auto* comparison = std::get_if<RelationPredicate>(&predicate);
        comparison && comparison->relation != RelationKind::Equal
        && comparison->relation != RelationKind::NotEqual
        && (knowledge.prove(elementOf(comparison->lhs, NumericDomain::Real)) == TruthValue::False
            || knowledge.prove(elementOf(comparison->rhs, NumericDomain::Real)) == TruthValue::False))
        error::throwCalcError(error::CalcErrorType::Domain, "Assumptions are inconsistent");
    const TruthValue truth = knowledge.prove(predicate);
    if (truth == TruthValue::False)
        error::throwCalcError(
            error::CalcErrorType::Domain,
            "Assumptions are inconsistent");
    if (truth != TruthValue::True)
        result.add(std::move(predicate));
}

void appendAssumptions(
    const Expr& expression,
    std::vector<Predicate>& result,
    const evaluation::BuiltinRegistry& builtins) {
    if (expression.isBoolean()) {
        if (expression.asBoolean())
            return;
        error::throwCalcError(
            error::CalcErrorType::Domain,
            "Assumptions are inconsistent");
    }

    if (expression.isArray()) {
        if (expression.asArray().rank() != 1)
            error::throwCalcError(
                error::CalcErrorType::Type,
                "Assumptions array must be one-dimensional");
        const auto& array = expression.asArray();
        for (std::size_t i = 0; i < array.size(); ++i)
            appendAssumptions(array.element(i), result, builtins);
        return;
    }

    if (!expression.isCall())
        error::throwCalcError(
            error::CalcErrorType::Type,
            "Assumptions must be comparisons, element[expr, domain], or an array");

    const auto* definition = builtins.find(expression.asCall().head);
    if (!definition)
        error::throwCalcError(
            error::CalcErrorType::Type,
            "Unknown assumption predicate");

    const auto& arguments = expression.asCall().arguments;
    if (definition->id == BuiltinId::LogicalAnd) {
        for (const Expr& item : arguments)
            appendAssumptions(item, result, builtins);
        return;
    }

    if (definition->id == BuiltinId::Element) {
        if (arguments.size() != 2)
            error::throwCalcError(
                error::CalcErrorType::Type,
                "element expects an expression and a numeric domain");
        const auto domain = domainFromExpr(arguments[1]);
        if (!domain)
            error::throwCalcError(
                error::CalcErrorType::Type,
                "element domain must be Integer, Rational, Real, or Complex");
        result.push_back(elementOf(arguments[0], *domain));
        return;
    }

    if (const auto relation = relationKindForBuiltin(definition->id)) {
        if (arguments.size() != 2)
            error::throwCalcError(
                error::CalcErrorType::Type,
                "Assumption comparison must have two arguments");
        result.push_back(mathematics::relation(*relation, arguments[0], arguments[1]));
        return;
    }

    error::throwCalcError(
        error::CalcErrorType::Type,
        "Unsupported assumption predicate");
}

} // namespace

bool isAssumptionExpression(const Expr& expression, const evaluation::BuiltinRegistry& builtins) {
    std::vector<Expr> pending{expression};
    while (!pending.empty()) {
        evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::EvaluationStep);
        Expr item = std::move(pending.back());
        pending.pop_back();
        if (item.isBoolean())
            continue;
        if (item.isArray()) {
            if (item.asArray().rank() != 1)
                return false;
            for (std::size_t i = 0; i < item.asArray().size(); ++i)
                pending.push_back(item.asArray().element(i));
            continue;
        }
        if (!item.isCall())
            return false;
        const auto* definition = builtins.find(item.asCall().head);
        if (!definition)
            return false;
        const auto& arguments = item.asCall().arguments;
        if (definition->id == BuiltinId::LogicalAnd) {
            pending.insert(pending.end(), arguments.begin(), arguments.end());
            continue;
        }
        if (arguments.size() != 2 || (definition->id != BuiltinId::Element
                && !relationKindForBuiltin(definition->id)))
            return false;
    }
    return true;
}

AssumptionSet parseAssumptions(
    const expression::Expr& expression,
    const evaluation::BuiltinRegistry& builtins,
    const MathRegistry& mathematics) {
    std::vector<Predicate> predicates;
    appendAssumptions(expression, predicates, builtins);
    AssumptionSet result;
    for (const auto& predicate : predicates)
        addChecked(predicate, result, builtins, mathematics);
    if (hasInconsistentAffineBounds(result, builtins, mathematics))
        error::throwCalcError(error::CalcErrorType::Domain, "Assumptions are inconsistent");

    // 後から与えられた仮定が先行する条件を否定する場合も調べる。
    // 元の順序を保ち，検査対象の条件自体を証明の前提に含めない。
    if (predicates.size() > 1) {
        AssumptionSet later;
        for (auto it = predicates.rbegin(); it != predicates.rend(); ++it)
            addChecked(*it, later, builtins, mathematics);
    }

    // 恒等式と判定した場合も，元の式の分母や対数の引数の条件を確認する。
    const KnowledgeContext knowledge{builtins, mathematics, result};
    const auto checkDomain = [&](const Expr& value) {
        if (!value.isCall())
            return;
        const auto guards = expressionDomainConditions(value, builtins, mathematics);
        if (guards)
            for (const auto& guard : guards->predicates())
                if (knowledge.prove(guard) == TruthValue::False)
                    error::throwCalcError(error::CalcErrorType::Domain, "Assumptions are inconsistent");
    };
    for (const auto& predicate : predicates) {
        if (const auto* domain = std::get_if<DomainPredicate>(&predicate))
            checkDomain(domain->expression);
        else {
            const auto& comparison = std::get<RelationPredicate>(predicate);
            checkDomain(comparison.lhs);
            checkDomain(comparison.rhs);
        }
    }
    return result;
}

} // namespace mmcal::mathematics
