// 解集合表現
#include "solution_set.hpp"
#include "solver_support.hpp"
#include "builtins/array_helpers.hpp"
#include "builtins/names.hpp"
#include "error/error_message.hpp"
#include "evaluation/evaluation_budget.hpp"
#include "evaluation/builtin_registry.hpp"
#include "expression/array_utils.hpp"
#include "mathematics/angle.hpp"

#include <algorithm>

#include <stdexcept>
#include <string>
#include <unordered_set>
#include <utility>

namespace mmcal::solver {
namespace {

void validateVariables(std::span<const SolverVariable> variables) {
    std::unordered_set<symbols::SymbolId, symbols::SymbolIdHash> seen;
    for (const SolverVariable& variable : variables) {
        if (!variable.symbol.valid())
            throw std::invalid_argument("Solver variable is invalid");
        if (variable.domain == mathematics::NumericDomain::Unknown)
            throw std::invalid_argument("Solver variable domain cannot be Unknown");
        if (!seen.insert(variable.symbol.id()).second)
            throw std::invalid_argument("Solver variable is duplicated");
    }
}

void validateBranch(
    const SolutionBranch& branch,
    std::span<const SolverVariable> variables) {
    if (branch.multiplicity && *branch.multiplicity == 0)
        throw std::invalid_argument("Solution multiplicity must be positive");

    std::unordered_set<symbols::SymbolId, symbols::SymbolIdHash> allowed;
    for (const SolverVariable& variable : variables)
        allowed.insert(variable.symbol.id());

    std::unordered_set<symbols::SymbolId, symbols::SymbolIdHash> bound;
    for (const SolutionBinding& binding : branch.bindings) {
        if (!allowed.contains(binding.variable.id()))
            throw std::invalid_argument("Solution binds a symbol that is not a solver variable");
        if (!bound.insert(binding.variable.id()).second)
            throw std::invalid_argument("Solution binds the same variable more than once");
    }

    std::unordered_set<std::string> freeNames;
    for (const SolverVariable& variable : branch.freeVariables) {
        if (!variable.symbol.valid())
            throw std::invalid_argument("Free solution parameter is invalid");
        if (variable.domain == mathematics::NumericDomain::Unknown)
            throw std::invalid_argument("Free solution parameter domain cannot be Unknown");
        for (const SolutionBinding& binding : branch.bindings)
            if (binding.variable == variable.symbol)
                throw std::invalid_argument("A solution symbol cannot be both bound and free");
        if (!freeNames.insert(variable.symbol.name()).second)
            throw std::invalid_argument("Free solution parameter is duplicated");
    }

}

void validateCase(
    const SolutionCase& solutionCase,
    std::span<const SolverVariable> variables) {
    if (solutionCase.outcome == SolutionSetKind::Conditional)
        throw std::invalid_argument("A solution case cannot contain another conditional solution set");
    if (solutionCase.outcome == SolutionSetKind::Finite && solutionCase.branches.empty())
        throw std::invalid_argument("A finite solution case must contain at least one branch");
    if (solutionCase.outcome != SolutionSetKind::Finite && !solutionCase.branches.empty())
        throw std::invalid_argument("Only a finite solution case may contain explicit branches");
    for (const SolutionBranch& branch : solutionCase.branches)
        validateBranch(branch, variables);
}

} // namespace

SolutionSet::SolutionSet(
    SolutionSetKind kind,
    std::vector<SolverVariable> variables,
    std::vector<SolutionBranch> branches,
    std::vector<SolutionCase> cases,
    mathematics::AssumptionSet conditions)
    : kind_(kind),
      variables_(std::move(variables)),
      branches_(std::move(branches)),
      cases_(std::move(cases)),
      conditions_(std::move(conditions)) {
    validateVariables(variables_);

    if (kind_ != SolutionSetKind::Finite && !branches_.empty())
        throw std::invalid_argument("Only a finite solution set may contain explicit branches");
    if (kind_ == SolutionSetKind::Finite && branches_.empty())
        throw std::invalid_argument("Use SolutionSet::empty for an empty finite solution set");
    if (kind_ != SolutionSetKind::Conditional && !cases_.empty())
        throw std::invalid_argument("Only a conditional solution set may contain cases");
    if (kind_ == SolutionSetKind::Conditional && cases_.empty())
        throw std::invalid_argument("A conditional solution set must contain at least one case");

    for (const SolutionBranch& branch : branches_)
        validateBranch(branch, variables_);
    for (const SolutionCase& solutionCase : cases_)
        validateCase(solutionCase, variables_);
}

SolutionSet SolutionSet::empty(std::vector<SolverVariable> variables) {
    return SolutionSet{SolutionSetKind::Empty, std::move(variables), {}, {}, {}};
}

SolutionSet SolutionSet::finite(
    std::vector<SolverVariable> variables,
    std::vector<SolutionBranch> branches) {
    return SolutionSet{
        SolutionSetKind::Finite,
        std::move(variables),
        std::move(branches),
        {},
        {}};
}

SolutionSet SolutionSet::universal(
    std::vector<SolverVariable> variables,
    mathematics::AssumptionSet conditions) {
    return SolutionSet{
        SolutionSetKind::Universal,
        std::move(variables),
        {},
        {},
        std::move(conditions)};
}

SolutionSet SolutionSet::conditional(
    std::vector<SolverVariable> variables,
    std::vector<SolutionCase> cases) {
    return SolutionSet{
        SolutionSetKind::Conditional,
        std::move(variables),
        {},
        std::move(cases),
        {}};
}

SolutionSet SolutionSet::unresolved(
    std::vector<SolverVariable> variables,
    mathematics::AssumptionSet conditions) {
    return SolutionSet{
        SolutionSetKind::Unresolved, std::move(variables), {}, {}, std::move(conditions)};
}

SolutionSetKind SolutionSet::kind() const noexcept {
    return kind_;
}

std::span<const SolverVariable> SolutionSet::variables() const noexcept {
    return variables_;
}

std::span<const SolutionBranch> SolutionSet::branches() const noexcept {
    return branches_;
}

std::span<const SolutionCase> SolutionSet::cases() const noexcept {
    return cases_;
}

const mathematics::AssumptionSet& SolutionSet::conditions() const noexcept {
    return conditions_;
}

SolutionSet SolutionSet::withAdditionalConditions(
    const mathematics::AssumptionSet& conditions) const {
    SolutionSet result = *this;
    for (const mathematics::Predicate& predicate : conditions.predicates())
        result.conditions_.add(predicate);
    return result;
}

namespace {
using expression::Expr;
using evaluation::BuiltinId;
using mathematics::NumericDomain;

[[noreturn]] void invalidSolution(std::string message) {
    error::throwCalcError(error::CalcErrorType::Type, "solutionSet: " + std::move(message));
}

constexpr std::pair<std::string_view, NumericDomain> solutionDomains[] = {
    {"Integer", NumericDomain::Integer}, {"Rational", NumericDomain::Rational},
    {"Real", NumericDomain::Real}, {"Complex", NumericDomain::Complex}
};

Expr domainSymbol(NumericDomain domain) {
    for (const auto& [name, value] : solutionDomains)
        if (value == domain) return Expr{expression::Symbol{name}};
    invalidSolution("unknown domain");
}

bool hasHead(const Expr& value, std::string_view name) {
    return value.isCall() && value.asCall().head.view() == name;
}

bool isBrace(const Expr& value) { return value.isArray() || value.isList(); }

NumericDomain readDomain(const Expr& expression) {
    if (expression.isSymbol())
        for (const auto& [name, domain] : solutionDomains)
            if (expression.asSymbol().view() == name) return domain;
    invalidSolution("expected Integer, Rational, Real or Complex");
}

SolverVariable readVariable(const Expr& expression) {
    if (hasHead(expression, builtins::names::element)) {
        const auto& args = expression.asCall().arguments;
        if (args.size() == 2 && args[0].isSymbol())
            return {args[0].asSymbol(), readDomain(args[1])};
    }
    invalidSolution("expected a variable and its domain, such as x in Real");
}

Expr variableForm(std::span<const SolverVariable> vars, const evaluation::BuiltinRegistry& registry) {
    std::vector<Expr> values;
    for (const auto& var : vars)
        values.push_back(builtinCall(registry, BuiltinId::Element, {Expr{var.symbol}, domainSymbol(var.domain)}));
    return expression::braceValue(std::move(values));
}

Expr conditionForm(const mathematics::AssumptionSet& conditions, const evaluation::BuiltinRegistry& registry) {
    std::vector<Expr> items;
    for (const auto& predicate : conditions.predicates()) {
        if (const auto* rel = std::get_if<mathematics::RelationPredicate>(&predicate))
            items.push_back(relationExpr(rel->relation, rel->lhs, rel->rhs, registry));
        else {
            const auto& member = std::get<mathematics::DomainPredicate>(predicate);
            items.push_back(builtinCall(registry, BuiltinId::Element, {member.expression, domainSymbol(member.domain)}));
        }
    }
    return expression::braceValue(std::move(items));
}

Expr outcomeForm(SolutionSetKind kind, std::span<const SolutionBranch> branches,
    const evaluation::BuiltinRegistry& registry) {
    if (kind == SolutionSetKind::Empty) return expression::braceValue({});
    if (kind == SolutionSetKind::Universal) return Expr{expression::Symbol{"All"}};
    if (kind == SolutionSetKind::Unresolved) return Expr{expression::Symbol{"Unresolved"}};

    std::vector<Expr> items;
    for (const auto& branch : branches) {
        std::vector<Expr> bindings;
        for (const auto& binding : branch.bindings)
            bindings.push_back(builtinCall(registry, BuiltinId::Equal, {Expr{binding.variable}, binding.value}));
        Expr values = expression::braceValue(std::move(bindings));
        std::vector<Expr> data{std::move(values), variableForm(branch.freeVariables, registry)};
        if (!branch.conditions.empty() || branch.multiplicity)
            data.push_back(conditionForm(branch.conditions, registry));
        if (branch.multiplicity)
            data.emplace_back(numeric::Number{numeric::BigInt::fromUnsigned(*branch.multiplicity)});
        items.push_back(Expr::call(expression::Symbol{builtins::names::solutionBranch}, std::move(data)));
    }
    return expression::braceValue(std::move(items));
}

class SolutionReader final {
public:
    const evaluation::BuiltinRegistry& registry;
    const mathematics::MathRegistry& mathematics;
    const mathematics::AngleSemantics& angles;
    bool infer;
    std::vector<SolverVariable> variables;

    // Normalize arithmetic without consulting assignments. Free parameters and binding
    // names in pasted results belong to the result, not the current REPL environment.
    Expr scalar(const Expr& value) const {
        return simplifyForSolve(value, registry, mathematics, angles);
    }

    void addInferred(SolverVariable variable) {
        if (!infer) return;
        const auto found = std::find_if(variables.begin(), variables.end(),
            [&](const SolverVariable& v) { return v.symbol == variable.symbol; });
        if (found == variables.end())
            variables.push_back(std::move(variable));
    }

    void predicates(const Expr& value, mathematics::AssumptionSet& result) const {
        std::vector<Expr> pending{value};
        while (!pending.empty()) {
            evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::EvaluationStep);
            Expr cur = std::move(pending.back());
            pending.pop_back();
            if (isBrace(cur) || hasHead(cur, builtins::names::logicalAnd)) {
                auto children = isBrace(cur) ? expression::braceChildren(cur) : cur.asCall().arguments;
                pending.insert(pending.end(), children.rbegin(), children.rend());
            } else if (cur.isBoolean() && cur.asBoolean()) {
                continue;
            } else if (hasHead(cur, builtins::names::element) && cur.asCall().arguments.size() == 2) {
                const auto& args = cur.asCall().arguments;
                result.add(mathematics::elementOf(scalar(args[0]), readDomain(args[1])));
            } else if (const auto kind = relationKindOf(cur, registry);
                       kind && cur.asCall().arguments.size() == 2) {
                const auto& args = cur.asCall().arguments;
                result.add(mathematics::relation(*kind, scalar(args[0]), scalar(args[1])));
            } else invalidSolution("expected a comparison or domain condition");
        }
    }

    SolutionBranch branch(const Expr& source) {
        SolutionBranch result;
        Expr bindings = source;
        if (hasHead(source, builtins::names::solutionBranch)) {
            const auto& args = source.asCall().arguments;
            if (args.size() < 2 || args.size() > 4 || !isBrace(args[1]))
                invalidSolution("invalid branch fields");
            bindings = args[0];
            for (const Expr& p : expression::braceChildren(args[1]))
                result.freeVariables.push_back(readVariable(p));
            if (args.size() >= 3) predicates(args[2], result.conditions);
            if (args.size() == 4) {
                result.multiplicity = builtins::detail::exactSizeValue(args[3]);
                if (!result.multiplicity || *result.multiplicity == 0)
                    invalidSolution("multiplicity must be a positive integer");
            }
        }
        const auto values = isBrace(bindings) ? expression::braceChildren(bindings) : std::vector<Expr>{bindings};
        for (const Expr& value : values) {
            if (hasHead(value, builtins::names::element)) {
                result.freeVariables.push_back(readVariable(value));
                continue;
            }
            if (!registry.isCallTo(value, BuiltinId::Equal) || value.asCall().arguments.size() != 2
                || !value.asCall().arguments[0].isSymbol())
                invalidSolution("expected a binding such as x == value");
            const auto& args = value.asCall().arguments;
            const auto& variable = args[0].asSymbol();
            Expr valueExpression = scalar(args[1]);
            if (!infer && valueExpression.isNumber()) {
                const auto& number = valueExpression.asNumber();
                const auto actualDomain = !number.isReal() ? NumericDomain::Complex
                    : number.asReal().isInteger() ? NumericDomain::Integer : NumericDomain::Rational;
                const auto found = std::find_if(variables.begin(), variables.end(),
                    [&](const SolverVariable& v) { return v.symbol == variable; });
                if (found != variables.end() && !mathematics::isSubdomainOf(actualDomain, found->domain))
                    invalidSolution("numeric binding lies outside the declared domain of " + variable.name());
            }
            result.bindings.push_back({variable, std::move(valueExpression)});
            addInferred({variable, NumericDomain::Complex});
        }
        if (result.bindings.empty())
            for (const auto& v : result.freeVariables) addInferred(v);
        return result;
    }

    SolutionCase outcome(const Expr& expression) {
        const Expr* contents = &expression;
        while (hasHead(*contents, builtins::names::solutionSet)) {
            const auto& data = contents->asCall().arguments;
            if (data.size() != 2 || !data[0].isSymbol() || data[0].asSymbol().view() != "Automatic")
                invalidSolution("expected a solution outcome");
            contents = &data[1];
        }
        const auto& source = *contents;
        SolutionCase result;
        if (source.isSymbol() && source.asSymbol().view() == "All") {
            result.outcome = SolutionSetKind::Universal;
        } else if (source.isSymbol() && source.asSymbol().view() == "Unresolved") {
            result.outcome = SolutionSetKind::Unresolved;
        } else if (hasHead(source, "UnresolvedSolutionSet")) {
            result.outcome = SolutionSetKind::Unresolved;
            for (const auto& v : source.asCall().arguments) {
                if (!v.isSymbol()) invalidSolution("invalid unresolved variable");
                addInferred({v.asSymbol(), NumericDomain::Complex});
            }
        } else {
            if (!isBrace(source)) invalidSolution("expected branches, All, or Unresolved");
            for (const Expr& item : expression::braceChildren(source))
                result.branches.push_back(branch(item));
            result.outcome = result.branches.empty() ? SolutionSetKind::Empty : SolutionSetKind::Finite;
        }
        return result;
    }
};

} // namespace

expression::Expr solutionInputForm(const Expr& value, const evaluation::BuiltinRegistry& registry,
    std::size_t depth) {
    if (auto* budget = evaluation::currentEvaluationBudget()) budget->checkDepth(depth);
    evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::EvaluationStep);
    if (isBrace(value))
        return expression::transformBraceLeaves(value, [&](const Expr& leaf) {
            return solutionInputForm(leaf, registry, depth + 1);
        }, depth);
    if (value.isCall()) {
        const auto& call = value.asCall();
        std::vector<Expr> args;
        for (const auto& arg : call.arguments)
            args.push_back(solutionInputForm(arg, registry, depth + 1));
        if (call.plotAngleUnit) {
            const auto angleOption = [&](const Expr& option) {
                return registry.isCallTo(option, BuiltinId::Rule)
                    && option.asCall().arguments.size() == 2 && option.asCall().arguments[0].isSymbol()
                    && option.asCall().arguments[0].asSymbol().view() == "AngleUnit";
            };
            if (std::none_of(args.begin(), args.end(), angleOption))
                args.push_back(builtinCall(registry, BuiltinId::Rule, {Expr{expression::Symbol{"AngleUnit"}},
                    Expr{expression::Symbol{mathematics::AngleSemantics::canonicalName(*call.plotAngleUnit)}}}));
        }
        return Expr::rebuildCall(call, std::move(args));
    }
    if (value.isDecimalApproximation() || value.isComplexDecimalApproximation())
        error::throwCalcError(error::CalcErrorType::Type,
            "inputForm requires exact values. Apply inputForm to the exact result before N.");
    if (!value.isSolutionSet()) return value;
    const auto& set = value.asSolutionSet();
    Expr outcome = outcomeForm(set.kind(), set.branches(), registry);
    if (set.kind() == SolutionSetKind::Conditional) {
        std::vector<Expr> cases;
        for (const auto& item : set.cases()) {
            cases.push_back(Expr::call(expression::Symbol{"solutionCase"},
                {outcomeForm(item.outcome, item.branches, registry), conditionForm(item.conditions, registry)}));
        }
        outcome = Expr::call(expression::Symbol{"solutionCases"}, std::move(cases));
    }
    std::vector<Expr> args{variableForm(set.variables(), registry), std::move(outcome)};
    if (!set.conditions().empty()) args.push_back(conditionForm(set.conditions(), registry));
    return solutionInputForm(builtinCall(registry, BuiltinId::SolutionSet, std::move(args)),
        registry, depth + 1);
}

expression::Expr readSolutionSet(std::span<const Expr> args, const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics, const mathematics::AngleSemantics& angles) {
    const bool infer = args[0].isSymbol() && args[0].asSymbol().view() == "Automatic";
    SolutionReader reader{registry, mathematics, angles, infer, {}};
    if (!infer) {
        if (!isBrace(args[0])) invalidSolution("expected a list of solver variables and domains");
        for (const auto& v : expression::braceChildren(args[0]))
            reader.variables.push_back(readVariable(v));
    }
    mathematics::AssumptionSet global;
    if (args.size() == 3) reader.predicates(args[2], global);
    try {
        if (hasHead(args[1], "solutionCases") || registry.isCallTo(args[1], BuiltinId::Cases)) {
            std::vector<SolutionCase> cases;
            for (const auto& entry : args[1].asCall().arguments) {
                if ((!hasHead(entry, "solutionCase") && !registry.isCallTo(entry, BuiltinId::CaseBranch))
                    || entry.asCall().arguments.empty() || entry.asCall().arguments.size() > 2)
                    invalidSolution("invalid solution case");
                const auto& data = entry.asCall().arguments;
                auto item = reader.outcome(data[0]);
                if (data.size() == 2) reader.predicates(data[1], item.conditions);
                cases.push_back(std::move(item));
            }
            return Expr::solutionSet(SolutionSet::conditional(std::move(reader.variables),
                std::move(cases)).withAdditionalConditions(global));
        }
        auto item = reader.outcome(args[1]);
        auto vars = std::move(reader.variables);
        switch (item.outcome) {
        case SolutionSetKind::Universal: return Expr::solutionSet(SolutionSet::universal(std::move(vars), global));
        case SolutionSetKind::Unresolved: return Expr::solutionSet(SolutionSet::unresolved(std::move(vars), global));
        case SolutionSetKind::Empty: return Expr::solutionSet(SolutionSet::empty(std::move(vars)).withAdditionalConditions(global));
        case SolutionSetKind::Finite: return Expr::solutionSet(SolutionSet::finite(std::move(vars),
            std::move(item.branches)).withAdditionalConditions(global));
        case SolutionSetKind::Conditional: break;
        }
    } catch (const std::invalid_argument& ex) {
        invalidSolution(ex.what());
    }
    invalidSolution("invalid outcome");
}

} // namespace mmcal::solver
