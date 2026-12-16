// 局所仮定を含む数学知識コンテキスト
#include "knowledge_context.hpp"

#include "definedness.hpp"
#include "numeric/number.hpp"
#include "symbolic/algebraic_expression.hpp"

#include <optional>

namespace mmcal::mathematics {
namespace {

using expression::Expr;
using numeric::Number;

[[nodiscard]] TruthValue boolTruth(bool value) noexcept {
    return value ? TruthValue::True : TruthValue::False;
}

[[nodiscard]] TruthValue proveNumberRelation(
    RelationKind relation,
    const Number& lhs,
    const Number& rhs) {
    if (relation == RelationKind::Equal)
        return boolTruth(lhs == rhs);
    if (relation == RelationKind::NotEqual)
        return boolTruth(!(lhs == rhs));

    // 複素数には順序関係を定義しない。
    if (!lhs.isReal() || !rhs.isReal())
        return TruthValue::Unknown;

    const auto& l = lhs.asReal();
    const auto& r = rhs.asReal();
    switch (relation) {
    case RelationKind::Less: return boolTruth(l < r);
    case RelationKind::LessEqual: return boolTruth(l <= r);
    case RelationKind::Greater: return boolTruth(l > r);
    case RelationKind::GreaterEqual: return boolTruth(l >= r);
    case RelationKind::Equal:
    case RelationKind::NotEqual:
        break;
    }
    return TruthValue::Unknown;
}


[[nodiscard]] TruthValue proveAlgebraicRelation(
    RelationKind relation,
    const Expr& lhs,
    const Expr& rhs,
    const evaluation::BuiltinRegistry& builtins,
    const MathRegistry& mathematics) {
    const auto left = symbolic::exactAlgebraicValue(lhs, builtins, mathematics);
    const auto right = symbolic::exactAlgebraicValue(rhs, builtins, mathematics);
    if (!left || !right)
        return TruthValue::Unknown;

    if (relation == RelationKind::Equal || relation == RelationKind::NotEqual) {
        const auto equal = left->exactEquals(*right);
        if (!equal)
            return TruthValue::Unknown;
        return boolTruth(relation == RelationKind::Equal ? *equal : !*equal);
    }

    const auto order = left->exactRealCompare(*right);
    if (!order)
        return TruthValue::Unknown;
    switch (relation) {
    case RelationKind::Less:
        return boolTruth(*order == symbolic::AlgebraicOrder::Less);
    case RelationKind::LessEqual:
        return boolTruth(*order != symbolic::AlgebraicOrder::Greater);
    case RelationKind::Greater:
        return boolTruth(*order == symbolic::AlgebraicOrder::Greater);
    case RelationKind::GreaterEqual:
        return boolTruth(*order != symbolic::AlgebraicOrder::Less);
    case RelationKind::Equal:
    case RelationKind::NotEqual:
        break;
    }
    return TruthValue::Unknown;
}

[[nodiscard]] TruthValue proveAlgebraicDomain(
    const Expr& expression,
    NumericDomain domain,
    const evaluation::BuiltinRegistry& builtins,
    const MathRegistry& mathematics) {
    const auto algebraic = symbolic::exactAlgebraicValue(expression, builtins, mathematics);
    if (!algebraic)
        return TruthValue::Unknown;

    if (domain == NumericDomain::Complex)
        return TruthValue::True;
    if (domain == NumericDomain::Real
        && algebraic->domain() == symbolic::AlgebraicRootDomain::Real)
        return TruthValue::True;

    if (domain != NumericDomain::Integer && domain != NumericDomain::Rational)
        return TruthValue::Unknown;

    if (const auto parts = algebraic->exactRationalParts()) {
        if (!parts->second.isZero())
            return TruthValue::False;
        if (domain == NumericDomain::Rational)
            return TruthValue::True;
        return boolTruth(parts->first.denominator() == numeric::BigInt{1});
    }

    // degree>1のcanonical AlgebraicNumberはQ上既約minimal polynomialを持つ。
    if (algebraic->polynomial().size() > 2)
        return TruthValue::False;
    return TruthValue::Unknown;
}
[[nodiscard]] bool isZero(const Expr& expression) {
    return expression.isNumber() && expression.asNumber().isZero();
}

// Only replace an unbound variable by an independently known exact value.
// In particular, reciprocal assumptions such as x == y, y == x cannot recurse.
[[nodiscard]] std::optional<Expr> assumedExactValue(
    const Expr& variable, const AssumptionSet& assumptions,
    const evaluation::BuiltinRegistry& builtins, const MathRegistry& mathematics) {
    if (!variable.isSymbol() || mathematics.findConstant(variable.asSymbol()))
        return std::nullopt;
    for (const auto& predicate : assumptions.predicates()) {
        const auto* equality = std::get_if<RelationPredicate>(&predicate);
        if (!equality || equality->relation != RelationKind::Equal)
            continue;
        const Expr* value = nullptr;
        if (equality->lhs == variable) value = &equality->rhs;
        else if (equality->rhs == variable) value = &equality->lhs;
        if (value && (value->isNumber()
                || (value->isSymbol() && mathematics.findConstant(value->asSymbol()))
                || (value->isCall() && symbolic::exactAlgebraicValue(*value, builtins, mathematics))))
            return *value;
    }
    return std::nullopt;
}

[[nodiscard]] TruthValue proveSignRelation(
    RelationKind relation,
    const ValueFacts& facts,
    bool expressionOnLeft) noexcept {
    if (!expressionOnLeft)
        relation = reverseRelation(relation);

    if (!facts.isProvablyReal())
        return facts.provablyNonReal ? TruthValue::False : TruthValue::Unknown;

    switch (relation) {
    case RelationKind::Equal:
        if (facts.sign == RealSign::Zero)
            return TruthValue::True;
        if (facts.sign == RealSign::Positive
            || facts.sign == RealSign::Negative
            || facts.sign == RealSign::NonZero)
            return TruthValue::False;
        return TruthValue::Unknown;
    case RelationKind::NotEqual:
        if (facts.sign == RealSign::Zero)
            return TruthValue::False;
        if (facts.sign == RealSign::Positive
            || facts.sign == RealSign::Negative
            || facts.sign == RealSign::NonZero)
            return TruthValue::True;
        return TruthValue::Unknown;
    case RelationKind::Less:
        if (facts.sign == RealSign::Negative)
            return TruthValue::True;
        if (facts.sign == RealSign::Zero
            || facts.sign == RealSign::Positive
            || facts.sign == RealSign::NonNegative)
            return TruthValue::False;
        return TruthValue::Unknown;
    case RelationKind::LessEqual:
        if (facts.sign == RealSign::Negative
            || facts.sign == RealSign::Zero
            || facts.sign == RealSign::NonPositive)
            return TruthValue::True;
        if (facts.sign == RealSign::Positive)
            return TruthValue::False;
        return TruthValue::Unknown;
    case RelationKind::Greater:
        if (facts.sign == RealSign::Positive)
            return TruthValue::True;
        if (facts.sign == RealSign::Zero
            || facts.sign == RealSign::Negative
            || facts.sign == RealSign::NonPositive)
            return TruthValue::False;
        return TruthValue::Unknown;
    case RelationKind::GreaterEqual:
        if (facts.sign == RealSign::Positive
            || facts.sign == RealSign::Zero
            || facts.sign == RealSign::NonNegative)
            return TruthValue::True;
        if (facts.sign == RealSign::Negative)
            return TruthValue::False;
        return TruthValue::Unknown;
    }
    return TruthValue::Unknown;
}



struct RationalRangeBound final {
    numeric::Rational value;
    bool inclusive = false;
};

struct RationalRange final {
    std::optional<RationalRangeBound> lower;
    std::optional<RationalRangeBound> upper;
};

[[nodiscard]] std::optional<RationalRange> knownRealRange(
    const Expr& expression,
    const evaluation::BuiltinRegistry& builtins,
    const MathRegistry& mathematics,
    const AssumptionSet& assumptions) {
    if (!expression.isCall() || expression.asCall().arguments.size() != 1)
        return std::nullopt;
    const auto* function = mathematics.findFunction(expression.asCall().head);
    if (!function || function->realRangeRule == RealRangeRule::Unknown
        || function->definednessRule != FunctionDefinednessRule::Everywhere)
        return std::nullopt;

    const ValueFacts argument = inferValueFacts(
        expression.asCall().arguments[0], builtins, mathematics, assumptions);
    if (!argument.isProvablyReal())
        return std::nullopt;

    using numeric::BigInt;
    using numeric::Rational;
    const auto q = [](std::int64_t value) { return Rational{BigInt{value}}; };
    switch (function->realRangeRule) {
    case RealRangeRule::AllReal:
        return RationalRange{};
    case RealRangeRule::Positive:
        return RationalRange{RationalRangeBound{q(0), false}, std::nullopt};
    case RealRangeRule::NonNegative:
        return RationalRange{RationalRangeBound{q(0), true}, std::nullopt};
    case RealRangeRule::OpenMinusOneToOne:
        return RationalRange{
            RationalRangeBound{q(-1), false}, RationalRangeBound{q(1), false}};
    case RealRangeRule::OpenZeroToTwo:
        return RationalRange{
            RationalRangeBound{q(0), false}, RationalRangeBound{q(2), false}};
    case RealRangeRule::ClosedMinusOneToOne:
        return RationalRange{
            RationalRangeBound{q(-1), true}, RationalRangeBound{q(1), true}};
    case RealRangeRule::OneToInfinity:
        return RationalRange{RationalRangeBound{q(1), true}, std::nullopt};
    case RealRangeRule::Unknown:
        break;
    }
    return std::nullopt;
}

[[nodiscard]] TruthValue proveRealRangeRelation(
    RelationKind relation,
    const Expr& functionExpression,
    const Expr& boundExpression,
    bool functionOnLeft,
    const evaluation::BuiltinRegistry& builtins,
    const MathRegistry& mathematics,
    const AssumptionSet& assumptions) {
    if (!boundExpression.isNumber() || !boundExpression.asNumber().isReal())
        return TruthValue::Unknown;
    const auto range = knownRealRange(
        functionExpression, builtins, mathematics, assumptions);
    if (!range)
        return TruthValue::Unknown;

    if (!functionOnLeft)
        relation = reverseRelation(relation);

    const numeric::Rational bound = boundExpression.asNumber().asReal().toRational();
    const bool hasLower = range->lower.has_value();
    const bool hasUpper = range->upper.has_value();
    const int lowerComparison = hasLower
        ? (range->lower->value < bound ? -1 : range->lower->value > bound ? 1 : 0)
        : 0;
    const int upperComparison = hasUpper
        ? (range->upper->value < bound ? -1 : range->upper->value > bound ? 1 : 0)
        : 0;

    switch (relation) {
    case RelationKind::Less:
        if (hasUpper && (upperComparison < 0
                || (upperComparison == 0 && !range->upper->inclusive)))
            return TruthValue::True;
        if (hasLower && lowerComparison >= 0)
            return TruthValue::False;
        return TruthValue::Unknown;
    case RelationKind::LessEqual:
        if (hasUpper && upperComparison <= 0)
            return TruthValue::True;
        if (hasLower && (lowerComparison > 0
                || (lowerComparison == 0 && !range->lower->inclusive)))
            return TruthValue::False;
        return TruthValue::Unknown;
    case RelationKind::Greater:
        if (hasLower && (lowerComparison > 0
                || (lowerComparison == 0 && !range->lower->inclusive)))
            return TruthValue::True;
        if (hasUpper && upperComparison <= 0)
            return TruthValue::False;
        return TruthValue::Unknown;
    case RelationKind::GreaterEqual:
        if (hasLower && lowerComparison >= 0)
            return TruthValue::True;
        if (hasUpper && (upperComparison < 0
                || (upperComparison == 0 && !range->upper->inclusive)))
            return TruthValue::False;
        return TruthValue::Unknown;
    case RelationKind::Equal: {
        const bool below = hasLower && (lowerComparison > 0
            || (lowerComparison == 0 && !range->lower->inclusive));
        const bool above = hasUpper && (upperComparison < 0
            || (upperComparison == 0 && !range->upper->inclusive));
        return below || above ? TruthValue::False : TruthValue::Unknown;
    }
    case RelationKind::NotEqual: {
        const bool below = hasLower && (lowerComparison > 0
            || (lowerComparison == 0 && !range->lower->inclusive));
        const bool above = hasUpper && (upperComparison < 0
            || (upperComparison == 0 && !range->upper->inclusive));
        return below || above ? TruthValue::True : TruthValue::Unknown;
    }
    }
    return TruthValue::Unknown;
}

} // namespace

KnowledgeContext::KnowledgeContext(
    const evaluation::BuiltinRegistry& builtins,
    const MathRegistry& mathematics,
    const AssumptionSet& assumptions)
    : builtins_(builtins), mathematics_(mathematics), assumptions_(assumptions) {}

ValueFacts KnowledgeContext::facts(const Expr& expression) const {
    return inferValueFacts(expression, builtins_, mathematics_, assumptions_);
}

TruthValue KnowledgeContext::prove(const Predicate& predicate) const {
    if (const auto* domain = std::get_if<DomainPredicate>(&predicate)) {
        if (const auto value = assumedExactValue(domain->expression, assumptions_, builtins_, mathematics_)) {
            const auto truth = prove(elementOf(*value, domain->domain));
            if (truth != TruthValue::Unknown)
                return truth;
        }
        // 明示Assumptionより恒久的な数学知識を優先する。 例えば I ∈ Real という矛盾したAssumptionで、Iの非実性を上書きしない。
        const ValueFacts permanentFacts = inferValueFacts(
            domain->expression, builtins_, mathematics_);
        if (isSubdomainOf(permanentFacts.domain, domain->domain))
            return TruthValue::True;
        if ((domain->domain == NumericDomain::Integer && permanentFacts.provablyNonInteger)
            || (domain->domain == NumericDomain::Rational && permanentFacts.provablyNonRational)
            || (permanentFacts.provablyNonReal && domain->domain != NumericDomain::Complex))
            return TruthValue::False;

        if (const TruthValue algebraic = proveAlgebraicDomain(
                domain->expression, domain->domain, builtins_, mathematics_);
            algebraic != TruthValue::Unknown)
            return algebraic;

        if (assumptions_.contains(predicate))
            return TruthValue::True;

        const ValueFacts valueFacts = facts(domain->expression);
        if (isSubdomainOf(valueFacts.domain, domain->domain))
            return TruthValue::True;
        if ((domain->domain == NumericDomain::Integer && valueFacts.provablyNonInteger)
            || (domain->domain == NumericDomain::Rational && valueFacts.provablyNonRational)
            || (valueFacts.provablyNonReal && domain->domain != NumericDomain::Complex))
            return TruthValue::False;

        return TruthValue::Unknown;
    }

    const auto& relationPredicate = std::get<RelationPredicate>(predicate);
    const auto lhs = assumedExactValue(relationPredicate.lhs, assumptions_, builtins_, mathematics_);
    const auto rhs = assumedExactValue(relationPredicate.rhs, assumptions_, builtins_, mathematics_);
    if (lhs || rhs) {
        const auto truth = prove(relation(relationPredicate.relation,
            lhs.value_or(relationPredicate.lhs), rhs.value_or(relationPredicate.rhs)));
        if (truth != TruthValue::Unknown)
            return truth;
    }
    if (relationPredicate.lhs == relationPredicate.rhs) {
        if (relationPredicate.relation == RelationKind::Equal)
            return TruthValue::True;
        if (relationPredicate.relation == RelationKind::LessEqual
            || relationPredicate.relation == RelationKind::GreaterEqual)
            return facts(relationPredicate.lhs).isProvablyReal() ? TruthValue::True : TruthValue::Unknown;
        if (relationPredicate.relation == RelationKind::NotEqual
            || relationPredicate.relation == RelationKind::Less
            || relationPredicate.relation == RelationKind::Greater)
            return TruthValue::False;
    }

    if (relationPredicate.lhs.isNumber() && relationPredicate.rhs.isNumber()) {
        const TruthValue numeric = proveNumberRelation(
            relationPredicate.relation,
            relationPredicate.lhs.asNumber(),
            relationPredicate.rhs.asNumber());
        if (numeric != TruthValue::Unknown)
            return numeric;
    }

    if (const TruthValue algebraic = proveAlgebraicRelation(
            relationPredicate.relation, relationPredicate.lhs, relationPredicate.rhs,
            builtins_, mathematics_);
        algebraic != TruthValue::Unknown)
        return algebraic;

    // MathRegistryのreal rangeが有限境界を持つ函数は，実引数・everywhere-definedが
    // 証明できる場合だけ，sin[x] <= 1 のような全域boundを利用する。
    if (const TruthValue range = proveRealRangeRelation(
            relationPredicate.relation, relationPredicate.lhs, relationPredicate.rhs, true,
            builtins_, mathematics_, assumptions_);
        range != TruthValue::Unknown)
        return range;
    if (const TruthValue range = proveRealRangeRelation(
            relationPredicate.relation, relationPredicate.rhs, relationPredicate.lhs, false,
            builtins_, mathematics_, assumptions_);
        range != TruthValue::Unknown)
        return range;

    // MathRegistryに「定義域内では決して0にならない」と登録された函数は、
    // exp[z]!=0 のような非零性を局所実装へ重複記述せず証明できる。
    if ((relationPredicate.relation == RelationKind::Equal
            || relationPredicate.relation == RelationKind::NotEqual)
        && (isZero(relationPredicate.lhs) || isZero(relationPredicate.rhs))) {
        const Expr& candidate = isZero(relationPredicate.lhs)
            ? relationPredicate.rhs : relationPredicate.lhs;
        if (candidate.isCall()) {
            const auto* function = mathematics_.findFunction(candidate.asCall().head);
            if (function && function->zeroRule == FunctionZeroRule::NeverZero) {
                // zeroRuleは「定義される点では非零」であってdefinednessそのものではない。
                // gamma[x]/gamma[x]のpole等を消さないため、現在の仮定から候補式の
                // 定義条件をすべて証明できる場合に限って非零性を利用する。
                const auto conditions = expressionDomainConditions(candidate, builtins_, mathematics_);
                if (conditions) {
                    bool defined = true;
                    for (const Predicate& condition : conditions->predicates()) {
                        if (prove(condition) != TruthValue::True) {
                            defined = false;
                            break;
                        }
                    }
                    if (defined)
                        return relationPredicate.relation == RelationKind::NotEqual
                            ? TruthValue::True : TruthValue::False;
                }
            }
        }
    }

    // Realと「非実であることが証明済み」のComplexは同値になり得ない。
    // これにより x in Real の下で x != I をTrueと証明できる。
    // 近似的な虚部判定ではなくValueFactsのexact domain知識だけを使う。
    if (relationPredicate.relation == RelationKind::Equal
        || relationPredicate.relation == RelationKind::NotEqual) {
        const ValueFacts lhsFacts = facts(relationPredicate.lhs);
        const ValueFacts rhsFacts = facts(relationPredicate.rhs);
        const bool disjointRealComplex =
            (lhsFacts.isProvablyReal() && rhsFacts.provablyNonReal)
            || (rhsFacts.isProvablyReal() && lhsFacts.provablyNonReal);
        if (disjointRealComplex)
            return relationPredicate.relation == RelationKind::NotEqual
                ? TruthValue::True
                : TruthValue::False;
        for (const auto& premise : assumptions_.predicates()) {
            const auto* domain = std::get_if<DomainPredicate>(&premise);
            if (!domain)
                continue;
            const Expr* other = nullptr;
            if (domain->expression == relationPredicate.lhs) other = &relationPredicate.rhs;
            else if (domain->expression == relationPredicate.rhs) other = &relationPredicate.lhs;
            if (other && prove(elementOf(*other, domain->domain)) == TruthValue::False)
                return boolTruth(relationPredicate.relation == RelationKind::NotEqual);
        }
    }

    // 数値・構造だけで確定できない命題に限って、明示Assumptionを採用する。
    if (assumptions_.contains(predicate))
        return TruthValue::True;
    if (assumptions_.contains(relation(
            reverseRelation(relationPredicate.relation),
            relationPredicate.rhs, relationPredicate.lhs)))
        return TruthValue::True;

    // a-b relation 0 は a relation b へexactに正規化できる。ordered relationでは
    // 再帰先がReal性まで証明できた場合だけTrue/Falseになるため，Complex順序を捏造しない。
    auto differenceRelation = [&](const Expr& difference, RelationKind comparison) -> std::optional<TruthValue> {
        if (!difference.isCall())
            return std::nullopt;
        const auto* definition = builtins_.find(difference.asCall().head);
        if (!definition || definition->id != evaluation::BuiltinId::Subtract
            || difference.asCall().arguments.size() != 2)
            return std::nullopt;
        const auto& arguments = difference.asCall().arguments;
        return prove(relation(comparison, arguments[0], arguments[1]));
    };

    if (isZero(relationPredicate.rhs)) {
        if (const auto normalized = differenceRelation(relationPredicate.lhs, relationPredicate.relation))
            if (*normalized != TruthValue::Unknown)
                return *normalized;
    }
    if (isZero(relationPredicate.lhs)) {
        if (const auto normalized = differenceRelation(relationPredicate.rhs, reverseRelation(relationPredicate.relation)))
            if (*normalized != TruthValue::Unknown)
                return *normalized;
    }

    // 明示前提の論理的な補集合も最低限認識する。solverのcase分岐で
    // a!=0 が与えられているのに a==0 側をUnknownとして残さないため。
    RelationKind complement = relationPredicate.relation;
    switch (relationPredicate.relation) {
    case RelationKind::Equal: complement = RelationKind::NotEqual; break;
    case RelationKind::NotEqual: complement = RelationKind::Equal; break;
    case RelationKind::Less: complement = RelationKind::GreaterEqual; break;
    case RelationKind::LessEqual: complement = RelationKind::Greater; break;
    case RelationKind::Greater: complement = RelationKind::LessEqual; break;
    case RelationKind::GreaterEqual: complement = RelationKind::Less; break;
    }
    if (assumptions_.contains(relation(
            complement, relationPredicate.lhs, relationPredicate.rhs))
        || assumptions_.contains(relation(
            reverseRelation(complement), relationPredicate.rhs, relationPredicate.lhs)))
        return TruthValue::False;

    if (isZero(relationPredicate.rhs))
        return proveSignRelation(
            relationPredicate.relation,
            facts(relationPredicate.lhs),
            true);
    if (isZero(relationPredicate.lhs))
        return proveSignRelation(
            relationPredicate.relation,
            facts(relationPredicate.rhs),
            false);

    // Reuse the strict/inclusive affine bounds already collected by value facts.
    // For instance, under x > 2 the sign of x - 1 proves that x < 1 is false.
    const auto symbolAndReal = [](const Expr& variable, const Expr& bound) {
        return variable.isSymbol() && bound.isNumber() && bound.asNumber().isReal();
    };
    if (!assumptions_.empty() && (symbolAndReal(relationPredicate.lhs, relationPredicate.rhs)
            || symbolAndReal(relationPredicate.rhs, relationPredicate.lhs))) {
        const Expr difference = Expr::call(builtins_.symbol(evaluation::BuiltinId::Subtract),
            {relationPredicate.lhs, relationPredicate.rhs});
        const ValueFacts differenceFacts = facts(difference);
        if (differenceFacts.isProvablyReal())
            return proveSignRelation(relationPredicate.relation, differenceFacts, true);
    }

    return TruthValue::Unknown;
}

} // namespace mmcal::mathematics
