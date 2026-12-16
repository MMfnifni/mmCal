//sum・prod・meanなどの集約
#include "aggregate.hpp"

#include "builtins/exact_operations.hpp"
#include "builtins/array_helpers.hpp"
#include "builtins/comparison.hpp"
#include "mathematics/value_facts.hpp"
#include "error/error_message.hpp"
#include "numeric/big_int.hpp"
#include "numeric/number.hpp"
#include "numeric/rational.hpp"

#include <optional>

#include <cstdint>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace mmcal::builtins {
namespace {

using evaluation::BuiltinId;
using expression::Expr;
using numeric::BigInt;
using numeric::Number;

[[nodiscard]] Expr integer(std::int64_t value) {
    return Expr{Number{BigInt{value}}};
}

[[nodiscard]] Expr extrema(
    std::span<const Expr> arguments,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    BuiltinId id, bool minimum) {
    const std::string_view name = minimum ? "min" : "max";
    const auto items = detail::reductionItems(arguments, name);
    const auto held = [&] {
        return Expr::call(registry.symbol(id), std::vector<Expr>{arguments.begin(), arguments.end()});
    };
    bool unknownDomain = false;
    for (const auto& item : items) {
        evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::EvaluationStep);
        const auto facts = mathematics::inferValueFacts(item, registry, mathematics);
        if (!facts.isProvablyReal()) {
            if (facts.provablyNonReal || item.isBoolean() || item.isString() || item.isSolutionSet())
                error::throwCalcError(error::CalcErrorType::Type,
                    std::string{name} + " requires real observations");
            unknownDomain = true;
        }
    }
    if (unknownDomain) return held();

    const auto strict = minimum ? BuiltinId::Less : BuiltinId::Greater;
    const auto weak = minimum ? BuiltinId::LessEqual : BuiltinId::GreaterEqual;
    std::size_t best = 0;
    bool incomplete = false;
    for (std::size_t i = 1; i < items.size(); ++i) {
        if (items[i] == items[best]) continue;
        if (const auto better = proveNumericComparison(strict, items[i], items[best], registry, mathematics, angles)) {
            if (*better) best = i;
        }
        else {
            incomplete = true;
            if (const auto noLarger = proveNumericComparison(weak, items[i], items[best], registry, mathematics, angles))
                if (*noLarger) best = i;
        }
    }
    // 前の二値の比較が不明でも，後で大域的に証明された極値まで妨げる必要はない。
    if (incomplete) {
        for (std::size_t i = 0; i < items.size(); ++i) {
            if (items[i] == items[best]) continue;
            const auto proof = proveNumericComparison(weak, items[best], items[i], registry, mathematics, angles);
            if (!proof || !*proof) return held();
        }
    }
    return items[best];
}

} // namespace

Expr evaluateSum(
    std::span<const Expr> arguments,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    detail::requireArithmeticData(arguments, "sum", registry);
    std::vector<Expr> items = detail::reductionItems(arguments, "sum", 0, detail::ReductionShape::DenseLeaves);
    if (items.empty())
        return integer(0);
    return exact::add(std::move(items), registry, mathematics, angles);
}

Expr evaluateProduct(
    std::span<const Expr> arguments,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    detail::requireArithmeticData(arguments, "prod", registry);
    std::vector<Expr> items = detail::reductionItems(arguments, "prod", 0, detail::ReductionShape::DenseLeaves);
    if (items.empty())
        return integer(1);
    return exact::multiply(std::move(items), registry, mathematics, angles);
}

Expr evaluateMin(
    std::span<const Expr> arguments,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    return extrema(arguments, registry, mathematics, angles, BuiltinId::Min, true);
}

Expr evaluateMax(
    std::span<const Expr> arguments,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    return extrema(arguments, registry, mathematics, angles, BuiltinId::Max, false);
}

Expr evaluateMean(
    std::span<const Expr> arguments,
    const evaluation::BuiltinRegistry& registry,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles) {
    detail::requireArithmeticData(arguments, "mean", registry);
    std::vector<Expr> items = detail::reductionItems(arguments, "mean");
    if (items.empty())
        error::throwCalcError(error::CalcErrorType::Domain, "mean of an empty array is undefined");
    const std::size_t count = items.size();
    Expr total = exact::add(std::move(items), registry, mathematics, angles);
    return exact::divide(std::move(total), Expr{Number{BigInt::parse(std::to_string(count))}},
        registry, mathematics, angles);
}

} // namespace mmcal::builtins
