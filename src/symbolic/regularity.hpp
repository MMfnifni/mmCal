#pragma once

#include "expression/expr.hpp"
#include "evaluation/builtin_registry.hpp"
#include "mathematics/angle.hpp"
#include "mathematics/assumption_set.hpp"
#include "mathematics/math_registry.hpp"
#include "mathematics/truth_value.hpp"
#include "symbolic/polynomial.hpp"

#include <array>
#include <optional>
#include <vector>

namespace mmcal::symbolic {

// 閉実区間の全称命題。Falseは定義済みの反例がある場合だけ返す。
[[nodiscard]] bool realCalculusFrontendsDefined(
    const expression::Expr& value, const expression::Symbol& variable,
    const expression::Expr& lower, const expression::Expr& upper,
    const evaluation::BuiltinRegistry& builtins, const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles, const mathematics::AssumptionSet& assumptions = {});

[[nodiscard]] bool realCalculusAssumptionsOnInterval(
    const mathematics::AssumptionSet& requested, const expression::Symbol& variable,
    const expression::Expr& lower, const expression::Expr& upper,
    const evaluation::BuiltinRegistry& builtins, const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles, const mathematics::AssumptionSet& assumptions = {});

[[nodiscard]] mathematics::TruthValue proveRealIntervalRelation(
    const expression::Expr& condition, const expression::Symbol& variable,
    const expression::Expr& lower, const expression::Expr& upper,
    const evaluation::BuiltinRegistry& builtins, const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles, const mathematics::AssumptionSet& assumptions = {});

// 連続な有限実函数，または有理数境界を持つ有限個の有界な区分函数。
[[nodiscard]] bool realRiemannIntegrable(
    const expression::Expr& value,const expression::Symbol& variable,
    const expression::Expr& lower,const expression::Expr& upper,
    const evaluation::BuiltinRegistry& builtins,const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,const mathematics::AssumptionSet& assumptions = {});

// 元の函数の連続性を確認した後の包含上下界。厳密な最良値とは限らない。
[[nodiscard]] std::optional<std::array<expression::Expr,2>> realIntegralBounds(
    const expression::Expr& value, const expression::Symbol& variable,
    const expression::Expr& lower, const expression::Expr& upper,
    const evaluation::BuiltinRegistry& builtins, const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles, const mathematics::AssumptionSet& assumptions = {});

enum class RegularityReason {
    None, Unsupported, UnprovedDomain, Undefined, MissingBranch,
    Discontinuous, DerivativeMismatch
};

// 実変数に沿うC^0/C^1/C^2の十分条件・反証を保持する。
// UnknownはFalseとは異なる。点は両側，閉区間の端点は区間内の片側で判定する。
struct RealRegularityResult final {
    std::array<mathematics::TruthValue, 3> orders{
        mathematics::TruthValue::Unknown, mathematics::TruthValue::Unknown,
        mathematics::TruthValue::Unknown};
    RegularityReason reason = RegularityReason::Unsupported;
    std::optional<expression::Expr> witness;
};

[[nodiscard]] RealRegularityResult realRegularityAt(
    const expression::Expr& value, const expression::Symbol& variable,
    const expression::Expr& point, const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics, const mathematics::AngleSemantics& angles,
    const mathematics::AssumptionSet& assumptions = {});

[[nodiscard]] RealRegularityResult realRegularityOnInterval(
    const expression::Expr& value, const expression::Symbol& variable,
    const expression::Expr& lower, const expression::Expr& upper,
    const evaluation::BuiltinRegistry& builtins, const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles, const mathematics::AssumptionSet& assumptions = {});

// 接続済みの有限Taylor jet。C^kをC^infinityや解析性へ昇格させない。
[[nodiscard]] std::optional<std::vector<expression::Expr>> realRegularityJet(
    const expression::Expr& value, const expression::Symbol& variable,
    const expression::Expr& point, std::size_t order,
    const evaluation::BuiltinRegistry& builtins, const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles, const mathematics::AssumptionSet& assumptions = {});

namespace detail {

// 開端点を定義済みと仮定せず，区間内部だけのC^0十分条件を返す。
[[nodiscard]] mathematics::TruthValue realContinuityOnOpenInterval(
    const expression::Expr& value, const expression::Symbol& variable,
    const expression::Expr& lower, const expression::Expr& upper,
    const evaluation::BuiltinRegistry& builtins, const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles, const mathematics::AssumptionSet& assumptions = {});

[[nodiscard]] std::optional<std::vector<numeric::Rational>> rationalCaseRoots(RationalPolynomial polynomial);

struct RationalCaseJet final {
    expression::Expr value;
    expression::Expr derivative;
    std::vector<expression::Expr> coefficients;
};

struct RealCasePartition final {
    std::vector<numeric::Rational> boundaries;
    std::vector<std::optional<std::size_t>> cells;
    std::vector<std::optional<std::size_t>> points;
    std::vector<bool> active;
    bool ordered = false;
};

[[nodiscard]] std::optional<RealCasePartition> partitionRealCases(
    const expression::Expr& value, const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins, const mathematics::MathRegistry& mathematics);

[[nodiscard]] bool rationalCaseValue(const expression::Expr& value,
    const evaluation::BuiltinRegistry& builtins, std::size_t depth = 0);
[[nodiscard]] std::optional<RationalCaseJet> rationalCaseJet(
    const expression::Expr& value, const expression::Symbol& variable,
    const expression::Expr& point, const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics, const mathematics::AngleSemantics& angles,
    std::size_t order = 1, const mathematics::AssumptionSet& assumptions = {});
[[nodiscard]] std::optional<expression::Expr> rationalCasePointValue(
    const expression::Expr& value, const expression::Symbol& variable,
    const expression::Expr& point, const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics, const mathematics::AngleSemantics& angles,
    const mathematics::AssumptionSet& assumptions = {});
[[nodiscard]] bool equalCaseValues(const expression::Expr& lhs, const expression::Expr& rhs,
    const evaluation::BuiltinRegistry& builtins, const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles, const mathematics::AssumptionSet& assumptions = {});
[[nodiscard]] bool rationalCaseDomain(const expression::Expr& value,
    const expression::Symbol& variable, const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics, const mathematics::AngleSemantics& angles,
    const std::vector<numeric::Rational>* allowedHoles = nullptr,
    const expression::Expr* point = nullptr, const mathematics::AssumptionSet& assumptions = {});

} // namespace detail
} // namespace mmcal::symbolic
