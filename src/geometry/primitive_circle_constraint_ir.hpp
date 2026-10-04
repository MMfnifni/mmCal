#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <utility>
#include <variant>
#include <vector>

namespace mmcal::geometry {

// CircleThreeConstraints の primitive 意味論。
// 4 種類から 3 拘束を取る全 20 multiset を正規入力として扱う。
// Radius も Point/Line/Circle と同格の拘束であり，複数 Radius は入力エラーにしない。
// 同値な Radius は冗長行，異なる Radius は矛盾行として linear rank 判定へ流す。
enum class PrimitiveCircleConstraintKind : std::uint8_t {
    Point,
    Line,
    Circle,
    Radius
};

enum class PrimitiveCircleConstraintCombination : std::uint8_t {
    PPP,
    PPL,
    PPC,
    PPR,
    PLL,
    PLC,
    PLR,
    PCC,
    PCR,
    PRR,
    LLL,
    LLC,
    LLR,
    LCC,
    LCR,
    LRR,
    CCC,
    CCR,
    CRR,
    RRR
};

struct PrimitiveCircleConstraintSemantics final {
    PrimitiveCircleConstraintCombination combination =
        PrimitiveCircleConstraintCombination::PPP;
    std::array<std::size_t, 4> counts{};
    std::size_t orientedBranchCount = 1;
};

[[nodiscard]] constexpr PrimitiveCircleConstraintSemantics primitiveCircleConstraintSemantics(
    const std::array<PrimitiveCircleConstraintKind, 3>& kinds) noexcept {
    PrimitiveCircleConstraintSemantics result;
    for (const PrimitiveCircleConstraintKind kind : kinds)
        ++result.counts[static_cast<std::size_t>(kind)];

    const auto p = result.counts[static_cast<std::size_t>(PrimitiveCircleConstraintKind::Point)];
    const auto l = result.counts[static_cast<std::size_t>(PrimitiveCircleConstraintKind::Line)];
    const auto c = result.counts[static_cast<std::size_t>(PrimitiveCircleConstraintKind::Circle)];
    const auto r = result.counts[static_cast<std::size_t>(PrimitiveCircleConstraintKind::Radius)];
    result.orientedBranchCount = std::size_t{1} << (l + c);

    if (p == 3) result.combination = PrimitiveCircleConstraintCombination::PPP;
    else if (p == 2 && l == 1) result.combination = PrimitiveCircleConstraintCombination::PPL;
    else if (p == 2 && c == 1) result.combination = PrimitiveCircleConstraintCombination::PPC;
    else if (p == 2 && r == 1) result.combination = PrimitiveCircleConstraintCombination::PPR;
    else if (p == 1 && l == 2) result.combination = PrimitiveCircleConstraintCombination::PLL;
    else if (p == 1 && l == 1 && c == 1) result.combination = PrimitiveCircleConstraintCombination::PLC;
    else if (p == 1 && l == 1 && r == 1) result.combination = PrimitiveCircleConstraintCombination::PLR;
    else if (p == 1 && c == 2) result.combination = PrimitiveCircleConstraintCombination::PCC;
    else if (p == 1 && c == 1 && r == 1) result.combination = PrimitiveCircleConstraintCombination::PCR;
    else if (p == 1 && r == 2) result.combination = PrimitiveCircleConstraintCombination::PRR;
    else if (l == 3) result.combination = PrimitiveCircleConstraintCombination::LLL;
    else if (l == 2 && c == 1) result.combination = PrimitiveCircleConstraintCombination::LLC;
    else if (l == 2 && r == 1) result.combination = PrimitiveCircleConstraintCombination::LLR;
    else if (l == 1 && c == 2) result.combination = PrimitiveCircleConstraintCombination::LCC;
    else if (l == 1 && c == 1 && r == 1) result.combination = PrimitiveCircleConstraintCombination::LCR;
    else if (l == 1 && r == 2) result.combination = PrimitiveCircleConstraintCombination::LRR;
    else if (c == 3) result.combination = PrimitiveCircleConstraintCombination::CCC;
    else if (c == 2 && r == 1) result.combination = PrimitiveCircleConstraintCombination::CCR;
    else if (c == 1 && r == 2) result.combination = PrimitiveCircleConstraintCombination::CRR;
    else result.combination = PrimitiveCircleConstraintCombination::RRR;
    return result;
}

template <class Scalar>
struct PrimitiveCirclePointIR final {
    Scalar x;
    Scalar y;
    Scalar normSquared;
};

template <class Scalar>
struct PrimitiveCircleLineIR final {
    // 接触条件の式：a*H+b*K+c=sign*R*norm。
    Scalar a;
    Scalar b;
    Scalar c;
    Scalar norm;
    Scalar normSquared;
};

template <class Scalar>
struct PrimitiveCircleCircleIR final {
    Scalar x;
    Scalar y;
    Scalar radius;
    Scalar radiusSquared;
    Scalar centerNormSquared;
};

template <class Scalar>
struct PrimitiveCircleRadiusIR final {
    Scalar radius;
};

template <class Scalar>
using PrimitiveCircleConstraintIR = std::variant<
    PrimitiveCirclePointIR<Scalar>,
    PrimitiveCircleLineIR<Scalar>,
    PrimitiveCircleCircleIR<Scalar>,
    PrimitiveCircleRadiusIR<Scalar>>;

template <class Scalar>
[[nodiscard]] constexpr PrimitiveCircleConstraintKind primitiveCircleConstraintKind(
    const PrimitiveCircleConstraintIR<Scalar>& constraint) noexcept {
    if (std::holds_alternative<PrimitiveCirclePointIR<Scalar>>(constraint))
        return PrimitiveCircleConstraintKind::Point;
    if (std::holds_alternative<PrimitiveCircleLineIR<Scalar>>(constraint))
        return PrimitiveCircleConstraintKind::Line;
    if (std::holds_alternative<PrimitiveCircleCircleIR<Scalar>>(constraint))
        return PrimitiveCircleConstraintKind::Circle;
    return PrimitiveCircleConstraintKind::Radius;
}

struct PrimitiveCircleBranchFamily final {
    // Point/Radius は 0，Line/Circle は {-1,+1}。
    std::array<int, 3> signs{};
};

template <class Scalar>
[[nodiscard]] std::vector<PrimitiveCircleBranchFamily> primitiveCircleBranchFamilies(
    const std::array<PrimitiveCircleConstraintIR<Scalar>, 3>& constraints) {
    std::vector<PrimitiveCircleBranchFamily> result(1);
    for (std::size_t index = 0; index < constraints.size(); ++index) {
        const PrimitiveCircleConstraintKind kind = primitiveCircleConstraintKind(constraints[index]);
        if (kind != PrimitiveCircleConstraintKind::Line
            && kind != PrimitiveCircleConstraintKind::Circle)
            continue;
        const std::size_t originalSize = result.size();
        result.reserve(originalSize * 2);
        for (std::size_t family = 0; family < originalSize; ++family) {
            result[family].signs[index] = -1;
            PrimitiveCircleBranchFamily positive = result[family];
            positive.signs[index] = 1;
            result.push_back(std::move(positive));
        }
    }
    return result;
}

template <class Scalar>
struct PrimitiveCircleLinearRow4 final {
    // 係数と{H,K,R,Q}の内積をrhsとし，Q=H^2+K^2-R^2とする。
    std::array<Scalar, 4> coefficient;
    Scalar rhs;
};

// Scalar の具体型に依存しない primitive row generator。
// scale(value,n), negate(value), subtract(lhs,rhs) だけを要求するため，double と
// exact field element が同一の幾何式を使える。次段階ではこの row を直接 exact
// Gaussian elimination へ渡す。
template <class Scalar, class Scale, class Negate, class Subtract>
[[nodiscard]] std::optional<PrimitiveCircleLinearRow4<Scalar>> primitiveCircleLinearRow(
    const PrimitiveCircleConstraintIR<Scalar>& constraint,
    int sign,
    const Scalar& zero,
    const Scalar& one,
    Scale&& scale,
    Negate&& negate,
    Subtract&& subtract) {
    if (const auto* point = std::get_if<PrimitiveCirclePointIR<Scalar>>(&constraint)) {
        return PrimitiveCircleLinearRow4<Scalar>{
            {scale(point->x, -2), scale(point->y, -2), zero, one},
            negate(point->normSquared)};
    }
    if (const auto* line = std::get_if<PrimitiveCircleLineIR<Scalar>>(&constraint)) {
        if (sign == 0)
            return std::nullopt;
        return PrimitiveCircleLinearRow4<Scalar>{
            {line->a, line->b, scale(line->norm, -sign), zero},
            negate(line->c)};
    }
    if (const auto* circle = std::get_if<PrimitiveCircleCircleIR<Scalar>>(&constraint)) {
        if (sign == 0)
            return std::nullopt;
        return PrimitiveCircleLinearRow4<Scalar>{
            {scale(circle->x, -2), scale(circle->y, -2),
             scale(circle->radius, -2 * sign), one},
            subtract(circle->radiusSquared, circle->centerNormSquared)};
    }
    const auto& radius = std::get<PrimitiveCircleRadiusIR<Scalar>>(constraint);
    return PrimitiveCircleLinearRow4<Scalar>{{zero, zero, one, zero}, radius.radius};
}

} // namespace mmcal::geometry
