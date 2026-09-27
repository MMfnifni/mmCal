#pragma once

#include "evaluation/builtin_registry.hpp"
#include "expression/expr.hpp"
#include "mathematics/angle.hpp"
#include "mathematics/math_registry.hpp"
#include "numeric/rational.hpp"

#include <array>
#include <cstdint>
#include <optional>
#include <unordered_map>
#include <variant>
#include <vector>

namespace mmcal::geometry {

using GeometryObjectId = std::uint64_t;

struct ExactPoint2D final {
    expression::Expr x;
    expression::Expr y;
};

struct ExactSegment2D final {
    ExactPoint2D start;
    ExactPoint2D end;
};

struct ExactLine2D final {
    ExactPoint2D first;
    ExactPoint2D second;
};

// Circleは交点等で平方根を避けるためr^2を主値として保持する。
// construction/queryが正のrそのものを既にexactに持つ場合だけpositiveRadiusへcacheする。
// これにより3拘束円をdocument化するとき，sqrt[expanded r^2]を再構成して
// 高価な代数数処理へ戻る必要がない。
struct ExactCircle2D final {
    ExactPoint2D center;
    expression::Expr radiusSquared;
    std::optional<expression::Expr> positiveRadius = std::nullopt;
};

using GeometryValue = std::variant<ExactPoint2D, ExactSegment2D, ExactLine2D, ExactCircle2D>;

enum class GeometryObjectKind : std::uint8_t {
    FreePoint,
    Midpoint,
    Segment,
    Line,
    Circle
};

enum class GeometryEvaluationStatus : std::uint8_t {
    Defined,
    Degenerate,
    Unresolved
};

struct FreePointDefinition final {
    ExactPoint2D point;
};

struct MidpointDefinition final {
    GeometryObjectId first = 0;
    GeometryObjectId second = 0;
};

struct SegmentDefinition final {
    GeometryObjectId start = 0;
    GeometryObjectId end = 0;
};

struct LineDefinition final {
    GeometryObjectId first = 0;
    GeometryObjectId second = 0;
};

// Query結果を独立したLineとしてdocumentへ凍結するための定義。
// source constructionへのdependencyは持たない。
struct ExplicitLineDefinition final {
    ExactLine2D line;
};

struct CircleCenterRadiusDefinition final {
    GeometryObjectId center = 0;
    expression::Expr radius;
};

struct CircleCenterPointDefinition final {
    GeometryObjectId center = 0;
    GeometryObjectId point = 0;
};

using GeometryDefinition = std::variant<
    FreePointDefinition,
    MidpointDefinition,
    SegmentDefinition,
    LineDefinition,
    ExplicitLineDefinition,
    CircleCenterRadiusDefinition,
    CircleCenterPointDefinition>;

struct GeometryEvaluation final {
    GeometryEvaluationStatus status = GeometryEvaluationStatus::Unresolved;
    std::optional<GeometryValue> value;
};

struct GeometryObject final {
    GeometryObjectId id = 0;
    GeometryObjectKind kind = GeometryObjectKind::FreePoint;
    GeometryDefinition definition;
    GeometryEvaluation evaluation;
    std::vector<GeometryObjectId> dependencies;
    std::uint64_t constructionOrder = 0;
};

enum class GeometryMutationStatus : std::uint8_t {
    Success,
    DuplicateId,
    NotFound,
    NotFreePoint,
    WrongKind,
    MissingDependency,
    InvalidScalar,
    InvalidRadius
};

struct GeometryMutationResult final {
    GeometryMutationStatus status = GeometryMutationStatus::Success;
    std::vector<GeometryObjectId> changedObjectIds;

    [[nodiscard]] explicit operator bool() const noexcept {
        return status == GeometryMutationStatus::Success;
    }
};

enum class GeometryQueryStatus : std::uint8_t {
    Success,
    NotFound,
    WrongKind,
    Degenerate,
    Unresolved
};

struct GeometryQueryResult final {
    GeometryQueryStatus status = GeometryQueryStatus::Success;
    std::vector<GeometryValue> candidates;

    [[nodiscard]] explicit operator bool() const noexcept {
        return status == GeometryQueryStatus::Success;
    }
};

struct CirclePointConstraint final {
    GeometryObjectId point = 0;
};

// 初版ではLineまたはCircleを支持幾何として扱う。将来CircularArcを追加する場合も，
// 同じtangent constraintにarc-domain検証を追加して拡張できる。
struct CircleTangentConstraint final {
    GeometryObjectId object = 0;
};

// Formula等，GeometrySessionへ登録していない一時supportを3要素円へ渡す。
// 初版ではExactLine2D/ExactCircle2Dのみを受理する。
struct CircleTangentGeometryConstraint final {
    GeometryValue support;
};

struct CircleRadiusConstraint final {
    expression::Expr radius;
};

using CircleThreeConstraint = std::variant<
    CirclePointConstraint,
    CircleTangentConstraint,
    CircleTangentGeometryConstraint,
    CircleRadiusConstraint>;

// Q(sqrt(r)) に収まるexact scalarを，小さい canonical expressionへ正規化する。
// Geometry/GUI fast path向けであり，一般AlgebraicNumber canonicalizerの代替ではない。
[[nodiscard]] std::optional<expression::Expr> canonicalQuadraticSurdExpression(
    const expression::Expr& expression,
    const evaluation::BuiltinRegistry& builtins);

// q in Q(sqrt(r)) が同じ二次体の完全平方なら，principal sqrt(q) を
// u+v*sqrt(r) のcanonical exact式へ戻す。例: sqrt(9-4sqrt(2)) -> -1+2sqrt(2)。
[[nodiscard]] std::optional<expression::Expr> canonicalQuadraticSurdSquareRootExpression(
    const expression::Expr& expression,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics);

// GUI documentとは独立したexact geometry評価session。
// object IDとdefinitionはfrontendがsource of truthとして保持し，このsessionは
// dependency graphとcanonical exact valueのcacheだけを持つ。
class GeometrySession final {
public:
    GeometrySession(
        const evaluation::BuiltinRegistry& builtins,
        const mathematics::MathRegistry& mathematics,
        const mathematics::AngleSemantics& angles);

    [[nodiscard]] GeometryMutationResult addFreePoint(
        GeometryObjectId id,
        expression::Expr x,
        expression::Expr y);
    [[nodiscard]] GeometryMutationResult addFreePoint(
        GeometryObjectId id,
        numeric::Rational x,
        numeric::Rational y);
    [[nodiscard]] GeometryMutationResult addMidpoint(
        GeometryObjectId id,
        GeometryObjectId first,
        GeometryObjectId second);
    [[nodiscard]] GeometryMutationResult addSegment(
        GeometryObjectId id,
        GeometryObjectId start,
        GeometryObjectId end);
    [[nodiscard]] GeometryMutationResult addLine(
        GeometryObjectId id,
        GeometryObjectId first,
        GeometryObjectId second);
    [[nodiscard]] GeometryMutationResult addExplicitLine(
        GeometryObjectId id,
        ExactPoint2D first,
        ExactPoint2D second);
    [[nodiscard]] GeometryMutationResult addCircleByCenterRadius(
        GeometryObjectId id,
        GeometryObjectId center,
        expression::Expr radius);
    [[nodiscard]] GeometryMutationResult addCircleByCenterPoint(
        GeometryObjectId id,
        GeometryObjectId center,
        GeometryObjectId point);

    [[nodiscard]] GeometryMutationResult updateFreePoint(
        GeometryObjectId id,
        expression::Expr x,
        expression::Expr y);
    [[nodiscard]] GeometryMutationResult updateFreePoint(
        GeometryObjectId id,
        numeric::Rational x,
        numeric::Rational y);
    [[nodiscard]] GeometryMutationResult updateMidpoint(
        GeometryObjectId id,
        GeometryObjectId first,
        GeometryObjectId second);
    [[nodiscard]] GeometryMutationResult updateSegment(
        GeometryObjectId id,
        GeometryObjectId start,
        GeometryObjectId end);
    [[nodiscard]] GeometryMutationResult updateLine(
        GeometryObjectId id,
        GeometryObjectId first,
        GeometryObjectId second);
    [[nodiscard]] GeometryMutationResult updateCircleByCenterRadius(
        GeometryObjectId id,
        GeometryObjectId center,
        expression::Expr radius);
    [[nodiscard]] GeometryMutationResult updateCircleByCenterPoint(
        GeometryObjectId id,
        GeometryObjectId center,
        GeometryObjectId point);

    // Queryはsessionを変更しない。frontendは候補をpreviewし，選択された候補だけを
    // FreePoint/ExplicitLineとしてmaterializeする。
    [[nodiscard]] GeometryQueryResult intersections(
        GeometryObjectId first,
        GeometryObjectId second) const;
    // Documentへ登録していない一時的なexact geometry同士にも同じ算法を使う。
    // GUIのFormulaをaffine lineへexact lowerする場合などで利用する。
    [[nodiscard]] GeometryQueryResult intersections(
        const GeometryValue& first,
        const GeometryValue& second) const;
    [[nodiscard]] GeometryQueryResult lineThroughPoints(
        const ExactPoint2D& first,
        const ExactPoint2D& second) const;
    [[nodiscard]] GeometryQueryResult tangentsThroughPoint(
        GeometryObjectId point,
        GeometryObjectId circle) const;
    // LinearFunctionConstruction用のprimitive exact経路。document IDへ依存せず，
    // 既にlower済みのPoint/Circleから直接finite line候補を構成する。
    [[nodiscard]] GeometryQueryResult tangentsThroughPoint(
        const ExactPoint2D& point,
        const ExactCircle2D& circle) const;
    [[nodiscard]] GeometryQueryResult commonTangents(
        const ExactCircle2D& first,
        const ExactCircle2D& second) const;
    [[nodiscard]] GeometryQueryResult circlesFromCenterAndTangent(
        GeometryObjectId center,
        const GeometryValue& support) const;
    [[nodiscard]] GeometryQueryResult circlesFromThreeConstraints(
        const std::array<CircleThreeConstraint, 3>& constraints) const;

    // parentを消す場合は従属objectも同時に削除する。返却順は依存側からparent側。
    [[nodiscard]] GeometryMutationResult eraseCascade(GeometryObjectId id);

    [[nodiscard]] const GeometryObject* find(GeometryObjectId id) const noexcept;
    [[nodiscard]] std::size_t size() const noexcept;
    void clear() noexcept;

private:
    const evaluation::BuiltinRegistry& builtins_;
    const mathematics::MathRegistry& mathematics_;
    const mathematics::AngleSemantics& angles_;
    std::unordered_map<GeometryObjectId, GeometryObject> objects_;
    std::unordered_map<GeometryObjectId, std::vector<GeometryObjectId>> dependents_;
    std::uint64_t nextConstructionOrder_ = 1;

    [[nodiscard]] expression::Expr normalize(expression::Expr expression) const;
    [[nodiscard]] bool normalizeExactReal(expression::Expr& expression) const;
    [[nodiscard]] GeometryMutationResult addObject(
        GeometryObjectId id,
        GeometryObjectKind kind,
        GeometryDefinition definition,
        std::vector<GeometryObjectId> dependencies);
    [[nodiscard]] GeometryMutationResult replaceObjectDefinition(
        GeometryObjectId id,
        GeometryObjectKind expectedKind,
        GeometryDefinition definition,
        std::vector<GeometryObjectId> dependencies);
    [[nodiscard]] GeometryEvaluation evaluate(const GeometryObject& object) const;
    [[nodiscard]] std::vector<GeometryObjectId> recomputeFrom(GeometryObjectId id);
};

} // namespace mmcal::geometry
