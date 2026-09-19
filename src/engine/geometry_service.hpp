#pragma once

#include "engine_protocol.hpp"

#include "evaluation/evaluation_budget.hpp"
#include "geometry/geometry_session.hpp"
#include "kernel/kernel_session.hpp"

#include <span>
#include <optional>
#include <variant>

namespace mmcal::engine {

struct GeometryRenderPoint final {
    double x = 0.0;
    double y = 0.0;
};

struct GeometryRenderSegment final {
    GeometryRenderPoint start;
    GeometryRenderPoint end;
};

struct GeometryRenderLine final {
    GeometryRenderPoint first;
    GeometryRenderPoint second;
};

struct GeometryRenderCircle final {
    GeometryRenderPoint center;
    double radius = 0.0;
};

using GeometryRenderValue = std::variant<
    GeometryRenderPoint, GeometryRenderSegment, GeometryRenderLine, GeometryRenderCircle>;

struct GeometryRenderSnapshot final {
    std::uint64_t id = 0;
    GeometryRenderValue value;
};

// mmPlot documentから送られるgeometry constructionをexactに評価し，
// 描画用近似値を含むsnapshotを返す。永続documentはfrontend側がsource of truth。
class GeometryService final {
public:
    GeometryService();

    [[nodiscard]] Frame mutate(
        std::uint64_t requestId,
        std::span<const std::uint8_t> payload);
    [[nodiscard]] Frame query(
        std::uint64_t requestId,
        std::span<const std::uint8_t> payload,
        const evaluation::EvaluationCancellationToken& cancellation);

    // Exportはdocument定義ではなく，現在のexact GeometrySessionをsource of truthとして参照する。
    // Graphics backendへ渡す段階だけ有限doubleへ落とす。
    [[nodiscard]] std::optional<GeometryRenderSnapshot> renderSnapshot(
        std::uint64_t objectId) const;

private:
    kernel::KernelSession kernel_;
    geometry::GeometrySession geometry_;
};

} // namespace mmcal::engine
