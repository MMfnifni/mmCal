#pragma once

#include "engine_protocol.hpp"
#include "geometry_service.hpp"

#include "evaluation/evaluation_budget.hpp"
#include "kernel/kernel_session.hpp"

#include <span>

namespace mmcal::engine {

// mmPlot documentの可視objectをGraphicsSceneへcomposeし，既存graphics backendへ送る。
// GUI bitmapのcaptureは行わず，PlotのBezier/Ellipse等のexact primitiveを保持する。
class ExportService final {
public:
    explicit ExportService(const GeometryService& geometryService)
        : geometryService_(geometryService) {}

    [[nodiscard]] Frame exportGraphics(
        std::uint64_t requestId,
        std::span<const std::uint8_t> payload,
        const evaluation::EvaluationCancellationToken& cancellation);

private:
    const GeometryService& geometryService_;
    kernel::KernelSession session_;
};

} // namespace mmcal::engine
