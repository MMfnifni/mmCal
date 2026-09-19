#pragma once

#include "engine_protocol.hpp"

#include "evaluation/evaluation_budget.hpp"
#include "kernel/kernel_session.hpp"

#include <span>

namespace mmcal::engine {

class PlotService final {
public:
    PlotService() = default;

    [[nodiscard]] Frame buildPlot(
        std::uint64_t requestId,
        std::span<const std::uint8_t> payload,
        const evaluation::EvaluationCancellationToken& cancellation);

    [[nodiscard]] Frame buildParametricPlot(
        std::uint64_t requestId,
        std::span<const std::uint8_t> payload,
        const evaluation::EvaluationCancellationToken& cancellation);

private:
    kernel::KernelSession session_;
};

} // namespace mmcal::engine
