#pragma once

#include "plot_program.hpp"
#include "plot_sampling.hpp"
#include "plot_view_transform.hpp"

#include "mathematics/angle.hpp"

#include <cstddef>
#include <optional>
#include <span>
#include <vector>

namespace mmcal::evaluation {
class EvaluationCancellationToken;
}

namespace mmcal::plot {

struct AdaptiveForcedRefinementSpan final {
    std::size_t segmentIndex = 0;
    numeric::BigFloat lowerParameter;
    numeric::BigFloat upperParameter;
    double maximumSpanMm = 0.75;
};

struct AdaptiveSamplingOptions final {
    std::size_t maxRecursion = 10;
    std::size_t maxTotalSamples = 16384;
    double chordToleranceMm = 0.10;
    double minimumSpanMm = 0.10;
    // open domain端はendpoint自体を評価できないため，通常のcoarse sampleだけでは
    // tan[x]^(-1/2)の有限極限やpole近傍が端まで届かない。最終viewport確定後に
    // この物理距離まで内側へ専用sampleを一つ置く。
    double openBoundaryApproachMm = 0.005;
    std::size_t rootRefinementIterations = 32;
    std::size_t extremumRefinementIterations = 12;
    bool preserveAxisIntersections = true;
    bool preserveLocalExtrema = true;
    // sin/cosの内部位相がこのturn数を超えて進む区間は，chord誤差に関係なく細分化する。
    // 1/8 turnなら隣接sample間を最大45deg相当に抑え，高周波函数のaliasを防ぐ。
    double maximumPhaseAdvanceTurns = 0.125;
    // 単純なsin/cos波形では，周期が画面上で十分密になった後だけphase-onlyの下限密度を緩める。
    // chord誤差判定はそのまま残るため，振幅が視認できる場合は通常どおり追加細分化される。
    bool enableScreenSpacePhaseLod = false;
    double phaseLodStartTurnsPerMm = 0.25;
    double maximumPhaseAdvanceTurnsAtLod = 0.25;
    // semantic anchorの反復 refinement は描画物理精度を超えて追わない。
    // 通常はかなり厳しく保ち，高密度phase LOD領域だけ0.20 mmまで緩める。
    double landmarkToleranceMm = 0.02;
    double phaseLodLandmarkToleranceMm = 0.20;
    // 画面上の物理長さに対する位相密度。1 turn = 1周期。
    // 0.5 turn/mmは約2 mm/cycleで，通常の描画ではこの密度を超える区間を追加細分化する。
    double maximumResolvedPhaseTurnsPerMm = 0.5;
    // minimumSpan/maxRecursionまで細分化してもこの密度を超える場合は，有限解像度では
    // 波形を忠実に解像できない区間としてUnresolvedOscillationを記録する。描画sampleは保持する。
    double unresolvedPhaseTurnsPerMm = 1.0;
    std::vector<AdaptiveForcedRefinementSpan> forcedRefinementSpans;
};

enum class AdaptiveSamplingStatus {
    Success,
    InvalidOptions,
    ProgramInitializationFailed,
    ResourceLimit,
    Cancelled
};

struct AdaptiveSamplingStatistics final {
    std::size_t evaluations = 0;
    std::size_t insertedSamples = 0;
    std::size_t xAxisIntercepts = 0;
    std::size_t yAxisIntercepts = 0;
    std::size_t viewportBoundaryIntersections = 0;
    std::size_t localExtrema = 0;
    std::size_t recursionLimitHits = 0;
    std::size_t phaseEvaluations = 0;
    std::size_t phaseRefinementTriggers = 0;
    std::size_t phaseLodRelaxations = 0;
    std::size_t unresolvedOscillationSpans = 0;
};

enum class AdaptiveUnresolvedReason {
    OscillationResolutionLimit
};

struct AdaptiveUnresolvedSpan final {
    std::size_t segmentIndex = 0;
    numeric::BigFloat lowerParameter;
    numeric::BigFloat upperParameter;
    AdaptiveUnresolvedReason reason = AdaptiveUnresolvedReason::OscillationResolutionLimit;
};

struct AdaptiveSamplingResult final {
    AdaptiveSamplingStatus status = AdaptiveSamplingStatus::InvalidOptions;
    std::optional<SampledCurve> curve;
    AdaptiveSamplingStatistics statistics;
    std::vector<AdaptiveUnresolvedSpan> unresolvedSpans;

    [[nodiscard]] explicit operator bool() const noexcept {
        return status == AdaptiveSamplingStatus::Success && curve.has_value();
    }
};

// 粗sampleをplot-layout-space(mm)のchord errorで細分化する。
// 意味のあるplot pointはsample vertexへ強制挿入し，後のGraphics Pathへそのまま残せる。
[[nodiscard]] AdaptiveSamplingResult refinePlotSamples(
    const PlotProgram& program,
    const SampledCurve& coarse,
    const PlotViewTransform& transform,
    mathematics::AngleSemantics angles,
    const AdaptiveSamplingOptions& options = {},
    std::span<const PlotProgram> phasePrograms = {});

[[nodiscard]] AdaptiveSamplingResult refineParametricPlotSamples(
    const PlotProgram& xProgram,
    const PlotProgram& yProgram,
    const SampledCurve2D& coarse,
    const PlotViewTransform& transform,
    mathematics::AngleSemantics angles,
    const AdaptiveSamplingOptions& options = {},
    const PlotProgram* sharedProgram = nullptr,
    const evaluation::EvaluationCancellationToken* cancellation = nullptr);

} // namespace mmcal::plot
