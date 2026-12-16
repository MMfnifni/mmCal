#include "plot_adaptive_sampling.hpp"
#include "evaluation/evaluation_budget.hpp"

#include "approximation/certified_constants.hpp"
#include "approximation/certified_sqrt.hpp"
#include "numeric/big_int.hpp"
#include "numeric/rounding_mode.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <map>
#include <memory>
#include <optional>
#include <span>
#include <utility>
#include <vector>

namespace mmcal::plot {
namespace {

using numeric::BigFloat;
using numeric::BigInt;
using numeric::RoundingMode;

[[nodiscard]] BigFloat midpoint(const BigFloat& lhs, const BigFloat& rhs, std::size_t precisionBits) {
    const auto sum = numeric::add(lhs, rhs, precisionBits, RoundingMode::NearestEven);
    const auto two = BigFloat::fromBigInt(BigInt{2}, precisionBits, RoundingMode::NearestEven);
    return numeric::divide(sum, two, precisionBits, RoundingMode::NearestEven);
}

// layout側のdouble比率をBigFloat演算へ持ち込むため，doubleの有効桁内でdyadic化する。
// Plot layoutは元々double mmなので，ここで数学的domain判定のexactnessを緩めるものではない。
[[nodiscard]] BigFloat layoutRatio(double value, std::size_t precisionBits) {
    int exponent = 0;
    const double fraction = std::frexp(value, &exponent);
    constexpr int mantissaBits = 52;
    const auto significand = static_cast<std::int64_t>(
        std::llround(std::ldexp(fraction, mantissaBits)));
    return BigFloat::fromDyadic(
        BigInt{significand}, exponent - mantissaBits,
        precisionBits, RoundingMode::NearestEven);
}

[[nodiscard]] BigFloat absolute(BigFloat value) {
    return value.isNegative() ? -value : value;
}

[[nodiscard]] BigFloat phasePeriod(
    mathematics::AngleSemantics angles,
    std::size_t precisionBits) {
    BigFloat period;
    switch (angles.defaultUnit()) {
    case mathematics::AngleUnit::Degree:
        period = BigFloat::fromBigInt(
            BigInt{360}, precisionBits, RoundingMode::NearestEven);
        break;
    case mathematics::AngleUnit::Gradian:
        period = BigFloat::fromBigInt(
            BigInt{400}, precisionBits, RoundingMode::NearestEven);
        break;
    case mathematics::AngleUnit::Radian:
    default: {
        const auto pi = approximation::enclosePi(precisionBits).interval;
        const BigFloat piMid = midpoint(pi.lower(), pi.upper(), precisionBits);
        const BigFloat two = BigFloat::fromBigInt(
            BigInt{2}, precisionBits, RoundingMode::NearestEven);
        period = numeric::multiply(
            piMid, two, precisionBits, RoundingMode::NearestEven);
        break;
    }
    }
    return period;
}

struct PhaseRefinementAssessment final {
    bool needsRefinement = false;
    bool unresolvedAtTerminalResolution = false;
    bool discardMiddleWhenResolved = false;
};

class PhaseRefinementEvaluator final {
public:
    PhaseRefinementEvaluator(
        std::span<const PlotProgram> programs,
        std::size_t precisionBits,
        mathematics::AngleSemantics angles,
        double maximumAdvanceTurns,
        bool enableScreenSpaceLod,
        double lodStartTurnsPerMm,
        double maximumAdvanceTurnsAtLod,
        double maximumResolvedTurnsPerMm,
        double unresolvedTurnsPerMm,
        AdaptiveSamplingStatistics& statistics)
        : precisionBits_(precisionBits),
          period_(phasePeriod(angles, precisionBits)),
          maximumAdvance_(numeric::multiply(
              period_, layoutRatio(maximumAdvanceTurns, precisionBits),
              precisionBits, RoundingMode::NearestEven)),
          maximumAdvanceAtLod_(numeric::multiply(
              period_, layoutRatio(maximumAdvanceTurnsAtLod, precisionBits),
              precisionBits, RoundingMode::NearestEven)),
          enableScreenSpaceLod_(enableScreenSpaceLod),
          lodStartTurnsPerMm_(lodStartTurnsPerMm),
          maximumResolvedTurnsPerMm_(maximumResolvedTurnsPerMm),
          unresolvedTurnsPerMm_(unresolvedTurnsPerMm),
          statistics_(statistics) {
        executors_.reserve(programs.size());
        for (const auto& program : programs)
            executors_.push_back(std::make_unique<BigFloatPlotExecutor>(
                program, precisionBits, angles));
    }

    [[nodiscard]] bool empty() const noexcept { return executors_.empty(); }

    [[nodiscard]] bool screenSpaceLodActive(
        const BigFloat& left,
        const BigFloat& right,
        const std::optional<double>& spanMm) {
        if (!enableScreenSpaceLod_ || !spanMm || !(*spanMm > 0.0)
            || !std::isfinite(*spanMm))
            return false;
        const BigFloat middle = midpoint(left, right, precisionBits_);
        if (middle == left || middle == right)
            return false;
        const auto& leftValues = valuesAt(left);
        const auto& middleValues = valuesAt(middle);
        const auto& rightValues = valuesAt(right);
        const BigFloat turns = layoutRatio(lodStartTurnsPerMm_ * *spanMm, precisionBits_);
        const BigFloat densityLimit = numeric::multiply(
            period_, turns, precisionBits_, RoundingMode::NearestEven);
        for (std::size_t i = 0; i < executors_.size(); ++i) {
            if (!leftValues[i] || !middleValues[i] || !rightValues[i])
                continue;
            const BigFloat leftAdvance = absolute(numeric::subtract(
                *middleValues[i], *leftValues[i],
                precisionBits_, RoundingMode::NearestEven));
            const BigFloat rightAdvance = absolute(numeric::subtract(
                *rightValues[i], *middleValues[i],
                precisionBits_, RoundingMode::NearestEven));
            const BigFloat travel = numeric::add(
                leftAdvance, rightAdvance, precisionBits_, RoundingMode::NearestEven);
            if (travel > densityLimit)
                return true;
        }
        return false;
    }

    [[nodiscard]] PhaseRefinementAssessment assess(
        const BigFloat& left,
        const BigFloat& middle,
        const BigFloat& right,
        const std::optional<double>& spanMm) {
        PhaseRefinementAssessment assessment;
        const auto& leftValues = valuesAt(left);
        const auto& middleValues = valuesAt(middle);
        const auto& rightValues = valuesAt(right);
        for (std::size_t i = 0; i < executors_.size(); ++i) {
            if (!leftValues[i] || !middleValues[i] || !rightValues[i])
                continue;
            const BigFloat leftAdvance = absolute(numeric::subtract(
                *middleValues[i], *leftValues[i],
                precisionBits_, RoundingMode::NearestEven));
            const BigFloat rightAdvance = absolute(numeric::subtract(
                *rightValues[i], *middleValues[i],
                precisionBits_, RoundingMode::NearestEven));
            const BigFloat travel = numeric::add(
                leftAdvance, rightAdvance, precisionBits_, RoundingMode::NearestEven);

            bool screenSpaceLod = false;
            bool densityTooLarge = false;
            bool unresolvedDensity = false;
            if (spanMm && *spanMm > 0.0 && std::isfinite(*spanMm)) {
                const auto densityLimit = [&](double turnsPerMm) {
                    const BigFloat turns = layoutRatio(
                        turnsPerMm * *spanMm, precisionBits_);
                    return numeric::multiply(
                        period_, turns, precisionBits_, RoundingMode::NearestEven);
                };
                screenSpaceLod = enableScreenSpaceLod_
                    && travel > densityLimit(lodStartTurnsPerMm_);
                densityTooLarge = travel > densityLimit(maximumResolvedTurnsPerMm_);
                unresolvedDensity = travel > densityLimit(unresolvedTurnsPerMm_);
            }

            const bool normalAdvanceTooLarge = leftAdvance > maximumAdvance_
                || rightAdvance > maximumAdvance_;
            // 通常samplingはmidpointをvertexとして保持するためhalf-spanを1/8 turnへ制限する。
            // screen-space LOD時はmidpointをchord probeとしてだけ使い，視覚誤差が小さければ捨てる。
            // その場合は最終endpoint間のtravel自体を1/4 turn以下へ制限する。
            const bool advanceTooLarge = screenSpaceLod
                ? travel > maximumAdvanceAtLod_
                : normalAdvanceTooLarge;
            if (screenSpaceLod)
                assessment.discardMiddleWhenResolved = true;

            if (advanceTooLarge || densityTooLarge)
                assessment.needsRefinement = true;
            if (unresolvedDensity)
                assessment.unresolvedAtTerminalResolution = true;
            if (assessment.needsRefinement && assessment.unresolvedAtTerminalResolution)
                break;
        }
        if (assessment.needsRefinement)
            ++statistics_.phaseRefinementTriggers;
        return assessment;
    }

private:
    using PhaseValues = std::vector<std::optional<BigFloat>>;

    [[nodiscard]] const PhaseValues& valuesAt(const BigFloat& parameter) {
        if (const auto found = cache_.find(parameter); found != cache_.end())
            return found->second;

        PhaseValues values;
        values.reserve(executors_.size());
        for (auto& executor : executors_) {
            ++statistics_.phaseEvaluations;
            const auto result = executor->evaluate(parameter);
            if (result.finite())
                values.emplace_back(result.value);
            else
                values.emplace_back(std::nullopt);
        }
        return cache_.emplace(parameter, std::move(values)).first->second;
    }

    std::size_t precisionBits_ = 0;
    BigFloat period_;
    BigFloat maximumAdvance_;
    BigFloat maximumAdvanceAtLod_;
    bool enableScreenSpaceLod_ = false;
    double lodStartTurnsPerMm_ = 0.0;
    double maximumResolvedTurnsPerMm_ = 0.0;
    double unresolvedTurnsPerMm_ = 0.0;
    AdaptiveSamplingStatistics& statistics_;
    std::vector<std::unique_ptr<BigFloatPlotExecutor>> executors_;
    std::map<BigFloat, PhaseValues> cache_;
};

void appendUnresolvedSpan(
    std::vector<AdaptiveUnresolvedSpan>& spans,
    std::size_t segmentIndex,
    const BigFloat& left,
    const BigFloat& right,
    AdaptiveSamplingStatistics& statistics) {
    AdaptiveUnresolvedSpan span;
    span.segmentIndex = segmentIndex;
    span.lowerParameter = left < right ? left : right;
    span.upperParameter = left < right ? right : left;
    span.reason = AdaptiveUnresolvedReason::OscillationResolutionLimit;

    if (!spans.empty()) {
        auto& last = spans.back();
        if (last.segmentIndex == span.segmentIndex
            && !(span.lowerParameter > last.upperParameter)) {
            if (span.upperParameter > last.upperParameter)
                last.upperParameter = span.upperParameter;
            return;
        }
    }
    spans.push_back(std::move(span));
    ++statistics.unresolvedOscillationSpans;
}

void extendUnresolvedToOpenBoundaries(
    std::vector<AdaptiveUnresolvedSpan>& spans,
    std::size_t segmentIndex,
    const SampledCurveSegment& source,
    const std::vector<CurveSample2D>& seeds) {
    if (seeds.empty())
        return;
    for (auto& span : spans) {
        if (span.segmentIndex != segmentIndex)
            continue;
        if (source.sourceInterval.lowerInclusion == PlotEndpointInclusion::Open
            && source.lowerBoundaryParameter
            && span.lowerParameter == seeds.front().parameter)
            span.lowerParameter = *source.lowerBoundaryParameter;
        if (source.sourceInterval.upperInclusion == PlotEndpointInclusion::Open
            && source.upperBoundaryParameter
            && span.upperParameter == seeds.back().parameter)
            span.upperParameter = *source.upperBoundaryParameter;
    }
}

// adaptive chord coreはparameterとgeometry x/yを分離して扱う。
// 現行Plotは t -> (t, f(t)) を供給し，将来のParametricPlotは
// t -> (x(t), y(t)) evaluatorを供給すれば同じrefinementを使える。
class Curve2DEvaluator {
public:
    virtual ~Curve2DEvaluator() = default;

    [[nodiscard]] virtual CurveSample2D evaluate(
        BigFloat parameter, PlotPointTag tags) = 0;

    // 再帰停止用のparameter spanをlayout mmで返す。通常Plotはx方向距離を
    // そのまま使い，ParametricPlotでは2D chord等の別metricを選べる。
    [[nodiscard]] virtual std::optional<double> refinementSpanMm(
        const CurveSample2D& left,
        const CurveSample2D& right,
        const PlotViewTransform& transform) const = 0;
};

class PlotGraphEvaluator final : public Curve2DEvaluator {
public:
    PlotGraphEvaluator(
        BigFloatPlotExecutor& executor,
        AdaptiveSamplingStatistics& statistics)
        : executor_(executor), statistics_(statistics) {}

    [[nodiscard]] CurveSample2D evaluate(
        BigFloat parameter, PlotPointTag tags) override {
        ++statistics_.evaluations;
        const BigFloat x = parameter;
        auto result = executor_.evaluate(parameter);
        return CurveSample2D{
            std::move(parameter), x, std::move(result.value), result.status, tags};
    }

    [[nodiscard]] std::optional<double> refinementSpanMm(
        const CurveSample2D& left,
        const CurveSample2D& right,
        const PlotViewTransform& transform) const override {
        const auto leftMm = transform.mapX(left.x);
        const auto rightMm = transform.mapX(right.x);
        if (!leftMm || !rightMm)
            return std::nullopt;
        return std::abs(*rightMm - *leftMm);
    }

private:
    BigFloatPlotExecutor& executor_;
    AdaptiveSamplingStatistics& statistics_;
};

class ParametricCurveEvaluator final : public Curve2DEvaluator {
public:
    ParametricCurveEvaluator(
        BigFloatPlotExecutor& xExecutor,
        BigFloatPlotExecutor& yExecutor,
        AdaptiveSamplingStatistics& statistics,
        BigFloatPlotExecutor* sharedExecutor = nullptr)
        : xExecutor_(xExecutor), yExecutor_(yExecutor),
          statistics_(statistics), sharedExecutor_(sharedExecutor) {}

    [[nodiscard]] CurveSample2D evaluate(
        BigFloat parameter, PlotPointTag tags) override {
        statistics_.evaluations += 2;
        if (sharedExecutor_) {
            auto values = sharedExecutor_->evaluatePair(parameter);
            const PlotNumericStatus status = !values.x.finite()
                ? values.x.status : values.y.status;
            return CurveSample2D{
                std::move(parameter), std::move(values.x.value),
                std::move(values.y.value), status, tags};
        }
        auto x = xExecutor_.evaluate(parameter);
        auto y = yExecutor_.evaluate(parameter);
        const PlotNumericStatus status = !x.finite() ? x.status : y.status;
        return CurveSample2D{
            std::move(parameter), std::move(x.value), std::move(y.value), status, tags};
    }

    [[nodiscard]] std::optional<double> refinementSpanMm(
        const CurveSample2D&,
        const CurveSample2D&,
        const PlotViewTransform&) const override {
        // Parametric curveではendpoint chordが0でも途中でloopし得る。
        // midpointを見る前の距離だけで打ち切らず，chord error判定を必ず一度通す。
        return std::nullopt;
    }

private:
    BigFloatPlotExecutor& xExecutor_;
    BigFloatPlotExecutor& yExecutor_;
    AdaptiveSamplingStatistics& statistics_;
    BigFloatPlotExecutor* sharedExecutor_ = nullptr;
};

[[nodiscard]] double pointSegmentDistance(
    const PlotViewPointMm& point,
    const PlotViewPointMm& a,
    const PlotViewPointMm& b) {
    const double dx = b.xMm - a.xMm;
    const double dy = b.yMm - a.yMm;
    const double length2 = dx * dx + dy * dy;
    if (length2 == 0.0)
        return std::hypot(point.xMm - a.xMm, point.yMm - a.yMm);
    const double t = std::clamp(
        ((point.xMm - a.xMm) * dx + (point.yMm - a.yMm) * dy) / length2, 0.0, 1.0);
    const double px = a.xMm + t * dx;
    const double py = a.yMm + t * dy;
    return std::hypot(point.xMm - px, point.yMm - py);
}

[[nodiscard]] std::optional<double> graphSpanMm(
    const CurveSample2D& left,
    const CurveSample2D& right,
    const PlotViewTransform& transform) {
    const auto leftMm = transform.mapX(left.x);
    const auto rightMm = transform.mapX(right.x);
    if (!leftMm || !rightMm)
        return std::nullopt;
    return std::abs(*rightMm - *leftMm);
}

struct RefineContext final {
    Curve2DEvaluator& evaluator;
    const PlotViewTransform& transform;
    const AdaptiveSamplingOptions& options;
    AdaptiveSamplingStatistics& statistics;
    std::size_t precisionBits = 0;
    std::size_t totalSamples = 0;
    std::size_t segmentIndex = 0;
    PhaseRefinementEvaluator* phaseRefinement = nullptr;
    std::vector<AdaptiveUnresolvedSpan>* unresolvedSpans = nullptr;
    bool resourceLimit = false;
    bool cancelled = false;
    const evaluation::EvaluationCancellationToken* cancellation = nullptr;
    bool directFresnel = false;
};

[[nodiscard]] bool needsForcedRefinement(
    const CurveSample2D& left,
    const CurveSample2D& right,
    const std::optional<double>& spanMm,
    const RefineContext& context) {
    if (!spanMm)
        return false;
    for (const auto& span : context.options.forcedRefinementSpans) {
        if (span.segmentIndex != context.segmentIndex || !(span.maximumSpanMm > 0.0))
            continue;
        if (right.parameter < span.lowerParameter || span.upperParameter < left.parameter)
            continue;
        if (*spanMm > span.maximumSpanMm)
            return true;
    }
    return false;
}

void insertOpenBoundaryApproachSample(
    std::vector<PlotSample>& samples,
    bool lowerEndpoint,
    bool seekVisibleExit,
    const std::optional<BigFloat>& boundaryX,
    PlotGraphEvaluator& evaluator,
    const PlotViewTransform& transform,
    const AdaptiveSamplingOptions& options,
    AdaptiveSamplingStatistics& statistics,
    std::size_t& totalSamples,
    bool& resourceLimit) {
    if (!boundaryX || samples.empty() || !(options.openBoundaryApproachMm > 0.0))
        return;

    const PlotSample& nearest = lowerEndpoint ? samples.front() : samples.back();
    const auto boundaryMm = transform.mapX(*boundaryX);
    const auto nearestMm = transform.mapX(nearest.x);
    if (!boundaryMm || !nearestMm)
        return;
    const double distanceMm = std::abs(*nearestMm - *boundaryMm);
    if (!(distanceMm > 0.0)
        || (!(distanceMm > options.openBoundaryApproachMm) && !seekVisibleExit))
        return;
    if (totalSamples >= options.maxTotalSamples) {
        resourceLimit = true;
        return;
    }

    const double ratio = std::min(0.25, options.openBoundaryApproachMm / distanceMm);
    if (!(ratio > 0.0 && ratio < 1.0))
        return;
    const BigFloat ratioValue = layoutRatio(ratio, transform.precisionBits());
    const BigFloat delta = numeric::subtract(
        nearest.parameter, *boundaryX, transform.precisionBits(), RoundingMode::NearestEven);
    const BigFloat offset = numeric::multiply(
        delta, ratioValue, transform.precisionBits(), RoundingMode::NearestEven);
    BigFloat x = numeric::add(
        *boundaryX, offset, transform.precisionBits(), RoundingMode::NearestEven);

    if (lowerEndpoint) {
        if (!(*boundaryX < x && x < nearest.parameter))
            return;
    }
    else if (!(nearest.parameter < x && x < *boundaryX))
        return;

    const BigFloat four = BigFloat::fromBigInt(
        BigInt{4}, transform.precisionBits(), RoundingMode::NearestEven);
    for (std::size_t iteration = 0; iteration < 64; ++iteration) {
        if (totalSamples >= options.maxTotalSamples) {
            resourceLimit = true;
            return;
        }
        CurveSample2D sample = evaluator.evaluate(x, PlotPointTag::Adaptive);
        if (!sample.finite())
            return;
        const bool outside = sample.y < transform.yMinimum() || sample.y > transform.yMaximum();
        if (lowerEndpoint)
            samples.insert(samples.begin(), std::move(sample));
        else
            samples.push_back(std::move(sample));
        ++totalSamples;
        ++statistics.insertedSamples;
        if (!seekVisibleExit || outside)
            return;

        // log[x]等では一定のx距離だけ近づいても表示上下端へ届かない。
        // 発散を証明済みの境界だけ，表示外へ出るまで内側の距離を縮める。
        const BigFloat distance = numeric::subtract(
            x, *boundaryX, transform.precisionBits(), RoundingMode::NearestEven);
        BigFloat next = numeric::add(*boundaryX, numeric::divide(
            distance, four, transform.precisionBits(), RoundingMode::NearestEven),
            transform.precisionBits(), RoundingMode::NearestEven);
        if (next == x || next == *boundaryX)
            return;
        x = std::move(next);
    }
}

void refinePair(
    const CurveSample2D& left,
    const CurveSample2D& right,
    std::size_t depth,
    RefineContext& context,
    std::vector<CurveSample2D>& output) {
    if (context.resourceLimit || context.cancelled)
        return;
    if (context.cancellation && context.cancellation->cancellationRequested()) {
        context.cancelled = true;
        return;
    }
    if (context.totalSamples >= context.options.maxTotalSamples) {
        context.resourceLimit = true;
        return;
    }

    std::optional<PlotViewPointMm> leftView;
    std::optional<PlotViewPointMm> rightView;
    if (left.finite())
        leftView = context.transform.map(left.x, left.y);
    if (right.finite())
        rightView = context.transform.map(right.x, right.y);
    const auto refinementSpan = context.evaluator.refinementSpanMm(
        left, right, context.transform);

    BigFloat parameter = midpoint(left.parameter, right.parameter, context.precisionBits);
    if (parameter == left.parameter || parameter == right.parameter)
        return;
    CurveSample2D middle = context.evaluator.evaluate(
        std::move(parameter), PlotPointTag::Adaptive);

    PhaseRefinementAssessment phaseAssessment;
    if (context.phaseRefinement) {
        phaseAssessment = context.phaseRefinement->assess(
            left.parameter, middle.parameter, right.parameter, refinementSpan);
    }

    const bool terminalByPhysicalSpan = refinementSpan
        && *refinementSpan <= context.options.minimumSpanMm;
    const bool terminalByRecursion = depth >= context.options.maxRecursion;
    if ((terminalByPhysicalSpan || terminalByRecursion)
        && phaseAssessment.unresolvedAtTerminalResolution
        && context.unresolvedSpans) {
        // 解像限界は意味情報として記録するが，描画sample自体は破棄しない。
        // 高周波領域を空白にすると振動そのものが見えなくなるため，
        // 旧来どおりterminalまで得られたpolylineを保持し，frontend/backendは
        // unresolvedIntervalsを必要に応じて注記・可視化できる。
        appendUnresolvedSpan(
            *context.unresolvedSpans, context.segmentIndex,
            left.parameter, right.parameter, context.statistics);
        if (terminalByRecursion)
            ++context.statistics.recursionLimitHits;
        return;
    }
    if (terminalByPhysicalSpan)
        return;
    if (terminalByRecursion) {
        ++context.statistics.recursionLimitHits;
        return;
    }

    bool needsRefinement = !middle.finite() || !left.finite() || !right.finite()
        || phaseAssessment.needsRefinement
        || needsForcedRefinement(left, right, refinementSpan, context);
    if (!needsRefinement && context.directFresnel) {
        // phi(x)/(2Pi)=x^2/4を使い，大きい|x|でFresnelの振幅が小さくなっても，
        // 隣接する頂点を1/8周以内に保つ。
        const auto square = [](const BigFloat& value) {
            const auto exact = value.toRational();
            return exact * exact;
        };
        const auto leftSquare = square(left.parameter);
        const auto rightSquare = square(right.parameter);
        const auto phaseSpread = left.parameter.isNegative() != right.parameter.isNegative()
            ? std::max(leftSquare, rightSquare)
            : (leftSquare > rightSquare ? leftSquare - rightSquare : rightSquare - leftSquare);
        needsRefinement = phaseSpread > numeric::Rational{BigInt{1}, BigInt{2}};
    }
    if (!needsRefinement && leftView && rightView) {
        const auto middleView = context.transform.map(middle.x, middle.y);
        needsRefinement = middleView
            && pointSegmentDistance(*middleView, *leftView, *rightView)
                > context.options.chordToleranceMm;
    }

    if (!needsRefinement && phaseAssessment.discardMiddleWhenResolved) {
        ++context.statistics.phaseLodRelaxations;
        return;
    }
    if (!needsRefinement && context.directFresnel && leftView && rightView) {
        // 位相の上界で振動は既に保護されている。線の許容誤差より偏差が十分小さい中点は，
        // 頂点にする必要がない。
        const auto middleView = context.transform.map(middle.x, middle.y);
        if (middleView && pointSegmentDistance(*middleView, *leftView, *rightView)
            <= context.options.chordToleranceMm * 0.15)
            return;
    }

    // 通常はchord probeの中点もvertexとして保持し，coarse meshを過度に疎にしない。
    // screen-space phase LODでは上で視覚誤差を確認済みの中点だけを捨てる。
    ++context.totalSamples;
    ++context.statistics.insertedSamples;
    if (!needsRefinement) {
        output.push_back(std::move(middle));
        return;
    }

    refinePair(left, middle, depth + 1, context, output);
    output.push_back(middle);
    refinePair(output.back(), right, depth + 1, context, output);
}

[[nodiscard]] int signOf(const BigFloat& value) noexcept {
    if (value.isZero())
        return 0;
    return value.isNegative() ? -1 : 1;
}

[[nodiscard]] const BigFloat& coordinateValue(
    const CurveSample2D& sample,
    CurveCoordinate2D coordinate) noexcept {
    return coordinate == CurveCoordinate2D::X ? sample.x : sample.y;
}

void setCoordinateZero(
    CurveSample2D& sample,
    CurveCoordinate2D coordinate,
    std::size_t precisionBits) {
    BigFloat zero = BigFloat::fromBigInt(
        BigInt{0}, precisionBits, RoundingMode::NearestEven);
    if (coordinate == CurveCoordinate2D::X)
        sample.x = std::move(zero);
    else
        sample.y = std::move(zero);
}

[[nodiscard]] PlotPointTag axisTagForCoordinate(CurveCoordinate2D coordinate) noexcept {
    return coordinate == CurveCoordinate2D::X
        ? PlotPointTag::YAxisIntercept
        : PlotPointTag::XAxisIntercept;
}

void insertParametricAxisRoots(
    std::vector<CurveSample2D>& samples,
    ParametricCurveEvaluator& evaluator,
    CurveCoordinate2D coordinate,
    std::size_t precisionBits,
    const AdaptiveSamplingOptions& options,
    AdaptiveSamplingStatistics& statistics,
    std::size_t& totalSamples,
    bool& resourceLimit) {
    if (samples.empty())
        return;

    const PlotPointTag tag = axisTagForCoordinate(coordinate);
    for (std::size_t i = 0; i < samples.size(); ++i) {
        if (!samples[i].finite() || !coordinateValue(samples[i], coordinate).isZero())
            continue;
        const bool leftZero = i > 0 && samples[i - 1].finite()
            && coordinateValue(samples[i - 1], coordinate).isZero();
        const bool rightZero = i + 1 < samples.size() && samples[i + 1].finite()
            && coordinateValue(samples[i + 1], coordinate).isZero();
        // 軸上に連続して乗る区間は離散intersectionではないのでanchor化しない。
        if (leftZero || rightZero)
            continue;
        if (!hasPlotPointTag(samples[i].tags, tag)) {
            samples[i].tags |= tag;
            if (coordinate == CurveCoordinate2D::X)
                ++statistics.yAxisIntercepts;
            else
                ++statistics.xAxisIntercepts;
        }
    }

    std::size_t i = 1;
    while (i < samples.size()) {
        if (!samples[i - 1].finite() || !samples[i].finite()) {
            ++i;
            continue;
        }
        const int leftSign = signOf(coordinateValue(samples[i - 1], coordinate));
        const int rightSign = signOf(coordinateValue(samples[i], coordinate));
        if (leftSign == 0 || rightSign == 0 || leftSign == rightSign) {
            ++i;
            continue;
        }
        if (totalSamples >= options.maxTotalSamples) {
            resourceLimit = true;
            return;
        }

        CurveSample2D left = samples[i - 1];
        CurveSample2D right = samples[i];
        CurveSample2D best = left;
        for (std::size_t iter = 0; iter < options.rootRefinementIterations; ++iter) {
            BigFloat parameter = midpoint(left.parameter, right.parameter, precisionBits);
            if (parameter == left.parameter || parameter == right.parameter)
                break;
            auto middle = evaluator.evaluate(std::move(parameter), PlotPointTag::Adaptive);
            if (!middle.finite())
                break;
            best = middle;
            const int middleSign = signOf(coordinateValue(middle, coordinate));
            if (middleSign == 0)
                break;
            if (middleSign == signOf(coordinateValue(left, coordinate)))
                left = std::move(middle);
            else
                right = std::move(middle);
        }
        if (!best.finite()) {
            ++i;
            continue;
        }
        setCoordinateZero(best, coordinate, precisionBits);
        best.tags |= tag;
        samples.insert(samples.begin() + static_cast<std::ptrdiff_t>(i), std::move(best));
        ++totalSamples;
        ++statistics.insertedSamples;
        if (coordinate == CurveCoordinate2D::X)
            ++statistics.yAxisIntercepts;
        else
            ++statistics.xAxisIntercepts;
        i += 2;
    }
}

void refineParametricCoordinateExtrema(
    std::vector<CurveSample2D>& samples,
    ParametricCurveEvaluator& evaluator,
    CurveCoordinate2D coordinate,
    std::size_t precisionBits,
    const AdaptiveSamplingOptions& options,
    AdaptiveSamplingStatistics& statistics,
    std::size_t& totalSamples,
    bool& resourceLimit) {
    if (samples.size() < 3)
        return;

    struct Candidate final {
        std::size_t centerIndex = 0;
        bool maximum = false;
    };
    std::vector<Candidate> candidates;
    for (std::size_t i = 1; i + 1 < samples.size(); ++i) {
        const auto& a = samples[i - 1];
        const auto& b = samples[i];
        const auto& c = samples[i + 1];
        if (!a.finite() || !b.finite() || !c.finite())
            continue;
        const BigFloat leftDelta = numeric::subtract(
            coordinateValue(b, coordinate), coordinateValue(a, coordinate),
            precisionBits, RoundingMode::NearestEven);
        const BigFloat rightDelta = numeric::subtract(
            coordinateValue(c, coordinate), coordinateValue(b, coordinate),
            precisionBits, RoundingMode::NearestEven);
        if (leftDelta.isPositive() && rightDelta.isNegative())
            candidates.push_back(Candidate{i, true});
        else if (leftDelta.isNegative() && rightDelta.isPositive())
            candidates.push_back(Candidate{i, false});
    }

    std::vector<CurveSample2D> anchors;
    anchors.reserve(candidates.size());
    for (const Candidate candidate : candidates) {
        CurveSample2D left = samples[candidate.centerIndex - 1];
        CurveSample2D center = samples[candidate.centerIndex];
        CurveSample2D right = samples[candidate.centerIndex + 1];
        const PlotPointTag exactTag = coordinate == CurveCoordinate2D::X
            ? PlotPointTag::FresnelCStationary : PlotPointTag::FresnelSStationary;
        if (hasPlotPointTag(center.tags, exactTag)) {
            ++statistics.localExtrema;
            continue;
        }
        const auto better = [coordinate, maximum = candidate.maximum](
            const CurveSample2D& lhs, const CurveSample2D& rhs) {
            const auto& l = coordinateValue(lhs, coordinate);
            const auto& r = coordinateValue(rhs, coordinate);
            return maximum ? l > r : l < r;
        };

        for (std::size_t iter = 0; iter < options.extremumRefinementIterations; ++iter) {
            if (totalSamples + 2 > options.maxTotalSamples) {
                resourceLimit = true;
                return;
            }
            BigFloat tl = midpoint(left.parameter, center.parameter, precisionBits);
            BigFloat tr = midpoint(center.parameter, right.parameter, precisionBits);
            if (tl == left.parameter || tl == center.parameter
                || tr == center.parameter || tr == right.parameter)
                break;
            auto midLeft = evaluator.evaluate(std::move(tl), PlotPointTag::Adaptive);
            auto midRight = evaluator.evaluate(std::move(tr), PlotPointTag::Adaptive);
            totalSamples += 2;
            if (!midLeft.finite() || !midRight.finite())
                break;

            if (better(midLeft, center) && !better(midRight, midLeft)) {
                right = center;
                center = std::move(midLeft);
            }
            else if (better(midRight, center) && !better(midLeft, midRight)) {
                left = center;
                center = std::move(midRight);
            }
            else {
                left = std::move(midLeft);
                right = std::move(midRight);
            }
        }
        center.tags |= PlotPointTag::LocalExtremum;
        anchors.push_back(std::move(center));
        ++statistics.localExtrema;
    }

    for (auto& anchor : anchors) {
        bool merged = false;
        for (auto& sample : samples) {
            if (sample.parameter == anchor.parameter) {
                sample.tags |= PlotPointTag::LocalExtremum;
                merged = true;
                break;
            }
        }
        if (!merged) {
            if (totalSamples >= options.maxTotalSamples) {
                resourceLimit = true;
                return;
            }
            samples.push_back(std::move(anchor));
            ++totalSamples;
            ++statistics.insertedSamples;
        }
    }
    std::sort(samples.begin(), samples.end(), [](const CurveSample2D& lhs, const CurveSample2D& rhs) {
        return lhs.parameter < rhs.parameter;
    });
}

void markOrInsertYAxis(
    std::vector<CurveSample2D>& samples,
    PlotGraphEvaluator& evaluator,
    std::size_t precisionBits,
    AdaptiveSamplingStatistics& statistics,
    std::size_t maxTotalSamples,
    std::size_t& totalSamples,
    bool& resourceLimit) {
    if (samples.empty())
        return;
    const BigFloat zero = BigFloat::fromBigInt(BigInt{0}, precisionBits, RoundingMode::NearestEven);
    for (auto& sample : samples) {
        if (sample.x == zero) {
            sample.tags |= PlotPointTag::YAxisIntercept;
            ++statistics.yAxisIntercepts;
            return;
        }
    }
    for (std::size_t i = 1; i < samples.size(); ++i) {
        if (samples[i - 1].x < zero && zero < samples[i].x) {
            if (totalSamples >= maxTotalSamples) {
                resourceLimit = true;
                return;
            }
            auto sample = evaluator.evaluate(zero, PlotPointTag::YAxisIntercept);
            samples.insert(samples.begin() + static_cast<std::ptrdiff_t>(i), std::move(sample));
            ++totalSamples;
            ++statistics.insertedSamples;
            ++statistics.yAxisIntercepts;
            return;
        }
    }
}

void insertXAxisRoots(
    std::vector<CurveSample2D>& samples,
    PlotGraphEvaluator& evaluator,
    const PlotViewTransform& transform,
    PhaseRefinementEvaluator* phaseRefinement,
    std::size_t precisionBits,
    const AdaptiveSamplingOptions& options,
    AdaptiveSamplingStatistics& statistics,
    std::size_t& totalSamples,
    bool& resourceLimit) {
    for (auto& sample : samples) {
        if (sample.finite() && sample.y.isZero()) {
            if (!hasPlotPointTag(sample.tags, PlotPointTag::XAxisIntercept)) {
                sample.tags |= PlotPointTag::XAxisIntercept;
                ++statistics.xAxisIntercepts;
            }
        }
    }

    std::size_t i = 1;
    while (i < samples.size()) {
        if (!samples[i - 1].finite() || !samples[i].finite()
            || signOf(samples[i - 1].y) == 0 || signOf(samples[i].y) == 0
            || signOf(samples[i - 1].y) == signOf(samples[i].y)) {
            ++i;
            continue;
        }
        if (totalSamples >= options.maxTotalSamples) {
            resourceLimit = true;
            return;
        }

        CurveSample2D left = samples[i - 1];
        CurveSample2D right = samples[i];
        CurveSample2D best = left;
        for (std::size_t iter = 0; iter < options.rootRefinementIterations; ++iter) {
            // Plot anchorは最終canvas上でsub-pixelなら十分である。固定32回を常に回すと，
            // 大域表示の周期函数で数百個のrootが支配的な計算量になる。
            if (iter != 0) {
                const auto spanMm = graphSpanMm(left, right, transform);
                double toleranceMm = options.landmarkToleranceMm;
                if (phaseRefinement
                    && phaseRefinement->screenSpaceLodActive(
                        left.parameter, right.parameter, spanMm))
                    toleranceMm = std::max(
                        toleranceMm, options.phaseLodLandmarkToleranceMm);
                if (spanMm && *spanMm <= toleranceMm)
                    break;
            }
            BigFloat parameter = midpoint(left.parameter, right.parameter, precisionBits);
            if (parameter == left.parameter || parameter == right.parameter)
                break;
            auto middle = evaluator.evaluate(std::move(parameter), PlotPointTag::Adaptive);
            if (!middle.finite())
                break;
            best = middle;
            const int sm = signOf(middle.y);
            if (sm == 0)
                break;
            if (sm == signOf(left.y))
                left = std::move(middle);
            else
                right = std::move(middle);
        }
        if (!best.finite()) {
            ++i;
            continue;
        }
        // 符号bracketで採用したsemantic rootはPath上でも厳密にx軸へ載せる。
        best.y = BigFloat::fromBigInt(BigInt{0}, precisionBits, RoundingMode::NearestEven);
        best.tags |= PlotPointTag::XAxisIntercept;
        samples.insert(samples.begin() + static_cast<std::ptrdiff_t>(i), std::move(best));
        ++totalSamples;
        ++statistics.insertedSamples;
        ++statistics.xAxisIntercepts;
        i += 2;
    }
}

void refineLocalExtrema(
    std::vector<CurveSample2D>& samples,
    PlotGraphEvaluator& evaluator,
    const PlotViewTransform& transform,
    PhaseRefinementEvaluator* phaseRefinement,
    std::size_t precisionBits,
    const AdaptiveSamplingOptions& options,
    AdaptiveSamplingStatistics& statistics,
    std::size_t& totalSamples,
    bool& resourceLimit) {
    if (samples.size() < 3)
        return;

    struct Candidate final {
        std::size_t centerIndex = 0;
        bool maximum = false;
    };
    std::vector<Candidate> candidates;
    for (std::size_t i = 1; i + 1 < samples.size(); ++i) {
        const auto& a = samples[i - 1];
        const auto& b = samples[i];
        const auto& c = samples[i + 1];
        if (!a.finite() || !b.finite() || !c.finite())
            continue;
        const auto leftDelta = numeric::subtract(
            b.y, a.y, precisionBits, RoundingMode::NearestEven);
        const auto rightDelta = numeric::subtract(
            c.y, b.y, precisionBits, RoundingMode::NearestEven);
        if (leftDelta.isPositive() && rightDelta.isNegative())
            candidates.push_back(Candidate{i, true});
        else if (leftDelta.isNegative() && rightDelta.isPositive())
            candidates.push_back(Candidate{i, false});
    }

    std::vector<CurveSample2D> anchors;
    anchors.reserve(candidates.size());
    for (const Candidate candidate : candidates) {
        CurveSample2D left = samples[candidate.centerIndex - 1];
        CurveSample2D center = samples[candidate.centerIndex];
        CurveSample2D right = samples[candidate.centerIndex + 1];

        // 保証された位相の停留点から，極値のパラメータは既に定まる。丸めた縦座標の最大値を探すと，
        // 高価なFresnel評価を繰り返すうえ，真の停留点から離れる場合もある。
        if (hasPlotPointTag(center.tags, PlotPointTag::LocalExtremum)) {
            ++statistics.localExtrema;
            continue;
        }

        auto better = [maximum = candidate.maximum](
            const CurveSample2D& lhs, const CurveSample2D& rhs) {
            return maximum ? lhs.y > rhs.y : lhs.y < rhs.y;
        };

        for (std::size_t iter = 0; iter < options.extremumRefinementIterations; ++iter) {
            const auto spanMm = graphSpanMm(left, right, transform);
            double toleranceMm = options.landmarkToleranceMm;
            if (phaseRefinement
                && phaseRefinement->screenSpaceLodActive(
                    left.parameter, right.parameter, spanMm))
                toleranceMm = std::max(
                    toleranceMm, options.phaseLodLandmarkToleranceMm);
            if (spanMm && *spanMm <= toleranceMm)
                break;
            if (totalSamples + 2 > options.maxTotalSamples) {
                resourceLimit = true;
                return;
            }
            BigFloat tl = midpoint(left.parameter, center.parameter, precisionBits);
            BigFloat tr = midpoint(center.parameter, right.parameter, precisionBits);
            if (tl == left.parameter || tl == center.parameter
                || tr == center.parameter || tr == right.parameter)
                break;
            auto midLeft = evaluator.evaluate(
                std::move(tl), PlotPointTag::Adaptive);
            auto midRight = evaluator.evaluate(
                std::move(tr), PlotPointTag::Adaptive);
            totalSamples += 2;
            if (!midLeft.finite() || !midRight.finite())
                break;

            if (better(midLeft, center) && !better(midRight, midLeft)) {
                right = center;
                center = std::move(midLeft);
            }
            else if (better(midRight, center) && !better(midLeft, midRight)) {
                left = center;
                center = std::move(midRight);
            }
            else {
                left = std::move(midLeft);
                right = std::move(midRight);
            }
        }
        center.tags |= PlotPointTag::LocalExtremum;
        anchors.push_back(std::move(center));
        ++statistics.localExtrema;
    }

    if (anchors.empty())
        return;
    for (auto& anchor : anchors) {
        bool merged = false;
        for (auto& sample : samples) {
            if (sample.parameter == anchor.parameter) {
                sample.tags |= PlotPointTag::LocalExtremum;
                merged = true;
                break;
            }
        }
        if (!merged) {
            if (samples.size() >= options.maxTotalSamples) {
                resourceLimit = true;
                return;
            }
            samples.push_back(std::move(anchor));
            ++statistics.insertedSamples;
        }
    }
    std::sort(samples.begin(), samples.end(), [](const CurveSample2D& lhs, const CurveSample2D& rhs) {
        return lhs.parameter < rhs.parameter;
    });
}

[[nodiscard]] std::optional<bool> directFresnelPhase(const PlotProgram& program) {
    const auto result = program.resultRegister;
    const auto integral = std::find_if(program.instructions.begin(), program.instructions.end(),
        [result](const PlotInstruction& instruction) {
            return instruction.destination == result;
        });
    if (integral == program.instructions.end()
        || (integral->opcode != PlotOpcode::FresnelC
            && integral->opcode != PlotOpcode::FresnelS))
        return std::nullopt;
    const auto argument = std::find_if(program.instructions.begin(), program.instructions.end(),
        [registerIndex = integral->lhs](const PlotInstruction& instruction) {
            return instruction.destination == registerIndex;
        });
    if (argument == program.instructions.end() || argument->opcode != PlotOpcode::Variable)
        return std::nullopt;
    return integral->opcode == PlotOpcode::FresnelC;
}

template<typename Evaluator>
void insertFresnelStationarySamples(
    std::vector<CurveSample2D>& seeds,
    bool cosineIntegral,
    Evaluator& evaluator,
    std::size_t precisionBits,
    std::size_t maximumSamples,
    std::size_t& totalSamples,
    AdaptiveSamplingStatistics& statistics) {
    if (seeds.size() < 2)
        return;
    // C'(x)=cos(Pi*x^2/2)，S'(x)=sin(Pi*x^2/2)より，厳密な極値はそれぞれx^2=2k+1，x^2=2kにある。
    // 有限の上限は資源管理の方針であり，それ以降に停留点が存在しないという主張ではない。
    const auto maximumMagnitude = std::max(absolute(seeds.front().parameter),
        absolute(seeds.back().parameter));
    const auto squaredLimit = maximumMagnitude.toRational()
        * maximumMagnitude.toRational();
    if (squaredLimit > numeric::Rational{BigInt{8192}})
        return;
    const auto lower = seeds.front().parameter;
    const auto upper = seeds.back().parameter;
    const PlotPointTag exactTag = cosineIntegral
        ? PlotPointTag::FresnelCStationary : PlotPointTag::FresnelSStationary;
    for (std::size_t k = cosineIntegral ? 1 : 2; k <= 8192; k += 2) {
        const numeric::Rational square{BigInt::fromUnsigned(k)};
        if (square > squaredLimit)
            break;
        const auto enclosure = approximation::encloseSqrt(square, precisionBits + 16).interval;
        const BigFloat positive = midpoint(
            enclosure.lower(), enclosure.upper(), precisionBits);
        for (const BigFloat& stationary : { -positive, positive }) {
            if (stationary <= lower || stationary >= upper)
                continue;
            const auto found = std::lower_bound(seeds.begin(), seeds.end(), stationary,
                [](const CurveSample2D& sample, const BigFloat& x) {
                    return sample.parameter < x;
                });
            if (found != seeds.end() && found->parameter == stationary) {
                found->tags |= PlotPointTag::LocalExtremum | exactTag;
                continue;
            }
            if (totalSamples >= maximumSamples)
                return;
            auto sample = evaluator.evaluate(
                stationary, PlotPointTag::LocalExtremum | exactTag);
            if (!sample.finite())
                continue;
            seeds.insert(found, std::move(sample));
            ++totalSamples;
            ++statistics.insertedSamples;
        }
    }
}

void insertPolynomialBoundarySeeds(
    std::vector<CurveSample2D>& seeds,
    const SampledCurveSegment& source,
    PlotGraphEvaluator& evaluator,
    const PlotViewTransform& transform,
    const AdaptiveSamplingOptions& options,
    AdaptiveSamplingStatistics& statistics,
    std::size_t& totalSamples,
    bool& resourceLimit) {
    if (seeds.size() < 2
        || (source.geometryKind != PlotSegmentGeometryKind::QuadraticBezier
            && source.geometryKind != PlotSegmentGeometryKind::CubicBezier))
        return;
    const auto bits = transform.precisionBits();
    const auto add = [&](const BigFloat& a, const BigFloat& b) {
        return numeric::add(a, b, bits, RoundingMode::NearestEven);
    };
    const auto subtract = [&](const BigFloat& a, const BigFloat& b) {
        return numeric::subtract(a, b, bits, RoundingMode::NearestEven);
    };
    const auto multiply = [&](const BigFloat& a, const BigFloat& b) {
        return numeric::multiply(a, b, bits, RoundingMode::NearestEven);
    };
    const auto divide = [&](const BigFloat& a, const BigFloat& b) {
        return numeric::divide(a, b, bits, RoundingMode::NearestEven);
    };
    const BigFloat two = BigFloat::fromBigInt(BigInt{2}, bits);
    const BigFloat three = BigFloat::fromBigInt(BigInt{3}, bits);
    const BigFloat four = BigFloat::fromBigInt(BigInt{4}, bits);
    const BigFloat one = BigFloat::fromBigInt(BigInt{1}, bits);
    const CurveSample2D left = seeds.front();
    const CurveSample2D right = seeds.back();
    const auto outside = [&](const BigFloat& y) {
        return y < transform.yMinimum() || y > transform.yMaximum();
    };
    std::vector<BigFloat> fractions;
    // 両端が表示外でも，多項式の途中に見える弧があり得る。
    // Bézierの導函数から単調区間を分け，元の厳密な制御点は変更しない。
    if (source.geometryKind == PlotSegmentGeometryKind::QuadraticBezier
        && source.quadraticControlPoint) {
        const auto& control = source.quadraticControlPoint->y;
        if (!outside(left.y) && !outside(control) && !outside(right.y))
            return;
        const BigFloat a = add(subtract(left.y, multiply(two, control)), right.y);
        if (!a.isZero())
            fractions.push_back(divide(subtract(left.y, control), a));
    }
    else if (source.geometryKind == PlotSegmentGeometryKind::CubicBezier
        && source.bezierControlPoints) {
        const auto& c1 = source.bezierControlPoints->control1.y;
        const auto& c2 = source.bezierControlPoints->control2.y;
        if (!outside(left.y) && !outside(c1) && !outside(c2) && !outside(right.y))
            return;
        const BigFloat a = add(subtract(right.y, left.y), multiply(three, subtract(c1, c2)));
        const BigFloat b = multiply(two, add(subtract(left.y, multiply(two, c1)), c2));
        const BigFloat c = subtract(c1, left.y);
        if (a.isZero()) {
            if (!b.isZero())
                fractions.push_back(divide(-c, b));
        }
        else {
            const BigFloat discriminant = subtract(multiply(b, b), multiply(four, multiply(a, c)));
            if (!discriminant.isNegative()) {
                const auto enclosure = approximation::encloseSqrt(discriminant.toRational(), bits + 16).interval;
                const BigFloat root = midpoint(enclosure.lower(), enclosure.upper(), bits);
                fractions.push_back(divide(subtract(-b, root), multiply(two, a)));
                fractions.push_back(divide(add(-b, root), multiply(two, a)));
            }
        }
    }
    for (const BigFloat& fraction : fractions) {
        if (fraction.isNegative() || fraction.isZero() || fraction >= one)
            continue;
        const BigFloat parameter = add(left.parameter, multiply(
            subtract(right.parameter, left.parameter), fraction));
        if (parameter <= left.parameter || parameter >= right.parameter)
            continue;
        const auto found = std::lower_bound(seeds.begin(), seeds.end(), parameter,
            [](const auto& sample, const BigFloat& value) { return sample.parameter < value; });
        if (found != seeds.end() && found->parameter == parameter)
            continue;
        if (totalSamples >= options.maxTotalSamples) {
            resourceLimit = true;
            return;
        }
        auto sample = evaluator.evaluate(parameter, PlotPointTag::Adaptive);
        if (!sample.finite())
            continue;
        seeds.insert(found, std::move(sample));
        ++totalSamples;
        ++statistics.insertedSamples;
    }
}

[[nodiscard]] std::optional<CurveSample2D> viewportBoundaryRoot(
    CurveSample2D left,
    CurveSample2D right,
    const BigFloat& level,
    PlotGraphEvaluator& evaluator,
    const PlotViewTransform& transform) {
    const auto levelMm = transform.mapY(level);
    if (!levelMm)
        return std::nullopt;
    const auto bits = transform.precisionBits();
    const BigFloat quarter = layoutRatio(0.25, bits);
    const BigFloat threeQuarters = layoutRatio(0.75, bits);
    std::optional<CurveSample2D> best;
    double bestErrorMm = 1.0;
    for (std::size_t iteration = 0; iteration < 64; ++iteration) {
        BigFloat parameter = midpoint(left.parameter, right.parameter, bits);
        if (iteration % 2 == 0) {
            BigFloat ratio = numeric::divide(numeric::subtract(
                level, left.y, bits, RoundingMode::NearestEven), numeric::subtract(
                right.y, left.y, bits, RoundingMode::NearestEven), bits, RoundingMode::NearestEven);
            ratio = std::clamp(ratio, quarter, threeQuarters);
            parameter = numeric::add(left.parameter, numeric::multiply(
                numeric::subtract(right.parameter, left.parameter, bits, RoundingMode::NearestEven),
                ratio, bits, RoundingMode::NearestEven), bits, RoundingMode::NearestEven);
        }
        if (parameter == left.parameter || parameter == right.parameter)
            break;
        CurveSample2D sample = evaluator.evaluate(parameter, PlotPointTag::ViewportBoundary);
        // 未定義点を根と取り違えない。境界の向こう側への補間も行わない。
        if (!sample.finite())
            return std::nullopt;
        if (const auto yMm = transform.mapY(sample.y)) {
            const double errorMm = std::abs(*yMm - *levelMm);
            if (errorMm < bestErrorMm) {
                bestErrorMm = errorMm;
                best = sample;
            }
            if (errorMm <= 1.0e-7) {
                // 函数を再評価した残差が描画精度内に入った交点だけを，表示端へ揃える。
                sample.y = level;
                return sample;
            }
        }
        if ((left.y < level) == (sample.y < level))
            left = std::move(sample);
        else
            right = std::move(sample);
    }
    if (best && bestErrorMm <= 1.0e-5) {
        best->y = level;
        return best;
    }
    return std::nullopt;
}

void insertViewportBoundaryIntersections(
    std::vector<CurveSample2D>& samples,
    PlotGraphEvaluator& evaluator,
    const PlotViewTransform& transform,
    std::size_t segmentIndex,
    const std::vector<AdaptiveUnresolvedSpan>& unresolved,
    const AdaptiveSamplingOptions& options,
    AdaptiveSamplingStatistics& statistics,
    std::size_t& totalSamples,
    bool& resourceLimit) {
    if (samples.size() < 2)
        return;
    const std::array<BigFloat, 2> levels{transform.yMinimum(), transform.yMaximum()};
    for (auto& sample : samples) {
        if (sample.finite() && (sample.y == levels[0] || sample.y == levels[1])) {
            if (!hasPlotPointTag(sample.tags, PlotPointTag::ViewportBoundary))
                ++statistics.viewportBoundaryIntersections;
            sample.tags |= PlotPointTag::ViewportBoundary;
        }
    }
    std::vector<CurveSample2D> result;
    result.reserve(samples.size());
    for (std::size_t i = 1; i < samples.size(); ++i) {
        const auto& left = samples[i - 1];
        const auto& right = samples[i];
        result.push_back(left);
        if (!left.finite() || !right.finite())
            continue;
        // 解像できない無限振動では交点の網羅を主張せず，既存の標本と解像限界を保つ。
        if (std::any_of(unresolved.begin(), unresolved.end(), [&](const auto& span) {
                return span.segmentIndex == segmentIndex
                    && left.parameter < span.upperParameter && span.lowerParameter < right.parameter;
            }))
            continue;
        std::vector<CurveSample2D> roots;
        for (const BigFloat& level : levels) {
            if (left.y == level || right.y == level || (left.y < level) == (right.y < level))
                continue;
            if (auto root = viewportBoundaryRoot(left, right, level, evaluator, transform))
                roots.push_back(std::move(*root));
        }
        std::sort(roots.begin(), roots.end(), [](const auto& a, const auto& b) {
            return a.parameter < b.parameter;
        });
        for (auto& root : roots) {
            if (totalSamples >= options.maxTotalSamples) {
                resourceLimit = true;
                return;
            }
            result.push_back(std::move(root));
            ++totalSamples;
            ++statistics.insertedSamples;
            ++statistics.viewportBoundaryIntersections;
        }
    }
    result.push_back(samples.back());
    samples = std::move(result);
}

} // namespace

AdaptiveSamplingResult refinePlotSamples(
    const PlotProgram& program,
    const SampledCurve& coarse,
    const PlotViewTransform& transform,
    mathematics::AngleSemantics angles,
    const AdaptiveSamplingOptions& options,
    std::span<const PlotProgram> phasePrograms) {
    if (coarse.precisionBits < 8 || options.maxRecursion == 0
        || options.maxTotalSamples == 0 || !(options.chordToleranceMm > 0.0)
        || !(options.minimumSpanMm > 0.0)
        || !(options.openBoundaryApproachMm > 0.0)
        || !(options.landmarkToleranceMm > 0.0)
        || !(options.phaseLodLandmarkToleranceMm >= options.landmarkToleranceMm)
        || (!phasePrograms.empty()
            && (!(options.maximumPhaseAdvanceTurns > 0.0)
                || (options.enableScreenSpacePhaseLod
                    && (!(options.phaseLodStartTurnsPerMm > 0.0)
                        || !(options.maximumPhaseAdvanceTurnsAtLod
                            >= options.maximumPhaseAdvanceTurns)))
                || !(options.maximumResolvedPhaseTurnsPerMm > 0.0)
                || !(options.unresolvedPhaseTurnsPerMm
                    > options.maximumResolvedPhaseTurnsPerMm))))
        return {};

    BigFloatPlotExecutor executor{program, coarse.precisionBits, angles};
    AdaptiveSamplingStatistics statistics;
    PlotGraphEvaluator evaluator{executor, statistics};
    const auto fresnelPhase = directFresnelPhase(program);
    std::optional<PhaseRefinementEvaluator> phaseRefinement;
    try {
        if (!phasePrograms.empty())
            phaseRefinement.emplace(
                phasePrograms, coarse.precisionBits, angles,
                options.maximumPhaseAdvanceTurns,
                options.enableScreenSpacePhaseLod,
                options.phaseLodStartTurnsPerMm,
                options.maximumPhaseAdvanceTurnsAtLod,
                options.maximumResolvedPhaseTurnsPerMm,
                options.unresolvedPhaseTurnsPerMm,
                statistics);
    }
    catch (...) {
        return AdaptiveSamplingResult{
            AdaptiveSamplingStatus::ProgramInitializationFailed, std::nullopt, statistics, {}};
    }
    SampledCurve refined;
    refined.precisionBits = coarse.precisionBits;
    refined.segments.reserve(coarse.segments.size());
    std::vector<AdaptiveUnresolvedSpan> unresolvedSpans;

    std::size_t totalSamples = 0;
    for (const auto& segment : coarse.segments)
        totalSamples += segment.samples.size();
    if (totalSamples > options.maxTotalSamples)
        return AdaptiveSamplingResult{AdaptiveSamplingStatus::ResourceLimit, std::nullopt, statistics, {}};

    bool resourceLimit = false;
    for (std::size_t segmentIndex = 0; segmentIndex < coarse.segments.size(); ++segmentIndex) {
        const auto& source = coarse.segments[segmentIndex];
        SampledCurveSegment target = source;
        target.samples.clear();
        if (source.samples.empty()) {
            refined.segments.push_back(std::move(target));
            continue;
        }

        std::vector<CurveSample2D> seeds = source.samples;
        insertPolynomialBoundarySeeds(
            seeds, source, evaluator, transform, options, statistics, totalSamples, resourceLimit);
        if (fresnelPhase && source.geometryKind == PlotSegmentGeometryKind::Polyline)
            insertFresnelStationarySamples(
                seeds, *fresnelPhase, evaluator, coarse.precisionBits,
                options.maxTotalSamples, totalSamples, statistics);
        if (source.geometryKind == PlotSegmentGeometryKind::Polyline) {
            // 通常は証明済みasymptote/有限極限だけopen boundaryへ近づく。
            // ただしsin/cosの位相を追跡している場合は，sin[1/x]等でcoarse sampleが
            // boundary手前に止まるとphase refinement自体が始められないため，
            // 物理解像度の内側へprobeを一つ置いてそこまでを位相基準で細分化する。
            const bool phaseBoundaryProbe = phaseRefinement && !phaseRefinement->empty();
            if (source.sourceInterval.lowerInclusion == PlotEndpointInclusion::Open
                && (source.approachLowerBoundary || phaseBoundaryProbe))
                insertOpenBoundaryApproachSample(
                    seeds, true, source.lowerBoundaryDiverges,
                    source.lowerBoundaryParameter, evaluator, transform, options,
                    statistics, totalSamples, resourceLimit);
            if (!resourceLimit
                && source.sourceInterval.upperInclusion == PlotEndpointInclusion::Open
                && (source.approachUpperBoundary || phaseBoundaryProbe))
                insertOpenBoundaryApproachSample(
                    seeds, false, source.upperBoundaryDiverges,
                    source.upperBoundaryParameter, evaluator, transform, options,
                    statistics, totalSamples, resourceLimit);
        }
        if (resourceLimit) {
            refined.segments.push_back(std::move(target));
            break;
        }

        target.samples.reserve(seeds.size() * 2);
        for (std::size_t i = 0; i + 1 < seeds.size(); ++i) {
            target.samples.push_back(seeds[i]);
            if (source.geometryKind == PlotSegmentGeometryKind::StraightLine
                || source.geometryKind == PlotSegmentGeometryKind::QuadraticBezier
                || source.geometryKind == PlotSegmentGeometryKind::CubicBezier
                || source.geometryKind == PlotSegmentGeometryKind::Ellipse
                || source.geometryKind == PlotSegmentGeometryKind::EllipticArc
                || source.geometryKind == PlotSegmentGeometryKind::PiecewiseConstant)
                continue;
            RefineContext context{
                evaluator, transform, options, statistics,
                coarse.precisionBits, totalSamples, segmentIndex,
                phaseRefinement ? &*phaseRefinement : nullptr,
                &unresolvedSpans, false, false, nullptr, fresnelPhase.has_value()};
            refinePair(seeds[i], seeds[i + 1], 0, context, target.samples);
            totalSamples = context.totalSamples;
            if (context.resourceLimit) {
                resourceLimit = true;
                break;
            }
        }
        if (!resourceLimit)
            target.samples.push_back(seeds.back());

        if (!resourceLimit && !unresolvedSpans.empty()) {
            extendUnresolvedToOpenBoundaries(
                unresolvedSpans, segmentIndex, source, seeds);
        }

        if (!resourceLimit && options.preserveAxisIntersections) {
            markOrInsertYAxis(
                target.samples, evaluator, coarse.precisionBits, statistics,
                options.maxTotalSamples, totalSamples, resourceLimit);
            if (!resourceLimit)
                insertXAxisRoots(
                    target.samples, evaluator, transform,
                    phaseRefinement ? &*phaseRefinement : nullptr,
                    coarse.precisionBits, options, statistics, totalSamples, resourceLimit);
        }
        const auto insertionsBeforeExtrema = statistics.insertedSamples;
        if (!resourceLimit && options.preserveLocalExtrema)
            refineLocalExtrema(
                target.samples, evaluator, transform,
                phaseRefinement ? &*phaseRefinement : nullptr,
                coarse.precisionBits, options, statistics, totalSamples, resourceLimit);

        if (!resourceLimit && statistics.insertedSamples > insertionsBeforeExtrema) {
            // 後から入れた極値を粗い隣点へ直結すると，細い山が三角形になる。
            // 新しい意味点の両隣だけを，同じ誤差・位相・資源規約で再び細分化する。
            auto anchored = std::move(target.samples);
            target.samples.clear();
            target.samples.reserve(anchored.size());
            for (std::size_t i = 0; i + 1 < anchored.size(); ++i) {
                target.samples.push_back(anchored[i]);
                if (!hasPlotPointTag(anchored[i].tags, PlotPointTag::LocalExtremum)
                    && !hasPlotPointTag(anchored[i + 1].tags, PlotPointTag::LocalExtremum))
                    continue;
                RefineContext context{
                    evaluator, transform, options, statistics, coarse.precisionBits,
                    totalSamples, segmentIndex, phaseRefinement ? &*phaseRefinement : nullptr,
                    &unresolvedSpans, false, false, nullptr, fresnelPhase.has_value()};
                refinePair(anchored[i], anchored[i + 1], 0, context, target.samples);
                totalSamples = context.totalSamples;
                if (context.resourceLimit) {
                    resourceLimit = true;
                    break;
                }
            }
            if (!resourceLimit && !anchored.empty())
                target.samples.push_back(anchored.back());
        }

        if (!resourceLimit && source.geometryKind != PlotSegmentGeometryKind::PiecewiseConstant)
            insertViewportBoundaryIntersections(
                target.samples, evaluator, transform, segmentIndex, unresolvedSpans,
                options, statistics, totalSamples, resourceLimit);

        refined.segments.push_back(std::move(target));
        if (resourceLimit)
            break;
    }

    if (resourceLimit)
        return AdaptiveSamplingResult{
            AdaptiveSamplingStatus::ResourceLimit, std::nullopt, statistics, {}};
    return AdaptiveSamplingResult{
        AdaptiveSamplingStatus::Success, std::move(refined), statistics,
        std::move(unresolvedSpans)};
}

AdaptiveSamplingResult refineParametricPlotSamples(
    const PlotProgram& xProgram,
    const PlotProgram& yProgram,
    const SampledCurve2D& coarse,
    const PlotViewTransform& transform,
    mathematics::AngleSemantics angles,
    const AdaptiveSamplingOptions& options,
    const PlotProgram* sharedProgram,
    const evaluation::EvaluationCancellationToken* cancellation) {
    if (coarse.precisionBits < 8 || options.maxRecursion == 0
        || options.maxTotalSamples == 0 || !(options.chordToleranceMm > 0.0)
        || !(options.minimumSpanMm > 0.0)
        || !(options.openBoundaryApproachMm > 0.0))
        return {};

    if (cancellation && cancellation->cancellationRequested())
        return AdaptiveSamplingResult{
            AdaptiveSamplingStatus::Cancelled, std::nullopt, {}, {}};

    std::optional<BigFloatPlotExecutor> xExecutor;
    std::optional<BigFloatPlotExecutor> yExecutor;
    std::optional<BigFloatPlotExecutor> sharedExecutor;
    try {
        xExecutor.emplace(xProgram, coarse.precisionBits, angles);
        yExecutor.emplace(yProgram, coarse.precisionBits, angles);
        if (sharedProgram)
            sharedExecutor.emplace(*sharedProgram, coarse.precisionBits, angles);
    }
    catch (...) {
        return AdaptiveSamplingResult{
            AdaptiveSamplingStatus::ProgramInitializationFailed, std::nullopt, {}, {}};
    }

    AdaptiveSamplingStatistics statistics;
    ParametricCurveEvaluator evaluator{
        *xExecutor, *yExecutor, statistics,
        sharedExecutor ? &*sharedExecutor : nullptr};
    const auto fresnelX = directFresnelPhase(xProgram);
    const auto fresnelY = directFresnelPhase(yProgram);
    SampledCurve2D refined;
    refined.precisionBits = coarse.precisionBits;
    refined.segments.reserve(coarse.segments.size());

    std::size_t totalSamples = 0;
    for (const auto& segment : coarse.segments)
        totalSamples += segment.samples.size();
    if (totalSamples > options.maxTotalSamples)
        return AdaptiveSamplingResult{
            AdaptiveSamplingStatus::ResourceLimit, std::nullopt, statistics, {}};

    bool resourceLimit = false;
    for (const auto& source : coarse.segments) {
        if (cancellation && cancellation->cancellationRequested())
            return AdaptiveSamplingResult{
                AdaptiveSamplingStatus::Cancelled, std::nullopt, statistics, {}};
        SampledCurveSegment2D target = source;
        target.samples.clear();
        if (source.samples.empty()) {
            refined.segments.push_back(std::move(target));
            continue;
        }

        std::vector<CurveSample2D> seeds = source.samples;
        if (source.geometryKind == PlotSegmentGeometryKind::Polyline) {
            if (fresnelX && *fresnelX)
                insertFresnelStationarySamples(
                    seeds, true, evaluator, coarse.precisionBits,
                    options.maxTotalSamples, totalSamples, statistics);
            if (fresnelY && !*fresnelY)
                insertFresnelStationarySamples(
                    seeds, false, evaluator, coarse.precisionBits,
                    options.maxTotalSamples, totalSamples, statistics);
        }
        target.samples.reserve(seeds.size() * 2);
        for (std::size_t i = 0; i + 1 < seeds.size(); ++i) {
            target.samples.push_back(seeds[i]);
            if (source.geometryKind != PlotSegmentGeometryKind::Polyline)
                continue;
            RefineContext context{
                evaluator, transform, options, statistics,
                coarse.precisionBits, totalSamples, 0, nullptr, nullptr,
                false, false, cancellation, fresnelX && fresnelY
                    && *fresnelX && !*fresnelY};
            refinePair(seeds[i], seeds[i + 1], 0, context, target.samples);
            totalSamples = context.totalSamples;
            if (context.cancelled)
                return AdaptiveSamplingResult{
                    AdaptiveSamplingStatus::Cancelled, std::nullopt, statistics, {}};
            if (context.resourceLimit) {
                resourceLimit = true;
                break;
            }
        }
        if (!resourceLimit)
            target.samples.push_back(seeds.back());

        if (!resourceLimit && options.preserveAxisIntersections) {
            insertParametricAxisRoots(
                target.samples, evaluator, CurveCoordinate2D::Y,
                coarse.precisionBits, options, statistics, totalSamples, resourceLimit);
            if (!resourceLimit)
                insertParametricAxisRoots(
                    target.samples, evaluator, CurveCoordinate2D::X,
                    coarse.precisionBits, options, statistics, totalSamples, resourceLimit);
        }
        if (!resourceLimit && options.preserveLocalExtrema) {
            refineParametricCoordinateExtrema(
                target.samples, evaluator, CurveCoordinate2D::X,
                coarse.precisionBits, options, statistics, totalSamples, resourceLimit);
            if (!resourceLimit)
                refineParametricCoordinateExtrema(
                    target.samples, evaluator, CurveCoordinate2D::Y,
                    coarse.precisionBits, options, statistics, totalSamples, resourceLimit);
        }

        refined.segments.push_back(std::move(target));
        if (resourceLimit)
            break;
    }

    if (cancellation && cancellation->cancellationRequested())
        return AdaptiveSamplingResult{
            AdaptiveSamplingStatus::Cancelled, std::nullopt, statistics, {}};
    if (resourceLimit)
        return AdaptiveSamplingResult{
            AdaptiveSamplingStatus::ResourceLimit, std::nullopt, statistics, {}};
    return AdaptiveSamplingResult{
        AdaptiveSamplingStatus::Success, std::move(refined), statistics, {}};
}

} // namespace mmcal::plot
