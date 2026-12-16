#include "plot_pipeline.hpp"
#include "plot_periodicity.hpp"
#include "plot_exact_geometry.hpp"
#include "plot_exact_range.hpp"

#include "graphics/graphics_backend.hpp"
#include "plot_program.hpp"
#include "plot_sample_analysis.hpp"
#include "plot_sampling.hpp"
#include "simplification/simplifier.hpp"
#include "simplification/simplification_context.hpp"
#include "symbolic/limit.hpp"
#include "symbolic/polynomial.hpp"
#include "symbolic/differentiation.hpp"
#include "solver/polynomial_solver.hpp"
#include "numeric/big_int.hpp"
#include "numeric/rounding_mode.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <optional>
#include <unordered_set>
#include <utility>

namespace mmcal::plot {

void PlotCoordinatePrecision::include(
    const expression::Expr& coordinate, const evaluation::BuiltinRegistry& builtins) {
    const auto includeRational = [&](const numeric::Rational& value) {
        numeratorBits_ = std::max(numeratorBits_, value.numerator().bitLength());
        denominatorBits_ = std::max(denominatorBits_, value.denominator().bitLength());
    };
    if (coordinate.isNumber() && coordinate.asNumber().isReal()) {
        const auto& value = coordinate.asNumber().asReal();
        if (value.isInteger())
            numeratorBits_ = std::max(numeratorBits_, value.asInteger().bitLength());
        else
            includeRational(value.asRational());
    }
    else if (coordinate.isDecimalApproximation())
        includeRational(coordinate.asDecimalApproximation().displayedValue());
    else if (coordinate.isCall()) {
        const auto& args = coordinate.asCall().arguments;
        if (builtins.isCallTo(coordinate, evaluation::BuiltinId::Divide) && args.size() == 2) {
            // A symbolic quotient such as t/10^20 retains its integer divisor.
            include(args.front(), builtins);
            PlotCoordinatePrecision divisor;
            divisor.include(args.back(), builtins);
            denominatorBits_ = std::max(denominatorBits_, divisor.numeratorBits_);
            numeratorBits_ = std::max(numeratorBits_, divisor.denominatorBits_);
            return;
        }
        for (const auto& arg : args)
            include(arg, builtins);
    }
}

std::size_t PlotCoordinatePrecision::bits(std::size_t requested, std::size_t power) const {
    // A small rational step can enter a quadratic or cubic before it is
    // added to a large origin. Preserve powers through the native Bezier
    // degree plus 32 bits for interpolation, viewport padding and ticks.
    if (requested < 8)
        return requested;
    // Bound automatic work per sample, including when the input exponent is huge.
    const auto limit = std::max(requested, PlotAxisLayoutOptions{}.maxTickIndexBits);
    if (denominatorBits_ == 1)
        power = 1;
    if (numeratorBits_ + 32 > limit || power > (limit - numeratorBits_ - 32) / denominatorBits_)
        error::throwCalcError(error::CalcErrorType::ResourceLimit,
            "Plot coordinate precision exceeds the sampling budget");
    const auto bits = std::max(requested, numeratorBits_ + power * denominatorBits_ + 32);
    if (bits > requested)
        evaluation::checkEvaluationRequestedPrecisionDigits(
            static_cast<std::size_t>(std::ceil(static_cast<double>(bits) * std::log10(2.0))));
    return bits;
}

namespace {

// A very high power alone is cheap to plot. Increase precision only when
// adding its small variation to a nonzero baseline may have erased it.
[[nodiscard]] std::size_t flatRangePower(
    const PlotProgram& program, const CurveRangeEstimate1D& range) {
    std::size_t power = 3;
    if (range.observedMinimum != range.observedMaximum || range.observedMinimum.isZero())
        return power;
    for (const auto& op : program.instructions)
        if (op.opcode == PlotOpcode::IntegerPower && op.integer > 3)
            power = std::max(power, static_cast<std::size_t>(op.integer));
    return power;
}

[[nodiscard]] bool plotProfileEnabled() {
#ifdef _MSC_VER
    char* value = nullptr;
    std::size_t length = 0;
    const errno_t status = _dupenv_s(&value, &length, "MMCAL_PLOT_PROFILE");
    const bool enabled = status == 0 && value != nullptr;
    std::free(value);
    return enabled;
#else
    return std::getenv("MMCAL_PLOT_PROFILE") != nullptr;
#endif
}

[[nodiscard]] PlotPipelineResult failure(
    PlotPipelineStatus status,
    std::size_t curveIndex = std::numeric_limits<std::size_t>::max()) {
    PlotPipelineResult result;
    result.status = status;
    result.failedCurveIndex = curveIndex;
    return result;
}

[[nodiscard]] PlotGeometryPipelineResult geometryFailure(
    PlotPipelineStatus status,
    std::size_t curveIndex = std::numeric_limits<std::size_t>::max()) {
    PlotGeometryPipelineResult result;
    result.status = status;
    result.failedCurveIndex = curveIndex;
    return result;
}

[[nodiscard]] bool cancelled(const PlotPipelineOptions& options) noexcept {
    return options.cancellation && options.cancellation->cancellationRequested();
}


[[nodiscard]] std::optional<PlotRequestOptions> mergedPlotRequestOptions(
    const std::vector<PlotRequest>& requests) {
    PlotRequestOptions merged;
    for (const auto& request : requests) {
        if (request.options.plotRange) {
            if (merged.plotRange && *merged.plotRange != *request.options.plotRange)
                return std::nullopt;
            merged.plotRange = request.options.plotRange;
        }
        if (request.options.aspectRatio) {
            if (merged.aspectRatio && *merged.aspectRatio != *request.options.aspectRatio)
                return std::nullopt;
            merged.aspectRatio = request.options.aspectRatio;
        }
        if (request.options.ticks) {
            if (merged.ticks && *merged.ticks != *request.options.ticks)
                return std::nullopt;
            merged.ticks = request.options.ticks;
        }
    }
    return merged;
}


[[nodiscard]] std::size_t scaledSamplingCount(
    std::size_t base, std::size_t plotPoints, std::size_t minimum) {
    constexpr std::size_t defaultPlotPoints = 100;
    if (plotPoints == defaultPlotPoints)
        return std::max(base, minimum);

    const std::size_t max = std::numeric_limits<std::size_t>::max();
    if (base > max / plotPoints)
        return max;
    const std::size_t product = base * plotPoints;
    const std::size_t scaled = product > max - (defaultPlotPoints - 1)
        ? max : (product + defaultPlotPoints - 1) / defaultPlotPoints;
    return std::max(scaled, minimum);
}

[[nodiscard]] CoarseSamplingOptions samplingDensityOptions(
    const CoarseSamplingOptions& base, const PlotRequestOptions& requestOptions,
    bool densityApplies) {
    if (!densityApplies || !requestOptions.plotPoints)
        return base;
    CoarseSamplingOptions result = base;
    result.samplesPerInterval = scaledSamplingCount(
        base.samplesPerInterval, *requestOptions.plotPoints, 2);
    result.maxTotalSamples = scaledSamplingCount(
        base.maxTotalSamples, *requestOptions.plotPoints, 1);
    return result;
}

[[nodiscard]] AdaptiveSamplingOptions adaptiveDensityOptions(
    const AdaptiveSamplingOptions& base, const PlotRequestOptions& requestOptions,
    bool densityApplies) {
    if (!densityApplies || !requestOptions.plotPoints)
        return base;
    AdaptiveSamplingOptions result = base;
    // PlotPointsは誤差許容値や再帰深度を変えない。初期mesh増加で既定resource capだけを
    // 同率に広げ，指定密度そのものがResourceLimitになることを避ける。
    result.maxTotalSamples = scaledSamplingCount(
        base.maxTotalSamples, *requestOptions.plotPoints, 1);
    return result;
}

[[nodiscard]] bool screenSpacePhaseLodEligible(
    const expression::Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    std::size_t depth = 0) {
    constexpr std::size_t maxDepth = 64;
    if (depth >= maxDepth || !symbolic::containsSymbol(expression, variable)
        || !expression.isCall())
        return false;

    const auto& call = expression.asCall();
    const auto* definition = builtins.find(call.head);
    if (!definition)
        return false;
    if ((definition->id == evaluation::BuiltinId::Sin
            || definition->id == evaluation::BuiltinId::Cos)
        && call.arguments.size() == 1)
        return symbolic::containsSymbol(call.arguments.front(), variable);

    if (definition->id == evaluation::BuiltinId::Negate && call.arguments.size() == 1)
        return screenSpacePhaseLodEligible(
            call.arguments.front(), variable, builtins, depth + 1);

    if (definition->id == evaluation::BuiltinId::Divide && call.arguments.size() == 2) {
        return symbolic::containsSymbol(call.arguments[0], variable)
            && !symbolic::containsSymbol(call.arguments[1], variable)
            && screenSpacePhaseLodEligible(
                call.arguments[0], variable, builtins, depth + 1);
    }

    if (definition->id != evaluation::BuiltinId::Add
        && definition->id != evaluation::BuiltinId::Subtract
        && definition->id != evaluation::BuiltinId::Multiply)
        return false;

    const expression::Expr* dependent = nullptr;
    for (const auto& argument : call.arguments) {
        if (!symbolic::containsSymbol(argument, variable))
            continue;
        if (dependent)
            return false;
        dependent = &argument;
    }
    return dependent
        && screenSpacePhaseLodEligible(*dependent, variable, builtins, depth + 1);
}

[[nodiscard]] bool containsUntrackedOscillation(
    const expression::Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    std::size_t depth = 0) {
    if (depth >= 128)
        return true;
    if (!expression.isCall() || !symbolic::containsSymbol(expression, variable))
        return false;
    const auto& call = expression.asCall();
    if (const auto* definition = builtins.find(call.head)) {
        // これらの位相はsin/cosのphase programには含まれない。
        switch (definition->id) {
        case evaluation::BuiltinId::Tan:
        case evaluation::BuiltinId::Cot:
        case evaluation::BuiltinId::Sec:
        case evaluation::BuiltinId::Csc:
        case evaluation::BuiltinId::FresnelC:
        case evaluation::BuiltinId::FresnelS:
        case evaluation::BuiltinId::SineIntegralSi:
        case evaluation::BuiltinId::CosineIntegralCi:
            return true;
        default:
            break;
        }
    }
    for (const auto& argument : call.arguments)
        if (containsUntrackedOscillation(argument, variable, builtins, depth + 1))
            return true;
    return false;
}

void collectTrigPhaseExpressions(
    const expression::Expr& expression,
    const evaluation::BuiltinRegistry& builtins,
    std::vector<const expression::Expr*>& phases,
    std::unordered_set<const void*>& seen,
    std::size_t depth = 0) {
    constexpr std::size_t maxDepth = 128;
    constexpr std::size_t maxPhases = 8;
    if (depth >= maxDepth || phases.size() >= maxPhases || !expression.isCall())
        return;

    const auto& call = expression.asCall();
    const auto* definition = builtins.find(call.head);
    if (definition && call.arguments.size() == 1
        && (definition->id == evaluation::BuiltinId::Sin
            || definition->id == evaluation::BuiltinId::Cos)) {
        const auto& phase = call.arguments.front();
        if (seen.insert(phase.identity()).second)
            phases.push_back(&phase);
    }

    for (const auto& argument : call.arguments) {
        if (phases.size() >= maxPhases)
            break;
        collectTrigPhaseExpressions(argument, builtins, phases, seen, depth + 1);
    }
}

[[nodiscard]] std::vector<PlotProgram> compileTrigPhasePrograms(
    const expression::Expr& expression,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics) {
    std::vector<const expression::Expr*> candidates;
    std::unordered_set<const void*> seen;
    collectTrigPhaseExpressions(expression, builtins, candidates, seen);

    std::vector<PlotProgram> result;
    result.reserve(candidates.size());
    for (const auto* phase : candidates) {
        const auto compiled = compilePlotProgram(*phase, variable, builtins, mathematics);
        if (!compiled || compiled.program->resultRegister >= compiled.program->variableDependent.size()
            || !compiled.program->variableDependent[compiled.program->resultRegister])
            continue;
        result.push_back(*compiled.program);
    }
    return result;
}

[[nodiscard]] std::optional<PlotProgram> compileHarmonicCarrierProgram(
    const HarmonicSpectrum& spectrum,
    const expression::Symbol& variable,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics) {
    std::optional<numeric::Rational> maximumFrequency;
    for (const auto& frequency : spectrum.frequencies) {
        if (frequency.isZero())
            continue;
        if (!maximumFrequency || frequency > *maximumFrequency)
            maximumFrequency = frequency;
    }
    if (!maximumFrequency)
        return std::nullopt;

    expression::Expr phase{variable};
    if (*maximumFrequency != numeric::Rational{numeric::BigInt{1}}) {
        phase = expression::Expr::call(
            builtins.symbol(evaluation::BuiltinId::Multiply),
            {expression::Expr{numeric::Number{*maximumFrequency}}, std::move(phase)});
    }
    const auto compiled = compilePlotProgram(phase, variable, builtins, mathematics);
    if (!compiled || compiled.program->resultRegister >= compiled.program->variableDependent.size()
        || !compiled.program->variableDependent[compiled.program->resultRegister])
        return std::nullopt;
    return *compiled.program;
}

[[nodiscard]] double bigFloatToDouble(const numeric::BigFloat& input) {
    const auto value = input.rounded(std::numeric_limits<double>::digits);
    if (value.isZero())
        return 0.0;
    long double significand = 0.0L;
    try {
        significand = std::stold(value.significand().toString());
    }
    catch (...) {
        return value.isNegative() ? -std::numeric_limits<double>::infinity()
                                  : std::numeric_limits<double>::infinity();
    }
    const auto exponent = value.exponent();
    if (exponent < static_cast<numeric::BigFloat::exponent_type>(
            std::numeric_limits<int>::min()))
        return 0.0;
    if (exponent > static_cast<numeric::BigFloat::exponent_type>(
            std::numeric_limits<int>::max()))
        return value.isNegative() ? -std::numeric_limits<double>::infinity()
                                  : std::numeric_limits<double>::infinity();
    return static_cast<double>(std::ldexp(significand, static_cast<int>(exponent)));
}
[[nodiscard]] std::optional<numeric::BigFloat> finiteConstantValue(
    const expression::Expr& expression,
    const PlotRequest& request,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    std::size_t precisionBits) {
    const auto compiled = compilePlotProgram(
        expression, request.variable, builtins, mathematics);
    if (!compiled
        || compiled.program->variableDependent[compiled.program->resultRegister])
        return std::nullopt;

    try {
        BigFloatPlotExecutor executor{*compiled.program, precisionBits, angles};
        const auto zero = numeric::BigFloat::fromBigInt(
            numeric::BigInt{0}, precisionBits, numeric::RoundingMode::NearestEven);
        const auto value = executor.evaluate(zero);
        if (!value.finite())
            return std::nullopt;
        return value.value;
    }
    catch (...) {
        return std::nullopt;
    }
}

void insertStationarySeeds(
    const PlotRequest& request,
    const PlotProgram& program,
    SampledCurve& curve,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const mathematics::AssumptionSet& assumptions,
    const evaluation::EvaluationCancellationToken* cancellation) {
    if (program.geometryKind != PlotCurveGeometryKind::Generic)
        return;
    // 粗い標本で全て零に丸められる山にも，導函数と多項式solverから入口を作る。
    // 解の完全列挙ではなく形状の補助標本なので，一般の超越方程式探索へは入らない。
    std::size_t nodes = 0;
    const auto bounded = [&](auto&& self, const expression::Expr& node) -> bool {
        if (++nodes > 128 || node.isArray() || node.isList())
            return false;
        if (node.isCall())
            for (const auto& argument : node.asCall().arguments)
                if (!self(self, argument))
                    return false;
        return true;
    };
    if (!bounded(bounded, request.expression))
        return;

    evaluation::EvaluationLimits limits;
    limits.maxEvaluationSteps = 8192;
    limits.maxGeneratedNodes = 8192;
    limits.maxSolverBranches = 128;
    limits.maxCertifiedRefinements = 4096;
    limits.maxAlgebraicDegree = 8;
    evaluation::EvaluationBudget budget{limits, cancellation};
    evaluation::EvaluationBudgetScope scope{&budget};
    try {
        std::vector<expression::Expr> factors;
        std::size_t inspected = 0;
        const auto collect = [&](auto&& self, const expression::Expr& factor) -> void {
            evaluation::checkEvaluationCancellation();
            if (++inspected > 64 || factors.size() >= 16)
                return;
            const auto polynomial = symbolic::toRationalPolynomial(
                factor, request.variable, builtins, {.maximumDegree = 8, .maximumTerms = 32});
            if (polynomial && !polynomial->isZero() && polynomial->degree() > 0) {
                if (std::find(factors.begin(), factors.end(), factor) == factors.end())
                    factors.push_back(factor);
                return;
            }
            if (!factor.isCall())
                return;
            const auto* definition = builtins.find(factor.asCall().head);
            const auto& arguments = factor.asCall().arguments;
            if (!definition || arguments.empty())
                return;
            if (definition->id == evaluation::BuiltinId::Multiply) {
                for (const auto& argument : arguments)
                    self(self, argument);
            }
            else if (definition->id == evaluation::BuiltinId::Divide
                || definition->id == evaluation::BuiltinId::Negate) {
                self(self, arguments.front());
            }
            else if (definition->id == evaluation::BuiltinId::Power && arguments.size() == 2
                && arguments[1].isNumber() && arguments[1].asNumber().isReal()
                && !arguments[1].asNumber().asReal().isZero()
                && !arguments[1].asNumber().asReal().isNegative()) {
                self(self, arguments.front());
            }
        };
        collect(collect, symbolic::differentiateExpression(
            request.expression, request.variable, builtins, mathematics, angles, assumptions));
        // 和や積の中にある指数の山，細い有理函数の山も補助位置を持てるようにする。
        const auto carriers = [&](auto&& self, const expression::Expr& node) -> void {
            if (!node.isCall())
                return;
            const auto* definition = builtins.find(node.asCall().head);
            const auto& arguments = node.asCall().arguments;
            if (definition && definition->id == evaluation::BuiltinId::Exp && arguments.size() == 1)
                collect(collect, symbolic::differentiateExpression(
                    arguments.front(), request.variable, builtins, mathematics, angles, assumptions));
            if (definition && definition->id == evaluation::BuiltinId::Divide && arguments.size() == 2)
                collect(collect, symbolic::differentiateExpression(
                    arguments[1], request.variable, builtins, mathematics, angles, assumptions));
            for (const auto& argument : arguments)
                self(self, argument);
        };
        carriers(carriers, request.expression);
        BigFloatPlotExecutor executor{program, curve.precisionBits, angles};
        std::size_t inserted = 0;
        for (const auto& factor : factors) {
            evaluation::checkEvaluationCancellation();
            const auto relation = expression::Expr::call(builtins.symbol(evaluation::BuiltinId::Equal),
                {factor, expression::Expr{numeric::Number{numeric::BigInt{0}}}});
            auto solved = solver::solveRealAlgebraicPolynomialEquation(
                relation, request.variable, builtins, mathematics, angles);
            if (!solved)
                solved = solver::solveUnivariatePolynomialRelation(
                    relation, request.variable, builtins, mathematics, angles);
            if (!solved || solved->kind() != solver::SolutionSetKind::Finite || !solved->conditions().empty())
                continue;
            for (const auto& branch : solved->branches()) {
                if (!branch.unconditional() || !branch.freeVariables.empty())
                    continue;
                for (const auto& binding : branch.bindings) {
                    if (!binding.variable.sameIdentity(request.variable))
                        continue;
                    const auto x = finiteConstantValue(binding.value, request, builtins, mathematics,
                        angles, curve.precisionBits);
                    if (!x)
                        continue;
                    for (auto& segment : curve.segments) {
                        if (segment.geometryKind != PlotSegmentGeometryKind::Polyline || segment.samples.empty())
                            continue;
                        if (*x < segment.samples.front().parameter || segment.samples.back().parameter < *x)
                            continue;
                        const auto position = std::lower_bound(segment.samples.begin(), segment.samples.end(), *x,
                            [](const PlotSample& sample, const numeric::BigFloat& value) {
                                return sample.parameter < value;
                            });
                        if (position != segment.samples.end() && position->parameter == *x)
                            continue;
                        const auto y = executor.evaluate(*x);
                        if (!y.finite())
                            continue;
                        // 停留変曲点や部分式の停留点を，極値と誤って分類してはならない。
                        segment.samples.insert(position, PlotSample{*x, y.value,
                            PlotNumericStatus::Finite, PlotPointTag::Adaptive});
                        if (++inserted >= 64)
                            return;
                    }
                }
            }
        }
    }
    catch (const error::CalcError&) {
        if (cancellation && cancellation->cancellationRequested())
            throw;
        // 補助探索の予算が尽きても，元の区間と通常の適応標本化は保持する。
    }
}

void annotateFiniteOpenEndpointLimits(
    const PlotRequest& request,
    const PlotAnalysis& analysis,
    SampledCurve& curve,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const expression::Symbol& infinitySymbol,
    const mathematics::AssumptionSet& assumptions) {
    // generic曲線のopen boundaryはpath sampleへ未定義点を混ぜない。その代わり，
    // 元式の片側極限が有限と証明できた場合だけmarker用の独立点を保持する。
    // poleやsin[1/x]のように極限が発散・不定・未解決なら何も追加しない。
    for (auto& segment : curve.segments) {
        if (segment.geometryKind != PlotSegmentGeometryKind::Polyline)
            continue;

        const auto annotate = [&](bool lowerEndpoint) {
            const auto inclusion = lowerEndpoint
                ? segment.sourceInterval.lowerInclusion
                : segment.sourceInterval.upperInclusion;
            if (inclusion != PlotEndpointInclusion::Open)
                return;

            const expression::Expr& point = lowerEndpoint
                ? segment.sourceInterval.lower : segment.sourceInterval.upper;
            const symbolic::LimitDirection direction = lowerEndpoint
                ? symbolic::LimitDirection::Right : symbolic::LimitDirection::Left;

            std::optional<expression::Expr> limit;
            bool provenDivergence = false;
            for (const auto& landmark : analysis.landmarks) {
                if (landmark.position != point)
                    continue;
                if (landmark.finiteLimit)
                    limit = *landmark.finiteLimit;
                if (landmark.kind == PlotLandmarkKind::Pole
                    || landmark.kind == PlotLandmarkKind::VerticalAsymptote)
                    provenDivergence = true;
            }
            // exact prepassが発散を証明済みなら，一般Limitへ戻して巨大な有限近似値を
            // removable holeと誤認しない。有限極限metadataが明示されている場合だけ優先する。
            if (!limit && provenDivergence)
                return;
            if (!limit) {
                try {
                    limit = symbolic::limitExpression(
                        request.expression, request.variable, point, direction,
                        builtins, mathematics, angles, infinitySymbol, assumptions);
                }
                catch (...) {
                    return;
                }
            }
            const auto y = finiteConstantValue(
                *limit, request, builtins, mathematics, angles, curve.precisionBits);
            if (!y)
                return;

            // endpoint自身のxは既にsampling時と同じcertified constant evaluatorで扱える。
            const auto x = finiteConstantValue(
                point, request, builtins, mathematics, angles, curve.precisionBits);
            if (!x)
                return;
            PlotEndpointPoint marker{*x, *y};
            if (lowerEndpoint) {
                segment.lowerEndpointPoint = std::move(marker);
                segment.approachLowerBoundary = true;
                // request端でも，函数側のopen endpointに有限極限holeがあるなら
                // 白丸で示す。単なる描画打ち切り端とは区別する。
                segment.markLowerEndpoint = true;
            }
            else {
                segment.upperEndpointPoint = std::move(marker);
                segment.approachUpperBoundary = true;
                segment.markUpperEndpoint = true;
            }
        };

        annotate(true);
        annotate(false);
    }
}

} // namespace

PlotGeometryPipelineResult buildPlotGeometryPipeline(
    const std::vector<PlotRequest>& requests,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const expression::Symbol& infinitySymbol,
    const mathematics::AssumptionSet& assumptions,
    const PlotPipelineOptions& options) {
    if (requests.empty())
        return geometryFailure(PlotPipelineStatus::EmptyRequest);
    if (cancelled(options))
        return geometryFailure(PlotPipelineStatus::Cancelled);

    const auto requestOptions = mergedPlotRequestOptions(requests);
    if (!requestOptions)
        return geometryFailure(PlotPipelineStatus::InvalidOptions);

    PlotCoordinatePrecision precision;
    for (const auto& request : requests) {
        precision.include(request.lower, builtins);
        precision.include(request.upper, builtins);
        precision.include(request.expression, builtins);
    }
    if (requestOptions->plotRange) {
        precision.include(requestOptions->plotRange->minimum, builtins);
        precision.include(requestOptions->plotRange->maximum, builtins);
    }
    const auto precisionBits = precision.bits(options.coarseSampling.precisionBits);

    std::vector<PlotAnalysis> analyses;
    std::vector<PlotProgram> programs;
    std::vector<std::vector<PlotProgram>> phasePrograms;
    std::vector<bool> harmonicPhaseLod;
    std::vector<SampledCurve> coarseCurves;
    std::vector<PlotCoarseInspection> coarseInspections;
    std::vector<PlotRangeEstimate> ranges;
    analyses.reserve(requests.size());
    programs.reserve(requests.size());
    phasePrograms.reserve(requests.size());
    harmonicPhaseLod.reserve(requests.size());
    coarseCurves.reserve(requests.size());
    coarseInspections.reserve(requests.size());
    ranges.reserve(requests.size());

    for (std::size_t curveIndex = 0; curveIndex < requests.size(); ++curveIndex) {
        if (cancelled(options))
            return geometryFailure(PlotPipelineStatus::Cancelled, curveIndex);
        const auto& curveRequest = requests[curveIndex];
        const auto curveAngles = curveRequest.options.anglesOr(angles);
        analyses.push_back(analyzePlotRequest(
            curveRequest, builtins, mathematics, curveAngles, infinitySymbol, assumptions));
        if (analyses.back().samplingSafety != PlotSamplingSafety::Safe)
            return geometryFailure(PlotPipelineStatus::UnsafeDiscontinuity, curveIndex);

        expression::Expr evaluationExpression = curveRequest.expression;
        if (analyses.back().domain.coverage == PlotDomainCoverage::Complete) {
            simplification::SimplificationContext simplificationContext{
                builtins, mathematics, curveAngles, assumptions};
            // PlotAnalysisが元式の実定義域を完全に証明した後だけ，
            // その各component上で成立する恒等式を数値評価用式へ適用する。
            // 元式のdomain interval自体は保持するため，sin[1/x]^2+cos[1/x]^2 -> 1
            // としてもx=0のholeを消さない。
            simplificationContext.assumeExpressionsDefined = true;
            evaluationExpression = simplification::Simplifier{}.simplify(
                evaluationExpression, simplificationContext);
        }

        const auto compiled = compilePlotProgram(
            evaluationExpression, curveRequest.variable, builtins, mathematics);
        if (!compiled)
            return geometryFailure(PlotPipelineStatus::CompileFailed, curveIndex);
        programs.push_back(*compiled.program);

        // 有限trigonometric polynomialなら，個々の元phaseではなく最終波形に
        // 実際に現れ得る最大harmonicをcarrierとして追跡する。例えば
        // sin[x]+sin[x]^2 は {0,1,2}，sin[x]cos[2x] は {1,3} なので，
        // 2x/3xを位相上限に使えばscreen-space LODを安全に適用できる。
        // chord errorは実函数そのものでも検査するため，低調波成分の形状精度も失わない。
        auto phases = compileTrigPhasePrograms(
            evaluationExpression, curveRequest.variable, builtins, mathematics);
        bool usesHarmonicCarrier = false;
        if (const auto spectrum = analyzeHarmonicSpectrum(
                evaluationExpression, curveRequest.variable, builtins, mathematics, curveAngles)) {
            if (const auto carrier = compileHarmonicCarrierProgram(
                    *spectrum, curveRequest.variable, builtins, mathematics)) {
                phases.clear();
                phases.push_back(*carrier);
                usesHarmonicCarrier = true;
            }
        }
        phasePrograms.push_back(std::move(phases));
        harmonicPhaseLod.push_back(usesHarmonicCarrier);

        const bool densityApplies = options.forceSampledGeometry
            || programs.back().geometryKind == PlotCurveGeometryKind::Generic;
        auto coarseOptions = samplingDensityOptions(
            options.coarseSampling, curveRequest.options, densityApplies);
        coarseOptions.precisionBits = precisionBits;
        coarseOptions.forcePolylineGeometry = options.forceSampledGeometry;
        const auto sampled = coarseSamplePlot(
            curveRequest, analyses.back(), programs.back(), builtins, mathematics,
            curveAngles, coarseOptions);
        if (cancelled(options))
            return geometryFailure(PlotPipelineStatus::Cancelled, curveIndex);
        if (!sampled)
            return geometryFailure(PlotPipelineStatus::SamplingFailed, curveIndex);
        coarseCurves.push_back(*sampled.curve);
        if (phasePrograms.back().empty())
            insertStationarySeeds(curveRequest, programs.back(), coarseCurves.back(), builtins,
                mathematics, curveAngles, assumptions, options.cancellation);
        annotateFiniteOpenEndpointLimits(
            curveRequest, analyses.back(), coarseCurves.back(), builtins, mathematics, curveAngles,
            infinitySymbol, assumptions);

        const auto inspection = inspectCoarseSamples(analyses.back(), coarseCurves.back());
        coarseInspections.push_back(inspection);
        const auto range = estimatePlotRange(
            analyses.back(), coarseCurves.back(), inspection, options.rangeEstimator);
        if (!range)
            return geometryFailure(PlotPipelineStatus::RangeEstimationFailed, curveIndex);
        ranges.push_back(*range);
    }

    std::size_t largestPower = 3;
    for (std::size_t i = 0; i < ranges.size(); ++i)
        largestPower = std::max(largestPower, flatRangePower(programs[i], ranges[i]));
    if (const auto needed = precision.bits(precisionBits, largestPower); needed > precisionBits) {
        auto retry = options;
        retry.coarseSampling.precisionBits = needed;
        return buildPlotGeometryPipeline(requests, builtins, mathematics, angles, infinitySymbol, assumptions, retry);
    }
    const auto combinedRange = combinePlotRangeEstimates(
        ranges, precisionBits, options.rangeEstimator);
    if (!combinedRange)
        return geometryFailure(PlotPipelineStatus::RangeEstimationFailed);

    PlotRangeEstimate effectiveRange = *combinedRange;
    if (requestOptions->plotRange) {
        const auto owner = std::find_if(requests.begin(), requests.end(),
            [](const PlotRequest& request) { return request.options.plotRange.has_value(); });
        const auto rangeAngles = owner->options.anglesOr(angles);
        const auto minimum = finiteConstantValue(
            requestOptions->plotRange->minimum, *owner, builtins, mathematics, rangeAngles,
            precisionBits);
        const auto maximum = finiteConstantValue(
            requestOptions->plotRange->maximum, *owner, builtins, mathematics, rangeAngles,
            precisionBits);
        if (!minimum || !maximum || !(*minimum < *maximum))
            return geometryFailure(PlotPipelineStatus::InvalidOptions);
        // 明示PlotRangeにはAutomaticのpaddingを加えない。observed/data rangeは監査用に保持し，
        // viewportだけを指定された数学座標へ固定する。
        effectiveRange.viewMinimum = *minimum;
        effectiveRange.viewMaximum = *maximum;
    }

    PlotViewportMm viewport = options.viewport;
    if (requestOptions->aspectRatio) {
        const auto owner = std::find_if(requests.begin(), requests.end(),
            [](const PlotRequest& request) { return request.options.aspectRatio.has_value(); });
        const auto ratioValue = finiteConstantValue(
            *requestOptions->aspectRatio, *owner, builtins, mathematics, owner->options.anglesOr(angles),
            precisionBits);
        if (!ratioValue)
            return geometryFailure(PlotPipelineStatus::InvalidOptions);
        const double ratio = bigFloatToDouble(*ratioValue);
        if (!(ratio > 0.0) || !std::isfinite(ratio))
            return geometryFailure(PlotPipelineStatus::InvalidOptions);
        // AspectRatioはheight/width。既定幅150 mmを保ち，高さだけを比率に合わせる。
        // 1 -> 1:1，0.5 -> 1:2。未指定時だけ従来の150x100 mm (2:3) を保つ。
        viewport.heightMm = viewport.widthMm * ratio;
        if (!(viewport.heightMm > 0.0) || !std::isfinite(viewport.heightMm))
            return geometryFailure(PlotPipelineStatus::InvalidOptions);
    }

    const auto transform = makePlotViewTransform(
        requests, effectiveRange, builtins, mathematics, angles,
        precisionBits, viewport);
    if (!transform)
        return geometryFailure(PlotPipelineStatus::ViewTransformFailed);

    std::vector<SampledCurve> refinedCurves;
    std::vector<std::vector<AdaptiveUnresolvedSpan>> unresolvedByCurve;
    refinedCurves.reserve(coarseCurves.size());
    unresolvedByCurve.reserve(coarseCurves.size());
    for (std::size_t curveIndex = 0; curveIndex < coarseCurves.size(); ++curveIndex) {
        if (cancelled(options))
            return geometryFailure(PlotPipelineStatus::Cancelled, curveIndex);
        const bool densityApplies = options.forceSampledGeometry
            || programs[curveIndex].geometryKind == PlotCurveGeometryKind::Generic;
        auto adaptiveOptions = adaptiveDensityOptions(
            options.adaptiveSampling, requests[curveIndex].options, densityApplies);
        // 単一sin/cosに加え，有限HarmonicSpectrumを証明できたtrig polynomialにも
        // screen-space phase LODを許可する。harmonic側は最大周波数carrierを追うため，
        // sin[x]^2 や sin[x]cos[2x]でも1/4 turn LODが高調波を取り逃がさない。
        adaptiveOptions.enableScreenSpacePhaseLod = harmonicPhaseLod[curveIndex]
            || screenSpacePhaseLodEligible(
                requests[curveIndex].expression, requests[curveIndex].variable, builtins);
        // 位相programがある場合はLODの有無にかかわらず，その位相進みと
        // 曲線のchord誤差をadaptive側で調べる。粗sampleの折返し回数だけで
        // 両端の極値間すべてへ物理幅0.75 mmのforced refinementを重ねると，
        // 少し引いて三つ目の極値が入った瞬間にsmoothな部分まで過密になる。
        const bool phaseOwnsOscillationRefinement = !phasePrograms[curveIndex].empty()
            && phasePrograms[curveIndex].size() < 8
            && !containsUntrackedOscillation(
                requests[curveIndex].expression, requests[curveIndex].variable, builtins);
        for (const auto& span : coarseInspections[curveIndex].suspiciousSpans) {
            if ((phaseOwnsOscillationRefinement && span.kind == PlotSuspicionKind::Oscillatory)
                || span.kind != PlotSuspicionKind::Oscillatory
                || span.segmentIndex >= coarseCurves[curveIndex].segments.size())
                continue;
            const auto& samples = coarseCurves[curveIndex].segments[span.segmentIndex].samples;
            if (samples.empty() || span.firstSampleIndex >= samples.size()
                || span.lastSampleIndex >= samples.size())
                continue;
            adaptiveOptions.forcedRefinementSpans.push_back(AdaptiveForcedRefinementSpan{
                span.segmentIndex,
                samples[span.firstSampleIndex].parameter,
                samples[span.lastSampleIndex].parameter,
                0.75});
        }
        const auto refined = refinePlotSamples(
            programs[curveIndex], coarseCurves[curveIndex], *transform,
            requests[curveIndex].options.anglesOr(angles), adaptiveOptions, phasePrograms[curveIndex]);
        if (cancelled(options))
            return geometryFailure(PlotPipelineStatus::Cancelled, curveIndex);
        if (refined.status == AdaptiveSamplingStatus::ResourceLimit)
            return geometryFailure(PlotPipelineStatus::AdaptiveSamplingResourceLimit, curveIndex);
        if (!refined)
            return geometryFailure(PlotPipelineStatus::AdaptiveSamplingFailed, curveIndex);
        if (plotProfileEnabled()) {
            std::size_t vertices = 0;
            for (const auto& part : refined.curve->segments)
                vertices += part.samples.size();
            std::fprintf(stderr, "plot profile: coarse=%zu adaptive_evaluations=%zu extrema=%zu vertices=%zu\n",
                coarseCurves[curveIndex].segments.empty() ? 0
                    : coarseCurves[curveIndex].segments.front().samples.size(),
                refined.statistics.evaluations, refined.statistics.localExtrema, vertices);
        }
        refinedCurves.push_back(*refined.curve);
        unresolvedByCurve.push_back(refined.unresolvedSpans);
    }

    if (cancelled(options))
        return geometryFailure(PlotPipelineStatus::Cancelled);

    if (options.preserveCurveIntersections && refinedCurves.size() > 1) {
        const auto intersections = refineCurveIntersections(
            programs, refinedCurves, angles, options.intersections, &*transform, requests);
        if (!intersections)
            return geometryFailure(PlotPipelineStatus::IntersectionFailed);
        refinedCurves = *intersections.curves;
    }

    const auto plotScene = buildPlotScene(refinedCurves);
    if (!plotScene)
        return geometryFailure(PlotPipelineStatus::SceneBuildFailed);

    PlotScene scene = *plotScene.scene;
    for (std::size_t curveIndex = 0; curveIndex < unresolvedByCurve.size(); ++curveIndex) {
        if (curveIndex >= scene.curves.size())
            break;
        for (const auto& span : unresolvedByCurve[curveIndex]) {
            scene.unresolvedIntervals.push_back(PlotUnresolvedInterval{
                scene.curves[curveIndex].id,
                span.lowerParameter,
                span.upperParameter,
                PlotUnresolvedReason::OscillationResolutionLimit});
        }
    }

    PlotGeometryPipelineResult result;
    result.status = PlotPipelineStatus::Success;
    result.output = PlotGeometryPipelineOutput{
        std::move(analyses),
        std::move(programs),
        std::move(refinedCurves),
        std::move(effectiveRange),
        *transform,
        std::move(scene)};
    return result;
}

PlotGeometryPipelineResult buildPlotGeometryPipeline(
    const PlotRequestSet& request,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const expression::Symbol& infinitySymbol,
    const mathematics::AssumptionSet& assumptions,
    const PlotPipelineOptions& options) {
    return buildPlotGeometryPipeline(
        splitPlotRequests(request), builtins, mathematics, angles,
        infinitySymbol, assumptions, options);
}

PlotGeometryPipelineResult buildPlotGeometryPipeline(
    const PlotRequest& request,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const expression::Symbol& infinitySymbol,
    const mathematics::AssumptionSet& assumptions,
    const PlotPipelineOptions& options) {
    return buildPlotGeometryPipeline(
        std::vector<PlotRequest>{request}, builtins, mathematics, angles,
        infinitySymbol, assumptions, options);
}

PlotPipelineResult buildPlotPipeline(
    const std::vector<PlotRequest>& requests,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const expression::Symbol& infinitySymbol,
    const mathematics::AssumptionSet& assumptions,
    const PlotPipelineOptions& options) {
    auto geometry = buildPlotGeometryPipeline(
        requests, builtins, mathematics, angles, infinitySymbol, assumptions, options);
    if (!geometry)
        return failure(geometry.status, geometry.failedCurveIndex);

    const auto requestOptions = mergedPlotRequestOptions(requests);
    if (!requestOptions)
        return failure(PlotPipelineStatus::InvalidOptions);

    PlotAxisLayoutOptions axisLayoutOptions = options.axisLayout;
    PlotGraphicsLoweringOptions graphicsLoweringOptions = options.graphicsLowering;
    if (requestOptions->ticks && !*requestOptions->ticks) {
        axisLayoutOptions.generateMajorTicks = false;
        graphicsLoweringOptions.showMajorTicks = false;
        graphicsLoweringOptions.showMajorTickLabels = false;
    }

    const auto axes = layoutPlotAxes(geometry.output->transform, axisLayoutOptions);
    if (!axes)
        return failure(PlotPipelineStatus::AxisLayoutFailed);

    const auto graphicsScene = lowerPlotToGraphics(
        geometry.output->plotScene, *axes.layout, geometry.output->transform,
        graphicsLoweringOptions);
    if (!graphicsScene)
        return failure(PlotPipelineStatus::GraphicsLoweringFailed);

    auto& source = *geometry.output;
    PlotPipelineResult result;
    result.status = PlotPipelineStatus::Success;
    result.output = PlotPipelineOutput{
        std::move(source.analyses),
        std::move(source.programs),
        std::move(source.curves),
        std::move(source.range),
        std::move(source.transform),
        *axes.layout,
        std::move(source.plotScene),
        *graphicsScene.scene};
    return result;
}

PlotPipelineResult buildPlotPipeline(
    const PlotRequestSet& request,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const expression::Symbol& infinitySymbol,
    const mathematics::AssumptionSet& assumptions,
    const PlotPipelineOptions& options) {
    return buildPlotPipeline(
        splitPlotRequests(request), builtins, mathematics, angles,
        infinitySymbol, assumptions, options);
}

PlotPipelineResult buildPlotPipeline(
    const PlotRequest& request,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const expression::Symbol& infinitySymbol,
    const mathematics::AssumptionSet& assumptions,
    const PlotPipelineOptions& options) {
    return buildPlotPipeline(
        std::vector<PlotRequest>{request}, builtins, mathematics, angles,
        infinitySymbol, assumptions, options);
}

PlotSvgPipelineResult renderPlotSvg(
    const std::vector<PlotRequest>& requests,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const expression::Symbol& infinitySymbol,
    const mathematics::AssumptionSet& assumptions,
    const PlotPipelineOptions& options) {
    auto built = buildPlotPipeline(
        requests, builtins, mathematics, angles, infinitySymbol, assumptions, options);

    PlotSvgPipelineResult result;
    result.status = built.status;
    result.failedCurveIndex = built.failedCurveIndex;
    if (!built)
        return result;

    auto svg = graphics::renderGraphics(
        built.output->graphicsScene, graphics::GraphicsFormat::Svg);
    if (!svg || !svg.data) {
        result.status = PlotPipelineStatus::SvgRenderFailed;
        return result;
    }

    result.status = PlotPipelineStatus::Success;
    result.svg = std::move(svg.data);
    result.output = std::move(built.output);
    return result;
}

PlotSvgPipelineResult renderPlotSvg(
    const PlotRequestSet& request,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const expression::Symbol& infinitySymbol,
    const mathematics::AssumptionSet& assumptions,
    const PlotPipelineOptions& options) {
    return renderPlotSvg(
        splitPlotRequests(request), builtins, mathematics, angles,
        infinitySymbol, assumptions, options);
}

PlotSvgPipelineResult renderPlotSvg(
    const PlotRequest& request,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const expression::Symbol& infinitySymbol,
    const mathematics::AssumptionSet& assumptions,
    const PlotPipelineOptions& options) {
    return renderPlotSvg(
        std::vector<PlotRequest>{request}, builtins, mathematics, angles,
        infinitySymbol, assumptions, options);
}


namespace {

[[nodiscard]] ParametricPlotPipelineResult parametricFailure(
    PlotPipelineStatus status,
    std::size_t curveIndex = std::numeric_limits<std::size_t>::max()) {
    ParametricPlotPipelineResult result;
    result.status = status;
    result.failedCurveIndex = curveIndex;
    return result;
}

[[nodiscard]] std::optional<PlotDomain> intersectParametricDomains(
    const PlotDomain& left,
    const PlotDomain& right,
    const PlotRequest& endpointRequest,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    std::size_t precisionBits) {
    PlotDomain result;
    result.coverage = left.coverage == PlotDomainCoverage::Complete
            && right.coverage == PlotDomainCoverage::Complete
        ? PlotDomainCoverage::Complete : PlotDomainCoverage::Unknown;

    const auto endpointValue = [&](const expression::Expr& endpoint) {
        return finiteConstantValue(
            endpoint, endpointRequest, builtins, mathematics, angles, precisionBits);
    };

    for (const auto& a : left.intervals) {
        const auto al = endpointValue(a.lower);
        const auto au = endpointValue(a.upper);
        if (!al || !au)
            return std::nullopt;
        for (const auto& b : right.intervals) {
            const auto bl = endpointValue(b.lower);
            const auto bu = endpointValue(b.upper);
            if (!bl || !bu)
                return std::nullopt;

            const bool lowerFromA = !(*al < *bl);
            const bool upperFromA = !(*bu < *au);
            const auto& lowerExpr = lowerFromA ? a.lower : b.lower;
            const auto& upperExpr = upperFromA ? a.upper : b.upper;
            const auto lowerValue = lowerFromA ? *al : *bl;
            const auto upperValue = upperFromA ? *au : *bu;
            if (upperValue < lowerValue)
                continue;

            PlotEndpointInclusion lowerInclusion;
            if (*al == *bl)
                lowerInclusion = a.lowerInclusion == PlotEndpointInclusion::Closed
                        && b.lowerInclusion == PlotEndpointInclusion::Closed
                    ? PlotEndpointInclusion::Closed : PlotEndpointInclusion::Open;
            else
                lowerInclusion = lowerFromA ? a.lowerInclusion : b.lowerInclusion;

            PlotEndpointInclusion upperInclusion;
            if (*au == *bu)
                upperInclusion = a.upperInclusion == PlotEndpointInclusion::Closed
                        && b.upperInclusion == PlotEndpointInclusion::Closed
                    ? PlotEndpointInclusion::Closed : PlotEndpointInclusion::Open;
            else
                upperInclusion = upperFromA ? a.upperInclusion : b.upperInclusion;

            if (lowerValue == upperValue
                && (lowerInclusion != PlotEndpointInclusion::Closed
                    || upperInclusion != PlotEndpointInclusion::Closed))
                continue;
            result.intervals.push_back(PlotInterval{
                lowerExpr, lowerInclusion, upperExpr, upperInclusion});
        }
    }
    return result;
}

} // namespace

ParametricPlotPipelineResult buildParametricPlotPipeline(
    const std::vector<ParametricCurveRequest>& requests,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const expression::Symbol& infinitySymbol,
    const mathematics::AssumptionSet& assumptions,
    const PlotPipelineOptions& options) {
    if (requests.empty())
        return parametricFailure(PlotPipelineStatus::EmptyRequest);
    if (cancelled(options))
        return parametricFailure(PlotPipelineStatus::Cancelled);

    std::vector<PlotRequest> optionRequests;
    optionRequests.reserve(requests.size());
    for (const auto& request : requests)
        optionRequests.push_back(PlotRequest{
            request.xExpression, request.parameter, request.lower, request.upper, request.options});
    const auto requestOptions = mergedPlotRequestOptions(optionRequests);
    if (!requestOptions || requestOptions->plotRange)
        return parametricFailure(PlotPipelineStatus::InvalidOptions);

    std::vector<ParametricCurveRequest> effectiveRequests = requests;
    std::vector<std::optional<ParametricPeriodReduction>> periodReductions;
    periodReductions.reserve(effectiveRequests.size());
    for (auto& request : effectiveRequests)
        periodReductions.push_back(reduceParametricCurvePeriod(
            request, builtins, mathematics, request.options.anglesOr(angles), assumptions));

    PlotCoordinatePrecision precision;
    for (const auto& request : effectiveRequests) {
        precision.include(request.lower, builtins);
        precision.include(request.upper, builtins);
        precision.include(request.xExpression, builtins);
        precision.include(request.yExpression, builtins);
    }
    const auto precisionBits = precision.bits(options.coarseSampling.precisionBits);
    std::vector<PlotAnalysis> xAnalyses;
    std::vector<PlotAnalysis> yAnalyses;
    std::vector<std::pair<PlotProgram, PlotProgram>> programs;
    std::vector<std::optional<PlotProgram>> sharedPrograms;
    std::vector<std::optional<ExactCurveGeometry>> exactGeometries;
    std::vector<std::optional<ExactCurveRange2D>> exactRanges;
    std::vector<SampledCurve2D> coarseCurves;
    std::vector<CurveRangeEstimate1D> xRanges;
    std::vector<CurveRangeEstimate1D> yRanges;
    xAnalyses.reserve(requests.size());
    yAnalyses.reserve(requests.size());
    programs.reserve(requests.size());
    sharedPrograms.reserve(requests.size());
    exactGeometries.reserve(requests.size());
    exactRanges.reserve(requests.size());
    coarseCurves.reserve(requests.size());

    for (std::size_t i = 0; i < effectiveRequests.size(); ++i) {
        if (cancelled(options))
            return parametricFailure(PlotPipelineStatus::Cancelled, i);
        const auto& request = effectiveRequests[i];
        const auto curveAngles = request.options.anglesOr(angles);
        PlotRequest xr{request.xExpression, request.parameter, request.lower, request.upper, request.options};
        PlotRequest yr{request.yExpression, request.parameter, request.lower, request.upper, request.options};
        xAnalyses.push_back(analyzePlotRequest(xr, builtins, mathematics, curveAngles, infinitySymbol, assumptions));
        yAnalyses.push_back(analyzePlotRequest(yr, builtins, mathematics, curveAngles, infinitySymbol, assumptions));
        if (xAnalyses.back().samplingSafety != PlotSamplingSafety::Safe
            || yAnalyses.back().samplingSafety != PlotSamplingSafety::Safe)
            return parametricFailure(PlotPipelineStatus::UnsafeDiscontinuity, i);

        auto evaluationExpression = [&](expression::Expr expression, const PlotAnalysis& analysis) {
            if (analysis.domain.coverage == PlotDomainCoverage::Complete) {
                simplification::SimplificationContext context{builtins, mathematics, curveAngles, assumptions};
                context.assumeExpressionsDefined = true;
                expression = simplification::Simplifier{}.simplify(expression, context);
            }
            return expression;
        };
        const auto xExpression = evaluationExpression(request.xExpression, xAnalyses.back());
        const auto yExpression = evaluationExpression(request.yExpression, yAnalyses.back());
        auto xp = compilePlotProgram(xExpression, request.parameter, builtins, mathematics);
        auto yp = compilePlotProgram(yExpression, request.parameter, builtins, mathematics);
        if (!xp || !yp)
            return parametricFailure(PlotPipelineStatus::CompileFailed, i);
        programs.emplace_back(std::move(*xp.program), std::move(*yp.program));
        // 巨大な式で共有IRがresource capを超えた場合は従来の別評価へ戻す。
        auto shared = compileParametricPlotProgram(
            xExpression, yExpression, request.parameter, builtins, mathematics);
        sharedPrograms.push_back(shared ? std::move(shared.program) : std::nullopt);

        const auto domain = intersectParametricDomains(
            xAnalyses.back().domain, yAnalyses.back().domain, xr,
            builtins, mathematics, curveAngles, precisionBits);
        if (!domain)
            return parametricFailure(PlotPipelineStatus::DomainIntersectionFailed, i);
        auto exactGeometry = recognizeExactParametricGeometry(
            request, builtins, mathematics, curveAngles, assumptions);
        const bool exactGeometryApplicable = exactGeometry
            && domain->intervals.size() == 1
            && domain->intervals.front().lowerInclusion == PlotEndpointInclusion::Closed
            && domain->intervals.front().upperInclusion == PlotEndpointInclusion::Closed;
        const ExactCurveGeometry* exactGeometryForSampling =
            exactGeometryApplicable && !options.forceSampledGeometry
                ? &*exactGeometry : nullptr;
        auto coarseOptions = samplingDensityOptions(
            options.coarseSampling, request.options,
            options.forceSampledGeometry || !exactGeometryApplicable);
        coarseOptions.precisionBits = precisionBits;
        coarseOptions.forcePolylineGeometry = options.forceSampledGeometry;
        const auto sampled = coarseSampleParametricPlot(
            request, *domain, programs.back().first, programs.back().second,
            builtins, mathematics, curveAngles, coarseOptions, exactGeometryForSampling,
            sharedPrograms.back() ? &*sharedPrograms.back() : nullptr);
        if (cancelled(options))
            return parametricFailure(PlotPipelineStatus::Cancelled, i);
        std::optional<ExactCurveRange2D> exactRange;
        if (exactGeometryApplicable) {
            exactRange = estimateExactCurveRange(
                *exactGeometry, request, builtins, mathematics, curveAngles, assumptions,
                precisionBits, options.rangeEstimator);
        }
        exactGeometries.push_back(std::move(exactGeometry));
        exactRanges.push_back(exactRange);
        if (!sampled)
            return parametricFailure(PlotPipelineStatus::SamplingFailed, i);
        coarseCurves.push_back(*sampled.curve);
        if (exactRange) {
            xRanges.push_back(exactRange->x);
            yRanges.push_back(exactRange->y);
        }
        else {
            const auto xrng = estimateAnalyzedCurveCoordinateRange(
                xAnalyses.back(), coarseCurves.back(), CurveCoordinate2D::X,
                options.rangeEstimator);
            const auto yrng = estimateAnalyzedCurveCoordinateRange(
                yAnalyses.back(), coarseCurves.back(), CurveCoordinate2D::Y,
                options.rangeEstimator);
            if (!xrng || !yrng)
                return parametricFailure(PlotPipelineStatus::RangeEstimationFailed, i);
            xRanges.push_back(*xrng);
            yRanges.push_back(*yrng);
        }
    }

    std::size_t largestPower = 3;
    for (std::size_t i = 0; i < programs.size(); ++i) {
        largestPower = std::max(largestPower, flatRangePower(programs[i].first, xRanges[i]));
        largestPower = std::max(largestPower, flatRangePower(programs[i].second, yRanges[i]));
    }
    if (const auto needed = precision.bits(precisionBits, largestPower); needed > precisionBits) {
        auto retry = options;
        retry.coarseSampling.precisionBits = needed;
        return buildParametricPlotPipeline(requests, builtins, mathematics, angles, infinitySymbol, assumptions, retry);
    }
    const auto xRange = combineCurveRangeEstimates(xRanges, precisionBits, options.rangeEstimator);
    const auto yRange = combineCurveRangeEstimates(yRanges, precisionBits, options.rangeEstimator);
    if (!xRange || !yRange)
        return parametricFailure(PlotPipelineStatus::RangeEstimationFailed);
    const CurveViewRange2D automaticRange{*xRange, *yRange};
    // Parametric GUIでは曲線のparameter domainと画面上の2D view rangeを分離する。
    // Automatic rangeは従来どおり計算して解析結果として保持できる一方，override指定時は
    // adaptive refinementの物理誤差尺度を現在viewportへ合わせる。
    CurveViewRange2D range = options.parametricViewRangeOverride.value_or(automaticRange);

    PlotViewportMm viewport = options.viewport;
    if (requestOptions->aspectRatio) {
        const auto owner = std::find_if(optionRequests.begin(), optionRequests.end(),
            [](const PlotRequest& request) { return request.options.aspectRatio.has_value(); });
        const auto ratioValue = finiteConstantValue(
            *requestOptions->aspectRatio, *owner, builtins, mathematics, owner->options.anglesOr(angles),
            precisionBits);
        if (!ratioValue)
            return parametricFailure(PlotPipelineStatus::InvalidOptions);
        const double ratio = bigFloatToDouble(*ratioValue);
        if (!(ratio > 0.0) || !std::isfinite(ratio))
            return parametricFailure(PlotPipelineStatus::InvalidOptions);
        viewport.heightMm = viewport.widthMm * ratio;
    }

    const auto transform = makePlotViewTransform(range, precisionBits, viewport);
    if (!transform)
        return parametricFailure(PlotPipelineStatus::ViewTransformFailed);

    std::vector<SampledCurve2D> refinedCurves;
    refinedCurves.reserve(coarseCurves.size());
    for (std::size_t i = 0; i < coarseCurves.size(); ++i) {
        if (cancelled(options))
            return parametricFailure(PlotPipelineStatus::Cancelled, i);
        const bool densityApplies = std::any_of(
            coarseCurves[i].segments.begin(), coarseCurves[i].segments.end(),
            [](const auto& segment) {
                return segment.geometryKind == PlotSegmentGeometryKind::Polyline;
            });
        const auto adaptiveOptions = adaptiveDensityOptions(
            options.adaptiveSampling, effectiveRequests[i].options, densityApplies);
        const auto refined = refineParametricPlotSamples(
            programs[i].first, programs[i].second, coarseCurves[i], *transform,
            effectiveRequests[i].options.anglesOr(angles), adaptiveOptions,
            sharedPrograms[i] ? &*sharedPrograms[i] : nullptr,
            options.cancellation);
        if (cancelled(options) || refined.status == AdaptiveSamplingStatus::Cancelled)
            return parametricFailure(PlotPipelineStatus::Cancelled, i);
        if (refined.status == AdaptiveSamplingStatus::ResourceLimit)
            return parametricFailure(PlotPipelineStatus::AdaptiveSamplingResourceLimit, i);
        if (!refined)
            return parametricFailure(PlotPipelineStatus::AdaptiveSamplingFailed, i);
        if (plotProfileEnabled()) {
            std::size_t vertices = 0;
            for (const auto& part : refined.curve->segments)
                vertices += part.samples.size();
            std::fprintf(stderr, "parametric profile: adaptive_coordinate_evaluations=%zu extrema=%zu vertices=%zu\n",
                refined.statistics.evaluations, refined.statistics.localExtrema, vertices);
        }
        refinedCurves.push_back(*refined.curve);
    }

    const auto plotScene = buildPlotScene(refinedCurves);
    if (!plotScene)
        return parametricFailure(PlotPipelineStatus::SceneBuildFailed);

    PlotAxisLayoutOptions axisOptions = options.axisLayout;
    PlotGraphicsLoweringOptions loweringOptions = options.graphicsLowering;
    if (requestOptions->ticks && !*requestOptions->ticks) {
        axisOptions.generateMajorTicks = false;
        loweringOptions.showMajorTicks = false;
        loweringOptions.showMajorTickLabels = false;
    }
    const auto axes = layoutPlotAxes(*transform, axisOptions);
    if (!axes)
        return parametricFailure(PlotPipelineStatus::AxisLayoutFailed);
    const auto graphicsScene = lowerPlotToGraphics(
        *plotScene.scene, *axes.layout, *transform, loweringOptions);
    if (!graphicsScene)
        return parametricFailure(PlotPipelineStatus::GraphicsLoweringFailed);

    ParametricPlotPipelineResult result;
    result.status = PlotPipelineStatus::Success;
    result.output = ParametricPlotPipelineOutput{
        std::move(xAnalyses), std::move(yAnalyses), std::move(programs),
        std::move(periodReductions), std::move(exactGeometries), std::move(exactRanges),
        std::move(refinedCurves), std::move(range),
        *transform, *axes.layout, *plotScene.scene, *graphicsScene.scene};
    return result;
}

ParametricPlotPipelineResult buildParametricPlotPipeline(
    const ParametricPlotRequestSet& request,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const expression::Symbol& infinitySymbol,
    const mathematics::AssumptionSet& assumptions,
    const PlotPipelineOptions& options) {
    return buildParametricPlotPipeline(
        splitParametricPlotRequests(request), builtins, mathematics, angles,
        infinitySymbol, assumptions, options);
}

ParametricPlotPipelineResult buildParametricPlotPipeline(
    const ParametricCurveRequest& request,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const expression::Symbol& infinitySymbol,
    const mathematics::AssumptionSet& assumptions,
    const PlotPipelineOptions& options) {
    return buildParametricPlotPipeline(
        std::vector<ParametricCurveRequest>{request}, builtins, mathematics, angles,
        infinitySymbol, assumptions, options);
}

ParametricPlotSvgPipelineResult renderParametricPlotSvg(
    const std::vector<ParametricCurveRequest>& requests,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const expression::Symbol& infinitySymbol,
    const mathematics::AssumptionSet& assumptions,
    const PlotPipelineOptions& options) {
    auto built = buildParametricPlotPipeline(
        requests, builtins, mathematics, angles, infinitySymbol, assumptions, options);
    ParametricPlotSvgPipelineResult result;
    result.status = built.status;
    result.failedCurveIndex = built.failedCurveIndex;
    if (!built)
        return result;
    auto svg = graphics::renderGraphics(built.output->graphicsScene, graphics::GraphicsFormat::Svg);
    if (!svg || !svg.data) {
        result.status = PlotPipelineStatus::SvgRenderFailed;
        return result;
    }
    result.status = PlotPipelineStatus::Success;
    result.svg = std::move(svg.data);
    result.output = std::move(built.output);
    return result;
}

ParametricPlotSvgPipelineResult renderParametricPlotSvg(
    const ParametricPlotRequestSet& request,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const expression::Symbol& infinitySymbol,
    const mathematics::AssumptionSet& assumptions,
    const PlotPipelineOptions& options) {
    return renderParametricPlotSvg(
        splitParametricPlotRequests(request), builtins, mathematics, angles,
        infinitySymbol, assumptions, options);
}

ParametricPlotSvgPipelineResult renderParametricPlotSvg(
    const ParametricCurveRequest& request,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles,
    const expression::Symbol& infinitySymbol,
    const mathematics::AssumptionSet& assumptions,
    const PlotPipelineOptions& options) {
    return renderParametricPlotSvg(
        std::vector<ParametricCurveRequest>{request}, builtins, mathematics, angles,
        infinitySymbol, assumptions, options);
}

} // namespace mmcal::plot
