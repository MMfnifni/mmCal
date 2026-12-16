#include "circle_constraint_solver_tests.hpp"

#include "engine/circle_constraint_solver.hpp"
#include "geometry/primitive_circle_constraint_ir.hpp"
#include "kernel/kernel_session.hpp"
#include "plot/plot_program.hpp"
#include "test_framework.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <limits>
#include <numbers>
#include <string>
#include <string_view>
#include <vector>

namespace mmcal::tests {
namespace {

using namespace engine;

[[nodiscard]] bool near(double actual, double expected, double tolerance = 2e-5) {
    return std::abs(actual - expected) <= tolerance;
}

[[nodiscard]] bool containsCircle(
    const NumericCircleSolveResult& result,
    double centerX,
    double centerY,
    double radius,
    double tolerance = 2e-5) {
    return std::any_of(result.candidates.begin(), result.candidates.end(),
        [&](const NumericCircleCandidate& candidate) {
            return near(candidate.centerX, centerX, tolerance)
                && near(candidate.centerY, centerY, tolerance)
                && near(candidate.radius, radius, tolerance)
                && candidate.maximumResidual <= 2e-7;
        });
}

[[nodiscard]] bool sameCircles(
    const NumericCircleSolveResult& first,
    const NumericCircleSolveResult& second,
    double tolerance = 2e-8) {
    if (first.candidates.size() != second.candidates.size())
        return false;
    return std::all_of(first.candidates.begin(), first.candidates.end(),
        [&](const NumericCircleCandidate& candidate) {
            return containsCircle(second,
                candidate.centerX, candidate.centerY, candidate.radius, tolerance);
        });
}

} // namespace

void runCircleConstraintSolverTests(TestRunner& tests) {
    const CircleConstraintSearchBounds broadBounds{-15.0, 15.0, -15.0, 25.0};
    NumericCircleSolveOptions options;
    options.timeBudget = std::chrono::milliseconds{400};
    options.seedsPerBranch = 72;

    {
        using Kind = geometry::PrimitiveCircleConstraintKind;
        using Combination = geometry::PrimitiveCircleConstraintCombination;
        struct SemanticCase final {
            std::array<Kind, 3> kinds;
            Combination combination;
            std::size_t branches;
        };
        const std::array<SemanticCase, 20> cases{{
            {{{Kind::Point, Kind::Point, Kind::Point}}, Combination::PPP, 1},
            {{{Kind::Point, Kind::Point, Kind::Line}}, Combination::PPL, 2},
            {{{Kind::Point, Kind::Point, Kind::Circle}}, Combination::PPC, 2},
            {{{Kind::Point, Kind::Point, Kind::Radius}}, Combination::PPR, 1},
            {{{Kind::Point, Kind::Line, Kind::Line}}, Combination::PLL, 4},
            {{{Kind::Point, Kind::Line, Kind::Circle}}, Combination::PLC, 4},
            {{{Kind::Point, Kind::Line, Kind::Radius}}, Combination::PLR, 2},
            {{{Kind::Point, Kind::Circle, Kind::Circle}}, Combination::PCC, 4},
            {{{Kind::Point, Kind::Circle, Kind::Radius}}, Combination::PCR, 2},
            {{{Kind::Point, Kind::Radius, Kind::Radius}}, Combination::PRR, 1},
            {{{Kind::Line, Kind::Line, Kind::Line}}, Combination::LLL, 8},
            {{{Kind::Line, Kind::Line, Kind::Circle}}, Combination::LLC, 8},
            {{{Kind::Line, Kind::Line, Kind::Radius}}, Combination::LLR, 4},
            {{{Kind::Line, Kind::Circle, Kind::Circle}}, Combination::LCC, 8},
            {{{Kind::Line, Kind::Circle, Kind::Radius}}, Combination::LCR, 4},
            {{{Kind::Line, Kind::Radius, Kind::Radius}}, Combination::LRR, 2},
            {{{Kind::Circle, Kind::Circle, Kind::Circle}}, Combination::CCC, 8},
            {{{Kind::Circle, Kind::Circle, Kind::Radius}}, Combination::CCR, 4},
            {{{Kind::Circle, Kind::Radius, Kind::Radius}}, Combination::CRR, 2},
            {{{Kind::Radius, Kind::Radius, Kind::Radius}}, Combination::RRR, 1},
        }};
        bool completeMatrix = true;
        for (const SemanticCase& semanticCase : cases) {
            std::array<std::size_t, 3> permutation{0, 1, 2};
            do {
                const std::array<Kind, 3> ordered{
                    semanticCase.kinds[permutation[0]],
                    semanticCase.kinds[permutation[1]],
                    semanticCase.kinds[permutation[2]]};
                const auto semantics = geometry::primitiveCircleConstraintSemantics(ordered);
                completeMatrix = completeMatrix
                    && semantics.combination == semanticCase.combination
                    && semantics.orientedBranchCount == semanticCase.branches;
            } while (std::next_permutation(permutation.begin(), permutation.end()));
        }
        tests.expect(completeMatrix,
            "Primitive circle semantics cover all 20 P/L/C/R multisets independent of order");
    }

    {
        using IR = geometry::PrimitiveCircleConstraintIR<double>;
        const auto row = [](const IR& constraint, int sign) {
            return geometry::primitiveCircleLinearRow(
                constraint, sign, 0.0, 1.0,
                [](double value, int factor) { return value * static_cast<double>(factor); },
                [](double value) { return -value; },
                [](double lhs, double rhs) { return lhs - rhs; });
        };
        const auto point = row(geometry::PrimitiveCirclePointIR<double>{1.0, 2.0, 5.0}, 0);
        const auto linePositive = row(
            geometry::PrimitiveCircleLineIR<double>{3.0, 4.0, 5.0, 5.0, 25.0}, 1);
        const auto lineNegative = row(
            geometry::PrimitiveCircleLineIR<double>{3.0, 4.0, 5.0, 5.0, 25.0}, -1);
        const auto circlePositive = row(
            geometry::PrimitiveCircleCircleIR<double>{1.0, 2.0, 3.0, 9.0, 5.0}, 1);
        const auto circleNegative = row(
            geometry::PrimitiveCircleCircleIR<double>{1.0, 2.0, 3.0, 9.0, 5.0}, -1);
        const auto radius = row(geometry::PrimitiveCircleRadiusIR<double>{7.0}, 0);
        tests.expect(point && point->coefficient == std::array<double, 4>{-2.0, -4.0, 0.0, 1.0}
                && point->rhs == -5.0
                && linePositive
                && linePositive->coefficient == std::array<double, 4>{3.0, 4.0, -5.0, 0.0}
                && linePositive->rhs == -5.0
                && lineNegative
                && lineNegative->coefficient == std::array<double, 4>{3.0, 4.0, 5.0, 0.0}
                && circlePositive
                && circlePositive->coefficient == std::array<double, 4>{-2.0, -4.0, -6.0, 1.0}
                && circlePositive->rhs == 4.0
                && circleNegative
                && circleNegative->coefficient == std::array<double, 4>{-2.0, -4.0, 6.0, 1.0}
                && radius
                && radius->coefficient == std::array<double, 4>{0.0, 0.0, 1.0, 0.0}
                && radius->rhs == 7.0,
            "Primitive circle IR emits the shared H/K/R/Q rows for Point/Line/Circle/Radius");
    }

    {
        const double norm = std::hypot(0.5, 1.0);
        std::vector<NumericCircleConstraint> constraints;
        constraints.emplace_back(NumericCirclePointConstraint{0.0, 0.0});
        constraints.emplace_back(NumericCirclePointConstraint{2.0, 0.0});
        constraints.emplace_back(
            NumericCircleLineConstraint{0.5 / norm, 1.0 / norm, 2.0 / norm});
        const NumericCircleSolveResult result =
            solveNumericCircleConstraints(constraints, broadBounds, options);
        const double lowerY = 10.0 - 2.0 * std::sqrt(30.0);
        const double upperY = 10.0 + 2.0 * std::sqrt(30.0);
        tests.expect(result.status == NumericCircleSolveStatus::Success,
            "Circle solver accepts two Point constraints and an arbitrary Line");
        tests.expect(containsCircle(result, 1.0, lowerY, std::hypot(1.0, lowerY)),
            "Circle solver finds the lower two-Point/Line solution");
        tests.expect(containsCircle(result, 1.0, upperY, std::hypot(1.0, upperY)),
            "Circle solver finds the upper two-Point/Line solution");
        tests.expect(result.complete && !result.searchBudgetExhausted
                && result.exploredFamilies == 2,
            "Circle solver analytically exhausts both oriented Line families");

        std::array<std::size_t, 3> order{0, 1, 2};
        bool permutationInvariant = true;
        do {
            std::vector<NumericCircleConstraint> permuted;
            for (const std::size_t index : order)
                permuted.push_back(constraints[index]);
            const auto permutedResult =
                solveNumericCircleConstraints(permuted, broadBounds, options);
            permutationInvariant = permutationInvariant && permutedResult.complete
                && sameCircles(result, permutedResult);
        } while (std::next_permutation(order.begin(), order.end()));
        tests.expect(permutationInvariant,
            "Circle solver result is invariant under constraint permutation");
    }

    {
        std::vector<NumericCircleConstraint> constraints;
        constraints.emplace_back(NumericCirclePointConstraint{3.0, 4.0});
        constraints.emplace_back(NumericCircleLineConstraint{0.0, 1.0, 0.0});
        constraints.emplace_back(NumericCircleLineConstraint{1.0, 0.0, 0.0});
        const NumericCircleSolveResult result = solveNumericCircleConstraints(
            constraints, {-10.0, 10.0, -10.0, 10.0}, options);
        tests.expect(result.status == NumericCircleSolveStatus::Success
                && result.candidates.size() >= 2,
            "Circle solver handles a Point with two non-special-case Lines");
        tests.expect(std::all_of(result.candidates.begin(), result.candidates.end(),
                [](const NumericCircleCandidate& candidate) {
                    return candidate.maximumResidual <= 2e-7;
                }),
            "Circle solver revalidates every Point/Line candidate");
    }

    {
        // Unit circles tangent to y=0 and a radius-3 support circle have four external and four internally enclosed solutions.
        std::vector<NumericCircleConstraint> constraints;
        constraints.emplace_back(NumericCircleCircleConstraint{0.0, 0.0, 3.0});
        constraints.emplace_back(NumericCircleLineConstraint{0.0, 1.0, 0.0});
        constraints.emplace_back(NumericCircleRadiusConstraint{1.0});
        const auto result = solveNumericCircleConstraints(
            constraints, {-6.0, 6.0, -6.0, 6.0}, options);
        const auto external = std::count_if(result.candidates.begin(), result.candidates.end(),
            [](const NumericCircleCandidate& candidate) {
                return candidate.contacts[0].family
                    == NumericCircleContactFamily::CircleExternal;
            });
        const auto internal = std::count_if(result.candidates.begin(), result.candidates.end(),
            [](const NumericCircleCandidate& candidate) {
                return candidate.contacts[0].family
                    == NumericCircleContactFamily::CircleEnclosedBySupport;
            });
        tests.expect(result.status == NumericCircleSolveStatus::Success
                && result.complete && result.candidates.size() == 8,
            "Circle solver enumerates every Circle/Line/Radius tangent family");
        tests.expect(external == 4 && internal == 4,
            "Circle solver preserves external and enclosed Circle qualifiers");
    }

    {
        std::vector<NumericCircleConstraint> constraints;
        constraints.emplace_back(NumericCircleCircleConstraint{0.0, 0.0, 1.0, 1});
        constraints.emplace_back(NumericCircleLineConstraint{0.0, 1.0, -1.0});
        constraints.emplace_back(NumericCircleLineConstraint{0.0, 1.0, 1.0});
        const auto result = solveNumericCircleConstraints(
            constraints, {-5.0, 5.0, -5.0, 5.0}, options);
        const auto coincident = std::count_if(result.candidates.begin(), result.candidates.end(),
            [](const NumericCircleCandidate& candidate) {
                return std::abs(candidate.centerX) < 1.0e-9
                    && std::abs(candidate.centerY) < 1.0e-9
                    && std::abs(candidate.radius - 1.0) < 1.0e-9;
            });
        tests.expect(result.status == NumericCircleSolveStatus::Success
                && result.complete && result.candidates.size() == 2,
            "Circle solver excludes a support Circle coincident with the candidate itself");
        tests.expect(coincident == 0,
            "Circle solver does not emit the identical support Circle as a tangent solution");
    }

    {
        // Two distinct roots only about 1.8e-5 apart were previously merged by the scale*2e-6 deduplication radius.
        // The radius is 4e-5 in this display range.
        constexpr double lineY = 2.99999999999;
        std::vector<NumericCircleConstraint> constraints;
        constraints.emplace_back(NumericCircleCircleConstraint{0.0, 0.0, 3.0});
        constraints.emplace_back(NumericCircleLineConstraint{0.0, 1.0, -lineY});
        constraints.emplace_back(NumericCircleRadiusConstraint{1.0});
        const auto result = solveNumericCircleConstraints(
            constraints, {-10.0, 10.0, -10.0, 10.0}, options);
        const auto nearDouble = std::count_if(result.candidates.begin(), result.candidates.end(),
            [](const NumericCircleCandidate& candidate) {
                return candidate.contacts[0].family
                        == NumericCircleContactFamily::CircleExternal
                    && candidate.centerY > 3.999999
                    && std::abs(candidate.centerX) < 1e-4;
            });
        tests.expect(nearDouble == 2,
            "Circle solver does not merge nearby distinct roots with a fixed view-scale tolerance");
    }

    {
        std::vector<NumericCircleConstraint> constraints(3,
            NumericCirclePointConstraint{1.0, 2.0});
        const auto result = solveNumericCircleConstraints(
            constraints, {-10.0, 10.0, -10.0, 10.0}, options);
        tests.expect(result.status == NumericCircleSolveStatus::Success
                && !result.complete && result.degenerateFamilies
                && result.candidates.empty()
                && result.solutionSet == NumericCircleSolutionSetKind::Infinite,
            "Circle solver reports repeated constraints as a degenerate family");
    }

    {
        const CircleConstraintSearchBounds bounds{-10.0, 10.0, -10.0, 10.0};
        const auto solve = [&](std::vector<NumericCircleConstraint> constraints) {
            return solveNumericCircleConstraints(constraints, bounds, options);
        };

        const auto rrrSame = solve({
            NumericCircleRadiusConstraint{1.0},
            NumericCircleRadiusConstraint{1.0},
            NumericCircleRadiusConstraint{1.0}});
        tests.expect(rrrSame.status == NumericCircleSolveStatus::Success
                && rrrSame.solutionSet == NumericCircleSolutionSetKind::Infinite
                && rrrSame.degenerateFamilies,
            "RRR with the same positive radius is an infinite family, not invalid input");

        const auto rrrConflict = solve({
            NumericCircleRadiusConstraint{1.0},
            NumericCircleRadiusConstraint{2.0},
            NumericCircleRadiusConstraint{1.0}});
        tests.expect(rrrConflict.status == NumericCircleSolveStatus::Success
                && rrrConflict.complete
                && rrrConflict.solutionSet == NumericCircleSolutionSetKind::Empty,
            "RRR with different radii is an empty set, not invalid input");

        const auto prrSame = solve({
            NumericCirclePointConstraint{0.0, 0.0},
            NumericCircleRadiusConstraint{1.0},
            NumericCircleRadiusConstraint{1.0}});
        tests.expect(prrSame.status == NumericCircleSolveStatus::Success
                && prrSame.solutionSet == NumericCircleSolutionSetKind::Infinite,
            "PRR with a repeated radius retains the expected one-parameter family");

        const auto prrConflict = solve({
            NumericCirclePointConstraint{0.0, 0.0},
            NumericCircleRadiusConstraint{1.0},
            NumericCircleRadiusConstraint{2.0}});
        tests.expect(prrConflict.status == NumericCircleSolveStatus::Success
                && prrConflict.complete
                && prrConflict.solutionSet == NumericCircleSolutionSetKind::Empty,
            "PRR with contradictory radii is empty");

        const auto lrrSame = solve({
            NumericCircleLineConstraint{0.0, 1.0, 0.0},
            NumericCircleRadiusConstraint{1.0},
            NumericCircleRadiusConstraint{1.0}});
        tests.expect(lrrSame.status == NumericCircleSolveStatus::Success
                && lrrSame.solutionSet == NumericCircleSolutionSetKind::Infinite,
            "LRR with a repeated radius is an infinite family");

        const auto crrSame = solve({
            NumericCircleCircleConstraint{0.0, 0.0, 2.0},
            NumericCircleRadiusConstraint{1.0},
            NumericCircleRadiusConstraint{1.0}});
        tests.expect(crrSame.status == NumericCircleSolveStatus::Success
                && crrSame.solutionSet == NumericCircleSolutionSetKind::Infinite,
            "CRR with a repeated radius is an infinite family");
    }

    {
        const NumericCircleLineConstraint lower{0.0, 1.0, 1.0};
        const NumericCircleLineConstraint upper{0.0, 1.0, -1.0};
        const CircleConstraintSearchBounds bounds{-10.0, 10.0, -10.0, 10.0};

        std::vector<NumericCircleConstraint> throughMidpoint{
            lower, upper, NumericCirclePointConstraint{0.0, 0.0}};
        const auto finite = solveNumericCircleConstraints(throughMidpoint, bounds, options);
        tests.expect(finite.complete && !finite.degenerateFamilies
                && finite.solutionSet == NumericCircleSolutionSetKind::Finite
                && finite.candidates.size() == 2
                && containsCircle(finite, -1.0, 0.0, 1.0, 2e-10)
                && containsCircle(finite, 1.0, 0.0, 1.0, 2e-10),
            "Two parallel lines plus a midpoint produce exactly two circles");

        std::vector<NumericCircleConstraint> pointOnSupport{
            lower, upper, NumericCirclePointConstraint{0.0, -1.0}};
        const auto onePointCircle = solveNumericCircleConstraints(pointOnSupport, bounds, options);
        tests.expect(onePointCircle.complete
                && onePointCircle.solutionSet == NumericCircleSolutionSetKind::Finite
                && onePointCircle.candidates.size() == 1
                && containsCircle(onePointCircle, 0.0, 0.0, 1.0, 2e-10),
            "Two parallel lines plus a point on one support produce one circle");

        std::vector<NumericCircleConstraint> unreachablePoint{
            lower, upper, NumericCirclePointConstraint{0.0, 3.0}};
        const auto noPointCircle = solveNumericCircleConstraints(unreachablePoint, bounds, options);
        tests.expect(noPointCircle.complete
                && noPointCircle.solutionSet == NumericCircleSolutionSetKind::Empty
                && noPointCircle.candidates.empty(),
            "Two parallel lines plus an unreachable point report an empty set");

        std::vector<NumericCircleConstraint> matchingRadius{
            lower, upper, NumericCircleRadiusConstraint{1.0}};
        const auto infinite = solveNumericCircleConstraints(matchingRadius, bounds, options);
        tests.expect(!infinite.complete && infinite.degenerateFamilies
                && infinite.solutionSet == NumericCircleSolutionSetKind::Infinite
                && infinite.candidates.empty(),
            "Two parallel lines plus their half-gap radius report an infinite family");

        std::vector<NumericCircleConstraint> impossibleRadius{
            lower, upper, NumericCircleRadiusConstraint{2.0}};
        const auto empty = solveNumericCircleConstraints(impossibleRadius, bounds, options);
        tests.expect(empty.complete && !empty.degenerateFamilies
                && empty.solutionSet == NumericCircleSolutionSetKind::Empty
                && empty.candidates.empty(),
            "Two parallel lines plus an incompatible radius report an empty set");

        std::vector<NumericCircleConstraint> threeDistinct{
            lower, upper, NumericCircleLineConstraint{0.0, 1.0, -3.0}};
        const auto emptyLines = solveNumericCircleConstraints(threeDistinct, bounds, options);
        tests.expect(emptyLines.complete && !emptyLines.degenerateFamilies
                && emptyLines.solutionSet == NumericCircleSolutionSetKind::Empty
                && emptyLines.candidates.empty(),
            "Three distinct parallel lines report an empty set");

        std::vector<NumericCircleConstraint> crossingLine{
            lower, upper, NumericCircleLineConstraint{1.0, -1.0, 0.0}};
        const auto twoLineCircles = solveNumericCircleConstraints(crossingLine, bounds, options);
        tests.expect(twoLineCircles.complete
                && twoLineCircles.solutionSet == NumericCircleSolutionSetKind::Finite
                && twoLineCircles.candidates.size() == 2
                && containsCircle(twoLineCircles, -std::sqrt(2.0), 0.0, 1.0, 2e-10)
                && containsCircle(twoLineCircles, std::sqrt(2.0), 0.0, 1.0, 2e-10),
            "Two parallel lines plus a crossing line produce two circles");

        std::vector<NumericCircleConstraint> supportCircle{
            lower, upper, NumericCircleCircleConstraint{0.0, 0.0, 0.5}};
        const auto fourCircleTangencies = solveNumericCircleConstraints(
            supportCircle, bounds, options);
        tests.expect(fourCircleTangencies.complete
                && fourCircleTangencies.solutionSet == NumericCircleSolutionSetKind::Finite
                && fourCircleTangencies.candidates.size() == 4
                && containsCircle(fourCircleTangencies, -1.5, 0.0, 1.0, 2e-10)
                && containsCircle(fourCircleTangencies, -0.5, 0.0, 1.0, 2e-10)
                && containsCircle(fourCircleTangencies, 0.5, 0.0, 1.0, 2e-10)
                && containsCircle(fourCircleTangencies, 1.5, 0.0, 1.0, 2e-10),
            "Two parallel lines plus a support circle enumerate external and internal contacts");

        std::vector<NumericCircleConstraint> repeatedLine{lower, upper, upper};
        const auto repeated = solveNumericCircleConstraints(repeatedLine, bounds, options);
        tests.expect(!repeated.complete && repeated.degenerateFamilies
                && repeated.solutionSet == NumericCircleSolutionSetKind::Infinite
                && repeated.candidates.empty(),
            "A repeated member of a parallel-line system reports an infinite family");

        const auto permutationInvariant = [&](const std::vector<NumericCircleConstraint>& source,
                                              const NumericCircleSolveResult& expected) {
            std::array<std::size_t, 3> order{0, 1, 2};
            do {
                std::vector<NumericCircleConstraint> permuted;
                for (const std::size_t index : order)
                    permuted.push_back(source[index]);
                const auto actual = solveNumericCircleConstraints(permuted, bounds, options);
                if (actual.status != expected.status
                    || actual.solutionSet != expected.solutionSet
                    || actual.complete != expected.complete
                    || actual.degenerateFamilies != expected.degenerateFamilies
                    || !sameCircles(actual, expected, 2e-10))
                    return false;
            } while (std::next_permutation(order.begin(), order.end()));
            return true;
        };
        tests.expect(permutationInvariant(throughMidpoint, finite)
                && permutationInvariant(matchingRadius, infinite)
                && permutationInvariant(impossibleRadius, empty)
                && permutationInvariant(threeDistinct, emptyLines)
                && permutationInvariant(supportCircle, fourCircleTangencies),
            "Parallel-line classifications and candidates are invariant under all operand orders");
    }

    {
        constexpr double halfGap = 1.5e-6;
        std::vector<NumericCircleConstraint> constraints;
        constraints.emplace_back(NumericCircleLineConstraint{0.0, 1.0, halfGap});
        constraints.emplace_back(NumericCircleLineConstraint{0.0, 1.0, -halfGap});
        constraints.emplace_back(NumericCirclePointConstraint{0.0, 0.0});
        const auto result = solveNumericCircleConstraints(
            constraints, {-10.0, 10.0, -10.0, 10.0}, options);
        tests.expect(result.complete
                && result.solutionSet == NumericCircleSolutionSetKind::Finite
                && result.candidates.size() == 2
                && containsCircle(result, -halfGap, 0.0, halfGap, 2e-12)
                && containsCircle(result, halfGap, 0.0, halfGap, 2e-12),
            "Primitive solver preserves both roots across a 3e-6 parallel gap");

        constexpr double microscopicHalfGap = 1.5e-18;
        constexpr double lineCoefficientScale = 1.0e-200;
        std::vector<NumericCircleConstraint> rescaled;
        rescaled.emplace_back(NumericCircleLineConstraint{
            0.0, lineCoefficientScale,
            microscopicHalfGap * lineCoefficientScale});
        rescaled.emplace_back(NumericCircleLineConstraint{
            0.0, lineCoefficientScale,
            -microscopicHalfGap * lineCoefficientScale});
        rescaled.emplace_back(NumericCirclePointConstraint{0.0, 0.0});
        const auto microscopic = solveNumericCircleConstraints(
            rescaled, {-1.0e-11, 1.0e-11, -1.0e-11, 1.0e-11}, options);
        tests.expect(microscopic.complete
                && microscopic.solutionSet == NumericCircleSolutionSetKind::Finite
                && microscopic.candidates.size() == 2
                && containsCircle(microscopic,
                    -microscopicHalfGap, 0.0, microscopicHalfGap, 2e-23)
                && containsCircle(microscopic,
                    microscopicHalfGap, 0.0, microscopicHalfGap, 2e-23),
            "Primitive classification is homogeneous under tiny geometry and line scales");
    }

    {
        std::vector<NumericCircleConstraint> constraints;
        constraints.emplace_back(NumericCirclePointConstraint{0.0, 0.0});
        constraints.emplace_back(NumericCirclePointConstraint{1.0, 0.0});
        constraints.emplace_back(NumericCirclePointConstraint{0.0, 1.0});
        const double maximum = std::numeric_limits<double>::max();
        const auto result = solveNumericCircleConstraints(
            constraints, {-maximum, maximum, -1.0, 1.0}, options);
        tests.expect(result.status == NumericCircleSolveStatus::InvalidInput,
            "Circle solver rejects finite endpoints whose viewport span overflows");
    }

    {
        kernel::KernelSession kernel;
        const auto xExpression = kernel.evaluate("x");
        const auto compiled = xExpression.isSymbol()
            ? plot::compilePlotProgram(
                kernel.evaluate("x^2"), xExpression.asSymbol(),
                kernel.builtinRegistry(), kernel.mathRegistry())
            : plot::PlotCompileResult{};
        tests.expect(static_cast<bool>(compiled),
            "Circle solver Formula fixture compiles to PlotProgram");
        if (compiled) {
            std::vector<NumericCircleConstraint> constraints;
            constraints.emplace_back(NumericCircleFormulaConstraint{
                *compiled.program, kernel.angleSemantics()});
            constraints.emplace_back(NumericCircleLineConstraint{0.0, 1.0, -2.0});
            constraints.emplace_back(NumericCircleRadiusConstraint{1.0});
            NumericCircleSolveOptions formulaOptions = options;
            formulaOptions.timeBudget = std::chrono::milliseconds{1200};
            formulaOptions.oneFormulaSamples = 129;
            const auto result = solveNumericCircleConstraints(
                constraints, {-3.0, 3.0, -1.0, 5.0}, formulaOptions);
            tests.expect(result.status == NumericCircleSolveStatus::Success
                    && containsCircle(result, 0.0, 1.0, 1.0, 2e-5),
                "Circle solver reduces one Formula plus primitives to a one-parameter search");
            tests.expect(!result.complete,
                "Arbitrary Formula search does not falsely claim complete enumeration");

            // TT+R using the same Formula support in two Tangent slots.
            // For y=x^2 and r=1, a circle centered at (0,5/4) has distinct contacts at x=+/-sqrt(3)/2.
            // Two Formula constraints sharing a supportIdentity must use independent parameters,
            // and solutions whose contacts collapse to the same point must be excluded.
            std::vector<NumericCircleConstraint> repeatedParabola;
            repeatedParabola.emplace_back(NumericCircleFormulaConstraint{
                *compiled.program, kernel.angleSemantics(), 1});
            repeatedParabola.emplace_back(NumericCircleFormulaConstraint{
                *compiled.program, kernel.angleSemantics(), 1});
            repeatedParabola.emplace_back(NumericCircleRadiusConstraint{1.0});
            NumericCircleSolveOptions repeatedParabolaOptions = options;
            repeatedParabolaOptions.timeBudget = std::chrono::milliseconds{3000};
            const auto repeatedParabolaResult = solveNumericCircleConstraints(
                repeatedParabola, {-2.0, 2.0, -0.5, 3.0}, repeatedParabolaOptions);
            const auto repeatedParabolaCircle = std::find_if(
                repeatedParabolaResult.candidates.begin(),
                repeatedParabolaResult.candidates.end(),
                [](const NumericCircleCandidate& candidate) {
                    return std::abs(candidate.centerX) < 2.0e-5
                        && std::abs(candidate.centerY - 1.25) < 2.0e-5
                        && std::abs(candidate.radius - 1.0) < 2.0e-5;
                });
            tests.expect(repeatedParabolaCircle != repeatedParabolaResult.candidates.end(),
                "Repeated Formula tangency finds the distinct-contact parabola circle");
            if (repeatedParabolaCircle != repeatedParabolaResult.candidates.end()) {
                const double firstContact = repeatedParabolaCircle->contacts[0].formulaParameter;
                const double secondContact = repeatedParabolaCircle->contacts[1].formulaParameter;
                tests.expect(std::abs(firstContact - secondContact) > 1.0e-4,
                    "Repeated Formula tangency keeps separate contact parameters");
            }

            std::vector<NumericCircleConstraint> repeatedLine;
            repeatedLine.emplace_back(NumericCircleFormulaConstraint{
                *compiled.program, kernel.angleSemantics()});
            repeatedLine.emplace_back(NumericCircleLineConstraint{0.0, 1.0, -2.0});
            repeatedLine.emplace_back(NumericCircleLineConstraint{0.0, 2.0, -4.0});
            const auto degenerate = solveNumericCircleConstraints(
                repeatedLine, {-3.0, 3.0, -1.0, 5.0}, formulaOptions);
            tests.expect(degenerate.solutionSet == NumericCircleSolutionSetKind::Infinite
                    && degenerate.degenerateFamilies && degenerate.candidates.empty()
                    && !degenerate.searchBudgetExhausted,
                "One Formula plus a repeated primitive validates an infinite rank-deficient family");
        }

        const auto outOfDomain = xExpression.isSymbol()
            ? plot::compilePlotProgram(
                kernel.evaluate("sqrt[x]"), xExpression.asSymbol(),
                kernel.builtinRegistry(), kernel.mathRegistry())
            : plot::PlotCompileResult{};
        tests.expect(static_cast<bool>(outOfDomain),
            "Circle solver out-of-domain Formula fixture compiles to PlotProgram");
        if (outOfDomain) {
            std::vector<NumericCircleConstraint> constraints;
            constraints.emplace_back(NumericCircleFormulaConstraint{
                *outOfDomain.program, kernel.angleSemantics()});
            constraints.emplace_back(NumericCircleLineConstraint{0.0, 1.0, -2.0});
            constraints.emplace_back(NumericCircleLineConstraint{0.0, 1.0, -2.0});
            NumericCircleSolveOptions domainOptions = options;
            domainOptions.timeBudget = std::chrono::milliseconds{1200};
            domainOptions.oneFormulaSamples = 65;
            const auto result = solveNumericCircleConstraints(
                constraints, {-3.0, -1.0, -1.0, 5.0}, domainOptions);
            tests.expect(result.status == NumericCircleSolveStatus::Success
                    && result.solutionSet == NumericCircleSolutionSetKind::Unknown
                    && !result.degenerateFamilies && result.candidates.empty(),
                "Repeated primitives do not invent an infinite family outside the Formula domain");
        }


        const auto sine = xExpression.isSymbol()
            ? plot::compilePlotProgram(
                kernel.evaluate("sin[x]"), xExpression.asSymbol(),
                kernel.builtinRegistry(), kernel.mathRegistry())
            : plot::PlotCompileResult{};
        tests.expect(static_cast<bool>(sine),
            "Circle solver sine-extrema fixture compiles to PlotProgram");
        if (sine) {
            std::vector<NumericCircleConstraint> constraints;
            constraints.emplace_back(NumericCircleFormulaConstraint{
                *sine.program, kernel.angleSemantics()});
            constraints.emplace_back(NumericCircleLineConstraint{0.0, 1.0, 1.0});
            constraints.emplace_back(NumericCircleLineConstraint{0.0, 1.0, -1.0});
            NumericCircleSolveOptions sineOptions = options;
            // Sanitizer builds run substantially slower. Continue checking the production default three-second budget
            // through the Engine execution path.
            sineOptions.timeBudget = std::chrono::milliseconds{30000};
            sineOptions.oneFormulaSamples = 65;
            const auto result = solveNumericCircleConstraints(
                constraints, {-8.0, 8.0, -2.0, 2.0}, sineOptions);
            bool allExtrema = result.candidates.size() == 6;
            for (int index = -3; index <= 2; ++index) {
                const double x = std::numbers::pi_v<double> * (0.5 + index);
                allExtrema = allExtrema && containsCircle(result, x, 0.0, 1.0, 3e-5);
            }
            tests.expect(allExtrema && !result.searchBudgetExhausted,
                "Formula rank drops retain all six sin(x) extrema between parallel lines (got "
                    + std::to_string(result.candidates.size())
                    + ", exhausted=" + (result.searchBudgetExhausted ? "true" : "false") + ")");
        }

        const auto translated = xExpression.isSymbol()
            ? plot::compilePlotProgram(
                kernel.evaluate("(x-1000000000)^2+1000000000"), xExpression.asSymbol(),
                kernel.builtinRegistry(), kernel.mathRegistry())
            : plot::PlotCompileResult{};
        tests.expect(static_cast<bool>(translated),
            "Circle solver translated Formula fixture compiles to PlotProgram");
        if (translated) {
            std::vector<NumericCircleConstraint> constraints;
            constraints.emplace_back(NumericCircleFormulaConstraint{
                *translated.program, kernel.angleSemantics()});
            constraints.emplace_back(NumericCircleLineConstraint{
                0.0, 1.0, -1000000002.0});
            constraints.emplace_back(NumericCircleRadiusConstraint{1.0});
            NumericCircleSolveOptions translatedOptions = options;
            translatedOptions.timeBudget = std::chrono::milliseconds{1200};
            translatedOptions.oneFormulaSamples = 129;
            const auto result = solveNumericCircleConstraints(
                constraints,
                {999999997.0, 1000000003.0, 999999999.0, 1000000005.0},
                translatedOptions);
            tests.expect(containsCircle(
                    result, 1000000000.0, 1000000001.0, 1.0, 2e-5),
                "One-Formula reduction is invariant under a large coordinate translation");
        }

        const auto cubic = xExpression.isSymbol()
            ? plot::compilePlotProgram(
                kernel.evaluate("x^3+2x^2-x-5"), xExpression.asSymbol(),
                kernel.builtinRegistry(), kernel.mathRegistry())
            : plot::PlotCompileResult{};
        tests.expect(static_cast<bool>(cubic),
            "Circle solver cubic regression fixture compiles to PlotProgram");
        if (cubic) {
            std::vector<NumericCircleConstraint> constraints;
            constraints.emplace_back(NumericCircleFormulaConstraint{
                *cubic.program, kernel.angleSemantics()});
            constraints.emplace_back(NumericCircleCircleConstraint{
                -0.856024507201353,
                1.54314713924327,
                std::sqrt(14678200676253.0 / 2000000000000.0)});
            constraints.emplace_back(NumericCircleRadiusConstraint{1.0});
            NumericCircleSolveOptions cubicOptions = options;
            cubicOptions.timeBudget = std::chrono::milliseconds{3000};
            cubicOptions.oneFormulaSamples = 257;
            const auto result = solveNumericCircleConstraints(
                constraints,
                {-12.136591, 7.8634094, -8.7254232, 7.1016296},
                cubicOptions);
            const auto external = std::count_if(result.candidates.begin(), result.candidates.end(),
                [](const NumericCircleCandidate& candidate) {
                    return candidate.contacts[1].family
                        == NumericCircleContactFamily::CircleExternal;
                });
            const auto internal = std::count_if(result.candidates.begin(), result.candidates.end(),
                [](const NumericCircleCandidate& candidate) {
                    return candidate.contacts[1].family
                        == NumericCircleContactFamily::CircleEnclosedBySupport;
                });
            tests.expect(result.candidates.size() == 8 && external == 6 && internal == 2,
                "Cubic/Circle/Radius regression returns 6 external + 2 internal candidates (got "
                    + std::to_string(result.candidates.size()) + ")");

            std::vector<NumericCircleConstraint> mixedConstraints;
            mixedConstraints.emplace_back(NumericCircleFormulaConstraint{
                *cubic.program, kernel.angleSemantics()});
            mixedConstraints.emplace_back(NumericCircleLineConstraint{-0.5, 1.0, -5.0});
            mixedConstraints.emplace_back(NumericCircleCircleConstraint{
                -0.856024507201353,
                1.54314713924327,
                std::sqrt(14678200676253.0 / 2000000000000.0)});
            NumericCircleSolveOptions mixedOptions = cubicOptions;
            mixedOptions.oneFormulaSamples = 513;
            const auto mixed = solveNumericCircleConstraints(
                mixedConstraints,
                {-13.666049, 9.8633628, -10.708436, 7.9116256},
                mixedOptions);
            tests.expect(mixed.candidates.size() == 7,
                "Cubic/Line/Circle mixed regression retains all seven validated candidates (got "
                    + std::to_string(mixed.candidates.size()) + ")");
        }
    }

    {
        evaluation::EvaluationCancellationToken cancellation;
        cancellation.requestCancellation();
        NumericCircleSolveOptions cancelledOptions = options;
        cancelledOptions.cancellation = &cancellation;
        std::vector<NumericCircleConstraint> constraints;
        constraints.emplace_back(NumericCirclePointConstraint{0.0, 0.0});
        constraints.emplace_back(NumericCirclePointConstraint{2.0, 0.0});
        constraints.emplace_back(NumericCircleRadiusConstraint{1.0});
        const NumericCircleSolveResult result = solveNumericCircleConstraints(
            constraints, broadBounds, cancelledOptions);
        tests.expect(result.status == NumericCircleSolveStatus::Cancelled,
            "Circle solver observes cancellation before seed search");
    }
}

} // namespace mmcal::tests

#ifdef MMCAL_CIRCLE_SOLVER_STANDALONE
int main() {
    mmcal::tests::TestRunner tests;
    mmcal::tests::runCircleConstraintSolverTests(tests);
    return tests.result();
}
#endif
