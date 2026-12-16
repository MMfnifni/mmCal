#include "geometry_session_tests.hpp"

#include "geometry/geometry_session.hpp"
#include "formatting/expr_formatter.hpp"
#include "kernel/kernel_session.hpp"
#include "numeric/big_int.hpp"
#include "numeric/rational.hpp"
#include "test_framework.hpp"

#include <variant>

namespace mmcal::tests {
namespace {

using geometry::ExactCircle2D;
using geometry::ExactLine2D;
using geometry::ExactPoint2D;
using geometry::GeometryEvaluationStatus;
using geometry::GeometryMutationStatus;
using numeric::BigInt;
using numeric::Rational;

[[nodiscard]] Rational rational(const expression::Expr& expression) {
    return expression.asNumber().asReal().toRational();
}

} // namespace

void runGeometrySessionTests(TestRunner& tests) {
    kernel::KernelSession kernel;
    geometry::GeometrySession session{
        kernel.builtinRegistry(), kernel.mathRegistry(), kernel.angleSemantics()};

    {
        const auto result = session.addFreePoint(
            1,
            Rational{BigInt{1}, BigInt{3}},
            Rational{BigInt{2}, BigInt{5}});
        tests.expect(static_cast<bool>(result), "Geometry free point accepts exact Rational coordinates");
        const auto* object = session.find(1);
        const auto* point = object && object->evaluation.value
            ? std::get_if<ExactPoint2D>(&*object->evaluation.value) : nullptr;
        tests.expect(point != nullptr, "Geometry free point produces an exact point value");
        if (point) {
            tests.expect(rational(point->x) == Rational{BigInt{1}, BigInt{3}},
                "Geometry free point preserves exact Rational x");
            tests.expect(rational(point->y) == Rational{BigInt{2}, BigInt{5}},
                "Geometry free point preserves exact Rational y");
        }
    }

    {
        const auto root = geometry::canonicalQuadraticSurdSquareRootExpression(
            kernel.parseExpression("9-4sqrt[2]"),
            kernel.builtinRegistry(), kernel.mathRegistry());
        tests.expect(root.has_value()
                && formatting::formatExpr(*root) == "-1+2sqrt[2]",
            "Geometry quadratic-surd sqrt canonicalizes exact same-field squares");
    }

    {
        geometry::GeometrySession rootSession{
            kernel.builtinRegistry(), kernel.mathRegistry(), kernel.angleSemantics()};
        // Root indices follow ascending real values even when the leading coefficient is negative.
        const auto right = rootSession.addFreePoint(
            101, kernel.parseExpression("root[{15/4,0,-1},2]"),
            kernel.parseExpression("15/4"));
        const auto center = rootSession.addFreePoint(
            102, kernel.parseExpression("0"), kernel.parseExpression("17/4"));
        const auto* rightObject = rootSession.find(101);
        const auto* centerObject = rootSession.find(102);
        const auto* rightPoint = rightObject && rightObject->evaluation.value
            ? std::get_if<ExactPoint2D>(&*rightObject->evaluation.value) : nullptr;
        const auto* centerPoint = centerObject && centerObject->evaluation.value
            ? std::get_if<ExactPoint2D>(&*centerObject->evaluation.value) : nullptr;
        tests.expect(static_cast<bool>(right) && static_cast<bool>(center)
                && rightPoint && centerPoint,
            "Geometry accepts a quadratic Root with negative leading coefficient");
        if (rightPoint && centerPoint) {
            const auto line = rootSession.lineThroughPoints(*rightPoint, *centerPoint);
            const auto* result = line.candidates.size() == 1
                ? std::get_if<ExactLine2D>(&line.candidates.front()) : nullptr;
            tests.expect(line.status == geometry::GeometryQueryStatus::Success && result
                    && formatting::formatExpr(result->second.y)
                        == "17/4-1/15sqrt[15]",
                "Geometry respects quadratic Root index 2 in an exact two-point line");
        }
    }

    {
        auto result = session.addFreePoint(
            2,
            kernel.parseExpression("2/3"),
            kernel.parseExpression("sqrt[2]"));
        tests.expect(static_cast<bool>(result), "Geometry free point accepts exact real expressions");
        result = session.addFreePoint(
            3,
            kernel.parseExpression("x"),
            kernel.parseExpression("0"));
        tests.expect(result.status == GeometryMutationStatus::InvalidScalar,
            "Geometry free point rejects an unproved symbolic coordinate");
    }

    {
        tests.expect(static_cast<bool>(session.addFreePoint(
            10, Rational{BigInt{0}}, Rational{BigInt{0}})),
            "Geometry dependency fixture point A");
        tests.expect(static_cast<bool>(session.addFreePoint(
            11, Rational{BigInt{1}}, Rational{BigInt{1}})),
            "Geometry dependency fixture point B");
        tests.expect(static_cast<bool>(session.addMidpoint(12, 10, 11)),
            "Geometry midpoint construction succeeds");

        const auto* midpointObject = session.find(12);
        const auto* midpoint = midpointObject && midpointObject->evaluation.value
            ? std::get_if<ExactPoint2D>(&*midpointObject->evaluation.value) : nullptr;
        tests.expect(midpoint != nullptr, "Geometry midpoint produces a point value");
        if (midpoint) {
            tests.expect(rational(midpoint->x) == Rational{BigInt{1}, BigInt{2}},
                "Geometry midpoint keeps exact x");
            tests.expect(rational(midpoint->y) == Rational{BigInt{1}, BigInt{2}},
                "Geometry midpoint keeps exact y");
        }

        tests.expect(static_cast<bool>(session.addCircleByCenterPoint(13, 10, 11)),
            "Geometry center-point circle construction succeeds");
        const auto* circleObject = session.find(13);
        const auto* circle = circleObject && circleObject->evaluation.value
            ? std::get_if<ExactCircle2D>(&*circleObject->evaluation.value) : nullptr;
        tests.expect(circle != nullptr, "Geometry circle produces a circle value");
        if (circle)
            tests.expect(rational(circle->radiusSquared) == Rational{BigInt{2}},
                "Geometry circle stores exact radius squared");

        const auto updated = session.updateFreePoint(
            11, Rational{BigInt{2}}, Rational{BigInt{0}});
        tests.expect(static_cast<bool>(updated), "Geometry free point update succeeds");
        tests.expect(updated.changedObjectIds.size() == 3,
            "Geometry free point update propagates to dependent objects");

        midpointObject = session.find(12);
        midpoint = midpointObject && midpointObject->evaluation.value
            ? std::get_if<ExactPoint2D>(&*midpointObject->evaluation.value) : nullptr;
        if (midpoint) {
            tests.expect(rational(midpoint->x) == Rational{BigInt{1}},
                "Geometry dependent midpoint recomputes exact x");
            tests.expect(rational(midpoint->y) == Rational{BigInt{0}},
                "Geometry dependent midpoint recomputes exact y");
        }
        circleObject = session.find(13);
        circle = circleObject && circleObject->evaluation.value
            ? std::get_if<ExactCircle2D>(&*circleObject->evaluation.value) : nullptr;
        if (circle)
            tests.expect(rational(circle->radiusSquared) == Rational{BigInt{4}},
                "Geometry dependent circle recomputes exact radius squared");
    }

    {
        tests.expect(static_cast<bool>(session.addLine(20, 10, 10)),
            "Geometry degenerate line remains a document object");
        const auto* line = session.find(20);
        tests.expect(line && line->evaluation.status == GeometryEvaluationStatus::Degenerate,
            "Geometry coincident-point line is marked degenerate");

        const auto missing = session.addSegment(21, 10, 999999);
        tests.expect(missing.status == GeometryMutationStatus::MissingDependency,
            "Geometry construction rejects missing dependency");
    }


    {
        tests.expect(static_cast<bool>(session.addFreePoint(
            40, Rational{BigInt{0}}, Rational{BigInt{0}})),
            "Geometry edit fixture point A");
        tests.expect(static_cast<bool>(session.addFreePoint(
            41, Rational{BigInt{2}}, Rational{BigInt{0}})),
            "Geometry edit fixture point B");
        tests.expect(static_cast<bool>(session.addFreePoint(
            42, Rational{BigInt{0}}, Rational{BigInt{2}})),
            "Geometry edit fixture point C");
        tests.expect(static_cast<bool>(session.addSegment(43, 40, 41)),
            "Geometry editable segment fixture");
        tests.expect(static_cast<bool>(session.addCircleByCenterPoint(44, 40, 41)),
            "Geometry editable circle fixture");

        const auto segmentUpdate = session.updateSegment(43, 40, 42);
        tests.expect(static_cast<bool>(segmentUpdate),
            "Geometry segment definition can be edited");
        const auto* segmentObject = session.find(43);
        tests.expect(segmentObject && segmentObject->dependencies.size() == 2
                && segmentObject->dependencies[1] == 42,
            "Geometry segment edit replaces dependency edges");

        const auto circleUpdate = session.updateCircleByCenterPoint(44, 41, 42);
        tests.expect(static_cast<bool>(circleUpdate),
            "Geometry circle center-point definition can be edited");
        const auto* circleObject = session.find(44);
        const auto* circle = circleObject && circleObject->evaluation.value
            ? std::get_if<ExactCircle2D>(&*circleObject->evaluation.value) : nullptr;
        tests.expect(circle != nullptr,
            "Geometry edited circle remains evaluable");
        if (circle) {
            tests.expect(rational(circle->center.x) == Rational{BigInt{2}}
                    && rational(circle->center.y) == Rational{BigInt{0}},
                "Geometry circle edit updates exact center");
            tests.expect(rational(circle->radiusSquared) == Rational{BigInt{8}},
                "Geometry circle edit updates exact radius squared");
        }

        const auto radiusUpdate = session.updateCircleByCenterRadius(
            44, 40, kernel.parseExpression("3/2"));
        tests.expect(static_cast<bool>(radiusUpdate),
            "Geometry circle can switch from center-point to center-radius");
        circleObject = session.find(44);
        tests.expect(circleObject && circleObject->dependencies.size() == 1
                && circleObject->dependencies[0] == 40
                && std::holds_alternative<geometry::CircleCenterRadiusDefinition>(circleObject->definition),
            "Geometry center-radius conversion replaces definition and dependency edges");
        circle = circleObject && circleObject->evaluation.value
            ? std::get_if<ExactCircle2D>(&*circleObject->evaluation.value) : nullptr;
        if (circle)
            tests.expect(rational(circle->radiusSquared) == Rational{BigInt{9}, BigInt{4}},
                "Geometry center-radius conversion preserves exact radius input");

        const auto pointUpdate = session.updateCircleByCenterPoint(44, 40, 42);
        tests.expect(static_cast<bool>(pointUpdate),
            "Geometry circle can switch from center-radius to center-point");
        circleObject = session.find(44);
        tests.expect(circleObject && circleObject->dependencies.size() == 2
                && circleObject->dependencies[0] == 40 && circleObject->dependencies[1] == 42
                && std::holds_alternative<geometry::CircleCenterPointDefinition>(circleObject->definition),
            "Geometry center-point conversion restores point dependencies");
        circle = circleObject && circleObject->evaluation.value
            ? std::get_if<ExactCircle2D>(&*circleObject->evaluation.value) : nullptr;
        if (circle)
            tests.expect(rational(circle->radiusSquared) == Rational{BigInt{4}},
                "Geometry center-point conversion recomputes exact radius");

        const auto wrongKind = session.updateSegment(40, 41, 42);
        tests.expect(wrongKind.status == GeometryMutationStatus::WrongKind,
            "Geometry edit rejects a mismatched construction kind");
    }

    {
        tests.expect(static_cast<bool>(session.addFreePoint(
            30, Rational{BigInt{3}}, Rational{BigInt{4}})),
            "Geometry cascade fixture point");
        tests.expect(static_cast<bool>(session.addSegment(31, 10, 30)),
            "Geometry cascade fixture segment");
        const auto erased = session.eraseCascade(30);
        tests.expect(static_cast<bool>(erased), "Geometry cascade erase succeeds");
        tests.expect(session.find(30) == nullptr && session.find(31) == nullptr,
            "Geometry cascade erase removes dependents and parent");
    }

    {
        tests.expect(static_cast<bool>(session.addFreePoint(
            50, Rational{BigInt{0}}, Rational{BigInt{0}})),
            "Geometry query fixture origin");
        tests.expect(static_cast<bool>(session.addFreePoint(
            51, Rational{BigInt{3}}, Rational{BigInt{0}})),
            "Geometry query fixture radius point");
        tests.expect(static_cast<bool>(session.addFreePoint(
            52, Rational{BigInt{5}}, Rational{BigInt{0}})),
            "Geometry query fixture external point");
        tests.expect(static_cast<bool>(session.addFreePoint(
            53, Rational{BigInt{-10}}, Rational{BigInt{0}})),
            "Geometry query fixture line point A");
        tests.expect(static_cast<bool>(session.addFreePoint(
            54, Rational{BigInt{10}}, Rational{BigInt{0}})),
            "Geometry query fixture line point B");
        tests.expect(static_cast<bool>(session.addFreePoint(
            55, Rational{BigInt{0}}, Rational{BigInt{-10}})),
            "Geometry query fixture vertical point A");
        tests.expect(static_cast<bool>(session.addFreePoint(
            56, Rational{BigInt{0}}, Rational{BigInt{10}})),
            "Geometry query fixture vertical point B");
        tests.expect(static_cast<bool>(session.addLine(57, 53, 54)),
            "Geometry query fixture horizontal line");
        tests.expect(static_cast<bool>(session.addLine(58, 55, 56)),
            "Geometry query fixture vertical line");
        tests.expect(static_cast<bool>(session.addCircleByCenterPoint(59, 50, 51)),
            "Geometry query fixture circle");

        const auto lineIntersection = session.intersections(57, 58);
        tests.expect(static_cast<bool>(lineIntersection)
                && lineIntersection.candidates.size() == 1,
            "Geometry line-line query returns one exact candidate");
        if (lineIntersection.candidates.size() == 1) {
            const auto* point = std::get_if<ExactPoint2D>(&lineIntersection.candidates.front());
            tests.expect(point && rational(point->x) == Rational{BigInt{0}}
                    && rational(point->y) == Rational{BigInt{0}},
                "Geometry line-line query preserves exact intersection coordinates");
        }

        const auto lineCircle = session.intersections(57, 59);
        tests.expect(static_cast<bool>(lineCircle) && lineCircle.candidates.size() == 2,
            "Geometry line-circle query returns both exact solutions");

        const auto* firstCircleValue = session.find(59);
        const ExactLine2D transientTangent{
            ExactPoint2D{kernel.parseExpression("0"), kernel.parseExpression("3")},
            ExactPoint2D{kernel.parseExpression("1"), kernel.parseExpression("3")}};
        const auto transientIntersection = firstCircleValue && firstCircleValue->evaluation.value
            ? session.intersections(geometry::GeometryValue{transientTangent},
                *firstCircleValue->evaluation.value)
            : geometry::GeometryQueryResult{};
        tests.expect(static_cast<bool>(transientIntersection)
                && transientIntersection.candidates.size() == 1,
            "Geometry transient exact line-circle query preserves a tangent double root");
        if (transientIntersection.candidates.size() == 1) {
            const auto* point = std::get_if<ExactPoint2D>(&transientIntersection.candidates.front());
            tests.expect(point && rational(point->x) == Rational{BigInt{0}}
                    && rational(point->y) == Rational{BigInt{3}},
                "Geometry transient exact tangent keeps the certified contact point");
        }

        tests.expect(static_cast<bool>(session.addFreePoint(61,
            Rational{BigInt{4}}, Rational{BigInt{0}})),
            "Geometry query fixture second circle center");
        tests.expect(static_cast<bool>(session.addFreePoint(62,
            Rational{BigInt{7}}, Rational{BigInt{0}})),
            "Geometry query fixture second circle radius point");
        tests.expect(static_cast<bool>(session.addCircleByCenterPoint(63, 61, 62)),
            "Geometry query fixture second circle");
        const auto circleCircle = session.intersections(59, 63);
        tests.expect(static_cast<bool>(circleCircle) && circleCircle.candidates.size() == 2,
            "Geometry circle-circle query returns both solutions");

        // Construct intersections of Circles with nested-radical centers directly in a bounded quadratic tower
        // without falling back to general AlgebraicNumber handling.
        const auto nestedCenter = kernel.parseExpression("sqrt[4+2sqrt[2]]");
        const auto negativeNestedCenter = kernel.parseExpression("-sqrt[4+2sqrt[2]]");
        const ExactCircle2D nestedCircleA{
            {nestedCenter, kernel.parseExpression("0")},
            kernel.parseExpression("9"), kernel.parseExpression("3")};
        const ExactCircle2D nestedCircleB{
            {negativeNestedCenter, kernel.parseExpression("0")},
            kernel.parseExpression("9"), kernel.parseExpression("3")};
        const auto nestedCircleCircle = session.intersections(
            geometry::GeometryValue{nestedCircleA}, geometry::GeometryValue{nestedCircleB});
        tests.expect(nestedCircleCircle.status == geometry::GeometryQueryStatus::Success
                && nestedCircleCircle.candidates.size() == 2,
            "Geometry nested-radical Circle/Circle intersection returns both exact points");

        tests.expect(static_cast<bool>(session.addSegment(64, 50, 51)),
            "Geometry query fixture finite segment");
        const auto segmentCircle = session.intersections(64, 63);
        tests.expect(static_cast<bool>(segmentCircle) && segmentCircle.candidates.size() == 1,
            "Geometry segment-circle query filters solutions outside the segment");

        const auto tangents = session.tangentsThroughPoint(52, 59);
        tests.expect(static_cast<bool>(tangents) && tangents.candidates.size() == 2,
            "Geometry point-circle tangent query returns both solutions");
        if (tangents.candidates.size() == 2) {
            const auto* first = std::get_if<ExactLine2D>(&tangents.candidates[0]);
            const auto* second = std::get_if<ExactLine2D>(&tangents.candidates[1]);
            tests.expect(first && second,
                "Geometry tangent query returns exact line candidates");
            if (first && second) {
                tests.expect(rational(first->first.x) == Rational{BigInt{0}}
                        && rational(first->second.x) == Rational{BigInt{1}}
                        && rational(second->first.x) == Rational{BigInt{0}}
                        && rational(second->second.x) == Rational{BigInt{1}},
                    "Geometry non-vertical tangents use canonical x=0,1 line points");
                const Rational intercept{BigInt{15}, BigInt{4}};
                const Rational yAtOne{BigInt{3}};
                tests.expect(
                    (rational(first->first.y) == intercept
                        && rational(first->second.y) == yAtOne
                        && rational(second->first.y) == -intercept
                        && rational(second->second.y) == -yAtOne)
                    || (rational(first->first.y) == -intercept
                        && rational(first->second.y) == -yAtOne
                        && rational(second->first.y) == intercept
                        && rational(second->second.y) == yAtOne),
                    "Geometry tangent candidates preserve both exact line branches");
            }
        }

        const auto tangentOnCircle = session.tangentsThroughPoint(51, 59);
        tests.expect(static_cast<bool>(tangentOnCircle) && tangentOnCircle.candidates.size() == 1,
            "Geometry point on circle has one tangent candidate");
        const auto tangentInsideCircle = session.tangentsThroughPoint(50, 59);
        tests.expect(static_cast<bool>(tangentInsideCircle) && tangentInsideCircle.candidates.empty(),
            "Geometry point inside circle has no real tangent candidate");

        tests.expect(static_cast<bool>(session.addFreePoint(
            65, kernel.parseExpression("sqrt[2]"), kernel.parseExpression("163/250"))),
            "Geometry algebraic tangent fixture point");
        tests.expect(static_cast<bool>(session.addFreePoint(
            66, Rational{BigInt{3}}, Rational{BigInt{6}})),
            "Geometry algebraic tangent fixture center");
        tests.expect(static_cast<bool>(session.addFreePoint(
            67, Rational{BigInt{4}}, Rational{BigInt{6}})),
            "Geometry algebraic tangent fixture radius point");
        tests.expect(static_cast<bool>(session.addCircleByCenterPoint(68, 66, 67)),
            "Geometry algebraic tangent fixture circle");
        const auto algebraicTangents = session.tangentsThroughPoint(65, 68);
        tests.expect(static_cast<bool>(algebraicTangents)
                && algebraicTangents.candidates.size() == 2,
            "Geometry tangent query certifies algebraic-coordinate side tests");

        // Reproduce a tangent with large Rational coefficients actually generated by mmPlot.
        // Intersecting the tangent with the same circle must return the contact immediately as a double root over Q,
        // without invoking the general Simplifier or AlgebraicNumber classification.
        tests.expect(static_cast<bool>(session.addFreePoint(70,
            Rational{BigInt{-2571}, BigInt{250}}, Rational{BigInt{1073}, BigInt{125}})),
            "Geometry large-rational tangent fixture external point");
        tests.expect(static_cast<bool>(session.addFreePoint(71,
            Rational{BigInt{-123}, BigInt{40}}, Rational{BigInt{5949}, BigInt{1000}})),
            "Geometry large-rational tangent fixture center");
        tests.expect(static_cast<bool>(session.addFreePoint(72,
            Rational{BigInt{-53}, BigInt{50}}, Rational{BigInt{1681}, BigInt{250}})),
            "Geometry large-rational tangent fixture radius point");
        tests.expect(static_cast<bool>(session.addCircleByCenterPoint(73, 71, 72)),
            "Geometry large-rational tangent fixture circle");
        const auto largeRationalTangents = session.tangentsThroughPoint(70, 73);
        tests.expect(static_cast<bool>(largeRationalTangents)
                && largeRationalTangents.candidates.size() == 2,
            "Geometry large-rational tangent fixture returns two tangents");
        if (largeRationalTangents.candidates.size() == 2) {
            const auto* tangent = std::get_if<ExactLine2D>(&largeRationalTangents.candidates.front());
            const auto* circleObject = session.find(73);
            const auto tangentContact = tangent && circleObject && circleObject->evaluation.value
                ? session.intersections(geometry::GeometryValue{*tangent}, *circleObject->evaluation.value)
                : geometry::GeometryQueryResult{};
            tests.expect(static_cast<bool>(tangentContact)
                    && tangentContact.candidates.size() == 1,
                "Geometry large-rational tangent-circle intersection keeps one exact double root");
        }

        // Event-log regression: a circle constructed from three affine tangents has its center in Q(sqrt(2),sqrt(5)).
        // Intersecting it with y=x+2 previously moved a zero discriminant into the general algebraic-number path
        // and stalled for more than 30 seconds.
        const ExactLine2D mixedRadicalTangent{
            ExactPoint2D{kernel.parseExpression("0"), kernel.parseExpression("2")},
            ExactPoint2D{kernel.parseExpression("1"), kernel.parseExpression("3")}};
        const ExactCircle2D mixedRadicalCircle{
            ExactPoint2D{
                kernel.parseExpression("-2-4sqrt[2]/3+2sqrt[5]/3"),
                kernel.parseExpression("2sqrt[2]/3+2sqrt[5]/3")},
            kernel.parseExpression("4")};
        const auto mixedRadicalContact = session.intersections(
            geometry::GeometryValue{mixedRadicalTangent},
            geometry::GeometryValue{mixedRadicalCircle});
        tests.expect(static_cast<bool>(mixedRadicalContact)
                && mixedRadicalContact.candidates.size() == 1,
            "Geometry multiquadratic tangent-circle intersection returns one exact contact");

        const geometry::ExactSegment2D mixedRadicalTangentOutsideSegment{
            mixedRadicalTangent.first, mixedRadicalTangent.second};
        const auto outsideSegmentContact = session.intersections(
            geometry::GeometryValue{mixedRadicalTangentOutsideSegment},
            geometry::GeometryValue{mixedRadicalCircle});
        tests.expect(static_cast<bool>(outsideSegmentContact)
                && outsideSegmentContact.candidates.empty(),
            "Geometry multiquadratic contact outside a finite segment is rejected exactly");

        const geometry::ExactSegment2D mixedRadicalTangentInsideSegment{
            ExactPoint2D{kernel.parseExpression("-2"), kernel.parseExpression("0")},
            ExactPoint2D{kernel.parseExpression("0"), kernel.parseExpression("2")}};
        const auto insideSegmentContact = session.intersections(
            geometry::GeometryValue{mixedRadicalTangentInsideSegment},
            geometry::GeometryValue{mixedRadicalCircle});
        tests.expect(static_cast<bool>(insideSegmentContact)
                && insideSegmentContact.candidates.size() == 1,
            "Geometry multiquadratic contact inside a finite segment is retained exactly");

        const ExactLine2D mixedRadicalSeparatedLine{
            ExactPoint2D{kernel.parseExpression("0"), kernel.parseExpression("8")},
            ExactPoint2D{kernel.parseExpression("1"), kernel.parseExpression("9")}};
        const auto separatedLineIntersection = session.intersections(
            geometry::GeometryValue{mixedRadicalSeparatedLine},
            geometry::GeometryValue{mixedRadicalCircle});
        tests.expect(static_cast<bool>(separatedLineIntersection)
                && separatedLineIntersection.candidates.empty(),
            "Geometry multiquadratic line-circle negative discriminant returns no contact");

        const auto explicitLine = session.addExplicitLine(
            60,
            ExactPoint2D{kernel.parseExpression("1/3"), kernel.parseExpression("sqrt[2]")},
            ExactPoint2D{kernel.parseExpression("4/3"), kernel.parseExpression("sqrt[2]+1")});
        tests.expect(static_cast<bool>(explicitLine),
            "Geometry explicit line materializes exact query output without dependencies");
        const auto* explicitObject = session.find(60);
        tests.expect(explicitObject && explicitObject->dependencies.empty()
                && explicitObject->evaluation.status == GeometryEvaluationStatus::Defined,
            "Geometry explicit line is an independent defined object");
    }

    {
        geometry::GeometrySession circleSession{
            kernel.builtinRegistry(), kernel.mathRegistry(), kernel.angleSemantics()};
        const auto addPoint = [&](geometry::GeometryObjectId id, int x, int y) {
            return circleSession.addFreePoint(
                id, Rational{BigInt{x}}, Rational{BigInt{y}});
        };
        tests.expect(static_cast<bool>(addPoint(100, 0, 0)), "3-constraint fixture P0");
        tests.expect(static_cast<bool>(addPoint(101, 2, 0)), "3-constraint fixture P1");
        tests.expect(static_cast<bool>(addPoint(102, 0, 2)), "3-constraint fixture P2");
        tests.expect(static_cast<bool>(addPoint(103, -1, 0)), "3-constraint fixture P3");
        tests.expect(static_cast<bool>(addPoint(104, 1, 0)), "3-constraint fixture P4");
        tests.expect(static_cast<bool>(addPoint(105, -5, 1)), "3-constraint line y=1 A");
        tests.expect(static_cast<bool>(addPoint(106, 5, 1)), "3-constraint line y=1 B");
        tests.expect(static_cast<bool>(addPoint(107, 0, -5)), "3-constraint line x=0 A");
        tests.expect(static_cast<bool>(addPoint(108, 0, 5)), "3-constraint line x=0 B");
        tests.expect(static_cast<bool>(addPoint(109, -5, 0)), "3-constraint line y=0 A");
        tests.expect(static_cast<bool>(addPoint(110, 5, 0)), "3-constraint line y=0 B");
        tests.expect(static_cast<bool>(addPoint(111, 0, 4)), "3-constraint diagonal A");
        tests.expect(static_cast<bool>(addPoint(112, 4, 0)), "3-constraint diagonal B");
        tests.expect(static_cast<bool>(addPoint(113, -5, -1)), "3-constraint line y=-1 A");
        tests.expect(static_cast<bool>(addPoint(114, 5, -1)), "3-constraint line y=-1 B");
        tests.expect(static_cast<bool>(addPoint(115, -5, 3)), "3-constraint line y=3 A");
        tests.expect(static_cast<bool>(addPoint(116, 5, 3)), "3-constraint line y=3 B");
        tests.expect(static_cast<bool>(circleSession.addLine(120, 105, 106)), "3-constraint tangent line y=1");
        tests.expect(static_cast<bool>(circleSession.addLine(121, 107, 108)), "3-constraint tangent line x=0");
        tests.expect(static_cast<bool>(circleSession.addLine(122, 109, 110)), "3-constraint tangent line y=0");
        tests.expect(static_cast<bool>(circleSession.addLine(123, 111, 112)), "3-constraint tangent diagonal");
        tests.expect(static_cast<bool>(circleSession.addLine(126, 113, 114)), "3-constraint tangent line y=-1");
        tests.expect(static_cast<bool>(circleSession.addLine(127, 115, 116)), "3-constraint tangent line y=3");
        tests.expect(static_cast<bool>(circleSession.addCircleByCenterRadius(124, 100, kernel.parseExpression("1"))),
            "3-constraint tangent support circle");

        const auto centerLine = circleSession.circlesFromCenterAndTangent(
            100,
            geometry::GeometryValue{geometry::ExactLine2D{
                {kernel.parseExpression("-5"), kernel.parseExpression("1")},
                {kernel.parseExpression("5"), kernel.parseExpression("1")}}});
        tests.expect(static_cast<bool>(centerLine) && centerLine.candidates.size() == 1,
            "Geometry center+tangent supports an exact Line tangent");

        const auto centerCircle = circleSession.circlesFromCenterAndTangent(
            100,
            geometry::GeometryValue{geometry::ExactCircle2D{
                {kernel.parseExpression("3"), kernel.parseExpression("0")},
                kernel.parseExpression("1")}});
        tests.expect(static_cast<bool>(centerCircle) && centerCircle.candidates.size() == 2,
            "Geometry center+tangent supports an exact Circle tangent");

        const auto concentricCenterCircle = circleSession.circlesFromCenterAndTangent(
            100,
            geometry::GeometryValue{geometry::ExactCircle2D{
                {kernel.parseExpression("0"), kernel.parseExpression("0")},
                kernel.parseExpression("1")}});
        tests.expect(concentricCenterCircle.status == geometry::GeometryQueryStatus::Success
                && concentricCenterCircle.candidates.empty(),
            "Geometry center+tangent rejects concentric Circle supports");

        const auto radiusOne = geometry::CircleRadiusConstraint{kernel.parseExpression("1")};
        const auto radiusTwo = geometry::CircleRadiusConstraint{kernel.parseExpression("2")};

        const auto rrrSame = circleSession.circlesFromThreeConstraints({
            radiusOne, radiusOne, radiusOne});
        tests.expect(rrrSame.status == geometry::GeometryQueryStatus::Degenerate
                && rrrSame.candidates.empty(),
            "Geometry exact RRR treats three equal radii as an infinite family");

        const auto rrrConflict = circleSession.circlesFromThreeConstraints({
            radiusOne, radiusTwo, radiusOne});
        tests.expect(rrrConflict.status == geometry::GeometryQueryStatus::Success
                && rrrConflict.candidates.empty(),
            "Geometry exact RRR treats contradictory radii as an empty set");

        const auto prrSame = circleSession.circlesFromThreeConstraints({
            geometry::CirclePointConstraint{100}, radiusOne, radiusOne});
        tests.expect(prrSame.status == geometry::GeometryQueryStatus::Degenerate
                && prrSame.candidates.empty(),
            "Geometry exact PRR accepts repeated Radius as a redundant constraint");

        const auto prrConflict = circleSession.circlesFromThreeConstraints({
            geometry::CirclePointConstraint{100}, radiusOne, radiusTwo});
        tests.expect(prrConflict.status == geometry::GeometryQueryStatus::Success
                && prrConflict.candidates.empty(),
            "Geometry exact PRR maps contradictory radii to an empty set");

        const auto lrrSame = circleSession.circlesFromThreeConstraints({
            geometry::CircleTangentConstraint{122}, radiusOne, radiusOne});
        tests.expect(lrrSame.status == geometry::GeometryQueryStatus::Degenerate
                && lrrSame.candidates.empty(),
            "Geometry exact LRR accepts repeated Radius as a redundant constraint");

        const auto crrSame = circleSession.circlesFromThreeConstraints({
            geometry::CircleTangentConstraint{124}, radiusOne, radiusOne});
        tests.expect(crrSame.status == geometry::GeometryQueryStatus::Degenerate
                && crrSame.candidates.empty(),
            "Geometry exact CRR accepts repeated Radius as a redundant constraint");

        const auto ppp = circleSession.circlesFromThreeConstraints({
            geometry::CirclePointConstraint{100},
            geometry::CirclePointConstraint{101},
            geometry::CirclePointConstraint{102}});
        tests.expect(static_cast<bool>(ppp) && ppp.candidates.size() == 1,
            "Geometry three-constraint PPP returns the circumcircle");

        const auto ppt = circleSession.circlesFromThreeConstraints({
            geometry::CirclePointConstraint{103},
            geometry::CirclePointConstraint{104},
            geometry::CircleTangentConstraint{120}});
        tests.expect(static_cast<bool>(ppt) && !ppt.candidates.empty(),
            "Geometry three-constraint PPT returns exact candidates");

        const auto ptt = circleSession.circlesFromThreeConstraints({
            geometry::CirclePointConstraint{100},
            geometry::CircleTangentConstraint{120},
            geometry::CircleTangentConstraint{121}});
        tests.expect(static_cast<bool>(ptt) && !ptt.candidates.empty(),
            "Geometry three-constraint PTT returns exact candidates");

        const auto ttt = circleSession.circlesFromThreeConstraints({
            geometry::CircleTangentConstraint{121},
            geometry::CircleTangentConstraint{122},
            geometry::CircleTangentConstraint{123}});
        tests.expect(static_cast<bool>(ttt) && !ttt.candidates.empty(),
            "Geometry three-constraint TTT returns incircle/excircle candidates");

        const auto ppr = circleSession.circlesFromThreeConstraints({
            geometry::CirclePointConstraint{103},
            geometry::CirclePointConstraint{104},
            radiusOne});
        tests.expect(static_cast<bool>(ppr) && !ppr.candidates.empty(),
            "Geometry three-constraint PPR returns exact candidates");

        const auto ptr = circleSession.circlesFromThreeConstraints({
            geometry::CirclePointConstraint{100},
            geometry::CircleTangentConstraint{120},
            radiusOne});
        tests.expect(static_cast<bool>(ptr) && !ptr.candidates.empty(),
            "Geometry three-constraint PTR returns exact candidates");

        const auto ttr = circleSession.circlesFromThreeConstraints({
            geometry::CircleTangentConstraint{121},
            geometry::CircleTangentConstraint{122},
            radiusOne});
        tests.expect(static_cast<bool>(ttr) && ttr.candidates.size() == 4,
            "Geometry three-constraint TTR enumerates both sides of both lines");

        const auto parallelInfiniteRadius = circleSession.circlesFromThreeConstraints({
            geometry::CircleTangentConstraint{126},
            geometry::CircleTangentConstraint{120},
            radiusOne});
        tests.expect(parallelInfiniteRadius.status == geometry::GeometryQueryStatus::Degenerate
                && parallelInfiniteRadius.candidates.empty(),
            "Geometry exact TTR classifies a matching parallel-line radius as infinite");

        const auto parallelEmptyRadius = circleSession.circlesFromThreeConstraints({
            geometry::CircleTangentConstraint{126},
            geometry::CircleTangentConstraint{120},
            geometry::CircleRadiusConstraint{kernel.parseExpression("2")}});
        tests.expect(parallelEmptyRadius.status == geometry::GeometryQueryStatus::Success
                && parallelEmptyRadius.candidates.empty(),
            "Geometry exact TTR distinguishes an incompatible parallel-line radius");

        const auto repeatedParallelLine = circleSession.circlesFromThreeConstraints({
            geometry::CircleTangentConstraint{126},
            geometry::CircleTangentConstraint{120},
            geometry::CircleTangentConstraint{120}});
        tests.expect(repeatedParallelLine.status == geometry::GeometryQueryStatus::Degenerate
                && repeatedParallelLine.candidates.empty(),
            "Geometry exact TTT classifies a repeated parallel line as infinite");

        const auto distinctParallelLines = circleSession.circlesFromThreeConstraints({
            geometry::CircleTangentConstraint{126},
            geometry::CircleTangentConstraint{120},
            geometry::CircleTangentConstraint{127}});
        tests.expect(distinctParallelLines.status == geometry::GeometryQueryStatus::Success
                && distinctParallelLines.candidates.empty(),
            "Geometry exact TTT classifies three distinct parallel lines as empty");

        // Primitive-only three-constraint constructions finish exactly regardless of operand order.
        // Cover all ten repeated P/L/C combinations with representative fixtures; no Unresolved fallback is allowed.
        tests.expect(static_cast<bool>(circleSession.addFreePoint(
                130, Rational{BigInt{2}}, Rational{BigInt{2}})),
            "3-constraint primitive matrix center fixture");
        tests.expect(static_cast<bool>(circleSession.addCircleByCenterRadius(
                131, 130, kernel.parseExpression("1"))),
            "3-constraint primitive matrix circle A");
        tests.expect(static_cast<bool>(circleSession.addFreePoint(
                132, Rational{BigInt{-2}}, Rational{BigInt{2}})),
            "3-constraint primitive matrix center fixture B");
        tests.expect(static_cast<bool>(circleSession.addCircleByCenterRadius(
                133, 132, kernel.parseExpression("1"))),
            "3-constraint primitive matrix circle B");

        const geometry::CircleThreeConstraint P0 = geometry::CirclePointConstraint{100};
        const geometry::CircleThreeConstraint P1 = geometry::CirclePointConstraint{101};
        const geometry::CircleThreeConstraint P2 = geometry::CirclePointConstraint{102};
        const geometry::CircleThreeConstraint LX = geometry::CircleTangentConstraint{121};
        const geometry::CircleThreeConstraint LY = geometry::CircleTangentConstraint{122};
        const geometry::CircleThreeConstraint LD = geometry::CircleTangentConstraint{123};
        const geometry::CircleThreeConstraint CA = geometry::CircleTangentConstraint{131};
        const geometry::CircleThreeConstraint CB = geometry::CircleTangentConstraint{133};
        const auto candidateSignature = [](const geometry::GeometryQueryResult& query) {
            std::vector<std::string> signature;
            signature.reserve(query.candidates.size());
            for (const auto& value : query.candidates) {
                const auto* circle = std::get_if<geometry::ExactCircle2D>(&value);
                if (!circle) {
                    signature.emplace_back("<non-circle>");
                    continue;
                }
                signature.push_back(
                    formatting::formatExpr(circle->center.x) + ","
                    + formatting::formatExpr(circle->center.y) + ","
                    + formatting::formatExpr(circle->radiusSquared));
            }
            std::sort(signature.begin(), signature.end());
            return signature;
        };
        const auto primitiveExact = [&](
            const std::array<geometry::CircleThreeConstraint, 3>& source,
            std::size_t expectedCount,
            std::string_view label) {
            const auto reference = circleSession.circlesFromThreeConstraints(source);
            tests.expect(reference.status == geometry::GeometryQueryStatus::Success
                    && reference.candidates.size() == expectedCount,
                std::string{"Geometry primitive exact matrix "} + std::string{label}
                    + " returns the complete expected candidate set");
            const auto referenceSignature = candidateSignature(reference);

            // Sorting only by constraint variant can miss permutations of same-type PPP/PPL operands.
            // Use index permutations to exercise all six orders.
            std::array<std::size_t, 3> permutation{0, 1, 2};
            do {
                const std::array<geometry::CircleThreeConstraint, 3> ordered{
                    source[permutation[0]], source[permutation[1]], source[permutation[2]]};
                const auto q = circleSession.circlesFromThreeConstraints(ordered);
                tests.expect(q.status == geometry::GeometryQueryStatus::Success
                        && q.candidates.size() == expectedCount
                        && candidateSignature(q) == referenceSignature,
                    std::string{"Geometry primitive exact matrix "} + std::string{label}
                        + " is invariant under all six operand permutations");
            } while (std::next_permutation(permutation.begin(), permutation.end()));
        };
        primitiveExact({P0, P1, P2}, 1, "PPP");
        primitiveExact({P0, P1, LX}, 1, "PPL");
        primitiveExact({P0, P1, CA}, 2, "PPC");
        primitiveExact({P0, LX, LY}, 0, "PLL");
        primitiveExact({P0, LX, CA}, 2, "PLC");
        primitiveExact({P0, CA, CB}, 4, "PCC");
        primitiveExact({LX, LY, LD}, 4, "LLL");
        primitiveExact({LX, LY, CA}, 4, "LLC");
        primitiveExact({LX, CA, CB}, 0, "LCC");
        primitiveExact({geometry::CircleTangentConstraint{124}, CA, CB}, 7, "CCC");

        const auto axesCircle = circleSession.circlesFromThreeConstraints({LX, LY, CA});
        tests.expect(axesCircle.status == geometry::GeometryQueryStatus::Success
                && axesCircle.candidates.size() == 4,
            "Geometry exact x-axis/y-axis/Circle Apollonius case returns all four candidates");

        // The same exact solver must handle algebraic scalars that arise naturally in constructions,
        // in addition to Rational values.
        tests.expect(static_cast<bool>(circleSession.addCircleByCenterRadius(
                134, 130, kernel.parseExpression("sqrt[2]"))),
            "3-constraint algebraic support circle fixture");
        const auto algebraicAxesCircle = circleSession.circlesFromThreeConstraints({
            LX, LY, geometry::CircleTangentConstraint{134}});
        tests.expect(algebraicAxesCircle.status == geometry::GeometryQueryStatus::Success
                && algebraicAxesCircle.candidates.size() == 4,
            "Geometry exact axes/Circle remains complete with algebraic support radius");

        tests.expect(static_cast<bool>(circleSession.addFreePoint(
                135, kernel.parseExpression("sqrt[2]"), kernel.parseExpression("2"))),
            "3-constraint algebraic point fixture");
        const auto algebraicPpp = circleSession.circlesFromThreeConstraints({
            P0, P1, geometry::CirclePointConstraint{135}});
        tests.expect(algebraicPpp.status == geometry::GeometryQueryStatus::Success
                && algebraicPpp.candidates.size() == 1,
            "Geometry exact PPP remains exact with algebraic point coordinates");

        tests.expect(static_cast<bool>(circleSession.addFreePoint(
                136, kernel.parseExpression("-5"), kernel.parseExpression("sqrt[2]"))),
            "3-constraint algebraic line fixture A");
        tests.expect(static_cast<bool>(circleSession.addFreePoint(
                137, kernel.parseExpression("5"), kernel.parseExpression("sqrt[2]"))),
            "3-constraint algebraic line fixture B");
        tests.expect(static_cast<bool>(circleSession.addLine(138, 136, 137)),
            "3-constraint algebraic line fixture");
        const auto algebraicLll = circleSession.circlesFromThreeConstraints({
            LX, LY, geometry::CircleTangentConstraint{138}});
        tests.expect(algebraicLll.status == geometry::GeometryQueryStatus::Success
                && algebraicLll.candidates.size() == 2,
            "Geometry exact LLL remains complete with algebraic line coordinates");

        // True Root inputs not representable by a square-root tower use the same (H,K,R,Q) IR
        // through the general AlgebraicNumber backend. LLL/LLR cases whose solutions stay in the original cubic field
        // check backend field arithmetic separately from problems that require a new algebraic extension.
        const auto cubicRoot = kernel.parseExpression("root[{-2,0,0,1},1]");
        tests.expect(static_cast<bool>(circleSession.addFreePoint(180,
                kernel.parseExpression("-5"), cubicRoot)),
            "3-constraint general algebraic Root line fixture A");
        tests.expect(static_cast<bool>(circleSession.addFreePoint(181,
                kernel.parseExpression("5"), cubicRoot)),
            "3-constraint general algebraic Root line fixture B");
        tests.expect(static_cast<bool>(circleSession.addLine(182, 180, 181)),
            "3-constraint general algebraic Root line fixture");
        const auto rootLll = circleSession.circlesFromThreeConstraints({
            LX, LY, geometry::CircleTangentConstraint{182}});
        tests.expect(rootLll.status == geometry::GeometryQueryStatus::Success
                && rootLll.candidates.size() == 2,
            "Geometry general Root LLL uses the common H/K/R/Q algebraic backend");

        const auto rootLlr = circleSession.circlesFromThreeConstraints({
            LX, LY, geometry::CircleRadiusConstraint{cubicRoot}});
        tests.expect(rootLlr.status == geometry::GeometryQueryStatus::Success
                && rootLlr.candidates.size() == 4,
            "Geometry general Root LLR keeps a fixed algebraic radius exact");

        const auto circleTangent = circleSession.circlesFromThreeConstraints({
            geometry::CirclePointConstraint{101},
            geometry::CircleTangentConstraint{124},
            radiusOne});
        tests.expect(static_cast<bool>(circleTangent),
            "Geometry three-constraint supports Circle as a tangent support");

        const auto identicalSupportFiltered = circleSession.circlesFromThreeConstraints({
            geometry::CircleTangentConstraint{120},
            geometry::CircleTangentConstraint{126},
            geometry::CircleTangentConstraint{124}});
        tests.expect(static_cast<bool>(identicalSupportFiltered)
                && identicalSupportFiltered.candidates.size() == 2,
            "Geometry three-constraint excludes the identical support Circle from tangent candidates");

        const geometry::ExactLine2D affineFormulaSupport{
            {kernel.parseExpression("0"), kernel.parseExpression("0")},
            {kernel.parseExpression("1"), kernel.parseExpression("2")}};
        const auto formulaTangent = circleSession.circlesFromThreeConstraints({
            geometry::CirclePointConstraint{100},
            geometry::CircleTangentGeometryConstraint{geometry::GeometryValue{affineFormulaSupport}},
            radiusOne});
        tests.expect(static_cast<bool>(formulaTangent) && !formulaTangent.candidates.empty(),
            "Geometry three-constraint accepts transient exact line tangent support");

        // Convert mmPlot affine Formula tangencies into standard lines using x=0 and x=1.
        // Even three lines with rational coefficients introduce independent square roots such as sqrt(2) and sqrt(5),
        // so preserve the bounded multiquadratic shortcut instead of invoking general algebraic handling.
        const auto rationalExpr = [](int numerator, int denominator = 1) {
            return expression::Expr{numeric::Number{Rational{BigInt{numerator}, BigInt{denominator}}}};
        };
        const geometry::ExactLine2D formulaLineX{
            {rationalExpr(0), rationalExpr(0)},
            {rationalExpr(1), rationalExpr(1)}};
        const geometry::ExactLine2D formulaLineHalf{
            {rationalExpr(0), rationalExpr(2)},
            {rationalExpr(1), rationalExpr(3, 2)}};
        const geometry::ExactLine2D formulaLineNegativeX{
            {rationalExpr(0), rationalExpr(0)},
            {rationalExpr(1), rationalExpr(-1)}};
        const auto formulaTtt = circleSession.circlesFromThreeConstraints({
            geometry::CircleTangentGeometryConstraint{geometry::GeometryValue{formulaLineX}},
            geometry::CircleTangentGeometryConstraint{geometry::GeometryValue{formulaLineHalf}},
            geometry::CircleTangentGeometryConstraint{geometry::GeometryValue{formulaLineNegativeX}}});
        tests.expect(static_cast<bool>(formulaTtt) && formulaTtt.candidates.size() == 4,
            "Geometry three rational affine tangents return four exact circles without generic algebra");

        const geometry::ExactLine2D formulaLineThreeFifthsMinusSix{
            {rationalExpr(0), rationalExpr(-6)},
            {rationalExpr(1), rationalExpr(-27, 5)}};
        const auto formulaTtr = circleSession.circlesFromThreeConstraints({
            geometry::CircleTangentGeometryConstraint{geometry::GeometryValue{formulaLineThreeFifthsMinusSix}},
            geometry::CircleTangentGeometryConstraint{geometry::GeometryValue{formulaLineX}},
            geometry::CircleRadiusConstraint{rationalExpr(2)}});
        tests.expect(static_cast<bool>(formulaTtr) && formulaTtr.candidates.size() == 4,
            "Geometry rational affine TTR uses fixed-radius offset-line fast path");

        // Three-constraint materialization returns sqrt[radiusSquared] to the persistent center/radius constructor.
        // Failure of syntax-only ValueFacts to prove its sign must not cause
        // a positive algebraic radius to become Unresolved.
        const auto algebraicRadiusCircle = circleSession.addCircleByCenterRadius(
            125,
            100,
            kernel.parseExpression("sqrt[15925/64-3675*sqrt[2]*sqrt[34]/128]"));
        tests.expect(static_cast<bool>(algebraicRadiusCircle),
            "Geometry center-radius accepts a provably positive algebraic radius");
        const auto* algebraicRadiusObject = circleSession.find(125);
        tests.expect(algebraicRadiusObject
                && algebraicRadiusObject->evaluation.status == GeometryEvaluationStatus::Defined
                && algebraicRadiusObject->evaluation.value.has_value(),
            "Geometry center-radius remains defined after exact algebraic sign certification");

        // mmPlot regression: materializing TTT candidates expresses the radius as
        // sqrt[a perfect square in Q(sqrt(2),sqrt(5))]. Recover the radius in the small multiquadratic field
        // instead of returning to general Root handling.
        tests.expect(static_cast<bool>(circleSession.addFreePoint(139,
                kernel.parseExpression("7/2-3/2sqrt[5]+3/2sqrt[2]"),
                kernel.parseExpression("-3/2+3/2sqrt[5]+3sqrt[2]-3/2sqrt[10]"))),
            "Geometry multiquadratic materialization center fixture");
        const auto multiquadraticCircle = circleSession.addCircleByCenterRadius(
            140, 139, kernel.parseExpression(
                "sqrt[54-45/2sqrt[5]-63/2sqrt[2]+27/2sqrt[10]]"));
        tests.expect(static_cast<bool>(multiquadraticCircle),
            "Geometry center-radius denests a multiquadratic perfect-square radius");
        const auto* multiquadraticObject = circleSession.find(140);
        const auto* multiquadraticDefinition = multiquadraticObject
            ? std::get_if<geometry::CircleCenterRadiusDefinition>(&multiquadraticObject->definition)
            : nullptr;
        tests.expect(multiquadraticDefinition
                && formatting::formatExpr(multiquadraticDefinition->radius).rfind("sqrt[", 0) != 0,
            "Geometry materialized multiquadratic radius is stored without the expensive outer sqrt");

        // Reenabled on 2026-09-22 after migration to the exact (H,K,R,Q) solver and branch-local quadratic extensions.
        // Retain C4 LLC/LCR/CCR/CCC as ordinary regression cases.
        const geometry::ExactLine2D runtimeHalfLine{
            {rationalExpr(0), rationalExpr(4)},
            {rationalExpr(2), rationalExpr(3)}};
        const geometry::ExactLine2D runtimeXAxis{
            {rationalExpr(0), rationalExpr(0)},
            {rationalExpr(1), rationalExpr(0)}};
        const auto multiquadraticLlc = circleSession.circlesFromThreeConstraints({
            geometry::CircleTangentConstraint{140},
            geometry::CircleTangentGeometryConstraint{geometry::GeometryValue{runtimeHalfLine}},
            geometry::CircleTangentGeometryConstraint{geometry::GeometryValue{runtimeXAxis}}});
        tests.expect(multiquadraticLlc.status == geometry::GeometryQueryStatus::Success,
            "Geometry LLC reuses the bounded multiquadratic radius after materialization");

        // The mmPlot stall involving C4 + (-.5x+4) + Radius[2] also closes in the same bounded field solver.
        // Reuse r directly from the Center+Radius definition rather than reconstructing
        // sqrt[r^2] on every query.
        const auto multiquadraticLcr = circleSession.circlesFromThreeConstraints({
            geometry::CircleTangentConstraint{140},
            geometry::CircleTangentGeometryConstraint{geometry::GeometryValue{runtimeHalfLine}},
            geometry::CircleRadiusConstraint{rationalExpr(2)}});
        tests.expect(multiquadraticLcr.status == geometry::GeometryQueryStatus::Success,
            "Geometry Circle/Line/Radius reuses the stored multiquadratic support radius");

        tests.expect(static_cast<bool>(circleSession.addFreePoint(141,
                kernel.parseExpression("sqrt[2]/2"), kernel.parseExpression("sqrt[2]/2"))),
            "Geometry multiquadratic CCC circle B center fixture");
        tests.expect(static_cast<bool>(circleSession.addCircleByCenterRadius(
                142, 141, kernel.parseExpression("sqrt[1/2]"))),
            "Geometry multiquadratic CCC circle B fixture");
        tests.expect(static_cast<bool>(circleSession.addFreePoint(143,
                kernel.parseExpression("2-2/3sqrt[5]-4/3sqrt[2]"),
                kernel.parseExpression("3-2/3sqrt[5]+2/3sqrt[2]"))),
            "Geometry multiquadratic CCC circle C center fixture");
        tests.expect(static_cast<bool>(circleSession.addCircleByCenterRadius(
                144, 143, kernel.parseExpression("2"))),
            "Geometry multiquadratic CCC circle C fixture");

        const auto multiquadraticCcr = circleSession.circlesFromThreeConstraints({
            geometry::CircleTangentConstraint{140},
            geometry::CircleTangentConstraint{144},
            geometry::CircleRadiusConstraint{rationalExpr(10)}});
        tests.expect(multiquadraticCcr.status == geometry::GeometryQueryStatus::Success,
            "Geometry Circle/Circle/Radius stays exact in the bounded multiquadratic field");

        const auto multiquadraticCcc = circleSession.circlesFromThreeConstraints({
            geometry::CircleTangentConstraint{144},
            geometry::CircleTangentConstraint{140},
            geometry::CircleTangentConstraint{142}});
        tests.expect(multiquadraticCcc.status == geometry::GeometryQueryStatus::Success,
            "Geometry CCC stays exact in the bounded multiquadratic field");


        // A circle returned by a branch-local quadratic extension can be materialized and reused as support
        // for a later query without reverting to general AlgebraicNumber handling.
        // Regression for actual mmPlot C12 reuse.
        tests.expect(static_cast<bool>(circleSession.addFreePoint(145,
                kernel.parseExpression("12-2sqrt[5]"), kernel.parseExpression("-2"))),
            "Geometry nested-extension reuse circle center fixture");
        tests.expect(static_cast<bool>(circleSession.addCircleByCenterRadius(
                146, 145, kernel.parseExpression("2"))),
            "Geometry nested-extension reuse base circle fixture");
        if (!multiquadraticLlc.candidates.empty()) {
            const auto* constructed = std::get_if<ExactCircle2D>(&multiquadraticLlc.candidates.back());
            tests.expect(constructed && constructed->positiveRadius.has_value(),
                "Geometry branch-local candidate retains its positive radius");
            if (constructed && constructed->positiveRadius) {
                tests.expect(static_cast<bool>(circleSession.addFreePoint(
                        147, constructed->center.x, constructed->center.y)),
                    "Geometry branch-local candidate center materializes exactly");
                tests.expect(static_cast<bool>(circleSession.addCircleByCenterRadius(
                        148, 147, *constructed->positiveRadius)),
                    "Geometry branch-local candidate circle materializes exactly");

                const auto reusedCcr = circleSession.circlesFromThreeConstraints({
                    geometry::CircleTangentConstraint{146},
                    geometry::CircleTangentConstraint{148},
                    geometry::CircleRadiusConstraint{rationalExpr(2)}});
                tests.expect(reusedCcr.status == geometry::GeometryQueryStatus::Success,
                    "Geometry Circle/Circle/Radius reuses a materialized quadratic-extension circle");

                const auto reusedLcc = circleSession.circlesFromThreeConstraints({
                    geometry::CircleTangentGeometryConstraint{geometry::GeometryValue{runtimeXAxis}},
                    geometry::CircleTangentConstraint{148},
                    geometry::CircleTangentConstraint{140}});
                tests.expect(reusedLcc.status == geometry::GeometryQueryStatus::Success,
                    "Geometry Line/Circle/Circle reuses a materialized quadratic-extension circle");

                const auto reusedCcc = circleSession.circlesFromThreeConstraints({
                    geometry::CircleTangentConstraint{140},
                    geometry::CircleTangentConstraint{148},
                    geometry::CircleTangentConstraint{146}});
                tests.expect(reusedCcc.status == geometry::GeometryQueryStatus::Success,
                    "Geometry CCC reuses a materialized quadratic-extension circle");

                // Line construction must also avoid returning deep exact geometry to general solve.
                // Construct C4/C18-equivalent common tangents, tangents from an external point to C18, and a line through
                // deep centers using only the primitive geometry kernel.
                const auto* c4Object = circleSession.find(140);
                const auto* c18Object = circleSession.find(148);
                const auto* c4Value = c4Object && c4Object->evaluation.value
                    ? std::get_if<ExactCircle2D>(&*c4Object->evaluation.value) : nullptr;
                const auto* c18Value = c18Object && c18Object->evaluation.value
                    ? std::get_if<ExactCircle2D>(&*c18Object->evaluation.value) : nullptr;
                tests.expect(c4Value && c18Value,
                    "Geometry deep-line regression circles remain exact");
                if (c4Value && c18Value) {
                    const auto common = circleSession.commonTangents(*c4Value, *c18Value);
                    tests.expect(common.status == geometry::GeometryQueryStatus::Success
                            && common.candidates.size() == 3,
                        "Geometry deep Circle/Circle common tangents are constructed exactly");

                    const ExactPoint2D farPoint{rationalExpr(100), rationalExpr(100)};
                    const auto pointTangents = circleSession.tangentsThroughPoint(
                        farPoint, *c18Value);
                    tests.expect(pointTangents.status == geometry::GeometryQueryStatus::Success
                            && pointTangents.candidates.size() == 2,
                        "Geometry deep Point/Circle tangent returns both exact lines");

                    const auto throughCenters = circleSession.lineThroughPoints(
                        c4Value->center, c18Value->center);
                    tests.expect(throughCenters.status == geometry::GeometryQueryStatus::Success
                            && throughCenters.candidates.size() == 1,
                        "Geometry deep two-Point line is constructed exactly without Solve");
                }


                // Actual mmPlot PPR regression: materialize candidate four of C4 + (-.5x+4) + x-axis as C18.
                // Use candidate one's center from C18 + C8 + Radius[0.7] as P23.
                // The query with fixed radius and P17/P23 must classify zero, one, or two solutions exactly using only
                // the two-circle intersection conditions, without general four-variable elimination or AlgebraicNumber handling.
                const auto p23Seed = circleSession.circlesFromThreeConstraints({
                    geometry::CircleTangentConstraint{148},
                    geometry::CircleTangentConstraint{146},
                    geometry::CircleRadiusConstraint{kernel.parseExpression("7/10")}});
                tests.expect(p23Seed.status == geometry::GeometryQueryStatus::Success
                        && p23Seed.candidates.size() == 2,
                    "Geometry PPR regression seed Circle/Circle/Radius returns two exact circles");
                if (!p23Seed.candidates.empty()) {
                    const auto* p23Circle = std::get_if<ExactCircle2D>(&p23Seed.candidates.front());
                    tests.expect(p23Circle && p23Circle->positiveRadius.has_value(),
                        "Geometry PPR regression seed retains positive radius");
                    if (p23Circle && p23Circle->positiveRadius) {
                        tests.expect(static_cast<bool>(circleSession.addFreePoint(170,
                                p23Circle->center.x, p23Circle->center.y)),
                            "Geometry PPR regression P23 materializes exactly");
                        tests.expect(static_cast<bool>(circleSession.addCircleByCenterRadius(
                                171, 170, *p23Circle->positiveRadius)),
                            "Geometry PPR regression support circle materializes exactly");

                        const auto pprTooSmall = circleSession.circlesFromThreeConstraints({
                            geometry::CirclePointConstraint{147},
                            geometry::CirclePointConstraint{170},
                            geometry::CircleRadiusConstraint{kernel.parseExpression("1/10")}});
                        tests.expect(pprTooSmall.status == geometry::GeometryQueryStatus::Success
                                && pprTooSmall.candidates.empty(),
                            "Geometry deep-tower PPR rejects an impossible radius before elimination");

                        const auto pprRadiusOne = circleSession.circlesFromThreeConstraints({
                            geometry::CirclePointConstraint{147},
                            geometry::CirclePointConstraint{170},
                            geometry::CircleRadiusConstraint{rationalExpr(1)}});
                        tests.expect(pprRadiusOne.status == geometry::GeometryQueryStatus::Success
                                && pprRadiusOne.candidates.size() == 2,
                            "Geometry deep-tower PPR Radius[1] returns both exact centers");

                        const auto pprRadiusTwo = circleSession.circlesFromThreeConstraints({
                            geometry::CirclePointConstraint{147},
                            geometry::CirclePointConstraint{170},
                            geometry::CircleRadiusConstraint{rationalExpr(2)}});
                        tests.expect(pprRadiusTwo.status == geometry::GeometryQueryStatus::Success
                                && pprRadiusTwo.candidates.size() == 2,
                            "Geometry deep-tower PPR Radius[2] returns both exact centers");
                    }
                }
            }
        }

        // Alternate square-root representatives of the same quadratic field must not revert to general AlgebraicNumber handling.
        // Since sqrt(4-2sqrt(2))/sqrt(4+2sqrt(2)) = sqrt(2)-1,
        // the two radicals belong to one square class rather than independent extensions.
        tests.expect(static_cast<bool>(circleSession.addFreePoint(
                150, rationalExpr(0), rationalExpr(0))),
            "Geometry square-class radius regression center fixture");
        const auto squareClassRadius = kernel.parseExpression(
            "-37/31+38/31sqrt[2]+(46/31-33/31sqrt[2])sqrt[4+2sqrt[2]]"
            "+(-11/31+18/31sqrt[2]+(12/31-14/31sqrt[2])sqrt[4+2sqrt[2]])"
            "sqrt[4-2sqrt[2]]");
        const auto squareClassCircle = circleSession.addCircleByCenterRadius(
            151, 150, squareClassRadius);
        tests.expect(static_cast<bool>(squareClassCircle),
            "Geometry materializes square-equivalent quadratic radicals without generic algebra");
        const auto* squareClassObject = circleSession.find(151);
        tests.expect(squareClassObject
                && squareClassObject->evaluation.status == GeometryEvaluationStatus::Defined
                && squareClassObject->evaluation.value.has_value(),
            "Geometry square-class radius remains a defined exact Circle");

        // Multistep construction regression reproduced in mmPlot.
        // Reusing C4/C6/C10 -> C12 -> (C12, y=x+1, C6) must keep both queries and materialization
        // inside the bounded quadratic tower.
        tests.expect(static_cast<bool>(circleSession.addFreePoint(
                160,
                kernel.parseExpression("7/2+3sqrt[2]/2-3sqrt[5]/2"),
                kernel.parseExpression("-3/2+3sqrt[2]+3sqrt[5]/2-3sqrt[2]sqrt[5]/2"))),
            "Geometry nested-tower C4 center fixture");
        tests.expect(static_cast<bool>(circleSession.addCircleByCenterRadius(
                161, 160,
                kernel.parseExpression("-3/2+3sqrt[2]+3sqrt[5]/2-3sqrt[2]sqrt[5]/2"))),
            "Geometry nested-tower C4 fixture");
        tests.expect(static_cast<bool>(circleSession.addFreePoint(
                162, kernel.parseExpression("sqrt[2]/2"), kernel.parseExpression("sqrt[2]/2"))),
            "Geometry nested-tower C6 center fixture");
        tests.expect(static_cast<bool>(circleSession.addCircleByCenterRadius(
                163, 162, kernel.parseExpression("sqrt[2]/2"))),
            "Geometry nested-tower C6 fixture");
        tests.expect(static_cast<bool>(circleSession.addFreePoint(
                164,
                kernel.parseExpression("2-2sqrt[5]/3-4sqrt[2]/3"),
                kernel.parseExpression("3+2sqrt[2]/3-2sqrt[5]/3"))),
            "Geometry nested-tower C10 center fixture");
        tests.expect(static_cast<bool>(circleSession.addCircleByCenterRadius(
                165, 164, rationalExpr(2))),
            "Geometry nested-tower C10 fixture");
        tests.expect(static_cast<bool>(circleSession.addFreePoint(
                190, kernel.parseExpression("12-2sqrt[5]"), rationalExpr(-2))),
            "Geometry C10/C8/C30 regression C8 center fixture");
        tests.expect(static_cast<bool>(circleSession.addCircleByCenterRadius(
                191, 190, rationalExpr(2))),
            "Geometry C10/C8/C30 regression C8 fixture");
        tests.expect(static_cast<bool>(circleSession.addFreePoint(
                192, kernel.parseExpression("502/125"),
                kernel.parseExpression("-1929/250"))),
            "Geometry C10/C8/C30 regression C30 center fixture");
        tests.expect(static_cast<bool>(circleSession.addFreePoint(
                193, kernel.parseExpression("733/200"),
                kernel.parseExpression("-6327/1000"))),
            "Geometry C10/C8/C30 regression C30 circumference fixture");
        tests.expect(static_cast<bool>(circleSession.addCircleByCenterPoint(194, 192, 193)),
            "Geometry C10/C8/C30 regression C30 fixture");
        const auto eightTangencies = circleSession.circlesFromThreeConstraints({
            geometry::CircleTangentConstraint{165},
            geometry::CircleTangentConstraint{191},
            geometry::CircleTangentConstraint{194}});
        tests.expect(eightTangencies.status == geometry::GeometryQueryStatus::Success
                && eightTangencies.candidates.size() == 8,
            "Geometry C10/C8/C30 constructs all eight exact tangent circles");
        const auto nestedSeed = circleSession.circlesFromThreeConstraints({
            geometry::CircleTangentConstraint{163},
            geometry::CircleTangentConstraint{165},
            geometry::CircleTangentConstraint{161}});
        tests.expect(nestedSeed.status == geometry::GeometryQueryStatus::Success
                && nestedSeed.candidates.size() == 3,
            "Geometry nested-tower seed CCC returns the complete exact candidate set");
        if (!nestedSeed.candidates.empty()) {
            const auto* c12 = std::get_if<ExactCircle2D>(&nestedSeed.candidates.front());
            tests.expect(c12 && c12->positiveRadius.has_value(),
                "Geometry nested-tower seed candidate retains positive radius");
            if (c12 && c12->positiveRadius) {
                tests.expect(static_cast<bool>(circleSession.addFreePoint(
                        166, c12->center.x, c12->center.y)),
                    "Geometry nested-tower C12 center materializes exactly");
                tests.expect(static_cast<bool>(circleSession.addCircleByCenterRadius(
                        167, 166, *c12->positiveRadius)),
                    "Geometry nested-tower C12 materializes exactly");
                const geometry::ExactLine2D runtimeXPlusOne{
                    {rationalExpr(0), rationalExpr(1)},
                    {rationalExpr(1), rationalExpr(2)}};
                const auto nestedReuse = circleSession.circlesFromThreeConstraints({
                    geometry::CircleTangentConstraint{167},
                    geometry::CircleTangentGeometryConstraint{
                        geometry::GeometryValue{runtimeXPlusOne}},
                    geometry::CircleTangentConstraint{163}});
                tests.expect(nestedReuse.status == geometry::GeometryQueryStatus::Success
                        && nestedReuse.candidates.size() == 4,
                    "Geometry reuses a materialized quadratic-tower Circle in LCC exactly");
                if (nestedReuse.candidates.size() >= 2) {
                    const auto* c14 = std::get_if<ExactCircle2D>(&nestedReuse.candidates[1]);
                    tests.expect(c14 && c14->positiveRadius.has_value(),
                        "Geometry nested-tower LCC candidate retains positive radius");
                    if (c14 && c14->positiveRadius) {
                        tests.expect(static_cast<bool>(circleSession.addFreePoint(
                                168, c14->center.x, c14->center.y)),
                            "Geometry nested-tower second-stage center materializes exactly");
                        tests.expect(static_cast<bool>(circleSession.addCircleByCenterRadius(
                                169, 168, *c14->positiveRadius)),
                            "Geometry nested-tower second-stage Circle materializes exactly");
                    }
                }
            }
        }

        // Clearly disjoint offset-circle loci return an empty set during exact preflight,
        // before constructing RREF systems or square roots.
        const geometry::ExactCircle2D impossibleA{
            {rationalExpr(0), rationalExpr(0)}, rationalExpr(1), rationalExpr(1)};
        const geometry::ExactCircle2D impossibleB{
            {rationalExpr(100), rationalExpr(0)}, rationalExpr(1), rationalExpr(1)};
        const auto impossibleCcr = circleSession.circlesFromThreeConstraints({
            geometry::CircleTangentGeometryConstraint{geometry::GeometryValue{impossibleA}},
            geometry::CircleTangentGeometryConstraint{geometry::GeometryValue{impossibleB}},
            geometry::CircleRadiusConstraint{rationalExpr(1)}});
        tests.expect(impossibleCcr.status == geometry::GeometryQueryStatus::Success
                && impossibleCcr.candidates.empty(),
            "Geometry fixed-radius preflight rejects an impossible Circle/Circle/Radius system");
    }
}

} // namespace mmcal::tests
