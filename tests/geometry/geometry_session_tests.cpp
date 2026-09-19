#include "geometry_session_tests.hpp"

#include "geometry/geometry_session.hpp"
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

        // mmPlotで実際に生成された大きなRational係数の接線を再現する。
        // 接線を再び同じ円とのintersectionへ掛けても，一般Simplifierや
        // AlgebraicNumber判定へ落ちず，Q上の二重根として即座に接点を返すこと。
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

        // Event-log regression: a circle produced by the three-affine-tangent command has
        // a center in Q(sqrt(2),sqrt(5)).  Intersecting it again with y=x+2 used to promote
        // the zero discriminant to the general algebraic-number path and stall for 30+ s.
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

        const auto radiusOne = geometry::CircleRadiusConstraint{kernel.parseExpression("1")};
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

        const auto circleTangent = circleSession.circlesFromThreeConstraints({
            geometry::CirclePointConstraint{101},
            geometry::CircleTangentConstraint{124},
            radiusOne});
        tests.expect(static_cast<bool>(circleTangent),
            "Geometry three-constraint supports Circle as a tangent support");

        const geometry::ExactLine2D affineFormulaSupport{
            {kernel.parseExpression("0"), kernel.parseExpression("0")},
            {kernel.parseExpression("1"), kernel.parseExpression("2")}};
        const auto formulaTangent = circleSession.circlesFromThreeConstraints({
            geometry::CirclePointConstraint{100},
            geometry::CircleTangentGeometryConstraint{geometry::GeometryValue{affineFormulaSupport}},
            radiusOne});
        tests.expect(static_cast<bool>(formulaTangent) && !formulaTangent.candidates.empty(),
            "Geometry three-constraint accepts transient exact line tangent support");

        // mmPlot affine Formula tangents are lowered to canonical x=0,1 lines.  Three such
        // rational lines may introduce several independent square roots (sqrt[2],sqrt[5]);
        // this must stay on the bounded multiquadratic fast path rather than generic algebra.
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

        // Three-constraint materialization sends sqrt[radiusSquared] back through the
        // persistent Center+Radius constructor.  A positive algebraic radius must not
        // become Unresolved merely because ValueFacts cannot prove its sign syntactically.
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
    }
}

} // namespace mmcal::tests
