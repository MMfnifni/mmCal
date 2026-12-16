// Regression tests for numerical calculus.
#include "numerical_calculus_tests.hpp"

#include "error/error_message.hpp"
#include "formatting/expr_formatter.hpp"
#include "kernel/kernel_session.hpp"
#include "test_framework.hpp"

#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>

namespace mmcal::tests {
namespace {

std::string eval(kernel::KernelSession& session, std::string_view source) {
    return formatting::formatExpr(session.evaluate(source));
}

error::CalcError evalError(kernel::KernelSession& session, std::string_view source) {
    try { static_cast<void>(session.evaluate(source)); }
    catch (const error::CalcError& e) { return e; }
    throw std::logic_error("Expected CalcError");
}

} // namespace

void runNumericalCalculusTests(TestRunner& tests) {
    kernel::KernelSession session;
    {
        kernel::KernelSession saved;
        static_cast<void>(saved.evaluate("p:=x^2+2*x"));
        tests.expectEqual(eval(saved, "diff[%,x,1]"), std::string{"4.0"},
            "Numerical calculus: differentiate the previous symbolic result");
        static_cast<void>(saved.evaluate("x:=7"));
        tests.expectEqual(eval(saved, "diff[p,x,1]"), std::string{"4.0"},
            "Numerical calculus: expand a saved polynomial without replacing the bound variable");
        tests.expectEqual(eval(saved, "nintegrate[Out[1],{x,0,1},5]"), std::string{"1.33333"},
            "Numerical calculus: integrate a history result with a globally assigned iterator");
        static_cast<void>(saved.evaluate("a:=3"));
        static_cast<void>(saved.evaluate("f[t]:=a*t^2+1"));
        tests.expectEqual(eval(saved, "diff[f[x],x,2]"), std::string{"12.0"},
            "Numerical calculus: differentiate a user function with a session coefficient");
        tests.expectEqual(eval(saved, "nintegrate[f[x],{x,0,1},5]"), std::string{"2.0"},
            "Numerical calculus: integrate a user function with a session coefficient");
        tests.expectEqual(eval(saved, "precision[diff[N[a,5]*x,x,1,20]]"), std::string{"4"},
            "Numerical calculus: resolve coefficients inside an explicit precision request");
        tests.expectEqual(eval(saved, "x"), std::string{"7"},
            "Numerical calculus: leave the global value of the control variable in place");
    }
    for (const auto& [source, expected] : {
            std::pair{"nintegrate[sin[10*x],{x,0,1},2]", "0.18"},
            std::pair{"nintegrate[sin[10*x],{x,0,1},6]", "0.183907"},
            std::pair{"nintegrate[sin[50*x],{x,0,1},2]", "0.0"},
            std::pair{"nintegrate[sin[50*x],{x,0,1},12]", "0.000700679430"},
            std::pair{"nintegrate[cos[100*x],{x,0,1},12]", "-0.005063656411"},
            std::pair{"nintegrate[sin[10*x+5],{x,0,1},6]", "0.104335"},
            std::pair{"nintegrate[sin[10*x],{x,1,0},6]", "-0.183907"},
            std::pair{"nintegrate[sin[10*x],{x,-1,1},6]", "0.0"},
            std::pair{"nintegrate[sin[50*x],{x,0,2*Pi},6]", "0.0"},
            std::pair{"nintegrate[cos[50*x],{x,0,2*Pi},6]", "0.0"},
            std::pair{"nintegrate[sin[x Deg],{x,0,3600},6]", "0.0"}}) {
        tests.expectEqual(eval(session, source), std::string{expected},
            std::string{"Numerical calculus: certified oscillatory integral "} + source);
        tests.expect(session.diagnostics().empty(),
            "Numerical calculus: oscillatory result has no held or precision warning");
    }
    {
        kernel::KernelSession bounded;
        auto limits = bounded.evaluationLimits(); limits.maxCertifiedRefinements = 2;
        bounded.setEvaluationLimits(limits);
        tests.expect(evalError(bounded, "nintegrate[sin[100*x],{x,0,1},12]").type()
                == error::CalcErrorType::ResourceLimit,
            "Numerical calculus: oscillatory certification charges the shared refinement budget");
        bounded.setEvaluationLimits(evaluation::EvaluationLimits{});
        tests.expectEqual(eval(bounded, "1+1"), std::string{"2"},
            "Numerical calculus: session recovers after a certified refinement stop");
    }
    tests.expectEqual(eval(session, "diff[abs[x]^2,x,0]"), std::string{"0.0"},
        "Numerical calculus: a smooth square of an absolute value has matching one-sided slopes");
    tests.expectEqual(eval(session, "diff[asin[2-I*x^2],x,0]"), std::string{"0.0"},
        "Numerical calculus: tangency from the selected side of an inverse sine cut");
    tests.expectEqual(eval(session, "diff[atan[2I+x^2],x,0]"), std::string{"0.0"},
        "Numerical calculus: tangency from the selected side of an inverse tangent cut");
    for (const auto* source : {"diff[log[-1+I*x],x,0,6]", "diff[sqrt[-1+I*x],x,0,6]",
            "diff[asin[2+I*x],x,0]", "diff[atan[2I+x],x,0]", "diff[asinh[2I+x],x,0]",
            "diff[asin[2+I*x^2],x,0]", "diff[atan[2I-x^2],x,0]",
            "diff[sqrt[-1-I*x^2],x,0,6]"}) {
        tests.expect(evalError(session, source).type() == error::CalcErrorType::Evaluation,
            "Numerical calculus: an exact branch jump precludes a derivative");
    }
    tests.expectEqual(eval(session, "diff[sqrt[-1+I*x^2],x,0,6]"), std::string{"0.0"},
        "Numerical calculus: a tangency from the principal side is differentiable");
    tests.expectEqual(eval(session, "nintegrate[1/(1+x^2),{x,-1,1},5]"), std::string{"1.57080"},
        "Numerical calculus: local interval enclosures certify a regular rational denominator");
    tests.expectEqual(eval(session, "nintegrate[1/(1+x^2),{x,1,-1},5]"), std::string{"-1.57080"},
        "Numerical calculus: reversed regular rational integral");
    tests.expectEqual(eval(session, "diff[x^2,x,3]"), std::string{"6.0"},
        "Numerical calculus: diff reuses symbolic D and certified point evaluation");
    {
        kernel::KernelSession bounded;
        auto limits = bounded.evaluationLimits();
        limits.maxCertifiedRefinements = 32;
        bounded.setEvaluationLimits(limits);
        for (const auto* source : {"diff[1/x,x,0]", "diff[1/(x-2),x,2]",
                "diff[x/x,x,0]", "diff[tan[x],x,Pi/2]"}) {
            tests.expect(evalError(bounded, source).type() == error::CalcErrorType::Domain,
                std::string{"Numerical calculus: detect the exact excluded point in "} + source);
        }
        tests.expect(evalError(bounded, "diff[1/(x-2),x,N[2,5]]").type()
                == error::CalcErrorType::Evaluation,
            "Numerical calculus: distinguish uncertain input from an exact pole");
    }
    tests.expect(evalError(session, "diff[1/(x-I),x,I]").type() == error::CalcErrorType::Domain,
        "Numerical calculus: detect an exact pole at a complex point");
    tests.expectEqual(eval(session, "diff[1/(x-2),x,201/100,4]"), std::string{"-10000.0"},
        "Numerical calculus: certify a finite derivative near a pole");
    tests.expectEqual(eval(session, "diff[1/(x-2),x,2+10^-151,4]"),
        "-1" + std::string(302, '0') + ".0",
        "Numerical calculus: resolve an exact derivative despite severe denominator cancellation");
    tests.expectEqual(eval(session, "diff[sin[x],x,0,20]"),
        std::string{"1.0"},
        "Numerical calculus: diff respects default radian semantics");
    tests.expectEqual(eval(session, "diff[asin[x],x,0,20]"),
        std::string{"1.0"},
        "Numerical calculus: inverse trig derivative is radian-scaled by default");
    tests.expectEqual(eval(session, "precision[diff[x^2,x,N[1,5],20]]"),
        std::string{"4"},
        "Numerical calculus: diff preserves finite point InformationEnclosure instead of inventing requested digits");
    tests.expectEqual(eval(session, "precision[diff[N[1,5]*x,x,2,20]]"),
        std::string{"4"},
        "Numerical calculus: held explicit N coefficients keep their precision provenance inside diff");
    tests.expectEqual(eval(session, "diff[N[Pi,5]*x,x,2,20]"),
        std::string{"3.1416"},
        "Numerical calculus: finite non-point certified coefficients cap display precision instead of retrying hidden guard digits");
    tests.expectEqual(eval(session, "diff[N[fract[Pi],5]*x,x,2,20]"),
        std::string{"0.14159"},
        "Numerical calculus: held N materialization reuses pure primitive rewrites such as fract");
    const auto ambiguousDerivative = evalError(
        session, "diff[log[x]^2,x,-2+I*N[0,5],20]");
    tests.expect(ambiguousDerivative.type() == error::CalcErrorType::Evaluation,
        "Numerical calculus: diff rejects branch-side ambiguity from finite input information");
    tests.expectEqual(eval(session, "nintegrate[x^2,{x,0,1},12]"),
        std::string{"0.333333333333"},
        "Numerical calculus: polynomial integral is certified");
    tests.expectEqual(eval(session, "nintegrate[sin[x],{x,0,Pi},12]"),
        std::string{"2.0"},
        "Numerical calculus: integration uses radian trigonometry by default");
    tests.expectEqual(eval(session, "nintegrate[cos[x],{x,0,Pi/2},12]"),
        std::string{"1.0"},
        "Numerical calculus: cosine radian integral is certified");
    tests.expectEqual(eval(session, "nintegrate[sin[x Deg],{x,0,180},12]"),
        std::string{"114.591559026165"},
        "Numerical calculus: a unit suffix can be applied to the iterator expression");
    tests.expectEqual(eval(session, "nintegrate[exp[x],{x,0,1},12]"),
        std::string{"1.718281828459"},
        "Numerical calculus: transcendental integral is certified");
    tests.expectEqual(eval(session, "nintegrate[exp[-x^2],{x,-1,1},30]"),
        std::string{"1.493648265624854050798934872264"},
        "Numerical calculus: Gaussian on [-1,1] is certified beyond the former global-bound cliff");
    tests.expectEqual(eval(session, "nintegrate[exp[-x^2],{x,-5,5},12]"),
        std::string{"1.772453850903"},
        "Numerical calculus: Gaussian on [-5,5] certifies center and tails without uniform over-refinement");
    tests.expectEqual(eval(session, "nintegrate[exp[-x^2],{x,-10,10},12]"),
        std::string{"1.772453850906"},
        "Numerical calculus: Gaussian on [-10,10] uses a certified wide-interval strategy");
    tests.expectEqual(eval(session, "precision[nintegrate[1,{x,N[1,5],2},20]]"),
        std::string{"4"},
        "Numerical calculus: nintegrate preserves finite bound InformationEnclosure");
    tests.expectEqual(eval(session, "precision[nintegrate[N[1,5],{x,0,1},20]]"),
        std::string{"4"},
        "Numerical calculus: held explicit N integrands keep their precision provenance");
    tests.expectEqual(eval(session, "nintegrate[N[Pi,5],{x,0,1},20]"),
        std::string{"3.1416"},
        "Numerical calculus: finite non-point integrands do not chase unrefinable requested decimal places");
    tests.expectEqual(eval(session, "nintegrate[N[fract[Pi],5],{x,0,1},20]"),
        std::string{"0.14159"},
        "Numerical calculus: held N primitive rewrites are shared by nintegrate");
    const auto ambiguousIntegral = evalError(
        session, "nintegrate[log[-2+I*N[0,5]],{x,0,1},10]");
    tests.expect(ambiguousIntegral.type() == error::CalcErrorType::Evaluation,
        "Numerical calculus: nintegrate rejects branch-side ambiguity from finite input information");
    tests.expectEqual(eval(session, "nintegrate[x^2,{x,1,0},12]"),
        std::string{"-0.333333333333"},
        "Numerical calculus: reversed limits negate the result");
    tests.expectEqual(eval(session, "nintegrate[x^2,{x,1,1}]"), std::string{"0"},
        "Numerical calculus: zero-width interval is exact zero");
    const auto singular = evalError(session, "nintegrate[1/x,{x,-1,1},8]");
    tests.expect(singular.type() == error::CalcErrorType::Domain,
        "Numerical calculus: possible singularity is rejected rather than sampled through");
    tests.expectEqual(eval(session, "nintegrate[x,{x,0,Pi},12]"),
        std::string{"4.934802200545"},
        "Numerical calculus: certified transcendental bounds are normalized to a rational parameter interval");
    tests.expectEqual(eval(session, "nintegrate[2*x,{x,0,sqrt[2]},12]"),
        std::string{"2.0"},
        "Numerical calculus: certified radical bounds are supported");

    static_cast<void>(session.evaluate("x := 100"));
    tests.expectEqual(eval(session, "nintegrate[x,{x,0,1},12]"),
        std::string{"0.50"},
        "Numerical calculus: iterator variable is held even when it has a global value");

    static_cast<void>(session.evaluate("lo := 0"));
    static_cast<void>(session.evaluate("hi := 1"));
    tests.expectEqual(eval(session, "nintegrate[x,{x,lo,hi},12]"),
        std::string{"0.50"},
        "Numerical calculus: iterator bounds are normally evaluated");

    tests.expectEqual(eval(session, "integrate[x^2,{x,0,1}]"),
        std::string{"1/3"},
        "Numerical calculus: integrate is now the exact symbolic definite integral");

    const auto malformedIterator = evalError(session, "nintegrate[x,{x,0},8]");
    tests.expect(malformedIterator.type() == error::CalcErrorType::Type,
        "Numerical calculus: nintegrate rejects malformed iterator specifications");
}

} // namespace mmcal::tests
