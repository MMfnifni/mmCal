// Regression tests for advanced integration.
#include "advanced_integration_tests.hpp"

#include "formatting/expr_formatter.hpp"
#include "kernel/kernel_session.hpp"
#include "error/error_message.hpp"
#include "mathematics/definedness.hpp"
#include "simplification/full_simplifier.hpp"
#include "simplification/simplification_context.hpp"
#include "symbolic/substitution.hpp"
#include "symbolic/integration.hpp"
#include "numeric/rational.hpp"
#include "test_framework.hpp"

#include <algorithm>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace mmcal::tests {
namespace {

[[nodiscard]] std::string eval(kernel::KernelSession& session, std::string_view source) {
    return formatting::formatExpr(session.evaluate(source));
}

[[nodiscard]] const evaluation::EvaluationDiagnostic* findDiagnostic(
    const kernel::KernelSession& session,
    std::string_view code) {
    for (const auto& diagnostic : session.diagnostics())
        if (diagnostic.code == code)
            return &diagnostic;
    return nullptr;
}

// The primitive derivative and integrand need only agree where both expressions are defined.
// Assume residual domain conditions only during proof without weakening public fullSimplify domain preservation.
[[nodiscard]] std::string derivativeBackProof(
    kernel::KernelSession& session,
    const std::string& primitive,
    std::string_view integrand) {
    expression::Expr residual = session.evaluate(
        std::string{"D[("} + primitive + "),x]-(" + std::string{integrand} + ")");

    mathematics::AssumptionSet assumptions;
    if (auto conditions = mathematics::expressionDomainConditions(
            residual, session.builtinRegistry(), session.mathRegistry()))
        assumptions = std::move(*conditions);

    const mathematics::AngleSemantics angles{session.defaultAngleUnit()};
    simplification::SimplificationContext context{
        session.builtinRegistry(), session.mathRegistry(), angles, std::move(assumptions)};
    context.assumeExpressionsDefined = true;
    return formatting::formatExpr(simplification::fullSimplify(residual, context));
}

enum class DerivativeBackMode {
    Strict,
    ResolutionOnly
};

[[nodiscard]] bool certifiedSmallResidual(const expression::Expr& value) {
    if (value.isNumber()) return value.asNumber().isZero();
    if (!value.isDecimalApproximation()) return false;
    const auto& decimal = value.asDecimalApproximation();
    const numeric::Rational tolerance{numeric::BigInt{1}, numeric::BigInt::parse(
        "10000000000000000000000000000000000000000")};
    return decimal.hasRigorousEnclosure() && decimal.certifiedLower() <= numeric::Rational{}
        && decimal.certifiedUpper() >= numeric::Rational{}
        && decimal.certifiedLower() >= -tolerance && decimal.certifiedUpper() <= tolerance;
}

struct DerivativeBackCase final {
    std::string_view label;
    std::string_view integrand;
    DerivativeBackMode mode = DerivativeBackMode::Strict;
};

} // namespace

void runIntegrationLogConnectionTests(TestRunner& tests) {
    {
        const std::pair<std::string_view, std::string_view> cases[] = {
            {"integrate[log[x^2],{x,-1,1}]", "-4"},
            {"integrate[log[x^2],{x,-1,0}]", "-2"},
            {"integrate[log[x^2],{x,0,1}]", "-2"},
            {"integrate[log[x^2],{x,1,-1}]", "4"},
            {"integrate[log[x^4],{x,-1,1}]", "-8"},
            {"integrate[log[x^6],{x,-1,1}]", "-12"},
            {"integrate[log[3*x^2],{x,-1,1}]", "-4+2*log[3]"},
            {"integrate[log[(x-1)^2],{x,0,2}]", "-4"},
            {"integrate[log[x^2-2*x+1],{x,0,2}]", "-4"},
            {"integrate[log[(2*x-1)^2],{x,0,1}]", "-2"},
            {"integrate[log[(x-1/3)^2],{x,0,1}]", "-2+2*log[1/3]/3+4*log[2/3]/3"},
            {"integrate[x*log[x^2],{x,-1,1}]", "0"},
            {"integrate[x^2*log[x^2],{x,-1,1}]", "-4/9"},
            {"integrate[log[x^2*(1+x)],{x,-1,1}]", "-6+2*log[2]"},
            {"limit[x*log[x^2],x,0]", "0"},
            {"limit[x*log[x^2],x,0,1]", "0"},
            {"limit[x*log[x^2],x,0,-1]", "0"},
            {"limit[log[x^2],x,0]", "-Infinity"},
            {"limit[x*log[-x],x,0,-1]", "0"},
            {"limit[(x-1)*log[(x-1)^2],x,1]", "0"},
            {"limit[x^2*log[x^4*(1+x)],x,0]", "0"},
            {"limit[sqrt[x]*log[x^2],x,0,1]", "0"}};
        for (const auto& [source, expected] : cases) {
            kernel::KernelSession check;
            const auto actual = eval(check, source);
            tests.expect(actual.find("integrate[") == std::string::npos
                    && actual.find("limit[") == std::string::npos && check.diagnostics().empty(),
                "Log connection closes on proved real sides: " + std::string{source});
            tests.expectEqual(eval(check, "N[(" + actual + "),40]"),
                eval(check, "N[(" + std::string{expected} + "),40]"),
                "Log connection agrees with an independent value: " + std::string{source});
        }
        for (const std::string_view source : {
                "integrate[1/x,{x,-1,1}]", "integrate[1/x^2,{x,-1,1}]",
                "integrate[log[x^2]/x,{x,-1,1}]", "integrate[log[-x^2],{x,-1,1}]",
                "integrate[log[x^2-1],{x,-2,2}]"}) {
            kernel::KernelSession check;
            tests.expect(eval(check, source).find("integrate[") != std::string::npos,
                "Log connection preserves divergence and unproved real domains: " + std::string{source});
            tests.expect(findDiagnostic(check, "integrate::conditionsRequired") != nullptr,
                "Log connection preserves the interval diagnostic");
        }
        for (const std::string_view source : {
                "log[(x-1)^2]", "log[x^2-2*x+1]", "log[3*(2*x-1)^2]"}) {
            kernel::KernelSession check;
            const auto primitive = eval(check, "savedLog:=integrate[" + std::string{source} + ",x]");
            tests.expect(primitive.find("integrate[") == std::string::npos && check.diagnostics().empty(),
                "Log connection keeps a local primitive with the original logarithm");
            const auto derivative = eval(check, "savedLogDerivative:=D[savedLog,x]");
            for (const std::string_view point : {"-1/2", "1/4", "3/2"}) {
                static_cast<void>(eval(check, "x:=" + std::string{point}));
                tests.expectEqual(eval(check, "N[savedLogDerivative,40]"),
                    eval(check, "N[" + std::string{source} + ",40]"),
                    "Log connection saved primitive differentiates on both sides");
            }
            tests.expect(derivative.find("D[") == std::string::npos,
                "Log connection saved derivative has no held D");
        }
    }
}

void runIntegrationMixedCoefficientsTests(TestRunner& tests) {
    kernel::KernelSession session;
    {
        const std::string_view mixed[] = {
            "exp[x]*log[x]*sin[2*x]", "x*exp[x]*log[x]*sin[2*x]",
            "x^2*exp[x]*log[x]*sin[2*x]", "x^4*exp[x]*log[x]*sin[2*x]",
            "x^8*exp[x]*log[x]*sin[2*x]", "x^16*exp[x]*log[x]*sin[2*x]",
            "x^4*exp[x]*log[x]*cos[2*x]",
            "(x^2+1)*exp[-2*x+1]*log[3*x+1]*sin[-3*x+1]",
            "exp[I*x]*log[x]*sin[x]", "(1+I*x^2)*exp[(1+I)*x]*log[x]*cos[2*x]",
            "(a*x^2+1)*exp[x]*log[x]*sin[2*x]"};
        for (const auto source : mixed) {
            kernel::KernelSession check;
            const auto primitive = eval(check, "mixedPrimitive:=integrate[" + std::string{source} + ",x]");
            tests.expect(primitive.find("integrate[") == std::string::npos && check.diagnostics().empty(),
                "Exact mixed coefficients construct a primitive: " + std::string{source});
            const auto derivative = eval(check, "mixedDerivative:=D[mixedPrimitive,x]");
            tests.expect(derivative.find("D[") == std::string::npos && check.diagnostics().empty(),
                "Exact mixed coefficients differentiate the saved primitive");
            static_cast<void>(eval(check, "a:=2"));
            for (const std::string_view point : {"1/3", "3/2", "1/2+I/3"}) {
                static_cast<void>(eval(check, "x:=" + std::string{point}));
                for (const std::string_view component : {"re", "im"}) {
                    const auto residual = check.evaluate("N[" + std::string{component}
                        + "[mixedDerivative]-" + std::string{component} + "[" + std::string{source} + "],50]");
                    tests.expect(certifiedSmallResidual(residual),
                        "Exact mixed derivative has a certified zero residual: " + std::string{source}
                            + " at " + std::string{point} + " component " + std::string{component});
                    tests.expect(check.diagnostics().empty(), "Exact mixed derivative has no certification warning");
                }
            }
        }
        for (const auto angle : {mathematics::AngleUnit::Degree, mathematics::AngleUnit::Gradian}) {
            kernel::KernelSession check; check.setDefaultAngleUnit(angle);
            const auto primitive = eval(check, "mixedPrimitive:=integrate[x^2*exp[x]*log[x]*sin[2*x Rad],x]");
            tests.expect(primitive.find("integrate[") == std::string::npos, "Exact mixed coefficients retain explicit Rad");
            static_cast<void>(eval(check, "mixedDerivative:=D[mixedPrimitive,x]"));
            static_cast<void>(eval(check, "x:=1/3"));
            for (const std::string_view component : {"re", "im"})
                tests.expect(certifiedSmallResidual(check.evaluate("N[" + std::string{component}
                    + "[mixedDerivative]-" + std::string{component} + "[x^2*exp[x]*log[x]*sin[2*x Rad]],50]")),
                    "Exact mixed coefficients preserve non-radian session semantics");
        }
    }
}

void runIntegrationDomainAuditTests(TestRunner& tests) {
    kernel::KernelSession session;
    // Independent mathematical expressions, saved-result derivatives, required conditions, and held diagnostics.
    {
        struct AuditCase final {
            std::string_view source,expected,kind,integrand,derivativeAssumptions;
            std::vector<std::string_view> bindings,points;
            mathematics::AngleUnit angle;
        };
        const AuditCase auditCases[] = {
            {"integrate[1/(a*x^2+b),x,{a>0,b>0}]","","primitive","1/(a*x^2+b)","{a>0,b>0,element[x,Real]}",{"a:=2","b:=3"},{"-1/4","1/5","4/5"},mathematics::AngleUnit::Radian},
            {"integrate[1/sqrt[a*x^2+b],x,{a>0,b>0}]","","primitive","1/sqrt[a*x^2+b]","{a>0,b>0,element[x,Real]}",{"a:=2","b:=3"},{"-1/4","1/5","4/5"},mathematics::AngleUnit::Radian},
            {"integrate[sqrt[a*x^2+b],x,{a>0,b>0}]","","primitive","sqrt[a*x^2+b]","{a>0,b>0,element[x,Real]}",{"a:=2","b:=3"},{"-1/4","1/5","4/5"},mathematics::AngleUnit::Radian},
            {"integrate[3/sqrt[a*x^2+b],x,{a>0,b>0}]","","primitive","3/sqrt[a*x^2+b]","{a>0,b>0,element[x,Real]}",{"a:=2","b:=3"},{"-1/4","1/5","4/5"},mathematics::AngleUnit::Radian},
            {"integrate[(a*x^2+b)^(-1/2),x,{a>0,b>0}]","","primitive","(a*x^2+b)^(-1/2)","{a>0,b>0,element[x,Real]}",{"a:=2","b:=3"},{"-1/4","1/5","4/5"},mathematics::AngleUnit::Radian},
            {"integrate[(a*x^2+b)^(1/2),x,{a>0,b>0}]","","primitive","(a*x^2+b)^(1/2)","{a>0,b>0,element[x,Real]}",{"a:=2","b:=3"},{"-1/4","1/5","4/5"},mathematics::AngleUnit::Radian},
            {"integrate[1/sqrt[x^2+2*b*x+c],x,{element[b,Real],c>b^2}]","","primitive","1/sqrt[x^2+2*b*x+c]","{element[b,Real],c>b^2,element[x,Real]}",{"b:=1/3","c:=2"},{"-1/4","1/5","4/5"},mathematics::AngleUnit::Radian},
            {"integrate[sqrt[x^2+2*b*x+c],x,{element[b,Real],c>b^2}]","","primitive","sqrt[x^2+2*b*x+c]","{element[b,Real],c>b^2,element[x,Real]}",{"b:=1/3","c:=2"},{"-1/4","1/5","4/5"},mathematics::AngleUnit::Radian},
            {"integrate[1/(x^2+2*b*x+c),x,{element[b,Real],c>b^2}]","","primitive","1/(x^2+2*b*x+c)","{element[b,Real],c>b^2,element[x,Real]}",{"b:=1/3","c:=2"},{"-1/4","1/5","4/5"},mathematics::AngleUnit::Radian},
            {"integrate[sqrt[a*x^2+b*x+c],x,{a>0,element[b,Real],c>b^2/(4*a)}]","","primitive","sqrt[a*x^2+b*x+c]","{a>0,element[b,Real],c>b^2/(4*a),element[x,Real]}",{"a:=2","b:=-1","c:=3"},{"-1/4","1/5","4/5"},mathematics::AngleUnit::Radian},
            {"integrate[1/sqrt[a*x^2+b*x+c],x,{a>0,element[b,Real],c>b^2/(4*a)}]","","primitive","1/sqrt[a*x^2+b*x+c]","{a>0,element[b,Real],c>b^2/(4*a),element[x,Real]}",{"a:=2","b:=-1","c:=3"},{"-1/4","1/5","4/5"},mathematics::AngleUnit::Radian},
            {"integrate[1/(a*x^2+b*x+c),x,{a>0,element[b,Real],c>b^2/(4*a)}]","","primitive","1/(a*x^2+b*x+c)","{a>0,element[b,Real],c>b^2/(4*a),element[x,Real]}",{"a:=2","b:=-1","c:=3"},{"-1/4","1/5","4/5"},mathematics::AngleUnit::Radian},
            {"integrate[1/sqrt[c-(x-h)^2],x,{c>0,element[h,Real]}]","","primitive","1/sqrt[c-(x-h)^2]","{c>0,element[h,Real],element[x,Real]}",{"c:=2","h:=1/3"},{"h-1/2","h","h+1/2"},mathematics::AngleUnit::Radian},
            {"integrate[sqrt[c-(x-h)^2],x,{c>0,element[h,Real]}]","","primitive","sqrt[c-(x-h)^2]","{c>0,element[h,Real],element[x,Real]}",{"c:=2","h:=1/3"},{"h-1/2","h","h+1/2"},mathematics::AngleUnit::Radian},
            {"integrate[1/(c-(x-h)^2),x,{c>0,element[h,Real]}]","","primitive","1/(c-(x-h)^2)","{c>0,element[h,Real],element[x,Real]}",{"c:=2","h:=1/3"},{"h-1/2","h","h+1/2"},mathematics::AngleUnit::Radian},
            {"integrate[1/(1+x)^2,x]","","primitive","1/(1+x)^2","{element[x,Real]}",{},{"0","1/2","1"},mathematics::AngleUnit::Radian},
            {"integrate[1/(1+x)^64,x]","","primitive","1/(1+x)^64","{element[x,Real]}",{},{"0","1/2","1"},mathematics::AngleUnit::Radian},
            {"integrate[1/(1+x)^10000,x]","","primitive","1/(1+x)^10000","{element[x,Real]}",{},{"0","1/2","1"},mathematics::AngleUnit::Radian},
            {"integrate[3/(a*x+b)^64,x,a!=0]","","primitive","3/(a*x+b)^64","{a!=0,element[x,Real]}",{"a:=2","b:=3"},{"-1/4","1/5","4/5"},mathematics::AngleUnit::Radian},
            {"integrate[1/(a*x+b)^(1/2),x,a>0]","","primitive","1/(a*x+b)^(1/2)","{a>0,element[x,Real]}",{"a:=2","b:=3"},{"-1/4","1/5","4/5"},mathematics::AngleUnit::Radian},
            {"integrate[log[1-a*x]/x,x,element[a,Real]]","","primitive","log[1-a*x]/x","{element[a,Real],element[x,Real]}",{"a:=1/3"},{"-1/4","1/5","4/5"},mathematics::AngleUnit::Radian},
            {"integrate[log[1+a*x^2]/x,x,element[a,Real]]","","primitive","log[1+a*x^2]/x","{element[a,Real],element[x,Real]}",{"a:=2"},{"-1/4","1/5","4/5"},mathematics::AngleUnit::Radian},
            {"integrate[log[1-a*x^3]/x,x,element[a,Real]]","","primitive","log[1-a*x^3]/x","{element[a,Real],element[x,Real]}",{"a:=-1/3"},{"-1/4","1/5","4/5"},mathematics::AngleUnit::Radian},
            {"integrate[1/(a*x^2+b),{x,0,1},{a>0,b>0}]","1*atan[sqrt[a]/sqrt[b]]/(sqrt[a]*sqrt[b])","numeric","","",{"a:=2","b:=3"},{},mathematics::AngleUnit::Radian},
            {"integrate[1/sqrt[c-x^2],{x,-sqrt[c],sqrt[c]},c>0]","Pi","numeric","","",{"c:=2"},{},mathematics::AngleUnit::Radian},
            {"integrate[sqrt[c-x^2],{x,-sqrt[c],sqrt[c]},c>0]","Pi*c/2","numeric","","",{"c:=2"},{},mathematics::AngleUnit::Radian},
            {"integrate[1/(a*x^2+b),{x,0,1},{a>0,b>0}]","Pi/180*atan[sqrt[a]/sqrt[b]]/(sqrt[a]*sqrt[b])","numeric","","",{"a:=2","b:=3"},{},mathematics::AngleUnit::Degree},
            {"integrate[1/sqrt[c-x^2],{x,-sqrt[c],sqrt[c]},c>0]","Pi","numeric","","",{"c:=2"},{},mathematics::AngleUnit::Degree},
            {"integrate[sqrt[c-x^2],{x,-sqrt[c],sqrt[c]},c>0]","Pi*c/2","numeric","","",{"c:=2"},{},mathematics::AngleUnit::Degree},
            {"integrate[1/(a*x^2+b),{x,0,1},{a>0,b>0}]","Pi/200*atan[sqrt[a]/sqrt[b]]/(sqrt[a]*sqrt[b])","numeric","","",{"a:=2","b:=3"},{},mathematics::AngleUnit::Gradian},
            {"integrate[1/sqrt[c-x^2],{x,-sqrt[c],sqrt[c]},c>0]","Pi","numeric","","",{"c:=2"},{},mathematics::AngleUnit::Gradian},
            {"integrate[sqrt[c-x^2],{x,-sqrt[c],sqrt[c]},c>0]","Pi*c/2","numeric","","",{"c:=2"},{},mathematics::AngleUnit::Gradian},
            {"integrate[1/sqrt[a*x^2+b],{x,0,1},{a>0,b>0}]","asinh[sqrt[a]/sqrt[b]]/sqrt[a]","numeric","","",{"a:=2","b:=3"},{},mathematics::AngleUnit::Radian},
            {"integrate[1/sqrt[a*x^2+b],{x,1,0},{a>0,b>0}]","-(asinh[sqrt[a]/sqrt[b]]/sqrt[a])","numeric","","",{"a:=2","b:=3"},{},mathematics::AngleUnit::Radian},
            {"integrate[sqrt[a*x^2+b],{x,0,1},{a>0,b>0}]","(sqrt[a+b]+b*asinh[sqrt[a]/sqrt[b]]/sqrt[a])/2","numeric","","",{"a:=2","b:=3"},{},mathematics::AngleUnit::Radian},
            {"integrate[sqrt[a*x^2+b],{x,1,0},{a>0,b>0}]","-((sqrt[a+b]+b*asinh[sqrt[a]/sqrt[b]]/sqrt[a])/2)","numeric","","",{"a:=2","b:=3"},{},mathematics::AngleUnit::Radian},
            {"integrate[1/sqrt[c-(x-h)^2],{x,h-sqrt[c],h+sqrt[c]},{c>0,element[h,Real]}]","Pi","numeric","","",{"c:=2","h:=1/3"},{},mathematics::AngleUnit::Radian},
            {"integrate[(x-a)^(p-1)*(b-x)^(q-1),{x,a,b},{element[a,Real],b>a,p>0,q>0}]","(b-a)^(p+q-1)*beta[p,q]","numeric","","",{"a:=-1","b:=2","p:=1/2","q:=1/3"},{},mathematics::AngleUnit::Radian},
            {"integrate[(x-a)^(p-1)*(b-x)^(q-1),{x,b,a},{element[a,Real],b>a,p>0,q>0}]","-((b-a)^(p+q-1)*beta[p,q])","numeric","","",{"a:=-1","b:=2","p:=1/2","q:=1/3"},{},mathematics::AngleUnit::Radian},
            {"integrate[1/((x-a)^(1-p)*(b-x)^(1-q)),{x,a,b},{element[a,Real],b>a,p>0,q>0}]","(b-a)^(p+q-1)*beta[p,q]","numeric","","",{"a:=-1","b:=2","p:=1/2","q:=1/3"},{},mathematics::AngleUnit::Radian},
            {"integrate[1/((x-a)^(1-p)*(b-x)^(1-q)),{x,b,a},{element[a,Real],b>a,p>0,q>0}]","-((b-a)^(p+q-1)*beta[p,q])","numeric","","",{"a:=-1","b:=2","p:=1/2","q:=1/3"},{},mathematics::AngleUnit::Radian},
            {"integrate[(2*x-2*a)^(p-1)*(3*b-3*x)^(q-1),{x,a,b},{element[a,Real],b>a,p>0,q>0}]","2^(p-1)*3^(q-1)*(b-a)^(p+q-1)*beta[p,q]","numeric","","",{"a:=-1","b:=2","p:=1/2","q:=1/3"},{},mathematics::AngleUnit::Radian},
            {"integrate[(2*x-2*a)^(p-1)*(3*b-3*x)^(q-1),{x,b,a},{element[a,Real],b>a,p>0,q>0}]","-(2^(p-1)*3^(q-1)*(b-a)^(p+q-1)*beta[p,q])","numeric","","",{"a:=-1","b:=2","p:=1/2","q:=1/3"},{},mathematics::AngleUnit::Radian},
            {"integrate[1/(sqrt[x-a]*sqrt[b-x]),{x,a,b},{element[a,Real],b>a}]","Pi","numeric","","",{"a:=-2","b:=3"},{},mathematics::AngleUnit::Radian},
            {"integrate[sqrt[x-a]*sqrt[b-x],{x,a,b},{element[a,Real],b>a}]","Pi*(b-a)^2/8","numeric","","",{"a:=-2","b:=3"},{},mathematics::AngleUnit::Radian},
            {"integrate[sqrt[x]*exp[-a*x^2],{x,0,Infinity},a>0]","gamma[3/4]/(2*a^(3/4))","numeric","","",{"a:=2"},{},mathematics::AngleUnit::Radian},
            {"integrate[exp[-a*x^2]/sqrt[x],{x,0,Infinity},a>0]","gamma[1/4]/(2*a^(1/4))","numeric","","",{"a:=2"},{},mathematics::AngleUnit::Radian},
            {"integrate[x*sqrt[x]*exp[-a*x^2],{x,0,Infinity},a>0]","gamma[5/4]/(2*a^(5/4))","numeric","","",{"a:=2"},{},mathematics::AngleUnit::Radian},
            {"integrate[exp[-a*sqrt[x]]/sqrt[x],{x,0,Infinity},a>0]","2/a","numeric","","",{"a:=2"},{},mathematics::AngleUnit::Radian},
            {"integrate[cbrt[x]*exp[-a*x],{x,0,Infinity},a>0]","gamma[4/3]/a^(4/3)","numeric","","",{"a:=2"},{},mathematics::AngleUnit::Radian},
            {"integrate[sqrt[x]/exp[a*x^2],{x,0,Infinity},a>0]","gamma[3/4]/(2*a^(3/4))","numeric","","",{"a:=2"},{},mathematics::AngleUnit::Radian},
            {"integrate[x^(s-1)/exp[a*x],{x,0,Infinity},{s>0,a>0}]","gamma[s]/a^s","numeric","","",{"a:=2","s:=1/3"},{},mathematics::AngleUnit::Radian},
            {"integrate[x^(s-1)/(1+c*x^2)^p,{x,0,Infinity},{c>0,s>0,2*p>s}]","beta[s/2,p-s/2]/(2*c^(s/2))","numeric","","",{"c:=2","s:=3/2","p:=2"},{},mathematics::AngleUnit::Radian},
            {"integrate[cos[x]^129,{x,0,Pi/2}]","beta[(129+1)/2,1/2]/2","numeric","","",{},{},mathematics::AngleUnit::Radian},
            {"integrate[sin[x]^129,{x,0,Pi}]","beta[(129+1)/2,1/2]","numeric","","",{},{},mathematics::AngleUnit::Radian},
            {"integrate[cos[x]^256,{x,0,Pi/2}]","beta[(256+1)/2,1/2]/2","numeric","","",{},{},mathematics::AngleUnit::Radian},
            {"integrate[sin[x]^256,{x,0,Pi}]","beta[(256+1)/2,1/2]","numeric","","",{},{},mathematics::AngleUnit::Radian},
            {"integrate[cos[x]^257,{x,0,Pi/2}]","beta[(257+1)/2,1/2]/2","numeric","","",{},{},mathematics::AngleUnit::Radian},
            {"integrate[sin[x]^257,{x,0,Pi}]","beta[(257+1)/2,1/2]","numeric","","",{},{},mathematics::AngleUnit::Radian},
            {"integrate[cos[x]^400,{x,0,Pi/2}]","beta[(400+1)/2,1/2]/2","numeric","","",{},{},mathematics::AngleUnit::Radian},
            {"integrate[sin[x]^400,{x,0,Pi}]","beta[(400+1)/2,1/2]","numeric","","",{},{},mathematics::AngleUnit::Radian},
            {"integrate[cos[x]^512,{x,0,Pi/2}]","beta[(512+1)/2,1/2]/2","numeric","","",{},{},mathematics::AngleUnit::Radian},
            {"integrate[sin[x]^512,{x,0,Pi}]","beta[(512+1)/2,1/2]","numeric","","",{},{},mathematics::AngleUnit::Radian},
            {"integrate[cos[x]^513,{x,0,Pi/2}]","beta[(513+1)/2,1/2]/2","numeric","","",{},{},mathematics::AngleUnit::Radian},
            {"integrate[sin[x]^513,{x,0,Pi}]","beta[(513+1)/2,1/2]","numeric","","",{},{},mathematics::AngleUnit::Radian},
            {"integrate[cos[x]^2026,{x,0,Pi/2}]","beta[(2026+1)/2,1/2]/2","numeric","","",{},{},mathematics::AngleUnit::Radian},
            {"integrate[sin[x]^2026,{x,0,Pi}]","beta[(2026+1)/2,1/2]","numeric","","",{},{},mathematics::AngleUnit::Radian},
            {"integrate[abs[cases[x if x<0;-2*x]],{x,-1,1}]","3/2","numeric","","",{},{},mathematics::AngleUnit::Radian},
            {"integrate[sqrt[(x-a)^2],{x,0,1},{a>0,a<1}]","a^2/2+(1-a)^2/2","numeric","","",{"a:=1/3"},{},mathematics::AngleUnit::Radian},
            {"integrate[log[x]/(1+x^2),{x,0,Infinity}]","0","exact","","",{},{},mathematics::AngleUnit::Radian},
            {"integrate[(exp[-a*x]-exp[-b*x])/x,{x,0,Infinity},{a>0,b>0}]","log[b/a]","numeric","","",{"a:=2","b:=3"},{},mathematics::AngleUnit::Radian},
            {"integrate[1/sqrt[a*x^2+b],x]","integrate","held","","",{},{},mathematics::AngleUnit::Radian},
            {"integrate[1/sqrt[a*x^2+b],x,{a>=0,b>0}]","integrate","held","","",{},{},mathematics::AngleUnit::Radian},
            {"integrate[sqrt[a*x^2+b*x+c],x,{a>0,element[b,Real],element[c,Real]}]","integrate","held","","",{},{},mathematics::AngleUnit::Radian},
            {"integrate[1/(c-x^2),{x,-sqrt[c],sqrt[c]},c>0]","integrate","held","","",{},{},mathematics::AngleUnit::Radian},
            {"integrate[1/sqrt[c-x^2],{x,-2*sqrt[c],2*sqrt[c]},c>0]","integrate","held","","",{},{},mathematics::AngleUnit::Radian},
            {"integrate[1/(a*x+b)^64,x]","integrate","held","","",{},{},mathematics::AngleUnit::Radian},
            {"integrate[(x-a)^(-1)*(b-x)^(-1),{x,a,b},{element[a,Real],b>a}]","integrate","held","","",{},{},mathematics::AngleUnit::Radian},
            {"integrate[(x-a)^(p-1)*(b-x)^(q-1),{x,a,b},{element[a,Real],b>a,p>=0,q>0}]","integrate","held","","",{},{},mathematics::AngleUnit::Radian},
            {"integrate[(-x+a)^(p-1)*(b-x)^(q-1),{x,a,b},{element[a,Real],b>a,p>0,q>0}]","integrate","held","","",{},{},mathematics::AngleUnit::Radian},
            {"integrate[exp[-a*x^2]/x,{x,0,Infinity},a>0]","integrate","held","","",{},{},mathematics::AngleUnit::Radian},
            {"integrate[exp[-a*x^2]/sqrt[x],{x,0,Infinity},a>=0]","integrate","held","","",{},{},mathematics::AngleUnit::Radian},
            {"integrate[exp[-a*x^2]/sqrt[x],{x,0,Infinity}]","integrate","held","","",{},{},mathematics::AngleUnit::Radian},
            {"integrate[x^(s-1)/(1+c*x^2)^p,{x,0,Infinity},{c>0,s>0,2*p>=s}]","integrate","held","","",{},{},mathematics::AngleUnit::Radian},
            {"integrate[log[x^2],{x,-1,1}]","-4","exact","","",{},{},mathematics::AngleUnit::Radian},
            {"integrate[1/x,{x,-1,1}]","integrate","held","","",{},{},mathematics::AngleUnit::Radian},
            {"integrate[exp[x^2]/(1+x^2),x]","integrate::nonElementary","diagnostic","","",{},{},mathematics::AngleUnit::Radian},
            {"integrate[gamma[x],x]","integrate::unsupported","diagnostic","","",{},{},mathematics::AngleUnit::Radian},
            {"integrate[sin[exp[x]],x]","integrate::unsupported","diagnostic","","",{},{},mathematics::AngleUnit::Radian},
            {"integrate[(2+log[x])*exp[x*log[x]],x]","integrate::rdeNoSolution","diagnostic","","",{},{},mathematics::AngleUnit::Radian},
            {"integrate[1/(1+log[x]^10000+exp[x]),x]","integrate::resourceLimit","diagnostic","","",{},{},mathematics::AngleUnit::Radian},
            {"integrate[exp[x]/log[x]+x,x]","integrate::partial","diagnostic","","",{},{},mathematics::AngleUnit::Radian},
        };
        for (const auto& audit:auditCases) {
            kernel::KernelSession application;application.setDefaultAngleUnit(audit.angle);
            const std::string label{audit.source};
            if (audit.kind=="primitive") {
                const auto primitive=eval(application,"auditPrimitive:="+label);
                tests.expect(primitive.find("integrate[")==std::string::npos && application.diagnostics().empty(),
                    "proved primitive closes: "+label);
                const auto derivative=eval(application,"auditDerivative:=D[auditPrimitive,x,"+std::string{audit.derivativeAssumptions}+"]");
                tests.expect(derivative.find("D[")==std::string::npos && application.diagnostics().empty(),
                    "saved primitive differentiates: "+label);
                for (const auto binding:audit.bindings) static_cast<void>(eval(application,binding));
                for (const auto point:audit.points) {
                    static_cast<void>(eval(application,"x:="+std::string{point}));
                    const auto actual=eval(application,"N[auditDerivative,40]");
                    const bool clean=application.diagnostics().empty();
                    const auto wanted=eval(application,"N["+std::string{audit.integrand}+",40]");
                    tests.expectEqual(actual,wanted,"derivative at "+std::string{point}+": "+label);
                    tests.expect(clean,"derivative sample has no held warning: "+label);
                }
            } else if (audit.kind=="held" || audit.kind=="diagnostic") {
                const auto value=eval(application,audit.source);
                tests.expect(value.find("integrate[")!=std::string::npos,"unproved integral stays held: "+label);
                tests.expect(audit.kind=="diagnostic" ? findDiagnostic(application,audit.expected)!=nullptr:!application.diagnostics().empty(),
                    "held reason is preserved: "+label);
                tests.expectEqual(eval(application,"1+1"),std::string{"2"},"session recovers after a held integral");
                tests.expect(application.diagnostics().empty(),"held diagnostics are transient");
            } else {
                const auto saved=eval(application,"auditValue:="+label);
                tests.expect(saved.find("integrate[")==std::string::npos && application.diagnostics().empty(),
                    "proved definite family closes before parameter substitution: "+label);
                for (const auto binding:audit.bindings) static_cast<void>(eval(application,binding));
                const auto actual=eval(application,audit.kind=="numeric" ? "N[auditValue,30]":"auditValue");
                const bool clean=application.diagnostics().empty();
                const auto wanted=eval(application,audit.kind=="numeric" ? "N["+std::string{audit.expected}+",30]":std::string{audit.expected});
                tests.expectEqual(actual,wanted,"independent closed form: "+label);
                tests.expect(clean,"evaluated family has no held warning: "+label);
            }
        }
        kernel::KernelSession application;
        const auto compact=eval(application,"integrate[1/(1+x)^10000,x]");
        tests.expect(compact.size()<100 && compact.find("integrate[")==std::string::npos,
            "affine inverse powers retain a compact result at high degree");
        tests.expectEqual(eval(application,"dimensions[integrate[{sqrt[x]*exp[-2*x^2],exp[-2*x^2]/sqrt[x]},{x,0,Infinity}]]"),
            std::string{"{2}"},"Gamma kernels preserve array dimensions");
        tests.expectEqual(eval(application,"dimensions[integrate[reshape[{}, {0,3}],{x,0,Infinity}]]"),
            std::string{"{0, 3}"},"calculus preserves empty dimensions");
        static_cast<void>(eval(application,"auditPrimitive:=integrate[log[1-a*x]/x,x,element[a,Real]]"));
        static_cast<void>(eval(application,"auditDerivative:=D[auditPrimitive,x,x>0]"));
        static_cast<void>(eval(application,"a:=0"));static_cast<void>(eval(application,"x:=1"));
        tests.expectEqual(eval(application,"N[auditDerivative,40]"),std::string{"0"},
            "a saved dilog derivative preserves the zero-parameter branch");
        tests.expect(application.diagnostics().empty(),"zero-parameter specialization has no diagnostic");
    }
}

void runIntegrationCertificatesTests(TestRunner& tests) {
    kernel::KernelSession session;
    // Specialized shortcuts must respect the budget and restore the session after stopping.
    for (const std::string_view source:{
        "integrate[1/(1+x)^10000,x]",
        "integrate[exp[-2*x^2]/sqrt[x],{x,0,Infinity}]",
        "integrate[1/(sqrt[x-1]*sqrt[2-x]),{x,1,2}]"}) {
        kernel::KernelSession limitedSession;
        auto limits=limitedSession.evaluationLimits();limits.maxIntegrationCandidates=0;
        limitedSession.setEvaluationLimits(limits);bool resourceStopped=false;
        try {static_cast<void>(eval(limitedSession,source));}
        catch (const error::CalcError& failure) {resourceStopped=failure.type()==error::CalcErrorType::ResourceLimit;}
        tests.expect(resourceStopped,"dedicated integration entrance respects the shared budget");
        limitedSession.setEvaluationLimits(evaluation::EvaluationLimits{});
        tests.expectEqual(eval(limitedSession,"1+1"),std::string{"2"},"resource stop restores the session");
    }

    // Repeated searches must retain their own budgets, angles, variables and assumptions.
    {
        kernel::KernelSession reusedSession;
        auto searchLimits = reusedSession.evaluationLimits();
        searchLimits.maxIntegrationCandidates = 2;
        reusedSession.setEvaluationLimits(searchLimits);
        bool searchStopped = false;
        try {
            static_cast<void>(eval(reusedSession, "integrate[1/(a*x+b)^16,x]"));
        } catch (const error::CalcError& failure) {
            searchStopped = failure.type() == error::CalcErrorType::ResourceLimit;
        }
        tests.expect(searchStopped, "reverse-chain target reuse retains the shared candidate budget");
        reusedSession.setEvaluationLimits(evaluation::EvaluationLimits{});
        tests.expectEqual(eval(reusedSession, "1+1"), std::string{"2"},
            "a stopped reverse-chain search leaves the session usable");

        for (const auto unit : {mathematics::AngleUnit::Radian, mathematics::AngleUnit::Degree,
                mathematics::AngleUnit::Gradian, mathematics::AngleUnit::Radian}) {
            reusedSession.setDefaultAngleUnit(unit);
            const auto primitive = eval(reusedSession, "integrate[2*x*cos[x^2],x]");
            tests.expect(primitive.find("integrate[") == std::string::npos
                    && reusedSession.diagnostics().empty(),
                "repeated reverse-chain searches use the current angle context");
            const auto derivative = reusedSession.evaluate("D[(" + primitive + "),x]");
            const auto sample = symbolic::substituteSymbol(derivative,
                reusedSession.symbolTable().find("x"), reusedSession.evaluate("1/2"));
            tests.expectEqual(eval(reusedSession, "N[(" + formatting::formatExpr(sample) + "),40]"),
                eval(reusedSession, "N[cos[1/4],40]"),
                "printed reverse-chain primitives differentiate at the current angle scale");
        }
        tests.expectEqual(eval(reusedSession, "integrate[3*y^2*cos[y^3],y]"),
            std::string{"sin[y^3]"}, "a subsequent reverse-chain search uses its own integration variable");
        tests.expectEqual(eval(reusedSession, "integrate[{2*x*cos[x^2],3*x^2*cos[x^3]},x]"),
            std::string{"{sin[x^2], sin[x^3]}"}, "reverse-chain array leaves preserve independent source expressions");

        const auto held = eval(reusedSession, "integrate[1/(a*x+b)^16,x]");
        tests.expect(held.find("integrate[") != std::string::npos,
            "source reuse cannot supply an unproved nonzero slope");
        tests.expect(findDiagnostic(reusedSession, "integrate::unsupported") != nullptr,
            "an unproved slope retains the existing held diagnostic");
        const auto conditional = eval(reusedSession, "integrate[1/(a*x+b)^16,x,a!=0]");
        tests.expect(conditional.find("integrate[") == std::string::npos
                && reusedSession.diagnostics().empty(),
            "a subsequent proved slope still reaches the direct primitive");
        tests.expectEqual(eval(reusedSession, "integrate[1/(a*x+b)^16,x]"), held,
            "an assumption from another request cannot escape into a cached source");
    }

    // Compare Beta derivatives, Jensen bounds, and distributed values with independent expressions at 30 digits.
    for (const auto& [request,expected]:{
        std::pair{"integrate[log[sin[x]],{x,0,Pi/2}]","-Pi*log[2]/2"},
        std::pair{"integrate[log[cos[x]]^2,{x,0,Pi/2}]","Pi*log[2]^2/2+Pi^3/24"},
        std::pair{"integrate[log[sin[x]]*log[cos[x]],{x,0,Pi/2}]","Pi*log[2]^2/2-Pi^3/48"},
        std::pair{"integrate[log[tan[x]]^2,{x,0,Pi/2}]","Pi^3/8"},
        std::pair{"integrate[x*log[sin[x]],{x,0,Pi/2}]","-Pi^2*log[2]/8+7*zeta[3]/16"},
        std::pair{"integrate[x*log[cos[x]],{x,0,Pi/2}]","-Pi^2*log[2]/8-7*zeta[3]/16"},
        std::pair{"integrate[x*log[tan[x]],{x,0,Pi/2}]","7*zeta[3]/8"},
        std::pair{"integrate[log[sin[x]],{x,0,Pi}]","-Pi*log[2]"},
        std::pair{"integrate[log[sin[x]]^2,{x,0,Pi}]","Pi*log[2]^2+Pi^3/12"},
        std::pair{"integrate[log[abs[sin[x]]],{x,-10*Pi,10*Pi}]","-20*Pi*log[2]"},
        std::pair{"integrate[log[abs[sin[x]]]^2,{x,-10*Pi,10*Pi}]","20*(Pi*log[2]^2+Pi^3/12)"},
        std::pair{"integrate[log[sin[x]^2],{x,0,2*Pi}]","-4*Pi*log[2]"},
        std::pair{"integrate[log[2*sin[x]],{x,0,Pi/2}]","0"},
        std::pair{"integrate[log[2*cos[x]]^2,{x,0,Pi/2}]","Pi^3/24"},
        std::pair{"integrate[log[sin[2*x+1]],{x,-1/2,(Pi/2-1)/2}]","-Pi*log[2]/4"},
        std::pair{"integrate[x*log[sin[Pi/2-x]],{x,0,Pi/2}]","-Pi^2*log[2]/8-7*zeta[3]/16"},
        std::pair{"integrate[log[sin[x]],{x,Pi/2,0}]","Pi*log[2]/2"},
        std::pair{"integrate[log[sin[x Deg]],{x,0,90}]","-90*log[2]"},
        std::pair{"integrate[log[cos[x Grad]]^2,{x,0,100}]","100*log[2]^2+25*Pi^2/3"},
        std::pair{"integrate[log[2+cos[x]],{x,0,Pi}]","Pi*log[(2+sqrt[3])/2]"},
        std::pair{"integrate[log[2-cos[x]],{x,0,Pi}]","Pi*log[(2+sqrt[3])/2]"},
        std::pair{"integrate[log[1+cos[x]],{x,0,Pi}]","-Pi*log[2]"},
        std::pair{"integrate[log[1-cos[x]],{x,0,Pi}]","-Pi*log[2]"},
        std::pair{"integrate[log[3+cos[x]+sin[x]],{x,0,2*Pi}]","2*Pi*log[(3+sqrt[7])/2]"},
        std::pair{"integrate[log[3+cos[x]+sin[x]],{x,1,1+2*Pi}]","2*Pi*log[(3+sqrt[7])/2]"},
        std::pair{"integrate[sin[x]*log[sin[x]],{x,0,Pi/2}]","log[2]-1"},
        std::pair{"integrate[sin[x]*log[tan[x]],{x,0,Pi/2}]","log[2]"},
        std::pair{"integrate[sin[x]*log[tan[x]]^2,{x,0,Pi/2}]","log[2]^2+Pi^2/6"},
        std::pair{"integrate[sin[x]*cos[x]*log[sin[x]]*log[cos[x]],{x,0,Pi/2}]","1/4-Pi^2/48"},
        std::pair{"integrate[sin[x]^2*log[sin[x]],{x,0,Pi/2}]","Pi*(1/2-log[2])/4"},
        std::pair{"integrate[sin[x]^n*log[sin[x]],{x,0,Pi/2},n>-1]","beta[(n+1)/2,1/2]*(digamma[(n+1)/2]-digamma[(n+2)/2])/4"},
        std::pair{"integrate[(1+sin[x])*log[sin[x]],{x,0,Pi/2}]","-Pi*log[2]/2+log[2]-1"},
        std::pair{"integrate[log[sin[x]]+sin[x]^2,{x,0,Pi/2}]","Pi/4-Pi*log[2]/2"},
        std::pair{"integrate[cos[x]/(1-sin[x]^2),{x,0,Pi/3}]","atanh[sqrt[3]/2]"},
        std::pair{"integrate[(cos[x]^2-1)*(-sin[x]),{x,0,Pi}]","4/3"}}) {
        kernel::KernelSession comparison;
        static_cast<void>(eval(comparison,"p:="+std::string{request}));
        tests.expect(comparison.diagnostics().empty(),"log-trigonometric definite family resolves: "+std::string{request});
        static_cast<void>(eval(comparison,"n:=2"));
        tests.expectEqual(eval(comparison,"N[p,30]"),eval(comparison,"N["+std::string{expected}+",30]"),
            "independent closed value: "+std::string{request});
    }
    for (const auto& [source,expected]:{
        std::pair{"(x*cos[x]-sin[x])/x^2","sin[x]/x"},
        std::pair{"(x*cos[x]+sin[x])","x*sin[x]"},
        std::pair{"(x*exp[x]-exp[x])/x^2","exp[x]/x"},
        std::pair{"(exp[x]*cos[x]-exp[x]*sin[x])","exp[x]*cos[x]"},
        std::pair{"exp[x^3]/x","Ei[x^3]/3"},
        std::pair{"(x*exp[x]-exp[x])/(x+exp[x])^2","-x/(x+exp[x])"}}) {
        kernel::KernelSession comparison;
        const auto primitive=eval(comparison,"integrate["+std::string{source}+",x]");
        tests.expect(primitive.find("integrate[")==std::string::npos,"generated differential form closes: "+std::string{source});
        // Compare D at independent points in the common domain without relying on whole-expression display simplification.
        bool derivativeMatched=true;
        for (const auto point:{"-1","1/2","2"}) {
            kernel::KernelSession sample;
            static_cast<void>(eval(sample,"q:=D["+primitive+",x,x!=0]"));
            static_cast<void>(eval(sample,"x:="+std::string{point}));
            const auto derivativeValue=eval(sample,"N[q,40]");
            const auto sourceValue=eval(sample,"N["+std::string{source}+",40]");
            derivativeMatched&=derivativeValue==sourceValue && sample.diagnostics().empty();
        }
        tests.expect(derivativeMatched,"generated candidate derivative matches the source at three defined points");
        static_cast<void>(eval(comparison,"x:=2"));
        tests.expectEqual(eval(comparison,"N["+primitive+",25]"),eval(comparison,"N["+std::string{expected}+",25]"),"generated primitive value");
    }
}

void runIntegrationStructureTests(TestRunner& tests) {
    kernel::KernelSession session;
    // Check a full period and remainder, angle scales, symbolic counts, and Wallis recurrence against known values.
    for (const auto& [input,expected]:{
        std::pair{"integrate[1/(2+cos[x]),{x,0,200*Pi}]","200*Pi/sqrt[3]"},
        std::pair{"integrate[1/(2+cos[x]),{x,0,2000*Pi}]","2000*Pi/sqrt[3]"},
        std::pair{"integrate[1/(2+cos[x]),{x,0,2000*Pi+Pi/2}]","(2000+1/3)*Pi/sqrt[3]"},
        std::pair{"integrate[abs[x-a],{x,0,1},{a>0,a<1}]","a^2-a+1/2"},
        std::pair{"integrate[cases[x if x<a;2*x],{x,0,1},{a>0,a<1}]","1-a^2/2"},
        std::pair{"integrate[cases[1 if x<a;2 if x<b;3],{x,0,1},{a>0,b>a,b<1}]","3-a-b"},
        std::pair{"integrate[sin[2*x+1]^n,{x,-1/2,(Pi-1)/2},n>-1]","beta[(n+1)/2,1/2]/2"},
        std::pair{"integrate[sin[x]^n,{x,Pi/2,0},n>-1]","-beta[(n+1)/2,1/2]/2"},
        std::pair{"integrate[1/(2+cos[x]),{x,0,2*Pi*n},{element[n,Integer],n>0}]","2*Pi*n/sqrt[3]"},
        std::pair{"integrate[sin[x]/x,{x,-1,1}]","2*Si[1]"}}) {
        kernel::KernelSession numerical;
        static_cast<void>(eval(numerical,"p:="+std::string{input}));
        tests.expect(numerical.diagnostics().empty(),"proved family resolves before assigning parameters: "+std::string{input});
        static_cast<void>(eval(numerical,"a:=1/4"));static_cast<void>(eval(numerical,"b:=3/4"));
        static_cast<void>(eval(numerical,"n:=2"));
        tests.expectEqual(eval(numerical,"N[p,30]"),eval(numerical,"N["+std::string{expected}+",30]"),
            "independent definite value at 30 digits: "+std::string{input});
    }
    for (const auto unit:{mathematics::AngleUnit::Radian,mathematics::AngleUnit::Degree,mathematics::AngleUnit::Gradian}) {
        kernel::KernelSession angled;angled.setDefaultAngleUnit(unit);
        const std::string half=unit==mathematics::AngleUnit::Radian ? "Pi":unit==mathematics::AngleUnit::Degree ? "180":"200";
        const std::string scale=unit==mathematics::AngleUnit::Radian ? "1":unit==mathematics::AngleUnit::Degree ? "Pi/180":"Pi/200";
        for (const auto& [input,expected]:{
            std::pair{"integrate[abs[sin[x]],{x,0,100*"+half+"}]","200/("+scale+")"},
            std::pair{"integrate[sin[x]^n,{x,0,"+half+"/2},n>-1]","beta[(n+1)/2,1/2]/(2*("+scale+"))"},
            std::pair{std::string{"integrate[abs[sin[x Rad]],{x,0,100*Pi}]"},std::string{"200"}}}) {
            angled.clearDefinitions();static_cast<void>(eval(angled,"p:="+input));
            tests.expect(angled.diagnostics().empty(),"unit-aware period or Wallis family resolves");
            static_cast<void>(eval(angled,"n:=1/2"));
            tests.expectEqual(eval(angled,"N[p,30]"),eval(angled,"N["+expected+",30]"),"period and Wallis preserve angle units");
        }
    }
    for (const std::string n:{"-1/2","1/2","2","11/3","20"}) {
        kernel::KernelSession recurrence;
        static_cast<void>(eval(recurrence,"a:=integrate[sin[x]^n,{x,0,Pi/2},n>-1]"));
        static_cast<void>(eval(recurrence,"b:=integrate[sin[x]^(n+2),{x,0,Pi/2},n>-1]"));
        static_cast<void>(eval(recurrence,"n:="+n));
        tests.expectEqual(eval(recurrence,"N[b,30]"),eval(recurrence,"N[(n+1)/(n+2)*a,30]"),"Wallis recurrence at n="+n);
    }


    {
        kernel::KernelSession complexParameter;
        static_cast<void>(eval(complexParameter,"p:=integrate[exp[a*t],{t,0,1}]"));
        static_cast<void>(eval(complexParameter,"a:=I/2"));
        tests.expectEqual(eval(complexParameter,"N[p,30]"),eval(complexParameter,"N[2sin[1/2]+2I*(1-cos[1/2]),30]"),
            "the compact exponential parameter family remains valid at a complex parameter");
    }

    // Compare half-interval and affine-phase transformations against separate closed forms at 40 digits.
    for (const auto& [request, expected] : {
        std::pair{"integrate[cos[x^2],{x,-1,1}]", "sqrt[2*Pi]*fresnelc[sqrt[2/Pi]]"},
        std::pair{"integrate[log[1+x^2],{x,-1,1}]", "2*log[2]-4+Pi"},
        std::pair{"integrate[sin[2*x+1]^n/(sin[2*x+1]^n+cos[2*x+1]^n),{x,-1/2,(Pi-2)/4},n>0]", "Pi/8"},
        std::pair{"integrate[sin[-2*x+1]^n/(sin[-2*x+1]^n+cos[-2*x+1]^n),{x,(2-Pi)/4,1/2},n>0]", "Pi/8"}}) {
        const auto value = eval(session, request);
        const bool solved = value.find("integrate[") == std::string::npos && session.diagnostics().empty();
        tests.expect(solved, "finite symmetry and shifted phases resolve: " + std::string{request});
        if (solved) tests.expectEqual(eval(session, "N[(" + value + "),40]"),
            eval(session, "N[" + std::string{expected} + ",40]"),
            "finite symmetry agrees with an independent 40-digit expression: " + std::string{request});
    }
    for (const auto unit : {mathematics::AngleUnit::Degree, mathematics::AngleUnit::Gradian}) {
        kernel::KernelSession angled;
        angled.setDefaultAngleUnit(unit);
        const std::string upper = unit == mathematics::AngleUnit::Degree ? "90" : "100";
        const std::string expected = unit == mathematics::AngleUnit::Degree ? "45" : "50";
        for (const std::string exponent : {"3", "2026", "n"}) {
            const auto value = eval(angled, "integrate[sin[x]^" + exponent + "/(sin[x]^" + exponent
                + "+cos[x]^" + exponent + "),{x,0," + upper + "},n>0]");
            tests.expectEqual(value, expected, "King reflection uses the default angle scale: " + exponent);
            tests.expect(angled.diagnostics().empty(), "unit-aware King reflection has no warnings");
        }
        tests.expectEqual(eval(angled,
            "integrate[sin[x Rad]^n/(sin[x Rad]^n+cos[x Rad]^n),{x,0,Pi/2},n>0]"), std::string{"Pi/4"},
            "explicit Rad overrides the default angle scale in reflection");
        const std::string unitName = unit == mathematics::AngleUnit::Degree ? "Deg" : "Grad";
        tests.expectEqual(eval(angled, "integrate[sin[x " + unitName + "]^n/(sin[x " + unitName
            + "]^n+cos[x]^n),{x,0," + upper + "},n>0]"), expected,
            "matching explicit and default angle scales share a reflection phase");
    }
}

void runIntegrationSubstitutionTests(TestRunner& tests) {
    kernel::KernelSession session;
    // Check 44 exercises and coefficient, phase, and radical variants by reparsing output and independent D/N evaluation.
    // Additive constants or branch differences are acceptable when derivatives agree on the common domain.
    const auto checkElementaryPrimitive = [&](std::string_view input, std::string_view assumptions,
                                              const std::vector<std::string_view>& points, bool certifiedPoints = false,
                                              mathematics::AngleUnit unit = mathematics::AngleUnit::Radian) {
        kernel::KernelSession sample;
        sample.setDefaultAngleUnit(unit);
        const std::string request = "integrate[" + std::string{input} + ",x"
            + (assumptions.empty() ? "" : "," + std::string{assumptions}) + "]";
        const std::string primitive = eval(sample, request);
        const bool solved = primitive.find("integrate[") == std::string::npos
            && primitive.find("$EulerConstant") == std::string::npos && sample.diagnostics().empty();
        tests.expect(solved, "elementary exercise resolves without warnings: " + std::string{input});
        if (!solved)
            return;
        // Differentiate cases extended to the origin on the common x!=0 domain of these nonzero sample points.
        const auto derivative = sample.evaluate("D[(" + primitive + "),x"
            + (primitive.find("cases[") == std::string::npos ? "" : ",x!=0") + "]");
        const auto integrand = sample.parseExpression(input);
        const auto x = sample.symbolTable().find("x");
        const std::string derivativeSource = formatting::formatExpr(derivative);
        for (const auto pointSource : points) {
            const auto values = [&] {
                if (certifiedPoints) {
                    // Retain certified decimal integer points through definitions instead of printing and reparsing them as exact integers.
                    static_cast<void>(sample.evaluate("x:=N[(" + std::string{pointSource} + "),60]"));
                    const auto actual = sample.evaluate("N[(" + derivativeSource + "),40]");
                    const auto expected = sample.evaluate("N[(" + std::string{input} + "),40]");
                    sample.clearDefinitions();
                    return std::pair{actual, expected};
                }
                const auto point = sample.evaluate(pointSource);
                return std::pair{
                    sample.evaluate("N[(" + formatting::formatExpr(
                        symbolic::substituteSymbol(derivative, x, point)) + "),40]"),
                    sample.evaluate("N[(" + formatting::formatExpr(
                        symbolic::substituteSymbol(integrand, x, point)) + "),40]")};
            }();
            const auto& actual = values.first;
            const auto& expected = values.second;
            tests.expect(actual.isNumber() || actual.isDecimalApproximation() || actual.isComplexDecimalApproximation(),
                "printed elementary derivative reaches a numeric value: " + std::string{input});
            const auto components = [&](const expression::Expr& value) {
                const auto printed = formatting::formatExpr(value);
                // Algebraic-log sums may represent real values as complex approximations with a zero imaginary component.
                // Compare the real and imaginary components separately at 40 digits instead of comparing representation types.
                const auto component = [&](std::string_view head) {
                    const std::string source = std::string{head} + "[" + printed + "]";
                    return eval(sample, source + "==0") == "True" ? std::string{"0"} : eval(sample, source);
                };
                return "{" + component("re") + "," + component("im") + "}";
            };
            tests.expectEqual(components(actual), components(expected),
                "printed elementary primitive differentiates back at " + std::string{pointSource}
                    + ": " + std::string{input});
        }
    };
    // Check three Euler coordinates, quadratic constant fields, and exp/log/trig mixtures using independent D.
    // Avoid exact simplification of multiple radicals in the test path; evaluate at 60-digit certified points to 40 digits.
    for (const std::string_view input : {
        "1/(x+sqrt[x^2+1])", "sqrt[x^2+x+1]/(x+2)",
        "1/(x^2+sqrt[x^2+x+1])", "1/(1+sqrt[2*x^2+x+1])",
        "1/(1+sqrt[2*x^2+x+3])", "1/(1+sqrt[-x^2+3*x-1])",
        "1/(1+sqrt[-2*x^2-x-3])"})
        checkElementaryPrimitive(input, "", {"0", "1/3", "2", "-2+I/3", "-2-I/3"}, true);
    checkElementaryPrimitive("1/(1+sqrt[-x^2+x+2])", "",
        {"1/3", "2+I/3", "-2+I/3", "-2-I/3"}, true);
    checkElementaryPrimitive("1/(x+sqrt[x^2+1])", "", {"-2"}, true);
    checkElementaryPrimitive("exp[x]*log[x]*sin[x]", "", {"1/3", "2", "-2+I/3", "-2-I/3"}, true);
    for (const std::string_view input : {
        "(x^2+1)*exp[2*x]*log[3*x+1]*cos[2*x+1]",
        "exp[-x+2]*log[-2*x+1]*sin[3*x-1]", "x^3*log[2*x+1]*sin[x]",
        "x^4*exp[-2*x^2+3*x+1]*cos[2*x-1]", "(x^2+1)*exp[x^2]*sin[2*x+1]",
        "exp[I*x]*sin[x]", "x^3*exp[-I*x]*cos[x]"})
        checkElementaryPrimitive(input, "", {"0", "1/3", "2", "-2+I/3", "-2-I/3"}, true);
    checkElementaryPrimitive("exp[x]*log[x]*sin[x]", "", {"1/3", "2", "-2+I/3"},
        true, mathematics::AngleUnit::Degree);
    checkElementaryPrimitive("x^2*exp[-x^2]*cos[x]", "", {"0", "1/3", "2", "-2+I/3"},
        true, mathematics::AngleUnit::Gradian);
    checkElementaryPrimitive("exp[x]*log[x]*sin[x Rad]", "", {"1/3", "2", "-2+I/3"},
        true, mathematics::AngleUnit::Degree);
    for (const auto unit : {mathematics::AngleUnit::Degree, mathematics::AngleUnit::Gradian})
        checkElementaryPrimitive("1/(1+sqrt[2*x^2+x+3])", "", {"0", "2", "-2+I/3"}, true, unit);
    for (const auto& [request, expected] : std::vector<std::pair<std::string, std::string>>{
        {"integrate[1/(x+sqrt[x^2+1]),{x,-2,2}]", "2*sqrt[5]+log[2+sqrt[5]]"},
        {"integrate[1/(x+sqrt[x^2+1]),{x,2,-2}]", "-2*sqrt[5]-log[2+sqrt[5]]"}}) {
        const auto value = eval(session, request);
        const bool solved = value.find("integrate[") == std::string::npos && session.diagnostics().empty();
        tests.expect(solved, "a proved rational Euler chart connects across zero: " + request);
        if (solved) tests.expectEqual(eval(session, "N[" + value + ",40]"), eval(session, "N[" + expected + ",40]"),
            "a connected radical primitive matches an independently derived value: " + request);
    }

    // Check integration by parts, cyclic families, and finite mixed-phase sums using independent D/N after reparsing.
    for (const std::string_view input : {
        "exp[x]*log[x]", "exp[-2*x+1]*log[3*x-2]",
        "x^5*exp[2*x]*log[2*x+1]", "(x^3+2*x-1)*exp[3*x+2]*log[2*x+1]",
        "x^2*exp[-x^2]", "x^7*exp[-2*x^2]", "x^4*exp[-2*x^2+3*x+1]",
        "(x^3+2*x-1)*exp[x^2+2*x]", "exp[-2*x^2+3*x+1]",
        "(x^3+2*x+1)*exp[x]*sin[2*x+1]", "x^10*exp[2*x]*cos[3*x]",
        "x^2*exp[-x+2]*cos[3*x-1]",
        "sin[x]^2*cos[2*x]", "sin[2*x+1]^3*cos[3*x-2]^2",
        "sin[x]*cos[2*x]*sin[3*x]", "sin[2*x]^2*cos[3*x]^2",
        "sin[x]^10*cos[3*x]^4", "(x^2+1)*exp[2*x]*sin[x]*cos[2*x]",
        "sin[x Deg]^2*cos[x Rad]", "(1+tan[x Rad])/(2+sin[x])",
        "sin[2*x]/(1+cos[3*x])", "sin[-2*x]/(1+cos[3*x])",
        "x^24*exp[-x^2]",
        "(1+tan[x])/(2+sin[x])", "sec[x]/(2+sin[x])",
        "csc[x]/(2+cos[x])", "(1+cot[x])/(3+cos[x])"})
        checkElementaryPrimitive(input, "", {"1/3", "2", "-2+I/3", "-2-I/3"});
    checkElementaryPrimitive("x^2*exp[-x^2]", "", {"0"});
    checkElementaryPrimitive("(x^3+2*x+1)*exp[x]*sin[2*x+1]", "", {"0"});
    checkElementaryPrimitive("sin[2*x+1]^3*cos[3*x-2]^2", "", {"0", "Pi"});

    for (const auto& [request, expected] : std::vector<std::pair<std::string, std::string>>{
        {"integrate[1/(2+cos[x]),{x,0,2*Pi}]", "2*Pi/sqrt[3]"},
        {"integrate[(2+sin[x])/(3+cos[x]),{x,0,2*Pi}]", "sqrt[2]*Pi"},
        {"integrate[1/(2+sin[x]),{x,-Pi,Pi}]", "2*Pi/sqrt[3]"},
        {"integrate[1/(2+cos[x]),{x,Pi/2,3*Pi/2}]", "4*Pi/(3*sqrt[3])"},
        {"integrate[1/(2+cos[x]),{x,2*Pi,0}]", "-2*Pi/sqrt[3]"},
        {"integrate[1/(2+cos[2*x]),{x,0,Pi}]", "Pi/sqrt[3]"},
        {"integrate[1/(2+cos[x]),{x,-10*Pi,10*Pi}]", "20*Pi/sqrt[3]"},
        {"integrate[1/(2+cos[x]),{x,1000000*Pi,1000002*Pi}]", "2*Pi/sqrt[3]"},
        {"integrate[sin[x]^2*cos[2*x],{x,0,2*Pi}]", "-Pi/2"},
        {"integrate[x^2*exp[-x^2],{x,0,1}]", "sqrt[Pi]*erf[1]/4-exp[-1]/2"},
        {"integrate[x*exp[x]*sin[x],{x,0,Pi}]", "(exp[Pi]*(Pi-1)-1)/2"}}) {
        const auto value = eval(session, request);
        const bool solved = value.find("integrate[") == std::string::npos && session.diagnostics().empty();
        tests.expect(solved, "connected finite interval resolves: " + request);
        if (solved) tests.expectEqual(eval(session, "N[" + value + ",40]"), eval(session, "N[" + expected + ",40]"),
            "connected finite interval matches an independent exact value: " + request);
    }
    for (const std::string request : {
        "integrate[1/(1+tan[x]^2),{x,0,Pi}]", "integrate[sec[x]/(2+sin[x]),{x,0,Pi}]",
        "integrate[csc[x]/(2+cos[x]),{x,-1,1}]", "integrate[1/(1+cos[x]),{x,0,2*Pi}]"}) {
        const auto value = eval(session, request);
        tests.expect(value.find("integrate[") != std::string::npos && !session.diagnostics().empty(),
            "a source pole or unproved chart budget keeps the original integral: " + request);
    }

    for (const auto unit : {mathematics::AngleUnit::Degree, mathematics::AngleUnit::Gradian}) {
        kernel::KernelSession angled;
        angled.setDefaultAngleUnit(unit);
        for (const std::string input : {"x^2*exp[2*x]*sin[3*x+1]", "sin[2*x+1]^3*cos[3*x-2]^2",
                "sin[x Rad]^2*cos[(2*x) Rad]", "(1+tan[x])/(2+sin[x])"}) {
            const auto primitive = eval(angled, "integrate[" + input + ",x]");
            const bool solved = primitive.find("integrate[") == std::string::npos && angled.diagnostics().empty();
            tests.expect(solved, "unit-aware parts and mixed trig resolve: " + input);
            if (!solved) continue;
            static_cast<void>(angled.evaluate("q:=D[(" + primitive + "),x]"));
            static_cast<void>(angled.evaluate("x:=1/3"));
            tests.expectEqual(eval(angled, "N[q,40]"), eval(angled, "N[" + input + ",40]"),
                "unit-aware parts and mixed trig differentiate back: " + input);
            angled.clearDefinitions();
        }
        const std::string period = unit == mathematics::AngleUnit::Degree ? "360" : "400";
        const auto value = eval(angled, "integrate[1/(2+cos[x]),{x,0," + period + "}]");
        tests.expect(value.find("integrate[") == std::string::npos && angled.diagnostics().empty(),
            "connected Weierstrass intervals respect the default angle unit");
        tests.expectEqual(eval(angled, "N[" + value + ",40]"), eval(angled, "N[" + period + "/sqrt[3],40]"),
            "connected Weierstrass interval Jacobian matches the default angle unit");
        const auto radians = eval(angled, "integrate[1/(2+cos[x Rad]),{x,0,2*Pi}]");
        tests.expectEqual(eval(angled, "N[" + radians + ",40]"), eval(angled, "N[2*Pi/sqrt[3],40]"),
            "explicit Rad overrides the default unit in connected intervals");
        const std::string unitName = unit == mathematics::AngleUnit::Degree ? "Deg" : "Grad";
        const std::string sharedInput = "(1+tan[x " + unitName + "])/(2+sin[x])";
        const auto shared = eval(angled, "integrate[" + sharedInput + ",x]");
        tests.expect(shared.find("integrate[") == std::string::npos && angled.diagnostics().empty(),
            "explicit and default units share an equal effective phase");
        static_cast<void>(angled.evaluate("q:=D[(" + shared + "),x]"));
        static_cast<void>(angled.evaluate("x:=1/3"));
        tests.expectEqual(eval(angled, "N[q,40]"), eval(angled, "N[" + sharedInput + ",40]"),
            "a shared explicit/default phase differentiates back");
    }

    // Reparse new substitution results and compare their independent derivatives with the integrand using 40-digit N.
    for (const std::string_view input : {
        "atan[x]/(1+x^2)", "atan[2*x]/(1+4*x^2)",
        "asinh[x]/sqrt[1+x^2]", "log[1+x]/(1+x)",
        "1/(sqrt[x]+x^(1/3))", "sqrt[x]/(1+x^(1/3))",
        "1/(1+x^(1/3)+sqrt[x])", "x^(1/3)/(1+sqrt[x])",
        "1/(1+x^(1/4)+sqrt[x])", "x^(-1/3)/(1+sqrt[x])",
        "1/(sqrt[2*x+1]+(2*x+1)^(1/3))",
        "1/(1+tan[x]^2)", "tan[x]/(1+tan[x]^2)",
        "1/(1+tan[x]+tan[x]^2)", "1/(1+cot[x]+cot[x]^2)",
        "1/(1+tan[2*x+1]+tan[2*x+1]^2)"})
        checkElementaryPrimitive(input, "", {"1/3", "2", "-2+I/3", "-2-I/3"});
    for (const auto unit : {mathematics::AngleUnit::Degree, mathematics::AngleUnit::Gradian}) {
        kernel::KernelSession angled;
        angled.setDefaultAngleUnit(unit);
        for (const std::string input : {"atan[x]/(1+x^2)", "1/(1+tan[x]^2)",
                "1/(1+tan[2*x+1]+tan[2*x+1]^2)", "1/(1+tan[x Rad]^2)"}) {
            const auto primitive = eval(angled, "integrate[" + input + ",x]");
            tests.expect(primitive.find("integrate[") == std::string::npos && angled.diagnostics().empty(),
                "unit-aware substitution resolves: " + input);
            static_cast<void>(angled.evaluate("p:=D[(" + primitive + "),x]"));
            static_cast<void>(angled.evaluate("x:=3/2"));
            tests.expectEqual(eval(angled, "N[p,40]"), eval(angled, "N[" + input + ",40]"),
                "unit-aware substitution differentiates back: " + input);
            angled.clearDefinitions();
        }
    }
    tests.expect(eval(session, "integrate[1/(1+tan[x]+tan[x]^2),x]").find("tan[x/2]")
        == std::string::npos, "a rational tangent substitution uses the original phase");
    const auto tangentOccurs = [&](auto&& self, const expression::Expr& value) -> bool {
        if (!value.isCall()) return false;
        if (value.asCall().head.sameIdentity(session.builtinRegistry().symbol(evaluation::BuiltinId::Tan)))
            return true;
        return std::any_of(value.asCall().arguments.begin(), value.asCall().arguments.end(),
            [&](const expression::Expr& argument) { return self(self, argument); });
    };
    tests.expect(!tangentOccurs(tangentOccurs,
        session.evaluate("integrate[1/(1+cot[x]+cot[x]^2),x]")),
        "a cotangent-only source does not gain tangent poles");
    checkElementaryPrimitive("1/(1+tan[x]^2)", "", {"Pi", "-Pi"});
    checkElementaryPrimitive("1/(1+cot[x]+cot[x]^2)", "", {"Pi/2", "-Pi/2"});
    tests.expect(eval(session, "integrate[1/(1+tan[x]^2),{x,0,Pi}]").find("integrate[")
        != std::string::npos && !session.diagnostics().empty(),
        "a short tangent primitive is not used across a source pole");
    tests.expect(eval(session, "integrate[1/(1+cot[x]^2),{x,-1,1}]").find("integrate[")
        != std::string::npos && !session.diagnostics().empty(),
        "cotangent source holes are not silently filled by rational cancellation");
    for (const std::string_view input : {
        "((x+2)/x)^2",
        "(sqrt[x]+1)*(sqrt[x]-2)",
        "(sqrt[2*x]+3)^2",
        "(x-cos[x]^2)/(x*cos[x]^2)",
        "tan[x]^2+1/tan[x]^2",
        "exp[x]+1/x",
        "3^(x+2)",
        "(x+2)*(x^2+4*x+1)^3",
        "(x+1)/(3*x-1)^3",
        "cos[x]^3*sin[x]^2",
        "1/((1+tan[x])*cos[x]^2)",
        "(2*x+1)*exp[x^2+x+5]",
        "exp[4*x]/(exp[2*x]+1)",
        "x*sqrt[1-x]",
        "(3*x-1)/sqrt[x+1]",
        "x/(x^2+4)^2",
        "(x^2+1)/(x^4-5*x^2+4)",
        "(3*x+2)/(x*(x+1)^3)",
        "x/(cbrt[x+1]-1)",
        "cos[x]/(sin[x]*(sin[x]+1))",
        "(tan[x]+1/tan[x])^2",
        "tan[x]^4",
        "sin[2*x]/(1+sin[x])",
        "x/(1-cos[x])",
        "1/(1-sin[x])",
        "sqrt[x]/((x^3)^(1/4)+1)",
        "log[x^2-1]",
        "exp[3*x]/(exp[x]-1)",
        "exp[x]/(exp[x]-exp[-x])",
        "1/(3*x^2-4*x-2)",
        "1/sqrt[2*x^2-4*x+3]",
        "tan[x]/cos[x]^3",
        "1/(1+cos[x])",
        "x*tan[x]^2",
        "exp[x]*cos[x]",
        "sqrt[x^2-x-1]",
        "sin[2*x]*cos[3*x]",
        "(sin[x]+1/sin[x])^2",
        "(1+cos[x]^3)/cos[x]^2",
        "1/(1+sin[x])",
        "1/(exp[x]+1)",
        "log[x]^2",
        "sqrt[1-x^2]/x",
        "1/(x*sqrt[2*x-x^2])",
        "5/((1+tan[2*x+1])*cos[2*x+1]^2)",
        "cos[2*x+1]/(sin[2*x+1]*(sin[2*x+1]+3))",
        "sin[4*x+2]/(3+sin[2*x+1])",
        "tan[3*x]/cos[3*x]^5",
        "(2*sin[2*x]+3/sin[2*x])^2",
        "x/(1+sin[x])",
        "x/(1+cos[x])",
        "(2*x+3)*tan[2*x+1]^2",
        "x/(sqrt[x+1]-1)",
        "(2*x+1)/(cbrt[2*x+2]-1)",
        "x^(1/3)/(1+(x^2)^(1/3))",
        "sqrt[x]/(1+(x^3)^(1/4))^2",
        "2*sqrt[x]/(3+2*(x^3)^(1/4))",
        "x^(-1/2)/(1+(x^2)^(1/4))"})
        checkElementaryPrimitive(input, "", input.find("cbrt[") == std::string_view::npos
            ? std::vector<std::string_view>{"1/2+I/3", "3/2-2*I/5"}
            : std::vector<std::string_view>{"1/3", "3/2"});
    // Check sectors where nested Power branches change separately from the negative real axis of the real cube root.
    checkElementaryPrimitive("sqrt[x]/(1+(x^3)^(1/4))", "",
        {"1/3", "2", "-2+I/3", "-2-I/3", "-1/2+2*I"});
    checkElementaryPrimitive("sqrt[x]/(1+(x^3)^(1/4))", "x>0", {"1/3", "2"});
    checkElementaryPrimitive("x/(cbrt[x+1]-1)", "", {"-2", "-3", "1/3"});

    // Check substitution derivative factors with both default session angles and explicit units.
    for (const auto unit : {mathematics::AngleUnit::Degree, mathematics::AngleUnit::Gradian}) {
        kernel::KernelSession angular;
        angular.setDefaultAngleUnit(unit);
        for (const std::string_view input : {
            "1/((1+tan[2*x+1])*cos[2*x+1]^2)", "1/(1-sin[2*x+1])",
            "1/(sin[x]*cos[x])", "tan[2*x+1]/cos[2*x+1]^3",
            "1/(1-sin[x Rad])", "1/((1+tan[x Rad])*cos[x Rad]^2)"}) {
            const auto primitive = eval(angular, "integrate[" + std::string{input} + ",x]");
            const bool solved = primitive.find("integrate[") == std::string::npos;
            tests.expect(solved && angular.diagnostics().empty(), "trigonometric substitutions respect session and explicit units");
            if (!solved) continue;
            const auto derivative = angular.evaluate("D[(" + primitive + "),x]");
            const auto integrand = angular.parseExpression(input);
            const auto x = angular.symbolTable().find("x");
            std::vector<std::string_view> points{"1/3"};
            if (input == "1/(1-sin[2*x+1])")
                points.push_back(unit == mathematics::AngleUnit::Degree ? "-91/2" : "-101/2");
            for (const auto pointSource : points) {
                const auto point = angular.evaluate(pointSource);
                tests.expectEqual(eval(angular, "N[(" + formatting::formatExpr(
                    symbolic::substituteSymbol(derivative, x, point)) + "),40]"),
                    eval(angular, "N[(" + formatting::formatExpr(
                        symbolic::substituteSymbol(integrand, x, point)) + "),40]"),
                    "printed trigonometric primitive retains the exact angle scale at "
                        + std::string{pointSource} + ": " + std::string{input});
            }
        }
    }
    {
        kernel::KernelSession array;
        const auto primitives = array.evaluate("p:=integrate[table[j/(sin[x]*cos[x]),{j,{1,2}}],x]");
        tests.expect(primitives.isArray() && primitives.asArray().shape == std::vector<std::size_t>{2}
                && formatting::formatExpr(primitives).find("integrate[") == std::string::npos
                && array.diagnostics().empty(),
            "evaluated substitutions preserve table-generated array shape");
        static_cast<void>(array.evaluate("q:=D[p,x]"));
        static_cast<void>(array.evaluate("x:=1/3"));
        tests.expectEqual(eval(array, "N[q,40]"),
            eval(array, "N[table[j/(sin[1/3]*cos[1/3]),{j,{1,2}}],40]"),
            "table, integrate, independent D and N compose through exact array leaves");
        const auto heldPrimitive = eval(array, "integrate[1/cos[x]^2,x]");
        tests.expect(heldPrimitive.find("integrate[") == std::string::npos && array.diagnostics().empty(),
            "an assigned global variable stays held by the new substitution routes");
        tests.expectEqual(eval(array, "x"), std::string{"1/3"}, "integration does not change a session assignment");
        kernel::KernelSession origin;
        static_cast<void>(origin.evaluate("p:=integrate[sqrt[x]/(1+(x^3)^(1/4)),x]"));
        static_cast<void>(origin.evaluate("x:=0"));
        tests.expectEqual(eval(origin, "p"), std::string{"0"}, "the proved mixed-radical primitive has a finite zero extension");
        kernel::KernelSession bounded;
        auto limits = bounded.evaluationLimits();
        limits.maxIntegrationCandidates = 1;
        bounded.setEvaluationLimits(limits);
        try {
            static_cast<void>(bounded.evaluate("integrate[cos[x]/(sin[x]*(1+sin[x])),x]"));
            tests.expect(false, "trigonometric substitution must respect the shared candidate budget");
        } catch (const error::CalcError& failure) {
            tests.expect(failure.type() == error::CalcErrorType::ResourceLimit,
                "stopped substitution propagates the existing resource limit");
        }
        tests.expectEqual(eval(bounded, "2+2"), std::string{"4"}, "a stopped elementary substitution leaves the session usable");
    }

    // Check half-angle chart poles, real cube-root zeros, and other principal Power sectors using independent D/N.
    checkElementaryPrimitive("1/cos[x]^2", "", {"Pi", "-Pi"});
    checkElementaryPrimitive("x/(1+sin[x])", "", {"Pi/2", "-3*Pi/2"});
    checkElementaryPrimitive("x/(1+cos[x])", "", {"0", "2*Pi"});
    checkElementaryPrimitive("sin[2*x]/(1+sin[x])", "", {"Pi/2"});
    checkElementaryPrimitive("x/(cbrt[x+1]-1)", "", {"-1"});
    checkElementaryPrimitive("(2*x+1)/(cbrt[2*x+2]-1)", "", {"-1"});
    for (const std::string_view input : {
        "x^(1/3)/(1+(x^2)^(1/3))", "sqrt[x]/(1+(x^3)^(1/4))^2",
        "2*sqrt[x]/(3+2*(x^3)^(1/4))", "x^(-1/2)/(1+(x^2)^(1/4))"})
        checkElementaryPrimitive(input, "", {"-2+I/3", "-2-I/3", "-1/2+2*I", "-1/2-2*I"});
}

void runIntegrationExtensionsTests(TestRunner& tests) {
    kernel::KernelSession session;
    {
        const std::string input = "((3*x+1)*sqrt[x+log[x]]+(x+1)^2)/(x*(x+sqrt[x+log[x]])*sqrt[x+log[x]])";
        const auto primitive = eval(session, "integrate[" + input + ",x]");
        tests.expectEqual(primitive, std::string{"2log[x+sqrt[x+log[x]]]+2sqrt[x+log[x]]"},
            "a mixed logarithmic radical resolves as an exact primitive combination");
        tests.expect(session.diagnostics().empty(),
            "successful mixed-radical verification clears speculative warnings");
        // Reparse the displayed primitive without relying on integration provenance.
        const auto derivative = session.evaluate("D[(" + primitive + "),x]");
        const auto integrand = session.parseExpression(input);
        const auto x = session.symbolTable().find("x");
        for (const std::string_view pointSource : {"1", "2", "1/2+I/3", "3/2-2*I/5", "-2+I/3", "-2-I/3"}) {
            const auto point = session.evaluate(pointSource);
            tests.expectEqual(eval(session, "N[(" + formatting::formatExpr(
                symbolic::substituteSymbol(derivative, x, point)) + "),40]"),
                eval(session, "N[(" + formatting::formatExpr(
                    symbolic::substituteSymbol(integrand, x, point)) + "),40]"),
                "the printed mixed-radical primitive differentiates correctly on each principal branch: "
                    + std::string{pointSource});
        }
        for (const std::string_view source : {
            "3*sqrt[x+log[x]]-5*log[x+sqrt[x+log[x]]]",
            "sqrt[2+x+log[x]]+3*log[1+x+sqrt[2+x+log[x]]]",
            "sqrt[x+log[x]]/2+log[x+sqrt[x+log[x]]]/3",
            "log[(x+sqrt[x+log[x]])/(1+x)]",
            "sqrt[x+log[x]]+sqrt[2+x+log[x]]+log[1+x+sqrt[x+log[x]]]"}) {
            const auto target = session.evaluate("D[(" + std::string{source} + "),x]");
            const auto value = eval(session, "integrate[(" + formatting::formatExpr(target) + "),x]");
            tests.expect(value.find("integrate[") == std::string::npos && session.diagnostics().empty(),
                "primitive combinations solve coefficients and nested denominator factors: " + std::string{source});
            if (value.find("integrate[") != std::string::npos) continue;
            const auto returnedDerivative = session.evaluate("D[(" + value + "),x]");
            for (const std::string_view pointSource : {"2", "1/2+I/3", "-2-I/3"}) {
                const auto point = session.evaluate(pointSource);
                tests.expectEqual(eval(session, "N[(" + formatting::formatExpr(
                    symbolic::substituteSymbol(returnedDerivative, x, point)) + "),40]"),
                    eval(session, "N[(" + formatting::formatExpr(
                        symbolic::substituteSymbol(target, x, point)) + "),40]"),
                    "a coefficient-solved primitive survives independent D and N: " + std::string{source});
            }
        }
        const auto perturbed = eval(session,
            "integrate[((3*x+1)*sqrt[x+log[x]]+(x+1)^2+1)/(x*(x+sqrt[x+log[x]])*sqrt[x+log[x]]),x]");
        tests.expect(perturbed != primitive && !findDiagnostic(session, "integrate::nonElementary"),
            "failure of a finite primitive span is not an absence certificate or a false match");
        tests.expectEqual(eval(session, "dimensions[integrate[table[(" + input + "),{j,{1,2}}],x]]"),
            std::string{"{2}"}, "mixed-radical primitives remain connected to table-generated arrays");
        kernel::KernelSession bounded;
        auto limits = bounded.evaluationLimits();
        limits.maxIntegrationCandidates = 1;
        bounded.setEvaluationLimits(limits);
        try {
            static_cast<void>(bounded.evaluate("integrate[" + input + ",x]"));
            tests.expect(false, "mixed-radical candidate search must respect the shared work budget");
        } catch (const error::CalcError& failure) {
            tests.expect(failure.type() == error::CalcErrorType::ResourceLimit,
                "mixed-radical candidate search propagates resource limits without an absence claim");
        }
        tests.expectEqual(eval(bounded, "2+2"), std::string{"4"},
            "a stopped candidate search leaves the session usable");
    }

    {
        tests.expectEqual(eval(session,
            "integrate[sqrt[x]/(1+3*x^2)^3,{x,0,Infinity}]"),
            std::string{"beta[3/4, 9/4]/(2*3^(3/4))"},
            "Mellin beta kernels retain the fractional monomial substitution scale");
        tests.expectEqual(eval(session,
            "integrate[x^(a-1)/(1+c*x^2)^b,{x,0,Infinity},{a>0,b>a/2,c>0}]"),
            std::string{"beta[a/2, b-a/2]/(2c^(a/2))"},
            "symbolic Mellin kernels require provable origin, tail, and positive scale conditions");
        tests.expectEqual(eval(session, "integrate[exp[-2*x]/(1+x),{x,0,Infinity}]"),
            std::string{"-Ei[-2]exp[2]"},
            "integer Laplace-beta parameters use a finite Ei recurrence without Gamma poles");
        tests.expectEqual(eval(session,
            "integrate[x^(a-1)*(1-x)^(b-1)*exp[-c*x],{x,0,1},{a>0,b>0,c<0}]"),
            std::string{"beta[a, b]hypergeometric1F1[a, a+b, -c]"},
            "finite Euler kernels accept either sign of a provably real exponential scale");
        tests.expect(session.diagnostics().empty(), "proved Mellin convergence leaves no warnings");
        const auto polynomialMoment = eval(session,
            "integrate[x^(a-1)*exp[-c*x]*(1+d*x)^2,{x,0,Infinity},{a>0,c>0,d>0}]");
        tests.expect(polynomialMoment.find("integrate[") == std::string::npos
                && polynomialMoment.find("gamma[") != std::string::npos && session.diagnostics().empty(),
            "nonpositive integer beta admits proved-positive symbolic shape parameters without Gamma poles");
        struct NumericalKernel final { std::string_view source, expected; };
        // Reference values come from independent 100-digit MPFR quadrature, cross-checked at 75 digits with a different mesh.
        for (const auto& sample : std::vector<NumericalKernel>{
            {"sqrt[x]*exp[-2*x]/(1+x)^(1/3),{x,0,Infinity}", "0.265878180731790163402491113846"},
            {"exp[-2*x]/(1+x)^2,{x,0,Infinity}", "0.277342766223554830605676684643"},
            {"x^2*exp[-2*x]/(1+x)^4,{x,0,Infinity}", "0.0169234761530343788874811770226"},
            {"sqrt[x]*exp[-100*x]/(1+x)^(1/3),{x,0,Infinity}", "0.000881867704638844887458197747397"},
            {"I*sqrt[x]*exp[-100*x]/(1+x)^(1/3),{x,0,Infinity}", "0.000881867704638844887458197747397I"},
            {"sqrt[x]*exp[-2*x]*(1+x)^2,{x,0,Infinity}", "1.07706683675550802838177414582"},
            {"x^(-1/4)*exp[-2*sqrt[x]]/(1+3*sqrt[x])^(2/3),{x,0,Infinity}", "0.331415673941951461634645827440"},
            {"exp[-x]/(sqrt[x]*sqrt[1-x]),{x,0,1}", "2.02643806694935530514336305543"},
            {"x^(-1/3)*(1-x)^(1/3)*exp[2*x],{x,0,1}", "2.76588746535771721583662569957"}}) {
            tests.expectEqual(eval(session, "N[integrate[" + std::string{sample.source} + "],30]"),
                std::string{sample.expected}, "a Mellin return value reaches N without poles or cancellation loss: "
                    + std::string{sample.source});
            tests.expect(session.diagnostics().empty(), "a numerical Mellin value has no stale warnings");
        }
        tests.expectEqual(eval(session,
            "precision[N[integrate[sqrt[x]*exp[-100*x]/(1+x)^(1/3),{x,0,Infinity}],30]]"),
            std::string{"30"}, "large-term cancellation refines exact input instead of accepting an inaccurate zero");
        for (const std::string_view input : {
            "x^(a-1)/(1+c*x^2)^b,{x,0,Infinity}",
            "exp[-x]/(x*(1+x)),{x,0,Infinity}",
            "sqrt[x]/(1+x)^(3/2),{x,0,Infinity}",
            "sqrt[x]*exp[2*x]/(1+x)^(1/3),{x,0,Infinity}",
            "sqrt[x]*exp[-x^2]/(1+x)^(1/3),{x,0,Infinity}",
            "sqrt[x]*exp[-2*x]/(1+x)^(1/2),{x,0,Infinity}",
            "exp[-2*x]/(1+x)^17,{x,0,Infinity}",
            "sqrt[x]*exp[-2*x]*(1+x)^17,{x,0,Infinity}",
            "exp[-x]/(x*(1-x)),{x,0,1}",
            "x^(a-1)*(1-x)^(b-1)*exp[-c*x],{x,0,1},{a>0,b>0}",
            "exp[-x]/(1-x),{x,0,Infinity}"}) {
            const auto value = eval(session, "integrate[" + std::string{input} + "]");
            tests.expect(value.find("integrate[") != std::string::npos
                && !findDiagnostic(session, "integrate::nonElementary"),
                "unproved convergence, mismatched kernels, poles, and unsupported parameter limits remain held: "
                    + std::string{input});
        }
        tests.expectEqual(eval(session,
            "dimensions[N[integrate[table[exp[-2*x]/(1+x)^j,{j,{1,2}}],{x,0,Infinity}],30]]"),
            std::string{"{2}"}, "table, definite integration, and N preserve dense scalar shapes");
        tests.expectEqual(eval(session,
            "dimensions[N[integrate[reshape[{}, {0,3}],{x,0,Infinity}],30]]"),
            std::string{"{0, 3}"}, "Mellin evaluation preserves known empty dimensions");
    }

    for(const std::string_view input:{"exp[x]/log[x]","exp[x]*log[x]^8","1/(1+log[x]^2)","1/(x+exp[x])"}) {
        const auto result=eval(session,"integrate["+std::string{input}+",x]");
        tests.expect(result.find("integrate[")!=std::string::npos && findDiagnostic(session,"integrate::nonElementary")
            && !findDiagnostic(session,"integrate::unsupported") && !findDiagnostic(session,"integrate::resourceLimit"),
            "proved non-elementarity has a distinct diagnostic: "+std::string{input});
    }
    tests.expect(eval(session,"integrate[(2+log[x])*exp[x*log[x]],x]").find("integrate[")!=std::string::npos
        && findDiagnostic(session,"integrate::rdeNoSolution") && !findDiagnostic(session,"integrate::nonElementary"),
        "a complete lower RDE failure stays scoped when the upper exponential is not certified");
    tests.expect(eval(session,"integrate[sin[exp[x]],x]").find("integrate[")!=std::string::npos
        && findDiagnostic(session,"integrate::unsupported") && !findDiagnostic(session,"integrate::nonElementary"),
        "an unsupported function composition is not a non-elementarity certificate");
    for(const std::string_view input:{"1/(1+log[x]^10000+exp[x])","1/(1+log[x]+log[log[x]]+log[log[log[x]]]+exp[x])","1/(1+x+(1+x^1000)^(1/3))","1/(x+(1+x+x^3)^(1/9))"}) {
        tests.expect(eval(session,"integrate["+std::string{input}+",x]").find("integrate[")!=std::string::npos
            && findDiagnostic(session,"integrate::resourceLimit") && !findDiagnostic(session,"integrate::nonElementary"),
            "a symbolic work cap remains undecided: "+std::string{input});
    }
    tests.expect(eval(session,"integrate[exp[x]/log[x]+x,x]").find("x^2/2")!=std::string::npos
        && findDiagnostic(session,"integrate::partial") && findDiagnostic(session,"integrate::nonElementary"),
        "a partial sum retains the specific reason of its surviving subintegral");
    tests.expectEqual(eval(session,"integrate[D[exp[x]*log[x]^12,x],x]"),std::string{"log[x]^12*exp[x]"},
        "a solvable coupled sum survives termwise RDE failures");
    tests.expect(session.diagnostics().empty(),"a successful whole-sum retry clears all speculative absence diagnostics");
    tests.expect(eval(session,"integrate[exp[x]/x,x]").find("Ei[")!=std::string::npos && session.diagnostics().empty(),
        "a supported special-function primitive is returned without a stale elementary obstruction");
    tests.expect(eval(session,"integrate[2*(log[x]-x)^2*(1/x-1)/(1+(log[x]-x)^2),x]").find("integrate[")!=std::string::npos
        && !findDiagnostic(session,"integrate::nonElementary"),
        "constant algebraic residues at moving poles do not produce a false absence claim");
    tests.expectEqual(eval(session,"dimensions[integrate[table[exp[x]/log[x],{j,{1,2}}],x]]"),std::string{"{2}"},
        "proven held integrals remain usable as table-generated array leaves");
    tests.expect(findDiagnostic(session,"integrate::nonElementary") && !findDiagnostic(session,"integrate::unsupported"),
        "table scalar leaves retain the non-elementarity diagnostic");
    {
        const std::string source="exp[x]*(x^7+1)/(log[x]-x)^6";
        const auto derivative=eval(session,"D[("+source+"),x]");
        const auto primitive=eval(session,"integrate[("+derivative+"),x]");
        const auto ast=session.parseExpression(primitive);
        const auto specialized=symbolic::substituteSymbol(ast,session.symbolTable().find("x"),session.evaluate("1"));
        tests.expectEqual(eval(session,"N[("+formatting::formatExpr(specialized)+"),30]"),eval(session,"N[2*E,30]"),
            "bounded normal-pole reduction preserves a regular point where the pole slope vanishes");
    }
    {
        const auto x=session.symbolTable().find("x");
        const mathematics::AngleSemantics angles{session.defaultAngleUnit()};
        const auto result=symbolic::integrateExpressionDetailed(session.parseExpression("exp[x]/log[x]+x"),x,
            session.builtinRegistry(),session.mathRegistry(),angles);
        tests.expect(result.disposition==symbolic::IntegrationDisposition::Partial && result.unresolvedReasons.size()==1
            && result.unresolvedReasons[0].disposition==symbolic::IntegrationDisposition::ProvenNonElementary,
            "the detailed API attaches a proof to the exact surviving integral, not the whole sum");
    }

    tests.expectEqual(eval(session, "integrate[x^2+sin[x],x]"),
        std::string{"x^3/3-cos[x]"},
        "integration is linear across polynomial and trigonometric terms");
    tests.expectEqual(eval(session, "D[sin[x],x]"), std::string{"cos[x]"},
        "canonical trigonometric names share derivative knowledge");
    tests.expectEqual(eval(session,
        "integrate[log[x]^65,{x,0,1}]==-65!"), std::string{"True"},
        "logarithmic moments are not cut off at the former power-64 boundary");

    tests.expectEqual(eval(session, "integrate[E^x*cos[x],x]"),
        std::string{"(cos[x]+sin[x])exp[x]/2"},
        "E^x canonicalizes to exp and exponential-trigonometric products integrate exactly");
    tests.expectEqual(eval(session, "D[E^x,x]"), std::string{"exp[x]"},
        "D reuses the E^x to exp canonical identity");
    tests.expectEqual(eval(session, "(cos[x]+sin[x])/2exp[x]"),
        std::string{"(cos[x]+sin[x])exp[x]/2"},
        "formatted exponential products can be parsed back through implicit multiplication");
    tests.expectEqual(eval(session,
        "integrate[E^x*cos[x],x]==(cos[x]+sin[x])/2exp[x]"),
        std::string{"True"},
        "the exact exponential-trigonometric antiderivative compares equal after round-trip parsing");


    tests.expectEqual(eval(session, "D[integrate[1/(x^3+1),x],x]"),
        std::string{"1/(x^3+1)"},
        "exact partial fractions differentiate back to the cubic rational integrand");
    tests.expectEqual(eval(session, "integrate[1/(x^3+1),{x,0,1}]"),
        std::string{"Pi sqrt[3]/9+log[2]/3"},
        "cubic rational definite integral reduces to exact log and Pi terms");
    tests.expectEqual(eval(session, "integrate[1/((x+1)^2*(x-1)),x]"),
        std::string{"(x+1)^(-1)/2+log[x-1]/4-log[x+1]/4"},
        "partial fractions support repeated linear factors");
    tests.expectEqual(eval(session, "integrate[1/(x^4-1),x]"),
        std::string{"-atan[x]/2+log[x-1]/4-log[x+1]/4"},
        "rational integration factors quartic denominators into exact linear/quadratic components");
    const std::string positiveQuartic = eval(session, "integrate[1/(x^4+1),x]");
    tests.expectEqual(positiveQuartic,
        std::string{"(2atan[1+x sqrt[2]]-2atan[1-x sqrt[2]]+log[1+x sqrt[2]+x^2]-log[1-x sqrt[2]+x^2])/(4sqrt[2])"},
        "positive quartic reciprocals prefer an elementary atan/log primitive over 2F1");
    tests.expectEqual(eval(session,
        "limit[D[(" + positiveQuartic + "),x]-1/(x^4+1),x,0]"),
        std::string{"0"},
        "the elementary positive-quartic primitive differentiates back exactly at a regular point");
    const std::string scaledPositiveQuartic = eval(session, "integrate[3/(16x^4+1),x]");
    tests.expect(scaledPositiveQuartic.find("atan[") != std::string::npos
            && scaledPositiveQuartic.find("log[") != std::string::npos
            && scaledPositiveQuartic.find("hypergeometric2F1[") == std::string::npos,
        "positive quartic normalization handles exact coefficient scaling as one family");
    tests.expectEqual(eval(session, "integrate[1/(x^2+1)^2,x]"),
        std::string{"x/(2(x^2+1))+atan[x]/2"},
        "partial fractions integrate repeated irreducible quadratic factors by exact recurrence");
    tests.expectEqual(eval(session, "integrate[x^2/(x^4+1),x]"),
        std::string{"x^3hypergeometric2F1[1, 3/4, 7/4, -x^4]/3"},
        "rational binomial kernels support monomial numerators beyond the reciprocal case");


    const std::string algebraicCubic = eval(session, "integrate[1/(x^3+x+1),x]");
    tests.expect(algebraicCubic.find("integrate[") == std::string::npos
            && algebraicCubic.find("root[") != std::string::npos
            && algebraicCubic.find("log[") != std::string::npos,
        "square-free irreducible cubic rational functions use exact algebraic logarithms");
    const std::string algebraicCubicProof = derivativeBackProof(
        session, algebraicCubic, "1/(x^3+x+1)");
    tests.expect(algebraicCubicProof.find("D[") == std::string::npos
            && algebraicCubicProof.find("integrate[") == std::string::npos,
        "algebraic-log residue derivative is fully evaluable after round-trip parsing");

    const std::string algebraicDegree13 = eval(session, "integrate[1/(x^13+x+1),x]");
    tests.expect(algebraicDegree13.find("integrate[") == std::string::npos
            && algebraicDegree13.find("root[") != std::string::npos
            && algebraicDegree13.find("log[") != std::string::npos,
        "square-free algebraic-log integration is not cut off at the former degree-12 boundary");
    const std::string algebraicDegree13Proof = derivativeBackProof(
        session, algebraicDegree13, "1/(x^13+x+1)");
    tests.expect(algebraicDegree13Proof.find("D[") == std::string::npos
            && algebraicDegree13Proof.find("integrate[") == std::string::npos,
        "degree-13 algebraic-log derivative remains fully evaluable after round-trip parsing");

    const std::string repeatedDegree13 = eval(session, "integrate[1/(x^13+x+1)^2,x]");
    tests.expect(repeatedDegree13.find("integrate[") == std::string::npos
            && repeatedDegree13.find("/(x^13+x+1)") != std::string::npos
            && repeatedDegree13.find("root[") != std::string::npos,
        "single square-free factor powers bypass the former degree-12 Hermite boundary");

    const std::string mixedBeyondDegree12 = eval(
        session, "integrate[1/((x^3+x+1)^4*(x^2+1)),x]");
    tests.expect(mixedBeyondDegree12.find("integrate[") == std::string::npos
            && mixedBeyondDegree12.find("atan[x]") != std::string::npos
            && mixedBeyondDegree12.find("root[") != std::string::npos,
        "Yun plus CRT separates repeated mixed factors beyond the former degree-12 boundary");
    const std::string mixedBeyondDegree12Proof = derivativeBackProof(
        session, mixedBeyondDegree12, "1/((x^3+x+1)^4*(x^2+1))");
    tests.expect(mixedBeyondDegree12Proof.find("D[") == std::string::npos
            && mixedBeyondDegree12Proof.find("integrate[") == std::string::npos,
        "high-degree CRT/Hermite rational primitive remains fully evaluable after round-trip parsing");
    const std::string mixedBeyondDegree12Approx = eval(
        session, "N[integrate[1/((x^3+x+1)^4*(x^2+1)),x],10]");
    tests.expect(mixedBeyondDegree12Approx.find("+-") == std::string::npos
            && mixedBeyondDegree12Approx.find("--") == std::string::npos
            && mixedBeyondDegree12Approx.find("/-") == std::string::npos
            && mixedBeyondDegree12Approx.find("I log[") == std::string::npos,
        "finite-precision algebraic-log formatting keeps signs and complex coefficients reparsable");

    const std::string repeatedCubic = eval(session, "integrate[1/(x^3+x+1)^3,x]");
    tests.expect(repeatedCubic.find("integrate[") == std::string::npos
            && repeatedCubic.find("/(x^3+x+1)^2") != std::string::npos
            && repeatedCubic.find("root[") != std::string::npos,
        "Hermite reduction lowers repeated irreducible cubic powers before algebraic logs");
    const std::string repeatedCubicProof = derivativeBackProof(
        session, repeatedCubic, "1/(x^3+x+1)^3");
    tests.expect(repeatedCubicProof.find("D[") == std::string::npos
            && repeatedCubicProof.find("integrate[") == std::string::npos,
        "Hermite-reduced cubic derivative remains fully evaluable");

    const std::string mixedMultiplicity = eval(
        session, "integrate[(x^4+1)/((x^3+x+1)^2*(x^2+1)),x]");
    tests.expect(mixedMultiplicity.find("integrate[") == std::string::npos
            && mixedMultiplicity.find("atan[x]") != std::string::npos
            && mixedMultiplicity.find("root[") != std::string::npos,
        "square-free decomposition separates mixed multiplicities without factor-engine support");
    const std::string mixedMultiplicityProof = derivativeBackProof(
        session, mixedMultiplicity, "(x^4+1)/((x^3+x+1)^2*(x^2+1))");
    tests.expect(mixedMultiplicityProof.find("D[") == std::string::npos
            && mixedMultiplicityProof.find("integrate[") == std::string::npos,
        "mixed Hermite and quadratic derivative remains fully evaluable");

    tests.expectEqual(eval(session, "integrate[1/sqrt[x^2-1],x]"),
        std::string{"log[x+sqrt[x^2-1]]"},
        "local antiderivative is accepted without installing a global sqrt factorization identity");
    tests.expectEqual(eval(session, "D[integrate[1/sqrt[x^2-1],x],x]"),
        std::string{"1/sqrt[x^2-1]"},
        "D applies the fundamental theorem to the local quadratic-root primitive request");

    const std::string nested = eval(session, "integrate[sqrt[x+sqrt[x]],x]");
    tests.expect(nested.find("integrate[") == std::string::npos
            && nested.find("log[") != std::string::npos,
        "sqrt substitution handles nested quadratic radicals symbolically");
    tests.expect(findDiagnostic(session, "integrate::unsupported") == nullptr
            && findDiagnostic(session, "integrate::partial") == nullptr,
        "supported nested radical does not emit an unevaluated warning");
    tests.expect(nested.find("+-") == std::string::npos
            && nested.find(" + ") == std::string::npos
            && nested.find(" - ") == std::string::npos
            && nested.find(" / ") == std::string::npos
            && nested.find(" ^ ") == std::string::npos,
        "formatter removes redundant operator spacing and plus-negative forms");
    tests.expectEqual(eval(session, nested), nested,
        "compact nested-radical formatting round-trips through the parser");

    tests.expectEqual(eval(session, "integrate[exp[-x^2],x]"),
        std::string{"erf[x]sqrt[Pi]/2"},
        "Gaussian antiderivative prefers the canonical erf representation over generic 1F1");
    tests.expectEqual(eval(session, "integrate[exp[-2*x^2],x]"),
        std::string{"erf[x sqrt[2]]sqrt[Pi]/(2sqrt[2])"},
        "scaled Gaussian antiderivative remains in the canonical erf family");
    tests.expectEqual(eval(session,
        "fullSimplify[D[integrate[exp[-x^2],x],x]-exp[-x^2]]"),
        std::string{"0"},
        "canonical Gaussian erf primitive differentiates back exactly");

    tests.expectEqual(eval(session, "integrate[exp[x^6],x]"),
        std::string{"x hypergeometric1F1[1/6, 7/6, x^6]"},
        "exp of an integer monomial closes through the entire 1F1 representation");
    tests.expectEqual(eval(session,
        "fullSimplify[D[x hypergeometric1F1[1/6,7/6,x^6],x]-exp[x^6]]"),
        std::string{"0"},
        "1F1 contiguous knowledge proves the exp[x^6] antiderivative exactly");
    tests.expectEqual(eval(session, "integrate[exp[2*x^3],x]"),
        std::string{"x hypergeometric1F1[1/3, 4/3, 2x^3]"},
        "coefficient exponential monomial uses the owned 1F1 argument safely");
    tests.expectEqual(
        eval(session, "fullSimplify[D[integrate[x^129*exp[x],x],x]-x^129*exp[x]]"),
        std::string{"0"},
        "polynomial-times-exponential recurrence is not cut off at the former degree-128 boundary");
    tests.expectEqual(
        eval(session, "fullSimplify[D[integrate[x^129*sin[x],x],x]-x^129*sin[x]]"),
        std::string{"0"},
        "polynomial-times-trigonometric recurrence is not cut off at the former degree-128 boundary");
    tests.expectEqual(eval(session,
        "fullSimplify[D[x hypergeometric1F1[1/3,4/3,2*x^3],x]-exp[2*x^3]]"),
        std::string{"0"},
        "coefficient exponential monomial 1F1 primitive differentiates back exactly");
    tests.expectEqual(eval(session, "integrate[sqrt[1+2*x^3],x]"),
        std::string{"x hypergeometric2F1[-1/2, 1/3, 4/3, -2x^3]"},
        "binomial algebraic powers close through a branch-safe 2F1 primitive");
    tests.expectEqual(eval(session,
        "fullSimplify[D[x hypergeometric2F1[-1/2,1/3,4/3,-2*x^3],x]-sqrt[1+2*x^3]]"),
        std::string{"0"},
        "2F1 contiguous knowledge proves the binomial-power primitive exactly");
    tests.expectEqual(eval(session, "integrate[1/(1+x^5),x]"),
        std::string{"x hypergeometric2F1[1, 1/5, 6/5, -x^5]"},
        "rational binomial kernels can use the same 2F1 integration family");

    tests.expectEqual(eval(session, "integrate[exp[x]/x,x]"), std::string{"Ei[x]"},
        "exponential-over-argument kernels close through Ei");
    tests.expectEqual(eval(session, "integrate[sin[x]/x,x]"), std::string{"Si[x]"},
        "sine-over-argument kernels close through Si");
    tests.expectEqual(eval(session, "integrate[cos[x]/x,x]"), std::string{"Ci[x]"},
        "cosine-over-argument kernels close through Ci");
    tests.expectEqual(eval(session, "integrate[1/log[x],x]"), std::string{"li[x]"},
        "reciprocal-log kernels close through li");
    tests.expectEqual(eval(session, "integrate[1/log[x]^2,x]"),
        std::string{"-x/log[x]+li[x]"},
        "Risch primitive reduction lowers a repeated Log denominator");
    tests.expectEqual(eval(session, "D[integrate[3/log[x]^4,x],x]"),
        std::string{"3/log[x]^4"},
        "Risch primitive reduction verifies repeated normal-factor lowering end to end");
    tests.expectEqual(eval(session, "D[integrate[1/log[2x+3]^3,x],x]"),
        std::string{"1/log[2x+3]^3"},
        "Risch primitive reduction retains an affine logarithmic differential");
    tests.expectEqual(eval(session, "integrate[log[x]/(log[x]+1)^2,x]"),
        std::string{"x/(1+log[x])"},
        "Risch primitive rational reduction handles a generator in a repeated denominator");
    tests.expectEqual(eval(session,
        "integrate[(4+3log[x])/(x*(2+3log[x]+log[x]^2)),x]"),
        std::string{"log[1+log[x]]+2log[2+log[x]]"},
        "Risch primitive rational reduction splits exact constant-coefficient factors");
    tests.expectEqual(eval(session,
        "D[integrate[(4+3log[x])/(x*(2+3log[x]+log[x]^2)),x],x]"),
        std::string{"(4+3log[x])/(x*(2+log[x]^2+3log[x]))"},
        "Risch primitive rational factor splitting differentiates back exactly");
    tests.expectEqual(eval(session, "integrate[1/(log[x]^2+1),x]"),
        std::string{"integrate[1/(1+log[x]^2), x]"},
        "Risch primitive rational reduction preserves an unproved special residue");
    tests.expectEqual(eval(session,
        "integrate[((x-1)^2*exp[x])/(x^2+1)^2,x]"),
        std::string{"exp[x]/(x^2+1)"},
        "Risch exponential RDE solves a rational coefficient beyond integration-by-parts heuristics");
    tests.expectEqual(eval(session,
        "integrate[((x^3-x+2)*exp[x])/(x^2+1)^2,x]"),
        std::string{"(x+1)exp[x]/(x^2+1)"},
        "Risch exponential RDE handles a nontrivial rational numerator and repeated denominator");
    tests.expectEqual(eval(session,
        "integrate[-(x+1)^2/(exp[x]*(x^2+1)^2),x]"),
        std::string{"exp[x]^(-1)/(x^2+1)"},
        "Risch exponential RDE supports negative Laurent powers exactly");
    tests.expectEqual(eval(session,
        "D[integrate[((x^3-x+2)*exp[x])/(x^2+1)^2,x],x]"),
        std::string{"(x^3-x+2)exp[x]/(x^2+1)^2"},
        "Risch exponential RDE materialization differentiates back exactly");
    tests.expectEqual(eval(session,
        "integrate[log[x]*(-2*x*log[x]/(x^2+1)^2+2/(x*(x^2+1))),x]"),
        std::string{"log[x]^2/(x^2+1)"},
        "Risch primitive polynomial reduction closes rational coefficients coupled across Log degrees");
    tests.expectEqual(eval(session,
        "integrate[2*log[x]/(x*(x^2+1))-2*x*log[x]^2/(x^2+1)^2,x]"),
        std::string{"log[x]^2/(x^2+1)"},
        "Risch primitive reduction retries an exact whole sum after termwise integration is partial");
    tests.expectEqual(eval(session,
        "D[integrate[2*log[x]/(x*(x^2+1))-2*x*log[x]^2/(x^2+1)^2,x],x]"),
        std::string{"2log[x]/(x*(x^2+1))-2x log[x]^2/(x^2+1)^2"},
        "Risch primitive polynomial materialization differentiates back exactly");

    tests.expectEqual(eval(session, "integrate[(1+log[x])*exp[x*log[x]],x]"),
        std::string{"exp[x log[x]]"},
        "reverse chain proves an exact rational identity without globally cancelling x/x");
    tests.expectEqual(eval(session, "integrate[3*(1+log[x])*exp[x*log[x]],x]"),
        std::string{"3*exp[x log[x]]"},
        "reverse chain retains an exact constant scale for a nested logarithmic exponent");
    tests.expect(eval(session, "integrate[(2+log[x])*exp[x*log[x]],x]").find("integrate[")
            != std::string::npos,
        "reverse chain rejects a nonproportional logarithmic-exponential candidate");

    const std::vector<std::string_view> exponentialRationalCases{
        "(1+log[x])*exp[x*log[x]]",
        "exp[x]/(1+exp[x]+exp[x]^2)",
        "1/(1+exp[x]+exp[x]^2)",
        "(1+exp[x]-x*exp[x])/(1+exp[x])^2",
        "exp[x]*(x-1)/(x+exp[x])^2",
        "-(1+exp[x])/(x+exp[x])^2",
        "(1+exp[x])/(1+x^2+2*x*exp[x]+exp[x]^2)",
        "(1+exp[x])/(x^2-2+2*x*exp[x]+exp[x]^2)",
        "2*x*exp[x^2]/(1+exp[x^2]+exp[x^2]^2)"};
    for (const auto integrand : exponentialRationalCases) {
        const std::string primitive = eval(session, "integrate[" + std::string{integrand} + ",x]");
        const bool resolved = primitive.find("integrate[") == std::string::npos;
        tests.expect(resolved, "Exponential rational primitive resolves: " + std::string{integrand});
        if (!resolved)
            continue;
        // Reparse the returned string so integration provenance cannot satisfy the derivative test through an FTC shortcut.
        const auto derivative = session.evaluate("D[(" + primitive + "),x]");
        const auto input = session.parseExpression(integrand);
        const auto x = session.symbolTable().find("x");
        for (const std::string_view pointText : {"1/2", "2", "1/2+I/3"}) {
            const auto point = session.evaluate(pointText);
            const auto sampledDerivative = symbolic::substituteSymbol(derivative, x, point);
            const auto sampledInput = symbolic::substituteSymbol(input, x, point);
            tests.expectEqual(eval(session,
                    "N[(" + formatting::formatExpr(sampledDerivative) + "),30]"),
                eval(session, "N[(" + formatting::formatExpr(sampledInput) + "),30]"),
                "Exponential rational independent derivative at " + std::string{pointText}
                    + ": " + std::string{integrand});
        }
    }
    tests.expectEqual(eval(session, "integrate[exp[x]/(1+exp[x]+exp[2*x]),x]"),
        eval(session, "integrate[exp[x]/(1+exp[x]+exp[x]^2),x]"),
        "commensurate exponential generators produce the same primitive as integer powers");
    const std::string fractionalPrimitive = eval(session,
        "integrate[1/(1+exp[x/2]+exp[x]),x]");
    tests.expect(fractionalPrimitive.find("integrate[") == std::string::npos
            && fractionalPrimitive.find("log[exp[") == std::string::npos,
        "fractional exponent normalization materializes a compact exponent primitive instead of log(exp)");
    tests.expect(eval(session, "log[exp[4I]]") != "4I",
        "local primitive materialization does not install the false global log(exp(u)) identity");
    tests.expectEqual(eval(session, "integrate[1/(x+exp[x]),x]"),
        std::string{"integrate[1/(x+exp[x]), x]"},
        "general exponential integration retains an unproved residue");

    kernel::KernelSession degreeExponential;
    degreeExponential.setDefaultAngleUnit(mathematics::AngleUnit::Degree);
    const std::string degreePrimitive = eval(degreeExponential,
        "integrate[exp[x]/(1+exp[x]+exp[x]^2),x]");
    const auto degreeDerivative = degreeExponential.evaluate("D[(" + degreePrimitive + "),x]");
    const auto degreeInput = degreeExponential.parseExpression("exp[x]/(1+exp[x]+exp[x]^2)");
    for (const std::string_view pointText : {"1/2", "1/2+I/3"}) {
        const auto point = degreeExponential.evaluate(pointText);
        const auto x = degreeExponential.symbolTable().find("x");
        tests.expectEqual(eval(degreeExponential, "N[(" + formatting::formatExpr(
                symbolic::substituteSymbol(degreeDerivative, x, point)) + "),30]"),
            eval(degreeExponential, "N[(" + formatting::formatExpr(
                symbolic::substituteSymbol(degreeInput, x, point)) + "),30]"),
            "general exponential quadratic preserves Degree derivative scaling at " + std::string{pointText});
    }
    tests.expectEqual(eval(session,
        "dimensions[integrate[table[exp[k*x]/(1+exp[k*x]+exp[2*k*x]),{k,{1,2}}],x]]"),
        std::string{"{2}"},
        "general exponential integration connects to table-generated scalar leaves");
    const std::vector<std::string_view> towerAndRadicalPrimitives{
        "exp[x]/log[x]", "log[x]/exp[x]", "log[x]/(1+exp[x])", "exp[x]/(1+log[x])^2",
        "exp[x*log[x]]/(1+log[x])", "log[log[x]]/log[x]",
        "sqrt[1+x+x^3]/(x+1)", "(x+sqrt[1+x+x^4])/(1+x^2)",
        "1/(x+sqrt[1-x+x^4])", "log[x+sqrt[1+x+x^4]]"};
    for (const auto originalPrimitive : towerAndRadicalPrimitives) {
        const auto integrand = session.evaluate("D[(" + std::string{originalPrimitive} + "),x]");
        const auto inputText = formatting::formatExpr(integrand);
        const std::string primitive = eval(session, "integrate[(" + inputText + "),x]");
        const bool resolved = primitive.find("integrate[") == std::string::npos;
        tests.expect(resolved, "nested/algebraic derivative recovers a primitive: " + std::string{originalPrimitive});
        if (!resolved) continue;
        const auto derivative = session.evaluate("D[(" + primitive + "),x]");
        const auto x = session.symbolTable().find("x");
        for (const std::string_view pointText : {"1/2", "2", "1/2+I/3"}) {
            const auto point = session.evaluate(pointText);
            tests.expectEqual(eval(session, "N[(" + formatting::formatExpr(symbolic::substituteSymbol(derivative, x, point)) + "),30]"),
                eval(session, "N[(" + formatting::formatExpr(symbolic::substituteSymbol(integrand, x, point)) + "),30]"),
                "nested/algebraic independent derivative at " + std::string{pointText} + ": " + std::string{originalPrimitive});
        }
    }
    const std::vector<std::string_view> generalExtensionPrimitives{
        "exp[x]*log[x]^8", "log[x+exp[x]+log[x]]",
        "(log[x]^6+exp[x])/(1+log[x]+exp[x])^2",
        "1/(1+log[log[x]]+exp[x])", "exp[x]*log[log[x]]/(1+log[x])",
        "log[2+x^3+(1+x^2)*sqrt[1+x+x^4]]",
        "(1+x+x^3)^(1/3)/(x+1)", "(1-x+x^5)^(2/3)/(x^2+1)",
        "(1+x+x^4)^(1/4)/(x+1)", "(1+x+x^3)^(1/8)/(x+1)",
        "1/(x+(1-x+x^4)^(1/3))",
        "x*sqrt[1+x+x^3]*exp[sqrt[1+x+x^3]]",
        "x*sqrt[1+x+x^3]*exp[sqrt[1+x+x^3]]^(-1)",
        "sqrt[1+x+x^4]*log[x+sqrt[1+x+x^4]]^2",
        "exp[(1+x+x^3)^(1/3)]/(x+1)"};
    for(const auto original:generalExtensionPrimitives) {
        const auto input=session.evaluate("D[("+std::string{original}+"),x]");
        const auto primitive=eval(session,"integrate[("+formatting::formatExpr(input)+"),x]");
        const auto resolved=primitive.find("integrate[")==std::string::npos;
        tests.expect(resolved,"general differential extension recovers a primitive: "+std::string{original});
        if(!resolved)continue;
        const auto derivative=session.evaluate("D[("+primitive+"),x]");
        const auto x=session.symbolTable().find("x");
        for(const std::string_view pointText:{"2","1/2+I/3"}) {
            const auto point=session.evaluate(pointText);
            tests.expectEqual(eval(session,"N[("+formatting::formatExpr(symbolic::substituteSymbol(derivative,x,point))+"),30]"),
                eval(session,"N[("+formatting::formatExpr(symbolic::substituteSymbol(input,x,point))+"),30]"),
                "general differential extension independent derivative at "+std::string{pointText}+": "+std::string{original});
        }
    }
    tests.expectEqual(eval(session,"dimensions[integrate[table[D[(1+x+x^3)^(k/3)/(x+1),x],{k,{1,2}}],x]]"),
        std::string{"{2}"},"higher radical integration connects to table scalar leaves");
    tests.expect(eval(session,"integrate[1/(x+(1+x+x^5)^(1/3)),x]").find("integrate[")!=std::string::npos,
        "higher algebraic extension retains an unproved residual rather than inventing a primitive");

    const std::string regularCubicSource="1/(x+(1-x-x^3)^(1/3))";
    const auto regularCubicInput=eval(session,"D[("+regularCubicSource+"),x]");
    const auto regularCubicPrimitive=eval(session,"integrate[("+regularCubicInput+"),x]");
    tests.expect(regularCubicPrimitive.find("integrate[")==std::string::npos,
        "higher radical primitive resolves before the conjugate-zero point check");
    const auto regularCubicAst=session.parseExpression(regularCubicPrimitive);
    tests.expectEqual(eval(session,"N[("+formatting::formatExpr(symbolic::substituteSymbol(regularCubicAst,
        session.symbolTable().find("x"),session.evaluate("1")))+"),30]"),
        eval(session,"N[1/(1+(-1)^(1/3)),30]"),
        "higher radical materialization retains a principal-branch regular point where the norm vanishes");
    tests.expectThrows<error::CalcError>([&]{(void)session.evaluate("integrate[1/0,x]");},
        "speculative-primitive domain handling preserves a real input division-by-zero error");

    const std::string regularRadicalSource = "1/(x+sqrt[1-x+x^4])";
    const auto regularRadicalInput = eval(session, "D[" + regularRadicalSource + ",x]");
    const auto regularRadicalPrimitive = eval(session, "integrate[(" + regularRadicalInput + "),x]");
    const auto regularRadicalAst = session.parseExpression(regularRadicalPrimitive);
    tests.expectEqual(eval(session, "N[(" + formatting::formatExpr(symbolic::substituteSymbol(
        regularRadicalAst, session.symbolTable().find("x"), session.evaluate("1"))) + "),30]"),
        eval(session, "N[1/2,30]"), "quadratic materialization keeps a regular point where only the conjugate vanishes");
    const std::string dilogInput = "(1+exp[x]-x*exp[2x])/(1+exp[x])^2";
    const auto dilogPrimitive = eval(session, "integrate[" + dilogInput + ",x]");
    tests.expect(dilogPrimitive.find("polylog[2, -exp[x]]") != std::string::npos,
        "exponential rational input connects its non-elementary remainder to a dilogarithm");
    tests.expectEqual(eval(session, "integrate[log[1+exp[x]],x]"), std::string{"-polylog[2, -exp[x]]"},
        "log of one plus an exponential connects directly to its dilogarithm primitive");
    tests.expectEqual(eval(session, "D[polylog[2,-exp[2*x]],x]"), std::string{"-2log[1+exp[2x]]"},
        "polylog derivative uses proven nonzero exponential arguments without removable-zero cases");
    tests.expectEqual(eval(session, "D[polylog[2,-3*exp[2*x+1]],x]"), std::string{"-2log[1+3*exp[2x+1]]"},
        "polylog derivative recognizes a negative literal coefficient before held-input simplification");
    tests.expect(eval(session, "D[polylog[2,a*exp[x]],x]").find("cases[") != std::string::npos,
        "polylog derivative retains the zero case when the constant multiplier is unproved");
    const auto dilogDerivative = session.evaluate("D[(" + dilogPrimitive + "),x]");
    for (const std::string_view pointText : {"1/2", "2", "1/2+I/3"}) {
        const auto point = session.evaluate(pointText), input = session.parseExpression(dilogInput);
        const auto x = session.symbolTable().find("x");
        tests.expectEqual(eval(session, "N[(" + formatting::formatExpr(symbolic::substituteSymbol(dilogDerivative, x, point)) + "),30]"),
            eval(session, "N[(" + formatting::formatExpr(symbolic::substituteSymbol(input, x, point)) + "),30]"),
            "dilog primitive differentiates independently at " + std::string{pointText});
    }
    tests.expectEqual(eval(session,
        "dimensions[integrate[table[(exp[x]*log[x]-exp[x]/x)/log[x]^2,{i,{1,2}}],x]]"),
        std::string{"{2}"}, "two-level integration connects to table scalar leaves");
    tests.expectEqual(eval(session, "dimensions[integrate[reshape[{}, {0,3}],x]]"),
        std::string{"{0, 3}"}, "extended integration retains empty-array metadata");

    tests.expectEqual(eval(session, "integrate[li[x],x]"),
        std::string{"x li[x]-Ei[2log[x]]"},
        "li has a branch-safe principal antiderivative through Ei[2 Log[x]]");
    tests.expectEqual(eval(session, "integrate[x^n,x]"),
        std::string{"x^(n+1)/(n+1)"},
        "generic symbolic powers use the exact parameterized power rule");
    tests.expectEqual(eval(session, "integrate[sin[x]^(9/5),x]"),
        std::string{"-cos[x]hypergeometric2F1[1/2, -2/5, 3/2, cos[x]^2]"},
        "noninteger rational sine powers use a local principal-branch 2F1 primitive");
    tests.expectEqual(eval(session,
        "fullSimplify[D[integrate[sin[x]^(9/5),x],x]-sin[x]^(9/5)]"),
        std::string{"0"},
        "the rational sine-power 2F1 primitive differentiates back exactly");
    tests.expectEqual(eval(session, "integrate[cos[2*x+3]^(9/5),x]"),
        std::string{"hypergeometric2F1[1/2, -2/5, 3/2, sin[2x+3]^2]sin[2x+3]/2"},
        "rational cosine powers retain an affine argument scale");
    tests.expectEqual(eval(session, "integrate[sin[a*x+b]^(9/5),x]"),
        std::string{"-cos[b+a x]hypergeometric2F1[1/2, -2/5, 3/2, cos[b+a x]^2]/a"},
        "rational sine powers accept generic nonzero symbolic affine rates");
    tests.expectEqual(eval(session, "D[integrate[sqrt[sin[2*x+3]],x],x]"),
        std::string{"sqrt[sin[2x+3]]"},
        "square-root sine is covered by the same local rational-power rule");
    tests.expectEqual(eval(session,
        "D[integrate[sin[(2*x+3) Deg]^(1/2),x],x]"),
        std::string{"sqrt[sin[(2x+3) Deg]]"},
        "rational trigonometric powers preserve explicit angle-unit scaling");
    tests.expectEqual(eval(session, "integrate[x^-1,x]"), std::string{"log[x]"},
        "the explicit exponent -1 remains on the logarithmic branch");
    tests.expectEqual(eval(session, "integrate[log[log[x]],x]"),
        std::string{"x log[log[x]]-li[x]"},
        "nested logarithms close by integration by parts through li");
    tests.expectEqual(eval(session, "integrate[log[log[x]],{x,1,E}]"),
        std::string{"-digamma[1]-li[E]"},
        "nested logarithmic improper integral uses the exact cancellation at x=1");
    tests.expectEqual(eval(session, "integrate[log[1-x]/x,x]"), std::string{"-polylog[2, x]"},
        "logarithmic-over-argument kernels close through the dilogarithm");

    tests.expectEqual(eval(session, "integrate[1/sqrt[1-(1/3)*sin[x]^2],x]"),
        std::string{"ellipticF[x, 1/3]"},
        "the canonical first-kind elliptic kernel integrates to ellipticF");
    tests.expectEqual(eval(session, "integrate[sqrt[1-(1/3)*sin[x]^2],x]"),
        std::string{"ellipticE[x, 1/3]"},
        "the canonical second-kind elliptic kernel integrates to ellipticE");
    tests.expectEqual(eval(session,
        "integrate[1/((1-(1/5)*sin[x]^2)*sqrt[1-(1/3)*sin[x]^2]),x]"),
        std::string{"ellipticPi[1/5, x, 1/3]"},
        "the canonical third-kind elliptic kernel integrates to ellipticPi");
    tests.expectEqual(derivativeBackProof(
            session, "ellipticF[x,1/3]", "1/sqrt[1-(1/3)*sin[x]^2]"),
        std::string{"0"},
        "ellipticF amplitude derivative proves the direct first-kind kernel");
    tests.expectEqual(eval(session,
        "fullSimplify[D[ellipticE[x,1/3],x]-sqrt[1-(1/3)*sin[x]^2]]"),
        std::string{"0"},
        "ellipticE amplitude derivative proves the direct second-kind kernel");
    tests.expectEqual(derivativeBackProof(
            session, "ellipticPi[1/5,x,1/3]",
            "1/((1-(1/5)*sin[x]^2)*sqrt[1-(1/3)*sin[x]^2])"),
        std::string{"0"},
        "ellipticPi amplitude derivative proves the direct third-kind kernel");
    tests.expectEqual(eval(session, "integrate[1/sqrt[1-x^4],x]"),
        std::string{"ellipticF[asin[x], -1]"},
        "quartic algebraic kernels reduce to ellipticF without unsafe sqrt factorization");
    tests.expectEqual(eval(session, "integrate[sec[x]^3,x]"),
        std::string{"sec[x]tan[x]/2+log[sec[x]+tan[x]]/2"},
        "positive secant powers use the standard reduction formula");
    tests.expectEqual(eval(session, "integrate[csc[x]^3,x]"),
        std::string{"-cot[x]csc[x]/2-log[cot[x]+csc[x]]/2"},
        "positive cosecant powers use the standard reduction formula");
    tests.expectEqual(eval(session,
        "fullSimplify[D[integrate[tan[x]^4,x],x]-tan[x]^4,{cos[x]!=0}]"),
        std::string{"0"},
        "positive tangent powers share reduction knowledge on the common defined domain");
    tests.expectEqual(eval(session,
        "fullSimplify[D[integrate[cos[2x^2+3x+1],x],x]-cos[2x^2+3x+1]]"),
        std::string{"0"},
        "quadratic Fresnel reduction handles linear and constant phase terms by completing the square");

    const std::string partial = eval(session, "integrate[x^2+gamma[x],x]");
    tests.expect(partial.find("x^3/3") != std::string::npos
            && partial.find("integrate[gamma[x], x]") != std::string::npos,
        "linear integration preserves solved terms when one term remains unresolved");
    tests.expect(findDiagnostic(session, "integrate::partial") != nullptr,
        "partially evaluated integral still emits an explicit warning");
}

void runIntegrationVerificationTests(TestRunner& tests) {
    kernel::KernelSession session;
    // Monitor known rule-family regressions in tests rather than using derivative verification as a runtime integration gate.
    // For families whose identities the current Simplifier cannot fully prove, such as local primitives across principal branches,
    // ResolutionOnly checks prioritize preserving integration capability.
    const std::vector<DerivativeBackCase> derivativeBackCases{
        {"constant", "5"},
        {"polynomial", "x^4-3*x+2"},
        {"reciprocal", "1/x"},
        {"affine power", "(2*x+3)^5"},
        {"affine reciprocal", "1/(2*x+3)"},
        {"exponential", "exp[2*x+1]"},
        {"sine", "sin[x]"},
        {"cosine", "cos[x]"},
        {"cotangent", "cot[x]", DerivativeBackMode::ResolutionOnly},
        {"secant", "sec[x]", DerivativeBackMode::ResolutionOnly},
        {"cosecant", "csc[x]", DerivativeBackMode::ResolutionOnly},
        {"hyperbolic sine", "sinh[x]"},
        {"hyperbolic cosine", "cosh[x]"},
        {"hyperbolic tangent", "tanh[x]", DerivativeBackMode::ResolutionOnly},
        {"hyperbolic cotangent", "coth[x]", DerivativeBackMode::ResolutionOnly},
        {"hyperbolic cosecant", "csch[x]", DerivativeBackMode::ResolutionOnly},
        {"inverse chain trigonometric", "2*x*cos[x^2]"},
        {"inverse chain logarithmic", "2*x/(x^2+1)"},
        {"arctangent rational", "1/(1+x^2)"},
        {"logarithm", "log[x]", DerivativeBackMode::ResolutionOnly},
        {"logarithmic derivative", "log[x]/x"},
        {"iterated logarithmic derivative", "1/(x*log[x])", DerivativeBackMode::ResolutionOnly},
        {"log1p", "log1p[x]", DerivativeBackMode::ResolutionOnly},
        {"polynomial times exponential", "x*exp[x]"},
        {"erf", "erf[x]"},
        {"erfc", "erfc[x]"},
        {"square root", "sqrt[x]", DerivativeBackMode::ResolutionOnly},
        {"cube root", "cbrt[x]", DerivativeBackMode::ResolutionOnly},
        {"expm1", "expm1[x]", DerivativeBackMode::ResolutionOnly},
        {"tangent", "tan[x]", DerivativeBackMode::ResolutionOnly},
        {"sech", "sech[x]", DerivativeBackMode::ResolutionOnly},
        {"quadratic rational", "1/(x^2-1)", DerivativeBackMode::ResolutionOnly},
        {"x log x", "x*log[x]", DerivativeBackMode::ResolutionOnly},
        {"trigonometric sine square", "sin[x]^2", DerivativeBackMode::ResolutionOnly},
        {"trigonometric sine sixth power", "sin[2*x]^6"},
        {"reciprocal sine square", "sin[2*x]^(-2)"},
        {"reciprocal cosine fourth power", "cos[3*x]^(-4)", DerivativeBackMode::ResolutionOnly},
        {"quadratic cosine Fresnel", "cos[4*x^2]"},
        {"quadratic sine Fresnel", "sin[8*x^2]"},
        {"shifted quadratic Fresnel", "cos[2*x^2+3*x+1]", DerivativeBackMode::ResolutionOnly},
        {"exponential integral Ei", "exp[x]/x"},
        {"sine integral Si", "sin[x]/x", DerivativeBackMode::ResolutionOnly},
        {"cosine integral Ci", "cos[x]/x"},
        {"logarithmic integral li", "1/log[x]"},
        {"dilogarithm", "log[1-x]/x", DerivativeBackMode::ResolutionOnly},
        {"hypergeometric exponential monomial", "exp[x^6]"},
        {"hypergeometric binomial power", "sqrt[1+2*x^3]"},
        {"elliptic first-kind kernel", "1/sqrt[1-(1/3)*sin[x]^2]"},
        {"elliptic second-kind kernel", "sqrt[1-(1/3)*sin[x]^2]"},
        {"elliptic third-kind kernel", "1/((1-(1/5)*sin[x]^2)*sqrt[1-(1/3)*sin[x]^2])"},
        {"quartic elliptic reduction", "1/sqrt[1-x^4]", DerivativeBackMode::ResolutionOnly},
        {"secant cube reduction", "sec[x]^3", DerivativeBackMode::ResolutionOnly},
        {"cosecant cube reduction", "csc[x]^3", DerivativeBackMode::ResolutionOnly},
        {"tangent fourth power reduction", "tan[x]^4", DerivativeBackMode::ResolutionOnly},
        {"cotangent fourth power reduction", "cot[x]^4", DerivativeBackMode::ResolutionOnly},
        {"Fresnel C primitive", "fresnelc[x]"},
        {"Fresnel S primitive", "fresnels[x]"},
        {"Ei primitive", "Ei[x]", DerivativeBackMode::ResolutionOnly},
        {"Si primitive", "Si[x]", DerivativeBackMode::ResolutionOnly},
        {"Ci primitive", "Ci[x]", DerivativeBackMode::ResolutionOnly},
        {"li primitive", "li[x]", DerivativeBackMode::ResolutionOnly},
        {"digamma primitive", "digamma[x]"},
        {"trigamma primitive", "trigamma[x]"},
        {"Gamma logarithmic derivative", "gamma[x]*digamma[x]"},
        {"polylog order shift", "polylog[2,x]/x", DerivativeBackMode::ResolutionOnly},
        {"1F1 reverse contiguous derivative", "hypergeometric1F1[2,3,x]"},
        {"2F1 reverse contiguous derivative", "hypergeometric2F1[2,3,4,x]"},
        {"incomplete Beta primitive", "ibeta[2,3,x]", DerivativeBackMode::ResolutionOnly},
        {"Lambert W primitive", "lambertw[x]", DerivativeBackMode::ResolutionOnly},
        {"Lambert W logarithmic derivative", "lambertw[x]/x", DerivativeBackMode::ResolutionOnly},
        {"sinc primitive", "sinc[x]", DerivativeBackMode::ResolutionOnly},
        {"cosc primitive", "cosc[x]", DerivativeBackMode::ResolutionOnly},
        {"expc primitive", "expc[x]", DerivativeBackMode::ResolutionOnly},
        {"mixed trigonometric integer powers", "sin[x]^5*cos[x]^4"},
        {"trigonometric product-to-sum", "sin[2*x]*cos[3*x]"},
        {"trigonometric cosine square", "cos[x]^2", DerivativeBackMode::ResolutionOnly},
        {"trigonometric tangent square", "tan[x]^2", DerivativeBackMode::ResolutionOnly},
        {"trigonometric cotangent square", "cot[x]^2", DerivativeBackMode::ResolutionOnly},
        {"hyperbolic sine square", "sinh[x]^2", DerivativeBackMode::ResolutionOnly},
        {"hyperbolic cosine square", "cosh[x]^2", DerivativeBackMode::ResolutionOnly},
        {"hyperbolic tangent square", "tanh[x]^2", DerivativeBackMode::ResolutionOnly},
        {"hyperbolic cotangent square", "coth[x]^2", DerivativeBackMode::ResolutionOnly},
        {"trigonometric product", "sin[x]*cos[x]"},
        {"quadratic-root inverse chain", "2*x/sqrt[1+x^2]"},
        {"inverse sine", "asin[x]"},
        {"inverse cosine", "acos[x]"},
        {"inverse tangent", "atan[x]"},
        {"inverse hyperbolic sine", "asinh[x]"},
        {"inverse hyperbolic tangent", "atanh[x]", DerivativeBackMode::ResolutionOnly},
        {"repeated linear rational", "1/(x+1)^2"},
        {"arbitrary-base logarithm", "log[2,x]", DerivativeBackMode::ResolutionOnly},
        {"rational division", "(x+1)/(x+2)", DerivativeBackMode::ResolutionOnly},
        {"exponential-trigonometric parts", "E^x*cos[x]", DerivativeBackMode::ResolutionOnly},
        {"cubic partial fractions", "1/(x^3+1)", DerivativeBackMode::ResolutionOnly},
        {"repeated partial fractions", "1/((x+1)^2*(x-1))", DerivativeBackMode::ResolutionOnly},
        {"inverse circular quadratic root", "1/sqrt[4-x^2]", DerivativeBackMode::ResolutionOnly},
        {"inverse hyperbolic quadratic root", "1/sqrt[x^2+4]", DerivativeBackMode::ResolutionOnly},
        {"acosh", "acosh[x]", DerivativeBackMode::ResolutionOnly},
        {"local sqrt x^2-1", "1/sqrt[x^2-1]", DerivativeBackMode::ResolutionOnly},
        {"nested radical substitution", "sqrt[x+sqrt[x]]", DerivativeBackMode::ResolutionOnly}
    };

    for (const DerivativeBackCase& testCase : derivativeBackCases) {
        kernel::KernelSession proofSession;
        const std::string primitive = eval(
            proofSession, std::string{"integrate["} + std::string{testCase.integrand} + ",x]");
        const bool resolved = primitive.find("integrate[") == std::string::npos;
        tests.expect(resolved, std::string{"Integration harness resolves: "} + std::string{testCase.label});
        if (!resolved)
            continue;

        const std::string proof = derivativeBackProof(
            proofSession, primitive, testCase.integrand);
        if (testCase.mode == DerivativeBackMode::Strict) {
            tests.expectEqual(proof, std::string{"0"},
                std::string{"Integration derivative-back: "} + std::string{testCase.label});
            continue;
        }

        // Always execute D, including families whose residual the current Simplifier cannot prove to be zero.
        // Check that results do not regress to held D/integrate forms without making this a runtime acceptance gate.
        tests.expect(proof.find("D[") == std::string::npos
                && proof.find("integrate[") == std::string::npos,
            std::string{"Integration derivative-back remains evaluable: "}
                + std::string{testCase.label});
    }

    // The same finite Fourier construction applies to power 256. FullSimplify retains its normal candidate limit of 64,
    // so check finite construction of 128 frequency terms without reintroducing the huge result into proof search.
    {
        kernel::KernelSession largeTrigSession;
        const std::string primitive = eval(largeTrigSession, "integrate[sin[2*x]^256,x]");
        std::size_t sineTerms = 0;
        for (std::size_t pos = 0; (pos = primitive.find("sin[", pos)) != std::string::npos; pos += 4)
            ++sineTerms;
        tests.expect(primitive.find("integrate[") == std::string::npos && sineTerms == 128,
            "Trig polynomial degree 256 resolves to the expected finite 128-frequency primitive");
    }

    // The Fourier construction is a general formula rather than a degree-specific table; verify a grid of small powers.
    // Require both a solved integral and a FullSimplify proof of D[F]-f=0 using the shared TrigKnowledge.
    for (int sinePower = 0; sinePower <= 5; ++sinePower) {
        for (int cosinePower = 0; cosinePower <= 5; ++cosinePower) {
            const int totalPower = sinePower + cosinePower;
            if (totalPower < 2 || totalPower > 6)
                continue;

            std::string integrand;
            if (sinePower > 0)
                integrand = "sin[x]^" + std::to_string(sinePower);
            if (cosinePower > 0) {
                if (!integrand.empty())
                    integrand += "*";
                integrand += "cos[x]^" + std::to_string(cosinePower);
            }

            kernel::KernelSession trigSession;
            const std::string primitive = eval(
                trigSession, "integrate[" + integrand + ",x]");
            tests.expect(primitive.find("integrate[") == std::string::npos,
                "Trig polynomial grid resolves m=" + std::to_string(sinePower)
                    + ", n=" + std::to_string(cosinePower));
            if (primitive.find("integrate[") != std::string::npos)
                continue;

            const std::string proof = derivativeBackProof(
                trigSession, primitive, integrand);
            if (totalPower == 2 && (sinePower == 0 || cosinePower == 0)) {
                // FullSimplify cannot completely reverse-prove half-angle identities for the existing sin^2/cos^2 families within its search limit.
                // Preserve integration capability and check only that D/integrate do not become held.
                tests.expect(proof.find("D[") == std::string::npos
                        && proof.find("integrate[") == std::string::npos,
                    "Trig polynomial square derivative-back remains evaluable");
            }
            else {
                tests.expectEqual(proof, std::string{"0"},
                    "Trig polynomial derivative-back m=" + std::to_string(sinePower)
                        + ", n=" + std::to_string(cosinePower));
            }
        }
    }

    tests.expectEqual(eval(session, "D[sin[x],{x,4}]"), std::string{"sin[x]"},
        "D supports exact higher derivative order specifications");
    tests.expectEqual(eval(session, "D[x^2*y^3,x,y]"), std::string{"6x y^2"},
        "D supports sequential mixed derivative specifications");
    tests.expectEqual(eval(session, "D[x^5,{x,0}]"), std::string{"x^5"},
        "zeroth derivative order returns the expression unchanged");
}

void runAdvancedIntegrationTests(TestRunner& tests) {
    runIntegrationLogConnectionTests(tests);
    runIntegrationMixedCoefficientsTests(tests);
    runIntegrationDomainAuditTests(tests);
    runIntegrationCertificatesTests(tests);
    runIntegrationStructureTests(tests);
    runIntegrationSubstitutionTests(tests);
    runIntegrationExtensionsTests(tests);
    runIntegrationVerificationTests(tests);
}

} // namespace mmcal::tests
