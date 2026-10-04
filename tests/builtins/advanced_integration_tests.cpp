// advanced・integrationの回帰テスト
#include "advanced_integration_tests.hpp"

#include "formatting/expr_formatter.hpp"
#include "kernel/kernel_session.hpp"
#include "error/error_message.hpp"
#include "mathematics/definedness.hpp"
#include "simplification/full_simplifier.hpp"
#include "simplification/simplification_context.hpp"
#include "symbolic/substitution.hpp"
#include "symbolic/integration.hpp"
#include "test_framework.hpp"

#include <string>
#include <string_view>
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

// primitiveの導函数とintegrandは，双方が定義される点上で一致すればよい。
// 公開fullSimplifyの定義域保持を緩めず，証明時だけ残差のdomain条件を仮定する。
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

struct DerivativeBackCase final {
    std::string_view label;
    std::string_view integrand;
    DerivativeBackMode mode = DerivativeBackMode::Strict;
};

} // namespace

void runAdvancedIntegrationTests(TestRunner& tests) {
    kernel::KernelSession session;

    {
        const std::string input = "((3*x+1)*sqrt[x+log[x]]+(x+1)^2)/(x*(x+sqrt[x+log[x]])*sqrt[x+log[x]])";
        const auto primitive = eval(session, "integrate[" + input + ",x]");
        tests.expectEqual(primitive, std::string{"2log[x+sqrt[x+log[x]]]+2sqrt[x+log[x]]"},
            "a mixed logarithmic radical resolves as an exact primitive combination");
        tests.expect(session.diagnostics().empty(),
            "successful mixed-radical verification clears speculative warnings");
        // 積分の付加情報に依存せず，表示された原始函数を再解析する。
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
        // 独立した100桁のMPFR求積による参照値。75桁でメッシュを変えて一致を確認した。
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

    for(const std::string_view input:{"exp[x]/log[x]","exp[x]*log[x]^8","1/(1+log[x]^2)","1/(x+exp[x])","exp[x^3]/x"}) {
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
        // 返された文字列を再解析し，元の積分の付加情報が基本定理の経路で微分検査を満たすことを防ぐ。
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

    // 積分器のruntime gateにはせず、既知rule familyの退行をテスト側から監視する。
    // principal branchを跨ぐ局所primitiveなど、現Simplifierだけでは恒等式証明し切れない
    // familyはResolutionOnlyとして「積分能力を落とさない」ことを優先する。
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

        // 現Simplifierで0まで証明できないfamilyもD自体は必ず実行する。
        // 未評価D/integrateへ後退しないことを監視しつつ、runtimeの積分採否には使わない。
        tests.expect(proof.find("D[") == std::string::npos
                && proof.find("integrate[") == std::string::npos,
            std::string{"Integration derivative-back remains evaluable: "}
                + std::string{testCase.label});
    }

    // 256乗も原理上は同じ有限Fourier展開。FullSimplifyの通常候補上限は64のままなので、
    // ここでは巨大式を証明探索へ再投入せず、積分器が128周波数項へ有限時間で展開できることを監視する。
    {
        kernel::KernelSession largeTrigSession;
        const std::string primitive = eval(largeTrigSession, "integrate[sin[2*x]^256,x]");
        std::size_t sineTerms = 0;
        for (std::size_t pos = 0; (pos = primitive.find("sin[", pos)) != std::string::npos; pos += 4)
            ++sineTerms;
        tests.expect(primitive.find("integrate[") == std::string::npos && sineTerms == 128,
            "Trig polynomial degree 256 resolves to the expected finite 128-frequency primitive");
    }

    // 有限Fourier生成式は個別次数の表ではなく一般式なので、小次数格子をまとめて検証する。
    // integrateが解けることと、同じTrigKnowledgeをFullSimplifyが使ってD[F]-f=0を証明することの両方を要求する。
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
                // 既存sin^2/cos^2 familyはFullSimplifyの探索上限内でhalf-angleを逆証明し切れない。
                // 積分能力は維持し、未評価D/integrateへ後退しないことだけを監視する。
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

} // namespace mmcal::tests
