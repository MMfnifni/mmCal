// Regression tests for calculus knowledge.
#include "calculus_knowledge_tests.hpp"
#include "builtins/array.hpp"
#include "solver/solution_set.hpp"
#include "mathematics/assumption_set.hpp"
#include "mathematics/assumption_parser.hpp"

#include "error/error_message.hpp"
#include "formatting/expr_formatter.hpp"
#include "kernel/kernel_session.hpp"
#include "mathematics/angle.hpp"
#include "solver/real_function_analysis.hpp"
#include "test_framework.hpp"

#include <string>
#include <string_view>
#include <utility>

namespace mmcal::tests {
namespace {

[[nodiscard]] std::string eval(kernel::KernelSession& session, std::string_view source) {
    return formatting::formatExpr(session.evaluate(source));
}

[[nodiscard]] std::size_t countOccurrences(
    std::string_view text, std::string_view needle) {
    std::size_t count = 0;
    for (std::size_t position = 0;
         (position = text.find(needle, position)) != std::string_view::npos;
         position += needle.size())
        ++count;
    return count;
}


[[nodiscard]] std::string intervalText(const solver::RealDomainInterval& interval) {
    std::string result = interval.lowerInclusive ? "[" : "(";
    result += interval.lower ? formatting::formatExpr(*interval.lower) : "-Infinity";
    result += ", ";
    result += interval.upper ? formatting::formatExpr(*interval.upper) : "Infinity";
    result += interval.upperInclusive ? "]" : ")";
    return result;
}

[[nodiscard]] std::string rangeText(const solver::RealValueRange& range) {
    std::string result = range.lowerInclusive ? "[" : "(";
    result += formatting::formatExpr(range.lower);
    result += ", ";
    result += formatting::formatExpr(range.upper);
    result += range.upperInclusive ? "]" : ")";
    return result;
}

[[nodiscard]] const evaluation::EvaluationDiagnostic* findDiagnostic(
    const kernel::KernelSession& session,
    std::string_view code) {
    for (const auto& diagnostic : session.diagnostics())
        if (diagnostic.code == code)
            return &diagnostic;
    return nullptr;
}

} // namespace

void runCalculusApplicationsTests(TestRunner& tests) {
    kernel::KernelSession session;
    // Independent closed forms, held results, and type checks for Riemann sums, growth, Gamma ratios, integral sequences, and geometry.
    struct CalculusApplicationCase final {const char* source;const char* expected;const char* kind;};
    const CalculusApplicationCase applicationCases[]{
        {"limit[sum[(k/n)^0/n,{k,1,n}],n,Infinity]","1","exact"},
        {"limit[sum[(k/n)^1/n,{k,1,n}],n,Infinity]","1/2","exact"},
        {"limit[sum[(k/n)^2/n,{k,1,n}],n,Infinity]","1/3","exact"},
        {"limit[sum[(k/n)^3/n,{k,1,n}],n,Infinity]","1/4","exact"},
        {"limit[sum[(k/n)^4/n,{k,1,n}],n,Infinity]","1/5","exact"},
        {"limit[sum[(k/n)^5/n,{k,1,n}],n,Infinity]","1/6","exact"},
        {"limit[sum[(k/n)^8/n,{k,1,n}],n,Infinity]","1/9","exact"},
        {"limit[sum[(k/n)^12/n,{k,1,n}],n,Infinity]","1/13","exact"},
        {"limit[sum[(k/n)^1/n,{k,0,n-1}],n,Infinity]","1/2","exact"},
        {"limit[sum[(k/n)^2/n,{k,0,n-1}],n,Infinity]","1/3","exact"},
        {"limit[sum[(k/n)^4/n,{k,0,n-1}],n,Infinity]","1/5","exact"},
        {"limit[sum[(k/n)^6/n,{k,0,n-1}],n,Infinity]","1/7","exact"},
        {"limit[sum[exp[k/n]/n,{k,1,n}],n,Infinity]","E-1","numeric"},
        {"limit[sum[sin[k/n]/n,{k,1,n}],n,Infinity]","1-cos[1]","numeric"},
        {"limit[sum[cos[k/n]/n,{k,1,n}],n,Infinity]","sin[1]","numeric"},
        {"limit[sum[sqrt[k/n]/n,{k,1,n}],n,Infinity]","2/3","numeric"},
        {"limit[sum[abs[2*k/n-1]/n,{k,1,n}],n,Infinity]","1/2","numeric"},
        {"limit[sum[1/(n+k),{k,1,n}],n,Infinity]","log[2]","numeric"},
        {"limit[sum[1/(n*(1+(k/n)^2)),{k,1,n}],n,Infinity]","Pi/4","numeric"},
        {"limit[sum[exp[(k-1/2)/n]/n,{k,1,n}],n,Infinity]","E-1","numeric"},
        {"limit[sum[sin[(k+1/2)/n]/n,{k,0,n-1}],n,Infinity]","1-cos[1]","numeric"},
        {"limit[sum[cases[1 if k/n<1/2;2]/n,{k,1,n}],n,Infinity]","3/2","numeric"},
        {"limit[sum[cases[(k/n)^2 if k/n<1/2;1]/n,{k,1,n}],n,Infinity]","13/24","numeric"},
        {"limit[sum[2*exp[-1+2*k/n]/n,{k,1,n}],n,Infinity]","E-1/E","numeric"},
        {"limit[sum[3*sin[3*(k-1/2)/n]/n,{k,1,n}],n,Infinity]","1-cos[3]","numeric"},
        {"limit[sum[sin[k/n],{k,1,n}]/n,n,Infinity]","1-cos[1]","numeric"},
        {"limit[cases[x^2 if x<1;3/x],x,Infinity]","0","exact"},
        {"limit[cases[3/x if x<0;x^2],x,-Infinity]","0","exact"},
        {"limit[sum[k^3,{k,1,n}],n,-Infinity]","0","exact"},
        {"limit[x^100/exp[x],x,Infinity]","0","exact"},
        {"limit[x^1000/exp[x],x,Infinity]","0","exact"},
        {"limit[x^1000/(1+x^500*exp[x]),x,Infinity]","0","exact"},
        {"limit[log[x]^200/x^(1/3),x,Infinity]","0","exact"},
        {"limit[exp[-x^2]*x^1000,x,Infinity]","0","exact"},
        {"limit[exp[x^2]/exp[x^2+x],x,Infinity]","0","exact"},
        {"limit[x^20*cos[x]/exp[x],x,Infinity]","0","exact"},
        {"limit[exp[-x^2]/log[x]^20,x,Infinity]","0","exact"},
        {"limit[(1/2)^x*x^100,x,Infinity]","0","exact"},
        {"limit[exp[x]/x^1000,x,Infinity]","Infinity","exact"},
        {"limit[2^x/x^20,x,Infinity]","Infinity","exact"},
        {"limit[3^x/x^1000,x,Infinity]","Infinity","exact"},
        {"limit[x^(1/3)/log[x]^200,x,Infinity]","Infinity","exact"},
        {"limit[exp[x^2+x]/exp[x^2],x,Infinity]","Infinity","exact"},
        {"limit[-exp[x]/x^100,x,Infinity]","-Infinity","exact"},
        {"limit[log[-x]^100/(-x),x,-Infinity]","0","exact"},
        {"limit[x^101/exp[-x],x,-Infinity]","0","exact"},
        {"limit[exp[-x]/x^101,x,-Infinity]","-Infinity","exact"},
        {"limit[gamma[x+1/2]/(gamma[x]*sqrt[x]),x,Infinity]","1","exact"},
        {"limit[gamma[x-1/2]*sqrt[x]/gamma[x],x,Infinity]","1","exact"},
        {"limit[gamma[x+3]/(gamma[x]*x^3),x,Infinity]","1","exact"},
        {"limit[gamma[2*x+3]/(gamma[2*x]*(2*x)^3),x,Infinity]","1","exact"},
        {"limit[gamma[x]*x^3/gamma[x+3],x,Infinity]","1","exact"},
        {"limit[gamma[-x+1/2]/(gamma[-x]*sqrt[-x]),x,-Infinity]","1","exact"},
        {"limit[gamma[x+1]/gamma[x],x,Infinity]","Infinity","exact"},
        {"limit[gamma[x]/gamma[x+1],x,Infinity]","0","exact"},
        {"limit[gamma[2*x+1/2]/(gamma[2*x]*sqrt[x]),x,Infinity]","sqrt[2]","numeric"},
        {"limit[beta[n+1,1/2]*sqrt[n],n,Infinity]","sqrt[Pi]","numeric"},
        {"limit[sqrt[n]*integrate[sin[x]^n,{x,0,Pi/2},n>0],n,Infinity]","sqrt[Pi/2]","numeric"},
        {"limit[n*integrate[sin[x]^n,{x,0,Pi/2},n>0]^2,n,Infinity]","Pi/2","numeric"},
        {"limit[integrate[sin[x]^(n+2),{x,0,Pi/2},n>0]/integrate[sin[x]^n,{x,0,Pi/2},n>0],n,Infinity]","1","exact"},
        {"limit[sqrt[n]*integrate[cos[x]^n,{x,0,Pi/2},n>0],n,Infinity]","sqrt[Pi/2]","numeric"},
        {"limit[n*integrate[cos[x]^n,{x,0,Pi/2},n>0]^2,n,Infinity]","Pi/2","numeric"},
        {"limit[integrate[cos[x]^(n+2),{x,0,Pi/2},n>0]/integrate[cos[x]^n,{x,0,Pi/2},n>0],n,Infinity]","1","exact"},
        {"limit[sqrt[n]*integrate[cos[x]^n,{x,0,Pi/2}],n,Infinity]","sqrt[Pi/2]","numeric"},
        {"limit[integrate[x^n,{x,0,1},n>0]*n,n,Infinity]","1","exact"},
        {"fullSimplify[integrate[cos[x]^(n+2),{x,0,Pi/2},n>0]-(n+1)/(n+2)*integrate[cos[x]^n,{x,0,Pi/2},n>0],n>0]","0","exact"},
        {"areaBetween[x,x^2,{x,0,1}]","1/6","numeric"},
        {"areaBetween[x,x^2,{x,1,0}]","1/6","numeric"},
        {"areaBetween[x^2,2,{x,-2,2}]","(16*sqrt[2]-8)/3","numeric"},
        {"areaBetween[x^3,x,{x,-1,1}]","1/2","numeric"},
        {"areaBetween[sin[x],{x,0,2*Pi}]","4","numeric"},
        {"areaBetween[-x,{x,0,1}]","1/2","numeric"},
        {"areaBetween[cases[1 if x<1/2;2],{x,0,1}]","3/2","numeric"},
        {"revolutionVolume[x,{x,0,1}]","Pi/3","numeric"},
        {"revolutionVolume[-x,{x,1,0}]","Pi/3","numeric"},
        {"revolutionVolume[2,x,{x,0,1}]","11*Pi/3","numeric"},
        {"revolutionVolume[sqrt[1-x^2],{x,-1,1}]","4*Pi/3","numeric"},
        {"revolutionVolume[sin[x],{x,0,Pi}]","Pi^2/2","numeric"},
        {"revolutionVolume[2,1,{x,2,0}]","6*Pi","numeric"},
        {"arcLength[3*x+1,{x,-1,2}]","3*sqrt[10]","numeric"},
        {"arcLength[x^2,{x,0,1}]","sqrt[5]/2+asinh[2]/4","numeric"},
        {"arcLength[2*x^(3/2)/3,{x,0,3}]","14/3","numeric"},
        {"arcLength[{cos[t],sin[t]},{t,0,2*Pi}]","2*Pi","numeric"},
        {"arcLength[{cos[t],sin[t],t},{t,0,2*Pi}]","2*Pi*sqrt[2]","numeric"},
        {"arcLength[{t-sin[t],1-cos[t]},{t,0,2*Pi}]","8","numeric"},
        {"arcLength[{2*cos[t],sin[t]},{t,0,2*Pi}]","8*ellipticE[Pi/2,3/4]","numeric"},
        {"arcLength[{3*cos[t],2*sin[t]},{t,2*Pi,0}]","12*ellipticE[Pi/2,5/9]","numeric"},
        {"arcLength[{cos[t],sin[t]},{t,0,4*Pi}]","4*Pi","numeric"},
        {"surfaceOfRevolution[x,{x,0,1}]","Pi*sqrt[2]","numeric"},
        {"surfaceOfRevolution[-x,{x,0,1}]","Pi*sqrt[2]","numeric"},
        {"surfaceOfRevolution[1,{x,2,0}]","4*Pi","numeric"},
        {"surfaceOfRevolution[x^2,{x,0,1}]","Pi*(18*sqrt[5]-asinh[2])/32","numeric"},
        {"surfaceOfRevolution[{t,t},{t,0,1}]","Pi*sqrt[2]","numeric"},
        {"integrate[sqrt[1-3/4*sin[x]^2],{x,0,2*Pi}]","4*ellipticE[Pi/2,3/4]","numeric"},
        {"integrate[sqrt[2-2*cos[x]],{x,0,2*Pi}]","8","numeric"},
        {"integrate[sqrt[4-3*cos[x]^2],{x,0,2*Pi}]","8*ellipticE[Pi/2,3/4]","numeric"},
        {"integrate[x*(x-x^2),{x,0,1}]/areaBetween[x,x^2,{x,0,1}]","1/2","numeric"},
        {"integrate[(x^2-x^4)/2,{x,0,1}]/areaBetween[x,x^2,{x,0,1}]","2/5","numeric"},
        {"limit[sum[log[k/n]/n,{k,1,n}],n,Infinity]","limit","held"},
        {"limit[sum[1/(n*(2*k/n-1)),{k,1,n}],n,Infinity]","limit","held"},
        {"limit[sum[cases[1 if k/n!=1/2]/n,{k,1,n}],n,Infinity]","limit","held"},
        {"limit[gamma[x+1]/gamma[2*x+1],x,Infinity]","limit","held"},
        {"limit[gamma[I*x+1]/gamma[I*x+2],x,Infinity]","limit","held"},
        {"limit[integrate[cos[t]^n,{t,0,Pi/2},n<0],n,Infinity]","limit","held"},
        {"limit[exp[-x]*gamma[x],x,Infinity]","limit","held"},
        {"areaBetween[1/x,{x,-1,1}]","areaBetween","held"},
        {"areaBetween[f[x],{x,0,1}]","areaBetween","held"},
        {"revolutionVolume[x,1,{x,0,2}]","revolutionVolume","held"},
        {"revolutionVolume[1,-1,{x,0,1}]","revolutionVolume","held"},
        {"arcLength[abs[x],{x,-1,1}]","arcLength","held"},
        {"arcLength[sqrt[x],{x,0,1}]","arcLength","held"},
        {"arcLength[f[x],{x,0,1}]","arcLength","held"},
        {"arcLength[D[integrate[1/t,{t,0,x}],x],{x,1,2}]","arcLength","held"},
        {"surfaceOfRevolution[1/x,{x,-1,1}]","surfaceOfRevolution","held"},
        {"revolutionVolume[x,{x,-1,1},x>0]","revolutionVolume","held"},
        {"series[2^x/x^20,{x,Infinity,6}]","series","held"},
        {"series[x^20*exp[1/x],{x,0,3}]","series","held"},
        {"series[x^20*sin[1/x],{x,0,3}]","series","held"},
        {"series[x^20*gamma[1/x],{x,0,3}]","series","held"},
        {"areaBetween[{x,x^2},{x,0,1}]","TypeError","error"},
        {"revolutionVolume[x,{1,0,1}]","TypeError","error"},
        {"arcLength[{x},{x,0,1}]","TypeError","error"},
        {"arcLength[{{x,x^2}},{x,0,1}]","TypeError","error"},
        {"surfaceOfRevolution[{x,x^2,x^3},{x,0,1}]","TypeError","error"},
        {"arcLength[x,{x,0,1},0]","TypeError","error"},
        {"limit[sum[f[k/n]/n,{k,1,n}],n,Infinity]","NameError","error"},
        {"areaBetween[x,{x,1,1}]","0","exact"},
        {"revolutionVolume[x,{x,1,1}]","0","exact"},
        {"arcLength[x^2,{x,1,1}]","0","exact"},
        {"surfaceOfRevolution[x,{x,1,1}]","0","exact"},
        {"D[areaBetween[x,x^2,{x,0,1}],x]","0","exact"},
        {"limit[arcLength[{cos[x],sin[x]},{x,0,2*Pi}],x,Infinity]","2Pi","exact"},
        {"D[revolutionVolume[a*x,{x,0,1},a>0],a]","2a Pi/3","exact"},
    };
    for (const auto& test:applicationCases) {
        kernel::KernelSession application;const std::string source=test.source,kind=test.kind;
        if (kind=="error") {
            bool caught=false;
            try {static_cast<void>(application.evaluate(source));}
            catch (const error::CalcError& failure) {caught=failure.type()==(std::string{test.expected}=="NameError" ? error::CalcErrorType::Name:error::CalcErrorType::Type);}
            tests.expect(caught,"type/name contract: "+source);
            tests.expectEqual(eval(application,"1+1"),std::string{"2"},"error recovery: "+source);
            continue;
        }
        const auto value=eval(application,kind=="numeric" ? "N["+source+",30]":source);
        const bool warned=!application.diagnostics().empty();
        if (kind=="held") {
            tests.expect(value.starts_with(std::string{test.expected}+"["),"unproved source stays held: "+source);
            tests.expect(warned,"held diagnostic: "+source);
        } else {
            const auto oracle=eval(application,kind=="numeric" ? "N["+std::string{test.expected}+",30]":test.expected);
            tests.expectEqual(value,oracle,"closed-form oracle: "+source);
            tests.expect(!warned,"proved result has no held warning: "+source);
        }
    }
    for (const auto unit:{mathematics::AngleUnit::Radian,mathematics::AngleUnit::Degree,mathematics::AngleUnit::Gradian}) {
        kernel::KernelSession angled;angled.setDefaultAngleUnit(unit);
        const std::string turn=unit==mathematics::AngleUnit::Radian ? "2*Pi":unit==mathematics::AngleUnit::Degree ? "360":"400";
        const std::string inverse=unit==mathematics::AngleUnit::Radian ? "1":unit==mathematics::AngleUnit::Degree ? "180/Pi":"200/Pi";
        tests.expectEqual(eval(angled,"N[areaBetween[sin[x],{x,0,"+turn+"}],30]"),eval(angled,"N[4*("+inverse+"),30]"),"area uses the active angle scale");
        tests.expectEqual(eval(angled,"N[arcLength[{cos[t],sin[t]},{t,0,"+turn+"}],30]"),eval(angled,"N[2*Pi,30]"),"circle length is invariant under angle coordinates");
        tests.expectEqual(eval(angled,"N[arcLength[{cos[t Rad],sin[t Rad]},{t,0,2*Pi}],30]"),eval(angled,"N[2*Pi,30]"),"explicit Rad overrides the default angle");
        tests.expectEqual(eval(angled,"N[revolutionVolume[sin[x],{x,0,"+turn+"}],30]"),eval(angled,"N[("+turn+")*Pi/2,30]"),"disk volume uses the active angle scale");
    }
    kernel::KernelSession applicationBindings;
    static_cast<void>(applicationBindings.evaluate("x:=7"));static_cast<void>(applicationBindings.evaluate("n:=3"));
    tests.expectEqual(eval(applicationBindings,"areaBetween[x,x^2,{x,0,1}]"),std::string{"1/6"},"graph variable is locally bound");
    tests.expectEqual(eval(applicationBindings,"limit[sum[(k/n)^2/n,{k,1,n}],n,Infinity]"),std::string{"1/3"},"limit parameter shadows its session definition");
    tests.expectEqual(eval(applicationBindings,"sum[(k/n)^4/n,{k,0,n-1}]"),std::string{"17/243"},"zero-index polynomial sum has no artificial endpoint division");
    tests.expectEqual(eval(applicationBindings,"x"),std::string{"7"},"graph binding is restored");
    tests.expectEqual(eval(applicationBindings,"n"),std::string{"3"},"limit binding is restored");
}

void runCalculusProofTests(TestRunner& tests) {
    // Auxiliary functions and integral bounds include intervals, branches, holes, and counterexamples.
    for (const auto& [request,expected]:{
        std::pair{"prove[x-sin[x]>=0,{x,0,Pi}]","True"},
        std::pair{"prove[sin[x]<=x,{x,0,2}]","True"},
        std::pair{"prove[exp[x]>=1+x,{x,-2,2}]","True"},
        std::pair{"prove[log[1+x]<=x,{x,-1/2,2}]","True"},
        std::pair{"prove[x^2>=0,{x,-1,1}]","True"},
        std::pair{"prove[x^2>0,{x,-1,1}]","False"},
        std::pair{"prove[x^2>=1,{x,-1,1}]","False"},
        std::pair{"prove[1/(1+x^2)>0,{x,-2,2}]","True"},
        std::pair{"prove[sin[x]^2+cos[x]^2==1,{x,-2,2}]","True"},
        std::pair{"prove[atan[x]+atan[1/x]==Pi/2,{x,1,2}]","True"},
        std::pair{"prove[atan[x]+atan[1/x]==Pi/2,{x,-2,-1}]","False"},
        std::pair{"prove[atan[x]+atan[1/x]==-Pi/2,{x,-2,-1}]","True"},
        std::pair{"prove[log[x^2]==2*log[x],{x,1,2}]","True"},
        std::pair{"prove[D[Ei[x^3]/3,x]==exp[x^3]/x,{x,1,2}]","True"},
        std::pair{"prove[sqrt[x^2]==x,{x,0,2}]","True"},
        std::pair{"prove[sqrt[x^2]==x,{x,-2,-1}]","False"},
        std::pair{"prove[x/x==1,{x,1,2}]","True"},
        std::pair{"prove[sin[x Deg]>=0,{x,0,180}]","True"},
        std::pair{"prove[D[integrate[exp[-t^2],{t,0,x}],x]>0,{x,0,2}]","True"},
        std::pair{"prove[integrate[exp[-t^2],{t,0,x}]>=0,{x,0,2}]","True"},
        std::pair{"prove[integrate[1/(2+cos[t^3]),{t,0,x}]>=0,{x,0,2}]","True"},
        std::pair{"prove[integrate[1/(2+cos[t^3]),{t,0,1}]<=1,{x,0,1}]","True"},
        std::pair{"prove[integrate[1/(2+cos[t^3]),{t,0,1}]>=integrate[1/(3+cos[t^3]),{t,0,1}],{x,0,1}]","True"},
        std::pair{"prove[integrate[1/(2+cos[x^3]),{x,0,1}]>=integrate[1/(3+cos[x^3]),{x,0,1}],{x,0,1}]","True"},
        std::pair{"prove[integrate[1/(2+cos[t^3]),{t,1,0}]<=integrate[1/(3+cos[t^3]),{t,1,0}],{x,0,1}]","True"},
        std::pair{"prove[exp[x]>=1+x,{x,-2,2},element[x,Real]]","True"},
        std::pair{"prove[a*x>=0,{x,0,1},a>0]","True"},
        std::pair{"prove[integrate[t,{t,-1,1}]>integrate[0,{t,-1,1}],{x,0,1},t>0]","False"},
        std::pair{"integralBounds[exp[-x^2],{x,0,1}]","{exp[-1], 1}"},
        std::pair{"integralBounds[exp[-x^2],{x,1,0}]","{-1, -exp[-1]}"},
        std::pair{"integralBounds[x^2,{x,-1,1}]","{0, 2}"},
        std::pair{"integralBounds[1/(1+x^2),{x,0,1}]","{1/2, 1}"},
        std::pair{"integralBounds[sin[x],{x,0,Pi/2}]","{0, Pi/2}"},
        std::pair{"integralBounds[sin[x Deg],{x,0,90}]","{0, 90}"},
        std::pair{"integralBounds[abs[x],{x,-1,1}]","{0, 2}"},
        std::pair{"integralBounds[x*(1-x),{x,0,1}]","{0, 1/2}"},
        std::pair{"integralBounds[a*x,{x,0,1},a>0]","{0, a}"},
        std::pair{"integralBounds[integrate[1/(2+cos[t^3]),{t,0,x}],{x,0,1}]","{0, 1/(2+cos[1])}"},
        std::pair{"solve[D[integrate[(t-1)*exp[-t^2],{t,0,x}],x]==0,x,Real]","{x == 1}"}}) {
        kernel::KernelSession proofSession;
        tests.expectEqual(eval(proofSession,request),std::string{expected},"interval calculus certificate: "+std::string{request});
        tests.expect(proofSession.diagnostics().empty(),"proved relation or range has no warning: "+std::string{request});
    }
    for (const std::string_view request:{
        "prove[x/x==1,{x,-1,1}]", "prove[1/x>0,{x,-1,1}]",
        "prove[f[x]==f[x],{x,0,1}]", "prove[log[x^2]==2*log[x],{x,-2,-1}]",
        "prove[log[1+x]<=x,{x,-1,2}]", "prove[exp[x]>=1+x,{x,-2,2},x==0]",
        "prove[Infinity>0,{x,0,1}]", "prove[N[0,10]==0,{x,0,1}]",
        "prove[D[integrate[1/t,{t,0,x}],x]>0,{x,1,2}]",
        "prove[D[abs[x],x,x>0]==1,{x,-1,1}]",
        "prove[D[integrate[1/t,{t,-1,x}],x]>0,{x,1,2}]",
        "prove[D[integrate[f[t],{t,0,x}],x]==f[x],{x,0,1}]",
        "integralBounds[x/x,{x,-1,1}]", "integralBounds[1/x,{x,0,1}]",
        "integralBounds[f[x],{x,0,1}]", "integralBounds[a*x,{x,0,1}]",
        "integralBounds[Infinity,{x,0,1}]"}) {
        kernel::KernelSession proofSession;
        const auto result=eval(proofSession,request);
        tests.expect(result.find(request.starts_with("prove") ? "prove[":"integralBounds[")!=std::string::npos,
            "unknown domain or range stays held: "+std::string{request});
        tests.expect(proofSession.diagnostics().empty(),"unknown interval query remains quiet");
    }
    {
        kernel::KernelSession composed;
        const auto result=eval(composed,"prove[sum[D[integrate[1/t,{t,0,x}],x],{k,1,1}]>0,{x,1,2}]");
        tests.expect(result.find("prove[")!=std::string::npos && result.find("D[")!=std::string::npos,
            "an explicit finite sum cannot turn a formal FTC into convergence");
        tests.expectEqual(eval(composed,"D[integrate[f[t],{t,0,x}],x]"),std::string{"f[x]"},
            "the interval proof guard restores the ordinary formal D contract");
    }

    {
        kernel::KernelSession scoped;
        static_cast<void>(eval(scoped,"x:=99"));
        tests.expectEqual(eval(scoped,"prove[x^2>=0,{x,-1,1}]"),std::string{"True"},"prove holds the bound variable");
        tests.expectEqual(eval(scoped,"integralBounds[x^2,{x,0,1}]"),std::string{"{0, 1}"},"range query holds the bound variable");
        tests.expectEqual(eval(scoped,"x"),std::string{"99"},"interval frontends restore the outer binding");
        tests.expectEqual(eval(scoped,"prove[x^2>0,{x,-1,1}]"),std::string{"False"},"counterexample does not use outer x");
    }
}

void runCalculusLimitsTests(TestRunner& tests) {
    kernel::KernelSession session;
    tests.expectEqual(eval(session, "limit[sin[x]/x,x,0]"), std::string{"1"},
        "limit uses D-backed l'Hopital for sin(x)/x");
    tests.expectEqual(eval(session, "limit[(1-cos[x])/x^2,x,0]"), std::string{"1/2"},
        "repeated l'Hopital handles second-order 0/0 limits");
    tests.expectEqual(eval(session, "limit[1/x,x,0,1]"), std::string{"Infinity"},
        "right one-sided rational pole returns positive Infinity");
    tests.expectEqual(eval(session, "limit[1/x,x,0,-1]"), std::string{"-Infinity"},
        "left one-sided rational pole returns negative Infinity");
    tests.expectEqual(eval(session, "limit[abs[x]/x,x,0,1]"), std::string{"1"},
        "right-limit direction is injected into local assumptions");
    tests.expectEqual(eval(session, "limit[abs[x]/x,x,0,-1]"), std::string{"-1"},
        "left-limit direction is injected into local assumptions");
    tests.expectEqual(eval(session, "limit[D[abs[x],x],x,0,1]"), std::string{"1"},
        "right-limit assumptions re-materialize a held derivative after abs simplifies");
    tests.expectEqual(eval(session, "limit[D[abs[x],x],x,0,-1]"), std::string{"-1"},
        "left-limit assumptions re-materialize the opposite held derivative branch");
    tests.expectEqual(eval(session, "limit[D[abs[x],{x,2}],x,0,1]"), std::string{"0"},
        "held repeated derivatives are materialized after directional simplification");
    tests.expectEqual(eval(session, "limit[D[x,{x,4097}],x,0]"), std::string{"0"},
        "Limit materializes held derivatives beyond the former order-4096 cutoff");
    tests.expectEqual(eval(session, "limit[D[x,{x,1000000}],x,0]"), std::string{"0"},
        "Limit shares high-order D zero-termination instead of imposing a separate order cap");
    tests.expectEqual(eval(session, "limit[cases[x if x>=0;-x if x<0],x,0]"),
        std::string{"0"},
        "two-sided limits of variable-dependent cases compare separately simplified side branches");
    tests.expectEqual(eval(session, "limit[cases[1 if x>0;2 if x<0],x,0]"),
        std::string{"Indeterminate"},
        "two-sided cases limits report disagreement between proven side limits");
    tests.expectEqual(eval(session, "limit[solve[x==1,x],x,0]"),
        std::string{"solve[x == 1, x]"},
        "limit does not capture a solve-bound variable during direct substitution");
    tests.expectEqual(eval(session, "limit[solve[y==x,y],x,0]"),
        std::string{"solve[y == 0, y]"},
        "limit still substitutes a free parameter inside solve relations");
    tests.expectEqual(eval(session, "limit[solve[{x+y==1,x>0},{x,y}],x,0]"),
        std::string{"solve[{x+y == 1, x > 0}, {x, y}]"},
        "limit protects solve variable arrays and their constraints from capture");
    tests.expectEqual(eval(session, "limit[grad[x^2,{x}],x,0]"),
        std::string{"{0}"},
        "limit materializes gradient before substituting its coordinate variable");
    tests.expectEqual(eval(session, "limit[divergence[{x^2,y},{x,y}],x,0]"),
        std::string{"1"},
        "limit materializes divergence before substituting its coordinate variables");
    tests.expectEqual(eval(session, "limit[curl[{-y,x},{x,y}],x,0]"),
        std::string{"2"},
        "limit materializes curl before substituting its coordinate variables");
    tests.expectEqual(eval(session, "limit[laplacian[x^2+y^2,{x,y}],x,0]"),
        std::string{"4"},
        "limit materializes laplacian before substituting its coordinate variables");
    tests.expectEqual(eval(session, "limit[jacobian[{x^2,x*y},{x,y}],x,0]"),
        std::string{"{{0, 0}, {y, 0}}"},
        "limit materializes jacobian before substituting its coordinate variables");
    tests.expectEqual(eval(session, "limit[hessian[x^2+x*y+y^2,{x,y}],x,0]"),
        std::string{"{{2, 1}, {1, 2}}"},
        "limit materializes hessian before substituting its coordinate variables");
    tests.expectEqual(eval(session, "limit[directionalDerivative[x^2+y^2,{1,0},{x,y}],x,0]"),
        std::string{"0"},
        "limit materializes directional derivatives before substituting coordinates");
    tests.expectEqual(eval(session, "limit[diff[x^2,x,1],x,0]"),
        std::string{"diff[x^2, x, 1]"},
        "limit does not capture numeric-derivative control variables");
    tests.expectEqual(eval(session, "limit[diff[x^2,x,x],x,0]"),
        std::string{"diff[x^2, x, 0]"},
        "limit substitutes free numeric-derivative evaluation points without touching the binder");
    tests.expectEqual(eval(session, "limit[collect[x^2+x,x],x,0]"),
        std::string{"0"},
        "limit materializes collect before substituting its control variable");
    tests.expectEqual(eval(session, "limit[groebnerBasis[{x^2+y,x*y-1},{x,y}],x,0]"),
        std::string{"{y, -1, y^2}"},
        "limit materializes Groebner basis before substituting polynomial-ring variables");
    tests.expectEqual(eval(session, "limit[polynomialReduce[x^2+y,{x+y},{x,y}],x,0]"),
        std::string{"{{-y}, y^2+y}"},
        "limit materializes polynomialReduce before substituting polynomial-ring variables");
    tests.expectEqual(eval(session, "limit[expand[(x+1)^2],x,0]"),
        std::string{"1"},
        "limit materializes expand before direct point substitution");
    tests.expectEqual(eval(session, "limit[factor[x^2-1],x,1]"),
        std::string{"0"},
        "limit materializes factor before direct point substitution");
    tests.expectEqual(eval(session, "limit[normal[series[exp[x],{x,0,2}]],x,0]"),
        std::string{"1"},
        "limit connects held Series through Normal before taking the finite-point limit");
    tests.expectEqual(eval(session, "limit[toNormal[series[exp[x],{x,0,2}]],x,0]"),
        std::string{"1"},
        "limit connects held Series through toNormal before taking the finite-point limit");
    tests.expectEqual(eval(session, "limit[{{x-y},y^2+y},x,0]"),
        std::string{"{{-y}, y^2+y}"},
        "limit evaluates ragged brace values componentwise");

    tests.expectEqual(eval(session, "integrate[D[x^2,x],x]"), std::string{"x^2"},
        "integrate materializes a held derivative before constructing the primitive");
    tests.expectEqual(eval(session, "integrate[normal[series[exp[x],{x,0,2}]],x]"),
        std::string{"x+x^2/2+x^3/6"},
        "integrate materializes Normal[Series] before integration");
    tests.expectEqual(eval(session, "normal[series[D[exp[x],x],{x,0,5}]]"),
        std::string{"1+x+x^2/2+x^3/6+x^4/24+x^5/120"},
        "series materializes a held derivative before coefficient extraction");
    tests.expectEqual(eval(session,
        "normal[series[normal[series[exp[x],{x,0,5}]],{x,0,3}]]"),
        std::string{"1+x+x^2/2+x^3/6"},
        "nested Normal[Series] pipelines compose without leaving held frontends");
    tests.expectEqual(eval(session, "solve[D[x^2,x]==2*x,x,Real]"), std::string{"All"},
        "solve materializes held derivatives before relation normalization");
    tests.expectEqual(eval(session,
        "solve[normal[series[exp[x],{x,0,2}]]==1+x+x^2/2,x,Real]"),
        std::string{"All"},
        "solve materializes Normal[Series] before proving an identity");
    tests.expectEqual(eval(session, "integrate[1+D[x^2,x],x]"),
        std::string{"x^2+x"},
        "integrate materializes a nested held derivative inside ordinary arithmetic");
    tests.expectEqual(eval(session, "integrate[sin[D[x^2,x]],x]"),
        std::string{"-cos[2x]/2"},
        "integrate materializes a held derivative nested inside an elementary function");
    tests.expectEqual(eval(session,
        "integrate[1+normal[series[exp[x],{x,0,2}]],x]"),
        std::string{"2x+x^2/2+x^3/6"},
        "integrate materializes nested Normal[Series] pipelines");
    tests.expectEqual(eval(session,
        "normal[series[1+D[exp[x],x],{x,0,3}]]"),
        std::string{"2+x+x^2/2+x^3/6"},
        "series materializes a nested held derivative inside ordinary arithmetic");
    tests.expectEqual(eval(session,
        "normal[series[1+normal[series[exp[x],{x,0,2}]],{x,0,2}]]"),
        std::string{"2+x+x^2/2"},
        "series materializes nested Normal[Series] inside a larger expression");
    tests.expectEqual(eval(session,
        "D[1+normal[series[exp[x],{x,0,2}]],x]"),
        std::string{"x+1"},
        "D materializes nested Normal[Series] inside ordinary arithmetic");
    tests.expectEqual(eval(session,
        "D[sin[normal[series[x,{x,0,2}]]],x]"),
        std::string{"cos[x]"},
        "D materializes a Series pipeline nested inside an elementary function");
    tests.expectEqual(eval(session, "grad[D[x^2,x],{x}]"),
        std::string{"{2}"},
        "vector calculus materializes a held derivative before differentiating the field");
    tests.expectEqual(eval(session,
        "jacobian[{D[x^2,x],normal[series[exp[y],{y,0,2}]]},{x,y}]"),
        std::string{"{{2, 0}, {0, y+1}}"},
        "vector calculus materializes mixed held derivative and Series pipelines");
    tests.expectEqual(eval(session,
        "laplacian[normal[series[exp[x],{x,0,3}]],{x}]"),
        std::string{"x+1"},
        "laplacian materializes Normal[Series] before repeated differentiation");
    tests.expectEqual(eval(session, "D[expand[(x+1)^2],x]"),
        std::string{"2x+2"},
        "D materializes an explicit expand frontend without evaluating the control variable");
    tests.expectEqual(eval(session, "integrate[factor[x^2-1],x]"),
        std::string{"-x+x^3/3"},
        "integrate materializes an explicit factor frontend before integration");
    tests.expectEqual(eval(session,
        "normal[series[expand[(x+1)^3],{x,0,2}]]"),
        std::string{"3x^2+3x+1"},
        "series materializes an explicit expand frontend before coefficient extraction");
    tests.expectEqual(eval(session,
        "solve[expand[(x+1)^2]==x^2+2*x+1,x,Real]"),
        std::string{"All"},
        "solve materializes explicit algebra transforms before relation normalization");

    for (const auto& [query, expected] : {
            std::pair{"limit[sign[x],x,0]", "Indeterminate"},
            std::pair{"limit[sign[x]^2,x,0]", "1"},
            std::pair{"limit[floor[x],x,1,-1]", "0"},
            std::pair{"limit[ceil[x],x,1,1]", "2"},
            std::pair{"limit[frac[x],x,1,-1]", "1"},
            std::pair{"limit[floor[1-x^2],x,0]", "0"},
            std::pair{"limit[abs[x]/x,x,0]", "Indeterminate"},
            std::pair{"limit[sqrt[x^2]/x,x,0]", "Indeterminate"},
            std::pair{"limit[x/sqrt[x^2],x,0,-1]", "-1"},
            std::pair{"limit[sqrt[(x-1)^2]/(x-1),x,1]", "Indeterminate"},
            std::pair{"limit[asin[2+I*x],x,0]", "Indeterminate"},
            std::pair{"limit[asin[2+I*x],x,0,1]", "Pi/2+I acosh[2]"},
            std::pair{"limit[asin[2+I*x],x,0,-1]", "Pi/2-I acosh[2]"},
            std::pair{"limit[acos[-2+I*x],x,0]", "Indeterminate"},
            std::pair{"limit[acos[2-I*x^2],x,0]", "I acosh[2]"},
            std::pair{"limit[atan[2I+x],x,0]", "Indeterminate"},
            std::pair{"limit[asinh[-2I+x],x,0]", "Indeterminate"},
            std::pair{"limit[acosh[-2+I*x],x,0]", "Indeterminate"},
            std::pair{"limit[acosh[1/2+I*x],x,0,-1]", "-I Pi/3"},
            std::pair{"limit[atanh[2+I*x],x,0]", "Indeterminate"},
            std::pair{"limit[asin[x],x,2]", "asin[2]"},
            std::pair{"limit[asin[1+I*x],x,0]", "Pi/2"},
            std::pair{"limit[log[-1+I*x],x,0,-1]==-I*Pi", "True"},
            std::pair{"limit[log[-1+I*x],x,0,1]==I*Pi", "True"},
            std::pair{"limit[log[-1+I*x],x,0]", "Indeterminate"},
            std::pair{"limit[sqrt[-1+I*x],x,0,-1]", "-I"},
            std::pair{"limit[sqrt[-1-I*x^2],x,0]", "-I"}})
        tests.expectEqual(eval(session, query), std::string{expected}, query);
    tests.expectEqual(eval(session, "limit[atan[x],x,Infinity]"), std::string{"Pi/2"},
        "inverse-trigonometric infinity limit respects Radian semantics");
    tests.expectEqual(eval(session, "limit[exp[-x],x,Infinity]"), std::string{"0"},
        "affine exponential asymptotics are known");
    tests.expectEqual(eval(session, "limit[(1+x)^(1/x),x,0]"), std::string{"E"},
        "finite-point base-one powers use a branch-safe logarithmic normalization");
    tests.expectEqual(eval(session, "limit[x^(1/x),x,0,1]"), std::string{"0"},
        "positive reciprocal self-power approaches the undefined origin without attaining it");
    tests.expectEqual(eval(session, "limit[(1+2x)^(3/x),x,0]"), std::string{"exp[6]"},
        "finite-point base-one powers preserve exact affine scale factors");
    tests.expectEqual(eval(session, "limit[cos[x]^(1/x^2),x,0]"), std::string{"exp[-1/2]"},
        "finite-point base-one powers close after a second-order logarithmic limit");
    tests.expectEqual(eval(session, "limit[x*(sqrt[x^2+1]-x),x,Infinity]"),
        std::string{"1/2"},
        "nested quadratic-radical cancellation is rationalized before multiplication");
    tests.expectEqual(eval(session, "limit[sqrt[x^2]-x,x,Infinity]"),
        std::string{"0"},
        "an exact-square principal radical uses its eventual positive-infinity sign");
    tests.expectEqual(eval(session, "limit[(sqrt[x^2+x]-x)/(1/x),x,Infinity]"),
        std::string{"Infinity"},
        "a vanishing radical difference divided by a vanishing reciprocal keeps its growth rate");
    tests.expectEqual(eval(session, "limit[sqrt[x^2+1],x,-Infinity]"),
        std::string{"Infinity"},
        "principal quadratic radicals remain positive at negative infinity");
    tests.expectEqual(eval(session, "limit[x/sqrt[x^2+1],x,-Infinity]"),
        std::string{"-1"},
        "quadratic-radical ratios retain the sign of the approach direction");
    tests.expectEqual(eval(session, "limit[exp[x]/x^10,x,Infinity]"),
        std::string{"Infinity"},
        "l'Hopital proves that exponential growth dominates a polynomial");
    tests.expectEqual(eval(session, "limit[x^10/exp[x],x,Infinity]"),
        std::string{"0"},
        "l'Hopital proves that a polynomial divided by an exponential vanishes");
    tests.expectEqual(eval(session, "limit[x^10*exp[-x],x,Infinity]"),
        std::string{"0"},
        "exponential decay dominates polynomial growth in product form");
    tests.expectEqual(eval(session, "limit[x^9*exp[x],x,-Infinity]"),
        std::string{"0"},
        "product-form exponential decay is classified at negative infinity");
    tests.expectEqual(eval(session, "limit[x^3*exp[x]*exp[-x],x,Infinity]"),
        std::string{"Infinity"},
        "opposite polynomial exponential factors cancel before infinity classification");
    tests.expectEqual(eval(session, "limit[x/log[x],x,Infinity]"),
        std::string{"Infinity"},
        "l'Hopital classifies an infinity-over-infinity logarithmic ratio");
    tests.expectEqual(eval(session, "limit[exp[-x^2],x,-Infinity]"),
        std::string{"0"},
        "polynomial exponent signs are classified exactly at negative infinity");
    tests.expectEqual(eval(session, "limit[(2x+sin[x])/(3x+cos[x]),x,Infinity]"),
        std::string{"2/3"},
        "bounded trigonometric terms do not obscure an affine leading ratio");
    tests.expectEqual(eval(session, "limit[(x+sin[x])/(x+cos[x]),x,Infinity]"),
        std::string{"1"},
        "matching affine growth dominates independent bounded oscillations");
    tests.expectEqual(eval(session, "limit[1/(1+exp[-x]),x,-Infinity]"),
        std::string{"0"},
        "logistic decay at negative infinity is classified without speculative point evaluation");
    tests.expectEqual(eval(session, "limit[x*log[sin[x]],x,0,1]"),
        std::string{"0"},
        "a vanishing positive factor dominates a local logarithmic singularity");
    tests.expectEqual(eval(session, "limit[-sin[x],x,Infinity]"),
        std::string{"Indeterminate"},
        "negation preserves a proved non-existent oscillatory limit sentinel");
    tests.expectEqual(eval(session, "limit[(1+1/x)^x,x,Infinity]"), std::string{"E"},
        "branch-safe one-to-infinity power limit closes through logarithmic normalization");
    tests.expectEqual(eval(session, "limit[(1+2/x)^x,x,Infinity]"), std::string{"exp[2]"},
        "one-to-infinity power limit preserves the exact exponential constant");
    tests.expectEqual(eval(session, "limit[(1+1/x)^(3x+2),x,Infinity]"), std::string{"exp[3]"},
        "affine exponent one-to-infinity limit uses the logarithmic exponent limit");
    tests.expectEqual(eval(session, "limit[(1+1/x)^(x^2),x,Infinity]"), std::string{"Infinity"},
        "divergent logarithmic exponent of a one-to-infinity form yields positive infinity");
    tests.expectEqual(eval(session, "limit[(1-1/x)^(x^2),x,Infinity]"), std::string{"0"},
        "negative divergent logarithmic exponent of a one-to-infinity form yields zero");
    tests.expectEqual(eval(session, "limit[sqrt[x^2+x]-x,x,Infinity]"), std::string{"1/2"},
        "quadratic radical cancellation is rationalized at positive infinity");
    tests.expectEqual(eval(session, "limit[x-sqrt[x^2-x],x,Infinity]"), std::string{"1/2"},
        "reversed quadratic radical cancellation is rationalized at positive infinity");
    tests.expectEqual(eval(session, "limit[sqrt[x^2+3x+2]-x,x,Infinity]"), std::string{"3/2"},
        "quadratic radical rationalization retains the linear correction coefficient");
    tests.expectEqual(eval(session, "limit[(sqrt[x^2+x]-x)*x,x,Infinity]"), std::string{"Infinity"},
        "finite positive radical-cancellation limit times positive infinity keeps its exact sign");
    tests.expectEqual(eval(session, "limit[-(sqrt[x^2+x]-x)*x,x,Infinity]"), std::string{"-Infinity"},
        "finite negative factor times positive infinity keeps its exact sign");
    tests.expectEqual(eval(session, "limit[sqrt[x^2-3x+2]+x,x,-Infinity]"), std::string{"3/2"},
        "negative-infinity radical cancellation reflects to the positive-infinity kernel");
    tests.expectEqual(eval(session, "limit[sin[1/x],x,0]"), std::string{"Indeterminate"},
        "two-sided essential oscillation is reported as a proved non-existent limit");
    tests.expectEqual(eval(session, "limit[sin[1/x],x,0,1]"), std::string{"Indeterminate"},
        "right-sided essential oscillation is reported as Indeterminate");
    tests.expectEqual(eval(session, "limit[sin[1/x],x,0,-1]"), std::string{"Indeterminate"},
        "left-sided essential oscillation is reported as Indeterminate");
    tests.expectEqual(eval(session, "limit[cos[x],x,Infinity]"), std::string{"Indeterminate"},
        "periodic cosine has no single real limit at positive infinity");
    tests.expectEqual(eval(session, "limit[tan[x],x,Infinity]"), std::string{"Indeterminate"},
        "periodic tangent has no single real limit at positive infinity");
    tests.expectEqual(eval(session, "limit[x sin[1/x],x,0]"), std::string{"0"},
        "squeeze theorem closes a vanishing factor times bounded sine");
    tests.expectEqual(eval(session, "limit[x*Ei[x],x,0,1]"), std::string{"0"},
        "local Series proves a vanishing factor times logarithmic Ei at zero");
    tests.expectEqual(eval(session, "limit[sqrt[x]*log[x],x,0,1]"), std::string{"0"},
        "local Series proves a positive Puiseux power dominates log at zero");
    tests.expectEqual(eval(session, "limit[Ei[x]-log[x],x,0,1]"), std::string{"-digamma[1]"},
        "local Series resolves finite cancellation between Ei and log singularities");
    tests.expectEqual(eval(session, "limit[Ci[x]-log[x],x,0,1]"), std::string{"-digamma[1]"},
        "local Series resolves finite cancellation between Ci and log singularities");
    tests.expectEqual(eval(session, "limit[log[2*x]-log[x],x,0,1]"), std::string{"log[2]"},
        "local Series resolves logarithmic cancellation with a positive scale factor");
    tests.expectEqual(eval(session, "limit[log[x]^2,x,0,1]"),
        std::string{"limit[log[x]^2, x, 0, 1]"},
        "Series fallback remains conservative when a constant-order logarithmic divergence remains");
    tests.expectEqual(eval(session, "limit[Ei[x],x,0,-1]"), std::string{"-Infinity"},
        "Ei approaches negative infinity from the real left at zero");
    tests.expectEqual(eval(session, "limit[Ei[x],x,0,1]"), std::string{"-Infinity"},
        "Ei approaches negative infinity from the real right at zero");
    tests.expectEqual(eval(session, "limit[Ei[x],x,0]"), std::string{"-Infinity"},
        "Ei has the same two-sided real directed limit at zero");
    tests.expectEqual(eval(session, "limit[Ei[x],x,Infinity]"), std::string{"Infinity"},
        "Ei grows exponentially on the positive real axis");
    tests.expectEqual(eval(session, "limit[Ei[x],x,-Infinity]"), std::string{"0"},
        "Ei tends to zero along the negative real axis");
    tests.expectEqual(eval(session, "limit[Ci[x],x,0,-1]"), std::string{"-Infinity"},
        "principal Ci has negative-real directed infinity at zero from the left");
    tests.expectEqual(eval(session, "limit[Ci[x],x,0,1]"), std::string{"-Infinity"},
        "Ci approaches negative infinity at zero from the positive real side");
    tests.expectEqual(eval(session, "limit[Ci[x],x,0]"), std::string{"-Infinity"},
        "Ci has the same two-sided real directed infinity at zero");
    tests.expectEqual(eval(session, "limit[Ci[x],x,Infinity]"), std::string{"0"},
        "Ci tends to zero along the positive real axis");
    tests.expectEqual(eval(session, "limit[Si[x],x,Infinity]"), std::string{"Pi/2"},
        "Si positive-infinity limit uses the exact DLMF constant");
    tests.expectEqual(eval(session, "limit[fresnelc[x],x,Infinity]"), std::string{"1/2"},
        "Fresnel C positive-infinity limit is exact");
    tests.expectEqual(eval(session, "limit[fresnels[x],x,Infinity]"), std::string{"1/2"},
        "Fresnel S positive-infinity limit is exact");
    tests.expectEqual(eval(session, "limit[Ci[x],x,-Infinity]"), std::string{"I Pi"},
        "principal Ci retains its branch-cut offset I Pi at negative infinity");
    tests.expectEqual(eval(session, "limit[li[x],x,0]"), std::string{"0"},
        "principal li tends to zero at its origin branch point");
    tests.expectEqual(eval(session, "limit[li[x],x,1,-1]"), std::string{"-Infinity"},
        "li approaches negative infinity from the left at its logarithmic singularity");
    tests.expectEqual(eval(session, "limit[li[x],x,1,1]"), std::string{"-Infinity"},
        "li approaches negative infinity from the right at its logarithmic singularity");
    tests.expectEqual(eval(session, "limit[li[x],x,1]"), std::string{"-Infinity"},
        "li has the same two-sided real limit at one");
    tests.expectEqual(eval(session, "limit[li[x],{x,1,1}]"), std::string{"-Infinity"},
        "limit accepts the compact {variable, point, direction} form");
    tests.expectEqual(eval(session, "limit[li[x],x,Infinity]"), std::string{"Infinity"},
        "li grows without bound on the positive real axis");
    tests.expectEqual(eval(session, "limit[li[x],x,-Infinity]"),
        std::string{"ComplexInfinity"},
        "principal li has unbounded complex magnitude along the negative real axis");

    tests.expectEqual(eval(session, "limit[1/x,x,0]"), std::string{"limit[1/x, x, 0]"},
        "non-existent two-sided pole is not collapsed to a principal value");
    tests.expect(findDiagnostic(session, "limit::unevaluated") != nullptr,
        "unresolved two-sided limit emits a warning");

    // Cancel integer poles using recurrence before separating divergent terms.
    struct GammaLimitCase final {
        std::string_view source;
        std::string_view expected;
    };
    const GammaLimitCase gammaLimits[]{
        {"limit[gamma[x],x,0,1]", "Infinity"},
        {"limit[gamma[x],x,0,-1]", "-Infinity"},
        {"limit[gamma[x],x,-1,1]", "-Infinity"},
        {"limit[gamma[x],x,-2,-1]", "-Infinity"},
        {"limit[x*gamma[x],x,0]", "1"},
        {"limit[(x+1)*gamma[x],x,-1]", "-1"},
        {"limit[(x+2)*gamma[x],x,-2]", "1/2"},
        {"limit[(x+3)*gamma[x],x,-3]", "-1/6"},
        {"limit[1/gamma[x],x,-2]", "0"},
        {"limit[gamma[x]/gamma[2x],x,0]", "2"},
        {"limit[gamma[x]/gamma[-x],x,0]", "-1"},
        {"limit[gamma[x]*gamma[-x]*x^2,x,0]", "-1"},
        {"limit[gamma[-1+x^2],x,0]", "-Infinity"},
        {"limit[gamma[-1-x^2],x,0]", "Infinity"},
        {"limit[x^2*gamma[-1+x^2],x,0]", "-1"},
        {"limit[x^2*gamma[-1-x^2],x,0]", "1"},
        {"limit[x*gamma[I*x],x,0]", "-I"},
        {"limit[x^8*gamma[x^8],x,0]", "1"},
        {"limit[x*gamma[sin[x]],x,0]", "1"},
        {"limit[x*gamma[exp[x]-1],x,0]", "1"},
        {"limit[gamma[sqrt[x]],x,0,1]", "Infinity"},
        {"limit[sqrt[x]*gamma[sqrt[x]],x,0]", "1"},
        {"limit[gamma[x]-1/x,x,0]", "digamma[1]"},
        {"limit[(x*gamma[x]-1)/x,x,0]", "digamma[1]"},
        {"limit[(x*gamma[x]-1-x*digamma[1])/x^2,x,0]", "(Pi^2/6+digamma[1]^2)/2"},
        {"limit[gamma[x]-2/x,x,0,1]", "-Infinity"},
        {"limit[digamma[x],x,0,1]", "-Infinity"},
        {"limit[digamma[x],x,0,-1]", "Infinity"},
        {"limit[digamma[x]+1/x,x,0]", "digamma[1]"},
        {"limit[digamma[x]+1/(x+1),x,-1]", "1+digamma[1]"},
        {"limit[digamma[x]+1/(x+2),x,-2]", "3/2+digamma[1]"},
        {"limit[(digamma[x]+1/x-digamma[1])/x,x,0]", "Pi^2/6"},
        {"limit[trigamma[x],x,0]", "Infinity"},
        {"limit[trigamma[x]-1/x^2,x,0]", "Pi^2/6"},
        {"limit[trigamma[x]-1/(x+2)^2,x,-2]", "5/4+Pi^2/6"},
        {"limit[(trigamma[x]-1/x^2-Pi^2/6)/x,x,0]", "-2zeta[3]"},
        {"limit[trigamma[x]-2/x^2,x,0]", "-Infinity"},
        {"limit[gamma[x],x,3]", "2"},
        {"limit[gamma[x],x,1/2]", "sqrt[Pi]"},
        {"limit[gamma[x+1/3],x,0]", "gamma[1/3]"},
        {"limit[lgamma[x],x,-1/2]", "log[2sqrt[Pi]]"},
        {"limit[{x*gamma[x],digamma[x]+1/x,trigamma[x]-1/x^2},x,0]", "{1, digamma[1], Pi^2/6}"},
        {"limit[{{x*gamma[x]},digamma[x]+1/x},x,0]", "{{1}, digamma[1]}"},
        {"table[limit[x*gamma[k*x],x,0],{k,1,3}]", "{1, 1/2, 1/3}"},
        {"limit[table[x*gamma[k*x],{k,1,3}],x,0]", "{1, 1/2, 1/3}"},
        {"dimensions[limit[reshape[{}, {0,3}],x,0]]", "{0, 3}"},
        {"N[limit[gamma[x]-1/x,x,0,-1],30]", "-0.577215664901532860606512090082"},
        {"N[limit[trigamma[x]-1/x^2,x,0],30]", "1.64493406684822643647241516665"},
        {"N[limit[{x*gamma[x],digamma[x]+1/x,trigamma[x]-1/x^2},x,0],20]", "{1, -0.57721566490153286061, 1.6449340668482264365}"},
    };
    for (const auto& test : gammaLimits) {
        tests.expectEqual(eval(session, test.source), std::string{test.expected},
            "Gamma-family limit: " + std::string{test.source});
        tests.expect(session.diagnostics().empty(),
            "proved Gamma-family limits do not emit an unevaluated warning");
    }

    for (const std::string_view source : {
            "limit[gamma[x],x,0]", "limit[digamma[x],x,-1]",
            "limit[gamma[sqrt[x]],x,0]", "limit[gamma[I*x],x,0,1]",
            "limit[gamma[0],x,0]", "limit[x*gamma[0],x,0]",
            "limit[x+gamma[0],x,0]", "limit[gamma[0]+gamma[x],x,0,1]",
            "limit[gamma[a+x],x,0]", "limit[x+gamma[a],x,0]",
            "limit[lgamma[x],x,0,1]", "limit[lgamma[0]+x,x,0]",
            "limit[gamma[sin[1/x]],x,0]", "limit[gamma[x-256],x,0]",
            "limit[x*gamma[x-1000000000],x,0]"}) {
        tests.expect(eval(session, source).find("limit[") == 0,
            "unproved or undefined Gamma-family limit stays held: " + std::string{source});
        tests.expect(findDiagnostic(session, "limit::unevaluated") != nullptr,
            "held Gamma-family limits report their unresolved proof");
    }
    tests.expectEqual(eval(session, "limit[{gamma[0],x*gamma[x]},x,0]"),
        std::string{"{limit[gamma[0], x, 0], 1}"},
        "an undefined constant component does not prevent a regular array limit");
    tests.expect(findDiagnostic(session, "limit::unevaluated") != nullptr,
        "partially held Gamma array limits retain their warning");

    kernel::KernelSession gammaBudgetSession;
    const auto ordinaryLimits = gammaBudgetSession.evaluationLimits();
    auto gammaLimitsBudget = ordinaryLimits;
    gammaLimitsBudget.maxEvaluationSteps = 64;
    gammaBudgetSession.setEvaluationLimits(gammaLimitsBudget);
    bool gammaBudgetExceeded = false;
    try {
        static_cast<void>(gammaBudgetSession.evaluate("limit[(x+100)*gamma[x],x,-100]"));
    }
    catch (const error::CalcError& exception) {
        gammaBudgetExceeded = exception.type() == error::CalcErrorType::ResourceLimit;
    }
    tests.expect(gammaBudgetExceeded,
        "Gamma-pole regularization propagates the caller work budget rather than guessing a value");
    gammaBudgetSession.setEvaluationLimits(ordinaryLimits);
    tests.expectEqual(eval(gammaBudgetSession, "limit[x*gamma[x],x,0]"), std::string{"1"},
        "Gamma-limit budget exhaustion leaves the session reusable");
    tests.expectEqual(eval(session, "limit[integrate[trigamma[t],{t,1,x}],x,1]"),
        std::string{"0"},
        "regular Gamma-family endpoint limits still compose with definite integration");
    tests.expect(eval(session, "integrate[trigamma[x],{x,0,1}]").find("integrate[") == 0,
        "a divergent trigamma endpoint does not become a finite definite integral");
    tests.expect(findDiagnostic(session, "integrate::conditionsRequired") != nullptr,
        "unsafe Gamma-family definite integration retains its interval warning");
    tests.expectEqual(eval(session,
        "limit[(exp[x]-(1+x+x^2/2+x^3/6+x^4/24+x^5/120+x^6/720))/x^7,x,0]"),
        std::string{"1/5040"},
        "a truncated exponential numerator is not misread as zero before division");
    tests.expectEqual(eval(session, "limit[(sin[x]-(x-x^3/6+x^5/120))/x^7,x,0]"),
        std::string{"-1/5040"},
        "high-order trigonometric cancellation falls back to a sufficient proof");
    tests.expectEqual(eval(session,
        "limit[((exp[x]-(1+x+x^2/2+x^3/6+x^4/24+x^5/120+x^6/720))/x^3)/x^4,x,0]"),
        std::string{"1/5040"},
        "nested quotient losses are included in the local series order guard");
    const std::string highGammaCancellation = eval(session,
        "limit[(trigamma[x]-1/x^2-(Pi^2/6-2zeta[3]*x+Pi^4*x^2/30-4zeta[5]*x^3+5zeta[6]*x^4-6zeta[7]*x^5+7zeta[8]*x^6))/x^7,x,0]");
    tests.expect(highGammaCancellation.find("limit[") == 0,
        "insufficient Gamma-family cancellation order does not fabricate the finite limit zero");
    tests.expect(findDiagnostic(session, "limit::unevaluated") != nullptr,
        "unproved high-order Gamma cancellation emits its warning");
    tests.expect(eval(session,
        "limit[(exp[x]-(1+x+x^2/2+x^3/6+x^4/24+x^5/120+x^6/720))*x^(-7),x,0]").find("limit[") == 0,
        "negative powers also retain an unproved high-order cancellation rather than returning zero");
}

void runCalculusCompositionTests(TestRunner& tests) {
    kernel::KernelSession session;
    // Check held-argument local binding and finite-sequence frontend composition in the same session.
    kernel::KernelSession heldSequenceSession;
    tests.expectEqual(eval(heldSequenceSession, "table[D[x^i,x],{i,1,3}]"),
        std::string{"{1, 2x, 3x^2}"},
        "table passes iterator values into held derivatives");
    tests.expectEqual(eval(heldSequenceSession, "table[integrate[x^i,x],{i,1,3}]"),
        std::string{"{x^2/2, x^3/3, x^4/4}"},
        "table passes iterator values into held integrands");
    tests.expectEqual(eval(heldSequenceSession, "table[limit[sin[i x]/x,x,0],{i,1,3}]"),
        std::string{"{1, 2, 3}"},
        "table passes iterator values into held limit expressions");
    tests.expectEqual(eval(heldSequenceSession, "table[solve[x==i,x],{i,1,3}]"),
        std::string{"{{x == 1}, {x == 2}, {x == 3}}"},
        "table passes iterator values into held solver relations");
    tests.expectEqual(eval(heldSequenceSession, "table[normal[series[exp[i x],{x,0,2}]],{i,1,2}]"),
        std::string{"{1+x+x^2/2, 2x^2+2x+1}"},
        "table produces distinct held series coefficients");
    tests.expectEqual(eval(heldSequenceSession, "table[D[x^2,{x,i}],{i,1,2}]"),
        std::string{"{2x, 2}"},
        "D evaluates derivative orders in the caller scope");
    tests.expectEqual(eval(heldSequenceSession, "table[cases[D[i x,x] if i>0;log[0]],{i,1,3}]"),
        std::string{"{1, 2, 3}"},
        "held calculus respects cases branch selection inside table");
    tests.expectEqual(eval(heldSequenceSession, "D[table[x^i,{i,1,3}],x]"),
        std::string{"{1, 2x, 3x^2}"},
        "D materializes finite table before differentiating its array");
    tests.expectEqual(eval(heldSequenceSession, "D[map[sin,{x,2x}],x]"),
        std::string{"{cos[x], 2cos[2x]}"},
        "D materializes explicit leaf mapping");
    tests.expectEqual(eval(heldSequenceSession, "D[sum[i x,{i,1,3}],x]"),
        std::string{"6"},
        "D materializes finite sums before differentiation");
    tests.expectEqual(eval(heldSequenceSession, "D[prod[x+i,{i,1,2}],x]"),
        std::string{"2x+3"},
        "D materializes finite products before differentiation");
    tests.expectEqual(eval(heldSequenceSession, "solve[table[x==i,{i,1,2}],x]"),
        std::string{"{}"},
        "solve treats a generated equation array as simultaneous constraints");
    tests.expectEqual(eval(heldSequenceSession, "solve[table[x^i==1,{i,1,2}],x]"),
        std::string{"{x == 1}"},
        "solve connects generated compatible equations");
    tests.expectEqual(eval(heldSequenceSession, "limit[table[sin[i x]/x,{i,1,3}],x,0]"),
        std::string{"{1, 2, 3}"},
        "limit materializes table and preserves scalar directional semantics");
    tests.expectEqual(eval(heldSequenceSession, "D[cases[log[0] if False;x^2],x]"),
        std::string{"2x"},
        "held materialization never evaluates a false cases branch");
    tests.expectEqual(eval(heldSequenceSession, "D[if[False,log[0],x^2],x]"),
        std::string{"2x"},
        "held materialization never evaluates an unselected If branch");
    tests.expectEqual(eval(heldSequenceSession, "D[table[i x,{i,1,3}],i]"),
        std::string{"{0, 0, 0}"},
        "inner table iterator shadows an outer derivative variable");
    tests.expectEqual(eval(heldSequenceSession, "D[table[x^2,{x,1,3}],x]"),
        std::string{"{0, 0, 0}"},
        "inner table can shadow the same outer derivative variable");
    tests.expectEqual(eval(heldSequenceSession, "D[integrate[sum[i x,{i,1,3}],x],x]"),
        std::string{"6x"},
        "fundamental-theorem path still materializes inner finite sums");
    tests.expectEqual(eval(heldSequenceSession, "normal[series[sum[i x,{i,1,3}],{x,0,2}]]"),
        std::string{"6x"},
        "series materializes held finite sums");
    tests.expectEqual(eval(heldSequenceSession, "integrate[sum[i x,{i,1,3}],x]"),
        std::string{"3x^2"},
        "integration materializes held finite sums");
    tests.expectEqual(eval(heldSequenceSession, "D[at[table[x^i,{i,1,3}],1],x]"),
        std::string{"2x"}, "held sequence materialization composes with array indexing");
    tests.expectEqual(eval(heldSequenceSession, "table[limit[D[i x^2,x],x,1],{i,1,3}]"),
        std::string{"{2, 4, 6}"},
        "deferred limit calculus resolves local coefficients without eager differentiation");
    kernel::KernelSession heldBudgetSession;
    auto heldLimits = heldBudgetSession.evaluationLimits();
    heldLimits.maxDenseArrayElements = 10;
    heldBudgetSession.setEvaluationLimits(heldLimits);
    tests.expectThrows<error::CalcError>([&] {
        static_cast<void>(heldBudgetSession.evaluate("D[table[x^i,{i,1,20}],x]"));
    }, "held finite sequences share the caller dense-array budget");
    tests.expectEqual(eval(heldBudgetSession, "D[x^2,x]"), std::string{"2x"},
        "failed held materialization restores scopes and protections for the next request");

    static_cast<void>(eval(heldSequenceSession, "f[t]:=D[x^t,x]"));
    tests.expectEqual(eval(heldSequenceSession, "table[f[i],{i,1,3}]"),
        std::string{"{1, 2x, 3x^2}"},
        "held calculus resolves delayed function parameters without losing the outer frame");
    static_cast<void>(eval(heldSequenceSession, "g[t]:=t^2"));
    tests.expectEqual(eval(heldSequenceSession, "D[g[x],x]"), std::string{"2x"},
        "D materializes delayed functions while protecting its coordinate variable");
    static_cast<void>(eval(heldSequenceSession, "h[x]:=x^2"));
    tests.expectEqual(eval(heldSequenceSession, "D[h[2x],x]"), std::string{"8x"},
        "symbolic call-site arguments are snapshots and cannot capture the formal parameter");
    static_cast<void>(eval(heldSequenceSession, "a:=2"));
    static_cast<void>(eval(heldSequenceSession, "i:=99"));
    static_cast<void>(eval(heldSequenceSession, "x:=7"));
    tests.expectEqual(eval(heldSequenceSession, "table[D[a x^i,x],{i,1,3}]"),
        std::string{"{2, 4x, 6x^2}"},
        "held coefficients resolve session values while the D variable stays symbolic");
    tests.expectEqual(eval(heldSequenceSession, "i"), std::string{"99"},
        "held frontend re-entry restores the outer iterator definition");
    tests.expectEqual(eval(heldSequenceSession, "x"), std::string{"7"},
        "held frontend re-entry never changes the protected session variable");
    tests.expectEqual(eval(heldSequenceSession, "D[table[i x,{i,1,3}],x]"),
        std::string{"{1, 2, 3}"},
        "generated table ignores the session iterator definition inside the local body");

    // Connect finite sums and matrix results to D while checking index binding and singular points.
    kernel::KernelSession matrixDerivativeSession;
    const std::pair<std::string_view, std::string_view> compositionCases[] = {
        {"D[sum[x^k,{k,0,5}],x]", "5x^4+4x^3+3x^2+2x+1"},
        {"D[sum[x^k,{k,0,5}],{x,2}]", "20x^3+12x^2+6x+2"},
        {"D[sum[x^k,{k,{0,2,4}}],x]", "4x^3+2x"},
        {"D[sum[x^k,{k,4,0,-2}],x]", "4x^3+2x"},
        {"D[sum[x^k,{{k,0,2},{j,1,2}}],x]", "4x+2"},
        {"D[sum[x^2,{x,1,3}],x]", "0"},
        {"D[sum[log[0],{k,3,1}],x]", "0"},
        {"D[sum[k*x,{k,1,1000000}],x]", "500000500000"},
        {"sum[{{x^k,0},{0,x}},{k,0,2}]", "{{x^2+x+x^0, 0}, {0, 3x}}"},
        {"D[sum[{{x^k,0},{0,x}},{k,0,2}],x]", "{{2x+1, 0}, {0, 3}}"},
        {"D[sum[{{x^k,0},{0,x}},{k,{0,1,2}}],x]", "{{2x+1, 0}, {0, 3}}"},
        {"dimensions[D[sum[reshape[{}, {0,2}],{k,{1,2}}],x]]", "{0, 2}"},
        {"D[det[{{x,1},{2,x^2}}],x]", "3x^2"},
        {"D[det[{{x,1},{2,x^2}}],{x,2}]", "6x"},
        {"D[det[{{x,1,0},{0,x^2,1},{1,0,x^3}}],x]", "6x^5"},
        {"D[trace[{{x,0},{0,x^2}}],x]", "2x+1"},
        {"D[dot[{{x,1},{0,1}},{{x,0},{0,x}}],x]", "{{2x, 1}, {0, 1}}"},
        {"D[madd[{{x,0},{0,x}},{{x^2,1},{0,x^2}}],x]", "{{2x+1, 0}, {0, 2x+1}}"},
        {"D[transpose[{{x,x^2},{1,x}}],x]", "{{1, 0}, {2x, 1}}"},
        {"D[outer[{x,x^2},{x,1}],x]", "{{2x, 1}, {3x^2, 2x}}"},
        {"D[diag[{{x,1},{0,x^2}}],x]", "{1, 2x}"},
        {"D[trace[dot[table[x^(i+j),{{i,1,2},{j,1,2}}],identity[2]]],x]", "4x^3+2x"},
        {"D[inverse[{{1,x},{0,1}}],x]", "{{0, -1}, {0, 0}}"},
        {"D[trace[inverse[{{x,1},{0,1}}]],x]", "cases[-1/x^2 if x != 0]"},
        {"D[inverse[{{x,1},{0,1}}],x]", "cases[{{-1/x^2, 1/x^2}, {0/x^2, 0/x^2}} if x != 0]"},
        {"D[inverse[{{x,1},{0,1}}],{x,2}]", "cases[{{2/x^3, -2/x^3}, {0/x^4, 0/x^4}} if x != 0]"},
        {"D[det[identity[0]],x]", "0"},
        {"dimensions[D[inverse[identity[0]],x]]", "{0, 0}"}
    };
    for (const auto& [input, expected] : compositionCases) {
        tests.expectEqual(eval(matrixDerivativeSession, input), std::string{expected},
            std::string{"D composition: "} + std::string{input});
        tests.expect(matrixDerivativeSession.diagnostics().empty(),
            std::string{"D composition succeeds without warnings: "} + std::string{input});
    }
    tests.expectEqual(eval(heldSequenceSession, "D[sum[a*x^k,{k,0,3}],x]"),
        std::string{"6x^2+4x+2"}, "finite sums keep assigned D coordinates symbolic");
    tests.expectEqual(eval(heldSequenceSession, "D[det[{{x,a},{0,x}}],x]"),
        std::string{"2x"}, "matrix materialization keeps assigned D coordinates symbolic");
    static_cast<void>(eval(matrixDerivativeSession, "r:=D[inverse[{{x,1},{0,1}}],x]"));
    static_cast<void>(eval(matrixDerivativeSession, "x:=2"));
    tests.expectEqual(eval(matrixDerivativeSession, "r"),
        std::string{"{{-1/4, 1/4}, {0, 0}}"}, "inverse derivative evaluates at a regular point");
    static_cast<void>(eval(matrixDerivativeSession, "x:=0"));
    tests.expectEqual(eval(matrixDerivativeSession, "r"),
        std::string{"Indeterminate"}, "inverse derivative does not extend through a singular matrix");
    static_cast<void>(eval(matrixDerivativeSession, "Clear[]"));
    static_cast<void>(eval(matrixDerivativeSession,
        "s:=D[cases[trace[inverse[{{x,1},{0,1}}]] if y>0;x^2],x]"));
    static_cast<void>(eval(matrixDerivativeSession, "x:=0"));
    static_cast<void>(eval(matrixDerivativeSession, "y:=-1"));
    tests.expectEqual(eval(matrixDerivativeSession, "s"), std::string{"0"},
        "inverse domain restrictions never leak into an unrelated cases branch");
    static_cast<void>(eval(matrixDerivativeSession, "y:=1"));
    tests.expectEqual(eval(matrixDerivativeSession, "s"), std::string{"Indeterminate"},
        "the inverse branch retains its own singular point");
    tests.expectThrows<error::CalcError>([&] {
        static_cast<void>(heldBudgetSession.evaluate("D[sum[x^k,{k,0,20}],x]"));
    }, "finite sum materialization shares the caller dense-array budget");
    tests.expectEqual(eval(heldBudgetSession, "D[x^2,x]"), std::string{"2x"},
        "finite sum budget failures restore the derivative materialization state");
    tests.expectThrows<error::CalcError>([&] {
        static_cast<void>(heldBudgetSession.evaluate("D[sum[if[k==1,{x},{x,x^2}],{k,1,2}],x]"));
    }, "finite sum rejects inconsistent term shapes before differentiating");
    tests.expectThrows<error::CalcError>([&] {
        static_cast<void>(heldBudgetSession.evaluate("D[inverse[{{0,1},{0,1}}],x]"));
    }, "inverse derivative rejects a proven singular matrix");
    tests.expectEqual(eval(heldBudgetSession, "D[sum[x^k,{k,0,2}],x]"), std::string{"2x+1"},
        "inverse failures restore derivative domain and finite sum state");

    // Array calculus preserves solved leaves and handles unsupported leaves and assumptions independently.
    kernel::KernelSession arrayCalculusSession;
    tests.expectEqual(eval(arrayCalculusSession, "integrate[{x,x^2},x]"),
        std::string{"{x^2/2, x^3/3}"}, "integrate distributes over array scalar leaves");
    tests.expectEqual(eval(arrayCalculusSession, "integrate[{{x,x^2},{x^3,1}},x]"),
        std::string{"{{x^2/2, x^3/3}, {x^4/4, x}}"}, "integrate preserves dense matrix shape");
    tests.expectEqual(eval(arrayCalculusSession, "integrate[{{x},{x^2,x^3}},x]"),
        std::string{"{{x^2/2}, {x^3/3, x^4/4}}"}, "integrate preserves ragged brace structure");
    tests.expectEqual(eval(arrayCalculusSession, "integrate[{x,x^2},{x,0,1}]"),
        std::string{"{1/2, 1/3}"}, "definite integration retains the same endpoints per leaf");
    tests.expectEqual(eval(arrayCalculusSession, "integrate[{},x]"),
        std::string{"{}"}, "empty array integration returns an empty array");
    tests.expectEqual(eval(arrayCalculusSession, "normal[series[{sin[x],cos[x]},{x,0,3}]]"),
        std::string{"{x-x^3/6, 1-x^2/2}"}, "series expands each leaf into independent SeriesData");
    tests.expectEqual(eval(arrayCalculusSession, "dimensions[series[{{sin[x],cos[x]},{exp[x],x}},{x,0,3}]]"),
        std::string{"{2, 2}"}, "array SeriesData preserves dense dimensions");
    tests.expectEqual(eval(arrayCalculusSession, "normal[series[{{sin[x]},{cos[x],exp[x]}},{x,0,2}]]"),
        std::string{"{{x}, {1-x^2/2, 1+x+x^2/2}}"}, "array series retains ragged shape through toNormal");
    tests.expectEqual(eval(arrayCalculusSession, "series[{}, {x,0,3}]"),
        std::string{"{}"}, "empty array series preserves the empty container");
    tests.expectEqual(eval(arrayCalculusSession, "seriesCoefficient[{sin[x],cos[x]},{x,0,2}]"),
        std::string{"{0, -1/2}"}, "seriesCoefficient extracts array leaf coefficients independently");
    tests.expectEqual(eval(arrayCalculusSession, "integrate[table[x^i,{i,{1,2,3}}],x]"),
        std::string{"{x^2/2, x^3/3, x^4/4}"}, "array integration composes with arbitrary-value table");
    tests.expectEqual(eval(arrayCalculusSession, "normal[series[table[exp[i x],{i,{1,2}}],{x,0,2}]]"),
        std::string{"{1+x+x^2/2, 2x^2+2x+1}"}, "array series composes with arbitrary-value table");
    tests.expectEqual(eval(arrayCalculusSession, "dimensions[integrate[reshape[{}, {0,3}],x]]"),
        std::string{"{0, 3}"}, "empty array integration preserves dimensions that brace literals cannot express");
    tests.expectEqual(eval(arrayCalculusSession, "dimensions[series[reshape[{}, {0,3}],{x,0,2}]]"),
        std::string{"{0, 3}"}, "empty array series preserves hidden dimensions");
    tests.expectEqual(eval(arrayCalculusSession, "integrate[{x,gamma[x]},x]"),
        eval(arrayCalculusSession, "{integrate[x,x],integrate[gamma[x],x]}"),
        "partial array integration does not discard solved components");
    tests.expectEqual(eval(arrayCalculusSession, "series[{sin[x],sin[1/x]},{x,0,3},a>0]"),
        eval(arrayCalculusSession, "{series[sin[x],{x,0,3},a>0],series[sin[1/x],{x,0,3},a>0]}"),
        "unsupported array series leaves preserve their original assumptions");
    tests.expectEqual(eval(arrayCalculusSession, "integrate[{exp[-a x],x},{x,0,Infinity},a>0]"),
        eval(arrayCalculusSession, "{integrate[exp[-a x],{x,0,Infinity},a>0],integrate[x,{x,0,Infinity},a>0]}"),
        "array definite integration retains per-component convergence conditions");
    tests.expectEqual(eval(arrayCalculusSession, "D[integrate[{x,x^2},x],x]"),
        std::string{"{x, x^2}"}, "array primitives compose with the fundamental theorem");


    tests.expectEqual(eval(arrayCalculusSession, "integrate[{x,gamma[x]},x,a>0]"),
        std::string{"{x^2/2, integrate[gamma[x], x, a > 0]}"},
        "unsupported array integral leaves preserve the explicit assumptions");
    tests.expect(findDiagnostic(arrayCalculusSession, "integrate::unsupported") != nullptr,
        "unsupported array integral components keep the scalar warning");
    tests.expectEqual(eval(arrayCalculusSession, "integrate[{x+gamma[x],x},x,a>0]"),
        std::string{"{x^2/2+integrate[gamma[x], x, a > 0], x^2/2}"},
        "partially solved integral leaves retain assumptions on each residual subintegral");
    tests.expect(findDiagnostic(arrayCalculusSession, "integrate::partial") != nullptr,
        "partial array integral leaves preserve the scalar warning");
    static_cast<void>(eval(arrayCalculusSession, "series[{sin[x],sin[1/x]},{x,0,3},a>0]"));
    tests.expect(findDiagnostic(arrayCalculusSession, "series::unsupported") != nullptr,
        "unsupported array series components keep the scalar warning");
    tests.expectEqual(eval(arrayCalculusSession, "toNormal[series[{sin[x],cos[x]},{x,0,3}]]"),
        std::string{"{x-x^3/6, 1-x^2/2}"}, "recursive normalizer accepts array series output");
    tests.expectEqual(eval(arrayCalculusSession, "integrate[{abs[x],x},x,x>=0]"),
        std::string{"{x^2/2, x^2/2}"}, "array integration applies branch assumptions per leaf");
    bool emptyCoefficientOrderRejected = false;
    try {
        static_cast<void>(arrayCalculusSession.evaluate("seriesCoefficient[{}, {x,0,1025}]"));
    }
    catch (const error::CalcError& failure) {
        emptyCoefficientOrderRejected = failure.type() == error::CalcErrorType::ResourceLimit;
    }
    tests.expect(emptyCoefficientOrderRejected,
        "empty array coefficient requests retain scalar order validation");

    tests.expectEqual(eval(arrayCalculusSession,
        "normal[series[integrate[table[x^i,{i,{1,2}}],x],{x,0,3}]]"),
        std::string{"{x^2/2, x^3/3}"}, "array series materializes an inner integral of the same variable");
    tests.expectEqual(eval(arrayCalculusSession,
        "seriesCoefficient[integrate[{x,x^2},x],{x,0,3}]"),
        std::string{"{0, 1/3}"}, "array coefficient extraction materializes inner array integration");
    tests.expectEqual(eval(arrayCalculusSession, "integrate[integrate[{x,x^2},x],x]"),
        std::string{"{x^3/6, x^4/12}"}, "nested array integration materializes both primitives");
    tests.expectEqual(eval(arrayCalculusSession,
        "normal[integrate[series[table[x^i,{i,{1,2}}],{x,0,3}],x]]"),
        std::string{"{x^2/2, x^3/3}"}, "array SeriesData flows through integration and normal");
    tests.expectEqual(eval(arrayCalculusSession, "D[integrate[{x,gamma[x]},x],x]"),
        std::string{"{x, gamma[x]}"}, "array fundamental theorem retains a direct unevaluated primitive rule");
    tests.expect(arrayCalculusSession.diagnostics().empty(),
        "the direct array fundamental theorem does not require unsupported antiderivatives");
    tests.expectEqual(eval(arrayCalculusSession, "limit[table[x,{x,{x,2x}}],x,1]"),
        std::string{"{1, 2}"}, "limit substitutes finite value expressions outside the inner iterator binder");

    kernel::KernelSession heldTransformSession;
    static_cast<void>(eval(heldTransformSession, "x:=5"));
    tests.expectEqual(eval(heldTransformSession, "D[expand[(x+1)^2],x]"),
        std::string{"2x+2"},
        "held algebra-transform materialization does not resolve a session definition of the D variable");
    tests.expectEqual(eval(heldTransformSession, "integrate[expand[(x+1)^2],x]"),
        std::string{"x+x^2+x^3/3"},
        "held algebra-transform materialization does not resolve a session definition of the integration variable");

    tests.expectEqual(eval(session, "D[limit[x*y,x,0],y]"), std::string{"0"},
        "D materializes an inner limit before differentiating");
    tests.expectEqual(eval(session, "D[integrate[x*y,x],y]"), std::string{"x^2/2"},
        "D materializes an inner symbolic integral before differentiating");
    tests.expectEqual(eval(session, "integrate[limit[x*y,x,0],y]"), std::string{"0"},
        "integrate materializes an inner limit before constructing the outer primitive");
    tests.expectEqual(eval(session,
        "normal[series[limit[exp[x*y],x,0],{y,0,3}]]"), std::string{"1"},
        "series materializes an inner limit before coefficient extraction");
    tests.expectEqual(eval(session, "solve[limit[x*y,x,0]==0,y,Real]"), std::string{"All"},
        "solve materializes an inner limit before relation normalization");
    tests.expectEqual(eval(session, "grad[limit[x*y,x,y],{y}]"), std::string{"{2y}"},
        "vector calculus materializes an inner limit before differentiation");

    kernel::KernelSession nestedBinderSession;
    static_cast<void>(eval(nestedBinderSession, "x:=7"));
    static_cast<void>(eval(nestedBinderSession, "y:=5"));
    tests.expectEqual(eval(nestedBinderSession, "D[limit[x*y,x,y],y]"),
        std::string{"2y"},
        "inner limit materialization protects the outer D variable from session bindings");
    tests.expectEqual(eval(nestedBinderSession, "D[integrate[x*y,{x,0,y}],y]"),
        std::string{"3y^2/2"},
        "inner definite integration protects the outer D variable in endpoint expressions");
    tests.expectEqual(eval(session, "limit[integrate[x*y,x],y,0]"), std::string{"0"},
        "limit closes a residual symbolic integral after point substitution");
    tests.expectEqual(eval(session, "limit[1+integrate[x*y,x],y,0]"), std::string{"1"},
        "limit closes residual symbolic integrals inside ordinary arithmetic");
    tests.expectEqual(eval(session, "limit[limit[x*y,x,y],y,0]"), std::string{"0"},
        "limit closes an inner limit whose binder differs from the outer variable");
}

void runCalculusPiecewiseDerivativesTests(TestRunner& tests) {
    // Compare cases point values with local coefficients on both sides to distinguish joins, holes, and cusps.
    kernel::KernelSession boundarySession;
    const std::pair<std::string_view, std::string_view> boundaryCases[] = {
        {"D[cases[x^2 if x!=0;0],x]", "2x"},
        {"D[cases[x^2 if x!=1;1],x]", "2x"},
        {"D[cases[1 if x==1;x^2],x]", "2x"},
        {"D[cases[0 if x==0;x^2],{x,2}]", "2"},
        {"D[cases[x^2 if x^2!=0;0],x]", "2x"},
        {"D[cases[x^2 if x^2-1!=0;1],x]", "2x"},
        {"D[cases[I*x^2 if x!=0;0],x]", "2I x"},
        {"D[cases[a*x^2 if x!=0;0],x]", "2a x"},
        {"D[cases[(x^2-1)/(x-1) if x!=1;2],x]", "1"},
        {"D[cases[x^3/x^2 if x!=0;0],x]", "1"},
        {"D[cases[x^4/x^2 if x!=0;0],x]", "2x"},
        {"D[cases[x^2 if x>=0;0],x]", "cases[2x if x >= 0; 0]"},
        {"D[cases[x^2 if x>0;0],x]", "cases[2x if x > 0; 0]"},
        {"D[cases[x^3 if x>0;0],{x,2}]", "cases[6x if x > 0; 0]"},
        {"D[cases[x^2 if And[x>=-1,x<=1];2x-1 if x>1;-2x-1],x]",
            "cases[2x if And[x >= -1, x <= 1]; 2 if x > 1; -2]"},
        {"D[cases[{x^2,x} if x!=0;{0,0}],x]", "{2x, 1}"},
        {"D[cases[{{x^2,0},{x,x^3}} if x!=0;{{0,0},{0,0}}],x]", "{{2x, 0}, {1, 3x^2}}"},
        {"D[cases[{{x},{x^2,x^3}} if x!=0;{{0},{0,0}}],x]", "{{1}, {2x, 3x^2}}"},
        {"dimensions[D[cases[reshape[{}, {0,2}] if x!=0;reshape[{}, {0,2}]],x]]", "{0, 2}"},
        {"D[cases[x^2 if x!=0],x]", "cases[2x if x != 0]"},
        {"limit[D[cases[x^2 if x>0;0],x],x,0]", "0"},
        {"limit[D[cases[x^2 if x>0;0],{x,2}],x,0]", "Indeterminate"},
        {"limit[D[cases[x^2 if x>0;0],{x,2}],x,0,-1]", "0"},
        {"limit[D[cases[x^2 if x>0;0],{x,2}],x,0,1]", "2"},
        {"limit[D[cases[(x^2-1)/(x-1) if x!=1;2],x],x,1]", "1"},
        {"limit[D[cases[x^2 if x^2-1!=0;1],x],x,1]", "2"},
        {"limit[cases[1 if x==0;x^2],x,0]", "0"},
        {"limit[cases[x^2 if x>0;0],x,1]", "1"},
        {"N[table[limit[D[cases[x^2 if x>0;0],x],x,k],{k,{-1,0,1}}],20]", "{0, 0, 2}"}
    };
    for (const auto& [input, expected] : boundaryCases) {
        tests.expectEqual(eval(boundarySession, input), std::string{expected},
            std::string{"Boundary derivative/limit composition: "} + std::string{input});
        tests.expect(boundarySession.diagnostics().empty(),
            std::string{"Proved boundaries leave no warning: "} + std::string{input});
    }
    const std::string_view unresolvedBoundaries[] = {
        "D[cases[x^2 if x!=0;1],x]",
        "D[cases[1/x if x!=0;0],x]",
        "D[cases[x if x>0;-x if x<0;0],x]",
        "D[cases[x^2 if x>0;0],{x,2}]",
        "D[cases[x^3 if x>0;0],{x,3}]",
        "D[cases[x^2 if x>=0],x]",
        "D[cases[x^2 if x^2-2!=0;0],x]",
        "D[cases[x^2 if x^2+1!=0;0],x]",
        "D[cases[x^2/(y*x^2) if x!=0;0],x]",
        "D[cases[{x,x^2} if x>0;{0,0}],x]",
        "D[cases[{x^2} if x!=0;{0,0}],x]"
    };
    for (const std::string_view input : unresolvedBoundaries) {
        tests.expect(eval(boundarySession, input).find("D[") != std::string::npos,
            std::string{"Undefined, discontinuous, or unproved boundaries remain held: "} + std::string{input});
        tests.expect(findDiagnostic(boundarySession, "D::unevaluated") != nullptr,
            std::string{"A warning explains why the boundary remains held: "} + std::string{input});
    }
    tests.expectEqual(eval(boundarySession, "limit[cases[a if x<0;b],x,0]"),
        std::string{"limit[cases[a if x < 0; b], x, 0]"},
        "An unresolved symbolic difference does not prove that a limit fails to exist");
    tests.expectEqual(eval(boundarySession, "limit[cases[{0} if x<0;a],x,0]"),
        std::string{"limit[cases[{0} if x < 0; a], x, 0]"},
        "An unresolved symbolic shape does not prove that a limit fails to exist");
    tests.expectEqual(eval(boundarySession, "limit[cases[{{0}} if x<0;{0}],x,0]"),
        std::string{"Indeterminate"}, "A proved shape mismatch means the limit does not exist");
    static_cast<void>(eval(boundarySession, "r:=D[cases[x^2 if x>0;0],{x,2}]"));
    static_cast<void>(eval(boundarySession, "x:=0"));
    const std::string heldAtBoundary = eval(boundarySession, "r");
    tests.expect(heldAtBoundary.find("D[") != std::string::npos,
        "A saved derivative does not assign zero at a cusp");
    tests.expectEqual(eval(boundarySession, "r"), heldAtBoundary,
        "Repeated boundary evaluation does not accumulate held wrappers");
    static_cast<void>(eval(boundarySession, "x:=-1"));
    tests.expectEqual(eval(boundarySession, "r"), std::string{"0"},
        "A held boundary does not block differentiation inside the default branch");
    static_cast<void>(eval(boundarySession, "x:=1"));
    tests.expectEqual(eval(boundarySession, "r"), std::string{"2"},
        "A held boundary does not block differentiation inside the opposite branch");
    static_cast<void>(eval(boundarySession, "Clear[]"));
    static_cast<void>(eval(boundarySession, "r:=D[cases[(x^2-1)/(x-1) if x!=0;2],x]"));
    static_cast<void>(eval(boundarySession, "x:=1"));
    tests.expectEqual(eval(boundarySession, "r"), std::string{"Indeterminate"},
        "Rationalization preserves denominator holes outside the conditional boundary");
    static_cast<void>(eval(boundarySession, "Clear[]"));
    static_cast<void>(eval(boundarySession, "x:=7"));
    tests.expectEqual(eval(boundarySession,
        "table[D[cases[(x-k)^2 if x!=k;0],x],{k,{0,1,2}}]"),
        std::string{"{2x, 2x-2, 2x-4}"},
        "Bind iterator boundary values while protecting a derivative variable with an existing assignment");
    tests.expectEqual(eval(boundarySession, "x"), std::string{"7"},
        "Boundary proofs preserve the caller's variable definitions");
    kernel::KernelSession boundaryBudgetSession;
    auto boundaryLimits = boundaryBudgetSession.evaluationLimits();
    boundaryLimits.maxDenseArrayElements = 8;
    boundaryBudgetSession.setEvaluationLimits(boundaryLimits);
    try {
        static_cast<void>(boundaryBudgetSession.evaluate("D[cases[{x,x^2} if x!=0;{0,0}],x]"));
        tests.expect(false, "Boundary array proofs respect the caller's array budget");
    }
    catch (const error::CalcError& failure) {
        tests.expect(failure.type() == error::CalcErrorType::ResourceLimit,
            "Boundary array proofs respect the caller's array budget");
    }
    tests.expectEqual(eval(boundaryBudgetSession, "D[x^2,x]"), std::string{"2x"},
        "Boundary proof budget exhaustion restores protected variables and evaluation state");
}

void runCalculusRealDerivativesTests(TestRunner& tests) {
    // Pass real assumptions to conjugation, inner products, and norms while preserving local binding and array axes.
    kernel::KernelSession realCalculusSession;
    const std::pair<std::string_view, std::string_view> realCalculusCases[] = {
        {"D[inner[{x,x^2},{x^2,1}],x,element[x,Real]]", "3x^2+2x"},
        {"D[inner[{x,x^2},{x^2,1}],{x,2},element[x,Real]]", "6x+2"},
        {"D[conj[x],x,element[x,Real]]", "1"},
        {"D[conj[I*x^2],x,element[x,Real]]", "-2I x"},
        {"D[conj[z*x^2],x,element[x,Real]]", "2x conj[z]"},
        {"D[conj[exp[I*x]],x,element[x,Real]]", "-I exp[-I x]"},
        {"D[conj[sin[I*x]],x,element[x,Real]]", "-I cos[I x]"},
        {"D[abs[x],x,x>0]", "1"},
        {"D[abs[x],x,x<0]", "-1"},
        {"D[abs[x^2],x,element[x,Real]]", "2x"},
        {"D[norm[{x,1}],x,element[x,Real]]", "x/sqrt[x^2+1]"},
        {"D[norm[{I*x,1}],x,element[x,Real]]", "x/sqrt[x^2+1]"},
        {"D[norm[{x^2}],x,element[x,Real]]", "2x"},
        {"D[distance[{x,1},{0,0}],x,element[x,Real]]", "x/sqrt[x^2+1]"},
        {"D[inner[{I*x,x^2},{x^2,1}],x,element[x,Real]]", "-3I x^2+2x"},
        {"D[inner[{z*x,x^2},{x^2,1}],x,element[x,Real]]", "2x+3x^2conj[z]"},
        {"D[inner[{x,x^2},{x^2,1}],x,And[element[x,Real],x!=0]]", "3x^2+2x"},
        {"D[{conj[x],norm[{x,1}],abs[x^2]},x,element[x,Real]]", "{1, x/sqrt[x^2+1], 2x}"},
        {"D[{{conj[x]},{abs[x^2],norm[{I*x,1}]}},x,element[x,Real]]", "{{1}, {2x, x/sqrt[x^2+1]}}"},
        {"dimensions[D[reshape[{}, {0,2}],x,element[x,Real]]]", "{0, 2}"},
        {"D[inner[{},{}],x,element[x,Real]]", "0"},
        {"D[norm[{}],x,element[x,Real]]", "0"},
        {"D[x^2*y,x,y,{element[x,Real],element[y,Real]}]", "2x"},
        {"D[x^2*y,x,y]", "2x"},
        {"D[D[conj[x],x,element[x,Real]],x,element[x,Real]]", "0"},
        {"D[sum[conj[k]*x,{k,{I,2I}}],x,element[k,Real]]", "-3I"},
        {"D[sum[conj[x]*y,{x,{I,2I}}],y,element[x,Real]]", "-3I"},
        {"D[sum[conj[x]*y,{x,{I,2I}}],x,element[x,Real]]", "0"},
        {"D[table[inner[{x,x^2},{k*x^2,1}],{k,{1,2}}],x,element[x,Real]]", "{3x^2+2x, 6x^2+2x}"},
        {"limit[D[abs[x],x,element[x,Real]],x,0,1]", "1"},
        {"limit[D[abs[x],x,element[x,Real]],x,0,-1]", "-1"},
        {"limit[D[abs[x],x,element[x,Real]],x,0]", "Indeterminate"},
        {"limit[D[abs[x^3],{x,2},element[x,Real]],x,0]", "0"},
        {"limit[D[norm[{x,1}],x,element[x,Real]],x,0]", "0"},
        {"N[table[limit[D[norm[{x,1}],x,element[x,Real]],x,k],{k,{-1,0,1}}],20]", "{-0.70710678118654752440, 0, 0.70710678118654752440}"},
        {"D[abs[x^3],x,element[x,Real]]", "cases[3x^2 if x^3 > 0; -3x^2 if x^3 < 0; 0]"},
        {"D[abs[x^3],{x,2},element[x,Real]]", "cases[0 if x == 0; 6x if x^3 > 0; -6x if x^3 < 0]"},
        {"D[abs[(x-1)^3],{x,2},element[x,Real]]", "cases[0 if x == 1; 6(x-1) if (x-1)^3 > 0; -6(x-1) if (x-1)^3 < 0]"}
    };
    for (const auto& [input, expected] : realCalculusCases) {
        tests.expectEqual(eval(realCalculusSession, input), std::string{expected},
            std::string{"Real assumptions propagate through differentiation and composed operations: "} + std::string{input});
        tests.expect(realCalculusSession.diagnostics().empty(),
            std::string{"Proved real derivatives leave no warning: "} + std::string{input});
    }
    const std::string_view heldRealDerivatives[] = {
        "D[conj[x],x]",
        "D[conj[x],x,element[x,Complex]]",
        "D[conj[x],x,x==0]",
        "D[abs[x],x,element[x,Real]]",
        "D[abs[x],x,x>=0]",
        "D[abs[x],x,x==0]",
        "D[abs[x^2-1],x,element[x,Real]]",
        "D[abs[x^3],{x,3},element[x,Real]]",
        "D[conj[log[-1+I*x]],x,element[x,Real]]",
        "D[abs[log[-1+I*x]],x,element[x,Real]]",
        "D[norm[{x,x^2}],x,element[x,Real]]",
        "D[norm[{x^2,x^3}],x,element[x,Real]]"
    };
    for (const std::string_view input : heldRealDerivatives) {
        tests.expect(eval(realCalculusSession, input).find("D[") != std::string::npos,
            std::string{"Cusps, complex variables, and unproved branches are not assumed real: "} + std::string{input});
        tests.expect(findDiagnostic(realCalculusSession, "D::unevaluated") != nullptr,
            std::string{"Derivatives unresolved by real assumptions retain a warning: "} + std::string{input});
    }
    static_cast<void>(eval(realCalculusSession, "r:=D[abs[x],x,element[x,Real]]"));
    static_cast<void>(eval(realCalculusSession, "x:=0"));
    const std::string realCusp = eval(realCalculusSession, "r");
    tests.expect(realCusp.find("D[abs[x], x, element[x, Real]]") != std::string::npos,
        "Saved absolute-value derivatives preserve the zero cusp and real assumptions");
    tests.expectEqual(eval(realCalculusSession, "r"), realCusp,
        "Reevaluating a cusp does not accumulate assumptions or held wrappers");
    static_cast<void>(eval(realCalculusSession, "x:=2"));
    tests.expectEqual(eval(realCalculusSession, "r"), std::string{"1"},
        "A saved real derivative evaluates inside the positive branch");
    static_cast<void>(eval(realCalculusSession, "x:=-2"));
    tests.expectEqual(eval(realCalculusSession, "r"), std::string{"-1"},
        "A saved real derivative evaluates inside the negative branch");
    static_cast<void>(eval(realCalculusSession, "Clear[]"));
    static_cast<void>(eval(realCalculusSession, "r:=D[norm[{x,x^2}],x,element[x,Real]]"));
    static_cast<void>(eval(realCalculusSession, "x:=0"));
    const std::string normCusp = eval(realCalculusSession, "r");
    tests.expect(normCusp.find("D[") != std::string::npos,
        "A norm cusp with a zero denominator does not acquire a finite value");
    tests.expectEqual(eval(realCalculusSession, "r"), normCusp,
        "Reevaluating a norm cusp does not accumulate held wrappers");
    static_cast<void>(eval(realCalculusSession, "x:=1"));
    tests.expectEqual(eval(realCalculusSession, "r"), std::string{"3sqrt[2]/2"},
        "A norm derivative evaluates exactly at a nonzero point");
    static_cast<void>(eval(realCalculusSession, "Clear[]"));
    static_cast<void>(eval(realCalculusSession, "r:=D[abs[x^3],x,element[x,Real]]"));
    static_cast<void>(eval(realCalculusSession, "x:=0"));
    tests.expectEqual(eval(realCalculusSession, "r"), std::string{"0"},
        "Absolute-value derivatives are proved zero when the inner polynomial has zero slope at every zero");
    static_cast<void>(eval(realCalculusSession, "Clear[]"));
    static_cast<void>(eval(realCalculusSession, "r:=D[abs[x],x,x>=0]"));
    static_cast<void>(eval(realCalculusSession, "x:=0"));
    tests.expect(eval(realCalculusSession, "r").find("D[") != std::string::npos,
        "A closed-boundary assumption is not mistaken for positivity in a neighborhood of zero");
    static_cast<void>(eval(realCalculusSession, "Clear[]"));
    static_cast<void>(eval(realCalculusSession, "x:=5"));
    tests.expectEqual(eval(realCalculusSession,
        "D[inner[{x,x^2},{x^2,1}],x,element[x,Real]]"), std::string{"3x^2+2x"},
        "Assumption parsing protects derivative variables with existing assignments");
    tests.expectEqual(eval(realCalculusSession, "x"), std::string{"5"},
        "Differentiation with assumptions preserves session variable values");
    tests.expectEqual(eval(realCalculusSession, "D[conj[x],x]"), std::string{"D[conj[x], x]"},
        "Explicit real assumptions do not leak into the next request");
    static_cast<void>(eval(realCalculusSession, "Clear[]"));
    tests.expect(eval(realCalculusSession,
        "D[sum[conj[k]*x,{k,1,n}],x,element[k,Real]]").find("conj[k]") != std::string::npos,
        "Outer real assumptions do not leak to a same-named variable in a held iterator");
    tests.expect(eval(realCalculusSession,
        "D[sum[D[conj[k],k]*x,{k,1,n}],x,element[k,Real]]").find("D[conj[k], k]") != std::string::npos,
        "Outer assumptions are not added to D inside a held iterator");
    for (const std::string_view input : {"D[x^2,x,False]", "D[x^2,x,{x>0,x<0}]"}) {
        try {
            static_cast<void>(realCalculusSession.evaluate(input));
            tests.expect(false, "Contradictory derivative assumptions are rejected");
        }
        catch (const error::CalcError& failure) {
            tests.expect(failure.type() == error::CalcErrorType::Domain,
                "Contradictory derivative assumptions are rejected");
        }
    }
    tests.expectEqual(eval(realCalculusSession, "D[conj[x],x,element[x,Real]]"), std::string{"1"},
        "Assumption errors restore the session and protected derivative state");
    kernel::KernelSession realBudgetSession;
    auto realLimits = realBudgetSession.evaluationLimits();
    realLimits.maxDenseArrayElements = 8;
    realBudgetSession.setEvaluationLimits(realLimits);
    try {
        static_cast<void>(realBudgetSession.evaluate(
            "D[table[inner[{x,x^2},{k*x^2,1}],{k,{1,2,3}}],x,element[x,Real]]"));
        tests.expect(false, "Composed derivatives with assumptions respect the caller's array budget");
    }
    catch (const error::CalcError& failure) {
        tests.expect(failure.type() == error::CalcErrorType::ResourceLimit,
            "Composed derivatives with assumptions respect the caller's array budget");
    }
    tests.expectEqual(eval(realBudgetSession, "D[x^2,x]"), std::string{"2x"},
        "Budget exhaustion during assumed differentiation restores evaluation state");
}

void runIntegrationImproperTests(TestRunner& tests) {
    kernel::KernelSession session;
    tests.expectEqual(eval(session, "integrate[exp[-x],{x,0,Infinity}]"), std::string{"1"},
        "convergent semi-infinite exponential integral uses endpoint limits");
    tests.expectEqual(eval(session, "integrate[1/x^2,{x,1,Infinity}]"), std::string{"1"},
        "convergent rational improper integral is exact");
    tests.expectEqual(eval(session, "integrate[1/(1+x^2),{x,-Infinity,Infinity}]"), std::string{"Pi"},
        "two-sided improper rational integral uses atan infinity limits");
    tests.expectEqual(eval(session, "integrate[1/sqrt[x],{x,0,1}]"), std::string{"2"},
        "integrable endpoint square-root singularity is accepted");
    tests.expectEqual(eval(session, "integrate[log[x],{x,0,1}]"), std::string{"-1"},
        "logarithmic endpoint singularity is handled by a one-sided limit");
    tests.expectEqual(eval(session, "integrate[exp[-x^2],{x,0,Infinity}]"),
        std::string{"sqrt[Pi]/2"},
        "Gaussian semi-infinite integral closes through the canonical erf endpoint limit");
    tests.expectEqual(eval(session, "integrate[exp[-x^2],{x,-Infinity,Infinity}]"),
        std::string{"sqrt[Pi]"},
        "two-sided Gaussian integral closes exactly through erf infinity limits");
    tests.expectEqual(eval(session, "integrate[sin[x]/x,{x,0,Infinity}]"),
        std::string{"Pi/2"},
        "Dirichlet integral closes through the exact Si infinity limit");
    tests.expectEqual(eval(session, "integrate[cos[Pi*x^2/2],{x,0,Infinity}]"),
        std::string{"1/2"},
        "Fresnel cosine integral closes through the exact endpoint limit");
    tests.expectEqual(eval(session, "integrate[sin[Pi*x^2/2],{x,0,Infinity}]"),
        std::string{"1/2"},
        "Fresnel sine integral closes through the exact endpoint limit");
    tests.expectEqual(eval(session, "integrate[exp[-a*x],{x,0,Infinity},a>0]"),
        std::string{"1/a"},
        "assumption-aware Gamma kernels prove the positive exponential scale before reducing");
    tests.expectEqual(eval(session, "integrate[exp[-a*x^2],{x,-Infinity,Infinity},a>0]"),
        std::string{"sqrt[Pi]/sqrt[a]"},
        "assumption-aware Gaussian whole-line integral preserves the positive scale condition");
    tests.expectEqual(eval(session, "integrate[x^(s-1)*exp[-x],{x,0,Infinity},s>0]"),
        std::string{"gamma[s]"},
        "DLMF Gamma integral family closes under a proved positive parameter");
    tests.expectEqual(eval(session, "integrate[x^(a-1)*(1-x)^(b-1),{x,0,1},{a>0,b>0}]"),
        std::string{"beta[a, b]"},
        "Euler Beta integral uses both endpoint convergence assumptions");
    tests.expectEqual(eval(session, "integrate[1/(1+x^4),{x,0,Infinity}]"),
        std::string{"Pi/(2sqrt[2])"},
        "Beta reflection after t=x^q evaluates reciprocal quartic improper integrals");
    tests.expectEqual(eval(session, "integrate[x/(1+x^4),{x,0,Infinity}]"),
        std::string{"Pi/4"},
        "generalized Beta reflection handles monomial numerators");
    tests.expectEqual(eval(session, "integrate[log[x]^2,{x,0,1}]"),
        std::string{"2"},
        "log moments on the unit interval use exact parameter differentiation");
    tests.expectEqual(eval(session, "integrate[x^2*log[x],{x,0,1}]"),
        std::string{"-1/9"},
        "weighted log moments preserve exact endpoint convergence");
    tests.expectEqual(eval(session, "integrate[1/sqrt[1-x^4],{x,0,1}]"),
        std::string{"beta[1/4, 1/2]/4"},
        "endpoint algebraic singularities reduce to Euler Beta after t=x^q");
    tests.expectEqual(eval(session, "integrate[x^n,{x,0,a},{a>0,n>-1}]"),
        std::string{"a^(n+1)/(n+1)"},
        "parameterized power definite integration consumes the exact n>-1 convergence condition");
    tests.expectEqual(eval(session, "integrate[1/(x-a),{x,0,1},{a<0}]"),
        std::string{"log[-(1-a)/a]"},
        "symbolic poles proved below a finite interval are integrated without branch ambiguity");
    tests.expectEqual(eval(session, "integrate[1/(x-a),{x,0,1},{a>1}]"),
        std::string{"log[-(1-a)/a]"},
        "symbolic poles proved above a finite interval use the same positive endpoint ratio");

    const std::string internalPole = eval(session, "integrate[1/(x-2),{x,1,Infinity}]");
    tests.expect(internalPole.find("integrate[") == 0,
        "improper integration refuses an internal rational pole");
    tests.expect(findDiagnostic(session, "integrate::conditionsRequired") != nullptr,
        "unsafe improper integral emits an explicit warning");

    tests.expectEqual(eval(session, "integrate[abs[x],x,x>=0]"), std::string{"x^2/2"},
        "integrate accepts assumptions and reuses assumption-aware simplification");
    tests.expectEqual(eval(session, "integrate[abs[x],x,x<=0]"), std::string{"-x^2/2"},
        "integrate assumptions select the opposite absolute-value branch safely");
}

void runSolverFunctionsTests(TestRunner& tests) {
    kernel::KernelSession session;
    tests.expectEqual(eval(session, "solve[exp[x]==2,x,Real]"), std::string{"{x == log[2]}"},
        "Solve consumes global-real inverse knowledge for exp/log");
    tests.expectEqual(eval(session, "solve[E^x==8,x,Real]"), std::string{"{x == log[8]}"},
        "Solve-safe normalization canonicalizes E^x before transcendental classification");
    tests.expectEqual(eval(session, "solve[2^x==8,x,Real]"), std::string{"{x == 3}"},
        "Solve closes positive constant-base exponential equations exactly");
    tests.expectEqual(eval(session, "solve[2^(2x+1)==8,x,Real]"), std::string{"{x == 1}"},
        "Solve combines constant-base exponential inversion with affine polynomial solving");
    tests.expectEqual(eval(session, "solve[log[x]==2,x,Real]"), std::string{"{x == exp[2]}"},
        "Solve reverses real Log through Exp without losing its natural domain");
    tests.expectEqual(eval(session, "solve[log[x]==log[x],x]"), std::string{"All if x != 0"},
        "Solve retains the finite domain condition of an identical logarithm equation");
    tests.expectEqual(eval(session, "solve[zeta[x]==zeta[x],x]"), std::string{"All if x != 1"},
        "Solve retains the finite pole exclusion of an identical zeta equation");
    tests.expectEqual(eval(session, "solve[exp[log[x]]==x,x]"), std::string{"All if x != 0"},
        "Solve proves inverse-composition identities under their complete definedness conditions");
    tests.expectEqual(eval(session, "solve[log[exp[x]]==x,x,Real]"), std::string{"All"},
        "Real Solve uses its ambient domain while normalizing principal log-exp composition");
    tests.expectEqual(eval(session, "solve[sqrt[x^2]==x,x,Real]"),
        std::string{"{x in Real if x >= 0}"},
        "Real Solve normalizes sqrt of a square through abs and preserves the positive branch");
    tests.expectEqual(eval(session, "solve[sqrt[x^2]==-x,x,Real]"),
        std::string{"{x in Real if x <= 0}"},
        "Real Solve preserves the negative branch of sqrt[x^2]==-x");
    tests.expectEqual(eval(session, "solve[abs[x]==x,x,Real]"),
        std::string{"{x in Real if x >= 0}"},
        "absolute-value self equality reduces to its exact nonnegative domain");
    tests.expectEqual(eval(session, "solve[abs[x]==-x,x,Real]"),
        std::string{"{x in Real if x <= 0}"},
        "absolute-value negated self equality reduces to its exact nonpositive domain");
    tests.expectEqual(eval(session, "solve[exp[x]==x,x,Real]"), std::string{"{}"},
        "real Exp has no fixed point because exp[u] is strictly above u");
    tests.expectEqual(eval(session, "solve[exp[x+1]==x+1,x,Real]"), std::string{"{}"},
        "real Exp fixed-point exclusion applies to a proved-real composite argument");
    tests.expectEqual(eval(session, "solve[log[x]==x,x,Real]"), std::string{"{}"},
        "principal real Log has no fixed point");
    tests.expectEqual(eval(session, "solve[x+log[x]==0,x,Real]"),
        std::string{"{x == lambertw[1]}"},
        "Log plus its real argument normalizes to the Lambert W normal form");
    tests.expectEqual(eval(session, "solve[exp[x]+x==0,x,Real]"),
        std::string{"{x == -lambertw[1]}"},
        "Exp plus its real argument normalizes through a negated Lambert W target");
    tests.expectEqual(eval(session, "solve[x+1+log[x+1]==0,x,Real]"),
        std::string{"{x == lambertw[1]-1}"},
        "Lambert self-relation normalization composes with affine target solving");
    tests.expectEqual(eval(session, "solve[exp[x+1]+x+1==0,x,Real]"),
        std::string{"{x == -(1+lambertw[1])}"},
        "negated Lambert self-relation normalization composes with affine targets");
    tests.expectEqual(eval(session, "solve[ln[x]==2,x,Real]"), std::string{"{x == exp[2]}"},
        "Solve-safe normalization makes ln share canonical log semantics");
    tests.expectEqual(eval(session, "solve[log2[x]==3,x,Real]"), std::string{"{x == 8}"},
        "Solve inverts canonicalized base-2 logarithms exactly");
    tests.expectEqual(eval(session, "solve[log10[x]==2,x,Real]"), std::string{"{x == 100}"},
        "Solve inverts canonicalized base-10 logarithms exactly");
    tests.expectEqual(eval(session, "solve[log2[x]==y,x,Real]"),
        std::string{"{x == 2^y if y in Real}"},
        "symbolic base-2 logarithm inversion retains the real target condition");
    tests.expectEqual(eval(session, "solve[log10[x]==y,x,Real]"),
        std::string{"{x == 10^y if y in Real}"},
        "symbolic base-10 logarithm inversion retains the real target condition");
    tests.expectEqual(eval(session, "solve[asin[x]==Pi/2,x,Real]"), std::string{"{x == 1}"},
        "principal asin inversion includes its closed upper endpoint");
    tests.expectEqual(eval(session, "solve[asin[x]==-Pi/2,x,Real]"), std::string{"{x == -1}"},
        "principal asin inversion includes its closed lower endpoint without a tautological condition");
    tests.expectEqual(eval(session, "solve[asin[x]==2,x,Real]"), std::string{"{}"},
        "principal asin inversion rejects targets above its active-angle range");
    tests.expectEqual(eval(session, "solve[acos[x]==Pi,x,Real]"), std::string{"{x == -1}"},
        "principal acos inversion includes its closed upper endpoint");
    tests.expectEqual(eval(session, "solve[atan[x]==Pi/2,x,Real]"), std::string{"{}"},
        "principal atan inversion rejects its open endpoint before evaluating tan");
    tests.expectEqual(eval(session, "solve[atan[x]==Pi/4,x,Real]"), std::string{"{x == 1}"},
        "principal atan inversion accepts an interior exact angle");
    tests.expectEqual(eval(session, "solve[acosh[x]==y,x,Real]"),
        std::string{"{x == cosh[y] if y in Real && y >= 0, x == cosh[y] if y in Complex && re[y] == 0 && im[y] > 0 && im[y] < Pi, x == cosh[y] if y in Complex && im[y] == Pi && re[y] >= 0}"},
        "principal acosh inversion retains the complete real-input principal image");
    tests.expectEqual(eval(session, "solve[2^x==-1,x,Real]"), std::string{"{}"},
        "positive real exponentials reject non-positive real right-hand sides");
    tests.expectEqual(eval(session, "solve[(1/2)^x==4,x,Real]"), std::string{"{x == -2}"},
        "constant-base exponential inversion also handles positive bases below one");
    tests.expectEqual(eval(session, "solve[1^x==1,x,Real]"), std::string{"All"},
        "the constant base-one exponential recognizes the universal equation");
    tests.expectEqual(eval(session, "solve[1^x==2,x,Real]"), std::string{"{}"},
        "the constant base-one exponential rejects a different constant target");
    tests.expectEqual(eval(session, "solve[sinh[3x]==2,x,Real]"), std::string{"{x == asinh[2]/3}"},
        "Solve combines inverse-function knowledge with exact polynomial solving");
    tests.expectEqual(eval(session, "solve[tanh[x]==1/2,x,Real]"), std::string{"{x == atanh[1/2]}"},
        "Tanh inversion checks its open (-1,1) real range");
    tests.expectEqual(eval(session, "solve[tanh[x]==2,x,Real]"), std::string{"{}"},
        "Solve rejects values outside Tanh's real range");
    tests.expectEqual(eval(session, "solve[exp[x]==a,x,Real]"),
        std::string{"{x == log[a] if a in Real && a > 0}"},
        "symbolic inverse solution retains the real range condition");
    tests.expectEqual(eval(session, "solve[x*exp[x]==1,x,Real]"),
        std::string{"{x == lambertw[1]}"},
        "canonical u Exp[u] equations normalize directly to Lambert W");
    tests.expectEqual(eval(session, "solve[x*exp[x]==a,x,Real]"),
        std::string{"{x == lambertw[a] if a in Real && a >= -1/E, x == lambertw[-1, a] if a in Real && a > -1/E && a < 0}"},
        "symbolic Lambert normal form preserves both exact real branch conditions");
    tests.expectEqual(eval(session, "solve[exp[-x]==x,x,Real]"),
        std::string{"{x == lambertw[1]}"},
        "negative exponential fixed points normalize through u Exp[u]==1");
    tests.expectEqual(eval(session, "solve[lambertw[x]==1,x]"),
        std::string{"{x == E}"},
        "principal Lambert W inversion uses w Exp[w] on its proved real range");
    tests.expectEqual(eval(session, "solve[x*exp[x]==1,x]"),
        std::string{"{x == lambertw[k, 1] where k in Integer}"},
        "Complex Solve retains every Lambert W branch of u Exp[u]==a");
    tests.expectEqual(eval(session, "solve[exp[-x]==x,x]"),
        std::string{"{x == lambertw[k, 1] where k in Integer}"},
        "Complex negative exponential fixed points normalize to all Lambert W branches");
    tests.expectEqual(eval(session, "solve[x*exp[x]==0,x]"),
        std::string{"{x == 0}"},
        "Complex Lambert normal form treats zero separately because nonprincipal W branches diverge there");
    tests.expectEqual(eval(session, "solve[x*exp[x]==a,x]"),
        std::string{"{x == 0 if a in Complex && a == 0, x == lambertw[k, a] where k in Integer if a in Complex && a != 0}"},
        "symbolic Complex Lambert normal form separates its zero target from the branch family");
    tests.expectEqual(eval(session, "solve[x*exp[x]==k,x]").find("lambertw[k1, k] where k1 in Integer") != std::string::npos, true,
        "Complex Lambert families choose a fresh branch parameter when k already occurs in the equation");
    tests.expectEqual(eval(session, "solve[lambertw[-1,x]==-2,x]"),
        std::string{"{x == -2*exp[-2]}"},
        "explicit real W_-1 inversion recognizes its exact real image");
    tests.expectEqual(eval(session, "solve[lambertw[-1,x]==-1/2,x]"), std::string{"{}"},
        "explicit W_-1 inversion rejects real targets outside the branch image");
    tests.expectEqual(eval(session, "solve[lambertw[2,x]==1,x]"), std::string{"{}"},
        "nonreal Lambert W branches reject finite real outputs");
    tests.expectEqual(eval(session, "solve[lambertw[x]==-2,x]"), std::string{"{}"},
        "principal Lambert W rejects real targets below -1 in Complex Solve");
    tests.expectEqual(eval(session, "solve[cosh[x]==2,x]"),
        std::string{"{x == 2I Pi k+acosh[2] where k in Integer, x == 2I Pi k-acosh[2] where k in Integer}"},
        "Complex cosh inversion retains both acosh sheets and the imaginary period");
    tests.expectEqual(eval(session, "solve[cosh[x]==1,x]"),
        std::string{"{x == 2I Pi k where k in Integer}"},
        "Complex cosh coalesces its two inverse sheets at one");
    tests.expectEqual(eval(session, "solve[sinh[x]==0,x]"),
        std::string{"{x == I Pi k where k in Integer}"},
        "Complex sinh zero set uses the minimal Pi-I period family");
    tests.expectEqual(eval(session, "solve[tanh[x]==0,x]"),
        std::string{"{x == I Pi k where k in Integer}"},
        "Complex tanh inversion retains its imaginary Pi period");
    tests.expectEqual(eval(session, "solve[tanh[x]==1,x]"), std::string{"{}"},
        "Complex tanh correctly rejects its omitted value one");
    tests.expectEqual(eval(session, "solve[log[x]==I Pi,x]"), std::string{"{x == -1}"},
        "Complex principal Log includes its +Pi branch-cut endpoint");
    tests.expectEqual(eval(session, "solve[log[x]==2I Pi,x]"), std::string{"{}"},
        "Complex principal Log rejects targets outside its (-Pi,Pi] image");
    tests.expectEqual(eval(session, "solve[log[x]==-I Pi,x]"), std::string{"{}"},
        "Complex principal Log excludes its -Pi image endpoint");
    tests.expectEqual(eval(session, "solve[asin[x]==Pi/2-I,x]"),
        std::string{"{x == sin[Pi/2-I]}"},
        "Complex principal asin includes the downward upper strip boundary");
    tests.expectEqual(eval(session, "solve[asin[x]==Pi/2+I,x]"), std::string{"{}"},
        "Complex principal asin rejects the opposite side of its upper boundary");
    tests.expectEqual(eval(session, "solve[asin[x]==y,x]"),
        std::string{"{x == sin[y] if y in Complex && re[y] > -Pi/2 && re[y] < Pi/2, x == sin[y] if y in Complex && re[y] == -Pi/2 && im[y] >= 0, x == sin[y] if y in Complex && re[y] == Pi/2 && im[y] <= 0}"},
        "Complex principal asin inversion retains its complete half-open image as DNF conditions");
    tests.expectEqual(eval(session, "solve[acos[x]==I,x]"), std::string{"{x == cos[I]}"},
        "Complex principal acos accepts the positive-imaginary zero-real boundary");
    tests.expectEqual(eval(session, "solve[atan[x]==Pi/2+I,x]"),
        std::string{"{x == tan[I+Pi/2]}"},
        "Complex principal atan accepts its positive-imaginary right boundary");
    tests.expectEqual(eval(session, "solve[atan[x]==Pi/2-I,x]"), std::string{"{}"},
        "Complex principal atan rejects the opposite right-boundary orientation");
    tests.expectEqual(eval(session, "solve[asinh[x]==1+I*Pi/2,x]"),
        std::string{"{x == sinh[1+I Pi/2]}"},
        "Complex principal asinh accepts the positive-real upper boundary");
    tests.expectEqual(eval(session, "solve[asinh[x]==-1+I*Pi/2,x]"), std::string{"{}"},
        "Complex principal asinh rejects the wrong upper-boundary half-line");
    tests.expectEqual(eval(session, "solve[acosh[x]==I*Pi/2,x]"), std::string{"{x == 0}"},
        "Complex principal acosh accepts its imaginary-axis boundary");
    tests.expectEqual(eval(session, "solve[acosh[x]==-I,x]"), std::string{"{}"},
        "Complex principal acosh rejects the negative imaginary boundary at zero real part");
    tests.expectEqual(eval(session, "solve[atanh[x]==1-I*Pi/2,x]"),
        std::string{"{x == tanh[1-I Pi/2]}"},
        "Complex principal atanh accepts the positive-real lower boundary");
    tests.expectEqual(eval(session, "solve[atanh[x]==-1-I*Pi/2,x]"), std::string{"{}"},
        "Complex principal atanh rejects the wrong lower-boundary half-line");
    tests.expectEqual(eval(session, "solve[log1p[x]==I*Pi,x]"), std::string{"{x == -2}"},
        "Complex principal log1p shares the principal Log image and includes +Pi");
    tests.expectEqual(eval(session, "solve[log1p[x]==-I*Pi,x]"), std::string{"{}"},
        "Complex principal log1p excludes the -Pi endpoint");
    tests.expectEqual(eval(session, "solve[log[x]==I*Pi,x,Real]"), std::string{"{x == -1}"},
        "Real solve uses the real-input principal Log image on the negative-axis branch cut");
    tests.expectEqual(eval(session, "solve[log[x]==-I*Pi,x,Real]"), std::string{"{}"},
        "Real solve respects the half-open principal Log cut orientation");
    tests.expectEqual(eval(session, "solve[log1p[x]==I*Pi,x,Real]"), std::string{"{x == -2}"},
        "Real solve applies the real-input principal Log image to log1p");
    tests.expectEqual(eval(session, "solve[asin[x]==Pi/2-I,x,Real]"),
        std::string{"{x == sin[Pi/2-I]}"},
        "Real solve retains the complex principal asin boundary reached by real inputs above one");
    tests.expectEqual(eval(session, "solve[asin[x]==Pi/2+I,x,Real]"), std::string{"{}"},
        "Real solve rejects the unreachable opposite asin boundary");
    tests.expectEqual(eval(session, "solve[acosh[x]==I*Pi/2,x,Real]"), std::string{"{x == 0}"},
        "Real solve retains the imaginary acosh segment generated by real inputs in [-1,1]");
    tests.expectEqual(eval(session, "solve[acosh[x]==-I,x,Real]"), std::string{"{}"},
        "Real solve rejects the negative imaginary side outside the real-input acosh image");
    tests.expectEqual(eval(session, "solve[atanh[x]==1-I*Pi/2,x,Real]"),
        std::string{"{x == tanh[1-I Pi/2]}"},
        "Real solve retains the lower atanh boundary generated by real inputs above one");
    tests.expectEqual(eval(session, "solve[atanh[x]==-1-I*Pi/2,x,Real]"), std::string{"{}"},
        "Real solve rejects the wrong atanh boundary orientation");
    tests.expectEqual(eval(session, "solve[log[x]==y,x,Real]"),
        std::string{"{x == exp[y] if y in Real, x == exp[y] if y in Complex && im[y] == Pi}"},
        "Real principal Log inversion keeps both positive- and negative-real input images");
    tests.expectEqual(eval(session, "solve[cosh[x]==2,x,Real]"),
        std::string{"{x == acosh[2], x == -acosh[2]}"},
        "real cosh inversion returns both even branches");
    tests.expectEqual(eval(session, "solve[cosh[x]==1,x,Real]"),
        std::string{"{x == 0}"},
        "real cosh inversion coalesces the two branches at its minimum");
    tests.expectEqual(eval(session, "solve[{cosh[x]==2,x>0},x,Real]"),
        std::string{"{x == acosh[2]}"},
        "constraint filtering uses exact acosh sign knowledge to discard the negative branch");
    tests.expectEqual(eval(session, "solve[{cosh[x]==2,x<0},x,Real]"),
        std::string{"{x == -acosh[2]}"},
        "constraint filtering keeps only the negative cosh branch below zero");
    tests.expectEqual(eval(session, "solve[erf[x]==0,x,Real]"),
        std::string{"{x == 0}"},
        "real erf uses strict monotonicity to certify its unique zero");
    tests.expectEqual(eval(session, "solve[erf[x^2-1]==0,x,Real]"),
        std::string{"{x == 1, x == -1}"},
        "real erf zero knowledge composes with exact polynomial solving");
    tests.expectEqual(eval(session, "solve[erf[x^2+1]==0,x,Real]"),
        std::string{"{}"},
        "real erf zero knowledge can certify that a composite equation has no solution");
    tests.expectEqual(eval(session, "solve[{sqrt[x]==2,x<10},x,Real]"),
        std::string{"{x == 4}"},
        "relation-array Solve reuses the scalar principal-square-root dispatcher");
    tests.expectEqual(eval(session, "solve[{sin[x]==0,x>0},x,Real]"),
        std::string{"{x == Pi k where k in Integer if Pi k > 0}"},
        "relation-array Solve preserves periodic scalar solutions and applies constraints");
    tests.expectEqual(eval(session, "solve[{exp[x]==1,x>=0},x,Real]"),
        std::string{"{x == 0}"},
        "relation-array Solve reuses scalar transcendental dispatch before filtering constraints");
    {
        kernel::KernelSession degreePrincipalSession;
        degreePrincipalSession.setDefaultAngleUnit(mathematics::AngleUnit::Degree);
        tests.expectEqual(eval(degreePrincipalSession, "solve[asin[x]==90,x]"),
            std::string{"{x == 1}"},
            "principal inverse-image bounds respect Degree session semantics");
        tests.expectEqual(eval(degreePrincipalSession, "solve[asin[x]==90+I,x]"),
            std::string{"{}"},
            "Degree principal asin keeps the complex boundary orientation");
        tests.expectEqual(eval(degreePrincipalSession, "solve[asin[x]==90-I,x,Real]"),
            std::string{"{x == sin[90-I]}"},
            "Real-input principal image uses the active Degree quarter-turn boundary");
        tests.expectEqual(eval(degreePrincipalSession, "solve[atan[x]==90+I,x]"),
            std::string{"{x == tan[90+I]}"},
            "Degree principal atan uses the degree quarter-turn boundary");

        kernel::KernelSession gradianPrincipalSession;
        gradianPrincipalSession.setDefaultAngleUnit(mathematics::AngleUnit::Gradian);
        tests.expectEqual(eval(gradianPrincipalSession, "solve[asin[x]==100,x]"),
            std::string{"{x == 1}"},
            "principal inverse-image bounds respect Gradian session semantics");
        tests.expectEqual(eval(gradianPrincipalSession, "solve[acos[x]==200,x]"),
            std::string{"{x == -1}"},
            "principal acos uses the Gradian half-turn endpoint");
    }
    {
        const expression::Expr xExpression = session.evaluate("x");
        const auto* infinity = session.symbolRegistry().find("Infinity");
        tests.expect(infinity != nullptr,
            "Real function analysis requires the registered Infinity sentinel");
        if (infinity && xExpression.isSymbol()) {
            const expression::Symbol x = xExpression.asSymbol();
            const auto analyze = [&](std::string_view source) {
                return solver::analyzeRealFunction(
                    session.evaluate(source), x,
                    session.builtinRegistry(), session.mathRegistry(),
                    mathematics::defaultAngleSemantics(), infinity->symbol);
            };

            const auto logarithm = analyze("log[x]");
            tests.expect(logarithm.domainComplete && logarithm.domain.size() == 1,
                "Real function analysis finds the complete positive domain of principal Log");
            if (logarithm.domainComplete && logarithm.domain.size() == 1)
                tests.expectEqual(intervalText(logarithm.domain.front()), std::string{"(0, Infinity)"},
                    "principal Log real domain is the positive half-line");
            tests.expect(logarithm.pieces.size() == 1
                    && logarithm.pieces.front().monotonicity
                        == solver::RealIntervalMonotonicity::Increasing,
                "principal Log is certified increasing on its real domain");
            if (logarithm.pieces.size() == 1 && logarithm.pieces.front().range)
                tests.expectEqual(rangeText(*logarithm.pieces.front().range),
                    std::string{"(-Infinity, Infinity)"},
                    "principal Log endpoint limits certify its full real range");

            const auto squareRoot = analyze("sqrt[x]");
            tests.expect(squareRoot.domainComplete && squareRoot.domain.size() == 1,
                "Real function analysis finds the complete principal square-root domain");
            if (squareRoot.domainComplete && squareRoot.domain.size() == 1)
                tests.expectEqual(intervalText(squareRoot.domain.front()), std::string{"[0, Infinity)"},
                    "principal square-root real domain includes zero");
            tests.expect(squareRoot.pieces.size() == 1
                    && squareRoot.pieces.front().range.has_value(),
                "principal square-root range is certified from endpoint limits and monotonicity");
            if (squareRoot.pieces.size() == 1 && squareRoot.pieces.front().range)
                tests.expectEqual(rangeText(*squareRoot.pieces.front().range),
                    std::string{"[0, Infinity)"},
                    "principal square-root range follows from endpoint limits and monotonicity");

            const auto inverseHyperbolic = analyze("atanh[x]");
            tests.expect(inverseHyperbolic.domainComplete && inverseHyperbolic.domain.size() == 1,
                "Real function analysis respects the principal atanh interval");
            if (inverseHyperbolic.domainComplete && inverseHyperbolic.domain.size() == 1)
                tests.expectEqual(intervalText(inverseHyperbolic.domain.front()),
                    std::string{"(-1, 1)"},
                    "principal atanh real domain is open at both branch points");
            tests.expect(inverseHyperbolic.pieces.size() == 1
                    && inverseHyperbolic.pieces.front().range.has_value(),
                "principal atanh range is certified from branch-point limits");
            if (inverseHyperbolic.pieces.size() == 1 && inverseHyperbolic.pieces.front().range)
                tests.expectEqual(rangeText(*inverseHyperbolic.pieces.front().range),
                    std::string{"(-Infinity, Infinity)"},
                    "principal atanh endpoint limits certify its full real range");

            const auto rational = analyze("1/(x^2-1)");
            tests.expect(rational.domainComplete && rational.domain.size() == 3,
                "rational real domain is split at every exact pole");
            if (rational.domainComplete && rational.domain.size() == 3) {
                tests.expectEqual(intervalText(rational.domain[0]),
                    std::string{"(-Infinity, -1)"},
                    "rational domain keeps the left connected component");
                tests.expectEqual(intervalText(rational.domain[1]),
                    std::string{"(-1, 1)"},
                    "rational domain keeps the middle connected component");
                tests.expectEqual(intervalText(rational.domain[2]),
                    std::string{"(1, Infinity)"},
                    "rational domain keeps the right connected component");
            }

            const auto logarithmicResidual = analyze("log[x]-x+1");
            tests.expect(logarithmicResidual.domainComplete
                    && logarithmicResidual.pieces.size() == 2,
                "critical-point partition splits a half-line real domain exactly");
            if (logarithmicResidual.pieces.size() == 2) {
                tests.expectEqual(intervalText(logarithmicResidual.pieces[0].domain),
                    std::string{"(0, 1]"},
                    "logarithmic residual first monotone piece ends at its exact critical point");
                tests.expectEqual(intervalText(logarithmicResidual.pieces[1].domain),
                    std::string{"[1, Infinity)"},
                    "logarithmic residual second monotone piece starts at its exact critical point");
                tests.expect(logarithmicResidual.pieces[0].monotonicity
                        == solver::RealIntervalMonotonicity::Increasing
                        && logarithmicResidual.pieces[1].monotonicity
                            == solver::RealIntervalMonotonicity::Decreasing,
                    "rational derivative sign charts certify monotonicity on critical-point pieces");
            }
        }
    }

    tests.expectEqual(eval(session, "solve[log[x]-x-1==0,x,Real]"),
        std::string{"{}"},
        "interval endpoint bounds prove nonexistence on a half-line real domain");
    tests.expectEqual(eval(session, "solve[log[x]-x+1==0,x,Real]"),
        std::string{"{x == 1}"},
        "domain decomposition plus a unique exact extremum closes a principal-log equation");
    tests.expectEqual(eval(session, "solve[log[x]-2x+2==0,x,Real]"),
        std::string{"UnresolvedSolutionSet[x]"},
        "interval analysis stays unresolved when another exact root cannot be represented");

    tests.expectEqual(eval(session, "solve[sin[x]==x,x,Real]"),
        std::string{"{x == 0}"},
        "non-strict derivative plus a countable zero set proves strict monotonicity");
    tests.expectEqual(eval(session, "solve[x==sin[x],x,Real]"),
        std::string{"{x == 0}"},
        "non-strict strictness proof is invariant under relation orientation");

    tests.expectEqual(eval(session, "solve[abs[x]<2,x]"),
        std::string{"{x in Real if x > -2 && x < 2}"},
        "absolute-value strict inequality reduces to an exact real polynomial sign chart");
    tests.expectEqual(eval(session, "solve[abs[x-1]>=3,x]"),
        std::string{"{x in Real if x <= -2, x in Real if x >= 4}"},
        "absolute-value exterior inequality preserves both connected components");
    tests.expectEqual(eval(session, "solve[abs[2x-1]<=3,x]"),
        std::string{"{x in Real if x >= -1 && x <= 2}"},
        "affine absolute-value inequality reuses polynomial interval solving");
    tests.expectEqual(eval(session, "solve[abs[x]==2,x,Real]"),
        std::string{"{x == 2, x == -2}"},
        "real absolute-value equality splits into its two exact target equations");
    tests.expectEqual(eval(session, "solve[abs[x]==-2,x,Real]"),
        std::string{"{}"},
        "negative absolute-value target is proved impossible over Real");
    tests.expectEqual(eval(session, "solve[abs[x]!=2,x,Real]"),
        std::string{"{x in Real if x != 2 && x != -2}"},
        "real absolute-value disequality excludes both exact target points");
    tests.expectEqual(eval(session, "solve[abs[x]==2,x]"),
        std::string{"UnresolvedSolutionSet[x]"},
        "absolute-value equality does not collapse the default Complex locus to two real points");
    tests.expectEqual(eval(session, "solve[abs[1/x]>=0,x]"),
        std::string{"All if x != 0"},
        "absolute-value range proof preserves a rational argument domain hole");
    tests.expectEqual(eval(session, "solve[abs[log[x]]>=0,x]"),
        std::string{"All if x != 0"},
        "absolute-value range proof preserves principal logarithm definedness");

    tests.expectEqual(eval(session, "solve[exp[x]+x^2+1==0,x,Real]"),
        std::string{"{}"},
        "Real equation prover excludes a globally positive residual without root search");
    tests.expectEqual(eval(session, "solve[cosh[x]+x^4==0,x,Real]"),
        std::string{"{}"},
        "Real equation prover combines nonnegative even powers with a positive function range");
    tests.expectEqual(eval(session, "solve[x+exp[x]-1==0,x,Real]"),
        std::string{"{x == 0}"},
        "strict monotonicity plus an exact anchor proves a unique real root");
    tests.expectEqual(eval(session, "solve[x+erf[x]==0,x,Real]"),
        std::string{"{x == 0}"},
        "MathRegistry monotonicity facts participate in exact uniqueness proofs");
    tests.expectEqual(eval(session, "solve[exp[x]==x+1,x,Real]"),
        std::string{"{x == 0}"},
        "strict convexity and an exact global minimum prove a tangent unique root");
    tests.expectEqual(eval(session, "solve[exp[x]-x+5==0,x,Real]"),
        std::string{"{}"},
        "strict convexity and a positive exact minimum prove real nonexistence");
    tests.expectEqual(eval(session, "solve[erf[x]==1,x,Real]"),
        std::string{"{}"},
        "open real function range proves that an endpoint target has no finite solution");
    tests.expectEqual(eval(session, "solve[erfc[x]==1,x,Real]"),
        std::string{"{x == 0}"},
        "global injectivity plus an exact anchor closes an inverse-free real equation");
    tests.expectEqual(eval(session, "solve[erfc[x]==0,x,Real]"),
        std::string{"{}"},
        "open complementary-error-function range excludes its limiting endpoint");
    tests.expectEqual(eval(session, "solve[erfc[x]==2,x,Real]"),
        std::string{"{}"},
        "open complementary-error-function range excludes its opposite limiting endpoint");
    tests.expectEqual(eval(session, "solve[exp[x]==x+2,x,Real]"),
        std::string{"{x == -lambertw[-exp[-2]]-2, x == -lambertw[-1, -exp[-2]]-2}"},
        "affine exponential equations close through both real Lambert W branches");
    tests.expectEqual(eval(session, "solve[2^x==x,x,Real]"),
        std::string{"{}"},
        "constant-base affine exponential equations prove branch-point nonexistence exactly");
    tests.expectEqual(eval(session, "solve[(4/3)^x==x,x,Real]"),
        std::string{"{x == -lambertw[-log[4/3]]/log[4/3], x == -lambertw[-1, -log[4/3]]/log[4/3]}"},
        "constant-base affine exponential equations preserve both real Lambert branches");
    tests.expectEqual(eval(session, "solve[(1/2)^x==x,x,Real]"),
        std::string{"{x == -lambertw[-log[1/2]]/log[1/2]}"},
        "constant bases below one produce the unique positive real Lambert branch");
    tests.expectEqual(eval(session, "solve[x^x==1,x,Real]"),
        std::string{"{x == 1}"},
        "principal self-power equation closes exactly at the unit target");
    tests.expectEqual(eval(session, "solve[x^x==2,x,Real]"),
        std::string{"{x == exp[lambertw[log[2]]]}"},
        "principal self-power target above one closes through Lambert W");
    tests.expectEqual(eval(session, "solve[x^x==-1,x,Real]"),
        std::string{"{x == -1}"},
        "principal self-power keeps the unique negative unit target");
    tests.expectEqual(eval(session, "solve[x^x==1/4,x,Real]"),
        std::string{"UnresolvedSolutionSet[x]"},
        "self-power targets inside the unit interval remain unresolved when negative integer roots may occur");
    tests.expectEqual(eval(session, "solve[erf[x]==1/2,x,Real]"),
        std::string{"UnresolvedSolutionSet[x]"},
        "uniqueness without an exact representable root remains unresolved");
    tests.expectEqual(eval(session, "solve[exp[x]-x+5==0,x,Complex]"),
        std::string{"UnresolvedSolutionSet[x]"},
        "real nonexistence proofs do not leak into the complex solve domain");
    tests.expectEqual(eval(session, "solve[sqrt[x]==2,x]"),
        std::string{"{x == 4}"},
        "principal square-root equations invert through an exact squared candidate");
    tests.expectEqual(eval(session, "solve[sqrt[x]==-2,x]"),
        std::string{"{}"},
        "principal square-root inversion rejects the negative real image");
    tests.expectEqual(eval(session, "solve[sqrt[x]==I,x]"),
        std::string{"{x == -1}"},
        "principal square-root inversion accepts the positive imaginary boundary image");
    tests.expectEqual(eval(session, "solve[sqrt[x]==y,x]"),
        std::string{"{x == y^2 if re[y] > 0, x == y^2 if re[y] == 0 && im[y] >= 0}"},
        "symbolic square-root targets retain the complete principal-range condition");
    tests.expectEqual(eval(session, "solve[sqrt[-x]==y,x]"),
        std::string{"{x == -y^2 if re[y] > 0, x == -y^2 if re[y] == 0 && im[y] >= 0}"},
        "symbolic square-root targets preserve the same principal-range condition after inversion");
    tests.expectEqual(eval(session, "solve[sqrt[x]==-I,x]"),
        std::string{"{}"},
        "principal square-root inversion rejects the negative imaginary boundary image");
    tests.expectEqual(eval(session, "solve[sqrt[x]==-2+3I,x]"),
        std::string{"{}"},
        "principal square-root inversion reduces exact complex targets before range testing");
    tests.expectEqual(eval(session, "solve[sqrt[x]==2-3I,x]"),
        std::string{"{x == (2-3I)^2}"},
        "principal square-root inversion accepts exact complex targets in the right half-plane");
    tests.expectEqual(eval(session, "solve[sqrt[x+1]==x-1,x]"),
        std::string{"{x == 3}"},
        "square-root candidate filtering removes roots introduced by squaring");
    tests.expectEqual(eval(session, "solve[cbrt[x]==2,x]"),
        std::string{"{x == 8}"},
        "real cube-root equations invert through an exact cubed candidate");
    tests.expectEqual(eval(session, "solve[cbrt[x+1]==x-1,x]"),
        std::string{"{x == root[{-2, 2, -3, 1}, 1]}"},
        "real cube-root equations keep only the exact real transformed root");

    tests.expectEqual(eval(session, "solve[x^2==4,Real]"), std::string{"{x == 2, x == -2}"},
        "solve[equation,Real] infers a unique unknown without treating Real as the variable");
    tests.expectEqual(eval(session, "solve[1.1^x==0,Real]"), std::string{"{}"},
        "positive real exponential is certified nonzero in the Real-domain solve shorthand");
    tests.expectEqual(eval(session, "solve[1.1^x==0,x,Real]"), std::string{"{}"},
        "positive real exponential is certified nonzero with an explicit solve variable");
    tests.expectEqual(eval(session, "solve[x==1/2,x,Integer]"), std::string{"{}"},
        "Solve uses negative domain knowledge to reject a non-integral rational candidate");
    tests.expectEqual(eval(session, "solve[x==Pi,x,Integer]"), std::string{"{}"},
        "Solve uses transcendence metadata to reject an Integer candidate");
    tests.expectEqual(eval(session, "solve[x==Phi,x,Rational]"), std::string{"{}"},
        "Solve uses irrationality metadata to reject a Rational candidate");
    tests.expectEqual(eval(session, "solve[1.1^x==x^2,x,Real]"),
        std::string{"{x == -2lambertw[log[11/10]/2]/log[11/10], x == -2lambertw[-log[11/10]/2]/log[11/10], x == -2lambertw[-1, -log[11/10]/2]/log[11/10]}"},
        "Real exponential-square equations close exactly through the two real Lambert W branches");
    tests.expectEqual(eval(session, "solve[1.1^x==x^2,Real]"),
        std::string{"{x == -2lambertw[log[11/10]/2]/log[11/10], x == -2lambertw[-log[11/10]/2]/log[11/10], x == -2lambertw[-1, -log[11/10]/2]/log[11/10]}"},
        "Real solve shorthand reuses the Lambert W exponential classifier");
    tests.expectEqual(eval(session, "solve[3^x==x^2,Real]"),
        std::string{"{x == -2lambertw[log[3]/2]/log[3]}"},
        "Lambert W classifier omits non-real W branches when the real threshold is exceeded");
    tests.expectEqual(eval(session, "solve[(1/2)^x==x^2,Real]"),
        std::string{"{x == -2lambertw[-log[1/2]/2]/log[1/2], x == -2lambertw[log[1/2]/2]/log[1/2], x == -2lambertw[-1, log[1/2]/2]/log[1/2]}"},
        "Lambert W classifier handles positive bases below one without double-negation artifacts");

    tests.expectThrows<error::CalcError>([&] { (void)session.evaluate("solve[a*x==1,Real]"); },
        "solve[equation,domain] rejects ambiguous unknown inference");
    tests.expectThrows<error::CalcError>([&] { (void)session.evaluate("solve[x==1,Pi]"); },
        "solve rejects protected constants as explicit solver variables");

    tests.expectEqual(eval(session, "lambertw[0]"), std::string{"0"},
        "Lambert W principal branch knows W(0)=0 exactly");
    tests.expectEqual(eval(session, "lambertw[E]"), std::string{"1"},
        "Lambert W principal branch knows W(E)=1 exactly");
    tests.expectEqual(eval(session, "lambertw[-1/E]"), std::string{"-1"},
        "Lambert W principal branch knows the exact real branch point");
    tests.expectEqual(eval(session, "lambertw[-1,-1/E]"), std::string{"-1"},
        "Lambert W lower branch shares the exact real branch point");
    tests.expectEqual(eval(session, "N[lambertw[1],20]"),
        std::string{"0.5671432904097838730"},
        "Lambert W principal real branch has certified numerical evaluation");
    tests.expectEqual(eval(session, "N[lambertw[-1,-1/10],20]"),
        std::string{"-3.5771520639572972184"},
        "Lambert W lower real branch has certified numerical evaluation");
    tests.expectEqual(eval(session, "N[lambertw[1+I],20]"),
        std::string{"0.65696606923043640587+0.32545033941341502999I"},
        "Lambert W principal branch has a certified complex backend");
    tests.expectEqual(eval(session, "N[lambertw[2,1],20]"),
        std::string{"-2.4015851048680028842+10.776299516115070898I"},
        "Lambert W accepts certified positive complex branch indices");
    tests.expectEqual(eval(session, "N[lambertw[-3,1],20]"),
        std::string{"-2.8535817554090378072-17.113535539412145913I"},
        "Lambert W accepts certified negative complex branch indices");
    tests.expectEqual(eval(session, "N[lambertw[2,1+I],20]"),
        std::string{"-2.1208839379437137158+11.600137110774577828I"},
        "Lambert W preserves explicit branch selection for complex input");
    tests.expectEqual(eval(session, "N[lambertw[-1/E+I/10^8],20]"),
        std::string{"-0.99983512787429915685+0.00016485400656056139308I"},
        "Lambert W principal branch certifies the upper side of the -1/e branch point");
    tests.expectEqual(eval(session, "N[lambertw[-1/E-I/10^8],20]"),
        std::string{"-0.99983512787429915685-0.00016485400656056139308I"},
        "Lambert W principal branch certifies the lower side of the -1/e branch point");
    tests.expectEqual(eval(session, "N[lambertw[-1,-1/E+I/10^8],20]"),
        std::string{"-1.0001648721257003724-0.00016489025031827418034I"},
        "Lambert W branch -1 follows the local branch above the -1/e cut");
    tests.expectEqual(eval(session, "N[lambertw[1,-1/E-I/10^8],20]"),
        std::string{"-1.0001648721257003724+0.00016489025031827418034I"},
        "Lambert W branch +1 follows the symmetric local branch below the -1/e cut");
    tests.expectEqual(eval(session, "N[lambertw[-1,-1/E-I/10^8],20]"),
        std::string{"-3.0888430122347265671-7.4614892575256769112I"},
        "Lambert W branch -1 does not misconnect to the local branch below the cut");
    tests.expectEqual(eval(session, "N[lambertw[-1/E+1/10^12],20]"),
        std::string{"-0.99999766835783058882"},
        "Lambert W principal real branch uses the local branch-point backend to the right of -1/e");
    tests.expectEqual(eval(session, "N[lambertw[-1,-1/E+1/10^12],20]"),
        std::string{"-1.0000023316457937869"},
        "Lambert W lower real branch uses the local branch-point backend to the right of -1/e");
    tests.expectEqual(eval(session, "N[solve[1.1^x==x^2,x,Real],20]"),
        std::string{"{x == -0.95548727594562198165, x == 1.0513800237472769374, x == 95.716830168405222740}"},
        "N approximates numerically closed SolutionSet binding values while preserving variables");
    tests.expectEqual(eval(session, "solve[ellipticF[x,0]==2,x]"), std::string{"{x == 2}"},
        "Solve consumes exact ellipticF degeneration before polynomial solving");
    tests.expectEqual(eval(session, "solve[ellipticE[x,0]==3,x]"), std::string{"{x == 3}"},
        "Solve consumes exact ellipticE degeneration before polynomial solving");
    tests.expectEqual(eval(session, "solve[ellipticPi[0,x,0]==4,x]"), std::string{"{x == 4}"},
        "Solve consumes exact ellipticPi degeneration before polynomial solving");
    tests.expectEqual(eval(session, "solve[hypergeometric2F1[0,2,3,x]==1,x]"), std::string{"All"},
        "Solve recognizes a globally constant terminating 2F1 equation");

    const std::string ellipticUnresolved = eval(session, "solve[ellipticF[x,1/3]==2,x]");
    tests.expect(ellipticUnresolved == "UnresolvedSolutionSet[x]"
            && findDiagnostic(session, "solve::unresolved") != nullptr,
        "Solve does not invent a principal inverse for a general elliptic function");
    const std::string hypergeometricUnresolved = eval(
        session, "solve[hypergeometric2F1[1,1,2,x]==2,x]");
    tests.expect(hypergeometricUnresolved == "UnresolvedSolutionSet[x]"
            && findDiagnostic(session, "solve::unresolved") != nullptr,
        "Solve does not invent a global inverse for a general Gauss hypergeometric function");
}

void runCalculusHigherDerivativesTests(TestRunner& tests) {
    kernel::KernelSession session;
    tests.expectEqual(eval(session, "D[lambertw[x],x]"),
        std::string{"exp[-lambertw[x]]/(1+lambertw[x])"},
        "Lambert W derivative uses the DLMF form regular at the principal zero");
    tests.expectEqual(eval(session, "D[lambertw[x],{x,2}]"),
        std::string{"(-2-lambertw[x])exp[-2lambertw[x]]/(1+lambertw[x])^3"},
        "Lambert W repeated derivatives use the exact DLMF polynomial recurrence");
    tests.expectEqual(eval(session, "D[polylog[3,x],{x,3}]"),
        std::string{"cases[(x/(1-x)+3log[1-x]+2polylog[2, x])/x^3 if x != 0; 2/9 if x == 0]"},
        "polylog repeated derivatives close directly while preserving the removable value at zero");
    tests.expectEqual(eval(session, "D[exp[-x^2],{x,4}]"),
        std::string{"(16x^4-48x^2+12)exp[-x^2]"},
        "repeated derivatives of quadratic exponentials retain a collected polynomial factor");
    tests.expectEqual(eval(session, "D[3*exp[-x^2],{x,4}]"),
        std::string{"3(16x^4-48x^2+12)exp[-x^2]"},
        "repeated quadratic-exponential derivatives preserve variable-independent factors");
    tests.expectEqual(eval(session, "D[exp[x]*cos[x],{x,12}]"),
        std::string{"-64cos[x]exp[x]"},
        "repeated derivatives flatten exact linear combinations instead of accumulating nested product-rule terms");
    tests.expectEqual(eval(session, "D[exp[x]*sin[x^2],{x,4}]"),
        std::string{"((16x^4-24x^2-48x-11)sin[x^2]+(-32x^3-48x^2+8x+12)cos[x^2])exp[x]"},
        "repeated exponential-trigonometric derivatives use the polynomial coefficient recurrence");
    tests.expectEqual(eval(session, "D[3*exp[2x-x^2]*cos[x^2+x],{x,3}]"),
        std::string{"((48x^3+72x^2-126x-48)cos[x^2+x]+(-48x^3+144x^2+90x-51)sin[x^2+x])exp[2x-x^2]"},
        "the exponential-trigonometric recurrence preserves exact scalar factors and quadratic phases");
    const std::string highOrderExpTrig = eval(session, "D[exp[x]*sin[x^2],{x,40}]");
    tests.expect(highOrderExpTrig.find("D[") == std::string::npos
            && countOccurrences(highOrderExpTrig, "exp[x]") == 1
            && highOrderExpTrig.size() < 4096,
        "high-order exponential-trigonometric derivatives stay collected instead of re-entering the product-rule performance cliff");
}

void runSolverAlgebraTests(TestRunner& tests) {
    kernel::KernelSession session;
    tests.expectEqual(eval(session, "root[{-2,0,1},2]==sqrt[2]"), std::string{"True"},
        "Root and radical representations compare by exact algebraic identity");
    tests.expectEqual(eval(session, "root[{-2,0,1},1]==-sqrt[2]"), std::string{"True"},
        "negative conjugate Root compares equal to the matching radical expression");
    tests.expectEqual(eval(session, "root[{-2,0,1},2]<sqrt[3]"), std::string{"True"},
        "Root-versus-radical real ordering is exact");
    tests.expectEqual(eval(session, "root[{-2,0,0,1},1]==cbrt[2]"), std::string{"True"},
        "real cubic Root compares equal to the matching positive cbrt expression");
    tests.expectEqual(eval(session, "root[{2,0,0,1},1]==-cbrt[2]"), std::string{"True"},
        "real cubic Root compares equal to the matching negative cbrt expression");
    tests.expectEqual(eval(session, "Phi==root[{-1,-1,1},2]"), std::string{"True"},
        "algebraic constants participate in the same exact comparison bridge");
    tests.expectEqual(eval(session, "solve[x==root[{-2,0,1},2],x,Rational]"), std::string{"{}"},
        "direct algebraic Root bindings are filtered by Rational domain knowledge");
    tests.expectEqual(eval(session, "solve[x==root[{-2,0,1},2],x,Real]"),
        std::string{"{x == root[{-2, 0, 1}, 2]}"},
        "direct algebraic Root bindings survive compatible Real constraints");
    tests.expectEqual(eval(session, "solve[x==sqrt[2],x,Rational]"), std::string{"{}"},
        "radical bindings reuse algebraic irrationality in Solve constraints");
    tests.expectEqual(eval(session, "solve[x==Phi,x,Rational]"), std::string{"{}"},
        "algebraic constants reuse exact non-Rational knowledge in Solve constraints");

    tests.expectEqual(eval(session, "root[{-4,0,2},2]"),
        std::string{"root[{-2, 0, 1}, 2]"},
        "root canonicalizes its defining polynomial to monic form");
    tests.expectEqual(eval(session, "root[{4,0,-4,0,1},2]"),
        std::string{"root[{-2, 0, 1}, 2]"},
        "root removes repeated polynomial factors because indices count distinct real roots");
    tests.expectEqual(eval(session, "root[{6,0,-5,0,1},1]"),
        std::string{"root[{-3, 0, 1}, 1]"},
        "root reduces a square-free reducible polynomial to the selected real minimal factor");
    tests.expectEqual(eval(session, "root[{6,0,-5,0,1},3]"),
        std::string{"root[{-2, 0, 1}, 2]"},
        "real minimal-polynomial reduction preserves the selected conjugate root");
    tests.expectEqual(eval(session, "root[{2,0,3,0,1},1,Complex]"),
        std::string{"root[{2, 0, 1}, 1, Complex]"},
        "complex Root reduces a reducible defining polynomial to the certified selected factor");
    tests.expectEqual(eval(session, "N[root[{-2,0,1},2],30]"),
        std::string{"1.41421356237309504880168872421"},
        "root has certified arbitrary-precision numerical refinement");
    tests.expectEqual(eval(session, "N[root[{0,-2,0,1},2],30]"),
        std::string{"0.0"},
        "root refinement recognizes an exact zero root without relative-precision stalling");
    tests.expectEqual(eval(session, "solve[x^5-x+1==0,x,Real]"),
        std::string{"{x == root[{1, -1, 0, 0, 0, 1}, 1]}"},
        "Real Solve falls back to an exact Root representation for unresolved rational polynomials");
    tests.expectEqual(eval(session, "solve[(x+1)^-65>0,x,Real]"),
        std::string{"{x in Real if x > -1}"},
        "rational-function Solve is not cut off by the former negative-power magnitude 64 boundary");
    tests.expectEqual(eval(session, "solve[(x+1)^-100>0,x,Real]"),
        std::string{"{x in Real if x < -1, x in Real if x > -1}"},
        "even high negative powers preserve both real sign-chart components");
    tests.expectEqual(eval(session, "solve[(x+1)^-4097>0,x,Real]"),
        std::string{"UnresolvedSolutionSet[x]"},
        "rational-function Solve still respects the generated polynomial degree safety boundary");
    tests.expectEqual(eval(session, "solve[(x^2-2)^2==0,x,Real]"),
        std::string{"{x == -sqrt[2] (multiplicity 2), x == sqrt[2] (multiplicity 2)}"},
        "Real Solve preserves quadratic radicals and the multiplicity of each root");
    tests.expectEqual(eval(session, "solve[x^4+1==0,x,Real]"),
        std::string{"{}"},
        "Real Root isolation proves that a rational polynomial has no real roots");
    tests.expectEqual(eval(session, "solve[(x^2-2)*(x^2-3)==0,x,Real]"),
        std::string{"{x == -sqrt[3], x == -sqrt[2], x == sqrt[2], x == sqrt[3]}"},
        "Real Solve canonicalizes reducible polynomial roots to their minimal factors");
    tests.expectEqual(eval(session, "solve[x^5-x+1==0,x]"),
        std::string{"{x == root[{1, -1, 0, 0, 0, 1}, 1, Complex], x == root[{1, -1, 0, 0, 0, 1}, 1], x == root[{1, -1, 0, 0, 0, 1}, 3, Complex], x == root[{1, -1, 0, 0, 0, 1}, 4, Complex], x == root[{1, -1, 0, 0, 0, 1}, 5, Complex]}"},
        "Solve exposes a proven real algebraic root without losing the remaining complex roots");
    tests.expectEqual(eval(session,
        "solve[x^6-3x^5-x^4+2x^3+2x^2-2x-1==0,x]"),
        std::string{"{x == root[{-1, -2, 2, 2, -1, -3, 1}, 1, Complex], x == root[{-1, -2, 2, 2, -1, -3, 1}, 2, Complex], x == root[{-1, -2, 2, 2, -1, -3, 1}, 1], x == root[{-1, -2, 2, 2, -1, -3, 1}, 4, Complex], x == root[{-1, -2, 2, 2, -1, -3, 1}, 5, Complex], x == root[{-1, -2, 2, 2, -1, -3, 1}, 2]}"},
        "Solve preserves real-root identity while using modular irreducibility for the defining polynomial");
    tests.expectEqual(eval(session,
        "solve[(x^3-x-1)*(x^3+x+1)==0,x]"),
        std::string{"{x == root[{1, 1, 0, 1}, 1, Complex], x == root[{-1, -1, 0, 1}, 1, Complex], x == root[{1, 1, 0, 1}, 1], x == root[{-1, -1, 0, 1}, 2, Complex], x == root[{-1, -1, 0, 1}, 1], x == root[{1, 1, 0, 1}, 3, Complex]}"},
        "Solve batch-canonicalizes reducible roots and exposes each proven real root in its minimal real domain");

    kernel::KernelSession sharedIsolationSession;
    const std::string degree64Complex = eval(
        sharedIsolationSession, "solve[x^64-4x-1==x^2,x]");
    const evaluation::EvaluationUsage degree64ComplexUsage =
        sharedIsolationSession.lastEvaluationUsage();
    tests.expect(countOccurrences(degree64Complex, "root[") == 64
            && countOccurrences(degree64Complex, ", Complex]") == 62,
        "high-degree Solve exposes exactly the two certified real roots without discarding complex roots");

    const std::string degree64Real = eval(
        sharedIsolationSession, "solve[x^64-4x-1==x^2,x,Real]");
    const evaluation::EvaluationUsage degree64RealUsage =
        sharedIsolationSession.lastEvaluationUsage();
    tests.expect(countOccurrences(degree64Real, "root[") == 2
            && degree64Real.find(", Complex]") == std::string::npos,
        "high-degree Real Solve filters the shared isolated root set to its two real roots");
    tests.expectEqual(
        degree64RealUsage.algebraicRefinements, degree64ComplexUsage.algebraicRefinements,
        "high-degree Real Solve does not repeat algebraic root isolation after the Complex path");
    tests.expectEqual(eval(session, "N[root[{1,0,1},2,Complex],30]"),
        std::string{"1.0I"},
        "complex Root refinement certifies an exact imaginary algebraic root");
    tests.expectEqual(eval(session, "N[root[{2,4,0,0,0,1},3,Complex],6]"),
        std::string{"-0.492739"},
        "complex Root refinement suppresses the imaginary component when isolation proves the root is real");
    (void)eval(session, "root[{-2,0,0,0,0,0,0,0,1},1,Complex]");
    tests.expectEqual(eval(session, "N[Out[-1],30]"),
        std::string{"0.0-1.09050773266525765920701065576I"},
        "complex Root numerical evaluation reuses the cached isolating disk from exact evaluation");
    tests.expectEqual(eval(session, "N[root[{-2,0,0,0,0,0,0,0,0,0,1},1,Complex],30]"),
        std::string{"-0.331196214043795628507030588621-1.01931713553736126627822937193I"},
        "complex Root isolation remains stable for sparse symmetric degree-ten polynomials");
    tests.expectEqual(eval(session, "minimalPolynomial[sqrt[2]+sqrt[3],x]"),
        std::string{"x^4-10x^2+1"},
        "minimalPolynomial exposes the certified number-field minimal polynomial");
    tests.expectEqual(eval(session, "minimalPolynomial[I,x]"),
        std::string{"x^2+1"},
        "minimalPolynomial handles exact complex-rational algebraic values");
    tests.expectEqual(eval(session, "minimalPolynomial[3/2,x]"),
        std::string{"x-3/2"},
        "minimalPolynomial returns the monic linear polynomial for exact rationals");
    tests.expectEqual(eval(session, "minimalPolynomial[Pi,x]"),
        std::string{"minimalPolynomial[Pi, x]"},
        "minimalPolynomial does not guess a polynomial for unsupported transcendental constants");
    kernel::KernelSession minimalPolynomialHoldSession;
    (void)eval(minimalPolynomialHoldSession, "x:=5");
    tests.expectEqual(eval(minimalPolynomialHoldSession, "minimalPolynomial[sqrt[2]+sqrt[3],x]"),
        std::string{"x^4-10x^2+1"},
        "minimalPolynomial holds its output variable independently of session assignments");

    tests.expectEqual(eval(session, "root[{-2,0,1},2]*root[{-2,0,1},2]"),
        std::string{"2"},
        "bounded AlgebraicNumber arithmetic re-identifies an exact rational product");
    tests.expectEqual(eval(session, "root[{-2,0,1},2]+root[{-3,0,1},2]"),
        std::string{"root[{1, 0, -10, 0, 1}, 4]"},
        "pure quadratic addition keeps the exact positive conjugate without general primitive-element construction");
    tests.expectEqual(eval(session, "root[{-2,0,1},2]-root[{-3,0,1},2]"),
        std::string{"root[{1, 0, -10, 0, 1}, 2]"},
        "pure quadratic subtraction keeps the exact negative conjugate without general primitive-element construction");
    tests.expectEqual(eval(session, "root[{-2,0,1},2]*root[{-3,0,1},2]"),
        std::string{"root[{-6, 0, 1}, 2]"},
        "pure quadratic multiplication avoids a general resultant");
    tests.expectEqual(eval(session, "root[{-2,0,1},2]/root[{-3,0,1},2]"),
        std::string{"root[{-2/3, 0, 1}, 2]"},
        "pure quadratic division avoids a general resultant");
    tests.expectEqual(eval(session, "root[{-2,0,1},1]+root[{-3,0,1},2]"),
        std::string{"root[{1, 0, -10, 0, 1}, 3]"},
        "pure quadratic addition preserves the mixed-sign conjugate index");
    tests.expectEqual(eval(session,
        "(root[{-2,0,1},2]+root[{-3,0,1},2])^2"),
        std::string{"root[{1, -10, 1}, 2]"},
        "minimal-polynomial reduction keeps the correct positive conjugate after algebraic squaring");
    tests.expectEqual(eval(session,
        "(root[{-2,0,1},2]+root[{-3,0,1},2])^3"),
        std::string{"root[{1, 0, -970, 0, 1}, 4]"},
        "chained algebraic powers retain the certified result root while reducing the polynomial");
    tests.expectEqual(eval(session,
        "root[{-2,0,1},2]+root[{-3,0,0,1},1]"),
        std::string{"root[{1, -36, 12, -6, -6, 0, 1}, 2]"},
        "primitive-element reduction computes a degree-six minimal polynomial in a linearly disjoint compositum");

    tests.expectEqual(eval(session,
        "(root[{-2,0,1},2]+root[{-3,0,0,1},1])^2"),
        std::string{"root[{1, -1272, -300, -178, 60, -12, 1}, 2]"},
        "persistent number-field coordinates reuse the degree-six compositum for squaring");
    tests.expectEqual(eval(session,
        "(root[{-2,0,1},2]+root[{-3,0,0,1},1])^3"),
        std::string{"root[{1, -45378, -29049, -4140, 111, -18, 1}, 2]"},
        "persistent number-field coordinates survive rational identity factors in binary powering");
    tests.expectEqual(eval(session,
        "(root[{-2,0,1},2]+root[{-3,0,0,1},1])^-1"),
        std::string{"root[{1, 0, -6, -6, 12, -36, 1}, 1]"},
        "persistent number-field division uses an exact inverse in Q(theta)");
    (void)eval(session, "nfStage2A:=root[{-2,0,1},2]+root[{-3,0,0,1},1]");
    (void)eval(session, "nfStage2B:=simplify[nfStage2A]");
    tests.expectEqual(eval(session, "nfStage2B^2"),
        std::string{"root[{1, -1272, -300, -178, 60, -12, 1}, 2]"},
        "persistent number-field cache survives unchanged Simplifier Call reconstruction");

    tests.expectEqual(eval(session, "root[{1,0,1},2,Complex]+I"),
        std::string{"2I"},
        "AlgebraicNumber arithmetic mixes complex Root values with exact complex rationals");
    tests.expectEqual(eval(session, "root[{1,-1,0,0,0,1},1,Complex]+1"),
        std::string{"root[{1, 4, -10, 10, -5, 1}, 1, Complex]"},
        "high-degree algebraic roots support exact rational translation without numerical fallback");

    tests.expectEqual(eval(session, "root[{1,-1,0,0,0,1},1,Complex]^2"),
        std::string{"root[{-1, 1, 0, -2, 0, 1}, 3, Complex]"},
        "persistent generator fields keep same-Root powers inside the original degree-five extension");

    tests.expectEqual(eval(session, "root[{-2,0,1},2]>1"), std::string{"True"},
        "algebraic Stage3 orders a real Root against an exact rational without approximation");
    tests.expectEqual(eval(session, "root[{-2,0,1},1]<-1"), std::string{"True"},
        "algebraic Stage3 proves the sign of a negative real Root exactly");
    tests.expectEqual(eval(session, "root[{-2,0,1},2]==1"), std::string{"False"},
        "algebraic Stage3 proves inequality between distinct exact algebraic values");
    tests.expectEqual(eval(session,
        "root[{-2,0,1},2]!=root[{-3,0,1},2]"), std::string{"True"},
        "algebraic Stage3 rejects roots with distinct proven minimal polynomials");
    tests.expectEqual(eval(session,
        "root[{-2,0,1},1]<root[{-2,0,1},2]"), std::string{"True"},
        "algebraic Stage3 orders conjugate real roots by certified isolation");
    tests.expectEqual(eval(session,
        "root[{1,0,1},1,Complex]!=root[{1,0,1},2,Complex]"), std::string{"True"},
        "algebraic Stage3 equality distinguishes complex roots without inventing an order");
    tests.expectEqual(eval(session,
        "root[{1,0,1},1,Complex]<root[{1,0,1},2,Complex]"),
        std::string{"root[{1, 0, 1}, 1, Complex] < root[{1, 0, 1}, 2, Complex]"},
        "algebraic Stage3 leaves mathematical ordering of complex roots undefined");
    const std::string rootExplanation = eval(session, "explain[root[{-2,0,1},2]]");
    tests.expect(rootExplanation.find("{\"Kind\", \"AlgebraicNumber\"}") != std::string::npos
            && rootExplanation.find("{\"PolynomialDegree\", 2}") != std::string::npos
            && rootExplanation.find("{\"RootIndex\", 2}") != std::string::npos,
        "explain exposes Root as an exact real algebraic number without evaluating it numerically");
    const std::string complexRootExplanation = eval(session, "explain[root[{1,0,1},1,Complex]]");
    tests.expect(complexRootExplanation.find("{\"Domain\", \"Complex\"}") != std::string::npos
            && complexRootExplanation.find("{\"RootIndex\", 1}") != std::string::npos,
        "explain exposes complex Root values as exact complex algebraic numbers");

    tests.expectEqual(eval(session, "solve[sin[x]==0,x,Real]"),
        std::string{"{x == Pi k where k in Integer}"},
        "Solve represents real sine zeros as integer-parameter solution families");
    tests.expectEqual(eval(session, "solve[cos[x]==0,x,Real]"),
        std::string{"{x == Pi/2+Pi k where k in Integer}"},
        "Solve represents real cosine zeros as periodic families");
    tests.expectEqual(eval(session, "solve[tan[x]==1,x,Real]"),
        std::string{"{x == Pi/4+Pi k where k in Integer}"},
        "Solve uses the half-turn period of tangent");
    tests.expectEqual(eval(session, "solve[sin[2x+1]==0,x,Real]"),
        std::string{"{x == -(1-Pi k)/2 where k in Integer}"},
        "Solve propagates periodic targets through an exact affine argument");
    const auto affineSine = session.evaluate("solve[sin[a*x+b]==c,x,Real]");
    tests.expect(affineSine.isSolutionSet()
            && affineSine.asSolutionSet().cases().size() == 3
            && affineSine.asSolutionSet().cases()[0].branches.size() == 2
            && affineSine.asSolutionSet().cases()[1].outcome == solver::SolutionSetKind::Universal
            && affineSine.asSolutionSet().cases()[2].outcome == solver::SolutionSetKind::Empty,
        "Real Solve keeps both inverse families and the zero-slope cases for complex parameters");
    tests.expectEqual(eval(session, "solve[exp[a*x+b]==c,x,Complex]"),
        std::string{"cases[{x == (2I Pi k+log[c]-b)/a where k in Integer if c in Complex && c != 0} if a != 0; All if a == 0 && exp[b] == c; {} if a == 0 && exp[b] != c]"},
        "Complex Solve retains symbolic affine exponential periodicity and zero-slope cases");
    tests.expectEqual(eval(session, "solve[sin[x]==1,x,Real]"),
        std::string{"{x == Pi/2+2Pi k where k in Integer}"},
        "Sine endpoint targets avoid duplicate periodic branches");
    tests.expectEqual(eval(session, "solve[cos[x]==-1,x,Real]"),
        std::string{"{x == Pi+2Pi k where k in Integer}"},
        "Cosine endpoint targets avoid duplicate periodic branches");
    tests.expectEqual(eval(session, "solve[sin[x]==2,x,Real]"), std::string{"{}"},
        "periodic Solve rejects exact targets outside the real range");
    tests.expectEqual(eval(session, "solve[sin[x^2]==0,x,Real]"),
        std::string{"UnresolvedSolutionSet[x]"},
        "first periodic Solve implementation remains conservative for nonlinear arguments");
    tests.expectEqual(eval(session, "solve[sin[x]==k,x,Real]").find("where k1 in Integer") != std::string::npos, true,
        "periodic Solve chooses a fresh formal parameter when k already occurs in the relation");

    kernel::KernelSession degreePeriodic;
    static_cast<void>(eval(degreePeriodic, "angleMode[Deg]"));
    tests.expectEqual(eval(degreePeriodic, "solve[sin[x]==0,x,Real]"),
        std::string{"{x == 180k where k in Integer}"},
        "periodic Solve respects Degree session semantics");
    tests.expectEqual(eval(degreePeriodic, "solve[tan[x]==1,x,Real]"),
        std::string{"{x == 180k+45 where k in Integer}"},
        "tangent periodic families respect Degree semantics");
    kernel::KernelSession extractionSession;
    tests.expectEqual(eval(extractionSession, "solutionValues[solve[x^2==1,x],x]"),
        std::string{"{1, -1}"}, "solution value extraction preserves finite branch order");
    tests.expectEqual(eval(extractionSession, "median[solutionValues[solve[x^2==2,x]]]"),
        std::string{"0"}, "solution values connect exact algebraic roots to statistics");
    tests.expectEqual(eval(extractionSession, "solutionValues[solve[{x+y==3,x-y==1},{x,y}],{y,x}]"),
        std::string{"{{1, 2}}"}, "multiple solution selectors preserve the requested column order");
    tests.expectEqual(eval(extractionSession, "solutionValues[solve[{x+y==3,x-y==1},{x,y}]]"),
        std::string{"{{2, 1}}"}, "default multi-variable extraction uses solver variable order");
    tests.expectEqual(eval(extractionSession, "solutionValues[solve[(x-1)^2==0,x]]"),
        std::string{"{1}"}, "solution multiplicity does not create duplicate observations");
    tests.expectEqual(eval(extractionSession, "solutionValues[solve[x^2+1==0,x,Real]]"),
        std::string{"{}"}, "an empty solution set yields an empty value vector");
    const auto emptySolutionMatrix = extractionSession.evaluate("solutionValues[solve[x^2+1==0,x,Real],{x}]");
    tests.expect(emptySolutionMatrix.isArray()
        && emptySolutionMatrix.asArray().shape == std::vector<std::size_t>{0,1},
        "empty solution matrices preserve the selected column count");
    tests.expectEqual(eval(extractionSession, "dimensions[toNormal[ListPlot[solutionValues[solve[x^2==1,x]]]]]"),
        std::string{"{2, 2}"}, "finite solution values connect to ListPlot");
    tests.expectEqual(eval(extractionSession, "map[solutionValues,table[solve[x^2==i,x],{i,1,2}]]"),
        std::string{"{{1, -1}, {sqrt[2], -sqrt[2]}}"}, "table solution sets map to value rows");
    for (const std::string_view source : {
            "solutionValues[solve[a*x==1,x]]",
            "solutionValues[solve[0*x==0,x]]",
            "solutionValues[solve[erf[x]==1/2,x,Real]]",
            "solutionValues[solve[sin[x]==0,x,Real]]",
            "solutionValues[solve[{x+y==1},{x,y}]]"}) {
        const auto held = extractionSession.evaluate(source);
        tests.expect(extractionSession.builtinRegistry().isCallTo(held, evaluation::BuiltinId::SolutionValues),
            "conditional, universal, unresolved and parameterized solution extraction remains held");
        tests.expect(findDiagnostic(extractionSession, "solutionValues::notFinite") != nullptr,
            "unsafe solution value extraction emits a warning without dropping metadata");
    }
    static_cast<void>(extractionSession.evaluate("savedSolutions:=solve[x^2==1,x]"));
    static_cast<void>(extractionSession.evaluate("x:=9"));
    tests.expectEqual(eval(extractionSession, "solutionValues[savedSolutions,x]"), std::string{"{1, -1}"},
        "solution selector symbols remain held even when assigned in the session");
    tests.expectEqual(eval(extractionSession, "solutionValues[savedSolutions,{x}]"), std::string{"{{1}, {-1}}"},
        "brace selectors retain one-column matrix shape and held variable identities");

    tests.expectThrows<error::CalcError>([&] {
        static_cast<void>(extractionSession.evaluate("solutionValues[savedSolutions,{x,x}]"));
    }, "solution extraction rejects duplicate selectors");
    tests.expectThrows<error::CalcError>([&] {
        static_cast<void>(extractionSession.evaluate("solutionValues[savedSolutions,y]"));
    }, "solution extraction rejects foreign solver selectors");
    const auto cleanSolutions = extractionSession.evaluate("savedSolutions");
    const auto assumptions = mathematics::parseAssumptions(extractionSession.parseExpression("a != 0"),
        extractionSession.builtinRegistry(), extractionSession.mathRegistry());
    const auto conditioned = expression::Expr::solutionSet(
        cleanSolutions.asSolutionSet().withAdditionalConditions(assumptions));
    const std::vector<expression::Expr> conditionedArgs{conditioned};
    const auto retained = builtins::evaluateSolutionValues(conditionedArgs, extractionSession.builtinRegistry());
    tests.expect(extractionSession.builtinRegistry().isCallTo(retained, evaluation::BuiltinId::SolutionValues)
        && retained.asCall().arguments.front() == conditioned,
        "solution extraction retains outer set conditions inside its held result");
    evaluation::EvaluationLimits solutionLimits;
    solutionLimits.maxDenseArrayElements = 1;
    bool solutionLimited = false;
    {
        evaluation::EvaluationBudget budget{solutionLimits};
        evaluation::EvaluationBudgetScope scope{&budget};
        const std::vector<expression::Expr> cleanArgs{cleanSolutions};
        try { static_cast<void>(builtins::evaluateSolutionValues(cleanArgs, extractionSession.builtinRegistry())); }
        catch (const error::CalcError& failure) { solutionLimited = failure.type() == error::CalcErrorType::ResourceLimit; }
    }
    tests.expect(solutionLimited, "solution extraction arrays obey the shared allocation budget");
    tests.expectEqual(eval(extractionSession, "1+1"), std::string{"2"},
        "solution extraction errors restore the caller budget scope");
}

void runCalculusKnowledgeTests(TestRunner& tests) {
    runCalculusApplicationsTests(tests);
    runCalculusProofTests(tests);
    runCalculusLimitsTests(tests);
    runCalculusCompositionTests(tests);
    runCalculusPiecewiseDerivativesTests(tests);
    runCalculusRealDerivativesTests(tests);
    runIntegrationImproperTests(tests);
    runSolverFunctionsTests(tests);
    runCalculusHigherDerivativesTests(tests);
    runSolverAlgebraTests(tests);
}

} // namespace mmcal::tests
