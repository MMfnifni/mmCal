// calculus・knowledgeの回帰テスト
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

void runCalculusKnowledgeTests(TestRunner& tests) {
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

    // 保持引数の局所束縛と有限列frontendの合成を同じsessionで検証する。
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

    // 有限和と行列の評価結果をDへ接続し，添字の束縛と特異点を検証する。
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

    // 配列calculusは成功leafを保持し，未対応leafとassumptionsも独立に扱う。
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

    // 発散項を分ける前に，整数の極の漸化式による相殺を行う必要がある。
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
        std::string{"{x == root[{-2, 0, 1}, 1], x == root[{-2, 0, 1}, 2]}"},
        "algebraic Root fallback preserves distinct repeated-polynomial roots canonically");
    tests.expectEqual(eval(session, "solve[x^4+1==0,x,Real]"),
        std::string{"{}"},
        "Real Root isolation proves that a rational polynomial has no real roots");
    tests.expectEqual(eval(session, "solve[(x^2-2)*(x^2-3)==0,x,Real]"),
        std::string{"{x == root[{-3, 0, 1}, 1], x == root[{-2, 0, 1}, 1], x == root[{-2, 0, 1}, 2], x == root[{-3, 0, 1}, 2]}"},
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
    tests.expectEqual(eval(session, "solve[sin[a*x+b]==c,x,Real]"),
        std::string{"cases[{x == (2Pi k+asin[c]-b)/a where k in Integer if c in Real && c >= -1 && c <= 1 && a in Real && b in Real, x == (Pi+2Pi k-asin[c]-b)/a where k in Integer if c in Real && c >= -1 && c <= 1 && a in Real && b in Real} if a != 0; All if a == 0 && sin[b] == c; {} if a == 0 && sin[b] != c]"},
        "Solve separates a symbolic affine periodic slope from its constant degeneracies");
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

} // namespace mmcal::tests
