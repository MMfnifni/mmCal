// Regression tests for aggregate array elementary.
#include "aggregate_array_elementary_tests.hpp"
#include "builtins/aggregate.hpp"
#include "numeric/decimal_approximation.hpp"

#include "error/error_message.hpp"
#include "formatting/expr_formatter.hpp"
#include "kernel/kernel_session.hpp"
#include "test_framework.hpp"

#include <array>
#include <stdexcept>
#include <string>
#include <string_view>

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

void runAggregateArrayElementaryTests(TestRunner& tests) {
    kernel::KernelSession session;

    {
        kernel::KernelSession selection;
        static_cast<void>(selection.evaluate("s:=solve[x^2==1,x]"));
        static_cast<void>(selection.evaluate("x:=1"));
        tests.expectEqual(eval(selection, "at[s,x]"), std::string{"{1, -1}"},
            "column projection preserves an assigned solver name and branch order");
        tests.expectEqual(eval(selection, "at[s,0,x]"), std::string{"1"},
            "single binding extraction holds the assigned solver name");
        tests.expectEqual(eval(selection, "at[{{4,5},{6,7}},0,x]"), std::string{"5"},
            "a variable in an ordinary array index is evaluated");
        static_cast<void>(selection.evaluate("i:=1"));
        tests.expectEqual(eval(selection, "at[s,i]"), std::string{"{x == -1}"},
            "assigned symbols other than solver variables still select a branch by number");
        tests.expectEqual(eval(selection, "at[solve[y==2,y],y]"), std::string{"{2}"},
            "a single isolated solution remains a vector");
        tests.expectEqual(eval(selection, "at[solve[y^2+1==0,y,Real],y]"), std::string{"{}"},
            "an empty real solution set gives an empty vector");
        for (auto condition : {"at[solve[sin[y]==0,y,Real],y]", "at[solve[a*y==1,y],y]",
                               "at[solve[y==y,y,Real],y]"}) {
            tests.expect(selection.builtinRegistry().isCallTo(selection.evaluate(condition),
                evaluation::BuiltinId::ArrayGet), "at projection keeps unsafe extraction unevaluated");
        }
    }
    tests.expectEqual(eval(session, "map[mean,{{1,2},{3,4}},1]"), std::string{"{3/2, 7/2}"},
        "row mean recovery gives one exact mean per row");
    tests.expectEqual(eval(session, "map[mean,transpose[{{1,2},{3,4}}],1]"), std::string{"{2, 3}"},
        "column mean recovery groups the transposed rows");
    tests.expect(std::string{evalError(session, "mean[{{1,2},{3,4}}]").what()}.find("map[mean,A,1]")
        != std::string::npos, "matrix mean diagnostic includes a working row expression");
    for (auto source : {"mean[{1,\"missing\",3}]", "mean[{1,x==2}]", "sum[{1,True}]", "prod[2,\"text\"]",
                        "dot[{1,True},{3,4}]", "det[{{1,\"missing\"},{3,4}}]"}) {
        tests.expect(evalError(session, source).type() == error::CalcErrorType::Type,
            "explicitly non-arithmetic observations or coefficients are rejected");
    }
    tests.expect(std::string{evalError(session, "det[{{1,\"missing\"},{3,4}}]").what()}.find("{0,1}")
        != std::string::npos, "bad matrix cells identify both zero-based coordinates");
    tests.expectEqual(eval(session, "dot[{x,2},{1,3}]"), std::string{"x+6"},
        "symbolic matrix coefficients remain usable");
    tests.expect(std::string{evalError(session, "percentile[101,{1,2}]").what()}.find("[0, 100]")
        != std::string::npos, "percentile diagnostics report the caller's units");
    const auto mapDiagnostic = error::errorMessage(evalError(session, "map[at,{{1,2},{3}},1,{1}]"));
    tests.expect(mapDiagnostic.find("zero-based index {1}") != std::string::npos
        && mapDiagnostic.find("0..0") != std::string::npos, "map failures give the row and valid inner indices");
    const auto tableDiagnostic = error::errorMessage(evalError(session, "table[at[{4,5},i],{i,2}]"));
    tests.expect(tableDiagnostic.find("i=2") != std::string::npos
        && tableDiagnostic.find("0..1") != std::string::npos, "table failures give the bound iterator and valid range");

    // Aggregate functions prefer exact values.
    tests.expectEqual(eval(session, "sum[]"), std::string{"0"},
        "empty sum uses the additive identity");
    tests.expectEqual(eval(session, "prod[]"), std::string{"1"},
        "empty product uses the multiplicative identity");
    tests.expectEqual(eval(session, "sum[1,2,3]"), std::string{"6"},
        "scalar sum is exact");
    tests.expectEqual(eval(session, "sum[{1,2,3}]"), std::string{"6"},
        "a rank-1 array can be aggregated directly");
    tests.expectEqual(eval(session, "prod[{2,3,4}]"), std::string{"24"},
        "array product is exact");
    tests.expectEqual(eval(session, "mean[1,2,4]"), std::string{"7/3"},
        "mean preserves an exact rational result");
    tests.expectEqual(eval(session, "ave[1,2,4]"), std::string{"7/3"},
        "ave is an alias of mean");
    tests.expectEqual(eval(session, "min[3,1,2]"), std::string{"1"},
        "min compares exact real numbers");
    tests.expectEqual(eval(session, "max[3,1,2]"), std::string{"3"},
        "max compares exact real numbers");
    tests.expectEqual(eval(session, "min[x,3]"), std::string{"min[x, 3]"},
        "min stays symbolic when ordering cannot be proved");

    // Finite symbolic sums and products share table's held-argument local-iterator semantics.
    tests.expectEqual(eval(session, "fact[k]"), std::string{"k!"},
        "factorial holds a symbolic argument for hypergeometric summation");
    tests.expect(evalError(session, "fact[1/2]").type() == error::CalcErrorType::Type,
        "factorial still rejects a numeric non-integer argument");
    tests.expectEqual(eval(session, "sum[i^2,{i,1,5}]"), std::string{"55"},
        "finite polynomial sum closes exactly");
    tests.expectEqual(eval(session, "sum[i*2^i,{i,0,n}]"),
        std::string{"cases[2+(n-1)2^(n+1) if 0 <= n; 0]"},
        "Gosper summation closes a polynomial-times-geometric hypergeometric term");
    tests.expectEqual(eval(session, "sum[i*fact[i],{i,1,n}]"),
        std::string{"cases[(n+1)!-1 if 1 <= n; 0]"},
        "Gosper summation uses the held symbolic factorial quotient");
    tests.expectEqual(eval(session, "sum[(-1)^i*comb[n,i]/(i+1),{i,0,n}]"),
        std::string{"cases[1/(n+1) if 0 <= n; 0]"},
        "alternating binomial reciprocal family closes exactly");
    tests.expectEqual(eval(session, "sum[1/i-1/(i+1),{i,1,n}]"),
        std::string{"cases[1-1/(n+1) if 1 <= n; 0]"},
        "finite telescoping sum preserves symbolic empty-range semantics");
    tests.expectEqual(eval(session, "sum[1/(i(i+1)(i+2)),{i,1,n}]"),
        std::string{"cases[1/4-1/(2(1+n+(n+1)^2)) if 1 <= n; 0]"},
        "Abramov rational summation closes a three-factor telescoping denominator");
    tests.expectEqual(eval(session, "sum[(2i+1)/(i^2(i+1)^2),{i,1,n}]"),
        std::string{"cases[1-1/(n+1)^2 if 1 <= n; 0]"},
        "Abramov rational summation solves a repeated shifted denominator exactly");
    tests.expectEqual(eval(session,
        "sum[(-4i-4)/((i^2+1)*((i+2)^2+1)),{i,1,n}]"),
        std::string{"cases[(3+2(n+1)+2(n+1)^2)/(2+2(n+1)+3(n+1)^2+2(n+1)^3+(n+1)^4)-7/10 if 1 <= n; 0]"},
        "Abramov rational summation uses polynomial shift dispersion beyond affine factors");
    tests.expectEqual(eval(session, "sum[comb[n,i]*z^i,{i,0,n}]"),
        std::string{"cases[(z+1)^n if 0 <= n; 0]"},
        "finite binomial-power sum uses the exact binomial theorem");
    tests.expectEqual(eval(session, "sum[i+j,{{i,1,3},{j,1,2}}]"), std::string{"21"},
        "multiple sum iterators are nested with the left iterator outermost");
    tests.expectEqual(eval(session, "prod[i,{i,1,5}]"), std::string{"120"},
        "finite integer product closes exactly");
    tests.expectEqual(eval(session, "prod[2i+3,{i,1,n}]"),
        std::string{"cases[2^n risingfact[5/2, n] if 1 <= n; 1]"},
        "finite affine product reduces to a rising factorial");
    tests.expectEqual(eval(session, "prod[(i+1)/i,{i,1,n}]"),
        std::string{"cases[n+1 if 1 <= n; 1]"},
        "finite telescoping product closes exactly");
    tests.expectEqual(eval(session, "prod[i^2,{i,1,n}]"),
        std::string{"cases[n!^2 if 1 <= n; 1]"},
        "finite product distributes an exact integer power over the product");
    tests.expectEqual(eval(session, "prod[(i+1)*(i+2),{i,1,n}]"),
        std::string{"cases[risingfact[2, n]risingfact[3, n] if 1 <= n; 1]"},
        "finite product distributes multiplicative factors before affine reduction");
    tests.expectEqual(eval(session, "prod[i+j,{{i,1,2},{j,1,2}}]"), std::string{"72"},
        "multiple product iterators follow table's nesting order");
    tests.expectEqual(eval(session, "sum[i,{i,1,5,2}]"), std::string{"9"},
        "finite sum supports an exact non-unit step through explicit finite fallback");
    tests.expectEqual(eval(session, "prod[i,{i,1,5,2}]"), std::string{"15"},
        "finite product supports an exact non-unit step through explicit finite fallback");
    tests.expectEqual(eval(session, "sum[1,{i,5,3}]"), std::string{"0"},
        "empty finite sum returns the additive identity");
    tests.expectEqual(eval(session, "prod[7,{i,5,3}]"), std::string{"1"},
        "empty finite product returns the multiplicative identity");
    static_cast<void>(eval(session, "aggregateIteratorShadow:=99"));
    tests.expectEqual(eval(session, "sum[aggregateIteratorShadow,{aggregateIteratorShadow,1,4}]"),
        std::string{"10"}, "sum iterator locally shadows a session definition");
    tests.expectEqual(eval(session, "aggregateIteratorShadow"), std::string{"99"},
        "sum restores the shadowed session definition");

    // Exact sequence generation and explicit componentwise iteration.
    tests.expectEqual(eval(session, "range[5]"), std::string{"{1, 2, 3, 4, 5}"},
        "range[n] constructs an exact inclusive integer sequence");
    tests.expectEqual(eval(session, "range[0,1,1/3]"), std::string{"{0, 1/3, 2/3, 1}"},
        "range supports exact Rational steps without floating drift");
    tests.expectEqual(eval(session, "range[5,1,-2]"), std::string{"{5, 3, 1}"},
        "range supports descending exact sequences with an explicit negative step");
    tests.expectEqual(eval(session, "map[sin,{0,Pi/2,Pi}]"), std::string{"{0, 1, 0}"},
        "map applies a function explicitly to Array scalar leaves");
    static_cast<void>(eval(session, "mapSquare[x]:=x^2+1"));
    tests.expectEqual(eval(session, "map[mapSquare,{{1,2},{3,4}}]"),
        std::string{"{{2, 5}, {10, 17}}"},
        "map accepts user functions while preserving dense Array shape");
    tests.expectEqual(eval(session, "map[mapSquare,{{1,2},{3}}]"),
        std::string{"{{2, 5}, {10}}"},
        "map preserves ragged brace structure while visiting scalar leaves");
    // Check hierarchical map and finite-value iterator composition in sessions independent of the existing leaf-map tests.
    kernel::KernelSession collectionSession;
    tests.expectEqual(eval(collectionSession, "map[sum,{{1,2},{3,4}},1]"),
        std::string{"{3, 7}"}, "map selects matrix rows at level one");
    tests.expectEqual(eval(collectionSession, "map[sum,{{1,2},{3}},1]"),
        std::string{"{3, 3}"}, "map applies at an explicit ragged level");
    tests.expectEqual(eval(collectionSession, "map[sum,{1,2,3},0]"),
        std::string{"6"}, "map level zero applies to the whole container");
    tests.expectEqual(eval(collectionSession, "map[sum,{{1,2},{3,4}},2]"),
        std::string{"{{1, 2}, {3, 4}}"}, "map selects scalar entries at positive levels");
    tests.expectEqual(eval(collectionSession, "map[sum,{{1,2},{3,4}},10]"),
        std::string{"{{1, 2}, {3, 4}}"}, "map leaves branches shorter than the requested level unchanged");
    tests.expectEqual(eval(collectionSession, "map[dot,{{1,2},{3,4}},1,{{1,1}}]"),
        std::string{"{3, 7}"}, "map appends array arguments to row-wise calls");
    tests.expectEqual(eval(collectionSession, "map[transpose,{{{1,2},{3,4}},{{5,6},{7,8}}},1]"),
        std::string{"{{{1, 3}, {2, 4}}, {{5, 7}, {6, 8}}}"}, "map passes complete matrix blocks to the target function");
    tests.expectEqual(eval(collectionSession, "map[sum,transpose[{{1,2},{3,4}}],1]"),
        std::string{"{4, 6}"}, "map slices noncontiguous transposed storage correctly");
    tests.expectEqual(eval(collectionSession, "map[factorint,{2,6}]"),
        std::string{"{{{2, 1}}, {{2, 1}, {3, 1}}}"}, "map retains differently shaped function results as a general brace");
    tests.expectEqual(eval(collectionSession, "map[D,{x^2,x^3},{x}]"),
        std::string{"{2x, 3x^2}"}, "map extra arguments use the target held evaluation rules");
    tests.expectEqual(eval(collectionSession, "map[sum,reshape[{}, {2,0}],1]"),
        std::string{"{0, 0}"}, "map still visits empty rows when the selected level exists");
    tests.expectEqual(eval(collectionSession, "dimensions[map[sin,reshape[{}, {0,3}]]]"),
        std::string{"{0, 3}"}, "leaf mapping preserves hidden dimensions of empty arrays");
    tests.expectEqual(eval(collectionSession, "table[v^2,{v,{1,Pi,sqrt[2]}}]"),
        std::string{"{1, Pi^2, 2}"}, "table supports arbitrary exact scalar values");
    tests.expectEqual(eval(collectionSession, "table[v,{v,range[3]}]"),
        std::string{"{1, 2, 3}"}, "table evaluates a generated finite value list once");
    tests.expectEqual(eval(collectionSession, "table[at[p,0]+at[p,1],{p,{{1,2},{3,4}}}]"),
        std::string{"{3, 7}"}, "table iterates over dense first-axis array rows");
    tests.expectEqual(eval(collectionSession, "table[p,{p,{{1},{2,3}}}]"),
        std::string{"{{1}, {2, 3}}"}, "table iterates over ragged values without flattening them");
    tests.expectEqual(eval(collectionSession, "table[v^2,{v,{I,-I}}]"),
        std::string{"{-1, -1}"}, "finite value iterators accept complex exact values");
    tests.expectEqual(eval(collectionSession, "table[i+j,{{i,{1,3}},{j,range[i]}}]"),
        std::string{"{{2}, {4, 5, 6}}"}, "mixed value/range iterators preserve outer-to-inner dependent scopes");
    tests.expectEqual(eval(collectionSession, "table[log[0],{i,{}}]"),
        std::string{"{}"}, "empty value iterators never evaluate the body");
    tests.expectEqual(eval(collectionSession, "sum[i^2,{i,{1,3,5}}]"),
        std::string{"35"}, "finite value iterators compose with sum");
    tests.expectEqual(eval(collectionSession, "prod[i,{i,{2,3,5}}]"),
        std::string{"30"}, "finite value iterators compose with prod");
    tests.expectEqual(eval(collectionSession, "sum[log[0],{i,{}}]"),
        std::string{"0"}, "empty value sums preserve the identity without evaluating the body");
    tests.expectEqual(eval(collectionSession, "prod[log[0],{i,{}}]"),
        std::string{"1"}, "empty value products preserve the identity without evaluating the body");
    tests.expectEqual(eval(collectionSession, "D[table[x,{x,{x,2x}}],x]"),
        std::string{"{1, 2}"}, "value expressions read the outer binder while table bodies shadow it");
    static_cast<void>(eval(collectionSession, "scale[t,a]:=a t"));
    tests.expectEqual(eval(collectionSession, "map[scale,{1,2},{3}]"),
        std::string{"{3, 6}"}, "map appends extra arguments to delayed user functions");
    tests.expectEqual(eval(collectionSession, "map[solve,{x==1,x^2==4},{x,Real}]"),
        eval(collectionSession, "{solve[x==1,x,Real],solve[x^2==4,x,Real]}"),
        "map keeps solver variables and domains in held extra arguments");
    static_cast<void>(eval(collectionSession, "v:=99"));
    tests.expectEqual(eval(collectionSession, "table[D[x^v,x],{v,{1,2,3}}]"),
        std::string{"{1, 2x, 3x^2}"}, "value iterators pass local values into held calculus");
    tests.expectEqual(eval(collectionSession, "table[v,{v,{v,1}}]"),
        std::string{"{99, 1}"}, "value lists resolve the caller definition before the body scope");
    tests.expectEqual(eval(collectionSession, "v"), std::string{"99"},
        "value iterators restore the caller definition");
    tests.expect(evalError(collectionSession, "table[log[0],{v,{1,2}}]").type()
            == error::CalcErrorType::Domain,
        "value iterators propagate body diagnostics");
    tests.expectEqual(eval(collectionSession, "v"), std::string{"99"},
        "value iterator scopes unwind after failed evaluation");
    tests.expect(evalError(collectionSession, "map[sin,{1,2},-2]").type()
            == error::CalcErrorType::Domain, "map rejects unsupported negative levels");
    tests.expect(evalError(collectionSession, "map[sin,{1,2},1/2]").type()
            == error::CalcErrorType::Type, "map rejects nonintegral levels");
    tests.expect(evalError(collectionSession, "map[sin,{1,2},1,3]").type()
            == error::CalcErrorType::Type, "map requires a brace value for extra arguments");
    tests.expect(evalError(collectionSession, "map[sin,3]").type()
            == error::CalcErrorType::Type, "map retains the container input requirement");
    kernel::KernelSession snapshotSession;
    tests.expectEqual(eval(snapshotSession, "table[v,{v,{v,2v}}]"),
        std::string{"{v, 2v}"}, "symbolic iterator values remain caller-scope snapshots");
    tests.expectEqual(eval(snapshotSession, "table[v,{v,{\"a\",\"b\"}}]"),
        std::string{"{\"a\", \"b\"}"}, "finite iterators accept string values");
    tests.expectEqual(eval(snapshotSession, "table[sum[p],{p,transpose[{{1,2},{3,4}}]}]"),
        std::string{"{4, 6}"}, "value iteration respects noncontiguous first-axis slices");
    tests.expectEqual(eval(snapshotSession, "dimensions[map[sin,reshape[{}, {2,0,3}]]]"),
        std::string{"{2, 0, 3}"}, "leaf map preserves zero-sized inner axes and trailing shape");
    tests.expectEqual(eval(snapshotSession, "map[sum,reshape[{}, {0,3}],0]"),
        std::string{"0"}, "level zero map still applies to an empty whole value");
    static_cast<void>(eval(snapshotSession, "counter:=0"));
    tests.expectEqual(eval(snapshotSession,
        "table[counter:=counter+1,{v,{counter:=counter+1,counter:=counter+1}}]"),
        std::string{"{3, 4}"}, "finite values are evaluated once before all table bodies");
    tests.expectEqual(eval(snapshotSession, "counter"), std::string{"4"},
        "finite value generation does not repeat side effects");
    static_cast<void>(eval(snapshotSession, "x:=7"));
    tests.expectEqual(eval(snapshotSession, "map[D,{y^2},{x}]"),
        std::string{"{0}"}, "held map extras do not substitute a defined control variable");

    kernel::KernelSession valueBudgetSession;
    auto valueLimits = valueBudgetSession.evaluationLimits();
    valueLimits.maxDenseArrayElements = 20;
    valueBudgetSession.setEvaluationLimits(valueLimits);
    tests.expect(evalError(valueBudgetSession, "table[i,{i,range[30]}]").type()
            == error::CalcErrorType::ResourceLimit, "value iterators share the request allocation budget");
    tests.expectEqual(eval(valueBudgetSession, "table[i,{i,{1,2}}]"), std::string{"{1, 2}"},
        "failed value iteration does not corrupt a later request");


    tests.expectEqual(eval(session, "table[i^2,{i,5}]"), std::string{"{1, 4, 9, 16, 25}"},
        "table evaluates a held body over an exact local iterator");
    tests.expectEqual(eval(session, "table[i/2,{i,0,2,1/2}]"),
        std::string{"{0, 1/4, 1/2, 3/4, 1}"},
        "table supports exact Rational iterator ranges");
    tests.expectEqual(eval(session, "table[table[i+j,{j,2}],{i,2}]"),
        std::string{"{{2, 3}, {3, 4}}"},
        "nested table scopes iterator variables independently");
    tests.expectEqual(eval(session, "table[1/(i+j+1),{{i,4},{j,4}}]"),
        std::string{"{{1/3, 1/4, 1/5, 1/6}, {1/4, 1/5, 1/6, 1/7}, {1/5, 1/6, 1/7, 1/8}, {1/6, 1/7, 1/8, 1/9}}"},
        "table accepts a brace value of iterator specifications as nested iteration");
    static_cast<void>(eval(session, "i:=99"));
    tests.expectEqual(eval(session, "table[i,{i,3}]"), std::string{"{1, 2, 3}"},
        "table iterator scope shadows a global definition locally");
    tests.expectEqual(eval(session, "i"), std::string{"99"},
        "table restores the outer definition after iteration");

    tests.expect(evalError(session, "table[log[0],{i,3}]").type() == error::CalcErrorType::Domain,
        "table propagates body errors without swallowing the original diagnostic");
    tests.expectEqual(eval(session, "i"), std::string{"99"},
        "table unwinds its local iterator scope when the body throws");

    // Shared array-shape handling and exact vector/matrix helpers.
    tests.expectEqual(eval(session, "identity[2]"), std::string{"{{1, 0}, {0, 1}}"},
        "identity constructs an exact matrix");
    tests.expectEqual(eval(session, "zeros[2,3]"), std::string{"{{0, 0, 0}, {0, 0, 0}}"},
        "zeros constructs the requested rectangular matrix");
    tests.expectEqual(eval(session, "mget[{{1,2},{3,4}},0,1]"), std::string{"2"},
        "mget uses zero-based row and column indices");
    tests.expectEqual(eval(session, "trace[{{1,2},{3,4}}]"), std::string{"5"},
        "trace is exact");
    tests.expectEqual(eval(session, "mtrace[{{1,2},{3,4}}]"), std::string{"5"},
        "legacy mtrace aliases trace");
    tests.expectEqual(eval(session, "rows[{{1,2},{3,4}}]"), std::string{"2"},
        "rows reports matrix shape");
    tests.expectEqual(eval(session, "cols[{{1,2},{3,4}}]"), std::string{"2"},
        "cols reports matrix shape");
    tests.expectEqual(eval(session, "diag[{{1,2,3},{4,5,6}}]"), std::string{"{1, 5}"},
        "diag supports rectangular matrices");
    tests.expectEqual(eval(session, "dimensions[{{1,2,3},{4,5,6}}]"),
        std::string{"{2, 3}"}, "dimensions exposes the stored shape");
    tests.expectEqual(eval(session, "arrayRank[{{1,2},{3,4}}]"), std::string{"2"},
        "arrayRank is distinct from matrixRank");
    tests.expectEqual(eval(session, "at[{{1,2},{3,4}},1,0]"), std::string{"3"},
        "at uses zero-based multi-dimensional indices");
    tests.expectEqual(eval(session, "at[{{1,2},{3,4}},1]"), std::string{"{3, 4}"},
        "at supports row-major prefix slicing for higher-level Array results");
    tests.expectEqual(eval(session, "reshape[{1,2,3,4},{2,2}]"),
        std::string{"{{1, 2}, {3, 4}}"}, "reshape preserves row-major element order");
    tests.expectEqual(eval(session, "dimensions[zeros[0,3]]"), std::string{"{0, 3}"},
        "zero-length leading dimensions preserve their trailing shape");
    tests.expectEqual(eval(session, "zeros[0,3]"), std::string{"reshape[{}, {0, 3}]"},
        "formatter preserves zero-length matrix shape through reshape");
    tests.expectEqual(eval(session, "reshape[{}, {0,3}]"),
        std::string{"reshape[{}, {0, 3}]"}, "zero-length reshape is round-trip stable");
    static_cast<void>(eval(session, "arrayPair[x]:={x,x+1}"));
    tests.expectEqual(eval(session, "{arrayPair[1],arrayPair[3]}"),
        std::string{"{{1, 2}, {3, 4}}"},
        "evaluated nested arrays are flattened into one rectangular Array");
    tests.expectEqual(eval(session, "{identity[1],2}"), std::string{"{{{1}}, 2}"},
        "evaluated braces retain mixed scalar and array values");
    tests.expectEqual(eval(session, "{identity[1],identity[2]}"), std::string{"{{{1}}, {{1, 0}, {0, 1}}}"},
        "evaluated braces retain inconsistent child shapes as a general brace");
    tests.expectEqual(eval(session, "{{1,2},{3,4}}+{{5,6},{7,8}}"),
        std::string{"{{6, 8}, {10, 12}}"}, "same-shape Array addition is elementwise");
    tests.expectEqual(eval(session, "2*{{1,2},{3,4}}"),
        std::string{"{{2, 4}, {6, 8}}"}, "Array multiplication accepts scalar factors only");
    tests.expect(evalError(session, "{{1,2},{3,4}}*{{5,6},{7,8}}").type()
            == error::CalcErrorType::Type,
        "Array-by-Array multiplication requires explicit dot");
    tests.expectEqual(eval(session, "dot[{1,2},{3,4}]"), std::string{"11"},
        "vector dot product is exact");
    tests.expectEqual(eval(session, "cross[{1,0,0},{0,1,0}]"), std::string{"{0, 0, 1}"},
        "3D cross product is exact");
    const auto crossDimensionError = evalError(session, "cross[{1,2},{3,4}]");
    tests.expect(crossDimensionError.type() == error::CalcErrorType::Domain
        && std::string{crossDimensionError.what()} == "cross requires two 3D vectors",
        "cross diagnostics use the canonical public function name");
    tests.expect(evalError(session, "vcross[{1,0,0},{0,1,0}]").type() == error::CalcErrorType::Name,
        "removed legacy vector names are no longer registered");
    tests.expectEqual(eval(session, "norm[{3,4}]"), std::string{"5"},
        "real vector norm preserves exact square roots");
    tests.expectEqual(eval(session, "normalize[{3,4}]"), std::string{"{3/5, 4/5}"},
        "vector normalization preserves exact rationals");
    tests.expectEqual(eval(session, "projection[{1,2},{0,1}]"), std::string{"{0, 2}"},
        "vector projection is exact");
    tests.expectEqual(eval(session, "vectorAngle[{1,0},{0,1}]"), std::string{"Pi/2"},
        "vector angle follows the default Radian semantics");
    tests.expectEqual(eval(session, "reflectNormal[{1,1},{0,1}]"), std::string{"{1, -1}"},
        "reflection about a normal vector is exact");
    tests.expectEqual(eval(session, "reflectAxis[{1,1},{0,1}]"), std::string{"{-1, 1}"},
        "reflection about an axis vector is exact");
    tests.expectEqual(eval(session, "{1,2}/2"), std::string{"{1/2, 1}"},
        "Array division supports scalar scaling without introducing elementwise Array division");
    tests.expectEqual(eval(session, "{0,1}/0"),
        std::string{"{Indeterminate, ComplexInfinity}"},
        "Array division by exact zero preserves scalar exceptional semantics per component");
    tests.expectEqual(eval(session, "{0,0}/0"),
        std::string{"{Indeterminate, Indeterminate}"},
        "zero Array components divided by exact zero remain indeterminate componentwise");
    tests.expect(evalError(session, "2/{1,2}").type() == error::CalcErrorType::Type,
        "scalar-by-Array division remains undefined");
    tests.expectEqual(eval(session, "inner[{1,I},{1,I}]"), std::string{"2"},
        "inner is Hermitian and conjugates its first vector argument");
    tests.expectEqual(eval(session, "outer[{1,2},{3,4,5}]"),
        std::string{"{{3, 4, 5}, {6, 8, 10}}"},
        "outer constructs the bilinear rank-one matrix exactly");
    tests.expectEqual(eval(session, "distance[{1,I},{2,0}]"), std::string{"sqrt[2]"},
        "distance routes vector distance through the Hermitian norm");
    tests.expectEqual(eval(session, "projection[{1,I},{1,0}]"), std::string{"{1, 0}"},
        "projection uses the Hermitian projection convention for complex vectors");
    tests.expectEqual(eval(session, "manhattanDistance[{1,I},{2,0}]"), std::string{"2"},
        "Manhattan distance extends naturally to complex components through abs");
    tests.expectEqual(eval(session, "rejection[{1,I},{1,0}]"), std::string{"{0, I}"},
        "rejection returns the Hermitian-orthogonal complement of a projection");
    const auto rejectionZeroDirection = evalError(session, "rejection[{1,2},{0,0}]");
    tests.expect(rejectionZeroDirection.type() == error::CalcErrorType::Domain
        && std::string{rejectionZeroDirection.what()} == "rejection requires a nonzero direction vector",
        "rejection reports its own public function name for a zero direction");
    const auto reflectNormalZeroDirection = evalError(session, "reflectNormal[{1,2},{0,0}]");
    tests.expect(reflectNormalZeroDirection.type() == error::CalcErrorType::Domain
        && std::string{reflectNormalZeroDirection.what()} == "reflectNormal requires a nonzero direction vector",
        "reflectNormal reports its own public function name for a zero normal");
    const auto reflectAxisZeroDirection = evalError(session, "reflectAxis[{1,2},{0,0}]");
    tests.expect(reflectAxisZeroDirection.type() == error::CalcErrorType::Domain
        && std::string{reflectAxisZeroDirection.what()} == "reflectAxis requires a nonzero direction vector",
        "reflectAxis reports its own public function name for a zero axis");
    tests.expectEqual(eval(session, "orthogonalQ[{{1,0},{0,I}}]"), std::string{"True"},
        "orthogonalQ uses the Hermitian inner product between matrix rows");
    tests.expectEqual(eval(session, "orthonormalQ[{{1,0},{0,I}}]"), std::string{"True"},
        "orthonormalQ also verifies unit Hermitian row norms");
    tests.expectEqual(eval(session, "linearIndependentQ[{{1,2},{2,4}}]"), std::string{"False"},
        "linearIndependentQ detects exact row dependence");
    tests.expectEqual(eval(session, "linearIndependentQ[{{1,2},{2,5}}]"), std::string{"True"},
        "linearIndependentQ certifies exact row independence");
    tests.expectEqual(eval(session, "gramSchmidt[{{1,1},{1,-1}}]"),
        std::string{"{{sqrt[2]/2, sqrt[2]/2}, {sqrt[2]/2, -sqrt[2]/2}}"},
        "gramSchmidt returns an exact Hermitian-orthonormal row basis");
    tests.expectEqual(eval(session, "gramSchmidt[{{1,0},{2,0},{0,1}}]"),
        std::string{"{{1, 0}, {0, 1}}"},
        "gramSchmidt drops provably dependent input rows");
    tests.expectEqual(eval(session, "gramSchmidt[{{1,2,3},{2,0,1},{0,1,0}}]"),
        std::string{"{{sqrt[14]/14, sqrt[14]/7, 3sqrt[14]/14}, {23/(3sqrt[70]), -5/(3sqrt[70]/2), -1/(3sqrt[70])}, {2/(3sqrt[5]), 5/(3sqrt[5]), -4/(3sqrt[5])}}"},
        "gramSchmidt keeps exact full-rank three-dimensional inputs evaluable");

    tests.expectEqual(eval(session, "grad[x^2+y^2+z^2,{x,y,z}]"),
        std::string{"{2x, 2y, 2z}"},
        "grad computes a Cartesian gradient over explicit coordinate symbols");
    tests.expectEqual(eval(session, "divergence[{x^2,y^2,z^2},{x,y,z}]"),
        std::string{"2x+2y+2z"},
        "divergence contracts field components with matching Cartesian partial derivatives");
    tests.expectEqual(eval(session, "curl[{y*z,z*x,x*y},{x,y,z}]"),
        std::string{"{0, 0, 0}"},
        "curl computes the exact three-dimensional Cartesian rotation");
    tests.expectEqual(eval(session, "laplacian[x^2+y^2+z^2,{x,y,z}]"), std::string{"6"},
        "laplacian sums exact second Cartesian partial derivatives");
    tests.expectEqual(eval(session, "jacobian[{x*y,sin[z]},{x,y,z}]"),
        std::string{"{{y, x, 0}, {0, 0, cos[z]}}"},
        "jacobian returns one derivative row per vector-field component");
    tests.expectEqual(eval(session, "hessian[x^2+x*y+y^2,{x,y}]"),
        std::string{"{{2, 1}, {1, 2}}"},
        "hessian returns the exact square second-derivative matrix");
    tests.expectEqual(eval(session, "divergence[grad[x^2+y^2+z^2,{x,y,z}],{x,y,z}]"),
        std::string{"6"},
        "vector-calculus operators materialize nested held operators without evaluating coordinates");
    tests.expectEqual(eval(session, "curl[grad[x*y*z,{x,y,z}],{x,y,z}]"),
        std::string{"{0, 0, 0}"},
        "curl of an exact gradient reduces to zero");
    tests.expectEqual(eval(session, "curl[{-y,x},{x,y}]"), std::string{"2"},
        "curl returns the scalar rotation for a two-dimensional Cartesian field");
    tests.expectEqual(eval(session, "laplacian[{x^2,y^2},{x,y}]"), std::string{"{2, 2}"},
        "laplacian applies the scalar Cartesian operator componentwise to vector fields");
    tests.expectEqual(eval(session, "directionalDerivative[x^2+y^2,{1,2},{x,y}]"),
        std::string{"2x+4y"},
        "directionalDerivative contracts a direction with the Cartesian gradient");
    tests.expectEqual(eval(session,
        "vectorAngle[{x,0},{1,0},{element[x,Real],x>0}]"), std::string{"0"},
        "vectorAngle accepts explicit assumptions for symbolic real vectors");
    tests.expect(evalError(session, "grad[x^2,{x,x}]").type() == error::CalcErrorType::Domain,
        "vector-calculus coordinate lists require distinct symbols");

    // Preserve stable elementary and cardinal functions explicitly through certified evaluation.
    tests.expectEqual(eval(session, "expm1[0]"), std::string{"0"},
        "expm1 has an exact zero value");
    tests.expectEqual(eval(session, "log1p[0]"), std::string{"0"},
        "log1p has an exact zero value");
    tests.expectEqual(eval(session, "sinc[0]"), std::string{"1"},
        "sinc fills its removable singularity exactly");
    tests.expectEqual(eval(session, "cosc[0]"), std::string{"0"},
        "cosc fills its removable singularity exactly");
    tests.expectEqual(eval(session, "tanc[0]"), std::string{"1"},
        "tanc fills its removable singularity exactly");
    tests.expectEqual(eval(session, "sinhc[0]"), std::string{"1"},
        "sinhc fills its removable singularity exactly");
    tests.expectEqual(eval(session, "tanhc[0]"), std::string{"1"},
        "tanhc fills its removable singularity exactly");
    tests.expectEqual(eval(session, "expc[0]"), std::string{"1"},
        "expc fills its removable singularity exactly");
    tests.expectEqual(eval(session, "sinc[N[0,5]]"), std::string{"1.0"},
        "sinc certifies a finite-precision interval across its removable singularity");
    tests.expectEqual(eval(session, "cosc[N[0,5]]"), std::string{"0.0"},
        "cosc certifies a finite-precision interval across its removable singularity");
    tests.expectEqual(eval(session, "tanc[N[0,5]]"), std::string{"1.0"},
        "tanc certifies a finite-precision interval across its removable singularity");
    tests.expectEqual(eval(session, "sinhc[N[0,5]]"), std::string{"1.0"},
        "sinhc certifies a finite-precision interval across its removable singularity");
    tests.expectEqual(eval(session, "tanhc[N[0,5]]"), std::string{"1.0"},
        "tanhc certifies a finite-precision interval across its removable singularity");
    tests.expectEqual(eval(session, "expc[N[0,5]]"), std::string{"1.0"},
        "expc certifies a finite-precision interval across its removable singularity");
    tests.expectEqual(eval(session, "sinc[Pi/2]"), std::string{"2/Pi"},
        "sinc reduces exact special angles without approximation");
    tests.expectEqual(eval(session, "tanc[Pi/4]"), std::string{"4/Pi"},
        "tanc preserves an exact special-angle result");
    tests.expect(evalError(session, "tanc[Pi/2]").type() == error::CalcErrorType::Domain,
        "tanc detects an exact tangent pole before numerical evaluation");
    tests.expectEqual(eval(session, "N[sinc[Pi/2],20]"),
        std::string{"0.63661977236758134308"},
        "sinc uses the default Radian argument");
    tests.expectEqual(eval(session, "N[sinc[90 Deg],20]"),
        std::string{"0.63661977236758134308"},
        "sinc explicit Degree input is radian-normalized consistently");
    tests.expectEqual(eval(session, "N[cosc[Pi/3],20]"),
        std::string{"0.47746482927568600731"},
        "cosc is certified without early floating conversion");
    tests.expectEqual(eval(session, "N[tanc[Pi/4],20]"),
        std::string{"1.2732395447351626862"},
        "tanc has certified pole-aware evaluation");
    tests.expectEqual(eval(session, "D[sinc[x],x]"),
        std::string{"cases[(x cos[x]-sin[x])/x^2 if x != 0; 0 if x == 0]"},
        "sinc derivative preserves the removable singularity at zero");
    tests.expectEqual(eval(session, "D[cosc[x],x]"),
        std::string{"cases[(-1+x sin[x]+cos[x])/x^2 if x != 0; 1/2 if x == 0]"},
        "cosc derivative uses its exact one-half limit at zero");
    tests.expectEqual(eval(session, "D[tanc[x],x]"),
        std::string{"cases[(x sec[x]^2-tan[x])/x^2 if x != 0; 0 if x == 0]"},
        "tanc derivative preserves the removable singularity at zero");
    tests.expectEqual(eval(session, "D[sinhc[x],x]"),
        std::string{"cases[(x cosh[x]-sinh[x])/x^2 if x != 0; 0 if x == 0]"},
        "sinhc derivative preserves the removable singularity at zero");
    tests.expectEqual(eval(session, "D[tanhc[x],x]"),
        std::string{"cases[(x sech[x]^2-tanh[x])/x^2 if x != 0; 0 if x == 0]"},
        "tanhc derivative preserves the removable singularity at zero");
    tests.expectEqual(eval(session, "D[expc[x],x]"),
        std::string{"cases[(1+x exp[x]-exp[x])/x^2 if x != 0; 1/2 if x == 0]"},
        "expc derivative uses its exact one-half limit at zero");
    tests.expectEqual(eval(session, "N[expm1[1/10^30],50]"),
        std::string{"0.00000000000000000000000000000100000000000000000000000000000050"},
        "expm1 survives severe cancellation by precision refinement");
    tests.expectEqual(eval(session, "N[log1p[1/10^30],50]"),
        std::string{"0.00000000000000000000000000000099999999999999999999999999999950"},
        "log1p survives severe cancellation by precision refinement");
    tests.expect(evalError(session, "log1p[-1]").type() == error::CalcErrorType::Domain,
        "log1p rejects its exact branch singularity");
    tests.expectEqual(eval(session, "solve[log1p[y]*x+1==0,x]"),
        std::string{"cases[{x == -1/log1p[y]} if log1p[y] != 0; {} if log1p[y] == 0] if y != -1"},
        "Solver receives log1p definedness from MathRegistry");

    // Angle migration and generalized postfix syntax.
    tests.expectEqual(eval(session, "sin[Pi/6]"), std::string{"1/2"},
        "Angle semantics: Radian is the session default");
    tests.expectEqual(eval(session, "sin[Pi/6 Rad]"), std::string{"1/2"},
        "Angle semantics: a suffix can apply to a compound expression");
    tests.expectEqual(eval(session, "sin[30 Deg]"), std::string{"1/2"},
        "Angle semantics: Degree remains explicitly selectable");
    tests.expectEqual(eval(session, "sin[100 Grad]"), std::string{"1"},
        "Angle semantics: Gradian remains explicitly selectable");

    kernel::KernelSession degreeSession;
    degreeSession.setDefaultAngleUnit(mathematics::AngleUnit::Degree);
    tests.expectEqual(eval(degreeSession, "sin[30]"), std::string{"1/2"},
        "Angle semantics: a session can still select Degree as its default");
    kernel::KernelSession gradianSession;
    gradianSession.setDefaultAngleUnit(mathematics::AngleUnit::Gradian);
    tests.expectEqual(eval(gradianSession, "sin[100]"), std::string{"1"},
        "Angle semantics: a session can still select Gradian as its default");
    tests.expectEqual(eval(session, "min[table[sqrt[i],{i,2,4}]]"), std::string{"sqrt[2]"},
        "min connects generated exact algebraic observations to the common comparison proof");
    tests.expectEqual(eval(session, "max[table[-sqrt[i],{i,2,4}]]"), std::string{"-sqrt[2]"},
        "max uses exact negative algebraic order");
    tests.expectEqual(eval(session, "min[{Pi,4,sqrt[2]}]"), std::string{"sqrt[2]"},
        "mixed rational algebraic and transcendental observations have proved extrema");
    tests.expectEqual(eval(session, "min[{root[{-2,0,0,1},1],2}]==root[{-2,0,0,1},1]"), std::string{"True"},
        "min retains an exact root certificate instead of displaying a decimal approximation");
    tests.expectEqual(eval(session, "Pi<4"), std::string{"True"},
        "ordinary comparison and statistics share the same real constant proof");
    tests.expectEqual(eval(session, "Pi<=3"), std::string{"False"},
        "shared comparison proves the negative weak-order result");
    tests.expectEqual(eval(session, "sin[1]<1"), std::string{"True"},
        "ordinary comparison uses bounded certified enclosures of exact real calls");
    tests.expectEqual(eval(session, "map[min,table[{sqrt[i],-sqrt[i]},{i,1,3}],1]"),
        std::string{"{-1, -sqrt[2], -sqrt[3]}"}, "row map connects table to algebraic min");
    const auto sourceApproximation = session.evaluate("N[sqrt[2],8]");
    const auto selectedApproximation = session.evaluate("min[{N[sqrt[2],8],2}]");
    tests.expect(selectedApproximation.isDecimalApproximation() && selectedApproximation == sourceApproximation,
        "min selects the original approximation with both enclosures and requested precision intact");
    const auto heldMinimum = session.evaluate("min[{N[1,2],N[1001/1000,2]}]");
    tests.expect(session.builtinRegistry().isCallTo(heldMinimum, evaluation::BuiltinId::Min)
        && heldMinimum.asCall().arguments.size() == 1 && heldMinimum.asCall().arguments[0].isArray(),
        "an unproved extremum preserves the original vector call rather than dropping its shape");
    bool warned = false;
    for (const auto& diagnostic : session.diagnostics())
        warned = warned || diagnostic.code == "statistics::unproved";
    tests.expect(warned, "unproved extrema emit the shared explicit warning");
    tests.expectEqual(eval(session, "min[{N[1,2],N[1001/1000,2],0}]"), std::string{"0"},
        "overlap between nonminimal inputs does not prevent a globally proved minimum");
    tests.expectEqual(eval(session, "max[{N[1,2],N[1001/1000,2],3}]"), std::string{"3"},
        "overlap between nonmaximal inputs does not prevent a globally proved maximum");
    const auto notOrdered = session.evaluate("N[1,2]<N[1001/1000,2]");
    tests.expect(session.builtinRegistry().isCallTo(notOrdered, evaluation::BuiltinId::Less),
        "shared comparisons do not order overlapping input information by displayed digits");
    tests.expect(evalError(session, "min[{I,1}]").type() == error::CalcErrorType::Type,
        "known complex extrema are rejected without projecting real parts");
    tests.expectEqual(eval(session, "mean[{I,-I}]"), std::string{"0"},
        "mean retains its arithmetic complex-value contract");
    tests.expectEqual(eval(session, "sum[{{1,2},{3,4}}]"), std::string{"10"},
        "sum explicitly retains dense all-element reduction");
    tests.expectEqual(eval(session, "prod[{{1,2},{3,4}}]"), std::string{"24"},
        "prod explicitly retains dense all-element reduction");
    tests.expectEqual(eval(session, "map[mean,{{1,3},{2,4}},1]"), std::string{"{2, 3}"},
        "mean row reduction is explicit and preserves the row axis");
    tests.expectEqual(eval(session, "map[mean,transpose[{{1,2},{3,4}}],1]"), std::string{"{2, 3}"},
        "column statistics operate on transposed first-axis views");
    tests.expectEqual(eval(session, "mean[reshape[{{1,2},{3,4}},{4}]]"), std::string{"5/2"},
        "an explicit flatten preserves the former all-element mean result");
    tests.expectEqual(eval(session, "var[reshape[{{1,2},{3,4}},{4}]]"), std::string{"5/4"},
        "variance shares the explicit flattened observation vector");
    for (const std::string_view source : {
            "mean[{{1,2},{3,4}}]", "min[{{1,2},{3,4}}]", "max[{{1,2},{3,4}}]",
            "var[{{1,2},{3,4}}]", "median[{{1,2},{3,4}}]", "mode[{{1,2},{3,4}}]",
            "quantile[1/2,{{1,2},{3,4}}]", "cov[{{1,2},{3,4}},{{1,2},{3,4}}]",
            "sum[{{1,2},{3}}]", "prod[{{1,2},{3}}]", "mean[{{1,2},{3}}]",
            "min[{1,2},3]", "var[{1,2},3]", "mean[{1,2},3]"})
        tests.expect(evalError(session, source).type() == error::CalcErrorType::Type,
            "shared shape validation rejects implicit matrix/ragged/mixed observations");
    for (const std::string_view source : {"mean[{}]", "min[{}]", "max[{}]", "var[{}]", "median[{}]"})
        tests.expect(evalError(session, source).type() == error::CalcErrorType::Domain,
            "empty observation vectors consistently reject undefined reductions");
    tests.expectEqual(eval(session, "sum[zeros[0,3]]"), std::string{"0"},
        "empty dense matrices retain the sum identity");
    tests.expectEqual(eval(session, "prod[zeros[0,3]]"), std::string{"1"},
        "empty dense matrices retain the product identity");
    tests.expectEqual(eval(session, "dimensions[map[mean,zeros[0,3],1]]"), std::string{"{0, 3}"},
        "an empty map retains its input shape when no mapped element can establish the output shape");
    tests.expectEqual(eval(session, "mean[1,2,3]"), std::string{"2"},
        "shape errors restore the session for subsequent scalar observations");

    const auto verifiedA = expression::Expr{numeric::DecimalApproximation::fromVerifiedValueSignificant(
        numeric::RealNumber{numeric::BigInt{1}}, 8)};
    const auto verifiedB = expression::Expr{numeric::DecimalApproximation::fromVerifiedValueSignificant(
        numeric::RealNumber{numeric::BigInt{2}}, 8)};
    const std::array<expression::Expr,2> candidates{verifiedA,verifiedB};
    const auto verifiedMinimum = builtins::evaluateMin(candidates,
        session.builtinRegistry(),session.mathRegistry(),session.angleSemantics());
    tests.expect(session.builtinRegistry().isCallTo(verifiedMinimum,evaluation::BuiltinId::Min),
        "verified candidates never establish an order through nonrigorous bounds");

    // Literal, generated, and saved results share the same dense-array and general-brace conventions.
    {
        kernel::KernelSession shapes;
        tests.expectEqual(eval(shapes, "{range[0],range[2]}"), std::string{"{{}, {1, 2}}"},
            "shape composition: {range[0],range[2]}");
        tests.expectEqual(eval(shapes, "{range[1],range[2]}"), std::string{"{{1}, {1, 2}}"},
            "shape composition: {range[1],range[2]}");
        tests.expectEqual(eval(shapes, "{7,zeros[0,3]}"), std::string{"{7, reshape[{}, {0, 3}]}"},
            "shape composition: {7,zeros[0,3]}");
        tests.expectEqual(eval(shapes, "dimensions[{zeros[0,3],zeros[0,3]}]"), std::string{"{2, 0, 3}"},
            "shape composition: dimensions[{zeros[0,3],zeros[0,3]}]");
        tests.expectEqual(eval(shapes, "dimensions[{zeros[0,3],zeros[0,4]}]"), std::string{"{2, 0}"},
            "shape composition: dimensions[{zeros[0,3],zeros[0,4]}]");
        tests.expectEqual(eval(shapes, "arrayRank[{zeros[0,3],zeros[0,4]}]"), std::string{"2"},
            "shape composition: arrayRank[{zeros[0,3],zeros[0,4]}]");
        tests.expectEqual(eval(shapes, "dimensions[{{{1},{2}},{{3,4},{5,6}}}]"), std::string{"{2, 2}"},
            "shape composition: dimensions[{{{1},{2}},{{3,4},{5,6}}}]");
        tests.expectEqual(eval(shapes, "arrayRank[{{{1},{2}},{{3,4},{5,6}}}]"), std::string{"2"},
            "shape composition: arrayRank[{{{1},{2}},{{3,4},{5,6}}}]");
        tests.expectEqual(eval(shapes, "dimensions[{{{1},{2}},3}]"), std::string{"{2}"},
            "shape composition: dimensions[{{{1},{2}},3}]");
        tests.expectEqual(eval(shapes, "at[{{{1},{2}},{{3,4},{5,6}}},1,1,0]"), std::string{"5"},
            "shape composition: at[{{{1},{2}},{{3,4},{5,6}}},1,1,0]");
        tests.expectEqual(eval(shapes, "{{range[1],range[2]},{3,4}}"), std::string{"{{{1}, {1, 2}}, {3, 4}}"},
            "shape composition: {{range[1],range[2]},{3,4}}");
        tests.expectEqual(eval(shapes, "{{range[0],range[0]},{range[1],range[2]}}"), std::string{"{{{}, {}}, {{1}, {1, 2}}}"},
            "shape composition: {{range[0],range[0]},{range[1],range[2]}}");
        tests.expectEqual(eval(shapes, "transpose[{range[1],range[2]}]"), std::string{"transpose[{{1}, {1, 2}}]"},
            "shape composition: transpose[{range[1],range[2]}]");
        tests.expectEqual(eval(shapes, "map[length,{range[0],range[2]},1]"), std::string{"{0, 2}"},
            "shape composition: map[length,{range[0],range[2]},1]");
        tests.expectEqual(eval(shapes, "map[length,{factorint[2],factorint[6]},1]"), std::string{"{1, 2}"},
            "shape composition: map[length,{factorint[2],factorint[6]},1]");
        tests.expectEqual(eval(shapes, "dimensions[map[sin,reshape[{}, {2,0,3}]]]"), std::string{"{2, 0, 3}"},
            "shape composition: dimensions[map[sin,reshape[{}, {2,0,3}]]]");
        tests.expectEqual(eval(shapes, "map[length,reshape[{}, {2,0,3}],1]"), std::string{"{0, 0}"},
            "shape composition: map[length,reshape[{}, {2,0,3}],1]");
        tests.expectEqual(eval(shapes, "dimensions[map[length,reshape[{}, {2,0,3}],2]]"), std::string{"{2, 0, 3}"},
            "shape composition: dimensions[map[length,reshape[{}, {2,0,3}],2]]");
        tests.expectEqual(eval(shapes, "dimensions[map[length,zeros[0,3],1]]"), std::string{"{0, 3}"},
            "shape composition: dimensions[map[length,zeros[0,3],1]]");
        tests.expectEqual(eval(shapes, "map[length,zeros[0,3],0]"), std::string{"0"},
            "shape composition: map[length,zeros[0,3],0]");
        tests.expectEqual(eval(shapes, "dimensions[table[zeros[0,3],{i,2}]]"), std::string{"{2, 0, 3}"},
            "shape composition: dimensions[table[zeros[0,3],{i,2}]]");
        tests.expectEqual(eval(shapes, "dimensions[table[table[log[0],{j,0}],{i,2}]]"), std::string{"{2, 0}"},
            "shape composition: dimensions[table[table[log[0],{j,0}],{i,2}]]");
        tests.expectEqual(eval(shapes, "table[log[0],{{i,0},{j,log[0]}}]"), std::string{"{}"},
            "shape composition: table[log[0],{{i,0},{j,log[0]}}]");
        tests.expectEqual(eval(shapes, "dimensions[table[zeros[0,3],{i,0}]]"), std::string{"{0}"},
            "shape composition: dimensions[table[zeros[0,3],{i,0}]]");
        tests.expectEqual(eval(shapes, "D[{range[1],range[2]},x]"), std::string{"{{0}, {0, 0}}"},
            "shape composition: D[{range[1],range[2]},x]");
        tests.expectEqual(eval(shapes, "integrate[{table[i*x,{i,1}],table[i*x,{i,2}]},x]"), std::string{"{{x^2/2}, {x^2/2, x^2}}"},
            "shape composition: integrate[{table[i*x,{i,1}],table[i*x,{i,2}]},x]");
        tests.expectEqual(eval(shapes, "{seriesCoefficients[series[x,{x,0,1}]],seriesCoefficients[series[x,{x,0,2}]]}"), std::string{"{{0, 1}, {0, 1, 0}}"},
            "shape composition: {seriesCoefficients[series[x,{x,0,1}]],seriesCoefficients[series[x,{x,0,2}]]}");
        tests.expectEqual(eval(shapes, "{solutionValues[solve[x==1,x]],solutionValues[solve[x^2==4,x]]}"), std::string{"{{1}, {2, -2}}"},
            "shape composition: {solutionValues[solve[x==1,x]],solutionValues[solve[x^2==4,x]]}");
        tests.expectEqual(eval(shapes, "N[{range[1],range[2]},8]"), std::string{"{{1}, {1, 2}}"},
            "shape composition: N[{range[1],range[2]},8]");
        tests.expectEqual(eval(shapes, "dimensions[transpose[zeros[0,3]]]"), std::string{"{3, 0}"},
            "shape composition: dimensions[transpose[zeros[0,3]]]");
        tests.expectEqual(eval(shapes, "at[reshape[{}, {2,0,3}],1]"), std::string{"reshape[{}, {0, 3}]"},
            "shape composition: at[reshape[{}, {2,0,3}],1]");
        tests.expectEqual(eval(shapes, "reshape[{}, {10000000000,10000000000,0}]"), std::string{"reshape[{}, {10000000000, 10000000000, 0}]"},
            "shape composition: reshape[{}, {10000000000,10000000000,0}]");
        tests.expectEqual(eval(shapes, "dimensions[map[sin,reshape[{}, {10000000000,10000000000,0}]]]"), std::string{"{10000000000, 10000000000, 0}"},
            "shape composition: dimensions[map[sin,reshape[{}, {10000000000,10000000000,0}]]]");
        tests.expectEqual(eval(shapes, "dimensions[map[length,reshape[{}, {10000000000,10000000000,0}],3]]"), std::string{"{10000000000, 10000000000, 0}"},
            "shape composition: dimensions[map[length,reshape[{}, {10000000000,10000000000,0}],3]]");
        tests.expectEqual(eval(shapes, "zeros[10000000000,0]"), std::string{"reshape[{}, {10000000000, 0}]"},
            "shape composition: zeros[10000000000,0]");
        tests.expectEqual(eval(shapes,"D[zeros[0,3],x]"),std::string{"reshape[{}, {0, 3}]"},
            "D retains empty shape even without variable-dependent leaves");
        tests.expectEqual(eval(shapes,"D[{{x,1},{2,3}},x]"),std::string{"{{1, 0}, {0, 0}}"},
            "D preserves constant rows within a partially variable matrix");
        tests.expectEqual(eval(shapes,"D[{range[1],range[2]},{x,1000000}]"),std::string{"{{0}, {0, 0}}"},
            "higher derivatives terminate on constant containers without erasing their shape");
        tests.expectEqual(eval(shapes,"D[{range[1],range[2]},{x,0}]"),std::string{"{{1}, {1, 2}}"},
            "order zero does not differentiate a generated general brace");
        // Enumerate small shapes through rank 4. Round trips and empty-array transforms check the public contract
        // at every possible position of a zero-length axis.
        for (std::size_t rank = 1; rank <= 4; ++rank) {
            std::size_t combinations = 1;
            for (std::size_t i = 0; i < rank; ++i) combinations *= 3;
            for (std::size_t code = 0; code < combinations; ++code) {
                std::size_t digits = code;
                bool empty = false;
                std::string shape = "{";
                for (std::size_t axis = 0; axis < rank; ++axis) {
                    const auto extent = digits % 3;
                    digits /= 3;
                    empty = empty || extent == 0;
                    if (axis) shape += ",";
                    shape += std::to_string(extent);
                }
                shape += "}";
                if (!empty) continue;
                const auto request = "reshape[{}," + shape + "]";
                const auto original = shapes.evaluate(request);
                const auto displayed = formatting::formatExpr(original);
                const auto restored = shapes.evaluate(displayed);
                tests.expect(restored == original,
                    "empty shape formatter/evaluator round trip: " + shape);
                for (const auto& wrapped : {
                        "map[sin," + request + "]", "N[" + request + ",8]",
                        "D[" + request + ",x]", "integrate[" + request + ",x]",
                        "normal[series[" + request + ",{x,0,2}]]"}) {
                    const auto transformed = shapes.evaluate(wrapped);
                    tests.expect(transformed.isArray()
                        && transformed.asArray().shape == original.asArray().shape,
                        "empty transformations retain known shape: " + wrapped);
                }
            }
        }
        tests.expectEqual(eval(shapes,"D[identity[2],x]"),std::string{"{{0, 0}, {0, 0}}"},
            "constant matrix constructors materialize before componentwise differentiation");
        tests.expectEqual(eval(shapes,"D[reshape[{x,1},{2,1}],x]"),std::string{"{{1}, {0}}"},
            "D preserves reshaped symbolic matrix axes");
        std::string deepEmptyRequest = "reshape[{}, {";
        for (std::size_t i = 0; i < 127; ++i) deepEmptyRequest += "1,";
        deepEmptyRequest += "0}]";
        const auto deepEmpty = shapes.evaluate(deepEmptyRequest);
        const auto deepEmptyDisplay = formatting::formatExpr(deepEmpty);
        tests.expect(deepEmptyDisplay.starts_with("reshape[{}, {"),
            "deeply ranked empty arrays have a compact display");
        tests.expect(shapes.evaluate(deepEmptyDisplay) == deepEmpty,
            "deeply ranked empty metadata round trips within the default parser budget");
        const auto literal = shapes.evaluate("{range[0],range[1],range[2]}");
        const auto generated = shapes.evaluate("table[range[n],{n,0,2}]");
        const auto mapped = shapes.evaluate("map[range,{0,1,2}]");
        tests.expect(literal.isList() && literal == generated && literal == mapped,
            "literal/table/map produce identical values for variable-length and empty results");
        static_cast<void>(shapes.evaluate("savedShapes:={range[0],range[1],range[2]}"));
        tests.expect(shapes.evaluate("savedShapes") == literal,
            "stored variable-shape braces retain their representation on reevaluation");
        static_cast<void>(shapes.evaluate("counter:=0"));
        static_cast<void>(shapes.evaluate("varying[n]:=table[counter:=counter+1,{j,n}]"));
        tests.expectEqual(eval(shapes,"{varying[0],varying[1],varying[2]}"),
            std::string{"{{}, {1}, {2, 3}}"},
            "brace rebuilding preserves caller order and evaluates each function once");
        tests.expectEqual(eval(shapes,"counter"),std::string{"3"},
            "shape normalization never repeats side effects");
        static_cast<void>(shapes.evaluate("counter:=0"));
        tests.expectEqual(eval(shapes,"map[varying,reshape[{}, {2,0,3}]]"),
            std::string{"reshape[{}, {2, 0, 3}]"},
            "leaf map keeps an empty higher-rank input without invoking its function");
        tests.expectEqual(eval(shapes,"counter"),std::string{"0"},
            "empty map does not infer return shape by executing a sample call");
        static_cast<void>(shapes.evaluate("i:=99"));
        tests.expect(evalError(shapes,"table[if[i==0,{},log[0]],{i,0,1}]").type()
            == error::CalcErrorType::Domain,
            "a variable-shape table propagates a later leaf error");
        tests.expectEqual(eval(shapes,"i"),std::string{"99"},
            "variable-shape failure restores the outer iterator definition");
        tests.expectEqual(eval(shapes,"map[length,{range[0],range[2]},1]"),std::string{"{0, 2}"},
            "the session remains usable after a failed shape-generating request");
        tests.expect(evalError(shapes,"map[length,zeros[10000000000,0],1]").type()
            == error::CalcErrorType::ResourceLimit,
            "selected empty rows are bounded before a huge result allocation");
    }

}

} // namespace mmcal::tests
