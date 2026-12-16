// Regression tests for solution set.
#include "solution_set_tests.hpp"

#include "builtins/array.hpp"
#include "evaluation/builtin_registry.hpp"
#include "expression/expr.hpp"
#include "mathematics/assumption_set.hpp"
#include "mathematics/predicate.hpp"
#include "numeric/big_int.hpp"
#include "numeric/number.hpp"
#include "solver/solution_set.hpp"
#include "solver/polynomial_solver.hpp"
#include "formatting/expr_formatter.hpp"
#include "kernel/kernel_session.hpp"
#include "mathematics/angle.hpp"
#include "mathematics/math_registry.hpp"
#include "symbols/symbol_table.hpp"
#include "symbolic/series.hpp"
#include "test_framework.hpp"

#include <array>
#include <stdexcept>

namespace mmcal::tests {
namespace {

using expression::Expr;
using mathematics::NumericDomain;
using mathematics::RelationKind;
using numeric::BigInt;
using numeric::Number;
using solver::SolutionBinding;
using solver::SolutionBranch;
using solver::SolverVariable;

[[nodiscard]] Expr integer(std::int64_t value) {
    return Expr{Number{BigInt{value}}};
}

} // namespace

void runSolutionSetTests(TestRunner& tests) {
    kernel::KernelSession session;
    const auto resultText = [&](std::string_view input) {
        return formatting::formatExpr(session.evaluate(input));
    };
    tests.expectEqual(resultText("solve[sin[x]==0,x,Integer]"), std::string{"{x == 0}"},
        "A rational multiple of Pi can be integral when the multiplier is zero");
    tests.expectEqual(resultText("solve[tan[x]==0,x,Rational]"), std::string{"{x == 0}"},
        "The rational family restriction retains the zero of tangent");
    tests.expect(session.evaluate("element[1/2+x,Integer]").isCall()
            && session.evaluate("element[Pi*k,Rational]").isCall(),
        "An unknown addend or factor can restore integrality or rationality");
    tests.expectEqual(resultText("solve[x^5==-3,x,Rational]"), std::string{"{}"},
        "A signed irrational fifth root is excluded from the rational solutions");
    tests.expectEqual(resultText("element[(32/243)^(2/5),Rational]"), std::string{"True"},
        "A perfect rational fifth power remains rational after a reduced fractional power");
    tests.expectEqual(resultText("element[3^(1/257),Rational]"), std::string{"False"},
        "A high-degree root can be proved irrational from the radicand bit length");
    tests.expectEqual(resultText("solve[exp[I*x]==1,x,Real]"),
        std::string{"{x == 2Pi k where k in Integer}"},
        "A real unknown in a complex exponential retains the complete periodic family");
    tests.expectEqual(resultText("solve[sin[x]==0,x,{Real,k==2}]"),
        std::string{"{x == Pi k1 where k1 in Integer if k == 2}"},
        "Generated parameters cannot capture a symbol from the constraint argument");
    tests.expectEqual(resultText("solve[{sin[x]==0,k==2},x,Real]"),
        std::string{"{x == Pi k1 where k1 in Integer if k == 2}"},
        "Generated parameters cannot capture a symbol from a sibling relation");
    tests.expect(session.evaluate("eq:=x/(x+2)==1/(x+2)").isCall()
            && session.evaluate("x/(x+2)!=1/(x+2)").isCall(),
        "Pointwise rational equality and inequality survive assignment");
    tests.expectEqual(resultText("solve[eq,x,Real]"), std::string{"{x == 1}"},
        "A stored equation with a common symbolic denominator solves like the original relation");
    tests.expectEqual(resultText("solve[(x^2-1)/(x-1)==x+1,x,Real]"),
        std::string{"All if x != 1"}, "Equivalent linear exclusions are reported once");
    tests.expect(session.evaluate("x/(x+2)==x/(x+2)").isCall(),
        "Comparison keeps the pole of a symbolic identity");
    tests.expect(session.evaluate("nested:=sin[1/(x+2)]==sin[1/(x+2)]").isCall(),
        "Identical outer functions keep holes in their arguments");
    tests.expect(session.evaluate("conditional:=cases[1 if x<0;Indeterminate]==1").isCall(),
        "An unevaluated cases branch cannot make the entire comparison indeterminate");
    static_cast<void>(session.evaluate("x:=-2"));
    tests.expectEqual(resultText("conditional"), std::string{"True"},
        "A saved comparison evaluates normally when it selects a defined case");
    tests.expectEqual(resultText("savedPole:=eq"), std::string{"Indeterminate"},
        "Assigning a saved equality at its pole produces the undefined value");
    for (const auto* input : {"%", "savedPole", "nested", "0/0==0/0", "0/0!=0",
            "1/0<0", "1/0<=1/0", "1/0>0", "1/0>=0"}) {
        tests.expectEqual(resultText(input), std::string{"Indeterminate"},
            std::string{"Undefined comparison remains stable: "} + input);
    }

    symbols::SymbolTable symbols;
    const auto builtins = evaluation::BuiltinRegistry::defaults(symbols);
    const auto x = symbols.intern("x");
    const auto a = symbols.intern("a");
    const auto b = symbols.intern("b");

    // Represent all complex solutions of x^3 == -8 as three separate branches,
    // distinct from the single function value Power[-8,1/3].
    // The solver result type must preserve multivalued solutions.
    const Expr sqrt3 = Expr::call(
        builtins.symbol(evaluation::BuiltinId::Sqrt),
        {integer(3)});
    const Expr imaginary{Number::complex(BigInt{0}, BigInt{1})};
    const Expr iSqrt3 = Expr::call(
        builtins.symbol(evaluation::BuiltinId::Multiply),
        {imaginary, sqrt3});
    const Expr upperRoot = Expr::call(
        builtins.symbol(evaluation::BuiltinId::Add),
        {integer(1), iSqrt3});
    const Expr lowerRoot = Expr::call(
        builtins.symbol(evaluation::BuiltinId::Subtract),
        {integer(1), iSqrt3});

    const auto roots = solver::SolutionSet::finite(
        {SolverVariable{x, NumericDomain::Complex}},
        {
            SolutionBranch{{SolutionBinding{x, integer(-2)}}, {}, std::size_t{1}, {}, std::nullopt},
            SolutionBranch{{SolutionBinding{x, upperRoot}}, {}, std::size_t{1}, {}, std::nullopt},
            SolutionBranch{{SolutionBinding{x, lowerRoot}}, {}, std::size_t{1}, {}, std::nullopt}
        });
    tests.expect(
        roots.kind() == solver::SolutionSetKind::Finite
            && roots.branches().size() == 3
            && roots.variables().front().domain == NumericDomain::Complex,
        "SolutionSet: finite solver result keeps all branches and ambient domain");

    mathematics::AssumptionSet nonZeroA;
    nonZeroA.add(mathematics::relation(RelationKind::NotEqual, Expr{a}, integer(0)));
    const auto conditionalBranch = solver::SolutionSet::finite(
        {SolverVariable{x, NumericDomain::Complex}},
        {SolutionBranch{{SolutionBinding{x, Expr{a}}}, nonZeroA, std::nullopt, {}, std::nullopt}});
    tests.expect(
        !conditionalBranch.branches().front().unconditional()
            && conditionalBranch.branches().front().conditions.size() == 1,
        "SolutionSet: a branch preserves mathematical side conditions");

    const auto k = symbols.intern("k");
    const solver::SolutionBranch metadataBranch{
        {SolutionBinding{x, Expr{a}}},
        nonZeroA,
        std::size_t{2},
        {SolverVariable{k, NumericDomain::Integer}},
        NumericDomain::Real};
    const auto metadataSet = solver::SolutionSet::finite(
        {SolverVariable{x, NumericDomain::Real}}, {metadataBranch})
        .withAdditionalConditions(nonZeroA);
    const std::array<Expr, 2> branchSelection{
        Expr::solutionSet(metadataSet), integer(0)};
    const Expr selectedBranch = builtins::evaluateArrayGet(branchSelection, builtins);
    tests.expect(
        selectedBranch.isSolutionSet()
            && selectedBranch.asSolutionSet().kind() == solver::SolutionSetKind::Finite
            && selectedBranch.asSolutionSet().variables().size() == 1
            && selectedBranch.asSolutionSet().variables().front().domain == NumericDomain::Real
            && selectedBranch.asSolutionSet().branches().size() == 1
            && selectedBranch.asSolutionSet().branches().front() == metadataBranch
            && selectedBranch.asSolutionSet().conditions() == nonZeroA,
        "at: selecting a SolutionSet branch preserves branch metadata, variable domains, and set conditions");

    const std::array<Expr, 3> bindingSelection{
        Expr::solutionSet(metadataSet), integer(0), Expr{x}};
    tests.expect(
        builtins::evaluateArrayGet(bindingSelection, builtins) == Expr{a},
        "at: selecting a SolutionSet binding returns its right-hand-side expression");

    const auto allReal = solver::SolutionSet::universal(
        {SolverVariable{x, NumericDomain::Real}});
    tests.expect(
        allReal.kind() == solver::SolutionSetKind::Universal
            && allReal.branches().empty(),
        "SolutionSet: universal and finite solution sets are distinct states");


    mathematics::AssumptionSet zeroA;
    zeroA.add(mathematics::relation(RelationKind::Equal, Expr{a}, integer(0)));
    mathematics::AssumptionSet nonZeroB;
    nonZeroB.add(mathematics::relation(RelationKind::NotEqual, Expr{b}, integer(0)));
    const auto conditionalSet = solver::SolutionSet::conditional(
        {SolverVariable{x, NumericDomain::Complex}},
        {
            solver::SolutionCase{
                nonZeroA,
                solver::SolutionSetKind::Finite,
                {SolutionBranch{{SolutionBinding{x, integer(1)}}, {}, std::nullopt, {}, std::nullopt}}},
            solver::SolutionCase{zeroA, solver::SolutionSetKind::Universal, {}}
        });
    tests.expect(
        conditionalSet.kind() == solver::SolutionSetKind::Conditional
            && conditionalSet.cases().size() == 2,
        "SolutionSet: coefficient-dependent solver results preserve set-level cases");
    tests.expectEqual(
        formatting::formatExpr(Expr::solutionSet(conditionalSet)),
        std::string{"cases[{x == 1} if a != 0; All if a == 0]"},
        "SolutionSet: conditional cases have a readable exact representation");

    const auto conditionalSetWithOuter = conditionalSet.withAdditionalConditions(nonZeroB);
    const std::array<Expr, 2> conditionalFiniteSelection{
        Expr::solutionSet(conditionalSetWithOuter), integer(0)};
    const Expr selectedConditionalFinite = builtins::evaluateArrayGet(
        conditionalFiniteSelection, builtins);
    tests.expect(
        selectedConditionalFinite.isSolutionSet()
            && selectedConditionalFinite.asSolutionSet().kind()
                == solver::SolutionSetKind::Finite
            && selectedConditionalFinite.asSolutionSet().branches().size() == 1
            && selectedConditionalFinite.asSolutionSet().conditions().size() == 2
            && selectedConditionalFinite.asSolutionSet().conditions().contains(
                nonZeroA.predicates().front())
            && selectedConditionalFinite.asSolutionSet().conditions().contains(
                nonZeroB.predicates().front()),
        "at: selecting a conditional finite outcome preserves case and outer conditions");
    tests.expectEqual(
        formatting::formatExpr(selectedConditionalFinite),
        std::string{"{x == 1} if a != 0 && b != 0"},
        "at: conditional SolutionSet selection returns a reusable conditioned SolutionSet");

    const std::array<Expr, 2> conditionalUniversalSelection{
        Expr::solutionSet(conditionalSetWithOuter), integer(1)};
    const Expr selectedConditionalUniversal = builtins::evaluateArrayGet(
        conditionalUniversalSelection, builtins);
    tests.expect(
        selectedConditionalUniversal.isSolutionSet()
            && selectedConditionalUniversal.asSolutionSet().kind()
                == solver::SolutionSetKind::Universal
            && selectedConditionalUniversal.asSolutionSet().conditions().size() == 2
            && selectedConditionalUniversal.asSolutionSet().conditions().contains(
                zeroA.predicates().front())
            && selectedConditionalUniversal.asSolutionSet().conditions().contains(
                nonZeroB.predicates().front()),
        "at: selecting a conditional universal outcome preserves case and outer conditions");

    const auto math = mathematics::MathRegistry::defaults(symbols, builtins);
    const auto& angles = mathematics::defaultAngleSemantics();

    symbolic::SeriesData bindingSeries{
        a, integer(0), {integer(1), integer(1)}, 0, 2, 1, {}};
    const solver::SolutionBranch normalizableBranch{
        {SolutionBinding{x, symbolic::makeSeriesData(bindingSeries, builtins)}},
        nonZeroA, std::size_t{2}, {SolverVariable{k, NumericDomain::Integer}}, NumericDomain::Real};
    const auto normalizableSet = solver::SolutionSet::finite(
        {SolverVariable{x, NumericDomain::Real}}, {normalizableBranch})
        .withAdditionalConditions(nonZeroB);
    const Expr normalizedSolutions = symbolic::toNormalExpression(
        Expr::solutionSet(normalizableSet), builtins, math, angles);
    tests.expect(
        normalizedSolutions.isSolutionSet()
            && normalizedSolutions.asSolutionSet().kind() == solver::SolutionSetKind::Finite
            && normalizedSolutions.asSolutionSet().variables().size() == 1
            && normalizedSolutions.asSolutionSet().variables().front()
                == normalizableSet.variables().front()
            && normalizedSolutions.asSolutionSet().branches().size() == 1
            && normalizedSolutions.asSolutionSet().branches().front().conditions == nonZeroA
            && normalizedSolutions.asSolutionSet().branches().front().multiplicity == std::optional<std::size_t>{2}
            && normalizedSolutions.asSolutionSet().branches().front().freeVariables
                == std::vector<SolverVariable>{{k, NumericDomain::Integer}}
            && normalizedSolutions.asSolutionSet().branches().front().bindingsCertifiedDomain
                == std::optional<NumericDomain>{NumericDomain::Real}
            && normalizedSolutions.asSolutionSet().conditions() == nonZeroB,
        "toNormal: SolutionSet conversion preserves branch metadata, solver domains, and set conditions");
    tests.expectEqual(
        formatting::formatExpr(normalizedSolutions),
        std::string{"{x == a+1 where k in Integer if a != 0 (multiplicity 2)} if b != 0"},
        "toNormal: SolutionSet conversion recursively normalizes binding values without dropping set conditions");

    const auto normalizableConditionalSet = solver::SolutionSet::conditional(
        {SolverVariable{x, NumericDomain::Real}},
        {
            solver::SolutionCase{
                nonZeroA,
                solver::SolutionSetKind::Finite,
                {normalizableBranch}},
            solver::SolutionCase{zeroA, solver::SolutionSetKind::Empty, {}}
        })
        .withAdditionalConditions(nonZeroB);
    const Expr normalizedConditionalSolutions = symbolic::toNormalExpression(
        Expr::solutionSet(normalizableConditionalSet), builtins, math, angles);
    tests.expect(
        normalizedConditionalSolutions.isSolutionSet()
            && normalizedConditionalSolutions.asSolutionSet().kind()
                == solver::SolutionSetKind::Conditional
            && normalizedConditionalSolutions.asSolutionSet().conditions() == nonZeroB
            && normalizedConditionalSolutions.asSolutionSet().cases().front().conditions == nonZeroA
            && normalizedConditionalSolutions.asSolutionSet().cases().front().branches.front()
                .bindings.front().value
                != normalizableBranch.bindings.front().value,
        "toNormal: conditional SolutionSet conversion preserves outer/case conditions while materializing bindings");

    const Expr quadraticEquation = Expr::call(
        builtins.symbol(evaluation::BuiltinId::Equal),
        {
            Expr::call(builtins.symbol(evaluation::BuiltinId::Power), {Expr{x}, integer(2)}),
            integer(1)
        });
    const auto quadratic = solver::solvePolynomialEquation(
        quadraticEquation, x, builtins, math, angles);
    tests.expect(
        quadratic.kind() == solver::SolutionSetKind::Finite
            && quadratic.branches().size() == 2,
        "PolynomialSolver: quadratic equation returns both complex-domain roots");
    tests.expectEqual(
        formatting::formatExpr(Expr::solutionSet(quadratic)),
        std::string{"{x == 1, x == -1}"},
        "PolynomialSolver: solution sets have a readable runtime representation");

    const Expr cubicEquation = Expr::call(
        builtins.symbol(evaluation::BuiltinId::Equal),
        {
            Expr::call(builtins.symbol(evaluation::BuiltinId::Power), {Expr{x}, integer(3)}),
            integer(-8)
        });
    const auto cubic = solver::solvePolynomialEquation(
        cubicEquation, x, builtins, math, angles);
    tests.expect(
        cubic.kind() == solver::SolutionSetKind::Finite
            && cubic.branches().size() == 3,
        "PolynomialSolver: perfect-cube binomial keeps all three roots");

    tests.expectThrows<std::invalid_argument>(
        [&] {
            static_cast<void>(solver::SolutionSet::finite(
                {SolverVariable{x, NumericDomain::Complex}},
                {SolutionBranch{{SolutionBinding{a, integer(1)}}, {}, std::nullopt, {}, std::nullopt}}));
        },
        "SolutionSet: a branch cannot bind a symbol outside the solver variable list");
}

} // namespace mmcal::tests
