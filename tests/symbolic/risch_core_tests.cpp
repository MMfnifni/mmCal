// Regression tests for risch core.
#include "risch_core_tests.hpp"

#include "expression/expr.hpp"
#include "evaluation/builtin_registry.hpp"
#include "mathematics/angle.hpp"
#include "mathematics/math_registry.hpp"
#include "numeric/big_int.hpp"
#include "numeric/rational.hpp"
#include "symbolic/differential_tower.hpp"
#include "symbolic/risch_core.hpp"
#include "symbolic/risch_differential_equation.hpp"
#include "symbolic/risch_differential_reduction.hpp"
#include "symbolic/risch_expression.hpp"
#include "symbolic/risch_tower_recognizer.hpp"
#include "symbols/symbol_table.hpp"
#include "test_framework.hpp"

#include <algorithm>
#include <cstdint>
#include <initializer_list>
#include <utility>
#include <vector>

namespace mmcal::tests {
namespace {

using numeric::BigInt;
using numeric::Rational;
using symbolic::RationalPolynomial;

[[nodiscard]] RationalPolynomial polynomial(
    std::initializer_list<std::int64_t> coefficients) {
    std::vector<Rational> exact;
    exact.reserve(coefficients.size());
    for (const std::int64_t coefficient : coefficients)
        exact.emplace_back(BigInt{coefficient});
    return RationalPolynomial{std::move(exact)};
}

[[nodiscard]] RationalPolynomial multiply(
    const RationalPolynomial& lhs,
    const RationalPolynomial& rhs) {
    std::vector<Rational> result(
        lhs.degree() + rhs.degree() + 1, Rational{BigInt{0}});
    for (std::size_t i = 0; i <= lhs.degree(); ++i)
        for (std::size_t j = 0; j <= rhs.degree(); ++j)
            result[i + j] += lhs.coefficient(i) * rhs.coefficient(j);
    return RationalPolynomial{std::move(result)};
}

[[nodiscard]] RationalPolynomial add(
    const RationalPolynomial& lhs,
    const RationalPolynomial& rhs) {
    const std::size_t size = std::max(
        lhs.coefficients().size(), rhs.coefficients().size());
    std::vector<Rational> result(size, Rational{BigInt{0}});
    for (std::size_t i = 0; i < size; ++i)
        result[i] = lhs.coefficient(i) + rhs.coefficient(i);
    return RationalPolynomial{std::move(result)};
}

[[nodiscard]] RationalPolynomial scale(
    const RationalPolynomial& value,
    std::int64_t multiplier) {
    std::vector<Rational> result = value.coefficients();
    for (Rational& coefficient : result)
        coefficient *= Rational{BigInt{multiplier}};
    return RationalPolynomial{std::move(result)};
}

[[nodiscard]] bool same(
    const RationalPolynomial& lhs,
    const RationalPolynomial& rhs) {
    return lhs.coefficients() == rhs.coefficients();
}

[[nodiscard]] symbolic::risch::RationalFunction rationalFunction(
    std::initializer_list<std::int64_t> numerator,
    std::initializer_list<std::int64_t> denominator = {1}) {
    return {polynomial(numerator), polynomial(denominator)};
}

void runCertifiedTowerRdeBoundaryTests(TestRunner& tests) {
    using namespace symbolic::risch;
    symbols::SymbolTable symbols;
    const auto xs=symbols.intern("x"),ls=symbols.intern("l"),es=symbols.intern("e");
    RischOptions options;
    options.maximumHermiteDegree=64;
    options.maximumRdeSteps=262144;
    options.maximumDifferentialOperations=262144;
    options.maximumTowerAnsatzDegree=0;
    options.maximumTowerDenominatorCandidates=0;
    const auto primitiveCase=[&](std::string_view label,auto makeEquation) {
        RationalTowerField f{{xs,ls},options};
        const auto one=f.constant(Rational{BigInt{1}}),x=f.variable(0),l=f.variable(1);
        f.setDerivative(1,f.divide(one,x));
        makeEquation(f,one,x,l,label);
    };
    primitiveCase("positive integer residue six",[&](auto& f,const auto& one,const auto& x,const auto& l,auto label) {
        const auto p=f.subtract(l,x),den=f.power(p,6),h=f.divide(f.add(f.power(x,7),one),den);
        const auto a=f.add(l,f.divide(f.multiply(f.constant(Rational{BigInt{6}}),f.subtract(f.divide(one,x),one)),p));
        const auto rhs=f.divide(f.add(f.multiply(f.constant(Rational{BigInt{7}}),f.power(x,6)),f.multiply(l,f.add(f.power(x,7),one))),den);
        const auto bound=f.boundRde(a,rhs,2); const auto solved=f.solve(a,rhs,2);
        tests.expect(bound && bound.value->exactVerified && f.equivalent(bound.value->weakNormalizer,den)
            && solved && solved.value->weakNormalizer && f.equivalent(*solved.value->weakNormalizer,den)
            && f.equivalent(solved.value->solution,h),std::string{"certified RDE without ansatz: "}+std::string{label});
    });
    primitiveCase("distinct integer residues split a quadratic",[&](auto& f,const auto& one,const auto& x,const auto& l,auto label) {
        const auto p=f.subtract(l,x),q=f.add(l,one),den=f.multiply(f.power(p,2),f.power(q,5));
        const auto a=f.add(one,f.add(f.divide(f.multiply(f.constant(Rational{BigInt{2}}),f.subtract(f.divide(one,x),one)),p),
            f.divide(f.constant(Rational{BigInt{5}}),f.multiply(x,q))));
        const auto rhs=f.divide(f.add(f.multiply(f.constant(Rational{BigInt{7}}),f.power(x,6)),f.power(x,7)),den);
        const auto bound=f.boundRde(a,rhs,2); const auto solved=f.solve(a,rhs,2);
        tests.expect(bound && f.equivalent(bound.value->weakNormalizer,den) && solved
            && f.equivalent(solved.value->solution,f.divide(f.power(x,7),den)),std::string{"certified RDE without ansatz: "}+std::string{label});
    });
    primitiveCase("repeated residue eigenvalue is counted once",[&](auto& f,const auto& one,const auto& x,const auto& l,auto label) {
        const auto p=f.add(f.power(l,2),x),den=f.power(p,3);
        const auto a=f.add(l,f.divide(f.multiply(f.constant(Rational{BigInt{3}}),f.add(f.divide(f.multiply(f.constant(Rational{BigInt{2}}),l),x),one)),p));
        const auto rhs=f.divide(f.add(f.multiply(f.constant(Rational{BigInt{2}}),x),f.multiply(l,f.power(x,2))),den);
        const auto bound=f.boundRde(a,rhs,2); const auto solved=f.solve(a,rhs,2);
        tests.expect(bound && f.equivalent(bound.value->weakNormalizer,den) && solved
            && f.equivalent(solved.value->solution,f.divide(f.power(x,2),den)),std::string{"certified RDE without ansatz: "}+std::string{label});
    });
    primitiveCase("varying residues do not become integer constants",[&](auto& f,const auto& one,const auto& x,const auto& l,auto label) {
        const auto p=f.subtract(l,x),q=f.add(l,x),den=f.power(p,2);
        const auto varying=f.divide(f.multiply(x,f.add(f.divide(one,x),one)),q);
        const auto a=f.add(l,f.add(f.divide(f.multiply(f.constant(Rational{BigInt{2}}),f.subtract(f.divide(one,x),one)),p),varying));
        const auto rhs=f.divide(f.add(one,f.multiply(x,f.add(l,varying))),den);
        const auto bound=f.boundRde(a,rhs,2); const auto solved=f.solve(a,rhs,2);
        tests.expect(bound && f.equivalent(bound.value->weakNormalizer,den) && solved
            && f.equivalent(solved.value->solution,f.divide(x,den)),std::string{"certified RDE without ansatz: "}+std::string{label});
    });
    primitiveCase("simple normal pole has no rational RDE solution",[&](auto& f,const auto& one,const auto&,const auto& l,auto label) {
        const auto result=f.solve(one,f.divide(one,l),2);
        tests.expect(!result && result.failure==RischFailure::NoRationalSolution,std::string{"proved absence: "}+std::string{label});
    });
    primitiveCase("triangular polynomial contradiction is complete",[&](auto& f,const auto& one,const auto&,const auto& l,auto label) {
        const auto result=f.solve(one,f.power(l,3),2);
        tests.expect(!result && result.failure==RischFailure::NoRationalSolution,std::string{"proved absence: "}+std::string{label});
    });
    primitiveCase("homogeneous cancellation remains undecided",[&](auto& f,const auto& one,const auto& x,const auto& l,auto label) {
        const auto a=f.divide(f.constant(Rational{BigInt{-1}}),x),expected=f.multiply(x,l);
        const auto result=f.solve(a,one,2);
        tests.expect(!result && result.failure==RischFailure::UnsupportedExtension
            && f.equivalent(f.add(f.derivative(expected),f.multiply(a,expected)),one),
            std::string{"finite search failure is not absence: "}+std::string{label});
    });
    primitiveCase("degree-zero primitive remainder may use the generator",[&](auto& f,const auto&,const auto& x,const auto& l,auto label) {
        const auto rhs=f.divide(f.multiply(f.constant(Rational{BigInt{8}}),f.power(l,7)),x);
        const auto result=f.solve(f.constant(Rational{BigInt{0}}),rhs,2);
        tests.expect(result && f.equivalent(result.value->solution,f.power(l,8)),std::string{"complete limited integration: "}+std::string{label});
    });
    for (const bool upper:{false,true}) {
        RationalTowerField f{{xs,es},options}; const auto one=f.constant(Rational{BigInt{1}}),e=f.variable(1);
        f.setDerivative(1,e);
        const auto a=upper?f.subtract(f.divide(one,e),f.constant(Rational{BigInt{9}})):f.add(e,f.constant(Rational{BigInt{9}}));
        const auto rhs=f.power(e,upper?8:-8),expected=f.power(e,upper?9:-9);
        const auto bound=f.boundRde(a,rhs,2); const auto result=f.solve(a,rhs,2);
        tests.expect(bound && bound.value->exactVerified && result && f.equivalent(result.value->solution,expected),
            upper?"certified exponential RDE includes an exceptional upper degree":"certified exponential RDE includes a negative special-pole resonance");
    }
    primitiveCase("moving algebraic pole with constant residues",[&](auto& f,const auto& one,const auto& x,const auto& l,auto label) {
        const auto r=f.subtract(l,x),p=f.add(f.power(r,2),one);
        const auto n=f.multiply(f.multiply(f.constant(Rational{BigInt{2}}),f.power(r,2)),f.subtract(f.divide(one,x),one));
        const auto input=f.divide(n,p);
        const auto obstruction=f.hasNonConstantResidue(input,2);
        const auto rational=f.solve(f.constant(Rational{BigInt{0}}),input,2);
        tests.expect(rational.failure==RischFailure::NoRationalSolution,
            "proved rational-RDE absence does not imply absence of algebraic logarithmic primitives");
        tests.expect(obstruction && !*obstruction.value,std::string{"residue root motion: "}+std::string{label});
    });
    primitiveCase("genuinely varying residue",[&](auto& f,const auto& one,const auto&,const auto& l,auto label) {
        const auto obstruction=f.hasNonConstantResidue(f.divide(one,f.add(f.power(l,2),one)),2);
        tests.expect(obstruction && *obstruction.value,std::string{"proved residue obstruction: "}+std::string{label});
    });
    {
        RationalTowerField f{{xs,es},options};const auto one=f.constant(Rational{BigInt{1}});
        f.setDerivative(1,f.divide(f.variable(1),f.variable(0)));
        const auto result=f.solve(f.constant(Rational{BigInt{0}}),f.divide(one,f.variable(1)),2);
        tests.expect(!f.hasCertifiedMonomials(2) && !result && result.failure==RischFailure::UnsupportedExtension,
            "dependent exponential is not turned into a no-solution proof");
    }
    {
        auto limited=options;limited.maximumRdeIntegerResidue=2;
        RationalTowerField f{{xs,ls},limited};const auto one=f.constant(Rational{BigInt{1}}),x=f.variable(0),l=f.variable(1);
        f.setDerivative(1,f.divide(one,x));
        const auto a=f.divide(f.constant(Rational{BigInt{6}}),f.multiply(x,l));
        const auto result=f.solve(a,one,2);
        tests.expect(!result && result.failure==RischFailure::DegreeLimit && isRischResourceLimit(result.failure),
            "an integer residue above the work cap reports a budget limit, never no solution");
    }
    {
        auto limited=options;limited.maximumRdeMatrixEntries=3;
        RationalTowerField f{{xs,ls},limited};const auto one=f.constant(Rational{BigInt{1}}),x=f.variable(0),l=f.variable(1);
        f.setDerivative(1,f.divide(one,x));
        const auto p=f.subtract(l,x),q=f.add(l,one);
        const auto a=f.add(f.divide(f.multiply(f.constant(Rational{BigInt{2}}),f.subtract(f.divide(one,x),one)),p),
            f.divide(f.constant(Rational{BigInt{5}}),f.multiply(x,q)));
        const auto result=f.solve(a,one,2);
        tests.expect(!result && result.failure==RischFailure::RdeMatrixSizeLimit && isRischResourceLimit(result.failure),
            "a residue-characteristic matrix cap never becomes a no-solution certificate");
    }
    {
        RationalTowerField f{{xs},options};
        const auto empty=f.solveConstantSpan({},f.constant(Rational{BigInt{1}}));
        tests.expect(!empty && empty.failure==RischFailure::NoRationalSolution,
            "an empty constant span is an exact inconsistency, not a matrix-size limit");
    }
}

void runNestedAndQuadraticFieldTests(TestRunner& tests) {
    using namespace symbolic::risch;
    symbols::SymbolTable symbols;
    const auto xSymbol = symbols.intern("x"), logSymbol = symbols.intern("l"), expSymbol = symbols.intern("e");
    RischOptions options;
    options.maximumHermiteDegree = 32;
    options.maximumRdeSteps = 262144;
    options.maximumDifferentialOperations = 262144; // Share the budget across independent solver and verification calls.
    RationalTowerField field{{xSymbol, logSymbol, expSymbol}, options};
    const auto one = field.constant(Rational{BigInt{1}}), zero = field.constant(Rational{BigInt{0}});
    const auto x = field.variable(0), l = field.variable(1), e = field.variable(2);
    field.setDerivative(1, field.divide(one, x)); field.setDerivative(2, e);
    const auto reciprocalLog = field.divide(one, l);
    const auto lowerRhs = field.subtract(reciprocalLog, field.divide(one, field.multiply(x, field.power(l, 2))));
    const auto lower = field.solve(one, lowerRhs, 2);
    tests.expect(lower && lower.value->exactVerified && field.equivalent(lower.value->solution, reciprocalLog),
        "two-level RDE: coefficients in Q(x,log(x)) recover 1/log(x)");
    const auto input = field.multiply(e, lowerRhs);
    const auto primitive = field.solve(zero, input, 3);
    tests.expect(primitive && primitive.value->exactVerified
            && field.equivalent(primitive.value->solution, field.multiply(e, reciprocalLog)),
        "two-level rational field: exp(x)/log(x) is recovered from an independent quotient-rule input");
    if (lower) {
        const auto tampered = field.add(lower.value->solution, one);
        tests.expect(!field.equivalent(field.add(field.derivative(tampered), tampered), lowerRhs),
            "two-level RDE: a changed coefficient fails the exact identity");
    }
    const auto quotient = field.divide(field.add(x, l), field.add(one, l));
    tests.expect(field.equivalent(field.multiply(quotient, field.divide(one, quotient)), one),
        "lower coefficient field: exact rational arithmetic and inverses compose");
    RationalTowerField stopped{{xSymbol}, options};
    (void)stopped.divide(stopped.constant(Rational{BigInt{1}}), stopped.constant(Rational{BigInt{0}}));
    tests.expect(stopped.failure() == RischFailure::ZeroDenominator,
        "tower field: zero denominator stops without producing an inverse");
    RischOptions limited = options; limited.maximumRdeSteps = 0;
    RationalTowerField budgeted{{xSymbol}, limited};
    const auto budgetStop = budgeted.solve(budgeted.constant(Rational{BigInt{0}}), budgeted.variable(0), 1);
    tests.expect(!budgetStop && budgetStop.failure == RischFailure::RdeStepLimit,
        "tower RDE: a zero work budget is reported explicitly");

    const auto p = polynomial({1, 1, 0, 1});
    QuadraticDifferentialField quadratic{p, options};
    const QuadraticDifferentialElement y{{}, rationalFunction({1})};
    tests.expect(quadratic.valid() && quadratic.equivalent(quadratic.multiply(y, y), {{p, polynomial({1})}, {}}),
        "quadratic differential field: the relation y^2=P(x) is exact");
    const QuadraticDifferentialElement h{rationalFunction({0, 1}), rationalFunction({1})};
    const auto inverse = quadratic.inverse(h);
    tests.expect(inverse && quadratic.equivalent(quadratic.multiply(h, *inverse), {rationalFunction({1}), {}}),
        "quadratic differential field: the norm supplies an exact inverse");
    const RationalFunction expectedDerivative{polynomial({1, 0, 3}), scale(p, 2)};
    tests.expect(quadratic.equivalent(quadratic.derivative(y), {{}, expectedDerivative}),
        "quadratic differential field: implicit differentiation yields Dy=P'/2P*y");
    const QuadraticDifferentialElement derivativeInput{{},
        {polynomial({-1, -1, 3, 1}), scale(multiply(p, polynomial({1, 2, 1})), 2)}};
    auto reduced = quadratic.integrate(derivativeInput);
    tests.expect(reduced && reduced.value->exactVerified
            && equivalentRationalFunctions(reduced.value->radicalPrimitive, rationalFunction({1}, {1, 1}))
            && quadratic.verify(derivativeInput, *reduced.value),
        "quadratic integral: a cubic radicand and repeated rational denominator recover y/(x+1)");
    if (reduced) {
        reduced.value->radicalPrimitive = addRationalFunctionsExact(reduced.value->radicalPrimitive, rationalFunction({1}));
        tests.expect(!quadratic.verify(derivativeInput, *reduced.value),
            "quadratic integral: a changed primitive fails its certificate");
    }
    bool generatedPassed = true;
    for (const auto& radicand : {polynomial({1, 1, 0, 1}), polynomial({1, 1, 0, 0, 1}), polynomial({1, 1, 0, 0, 0, 0, 1})}) {
        const QuadraticDifferentialField generated{radicand, options};
        for (std::size_t power = 1; power <= 3; ++power) {
            const RationalFunction b{polynomial({1, 1, 1}), powerRationalPolynomialExact(polynomial({1, 1}), power)};
            const RationalFunction a{differentiateRationalPolynomialExact(radicand), scale(radicand, 2)};
            const QuadraticDifferentialElement f{{}, addRationalFunctionsExact(differentiateRationalFunctionExact(b), multiplyRationalFunctionsExact(a, b))};
            const auto result = generated.integrate(f);
            generatedPassed = generatedPassed && result && result.value->exactVerified
                && equivalentRationalFunctions(result.value->radicalPrimitive, b) && generated.verify(f, *result.value);
        }
    }
    tests.expect(generatedPassed, "quadratic integral: nine independently constructed rational-coefficient derivatives close exactly");
    const QuadraticDifferentialField quartic{polynomial({1, 1, 0, 0, 1}), options};
    const auto inverted = quartic.inverse(h);
    const auto logarithmicInput = inverted ? quartic.multiply(quartic.derivative(h), *inverted) : QuadraticDifferentialElement{};
    const auto logarithmic = quartic.integrate(logarithmicInput);
    tests.expect(logarithmic && logarithmic.value->exactVerified && !logarithmic.value->logarithmicPart.empty()
            && quartic.verify(logarithmicInput, *logarithmic.value),
        "quadratic integral: a logarithmic primitive over a quartic radicand is certified");
    tests.expect(!QuadraticDifferentialField{polynomial({1, 2, 1}), options}.valid(),
        "quadratic differential field: a square radicand is rejected as a reducible extension");
    tests.expect(!quadratic.inverse({}).has_value(), "quadratic differential field: zero has no inverse");
    const QuadraticDifferentialField workLimited{p, limited};
    const auto algebraicStop = workLimited.integrate(derivativeInput);
    tests.expect(!algebraicStop && algebraicStop.failure == RischFailure::RdeStepLimit,
        "quadratic integral: the RDE work budget bounds reduction");
}

void runGeneralTowerAndAlgebraicTests(TestRunner& tests) {
    using namespace symbolic::risch;
    symbols::SymbolTable symbols;
    const auto xs=symbols.intern("x"),ls=symbols.intern("l"),es=symbols.intern("e");
    RischOptions options; options.maximumRdeSteps=262144; options.maximumDifferentialOperations=262144;
    RationalTowerField field{{xs,ls,es},options};
    const auto one=field.constant(Rational{BigInt{1}}),zero=field.constant(Rational{BigInt{0}});
    const auto x=field.variable(0),l=field.variable(1),e=field.variable(2);
    field.setDerivative(1,field.divide(one,x)); field.setDerivative(2,e);
    const auto factor=field.add(field.add(one,l),e),df=field.add(field.divide(one,x),e);
    const auto input=field.subtract(zero,field.divide(df,field.power(factor,2)));
    auto reduced=field.hermiteReduce(input,3);
    tests.expect(reduced && reduced.value->exactVerified && reduced.value->normalPowerSteps==1
        && reduced.value->remainder.numerator.isZero()
        && field.equivalent(reduced.value->rationalPart,field.divide(one,factor)),
        "tower Hermite: a normal repeated pole over Q(x,log(x)) is lowered exactly");
    const auto logarithmic=field.hermiteReduce(field.divide(df,factor),3);
    tests.expect(logarithmic && logarithmic.value->logarithmicPart.size()==1
        && logarithmic.value->logarithmicPart[0].coefficient==Rational{BigInt{1}}
        && logarithmic.value->remainder.numerator.isZero(),
        "tower residue: a constant differential residue yields one logarithm over the lower field");
    if(logarithmic) {
        auto changed=*logarithmic.value; changed.logarithmicPart[0].coefficient=Rational{BigInt{2}};
        tests.expect(!field.verifyHermiteReduction(field.divide(df,factor),changed),
            "tower residue: an altered logarithmic certificate is rejected");
    }
    const auto residual=field.hermiteReduce(field.divide(one,factor),3);
    tests.expect(residual && residual.value->logarithmicPart.empty()
        && !residual.value->remainder.numerator.isZero(),
        "tower residue: a varying residue stays explicit without a non-elementarity claim");
    const auto high=field.add(field.power(l,8),field.divide(field.multiply(field.constant(Rational{BigInt{8}}),field.power(l,7)),x));
    const auto highRde=field.solve(one,high,2);
    tests.expect(highRde && field.equivalent(highRde.value->solution,field.power(l,8)),
        "tower polynomial RDE: degree-eight Log coefficients recurse into complete Q(x) equations");

    // Use a fresh budget for each independent certificate type.
    RationalTowerField bounds{{xs,ls},options};
    const auto bOne=bounds.constant(Rational{BigInt{1}}),bX=bounds.variable(0),bL=bounds.variable(1);
    bounds.setDerivative(1,bounds.divide(bOne,bX));
    const auto bFactor=bounds.add(bOne,bL),den=bounds.power(bFactor,2);
    const auto rhs=bounds.subtract(bounds.divide(bL,den),bounds.divide(bounds.constant(Rational{BigInt{2}}),bounds.multiply(bX,bounds.power(bFactor,3))));
    const auto bound=bounds.boundNormalDenominator(bL,rhs,2);
    tests.expect(bound && bound.value->exactVerified && bounds.equivalent(bound.value->denominator,den)
        && bound.value->upperDegreeBound==std::optional<std::size_t>{0},
        "tower RDE: normal valuations and a dominating leading term certify the denominator and upper degree");
    const auto boundedSolution=bounds.solve(bL,rhs,2);
    tests.expect(boundedSolution && boundedSolution.value->normalDenominator.has_value()
        && boundedSolution.value->upperDegreeBound==std::optional<std::size_t>{0}
        && bounds.equivalent(boundedSolution.value->solution,bounds.divide(bOne,den)),
        "tower RDE: the proved normal denominator is used by the exact linear system");
    RationalTowerField special{{xs,es},options};
    special.setDerivative(1,special.variable(1));
    const auto specialBound=special.boundNormalDenominator(special.constant(Rational{BigInt{1}}),
        special.divide(special.constant(Rational{BigInt{1}}),special.variable(1)),2);
    tests.expect(!specialBound && specialBound.failure==RischFailure::NonNormalDifferentialFactor,
        "tower RDE: a special exponential pole is excluded from the normal denominator proof");

    const auto p=polynomial({1,1,0,1});
    bool radicalGrid=true;
    for(std::size_t m=3;m<=8;++m) {
        std::vector<RationalFunction> relation(m+1); relation[0]={scale(p,-1),polynomial({1})}; relation[m]=rationalFunction({1});
        AlgebraicDifferentialField algebraic{relation,options};
        const RationalFunction h{polynomial({1,1}),polynomial({1,0,1})};
        for(std::size_t j=1;j<m;++j) {
            AlgebraicDifferentialElement target; target.coefficients.resize(j+1); target.coefficients[j]=h;
            const RationalFunction delta{scale(differentiateRationalPolynomialExact(p),static_cast<std::int64_t>(j)),scale(p,static_cast<std::int64_t>(m))};
            AlgebraicDifferentialElement rhsElement;rhsElement.coefficients.resize(j+1);
            rhsElement.coefficients[j]=addRationalFunctionsExact(differentiateRationalFunctionExact(h),multiplyRationalFunctionsExact(delta,h));
            const auto solution=algebraic.solve({},rhsElement);
            radicalGrid=radicalGrid && algebraic.valid() && solution && algebraic.equivalent(*solution.value,target);
        }
    }
    tests.expect(radicalGrid,"algebraic RDE: twenty-seven independent pure-radical coordinates of degrees three through eight close exactly");

    // Handle nonbinomial p(x,y)=y^3-x*y-1 in addition to binomial y^m=P(x).
    AlgebraicDifferentialField cubic{{rationalFunction({-1}),rationalFunction({0,-1}),{},rationalFunction({1})},options};
    const auto y=cubic.generator(),cx=cubic.constant(rationalFunction({0,1})),cOne=cubic.constant(rationalFunction({1}));
    const auto y2=cubic.multiply(y,y),y3=cubic.multiply(y2,y);
    tests.expect(cubic.valid() && cubic.equivalent(y3,cubic.add(cubic.multiply(cx,y),cOne)),
        "general algebraic relation: reduction modulo y^3-x*y-1 is exact");
    const auto inverseY=cubic.inverse(y);
    tests.expect(inverseY && cubic.equivalent(*inverseY,cubic.add(y2,cubic.constant(rationalFunction({0,-1})))),
        "general algebraic relation: Euclid proves y^-1=y^2-x");
    const auto py=cubic.add(cubic.multiply(cubic.constant(rationalFunction({3})),y2),cubic.constant(rationalFunction({0,-1})));
    const auto inversePy=cubic.inverse(py);
    tests.expect(inversePy && cubic.equivalent(cubic.derivative(y),cubic.multiply(y,*inversePy)),
        "general algebraic relation: Dy=-p_x/p_y agrees with an independently formed implicit derivative");
    const auto h=cubic.multiply(y,cubic.constant(rationalFunction({1},{1,1})));
    const auto inputGeneral=cubic.derivative(h);
    const auto solutionGeneral=cubic.solve({},inputGeneral);
    tests.expect(solutionGeneral && cubic.equivalent(*solutionGeneral.value,h),
        "general algebraic relation: a coupled rational candidate is exactly certified");
    if(solutionGeneral)tests.expect(!cubic.equivalent(cubic.derivative(cubic.add(*solutionGeneral.value,y)),inputGeneral),
        "general algebraic relation: a changed primitive cannot pass the derivative identity");
    AlgebraicDifferentialField nonreduced{{rationalFunction({0,0,1}),{},rationalFunction({0,-2}),{},rationalFunction({1})},options};
    tests.expect(!nonreduced.valid(),"general algebraic relation: a repeated relation with noninvertible p_y is rejected");
    AlgebraicDifferentialField product{{rationalFunction({-1}),{},rationalFunction({1})},options};
    tests.expect(product.valid() && !product.inverse(product.add(product.generator(),product.constant(rationalFunction({-1})))),
        "square-free quotient algebra: a zero divisor is never assigned an inverse");
    RischOptions limited=options;limited.maximumRdeSteps=0;
    AlgebraicDifferentialField stopped{{{scale(p,-1),polynomial({1})},{},{},rationalFunction({1})},limited};
    AlgebraicDifferentialElement budgetInput;budgetInput.coefficients.resize(2);budgetInput.coefficients[1]=rationalFunction({1});
    const auto budgetResult=stopped.solve({},budgetInput);
    tests.expect(!budgetResult && budgetResult.failure==RischFailure::RdeStepLimit,
        "general algebraic RDE: a work limit is reported separately from unsupported or non-elementary cases");
}

void runSharedPolynomialKernelTests(TestRunner& tests) {
    const RationalPolynomial value = polynomial({1, 2, 3});
    tests.expect(
        same(
            symbolic::risch::shiftRationalPolynomialExact(value, 2),
            polynomial({17, 14, 3})),
        "shared Q[x] kernel: exact positive polynomial shift");
    tests.expect(
        same(
            symbolic::risch::shiftRationalPolynomialExact(value, -1),
            polynomial({2, -4, 3})),
        "shared Q[x] kernel: exact negative polynomial shift");
}

[[nodiscard]] std::size_t countCalls(
    const expression::Expr& expression,
    const evaluation::BuiltinRegistry& builtins,
    evaluation::BuiltinId id) {
    std::size_t count = builtins.isCallTo(expression, id) ? 1 : 0;
    if (expression.isCall())
        for (const expression::Expr& argument : expression.asCall().arguments)
            count += countCalls(argument, builtins, id);
    return count;
}

void runDifferentialTowerTests(TestRunner& tests) {
    symbols::SymbolTable symbols;
    const expression::Symbol x = symbols.intern("x");
    const expression::Symbol t = symbols.intern("t");
    const expression::Symbol e = symbols.intern("e");
    symbolic::risch::DifferentialTower tower{x, 2};

    const auto primitive = tower.appendPrimitive(
        t, expression::Expr{x},
        expression::Expr{numeric::Number{BigInt{1}}});
    tests.expect(
        primitive && primitive.level == 1 && tower.depth() == 1,
        "Risch tower: appends a primitive extension with a stable level");

    const auto exponential = tower.appendExponential(
        e, expression::Expr{t}, expression::Expr{t});
    tests.expect(
        exponential && exponential.level == 2
            && tower.extensions().back().kind()
                == symbolic::risch::DifferentialExtensionKind::Exponential,
        "Risch tower: appends an exponential extension over the lower field");

    const auto duplicate = tower.appendPrimitive(
        t, expression::Expr{x}, expression::Expr{x});
    tests.expect(
        duplicate.error
            == symbolic::risch::DifferentialTowerError::DuplicateGenerator,
        "Risch tower: rejects duplicate generators");

    symbolic::risch::DifferentialTower selfDependent{x};
    const auto self = selfDependent.appendPrimitive(
        t, expression::Expr{x}, expression::Expr{t});
    tests.expect(
        self.error
            == symbolic::risch::DifferentialTowerError::SelfDependentDefinition,
        "Risch tower: rejects a derivative outside the lower field");
}

void runHermiteTests(TestRunner& tests) {
    const RationalPolynomial quadratic = polynomial({1, 0, 1});
    const RationalPolynomial denominator = multiply(
        multiply(quadratic, quadratic), quadratic);
    const symbolic::risch::RationalFunction input{
        polynomial({1}), denominator};
    const auto reduced = symbolic::risch::hermiteReduceRationalFunction(input);
    tests.expect(
        reduced && reduced.value->exactVerified
            && symbolic::risch::verifyHermiteReduction(input, *reduced.value),
        "Risch Hermite: verifies the derivative identity exactly");
    tests.expect(
        reduced && reduced.value->squareFreePart.denominator.degree() == 2,
        "Risch Hermite: lowers a repeated cubic power to a square-free denominator");

    const RationalPolynomial linear = polynomial({-1, 1});
    const RationalPolynomial mixedDenominator = multiply(
        multiply(linear, linear), denominator);
    const symbolic::risch::RationalFunction mixed{
        polynomial({2, 0, 0, 0, 1}), mixedDenominator};
    const auto mixedReduction = symbolic::risch::hermiteReduceRationalFunction(mixed);
    tests.expect(
        mixedReduction && mixedReduction.value->exactVerified,
        "Risch Hermite: combines CRT blocks without losing its certificate");
}

void runLrtTests(TestRunner& tests) {
    const symbolic::risch::RationalFunction linear{
        polynomial({3}), polynomial({-2, 1})};
    const auto linearLrt = symbolic::risch::lazardRiobooTrager(linear);
    tests.expect(
        linearLrt && linearLrt.value->exactVerified
            && linearLrt.value->logarithmicTerms.size() == 1
            && same(
                linearLrt.value->logarithmicTerms.front().residuePolynomial,
                polynomial({-3, 1})),
        "Risch LRT: handles a constant residue equation for a linear pole");

    // For D=(x^2-1)(x^2-4), residues at +/-1 are 1 and residues at +/-2 are 2.
    const symbolic::risch::RationalFunction grouped{
        polynomial({0, -12, 0, 6}),
        polynomial({4, 0, -5, 0, 1})};
    const auto lrt = symbolic::risch::lazardRiobooTrager(grouped);
    tests.expect(
        lrt && lrt.value->exactVerified
            && symbolic::risch::verifyLrtResult(grouped, *lrt.value),
        "Risch LRT: verifies resultant and quotient-ring divisibility");
    tests.expect(
        lrt && lrt.value->logarithmicTerms.size() == 1
            && lrt.value->logarithmicTerms.front().poleMultiplicity == 2
            && same(
                lrt.value->logarithmicTerms.front().residuePolynomial,
                polynomial({2, -3, 1})),
        "Risch LRT: groups conjugate equal-multiplicity residues compactly");

    bool generatedFamiliesVerified = true;
    for (std::int64_t degree = 2; degree <= 6; ++degree) {
        std::vector<RationalPolynomial> factors;
        RationalPolynomial generatedDenominator = polynomial({1});
        for (std::int64_t root = 1; root <= degree; ++root) {
            factors.push_back(polynomial({-root, 1}));
            generatedDenominator = multiply(
                generatedDenominator, factors.back());
        }
        RationalPolynomial generatedNumerator;
        for (std::int64_t omitted = 0; omitted < degree; ++omitted) {
            RationalPolynomial cofactor = polynomial({1});
            for (std::int64_t index = 0; index < degree; ++index)
                if (index != omitted)
                    cofactor = multiply(
                        cofactor, factors[static_cast<std::size_t>(index)]);
            generatedNumerator = add(
                generatedNumerator,
                scale(cofactor, 1 + omitted % 3));
        }
        const symbolic::risch::RationalFunction generated{
            generatedNumerator, generatedDenominator};
        const auto generatedLrt =
            symbolic::risch::lazardRiobooTrager(generated);
        generatedFamiliesVerified = generatedFamiliesVerified
            && generatedLrt && generatedLrt.value->exactVerified
            && symbolic::risch::verifyLrtResult(
                generated, *generatedLrt.value);
    }
    tests.expect(
        generatedFamiliesVerified,
        "Risch LRT: certifies generated equal-residue families through degree six");

    // Bronstein's LRT example has monic resultant (z^2+1/4)^3.
    const symbolic::risch::RationalFunction bronstein{
        polynomial({6, 0, -3, 0, 1}),
        polynomial({4, 0, 5, 0, -5, 0, 1})};
    const auto algebraic = symbolic::risch::lazardRiobooTrager(bronstein);
    const Rational quarter{BigInt{1}, BigInt{4}};
    tests.expect(
        algebraic && algebraic.value->logarithmicTerms.size() == 1
            && algebraic.value->logarithmicTerms.front().poleMultiplicity == 3
            && same(
                algebraic.value->logarithmicTerms.front().residuePolynomial,
                RationalPolynomial{{quarter, Rational{BigInt{0}}, Rational{BigInt{1}}}}),
        "Risch LRT: represents algebraic residues without expanding individual roots");

    const symbolic::risch::RischResult integrated =
        symbolic::risch::integrateRationalRisch(bronstein);
    tests.expect(
        integrated.status == symbolic::risch::RischResultStatus::Elementary
            && integrated.exactVerified && integrated.rational.has_value(),
        "Risch result: marks a certified rational integral elementary");

    symbolic::risch::RischOptions limited;
    limited.maximumLrtDegree = 3;
    const symbolic::risch::RischResult stopped =
        symbolic::risch::integrateRationalRisch(bronstein, limited);
    tests.expect(
        stopped.status == symbolic::risch::RischResultStatus::ResourceLimit
            && stopped.failure == symbolic::risch::RischFailure::DegreeLimit,
        "Risch result: reports a resource limit instead of non-elementarity");

    symbols::SymbolTable symbols;
    const evaluation::BuiltinRegistry builtins =
        evaluation::BuiltinRegistry::defaults(symbols);
    const mathematics::MathRegistry mathRegistry =
        mathematics::MathRegistry::defaults(symbols, builtins);
    const mathematics::AngleSemantics angles;
    const expression::Symbol x = symbols.intern("x");
    const auto materialized = symbolic::risch::materializeLrtLogarithms(
        bronstein, *algebraic.value, x, builtins, mathRegistry, angles);
    tests.expect(
        materialized
            && countCalls(*materialized.value, builtins, evaluation::BuiltinId::Log)
                == 2,
        "Risch LRT: materializes one logarithm per algebraic residue, not per pole");
    symbolic::risch::LrtResult uncertified = *algebraic.value;
    uncertified.exactVerified = false;
    const auto rejected = symbolic::risch::materializeLrtLogarithms(
        bronstein, uncertified, x, builtins, mathRegistry, angles);
    tests.expect(
        !rejected
            && rejected.failure == symbolic::risch::RischFailure::CertificateFailed,
        "Risch LRT: refuses to materialize an uncertified residue decomposition");
}

void runTowerRecognizerTests(TestRunner& tests) {
    symbols::SymbolTable symbols;
    const evaluation::BuiltinRegistry builtins =
        evaluation::BuiltinRegistry::defaults(symbols);
    const mathematics::MathRegistry mathRegistry =
        mathematics::MathRegistry::defaults(symbols, builtins);
    const mathematics::AngleSemantics angles;
    const expression::Symbol x = symbols.intern("x");
    const expression::Expr logX = expression::Expr::call(
        builtins.symbol(evaluation::BuiltinId::Log), {expression::Expr{x}});
    const expression::Expr exponential = expression::Expr::call(
        builtins.symbol(evaluation::BuiltinId::Exp), {
            expression::Expr::call(
                builtins.symbol(evaluation::BuiltinId::Multiply),
                {expression::Expr{x}, logX})});
    const expression::Expr input = expression::Expr::call(
        builtins.symbol(evaluation::BuiltinId::Add), {logX, exponential});
    const auto recognized = symbolic::risch::recognizeDifferentialTower(
        input, x, symbols, builtins, mathRegistry, angles);
    tests.expect(
        recognized.complete() && recognized.tower.depth() == 2
            && recognized.tower.extensions()[0].kind()
                == symbolic::risch::DifferentialExtensionKind::Primitive
            && recognized.tower.extensions()[1].kind()
                == symbolic::risch::DifferentialExtensionKind::Exponential,
        "Risch tower recognizer: builds nested Log/Exp extensions bottom-up");
    tests.expect(
        symbolic::containsSymbol(
            recognized.tower.extensions()[1].differentialCoefficient(),
            recognized.tower.extensions()[0].generator())
            && !symbolic::containsSymbol(
                recognized.tower.extensions()[1].differentialCoefficient(),
                recognized.tower.extensions()[1].generator()),
        "Risch tower recognizer: rewrites logarithmic derivatives into the lower field");

    const expression::Expr duplicated = expression::Expr::call(
        builtins.symbol(evaluation::BuiltinId::Add), {logX, logX});
    const auto reused = symbolic::risch::recognizeDifferentialTower(
        duplicated, x, symbols, builtins, mathRegistry, angles);
    tests.expect(
        reused.complete() && reused.tower.depth() == 1,
        "Risch tower recognizer: reuses structurally equal generators");

    const expression::Expr unsupported = expression::Expr::call(
        builtins.symbol(evaluation::BuiltinId::Log), {
            expression::Expr::call(
                builtins.symbol(evaluation::BuiltinId::Sin),
                {expression::Expr{x}})});
    const auto partial = symbolic::risch::recognizeDifferentialTower(
        unsupported, x, symbols, builtins, mathRegistry, angles);
    tests.expect(
        partial.status
            == symbolic::risch::DifferentialTowerRecognitionStatus::Partial
            && partial.tower.depth() == 0,
        "Risch tower recognizer: leaves non-rational derivatives unsupported");

    symbolic::risch::DifferentialTowerRecognitionOptions oneLevel;
    oneLevel.maximumTowerDepth = 1;
    const auto limited = symbolic::risch::recognizeDifferentialTower(
        exponential, x, symbols, builtins, mathRegistry, angles, oneLevel);
    tests.expect(
        limited.status
            == symbolic::risch::DifferentialTowerRecognitionStatus::ResourceLimit
            && limited.tower.depth() == 1,
        "Risch tower recognizer: reports its depth boundary without discarding lower levels");

    const auto expScaled = [&](const Rational& scale) {
        return expression::Expr::call(builtins.symbol(evaluation::BuiltinId::Exp), {
            expression::Expr::call(builtins.symbol(evaluation::BuiltinId::Multiply), {
                expression::Expr{numeric::Number{scale}}, expression::Expr{x}})});
    };
    const auto commensurate = symbolic::risch::recognizeDifferentialTower(
        expression::Expr::call(builtins.symbol(evaluation::BuiltinId::Add), {
            expScaled(Rational{BigInt{2}}), expScaled(Rational{BigInt{3}}),
            expScaled(Rational{BigInt{-1}})}), x, symbols, builtins, mathRegistry, angles);
    tests.expect(commensurate.complete() && commensurate.tower.depth() == 1,
        "Risch tower: merges commensurate positive and negative exponents without an existing base generator");
    const auto fractional = symbolic::risch::recognizeDifferentialTower(
        expression::Expr::call(builtins.symbol(evaluation::BuiltinId::Add), {
            expScaled(Rational{BigInt{1}, BigInt{2}}), expScaled(Rational{BigInt{1}})}),
        x, symbols, builtins, mathRegistry, angles);
    tests.expect(fractional.complete() && fractional.tower.depth() == 1,
        "Risch tower: uses a common exact Rational exponent without a fractional generator power");
    const auto differentArguments = symbolic::risch::recognizeDifferentialTower(
        expression::Expr::call(builtins.symbol(evaluation::BuiltinId::Add), {
            expScaled(Rational{BigInt{1}}), expression::Expr::call(
                builtins.symbol(evaluation::BuiltinId::Exp), {
                    expression::Expr::call(builtins.symbol(evaluation::BuiltinId::Power), {
                        expression::Expr{x}, expression::Expr{numeric::Number{BigInt{2}}}})})}),
        x, symbols, builtins, mathRegistry, angles);
    tests.expect(differentArguments.complete() && differentArguments.tower.depth() == 2,
        "Risch tower: does not merge unrelated x and x-squared exponential arguments");
}

[[nodiscard]] symbolic::risch::DifferentialPolynomial multiplyDifferentialForTest(
    const symbolic::risch::DifferentialPolynomial& lhs,
    const symbolic::risch::DifferentialPolynomial& rhs) {
    std::vector<symbolic::risch::RationalFunction> coefficients(lhs.degree() + rhs.degree() + 1);
    for (std::size_t i = 0; i <= lhs.degree(); ++i)
        for (std::size_t j = 0; j <= rhs.degree(); ++j)
            coefficients[i + j] = symbolic::risch::addRationalFunctionsExact(
                coefficients[i + j], symbolic::risch::multiplyRationalFunctionsExact(
                    lhs.coefficient(i), rhs.coefficient(j)));
    return symbolic::risch::DifferentialPolynomial{std::move(coefficients)};
}

[[nodiscard]] symbolic::risch::DifferentialPolynomial subtractDifferentialForTest(
    const symbolic::risch::DifferentialPolynomial& lhs,
    const symbolic::risch::DifferentialPolynomial& rhs) {
    std::vector<symbolic::risch::RationalFunction> coefficients(
        std::max(lhs.coefficients().size(), rhs.coefficients().size()));
    for (std::size_t i = 0; i < coefficients.size(); ++i)
        coefficients[i] = symbolic::risch::subtractRationalFunctionsExact(
            lhs.coefficient(i), rhs.coefficient(i));
    return symbolic::risch::DifferentialPolynomial{std::move(coefficients)};
}

void runExponentialRationalTests(TestRunner& tests) {
    using namespace symbolic::risch;
    const RationalPolynomial unluckyCommon{{Rational{BigInt{1}}, Rational{}, Rational{}, Rational{},
        Rational{BigInt{2147483647}}}};
    const auto unluckyGcd = gcdRationalPolynomialsMonic(
        multiplyRationalPolynomialsExact(unluckyCommon, polynomial({1, 1})),
        multiplyRationalPolynomialsExact(unluckyCommon, polynomial({1, 0, 1})));
    tests.expect(unluckyGcd.coefficients()
            == monicRationalPolynomialExact(unluckyCommon).coefficients(),
        "Risch coefficient gcd: an unlucky modular leading coefficient cannot falsely certify coprimality");
    const RationalPolynomial rationalCommon{{Rational{BigInt{1}, BigInt{7}}, Rational{},
        Rational{BigInt{2}, BigInt{9}}, Rational{}, Rational{BigInt{3}, BigInt{11}}}};
    const auto rationalGcd = gcdRationalPolynomialsMonic(
        multiplyRationalPolynomialsExact(rationalCommon, polynomial({1, 1})),
        multiplyRationalPolynomialsExact(rationalCommon, polynomial({3, 0, 1})));
    tests.expect(rationalGcd.coefficients()
            == monicRationalPolynomialExact(rationalCommon).coefficients(),
        "Risch coefficient gcd: primitive integer remainders preserve Rational polynomial factors");
    const DifferentialPolynomial oneT{{rationalFunction({1})}};
    const DifferentialPolynomial t{{rationalFunction({0}), rationalFunction({1})}};
    const DifferentialPolynomial shifted{{rationalFunction({0, 1}), rationalFunction({1})}};
    const std::vector<DifferentialPolynomial> denominators{
        shifted,
        DifferentialPolynomial{{rationalFunction({1}), rationalFunction({0, 1}), rationalFunction({1})}},
        multiplyDifferentialForTest(shifted,
            DifferentialPolynomial{{rationalFunction({1, 1}), rationalFunction({1})}}),
        multiplyDifferentialForTest(t, shifted)};
    const std::vector<DifferentialPolynomial> numerators{
        DifferentialPolynomial{{rationalFunction({1, 1}), rationalFunction({1})}},
        DifferentialPolynomial{{rationalFunction({0, 1}), rationalFunction({1}), rationalFunction({1})}}};
    bool generatedVerified = true;
    std::size_t generatedCount = 0;
    for (const RationalFunction& coefficient : {rationalFunction({1}), rationalFunction({0, 2})}) {
        const DifferentialDerivation derivation{DifferentialExtensionKind::Exponential, coefficient};
        for (const DifferentialPolynomial& denominator : denominators) {
            DifferentialPolynomial power = oneT;
            for (std::size_t multiplicity = 1; multiplicity <= 3; ++multiplicity) {
                power = multiplyDifferentialForTest(power, denominator);
                for (const DifferentialPolynomial& numerator : numerators) {
                    // Generate inputs using independent public differentiation rather than the rational-reduction verifier.
                    const auto dn = differentiateDifferentialPolynomial(numerator, derivation);
                    const auto dd = differentiateDifferentialPolynomial(power, derivation);
                    if (!dn || !dd) {
                        generatedVerified = false;
                        continue;
                    }
                    const DifferentialRationalFunction input{
                        subtractDifferentialForTest(
                            multiplyDifferentialForTest(*dn.value, power),
                            multiplyDifferentialForTest(numerator, *dd.value)),
                        multiplyDifferentialForTest(power, power)};
                    const auto reduced = reduceExponentialRationalFunction(input, coefficient);
                    generatedVerified = generatedVerified && reduced
                        && reduced.value->exactVerified && reduced.value->residualPart.empty()
                        && verifyExponentialRationalReduction(input, coefficient, *reduced.value);
                    ++generatedCount;
                }
            }
        }
    }
    tests.expect(generatedVerified && generatedCount == 48,
        "Risch exponential rational: certifies 48 generated rational primitives with repeated and mixed poles");

    const DifferentialRationalFunction quadratic{
        t, DifferentialPolynomial{{rationalFunction({1}), rationalFunction({1}), rationalFunction({1})}}};
    const auto constantField = reduceExponentialRationalFunction(quadratic, rationalFunction({1}));
    tests.expect(constantField && constantField.value->exactVerified
        && constantField.value->residualPart.empty()
        && constantField.value->constantFieldIntegrals.size() == 1,
        "Risch exponential rational: certifies the exact Q(t) substitution for an irreducible quadratic residue");

    const DifferentialRationalFunction shiftedQuadratic{
        DifferentialPolynomial{{rationalFunction({1}), rationalFunction({1})}},
        DifferentialPolynomial{{rationalFunction({1, 0, 1}), rationalFunction({0, 2}), rationalFunction({1})}}};
    const auto quadraticShift = reduceExponentialRationalFunction(shiftedQuadratic, rationalFunction({1}));
    tests.expect(quadraticShift && quadraticShift.value->exactVerified
        && quadraticShift.value->residualPart.empty()
        && quadraticShift.value->constantFieldIntegrals.size() == 1,
        "Risch exponential rational: recognizes a shifted quadratic in expanded x-dependent form");

    // Distinct rational logarithmic residues occur in x-dependent factors. Sampling proposes constants,
    // and a coefficient-field gcd certifies each candidate.
    const DifferentialPolynomial other{{rationalFunction({1, 2}), rationalFunction({1})}};
    const DifferentialDerivation derivation{DifferentialExtensionKind::Exponential, rationalFunction({1})};
    const auto dFirst = differentiateDifferentialPolynomial(shifted, derivation);
    const auto dOther = differentiateDifferentialPolynomial(other, derivation);
    auto firstNumerator = *dFirst.value;
    auto secondNumerator = *dOther.value;
    std::vector<RationalFunction> firstCoefficients, secondCoefficients;
    for (const auto& coefficient : firstNumerator.coefficients())
        firstCoefficients.push_back(multiplyRationalFunctionsExact(coefficient,
            RationalFunction{RationalPolynomial{{Rational{BigInt{123}, BigInt{127}}}}, polynomial({1})}));
    for (const auto& coefficient : secondNumerator.coefficients())
        secondCoefficients.push_back(multiplyRationalFunctionsExact(coefficient,
            RationalFunction{RationalPolynomial{{Rational{BigInt{-89}, BigInt{97}}}}, polynomial({1})}));
    const DifferentialRationalFunction distinctLogs{
        subtractDifferentialForTest(
            multiplyDifferentialForTest(DifferentialPolynomial{std::move(firstCoefficients)}, other),
            multiplyDifferentialForTest(DifferentialPolynomial{std::move(secondCoefficients)}, shifted)),
        multiplyDifferentialForTest(shifted, other)};
    auto logs = reduceExponentialRationalFunction(distinctLogs, rationalFunction({1}));
    tests.expect(logs && logs.value->exactVerified && logs.value->residualPart.empty()
        && logs.value->logarithmicPart.size() == 2,
        "Risch exponential rational: separates distinct large Rational residues over Q(x) exactly");
    if (logs && !logs.value->logarithmicPart.empty()) {
        logs.value->logarithmicPart[0].coefficient += Rational{BigInt{1}};
        tests.expect(!verifyExponentialRationalReduction(distinctLogs, rationalFunction({1}), *logs.value),
            "Risch exponential rational: rejects a tampered logarithmic residue certificate");
    }

    const auto unresolved = reduceExponentialRationalFunction({oneT, shifted}, rationalFunction({1}));
    tests.expect(unresolved && unresolved.value->exactVerified && !unresolved.value->residualPart.empty(),
        "Risch exponential rational: retains an unproved x-dependent residue without a non-elementarity claim");
    RischOptions limited;
    limited.maximumHermiteDegree = 1;
    const auto degreeStop = reduceExponentialRationalFunction(quadratic, rationalFunction({1}), limited);
    tests.expect(!degreeStop && degreeStop.failure == RischFailure::DegreeLimit,
        "Risch exponential rational: checks the input degree before coefficient-field expansion");
    limited = RischOptions{};
    limited.maximumDifferentialOperations = 1;
    const auto workStop = reduceExponentialRationalFunction(quadratic, rationalFunction({1}), limited);
    tests.expect(!workStop && workStop.failure == RischFailure::DifferentialOperationLimit,
        "Risch exponential rational: terminates with an explicit differential work limit");
}

void runDifferentialReductionTests(TestRunner& tests) {
    using symbolic::risch::DifferentialExtensionKind;
    using symbolic::risch::DifferentialPolynomial;
    const symbolic::risch::DifferentialDerivation primitiveLog{
        DifferentialExtensionKind::Primitive,
        rationalFunction({1}, {0, 1})};
    const DifferentialPolynomial t{{
        rationalFunction({0}), rationalFunction({1})}};
    const auto normal = symbolic::risch::classifyDifferentialPolynomial(
        t, primitiveLog);
    tests.expect(
        normal && normal.value->exactVerified
            && normal.value->classification
                == symbolic::risch::DifferentialPolynomialClass::Normal,
        "Risch differential reduction: classifies Log[x] as a normal generator");

    const auto reduced = symbolic::risch::hermiteReduceNormalDifferentialPower(
        DifferentialPolynomial{{rationalFunction({1})}}, t, 2, primitiveLog);
    tests.expect(
        reduced && reduced.value->steps == 1
            && reduced.value->exactVerified
            && symbolic::risch::verifyNormalDifferentialReduction(
                DifferentialPolynomial{{rationalFunction({1})}},
                t, 2, primitiveLog, *reduced.value),
        "Risch differential reduction: verifies a primitive normal Hermite step");

    const symbolic::risch::DifferentialDerivation exponential{
        DifferentialExtensionKind::Exponential,
        rationalFunction({1})};
    const auto special = symbolic::risch::classifyDifferentialPolynomial(
        t, exponential);
    tests.expect(
        special && special.value->classification
            == symbolic::risch::DifferentialPolynomialClass::Special,
        "Risch differential reduction: classifies an exponential generator as special");

    const DifferentialPolynomial mixedFactor{{
        rationalFunction({0}), rationalFunction({1}), rationalFunction({1})}};
    const auto mixed = symbolic::risch::classifyDifferentialPolynomial(
        mixedFactor, exponential);
    tests.expect(
        mixed && mixed.value->classification
            == symbolic::risch::DifferentialPolynomialClass::Mixed,
        "Risch differential reduction: detects mixed normal/special factors");

    const auto stopped = symbolic::risch::hermiteReduceNormalDifferentialPower(
        DifferentialPolynomial{{rationalFunction({1})}}, t, 2, exponential);
    tests.expect(
        !stopped
            && stopped.failure
                == symbolic::risch::RischFailure::NonNormalDifferentialFactor,
        "Risch differential reduction: does not misclassify special factors as non-elementary");

    symbolic::risch::RischOptions limited;
    limited.maximumDifferentialOperations = 1;
    const auto budgetStop = symbolic::risch::classifyDifferentialPolynomial(
        t, primitiveLog, limited);
    tests.expect(
        !budgetStop
            && budgetStop.failure
                == symbolic::risch::RischFailure::DifferentialOperationLimit,
        "Risch differential reduction: bounds exact coefficient-field work explicitly");
}

void runRationalDifferentialEquationTests(TestRunner& tests) {
    using symbolic::risch::DifferentialPolynomial;
    using symbolic::risch::ExponentialLaurentTerm;
    const auto polynomialRde =
        symbolic::risch::solveRationalDifferentialEquation(
            rationalFunction({1}), rationalFunction({0, 1}));
    tests.expect(
        polynomialRde && polynomialRde.value->exactVerified
            && symbolic::risch::equivalentRationalFunctions(
                polynomialRde.value->solution,
                rationalFunction({-1, 1})),
        "Risch RDE: solves a polynomial hyperexponential coefficient equation exactly");

    const auto repeatedPole =
        symbolic::risch::solveRationalDifferentialEquation(
            rationalFunction({0}), rationalFunction({1}, {0, 0, 1}));
    tests.expect(
        repeatedPole && repeatedPole.value->exactVerified
            && symbolic::risch::equivalentRationalFunctions(
                repeatedPole.value->solution,
                rationalFunction({-1}, {0, 1})),
        "Risch RDE: derives and verifies a repeated-pole normal denominator");

    const auto weaklyNormalized =
        symbolic::risch::solveRationalDifferentialEquation(
            rationalFunction({1}, {0, 1}), rationalFunction({1}));
    const Rational half{BigInt{1}, BigInt{2}};
    tests.expect(
        weaklyNormalized && weaklyNormalized.value->exactVerified
            && weaklyNormalized.value->weakNormalizer.degree() == 1
            && symbolic::risch::equivalentRationalFunctions(
                weaklyNormalized.value->solution,
                symbolic::risch::RationalFunction{
                    RationalPolynomial{{Rational{BigInt{0}}, half}},
                    polynomial({1})}),
        "Risch RDE: removes a positive integral residue before degree bounding");

    const auto noSolution =
        symbolic::risch::solveRationalDifferentialEquation(
            rationalFunction({1}), rationalFunction({1}, {0, 1}));
    tests.expect(
        !noSolution
            && noSolution.failure
                == symbolic::risch::RischFailure::NoRationalSolution,
        "Risch RDE: proves an inconsistent bounded coefficient system has no rational solution");

    const std::vector<symbolic::risch::RationalFunction> coefficients{
        rationalFunction({0}),
        rationalFunction({1}),
        rationalFunction({1}, {0, 1}),
        rationalFunction({2}, {0, 1}),
        rationalFunction({-1}, {0, 1}),
        rationalFunction({0, 1}, {1, 0, 1}),
        rationalFunction({0, 2}, {1, 0, 1}),
        rationalFunction({1}, {0, 0, 1})};
    const std::vector<symbolic::risch::RationalFunction> knownSolutions{
        rationalFunction({1, 1}),
        rationalFunction({1}, {0, 1}),
        rationalFunction({1}, {1, 0, 1}),
        rationalFunction({1, 1}, {1, 0, 1})};
    bool generatedRdesVerified = true;
    for (const auto& coefficient : coefficients) {
        for (const auto& knownSolution : knownSolutions) {
            const auto rightHandSide =
                symbolic::risch::addRationalFunctionsExact(
                    symbolic::risch::differentiateRationalFunctionExact(
                        knownSolution),
                    symbolic::risch::multiplyRationalFunctionsExact(
                        coefficient, knownSolution));
            const auto generated =
                symbolic::risch::solveRationalDifferentialEquation(
                    coefficient, rightHandSide);
            generatedRdesVerified = generatedRdesVerified
                && generated && generated.value->exactVerified
                && symbolic::risch::verifyRationalDifferentialEquation(
                    coefficient, rightHandSide, *generated.value);
        }
    }
    tests.expect(
        generatedRdesVerified,
        "Risch RDE: recovers and certifies a generated rational-solution grid");

    symbolic::risch::RischOptions matrixLimited;
    matrixLimited.maximumRdeMatrixEntries = 1;
    const auto matrixStop =
        symbolic::risch::solveRationalDifferentialEquation(
            rationalFunction({1}), rationalFunction({0, 1}), matrixLimited);
    tests.expect(
        !matrixStop
            && matrixStop.failure
                == symbolic::risch::RischFailure::RdeMatrixSizeLimit,
        "Risch RDE: reports its exact linear-system memory boundary");

    const auto limitedIntegral =
        symbolic::risch::limitedIntegrateRationalFunction(
            rationalFunction({2}, {0, 1}), rationalFunction({1}, {0, 1}));
    tests.expect(
        limitedIntegral && limitedIntegral.value->exactVerified
            && limitedIntegral.value->constantMultiple
                == Rational{BigInt{2}}
            && limitedIntegral.value->rationalPart.numerator.isZero(),
        "Risch primitive case: performs exact limited integration in Q(x)");

    const symbolic::risch::RationalFunction logarithmicDerivative =
        rationalFunction({1}, {0, 1});
    const symbolic::risch::DifferentialPolynomial primitiveInput{{
        rationalFunction({0}), logarithmicDerivative}};
    const auto primitive = symbolic::risch::reducePrimitivePolynomial(
        primitiveInput, logarithmicDerivative);
    tests.expect(
        primitive && primitive.value->exactVerified
            && primitive.value->polynomialPart.degree() == 2
            && primitive.value->lowerFieldRemainder.numerator.isZero(),
        "Risch primitive case: lowers a polynomial by limited leading-coefficient integration");

    using symbolic::risch::DifferentialRationalFunction;
    const DifferentialRationalFunction repeatedPrimitiveDenominator{
        DifferentialPolynomial{{
            rationalFunction({0}), rationalFunction({1})}},
        DifferentialPolynomial{{
            rationalFunction({1}), rationalFunction({2}),
            rationalFunction({1})}}};
    const auto primitiveRational =
        symbolic::risch::reducePrimitiveRationalFunction(
            repeatedPrimitiveDenominator, logarithmicDerivative);
    tests.expect(
        primitiveRational && primitiveRational.value->exactVerified
            && primitiveRational.value->rationalPart.size() == 1
            && primitiveRational.value->logarithmicPart.empty()
            && primitiveRational.value->residualPart.empty()
            && symbolic::risch::verifyPrimitiveRationalReduction(
                repeatedPrimitiveDenominator, logarithmicDerivative,
                *primitiveRational.value),
        "Risch primitive rational case: reduces a repeated polynomial denominator exactly");

    const DifferentialRationalFunction primitiveLogarithmicDerivative{
        DifferentialPolynomial{{
            rationalFunction({1}, {0, 1}),
            rationalFunction({2}, {0, 1})}},
        DifferentialPolynomial{{
            rationalFunction({1}), rationalFunction({1}),
            rationalFunction({1})}}};
    const auto primitiveLogarithm =
        symbolic::risch::reducePrimitiveRationalFunction(
            primitiveLogarithmicDerivative, logarithmicDerivative);
    tests.expect(
        primitiveLogarithm && primitiveLogarithm.value->exactVerified
            && primitiveLogarithm.value->logarithmicPart.size() == 1
            && primitiveLogarithm.value->logarithmicPart.front().coefficient
                == Rational{BigInt{1}}
            && primitiveLogarithm.value->residualPart.empty(),
        "Risch primitive rational case: recognizes an exact logarithmic derivative residue");

    const DifferentialRationalFunction unsupportedPrimitiveResidue{
        DifferentialPolynomial{{rationalFunction({1})}},
        DifferentialPolynomial{{
            rationalFunction({1}), rationalFunction({0}),
            rationalFunction({1})}}};
    const auto retainedPrimitiveResidue =
        symbolic::risch::reducePrimitiveRationalFunction(
            unsupportedPrimitiveResidue, logarithmicDerivative);
    tests.expect(
        retainedPrimitiveResidue
            && retainedPrimitiveResidue.value->exactVerified
            && retainedPrimitiveResidue.value->logarithmicPart.empty()
            && retainedPrimitiveResidue.value->residualPart.size() == 1,
        "Risch primitive rational case: retains an unproved residue instead of claiming non-elementarity");

    const std::vector<ExponentialLaurentTerm> laurentInput{
        {1, rationalFunction({0, 1})},
        {-1, rationalFunction({1})},
        {0, rationalFunction({3}, {1, 1})}};
    const auto exponential =
        symbolic::risch::reduceExponentialLaurentPolynomial(
            laurentInput, rationalFunction({1}));
    tests.expect(
        exponential && exponential.value->exactVerified
            && exponential.value->laurentPart.size() == 2
            && symbolic::risch::verifyExponentialLaurentReduction(
                laurentInput, rationalFunction({1}), *exponential.value),
        "Risch exponential case: reduces positive and negative Laurent powers through exact RDEs");
}

} // namespace

void runRischCoreTests(TestRunner& tests) {
    runSharedPolynomialKernelTests(tests);
    runDifferentialTowerTests(tests);
    runHermiteTests(tests);
    runLrtTests(tests);
    runTowerRecognizerTests(tests);
    runDifferentialReductionTests(tests);
    runRationalDifferentialEquationTests(tests);
    runExponentialRationalTests(tests);
    runNestedAndQuadraticFieldTests(tests);
    runGeneralTowerAndAlgebraicTests(tests);
    runCertifiedTowerRdeBoundaryTests(tests);
}

} // namespace mmcal::tests
