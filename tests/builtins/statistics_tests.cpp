// Regression tests for statistics.
#include "statistics_tests.hpp"
#include "builtins/statistics.hpp"

#include "error/error_message.hpp"
#include "formatting/expr_formatter.hpp"
#include "kernel/kernel_session.hpp"
#include "numeric/decimal_approximation.hpp"
#include "test_framework.hpp"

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

void runStatisticsTests(TestRunner& tests) {
    kernel::KernelSession session;

    tests.expectEqual(eval(session, "median[1,3,5]"), std::string{"3"},
        "odd median is exact");
    tests.expectEqual(eval(session, "median[{1,2,3,4}]"), std::string{"5/2"},
        "even median averages the middle pair exactly");
    tests.expectEqual(eval(session, "mode[1,2,2,3]"), std::string{"2"},
        "unique mode returns the modal value");
    tests.expectEqual(eval(session, "mode[1,1,2,2]"), std::string{"{1, 2}"},
        "tied modes are represented explicitly");
    tests.expectEqual(eval(session, "mode[1,2,3]"), std::string{"{}"},
        "a sample with no repeated value has no mode");
    tests.expectEqual(eval(session, "mode[{9,3,3,9,1}]"), std::string{"{9, 3}"},
        "mode reports tied values in order of first occurrence");
    tests.expectEqual(eval(session, "mode[{1/2,x,0.50,x,3}]"), std::string{"{1/2, x}"},
        "mode combines equal rational forms and preserves symbolic data");
    tests.expectEqual(eval(session, "mode[range[10000]]"), std::string{"{}"},
        "mode counts a large sample of distinct observations");

    tests.expectEqual(eval(session, "quantile[1/4,1,2,3,4,5,6,7]"), std::string{"5/2"},
        "quantile uses exact Type-7 linear interpolation");
    tests.expectEqual(eval(session, "percentile[50,{1,3,5}]"), std::string{"3"},
        "percentile maps 0..100 onto the quantile definition");
    tests.expectEqual(eval(session, "iqr[1,2,3,4]"), std::string{"3/2"},
        "IQR consistently uses Type-7 Q3-Q1");

    tests.expectEqual(eval(session, "var[1,2,3]"), std::string{"2/3"},
        "population variance remains rational");
    tests.expectEqual(eval(session, "vars[{1,2,3}]"), std::string{"1"},
        "sample variance accepts one vector");
    tests.expectEqual(eval(session, "stddev[1,2,3]"), std::string{"sqrt[6]/3"},
        "population standard deviation preserves a radical");
    tests.expectEqual(eval(session, "stddevs[{1,2,3}]"), std::string{"1"},
        "sample standard deviation is exact when possible");
    tests.expectEqual(eval(session, "geomean[1,4,1/32]"), std::string{"1/2"},
        "geometric mean uses exact roots");
    tests.expectEqual(eval(session, "harmmean[1,2,6]"), std::string{"9/5"},
        "harmonic mean remains rational");
    tests.expectEqual(eval(session, "rms[1,-1,1,-1]"), std::string{"1"},
        "RMS remains exact");

    tests.expectEqual(eval(session, "mad[1,1,2,2,4]"), std::string{"1"},
        "mad is median absolute deviation");
    tests.expectEqual(eval(session, "madR[1,2,3]"), std::string{"2/3"},
        "madR is mean absolute deviation about the arithmetic mean");
    tests.expectEqual(eval(session, "skew[1,2,3,4,5]"), std::string{"0"},
        "symmetric data has zero population moment skewness");
    tests.expectEqual(eval(session, "kurtp[-2,-1,0,1,2]"), std::string{"-13/10"},
        "kurtp is population excess kurtosis");
    tests.expectEqual(eval(session, "kurts[-2,-1,0,1,2]"), std::string{"-6/5"},
        "kurts uses unbiased Fisher sample excess kurtosis");

    tests.expectEqual(eval(session, "cv[10,10,10]"), std::string{"0"},
        "coefficient of variation is zero for a constant nonzero sample");
    tests.expectEqual(eval(session, "stderr[{1,2,3}]"), std::string{"sqrt[3]/3"},
        "standard error uses sample standard deviation divided by sqrt(n)");
    tests.expectEqual(eval(session, "zscore[5,3,1]"), std::string{"2"},
        "zscore is exact");

    tests.expectEqual(eval(session, "trimmean[1/5,1,2,100,3,4]"), std::string{"3"},
        "trimmean removes floor(p*n) observations from each tail");
    tests.expectEqual(eval(session, "winsor[1/5,1,2,100,3,4]"), std::string{"3"},
        "winsor returns the mean after symmetric winsorization");
    tests.expectEqual(eval(session, "winsorR[1/5,1,2,100,3,4]"), std::string{"{2, 2, 4, 3, 4}"},
        "winsorR returns clipped data in original order");

    tests.expectEqual(eval(session, "cov[{1,2,3},{2,4,6}]"), std::string{"4/3"},
        "population covariance is exact");
    tests.expectEqual(eval(session, "cov[1,2,3,2,4,6]"), std::string{"4/3"},
        "legacy even scalar covariance syntax splits observations in half");
    for (const std::string name : {"cov", "corr", "corrspearman"}) {
        for (const auto* arguments : {"[{1,2,3},5]", "[5,{1,2,3}]", "[{1},5]", "[5,{1}]"}) {
            tests.expect(evalError(session, name + arguments).type() == error::CalcErrorType::Type,
                name + " rejects mixed vector and scalar samples before indexing either sample");
        }
        tests.expect(evalError(session, name + "[{1,2},{3}]").type() == error::CalcErrorType::Domain,
            name + " rejects unequal vector lengths");
    }
    tests.expectEqual(eval(session, "cov[3,5]"), std::string{"0"},
        "two scalar arguments are valid singleton observations");
    tests.expectEqual(eval(session, "corr[{1,2,3},{2,4,6}]"), std::string{"1"},
        "Pearson correlation simplifies exactly");
    tests.expectEqual(eval(session, "corrspearman[{1,2,3},{10,20,30}]"), std::string{"1"},
        "Spearman correlation uses average ranks");
    tests.expectEqual(eval(session, "corrspearman[{1,1,2},{10,10,20}]"), std::string{"1"},
        "Spearman ranking handles ties exactly");
    tests.expectEqual(eval(session, "percentrank[3,1,2,3,4,5]"), std::string{"1/2"},
        "percentrank is exact at an observed value");
    tests.expectEqual(eval(session, "percentrank[5/2,1,2,3,4]"), std::string{"1/2"},
        "percentrank linearly interpolates between observations");
    tests.expectEqual(eval(session, "percentrank[2,1,2,2,3]"), std::string{"1/2"},
        "percentrank averages tied observed ranks");

    tests.expect(evalError(session, "quantile[-1/10,1,2,3]").type() == error::CalcErrorType::Domain,
        "quantile rejects p outside [0,1]");
    tests.expect(evalError(session, "geomean[-1,2]").type() == error::CalcErrorType::Domain,
        "real geometric mean rejects negative observations");
    tests.expect(evalError(session, "corr[{1,1},{2,3}]").type() == error::CalcErrorType::Domain,
        "correlation rejects zero variance");
    tests.expect(evalError(session, "zscore[1,0,0]").type() == error::CalcErrorType::Domain,
        "zscore requires a positive sigma");
    tests.expectEqual(eval(session, "median[table[sqrt[i],{i,1,3}]]"), std::string{"sqrt[2]"},
        "statistics order exact algebraic table observations without rational coercion");
    tests.expectEqual(eval(session, "rms[table[sqrt[i],{i,1,3}]]"), std::string{"sqrt[2]"},
        "statistics RMS retains exact algebraic observations");
    tests.expectEqual(eval(session, "var[{sqrt[2],-sqrt[2]}]"), std::string{"2"},
        "variance accepts exact radicals");
    tests.expectEqual(eval(session, "stddev[{sqrt[2],-sqrt[2]}]"), std::string{"sqrt[2]"},
        "standard deviation preserves exact roots after radical variance");
    tests.expectEqual(eval(session, "cov[{sqrt[2],-sqrt[2]},{sqrt[2],-sqrt[2]}]"), std::string{"2"},
        "covariance connects to exact algebraic vectors");
    tests.expectEqual(eval(session, "corrspearman[{sqrt[3],1,sqrt[2]},{30,10,20}]"), std::string{"1"},
        "Spearman uses proved algebraic order");
    tests.expectEqual(eval(session, "median[{1,Pi,2}]"), std::string{"2"},
        "order statistics can prove exact transcendental constant order");
    tests.expectEqual(eval(session, "zscore[sqrt[2],0,sqrt[2]]"), std::string{"1"},
        "zscore accepts an exact radical sigma with a positive proof");
    tests.expectEqual(eval(session, "harmmean[{sqrt[2],sqrt[2]}]"), std::string{"sqrt[2]"},
        "harmonic mean accepts nonzero algebraic observations");
    tests.expect(evalError(session, "geomean[{-sqrt[2],2}]").type() == error::CalcErrorType::Domain,
        "geometric mean rejects proved negative algebraic observations");
    tests.expect(evalError(session, "var[{I,1}]").type() == error::CalcErrorType::Type,
        "statistics reject complex observations rather than projecting their real parts");
    tests.expect(evalError(session, "var[{Infinity,1}]").type() == error::CalcErrorType::Type,
        "statistics reject nonfinite observations");
    tests.expect(evalError(session, "var[{{1,2},{3,4}}]").type() == error::CalcErrorType::Type,
        "statistics do not silently flatten matrices");

    const auto approximateVariance = session.evaluate("var[N[range[3],10]]");
    const numeric::Rational twoThirds{numeric::BigInt{2}, numeric::BigInt{3}};
    tests.expect(approximateVariance.isDecimalApproximation()
        && approximateVariance.asDecimalApproximation().hasRigorousEnclosure()
        && approximateVariance.asDecimalApproximation().certifiedLower() <= twoThirds
        && twoThirds <= approximateVariance.asDecimalApproximation().certifiedUpper(),
        "approximate variance retains a certified enclosure containing the exact variance");
    tests.expect(approximateVariance.isDecimalApproximation()
        && approximateVariance.asDecimalApproximation().requestedSignificantDigits() <= 10
        && approximateVariance.asDecimalApproximation().informationLower()
            <= approximateVariance.asDecimalApproximation().certifiedLower()
        && approximateVariance.asDecimalApproximation().certifiedUpper()
            <= approximateVariance.asDecimalApproximation().informationUpper(),
        "approximate variance preserves the input information and precision limit");
    const auto limited = session.evaluate("var[{N[1,6],N[3,10]}]");
    tests.expect(limited.isDecimalApproximation()
        && limited.asDecimalApproximation().requestedSignificantDigits() <= 6,
        "mixed-precision observations cannot manufacture higher variance precision");
    tests.expectEqual(eval(session, "median[N[table[sqrt[i],{i,1,3}],8]]"),
        eval(session, "N[sqrt[2],8]"), "ordered approximate statistics retain selected input precision");
    const auto overlap = session.evaluate("median[{N[1,2],N[1001/1000,2]}]");
    tests.expect(session.builtinRegistry().isCallTo(overlap, evaluation::BuiltinId::Median),
        "overlapping information intervals leave the complete statistic held");
    bool warned = false;
    for (const auto& diagnostic : session.diagnostics())
        warned = warned || diagnostic.code == "statistics::unproved";
    tests.expect(warned, "unproved observation order emits an explicit warning");
    tests.expectEqual(eval(session, "map[var,table[{sqrt[i],-sqrt[i]},{i,1,3}],1]"),
        std::string{"{1, 2, 3}"}, "map row application connects table to algebraic statistics");
    tests.expectEqual(eval(session, "var[{10+sqrt[2],10-sqrt[2]}]==2"),
        std::string{"True"}, "variance is invariant under exact translation of algebraic data");
    tests.expectEqual(eval(session, "var[{3*sqrt[2],-3*sqrt[2]}]"),
        std::string{"18"}, "variance scales quadratically for algebraic observations");

    // Check every numerical statistics function using generated finite-precision data.
    for (const std::string_view source : {
            "vars[N[range[5],12]]", "stddev[N[range[5],12]]", "stddevs[N[range[5],12]]",
            "geomean[N[range[5],12]]", "harmmean[N[range[5],12]]", "rms[N[range[5],12]]",
            "madR[N[range[5],12]]", "skew[N[range[5],12]]", "kurtp[N[range[5],12]]",
            "kurts[N[range[5],12]]", "cv[N[range[5],12]]", "stderr[N[range[5],12]]",
            "zscore[N[5,12],N[3,12],N[2,12]]", "iqr[N[range[5],12]]",
            "trimmean[1/5,N[range[5],12]]", "winsor[1/5,N[range[5],12]]",
            "cov[N[range[5],12],N[range[5],12]]", "corr[N[range[5],12],N[range[5],12]]",
            "percentrank[N[5/2,12],N[range[5],12]]", "quantile[1/4,N[range[5],12]]",
            "percentile[25,N[range[5],12]]"}) {
        const auto result = session.evaluate(source);
        tests.expect(result.isDecimalApproximation() && result.asDecimalApproximation().hasRigorousEnclosure(),
            "generated approximate observations return a certified statistical value");
    }
    const auto winsorized = session.evaluate("winsorR[1/5,N[range[5],12]]");
    tests.expect(winsorized.isArray() && winsorized.asArray().size() == 5
        && winsorized.asArray().element(0).isDecimalApproximation()
        && winsorized.asArray().element(0).asDecimalApproximation().requestedSignificantDigits() == 12,
        "winsorized arrays retain selected approximation metadata");
    const auto unprovedMad = session.evaluate("mad[N[range[5],12]]");
    tests.expect(session.builtinRegistry().isCallTo(unprovedMad, evaluation::BuiltinId::MedianAbsoluteDeviation),
        "overlapping absolute-deviation intervals do not manufacture a MAD order");
    tests.expect(evalError(session, "quantile[N[1/2,8],{1,2,3}]").type() == error::CalcErrorType::Type,
        "approximate probabilities do not change the exact quantile control contract");
    const auto verified = numeric::DecimalApproximation::fromVerifiedValueSignificant(
        numeric::RealNumber{numeric::BigInt{2}}, 8);
    const std::vector<expression::Expr> verifiedData{expression::Expr{verified},
        expression::Expr{numeric::DecimalApproximation::fromVerifiedValueSignificant(
            numeric::RealNumber{numeric::BigInt{4}}, 8)}};
    const auto verifiedVariance = builtins::evaluateStatistic(evaluation::BuiltinId::VariancePopulation,
        verifiedData, session.builtinRegistry(), session.mathRegistry(), session.angleSemantics());
    tests.expect(!verifiedVariance.isDecimalApproximation()
        || !verifiedVariance.asDecimalApproximation().hasRigorousEnclosure(),
        "statistics never promote a verified numerical candidate into a certified value");

}

} // namespace mmcal::tests
