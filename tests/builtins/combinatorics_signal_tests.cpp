// Regression tests for combinatorics signal.
#include "combinatorics_signal_tests.hpp"

#include "builtins/signal_processing.hpp"
#include "error/error_message.hpp"
#include "formatting/expr_formatter.hpp"
#include "kernel/kernel_session.hpp"
#include "evaluation/builtin_registry.hpp"
#include "mathematics/angle.hpp"
#include "mathematics/math_registry.hpp"
#include "numeric/big_int.hpp"
#include "numeric/number.hpp"
#include "symbols/symbol_table.hpp"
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

void runCombinatoricsSignalTests(TestRunner& tests) {
    kernel::KernelSession session;

    tests.expectEqual(eval(session, "perm[10,3]"), std::string{"720"},
        "permutation is exact");
    tests.expectEqual(eval(session, "perm[5,7]"), std::string{"0"},
        "permutation is zero when r exceeds n");
    tests.expectEqual(eval(session, "comb[10,3]"), std::string{"120"},
        "combination is exact");
    tests.expectEqual(eval(session, "comb[100,50]"),
        std::string{"100891344545564193334812497256"},
        "combination uses arbitrary-precision integers");
    tests.expectEqual(eval(session, "fib[0]"), std::string{"0"},
        "Fibonacci zero is exact");
    tests.expectEqual(eval(session, "fib[25]"), std::string{"75025"},
        "Fibonacci fast doubling returns the expected value");
    tests.expectEqual(eval(session, "fib[100]"), std::string{"354224848179261915075"},
        "Fibonacci is not limited by machine integer width");
    tests.expectEqual(eval(session, "perm[n,2]"), std::string{"perm[n, 2]"},
        "symbolic combinatorics remain unevaluated");
    tests.expect(evalError(session, "comb[-1,2]").type() == error::CalcErrorType::Domain,
        "combination rejects negative n");
    tests.expect(evalError(session, "fib[-1]").type() == error::CalcErrorType::Domain,
        "Fibonacci rejects negative indices until a signed extension is specified");

    tests.expectEqual(eval(session, "isprime[97]"), std::string{"True"},
        "isprime proves a uint64 prime deterministically");
    tests.expectEqual(eval(session, "isprime[561]"), std::string{"False"},
        "isprime rejects a Carmichael composite");
    tests.expectEqual(eval(session, "isprime[18446744073709551557]"), std::string{"True"},
        "isprime covers the deterministic uint64 boundary region");
    tests.expectEqual(eval(session, "nextprime[14]"), std::string{"17"},
        "nextprime returns the next exact prime");
    tests.expectEqual(eval(session, "prevprime[14]"), std::string{"13"},
        "prevprime returns the previous exact prime");
    tests.expect(evalError(session, "prevprime[2]").type() == error::CalcErrorType::Domain,
        "prevprime rejects values without a positive predecessor prime");
    tests.expectEqual(eval(session, "factorint[360]"),
        std::string{"{{2, 3}, {3, 2}, {5, 1}}"},
        "factorint returns sorted prime-exponent pairs");
    tests.expectEqual(eval(session, "factorint[-84]"),
        std::string{"{{-1, 1}, {2, 2}, {3, 1}, {7, 1}}"},
        "factorint preserves the sign as the {-1,1} factor");
    tests.expectEqual(eval(session, "factorint[1]"), std::string{"{}"},
        "factorint one has the empty prime factorization");
    tests.expectEqual(eval(session, "factorint[1000036000099]"),
        std::string{"{{1000003, 1}, {1000033, 1}}"},
        "factorint splits a nontrivial uint64 semiprime");
    tests.expectEqual(eval(session,
        "factorint[815915283247897734345611269596115894272000000000]"),
        std::string{"{{2, 38}, {3, 18}, {5, 9}, {7, 5}, {11, 3}, {13, 3}, {17, 2}, {19, 2}, {23, 1}, {29, 1}, {31, 1}, {37, 1}}"},
        "factorint handles smooth BigInt values beyond uint64");
    tests.expectEqual(eval(session, "factorint[50!]"),
        std::string{"{{2, 47}, {3, 22}, {5, 12}, {7, 8}, {11, 4}, {13, 3}, {17, 2}, {19, 2}, {23, 2}, {29, 1}, {31, 1}, {37, 1}, {41, 1}, {43, 1}, {47, 1}}"},
        "factorint evaluates a factorial argument normally before BigInt factorization");
    tests.expectEqual(eval(session,
        "factorint[30414093201713378043612608166064768844377641568960512000000000000]"),
        std::string{"{{2, 47}, {3, 22}, {5, 12}, {7, 8}, {11, 4}, {13, 3}, {17, 2}, {19, 2}, {23, 2}, {29, 1}, {31, 1}, {37, 1}, {41, 1}, {43, 1}, {47, 1}}"},
        "factorint returns the same factorization after the factorial has already materialized as a BigInt");
    tests.expectEqual(eval(session, "factorint[100000010600000019779]"),
        std::string{"{{10000000019, 1}, {10000001041, 1}}"},
        "factorint uses BigInt Pollard-Rho beyond uint64");
    tests.expectEqual(eval(session, "factorint[18446744073709552253]"),
        std::string{"{{18446744073709552253, 1}}"},
        "factorint certifies a prime just beyond uint64 with Pocklington");
    tests.expectEqual(eval(session, "factorint[18446799413941773381656759]"),
        std::string{"{{1000003, 1}, {18446744073709552253, 1}}"},
        "factorint combines BigInt Pollard-Rho with a certified factor above uint64");
    tests.expectEqual(eval(session, "totient[1]"), std::string{"1"},
        "totient one is exact");
    tests.expectEqual(eval(session, "totient[9]"), std::string{"6"},
        "totient uses exact prime factorization");
    tests.expect(evalError(session, "factorint[0]").type() == error::CalcErrorType::Domain,
        "factorint rejects zero");
    tests.expect(evalError(session, "totient[0]").type() == error::CalcErrorType::Domain,
        "totient requires a positive integer");

    tests.expectEqual(eval(session, "dft[{1,2,3,4}]"),
        std::string{"{10, -2+2I, -2, -2-2I}"},
        "DFT remains exact for fourth roots of unity");
    tests.expectEqual(eval(session, "fft[{1,2,3,4}]"),
        std::string{"{10, -2+2I, -2, -2-2I}"},
        "radix-2 FFT agrees with exact DFT");
    tests.expectEqual(eval(session, "ifft[fft[{1+I,2-I,3+2I,4-3I}]]"),
        std::string{"{1+I, 2-I, 3+2I, 4-3I}"},
        "exact radix-2 FFT round trip is lossless");
    tests.expectEqual(eval(session, "ifft[fft[{1,-6,-6}]]"),
        std::string{"{1, -6, -6}"},
        "three-point exact FFT round trip re-enters the cyclotomic field for asymmetric data");
    tests.expectEqual(eval(session, "ifft[fft[{4,-8,3,-8,0,-4,-1,3}]]"),
        std::string{"{4, -8, 3, -8, 0, -4, -1, 3}"},
        "eight-point exact FFT round trip re-enters the power-of-two cyclotomic field");
    tests.expectEqual(eval(session,
        "ifft[fft[{-12,11,1,-7,12,0,1,-12,-2,-7,5,2,7,-10,-2,-8,-9,3,-6,-11,-11,10,4,2}]]"),
        std::string{"{-12, 11, 1, -7, 12, 0, 1, -12, -2, -7, 5, 2, 7, -10, -2, -8, -9, 3, -6, -11, -11, 10, 4, 2}"},
        "twenty-four-point exact FFT round trip re-embeds mixed sqrt2/sqrt3 cyclotomic radicals");
    tests.expectEqual(eval(session,
        "ifft[fft[{1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16}]]"),
        std::string{"{1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16}"},
        "power-of-two cyclotomic inverse closes a sixteen-point exact round trip");
    tests.expectEqual(eval(session,
        "ifft[fft[{1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31,32}]]"),
        std::string{"{1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32}"},
        "power-of-two cyclotomic inverse closes a thirty-two-point exact round trip");
    tests.expectEqual(eval(session,
        "ifft[fft[{1+I,2-I,3+2I,4-3I,1+I,2-I,3+2I,4-3I,1+I,2-I,3+2I,4-3I,1+I,2-I,3+2I,4-3I}]]"),
        std::string{"{1+I, 2-I, 3+2I, 4-3I, 1+I, 2-I, 3+2I, 4-3I, 1+I, 2-I, 3+2I, 4-3I, 1+I, 2-I, 3+2I, 4-3I}"},
        "power-of-two cyclotomic inverse preserves Gaussian-rational inputs");
    tests.expectEqual(eval(session, "fft[{1,2,3}]"), eval(session, "dft[{1,2,3}]"),
        "non-power-of-two FFT falls back to exact DFT");
    tests.expectEqual(eval(session, "ifft[fft[{1,2,3,4,5}]]"),
        std::string{"{1, 2, 3, 4, 5}"},
        "cyclotomic exact FFT closes a five-point round trip");
    tests.expectEqual(eval(session, "ifft[fft[{1,2,3,4,5,6,7}]]"),
        std::string{"{1, 2, 3, 4, 5, 6, 7}"},
        "cyclotomic exact FFT closes a seven-point round trip");
    tests.expectEqual(eval(session, "ifft[fft[{1,2,3,4,5,6,7,8,9,10,11,12}]]"),
        std::string{"{1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12}"},
        "cyclotomic exact FFT closes a twelve-point round trip");
    tests.expectEqual(eval(session, "ifft[fft[{1+I,2-I,3+2I,4-3I,5+I}]]"),
        std::string{"{1+I, 2-I, 3+2I, 4-3I, 5+I}"},
        "cyclotomic exact FFT preserves Gaussian-rational inputs");
    tests.expectEqual(eval(session,
        "ifft[fft[{2,4+2I,-3I,-5+3I,-1,1}]]"),
        std::string{"{2, 4+2I, -3I, -5+3I, -1, 1}"},
        "six-point Gaussian-rational FFT re-enters the twelfth cyclotomic field exactly");
    tests.expect(eval(session, "fft[{x,1,0,0,0}]").find("x") != std::string::npos,
        "symbolic exact FFT retains the generic fallback");
    tests.expectEqual(eval(session, "convolve[{1,2},{3,4}]"), std::string{"{3, 10, 8}"},
        "convolution is exact");
    tests.expectEqual(eval(session, "convolve[{a,b},{c,d}]"),
        std::string{"{a c, a d+b c, b d}"},
        "convolution supports symbolic coefficients");
    const auto mixedConvolution = session.evaluate(
        "convolve[{N[1/3,20],sqrt[2]},{Pi,N[2/3,8]}]");
    tests.expect(mixedConvolution.isArray() && mixedConvolution.asArray().size() == 3,
        "mixed convolution keeps its full output length");
    if (mixedConvolution.isArray())
        for (std::size_t index = 0; index < mixedConvolution.asArray().size(); ++index)
            tests.expect(mixedConvolution.asArray().element(index).isDecimalApproximation(),
                "mixed convolution returns numerical leaves without outer N");
    tests.expectEqual(eval(session,
        "convolve[{N[1/3,20],x},{1,2}]"),
        std::string{"{0.33333333333333333333, x+0.66666666666666666667, 2x}"},
        "mixed convolution retains symbolic leaves alongside evaluated numerical terms");
    tests.expectEqual(eval(session,
        "-convolve[N[{1,2},20],N[{3,4},20]]"),
        std::string{"{-3.0, -10.0, -8.0}"},
        "negation after convolution keeps numerical Array components");
    tests.expectEqual(eval(session, "N[dft[{1,2,3}],12]"),
        std::string{"{6.0, -1.50+0.866025403784I, -1.50-0.866025403784I}"},
        "N recursively approximates exact transform arrays");
    tests.expectEqual(eval(session, "N[fft[{1,2,3}],12]"),
        std::string{"{6.0, -1.50+0.866025403784I, -1.50-0.866025403784I}"},
        "N pushes requested precision into the FFT backend before exact expansion");
    tests.expectEqual(eval(session, "fft[N[{1,2,3,4},12]]"),
        std::string{"{10.0, -2.0+2.0I, -2.0, -2.0-2.0I}"},
        "FFT dispatches approximate inputs directly to the certified backend");
    tests.expectEqual(eval(session, "fft[{N[1,5],N[-1+1/10^10,5]}]"),
        std::string{"{0.0, 2.0}"},
        "FFT cancellation propagates finite input information instead of hidden certified points");
    tests.expectEqual(eval(session,
        "precision[at[fft[{N[1,5],N[-1+1/10^10,5]}],0]]"),
        std::string{"0"},
        "FFT cancellation does not invent relative precision");
    tests.expectEqual(eval(session,
        "accuracy[at[fft[{N[1,5],N[-1+1/10^10,5]}],0]]"),
        std::string{"3"},
        "FFT cancellation retains input-supported absolute accuracy");

    // Fourier phases always use mathematical radians, independently of the user's default trigonometric angle unit.
    session.setDefaultAngleUnit(mathematics::AngleUnit::Degree);
    tests.expectEqual(eval(session, "fft[{1,2,3,4}]"),
        std::string{"{10, -2+2I, -2, -2-2I}"},
        "FFT definition is invariant under the session angle mode");

    tests.expect(evalError(session, "dft[{{1,2},{3,4}}]").type() == error::CalcErrorType::Type,
        "DFT requires a rank-1 array");


    symbols::SymbolTable cacheSymbols;
    const auto cacheRegistry = evaluation::BuiltinRegistry::defaults(cacheSymbols);
    const auto cacheMath = mathematics::MathRegistry::defaults(cacheSymbols, cacheRegistry);
    const auto cacheAngles = mathematics::defaultAngleSemantics();
    builtins::FourierTransformCache cache;
    const auto integerExpr = [](std::int64_t value) {
        return expression::Expr{numeric::Number{numeric::BigInt{value}}};
    };
    const expression::Expr four = expression::Expr::array(
        {4}, {integerExpr(1), integerExpr(2), integerExpr(3), integerExpr(4)});
    const std::array<expression::Expr, 1> fftArguments{four};
    const expression::Expr firstTransform = builtins::evaluateFft(
        fftArguments, cacheRegistry, cacheMath, cacheAngles, cache);
    tests.expectEqual(cache.planCount(), std::size_t{1},
        "FFT cache: first radix-2 transform creates one plan");

    const std::array<expression::Expr, 1> ifftArguments{firstTransform};
    static_cast<void>(builtins::evaluateIfft(
        ifftArguments, cacheRegistry, cacheMath, cacheAngles, cache));
    tests.expectEqual(cache.planCount(), std::size_t{1},
        "FFT cache: IFFT reuses the same-size transform plan");

    const expression::Expr eight = expression::Expr::array(
        {8}, {integerExpr(1), integerExpr(2), integerExpr(3), integerExpr(4),
            integerExpr(5), integerExpr(6), integerExpr(7), integerExpr(8)});
    const std::array<expression::Expr, 1> fftEightArguments{eight};
    static_cast<void>(builtins::evaluateFft(
        fftEightArguments, cacheRegistry, cacheMath, cacheAngles, cache));
    tests.expectEqual(cache.planCount(), std::size_t{2},
        "FFT cache: a different radix-2 size creates a separate plan");

    const expression::Expr five = expression::Expr::array(
        {5}, {integerExpr(1), integerExpr(2), integerExpr(3), integerExpr(4), integerExpr(5)});
    const std::array<expression::Expr, 1> fftFiveArguments{five};
    const expression::Expr fiveTransform = builtins::evaluateFft(
        fftFiveArguments, cacheRegistry, cacheMath, cacheAngles, cache);
    tests.expectEqual(cache.cyclotomicFieldCount(), std::size_t{1},
        "FFT cache: exact non-power transform creates one cyclotomic field");
    const std::array<expression::Expr, 1> ifftFiveArguments{fiveTransform};
    static_cast<void>(builtins::evaluateIfft(
        ifftFiveArguments, cacheRegistry, cacheMath, cacheAngles, cache));
    tests.expectEqual(cache.cyclotomicFieldCount(), std::size_t{1},
        "FFT cache: inverse transform reuses the same cyclotomic field");

    cache.clear();
    tests.expectEqual(cache.planCount(), std::size_t{0},
        "FFT cache: plans can be cleared with evaluator lifetime semantics");
    tests.expectEqual(cache.cyclotomicFieldCount(), std::size_t{0},
        "FFT cache: cyclotomic fields follow evaluator lifetime semantics");
}

} // namespace mmcal::tests
