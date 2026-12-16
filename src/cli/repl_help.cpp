#include "repl_help.hpp"

#include "evaluation/builtin_registry.hpp"

#include <algorithm>
#include <cstddef>
#include <limits>
#include <ostream>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace mmcal::cli {
namespace {

using evaluation::BuiltinId;

struct FunctionHelpEntry final {
    BuiltinId id;
    std::string_view summary;
    std::string_view usage;
    std::string_view inputs;
    std::string_view notes;
    std::string_view examples;
};

#define HELP(id, summary, usage, inputs, examples) \
    {BuiltinId::id, summary, usage, inputs, {}, examples}
#define HELP_NOTE(id, summary, usage, inputs, notes, examples) \
    {BuiltinId::id, summary, usage, inputs, notes, examples}

// 名前，別名，引数の個数，ソースからの呼出し可否はBuiltinRegistryで管理する。
// この一覧は個数だけでは決まらない利用者向けの意味を補う。呼出し可能な全BuiltinIdを網羅し，
// kernel_session_tests.cppの網羅検査で維持する。
constexpr FunctionHelpEntry functionHelpEntries[] = {
    HELP_NOTE(Power,
        "Raises a base to an exponent using exact arithmetic and principal complex branches.",
        "pow[base, exponent]",
        "base: An exact, symbolic, or certified numeric value.\n"
        "exponent: The power; integer and rational powers simplify exactly when safe.",
        "Undefined exponent values propagate as Indeterminate. In particular, 0^0, a unit-magnitude base raised to Infinity, and every base raised to 1/0 are indeterminate.",
        "pow[2, 10]  ->  1024\n"
        "N[pow[-8, 1/3], 16]\n"
        "0^I  ->  Indeterminate\n"
        "x^(1/0)  ->  Indeterminate"),
    HELP(Factorial,
        "Computes an exact factorial.",
        "fact[n]",
        "n: A non-negative integer.",
        "fact[10]  ->  3628800"),

    HELP_NOTE(Derivative,
        "Differentiates an expression symbolically.",
        "D[expression, variable]\n"
        "D[expression, {variable, order}]\n"
        "D[expression, specification1, specification2, ...]",
        "expression: Held while differentiation variables are bound.\n"
        "variable: A symbol.\n"
        "order: A non-negative integer; specifications are applied left to right.",
        "Polynomial-predicate cases can certify rational boundaries using safe elementary local series. Missing points and unproved joins retain D. Real absolute powers include proved smooth zeros; arbitrary function smoothness is not classified. Integral-function differentiation uses the formal Leibniz rule and skips stationary endpoint values.",
        "D[exp[x^2], x]  ->  2x exp[x^2]\n"
        "D[x^2 y^3, x, y]  ->  6x y^2\n"
        "D[sin[x], {x, 4}]  ->  sin[x]\n"
        "D[cases[(exp[x]-1)/x if x!=0;1 if x==0], x]"),
    HELP_NOTE(ImplicitDerivative,
        "Differentiates a regular local implicit function y(x).",
        "implicitD[F, y, x]\n"
        "implicitD[lhs == rhs, y, {x, order}, assumptions]",
        "F: A scalar relation F == 0, equality, or array of independent relations.\n"
        "y: The dependent symbol; x: The distinct independent symbol.\n"
        "order: A nonnegative exact integer; default 1. Assumptions are optional.",
        "Returns -F_x/F_y and repeated total derivatives partial_x + y' partial_y. The relation and regularity/domain conditions remain in cases. Both symbols are locally held. It does not select an implicit branch or assign y.",
        "implicitD[x^2+y^2 == 1, y, x]\n"
        "implicitD[y-x^3, y, {x, 2}]"),
    HELP_NOTE(InverseDerivative,
        "Differentiates a regular local inverse at the image f(x).",
        "inverseD[f, x]\n"
        "inverseD[f, {x, order}, assumptions]",
        "f: A scalar expression in x, or an array of expressions.\n"
        "x: The held preimage symbol.\n"
        "order: A nonnegative exact integer; default 1. Assumptions are optional.",
        "The result is (f^-1)^(order)(f(x)), expressed in x, using (1/f') d/dx. It does not compute or choose a global inverse. f' != 0 and source/derivative domains remain in cases; order zero returns x on the regular local-inverse domain.",
        "inverseD[x^3, x]\n"
        "inverseD[exp[x], {x, 2}]"),
    HELP_NOTE(ParametricDerivative,
        "Computes dy/dx and higher derivatives along a regular parametric curve.",
        "parametricD[{X, Y}, t]\n"
        "parametricD[{X, Y}, {t, order}, assumptions]",
        "X, Y: Scalar coordinate expressions in the held parameter t.\n"
        "order: A nonnegative exact integer; default 1. Assumptions are optional.",
        "Uses (1/X') d/dt repeatedly. X' != 0 and coordinate/derivative domains remain in cases, including when factors cancel. Vertical or stationary parametrizations are not assigned a finite slope. Order zero returns Y on the regular graph domain. Angle units retain their session or explicit meaning.",
        "parametricD[{t^2,t^3}, t]\n"
        "parametricD[{t^2,t^3}, {t, 2}]"),
    HELP_NOTE(SmoothQ,
        "Checks finite-order smoothness along a real variable.",
        "smoothQ[expression, {x, point}, order]\n"
        "smoothQ[expression, {x, lower, upper}, order, assumptions]",
        "order: 0 (continuous), 1 (C1), or 2 (C2). x is held and real.\n"
        "Bounds: Real, finite and provably lower < upper. Assumptions are optional.",
        "Point queries use both sides; closed-interval endpoints use the inward side. True is proved, False is disproved or undefined, and Unknown retains smoothQ without a warning. Arrays are checked componentwise as one vector-valued function. Polynomial/rational domains, finite rational cases boundaries and safe elementary compositions are supported. This does not certify arbitrary C-infinity regularity or analyticity.",
        "smoothQ[abs[x], {x,0}, 1]  ->  False\n"
        "smoothQ[abs[x]^3, {x,-1,1}, 2]  ->  True\n"
        "smoothQ[f[x], {x,0}, 1]  ->  smoothQ[f[x], {x,0}, 1]"),
    HELP_NOTE(AreaBetween,
        "Constructs unsigned area between real scalar graphs.",
        "areaBetween[f, {x, lower, upper}]\nareaBetween[f, g, {x, lower, upper}, parameterAssumptions]",
        "One graph uses the x-axis as its second boundary. The variable is held; bounds are finite real values. Assumptions are optional.",
        "Requires proved finite real ranges or supported bounded piecewise graphs, then integrates abs[f-g] with supported exact intersection/sign partitions. Reversed bounds preserve area. Unproved source domains retain the call; unsupported integration remains explicit. An unspecified closed region is not inferred.",
        "areaBetween[x,x^2,{x,0,1}]  ->  1/6\nareaBetween[x^2,2,{x,-2,2}]  ->  (16sqrt[2]-8)/3"),
    HELP_NOTE(RevolutionVolume,
        "Constructs disk or washer volume about the horizontal axis.",
        "revolutionVolume[radius, {x, lower, upper}]\nrevolutionVolume[outerRadius, innerRadius, {x, lower, upper}, parameterAssumptions]",
        "Radii are scalar real curves in the held variable. One signed curve uses its square. Finite real bounds; optional parameter assumptions.",
        "Two radii require 0 <= innerRadius <= outerRadius throughout the interval. Returns Pi times the integral of their squared difference. Crossing or unproved radii retain the call. Reversed bounds preserve volume. Arbitrary cross sections and shell axes require explicit construction.",
        "revolutionVolume[x,{x,0,1}]  ->  Pi/3\nrevolutionVolume[2,x,{x,0,1}]  ->  11Pi/3"),
    HELP_NOTE(ArcLength,
        "Constructs graph or parametric Euclidean arc length.",
        "arcLength[curve, {t, lower, upper}]\narcLength[curve, {t, lower, upper}, parameterAssumptions]",
        "curve is a scalar graph or a rank-1 Array with 2 through 16 coordinates. The real parameter is held; endpoints are finite.",
        "Requires proved real C1 coordinates, then integrates sqrt[sum[D[coordinate,t]^2]]. Exact trig-square reduction connects supported elliptic E speeds and cycloids. Reversed bounds preserve length. Unproved corners or singular parameterizations retain the call and may be split manually. Repeated traversal counts repeatedly.",
        "arcLength[x^2,{x,0,1}]\narcLength[{cos[t],sin[t]},{t,0,2Pi}]  ->  2Pi\narcLength[{t-sin[t],1-cos[t]},{t,0,2Pi}]  ->  8 (Rad)"),
    HELP_NOTE(SurfaceOfRevolution,
        "Constructs area swept about the horizontal axis.",
        "surfaceOfRevolution[curve, {t, lower, upper}]\nsurfaceOfRevolution[curve, {t, lower, upper}, parameterAssumptions]",
        "curve is a scalar graph or {horizontalCoordinate,signedRadius}. Finite real bounds and optional parameter assumptions; the parameter is held.",
        "Requires proved real C1 coordinates and integrates 2Pi abs[radius] times Euclidean speed. Reversed bounds preserve area. Parameterization multiplicity is retained; caps and overlaps in a physical boundary require separate construction.",
        "surfaceOfRevolution[x,{x,0,1}]  ->  Pi sqrt[2]\nsurfaceOfRevolution[1,{x,0,2}]  ->  4Pi"),
    HELP_NOTE(Prove,
        "Proves a scalar relation on a closed real interval.",
        "prove[condition, {x, lower, upper}]\n"
        "prove[condition, {x, lower, upper}, parameterAssumptions]",
        "condition: Equality, inequality, or conjunction of relations.\n"
        "x: A locally held real symbol. Bounds must be finite and ordered.\n"
        "Optional assumptions concern parameters; the x-domain comes from the interval.",
        "True requires a domain-aware exact identity, a sufficient range bound, or a derivative/convexity certificate. False requires a defined counterexample. Unsupported or undefined domains retain prove without a warning. Finite source-defined integral functions are supported when their integrands have proved continuous real ranges. Inner formal D/FTC expressions are used only after proving the original source finite and continuous, including inside finite sums and user functions. Nested calculus diagnostics retain their normal contract. This is a bounded sufficient-condition prover.",
        "prove[x-sin[x]>=0, {x,0,Pi}]\n"
        "prove[exp[x]>=1+x, {x,-2,2}]\n"
        "prove[log[x^2]==2*log[x], {x,1,2}]"),
    HELP_NOTE(IntegralBounds,
        "Returns proved lower and upper bounds for a finite real integral.",
        "integralBounds[expression, {x, lower, upper}]\n"
        "integralBounds[expression, {x, lower, upper}, parameterAssumptions]",
        "expression: A real scalar function in the held variable x.\n"
        "Bounds: Finite real values. Reversed bounds reverse the resulting enclosure.",
        "Returns {lowerBound, upperBound}, using proved continuous ranges, exact Bernstein polynomial coefficients, and monotone elementary range rules. Bounds need not be optimal. Poles, holes, unsupported branches and unproved parameter domains retain the request. It does not certify arbitrary improper integrals.",
        "integralBounds[exp[-x^2], {x,0,1}]\n"
        "integralBounds[x^2, {x,-1,1}]"),
    HELP_NOTE(SymbolicIntegral,
        "Integrates an expression symbolically, optionally over exact bounds and assumptions.",
        "integrate[expression, variable]\n"
        "integrate[expression, {variable, a, b}]\n"
        "integrate[expression, variable, assumptions]\n"
        "integrate[expression, {variable, a, b}, assumptions]",
        "expression: Held while the integration variable is locally bound.\n"
        "variable: A symbol, or {symbol, lower, upper} for a definite integral.\n"
        "assumptions: A predicate such as x >= 0 or element[x, Real].",
        "Arrays and ragged braces are integrated scalar leaf by scalar leaf, preserving shape, assumptions, and successful components. Indefinite results omit the arbitrary additive constant. Supported families include polynomial-exp-log-trig products, Gaussian-trig moments, complex resonances, finite mixed-phase trig powers, and bounded Euler substitutions for a single Rational quadratic radical. Rational trig paths share compatible phases and angle scales. Finite definite intervals also use proved odd/even symmetry and f(x)+f(a+b-x) reductions, including King ratios with positive real exponents. Reflection requires continuity of the original source on the whole closed interval; large or symbolic powers need not be expanded. Default and explicit angle units and reversed bounds are preserved. Other finite paths join proved local charts, partition supported real affine, Rational-quadratic and affine-trig cases/abs boundaries, and use proved inward endpoint limits. Commensurate affine trig periods reduce long intervals to one finite period and a remainder. Wallis powers use Beta when exponents exceed -1. Reciprocal log-rational kernels give zero only after proving convergence. Finite polynomial-exp parameter moments include their zero-rate value, and D carries open parameter assumptions into nested integrals. Moving jumps must first be integrated or the outer D remains held. Removable internal points use separate finite one-sided limits and open-interval proofs; radial Beta moments cover supported pairs of singular endpoints. Point assumptions on the integration variable cannot remove poles or fill the original function. Euler quadratic-constant-field chart connections remain held. Direct-chain squares, mixed principal rational powers and short tan/cot substitutions are also recognized. Log-sin/cos/tan moments through order two, supported Wallis-weighted log moments and real Jensen log-trig families now close on proved physical phase intervals. Short finite sum/product/quotient decomposition requires each ordinary component integral to converge. Generated product/quotient differential primitives are checked by exact differentiation. Cauchy principal values are not assumed. Positive Rational inverse powers of a nonzero-slope affine base are integrated without degree expansion. Proved real quadratic coefficients with a positive completed-square offset use local atan/asinh/asin primitives and safe finite intervals. Positive affine Euler Beta intervals support scaled powers and roots; Gamma densities accept products, reciprocal powers, sqrt/cbrt and denominator exponentials on the proved positive half-line. Parameter dilogarithm kernels retain their principal branches. Large supported Wallis intervals can remain in compact Beta form. These are bounded family extensions, not a complete elementary decision procedure.",
        "integrate[x^2, x]  ->  x^3/3\n"
        "integrate[sin[x], {x, 0, Pi}]  ->  2\n"
        "integrate[x*exp[cos[x]], {x,-Pi,Pi}]  ->  0 (Rad)\n"
        "integrate[x*sin[x]/(1+cos[x]^2), {x,0,Pi}]  ->  Pi^2/4 (Rad)\n"
        "integrate[sin[x]^n/(sin[x]^n+cos[x]^n), {x,0,Pi/2}, n>0]  ->  Pi/4 (Rad)\n"
        "integrate[abs[x], x, x >= 0]  ->  x^2/2\n"
        "integrate[atan[x]/(1+x^2), x]  ->  atan[x]^2/2 (Rad)\n"
        "integrate[1/(sqrt[x]+x^(1/3)), x]\n"
        "integrate[exp[x]*log[x], x]  ->  exp[x]log[x]-Ei[x]\n"
        "integrate[x^2*exp[-x^2], x]  ->  sqrt[Pi]erf[x]/4-x exp[-x^2]/2\n"
        "integrate[1/(2+cos[x]), {x,0,2*Pi}]  ->  2Pi/sqrt[3] (Rad)\n"
        "integrate[abs[sin[x]], {x,0,1000000*Pi}]  ->  2000000 (Rad)\n"
        "integrate[log[x]/(1+x^2), {x,0,Infinity}]  ->  0\n"
        "integrate[sin[x]^n, {x,0,Pi/2}, n>-1]  ->  beta[(n+1)/2,1/2]/2 (Rad)\n"
        "integrate[1/(x+sqrt[x^2+1]), x]\n"
        "integrate[exp[x]*log[x]*sin[x], x]\n"
        "integrate[1/sqrt[1-x^2], {x,-1,1}]  ->  Pi\n"
        "integrate[cases[-1 if x<0;2], {x,-1,1}]  ->  1\n"
        "integrate[log[sin[x]], {x,0,Pi/2}]  ->  -Pi log[2]/2 (Rad)\n"
        "integrate[(x*cos[x]-sin[x])/x^2, x]  ->  sin[x]/x\n"
        "integrate[1/(1+x)^64, x]  ->  -1/(63(x+1)^63)\n"
        "integrate[1/sqrt[a*x^2+b], x, {a>0,b>0}]  ->  asinh[x sqrt[a]/sqrt[b]]/sqrt[a]\n"
        "integrate[sqrt[x]*exp[-a*x^2], {x,0,Infinity}, a>0]  ->  gamma[3/4]/(2a^(3/4))"),
    HELP_NOTE(Limit,
        "Computes an exact or symbolic limit, including one-sided limits.",
        "limit[expression, variable, point]\n"
        "limit[expression, variable, point, direction]\n"
        "limit[expression, {variable, point, direction}]",
        "expression: Held while variable is locally bound.\n"
        "variable: The symbol tending to point.\n"
        "direction: Optional -1 for the left or 1 for the right; omission requests a two-sided limit. The compact brace form is equivalent to the four-argument form. Proven periodic oscillation with no single limiting value returns Indeterminate.",
        "Uniform left/right/midpoint Riemann sums connect to a finite integral after proving bounded real integrability. Infinity cases select the eventual rational branch. Polynomial-exponential-logarithmic leading growth and balanced positive-affine Gamma ratios are compared exactly. Supported Wallis/Beta integrals use eventual parameter assumptions. Unknown cancellation, branches or recurrence families remain held.",
        "limit[sin[x]/x, x, 0]  ->  1\n"
        "limit[sin[1/x], x, 0, 1]  ->  Indeterminate\n"
        "limit[x sin[1/x], x, 0]  ->  0\n"
        "limit[1/x, x, 0, 1]  ->  Infinity\n"
        "limit[li[x], {x, 1, 1}]  ->  -Infinity"),
    HELP_NOTE(Series,
        "Constructs a truncated exact local power series.",
        "series[expression, {variable, center, order}]\n"
        "series[expression, {variable, center, order}, assumptions]",
        "expression: Held while the expansion variable is locally bound.\n"
        "variable: The expansion symbol.\n"
        "center: The exact expansion point.\n"
        "order: A non-negative integer; terms through that power are retained.",
        "Arrays and ragged braces produce one SeriesData per scalar leaf; unsupported leaves retain the original assumptions. The TPSA backend covers Taylor/Laurent/Puiseux/logarithmic Series, selected special functions, low-cost trigonometric/hyperbolic/stable-elementary rewrites, and real +Infinity through the reciprocal local variable. A symbolic exponent independent of the expansion variable uses the generalized-binomial recurrence at a proven analytic principal-branch center. Unsupported branches or transseries remain unevaluated rather than being guessed.",
        "series[(1+x)^a, {x, 0, 5}]\n"
        "normal[series[(1+x)^3, {x, 0, 5}]]  ->  x^3+3x^2+3x+1"),
    HELP_NOTE(SeriesCoefficient,
        "Returns an exact coefficient from a supported local Taylor, Laurent, or Puiseux expansion.",
        "seriesCoefficient[expression, {variable, center, exponent}]",
        "expression: Held while the expansion variable is locally bound.\n"
        "variable: The expansion symbol.\n"
        "center: The exact expansion point.\n"
        "exponent: An exact integer on the local power grid.",
        "Array and ragged-brace inputs return one coefficient per scalar leaf. Logarithmic local layers are not silently projected onto an ordinary power coefficient; unsupported cases remain unevaluated.",
        "seriesCoefficient[sin[x], {x, 0, 5}]  ->  1/120"),
    HELP_NOTE(SeriesCoefficients,
        "Extracts a dense Taylor coefficient vector from structured series data.",
        "seriesCoefficients[seriesData]",
        "seriesData: The evaluated result of series, before normal/toNormal.",
        "Zero-based index k is the coefficient of t^k, including leading zeros and the known truncation range. t=x-center, or t=1/x at Infinity. Laurent, Puiseux and nonzero logarithmic layers remain unevaluated with a warning; use seriesTerms for those. Use map for multiple series.",
        "seriesCoefficients[series[x^2, {x, 0, 4}]]  ->  {0, 0, 1, 0, 0}"),
    HELP_NOTE(SeriesTerms,
        "Extracts retained nonzero local series terms without discarding exponents or log layers.",
        "seriesTerms[seriesData]",
        "seriesData: The evaluated result of series, before normal/toNormal.",
        "Rows are {exponent, logPower, coefficient}, representing coefficient*t^exponent*log[t]^logPower. t=x-center, or t=1/x at Infinity. Terms outside the known truncation range are never invented. The result is an N x 3 Array, including shape {0,3} for a zero series. Use map for multiple series.",
        "seriesTerms[series[1/x, {x, 0, 3}]]  ->  {{-1, 0, 1}}"),
    HELP_NOTE(InputForm,
        "Prints an exact result for reuse, independently of fixed display digits.",
        "inputForm[expression]",
        "expression: The value to display, including an exact solution set or an array of solutions.",
        "The printed solutionSet constructor retains solver variables, domains, branch parameters, conditions and multiplicity. Plot, ParametricPlot and ListPlot carry an explicit AngleUnit option so pasted curves retain their original angle unit.",
        "inputForm[1/1000000]  ->  1/1000000\n"
        "inputForm[solve[x==x,x,Real]]  ->  solutionSet[{element[x, Real]}, All]"),
    HELP_NOTE(SolutionSet,
        "Reads an exact solution-set constructor emitted by inputForm.",
        "solutionSet[{variables and domains}, outcome]\n"
        "solutionSet[{variables and domains}, outcome, conditions]",
        "Variables use element[x, Real]. Outcomes include finite branches, {}, All, Unresolved and solutionCases.",
        "Variables, bound values and branch conditions are held independently of current assignments.",
        "solutionValues[solutionSet[{element[x, Real]}, {x==1}],x]  ->  {1}"),
    HELP_NOTE(SolutionValues,
        "Extracts values of unconditional finite isolated solution branches.",
        "solutionValues[solutions]\n"
        "solutionValues[solutions, variable]\n"
        "solutionValues[solutions, {variables...}]",
        "solutions: A SolutionSet from solve.\n"
        "variable(s): Held solver symbols selecting values/columns.",
        "One value per branch for a single symbol; multiple/default solver variables produce rows in selector/solver order. A brace selector always produces a matrix. Branch order is retained; multiplicities are not repeated. Conditional, universal, unresolved or parameterized results remain unevaluated with a warning. Empty results preserve the selected column count. Use map for multiple solution sets.",
        "solutionValues[solve[x^2 == 1, x], x]  ->  {1, -1}"),
    HELP_NOTE(Residue,
        "Returns the coefficient of (x-a)^-1 at a proven isolated meromorphic singularity.",
        "residue[expression, {variable, point}]",
        "expression: Held while the expansion variable is locally bound.\n"
        "variable: The local expansion symbol.\n"
        "point: The exact finite expansion point.",
        "Puiseux branch points and logarithmic local layers are rejected rather than assigned a residue by analogy.",
        "residue[1/(x^2+1), {x, I}]  ->  -I/2"),
    HELP_NOTE(Normal,
        "Removes the order term from a structured series and returns its truncated expression.",
        "normal[expression]",
        "expression: A series result or another expression.",
        "A SeriesData object or SeriesData leaves in an array/ragged brace are converted; normal does not recurse through other calls. Other values remain unchanged. Series coefficients remain exact.",
        "normal[series[(1+x)^3, {x, 0, 5}]]  ->  x^3+3x^2+3x+1"),
    HELP_NOTE(ToNormal,
        "Recursively converts supported structured objects to ordinary expressions.",
        "toNormal[expression]",
        "expression: Any evaluated expression. SeriesData is converted recursively; top-level Plot/ParametricPlot/Show requests are materialized as sampled mathematical coordinates, and ListPlot is normalized to explicit N x 2 point coordinates.",
        "Plot coordinates are returned in data space, never layout-mm or backend coordinates. One continuous curve becomes an N x 2 Array; discontinuities become a list of segment Arrays, and multiple curves become a list preserving curve identity. Exact Bezier/circle/ellipse/arc geometry is sampled only for toNormal, so PlotPoints controls this explicit materialization without changing normal vector export.",
        "toNormal[{series[(1+x)^2, {x, 0, 3}], series[log[x], {x, 0, 2}]}]  ->  {x^2+2x+1, log[x]}\n"
        "dimensions[toNormal[Plot[x^2, {x, -2, 2}]]]  ->  {n, 2}\n"
        "toNormal[ParametricPlot[{cos[t], sin[t]}, {t, 0, 2Pi}, PlotPoints -> 200]]"),

    HELP(Floor,
        "Returns the greatest integer not greater than a real value.",
        "floor[x]",
        "x: An exact or certifiably ordered real value.",
        "floor[-3/2]  ->  -2"),
    HELP(Ceil,
        "Returns the least integer not less than a real value.",
        "ceil[x]",
        "x: An exact or certifiably ordered real value.",
        "ceil[-3/2]  ->  -1"),
    HELP(Trunc,
        "Removes the fractional part by rounding toward zero.",
        "trunc[x]",
        "x: An exact or certified real value.",
        "trunc[-3/2]  ->  -1"),
    HELP(Round,
        "Rounds a real value to nearest-even, optionally at a decimal place.",
        "round[x]\n"
        "round[x, digits]",
        "x: An exact or certified real value.\n"
        "digits: An integer; the rounding quantum is 10^(-digits), so negative values round left of the decimal point.",
        "round[5/2]  ->  2\n"
        "round[135, -1]  ->  140"),
    HELP(Frac,
        "Returns the non-negative fractional part x-floor[x].",
        "frac[x]",
        "x: An exact or certified real value.",
        "frac[-3/2]  ->  1/2"),
    HELP_NOTE(BitAnd,
        "Computes the bitwise AND of two or more arbitrary-size integers.",
        "bitand[a, b, ...]",
        "a, b, ...: Integers.",
        "Negative integers use infinite two's-complement sign extension.",
        "bitand[-1, 5]  ->  5"),
    HELP_NOTE(BitOr,
        "Computes the bitwise OR of two or more arbitrary-size integers.",
        "bitor[a, b, ...]",
        "a, b, ...: Integers.",
        "Negative integers use infinite two's-complement sign extension.",
        "bitor[-8, 3]  ->  -5"),
    HELP_NOTE(BitXor,
        "Computes the bitwise exclusive OR of two or more arbitrary-size integers.",
        "bitxor[a, b, ...]",
        "a, b, ...: Integers.",
        "Negative integers use infinite two's-complement sign extension.",
        "bitxor[-1, 5]  ->  -6"),
    HELP_NOTE(BitNot,
        "Computes the bitwise complement of an arbitrary-size integer.",
        "bitnot[n]",
        "n: An integer.",
        "Uses infinite two's-complement semantics, so bitnot[n] equals -n-1.",
        "bitnot[5]  ->  -6"),
    HELP(BitShiftLeft,
        "Shifts an integer left by a non-negative bit count.",
        "bitshiftl[n, count]",
        "n: An integer.\n"
        "count: A non-negative integer.",
        "bitshiftl[5, 3]  ->  40"),
    HELP_NOTE(BitShiftRight,
        "Performs an arithmetic right shift.",
        "bitshiftr[n, count]",
        "n: An integer.\n"
        "count: A non-negative integer.",
        "Negative values are sign-extended.",
        "bitshiftr[-3, 1]  ->  -2"),
    HELP(BitLength,
        "Returns the number of bits needed for an integer magnitude.",
        "bitlength[n]",
        "n: An integer.",
        "bitlength[255]  ->  8"),
    HELP(BitCount,
        "Counts one bits in a non-negative integer.",
        "bitcount[n]",
        "n: A non-negative integer; negative infinite two's-complement values are rejected.",
        "bitcount[15]  ->  4"),
    HELP_NOTE(BitGet,
        "Returns one bit of an integer.",
        "bitget[n, index]",
        "n: An integer.\n"
        "index: A zero-based non-negative bit position.",
        "Negative integers are sign-extended.",
        "bitget[-2, 100]  ->  1"),
    HELP(Gcd,
        "Returns the greatest common divisor of two or more integers.",
        "gcd[a, b, ...]",
        "a, b, ...: Integers.",
        "gcd[84, 126, 210]  ->  42"),
    HELP(Lcm,
        "Returns the least common multiple of two or more integers.",
        "lcm[a, b, ...]",
        "a, b, ...: Integers.",
        "lcm[6, 8, 9]  ->  72"),
    HELP_NOTE(Mod,
        "Returns the modulus associated with floor division.",
        "mod[a, m]",
        "a: An integer dividend.\n"
        "m: A nonzero integer modulus.",
        "Unlike rem, mod uses a floor quotient.",
        "mod[-5, 3]  ->  1"),
    HELP_NOTE(Rem,
        "Returns the remainder associated with truncation toward zero.",
        "rem[a, b]",
        "a: An integer dividend.\n"
        "b: A nonzero integer divisor.",
        "Unlike mod, rem uses a truncate-toward-zero quotient.",
        "rem[-5, 3]  ->  -2"),
    HELP(Quotient,
        "Returns the integer quotient rounded toward zero.",
        "quotient[a, b]",
        "a: An integer dividend.\n"
        "b: A nonzero integer divisor.",
        "quotient[-5, 3]  ->  -1"),
    HELP_NOTE(IsPrime,
        "Tests primality exactly within the supported unsigned 64-bit proof range.",
        "isprime[n]",
        "n: A non-negative integer no greater than 2^64-1.",
        "Larger inputs remain unevaluated rather than returning a probable-prime answer.",
        "isprime[97]  ->  True"),
    HELP(NextPrime,
        "Returns the least prime strictly greater than an integer.",
        "nextprime[n]",
        "n: An integer whose search result fits the supported exact-primality range.",
        "nextprime[14]  ->  17"),
    HELP(PreviousPrime,
        "Returns the greatest prime strictly less than an integer.",
        "prevprime[n]",
        "n: An integer greater than 2.",
        "prevprime[14]  ->  13"),
    HELP_NOTE(FactorInteger,
        "Factors an integer into exact {prime, exponent} pairs.",
        "factorint[n]",
        "n: A nonzero exact integer. BigInt factorization is bounded and may remain unevaluated when an exact prime certificate cannot be obtained.",
        "Negative inputs include {-1,1}; factorint[1] is {}; zero is a DomainError.",
        "factorint[360]  ->  {{2, 3}, {3, 2}, {5, 1}}\n"
        "factorint[-12]  ->  {{-1, 1}, {2, 2}, {3, 1}}"),
    HELP(Totient,
        "Computes Euler's totient: the count of residues coprime to n.",
        "totient[n]",
        "n: A positive integer within the supported exact factorization range.",
        "totient[9]  ->  6"),
    HELP(Permutation,
        "Counts ordered selections of r items from n.",
        "perm[n, r]",
        "n: A non-negative integer.\n"
        "r: A non-negative integer; r>n returns 0.",
        "perm[10, 3]  ->  720\n"
        "perm[5, 6]  ->  0"),
    HELP(Combination,
        "Computes the exact binomial count 'n choose r'.",
        "comb[n, r]",
        "n: A non-negative integer.\n"
        "r: A non-negative integer; r>n returns 0.",
        "comb[10, 3]  ->  120\n"
        "comb[5, 6]  ->  0"),
    HELP(Fibonacci,
        "Computes an exact Fibonacci number by fast doubling.",
        "fib[n]",
        "n: A non-negative integer.",
        "fib[100]  ->  354224848179261915075"),

    HELP_NOTE(DiscreteFourierTransform,
        "Computes the exact-first discrete Fourier transform directly.",
        "dft[data]",
        "data: A rank-1 array of exact, symbolic, or certified numeric values; an empty array returns {}.",
        "The phase is always in radians and is independent of angleMode[].",
        "dft[{1, 2, 3, 4}]  ->  {10, -2+2I, -2, -2-2I}"),
    HELP_NOTE(FastFourierTransform,
        "Computes an exact-first discrete Fourier transform with optimized algorithms where applicable.",
        "fft[data]\n"
        "N[fft[data], digits]",
        "data: A rank-1 array; an empty array returns {}. Exact input stays exact, while approximate input uses certified interval arithmetic.\n"
        "digits: When wrapped in N, the requested significant decimal digits.",
        "Power-of-two exact lengths use radix-2; supported non-power-of-two exact data use cyclotomic arithmetic. Certified non-power-of-two transforms select direct DFT or Bluestein by the configured threshold.",
        "fft[{1, 0, 0, 0}]  ->  {1, 1, 1, 1}\n"
        "N[fft[{1, 2, 3}], 20]"),
    HELP_NOTE(InverseFourierTransform,
        "Computes the inverse discrete Fourier transform.",
        "ifft[data]",
        "data: A rank-1 array of exact, symbolic, or certified numeric values; an empty array returns {}.",
        "The inverse includes the 1/n normalization and uses radian phase semantics.",
        "ifft[fft[{1, 2, 3, 4}]]  ->  {1, 2, 3, 4}"),
    HELP(Convolution,
        "Computes the full discrete linear convolution of two sequences.",
        "convolve[a, b]",
        "a: A rank-1 array.\n"
        "b: A rank-1 array. If either input is empty, the result is {}.",
        "convolve[{1, 2}, {3, 4}]  ->  {3, 10, 8}"),

    HELP(Transpose,
        "Transposes a dense rectangular matrix.",
        "transpose[matrix]",
        "matrix: A rank-2 rectangular array; ragged braces are not accepted.",
        "transpose[{{1, 2, 3}, {4, 5, 6}}]  ->  {{1, 4}, {2, 5}, {3, 6}}"),
    HELP_NOTE(ConjugateTranspose,
        "Computes the Hermitian transpose (complex conjugate plus transpose).",
        "conjugateTranspose[array]",
        "array: A rank-1 vector or rank-2 rectangular matrix.",
        "A vector is conjugated componentwise; a matrix is also transposed.",
        "conjugateTranspose[{{1, I}, {2, 3}}]  ->  {{1, 2}, {-I, 3}}"),
    HELP(MatrixAdd,
        "Adds two or more matrices element by element.",
        "madd[matrix1, matrix2, ...]",
        "matrix1, matrix2, ...: Rectangular matrices with identical dimensions.",
        "madd[{{1, 2}, {3, 4}}, {{5, 6}, {7, 8}}]  ->  {{6, 8}, {10, 12}}"),
    HELP_NOTE(MatrixMultiply,
        "Contracts vectors and matrices: vector dot product or matrix product.",
        "dot[a, b]",
        "a, b: Rank-1 or rank-2 arrays with compatible inner dimensions.",
        "Array-by-Array * is not matrix multiplication; use dot explicitly.",
        "dot[{1, 2, 3}, {4, 5, 6}]  ->  32\n"
        "dot[{{1, 2}, {3, 4}}, {5, 6}]  ->  {17, 39}\n"
        "dot[{{1, 2}, {3, 4}}, {{5, 6}, {7, 8}}]  ->  {{19, 22}, {43, 50}}"),
    HELP(Determinant,
        "Computes an exact-first matrix determinant.",
        "det[matrix]",
        "matrix: A square rectangular matrix. Exact rational and complex entries remain exact.",
        "det[{{1, 2}, {3, 4}}]  ->  -2"),
    HELP(Inverse,
        "Computes an exact-first inverse of a nonsingular square matrix.",
        "inverse[matrix]",
        "matrix: A square rectangular matrix with a provably nonzero determinant.",
        "inverse[{{1, 2}, {3, 4}}]  ->  {{-2, 1}, {3/2, -1/2}}"),
    HELP(Rref,
        "Returns reduced row-echelon form using exact or certified pivots.",
        "rref[matrix]",
        "matrix: A rectangular matrix; a symbolic pivot is used only when nonzero status is provable.",
        "rref[{{1, 2}, {3, 4}}]  ->  {{1, 0}, {0, 1}}"),
    HELP(Rank,
        "Computes matrix rank without a floating epsilon guess.",
        "matrixRank[matrix]",
        "matrix: A rectangular matrix. Approximate pivots must be certified; undecidable symbolic cases remain unevaluated.",
        "matrixRank[{{1, 2}, {2, 4}}]  ->  1"),
    HELP_NOTE(SolveLinear,
        "Solves a linear system A x = b when the solution is unique.",
        "solveLinear[A, b]",
        "A: An m by n rectangular matrix.\n"
        "b: A vector of length m.",
        "Consistent overdetermined full-column-rank systems are accepted. Inconsistent or underdetermined systems are DomainErrors rather than parametric answers.",
        "solveLinear[{{2, 1}, {1, -1}}, {5, 1}]  ->  {2, 1}\n"
        "solveLinear[{{1, 0}, {0, 1}, {1, 1}}, {2, 3, 5}]  ->  {2, 3}"),
    HELP_NOTE(NullSpace,
        "Returns a canonical row-basis for the right null space of a matrix.",
        "nullSpace[matrix]",
        "matrix: An m by n rectangular matrix with exact or certifiable pivot structure.",
        "Basis rows follow free columns in ascending order; result dimensions are {nullity, n}.",
        "nullSpace[{{1, 2}, {2, 4}}]  ->  {{-2, 1}}\n"
        "nullSpace[{{1, 0}, {0, 1}}]  ->  reshape[{}, {0, 2}]"),
    HELP_NOTE(LuDecomposition,
        "Computes a pivoted LU decomposition of a square matrix.",
        "luDecomposition[matrix]\n"
        "N[luDecomposition[matrix], digits]",
        "matrix: A square exact or certified numeric matrix.\n"
        "digits: Optional significant digits supplied by an enclosing N.",
        "Returns {P, L, U} with P matrix = L U. Extract factors with at[result, 0], at[result, 1], and at[result, 2].",
        "lu := luDecomposition[{{0, 1}, {2, 3}}]\n"
        "dot[at[lu, 0], {{0, 1}, {2, 3}}] == dot[at[lu, 1], at[lu, 2]]  ->  True"),
    HELP_NOTE(QrDecomposition,
        "Computes a reduced QR decomposition.",
        "qrDecomposition[matrix]\n"
        "N[qrDecomposition[matrix], digits]",
        "matrix: An m by n rectangular real or complex matrix.\n"
        "digits: Optional significant digits supplied by an enclosing N.",
        "With k=min(m,n), returns {Q,R}, where Q is m by k, R is k by n, and matrix = Q R. Exact real matrices use fraction-free orthogonalization and delay square roots until Q/R materialization; N dispatches directly to the certified Householder backend.",
        "qr := qrDecomposition[{{1, 0}, {0, 1}, {1, 1}}]\n"
        "dot[at[qr, 0], at[qr, 1]]  ->  {{1, 0}, {0, 1}, {1, 1}}\n"
        "N[qrDecomposition[{{1, Pi}, {2, 3}}], 16]"),
    HELP_NOTE(SingularValueDecomposition,
        "Computes a reduced singular value decomposition.",
        "svd[matrix]\n"
        "N[svd[matrix], digits]",
        "matrix: An m by n real or complex matrix.\n"
        "digits: Optional significant digits supplied by an enclosing N.",
        "Returns {U,S,V} with k=min(m,n). Real input satisfies A=U S transpose[V]; complex input uses conjugateTranspose[V]. General numeric results are returned only after reconstruction and orthogonality checks pass.",
        "svd[{{3, 0}, {0, 4}}]\n"
        "N[svd[{{1, 2}, {3, 4}}], 16]\n"
        "s := svd[{{3, 0}, {0, 4}}]\n"
        "dot[dot[at[s, 0], at[s, 1]], transpose[at[s, 2]]]"),
    HELP_NOTE(ConditionNumber,
        "Computes the spectral condition number sigma_max/sigma_min.",
        "conditionNumber[matrix]\n"
        "N[conditionNumber[matrix], digits]",
        "matrix: A non-empty rectangular real or complex matrix.\n"
        "digits: Optional significant digits supplied by an enclosing N.",
        "Exact rank deficiency returns Infinity. Exact closed cases remain exact; general numerical evaluation uses the certified SVD backend and does not guess rank from a floating epsilon.",
        "conditionNumber[{{3, 0}, {0, 4}}]  ->  4/3\n"
        "conditionNumber[{{1, 2}, {2, 4}}]  ->  Infinity\n"
        "N[conditionNumber[{{1, 2}, {3, 4}}], 12]"),
    HELP_NOTE(PseudoInverse,
        "Computes the Moore-Penrose pseudoinverse.",
        "pseudoInverse[matrix]\n"
        "N[pseudoInverse[matrix], digits]",
        "matrix: A rectangular real or complex matrix.\n"
        "digits: Optional significant digits supplied by an enclosing N.",
        "Exact numeric matrices use exact rank factorization, including rank-deficient cases. General full-rank numerical matrices use certified SVD. A finite-precision rank deficiency is never inferred from an arbitrary threshold.",
        "pseudoInverse[{{1, 2}, {2, 4}}]  ->  {{1/25, 2/25}, {2/25, 4/25}}\n"
        "pseudoInverse[{{I, 0}, {0, 2I}}]  ->  {{-I, 0}, {0, -I/2}}\n"
        "N[pseudoInverse[{{1, 2}, {3, 4}}], 12]"),
    HELP_NOTE(LeastSquares,
        "Returns the minimum-norm least-squares solution of A x approximately equals b.",
        "leastSquares[A, b]\n"
        "N[leastSquares[A, b], digits]",
        "A: An m by n rectangular real or complex matrix.\n"
        "b: A vector of length m.\n"
        "digits: Optional significant digits supplied by an enclosing N.",
        "The result is A^+ b. Exact numeric inputs remain exact, including consistent or rank-deficient systems. General full-rank numerical inputs use the certified SVD pseudoinverse; uncertain numerical rank remains unevaluated.",
        "leastSquares[{{1, 0}, {0, 1}, {1, 1}}, {1, 2, 4}]  ->  {4/3, 7/3}\n"
        "leastSquares[{{1, 2}, {2, 4}}, {1, 2}]  ->  {1/5, 2/5}\n"
        "N[leastSquares[{{1, 0}, {0, 1}, {1, 1}}, {1, 2, 4}], 12]"),
    HELP_NOTE(CharacteristicPolynomial,
        "Returns the exact characteristic polynomial det(x I-A) of a square matrix.",
        "characteristicPolynomial[matrix, variable]",
        "matrix: A square matrix with exact real or complex Rational entries.\n"
        "variable: An unprotected user symbol used as the polynomial indeterminate.",
        "The polynomial is constructed by a division-free Berkowitz recurrence, so singular matrices require no pivot division. The result is exact; unsupported matrix entries remain unevaluated.",
        "characteristicPolynomial[{{1, 2}, {3, 4}}, x]  ->  x^2-5x-2"),
    HELP_NOTE(Eigenvalues,
        "Computes the eigenvalues of a square matrix.",
        "eigenvalues[matrix]\n"
        "N[eigenvalues[matrix], digits]",
        "matrix: A square exact or certified numeric matrix.\n"
        "digits: Optional significant digits supplied by an enclosing N.",
        "Exact closed cases remain exact; general N uses a certified Schur/eigenpair backend.",
        "eigenvalues[{{2, 0}, {0, 3}}]  ->  {2, 3}\n"
        "N[eigenvalues[{{1, 2}, {3, 4}}], 16]"),
    HELP_NOTE(Eigenvectors,
        "Computes matrix eigenvectors and returns them as columns.",
        "eigenvectors[matrix]\n"
        "N[eigenvectors[matrix], digits]",
        "matrix: A square exact or certified numeric matrix.\n"
        "digits: Optional significant digits supplied by an enclosing N.",
        "Repeated or defective cases remain unevaluated when a stable independent basis cannot be certified.",
        "eigenvectors[{{2, 0}, {0, 3}}]  ->  {{1, 0}, {0, 1}}\n"
        "N[eigenvectors[{{1, 2}, {3, 4}}], 16]"),
    HELP_NOTE(Eigensystem,
        "Computes paired eigenvalues and column eigenvectors.",
        "eigensystem[matrix]\n"
        "N[eigensystem[matrix], digits]",
        "matrix: A square exact or certified numeric matrix.\n"
        "digits: Optional significant digits supplied by an enclosing N.",
        "Returns {values, vectors}; column j of vectors corresponds to values[[j]] (extract with at).",
        "eigensystem[{{2, 0}, {0, 3}}]  ->  {{2, 3}, {{1, 0}, {0, 1}}}\n"
        "N[eigensystem[{{1, 2}, {3, 4}}], 16]"),

    HELP_NOTE(NumericDerivative,
        "Evaluates a symbolic derivative at a point with certified decimal arithmetic.",
        "diff[expression, variable, point]\n"
        "diff[expression, variable, point, digits]",
        "expression: Held while variable is bound and first differentiated by D.\n"
        "variable: A symbol.\n"
        "point: An exact value at which to evaluate.\n"
        "digits: Optional fractional decimal places; default 16.",
        "This is not a finite-difference formula: mmCal constructs D[expression,variable] first.",
        "diff[x^2, x, 3]  ->  6.0\n"
        "diff[sin[x], x, 0, 20]  ->  1.0000000000000000000"),
    HELP_NOTE(NumericIntegral,
        "Computes a certified numerical definite integral.",
        "nintegrate[expression, {variable, a, b}]\n"
        "nintegrate[expression, {variable, a, b}, digits]",
        "expression: Held while variable is locally bound.\n"
        "{variable,a,b}: A three-item iterator with finite exact bounds.\n"
        "digits: Optional fractional decimal places; default 16.",
        "Certified quadrature and derivative bounds must prove the final rounding. Wide real sin/cos intervals use certified ranges and adaptive subdivision. The whole interval is preflighted for singularities.",
        "nintegrate[x^2, {x, 0, 1}, 12]  ->  0.333333333333\n"
        "nintegrate[sin[x], {x, 0, Pi}, 12]  ->  2.00000000000\n"
        "nintegrate[sin[10*x], {x, 0, 1}, 6]  ->  0.183907"),

    HELP(Cbrt,
        "Computes the real cube root of a real value.",
        "cbrt[x]",
        "x: A real exact or certified numeric value; negative values are allowed.",
        "cbrt[-8]  ->  -2"),
    HELP(Hypot,
        "Computes sqrt[x^2+y^2] without discarding exact structure.",
        "hypot[x, y]",
        "x, y: Real numeric values.",
        "hypot[3, 4]  ->  5"),
    HELP_NOTE(Fma,
        "Computes a*b+c as one fused semantic operation.",
        "fma[a, b, c]",
        "a, b, c: Exact or certified numeric scalars.",
        "Exact operands stay exact; certified operands avoid an intermediate DecimalApproximation rounding.",
        "fma[2, 3, 4]  ->  10"),
    HELP(Clamp,
        "Clamps a real value to an inclusive interval.",
        "clamp[x, lower, upper]",
        "x: A real value.\n"
        "lower, upper: Real bounds with lower <= upper; approximate ordering must be certified.",
        "clamp[7, 0, 5]  ->  5"),
    HELP_NOTE(Proj,
        "Applies the complex projective projection helper.",
        "proj[z]",
        "z: A finite exact or certified complex value.",
        "For the currently supported finite values this is the identity; full Riemann-sphere infinity semantics are deferred.",
        "proj[3+4I]  ->  3+4I"),
    HELP(Cis,
        "Constructs the unit complex number cos[x]+I sin[x].",
        "cis[x]",
        "x: An angle; a Deg, Rad, or Grad suffix overrides angleMode[].",
        "cis[Pi/3]  ->  1/2+I sqrt[3]/2"),
    HELP(Polar,
        "Constructs a complex value from magnitude and angle as r*cis[theta].",
        "polar[r, theta]",
        "r: A real magnitude.\n"
        "theta: An angle; explicit Deg, Rad, or Grad overrides angleMode[].",
        "polar[2, Pi/3]  ->  1+I sqrt[3]"),
    HELP(NextPow2,
        "Returns the smallest exponent n for which 2^n is at least x.",
        "nextpow2[x]",
        "x: A positive real numeric value.",
        "nextpow2[9]  ->  4"),
    HELP(DegreeToRadian,
        "Converts a degree measure to radians.",
        "DtoR[x]",
        "x: A real degree value; do not append an angle-unit suffix.",
        "DtoR[180]  ->  Pi"),
    HELP(DegreeToGradian,
        "Converts a degree measure to gradians.",
        "DtoG[x]",
        "x: A real degree value; do not append an angle-unit suffix.",
        "DtoG[90]  ->  100"),
    HELP(RadianToDegree,
        "Converts a radian measure to degrees.",
        "RtoD[x]",
        "x: A real radian value; do not append an angle-unit suffix.",
        "RtoD[Pi]  ->  180"),
    HELP(RadianToGradian,
        "Converts a radian measure to gradians.",
        "RtoG[x]",
        "x: A real radian value; do not append an angle-unit suffix.",
        "RtoG[Pi]  ->  200"),
    HELP(GradianToDegree,
        "Converts a gradian measure to degrees.",
        "GtoD[x]",
        "x: A real gradian value; do not append an angle-unit suffix.",
        "GtoD[200]  ->  180"),
    HELP(GradianToRadian,
        "Converts a gradian measure to radians.",
        "GtoR[x]",
        "x: A real gradian value; do not append an angle-unit suffix.",
        "GtoR[200]  ->  Pi"),

    HELP_NOTE(Sum,
        "Adds values or evaluates a finite symbolic sum.",
        "sum[]\n"
        "sum[x1, x2, ...]\n"
        "sum[array]\n"
        "sum[expression, {variable, n}]\n"
        "sum[expression, {variable, a, b}]\n"
        "sum[expression, {variable, {values...}}]\n"
        "sum[expression, {{i, a, b}, {j, c, d}, ...}]",
        "x1, x2, ...: Scalar expressions, or supply one array to aggregate its elements.\n"
        "expression: Held with respect to the local iterator variable.\n"
        "Multiple iterators are nested left-to-right, with the left iterator outermost.",
        "Symbolic unit-step polynomial, geometric, telescoping, and basic binomial families are closed exactly when proven safe. Rational terms with two equal-slope affine denominator factors are partial-fractioned before a bounded shift search. Empty ranges return 0; otherwise unsupported symbolic families remain unevaluated.",
        "sum[]  ->  0\n"
        "sum[1, 2, 3]  ->  6\n"
        "sum[i^2, {i, 1, 5}]  ->  55\n"
        "sum[i+j, {{i,1,3},{j,1,2}}]  ->  21"),
    HELP_NOTE(Product,
        "Multiplies values or evaluates a finite symbolic product.",
        "prod[]\n"
        "prod[x1, x2, ...]\n"
        "prod[array]\n"
        "prod[expression, {variable, n}]\n"
        "prod[expression, {variable, a, b}]\n"
        "prod[expression, {variable, {values...}}]\n"
        "prod[expression, {{i, a, b}, {j, c, d}, ...}]",
        "x1, x2, ...: Scalar expressions, or supply one array to aggregate its elements.\n"
        "expression: Held with respect to the local iterator variable.\n"
        "Multiple iterators are nested left-to-right, with the left iterator outermost.",
        "Affine-factor products, telescoping products, factorial/rising-factorial forms, and safe exact finite fallback are supported. Empty ranges return 1.",
        "prod[]  ->  1\n"
        "prod[2, 3, 4]  ->  24\n"
        "prod[i, {i, 1, 5}]  ->  120\n"
        "prod[i+j, {{i,1,2},{j,1,2}}]  ->  72"),
    HELP_NOTE(Map,
        "Applies a function to scalar leaves or a selected brace level.",
        "map[function, value]\n"
        "map[function, value, level]\n"
        "map[function, value, {extraArguments...}]\n"
        "map[function, value, level, {extraArguments...}]",
        "function: A builtin or user-function symbol, written without brackets.\n"
        "value: An evaluated dense array or general ragged brace value.\n"
        "level: -1 for scalar leaves (default), 0 for the whole value, 1 for outer entries/rows, and deeper nonnegative integer levels.\n"
        "extraArguments: Appended after each selected value, using the target function's own held-argument rules.",
        "Branches shorter than a requested level are unchanged. Equal result shapes become dense arrays; differing lengths/ranks retain a general brace and outer row/block nesting. No selected entries means no function call and preserves all empty axes; existing empty rows are still visited at their selected level.",
        "map[sin, {0, Pi/2, Pi}]  ->  {0, 1, 0}\n"
        "map[sum, {{1,2},{3,4}}, 1]  ->  {3, 7}\n"
        "map[mean, transpose[{{1,2},{3,4}}], 1]  ->  {2, 3}\n"
        "map[solve, {x==1,x^2==4}, {x,Real}]"),
    HELP(Range,
        "Builds an inclusive exact arithmetic progression.",
        "range[n]\n"
        "range[a, b]\n"
        "range[a, b, step]",
        "n: An exact endpoint, producing 1 through n.\n"
        "a, b: Exact Integer or Rational endpoints.\n"
        "step: A nonzero exact Integer or Rational step; default 1.",
        "range[5]  ->  {1, 2, 3, 4, 5}\n"
        "range[0, 1, 1/3]  ->  {0, 1/3, 2/3, 1}\n"
        "range[5, 1, -2]  ->  {5, 3, 1}"),
    HELP_NOTE(Table,
        "Evaluates a held expression over a local range or finite value list.",
        "table[expression, {variable, count}]\n"
        "table[expression, {variable, a, b}]\n"
        "table[expression, {variable, a, b, step}]\n"
        "table[expression, {variable, {values...}}]\n"
        "table[expression, {{i,iterator...},{j,iterator...},...}]",
        "expression: Held and reevaluated for each iterator value.\n"
        "variable: A locally scoped symbol.\n"
        "count, a, b, step: Exact Integer or Rational range controls; step must be nonzero.\n"
        "values: A dense or ragged brace, evaluated once in the caller scope; dense arrays supply first-axis rows/blocks without flattening.",
        "The iterator shadows an outer definition only inside the body and is restored even if evaluation fails. Multiple iterators nest left-to-right and may depend on outer values. Equal result shapes become dense; variable shapes retain general braces. An empty iterator returns {} without evaluating its body or inner iterators; observed empty child shapes are retained.",
        "table[i^2, {i, 5}]  ->  {1, 4, 9, 16, 25}\n"
        "table[v^2, {v, {1,Pi,sqrt[2]}}]  ->  {1, Pi^2, 2}\n"
        "table[sum[p], {p, {{1,2},{3,4}}}]  ->  {3, 7}"),
    HELP_NOTE(Min,
        "Returns a provably least real observation, preserving the selected input value.",
        "min[x1, x2, ...]\n"
        "min[vector]",
        "Provide scalar observations or one non-empty rank-1 vector, including exact radicals/algebraic numbers and approximations.",
        "Uses exact algebraic order or rigorous information enclosures. An unproved extremum remains held with a warning; verified candidates cannot establish order. Matrix/ragged/mixed inputs are TypeError. Use map[f,A,1] for rows or reshape[A,{prod[dimensions[A]]}] for all elements.",
        "min[table[sqrt[i], {i, 2, 4}]]  ->  sqrt[2]\n"
        "min[x, 3]  ->  min[x, 3]"),
    HELP_NOTE(Max,
        "Returns a provably greatest real observation, preserving the selected input value.",
        "max[x1, x2, ...]\n"
        "max[vector]",
        "Provide scalar observations or one non-empty rank-1 vector, including exact radicals/algebraic numbers and approximations.",
        "Shares the min/statistics proof and shape contract. Input enclosures and precision are retained; an unproved extremum remains held with a warning. A globally proved extremum is allowed even when other input intervals overlap.",
        "max[table[-sqrt[i], {i, 2, 4}]]  ->  -sqrt[2]"),
    HELP_NOTE(Mean,
        "Computes the arithmetic mean of scalar observations or one vector.",
        "mean[x1, x2, ...]\n"
        "mean[vector]",
        "Provide scalar numeric/symbolic observations or one non-empty rank-1 vector. Complex arithmetic remains supported.",
        "Matrix/ragged/mixed inputs are TypeError. Use map[mean,A,1] for rows, map[mean,transpose[A],1] for columns, or mean[reshape[A,{prod[dimensions[A]]}]] for all elements. Sum/prod retain their all-dense-element contract.",
        "mean[1, 2, 4]  ->  7/3\n"
        "map[mean, {{1,2},{3,4}}, 1]  ->  {3/2, 7/2}"),

    HELP(Median,
        "Returns the middle value, averaging the middle pair for even data.",
        "median[x1, x2, ...]\n"
        "median[array]",
        "Provide one or more real numeric observations (exact or approximate), or one non-empty rank-1 array.",
        "median[{1, 2, 3, 4}]  ->  5/2"),
    HELP(Mode,
        "Returns the most frequent value or all tied modes.",
        "mode[x1, x2, ...]\n"
        "mode[array]",
        "Provide one or more comparable observations, or one non-empty rank-1 array.",
        "mode[1, 1, 2, 2]  ->  {1, 2}\n"
        "mode[1, 2, 3]  ->  {}"),
    HELP_NOTE(Quantile,
        "Computes a Type-7 quantile with exact interpolation.",
        "quantile[p, x1, x2, ...]\n"
        "quantile[p, array]",
        "p: An exact real probability in [0,1].\n"
        "data: One or more real numeric observations (exact or approximate), directly or as one rank-1 array.",
        "The probability is the first argument and remains exact Rational. Ordering requires proof from exact values or information enclosures; undecidable order remains held with a warning.",
        "quantile[1/4, 1, 2, 3, 4, 5, 6, 7]  ->  5/2"),
    HELP_NOTE(Percentile,
        "Computes a Type-7 percentile using a 0-to-100 scale.",
        "percentile[p, x1, x2, ...]\n"
        "percentile[p, array]",
        "p: An exact real percentage in [0,100].\n"
        "data: One or more real numeric observations (exact or approximate), directly or as one rank-1 array.",
        "percentile[p,...] is quantile[p/100,...].",
        "percentile[50, {1, 3, 5}]  ->  3"),
    HELP(VariancePopulation,
        "Computes population variance, dividing by n.",
        "var[x1, x2, ...]\n"
        "var[array]",
        "Provide one or more real numeric observations (exact or approximate), or one rank-1 array.",
        "var[1, 2, 3]  ->  2/3"),
    HELP(VarianceSample,
        "Computes unbiased sample variance, dividing by n-1.",
        "vars[x1, x2, ...]\n"
        "vars[array]",
        "Provide at least two real numeric observations (exact or approximate), or one rank-1 array of that length.",
        "vars[{1, 2, 3}]  ->  1"),
    HELP(StddevPopulation,
        "Computes the square root of population variance.",
        "stddev[x1, x2, ...]\n"
        "stddev[array]",
        "Provide one or more real numeric observations (exact or approximate), or one rank-1 array.",
        "stddev[1, 2, 3]  ->  sqrt[6]/3"),
    HELP(StddevSample,
        "Computes the square root of unbiased sample variance.",
        "stddevs[x1, x2, ...]\n"
        "stddevs[array]",
        "Provide at least two real numeric observations (exact or approximate), or one rank-1 array of that length.",
        "stddevs[{1, 2, 3}]  ->  1"),
    HELP(GeometricMean,
        "Computes the real geometric mean while preserving exact roots.",
        "geomean[x1, x2, ...]\n"
        "geomean[array]",
        "Provide one or more non-negative real numeric observations (exact or approximate), or one rank-1 array.",
        "geomean[1, 4, 1/32]  ->  1/2"),
    HELP(HarmonicMean,
        "Computes the harmonic mean n/sum[1/x].",
        "harmmean[x1, x2, ...]\n"
        "harmmean[array]",
        "Provide one or more nonzero real numeric observations (exact or approximate), or one rank-1 array.",
        "harmmean[1, 2, 6]  ->  9/5"),
    HELP(Rms,
        "Computes the root mean square.",
        "rms[x1, x2, ...]\n"
        "rms[array]",
        "Provide one or more real numeric observations (exact or approximate), or one rank-1 array.",
        "rms[1, -1, 1, -1]  ->  1"),
    HELP(MedianAbsoluteDeviation,
        "Computes the median absolute deviation from the median.",
        "mad[x1, x2, ...]\n"
        "mad[array]",
        "Provide one or more real numeric observations (exact or approximate), or one rank-1 array.",
        "mad[1, 1, 2, 2, 4]  ->  1"),
    HELP(MeanAbsoluteDeviation,
        "Computes the mean absolute deviation from the arithmetic mean.",
        "madR[x1, x2, ...]\n"
        "madR[array]",
        "Provide one or more real numeric observations (exact or approximate), or one rank-1 array.",
        "madR[1, 2, 3]  ->  2/3"),
    HELP(Skewness,
        "Computes population-moment skewness.",
        "skew[x1, x2, ...]\n"
        "skew[array]",
        "Provide real numeric observations (exact or approximate) with nonzero population variance.",
        "skew[1, 2, 3, 4, 5]  ->  0"),
    HELP(KurtosisPopulation,
        "Computes population excess kurtosis.",
        "kurtp[x1, x2, ...]\n"
        "kurtp[array]",
        "Provide real numeric observations (exact or approximate) with nonzero population variance.",
        "kurtp[-2, -1, 0, 1, 2]  ->  -13/10"),
    HELP(KurtosisSample,
        "Computes unbiased Fisher sample excess kurtosis.",
        "kurts[x1, x2, ...]\n"
        "kurts[array]",
        "Provide a sufficiently large real numeric sample (exact or approximate) with nonzero variance.",
        "kurts[-2, -1, 0, 1, 2]  ->  -6/5"),
    HELP(CoefficientVariation,
        "Computes population standard deviation divided by the mean.",
        "cv[x1, x2, ...]\n"
        "cv[array]",
        "Provide at least two real numeric observations (exact or approximate) with a nonzero mean.",
        "cv[10, 10, 10]  ->  0"),
    HELP(StandardError,
        "Computes sample standard deviation divided by sqrt[n].",
        "stderr[x1, x2, ...]\n"
        "stderr[array]",
        "Provide at least two real numeric observations (exact or approximate), or one rank-1 array.",
        "stderr[{1, 2, 3}]  ->  sqrt[3]/3"),
    HELP(ZScore,
        "Standardizes a value as (x-mean)/sigma.",
        "zscore[x, mean, sigma]",
        "x: A real value.\n"
        "mean: The population mean.\n"
        "sigma: A positive real standard deviation.",
        "zscore[5, 3, 1]  ->  2"),
    HELP(Iqr,
        "Computes the Type-7 interquartile range Q3-Q1.",
        "iqr[x1, x2, ...]\n"
        "iqr[array]",
        "Provide at least two real numeric observations (exact or approximate), or one rank-1 array of that length.",
        "iqr[1, 2, 3, 4]  ->  3/2"),
    HELP_NOTE(TrimMean,
        "Computes a mean after removing an equal fraction from each tail.",
        "trimmean[p, x1, x2, ...]\n"
        "trimmean[p, array]",
        "p: An exact fraction; floor[p*n] observations are removed from each tail.\n"
        "data: Exact real observations.",
        "The trim fraction is the first argument.",
        "trimmean[1/5, 1, 2, 100, 3, 4]  ->  3"),
    HELP_NOTE(WinsorMean,
        "Computes the mean after symmetric winsorization.",
        "winsor[p, x1, x2, ...]\n"
        "winsor[p, array]",
        "p: An exact tail fraction.\n"
        "data: Exact real observations.",
        "Tail observations are clipped to the retained boundary values instead of removed.",
        "winsor[1/5, 1, 2, 100, 3, 4]  ->  3"),
    HELP_NOTE(Winsorized,
        "Returns symmetrically winsorized data in its original order.",
        "winsorR[p, x1, x2, ...]\n"
        "winsorR[p, array]",
        "p: An exact tail fraction.\n"
        "data: Exact real observations.",
        "Unlike winsor, this returns the clipped observations rather than their mean.",
        "winsorR[1/5, 1, 2, 100, 3, 4]  ->  {2, 2, 4, 3, 4}"),
    HELP_NOTE(Covariance,
        "Computes exact population covariance of two datasets.",
        "cov[xData, yData]\n"
        "cov[x1, x2, ..., y1, y2, ...]",
        "xData, yData: Equal-length rank-1 arrays.\n"
        "Legacy scalar form: An even count split into equal first and second halves.",
        "The result divides by n, not n-1.",
        "cov[{1, 2, 3}, {2, 4, 6}]  ->  4/3"),
    HELP_NOTE(Correlation,
        "Computes Pearson product-moment correlation.",
        "corr[xData, yData]\n"
        "corr[x1, x2, ..., y1, y2, ...]",
        "xData, yData: Equal-length rank-1 arrays with nonzero variance.\n"
        "Legacy scalar form: An even count split into equal halves.",
        "Exact input preserves exact radicals and rational simplifications.",
        "corr[{1, 2, 3}, {2, 4, 6}]  ->  1"),
    HELP_NOTE(SpearmanCorrelation,
        "Computes Spearman rank correlation with exact average ranks for ties.",
        "corrspearman[xData, yData]\n"
        "corrspearman[x1, x2, ..., y1, y2, ...]",
        "xData, yData: Equal-length rank-1 arrays with nonzero rank variance.\n"
        "Legacy scalar form: An even count split into equal halves.",
        "Tied observations receive average ranks.",
        "corrspearman[{1, 1, 2}, {10, 10, 20}]  ->  1"),
    HELP_NOTE(PercentRank,
        "Returns the interpolated percentile rank of a value in a dataset.",
        "percentrank[x, x1, x2, ...]\n"
        "percentrank[x, array]",
        "x: The real numeric value to rank.\n"
        "data: Exact real observations, directly or as one rank-1 array.",
        "Observed ties use their average rank; values between observations are linearly interpolated.",
        "percentrank[3, 1, 2, 3, 4, 5]  ->  1/2\n"
        "percentrank[5/2, 1, 2, 3, 4]  ->  1/2"),

    HELP_NOTE(Dimensions,
        "Returns the rectangular dimensions known for an array or brace.",
        "dimensions[value]",
        "value: A dense array or general brace value.",
        "For a ragged brace, the longest rectangular prefix shared by every child is reported. Dense arrays retain all known axes, including axes after zero.",
        "dimensions[{{1, 2, 3}, {4, 5, 6}}]  ->  {2, 3}\n"
        "dimensions[{{1, 2}, {3}}]  ->  {2}"),
    HELP_NOTE(ArrayRank,
        "Returns the number of common rectangular dimensions.",
        "arrayRank[value]",
        "value: A dense array or general brace value.",
        "This is structural array rank, not linear-algebra matrixRank.",
        "arrayRank[{{1, 2}, {3, 4}}]  ->  2\n"
        "arrayRank[{{1, 2}, {3}}]  ->  1"),
    HELP(Length,
        "Returns the outer element count of an array or brace.",
        "length[value]",
        "value: An array or general brace, including a ragged brace.",
        "length[{{1, 2}, {3}}]  ->  2"),
    HELP_NOTE(ArrayGet,
        "Extracts an array element/slice or a finite SolutionSet branch with zero-based indices.",
        "at[array, index1, index2, ...]\n"
        "at[solutions, symbol]\n"
        "at[solutions, branchIndex]\n"
        "at[solutions, branchIndex, symbol]",
        "array: A dense array or general brace.\n"
        "indices: One or more zero-based integers within the corresponding dimensions.\n"
        "solutions: A SolutionSet returned by solve.\n"
        "branchIndex: A zero-based explicit solution-branch index.\n"
        "symbol: A solved variable whose binding value is requested.",
        "at[solutions,symbol] returns one value per unconditional finite branch as a vector, including {} for an empty result. The solver symbol is held even when assigned. Use at[solutions,0] to inspect the first branch and its conditions. Array prefixes return the remaining subarray. SolutionSet branch selection preserves branch conditions, free variables, multiplicity, and solver-variable domains; the three-argument form returns only the selected binding value.",
        "at[{{1, 2}, {3, 4}}, 1, 0]  ->  3\n"
        "at[solve[x^2 == 1, x], x]  ->  {1, -1}\n"
        "at[solve[x^2 == 1, x], 0]  ->  {x == 1}\n"
        "at[solve[{x+y == 3, x*y == 2}, {x,y}], 1, y]  ->  1"),
    HELP_NOTE(Reshape,
        "Changes array dimensions while preserving row-major element order.",
        "reshape[array, {d1, d2, ...}]",
        "array: A dense array or flat/general brace with the required element count.\n"
        "dimensions: A brace of non-negative integer sizes whose product matches the element count.",
        "reshape preserves axes after zero-length dimensions. A zero extent makes the element count zero even if preceding extents would overflow. Large empty shapes display compactly with reshape.",
        "reshape[{1, 2, 3, 4}, {2, 2}]  ->  {{1, 2}, {3, 4}}\n"
        "reshape[{}, {0, 3}]"),
    HELP(Identity,
        "Constructs an exact square identity matrix.",
        "identity[n]",
        "n: A non-negative integer matrix order.",
        "identity[2]  ->  {{1, 0}, {0, 1}}"),
    HELP(Zeros,
        "Constructs an exact rectangular zero matrix.",
        "zeros[rows, columns]",
        "rows, columns: Non-negative integer dimensions.",
        "zeros[2, 3]  ->  {{0, 0, 0}, {0, 0, 0}}\n"
        "zeros[0, 3]  ->  reshape[{}, {0, 3}]"),
    HELP(Trace,
        "Sums the main diagonal of a matrix.",
        "trace[matrix]",
        "matrix: A square rectangular matrix.",
        "trace[{{1, 2}, {3, 4}}]  ->  5"),
    HELP(Rows,
        "Returns the row count of a matrix.",
        "rows[matrix]",
        "matrix: A rank-2 rectangular array.",
        "rows[{{1, 2, 3}, {4, 5, 6}}]  ->  2"),
    HELP(Cols,
        "Returns the column count of a matrix.",
        "cols[matrix]",
        "matrix: A rank-2 rectangular array.",
        "cols[{{1, 2, 3}, {4, 5, 6}}]  ->  3"),
    HELP(Diag,
        "Extracts the main diagonal of a rectangular matrix.",
        "diag[matrix]",
        "matrix: A rank-2 rectangular array.",
        "diag[{{1, 2, 3}, {4, 5, 6}}]  ->  {1, 5}"),
    HELP(VectorCross,
        "Computes the exact three-dimensional cross product.",
        "cross[a, b]",
        "a, b: Rank-1 arrays of exactly three components.",
        "cross[{1, 0, 0}, {0, 1, 0}]  ->  {0, 0, 1}"),
    HELP_NOTE(VectorNorm,
        "Computes the Euclidean/Hermitian norm of a vector.",
        "norm[vector]",
        "vector: A rank-1 real or complex array.",
        "Complex components use conjugate products, so the result is a real magnitude.",
        "norm[{3, 4}]  ->  5\n"
        "norm[{3+4I}]  ->  5"),
    HELP(VectorManhattan,
        "Computes Manhattan (L1) distance as the sum of component magnitudes.",
        "manhattanDistance[a, b]",
        "a, b: Equal-length rank-1 real or complex arrays.",
        "manhattanDistance[{1, 2}, {4, 6}]  ->  7"),
    HELP(VectorEuclidean,
        "Computes Euclidean distance between two vectors.",
        "distance[a, b]",
        "a, b: Equal-length rank-1 real or complex arrays.",
        "distance[{1, 2}, {4, 6}]  ->  5"),
    HELP(VectorNormalize,
        "Divides a nonzero vector by its Hermitian norm.",
        "normalize[vector]",
        "vector: A nonzero rank-1 real or complex array.",
        "normalize[{3, 4}]  ->  {3/5, 4/5}"),
    HELP_NOTE(VectorProject,
        "Projects the first vector onto the direction of the second.",
        "projection[vector, onto]",
        "vector, onto: Equal-length rank-1 real or complex arrays; onto must be nonzero.",
        "Projection uses the Hermitian inner product inner[onto, vector]/inner[onto, onto].",
        "projection[{1, 2}, {0, 1}]  ->  {0, 2}"),
    HELP(VectorAngle,
        "Computes the angle between two nonzero vectors.",
        "vectorAngle[a, b, assumptions?]",
        "a, b: Equal-length nonzero rank-1 real vectors. assumptions is optional and may prove symbolic components real/nonzero.",
        "vectorAngle[{1, 0}, {0, 1}]  ->  Pi/2"),
    HELP(VectorReflect,
        "Reflects a vector across a hyperplane specified by its normal.",
        "reflectNormal[vector, normal]",
        "vector, normal: Equal-length rank-1 arrays; normal must be nonzero.",
        "reflectNormal[{1, 1}, {0, 1}]  ->  {1, -1}"),
    HELP(VectorReflectAxis,
        "Reflects a vector about an axis direction.",
        "reflectAxis[vector, axis]",
        "vector, axis: Equal-length rank-1 arrays; axis must be nonzero.",
        "reflectAxis[{1, 1}, {0, 1}]  ->  {-1, 1}"),
    HELP_NOTE(VectorInner,
        "Computes the Hermitian inner product of two vectors.",
        "inner[a, b]",
        "a, b: Equal-length rank-1 real or complex arrays.",
        "The first argument is conjugated: inner[a,b] = sum(conj[a_i] b_i). dot[a,b] remains a bilinear contraction.",
        "inner[{1, I}, {1, I}]  ->  2"),
    HELP(VectorOuter,
        "Computes the bilinear outer product of two vectors.",
        "outer[a, b]",
        "a, b: Rank-1 arrays.",
        "outer[{1, 2}, {3, 4}]  ->  {{3, 4}, {6, 8}}"),
    HELP(VectorRejection,
        "Returns the component of a vector orthogonal to a direction.",
        "rejection[vector, onto]",
        "vector, onto: Equal-length rank-1 real or complex arrays; onto must be nonzero.",
        "rejection[{1, 2}, {1, 0}]  ->  {0, 2}"),
    HELP_NOTE(OrthogonalQ,
        "Tests whether the rows of a matrix are pairwise Hermitian-orthogonal.",
        "orthogonalQ[vectors]",
        "vectors: A rank-2 array whose rows are vectors of a common dimension.",
        "Zero rows are allowed; this predicate tests pairwise orthogonality, not linear independence.",
        "orthogonalQ[{{1, 0}, {0, I}}]  ->  True"),
    HELP_NOTE(OrthonormalQ,
        "Tests whether the rows of a matrix are Hermitian-orthonormal.",
        "orthonormalQ[vectors]",
        "vectors: A rank-2 array whose rows are vectors of a common dimension.",
        "Each row must have Hermitian norm 1 and distinct rows must have zero Hermitian inner product.",
        "orthonormalQ[{{1, 0}, {0, I}}]  ->  True"),
    HELP_NOTE(LinearIndependentQ,
        "Tests whether the rows of a matrix are linearly independent.",
        "linearIndependentQ[vectors]",
        "vectors: A rank-2 array whose rows are vectors of a common dimension.",
        "Exact zero/nonzero decisions are required; unresolved symbolic dependence remains unevaluated.",
        "linearIndependentQ[{{1, 2}, {2, 4}}]  ->  False"),
    HELP_NOTE(GramSchmidt,
        "Builds an orthonormal basis for the row span using the Hermitian inner product.",
        "gramSchmidt[vectors]",
        "vectors: A rank-2 array whose rows are real or complex vectors of a common dimension.",
        "Provably dependent rows are dropped. If a required symbolic zero/nonzero decision is unknown, the expression remains unevaluated.",
        "gramSchmidt[{{1, 1}, {1, -1}}]  ->  {{sqrt[2]/2, sqrt[2]/2}, {sqrt[2]/2, -sqrt[2]/2}}"),
    HELP(Gradient,
        "Computes the gradient of a scalar field in Cartesian coordinates.",
        "grad[field, {x1, x2, ...}]",
        "field: A scalar symbolic expression.\n"
        "variables: A nonempty rank-1 array of distinct coordinate symbols.",
        "grad[x^2+y^2, {x, y}]  ->  {2x, 2y}"),
    HELP(Divergence,
        "Computes the divergence of a vector field in Cartesian coordinates.",
        "divergence[field, {x1, x2, ...}]",
        "field: A rank-1 array with one component per coordinate.\n"
        "variables: A nonempty rank-1 array of distinct coordinate symbols.",
        "divergence[{x, y, z}, {x, y, z}]  ->  3"),
    HELP_NOTE(Curl,
        "Computes the Cartesian curl of a two- or three-dimensional vector field.",
        "curl[field, variables]",
        "field: A rank-1 array with 2 or 3 components.\n"
        "variables: The matching 2 or 3 distinct coordinate symbols.",
        "For 2D fields curl[{P,Q},{x,y}] returns the scalar dQ/dx-dP/dy. For 3D fields it returns the usual vector curl.",
        "curl[{-y, x}, {x, y}]  ->  2\n"
        "curl[{0, 0, x*y}, {x, y, z}]  ->  {x, -y, 0}"),
    HELP_NOTE(Laplacian,
        "Computes the Cartesian Laplacian of a scalar or vector field.",
        "laplacian[field, {x1, x2, ...}]",
        "field: A scalar expression or rank-1 vector field.\n"
        "variables: A nonempty rank-1 array of distinct coordinate symbols.",
        "For a vector field the scalar Laplacian is applied componentwise.",
        "laplacian[x^2+y^2+z^2, {x, y, z}]  ->  6\n"
        "laplacian[{x^2, y^2}, {x, y}]  ->  {2, 2}"),
    HELP(Jacobian,
        "Computes the Jacobian matrix of a vector field.",
        "jacobian[field, {x1, x2, ...}]",
        "field: A rank-1 array of component expressions.\n"
        "variables: A nonempty rank-1 array of distinct coordinate symbols.",
        "jacobian[{x*y, x+y}, {x, y}]  ->  {{y, x}, {1, 1}}"),
    HELP(Hessian,
        "Computes the Hessian matrix of a scalar field.",
        "hessian[field, {x1, x2, ...}]",
        "field: A scalar symbolic expression.\n"
        "variables: A nonempty rank-1 array of distinct coordinate symbols.",
        "hessian[x^2+x*y+y^2, {x, y}]  ->  {{2, 1}, {1, 2}}"),
    HELP_NOTE(DirectionalDerivative,
        "Computes a directional derivative in Cartesian coordinates.",
        "directionalDerivative[field, direction, {x1, x2, ...}]",
        "field: A scalar symbolic expression.\n"
        "direction: A rank-1 array with one component per coordinate.\n"
        "variables: A nonempty rank-1 array of distinct coordinate symbols.",
        "The direction is not normalized automatically: this is the bilinear contraction direction dot grad[field]. Pass normalize[direction] when a unit direction is required.",
        "directionalDerivative[x^2+y^2, {1, 2}, {x, y}]  ->  2x+4y"),

    HELP(Expm1,
        "Computes exp[x]-1 with certified stability near zero.",
        "expm1[x]",
        "x: A real or complex exact/certified numeric value.",
        "expm1[0]  ->  0\n"
        "N[expm1[1/10^30], 50]"),
    HELP(Log1p,
        "Computes the principal log[1+x] with certified stability near zero.",
        "log1p[x]",
        "x: A real or complex exact/certified value; x=-1 is a branch singularity.",
        "log1p[0]  ->  0\n"
        "N[log1p[1/10^30], 50]"),
    HELP_NOTE(Sinc,
        "Computes the cardinal sine sin[x]/x with the removable value filled at zero.",
        "sinc[x]",
        "x: An angle; Deg, Rad, or Grad overrides angleMode[].",
        "The denominator is the angle converted to radians.",
        "sinc[0]  ->  1\n"
        "sinc[Pi/2]  ->  2/Pi\n"
        "sinc[90 Deg]  ->  2/Pi"),
    HELP_NOTE(Cosc,
        "Computes the cardinal cosine (1-cos[x])/x with its limit at zero.",
        "cosc[x]",
        "x: An angle; Deg, Rad, or Grad overrides angleMode[].",
        "The denominator is the angle converted to radians.",
        "cosc[0]  ->  0\n"
        "N[cosc[Pi/3], 20]  ->  0.47746482927568600731"),
    HELP_NOTE(Tanc,
        "Computes tan[x]/x with its removable value at zero.",
        "tanc[x]",
        "x: An angle away from tangent poles; Deg, Rad, or Grad overrides angleMode[].",
        "The denominator is the angle converted to radians.",
        "tanc[0]  ->  1\n"
        "tanc[Pi/4]  ->  4/Pi"),
    HELP(Sinhc,
        "Computes sinh[x]/x with the removable value 1 at zero.",
        "sinhc[x]",
        "x: A real or complex exact/certified numeric value.",
        "sinhc[0]  ->  1"),
    HELP(Tanhc,
        "Computes tanh[x]/x with the removable value 1 at zero.",
        "tanhc[x]",
        "x: A real or complex exact/certified value away from complex tanh poles.",
        "tanhc[0]  ->  1"),
    HELP(Expc,
        "Computes (exp[x]-1)/x with the removable value 1 at zero.",
        "expc[x]",
        "x: A real or complex exact/certified numeric value.",
        "expc[0]  ->  1"),
    HELP(Log2,
        "Computes the principal base-2 logarithm.",
        "log2[x]",
        "x: A nonzero real or complex value; positive real input gives a real result.",
        "log2[8]  ->  3"),
    HELP(Log10,
        "Computes the principal base-10 logarithm.",
        "log10[x]",
        "x: A nonzero real or complex value; positive real input gives a real result.",
        "log10[1000]  ->  3"),
    HELP_NOTE(Gamma,
        "Computes Euler's gamma function exactly when possible.",
        "gamma[x]\n"
        "N[gamma[x], digits]",
        "x: A real or complex value that is not a non-positive integer pole.\n"
        "digits: Optional significant digits supplied by an enclosing N.",
        "Certified numerical evaluation supports real and complex arguments away from poles; symbolic closed forms are available only at selected points.",
        "gamma[5]  ->  24\n"
        "gamma[1/2]  ->  sqrt[Pi]\n"
        "N[gamma[1/3], 20]  ->  2.6789385347077476337"),
    HELP_NOTE(LogGamma,
        "Computes log[abs[gamma[x]]] on the real axis.",
        "lgamma[x]",
        "x: A real value that is not a non-positive integer pole.",
        "This is a real log-magnitude function, kept distinct from a general complex LogGamma.",
        "lgamma[5]  ->  log[24]"),
    HELP_NOTE(LambertW,
        "Returns a branch of Lambert W, the inverse of w*exp[w].",
        "lambertw[z]\n"
        "lambertw[branch, z]",
        "z: An exact or certified numeric value.\n"
        "branch: An integer branch index; omission selects branch 0.",
        "Certified numerical evaluation accepts any integer branch at supported complex points. A branch cut or a region where the enclosure cannot be proved leaves the call unevaluated.",
        "lambertw[0]  ->  0\n"
        "lambertw[E]  ->  1\n"
        "N[lambertw[-1, -1/10], 20]  ->  -3.5771520639572972184"),
    HELP(Erf,
        "Computes the Gaussian error function.",
        "erf[x]\n"
        "N[erf[x], digits]",
        "x: A real or complex value.\n"
        "digits: Optional significant digits supplied by an enclosing N.",
        "erf[0]  ->  0\n"
        "N[erf[1], 20]  ->  0.84270079294971486934"),
    HELP(Erfc,
        "Computes the complementary error function 1-erf[x].",
        "erfc[x]\n"
        "N[erfc[x], digits]",
        "x: A real or complex value.\n"
        "digits: Optional significant digits supplied by an enclosing N.",
        "erfc[0]  ->  1"),
    HELP_NOTE(FresnelC,
        "Computes the Fresnel cosine integral from 0 to x.",
        "fresnelc[x]\n"
        "N[fresnelc[x], digits]",
        "x: A real or complex value for certified evaluation.\n"
        "digits: Optional significant digits supplied by an enclosing N.",
        "The definition is integral_0^x cos[Pi*t^2/2] dt and never depends on angleMode[].",
        "fresnelc[0]  ->  0\n"
        "N[fresnelc[1], 20]  ->  0.77989340037682282947"),
    HELP_NOTE(FresnelS,
        "Computes the Fresnel sine integral from 0 to x.",
        "fresnels[x]\n"
        "N[fresnels[x], digits]",
        "x: A real or complex value for certified evaluation.\n"
        "digits: Optional significant digits supplied by an enclosing N.",
        "The definition is integral_0^x sin[Pi*t^2/2] dt and never depends on angleMode[].",
        "fresnels[0]  ->  0\n"
        "N[fresnels[1], 20]  ->  0.43825914739035476608"),
    HELP_NOTE(Hypergeometric1F1,
        "Computes Kummer's confluent hypergeometric function 1F1.",
        "hypergeometric1F1[a, b, z]\n"
        "N[hypergeometric1F1[a, b, z], digits]",
        "a, b: Real or complex parameters, including finite-precision values when their input information suffices; b=0,-1,-2,... is generally a pole.\n"
        "z: A real or complex argument.",
        "Certified series evaluation is bounded by a proven tail and work budget. Exact terminating series and safe degenerations are simplified; a direct pole is not replaced by a parameter limit.",
        "hypergeometric1F1[0, 3, 2]  ->  1\n"
        "hypergeometric1F1[2, 2, 1]  ->  E\n"
        "N[hypergeometric1F1[1/6, 7/6, 1], 20]"),
    HELP_NOTE(Hypergeometric2F1,
        "Computes the principal Gauss hypergeometric function 2F1.",
        "hypergeometric2F1[a, b, c, z]\n"
        "N[hypergeometric2F1[a, b, c, z], digits]",
        "a, b, c: Real or complex parameters, including finite-precision values when their input information suffices; c=0,-1,-2,... is generally a pole.\n"
        "z: The real or complex argument on the principal branch.",
        "Certified evaluation covers |z|<1, the proven convergent z=1 case, and safe principal continuation for some |z|>1 inputs. General unit-circle and degenerate-parameter continuation remains unsupported; exact terminating series simplify when safe.",
        "hypergeometric2F1[-2, 1, 3, 1/2]  ->  17/24\n"
        "hypergeometric2F1[0, 2, 3, x]  ->  1\n"
        "N[hypergeometric2F1[1/2, 1/2, 3/2, 1/4], 20]"),
    HELP_NOTE(EllipticF,
        "Computes Legendre's incomplete elliptic integral of the first kind.",
        "ellipticF[phi, m]\n"
        "N[ellipticF[phi, m], digits]",
        "phi: The amplitude, always interpreted in radians.\n"
        "m: The elliptic parameter (not the modulus). The certified backend accepts real inputs along a provably safe real integration path.",
        "angleMode[] does not affect phi. General complex continuation and paths crossing a branch point are unsupported; there is no fixed |m|<1 restriction.",
        "ellipticF[x, 0]  ->  x\n"
        "N[ellipticF[1/2, 1/3], 20]  ->  0.5068477562654311092"),
    HELP_NOTE(EllipticE,
        "Computes Legendre's incomplete elliptic integral of the second kind.",
        "ellipticE[phi, m]\n"
        "N[ellipticE[phi, m], digits]",
        "phi: The amplitude, always interpreted in radians.\n"
        "m: The elliptic parameter. The certified backend accepts real inputs along a provably safe real integration path.",
        "angleMode[] does not affect phi. General complex continuation is unsupported; there is no fixed |m|<1 restriction.",
        "ellipticE[x, 0]  ->  x\n"
        "N[ellipticE[1/2, 1/3], 20]  ->  0.49331536201475850521"),
    HELP_NOTE(EllipticPi,
        "Computes Legendre's incomplete elliptic integral of the third kind.",
        "ellipticPi[n, phi, m]\n"
        "N[ellipticPi[n, phi, m], digits]",
        "n: The characteristic.\n"
        "phi: The amplitude, always interpreted in radians.\n"
        "m: The elliptic parameter. The certified backend accepts real inputs along a provably safe real integration path.",
        "Principal branches are used; angleMode[] does not affect phi. General complex continuation and paths crossing a pole are unsupported; there are no fixed |n|<1 or |m|<1 restrictions.",
        "ellipticPi[0, x, 0]  ->  x\n"
        "N[ellipticPi[1/5, 1/2, 1/3], 20]"),
    HELP_NOTE(ExponentialIntegralEi,
        "Computes the principal exponential integral Ei.",
        "Ei[x]\n"
        "N[Ei[x], digits]",
        "x: A real or complex value; the principal side of a cut and any singularity must be decidable.\n"
        "digits: Optional significant digits supplied by an enclosing N.",
        "Ei has branch structure; unsupported certified regions remain symbolic. Real-axis limits at 0 and +/-Infinity are known exactly.",
        "N[Ei[1], 20]  ->  1.8951178163559367555\n"
        "D[Ei[x], x]  ->  exp[x]/x\n"
        "limit[Ei[x], x, 0]  ->  -Infinity\n"
        "limit[Ei[x], x, -Infinity]  ->  0"),
    HELP_NOTE(SineIntegralSi,
        "Computes the entire sine integral Si.",
        "Si[x]\n"
        "N[Si[x], digits]",
        "x: A real or complex value; Si is entire.\n"
        "digits: Optional significant digits supplied by an enclosing N.",
        "Si is odd.",
        "Si[0]  ->  0\n"
        "Si[-1]  ->  -Si[1]\n"
        "N[Si[1], 20]  ->  0.94608307036718301494"),
    HELP_NOTE(CosineIntegralCi,
        "Computes the principal cosine integral Ci.",
        "Ci[x]\n"
        "N[Ci[x], digits]",
        "x: A real or complex value; the principal side of a cut and any singularity must be decidable.\n"
        "digits: Optional significant digits supplied by an enclosing N.",
        "Ci has logarithmic branch structure. On the principal branch, Ci[x] -> I Pi along the negative real axis at -Infinity.",
        "N[Ci[1], 20]  ->  0.33740392290096813466\n"
        "D[Ci[x], x]  ->  cos[x]/x\n"
        "limit[Ci[x], x, 0]  ->  -Infinity\n"
        "limit[Ci[x], x, -Infinity]  ->  I Pi"),
    HELP_NOTE(LogarithmicIntegralLi,
        "Computes the principal logarithmic integral li.",
        "li[x]\n"
        "N[li[x], digits]",
        "x: A real or complex value; the logarithmic singularity and ambiguous principal cut are excluded.\n"
        "digits: Optional significant digits supplied by an enclosing N.",
        "This is the offset-independent principal logarithmic integral with derivative 1/log[x]. li[0] is exactly 0 and li[1] is singular.",
        "li[0]  ->  0\n"
        "N[li[2], 20]  ->  1.0451637801174927848\n"
        "D[li[x], x]  ->  1/log[x]"),
    HELP_NOTE(Polylog,
        "Computes the principal polylogarithm Li_s[z].",
        "polylog[s, z]\n"
        "N[polylog[s, z], digits]",
        "s: A supported exact order, notably positive integers for certified series.\n"
        "z: The argument on the principal branch.",
        "Several low-order and special-point identities simplify exactly. Li_2 has safe continuation beyond |z|=1, while higher orders do not have general complex continuation there.",
        "polylog[0, z]  ->  z/(1-z)\n"
        "polylog[1, z]  ->  -log[1-z]\n"
        "polylog[2, 1]  ->  Pi^2/6\n"
        "N[polylog[2, 1/2], 20]"),
    HELP_NOTE(Beta,
        "Computes Euler's beta function where its defining Gamma ratio can be established.",
        "beta[a, b]",
        "a, b: Real parameters in supported nonsingular regions, including some negative noninteger values.",
        "General complex parameters are not certified. The implementation avoids unsafe unconditional Gamma-ratio expansion near cancellations.",
        "beta[2, 3]  ->  1/12\n"
        "beta[1/2, 1/2]  ->  Pi"),
    HELP_NOTE(BetaLog,
        "Computes the logarithm of Euler's beta function on its positive-real domain.",
        "betaln[a, b]",
        "a, b: Positive real values.",
        "This form is useful when beta itself would be very large or small.",
        "betaln[1/2, 1/2]  ->  log[Pi]"),
    HELP_NOTE(Zeta,
        "Computes the Riemann zeta function with exact special values where known.",
        "zeta[s]\n"
        "N[zeta[s], digits]",
        "s: A finite real or complex value except the pole at 1.",
        "Certified numerical evaluation attempts the critical strip and left half-plane as well as Re[s]>1; proof or work limits may still leave a call unevaluated.",
        "zeta[0]  ->  -1/2\n"
        "zeta[-2]  ->  0\n"
        "zeta[2]  ->  Pi^2/6\n"
        "N[zeta[3], 20]"),
    HELP_NOTE(Digamma,
        "Computes the logarithmic derivative of gamma.",
        "digamma[x]\n"
        "N[digamma[x], digits]",
        "x: A real or complex value that is not a non-positive integer pole.",
        "digamma[x] is D[lgamma[x],x] on the real lgamma domain. Certified N covers the positive real axis and complex inputs that can be shifted into the right half-plane with a certified asymptotic remainder.",
        "N[digamma[1], 20]  ->  -0.57721566490153286061\n"
        "N[digamma[1+I], 20]"),
    HELP_NOTE(Trigamma,
        "Computes the derivative of digamma (the order-1 polygamma function).",
        "trigamma[x]\n"
        "N[trigamma[x], digits]",
        "x: A real or complex value that is not a non-positive integer pole.",
        "Positive integer arguments have exact reductions. Certified complex N uses recurrence plus an Euler-Maclaurin enclosure in the right half-plane.",
        "trigamma[2]  ->  Pi^2/6-1\n"
        "N[trigamma[1], 20]  ->  1.6449340668482264365\n"
        "N[trigamma[1+I], 20]"),
    HELP_NOTE(IncompleteBeta,
        "Computes the regularized incomplete beta function I_x(a,b).",
        "ibeta[a, b, x]\n"
        "N[ibeta[a, b, x], digits]",
        "a, b: Positive real parameters; finite-precision input information is retained.\n"
        "x: A real value in [0,1]. Complex parameters and arguments are unsupported.",
        "Positive-integer a,b with exact Rational x can reduce to a finite binomial sum.",
        "ibeta[1, 1, 1/4]  ->  1/4\n"
        "ibeta[2, 3, 1/2]  ->  11/16\n"
        "N[ibeta[1/3, 2/3, 1/4], 20]"),
    HELP(GeneralizedBinomial,
        "Computes a generalized binomial coefficient by a finite product.",
        "binom[x, n]",
        "x: An exact scalar.\n"
        "n: A non-negative integer order.",
        "binom[1/2, 2]  ->  -1/8"),
    HELP(FallingFactorial,
        "Computes x*(x-1)*...*(x-n+1) as an exact finite product.",
        "fallingfact[x, n]",
        "x: An exact scalar.\n"
        "n: A non-negative integer order.",
        "fallingfact[5, 3]  ->  60"),
    HELP(RisingFactorial,
        "Computes x*(x+1)*...*(x+n-1) as an exact finite product.",
        "risingfact[x, n]",
        "x: An exact scalar.\n"
        "n: A non-negative integer order.",
        "risingfact[5, 3]  ->  210"),

    HELP_NOTE(RandSeed,
        "Sets or refreshes the current session's pseudorandom seed.",
        "randSeed[]\n"
        "randSeed[seed]",
        "seed: Optional integer. With no argument, entropy selects and returns a reproducible integer seed.",
        "Random state belongs to each KernelSession and is not cryptographically secure.",
        "randSeed[42]  ->  42\n"
        "a := rand[]\n"
        "randSeed[42]  ->  42\n"
        "rand[] == a  ->  True"),
    HELP_NOTE(Rand,
        "Generates an exact uniform real sample on a 53-bit dyadic lattice.",
        "rand[]\n"
        "rand[upper]\n"
        "rand[lower, upper]",
        "upper: A non-negative real bound, giving [0,upper).\n"
        "lower, upper: Real bounds with lower <= upper, giving [lower,upper).",
        "The result is an exact Rational and consumes session RNG state.",
        "randSeed[42]  ->  42\n"
        "rand[]  ->  227930101193189/1125899906842624"),
    HELP_NOTE(RandInt,
        "Generates an unbiased uniform integer from an inclusive range.",
        "randint[]\n"
        "randint[bound]\n"
        "randint[lower, upper]",
        "With no input the set is {0,1}.\n"
        "bound >= 0 gives [0,bound]; bound < 0 gives [bound,0].\n"
        "lower, upper are inclusive arbitrary-size integer bounds with lower <= upper.",
        "Rejection sampling avoids modulo bias; the function consumes session RNG state.",
        "randint[1, 6]\n"
        "randint[-5]"),
    HELP(Choice,
        "Selects one element uniformly from supplied choices.",
        "choice[x1, x2, ...]\n"
        "choice[array]",
        "Provide one or more values directly, or one non-empty rank-1 array.",
        "choice[2, 3, 5, 7]\n"
        "choice[{2, 3, 5, 7}]"),
    HELP_NOTE(RandN,
        "Generates a normally distributed symbolic sample with Box-Muller.",
        "randn[]\n"
        "randn[mean]\n"
        "randn[mean, sigma]",
        "mean: Optional real center; default 0.\n"
        "sigma: Optional non-negative real standard deviation; default 1.",
        "Uses explicit radians, consumes session RNG state, and is not cryptographically secure.",
        "randn[5, 0]  ->  5\n"
        "N[randn[], 8]"),

    HELP(Sqrt,
        "Computes the principal square root exactly when possible.",
        "sqrt[x]",
        "x: An exact, symbolic, or certified real/complex value.",
        "sqrt[72]  ->  6sqrt[2]\n"
        "sqrt[-4]  ->  2I"),
    HELP(Abs,
        "Computes real absolute value or complex magnitude.",
        "abs[x]",
        "x: A real or complex exact/certified value.",
        "abs[-3]  ->  3\n"
        "abs[3+4I]  ->  5"),
    HELP(Sign,
        "Returns real sign, or z/abs[z] for a nonzero complex value.",
        "sign[x]",
        "x: A real or complex exact/certified value.",
        "sign[-3]  ->  -1\n"
        "sign[3+4I]  ->  3/5+4/5I"),
    HELP(Re,
        "Returns the real part of a complex value.",
        "re[z]",
        "z: A real or complex exact/certified value.",
        "re[3+4I]  ->  3"),
    HELP(Im,
        "Returns the imaginary part of a complex value.",
        "im[z]",
        "z: A real or complex exact/certified value.",
        "im[3+4I]  ->  4"),
    HELP(Conj,
        "Returns the complex conjugate.",
        "conj[z]",
        "z: A real or complex exact/certified value.",
        "conj[3+4I]  ->  3-4I"),

    HELP_NOTE(Sin,
        "Computes sine with exact special-angle simplification where possible.",
        "sin[x]",
        "x: A real or complex angle. A bare real uses angleMode[]; Deg, Rad, or Grad overrides it.",
        "The default session angle mode is Rad.",
        "sin[Pi/6]  ->  1/2\n"
        "sin[30 Deg]  ->  1/2\n"
        "sin[100 Grad]  ->  1"),
    HELP_NOTE(Cos,
        "Computes cosine with exact special-angle simplification where possible.",
        "cos[x]",
        "x: A real or complex angle. A bare real uses angleMode[]; Deg, Rad, or Grad overrides it.",
        "The default session angle mode is Rad.",
        "cos[Pi/3]  ->  1/2\n"
        "cos[60 Deg]  ->  1/2"),
    HELP_NOTE(Tan,
        "Computes tangent with exact special-angle simplification and pole checks.",
        "tan[x]",
        "x: A real or complex angle away from tangent poles. A bare real uses angleMode[]; an explicit unit overrides it.",
        "Exact poles produce a DomainError rather than a fabricated finite value.",
        "tan[Pi/4]  ->  1\n"
        "tan[50 Grad]  ->  1"),
    HELP_NOTE(Cot,
        "Computes cotangent as the reciprocal of tangent, with pole checks.",
        "cot[x]",
        "x: A real or complex angle away from sine zeros. A bare real uses angleMode[].",
        "Exact poles produce a DomainError.",
        "cot[Pi/4]  ->  1"),
    HELP_NOTE(Sec,
        "Computes secant as the reciprocal of cosine, with pole checks.",
        "sec[x]",
        "x: A real or complex angle away from cosine zeros. A bare real uses angleMode[].",
        "Exact poles produce a DomainError.",
        "sec[Pi/3]  ->  2"),
    HELP_NOTE(Csc,
        "Computes cosecant as the reciprocal of sine, with pole checks.",
        "csc[x]",
        "x: A real or complex angle away from sine zeros. A bare real uses angleMode[].",
        "Exact poles produce a DomainError.",
        "csc[Pi/6]  ->  2"),
    HELP_NOTE(Asin,
        "Computes the principal inverse sine.",
        "asin[x]",
        "x: A real or complex value. Real results are expressed in the current angle mode.",
        "The real principal range is [-quarter-turn, quarter-turn].",
        "asin[1/2]  ->  Pi/6\n"
        "angleMode[Deg]  ->  Deg\n"
        "asin[1/2]  ->  30"),
    HELP_NOTE(Acos,
        "Computes the principal inverse cosine.",
        "acos[x]",
        "x: A real or complex value. Real results are expressed in the current angle mode.",
        "The real principal range is [0, half-turn].",
        "acos[1/2]  ->  Pi/3\n"
        "angleMode[Deg]  ->  Deg\n"
        "acos[1/2]  ->  60"),
    HELP_NOTE(Atan,
        "Computes the principal inverse tangent.",
        "atan[x]",
        "x: A real or complex value. Real results are expressed in the current angle mode.",
        "The real principal range is (-quarter-turn, quarter-turn).",
        "atan[1]  ->  Pi/4\n"
        "angleMode[Deg]  ->  Deg\n"
        "atan[1]  ->  45"),
    HELP_NOTE(Atan2,
        "Computes the quadrant-aware angle of the Cartesian point (x,y).",
        "atan2[y, x]",
        "y: The vertical coordinate.\n"
        "x: The horizontal coordinate. Both must be real; the result uses angleMode[].",
        "The argument order is y first, x second.",
        "atan2[1, -1]  ->  3Pi/4\n"
        "angleMode[Deg]  ->  Deg\n"
        "atan2[1, -1]  ->  135"),
    HELP(Sinh,
        "Computes the hyperbolic sine on its entire complex domain.",
        "sinh[x]",
        "x: A real or complex exact/certified value; angleMode[] does not apply.",
        "sinh[0]  ->  0"),
    HELP(Cosh,
        "Computes the hyperbolic cosine on its entire complex domain.",
        "cosh[x]",
        "x: A real or complex exact/certified value; angleMode[] does not apply.",
        "cosh[0]  ->  1"),
    HELP(Tanh,
        "Computes the hyperbolic tangent on its principal meromorphic domain.",
        "tanh[x]",
        "x: A real or complex exact/certified value away from complex poles.",
        "tanh[0]  ->  0"),
    HELP(Asinh,
        "Computes the principal inverse hyperbolic sine.",
        "asinh[x]",
        "x: A real or complex exact/certified value; angleMode[] does not apply.",
        "asinh[0]  ->  0"),
    HELP(Acosh,
        "Computes the principal inverse hyperbolic cosine.",
        "acosh[x]",
        "x: A real or complex exact/certified value; real output requires x>=1.",
        "acosh[1]  ->  0"),
    HELP(Atanh,
        "Computes the principal inverse hyperbolic tangent.",
        "atanh[x]",
        "x: A real or complex value away from branch singularities at -1 and 1.",
        "atanh[0]  ->  0"),
    HELP(Csch,
        "Computes the reciprocal of hyperbolic sine.",
        "csch[x]",
        "x: A real or complex value away from zeros of sinh.",
        "N[csch[1], 16]"),
    HELP(Sech,
        "Computes the reciprocal of hyperbolic cosine.",
        "sech[x]",
        "x: A real or complex value away from complex zeros of cosh.",
        "sech[0]  ->  1"),
    HELP(Coth,
        "Computes the reciprocal of hyperbolic tangent.",
        "coth[x]",
        "x: A real or complex value away from zeros of tanh.",
        "N[coth[1], 16]"),
    HELP_NOTE(Arg,
        "Returns the principal argument of a nonzero complex value.",
        "arg[z]",
        "z: A nonzero real or complex exact/certified value.",
        "The result carries an explicit angle unit, so it is not reinterpreted by a later angleMode[] change.",
        "arg[-1]  ->  Pi Rad\n"
        "N[arg[-1], 20]  ->  3.1415926535897932385 Rad"),
    HELP_NOTE(Log,
        "Computes the principal natural logarithm or a logarithm in an explicit base.",
        "log[x]\n"
        "log[base, x]",
        "x: A nonzero real or complex value.\n"
        "base: A nonzero value other than 1; it is the first argument in the two-argument form.",
        "Negative real input uses the principal complex branch.",
        "log[E]  ->  1\n"
        "log[-1]  ->  I Pi\n"
        "log[10, 1000]  ->  3"),
    HELP(Exp,
        "Computes the entire complex exponential.",
        "exp[x]",
        "x: A real or complex exact/certified value.",
        "exp[0]  ->  1\n"
        "exp[1]  ->  E"),

    HELP_NOTE(NumericalApproximation,
        "Returns a certified decimal approximation while preserving unsupported symbolic parts.",
        "N[expression]\n"
        "N[expression, digits]",
        "expression: Held until the precision context is established; arrays are traversed recursively.\n"
        "digits: Positive significant decimal digits; default 16. This is not digits after the decimal point.",
        "Supported operations prove a containing interval and unique final rounding. Existing low-precision values cannot regain hidden guard digits through an outer N.",
        "N[Pi, 20]  ->  3.1415926535897932385\n"
        "N[sqrt[2], 30]  ->  1.41421356237309504880168872421\n"
        "N[x+Pi, 20]  ->  3.1415926535897932385+x"),
    HELP_NOTE(Precision,
        "Returns a lower bound on guaranteed relative decimal digits.",
        "precision[x]",
        "x: An exact expression or a certified decimal approximation.",
        "Exact values return Infinity. If the information interval contains zero, relative precision is 0.",
        "precision[1/3]  ->  Infinity\n"
        "precision[N[1/3, 20]]  ->  19"),
    HELP_NOTE(Accuracy,
        "Returns a lower bound on guaranteed absolute decimal digits.",
        "accuracy[x]",
        "x: An exact expression or a certified decimal approximation.",
        "Exact values return Infinity; approximate values use their InformationEnclosure, not hidden guard digits.",
        "accuracy[1/3]  ->  Infinity\n"
        "accuracy[N[1/3, 20]]  ->  20"),
    HELP_NOTE(Explain,
        "Reports metadata already carried by an evaluated value or registered function.",
        "explain[value]\n"
        "explain[value, \"internal\"]",
        "value: Evaluated normally before inspection.\n"
        "\"internal\": Optional development mode adding representation diagnostics.",
        "explain is lightweight: it does not compute determinant, rank, eigenvalues, or other derived properties. Internal property names are not compatibility-stable.",
        "explain[Pi]\n"
        "explain[{{1, 2}, {3, 4}}]\n"
        "explain[sin]"),
    HELP_NOTE(Rationalize,
        "Converts certified decimal information to a simple exact Rational.",
        "rationalize[x]\n"
        "rationalize[x, tolerance]",
        "x: A decimal approximation, array/expression containing approximations, or an already exact value.\n"
        "tolerance: Optional non-negative exact real radius around the displayed value.",
        "Without tolerance, chooses the smallest-denominator Rational in the InformationEnclosure. With tolerance 0, converts the displayed finite decimal exactly.",
        "rationalize[N[1/3, 20]]  ->  1/3\n"
        "rationalize[N[Pi, 20], 1/1000]  ->  201/64"),
    HELP_NOTE(Root,
        "Represents a certified exact algebraic root without forcing a radical expansion.",
        "root[{a0, a1, ..., an}, k]\n"
        "root[{a0, a1, ..., an}, k, Complex]",
        "coefficients: Exact Rational coefficients of a0+a1*x+...+an*x^n, in ascending power order.\n"
        "k: A 1-based distinct-root index. Real roots are increasing; Complex roots use a deterministic certified order.\n"
        "Complex: Optional domain selector; omission selects real roots.",
        "The defining polynomial is normalized to monic square-free form. N[root[...,k],digits] refines its certified interval or disk. Real arithmetic selects a unique result root directly with a Sturm certificate, including when the resultant is reducible; Complex arithmetic reuses the matched certified root. Bounded literal Real Root expressions can stay in a shared number field until the final Root is formed. Sparse reducible higher-degree Roots can be reduced by bounded exact factorization. Resource-limited cases remain unevaluated.",
        "root[{-2, 0, 1}, 2]  ->  root[{-2, 0, 1}, 2]\n"
        "N[root[{-2, 0, 1}, 2], 30]  ->  1.41421356237309504880168872421\n"
        "N[root[{1, 0, 1}, 2, Complex], 30]  ->  I"),
    HELP_NOTE(MinimalPolynomial,
        "Returns the exact minimal polynomial over Q of a proven algebraic value.",
        "minimalPolynomial[value, variable]",
        "value: An exact algebraic expression supported by the AlgebraicNumber backend.\n"
        "variable: An unprotected user symbol used as the polynomial indeterminate.",
        "The function does not guess algebraicity from numerical approximations. Explicit calls also attempt bounded exact factorization of dense reducible higher-degree Root polynomials. The selected irreducible factor is returned only after exact real-root or certified complex-disk matching; unproved factors and resource-limited cases remain unevaluated. Ordinary Root construction keeps its cheaper sparse-only high-degree reduction policy.",
        "minimalPolynomial[sqrt[2]+sqrt[3], x]  ->  x^4-10x^2+1\n"
        "minimalPolynomial[root[{6,0,0,0,0,0,0,0,0,-5,0,0,0,0,0,0,0,0,1},1],x]  ->  x^9-2"),
    HELP_NOTE(Simplify,
        "Applies conservative exact simplification, optionally under assumptions.",
        "simplify[expression]\n"
        "simplify[expression, assumptions]",
        "expression: Any expression.\n"
        "assumptions: A predicate, array of predicates, or And-like condition set.",
        "Rewrites that would change principal branches or remove domain holes are not applied without sufficient assumptions.",
        "simplify[sin[x]^2+cos[x]^2]  ->  1\n"
        "simplify[sqrt[x^2], element[x, Real]]  ->  abs[x]\n"
        "simplify[sqrt[x^2], x >= 0]  ->  x"),
    HELP_NOTE(FullSimplify,
        "Searches a bounded set of equivalent forms for a lower-cost expression.",
        "fullSimplify[expression]\n"
        "fullSimplify[expression, assumptions]",
        "expression: Any expression.\n"
        "assumptions: A predicate, array of predicates, or And-like condition set.",
        "A shorter form is rejected when it changes the domain or principal-branch meaning.",
        "fullSimplify[x^2+2x+1]  ->  (1+x)^2\n"
        "fullSimplify[(x^2-1)/(x-1), x != 1]  ->  1+x"),
    HELP(Expand,
        "Expands products and non-negative integer powers.",
        "expand[expression]",
        "expression: An algebraic expression; expansion is bounded by resource limits.",
        "expand[(x+1)^3]  ->  x^3+3x^2+3x+1"),
    HELP(Factor,
        "Factors a polynomial expression over exact supported coefficients, including bounded general Q[x].",
        "factor[expression]",
        "expression: A polynomial or rational-algebraic expression in supported exact domains. General univariate Rational factor search is exact and resource-bounded.",
        "factor[x^2-1]  ->  (x-1)(x+1)\n"
        "factor[x^4+3x^2+2]  ->  (x^2+2)(x^2+1)"),
    HELP(Collect,
        "Collects like powers of a selected symbol.",
        "collect[expression, variable]",
        "expression: An algebraic expression.\n"
        "variable: The symbol whose powers should be grouped.",
        "collect[a*x+b*x+c, x]  ->  c+(a+b)x"),
    HELP_NOTE(GroebnerBasis,
        "Computes a reduced Groebner basis of an exact rational polynomial ideal.",
        "groebnerBasis[{p1, ...}, {x1, ...}]\n"
        "groebnerBasis[{p1, ...}, {x1, ...}, order]",
        "p1, ...: Exact Rational-coefficient multivariate polynomials.\n"
        "x1, ...: The declared polynomial-ring variables.\n"
        "order: Optional Lex, GrLex, or GrevLex; default GrevLex.",
        "The implementation uses bounded Buchberger reduction over Q[x1,...,xn]. Approximate coefficients are rejected rather than silently rationalized.",
        "groebnerBasis[{x y-1, y^2-x}, {x, y}, Lex]  ->  {x-y^2, y^3-1}"),
    HELP_NOTE(PolynomialReduce,
        "Divides an exact multivariate polynomial by an ordered divisor list.",
        "polynomialReduce[p, {g1, ...}, {x1, ...}]\n"
        "polynomialReduce[p, {g1, ...}, {x1, ...}, order]",
        "p: Exact Rational-coefficient dividend.\n"
        "g1, ...: Exact Rational-coefficient divisors.\n"
        "x1, ...: Polynomial-ring variables.\n"
        "order: Optional Lex, GrLex, or GrevLex; default GrevLex.",
        "Returns {{q1,...}, r} such that p=sum(qi gi)+r under the selected multivariate division order.",
        "polynomialReduce[x^2+y^2, {x-y, y^2-1}, {x, y}, Lex]  ->  {{x+y, 2}, 2}"),
    HELP_NOTE(Solve,
        "Solves equations, inequalities, or equation systems while preserving unresolved cases.",
        "solve[equation, variable]\n"
        "solve[equation, variable, domainOrConstraint]\n"
        "solve[equation, domain]\n"
        "solve[{equation1, ...}, {variable1, ...}]",
        "equation: An equality, ordered inequality, or brace of equations.\n"
        "variable: A user symbol, or a brace of symbols for a system.\n"
        "domain: Integer, Rational, Real, or Complex; default equation domain is Complex. A constraint may be used instead.",
        "Extract a vector of unconditional values with at[solutions,x]. Inspect a branch with at[solutions,0]. The domain-only shorthand infers a variable only when exactly one unknown user symbol exists. Square symbolic-coefficient linear systems use compact triangular/block solutions, pivot-free determinant coefficients, or held exact det expressions for large independent-parameter matrices. The nonsingular case is conditional on det != 0; singular parameter cases may remain unresolved. Affine Exp/Sin/Cos/Tan equations in the default Complex domain return integer-parameter periodic families. Principal inverse restrictions remain attached as branch conditions.",
        "solve[x^2==1, x]  ->  {x==1, x==-1}\n"
        "solve[x^2+1==0, x, Real]  ->  {}\n"
        "solve[{2x+3y==5, x-2y==9}, {x, y}]  ->  {{x==37/7, y==-13/7}}\n"
        "solve[{a*x+y==1, x==2, z==3, w==4, v==5}, {x,y,z,w,v}]  ->  {{x==2, y==-(2a-1), z==3, w==4, v==5}}\n"
        "solve[sin[x]==0, x]  ->  {x==Pi k where k in Integer}\n"
        "solve[exp[x]==1, x]  ->  {x==2I Pi k where k in Integer}"),

    HELP(Element,
        "Tests or states membership in a numeric domain.",
        "element[value, domain]",
        "value: An exact, symbolic, or certified value.\n"
        "domain: Integer, Rational, Real, or Complex.",
        "element[1/2, Integer]  ->  False\n"
        "element[Pi, Rational]  ->  False\n"
        "element[x, Real]  ->  element[x, Real]"),
    HELP_NOTE(If,
        "Selects exactly one branch after evaluating a Boolean condition.",
        "if[condition, trueExpression, falseExpression]",
        "condition: Must evaluate to True or False.\n"
        "trueExpression: Evaluated only when condition is True.\n"
        "falseExpression: Evaluated only when condition is False.",
        "if is a held special form; errors and random-number consumption in the unselected branch do not occur.",
        "if[True, 1, 1/0]  ->  1\n"
        "if[False, 1/0, 2]  ->  2"),
    HELP_NOTE(Cases,
        "Represents a scalar mathematical value by ordered conditional branches.",
        "cases[value1 if condition1; value2 if condition2; ...]\n"
        "cases[value if condition; defaultValue]",
        "value: A scalar expression; an unselected value is held.\n"
        "condition: A Boolean predicate.\n"
        "defaultValue: Optional final branch without a condition.",
        "Unlike if, cases is a first-class mathematical expression. Unknown conditions are preserved, while simplify can eliminate branches proven by assumptions. N approximates values without numericalizing predicates.",
        "cases[1/x if x != 0; 0 if x == 0]\n"
        "simplify[cases[1/x if x != 0; 0 if x == 0], x != 0]  ->  1/x"),
    HELP_NOTE(InputHistory,
        "Retrieves a previous input expression and reevaluates it in the current session.",
        "In[index]",
        "index: A nonzero integer. Positive values are absolute prompt numbers; negative values count prior input slots relative to the current input.",
        "In uses current definitions and RNG state. @, @@, @@@, ... abbreviate In[-1], In[-2], In[-3], ... . During replay a nested relative In counts from the saved line.",
        "2+3  ->  5\n"
        "In[1]  ->  5\n"
        "In[-1]\n"
        "N[@, 30]"),
    HELP_NOTE(OutputHistory,
        "Returns a stored successful output snapshot without reevaluation.",
        "Out[index]",
        "index: A nonzero integer. Positive values are absolute input numbers; negative values count successful outputs from the most recent.",
        "%, %%, %%%, ... abbreviate Out[-1], Out[-2], Out[-3], ... . Failed evaluations have no positive Out snapshot.",
        "2+3  ->  5\n"
        "Out[1]  ->  5\n"
        "Out[-1]\n"
        "%"),
    HELP(Exit,
        "Leaves the interactive calculator.",
        "Exit[]",
        "No arguments.",
        "Exit[]"),
    HELP_NOTE(Clear,
        "Clears user definitions and all input/output history in the current session.",
        "Clear[]",
        "No arguments.",
        "The next interactive prompt returns to In [1]. Builtins and protected constants are not removed.",
        "Clear[]"),
    HELP(Definitions,
        "Lists current global user variables and user-function definitions.",
        "Defs[]",
        "No arguments.",
        "x := 3\n"
        "f[t] := t^2\n"
        "Defs[]"),
    HELP_NOTE(Undefine,
        "Removes one or more user variable or user-function definitions.",
        "UnDef[name1, name2, ...]",
        "name1, name2, ...: Unevaluated user symbols; builtins and protected predefined symbols are rejected.",
        "Returns the number of supplied names whose definitions were actually removed.",
        "x := 3\n"
        "f[t] := t^2\n"
        "UnDef[x, f]  ->  2"),
    HELP_NOTE(Rule,
        "Constructs a first-class rule expression. The infix form lhs -> rhs is canonical syntax for Rule[lhs,rhs].",
        "Rule[lhs, rhs]\n"
        "lhs -> rhs",
        "lhs: An unevaluated expression.\n"
        "rhs: An expression evaluated when the Rule itself is evaluated.",
        "Rule holds only lhs. Arrow is right-associative, has lower precedence than comparisons, and higher precedence than :=. Rule is a general expression head, not an option-only construct.",
        "x -> 1+2  ->  x -> 3\n"
        "Rule[x, sin[Pi/2]]  ->  x -> 1\n"
        "a -> b -> c  ->  a -> b -> c"),
    HELP_NOTE(AngleMode,
        "Shows or changes the session's default angle unit.",
        "angleMode[]\n"
        "angleMode[Rad]\n"
        "angleMode[Deg]\n"
        "angleMode[Grad]",
        "unit: Optional Rad, Deg, or Grad. With no argument, reports the current mode.",
        "The default is Rad. An explicit unit suffix on a trigonometric argument always overrides this session setting.",
        "angleMode[]  ->  Rad\n"
        "angleMode[Deg]  ->  Deg\n"
        "sin[30]  ->  1/2"),
    HELP_NOTE(Plot,
        "Creates a held two-dimensional function-plot request for a finite real interval.",
        "Plot[expression, {variable, lower, upper}]\n"
        "Plot[expression, {variable, lower, upper}, PlotRange -> {ymin, ymax}]\n"
        "Plot[expression, {variable, lower, upper}, AspectRatio -> r]\n"
        "Plot[expression, {variable, lower, upper}, Ticks -> True|False]\n"
        "Plot[expression, {variable, lower, upper}, PlotPoints -> n]\n"
        "Plot[expression, {variable, lower, upper}, AngleUnit -> Rad|Deg|Grad]\n"
        "Plot[{expression1, expression2, ...}, {variable, lower, upper}]",
        "expression: A scalar expression in the bound variable; a one-dimensional array plots multiple curves.\n"
        "variable: The locally bound plot variable.\n"
        "lower, upper: Finite bounds evaluated before plotting.\n"
        "PlotRange: Optional finite increasing y range.\n"
        "AspectRatio: Optional positive finite height/width ratio.\n"
        "Ticks: True by default; False hides major tick marks and tick labels while keeping the axes.\n"
        "PlotPoints: Relative coarse-sampling density from 50 through 1024; 100 is the default density.",
        "Plot is held so the bound variable is not replaced by a session definition. The lowercase plot spelling remains a compatibility alias. Option names remain ordinary symbols rather than reserved words. The default physical canvas is 150x100 mm; an explicit AspectRatio preserves the 150 mm width and changes the height (1 -> 150x150 mm, 0.5 -> 150x75 mm). Explicit PlotRange uses no Automatic padding and curve geometry is clipped to the inner plot area. Ticks -> False suppresses major ticks and their labels but leaves the x/y axes visible. PlotPoints is a density multiplier: 50 halves the default coarse density, 100 preserves it, 200 doubles it, and 1024 is the maximum. It does not tighten adaptive chord tolerance or resample exact primitive geometry.",
        "Plot[sin[x], {x, -Pi, Pi}, PlotRange -> {-1, 1}]\n"
        "Plot[sin[x], {x, -Pi, Pi}, Ticks -> False]\n"
        "Plot[sin[40x], {x, -Pi, Pi}, PlotPoints -> 200]\n"
        "Export[Plot[{sin[x], cos[x]}, {x, -Pi, Pi}, AspectRatio -> 1], \"plot.svg\"]"),
    HELP_NOTE(ParametricPlot,
        "Creates a held two-dimensional parametric-curve request over a finite real parameter interval.",
        "ParametricPlot[{x, y}, {parameter, lower, upper}]\n"
        "ParametricPlot[{{x1, y1}, {x2, y2}, ...}, {parameter, lower, upper}]\n"
        "ParametricPlot[{x, y}, {parameter, lower, upper}, AspectRatio -> r]\n"
        "ParametricPlot[{x, y}, {parameter, lower, upper}, Ticks -> True|False]\n"
        "ParametricPlot[{x, y}, {parameter, lower, upper}, PlotPoints -> n]",
        "x, y: Scalar coordinate expressions in the bound parameter.\n"
        "parameter: The locally bound sampling parameter.\n"
        "AngleUnit: Rad, Deg or Grad, applying to both coordinates and the bounds.\n"
        "lower, upper: Finite parameter bounds.\n"
        "AspectRatio: Optional positive finite height/width ratio.\n"
        "Ticks: True by default; False hides major tick marks and labels while keeping axes.\n"
        "PlotPoints: Relative coarse-sampling density from 50 through 1024; 100 is the default density.",
        "Both coordinate expressions are analyzed independently and only their common real domain is sampled. Automatic x/y ranges are inferred from finite 2D samples. PlotRange is intentionally not accepted yet because ParametricPlot requires an unambiguous two-dimensional range syntax. Axis intersections and x/y extrema are preserved as sampled semantic vertices where refinement proves them. PlotPoints scales only non-exact adaptive geometry; exact lines, Beziers, circles, ellipses, and elliptic arcs keep their exact representation.",
        "ParametricPlot[{cos[t], sin[t]}, {t, 0, 2Pi}]\n"
        "ParametricPlot[{{cos[t], sin[t]}, {2cos[t], sin[t]}}, {t, 0, 2Pi}]\n"
        "ParametricPlot[{cos[31t], sin[29t]}, {t, 0, 2Pi}, PlotPoints -> 200]\n"
        "Export[ParametricPlot[{cos[t]^3, sin[t]^3}, {t, 0, 2Pi}, AspectRatio -> 1], \"astroid.svg\"]"),
    HELP_NOTE(Show,
        "Combines Plot, ParametricPlot and ListPlot requests into one shared view.",
        "Show[graphics1, graphics2, ...]\n"
        "Show[graphicsBraces]",
        "graphics: Held graphics requests or generated Arrays/ragged braces. Nested braces and Show calls expand in caller order.",
        "Outer arguments are evaluated once. Graphics payloads remain intact, empty braces are ignored, and at least one graphics request is required. Non-graphics leaves are errors. Children share a viewport/axes; option conflicts are rejected and each curve keeps its sampling interval.",
        "Show[table[Plot[i*x, {x,0,1}], {i,1,3}]]\n"
        "Export[Show[table[Plot[i*x, {x,0,1}], {i,1,3}]], \"curves.svg\"]"),
    HELP_NOTE(ListPlot,
        "Plot explicit one- or two-dimensional point data.",
        "ListPlot[{x1, x2, ...}]\n"
        "ListPlot[{{x1, y1}, {x2, y2}, ...}]\n"
        "ListPlot[data, Joined -> True|False]\n"
        "ListPlot[data, AspectRatio -> r, Ticks -> True|False]",
        "data: A non-empty 1D array, N x 1 array, or N x 2 array. Options: Joined, AspectRatio, Ticks, AngleUnit -> Rad|Deg|Grad.",
        "A one-dimensional array is placed on the number line as {x,0}. Nx1 data is equivalent. Nx2 data is interpreted as explicit 2D points. Higher-rank, three-column, and ragged data are rejected rather than projected implicitly. Joined defaults to False; Joined -> True preserves point markers and adds a polyline in input order. PlotPoints is not accepted because the input points are already explicit.",
        "ListPlot[{1, 2, 3, 4}]\n"
        "ListPlot[{{1, 2}, {3, 4}, {5, 1}}, Joined -> True]\n"
        "toNormal[ListPlot[{1, 2, 3}]]"),
    HELP_NOTE(Export,
        "Renders a plot request and writes it to a file.",
        "Export[object, file]\n"
        "Export[object, file, \"SVG\"]\n"
        "Export[object, file, \"EPS\"]\n"
        "Export[object, file, \"PDF\"]",
        "object: A Plot[...], ParametricPlot[...], ListPlot[...], or Show[...] request.\n"
        "file: A string path.\n"
        "format: Optional explicit format string.",
        "SVG, EPS, and PDF are supported vector backends. Without an explicit format, .svg, .eps, or .pdf is inferred from the file extension. With an explicit format, its canonical extension is appended when the supplied file name has a different or missing suffix; for example, file.svg with \"PDF\" becomes file.svg.pdf. PDF output is version 1.4 with classic xref and uncompressed readable objects/streams. Export returns the actual destination file string after a successful write.",
        "Export[Plot[sin[x], {x, -Pi, Pi}], \"plot.svg\"]  ->  \"plot.svg\"\n"
        "Export[Plot[x^3-x, {x, -2, 2}], \"plot.eps\"]  ->  \"plot.eps\"\n"
        "Export[Plot[sin[x], {x, -Pi, Pi}], \"plot.svg\", \"PDF\"]  ->  \"plot.svg.pdf\""),
};

#undef HELP
#undef HELP_NOTE

struct ConstantHelpEntry final {
    std::string_view name;
    std::string_view summary;
    std::string_view notes;
    std::string_view examples;
};

constexpr ConstantHelpEntry constantHelpEntries[] = {
    {"Pi", "The exact circle constant: circumference divided by diameter.",
        "Pi is protected, real, positive, irrational, and transcendental.",
        "Pi\nN[Pi, 20]  ->  3.1415926535897932385\nsin[Pi/6]  ->  1/2"},
    {"E", "The exact base of the natural logarithm.",
        "E is protected, real, positive, irrational, and transcendental.",
        "E\nlog[E]  ->  1\nexp[1]  ->  E"},
    {"Phi", "The exact golden ratio (1+sqrt[5])/2.",
        "Phi is a protected positive real algebraic constant.",
        "Phi\nN[Phi, 20]  ->  1.6180339887498948482"},
    {"I", "The exact imaginary unit satisfying I^2=-1.",
        "I is protected and is lowered to an exact complex number during evaluation.",
        "I^2  ->  -1\nabs[3+4I]  ->  5"},
    {"True", "The Boolean truth value.",
        "True is protected and is accepted by held conditionals such as if.",
        "if[True, 1, 2]  ->  1"},
    {"False", "The Boolean false value.",
        "False is protected and is accepted by held conditionals such as if.",
        "if[False, 1, 2]  ->  2"},
    {"Integer", "The domain of exact integers.",
        "Use it with element, simplify assumptions, or solve domain selection.",
        "element[3, Integer]  ->  True\nsolve[x^2==4, x, Integer]"},
    {"Rational", "The domain of exact rational numbers.",
        "Every Integer is Rational; known irrational constants are not.",
        "element[1/2, Rational]  ->  True\nelement[Pi, Rational]  ->  False"},
    {"Real", "The real-number domain.",
        "Use it with element, assumptions, and solve to select real branches and ordered inequalities.",
        "element[Pi, Real]  ->  True\nsolve[x^2+1==0, x, Real]  ->  {}"},
    {"Complex", "The complex-number domain.",
        "Complex is the default ambient domain for equation solving.",
        "element[I, Complex]  ->  True\nsolve[x^2+1==0, x, Complex]  ->  {x==I, x==-I}"},
    {"Infinity", "A positive extended-real infinity sentinel.",
        "It is used by limits and by precision/accuracy for exact values. Undefined combinations such as Infinity-Infinity return Indeterminate.",
        "limit[1/x, x, 0, 1]  ->  Infinity\n"
        "Infinity/Infinity  ->  Indeterminate\n"
        "precision[Pi]  ->  Infinity"},
    {"ComplexInfinity", "An infinite magnitude whose real or complex direction is undetermined.",
        "A nonzero exact value divided by exact zero produces ComplexInfinity. It is protected and is distinct from Indeterminate.",
        "1/0  ->  ComplexInfinity\n"
        "I/0  ->  ComplexInfinity\n"
        "ComplexInfinity^0  ->  Indeterminate"},
    {"Indeterminate", "A protected result for a numerical value that is not unambiguously defined.",
        "Arithmetic and scalar mathematical functions propagate it. It is not a real or complex number and is not equal to itself.",
        "0/0  ->  Indeterminate\n"
        "0^0  ->  Indeterminate\n"
        "sin[Indeterminate]  ->  Indeterminate"},
    {"Rad", "The radian angle-unit symbol and default angle mode.",
        "Append it to an angle expression or pass it to angleMode. A full turn is 2Pi Rad.",
        "sin[Pi/6 Rad]  ->  1/2\nangleMode[Rad]  ->  Rad"},
    {"Deg", "The degree angle-unit symbol.",
        "Append it to an angle expression or pass it to angleMode. A full turn is 360 Deg.",
        "sin[30 Deg]  ->  1/2\nangleMode[Deg]  ->  Deg"},
    {"Grad", "The gradian angle-unit symbol.",
        "Append it to an angle expression or pass it to angleMode. A full turn is 400 Grad.",
        "sin[100 Grad]  ->  1\nangleMode[Grad]  ->  Grad"},
};

[[nodiscard]] std::string_view trimHelpWhitespace(std::string_view text) noexcept {
    while (!text.empty() && (text.front() == ' ' || text.front() == '\t'))
        text.remove_prefix(1);
    while (!text.empty() && (text.back() == ' ' || text.back() == '\t'))
        text.remove_suffix(1);
    return text;
}

[[nodiscard]] const FunctionHelpEntry* findFunctionHelp(BuiltinId id) noexcept {
    for (const FunctionHelpEntry& entry : functionHelpEntries) {
        if (entry.id == id)
            return &entry;
    }
    return nullptr;
}

[[nodiscard]] const ConstantHelpEntry* findConstantHelp(std::string_view name) noexcept {
    for (const ConstantHelpEntry& entry : constantHelpEntries) {
        if (entry.name == name)
            return &entry;
    }
    return nullptr;
}

void printIndentedBlock(
    std::string_view heading,
    std::string_view contents,
    std::ostream& output) {
    if (contents.empty())
        return;

    output << heading << ":\n";
    while (true) {
        const std::size_t newline = contents.find('\n');
        output << "  " << contents.substr(0, newline) << '\n';
        if (newline == std::string_view::npos)
            break;
        contents.remove_prefix(newline + 1);
    }
}

void printArgumentCount(
    const evaluation::BuiltinDefinition& definition,
    std::ostream& output) {
    output << "Arguments: ";
    if (definition.minimumArguments == definition.maximumArguments) {
        output << definition.minimumArguments;
    }
    else if (definition.maximumArguments == evaluation::BuiltinDefinition::unlimited) {
        output << definition.minimumArguments << " or more";
    }
    else {
        output << definition.minimumArguments << " to " << definition.maximumArguments;
    }
    output << '\n';
}

[[nodiscard]] std::string argumentName(std::size_t index) {
    constexpr std::string_view commonNames[] = {"x", "y", "z"};
    if (index < 3)
        return std::string{commonNames[index]};
    return "arg" + std::to_string(index + 1);
}

[[nodiscard]] std::string generatedUsage(
    std::string_view name,
    const evaluation::BuiltinDefinition& definition) {
    std::string result{name};
    result.push_back('[');
    for (std::size_t index = 0; index < definition.minimumArguments; ++index) {
        if (index != 0)
            result += ", ";
        result += argumentName(index);
    }
    if (definition.maximumArguments != definition.minimumArguments) {
        if (definition.minimumArguments != 0)
            result += ", ";
        result += "...";
    }
    result.push_back(']');
    return result;
}

void printFunctionIndex(
    const evaluation::BuiltinRegistry& registry,
    std::ostream& output) {
    const auto available = registry.sourceFunctionNames();
    std::vector<std::string> names{available.begin(), available.end()};
    std::sort(names.begin(), names.end());

    output << "Functions (canonical names and callable aliases):\n  ";
    std::size_t column = 2;
    for (std::size_t index = 0; index < names.size(); ++index) {
        const std::size_t needed = names[index].size() + (index == 0 ? 0 : 2);
        if (index != 0 && column + needed > 78) {
            output << "\n  ";
            column = 2;
        }
        else if (index != 0) {
            output << ", ";
            column += 2;
        }
        output << names[index];
        column += names[index].size();
    }
    output << "\nUse :help <function> for description, input rules, and examples.\n";
}

void printConstantIndex(std::ostream& output) {
    output << "Constants and predefined symbols:\n  ";
    for (std::size_t index = 0; index < std::size(constantHelpEntries); ++index) {
        if (index != 0)
            output << ", ";
        output << constantHelpEntries[index].name;
    }
    output << "\nUse :help <name> for details.\n";
}

void printReplHelpSummary(std::ostream& output) {
    output
        << "REPL help:\n"
        << "  :help <function|constant>  show description, input rules, and examples\n"
        << "  :help functions            list built-in function names\n"
        << "  :help constants            list predefined symbols\n"
        << "  :fix <0..1000>|off         set fixed display digits\n"
        << "  :layout <auto|single|multi> set interactive output layout\n"
        << "  :status                    show session status\n"
        << "  :cancel                    discard unfinished interactive input at ...>\n"
        << "  :quit, :exit               leave the current session\n"
        << "  Exit[]                     leave the calculator\n";
}

void printConstantHelp(const ConstantHelpEntry& entry, std::ostream& output) {
    output << entry.name << '\n' << entry.summary << '\n';
    printIndentedBlock("Usage", entry.name, output);
    printIndentedBlock("Inputs", "This is a predefined symbol; use it without brackets.", output);
    printIndentedBlock("Notes", entry.notes, output);
    printIndentedBlock("Examples", entry.examples, output);
}

} // namespace

bool handleReplHelpCommand(
    std::string_view line,
    const evaluation::BuiltinRegistry& registry,
    std::ostream& output) {
    line = trimHelpWhitespace(line);
    if (!line.starts_with(":help"))
        return false;
    if (line.size() > 5 && line[5] != ' ' && line[5] != '\t')
        return false;

    const std::string_view requested = trimHelpWhitespace(line.substr(5));
    if (requested.empty()) {
        printReplHelpSummary(output);
        return true;
    }
    if (requested == "functions") {
        printFunctionIndex(registry, output);
        return true;
    }
    if (requested == "constants") {
        printConstantIndex(output);
        return true;
    }
    if (requested == ":fix" || requested == "fix") {
        output << "Usage: :fix <0..1000>|off\n";
        return true;
    }
    if (requested == ":layout" || requested == "layout") {
        output << "Usage: :layout <auto|single|multi>\n"
               << "Modes: auto (terminal-aware), single (canonical one-line), "
                  "multi (structured multi-line)\n";
        return true;
    }
    if (requested == ":status" || requested == "status") {
        output << "Usage: :status\n";
        return true;
    }
    if (requested == ":cancel" || requested == "cancel") {
        output << "At the ...> prompt, type :cancel on its own line to discard unfinished input.\n";
        return true;
    }
    if (requested == ":quit" || requested == "quit"
        || requested == ":exit" || requested == "exit") {
        output << "Usage: :quit\nAlias: :exit\n";
        return true;
    }
    if (const ConstantHelpEntry* constant = findConstantHelp(requested)) {
        printConstantHelp(*constant, output);
        return true;
    }

    const evaluation::BuiltinDefinition* definition = registry.find(requested);
    if (!definition || !definition->sourceCallable) {
        output << "No help for '" << requested << "'.";
        std::vector<std::string_view> constants;
        for (const auto& entry : constantHelpEntries)
            constants.push_back(entry.name);
        const std::string suggestion = registry.suggestSpelling(requested, constants);
        if (!suggestion.empty())
            output << " Did you mean '" << suggestion << "'?";
        output << "\nUse :help functions or :help constants to list available topics.\n";
        return true;
    }

    const expression::Symbol& canonicalSymbol = registry.symbol(definition->id);
    const evaluation::BuiltinDefinition* canonical = registry.find(canonicalSymbol);
    const std::string_view primaryName = canonical && canonical->sourceCallable
        ? canonicalSymbol.view()
        : requested;

    output << primaryName;
    if (requested != primaryName)
        output << " (alias: " << requested << ')';
    output << '\n';

    const FunctionHelpEntry* entry = findFunctionHelp(definition->id);
    if (!entry) {
        output << "Detailed help is not yet available for this registered builtin.\n";
        printIndentedBlock("Usage", generatedUsage(primaryName, *definition), output);
        printArgumentCount(*definition, output);
        return true;
    }

    output << entry->summary << '\n';
    printIndentedBlock("Usage", entry->usage, output);
    printArgumentCount(*definition, output);
    printIndentedBlock("Inputs", entry->inputs, output);
    printIndentedBlock("Notes", entry->notes, output);
    printIndentedBlock("Examples", entry->examples, output);
    return true;
}

} // namespace mmcal::cli
