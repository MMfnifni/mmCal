# mmCalculator – Mathematical Machinery Calculator

© 2021–2026 mmKreutzef (aka Daiki.NIIMI)  
Licensed under the BSD 3-Clause License

**Latest release: v1.6.1**

[English](README.md) | [日本語](README.ja.md)

mmCal is a command-line calculator and compact computer algebra system. It keeps integers, fractions, radicals, and symbolic expressions exact whenever possible. Use `N[expr,digits]` to request a numerical approximation.

## Examples - Six short mathematical puzzles

Enter the expressions after the `>` prompts in order. Angles use the default setting of radians. Start `mmCal --layout single` to display arrays on one line as shown here. See the [cheatsheet](docs/CHEATSHEET.md) and [reference](docs/reference.md) for syntax.

### Example 1 - How many digits does it take to spot the fraction?

Evaluate $e^{\pi\sqrt{163}}$ to 18 significant digits, then to 36.

```text
In [1]> N[exp[Pi*sqrt[163]],18]
Out[1]> 262537412640768744.0

In [2]> N[exp[Pi*sqrt[163]],36]
Out[2]> 262537412640768743.999999999999250073
```

The gap to the next integer is about $7.5\times10^{-13}$. The second line evaluates the original expression again at the higher precision.

### Example 2 - Two and four are solutions. Is there a third?

Substitution confirms that $2^x=x^2$ holds at $x=2$ and $x=4$. Where else do the curves meet?

```text
In [3]> N[at[solve[2^x==x^2,x,Real],x],10]
Out[3]> {-0.7666646960, 2.0, 4.0}
```

For negative $x$, the exponential increases while the square decreases. They switch order between $-1$ and $0$, so they meet exactly once in that interval.

### Example 3 - Can you tell the dice apart by their sum?

Roll two fair six-sided dice independently. Relabel one die with `1,2,2,3,3,4` and the other with `1,3,4,5,6,8`. How does the distribution of the sum change?

```text
In [4]> convolve[{1,1,1,1,1,1},{1,1,1,1,1,1}]
Out[4]> {1, 2, 3, 4, 5, 6, 5, 4, 3, 2, 1}

In [5]> convolve[{1,2,2,1},{1,0,1,1,1,1,0,1}]==%
Out[5]> True
```

Each input lists the number of faces marked 1, then 2, and so on. For example, `{1,2,2,1}` describes one 1, two 2s, two 3s, and one 4. Convolution counts the ways to make each sum from 2 through 12. Comparing with the previous result using `%` shows that all eleven counts match those of ordinary dice.

### Example 4 - Two integers hiding in a square root

Approximate $\sqrt{2}$ to 12 digits, recover a fraction, and try its numerator and denominator in Pell’s equation $p^2-2q^2=1$.

```text
In [6]> rationalize[N[sqrt[2],12]]
Out[6]> 665857/470832

In [7]> 665857^2-2*470832^2
Out[7]> 1

In [8]> expand[(3+2sqrt[2])^8]
Out[8]> 665857+470832sqrt[2]
```

The same integers turn up as coefficients in the expansion. The product of $3+2\sqrt{2}$ and $3-2\sqrt{2}$ is 1. Raising both factors to the eighth power preserves that product.

### Example 5 - A Fibonacci number as a residue

With $F_0=0$ and $F_1=1$, the coefficients of $1/(1-x-x^2)=1+x+2x^2+3x^3+5x^4+\cdots$ are the Fibonacci numbers starting at $F_1$. The coefficient of $x^{20}$ is $F_{21}$.

```text
In [9]> seriesCoefficient[1/(1-x-x^2),{x,0,20}]
Out[9]> 10946

In [10]> residue[1/(z^21*(1-z-z^2)),{z,0}]
Out[10]> 10946
```

Dividing by $z^{21}$ shifts the $z^{20}$ term to $z^{-1}$. Its coefficient is the residue at the origin.

### Example 6 - A quarter circle and two more ways to get its area

Compare the area of a quarter of the unit disk, a limit of finite sums, and an integral with an arbitrary real exponent $n>0$.

```text
In [11]> integrate[sqrt[1-x^2],{x,0,1}]
Out[11]> Pi/4

In [12]> limit[sum[n/(n^2+k^2),{k,1,n}],n,Infinity]
Out[12]> Pi/4

In [13]> integrate[sin[x]^n/(sin[x]^n+cos[x]^n),{x,0,Pi/2},n>0]
Out[13]> Pi/4
```

Each term is $\frac{1}{n}\frac{1}{1+(k/n)^2}$. This gives a Riemann sum for $1/(1+x^2)$ on $[0,1]$, so the limit is $\arctan 1-\arctan 0$.

In the last integral, replacing $x$ with $\pi/2-x$ swaps sine and cosine. The two integrands add to 1, so the integral is half the length of the interval for every positive $n$.

## v1.6.1

Use `at[solutions,variable]` to extract all values of a variable from a finite solution set. New functions handle implicit, inverse, and parametric derivatives, areas between curves, arc lengths, and proofs of inequalities on closed intervals. The CLI accepts multiline input and exports graphics to PNG and WebP. See the [changelog](CHANGELOG.md) for compatibility changes, including unit syntax and the return value of `factorint`.

## v1.6.0

v1.6.0 adds **first-class plotting/export infrastructure and moves the exact symbolic core toward broader general algorithms**. It keeps the certified numerical and branch/domain semantics established in v1.5.x while connecting plotting, factorization, integration, symbolic finite sums/products, and limits to substantially wider input families.

Major changes include:

- **Plot and Graphics**: added `Plot`, `ParametricPlot`, `ListPlot`, `Show`, `PlotRange`, `AspectRatio`, `Ticks`, `PlotPoints`, and SVG / EPS / PDF export. Parametric polynomials through degree three are recognized as exact Bézier geometry, while same-phase `C+A cos+B sin` forms become exact circles, ellipses, or elliptic arcs before sampling
- **Rules and language composition**: added first-class `Rule[lhs,rhs]` and the right-associative `lhs -> rhs` operator, allowing Plot options to remain ordinary Symbols interpreted by their consumer
- **General factorization**: connected `Q[x]` square-free decomposition, Berlekamp / Cantor–Zassenhaus, multi-good-prime factor-degree filtering, quadratic Hensel lifting, Zassenhaus recombination, and CLD + exact LLL as a bounded pipeline
- **Symbolic integration**: extended Hermite reduction / compact LRT residues, the Risch differential equation over `Q(x)`, single primitive/exponential differential towers, and primitive rational cases with exact reconstruction certificates
- **Symbolic sums/products and limits**: added finite symbolic iterators for `sum[expr,{i,a,b}]` / `prod[...]`, bounded Abramov-style Rational antidifferences, and broader rules for rational limits at infinity, `1^Infinity`, radical cancellation, and related exact forms
- **Performance**: factorization adaptively selects finite-field algorithms, good primes, lifting, and recombination; `fullSimplify` uses structural-hash memoization and expansion forecasting to reject oversized candidates before construction; Plot reuses common-expression registers and invariants and avoids sampling through exact geometry, certified period reduction, and Fresnel odd-symmetry caching

See **v1.6.0** in [`CHANGELOG.md`](CHANGELOG.md) for that release's detailed history. README, Reference, and Cheatsheet describe the current v1.6.1 behavior; release-by-release history remains in the changelog.

## 1. Getting started

On Windows, simply launch `mmCal.exe`.

Enter `:help` for help and `:quit` to exit. An open delimiter lets you continue the expression on the next line. Enter `:cancel` at the `...>` prompt to discard it.

The display precision and default angle unit can also be specified at startup.

```text
mmCal --fix 16 --angle Deg
mmCal --angle Rad
mmCal --angle Grad --fix 8
mmCal --layout multi
mmCal --eval "factor[x^2-1]"
mmCal --batch < expressions.txt
mmCal --version
```

- `--fix 16`: Display results with **up to 16(0..1000) digits after the decimal point**. Unnecessary trailing zeros are omitted
- `--angle Deg`: Treat trigonometric inputs without an explicit angle unit as degrees
- `--angle Rad`: Radians. This is the default
- `--angle Grad`: Gradians
- `--layout auto|single|multi`: Interactive REPL layout. The default `auto` structurally expands Arrays/Lists/`cases`/solution sets on a TTY and falls back to one-line output through pipes or redirects
- `--eval expr`: Evaluate one expression and write only its value to standard output
- `--batch`: Evaluate standard input one line at a time in one session.
- `-v`, `--version`: Print `mmCal ` followed by `MMCAL_VERSION_STRING` from `version.h`, then exit successfully
- `--help`, `-h`: Show concise startup usage. Use commands such as `:help sin` after startup for function details

`--eval` and `--batch` are automation modes: they do not emit the banner, prompts, `Out[...]` labels, or farewell. Values go to standard output; warnings and errors go to standard error. Stable exit codes are `0` for success, `2` for arguments, `3` for syntax/resource limits, `4` for evaluation errors, and `5` for internal errors. Batch mode continues after an error and returns the greatest exit code observed.

On Linux and similar systems, mmCal can be built from source using CMake 3.20 or later with GCC or Clang.

```text
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
```

For CMake-generated MSVC builds, `MMCAL_PARALLEL_COMPILE=ON` is the default and adds `/MP`. Disable it at configure time with `-DMMCAL_PARALLEL_COMPILE=OFF` when necessary. GCC and Clang do not receive a compiler-specific parallel-build flag; parallelism is delegated to Ninja, Make, or the selected build tool through `cmake --build ... --parallel`. Unity builds are intentionally not enabled by default because the existing large translation units would increase memory pressure and make incremental rebuilds coarser.

## 2. Exact values and decimal display are different things

mmCal is exact-first. Integers, rationals, finite decimal literals, radicals, complex values, and symbolic expressions remain exact whenever practical.

```text
1/3      -> 1/3
0.125    -> 1/8
sqrt[2]  -> sqrt[2]
```

Use `N[expr,p]` when a decimal approximation is wanted. `p` means significant decimal digits, not a fixed number of digits after the decimal point.

```text
N[1/3,20]
-> 0.33333333333333333333

N[Pi,30]
-> 3.14159265358979323846264338328
```

Exact integer components that remain mathematically exact after numerical evaluation are displayed without a redundant `.0`. `:fix` changes presentation only and does not replace the stored value.

Numerical values distinguish `ExactValue`, `CertifiedInterval`, and `VerifiedApproximation`. Use `precision`, `accuracy`, `rationalize`, and `explain` to inspect them. Detailed enclosure, provenance, stopping, and branch semantics are documented in the Reference.

## 3. Basic syntax

Function calls use square brackets `[]`; parentheses `()` are reserved for grouping.

```text
sin[Pi/6]
log[10,1000]
(x+1)^2
2Pi
```

Arrays and general brace containers use `{...}`.

```text
{1,2,3}
{{1,2},{3,4}}
```

See the Cheatsheet / Reference for assignment, comparisons, conditions, implicit multiplication, literals, and operator precedence. The first-class `Rule` expression used by options and similar consumers is written as `Rule[lhs,rhs]` or the right-associative `lhs -> rhs`.

## 4. Angles

Radians are the default. `angleMode` changes the session default, while `Deg` / `Rad` / `Grad` can be written explicitly in an expression.

Only `Deg`, `Rad`, and `Grad` are angle-unit names, including for `--angle`. The old suffixes `m`, `mm`, `cm`, `inch`, `deg`, `rad`, and `grad` are ordinary symbols: `2m^2` means `2*m^2`. The gradient function `grad[...]` remains available.

```text
sin[Pi/6]
angleMode[Deg]
sin[30]
sin[30 Deg]
```

Angle-conversion functions: `DtoR`, `DtoG`, `RtoD`, `RtoG`, `GtoD`, `GtoR`

## 5. Variables and user-defined functions

```text
x:=2
f[t]:=t^2+1
f[4]
-> 17
```

Definition/session operations: `Defs`, `UnDef`, `Clear`, `Exit`

See the Reference for evaluation and scoping rules.

## 6. Input/output history

`%` refers to the most recent successful output and `@` to the most recent input. Repeated forms such as `%%` / `@@` move further back.

The formal history functions are `In[n]` / `Out[n]`; positive indices are absolute and negative indices are relative.

```text
Out[-1]
In[-1]
```

`Out` returns a stored output snapshot, while `In` re-evaluates the stored input in the current definition environment. See the Reference for details.

## 7. Main mathematical features

The names below are the main canonical function names. Use `:help functions` for the complete current list including callable aliases, the Cheatsheet for examples, and the Reference for exact forms and domains.

### Numeric and complex

`N`, `precision`, `accuracy`, `rationalize`, `explain`, `sqrt`, `cbrt`, `abs`, `sign`, `re`, `im`, `conj`, `arg`, `cis`, `polar`, `proj`, `hypot`, `fma`, `clamp`

### Elementary functions

`exp`, `expm1`, `expc`, `log`, `log1p`, `log2`, `log10`

`sin`, `cos`, `tan`, `cot`, `sec`, `csc`, `asin`, `acos`, `atan`, `atan2`

`sinh`, `cosh`, `tanh`, `csch`, `sech`, `coth`, `asinh`, `acosh`, `atanh`

`sinc`, `cosc`, `tanc`, `sinhc`, `tanhc`

### Integer and discrete mathematics

`floor`, `ceil`, `trunc`, `round`, `frac`, `gcd`, `lcm`, `mod`, `rem`, `quotient`

`bitand`, `bitor`, `bitxor`, `bitnot`, `bitshiftl`, `bitshiftr`, `bitlength`, `bitcount`, `bitget`

`isprime`, `nextprime`, `prevprime`, `factorint`, `totient`, `perm`, `comb`, `fib`, `nextpow2`

### Symbolic algebra and calculus

`simplify`, `fullSimplify`, `expand`, `factor`, `collect`, `cases`

`series`, `normal`, `toNormal`

`D`, `implicitD`, `inverseD`, `parametricD`, `diff`, `integrate`, `nintegrate`, `limit`

`solve`, `root`, `groebnerBasis`, `polynomialReduce`, `element`, `if`

### Special functions

`gamma`, `lgamma`, `beta`, `betaln`, `ibeta`, `binom`, `fallingfact`, `risingfact`

`erf`, `erfc`, `zeta`, `digamma`, `trigamma`, `lambertw`

`fresnelc`, `fresnels`, `hypergeometric1F1`, `hypergeometric2F1`

`ellipticF`, `ellipticE`, `ellipticPi`

`Ei`, `Si`, `Ci`, `li`, `polylog`

When a symbolic result cannot be established safely, mmCal may return a Warning and leave the expression unevaluated rather than inventing a result.

## 8. Arrays, matrices, vectors, and statistics

### Arrays and sequence operations

`dimensions`, `arrayRank`, `length`, `at`, `reshape`, `zeros`, `identity`

`range`, `table`, `map`, `sum`, `prod`, `min`, `max`

Indices are zero-based.

### Matrices and linear algebra

`transpose`, `conjugateTranspose`, `madd`, `dot`, `det`, `inverse`, `rref`, `matrixRank`

`solveLinear`, `nullSpace`, `luDecomposition`, `qrDecomposition`, `svd`

`conditionNumber`, `leastSquares`, `pseudoInverse`

`characteristicPolynomial`, `eigenvalues`, `eigenvectors`, `eigensystem`

`trace`, `rows`, `cols`, `diag`

### Vectors

`cross`, `norm`, `manhattanDistance`, `distance`, `normalize`

`projection`, `rejection`, `vectorAngle`, `reflectNormal`, `reflectAxis`

`inner`, `outer`, `orthogonalQ`, `orthonormalQ`, `linearIndependentQ`, `gramSchmidt`

### Vector calculus

`grad`, `divergence`, `curl`, `laplacian`, `jacobian`, `hessian`, `directionalDerivative`

### Statistics

`mean`, `median`, `mode`, `quantile`, `percentile`

`var`, `vars`, `stddev`, `stddevs`, `geomean`, `harmmean`, `rms`

`mad`, `madR`, `skew`, `kurtp`, `kurts`, `cv`, `stderr`, `zscore`, `iqr`

`trimmean`, `winsor`, `winsorR`, `cov`, `corr`, `corrspearman`, `percentrank`

See the Reference for exact / finite-precision behavior and shape requirements.

## 9. FFT and random numbers

Signal processing: `dft`, `fft`, `ifft`, `convolve`

Random numbers: `randSeed`, `rand`, `randint`, `choice`, `randn`

Random generators keep session state and reproduce the same sequence when reseeded with the same value. They are not cryptographic generators.

## 10. Plot, Graphics, and Export

Plotting, composition, and vector output: `Plot`, `ParametricPlot`, `ListPlot`, `Show`, `Export`

```text
Plot[sin[x],{x,-Pi,Pi}]
ParametricPlot[{cos[t],sin[t]},{t,0,2Pi}]
ListPlot[{{0,0},{1,1},{2,4}},Joined -> True]
Export[Plot[sin[x],{x,-Pi,Pi}],"sin.svg"]
```

The main options are `PlotRange`, `AspectRatio`, `Ticks`, and `PlotPoints`, passed as `lhs -> rhs` rules. SVG, EPS, PDF, PNG, and WebP export are supported. PNG / WebP default to 254 dpi with 2x supersampling and a white background; `DPI`, `ImageSize`, `Antialiasing`, and `Background` are raster Export options. `Background->None` produces a transparent canvas. PNG uses adaptive scanline filters, bounded 32 KiB LZ77, bounded 3-byte-hash matching with a conditional 8-byte-hash alternative, two-token local lazy parsing, and dynamic-Huffman DEFLATE. WebP is a correctness-first lossless VP8L encoder using bounded pixel-wise LZ77 backward references, one-pixel lazy matching for short matches, a 16-entry color cache, an adaptive Predictor Transform, and Subtract Green Transform. Its five G/length/cache, R, B, A, and distance prefix trees are canonical Huffman codes derived from actual token frequencies, with repeat-coded code-length streams. Predictor modes are selected per 16x16 block from all 14 VP8L modes, while Subtract Green subtracts G from R and B modulo 256. The encoder actually writes the no-transform, Predictor, Subtract Green, and Subtract Green+Predictor candidates and keeps the smallest payload. See the Reference for exact geometry, sampling, discontinuities, canvas dimensions, `toNormal`, and backend details.

## 11. About Warnings

`D`, `integrate`, `limit`, `solve`, `N`, and other operations may return a Warning and leave an expression unevaluated when the current implementation cannot establish a safe result.

A Warning does not mean that the unevaluated expression is the mathematical answer. It reports conditions such as unresolved evaluation, insufficient assumptions or precision, or an unsupported backend. See the Reference for the detailed classification.

## 12. CLI help and display settings

```text
:help
:help sin
:help functions
:help constants
:fix 16
:fix off
:layout auto
:layout single
:layout multi
:status
:quit
:exit
```

`:help functions` lists the current canonical function names and callable aliases. `:help <function>` shows accepted forms and examples.

`:fix` changes decimal presentation only, `:layout` changes interactive REPL composition only, and `:status` reports current session state.

## 13. Naming

Ordinary mathematical functions use lowercase canonical names.

```text
sin cos log sqrt integrate solve
```

Short symbolic and session operations use proper names.

```text
D N In Out Exit Clear Defs UnDef
```

Use `:help functions` for the current complete name list including aliases.

## 14. Detailed documentation

- `docs/reference.md` — Detailed function, syntax, and current-behavior reference
- `docs/mathematics.md` — Mathematical policy for domains, principal values, and numerical evaluation
- `docs/architecture.md` — Internal architecture for developers
- `docs/grammar.ebnf` — Machine-readable overview of the grammar
- `docs/performance_optimization.md` — Performance work adopted or rejected, with benchmark rationale
- `docs/evaluation_budget.ja.md` — Request-scoped evaluation limits, cancellation, telemetry, and diagnostic contract (Japanese)
- `docs/multiprecision_implementation.ja.md` — Detailed Japanese notes on the multiprecision / certified numerical backend
- `CHANGELOG.md` — Major changes by release

## 15. License and trademarks

The source code is distributed under the **BSD 3-Clause License**. See `LICENSE` for the copyright permissions governing commercial use, modification, redistribution, and incorporation into other software.

**Use of the mmCal name, official logos, and related branding is addressed separately by `TRADEMARKS.md` .** The trademark policy does not prohibit independent GUIs, forks, commercial products, or other uses permitted by the BSD license; it is intended to avoid confusion about whether a third-party product is mmCal itself or is officially endorsed.

- [BSD 3-Clause License](LICENSE)
- [Trademark and Brand Policy](TRADEMARKS.md)

If mmCal is used in an academic publication or product, attribution beyond the BSD requirements is not mandatory, but a factual acknowledgement is appreciated.

## 16. Tests and development environment

After the 2026-10-14 integration optimization, Linux GCC validation passed **10,441 / 10,441 assertions** in nine groups and 73 internal suites, **3,515 / 3,515 public input rows** across 16 black-box files, **27 / 27** CLI automation contracts, **38 / 38** runner test methods, and **16 / 16** Engine workflows. See [test organization and review](tests/README.md) for responsibilities, redundancy, remaining gaps and group selection, and the [black-box guide](test_set/README.en.md) for corpus and session rules.
They focus especially on exact arithmetic, boundary values, domains, error classification, formatter round-trip parsing, and certified numerical enclosures. A separate `mmCal.Benchmarks` project provides fixed-seed randomized correctness checks, algorithm-threshold sweeps, and performance comparisons without mixing benchmark workloads into the ordinary test suite.

Primary Windows development environment:

- Windows 10 1909
- Intel Core i7-9800X
- Visual Studio Community 2026 / MSVC

Builds and tests are also performed on Linux with GCC and Clang.

LLMs are used as an auxiliary tool for documentation organization, implementation-policy review, test design, and organizing MathKnowledge such as integration rules.

## 17. Notes

This project aims to combine rigorous operator semantics with practical expression evaluation.
It also aims to remain easy to run as a lightweight CLI in research, design, and manufacturing environments.

And, ultimately, I am building the tool I want to use.

## 18. Disclaimer

This software is provided **AS IS**, as stated in the BSD 3-Clause License.
No express or implied warranties are made, including warranties of merchantability, fitness for a particular purpose, or non-infringement.
The author or copyright holders shall not be liable for any claim, damages, or other liability arising from or related to the software, whether in contract, tort, or otherwise.

By using this software, you acknowledge that all risks associated with its use are your own responsibility. The author shall not be liable for data loss, system malfunction, or other damage resulting from use of the software.

See `LICENSE` for the authoritative terms and disclaimer.

## Acknowledgements

I would like to thank my past self for starting this tool, the university and professors who provided a place to learn, and my current workplace for providing a real-world environment in which to use it.

In addition, the numerical calculations were implemented with reference to [DLMF](https://dlmf.nist.gov/). We would like to express our gratitude to the authors.

## Requests and feedback

Please submit requests, bug reports, and implementation proposals on GitHub. They are very welcome 🍀

## Future ideas

- It would be nice to have something like `for`
