# ModAB Root-Finding Algorithm

This is the official repository of the **Rational Modified Anderson-Björck** method (RModAB): a robust and efficient bracketing algorithm. It finds a single root of the scalar equation f(x) = 0 in the interval [x₁, x₂], where f(x) is a continuous function and f(x₁) and f(x₂) have opposite signs. It needs only one value of f per iteration, and no derivatives.

Available in [**C**](C), [**C#**](C%23), [**Python**](Python) ([`pip install pymodab`](https://pypi.org/project/pymodab/)), [**Cython**](Cython), [**Julia**](Julia), [**Fortran**](Fortran), [**Rust**](Rust), [**Zig**](Zig), [**Java**](Java), [**TypeScript**](TypeScript), [**MATLAB/Octave**](MATLAB), [**Wolfram Language**](Wolfram), [**Excel/VBA**](VBA) and [**C++ for ROOT.CERN**](ROOT.CERN-CXX), and in arbitrary precision with [**MPFR**](MPFR) and [**mpmath/gmpy2**](Python/mpmath).

[![PyPI Downloads](https://static.pepy.tech/personalized-badge/pymodab?period=total&units=INTERNATIONAL_SYSTEM&left_color=BLACK&right_color=GREEN&left_text=downloads)](https://pepy.tech/projects/pymodab)

## ✨ Main properties

- **Guaranteed convergence.** RModAB always keeps the root inside the bracket. In the worst case, it needs at most 14 evaluations to halve the bracket width. Across the 101 test problems, it takes at most 42 evaluations to converge, which is less than 53 for bisection.
- **Fast convergence at simple roots.** The typical order is **1.870** per evaluation, compared with 1.618 for the secant method and 1.839 for Brent and Chandrupatla.
- **[Flat](#flat-roots) and [steep](#steep-roots) roots.** RModAB reuses earlier function values to detect such roots and straighten the curve around them to boost the interpolation.
- **Fewer function calls.** Across [101 test problems](#%EF%B8%8F-benchmarks), RModAB used 2.5 times fewer evaluations than Brent and newarly 3.9 fewer than bisection
- **Floating-point safeguards.** RModAB handles overflow, underflow, infinities, NaN and tolerances smaller than the gap between adjacent numbers.

## 📕 How it works

RModAB combines two methods, and switches between them, when appropriate. It always starts with **bisection**: evaluates the midpoint and keeps the half where the sign changes. Once the graph gets close enough to straight, it switches to **rational/secant interpolation**, using the discarded endpoints for better prediction of the next root approximation `x`. Then it shrinks the bracket to the part with opposite residual signs. If one endpoint remains fixed, it applies an **Anderson-Björck** (A&B) correction to reduce its weight `w` and pull the next prediction toward it. If interpolation fails to shrink the bracket faster, RModAB returns to bisection.

RModAB keeps track of the following data:

- `b` - the point evaluated last, and `a` - the opposite end of the bracket;
- `a₀`, `b₀` - the previously discarded bracket enpoints, beyond `a` and `b`, respectively. They cost no additional evaluations and show how the function bends;
- `w` - the Anderson-Björck weight of `f(a)` (initially `w = 1`). It is used only for interpolation. All tests use the true values of `f`.
- `margin` - a shrinking factor that scales the tolerance of the linearity test to avoid switching between methods over and over (initially `margin = 1`).

Each iteration goes through the following steps:

1. **New point** - In bisection mode, `x` is the midpoint. In interpolation mode, it is given by the [rational step](#the-rational-step) below.
2. **Convergence check** - If `|a − b| ≤ ε`, return `x`. The tolerance is `ε = aTol + rTol·|x|` (or `xTol·max(|x|, 1)` in some of the language ports).
3. **Closing step** - If `x` is within `ε/2` of a bracket endpoint, it is moved further inside, aiming to land on the other side of the root. So the bracket closes even when all points come from one side.
4. **Evaluation** - Calculate `f(x)`. If it is exactly 0, return `x`.
5. **Switching test** (in bisection mode) - Compare `f(x)` with the value of the chord at the midpoint, `yₘ = (f(a) + f(b))/2`. Switch to interpolation if
   `|yₘ − f(x)| < k·(|yₘ| + |f(x)|)`, where `k = margin·(1 − |yₘ/(f(b) − f(a))|)²`. If the test fails, it checks for a [flat root](#flat-roots).
6. **Bracket update** - `x` replaces the end where `f` has the same sign, and becomes the new `b`:
   - If it replaces `a`, the old `b` becomes the new `a`, and `w = 1`.
   - If it replaces `b`, the end `a` is retained. In interpolation mode, its weight is then scaled by `m = 1 − f(x)/f(b)`, or by `0.5` if `m ≤ 0`. This represents the Anderson-Björck correction that pulls the next points towards `a`, so that this end does not get stuck.
7. **Fallback check** (in interpolation mode) - Returns to bisection if the bracket lags behind: it is more than 4 times wider than bisection would have achieved after switching to interpolation. There are two exceptions, for steps that reduce the residual `|f|` fast. It allows up to 7 such steps if the reduction is more than 42 times, or up to 3 for more than 4 times. Each return halves `margin`, so the next switch is harder.

### The rational step

The original Anderson-Björck method uses a straight line through `(a, w·f(a))` and `(b, f(b))` for interpolation. RModAB replaces the line with a rational function that also goes through the two discarded bracket edpoints, so that it follows the curvature:

&emsp;&emsp;`g(x) = (x − r) / (p·x² + q·x + s)`

The rational model provids a higher order of convergence than the linear one. Its root `r` is found directly, without solving the equation each time. If one side has no dropped point yet, then `p = 0` and the model goes through three points. Two safeguards keep the step reliable:

- **Limits** - The step is measured from the end with the smaller ordinate, and is kept within 0.3 to 1.7 of the secant step. So `x` is always inside the bracket.
- **Curvature test** - If the curvature changes sign between the left and the right three points, there is an inflection and the plain secant step is used.

The step costs a few dozen arithmetic operations. For linear and linear-fractional functions, it finds the root almost immediately.

### Flat roots

At a root of multiplicity `m > 1`, the function is flat. We will assume that it has the shape `f(x) ≈ c·(x − r)ᵐ`. The linearity test never succeeds, so the method keeps bisecting. However, if we transform `f` by the expression `F = sign(f)·|f|^(1/m)`, the new function `F` has the same root, and its graph is almost a straight line, which is very suitable for interpolation. So RModAB tries to detect `m > 1` during bisection, without new evaluations of `f`:

1. **Fit** - The two ends of the bracket and the midpoint determine the exponent `h = 1/m`. It is the solution of `pʰ − qʰ = 2`, where `p` and `q` are the ratios of `|f|` at the two endpoints to `|f|` at the midpoint. `p` is for the end on the same side of the root as the midpoint. A rational function of `ln q / ln p` gives it directly, with an error of about 0.1 %.
2. **Check** - The exponents from three bisection steps in a row must settle: the last two differ by at most 5 % (less after each return to bisection), and by no more than the previous two. If `m` is within 10 % of an odd integer (also less after each return to bisection), it is rounded to it, because a smooth function that changes sign has a root of odd multiplicity. Otherwise, it is rounded to a multiple of 1/2 if there is one very close, as for `x·|x|`. If not, one step of Halley's method makes it more exact. An exponent is not rounded either, if the three agree within 0.3 % and the rounded value is more than 1 % away, as for `sign(x)·|x|^3.2`.
3. **Interpolation** - All values of `f` are replaced by `sign(f)·|f|ʰ`, and the method goes on with the same rational steps. If a step does not even halve them, or the bracket lags behind as in step 7, the true values are restored and the method returns to bisection.

This works for any function of the kind `(x − r)ᵐ·g(x)`, where `g` is smooth and `g(r) ≠ 0`, for example `(x³ + x − 1)³` or `tan(x) − x`. It does not help if `f` behaves differently on the two sides of the root, for example `x³` on the left and `x⁵` on the right. Then the method mostly bisects. After 12 fits that do not settle, it stops looking.

This step is in all language versions. The [MPFR](MPFR) and [mpmath](Python/mpmath) versions find `m` more exactly, to keep up with their precision.

### Steep roots

At a root with `m < 1`, the function is steep: `f(x) ≈ c·(x − r)ᵐ`, for example `∛x`. Interpolation keeps shrinking the bracket there, so the method does not return to bisection, but each step reduces `|f|` only a few times. So RModAB looks for `m` during these slow steps, again without new evaluations of `f`:

1. **Fit** - After an interpolation step that reduces `|f|` less than 6 times, the two ends of the bracket before the step and the new point between them determine `h = 1/m > 1`. It is the solution of `(pʰ + qʰ)/(1 + qʰ) = c`, found by Halley's method. Here, `p` and `q` are the ratios of `|f|` at the two ends to `|f|` at the new point, `p` for the end on its side of the root, and `c` is the width of the bracket relative to the distance from the new point to the opposite end.
2. **Check** - The exponents from two such steps must differ by at most 5 % (less after each return to bisection). Then `h` is rounded to an odd integer or to a multiple of 1/2, if it is close to one, unless the two exponents agree within 0.1 % and the rounded value is more than 0.2 % away.
3. **Interpolation** - All values of `f` are replaced by `sign(f)·|f|ʰ`, as for a flat root. If a step does not reduce them at least 8 times, the true values are restored, and the interpolation goes on with them, unless the bracket lags behind. After 12 fits, the method stops looking.

On the two test problems with steep roots, `±|x − 2/3|^0.2` and `∛((4x − 3)/x)`, this takes 7 and 12 evaluations, against 44 and 35 for Brent's method. In the [benchmarks](#%EF%B8%8F-benchmarks), they are counted with the simple roots. This step is in all language versions. 

The [interactive block scheme](https://proektsoft-eood.github.io/ModAB-Root-Finding/Rational-ModAB-block-scheme/) shows all formulas, except those for steep roots, and [RModAB.cs](C%23/Root/Solvers/RModAB.cs) is the reference code. The C version, [ModAB.c](C/src/ModAB.c), evaluates `f` at the same points.

## 📈 Convergence

At a simple root, the order of convergence is typically **1.870 per function evaluation**. It depends on the derivatives of `f` at the root, and on how the points fall on its two sides:

| Condition | Order |
|:---|---:|
| `K₄ ≠ 0` (typical) | **1.870** |
| `K₄ = 0`, `B₄ < 0` | 2 or 1.932, depending on the bracket |
| `K₄ = 0`, `B₄ > 0` | 1.916 |
| One end of the bracket stays fixed | 1.618 |

Here `K₄ = c₂³ − 2c₂c₃ + c₄` and `B₄ = c₂⁴ − 3c₂²c₃ + c₃² + 2c₂c₄ − c₅`, where `cⱼ = f⁽ʲ⁾(r)/(j!·f′(r))` and `f″(r) ≠ 0`. For example, `exp(x) − 1` has `K₄ = 0` and `B₄ < 0`.

The efficiency index is `E = q^(1/n)` for a method of order `q` with `n` evaluations per iteration. RModAB takes one evaluation per iteration, so its index equals to the order. This is how it compares with other methods at a simple root:

| Method | Evaluations per iteration | Order per iteration | Efficiency index |
|:---|---:|---:|---:|
| Bisection | 1 | 1 (linear) | 1 |
| Newton | 2 (`f` and `f′`) | 2 | 1.414 |
| Ridders | 2 | 2 | 1.414 |
| Illinois | 1 | 1.442 | 1.442 |
| Secant | 1 | 1.618 | 1.618 |
| Anderson-Björck, ModAB | 1 | 1.682 or 1.710 | 1.682 or 1.710 |
| Brent and Chandrupatla (inverse quadratic interpolation) | 1 | up to 1.839 | up to 1.839 |
| **RModAB** | **1** | **1.870**, typically | **1.870**, typically |

The orders of Illinois and Anderson-Björck are averages over their repeating cycles of steps.

At flat (multiple) roots, no method that interpolates `f` itself keeps this order. RModAB interpolates `|f|^(1/m)` instead, whose root is simple, so it converges fast again once `m` is found. Without this [step for flat roots](#flat-roots), it would work mostly by bisection there and gain about one bit per evaluation.

## 🎬 Interactive demos

Four browser demos, nothing to install:

| Demo | | What it shows |
| --- | :---: | --- |
| [**Interactive block scheme**](https://proektsoft-eood.github.io/ModAB-Root-Finding/Rational-ModAB-block-scheme/) | <a href="https://proektsoft-eood.github.io/ModAB-Root-Finding/Rational-ModAB-block-scheme/"><img src="docs/Rational-ModAB-block-scheme/favicon.svg" width="64" height="64" alt=""></a> | The six blocks of RModAB, each unfolding into its decisions and formulas. |
| [**Algorithm, step by step**](https://proektsoft-eood.github.io/ModAB-Root-Finding/ModAB-step-by-step/) | <a href="https://proektsoft-eood.github.io/ModAB-Root-Finding/ModAB-step-by-step/"><img src="docs/ModAB-step-by-step/favicon.svg" width="64" height="64" alt=""></a> | An animated walk through a single RModAB solve: bisection, the switch to interpolation, the rational step and the fallback. |
| [**Side by side with Brent and Chandrupatla**](https://proektsoft-eood.github.io/ModAB-Root-Finding/Side-by-side-benchmark-vs-Brent-and-Chandrupatla/) | <a href="https://proektsoft-eood.github.io/ModAB-Root-Finding/Side-by-side-benchmark-vs-Brent-and-Chandrupatla/"><img src="docs/Side-by-side-benchmark-vs-Brent-and-Chandrupatla/favicon.svg" width="64" height="64" alt=""></a> | The three methods on the same function and initial interval, one iteration per step, over the 101-function test set. Each panel draws the model its own method interpolates with. |
| [**Arbitrary precision with MPFR**](https://proektsoft-eood.github.io/ModAB-Root-Finding/ModAB-multiple-precision/) | <a href="https://proektsoft-eood.github.io/ModAB-Root-Finding/ModAB-multiple-precision/"><img src="docs/ModAB-multiple-precision/favicon.svg" width="64" height="64" alt=""></a> | A root to thousands of digits with RModAB on GNU MPFR in WebAssembly: the function with the bracket and the root, the convergence curve and the measured order of convergence. |

Sources are available in [`docs/`](docs).

## ⏱️ Benchmarks

&emsp;&emsp;[For 101 functions test set](Test%20functions.pdf)

<img width="600" alt="Function evaluations and execution time of each method relative to RModAB (C# benchmark, 101 test functions)" src="Benchmark_factors.png" />

RModAB is compared with other bracketing methods in C#, at a tolerance of 1e-14 + 1e-14·|x|. *ModAB* is the method of [2], without the rational step. Problem f80 is solved on [-1, 0.9]; it has thousands of roots, so its count depends on the last digits of `f`. The totals below are for the 93 problems that have a root:

| Evaluations | Bisection | Ridders | Brent | ModAB | **RModAB** |
|:---|---:|---:|---:|---:|---:|
| 78 problems with a simple root | 3831 | 1567 | 1043 | 1034 | **825** |
| 15 problems with a multiple root | 644 | 1032 | 1660 | 671 | **149** |
| All 93 problems | 4475 | 2599 | 2703 | 1705 | **974** |

- **Against Brent's method**, RModAB needs fewer evaluations on 72 of the 93 problems, the same on 9 and more on 12. It saves 21 % at simple roots and 91 % at multiple roots.
- **Against ModAB**, it saves 43 % of the evaluations: 20 % at simple roots and 78 % at multiple roots. But its steps cost more, so for cheap functions like these, it takes only about 7 % less time overall, and about 10 % more at simple roots. RModAB pays off when `f` takes longer to compute.

### Number of Evaluations

|Func | bs | fp | ill | AB | ITP | Rid | Br | ModAB | **RModAB**
| --: | --: | --: | --: | --: | --: | --: | --: | --: | --: 
| SumAll |  4882 | 10311 |  4086 |  5262 |  3335 |  3056 |  3145 |  1992 |**1257**
|  Valid |  4475 |  9834 |  3485 |  4661 |  2923 |  2599 |  2703 |  1705 |**974**
|    Ave |  48.1 | 105.7 |  37.5 |  50.1 |  31.4 |  27.9 |  29.1 |  18.3 |**10.5**
|   Mean |  46.5 |  63.4 |  22.1 |  22.5 |  24.7 |  21.6 |  17.2 |  14.7 |**9.8**
| StdDev |   7.6 |  85.2 |  49.4 |  69.6 |  19.1 |  22.6 |  39.4 |  14.7 |**4.5**
| Median |  49.0 |  64.0 |  15.0 |  13.0 |  23.0 |  17.0 |  12.0 |  12.0 |**10.0**
|    Max |    53 |   202 |   202 |   202 |    55 |    89 |   142 |    78 |**42**
| BestAt |     1 |     3 |     0 |    16 |     2 |     2 |    15 |     6 |**75**
|WorstAt |    38 |    50 |     5 |    13 |     2 |     3 |     0 |     1 |**0**
|   Succ |    93 |    53 |    88 |    80 |    93 |    93 |    93 |    93 |**93**
|Invalid |     8 |     8 |     8 |     8 |     8 |     8 |     8 |     8 |**8**
|  False |     0 |    12 |     0 |     0 |     0 |     0 |     0 |     0 |**0**
|MaxIter |     0 |    28 |     5 |    13 |     0 |     0 |     0 |     0 |**0**

[Detailed results](Benchmark%20results%20RModAB.md)

There are also benchmarks against the solvers of [SciPy](Python/Readme.md), [Boost](Boost), [Roots-Fortran](Fortran), [Julia](Julia/Results%20summary.md), [mpmath](Python/mpmath) and [Mathematica](Wolfram).

### Wall Clock Times

| Method        | Mean      | Error    | StdDev   |
|-------------- |----------:|---------:|---------:|
| Bisection     | 101.21 us | 1.982 us | 1.757 us |
| FalsePosition | 356.93 us | 1.816 us | 1.610 us |
| Illinois      | 147.27 us | 1.036 us | 0.865 us |
| AndersonBjork | 211.79 us | 0.857 us | 0.760 us |
| ITP           | 233.36 us | 1.215 us | 1.136 us |
| Ridders       | 102.09 us | 0.407 us | 0.361 us |
| Brent         | 116.83 us | 0.948 us | 0.840 us |
| ModAB         |  54.58 us | 0.977 us | 0.816 us |
|**RModAB**     |**50.14 us**|**0.349 us**|**0.291 us**|

BenchmarkDotNet v0.15.8, .NET 10.0.16 x64 RyuJIT x86-64-v4  
Windows 11 (10.0.26300.10251)  
Intel Core i7-1065G7 CPU 1.30GHz 8 logical and 4 physical cores + 16 GB RAM

## 📄 License

MIT License - see the [LICENSE](C/LICENSE) file for details.

## 🧮 Implementations in other software/libraries

Calcpad - 					https://calcpad.eu   							- C#  
Root-Fortran - 				https://github.com/jacobwilliams/roots-fortran	- Fortran  
ROOT.CERN - 				https://github.com/root-project/root			- C++  
SCiML/NonlinearSolve.jl - 	https://github.com/SciML/NonlinearSolve.jl		- Julia  
JuliaMath/Roots.jl -		https://github.com/JuliaMath/Roots.jl			- Julia  
PyModAB - 					https://pypi.org/project/pymodab/				- Python/C

## 📖 References

1. Tomov, L.; Ganchovski, N. Global Convergence and Reliable Stopping in a Safeguarded Modified Anderson–Björck Method. Algorithms 2026, 19, 1067. https://doi.org/10.3390/a19121067

2. Ganchovski, N.; Smith, O.; Rackauckas, C.; Tomov, L.; Traykov, A. Improvements to the Modified Anderson–Björck (modAB) Root-Finding Algorithm. Algorithms 2026, 19, 332. https://doi.org/10.3390/a19050332

3. Ganchovski N. Structural Analysis by Functional Modeling in the Cloud.  PhD Thesis **2025**, UACEG, Sofia

4. Ganchovski, N.; Traykov, A. (2023). "Modified Anderson-Björck's method for solving non-linear equations in structural mechanics." *IOP Conference Series: Materials Science and Engineering*, 1276(1), 012010. [DOI: 10.1088/1757-899X/1276/1/012010](https://doi.org/10.1088/1757-899X/1276/1/012010)

5. Ganchovski, N.; Tomov, L. (2026). ["Notes on the rational modAB"](Notes_On_The_Rational_ModAB.pdf)

## 📚 Citations

1. Galvão, Henrique & Silva, Valdelírio. (2024). Classes de Métodos Numéricos não Convencionais para Determinação de Raízes de Funções. [DOI: 10.13140/RG.2.2.24088.57606](https://doi.org/10.13140/RG.2.2.24088.57606)

2. Błonka, Adrian. (2025). Optimization of Network Tied-Arch Bridges with Metaheuristic and Gradient-based Algorithms. https://www.researchgate.net/publication/405267708

3. Yarndley, Jack & Evans, Adam & Zhou, Xingyu & Wijayatunga, Minduli & Armellin, Roberto. (2026). Exoplanetary Tour Design with Solar Sails: TheAntipodes Results in the GTOC13 Problem. [DOI: 10.48550/arXiv.2607.10150](https://doi.org/10.48550/arXiv.2607.10150)

4. Pacchioni, P., Mercurio, A., Winkel, P., & Minganti, F. (2026). Diagonal, Switching, and Locally Optimal Unraveling for efficient quantum trajectories in metastable open quantum systems. https://arxiv.org/abs/2610.36067

## 🐝Contributing

Contributions are welcome. You can open an issue or submit a pull request.