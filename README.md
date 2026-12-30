# ModAB Root-Finding Algorithm

This is the official repository of the **Rational Modified Anderson-Björck method (RModAB)**: a robust and efficient bracketing algorithm that finds a root of a continuous function `f(x) = 0` in an interval `[x1, x2]`, where `f(x1)` and `f(x2)` have opposite signs. It needs only one value of `f` per iteration, and no derivatives.

Available in [**C**](C), [**C#**](C%23), [**Python**](Python) ([`pip install pymodab`](https://pypi.org/project/pymodab/)), [**Cython**](Cython), [**Julia**](Julia), [**Fortran**](Fortran), [**Rust**](Rust), [**Zig**](Zig), [**Java**](Java), [**TypeScript**](TypeScript), [**MATLAB/Octave**](MATLAB), [**Wolfram Language**](Wolfram), [**Excel/VBA**](VBA) and [**C++ for ROOT.CERN**](ROOT.CERN-CXX), and in arbitrary precision with [**MPFR**](MPFR) and [**mpmath/gmpy2**](Python/mpmath).

[![PyPI Downloads](https://static.pepy.tech/personalized-badge/pymodab?period=total&units=INTERNATIONAL_SYSTEM&left_color=BLACK&right_color=GREEN&left_text=downloads)](https://pepy.tech/projects/pymodab)

## ✨ Main properties

- **Always converges** - The root stays inside a bracket that keeps shrinking, for any continuous function with a sign change.
- **Fast at simple roots** - The order of convergence is typically **1.870 per function evaluation**, against 1.618 for the secant method and at most 1.839 for inverse quadratic interpolation based methods like Brent and Chandrupatla.
- **Efficient at flat (multiple) roots** - Interpolation does not help there. RModAB recognizes this and bisects, while other hybrid methods can lose many evaluations on useless steps.
- **Bounded worst case** - The bracket is halved at least once per 14 evaluations on average, however bad the function is. On the test set, the maximum is 58 evaluations, against 53 for bisection.
- **Fewer evaluations** - 41 % fewer than Brent's method and 62 % fewer than bisection on the [101 test problems](#%EF%B8%8F-benchmarks).
- **Robust in floating point** - Handles overflow, underflow, infinite values, NaN, and tolerances below the spacing of the floating-point numbers.

## 📕 How it works

The method works in two modes. It starts with **bisection**, and switches to **rational/secant interpolation** when the function is close enough to linear within the bracket. If interpolation does not shrink the bracket fast enough, it returns to bisection. **Anderson-Björck** corrections are applied to endpoint residuals to avoid one-sided stagnation.

It keeps the following data:

- `b` - the point evaluated last, and `a` - the opposite end of the bracket;
- `a₀`, `b₀` - the points dropped last from the bracket, beyond `a` and `b`. They cost no new evaluations and show how the function bends;
- `w` - the Anderson-Björck weight of `f(a)`, initially 1. It is used only for interpolation. All tests use the true values of `f`.

Each iteration goes through these steps:

1. **New point** - In bisection mode, `x` is the midpoint. In interpolation mode, it is given by the [rational step](#the-rational-step) below.
2. **Convergence check** - If `|a − b| ≤ ε`, return `x`. The tolerance is `ε = aTol + rTol·|x|` (`xTol·max(|x|, 1)` in some of the languages).
3. **Closing step** - If `x` is within `ε/2` of an end of the bracket, it is moved further inside, to get to the other side of the root. So the bracket closes even when all points come from one side.
4. **Evaluation** - Calculate `f(x)`. If it is 0, return `x`.
5. **Switching test** (in bisection mode) - Compare `f(x)` with the value of the chord at the midpoint, `yₘ = (f(a) + f(b))/2`. Switch to interpolation if
   `|yₘ − f(x)| < k·(|yₘ| + |f(x)|)`, where `k = margin·(1 − |yₘ/(f(b) − f(a))|)²`. The `margin` is initially 1.
6. **Bracket update** - `x` replaces the end where `f` has the same sign, and becomes the new `b`:
   - If it replaces `a`, the old `b` becomes the new `a`, and `w = 1`.
   - If it replaces `b`, the end `a` is retained. In interpolation mode, its weight is then multiplied by `m = 1 − f(x)/f(b)`, or by 0.5 if `m ≤ 0`. This is the Anderson-Björck correction. It pulls the next points towards `a`, so that this end does not get stuck.
7. **Fallback check** (in interpolation mode) - Return to bisection if the bracket lags behind: it is more than 4 times wider than bisection would have made it since the switch. There are two exceptions, for steps that reduce `|f|` fast. The method goes on for up to 7 such steps in a row if `|f(x)|` is more than 42 times smaller than at both ends of the bracket before the step, and for up to 3 steps if it is more than 4 times smaller. Each return halves the `margin`, so the next switch is harder.

### The rational step

The Anderson-Björck method takes the root of the straight line through `(a, w·f(a))` and `(b, f(b))`. RModAB replaces the line with a rational function that also goes through the two dropped points, so that it follows the curvature:

&emsp;&emsp;`g(x) = (x − r) / (p·x² + q·x + s)`

Its root `r` is found directly, without solving an equation. If one side has no dropped point yet, `p = 0` and the model goes through three points. Two safeguards keep the step reliable:

- **Limits** - The step is measured from the end with the smaller ordinate, and is kept within 0.3 to 1.7 of the secant step. So `x` is always inside the bracket.
- **Curvature test** - If the curvature changes sign between the left and the right three points, there is an inflection and the plain secant step is used.

The step costs a few dozen arithmetic operations. For linear and linear-fractional functions, it finds the root almost at once.

The [interactive block scheme](https://proektsoft-eood.github.io/ModAB-Root-Finding/Rational-ModAB-block-scheme/) shows all formulas, and [RModAB.cs](C%23/Root/Solvers/RModAB.cs) is the reference code.

## 📈 Convergence

At a simple root, the order of convergence is typically **1.870 per function evaluation**. It depends on the derivatives of `f` at the root, and on how the points fall on its two sides:

| Condition | Order |
|:---|---:|
| `K₄ ≠ 0` (typical) | **1.870** |
| `K₄ = 0`, `B₄ < 0` | 2 or 1.932, depending on the bracket |
| `K₄ = 0`, `B₄ > 0` | 1.916 |
| One end of the bracket stays fixed | 1.618 |

Here `K₄ = c₂³ − 2c₂c₃ + c₄` and `B₄ = c₂⁴ − 3c₂²c₃ + c₃² + 2c₂c₄ − c₅`, where `cⱼ = f⁽ʲ⁾(r)/(j!·f′(r))` and `f″(r) ≠ 0`. For example, `exp(x) − 1` has `K₄ = 0` and `B₄ < 0`.

The efficiency index is `q^(1/n)` for a method of order `q` with `n` evaluations per iteration. RModAB takes one evaluation per iteration, so its index equals its order. This is how it compares with other methods at a simple root:

| Method | Evaluations per iteration | Order per iteration | Efficiency index |
|:---|---:|---:|---:|
| Bisection | 1 | 1 (linear) | 1 |
| Newton | 2 (`f` and `f′`) | 2 | 1.414 |
| Ridders | 2 | 2 | 1.414 |
| Illinois | 1 | 1.442 | 1.442 |
| Secant | 1 | 1.618 | 1.618 |
| Anderson-Björck, ModAB | 1 | 1.682 or 1.710 | 1.682 or 1.710 |
| Brent, Chandrupatla (inverse quadratic interpolation) | 1 | up to 1.839 | up to 1.839 |
| **RModAB** | **1** | **1.870**, typically | **1.870**, typically |

The orders of Illinois and Anderson-Björck are averages over their repeating cycles of steps.

At flat (multiple) roots, no interpolation method keeps this order. RModAB then works mostly by bisection and gains about one bit per evaluation.

## 🎬 Interactive demos

Four browser demos, nothing to install:

| Demo | | What it shows |
| --- | :---: | --- |
| [**Interactive block scheme**](https://proektsoft-eood.github.io/ModAB-Root-Finding/Rational-ModAB-block-scheme/) | <a href="https://proektsoft-eood.github.io/ModAB-Root-Finding/Rational-ModAB-block-scheme/"><img src="docs/Rational-ModAB-block-scheme/favicon.svg" width="64" height="64" alt=""></a> | The six blocks of RModAB, each unfolding into its decisions and formulas. |
| [**Algorithm, step by step**](https://proektsoft-eood.github.io/ModAB-Root-Finding/ModAB-step-by-step/) | <a href="https://proektsoft-eood.github.io/ModAB-Root-Finding/ModAB-step-by-step/"><img src="docs/ModAB-step-by-step/favicon.svg" width="64" height="64" alt=""></a> | An animated walk through a single RModAB solve: bisection, the switch to interpolation, the rational step and the fallback. |
| [**Side by side with Brent and Chandrupatla**](https://proektsoft-eood.github.io/ModAB-Root-Finding/Side-by-side-benchmark-vs-Brent-and-Chandrupatla/) | <a href="https://proektsoft-eood.github.io/ModAB-Root-Finding/Side-by-side-benchmark-vs-Brent-and-Chandrupatla/"><img src="docs/Side-by-side-benchmark-vs-Brent-and-Chandrupatla/favicon.svg" width="64" height="64" alt=""></a> | The three methods on the same function and initial interval, one iteration per step, over the 101-function test set. Each panel draws the model its own method interpolates with. |
| [**Arbitrary precision with MPFR**](https://proektsoft-eood.github.io/ModAB-Root-Finding/ModAB-multiple-precision/) | <a href="https://proektsoft-eood.github.io/ModAB-Root-Finding/ModAB-multiple-precision/"><img src="docs/ModAB-multiple-precision/favicon.svg" width="64" height="64" alt=""></a> | A root to thousands of digits with RModAB on GNU MPFR in WebAssembly: the function with the bracket and the root, the convergence curve and the measured order of convergence. |

Sources in [`docs/`](docs).

## ⏱️ Benchmarks

&emsp;&emsp;[For 101 functions test set](Test%20functions.pdf)

<img width="600" alt="Function evaluations and execution time of each method relative to RModAB (C# benchmark, 101 test functions)" src="Benchmark_factors.png" />

RModAB is compared with other bracketing methods in C#, at a tolerance of 1e-14 + 1e-14·|x|. *ModAB* is the method of [2], without the rational step. Problem f80 is solved on [-1, 0.9]; it has thousands of roots, so its count depends on the last digits of `f`. The totals below are for the 93 problems that have a root:

| Evaluations | Bisection | Ridders | Brent | ModAB | **RModAB** |
|:---|---:|---:|---:|---:|---:|
| 78 problems with a simple root | 3831 | 1567 | 1043 | 1034 | **908** |
| 15 problems with a multiple root | **597** | 1032 | 1660 | 671 | 651 |
| All 93 problems | 4428 | 2599 | 2703 | 1705 | **1559** |

- **Against Brent's method**, RModAB needs fewer evaluations on 70 of the 93 problems, the same on 9 and more on 14. It saves 13 % at simple roots and 61 % at multiple roots.
- **Against ModAB**, it saves 9 % of the evaluations, but its steps cost more. So it is about 6 % slower for cheap functions like these, and pays off when `f` takes longer to compute.

### Times

| Method        | Mean      | Error    | StdDev   |
|-------------- |----------:|---------:|---------:|
| Bisection     |  97.81 us | 0.742 us | 0.620 us |
| FalsePosition | 374.74 us | 3.234 us | 2.867 us |
| Illinois      | 156.28 us | 1.476 us | 1.309 us |
| AndersonBjork | 222.08 us | 3.436 us | 3.214 us |
| ITP           | 246.91 us | 2.674 us | 2.501 us |
| Ridders       | 107.93 us | 0.754 us | 0.630 us |
| Brent         | 123.09 us | 1.213 us | 1.134 us |
| ModAB         |  58.44 us | 0.356 us | 0.315 us |
|**RModAB**     |**61.76 us**|**0.768 us**|**0.718 us**|

BenchmarkDotNet v0.15.8, .NET 10.0.16 x64 RyuJIT x86-64-v4  
Windows 11 (10.0.26300.10251)  
Intel Core i7-1065G7 CPU 1.30GHz 8 logical and 4 physical cores + 16 GB RAM

### Number of Evaluations

|Func | bs | fp | ill | AB | ITP | Rid | Br | ModAB | **RModAB**
| --: | --: | --: | --: | --: | --: | --: | --: | --: | --: 
| SumAll |  4835 | 10311 |  4086 |  5262 |  3335 |  3056 |  3145 |  1992 |**1842**
|  Valid |  4428 |  9834 |  3485 |  4661 |  2923 |  2599 |  2703 |  1705 |**1559**
|    Ave |  47.6 | 105.7 |  37.5 |  50.1 |  31.4 |  27.9 |  29.1 |  18.3 |**16.8**
|   Mean |  45.2 |  63.4 |  22.1 |  22.5 |  24.7 |  21.6 |  17.2 |  14.7 |**13.2**
| StdDev |   8.9 |  85.2 |  49.4 |  69.6 |  19.1 |  22.6 |  39.4 |  14.7 |**14.3**
| Median |  49.0 |  64.0 |  15.0 |  13.0 |  23.0 |  17.0 |  12.0 |  12.0 |**11.0**
|    Max |    53 |   202 |   202 |   202 |    55 |    89 |   142 |    78 |**58**
| BestAt |    14 |     5 |     0 |    16 |     4 |     2 |    17 |    18 |**70**
|WorstAt |    38 |    50 |     5 |    13 |     2 |     3 |     0 |     1 |**1**
|   Succ |    93 |    53 |    88 |    80 |    93 |    93 |    93 |    93 |**93**
|Invalid |     8 |     8 |     8 |     8 |     8 |     8 |     8 |     8 |**8**
|  False |     0 |    12 |     0 |     0 |     0 |     0 |     0 |     0 |**0**
|MaxIter |     0 |    28 |     5 |    13 |     0 |     0 |     0 |     0 |**0**

[Detailed results](Benchmark%20results%20RModAB.md)

There are also benchmarks against the solvers of [SciPy](Python/Readme.md), [Boost](Boost), [Roots-Fortran](Fortran), [Julia](Julia/Results%20summary.md), [mpmath](Python/mpmath) and [Mathematica](Wolfram).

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
