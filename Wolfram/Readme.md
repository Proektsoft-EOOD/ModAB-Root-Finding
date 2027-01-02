## Rational ModAB for the Wolfram Language (Mathematica)

The rational Modified Anderson-Björck method (RModAB) ported to the Wolfram Language, and benchmarked against the methods of Mathematica's built-in `FindRoot` on the 101 test problems of [ModAB_test.py](../Python/Native/ModAB_test.py).

RModAB finds all 101 roots with **1261** function evaluations. `FindRoot` with Brent's method, which is also what `FindRoot` picks by itself for a bracket, needs **4131** and fails on 2 problems. On the 99 problems that both solve, Brent needs **3.40×** as many evaluations as RModAB. The non-bracketing methods of `FindRoot` (Secant, Newton, AffineCovariantNewton) fail on 23 to 31 problems.

### 📕 The method

RModAB starts with bisection and switches to interpolation when the function is close enough to linear within the bracket. The new point is then the root of a rational model through the two ends of the bracket and the points dropped last on each side. If the bracket does not shrink fast enough, the method returns to bisection. At a [flat (multiple) root](../README.md#flat-roots), it finds the multiplicity m from its bisection steps and solves for sign(f)·|f|<sup>1/m</sup>, whose root is simple. At a [steep root](../README.md#steep-roots), where m < 1, it finds m from two slow interpolation steps. The order of convergence at a simple root is typically 1.870 per evaluation. See [How it works](../README.md#-how-it-works) in the main README.

### 📁 Files

* [RModAB.wl](RModAB.wl) - the solver, a port of [Python/Native/ModAB.py](../Python/Native/ModAB.py) (reference: `C#/Root/Solvers/RModAB.cs`)
* [TestFunctions.wl](TestFunctions.wl) - the 101 test problems, `$ModABProblems = {{name, f, a, b}, ...}`
* [Benchmark.wl](Benchmark.wl) - runs RModAB and the FindRoot methods, checks every result and writes [Benchmark results.md](Benchmark%20results.md)

### 🛠️ Usage

```wolfram
Get["RModAB.wl"]

RModAB[Cos[#] - # &, 0, 1]
(* 0.739085 *)

RModAB[Exp[#] &, 0, 1, "Target" -> 2, "XTolerance" -> 1*^-10]
(* 0.693147 *)
```

`RModAB[f, x1, x2, opts]` finds a root of f in the bracket [x1, x2], where f is continuous and changes sign. It returns `Indeterminate` if there is no sign change, if f gives NaN, or if it does not converge within the iterations. Options:

| Option | Default | Meaning |
|---|---|---|
| `"Target"` | `0.` | y: solves f(x) = y |
| `"XTolerance"` | `1.*^-14` | stop when the bracket is below xtol·max(\|x\|, 1) |
| `"YTolerance"` | `0.` | stop when \|f(x) − y\| ≤ ytol·max(\|y\|, 1) |
| `"MaxIterations"` | `200` | |

To run the benchmark: `wolframscript -file Benchmark.wl` (it is included in the free [Wolfram Engine](https://www.wolfram.com/engine/)), or evaluate `Benchmark.wl` in a notebook in this folder. Without a local Mathematica, the free Basic plan of the [Wolfram Cloud](https://www.wolframcloud.com) runs it too. The plan does not allow file uploads, so paste the code of the three files into a cloud notebook, in this order, without the two `Get` lines of `Benchmark.wl`.

### ⏱ Benchmark results

Methods:
* `RModAB` - the rational Modified Anderson-Björck method, `RModAB.wl`, xtol = 1e-14, ytol = 0
* `Brent` - `FindRoot[f[x], {x, a, b}, Method -> "Brent"]`
* `Automatic` - `FindRoot[f[x], {x, a, b}]`: the method FindRoot picks for two starting values (default is Brent)
* `Secant` - `FindRoot[f[x], {x, a, b}, Method -> "Secant"]`
* `Newton` - `FindRoot[f[x], {x, (a + b)/2}, Method -> "Newton"]`
* `ACNewton` - `FindRoot[f[x], {x, (a + b)/2}, Method -> "AffineCovariantNewton"]`

FindRoot runs with `AccuracyGoal -> 14`, `PrecisionGoal -> 14` and `MaxIterations -> 500`. Every solver gets f as a black box (`f[x_?NumericQ]`) that counts its calls, so Newton's finite-difference derivatives are counted too. Every returned x is checked the same way: **ok** if f is 0 at x or changes sign within 4·1e-14·max(1, |x|) of it; **outside** if such a root lies outside the bracket; **failed** otherwise.

#### Function evaluations

| | <mark>**RModAB**</mark> | Brent* |  Secant | Newton | ACNewton |
|---|---:|---:|---:|---:|---:|
| All 101 problems | <mark>**1261**</mark> | 4131 | 21877 | 25253 | 10314 |
| The 99 problems RModAB and Brent both solve | <mark>**1196**</mark> | 4070 | 20874 | 23591 | 8511 |
| The 56 problems all methods solve | <mark>**529**</mark> | 692 | 1241 | 1314 | 2704 |
| Relative to RModAB, on those 56 | <mark>**1.00×**</mark> | 1.31× | 2.35× | 2.48× | 5.11× |

*Automatic

#### Results, of 101

| | <mark>**RModAB**</mark> | Brent | Secant | Newton | ACNewton |
|---|---:|---:|---:|---:|---:|
| ok | <mark>**101**</mark> | 99 | 71 | 69 | 77 |
| root outside the bracket | <mark>**0**</mark> | 0 | 7 | 1 | 1 |
| failed | <mark>**0**</mark> | 2 | 23 | 31 | 23 |

#### RModAB vs each method, on the problems both solve

Each column compares RModAB with one method, on the problems that both solve. The Brent column is RModAB vs Brent on the 99 problems that both solve.

| | Brent | Secant | Newton | ACNewton |
|---|---:|---:|---:|---:|
| Problems that both solve | 99 | 71 | 69 | 77 |
| Evaluations, RModAB | <mark>**1196**</mark> | <mark>**703**</mark> | <mark>**668**</mark> | <mark>**763**</mark> |
| Evaluations, FindRoot method | 4070 | 3178 | 2281 | 4399 |
| FindRoot method relative to RModAB | 3.40× | 4.52× | 3.41× | 5.77× |
| Average per problem, RModAB | <mark>**12.08**</mark> | <mark>**9.90**</mark> | <mark>**9.68**</mark> | <mark>**9.91**</mark> |
| Average per problem, FindRoot method | 41.11 | 44.76 | 33.06 | 57.13 |
| RModAB needs fewer | 79 | 71 | 68 | 65 |
| Same | 10 | 0 | 0 | 4 |
| Method needs fewer | 10 | 0 | 1 | 8 |

#### Observations

* **`Automatic` is Brent.** Given two starting values that bracket a root of a real function, `FindRoot` uses Brent's method: the counts and results of the two columns are the same on all 101 problems.
* **RModAB vs Brent, per problem.** Of the 99 problems both solve, RModAB needs fewer evaluations on 79, the same on 10, and more on 10, by 1 to 2: f13, f16–f19, f35, f42, f65, f82 and f85.
* **Where Brent is slow:** multiple roots (f24–f26, f28: 122–140 evaluations vs 7–11; f43–f45, roots at 0: 128–138 vs 6–7), flat cubics (f72–f74: 142–145 vs 7–10) and step functions (f79: 108 vs 14; f81: 56 vs 10). On the steep root of f36, it needs 48 vs 7. On f78 and f101, whose roots are at 0, Brent hits the cap of 500 iterations (501 evaluations), where RModAB needs 9 and 42: the tolerance of FindRoot appears to be relative near 0.
* **Where Brent fails:** f40 (it returns a point that is not within the tolerance of the sign change at the pole x = 2/3) and f100 (f(0) = −∞ at the end of the bracket, which FindRoot does not accept).
* **The non-bracketing methods** are not guaranteed to converge, and they don't here. Secant runs into the iteration cap (about 1000 evaluations) on 17 problems and finds roots outside the bracket on 7. Newton and AffineCovariantNewton cannot start on the step functions and on x<sup>n</sup> − 0.001 (zero derivative at the midpoint 0), and Newton runs out of iterations on every multiple root.

The evaluations of every method on every problem are in [Benchmark results.md](Benchmark%20results.md).

### 🔧 The port

`RModAB.wl` follows `ModAB.py` line by line in machine doubles: the switching bisection, the 4-point rational step with the Anderson-Björck weight of the retained end (3-point while one side has no dropped point, the secant across an inflection), its limits of 0.3 and 1.7 secant steps, the closing step, the halving margin and the residual-progress fallback (42× for at most 7 steps, or 4× for at most 3), and the steps for flat and steep roots.

Three things are particular to the Wolfram Language:

* **Comparisons.** `Equal`, `Less` and the other comparisons treat machine reals that differ in the last few bits as equal. The solver, and the benchmark inside f, set ``Internal`$EqualTolerance`` to 0, so that every comparison is the IEEE one, as in C# and Python.
* **NaN and infinity.** The dropped points start at `±Infinity`, for which the ratios of distances are 0, as in Python. NaN is `Indeterminate`, and every test on a value that can be NaN is wrapped in `TrueQ` or `NumberQ`, so that a comparison with NaN is false, as in IEEE arithmetic. An infinite f (f100) is `DirectedInfinity`, which the same safeguards as in C# handle.
* **Division.** `a/b` is computed as a·(1/b), which is rounded twice, so a ratio of two equal numbers can differ from 1. Where this matters, in the Anderson-Björck weight, the solver uses `Divide`, which rounds once.

**Check against the other languages.** In the Wolfram Language, `RModAB.wl` finds all 101 roots with 1261 evaluations, against 1259 for `ModAB.py`. It takes the same number on 95 problems, and one more or one fewer on 6 (f15, f18, f50, f90, f93, f99). The difference is in the last bit of f(x). The Wolfram Language computes x<sup>5</sup> by repeated squaring, where Python calls `pow`, and it sorts the terms of a sum. With powers computed by repeated squaring, `ModAB.py` gives the Wolfram counts on f15, f18, f50, f93 and f99, and with the terms added in the Wolfram order, on f90. On 6000 random problems with simple, flat, steep and discontinuous roots, it takes the same number as `ModAB.py` on all but 14, and 115519 evaluations against 115535 in total. The differences come from rounding.

**Time** is not compared. `RModAB.wl` is top-level Wolfram Language code, while FindRoot runs compiled code in the kernel, so the timings would measure the language, not the methods.

#### Notes:

Last run on: 01.01.2027  
Wolfram Engine, free license  
Wolfram Language 15.0.0 (Windows-x86-64), machine precision  
RModAB: `RModAB.wl` from this repository, port of `Python/Native/ModAB.py`
