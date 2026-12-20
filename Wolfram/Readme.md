## Rational ModAB for the Wolfram Language (Mathematica)

The rational Modified Anderson-Björck method (RModAB) ported to the Wolfram Language, and benchmarked against the methods of Mathematica's built-in `FindRoot` on the 101 test problems of [ModAB_test.py](../Python/Native/ModAB_test.py).

RModAB finds all 101 roots with **1845** function evaluations. `FindRoot` with Brent's method, which is also what `FindRoot` picks by itself for a bracket, needs **4130** and fails on 2 problems. On the 99 problems that both solve, Brent needs **2.32×** as many evaluations as RModAB. The non-bracketing methods of `FindRoot` (Secant, Newton, AffineCovariantNewton) fail on 23 to 31 problems.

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

To run the benchmark: `wolframscript -file Benchmark.wl`, or evaluate `Benchmark.wl` in a notebook in this folder. Without a local Mathematica, the free Basic plan of the [Wolfram Cloud](https://www.wolframcloud.com) runs it too: evaluate the three files in a cloud notebook, in this order.

### ⏱ Benchmark results

Methods:
* `RModAB` - the rational Modified Anderson-Björck method, `RModAB.wl`, xtol = 1e-14, ytol = 0
* `Brent` - `FindRoot[f[x], {x, a, b}, Method -> "Brent"]`
* `Automatic` - `FindRoot[f[x], {x, a, b}]`: the method FindRoot picks for two starting values
* `Secant` - `FindRoot[f[x], {x, a, b}, Method -> "Secant"]`
* `Newton` - `FindRoot[f[x], {x, (a + b)/2}, Method -> "Newton"]`
* `ACNewton` - `FindRoot[f[x], {x, (a + b)/2}, Method -> "AffineCovariantNewton"]`

FindRoot runs with `AccuracyGoal -> 14`, `PrecisionGoal -> 14` and `MaxIterations -> 500`. Every solver gets f as a black box (`f[x_?NumericQ]`) that counts its calls, so Newton's finite-difference derivatives are counted too. Every returned x is checked the same way: **ok** if f is 0 at x or changes sign within 4·1e-14·max(1, |x|) of it; **outside** if such a root lies outside the bracket; **failed** otherwise.

#### Function evaluations

| | <mark>**RModAB**</mark> | Brent | Automatic | Secant | Newton | ACNewton |
|---|---:|---:|---:|---:|---:|---:|
| All 101 problems | <mark>**1845**</mark> | 4130 | 4130 | 21928 | 25241 | 10304 |
| The 99 problems RModAB and Brent both solve | <mark>**1749**</mark> | 4066 | 4066 | 20922 | 23579 | 8501 |
| The 56 problems all methods solve | <mark>**554**</mark> | 689 | 689 | 1289 | 1305 | 2694 |
| Relative to RModAB, on those 56 | <mark>**1.00×**</mark> | 1.24× | 1.24× | 2.33× | 2.36× | 4.86× |

#### Results, of 101

| | <mark>**RModAB**</mark> | Brent | Automatic | Secant | Newton | ACNewton |
|---|---:|---:|---:|---:|---:|---:|
| ok | <mark>**101**</mark> | 99 | 99 | 71 | 69 | 77 |
| root outside the bracket | <mark>**0**</mark> | 0 | 0 | 7 | 1 | 1 |
| failed | <mark>**0**</mark> | 2 | 2 | 23 | 31 | 23 |

#### RModAB vs each method, on the problems both solve

Each column compares RModAB with one method, on the problems that both solve. The Brent column is RModAB vs Brent on the 99 problems that both solve.

| | Brent | Automatic | Secant | Newton | ACNewton |
|---|---:|---:|---:|---:|---:|
| Problems that both solve | 99 | 99 | 71 | 69 | 77 |
| Evaluations, RModAB | <mark>**1749**</mark> | <mark>**1749**</mark> | <mark>**1125**</mark> | <mark>**772**</mark> | <mark>**1205**</mark> |
| Evaluations, respective method | 4066 | 4066 | 3226 | 2272 | 4389 |
| Method relative to RModAB | 2.32× | 2.32× | 2.87× | 2.94× | 3.64× |
| Average per problem, RModAB | <mark>**17.67**</mark> | <mark>**17.67**</mark> | <mark>**15.85**</mark> | <mark>**11.19**</mark> | <mark>**15.65**</mark> |
| Average per problem, method | 41.07 | 41.07 | 45.44 | 32.93 | 57.00 |
| RModAB needs fewer | 79 | 79 | 71 | 67 | 65 |
| Same | 9 | 9 | 0 | 0 | 3 |
| Method needs fewer | 11 | 11 | 0 | 2 | 9 |

#### Observations

* **`Automatic` is Brent.** Given two starting values that bracket a root of a real function, `FindRoot` uses Brent's method: the counts and results of the two columns are the same on all 101 problems.
* **RModAB vs Brent, per problem.** Of the 99 problems both solve, RModAB needs fewer evaluations on 79, the same on 9, and more on 11, by 1 to 2 except f36 (55 vs 48): f13, f16–f19, f34–f36, f42, f82 and f85.
* **Where Brent is slow:** multiple roots (f24–f26, f28: 122–140 evaluations vs 46–49; f43–f45, roots at 0: 128–138 vs 50), flat cubics (f72–f74: 142–145 vs 50) and step functions (f79: 108 vs 14; f81: 56 vs 13). On f78 and f101, whose roots are at 0, Brent hits the cap of 500 iterations (501 evaluations), where RModAB needs 9 and 56: the tolerance of FindRoot appears to be relative near 0.
* **Where Brent fails:** f40 (it returns a point that is not within the tolerance of the sign change at the pole x = 2/3) and f100 (f(0) = −∞ at the end of the bracket, which FindRoot does not accept).
* **The non-bracketing methods** are not guaranteed to converge, and they don't here. Secant runs into the iteration cap (about 1000 evaluations) on 17 problems and finds roots outside the bracket on 7. Newton and AffineCovariantNewton cannot start on the step functions and on x<sup>n</sup> − 0.001 (zero derivative at the midpoint 0), and Newton runs out of iterations on every multiple root.

The evaluations of every method on every problem are in [Benchmark results.md](Benchmark%20results.md).

### 🔧 The port

`RModAB.wl` follows `ModAB.py` line by line in machine doubles: the switching bisection, the Anderson-Björck phase with the 4-point rational step (3-point while one side has no dropped endpoint, the A&B secant across an inflection), the 0.7·d clamp, the closing step, the plateau test, the halving margin and the residual-progress fallback (42×, or 4× for at most 3 steps).

Two things are particular to the Wolfram Language:

* **Comparisons.** `Equal`, `Less` and the other comparisons treat machine reals that differ in the last few bits as equal. The solver, and the benchmark inside f, set ``Internal`$EqualTolerance`` to 0, so that every comparison is the IEEE one, as in C# and Python.
* **NaN and infinity.** A missing dropped endpoint is `Indeterminate` (NaN in Python), and every test on it is wrapped in `TrueQ` or `NumberQ`, so that a comparison with NaN is false, as in IEEE arithmetic. An infinite f (f100) is `DirectedInfinity`, which the same safeguards as in C# handle.

**Check against the other languages.** RModAB.wl takes 1845 evaluations on the 101 problems, against 1846 for `ModAB.py` and 1844 for C#. It takes the same number on 92 problems, and one more or one fewer on 9 (f15, f18, f21, f23, f50, f88, f90, f93, f99). All 9 involve `Power`, `Exp`, `Sin` or `Log`, and the difference is in the last bit of f(x), not in the solver. For example, the Wolfram Language computes x<sup>5</sup> by repeated squaring, where Python calls `pow`. With powers computed by repeated squaring, `ModAB.py` gives the Wolfram counts on f15, f50, f93 and f99. Every problem built from exact operations and steps (f38–f40, f76–f79, f82, f101, …) takes the same count as in Python.

**Time** is not compared. `RModAB.wl` is top-level Wolfram Language code, while FindRoot runs compiled code in the kernel, so the timings would measure the language, not the methods.

#### Notes:

Last run on: 20.12.2026  
Wolfram Cloud, Basic plan  
Wolfram Language 15.0.1 (Linux-x86-64), machine precision  
RModAB: `RModAB.wl`, port of `Python/Native/ModAB.py` (commit ac97fff)
