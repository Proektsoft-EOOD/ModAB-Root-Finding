## Rational ModAB for mpmath

The rational Modified Anderson-Björck method (RModAB, `C#/Root/Solvers/RModAB.cs`) ported to [mpmath](https://mpmath.org/), the Python library for arbitrary-precision arithmetic. It is proposed as the new `ModAB` solver of `mpmath.findroot` in [mpmath pull request #1289](https://github.com/mpmath/mpmath/pull/1289), and is also available in [pymodab](../PyModAB) as `find_root_mp`.

The new solver needs fewer function evaluations than the `ModAB` of mpmath today, and than all the other bracketing solvers of mpmath, at 30 to 1000 digits. Like Bisection and Brent, and unlike Illinois, Pegasus, Anderson and Ridder, it finds every root of the 101 test problems to the full tolerance.

### 🛠️ Usage

With any mpmath, through `findroot`:

```python
from mpmath import mp, findroot, cos
from modab_rational import ModAB

mp.dps = 50
x = findroot(lambda x: cos(x) - x, (0, 1), solver=ModAB)
```

Or, faster, with the same root and evaluations:

```python
from mpmath import cos, nstr
from modab_rational import find_root_mp, get_evaluation_count_mp

x = find_root_mp(lambda x: cos(x) - x, 0, 1, dps=50)
print(nstr(x, 50), get_evaluation_count_mp())
```

`find_root_mp` drives the solver as `findroot` does (precision + 20 bits, tol = eps·2^10, stop when the bracket is below tol·max(1, |x|)). With mpmath's `mp` context it does the steps on mpmath's raw numbers (`_mpf_` tuples, with the `libmp` functions): the same operations, in the same order and with the same rounding as the `ModAB` class, but without creating mpf objects or converting Python numbers in the loop. It is not part of the pull request.

### ⏱ Benchmark results

All bracketing solvers of mpmath on the 101 test problems of [ModAB_test.py](ModAB_test.py), at 30, 100, 300 and 1000 digits:
* `bisect` - Bisection method
* `illinois` - Illinois method (Dowell & Jarratt, 1971)
* `pegasus` - Pegasus method (Dowell & Jarratt, 1972)
* `anderson` - Anderson-Björck method (1973)
* `ridder` - Ridder’s method (1979)
* `brent` - Brent’s method (1973)
* `modAB` - Modified Anderson-Björck method (Ganchovski & Traykov, 2023), the `ModAB` of mpmath today (master da32e879)
* `RModAB` - the proposed rational ModAB, timed through `find_root_mp`

Every solver is driven as `findroot` drives it, with the same step cap for all (4·prec + 400) instead of each solver's maxsteps; counts are each solver's own evaluations. Illinois, Pegasus, Anderson and Ridder stop when `|f(x)| < tol`, the others when the bracket is below tol, so every root is checked the same way: a run **fails** unless f changes sign within `4·tol·max(1, |x|)` of the returned root. The failing solvers stop early, with a small residual but a wrong root, mostly on multiple roots and flat functions; that is why the evaluations are compared only on the problems that all solvers solve.

#### Evaluations on the problems all solvers solve (number of problems in brackets)

| Digits | bisect | illinois | pegasus | anderson | ridder | brent | modAB | <mark>**RModAB**</mark> |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 30 (76) | 8682 | 2598 | 2491 | 2669 | 2550 | 2682 | 1679 | <mark>**1573**</mark> |
| 100 (78) | 26857 | 5762 | 5697 | 5798 | 5402 | 6019 | 3526 | <mark>**3392**</mark> |
| 300 (78) | 77985 | 14472 | 14409 | 14520 | 12932 | 18156 | 8446 | <mark>**8224**</mark> |
| 1000 (77) | 253669 | 44607 | 44817 | 45326 | 38898 | 57750 | 28476 | <mark>**27938**</mark> |

#### Evaluations relative to RModAB, on the problems all solvers solve

| Digits | bisect | illinois | pegasus | anderson | ridder | brent | modAB | <mark>**RModAB**</mark> |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 30 | 5.52x | 1.65x | 1.58x | 1.70x | 1.62x | 1.71x | 1.07x | <mark>**1.00x**</mark> |
| 100 | 7.92x | 1.70x | 1.68x | 1.71x | 1.59x | 1.77x | 1.04x | <mark>**1.00x**</mark> |
| 300 | 9.48x | 1.76x | 1.75x | 1.77x | 1.57x | 2.21x | 1.03x | <mark>**1.00x**</mark> |
| 1000 | 9.08x | 1.60x | 1.60x | 1.62x | 1.39x | 2.07x | 1.02x | <mark>**1.00x**</mark> |

#### Failed problems, of 101 (f does not change sign within 4·tol of the returned root)

| Digits | bisect | illinois | pegasus | anderson | ridder | brent | modAB | <mark>**RModAB**</mark> |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 30 | 0 | 17 | 16 | 23 | 17 | 0 | 0 | <mark>**0**</mark> |
| 100 | 0 | 16 | 16 | 23 | 15 | 0 | 0 | <mark>**0**</mark> |
| 300 | 0 | 18 | 16 | 23 | 14 | 0 | 0 | <mark>**0**</mark> |
| 1000 | 0 | 16 | 16 | 23 | 16 | 0 | 0 | <mark>**0**</mark> |

#### Time, s (all 101 problems, including the evaluations of f)

| Digits | bisect | illinois | pegasus | anderson | ridder | brent | modAB | <mark>**RModAB**</mark> |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 30 | 0.33 | 0.17 | 0.20 | 0.38 | 0.12 | 0.37 | 0.15 | <mark>**0.12**</mark> |
| 100 | 1.06 | 0.39 | 0.47 | 1.02 | 0.28 | 1.09 | 0.31 | <mark>**0.27**</mark> |
| 300 | 3.37 | 1.09 | 1.34 | 2.37 | 0.79 | 2.97 | 0.91 | <mark>**0.69**</mark> |
| 1000 | 27.64 | 5.79 | 7.83 | 12.72 | 5.09 | 20.66 | 6.47 | <mark>**5.38**</mark> |

Ridder is as fast at 30 digits and faster at 1000 digits only because it stops early, with a wrong root, on its 14–17 failed problems.

#### Old vs new ModAB

| Digits | Evaluations, old | Evaluations, new | Change | Superlinear (≈80 problems) | Bisection-bound (≈20) | Time old, s | Time new, s | Change |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 30 | 3487 | **3294** | -5.5 % | -12.4 % | -1.8 % | 0.133 | **0.099** | -26 % |
| 100 | 8330 | **8031** | -3.6 % | -11.0 % | -2.0 % | 0.311 | **0.245** | -21 % |
| 300 | 21830 | **21204** | -2.9 % | -10.9 % | -2.2 % | 0.986 | **0.672** | -32 % |
| 1000 | 72055 | **70111** | -2.7 % | -8.9 % | -2.5 % | 5.621 | **4.579** | -19 % |

#### Notes:

Last Run on: 17.12.2026  
Intel(R) Core(TM) i7-1065G7 CPU @ 1.30GHz  
Windows 11  
Python Version: 3.14.7  
mpmath Version: 1.5.0a2.dev39+g7783b37e7, backend: gmpy (gmpy2)  
Precision: the solvers work at the given digits + 20 bits; tol = eps·2^10; step cap 4·prec + 400  
modAB: `ModAB` of mpmath master (da32e879)  
RModAB: `modab_rational.py`, the proposed rational ModAB, timed through `find_root_mp`

Detailed results: [Benchmark-all-solvers.md](Benchmark-all-solvers.md), [Benchmark-old-vs-new.md](Benchmark-old-vs-new.md), and [Benchmark-all-solvers-maxsteps10000.md](Benchmark-all-solvers-maxsteps10000.md) with a fixed maxsteps = 10000 for all solvers, where the picture is the same: the solvers that fail stop on a small residual, not for lack of steps. [../BenchmarkResultsMpmath.md](../BenchmarkResultsMpmath.md) has the 30-digit run per problem in the format of the SciPy benchmark.

### 🔧 The port

The algorithm is that of `RModAB.cs`: switching bisection, the Anderson-Björck phase with the 4-point rational step (3-point while one side has no dropped endpoint, the AB secant across an inflection), the `0.7·d` clamp, the closing step, the plateau test, the halving margin and the residual-progress fallback (42×, 4× for at most 3 steps). In doubles (mpmath's `fp` context) it takes exactly the same number of evaluations as the C# code on all the test functions of [Compare-with-CSharp.md](Compare-with-CSharp.md).

#### Float safeguards that mpmath does not need

An mpf has an unbounded exponent: no overflow, no underflow, no subnormals. The guards that exist only for the range of doubles are dropped:

| C# | mpmath |
|---|---|
| Residuals scaled by 1/y2 (q1, ql, qr) and distances by 1/w, so that products do not underflow or overflow | Removed. The steps use the raw residuals and distances, with a single division: `t = w·C·u·(w+v) / (B·u·(w+u) + A·v·(w+v))`, `A = yr·(yl·(y2−y1)·u + (yl−y1)·y2·w)`, `B = yl·(y1·(y2−yr)·w + yr·(y2−y1)·v)`, `C = y1·(yl·(y2−yr)·(w+u) + yr·(y2−yl)·v)`. |
| `!IsFinite(1/y2)` (zero or subnormal y2) | Removed. An AB-scaled residual cannot reach 0: the AB factor is > 0 and nothing underflows. |
| `IsFinite(dy)`, `k·|ym| + k·|y3|` in the switching test | Removed. With infinite residuals the test gives NaN, and comparisons with NaN are false, so it does not switch. |
| `SafeSecant` with overflow-safe `|y1| + |y2|` | One NaN check, for both residuals infinite. |
| `!IsFinite(t)` | An explicit `den == 0` check plus `isfinite(t)`: mpf raises `ZeroDivisionError` on x/0 instead of giving inf, but it does have inf and NaN (e.g. `log(0) = -inf` at an endpoint). |

mpf still rounds, so the rounding guards stay: the clamp of a step to the bracket, the reuse of the stored residual when a point rounds onto an endpoint, and the closing step. The 42× residual rule is justified in C# by double underflow `(2^(1074/200))`; that does not hold for mpf, but the constant is kept as tuned. In the `fp` context the unscaled steps can overflow or underflow for extreme magnitudes (about `|y|³·w⁴` beyond 1e±308); they then fall back to the AB secant.

#### Other changes against the old mpmath ModAB

- True residuals are kept apart from the AB-scaled ones (the old code reused the scaled `fa`/`fb` as the residual of a point clamped onto an endpoint).
- The closing step uses findroot's tolerance, `tol·max(1, |x|)`.
- `maxsteps = max(200, 2·prec + mag(b − a))`. The fixed 200 was too small at high precision: the old ModAB needs more on 19–22 of the 101 problems from 100 digits up.
- A zero residual ends the iteration; a NaN residual raises `ValueError` (before, a NaN could end as a silently returned "root").
- Magnitudes use the built-in `abs()`, as the other solvers of `optimization.py` do, instead of `ctx.fabs`.

### 📁 Files

| File | What it is |
|---|---|
| [modab_rational.py](modab_rational.py) | The proposed `ModAB` class and its helpers, identical to the pull request, and after them `find_root_mp` and `get_evaluation_count_mp` (the same as in pymodab). |
| [modab_old.py](modab_old.py) | `ModAB` as in mpmath master (da32e879), for comparison. |
| [mpmath_modab.patch](mpmath_modab.patch) | The pull request as a patch against mpmath master (da32e879): `mpmath/calculus/optimization.py` and the tests in `mpmath/tests/test_rootfinding.py`, which use only `findroot` and cover every changed line, as mpmath's CI requires. Apply with `git apply`. |
| [ref_rmodab.py](ref_rmodab.py) | Line-by-line float port of `RModAB.cs`, used as the reference. |
| [compare_with_csharp.py](compare_with_csharp.py) | The port against the C# reference: step formulas, exactness on the models, whole runs in doubles. |
| [bench_common.py](bench_common.py) | Shared driver and grading for the benchmarks. |
| [bench_old_vs_new.py](bench_old_vs_new.py) | Old vs new ModAB. |
| [bench_all_solvers.py](bench_all_solvers.py) | All bracketing solvers of mpmath; `--maxsteps N` for a fixed maxsteps. |
| [ModAB_test.py](ModAB_test.py) | The 101 test problems. |

To reproduce, run from this folder with mpmath installed (`pip install mpmath`, optionally `gmpy2`, which makes mpmath faster; the reports name the version and backend they were made with). The 1000-digit runs take a few minutes, mostly in Bisection and Brent:

```sh
python compare_with_csharp.py > Compare-with-CSharp.md
python bench_old_vs_new.py 30 100 300 1000 > Benchmark-old-vs-new.md
python bench_all_solvers.py 30 100 300 1000 > Benchmark-all-solvers.md
python bench_all_solvers.py --maxsteps 10000 30 100 300 1000 > Benchmark-all-solvers-maxsteps10000.md
```

### 📕 References

Ganchovski N.; Traykov A. Modified Anderson-Björck's method for solving non-linear equations in structural mechanics. IOP Conference Series: Materials Science and Engineering 2023, 1276 (1) 012010, IOP Publishing.
https://iopscience.iop.org/article/10.1088/1757-899X/1276/1/012010/pdf

Ganchovski, N.; Smith, O.; Rackauckas, C.; Tomov, L.; Traykov, A. Improvements to the Modified Anderson–Björck (modAB) Root-Finding Algorithm. Algorithms 2026, 19, 332.
https://doi.org/10.3390/a19050332

Tomov, L.; Ganchovski, N. Global Convergence and Reliable Stopping in a Safeguarded Modified Anderson–Björck Method. Algorithms 2026, 19, 1067.
https://doi.org/10.3390/a19121067
