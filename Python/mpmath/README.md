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

With `ctx=gmpy2` it runs the `ModAB` class on the MPFR numbers of [gmpy2](https://gmpy2.readthedocs.io/) instead, with the same evaluations; `f` must then use the functions of gmpy2:

```python
import gmpy2

x = find_root_mp(lambda x: gmpy2.cos(x) - x, 0, 1, dps=50, ctx=gmpy2)
print(f"{x:.50g}")
```

### ⏱ Benchmark results

All bracketing solvers of mpmath on the 101 test problems of [ModAB_test.py](ModAB_test.py), at 30, 100, 300 and 1000 digits:
* `bisect` - Bisection method
* `illinois` - Illinois method (Dowell & Jarratt, 1971)
* `pegasus` - Pegasus method (Dowell & Jarratt, 1972)
* `anderson` - Anderson-Björck method (1973)
* `ridder` - Ridder’s method (1979)
* `brent` - Brent’s method (1973)
* `RModAB` - the proposed rational ModAB, timed through `find_root_mp`
* `RModAB, gmpy2` - RModAB on the numbers of gmpy2 instead of mpmath (`find_root_mp` with `ctx=gmpy2`), only in the time tables

Every solver is driven as `findroot` drives it, with the same step cap for all (4·prec + 400) instead of each solver's maxsteps; counts are each solver's own evaluations. Illinois, Pegasus, Anderson and Ridder stop when `|f(x)| < tol`, the others when the bracket is below tol, so every root is checked the same way: a run **fails** unless f changes sign within `4·tol·max(1, |x|)` of the returned root. The failing solvers stop early, with a small residual but a wrong root, mostly on multiple roots and flat functions; that is why the evaluations and times are compared only on the problems that all solvers solve.

#### Evaluations on the problems all solvers solve (number of problems in brackets)

| Digits | bisect | illinois | pegasus | anderson | ridder | brent | <mark>**RModAB**</mark> |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 30 (76) | 8682 | 2598 | 2491 | 2669 | 2550 | 2682 | <mark>**1573**</mark> |
| 100 (78) | 26857 | 5762 | 5697 | 5798 | 5402 | 6019 | <mark>**3392**</mark> |
| 300 (78) | 77985 | 14472 | 14409 | 14520 | 12932 | 18156 | <mark>**8224**</mark> |
| 1000 (77) | 253669 | 44607 | 44817 | 45326 | 38898 | 57750 | <mark>**27938**</mark> |

#### Evaluations relative to RModAB, on the problems all solvers solve

| Digits | bisect | illinois | pegasus | anderson | ridder | brent | <mark>**RModAB**</mark> |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 30 | 5.52x | 1.65x | 1.58x | 1.70x | 1.62x | 1.71x | <mark>**1.00x**</mark> |
| 100 | 7.92x | 1.70x | 1.68x | 1.71x | 1.59x | 1.77x | <mark>**1.00x**</mark> |
| 300 | 9.48x | 1.76x | 1.75x | 1.77x | 1.57x | 2.21x | <mark>**1.00x**</mark> |
| 1000 | 9.08x | 1.60x | 1.60x | 1.62x | 1.39x | 2.07x | <mark>**1.00x**</mark> |

#### Failed problems, of 101 (f does not change sign within 4·tol of the returned root)

| Digits | bisect | illinois | pegasus | anderson | ridder | brent | <mark>**RModAB**</mark> |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 30 | 0 | 17 | 16 | 23 | 17 | 0 | <mark>**0**</mark> |
| 100 | 0 | 16 | 16 | 23 | 15 | 0 | <mark>**0**</mark> |
| 300 | 0 | 18 | 16 | 23 | 14 | 0 | <mark>**0**</mark> |
| 1000 | 0 | 16 | 16 | 23 | 16 | 0 | <mark>**0**</mark> |

#### Time, s, on the problems all solvers solve (number of problems in brackets)

| Digits | bisect | illinois | pegasus | anderson | ridder | brent | <mark>**RModAB**</mark> | RModAB, gmpy2 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 30 (76) | 0.247 | 0.091 | 0.088 | 0.099 | 0.087 | 0.146 | <mark>**0.068**</mark> | 0.014 |
| 100 (78) | 0.858 | 0.219 | 0.217 | 0.247 | 0.192 | 0.357 | <mark>**0.141**</mark> | 0.032 |
| 300 (78) | 2.997 | 0.606 | 0.580 | 0.641 | 0.522 | 1.188 | <mark>**0.346**</mark> | 0.107 |
| 1000 (77) | 23.802 | 2.827 | 2.904 | 3.185 | 2.840 | 6.851 | <mark>**1.943**</mark> | 1.043 |

#### Time relative to RModAB, on the problems all solvers solve

| Digits | bisect | illinois | pegasus | anderson | ridder | brent | <mark>**RModAB**</mark> | RModAB, gmpy2 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 30 | 3.63x | 1.34x | 1.29x | 1.46x | 1.28x | 2.15x | <mark>**1.00x**</mark> | 0.21x |
| 100 | 6.09x | 1.55x | 1.54x | 1.75x | 1.36x | 2.53x | <mark>**1.00x**</mark> | 0.23x |
| 300 | 8.66x | 1.75x | 1.68x | 1.85x | 1.51x | 3.43x | <mark>**1.00x**</mark> | 0.31x |
| 1000 | 12.25x | 1.45x | 1.49x | 1.64x | 1.46x | 3.53x | <mark>**1.00x**</mark> | 0.54x |

#### Time, s, all 101 problems

| Digits | bisect | illinois | pegasus | anderson | ridder | brent | <mark>**RModAB**</mark> | RModAB, gmpy2 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 30 | 0.313 | 0.165 | 0.186 | 0.393 | 0.125 | 0.344 | <mark>**0.114**</mark> | 0.023 |
| 100 | 1.039 | 0.407 | 0.486 | 0.940 | 0.296 | 0.964 | <mark>**0.269**</mark> | 0.061 |
| 300 | 3.559 | 1.168 | 1.410 | 2.515 | 0.851 | 3.119 | <mark>**0.738**</mark> | 0.232 |
| 1000 | 27.229 | 5.935 | 7.999 | 12.643 | 4.865 | 17.905 | <mark>**4.669**</mark> | 2.449 |

All solvers run on the numbers of mpmath. *RModAB, gmpy2* is RModAB on the numbers of gmpy2 (`ctx=gmpy2`), with the same evaluations, so what it gains over RModAB comes from the library. All times include the evaluations of f. The last table includes the failed runs, which return an unconverged root and usually stop early, so it favours Illinois, Pegasus, Anderson and Ridder: use the two tables above it to compare the solvers.

RModAB is timed through `find_root_mp`, which does the same steps in less time than the `ModAB` class. As a solver of `findroot`, driven like the others, the class takes 0.101 s at 30 digits, 0.211 s at 100 digits, 0.490 s at 300 digits and 2.404 s at 1000 digits on the problems all solvers solve.

#### gmpy2 instead of mpmath (`ctx=gmpy2`)

`find_root_mp` on all 101 problems, best of 3 runs. *Same* counts the problems with the same evaluations and the same root to the last bit:

| Digits | Evals mpmath | Evals gmpy2 | Same | mpmath, s | gmpy2, s | Ratio |
|---:|---:|---:|---:|---:|---:|---:|
| 15 | 2218 | 2218 | 101 of 101 | 0.0735 | 0.0148 | 5.0 |
| 30 | 3294 | 3294 | 101 of 101 | 0.1059 | 0.0208 | 5.1 |
| 100 | 8031 | 8031 | 101 of 101 | 0.2519 | 0.0603 | 4.2 |
| 300 | 21204 | 21204 | 101 of 101 | 0.6903 | 0.2270 | 3.0 |
| 1000 | 70111 | 70111 | 101 of 101 | 4.4739 | 2.4883 | 1.8 |

#### Old vs new ModAB

| Digits | Evaluations, old | Evaluations, new | Change | Superlinear (≈80 problems) | Bisection-bound (≈20) | Time old, s | Time new, s | Change | Time new, gmpy2, s |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 30 | 3487 | **3294** | -5.5 % | -12.4 % | -1.8 % | 0.132 | **0.104** | -21 % | 0.022 |
| 100 | 8330 | **8031** | -3.6 % | -11.0 % | -2.0 % | 0.327 | **0.253** | -23 % | 0.061 |
| 300 | 21830 | **21204** | -2.9 % | -10.9 % | -2.2 % | 0.947 | **0.702** | -26 % | 0.232 |
| 1000 | 72055 | **70111** | -2.7 % | -8.9 % | -2.5 % | 5.475 | **4.533** | -17 % | 2.471 |

#### Notes:

Last Run on: 22.12.2026  
Intel(R) Core(TM) i7-1065G7 CPU @ 1.30GHz  
Windows 11  
Python Version: 3.14.11  
mpmath Version: 1.5.0a2.dev39+g7783b37e7, backend: gmpy (gmpy2)  
Precision: the solvers work at the given digits + 20 bits; tol = eps·2^10; step cap 4·prec + 400  
RModAB: `modab_rational.py`, the proposed rational ModAB, timed through `find_root_mp`  
RModAB, gmpy2: the same with `ctx=gmpy2`, on gmpy2 2.3.2 (MPFR 4.2.2), with f written with the functions of gmpy2  
Old ModAB: `ModAB` of mpmath master (da32e879)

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
| [modab_rational.py](modab_rational.py) | The proposed `ModAB` class and its helpers, identical to the pull request, and after them `find_root_mp` and `get_evaluation_count_mp` with its gmpy2 backend (the same as in pymodab). |
| [modab_old.py](modab_old.py) | `ModAB` as in mpmath master (da32e879), for comparison. |
| [mpmath_modab.patch](mpmath_modab.patch) | The pull request as a patch against mpmath master (da32e879): `mpmath/calculus/optimization.py` and the tests in `mpmath/tests/test_rootfinding.py`, which use only `findroot` and cover every changed line, as mpmath's CI requires. Apply with `git apply`. |
| [ref_rmodab.py](ref_rmodab.py) | Line-by-line float port of `RModAB.cs`, used as the reference. |
| [compare_with_csharp.py](compare_with_csharp.py) | The port against the C# reference: step formulas, exactness on the models, whole runs in doubles. |
| [bench_common.py](bench_common.py) | Shared driver and grading for the benchmarks. |
| [bench_old_vs_new.py](bench_old_vs_new.py) | Old vs new ModAB. |
| [bench_all_solvers.py](bench_all_solvers.py) | All bracketing solvers of mpmath and RModAB; `--maxsteps N` for a fixed maxsteps. |
| [compare_gmpy2.py](compare_gmpy2.py) | `find_root_mp` on gmpy2 against mpmath: roots, evaluations and times, in [Compare-with-gmpy2.md](Compare-with-gmpy2.md). |
| [ModAB_test.py](ModAB_test.py) | The 101 test problems. |

To reproduce, run from this folder with mpmath installed (`pip install mpmath`, optionally `gmpy2`, which makes mpmath faster and adds the gmpy2 times; the reports name the version and backend they were made with). The 1000-digit runs take a few minutes, mostly in Bisection and Brent:

```sh
python compare_with_csharp.py > Compare-with-CSharp.md
python compare_gmpy2.py 15 30 100 300 1000 > Compare-with-gmpy2.md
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
