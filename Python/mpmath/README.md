## Rational ModAB for mpmath

This is a port of the rational Modified Anderson-Björck method (RModAB, `C#/Root/Solvers/RModAB.cs`) for [mpmath](https://mpmath.org/) and [gmpy2](https://gmpy2.readthedocs.io/). It is also available in [pymodab](../PyModAB) as `find_root_mp`. Mpmath itself does not include a ModAB solver.

The method starts with bisection and switches to a rational interpolation through four points when the function is close enough to linear. Its order of convergence is typically 1.870 per evaluation, so the number of evaluations at a simple root grows with the logarithm of the number of digits. At a [flat (multiple) root](../../README.md#flat-roots), it finds the multiplicity m from its bisection steps, and solves for `sign(f)·|f|^(1/m)`, which has a simple root. It does the same at a [steep root](../../README.md#steep-roots), where `m < 1`, which it finds from its slow interpolation steps. See [How it works](../../README.md#-how-it-works) in the main README.

It needs fewer function evaluations than all the bracketing solvers of mpmath, at 30 to 1000 digits. Like Bisection and Brent, and unlike Illinois, Pegasus, Anderson and Ridder, it finds every root of the 101 test problems to the full tolerance.

### 🛠️ Usage

The solver is in [code/modab_rational.py](code/modab_rational.py), a single file. With any mpmath, through `findroot`:

```python
from mpmath import mp, findroot, cos
from modab_rational import ModAB

mp.dps = 50
x = findroot(lambda x: cos(x) - x, (0, 1), solver=ModAB)
```

Or, with the same root and evaluations, through `find_root_mp`:

```python
from mpmath import cos, nstr
from modab_rational import find_root_mp, get_evaluation_count_mp

x = find_root_mp(lambda x: cos(x) - x, 0, 1, dps=50)
print(nstr(x, 50), get_evaluation_count_mp())
```

`find_root_mp` drives the solver as `findroot` does: precision + 20 bits, tol = eps·2^10, stop when the bracket is not wider than tol·max(1, |x|).

With `ctx=gmpy2` it works on the MPFR numbers of gmpy2 instead, with the same evaluations; `f` must then use the functions of gmpy2:

```python
import gmpy2

x = find_root_mp(lambda x: gmpy2.cos(x) - x, 0, 1, dps=50, ctx=gmpy2)
print(f"{x:.50g}")
```

#### Incremental precision of f

From 51 digits up, `f` is evaluated at a lower precision while the bracket is still wide, since only a part of the bits of x and f(x) matter then. The solver sets the precision of the context (`mp.prec`, or that of the current gmpy2 context) before each call to `f`, from 128 bits, raises it as the residuals become smaller, and restores it after the call. The functions of both libraries follow the context, so `f` needs no change:

```python
precisions = []

def f(x):
    precisions.append(mp.prec)
    return cos(x) - x

find_root_mp(f, 0, 1, dps=300)
print(precisions)  # [128, 128, 128, 128, 192, 256, 320, 512, 832, 1020, 1020, 1020]
```

The result is checked: at the end the signs of `f` at both ends of the bracket are confirmed at the working precision, and if one was wrong, the search is repeated with all evaluations at the working precision. An exception that `f` raises only at the lower precision (such as `1/(cos(x) - 1)` near 0) leads to an evaluation at the working precision.

How much it gives depends on how much of the time is spent in the arithmetic of `f`, and not in the Python interpreter. The change of the time to find a root, with the same number of evaluations, or one more or less:

| f | Library | 60 digits | 100 digits | 300 digits | 1000 digits |
|---|---|---:|---:|---:|---:|
| `cos(x) - x` | mpmath | +4 % | +6 % | 0 % | -33 % |
| `gamma(x) - 3` | mpmath | +7 % | +7 % | -24 % | -51 % |
| `hyp2f1(1/3, 2, 3, x) - 1.2` | mpmath | -10 % | -23 % | -54 % | -68 % |
| `zeta(x) - 2` | mpmath | -24 % | -50 % | -61 % | -65 % |
| `cos(x) - x` | gmpy2 | +15 % | +15 % | -7 % | -38 % |
| `gamma(x) - 3` | gmpy2 | +2 % | -13 % | -41 % | -59 % |
| `erf(x) - 0.5` | gmpy2 | +5 % | -12 % | -43 % | -65 % |
| `zeta(x) - 2` | gmpy2 | -32 % | -55 % | -67 % | -67 % |

It saves most for functions that take long, and costs up to about 0.05 ms per root for simple ones. On all 101 test problems, with simple functions, it takes up to 23 % more time at 60–300 digits, and about the same at 1000. `find_root_mp(..., vary_prec=False)` turns it off, or `vary_prec = False` in a subclass of `ModAB`. Use this also if `f` has a fixed precision of its own, or keeps values between the calls. All results: [Compare-precision.md](results/Compare-precision.md).

### ⏱ Benchmark results

All bracketing solvers of mpmath on the 101 test problems of [ModAB_test.py](tests/ModAB_test.py), at 30, 100, 300 and 1000 digits:
* `bisect` - Bisection method
* `illinois` - Illinois method (Dowell & Jarratt, 1971)
* `pegasus` - Pegasus method (Dowell & Jarratt, 1972)
* `anderson` - Anderson-Björck method (1973)
* `ridder` - Ridder’s method (1979)
* `brent` - Brent’s method (1973)
* `RModAB` - the rational ModAB, timed through `find_root_mp`
* `RModAB, gmpy2` - RModAB on the numbers of gmpy2 instead of mpmath (`find_root_mp` with `ctx=gmpy2`), only in the time tables

Every solver is driven as `findroot` drives it, with the same step cap for all (4·prec + 400) instead of each solver's maxsteps; counts are each solver's own evaluations. Illinois, Pegasus, Anderson and Ridder stop when `|f(x)| < tol`, the others when the bracket is below tol, so every root is checked the same way: a run **fails** unless f changes sign within `4·tol·max(1, |x|)` of the returned root. The failing solvers stop early, with a small residual but a wrong root, mostly on multiple roots and flat functions; that is why the evaluations and times are compared only on the problems that all solvers solve.

#### Evaluations on the problems all solvers solve (number of problems in brackets)

| Digits | bisect | illinois | pegasus | anderson | ridder | brent | **RModAB** |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 30 (76) | 8681 | 2591 | 2492 | 2662 | 2392 | 2686 | **1454** |
| 100 (78) | 26856 | 5754 | 5698 | 5794 | 6020 | 6188 | **3054** |
| 300 (78) | 77984 | 14466 | 14409 | 14516 | 12938 | 17651 | **7206** |
| 1000 (77) | 253668 | 44600 | 44817 | 45321 | 38904 | 59620 | **23685** |

#### Evaluations relative to RModAB, on the problems all solvers solve

| Digits | bisect | illinois | pegasus | anderson | ridder | brent | **RModAB** |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 30 | 5.97x | 1.78x | 1.71x | 1.83x | 1.65x | 1.85x | **1.00x** |
| 100 | 8.79x | 1.88x | 1.87x | 1.90x | 1.97x | 2.03x | **1.00x** |
| 300 | 10.82x | 2.01x | 2.00x | 2.01x | 1.80x | 2.45x | **1.00x** |
| 1000 | 10.71x | 1.88x | 1.89x | 1.91x | 1.64x | 2.52x | **1.00x** |

#### Failed problems, of 101 (f does not change sign within 4·tol of the returned root)

| Digits | bisect | illinois | pegasus | anderson | ridder | brent | **RModAB** |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 30 | 0 | 17 | 16 | 23 | 17 | 0 | **0** |
| 100 | 0 | 16 | 16 | 23 | 15 | 0 | **0** |
| 300 | 0 | 18 | 16 | 23 | 14 | 0 | **0** |
| 1000 | 0 | 16 | 16 | 23 | 16 | 0 | **0** |

#### Time, s, on the problems all solvers solve (number of problems in brackets)

| Digits | bisect | illinois | pegasus | anderson | ridder | brent | **RModAB** | RModAB, gmpy2 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 30 (76) | 0.231 | 0.086 | 0.082 | 0.093 | 0.074 | 0.141 | **0.067** | 0.018 |
| 100 (78) | 0.798 | 0.207 | 0.199 | 0.220 | 0.206 | 0.359 | **0.158** | 0.048 |
| 300 (78) | 2.801 | 0.586 | 0.664 | 0.660 | 0.526 | 1.096 | **0.340** | 0.107 |
| 1000 (77) | 23.765 | 2.738 | 3.014 | 3.247 | 2.942 | 7.264 | **1.201** | 0.551 |

#### Time relative to RModAB, on the problems all solvers solve

| Digits | bisect | illinois | pegasus | anderson | ridder | brent | **RModAB** | RModAB, gmpy2 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 30 | 3.45x | 1.28x | 1.22x | 1.39x | 1.10x | 2.10x | **1.00x** | 0.27x |
| 100 | 5.05x | 1.31x | 1.26x | 1.39x | 1.30x | 2.27x | **1.00x** | 0.30x |
| 300 | 8.24x | 1.72x | 1.95x | 1.94x | 1.55x | 3.22x | **1.00x** | 0.31x |
| 1000 | 19.79x | 2.28x | 2.51x | 2.70x | 2.45x | 6.05x | **1.00x** | 0.46x |

#### Time, s, all 101 problems

| Digits | bisect | illinois | pegasus | anderson | ridder | brent | **RModAB** | RModAB, gmpy2 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 30 | 0.294 | 0.157 | 0.176 | 0.377 | 0.109 | 0.322 | **0.086** | 0.025 |
| 100 | 0.968 | 0.399 | 0.453 | 0.885 | 0.306 | 0.940 | **0.195** | 0.059 |
| 300 | 3.324 | 1.233 | 1.573 | 2.501 | 0.844 | 2.952 | **0.396** | 0.129 |
| 1000 | 27.066 | 5.761 | 8.271 | 13.258 | 5.017 | 18.523 | **1.380** | 0.642 |

All solvers run on the numbers of mpmath. *RModAB, gmpy2* is RModAB on the numbers of gmpy2 (`ctx=gmpy2`), with the same evaluations, so what it gains over RModAB comes from the library. All times include the evaluations of f. The last table includes the failed runs, which return an unconverged root and usually stop early, so it favours Illinois, Pegasus, Anderson and Ridder: use the two tables above it to compare the solvers.

RModAB is timed through `find_root_mp`. As a solver of `findroot`, driven like the others, the `ModAB` class takes the same steps in a little more time: 0.075 s at 30 digits, 0.174 s at 100 digits, 0.387 s at 300 digits and 1.365 s at 1000 digits on the problems all solvers solve.

RModAB evaluates `f` at an incremental precision from 51 digits up, and the other solvers always at the working precision. On these simple functions this does not make RModAB faster.

#### gmpy2 instead of mpmath (`ctx=gmpy2`)

`find_root_mp` on all 101 problems, best of 3 runs. *Same* counts the problems with the same evaluations and the same root to the last bit:

| Digits | Evals mpmath | Evals gmpy2 | Same | mpmath, s | gmpy2, s | Ratio |
|---:|---:|---:|---:|---:|---:|---:|
| 15 | 1418 | 1418 | 101 of 101 | 0.0645 | 0.0178 | 3.6 |
| 30 | 1850 | 1850 | 101 of 101 | 0.0826 | 0.0237 | 3.5 |
| 100 | 3726 | 3726 | 101 of 101 | 0.1833 | 0.0545 | 3.4 |
| 300 | 8562 | 8562 | 101 of 101 | 0.3802 | 0.1246 | 3.1 |
| 1000 | 27412 | 27412 | 101 of 101 | 1.2858 | 0.6001 | 2.1 |

#### Basic ModAB

RModAB takes 47–62 % fewer evaluations than the basic ModAB on all problems, mostly because of the flat and steep roots, and 19–39 % fewer on those with superlinear convergence. Details: [Benchmark-old-vs-new.md](results/Benchmark-old-vs-new.md).

#### Notes:

Last Run on: 31.12.2026  
Intel(R) Core(TM) i7-1065G7 CPU @ 1.30GHz  
Windows 11  
Python Version: 3.14.11  
mpmath Version: 1.5.0a2.dev39+g7783b37e7, backend: gmpy (gmpy2)  
Precision: the solvers work at the given digits + 20 bits; tol = eps·2^10; step cap 4·prec + 400  
Times of all solvers: the fastest of 3 runs at 30, 100 and 300 digits, one run at 1000 digits  
RModAB: `modab_rational.py`, the rational ModAB, timed through `find_root_mp`  
RModAB, gmpy2: the same with `ctx=gmpy2`, on gmpy2 2.3.2 (MPFR 4.2.2), with f written with the functions of gmpy2

Detailed results: [Benchmark-all-solvers.md](results/Benchmark-all-solvers.md), [Benchmark-old-vs-new.md](results/Benchmark-old-vs-new.md), and [Benchmark-all-solvers-maxsteps10000.md](results/Benchmark-all-solvers-maxsteps10000.md) with a fixed maxsteps = 10000 for all solvers, where the picture is the same: the solvers that fail stop on a small residual, not for lack of steps. [../BenchmarkResultsMpmath.md](../BenchmarkResultsMpmath.md) has the 30-digit run per problem in the format of the SciPy benchmark.

### 🔧 The port

[modab_rational.py](code/modab_rational.py) is a port of [MPFR/src/modab_mpfr.c](../../MPFR/src/modab_mpfr.c), with the same functions, operations and roundings, so it evaluates `f` at the same points and precisions. The algorithm is that of `RModAB.cs`; the changes for arbitrary precision, also in the steps for flat and steep roots, are described in [MPFR/README.md](../../MPFR/README.md).

The solver is written once, as a generator over a small set of operations (add, mul, compare, ...), which exist for three kinds of numbers:

| Numbers | Used for |
|---|---|
| The raw values (`_mpf_` tuples) of mpmath, with the functions of `libmp` | mpmath's `mp` context. No mpf objects are created and no Python numbers are converted in the solver. |
| `mpfr` of gmpy2, in a gmpy2 context of the solver's own | `ctx=gmpy2`. The traps of the user's context affect only `f`. |
| The numbers of any other mpmath context | `mpmath.fp` (Python floats), always with one precision |

`find_root_mp` and the `ModAB` class run the same generator.

**Checks.** The roots and evaluation counts of the 101 problems are the same as in C at 15, 30, 50, 100, 300 and 1000 digits, to the last bit. The only exception is f78 at 1000 digits, on both libraries: it calls `float(x)` near 2^-1074, where the C test functions round twice, as mpmath 1.4 does, but gmpy2 and the development version of mpmath once. Besides, the evaluations of 10,160 runs (random functions, half of them with flat or steep roots, on both libraries, at 15 to 1000 digits) were replayed through the C solver: every point, precision and root is the same. In doubles (mpmath's `fp` context) it gives the same roots with the same numbers of evaluations as the Python port of the C# version on 17 of 18 functions ([Compare-with-CSharp.md](results/Compare-with-CSharp.md)). The other one has a steep root, where the rules of the step are different in multiple precision: it takes 10 evaluations here and 6 in that port.

In Python, x/0 raises `ZeroDivisionError` for mpmath numbers, instead of giving infinity as in C, so the divisors that can be zero are checked first.

In the `fp` context, the solver has only one of the safeguards of the C# version against overflow and underflow: at a steep root, the ordinates are scaled before the power is taken. For doubles, use `find_root` of pymodab.

A zero residual ends the search, and a NaN residual raises `ValueError`. The step limit is `max(200, 2·prec + mag(b − a))`, enough for bisection alone at any precision.

### 📁 Files

| File | What it is |
|---|---|
| [modab_rational.py](code/modab_rational.py) | The `ModAB` class, `find_root_mp` and `get_evaluation_count_mp`, the numbers of mpmath and gmpy2, and the solver: the same code as in pymodab. |
| [modab_old.py](code/modab_old.py) | The basic `ModAB`, without the rational step, as it was in mpmath (commit da32e879), for comparison. |
| [mpmath_modab.patch](code/mpmath_modab.patch) | The closed pull request with the lower bound of the step added, kept for reference, as a patch against mpmath at commit da32e879: `mpmath/calculus/optimization.py` and the tests in `mpmath/tests/test_rootfinding.py`, which use only `findroot` and cover every changed line. Apply with `git apply`. |
| [compare_with_csharp.py](tests/compare_with_csharp.py) | The solver in doubles against [Python/Native/ModAB.py](../Native/ModAB.py), the port of `RModAB.cs`: the rational step, its exactness on the models, whole runs. |
| [bench_common.py](tests/bench_common.py) | Shared driver and grading for the benchmarks. |
| [bench_old_vs_new.py](tests/bench_old_vs_new.py) | RModAB against the basic ModAB, in [Benchmark-old-vs-new.md](results/Benchmark-old-vs-new.md). |
| [bench_all_solvers.py](tests/bench_all_solvers.py) | All bracketing solvers of mpmath and RModAB; `--maxsteps N` for a fixed maxsteps. |
| [compare_gmpy2.py](tests/compare_gmpy2.py) | `find_root_mp` on gmpy2 against mpmath: roots, evaluations and times, in [Compare-with-gmpy2.md](results/Compare-with-gmpy2.md). |
| [compare_precision.py](tests/compare_precision.py) | Incremental against fixed precision of `f`: evaluations and times, in [Compare-precision.md](results/Compare-precision.md). |
| [ModAB_test.py](tests/ModAB_test.py) | The 101 test problems. |

To reproduce, run from this folder with mpmath installed (`pip install mpmath`, optionally `gmpy2`, which makes mpmath faster and adds the gmpy2 times; the reports name the version and backend they were made with). The 1000-digit runs take a few minutes, mostly in Bisection and Brent:

```sh
python tests/compare_with_csharp.py > results/Compare-with-CSharp.md
python tests/compare_gmpy2.py 15 30 100 300 1000 > results/Compare-with-gmpy2.md
python tests/compare_precision.py 60 100 300 1000 > results/Compare-precision.md
python tests/bench_old_vs_new.py 30 100 300 1000 > results/Benchmark-old-vs-new.md
python tests/bench_all_solvers.py 30 100 300 1000 > results/Benchmark-all-solvers.md
python tests/bench_all_solvers.py --maxsteps 10000 30 100 300 1000 > results/Benchmark-all-solvers-maxsteps10000.md
```

### 📕 References

Ganchovski N.; Traykov A. Modified Anderson-Björck's method for solving non-linear equations in structural mechanics. IOP Conference Series: Materials Science and Engineering 2023, 1276 (1) 012010, IOP Publishing.
https://iopscience.iop.org/article/10.1088/1757-899X/1276/1/012010/pdf

Ganchovski, N.; Smith, O.; Rackauckas, C.; Tomov, L.; Traykov, A. Improvements to the Modified Anderson–Björck (modAB) Root-Finding Algorithm. Algorithms 2026, 19, 332.
https://doi.org/10.3390/a19050332

Tomov, L.; Ganchovski, N. Global Convergence and Reliable Stopping in a Safeguarded Modified Anderson–Björck Method. Algorithms 2026, 19, 1067.
https://doi.org/10.3390/a19121067
