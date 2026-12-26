## Rational ModAB for mpmath

The rational Modified Anderson-Björck method (RModAB, `C#/Root/Solvers/RModAB.cs`) for [mpmath](https://mpmath.org/), the Python library for arbitrary-precision arithmetic, and for [gmpy2](https://gmpy2.readthedocs.io/). It is available in [pymodab](../PyModAB) as `find_root_mp`. mpmath itself has no ModAB solver.

The method starts with bisection and switches to a rational interpolation through four points when the function is close enough to linear. Its order of convergence is typically 1.870 per evaluation, so the number of evaluations at a simple root grows only with the logarithm of the number of digits. At flat roots it works as bisection. See [How it works](../../README.md#-how-it-works) in the main README.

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
| `cos(x) - x` | mpmath | +6 % | +7 % | +1 % | -35 % |
| `gamma(x) - 3` | mpmath | +7 % | +6 % | -25 % | -50 % |
| `hyp2f1(1/3, 2, 3, x) - 1.2` | mpmath | -10 % | -23 % | -53 % | -69 % |
| `zeta(x) - 2` | mpmath | -22 % | -47 % | -61 % | -67 % |
| `cos(x) - x` | gmpy2 | +16 % | +16 % | -8 % | -40 % |
| `gamma(x) - 3` | gmpy2 | +2 % | -14 % | -41 % | -63 % |
| `erf(x) - 0.5` | gmpy2 | +4 % | -13 % | -45 % | -65 % |
| `zeta(x) - 2` | gmpy2 | -32 % | -55 % | -63 % | -67 % |

It saves most for functions that take long, and costs up to about 0.05 ms per root for simple ones. On all 101 test problems, with simple functions, it starts to pay at about 480 digits on gmpy2 and 650 on mpmath, and takes up to 23 % more time below that. `find_root_mp(..., vary_prec=False)` turns it off, or `vary_prec = False` in a subclass of `ModAB`. Use this also if `f` has a fixed precision of its own, or keeps values between the calls. All results: [Compare-precision.md](results/Compare-precision.md).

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

| Digits | bisect | illinois | pegasus | anderson | ridder | brent | <mark>**RModAB**</mark> |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 30 (76) | 8681 | 2591 | 2492 | 2662 | 2392 | 2686 | <mark>**1568**</mark> |
| 100 (78) | 26856 | 5754 | 5698 | 5794 | 6020 | 6188 | <mark>**3401**</mark> |
| 300 (78) | 77984 | 14466 | 14409 | 14516 | 12938 | 17651 | <mark>**8217**</mark> |
| 1000 (77) | 253668 | 44600 | 44817 | 45321 | 38904 | 59620 | <mark>**27034**</mark> |

#### Evaluations relative to RModAB, on the problems all solvers solve

| Digits | bisect | illinois | pegasus | anderson | ridder | brent | <mark>**RModAB**</mark> |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 30 | 5.54x | 1.65x | 1.59x | 1.70x | 1.53x | 1.71x | <mark>**1.00x**</mark> |
| 100 | 7.90x | 1.69x | 1.68x | 1.70x | 1.77x | 1.82x | <mark>**1.00x**</mark> |
| 300 | 9.49x | 1.76x | 1.75x | 1.77x | 1.57x | 2.15x | <mark>**1.00x**</mark> |
| 1000 | 9.38x | 1.65x | 1.66x | 1.68x | 1.44x | 2.21x | <mark>**1.00x**</mark> |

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
| 30 (76) | 0.241 | 0.089 | 0.083 | 0.099 | 0.080 | 0.141 | <mark>**0.065**</mark> | 0.015 |
| 100 (78) | 0.814 | 0.214 | 0.209 | 0.242 | 0.219 | 0.362 | <mark>**0.169**</mark> | 0.044 |
| 300 (78) | 2.970 | 0.591 | 0.569 | 0.627 | 0.503 | 1.140 | <mark>**0.382**</mark> | 0.116 |
| 1000 (77) | 28.359 | 2.961 | 3.236 | 3.363 | 3.301 | 7.486 | <mark>**1.626**</mark> | 0.871 |

#### Time relative to RModAB, on the problems all solvers solve

| Digits | bisect | illinois | pegasus | anderson | ridder | brent | <mark>**RModAB**</mark> | RModAB, gmpy2 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 30 | 3.71x | 1.37x | 1.28x | 1.52x | 1.23x | 2.17x | <mark>**1.00x**</mark> | 0.23x |
| 100 | 4.82x | 1.27x | 1.24x | 1.43x | 1.30x | 2.14x | <mark>**1.00x**</mark> | 0.26x |
| 300 | 7.77x | 1.55x | 1.49x | 1.64x | 1.32x | 2.98x | <mark>**1.00x**</mark> | 0.30x |
| 1000 | 17.44x | 1.82x | 1.99x | 2.07x | 2.03x | 4.60x | <mark>**1.00x**</mark> | 0.54x |

#### Time, s, all 101 problems

| Digits | bisect | illinois | pegasus | anderson | ridder | brent | <mark>**RModAB**</mark> | RModAB, gmpy2 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 30 | 0.307 | 0.163 | 0.176 | 0.392 | 0.116 | 0.332 | <mark>**0.113**</mark> | 0.027 |
| 100 | 0.997 | 0.400 | 0.473 | 0.949 | 0.320 | 0.965 | <mark>**0.322**</mark> | 0.086 |
| 300 | 3.515 | 1.130 | 1.388 | 2.489 | 0.833 | 3.230 | <mark>**0.845**</mark> | 0.264 |
| 1000 | 32.054 | 6.283 | 8.668 | 13.917 | 5.824 | 19.096 | <mark>**4.387**</mark> | 2.347 |

All solvers run on the numbers of mpmath. *RModAB, gmpy2* is RModAB on the numbers of gmpy2 (`ctx=gmpy2`), with the same evaluations, so what it gains over RModAB comes from the library. All times include the evaluations of f. The last table includes the failed runs, which return an unconverged root and usually stop early, so it favours Illinois, Pegasus, Anderson and Ridder: use the two tables above it to compare the solvers.

RModAB is timed through `find_root_mp`. As a solver of `findroot`, driven like the others, the `ModAB` class takes the same steps in a little more time: 0.074 s at 30 digits, 0.189 s at 100 digits, 0.433 s at 300 digits and 1.861 s at 1000 digits on the problems all solvers solve.

RModAB evaluates `f` at an incremental precision from 51 digits up, and the other solvers always at the working precision. On these simple functions this makes RModAB faster only at 1000 digits.

#### gmpy2 instead of mpmath (`ctx=gmpy2`)

`find_root_mp` on all 101 problems, best of 3 runs. *Same* counts the problems with the same evaluations and the same root to the last bit:

| Digits | Evals mpmath | Evals gmpy2 | Same | mpmath, s | gmpy2, s | Ratio |
|---:|---:|---:|---:|---:|---:|---:|
| 15 | 2212 | 2212 | 101 of 101 | 0.0784 | 0.0213 | 3.7 |
| 30 | 3285 | 3285 | 101 of 101 | 0.1203 | 0.0272 | 4.4 |
| 100 | 8045 | 8045 | 101 of 101 | 0.3177 | 0.0828 | 3.8 |
| 300 | 21199 | 21199 | 101 of 101 | 0.8491 | 0.2559 | 3.3 |
| 1000 | 69208 | 69208 | 101 of 101 | 4.7192 | 2.5294 | 1.9 |

#### Basic ModAB

RModAB takes 3–6 % fewer evaluations than the basic ModAB on all problems, and 7–13 % fewer on those with superlinear convergence. Details: [Benchmark-old-vs-new.md](results/Benchmark-old-vs-new.md).

#### Notes:

Last Run on: 26.12.2026  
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

[modab_rational.py](code/modab_rational.py) is a port of [MPFR/src/modab_mpfr.c](../../MPFR/src/modab_mpfr.c), with the same functions, operations and roundings, so it evaluates `f` at the same points and precisions. The algorithm is that of `RModAB.cs`; the changes for arbitrary precision are described in [MPFR/README.md](../../MPFR/README.md).

The solver is written once, as a generator over a small set of operations (add, mul, compare, ...), which exist for three kinds of numbers:

| Numbers | Used for |
|---|---|
| The raw values (`_mpf_` tuples) of mpmath, with the functions of `libmp` | mpmath's `mp` context. No mpf objects are created and no Python numbers are converted in the solver. |
| `mpfr` of gmpy2, in a gmpy2 context of the solver's own | `ctx=gmpy2`. The traps of the user's context affect only `f`. |
| The numbers of any other mpmath context | `mpmath.fp` (Python floats), always with one precision |

`find_root_mp` and the `ModAB` class run the same generator.

**Checks.** The roots and evaluation counts of the 101 problems are the same as in C at 15, 30, 50, 100, 300 and 1000 digits, to the last bit. The only exception is f78 at 1000 digits, on both libraries: it calls `float(x)` near 2^-1074, where the C test functions round twice, as mpmath 1.4 does, but gmpy2 and the development version of mpmath once. Besides, the evaluations of 6,952 runs (these problems, 17 difficult functions and up to 200 random ones, on both libraries, with fixed and with incremental precision) were replayed through the C solver: every point, precision and root is the same. In doubles (mpmath's `fp` context) it takes the same steps as the C# version ([Compare-with-CSharp.md](results/Compare-with-CSharp.md)).

In Python, x/0 raises `ZeroDivisionError` for mpmath numbers, instead of giving infinity as in C, so the divisors that can be zero are checked first.

In the `fp` context, the solver has none of the safeguards of the C# version against overflow and underflow. For doubles, use `find_root` of pymodab.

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
