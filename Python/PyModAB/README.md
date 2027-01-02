A fast and robust root-finding library for Python, written in C, using the Rational Modified Anderson-Björck method (RModAB).
It finds the root of a single nonlinear equation `f(x) = 0` within the specified interval `[x1, x2]`.

### Installation

```bash
pip install pymodab
```

### Usage

```python
import math
from pymodab import find_root, get_evaluation_count

# Find the root of cos(x) - x = 0 in [0, 1]
root = find_root(lambda x: math.cos(x) - x, 0, 1, 1e-3, 1e-3, 10)
print(f"Root: {root}")  # 0.739085133215381

# Get the number of function evaluations
print(f"Evaluations: {get_evaluation_count()}")
print(f"Error:       {math.cos(root) - root}")

# Using default tolerances
root = find_root(lambda x: x**2 - 2, 1, 2)
print(f"sqrt(2) = {root}")  # 1.4142135623730951

# Get the number of function evaluations
print(f"Evaluations: {get_evaluation_count()}")
print(f"Error:       {root**2 - 2}")
```

### API

#### `find_root(f, x1, x2, atol=1e-14, rtol=1e-14, max_iter=200)`

Find the root of `f(x) = 0` within the interval `[x1, x2]`.

**Parameters:**
- `f`: A continuous function of one variable, or the address (`int`) of a compiled C function `double f(double)`
- `x1`, `x2`: Bracket interval endpoints (must satisfy `f(x1) * f(x2) < 0`)
- `atol`: Absolute tolerance (default: 1e-14)
- `rtol`: Relative tolerance (default: 1e-14)
- `max_iter`: Maximum iterations (default: 200)

**Returns:** The root, or `NaN` if not found. Exceptions raised by `f` are propagated to the caller. This holds for the native extension only: with the ctypes fallback (`pymodab.NATIVE` is `False`), an exception in `f` is only printed to stderr, the search goes on with an undefined value of `f(x)`, and the result cannot be trusted; it may be `NaN` or a wrong root.

`find_root` is a native CPython extension that calls `f` directly. Wheels are provided for Windows, Linux (x86_64 and aarch64, glibc and musl) and macOS (Intel and Apple Silicon), for every CPython from 3.8 up. On Python 3.12 and later, pip installs a second wheel that calls `f` faster. On any other platform pymodab falls back to a ctypes wrapper automatically; `pymodab.NATIVE` tells which one is used.

For maximum speed, pass a compiled function, e.g. from [numba](https://numba.pydata.org/). It is then called from C with no Python overhead:

```python
import math
from numba import cfunc
from pymodab import find_root

@cfunc("float64(float64)")
def f(x):
    return math.cos(x) - x

root = find_root(f.address, 0, 1)
```

#### `get_evaluation_count()`

Returns the number of function evaluations from the last root-finding call.

#### `find_root_mp(f, x1, x2, tol=None, maxsteps=None, dps=None, ctx=None, vary_prec=True)`

The same method in arbitrary precision, written in Python on top of [mpmath](https://mpmath.org/). mpmath is needed only for this function (or [gmpy2](https://pypi.org/project/gmpy2/) instead, see below):

```bash
pip install pymodab[mpmath]
```

```python
from mpmath import cos, nstr
from pymodab import find_root_mp, get_evaluation_count_mp

x = find_root_mp(lambda x: cos(x) - x, 0, 1, dps=30)
print(nstr(x, 30))                # 0.739085133215160641655312087674
print(get_evaluation_count_mp())  # 9
```

**Parameters:**
- `f`: A function of one variable. It is called with mpmath numbers, so use the functions of mpmath in it (`mpmath.cos`, ...). With `ctx=gmpy2` it is called with gmpy2 numbers, so use the functions of gmpy2 (`gmpy2.cos`, ...).
- `x1`, `x2`: Bracket interval endpoints (must satisfy `f(x1) * f(x2) < 0`); strings such as `'0.1'` are converted exactly.
- `tol`: The bracket width at which the search stops, relative to `max(1, |x|)`. The default, `eps * 2**10` at the working precision plus 20 bits as in `mpmath.findroot`, gives the root to about 9 bits beyond the working precision.
- `maxsteps`: Maximum number of steps (default: `max(200, 2*prec + log2(x2 - x1))`, enough for bisection alone).
- `dps`: Decimal digits to work with (default: `mpmath.mp.dps`, or the precision of the current gmpy2 context). The root keeps all of them; print it with `mpmath.nstr(x, dps)`, since mpmath shows numbers at `mp.dps`.
- `ctx`: The mpmath context: `mpmath.mp` (default), or `mpmath.fp` for Python floats. Or the module `gmpy2`, to work without mpmath.
- `vary_prec`: Evaluate `f` at a lower precision while the bracket is wide, from 51 digits up (see below). `False`: always at the working precision.

**Returns:** The root as an `mpf` (a `gmpy2.mpfr` with `ctx=gmpy2`). Unlike `find_root`, it raises `ValueError` if `f(x1)` and `f(x2)` have the same sign, `f` returns `NaN`, or the bracket is not finite. Exceptions raised by `f` are propagated.

Residuals that `f` returns as `int` or `float` are converted to `mpf` exactly. Installing [gmpy2](https://pypi.org/project/gmpy2/) makes mpmath itself faster, both in `f` and in the solver.

##### Incremental precision of `f`

From 51 digits up, `f` is evaluated at a lower precision while the bracket is still wide, since only a part of the bits of x and f(x) matter then. The solver sets the precision of the context (`mpmath.mp.prec`, or that of the current gmpy2 context) before each call to `f` and restores it after the call. The functions of both libraries follow the context, so `f` needs no change. At the end, the signs of `f` at both ends of the bracket are confirmed at the working precision. If one was wrong, the search is repeated with all evaluations at the working precision.

Change of the time to find a root, with the same number of evaluations, or one more or less:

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

It saves most for functions that take long, and costs up to about 0.05 ms per root for simple ones. Use `vary_prec=False` to turn it off for simple functions below about 500 digits, or if `f` has a fixed precision of its own or keeps values between the calls. All results: [Compare-precision.md](https://github.com/Proektsoft-EOOD/ModAB-Root-Finding/blob/main/Python/mpmath/results/Compare-precision.md).

##### With gmpy2 instead of mpmath

With `ctx=gmpy2` the solver works on the MPFR numbers of [gmpy2](https://gmpy2.readthedocs.io/), and mpmath is not needed:

```bash
pip install pymodab[gmpy2]
```

```python
import gmpy2
from pymodab import find_root_mp

x = find_root_mp(lambda x: gmpy2.cos(x) - x, 0, 1, dps=30, ctx=gmpy2)
print(f"{x:.30g}")                # 0.739085133215160641655312087674
```

It takes the same steps, with the same roundings, so it gives the same evaluations and roots as mpmath, to the last bit. Total times on the 101 test problems, including `f` (mpmath 1.5.0a2 with its gmpy2 backend, gmpy2 2.3.2, Python 3.14):

| Digits | Evaluations | mpmath, s | gmpy2, s | Ratio |
|---:|---:|---:|---:|---:|
| 15 | 1418 | 0.065 | 0.018 | 3.6 |
| 30 | 1850 | 0.083 | 0.024 | 3.5 |
| 100 | 3726 | 0.183 | 0.055 | 3.4 |
| 300 | 8562 | 0.380 | 0.125 | 3.1 |
| 1000 | 27412 | 1.286 | 0.600 | 2.1 |

What is different:
- `f` must use the functions of gmpy2. A result of an mpmath function raises `TypeError`, but `math.cos(x)` returns a `float`, with only 53 bits, as it does with mpmath.
- gmpy2 has fewer special functions than mpmath (no Lambert W, hypergeometric or elliptic functions).
- In `f`, `1/x` at `x = 0` gives infinity instead of raising `ZeroDivisionError`, unless your gmpy2 context traps it.
- The current gmpy2 context is not changed. The traps set in it affect only `f`, not the solver.

#### `get_evaluation_count_mp()`

Returns the number of function evaluations from the last `find_root_mp` call.

#### `ModAB`

The solver class itself, for mpmath's own `findroot`: `mpmath.findroot(f, (x1, x2), solver=pymodab.ModAB)`. `findroot` then also checks the residual at the end (`verify=True`) and returns the root at its raised working precision. It takes the same steps as `find_root_mp`. For a fixed precision of `f`, use a subclass with `vary_prec = False`.

### Algorithm

pymodab uses the Rational Modified Anderson-Björck method (RModAB). It is a bracketing method, which evaluates `f` once per iteration and needs no derivatives:

1. It starts with bisection.
2. When the function is close enough to linear within the bracket, it switches to interpolation. The new point is the root of the rational model `(x - r)/(p·x² + q·x + s)` through the two ends of the bracket and the points dropped last on each side. The end that is retained gets an Anderson-Björck weight, so that it does not get stuck. The step is limited to 0.3-1.7 of the secant step, so it stays inside the bracket.
3. If a new point falls within half the tolerance of an end of the bracket, it is moved inside, to get to the other side of the root and close the bracket.
4. If its steps show that `f(x)` behaves as `c·(x - r)^m` near the root, with `m > 1` (a flat root) or `m < 1` (a steep root), it interpolates `sign(f)·|f|^(1/m)` instead of `f`.
5. If the bracket lags behind the one that bisection would have reached, and `|f|` does not drop fast enough, it returns to bisection.

Main properties:

* **Simple roots**: the order of convergence is typically 1.870 per function evaluation. It is 1.618 for the secant method and at most 1.839 for the inverse quadratic interpolation in Brent's and Chandrupatla's methods.
* **Flat (multiple) roots**: it finds the multiplicity `m` from its bisection steps, without other evaluations of `f`, and solves for `sign(f)·|f|^(1/m)`, which has a simple root.
* **Steep roots**, where the tangent is vertical, as for `∛x`: it finds `m < 1` from its slow interpolation steps, also without other evaluations of `f`, and solves in the same way.
* **Worst case**: the bracket is halved at least once per 14 evaluations on average, for any continuous function with a sign change.

The full description, with the convergence analysis, is in the [main README](https://github.com/Proektsoft-EOOD/ModAB-Root-Finding#-how-it-works).

#### References:

Tomov, L.; Ganchovski, N. Global Convergence and Reliable Stopping in a Safeguarded Modified Anderson–Björck Method. Algorithms 2026, 19, 1067.  
https://doi.org/10.3390/a19121067

Ganchovski, N.; Smith, O.; Rackauckas, C.; Tomov, L.; Traykov, A. Improvements to the Modified Anderson–Björck (modAB) Root-Finding Algorithm. Algorithms 2026, 19, 332.  
https://doi.org/10.3390/a19050332

Ganchovski N.; Traykov A. Modified Anderson-Björck's method for solving non-linear equations in structural mechanics. IOP Conference Series: Materials Science and Engineering 2023, 1276 (1) 012010, IOP Publishing.  
https://iopscience.iop.org/article/10.1088/1757-899X/1276/1/012010/pdf

### Version history

See [CHANGELOG.md](https://github.com/Proektsoft-EOOD/ModAB-Root-Finding/blob/main/Python/PyModAB/CHANGELOG.md).

### License

MIT License

### Benchmark results

RModAB is benchmarked against the available algorithms in Python/SciPy in respect to number of evaluations and execution times:
* `bisect`- Bisection method
* `brentq` - Brent’s method (van Wijngaarden–Dekker–Brent, 1973)
* `brenth` - Brent–Dekker variant (hyperbolic extrapolation variant, 1975)
* `ridder` - Ridder’s method (1979)
* `toms748` - Alefeld–Potra–Shi method (1995 - TOMS Algorithm 748)
* `chandr` - Chandrupatla's method (1997) - `scipy.optimize.elementwise.find_root`
* `cybrentq` - Cython implementation of brentq by Gledis Caushaj
* `RModAB` - Rational Modified Anderson-Björck method, pymodab `find_root`
* `modAB_ct` - the old version of pymodab 1.0.5 implemented with ctypes

#### Function evaluations

  Func|   bisect|   brentq|   brenth|   ridder|  toms748|   chandr| cybrentq| modAB_ct| **RModAB**|
----- | ------: | ------: | ------: | ------: | ------: | ------: | ------: | ------: | ------: |
   SUM|     4883|     2811|     2769|     3425|     3015|     2105|     2811|     1987| **1257**| 
   AVG|       48|       28|       27|       34|       30|       21|       28|       20| **12**| 
MEDIAN|       49|       13|       12|       16|       14|       12|       13|       13| **10**| 
   MIN|        3|        4|        4|        3|        5|        3|        4|        3| **3**| 
   MAX|       53|      102|      102|      202|      141|       70|      102|       78| **53**| 
FACTOR|   3.885x|   2.236x|   2.203x|   2.725x|   2.423x|   1.675x|   2.236x|   1.581x| **1.000x**| 

#### Execution times  (ms per problem, 200 iterations)

  Func|   bisect|   brentq|   brenth|   ridder|  toms748|   chandr| cybrentq| modAB_ct| **RModAB**|
----- | ------: | ------: | ------: | ------: | ------: | ------: | ------: | ------: | ------: |
   SUM|  1350.09|   816.48|   799.08|   945.86| 28548.01| 53272.13|   110.48|   163.52| **50.98**| 
   AVG|  13.3672|   8.0839|   7.9117|   9.3649| 285.4801| 527.4468|   1.0939|   1.6190| **0.5048**| 
MEDIAN|  13.5254|   4.1738|   4.1215|   5.1622| 156.4065| 319.6575|   0.6204|   1.2812| **0.4777**| 
   MIN|   1.2008|   1.5427|   2.0606|   1.4657|  22.9148|  64.5701|   0.1892|   0.5396| **0.1051**| 
   MAX|  18.2248|  38.7780|  31.0491|  53.3821| 1157.2322| 1789.1832|   5.5592|   4.4725| **1.5135**| 
FACTOR|  26.481x|  16.015x|  15.673x|  18.552x| 565.547x| 1044.892x|   2.167x|   3.207x| **1.000x**| 
#### Notes:  

Last Run on: 01.01.2027  
Intel(R) Core(TM) i7-1065G7 CPU @ 1.30GHz (1.50 GHz) with 16.0 GB RAM  
Windows 11 Home  
Python Version: 3.14.11  
numpy Version: 2.5.5  
scipy Version: 1.18.1  
cybrentq Version: 0.2.1 - by Gledis Caushaj (https://github.com/gledi-ai/cybrentq)  
modAB_ct: pymodab version 1.0.5 from PyPI - the previous implementation with ctypes  
RModAB: pymodab version 1.2.9, with the steps for flat and steep roots, as native C extension  
toms748: fails on f100 (ERR), since it raises an error when f is not finite at an endpoint, and f(0) = −∞. Its sum and factor cover the other 100 problems  
toms748 and chandr are implemented in Python and the other methods in C or Cython, so their execution times are mostly interpreter overhead  

### Benchmark results: mpmath

`find_root_mp` is benchmarked against the bracketing solvers of [mpmath](https://mpmath.org/) at 30 digits on the same 101 problems, in respect to number of evaluations, execution times and reliability:
* `bisect` - Bisection method
* `illinois` - Illinois method (Dowell & Jarratt, 1971)
* `pegasus` - Pegasus method (Dowell & Jarratt, 1972)
* `anderson` - Anderson-Björck method (1973)
* `ridder` - Ridder’s method (1979)
* `brent` - Brent’s method (1973)
* `RModAB` - Rational Modified Anderson-Björck method, pymodab `find_root_mp`
* `with gmpy2` - RModAB with `ctx=gmpy2`, on the numbers of gmpy2 instead of mpmath, only in the time tables

All solvers run on the numbers of mpmath and are driven as `mpmath.findroot` drives them (precision + 20 bits, tol = eps·2^10), with the same step cap for all instead of each solver's maxsteps. Illinois, Pegasus, Anderson and Ridder stop when |f(x)| < tol, the others when the bracket is below tol, so every root is checked the same way: a run is **failed** unless f changes sign within 4·tol·max(1, |x|) of the returned root. Failed runs usually stop early, with few evaluations, which favours those solvers in the other rows, so the last two tables compare the solvers only on the 76 problems that all of them solve. Full results: [BenchmarkResultsMpmath.md](https://github.com/Proektsoft-EOOD/ModAB-Root-Finding/blob/main/Python/BenchmarkResultsMpmath.md), made with [RootBenchmarkMpmath.py](https://github.com/Proektsoft-EOOD/ModAB-Root-Finding/blob/main/Python/RootBenchmarkMpmath.py).

#### Function evaluations (30 digits)

  Func|   bisect| illinois|  pegasus| anderson|   ridder|    brent| **RModAB**| 
----- | ------: | ------: | ------: | ------: | ------: | ------: | ------: |
   SUM|    11302|     5166|     5750|    10654|     3624|     6330| **1850**| 
   AVG|      112|       51|       57|      105|       36|       63| **18**| 
MEDIAN|      116|       17|       14|       14|       22|       18| **11**| 
   MIN|        3|        3|        3|        3|        4|        4| **3**| 
   MAX|      119|      814|      814|      814|      192|      323| **119**| 
FACTOR|   6.109x|   2.792x|   3.108x|   5.759x|   1.959x|   3.422x| **1.000x**| 
FAILED|        0|       17|       16|       23|       17|        0| **0**| 

#### Execution times  (ms per problem, 20 iterations)

  Func|   bisect| illinois|  pegasus| anderson|   ridder|    brent| **RModAB**|with gmpy2| 
----- | ------: | ------: | ------: | ------: | ------: | ------: | ------: | ------: |
   SUM|  5886.19|  3174.20|  3549.42|  7473.45|  2230.05|  6757.57| **1746.37**|   492.14| 
   AVG|  58.2791|  31.4277|  35.1427|  73.9946|  22.0797|  66.9066| **17.2908**|   4.8727| 
MEDIAN|  55.9624|  11.5979|  10.2418|  10.5149|  12.2653|  19.9780| **11.9750**|   3.4157| 
   MIN|   0.8747|   1.0893|   1.0725|   1.0853|   1.0601|   2.7026| **1.3377**|   0.7080| 
   MAX| 117.4876| 361.6198| 329.0110| 635.9093| 143.5932| 382.2708| **150.5777**|  37.8740| 
FACTOR|   3.371x|   1.818x|   2.032x|   4.279x|   1.277x|   3.869x| **1.000x**|   0.282x| 

NOTE: Ridders, Illinois, Pegasus and Anderson can exit preliminary without converging to the root following the residual check: `|f(x)| < tol` and thus returning incorrect answer (fail). Taking only the successful solutions, we get the following numbers:

#### Problems all solvers solve (76 of 101, evaluations and ms)

  Func|   bisect| illinois|  pegasus| anderson|   ridder|    brent| **RModAB**| 
----- | ------: | ------: | ------: | ------: | ------: | ------: | ------: |
 EVALS|     8681|     2591|     2492|     2662|     2392|     2686| **1454**| 
FACTOR|   5.970x|   1.782x|   1.714x|   1.831x|   1.645x|   1.847x| **1.000x**| 

  Func|   bisect| illinois|  pegasus| anderson|   ridder|    brent| **RModAB**|with gmpy2| 
----- | ------: | ------: | ------: | ------: | ------: | ------: | ------: | ------: |
  TIME|  4638.41|  1700.66|  1632.68|  1874.62|  1487.57|  2855.21| **1356.81**|   366.42| 
FACTOR|   3.419x|   1.253x|   1.203x|   1.382x|   1.096x|   2.104x| **1.000x**|   0.270x| 

As a solver of `findroot` (the `ModAB` class, driven like the others), instead of through `find_root_mp`, RModAB takes 1506.23 ms on these problems.

#### Notes:  

Last Run on: 01.01.2027  
Intel(R) Core(TM) i7-1065G7 CPU @ 1.30GHz  
Windows 11  
Python Version: 3.14.11  
mpmath Version: 1.5.0a2.dev39+g7783b37e7, backend: gmpy  
Precision: 30 digits, solvers work at 123 bits; tol = eps·2^10, step cap 4·prec + 400 = 812  
RModAB: `find_root_mp` of pymodab version 1.2.9, with the steps for flat and steep roots, on mpmath  
with gmpy2: the time of RModAB with `ctx=gmpy2`, on the numbers of gmpy2 2.3.2 (MPFR 4.2.2), with f written with the functions of gmpy2; the roots and evaluations are the same
