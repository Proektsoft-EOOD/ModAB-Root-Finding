A fast and robust root-finding library written in C for Python, using the Modified Anderson-Bjork method:
Ganchovski, N.; Smith, O.; Rackauckas, C.; Tomov, L.; Traykov, A.
Improvements to the Modified Anderson–Björck(modAB) Root-Finding Algorithm.
Algorithms 2026, 19, 332. https://doi.org/10.3390/a19050332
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
print(f"Root: {root}")  # 0.7390851332086904

# Get the number of function evaluations
print(f"Evaluations: {get_evaluation_count()}")
print(f"Error:       {math.cos(root) - root}")

# Using default tolerances
root = find_root(lambda x: x**2 - 2, 1, 2)
print(f"sqrt(2) = {root}")  # 1.414213562373095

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

`find_root` is a native CPython extension that calls `f` directly. Wheels are provided for Windows, Linux (x86_64 and aarch64, glibc and musl) and macOS (Intel and Apple Silicon); one wheel serves every CPython from 3.8 up. On any other platform pymodab falls back to a ctypes wrapper automatically; `pymodab.NATIVE` tells which one is used.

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

#### `find_root_mp(f, x1, x2, tol=None, maxsteps=None, dps=None, ctx=None)`

The same rational ModAB in arbitrary precision, written in Python on top of [mpmath](https://mpmath.org/). It is the solver proposed for `mpmath.findroot(..., solver='modAB')`. mpmath is needed only for this function (or [gmpy2](https://pypi.org/project/gmpy2/) instead, see below):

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

**Returns:** The root as an `mpf` (a `gmpy2.mpfr` with `ctx=gmpy2`). Unlike `find_root`, it raises `ValueError` if `f(x1)` and `f(x2)` have the same sign or `f` returns `NaN`, as mpmath does. Exceptions raised by `f` are propagated.

With `mpmath.mp` (the default), `find_root_mp` runs the steps of `ModAB` directly on mpmath's raw numbers, with the same operations and rounding, so it gives the same points, root and evaluation count with 1.6-1.9x less time spent in the solver (1.35-1.7x less in total on the 101 test problems up to 300 digits). Residuals that `f` returns as `int` or `float` are converted to `mpf` exactly. Installing [gmpy2](https://pypi.org/project/gmpy2/) makes mpmath itself faster, both in `f` and in the solver: on the same problems, 1.4-1.7x faster in total up to 300 digits, and 3.5x at 1000 digits.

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

It takes the same steps, with the same roundings. On the 101 test problems it gives the same evaluations as mpmath and the same roots to the last bit, except one root at 1000 digits, where `f` calls `float(x)` and the two libraries round it differently. Total times, including `f` (mpmath 1.4.1 with its gmpy2 backend, gmpy2 2.3.2, Python 3.14):

| Digits | Evaluations | mpmath, s | gmpy2, s | Ratio |
|---:|---:|---:|---:|---:|
| 15 | 2218 | 0.091 | 0.015 | 6.1 |
| 30 | 3294 | 0.132 | 0.022 | 6.0 |
| 100 | 8031 | 0.304 | 0.058 | 5.3 |
| 300 | 21204 | 0.813 | 0.219 | 3.7 |
| 1000 | 70111 | 4.837 | 2.446 | 2.0 |

What is different:
- `f` must use the functions of gmpy2. A result of an mpmath function raises `TypeError`, but `math.cos(x)` returns a `float`, with only 53 bits, as it does with mpmath.
- gmpy2 has fewer special functions than mpmath (no Lambert W, hypergeometric or elliptic functions).
- In `f`, `1/x` at `x = 0` gives infinity instead of raising `ZeroDivisionError`, unless your gmpy2 context traps it.
- The bracket must be finite. The current gmpy2 context is not changed.

#### `get_evaluation_count_mp()`

Returns the number of function evaluations from the last `find_root_mp` call.

#### `ModAB`

The solver class itself, for mpmath's own `findroot`: `mpmath.findroot(f, (x1, x2), solver=pymodab.ModAB)`. `findroot` then also checks the residual at the end (`verify=True`) and returns the root at its raised working precision.

### Version history

Version 1.2.7 fixes a rounding case in `find_root_mp` and the `ModAB` class. When the lower end of the bracket is a power of 2 with a very small residual, a shortened rational step could round to a point just below it, so `f` was evaluated outside the bracket. The step now stays within the bracket, and such searches need fewer evaluations. On the 101 test problems the roots and evaluations are the same as before. The C library and `find_root` are unchanged.

Earlier versions:
- **1.2.6** – A second backend for `find_root_mp`: with `ctx=gmpy2` it works on the MPFR numbers of [gmpy2](https://gmpy2.readthedocs.io/), without mpmath (install with `pip install pymodab[gmpy2]`). It takes the same steps, with the same evaluations on the 101 test problems, in 2-6x less time. mpmath stays the default, and the C library and `find_root` are unchanged.
- **1.2.5** – `find_root_mp`: the same rational ModAB in arbitrary precision on top of [mpmath](https://mpmath.org/) (install with `pip install pymodab[mpmath]`), with `get_evaluation_count_mp` and the `ModAB` class for `mpmath.findroot`. With mpmath's `mp` context it does the steps on mpmath's raw numbers, with the same roots and evaluations as the class and 1.6-1.9x less time in the solver. On the 101 test problems at 30 digits it needs the fewest evaluations and the least time of the bracketing solvers of mpmath, and fails on none (see *Benchmark results: mpmath*). mpmath is imported only when `find_root_mp` is called, so pymodab still has no dependencies; the C library and `find_root` are unchanged.
- **1.2.4** – The rational step extended to four points: once an endpoint has been dropped on each side of the bracket, the step follows the model `f(x) = (x - r)/(p·x² + q·x + s)` through the Anderson-Björck-corrected bracket and both dropped endpoints, which contains the 3-point model of 1.2.0 as the case `p = 0`; while one side has none yet, the 3-point step is used as before. It needs three divisions, and the distances are measured in units of the bracket width, so the step does not depend on the scale of x or f. The benchmark needs 1842 evaluations instead of 1870, and 200,000 random functions 0.76 % fewer, with no failures.
- **1.2.3** – A slow Anderson-Björck step is also kept if it cuts the residual more than 4 times, for at most 3 steps in a row (and, as before, if it cuts it more than 42 times); 1870 evaluations on the benchmark, and 18 instead of 27 on a skewed function at `atol = 1e-12`.
- **1.2.2** – Two safeguards in the rational step, proposed by L. Tomov: a non-finite `1/y2` or step `t` falls back to the Anderson-Björck secant point instead of reusing an endpoint of the bracket; 1871 evaluations on the benchmark.
- **1.2.1** – The rational step goes through the Anderson-Björck-corrected bracket, and a step too far from the secant point is clamped to 0.7 of its distance to the nearer endpoint; 1871 evaluations on the benchmark.
- **1.2.0** – The rational modab (RModAB): a rational correction bends the secant step to follow the curvature of the function, and a closing step keeps each new point at least half the tolerance away from the endpoint just evaluated; 1881 evaluations on the benchmark.
- **1.1.4** – Each fallback to bisection halves the margin of the switching test, and a switching bisection on a plateau does not count as a side move; 1951 evaluations on the benchmark.
- **1.1.3** – A slow secant step is kept only if it cuts the residual more than 42 times (2^(1074/200) ≈ 41.4), replacing the step cap of 1.1.1; f101 needs 65 evaluations instead of 76.
- **1.1.2** – Streamlined solver loop with the same roots and evaluation counts.
- **1.1.1** – Separate bisection and Anderson-Björck steps, and a cap on slow secant steps, which fixes L. Tomov's counterexample, now problem f101.
- **1.1.0** – Simpler overflow-safe switching test; the bracket is updated from the true residuals.
- **1.0.10** – Overflow and NaN safeguards: the midpoint and secant point stay finite and inside the bracket, and a `NaN` from `f` stops the search.
- **1.0.8 / 1.0.9** – A slow secant step is kept if it halves the residual; `get_evaluation_count()` counts every call to `f`.
- **1.0.6 / 1.0.7** – Native CPython extension, about 2x faster than the ctypes wrapper, with wheels for all major platforms.

### Algorithm

Modified Anderson-Björck's method is a new robust and efficient bracketing root-finding algorithm. It combines bisection with Anderson-Björk's method to achieve both fast performance and worst-case optimality.

#### References:

Ganchovski N.; Traykov A. Modified Anderson-Björck's method for solving non-linear equations in structural mechanics. IOP Conference Series: Materials Science and Engineering 2023, 1276 (1) 012010, IOP Publishing.  
https://iopscience.iop.org/article/10.1088/1757-899X/1276/1/012010/pdf

Ganchovski, N.; Smith, O.; Rackauckas, C.; Tomov, L.; Traykov, A. Improvements to the Modified Anderson–Björck (modAB) Root-Finding Algorithm. Algorithms 2026, 19, 332. 
https://doi.org/10.3390/a19050332


### License

MIT License

### Benchmark results

The modAB algorithm is benchmarked against the available algorithms in Python/SciPy in respect to number of evaluations and execution times:
* `bisect`- Bisection method
* `brentq` - Brent’s method (van Wijngaarden–Dekker–Brent, 1973)
* `brenth` - Brent–Dekker variant (hyperbolic extrapolation variant, 1975)
* `ridder` - Ridder’s method (1979)
* `toms748` - Alefeld–Potra–Shi method (1995 - TOMS Algorithm 748)
* `chandr` - Chandrupatla's method (1997) - `scipy.optimize.elementwise.find_root`
* `cybrentq` - Cython implementation of brentq by Gledis Caushaj
* `RModAB` - Rational Modified Anderson Bjork's method (Ganchovski & Traykov, 2023; improved 2026 by L.Tomov and N.Ganchovski; rational correction and closing step added in November 2026)
* `modAB_ct` - the old version of pymodab 1.0.5 implemented with ctypes

#### Function evaluations

  Func|   bisect|   brentq|   brenth|   ridder|  toms748|   chandr| cybrentq| modAB_ct| <mark>**RModAB**</mark>|
----- | ------: | ------: | ------: | ------: | ------: | ------: | ------: | ------: | ------: |
   SUM|     4883|     2810|     2769|     3425|     3011|     2112|     2810|     1993| <mark>**1842**</mark>| 
   AVG|       48|       28|       27|       34|       30|       21|       28|       20| <mark>**18**</mark>| 
MEDIAN|       49|       13|       12|       16|       14|       12|       13|       13| <mark>**11**</mark>| 
   MIN|        3|        4|        4|        3|        5|        3|        4|        3| <mark>**3**</mark>| 
   MAX|       53|      102|      102|      202|      141|       70|      102|       78| <mark>**56**</mark>| 
FACTOR|   2.651x|   1.526x|   1.503x|   1.859x|   1.651x|   1.147x|   1.526x|   1.082x| <mark>**1.000x**</mark>| 

#### Execution times  (ms per problem, 200 iterations)

  Func|   bisect|   brentq|   brenth|   ridder|  toms748|   chandr| cybrentq| modAB_ct| <mark>**RModAB**</mark>|
----- | ------: | ------: | ------: | ------: | ------: | ------: | ------: | ------: | ------: |
   SUM|  1399.93|   862.00|   840.77|   986.81| 33112.25| 58654.08|   115.15|   172.28| <mark>**85.39**</mark>| 
   AVG|  13.8607|   8.5346|   8.3245|   9.7704| 331.1225| 580.7334|   1.1401|   1.7058| <mark>**0.8454**</mark>| 
MEDIAN|  14.0051|   4.3078|   4.2654|   5.2955| 176.2688| 339.8156|   0.6417|   1.3121| <mark>**0.6249**</mark>| 
   MIN|   1.2119|   1.7921|   1.8417|   1.3900|  22.7836|  69.0940|   0.2199|   0.5370| <mark>**0.1630**</mark>| 
   MAX|  17.1047|  40.4887|  39.0524|  53.7373| 1413.6930| 1990.1064|   5.9775|   4.6637| <mark>**3.1444**</mark>| 
FACTOR|  16.395x|  10.095x|   9.847x|  11.557x| 391.671x| 686.925x|   1.349x|   2.018x| <mark>**1.000x**</mark>| 
#### Notes:  

Last Run on: 22.12.2026  
Intel(R) Core(TM) i7-1065G7 CPU @ 1.30GHz (1.50 GHz) with 16.0 GB RAM  
Windows 11 Home  
Python Version: 3.14.11  
numpy Version: 2.4.6  
scipy Version: 1.18.0  
cybrentq Version: 0.1.5 - by Gledis Caushaj (https://github.com/gledi-ai/cybrentq)  
modAB_ct: pymodab version 1.0.5 from PyPI - the previous implementation with ctypes  
RModAB: pymodab version 1.2.6 - the latest implementation, rational modab (RModAB), as native C extension  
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

  Func|   bisect| illinois|  pegasus| anderson|   ridder|    brent| <mark>**RModAB**</mark>| 
----- | ------: | ------: | ------: | ------: | ------: | ------: | ------: |
   SUM|    11303|     5173|     5749|    10661|     3782|     6326| <mark>**3294**</mark>| 
   AVG|      112|       51|       57|      106|       37|       63| <mark>**33**</mark>| 
MEDIAN|      116|       17|       14|       14|       22|       18| <mark>**12**</mark>| 
   MIN|        3|        3|        3|        3|        4|        4| <mark>**3**</mark>| 
   MAX|      119|      814|      814|      814|      196|      323| <mark>**126**</mark>| 
FACTOR|   3.431x|   1.570x|   1.745x|   3.236x|   1.148x|   1.920x| <mark>**1.000x**</mark>| 
FAILED|        0|       17|       16|       23|       17|        0| <mark>**0**</mark>| 

#### Execution times  (ms per problem, 20 iterations)

  Func|   bisect| illinois|  pegasus| anderson|   ridder|    brent| <mark>**RModAB**</mark>|with gmpy2| 
----- | ------: | ------: | ------: | ------: | ------: | ------: | ------: | ------: |
   SUM|  6038.17|  3362.52|  3723.56|  7900.63|  2418.22|  6669.59| <mark>**2183.18**</mark>|   423.76| 
   AVG|  59.7839|  33.2923|  36.8669|  78.2240|  23.9427|  66.0356| <mark>**21.6157**</mark>|   4.1957| 
MEDIAN|  58.0649|  11.9782|  10.5177|  10.4105|  12.3676|  20.3379| <mark>**12.0194**</mark>|   2.5461| 
   MIN|   0.8836|   1.1538|   1.1422|   1.1313|   0.9810|   2.7593| <mark>**0.8220**</mark>|   0.2879| 
   MAX| 119.7839| 409.0483| 396.2414| 782.6627| 163.2674| 320.3951| <mark>**127.7376**</mark>|  25.9504| 
FACTOR|   2.766x|   1.540x|   1.706x|   3.619x|   1.108x|   3.055x| <mark>**1.000x**</mark>|   0.194x| 

NOTE: Ridders, Illinois, Pegasus and Anderson can exit preliminary without converging to the root following the residual check: `|f(x)| < tol` and thus returning incorrect answer (fail). Taking only the successful solutions, we get the following numbers:

#### Problems all solvers solve (76 of 101, evaluations and ms)

  Func|   bisect| illinois|  pegasus| anderson|   ridder|    brent| <mark>**RModAB**</mark>| 
----- | ------: | ------: | ------: | ------: | ------: | ------: | ------: |
 EVALS|     8682|     2598|     2491|     2669|     2550|     2682| <mark>**1573**</mark>| 
FACTOR|   5.519x|   1.652x|   1.584x|   1.697x|   1.621x|   1.705x| <mark>**1.000x**</mark>| 

  Func|   bisect| illinois|  pegasus| anderson|   ridder|    brent| <mark>**RModAB**</mark>|with gmpy2| 
----- | ------: | ------: | ------: | ------: | ------: | ------: | ------: | ------: |
  TIME|  4719.14|  1772.56|  1699.20|  1931.92|  1646.29|  2826.00| <mark>**1264.73**</mark>|   243.03| 
FACTOR|   3.731x|   1.402x|   1.344x|   1.528x|   1.302x|   2.234x| <mark>**1.000x**</mark>|   0.192x| 

As a solver of `findroot` (the `ModAB` class, driven like the others), instead of through `find_root_mp`, RModAB takes 1981.26 ms on these problems.

#### Notes:  

Last Run on: 23.12.2026  
Intel(R) Core(TM) i7-1065G7 CPU @ 1.30GHz  
Windows 11  
Python Version: 3.14.11  
mpmath Version: 1.5.0a2.dev39+g7783b37e7, backend: gmpy  
Precision: 30 digits, solvers work at 123 bits; tol = eps·2^10, step cap 4·prec + 400 = 812  
RModAB: pymodab 1.2.7 `find_root_mp`, the rational modab (RModAB) with the 4-point rational step, on mpmath  
with gmpy2: the time of RModAB with `ctx=gmpy2`, on the numbers of gmpy2 2.3.2 (MPFR 4.2.2), with f written with the functions of gmpy2; the roots and evaluations are the same
