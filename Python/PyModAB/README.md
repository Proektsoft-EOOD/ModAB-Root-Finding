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

The same rational ModAB in arbitrary precision, written in Python on top of [mpmath](https://mpmath.org/). It is the solver proposed for `mpmath.findroot(..., solver='modAB')`. mpmath is needed only for this function:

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
- `f`: A function of one variable. It is called with mpmath numbers, so use the functions of mpmath in it (`mpmath.cos`, ...).
- `x1`, `x2`: Bracket interval endpoints (must satisfy `f(x1) * f(x2) < 0`); strings such as `'0.1'` are converted exactly.
- `tol`: The bracket width at which the search stops, relative to `max(1, |x|)`. The default, `eps * 2**10` at the working precision plus 20 bits as in `mpmath.findroot`, gives the root to about 9 bits beyond the working precision.
- `maxsteps`: Maximum number of steps (default: `max(200, 2*prec + log2(x2 - x1))`, enough for bisection alone).
- `dps`: Decimal digits to work with (default: `mpmath.mp.dps`). The root keeps all of them; print it with `mpmath.nstr(x, dps)`, since mpmath shows numbers at `mp.dps`.
- `ctx`: The mpmath context: `mpmath.mp` (default), or `mpmath.fp` for Python floats.

**Returns:** The root as an `mpf`. Unlike `find_root`, it raises `ValueError` if `f(x1)` and `f(x2)` have the same sign or `f` returns `NaN`, as mpmath does. Exceptions raised by `f` are propagated.

With `mpmath.mp` (the default), `find_root_mp` runs the steps of `ModAB` directly on mpmath's raw numbers, with the same operations and rounding, so it gives the same points, root and evaluation count with 1.6-1.9x less time spent in the solver (1.35-1.7x less in total on the 101 test problems up to 300 digits). Residuals that `f` returns as `int` or `float` are converted to `mpf` exactly. Installing [gmpy2](https://pypi.org/project/gmpy2/) makes mpmath itself faster, both in `f` and in the solver: on the same problems, 1.4-1.7x faster in total up to 300 digits, and 3.5x at 1000 digits.

#### `get_evaluation_count_mp()`

Returns the number of function evaluations from the last `find_root_mp` call.

#### `ModAB`

The solver class itself, for mpmath's own `findroot`: `mpmath.findroot(f, (x1, x2), solver=pymodab.ModAB)`. `findroot` then also checks the residual at the end (`verify=True`) and returns the root at its raised working precision.

### Version history

Version 1.2.5 adds `find_root_mp`, the same rational ModAB in arbitrary precision on top of [mpmath](https://mpmath.org/) (install with `pip install pymodab[mpmath]`), with `get_evaluation_count_mp` and the `ModAB` class for `mpmath.findroot`. With mpmath's `mp` context it does the steps on mpmath's raw numbers, with the same roots and evaluations as the class and 1.6-1.9x less time in the solver. On the 101 test problems at 30 digits it needs the fewest evaluations and the least time of the bracketing solvers of mpmath, and fails on none (see *Benchmark results: mpmath*). mpmath is imported only when `find_root_mp` is called, so pymodab still has no dependencies; the C library and `find_root` are unchanged.

Earlier versions:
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

  Func|   bisect|   brentq|   brenth|   ridder|   chandr| cybrentq| modAB_ct| <mark>**RModAB**</mark>|
----- | ------: | ------: | ------: | ------: | ------: | ------: | ------: | ------: |
   SUM|     4883|     2810|     2769|     3425|     2112|     2810|     1993| <mark>**1842**</mark>| 
   AVG|       48|       28|       27|       34|       21|       28|       20| <mark>**18**</mark>| 
MEDIAN|       49|       13|       12|       16|       12|       13|       13| <mark>**11**</mark>| 
   MIN|        3|        4|        4|        3|        3|        4|        3| <mark>**3**</mark>| 
   MAX|       53|      102|      102|      202|       70|      102|       78| <mark>**56**</mark>| 
FACTOR|   2.651x|   1.526x|   1.503x|   1.859x|   1.147x|   1.526x|   1.082x| <mark>**1.000x**</mark>| 

#### Execution times  (ms per problem, 200 iterations)

  Func|   bisect|   brentq|   brenth|   ridder|   chandr| cybrentq| modAB_ct| <mark>**RModAB**</mark>|
----- | ------: | ------: | ------: | ------: | ------: | ------: | ------: | ------: |
   SUM|  1303.85|   791.93|   772.24|   923.24| 53644.78|   110.69|   166.43| <mark>**80.17**</mark>| 
   AVG|  12.9094|   7.8409|   7.6459|   9.1410| 531.1364|   1.0960|   1.6478| <mark>**0.7937**</mark>| 
MEDIAN|  13.1224|   4.0630|   4.0778|   5.0796| 306.8648|   0.6165|   1.2839| <mark>**0.6142**</mark>| 
   MIN|   1.4222|   1.5422|   1.8839|   1.4045|  66.5092|   0.2350|   0.5485| <mark>**0.1640**</mark>| 
   MAX|  15.9013|  29.5304|  29.3203|  51.3805|1828.4041|   5.8780|   4.4759| <mark>**2.7698**</mark>| 
FACTOR|  16.264x|   9.879x|   9.633x|  11.516x| 669.163x|   1.381x|   2.076x| <mark>**1.000x**</mark>| 
#### Notes:  

Last Run on: 12.12.2026  
Intel(R) Core(TM) i7-1065G7 CPU @ 1.30GHz (1.50 GHz) with 16.0 GB RAM  
Windows 11 Home  
Python Version: 3.14.7  
numpy Version: 2.4.6  
scipy Version: 1.18.0  
cybrentq Version: 0.1.5 - by Gledis Caushaj (https://github.com/gledi-ai/cybrentq)  
modAB_ct: pymodab version 1.0.5 from PyPI - the previous implementation with ctypes  
RModAB: pymodab version 1.2.4 - the latest implementation, rational modab (RModAB), as native C extension  

### Benchmark results: mpmath

`find_root_mp` is benchmarked against the bracketing solvers of [mpmath](https://mpmath.org/) at 30 digits on the same 101 problems, in respect to number of evaluations, execution times and reliability:
* `bisect` - Bisection method
* `illinois` - Illinois method (Dowell & Jarratt, 1971)
* `pegasus` - Pegasus method (Dowell & Jarratt, 1972)
* `anderson` - Anderson-Björck method (1973)
* `ridder` - Ridder’s method (1979)
* `brent` - Brent’s method (1973)
* `modAB` - Modified Anderson-Björck method (Ganchovski & Traykov, 2023)
* `RModAB` - Rational Modified Anderson-Björck method, pymodab `find_root_mp`

All solvers are driven as `mpmath.findroot` drives them (precision + 20 bits, tol = eps·2^10), with the same step cap for all instead of each solver's maxsteps. Illinois, Pegasus, Anderson and Ridder stop when |f(x)| < tol, the others when the bracket is below tol, so every root is checked the same way: a run is **failed** unless f changes sign within 4·tol·max(1, |x|) of the returned root. Failed runs usually stop early, with few evaluations, which favours those solvers in the other rows, so the last table compares the solvers only on the 76 problems that all of them solve. Full results: [BenchmarkResultsMpmath.md](https://github.com/Proektsoft-EOOD/ModAB-Root-Finding/blob/main/Python/BenchmarkResultsMpmath.md), made with [RootBenchmarkMpmath.py](https://github.com/Proektsoft-EOOD/ModAB-Root-Finding/blob/main/Python/RootBenchmarkMpmath.py).

#### Function evaluations (30 digits)

  Func|   bisect| illinois|  pegasus| anderson|   ridder|    brent|    modAB| <mark>**RModAB**</mark>|
----- | ------: | ------: | ------: | ------: | ------: | ------: | ------: | ------: |
   SUM|    11303|     5173|     5749|    10661|     3782|     6326|     3487| <mark>**3294**</mark>| 
   AVG|      112|       51|       57|      106|       37|       63|       35| <mark>**33**</mark>| 
MEDIAN|      116|       17|       14|       14|       22|       18|       14| <mark>**12**</mark>| 
   MIN|        3|        3|        3|        3|        4|        4|        3| <mark>**3**</mark>| 
   MAX|      119|      814|      814|      814|      196|      323|      171| <mark>**126**</mark>| 
FACTOR|   3.431x|   1.570x|   1.745x|   3.236x|   1.148x|   1.920x|   1.059x| <mark>**1.000x**</mark>| 
FAILED|        0|       17|       16|       23|       17|        0|        0| <mark>**0**</mark>| 

#### Execution times  (ms per problem, 20 iterations)

  Func|   bisect| illinois|  pegasus| anderson|   ridder|    brent|    modAB| <mark>**RModAB**</mark>|
----- | ------: | ------: | ------: | ------: | ------: | ------: | ------: | ------: |
   SUM|  6268.33|  3370.69|  3808.80|  7671.28|  2427.93|  6975.74|  2663.92| <mark>**2202.30**</mark>| 
   AVG|  62.0627|  33.3731|  37.7109|  75.9533|  24.0389|  69.0667|  26.3754| <mark>**21.8049**</mark>| 
MEDIAN|  59.5718|  12.9980|  11.1721|  10.9620|  13.0261|  20.4394|  12.1946| <mark>**13.3457**</mark>| 
   MIN|   0.8752|   1.3177|   1.2733|   1.1121|   0.9458|   2.8830|   1.5231| <mark>**0.9571**</mark>| 
   MAX| 172.6574| 359.0475| 343.6721| 632.4396| 159.2978| 403.4290| 135.6736| <mark>**121.2216**</mark>| 
FACTOR|   2.846x|   1.531x|   1.729x|   3.483x|   1.102x|   3.167x|   1.210x| <mark>**1.000x**</mark>| 

NOTE: Ridders, Illinois, Pegasus and Anderson can exit preliminary without converging to the root following the residual check: `|f(x)| < tol` and thus returning incorrect answer (fail). Taking only the successful solutions, we get the following numbers:

#### Problems all solvers solve (76 of 101, evaluations and ms)

  Func|   bisect| illinois|  pegasus| anderson|   ridder|    brent|    modAB| <mark>**RModAB**</mark>|
----- | ------: | ------: | ------: | ------: | ------: | ------: | ------: | ------: |
 EVALS|     8682|     2598|     2491|     2669|     2550|     2682|     1679| <mark>**1573**</mark>| 
FACTOR|   5.519x|   1.652x|   1.584x|   1.697x|   1.621x|   1.705x|   1.067x| <mark>**1.000x**</mark>| 
  TIME|  4983.67|  1853.53|  1785.61|  2018.50|  1691.85|  2932.80|  1356.28| <mark>**1300.82**</mark>| 
FACTOR|   3.831x|   1.425x|   1.373x|   1.552x|   1.301x|   2.255x|   1.043x| <mark>**1.000x**</mark>| 

#### Notes:  

Last Run on: 17.12.2026  
Intel(R) Core(TM) i7-1065G7 CPU @ 1.30GHz  
Windows 11  
Python Version: 3.14.7  
mpmath Version: 1.5.0a2.dev39+g7783b37e7, backend: gmpy  
Precision: 30 digits, solvers work at 123 bits; tol = eps·2^10, step cap 4·prec + 400 = 812  
modAB: ModAB of mpmath master (da32e879), the Modified Anderson-Björck method before the rational step  
RModAB: pymodab 1.2.5 `find_root_mp`, the rational modab (RModAB) with the 4-point rational step, on mpmath  
