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
| `cos(x) - x` | mpmath | +5 % | +7 % | +1 % | -34 % |
| `gamma(x) - 3` | mpmath | +6 % | +6 % | -25 % | -52 % |
| `hyp2f1(1/3, 2, 3, x) - 1.2` | mpmath | -10 % | -23 % | -53 % | -68 % |
| `zeta(x) - 2` | mpmath | -23 % | -45 % | -62 % | -63 % |
| `cos(x) - x` | gmpy2 | +15 % | +15 % | -7 % | -38 % |
| `gamma(x) - 3` | gmpy2 | +1 % | -14 % | -41 % | -59 % |
| `erf(x) - 0.5` | gmpy2 | +4 % | -12 % | -44 % | -65 % |
| `zeta(x) - 2` | gmpy2 | -32 % | -53 % | -67 % | -67 % |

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
| 15 | 1526 | 0.070 | 0.018 | 3.8 |
| 30 | 2052 | 0.090 | 0.023 | 4.0 |
| 100 | 4344 | 0.213 | 0.060 | 3.5 |
| 300 | 10395 | 0.517 | 0.155 | 3.3 |
| 1000 | 33520 | 2.029 | 0.962 | 2.1 |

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
4. If the bisection steps show that `f(x)` behaves as `c·(x - r)^m` near the root, it interpolates `sign(f)·|f|^(1/m)` instead of `f`.
5. If the bracket lags behind the one that bisection would have reached, and `|f|` does not drop fast enough, it returns to bisection.

Main properties:

* **Simple roots**: the order of convergence is typically 1.870 per function evaluation. It is 1.618 for the secant method and at most 1.839 for the inverse quadratic interpolation in Brent's and Chandrupatla's methods.
* **Flat (multiple) roots**: it finds the multiplicity `m` from its bisection steps, without other evaluations of `f`, and solves for `sign(f)·|f|^(1/m)`, which has a simple root.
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

  Func|   bisect|   brentq|   brenth|   ridder|  toms748|   chandr| cybrentq| modAB_ct| <mark>**RModAB**</mark>|
----- | ------: | ------: | ------: | ------: | ------: | ------: | ------: | ------: | ------: |
   SUM|     4883|     2811|     2769|     3425|     3015|     2105|     2811|     1987| <mark>**1335**</mark>| 
   AVG|       48|       28|       27|       34|       30|       21|       28|       20| <mark>**13**</mark>| 
MEDIAN|       49|       13|       12|       16|       14|       12|       13|       13| <mark>**10**</mark>| 
   MIN|        3|        4|        4|        3|        5|        3|        4|        3| <mark>**3**</mark>| 
   MAX|       53|      102|      102|      202|      141|       70|      102|       78| <mark>**55**</mark>| 
FACTOR|   3.658x|   2.106x|   2.074x|   2.566x|   2.281x|   1.577x|   2.106x|   1.488x| <mark>**1.000x**</mark>| 

#### Execution times  (ms per problem, 200 iterations)

  Func|   bisect|   brentq|   brenth|   ridder|  toms748|   chandr| cybrentq| modAB_ct| <mark>**RModAB**</mark>|
----- | ------: | ------: | ------: | ------: | ------: | ------: | ------: | ------: | ------: |
   SUM|  1457.31|   870.68|   868.16|  1018.98| 31347.65| 58086.03|   117.82|   172.61| <mark>**65.67**</mark>| 
   AVG|  14.4288|   8.6206|   8.5956|  10.0889| 313.4765| 575.1092|   1.1665|   1.7090| <mark>**0.6502**</mark>| 
MEDIAN|  14.2560|   4.4377|   4.4777|   5.5666| 174.6517| 345.2138|   0.6510|   1.3883| <mark>**0.5851**</mark>| 
   MIN|   1.2012|   1.5832|   1.5664|   1.2263|  19.8396|  69.5508|   0.2061|   0.5496| <mark>**0.1846**</mark>| 
   MAX|  24.2350|  42.1405|  41.1483|  54.5320| 1547.0458| 2538.2001|   6.9424|   5.7984| <mark>**2.5223**</mark>| 
FACTOR|  22.192x|  13.259x|  13.221x|  15.517x| 482.142x| 884.545x|   1.794x|   2.629x| <mark>**1.000x**</mark>| 
#### Notes:  

Last Run on: 30.12.2026  
Intel(R) Core(TM) i7-1065G7 CPU @ 1.30GHz (1.50 GHz) with 16.0 GB RAM  
Windows 11 Home  
Python Version: 3.14.11  
numpy Version: 2.5.5  
scipy Version: 1.18.1  
cybrentq Version: 0.2.1 - by Gledis Caushaj (https://github.com/gledi-ai/cybrentq)  
modAB_ct: pymodab version 1.0.5 from PyPI - the previous implementation with ctypes  
RModAB: pymodab version 1.2.9, with the step for flat roots, as native C extension  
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
   SUM|    11302|     5166|     5750|    10654|     3624|     6330| <mark>**2052**</mark>| 
   AVG|      112|       51|       57|      105|       36|       63| <mark>**20**</mark>| 
MEDIAN|      116|       17|       14|       14|       22|       18| <mark>**12**</mark>| 
   MIN|        3|        3|        3|        3|        4|        4| <mark>**3**</mark>| 
   MAX|      119|      814|      814|      814|      192|      323| <mark>**121**</mark>| 
FACTOR|   5.508x|   2.518x|   2.802x|   5.192x|   1.766x|   3.085x| <mark>**1.000x**</mark>| 
FAILED|        0|       17|       16|       23|       17|        0| <mark>**0**</mark>| 

#### Execution times  (ms per problem, 20 iterations)

  Func|   bisect| illinois|  pegasus| anderson|   ridder|    brent| <mark>**RModAB**</mark>|with gmpy2| 
----- | ------: | ------: | ------: | ------: | ------: | ------: | ------: | ------: |
   SUM|  5924.74|  3243.88|  3633.55|  7569.87|  2245.42|  6602.52| <mark>**1859.76**</mark>|   464.94| 
   AVG|  58.6608|  32.1177|  35.9757|  74.9492|  22.2318|  65.3714| <mark>**18.4135**</mark>|   4.6034| 
MEDIAN|  55.8995|  12.1310|  10.8937|  10.4441|  12.1078|  20.6420| <mark>**12.2163**</mark>|   3.3116| 
   MIN|   0.8511|   1.1025|   1.1219|   1.1213|   0.9606|   2.5697| <mark>**1.2299**</mark>|   0.6052| 
   MAX| 120.3179| 348.5340| 342.4912| 638.7008| 125.5604| 313.4422| <mark>**133.3173**</mark>|  33.4297| 
FACTOR|   3.186x|   1.744x|   1.954x|   4.070x|   1.207x|   3.550x| <mark>**1.000x**</mark>|   0.250x| 

NOTE: Ridders, Illinois, Pegasus and Anderson can exit preliminary without converging to the root following the residual check: `|f(x)| < tol` and thus returning incorrect answer (fail). Taking only the successful solutions, we get the following numbers:

#### Problems all solvers solve (76 of 101, evaluations and ms)

  Func|   bisect| illinois|  pegasus| anderson|   ridder|    brent| <mark>**RModAB**</mark>| 
----- | ------: | ------: | ------: | ------: | ------: | ------: | ------: |
 EVALS|     8681|     2591|     2492|     2662|     2392|     2686| <mark>**1568**</mark>| 
FACTOR|   5.536x|   1.652x|   1.589x|   1.698x|   1.526x|   1.713x| <mark>**1.000x**</mark>| 

  Func|   bisect| illinois|  pegasus| anderson|   ridder|    brent| <mark>**RModAB**</mark>|with gmpy2| 
----- | ------: | ------: | ------: | ------: | ------: | ------: | ------: | ------: |
  TIME|  4664.97|  1743.37|  1661.09|  1892.95|  1491.20|  2803.48| <mark>**1401.09**</mark>|   339.75| 
FACTOR|   3.330x|   1.244x|   1.186x|   1.351x|   1.064x|   2.001x| <mark>**1.000x**</mark>|   0.242x| 

As a solver of `findroot` (the `ModAB` class, driven like the others), instead of through `find_root_mp`, RModAB takes 1523.87 ms on these problems.

#### Notes:  

Last Run on: 30.12.2026  
Intel(R) Core(TM) i7-1065G7 CPU @ 1.30GHz  
Windows 11  
Python Version: 3.14.11  
mpmath Version: 1.5.0a2.dev39+g7783b37e7, backend: gmpy  
Precision: 30 digits, solvers work at 123 bits; tol = eps·2^10, step cap 4·prec + 400 = 812  
RModAB: `find_root_mp` of pymodab version 1.2.9, with the step for flat roots, on mpmath  
with gmpy2: the time of RModAB with `ctx=gmpy2`, on the numbers of gmpy2 2.3.2 (MPFR 4.2.2), with f written with the functions of gmpy2; the roots and evaluations are the same
