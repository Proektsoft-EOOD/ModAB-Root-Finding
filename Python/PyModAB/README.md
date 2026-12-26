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

##### Varying precision of `f`

From 51 digits up, `f` is evaluated at a lower precision while the bracket is still wide, since only a part of the bits of x and f(x) matter then. The solver sets the precision of the context (`mpmath.mp.prec`, or that of the current gmpy2 context) before each call to `f` and restores it after the call. The functions of both libraries follow the context, so `f` needs no change. At the end, the signs of `f` at both ends of the bracket are confirmed at the working precision. If one was wrong, the search is repeated with all evaluations at the working precision.

Change of the time to find a root, with the same number of evaluations:

| f | Library | 60 digits | 100 digits | 300 digits | 1000 digits |
|---|---|---:|---:|---:|---:|
| `cos(x) - x` | mpmath | +7 % | +7 % | +1 % | -36 % |
| `gamma(x) - 3` | mpmath | +7 % | +6 % | -27 % | -56 % |
| `hyp2f1(1/3, 2, 3, x) - 1.2` | mpmath | -12 % | -25 % | -56 % | -72 % |
| `zeta(x) - 2` | mpmath | -24 % | -38 % | -64 % | -74 % |
| `cos(x) - x` | gmpy2 | +19 % | +13 % | -10 % | -42 % |
| `gamma(x) - 3` | gmpy2 | -1 % | -15 % | -44 % | -63 % |
| `erf(x) - 0.5` | gmpy2 | +4 % | -12 % | -46 % | -67 % |
| `zeta(x) - 2` | gmpy2 | -34 % | -49 % | -69 % | -76 % |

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
| 15 | 2212 | 0.075 | 0.018 | 4.2 |
| 30 | 3294 | 0.107 | 0.024 | 4.4 |
| 100 | 8051 | 0.295 | 0.079 | 3.7 |
| 300 | 21214 | 0.790 | 0.251 | 3.1 |
| 1000 | 69228 | 4.122 | 2.200 | 1.9 |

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
4. If the bracket lags behind the one that bisection would have reached, and `|f|` does not drop fast enough, it returns to bisection.

Main properties:

* **Simple roots**: the order of convergence is typically 1.870 per function evaluation. It is 1.618 for the secant method and at most 1.839 for the inverse quadratic interpolation in Brent's and Chandrupatla's methods.
* **Flat (multiple) roots**: it recognizes that interpolation does not help and works as bisection.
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
   SUM|     4883|     2810|     2769|     3425|     3011|     2112|     2810|     1993| <mark>**1846**</mark>| 
   AVG|       48|       28|       27|       34|       30|       21|       28|       20| <mark>**18**</mark>| 
MEDIAN|       49|       13|       12|       16|       14|       12|       13|       13| <mark>**11**</mark>| 
   MIN|        3|        4|        4|        3|        5|        3|        4|        3| <mark>**3**</mark>| 
   MAX|       53|      102|      102|      202|      141|       70|      102|       78| <mark>**56**</mark>| 
FACTOR|   2.645x|   1.522x|   1.500x|   1.855x|   1.647x|   1.144x|   1.522x|   1.080x| <mark>**1.000x**</mark>| 

#### Execution times  (ms per problem, 200 iterations)

  Func|   bisect|   brentq|   brenth|   ridder|  toms748|   chandr| cybrentq| modAB_ct| <mark>**RModAB**</mark>|
----- | ------: | ------: | ------: | ------: | ------: | ------: | ------: | ------: | ------: |
   SUM|  1345.74|   825.15|   825.98|   977.47| 29421.88| 54810.63|   110.24|   163.30| <mark>**81.60**</mark>| 
   AVG|  13.3242|   8.1698|   8.1780|   9.6779| 294.2188| 542.6795|   1.0915|   1.6168| <mark>**0.8079**</mark>| 
MEDIAN|  13.5056|   4.1663|   4.2495|   5.1974| 153.5540| 317.2379|   0.5890|   1.2807| <mark>**0.5804**</mark>| 
   MIN|   1.1896|   1.5345|   1.4950|   1.1394|  19.6402|  67.1637|   0.2018|   0.5486| <mark>**0.1679**</mark>| 
   MAX|  16.6299|  41.8064|  40.1921|  54.0489| 1218.8207| 1831.9091|   5.4726|   4.4280| <mark>**3.0720**</mark>| 
FACTOR|  16.493x|  10.113x|  10.123x|  11.979x| 364.184x| 671.729x|   1.351x|   2.001x| <mark>**1.000x**</mark>| 
#### Notes:  

Last Run on: 25.12.2026  
Intel(R) Core(TM) i7-1065G7 CPU @ 1.30GHz (1.50 GHz) with 16.0 GB RAM  
Windows 11 Home  
Python Version: 3.14.11  
numpy Version: 2.5.5  
scipy Version: 1.18.1  
cybrentq Version: 0.2.1 - by Gledis Caushaj (https://github.com/gledi-ai/cybrentq)  
modAB_ct: pymodab version 1.0.5 from PyPI - the previous implementation with ctypes  
RModAB: pymodab version 1.2.8, with the simplified rational modab (RModAB), as native C extension  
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
   SUM|  5880.59|  3232.05|  3603.89|  7471.78|  2325.79|  6508.28| <mark>**2187.03**</mark>|   496.60| 
   AVG|  58.2237|  32.0005|  35.6821|  73.9780|  23.0276|  64.4384| <mark>**21.6537**</mark>|   4.9169| 
MEDIAN|  56.5973|  11.8340|  10.6442|  10.3688|  12.3991|  20.0247| <mark>**12.1335**</mark>|   2.9703| 
   MIN|   0.9469|   1.0675|   1.0542|   1.0589|   1.1847|   2.6749| <mark>**1.0847**</mark>|   0.4769| 
   MAX| 119.7312| 350.5675| 329.2945| 637.7016| 157.6847| 309.7812| <mark>**124.9582**</mark>|  28.5490| 
FACTOR|   2.689x|   1.478x|   1.648x|   3.416x|   1.063x|   2.976x| <mark>**1.000x**</mark>|   0.227x| 

NOTE: Ridders, Illinois, Pegasus and Anderson can exit preliminary without converging to the root following the residual check: `|f(x)| < tol` and thus returning incorrect answer (fail). Taking only the successful solutions, we get the following numbers:

#### Problems all solvers solve (76 of 101, evaluations and ms)

  Func|   bisect| illinois|  pegasus| anderson|   ridder|    brent| <mark>**RModAB**</mark>| 
----- | ------: | ------: | ------: | ------: | ------: | ------: | ------: |
 EVALS|     8682|     2598|     2491|     2669|     2550|     2682| <mark>**1577**</mark>| 
FACTOR|   5.505x|   1.647x|   1.580x|   1.692x|   1.617x|   1.701x| <mark>**1.000x**</mark>| 

  Func|   bisect| illinois|  pegasus| anderson|   ridder|    brent| <mark>**RModAB**</mark>|with gmpy2| 
----- | ------: | ------: | ------: | ------: | ------: | ------: | ------: | ------: |
  TIME|  4636.27|  1780.69|  1709.61|  1928.90|  1610.65|  2773.84| <mark>**1284.98**</mark>|   284.09| 
FACTOR|   3.608x|   1.386x|   1.330x|   1.501x|   1.253x|   2.159x| <mark>**1.000x**</mark>|   0.221x| 

As a solver of `findroot` (the `ModAB` class, driven like the others), instead of through `find_root_mp`, RModAB takes 1420.71 ms on these problems.

#### Notes:  

Last Run on: 25.12.2026  
Intel(R) Core(TM) i7-1065G7 CPU @ 1.30GHz  
Windows 11  
Python Version: 3.14.11  
mpmath Version: 1.5.0a2.dev39+g7783b37e7, backend: gmpy  
Precision: 30 digits, solvers work at 123 bits; tol = eps·2^10, step cap 4·prec + 400 = 812  
RModAB: `find_root_mp` of pymodab version 1.2.8, with the simplified rational modab (RModAB), on mpmath  
with gmpy2: the time of RModAB with `ctx=gmpy2`, on the numbers of gmpy2 2.3.2 (MPFR 4.2.2), with f written with the functions of gmpy2; the roots and evaluations are the same
