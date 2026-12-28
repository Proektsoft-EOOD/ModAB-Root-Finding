## PyModAB root-finding library

[![PyPI Downloads](https://static.pepy.tech/personalized-badge/pymodab?period=total&units=INTERNATIONAL_SYSTEM&left_color=BLACK&right_color=GREEN&left_text=downloads)](https://pepy.tech/projects/pymodab)

A fast and robust root-finding library for Python, written in C, using the Rational Modified Anderson-Björck method (RModAB).
It finds the root of a single nonlinear equation `f(x) = 0` within the specified interval `[x1, x2]`.  
Works in Windows, Linux and Mac OS.

### 💾 Installation

```bash
pip install pymodab
```
Download stats: https://pepy.tech/projects/pymodab

### 🛠️ Usage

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

### 🔌API

#### `find_root(f, x1, x2, atol=1e-14, rtol=1e-14, max_iter=200)`

Find the root of `f(x) = 0` within the interval `[x1, x2]`.

**Parameters:**
- `f`: A continuous function of one variable
- `x1`, `x2`: Bracket interval endpoints (must satisfy `f(x1) * f(x2) < 0`)
- `atol`: Absolute tolerance (default: 1e-14)
- `rtol`: Relative tolerance (default: 1e-14)
- `max_iter`: Maximum iterations (default: 200)

**Returns:** The root, or `NaN` if not found.

#### `get_evaluation_count()`

Returns the number of function evaluations from the last root-finding call.

#### `find_root_mp(f, x1, x2, ...)`

The same method in arbitrary precision, on the numbers of [mpmath](https://mpmath.org/) or [gmpy2](https://pypi.org/project/gmpy2/). See [mpmath/README.md](mpmath/README.md).

The complete API is described in the [README of the package](PyModAB/README.md).

### 📕 Algorithm

pymodab uses the Rational Modified Anderson-Björck method (RModAB). It is a bracketing method, which evaluates `f` once per iteration and needs no derivatives:

1. It starts with bisection.
2. When the function is close enough to linear within the bracket, it switches to interpolation. The new point is the root of the rational model `(x - r)/(p·x² + q·x + s)` through the two ends of the bracket and the points dropped last on each side. The end that is retained gets an Anderson-Björck weight, so that it does not get stuck. The step is limited to 0.3-1.7 of the secant step, so it stays inside the bracket.
3. If a new point falls within half the tolerance of an end of the bracket, it is moved inside, to get to the other side of the root and close the bracket.
4. If the bracket lags behind the one that bisection would have reached, and `|f|` does not drop fast enough, it returns to bisection.

Main properties:

* **Simple roots**: the order of convergence is typically 1.870 per function evaluation. It is 1.618 for the secant method and at most 1.839 for the inverse quadratic interpolation in Brent's and Chandrupatla's methods.
* **Flat (multiple) roots**: it recognizes that interpolation does not help and works as bisection.
* **Worst case**: the bracket is halved at least once per 14 evaluations on average, for any continuous function with a sign change.

The full description, with the convergence analysis, is in the [main README](../README.md#-how-it-works).

#### References:

Tomov, L.; Ganchovski, N. Global Convergence and Reliable Stopping in a Safeguarded Modified Anderson–Björck Method. Algorithms 2026, 19, 1067.  
https://doi.org/10.3390/a19121067

Ganchovski, N.; Smith, O.; Rackauckas, C.; Tomov, L.; Traykov, A. Improvements to the Modified Anderson–Björck (modAB) Root-Finding Algorithm. Algorithms 2026, 19, 332.  
https://doi.org/10.3390/a19050332

Ganchovski N.; Traykov A. Modified Anderson-Björck's method for solving non-linear equations in structural mechanics. IOP Conference Series: Materials Science and Engineering 2023, 1276 (1) 012010, IOP Publishing.  
https://iopscience.iop.org/article/10.1088/1757-899X/1276/1/012010/pdf

### 📄 License

MIT License

### ⏱ Benchmark results

RModAB is benchmarked against the available algorithms in Python/SciPy in respect to number of evaluations and execution times:
* `bisect`- Bisection method
* `brentq` - Brent’s method (van Wijngaarden–Dekker–Brent, 1973)
* `brenth` - Brent–Dekker variant (hyperbolic extrapolation variant, 1975)
* `ridder` - Ridder’s method (1979)
* `toms748` - Alefeld–Potra–Shi method (1995 - TOMS Algorithm 748)
* `chandr` - Chandrupatla's method (1997) - `scipy.optimize.elementwise.find_root`
* `cybrentq` - Highly efficient production quality Cython implementation of brentq by Gledis Caushaj
* `RModAB` - Rational Modified Anderson-Björck method, pymodab `find_root`
* `modAB_ct` - the old version of pymodab 1.0.5 implemented with ctypes

#### Function evaluations

  Func|   bisect|   brentq|   brenth|   ridder|  toms748|   chandr| cybrentq| modAB_ct| <mark>**RModAB**</mark>|
----- | ------: | ------: | ------: | ------: | ------: | ------: | ------: | ------: | ------: |
   SUM|     4883|     2811|     2769|     3425|     3015|     2105|     2811|     1987| <mark>**1840**</mark>| 
   AVG|       48|       28|       27|       34|       30|       21|       28|       20| <mark>**18**</mark>| 
MEDIAN|       49|       13|       12|       16|       14|       12|       13|       13| <mark>**11**</mark>| 
   MIN|        3|        4|        4|        3|        5|        3|        4|        3| <mark>**3**</mark>| 
   MAX|       53|      102|      102|      202|      141|       70|      102|       78| <mark>**56**</mark>| 
FACTOR|   2.654x|   1.528x|   1.505x|   1.861x|   1.655x|   1.144x|   1.528x|   1.080x| <mark>**1.000x**</mark>| 


#### Execution times  (ms per problem, 200 iterations)

  Func|   bisect|   brentq|   brenth|   ridder|  toms748|   chandr| cybrentq| modAB_ct| <mark>**RModAB**</mark>|
----- | ------: | ------: | ------: | ------: | ------: | ------: | ------: | ------: | ------: |
   SUM|  1392.20|   842.25|   849.58|   991.28| 29839.80| 55779.40|   113.01|   168.37| <mark>**83.15**</mark>| 
   AVG|  13.7841|   8.3391|   8.4117|   9.8146| 298.3980| 552.2713|   1.1189|   1.6671| <mark>**0.8232**</mark>| 
MEDIAN|  13.8936|   4.3129|   4.1344|   5.3961| 153.9694| 315.4765|   0.6217|   1.2754| <mark>**0.6053**</mark>| 
   MIN|   1.2068|   1.5369|   1.5228|   1.1958|  20.5550|  67.1131|   0.2060|   0.5663| <mark>**0.2090**</mark>| 
   MAX|  21.0633|  30.8362|  40.9354|  55.0810| 1215.4489| 2858.9175|   5.6018|   6.4487| <mark>**2.8912**</mark>| 
FACTOR|  16.744x|  10.130x|  10.218x|  11.922x| 362.471x| 670.856x|   1.359x|   2.025x| <mark>**1.000x**</mark>| 

#### Notes:

Last Run on: 27.12.2026  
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

The complete source code to reproduce the above benchmarks is available in [RootBenchmarkSciPy.py](RootBenchmarkSciPy.py).  
Detailed benchmark results are listed in [BenchmarkResultsSciPy.md](BenchmarkResultsSciPy.md).  
A similar benchmark against the [PyRoot](https://github.com/SimpleArt/pyroot) library is available in [RootBenchmarkPyRoot.py](RootBenchmarkPyRoot.py), with results in [BenchmarkResultsPyRoot.md](BenchmarkResultsPyRoot.md).  
