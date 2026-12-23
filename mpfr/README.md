## Rational ModAB with MPFR

The rational Modified Anderson-Björck method (RModAB, `C#/Root/Solvers/RModAB.cs`, with the 4-point rational step) in C, in arbitrary precision with [MPFR](https://www.mpfr.org/).

It is a port of the mpmath version, [Python/mpmath/modab_rational.py](../Python/mpmath/modab_rational.py), not of the double-precision C code. It does every operation of the solver in the same order and with the same rounding (to nearest, ties to even) as mpmath. On the 101 test problems it gives **the same roots, bit for bit, and the same number of evaluations** as mpmath at 15, 30, 100, 300, 1000 and 3000 digits. As in the mpmath version, the guards that the C and C# code need only because of the range of doubles (scaling by 1/y2 and 1/w, the overflow-safe secant and switching test) are left out, since MPFR's exponent range is practically unbounded. The rounding guards are kept: clamps to the bracket, reuse of endpoint residuals, the closing step.

### 🛠️ Usage

```c
#include "modab_mpfr.h"

/* y = cos(x) - x */
static void f(mpfr_ptr y, mpfr_srcptr x, void *data) {
    mpfr_cos(y, x, MPFR_RNDN);
    mpfr_sub(y, y, x, MPFR_RNDN);
}

mpfr_t root, a, b;
long n;
mpfr_init2(root, modab_mpfr_dps_to_prec(50));   /* 50 digits = 170 bits */
mpfr_init_set_ui(a, 0, MPFR_RNDN);
mpfr_init_set_ui(b, 1, MPFR_RNDN);
int status = modab_mpfr_find_root(root, f, NULL, a, b, NULL, 0, &n);
/* root = 0.73908513321516064165531208767387340401341175890076, n = 10 */
```

```c
int modab_mpfr_find_root(mpfr_ptr root, modab_mpfr_func f, void *data,
                         mpfr_srcptr a, mpfr_srcptr b, mpfr_srcptr tol,
                         long maxsteps, long *evaluations);
```

| Argument | |
|---|---|
| `root` | Receives the root, rounded to its own precision. The solver works with 20 more bits (`MODAB_MPFR_GUARD_BITS`), as `mpmath.findroot` does. |
| `f`, `data` | `void f(mpfr_ptr y, mpfr_srcptr x, void *data)` sets y = f(x); `data` is passed through. `x` and `y` have the working precision. |
| `a`, `b` | The bracket, in either order. f(a) and f(b) must have opposite signs, or one of them must be 0. |
| `tol` | Stop when the bracket is narrower than tol·max(1, \|x\|). `NULL`: 2^(11 − working precision), the default of `mpmath.findroot`, about 9 bits beyond the precision of the root. |
| `maxsteps` | ≤ 0: max(200, 2·wprec + log2(b − a)), enough for bisection alone. |
| `evaluations` | If not `NULL`, receives the number of calls to f. |

It returns `MODAB_MPFR_OK` (converged, or f(x) = 0 found) or `MODAB_MPFR_MAXSTEPS` (root = the last point). On an error it returns `MODAB_MPFR_NO_SIGN_CHANGE` or `MODAB_MPFR_NAN` (f returned NaN) and sets root to NaN. The function keeps no global state, so it is reentrant. It does not change MPFR's exponent range.

### 🔨 Build

You need a C compiler, GMP and MPFR:

* **Windows**: [MSYS2](https://www.msys2.org/) (`winget install MSYS2.MSYS2`). In its UCRT64 shell:
  `pacman -S mingw-w64-ucrt-x86_64-gcc mingw-w64-ucrt-x86_64-mpfr make diffutils`
  (and `mingw-w64-ucrt-x86_64-python-mpmath` for `make compare`)
* **Linux**: `apt install gcc make libmpfr-dev`
* **macOS**: `brew install mpfr`

```
make              # bin/libmodab_mpfr.a, bin/modab_mpfr_test, bin/edge_test, bin/example
make test         # edge cases, then the 101 problems at 30 digits
make compare DPS=100   # compare with mpmath, problem by problem
make compare DPS=100 SOLVER=brent   # the same for a Brent solver (brent or mpbrent)
```

To use the solver elsewhere, compile `src/modab_mpfr.c` with your code, with `include/` on the include path, and link with `-lmpfr -lgmp`.

### 🧪 Tests

* [test/problems.c](test/problems.c): the 101 problems of [Python/mpmath/ModAB_test.py](../Python/mpmath/ModAB_test.py) in MPFR. Each one does the operations of its Python lambda in the same order. Constants written as `mpf('0.1')` are parsed from decimal strings, and float constants are the exact doubles. The four problems that call `math.ceil(float(x))` or `math.floor` convert x the way mpmath's `float()` does: first to 53 bits, then to a double. That rounds a second time in the subnormal range, and it matters at 1000 digits.
* `modab_mpfr_test [dps] [-x] [-s solver] [-m maxsteps]` solves all problems and grades each root at the working precision. **ok** means f changes sign within one unit in the last bit of the returned precision. **weak** means within half of the working digits. **fail** means anything else. `-x` prints the exact roots, so the output can be compared with [test/reference.py](test/reference.py), which runs the mpmath version. `-s brent` or `-s mpbrent` runs one of the Brent solvers below instead of RModAB, and `-m` sets the step limit.
* `edge_test`: the return codes (no sign change, NaN at an endpoint or inside), a reversed bracket, f(a) = 0, `maxsteps`, a user `tol`, a bracket of ±1e300, and roots with 2 and 100,000 bits.

#### Results on the 101 problems (MPFR 4.2.2, gcc 16.2, mpmath 1.4.1 with gmpy2 2.3.2, Python 3.14)

| Digits | Evaluations | ok / weak / fail | Same as mpmath | Time C/MPFR, s | Time mpmath, s |
|---:|---:|:---:|:---:|---:|---:|
| 15 | 2218 | 101 / 0 / 0 | yes | 0.004 | 0.092 |
| 30 | 3294 | 101 / 0 / 0 | yes | 0.006 | 0.131 |
| 100 | 8031 | 101 / 0 / 0 | yes | 0.023 | 0.303 |
| 300 | 21204 | 101 / 0 / 0 | yes | 0.126 | 0.828 |
| 1000 | 70111 | 101 / 0 / 0 | yes | 1.87 | 4.85 |
| 3000 | 206734 | 101 / 0 / 0 | yes | 34.9 | 49.2 |

"Same as mpmath" means every root is bit-identical and every problem takes the same number of evaluations as `find_root_mp` of [modab_rational.py](../Python/mpmath/modab_rational.py). The times are wall time, best of three or more runs, and include evaluating f; they vary by a few percent between sessions. mpmath's time is `find_root_mp` on the same problems. As the precision grows, the elementary functions in f take most of the time. MPFR rounds them correctly, which costs more than mpmath's versions. These evaluation counts are totals over all 101 problems; the tables in [Python/mpmath/README.md](../Python/mpmath/README.md) count only the problems that every solver solves.

#### Brent's method for comparison

MPFR has no root finder, and there seems to be no C library with Brent's method for MPFR. The closest are `unirootR` of the R package Rmpfr (Brent's zeroin, written in R, for MPFR numbers), `Brent()` of Julia's Roots.jl with `BigFloat` (which is MPFR), and Boost.Math with `mpfr_float`, which has TOMS 748 but not Brent's method for roots. So [test/brent_mpfr.c](test/brent_mpfr.c) has two Brent solvers, for testing only. They have the interface and the conventions of `modab_mpfr_find_root` (working precision, tol, step limit, return codes):

* `brent_mpfr_find_root`: Brent's own algorithm (zeroin, 1971/1973), translated from [C#/Root/Solvers/Brent.cs](../C%23/Root/Solvers/Brent.cs). Its tolerance (aTol + rTol·|b|)/2 is replaced by tol·max(1, |b|)/2, so it stops on the same bracket width as RModAB.
* `brent_mpfr_mpmath`: the `Brent` class of mpmath's development version (`mpmath.calculus.optimization` on GitHub; the textbook variant with `mflag`), driven as `findroot` drives it.

[test/brent_reference.py](test/brent_reference.py) runs both in mpmath (with a copy of mpmath's class, since released versions such as 1.3.0 do not have it). Both C versions give the same roots and evaluations as the Python ones at 15, 30, 100 and 300 digits. Without a step limit, the totals of `brent_mpfr_mpmath` are also the ones in [Python/mpmath/Benchmark-all-solvers.md](../Python/mpmath/Benchmark-all-solvers.md).

Evaluations on the 101 problems with no step limit (`-m 1000000`), and the ratio to RModAB:

| Digits | RModAB | Brent (zeroin) | mpmath's Brent |
|---:|---:|---:|---:|
| 15 | 2218 | 3903 (1.76×) | 4010 (1.81×) ¹ |
| 30 | 3294 | 6268 (1.90×) | 6326 (1.92×) ¹ |
| 100 | 8031 | 17154 (2.14×) | 16677 (2.08×) |
| 300 | 21204 | 47898 (2.26×) | 49377 (2.33×) |
| 1000 | 70111 | 155287 (2.21×) | 157429 (2.25×) |

¹ mpmath's Brent fails f27 at 15 and 30 digits, in Python as well. That function expands (P − 3)⁴ in powers, so it rounds to exactly 0 near the root. At 15 digits a step divides by zero; at 30 digits it stops at a point where f is 0 by cancellation, and after rounding to 30 digits f does not change sign there.

Most of the gap comes from the 11 problems with triple roots (f24–f26, f28, f43–f45, f72–f74, f83). On them, Brent's zeroin takes 2.9–3.2 times as many evaluations as RModAB, and mpmath's Brent 2.2–2.4 times. On the other 90 problems the ratio is 1.31–1.37 for zeroin and 1.8–2.2 for mpmath's Brent. With the default step limit, which is enough for RModAB and for bisection, both Brent solvers stop early on the triple roots (graded **weak**). Their times, with no step limit, are about 1.9 times RModAB's at 30 digits and 3 times at 1000 (zeroin: 0.012 s and 5.5 s; RModAB: 0.006 s and 1.9 s).

A side-by-side comparison at 1000 digits, with the evaluations and the measured order of convergence of both methods on every problem, is in [comparison/RModAB-vs-Brent-1000.md](comparison/RModAB-vs-Brent-1000.md), and the convergence charts of every problem are in [comparison/RModAB-vs-Brent-1000.pdf](comparison/RModAB-vs-Brent-1000.pdf). `make report DPS=1000` regenerates the table and the `.tex` ([comparison/trace.c](comparison/trace.c) records the points, [comparison/make_report.py](comparison/make_report.py) writes the files). Build the PDF with a LaTeX engine that has fontspec, such as Tectonic.

### ⏱ Performance

Time split on the 101 problems (high-resolution timer around each call of f, best of many runs):

| Digits | In f | In the solver | Solver per evaluation |
|---:|---:|---:|---:|
| 15 | 61 % | 39 % | 0.52 µs |
| 30 | 67 % | 33 % | 0.51 µs |
| 100 | 67 % | 33 % | 0.87 µs |
| 300 | 76 % | 24 % | 1.40 µs |
| 1000 | 82 % | 18 % | 4.8 µs |

The solver avoids work that does not change any rounded result: residuals of opposite signs give |y1| + |y2| = |y1 − y2| (rounding to nearest is symmetric), so the secant weight takes two operations; comparisons with |y| use `mpfr_cmpabs` instead of copies; the curvature test compares the two terms of each difference, since only its sign is used; products with powers of 2 (the margin and the default tol) are exponent shifts; when the bracket shrinks, no number is copied, only the pointers to the points and residuals move; and the solver's numbers are allocated in one block (MPFR's custom interface). Together these took 15–18 % off the solver's time at 15–100 digits and 5 % at 1000, with the same results as before, bit for bit. That was measured when the points still moved by `mpfr_swap` and the scaled residuals were copied. Moving only pointers takes another 2 % off the solver's time at 15 and 30 digits, 1 % at 100 and 300, and nothing measurable at 1000.

The remaining time is mostly in f, so f is where to look next. A cheaper f, or evaluating f at lower precision while the bracket is still wide, would save more. The second idea would change the results, so they would no longer match mpmath.
