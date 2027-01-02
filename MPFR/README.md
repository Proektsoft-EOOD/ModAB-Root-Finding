## Rational ModAB with MPFR

The rational Modified Anderson-Björck method (RModAB, with the 4-point rational step) in C, in arbitrary precision with [MPFR](https://www.mpfr.org/). The method and its convergence are described in the [main README](../README.md#-how-it-works). Its order is typically 1.870 per evaluation, so at a simple root, 1000 digits take only about 6 evaluations more than 15 digits.

It is a port of [C#/Root/Solvers/RModAB.cs](../C%23/Root/Solvers/RModAB.cs) and [C/src/ModAB.c](../C/src/ModAB.c), with the same helpers and the same order of operations. Their steps for [flat roots](../README.md#flat-roots) and [steep roots](../README.md#steep-roots) are different here, as described below. The code that C and C# need only because of the range of doubles (the scaled secant for subnormal or infinite differences of the residuals, the cap of the threshold) is left out, since MPFR's exponent range is practically unbounded.

**Incremental precision of f.** While the bracket is still wide, only a part of the bits of x and f(x) matter. So for roots of 172 bits (about 51 digits) or more, f is evaluated at a lower precision, from 128 bits, which is raised as the residuals become smaller. The bits needed are only an estimate, so the result is checked: a residual that is too small for its precision is evaluated again, and at the end the signs of f at both ends of the bracket are confirmed at the working precision. If one was wrong, the search is repeated with all evaluations at the working precision. So the result is always a sign change of f at the working precision. At 1000 digits, it is the same in every bit as with a fixed precision on 96 of the 101 problems. On f78, f79 and f101, the two differ by less than the tolerance. On f29 and f75, f(x) rounds to exactly 0 in a small interval around the root, and the search ends at the first such point. This takes about 40 % of the total time off at 1000 digits (see [Performance](#-performance)). **f must calculate with the precision of `y`** to gain from it.

For roots below 172 bits, f always has the working precision. With a working precision of 53 bits and the same stopping rule, it is evaluated at **the same points, bit for bit,** as in the C version with doubles, until one of the two finds a flat or a steep root. From there on the points differ, since `m` is calculated more exactly here.

The mpmath version, [Python/mpmath/code/modab_rational.py](../Python/mpmath/code/modab_rational.py), is a port of this one, for the numbers of mpmath and of gmpy2, also with an incremental precision of f. It evaluates f at the same points and precisions and finds the same roots, to the last bit. The only exception on the 101 test problems is f78 at 1000 digits and more. It calls `float(x)` near 2^-1074, where mpmath 1.4 rounds twice, and so do the test functions here, but the development version of mpmath and gmpy2 round once.

**Flat roots.** At a root of multiplicity m, the solver finds m from its bisection steps and solves for sign(f)·|f|^(1/m), as in C. At 1000 digits, the 11 problems with triple roots take 9–18 evaluations each, while bisection alone takes about 3340. The differences from C are:

* The ratios of the residuals are too large for doubles, so m is fitted from their logarithms. The fit is exact to nearly all digits of a double, with two steps of Halley's method, and the number of fits is not limited.
* m is rounded to an odd integer if it is within 10 % of it. Each time this turns out wrong, the 10 % are halved. Otherwise, m is rounded to a multiple of 1, 1/2 or 1/3, if the last two fits allow it. Then |f|^(1/m) is calculated with integer powers and roots, from the exact m.
* For any other m, a double has too few digits to make |f|^(1/m) really linear, so the steps win only a limited number of digits each. After as many steps as the limit of fast steps below, the method returns to bisection and fits m again, closer to the root.
* After an interpolation with a wrong or inexact m, all points can be on one side of the root. So the next point is taken past the root, at twice the secant step, to bring the other end of the bracket close.

This does not help if f behaves differently on the two sides of the root, as in f101. There, the method mostly bisects.

**Steep roots.** At a root with m < 1, like that of ∛x, the solver finds h = 1/m from its slow interpolation steps, or from its bisection steps if they get to the root first, and solves for sign(f)·|f|^h, as in C. At 1000 digits, f36 and f100 take 11 and 18 evaluations, against 3343 and 2794 without this step. The differences from C are like those for flat roots:

* h is fitted from the logarithms of the ratios, with Newton's method to 12 digits, and the number of fits is not limited.
* h is rounded like m at a flat root: to an odd integer within 10 %, or else to a multiple of 1, 1/2 or 1/3. Then |f|^h is calculated with integer powers and roots.
* For any other h, the power is used for the same limited number of steps. Then the interpolation goes on without it, h is fitted again, closer to the root, and the next point is taken past the root in the same way.
* While it solves for a steep root, the precision of f follows |f|^h, which is the function that is linear in x. |f| itself gets small too slowly to show how many bits are needed.

**More fast steps at a higher precision.** When the bracket lags behind, the method goes on for a limited number of steps that reduce |f| more than 42 times (see the fallback check in the [main README](../README.md#-how-it-works)). For doubles, the limit is 7. Here it is 7 + ⌈log(p/53)/log(1.618)⌉ for a working precision of p bits, which is 16 at 1000 digits and 18 at 3000. More digits take more steps, and if all new points fall on one side of the root, the order is 1.618 and the bracket does not shrink until the end. With a limit of 7, such a search would be interrupted by a bisection step just before it converges.

**The step stays in the bracket.** It is measured from the end with the smaller residual towards the other end, and is at most 0.85 of the width. So the exact point is within the bracket, and rounding it to nearest cannot pass an end of the bracket. The solver still checks that the step is inside, and bisects if it is not (for example, when a residual is infinite).

### 🛠️ Usage

```c
#include "modab_mpfr.h"

/* y = cos(x) - x, to the precision of y */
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
| `root` | Receives the root, rounded to its own precision. The solver works with 20 more bits (`MODAB_MPFR_GUARD_BITS`), as `mpmath.findroot` does. It can be the same variable as `a` or `b`. |
| `f`, `data` | `void f(mpfr_ptr y, mpfr_srcptr x, void *data)` sets y = f(x) to the precision of `y`; `data` is passed through. The precision of `x` and `y` can be different in each call, up to the working precision. Take it from `mpfr_get_prec(y)` for temporaries and constants, and do not change it. If f always calculates with the working precision, the result is right, but no time is saved. |
| `a`, `b` | The bracket, in either order. f(a) and f(b) must have opposite signs, or one of them must be 0. |
| `tol` | Stop when the bracket is not wider than tol·max(1, \|x\|). `NULL`: 2^(11 − working precision), the default of `mpmath.findroot`, about 9 bits beyond the precision of the root. |
| `maxsteps` | ≤ 0: max(200, 2·wprec + log2(b − a)), enough for bisection alone. If the search has to be repeated at the working precision, it can take as many steps again. |
| `evaluations` | If not `NULL`, receives the number of calls to f, at any precision. |

It returns `MODAB_MPFR_OK` (converged, or f(x) = 0 found) or `MODAB_MPFR_MAXSTEPS` (`tol` was not reached within `maxsteps`, or no numbers are left in the bracket; root = the last point). On an error it returns `MODAB_MPFR_NO_SIGN_CHANGE`, `MODAB_MPFR_NAN` (f returned NaN) or `MODAB_MPFR_INVALID` (`a`, `b` or `tol` is not finite, or `tol` < 0; f is not called) and sets root to NaN. The function keeps no global state, so it is reentrant. It does not change MPFR's exponent range.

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
make compare DPS=100   # compare Brent's method with mpmath, problem by problem (SOLVER=brent or mpbrent)
make compare DPS=100 SOLVER=rmodab   # the same for RModAB
```

To use the solver elsewhere, compile `src/modab_mpfr.c` with your code, with `include/` on the include path, and link with `-lmpfr -lgmp`.

### 🧪 Tests

* [test/problems.c](test/problems.c): the 101 problems of [Python/mpmath/tests/ModAB_test.py](../Python/mpmath/tests/ModAB_test.py) in MPFR. Each one does the operations of its Python lambda in the same order. Constants written as `mpf('0.1')` are parsed from decimal strings, and float constants are the exact doubles. The four problems that call `math.ceil(float(x))` or `math.floor` convert x the way `float()` of mpmath 1.4 does: first to 53 bits, then to a double. That rounds a second time in the subnormal range, and it matters at 1000 digits.
* `modab_mpfr_test [dps] [-x] [-s solver] [-m maxsteps]` solves all problems and grades each root at the working precision. **ok** means f changes sign within one unit in the last bit of the returned precision. **weak** means within half of the working digits. **fail** means anything else. `-x` prints the exact roots, so the output can be compared with [test/reference.py](test/reference.py), which runs the mpmath version. `-s brent` or `-s mpbrent` runs one of the Brent solvers below instead of RModAB, and `-m` sets the step limit.
* `edge_test`: the return codes (no sign change, NaN at an endpoint or inside), a reversed bracket, f(a) = 0 and f(b) = 0, `maxsteps`, a user `tol`, `tol` = 0, invalid `tol` and ends, roots next to an end that is a power of 2 (no point may be outside the bracket), a bracket of ±1e300, a bracket next to the largest number, the root in the same variable as an end of the bracket, and roots with 2 and 100,000 bits. Most of them run with roots of 150 and 600 bits, that is, with a fixed and an incremental precision of f. Eleven functions for which the size of f(x) says little about its precision are solved at 171, 172, 400 and 1500 bits: with hidden cancellation, scaled down, with a step, a pole or noise, or with a root that moves with the precision. At flat and steep roots, it checks the number of evaluations for odd, rational and irrational m, and functions for which there is no such m. For roots of 172 to 420 bits, it checks that f is never evaluated above the working precision.

#### Results on the 101 problems (MPFR 4.2.2, gcc 16.2, mpmath 1.5.0a2 with gmpy2 2.3.2, Python 3.14)

| Digits | Evaluations | ok / weak / fail | Evaluations, mpmath | Time C/MPFR, s | Time mpmath, s |
|---:|---:|:---:|---:|---:|---:|
| 15 | 1418 | 100 / 1 / 0 ¹ | 1418 | 0.004 | 0.065 |
| 30 | 1850 | 101 / 0 / 0 | 1850 | 0.006 | 0.083 |
| 100 | 3726 | 101 / 0 / 0 | 3726 | 0.015 | 0.183 |
| 300 | 8562 | 101 / 0 / 0 | 8562 | 0.037 | 0.380 |
| 1000 | 27448 | 101 / 0 / 0 | 27412 | 0.17 | 1.29 |
| 3000 | 81276 | 101 / 0 / 0 | 81249 | 1.9 | 5.6 |

¹ f27 expands (P − 3)⁴ in powers, so at 15 digits the rounding errors change its sign up to about 1e-5 from the root. The solver finds one of these sign changes.

mpmath is `find_root_mp` of [modab_rational.py](../Python/mpmath/code/modab_rational.py). The times are wall time, best of three or more runs, and include evaluating f. They vary between sessions, by up to 10 % at 1000 digits and more below that. The mpmath times are from another session, with one run at 3000 digits. As the precision grows, the elementary functions in f take most of the time. MPFR rounds them correctly, which costs more than mpmath's versions. These evaluation counts are totals over all 101 problems; the tables in [Python/mpmath/README.md](../Python/mpmath/README.md) count only the problems that every solver solves.

#### Brent's method for comparison

MPFR has no root finder, and there seems to be no C library with Brent's method for MPFR. The closest are `unirootR` of the R package Rmpfr (Brent's zeroin, written in R, for MPFR numbers), `Brent()` of Julia's Roots.jl with `BigFloat` (which is MPFR), and Boost.Math with `mpfr_float`, which has TOMS 748 but not Brent's method for roots. So [test/brent_mpfr.c](test/brent_mpfr.c) has two Brent solvers, for testing only. They have the interface and the conventions of `modab_mpfr_find_root` (working precision, tol, step limit, return codes):

* `brent_mpfr_find_root`: Brent's own algorithm (zeroin, 1971/1973), translated from [C#/Root/Solvers/Brent.cs](../C%23/Root/Solvers/Brent.cs). Its tolerance (aTol + rTol·|b|)/2 is replaced by tol·max(1, |b|)/2, so it stops on the same bracket width as RModAB.
* `brent_mpfr_mpmath`: the `Brent` class of mpmath's development version (`mpmath.calculus.optimization` on GitHub; the textbook variant with `mflag`), driven as `findroot` drives it.

[test/brent_reference.py](test/brent_reference.py) runs both in mpmath (with a copy of mpmath's class, since released versions such as 1.3.0 do not have it). Both C versions give the same roots and evaluations as the Python ones at 15, 30, 100 and 300 digits. Without a step limit, the totals of `brent_mpfr_mpmath` are also the ones in [Python/mpmath/results/Benchmark-all-solvers.md](../Python/mpmath/results/Benchmark-all-solvers.md).

Evaluations on the 101 problems with no step limit (`-m 1000000`), and the ratio to RModAB:

| Digits | RModAB | Brent (zeroin) | mpmath's Brent |
|---:|---:|---:|---:|
| 15 | 1418 | 3895 (2.75×) | 3998 (2.82×) ² |
| 30 | 1850 | 6264 (3.39×) | 6330 (3.42×) ² |
| 100 | 3726 | 17151 (4.60×) | 16846 (4.52×) |
| 300 | 8562 | 47894 (5.59×) | 48872 (5.71×) |
| 1000 | 27448 | 155284 (5.66×) | 159299 (5.80×) |

² mpmath's Brent fails f27 at 15 and 30 digits, in Python as well. That function rounds to exactly 0 near the root. At 15 digits a step divides by zero; at 30 digits it stops at a point where f is 0 by cancellation, and after rounding to 30 digits f does not change sign there.

Most of the gap comes from the 11 problems with triple roots (f24–f26, f28, f43–f45, f72–f74, f83), where Brent's method only bisects and RModAB finds the multiplicity. Together, they take 89 evaluations with RModAB at 15 digits and 143 at 1000, against 1941 and 106474 with Brent's zeroin, and 1454 and 78399 with mpmath's Brent. On the other 90 problems the ratio is 1.47–1.86 for zeroin and 1.9–3.0 for mpmath's Brent. With the default step limit, which is enough for RModAB and for bisection, both Brent solvers stop early on the triple roots (graded **weak**). With no step limit, zeroin takes about 3 times RModAB's time at 30 digits (0.019 s and 0.006 s) and 34 times at 1000 (5.9 s and 0.17 s). At 1000 digits, a part of the difference comes from the incremental precision of f, which only RModAB has.

At 1000 digits, 25819 of the 27448 evaluations of RModAB are on 8 problems that need long bisections (f38–f40, f76–f79 and f101): there, f has a jump or a pole at the root, or behaves differently on its two sides.

A side-by-side comparison at 1000 digits, with the evaluations and the measured order of convergence of both methods on every problem, is in [comparison/RModAB-vs-Brent-1000.md](comparison/RModAB-vs-Brent-1000.md), and the convergence charts of every problem are in [comparison/RModAB-vs-Brent-1000.pdf](comparison/RModAB-vs-Brent-1000.pdf). `make report DPS=1000` regenerates the table and the `.tex` ([comparison/trace.c](comparison/trace.c) records the points, [comparison/make_report.py](comparison/make_report.py) writes the files). Build the PDF with a LaTeX engine that has fontspec, such as Tectonic.

### ⏱ Performance

**The incremental precision of f** is the largest saving. Change of the total time on the 101 problems, against the same solver with f always at the working precision:

| Digits | All 101 problems | The problems without long bisections ³ |
|---:|---:|---:|
| up to 50 | 0 | 0 |
| 100 | −7 % | −13 % |
| 300 | −25 % | −35 % |
| 1000 | −39 % | −50 % |
| 3000 | −28 % | −56 % |

³ Solved with less than about digits/4 + 60 evaluations. They take 3–6 % more evaluations than at one precision, since the residuals are only as accurate as needed. On the others, the residuals soon become so small that f needs the working precision.

In the Anderson-Björck phase, f gets 6 bits for each bit by which the residuals of the bracket are smaller than the largest one, plus 96. From 3 to 8, the time is the same within a few percent, since more expensive evaluations are offset by fewer of them, but the order depends on the factor. 6 is the least that keeps the full order of the method; with 5, it is a little lower. For a function that takes long to evaluate, 6 takes about 4 % more time than 5 (gamma, erf, zeta, hyp2f1 and similar in Python, 300 to 1150 digits). This is the median measured order, with q averaged over the last whole cycle of the sides of the new points, as on the [web page](../docs/ModAB-multiple-precision/README.md):

| Factor | 3 | 4 | 5 | 6 | 7 | One precision |
|:---|---:|---:|---:|---:|---:|---:|
| 1000 digits, 74 problems | 1.70 | 1.77 | 1.81 | 1.87 | 1.87 | 1.87 |
| 3000 digits, 56 problems | 1.67 | 1.75 | 1.81 | 1.87 | 1.87 | 1.87 |

They are the problems with at least 5 steps to measure at 1000 digits. For 3000 digits, only those with the typical pattern of sides, LLR or LRR.

It does not pay for every f. At 1000 digits, 90 problems are faster and 11 are slower. The slower ones are mostly powers of x and other functions that are very cheap to evaluate. Most of them take up to 1.3 times as long, except for f01, f31, f71, f72, f82, f83 and f100, which take 1.5–4.5 times as long. The solver otherwise finds these roots almost exactly in a few steps.

**The solver itself** takes less than half of the time. This is the split with f at the working precision (each solve against evaluating f alone at the same points, best of many runs):

| Digits | In f | In the solver | Solver per evaluation |
|---:|---:|---:|---:|
| 15 | 58 % | 42 % | 0.53 µs |
| 30 | 62 % | 38 % | 0.53 µs |
| 100 | 53 % | 47 % | 1.0 µs |
| 300 | 57 % | 43 % | 1.4 µs |
| 1000 | 62 % | 38 % | 3.2 µs |

The switching test, which follows every bisection step, needs only a yes or no. It is done in doubles, and at the working precision only when the two sides are too close to call, so the answer is always the same.

The solver also avoids other work that does not change any rounded result: |ym| + |y3| is |ym ± y3|, depending on the signs; comparisons with |y| use `mpfr_cmpabs` instead of copies; the curvature test compares the two terms of each difference, since only its sign is used; products with powers of 2 (the margin, eps/2 and the default tol) are exponent shifts; when the bracket shrinks, no number is copied, only the pointers to the points move; and the solver's numbers are allocated in one block (MPFR's custom interface).

At 1000 digits, half of the time goes to the bisection steps on the 8 problems above. On the other problems, about two thirds of the time is in f.
