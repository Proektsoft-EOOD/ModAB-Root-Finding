### RModAB for Fortran

`rmodab` is the Rational Modified Anderson-Björck method (RModAB): bisection, combined with a rational
interpolation through four points when the function is close enough to linear. Its order of convergence is
typically 1.870 per evaluation. At [flat (multiple) roots](/README.md#flat-roots), it finds the multiplicity `m`
during bisection and interpolates `|f|^(1/m)`, whose root is simple. At [steep roots](/README.md#steep-roots),
where `m < 1`, it finds `m` from the slow interpolation steps. See
[How it works](/README.md#-how-it-works) in the main README.

It is a module of its own, [rmodab_module.F90](src/rmodab_module.F90), which needs no other modules or libraries:

```fortran
use rmodab_module, only: rmodab, wp => rmodab_rk
...
call rmodab(f, ax, bx, xzero, fzero, iflag, rtol=1.0e-14_wp)
```

`f` is a `function f(x)`. `ftol`, `rtol`, `atol`, `maxiter`, `fax` and `fbx` are optional, with the same meaning and
defaults as in `root_scalar` of Roots-Fortran. `iflag` is 0 on success.

### Results summary

The benchmarks compare `rmodab` with the solvers of [Roots-Fortran](https://github.com/jacobwilliams/roots-fortran)
by [Jacob Williams](https://github.com/jacobwilliams). [root_module.F90](src/root_module.F90) is an unchanged copy
from its master branch (commit 42c1a53, 13.12.2026). Its `modab` is the modAB method as published in
[Algorithms 2026, 19, 332](https://doi.org/10.3390/a19050332).

Relative number of evaluations to rmodab:

<img height="500" alt="Relative number of evaluations to rmodab" src="results/Relative_evaluations.png" />
 
 Summary of results from the 157 test functions (223 cases):

Method | bisection | false pos | abkk | barycentr | zhang | ridders | illinois | blendtf | itp | bdqrf | rbp | pegasus | toms748 | brent | brentq | A&B | brenth | muller | modab | rmodab | chandr
-- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | --
Sum | 10130 | 89207 | 5080 | 8605 | 3884 | 3489 | 5319 | 6322 | 3925 | 3503 | 24279 | 5995 | 3482 | 3229 | 3227 | 13968 | 3167 | 4371 | 2667 | 2153 | 2634
Ave | 45.4 | 400.0 | 22.8 | 38.6 | 17.4 | 15.6 | 23.9 | 28.3 | 17.6 | 15.7 | 108.9 | 26.9 | 15.6 | 14.5 | 14.5 | 62.6 | 14.2 | 19.6 | 12.0 | 9.7 | 11.8
Max | 86 | 1086 | 100 | 334 | 92 | 94 | 175 | 104 | 54 | 92 | 2052 | 204 | 148 | 128 | 128 | 1086 | 128 | 339 | 52 | 47 | 54
Mean | 42.9 | 104.9 | 19.9 | 31.2 | 15.8 | 13.8 | 16.4 | 24.3 | 14.8 | 13.7 | 16.0 | 15.8 | 12.2 | 11.7 | 11.7 | 16.5 | 11.4 | 12.5 | 11.0 | 9.0 | 10.8
Best | 0 | 8 | 0 | 3 | 1 | 6 | 8 | 10 | 5 | 9 | 21 | 33 | 38 | 42 | 42 | 47 | 49 | 54 | 10 | 133 | 35
Worst | 92 | 108 | 1 | 11 | 0 | 0 | 0 | 0 | 0 | 0 | 10 | 0 | 0 | 0 | 0 | 8 | 0 | 1 | 0 | 0 | 0
Median | 47.0 | 57.0 | 20.0 | 30.0 | 16.0 | 14.0 | 12.0 | 26.0 | 13.0 | 14.0 | 12.0 | 11.0 | 11.0 | 11.0 | 11.0 | 10.0 | 10.0 | 10.0 | 11.0 | 9.0 | 10.0
Std Dev | 10.7 | 480.4 | 15.1 | 39.6 | 10.2 | 10.8 | 27.4 | 15.5 | 12.3 | 10.3 | 417.8 | 37.0 | 17.9 | 15.1 | 15.1 | 202.1 | 15.2 | 34.2 | 6.4 | 4.6 | 6.8
Std Error | 0.72 | 32.17 | 1.01 | 2.65 | 0.68 | 0.73 | 1.83 | 1.04 | 0.82 | 0.69 | 27.98 | 2.48 | 1.20 | 1.01 | 1.01 | 13.53 | 1.02 | 2.29 | 0.43 | 0.31 | 0.46
Rel | 4.71 | 41.43 | 2.36 | 4.00 | 1.80 | 1.62 | 2.47 | 2.94 | 1.82 | 1.63 | 11.28 | 2.78 | 1.62 | 1.50 | 1.50 | 6.49 | 1.47 | 2.03 | 1.24 | 1.00 | 1.22

Detailed results are available here:
[Test_results.pdf](/Fortran/results/Test_results.pdf)

### Timing results

Wall-clock time of each solver over the 223 cases, median of 35 passes over the whole
set. The solvers of Roots-Fortran are called through `solver%find_root`, and rmodab with `call rmodab`:

| Method | Evals | Time, µs | Rel |
|---|--:|--:|--:|
| modab | 2667 | 62.5 | 0.80 |
| chandr | 2634 | 67.9 | 0.87 |
| brenth | 3167 | 77.0 | 0.99 |
| **rmodab** | **2153** | **78.0** | **1.00** |
| brentq | 3227 | 78.4 | 1.01 |
| brent | 3229 | 82.7 | 1.06 |
| zhang | 3884 | 85.8 | 1.10 |
| ridders | 3489 | 86.3 | 1.11 |
| bdqrf | 3503 | 98.8 | 1.27 |
| abkk | 5080 | 115.0 | 1.47 |
| toms748 | 3482 | 118.6 | 1.52 |
| blendtf | 6322 | 124.0 | 1.59 |
| illinois | 5319 | 140.4 | 1.80 |
| muller | 4371 | 144.9 | 1.86 |
| itp | 3925 | 169.5 | 2.17 |
| barycentr | 8605 | 170.3 | 2.18 |
| pegasus | 5995 | 190.9 | 2.45 |
| bisection | 10130 | 215.4 | 2.76 |
| A&B | 13968 | 367.7 | 4.71 |
| rbp | 24279 | 731.8 | 9.38 |
| false pos | 89207 | 2092.0 | 26.80 |

Rel is relative to rmodab. rmodab (RModAB) needs the fewest evaluations, 18 % fewer than Chandrupatla and 19 % fewer
than modab, but its steps cost more: 36.3 ns per evaluation against 25.8 ns and 23.4 ns, so with these cheap test functions
Chandrupatla takes 13 % less time, modab 20 % less and `brenth` 1 % less. With a costlier function the fewer evaluations count for more.

The steps for flat and steep roots save 10 % of the evaluations here (2400 without them), but take about 7 % more time.
In 36 cases, they cost more than they save: 0.05–0.5 µs, as much as several evaluations of these
functions. These cases only look flat in the first steps, or have slow interpolation steps, like those at a steep root.
The step for steep roots takes about 5 % of the time and changes only two cases here, by one evaluation each.

Fixed time per call, besides the solution itself, with gfortran on Windows:

| Call | Time |
|---|--:|
| `call rmodab(f, ax, bx, ...)` | none |
| `solver%solve(ax, bx, ...)` | 2.9 µs |
| `root_scalar(root_method_xxx, f, ax, bx, ...)` | 6.4 µs |

`solve` and `root_scalar` of Roots-Fortran pass internal procedures to the solver. gfortran sets up a stack trampoline
for each of them, which takes a system call on Windows: 8 and 18 times longer than an average solution. That is why the times
above are those of `find_root`. rmodab is a plain subroutine and has no such cost. If the function `f` is itself an
internal procedure, the calling program gets the same trampoline. Make it a module procedure to avoid this.

Intel Core i7-1065G7, Windows 11, gfortran 16.2, `-O3 -funroll-loops` (the flags of fpm `--profile release`).
Details and method: [Timing_results.md](/Fortran/results/Timing_results.md)
