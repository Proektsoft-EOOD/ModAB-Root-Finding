### Results summary

Code and benchmarks are based on this [Roots-Fortran](https://github.com/jacobwilliams/roots-fortran) 
by [Jacob Williams](https://github.com/jacobwilliams) fork:   
https://github.com/Proektsoft-EOOD/roots-fortran

`modab` is the Rational Modified Anderson-Björck method (RModAB): bisection, combined with a rational
interpolation through four points when the function is close enough to linear. Its order of convergence is
typically 1.870 per evaluation. See [How it works](/README.md#-how-it-works) in the main README.

Relative number of evaluations to modab:

<img height="500" alt="Relative number of evaluations to modAB" src="results/Relative_evaluations.png" />
 
 Summary of results from the 157 test functions (223 cases):

Method | bisection | false pos | abkk | barycentr | zhang | ridders | illinois | blendtf | itp | bdqrf | rbp | pegasus | toms748 | brent | brentq | A&B | brenth | muller | modab | chandr
-- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | --
Sum | 10130 | 89207 | 5080 | 8605 | 3884 | 3489 | 5319 | 6322 | 3925 | 3503 | 24279 | 5995 | 3482 | 3229 | 3227 | 13968 | 3167 | 4371 | 2400 | 2634
Ave | 45.4 | 400.0 | 22.8 | 38.6 | 17.4 | 15.6 | 23.9 | 28.3 | 17.6 | 15.7 | 108.9 | 26.9 | 15.6 | 14.5 | 14.5 | 62.6 | 14.2 | 19.6 | 10.8 | 11.8
Max | 86 | 1086 | 100 | 334 | 92 | 94 | 175 | 104 | 54 | 92 | 2052 | 204 | 148 | 128 | 128 | 1086 | 128 | 339 | 52 | 54
Mean | 42.9 | 104.9 | 19.9 | 31.2 | 15.8 | 13.8 | 16.4 | 24.3 | 14.8 | 13.7 | 16.0 | 15.8 | 12.2 | 11.7 | 11.7 | 16.5 | 11.4 | 12.5 | 9.8 | 10.8
Best | 10 | 8 | 0 | 3 | 1 | 6 | 8 | 10 | 9 | 9 | 21 | 33 | 38 | 42 | 42 | 47 | 49 | 54 | 129 | 40
Worst | 92 | 108 | 1 | 11 | 0 | 0 | 0 | 0 | 0 | 0 | 10 | 0 | 0 | 0 | 0 | 8 | 0 | 1 | 0 | 0
Median | 47.0 | 57.0 | 20.0 | 30.0 | 16.0 | 14.0 | 12.0 | 26.0 | 13.0 | 14.0 | 12.0 | 11.0 | 11.0 | 11.0 | 11.0 | 10.0 | 10.0 | 10.0 | 9.0 | 10.0
Std Dev | 10.7 | 480.4 | 15.1 | 39.6 | 10.2 | 10.8 | 27.4 | 15.5 | 12.3 | 10.3 | 417.8 | 37.0 | 17.9 | 15.1 | 15.1 | 202.1 | 15.2 | 34.2 | 6.5 | 6.8
Std Error | 0.72 | 32.17 | 1.01 | 2.65 | 0.68 | 0.73 | 1.83 | 1.04 | 0.82 | 0.69 | 27.98 | 2.48 | 1.20 | 1.01 | 1.01 | 13.53 | 1.02 | 2.29 | 0.43 | 0.46
Rel | 4.22 | 37.17 | 2.12 | 3.59 | 1.62 | 1.45 | 2.22 | 2.63 | 1.64 | 1.46 | 10.12 | 2.50 | 1.45 | 1.35 | 1.34 | 5.82 | 1.32 | 1.82 | 1.00 | 1.10

Detailed results are available here:
[Test_results.pdf](/Fortran/results/Test_results.pdf)

### Timing results

Wall-clock time of each solver over the 223 cases, median of 35 passes over the whole
set, called through `solver%solve`:

| Method | Evals | Time, µs | Rel |
|---|--:|--:|--:|
| chandr | 2634 | 69.5 | 0.92 |
| **modab** | **2400** | **75.5** | **1.00** |
| brenth | 3167 | 79.3 | 1.05 |
| brentq | 3227 | 80.6 | 1.07 |
| brent | 3229 | 85.5 | 1.13 |
| zhang | 3884 | 87.4 | 1.16 |
| ridders | 3489 | 90.2 | 1.19 |
| bdqrf | 3503 | 101.8 | 1.35 |
| abkk | 5080 | 117.7 | 1.56 |
| toms748 | 3482 | 121.6 | 1.61 |
| blendtf | 6322 | 126.0 | 1.67 |
| illinois | 5319 | 142.2 | 1.88 |
| muller | 4371 | 148.5 | 1.97 |
| barycentr | 8605 | 173.4 | 2.30 |
| itp | 3925 | 174.3 | 2.31 |
| pegasus | 5995 | 193.6 | 2.56 |
| bisection | 10130 | 216.4 | 2.87 |
| A&B | 13968 | 373.5 | 4.94 |
| rbp | 24279 | 743.4 | 9.84 |
| false pos | 89207 | 2123.7 | 28.12 |

Rel is relative to modab. modab (RModAB) needs the fewest evaluations, 9 % fewer than Chandrupatla,
but its steps cost more: 31.5 ns per evaluation against 26.4 ns, so with these cheap test functions
Chandrupatla is 8 % faster. With a costlier function the fewer evaluations count for more.

Fixed time per call, without the solution itself, with gfortran on Windows:

| Call | Time |
|---|--:|
| `solver%solve(ax, bx, ...)` | 7 ns |
| `root_scalar(root_method_modab, f, ax, bx, ...)` | 23 ns |
| `root_scalar('modab', f, ax, bx, ...)` | 40 ns |

This holds for all methods, not only for modab. If the function `f` is itself an internal procedure, gfortran
sets up a stack trampoline in the calling program, which takes a system call on Windows. Make it a module
procedure to avoid this.

Intel Core i7-1065G7, Windows 11, gfortran 16.2, `-O3 -funroll-loops` (the flags of fpm `--profile release`).
Details and method: [Timing_results.md](/Fortran/results/Timing_results.md)
