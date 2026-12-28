### Timing results

Wall-clock time of the root-fortran solvers over the same problem set as the
[evaluation-count results](../README.md): 157 test functions, 223 cases with all
parameter values and brackets. Each method solves every case with the same settings as
`root_tests`: `atol = 1e-15`, `rtol = 1e-13`, `ftol = 1e-15`, `maxiter = 1000` and
`bisect_on_failure = .true.`. Every timed run reproduced the evaluation counts of the
summary table exactly (modab: 2400).

Times are the sum, over the 223 cases, of the time per call, in µs. For each case all
20 methods are timed back to back (100 calls each, timed with `system_clock`), so slow
drift of the CPU clock affects every method alike. The program was run 5 times, with 7
passes over the problem set per run: 35 passes per method in total.

* **Median, Mean, StdDev, Min** are taken over the 35 passes.
* **Rel** is the median time relative to modab.
* **Rel range** is the lowest and highest Rel over the 5 runs.

### Solver time

| Method | Evals | Median | Mean | StdDev | Min | Rel | Rel range | ns/eval |
|---|--:|--:|--:|--:|--:|--:|:-:|--:|
| chandr | 2634 | 69.5 | 69.7 | 1.2 | 68.0 | 0.92 | 0.92–0.92 | 26.4 |
| **modab** | **2400** | **75.5** | **75.8** | **1.7** | **73.3** | **1.00** | **1.00–1.00** | **31.5** |
| brenth | 3167 | 79.3 | 79.5 | 1.4 | 76.8 | 1.05 | 1.04–1.07 | 25.0 |
| brentq | 3227 | 80.6 | 81.2 | 4.1 | 78.1 | 1.07 | 1.06–1.08 | 25.0 |
| brent | 3229 | 85.5 | 85.7 | 1.7 | 82.7 | 1.13 | 1.12–1.13 | 26.5 |
| zhang | 3884 | 87.4 | 87.6 | 1.6 | 85.0 | 1.16 | 1.14–1.17 | 22.5 |
| ridders | 3489 | 90.2 | 90.3 | 2.4 | 87.0 | 1.19 | 1.19–1.20 | 25.9 |
| bdqrf | 3503 | 101.8 | 102.0 | 1.7 | 99.6 | 1.35 | 1.33–1.35 | 29.1 |
| abkk | 5080 | 117.7 | 117.7 | 2.1 | 114.1 | 1.56 | 1.53–1.57 | 23.2 |
| toms748 | 3482 | 121.6 | 121.4 | 1.5 | 117.1 | 1.61 | 1.60–1.61 | 34.9 |
| blendtf | 6322 | 126.0 | 126.1 | 2.3 | 122.2 | 1.67 | 1.65–1.68 | 19.9 |
| illinois | 5319 | 142.2 | 142.4 | 2.6 | 138.3 | 1.88 | 1.86–1.89 | 26.7 |
| muller | 4371 | 148.5 | 149.0 | 2.5 | 145.0 | 1.97 | 1.95–1.99 | 34.0 |
| barycentr | 8605 | 173.4 | 173.9 | 2.5 | 169.7 | 2.30 | 2.29–2.33 | 20.1 |
| itp | 3925 | 174.3 | 174.1 | 3.5 | 166.1 | 2.31 | 2.29–2.32 | 44.4 |
| pegasus | 5995 | 193.6 | 194.2 | 3.4 | 188.9 | 2.56 | 2.53–2.60 | 32.3 |
| bisection | 10130 | 216.4 | 216.9 | 3.9 | 208.9 | 2.87 | 2.80–2.92 | 21.4 |
| A&B | 13968 | 373.5 | 376.6 | 14.4 | 362.2 | 4.94 | 4.85–4.97 | 26.7 |
| rbp | 24279 | 743.4 | 745.2 | 27.7 | 713.1 | 9.84 | 9.61–9.95 | 30.6 |
| false pos | 89207 | 2123.7 | 2135.6 | 38.0 | 2091.9 | 28.12 | 28.04–28.27 | 23.8 |

The solvers are allocated and initialised once and called through `solver%solve`, with the code
in `src/root_module.F90` as shipped.

Most methods take 20–35 ns per evaluation, test function included, so the times mostly follow the
number of evaluations. modab needs 9 % fewer evaluations than Chandrupatla (2400 against 2634), but
each costs 31.5 ns against 26.4 ns, so with these cheap test functions it is 8 % slower (Rel 0.92
for chandr). Methods with a costlier iteration (`toms748`, `itp`, `muller`) need more time per evaluation.

The previous version of modab (2451 evaluations, commit `cee47dd`), built with the same compiler and
with the same call overhead removed, took 73.8 µs, 2 % less than the current one. The current version
returns the better end of the converged bracket instead of evaluating one more point, and rejects
brackets with no change of sign when `f(ax)*f(bx)` underflows.

### Time through the library API

| Method | Evals | `solve` median | Rel | `root_scalar` median | Rel |
|---|--:|--:|--:|--:|--:|
| chandr | 2634 | 69.5 | 0.92 | 72.7 | 0.93 |
| **modab** | **2400** | **75.5** | **1.00** | **78.5** | **1.00** |
| brenth | 3167 | 79.3 | 1.05 | 82.7 | 1.05 |
| brentq | 3227 | 80.6 | 1.07 | 82.9 | 1.06 |
| brent | 3229 | 85.5 | 1.13 | 88.3 | 1.13 |
| zhang | 3884 | 87.4 | 1.16 | 90.1 | 1.15 |
| ridders | 3489 | 90.2 | 1.19 | 92.9 | 1.18 |
| bdqrf | 3503 | 101.8 | 1.35 | 104.9 | 1.34 |
| abkk | 5080 | 117.7 | 1.56 | 120.6 | 1.54 |
| toms748 | 3482 | 121.6 | 1.61 | 125.0 | 1.59 |
| blendtf | 6322 | 126.0 | 1.67 | 129.9 | 1.66 |
| illinois | 5319 | 142.2 | 1.88 | 144.6 | 1.84 |
| muller | 4371 | 148.5 | 1.97 | 151.0 | 1.92 |
| barycentr | 8605 | 173.4 | 2.30 | 178.6 | 2.28 |
| itp | 3925 | 174.3 | 2.31 | 175.9 | 2.24 |
| pegasus | 5995 | 193.6 | 2.56 | 198.0 | 2.52 |
| bisection | 10130 | 216.4 | 2.87 | 225.1 | 2.87 |
| A&B | 13968 | 373.5 | 4.94 | 375.4 | 4.79 |
| rbp | 24279 | 743.4 | 9.84 | 731.6 | 9.33 |
| false pos | 89207 | 2123.7 | 28.12 | 2129.9 | 27.15 |

These are medians in µs for the two ways a user can call the library:

* **`solve`**: a solver object allocated and initialised once, then
  `call solver%solve(ax, bx, ...)` for every case. This is the table above.
* **`root_scalar`**: `call root_scalar(root_method_xxx, f, ax, bx, ...)`.

Until 26.12.2026, both paths had a fixed cost per call far larger than the solvers' own work: modab took
699 µs through `solve` and 1449 µs through `root_scalar` for the 223 cases (gfortran 16.1). The
causes and what replaced them:

* `solve` contained a wrapper function used only by the bisection fallback, but gfortran set up
  its trampoline on the stack on every call. On Windows, making it executable is a system
  call (`__enable_execute_stack`): about 3 µs. The fallback now calls the bisection method directly.
* `root_scalar` passed another internal wrapper to the solver, with the same cost. The user
  function is now a component of the solver object, called by a module procedure.
* `root_scalar` allocated the solver on the heap: about 40 ns. It is now a local variable.
* `root_scalar` with the name of the method compared up to 20 strings with library calls: about
  300 ns. It now takes about 17 ns more than with the `root_method_xxx` constant.

What remains is 7 ns per call of `solve`, 23 ns of `root_scalar` by type and 40 ns by name.

### Setup

* Intel Core i7-1065G7 @ 1.30 GHz, 16 GB RAM, Windows 11 Home 10.0.26300, on mains power.
* GNU Fortran (GCC) 16.2.0, MSYS2 UCRT64, with the flags of fpm `--profile release`:
  `-O3 -funroll-loops -fcoarray=single -fimplicit-none`, linked with `-static`
* Source: the simplified RModAB and the calls without trampolines, 2026-12-26

The timing program is `root_tests` with three changes. `problems` and `func` are moved
into a module, so that passing `func` costs no trampoline. The case list `ns = [...]` is
assigned only when it is requested, instead of allocated on every function evaluation.
The timing loop above replaces the `cpu_time` call around a single solve, which is too
coarse to measure (the `runs/sec` column of `root_tests` shows `Infinity`).
