### Timing results

Wall-clock time of the root-fortran solvers over the same problem set as the
[evaluation-count results](../README.md): 157 test functions, 223 cases with all
parameter values and brackets. Each method solves every case with the same settings as
`root_tests`: `atol = 1e-15`, `rtol = 1e-13`, `ftol = 1e-15`, `maxiter = 1000` and
`bisect_on_failure = .true.`. Every timed run reproduced the evaluation counts of the
summary table exactly (modab: 2451).

Times are the sum, over the 223 cases, of the time per call, in µs. For each case all
20 methods are timed back to back (200 calls each, timed with `system_clock`), so slow
drift of the CPU clock affects every method alike. Each build was run 5 times,
interleaved, with 7 passes over the problem set per run: 35 passes per method in total.

* **Median, Mean, StdDev, Min** are taken over the 35 passes.
* **Rel** is the median time relative to modab.
* **Rel range** is the lowest and highest Rel over the 5 runs.

### Solver time

| Method | Evals | Median | Mean | StdDev | Min | Rel | Rel range | ns/eval |
|---|--:|--:|--:|--:|--:|--:|:-:|--:|
| chandr | 2634 | 69.1 | 69.6 | 3.7 | 66.4 | 0.96 | 0.95–0.97 | 26.2 |
| **modab** | **2451** | **71.9** | **72.6** | **3.6** | **69.6** | **1.00** | **1.00–1.00** | **29.3** |
| brenth | 3167 | 78.6 | 79.5 | 4.6 | 75.5 | 1.09 | 1.08–1.11 | 24.8 |
| brentq | 3227 | 79.9 | 80.6 | 4.5 | 76.4 | 1.11 | 1.10–1.12 | 24.7 |
| brent | 3229 | 85.1 | 85.5 | 4.3 | 81.9 | 1.18 | 1.17–1.18 | 26.3 |
| zhang | 3884 | 87.3 | 88.2 | 4.8 | 83.6 | 1.22 | 1.20–1.25 | 22.5 |
| ridders | 3489 | 88.4 | 89.4 | 4.9 | 84.6 | 1.23 | 1.22–1.24 | 25.3 |
| bdqrf | 3503 | 100.5 | 101.8 | 4.6 | 97.3 | 1.40 | 1.38–1.41 | 28.7 |
| abkk | 5080 | 116.9 | 118.9 | 6.4 | 114.0 | 1.63 | 1.62–1.65 | 23.0 |
| toms748 | 3482 | 120.7 | 121.5 | 6.2 | 116.2 | 1.68 | 1.66–1.69 | 34.7 |
| blendtf | 6322 | 125.9 | 128.4 | 13.5 | 120.4 | 1.75 | 1.73–1.77 | 19.9 |
| illinois | 5319 | 142.9 | 144.6 | 6.6 | 138.2 | 1.99 | 1.97–2.01 | 26.9 |
| muller | 4371 | 147.4 | 148.4 | 6.9 | 142.4 | 2.05 | 2.03–2.06 | 33.7 |
| itp | 3925 | 170.6 | 172.8 | 10.8 | 165.9 | 2.37 | 2.36–2.39 | 43.5 |
| barycentr | 8605 | 172.9 | 175.5 | 10.7 | 168.0 | 2.41 | 2.39–2.42 | 20.1 |
| pegasus | 5995 | 194.3 | 196.3 | 8.6 | 187.5 | 2.70 | 2.69–2.72 | 32.4 |
| bisection | 10130 | 214.6 | 216.8 | 12.3 | 205.2 | 2.99 | 2.92–3.03 | 21.2 |
| A&B | 13968 | 423.7 | 428.8 | 20.0 | 409.7 | 5.90 | 5.84–5.92 | 30.3 |
| rbp | 24279 | 781.9 | 792.8 | 42.0 | 763.3 | 10.88 | 10.79–10.98 | 32.2 |
| false pos | 89207 | 2596.3 | 2631.5 | 146.0 | 2538.1 | 36.13 | 35.82–36.44 | 29.1 |

These times are for the solvers themselves, with the call overhead described below
removed. For this measurement, the bisection fallback in `root_solver%solve` was moved
into a separate, non-inlined subroutine; all else is the code in `src/root_module.F90`.
The solvers are allocated and initialised once and called through `solve`.

Most methods take 20–35 ns per evaluation, test function included, so the times
mostly follow the number of evaluations. The 4-point rational step of modab saves 1.9 %
of its evaluations (2451 against 2498 with the 3-point step), but makes each step dearer:
29.3 ns per evaluation against 27.4 ns for the 3-point step timed on 08.11.2026 (2522
evaluations at the time). With these cheap test functions modab
is now 4 % slower than chandrupatla (Rel 0.96 for chandr), where it was 2 % faster (1.02).
Methods with a costlier iteration (`toms748`, `itp`, `muller`) need more time per
evaluation.

### Time through the library API

| Method | Evals | `root_scalar` median | Rel | OO `solve` median | Rel |
|---|--:|--:|--:|--:|--:|
| chandr | 2634 | 1524 | 1.05 | 696 | 1.00 |
| **modab** | **2451** | **1449** | **1.00** | **699** | **1.00** |
| brenth | 3167 | 1447 | 1.00 | 703 | 1.01 |
| brentq | 3227 | 1456 | 1.01 | 705 | 1.01 |
| brent | 3229 | 1441 | 0.99 | 709 | 1.01 |
| zhang | 3884 | 1464 | 1.01 | 715 | 1.02 |
| ridders | 3489 | 1459 | 1.01 | 714 | 1.02 |
| bdqrf | 3503 | 1462 | 1.01 | 723 | 1.03 |
| abkk | 5080 | 1495 | 1.03 | 740 | 1.06 |
| toms748 | 3482 | 1510 | 1.04 | 746 | 1.07 |
| blendtf | 6322 | 1521 | 1.05 | 754 | 1.08 |
| illinois | 5319 | 1515 | 1.05 | 765 | 1.09 |
| muller | 4371 | 1511 | 1.04 | 771 | 1.10 |
| itp | 3925 | 1545 | 1.07 | 796 | 1.14 |
| barycentr | 8605 | 1637 | 1.13 | 805 | 1.15 |
| pegasus | 5995 | 1556 | 1.07 | 816 | 1.17 |
| bisection | 10130 | 1653 | 1.14 | 846 | 1.21 |
| A&B | 13968 | 1880 | 1.30 | 1050 | 1.50 |
| rbp | 24279 | 2156 | 1.49 | 1417 | 2.03 |
| false pos | 89207 | 4096 | 2.83 | 3301 | 4.72 |

These are medians in µs for the code as shipped, called the two ways a user can call it:

* **`root_scalar`**: `call root_scalar(root_method_xxx, f, ax, bx, ...)`.
* **OO `solve`**: a solver object allocated and initialised once, then
  `call solver%solve(ax, bx, ...)` for every case.

Both paths have a fixed cost per call that is far larger than the solvers' own work,
so they hardly tell the methods apart. With gfortran an internal procedure passed as an
argument needs a trampoline on the stack, and on Windows making it executable is a
system call (`__enable_execute_stack`):

* `root_scalar` passes its internal `func_wrapper` to the solver: about 3.8 µs per call.
* `solve` contains a `func_wrapper` that only the bisection fallback uses, but the
  trampoline is set up on every call: about 3.1 µs per call.

Until commit `f754691` modab had a third overhead: `ModAB` and `safe_secant` used
`ieee_arithmetic`, so gfortran saved and restored the floating-point environment around
every call, 1.3 µs per solve. That made modab 5 times slower than chandrupatla in the
solver-time table (361 µs vs 71 µs). With ordered-comparison NaN and infinity tests the
evaluation counts are unchanged and modab is level with chandrupatla.

### Setup

* Intel Core i7-1065G7 @ 1.30 GHz, 16 GB RAM, Windows 11 Home 10.0.26300, on mains power.
  (`% Processor Performance` 209–257 %, mean 239 %, during the runs)
* GNU Fortran (GCC) 16.1.0, fpm 0.13.0, `--profile release`:
  `-O3 -funroll-loops -fPIC -fcoarray=single -fimplicit-none`
* Source: commit `703cd03` plus the 4-point rational step in `ModAB`, 2026-12-12

The timing program is `root_tests` with three changes. `problems` and `func` are moved
into a module, so that passing `func` costs no trampoline. The case list `ns = [...]` is
assigned only when it is requested, instead of allocated on every function evaluation.
The timing loop above replaces the `cpu_time` call around a single solve, which is too
coarse to measure (the `runs/sec` column of `root_tests` shows `Infinity`).
