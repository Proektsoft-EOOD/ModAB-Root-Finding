### Timing results

Wall-clock time of the Roots-Fortran solvers and of rmodab over the same problem set as the
[evaluation-count results](../README.md): 157 test functions, 223 cases with all
parameter values and brackets. Each method solves every case with the same settings as
`root_tests`: `atol = 1e-15`, `rtol = 1e-13`, `ftol = 1e-15`, `maxiter = 1000` and
bisection after a failure. Every timed run reproduced the evaluation counts of the
summary table exactly (rmodab: 2153, modab: 2667).

Times are the sum, over the 223 cases, of the time per call, in µs. For each case all
21 methods are timed back to back (100 calls each, timed with `system_clock`), so slow
drift of the CPU clock affects every method alike. The program was run 5 times, with 7
passes over the problem set per run: 35 passes per method in total.

* **Median, Mean, StdDev, Min** are taken over the 35 passes.
* **Rel** is the median time relative to rmodab.
* **Rel range** is the lowest and highest Rel over the 5 runs.

### Solver time

| Method | Evals | Median | Mean | StdDev | Min | Rel | Rel range | ns/eval |
|---|--:|--:|--:|--:|--:|--:|:-:|--:|
| modab | 2667 | 62.5 | 62.9 | 2.3 | 60.3 | 0.80 | 0.79–0.80 | 23.4 |
| chandr | 2634 | 67.9 | 68.2 | 1.4 | 66.4 | 0.87 | 0.86–0.88 | 25.8 |
| brenth | 3167 | 77.0 | 77.4 | 1.5 | 74.9 | 0.99 | 0.98–1.00 | 24.3 |
| **rmodab** | **2153** | **78.0** | **78.6** | **2.3** | **75.3** | **1.00** | **1.00–1.00** | **36.3** |
| brentq | 3227 | 78.4 | 78.6 | 1.6 | 75.5 | 1.01 | 0.99–1.02 | 24.3 |
| brent | 3229 | 82.7 | 82.9 | 2.6 | 79.4 | 1.06 | 1.02–1.08 | 25.6 |
| zhang | 3884 | 85.8 | 87.2 | 6.8 | 81.6 | 1.10 | 1.10–1.10 | 22.1 |
| ridders | 3489 | 86.3 | 86.9 | 2.1 | 83.9 | 1.11 | 1.10–1.13 | 24.7 |
| bdqrf | 3503 | 98.8 | 98.8 | 1.5 | 95.9 | 1.27 | 1.25–1.28 | 28.2 |
| abkk | 5080 | 115.0 | 115.6 | 3.6 | 111.4 | 1.47 | 1.45–1.48 | 22.6 |
| toms748 | 3482 | 118.6 | 118.8 | 2.5 | 114.4 | 1.52 | 1.50–1.55 | 34.1 |
| blendtf | 6322 | 124.0 | 124.7 | 3.2 | 119.9 | 1.59 | 1.57–1.63 | 19.6 |
| illinois | 5319 | 140.4 | 140.7 | 2.9 | 136.8 | 1.80 | 1.79–1.80 | 26.4 |
| muller | 4371 | 144.9 | 145.4 | 2.8 | 141.6 | 1.86 | 1.83–1.87 | 33.2 |
| itp | 3925 | 169.5 | 170.1 | 3.1 | 165.4 | 2.17 | 2.17–2.18 | 43.2 |
| barycentr | 8605 | 170.3 | 170.7 | 4.0 | 165.4 | 2.18 | 2.16–2.20 | 19.8 |
| pegasus | 5995 | 190.9 | 191.2 | 3.4 | 186.1 | 2.45 | 2.43–2.45 | 31.8 |
| bisection | 10130 | 215.4 | 215.6 | 4.5 | 208.9 | 2.76 | 2.71–2.81 | 21.3 |
| A&B | 13968 | 367.7 | 370.7 | 13.6 | 355.0 | 4.71 | 4.67–4.77 | 26.3 |
| rbp | 24279 | 731.8 | 737.5 | 22.0 | 710.6 | 9.38 | 9.18–9.67 | 30.1 |
| false pos | 89207 | 2092.0 | 2102.1 | 34.1 | 2055.8 | 26.80 | 26.66–26.98 | 23.5 |

rmodab is called as `call rmodab(f, ax, bx, ...)`, with the code in `src/rmodab_module.F90` as shipped.
The solvers of Roots-Fortran (`src/root_module.F90`, an unchanged copy of its master branch, commit 42c1a53)
are called through `solver%find_root`, after the same steps that `solver%solve` takes: both ends are evaluated
and checked for a root and for a sign change, and a solver that fails is followed by bisection. The solver
objects are initialised once. All methods count their evaluations in the test function.

Most methods take 20–35 ns per evaluation, test function included, so the times mostly follow the
number of evaluations. rmodab needs 18 % fewer evaluations than Chandrupatla (2153 against 2634) and 19 % fewer
than modab (2667), but each costs 36.3 ns against 25.8 ns and 23.4 ns, so with these cheap test functions it takes longer
(Rel 0.87 for chandr and 0.80 for modab). `brenth` takes 1 % less time too, and `brentq` about the same. Methods with a
costlier iteration (`toms748`, `itp`, `muller`) need more time per evaluation.

Without the steps for flat and steep roots, rmodab needs 2400 evaluations. Timed in turn with the current
version, it took about 7 % less time on this set: the step for flat roots adds 2–3 % and the step for steep roots about 5 %.
The step for steep roots changes only two cases here, by one evaluation each (10 → 11 and 17 → 16). About two thirds
of its time goes to 9 cases with slow interpolation steps, where it fits the exponent: up to 0.5 µs
per case. In 36 cases, the two steps cost 0.05–0.5 µs more than they save. The four flat roots that took bisection
35 evaluations or more are faster by 28–71 %.

### Time through the library API

| Method | Evals | `find_root` median | `solve` median | `root_scalar` median |
|---|--:|--:|--:|--:|
| modab | 2667 | 62.5 | 719.2 | 1485.3 |
| chandr | 2634 | 67.9 | 716.0 | 1486.3 |
| brenth | 3167 | 77.0 | 721.6 | 1499.0 |
| **rmodab** | **2153** | **78.0** | **87.2** | **90.8** |
| brentq | 3227 | 78.4 | 727.4 | 1494.1 |
| brent | 3229 | 82.7 | 730.6 | 1505.3 |
| zhang | 3884 | 85.8 | 737.3 | 1502.1 |
| ridders | 3489 | 86.3 | 731.8 | 1499.4 |
| bdqrf | 3503 | 98.8 | 737.2 | 1514.1 |
| abkk | 5080 | 115.0 | 756.4 | 1541.1 |
| toms748 | 3482 | 118.6 | 767.1 | 1540.2 |
| blendtf | 6322 | 124.0 | 786.2 | 1559.4 |
| illinois | 5319 | 140.4 | 792.1 | 1573.3 |
| muller | 4371 | 144.9 | 789.1 | 1572.1 |
| itp | 3925 | 169.5 | 820.6 | 1600.7 |
| barycentr | 8605 | 170.3 | 827.8 | 1605.8 |
| pegasus | 5995 | 190.9 | 835.7 | 1616.0 |
| bisection | 10130 | 215.4 | 865.7 | 1654.9 |
| A&B | 13968 | 367.7 | 1076.2 | 1856.8 |
| rbp | 24279 | 731.8 | 1442.8 | 2228.6 |
| false pos | 89207 | 2092.0 | 3399.7 | 4191.5 |

These are medians in µs for the ways a user can call Roots-Fortran:

* **`find_root`**: the table above.
* **`solve`**: a solver object allocated and initialised once, then
  `call solver%solve(ax, bx, ..., bisect_on_failure=.true.)` for every case.
* **`root_scalar`**: `call root_scalar(root_method_xxx, f, ax, bx, ..., bisect_on_failure=.true.)`.

rmodab has a single way, so its three numbers are the same call, timed in turn with the other methods in the
three sets of runs. Its time was 12 % and 16 % longer in the sets with `solve` and `root_scalar`, so the differences between the
columns are somewhat larger than the cost of the calls themselves.

In Roots-Fortran, `solve` and `root_scalar` have a fixed cost per call that is far larger than the solvers'
own work: about 2.9 µs and 6.4 µs here, against 0.3–0.4 µs for an average solution. The causes:

* `solve` contains a wrapper function used only by the bisection fallback, but gfortran sets up
  its trampoline on the stack on every call. On Windows, making it executable is a system
  call (`__enable_execute_stack`): about 3 µs.
* `root_scalar` passes another internal wrapper to the solver, with the same cost, and then calls `solve`.
* `root_scalar` allocates the solver on the heap: about 40 ns.

This is the cost of the common interface of the library, not of its methods, and it depends on the compiler and the
system. Until 01.01.2027, this folder held a copy of `root_module.F90` without the wrappers, and with RModAB as its
`modab` method. There, the fixed cost was 9 ns per call of `solve`, 28 ns of `root_scalar` with the `root_method_xxx`
constant and 48 ns with the name of the method: 3 %, 7 % and 12 % of the time of rmodab on this set. The method takes
the same steps there and in the module of its own. Timed in turn with rmodab in the runs of the first table, that `modab`
took 80.3 µs through `solve`: 3 % more (2–4 % over the 5 runs). Nothing was found per evaluation: the function
is called through a pointer in both.

### Setup

* Intel Core i7-1065G7 @ 1.30 GHz, 16 GB RAM, Windows 11 Home 10.0.26300, on mains power.
* GNU Fortran (GCC) 16.2.0, MSYS2 UCRT64, with the flags of fpm `--profile release`:
  `-O3 -funroll-loops -fcoarray=single -fimplicit-none`, linked with `-static`
* Source: rmodab with the steps for flat and steep roots, 2027-01-02; Roots-Fortran master, 2026-12-13

The timing program takes the problems of `root_tests`. `problems` and `func` are moved
into a module, so that passing `func` costs no trampoline. The case list `ns = [...]` is
assigned only when it is requested, instead of allocated on every function evaluation.
The timing loop above replaces the `cpu_time` call around a single solve, which is too
coarse to measure (the `runs/sec` column of `root_tests` shows `Infinity`).
