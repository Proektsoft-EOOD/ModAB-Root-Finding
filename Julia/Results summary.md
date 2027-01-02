# Julia benchmark summary

All numbers below come from the benchmark scripts in this directory, run on 31.12.2026 with
Julia 1.13.5 and the registered packages `BracketingNonlinearSolve` v1.17.0 and `Roots` v3.0.18.
The `modAB.jl` of this repository was loaded over the registered one. The scripts can also run
against a local `NonlinearSolve.jl` checkout (`../../NonlinearSolve.jl`): see `Project.toml` /
`setup_env.jl` for the wiring.

Two modAB columns are reported side by side in the same run:

- `RModAB` — the rational modab: `NonlinearSolve.jl/modAB.jl` from this repository, with
  the steps for flat (multiple) and steep roots, as in the C version. The interpolation step is the root of a rational model through four
  points: the ends of the bracket, the retained one with its A&B weight, and the points last
  dropped beyond them (three points while one side has none yet). It is limited to 0.3–1.7 of the
  secant step, and the plain secant is used when the curvature changes sign within the bracket.
  A closing step keeps each point at least `ϵ` away from the ends, so a one-sided convergence
  still closes the bracket. The method returns to bisection when the bracket lags behind, unless
  the residual drops 42 times for up to 7 steps, or 4 times for up to 3 steps. Each return halves
  the switching margin.
  At a flat root, `f ~ c*(x - r)^m`, it finds `m` from its bisection steps, without other evaluations
  of `f`, and solves for `sign(f)*|f|^(1/m)`, which has a simple root there. At a steep root, `m < 1`,
  like that of `cbrt(x)`, it finds `m` from its slow interpolation steps and solves for the same power.
  `sol.resid` is always the residual of `f` itself.
  The file replaces `lib/BracketingNonlinearSolve/src/modAB.jl` in v1.17.0 or SciML master. It
  gives the steps for the solver loop that all bracketing methods share since v1.17.0, so it also
  works in `NewtonBracket(ModAB())`. A `NaN` at an end of the bracket returns `Failure`.
  `tspan`, the residual and `abstol` can have units from `Unitful` or `DynamicQuantities`, also with
  the default tolerance (SciML/NonlinearSolve.jl#1372). They do not change the evaluation points.
  A bracket from `DynamicQuantities` also works with a residual from `Unitful`. The powers at flat
  and steep roots are applied to the numbers, so the units of the residual do not change.
  Units also need small changes in the shared files `common.jl` and `utils.jl`. These are in
  `NonlinearSolve.jl/nonlinearsolve-master.patch`, together with `modAB.jl`, the ForwardDiff
  derivatives through a residual that captures a `Dual`, and the tests. It applies to SciML master
  `f32e2da1` with `git apply`.
  The first line of each results file records the versions and a hash of `modAB.jl`.
- `modAB_rel` — the algorithm exactly as shipped in the latest registered
  `BracketingNonlinearSolve` **v1.12.8** release (SciML tag `BracketingNonlinearSolve-v1.12.8`,
  `c5f0d24f`), vendored by `modab_release.jl` under the name `ModABRelease` so both can run
  in one pass. v1.12.8 already contains the safeguards of SciML/NonlinearSolve.jl#1326, but not
  the fix for f101: its residual test is `|y3| > yMin / 2`, with no cap.

101 test problems (`f01`–`f101`), `abstol = 1e-14`, `maxiters = 200`. f101 is L. Tomov's
counterexample, which the residual test of `RModAB` sends back to bisection. f80 is solved on
[-1, 0.9]. It has thousands of roots, so its counts depend on the last digits of `f`.

## Count of function evaluations — NonlinearSolve.jl solvers

`nonlinearsolve_modab_benchmark.jl` → `BenchmarkResults.txt`

Func | bisect | brent | ridder | alefeld |  ITP | modAB_rel | RModAB
---  | -----: | ----: | -----: | ------: | ---: | --------: | ----:
SUM  |   4941 |  3122 |   4042 |    3628 | 2832 |      2145 |  1308
AVE  |   48,9 |  30,9 |   40,0 |    35,9 | 28,0 |      21,2 |  13,0
REL  |   378% |  239% |   309% |    277% | 217% |      164% |  100%

Failures: `ridder` runs out of iterations on f40 and f77, and stops on f100 at the midpoint 1,359,
which is not a root. `RModAB` solves all 101. `modAB_rel` hits
`maxiters = 200` on f101 (201 evaluations); the point it returns is within 1e-41 of the root,
but the solve ends with `ReturnCode.MaxIters`.

## Count of function evaluations — Roots.jl solvers vs. modAB

`roots_modab_benchmark.jl` → `BenchmarkResultsRoots.txt`

Func | bisect | brent | ridder | alefeld |  ITP |  A42 | modAB_rel | RModAB
---  | -----: | ----: | -----: | ------: | ---: | ---: | --------: | ----:
SUM  |   4789 |  1954 |   3234 |    1823 | 2569 | 2064 |      2145 |  1308
AVE  |   47,4 |  19,3 |   32,0 |    18,0 | 25,4 | 20,4 |      21,2 |  13,0
REL  |   366% |  149% |   247% |    139% | 196% | 158% |      164% |  100%

Failures: `ridder` returns `NaN` on f72 and f73; on f100 `alefeld` and `A42` return `NaN`,
while `brent`, `ridder` and `ITP` return the right endpoint `ℯ`, which is not a root.
`modAB_rel` hits `maxiters` on f101, as above.

Across the 101 problems `RModAB` and `modAB_rel` differ on 87 evaluation counts. `RModAB` is
cheaper on 79 of them and needs more on 8: one more on f15, f17, f23, f42, f60, f65 and f82, two
more on f76. The problems with flat roots account for most of the difference, 648 of the 837
evaluations, including f101, 201→47. The two with steep roots account for 78.

The step for flat roots lowers the total from 1889 to 1386. It needs fewer evaluations on 16 problems
(f24–f29, f37, f43–f45, f72–f75, f83 and f101) and the same number on the other 85. The step for steep
roots lowers it further to 1308: f36 takes 8 evaluations instead of 55 and f100 takes 12 instead of 43,
with the same number on the other 99. The maximum is 53 evaluations. On 1,7 million random problems
with simple, flat and steep roots, it evaluates `f` at the same points as `C/src/ModAB.c` with the
stopping rule of this version, if both use the same `exp` and `log`. Those of Julia round differently,
which changes the points in 0,3 % of the runs.

## Wall-clock time — NonlinearSolve.jl solvers

`NonlinearSolve.jl/nonlinearsolve_modab__speed_benchmark.jl` → `NonlinearSolve.jl/Benchmark Results.txt`

Median of `@belapsed` over `solve()` only, with the problem constructed outside the
timing loop. Each entry is the smallest of the medians from two runs, on mains power, with 0.2 s
per problem.

Func | bisect   |  brent   | ridder   | alefeld |   ITP   | modAB_rel |  RModAB
---- | -------: | -------: | -------: | ------: | ------: | --------: | ------:
SUM  |  54,0 μs | 101,8 μs | 67,4 μs* | 99,2 μs | 81,7 μs |   34,7 μs | 35,0 μs
AVE  |   534 ns |   1008 ns |  668 ns* |  982 ns |  809 ns |    344 ns |  346 ns
REL  |     154% |     291% |    193%* |    284% |    234% |      99% |    100%

\* The total of `ridder` includes the three problems that it does not solve.

These functions are very cheap, so the solver itself takes most of the time. `RModAB` needs 39 % fewer
evaluations than the v1.12.8 release. It takes 1 % more time over all 101 problems, and 8 % more
without f101. It is faster on 20 problems, within ±3 % on 4 and slower on 77; the largest are
f37 (126 ns → 403 ns), f92 (219 ns → 513 ns) and f27 (91 ns → 198 ns). Per function evaluation the
release costs 16,2 ns and `RModAB` 26,7 ns. The more expensive the function, the closer the time gets
to the ratio of the evaluations (1308 to 2145).

Timed side by side in one process, the version with the step for flat roots takes about 5 % more time on
these problems than the one without it, or the same time if `f` is not inlined into the solver. The fits
cost the most for functions that look flat only from far away, like `x^n - c` in f92–f99. The step pays
off if an evaluation takes about 3 ns more.

Timed the same way, the step for steep roots takes about the same time over all problems, because f36
takes about a third of the time and f100 about a half, and 2 % more on the median problem. It costs the
most, 15–90 %, on f34, f35, f80 and f89, where slow interpolation steps look like those at a steep root.

Timed in the same process, the shared loop of v1.17.0 is about 5 % slower than the same method with
its own loop.
