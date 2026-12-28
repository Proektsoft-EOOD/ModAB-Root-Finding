# Julia benchmark summary

All numbers below come from the benchmark scripts in this directory, run on 26.12.2026 with
Julia 1.13.5 and the registered packages `BracketingNonlinearSolve` v1.17.0 and `Roots` v3.0.18.
The `modAB.jl` of this repository was loaded over the registered one. The scripts can also run
against a local `NonlinearSolve.jl` checkout (`../../NonlinearSolve.jl`): see `Project.toml` /
`setup_env.jl` for the wiring.

Two modAB columns are reported side by side in the same run:

- `RModAB` — the rational modab: `NonlinearSolve.jl/modAB.jl` from this repository, simplified on
  26.12.2026 like the other languages. The step is the root of a rational model through four
  points: the ends of the bracket, the retained one with its A&B weight, and the points last
  dropped beyond them (three points while one side has none yet). It is limited to 0.3–1.7 of the
  secant step, and the plain secant is used when the curvature changes sign within the bracket.
  A closing step keeps each point at least `ϵ` away from the ends, so a one-sided convergence
  still closes the bracket. The method returns to bisection when the bracket lags behind, unless
  the residual drops 42 times for up to 7 steps, or 4 times for up to 3 steps. Each return halves
  the switching margin.
  The file replaces `lib/BracketingNonlinearSolve/src/modAB.jl` in v1.17.0 or SciML master. It
  gives the steps for the solver loop that all bracketing methods share since v1.17.0, so it also
  works in `NewtonBracket(ModAB())`. A `NaN` at an end of the bracket returns `Failure`.
  `tspan`, the residual and `abstol` can have units from `Unitful` or `DynamicQuantities`, also with
  the default tolerance (SciML/NonlinearSolve.jl#1372). They do not change the evaluation points.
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
SUM  |   4941 |  3122 |   4042 |    3628 | 2832 |      2145 |  1889
AVE  |   48,9 |  30,9 |   40,0 |    35,9 | 28,0 |      21,2 |  18,7
REL  |   262% |  165% |   214% |    192% | 150% |      114% |  100%

Failures: `ridder` runs out of iterations on f40 and f77, and stops on f100 at the midpoint 1,359,
which is not a root. `RModAB` solves all 101. `modAB_rel` hits
`maxiters = 200` on f101 (201 evaluations); the point it returns is within 1e-41 of the root,
but the solve ends with `ReturnCode.MaxIters`.

## Count of function evaluations — Roots.jl solvers vs. modAB

`roots_modab_benchmark.jl` → `BenchmarkResultsRoots.txt`

Func | bisect | brent | ridder | alefeld |  ITP |  A42 | modAB_rel | RModAB
---  | -----: | ----: | -----: | ------: | ---: | ---: | --------: | ----:
SUM  |   4789 |  1954 |   3234 |    1823 | 2569 | 2064 |      2145 |  1889
AVE  |   47,4 |  19,3 |   32,0 |    18,0 | 25,4 | 20,4 |      21,2 |  18,7
REL  |   254% |  103% |   171% |     97% | 136% | 109% |      114% |  100%

Failures: `ridder` returns `NaN` on f72 and f73; on f100 `alefeld` and `A42` return `NaN`,
while `brent`, `ridder` and `ITP` return the right endpoint `ℯ`, which is not a root.
`modAB_rel` hits `maxiters` on f101, as above.

Across the 101 problems `RModAB` and `modAB_rel` differ on 70 evaluation counts. `RModAB` is
cheaper on 62 of them and needs more on 8: one more on f15, f17, f23, f42, f60, f65 and f82, two
more on f76. f101 accounts for most of the difference, 201→56.

The simplified version of 26.12.2026 takes 1 evaluation fewer than the one before it (1890): 5
problems need fewer (one fewer on f21, f23, f33 and f52, four fewer on f81) and 5 need more (one
more on f61, f82, f88 and f89, three more on f76). On 5406 random problems it evaluates `f` at the same points as `Python/Native/ModAB.py`
with the stopping rule of this version.

## Wall-clock time — NonlinearSolve.jl solvers

`NonlinearSolve.jl/nonlinearsolve_modab__speed_benchmark.jl` → `NonlinearSolve.jl/Benchmark Results.txt`

Median of `@belapsed` over `solve()` only, with the problem constructed outside the
timing loop. Each entry is the smallest of the medians from two runs, on mains power, with 0.2 s
per problem.

Func | bisect   |  brent   | ridder   | alefeld |   ITP   | modAB_rel |  RModAB
---- | -------: | -------: | -------: | ------: | ------: | --------: | ------:
SUM  |  53,3 μs | 100,7 μs | 67,3 μs* | 98,8 μs | 81,4 μs |   34,3 μs | 33,4 μs
AVE  |   528 ns |   997 ns |  667 ns* |  978 ns |  805 ns |    340 ns |  331 ns
REL  |     160% |     301% |    201%* |    296% |    243% |      103% |    100%

\* The total of `ridder` includes the three problems that it does not solve.

`RModAB` is 2,6 % faster than the v1.12.8 release over all 101 problems, and 8,1 % slower
without f101. It is faster on 19 problems, within ±3 % on 11 and slower on 71; the largest are
f11 (85 ns → 183 ns), f42 (96 ns → 183 ns) and f10 (116 ns → 196 ns). Per function evaluation the
release costs 16,0 ns and `RModAB` 17,7 ns. These functions are very cheap. The more expensive
the function, the closer the time gets to the ratio of the evaluations (1889 to 2145).

Timed in the same process, the shared loop of v1.17.0 is about 5 % slower than the same method with
its own loop, and the simplified method is 2,6 % slower than the one before it.
