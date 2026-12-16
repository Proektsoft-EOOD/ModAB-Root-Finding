# Rational ModAB for mpmath

A port of the 4-point rational ModAB (`C#/Root/Solvers/RModAB.cs`) to mpmath, as a
proposed replacement for `mpmath.calculus.optimization.ModAB`, with checks against
the C# code and benchmarks on the 101 problems.

## Files

| File | What it is |
|---|---|
| `modab_rational.py` | The proposed `ModAB` class and its helpers (`_rational_step3`, `_rational_step4`, `_curvature_changes_sign`, ...). Works with `findroot(f, (a, b), solver=ModAB)` in any mpmath. |
| `modab_old.py` | `ModAB` as in mpmath master (da32e879), for comparison. |
| `mpmath_modab.patch` | The same change as a patch against mpmath master (da32e879): `mpmath/calculus/optimization.py` and new tests in `mpmath/tests/test_rootfinding.py`. The tests use only `findroot` and cover every changed line, as mpmath's CI requires (`diff-cover --fail-under=100`). Apply with `git apply`. |
| `ref_rmodab.py` | Line-by-line float port of `RModAB.cs`, used as the reference. |
| `compare_with_csharp.py` → `Compare-with-CSharp.md` | The port against the C# reference: step formulas, exactness on the models, whole runs in doubles. |
| `bench_common.py` | Shared driver and grading for the benchmarks. |
| `bench_old_vs_new.py` → `Benchmark-old-vs-new.md` | Old vs new ModAB at 30, 100, 300 and 1000 digits. |
| `bench_all_solvers.py` → `Benchmark-all-solvers.md` | Bisect, Illinois, Pegasus, Anderson, Ridder, Brent, old and new ModAB at the same precisions, step cap 4·prec + 400. |
| `bench_all_solvers.py --maxsteps 10000` → `Benchmark-all-solvers-maxsteps10000.md` | The same with a fixed maxsteps = 10000 for all solvers; a run stopped there is graded on the x that `findroot(..., maxsteps=10000)` would return. |
| `ModAB_test.py` | The 101 problems (existing file; the benchmarks import `all_problems` from it). |

Run from this folder with mpmath installed:

```sh
python compare_with_csharp.py > Compare-with-CSharp.md
python bench_old_vs_new.py 30 100 300 1000 > Benchmark-old-vs-new.md
python bench_all_solvers.py 30 100 300 1000 > Benchmark-all-solvers.md
python bench_all_solvers.py --maxsteps 10000 30 100 300 1000 > Benchmark-all-solvers-maxsteps10000.md
```

The 1000-digit runs take a few minutes, mostly in Bisection and Brent.

## The port

The algorithm is that of `RModAB.cs`: switching bisection, the Anderson-Björck
phase with the 4-point rational step (3-point while one side has no dropped
endpoint, the AB secant across an inflection), the 0.7·d clamp, the closing step,
the plateau test, the halving margin and the residual-progress fallback (42×, 4× for
at most 3 steps). In doubles (mpmath's `fp` context) it takes exactly the same
number of evaluations as the C# code on all the test functions in
`Compare-with-CSharp.md`.

### Float safeguards that mpmath does not need

An mpf has an unbounded exponent: no overflow, no underflow, no subnormals. The
guards that exist only for the range of doubles are dropped:

| C# | mpmath |
|---|---|
| Residuals scaled by 1/y2 (q1, ql, qr) and distances by 1/w, so that products do not underflow or overflow | Removed. The steps are written with the raw residuals and distances, with a single division: `t = w·C·u·(w+v) / (B·u·(w+u) + A·v·(w+v))`, `A = yr·(yl·(y2−y1)·u + (yl−y1)·y2·w)`, `B = yl·(y1·(y2−yr)·w + yr·(y2−y1)·v)`, `C = y1·(yl·(y2−yr)·(w+u) + yr·(y2−yl)·v)`. |
| `!IsFinite(1/y2)` (zero or subnormal y2) | Removed. An AB-scaled residual cannot reach 0: the AB factor is > 0 and nothing underflows. |
| `IsFinite(dy)`, `k·|ym| + k·|y3|` in the switching test | Removed. With infinite residuals the test gives NaN, and comparisons with NaN are false, so it does not switch. |
| `SafeSecant` with overflow-safe `|y1| + |y2|` | One NaN check, for both residuals infinite. |
| `!IsFinite(t)` | An explicit `den == 0` check plus `isfinite(t)`: mpf raises `ZeroDivisionError` on x/0 instead of giving inf, but it does have inf and NaN (e.g. `log(0) = -inf` at an endpoint). |

mpf still rounds, so the rounding guards stay: the clamp of a step to the bracket,
the reuse of the stored residual when a point rounds onto an endpoint, and the
closing step.

In the `fp` context (doubles) the unscaled steps can overflow or underflow for
extreme magnitudes (about |y|³·w⁴ beyond 1e±308); they then fall back to the AB
secant. On badly conditioned random inputs in doubles the unscaled 4-point step is
about as accurate as the scaled one (2e-10 against 1e-10 of w at worst), and the
0.7·d clamp bounds the damage either way.

The 42× residual rule is justified in C# by double underflow (2^(1074/200)). That
does not hold for mpf, but the constant is kept as tuned.

### Other changes against the old mpmath ModAB

- True residuals are kept apart from the AB-scaled ones. The old code reused the
  scaled `fa`/`fb` as the residual of a point clamped onto an endpoint.
- The closing step uses findroot's tolerance, `tol·max(1, |x|)`.
- `maxsteps = max(200, 2·prec + mag(b − a))`. The fixed 200 was too small at high
  precision (old ModAB needs more on 19–22 of the 101 problems from 100 digits up).
- A zero residual ends the iteration; a NaN residual raises `ValueError` (before,
  a NaN could end as a silently returned "root").
- Magnitudes use the built-in `abs()`, as the other solvers in `optimization.py`
  do, instead of `ctx.fabs`: for an mpf, `abs()` calls `mpf.__abs__`, that is
  `mpf_abs` at the context's precision, without converting the argument first.

## Results in short

See `Benchmark-old-vs-new.md` and `Benchmark-all-solvers.md` for the full tables.

- New vs old ModAB: 9–12 % fewer evaluations on the ~80 superlinear problems and
  about 2 % fewer on the ~20 bisection-bound ones, at 30 to 1000 digits; better on
  68–70 problems, worse on 3–5 (by 1–4 evaluations, except f100 at 1000 digits).
- Against the other bracketing solvers of mpmath: only Bisection, Brent and ModAB
  solve all 101 problems; Illinois, Pegasus, Anderson and Ridder fail on 14–23
  (multiple roots, flat functions, discontinuities). On the problems all solve, the
  new ModAB needs about 30–40 % fewer evaluations than Ridder, Illinois, Pegasus and
  Anderson, and about half as many as Brent at high precision. It is the only one
  that never needs more steps than its default maxsteps.
- With maxsteps = 10000 for all, the picture is the same: the solvers that fail
  do so by stopping on a small residual, not for lack of steps. Anderson runs into
  the 10000 steps on 8–9 problems (x^n − 0.001, f100, f39 at 1000 digits) and
  Illinois and Pegasus on 1–2; the others never reach it.
