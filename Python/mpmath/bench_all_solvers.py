"""
All bracketing solvers of mpmath, plus the old and the proposed ModAB, on the
101 problems.

Usage: python bench_all_solvers.py 30 100 300 1000 > Benchmark-all-solvers.md

See bench_common.solve for how the solvers are driven and graded.
"""
import sys
import time
import mpmath
from mpmath import mp
import mpmath.calculus.optimization as opt
from bench_common import solve, step_cap
from ModAB_test import all_problems
import modab_old, modab_rational

SOLVERS = [
    ('bisect', opt.Bisection), ('illinois', opt.Illinois),
    ('pegasus', opt.Pegasus), ('anderson', opt.Anderson),
    ('ridder', opt.Ridder), ('brent', opt.Brent),
    ('modAB old', modab_old.ModAB), ('modAB new', modab_rational.ModAB),
]
NAMES = [s for s, _ in SOLVERS]


def row(label, values):
    print(f"| {label} | " + " | ".join(str(v) for v in values) + " |")


def run(dps, maxsteps=None):
    mp.dps = dps
    cap = maxsteps or step_cap()
    res = {s: [solve(cls, p, cap, grade_capped=bool(maxsteps)) for p in all_problems]
           for s, cls in SOLVERS}
    # The new ModAB is timed through find_root_mp, which gives the same root
    # and evaluations as the class.
    for p, r in zip(all_problems, res['modAB new']):
        t0 = time.perf_counter()
        x = modab_rational.find_root_mp(p.f, p.a, p.b)
        r['t'] = time.perf_counter() - t0
        if modab_rational.get_evaluation_count_mp() != r['n'] or x != +r['x']:
            raise AssertionError(f"find_root_mp differs from ModAB on {p.name}")
    common = [k for k in range(len(all_problems))
              if all(res[s][k]['status'] == 'ok' for s in NAMES)]

    print(f"## {dps} digits (solver precision {mp.prec + 20} bits)\n")
    print("| | " + " | ".join(NAMES) + " |")
    print("|---|" + "---:|" * len(NAMES))
    row(f"evals on the {len(common)} problems all solve", [sum(res[s][k]['n'] for k in common) for s in NAMES])
    row("evals, all 101", [sum(r['n'] for r in res[s]) for s in NAMES])
    row("ok", [sum(r['status'] == 'ok' for r in res[s]) for s in NAMES])
    row("weak", [sum(r['status'] == 'weak' for r in res[s]) for s in NAMES])
    row("fail", [sum(r['status'] == 'fail' for r in res[s]) for s in NAMES])
    if maxsteps:
        row(f"stopped at {maxsteps} steps", [sum(r['capped'] for r in res[s]) for s in NAMES])
    else:
        row("over default maxsteps", [sum(r['over'] for r in res[s]) for s in NAMES])
    row("time, s", [f"{sum(r['t'] for r in res[s]):.2f}" for s in NAMES])
    print()
    star = f"stopped at {maxsteps} steps" if maxsteps else "over default maxsteps"
    print(f"<details><summary>Per problem (w = weak, F = fail, * = {star})</summary>\n")
    print("| func | " + " | ".join(NAMES) + " |")
    print("|---|" + "---:|" * len(NAMES))
    mark = {'ok': '', 'weak': ' w', 'fail': ' F'}
    for k, p in enumerate(all_problems):
        flag = 'capped' if maxsteps else 'over'
        row(p.name, [f"{res[s][k]['n']}{mark[res[s][k]['status']]}{' *' if res[s][k][flag] else ''}"
                     for s in NAMES])
    print("\n</details>\n")
    sys.stdout.flush()


if __name__ == '__main__':
    sys.stdout.reconfigure(encoding='utf-8')
    args = sys.argv[1:]
    maxsteps = None
    if '--maxsteps' in args:
        k = args.index('--maxsteps')
        maxsteps = int(args[k + 1])
        del args[k:k + 2]
    digits = [int(a) for a in args] or [30, 100, 300, 1000]
    print("# Bracketing solvers in mpmath on the 101 problems"
          + (f", maxsteps = {maxsteps}" if maxsteps else "") + "\n")
    print("Each solver's generator is driven as `findroot` drives it (precision + 20")
    print("bits, tol = eps·2^10, stop when the error estimate is below tol·max(1, |x|)")
    if maxsteps:
        print(f"or when the generator ends), with the same fixed maxsteps = {maxsteps} for")
        print("all solvers and precisions. A run stopped there is graded on the x it would")
        print(f"return, as `findroot(..., maxsteps={maxsteps})` does. Counts are the solver's")
        print("own evaluations.\n")
    else:
        print("or when the generator ends), with the same step cap for all, 4·prec + 400,")
        print("instead of each solver's maxsteps. Counts are the solver's own evaluations.\n")
    print("Illinois, Pegasus, Anderson and Ridder stop when |f(x)| < tol, the others")
    print("when the bracket is below tol, so every result is graded the same way:")
    print("**ok** if f changes sign within 4·tol·max(1, |x|) of x, **weak** if within")
    print("2^(-prec/2)·max(1, |x|), **fail** otherwise or on an exception" +
          ("." if maxsteps else " or no"))
    if not maxsteps:
        print("convergence within the cap. *Over default maxsteps* counts the runs that")
        print("needed more steps than the solver's own maxsteps, so they would raise or")
        print("return an unconverged result through `findroot` with its defaults.")
    print()
    print(f"mpmath {mpmath.__version__}, backend: {mpmath.libmp.BACKEND}, "
          f"Python {sys.version.split()[0]}.\n")
    print("Times include the evaluations of f. The new ModAB is timed through")
    print("`modab_rational.find_root_mp`, which gives the same root and evaluations as")
    print("the `ModAB` class (checked on every problem).\n")
    print("Bisect, Illinois, Pegasus, Anderson, Ridder and Brent are those of the")
    print("installed mpmath; the old and the new ModAB are modab_old.py and")
    print("modab_rational.py.\n")
    for d in digits:
        run(d, maxsteps)
