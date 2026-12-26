"""
All bracketing solvers of mpmath and the rational ModAB (RModAB) on the
101 problems, on the numbers of mpmath. The time tables have one more column, for
RModAB on the numbers of gmpy2 (ctx=gmpy2), if gmpy2 is installed.
bench_old_vs_new.py compares RModAB with the old ModAB.

Usage: python tests/bench_all_solvers.py 30 100 300 1000 > results/Benchmark-all-solvers.md

See bench_common.solve for how the solvers are driven and graded.
"""
import sys
import time
import mpmath
from mpmath import mp
import mpmath.calculus.optimization as opt
from bench_common import solve, step_cap, gmpy2, gmpy2_problems, solve_gmpy2
from ModAB_test import all_problems
import modab_rational

SOLVERS = [
    ('bisect', opt.Bisection), ('illinois', opt.Illinois),
    ('pegasus', opt.Pegasus), ('anderson', opt.Anderson),
    ('ridder', opt.Ridder), ('brent', opt.Brent),
    ('RModAB', modab_rational.ModAB),
]
NAMES = [s for s, _ in SOLVERS]
GMPY2 = 'RModAB, gmpy2'
TIME_NAMES = NAMES + ([GMPY2] if gmpy2 else [])  # columns of the time tables


def row(label, values):
    print(f"| {label} | " + " | ".join(str(v) for v in values) + " |")


def run(dps, maxsteps=None):
    mp.dps = dps
    cap = maxsteps or step_cap()
    res = {s: [solve(cls, p, cap, grade_capped=bool(maxsteps)) for p in all_problems]
           for s, cls in SOLVERS}
    # RModAB is timed through find_root_mp, which gives the same root and
    # evaluations as the class.
    for p, r in zip(all_problems, res['RModAB']):
        t0 = time.perf_counter()
        x = modab_rational.find_root_mp(p.f, p.a, p.b)
        r['t_class'], r['t'] = r['t'], time.perf_counter() - t0
        if modab_rational.get_evaluation_count_mp() != r['n'] or x != +r['x']:
            raise AssertionError(f"find_root_mp differs from ModAB on {p.name}")
    differ = []
    if gmpy2:
        res[GMPY2] = [solve_gmpy2(modab_rational.find_root_mp,
                                  modab_rational.get_evaluation_count_mp, p, r)
                      for p, r in zip(gmpy2_problems(), res['RModAB'])]
        differ = [p.name for p, r in zip(all_problems, res[GMPY2]) if not r['same']]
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
    print()
    print("| time, s | " + " | ".join(TIME_NAMES) + " |")
    print("|---|" + "---:|" * len(TIME_NAMES))
    row(f"on the {len(common)} problems all solve",
        [f"{sum(res[s][k]['t'] for k in common):.3f}" for s in TIME_NAMES])
    row("all 101", [f"{sum(r['t'] for r in res[s]):.3f}" for s in TIME_NAMES])
    print()
    t_class = sum(res['RModAB'][k]['t_class'] for k in common)
    print("As a solver of `findroot` (the `ModAB` class, driven like the others) RModAB")
    print(f"takes {t_class:.3f} s on the {len(common)} problems.\n")
    if gmpy2 and not differ:
        print("On gmpy2 RModAB gives the same root and evaluations on all 101 problems.\n")
    elif differ:
        print(f"On gmpy2 the root or the evaluations of RModAB differ on: {', '.join(differ)}.\n")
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
    print("Weak and failed runs have not converged to the root. They usually stop early,")
    print("so the totals for all 101 problems favour the solvers that fail: compare")
    print("the solvers on the problems all of them solve (are ok on).\n")
    print("All solvers run on the numbers of mpmath. Bisect, Illinois, Pegasus, Anderson,")
    print("Ridder and Brent are those of the installed mpmath. RModAB is the")
    print("rational ModAB, timed through `modab_rational.find_root_mp`, which gives the")
    print("same root and evaluations as the `ModAB` class (checked on every problem) in")
    print("less time; the time of the class is below each time table. Times include the")
    print("evaluations of f.\n")
    print("From 51 digits up, RModAB evaluates f at a lower precision while the bracket is")
    print("wide (see Compare-precision.md); the other solvers always use the working precision.\n")
    if gmpy2:
        print(f"*{GMPY2}*, only in the time tables, is `find_root_mp` with `ctx=gmpy2`: the")
        print(f"same solver on the MPFR numbers of gmpy2 {gmpy2.version()} ({gmpy2.mpfr_version()}), with f written")
        print("with the functions of gmpy2. Its gain over RModAB comes from the library.\n")
    for d in digits:
        run(d, maxsteps)
