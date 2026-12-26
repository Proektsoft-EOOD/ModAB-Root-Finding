"""
Old ModAB, as it was in mpmath, vs the rational ModAB on the 101 problems.

Usage: python tests/bench_old_vs_new.py 30 100 300 1000 > results/Benchmark-old-vs-new.md

See bench_common.solve for how the solvers are driven and graded.
"""
import sys
import time
import mpmath
from mpmath import mp
from bench_common import solve, step_cap, mpf, gmpy2, gmpy2_problems, solve_gmpy2
from ModAB_test import all_problems
import modab_old, modab_rational


def run(dps):
    mp.dps = dps
    cap = step_cap()
    rows = [(p, solve(modab_old.ModAB, p, cap), solve(modab_rational.ModAB, p, cap))
            for p in all_problems]
    # The same new ModAB through find_root_mp (raw mpf values): it must give
    # the same root and evaluations.
    t_fast, mismatch = 0.0, []
    for p, _, n in rows:
        t0 = time.perf_counter()
        x = modab_rational.find_root_mp(p.f, p.a, p.b)
        t_fast += time.perf_counter() - t0
        if (modab_rational.get_evaluation_count_mp() != n['n']
                or x != +n['x']):
            mismatch.append(p.name)
    rows_g = []
    if gmpy2:
        rows_g = [solve_gmpy2(modab_rational.find_root_mp,
                              modab_rational.get_evaluation_count_mp, p, n)
                  for p, (_, _, n) in zip(gmpy2_problems(), rows)]
    solver_prec = mp.prec + 20

    def status(r):
        if r['status'] != 'ok':
            return r['status']
        return '> maxsteps' if r['over'] else ''

    tot_o = sum(o['n'] for _, o, _ in rows)
    tot_n = sum(n['n'] for _, _, n in rows)
    better = sum(n['n'] < o['n'] for _, o, n in rows)
    worse = sum(n['n'] > o['n'] for _, o, n in rows)
    # Bisection-bound: needs at least half as many evaluations as bits.
    half = solver_prec / 2
    fast = [(o, n) for _, o, n in rows if o['n'] < half and n['n'] < half]
    slow = [(o, n) for _, o, n in rows if not (o['n'] < half and n['n'] < half)]

    def pct(a, b):
        return f"{100 * (b - a) / a:+.1f} %"

    fo, fn = sum(o['n'] for o, _ in fast), sum(n['n'] for _, n in fast)
    so, sn = sum(o['n'] for o, _ in slow), sum(n['n'] for _, n in slow)
    print(f"## {dps} digits (solver precision {solver_prec} bits)\n")
    print("| | problems | old | new | change |")
    print("|---|---|---|---|---|")
    print(f"| all | {len(rows)} | {tot_o} | {tot_n} | {pct(tot_o, tot_n)} |")
    print(f"| superlinear | {len(fast)} | {fo} | {fn} | {pct(fo, fn)} |")
    print(f"| bisection-bound | {len(slow)} | {so} | {sn} | {pct(so, sn)} |")
    print()
    n_ok = [sum(r['status'] == 'ok' for r in col) for col in zip(*[(o, n) for _, o, n in rows])]
    n_over = [sum(r['over'] for r in col) for col in zip(*[(o, n) for _, o, n in rows])]
    print(f"New better on {better}, worse on {worse}, same on {len(rows) - better - worse}. "
          f"Solved: old {n_ok[0]}, new {n_ok[1]}. "
          f"More steps than the default maxsteps: old {n_over[0]}, new {n_over[1]}.\n")
    t_old = sum(o['t'] for _, o, _ in rows)
    if gmpy2:
        t_g = sum(r['t'] for r in rows_g)
        print("| time, s | old | new | new, gmpy2 |")
        print("|---|---:|---:|---:|")
        print(f"| all 101 | {t_old:.3f} | {t_fast:.3f} | {t_g:.3f} |\n")
    else:
        print("| time, s | old | new |")
        print("|---|---:|---:|")
        print(f"| all 101 | {t_old:.3f} | {t_fast:.3f} |\n")
    if mismatch:
        print(f"`find_root_mp` differs from the new ModAB on: {', '.join(mismatch)}.\n")
    else:
        print("`find_root_mp` gives the same root and evaluations as the new ModAB "
              "on all 101 problems.\n")
    if gmpy2:
        differ = [f"{p.name} ({r['n']} evaluations, {r['status']})"
                  for p, r in zip(all_problems, rows_g) if not r['same']]
        print("On gmpy2 the root and the evaluations are the same " +
              (f"except on: {', '.join(differ)}.\n" if differ else "on all 101 problems.\n"))
    print("<details><summary>Per problem</summary>\n")
    print("| func | old | new | diff | notes |")
    print("|---|---:|---:|---:|---|")
    for p, o, n in rows:
        notes = []
        if status(o):
            notes.append(f"old {status(o)}")
        if status(n):
            notes.append(f"new {status(n)}")
        if o['status'] == 'ok' and n['status'] == 'ok':
            scale = max(1, abs(o['x']))
            if abs(o['x'] - n['x']) > mpf(2)**(-solver_prec + 60) * scale:
                notes.append(f"different roots {mp.nstr(o['x'], 8)} / {mp.nstr(n['x'], 8)}")
        print(f"| {p.name} | {o['n']} | {n['n']} | {n['n'] - o['n']:+d} | {'; '.join(notes)} |")
    print("\n</details>\n")
    sys.stdout.flush()


if __name__ == '__main__':
    sys.stdout.reconfigure(encoding='utf-8')
    digits = [int(a) for a in sys.argv[1:]] or [30, 100, 300, 1000]
    print("# ModAB in mpmath: old vs rational (4-point)\n")
    print("The 101 problems of ModAB_test.py. Each solver's generator is driven as")
    print("`findroot` drives it (precision + 20 bits, tol = eps·2^10, stop when the")
    print("error estimate is below tol·max(1, |x|)), with the same step cap for both,")
    print("4·prec + 400, instead of each solver's maxsteps. Counts are the solver's")
    print("own evaluations (findroot's extra evaluation of f(a) is left out).")
    print("A problem counts as superlinear when both need fewer evaluations than half")
    print("the bits of precision, otherwise as bisection-bound.\n")
    print("Times include the evaluations of f. The new ModAB is timed through")
    print("`modab_rational.find_root_mp`, which gives the same root and evaluations as the")
    print("`ModAB` class (checked below).\n")
    print("From 51 digits up, it evaluates f at a lower precision while the bracket is")
    print("wide (see Compare-precision.md); the old one always uses the working precision.\n")
    if gmpy2:
        print("*new, gmpy2* is `modab_rational.find_root_mp` with `ctx=gmpy2`: the same solver")
        print(f"on the MPFR numbers of gmpy2 {gmpy2.version()} ({gmpy2.mpfr_version()}), with f written with")
        print("the functions of gmpy2.\n")
    print(f"mpmath {mpmath.__version__}, backend: {mpmath.libmp.BACKEND}, "
          f"Python {sys.version.split()[0]}.\n")
    for d in digits:
        run(d)
