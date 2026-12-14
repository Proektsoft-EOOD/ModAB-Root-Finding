"""
Old ModAB (mpmath master) vs the proposed rational ModAB on the 101 problems.

Usage: python bench_old_vs_new.py 30 100 300 1000 > Benchmark-old-vs-new.md

See bench_common.solve for how the solvers are driven and graded.
"""
import sys
from mpmath import mp
from bench_common import solve, step_cap, mpf
from ModAB_test import all_problems
import modab_old, modab_rational


def run(dps):
    mp.dps = dps
    cap = step_cap()
    rows = [(p, solve(modab_old.ModAB, p, cap), solve(modab_rational.ModAB, p, cap))
            for p in all_problems]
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
    for d in digits:
        run(d)
