"""
pymodab.find_root_mp against the bracketing solvers of mpmath on the 101
problems, in the format of RootBenchmarkSciPy.py.

Usage: python RootBenchmarkMpmath.py [digits] [iterations] > BenchmarkResultsMpmath.md
       (defaults: 30 digits, 20 iterations for the timing)

Every solver is driven as mpmath.findroot drives it: precision + 20 bits,
tol = eps*2**10, stop when the error estimate is below tol*max(1, |x|), with
the same step cap for all, 4*prec + 400, instead of each solver's maxsteps.
RModAB is pymodab.find_root_mp, which does the same. Evaluations are the
solver's own calls to f (findroot evaluates f once more for its own checks).
Illinois, Pegasus, Anderson and Ridder stop when |f(x)| < tol, the others
when the bracket is below tol, so every root is checked the same way: f must
change sign within 4*tol*max(1, |x|) of it, otherwise it counts as failed.
"""
import math
import os
import platform
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "PyModAB", "src"))
sys.path.insert(0, os.path.join(HERE, "mpmath"))

import mpmath
from mpmath import mp, mpf
import mpmath.calculus.optimization as opt
import pymodab
from pymodab import find_root_mp, get_evaluation_count_mp
from bench_common import solve, step_cap
from ModAB_test import all_problems
import modab_old

# RModAB must be last for the relative-factor rows
solvers = [
    ("bisect", opt.Bisection),
    ("illinois", opt.Illinois),
    ("pegasus", opt.Pegasus),
    ("anderson", opt.Anderson),
    ("ridder", opt.Ridder),
    ("brent", opt.Brent),
    ("modAB", modab_old.ModAB),
    ("RModAB", None),
]
NAMES = [name for name, _ in solvers]
MODAB_IDX = len(solvers) - 1


def drive(cls, p, cap):
    """The solver's generator, driven as findroot drives it (for timing)."""
    prec = mp.prec
    try:
        mp.prec += 20
        tol = mp.eps * 2**10
        x = None
        try:
            for i, (x, err) in enumerate(cls(mp, p.f, [mpf(p.a), mpf(p.b)],
                                             tol=tol, verbose=False), 1):
                if err < tol * max(1, abs(x)) or i >= cap:
                    break
        except Exception:
            pass
        return x
    finally:
        mp.prec = prec


def run_one(cls, p, cap):
    """Root, evaluations and status of one solver on one problem."""
    if cls is None:
        # find_root_mp: graded like the others, through the same ModAB class
        import modab_rational
        r = solve(modab_rational.ModAB, p, cap)
        x = find_root_mp(p.f, p.a, p.b)
        n = get_evaluation_count_mp()
        if n != r['n'] or x != +r['x']:
            raise AssertionError(f"find_root_mp differs from ModAB on {p.name}")
        return x, n, r['status']
    r = solve(cls, p, cap)
    return r['x'], r['n'], r['status']


def stats_block(data, col_w, *, integer_vals, failed=None):
    stats = {}
    for stat in ("avg", "median", "min", "max"):
        row = []
        for j in range(len(NAMES)):
            vals = sorted(data[i][j] for i in range(len(data)))
            if stat == "avg":
                row.append(sum(vals) / len(vals))
            elif stat == "median":
                mid = len(vals) // 2
                row.append((vals[mid - 1] + vals[mid]) / 2 if len(vals) % 2 == 0 else vals[mid])
            elif stat == "min":
                row.append(vals[0])
            else:
                row.append(vals[-1])
        stats[stat] = row
    fmt = (lambda v: f"{int(round(v)):>{col_w}}") if integer_vals else (lambda v: f"{v:>{col_w}.4f}")
    for stat_name, row in stats.items():
        print(f"{stat_name.upper():>6}| " + "".join(fmt(v) + "| " for v in row))
    base = stats["avg"][MODAB_IDX]
    print(f"{'FACTOR':>6}| " + "".join(f"{v / base:>{col_w - 1}.3f}x| " for v in stats["avg"]))
    if failed is not None:
        print(f"{'FAILED':>6}| " + "".join(f"{v:>{col_w}}| " for v in failed))
    print()


def common_block(counts, times, ok, col_w=8):
    """Evaluations and times summed over the problems that all solvers solve.

    counts, times: per problem, per solver; ok: per problem, per solver, True
    if the run is not failed. Failed runs usually stop early, so this is the
    fair comparison of the cost of a root.
    """
    common = [i for i in range(len(ok)) if all(ok[i])]
    print(f"Problems all solvers solve ({len(common)} of {len(ok)})")
    print("===")
    print(f"{'Func':>6}| " + "| ".join(f"{name:>{col_w}}" for name in NAMES) + "|")
    print("----- |" + " ------: |" * len(NAMES))
    evals = [sum(counts[i][j] for i in common) for j in range(len(NAMES))]
    ms = [sum(times[i][j] for i in common) for j in range(len(NAMES))]
    print(f"{'EVALS':>6}| " + "".join(f"{int(v):>{col_w}}| " for v in evals))
    print(f"{'FACTOR':>6}| " + "".join(f"{v / evals[MODAB_IDX]:>{col_w - 1}.3f}x| " for v in evals))
    print(f"{'TIME':>6}| " + "".join(f"{v:>{col_w}.2f}| " for v in ms))
    print(f"{'FACTOR':>6}| " + "".join(f"{v / ms[MODAB_IDX]:>{col_w - 1}.3f}x| " for v in ms))
    print()


def cpu_name():
    if sys.platform == "win32":
        try:
            import winreg
            key = winreg.OpenKey(winreg.HKEY_LOCAL_MACHINE,
                                 r"HARDWARE\DESCRIPTION\System\CentralProcessor\0")
            return winreg.QueryValueEx(key, "ProcessorNameString")[0].strip()
        except OSError:
            pass
    return platform.processor() or platform.machine()


def run(dps, iterations):
    mp.dps = dps
    cap = step_cap()
    col_w, cnt_w = 26, 8
    separator = "----- |" + " ------: |" * len(solvers)

    res = [[run_one(cls, p, cap) for _, cls in solvers] for p in all_problems]
    failed = [sum(res[i][j][2] != 'ok' for i in range(len(all_problems)))
              for j in range(len(solvers))]

    print(f"Results (root values, {dps} digits; F: f does not change sign within the tolerance)")
    print("===")
    print(f"{'Func':>4}| " + "| ".join(f"{name:>{col_w}}" for name in NAMES))
    print(separator)
    for p, row in zip(all_problems, res):
        cells = []
        for x, n, status in row:
            s = mp.nstr(x, 20) + ('' if status == 'ok' else ' F')
            cells.append(f"{s:>{col_w}}")
        print(f"{p.name:>4}| " + "| ".join(cells) + "| ")
    print()

    print("Function values  f(root)")
    print("===")
    print(f"{'Func':>4}| " + "| ".join(f"{name:>{col_w}}" for name in NAMES))
    print(separator)
    for p, row in zip(all_problems, res):
        cells = []
        for x, n, status in row:
            try:
                s = mp.nstr(p.f(x), 6)
            except Exception:
                s = "ERR"
            cells.append(f"{s:>{col_w}}")
        print(f"{p.name:>4}| " + "| ".join(cells) + "| ")
    print()

    print("Function evaluations")
    print("===")
    print(f"{'Func':>6}| " + "| ".join(f"{name:>{cnt_w}}" for name in NAMES) + "|")
    print(separator)
    counts = []
    for p, row in zip(all_problems, res):
        counts.append([float(n) for _, n, _ in row])
        print(f"{p.name:>6}| " + "".join(f"{n:>{cnt_w}}| " for _, n, _ in row))
    print(f"{'SUM':>6}| " + "".join(f"{int(sum(c[j] for c in counts)):>{cnt_w}}| " for j in range(len(NAMES))))
    stats_block(counts, cnt_w, integer_vals=True, failed=failed)

    print(f"Execution times  (ms per problem, {iterations} iterations)")
    print("===")
    print(f"{'Func':>6}| " + "| ".join(f"{name:>{cnt_w}}" for name in NAMES) + "|")
    print(separator)
    times = []
    for p in all_problems:
        row = []
        for name, cls in solvers:
            start = time.perf_counter()
            for _ in range(iterations):
                if cls is None:
                    find_root_mp(p.f, p.a, p.b)
                else:
                    drive(cls, p, cap)
            row.append((time.perf_counter() - start) * 1000)
        times.append(row)
        print(f"{p.name:>6}| " + "".join(f"{t:>{cnt_w}.2f}| " for t in row))
    print(f"{'SUM':>6}| " + "".join(f"{sum(t[j] for t in times):>{cnt_w}.2f}| " for j in range(len(NAMES))))
    stats_block(times, cnt_w, integer_vals=False)

    ok = [[status == 'ok' for _, _, status in row] for row in res]
    common_block(counts, times, ok, cnt_w)

    print("#### Notes:\n")
    print(f"Last Run on: {time.strftime('%d.%m.%Y')}  ")
    print(f"{cpu_name()}  ")
    print(f"{platform.system()} {platform.release()}  ")
    print(f"Python Version: {platform.python_version()}  ")
    print(f"mpmath Version: {mpmath.__version__}, backend: {mpmath.libmp.BACKEND}  ")
    print(f"Precision: {dps} digits, solvers work at {mp.prec + 20} bits; "
          f"tol = eps·2^10, step cap 4·prec + 400 = {cap}  ")
    print("modAB: ModAB of mpmath master (da32e879), the Modified Anderson-Björck method before the rational step  ")
    print(f"RModAB: pymodab {pymodab.__version__} `find_root_mp`, the rational modab (RModAB) with the 4-point rational step, on mpmath")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    args = [int(a) for a in sys.argv[1:]]
    dps = args[0] if args else 30
    iterations = args[1] if len(args) > 1 else 20
    print("Detailed Benchmark Results (mpmath)")
    print("===")
    print("pymodab's `find_root_mp` (RModAB in arbitrary precision) is benchmarked against the bracketing solvers of mpmath "
          "in respect to number of evaluations, execution times and reliability:")
    print("* `bisect` - Bisection method")
    print("* `illinois` - Illinois method (Dowell & Jarratt, 1971)")
    print("* `pegasus` - Pegasus method (Dowell & Jarratt, 1972)")
    print("* `anderson` - Anderson-Björck method (1973)")
    print("* `ridder` - Ridder’s method (1979)")
    print("* `brent` - Brent’s method (1973)")
    print("* `modAB` - Modified Anderson-Björck method (Ganchovski & Traykov, 2023), as in mpmath")
    print("* `RModAB` - Rational Modified Anderson-Björck method (Ganchovski & Traykov, 2023; improved 2026 by L.Tomov and N.Ganchovski), pymodab `find_root_mp`")
    print()
    print("All solvers are driven as `mpmath.findroot` drives them: precision + 20 bits, tol = eps·2^10, stop when the error "
          "estimate is below tol·max(1, |x|), with the same step cap for all (4·prec + 400) instead of each solver's maxsteps. "
          "Evaluations are each solver's own calls to f. Illinois, Pegasus, Anderson and Ridder stop when |f(x)| < tol, the others when "
          "the bracket is below tol, so every root is checked the same way: it counts as **failed** (F) unless f changes sign within "
          "4·tol·max(1, |x|) of it. A failed run usually stops early, with few evaluations, so the evaluation and time statistics "
          "favour the solvers with failures; the last table compares the solvers only on the problems that all of them solve.")
    print()
    run(dps, iterations)
