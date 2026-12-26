"""
find_root_mp on gmpy2 (ctx=gmpy2) against mpmath, on the 101 problems.

Usage: python tests/compare_gmpy2.py 15 30 100 300 1000 > results/Compare-with-gmpy2.md

The problems are those of ModAB_test.py; for gmpy2 the same source is run with
the functions of gmpy2 in place of mpmath's (bench_common.gmpy2_problems).
"""
import sys
import time

import gmpy2
import mpmath
from mpmath import mp
from bench_common import gmpy2_problems, to_mpf
from modab_rational import find_root_mp, get_evaluation_count_mp
from ModAB_test import all_problems


def run(problems, **kwargs):
    best, results = float('inf'), None
    for _ in range(3):
        t0 = time.perf_counter()
        results = []
        for p in problems:
            x = find_root_mp(p.f, p.a, p.b, **kwargs)
            results.append((x, get_evaluation_count_mp()))
        best = min(best, time.perf_counter() - t0)
    return results, best


def main():
    sys.stdout.reconfigure(encoding='utf-8')
    digits = [int(s) for s in sys.argv[1:]] or [15, 30, 100, 300, 1000]
    print('# find_root_mp on gmpy2 vs mpmath\n')
    print('The 101 problems of ModAB_test.py solved by `modab_rational.find_root_mp` with')
    print("mpmath's `mp` context and with `ctx=gmpy2`, with f written with the functions of")
    print('the same library. *Same* counts the problems with the same evaluations and the')
    print('same root, to the last bit. Times are for all problems, including f, best of 3.\n')
    print(f'mpmath {mpmath.__version__}, backend: {mpmath.libmp.BACKEND}, '
          f'gmpy2 {gmpy2.version()} ({gmpy2.mpfr_version()}), '
          f'Python {sys.version.split()[0]}.\n')
    print('| Digits | Evals mpmath | Evals gmpy2 | Same '
          '| mpmath, s | gmpy2, s | Ratio |')
    print('|---:|---:|---:|---:|---:|---:|---:|')
    problems = gmpy2_problems()
    notes = []
    for dps in digits:
        rm, tm = run(all_problems, dps=dps)
        rg, tg = run(problems, dps=dps, ctx=gmpy2)
        equal = 0
        for p, (x, n), (y, m) in zip(problems, rm, rg):
            with mp.workdps(dps):
                same = n == m and x == to_mpf(y)
            if same:
                equal += 1
            else:
                with mp.workdps(dps + 10):
                    d = abs(x - to_mpf(y))
                    notes.append(f'- {dps} digits, {p.name}: {n} evaluations on mpmath, '
                                 f'{m} on gmpy2; the roots differ by {mpmath.nstr(d, 3)}.')
        print(f'| {dps} | {sum(n for _, n in rm)} | {sum(n for _, n in rg)} '
              f'| {equal} of {len(problems)} | {tm:.4f} | {tg:.4f} '
              f'| {tm/tg:.1f} |', flush=True)
    if notes:
        print('\nNot the same:\n\n' + '\n'.join(notes))


if __name__ == '__main__':
    main()
