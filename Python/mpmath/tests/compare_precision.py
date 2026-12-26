"""
Incremental against fixed precision of f in find_root_mp (vary_prec), on mpmath and
gmpy2: evaluations and times.

Usage: python tests/compare_precision.py 60 100 300 1000 > results/Compare-precision.md
"""
import sys
import time

import gmpy2
import mpmath
from mpmath import mp, mpf
from bench_common import gmpy2_problems
from modab_rational import find_root_mp, get_evaluation_count_mp
from ModAB_test import all_problems

# Functions that take longer: name, f, bracket
FUNCTIONS = [
    ('cos(x) - x', lambda x: mp.cos(x) - x, 0, 1),
    ('gamma(x) - 3', lambda x: mp.gamma(x) - 3, 2, 5),
    ('besselj(0, x)', lambda x: mp.besselj(0, x), 2, 3),
    ('hyp2f1(1/3, 2, 3, x) - 1.2', lambda x: mp.hyp2f1(mpf(1)/3, 2, 3, x) - 1.2, 0.1, 0.9),
    ('polylog(3, x) - 0.5', lambda x: mp.polylog(3, x) - 0.5, 0.1, 0.9),
    ('zeta(x) - 2', lambda x: mp.zeta(x) - 2, 1.2, 3),
]
GMPY2_FUNCTIONS = [
    ('cos(x) - x', lambda x: gmpy2.cos(x) - x, 0, 1),
    ('gamma(x) - 3', lambda x: gmpy2.gamma(x) - 3, 2, 5),
    ('jn(0, x)', lambda x: gmpy2.jn(0, x), 2, 3),
    ('erf(x) - 0.5', lambda x: gmpy2.erf(x) - 0.5, 0, 2),
    ('zeta(x) - 2', lambda x: gmpy2.zeta(x) - 2, 1.2, 3),
]


def measure(problems, seconds, **kwargs):
    """Evaluations and best time with fixed and with incremental precision"""
    evals, best = [0, 0], [float('inf')]*2
    start = time.perf_counter()
    runs = 0
    while runs < 2 or (time.perf_counter() - start < seconds and runs < 500):
        for k in (0, 1):
            n = 0
            t0 = time.perf_counter()
            for f, a, b in problems:
                find_root_mp(f, a, b, vary_prec=bool(k), **kwargs)
                n += get_evaluation_count_mp()
            best[k] = min(best[k], time.perf_counter() - t0)
            evals[k] = n
        runs += 1
    return evals, best


def row(label, dps, evals, best, unit):
    print(f'| {label} | {dps} | {evals[0]} | {evals[1]} | {best[0]*unit:.3f} '
          f'| {best[1]*unit:.3f} | {best[1]/best[0]:.2f} |', flush=True)


def main():
    sys.stdout.reconfigure(encoding='utf-8')
    digits = [int(s) for s in sys.argv[1:]] or [60, 100, 300, 1000]
    print('# find_root_mp with incremental and with fixed precision of f\n')
    print('By default (`vary_prec=True`), f is evaluated at a lower precision while the')
    print('bracket is wide. With `vary_prec=False`, all evaluations are at the working')
    print('precision. Below 51 digits the two are the same. Best times, including f.\n')
    print(f'mpmath {mpmath.__version__}, backend: {mpmath.libmp.BACKEND}, '
          f'gmpy2 {gmpy2.version()} ({gmpy2.mpfr_version()}), '
          f'Python {sys.version.split()[0]}.\n')
    header = ('Digits | Evals, fixed | Evals, incremental | Fixed, {0} | Incremental, {0} | Ratio |\n'
              '|---|---:|---:|---:|---:|---:|---:|')
    print('## The 101 problems of ModAB_test.py\n')
    print('These functions take little time, and most of the evaluations are in the')
    print('problems where the solver has to bisect.\n')
    print('| Library | ' + header.format('s'))
    problems = [[(p.f, p.a, p.b) for p in s] for s in (all_problems, gmpy2_problems())]
    for name, ps, kw in (('mpmath', problems[0], {}),
                         ('gmpy2', problems[1], {'ctx': gmpy2})):
        for dps in digits:
            row(name, dps, *measure(ps, 2, dps=dps, **kw), 1)
    for name, functions, kw in (('mpmath', FUNCTIONS, {}),
                                ('gmpy2', GMPY2_FUNCTIONS, {'ctx': gmpy2})):
        print(f'\n## Single functions on {name}\n')
        print('| f | ' + header.format('ms'))
        for label, *p in functions:
            for dps in digits:
                row(f'`{label}`', dps, *measure([p], 0.3, dps=dps, **kw), 1000)


if __name__ == '__main__':
    main()
