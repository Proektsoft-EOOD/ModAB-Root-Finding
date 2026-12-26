"""
Reference output of the mpmath RModAB (Python/mpmath/code/modab_rational.py) on the
101 problems of Python/mpmath/tests/ModAB_test.py, in the format of
`modab_mpfr_test <dps> -x`, so the two can be compared with diff. They are the
same (except f78 at 1000 digits, where float(x) depends on the version of mpmath):

    python reference.py 50 > py.txt
    ../bin/modab_mpfr_test 50 -x > c.txt
    diff c.txt py.txt

Each line: name, evaluations, grade, the root as an odd mantissa in hex and a
binary exponent. Grading as in modab_mpfr_test.c.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
for folder in ('code', 'tests'):
    sys.path.insert(0, os.path.join(HERE, '..', '..', 'Python', 'mpmath', folder))

from mpmath import mp, mpf
from modab_rational import find_root_mp, get_evaluation_count_mp
from ModAB_test import all_problems


def sign_change_within(f, x, d):
    """True if f(x) == 0 or f changes sign on [x - d, x + d]."""
    try:
        fx = f(x)
        if fx == 0:
            return True
        lo, hi = f(x - d), f(x + d)
        return (lo <= 0 <= hi) or (hi <= 0 <= lo)
    except Exception:
        return False


def grade(p, x, prec):
    with mp.workprec(prec + 20):
        scale = max(1, abs(x))
        if sign_change_within(p.f, x, mpf(2)**(1 - prec) * scale):
            return 'ok'
        if sign_change_within(p.f, x, mpf(2)**(-mp.prec // 2) * scale):
            return 'weak'
        return 'fail'


def exact(x):
    sign, man, exp, bc = x._mpf_
    if not man:
        return '0 0' if x == 0 else str(x)
    return f"{'-' if sign else ''}{man:x} {exp}"


def main():
    dps = int(sys.argv[1]) if len(sys.argv) > 1 else 30
    mp.dps = dps
    prec = mp.prec
    total = 0
    for p in all_problems:
        try:
            x = find_root_mp(p.f, p.a, p.b)
            g = grade(p, x, prec)
            r = exact(x)
        except ValueError:
            g, r = 'error', 'nan'
        n = get_evaluation_count_mp()
        total += n
        print(p.name, n, g, r)
    print('total', total)


if __name__ == '__main__':
    main()
