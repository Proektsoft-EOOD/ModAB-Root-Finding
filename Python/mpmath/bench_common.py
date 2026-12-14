"""Shared driver for the mpmath benchmarks on the 101 problems of ModAB_test.py."""
import os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from mpmath import mp, mpf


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


def solve(cls, p, cap, grade_capped=False):
    """
    Drive the solver's generator as findroot does: prec += 20,
    tol = eps*2**10, stop when error < tol*max(1, |x|) or when the generator
    ends, but with the step cap given (instead of the solver's maxsteps).
    Only the solver's own evaluations are counted.

    Every result is graded the same way, whatever the solver's own stopping
    test:
      ok    f changes sign (or is 0) within 4*tol*max(1, |x|) of x
      weak  ... within 2**(-prec/2)*max(1, |x|) (about half the digits)
      fail  otherwise, or an exception, or no convergence within the cap
    'over' is True when more steps were taken than the solver's maxsteps.
    With grade_capped, a run stopped by the cap is graded on its last x, as
    findroot(..., maxsteps=cap) would return it, instead of failing; such
    runs are marked 'capped'.
    """
    n = 0
    def g(x):
        nonlocal n
        n += 1
        return p.f(x)
    prec = mp.prec
    try:
        mp.prec += 20
        tol = mp.eps * 2**10
        x, i, status, over, capped = None, 0, None, False, False
        t0 = time.perf_counter()
        try:
            it = cls(mp, g, [mpf(p.a), mpf(p.b)], tol=tol, verbose=False)
            default_cap = it.maxsteps
            for x, err in it:
                i += 1
                if err < tol * max(1, abs(x)):
                    break
                if i >= cap:
                    capped = True
                    if not grade_capped:
                        status = 'fail'
                    break
            over = i > default_cap
        except Exception:
            status = 'fail'
        dt = time.perf_counter() - t0
        if status is None:
            if x is None:
                status = 'fail'
            else:
                scale = max(1, abs(x))
                if sign_change_within(p.f, x, 4 * tol * scale):
                    status = 'ok'
                elif sign_change_within(p.f, x, mpf(2)**(-mp.prec // 2) * scale):
                    status = 'weak'
                else:
                    status = 'fail'
        return dict(x=None if x is None else +x, n=n, steps=i,
                    status=status, over=over, capped=capped, t=dt)
    finally:
        mp.prec = prec


def step_cap():
    return 4 * mp.prec + 400
