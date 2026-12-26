"""Shared driver for the mpmath benchmarks on the 101 problems of ModAB_test.py."""
import os, sys, time, types
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'code'))

from mpmath import mp, mpf

try:
    import gmpy2
except ImportError:  # the gmpy2 columns are left out
    gmpy2 = None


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


class _Gmpy2Functions:
    """mpmath's mp as ModAB_test.py uses it, with the functions of gmpy2."""
    pi = property(lambda self: gmpy2.const_pi())
    e = property(lambda self: gmpy2.exp(1))
    inf = property(lambda self: gmpy2.inf())

    def __getattr__(self, name):  # sin, cos, exp, log, sqrt, ...
        f = getattr(gmpy2, name)
        setattr(self, name, f)
        return f


def gmpy2_problems():
    """
    The problems of ModAB_test.py with gmpy2 instead of mpmath: the same
    source, with mp and mpf replaced.
    """
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'ModAB_test.py')
    with open(path, encoding='utf-8') as fh:
        source = fh.read()
    line = 'from mpmath import mp, mpf, findroot\n'
    if line not in source:
        raise RuntimeError('ModAB_test.py does not import mpmath as expected')
    module = types.ModuleType('ModAB_test_gmpy2')
    module.mp, module.mpf = _Gmpy2Functions(), gmpy2.mpfr
    sys.modules[module.__name__] = module
    exec(compile(source.replace(line, '\n'), module.__name__, 'exec'),
         module.__dict__)
    return module.all_problems


def to_mpf(y):
    """The mpfr y as an mpf, exactly if mp.prec has enough bits."""
    if not gmpy2.is_finite(y):
        return mpf(str(y))
    man, exp = y.as_mantissa_exp()
    return mpf((int(man), int(exp)))


def solve_gmpy2(find_root_mp, get_count, p, r):
    """
    find_root_mp with ctx=gmpy2 on the problem p of gmpy2_problems(), as a
    result of solve(). r is the result of solve() for the ModAB class on
    mpmath. With the same evaluations and the same root as r, the status is
    that of r. Otherwise the root is graded with the f of gmpy2, which must
    change sign within one unit in the last place of the returned precision
    (find_root_mp returns the root already rounded to it).
    """
    prec = mp.prec
    with gmpy2.context(precision=prec):
        t0 = time.perf_counter()
        x = find_root_mp(p.f, p.a, p.b, ctx=gmpy2)
        dt = time.perf_counter() - t0
        n = get_count()
    y = to_mpf(x)
    same = n == r['n'] and y == +r['x']
    status = r['status']
    if not same:
        with gmpy2.context(precision=prec + 20):
            d = gmpy2.div_2exp(max(gmpy2.mpfr(1), abs(x)), prec - 1)
            status = 'ok' if sign_change_within(p.f, x, d) else 'fail'
    return dict(r, x=y, n=n, status=status, t=dt, same=same)
