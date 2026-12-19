"""
Reference output of the two Brent solvers of brent_mpfr.c, in mpmath, on the
101 problems, in the format of `modab_mpfr_test <dps> -x -s <solver>`:

    python brent_reference.py 50 brent > py.txt      (Brent's zeroin)
    python brent_reference.py 50 mpbrent > py.txt    (mpmath's Brent class)

Both run as find_root_mp runs RModAB: precision + 20 bits, tol = eps*2**10,
stop when the error estimate is below tol*max(1, |x|) or at
maxsteps = max(200, 2*prec + mag(b - a)).

MpmathBrent is the Brent class of mpmath.calculus.optimization in mpmath's
development version on GitHub, copied here because released versions such as
1.3.0 do not have it.
mpmath is Copyright (c) 2005-2025 Fredrik Johansson and mpmath contributors,
under the BSD 3-clause license (https://github.com/mpmath/mpmath).
"""
import sys

from mpmath import mp, mpf
from reference import all_problems, grade, exact


class MpmathBrent:
    """mpmath.calculus.optimization.Brent, unchanged but for the name."""
    maxsteps = 100

    def __init__(self, ctx, f, x0, **kwargs):
        self.ctx = ctx
        if len(x0) != 2:
            raise ValueError(f'expected interval of 2 points, got {len(x0)}')

        self.f = f
        self.a, self.b = x0
        self.tol = kwargs['tol']

    def __iter__(self):
        ctx = self.ctx
        f = self.f

        a = self.a
        b = self.b
        fa = f(a)
        fb = f(b)

        if fa*fb > 0:
            raise ValueError("Function must have opposite signs at interval boundaries.")

        if abs(fa) < abs(fb):
            a, b = b, a
            fa, fb = fb, fa

        c = a
        fc = fa
        d = c # will be assigned properly on the first interation
        mflag = True

        while True:

            yield b, abs(b - a)

            if fa != fc and fb != fc:
                # Inverse Quadratic Interpolation formula
                s = (a * fb * fc) / ((fa - fb) * (fa - fc)) + \
                    (b * fa * fc) / ((fb - fa) * (fb - fc)) + \
                    (c * fa * fb) / ((fc - fa) * (fc - fb))
            else:
                # standard Secant
                s = b - fb * (b - a) / (fb - fa)

            # Define conditions matching Brent's bounds
            bound_lower = (3 * a + b) / 4
            is_between = (bound_lower <= s <= b) or (b <= s <= bound_lower)

            delta = ctx.eps * max(ctx.one, ctx.fabs(b))

            cond1 = not is_between
            cond2 = mflag and (abs(s - b) >= abs(b - c) / 2)
            cond3 = (not mflag) and (abs(s - b) >= abs(c - d) / 2)
            cond4 = mflag and (abs(b - c) < delta)
            cond5 = (not mflag) and (abs(c - d) < delta)

            if cond1 or cond2 or cond3 or cond4 or cond5:
                s = ctx.ldexp(a + b, -1)
                mflag = True
            else:
                mflag = False

            fs = f(s)

            d = c
            c = b
            fc = fb

            if fa*fs < 0:
                b = s
                fb = fs
            else:
                a = s
                fa = fs

            if abs(fa) < abs(fb):
                a, b = b, a
                fa, fb = fb, fa


def zeroin(f, a, b, tol, maxsteps):
    """Brent's zeroin as in C#/Root/Solvers/Brent.cs, tolerance tol*max(1, |b|)/2."""
    if a > b:
        a, b = b, a
    fa, fb = f(a), f(b)
    if fa*fb > 0:
        raise ValueError("no sign change")
    c, fc = b, fb
    d = e = mpf(0)
    for _ in range(maxsteps):
        if (fb < 0 and fc < 0) or (fb > 0 and fc > 0):
            c, fc = a, fa
            e = d = b - a
        if abs(fc) < abs(fb):
            a, fa = b, fb
            b, fb, c, fc = c, fc, b, fb
        xm = (c - b)/2
        xtol = tol*max(1, abs(b))/2
        if fb == 0 or abs(xm) <= xtol:
            return b
        if abs(e) >= xtol and abs(fa) > abs(fb):
            s = fb/fa
            if a == c:
                p = 2*xm*s
                q = 1 - s
            else:
                q = fa/fc
                r = fb/fc
                p = s*(2*xm*q*(q - r) - (b - a)*(r - 1))
                q = (q - 1)*(r - 1)*(s - 1)
            if p > 0:
                q = -q
            p = abs(p)
            min1 = 3*xm*q - abs(xtol*q)
            min2 = abs(e*q)
            if 2*p < (min1 if min1 < min2 else min2):
                e = d
                d = p/q
            else:
                d = xm
                e = d
        else:
            d = xm
            e = d
        a, fa = b, fb
        if abs(d) > xtol:
            b += d
        elif xm > 0:
            b += xtol
        elif xm < 0:
            b -= xtol
        fb = f(b)
    return b


def solve(solver, f, a, b):
    with mp.workprec(mp.prec + 20):
        a, b = mpf(a), mpf(b)
        tol = mp.eps * 2**10
        maxsteps = 200
        if a != b:
            maxsteps = max(maxsteps, 2*mp.prec + mp.mag(abs(b - a)))
        if solver == 'brent':
            x = zeroin(f, a, b, tol, maxsteps)
        else:
            for k, (x, err) in enumerate(MpmathBrent(mp, f, (a, b), tol=tol), 1):
                if err < tol*max(1, abs(x)) or k >= maxsteps:
                    break
    return +x


def main():
    dps = int(sys.argv[1]) if len(sys.argv) > 1 else 30
    solver = sys.argv[2] if len(sys.argv) > 2 else 'brent'
    if solver not in ('brent', 'mpbrent'):
        sys.exit("solver: brent or mpbrent")
    mp.dps = dps
    prec = mp.prec
    total = 0
    for p in all_problems:
        n = 0

        def g(x):
            nonlocal n
            n += 1
            return p.f(x)
        try:
            x = solve(solver, g, p.a, p.b)
            gr = grade(p, x, prec)
            r = exact(x)
        except (ValueError, ZeroDivisionError):
            gr, r = 'error', 'nan'
        total += n
        print(p.name, n, gr, r)
    print('total', total)


if __name__ == '__main__':
    main()
