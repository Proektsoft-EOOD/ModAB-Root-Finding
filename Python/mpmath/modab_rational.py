"""
Rational ModAB (4-point) for mpmath: proposed replacement for
mpmath.calculus.optimization.ModAB, ported from C#/Root/Solvers/RModAB.cs.

Usage:
    from mpmath import findroot
    from modab_rational import ModAB
    findroot(f, (a, b), solver=ModAB)

or, faster, with the same root and evaluations:
    from modab_rational import find_root_mp
    find_root_mp(f, a, b, dps=50)

The guards that exist in the C# code only because of the range of doubles
(overflow, underflow, subnormals: the scaling by 1/y2 and 1/w, IsFinite(1/y2),
IsFinite(dy), the overflow-safe secant) are dropped, since mpf has an unbounded
exponent. Rounding guards (clamps to the bracket, reuse of endpoint residuals,
the closing step) are kept, and x/0 is checked explicitly, because mpf raises
ZeroDivisionError instead of returning inf.

The ModAB class and its helpers are the code of the mpmath pull request. The
functions after them (find_root_mp, get_evaluation_count_mp) are the same as in
pymodab: with mpmath's mp context, find_root_mp runs the steps of
ModAB.__iter__ on the raw mpf values, with the same operations and rounding,
which takes 1.6-1.9x less time in the solver. With ctx=gmpy2 it runs the ModAB
class on gmpy2's MPFR numbers, without mpmath:
    find_root_mp(lambda x: gmpy2.cos(x) - x, 0, 1, dps=50, ctx=gmpy2)
"""


class ModAB:
    """
    1d-solver generating pairs of approximative root and error.

    Uses the Modified Anderson-Björck (modAB) hybrid method to find
    a root of f in [a, b]. It dynamically switches between Bisection and an
    Anderson-Björck phase, and falls back to Bisection when the
    Anderson-Björck phase stops shrinking the bracket.  In the
    Anderson-Björck phase the secant point is corrected for curvature by
    a rational model through the bracket and the endpoints last dropped
    on each side (4 points, or 3 while one side has none yet).

    Pro:
    * Robust and guaranteed to converge (like Bisection)
    * Fast convergence on smooth functions (like Muller)

    Contra:
    * Needs an initial sign change bracket

    https://doi.org/10.3390/a19050332
    """
    maxsteps = 200

    def __init__(self, ctx, f, x0, **kwargs):
        self.ctx = ctx
        if len(x0) != 2:
            raise ValueError(f'expected interval of 2 points, got {len(x0)}')

        self.f = f

        # Enforce ordering: self.a as lower bound, self.b as upper bound
        self.a, self.b = x0
        if self.a > self.b:
            self.a, self.b = self.b, self.a
        self.tol = kwargs.get('tol', ctx.eps * 2**10)
        # Bisection alone needs about prec + log2(b - a) steps.
        if self.b > self.a:
            n = 2*ctx.prec + ctx.mag(self.b - self.a)
            self.maxsteps = max(self.maxsteps, n)

    def __iter__(self):
        ctx = self.ctx
        f = self.f
        tol = self.tol

        # (x1, y1), (x2, y2): the bracket with the true residuals.
        x1, x2 = self.a, self.b
        y1, y2 = f(x1), f(x2)

        if ctx.isnan(y1) or ctx.isnan(y2):
            raise ValueError("Function returned NaN at interval boundaries.")
        if y1*y2 > 0:
            raise ValueError("Function must have opposite signs at interval boundaries.")
        if not y1:
            yield x1, ctx.zero
            return
        if not y2:
            yield x2, ctx.zero
            return

        LEFT, RIGHT = -1, 1
        f1 = f2 = ctx.zero  # Anderson-Björck scaled residuals of the bracket
        ab = False          # Anderson-Björck phase
        side = 0            # side moved on the previous Anderson-Björck step
        threshold = ctx.zero
        margin = ctx.one    # halved on each return to bisection
        residual_steps = 0
        last = 0            # endpoint set by the last evaluation
        # The endpoints last dropped on each side (None while there is none).
        xl = yl = xr = yr = None

        while True:
            w = x2 - x1
            if ab:
                if xl is None or xr is None:
                    # 3 points, with the endpoint dropped by the last update
                    if last == LEFT:
                        x3 = _rational_step3(ctx, x1, f1, x2, f2, xl, yl)
                    else:
                        x3 = _rational_step3(ctx, x1, f1, x2, f2, xr, yr)
                elif _curvature_changes_sign(xl, yl, x1, y1, x2, y2, xr, yr):
                    # An inflection within the bracket: the secant does better.
                    x3 = _ab_secant(ctx, x1, f1, x2, f2)
                else:
                    x3 = _rational_step4(ctx, x1, f1, x2, f2, xl, yl, xr, yr)

                # Closing step: when Anderson-Björck converges from one side,
                # move half a tolerance past the endpoint just evaluated, so
                # that the bracket closes over the root.
                h = ctx.ldexp(tol * max(1, abs(x3)), -1)
                if last == LEFT:
                    if x3 - x1 < h and x1 + h < x2:
                        x3 = x1 + h
                elif x2 - x3 < h and x2 - h > x1:
                    x3 = x2 - h
            else:
                x3 = ctx.ldexp(x1 + x2, -1)

            yield x3, w

            # A point that rounded onto an endpoint reuses its residual.
            if x3 == x1:
                y3 = y1
            elif x3 == x2:
                y3 = y2
            else:
                y3 = f(x3)
            if not y3:
                yield x3, ctx.zero
                return
            if ctx.isnan(y3):
                raise ValueError(f"Function returned NaN at {x3}.")

            switching = False
            if not ab:
                # Switch to Anderson-Björck where f looks close to linear.
                ym = ctx.ldexp(y1 + y2, -1)
                r = 1 - abs(ym / (y2 - y1))  # symmetry factor
                k = r*r                       # deviation factor
                if abs(ym - y3) < k*(abs(ym) + abs(y3))*margin:
                    ab = switching = True
                    threshold = 2*w
                    f1, f2 = y1, y2

            if ab:
                a1, a2 = abs(y1), abs(y2)
                if (y3 > 0) == (y1 > 0):
                    if side == LEFT:
                        f2 *= _ab_factor(y3, f1)
                    elif not switching or abs(y3) <= 0.99*a1:
                        # A switching bisection on a plateau starts afresh.
                        side = LEFT
                    if x3 != x1:
                        xl, yl = x1, y1
                    x1, y1, f1, last = x3, y3, y3, LEFT
                else:
                    if side == RIGHT:
                        f1 *= _ab_factor(y3, f2)
                    elif not switching or abs(y3) <= 0.99*a2:
                        side = RIGHT
                    if x3 != x2:
                        xr, yr = x2, y2
                    x2, y2, f2, last = x3, y3, y3, RIGHT

                # Return to bisection if the bracket does not shrink fast
                # enough, unless the residual still drops more than 42 times,
                # or more than 4 times for at most 3 consecutive steps.
                if x2 - x1 > threshold:
                    a3 = abs(y3)
                    ymin = min(a1, a2)
                    if 42*a3 < ymin:
                        pass
                    elif residual_steps < 3 and 4*a3 < ymin:
                        residual_steps += 1
                    else:
                        ab = False
                        side = 0
                        margin = ctx.ldexp(margin, -1)
                        residual_steps = 0
                else:
                    residual_steps = 0
                threshold = ctx.ldexp(threshold, -1)
            elif (y3 > 0) == (y1 > 0):
                xl, yl = x1, y1
                x1, y1, last = x3, y3, LEFT
            else:
                xr, yr = x2, y2
                x2, y2, last = x3, y3, RIGHT

def _ab_factor(y3, y):
    m = 1 - y3/y
    return m if m > 0 else 0.5

def _ab_secant(ctx, x1, y1, x2, y2):
    """
    Secant point of the bracket (x1, y1), (x2, y2), where y1 and y2 have
    opposite signs.
    """
    a = abs(y1)
    s = a / (a + abs(y2))
    if ctx.isnan(s):  # both residuals infinite
        return ctx.ldexp(x1 + x2, -1)
    return min(x1 + (x2 - x1)*s, x2)

def _clamp_step(x, x1, y1, x2, y2):
    """
    Keep the rational step x within 0.7*d of the secant point xs, where d
    is the distance from xs to the nearer endpoint, and within [x1, x2]:
    when x1 is a power of 2, xs can round to x1 and xs - d below it.
    """
    a = abs(y1)
    s = a / (a + abs(y2))
    w = x2 - x1
    xs = x1 + w*s
    d = 0.7 * w * min(s, 1 - s)
    if x < xs - d:
        x = xs - d
    elif x > xs + d:
        x = xs + d
    return min(max(x, x1), x2)

def _rational_step3(ctx, x1, y1, x2, y2, x3, y3):
    """
    Root of the model f(x) = (x - r)/(p*x + q) through the bracket
    (x1, y1), (x2, y2), with Anderson-Björck scaled residuals, and the
    dropped endpoint (x3, y3) outside it.  For a straight line it gives the
    secant point.  Falls back to the secant point when there is no dropped
    endpoint (x3 is None), or when the model is degenerate or not finite.
    """
    if x3 is not None:
        w = x2 - x1
        u = x3 - x1
        den = w*(y3 - y1)*y2 - u*y3*(y2 - y1)
        if den:
            t = w*u*y1*(y3 - y2) / den
            if ctx.isfinite(t):
                return _clamp_step(x1 + t, x1, y1, x2, y2)
    return _ab_secant(ctx, x1, y1, x2, y2)

def _rational_step4(ctx, x1, y1, x2, y2, xl, yl, xr, yr):
    """
    Root of the model f(x) = (x - r)/(p*x**2 + q*x + s) through the bracket
    (x1, y1), (x2, y2), with Anderson-Björck scaled residuals, and the
    dropped endpoints (xl, yl) left of it and (xr, yr) right of it.
    With h = 1/f, r = x1 + h[x2, xl, xr]/h[x1, x2, xl, xr]; below, all h
    are multiplied by y1*y2*yl*yr, so no division by a residual is needed.
    Falls back to the secant point when the model is degenerate or not
    finite (e.g. with an infinite residual at a dropped endpoint).
    """
    w = x2 - x1
    u = x1 - xl
    v = xr - x2
    d21 = y2 - y1
    d2r = y2 - yr
    A = yr*(yl*d21*u + (yl - y1)*y2*w)
    B = yl*(y1*d2r*w + yr*d21*v)
    C = y1*(yl*d2r*(w + u) + yr*(y2 - yl)*v)
    den = B*u*(w + u) + A*v*(w + v)
    if den:
        t = w*C*u*(w + v) / den
        if ctx.isfinite(t):
            return _clamp_step(x1 + t, x1, y1, x2, y2)
    return _ab_secant(ctx, x1, y1, x2, y2)

def _curvature_changes_sign(xl, yl, x1, y1, x2, y2, xr, yr):
    """
    True if the second divided differences on (xl, x1, x2) and on
    (x1, x2, xr) have opposite signs.
    """
    dy = y2 - y1
    w = x2 - x1
    pl = dy*(x1 - xl) - (y1 - yl)*w
    pr = (yr - y2)*w - dy*(xr - x2)
    return (pl < 0 and pr > 0) or (pl > 0 and pr < 0)


# --------------------------------------------------------------------------
# Faster driver, as in pymodab (not part of the mpmath pull request)

_evaluations = 0


def find_root_mp(f, x1, x2, tol=None, maxsteps=None, dps=None, ctx=None):
    """
    Find the root of f(x) = 0 within [x1, x2] in arbitrary precision.

    Parameters
    ----------
    f : callable
        A function of one variable. It is called with mpmath numbers
        (``mpf``), so use the functions of mpmath in it (``mpmath.cos``, ...).
        With ``ctx=gmpy2`` it is called with gmpy2 numbers (``mpfr``), so use
        the functions of gmpy2 instead (``gmpy2.cos``, ...).
    x1, x2 : number or str
        The bracket. Strings such as ``'0.1'`` are converted exactly at the
        working precision.
    tol : number, optional
        The bracket width at which the search stops, relative to max(1, |x|).
        Default: ``eps * 2**10`` at the working precision plus 20 bits, as in
        ``mpmath.findroot``, which gives the root to about 9 bits beyond the
        working precision.
    maxsteps : int, optional
        The maximum number of steps. Default: ``max(200, 2*prec + mag(x2 - x1))``,
        enough for bisection alone to reach the tolerance.
    dps : int, optional
        The number of decimal digits to work with. Default: ``ctx.dps``
        (``mpmath.mp.dps``, 15 unless changed), or the precision of the
        current gmpy2 context. Ignored for ``mpmath.fp``.
    ctx : mpmath context or the gmpy2 module, optional
        ``mpmath.mp`` (default), ``mpmath.fp`` or another context, or
        ``gmpy2`` to work with MPFR numbers, without mpmath.

    Returns
    -------
    mpf, or gmpy2.mpfr with ``ctx=gmpy2``
        The root, rounded to the working precision (dps digits). Outside
        ``workdps`` it still holds all of them, but mpmath prints numbers at
        ``mp.dps``: use ``mpmath.nstr(x, dps)`` to see them. An mpfr is
        printed with all its digits.

    Raises
    ------
    ValueError
        If f(x1) and f(x2) have the same sign, or f returns NaN.

    Examples
    --------
    >>> from mpmath import cos, nstr
    >>> from modab_rational import find_root_mp
    >>> x = find_root_mp(lambda x: cos(x) - x, 0, 1, dps=30)
    >>> print(nstr(x, 30))
    0.739085133215160641655312087674

    With gmpy2:

    >>> import gmpy2
    >>> x = find_root_mp(lambda x: gmpy2.cos(x) - x, 0, 1, dps=30, ctx=gmpy2)
    >>> print(f"{x:.30g}")
    0.739085133215160641655312087674
    """
    global _evaluations
    if getattr(ctx, '__name__', None) == 'gmpy2':
        return _find_root_gmpy2(ctx, f, x1, x2, tol, maxsteps, dps)
    if ctx is None:
        import mpmath
        ctx = mpmath.mp
    if dps is not None and hasattr(ctx, 'workdps'):
        with ctx.workdps(dps):
            return find_root_mp(f, x1, x2, tol, maxsteps, None, ctx)

    count = [0]

    def g(x):
        count[0] += 1
        return f(x)

    prec = ctx.prec
    _evaluations = 0
    try:
        ctx.prec += 20
        a, b = ctx.convert(x1), ctx.convert(x2)
        kwargs = {} if tol is None else {'tol': ctx.convert(tol)}
        solver = ModAB(ctx, g, (a, b), **kwargs)
        tol = solver.tol
        if maxsteps is None:
            maxsteps = solver.maxsteps
        if _is_mp_context(ctx):
            # The same steps on raw mpf values: no mpf objects to create.
            x = _find_root_mpf(ctx, f, solver.a, solver.b, tol, maxsteps,
                               count)
        else:
            x = (a + b)/2
            for k, (x, err) in enumerate(solver, 1):
                if err < tol*max(1, abs(x)) or k >= maxsteps:
                    break
    finally:
        ctx.prec = prec
        _evaluations = count[0]
    return +x


def _is_mp_context(ctx):
    from mpmath.ctx_mp import MPContext
    return isinstance(ctx, MPContext)


def _find_root_mpf(ctx, f, a, b, tol, maxsteps, count):
    """
    ModAB.__iter__, driven as find_root_mp does, on the raw values (_mpf_
    tuples) of an mpmath MPContext. Every operation is the one that the mpf
    operators of ModAB perform, in the same order and with the same rounding,
    so the points, the root and the evaluations are the same; but no mpf
    objects are created, and no Python numbers are converted, in the loop.
    Residuals that f returns as int or float are converted to mpf exactly.
    """
    from mpmath.libmp import (mpf_add, mpf_sub, mpf_mul, mpf_div, mpf_abs,
                              mpf_shift, mpf_lt, mpf_gt, mpf_le, from_int,
                              from_float, fzero, fone, fnan, finf, fninf)

    prec, rnd = ctx._prec_rounding
    make_mpf = ctx.make_mpf
    convert = ctx.convert
    mpf_type = ctx.mpf
    nonfinite = (finf, fninf, fnan)
    f0_5, f0_7, f0_99 = from_float(0.5), from_float(0.7), from_float(0.99)
    f4, f42 = from_int(4), from_int(42)

    def add(s, t): return mpf_add(s, t, prec, rnd)
    def sub(s, t): return mpf_sub(s, t, prec, rnd)
    def mul(s, t): return mpf_mul(s, t, prec, rnd)
    def div(s, t): return mpf_div(s, t, prec, rnd)
    def fabs(s): return mpf_abs(s, prec, rnd)

    def F(x):
        count[0] += 1
        y = f(make_mpf(x))
        if type(y) is not mpf_type:
            y = convert(y)
            if not hasattr(y, '_mpf_'):
                raise TypeError(f"f returned a non-real value {y!r}")
        return y._mpf_

    def ab_factor(y3, y):
        m = sub(fone, div(y3, y))
        return m if mpf_gt(m, fzero) else f0_5

    def ab_secant(x1, y1, x2, y2):
        a = fabs(y1)
        s = div(a, add(a, fabs(y2)))
        if s == fnan:  # both residuals infinite
            return mpf_shift(add(x1, x2), -1)
        x = add(x1, mul(sub(x2, x1), s))
        return x2 if mpf_lt(x2, x) else x

    def clamp_step(x, x1, y1, x2, y2):
        a = fabs(y1)
        s = div(a, add(a, fabs(y2)))
        w = sub(x2, x1)
        xs = add(x1, mul(w, s))
        s1 = sub(fone, s)
        d = mul(mul(w, f0_7), s1 if mpf_lt(s1, s) else s)
        lo = sub(xs, d)
        if mpf_lt(x, lo):
            x = lo
        else:
            hi = add(xs, d)
            if mpf_gt(x, hi):
                x = hi
        if mpf_lt(x, x1):
            x = x1
        return x2 if mpf_lt(x2, x) else x

    def rational_step3(x1, y1, x2, y2, x3, y3):
        if x3 is not None:
            w = sub(x2, x1)
            u = sub(x3, x1)
            den = sub(mul(mul(w, sub(y3, y1)), y2),
                      mul(mul(u, y3), sub(y2, y1)))
            if den != fzero:
                t = div(mul(mul(mul(w, u), y1), sub(y3, y2)), den)
                if t not in nonfinite:
                    return clamp_step(add(x1, t), x1, y1, x2, y2)
        return ab_secant(x1, y1, x2, y2)

    def rational_step4(x1, y1, x2, y2, xl, yl, xr, yr):
        w = sub(x2, x1)
        u = sub(x1, xl)
        v = sub(xr, x2)
        d21 = sub(y2, y1)
        d2r = sub(y2, yr)
        wu = add(w, u)
        wv = add(w, v)
        A = mul(yr, add(mul(mul(yl, d21), u), mul(mul(sub(yl, y1), y2), w)))
        B = mul(yl, add(mul(mul(y1, d2r), w), mul(mul(yr, d21), v)))
        C = mul(y1, add(mul(mul(yl, d2r), wu), mul(mul(yr, sub(y2, yl)), v)))
        den = add(mul(mul(B, u), wu), mul(mul(A, v), wv))
        if den != fzero:
            t = div(mul(mul(mul(w, C), u), wv), den)
            if t not in nonfinite:
                return clamp_step(add(x1, t), x1, y1, x2, y2)
        return ab_secant(x1, y1, x2, y2)

    def curvature_changes_sign(xl, yl, x1, y1, x2, y2, xr, yr):
        dy = sub(y2, y1)
        w = sub(x2, x1)
        pl = sub(mul(dy, sub(x1, xl)), mul(sub(y1, yl), w))
        pr = sub(mul(sub(yr, y2), w), mul(dy, sub(xr, x2)))
        return ((mpf_lt(pl, fzero) and mpf_gt(pr, fzero)) or
                (mpf_gt(pl, fzero) and mpf_lt(pr, fzero)))

    tol = tol._mpf_
    x1, x2 = a._mpf_, b._mpf_
    y1, y2 = F(x1), F(x2)
    if y1 == fnan or y2 == fnan:
        raise ValueError("Function returned NaN at interval boundaries.")
    if mpf_gt(mul(y1, y2), fzero):
        raise ValueError("Function must have opposite signs at interval boundaries.")
    if y1 == fzero:
        return make_mpf(x1)
    if y2 == fzero:
        return make_mpf(x2)
    LEFT, RIGHT = -1, 1
    f1 = f2 = fzero
    ab = False
    side = 0
    threshold = fzero
    margin = fone
    residual_steps = 0
    last = 0
    xl = yl = xr = yr = None
    k = 0
    while True:
        w = sub(x2, x1)
        if ab:
            if xl is None or xr is None:
                if last == LEFT:
                    x3 = rational_step3(x1, f1, x2, f2, xl, yl)
                else:
                    x3 = rational_step3(x1, f1, x2, f2, xr, yr)
            elif curvature_changes_sign(xl, yl, x1, y1, x2, y2, xr, yr):
                x3 = ab_secant(x1, f1, x2, f2)
            else:
                x3 = rational_step4(x1, f1, x2, f2, xl, yl, xr, yr)
            ax = fabs(x3)
            h = mpf_shift(mul(tol, ax if mpf_gt(ax, fone) else fone), -1)
            if last == LEFT:
                if mpf_lt(sub(x3, x1), h):
                    xh = add(x1, h)
                    if mpf_lt(xh, x2):
                        x3 = xh
            elif mpf_lt(sub(x2, x3), h):
                xh = sub(x2, h)
                if mpf_gt(xh, x1):
                    x3 = xh
        else:
            x3 = mpf_shift(add(x1, x2), -1)
        # find_root_mp's test on the step yielded by ModAB.__iter__
        k += 1
        ax = fabs(x3)
        if (mpf_lt(w, mul(tol, ax if mpf_gt(ax, fone) else fone))
                or k >= maxsteps):
            return make_mpf(x3)
        if x3 == x1:
            y3 = y1
        elif x3 == x2:
            y3 = y2
        else:
            y3 = F(x3)
        if y3 == fzero:
            return make_mpf(x3)
        if y3 == fnan:
            raise ValueError(f"Function returned NaN at {make_mpf(x3)}.")
        pos3 = mpf_gt(y3, fzero)
        switching = False
        if not ab:
            ym = mpf_shift(add(y1, y2), -1)
            r = sub(fone, fabs(div(ym, sub(y2, y1))))
            kk = mul(r, r)
            if mpf_lt(fabs(sub(ym, y3)),
                      mul(mul(kk, add(fabs(ym), fabs(y3))), margin)):
                ab = switching = True
                threshold = mpf_shift(w, 1)
                f1, f2 = y1, y2
        if ab:
            a1, a2 = fabs(y1), fabs(y2)
            if pos3 == mpf_gt(y1, fzero):
                if side == LEFT:
                    f2 = mul(f2, ab_factor(y3, f1))
                elif not switching or mpf_le(fabs(y3), mul(f0_99, a1)):
                    side = LEFT
                if x3 != x1:
                    xl, yl = x1, y1
                x1, y1, f1, last = x3, y3, y3, LEFT
            else:
                if side == RIGHT:
                    f1 = mul(f1, ab_factor(y3, f2))
                elif not switching or mpf_le(fabs(y3), mul(f0_99, a2)):
                    side = RIGHT
                if x3 != x2:
                    xr, yr = x2, y2
                x2, y2, f2, last = x3, y3, y3, RIGHT
            if mpf_gt(sub(x2, x1), threshold):
                a3 = fabs(y3)
                ymin = a2 if mpf_lt(a2, a1) else a1
                if mpf_lt(mul(f42, a3), ymin):
                    pass
                elif residual_steps < 3 and mpf_lt(mul(f4, a3), ymin):
                    residual_steps += 1
                else:
                    ab = False
                    side = 0
                    margin = mpf_shift(margin, -1)
                    residual_steps = 0
            else:
                residual_steps = 0
            threshold = mpf_shift(threshold, -1)
        elif pos3 == mpf_gt(y1, fzero):
            xl, yl = x1, y1
            x1, y1, last = x3, y3, LEFT
        else:
            xr, yr = x2, y2
            x2, y2, last = x3, y3, RIGHT


class _Gmpy2Context:
    """The part of an mpmath context that ModAB uses, for gmpy2 numbers."""

    def __init__(self, gmpy2, prec):
        self.prec = prec
        self.zero, self.one = gmpy2.mpfr(0), gmpy2.mpfr(1)
        self.eps = gmpy2.div_2exp(self.one, prec - 1)
        self.mag = gmpy2.get_exp
        self.isnan = gmpy2.is_nan
        self.isfinite = gmpy2.is_finite
        self._mul_2exp, self._div_2exp = gmpy2.mul_2exp, gmpy2.div_2exp

    def ldexp(self, x, n):
        return self._mul_2exp(x, n) if n >= 0 else self._div_2exp(x, -n)


def _find_root_gmpy2(gmpy2, f, x1, x2, tol, maxsteps, dps):
    """
    find_root_mp on gmpy2 numbers (mpfr), with the same precision, tolerance
    and steps as with mpmath. The solver and f run in a copy of the current
    gmpy2 context, with the working precision, rounding to nearest and the
    widest exponent range; the current context is not changed.
    """
    global _evaluations
    mpfr = gmpy2.mpfr
    count = 0

    def g(x):
        nonlocal count
        count += 1
        y = f(x)
        if type(y) is not mpfr:
            try:
                y = mpfr(y)
            except TypeError:
                raise TypeError(
                    f"f returned {type(y).__module__}.{type(y).__name__}, which "
                    "is not a real gmpy2 number: with ctx=gmpy2, use the "
                    "functions of gmpy2 in f (gmpy2.cos, ...)") from None
        return y

    current = gmpy2.get_context()
    if dps is None:
        prec = current.precision
    else:  # as mpmath converts dps
        prec = max(2, round((int(dps) + 1) * 3.3219280948873626))
    _evaluations = 0
    try:
        with gmpy2.context(current, precision=prec + 20,
                           round=gmpy2.RoundToNearest, subnormalize=False,
                           emin=gmpy2.get_emin_min(),
                           emax=gmpy2.get_emax_max()):
            a, b = mpfr(x1), mpfr(x2)
            if not (gmpy2.is_finite(a) and gmpy2.is_finite(b)):
                raise ValueError("The interval boundaries must be finite.")
            kwargs = {} if tol is None else {'tol': mpfr(tol)}
            solver = ModAB(_Gmpy2Context(gmpy2, prec + 20), g, (a, b), **kwargs)
            tol = solver.tol
            if maxsteps is None:
                maxsteps = solver.maxsteps
            for k, (x, err) in enumerate(solver, 1):
                if err < tol*max(1, abs(x)) or k >= maxsteps:
                    break
    finally:
        _evaluations = count
    with gmpy2.context(current, precision=prec, round=gmpy2.RoundToNearest):
        return +x


def get_evaluation_count_mp():
    """
    Get the number of function evaluations from the last find_root_mp call.

    Examples
    --------
    >>> from modab_rational import find_root_mp, get_evaluation_count_mp
    >>> x = find_root_mp(lambda x: x**2 - 2, 1, 2, dps=50)
    >>> get_evaluation_count_mp()
    10
    """
    return _evaluations
