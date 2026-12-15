"""
Rational ModAB (4-point) for mpmath: proposed replacement for
mpmath.calculus.optimization.ModAB, ported from C#/Root/Solvers/RModAB.cs.

Usage:
    from mpmath import findroot
    from modab_rational import ModAB
    findroot(f, (a, b), solver=ModAB)

The guards that exist in the C# code only because of the range of doubles
(overflow, underflow, subnormals: the scaling by 1/y2 and 1/w, IsFinite(1/y2),
IsFinite(dy), the overflow-safe secant) are dropped, since mpf has an unbounded
exponent. Rounding guards (clamps to the bracket, reuse of endpoint residuals,
the closing step) are kept, and x/0 is checked explicitly, because mpf raises
ZeroDivisionError instead of returning inf.
"""


class ModAB:
    """
    1d-solver generating pairs of approximative root and error.

    Uses the Modified Anderson-Björck (modAB) hybrid method to find
    a root of f in [a, b]. It switches between Bisection and an
    Anderson-Björck phase, and falls back to Bisection when the
    Anderson-Björck phase stops shrinking the bracket.  In the
    Anderson-Björck phase the secant point is corrected for curvature by
    a rational model through the bracket and the endpoints last dropped
    on each side (4 points, or 3 while one side has none yet).

    Pro:
    * Robust and guaranteed to converge (like Bisection)
    * Fast convergence on smooth functions (superlinear)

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
        fabs = ctx.fabs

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
                h = ctx.ldexp(tol * max(1, fabs(x3)), -1)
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
                r = 1 - fabs(ym / (y2 - y1))  # symmetry factor
                k = r*r                       # deviation factor
                if fabs(ym - y3) < k*(fabs(ym) + fabs(y3))*margin:
                    ab = switching = True
                    threshold = 2*w
                    f1, f2 = y1, y2

            if ab:
                a1, a2 = fabs(y1), fabs(y2)
                if (y3 > 0) == (y1 > 0):
                    if side == LEFT:
                        f2 *= _ab_factor(y3, f1)
                    elif not switching or fabs(y3) <= 0.99*a1:
                        # A switching bisection on a plateau starts afresh.
                        side = LEFT
                    if x3 != x1:
                        xl, yl = x1, y1
                    x1, y1, f1, last = x3, y3, y3, LEFT
                else:
                    if side == RIGHT:
                        f1 *= _ab_factor(y3, f2)
                    elif not switching or fabs(y3) <= 0.99*a2:
                        side = RIGHT
                    if x3 != x2:
                        xr, yr = x2, y2
                    x2, y2, f2, last = x3, y3, y3, RIGHT

                # Return to bisection if the bracket does not shrink fast
                # enough, unless the residual still drops more than 42 times,
                # or more than 4 times for at most 3 consecutive steps.
                if x2 - x1 > threshold:
                    a3 = fabs(y3)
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
    a = ctx.fabs(y1)
    s = a / (a + ctx.fabs(y2))
    if ctx.isnan(s):  # pragma: no cover
        # Both residuals infinite: f is infinite at two points inside a
        # bracket on which the switching test found it nearly linear.
        return ctx.ldexp(x1 + x2, -1)
    return min(x1 + (x2 - x1)*s, x2)

def _clamp_step(ctx, x, x1, y1, x2, y2):
    """
    Keep the rational step x within 0.7*d of the secant point xs, where d
    is the distance from xs to the nearer endpoint.
    """
    a = ctx.fabs(y1)
    s = a / (a + ctx.fabs(y2))
    w = x2 - x1
    xs = x1 + w*s
    d = 0.7 * w * min(s, 1 - s)
    if x < xs - d:
        x = xs - d
    elif x > xs + d:
        x = xs + d
    return min(x, x2)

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
                return _clamp_step(ctx, x1 + t, x1, y1, x2, y2)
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
            return _clamp_step(ctx, x1 + t, x1, y1, x2, y2)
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
