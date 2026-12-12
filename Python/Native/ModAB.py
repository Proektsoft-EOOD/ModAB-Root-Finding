import math

_NAN = float('nan')
_INF = float('inf')


# ---------------------------------------------------------------------------
# Shared safeguards
#
# These helpers carry the overflow/NaN postconditions that the bracketing
# solver relies on. They are the Python form of the reference implementation in
# C#/Root/Node.cs and C#/Root/Solvers/{Solver,RModAB}.cs, so a change to the
# numerics belongs in one place rather than inline in the solver.
# ---------------------------------------------------------------------------

def same_sign(x, y):
    return (x < 0.0 and y < 0.0) or (x > 0.0 and y > 0.0)


def safe_midpoint(x1, x2):
    return 0.5 * x1 + 0.5 * x2


def safe_secant(x1, y1, x2, y2):
    a = abs(y1)
    b = abs(y2)
    den = a + b
    if not den > 0.0:
        return safe_midpoint(x1, x2)

    if math.isinf(den):
        if math.isinf(a) or math.isinf(b):
            return safe_midpoint(x1, x2)
        a *= 0.5
        b *= 0.5
        den = a + b

    x = (b / den) * x1 + (a / den) * x2
    return x1 if x < x1 else (x2 if x > x2 else x)


def ab_factor(y3, y_moved):
    m = 1.0 - y3 / y_moved
    return m if m > 0.0 else 0.5


def modAB_root(f, x1, x2, y, xtol=1e-14, ytol=0.0, maxiter=200):
    """
    Finds the root of "F(x) = 0" within the interval [x1, x2]
    with the specified precisions - absolute: aTol and relative: rTol,
    using an improved version of the modified Anderson Bjork's method:
        Ganchovski, N.; Smith, O.; Rackauckas, C.; Tomov, L.; Traykov, A.
        Improvements to the Modified Anderson-Bjorck (modAB) Root-Finding Algorithm.
        Algorithms 2026, 19, 332. https://doi.org/10.3390/a19050332
    Additional fixes proposed by L. Tomov are applied in this version:
        1. The secant point is clamped to the interval [x1, x2] before the X-convergence exit
        2. The original function values y1 and y2 (without A&B corrections)
           are stored for later use in bisection fallback
    The A&B phase adds two changes:
        1. Rational correction: the A&B secant is corrected for curvature by a 4-point rational
           model through the A&B-corrected bracket and the endpoints last dropped on each side
           (3 points, with the endpoint most recently dropped, while one side has none yet),
           with the step kept within 0.7 of the distance from the A&B secant point to the
           nearer endpoint. The plain A&B secant is used when the curvature changes sign
           within the bracket.
        2. Closing step: an A&B point is kept at least epsx/2 away from the endpoint that was
           just evaluated, so that one-sided convergence still closes the bracket.

    Rational correction with three points. The linear-fractional model
    f(x) = (x - r) / (p*x + q)  through
    the A&B-corrected bracket (x1, y1), (x2, y2) and the dropped endpoint (xp, fp) outside it,
    with its true residual, fits both nearly-quadratic shapes and functions with a pole; for a
    straight line it gives the secant point. With w = x2 - x1, u = xp - x1 and the residuals
    relative to y2, q1 = y1/y2 and qp = fp/y2 (so the step does not depend on the scale of f),
    and c = 1 - q1 > 1, its root is
        r = x1 + t,   t = w*u*q1*(qp - 1) / (w*(qp - q1) - u*qp*c),
    two divisions per step, 1/y2 and this one. The A&B secant point is xs = x1 - w*q1/c and its
    distance to the nearer endpoint is d = w*min(|q1|, 1)/c. The step is kept within 0.7*d of
    xs (on a plateau the model degenerates towards a step function), so it stays at least 0.3*d
    inside the bracket. Multiplied by c, the test reads
        |t*c + w*q1| <= 0.7*w*min(|q1|, 1),
    with no division. A step outside it is clamped to xs +- 0.7*d on the side the model points
    to; this did better than the A&B secant in randomized-bracket tests and on 200,000 random
    functions, where factors 0.6 to 0.9 differed little. A non-finite 1/y2 or t falls back to
    the A&B secant; a step that rounds onto x2 gives x2, whose residual is already stored.

    Rational correction with four points, used once an endpoint has been dropped on each side.
    The model  f(x) = (x - r) / (p*x^2 + q*x + s)  through the A&B-corrected bracket and the
    dropped endpoints (xl, fl), (xr, fr), with their true residuals, contains the 3-point model
    (p = 0) and the secant, so it is exact for them too. Through the four latest iterates such
    a model has order 1.928 (t^4 = t^3 + t^2 + t + 1) against 1.839 for three; here the dropped
    endpoints can be older. With h = 1/f, the condition that (x - r)*h is a quadratic gives
        r = x1 + h[x2, xl, xr] / h[x1, x2, xl, xr].
    The root does not change when all h are multiplied by one factor. With ql = fl/y2,
    qr = fr/y2 and h multiplied by q1*ql*qr, every h becomes a product of q's and needs no
    division. With the distances u = (x1 - xl)/w and v = (xr - x2)/w in units of w, this is
    r = x1 + t,
        A = qr*(ql*c*u + ql - q1),   B = ql*(q1*(1 - qr) + qr*c*v),
        C = q1*(ql*(1 - qr)*(1 + u) + qr*(1 - ql)*v),
        t = w*C*u*(1 + v) / (B*u*(1 + u) + A*v*(1 + v)),
    where -A and B are the left and right second divided differences of h, scaled (ga, gb, gc
    in the code). Three divisions: 1/y2 and 1/w, which are independent, and the one for t. The
    distances are taken in units of w so that the products of up to four of them do not
    underflow or overflow for brackets far from 1 in size (with w itself, the step broke when x
    was scaled by 2^+-300). The step is clamped as with three points. On the 101 benchmark
    problems (C#): 1844 evaluations against 1870 with three points; on 200,000 random functions
    -0.76 %, with no failures, and on random sub-brackets -1.2 %.
    The dropped endpoints can lie from 1e-16 to 1e15 bracket widths away (u, v). A point very
    close to the bracket makes the divided difference sensitive to errors in f, but the 3-point
    step has the same exposure through the same point, and the clamp bounds the damage; a very
    distant point fixes only the model's far-field behaviour (p -> 0 as xr -> infinity while
    f(xr) stays away from 0), so the step tends to the 3-point one through the other dropped
    endpoint. Guards that skip such points (u or v outside [1e-8, inf), [1e-4, inf), [0, 1e4],
    [1e-6, 1e6], ...) were neutral or worse on the benchmark, on random brackets and functions,
    and on the benchmark with noise of 1e-14 to 1e-8 added to f.
    The 4-point model can follow an inflection, but using it across one (even with a tighter
    clamp) helped atan/tanh/cubic by 1-2 % and cost more on sign(x)|x|^q roots and on random
    sub-brackets, so the A&B secant is kept there.

    The curvature changes sign
    within the bracket when the second divided differences on the left (xl, x1, x2) and on
    the right (x1, x2, xr) have opposite signs. Scaled by positive factors, they are
        pl = (f2 - f1)*(x1 - xl) - (f1 - fl)*w,   pr = (fr - f2)*w - (f2 - f1)*(xr - x2),
    and only their signs are compared.
    The overflow- and NaN-safe form of the interpolation lives in the shared
    safeguards above; the switching test is written so that it cannot overflow.
    F(x) must be continuous and sign(F(x1)) != sign(F(x2))
    """
    if x2 < x1:
        x1, x2 = x2, x1

    epsy = ytol * max(abs(y), 1)
    y1 = f(x1) - y
    if abs(y1) <= epsy:
        return x1

    y2 = f(x2) - y
    if abs(y2) <= epsy:
        return x2

    # NaN has no usable sign, and same_sign is false for it, so it must
    # be rejected before the predicate is used to update a bracket.
    if math.isnan(y1) or math.isnan(y2) or same_sign(y1, y2):
        return _NAN  # No sign change - no root guaranteed

    f1, f2 = y1, y2  # Values for symmetry check kept unmodified by A&B corrections
    side = 0
    bisection = True
    threshold = x2 - x1  # Threshold to fall back to bisection if AB fails to shrink the interval enough
    C = 2  # Threshold safety factor
    # A switching bisection whose midpoint reduces the residual of the replaced endpoint by less
    # than 1 % lies on a plateau; the first A&B step is then not rescaled.
    PLATEAU_RATIO = 0.99
    # Each return from A&B to bisection halves the margin of the switching test, so that
    # borderline switches are rejected after unsuccessful A&B phases.
    margin = 1.0
    MAX_RESIDUAL_STEPS = 3  # Max consecutive A&B steps kept by a 4x residual reduction alone
    residual_steps = 0
    last = 0  # Endpoint set by the last evaluation: 1 = x1, -1 = x2
    xl = fl = xr = fr = _NAN  # Last endpoints dropped on the left and on the right
    for _ in range(maxiter):
        dx = x2 - x1  # Bracket width
        if bisection:
            x3 = safe_midpoint(x1, x2)
            epsx = xtol * max(abs(x3), 1)
        else:
            # Rational correction through both dropped endpoints (4 points), or through the one
            # dropped by the last update while the other side has none yet (3 points), or the A&B
            # secant when the curvature changes sign within the bracket. A missing endpoint is
            # NaN, which fails the curvature test and sends the 3-point step to the A&B secant.
            df = f2 - f1
            pl = df * (x1 - xl) - (f1 - fl) * dx
            pr = (fr - f2) * dx - df * (xr - x2)
            if pl < 0.0 < pr or pr < 0.0 < pl:
                x3 = safe_secant(x1, y1, x2, y2)
            else:
                # Rational step through the A&B-corrected bracket (x1, y1), (x2, y2) and the
                # dropped endpoints (xl, fl), (xr, fr), or the one of them dropped last (xp, fp),
                # clamped to 0.7 of the distance from the A&B secant point to the nearer endpoint.
                # A non-finite 1/y2 (a zero or subnormal y2) or a non-finite t (overflow in its
                # terms, or a NaN third point) falls back to the A&B secant; a step that rounds
                # onto x2 gives x2. Python raises on a division by zero, where C gives inf or
                # NaN, so a zero y2 or denominator is tested first.
                t = _NAN
                if y2 != 0.0:
                    k = 1.0 / y2  # Residuals relative to y2, so the step does not depend on the scale of f
                    if math.isfinite(k):
                        q1 = y1 * k
                        c = 1.0 - q1
                        if not (math.isnan(xl) or math.isnan(xr)):  # 4-point model
                            ql = fl * k
                            qr = fr * k
                            s = 1.0 / dx
                            u = (x1 - xl) * s
                            v = (xr - x2) * s
                            ga = qr * (ql * c * u + (ql - q1))
                            qr1 = 1.0 - qr
                            u1 = 1.0 + u
                            v1 = 1.0 + v
                            gb = ql * (q1 * qr1 + qr * c * v)
                            gc = q1 * (ql * qr1 * u1 + qr * (1.0 - ql) * v)
                            den = gb * u * u1 + ga * v * v1
                            if den != 0.0:
                                t = dx * gc * u * v1 / den
                        else:  # 3-point model
                            if last == 1:
                                xp, fp = xl, fl
                            else:
                                xp, fp = xr, fr
                            qp = fp * k
                            u = xp - x1
                            den = dx * (qp - q1) - u * qp * c
                            if den != 0.0:
                                t = dx * u * q1 * (qp - 1.0) / den
                if math.isfinite(t):
                    a = abs(q1)
                    lim = 0.7 * (dx * a if a < 1.0 else dx)  # c * 0.7 * d
                    dev = t * c + dx * q1  # c * (x - xs)
                    if abs(dev) > lim:  # Clamp: t = ts +- 0.7*d
                        t = (math.copysign(lim, dev) - dx * q1) / c
                    t += x1
                    x3 = t if t < x2 else x2
                else:
                    x3 = safe_secant(x1, y1, x2, y2)
            epsx = xtol * max(abs(x3), 1)
            # Closing step: when A&B converges from one side, its next point lands within epsx/2
            # of the endpoint just evaluated and the bracket does not shrink. A step of epsx/2
            # towards the far side then crosses the root and closes the bracket.
            h = 0.5 * epsx
            if last == 1:
                if x3 - x1 < h and x1 + h < x2:
                    x3 = x1 + h
            elif x2 - x3 < h and x2 - h > x1:
                x3 = x2 - h
        if dx <= epsx:  # x-convergence check
            return x3

        switching = False  # This bisection switches to A&B
        if bisection:
            y3 = f(x3) - y  # Function value at midpoint
            dy = f2 - f1
            if math.isfinite(dy):  # Avoids overflow in the calculations below
                ym = (f1 + f2) * 0.5  # Ordinate of chord at midpoint; f1, f2 have opposite signs
                r = 1.0 - abs(ym / dy)  # Symmetry factor
                k = r * r  # Deviation factor
                # k*|ym| + k*|y3| cannot overflow; an infinite y3 fails the test.
                if abs(ym - y3) < (k * abs(ym) + k * abs(y3)) * margin:
                    bisection = False
                    switching = True
                    threshold = C * dx  # Safety factor: skips two AB steps before the first fallback
                    y1, y2 = f1, f2  # A&B starts from the true residuals
        else:
            # If x3 got clamped, reuse the true residual stored at the endpoint.
            if x3 == x1:
                y3 = f1
            elif x3 == x2:
                y3 = f2
            else:
                y3 = f(x3) - y

            threshold *= 0.5

        ay3 = abs(y3)
        if not ay3 > epsy:  # Exit on y-convergence or NaN with a single branch on the hot path
            if ay3 <= epsy:
                return x3
            # A NaN residual has no usable sign, so the bracket cannot be updated.
            return _NAN
        if bisection:
            if same_sign(f1, y3):  # Same sign check
                xl, fl = x1, f1
                x1, f1, last = x3, y3, 1
            else:
                xr, fr = x2, f2
                x2, f2, last = x3, y3, -1
        else:
            yl, yr = f1, f2  # True residuals of the bracket before the update
            if same_sign(f1, y3):  # Same sign check
                if side == 1:
                    y2 *= ab_factor(y3, y1)
                elif not switching or ay3 <= PLATEAU_RATIO * abs(yl):
                    side = 1  # A switching bisection on a plateau starts the A&B phase afresh
                if x3 != x1:
                    xl, fl = x1, f1
                x1, y1, f1, last = x3, y3, y3, 1  # Also store the unmodified y1 value to be used for bisection fallback
            else:
                if side == -1:
                    y1 *= ab_factor(y3, y2)
                elif not switching or ay3 <= PLATEAU_RATIO * abs(yr):
                    side = -1  # A switching bisection on a plateau starts the A&B phase afresh
                if x3 != x2:
                    xr, fr = x2, f2
                x2, y2, f2, last = x3, y3, y3, -1  # Also store the unmodified y2 value to be used for bisection fallback

            # Fallback if AB fails to reduce the bracket width, unless it still shrinks the residual more than 42 times
            # (2^(1074/200) = 41.4: at this rate the residual underflows within 200 steps from |y| = 1), or more than
            # 4 times for no more than MAX_RESIDUAL_STEPS consecutive steps. Near a root where |f| grows as x^2, a 4x
            # smaller residual halves the distance to the root, as bisection does.
            if x2 - x1 > threshold:
                y_min = min(abs(yl), abs(yr))  # Best true residual of the bracket
                if 42 * ay3 < y_min:
                    pass  # Fast residual progress: needs no cap
                elif residual_steps < MAX_RESIDUAL_STEPS and 4 * ay3 < y_min:
                    residual_steps += 1
                else:
                    bisection = True
                    side = 0
                    margin *= 0.5
                    residual_steps = 0
            else:
                residual_steps = 0

    return _NAN
