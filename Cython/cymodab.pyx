# cython: language_level=3
# cython: boundscheck=False
# cython: wraparound=False
# cython: cdivision=True
# cython: initializedcheck=False

from libc.math cimport fabs, NAN, isnan, isinf, isfinite, copysign

ctypedef double (*func_type)(double) nogil

cdef inline double c_max(double a, double b) noexcept nogil:
    return a if a > b else b

cdef inline double c_min(double a, double b) noexcept nogil:
    return a if a < b else b

cdef inline double c_clamp(double x, double xmin, double xmax) noexcept nogil:
    return c_max(xmin, c_min(x, xmax))


# ---------------------------------------------------------------------------
# Shared safeguards
#
# These helpers carry the overflow/NaN postconditions that the bracketing
# solver relies on. They are the Cython form of the reference implementation in
# C#/Root/Node.cs and C#/Root/Solvers/{Solver,RModAB}.cs, so a change to the
# numerics belongs in one place rather than inline in the solver.
# ---------------------------------------------------------------------------

cdef inline bint same_sign(double x, double y) noexcept nogil:
    return (x < 0.0 and y < 0.0) or (x > 0.0 and y > 0.0)


cdef inline double safe_midpoint(double x1, double x2) noexcept nogil:
    return 0.5 * x1 + 0.5 * x2


cdef inline double safe_secant(double x1, double y1, double x2, double y2) noexcept nogil:
    cdef double a = fabs(y1)
    cdef double b = fabs(y2)
    cdef double den = a + b
    cdef double x
    if not den > 0.0:
        return safe_midpoint(x1, x2)

    if isinf(den):
        if isinf(a) or isinf(b):
            return safe_midpoint(x1, x2)
        a *= 0.5
        b *= 0.5
        den = a + b

    x = (b / den) * x1 + (a / den) * x2
    return c_clamp(x, x1, x2)


cdef inline double ab_factor(double y3, double y_moved) noexcept nogil:
    cdef double m = 1.0 - y3 / y_moved
    return m if m > 0.0 else 0.5


# Root of the linear-fractional model  f(x) = (x - r) / (p*x + q)  through the bracket
# (x1, y1), (x2, y2) and a third point (x3, f3) outside it. The bracket ordinates are the
# A&B-corrected residuals and f3 is the true residual of the dropped endpoint. The model fits
# both nearly-quadratic shapes and functions with a pole; for a straight line it gives the
# secant point. With w = x2 - x1, u = x3 - x1 and the residuals relative to y2,
# q1 = y1/y2 and q3 = f3/y2 (so the step does not depend on the scale of f), and
# c = 1 - q1 > 1, the root is
#     r = x1 + t,   t = w*u*q1*(q3 - 1) / (w*(q3 - q1) - u*q3*c),
# two divisions per step, 1/y2 and this one. The A&B secant point is xs = x1 - w*q1/c and
# its distance to the nearer endpoint is d = w*min(|q1|, 1)/c. The step is kept within
# 0.7*d of xs (on a plateau the model degenerates towards a step function), so it stays
# at least 0.3*d inside the bracket. Multiplied by c, the test reads
#     |t*c + w*q1| <= 0.7*w*min(|q1|, 1),
# with no division. A step outside it is clamped to xs +- 0.7*d on the side the model
# points to; this did better than the A&B secant in randomized-bracket tests and on
# 200,000 random functions, where factors 0.6 to 0.9 differed little.
# A non-finite 1/y2 (a zero or subnormal y2) or a non-finite t (overflow in its terms, or a
# NaN third point when no endpoint was dropped on that side yet) falls back to the A&B
# secant. A step that rounds onto x2 returns x2. Its residual is already stored, so the
# caller reuses it instead of evaluating f; the closing step may first move the point to
# x2 - epsx/2.
cdef inline double rational_step(double x1, double y1, double x2, double y2,
                                 double x3, double f3) noexcept nogil:
    cdef double k = 1.0 / y2
    if not isfinite(k):
        return safe_secant(x1, y1, x2, y2)

    cdef double q1 = y1 * k
    cdef double q3 = f3 * k
    cdef double c = 1.0 - q1
    cdef double w = x2 - x1
    cdef double u = x3 - x1
    cdef double t = w * u * q1 * (q3 - 1.0) / (w * (q3 - q1) - u * q3 * c)
    if not isfinite(t):
        return safe_secant(x1, y1, x2, y2)

    cdef double a = fabs(q1)
    cdef double lim = 0.7 * (w * a if a < 1.0 else w)  # c * 0.7 * d
    cdef double dev = t * c + w * q1                     # c * (x - xs)
    if fabs(dev) > lim:  # Clamp: t = ts +- 0.7*d
        t = (copysign(lim, dev) - w * q1) / c
    cdef double x = x1 + t
    # Rounding can put x on x2 when the bracket is a few ulps wide.
    return x if x < x2 else x2


# Root of the model  f(x) = (x - r) / (p*x^2 + q*x + s)  through the bracket (x1, y1), (x2, y2)
# and the endpoints dropped on each side, (xl, fl) left of it and (xr, fr) right of it. The
# bracket ordinates are the A&B-corrected residuals and fl, fr are true residuals, as in
# rational_step. The model contains the 3-point one (p = 0) and the secant, so it is exact
# for them too. Through the four latest iterates such a model has order 1.928
# (t^4 = t^3 + t^2 + t + 1) against 1.839 for three; here the dropped endpoints can be older.
# With h = 1/f, the condition that (x - r)*h is a quadratic gives
#     r = x1 + h[x2, xl, xr] / h[x1, x2, xl, xr].
# The root does not change when all h are multiplied by one factor. With the residuals
# relative to y2 as in rational_step (q1 = y1/y2, ql = fl/y2, qr = fr/y2, c = 1 - q1) and h
# multiplied by q1*ql*qr, every h becomes a product of q's and needs no division. With the
# distances u = (x1 - xl)/w and v = (xr - x2)/w in units of w = x2 - x1, this is r = x1 + t,
#     A = qr*(ql*c*u + ql - q1),   B = ql*(q1*(1 - qr) + qr*c*v),
#     C = q1*(ql*(1 - qr)*(1 + u) + qr*(1 - ql)*v),
#     t = w*C*u*(1 + v) / (B*u*(1 + u) + A*v*(1 + v)),
# where -A and B are the left and right second divided differences of h, scaled. Three
# divisions: 1/y2 and 1/w, which are independent, and the one for t. The distances are taken
# in units of w so that the products of up to four of them do not underflow or overflow for
# brackets far from 1 in size (with w itself, the step broke when x was scaled by 2^+-300).
# The step is clamped as in rational_step, within 0.7 of the distance from the A&B secant
# point to the nearer endpoint.
# On the 101 benchmark problems (C#): 1844 evaluations against 1870 with three points; on
# 200,000 random functions -0.76 %, with no failures, and on random sub-brackets -1.2 %.
# A non-finite 1/y2 or t (a zero or subnormal y2 after A&B scaling, or overflow) falls back
# to the A&B secant.
# The dropped endpoints can lie from 1e-16 to 1e15 bracket widths away (u, v). A point very
# close to the bracket makes the divided difference sensitive to errors in f, but the 3-point
# step has the same exposure through the same point, and the clamp bounds the damage; a very
# distant point fixes only the model's far-field behaviour (p -> 0 as xr -> infinity while
# f(xr) stays away from 0), so the step tends to the 3-point one through the other dropped
# endpoint. Guards that skip such points (u or v outside [1e-8, inf), [1e-4, inf), [0, 1e4],
# [1e-6, 1e6], ...) were neutral or worse on the benchmark, on random brackets and functions,
# and on the benchmark with noise of 1e-14 to 1e-8 added to f.
cdef inline double rational_step4(double x1, double y1, double x2, double y2,
                                  double xl, double fl, double xr, double fr) noexcept nogil:
    cdef double k = 1.0 / y2
    if not isfinite(k):
        return safe_secant(x1, y1, x2, y2)

    cdef double q1 = y1 * k
    cdef double ql = fl * k
    cdef double qr = fr * k
    cdef double c = 1.0 - q1
    cdef double w = x2 - x1
    cdef double s = 1.0 / w
    cdef double u = (x1 - xl) * s
    cdef double v = (xr - x2) * s
    cdef double A = qr * (ql * c * u + (ql - q1))
    cdef double qr1 = 1.0 - qr
    cdef double u1 = 1.0 + u
    cdef double v1 = 1.0 + v
    cdef double B = ql * (q1 * qr1 + qr * c * v)
    cdef double C = q1 * (ql * qr1 * u1 + qr * (1.0 - ql) * v)
    cdef double t = w * C * u * v1 / (B * u * u1 + A * v * v1)
    if not isfinite(t):
        return safe_secant(x1, y1, x2, y2)

    cdef double a = fabs(q1)
    cdef double lim = 0.7 * (w * a if a < 1.0 else w)  # c * 0.7 * d, see rational_step
    cdef double dev = t * c + w * q1                     # c * (x - xs)
    if fabs(dev) > lim:
        t = (copysign(lim, dev) - w * q1) / c
    cdef double x = x1 + t
    return x if x < x2 else x2


# True if the second divided differences on the left (xl, x1, x2) and on the right
# (x1, x2, xr) have opposite signs: an inflection within the bracket, where a model with
# one-signed curvature does worse than the secant. Scaled by positive factors, they are
#     pl = (f2 - f1)*(x1 - xl) - (f1 - fl)*(x2 - x1),
#     pr = (fr - f2)*(x2 - x1) - (f2 - f1)*(xr - x2),
# so only their signs are compared, with no division or product of the two.
# False when xl or xr is NaN (no endpoint dropped on that side yet).
cdef inline bint curvature_changes_sign(double xl, double fl, double x1, double f1,
                                        double x2, double f2, double xr, double fr) noexcept nogil:
    cdef double df = f2 - f1
    cdef double w = x2 - x1
    cdef double pl = df * (x1 - xl) - (f1 - fl) * w
    cdef double pr = (fr - f2) * w - df * (xr - x2)
    return (pl < 0.0 and pr > 0.0) or (pl > 0.0 and pr < 0.0)


cpdef double modAB_root(object f, double x1, double x2, double y=0.0,
                         double xtol=1e-14, double ytol=0.0, int maxiter=200):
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
    The overflow- and NaN-safe form of the interpolation lives in the shared
    safeguards above; the switching test is written so that it cannot overflow.
    The A&B phase adds two changes:
        1. Rational correction: the A&B secant is corrected for curvature by a 4-point rational
           model through the A&B-corrected bracket and the endpoints last dropped on each side
           (3 points, with the endpoint most recently dropped, while one side has none yet),
           with the step kept within 0.7 of the distance from the A&B secant point to the
           nearer endpoint. The plain A&B secant is used when the curvature changes sign
           within the bracket.
        2. Closing step: an A&B point is kept at least epsx/2 away from the endpoint that was
           just evaluated, so that one-sided convergence still closes the bracket.
    F(x) must be continuous and sign(F(x1)) != sign(F(x2))
    """
    cdef double epsy, y1, y2, f1, f2, x3, epsx, y3, ay3, ym, r, k, threshold, dx, dy, yl, yr, h, xp, fp
    cdef double C = 2.0  # Threshold safety factor
    cdef int side, bisection, switching, _
    cdef int last = 0  # Endpoint set by the last evaluation: 1 = x1, -1 = x2, 0 = none
    # Last endpoints dropped on the left and on the right
    cdef double xl = NAN, fl = NAN, xr = NAN, fr = NAN
    # A switching bisection whose midpoint reduces the residual of the replaced endpoint by less
    # than 1 % lies on a plateau; the first A&B step is then not rescaled.
    cdef double PLATEAU_RATIO = 0.99
    # Each return from A&B to bisection halves the margin of the switching test, so that
    # borderline switches are rejected after unsuccessful A&B phases.
    cdef double margin = 1.0
    cdef int MAX_RESIDUAL_STEPS = 3  # Max consecutive A&B steps kept by a 4x residual reduction alone
    cdef int residual_steps = 0
    cdef double y_min
    if x2 < x1:
        x1, x2 = x2, x1

    epsy = ytol * c_max(fabs(y), 1.0)
    y1 = f(x1) - y
    if fabs(y1) <= epsy:
        return x1

    y2 = f(x2) - y
    if fabs(y2) <= epsy:
        return x2

    # NaN has no usable sign, and same_sign is false for it, so it must
    # be rejected before the predicate is used to update a bracket.
    if isnan(y1) or isnan(y2) or same_sign(y1, y2):
        return NAN  # No sign change - no root guaranteed

    f1 = y1
    f2 = y2  # Values for symmetry check kept unmodified by A&B corrections
    side = 0
    bisection = 1
    threshold = x2 - x1  # Threshold to fall back to bisection if AB fails to shrink the interval enough
    for _ in range(maxiter):
        dx = x2 - x1  # Bracket width
        if bisection:
            x3 = safe_midpoint(x1, x2)
            epsx = xtol * c_max(fabs(x3), 1.0)
        else:
            # Rational correction through both dropped endpoints (4 points), or through the
            # one dropped by the last update while the other side has none yet (3 points),
            # or the A&B secant when the curvature changes sign within the bracket. A missing
            # endpoint is NaN, which fails the curvature test and the 3-point step, so it
            # needs no check of its own there. The 4-point model can follow an inflection,
            # but using it across one (even with a tighter clamp) helped atan/tanh/cubic by
            # 1-2 % and cost more on sign(x)|x|^q roots and on random sub-brackets.
            if curvature_changes_sign(xl, fl, x1, f1, x2, f2, xr, fr):
                x3 = safe_secant(x1, y1, x2, y2)
            elif not isnan(xl) and not isnan(xr):
                x3 = rational_step4(x1, y1, x2, y2, xl, fl, xr, fr)
            elif last == 1:
                x3 = rational_step(x1, y1, x2, y2, xl, fl)
            else:
                x3 = rational_step(x1, y1, x2, y2, xr, fr)
            epsx = xtol * c_max(fabs(x3), 1.0)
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

        switching = 0  # This bisection switches to A&B
        if bisection:
            y3 = f(x3) - y  # Function value at midpoint
            dy = f2 - f1
            if isfinite(dy):  # Avoids overflow in the calculations below
                ym = (f1 + f2) * 0.5  # Ordinate of chord at midpoint; f1, f2 have opposite signs
                r = 1.0 - fabs(ym / dy)  # Symmetry factor
                k = r * r  # Deviation factor
                # k*|ym| + k*|y3| cannot overflow; an infinite y3 fails the test.
                if fabs(ym - y3) < (k * fabs(ym) + k * fabs(y3)) * margin:
                    bisection = 0
                    switching = 1
                    threshold = C * dx  # Safety factor: skips two AB steps before the first fallback
                    y1 = f1  # A&B starts from the true residuals
                    y2 = f2
        else:
            # If x3 got clamped, reuse the true residual stored at the endpoint.
            if x3 == x1:
                y3 = f1
            elif x3 == x2:
                y3 = f2
            else:
                y3 = f(x3) - y

            threshold *= 0.5

        ay3 = fabs(y3)
        if not ay3 > epsy:  # Exit on y-convergence or NaN with a single branch on the hot path
            if ay3 <= epsy:
                return x3
            # A NaN residual has no usable sign, so the bracket cannot be updated.
            return NAN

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
                elif not switching or ay3 <= PLATEAU_RATIO * fabs(yl):
                    side = 1  # A switching bisection on a plateau starts the A&B phase afresh
                if x3 != x1:
                    xl, fl = x1, f1
                x1, y1, f1, last = x3, y3, y3, 1  # Also store the unmodified y1 value to be used for bisection fallback
            else:
                if side == -1:
                    y1 *= ab_factor(y3, y2)
                elif not switching or ay3 <= PLATEAU_RATIO * fabs(yr):
                    side = -1  # A switching bisection on a plateau starts the A&B phase afresh
                if x3 != x2:
                    xr, fr = x2, f2
                x2, y2, f2, last = x3, y3, y3, -1  # Also store the unmodified y2 value to be used for bisection fallback

            # Fallback if AB fails to reduce the bracket width, unless it still shrinks the residual more than 42 times
            # (2^(1074/200) = 41.4: at this rate the residual underflows within 200 steps from |y| = 1), or more than
            # 4 times for no more than MAX_RESIDUAL_STEPS consecutive steps. Near a root where |f| grows as x^2, a 4x
            # smaller residual halves the distance to the root, as bisection does.
            if x2 - x1 > threshold:
                y_min = c_min(fabs(yl), fabs(yr))  # Best true residual of the bracket
                if 42.0 * ay3 < y_min:
                    pass  # Fast residual progress: needs no cap
                elif residual_steps < MAX_RESIDUAL_STEPS and 4.0 * ay3 < y_min:
                    residual_steps += 1
                else:
                    bisection = 1
                    side = 0
                    margin *= 0.5
                    residual_steps = 0
            else:
                residual_steps = 0
    return NAN


# ---------------------------------------------------------------------------
# Test hooks
#
# The safeguards above are `cdef inline ... nogil` so they stay inlined in the
# hot loop and are therefore invisible to Python. These thin `cpdef` wrappers
# exist solely so the edge-case suite can exercise the overflow/NaN paths
# directly; the solver never calls them.
# ---------------------------------------------------------------------------

cpdef bint t_same_sign(double x, double y):
    return same_sign(x, y)

cpdef double t_safe_midpoint(double x1, double x2):
    return safe_midpoint(x1, x2)

cpdef double t_safe_secant(double x1, double y1, double x2, double y2):
    return safe_secant(x1, y1, x2, y2)
