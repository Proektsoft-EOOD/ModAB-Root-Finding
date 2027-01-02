# cython: language_level=3
# cython: boundscheck=False
# cython: wraparound=False
# cython: cdivision=True
# cython: initializedcheck=False

from libc.math cimport (fabs, NAN, INFINITY, isnan, isinf, isfinite, isnormal,
                        copysign, nextafter, nearbyint, exp, log)
from libc.float cimport DBL_MAX

# The smaller of two numbers. As a C expression, it compiles to a single instruction. Python's
# conditional expression and min() become if/else in C, which MSVC compiles to a branch.
cdef extern from *:
    """
    #include <float.h>
    #define DMIN(a, b) ((a) < (b) ? (a) : (b))
    #ifndef DBL_TRUE_MIN /* The smallest positive number. It is in <float.h> since C11. */
        #define DBL_TRUE_MIN 4.9406564584124654e-324
    #endif
    /* Exponents above this belong to jumps, or to functions like a logarithm */
    #define MAX_EXPONENT 12.0
    #define MAX_FITS 12
    """
    double dmin "DMIN"(double a, double b) noexcept nogil
    const double DBL_TRUE_MIN
    const double MAX_EXPONENT
    const int MAX_FITS


# ---------------------------------------------------------------------------
# Port of the reference implementation in C#/Root/Solvers/RModAB.cs.
#
# The helpers below hold the numerics and the overflow/NaN safeguards, with the
# same names and order of operations. In all of them, b is the point evaluated
# last, a is the opposite end of the bracket, and a0, b0 are the points dropped
# last beyond a and b. A side that has none yet takes it at infinity.
# ---------------------------------------------------------------------------

cdef struct Node:
    double x
    double y


cdef inline double evaluate(object f, double x, double y) except? -1.0:
    # The cast makes the subtraction in C. Without it, it is done on Python objects,
    # which allocates two more of them for each evaluation.
    return <double>f(x) - y


cdef inline double x_tolerance(double xtol, double x) noexcept nogil:
    x = fabs(x)
    return xtol * (x if x > 1.0 else 1.0)


cdef inline bint same_sign(double x, double y) noexcept nogil:
    return (x < 0.0 and y < 0.0) or (x > 0.0 and y > 0.0)


# Checks if x is within the bracket, ends included. The order of a and b does not matter.
# False for NaN.
cdef inline bint is_inside(double x, Node a, Node b) noexcept nogil:
    if a.x < b.x:
        return a.x <= x and x <= b.x
    return b.x <= x and x <= a.x


# Closing step: x falls within eps/2 of an end of the bracket. Step inside from that end, to
# get to the other side of the root. At b, the step is eps/2. Returns an end of the bracket
# if there are no numbers inside.
cdef inline double closing_step(double x, Node a, Node b, Node a0, double eps,
                                double *threshold) noexcept nogil:
    cdef double h = 0.5 * eps
    cdef double dx = a.x - b.x
    cdef double u
    cdef bint is_longer
    if fabs(x - a.x) <= h:
        # At the retained end a, it is the step of the secant through a and the point dropped
        # beyond it, if that is longer and ends at least eps/2 before b. Otherwise only a step
        # that falls on a itself is moved.
        u = fabs(a.x - a0.x) * (fabs(a.y) / (fabs(a0.y) - fabs(a.y)))
        is_longer = u > h and u < fabs(dx) - h
        if not is_longer and x != a.x:
            return x

        x = a.x - copysign(u if is_longer else h, dx)
        if eps < threshold[0]:  # If a is just flat: bisect
            threshold[0] = eps
    else:
        x = b.x + copysign(h, dx)

    if x != a.x and x != b.x:
        return x

    # eps/2 is lost to rounding: take the next number inside
    return nextafter(x, b.x if x == a.x else a.x)


# Compares the midpoint value y3 with that of the chord. The more symmetric the bracket, the
# larger the allowed deviation. Infinite values fail the test.
cdef inline bint is_near_linear(double y1, double y2, double y3, double margin) noexcept nogil:
    cdef double dy = y2 - y1
    cdef double ym = 0.5 * (y1 + y2)
    cdef double r = 1.0 - fabs(ym / dy)
    cdef double k = margin * r * r
    return isfinite(dy) and fabs(ym - y3) < k * fabs(ym) + k * fabs(y3)


# Checks if c*(x - r)^m, with any m > 0, can pass through the ends of the bracket and its midpoint y3.
# Then, the end on the side of y3 exceeds both y3 and the opposite end.
cdef inline bint can_be_power(double y1, double y2, double y3) noexcept nogil:
    if y3 > 0.0:
        return y1 + y2 > 0.0 and (y1 > y3 or y2 > y3)
    return y1 + y2 < 0.0 and (y1 < y3 or y2 < y3)


# sign(y)*|y/scale|^p for y != 0. It is faster than pow and exact enough here.
# The result is never 0, so it keeps its sign.
cdef double signed_power(double y, double p, double log_scale) noexcept nogil:
    cdef double t = exp(p * (log(fabs(y)) - log_scale))
    return copysign(DBL_TRUE_MIN if t < DBL_TRUE_MIN else t, y)


# The opposite of signed_power, with p = 1/power
cdef double inverse_power(double y, double p, double log_scale) noexcept nogil:
    cdef double t = exp(p * log(fabs(y)) + log_scale)
    return copysign(DBL_TRUE_MIN if t < DBL_TRUE_MIN else t, y)


# An odd exponent within 10 % of m, or a multiple of 1/2, if m is that close to it. Otherwise 0.
# A smooth function that changes its sign has an odd m, and its inverse an odd 1/m.
cdef double snap_exponent(double m, double error, double margin) noexcept nogil:
    cdef double odd = 2.0 * nearbyint(0.5 * (m - 1.0)) + 1.0
    cdef double halves
    if fabs(m - odd) <= 0.1 * margin * odd:
        return odd

    halves = nearbyint(2.0 * m)
    return 0.5 * halves if fabs(2.0 * m - halves) <= (error + 2e-3) * halves else 0.0


# Fits h = 1/m > 1 to (p^h + q^h)/(1 + q^h) = c: the power function then passes through both ends of
# the bracket and the point b between them. p and q are the ordinates at the ends on the side of b and
# on the opposite one, relative to that of b, and c is the width of the bracket relative to the
# distance from b to the opposite end. NaN if no such h up to MAX_EXPONENT is found.
# The equation is solved as p^h = c + (c - 1)*q^h, divided by q^h if q > 1. Its residual
# F(h) = a*h - ln(s + v*exp(-b*h)) is concave, and the exponential is at most 1 and known at h = 1.
# The first crossing, on the rising branch, is found by Halley's method.
# The result is an estimate, and the detector uses it only if two steps agree. If q > p, there are
# two such h or none. A near miss at the maximum of F may also give a result.
cdef double fit_steep_exponent(double p, double q, double c) noexcept nogil:
    cdef double a, b, s, v, t, h, u, w, d, g, k, d2, n, n_min, dh, h4, p2, p4
    cdef int i
    if not (p > 1.0 and q > 0.0 and c > 1.0 and isfinite(p) and isfinite(q) and isfinite(c)):
        return NAN

    # The left side L(h) cannot reach c. These bounds need no logarithms and reject most steps
    # at kinks and jumps.
    if q >= p:
        if c >= 1.0 + p / q:  # L(h) < 1 + (p/q)^h <= 1 + p/q
            return NAN
    elif p < 2.0:
        p2 = p * p
        p4 = p2 * p2
        if p4 * p4 * p4 < c:  # L(h) <= p^h <= p^MAX_EXPONENT
            return NAN

    if q > 1.0:
        a = log(p / q)
        b = log(q)
        s = c - 1.0
        v = c
        t = 1.0 / q
    else:
        a = log(p)
        b = -log(q)
        s = c
        v = c - 1.0
        t = q
    h = 1.0  # t = exp(-b*h)
    for i in range(8):
        u = v * t
        w = s + u
        if not isfinite(w):
            return NAN

        d = a + b * (u / w)  # F'
        if d <= 0.0:  # Beyond the maximum
            return NAN

        g = log(w) - a * h  # -F
        if i == 0 and g <= 0.0:  # m > 1
            return NAN

        k = b * b * (u / w) * (s / w)  # -F''
        d2 = d * d
        if d2 == 0.0:
            return NAN

        # The step of Halley's method, at most twice that of Newton's. The next h is at most 4*h.
        n = d2 - 0.5 * g * k
        n_min = 0.5 * d2
        dh = g * d / (n if n > n_min else n_min)
        h4 = 4.0 * h
        h += dh
        if h4 < h:
            h = h4

        if not (h >= 1.0 and h <= MAX_EXPONENT):  # Also for NaN
            return NAN

        if fabs(dh) < 0.02 * h:  # The stop is heuristic
            return h

        t = exp(-b * h)

    return NAN


# Checks if the root is steep, f(x) ~ c*(x - r)^m with m < 1, by fitting this model to the interpolation
# steps: to both ends of the bracket before the step, a and b0, and the point b inside.
cdef struct SteepRootDetector:
    int fits  # Fits made. At the limit, they stop.
    double p, q  # The first step that looks steep. It is fitted only if the next one is.
    double c  # Its ratio of distances and then that of the last such step. 0 if there is none.
    double h  # The last exponent fitted, 0 if none was tried, or -1 if the fits failed


# Called after an interpolation step that is slow, although the bracket does not lag behind. Returns
# the exponent 1/m > 1 that makes the function linear at the root, or 1 if it is not certain: the
# exponents of two such steps must agree within 5 % (less after each return to bisection).
cdef double steep_root_power(SteepRootDetector *s, Node a, Node b, Node b0,
                             double margin) noexcept nogil:
    cdef double c, p, q, h, error
    cdef double power = 1.0
    if s.fits >= MAX_FITS:
        return 1.0

    c = (b0.x - a.x) / (b.x - a.x)
    if not ((b0.y - a.y) / (b.y - a.y) < 0.97 * c):  # f does not grow less than linearly from b to b0
        s.c = s.h = 0.0
        return 1.0

    p = b0.y / b.y
    q = -a.y / b.y
    if s.c != 0.0:  # Not the first such step. Fast and closing steps between them are skipped.
        s.fits += 1
        h = fit_steep_exponent(p, q, c)
        if not isnan(h):
            if s.h == 0.0:
                s.h = fit_steep_exponent(s.p, s.q, s.c)

            error = fabs(h - s.h)
            s.h = h
            if error <= 0.05 * margin * h:
                power = snap_exponent(h, error / h, margin)
                # An exponent that repeats within 0.1 % is not rounded by more than 0.2 %
                if power == 0.0 or (error < 0.001 * h and fabs(power - h) > 0.002 * h):
                    power = h
        elif s.h == 0.0:
            s.h = -1.0  # The next step has no exponent to agree with, so the first one is never fitted
    else:
        s.p = p
        s.q = q

    s.c = c
    return power


# Solves p^h - q^h = 2 for h = 1/m, which places the root of the power function in the bracket.
# It takes the logarithms of p and q.
# The product h*ln(p) depends only on r = ln(q)/ln(p), so a rational function of r replaces the
# iterations. Its error is below 0.12 % for r <= 0.98. For larger r, the root is within 3.5 % of the half
# width from the midpoint. The error grows there, but the result remains positive and finite.
cdef double fit_exponent(double lnp, double lnq) noexcept nogil:
    cdef double r = lnq / lnp
    return ((1.09811 + r * (-1.562382 + r * (0.553924 + r * (-0.09719 + r * 0.03509)))) /
            (lnp * (1.0 + r * (-1.752531 + r * (0.849116 + r * (-0.141262 + r * 0.050565))))))


# Makes the exponent from fit_exponent more exact, with one step of Halley's method for
# ln(2 + q^h) - h*ln(p) = 0. The step is limited to 10 times that of Newton's method.
cdef double refine_exponent(double lnp, double lnq, double h) noexcept nogil:
    cdef double qh = exp(lnq * h)
    cdef double t = 2.0 + qh
    cdef double g = log(t) - lnp * h
    cdef double d = lnp * t - lnq * qh  # The first derivative times -t
    cdef double d2 = d * d
    cdef double k = g * lnq * lnq * qh  # From the second derivative
    return h + g * t * d / (d2 - dmin(k, 0.9 * d2))


# Checks if the root is flat, f(x) ~ c*(x - r)^m, by fitting this model to the bisection steps:
# to both ends of the bracket and its midpoint. This needs no other evaluations of f.
# It finds a steep root too, if the bisection steps get to it first.
cdef struct FlatRootDetector:
    int steps  # Steps in a row that look flat
    int unsettled  # Steps with exponents that did not settle. At the limit, the fits stop.
    double y1, y2, y3  # The first step in the row: both ends and the midpoint
    double h1, h2  # Exponents fitted to the last two steps


# Called for the third step in a row that looks flat and the next ones, from a and b to y. The end
# dropped by the previous step is b0. Returns the exponent 1/m that makes the function linear at the
# root, or 1 if it is not certain: the last three exponents must settle within 5 % (less after each
# return to bisection). Those of a function like x^3 - c, which looks flat only from far away, drift.
cdef double flat_root_power(FlatRootDetector *s, double ya, double yb, double yb0, double y,
                            double margin) noexcept nogil:
    cdef bint is_a = (ya < 0.0) == (y < 0.0)
    cdef double p = (ya if is_a else yb) / y  # The end on the same side as the midpoint
    cdef double q = -(yb if is_a else ya) / y  # The opposite end
    cdef double h, limit, d1, d2, m, lnp, lnq, estimate, refined, power
    cdef bint is_1, is_steep
    if not (p > q and q > 0.0 and p > 1.0 and isfinite(p)):  # Out of range
        return 1.0

    if s.steps == 3:
        s.h1 = 0.0  # Fitted only if the next two agree
        s.h2 = fit_exponent(log(yb0 / yb), log(-ya / yb))

    lnp = log(p)
    lnq = log(q)
    h = fit_exponent(lnp, lnq)
    limit = 0.05 * margin * h
    d2 = fabs(h - s.h2)
    if s.h1 == 0.0 and d2 <= limit:
        is_1 = (s.y1 < 0.0) == (s.y3 < 0.0)
        s.h1 = fit_exponent(log((s.y1 if is_1 else s.y2) / s.y3), log(-(s.y2 if is_1 else s.y1) / s.y3))

    d1 = fabs(s.h2 - s.h1)
    s.h1 = s.h2
    s.h2 = h
    # For a pure power, both differences are just errors of the fit
    if not (d2 <= limit and d2 <= d1 + 3e-3 * h):  # Not settled. Also for NaN, if the ratios overflow.
        s.unsettled += 1
        return 1.0

    if not (h > 0.0 and h <= MAX_EXPONENT):
        return 1.0

    # After each return to bisection, m must be closer to an odd number. If it is neither odd, nor a
    # multiple of 1/2, as for x*|x|, it needs a more exact fit.
    is_steep = h > 1.0
    estimate = h if is_steep else 1.0 / h
    m = snap_exponent(estimate, d2 / h, margin)
    if m == 0.0:
        refined = refine_exponent(lnp, lnq, h)
        return refined if refined > 0.0 and refined <= MAX_EXPONENT else 1.0

    power = m if is_steep else 1.0 / m
    # Three exponents that agree within 0.3 % are not rounded by more than 1 %, as for sign(x)*|x|^3.2.
    # Closer ones may only be biased, as at a root with different constants on its two sides.
    if (d1 if d1 > d2 else d2) < 0.003 * h and fabs(m - estimate) > 0.01 * m:
        refined = refine_exponent(lnp, lnq, h)
        if refined > 0.0 and refined <= MAX_EXPONENT and fabs(refined - power) > 0.01 * power:
            power = refined

    return power


# Root of f(x) = (x - r)/(p*x^2 + q*x + s) through a, b (with the weight of a) and the dropped
# points a0, b0. A point at infinity turns it into the 3-point model with p = 0. Distances
# are relative to the bracket width and ordinates to fa - fb, so the scale does not matter.
cdef inline double rational_step(Node a, Node b, Node a0, Node b0, double weight) noexcept nogil:
    cdef double fa = a.y * weight
    cdef double fb = b.y
    cdef double w, k, yb, step, t, u, v, dy, da, db, ya, ya0, yb0, A, B, dya, s
    if fabs(fa) < fabs(fb):  # Measure from the end with the smaller ordinate
        a, b = b, a
        a0, b0 = b0, a0
        fa, fb = fb, fa

    w = a.x - b.x
    k = 1.0 / (fa - fb)
    yb = fb * k  # Within [-1/2, 0)
    step = w * yb  # The secant step. It cannot overflow.
    if not isnormal(yb):  # fa - fb or fb * k is out of range
        if k == 0.0:  # fa - fb is infinite: halve the ordinates. An infinite one gives bisection.
            return NAN if isinf(fa) else b.x - w * (0.5 * fb / (0.5 * fa - 0.5 * fb))

        if not isfinite(k):  # fa - fb is subnormal: plain secant
            return b.x - w * (fb / (fa - fb))

        t = w * k  # fb * k has underflowed: multiply by the width first
        if isfinite(t):
            step = t * fb

    u = w / (b.x - b0.x)
    v = w / (a0.x - a.x)  # 0 for a point at infinity
    dy = a.y - b.y
    db = dy - (b.y - b0.y) * u
    da = (a0.y - a.y) * v - dy
    # The curvature does not change sign: da and db have the same sign
    if u == 0.0 or v == 0.0 or same_sign(da, db):
        ya = fa * k
        ya0 = a0.y * k
        yb0 = b0.y * k
        A = ya0 * u * (1.0 + v)
        B = yb0 * v * (1.0 + u)
        dya = ya - ya0
        # The step in units of the secant step
        s = -(B * dya * (1.0 + v) + A * (ya - yb0)) / (
            B * (yb * dya * v + ya0) + A * (ya * (yb0 - yb) * u + yb0))
        if isfinite(s):
            step *= 0.3 if s < 0.3 else 1.7 if s > 1.7 else s

    return b.x - step


cpdef double modAB_root(object f, double x1, double x2, double y=0.0,
                        double xtol=1e-14, double ytol=0.0, int maxiter=200):
    """
    Finds the root of "f(x) = y" within the interval [x1, x2], using the rational version
    (RModAB) of the modified Anderson-Bjorck method:
        Ganchovski, N.; Smith, O.; Rackauckas, C.; Tomov, L.; Traykov, A.
        Improvements to the Modified Anderson-Bjorck (modAB) Root-Finding Algorithm.
        Algorithms 2026, 19, 332. https://doi.org/10.3390/a19050332
    f(x) must be continuous and sign(f(x1) - y) != sign(f(x2) - y).

    xtol is the tolerance for x: absolute for |x| < 1 and relative above it.
    ytol is the tolerance for f(x), absolute for |y| < 1 and relative to y above it.
    Returns NaN if there is no sign change, an end of the interval or y is not finite, f returns
    NaN, or the tolerance is not reached within maxiter iterations.

    The method starts with bisection and switches to Anderson-Bjorck (A&B) steps when the
    function is close to linear within the bracket. The A&B secant is corrected for curvature
    by a rational model through the bracket and the points dropped last on each side. It
    returns to bisection when the bracket lags behind. At a flat (multiple) or a steep root,
    f(x) - y ~ c*(x - r)^m with m > 1 or m < 1, it finds m from its steps and interpolates
    sign(f - y)*|f - y|^(1/m), which has a simple root there. The algorithm is described
    in the main README.md of the repository.
    """
    cdef Node a, b, a0, b0
    cdef double epsy, x, xs, y3, ay3, eps, width, h, m, ya, yb, y_min
    cdef bint is_ab = False, closing, switching, is_lagging, is_wrong_power
    cdef double weight = 1.0  # Anderson-Bjorck weight of a. The latest point b is never scaled.
    cdef double margin = 1.0  # Reduces the deviation allowed by the switching test: halved on each return to bisection
    cdef double threshold = 0.0  # Bracket width that bisection would have reached, times 4
    cdef int slow_steps = 0  # Steps in a row that lag behind, with the residual dropping 4 times
    cdef int fast_steps = 0  # The same, dropping 42 times
    cdef double power = 1.0  # Exponent 1/m of the ordinates. Less than 1 while solving for a flat root and more for a steep one.
    cdef double log_scale = 0.0  # Large exponents need scaling of the ordinates, against overflow
    cdef FlatRootDetector flat_root  # Finds this exponent from the bisection steps in a row
    cdef SteepRootDetector steep_root  # The same for m < 1, from the slow interpolation steps
    cdef int _
    flat_root.steps = flat_root.unsettled = 0
    steep_root.fits = 0
    steep_root.c = steep_root.h = 0.0
    if not (isfinite(x1) and isfinite(x2) and isfinite(y)):
        return NAN

    if x2 < x1:
        x1, x2 = x2, x1

    epsy = fabs(y)
    epsy = ytol * (epsy if epsy > 1.0 else 1.0)
    # The bracket: b is the point evaluated last and a is the opposite end
    a.x = x1
    a.y = evaluate(f, x1, y)
    if fabs(a.y) <= epsy:
        return x1

    b.x = x2
    b.y = evaluate(f, x2, y)
    if fabs(b.y) <= epsy:
        return x2

    # NaN has no usable sign, and same_sign is false for it, so it must be rejected separately
    if isnan(a.y) or isnan(b.y) or same_sign(a.y, b.y):
        return NAN  # No sign change - no root guaranteed

    # The points dropped last beyond a and b. A side that has none yet takes it at infinity.
    a0.x = -INFINITY
    a0.y = a.y
    b0.x = INFINITY
    b0.y = b.y
    for _ in range(maxiter):
        x = 0.5 * a.x + 0.5 * b.x  # Evaluate bracket midpoint
        if is_ab:
            xs = rational_step(a, b, a0, b0, weight)
            if is_inside(xs, a, b):
                x = xs
            # Otherwise, the step has overflowed or underflowed: keep the midpoint

        eps = x_tolerance(xtol, x)
        width = fabs(a.x - b.x)
        if width <= eps:  # x-convergence check
            return x

        h = 0.5 * eps
        closing = dmin(fabs(x - a.x), fabs(x - b.x)) <= h
        if closing:
            x = closing_step(x, a, b, a0, eps, &threshold)
            if x == a.x or x == b.x:  # There are no numbers left inside the bracket
                break

        y3 = evaluate(f, x, y)
        ay3 = fabs(y3)
        if not ay3 > epsy:  # Exit on y-convergence or NaN with a single branch on the hot path
            return x if ay3 <= epsy else NAN

        switching = False
        if is_ab:
            if power != 1.0:
                y3 = signed_power(y3, power, log_scale)
                ay3 = fabs(y3)
        elif is_near_linear(a.y, b.y, y3, margin):
            switching = True
        elif can_be_power(a.y, b.y, y3):
            flat_root.steps += 1
            if flat_root.steps == 1:
                flat_root.y1 = a.y
                flat_root.y2 = b.y
                flat_root.y3 = y3
            elif flat_root.steps >= 3 and flat_root.unsettled < 12:
                power = flat_root_power(&flat_root, a.y, b.y, b0.y, y3, margin)
                switching = power != 1.0
        else:
            flat_root.steps = 0

        if (b.y < 0.0) == (y3 < 0.0):  # The same sign: neither of them is zero or NaN
            if is_ab:  # a is retained once more: Anderson-Bjorck
                m = 1.0 - y3 / b.y
                weight *= m if m > 0.0 else 0.5
            b0 = b
        else:
            a0 = b0
            b0 = a
            a = b
            weight = 1.0
        b.x = x
        b.y = y3

        if switching:
            is_ab = True
            flat_root.steps = 0
            threshold = width if width < DBL_MAX else DBL_MAX
        elif is_ab:
            # The smaller residual of the bracket before this step. Its ends are now a and b0.
            ya = fabs(a.y)
            yb = fabs(b0.y)
            y_min = dmin(ya, yb)
            is_lagging = not (fabs(b.x - a.x) <= threshold)
            # At a steep root, the steps are slow, but the bracket does not lag behind. A lagging step
            # is not checked: a switch there would renew the limits below and weaken the worst case.
            if power == 1.0 and 6.0 * ay3 > y_min and not closing and not is_lagging:
                power = steep_root_power(&steep_root, a, b, b0, margin)
                switching = power > 1.0

            if switching:
                weight = 1.0
                slow_steps = fast_steps = 0
                threshold = 0.5 * fabs(b0.x - a.x)
            else:
                # Return to bisection if the bracket lags behind, unless the residual drops 42
                # times for up to 7 steps, or 4 times for up to 3 steps. A closing step that lags
                # behind always returns. Each return makes the next switch stricter.
                # The limits apply to the transformed residuals at a flat root. The true ones drop m
                # times faster in digits, so they would let the bracket lag for too long.
                # The power is wrong if the residual does not even halve at a flat root, or drop 8
                # times at a steep one. In the second case, the interpolation goes on without it,
                # unless the bracket lags behind.
                is_wrong_power = power != 1.0 and (2.0 if power < 1.0 else 8.0) * ay3 > y_min
                if not is_lagging and not is_wrong_power:
                    slow_steps = fast_steps = 0
                elif not (closing or is_wrong_power) and 42.0 * ay3 < y_min and fast_steps < 7:
                    fast_steps += 1
                elif not (closing or is_wrong_power) and 4.0 * ay3 < y_min and slow_steps < 3:
                    slow_steps += 1
                else:
                    is_ab = power > 1.0 and is_wrong_power and not closing and not is_lagging
                    weight = 1.0
                    margin *= 0.5
                    slow_steps = fast_steps = 0
                    steep_root.c = steep_root.h = 0.0
                    if power != 1.0:  # Restore the ordinates
                        m = 1.0 / power
                        a.y = inverse_power(a.y, m, log_scale)
                        a0.y = inverse_power(a0.y, m, log_scale)
                        b.y = inverse_power(b.y, m, log_scale)
                        b0.y = inverse_power(b0.y, m, log_scale)
                        power = 1.0
                threshold *= 0.5

        if switching and power != 1.0:  # Transform the ordinates
            ya = fabs(a.y)
            yb = fabs(b.y)
            log_scale = log(ya if ya > yb else yb) if power > 1.0 else 0.0
            a.y = signed_power(a.y, power, log_scale)
            a0.y = signed_power(a0.y, power, log_scale)
            b.y = signed_power(b.y, power, log_scale)
            b0.y = signed_power(b0.y, power, log_scale)

    # Out of iterations, or of numbers inside the bracket. The tolerance is out of reach,
    # unless the end that is larger in size meets it.
    x = a.x if fabs(a.x) > fabs(b.x) else b.x
    return x if fabs(a.x - b.x) <= x_tolerance(xtol, x) else NAN


# ---------------------------------------------------------------------------
# Test hooks
#
# The helpers above are `cdef inline ... nogil` so they stay inlined in the hot
# loop and are therefore invisible to Python. These thin wrappers exist solely so
# the edge-case suite can exercise the overflow/NaN paths directly; the solver
# never calls them.
# ---------------------------------------------------------------------------

def t_same_sign(double x, double y):
    return same_sign(x, y)


def t_is_near_linear(double y1, double y2, double y3, double margin):
    return is_near_linear(y1, y2, y3, margin)


def t_can_be_power(double y1, double y2, double y3):
    return can_be_power(y1, y2, y3)


def t_signed_power(double y, double p, double log_scale):
    return signed_power(y, p, log_scale)


def t_inverse_power(double y, double p, double log_scale):
    return inverse_power(y, p, log_scale)


def t_snap_exponent(double m, double error, double margin):
    return snap_exponent(m, error, margin)


def t_fit_steep_exponent(double p, double q, double c):
    return fit_steep_exponent(p, q, c)


cdef class t_SteepRootDetector:
    cdef SteepRootDetector s

    def __cinit__(self):
        self.reset()
        self.s.fits = 0

    def reset(self):
        self.s.c = self.s.h = 0.0

    def power(self, double xa, double ya, double xb, double yb, double xb0, double yb0,
              double margin):
        return steep_root_power(&self.s, Node(xa, ya), Node(xb, yb), Node(xb0, yb0), margin)

    @property
    def c(self):
        return self.s.c

    @property
    def h(self):
        return self.s.h

    @property
    def fits(self):
        return self.s.fits

    @fits.setter
    def fits(self, int value):
        self.s.fits = value


def t_fit_exponent(double lnp, double lnq):
    return fit_exponent(lnp, lnq)


def t_refine_exponent(double lnp, double lnq, double h):
    return refine_exponent(lnp, lnq, h)


def t_rational_step(double xa, double ya, double xb, double yb,
                    double xa0, double ya0, double xb0, double yb0, double weight=1.0):
    return rational_step(Node(xa, ya), Node(xb, yb), Node(xa0, ya0), Node(xb0, yb0), weight)


def t_closing_step(double x, double xa, double ya, double xb,
                   double xa0, double ya0, double eps, double threshold):
    x = closing_step(x, Node(xa, ya), Node(xb, 0.0), Node(xa0, ya0), eps, &threshold)
    return x, threshold
