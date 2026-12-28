# cython: language_level=3
# cython: boundscheck=False
# cython: wraparound=False
# cython: cdivision=True
# cython: initializedcheck=False

from libc.math cimport (fabs, NAN, INFINITY, isnan, isinf, isfinite, isnormal,
                        copysign, nextafter)
from libc.float cimport DBL_MAX

# The smaller of two numbers. As a C expression, it compiles to a single instruction. Python's
# conditional expression and min() become if/else in C, which MSVC compiles to a branch.
cdef extern from *:
    """
    #define DMIN(a, b) ((a) < (b) ? (a) : (b))
    """
    double dmin "DMIN"(double a, double b) noexcept nogil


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
    Returns NaN if there is no sign change, an end of the interval is not finite, f returns
    NaN, or the tolerance is not reached within maxiter iterations.

    The method starts with bisection and switches to Anderson-Bjorck (A&B) steps when the
    function is close to linear within the bracket. The A&B secant is corrected for curvature
    by a rational model through the bracket and the points dropped last on each side. It
    returns to bisection when the bracket lags behind. The algorithm is described in the
    docstring of Python/Native/ModAB.py.
    """
    cdef Node a, b, a0, b0
    cdef double epsy, x, xs, y3, ay3, eps, width, h, m, ya, yb
    cdef bint is_ab = False, closing, switching
    cdef double weight = 1.0  # Anderson-Bjorck weight of a. The latest point b is never scaled.
    cdef double margin = 1.0  # Reduces the deviation allowed by the switching test: halved on each return to bisection
    cdef double threshold = 0.0  # Bracket width that bisection would have reached, times 4
    cdef int slow_steps = 0  # Steps in a row that lag behind, with the residual dropping 4 times
    cdef int fast_steps = 0  # The same, dropping 42 times
    cdef int _
    if not (isfinite(x1) and isfinite(x2)):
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

        switching = not is_ab and is_near_linear(a.y, b.y, y3, margin)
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
            threshold = width if width < DBL_MAX else DBL_MAX
        elif is_ab:
            # Return to bisection if the bracket lags behind, unless the residual drops 42
            # times for up to 7 steps, or 4 times for up to 3 steps. A closing step that lags
            # behind always returns. Each return makes the next switch stricter.
            if fabs(b.x - a.x) <= threshold:
                slow_steps = fast_steps = 0
            else:
                # The smaller residual of the bracket before this step. Its ends are now a and b0.
                ya = fabs(a.y)
                yb = fabs(b0.y)
                if yb < ya:
                    ya = yb
                if not closing and 42.0 * ay3 < ya and fast_steps < 7:
                    fast_steps += 1
                elif not closing and 4.0 * ay3 < ya and slow_steps < 3:
                    slow_steps += 1
                else:
                    is_ab = False
                    weight = 1.0
                    margin *= 0.5
                    slow_steps = fast_steps = 0
            threshold *= 0.5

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


def t_rational_step(double xa, double ya, double xb, double yb,
                    double xa0, double ya0, double xb0, double yb0, double weight=1.0):
    return rational_step(Node(xa, ya), Node(xb, yb), Node(xa0, ya0), Node(xb0, yb0), weight)


def t_closing_step(double x, double xa, double ya, double xb,
                   double xa0, double ya0, double eps, double threshold):
    x = closing_step(x, Node(xa, ya), Node(xb, 0.0), Node(xa0, ya0), eps, &threshold)
    return x, threshold
