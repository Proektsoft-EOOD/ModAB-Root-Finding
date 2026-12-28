import math

_NAN = float('nan')
_INF = float('inf')
_MAX_VALUE = 1.7976931348623157e308
_MIN_NORMAL = 2.2250738585072014e-308


# ---------------------------------------------------------------------------
# Port of the reference implementation in C#/Root/Solvers/RModAB.cs.
#
# The helpers below hold the numerics and the overflow/NaN safeguards. In all of
# them, (xb, yb) is the point evaluated last, (xa, ya) is the opposite end of the
# bracket, and (xa0, ya0), (xb0, yb0) are the points dropped last beyond a and b.
# A side that has none yet takes it at infinity. Python raises on a division by
# zero, where C# gives an infinity or NaN, so such denominators are tested first.
# ---------------------------------------------------------------------------

def same_sign(x, y):
    return (x < 0.0 and y < 0.0) or (x > 0.0 and y > 0.0)


def safe_midpoint(x1, x2):
    return 0.5 * x1 + 0.5 * x2


def is_near_linear(y1, y2, y3, margin):
    """
    Compares the midpoint value y3 with that of the chord. The more symmetric the bracket,
    the larger the allowed deviation. Infinite values fail the test.
    """
    dy = y2 - y1  # Not zero: y1 and y2 have opposite signs
    if not math.isfinite(dy):
        return False
    ym = 0.5 * (y1 + y2)
    r = 1.0 - abs(ym / dy)
    k = margin * r * r
    return abs(ym - y3) < k * abs(ym) + k * abs(y3)


def rational_step(xa, ya, xb, yb, xa0, ya0, xb0, yb0, weight=1.0):
    """
    Root of f(x) = (x - r)/(p*x^2 + q*x + s) through a, b (with the weight of a) and the
    dropped points a0, b0. A point at infinity turns it into the 3-point model with p = 0.
    Distances are relative to the bracket width and ordinates to fa - fb, so the scale does
    not matter. The result can be NaN, or outside the bracket.
    """
    fa = ya * weight
    fb = yb
    if abs(fa) < abs(fb):  # Measure from the end with the smaller ordinate
        xa, ya, xb, yb = xb, yb, xa, ya
        xa0, ya0, xb0, yb0 = xb0, yb0, xa0, ya0
        fa, fb = fb, fa

    w = xa - xb
    k = 1.0 / (fa - fb)  # Not zero: they have opposite signs, and the larger one is not zero
    gb = fb * k  # Always falls within [-1/2, 0)
    step = w * gb  # The secant step. It cannot overflow.
    if not _MIN_NORMAL <= abs(gb) <= _MAX_VALUE:  # fa - fb or fb * k is out of range
        if k == 0.0:  # fa - fb is infinite: halve the ordinates. An infinite one gives bisection.
            if math.isinf(fa):
                return _NAN
            return xb - w * (0.5 * fb / (0.5 * fa - 0.5 * fb))

        if not math.isfinite(k):  # fa - fb is subnormal: plain secant
            return xb - w * (fb / (fa - fb))

        t = w * k  # fb * k has underflowed: multiply by the width first
        if math.isfinite(t):
            step = t * fb

    u = w / (xb - xb0)
    v = w / (xa0 - xa)  # 0 for a point at infinity
    dy = ya - yb
    db = dy - (yb - yb0) * u
    da = (ya0 - ya) * v - dy
    # The curvature does not change sign: da and db have the same sign
    if u == 0.0 or v == 0.0 or same_sign(da, db):
        ga = fa * k
        ga0 = ya0 * k
        gb0 = yb0 * k
        A = ga0 * u * (1.0 + v)
        B = gb0 * v * (1.0 + u)
        dga = ga - ga0
        # The step in units of the secant step
        num = -(B * dga * (1.0 + v) + A * (ga - gb0))
        den = B * (gb * dga * v + ga0) + A * (ga * (gb0 - gb) * u + gb0)
        s = num / den if den != 0.0 else _NAN
        if math.isfinite(s):
            step *= min(max(s, 0.3), 1.7)
    return xb - step


def closing_step(x, xa, ya, xb, xa0, ya0, eps, threshold):
    """
    Closing step: x falls within eps/2 of an end of the bracket. Step inside from that end,
    to get to the other side of the root. At b, the step is eps/2. Returns the new x and
    threshold. x is an end of the bracket if there are no numbers inside.
    """
    h = 0.5 * eps
    dx = xa - xb
    if abs(x - xa) <= h:
        # At the retained end a, it is the step of the secant through a and the point dropped
        # beyond it, if that is longer and ends at least eps/2 before b. Otherwise only a step
        # that falls on a itself is moved.
        dy = abs(ya0) - abs(ya)
        u = abs(xa - xa0) * (abs(ya) / dy) if dy > 0.0 else 0.0
        is_longer = h < u < abs(dx) - h
        if not is_longer and x != xa:
            return x, threshold

        x = xa - math.copysign(u if is_longer else h, dx)
        threshold = min(threshold, eps)  # If a is just flat: bisect
    else:
        x = xb + math.copysign(h, dx)

    if x == xa:  # eps/2 is lost to rounding: take the next number inside
        x = math.nextafter(x, xb)
    elif x == xb:
        x = math.nextafter(x, xa)
    return x, threshold


def modAB_root(f, x1, x2, y, xtol=1e-14, ytol=0.0, maxiter=200):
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
    function is close to linear within the bracket (is_near_linear).

    1. Rational step (rational_step). The A&B secant is corrected for curvature by the model
           f(x) = (x - r) / (p*x^2 + q*x + s)
       through the bracket, with the A&B weight of the retained end, and the points dropped
       last on each side, with their true residuals. While one side has no dropped point yet,
       it is taken at infinity, which gives p = 0 and the model through three points. The step
       is expressed in units of the secant step, measured from the end with the smaller
       ordinate, and is kept within 0.3 to 1.7 of it. So it cannot leave the bracket, except
       by rounding. The plain A&B secant is used when the curvature changes sign within the
       bracket, i.e. the second divided differences on the left and on the right have
       opposite signs.
    2. Closing step (closing_step). A step that falls within half of the tolerance from an end
       of the bracket is moved inside, so that one-sided convergence still closes the bracket.
    3. Fallback. The method returns to bisection when the bracket lags behind the one that
       bisection would have reached, unless the residual drops fast enough: 42 times for up
       to 7 steps (2^(1074/200) = 41.4: at this rate the residual underflows within 200 steps
       from |y| = 1), or 4 times for up to 3 steps. Near a root where |f| grows as x^2, a 4x
       smaller residual halves the distance to the root, as bisection does.
       Each return halves the margin of the switching test.

    Only the retained end carries an A&B weight, and it is kept apart from the residual. So,
    the true residuals are always available for the switching test and the fallback.
    """
    if not (math.isfinite(x1) and math.isfinite(x2)):
        return _NAN

    if x2 < x1:
        x1, x2 = x2, x1

    epsy = ytol * max(abs(y), 1.0)
    y1 = f(x1) - y
    if abs(y1) <= epsy:
        return x1

    y2 = f(x2) - y
    if abs(y2) <= epsy:
        return x2

    # NaN has no usable sign, and same_sign is false for it, so it must be rejected separately
    if math.isnan(y1) or math.isnan(y2) or same_sign(y1, y2):
        return _NAN  # No sign change - no root guaranteed

    # The bracket: b is the point evaluated last and a is the opposite end
    xa, ya, xb, yb = x1, y1, x2, y2
    # The points dropped last beyond a and b. A side that has none yet takes it at infinity.
    xa0, ya0, xb0, yb0 = -_INF, ya, _INF, yb
    bisection = True
    weight = 1.0  # Anderson-Bjorck weight of a. The latest point b is never scaled.
    margin = 1.0  # Reduces the deviation allowed by the switching test: halved on each return to bisection
    threshold = 0.0  # Bracket width that bisection would have reached, times 4
    slow_steps = 0  # Steps in a row that lag behind, with the residual dropping 4 times
    fast_steps = 0  # The same, dropping 42 times
    for _ in range(maxiter):
        x = safe_midpoint(xa, xb)
        if not bisection:
            xs = rational_step(xa, ya, xb, yb, xa0, ya0, xb0, yb0, weight)
            if xa <= xs <= xb or xb <= xs <= xa:
                x = xs
            # Otherwise, the step has overflowed or underflowed: keep the midpoint

        eps = xtol * max(abs(x), 1.0)
        width = abs(xa - xb)
        if width <= eps:  # x-convergence check
            return x

        h = 0.5 * eps
        closing = abs(x - xa) <= h or abs(x - xb) <= h
        if closing:
            x, threshold = closing_step(x, xa, ya, xb, xa0, ya0, eps, threshold)
            if x == xa or x == xb:  # There are no numbers left inside the bracket
                break

        y3 = f(x) - y
        ay3 = abs(y3)
        if not ay3 > epsy:  # Exit on y-convergence or NaN with a single branch on the hot path
            return x if ay3 <= epsy else _NAN

        switching = bisection and is_near_linear(ya, yb, y3, margin)
        if (yb < 0.0) == (y3 < 0.0):  # The same sign: neither of them is zero or NaN
            if not bisection:  # a is retained once more: Anderson-Bjorck
                m = 1.0 - y3 / yb
                weight *= m if m > 0.0 else 0.5
        else:
            xa0, ya0 = xb0, yb0
            xa, ya, xb, yb = xb, yb, xa, ya
            weight = 1.0
        xb0, yb0 = xb, yb
        xb, yb = x, y3

        if switching:
            bisection = False
            threshold = min(width, _MAX_VALUE)
        elif not bisection:
            # Return to bisection if the bracket lags behind, unless the residual drops 42
            # times for up to 7 steps, or 4 times for up to 3 steps. A closing step that lags
            # behind always returns. Each return makes the next switch stricter.
            if abs(xb - xa) <= threshold:
                slow_steps = fast_steps = 0
            else:
                # The smaller residual of the bracket before this step. Its ends are now a and b0.
                y_min = min(abs(ya), abs(yb0))
                if not closing and 42.0 * ay3 < y_min and fast_steps < 7:
                    fast_steps += 1
                elif not closing and 4.0 * ay3 < y_min and slow_steps < 3:
                    slow_steps += 1
                else:
                    bisection = True
                    weight = 1.0
                    margin *= 0.5
                    slow_steps = fast_steps = 0
            threshold *= 0.5

    # Out of iterations, or of numbers inside the bracket. The tolerance is out of reach,
    # unless the end that is larger in size meets it.
    x = xa if abs(xa) > abs(xb) else xb
    return x if abs(xa - xb) <= xtol * max(abs(x), 1.0) else _NAN