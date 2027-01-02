import math

_NAN = float('nan')
_INF = float('inf')
_MAX_VALUE = 1.7976931348623157e308
_MIN_NORMAL = 2.2250738585072014e-308
_MIN_VALUE = 5e-324  # The smallest positive number
_MAX_EXPONENT = 12.0  # Exponents above this belong to jumps, or to functions like a logarithm
_MAX_FITS = 12


# ---------------------------------------------------------------------------
# Port of the reference implementation in C#/Root/Solvers/RModAB.cs.
#
# The helpers below hold the numerics and the overflow/NaN safeguards. In all of
# them, (xb, yb) is the point evaluated last, (xa, ya) is the opposite end of the
# bracket, and (xa0, ya0), (xb0, yb0) are the points dropped last beyond a and b.
# A side that has none yet takes it at infinity. Python raises on a division by
# zero, on the logarithm of zero and when math.exp overflows, where C# gives an
# infinity or NaN, so these are tested first.
# ---------------------------------------------------------------------------

def same_sign(x, y):
    return (x < 0.0 and y < 0.0) or (x > 0.0 and y > 0.0)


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


def can_be_power(y1, y2, y3):
    """
    Checks if c*(x - r)^m, with any m > 0, can pass through the ends of the bracket and its
    midpoint y3. Then, the end on the side of y3 exceeds both y3 and the opposite end.
    """
    if y3 > 0.0:
        return y1 + y2 > 0.0 and (y1 > y3 or y2 > y3)
    return y1 + y2 < 0.0 and (y1 < y3 or y2 < y3)


def safe_exp(t):
    """math.exp raises when it overflows, where C# gives an infinity"""
    try:
        return math.exp(t)
    except OverflowError:
        return _INF


def signed_power(y, p, log_scale=0.0):
    """sign(y)*|y/scale|^p for y != 0. The result is never 0, so it keeps its sign."""
    t = safe_exp(p * (math.log(abs(y)) - log_scale))
    return math.copysign(_MIN_VALUE if t < _MIN_VALUE else t, y)


def inverse_power(y, p, log_scale=0.0):
    """The opposite of signed_power, with p = 1/power"""
    t = safe_exp(p * math.log(abs(y)) + log_scale)
    return math.copysign(_MIN_VALUE if t < _MIN_VALUE else t, y)


def snap_exponent(m, error, margin):
    """
    An odd exponent within 10 % of m, or a multiple of 1/2, if m is that close to it. Otherwise 0.
    A smooth function that changes its sign has an odd m, and its inverse an odd 1/m.
    """
    odd = 2.0 * round(0.5 * (m - 1.0)) + 1.0
    if abs(m - odd) <= 0.1 * margin * odd:
        return odd

    halves = round(2.0 * m)
    return 0.5 * halves if abs(2.0 * m - halves) <= (error + 2e-3) * halves else 0.0


def fit_steep_exponent(p, q, c):
    """
    Fits h = 1/m > 1 to (p^h + q^h)/(1 + q^h) = c: the power function then passes through both ends
    of the bracket and the point b between them. p and q are the ordinates at the ends on the side
    of b and on the opposite one, relative to that of b, and c is the width of the bracket relative
    to the distance from b to the opposite end. NaN if no such h up to _MAX_EXPONENT is found.
    The equation is solved as p^h = c + (c - 1)*q^h, divided by q^h if q > 1. Its residual
    F(h) = a*h - ln(s + v*exp(-b*h)) is concave, and the exponential is at most 1 and known at
    h = 1. The first crossing, on the rising branch, is found by Halley's method.
    The result is an estimate, and the detector uses it only if two steps agree. If q > p, there
    are two such h or none. A near miss at the maximum of F may also give a result.
    """
    if not (p > 1.0 and q > 0.0 and c > 1.0 and math.isfinite(p) and math.isfinite(q) and math.isfinite(c)):
        return _NAN

    # The left side L(h) cannot reach c. These bounds need no logarithms and reject most steps
    # at kinks and jumps.
    if q >= p:
        if c >= 1.0 + p / q:  # L(h) < 1 + (p/q)^h <= 1 + p/q
            return _NAN
    elif p < 2.0:
        p4 = p * p
        p4 *= p4
        if p4 * p4 * p4 < c:  # L(h) <= p^h <= p^_MAX_EXPONENT
            return _NAN

    if q > 1.0:
        a = math.log(p / q)
        b = math.log(q)
        s = c - 1.0
        v = c
        t = 1.0 / q
    else:
        a = math.log(p)
        b = -math.log(q)
        s = c
        v = c - 1.0
        t = q
    h = 1.0  # t = exp(-b*h)
    for i in range(8):
        u = v * t
        w = s + u
        if not math.isfinite(w):
            return _NAN

        d = a + b * (u / w)  # F'
        if d <= 0.0:  # Beyond the maximum
            return _NAN

        g = math.log(w) - a * h  # -F
        if i == 0 and g <= 0.0:  # m > 1
            return _NAN

        k = b * b * (u / w) * (s / w)  # -F''
        d2 = d * d
        if d2 == 0.0:
            return _NAN

        # The step of Halley's method, at most twice that of Newton's. The next h is at most 4*h.
        n = d2 - 0.5 * g * k
        n_min = 0.5 * d2
        dh = g * d / (n if n > n_min else n_min)
        h4 = 4.0 * h
        h += dh
        if h4 < h:
            h = h4
        if not 1.0 <= h <= _MAX_EXPONENT:  # Also for NaN
            return _NAN

        if abs(dh) < 0.02 * h:  # The stop is heuristic
            return h

        t = math.exp(-b * h)
    return _NAN


class SteepRootDetector:
    """
    Checks if the root is steep, f(x) ~ c*(x - r)^m with m < 1, by fitting this model to the
    interpolation steps: to both ends of the bracket before the step, a and b0, and the point b
    inside.
    """

    def __init__(self):
        self.fits = 0  # Fits made. At the limit, they stop.
        self.p = self.q = 0.0  # The first step that looks steep. It is fitted only if the next one is.
        self.c = 0.0  # Its ratio of distances and then that of the last such step. 0 if there is none.
        self.h = 0.0  # The last exponent fitted, 0 if none was tried, or -1 if the fits failed

    def reset(self):
        self.c = self.h = 0.0

    def power(self, xa, ya, xb, yb, xb0, yb0, margin):
        """
        Called after an interpolation step that is slow, although the bracket does not lag behind.
        Returns the exponent 1/m > 1 that makes the function linear at the root, or 1 if it is not
        certain: the exponents of two such steps must agree within 5 % (less after each return to
        bisection).
        """
        if self.fits >= _MAX_FITS:
            return 1.0

        c = (xb0 - xa) / (xb - xa)
        if not (yb0 - ya) / (yb - ya) < 0.97 * c:  # f does not grow less than linearly from b to b0
            self.reset()
            return 1.0

        p = yb0 / yb
        q = -ya / yb
        power = 1.0
        if self.c != 0.0:  # Not the first such step. Fast and closing steps between them are skipped.
            self.fits += 1
            h = fit_steep_exponent(p, q, c)
            if not math.isnan(h):
                if self.h == 0.0:
                    self.h = fit_steep_exponent(self.p, self.q, self.c)
                error = abs(h - self.h)
                self.h = h
                if error <= 0.05 * margin * h:
                    power = snap_exponent(h, error / h, margin)
                    # An exponent that repeats within 0.1 % is not rounded by more than 0.2 %
                    if power == 0.0 or (error < 0.001 * h and abs(power - h) > 0.002 * h):
                        power = h
            elif self.h == 0.0:
                self.h = -1.0  # The next step has no exponent to agree with, so the first one is never fitted
        else:
            self.p, self.q = p, q
        self.c = c
        return power


def safe_log(x):
    """math.log raises at zero and below, where C# gives -infinity and NaN"""
    if x > 0.0:
        return math.log(x)
    return -_INF if x == 0.0 else _NAN


def fit_exponent(lnp, lnq):
    """
    Solves p^h - q^h = 2 for h = 1/m, which places the root of the power function in the bracket.
    It takes the logarithms of p and q.
    The product h*ln(p) depends only on r = ln(q)/ln(p), so a rational function of r replaces the
    iterations. Its error is below 0.12 % for r <= 0.98. For larger r, the root is within 3.5 % of
    the half width from the midpoint. The error grows there, but the result remains positive and
    finite.
    """
    if not lnq > -_INF or lnp == 0.0:  # A ratio has underflowed, or is 1
        return _NAN
    r = lnq / lnp
    t = 1.09811 + r * (-1.562382 + r * (0.553924 + r * (-0.09719 + r * 0.03509)))
    d = lnp * (1.0 + r * (-1.752531 + r * (0.849116 + r * (-0.141262 + r * 0.050565))))
    return t / d if d != 0.0 else math.copysign(_INF, t)


def refine_exponent(lnp, lnq, h):
    """
    Makes the exponent from fit_exponent more exact, with one step of Halley's method for
    ln(2 + q^h) - h*ln(p) = 0. The step is limited to 10 times that of Newton's method.
    """
    qh = safe_exp(lnq * h)
    t = 2.0 + qh
    g = math.log(t) - lnp * h
    d = lnp * t - lnq * qh  # The first derivative times -t
    d2 = d * d
    k = g * lnq * lnq * qh  # From the second derivative
    return h + g * t * d / (d2 - (k if k < 0.9 * d2 else 0.9 * d2))


class FlatRootDetector:
    """
    Checks if the root is flat, f(x) ~ c*(x - r)^m, by fitting this model to the bisection steps:
    to both ends of the bracket and its midpoint. This needs no other evaluations of f.
    It finds a steep root too, if the bisection steps get to it first.
    """

    def __init__(self):
        self.steps = 0  # Steps in a row that look flat
        self.unsettled = 0  # Steps with exponents that did not settle. At the limit, the fits stop.
        self.first = None  # The first step in the row: both ends and the midpoint
        self.h1 = self.h2 = 0.0  # Exponents fitted to the last two steps

    def power(self, ya, yb, yb0, y, margin):
        """
        Called for each step that looks flat, from the ends a and b to y. The end dropped by the
        previous step is b0. Returns the exponent 1/m that makes the function linear at the root,
        or 1 if it is not certain: the last three exponents must settle within 5 % (less after each
        return to bisection). Those of a function like x^3 - c, which looks flat only from far
        away, drift.
        """
        self.steps += 1
        if self.steps == 1:
            self.first = ya, yb, y
        if self.steps < 3 or self.unsettled >= 12:
            return 1.0

        p, q = self.ratios(ya, yb, y)
        if not (p > q and q > 0.0 and p > 1.0 and math.isfinite(p)):  # Out of range
            return 1.0

        if self.steps == 3:
            self.h1 = 0.0  # Fitted only if the next two agree
            self.h2 = fit_exponent(safe_log(yb0 / yb), safe_log(-ya / yb))
        lnp = math.log(p)
        lnq = math.log(q)
        h = fit_exponent(lnp, lnq)
        limit = 0.05 * margin * h
        d2 = abs(h - self.h2)
        if self.h1 == 0.0 and d2 <= limit:
            p1, q1 = self.ratios(*self.first)
            self.h1 = fit_exponent(safe_log(p1), safe_log(q1))
        d1 = abs(self.h2 - self.h1)
        self.h1, self.h2 = self.h2, h
        # For a pure power, both differences are just errors of the fit
        if not (d2 <= limit and d2 <= d1 + 3e-3 * h):  # Not settled. Also for NaN, if the ratios overflow.
            self.unsettled += 1
            return 1.0

        if not 0.0 < h <= _MAX_EXPONENT:
            return 1.0

        # After each return to bisection, m must be closer to an odd number. If it is neither odd,
        # nor a multiple of 1/2, as for x*|x|, it needs a more exact fit.
        is_steep = h > 1.0
        estimate = h if is_steep else 1.0 / h
        m = snap_exponent(estimate, d2 / h, margin)
        if m == 0.0:
            refined = refine_exponent(lnp, lnq, h)
            return refined if 0.0 < refined <= _MAX_EXPONENT else 1.0

        power = m if is_steep else 1.0 / m
        # Three exponents that agree within 0.3 % are not rounded by more than 1 %, as for
        # sign(x)*|x|^3.2. Closer ones may only be biased, as at a root with different constants
        # on its two sides.
        if (d1 if d1 > d2 else d2) < 0.003 * h and abs(m - estimate) > 0.01 * m:
            refined = refine_exponent(lnp, lnq, h)
            if 0.0 < refined <= _MAX_EXPONENT and abs(refined - power) > 0.01 * power:
                power = refined
        return power

    @staticmethod
    def ratios(ya, yb, y):
        """
        The ordinates at the ends of a bracket relative to that of its midpoint: p for the end on
        the same side of the root as the midpoint and q for the opposite one
        """
        if (ya < 0.0) != (y < 0.0):
            ya, yb = yb, ya
        return ya / y, -yb / y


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
    if u == 0.0 or v == 0.0 or (da < 0.0 and db < 0.0) or (da > 0.0 and db > 0.0):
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
        if 0.3 <= s <= 1.7:
            step *= s
        elif math.isfinite(s):
            step *= 0.3 if s < 0.3 else 1.7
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
    Returns NaN if there is no sign change, an end of the interval or y is not finite, f returns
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
    4. Flat (multiple) roots, f ~ c*(x - r)^m (FlatRootDetector). When the function looks like that,
       m is found from the bisection steps. Then the method interpolates sign(f)*|f|^(1/m), which has
       a simple root there. It returns to bisection as above, or if a step does not even halve it.
    5. Steep roots, the same with m < 1 (SteepRootDetector). There the interpolation steps are slow,
       but the bracket does not lag behind, so m is found from two such steps. If a step with the
       transformed function does not drop it 8 times, the interpolation goes on without it.

    Only the retained end carries an A&B weight, and it is kept apart from the residual. So,
    the true residuals are always available for the switching test and the fallback.
    """
    if not (math.isfinite(x1) and math.isfinite(x2) and math.isfinite(y)):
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
    power = 1.0  # Exponent 1/m of the ordinates. Less than 1 while solving for a flat root and more for a steep one.
    log_scale = 0.0  # Large exponents need scaling of the ordinates, against overflow
    flat_root = FlatRootDetector()  # Finds this exponent from the bisection steps in a row
    steep_root = SteepRootDetector()  # The same for m < 1, from the slow interpolation steps
    for _ in range(maxiter):
        if bisection:
            x = 0.5 * xa + 0.5 * xb  # The midpoint. The sum of the ends can overflow.
        else:
            x = rational_step(xa, ya, xb, yb, xa0, ya0, xb0, yb0, weight)
            if not (xa <= x <= xb or xb <= x <= xa):  # The step has overflowed or underflowed
                x = 0.5 * xa + 0.5 * xb

        ax = abs(x)
        eps = xtol * ax if ax > 1.0 else xtol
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

        switching = False
        if not bisection:
            if power != 1.0:
                y3 = signed_power(y3, power, log_scale)
                ay3 = abs(y3)
        elif is_near_linear(ya, yb, y3, margin):
            switching = True
        elif can_be_power(ya, yb, y3):
            power = flat_root.power(ya, yb, yb0, y3, margin)
            switching = power != 1.0
        else:
            flat_root.steps = 0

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
            flat_root.steps = 0
            threshold = min(width, _MAX_VALUE)
        elif not bisection:
            # The smaller residual of the bracket before this step. Its ends are now a and b0.
            y_min = min(abs(ya), abs(yb0))
            is_lagging = not abs(xb - xa) <= threshold
            # At a steep root, the steps are slow, but the bracket does not lag behind. A lagging step
            # is not checked: a switch there would renew the limits below and weaken the worst case.
            if power == 1.0 and 6.0 * ay3 > y_min and not closing and not is_lagging:
                power = steep_root.power(xa, ya, xb, yb, xb0, yb0, margin)
                switching = power > 1.0

            if switching:
                weight = 1.0
                slow_steps = fast_steps = 0
                threshold = 0.5 * abs(xb0 - xa)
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
                if not (is_lagging or is_wrong_power):
                    slow_steps = fast_steps = 0
                elif not (closing or is_wrong_power) and 42.0 * ay3 < y_min and fast_steps < 7:
                    fast_steps += 1
                elif not (closing or is_wrong_power) and 4.0 * ay3 < y_min and slow_steps < 3:
                    slow_steps += 1
                else:
                    bisection = not (power > 1.0 and is_wrong_power and not closing and not is_lagging)
                    weight = 1.0
                    margin *= 0.5
                    slow_steps = fast_steps = 0
                    steep_root.reset()
                    if power != 1.0:  # Restore the ordinates
                        m = 1.0 / power
                        ya, yb, ya0, yb0 = (inverse_power(t, m, log_scale) for t in (ya, yb, ya0, yb0))
                        power = 1.0
                threshold *= 0.5

        if switching and power != 1.0:  # Transform the ordinates
            log_scale = math.log(max(abs(ya), abs(yb))) if power > 1.0 else 0.0
            ya, yb, ya0, yb0 = (signed_power(t, power, log_scale) for t in (ya, yb, ya0, yb0))

    # Out of iterations, or of numbers inside the bracket. The tolerance is out of reach,
    # unless the end that is larger in size meets it.
    x = xa if abs(xa) > abs(xb) else xb
    return x if abs(xa - xb) <= xtol * max(abs(x), 1.0) else _NAN