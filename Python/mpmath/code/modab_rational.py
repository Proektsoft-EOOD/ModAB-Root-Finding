"""
Rational ModAB (RModAB) in arbitrary precision, on mpmath or gmpy2.

Usage:
    from modab_rational import find_root_mp
    find_root_mp(f, a, b, dps=50)

on gmpy2's MPFR numbers, without mpmath:
    find_root_mp(lambda x: gmpy2.cos(x) - x, 0, 1, dps=50, ctx=gmpy2)

or, through mpmath's findroot, with the same steps:
    from mpmath import findroot
    from modab_rational import ModAB
    findroot(f, (a, b), solver=ModAB)

It is a port of MPFR/src/modab_mpfr.c, and evaluates f at the same points. From
51 digits up, f is evaluated at a lower precision while the bracket is wide:
the precision of the context (mpmath.mp.prec, or that of the current gmpy2
context) is lowered before each call to f and restored after it. The arithmetic
of the solver itself stays at the working precision. The signs of f at both ends
of the last bracket are confirmed at the working precision; if one was wrong,
the search is repeated with all evaluations at the working precision.

pymodab has the same code in modab_mp.py.
"""
import functools
import math
import operator


class ModAB:
    """
    1d-solver generating pairs of approximative root and error.

    Uses the rational Modified Anderson-Björck method (RModAB) to find a root
    of f in [a, b]. It switches between Bisection and an Anderson-Björck phase,
    and falls back to Bisection when the Anderson-Björck phase stops shrinking
    the bracket.  In the Anderson-Björck phase the secant point is corrected
    for curvature by a rational model through the bracket and the endpoints
    last dropped on each side (4 points, or 3 while one side has none yet).
    At a multiple root, it finds the multiplicity m from the Bisection steps
    and solves for sign(f)*|f|^(1/m), which has a simple root.

    Pro:
    * Robust and guaranteed to converge (like Bisection)
    * Fast convergence on smooth functions (like Muller)

    Contra:
    * Needs an initial sign change bracket

    f is evaluated at a lower precision while the bracket is wide, if the
    precision is high. For all evaluations at the full precision, set
    vary_prec = False in a subclass, or pass it to the constructor.

    https://doi.org/10.3390/a19050332
    """
    maxsteps = 200
    vary_prec = True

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
        self.vary_prec = kwargs.get('vary_prec', self.vary_prec)
        # Bisection alone needs about prec + log2(b - a) steps.
        if self.b > self.a and ctx.isfinite(self.b - self.a):
            n = 2*ctx.prec + ctx.mag(self.b - self.a)
            self.maxsteps = max(self.maxsteps, n)

    def __iter__(self):
        num = _numbers(self.ctx, self.ctx.prec)
        for x, width in self.steps(num):
            yield num.wrap(x), num.wrap(width)

    def steps(self, num):
        """The iterations on the raw numbers"""
        convert = self.ctx.convert
        a, b, tol = (num.unwrap(+convert(x)) for x in (self.a, self.b, self.tol))
        return _iterate(num, self.f, a, b, tol, self.vary_prec)


# --------------------------------------------------------------------------
# The functions, as in pymodab

_evaluations = 0


def find_root_mp(f, x1, x2, tol=None, maxsteps=None, dps=None, ctx=None,
                 vary_prec=True):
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
    vary_prec : bool, optional
        Evaluate f at a lower precision while the bracket is wide, if the
        working precision is at least 192 bits (51 digits). The precision of
        the context is lowered before each call to f and restored after it.
        It is faster at high precision, and finds the root to the same
        tolerance. If f has a fixed precision of its own, or keeps values
        between the calls, use ``False``: all evaluations are then at the
        working precision. Default: ``True``.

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
        If f(x1) and f(x2) have the same sign, f returns NaN, or x1 or x2 is
        not finite.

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
    count = 0

    def g(x):
        nonlocal count
        count += 1
        return f(x)

    _evaluations = 0
    try:
        if getattr(ctx, '__name__', None) == 'gmpy2':
            return _find_root_gmpy2(ctx, g, x1, x2, tol, maxsteps, dps, vary_prec)
        if ctx is None:
            import mpmath
            ctx = mpmath.mp
        prec = ctx.prec
        try:
            if dps is not None:
                ctx.dps = dps
            root_prec = ctx.prec
            ctx.prec += 20
            kwargs = {} if tol is None else {'tol': ctx.convert(tol)}
            solver = ModAB(ctx, g, (ctx.convert(x1), ctx.convert(x2)),
                           vary_prec=vary_prec, **kwargs)
            num = _numbers(ctx, ctx.prec)
            x = _last(solver.steps(num), maxsteps or solver.maxsteps)
            ctx.prec = root_prec
            return +num.wrap(x)
        finally:
            ctx.prec = prec
    finally:
        _evaluations = count


def _last(steps, maxsteps):
    """The point of the last step, or of step maxsteps"""
    for k, (x, width) in enumerate(steps, 1):
        if k >= maxsteps:
            break
    return x


def _find_root_gmpy2(gmpy2, f, x1, x2, tol, maxsteps, dps, vary_prec):
    """
    find_root_mp on gmpy2 numbers (mpfr), with the same precision, tolerance
    and steps as with mpmath. f runs in a copy of the current gmpy2 context,
    with rounding to nearest and the widest exponent range; the current context
    is not changed.
    """
    mpfr = gmpy2.mpfr
    current = gmpy2.get_context()
    if dps is None:
        prec = current.precision
    else:  # as mpmath converts dps
        prec = max(2, round((int(dps) + 1) * 3.3219280948873626))
    wprec = prec + 20
    with gmpy2.context(current, precision=wprec, round=gmpy2.RoundToNearest,
                       subnormalize=False, emin=gmpy2.get_emin_min(),
                       emax=gmpy2.get_emax_max()):
        a, b = sorted((mpfr(x1), mpfr(x2)))
        tol = gmpy2.div_2exp(mpfr(1), wprec - 11) if tol is None else mpfr(tol)
        if maxsteps is None:
            maxsteps = 200
            if a < b and gmpy2.is_finite(b - a):
                maxsteps = max(maxsteps, 2*wprec + gmpy2.get_exp(b - a))
        x = _last(_iterate(_numbers(gmpy2, wprec), f, a, b, tol, vary_prec),
                  maxsteps)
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


# --------------------------------------------------------------------------
# The numbers. The solver is written once, over the operations below, so the
# same steps run on mpmath's raw values, on gmpy2's mpfr and on floats. All
# results are rounded to nearest at the working precision of the solver, which
# does not depend on the precision that is set for f. The divisor of div is
# never zero.

_CONSTANTS = 0.5, 42.0, 0.3, 1.7, 6.0  # half, c42, s_min, s_max, c6


class _Unbounded:
    """Numbers with a practically unlimited exponent range"""
    is_bounded = False
    scale = None  # see _CtxNumbers


def _ratio_power(pow_int, root):
    """x^(n/d) for x > 0, rounded to a number of bits"""
    def power(x, n, d, bits):
        if n > 1:
            x = pow_int(x, n, bits)
        return root(x, d, bits) if d > 1 else x
    return power


class _MpNumbers(_Unbounded):
    """
    The raw values (_mpf_ tuples) of an mpmath MPContext. They are 1.6-1.9
    times faster than mpf objects.
    """

    def __init__(self, ctx, prec):
        from mpmath.libmp import (mpf_add, mpf_sub, mpf_mul, mpf_div, mpf_abs,
                                  mpf_shift, mpf_sign, mpf_lt, mpf_le,
                                  mpf_pow, mpf_pow_int, to_float,
                                  from_float, fzero, fone, finf, fninf, fnan)
        from mpmath.libmp.libelefun import mpf_nthroot
        self.ctx, self.prec = ctx, prec
        self.zero, self.one, self.nan = fzero, fone, fnan
        (self.half, self.c42, self.s_min, self.s_max,
         self.c6) = map(from_float, _CONSTANTS)
        self.least = None  # A power of a regular number is never 0 here
        self.minus_inf, self.inf = fninf, finf
        self.add = lambda x, y: mpf_add(x, y, prec, 'n')
        self.sub = lambda x, y: mpf_sub(x, y, prec, 'n')
        self.mul = lambda x, y: mpf_mul(x, y, prec, 'n')
        self.div = lambda x, y: mpf_div(x, y, prec, 'n')
        self.round = lambda x, bits: mpf_add(x, fzero, bits, 'n')
        self.abs, self.ldexp, self.sign = mpf_abs, mpf_shift, mpf_sign
        self.lt, self.le = mpf_lt, mpf_le
        self.halve = lambda x: mpf_shift(x, -1)
        self.is_nan = lambda x: x == fnan
        self.is_finite = lambda x: bool(x[1]) or x == fzero
        self.is_regular = lambda x: bool(x[1])
        self.exponent = lambda x: x[2] + x[3]
        self.mpf, self.wrap = ctx.mpf, ctx.make_mpf
        self.from_float = from_float

        def rounded(op):
            # The last bits of these can be wrong, so they are taken with more bits
            return lambda x, y, bits: self.round(op(x, y, bits + 32), bits)

        self.pow, pow_int = rounded(mpf_pow), rounded(mpf_pow_int)
        self.pow_ratio = _ratio_power(pow_int, rounded(mpf_nthroot))
        self.mantissa = lambda x: to_float(mpf_shift(x, -x[2] - x[3]), rnd='n')

    @staticmethod
    def unwrap(x):
        return x._mpf_

    def set_prec(self, prec):
        self.ctx.prec = prec

    def call(self, f, x):
        y = f(self.wrap(x))
        if type(y) is not self.mpf:
            y = self.ctx.convert(y)
            if not hasattr(y, '_mpf_'):
                raise TypeError(f"f returned a non-real value {y!r}")
        return y._mpf_


class _Gmpy2Numbers(_Unbounded):
    """
    The mpfr numbers of gmpy2. The solver has its own context, so the traps
    in the context of the user affect only f.
    """

    def __init__(self, gmpy2, prec):
        self.mpfr = mpfr = gmpy2.mpfr
        self.prec = prec
        self.current = gmpy2.get_context()
        own = gmpy2.context(precision=prec, emin=gmpy2.get_emin_min(),
                            emax=gmpy2.get_emax_max())
        self.zero, self.one, self.nan = mpfr(0), mpfr(1), gmpy2.nan()
        self.half, self.c42, self.s_min, self.s_max, self.c6 = map(mpfr, _CONSTANTS)
        self.least = own.next_above(mpfr(0))  # the smallest positive number
        self.minus_inf, self.inf = gmpy2.inf(-1), gmpy2.inf()
        self.add, self.sub, self.mul, self.div = own.add, own.sub, own.mul, own.div
        self.round = mpfr
        self.abs, self.sign = own.abs, gmpy2.sign
        self.ldexp = lambda x, n: (own.mul_2exp(x, n) if n >= 0 else
                                   own.div_2exp(x, -n))
        self.lt, self.le = operator.lt, operator.le
        self.halve = functools.partial(self.mul, self.half)
        self.is_nan, self.is_finite = gmpy2.is_nan, gmpy2.is_finite
        self.is_regular = gmpy2.is_regular
        self.exponent = gmpy2.get_exp
        self.wrap = self.unwrap = lambda x: x
        self.from_float = mpfr

        def rounded(op):  # op(x, y) to a number of bits
            def call(x, y, bits):
                own.precision = bits
                try:
                    return op(x, y)
                finally:
                    own.precision = prec
            return call

        self.pow = rounded(own.pow)
        self.pow_ratio = _ratio_power(self.pow, rounded(own.rootn))
        self.mantissa = lambda x: float(self.ldexp(x, -gmpy2.get_exp(x)))

    def set_prec(self, prec):
        self.current.precision = prec

    def call(self, f, x):
        y = f(x)
        if type(y) is not self.mpfr:
            try:
                y = self.mpfr(y)
            except TypeError:
                raise TypeError(
                    f"f returned {type(y).__module__}.{type(y).__name__}, which "
                    "is not a real gmpy2 number: with ctx=gmpy2, use the "
                    "functions of gmpy2 in f (gmpy2.cos, ...)") from None
        return y


class _CtxNumbers:
    """
    The numbers of any other mpmath context, such as mpmath.fp (Python
    floats). They have a single precision.
    """

    # Floats have a limited range, so at a steep root the power of an ordinate can
    # overflow or underflow. There, the ordinates are divided by scale first.
    is_bounded = True
    scale = None

    def __init__(self, ctx, prec):
        self.convert, self.prec = ctx.convert, prec
        self.zero, self.one, self.nan = ctx.zero, ctx.one, ctx.nan
        (self.half, self.c42, self.s_min, self.s_max,
         self.c6) = map(ctx.convert, _CONSTANTS)
        self.least = ctx.convert(5e-324)  # the smallest positive float
        self.minus_inf, self.inf = ctx.ninf, ctx.inf
        self.add, self.sub = operator.add, operator.sub
        self.mul, self.div = operator.mul, operator.truediv
        self.round = lambda x, bits: x
        self.abs = abs
        self.ldexp = lambda x, n: x * 2.0**n  # math.ldexp raises on overflow
        self.lt, self.le = operator.lt, operator.le
        self.halve = lambda x: 0.5*x
        self.is_nan, self.is_finite = ctx.isnan, ctx.isfinite
        self.is_regular = lambda x: bool(x) and ctx.isfinite(x)
        self.sign = lambda x: (x > 0) - (x < 0)
        self.exponent = ctx.mag
        self.wrap = self.unwrap = lambda x: x
        self.from_float = ctx.convert
        self.pow = lambda x, y, bits: self._pow(x, y)
        self.pow_ratio = lambda x, n, d, bits: self._pow(x, n/d)
        self.mantissa = lambda x: math.ldexp(float(x), -int(ctx.mag(x)))

    def _pow(self, x, y):
        try:
            return x**y
        except OverflowError:
            return self.inf

    def set_prec(self, prec):
        pass

    def call(self, f, x):
        return self.convert(f(x))


def _numbers(ctx, prec):
    if getattr(ctx, '__name__', None) == 'gmpy2':
        return _Gmpy2Numbers(ctx, prec)
    from mpmath.ctx_mp import MPContext
    return (_MpNumbers if isinstance(ctx, MPContext) else _CtxNumbers)(ctx, prec)


# --------------------------------------------------------------------------
# The solver: a port of MPFR/src/modab_mpfr.c, with the same names, operations
# and roundings. A point is a tuple (x, y, prec, e), with y = f(x) evaluated at the
# precision prec. e is the exponent of f(x), also when y is a power of it, or None if it
# is not needed. In all functions, b is the point evaluated last, a is the opposite end
# of the bracket, and a0, b0 are the points dropped last beyond a and b. A side that
# has none yet takes it at infinity.

# The precision of f, in bits
_VARY_FROM = 192  # the least working precision for incremental precision
_MIN_PREC = 128
_AB_FACTOR = 6    # bits of f for each lost bit in the Anderson-Björck phase
_MARGIN = 96      # bits added to the estimate
_SURE_BITS = 32   # the least number of bits of a residual that can be trusted


def _is_inside(num, x, a, b):
    """Checks if x is within the bracket, ends included. False for NaN."""
    if num.le(a[0], b[0]):
        return num.le(a[0], x) and num.le(x, b[0])
    return num.le(b[0], x) and num.le(x, a[0])


def _next_inside(num, x, end):
    """The number next to x in the direction of end."""
    sign = num.sign(x)
    if not sign:  # There is no smallest number: bisect
        return num.ldexp(end, -1)
    up = num.lt(x, end)
    e = num.exponent(x)
    ulp = num.ldexp(num.one, e - num.prec)
    if up == (sign < 0) and num.abs(x) == num.ldexp(num.one, e - 1):
        ulp = num.ldexp(ulp, -1)  # Below a power of 2, numbers are twice as dense
    return num.add(x, ulp) if up else num.sub(x, ulp)


def _is_near_linear(num, y1, y2, y3, halvings):
    """
    Compares the midpoint value y3 with that of the chord. The more symmetric
    the bracket, the larger the allowed deviation. Infinite values fail the test,
    since they give NaN or compare infinity with itself.
    """
    add, sub, mul, fabs, ldexp = num.add, num.sub, num.mul, num.abs, num.ldexp
    ym = num.halve(add(y1, y2))
    r = sub(num.one, fabs(num.div(ym, sub(y2, y1))))
    s = mul(mul(r, r), add(fabs(ym), fabs(y3)))
    return num.lt(fabs(sub(ym, y3)), ldexp(s, -halvings))


def _can_be_power(num, y1, y2, y3):
    """
    Checks if c*(x - r)^m, with any m > 0, can pass through the ends of the bracket and
    its midpoint y3. Then, the end on the side of y3 exceeds both y3 and the opposite end.
    """
    if not (num.is_finite(y1) and num.is_finite(y2) and num.is_finite(y3)):
        return False
    sign = num.sign(y3)
    if num.sign(num.add(y1, y2))*sign <= 0:
        return False
    return num.lt(num.abs(y3), num.abs(y1 if num.sign(y1) == sign else y2))


# Exponents above this belong to jumps, or to functions like a logarithm
_MAX_EXPONENT = 12.0


# The next three take p and q as logarithms, lnp = ln(p) and lnq = ln(q).

def _fit_exponent(lnp, lnq):
    """
    Solves p^h - q^h = 2 for h = 1/m, which places the root of the power function in
    the bracket. The product h*ln(p) depends only on r = ln(q)/ln(p), so a rational
    function of r replaces the iterations. Its error is below 0.12 % for r <= 0.98.
    For larger r, the root is within 3.5 % of the half width from the midpoint. The
    error grows there, but the result remains positive and finite.
    """
    r = lnq/lnp
    return ((1.09811 + r*(-1.562382 + r*(0.553924 + r*(-0.09719 + r*0.03509)))) /
            (lnp*(1.0 + r*(-1.752531 + r*(0.849116 + r*(-0.141262 + r*0.050565))))))


def _refine_exponent(lnp, lnq, h):
    """
    Makes the exponent from _fit_exponent more exact, with one step of Halley's method
    for ln(2 + q^h) - h*ln(p) = 0. The step is limited to 10 times that of Newton's.
    """
    qh = math.exp(lnq*h)
    t = 2.0 + qh
    g = math.log(t) - lnp*h
    d = lnp*t - lnq*qh  # The first derivative times -t
    d2 = d*d
    k = g*lnq*lnq*qh    # From the second derivative
    return h + g*t*d/(d2 - min(k, 0.9*d2))


def _exact_exponent(lnp, lnq):
    """The exponent to nearly all digits of a float: each step triples the right ones"""
    try:
        h = _fit_exponent(lnp, lnq)
        for _ in range(2):
            h = _refine_exponent(lnp, lnq, h)
        return h
    except ArithmeticError:
        return math.nan


def _ordinate(num, y):
    """y as a pair (d, e) = d*2^e: the fits need only ratios, in floats"""
    if not num.is_regular(y):
        return float(num.wrap(y)), 0
    d, e = math.frexp(num.mantissa(y))
    return d, e + num.exponent(y)


def _log_ratio(a, b):
    """ln|a/b|, for a and b as pairs (d, e) = d*2^e, with b not 0"""
    r = abs(a[0]/b[0])
    return (math.log(r) if r else -math.inf) + 0.6931471805599453*(a[1] - b[1])


def _snap_exponent(h, error, failures):
    """
    Makes the exponent h = 1/m exact, if m (at a flat root) or 1/m (at a steep one) is close
    to a simple fraction. A smooth function that changes its sign has an odd m, and its
    inverse an odd 1/m. After each wrong exponent, it must be closer to an odd number. For
    any other, also try the multiples of 1, 1/2 and 1/3 that are within the error of the
    fit, since an error in m limits the digits won per step. Returns the power as
    (num, den, h) for m = num/den and h = 1/m, or (0, 0, h). None if the root is simple.
    """
    is_steep = h > 1.0
    k = h if is_steep else 1.0/h  # m or 1/m, the one above 1
    odd = 2*round(0.5*(k - 1.0)) + 1
    num = den = 0
    if abs(k - odd) <= math.ldexp(0.1, -failures)*odd + 1e-9:
        num, den = odd, 1
    else:
        for d in 3, 2, 1:
            n = round(k*d)
            if abs(k*d - n) <= (error + 1e-3)*n:
                num, den = n, d
    if not den:
        return 0, 0, h
    if num == den:
        return None
    return (den, num, num/den) if is_steep else (num, den, den/num)


class _FlatRootDetector:
    """
    Checks if the root is flat, f(x) ~ c*(x - r)^m, by fitting this model to the
    bisection steps: to both ends of the bracket and its midpoint. This needs no other
    evaluations of f. It finds a steep root too, if the bisection steps get to it first.
    """

    def __init__(self, num):
        self.num = num
        self.steps = 0           # steps in a row that look flat or steep
        self.first = None        # the first step in the row: both ends and the midpoint
        self.h1 = self.h2 = 0.0  # exponents fitted to the last two steps

    def fit(self, ya, yb, y):
        """The exponent for the ends ya, yb of a bracket and its midpoint y"""
        if (ya[0] < 0.0) != (y[0] < 0.0):
            ya, yb = yb, ya  # ya is on the same side as the midpoint
        return _exact_exponent(_log_ratio(ya, y), _log_ratio(yb, y))

    def add_step(self, ya, yb, yb0, y, halvings, failures):
        """
        Called for each step that looks flat or steep, from the ends a and b to y. The end
        dropped by the previous step is b0. Finds the power 1/m that makes the function
        linear at the root. None if it is not certain: the last three exponents must settle
        within 5 % (less after each return to bisection). Those of a function like x^3 - c,
        which looks flat only from far away, drift. failures is the number of exponents that
        turned out to be wrong.
        """
        num = self.num
        self.steps += 1
        if self.steps == 1:
            self.first = tuple(_ordinate(num, v) for v in (ya, yb, y))
        if self.steps < 3:
            return None

        ya, yb, y = (_ordinate(num, v) for v in (ya, yb, y))
        if self.steps == 3:
            self.h1 = 0.0  # Fitted only if the next two agree
            self.h2 = self.fit(_ordinate(num, yb0), ya, yb)
        h = self.fit(ya, yb, y)
        limit = math.ldexp(0.05, -halvings)*h
        d2 = abs(h - self.h2)
        if self.h1 == 0.0 and d2 <= limit:
            self.h1 = self.fit(*self.first)
        d1 = abs(self.h2 - self.h1)
        self.h1, self.h2 = self.h2, h
        # Not settled, also for NaN, or flatter or steeper than any power
        if not (d2 <= limit and d2 <= d1 + 3e-3*h) or h < 1e-6 or h > _MAX_EXPONENT:
            return None
        return _snap_exponent(h, d2/h, failures)


def _fit_steep_exponent(lnp, lnq, lnc):
    """
    The same for a steep root, from logarithms too: lnc = ln(c).
    Fits h = 1/m > 1 to (p^h + q^h)/(1 + q^h) = c: the power function then passes through
    both ends of the bracket and the point b between them. p and q are the ordinates at the
    ends on the side of b and on the opposite one, relative to that of b, and c is the width
    of the bracket relative to the distance from b to the opposite end. NaN if no such h up
    to _MAX_EXPONENT is found. If q > p, the left side has a maximum, so there are two such
    h or none. The lower one is found.
    """
    if not (lnp > 0.0 and lnc > 0.0 and math.isfinite(lnp) and math.isfinite(lnq)
            and math.isfinite(lnc)):
        return math.nan

    # Both powers are divided by the larger one, against overflow. It becomes 1, as p > 1.
    is_larger = lnp > lnq
    larger, smaller = (lnp, lnq) if is_larger else (lnq, lnp)
    h = 1.0
    exp = math.exp
    for _ in range(12):  # Newton's method
        u = larger*h
        r, e = exp(smaller*h - u), exp(-u)
        ph, qh = (1.0, r) if is_larger else (r, 1.0)
        s1, s2 = ph + qh, e + qh
        if s2 == 0.0:
            return math.nan
        d = (ph*lnp + qh*lnq)/s1 - qh*lnq/s2
        g = math.log(s1/s2) - lnc
        if d <= 0.0 or (h == 1.0 and g >= 0.0):  # m > 1
            return math.nan

        dh = g/d
        h = min(h - dh, 4.0*h)
        if not 1.0 <= h <= _MAX_EXPONENT:  # Also for NaN
            return math.nan

        if abs(dh) < 1e-12*h:
            return h
    return math.nan


class _SteepRootDetector:
    """
    Checks if the root is steep, f(x) ~ c*(x - r)^m with m < 1, by fitting this model to
    the interpolation steps: to both ends of the bracket before the step, a and b0, and the
    point b inside.
    """

    def __init__(self, num):
        self.num = num
        self.lnp = self.lnq = self.lnc = 0.0  # the last step that looks steep, if lnc is not 0
        # The last exponent fitted, or 0. It is of an earlier step, if the last fit failed.
        self.h = 0.0

    def reset(self):
        self.lnc = self.h = 0.0

    def add_step(self, a, b, b0, halvings, failures):
        """
        Called after an interpolation step that is slow, although the bracket does not lag
        behind. Finds the power 1/m > 1 that makes the function linear at the root, as in
        _snap_exponent. None if it is not certain: the exponents of two such steps must
        agree within 5 % (less after each return to bisection).
        """
        num = self.num
        sub = num.sub
        lnc = _log_ratio(_ordinate(num, sub(b0[0], a[0])), _ordinate(num, sub(b[0], a[0])))
        ratio = _log_ratio(_ordinate(num, sub(b0[1], a[1])), _ordinate(num, sub(b[1], a[1])))
        # f does not grow less than linearly from b to b0: the ratio is not below 0.97*c
        if not ratio < lnc - 0.030459207484708574:
            self.reset()
            return None
        yb = _ordinate(num, b[1])
        lnp, lnq = _log_ratio(_ordinate(num, b0[1]), yb), _log_ratio(_ordinate(num, a[1]), yb)
        power = None
        # Not the first such step. Fast and closing steps between them are skipped.
        if self.lnc != 0.0:
            h = _fit_steep_exponent(lnp, lnq, lnc)
            if not math.isnan(h):
                if self.h == 0.0:
                    self.h = _fit_steep_exponent(self.lnp, self.lnq, self.lnc)
                error = abs(h - self.h)
                self.h = h
                if error <= math.ldexp(0.05, -halvings)*h:
                    power = _snap_exponent(h, error/h, failures)
        self.lnp, self.lnq, self.lnc = lnp, lnq, lnc
        return power


def _signed_power(num, y, bits, power, inverse=False):
    """
    sign(y)*|y|^(1/m), or sign(y)*|y|^m if inverse, to the given bits. For a rational m,
    integer powers and roots are faster than a general power and use the exact m. The
    result is never 0, so it keeps its sign.
    """
    if not num.is_regular(y):
        return y
    z = num.abs(y)
    n, d, h = power
    scale = num.scale
    if scale is not None and not inverse:
        z = num.div(z, scale)
    if d:
        z = num.pow_ratio(z, n, d, bits) if inverse else num.pow_ratio(z, d, n, bits)
    else:
        h = num.from_float(h)
        z = num.pow(z, num.div(num.one, h) if inverse else h, bits)
    if z == num.zero:  # Underflow, far below any residual of a root finder
        z = num.least
    if scale is not None and inverse:
        z = num.mul(z, scale)
    return z if num.sign(y) > 0 else num.sub(num.zero, z)


def _overshoot(num, b, b0):
    """
    The point past the root at twice the step of the secant through b0 and b, the last two
    points on one side of it. With a power that is not exact, the points approach the root
    from one side and the other end of the bracket stays far away. This point brings it
    close, so the next exponent is fitted near the root and is much more exact.
    """
    d = num.sub(b0[1], b[1])
    if d == num.zero:
        return num.nan
    step = num.mul(num.div(b[1], d), num.sub(b[0], b0[0]))
    return num.add(b[0], num.ldexp(step, 1))


def _rational_step(num, a, b, a0, b0, weight):
    """
    Root of f(x) = (x - r)/(p*x^2 + q*x + s) through a, b (with the weight of a)
    and the dropped points a0, b0. A point at infinity turns it into the 3-point
    model with p = 0. Distances are relative to the bracket width and ordinates
    to fa - fb. The result is NaN if an ordinate of the bracket is infinite.
    """
    add, sub, mul, div, lt = num.add, num.sub, num.mul, num.div, num.lt
    zero, one = num.zero, num.one
    fa, fb = a[1], b[1]
    if weight is not None:
        fa = mul(fa, weight)
    if lt(num.abs(fa), num.abs(fb)):  # Measure from the end with the smaller ordinate
        a, b, a0, b0 = b, a, b0, a0
        fa, fb = fb, fa
    d = sub(fa, fb)
    if not num.is_finite(d):
        return num.nan
    k = div(one, d)
    yb = mul(fb, k)  # Within [-1/2, 0)
    w = sub(a[0], b[0])
    u = div(w, sub(b[0], b0[0]))
    v = div(w, sub(a0[0], a[0]))  # 0 for a point at infinity
    step = mul(w, yb)             # The secant step
    is_rational = u == zero or v == zero
    if not is_rational:
        # The curvature does not change sign: da - dy and dy - db have the same sign
        dy = sub(a[1], b[1])
        db = mul(sub(b[1], b0[1]), u)
        da = mul(sub(a0[1], a[1]), v)
        is_rational = lt(da, dy) and lt(dy, db) or lt(dy, da) and lt(db, dy)
    if is_rational:
        ya, ya0, yb0 = mul(fa, k), mul(a0[1], k), mul(b0[1], k)
        u1, v1 = add(u, one), add(v, one)
        A = mul(mul(ya0, u), v1)
        B = mul(mul(yb0, v), u1)
        dya = sub(ya, ya0)
        # s = -(B*dya*(1 + v) + A*(ya - yb0)) / (B*(yb*dya*v + ya0) + A*(ya*(yb0 - yb)*u + yb0))
        s = add(mul(mul(B, dya), v1), mul(A, sub(ya, yb0)))
        den = add(mul(B, add(mul(mul(yb, dya), v), ya0)),
                  mul(A, add(mul(mul(ya, sub(yb0, yb)), u), yb0)))
        # The step in units of the secant step is s, within 0.3 to 1.7
        s = sub(zero, div(s, den)) if den != zero else num.nan
        if num.is_finite(s):
            if lt(s, num.s_min):
                s = num.s_min
            elif lt(num.s_max, s):
                s = num.s_max
            step = mul(step, s)
    return sub(b[0], step)


def _closing_step(num, x, at_a, a, b, a0, eps, h, threshold):
    """
    Closing step: x falls within h = eps/2 of an end of the bracket. Step inside
    from that end, to get to the other side of the root. At b, the step is eps/2.
    Returns the new x and threshold. x is an end of the bracket if there are no
    numbers inside.
    """
    sub, lt, fabs = num.sub, num.lt, num.abs
    xa, xb = a[0], b[0]
    b_is_right = lt(xa, xb)
    if at_a:
        # At the retained end a, it is the step of the secant through a and the
        # point dropped beyond it, if that is longer and ends at least eps/2
        # before b. Otherwise only a step that falls on a itself is moved.
        is_longer = False
        d = sub(a0[1], a[1])
        if d != num.zero:
            u = num.mul(fabs(sub(xa, a0[0])), num.div(a[1], d))
            is_longer = lt(h, u) and lt(u, sub(fabs(sub(xa, xb)), h))
        if not is_longer:
            if x != xa:
                return x, threshold
            u = h
        x = num.add(xa, u) if b_is_right else sub(xa, u)
        if lt(eps, threshold):  # If a is just flat: bisect
            threshold = eps
    else:
        x = sub(xb, h) if b_is_right else num.add(xb, h)
    if x == xa:  # eps/2 is lost to rounding: take the next number inside
        x = _next_inside(num, x, xb)
    elif x == xb:
        x = _next_inside(num, x, xa)
    return x, threshold


def _round_prec(bits, wprec):
    """
    Rounds a precision up to whole words, or to wprec if it is close. The result is never
    above wprec.
    """
    if bits <= _MIN_PREC:
        return _MIN_PREC
    return wprec if bits > 0.85*wprec else min((int(bits) + 63)//64*64, wprec)


class _Function:
    """
    f, evaluated at a precision that follows the size of the residuals.

    While the bracket is wide, x and f(x) need only a part of the bits. A residual
    that is 2^-lost of the largest one has about prec - lost right bits. Bisection
    needs only its sign. In the Anderson-Björck phase, the right bits of the
    residual limit the next two steps. With factor*lost bits for f, the lost bits
    L grow as L[n+1] = L[n] - L[n-1] + factor*L[n-2], which has the order q,
    q^3 = q^2 - q + factor. That is 2 for the factor 6, above the order of the method,
    1.87. The factor 5 gives 1.87 here, but a little less in the tests, 1.81.
    At a flat root, the lost bits are those of f, not of its power, so the bits are more
    than enough. At a steep root, they would be too few, so they are those of the power.

    The estimate can be wrong, for example if f hides a cancellation, so a residual
    that is too small for its precision is evaluated again, and at the end the
    signs at both ends of the bracket are confirmed at the working precision.
    """

    def __init__(self, num, f, is_full):
        self.num, self.f = num, f
        self.is_full = is_full  # evaluate at the working precision only
        self.scale = None       # exponent of the largest residual so far
        # 1/m of the ordinates, only while solving for a flat or a steep root
        self.power = None

    def eval(self, x, prec):
        """The point (x, f(x), prec, e), with the power of f(x) at a flat or a steep root"""
        num = self.num
        if prec == num.prec:
            y = num.call(self.f, x)
        else:
            num.set_prec(prec)
            try:
                y = num.call(self.f, x)
            except Exception:
                # It may be only from the lower precision, such as 1/(cos(x) - 1).
                # If not, the working precision raises it again.
                y = num.nan
            finally:
                num.set_prec(num.prec)
        e = None
        if not self.is_full and num.is_regular(y):
            e = num.exponent(y)
            if self.scale is None or e > self.scale:
                self.scale = e
        if self.power:
            y = _signed_power(num, y, prec, self.power)
        return x, y, prec, e

    def lost_bits(self, c):
        """
        The number of bits by which f(x) at c is smaller than the largest residual. While
        solving for a steep root, they are those of the power of f, which is the one that
        is linear in x.
        """
        if c[3] is None:
            return 0
        lost = self.scale - c[3]
        power = self.power
        return power[2]*lost if power and power[2] > 1.0 else lost

    def eval_new(self, x, a, b, is_ab):
        """Evaluates f at x inside the bracket, rounded to the precision of f."""
        num = self.num
        wprec = num.prec
        lost = max(self.lost_bits(a), self.lost_bits(b))
        bits = (_AB_FACTOR*lost if is_ab else lost) + _MARGIN
        prec = _round_prec(bits, wprec)
        if prec < wprec and num.is_regular(x):
            # The rounding must be small compared to the distance of x from the ends
            exponent = num.exponent
            d = min(exponent(num.sub(x, a[0])), exponent(num.sub(x, b[0])))
            x_bits = exponent(x) - d + (_MARGIN if is_ab else _SURE_BITS)
            if x_bits > bits:
                prec = _round_prec(x_bits, wprec)
            if prec < wprec:
                x = num.round(x, prec)
        c = self.eval(x, prec)
        while c[2] < wprec:
            is_regular = num.is_regular(c[1])
            lost = self.lost_bits(c)
            if is_regular and c[2] >= lost + _SURE_BITS:
                break
            # Too few bits are right. Zero, infinity and NaN are also not to be
            # trusted. In the Anderson-Björck phase, the method converges faster
            # than expected, or the root moves with the precision: no incremental
            # precision any more.
            if is_ab or not is_regular:
                self.is_full = True
            c = self.eval(x, wprec if self.is_full else
                          _round_prec(lost + _MARGIN, wprec))
        return c

    def confirm(self, a, b):
        """
        Evaluates f at the ends of the bracket again, if it was not at the working
        precision. Returns the new a and b, whether their signs are the same as
        before, and the end where f is zero, if any.
        """
        num = self.num
        ends = [b, a]
        for i, (x, y, prec, _) in enumerate(ends):
            if prec < num.prec:
                ends[i] = self.eval(x, num.prec)
                z = ends[i][1]
                if z == num.zero:
                    return ends[1], ends[0], True, x
                if num.is_nan(z) or num.sign(z) != num.sign(y):
                    return ends[1], ends[0], False, None
        return ends[1], ends[0], True, None


def _transform(num, points, power, inverse=False):
    """
    The points a, b, a0, b0 with the powers 1/m of their ordinates, or m if inverse. For
    floats at a steep root, the ordinates are relative to the larger one of the bracket.
    """
    if num.is_bounded and not inverse and power[2] > 1.0:
        ya, yb = num.abs(points[0][1]), num.abs(points[1][1])
        scale = yb if num.lt(ya, yb) else ya
        if num.is_regular(scale):
            num.scale = scale
    points = tuple((x, _signed_power(num, y, prec, power, inverse), prec, e)
                   for x, y, prec, e in points)
    if inverse:
        num.scale = None
    return points


def _search(num, f, xa, xb, tol, vary):
    """
    The iterations. Yields the new point x and the width of the bracket, before f
    is evaluated at x. Ends when the width is at most tol*max(1, |x|), or with a
    zero width when f(x) = 0. Returns True to repeat the search with vary = False,
    if a sign of f was wrong at the lower precision.
    """
    add, sub, mul, lt, le = num.add, num.sub, num.mul, num.lt, num.le
    fabs, ldexp, halve, sign = num.abs, num.ldexp, num.halve, num.sign
    zero, one = num.zero, num.one
    wprec = num.prec
    # Above the rounding errors, a bisection step cannot be a closing one, unless
    # the width is less than 2*eps
    is_coarse = le(ldexp(one, 3 - wprec), tol)
    if not (num.is_finite(xa) and num.is_finite(xb)):
        raise ValueError("The interval boundaries must be finite.")

    func, call = f, num.call
    f = _Function(num, f, not vary)
    a, b = (f.eval(x, _MIN_PREC if vary else wprec) for x in (xa, xb))
    if vary and (num.is_nan(a[1]) or num.is_nan(b[1]) or
                 sign(a[1])*sign(b[1]) >= 0):
        # No sign change, zero or NaN: this must be certain
        f.is_full = True
        a, b = f.eval(xa, wprec), f.eval(xb, wprec)
    if num.is_nan(a[1]) or num.is_nan(b[1]):
        raise ValueError("Function returned NaN at interval boundaries.")
    for x, y, *_ in (a, b):
        if y == zero:
            yield x, zero
            return
    if sign(a[1]) == sign(b[1]):
        raise ValueError("Function must have opposite signs at interval boundaries.")

    a0, b0 = (num.minus_inf, a[1], wprec, None), (num.inf, b[1], wprec, None)
    is_ab = False
    threshold = zero
    weight = None   # Anderson-Björck weight of a. The latest point b is never scaled.
    halvings = 0    # margin of the switching test = 2^-halvings
    slow_steps = 0  # steps in a row that lag behind, with the residual dropping 4 times
    fast_steps = 0  # the same, dropping 42 times
    # The most fast steps: 7 for doubles. A higher precision takes more steps, since the
    # right digits grow at least 1.618 times per step, even when all points are on one side.
    max_fast_steps = 7
    if wprec > 53:
        max_fast_steps += math.ceil(math.log(wprec/53)/math.log(1.618))
    shot = None     # a point to evaluate next, after a wrong power
    flat_root = _FlatRootDetector(num)  # finds the power from the bisection steps in a row
    # The same for m < 1, from the slow interpolation steps
    steep_root = _SteepRootDetector(num)
    failures = 0     # powers that turned out to be wrong
    power_steps = 0  # steps with the last power
    width = fabs(sub(a[0], b[0]))
    while True:
        if is_ab:
            x = _rational_step(num, a, b, a0, b0, weight)
        is_shot = shot is not None and _is_inside(num, shot, a, b)
        if is_shot:
            x = shot
        elif not is_ab or not _is_inside(num, x, a, b):
            x = halve(add(a[0], b[0]))
            if not num.is_finite(x):  # The sum has overflowed
                x = add(halve(b[0]), halve(a[0]))
        shot = None
        eps = tol
        ax = fabs(x)
        if lt(one, ax):
            eps = mul(tol, ax)
        if le(width, eps):
            a, b, same_signs, x0 = f.confirm(a, b)
            if not same_signs:
                return True
            yield (x, width) if x0 is None else (x0, zero)
            return

        closing = False
        if is_ab or is_shot or not is_coarse or le(width, ldexp(eps, 1)):
            h = halve(eps)
            at_a = le(fabs(sub(x, a[0])), h)
            closing = at_a or le(fabs(sub(x, b[0])), h)
        if closing:
            x, threshold = _closing_step(num, x, at_a, a, b, a0, eps, h, threshold)
            if x == a[0] or x == b[0]:
                # There are no numbers left inside the bracket: the tolerance is
                # out of reach, unless the end that is larger in size meets it.
                x = b[0] if lt(fabs(a[0]), fabs(b[0])) else a[0]
                a, b, same_signs, x0 = f.confirm(a, b)
                if not same_signs:
                    return True
                yield (x, width) if x0 is None else (x0, zero)
                return
        yield x, width

        if f.is_full:
            y = call(func, x)
            if f.power:
                y = _signed_power(num, y, wprec, f.power)
            c = x, y, wprec, None
        else:
            c = f.eval_new(x, a, b, is_ab)
            x, y, *_ = c
            if f.is_full:
                # The residuals so far may be wrong: confirm the bracket at once
                a, b, same_signs, x0 = f.confirm(a, b)
                if not same_signs:
                    return True
                if x0 is not None:
                    yield x0, zero
                    return
        if y == zero:
            yield x, zero
            return
        if num.is_nan(y):
            raise ValueError(f"Function returned NaN at {num.wrap(x)}.")

        switching = False
        power = None
        if is_ab:
            pass  # y already has the power of a flat or a steep root
        elif is_shot:
            flat_root.steps = 0  # Not a midpoint
        elif _is_near_linear(num, a[1], b[1], y, halvings):
            switching = True
        elif _can_be_power(num, a[1], b[1], y):
            power = flat_root.add_step(a[1], b[1], b0[1], y, halvings, failures)
            switching = power is not None
        else:
            flat_root.steps = 0
        if sign(y) == sign(b[1]):
            if is_ab:  # a is retained once more: Anderson-Björck, m = 1 - y/b.y
                m = sub(one, num.div(y, b[1]))
                if not lt(zero, m):
                    m = num.half
                weight = m if weight is None else mul(weight, m)
            b0 = b
        else:
            a0, b0, a, weight = b0, a, b, None
        b = c
        old_width = width
        width = fabs(sub(b[0], a[0]))
        if switching:
            is_ab = True
            flat_root.steps = power_steps = 0
            threshold = old_width  # What bisection would have reached, times 4
            f.power = power
            if power:
                a, b, a0, b0 = _transform(num, (a, b, a0, b0), power)
        elif is_ab:
            # The smaller residual of the bracket before this step, now a and b0
            y_min, y_b0, ay = fabs(a[1]), fabs(b0[1]), fabs(y)
            if lt(y_b0, y_min):
                y_min = y_b0
            is_lagging = not le(width, threshold)
            # At a steep root, the steps are slow, but the bracket does not lag behind. A
            # lagging step is not checked: a switch there would renew the limits below and
            # weaken the worst case.
            if (f.power is None and not closing and not is_lagging
                    and lt(y_min, mul(ay, num.c6))):
                power = steep_root.add_step(a, b, b0, halvings, failures)
            if power:
                weight = None
                slow_steps = fast_steps = power_steps = 0
                threshold = halve(fabs(sub(b0[0], a[0])))
                f.power = power
                a, b, a0, b0 = _transform(num, (a, b, a0, b0), power)
                continue
            # Return to bisection if the bracket lags behind, unless the residual
            # drops 42 times for up to max_fast_steps, or 4 times for up to 3 steps.
            # A closing step that lags behind always returns. Each return makes the
            # next switch stricter.
            # The limits apply to the transformed residuals at a flat or a steep root.
            # There, the power is wrong if the residual does not even halve at a flat root,
            # or drop 8 times at a steep one, and it is not exact if it takes too many
            # steps. A wrong power of a steep root is only dropped: the interpolation goes
            # on without it, unless the bracket lags behind.
            is_steep = is_wrong_power = False
            if f.power:
                is_steep = f.power[2] > 1.0
                power_steps += 1
                is_wrong_power = (power_steps > max_fast_steps
                                  or lt(y_min, ldexp(ay, 3 if is_steep else 1)))
            can_go_on = not (closing or is_wrong_power)
            if not (is_lagging or is_wrong_power):
                slow_steps = fast_steps = 0
            elif can_go_on and lt(mul(ay, num.c42), y_min) and fast_steps < max_fast_steps:
                fast_steps += 1
            elif can_go_on and lt(ldexp(ay, 2), y_min) and slow_steps < 3:
                slow_steps += 1
            else:
                is_ab = is_steep and is_wrong_power and not (closing or is_lagging)
                weight = None
                halvings += 1
                slow_steps = fast_steps = 0
                steep_root.reset()
                if f.power:
                    if sign(b[1]) == sign(b0[1]):
                        shot = _overshoot(num, b, b0)
                    failures += 1
                    # Restore the ordinates
                    a, b, a0, b0 = _transform(num, (a, b, a0, b0), f.power, True)
                    f.power = None
            threshold = halve(threshold)


def _iterate(num, f, a, b, tol, vary):
    """All steps of the solver, with the second search if it is needed."""
    if vary and num.prec >= _VARY_FROM:
        if not (yield from _search(num, f, a, b, tol, True)):
            return
    yield from _search(num, f, a, b, tol, False)
