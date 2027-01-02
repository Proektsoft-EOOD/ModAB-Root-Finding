# (xb, yb) is the point evaluated last, (xa, ya) is the opposite end of the bracket, and (xa0, ya0),
# (xb0, yb0) are the points dropped last beyond a and b. They exist once has_a0 and has_b0 are set.
# The flags stand for a point at infinity, which some types of x do not have.

# Checks if x is within the bracket, ends included. False for NaN.
@inline is_inside(x, xa, xb) = xa < xb ? xa <= x <= xb : xb <= x <= xa

# Compares the midpoint value y3 with that of the chord. The more symmetric the bracket, the
# larger the allowed deviation. Infinite values fail the test.
@inline function is_near_linear(y1, y2, y3, margin)
    dy = y2 - y1
    ym = (y1 + y2) / 2
    r = 1 - abs(ym / dy)
    k = margin * r * r
    return isfinite(dy) && abs(ym - y3) < k * abs(ym) + k * abs(y3)
end

# Checks if c*(x - r)^m, with any m > 0, can pass through the ends of the bracket and its midpoint y3.
# Then, the end on the side of y3 exceeds both y3 and the opposite end.
@inline function can_be_power(y1, y2, y3)
    z = zero(y3)
    return y3 > z ? y1 + y2 > z && (y1 > y3 || y2 > y3) : y1 + y2 < z && (y1 < y3 || y2 < y3)
end

# sign(y)*|y/scale|^p for y != 0, in the units of y. The result is never 0, so it keeps its sign: an
# underflow gives the smallest positive number, without a branch.
@inline function signed_power(y, p, log_scale)
    u = oneunit(y)
    t = exp(p * (log(abs(y) / u) - log_scale))
    t = oftype(y, ifelse(iszero(t), nextfloat(zero(t)), t) * u)
    return y < zero(y) ? -t : t
end

# The opposite of signed_power, with p = 1/power
@inline function inverse_power(y, p, log_scale)
    u = oneunit(y)
    t = exp(p * log(abs(y) / u) + log_scale)
    t = oftype(y, ifelse(iszero(t), nextfloat(zero(t)), t) * u)
    return y < zero(y) ? -t : t
end

# The ordinates of all points, raised to the power p
@inline function scale_ordinates(s, p, log_scale)
    return (;
        s..., ya = signed_power(s.ya, p, log_scale), yb = signed_power(s.yb, p, log_scale),
        ya0 = signed_power(s.ya0, p, log_scale), yb0 = signed_power(s.yb0, p, log_scale),
    )
end

# The true ordinates of all points, from those raised to the power 1/p
@inline function restore_ordinates(s, p, log_scale)
    return (;
        s..., ya = inverse_power(s.ya, p, log_scale), yb = inverse_power(s.yb, p, log_scale),
        ya0 = inverse_power(s.ya0, p, log_scale), yb0 = inverse_power(s.yb0, p, log_scale),
    )
end

# An odd exponent within 10 % of m, or a multiple of 1/2, if m is that close to it. Otherwise 0.
# A smooth function that changes its sign has an odd m, and its inverse an odd 1/m.
@inline function snap_exponent(m, error, margin)
    odd = 2round((m - 1) / 2) + 1
    abs(m - odd) <= 0.1margin * odd && return odd
    halves = round(2m)
    return abs(2m - halves) <= (error + 0.002) * halves ? halves / 2 : zero(m)
end

# Exponents above this belong to jumps, or to functions like a logarithm
const MODAB_MAX_EXPONENT = 12

# Fits h = 1/m > 1 to (p^h + q^h)/(1 + q^h) = c: the power function then passes through both ends of
# the bracket and the point b between them. p and q are the ordinates at the ends on the side of b and
# on the opposite one, relative to that of b, and c is the width of the bracket relative to the
# distance from b to the opposite end. Returns 0 if no such h up to the limit is found.
# The equation is solved as p^h = c + (c - 1)*q^h, divided by q^h if q > 1. Its residual
# F(h) = a*h - ln(s + v*exp(-b*h)) is concave, and the exponential is at most 1 and known at h = 1.
# The first crossing, on the rising branch, is found by Halley's method.
# The result is an estimate, and the detector uses it only if two steps agree. If q > p, there are
# two such h or none. A near miss at the maximum of F may also give a result.
function fit_steep_exponent(p, q, c)
    failed = zero(p)
    (p > 1 && q > 0 && c > 1 && isfinite(p) && isfinite(q) && isfinite(c)) || return failed
    # The left side L(h) cannot reach c. These bounds need no logarithms and reject most steps
    # at kinks and jumps.
    if q >= p
        c >= 1 + p / q && return failed # L(h) < 1 + (p/q)^h <= 1 + p/q
    elseif p < 2
        p2 = p * p
        p4 = p2 * p2
        p4 * p4 * p4 < c && return failed # L(h) <= p^h <= p^12, the limit
    end
    if q > 1
        a, b, s, v, t = log(p / q), log(q), c - 1, c, inv(q) # t = exp(-b*h)
    else
        a, b, s, v, t = log(p), -log(q), c, c - 1, q
    end
    h = one(p)
    for i in 1:8
        u = v * t
        w = s + u
        isfinite(w) || return failed
        d = a + b * (u / w) # F'
        d <= 0 && return failed # Beyond the maximum
        g = log(w) - a * h # -F
        i == 1 && g <= 0 && return failed # m > 1
        k = b * b * (u / w) * (s / w) # -F''
        d2 = d * d
        iszero(d2) && return failed
        # The step of Halley's method, at most twice that of Newton's. The next h is at most 4*h.
        n, n_min = d2 - g / 2 * k, d2 / 2
        dh = g * d / (n > n_min ? n : n_min)
        h4 = 4h
        h += dh
        h4 < h && (h = h4)
        (h >= 1 && h <= MODAB_MAX_EXPONENT) || return failed # Also for NaN
        abs(dh) < 0.02h && return h # The stop is heuristic
        t = exp(-b * h)
    end
    return failed
end

# Checks if the root is steep, f(x) ~ c*(x - r)^m with m < 1, by fitting this model to the
# interpolation steps: to both ends of the bracket before the step, a and b0, and the point b inside.
# It is called after an interpolation step that is slow, although the bracket does not lag behind.
# Returns the exponent 1/m > 1 that makes the function linear at the root, or 1 if it is not certain:
# the exponents of two such steps must agree within 5 % (less after each return to bisection).
# The detector holds the fits made (after 12, the solver stops calling it), the ratios p and q of the
# first step that looks steep (it is fitted only if the next one is), its ratio of distances c and
# then that of the last such step (0 if there is none), and the last exponent fitted h (0 if none was
# tried, or -1 if the fits failed). Its fields are passed one by one: a part of the state passed as a
# tuple to a function that is not inlined would keep the whole state in memory.
@noinline function steep_root_power(fits, p1, q1, c1, h1, xa, ya, xb, yb, xb0, yb0, margin)
    not_steep = one(margin)
    T = typeof(margin)
    c = convert(T, (xb0 - xa) / (xb - xa)) # In the type of the ratios of residuals
    if !((yb0 - ya) / (yb - ya) < 0.97c) # f does not grow less than linearly from b to b0
        return not_steep, (; fits, p = p1, q = q1, c = zero(c), h = zero(c))
    end
    p, q = convert(T, yb0 / yb), convert(T, -ya / yb)
    # The first such step. Fast and closing steps between them are skipped.
    iszero(c1) && return not_steep, (; fits, p, q, c, h = h1)
    power = not_steep
    h = convert(T, fit_steep_exponent(p, q, c))
    if !iszero(h)
        iszero(h1) && (h1 = convert(T, fit_steep_exponent(p1, q1, c1)))
        error = abs(h - h1)
        h1 = h
        if error <= 0.05margin * h
            power = snap_exponent(h, error / h, margin)
            # An exponent that repeats within 0.1 % is not rounded by more than 0.2 %
            if iszero(power) || (error < 0.001h && abs(power - h) > 0.002h)
                power = h
            end
        end
    elseif iszero(h1)
        h1 = -one(h) # The next step has no exponent to agree with, so the first one is never fitted
    end
    return power, (; fits = fits + 1, p = p1, q = q1, c, h = h1)
end

# Solves p^h - q^h = 2 for h = 1/m, which places the root of the power function in the bracket. It
# takes the logarithms of p and q.
# The product h*ln(p) depends only on r = ln(q)/ln(p), so a rational function of r replaces the
# iterations. Its error is below 0.12 % for r <= 0.98. For larger r, the root is within 3.5 % of the
# half width from the midpoint. The error grows there, but the result remains positive and finite.
@inline function fit_exponent(lnp, lnq)
    r = lnq / lnp
    return (1.09811 + r * (-1.562382 + r * (0.553924 + r * (-0.09719 + r * 0.03509)))) /
        (lnp * (1 + r * (-1.752531 + r * (0.849116 + r * (-0.141262 + r * 0.050565)))))
end

# Makes the exponent from fit_exponent more exact, with one step of Halley's method for
# ln(2 + q^h) - h*ln(p) = 0. The step is limited to 10 times that of Newton's method.
@inline function refine_exponent(lnp, lnq, h)
    qh = exp(lnq * h)
    t = 2 + qh
    g = log(t) - lnp * h
    d = lnp * t - lnq * qh # The first derivative times -t
    d2 = d * d
    k = g * lnq * lnq * qh # From the second derivative
    return h + g * t * d / (d2 - min(k, 0.9d2))
end

# The midpoint residual y divides the ends of the bracket: p is for the end on its side and q for the
# opposite one. These ratios have no units.
@inline function residual_ratios(ya, yb, y)
    pa, pb = ya / y, yb / y
    return pa > 0 ? (pa, -pb) : (pb, -pa)
end

# Checks if the root is flat, f(x) ~ c*(x - r)^m, by fitting this model to the bisection steps: to both
# ends of the bracket and its midpoint. This needs no other evaluations of f. It finds a steep root
# too, if the bisection steps get to it first. It is called for each step that can be a power, from
# the ends a and b to y. The end dropped by the previous step is b0.
# Returns the exponent 1/m that makes the function linear at the root, or 1 if it is not certain: the
# last three exponents must settle within 5 % (less after each return to bisection). Those of a
# function like x^3 - c, which looks flat only from far away, drift. Only the steps are counted inline.
@inline function flat_root_power(flat, ya, yb, yb0, y, margin)
    steps = flat.steps + 1
    if steps == 1
        flat = (; flat..., steps, y1 = ya, y2 = yb, y3 = y)
    else
        flat = (; flat..., steps)
    end
    (steps < 3 || flat.unsettled >= 12) && return one(margin), flat
    return settled_power(flat..., ya, yb, yb0, y, margin)
end

# The same from the third step on: fits the exponents and checks if they have settled. It takes the
# fields of the detector one by one, as steep_root_power does.
@noinline function settled_power(steps, unsettled, y1, y2, y3, h1, h2, ya, yb, yb0, y, margin)
    flat = (; steps, unsettled, y1, y2, y3, h1, h2)
    not_flat = one(margin)
    T = typeof(margin)
    p, q = residual_ratios(ya, yb, y)
    (p > q && q > 0 && p > 1 && isfinite(p)) || return not_flat, flat # Out of range
    if steps == 3
        h1 = zero(h1) # Fitted only if the next two agree
        h2 = convert(T, fit_exponent(log(yb0 / yb), log(-ya / yb)))
    end
    lnp, lnq = log(p), log(q)
    h = convert(T, fit_exponent(lnp, lnq))
    limit = 0.05margin * h
    d2 = abs(h - h2)
    if iszero(h1) && d2 <= limit
        p1, q1 = residual_ratios(y1, y2, y3)
        h1 = convert(T, fit_exponent(log(p1), log(q1)))
    end
    d1 = abs(h2 - h1)
    h1, h2 = h2, h
    # For a pure power, both differences are just errors of the fit
    is_settled = d2 <= limit && d2 <= d1 + 0.003h # False for NaN, if the ratios overflow
    flat = (; steps, unsettled = unsettled + !is_settled, y1, y2, y3, h1, h2)
    (is_settled && h > 0 && h <= MODAB_MAX_EXPONENT) || return not_flat, flat
    # After each return to bisection, m must be closer to an odd number. If it is neither odd, nor a
    # multiple of 1/2, as for x*|x|, it needs a more exact fit.
    is_steep = h > 1
    estimate = is_steep ? h : inv(h)
    m = snap_exponent(estimate, d2 / h, margin)
    is_rounded = !iszero(m)
    power = is_rounded ? (is_steep ? m : inv(m)) : not_flat
    # Three exponents that agree within 0.3 % are not rounded by more than 1 %, as for
    # sign(x)*|x|^3.2. Closer ones may only be biased, as at a root with different constants on its
    # two sides.
    if !is_rounded || ((d1 > d2 ? d1 : d2) < 0.003h && abs(m - estimate) > 0.01m)
        refined = convert(T, refine_exponent(lnp, lnq, h))
        if refined > 0 && refined <= MODAB_MAX_EXPONENT && !(is_rounded && abs(refined - power) <= 0.01power)
            power = refined
        end
    end
    return power, flat
end

@inline function get_ab_factor(y3, y)
    m = 1 - y3 / y
    return m > 0 ? m : inv(2one(m))
end

# The secant step w*fb/(fa - fb), when k = 1/(fa - fb) or fb*k is out of range. If k is 0 or
# infinite, the ratio in rational_step is NaN, so the plain secant is used.
@noinline function scaled_secant_step(w, fa, fb, k)
    if iszero(k) # fa - fb is infinite: halve the ordinates. An infinite one gives bisection.
        isinf(fa) && return w * (fa / fa) # NaN
        return w * ((fb / 2) / (fa / 2 - fb / 2))
    elseif !isfinite(k) # fa - fb is subnormal
        return w * (fb / (fa - fb))
    end
    t = w * k # fb * k has underflowed: multiply by the width first
    return isfinite(t) ? t * fb : w * (fb * k)
end

# Root of f(x) = (x - r)/(p*x^2 + q*x + s) through a, b (with the weight of a) and the dropped
# points a0, b0. A missing one turns it into the 3-point model with p = 0. Distances are relative
# to the bracket width and ordinates to fa - fb, so neither the scale nor the units matter.
# The result can be NaN, or outside the bracket.
@inline function rational_step(xa, ya, xb, yb, has_a0, xa0, ya0, has_b0, xb0, yb0, weight)
    fa, fb = ya * weight, yb * one(weight)
    w = xa - xb
    # Not computed for a missing point: 1/0 gives NaN in reverse-mode differentiation
    u = has_b0 ? w / (xb - xb0) : zero(w / w)
    v = has_a0 ? w / (xa0 - xa) : zero(w / w)
    if abs(fa) < abs(fb) # Measure from the end with the smaller ordinate
        xa, ya, xb, yb, ya0, yb0 = xb, yb, xa, ya, yb0, ya0
        fa, fb, u, v, w = fb, fa, v, u, -w
    end
    k = inv(fa - fb)
    gb = fb * k # Within [-1/2, 0)
    step = w * gb # The secant step. It cannot overflow.
    if !(-1 < gb < -floatmin(Float64)) # fa - fb or fb * k is out of range
        step = scaled_secant_step(w, fa, fb, k)
    end
    # Without the units of y, since those of Unitful cannot multiply a ratio from DynamicQuantities
    unit = oneunit(ya)
    dy = (ya - yb) / unit
    db = dy - (yb - yb0) / unit * u
    da = (ya0 - ya) / unit * v - dy
    # The curvature does not change sign: da and db have the same sign
    if iszero(u) || iszero(v) || same_signs(da, db)
        ga, ga0, gb0 = fa * k, ya0 * k, yb0 * k
        ca = ga0 * u * (1 + v)
        cb = gb0 * v * (1 + u)
        dga = ga - ga0
        # The step in units of the secant step
        s = -(cb * dga * (1 + v) + ca * (ga - gb0)) /
            (cb * (gb * dga * v + ga0) + ca * (ga * (gb0 - gb) * u + gb0))
        if isfinite(s) # Clamp to [0.3, 1.7], written so that it keeps the type (e.g. Float32)
            step *= clamp(s, 3one(s) / 10, 17one(s) / 10)
        end
    end
    return xb - step
end

# Closing step: x falls within h, half the x-tolerance, of an end of the bracket. Step inside
# from that end, to get to the other side of the root. At b, the step is h. Returns the new x and
# threshold. x is an end of the bracket if there are no numbers inside.
@inline function closing_step(x, xa, ya, xb, has_a0, xa0, ya0, h, threshold)
    dx = abs(xa - xb)
    if abs(x - xa) <= h
        # At the retained end a, it is the step of the secant through a and the point dropped
        # beyond it, if that is longer and ends at least h before b. Otherwise only a step that
        # falls on a itself is moved.
        u = has_a0 ? abs(xa - xa0) * (abs(ya) / (abs(ya0) - abs(ya))) : zero(dx)
        is_longer = h < u < dx - h
        !is_longer && x != xa && return x, threshold
        step = is_longer ? oftype(h, u) : h
        x = xa < xb ? xa + step : xa - step
        threshold = min(threshold, 2h) # If a is just flat: bisect
    else
        x = xa < xb ? xb - h : xb + h
    end
    # If h is lost to rounding: take the next number inside
    if x == xa
        x = xa < xb ? nextfloat(xa) : prevfloat(xa)
    elseif x == xb
        x = xa < xb ? prevfloat(xb) : nextfloat(xb)
    end
    return x, threshold
end

"""
    ModAB()

ModAB (Modified Anderson-Bjork)

Use the [ModAB method](https://iopscience.iop.org/article/10.1088/1757-899X/1276/1/012010/) to find a root of a bracketed
function, with a convergence rate between 1.618 and 1.870.

The method was introduced in the paper "Modified Anderson-Bjork's method for solving non-linear equations
in structural mechanics" (https://doi.org/10.1088/1757-899X/1276/1/012010) by
N Ganchovski and A Traykov.

This implementation includes the latest improvements made in 2026 by the following paper:
Ganchovski, N.; Smith, O.; Rackauckas, C.; Tomov, L.; Traykov, A.
Improvements to the Modified Anderson–Björck (modAB) Root-Finding Algorithm. Algorithms 2026, 19, 332.
(https://doi.org/10.3390/a19050332) and additional fixes by L.Tomov

The method starts with bisection and switches to interpolation when the function is close to
linear within the bracket. An interpolation step is the root of a rational model through four
points: the ends of the bracket and the points last dropped beyond them. An end that is retained
gets an Anderson-Björck weight. A step too close to an end of the bracket is moved inside, so that
one-sided convergence still closes the bracket. The method returns to bisection when the bracket
lags behind, unless the residual drops fast. At a flat (multiple) or a steep root,
`f ~ c*(x - r)^m` with `m > 1` or `m < 1`, it finds `m` from its own steps and solves for
`sign(f)*|f|^(1/m)`, which has a simple root there.

If `f` evaluates to `NaN`, at an end of the bracket or inside it, the solver stops and returns
`ReturnCode.Failure` with that point and the current bracket.
"""
struct ModAB <: AbstractBracketingAlgorithm end

@inline function promote_bracket(::ModAB, left, right, fl, fr)
    # The interpolation step mixes abscissae with residual ratios, so promote the bracket to that
    # type once (e.g. Float32 tspan with Float64 residuals, or Dual residuals from a
    # closure-captured Dual) to keep left and right the same type throughout the iterations.
    T = typeof(abs(fl) / (abs(fl) + abs(fr)) * left)
    return convert(T, left), convert(T, right)
end

# The ordinates in the state are used only for the steps. While solving for a flat or a steep root,
# they are raised to the power 1/m. The solver loop always gets the true residuals, fl and fr. The fields are
# in the same order as in the state after a step, so that its type does not change in the loop.
@inline function init_bracketing_state(::ModAB, left, right, fl, fr, abstol)
    width = right - left
    weight = one(fl / fr)
    ya, yb = fl * weight, fr * weight # In floating point, also for integer residuals
    unit = one(abs(ya) / abs(yb))
    return (;
        xa = left, ya, xb = right, yb, # The bracket, b is the latest point
        has_a0 = false, xa0 = left, ya0 = ya, # Dropped last beyond a
        has_b0 = false, xb0 = right, yb0 = yb, # Dropped last beyond b
        weight, # Anderson-Björck weight of a. The latest point is never scaled.
        bisecting = true,
        margin = unit, # Reduces the deviation allowed by the switching test: halved on each return to bisection
        threshold = zero(width), # Bracket width that bisection would have reached, times 4
        slow_steps = 0, # Steps in a row that lag behind, with the residual dropping 4 times
        fast_steps = 0, # The same, dropping 42 times
        # Exponent 1/m of the ordinates. Less than 1 while solving for a flat root and more for a steep one.
        power = unit,
        log_scale = zero(unit), # Large exponents need scaling of the ordinates, against overflow
        # The bisection steps in a row that can be a power: their count, the steps with exponents that did
        # not settle (at the limit, the fits stop), both ends and the midpoint of the first step in the
        # row, and the exponents fitted to the last two steps
        flat = (; steps = 0, unsettled = 0, y1 = ya, y2 = yb, y3 = ya, h1 = zero(unit), h2 = zero(unit)),
        # The same for m < 1, from the slow interpolation steps
        steep = (; fits = 0, p = unit, q = unit, c = zero(unit), h = zero(unit)),
        # Half the x-tolerance, in the type of the bracket width. Zero is valid in any units.
        h = iszero(abstol) ? zero(width) : oftype(width, abstol),
    )
end

# The next point, and whether it is a closing step, with the new threshold
@inline function propose_step(::ModAB, left, right, fl, fr, state, abstol)
    (; xa, ya, xb, yb, has_a0, xa0, ya0, has_b0, xb0, yb0, bisecting, weight, threshold, h) = state
    x = safe_midpoint(xa, xb)
    if !bisecting
        xs = rational_step(xa, ya, xb, yb, has_a0, xa0, ya0, has_b0, xb0, yb0, weight)
        xs = convert(typeof(xa), xs) # `NewtonBracket` does not promote the bracket
        is_inside(xs, xa, xb) && (x = xs)
        # Otherwise, the step has overflowed or underflowed: keep the midpoint
    end
    closing = (abs(x - xa) <= h || abs(x - xb) <= h) && !(right - left < 2h)
    if closing
        x, threshold = closing_step(x, xa, ya, xb, has_a0, xa0, ya0, h, threshold)
    end
    return x, (closing, threshold)
end

@inline function bracketing_step(alg::ModAB, f::F, left, right, fl, fr, state, abstol) where {F}
    # Inlined for plain floats only: LLVM needs minutes for the whole loop with larger types,
    # such as those of DynamicQuantities
    if left isa AbstractFloat && fl isa AbstractFloat
        return @inline modab_step(alg, f, left, right, fl, fr, state, abstol)
    end
    return @noinline modab_step(alg, f, left, right, fl, fr, state, abstol)
end

function modab_step(alg, f::F, left, right, fl, fr, state, abstol) where {F}
    (; xa, xb, h) = state
    x, meta = propose_step(alg, left, right, fl, fr, state, abstol)
    if x == xa || x == xb
        if right - left < 2h # Converged, and the residual is known
            state = init_bracketing_state(alg, left, right, fl, fr, abstol)
            return left, right, fl, fr, x, x == left ? fl : fr, state, ReturnCode.Default
        end
        # There are no numbers left inside the bracket
        return left, right, fl, fr, xb, xb == left ? fl : fr, state, ReturnCode.FloatingPointLimit
    end
    y = f(x)
    if !(abs(y) > zero(y)) # Zero or NaN: a single branch on the hot path
        isnan(y) && return left, right, fl, fr, x, y, state, ReturnCode.Failure
        return x, x, y, y, x, y, state, ReturnCode.Success
    end
    if right - left < 2h
        # Converged: the solver loop stops here, so the state is not updated. `NewtonBracket` has a
        # tighter limit: it can go on from the new bracket, with bisection.
        left, right, fl, fr = update_bracket(left, right, fl, fr, x, y)
        state = init_bracketing_state(alg, left, right, fl, fr, abstol)
    else
        left, right, fl, fr, state = accept_step(alg, left, right, fl, fr, x, y, state, meta, abstol)
    end
    return left, right, fl, fr, x, y, state, ReturnCode.Default
end

# The bracket after the point (x, y), with the points a, b, a0 and b0 as they are in the state
@inline function update_points(state, x, y)
    (; xa, ya, xb, yb, has_a0, xa0, ya0, has_b0, xb0, yb0, weight) = state
    if (yb < zero(yb)) == (y < zero(y)) # The same sign: neither of them is zero or NaN
        state.bisecting || (weight *= get_ab_factor(y, yb)) # a is retained once more
    else
        has_a0, xa0, ya0 = has_b0, xb0, yb0
        xb, yb, xa, ya = xa, ya, xb, yb
        weight = one(weight)
    end
    # The point beyond the new b is the end that it replaces
    return (; xa, ya, xb = x, yb = y, has_a0, xa0, ya0, has_b0 = true, xb0 = xb, yb0 = yb, weight)
end

@inline finite_width(w) = isfinite(w) ? w : oftype(w, floatmax(w))

@inline function accept_step(::ModAB, left, right, fl, fr, x, fx, state, (closing, threshold))
    (; bisecting, margin, slow_steps, fast_steps, power, log_scale, flat, steep) = state
    y = fx * one(state.weight)
    switching = false
    if !bisecting
        isone(power) || (y = signed_power(y, power, log_scale))
    elseif is_near_linear(state.ya, state.yb, y, margin)
        switching = true
    elseif can_be_power(state.ya, state.yb, y)
        power, flat = flat_root_power(flat, state.ya, state.yb, state.yb0, y, margin)
        switching = !isone(power)
    else
        flat = (; flat..., steps = 0)
    end
    points = update_points(state, x, y)
    if switching
        bisecting = false
        flat = (; flat..., steps = 0)
        threshold = finite_width(right - left)
    elseif !bisecting
        (; xa, ya, xb, yb, xb0, yb0) = points
        # The smaller residual of the bracket before this step. Its ends are now a and b0.
        y_min = min(abs(ya), abs(yb0))
        y_abs = abs(y)
        is_lagging = !(abs(xb - xa) <= threshold)
        # At a steep root, the steps are slow, but the bracket does not lag behind. A lagging step
        # is not checked: a switch there would renew the limits below and weaken the worst case.
        if isone(power) && 6y_abs > y_min && !closing && !is_lagging && steep.fits < 12
            power, steep = steep_root_power(steep..., xa, ya, xb, yb, xb0, yb0, margin)
            switching = power > 1
        end
        if switching
            points = (; points..., weight = one(points.weight))
            slow_steps = fast_steps = 0
            threshold = abs(xb0 - xa) / 2
        else
            # Return to bisection if the bracket lags behind, unless the residual drops 42 times
            # for up to 7 steps, or 4 times for up to 3 steps. A closing step that lags behind
            # always returns. Each return makes the next switch stricter.
            # The limits apply to the transformed residuals at a flat root. The true ones drop m
            # times faster in digits, so they would let the bracket lag for too long.
            # The power is wrong if the residual does not even halve at a flat root, or drop 8
            # times at a steep one. In the second case, the interpolation goes on without it,
            # unless the bracket lags behind.
            is_wrong_power = !isone(power) && (power < 1 ? 2 : 8) * y_abs > y_min
            can_go_on = !closing && !is_wrong_power
            if !is_lagging && !is_wrong_power
                slow_steps = fast_steps = 0
            elseif can_go_on && 42y_abs < y_min && fast_steps < 7
                fast_steps += 1
            elseif can_go_on && 4y_abs < y_min && slow_steps < 3
                slow_steps += 1
            else
                bisecting = !(power > 1 && is_wrong_power && !closing && !is_lagging)
                margin /= 2
                slow_steps = fast_steps = 0
                steep = (; steep..., c = zero(steep.c), h = zero(steep.h))
                points = (; points..., weight = one(points.weight))
                if !isone(power) # Restore the ordinates
                    points = restore_ordinates(points, inv(power), log_scale)
                    power = one(power)
                end
            end
            threshold /= 2
        end
    end
    if switching && !isone(power) # Transform the ordinates
        (; ya, yb) = points
        log_scale = zero(log_scale)
        if power > 1
            log_scale = oftype(log_scale, log(max(abs(ya), abs(yb)) / oneunit(ya)))
        end
        points = scale_ordinates(points, power, log_scale)
    end
    state = (;
        points..., bisecting, margin, threshold, slow_steps, fast_steps, power, log_scale, flat,
        steep, state.h,
    )
    return update_bracket(left, right, fl, fr, x, fx)..., state
end

# A point from another method, e.g. a Newton step of `NewtonBracket`. The interpolation goes on
# from the new bracket, as after a switch.
@inline function on_external_step(::ModAB, left, right, fl, fr, t, ft, state)
    (; power, log_scale, steep) = state
    y = ft * one(state.weight)
    isone(power) || (y = signed_power(y, power, log_scale))
    points = update_points(state, t, y)
    state = (;
        points..., state.bisecting, weight = one(points.weight), state.margin,
        threshold = finite_width(right - left), slow_steps = 0, fast_steps = 0, power, log_scale,
        flat = (; state.flat..., steps = 0), steep = (; steep..., c = zero(steep.c), h = zero(steep.h)),
        state.h,
    )
    return update_bracket(left, right, fl, fr, t, ft)..., state
end

@inline function post_step_check(
        ::ModAB, old_left, old_right, left, right, fl, fr, t, ft, state, abstol
    )
    old_right - old_left < 2state.h && return true, t, ft, old_left, old_right, ReturnCode.Success
    return false, t, ft, left, right, ReturnCode.Default
end

@inline function final_solution(::ModAB, left, right, fl, fr, state, abstol)
    retcode = right - left < 2state.h ? ReturnCode.Success : ReturnCode.MaxIters
    return state.xb, state.xb == left ? fl : fr, retcode
end
