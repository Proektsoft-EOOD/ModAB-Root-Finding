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
    dy = ya - yb
    db = dy - (yb - yb0) * u
    da = (ya0 - ya) * v - dy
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
lags behind, unless the residual drops fast.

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

@inline function init_bracketing_state(::ModAB, left, right, fl, fr, abstol)
    width = right - left
    return (;
        xa = left, ya = fl, xb = right, yb = fr, # The bracket, b is the latest point
        has_a0 = false, xa0 = left, ya0 = fl, # Dropped last beyond a
        has_b0 = false, xb0 = right, yb0 = fr, # Dropped last beyond b
        bisecting = true,
        weight = one(fl / fr), # Anderson-Björck weight of a. The latest point is never scaled.
        margin = one(abs(fl) / abs(fr)), # Reduces the deviation allowed by the switching test: halved on each return to bisection
        threshold = zero(width), # Bracket width that bisection would have reached, times 4
        slow_steps = 0, # Steps in a row that lag behind, with the residual dropping 4 times
        fast_steps = 0, # The same, dropping 42 times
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
    da, db = abs(x - xa), abs(x - xb)
    closing = (da < db ? da : db) <= h && !(right - left < 2h)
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
    (; xa, ya, xb, yb, weight, h) = state
    x, meta = propose_step(alg, left, right, fl, fr, state, abstol)
    if x == xa || x == xb
        if right - left < 2h # Converged, and the residual is known. Another step would bisect.
            state = (; state..., bisecting = true, weight = one(weight))
            return left, right, fl, fr, x, x == xb ? yb : ya, state, ReturnCode.Default
        end
        # There are no numbers left inside the bracket
        return left, right, fl, fr, xb, yb, state, ReturnCode.FloatingPointLimit
    end
    y = f(x)
    if !(abs(y) > zero(y)) # Zero or NaN: a single branch on the hot path
        isnan(y) && return left, right, fl, fr, x, y, state, ReturnCode.Failure
        return x, x, y, y, x, y, state, ReturnCode.Success
    end
    left, right, fl, fr, state = accept_step(alg, left, right, fl, fr, x, y, state, meta, abstol)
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

@inline function ordered_bracket(points)
    (; xa, ya, xb, yb) = points
    return xa < xb ? (xa, xb, ya, yb) : (xb, xa, yb, ya)
end

@inline finite_width(w) = isfinite(w) ? w : oftype(w, floatmax(w))

@inline function accept_step(::ModAB, left, right, fl, fr, x, y, state, (closing, threshold))
    (; bisecting, margin, slow_steps, fast_steps) = state
    switching = bisecting && is_near_linear(state.ya, state.yb, y, margin)
    points = update_points(state, x, y)
    (; xa, ya, xb, yb0, weight) = points
    if switching
        bisecting = false
        threshold = finite_width(right - left)
    elseif !bisecting
        # Return to bisection if the bracket lags behind, unless the residual drops 42 times
        # for up to 7 steps, or 4 times for up to 3 steps. A closing step that lags behind
        # always returns. Each return makes the next switch stricter.
        if abs(xb - xa) <= threshold
            slow_steps = fast_steps = 0
        else
            # The smaller residual of the bracket before this step. Its ends are now a and b0.
            y_min = min(abs(ya), abs(yb0))
            if !closing && 42abs(y) < y_min && fast_steps < 7
                fast_steps += 1
            elseif !closing && 4abs(y) < y_min && slow_steps < 3
                slow_steps += 1
            else
                bisecting = true
                weight = one(weight)
                margin /= 2
                slow_steps = fast_steps = 0
            end
        end
        threshold /= 2
    end
    state = (; points..., bisecting, weight, margin, threshold, slow_steps, fast_steps, state.h)
    return ordered_bracket(points)..., state
end

# A point from another method, e.g. a Newton step of `NewtonBracket`. The interpolation goes on
# from the new bracket, as after a switch.
@inline function on_external_step(::ModAB, left, right, fl, fr, t, ft, state)
    points = update_points(state, t, ft)
    state = (;
        points..., state.bisecting, weight = one(points.weight), state.margin,
        threshold = finite_width(right - left), slow_steps = 0, fast_steps = 0, state.h,
    )
    return ordered_bracket(points)..., state
end

@inline function post_step_check(
        ::ModAB, old_left, old_right, left, right, fl, fr, t, ft, state, abstol
    )
    old_right - old_left < 2state.h && return true, t, ft, old_left, old_right, ReturnCode.Success
    return false, t, ft, left, right, ReturnCode.Default
end

@inline function final_solution(::ModAB, left, right, fl, fr, state, abstol)
    retcode = right - left < 2state.h ? ReturnCode.Success : ReturnCode.MaxIters
    return state.xb, state.yb, retcode
end
