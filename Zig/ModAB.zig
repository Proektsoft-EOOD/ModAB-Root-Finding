//! The rational modified Anderson-Bjorck (RModAB) bracketing root finder.
//!
//! This is the Zig form of the reference implementation in C#/Root/Solvers/RModAB.cs. The
//! helpers hold the numerics and the overflow/NaN safeguards. In all of them, (xb, yb) is the
//! point evaluated last, (xa, ya) is the opposite end of the bracket, and (xa0, ya0), (xb0, yb0)
//! are the points dropped last beyond a and b. A side that has none yet takes it at infinity.
const std = @import("std");
const math = std.math;
const nan = math.nan(f64);
const inf = math.inf(f64);

/// Returns true only when both values have the same non-zero sign. False for NaN.
pub inline fn sameSign(x: f64, y: f64) bool {
    return (x < 0.0 and y < 0.0) or (x > 0.0 and y > 0.0);
}

/// Midpoint without first forming x1 + x2, which can overflow.
pub inline fn safeMidpoint(x1: f64, x2: f64) f64 {
    return 0.5 * x1 + 0.5 * x2;
}

/// The smaller of two values without the NaN handling of @min: a single instruction.
inline fn min(x: f64, y: f64) f64 {
    return if (x < y) x else y;
}

/// Checks if x is within the bracket, ends included. The order of a and b does not matter.
/// False for NaN.
pub inline fn isInside(x: f64, xa: f64, xb: f64) bool {
    return if (xa < xb) xa <= x and x <= xb else xb <= x and x <= xa;
}

/// Compares the midpoint value y3 with that of the chord. The more symmetric the bracket, the
/// larger the allowed deviation. Infinite values fail the test.
pub inline fn isNearLinear(y1: f64, y2: f64, y3: f64, margin: f64) bool {
    const dy = y2 - y1;
    const ym = 0.5 * (y1 + y2);
    const r = 1.0 - @abs(ym / dy);
    const k = margin * r * r;
    return math.isFinite(dy) and @abs(ym - y3) < k * @abs(ym) + k * @abs(y3);
}

/// Root of f(x) = (x - r)/(p*x^2 + q*x + s) through a, b (with the weight of a) and the dropped
/// points a0, b0. A point at infinity turns it into the 3-point model with p = 0.
/// Distances are relative to the bracket width and ordinates to fa - fb, so the scale does not
/// matter. The result can be NaN, or outside the bracket.
pub inline fn rationalStep(xa_: f64, ya_: f64, xb_: f64, yb_: f64, xa0_: f64, ya0_: f64, xb0_: f64, yb0_: f64, weight: f64) f64 {
    var xa = xa_;
    var ya = ya_;
    var xb = xb_;
    var yb = yb_;
    var xa0 = xa0_;
    var ya0 = ya0_;
    var xb0 = xb0_;
    var yb0 = yb0_;
    var fa = ya * weight;
    var fb = yb;
    if (@abs(fa) < @abs(fb)) { // Measure from the end with the smaller ordinate
        std.mem.swap(f64, &xa, &xb);
        std.mem.swap(f64, &ya, &yb);
        std.mem.swap(f64, &xa0, &xb0);
        std.mem.swap(f64, &ya0, &yb0);
        std.mem.swap(f64, &fa, &fb);
    }
    const w = xa - xb;
    const k = 1.0 / (fa - fb);
    const gb = fb * k; // Within [-1/2, 0)
    var step = w * gb; // The secant step. It cannot overflow.
    if (!math.isNormal(gb)) { // fa - fb or fb * k is out of range
        if (k == 0.0) { // fa - fb is infinite: halve the ordinates. An infinite one gives bisection.
            return if (math.isInf(fa)) nan else xb - w * (0.5 * fb / (0.5 * fa - 0.5 * fb));
        }
        if (!math.isFinite(k)) return xb - w * (fb / (fa - fb)); // fa - fb is subnormal: plain secant

        const t = w * k; // fb * k has underflowed: multiply by the width first
        if (math.isFinite(t)) step = t * fb;
    }
    const u = w / (xb - xb0);
    const v = w / (xa0 - xa); // 0 for a point at infinity
    const dy = ya - yb;
    const db = dy - (yb - yb0) * u;
    const da = (ya0 - ya) * v - dy;
    // The curvature does not change sign: da and db have the same sign
    if (u == 0.0 or v == 0.0 or sameSign(da, db)) {
        const ga = fa * k;
        const ga0 = ya0 * k;
        const gb0 = yb0 * k;
        const ca = ga0 * u * (1.0 + v);
        const cb = gb0 * v * (1.0 + u);
        const dga = ga - ga0;
        // The step in units of the secant step
        const s = -(cb * dga * (1.0 + v) + ca * (ga - gb0)) /
            (cb * (gb * dga * v + ga0) + ca * (ga * (gb0 - gb) * u + gb0));
        if (math.isFinite(s)) step *= if (s < 0.3) 0.3 else if (s > 1.7) 1.7 else s;
    }
    return xb - step;
}

pub const Closing = struct { x: f64, threshold: f64 };

/// Closing step: x falls within eps/2 of an end of the bracket. Step inside from that end, to get
/// to the other side of the root. At b, the step is eps/2. Returns the new x and threshold.
/// x is an end of the bracket if there are no numbers inside.
pub inline fn closingStep(x0: f64, xa: f64, ya: f64, xb: f64, xa0: f64, ya0: f64, eps: f64, threshold: f64) Closing {
    var c = Closing{ .x = x0, .threshold = threshold };
    const h = 0.5 * eps;
    const dx = xa - xb;
    if (@abs(x0 - xa) <= h) {
        // At the retained end a, it is the step of the secant through a and the point dropped
        // beyond it, if that is longer and ends at least eps/2 before b. Otherwise only a step
        // that falls on a itself is moved.
        const u = @abs(xa - xa0) * (@abs(ya) / (@abs(ya0) - @abs(ya)));
        const is_longer = u > h and u < @abs(dx) - h;
        if (!is_longer and x0 != xa) return c;

        c.x = xa - math.copysign(if (is_longer) u else h, dx);
        c.threshold = min(threshold, eps); // If a is just flat: bisect
    } else {
        c.x = xb + math.copysign(h, dx);
    }
    // If eps/2 is lost to rounding: take the next number inside
    if (c.x == xa) {
        c.x = math.nextAfter(f64, xa, xb);
    } else if (c.x == xb) {
        c.x = math.nextAfter(f64, xb, xa);
    }
    return c;
}

/// Finds the root of F(x) = y0 within the interval [x1, x2], using the rational version of the
/// modified Anderson-Bjorck method (RModAB):
///     Ganchovski, N.; Smith, O.; Rackauckas, C.; Tomov, L.; Traykov, A.
///     Improvements to the Modified Anderson-Bjorck (modAB) Root-Finding Algorithm.
///     Algorithms 2026, 19, 332. https://doi.org/10.3390/a19050332
/// The first Zig translation of modAB was developed by @Ramsyana
/// (https://github.com/ramsyana/Zig-Math-Algorithms)
///
/// F(x) must be continuous and sign(F(x1) - y0) != sign(F(x2) - y0).
/// xtol is the tolerance for x: absolute for |x| < 1 and relative above it.
/// ytol is the tolerance for F(x): absolute for |y0| < 1 and relative to y0 above it.
/// Returns NaN if there is no sign change, an end of the interval is not finite, F returns NaN,
/// or the tolerance is not reached within maxiter iterations.
///
/// The method starts with bisection and switches to interpolation when the function is close to
/// linear within the bracket (isNearLinear). An interpolation step is the root of a rational
/// model through four points (rationalStep). When a is retained, its ordinate gets an
/// Anderson-Bjorck weight. A step too close to an end of the bracket is moved inside
/// (closingStep). The method returns to bisection when the bracket lags behind, unless the
/// residual drops fast.
pub fn modAB(F: *const fn (f64) f64, x1: f64, x2: f64, y0: f64, xtol: f64, ytol: f64, maxiter: usize) f64 {
    if (!(math.isFinite(x1) and math.isFinite(x2))) return nan;

    const epsy = ytol * @max(@abs(y0), 1.0);
    // The bracket: b is the point evaluated last and a is the opposite end
    var xa = if (x2 < x1) x2 else x1;
    var xb = if (x2 < x1) x1 else x2;
    var ya = F(xa) - y0;
    if (@abs(ya) <= epsy) return xa;
    var yb = F(xb) - y0;
    if (@abs(yb) <= epsy) return xb;

    // NaN has no usable sign, and sameSign is false for it, so it must be rejected separately
    if (math.isNan(ya) or math.isNan(yb) or sameSign(ya, yb)) return nan; // No sign change - no root guaranteed

    // The points dropped last beyond a and b. A side that has none yet takes it at infinity.
    var xa0 = -inf;
    var ya0 = ya;
    var xb0 = inf;
    var yb0 = yb;
    var is_ab = false;
    var weight: f64 = 1.0; // Anderson-Bjorck weight of a. The latest point b is never scaled.
    var margin: f64 = 1.0; // Reduces the deviation allowed by the switching test: halved on each return to bisection
    var threshold: f64 = 0.0; // Bracket width that bisection would have reached, times 4
    var slow_steps: u32 = 0; // Steps in a row that lag behind, with the residual dropping 4 times
    var fast_steps: u32 = 0; // The same, dropping 42 times
    var i: usize = 0;
    while (i < maxiter) : (i += 1) {
        var x = safeMidpoint(xa, xb);
        if (is_ab) {
            const xs = rationalStep(xa, ya, xb, yb, xa0, ya0, xb0, yb0, weight);
            if (isInside(xs, xa, xb)) x = xs;
            // Otherwise, the step has overflowed or underflowed: keep the midpoint
        }
        const eps = xtol * @max(@abs(x), 1.0);
        const width = @abs(xa - xb);
        if (width <= eps) return x;

        const closing = min(@abs(x - xa), @abs(x - xb)) <= 0.5 * eps;
        if (closing) {
            const c = closingStep(x, xa, ya, xb, xa0, ya0, eps, threshold);
            x = c.x;
            threshold = c.threshold;
            if (x == xa or x == xb) break; // There are no numbers left inside the bracket
        }
        const y3 = F(x) - y0;
        const ay3 = @abs(y3);
        if (!(ay3 > epsy)) { // Exit on y-convergence or NaN with a single branch on the hot path
            return if (ay3 <= epsy) x else nan;
        }
        const switching = !is_ab and isNearLinear(ya, yb, y3, margin);
        if ((yb < 0.0) == (y3 < 0.0)) { // The same sign: neither of them is zero or NaN
            if (is_ab) { // a is retained once more: Anderson-Bjorck
                const m = 1.0 - y3 / yb;
                weight *= if (m > 0.0) m else 0.5;
            }
            xb0 = xb;
            yb0 = yb;
        } else {
            xa0 = xb0;
            ya0 = yb0;
            xb0 = xa;
            yb0 = ya;
            xa = xb;
            ya = yb;
            weight = 1.0;
        }
        xb = x;
        yb = y3;
        if (switching) {
            is_ab = true;
            threshold = min(width, math.floatMax(f64));
        } else if (is_ab) {
            // Return to bisection if the bracket lags behind, unless the residual drops 42 times
            // for up to 7 steps, or 4 times for up to 3 steps. A closing step that lags behind
            // always returns. Each return makes the next switch stricter.
            if (@abs(xb - xa) <= threshold) {
                slow_steps = 0;
                fast_steps = 0;
            } else {
                // The smaller residual of the bracket before this step. Its ends are now a and b0.
                const y_min = min(@abs(ya), @abs(yb0));
                if (!closing and 42.0 * ay3 < y_min and fast_steps < 7) {
                    fast_steps += 1;
                } else if (!closing and 4.0 * ay3 < y_min and slow_steps < 3) {
                    slow_steps += 1;
                } else {
                    is_ab = false;
                    weight = 1.0;
                    margin *= 0.5;
                    slow_steps = 0;
                    fast_steps = 0;
                }
            }
            threshold *= 0.5;
        }
    }
    // Out of iterations, or of numbers inside the bracket. The tolerance is out of reach, unless
    // the end that is larger in size meets it.
    const x = if (@abs(xa) > @abs(xb)) xa else xb;
    return if (@abs(xa - xb) <= xtol * @max(@abs(x), 1.0)) x else nan;
}
