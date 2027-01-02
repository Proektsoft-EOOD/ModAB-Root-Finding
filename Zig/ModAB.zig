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

/// Checks if c*(x - r)^m, with any m > 0, can pass through the ends of the bracket and its
/// midpoint y3. Then, the end on the side of y3 exceeds both y3 and the opposite end.
pub inline fn canBePower(y1: f64, y2: f64, y3: f64) bool {
    return if (y3 > 0.0)
        y1 + y2 > 0.0 and (y1 > y3 or y2 > y3)
    else
        y1 + y2 < 0.0 and (y1 < y3 or y2 < y3);
}

/// The smallest positive number
const true_min = math.floatTrueMin(f64);

/// sign(y)*|y/scale|^p for y != 0. The result is never 0, so it keeps its sign.
pub fn signedPower(y: f64, p: f64, log_scale: f64) f64 {
    const t = @exp(p * (@log(@abs(y)) - log_scale));
    return math.copysign(if (t < true_min) true_min else t, y);
}

/// The opposite of signedPower, with p = 1/power
pub fn inversePower(y: f64, p: f64, log_scale: f64) f64 {
    const t = @exp(p * @log(@abs(y)) + log_scale);
    return math.copysign(if (t < true_min) true_min else t, y);
}

/// An odd exponent within 10 % of m, or a multiple of 1/2, if m is that close to it. Otherwise 0.
/// A smooth function that changes its sign has an odd m, and its inverse an odd 1/m.
pub fn snapExponent(m: f64, err: f64, margin: f64) f64 {
    const odd = 2.0 * @round(0.5 * (m - 1.0)) + 1.0;
    if (@abs(m - odd) <= 0.1 * margin * odd) return odd;

    const halves = @round(2.0 * m);
    return if (@abs(2.0 * m - halves) <= (err + 2e-3) * halves) 0.5 * halves else 0.0;
}

/// Exponents above this belong to jumps, or to functions like a logarithm
const max_exponent = 12.0;

/// Fits h = 1/m > 1 to (p^h + q^h)/(1 + q^h) = c: the power function then passes through both ends
/// of the bracket and the point b between them. p and q are the ordinates at the ends on the side
/// of b and on the opposite one, relative to that of b, and c is the width of the bracket relative
/// to the distance from b to the opposite end. NaN if no such h up to max_exponent is found.
/// The equation is solved as p^h = c + (c - 1)*q^h, divided by q^h if q > 1. Its residual
/// F(h) = a*h - ln(s + v*exp(-b*h)) is concave, and the exponential is at most 1 and known at
/// h = 1. The first crossing, on the rising branch, is found by Halley's method.
/// The result is an estimate, and the detector uses it only if two steps agree. If q > p, there
/// are two such h or none. A near miss at the maximum of F may also give a result.
pub fn fitSteepExponent(p: f64, q: f64, c: f64) f64 {
    if (!(p > 1.0 and q > 0.0 and c > 1.0 and math.isFinite(p) and math.isFinite(q) and math.isFinite(c))) return nan;

    // The left side L(h) cannot reach c. These bounds need no logarithms and reject most steps
    // at kinks and jumps.
    if (q >= p) {
        if (c >= 1.0 + p / q) return nan; // L(h) < 1 + (p/q)^h <= 1 + p/q
    } else if (p < 2.0) {
        const p2 = p * p;
        const p4 = p2 * p2;
        if (p4 * p4 * p4 < c) return nan; // L(h) <= p^h <= p^max_exponent
    }
    const is_above = q > 1.0;
    const a = if (is_above) @log(p / q) else @log(p);
    const b = if (is_above) @log(q) else -@log(q);
    const s = if (is_above) c - 1.0 else c;
    const v = if (is_above) c else c - 1.0;
    var t = if (is_above) 1.0 / q else q; // exp(-b*h)
    var h: f64 = 1.0;
    for (0..8) |i| {
        const u = v * t;
        const w = s + u;
        if (!math.isFinite(w)) return nan;

        const d = a + b * (u / w); // F'
        if (d <= 0.0) return nan; // Beyond the maximum

        const g = @log(w) - a * h; // -F
        if (i == 0 and g <= 0.0) return nan; // m > 1

        const k = b * b * (u / w) * (s / w); // -F''
        const d2 = d * d;
        if (d2 == 0.0) return nan;

        // The step of Halley's method, at most twice that of Newton's. The next h is at most 4*h.
        const n = d2 - 0.5 * g * k;
        const n_min = 0.5 * d2;
        const dh = g * d / (if (n > n_min) n else n_min);
        const h4 = 4.0 * h;
        h += dh;
        if (h4 < h) h = h4;
        if (!(h >= 1.0 and h <= max_exponent)) return nan; // Also for NaN

        if (@abs(dh) < 0.02 * h) return h; // The stop is heuristic

        t = @exp(-b * h);
    }
    return nan;
}

/// Checks if the root is steep, f(x) ~ c*(x - r)^m with m < 1, by fitting this model to the
/// interpolation steps: to both ends of the bracket before the step, a and b0, and the point b
/// inside.
pub const SteepRootDetector = struct {
    fits: u32 = 0, // Fits made. At the limit, they stop.
    p: f64 = 0.0, // The first step that looks steep. It is fitted only if the next one is.
    q: f64 = 0.0,
    c: f64 = 0.0, // Its ratio of distances and then that of the last such step. 0 if there is none.
    h: f64 = 0.0, // The last exponent fitted, 0 if none was tried, or -1 if the fits failed

    const max_fits = 12;

    pub inline fn reset(s: *SteepRootDetector) void {
        s.c = 0.0;
        s.h = 0.0;
    }

    /// Called after an interpolation step that is slow, although the bracket does not lag behind.
    /// Returns the exponent 1/m > 1 that makes the function linear at the root, or 1 if it is not
    /// certain: the exponents of two such steps must agree within 5 % (less after each return to
    /// bisection).
    pub noinline fn power(s: *SteepRootDetector, xa: f64, ya: f64, xb: f64, yb: f64, xb0: f64, yb0: f64, margin: f64) f64 {
        if (s.fits >= max_fits) return 1.0;

        const c = (xb0 - xa) / (xb - xa);
        if (!((yb0 - ya) / (yb - ya) < 0.97 * c)) { // f does not grow less than linearly from b to b0
            s.reset();
            return 1.0;
        }
        const p = yb0 / yb;
        const q = -ya / yb;
        var result: f64 = 1.0;
        if (s.c != 0.0) { // Not the first such step. Fast and closing steps between them are skipped.
            s.fits += 1;
            const h = fitSteepExponent(p, q, c);
            if (!math.isNan(h)) {
                if (s.h == 0.0) s.h = fitSteepExponent(s.p, s.q, s.c);
                const err = @abs(h - s.h);
                s.h = h;
                if (err <= 0.05 * margin * h) {
                    result = snapExponent(h, err / h, margin);
                    // An exponent that repeats within 0.1 % is not rounded by more than 0.2 %
                    if (result == 0.0 or (err < 0.001 * h and @abs(result - h) > 0.002 * h)) result = h;
                }
            } else if (s.h == 0.0) {
                s.h = -1.0; // The next step has no exponent to agree with, so the first one is never fitted
            }
        } else {
            s.p = p;
            s.q = q;
        }
        s.c = c;
        return result;
    }
};

/// Solves p^h - q^h = 2 for h = 1/m, which places the root of the power function in the bracket.
/// It takes the logarithms of p and q.
/// The product h*ln(p) depends only on r = ln(q)/ln(p), so a rational function of r replaces the
/// iterations. Its error is below 0.12 % for r <= 0.98. For larger r, the root is within 3.5 % of
/// the half width from the midpoint. The error grows there, but the result remains positive and
/// finite.
pub fn fitExponent(lnp: f64, lnq: f64) f64 {
    const r = lnq / lnp;
    return (1.09811 + r * (-1.562382 + r * (0.553924 + r * (-0.09719 + r * 0.03509)))) /
        (lnp * (1.0 + r * (-1.752531 + r * (0.849116 + r * (-0.141262 + r * 0.050565)))));
}

/// Makes the exponent from fitExponent more exact, with one step of Halley's method for
/// ln(2 + q^h) - h*ln(p) = 0. The step is limited to 10 times that of Newton's method.
pub fn refineExponent(lnp: f64, lnq: f64, h: f64) f64 {
    const qh = @exp(lnq * h);
    const t = 2.0 + qh;
    const g = @log(t) - lnp * h;
    const d = lnp * t - lnq * qh; // The first derivative times -t
    const d2 = d * d;
    const k = g * lnq * lnq * qh; // From the second derivative
    return h + g * t * d / (d2 - min(k, 0.9 * d2));
}

/// Checks if the root is flat, f(x) ~ c*(x - r)^m, by fitting this model to the bisection steps:
/// to both ends of the bracket and its midpoint. This needs no other evaluations of f.
/// It finds a steep root too, if the bisection steps get to it first.
const FlatRootDetector = struct {
    steps: u32 = 0, // Steps in a row that look flat
    unsettled: u32 = 0, // Steps with exponents that did not settle. At the limit, the fits stop.
    y1: f64 = 0.0, // The first step in the row: both ends and the midpoint
    y2: f64 = 0.0,
    y3: f64 = 0.0,
    h1: f64 = 0.0, // Exponents fitted to the last two steps
    h2: f64 = 0.0,

    /// Called for each step that looks flat, from the ends a and b to y. The end dropped by the
    /// previous step is b0. Returns the exponent 1/m that makes the function linear at the root,
    /// or 1 if it is not certain: the last three exponents must settle within 5 % (less after each
    /// return to bisection). Those of a function like x^3 - c, which looks flat only from far away,
    /// drift.
    noinline fn power(s: *FlatRootDetector, ya: f64, yb: f64, yb0: f64, y: f64, margin: f64) f64 {
        s.steps += 1;
        if (s.steps == 1) {
            s.y1 = ya;
            s.y2 = yb;
            s.y3 = y;
        }
        if (s.steps < 3 or s.unsettled >= 12) return 1.0;

        const is_a = (ya < 0.0) == (y < 0.0);
        const p = (if (is_a) ya else yb) / y; // The end on the same side as the midpoint
        const q = -(if (is_a) yb else ya) / y; // The opposite end
        if (!(p > q and q > 0.0 and p > 1.0 and math.isFinite(p))) return 1.0; // Out of range

        if (s.steps == 3) {
            s.h1 = 0.0; // Fitted only if the next two agree
            s.h2 = fitExponent(@log(yb0 / yb), @log(-ya / yb));
        }
        const lnp = @log(p);
        const lnq = @log(q);
        const h = fitExponent(lnp, lnq);
        const limit = 0.05 * margin * h;
        const d2 = @abs(h - s.h2);
        if (s.h1 == 0.0 and d2 <= limit) {
            const is_1 = (s.y1 < 0.0) == (s.y3 < 0.0);
            s.h1 = fitExponent(@log((if (is_1) s.y1 else s.y2) / s.y3), @log(-(if (is_1) s.y2 else s.y1) / s.y3));
        }
        const d1 = @abs(s.h2 - s.h1);
        s.h1 = s.h2;
        s.h2 = h;
        // For a pure power, both differences are just errors of the fit
        if (!(d2 <= limit and d2 <= d1 + 3e-3 * h)) { // Not settled. Also for NaN, if the ratios overflow.
            s.unsettled += 1;
            return 1.0;
        }
        if (!(h > 0.0 and h <= max_exponent)) return 1.0;

        // After each return to bisection, m must be closer to an odd number. If it is neither odd,
        // nor a multiple of 1/2, as for x*|x|, it needs a more exact fit.
        const is_steep = h > 1.0;
        const estimate = if (is_steep) h else 1.0 / h;
        const m = snapExponent(estimate, d2 / h, margin);
        if (m == 0.0) {
            const refined = refineExponent(lnp, lnq, h);
            return if (refined > 0.0 and refined <= max_exponent) refined else 1.0;
        }
        var result = if (is_steep) m else 1.0 / m;
        // Three exponents that agree within 0.3 % are not rounded by more than 1 %, as for
        // sign(x)*|x|^3.2. Closer ones may only be biased, as at a root with different constants
        // on its two sides.
        if ((if (d1 > d2) d1 else d2) < 0.003 * h and @abs(m - estimate) > 0.01 * m) {
            const refined = refineExponent(lnp, lnq, h);
            if (refined > 0.0 and refined <= max_exponent and @abs(refined - result) > 0.01 * result) result = refined;
        }
        return result;
    }
};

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
/// Returns NaN if there is no sign change, an end of the interval or y0 is not finite, F returns NaN,
/// or the tolerance is not reached within maxiter iterations.
///
/// The method starts with bisection and switches to interpolation when the function is close to
/// linear within the bracket (isNearLinear). An interpolation step is the root of a rational
/// model through four points (rationalStep). When a is retained, its ordinate gets an
/// Anderson-Bjorck weight. A step too close to an end of the bracket is moved inside
/// (closingStep). The method returns to bisection when the bracket lags behind, unless the
/// residual drops fast. At a flat (multiple) or a steep root, f ~ c*(x - r)^m with m > 1 or m < 1,
/// it finds m and solves for sign(f)*|f|^(1/m), which has a simple root there.
pub fn modAB(F: *const fn (f64) f64, x1: f64, x2: f64, y0: f64, xtol: f64, ytol: f64, maxiter: usize) f64 {
    if (!(math.isFinite(x1) and math.isFinite(x2) and math.isFinite(y0))) return nan;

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
    var power: f64 = 1.0; // Exponent 1/m of the ordinates. Less than 1 while solving for a flat root and more for a steep one.
    var log_scale: f64 = 0.0; // Large exponents need scaling of the ordinates, against overflow
    var flat_root = FlatRootDetector{}; // Finds this exponent from the bisection steps in a row
    var steep_root = SteepRootDetector{}; // The same for m < 1, from the slow interpolation steps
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
        var y3 = F(x) - y0;
        var ay3 = @abs(y3);
        if (!(ay3 > epsy)) { // Exit on y-convergence or NaN with a single branch on the hot path
            return if (ay3 <= epsy) x else nan;
        }
        var switching = false;
        if (is_ab) {
            if (power != 1.0) {
                y3 = signedPower(y3, power, log_scale);
                ay3 = @abs(y3);
            }
        } else if (isNearLinear(ya, yb, y3, margin)) {
            switching = true;
        } else if (canBePower(ya, yb, y3)) {
            power = flat_root.power(ya, yb, yb0, y3, margin);
            switching = power != 1.0;
        } else {
            flat_root.steps = 0;
        }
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
            flat_root.steps = 0;
            threshold = min(width, math.floatMax(f64));
        } else if (is_ab) {
            // The smaller residual of the bracket before this step. Its ends are now a and b0.
            const y_min = min(@abs(ya), @abs(yb0));
            const is_lagging = !(@abs(xb - xa) <= threshold);
            // At a steep root, the steps are slow, but the bracket does not lag behind. A lagging step
            // is not checked: a switch there would renew the limits below and weaken the worst case.
            if (power == 1.0 and 6.0 * ay3 > y_min and !closing and !is_lagging) {
                power = steep_root.power(xa, ya, xb, yb, xb0, yb0, margin);
                switching = power > 1.0;
            }
            if (switching) {
                weight = 1.0;
                slow_steps = 0;
                fast_steps = 0;
                threshold = 0.5 * @abs(xb0 - xa);
            } else {
                // Return to bisection if the bracket lags behind, unless the residual drops 42 times
                // for up to 7 steps, or 4 times for up to 3 steps. A closing step that lags behind
                // always returns. Each return makes the next switch stricter.
                // The limits apply to the transformed residuals at a flat root. The true ones drop m
                // times faster in digits, so they would let the bracket lag for too long.
                // The power is wrong if the residual does not even halve at a flat root, or drop 8
                // times at a steep one. In the second case, the interpolation goes on without it,
                // unless the bracket lags behind.
                const factor: f64 = if (power < 1.0) 2.0 else 8.0;
                const is_wrong_power = power != 1.0 and factor * ay3 > y_min;
                if (!(is_lagging or is_wrong_power)) {
                    slow_steps = 0;
                    fast_steps = 0;
                } else {
                    const can_go_on = !(closing or is_wrong_power);
                    if (can_go_on and 42.0 * ay3 < y_min and fast_steps < 7) {
                        fast_steps += 1;
                    } else if (can_go_on and 4.0 * ay3 < y_min and slow_steps < 3) {
                        slow_steps += 1;
                    } else {
                        is_ab = power > 1.0 and is_wrong_power and !closing and !is_lagging;
                        weight = 1.0;
                        margin *= 0.5;
                        slow_steps = 0;
                        fast_steps = 0;
                        steep_root.reset();
                        if (power != 1.0) { // Restore the ordinates
                            const m = 1.0 / power;
                            ya = inversePower(ya, m, log_scale);
                            ya0 = inversePower(ya0, m, log_scale);
                            yb = inversePower(yb, m, log_scale);
                            yb0 = inversePower(yb0, m, log_scale);
                            power = 1.0;
                        }
                    }
                }
                threshold *= 0.5;
            }
        }
        if (switching and power != 1.0) { // Transform the ordinates
            log_scale = if (power > 1.0) @log(@max(@abs(ya), @abs(yb))) else 0.0;
            ya = signedPower(ya, power, log_scale);
            ya0 = signedPower(ya0, power, log_scale);
            yb = signedPower(yb, power, log_scale);
            yb0 = signedPower(yb0, power, log_scale);
        }
    }
    // Out of iterations, or of numbers inside the bracket. The tolerance is out of reach, unless
    // the end that is larger in size meets it.
    const x = if (@abs(xa) > @abs(xb)) xa else xb;
    return if (@abs(xa - xb) <= xtol * @max(@abs(x), 1.0)) x else nan;
}
