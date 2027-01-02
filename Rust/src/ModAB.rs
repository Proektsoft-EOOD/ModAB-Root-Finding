//! The rational modified Anderson-Bjorck (RModAB) bracketing root finder.
//!
//! This is the Rust form of the reference implementation in `C#/Root/Solvers/RModAB.cs`. The
//! helpers hold the numerics and the overflow/NaN safeguards. In all of them, `(xb, yb)` is the
//! point evaluated last, `(xa, ya)` is the opposite end of the bracket, and `(xa0, ya0)`,
//! `(xb0, yb0)` are the points dropped last beyond a and b. A side that has none yet takes it
//! at infinity.

/// Returns true only when both values have the same non-zero sign. False for NaN.
#[inline(always)]
pub fn same_sign(x: f64, y: f64) -> bool {
    (x < 0.0 && y < 0.0) || (x > 0.0 && y > 0.0)
}

/// Midpoint without first forming `x1 + x2`, which can overflow.
#[inline(always)]
pub fn safe_midpoint(x1: f64, x2: f64) -> f64 {
    0.5 * x1 + 0.5 * x2
}

/// The smaller of two values without the NaN handling of `f64::min`: a single instruction.
#[inline(always)]
fn min(x: f64, y: f64) -> f64 {
    if x < y { x } else { y }
}

/// Checks if x is within the bracket, ends included. The order of a and b does not matter.
/// False for NaN.
#[inline(always)]
pub fn is_inside(x: f64, xa: f64, xb: f64) -> bool {
    if xa < xb { xa <= x && x <= xb } else { xb <= x && x <= xa }
}

/// Compares the midpoint value y3 with that of the chord. The more symmetric the bracket, the
/// larger the allowed deviation. Infinite values fail the test.
#[inline(always)]
pub fn is_near_linear(y1: f64, y2: f64, y3: f64, margin: f64) -> bool {
    let dy = y2 - y1;
    let ym = 0.5 * (y1 + y2);
    let r = 1.0 - (ym / dy).abs();
    let k = margin * r * r;
    dy.is_finite() && (ym - y3).abs() < k * ym.abs() + k * y3.abs()
}

/// Checks if `c*(x - r)^m`, with any m > 0, can pass through the ends of the bracket and its
/// midpoint y3. Then, the end on the side of y3 exceeds both y3 and the opposite end.
#[inline(always)]
pub fn can_be_power(y1: f64, y2: f64, y3: f64) -> bool {
    if y3 > 0.0 {
        y1 + y2 > 0.0 && (y1 > y3 || y2 > y3)
    } else {
        y1 + y2 < 0.0 && (y1 < y3 || y2 < y3)
    }
}

/// The smallest positive number
const TRUE_MIN: f64 = 5e-324;

/// `sign(y)*|y/scale|^p` for y != 0. It is faster than `powf` and exact enough here.
/// The result is never 0, so it keeps its sign.
#[inline(always)]
fn signed_power(y: f64, p: f64, log_scale: f64) -> f64 {
    let t = (p * (y.abs().ln() - log_scale)).exp();
    (if t < TRUE_MIN { TRUE_MIN } else { t }).copysign(y)
}

/// The opposite of [`signed_power`], with p = 1/power
#[inline(never)] // Rarely needed: keeps it out of the main loop
fn inverse_power(y: f64, p: f64, log_scale: f64) -> f64 {
    let t = (p * y.abs().ln() + log_scale).exp();
    (if t < TRUE_MIN { TRUE_MIN } else { t }).copysign(y)
}

/// An odd exponent within 10 % of m, or a multiple of 1/2, if m is that close to it. Otherwise 0.
/// A smooth function that changes its sign has an odd m, and its inverse an odd 1/m.
fn snap_exponent(m: f64, error: f64, margin: f64) -> f64 {
    let odd = 2.0 * (0.5 * (m - 1.0)).round_ties_even() + 1.0;
    if (m - odd).abs() <= 0.1 * margin * odd {
        return odd;
    }
    let halves = (2.0 * m).round_ties_even();
    if (2.0 * m - halves).abs() <= (error + 2e-3) * halves { 0.5 * halves } else { 0.0 }
}

/// Exponents above this belong to jumps, or to functions like a logarithm
const MAX_EXPONENT: f64 = 12.0;

/// Fits h = 1/m > 1 to `(p^h + q^h)/(1 + q^h) = c`: the power function then passes through both
/// ends of the bracket and the point b between them. p and q are the ordinates at the ends on the
/// side of b and on the opposite one, relative to that of b, and c is the width of the bracket
/// relative to the distance from b to the opposite end. NaN if no such h up to `MAX_EXPONENT` is
/// found.
/// The equation is solved as `p^h = c + (c - 1)*q^h`, divided by q^h if q > 1. Its residual
/// `F(h) = a*h - ln(s + v*exp(-b*h))` is concave, and the exponential is at most 1 and known at
/// h = 1. The first crossing, on the rising branch, is found by Halley's method.
/// The result is an estimate, and the detector uses it only if two steps agree. If q > p, there
/// are two such h or none. A near miss at the maximum of F may also give a result.
fn fit_steep_exponent(p: f64, q: f64, c: f64) -> f64 {
    if !(p > 1.0 && q > 0.0 && c > 1.0 && p.is_finite() && q.is_finite() && c.is_finite()) {
        return f64::NAN;
    }
    // The left side L(h) cannot reach c. These bounds need no logarithms and reject most steps
    // at kinks and jumps.
    if q >= p {
        if c >= 1.0 + p / q {
            return f64::NAN; // L(h) < 1 + (p/q)^h <= 1 + p/q
        }
    } else if p < 2.0 {
        let p2 = p * p;
        let p4 = p2 * p2;
        if p4 * p4 * p4 < c {
            return f64::NAN; // L(h) <= p^h <= p^MAX_EXPONENT
        }
    }
    // t = exp(-b*h)
    let (a, b, s, v, mut t) =
        if q > 1.0 { ((p / q).ln(), q.ln(), c - 1.0, c, 1.0 / q) } else { (p.ln(), -q.ln(), c, c - 1.0, q) };
    let mut h = 1.0;
    for i in 0..8 {
        let u = v * t;
        let w = s + u;
        if !w.is_finite() {
            return f64::NAN;
        }
        let d = a + b * (u / w); // F'
        if d <= 0.0 {
            return f64::NAN; // Beyond the maximum
        }
        let g = w.ln() - a * h; // -F
        if i == 0 && g <= 0.0 {
            return f64::NAN; // m > 1
        }
        let k = b * b * (u / w) * (s / w); // -F''
        let d2 = d * d;
        if d2 == 0.0 {
            return f64::NAN;
        }
        // The step of Halley's method, at most twice that of Newton's. The next h is at most 4*h.
        let (n, n_min) = (d2 - 0.5 * g * k, 0.5 * d2);
        let dh = g * d / if n > n_min { n } else { n_min };
        let h4 = 4.0 * h;
        h += dh;
        if h4 < h {
            h = h4;
        }
        if !(h >= 1.0 && h <= MAX_EXPONENT) {
            return f64::NAN; // Also for NaN
        }
        if dh.abs() < 0.02 * h {
            return h; // The stop is heuristic
        }
        t = (-b * h).exp();
    }
    f64::NAN
}

/// Checks if the root is steep, `f(x) ~ c*(x - r)^m` with m < 1, by fitting this model to the
/// interpolation steps: to both ends of the bracket before the step, a and b0, and the point b
/// inside.
#[derive(Default)]
struct SteepRootDetector {
    fits: u32, // Fits made. At the limit, they stop.
    p: f64,    // The first step that looks steep. It is fitted only if the next one is.
    q: f64,
    c: f64, // Its ratio of distances and then that of the last such step. 0 if there is none.
    h: f64, // The last exponent fitted, 0 if none was tried, or -1 if the fits failed
}

impl SteepRootDetector {
    const MAX_FITS: u32 = 12;

    #[inline(always)]
    fn reset(&mut self) {
        self.c = 0.0;
        self.h = 0.0;
    }

    /// Called after an interpolation step that is slow, although the bracket does not lag behind.
    /// Returns the exponent 1/m > 1 that makes the function linear at the root, or 1 if it is not
    /// certain: the exponents of two such steps must agree within 5 % (less after each return to
    /// bisection).
    #[cold] // Rarely needed: keeps it out of the main loop
    #[inline(never)]
    #[allow(clippy::too_many_arguments)]
    fn power(&mut self, xa: f64, ya: f64, xb: f64, yb: f64, xb0: f64, yb0: f64, margin: f64) -> f64 {
        if self.fits >= Self::MAX_FITS {
            return 1.0;
        }
        let c = (xb0 - xa) / (xb - xa);
        if !((yb0 - ya) / (yb - ya) < 0.97 * c) {
            // f does not grow less than linearly from b to b0
            self.reset();
            return 1.0;
        }
        let (p, q) = (yb0 / yb, -ya / yb);
        let mut power = 1.0;
        if self.c != 0.0 {
            // Not the first such step. Fast and closing steps between them are skipped.
            self.fits += 1;
            let h = fit_steep_exponent(p, q, c);
            if !h.is_nan() {
                if self.h == 0.0 {
                    self.h = fit_steep_exponent(self.p, self.q, self.c);
                }
                let error = (h - self.h).abs();
                self.h = h;
                if error <= 0.05 * margin * h {
                    power = snap_exponent(h, error / h, margin);
                    // An exponent that repeats within 0.1 % is not rounded by more than 0.2 %
                    if power == 0.0 || (error < 0.001 * h && (power - h).abs() > 0.002 * h) {
                        power = h;
                    }
                }
            } else if self.h == 0.0 {
                self.h = -1.0; // The next step has no exponent to agree with, so the first one is never fitted
            }
        } else {
            (self.p, self.q) = (p, q);
        }
        self.c = c;
        power
    }
}

/// Solves `p^h - q^h = 2` for h = 1/m, which places the root of the power function in the bracket.
/// It takes the logarithms of p and q.
/// The product h*ln(p) depends only on r = ln(q)/ln(p), so a rational function of r replaces the
/// iterations. Its error is below 0.12 % for r <= 0.98. For larger r, the root is within 3.5 % of
/// the half width from the midpoint. The error grows there, but the result remains positive and
/// finite.
fn fit_exponent(lnp: f64, lnq: f64) -> f64 {
    let r = lnq / lnp;
    (1.09811 + r * (-1.562382 + r * (0.553924 + r * (-0.09719 + r * 0.03509))))
        / (lnp * (1.0 + r * (-1.752531 + r * (0.849116 + r * (-0.141262 + r * 0.050565)))))
}

/// Makes the exponent from [`fit_exponent`] more exact, with one step of Halley's method for
/// `ln(2 + q^h) - h*ln(p) = 0`. The step is limited to 10 times that of Newton's method.
fn refine_exponent(lnp: f64, lnq: f64, h: f64) -> f64 {
    let qh = (lnq * h).exp();
    let t = 2.0 + qh;
    let g = t.ln() - lnp * h;
    let d = lnp * t - lnq * qh; // The first derivative times -t
    let d2 = d * d;
    let k = g * lnq * lnq * qh; // From the second derivative
    h + g * t * d / (d2 - min(k, 0.9 * d2))
}

/// Checks if the root is flat, `f(x) ~ c*(x - r)^m`, by fitting this model to the bisection steps:
/// to both ends of the bracket and its midpoint. This needs no other evaluations of f.
/// It finds a steep root too, if the bisection steps get to it first.
#[derive(Default)]
struct FlatRootDetector {
    steps: u32,             // Steps in a row that look flat
    unsettled: u32,         // Steps with exponents that did not settle. At the limit, the fits stop.
    first: (f64, f64, f64), // The first step in the row: both ends and the midpoint
    h1: f64,                // Exponents fitted to the last two steps
    h2: f64,
}

impl FlatRootDetector {
    /// Adds the bisection step from a and b to y. The end dropped by the previous step is b0.
    /// The first two steps in a row are only counted.
    #[inline(always)]
    fn power(&mut self, ya: f64, yb: f64, yb0: f64, y: f64, margin: f64) -> f64 {
        self.steps += 1;
        if self.steps == 1 {
            self.first = (ya, yb, y);
        } else if self.steps >= 3 && self.unsettled < 12 {
            return self.fitted_power(ya, yb, yb0, y, margin);
        }
        1.0
    }

    /// Returns the exponent 1/m that makes the function linear at the root, or 1 if it is not
    /// certain: the last three exponents must settle within 5 % (less after each return to
    /// bisection). Those of a function like x^3 - c, which looks flat only from far away, drift.
    #[cold] // Rarely needed: keeps it out of the main loop
    #[inline(never)]
    fn fitted_power(&mut self, ya: f64, yb: f64, yb0: f64, y: f64, margin: f64) -> f64 {
        let (p, q) = Self::ratios(ya, yb, y);
        if !(p > q && q > 0.0 && p > 1.0 && p.is_finite()) {
            return 1.0; // Out of range
        }
        if self.steps == 3 {
            self.h1 = 0.0; // Fitted only if the next two agree
            self.h2 = fit_exponent((yb0 / yb).ln(), (-ya / yb).ln());
        }
        let (lnp, lnq) = (p.ln(), q.ln());
        let h = fit_exponent(lnp, lnq);
        let limit = 0.05 * margin * h;
        let d2 = (h - self.h2).abs();
        if self.h1 == 0.0 && d2 <= limit {
            let (p, q) = Self::ratios(self.first.0, self.first.1, self.first.2);
            self.h1 = fit_exponent(p.ln(), q.ln());
        }
        let d1 = (self.h2 - self.h1).abs();
        (self.h1, self.h2) = (self.h2, h);
        // For a pure power, both differences are just errors of the fit
        if !(d2 <= limit && d2 <= d1 + 3e-3 * h) {
            // Not settled. Also for NaN, if the ratios overflow.
            self.unsettled += 1;
            return 1.0;
        }
        if !(h > 0.0 && h <= MAX_EXPONENT) {
            return 1.0;
        }
        // After each return to bisection, m must be closer to an odd number. If it is neither odd,
        // nor a multiple of 1/2, as for x*|x|, it needs a more exact fit.
        let is_steep = h > 1.0;
        let estimate = if is_steep { h } else { 1.0 / h };
        let m = snap_exponent(estimate, d2 / h, margin);
        if m == 0.0 {
            let refined = refine_exponent(lnp, lnq, h);
            return if refined > 0.0 && refined <= MAX_EXPONENT { refined } else { 1.0 };
        }
        let mut power = if is_steep { m } else { 1.0 / m };
        // Three exponents that agree within 0.3 % are not rounded by more than 1 %, as for
        // sign(x)*|x|^3.2. Closer ones may only be biased, as at a root with different constants
        // on its two sides.
        if (if d1 > d2 { d1 } else { d2 }) < 0.003 * h && (m - estimate).abs() > 0.01 * m {
            let refined = refine_exponent(lnp, lnq, h);
            if refined > 0.0 && refined <= MAX_EXPONENT && (refined - power).abs() > 0.01 * power {
                power = refined;
            }
        }
        power
    }

    /// The ordinates at the ends of a bracket relative to that of its midpoint: p for the end on
    /// the same side of the root as the midpoint and q for the opposite one
    fn ratios(ya: f64, yb: f64, y: f64) -> (f64, f64) {
        let (yp, yq) = if (ya < 0.0) == (y < 0.0) { (ya, yb) } else { (yb, ya) };
        (yp / y, -yq / y)
    }
}

/// Root of `f(x) = (x - r)/(p*x^2 + q*x + s)` through a, b (with the weight of a) and the
/// dropped points a0, b0. A point at infinity turns it into the 3-point model with p = 0.
/// Distances are relative to the bracket width and ordinates to fa - fb, so the scale does not
/// matter. The result can be NaN, or outside the bracket.
#[inline(always)]
#[allow(clippy::too_many_arguments)]
pub fn rational_step(
    mut xa: f64, mut ya: f64, mut xb: f64, mut yb: f64,
    mut xa0: f64, mut ya0: f64, mut xb0: f64, mut yb0: f64, weight: f64,
) -> f64 {
    let mut fa = ya * weight;
    let mut fb = yb;
    if fa.abs() < fb.abs() {
        // Measure from the end with the smaller ordinate
        (xa, ya, xb, yb) = (xb, yb, xa, ya);
        (xa0, ya0, xb0, yb0) = (xb0, yb0, xa0, ya0);
        (fa, fb) = (fb, fa);
    }
    let w = xa - xb;
    let k = 1.0 / (fa - fb);
    let gb = fb * k; // Within [-1/2, 0)
    let mut step = w * gb; // The secant step. It cannot overflow.
    if !gb.is_normal() {
        // fa - fb or fb * k is out of range
        if k == 0.0 {
            // fa - fb is infinite: halve the ordinates. An infinite one gives bisection.
            return if fa.is_infinite() { f64::NAN } else { xb - w * (0.5 * fb / (0.5 * fa - 0.5 * fb)) };
        }
        if !k.is_finite() {
            return xb - w * (fb / (fa - fb)); // fa - fb is subnormal: plain secant
        }
        let t = w * k; // fb * k has underflowed: multiply by the width first
        if t.is_finite() {
            step = t * fb;
        }
    }
    let u = w / (xb - xb0);
    let v = w / (xa0 - xa); // 0 for a point at infinity
    let dy = ya - yb;
    let db = dy - (yb - yb0) * u;
    let da = (ya0 - ya) * v - dy;
    // The curvature does not change sign: da and db have the same sign
    if u == 0.0 || v == 0.0 || same_sign(da, db) {
        let ga = fa * k;
        let ga0 = ya0 * k;
        let gb0 = yb0 * k;
        let ca = ga0 * u * (1.0 + v);
        let cb = gb0 * v * (1.0 + u);
        let dga = ga - ga0;
        // The step in units of the secant step
        let s = -(cb * dga * (1.0 + v) + ca * (ga - gb0))
            / (cb * (gb * dga * v + ga0) + ca * (ga * (gb0 - gb) * u + gb0));
        if s.is_finite() {
            step *= if s < 0.3 { 0.3 } else if s > 1.7 { 1.7 } else { s };
        }
    }
    xb - step
}

/// Closing step: x falls within eps/2 of an end of the bracket. Step inside from that end, to
/// get to the other side of the root. At b, the step is eps/2. Returns the new x and threshold.
/// x is an end of the bracket if there are no numbers inside.
#[inline(always)]
#[allow(clippy::too_many_arguments)]
pub fn closing_step(
    mut x: f64, xa: f64, ya: f64, xb: f64, xa0: f64, ya0: f64, eps: f64, mut threshold: f64,
) -> (f64, f64) {
    let h = 0.5 * eps;
    let dx = xa - xb;
    if (x - xa).abs() <= h {
        // At the retained end a, it is the step of the secant through a and the point dropped
        // beyond it, if that is longer and ends at least eps/2 before b. Otherwise only a step
        // that falls on a itself is moved.
        let u = (xa - xa0).abs() * (ya.abs() / (ya0.abs() - ya.abs()));
        let is_longer = u > h && u < dx.abs() - h;
        if !is_longer && x != xa {
            return (x, threshold);
        }
        x = xa - (if is_longer { u } else { h }).copysign(dx);
        threshold = min(threshold, eps); // If a is just flat: bisect
    } else {
        x = xb + h.copysign(dx);
    }
    // If eps/2 is lost to rounding: take the next number inside
    if x == xa {
        x = if xb > x { x.next_up() } else { x.next_down() };
    } else if x == xb {
        x = if xa > x { x.next_up() } else { x.next_down() };
    }
    (x, threshold)
}

/// Finds the root of `f(x) = y` within the interval `[x1, x2]`, using the rational version of
/// the modified Anderson-Bjorck method (RModAB):
///     Ganchovski, N.; Smith, O.; Rackauckas, C.; Tomov, L.; Traykov, A.
///     Improvements to the Modified Anderson-Bjorck (modAB) Root-Finding Algorithm.
///     Algorithms 2026, 19, 332. <https://doi.org/10.3390/a19050332>
/// `f(x)` must be continuous and `sign(f(x1) - y) != sign(f(x2) - y)`.
///
/// `xtol` is the tolerance for x: absolute for |x| < 1 and relative above it.
/// `ytol` is the tolerance for f(x): absolute for |y| < 1 and relative to y above it.
/// Returns NaN if there is no sign change, an end of the interval or y is not finite, f returns NaN,
/// or the tolerance is not reached within `maxiter` iterations.
///
/// The method starts with bisection and switches to interpolation when the function is close to
/// linear within the bracket ([`is_near_linear`]). An interpolation step is the root of a
/// rational model through four points ([`rational_step`]). When a is retained, its ordinate gets
/// an Anderson-Bjorck weight. A step too close to an end of the bracket is moved inside
/// ([`closing_step`]). The method returns to bisection when the bracket lags behind, unless the
/// residual drops fast. At a flat (multiple) or a steep root, `f ~ c*(x - r)^m` with m > 1 or
/// m < 1, it finds m and solves for `sign(f)*|f|^(1/m)`, which has a simple root there.
pub fn mod_ab_root<F>(f: F, x1: f64, x2: f64, y: f64, xtol: f64, ytol: f64, maxiter: usize) -> f64
where
    F: Fn(f64) -> f64,
{
    if !(x1.is_finite() && x2.is_finite() && y.is_finite()) {
        return f64::NAN;
    }
    let epsy = ytol * y.abs().max(1.0);
    // The bracket: b is the point evaluated last and a is the opposite end
    let (mut xa, mut xb) = if x2 < x1 { (x2, x1) } else { (x1, x2) };
    let mut ya = f(xa) - y;
    if ya.abs() <= epsy {
        return xa;
    }
    let mut yb = f(xb) - y;
    if yb.abs() <= epsy {
        return xb;
    }
    // NaN has no usable sign, and same_sign is false for it, so it must be rejected separately
    if ya.is_nan() || yb.is_nan() || same_sign(ya, yb) {
        return f64::NAN; // No sign change - no root guaranteed
    }
    // The points dropped last beyond a and b. A side that has none yet takes it at infinity.
    let (mut xa0, mut ya0, mut xb0, mut yb0) = (f64::NEG_INFINITY, ya, f64::INFINITY, yb);
    let mut is_ab = false;
    let mut weight = 1.0; // Anderson-Bjorck weight of a. The latest point b is never scaled.
    let mut margin = 1.0; // Reduces the deviation allowed by the switching test: halved on each return to bisection
    let mut threshold = 0.0; // Bracket width that bisection would have reached, times 4
    let mut slow_steps = 0; // Steps in a row that lag behind, with the residual dropping 4 times
    let mut fast_steps = 0; // The same, dropping 42 times
    let mut power = 1.0; // Exponent 1/m of the ordinates. Less than 1 while solving for a flat root and more for a steep one.
    let mut log_scale = 0.0; // Large exponents need scaling of the ordinates, against overflow
    let mut flat_root = FlatRootDetector::default(); // Finds this exponent from the bisection steps in a row
    let mut steep_root = SteepRootDetector::default(); // The same for m < 1, from the slow interpolation steps
    for _ in 0..maxiter {
        let mut x = safe_midpoint(xa, xb);
        if is_ab {
            let xs = rational_step(xa, ya, xb, yb, xa0, ya0, xb0, yb0, weight);
            if is_inside(xs, xa, xb) {
                x = xs;
            } // Otherwise, the step has overflowed or underflowed: keep the midpoint
        }
        let eps = xtol * x.abs().max(1.0);
        let width = (xa - xb).abs();
        if width <= eps {
            return x;
        }
        let closing = min((x - xa).abs(), (x - xb).abs()) <= 0.5 * eps;
        if closing {
            (x, threshold) = closing_step(x, xa, ya, xb, xa0, ya0, eps, threshold);
            if x == xa || x == xb {
                break; // There are no numbers left inside the bracket
            }
        }
        let mut y3 = f(x) - y;
        let mut ay3 = y3.abs();
        if !(ay3 > epsy) {
            // Exit on y-convergence or NaN with a single branch on the hot path
            return if ay3 <= epsy { x } else { f64::NAN };
        }
        let mut switching = false;
        if is_ab {
            if power != 1.0 {
                y3 = signed_power(y3, power, log_scale);
                ay3 = y3.abs();
            }
        } else if is_near_linear(ya, yb, y3, margin) {
            switching = true;
        } else if can_be_power(ya, yb, y3) {
            power = flat_root.power(ya, yb, yb0, y3, margin);
            switching = power != 1.0;
        } else {
            flat_root.steps = 0;
        }
        if (yb < 0.0) == (y3 < 0.0) {
            // The same sign: neither of them is zero or NaN
            if is_ab {
                // a is retained once more: Anderson-Bjorck
                let m = 1.0 - y3 / yb;
                weight *= if m > 0.0 { m } else { 0.5 };
            }
        } else {
            (xa0, ya0) = (xb0, yb0);
            // The former a goes to b0 below
            (xa, ya, xb, yb) = (xb, yb, xa, ya);
            weight = 1.0;
        }
        (xb0, yb0) = (xb, yb);
        (xb, yb) = (x, y3);
        if switching {
            is_ab = true;
            flat_root.steps = 0;
            threshold = min(width, f64::MAX);
        } else if is_ab {
            // The smaller residual of the bracket before this step. Its ends are now a and b0.
            let y_min = min(ya.abs(), yb0.abs());
            let is_lagging = !((xb - xa).abs() <= threshold);
            // At a steep root, the steps are slow, but the bracket does not lag behind. A lagging step
            // is not checked: a switch there would renew the limits below and weaken the worst case.
            if power == 1.0 && 6.0 * ay3 > y_min && !closing && !is_lagging {
                power = steep_root.power(xa, ya, xb, yb, xb0, yb0, margin);
                switching = power > 1.0;
            }
            if switching {
                weight = 1.0;
                slow_steps = 0;
                fast_steps = 0;
                threshold = 0.5 * (xb0 - xa).abs();
            } else {
                // Return to bisection if the bracket lags behind, unless the residual drops 42 times
                // for up to 7 steps, or 4 times for up to 3 steps. A closing step that lags behind
                // always returns. Each return makes the next switch stricter.
                // The limits apply to the transformed residuals at a flat root. The true ones drop m
                // times faster in digits, so they would let the bracket lag for too long.
                // The power is wrong if the residual does not even halve at a flat root, or drop 8
                // times at a steep one. In the second case, the interpolation goes on without it,
                // unless the bracket lags behind.
                let is_wrong_power = power != 1.0 && (if power < 1.0 { 2.0 } else { 8.0 }) * ay3 > y_min;
                if !(is_lagging || is_wrong_power) {
                    slow_steps = 0;
                    fast_steps = 0;
                } else {
                    let can_go_on = !(closing || is_wrong_power);
                    if can_go_on && 42.0 * ay3 < y_min && fast_steps < 7 {
                        fast_steps += 1;
                    } else if can_go_on && 4.0 * ay3 < y_min && slow_steps < 3 {
                        slow_steps += 1;
                    } else {
                        is_ab = power > 1.0 && is_wrong_power && !closing && !is_lagging;
                        weight = 1.0;
                        margin *= 0.5;
                        slow_steps = 0;
                        fast_steps = 0;
                        steep_root.reset();
                        if power != 1.0 {
                            // Restore the ordinates
                            let m = 1.0 / power;
                            (ya, yb) = (inverse_power(ya, m, log_scale), inverse_power(yb, m, log_scale));
                            (ya0, yb0) = (inverse_power(ya0, m, log_scale), inverse_power(yb0, m, log_scale));
                            power = 1.0;
                        }
                    }
                }
                threshold *= 0.5;
            }
        }
        if switching && power != 1.0 {
            // Transform the ordinates
            log_scale = if power > 1.0 { ya.abs().max(yb.abs()).ln() } else { 0.0 };
            (ya, yb) = (signed_power(ya, power, log_scale), signed_power(yb, power, log_scale));
            (ya0, yb0) = (signed_power(ya0, power, log_scale), signed_power(yb0, power, log_scale));
        }
    }
    // Out of iterations, or of numbers inside the bracket. The tolerance is out of reach,
    // unless the end that is larger in size meets it.
    let x = if xa.abs() > xb.abs() { xa } else { xb };
    if (xa - xb).abs() <= xtol * x.abs().max(1.0) { x } else { f64::NAN }
}

#[cfg(test)]
mod safeguard_tests {
    //! Edge-case tests for the modAB solver and its helpers.
    //!
    //! The benchmark suite hardly ever produces a non-finite or overflowing residual,
    //! so the overflow/NaN branches of the helpers and of the solver are covered here.
    //!
    //! The reference implementation is in C#/Root/Solvers/RModAB.cs. Every language
    //! port is held to the same table.

    use super::*;
    use std::cell::Cell;

    fn ck(name: &str, i: usize, got: f64, want: f64) {
        assert!((got.is_nan() && want.is_nan()) || got == want, "{name}[{i}]: got {got}, want {want}");
    }

    fn ck_near(name: &str, got: f64, want: f64, tol: f64) {
        assert!((got - want).abs() <= tol, "{name}: got {got}, want {want}");
    }

    fn ck_closing(i: usize, got: (f64, f64), x: f64, threshold: f64) {
        assert_eq!(got, (x, threshold), "case {i}");
    }

    fn ck_root(name: &str, f: impl Fn(f64) -> f64, a: f64, b: f64, want: f64) {
        ck_near(name, mod_ab_root(f, a, b, 0.0, 1e-14, 0.0, 200), want, 1e-13 * want.abs().max(1.0));
    }

    fn ck_budget(xtol: f64, budget: usize) {
        let count = Cell::new(0);
        let skewed = |x: f64| {
            count.set(count.get() + 1);
            let q = x - 0.3;
            if q < 0.0 { 0.001 * q } else { q * (1.0 + 10000.0 * q * q * q * q) }
        };
        ck_near("skewed", mod_ab_root(skewed, 0.0, 1.0, 0.0, xtol, 0.0, 200), 0.3, xtol);
        assert!(count.get() <= budget, "skewed {xtol}: {} evaluations", count.get());
    }

    /// `rational_step` without dropped points
    fn secant(x1: f64, y1: f64, x2: f64, y2: f64, weight: f64) -> f64 {
        rational_step(x1, y1, x2, y2, f64::NEG_INFINITY, y1, f64::INFINITY, y2, weight)
    }

    fn f3(x: f64) -> f64 {
        (x - 0.25) / (x + 2.0)
    }

    fn f4(x: f64) -> f64 {
        (x - 0.25) / (x * x + x + 2.0)
    }

    fn ck_evals(name: &str, f: impl Fn(f64) -> f64, a: f64, b: f64, want: f64, budget: u32) {
        ck_evals_y(name, f, a, b, want, budget, 0.0);
    }

    fn ck_evals_y(name: &str, f: impl Fn(f64) -> f64, a: f64, b: f64, want: f64, budget: u32, y: f64) {
        for (x1, x2) in [(a, b), (b, a)] {
            let count = Cell::new(0);
            let got = mod_ab_root(|x| { count.set(count.get() + 1); f(x) }, x1, x2, y, 1e-14, 0.0, 200);
            ck_near(name, got, want, 2e-14);
            assert!(count.get() <= budget, "{name}: {} evaluations", count.get());
        }
    }

    #[test]
    fn same_sign_cases() {
        assert_eq!(same_sign(1.0, 2.0), true, "case 0");
        assert_eq!(same_sign(-1.0, -2.0), true, "case 1");
        assert_eq!(same_sign(1.0, -2.0), false, "case 2");
        assert_eq!(same_sign(-1.0, 2.0), false, "case 3");
        assert_eq!(same_sign(0.0, 1.0), false, "case 4");
        assert_eq!(same_sign(1.0, 0.0), false, "case 5");
        assert_eq!(same_sign(0.0, 0.0), false, "case 6");
        assert_eq!(same_sign(-0.0, -1.0), false, "case 7");
        assert_eq!(same_sign(f64::NAN, 1.0), false, "case 8");
        assert_eq!(same_sign(1.0, f64::NAN), false, "case 9");
        assert_eq!(same_sign(f64::NAN, f64::NAN), false, "case 10");
        assert_eq!(same_sign(f64::INFINITY, 1.0), true, "case 11");
        assert_eq!(same_sign(-f64::INFINITY, -1.0), true, "case 12");
        assert_eq!(same_sign(f64::INFINITY, -f64::INFINITY), false, "case 13");
    }

    #[test]
    fn safe_midpoint_cases() {
        ck("safe_midpoint", 0, safe_midpoint(2.0, 4.0), 3.0);
        ck("safe_midpoint", 1, safe_midpoint(1e308, 1e308), 1e308);
        ck("safe_midpoint", 2, safe_midpoint(-1e308, 1e308), 0.0);
        ck("safe_midpoint", 3, safe_midpoint(1e308, 1.7e308), 1.35e308);
        ck("safe_midpoint", 4, safe_midpoint(-1.7e308, -1e308), -1.35e308);
        ck("safe_midpoint", 5, safe_midpoint(0.0, 1.0), 0.5);
        ck("safe_midpoint", 6, safe_midpoint(-1.0, 1.0), 0.0);
    }

    #[test]
    fn is_inside_cases() {
        assert_eq!(is_inside(0.0, 0.0, 1.0), true, "case 0");
        assert_eq!(is_inside(1.0, 0.0, 1.0), true, "case 1");
        assert_eq!(is_inside(0.5, 1.0, 0.0), true, "case 2");
        assert_eq!(is_inside(1.5, 0.0, 1.0), false, "case 3");
        assert_eq!(is_inside(-0.5, 1.0, 0.0), false, "case 4");
        assert_eq!(is_inside(f64::NAN, 0.0, 1.0), false, "case 5");
    }

    #[test]
    fn is_near_linear_cases() {
        assert_eq!(is_near_linear(-1.0, 1.0, 0.0, 1.0), false, "case 0");
        assert_eq!(is_near_linear(-1.0, 1.0, 0.5, 1.0), false, "case 1");
        assert_eq!(is_near_linear(-1.0, 3.0, 1.0, 1.0), true, "case 2");
        assert_eq!(is_near_linear(-1.0, 3.0, 2.0, 1.0), true, "case 3");
        assert_eq!(is_near_linear(-1.0, 3.0, 2.0, 0.5), false, "case 4");
        assert_eq!(is_near_linear(-1.7e308, 1.7e308, 0.0, 1.0), false, "case 5");
        assert_eq!(is_near_linear(-f64::INFINITY, 1.0, 1.0, 1.0), false, "case 6");
        assert_eq!(is_near_linear(-f64::INFINITY, f64::INFINITY, 1.0, 1.0), false, "case 7");
        assert_eq!(is_near_linear(-1.0, 3.0, f64::INFINITY, 1.0), false, "case 8");
    }

    #[test]
    fn can_be_power_cases() {
        assert_eq!(can_be_power(-1.0, 27.0, 1.0), true, "case 0"); // Flat
        assert_eq!(can_be_power(-27.0, 1.0, -1.0), true, "case 1");
        assert_eq!(can_be_power(-1.0, 3.0, 1.0), true, "case 2"); // Linear
        assert_eq!(can_be_power(-1.0, 1.5, 1.0), true, "case 3"); // Steep
        assert_eq!(can_be_power(-1.5, 1.0, -1.0), true, "case 4");
        assert_eq!(can_be_power(-1.0, 27.0, -1.0), false, "case 5"); // The root is not on the side of y3
        assert_eq!(can_be_power(-27.0, 1.0, 1.0), false, "case 6");
        assert_eq!(can_be_power(-1.0, 2.0, 3.0), false, "case 7"); // y3 exceeds the end on its side
        assert_eq!(can_be_power(-2.0, 1.0, -3.0), false, "case 8");
        assert_eq!(can_be_power(-f64::INFINITY, f64::INFINITY, 1.0), false, "case 9");
    }

    #[test]
    fn power_cases() {
        ck_near("signed_power 0", signed_power(-8.0, 1.0 / 3.0, 0.0), -2.0, 1e-14);
        ck_near("signed_power 1", signed_power(8.0, 3.0, 4f64.ln()), 8.0, 1e-13); // (8/4)^3
        ck("signed_power", 2, signed_power(1e-300, 12.0, 0.0), TRUE_MIN); // Not 0: the sign is kept
        ck("signed_power", 3, signed_power(-1e-300, 12.0, 0.0), -TRUE_MIN);
        ck("signed_power", 4, signed_power(-f64::INFINITY, 3.0, 0.0), -f64::INFINITY);
        ck("signed_power", 5, signed_power(-1e200, 3.0, 0.0), -f64::INFINITY);
        ck_near("inverse_power 0", inverse_power(-8.0, 1.0 / 3.0, 4f64.ln()), -8.0, 1e-13); // 8^(1/3)*4
        let scale = 2e300f64.ln();
        ck_near("inverse_power 1", inverse_power(signed_power(1e300, 5.0, scale), 0.2, scale) / 1e300, 1.0, 1e-13);
        ck("inverse_power", 2, inverse_power(-1e-300, 12.0, 0.0), -TRUE_MIN);
    }

    #[test]
    fn snap_exponent_cases() {
        ck("snap_exponent", 0, snap_exponent(3.2, 0.0, 1.0), 3.0); // Within 10 % of an odd number
        ck("snap_exponent", 1, snap_exponent(3.2, 0.0, 0.5), 0.0); // Stricter margin
        ck("snap_exponent", 2, snap_exponent(2.0, 0.0, 1.0), 2.0); // Multiples of 1/2
        ck("snap_exponent", 3, snap_exponent(2.501, 0.0, 1.0), 2.5);
        ck("snap_exponent", 4, snap_exponent(2.3, 0.0, 1.0), 0.0);
        ck("snap_exponent", 5, snap_exponent(2.3, 0.1, 1.0), 2.5); // A larger error of the fit allows more
    }

    #[test]
    fn fit_steep_exponent_cases() {
        // f = sign(x)*|x|^(1/3) at a = -1, b = 0.5, b0 = 2, and at a = -2, b = 0.5, b0 = 1, where q > p
        ck_near("fit_steep_exponent 0", fit_steep_exponent(4f64.cbrt(), 2f64.cbrt(), 2.0), 3.0, 6e-3);
        ck_near("fit_steep_exponent 1", fit_steep_exponent(2f64.cbrt(), 4f64.cbrt(), 1.2), 3.0, 6e-2);
        ck_near("fit_steep_exponent 2", fit_steep_exponent(4f64.powf(0.1), 2f64.powf(0.1), 2.0), 10.0, 2e-2);
        ck("fit_steep_exponent", 3, fit_steep_exponent(64.0, 8.0, 2.0), f64::NAN); // m = 3: a flat root
        ck("fit_steep_exponent", 4, fit_steep_exponent(4.0, 2.0, 2.0), f64::NAN); // m = 1
        ck("fit_steep_exponent", 5, fit_steep_exponent(4f64.powf(0.05), 2f64.powf(0.05), 2.0), f64::NAN); // 1/m = 20
        ck("fit_steep_exponent", 6, fit_steep_exponent(0.5, 2.0, 2.0), f64::NAN); // Out of range
        ck("fit_steep_exponent", 7, fit_steep_exponent(2.0, -1.0, 2.0), f64::NAN);
        ck("fit_steep_exponent", 8, fit_steep_exponent(2.0, 1.0, 1.0), f64::NAN);
        ck("fit_steep_exponent", 9, fit_steep_exponent(f64::INFINITY, 2.0, 2.0), f64::NAN);
        ck("fit_steep_exponent", 10, fit_steep_exponent(2.0, f64::INFINITY, 2.0), f64::NAN);
        ck("fit_steep_exponent", 11, fit_steep_exponent(f64::NAN, 2.0, 2.0), f64::NAN);
        ck("fit_steep_exponent", 12, fit_steep_exponent(1e300, 1e-300, 2.0), f64::NAN); // Both powers underflow
        // The error for m from 0.1 to 0.9, the root at 0, a = -1, and all b and b0 = 2*b, where p > q
        for j in 1..10 {
            for i in 1..100 {
                let (m, xb) = (0.1 * j as f64, 1.01 + 0.1 * i as f64);
                let h = fit_steep_exponent(2f64.powf(m), (1.0 / xb).powf(m), (2.0 * xb + 1.0) / (xb + 1.0));
                ck_near("fit_steep_exponent 13", m * h, 1.0, 2e-3);
            }
        }
    }

    #[test]
    fn fit_steep_exponent_bounds() {
        // Steps without an exponent are found before any logarithm: those at a jump, with p > q or not
        ck("fit_steep_exponent", 14, fit_steep_exponent(1.001, 1.0005, 1.9), f64::NAN);
        ck("fit_steep_exponent", 15, fit_steep_exponent(1.001, 1.5, 2.5), f64::NAN);
        // A step of a power function with m >= 0.1 and p > q always has one, wherever a, b and b0 are
        for j in 1..10 {
            for i in 1..100 {
                for k in 1..100 {
                    let (m, xb) = (0.1 * j as f64, 0.1 * i as f64);
                    let xb0 = xb * (1.0 + 0.1 * k as f64);
                    let (p, q) = ((xb0 / xb).powf(m), (1.0 / xb).powf(m));
                    if p > q {
                        let h = fit_steep_exponent(p, q, (xb0 + 1.0) / (xb + 1.0));
                        assert!((m * h - 1.0).abs() < 1e-3, "m = {m}, xb = {xb}, xb0 = {xb0}: {h}");
                    }
                }
            }
        }
    }

    #[test]
    fn steep_root_detector_cases() {
        // Two steps in a row that fit the cube root: the first one is only stored
        let mut steep = SteepRootDetector::default();
        ck("steep_root_power", 0, steep.power(-1.0, -1.0, 0.5, 0.5f64.cbrt(), 2.0, 2f64.cbrt(), 1.0), 1.0);
        ck("steep_root_power", 1, steep.power(-1.0, -1.0, 0.25, 0.25f64.cbrt(), 0.5, 0.5f64.cbrt(), 1.0), 3.0);
        // A step that does not look steep starts over
        ck("steep_root_power", 2, steep.power(-1.0, -1.0, 0.25, 0.25, 0.5, 0.5, 1.0), 1.0);
        ck("steep_root_power", 3, steep.c, 0.0);
        ck("steep_root_power", 4, steep.power(-1.0, -1.0, 0.5, 0.5f64.cbrt(), 2.0, 2f64.cbrt(), 1.0), 1.0);
        // An exponent that is neither odd, nor a multiple of 1/2, is used as fitted: m = 0.44
        steep.reset();
        steep.power(-1.0, -1.0, 0.5, 0.5f64.powf(0.44), 2.0, 2f64.powf(0.44), 1.0);
        ck_near("steep_root_power 5", steep.power(-1.0, -1.0, 0.25, 0.25f64.powf(0.44), 0.5, 0.5f64.powf(0.44), 1.0), 1.0 / 0.44, 2e-2);
        // A fit that fails is not paired with the step before it, which is then not fitted at all
        steep.reset();
        steep.power(-1.0, -1.0, 0.5, 0.5f64.cbrt(), 2.0, 2f64.cbrt(), 1.0);
        ck("steep_root_power", 7, steep.power(0.0, -1.0005, 1.0, 1.0, 1.9, 1.001, 1.0), 1.0);
        ck("steep_root_power", 8, steep.h, -1.0);
        ck("steep_root_power", 9, steep.power(-1.0, -1.0, 0.5, 0.5f64.cbrt(), 2.0, 2f64.cbrt(), 1.0), 1.0);
        ck("steep_root_power", 10, steep.power(-1.0, -1.0, 0.25, 0.25f64.cbrt(), 0.5, 0.5f64.cbrt(), 1.0), 3.0);
        // An exponent that repeats within 0.1 % is not rounded to an odd number more than 0.2 % away: m = 1/3.2
        steep.reset();
        steep.power(-1.0, -1.0, 0.5, 0.5f64.powf(0.3125), 2.0, 2f64.powf(0.3125), 1.0);
        ck_near("steep_root_power 11", steep.power(-1.0, -1.0, 0.25, 0.25f64.powf(0.3125), 0.5, 0.5f64.powf(0.3125), 1.0), 3.2, 4e-3);
        // The fits stop at the limit
        steep.fits = 12;
        ck("steep_root_power", 6, steep.power(-1.0, -1.0, 0.25, 0.25f64.cbrt(), 0.5, 0.5f64.cbrt(), 1.0), 1.0);
    }

    #[test]
    fn exponent_cases() {
        ck_near("fit_exponent, m = 3", fit_exponent(64f64.ln(), 8f64.ln()), 1.0 / 3.0, 5e-4);
        ck_near("fit_exponent, m = 10", fit_exponent(1048576f64.ln(), 1024f64.ln()), 0.1, 2e-4);
        assert!(fit_exponent(1e300f64.ln(), 1e-300f64.ln()) > 0.0);
        // f = x^3 in [d - 2, d], with p and q relative to the midpoint
        for i in 1..990 {
            let d = 0.001 * i as f64;
            let (lnp, lnq) = ((1.0 + 1.0 / d).powi(3).ln(), (1.0 / d - 1.0).powi(3).ln());
            let h = fit_exponent(lnp, lnq);
            let h2 = refine_exponent(lnp, lnq, h);
            assert!(h > 0.2 && h2 > 0.2, "d = {d}: {h} {h2}");
            if i >= 35 {
                ck_near("fit_exponent", 3.0 * h, 1.0, 1.5e-3);
                ck_near("refine_exponent", 3.0 * h2, 1.0, 1e-5);
            }
        }
    }

    #[test]
    fn secant_cases() {
        // --- rational_step without dropped points: the plain secant, overflow- and NaN-safe ---
        ck("secant", 0, secant(0.0, -1.0, 1.0, 1.0, 1.0), 0.5);
        ck("secant", 1, secant(0.0, -1.0, 1.0, 3.0, 1.0), 0.25);
        ck("secant", 2, secant(0.0, -1e308, 1.0, 1e308, 1.0), 0.5);
        ck("secant", 3, secant(0.0, -1.7e308, 1.0, 1.7e308, 1.0), 0.5);
        // An infinite ordinate gives NaN, for which the solver takes the midpoint
        ck("secant", 4, secant(0.0, f64::INFINITY, 1.0, -1.0, 1.0), f64::NAN);
        ck("secant", 5, secant(0.0, -1.0, 1.0, f64::INFINITY, 1.0), f64::NAN);
        ck("secant", 6, secant(0.0, -f64::INFINITY, 1.0, f64::INFINITY, 1.0), f64::NAN);
        ck("secant", 7, secant(0.0, f64::NAN, 1.0, 1.0, 1.0), f64::NAN);
        ck("secant", 8, secant(0.0, -1e-300, 1.0, 1e300, 1.0), 0.0);
        ck("secant", 9, secant(0.0, -1e300, 1.0, 1e-300, 1.0), 1.0);
        ck("secant", 10, secant(1e308, -1.0, 1.7e308, 1.0, 1.0), 1.35e308);
        // Subnormal fa - fb, the weight of a, and a weight that has underflowed
        ck("secant", 11, secant(0.0, -5e-324, 1.0, 5e-324, 1.0), 0.5);
        ck("secant", 12, secant(0.0, -1.0, 1.0, 1.0, 0.5), 1.0 / 3.0);
        ck("secant", 13, secant(0.0, -1.0, 1.0, 1.0, 0.0), 0.0);
    }

    #[test]
    fn rational_step_cases() {
        // (x - 0.25)/(x + 2) through 3 points, and (x - 0.25)/(x^2 + x + 2) through 4 points
        ck_near("3 points, right", rational_step(0.0, f3(0.0), 1.0, f3(1.0), -f64::INFINITY, f3(0.0), 2.0, f3(2.0), 1.0), 0.25, 1e-15);
        ck_near("3 points, left", rational_step(0.0, f3(0.0), 1.0, f3(1.0), -1.0, f3(-1.0), f64::INFINITY, f3(1.0), 1.0), 0.25, 1e-15);
        ck_near("4 points", rational_step(0.0, f4(0.0), 0.5, f4(0.5), -0.25, f4(-0.25), 0.75, f4(0.75), 1.0), 0.25, 1e-15);
        ck_near("4 points, swapped", rational_step(0.5, f4(0.5), 0.0, f4(0.0), 0.75, f4(0.75), -0.25, f4(-0.25), 1.0), 0.25, 1e-15);
        // The curvature changes sign: the plain secant
        ck_near("inflection", rational_step(-1.0, -1.0, 2.0, 8.0, -2.0, -8.0, 3.0, 27.0, 1.0), -2.0 / 3.0, 1e-15);
        // The step is kept within 0.3 to 1.7 of the secant step, which is 0.5 here
        ck_near("clamp, long", rational_step(0.0, -1.0, 1.0, 1.0, -f64::INFINITY, -1.0, 2.0, 1.0, 1.0), 1.0 - 1.7 * 0.5, 1e-15);
        ck_near("clamp, short", rational_step(0.0, -1.0, 1.0, 1.0, -f64::INFINITY, -1.0, 1.01, 1e6, 1.0), 1.0 - 0.3 * 0.5, 1e-15);
        // The model has no root: its denominator is 0 and the ratio is infinite. The plain secant
        ck("no root", 0, rational_step(0.0, -2.0, 1.0, 2.0, -1.0, -0.25, 1.5, 16.0, 1.0), 0.5);
        ck("no root", 1, rational_step(0.0, -2.0, 1.0, 2.0, -0.5, -16.0, 2.0, 0.25, 1.0), 0.5);
        // The same if the ratio overflows
        ck("infinite ratio", 0, rational_step(0.0, -1e-219, 1.0, 1e90, -5e4, -1e-275, 200.0, 1e107, 1.0), secant(0.0, -1e-219, 1.0, 1e90, 1.0));
    }

    #[test]
    fn closing_step_cases() {
        // At b: eps/2 inside
        ck_closing(0, closing_step(1.0, 0.0, -1.0, 1.0, -f64::INFINITY, -1.0, 0.25, 4.0), 0.875, 4.0);
        // Within eps/2 of a, but not on it: kept
        ck_closing(1, closing_step(0.0625, 0.0, -1.0, 1.0, -f64::INFINITY, -1.0, 0.25, 4.0), 0.0625, 4.0);
        // On a: eps/2 inside, and the threshold is lowered
        ck_closing(2, closing_step(0.0, 0.0, -1.0, 1.0, -f64::INFINITY, -1.0, 0.25, 4.0), 0.125, 0.25);
        // At a: the secant step through a and the point dropped beyond it, if longer
        ck_closing(3, closing_step(0.0625, 0.0, -1.0, 1.0, -0.5, -2.0, 0.25, 4.0), 0.5, 0.25);
        // eps/2 is lost to rounding: the next number inside, which is a when there are none
        ck_closing(4, closing_step(1.0, 0.0, -1.0, 1.0, -f64::INFINITY, -1.0, 0.0, 4.0), 1f64.next_down(), 4.0);
        ck_closing(5, closing_step(1.0, 1f64.next_down(), -1.0, 1.0, -f64::INFINITY, -1.0, 0.0, 4.0), 1f64.next_down(), 4.0);
    }

    #[test]
    fn solver_overflow() {
        // x1 + x2 overflows
        ck_root("overflowing bracket", |x| x * 1e-308 - 1.2, 1e308, 1.7e308, 1.2e308);
        // |ym| + |y3| overflows at the first midpoint while |ym - y3| is finite
        ck_root("hump", |x| if x <= 0.0 { f64::MAX * (-0.2 + 1.2 * (x + 1.0)) } else { f64::MAX * (1.0 - 0.2 * x) }, -1.0, 1.0, -5.0 / 6.0);
        // y2 - y1 overflows: switching is disabled until the residuals shrink
        ck_root("y2 - y1 overflow", |x| 1.7e308 * (10.0 * (x - 0.3)).tanh(), -1.0, 1.0, 0.3);
        // Infinite residuals at one or both ends of the bracket
        ck_root("inf left", |x| if x < -0.5 { -f64::INFINITY } else { x - 0.1 }, -1.0, 1.0, 0.1);
        ck_root("inf both", |x| if x < -0.5 { -f64::INFINITY } else if x > 0.9 { f64::INFINITY } else { x - 0.1 }, -1.0, 1.0, 0.1);
        // Subnormal residuals: the ordinates underflow towards zero
        ck_root("subnormal", |x| 1e-300 * (x * x * x - 0.2), -1.0, 1.0, 0.2f64.cbrt());
        // The bracket spans the whole range: its width overflows
        ck_root("infinite width", |x| (x - 3.0).atan(), -1.7e308, 1.7e308, 3.0);
        // The weight of the retained end, and then the residual, underflow
        ck_root("tiny residuals", |x| if x > 0.3 { 5e-324 } else { -5e-324 }, -1.0, 1.0, 0.3);
    }

    #[test]
    fn solver_exact_and_failures() {
        // No sign change
        ck("solver", 0, mod_ab_root(|x| x * x + 1.0, -1.0, 1.0, 0.0, 1e-14, 0.0, 200), f64::NAN);
        ck("solver", 1, mod_ab_root(|x| x, -f64::INFINITY, 1.0, 0.0, 1e-14, 0.0, 200), f64::NAN);
        ck("solver", 2, mod_ab_root(|x| x, -1.0, f64::INFINITY, 0.0, 1e-14, 0.0, 200), f64::NAN);
        ck("solver", 3, mod_ab_root(|x| x, f64::NAN, 1.0, 0.0, 1e-14, 0.0, 200), f64::NAN);
        ck("solver", 4, mod_ab_root(|x| if x > 0.9 { f64::NAN } else { x }, -1.0, 1.0, 0.0, 1e-14, 0.0, 200), f64::NAN);
        ck("solver", 5, mod_ab_root(|x| if x.abs() < 0.5 { f64::NAN } else { x }, -1.0, 1.5, 0.0, 1e-14, 0.0, 200), f64::NAN);
        // Out of iterations
        ck("solver", 6, mod_ab_root(|x| x * x * x - 0.2, 0.0, 1.0, 0.0, 1e-14, 0.0, 3), f64::NAN);
        // Roots at the ends
        ck("solver", 7, mod_ab_root(|x| x, 0.0, 1.0, 0.0, 1e-14, 0.0, 200), 0.0);
        ck("solver", 8, mod_ab_root(|x| x, -1.0, 0.0, 0.0, 1e-14, 0.0, 200), 0.0);
        // No numbers left inside the bracket
        ck("solver", 9, mod_ab_root(|x| x * x - 2.0, 1.0, 2.0, 0.0, 0.0, 0.0, 200), f64::NAN);
        ck_near("reversed bracket", mod_ab_root(|x| x * x * x - 0.2, 1.0, 0.0, 0.0, 1e-14, 0.0, 200), 0.2f64.cbrt(), 1e-14);
        ck_near("nonzero y", mod_ab_root(|x| x * x * x, 0.0, 3.0, 8.0, 1e-14, 0.0, 200), 2.0, 2e-14);
        // An infinite y makes the tolerance for f(x) infinite too, so any point would pass for a root
        ck("infinite y", 0, mod_ab_root(|x| x * x * x, 0.0, 3.0, f64::INFINITY, 1e-14, 1e-3, 200), f64::NAN);
        ck("infinite y", 1, mod_ab_root(|x| x * x * x, 0.0, 3.0, -f64::INFINITY, 1e-14, 1e-3, 200), f64::NAN);
        ck_near("tolerance for y", mod_ab_root(|x| x * x * x, 0.0, 3.0, 8.0, 0.0, 1e-3, 200), 2.0, 8e-3 / 12.0 * 1.01);
    }

    #[test]
    fn solver_flat_roots() {
        // f ~ c*(x - r)^m. Bisection alone takes about 50 evaluations for these.
        ck_evals("m = 3", |x| (x - 0.3).powi(3) * x.exp(), -1.0, 2.0, 0.3, 15);
        ck_evals("m = 9", |x| -(x - 0.3).powi(9) * x.exp(), -1.0, 2.0, 0.3, 15);
        ck_evals("m = 2", |x| (x - 0.3) * (x - 0.3).abs(), -1.0, 2.0, 0.3, 12);
        ck_evals("m = 2.5", |x| (x - 0.3).abs().powf(2.5).copysign(x - 0.3) * x.exp(), -1.0, 2.0, 0.3, 20);
        // Rounding these powers to 3 and 1/3 would leave a curved function
        ck_evals("m = 3.2", |x| (x - 0.3).abs().powf(3.2).copysign(x - 0.3), -1.0, 2.0, 0.3, 10);
        ck_evals("m = 1/3.2", |x| (x - 0.3).abs().powf(0.3125).copysign(x - 0.3), -1.0, 2.0, 0.3, 10);
        // These look like a pure power from far away, but the root is simple
        ck_evals("from far", |x| x * x * x - 0.001, -10.0, 10.0, 0.1, 20);
        ck_evals("nearly flat", |x| (x - 0.3).powi(3) + 1e-3 * (x - 0.3), -11.0, 9.0, 0.3, 20);
        // Infinite residuals far from the root, and subnormal ones
        ck_evals("huge", |x| (1e110 * (x - 0.3)).powi(3), -1.0, 2.0, 0.3, 35);
        assert!(mod_ab_root(|x| 1e-318 * (x - 0.3).powi(3), -1.0, 2.0, 0.0, 1e-14, 0.0, 200).is_finite());
    }

    #[test]
    fn solver_steep_roots() {
        // f(x) - y ~ c*(x - r)^m with m < 1. Without this step, they take 30 to 50 evaluations.
        for m in [0.2, 1.0 / 3.0, 0.5, 0.7] {
            for sign in [1.0, -1.0] {
                ck_evals("steep", |x| sign * (x - 0.3).abs().powf(m).copysign(x - 0.3) * x.exp(), -1.0, 2.0, 0.3, 20);
            }
        }
        // The ordinates are scaled, so their powers do not overflow or underflow
        ck_evals("steep tiny", |x| 1e-300 * (x - 0.3).cbrt(), -1.0, 2.0, 0.3, 20);
        ck_evals("steep huge", |x| 1e300 * (x - 0.3).cbrt(), -1.0, 2.0, 0.3, 20);
        // These look steep from far away, but the root is simple
        ck_evals("steep from far", |x| (1e4 * (x - 0.3)).asinh(), -1.0, 2.0, 0.3, 25);
        ck_evals("nearly steep", |x| (x - 0.3) / ((x - 0.3).abs() + 1e-3).sqrt(), -1.0, 2.0, 0.3, 25);
        // A nonzero y: the root of f(x) = y is steep, not that of f
        ck_evals_y("steep, nonzero y", |x| 1.0 + (x - 0.3).cbrt(), -1.0, 2.0, 0.3, 20, 1.0);
    }

    #[test]
    fn solver_budget() {
        ck_budget(1e-6, 21);
        ck_budget(1e-12, 21);
    }
}
