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
/// Returns NaN if there is no sign change, an end of the interval is not finite, f returns NaN,
/// or the tolerance is not reached within `maxiter` iterations.
///
/// The method starts with bisection and switches to interpolation when the function is close to
/// linear within the bracket ([`is_near_linear`]). An interpolation step is the root of a
/// rational model through four points ([`rational_step`]). When a is retained, its ordinate gets
/// an Anderson-Bjorck weight. A step too close to an end of the bracket is moved inside
/// ([`closing_step`]). The method returns to bisection when the bracket lags behind, unless the
/// residual drops fast.
pub fn mod_ab_root<F>(f: F, x1: f64, x2: f64, y: f64, xtol: f64, ytol: f64, maxiter: usize) -> f64
where
    F: Fn(f64) -> f64,
{
    if !(x1.is_finite() && x2.is_finite()) {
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
        let y3 = f(x) - y;
        let ay3 = y3.abs();
        if !(ay3 > epsy) {
            // Exit on y-convergence or NaN with a single branch on the hot path
            return if ay3 <= epsy { x } else { f64::NAN };
        }
        let switching = !is_ab && is_near_linear(ya, yb, y3, margin);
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
            threshold = min(width, f64::MAX);
        } else if is_ab {
            // Return to bisection if the bracket lags behind, unless the residual drops 42 times
            // for up to 7 steps, or 4 times for up to 3 steps. A closing step that lags behind
            // always returns. Each return makes the next switch stricter.
            if (xb - xa).abs() <= threshold {
                slow_steps = 0;
                fast_steps = 0;
            } else {
                // The smaller residual of the bracket before this step. Its ends are now a and b0.
                let y_min = min(ya.abs(), yb0.abs());
                if !closing && 42.0 * ay3 < y_min && fast_steps < 7 {
                    fast_steps += 1;
                } else if !closing && 4.0 * ay3 < y_min && slow_steps < 3 {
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
        ck_near("tolerance for y", mod_ab_root(|x| x * x * x, 0.0, 3.0, 8.0, 0.0, 1e-3, 200), 2.0, 8e-3 / 12.0 * 1.01);
    }

    #[test]
    fn solver_budget() {
        ck_budget(1e-6, 21);
        ck_budget(1e-12, 21);
    }
}
