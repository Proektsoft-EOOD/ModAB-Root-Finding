//! Edge-case tests for the modAB solver and its helpers.
//!
//! The benchmark suite hardly ever produces a non-finite or overflowing residual,
//! so the overflow/NaN branches of the helpers and of the solver are covered here.
//!
//! The reference implementation is in C#/Root/Solvers/RModAB.cs. Every language
//! port is held to the same table.
//!
//! Run (from the Zig directory):
//!     zig run ModAB_edge_test.zig
const std = @import("std");
const math = std.math;
const M = @import("ModAB.zig");

const inf = math.inf(f64);
const nan = math.nan(f64);
const before1 = 1.0 - 0.5 * math.floatEps(f64);

var passed: usize = 0;
var total: usize = 0;

fn check(ok: bool, comptime format: []const u8, args: anytype) void {
    total += 1;
    if (ok) {
        passed += 1;
    } else {
        std.debug.print("FAIL " ++ format ++ "\n", args);
    }
}

/// Compares two values of the same type: bool or f64. NaN equals NaN here.
fn ck(name: []const u8, i: usize, got: anytype, want: @TypeOf(got)) void {
    const ok = got == want or (@TypeOf(got) == f64 and got != got and want != want);
    check(ok, "{s}[{d}]: got {any} want {any}", .{ name, i, got, want });
}

fn ckNear(name: []const u8, got: f64, want: f64, tol: f64) void {
    check(@abs(got - want) <= tol, "{s}: got {d} want {d}", .{ name, got, want });
}

fn ckClosing(i: usize, got: M.Closing, x: f64, threshold: f64) void {
    check(got.x == x and got.threshold == threshold, "closingStep[{d}]: got {d}, {d} want {d}, {d}", .{ i, got.x, got.threshold, x, threshold });
}

fn ckRoot(name: []const u8, f: *const fn (f64) f64, a: f64, b: f64, want: f64) void {
    ckNear(name, M.modAB(f, a, b, 0.0, 1e-14, 0.0, 200), want, 1e-13 * @max(@abs(want), 1.0));
}

var count: usize = 0;
fn skewed(x: f64) f64 {
    count += 1;
    const q = x - 0.3;
    return if (q < 0.0) 0.001 * q else q * (1.0 + 10000.0 * q * q * q * q);
}

fn ckBudget(xtol: f64, budget: usize) void {
    count = 0;
    ckNear("skewed", M.modAB(skewed, 0.0, 1.0, 0.0, xtol, 0.0, 200), 0.3, xtol);
    check(count <= budget, "skewed {d}: {d} evaluations", .{ xtol, count });
}

/// rationalStep without dropped points
fn secant(x1: f64, y1: f64, x2: f64, y2: f64, weight: f64) f64 {
    return M.rationalStep(x1, y1, x2, y2, -inf, y1, inf, y2, weight);
}

fn f3(x: f64) f64 {
    return (x - 0.25) / (x + 2.0);
}

fn f4(x: f64) f64 {
    return (x - 0.25) / (x * x + x + 2.0);
}

pub fn main() void {
    const cbrt02 = math.cbrt(@as(f64, 0.2));

    // --- sameSign ---
    ck("sameSign", 0, M.sameSign(1.0, 2.0), true);
    ck("sameSign", 1, M.sameSign(-1.0, -2.0), true);
    ck("sameSign", 2, M.sameSign(1.0, -2.0), false);
    ck("sameSign", 3, M.sameSign(-1.0, 2.0), false);
    ck("sameSign", 4, M.sameSign(0.0, 1.0), false);
    ck("sameSign", 5, M.sameSign(1.0, 0.0), false);
    ck("sameSign", 6, M.sameSign(0.0, 0.0), false);
    ck("sameSign", 7, M.sameSign(-0.0, -1.0), false);
    ck("sameSign", 8, M.sameSign(nan, 1.0), false);
    ck("sameSign", 9, M.sameSign(1.0, nan), false);
    ck("sameSign", 10, M.sameSign(nan, nan), false);
    ck("sameSign", 11, M.sameSign(inf, 1.0), true);
    ck("sameSign", 12, M.sameSign(-inf, -1.0), true);
    ck("sameSign", 13, M.sameSign(inf, -inf), false);

    // --- safeMidpoint ---
    ck("safeMidpoint", 0, M.safeMidpoint(2.0, 4.0), 3.0);
    ck("safeMidpoint", 1, M.safeMidpoint(1e308, 1e308), 1e308);
    ck("safeMidpoint", 2, M.safeMidpoint(-1e308, 1e308), 0.0);
    ck("safeMidpoint", 3, M.safeMidpoint(1e308, 1.7e308), 1.35e308);
    ck("safeMidpoint", 4, M.safeMidpoint(-1.7e308, -1e308), -1.35e308);
    ck("safeMidpoint", 5, M.safeMidpoint(0.0, 1.0), 0.5);
    ck("safeMidpoint", 6, M.safeMidpoint(-1.0, 1.0), 0.0);

    // --- isInside ---
    ck("isInside", 0, M.isInside(0.0, 0.0, 1.0), true);
    ck("isInside", 1, M.isInside(1.0, 0.0, 1.0), true);
    ck("isInside", 2, M.isInside(0.5, 1.0, 0.0), true);
    ck("isInside", 3, M.isInside(1.5, 0.0, 1.0), false);
    ck("isInside", 4, M.isInside(-0.5, 1.0, 0.0), false);
    ck("isInside", 5, M.isInside(nan, 0.0, 1.0), false);

    // --- isNearLinear ---
    ck("isNearLinear", 0, M.isNearLinear(-1.0, 1.0, 0.0, 1.0), false);
    ck("isNearLinear", 1, M.isNearLinear(-1.0, 1.0, 0.5, 1.0), false);
    ck("isNearLinear", 2, M.isNearLinear(-1.0, 3.0, 1.0, 1.0), true);
    ck("isNearLinear", 3, M.isNearLinear(-1.0, 3.0, 2.0, 1.0), true);
    ck("isNearLinear", 4, M.isNearLinear(-1.0, 3.0, 2.0, 0.5), false);
    ck("isNearLinear", 5, M.isNearLinear(-1.7e308, 1.7e308, 0.0, 1.0), false);
    ck("isNearLinear", 6, M.isNearLinear(-inf, 1.0, 1.0, 1.0), false);
    ck("isNearLinear", 7, M.isNearLinear(-inf, inf, 1.0, 1.0), false);
    ck("isNearLinear", 8, M.isNearLinear(-1.0, 3.0, inf, 1.0), false);

    // --- rationalStep without dropped points: the plain secant, overflow- and NaN-safe ---
    ck("secant", 0, secant(0.0, -1.0, 1.0, 1.0, 1.0), 0.5);
    ck("secant", 1, secant(0.0, -1.0, 1.0, 3.0, 1.0), 0.25);
    ck("secant", 2, secant(0.0, -1e308, 1.0, 1e308, 1.0), 0.5);
    ck("secant", 3, secant(0.0, -1.7e308, 1.0, 1.7e308, 1.0), 0.5);
    // An infinite ordinate gives NaN, for which the solver takes the midpoint
    ck("secant", 4, secant(0.0, inf, 1.0, -1.0, 1.0), nan);
    ck("secant", 5, secant(0.0, -1.0, 1.0, inf, 1.0), nan);
    ck("secant", 6, secant(0.0, -inf, 1.0, inf, 1.0), nan);
    ck("secant", 7, secant(0.0, nan, 1.0, 1.0, 1.0), nan);
    ck("secant", 8, secant(0.0, -1e-300, 1.0, 1e300, 1.0), 0.0);
    ck("secant", 9, secant(0.0, -1e300, 1.0, 1e-300, 1.0), 1.0);
    ck("secant", 10, secant(1e308, -1.0, 1.7e308, 1.0, 1.0), 1.35e308);
    // Subnormal fa - fb, the weight of a, and a weight that has underflowed
    ck("secant", 11, secant(0.0, -5e-324, 1.0, 5e-324, 1.0), 0.5);
    ck("secant", 12, secant(0.0, -1.0, 1.0, 1.0, 0.5), 1.0 / 3.0);
    ck("secant", 13, secant(0.0, -1.0, 1.0, 1.0, 0.0), 0.0);

    // --- rationalStep ---
    // (x - 0.25)/(x + 2) through 3 points, and (x - 0.25)/(x^2 + x + 2) through 4 points
    ckNear("3 points, right", M.rationalStep(0.0, f3(0.0), 1.0, f3(1.0), -inf, f3(0.0), 2.0, f3(2.0), 1.0), 0.25, 1e-15);
    ckNear("3 points, left", M.rationalStep(0.0, f3(0.0), 1.0, f3(1.0), -1.0, f3(-1.0), inf, f3(1.0), 1.0), 0.25, 1e-15);
    ckNear("4 points", M.rationalStep(0.0, f4(0.0), 0.5, f4(0.5), -0.25, f4(-0.25), 0.75, f4(0.75), 1.0), 0.25, 1e-15);
    ckNear("4 points, swapped", M.rationalStep(0.5, f4(0.5), 0.0, f4(0.0), 0.75, f4(0.75), -0.25, f4(-0.25), 1.0), 0.25, 1e-15);
    // The curvature changes sign: the plain secant
    ckNear("inflection", M.rationalStep(-1.0, -1.0, 2.0, 8.0, -2.0, -8.0, 3.0, 27.0, 1.0), -2.0 / 3.0, 1e-15);
    // The step is kept within 0.3 to 1.7 of the secant step, which is 0.5 here
    ckNear("clamp, long", M.rationalStep(0.0, -1.0, 1.0, 1.0, -inf, -1.0, 2.0, 1.0, 1.0), 1.0 - 1.7 * 0.5, 1e-15);
    ckNear("clamp, short", M.rationalStep(0.0, -1.0, 1.0, 1.0, -inf, -1.0, 1.01, 1e6, 1.0), 1.0 - 0.3 * 0.5, 1e-15);
    // The model has no root: its denominator is 0 and the ratio is infinite. The plain secant
    ck("no root", 0, M.rationalStep(0.0, -2.0, 1.0, 2.0, -1.0, -0.25, 1.5, 16.0, 1.0), 0.5);
    ck("no root", 1, M.rationalStep(0.0, -2.0, 1.0, 2.0, -0.5, -16.0, 2.0, 0.25, 1.0), 0.5);

    // --- closingStep: the new point and threshold ---
    // At b: eps/2 inside
    ckClosing(0, M.closingStep(1.0, 0.0, -1.0, 1.0, -inf, -1.0, 0.25, 4.0), 0.875, 4.0);
    // Within eps/2 of a, but not on it: kept
    ckClosing(1, M.closingStep(0.0625, 0.0, -1.0, 1.0, -inf, -1.0, 0.25, 4.0), 0.0625, 4.0);
    // On a: eps/2 inside, and the threshold is lowered
    ckClosing(2, M.closingStep(0.0, 0.0, -1.0, 1.0, -inf, -1.0, 0.25, 4.0), 0.125, 0.25);
    // At a: the secant step through a and the point dropped beyond it, if longer
    ckClosing(3, M.closingStep(0.0625, 0.0, -1.0, 1.0, -0.5, -2.0, 0.25, 4.0), 0.5, 0.25);
    // eps/2 is lost to rounding: the next number inside, which is a when there are none
    ckClosing(4, M.closingStep(1.0, 0.0, -1.0, 1.0, -inf, -1.0, 0.0, 4.0), before1, 4.0);
    ckClosing(5, M.closingStep(1.0, before1, -1.0, 1.0, -inf, -1.0, 0.0, 4.0), before1, 4.0);

    // --- the solver: overflow and infinite residuals ---
    // x1 + x2 overflows
    ckRoot("overflowing bracket", struct {
        fn f(x: f64) f64 {
            return x * 1e-308 - 1.2;
        }
    }.f, 1e308, 1.7e308, 1.2e308);
    // |ym| + |y3| overflows at the first midpoint while |ym - y3| is finite
    ckRoot("hump", struct {
        fn f(x: f64) f64 {
            return if (x <= 0.0) math.floatMax(f64) * (-0.2 + 1.2 * (x + 1.0)) else math.floatMax(f64) * (1.0 - 0.2 * x);
        }
    }.f, -1.0, 1.0, -5.0 / 6.0);
    // y2 - y1 overflows: switching is disabled until the residuals shrink
    ckRoot("y2 - y1 overflow", struct {
        fn f(x: f64) f64 {
            return 1.7e308 * math.tanh(10.0 * (x - 0.3));
        }
    }.f, -1.0, 1.0, 0.3);
    // Infinite residuals at one or both ends of the bracket
    ckRoot("inf left", struct {
        fn f(x: f64) f64 {
            return if (x < -0.5) -inf else x - 0.1;
        }
    }.f, -1.0, 1.0, 0.1);
    ckRoot("inf both", struct {
        fn f(x: f64) f64 {
            return if (x < -0.5) -inf else if (x > 0.9) inf else x - 0.1;
        }
    }.f, -1.0, 1.0, 0.1);
    // Subnormal residuals: the ordinates underflow towards zero
    ckRoot("subnormal", struct {
        fn f(x: f64) f64 {
            return 1e-300 * (x * x * x - 0.2);
        }
    }.f, -1.0, 1.0, cbrt02);
    // The bracket spans the whole range: its width overflows
    ckRoot("infinite width", struct {
        fn f(x: f64) f64 {
            return math.atan(x - 3.0);
        }
    }.f, -1.7e308, 1.7e308, 3.0);
    // The weight of the retained end, and then the residual, underflow
    ckRoot("tiny residuals", struct {
        fn f(x: f64) f64 {
            return if (x > 0.3) 5e-324 else -5e-324;
        }
    }.f, -1.0, 1.0, 0.3);

    // --- the solver: no root, no convergence, and exact cases ---
    // No sign change
    ck("solver", 0, M.modAB(struct {
        fn f(x: f64) f64 {
            return x * x + 1.0;
        }
    }.f, -1.0, 1.0, 0.0, 1e-14, 0.0, 200), nan);
    ck("solver", 1, M.modAB(struct {
        fn f(x: f64) f64 {
            return x;
        }
    }.f, -inf, 1.0, 0.0, 1e-14, 0.0, 200), nan);
    ck("solver", 2, M.modAB(struct {
        fn f(x: f64) f64 {
            return x;
        }
    }.f, -1.0, inf, 0.0, 1e-14, 0.0, 200), nan);
    ck("solver", 3, M.modAB(struct {
        fn f(x: f64) f64 {
            return x;
        }
    }.f, nan, 1.0, 0.0, 1e-14, 0.0, 200), nan);
    ck("solver", 4, M.modAB(struct {
        fn f(x: f64) f64 {
            return if (x > 0.9) nan else x;
        }
    }.f, -1.0, 1.0, 0.0, 1e-14, 0.0, 200), nan);
    ck("solver", 5, M.modAB(struct {
        fn f(x: f64) f64 {
            return if (@abs(x) < 0.5) nan else x;
        }
    }.f, -1.0, 1.5, 0.0, 1e-14, 0.0, 200), nan);
    // Out of iterations
    ck("solver", 6, M.modAB(struct {
        fn f(x: f64) f64 {
            return x * x * x - 0.2;
        }
    }.f, 0.0, 1.0, 0.0, 1e-14, 0.0, 3), nan);
    // Roots at the ends
    ck("solver", 7, M.modAB(struct {
        fn f(x: f64) f64 {
            return x;
        }
    }.f, 0.0, 1.0, 0.0, 1e-14, 0.0, 200), 0.0);
    ck("solver", 8, M.modAB(struct {
        fn f(x: f64) f64 {
            return x;
        }
    }.f, -1.0, 0.0, 0.0, 1e-14, 0.0, 200), 0.0);
    // No numbers left inside the bracket
    ck("solver", 9, M.modAB(struct {
        fn f(x: f64) f64 {
            return x * x - 2.0;
        }
    }.f, 1.0, 2.0, 0.0, 0.0, 0.0, 200), nan);
    ckNear("reversed bracket", M.modAB(struct {
        fn f(x: f64) f64 {
            return x * x * x - 0.2;
        }
    }.f, 1.0, 0.0, 0.0, 1e-14, 0.0, 200), cbrt02, 1e-14);
    ckNear("nonzero y", M.modAB(struct {
        fn f(x: f64) f64 {
            return x * x * x;
        }
    }.f, 0.0, 3.0, 8.0, 1e-14, 0.0, 200), 2.0, 2e-14);
    ckNear("tolerance for y", M.modAB(struct {
        fn f(x: f64) f64 {
            return x * x * x;
        }
    }.f, 0.0, 3.0, 8.0, 0.0, 1e-3, 200), 2.0, 8e-3 / 12.0 * 1.01);

    // --- interpolation keeps a few residual-only steps while the bracket lags ---
    ckBudget(1e-6, 21);
    ckBudget(1e-12, 21);

    std.debug.print("Zig edge-cases: {d}/{d} {s}\n", .{
        passed, total, if (passed == total) "PASS" else "FAIL",
    });
    if (passed != total) std.process.exit(1);
}
