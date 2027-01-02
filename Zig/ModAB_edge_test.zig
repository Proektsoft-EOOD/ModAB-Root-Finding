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
var target: *const fn (f64) f64 = undefined;
fn counted(x: f64) f64 {
    count += 1;
    return target(x);
}

fn ckEvals(name: []const u8, f: *const fn (f64) f64, a: f64, b: f64, want: f64, budget: usize) void {
    ckEvalsY(name, f, a, b, want, budget, 0.0);
}

fn ckEvalsY(name: []const u8, f: *const fn (f64) f64, a: f64, b: f64, want: f64, budget: usize, y: f64) void {
    target = f;
    for ([_][2]f64{ .{ a, b }, .{ b, a } }) |x| {
        count = 0;
        ckNear(name, M.modAB(counted, x[0], x[1], y, 1e-14, 0.0, 200), want, 2e-14);
        check(count <= budget, "{s}: {d} evaluations", .{ name, count });
    }
}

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

/// sign(x - 0.3)*|x - 0.3|^m*exp(x), with either sign
var steep_m: f64 = 0.5;
var steep_sign: f64 = 1.0;
fn steepPower(x: f64) f64 {
    return steep_sign * math.copysign(math.pow(f64, @abs(x - 0.3), steep_m), x - 0.3) * @exp(x);
}

fn cbrt(x: f64) f64 {
    return math.cbrt(x);
}

fn pow(x: f64, y: f64) f64 {
    return math.pow(f64, x, y);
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

    // The same if the ratio overflows
    ck("infinite ratio", 0, M.rationalStep(0.0, -1e-219, 1.0, 1e90, -5e4, -1e-275, 200.0, 1e107, 1.0), secant(0.0, -1e-219, 1.0, 1e90, 1.0));

    // --- canBePower ---
    ck("canBePower", 0, M.canBePower(-1.0, 27.0, 1.0), true); // Flat
    ck("canBePower", 1, M.canBePower(-27.0, 1.0, -1.0), true);
    ck("canBePower", 2, M.canBePower(-1.0, 3.0, 1.0), true); // Linear
    ck("canBePower", 3, M.canBePower(-1.0, 1.5, 1.0), true); // Steep
    ck("canBePower", 4, M.canBePower(-1.5, 1.0, -1.0), true);
    ck("canBePower", 5, M.canBePower(-1.0, 27.0, -1.0), false); // The root is not on the side of y3
    ck("canBePower", 6, M.canBePower(-27.0, 1.0, 1.0), false);
    ck("canBePower", 7, M.canBePower(-1.0, 2.0, 3.0), false); // y3 exceeds the end on its side
    ck("canBePower", 8, M.canBePower(-2.0, 1.0, -3.0), false);
    ck("canBePower", 9, M.canBePower(-inf, inf, 1.0), false);

    // --- fitExponent and refineExponent ---
    ckNear("fitExponent, m = 3", M.fitExponent(@log(64.0), @log(8.0)), 1.0 / 3.0, 5e-4);
    ckNear("fitExponent, m = 10", M.fitExponent(@log(1048576.0), @log(1024.0)), 0.1, 2e-4);
    ck("fitExponent", 0, M.fitExponent(@log(1e300), @log(1e-300)) > 0.0, true);
    // f = x^3 in [d - 2, d], with p and q relative to the midpoint
    var err1: f64 = 0.0;
    var err2: f64 = 0.0;
    var h_min: f64 = 1.0;
    for (1..990) |i| {
        const d = 0.001 * @as(f64, @floatFromInt(i));
        const lnp = @log(math.pow(f64, 1.0 + 1.0 / d, 3.0));
        const lnq = @log(math.pow(f64, 1.0 / d - 1.0, 3.0));
        const h1 = M.fitExponent(lnp, lnq);
        const h2 = M.refineExponent(lnp, lnq, h1);
        h_min = @min(h_min, @min(h1, h2));
        if (i >= 35) {
            err1 = @max(err1, @abs(3.0 * h1 - 1.0));
            err2 = @max(err2, @abs(3.0 * h2 - 1.0));
        }
    }
    ckNear("fitExponent, error", err1, 0.0, 1.5e-3);
    ckNear("refineExponent, error", err2, 0.0, 1e-5);
    ck("fitExponent", 1, h_min > 0.2, true);

    // --- signedPower and inversePower ---
    const true_min = math.floatTrueMin(f64);
    ckNear("signedPower 0", M.signedPower(-8.0, 1.0 / 3.0, 0.0), -2.0, 1e-14);
    ckNear("signedPower 1", M.signedPower(8.0, 3.0, @log(4.0)), 8.0, 1e-13); // (8/4)^3
    ck("signedPower", 2, M.signedPower(1e-300, 12.0, 0.0), true_min); // Not 0: the sign is kept
    ck("signedPower", 3, M.signedPower(-1e-300, 12.0, 0.0), -true_min);
    ck("signedPower", 4, M.signedPower(-inf, 3.0, 0.0), -inf);
    ck("signedPower", 5, M.signedPower(-1e200, 3.0, 0.0), -inf);
    ckNear("inversePower 0", M.inversePower(-8.0, 1.0 / 3.0, @log(4.0)), -8.0, 1e-13); // 8^(1/3)*4
    ckNear("inversePower 1", M.inversePower(M.signedPower(1e300, 5.0, @log(2e300)), 0.2, @log(2e300)) / 1e300, 1.0, 1e-13);
    ck("inversePower", 2, M.inversePower(-1e-300, 12.0, 0.0), -true_min);

    // --- snapExponent ---
    ck("snapExponent", 0, M.snapExponent(3.2, 0.0, 1.0), 3.0); // Within 10 % of an odd number
    ck("snapExponent", 1, M.snapExponent(3.2, 0.0, 0.5), 0.0); // Stricter margin
    ck("snapExponent", 2, M.snapExponent(2.0, 0.0, 1.0), 2.0); // Multiples of 1/2
    ck("snapExponent", 3, M.snapExponent(2.501, 0.0, 1.0), 2.5);
    ck("snapExponent", 4, M.snapExponent(2.3, 0.0, 1.0), 0.0);
    ck("snapExponent", 5, M.snapExponent(2.3, 0.1, 1.0), 2.5); // A larger error of the fit allows more

    // --- fitSteepExponent ---
    // f = sign(x)*|x|^(1/3) at a = -1, b = 0.5, b0 = 2, and at a = -2, b = 0.5, b0 = 1, where q > p
    ckNear("fitSteepExponent 0", M.fitSteepExponent(cbrt(4.0), cbrt(2.0), 2.0), 3.0, 6e-3);
    ckNear("fitSteepExponent 1", M.fitSteepExponent(cbrt(2.0), cbrt(4.0), 1.2), 3.0, 6e-2);
    ckNear("fitSteepExponent 2", M.fitSteepExponent(pow(4.0, 0.1), pow(2.0, 0.1), 2.0), 10.0, 2e-2);
    ck("fitSteepExponent", 3, M.fitSteepExponent(64.0, 8.0, 2.0), nan); // m = 3: a flat root
    ck("fitSteepExponent", 4, M.fitSteepExponent(4.0, 2.0, 2.0), nan); // m = 1
    ck("fitSteepExponent", 5, M.fitSteepExponent(pow(4.0, 0.05), pow(2.0, 0.05), 2.0), nan); // 1/m = 20
    ck("fitSteepExponent", 6, M.fitSteepExponent(0.5, 2.0, 2.0), nan); // Out of range
    ck("fitSteepExponent", 7, M.fitSteepExponent(2.0, -1.0, 2.0), nan);
    ck("fitSteepExponent", 8, M.fitSteepExponent(2.0, 1.0, 1.0), nan);
    ck("fitSteepExponent", 9, M.fitSteepExponent(inf, 2.0, 2.0), nan);
    ck("fitSteepExponent", 10, M.fitSteepExponent(2.0, inf, 2.0), nan);
    ck("fitSteepExponent", 11, M.fitSteepExponent(nan, 2.0, 2.0), nan);
    ck("fitSteepExponent", 12, M.fitSteepExponent(1e300, 1e-300, 2.0), nan); // Both powers underflow
    // The error for m from 0.1 to 0.9, the root at 0, a = -1, and all b and b0 = 2*b, where p > q
    var steep_err: f64 = 0.0;
    for (1..10) |j| {
        for (1..100) |i| {
            const m = 0.1 * @as(f64, @floatFromInt(j));
            const xb = 1.01 + 0.1 * @as(f64, @floatFromInt(i));
            const hs = M.fitSteepExponent(pow(2.0, m), pow(1.0 / xb, m), (2.0 * xb + 1.0) / (xb + 1.0));
            steep_err = @max(steep_err, if (hs != hs) 1.0 else @abs(m * hs - 1.0));
        }
    }
    ckNear("fitSteepExponent 13", steep_err, 0.0, 2e-3);

    // Steps without an exponent are found before any logarithm: those at a jump, with p > q or not
    ck("fitSteepExponent", 14, M.fitSteepExponent(1.001, 1.0005, 1.9), nan);
    ck("fitSteepExponent", 15, M.fitSteepExponent(1.001, 1.5, 2.5), nan);
    // A step of a power function with m >= 0.1 and p > q always has one, wherever a, b and b0 are
    var rejected: usize = 0;
    for (1..10) |j| {
        for (1..100) |i| {
            for (1..100) |k| {
                const m = 0.1 * @as(f64, @floatFromInt(j));
                const xb = 0.1 * @as(f64, @floatFromInt(i));
                const xb0 = xb * (1.0 + 0.1 * @as(f64, @floatFromInt(k)));
                const p = pow(xb0 / xb, m);
                const q = pow(1.0 / xb, m);
                if (p > q and !(@abs(m * M.fitSteepExponent(p, q, (xb0 + 1.0) / (xb + 1.0)) - 1.0) < 1e-3)) rejected += 1;
            }
        }
    }
    ck("fitSteepExponent", 16, rejected, 0);

    // --- SteepRootDetector ---
    // Two steps in a row that fit the cube root: the first one is only stored
    var steep = M.SteepRootDetector{};
    ck("steepRootPower", 0, steep.power(-1.0, -1.0, 0.5, cbrt(0.5), 2.0, cbrt(2.0), 1.0), 1.0);
    ck("steepRootPower", 1, steep.power(-1.0, -1.0, 0.25, cbrt(0.25), 0.5, cbrt(0.5), 1.0), 3.0);
    // A step that does not look steep starts over
    ck("steepRootPower", 2, steep.power(-1.0, -1.0, 0.25, 0.25, 0.5, 0.5, 1.0), 1.0);
    ck("steepRootPower", 3, steep.c, 0.0);
    ck("steepRootPower", 4, steep.power(-1.0, -1.0, 0.5, cbrt(0.5), 2.0, cbrt(2.0), 1.0), 1.0);
    // An exponent that is neither odd, nor a multiple of 1/2, is used as fitted: m = 0.44
    steep.reset();
    _ = steep.power(-1.0, -1.0, 0.5, pow(0.5, 0.44), 2.0, pow(2.0, 0.44), 1.0);
    ckNear("steepRootPower 5", steep.power(-1.0, -1.0, 0.25, pow(0.25, 0.44), 0.5, pow(0.5, 0.44), 1.0), 1.0 / 0.44, 2e-2);
    // A fit that fails is not paired with the step before it, which is then not fitted at all
    steep.reset();
    _ = steep.power(-1.0, -1.0, 0.5, cbrt(0.5), 2.0, cbrt(2.0), 1.0);
    ck("steepRootPower", 7, steep.power(0.0, -1.0005, 1.0, 1.0, 1.9, 1.001, 1.0), 1.0);
    ck("steepRootPower", 8, steep.h, -1.0);
    ck("steepRootPower", 9, steep.power(-1.0, -1.0, 0.5, cbrt(0.5), 2.0, cbrt(2.0), 1.0), 1.0);
    ck("steepRootPower", 10, steep.power(-1.0, -1.0, 0.25, cbrt(0.25), 0.5, cbrt(0.5), 1.0), 3.0);
    // An exponent that repeats within 0.1 % is not rounded to an odd number more than 0.2 % away: m = 1/3.2
    steep.reset();
    _ = steep.power(-1.0, -1.0, 0.5, pow(0.5, 0.3125), 2.0, pow(2.0, 0.3125), 1.0);
    ckNear("steepRootPower 11", steep.power(-1.0, -1.0, 0.25, pow(0.25, 0.3125), 0.5, pow(0.5, 0.3125), 1.0), 3.2, 4e-3);
    // The fits stop at the limit
    steep.fits = 12;
    ck("steepRootPower", 6, steep.power(-1.0, -1.0, 0.25, cbrt(0.25), 0.5, cbrt(0.5), 1.0), 1.0);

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
    // An infinite y makes the tolerance for F(x) infinite too, so any point would pass for a root
    ck("infinite y", 0, M.modAB(struct {
        fn f(x: f64) f64 {
            return x * x * x;
        }
    }.f, 0.0, 3.0, inf, 1e-14, 1e-3, 200), nan);
    ck("infinite y", 1, M.modAB(struct {
        fn f(x: f64) f64 {
            return x * x * x;
        }
    }.f, 0.0, 3.0, -inf, 1e-14, 1e-3, 200), nan);
    ckNear("tolerance for y", M.modAB(struct {
        fn f(x: f64) f64 {
            return x * x * x;
        }
    }.f, 0.0, 3.0, 8.0, 0.0, 1e-3, 200), 2.0, 8e-3 / 12.0 * 1.01);

    // --- flat roots, f ~ c*(x - r)^m. Bisection alone takes about 50 evaluations for these. ---
    ckEvals("flat m=3", struct {
        fn f(x: f64) f64 {
            return math.pow(f64, x - 0.3, 3.0) * @exp(x);
        }
    }.f, -1.0, 2.0, 0.3, 15);
    ckEvals("flat m=9", struct {
        fn f(x: f64) f64 {
            return -math.pow(f64, x - 0.3, 9.0) * @exp(x);
        }
    }.f, -1.0, 2.0, 0.3, 15);
    ckEvals("flat m=2", struct {
        fn f(x: f64) f64 {
            return (x - 0.3) * @abs(x - 0.3);
        }
    }.f, -1.0, 2.0, 0.3, 12);
    ckEvals("flat m=2.5", struct {
        fn f(x: f64) f64 {
            return math.copysign(math.pow(f64, @abs(x - 0.3), 2.5), x - 0.3) * @exp(x);
        }
    }.f, -1.0, 2.0, 0.3, 20);
    // Rounding these powers to 3 and 1/3 would leave a curved function
    ckEvals("flat m=3.2", struct {
        fn f(x: f64) f64 {
            return math.copysign(math.pow(f64, @abs(x - 0.3), 3.2), x - 0.3);
        }
    }.f, -1.0, 2.0, 0.3, 10);
    ckEvals("steep m=1/3.2", struct {
        fn f(x: f64) f64 {
            return math.copysign(math.pow(f64, @abs(x - 0.3), 0.3125), x - 0.3);
        }
    }.f, -1.0, 2.0, 0.3, 10);
    // These look like a pure power from far away, but the root is simple
    ckEvals("flat from far", struct {
        fn f(x: f64) f64 {
            return x * x * x - 0.001;
        }
    }.f, -10.0, 10.0, 0.1, 20);
    ckEvals("nearly flat", struct {
        fn f(x: f64) f64 {
            return math.pow(f64, x - 0.3, 3.0) + 1e-3 * (x - 0.3);
        }
    }.f, -11.0, 9.0, 0.3, 20);
    // Infinite residuals far from the root, and subnormal ones
    ckEvals("flat huge", struct {
        fn f(x: f64) f64 {
            return math.pow(f64, 1e110 * (x - 0.3), 3.0);
        }
    }.f, -1.0, 2.0, 0.3, 35);
    ck("flat, subnormal", 0, math.isFinite(M.modAB(struct {
        fn f(x: f64) f64 {
            return 1e-318 * math.pow(f64, x - 0.3, 3.0);
        }
    }.f, -1.0, 2.0, 0.0, 1e-14, 0.0, 200)), true);

    // --- steep roots, f(x) - y ~ c*(x - r)^m with m < 1. Without this step, they take 30 to 50 evaluations ---
    for ([_]f64{ 0.2, 1.0 / 3.0, 0.5, 0.7 }) |m| {
        for ([_]f64{ 1.0, -1.0 }) |sign| {
            steep_m = m;
            steep_sign = sign;
            ckEvals("steep", steepPower, -1.0, 2.0, 0.3, 20);
        }
    }
    // The ordinates are scaled, so their powers do not overflow or underflow
    ckEvals("steep tiny", struct {
        fn f(x: f64) f64 {
            return 1e-300 * cbrt(x - 0.3);
        }
    }.f, -1.0, 2.0, 0.3, 20);
    ckEvals("steep huge", struct {
        fn f(x: f64) f64 {
            return 1e300 * cbrt(x - 0.3);
        }
    }.f, -1.0, 2.0, 0.3, 20);
    // These look steep from far away, but the root is simple
    ckEvals("steep from far", struct {
        fn f(x: f64) f64 {
            return math.asinh(1e4 * (x - 0.3));
        }
    }.f, -1.0, 2.0, 0.3, 25);
    ckEvals("nearly steep", struct {
        fn f(x: f64) f64 {
            return (x - 0.3) / @sqrt(@abs(x - 0.3) + 1e-3);
        }
    }.f, -1.0, 2.0, 0.3, 25);
    // A nonzero y: the root of f(x) = y is steep, not that of f
    ckEvalsY("steep, nonzero y", struct {
        fn f(x: f64) f64 {
            return 1.0 + cbrt(x - 0.3);
        }
    }.f, -1.0, 2.0, 0.3, 20, 1.0);

    // --- interpolation keeps a few residual-only steps while the bracket lags ---
    ckBudget(1e-6, 21);
    ckBudget(1e-12, 21);

    std.debug.print("Zig edge-cases: {d}/{d} {s}\n", .{
        passed, total, if (passed == total) "PASS" else "FAIL",
    });
    if (passed != total) std.process.exit(1);
}
