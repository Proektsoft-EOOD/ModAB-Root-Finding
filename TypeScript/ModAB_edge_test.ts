/*
 * Edge-case tests for the modAB solver and its helpers.
 *
 * The benchmark suite hardly ever produces a non-finite or overflowing residual,
 * so the overflow/NaN branches of the helpers and of the solver are covered here.
 *
 * The reference implementation is in C#/Root/Solvers/RModAB.cs. Every language
 * port is held to the same table.
 *
 * Build and run (from the TypeScript directory):
 *     npx tsc && node dist/ModAB_edge_test.js
 */
import {
    modABRoot, sameSign, safeMidpoint, isInside, isNearLinear, rationalStep, closingStep, nextAfter
} from "./ModAB";

let passed = 0;
let total = 0;

function check(ok: boolean, message: string): void {
    total++;
    if (ok) { passed++; }
    else { console.log(`FAIL ${message}`); }
}

function ck(name: string, i: number, got: number | boolean, want: number | boolean): void {
    // NaN equals NaN here
    check(got === want || (got !== got && want !== want), `${name}[${i}]: got ${got} want ${want}`);
}

function ckNear(name: string, got: number, want: number, tol: number): void {
    check(Math.abs(got - want) <= tol, `${name}: got ${got} want ${want}`);
}

function ckClosing(i: number, got: [number, number], x: number, threshold: number): void {
    check(got[0] === x && got[1] === threshold, `closingStep[${i}]: got ${got} want ${x},${threshold}`);
}

function ckRoot(name: string, f: (x: number) => number, a: number, b: number, want: number): void {
    ckNear(name, modABRoot(f, a, b, 0.0, 1e-14, 0.0, 200), want, 1e-13 * Math.max(Math.abs(want), 1));
}

function ckBudget(xtol: number, budget: number): void {
    let count = 0;
    const skewed = (x: number) => {
        count++;
        const q = x - 0.3;
        return q < 0 ? 0.001 * q : q * (1 + 10000 * q * q * q * q);
    };
    ckNear(`skewed ${xtol}`, modABRoot(skewed, 0.0, 1.0, 0.0, xtol), 0.3, xtol);
    check(count <= budget, `skewed ${xtol}: ${count} evaluations`);
}

/** rationalStep without dropped points */
function secant(x1: number, y1: number, x2: number, y2: number, weight: number): number {
    return rationalStep(x1, y1, x2, y2, -Infinity, y1, Infinity, y2, weight);
}

const f3 = (x: number) => (x - 0.25) / (x + 2.0);
const f4 = (x: number) => (x - 0.25) / (x * x + x + 2.0);
const before1 = 1 - Number.EPSILON / 2;

// --- sameSign ---
ck("sameSign", 0, sameSign(1.0, 2.0), true);
ck("sameSign", 1, sameSign(-1.0, -2.0), true);
ck("sameSign", 2, sameSign(1.0, -2.0), false);
ck("sameSign", 3, sameSign(-1.0, 2.0), false);
ck("sameSign", 4, sameSign(0.0, 1.0), false);
ck("sameSign", 5, sameSign(1.0, 0.0), false);
ck("sameSign", 6, sameSign(0.0, 0.0), false);
ck("sameSign", 7, sameSign(-0.0, -1.0), false);
ck("sameSign", 8, sameSign(NaN, 1.0), false);
ck("sameSign", 9, sameSign(1.0, NaN), false);
ck("sameSign", 10, sameSign(NaN, NaN), false);
ck("sameSign", 11, sameSign(Infinity, 1.0), true);
ck("sameSign", 12, sameSign(-Infinity, -1.0), true);
ck("sameSign", 13, sameSign(Infinity, -Infinity), false);

// --- safeMidpoint ---
ck("safeMidpoint", 0, safeMidpoint(2.0, 4.0), 3.0);
ck("safeMidpoint", 1, safeMidpoint(1e308, 1e308), 1e308);
ck("safeMidpoint", 2, safeMidpoint(-1e308, 1e308), 0.0);
ck("safeMidpoint", 3, safeMidpoint(1e308, 1.7e308), 1.35e308);
ck("safeMidpoint", 4, safeMidpoint(-1.7e308, -1e308), -1.35e308);
ck("safeMidpoint", 5, safeMidpoint(0.0, 1.0), 0.5);
ck("safeMidpoint", 6, safeMidpoint(-1.0, 1.0), 0.0);

// --- isInside ---
ck("isInside", 0, isInside(0.0, 0.0, 1.0), true);
ck("isInside", 1, isInside(1.0, 0.0, 1.0), true);
ck("isInside", 2, isInside(0.5, 1.0, 0.0), true);
ck("isInside", 3, isInside(1.5, 0.0, 1.0), false);
ck("isInside", 4, isInside(-0.5, 1.0, 0.0), false);
ck("isInside", 5, isInside(NaN, 0.0, 1.0), false);

// --- isNearLinear ---
ck("isNearLinear", 0, isNearLinear(-1.0, 1.0, 0.0, 1.0), false);
ck("isNearLinear", 1, isNearLinear(-1.0, 1.0, 0.5, 1.0), false);
ck("isNearLinear", 2, isNearLinear(-1.0, 3.0, 1.0, 1.0), true);
ck("isNearLinear", 3, isNearLinear(-1.0, 3.0, 2.0, 1.0), true);
ck("isNearLinear", 4, isNearLinear(-1.0, 3.0, 2.0, 0.5), false);
ck("isNearLinear", 5, isNearLinear(-1.7e308, 1.7e308, 0.0, 1.0), false);
ck("isNearLinear", 6, isNearLinear(-Infinity, 1.0, 1.0, 1.0), false);
ck("isNearLinear", 7, isNearLinear(-Infinity, Infinity, 1.0, 1.0), false);
ck("isNearLinear", 8, isNearLinear(-1.0, 3.0, Infinity, 1.0), false);

// --- rationalStep without dropped points: the plain secant, overflow- and NaN-safe ---
ck("secant", 0, secant(0.0, -1.0, 1.0, 1.0, 1.0), 0.5);
ck("secant", 1, secant(0.0, -1.0, 1.0, 3.0, 1.0), 0.25);
ck("secant", 2, secant(0.0, -1e308, 1.0, 1e308, 1.0), 0.5);
ck("secant", 3, secant(0.0, -1.7e308, 1.0, 1.7e308, 1.0), 0.5);
// An infinite ordinate gives NaN, for which the solver takes the midpoint
ck("secant", 4, secant(0.0, Infinity, 1.0, -1.0, 1.0), NaN);
ck("secant", 5, secant(0.0, -1.0, 1.0, Infinity, 1.0), NaN);
ck("secant", 6, secant(0.0, -Infinity, 1.0, Infinity, 1.0), NaN);
ck("secant", 7, secant(0.0, NaN, 1.0, 1.0, 1.0), NaN);
ck("secant", 8, secant(0.0, -1e-300, 1.0, 1e300, 1.0), 0.0);
ck("secant", 9, secant(0.0, -1e300, 1.0, 1e-300, 1.0), 1.0);
ck("secant", 10, secant(1e308, -1.0, 1.7e308, 1.0, 1.0), 1.35e308);
// Subnormal fa - fb, the weight of a, and a weight that has underflowed
ck("secant", 11, secant(0.0, -5e-324, 1.0, 5e-324, 1.0), 0.5);
ck("secant", 12, secant(0.0, -1.0, 1.0, 1.0, 0.5), 1.0 / 3.0);
ck("secant", 13, secant(0.0, -1.0, 1.0, 1.0, 0.0), 0.0);

// --- rationalStep ---
// (x - 0.25)/(x + 2) through 3 points, and (x - 0.25)/(x^2 + x + 2) through 4 points
ckNear("3 points, right", rationalStep(0.0, f3(0.0), 1.0, f3(1.0), -Infinity, f3(0.0), 2.0, f3(2.0), 1.0), 0.25, 1e-15);
ckNear("3 points, left", rationalStep(0.0, f3(0.0), 1.0, f3(1.0), -1.0, f3(-1.0), Infinity, f3(1.0), 1.0), 0.25, 1e-15);
ckNear("4 points", rationalStep(0.0, f4(0.0), 0.5, f4(0.5), -0.25, f4(-0.25), 0.75, f4(0.75), 1.0), 0.25, 1e-15);
ckNear("4 points, swapped", rationalStep(0.5, f4(0.5), 0.0, f4(0.0), 0.75, f4(0.75), -0.25, f4(-0.25), 1.0), 0.25, 1e-15);
// The curvature changes sign: the plain secant
ckNear("inflection", rationalStep(-1.0, -1.0, 2.0, 8.0, -2.0, -8.0, 3.0, 27.0, 1.0), -2.0 / 3.0, 1e-15);
// The step is kept within 0.3 to 1.7 of the secant step, which is 0.5 here
ckNear("clamp, long", rationalStep(0.0, -1.0, 1.0, 1.0, -Infinity, -1.0, 2.0, 1.0, 1.0), 1.0 - 1.7 * 0.5, 1e-15);
ckNear("clamp, short", rationalStep(0.0, -1.0, 1.0, 1.0, -Infinity, -1.0, 1.01, 1e6, 1.0), 1.0 - 0.3 * 0.5, 1e-15);
// The model has no root: its denominator is 0 and the ratio is infinite. The plain secant
ck("no root", 0, rationalStep(0.0, -2.0, 1.0, 2.0, -1.0, -0.25, 1.5, 16.0, 1.0), 0.5);
ck("no root", 1, rationalStep(0.0, -2.0, 1.0, 2.0, -0.5, -16.0, 2.0, 0.25, 1.0), 0.5);

// --- closingStep: the new point and threshold ---
// At b: eps/2 inside
ckClosing(0, closingStep(1.0, 0.0, -1.0, 1.0, -Infinity, -1.0, 0.25, 4.0), 0.875, 4.0);
// Within eps/2 of a, but not on it: kept
ckClosing(1, closingStep(0.0625, 0.0, -1.0, 1.0, -Infinity, -1.0, 0.25, 4.0), 0.0625, 4.0);
// On a: eps/2 inside, and the threshold is lowered
ckClosing(2, closingStep(0.0, 0.0, -1.0, 1.0, -Infinity, -1.0, 0.25, 4.0), 0.125, 0.25);
// At a: the secant step through a and the point dropped beyond it, if longer
ckClosing(3, closingStep(0.0625, 0.0, -1.0, 1.0, -0.5, -2.0, 0.25, 4.0), 0.5, 0.25);
// eps/2 is lost to rounding: the next number inside, which is a when there are none
ckClosing(4, closingStep(1.0, 0.0, -1.0, 1.0, -Infinity, -1.0, 0.0, 4.0), before1, 4.0);
ckClosing(5, closingStep(1.0, before1, -1.0, 1.0, -Infinity, -1.0, 0.0, 4.0), before1, 4.0);

// --- the solver: overflow and infinite residuals ---
// x1 + x2 overflows
ckRoot("overflowing bracket", (x) => x * 1e-308 - 1.2, 1e308, 1.7e308, 1.2e308);
// |ym| + |y3| overflows at the first midpoint while |ym - y3| is finite
ckRoot("hump", (x) => x <= 0.0 ? Number.MAX_VALUE * (-0.2 + 1.2 * (x + 1.0)) : Number.MAX_VALUE * (1.0 - 0.2 * x), -1.0, 1.0, -5.0 / 6.0);
// y2 - y1 overflows: switching is disabled until the residuals shrink
ckRoot("y2 - y1 overflow", (x) => 1.7e308 * Math.tanh(10.0 * (x - 0.3)), -1.0, 1.0, 0.3);
// Infinite residuals at one or both ends of the bracket
ckRoot("inf left", (x) => x < -0.5 ? -Infinity : x - 0.1, -1.0, 1.0, 0.1);
ckRoot("inf both", (x) => x < -0.5 ? -Infinity : x > 0.9 ? Infinity : x - 0.1, -1.0, 1.0, 0.1);
// Subnormal residuals: the ordinates underflow towards zero
ckRoot("subnormal", (x) => 1e-300 * (x * x * x - 0.2), -1.0, 1.0, Math.cbrt(0.2));
// The bracket spans the whole range: its width overflows
ckRoot("infinite width", (x) => Math.atan(x - 3.0), -1.7e308, 1.7e308, 3.0);
// The weight of the retained end, and then the residual, underflow
ckRoot("tiny residuals", (x) => x > 0.3 ? 5e-324 : -5e-324, -1.0, 1.0, 0.3);

// --- the solver: no root, no convergence, and exact cases ---
// No sign change
ck("solver", 0, modABRoot((x) => x * x + 1.0, -1.0, 1.0, 0.0, 1e-14, 0.0, 200), NaN);
ck("solver", 1, modABRoot((x) => x, -Infinity, 1.0, 0.0, 1e-14, 0.0, 200), NaN);
ck("solver", 2, modABRoot((x) => x, -1.0, Infinity, 0.0, 1e-14, 0.0, 200), NaN);
ck("solver", 3, modABRoot((x) => x, NaN, 1.0, 0.0, 1e-14, 0.0, 200), NaN);
ck("solver", 4, modABRoot((x) => x > 0.9 ? NaN : x, -1.0, 1.0, 0.0, 1e-14, 0.0, 200), NaN);
ck("solver", 5, modABRoot((x) => Math.abs(x) < 0.5 ? NaN : x, -1.0, 1.5, 0.0, 1e-14, 0.0, 200), NaN);
// Out of iterations
ck("solver", 6, modABRoot((x) => x * x * x - 0.2, 0.0, 1.0, 0.0, 1e-14, 0.0, 3), NaN);
// Roots at the ends
ck("solver", 7, modABRoot((x) => x, 0.0, 1.0, 0.0, 1e-14, 0.0, 200), 0.0);
ck("solver", 8, modABRoot((x) => x, -1.0, 0.0, 0.0, 1e-14, 0.0, 200), 0.0);
// No numbers left inside the bracket
ck("solver", 9, modABRoot((x) => x * x - 2.0, 1.0, 2.0, 0.0, 0.0, 0.0, 200), NaN);
ckNear("reversed bracket", modABRoot((x) => x * x * x - 0.2, 1.0, 0.0, 0.0, 1e-14, 0.0, 200), Math.cbrt(0.2), 1e-14);
ckNear("nonzero y", modABRoot((x) => x * x * x, 0.0, 3.0, 8.0, 1e-14, 0.0, 200), 2.0, 2e-14);
ckNear("tolerance for y", modABRoot((x) => x * x * x, 0.0, 3.0, 8.0, 0.0, 1e-3, 200), 2.0, 8e-3 / 12.0 * 1.01);

// --- interpolation keeps a few residual-only steps while the bracket lags ---
ckBudget(1e-6, 21);
ckBudget(1e-12, 21);

// --- nextAfter, which JavaScript does not have ---
ck("nextAfter", 0, nextAfter(1.0, 0.0), before1);
ck("nextAfter", 1, nextAfter(1.0, 2.0), 1 + Number.EPSILON);
ck("nextAfter", 2, nextAfter(-1.0, 0.0), -before1);
ck("nextAfter", 3, nextAfter(-1.0, -2.0), -1 - Number.EPSILON);
ck("nextAfter", 4, nextAfter(0.0, 1.0), 5e-324);
ck("nextAfter", 5, nextAfter(-0.0, -1.0), -5e-324);
ck("nextAfter", 6, nextAfter(5e-324, -1.0), 0.0);

console.log(`TypeScript edge-cases: ${passed}/${total} ${passed === total ? "PASS" : "FAIL"}`);
if (passed !== total) { throw new Error("edge-case tests failed"); }
