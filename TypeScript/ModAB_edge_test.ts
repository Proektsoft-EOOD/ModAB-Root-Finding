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
    modABRoot, sameSign, safeMidpoint, isInside, isNearLinear, rationalStep, closingStep, nextAfter,
    canBePower, fitExponent, refineExponent, signedPower, inversePower, snapExponent,
    fitSteepExponent, SteepRootDetector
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

function ckEvals(name: string, f: (x: number) => number, a: number, b: number, want: number, budget: number, y = 0.0): void {
    for (const [x1, x2] of [[a, b], [b, a]]) {
        let count = 0;
        ckNear(name, modABRoot((x) => { count++; return f(x); }, x1, x2, y), want, 2e-14);
        check(count <= budget, `${name}: ${count} evaluations`);
    }
}

/** sign(x)*|x|^m */
function spow(x: number, m: number): number {
    return Math.sign(x) * Math.abs(x) ** m;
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
// The same if the ratio overflows
ck("infinite ratio", 0, rationalStep(0.0, -1e-219, 1.0, 1e90, -5e4, -1e-275, 200.0, 1e107, 1.0),
   secant(0.0, -1e-219, 1.0, 1e90, 1.0));

// --- canBePower ---
ck("canBePower", 0, canBePower(-1.0, 27.0, 1.0), true); // Flat
ck("canBePower", 1, canBePower(-27.0, 1.0, -1.0), true);
ck("canBePower", 2, canBePower(-1.0, 3.0, 1.0), true); // Linear
ck("canBePower", 3, canBePower(-1.0, 1.5, 1.0), true); // Steep
ck("canBePower", 4, canBePower(-1.5, 1.0, -1.0), true);
ck("canBePower", 5, canBePower(-1.0, 27.0, -1.0), false); // The root is not on the side of y3
ck("canBePower", 6, canBePower(-27.0, 1.0, 1.0), false);
ck("canBePower", 7, canBePower(-1.0, 2.0, 3.0), false); // y3 exceeds the end on its side
ck("canBePower", 8, canBePower(-2.0, 1.0, -3.0), false);
ck("canBePower", 9, canBePower(-Infinity, Infinity, 1.0), false);

// --- fitExponent and refineExponent ---
ckNear("fitExponent, m = 3", fitExponent(Math.log(64.0), Math.log(8.0)), 1.0 / 3.0, 5e-4);
ckNear("fitExponent, m = 10", fitExponent(Math.log(1048576.0), Math.log(1024.0)), 0.1, 2e-4);
ck("fitExponent", 0, fitExponent(Math.log(1e300), Math.log(1e-300)) > 0.0, true);
// f = x^3 in [d - 2, d], with p and q relative to the midpoint
let err1 = 0.0, err2 = 0.0, hMin = 1.0;
for (let i = 1; i < 990; ++i) {
    const d = 0.001 * i, p = (1.0 + 1.0 / d) ** 3, q = (1.0 / d - 1.0) ** 3;
    const lnp = Math.log(p), lnq = Math.log(q);
    const h1 = fitExponent(lnp, lnq), h2 = refineExponent(lnp, lnq, h1);
    hMin = Math.min(hMin, h1, h2);
    if (i >= 35) {
        err1 = Math.max(err1, Math.abs(3.0 * h1 - 1.0));
        err2 = Math.max(err2, Math.abs(3.0 * h2 - 1.0));
    }
}
ckNear("fitExponent, error", err1, 0.0, 1.5e-3);
ckNear("refineExponent, error", err2, 0.0, 1e-5);
ck("fitExponent", 1, hMin > 0.2, true);

// --- signedPower and inversePower ---
ckNear("signedPower 0", signedPower(-8.0, 1.0 / 3.0, 0.0), -2.0, 1e-14);
ckNear("signedPower 1", signedPower(8.0, 3.0, Math.log(4.0)), 8.0, 1e-13); // (8/4)^3
ck("signedPower", 2, signedPower(1e-300, 12.0, 0.0), Number.MIN_VALUE); // Not 0: the sign is kept
ck("signedPower", 3, signedPower(-1e-300, 12.0, 0.0), -Number.MIN_VALUE);
ck("signedPower", 4, signedPower(-Infinity, 3.0, 0.0), -Infinity);
ck("signedPower", 5, signedPower(-1e200, 3.0, 0.0), -Infinity);
ckNear("inversePower 0", inversePower(-8.0, 1.0 / 3.0, Math.log(4.0)), -8.0, 1e-13); // 8^(1/3)*4
ckNear("inversePower 1", inversePower(signedPower(1e300, 5.0, Math.log(2e300)), 0.2, Math.log(2e300)) / 1e300,
       1.0, 1e-13);
ck("inversePower", 2, inversePower(-1e-300, 12.0, 0.0), -Number.MIN_VALUE);

// --- snapExponent ---
ck("snapExponent", 0, snapExponent(3.2, 0.0, 1.0), 3.0); // Within 10 % of an odd number
ck("snapExponent", 1, snapExponent(3.2, 0.0, 0.5), 0.0); // Stricter margin
ck("snapExponent", 2, snapExponent(2.0, 0.0, 1.0), 2.0); // Multiples of 1/2
ck("snapExponent", 3, snapExponent(2.501, 0.0, 1.0), 2.5);
ck("snapExponent", 4, snapExponent(2.3, 0.0, 1.0), 0.0);
ck("snapExponent", 5, snapExponent(2.3, 0.1, 1.0), 2.5); // A larger error of the fit allows more

// --- fitSteepExponent ---
// f = sign(x)*|x|^(1/3) at a = -1, b = 0.5, b0 = 2, and at a = -2, b = 0.5, b0 = 1, where q > p
ckNear("fitSteepExponent 0", fitSteepExponent(Math.cbrt(4.0), Math.cbrt(2.0), 2.0), 3.0, 6e-3);
ckNear("fitSteepExponent 1", fitSteepExponent(Math.cbrt(2.0), Math.cbrt(4.0), 1.2), 3.0, 6e-2);
ckNear("fitSteepExponent 2", fitSteepExponent(4.0 ** 0.1, 2.0 ** 0.1, 2.0), 10.0, 2e-2);
ck("fitSteepExponent", 3, fitSteepExponent(64.0, 8.0, 2.0), NaN); // m = 3: a flat root
ck("fitSteepExponent", 4, fitSteepExponent(4.0, 2.0, 2.0), NaN); // m = 1
ck("fitSteepExponent", 5, fitSteepExponent(4.0 ** 0.05, 2.0 ** 0.05, 2.0), NaN); // 1/m = 20
ck("fitSteepExponent", 6, fitSteepExponent(0.5, 2.0, 2.0), NaN); // Out of range
ck("fitSteepExponent", 7, fitSteepExponent(2.0, -1.0, 2.0), NaN);
ck("fitSteepExponent", 8, fitSteepExponent(2.0, 1.0, 1.0), NaN);
ck("fitSteepExponent", 9, fitSteepExponent(Infinity, 2.0, 2.0), NaN);
ck("fitSteepExponent", 10, fitSteepExponent(2.0, Infinity, 2.0), NaN);
ck("fitSteepExponent", 11, fitSteepExponent(NaN, 2.0, 2.0), NaN);
ck("fitSteepExponent", 12, fitSteepExponent(1e300, 1e-300, 2.0), NaN); // Both powers underflow
// The error for m from 0.1 to 0.9, the root at 0, a = -1, and all b and b0 = 2*b, where p > q
let steepErr = 0.0;
for (let j = 1; j < 10; ++j) {
    for (let i = 1; i < 100; ++i) {
        const m = 0.1 * j, xb = 1.01 + 0.1 * i;
        const hs = fitSteepExponent(2.0 ** m, (1.0 / xb) ** m, (2.0 * xb + 1.0) / (xb + 1.0));
        steepErr = Math.max(steepErr, Number.isNaN(hs) ? 1.0 : Math.abs(m * hs - 1.0));
    }
}
ckNear("fitSteepExponent 13", steepErr, 0.0, 2e-3);

// Steps without an exponent are found before any logarithm: those at a jump, with p > q or not
ck("fitSteepExponent", 14, fitSteepExponent(1.001, 1.0005, 1.9), NaN);
ck("fitSteepExponent", 15, fitSteepExponent(1.001, 1.5, 2.5), NaN);
// A step of a power function with m >= 0.1 and p > q always has one, wherever a, b and b0 are
let rejected = 0;
for (let j = 1; j < 10; ++j) {
    for (let i = 1; i < 100; ++i) {
        for (let k = 1; k < 100; ++k) {
            const m = 0.1 * j, xb = 0.1 * i, xb0 = xb * (1.0 + 0.1 * k);
            const p = (xb0 / xb) ** m, q = (1.0 / xb) ** m;
            if (p > q && !(Math.abs(m * fitSteepExponent(p, q, (xb0 + 1.0) / (xb + 1.0)) - 1.0) < 1e-3)) {
                ++rejected;
            }
        }
    }
}
ck("fitSteepExponent", 16, rejected, 0);

// --- SteepRootDetector ---
// Two steps in a row that fit the cube root: the first one is only stored
const steep = new SteepRootDetector();
ck("steepRootPower", 0, steep.power(-1.0, -1.0, 0.5, Math.cbrt(0.5), 2.0, Math.cbrt(2.0), 1.0), 1.0);
ck("steepRootPower", 1, steep.power(-1.0, -1.0, 0.25, Math.cbrt(0.25), 0.5, Math.cbrt(0.5), 1.0), 3.0);
// A step that does not look steep starts over
ck("steepRootPower", 2, steep.power(-1.0, -1.0, 0.25, 0.25, 0.5, 0.5, 1.0), 1.0);
ck("steepRootPower", 3, steep.c, 0.0);
ck("steepRootPower", 4, steep.power(-1.0, -1.0, 0.5, Math.cbrt(0.5), 2.0, Math.cbrt(2.0), 1.0), 1.0);
// An exponent that is neither odd, nor a multiple of 1/2, is used as fitted: m = 0.44
steep.reset();
steep.power(-1.0, -1.0, 0.5, 0.5 ** 0.44, 2.0, 2.0 ** 0.44, 1.0);
ckNear("steepRootPower 5", steep.power(-1.0, -1.0, 0.25, 0.25 ** 0.44, 0.5, 0.5 ** 0.44, 1.0), 1.0 / 0.44, 2e-2);
// A fit that fails is not paired with the step before it, which is then not fitted at all
steep.reset();
steep.power(-1.0, -1.0, 0.5, Math.cbrt(0.5), 2.0, Math.cbrt(2.0), 1.0);
ck("steepRootPower", 7, steep.power(0.0, -1.0005, 1.0, 1.0, 1.9, 1.001, 1.0), 1.0);
ck("steepRootPower", 8, steep.h, -1.0);
ck("steepRootPower", 9, steep.power(-1.0, -1.0, 0.5, Math.cbrt(0.5), 2.0, Math.cbrt(2.0), 1.0), 1.0);
ck("steepRootPower", 10, steep.power(-1.0, -1.0, 0.25, Math.cbrt(0.25), 0.5, Math.cbrt(0.5), 1.0), 3.0);
// An exponent that repeats within 0.1 % is not rounded to an odd number more than 0.2 % away: m = 1/3.2
steep.reset();
steep.power(-1.0, -1.0, 0.5, 0.5 ** 0.3125, 2.0, 2.0 ** 0.3125, 1.0);
ckNear("steepRootPower 11", steep.power(-1.0, -1.0, 0.25, 0.25 ** 0.3125, 0.5, 0.5 ** 0.3125, 1.0), 3.2, 4e-3);
// The fits stop at the limit
steep.fits = 12;
ck("steepRootPower", 6, steep.power(-1.0, -1.0, 0.25, Math.cbrt(0.25), 0.5, Math.cbrt(0.5), 1.0), 1.0);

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
// An infinite y makes the tolerance for f(x) infinite too, so any point would pass for a root
ck("infinite y", 0, modABRoot((x) => x * x * x, 0.0, 3.0, Infinity, 1e-14, 1e-3, 200), NaN);
ck("infinite y", 1, modABRoot((x) => x * x * x, 0.0, 3.0, -Infinity, 1e-14, 1e-3, 200), NaN);
ckNear("tolerance for y", modABRoot((x) => x * x * x, 0.0, 3.0, 8.0, 0.0, 1e-3, 200), 2.0, 8e-3 / 12.0 * 1.01);

// --- flat roots, f ~ c*(x - r)^m. Bisection alone takes about 50 evaluations for these. ---
ckEvals("flat m=3", (x) => (x - 0.3) ** 3 * Math.exp(x), -1.0, 2.0, 0.3, 15);
ckEvals("flat m=9", (x) => -((x - 0.3) ** 9) * Math.exp(x), -1.0, 2.0, 0.3, 15);
ckEvals("flat m=2", (x) => (x - 0.3) * Math.abs(x - 0.3), -1.0, 2.0, 0.3, 12);
ckEvals("flat m=2.5", (x) => Math.sign(x - 0.3) * Math.abs(x - 0.3) ** 2.5 * Math.exp(x), -1.0, 2.0, 0.3, 20);
// Rounding these powers to 3 and 1/3 would leave a curved function
ckEvals("flat m=3.2", (x) => Math.sign(x - 0.3) * Math.abs(x - 0.3) ** 3.2, -1.0, 2.0, 0.3, 10);
ckEvals("steep m=1/3.2", (x) => Math.sign(x - 0.3) * Math.abs(x - 0.3) ** 0.3125, -1.0, 2.0, 0.3, 10);
// These look like a pure power from far away, but the root is simple
ckEvals("flat from far", (x) => x * x * x - 0.001, -10.0, 10.0, 0.1, 20);
ckEvals("nearly flat", (x) => (x - 0.3) ** 3 + 1e-3 * (x - 0.3), -11.0, 9.0, 0.3, 20);
// Infinite residuals far from the root, and subnormal ones
ckEvals("flat huge", (x) => (1e110 * (x - 0.3)) ** 3, -1.0, 2.0, 0.3, 35);
ck("flat, subnormal", 0, Number.isFinite(modABRoot((x) => 1e-318 * (x - 0.3) ** 3, -1.0, 2.0, 0.0)), true);

// --- steep roots, f(x) - y ~ c*(x - r)^m with m < 1. Without this step, they take 30 to 50 evaluations ---
for (const m of [0.2, 1.0 / 3.0, 0.5, 0.7]) {
    for (const sign of [1.0, -1.0]) {
        ckEvals(`steep m=${m}`, (x) => sign * spow(x - 0.3, m) * Math.exp(x), -1.0, 2.0, 0.3, 20);
    }
}
// The ordinates are scaled, so their powers do not overflow or underflow
ckEvals("steep tiny", (x) => 1e-300 * Math.cbrt(x - 0.3), -1.0, 2.0, 0.3, 20);
ckEvals("steep huge", (x) => 1e300 * Math.cbrt(x - 0.3), -1.0, 2.0, 0.3, 20);
// These look steep from far away, but the root is simple
ckEvals("steep from far", (x) => { const t = 1e4 * (x - 0.3); return Math.log(t + Math.sqrt(t * t + 1.0)); }, -1.0, 2.0, 0.3, 25);
ckEvals("nearly steep", (x) => (x - 0.3) / Math.sqrt(Math.abs(x - 0.3) + 1e-3), -1.0, 2.0, 0.3, 25);
// A nonzero y: the root of f(x) = y is steep, not that of f
ckEvals("steep, nonzero y", (x) => 1.0 + Math.cbrt(x - 0.3), -1.0, 2.0, 0.3, 20, 1.0);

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
