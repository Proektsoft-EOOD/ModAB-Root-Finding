/*
 * The rational modified Anderson-Bjorck (RModAB) bracketing root finder.
 *
 * This is the TypeScript form of the reference implementation in
 * C#/Root/Solvers/RModAB.cs. The helpers hold the numerics and the overflow/NaN
 * safeguards. In all of them, (xb, yb) is the point evaluated last, (xa, ya) is
 * the opposite end of the bracket, and (xa0, ya0), (xb0, yb0) are the points
 * dropped last beyond a and b. A side that has none yet takes it at infinity.
 */

const MIN_NORMAL = 2 ** -1022;
const float64 = new Float64Array(1);
const bits = new BigInt64Array(float64.buffer);

/** Returns true only when both values have the same non-zero sign. False for NaN. */
export function sameSign(x: number, y: number): boolean {
    return (x < 0 && y < 0) || (x > 0 && y > 0);
}

/** Midpoint without first forming x1 + x2, which can overflow. */
export function safeMidpoint(x1: number, x2: number): number {
    return 0.5 * x1 + 0.5 * x2;
}

/**
 * Checks if x is within the bracket, ends included. The order of a and b does
 * not matter. False for NaN.
 */
export function isInside(x: number, xa: number, xb: number): boolean {
    return xa < xb ? xa <= x && x <= xb
                   : xb <= x && x <= xa;
}

/** The next number after x in the direction of y. Both are finite and x != y. */
export function nextAfter(x: number, y: number): number {
    if (x === 0) {
        return y > 0 ? Number.MIN_VALUE : -Number.MIN_VALUE;
    }
    float64[0] = x;
    bits[0] += BigInt((y > x) === (x > 0) ? 1 : -1);
    return float64[0];
}

/**
 * Compares the midpoint value y3 with that of the chord. The more symmetric the
 * bracket, the larger the allowed deviation. Infinite values fail the test.
 */
export function isNearLinear(y1: number, y2: number, y3: number, margin: number): boolean {
    const dy = y2 - y1;
    const ym = 0.5 * (y1 + y2);
    const r = 1 - Math.abs(ym / dy);
    const k = margin * r * r;
    return Number.isFinite(dy) &&
           Math.abs(ym - y3) < k * Math.abs(ym) + k * Math.abs(y3);
}

/**
 * Checks if c*(x - r)^m, with any m > 0, can pass through the ends of the bracket and its
 * midpoint y3. Then, the end on the side of y3 exceeds both y3 and the opposite end.
 */
export function canBePower(y1: number, y2: number, y3: number): boolean {
    return y3 > 0 ? y1 + y2 > 0 && (y1 > y3 || y2 > y3)
                  : y1 + y2 < 0 && (y1 < y3 || y2 < y3);
}

/** sign(y)*|y/scale|^p for y != 0. The result is never 0, so it keeps its sign. */
export function signedPower(y: number, p: number, logScale: number): number {
    const t = Math.exp(p * (Math.log(Math.abs(y)) - logScale));
    return (y < 0 ? -1 : 1) * (t < Number.MIN_VALUE ? Number.MIN_VALUE : t);
}

/** The opposite of signedPower, with p = 1/power */
export function inversePower(y: number, p: number, logScale: number): number {
    const t = Math.exp(p * Math.log(Math.abs(y)) + logScale);
    return (y < 0 ? -1 : 1) * (t < Number.MIN_VALUE ? Number.MIN_VALUE : t);
}

/**
 * An odd exponent within 10 % of m, or a multiple of 1/2, if m is that close to it. Otherwise 0.
 * A smooth function that changes its sign has an odd m, and its inverse an odd 1/m.
 */
export function snapExponent(m: number, error: number, margin: number): number {
    const odd = 2 * Math.round(0.5 * (m - 1)) + 1;
    if (Math.abs(m - odd) <= 0.1 * margin * odd) {
        return odd;
    }
    const halves = Math.round(2 * m);
    return Math.abs(2 * m - halves) <= (error + 2e-3) * halves ? 0.5 * halves : 0;
}

/** Exponents above this belong to jumps, or to functions like a logarithm */
const MAX_EXPONENT = 12;

/**
 * Fits h = 1/m > 1 to (p^h + q^h)/(1 + q^h) = c: the power function then passes through both
 * ends of the bracket and the point b between them. p and q are the ordinates at the ends on
 * the side of b and on the opposite one, relative to that of b, and c is the width of the
 * bracket relative to the distance from b to the opposite end. NaN if no such h up to
 * MAX_EXPONENT is found.
 * The equation is solved as p^h = c + (c - 1)*q^h, divided by q^h if q > 1. Its residual
 * F(h) = a*h - ln(s + v*exp(-b*h)) is concave, and the exponential is at most 1 and known at
 * h = 1. The first crossing, on the rising branch, is found by Halley's method.
 * The result is an estimate, and the detector uses it only if two steps agree. If q > p, there
 * are two such h or none. A near miss at the maximum of F may also give a result.
 */
export function fitSteepExponent(p: number, q: number, c: number): number {
    if (!(p > 1 && q > 0 && c > 1 && Number.isFinite(p) && Number.isFinite(q) && Number.isFinite(c))) {
        return NaN;
    }
    // The left side L(h) cannot reach c. These bounds need no logarithms and reject most steps
    // at kinks and jumps.
    if (q >= p) {
        if (c >= 1 + p / q) { // L(h) < 1 + (p/q)^h <= 1 + p/q
            return NaN;
        }
    } else if (p < 2) {
        const p2 = p * p, p4 = p2 * p2;
        if (p4 * p4 * p4 < c) { // L(h) <= p^h <= p^MAX_EXPONENT
            return NaN;
        }
    }
    let a: number, b: number, s: number, v: number, t: number; // t = exp(-b*h)
    if (q > 1) {
        a = Math.log(p / q); b = Math.log(q); s = c - 1; v = c; t = 1 / q;
    } else {
        a = Math.log(p); b = -Math.log(q); s = c; v = c - 1; t = q;
    }
    let h = 1;
    for (let i = 0; i < 8; ++i) {
        const u = v * t;
        const w = s + u;
        if (!Number.isFinite(w)) {
            return NaN;
        }
        const d = a + b * (u / w); // F'
        if (d <= 0) { // Beyond the maximum
            return NaN;
        }
        const g = Math.log(w) - a * h; // -F
        if (i === 0 && g <= 0) { // m > 1
            return NaN;
        }
        const k = b * b * (u / w) * (s / w); // -F''
        const d2 = d * d;
        if (d2 === 0) {
            return NaN;
        }
        // The step of Halley's method, at most twice that of Newton's. The next h is at most 4*h.
        const n = d2 - 0.5 * g * k, nMin = 0.5 * d2;
        const dh = g * d / (n > nMin ? n : nMin);
        const h4 = 4 * h;
        h += dh;
        if (h4 < h) {
            h = h4;
        }
        if (!(h >= 1 && h <= MAX_EXPONENT)) { // Also for NaN
            return NaN;
        }
        if (Math.abs(dh) < 0.02 * h) { // The stop is heuristic
            return h;
        }
        t = Math.exp(-b * h);
    }
    return NaN;
}

/**
 * Checks if the root is steep, f(x) ~ c*(x - r)^m with m < 1, by fitting this model to the
 * interpolation steps: to both ends of the bracket before the step, a and b0, and the point b
 * inside.
 */
export class SteepRootDetector {
    static readonly MAX_FITS = 12;
    fits = 0; // Fits made. At the limit, they stop.
    p = 0; // The first step that looks steep. It is fitted only if the next one is.
    q = 0;
    c = 0; // Its ratio of distances and then that of the last such step. 0 if there is none.
    h = 0; // The last exponent fitted, 0 if none was tried, or -1 if the fits failed

    reset(): void {
        this.c = this.h = 0;
    }

    /**
     * Called after an interpolation step that is slow, although the bracket does not lag
     * behind. Returns the exponent 1/m > 1 that makes the function linear at the root, or 1 if
     * it is not certain: the exponents of two such steps must agree within 5 % (less after each
     * return to bisection).
     */
    power(xa: number, ya: number, xb: number, yb: number, xb0: number, yb0: number, margin: number): number {
        if (this.fits >= SteepRootDetector.MAX_FITS) {
            return 1;
        }
        const c = (xb0 - xa) / (xb - xa);
        if (!((yb0 - ya) / (yb - ya) < 0.97 * c)) { // f does not grow less than linearly from b to b0
            this.reset();
            return 1;
        }
        const p = yb0 / yb, q = -ya / yb;
        let power = 1;
        if (this.c !== 0) { // Not the first such step. Fast and closing steps between them are skipped.
            ++this.fits;
            const h = fitSteepExponent(p, q, c);
            if (!Number.isNaN(h)) {
                if (this.h === 0) {
                    this.h = fitSteepExponent(this.p, this.q, this.c);
                }
                const error = Math.abs(h - this.h);
                this.h = h;
                if (error <= 0.05 * margin * h) {
                    power = snapExponent(h, error / h, margin);
                    // An exponent that repeats within 0.1 % is not rounded by more than 0.2 %
                    if (power === 0 || (error < 0.001 * h && Math.abs(power - h) > 0.002 * h)) {
                        power = h;
                    }
                }
            } else if (this.h === 0) {
                this.h = -1; // The next step has no exponent to agree with, so the first one is never fitted
            }
        } else {
            this.p = p; this.q = q;
        }
        this.c = c;
        return power;
    }
}

/**
 * Solves p^h - q^h = 2 for h = 1/m, which places the root of the power function in the
 * bracket. It takes the logarithms of p and q.
 * The product h*ln(p) depends only on r = ln(q)/ln(p), so a rational function
 * of r replaces the iterations. Its error is below 0.12 % for r <= 0.98. For larger r,
 * the root is within 3.5 % of the half width from the midpoint. The error grows there,
 * but the result remains positive and finite.
 */
export function fitExponent(lnp: number, lnq: number): number {
    const r = lnq / lnp;
    return (1.09811 + r * (-1.562382 + r * (0.553924 + r * (-0.09719 + r * 0.03509)))) /
        (lnp * (1 + r * (-1.752531 + r * (0.849116 + r * (-0.141262 + r * 0.050565)))));
}

/**
 * Makes the exponent from fitExponent more exact, with one step of Halley's method for
 * ln(2 + q^h) - h*ln(p) = 0. The step is limited to 10 times that of Newton's method.
 */
export function refineExponent(lnp: number, lnq: number, h: number): number {
    const qh = Math.exp(lnq * h);
    const t = 2 + qh;
    const g = Math.log(t) - lnp * h;
    const d = lnp * t - lnq * qh; // The first derivative times -t
    const d2 = d * d;
    const k = g * lnq * lnq * qh; // From the second derivative
    return h + g * t * d / (d2 - Math.min(k, 0.9 * d2));
}

/**
 * Checks if the root is flat, f(x) ~ c*(x - r)^m, by fitting this model to the bisection
 * steps: to both ends of the bracket and its midpoint. This needs no other evaluations of f.
 * It finds a steep root too, if the bisection steps get to it first.
 */
class FlatRootDetector {
    steps = 0; // Steps in a row that look flat
    private unsettled = 0; // Steps with exponents that did not settle. At the limit, the fits stop.
    private y1 = 0; // The first step in the row: both ends and the midpoint
    private y2 = 0;
    private y3 = 0;
    private h1 = 0; // Exponents fitted to the last two steps
    private h2 = 0;

    /**
     * Called for each step that looks flat, from the ends a and b to y. The end dropped by the
     * previous step is b0. Returns the exponent 1/m that makes the function linear at the root,
     * or 1 if it is not certain: the last three exponents must settle within 5 % (less after each
     * return to bisection). Those of a function like x^3 - c, which looks flat only from far
     * away, drift.
     */
    power(ya: number, yb: number, yb0: number, y: number, margin: number): number {
        if (++this.steps === 1) {
            this.y1 = ya; this.y2 = yb; this.y3 = y;
        }
        if (this.steps < 3 || this.unsettled >= 12) {
            return 1;
        }
        const isA = (ya < 0) === (y < 0);
        const p = (isA ? ya : yb) / y; // The end on the same side as the midpoint
        const q = -(isA ? yb : ya) / y; // The opposite end
        if (!(p > q && q > 0 && p > 1 && Number.isFinite(p))) { // Out of range
            return 1;
        }
        if (this.steps === 3) {
            this.h1 = 0; // Fitted only if the next two agree
            this.h2 = fitExponent(Math.log(yb0 / yb), Math.log(-ya / yb));
        }
        const lnp = Math.log(p), lnq = Math.log(q);
        const h = fitExponent(lnp, lnq);
        const limit = 0.05 * margin * h;
        const d2 = Math.abs(h - this.h2);
        if (this.h1 === 0 && d2 <= limit) {
            const is1 = (this.y1 < 0) === (this.y3 < 0);
            this.h1 = fitExponent(Math.log((is1 ? this.y1 : this.y2) / this.y3),
                Math.log(-(is1 ? this.y2 : this.y1) / this.y3));
        }
        const d1 = Math.abs(this.h2 - this.h1);
        this.h1 = this.h2;
        this.h2 = h;
        // For a pure power, both differences are just errors of the fit
        if (!(d2 <= limit && d2 <= d1 + 3e-3 * h)) { // Not settled. Also for NaN, if the ratios overflow.
            ++this.unsettled;
            return 1;
        }
        if (!(h > 0 && h <= MAX_EXPONENT)) {
            return 1;
        }
        // After each return to bisection, m must be closer to an odd number. If it is neither
        // odd, nor a multiple of 1/2, as for x*|x|, it needs a more exact fit.
        const isSteep = h > 1;
        const estimate = isSteep ? h : 1 / h;
        const m = snapExponent(estimate, d2 / h, margin);
        if (m === 0) {
            const refined = refineExponent(lnp, lnq, h);
            return refined > 0 && refined <= MAX_EXPONENT ? refined : 1;
        }
        let power = isSteep ? m : 1 / m;
        // Three exponents that agree within 0.3 % are not rounded by more than 1 %, as for
        // sign(x)*|x|^3.2. Closer ones may only be biased, as at a root with different
        // constants on its two sides.
        if ((d1 > d2 ? d1 : d2) < 0.003 * h && Math.abs(m - estimate) > 0.01 * m) {
            const refined = refineExponent(lnp, lnq, h);
            if (refined > 0 && refined <= MAX_EXPONENT && Math.abs(refined - power) > 0.01 * power) {
                power = refined;
            }
        }
        return power;
    }
}

/**
 * The secant step w*fb/(fa - fb), when fa - fb or fb/(fa - fb) is out of the normal
 * range. An infinite ordinate gives NaN. In the first two cases, 1/(fa - fb) is 0 or
 * infinite and the ratio in rationalStep is NaN, so the plain secant is used.
 */
function scaledSecantStep(w: number, fa: number, fb: number): number {
    const k = 1 / (fa - fb);
    if (k === 0) { // fa - fb is infinite: halve the ordinates
        return Math.abs(fa) === Infinity ? NaN : w * (0.5 * fb / (0.5 * fa - 0.5 * fb));
    }
    if (!Number.isFinite(k)) { // fa - fb is subnormal
        return w * (fb / (fa - fb));
    }
    const t = w * k; // fb * k has underflowed: multiply by the width first
    return Number.isFinite(t) ? t * fb : w * (fb * k);
}

/**
 * Root of f(x) = (x - r)/(p*x^2 + q*x + s) through a, b (with the weight of a) and
 * the dropped points a0, b0. A point at infinity turns it into the 3-point model
 * with p = 0. Distances are relative to the bracket width and ordinates to
 * fa - fb, so the scale does not matter. The result can be NaN, or outside the
 * bracket.
 *
 * V8 inlines functions of up to 460 bytes of bytecode, and this one has 459. Above the
 * limit, the solver is 20 % slower, so the rare cases are in scaledSecantStep.
 */
export function rationalStep(
    xa: number, ya: number, xb: number, yb: number,
    xa0: number, ya0: number, xb0: number, yb0: number, weight: number
): number {
    let fa = ya * weight;
    let fb = yb;
    if (Math.abs(fa) < Math.abs(fb)) { // Measure from the end with the smaller ordinate
        let t = xa; xa = xb; xb = t;
        t = ya; ya = yb; yb = t;
        t = xa0; xa0 = xb0; xb0 = t;
        t = ya0; ya0 = yb0; yb0 = t;
        t = fa; fa = fb; fb = t;
    }
    const w = xa - xb;
    const k = 1 / (fa - fb);
    const gb = fb * k; // Within [-1/2, 0)
    let step = w * gb; // The secant step. It cannot overflow.
    if (!(gb > -1 && gb < -MIN_NORMAL)) { // fa - fb or fb * k is out of range
        step = scaledSecantStep(w, fa, fb);
    }
    const u = w / (xb - xb0);
    const v = w / (xa0 - xa); // 0 for a point at infinity
    const dy = ya - yb;
    const db = dy - (yb - yb0) * u;
    const da = (ya0 - ya) * v - dy;
    // The curvature does not change sign: da and db have the same sign
    if (u === 0 || v === 0 || sameSign(da, db)) {
        const ga = fa * k;
        const ga0 = ya0 * k;
        const gb0 = yb0 * k;
        const ca = ga0 * u * (1 + v);
        const cb = gb0 * v * (1 + u);
        const dga = ga - ga0;
        // The step in units of the secant step
        const s = -(cb * dga * (1 + v) + ca * (ga - gb0)) /
                   (cb * (gb * dga * v + ga0) +
                    ca * (ga * (gb0 - gb) * u + gb0));
        if (Number.isFinite(s)) {
            step *= s < 0.3 ? 0.3 : s > 1.7 ? 1.7 : s;
        }
    }
    return xb - step;
}

/**
 * Closing step: x falls within eps/2 of an end of the bracket. Step inside from
 * that end, to get to the other side of the root. At b, the step is eps/2.
 * Returns the new x and threshold. x is an end of the bracket if there are no
 * numbers inside.
 */
export function closingStep(
    x: number, xa: number, ya: number, xb: number,
    xa0: number, ya0: number, eps: number, threshold: number
): [number, number] {
    const h = 0.5 * eps;
    const dx = xa - xb;
    if (Math.abs(x - xa) <= h) {
        // At the retained end a, it is the step of the secant through a and the
        // point dropped beyond it, if that is longer and ends at least eps/2 before
        // b. Otherwise only a step that falls on a itself is moved.
        const u = Math.abs(xa - xa0) * (Math.abs(ya) / (Math.abs(ya0) - Math.abs(ya)));
        const isLonger = u > h && u < Math.abs(dx) - h;
        if (!isLonger && x !== xa) {
            return [x, threshold];
        }
        const step = isLonger ? u : h;
        x = dx < 0 ? xa + step : xa - step;
        threshold = Math.min(threshold, eps); // If a is just flat: bisect
    } else {
        x = dx < 0 ? xb - h : xb + h;
    }
    if (x === xa) { // eps/2 is lost to rounding: take the next number inside
        x = nextAfter(xa, xb);
    } else if (x === xb) {
        x = nextAfter(xb, xa);
    }
    return [x, threshold];
}

/**
 * Finds the root of f(x) = y within the interval [x1, x2], using the rational
 * version of the modified Anderson-Bjorck method (RModAB):
 *
 *     Ganchovski, N.; Smith, O.; Rackauckas, C.; Tomov, L.; Traykov, A.
 *     Improvements to the Modified Anderson-Bjorck (modAB) Root-Finding Algorithm.
 *     Algorithms 2026, 19, 332. https://doi.org/10.3390/a19050332
 *
 * f(x) must be continuous and sign(f(x1) - y) !== sign(f(x2) - y).
 *
 * The method starts with bisection and switches to interpolation when the function
 * is close to linear within the bracket (isNearLinear). An interpolation step is
 * the root of a rational model through four points (rationalStep). When a is
 * retained, its ordinate gets an Anderson-Bjorck weight. A step too close to an end
 * of the bracket is moved inside (closingStep). The method returns to bisection when
 * the bracket lags behind, unless the residual drops fast. At a flat (multiple) or a steep
 * root, f ~ c*(x - r)^m with m > 1 or m < 1, it finds m and solves for sign(f)*|f|^(1/m),
 * which has a simple root there.
 *
 * @param f       The function to find the root of
 * @param x1      Left boundary of the interval
 * @param x2      Right boundary of the interval
 * @param y       Target value (finds x where f(x) = y)
 * @param xtol    Tolerance for x: absolute for |x| < 1 and relative above it (default: 1e-14)
 * @param ytol    Tolerance for f(x): absolute for |y| < 1 and relative to y above it (default: 0)
 * @param maxiter Maximum number of iterations (default: 200)
 * @returns The root, or NaN if there is no sign change, an end of the interval or y is
 *          not finite, f returns NaN, or the tolerance is not reached within maxiter iterations
 */
export function modABRoot(
    f: (x: number) => number,
    x1: number,
    x2: number,
    y: number,
    xtol: number = 1e-14,
    ytol: number = 0.0,
    maxiter: number = 200
): number {
    if (!(Number.isFinite(x1) && Number.isFinite(x2) && Number.isFinite(y))) {
        return NaN;
    }
    const epsy = ytol * Math.max(Math.abs(y), 1);
    // The bracket: b is the point evaluated last and a is the opposite end
    let xa = x2 < x1 ? x2 : x1;
    let xb = x2 < x1 ? x1 : x2;
    let ya = f(xa) - y;
    if (Math.abs(ya) <= epsy) {
        return xa;
    }
    let yb = f(xb) - y;
    if (Math.abs(yb) <= epsy) {
        return xb;
    }
    // NaN has no usable sign, and sameSign is false for it, so it must be rejected separately
    if (Number.isNaN(ya) || Number.isNaN(yb) || sameSign(ya, yb)) {
        return NaN; // No sign change - no root guaranteed
    }
    // The points dropped last beyond a and b. A side that has none yet takes it at infinity.
    let xa0 = -Infinity, ya0 = ya;
    let xb0 = Infinity, yb0 = yb;
    let isAB = false;
    let weight = 1; // Anderson-Bjorck weight of a. The latest point b is never scaled.
    let margin = 1; // Reduces the deviation allowed by the switching test: halved on each return to bisection
    let threshold = 0; // Bracket width that bisection would have reached, times 4
    let slowSteps = 0; // Steps in a row that lag behind, with the residual dropping 4 times
    let fastSteps = 0; // The same, dropping 42 times
    let power = 1; // Exponent 1/m of the ordinates. Less than 1 while solving for a flat root and more for a steep one.
    let logScale = 0; // Large exponents need scaling of the ordinates, against overflow
    const flatRoot = new FlatRootDetector(); // Finds this exponent from the bisection steps in a row
    let steepRoot: SteepRootDetector | null = null; // The same for m < 1, from the slow interpolation steps. Created when first needed.
    for (let i = 0; i < maxiter; i++) {
        let x = safeMidpoint(xa, xb);
        if (isAB) {
            const xs = rationalStep(xa, ya, xb, yb, xa0, ya0, xb0, yb0, weight);
            if (isInside(xs, xa, xb)) {
                x = xs;
            } // Otherwise, the step has overflowed or underflowed: keep the midpoint
        }
        // Plain comparisons are faster in V8 than Math.min and Math.max
        const ax = Math.abs(x);
        const eps = xtol * (ax > 1 ? ax : 1);
        const width = Math.abs(xa - xb);
        if (width <= eps) {
            return x;
        }
        const h = 0.5 * eps;
        const closing = Math.abs(x - xa) <= h || Math.abs(x - xb) <= h;
        if (closing) {
            [x, threshold] = closingStep(x, xa, ya, xb, xa0, ya0, eps, threshold);
            if (x === xa || x === xb) {
                break; // There are no numbers left inside the bracket
            }
        }
        let y3 = f(x) - y;
        let ay3 = Math.abs(y3);
        if (!(ay3 > epsy)) { // Exit on y-convergence or NaN with a single branch on the hot path
            return ay3 <= epsy ? x : NaN;
        }
        let switching = false;
        if (isAB) {
            if (power !== 1) {
                y3 = signedPower(y3, power, logScale);
                ay3 = Math.abs(y3);
            }
        } else if (isNearLinear(ya, yb, y3, margin)) {
            switching = true;
        } else if (canBePower(ya, yb, y3)) {
            power = flatRoot.power(ya, yb, yb0, y3, margin);
            switching = power !== 1;
        } else {
            flatRoot.steps = 0;
        }
        if ((yb < 0) === (y3 < 0)) { // The same sign: neither of them is zero or NaN
            if (isAB) { // a is retained once more: Anderson-Bjorck
                const m = 1 - y3 / yb;
                weight *= m > 0 ? m : 0.5;
            }
            xb0 = xb; yb0 = yb;
        } else {
            xa0 = xb0; ya0 = yb0;
            xb0 = xa; yb0 = ya;
            xa = xb; ya = yb;
            weight = 1;
        }
        xb = x; yb = y3;
        if (switching) {
            isAB = true;
            flatRoot.steps = 0;
            threshold = Math.min(width, Number.MAX_VALUE);
        } else if (isAB) {
            // The smaller residual of the bracket before this step. Its ends are now a and b0.
            const aya = Math.abs(ya), ayb0 = Math.abs(yb0);
            const yMin = aya < ayb0 ? aya : ayb0;
            const isLagging = !(Math.abs(xb - xa) <= threshold);
            // At a steep root, the steps are slow, but the bracket does not lag behind. A lagging
            // step is not checked: a switch there would renew the limits below and weaken the
            // worst case.
            if (power === 1 && 6 * ay3 > yMin && !closing && !isLagging) {
                if (steepRoot === null) {
                    steepRoot = new SteepRootDetector();
                }
                power = steepRoot.power(xa, ya, xb, yb, xb0, yb0, margin);
                switching = power > 1;
            }
            if (switching) {
                weight = 1;
                slowSteps = fastSteps = 0;
                threshold = 0.5 * Math.abs(xb0 - xa);
            } else {
                // Return to bisection if the bracket lags behind, unless the residual drops 42
                // times for up to 7 steps, or 4 times for up to 3 steps. A closing step that lags
                // behind always returns. Each return makes the next switch stricter.
                // The limits apply to the transformed residuals at a flat root. The true ones
                // drop m times faster in digits, so they would let the bracket lag for too long.
                // The power is wrong if the residual does not even halve at a flat root, or drop
                // 8 times at a steep one. In the second case, the interpolation goes on without
                // it, unless the bracket lags behind.
                const isWrongPower = power !== 1 && (power < 1 ? 2 : 8) * ay3 > yMin;
                if (!isLagging && !isWrongPower) {
                    slowSteps = fastSteps = 0;
                } else if (closing || isWrongPower ||
                           !(42 * ay3 < yMin && ++fastSteps <= 7 ||
                              4 * ay3 < yMin && ++slowSteps <= 3)) {
                    isAB = power > 1 && isWrongPower && !closing && !isLagging;
                    weight = 1;
                    margin *= 0.5;
                    slowSteps = fastSteps = 0;
                    if (steepRoot !== null) {
                        steepRoot.reset();
                    }
                    if (power !== 1) { // Restore the ordinates
                        const m = 1 / power;
                        ya = inversePower(ya, m, logScale); ya0 = inversePower(ya0, m, logScale);
                        yb = inversePower(yb, m, logScale); yb0 = inversePower(yb0, m, logScale);
                        power = 1;
                    }
                }
                threshold *= 0.5;
            }
        }
        if (switching && power !== 1) { // Transform the ordinates
            logScale = power > 1 ? Math.log(Math.max(Math.abs(ya), Math.abs(yb))) : 0;
            ya = signedPower(ya, power, logScale); ya0 = signedPower(ya0, power, logScale);
            yb = signedPower(yb, power, logScale); yb0 = signedPower(yb0, power, logScale);
        }
    }
    // Out of iterations, or of numbers inside the bracket. The tolerance is out of reach,
    // unless the end that is larger in size meets it.
    const x = Math.abs(xa) > Math.abs(xb) ? xa : xb;
    return Math.abs(xa - xb) <= xtol * Math.max(Math.abs(x), 1) ? x : NaN;
}
