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
 * the bracket lags behind, unless the residual drops fast.
 *
 * @param f       The function to find the root of
 * @param x1      Left boundary of the interval
 * @param x2      Right boundary of the interval
 * @param y       Target value (finds x where f(x) = y)
 * @param xtol    Tolerance for x: absolute for |x| < 1 and relative above it (default: 1e-14)
 * @param ytol    Tolerance for f(x): absolute for |y| < 1 and relative to y above it (default: 0)
 * @param maxiter Maximum number of iterations (default: 200)
 * @returns The root, or NaN if there is no sign change, an end of the interval is not
 *          finite, f returns NaN, or the tolerance is not reached within maxiter iterations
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
    if (!(Number.isFinite(x1) && Number.isFinite(x2))) {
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
    for (let i = 0; i < maxiter; i++) {
        let x = safeMidpoint(xa, xb);
        if (isAB) {
            const xs = rationalStep(xa, ya, xb, yb, xa0, ya0, xb0, yb0, weight);
            if (isInside(xs, xa, xb)) {
                x = xs;
            } // Otherwise, the step has overflowed or underflowed: keep the midpoint
        }
        const eps = xtol * Math.max(Math.abs(x), 1);
        const width = Math.abs(xa - xb);
        if (width <= eps) {
            return x;
        }
        const closing = Math.min(Math.abs(x - xa), Math.abs(x - xb)) <= 0.5 * eps;
        if (closing) {
            [x, threshold] = closingStep(x, xa, ya, xb, xa0, ya0, eps, threshold);
            if (x === xa || x === xb) {
                break; // There are no numbers left inside the bracket
            }
        }
        const y3 = f(x) - y;
        const ay3 = Math.abs(y3);
        if (!(ay3 > epsy)) { // Exit on y-convergence or NaN with a single branch on the hot path
            return ay3 <= epsy ? x : NaN;
        }
        const switching = !isAB && isNearLinear(ya, yb, y3, margin);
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
            threshold = Math.min(width, Number.MAX_VALUE);
        } else if (isAB) {
            // Return to bisection if the bracket lags behind, unless the residual drops 42
            // times for up to 7 steps, or 4 times for up to 3 steps. A closing step that lags
            // behind always returns. Each return makes the next switch stricter.
            if (Math.abs(xb - xa) <= threshold) {
                slowSteps = fastSteps = 0;
            } else {
                // The smaller residual of the bracket before this step. Its ends are now a and b0.
                const yMin = Math.min(Math.abs(ya), Math.abs(yb0));
                if (closing ||
                    !(42 * ay3 < yMin && ++fastSteps <= 7 ||
                       4 * ay3 < yMin && ++slowSteps <= 3)) {
                    isAB = false;
                    weight = 1;
                    margin *= 0.5;
                    slowSteps = fastSteps = 0;
                }
            }
            threshold *= 0.5;
        }
    }
    // Out of iterations, or of numbers inside the bracket. The tolerance is out of reach,
    // unless the end that is larger in size meets it.
    const x = Math.abs(xa) > Math.abs(xb) ? xa : xb;
    return Math.abs(xa - xb) <= xtol * Math.max(Math.abs(x), 1) ? x : NaN;
}
