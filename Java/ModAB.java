import java.util.function.DoubleUnaryOperator;

/**
 * The rational modified Anderson-Bjorck (RModAB) bracketing root finder.
 * <p>
 * This is the Java form of the reference implementation in C#/Root/Solvers/RModAB.cs. The
 * helpers hold the numerics and the overflow/NaN safeguards. In all of them, (xb, yb) is the
 * point evaluated last, (xa, ya) is the opposite end of the bracket, and (xa0, ya0), (xb0, yb0)
 * are the points dropped last beyond a and b. A side that has none yet takes it at infinity.
 */
public class ModAB {

    /** Returns true only when both values have the same non-zero sign. False for NaN. */
    public static boolean sameSign(double x, double y) {
        return (x < 0.0 && y < 0.0) || (x > 0.0 && y > 0.0);
    }

    /** Midpoint without first forming x1 + x2, which can overflow. */
    public static double safeMidpoint(double x1, double x2) {
        return 0.5 * x1 + 0.5 * x2;
    }

    /**
     * Checks if x is within the bracket, ends included. The order of a and b does not matter.
     * False for NaN.
     */
    public static boolean isInside(double x, double xa, double xb) {
        return xa < xb ? xa <= x && x <= xb
                       : xb <= x && x <= xa;
    }

    /**
     * Compares the midpoint value y3 with that of the chord. The more symmetric the bracket,
     * the larger the allowed deviation. Infinite values fail the test.
     */
    public static boolean isNearLinear(double y1, double y2, double y3, double margin) {
        double dy = y2 - y1;
        double ym = 0.5 * (y1 + y2);
        double r = 1.0 - Math.abs(ym / dy);
        double k = margin * r * r;
        return Double.isFinite(dy) &&
               Math.abs(ym - y3) < k * Math.abs(ym) + k * Math.abs(y3);
    }

    /**
     * Checks if c*(x - r)^m, with any m > 0, can pass through the ends of the bracket and its
     * midpoint y3. Then, the end on the side of y3 exceeds both y3 and the opposite end.
     */
    public static boolean canBePower(double y1, double y2, double y3) {
        return y3 > 0.0 ? y1 + y2 > 0.0 && (y1 > y3 || y2 > y3)
                        : y1 + y2 < 0.0 && (y1 < y3 || y2 < y3);
    }

    /** sign(y)*|y/scale|^p for y != 0. The result is never 0, so it keeps its sign. */
    static double signedPower(double y, double p, double logScale) {
        double t = Math.exp(p * (Math.log(Math.abs(y)) - logScale));
        return Math.copySign(t < Double.MIN_VALUE ? Double.MIN_VALUE : t, y);
    }

    /** The opposite of signedPower, with p = 1/power */
    static double inversePower(double y, double p, double logScale) {
        double t = Math.exp(p * Math.log(Math.abs(y)) + logScale);
        return Math.copySign(t < Double.MIN_VALUE ? Double.MIN_VALUE : t, y);
    }

    /**
     * An odd exponent within 10 % of m, or a multiple of 1/2, if m is that close to it. Otherwise 0.
     * A smooth function that changes its sign has an odd m, and its inverse an odd 1/m.
     */
    static double snapExponent(double m, double error, double margin) {
        double odd = 2.0 * Math.rint(0.5 * (m - 1.0)) + 1.0;
        if (Math.abs(m - odd) <= 0.1 * margin * odd)
            return odd;

        double halves = Math.rint(2.0 * m);
        return Math.abs(2.0 * m - halves) <= (error + 2e-3) * halves ? 0.5 * halves : 0.0;
    }

    /** Exponents above this belong to jumps, or to functions like a logarithm */
    static final double MAX_EXPONENT = 12.0;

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
    static double fitSteepExponent(double p, double q, double c) {
        if (!(p > 1.0 && q > 0.0 && c > 1.0 && Double.isFinite(p) && Double.isFinite(q) && Double.isFinite(c)))
            return Double.NaN;

        // The left side L(h) cannot reach c. These bounds need no logarithms and reject most steps
        // at kinks and jumps.
        if (q >= p) {
            if (c >= 1.0 + p / q) // L(h) < 1 + (p/q)^h <= 1 + p/q
                return Double.NaN;
        } else if (p < 2.0) {
            double p2 = p * p, p4 = p2 * p2;
            if (p4 * p4 * p4 < c) // L(h) <= p^h <= p^MAX_EXPONENT
                return Double.NaN;
        }
        double a, b, s, v, t; // t = exp(-b*h)
        if (q > 1.0) {
            a = Math.log(p / q); b = Math.log(q); s = c - 1.0; v = c; t = 1.0 / q;
        } else {
            a = Math.log(p); b = -Math.log(q); s = c; v = c - 1.0; t = q;
        }
        double h = 1.0;
        for (int i = 0; i < 8; ++i) {
            double u = v * t;
            double w = s + u;
            if (!Double.isFinite(w))
                return Double.NaN;

            double d = a + b * (u / w); // F'
            if (d <= 0.0) // Beyond the maximum
                return Double.NaN;

            double g = Math.log(w) - a * h; // -F
            if (i == 0 && g <= 0.0) // m > 1
                return Double.NaN;

            double k = b * b * (u / w) * (s / w); // -F''
            double d2 = d * d;
            if (d2 == 0.0)
                return Double.NaN;

            // The step of Halley's method, at most twice that of Newton's. The next h is at most 4*h.
            double n = d2 - 0.5 * g * k, nMin = 0.5 * d2;
            double dh = g * d / (n > nMin ? n : nMin);
            double h4 = 4.0 * h;
            h += dh;
            if (h4 < h)
                h = h4;

            if (!(h >= 1.0 && h <= MAX_EXPONENT)) // Also for NaN
                return Double.NaN;

            if (Math.abs(dh) < 0.02 * h) // The stop is heuristic
                return h;

            t = Math.exp(-b * h);
        }
        return Double.NaN;
    }

    /**
     * Checks if the root is steep, f(x) ~ c*(x - r)^m with m &lt; 1, by fitting this model to the
     * interpolation steps: to both ends of the bracket before the step, a and b0, and the point b
     * inside.
     */
    static final class SteepRootDetector {
        static final int MAX_FITS = 12;
        int fits = 0; // Fits made. At the limit, they stop.
        double p, q; // The first step that looks steep. It is fitted only if the next one is.
        double c; // Its ratio of distances and then that of the last such step. 0 if there is none.
        double h; // The last exponent fitted, 0 if none was tried, or -1 if the fits failed

        void reset() {
            c = h = 0.0;
        }

        /**
         * Called after an interpolation step that is slow, although the bracket does not lag
         * behind. Returns the exponent 1/m > 1 that makes the function linear at the root, or 1 if
         * it is not certain: the exponents of two such steps must agree within 5 % (less after each
         * return to bisection).
         */
        double power(double xa, double ya, double xb, double yb, double xb0, double yb0, double margin) {
            if (fits >= MAX_FITS)
                return 1.0;

            double c = (xb0 - xa) / (xb - xa);
            if (!((yb0 - ya) / (yb - ya) < 0.97 * c)) { // f does not grow less than linearly from b to b0
                reset();
                return 1.0;
            }
            double p = yb0 / yb, q = -ya / yb;
            double power = 1.0;
            if (this.c != 0.0) { // Not the first such step. Fast and closing steps between them are skipped.
                ++fits;
                double h = fitSteepExponent(p, q, c);
                if (!Double.isNaN(h)) {
                    if (this.h == 0.0)
                        this.h = fitSteepExponent(this.p, this.q, this.c);

                    double error = Math.abs(h - this.h);
                    this.h = h;
                    if (error <= 0.05 * margin * h) {
                        power = snapExponent(h, error / h, margin);
                        // An exponent that repeats within 0.1 % is not rounded by more than 0.2 %
                        if (power == 0.0 || (error < 0.001 * h && Math.abs(power - h) > 0.002 * h))
                            power = h;
                    }
                } else if (this.h == 0.0) {
                    this.h = -1.0; // The next step has no exponent to agree with, so the first one is never fitted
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
     * The product h*ln(p) depends only on r = ln(q)/ln(p), so a rational function of r
     * replaces the iterations. Its error is below 0.12 % for r &lt;= 0.98. For larger r, the root is
     * within 3.5 % of the half width from the midpoint. The error grows there, but the result
     * remains positive and finite.
     */
    public static double fitExponent(double lnp, double lnq) {
        double r = lnq / lnp;
        return (1.09811 + r * (-1.562382 + r * (0.553924 + r * (-0.09719 + r * 0.03509)))) /
               (lnp * (1.0 + r * (-1.752531 + r * (0.849116 + r * (-0.141262 + r * 0.050565)))));
    }

    /**
     * Makes the exponent from fitExponent more exact, with one step of Halley's method for
     * ln(2 + q^h) - h*ln(p) = 0. The step is limited to 10 times that of Newton's method.
     */
    public static double refineExponent(double lnp, double lnq, double h) {
        double qh = Math.exp(lnq * h);
        double t = 2.0 + qh;
        double g = Math.log(t) - lnp * h;
        double d = lnp * t - lnq * qh; // The first derivative times -t
        double d2 = d * d;
        double k = g * lnq * lnq * qh; // From the second derivative
        return h + g * t * d / (d2 - Math.min(k, 0.9 * d2));
    }

    /**
     * Checks if the root is flat, f(x) ~ c*(x - r)^m, by fitting this model to the bisection
     * steps: to both ends of the bracket and its midpoint. This needs no other evaluations of f.
     * It finds a steep root too, if the bisection steps get to it first.
     */
    private static final class FlatRootDetector {
        int steps = 0; // Steps in a row that look flat
        private int unsettled = 0; // Steps with exponents that did not settle. At the limit, the fits stop.
        private double y1, y2, y3; // The first step in the row: both ends and the midpoint
        private double h1, h2; // Exponents fitted to the last two steps

        /**
         * Called for each step that looks flat, from the ends a and b to y. The end dropped by the
         * previous step is b0. Returns the exponent 1/m that makes the function linear at the root,
         * or 1 if it is not certain: the last three exponents must settle within 5 % (less after
         * each return to bisection). Those of a function like x^3 - c, which looks flat only from
         * far away, drift.
         */
        double power(double ya, double yb, double yb0, double y, double margin) {
            if (++steps == 1) {
                y1 = ya; y2 = yb; y3 = y;
            }
            if (steps < 3 || unsettled >= 12)
                return 1.0;

            boolean isA = (ya < 0.0) == (y < 0.0);
            double p = (isA ? ya : yb) / y; // The end on the same side as the midpoint
            double q = -(isA ? yb : ya) / y; // The opposite end
            if (!(p > q && q > 0.0 && p > 1.0 && Double.isFinite(p))) // Out of range
                return 1.0;

            if (steps == 3) {
                h1 = 0.0; // Fitted only if the next two agree
                h2 = fitExponent(Math.log(yb0 / yb), Math.log(-ya / yb));
            }
            double lnp = Math.log(p), lnq = Math.log(q);
            double h = fitExponent(lnp, lnq);
            double limit = 0.05 * margin * h;
            double d2 = Math.abs(h - h2);
            if (h1 == 0.0 && d2 <= limit) {
                boolean is1 = (y1 < 0.0) == (y3 < 0.0);
                h1 = fitExponent(Math.log((is1 ? y1 : y2) / y3), Math.log(-(is1 ? y2 : y1) / y3));
            }
            double d1 = Math.abs(h2 - h1);
            h1 = h2; h2 = h;
            // For a pure power, both differences are just errors of the fit
            if (!(d2 <= limit && d2 <= d1 + 3e-3 * h)) { // Not settled. Also for NaN, if the ratios overflow.
                ++unsettled;
                return 1.0;
            }
            if (!(h > 0.0 && h <= MAX_EXPONENT))
                return 1.0;

            // After each return to bisection, m must be closer to an odd number. If it is neither
            // odd, nor a multiple of 1/2, as for x*|x|, it needs a more exact fit.
            boolean isSteep = h > 1.0;
            double estimate = isSteep ? h : 1.0 / h;
            double m = snapExponent(estimate, d2 / h, margin);
            if (m == 0.0) {
                double refined = refineExponent(lnp, lnq, h);
                return refined > 0.0 && refined <= MAX_EXPONENT ? refined : 1.0;
            }
            double power = isSteep ? m : 1.0 / m;
            // Three exponents that agree within 0.3 % are not rounded by more than 1 %, as for
            // sign(x)*|x|^3.2. Closer ones may only be biased, as at a root with different
            // constants on its two sides.
            if ((d1 > d2 ? d1 : d2) < 0.003 * h && Math.abs(m - estimate) > 0.01 * m) {
                double refined = refineExponent(lnp, lnq, h);
                if (refined > 0.0 && refined <= MAX_EXPONENT && Math.abs(refined - power) > 0.01 * power)
                    power = refined;
            }
            return power;
        }
    }

    /**
     * The secant step w*fb/(fa - fb), when fa - fb or fb/(fa - fb) is out of the normal range.
     * An infinite ordinate gives NaN. In the first two cases, 1/(fa - fb) is 0 or infinite and
     * the ratio in rationalStep is NaN, so the plain secant is used.
     */
    private static double scaledSecantStep(double w, double fa, double fb) {
        double k = 1.0 / (fa - fb);
        if (k == 0.0) // fa - fb is infinite: halve the ordinates
            return Double.isInfinite(fa) ? Double.NaN : w * (0.5 * fb / (0.5 * fa - 0.5 * fb));

        if (!Double.isFinite(k)) // fa - fb is subnormal
            return w * (fb / (fa - fb));

        double t = w * k; // fb * k has underflowed: multiply by the width first
        return Double.isFinite(t) ? t * fb : w * (fb * k);
    }

    /**
     * The step in units of the secant step, for the scaled ordinates and distances in
     * rationalStep. It is apart only for speed: HotSpot does not inline a hot method above 325
     * bytes of bytecode.
     */
    private static double stepRatio(double ga, double gb, double ga0, double gb0, double u, double v) {
        double ca = ga0 * u * (1.0 + v);
        double cb = gb0 * v * (1.0 + u);
        double dga = ga - ga0;
        return -(cb * dga * (1.0 + v) + ca * (ga - gb0)) /
                (cb * (gb * dga * v + ga0) +
                 ca * (ga * (gb0 - gb) * u + gb0));
    }

    /**
     * Root of f(x) = (x - r)/(p*x^2 + q*x + s) through a, b (with the weight of a) and the
     * dropped points a0, b0. A point at infinity turns it into the 3-point model with p = 0.
     * Distances are relative to the bracket width and ordinates to fa - fb, so the scale does
     * not matter. The result can be NaN, or outside the bracket.
     */
    public static double rationalStep(double xa, double ya, double xb, double yb, double xa0, double ya0,
                                      double xb0, double yb0, double weight) {
        double fa = ya * weight;
        double fb = yb;
        if (Math.abs(fa) < Math.abs(fb)) { // Measure from the end with the smaller ordinate
            double t = xa; xa = xb; xb = t;
            t = ya; ya = yb; yb = t;
            t = xa0; xa0 = xb0; xb0 = t;
            t = ya0; ya0 = yb0; yb0 = t;
            t = fa; fa = fb; fb = t;
        }
        double w = xa - xb;
        double k = 1.0 / (fa - fb);
        double gb = fb * k; // Within [-1/2, 0)
        double step = w * gb; // The secant step. It cannot overflow.
        if (!(gb > -1.0 && gb < -Double.MIN_NORMAL)) // fa - fb or fb * k is out of range
            step = scaledSecantStep(w, fa, fb);

        double u = w / (xb - xb0);
        double v = w / (xa0 - xa); // 0 for a point at infinity
        double dy = ya - yb;
        double db = dy - (yb - yb0) * u;
        double da = (ya0 - ya) * v - dy;
        // The curvature does not change sign: da and db have the same sign
        if (u == 0.0 || v == 0.0 || sameSign(da, db)) {
            double s = stepRatio(fa * k, gb, ya0 * k, yb0 * k, u, v);
            if (Double.isFinite(s))
                step *= s < 0.3 ? 0.3 : s > 1.7 ? 1.7 : s;
        }
        return xb - step;
    }

    /**
     * Closing step: x falls within eps/2 of an end of the bracket. Step inside from that end,
     * to get to the other side of the root. At b, the step is eps/2. Returns the new x and
     * threshold. x is an end of the bracket if there are no numbers inside.
     */
    public static double[] closingStep(double x, double xa, double ya, double xb,
                                       double xa0, double ya0, double eps, double threshold) {
        double h = 0.5 * eps;
        double dx = xa - xb;
        if (Math.abs(x - xa) <= h) {
            // At the retained end a, it is the step of the secant through a and the point dropped
            // beyond it, if that is longer and ends at least eps/2 before b. Otherwise only a step
            // that falls on a itself is moved.
            double u = Math.abs(xa - xa0) * (Math.abs(ya) / (Math.abs(ya0) - Math.abs(ya)));
            boolean isLonger = u > h && u < Math.abs(dx) - h;
            if (!isLonger && x != xa)
                return new double[] { x, threshold };

            x = xa - Math.copySign(isLonger ? u : h, dx);
            threshold = Math.min(threshold, eps); // If a is just flat: bisect
        } else {
            x = xb + Math.copySign(h, dx);
        }
        if (x == xa) // eps/2 is lost to rounding: take the next number inside
            x = Math.nextAfter(x, xb);
        else if (x == xb)
            x = Math.nextAfter(x, xa);
        return new double[] { x, threshold };
    }

    /**
     * Finds the root of f(x) = y within [x1, x2], using the rational version of the modified
     * Anderson-Bjorck method (RModAB):
     * <p>
     * Ganchovski, N.; Smith, O.; Rackauckas, C.; Tomov, L.; Traykov, A.
     * Improvements to the Modified Anderson-Bjorck (modAB) Root-Finding Algorithm.
     * Algorithms 2026, 19, 332. https://doi.org/10.3390/a19050332
     * <p>
     * f(x) must be continuous and sign(f(x1) - y) != sign(f(x2) - y).
     * <p>
     * The method starts with bisection and switches to interpolation when the function is close
     * to linear within the bracket (isNearLinear). An interpolation step is the root of a
     * rational model through four points (rationalStep). When a is retained, its ordinate gets
     * an Anderson-Bjorck weight. A step too close to an end of the bracket is moved inside
     * (closingStep). The method returns to bisection when the bracket lags behind, unless the
     * residual drops fast. At a flat (multiple) or a steep root, f ~ c*(x - r)^m with m > 1 or
     * m &lt; 1, it finds m and solves for sign(f)*|f|^(1/m), which has a simple root there.
     *
     * @param f       The function to find the root of
     * @param x1      Left boundary of the interval
     * @param x2      Right boundary of the interval
     * @param y       Target value (finds x where f(x) = y)
     * @param xtol    Tolerance for x: absolute for |x| &lt; 1 and relative above it (default 1e-14)
     * @param ytol    Tolerance for f(x): absolute for |y| &lt; 1 and relative to y above it (default 0.0)
     * @param maxiter Maximum number of iterations (default 200)
     * @return The root, or NaN if there is no sign change, an end of the interval or y is not finite,
     *         f returns NaN, or the tolerance is not reached within maxiter iterations
     */
    public static double modABRoot(DoubleUnaryOperator f, double x1, double x2,
                                   double y, double xtol, double ytol, int maxiter) {
        if (!(Double.isFinite(x1) && Double.isFinite(x2) && Double.isFinite(y)))
            return Double.NaN;

        double epsy = ytol * Math.max(Math.abs(y), 1.0);
        // The bracket: b is the point evaluated last and a is the opposite end
        double xa = x2 < x1 ? x2 : x1;
        double xb = x2 < x1 ? x1 : x2;
        double ya = f.applyAsDouble(xa) - y;
        if (Math.abs(ya) <= epsy)
            return xa;

        double yb = f.applyAsDouble(xb) - y;
        if (Math.abs(yb) <= epsy)
            return xb;

        // NaN has no usable sign, and sameSign is false for it, so it must be rejected separately
        if (Double.isNaN(ya) || Double.isNaN(yb) || sameSign(ya, yb))
            return Double.NaN; // No sign change - no root guaranteed

        // The points dropped last beyond a and b. A side that has none yet takes it at infinity.
        double xa0 = Double.NEGATIVE_INFINITY, ya0 = ya;
        double xb0 = Double.POSITIVE_INFINITY, yb0 = yb;
        boolean isAB = false;
        double weight = 1.0; // Anderson-Bjorck weight of a. The latest point b is never scaled.
        double margin = 1.0; // Reduces the deviation allowed by the switching test: halved on each return to bisection
        double threshold = 0.0; // Bracket width that bisection would have reached, times 4
        int slowSteps = 0; // Steps in a row that lag behind, with the residual dropping 4 times
        int fastSteps = 0; // The same, dropping 42 times
        double power = 1.0; // Exponent 1/m of the ordinates. Less than 1 while solving for a flat root and more for a steep one.
        double logScale = 0.0; // Large exponents need scaling of the ordinates, against overflow
        FlatRootDetector flatRoot = new FlatRootDetector(); // Finds this exponent from the bisection steps in a row
        SteepRootDetector steepRoot = null; // The same for m < 1, from the slow interpolation steps. Created when first needed.
        for (int i = 0; i < maxiter; i++) {
            double x = safeMidpoint(xa, xb);
            if (isAB) {
                double xs = rationalStep(xa, ya, xb, yb, xa0, ya0, xb0, yb0, weight);
                if (isInside(xs, xa, xb))
                    x = xs;
                // Otherwise, the step has overflowed or underflowed: keep the midpoint
            }
            double eps = xtol * Math.max(Math.abs(x), 1.0);
            double width = Math.abs(xa - xb);
            if (width <= eps)
                return x;

            double h = 0.5 * eps;
            boolean closing = Math.abs(x - xa) <= h || Math.abs(x - xb) <= h;
            if (closing) {
                double[] c = closingStep(x, xa, ya, xb, xa0, ya0, eps, threshold);
                x = c[0];
                threshold = c[1];
                if (x == xa || x == xb) // There are no numbers left inside the bracket
                    break;
            }
            double y3 = f.applyAsDouble(x) - y;
            double ay3 = Math.abs(y3);
            if (!(ay3 > epsy)) // Exit on y-convergence or NaN with a single branch on the hot path
                return ay3 <= epsy ? x : Double.NaN;

            boolean switching = false;
            if (isAB) {
                if (power != 1.0) {
                    y3 = signedPower(y3, power, logScale);
                    ay3 = Math.abs(y3);
                }
            } else if (isNearLinear(ya, yb, y3, margin)) {
                switching = true;
            } else if (canBePower(ya, yb, y3)) {
                power = flatRoot.power(ya, yb, yb0, y3, margin);
                switching = power != 1.0;
            } else {
                flatRoot.steps = 0;
            }
            if ((yb < 0.0) == (y3 < 0.0)) { // The same sign: neither of them is zero or NaN
                if (isAB) { // a is retained once more: Anderson-Bjorck
                    double m = 1.0 - y3 / yb;
                    weight *= m > 0.0 ? m : 0.5;
                }
                xb0 = xb; yb0 = yb;
            } else {
                xa0 = xb0; ya0 = yb0;
                xb0 = xa; yb0 = ya;
                xa = xb; ya = yb;
                weight = 1.0;
            }
            xb = x; yb = y3;
            if (switching) {
                isAB = true;
                flatRoot.steps = 0;
                threshold = Math.min(width, Double.MAX_VALUE);
            } else if (isAB) {
                // The smaller residual of the bracket before this step. Its ends are now a and b0.
                double aya = Math.abs(ya), ayb0 = Math.abs(yb0);
                double yMin = aya < ayb0 ? aya : ayb0; // Faster than Math.min
                boolean isLagging = !(Math.abs(xb - xa) <= threshold);
                // At a steep root, the steps are slow, but the bracket does not lag behind. A lagging
                // step is not checked: a switch there would renew the limits below and weaken the
                // worst case.
                if (power == 1.0 && 6.0 * ay3 > yMin && !closing && !isLagging) {
                    if (steepRoot == null)
                        steepRoot = new SteepRootDetector();

                    power = steepRoot.power(xa, ya, xb, yb, xb0, yb0, margin);
                    switching = power > 1.0;
                }
                if (switching) {
                    weight = 1.0;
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
                    boolean isWrongPower = power != 1.0 && (power < 1.0 ? 2.0 : 8.0) * ay3 > yMin;
                    if (!isLagging && !isWrongPower) {
                        slowSteps = fastSteps = 0;
                    } else if (closing || isWrongPower ||
                               !(42.0 * ay3 < yMin && ++fastSteps <= 7 ||
                                  4.0 * ay3 < yMin && ++slowSteps <= 3)) {
                        isAB = power > 1.0 && isWrongPower && !closing && !isLagging;
                        weight = 1.0;
                        margin *= 0.5;
                        slowSteps = fastSteps = 0;
                        if (steepRoot != null)
                            steepRoot.reset();

                        if (power != 1.0) { // Restore the ordinates
                            double m = 1.0 / power;
                            ya = inversePower(ya, m, logScale); ya0 = inversePower(ya0, m, logScale);
                            yb = inversePower(yb, m, logScale); yb0 = inversePower(yb0, m, logScale);
                            power = 1.0;
                        }
                    }
                    threshold *= 0.5;
                }
            }
            if (switching && power != 1.0) { // Transform the ordinates
                logScale = power > 1.0 ? Math.log(Math.max(Math.abs(ya), Math.abs(yb))) : 0.0;
                ya = signedPower(ya, power, logScale); ya0 = signedPower(ya0, power, logScale);
                yb = signedPower(yb, power, logScale); yb0 = signedPower(yb0, power, logScale);
            }
        }
        // Out of iterations, or of numbers inside the bracket. The tolerance is out of reach,
        // unless the end that is larger in size meets it.
        double x = Math.abs(xa) > Math.abs(xb) ? xa : xb;
        return Math.abs(xa - xb) <= xtol * Math.max(Math.abs(x), 1.0) ? x : Double.NaN;
    }

    /**
     * Overloaded method with default parameters.
     */
    public static double modABRoot(DoubleUnaryOperator f, double x1, double x2, double y) {
        return modABRoot(f, x1, x2, y, 1e-14, 0.0, 200);
    }

    /**
     * Overloaded method for finding zero (y=0) with default parameters.
     */
    public static double modABRoot(DoubleUnaryOperator f, double x1, double x2) {
        return modABRoot(f, x1, x2, 0, 1e-14, 0.0, 200);
    }
}
