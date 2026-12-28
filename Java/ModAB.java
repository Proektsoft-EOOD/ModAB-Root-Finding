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
     * residual drops fast.
     *
     * @param f       The function to find the root of
     * @param x1      Left boundary of the interval
     * @param x2      Right boundary of the interval
     * @param y       Target value (finds x where f(x) = y)
     * @param xtol    Tolerance for x: absolute for |x| &lt; 1 and relative above it (default 1e-14)
     * @param ytol    Tolerance for f(x): absolute for |y| &lt; 1 and relative to y above it (default 0.0)
     * @param maxiter Maximum number of iterations (default 200)
     * @return The root, or NaN if there is no sign change, an end of the interval is not finite,
     *         f returns NaN, or the tolerance is not reached within maxiter iterations
     */
    public static double modABRoot(DoubleUnaryOperator f, double x1, double x2,
                                   double y, double xtol, double ytol, int maxiter) {
        if (!(Double.isFinite(x1) && Double.isFinite(x2)))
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

            boolean closing = Math.min(Math.abs(x - xa), Math.abs(x - xb)) <= 0.5 * eps;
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

            boolean switching = !isAB && isNearLinear(ya, yb, y3, margin);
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
                threshold = Math.min(width, Double.MAX_VALUE);
            } else if (isAB) {
                // Return to bisection if the bracket lags behind, unless the residual drops 42
                // times for up to 7 steps, or 4 times for up to 3 steps. A closing step that lags
                // behind always returns. Each return makes the next switch stricter.
                if (Math.abs(xb - xa) <= threshold) {
                    slowSteps = fastSteps = 0;
                } else {
                    // The smaller residual of the bracket before this step. Its ends are now a and b0.
                    double yMin = Math.min(Math.abs(ya), Math.abs(yb0));
                    if (closing ||
                        !(42.0 * ay3 < yMin && ++fastSteps <= 7 ||
                           4.0 * ay3 < yMin && ++slowSteps <= 3)) {
                        isAB = false;
                        weight = 1.0;
                        margin *= 0.5;
                        slowSteps = fastSteps = 0;
                    }
                }
                threshold *= 0.5;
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
