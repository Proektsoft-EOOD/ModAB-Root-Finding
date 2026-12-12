import java.util.function.DoubleUnaryOperator;
/*
* Finds the root of "F(x) = 0" within the interval [x1, x2]
* with the specified precisions - absolute: aTol and relative: rTol,
* using an improved version of the modified Anderson Bjork's method:
*     Ganchovski, N.; Smith, O.; Rackauckas, C.; Tomov, L.; Traykov, A.
*     Improvements to the Modified Anderson-Bjorck (modAB) Root-Finding Algorithm.
*     Algorithms 2026, 19, 332. https://doi.org/10.3390/a19050332
* Additional fixes proposed by L. Tomov are applied in this version:
*     1. The secant point is clamped to the interval [x1, x2] before the X-convergence exit
*     2. The original function values y1 and y2 (without A&B corrections)
*        are stored for later use in bisection fallback
 */
public class ModAB {

    // -----------------------------------------------------------------------
    // Shared safeguards
    //
    // These helpers carry the overflow/NaN postconditions that the bracketing
    // solver relies on. They are the Java form of the reference implementation
    // in C#/Root/Node.cs and C#/Root/Solvers/{Solver,RModAB}.cs, so a change
    // to the numerics belongs in one place rather than inline in the solver.
    // -----------------------------------------------------------------------

    /**
     * Returns true only when both values have the same non-zero sign.
     * <p>
     * Comparisons with NaN are false, so a caller must reject NaN before using
     * this predicate to update a bracket.
     */
    public static boolean sameSign(double x, double y) {
        return (x < 0.0 && y < 0.0) || (x > 0.0 && y > 0.0);
    }

    /**
     * Midpoint without first forming x1 + x2, which can overflow for finite
     * endpoints of the same sign. For finite ordered endpoints the result lies
     * in the closed bracket, so callers need no extra clamp.
     */
    public static double safeMidpoint(double x1, double x2) {
        return 0.5 * x1 + 0.5 * x2;
    }

    /**
     * Safeguarded false-position/secant point for an ordered bracket [x1, x2].
     * <p>
     * The textbook formula {@code (x1*y2 - x2*y1) / (y2 - y1)} may overflow
     * although the mathematical intersection is finite. With opposite-sign
     * ordinates, writing a = |y1| and b = |y2| gives the equivalent convex
     * combination
     * <pre>
     *     x = (b/(a+b))*x1 + (a/(a+b))*x2,
     * </pre>
     * whose weights lie in [0, 1] and sum to 1. This helper owns the complete
     * postcondition every caller needs: the returned point is finite and lies
     * in [x1, x2]. Where the secant geometry cannot deliver that, the safe
     * midpoint is returned instead.
     */
    public static double safeSecant(double x1, double y1, double x2, double y2) {
        double a = Math.abs(y1);
        double b = Math.abs(y2);
        double den = a + b;

        // One test on the denominator covers every unusable case: a NaN
        // ordinate propagates into it, two zero ordinates make it zero, and an
        // infinite ordinate or an overflowing sum makes it infinite. A zero
        // magnitude does NOT indicate a root here, because the ordinates may be
        // Anderson-Bjorck auxiliary values, so bisection is the safe and
        // mathematically neutral fallback.
        if (!(den > 0.0)) {
            return safeMidpoint(x1, x2);
        }

        if (Double.isInfinite(den)) {
            // An infinite ordinate carries no usable slope. Otherwise a + b
            // merely overflowed, and halving both restores it without changing
            // the ratio that defines the weights.
            if (Double.isInfinite(a) || Double.isInfinite(b)) {
                return safeMidpoint(x1, x2);
            }
            a *= 0.5;
            b *= 0.5;
            den = a + b;
        }

        double x = (b / den) * x1 + (a / den) * x2;

        // In exact arithmetic the convex combination is strictly inside the
        // bracket; the projection only corrects a possible last-ulp excursion.
        return x < x1 ? x1 : (x > x2 ? x2 : x);
    }

    /** The Anderson-Bjorck contraction factor for the ordinate that did not move. */
    private static double abFactor(double y3, double yMoved) {
        double m = 1.0 - y3 / yMoved;
        return m > 0.0 ? m : 0.5;
    }

    /**
     * Root of the linear-fractional model  f(x) = (x - r) / (p*x + q)  through the bracket
     * (x1, y1), (x2, y2) and a third point (x3, f3) outside it. The bracket ordinates are the
     * A&amp;B-corrected residuals and f3 is the true residual of the dropped endpoint. The model
     * fits both nearly-quadratic shapes and functions with a pole; for a straight line it gives
     * the secant point. With w = x2 - x1, u = x3 - x1 and the residuals relative to y2,
     * q1 = y1/y2 and q3 = f3/y2 (so the step does not depend on the scale of f), and
     * c = 1 - q1 &gt; 1, the root is
     *     r = x1 + t,   t = w*u*q1*(q3 - 1) / (w*(q3 - q1) - u*q3*c),
     * two divisions per step, 1/y2 and this one. The A&amp;B secant point is xs = x1 - w*q1/c and
     * its distance to the nearer endpoint is d = w*min(|q1|, 1)/c. The step is kept within
     * 0.7*d of xs (on a plateau the model degenerates towards a step function), so it stays
     * at least 0.3*d inside the bracket. Multiplied by c, the test reads
     *     |t*c + w*q1| &lt;= 0.7*w*min(|q1|, 1),
     * with no division. A step outside it is clamped to xs +- 0.7*d on the side the model
     * points to; this did better than the A&amp;B secant in randomized-bracket tests and on
     * 200,000 random functions, where factors 0.6 to 0.9 differed little.
     * A non-finite 1/y2 (a zero or subnormal y2) or a non-finite t (overflow in its terms, or
     * a NaN third point when no endpoint was dropped on that side yet) falls back to the
     * A&amp;B secant. A step that rounds onto x2 returns x2. Its residual is already stored, so
     * the caller reuses it instead of evaluating f; the closing step may first move the point
     * to x2 - epsx/2.
     */
    public static double rationalStep(double x1, double y1, double x2, double y2,
                                      double x3, double f3) {
        double k = 1.0 / y2;
        if (!Double.isFinite(k))
            return safeSecant(x1, y1, x2, y2);

        double q1 = y1 * k, q3 = f3 * k;
        double c = 1.0 - q1;
        double w = x2 - x1, u = x3 - x1;
        double t = w * u * q1 * (q3 - 1.0) / (w * (q3 - q1) - u * q3 * c);
        if (!Double.isFinite(t))
            return safeSecant(x1, y1, x2, y2);

        double a = Math.abs(q1);
        double lim = 0.7 * (a < 1.0 ? w * a : w); // c * 0.7 * d
        double dev = t * c + w * q1;              // c * (x - xs)
        if (Math.abs(dev) > lim) // Clamp: t = ts +- 0.7*d
            t = (Math.copySign(lim, dev) - w * q1) / c;

        double x = x1 + t;
        // Rounding can put x on x2 when the bracket is a few ulps wide.
        return x < x2 ? x : x2;
    }

    /**
     * Root of the model  f(x) = (x - r) / (p*x^2 + q*x + s)  through the bracket (x1, y1), (x2, y2)
     * and the endpoints dropped on each side, (xl, fl) left of it and (xr, fr) right of it. The
     * bracket ordinates are the A&amp;B-corrected residuals and fl, fr are true residuals, as in
     * rationalStep. The model contains the 3-point one (p = 0) and the secant, so it is exact
     * for them too. Through the four latest iterates such a model has order 1.928
     * (t^4 = t^3 + t^2 + t + 1) against 1.839 for three; here the dropped endpoints can be older.
     * With h = 1/f, the condition that (x - r)*h is a quadratic gives
     *     r = x1 + h[x2, xl, xr] / h[x1, x2, xl, xr].
     * The root does not change when all h are multiplied by one factor. With the residuals
     * relative to y2 as in rationalStep (q1 = y1/y2, ql = fl/y2, qr = fr/y2, c = 1 - q1) and h
     * multiplied by q1*ql*qr, every h becomes a product of q's and needs no division. With the
     * distances u = (x1 - xl)/w and v = (xr - x2)/w in units of w = x2 - x1, this is r = x1 + t,
     *     A = qr*(ql*c*u + ql - q1),   B = ql*(q1*(1 - qr) + qr*c*v),
     *     C = q1*(ql*(1 - qr)*(1 + u) + qr*(1 - ql)*v),
     *     t = w*C*u*(1 + v) / (B*u*(1 + u) + A*v*(1 + v)),
     * where -A and B are the left and right second divided differences of h, scaled. Three
     * divisions: 1/y2 and 1/w, which are independent, and the one for t. The distances are taken
     * in units of w so that the products of up to four of them do not underflow or overflow for
     * brackets far from 1 in size (with w itself, the step broke when x was scaled by 2^+-300).
     * The step is clamped as in rationalStep, within 0.7 of the distance from the A&amp;B secant
     * point to the nearer endpoint.
     * On the 101 benchmark problems (C#): 1844 evaluations against 1870 with three points; on
     * 200,000 random functions -0.76 %, with no failures, and on random sub-brackets -1.2 %.
     * A non-finite 1/y2 or t (a zero or subnormal y2 after A&amp;B scaling, or overflow) falls back
     * to the A&amp;B secant.
     * The dropped endpoints can lie from 1e-16 to 1e15 bracket widths away (u, v). A point very
     * close to the bracket makes the divided difference sensitive to errors in f, but the 3-point
     * step has the same exposure through the same point, and the clamp bounds the damage; a very
     * distant point fixes only the model's far-field behaviour (p -&gt; 0 as xr -&gt; infinity while
     * f(xr) stays away from 0), so the step tends to the 3-point one through the other dropped
     * endpoint. Guards that skip such points (u or v outside [1e-8, inf), [1e-4, inf), [0, 1e4],
     * [1e-6, 1e6], ...) were neutral or worse on the benchmark, on random brackets and functions,
     * and on the benchmark with noise of 1e-14 to 1e-8 added to f.
     */
    public static double rationalStep4(double x1, double y1, double x2, double y2,
                                       double xl, double fl, double xr, double fr) {
        double k = 1.0 / y2;
        if (!Double.isFinite(k))
            return safeSecant(x1, y1, x2, y2);

        double q1 = y1 * k, ql = fl * k, qr = fr * k;
        double c = 1.0 - q1;
        double w = x2 - x1;
        double s = 1.0 / w;
        double u = (x1 - xl) * s, v = (xr - x2) * s;
        double A = qr * (ql * c * u + (ql - q1));
        double qr1 = 1.0 - qr, u1 = 1.0 + u, v1 = 1.0 + v;
        double B = ql * (q1 * qr1 + qr * c * v);
        double C = q1 * (ql * qr1 * u1 + qr * (1.0 - ql) * v);
        double t = w * C * u * v1 / (B * u * u1 + A * v * v1);
        if (!Double.isFinite(t))
            return safeSecant(x1, y1, x2, y2);

        double a = Math.abs(q1);
        double lim = 0.7 * (a < 1.0 ? w * a : w); // c * 0.7 * d, see rationalStep
        double dev = t * c + w * q1;              // c * (x - xs)
        if (Math.abs(dev) > lim)
            t = (Math.copySign(lim, dev) - w * q1) / c;

        double x = x1 + t;
        return x < x2 ? x : x2;
    }

    /**
     * True if the second divided differences on the left (xl, x1, x2) and on the right
     * (x1, x2, xr) have opposite signs: an inflection within the bracket, where a model with
     * one-signed curvature does worse than the secant. Scaled by positive factors, they are
     *     pl = (f2 - f1)*(x1 - xl) - (f1 - fl)*(x2 - x1),
     *     pr = (fr - f2)*(x2 - x1) - (f2 - f1)*(xr - x2),
     * so only their signs are compared, with no division or product of the two.
     * False when xl or xr is NaN (no endpoint dropped on that side yet).
     */
    public static boolean curvatureChangesSign(double xl, double fl, double x1, double f1,
                                               double x2, double f2, double xr, double fr) {
        double df = f2 - f1, w = x2 - x1;
        double pl = df * (x1 - xl) - (f1 - fl) * w;
        double pr = (fr - f2) * w - df * (xr - x2);
        return (pl < 0.0 && pr > 0.0) || (pl > 0.0 && pr < 0.0);
    }

    /**
     * Finds the root of f(x) = y within [x1, x2] using modified Anderson-Björk method.
     * f(x) must be continuous and sign(f(x1) - y) != sign(f(x2) - y).
     * <p>
     * The overflow- and NaN-safe form of the interpolation lives in the shared
     * safeguards above; the switching test is written so that it cannot overflow.
     * <p>
     * The A&amp;B phase adds two changes:
     * <ol>
     * <li>Rational correction: the A&amp;B secant is corrected for curvature by a 4-point
     *     rational model through the A&amp;B-corrected bracket and the endpoints last dropped on
     *     each side (3 points, with the endpoint most recently dropped, while one side has none
     *     yet), with the step kept within 0.7 of the distance from the A&amp;B secant point to
     *     the nearer endpoint. The plain A&amp;B secant is used when the curvature changes sign
     *     within the bracket.</li>
     * <li>Closing step: an A&amp;B point is kept at least epsx/2 away from the endpoint that was
     *     just evaluated, so that one-sided convergence still closes the bracket.</li>
     * </ol>
     *
     * @param f       The function to find the root of
     * @param x1      Left boundary of the interval
     * @param x2      Right boundary of the interval
     * @param y       Target value (finds x where f(x) = y)
     * @param xtol    Tolerance for x convergence (default 1e-14)
     * @param ytol    Tolerance for y convergence (default 0.0)
     * @param maxiter Maximum number of iterations (default 200)
     * @return The root, or NaN if not found within maxiter
     */
    public static double modABRoot(DoubleUnaryOperator f, double x1, double x2,
                                    double y, double xtol, double ytol, int maxiter) {
        if (x2 < x1) {
            double temp = x1;
            x1 = x2;
            x2 = temp;
        }
        double epsy = ytol * Math.max(Math.abs(y), 1);
        double y1 = f.applyAsDouble(x1) - y;
        if (Math.abs(y1) <= epsy)
            return x1;
        
        double y2 = f.applyAsDouble(x2) - y;
        if (Math.abs(y2) <= epsy)
            return x2;
        
        // NaN has no usable sign, and sameSign is false for it, so it
        // must be rejected before the predicate is used to update a bracket.
        if (Double.isNaN(y1) || Double.isNaN(y2) || sameSign(y1, y2))
            return Double.NaN; // No sign change - no root guaranteed
        
        double f1 = y1, f2 = y2; // True residuals, kept unmodified by A&B corrections
        int side = 0;
        boolean bisection = true;
        double threshold = x2 - x1;
        // A switching bisection whose midpoint reduces the residual of the replaced endpoint by less
        // than 1 % lies on a plateau; the first A&B step is then not rescaled.
        final double PLATEAU_RATIO = 0.99;
        // Each return from A&B to bisection halves the margin of the switching test, so that
        // borderline switches are rejected after unsuccessful A&B phases.
        double margin = 1.0;
        final int MAX_RESIDUAL_STEPS = 3; // Max consecutive A&B steps kept by a 4x residual reduction alone
        int residualSteps = 0;
        int last = 0; // Endpoint set by the last evaluation: 1 = x1, -1 = x2, 0 = none
        double xl = Double.NaN, fl = Double.NaN, xr = Double.NaN, fr = Double.NaN; // Last endpoints dropped on each side
        for (int i = 0; i < maxiter; i++) {
            double dx = x2 - x1; // Bracket width
            double x3, epsx;
            if (bisection) {
                x3 = safeMidpoint(x1, x2);
                epsx = xtol * Math.max(Math.abs(x3), 1);
            } else {
                // Rational correction through both dropped endpoints (4 points), or through the
                // one dropped by the last update while the other side has none yet (3 points),
                // or the A&B secant when the curvature changes sign within the bracket. A missing
                // endpoint is NaN, which fails the curvature test and the 3-point step, so it
                // needs no check of its own there. The 4-point model can follow an inflection,
                // but using it across one (even with a tighter clamp) helped atan/tanh/cubic by
                // 1-2 % and cost more on sign(x)|x|^q roots and on random sub-brackets.
                if (curvatureChangesSign(xl, fl, x1, f1, x2, f2, xr, fr))
                    x3 = safeSecant(x1, y1, x2, y2);
                else if (!Double.isNaN(xl) && !Double.isNaN(xr))
                    x3 = rationalStep4(x1, y1, x2, y2, xl, fl, xr, fr);
                else
                    x3 = last == 1 ? rationalStep(x1, y1, x2, y2, xl, fl)
                                   : rationalStep(x1, y1, x2, y2, xr, fr);
                epsx = xtol * Math.max(Math.abs(x3), 1);
                // Closing step: when A&B converges from one side, its next point lands within epsx/2
                // of the endpoint just evaluated and the bracket does not shrink. A step of epsx/2
                // towards the far side then crosses the root and closes the bracket.
                double h = 0.5 * epsx;
                if (last == 1) {
                    if (x3 - x1 < h && x1 + h < x2) x3 = x1 + h;
                } else if (x2 - x3 < h && x2 - h > x1) {
                    x3 = x2 - h;
                }
            }
            if (dx <= epsx) // x-convergence check
                return x3;

            double y3;
            boolean switching = false; // This bisection switches to A&B
            if (bisection) {
                y3 = f.applyAsDouble(x3) - y;
                double dy = f2 - f1;
                if (Double.isFinite(dy)) { // Avoids overflow in the calculations below
                    double ym = (f1 + f2) * 0.5; // Chord ordinate at midpoint; f1, f2 have opposite signs
                    double r = 1.0 - Math.abs(ym / dy); // Symmetry factor
                    double k = r * r; // Deviation factor
                    // k*|ym| + k*|y3| cannot overflow; an infinite y3 fails the test.
                    if (Math.abs(ym - y3) < (k * Math.abs(ym) + k * Math.abs(y3)) * margin) {
                        bisection = false;
                        switching = true;
                        threshold = 2.0 * dx;
                        y1 = f1; y2 = f2; // A&B starts from the true residuals
                    }
                }
            } else {
                // If x3 got clamped, reuse the true residual stored at the endpoint.
                y3 = x3 == x1 ? f1 :
                     x3 == x2 ? f2 :
                     f.applyAsDouble(x3) - y;
                threshold *= 0.5;
            }

            double ay3 = Math.abs(y3);
            if (!(ay3 > epsy)) { // Exit on y-convergence or NaN with a single branch on the hot path
                if (ay3 <= epsy)
                    return x3;
                // A NaN residual has no usable sign, so the bracket cannot be updated.
                return Double.NaN;
            }

            if (bisection) {
                if (sameSign(f1, y3)) {
                    xl = x1; fl = f1;
                    x1 = x3; f1 = y3; last = 1;
                } else {
                    xr = x2; fr = f2;
                    x2 = x3; f2 = y3; last = -1;
                }
            } else {
                double yl = f1, yr = f2; // True residuals of the bracket before the update
                if (sameSign(f1, y3)) {
                    if (side == 1) {
                        y2 *= abFactor(y3, y1);
                    } else if (!switching || ay3 <= PLATEAU_RATIO * Math.abs(yl)) {
                        side = 1; // A switching bisection on a plateau starts the A&B phase afresh
                    }
                    if (x3 != x1) { xl = x1; fl = f1; }
                    x1 = x3; y1 = y3; f1 = y3; last = 1;
                } else {
                    if (side == -1) {
                        y1 *= abFactor(y3, y2);
                    } else if (!switching || ay3 <= PLATEAU_RATIO * Math.abs(yr)) {
                        side = -1; // A switching bisection on a plateau starts the A&B phase afresh
                    }
                    if (x3 != x2) { xr = x2; fr = f2; }
                    x2 = x3; y2 = y3; f2 = y3; last = -1;
                } 
                // Fallback if AB fails to reduce the bracket width, unless it still shrinks the residual more than 42 times
                // (2^(1074/200) = 41.4: at this rate the residual underflows within 200 steps from |y| = 1), or more than
                // 4 times for no more than MAX_RESIDUAL_STEPS consecutive steps. Near a root where |f| grows as x^2, a 4x
                // smaller residual halves the distance to the root, as bisection does.
                if (x2 - x1 > threshold) {
                    double yMin = Math.min(Math.abs(yl), Math.abs(yr)); // Best true residual of the bracket
                    if (42.0 * ay3 < yMin) {
                        // Fast residual progress: needs no cap
                    } else if (residualSteps < MAX_RESIDUAL_STEPS && 4.0 * ay3 < yMin) {
                        ++residualSteps;
                    } else {
                        bisection = true;
                        side = 0;
                        margin *= 0.5;
                        residualSteps = 0;
                    }
                } else {
                    residualSteps = 0;
                }
            }
        }
        return Double.NaN;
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
