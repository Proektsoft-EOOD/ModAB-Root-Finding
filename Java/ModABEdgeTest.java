/*
 * Edge-case tests for the modAB solver and its helpers.
 *
 * The benchmark suite hardly ever produces a non-finite or overflowing residual,
 * so the overflow/NaN branches of the helpers and of the solver are covered here.
 *
 * The reference implementation is in C#/Root/Solvers/RModAB.cs. Every language
 * port is held to the same table.
 *
 * Build and run (from the Java directory):
 *     javac ModAB.java ModABEdgeTest.java && java ModABEdgeTest
 */
import java.util.function.DoubleUnaryOperator;

public class ModABEdgeTest {
    static final double INF = Double.POSITIVE_INFINITY;
    static int passed = 0, total = 0;

    static void check(boolean ok, String message) {
        total++;
        if (ok) passed++;
        else System.out.println("FAIL " + message);
    }

    static void ck(String name, int i, double got, double want) {
        check((Double.isNaN(got) && Double.isNaN(want)) || got == want,
              name + "[" + i + "]: got " + got + " want " + want);
    }

    static void ck(String name, int i, boolean got, boolean want) {
        check(got == want, name + "[" + i + "]: got " + got + " want " + want);
    }

    static void ckNear(String name, double got, double want, double tol) {
        check(Math.abs(got - want) <= tol, name + ": got " + got + " want " + want);
    }

    static void ckClosing(int i, double[] got, double x, double threshold) {
        check(got[0] == x && got[1] == threshold,
              "closingStep[" + i + "]: got " + got[0] + "," + got[1] + " want " + x + "," + threshold);
    }

    static void ckRoot(String name, DoubleUnaryOperator f, double a, double b, double want) {
        ckNear(name, ModAB.modABRoot(f, a, b, 0.0, 1e-14, 0.0, 200), want, 1e-13 * Math.max(Math.abs(want), 1.0));
    }

    static void ckBudget(double xtol, int budget) {
        int[] count = { 0 };
        DoubleUnaryOperator skewed = x -> {
            count[0]++;
            double q = x - 0.3;
            return q < 0.0 ? 0.001 * q : q * (1.0 + 10000.0 * q * q * q * q);
        };
        ckNear("skewed " + xtol, ModAB.modABRoot(skewed, 0.0, 1.0, 0.0, xtol, 0.0, 200), 0.3, xtol);
        check(count[0] <= budget, "skewed " + xtol + ": " + count[0] + " evaluations");
    }

    /** rationalStep without dropped points */
    static double secant(double x1, double y1, double x2, double y2, double weight) {
        return ModAB.rationalStep(x1, y1, x2, y2, -INF, y1, INF, y2, weight);
    }

    static double f3(double x) { return (x - 0.25) / (x + 2.0); }

    static double f4(double x) { return (x - 0.25) / (x * x + x + 2.0); }

    public static void main(String[] args) {
        final double before1 = Math.nextDown(1.0);

        // --- sameSign ---
        ck("sameSign", 0, ModAB.sameSign(1.0, 2.0), true);
        ck("sameSign", 1, ModAB.sameSign(-1.0, -2.0), true);
        ck("sameSign", 2, ModAB.sameSign(1.0, -2.0), false);
        ck("sameSign", 3, ModAB.sameSign(-1.0, 2.0), false);
        ck("sameSign", 4, ModAB.sameSign(0.0, 1.0), false);
        ck("sameSign", 5, ModAB.sameSign(1.0, 0.0), false);
        ck("sameSign", 6, ModAB.sameSign(0.0, 0.0), false);
        ck("sameSign", 7, ModAB.sameSign(-0.0, -1.0), false);
        ck("sameSign", 8, ModAB.sameSign(Double.NaN, 1.0), false);
        ck("sameSign", 9, ModAB.sameSign(1.0, Double.NaN), false);
        ck("sameSign", 10, ModAB.sameSign(Double.NaN, Double.NaN), false);
        ck("sameSign", 11, ModAB.sameSign(INF, 1.0), true);
        ck("sameSign", 12, ModAB.sameSign(-INF, -1.0), true);
        ck("sameSign", 13, ModAB.sameSign(INF, -INF), false);

        // --- safeMidpoint ---
        ck("safeMidpoint", 0, ModAB.safeMidpoint(2.0, 4.0), 3.0);
        ck("safeMidpoint", 1, ModAB.safeMidpoint(1e308, 1e308), 1e308);
        ck("safeMidpoint", 2, ModAB.safeMidpoint(-1e308, 1e308), 0.0);
        ck("safeMidpoint", 3, ModAB.safeMidpoint(1e308, 1.7e308), 1.35e308);
        ck("safeMidpoint", 4, ModAB.safeMidpoint(-1.7e308, -1e308), -1.35e308);
        ck("safeMidpoint", 5, ModAB.safeMidpoint(0.0, 1.0), 0.5);
        ck("safeMidpoint", 6, ModAB.safeMidpoint(-1.0, 1.0), 0.0);

        // --- isInside ---
        ck("isInside", 0, ModAB.isInside(0.0, 0.0, 1.0), true);
        ck("isInside", 1, ModAB.isInside(1.0, 0.0, 1.0), true);
        ck("isInside", 2, ModAB.isInside(0.5, 1.0, 0.0), true);
        ck("isInside", 3, ModAB.isInside(1.5, 0.0, 1.0), false);
        ck("isInside", 4, ModAB.isInside(-0.5, 1.0, 0.0), false);
        ck("isInside", 5, ModAB.isInside(Double.NaN, 0.0, 1.0), false);

        // --- isNearLinear ---
        ck("isNearLinear", 0, ModAB.isNearLinear(-1.0, 1.0, 0.0, 1.0), false);
        ck("isNearLinear", 1, ModAB.isNearLinear(-1.0, 1.0, 0.5, 1.0), false);
        ck("isNearLinear", 2, ModAB.isNearLinear(-1.0, 3.0, 1.0, 1.0), true);
        ck("isNearLinear", 3, ModAB.isNearLinear(-1.0, 3.0, 2.0, 1.0), true);
        ck("isNearLinear", 4, ModAB.isNearLinear(-1.0, 3.0, 2.0, 0.5), false);
        ck("isNearLinear", 5, ModAB.isNearLinear(-1.7e308, 1.7e308, 0.0, 1.0), false);
        ck("isNearLinear", 6, ModAB.isNearLinear(-INF, 1.0, 1.0, 1.0), false);
        ck("isNearLinear", 7, ModAB.isNearLinear(-INF, INF, 1.0, 1.0), false);
        ck("isNearLinear", 8, ModAB.isNearLinear(-1.0, 3.0, INF, 1.0), false);

        // --- rationalStep without dropped points: the plain secant, overflow- and NaN-safe ---
        ck("secant", 0, secant(0.0, -1.0, 1.0, 1.0, 1.0), 0.5);
        ck("secant", 1, secant(0.0, -1.0, 1.0, 3.0, 1.0), 0.25);
        ck("secant", 2, secant(0.0, -1e308, 1.0, 1e308, 1.0), 0.5);
        ck("secant", 3, secant(0.0, -1.7e308, 1.0, 1.7e308, 1.0), 0.5);
        // An infinite ordinate gives NaN, for which the solver takes the midpoint
        ck("secant", 4, secant(0.0, INF, 1.0, -1.0, 1.0), Double.NaN);
        ck("secant", 5, secant(0.0, -1.0, 1.0, INF, 1.0), Double.NaN);
        ck("secant", 6, secant(0.0, -INF, 1.0, INF, 1.0), Double.NaN);
        ck("secant", 7, secant(0.0, Double.NaN, 1.0, 1.0, 1.0), Double.NaN);
        ck("secant", 8, secant(0.0, -1e-300, 1.0, 1e300, 1.0), 0.0);
        ck("secant", 9, secant(0.0, -1e300, 1.0, 1e-300, 1.0), 1.0);
        ck("secant", 10, secant(1e308, -1.0, 1.7e308, 1.0, 1.0), 1.35e308);
        // Subnormal fa - fb, the weight of a, and a weight that has underflowed
        ck("secant", 11, secant(0.0, -4.9e-324, 1.0, 4.9e-324, 1.0), 0.5);
        ck("secant", 12, secant(0.0, -1.0, 1.0, 1.0, 0.5), 1.0 / 3.0);
        ck("secant", 13, secant(0.0, -1.0, 1.0, 1.0, 0.0), 0.0);

        // --- rationalStep ---
        // (x - 0.25)/(x + 2) through 3 points, and (x - 0.25)/(x^2 + x + 2) through 4 points
        ckNear("3 points, right", ModAB.rationalStep(0.0, f3(0.0), 1.0, f3(1.0), -INF, f3(0.0), 2.0, f3(2.0), 1.0), 0.25, 1e-15);
        ckNear("3 points, left", ModAB.rationalStep(0.0, f3(0.0), 1.0, f3(1.0), -1.0, f3(-1.0), INF, f3(1.0), 1.0), 0.25, 1e-15);
        ckNear("4 points", ModAB.rationalStep(0.0, f4(0.0), 0.5, f4(0.5), -0.25, f4(-0.25), 0.75, f4(0.75), 1.0), 0.25, 1e-15);
        ckNear("4 points, swapped", ModAB.rationalStep(0.5, f4(0.5), 0.0, f4(0.0), 0.75, f4(0.75), -0.25, f4(-0.25), 1.0), 0.25, 1e-15);
        // The curvature changes sign: the plain secant
        ckNear("inflection", ModAB.rationalStep(-1.0, -1.0, 2.0, 8.0, -2.0, -8.0, 3.0, 27.0, 1.0), -2.0 / 3.0, 1e-15);
        // The step is kept within 0.3 to 1.7 of the secant step, which is 0.5 here
        ckNear("clamp, long", ModAB.rationalStep(0.0, -1.0, 1.0, 1.0, -INF, -1.0, 2.0, 1.0, 1.0), 1.0 - 1.7 * 0.5, 1e-15);
        ckNear("clamp, short", ModAB.rationalStep(0.0, -1.0, 1.0, 1.0, -INF, -1.0, 1.01, 1e6, 1.0), 1.0 - 0.3 * 0.5, 1e-15);
        // The model has no root: its denominator is 0 and the ratio is infinite. The plain secant
        ck("no root", 0, ModAB.rationalStep(0.0, -2.0, 1.0, 2.0, -1.0, -0.25, 1.5, 16.0, 1.0), 0.5);
        ck("no root", 1, ModAB.rationalStep(0.0, -2.0, 1.0, 2.0, -0.5, -16.0, 2.0, 0.25, 1.0), 0.5);

        // --- closingStep: the new point and threshold ---
        // At b: eps/2 inside
        ckClosing(0, ModAB.closingStep(1.0, 0.0, -1.0, 1.0, -INF, -1.0, 0.25, 4.0), 0.875, 4.0);
        // Within eps/2 of a, but not on it: kept
        ckClosing(1, ModAB.closingStep(0.0625, 0.0, -1.0, 1.0, -INF, -1.0, 0.25, 4.0), 0.0625, 4.0);
        // On a: eps/2 inside, and the threshold is lowered
        ckClosing(2, ModAB.closingStep(0.0, 0.0, -1.0, 1.0, -INF, -1.0, 0.25, 4.0), 0.125, 0.25);
        // At a: the secant step through a and the point dropped beyond it, if longer
        ckClosing(3, ModAB.closingStep(0.0625, 0.0, -1.0, 1.0, -0.5, -2.0, 0.25, 4.0), 0.5, 0.25);
        // eps/2 is lost to rounding: the next number inside, which is a when there are none
        ckClosing(4, ModAB.closingStep(1.0, 0.0, -1.0, 1.0, -INF, -1.0, 0.0, 4.0), before1, 4.0);
        ckClosing(5, ModAB.closingStep(1.0, before1, -1.0, 1.0, -INF, -1.0, 0.0, 4.0), before1, 4.0);

        // --- the solver: overflow and infinite residuals ---
        // x1 + x2 overflows
        ckRoot("overflowing bracket", x -> x * 1e-308 - 1.2, 1e308, 1.7e308, 1.2e308);
        // |ym| + |y3| overflows at the first midpoint while |ym - y3| is finite
        ckRoot("hump", x -> x <= 0.0 ? Double.MAX_VALUE * (-0.2 + 1.2 * (x + 1.0)) : Double.MAX_VALUE * (1.0 - 0.2 * x), -1.0, 1.0, -5.0 / 6.0);
        // y2 - y1 overflows: switching is disabled until the residuals shrink
        ckRoot("y2 - y1 overflow", x -> 1.7e308 * Math.tanh(10.0 * (x - 0.3)), -1.0, 1.0, 0.3);
        // Infinite residuals at one or both ends of the bracket
        ckRoot("inf left", x -> x < -0.5 ? -INF : x - 0.1, -1.0, 1.0, 0.1);
        ckRoot("inf both", x -> x < -0.5 ? -INF : x > 0.9 ? INF : x - 0.1, -1.0, 1.0, 0.1);
        // Subnormal residuals: the ordinates underflow towards zero
        ckRoot("subnormal", x -> 1e-300 * (x * x * x - 0.2), -1.0, 1.0, Math.cbrt(0.2));
        // The bracket spans the whole range: its width overflows
        ckRoot("infinite width", x -> Math.atan(x - 3.0), -1.7e308, 1.7e308, 3.0);
        // The weight of the retained end, and then the residual, underflow
        ckRoot("tiny residuals", x -> x > 0.3 ? 4.9e-324 : -4.9e-324, -1.0, 1.0, 0.3);

        // --- the solver: no root, no convergence, and exact cases ---
        // No sign change
        ck("solver", 0, ModAB.modABRoot(x -> x * x + 1.0, -1.0, 1.0, 0.0, 1e-14, 0.0, 200), Double.NaN);
        ck("solver", 1, ModAB.modABRoot(x -> x, -INF, 1.0, 0.0, 1e-14, 0.0, 200), Double.NaN);
        ck("solver", 2, ModAB.modABRoot(x -> x, -1.0, INF, 0.0, 1e-14, 0.0, 200), Double.NaN);
        ck("solver", 3, ModAB.modABRoot(x -> x, Double.NaN, 1.0, 0.0, 1e-14, 0.0, 200), Double.NaN);
        ck("solver", 4, ModAB.modABRoot(x -> x > 0.9 ? Double.NaN : x, -1.0, 1.0, 0.0, 1e-14, 0.0, 200), Double.NaN);
        ck("solver", 5, ModAB.modABRoot(x -> Math.abs(x) < 0.5 ? Double.NaN : x, -1.0, 1.5, 0.0, 1e-14, 0.0, 200), Double.NaN);
        // Out of iterations
        ck("solver", 6, ModAB.modABRoot(x -> x * x * x - 0.2, 0.0, 1.0, 0.0, 1e-14, 0.0, 3), Double.NaN);
        // Roots at the ends
        ck("solver", 7, ModAB.modABRoot(x -> x, 0.0, 1.0, 0.0, 1e-14, 0.0, 200), 0.0);
        ck("solver", 8, ModAB.modABRoot(x -> x, -1.0, 0.0, 0.0, 1e-14, 0.0, 200), 0.0);
        // No numbers left inside the bracket
        ck("solver", 9, ModAB.modABRoot(x -> x * x - 2.0, 1.0, 2.0, 0.0, 0.0, 0.0, 200), Double.NaN);
        ckNear("reversed bracket", ModAB.modABRoot(x -> x * x * x - 0.2, 1.0, 0.0, 0.0, 1e-14, 0.0, 200), Math.cbrt(0.2), 1e-14);
        ckNear("nonzero y", ModAB.modABRoot(x -> x * x * x, 0.0, 3.0, 8.0, 1e-14, 0.0, 200), 2.0, 2e-14);
        ckNear("tolerance for y", ModAB.modABRoot(x -> x * x * x, 0.0, 3.0, 8.0, 0.0, 1e-3, 200), 2.0, 8e-3 / 12.0 * 1.01);

        // --- interpolation keeps a few residual-only steps while the bracket lags ---
        ckBudget(1e-6, 21);
        ckBudget(1e-12, 21);

        System.out.println("Java edge-cases: " + passed + "/" + total + " " + (passed == total ? "PASS" : "FAIL"));
        if (passed != total) System.exit(1);
    }
}
