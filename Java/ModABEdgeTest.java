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

    static void ckEvals(String name, DoubleUnaryOperator f, double a, double b, double want, int budget) {
        ckEvals(name, f, a, b, want, budget, 0.0);
    }

    static void ckEvals(String name, DoubleUnaryOperator f, double a, double b, double want, int budget, double y) {
        for (int i = 0; i < 2; i++) { // Both orders of the ends
            int[] count = { 0 };
            DoubleUnaryOperator g = x -> { count[0]++; return f.applyAsDouble(x); };
            ckNear(name, i == 0 ? ModAB.modABRoot(g, a, b, y) : ModAB.modABRoot(g, b, a, y), want, 2e-14);
            check(count[0] <= budget, name + ": " + count[0] + " evaluations");
        }
    }

    /** sign(x)*|x|^m */
    static double spow(double x, double m) { return Math.copySign(Math.pow(Math.abs(x), m), x); }

    static double cube(double x) { return x * x * x; }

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

        // The same if the ratio overflows
        ck("infinite ratio", 0, ModAB.rationalStep(0.0, -1e-219, 1.0, 1e90, -5e4, -1e-275, 200.0, 1e107, 1.0),
           secant(0.0, -1e-219, 1.0, 1e90, 1.0));

        // --- canBePower ---
        ck("canBePower", 0, ModAB.canBePower(-1.0, 27.0, 1.0), true); // Flat
        ck("canBePower", 1, ModAB.canBePower(-27.0, 1.0, -1.0), true);
        ck("canBePower", 2, ModAB.canBePower(-1.0, 3.0, 1.0), true); // Linear
        ck("canBePower", 3, ModAB.canBePower(-1.0, 1.5, 1.0), true); // Steep
        ck("canBePower", 4, ModAB.canBePower(-1.5, 1.0, -1.0), true);
        ck("canBePower", 5, ModAB.canBePower(-1.0, 27.0, -1.0), false); // The root is not on the side of y3
        ck("canBePower", 6, ModAB.canBePower(-27.0, 1.0, 1.0), false);
        ck("canBePower", 7, ModAB.canBePower(-1.0, 2.0, 3.0), false); // y3 exceeds the end on its side
        ck("canBePower", 8, ModAB.canBePower(-2.0, 1.0, -3.0), false);
        ck("canBePower", 9, ModAB.canBePower(-INF, INF, 1.0), false);

        // --- fitExponent and refineExponent ---
        ckNear("fitExponent, m = 3", ModAB.fitExponent(Math.log(64.0), Math.log(8.0)), 1.0 / 3.0, 5e-4);
        ckNear("fitExponent, m = 10", ModAB.fitExponent(Math.log(1048576.0), Math.log(1024.0)), 0.1, 2e-4);
        ck("fitExponent", 0, ModAB.fitExponent(Math.log(1e300), Math.log(1e-300)) > 0.0, true);
        // f = x^3 in [d - 2, d], with p and q relative to the midpoint
        double err1 = 0.0, err2 = 0.0, hMin = 1.0;
        for (int i = 1; i < 990; ++i) {
            double d = 0.001 * i, lnp = Math.log(cube(1.0 + 1.0 / d)), lnq = Math.log(cube(1.0 / d - 1.0));
            double h1 = ModAB.fitExponent(lnp, lnq), h2 = ModAB.refineExponent(lnp, lnq, h1);
            hMin = Math.min(hMin, Math.min(h1, h2));
            if (i >= 35) {
                err1 = Math.max(err1, Math.abs(3.0 * h1 - 1.0));
                err2 = Math.max(err2, Math.abs(3.0 * h2 - 1.0));
            }
        }
        ckNear("fitExponent, error", err1, 0.0, 1.5e-3);
        ckNear("refineExponent, error", err2, 0.0, 1e-5);
        ck("fitExponent", 1, hMin > 0.2, true);

        // --- signedPower and inversePower ---
        ckNear("signedPower 0", ModAB.signedPower(-8.0, 1.0 / 3.0, 0.0), -2.0, 1e-14);
        ckNear("signedPower 1", ModAB.signedPower(8.0, 3.0, Math.log(4.0)), 8.0, 1e-13); // (8/4)^3
        ck("signedPower", 2, ModAB.signedPower(1e-300, 12.0, 0.0), Double.MIN_VALUE); // Not 0: the sign is kept
        ck("signedPower", 3, ModAB.signedPower(-1e-300, 12.0, 0.0), -Double.MIN_VALUE);
        ck("signedPower", 4, ModAB.signedPower(-INF, 3.0, 0.0), -INF);
        ck("signedPower", 5, ModAB.signedPower(-1e200, 3.0, 0.0), -INF);
        ckNear("inversePower 0", ModAB.inversePower(-8.0, 1.0 / 3.0, Math.log(4.0)), -8.0, 1e-13); // 8^(1/3)*4
        ckNear("inversePower 1", ModAB.inversePower(ModAB.signedPower(1e300, 5.0, Math.log(2e300)), 0.2, Math.log(2e300)) / 1e300,
               1.0, 1e-13);
        ck("inversePower", 2, ModAB.inversePower(-1e-300, 12.0, 0.0), -Double.MIN_VALUE);

        // --- snapExponent ---
        ck("snapExponent", 0, ModAB.snapExponent(3.2, 0.0, 1.0), 3.0); // Within 10 % of an odd number
        ck("snapExponent", 1, ModAB.snapExponent(3.2, 0.0, 0.5), 0.0); // Stricter margin
        ck("snapExponent", 2, ModAB.snapExponent(2.0, 0.0, 1.0), 2.0); // Multiples of 1/2
        ck("snapExponent", 3, ModAB.snapExponent(2.501, 0.0, 1.0), 2.5);
        ck("snapExponent", 4, ModAB.snapExponent(2.3, 0.0, 1.0), 0.0);
        ck("snapExponent", 5, ModAB.snapExponent(2.3, 0.1, 1.0), 2.5); // A larger error of the fit allows more

        // --- fitSteepExponent ---
        // f = sign(x)*|x|^(1/3) at a = -1, b = 0.5, b0 = 2, and at a = -2, b = 0.5, b0 = 1, where q > p
        ckNear("fitSteepExponent 0", ModAB.fitSteepExponent(Math.cbrt(4.0), Math.cbrt(2.0), 2.0), 3.0, 6e-3);
        ckNear("fitSteepExponent 1", ModAB.fitSteepExponent(Math.cbrt(2.0), Math.cbrt(4.0), 1.2), 3.0, 6e-2);
        ckNear("fitSteepExponent 2", ModAB.fitSteepExponent(Math.pow(4.0, 0.1), Math.pow(2.0, 0.1), 2.0), 10.0, 2e-2);
        ck("fitSteepExponent", 3, ModAB.fitSteepExponent(64.0, 8.0, 2.0), Double.NaN); // m = 3: a flat root
        ck("fitSteepExponent", 4, ModAB.fitSteepExponent(4.0, 2.0, 2.0), Double.NaN); // m = 1
        ck("fitSteepExponent", 5, ModAB.fitSteepExponent(Math.pow(4.0, 0.05), Math.pow(2.0, 0.05), 2.0), Double.NaN); // 1/m = 20
        ck("fitSteepExponent", 6, ModAB.fitSteepExponent(0.5, 2.0, 2.0), Double.NaN); // Out of range
        ck("fitSteepExponent", 7, ModAB.fitSteepExponent(2.0, -1.0, 2.0), Double.NaN);
        ck("fitSteepExponent", 8, ModAB.fitSteepExponent(2.0, 1.0, 1.0), Double.NaN);
        ck("fitSteepExponent", 9, ModAB.fitSteepExponent(INF, 2.0, 2.0), Double.NaN);
        ck("fitSteepExponent", 10, ModAB.fitSteepExponent(2.0, INF, 2.0), Double.NaN);
        ck("fitSteepExponent", 11, ModAB.fitSteepExponent(Double.NaN, 2.0, 2.0), Double.NaN);
        ck("fitSteepExponent", 12, ModAB.fitSteepExponent(1e300, 1e-300, 2.0), Double.NaN); // Both powers underflow
        // The error for m from 0.1 to 0.9, the root at 0, a = -1, and all b and b0 = 2*b, where p > q
        double steepErr = 0.0;
        for (int j = 1; j < 10; ++j) {
            for (int i = 1; i < 100; ++i) {
                double m = 0.1 * j, xb = 1.01 + 0.1 * i;
                double hs = ModAB.fitSteepExponent(Math.pow(2.0, m), Math.pow(1.0 / xb, m), (2.0 * xb + 1.0) / (xb + 1.0));
                steepErr = Math.max(steepErr, Double.isNaN(hs) ? 1.0 : Math.abs(m * hs - 1.0));
            }
        }
        ckNear("fitSteepExponent 13", steepErr, 0.0, 2e-3);

        // Steps without an exponent are found before any logarithm: those at a jump, with p > q or not
        ck("fitSteepExponent", 14, ModAB.fitSteepExponent(1.001, 1.0005, 1.9), Double.NaN);
        ck("fitSteepExponent", 15, ModAB.fitSteepExponent(1.001, 1.5, 2.5), Double.NaN);
        // A step of a power function with m >= 0.1 and p > q always has one, wherever a, b and b0 are
        int rejected = 0;
        for (int j = 1; j < 10; ++j) {
            for (int i = 1; i < 100; ++i) {
                for (int k = 1; k < 100; ++k) {
                    double m = 0.1 * j, xb = 0.1 * i, xb0 = xb * (1.0 + 0.1 * k);
                    double p = Math.pow(xb0 / xb, m), q = Math.pow(1.0 / xb, m);
                    if (p > q && !(Math.abs(m * ModAB.fitSteepExponent(p, q, (xb0 + 1.0) / (xb + 1.0)) - 1.0) < 1e-3))
                        ++rejected;
                }
            }
        }
        ck("fitSteepExponent", 16, rejected, 0);

        // --- SteepRootDetector ---
        // Two steps in a row that fit the cube root: the first one is only stored
        ModAB.SteepRootDetector steep = new ModAB.SteepRootDetector();
        ck("steepRootPower", 0, steep.power(-1.0, -1.0, 0.5, Math.cbrt(0.5), 2.0, Math.cbrt(2.0), 1.0), 1.0);
        ck("steepRootPower", 1, steep.power(-1.0, -1.0, 0.25, Math.cbrt(0.25), 0.5, Math.cbrt(0.5), 1.0), 3.0);
        // A step that does not look steep starts over
        ck("steepRootPower", 2, steep.power(-1.0, -1.0, 0.25, 0.25, 0.5, 0.5, 1.0), 1.0);
        ck("steepRootPower", 3, steep.c, 0.0);
        ck("steepRootPower", 4, steep.power(-1.0, -1.0, 0.5, Math.cbrt(0.5), 2.0, Math.cbrt(2.0), 1.0), 1.0);
        // An exponent that is neither odd, nor a multiple of 1/2, is used as fitted: m = 0.44
        steep.reset();
        steep.power(-1.0, -1.0, 0.5, Math.pow(0.5, 0.44), 2.0, Math.pow(2.0, 0.44), 1.0);
        ckNear("steepRootPower 5", steep.power(-1.0, -1.0, 0.25, Math.pow(0.25, 0.44), 0.5, Math.pow(0.5, 0.44), 1.0), 1.0 / 0.44, 2e-2);
        // A fit that fails is not paired with the step before it, which is then not fitted at all
        steep.reset();
        steep.power(-1.0, -1.0, 0.5, Math.cbrt(0.5), 2.0, Math.cbrt(2.0), 1.0);
        ck("steepRootPower", 7, steep.power(0.0, -1.0005, 1.0, 1.0, 1.9, 1.001, 1.0), 1.0);
        ck("steepRootPower", 8, steep.h, -1.0);
        ck("steepRootPower", 9, steep.power(-1.0, -1.0, 0.5, Math.cbrt(0.5), 2.0, Math.cbrt(2.0), 1.0), 1.0);
        ck("steepRootPower", 10, steep.power(-1.0, -1.0, 0.25, Math.cbrt(0.25), 0.5, Math.cbrt(0.5), 1.0), 3.0);
        // An exponent that repeats within 0.1 % is not rounded to an odd number more than 0.2 % away: m = 1/3.2
        steep.reset();
        steep.power(-1.0, -1.0, 0.5, Math.pow(0.5, 0.3125), 2.0, Math.pow(2.0, 0.3125), 1.0);
        ckNear("steepRootPower 11", steep.power(-1.0, -1.0, 0.25, Math.pow(0.25, 0.3125), 0.5, Math.pow(0.5, 0.3125), 1.0), 3.2, 4e-3);
        // The fits stop at the limit
        steep.fits = 12;
        ck("steepRootPower", 6, steep.power(-1.0, -1.0, 0.25, Math.cbrt(0.25), 0.5, Math.cbrt(0.5), 1.0), 1.0);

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
        // An infinite y makes the tolerance for f(x) infinite too, so any point would pass for a root
        ck("infinite y", 0, ModAB.modABRoot(x -> x * x * x, 0.0, 3.0, Double.POSITIVE_INFINITY, 1e-14, 1e-3, 200), Double.NaN);
        ck("infinite y", 1, ModAB.modABRoot(x -> x * x * x, 0.0, 3.0, Double.NEGATIVE_INFINITY, 1e-14, 1e-3, 200), Double.NaN);
        ckNear("tolerance for y", ModAB.modABRoot(x -> x * x * x, 0.0, 3.0, 8.0, 0.0, 1e-3, 200), 2.0, 8e-3 / 12.0 * 1.01);

        // --- flat roots, f ~ c*(x - r)^m. Bisection alone takes about 50 evaluations for these. ---
        ckEvals("flat m=3", x -> cube(x - 0.3) * Math.exp(x), -1.0, 2.0, 0.3, 15);
        ckEvals("flat m=9", x -> -cube(cube(x - 0.3)) * Math.exp(x), -1.0, 2.0, 0.3, 15);
        ckEvals("flat m=2", x -> (x - 0.3) * Math.abs(x - 0.3), -1.0, 2.0, 0.3, 12);
        ckEvals("flat m=2.5", x -> Math.signum(x - 0.3) * Math.pow(Math.abs(x - 0.3), 2.5) * Math.exp(x), -1.0, 2.0, 0.3, 20);
        // Rounding these powers to 3 and 1/3 would leave a curved function
        ckEvals("flat m=3.2", x -> Math.signum(x - 0.3) * Math.pow(Math.abs(x - 0.3), 3.2), -1.0, 2.0, 0.3, 10);
        ckEvals("steep m=1/3.2", x -> Math.signum(x - 0.3) * Math.pow(Math.abs(x - 0.3), 0.3125), -1.0, 2.0, 0.3, 10);
        // These look like a pure power from far away, but the root is simple
        ckEvals("flat from far", x -> x * x * x - 0.001, -10.0, 10.0, 0.1, 20);
        ckEvals("nearly flat", x -> cube(x - 0.3) + 1e-3 * (x - 0.3), -11.0, 9.0, 0.3, 20);
        // Infinite residuals far from the root, and subnormal ones
        ckEvals("flat huge", x -> cube(1e110 * (x - 0.3)), -1.0, 2.0, 0.3, 35);
        ck("flat, subnormal", 0, Double.isFinite(ModAB.modABRoot(x -> 1e-318 * cube(x - 0.3), -1.0, 2.0, 0.0)), true);

        // --- steep roots, f(x) - y ~ c*(x - r)^m with m < 1. Without this step, they take 30 to 50 evaluations ---
        for (double m : new double[] { 0.2, 1.0 / 3.0, 0.5, 0.7 }) {
            for (double sign : new double[] { 1.0, -1.0 })
                ckEvals("steep m=" + m, x -> sign * spow(x - 0.3, m) * Math.exp(x), -1.0, 2.0, 0.3, 20);
        }
        // The ordinates are scaled, so their powers do not overflow or underflow
        ckEvals("steep tiny", x -> 1e-300 * Math.cbrt(x - 0.3), -1.0, 2.0, 0.3, 20);
        ckEvals("steep huge", x -> 1e300 * Math.cbrt(x - 0.3), -1.0, 2.0, 0.3, 20);
        // These look steep from far away, but the root is simple
        ckEvals("steep from far", x -> { double t = 1e4 * (x - 0.3); return Math.log(t + Math.sqrt(t * t + 1.0)); }, -1.0, 2.0, 0.3, 25);
        ckEvals("nearly steep", x -> (x - 0.3) / Math.sqrt(Math.abs(x - 0.3) + 1e-3), -1.0, 2.0, 0.3, 25);
        // A nonzero y: the root of f(x) = y is steep, not that of f
        ckEvals("steep, nonzero y", x -> 1.0 + Math.cbrt(x - 0.3), -1.0, 2.0, 0.3, 20, 1.0);

        // --- interpolation keeps a few residual-only steps while the bracket lags ---
        ckBudget(1e-6, 21);
        ckBudget(1e-12, 21);

        System.out.println("Java edge-cases: " + passed + "/" + total + " " + (passed == total ? "PASS" : "FAIL"));
        if (passed != total) System.exit(1);
    }
}
