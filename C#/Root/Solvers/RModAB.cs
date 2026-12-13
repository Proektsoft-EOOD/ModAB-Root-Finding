using System.Runtime.CompilerServices;

namespace Proektsoft.Root
{

    public static partial class Solver
    {
        // The Anderson-Björck phase adds two changes:
        //     1. Rational correction: the AB secant is corrected for curvature by a 4-point rational
        //        model through the AB-scaled bracket and the endpoints last dropped on each side
        //        (3 points, with the endpoint most recently dropped, while one side has none yet),
        //        with the step kept within 0.7 of the distance from the AB secant point to the
        //        nearer endpoint. The plain AB secant is used when the curvature changes sign within
        //        the bracket.
        //     2. Closing step: an AB point is kept at least eps/2 away from the endpoint that was
        //        just evaluated, so that one-sided convergence still closes the bracket.
        public static double RModAB(Func<double, double> f, double x1, double x2, out ReturnCode returnCode,
            double aTol = 1e-14, double rTol = 1e-14)
        {
            if (!Initialize(f, x1, x2, aTol, rTol, out Node p1, out Node p2, out var F))
            {
                returnCode = ReturnCode.Invalid;
                return double.NaN;
            }
            returnCode = ReturnCode.Success;
            // p1.Y and p2.Y always hold the true residuals at the endpoints of the bracket.
            if (p1.Y == 0.0)
                return p1.X;
            if (p2.Y == 0.0)
                return p2.X;

            // The Anderson-Björck corrected ordinates, used only on the AB path.
            double f1 = 0.0, f2 = 0.0;
            var isAB = false;
            var sideMoved = 0; // The side that was moved on the previous Anderson-Björck step.
            const int LEFT = -1, RIGHT = 1;
            const double C = 2.0;
            var fallbackThreshold = 0.0; // The threshold for switching back to the bisection method.
            // A switching bisection whose midpoint reduces the residual of the replaced endpoint by less
            // than 1 % lies on a plateau; the first AB step is then not rescaled.
            const double PlateauRatio = 0.99;
            // Each return from AB to bisection halves the margin of the switching test, so that
            // borderline switches are rejected after unsuccessful AB phases. Halving by a product
            // is exact, as ScaleB by -fallbacks was.
            var margin = 1.0;
            const int MaxResidualSteps = 3; // Max consecutive AB steps kept by a 4x smaller residual alone.
            var residualSteps = 0;
            var lastMoved = 0; // The endpoint set by the last evaluation: LEFT, RIGHT or 0 for none.
            // The last endpoints dropped on each side.
            double xl = double.NaN, yl = double.NaN, xr = double.NaN, yr = double.NaN;
            for (var i = 1; i <= MaxIterations; ++i)
            {
                var dx = p2.X - p1.X;
                double x3, eps;
                if (isAB)
                {
                    // Rational correction through both dropped endpoints (4 points), or through the
                    // one dropped by the last update while the other side has none yet (3 points),
                    // or the A&B secant when the curvature changes sign within the bracket. A missing
                    // endpoint is NaN, which fails the curvature test and the 3-point step, so it
                    // needs no check of its own there. The 4-point model can follow an inflection,
                    // but using it across one (even with a tighter clamp) helped atan/tanh/cubic by
                    // 1-2 % and cost more on sign(x)|x|^q roots and on random sub-brackets.
                    if (CurvatureChangesSign(xl, yl, p1.X, p1.Y, p2.X, p2.Y, xr, yr))
                        x3 = Node.SafeSecant(p1.X, f1, p2.X, f2);
                    else if (!double.IsNaN(xl) && !double.IsNaN(xr))
                        x3 = RationalStep4(p1.X, f1, p2.X, f2, xl, yl, xr, yr);
                    else
                        x3 = lastMoved == LEFT ?
                            RationalStep(p1.X, f1, p2.X, f2, xl, yl) :
                            RationalStep(p1.X, f1, p2.X, f2, xr, yr);

                    eps = aTol + rTol * Math.Abs(x3);
                    // Closing step: when AB converges from one side, its next point lands within eps/2
                    // of the endpoint just evaluated and the bracket does not shrink. A step of eps/2
                    // towards the far side then crosses the root and closes the bracket.
                    var h = 0.5 * eps;
                    if (lastMoved == LEFT)
                    {
                        if (x3 - p1.X < h && p1.X + h < p2.X)
                            x3 = p1.X + h;
                    }
                    else if (p2.X - x3 < h && p2.X - h > p1.X)
                        x3 = p2.X - h;
                }
                else
                {
                    x3 = Node.SafeMidpoint(p1, p2);
                    eps = aTol + rTol * Math.Abs(x3);
                }
                if (dx <= eps)
                    return x3;

                // If x3 got clamped, reuse the true residual stored at the endpoint.
                var y3 = x3 == p1.X ? p1.Y :
                         x3 == p2.X ? p2.Y :
                         F(x3);

                if (!(Math.Abs(y3) > 0.0)) // Exit on zero or NaN
                {
                    if (y3 == 0d)
                        return x3;

                    returnCode = ReturnCode.Invalid;
                    return double.NaN;
                }
                var switching = false; // This bisection switches to AB.
                if (!isAB)
                {
                    var dy = p2.Y - p1.Y;
                    if (double.IsFinite(dy)) // Avoids overflow in the calculations below.
                    {
                        var ym = 0.5 * (p1.Y + p2.Y);
                        var r = 1d - Math.Abs(ym / dy); // Symmetry factor
                        var k = r * r; // Deviation factor
                        if (Math.Abs(ym - y3) < (k * Math.Abs(ym) + k * Math.Abs(y3)) * margin)
                        {   // k·|ym| + k·|y3| cannot overflow; an infinite y3 fails the test.
                            isAB = true;
                            switching = true;
                            fallbackThreshold = C * dx;
                            f1 = p1.Y;
                            f2 = p2.Y;
                        }
                    }
                }
                var p3 = new Node(x3, y3);
                if (isAB) // Anderson-Björck step
                {
                    double y1 = p1.Y, y2 = p2.Y; // True residuals of the bracket before the update.
                    if (SameSign(y1, y3))
                    {
                        if (sideMoved == LEFT)
                            f2 *= GetABFactor(y3, f1); // Apply Anderson-Björck factor to the right side
                        else if (!switching || Math.Abs(y3) <= PlateauRatio * Math.Abs(y1))
                            sideMoved = LEFT; // A switching bisection on a plateau starts the AB phase afresh.

                        if (x3 != p1.X)
                        {
                            xl = p1.X; yl = p1.Y;
                        }
                        p1 = p3; f1 = y3; lastMoved = LEFT;
                    }
                    else
                    {
                        if (sideMoved == RIGHT)
                            f1 *= GetABFactor(y3, f2); // Apply Anderson-Björck factor to the left side
                        else if (!switching || Math.Abs(y3) <= PlateauRatio * Math.Abs(y2))
                            sideMoved = RIGHT; // A switching bisection on a plateau starts the AB phase afresh.

                        if (x3 != p2.X)
                        {
                            xr = p2.X; yr = p2.Y;
                        }
                        p2 = p3; f2 = y3; lastMoved = RIGHT;
                    }
                    // Fallback if AB fails to reduce the bracket width, unless it still shrinks the
                    // residual more than 42 times (2^(1074/200) = 41.4: at this rate the residual
                    // underflows within 200 steps from |y| = 1), or shrinks it more than 4 times for no
                    // more than MaxResidualSteps consecutive steps. Near a root where |f| grows as x²,
                    // a 4x smaller residual halves the distance to the root, as bisection does; with 2x,
                    // the slow one-sided AB steps on such roots were kept (f101: 63 evaluations vs 56).
                    dx = p2.X - p1.X;
                    if (dx > fallbackThreshold)
                    {
                        var yMin = Math.Min(Math.Abs(y1), Math.Abs(y2)); // Best true residual of the bracket
                        var a3 = Math.Abs(y3);
                        if (42 * a3 < yMin)
                        {
                            // Fast residual progress: needs no cap.
                        }
                        else if (residualSteps < MaxResidualSteps && 4 * a3 < yMin)
                            ++residualSteps;
                        else
                        {
                            isAB = false;
                            sideMoved = 0;
                            margin *= 0.5;
                            residualSteps = 0;
                        }
                    }
                    else
                        residualSteps = 0;

                    fallbackThreshold *= 0.5;
                }
                else if (SameSign(p1.Y, y3)) // Bisection step
                {
                    xl = p1.X; yl = p1.Y;
                    p1 = p3; lastMoved = LEFT;
                }
                else
                {
                    xr = p2.X; yr = p2.Y;
                    p2 = p3; lastMoved = RIGHT;
                }
            }
            returnCode = ReturnCode.MaxIterationsExceeded;
            return double.NaN;
        }

        // Root of the linear-fractional model  f(x) = (x - r) / (p*x + q)  through the bracket
        // (x1, y1), (x2, y2) and a third point (x3, y3) outside it. The bracket ordinates are the
        // AB-scaled residuals and y3 is the true residual of the dropped endpoint. The model fits
        // both nearly-quadratic shapes and functions with a pole; for a straight line it gives the
        // secant point. With w = x2 - x1, u = x3 - x1, the residuals scaled exactly by a power
        // of 2, z = y*2^-e(y2) where e(a) is the binary exponent of a (InvPow2), so that |z2| is
        // 1 to 2 in size and the step does not depend on the scale of f, and c = z2 - z1, which
        // has the sign of z2 and |c| = |z1| + |z2|, the root is
        //     r = x1 + t,   t = w*u*z1*(z3 - z2) / (w*(z3 - z1)*z2 - u*z3*c),
        // one division per step. With q = y/y2 in place of z (q1 = y1/y2, q3 = y3/y2), this is
        // t = w*u*q1*(q3 - 1) / (w*(q3 - q1) - u*q3*(1 - q1)), as in the earlier form, which needed
        // a second division for 1/y2. The scaling gives the same t as unscaled residuals wherever
        // those do not underflow or overflow, and is taken from the exponent bits, with no
        // division.
        // The AB secant point is xs = x1 - w*z1/c and its distance to the nearer endpoint is
        // d = w*min(|z1|, |z2|)/|c|. The step is kept within 0.7*d of xs (on a plateau the model
        // degenerates towards a step function), so it stays at least 0.3*d inside the bracket.
        // Multiplied by c, the test reads
        //     |t*c + w*z1| <= 0.7*w*min(|z1|, |z2|),
        // with no division. A step outside it is clamped to xs ± 0.7*d on the side the model
        // points to; this did better than the AB secant in randomized-bracket tests and on
        // 200,000 random functions, where factors 0.6 to 0.9 differed little.
        // A y2 that is zero, at least 2^1023 in size (its factor 2^-1023 is subnormal) or not
        // finite, or a non-finite t (overflow in its terms, or a NaN third point when no endpoint
        // was dropped on that side yet), falls back to the AB secant. A subnormal y2 is scaled
        // exactly by 2^1023. A step that rounds onto x2 returns x2. Its residual is already stored,
        // so the caller reuses it instead of evaluating f; the closing step may first move the
        // point to x2 - eps/2.
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private static double RationalStep(double x1, double y1, double x2, double y2, double x3, double y3)
        {
            var a = Math.Abs(y2);
            if (!(a > 0.0 && a < MaxScalable))
                return Node.SafeSecant(x1, y1, x2, y2);

            var sy = InvPow2(y2); // Exact scale factor for f.
            double z1 = y1 * sy, z2 = y2 * sy, z3 = y3 * sy;
            var c = z2 - z1;
            double w = x2 - x1, u = x3 - x1;
            var D = w * (z3 - z1) * z2 - u * z3 * c;
            var t = w * u * z1 * (z3 - z2) / D;
            if (!double.IsFinite(t))
                return Node.SafeSecant(x1, y1, x2, y2);

            double a1 = Math.Abs(z1), a2 = Math.Abs(z2);
            var lim = 0.7 * w * (a1 < a2 ? a1 : a2); // |c| * 0.7 * d
            var dev = t * c + w * z1;                // c * (x - xs)
            // Clamp: t = ts ± 0.7*d.
            if (Math.Abs(dev) > lim)
                t = (Math.CopySign(lim, dev) - w * z1) / c;

            var x = x1 + t;
            // Rounding can put x on x2 when the bracket is a few ulps wide.
            return x < x2 ? x : x2;
        }

        // Root of the model  f(x) = (x - r) / (p*x² + q*x + s)  through the bracket (x1, y1), (x2, y2)
        // and the endpoints dropped on each side, (xl, yl) left of it and (xr, yr) right of it. The
        // bracket ordinates are the AB-scaled residuals and yl, yr are true residuals, as in
        // RationalStep. The model contains the 3-point one (p = 0) and the secant, so it is exact
        // for them too. Through the four latest iterates such a model has order 1.928
        // (t⁴ = t³ + t² + t + 1) against 1.839 for three; here the dropped endpoints can be older.
        // With h = 1/f, the condition that (x - r)*h is a quadratic gives
        //     r = x1 + h[x2, xl, xr] / h[x1, x2, xl, xr].
        // With the origin at x1, the recurrence h[x1, x2, xl, xr] = (N - M)/(xr - x1), where
        // N = h[x2, xl, xr] and M = h[x1, x2, xl], gives r = x1 + t with
        //     t = (xr - x1)*N / (N - M).
        // With N and M multiplied by their common denominators, and with U = x1 - xl, V = xr - x2,
        // w = x2 - x1,
        //     n = yl*(y2 - yr)*(x2 - xl) + yr*V*(y2 - yl),
        //     m = U*yl*(y1 - y2) + w*y2*(y1 - yl),
        //     g = n*U*w*y1,
        //     t = (xr - x1)*g / (g - m*V*yr*(xr - xl)),
        // one division in all. g and the subtracted term are products of three residuals and three
        // distances, and the root does not change when all residuals are multiplied by one factor
        // and all distances by another. The residuals are therefore scaled by 2^-e(y2) and the
        // distances in g and in the subtracted term by 2^-e(w), where e(a) is the binary exponent
        // of a, so that |y2| and w become 1 to 2 in size and the products do not underflow or
        // overflow for brackets or residuals far from 1 in size (unscaled, the benchmark took 48 %
        // more evaluations with x scaled by 2^-300, and 34 % more with x and f both scaled by
        // 2^-150). (xr - x1) is not scaled, so t needs no scaling back. Scaling by a power of 2 is
        // exact, so the step is the same as unscaled wherever that does not underflow or overflow.
        // The factors are taken from the exponent bits (InvPow2), as in RationalStep: the earlier
        // form, with the residuals relative to y2 (q = y/y2) and the distances in units of w,
        // needed two divisions before the one for t.
        // The step is clamped as in RationalStep, within 0.7 of the distance from the AB secant point
        // to the nearer endpoint, with the same test, which needs no division.
        // On the 101 benchmark problems: 1840 evaluations (1844 with the earlier forms of both
        // steps, which round differently). Measured with the earlier forms: 1870 with three points
        // only, and against that -0.76 % on 200,000 random functions, with no failures, and -1.2 %
        // on random sub-brackets. With x, f or both scaled by 2^k for |k| <= 300, the count on the
        // benchmark stays at 1840.
        // A y2 that is zero, at least 2^1023 in size (its factor 2^-1023 is subnormal) or not
        // finite, and a non-finite t (overflow), fall back to the AB secant. A subnormal y2 is
        // scaled exactly by 2^1023.
        // The dropped endpoints can lie from 1e-16 to 1e15 bracket widths away (U/w, V/w). A point
        // very close to the bracket makes the divided difference sensitive to errors in f, but the
        // 3-point step has the same exposure through the same point, and the clamp bounds the
        // damage; a very distant point fixes only the model's far-field behaviour (p -> 0 as
        // xr -> infinity while f(xr) stays away from 0), so the step tends to the 3-point one
        // through the other dropped endpoint. Guards that skip such points (U/w or V/w outside
        // [1e-8, inf), [1e-4, inf), [0, 1e4], [1e-6, 1e6], ...) were neutral or worse on the
        // benchmark, on random brackets and functions, and on the benchmark with noise of 1e-14 to
        // 1e-8 added to f.
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private static double RationalStep4(double x1, double y1, double x2, double y2,
            double xl, double yl, double xr, double yr)
        {
            var a = Math.Abs(y2);
            if (!(a > 0.0 && a < MaxScalable))
                return Node.SafeSecant(x1, y1, x2, y2);

            var w = x2 - x1;
            double sy = InvPow2(y2), sx = InvPow2(w); // Exact scale factors for f and x.
            double z1 = y1 * sy, z2 = y2 * sy, zl = yl * sy, zr = yr * sy;
            double W = w * sx, U = (x1 - xl) * sx, V = (xr - x2) * sx;
            var n = zl * (z2 - zr) * ((x2 - xl) * sx) + zr * V * (z2 - zl);
            var m = U * zl * (z1 - z2) + W * z2 * (z1 - zl);
            var g = n * (U * W * z1);
            var t = (xr - x1) * g / (g - m * (V * zr * ((xr - xl) * sx)));
            if (!double.IsFinite(t))
                return Node.SafeSecant(x1, y1, x2, y2);

            var c = z2 - z1;
            double a1 = Math.Abs(z1), a2 = Math.Abs(z2);
            var lim = 0.7 * w * (a1 < a2 ? a1 : a2); // |c| * 0.7 * d, see RationalStep
            var dev = t * c + w * z1;                // c * (x - xs)
            if (Math.Abs(dev) > lim)
                t = (Math.CopySign(lim, dev) - w * z1) / c;

            var x = x1 + t;
            return x < x2 ? x : x2;
        }

        // True if the second divided differences on the left (xl, x1, x2) and on the right
        // (x1, x2, xr) have opposite signs: an inflection within the bracket, where a model with
        // one-signed curvature does worse than the secant. Scaled by positive factors, they are
        //     pl = (f2 - f1)*(x1 - xl) - (f1 - fl)*(x2 - x1),
        //     pr = (fr - f2)*(x2 - x1) - (f2 - f1)*(xr - x2),
        // so only their signs are compared, with no division or product of the two.
        // False when xl or xr is NaN (no endpoint dropped on that side yet).
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private static bool CurvatureChangesSign(double xl, double yl, double x1, double y1,
            double x2, double y2, double xr, double yr)
        {
            double dy = y2 - y1, w = x2 - x1;
            var pl = dy * (x1 - xl) - (y1 - yl) * w;
            var pr = (yr - y2) * w - dy * (xr - x2);
            return (pl < 0.0 && pr > 0.0) || (pl > 0.0 && pr < 0.0);
        }

        // 2^1023: from this size up, the factor 2^-1023 of InvPow2 would be subnormal.
        private const double MaxScalable = 8.98846567431158E+307;

        // 2^-e for a = m*2^e with 1 <= |m| < 2, from the exponent bits of a: exact, with no
        // division. Valid for a normal a below 2^1023 in size; for a subnormal a it gives 2^1023,
        // which still scales a exactly.
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private static double InvPow2(double a) =>
            BitConverter.Int64BitsToDouble(0x7FE0_0000_0000_0000L -
                (BitConverter.DoubleToInt64Bits(a) & 0x7FF0_0000_0000_0000L));

        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private static double GetABFactor(double y3, double yMoved)
        {
            var m = 1.0 - y3 / yMoved;
            return m > 0.0 ? m : 0.5;
        }
    }
}