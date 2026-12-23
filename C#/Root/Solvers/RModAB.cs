using System.Runtime.CompilerServices;

namespace Proektsoft.Root
{

    public static partial class Solver
    {
        // A point of the bracket. Y is always the true residual. F is the ordinate for the
        // Anderson-Björck steps: it starts equal to Y and is scaled while the point is retained.
        // Points dropped from the bracket use only X and Y.
        private struct Point(double x, double y)
        {
            public double X = x, Y = y, F = y;

            // Secant through the scaled ordinates F.
            [MethodImpl(MethodImplOptions.AggressiveInlining)]
            public static double SafeSecant(Point p1, Point p2)
            {
                var a = Math.Abs(p1.F);
                var b = Math.Abs(p2.F);
                var den = a + b;
                if (!(den > 0.0))
                    return SafeMidpoint(p1, p2);

                if (double.IsInfinity(den))
                {
                    if (double.IsInfinity(a) || double.IsInfinity(b))
                        return SafeMidpoint(p1, p2);

                    a *= 0.5;
                    b *= 0.5;
                    den = a + b;
                }
                var x = (b / den) * p1.X + (a / den) * p2.X;
                return x < p1.X ? p1.X : x > p2.X ? p2.X : x;
            }

            [MethodImpl(MethodImplOptions.AggressiveInlining)]
            public static double SafeMidpoint(Point p1, Point p2) =>
                0.5 * p1.X + 0.5 * p2.X;
        }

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
            if (!Initialize(f, x1, x2, aTol, rTol, out Node n1, out Node n2, out var F))
            {
                returnCode = ReturnCode.Invalid;
                return double.NaN;
            }
            returnCode = ReturnCode.Success;
            if (n1.Y == 0.0) return n1.X;
            if (n2.Y == 0.0) return n2.X;
            Point p1 = new(n1.X, n1.Y), p2 = new(n2.X, n2.Y);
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
            Point pL = new(double.NaN, double.NaN), pR = pL;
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
                    if (CurvatureChangesSign(pL, p1, p2, pR))
                        x3 = Point.SafeSecant(p1, p2);
                    else
                    {
                        if (!double.IsNaN(pL.X) && !double.IsNaN(pR.X))
                            x3 = RationalStep4(p1, p2, pL, pR);
                        else
                            x3 = lastMoved == LEFT ?
                                RationalStep3(p1, p2, pL) :
                                RationalStep3(p1, p2, pR);

                        // This lower bound covers both rational branches.
                        // It must run before the width test and endpoint reuse.
                        x3 = EnforceLowerBound(x3, p1.X);
                    }
                    // Any of these steps can underflow onto an endpoint, not only the secant.
                    x3 = RecoverUnderflowedSecant(x3, p1, p2);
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
                    x3 = Point.SafeMidpoint(p1, p2);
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
                            // Start from the true residuals: F can be scaled from an earlier AB phase.
                            p1.F = p1.Y;
                            p2.F = p2.Y;
                        }
                    }
                }
                var p3 = new Point(x3, y3);
                if (isAB) // Anderson-Björck step
                {
                    double y1 = p1.Y, y2 = p2.Y; // True residuals of the bracket before the update.
                    if (SameSign(y1, y3))
                    {
                        if (sideMoved == LEFT)
                            p2.F *= GetABFactor(p3, p1); // Apply Anderson-Björck factor to the right side
                        else if (!switching || Math.Abs(y3) <= PlateauRatio * Math.Abs(y1))
                            sideMoved = LEFT; // A switching bisection on a plateau starts the AB phase afresh.

                        if (x3 != p1.X)
                            pL = p1;

                        p1 = p3; 
                        lastMoved = LEFT;
                    }
                    else
                    {
                        if (sideMoved == RIGHT)
                            p1.F *= GetABFactor(p3, p2); // Apply Anderson-Björck factor to the left side
                        else if (!switching || Math.Abs(y3) <= PlateauRatio * Math.Abs(y2))
                            sideMoved = RIGHT; // A switching bisection on a plateau starts the AB phase afresh.

                        if (x3 != p2.X)
                            pR = p2;

                        p2 = p3; 
                        lastMoved = RIGHT;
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
                    pL = p1; 
                    p1 = p3; 
                    lastMoved = LEFT;
                }
                else
                {
                    pR = p2; 
                    p2 = p3; 
                    lastMoved = RIGHT;
                }
            }
            returnCode = ReturnCode.MaxIterationsExceeded;
            return double.NaN;
        }

        // The rational steps already apply the upper bound; this adds the lower one.
        // Equal endpoints, signed zero and NaN pass through unchanged.
        private static double EnforceLowerBound(double x, double left) =>
            x < left ? left : x;

        // A tiny secant weight can round to zero even when its displacement is
        // representable. Then near + far rounds to far and the proposal x lands
        // on an endpoint. Divide the width first and measure from the nearer
        // endpoint. Returns x unchanged unless this gives a point strictly
        // inside (p1.X, p2.X).
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private static double RecoverUnderflowedSecant(double x, Point p1, Point p2)
            => x == p1.X || x == p2.X ? RecoverFromEndpoint(x, p1, p2) : x;

        // Rarely reached, so it is kept out of the loop to leave more registers for it.
        [MethodImpl(MethodImplOptions.NoInlining)]
        private static double RecoverFromEndpoint(double x, Point p1, Point p2)
        {
            double a = Math.Abs(p1.F), b = Math.Abs(p2.F);
            double near = Math.Min(a, b), far = Math.Max(a, b);
            if (near > 0 && double.IsFinite(far) && near / far == 0)
            {
                double d = ((p2.X - p1.X) / far) * near;
                double retry = a < b ? p1.X + d : p2.X - d;
                if (p1.X < retry && retry < p2.X) return retry;
            }
            return x;
        }

        // Root of the linear-fractional model  f(x) = (x - r) / (p*x + q)  through the bracket
        // p1, p2 and a third point p3 outside it. The bracket ordinates y1, y2 are the AB-scaled F
        // and y3 is the true residual Y of the dropped endpoint. The model fits
        // both nearly-quadratic shapes and functions with a pole; for a straight line it gives the
        // secant point. With w = x2 - x1, u = x3 - x1 and the residuals relative to y2,
        // q1 = y1/y2 and q3 = y3/y2 (so the step does not depend on the scale of f), and
        // c = 1 - q1 > 1, the root is
        //     r = x1 + t,   t = w*u*q1*(q3 - 1) / (w*(q3 - q1) - u*q3*c),
        // two divisions per step, 1/y2 and this one. The AB secant point is xs = x1 - w*q1/c and
        // its distance to the nearer endpoint is d = w*min(|q1|, 1)/c. The step is kept within
        // 0.7*d of xs (on a plateau the model degenerates towards a step function), so it stays
        // at least 0.3*d inside the bracket. Multiplied by c, the test reads
        //     |t*c + w*q1| <= 0.7*w*min(|q1|, 1),
        // with no division. A step outside it is clamped to xs ± 0.7*d on the side the model
        // points to; this did better than the AB secant in randomized-bracket tests and on
        // 200,000 random functions, where factors 0.6 to 0.9 differed little.
        // A non-finite 1/y2 (a zero or subnormal y2) or a non-finite t (overflow in its terms, or a
        // NaN third point when no endpoint was dropped on that side yet) falls back to the AB
        // secant. A step that rounds onto x2 returns x2. Its residual is already stored, so the
        // caller reuses it instead of evaluating f; the closing step may first move the point to
        // x2 - eps/2.
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private static double RationalStep3(Point p1, Point p2, Point p3)
        {
            var k = 1.0 / p2.F;
            if (!double.IsFinite(k))
                return Point.SafeSecant(p1, p2);

            double q1 = p1.F * k, q3 = p3.Y * k;
            var c = 1.0 - q1;
            double w = p2.X - p1.X, u = p3.X - p1.X;
            var D = w * (q3 - q1) - u * q3 * c;
            var t = w * u * q1 * (q3 - 1.0) / D;
            if (!double.IsFinite(t))
                return Point.SafeSecant(p1, p2);

            var a = Math.Abs(q1);
            var lim = 0.7 * (a < 1.0 ? w * a : w); // c * 0.7 * d
            var dev = t * c + w * q1;              // c * (x - xs)
            // Clamp: t = ts ± 0.7*d.
            if (Math.Abs(dev) > lim)
                t = (Math.CopySign(lim, dev) - w * q1) / c;

            var x = p1.X + t;
            // Rounding can put x on x2 when the bracket is a few ulps wide.
            return x < p2.X ? x : p2.X;
        }

        // Root of the model  f(x) = (x - r) / (p*x² + q*x + s)  through the bracket p1, p2 and the
        // endpoints dropped on each side, pL = (xl, yl) left of it and pR = (xr, yr) right of it. As
        // in RationalStep3, the bracket ordinates y1, y2 are the AB-scaled F and yl, yr are the true
        // residuals Y. The model contains the 3-point one (p = 0) and the secant, so it is exact
        // for them too. Through the four latest iterates such a model has order 1.928
        // (t⁴ = t³ + t² + t + 1) against 1.839 for three; here the dropped endpoints can be older.
        // With h = 1/f, the condition that (x - r)*h is a quadratic gives
        //     r = x1 + h[x2, xl, xr] / h[x1, x2, xl, xr].
        // The root does not change when all h are multiplied by one factor. With the residuals
        // relative to y2 as in RationalStep3 (q1 = y1/y2, ql = yl/y2, qr = yr/y2, c = 1 - q1) and h
        // multiplied by q1*ql*qr, every h becomes a product of q's and needs no division. With the
        // distances u = (x1 - xl)/w and v = (xr - x2)/w in units of w = x2 - x1, this is r = x1 + t,
        //     A = qr*(ql*c*u + ql - q1),   B = ql*(q1*(1 - qr) + qr*c*v),
        //     C = q1*(ql*(1 - qr)*(1 + u) + qr*(1 - ql)*v),
        //     t = w*C*u*(1 + v) / (B*u*(1 + u) + A*v*(1 + v)),
        // where -A and B are the left and right second divided differences of h, scaled. Three
        // divisions: 1/y2 and 1/w, which are independent, and the one for t. The distances are taken
        // in units of w so that the products of up to four of them do not underflow or overflow for
        // brackets far from 1 in size (with w itself, the step broke when x was scaled by 2^±300).
        // The step is clamped as in RationalStep3, within 0.7 of the distance from the AB secant point
        // to the nearer endpoint.
        // On the 101 benchmark problems: 1844 evaluations against 1870 with three points; on
        // 200,000 random functions -0.76 %, with no failures, and on random sub-brackets -1.2 %.
        // A non-finite 1/y2 or t (a zero or subnormal y2 after AB scaling, or overflow) falls back to
        // the AB secant.
        // The dropped endpoints can lie from 1e-16 to 1e15 bracket widths away (u, v). A point very
        // close to the bracket makes the divided difference sensitive to errors in f, but the 3-point
        // step has the same exposure through the same point, and the clamp bounds the damage; a very
        // distant point fixes only the model's far-field behaviour (p -> 0 as xr -> infinity while
        // f(xr) stays away from 0), so the step tends to the 3-point one through the other dropped
        // endpoint. Guards that skip such points (u or v outside [1e-8, inf),
        // [1e-4, inf), [0, 1e4], [1e-6, 1e6], ...) were neutral or worse on the benchmark, on random
        // brackets and functions, and on the benchmark with noise of 1e-14 to 1e-8 added to f.
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private static double RationalStep4(Point p1, Point p2, Point pL, Point pR)
        {
            var k = 1.0 / p2.F;
            if (!double.IsFinite(k))
                return Point.SafeSecant(p1, p2);

            double q1 = p1.F * k, ql = pL.Y * k, qr = pR.Y * k;
            var c = 1.0 - q1;
            var w = p2.X - p1.X;
            var s = 1.0 / w;
            double u = (p1.X - pL.X) * s, v = (pR.X - p2.X) * s;
            var A = qr * (ql * c * u + (ql - q1));
            var qr1 = 1.0 - qr;
            var u1 = 1.0 + u;
            var v1 = 1.0 + v;
            var B = ql * (q1 * qr1 + qr * c * v);
            var C = q1 * (ql * qr1 * u1 + qr * (1.0 - ql) * v);
            var t = w * C * u * v1 / (B * u * u1 + A * v * v1);
            if (!double.IsFinite(t))
                return Point.SafeSecant(p1, p2);

            var a = Math.Abs(q1);
            var lim = 0.7 * (a < 1.0 ? w * a : w); // c * 0.7 * d, see RationalStep3
            var dev = t * c + w * q1;              // c * (x - xs)
            if (Math.Abs(dev) > lim)
                t = (Math.CopySign(lim, dev) - w * q1) / c;

            var x = p1.X + t;
            return x < p2.X ? x : p2.X;
        }

        // True if the second divided differences on the left (pL, p1, p2) and on the right
        // (p1, p2, pR) have opposite signs: an inflection within the bracket, where a model with
        // one-signed curvature does worse than the secant. All ordinates are true residuals Y. Scaled
        // by positive factors, the differences are
        //     dl = (f2 - f1)*(x1 - xl) - (f1 - fl)*(x2 - x1),
        //     dr = (fr - f2)*(x2 - x1) - (f2 - f1)*(xr - x2),
        // so only their signs are compared, with no division or product of the two.
        // False when pL or pR is NaN (no endpoint dropped on that side yet).
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private static bool CurvatureChangesSign(Point pL, Point p1, Point p2, Point pR)
        {
            double dy = p2.Y - p1.Y, w = p2.X - p1.X;
            var dl = dy * (p1.X - pL.X) - (p1.Y - pL.Y) * w;
            var dr = (pR.Y - p2.Y) * w - dy * (pR.X - p2.X);
            return (dl < 0.0 && dr > 0.0) || (dl > 0.0 && dr < 0.0);
        }

        // Anderson-Björck factor for the retained endpoint, when the new point p3 replaces p on
        // the same side as before: the true residual of p3 against the scaled ordinate of p.
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private static double GetABFactor(Point p3, Point p)
        {
            var m = 1.0 - p3.Y / p.F;
            return m > 0.0 ? m : 0.5;
        }
    }
}