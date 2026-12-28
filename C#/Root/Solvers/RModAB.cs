using System.Runtime.CompilerServices;

namespace Proektsoft.Root
{
    public static partial class Solver
    {
        // Finds the root of the equation f(x) = 0 in [x1, x2] using the rational modified Anderson-Björck method.
        // It combines bisection, Anderson-Björck and rational interpolation steps to achieve a convergence ratio of 1.87.
        // The function must be continuous and have opposite signs at the ends of the bracket.
        [MethodImpl(MethodImplOptions.NoInlining)] // Inlined into a hot caller, it leaves its helpers as calls
        public static double RModAB(Func<double, double> f, double x1, double x2, out ReturnCode returnCode,
            double aTol = 1e-14, double rTol = 1e-14)
        {
            returnCode = ReturnCode.Invalid;
            if (!Initialize(f, x1, x2, aTol, rTol, out Node p1, out Node p2, out var F))
                return double.NaN;

            returnCode = ReturnCode.Success;
            if (p1.Y == 0.0) return p1.X;
            if (p2.Y == 0.0) return p2.X;
            // The bracket: b is the point evaluated last and a is the opposite end. They are copies,
            // because p1 and p2 were passed by reference and cannot be kept in registers.
            Node a = p1, b = p2;
            // The points dropped last beyond a and b. A side that has none yet takes it at infinity.
            Node a0 = new(double.NegativeInfinity, a.Y), b0 = new(double.PositiveInfinity, b.Y);
            var isAB = false;
            var weight = 1.0; // Anderson-Björck weight of a. The latest point b is never scaled.
            var margin = 1.0; // Reduces the deviation allowed by the switching test: halved on each return to bisection
            var threshold = 0.0; // Bracket width that bisection would have reached, times 4
            var slowSteps = 0; // Steps in a row that lag behind, with the residual dropping 4 times
            var fastSteps = 0; // The same, dropping 42 times
            for (var i = 1; i <= MaxIterations; ++i)
            {
                var x = 0.5 * a.X + 0.5 * b.X; // Evaluate bracket midpoint
                if (isAB)
                {
                    var xs = RationalStep(a, b, a0, b0, weight);
                    if (IsInside(xs, a, b))
                        x = xs; // Otherwise, the step has overflowed or underflowed so keep the midpoint
                }
                var eps = aTol + rTol * Math.Abs(x);
                var width = Math.Abs(a.X - b.X);
                if (width <= eps)
                    return x;

                var h = 0.5 * eps;
                var closing = Math.Min(Math.Abs(x - a.X), Math.Abs(x - b.X)) <= h;
                if (closing)
                {
                    x = ClosingStep(x, a, b, a0, eps, ref threshold);
                    if (x == a.X || x == b.X) // There are no numbers left inside the bracket
                        break;
                }
                var y = F(x);
                if (y == 0.0)
                    return x;

                if (double.IsNaN(y))
                {
                    returnCode = ReturnCode.Invalid;
                    return double.NaN;
                }
                var switching = !isAB && IsNearLinear(a.Y, b.Y, y, margin);
                if ((b.Y < 0.0) == (y < 0.0)) // The same sign: neither of them is zero or NaN
                {
                    if (isAB) // a is retained once more: evaluate Anderson-Björck weight
                    {
                        var m = 1.0 - y / b.Y;
                        weight *= m > 0.0 ? m : 0.5;
                    }
                    b0 = b;
                }
                else
                {
                    a0 = b0; b0 = a; a = b;
                    weight = 1.0;
                }
                b = new Node(x, y);
                if (switching)
                {
                    isAB = true;
                    threshold = Math.Min(width, double.MaxValue);
                }
                else if (isAB)
                {
                    // Return to bisection if the bracket lags behind, unless the residual drops 42
                    // times for up to 7 steps, or 4 times for up to 3 steps. A closing step that lags
                    // behind always returns. Each return makes the next switch stricter.
                    if (Math.Abs(b.X - a.X) <= threshold)
                        slowSteps = fastSteps = 0;
                    else
                    {
                        // The smaller residual of the bracket before this step. Its ends are now a and b0.
                        var yMin = Math.Min(Math.Abs(a.Y), Math.Abs(b0.Y));
                        var yAbs = Math.Abs(y);
                        if (closing ||
                            !(42.0 * yAbs < yMin && ++fastSteps <= 7 ||
                               4.0 * yAbs < yMin && ++slowSteps <= 3))
                        {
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
            var xMax = Math.MaxMagnitude(a.X, b.X);
            if (Math.Abs(a.X - b.X) <= aTol + rTol * Math.Abs(xMax))
                return xMax;

            returnCode = ReturnCode.MaxIterationsExceeded;
            return double.NaN;
        }

        // Checks if x is within the bracket, ends included.
        //  The order of a and b does not matter. False for NaN.
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private static bool IsInside(double x, Node a, Node b) =>
            a.X < b.X ? 
            a.X <= x && x <= b.X: 
            b.X <= x && x <= a.X;

        // Closing step: x falls within eps/2 of an end of the bracket.
        // Step inside from that end, to get to the other side of the root.
        // At b, the step is eps/2. Returns an end of the bracket
        // if there are no numbers inside.
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private static double ClosingStep(double x, Node a, Node b, Node a0, double eps, ref double threshold)
        {
            var h = 0.5 * eps;
            var dx = a.X - b.X;
            if (Math.Abs(x - a.X) <= h)
            {
                // At the retained end a, it is the step of the secant through a and the point dropped
                // beyond it, if that is longer and ends at least eps/2 before b. Otherwise only a step
                // that falls on a itself is moved.
                var abs_aY = Math.Abs(a.Y);
                var u = Math.Abs(a.X - a0.X) * (abs_aY / (Math.Abs(a0.Y) - abs_aY));
                var isLonger = u > h && u < Math.Abs(dx) - h;
                if (!isLonger && x != a.X)
                    return x;

                x = a.X - Math.CopySign(isLonger ? u : h, dx);
                threshold = Math.Min(threshold, eps); // If a is just flat: bisect
            }
            else
                x = b.X + Math.CopySign(h, dx);

            if (x != a.X && x != b.X)
                return x;

            // eps/2 is lost to rounding: take the next number inside
            var opposite = x == a.X ? b.X : a.X;
            return opposite > x ? Math.BitIncrement(x) : Math.BitDecrement(x);
        }

        // Compares the midpoint value y3 with that of the chord. The more symmetric the bracket, the
        // larger the allowed deviation. Infinite values fail the test.
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private static bool IsNearLinear(double y1, double y2, double y3, double margin)
        {
            var dy = y2 - y1;
            var ym = 0.5 * (y1 + y2);
            var r = 1.0 - Math.Abs(ym / dy);
            var k = margin * r * r;
            return double.IsFinite(dy) && 
                   Math.Abs(ym - y3) < k * Math.Abs(ym) + k * Math.Abs(y3);
        }

        // Root of f(x) = (x - r)/(p*x² + q*x + s) through a, b (with the weight of a) and the dropped
        // points a0, b0. A point at infinity turns it into the 3-point model with p = 0. Distances
        // are relative to the bracket width and ordinates to fa - fb, so the scale does not matter.
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private static double RationalStep(Node a, Node b, Node a0, Node b0, double weight)
        {
            var fa = a.Y * weight;
            var fb = b.Y;
            // Measure from the end with the smaller ordinate:
            // the step is at most w/2 and loses no digits
            if (Math.Abs(fa) < Math.Abs(fb)) 
                (a, b, a0, b0, fa, fb) = (b, a, b0, a0, fb, fa);

            var w = a.X - b.X;
            var k = 1.0 / (fa - fb);
            var yb = fb * k; // Always falls within [-1/2, 0)
            var step = w * yb; // The secant step. It cannot overflow.
            if (!double.IsNormal(yb)) // fa - fb or fb * k is out of range
            {
                if (k == 0.0) // fa - fb is infinite: halve the ordinates. An infinite one gives bisection.
                    return double.IsInfinity(fa) ? 
                        double.NaN : 
                        b.X - w * (0.5 * fb / (0.5 * fa - 0.5 * fb));

                if (!double.IsFinite(k)) // fa - fb is subnormal: plain secant
                    return b.X - w * (fb / (fa - fb));

                var t = w * k; // fb * k has underflowed: multiply by the width first
                if (double.IsFinite(t))
                    step = t * fb;
            } 
            var u = w / (b.X - b0.X);
            var v = w / (a0.X - a.X); // Evaluates 0 for a point at infinity
            var dy = a.Y - b.Y;
            var db = dy - (b.Y - b0.Y) * u;
            var da = (a0.Y - a.Y) * v - dy;
            // The curvature does not change sign: da and db have the same sign
            if (u == 0.0 || v == 0.0 || SameSign(da, db))
            {
                var ya = fa * k;
                var ya0 = a0.Y * k;
                var yb0 = b0.Y * k;
                var A = ya0 * u * (1.0 + v);
                var B = yb0 * v * (1.0 + u);
                var dya = ya - ya0;
                // The step in units of the secant step
                var s = -(B * dya * (1.0 + v) + A * (ya - yb0)) /
                    (B * (yb * dya * v + ya0) + A * (ya * (yb0 - yb) * u + yb0));

                if (double.IsFinite(s)) // Otherwise, keep the secant step
                    step *= Math.Clamp(s, 0.3, 1.7);
            }
            return b.X - step;
        }
    }
}