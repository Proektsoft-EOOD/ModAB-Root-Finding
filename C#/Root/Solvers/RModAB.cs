using System.Runtime.CompilerServices;

namespace Proektsoft.Root
{
    public static partial class Solver
    {
        // Finds the root of the equation f(x) = 0 in [x1, x2] using the rational modified Anderson-Björck method.
        // It combines bisection, Anderson-Björck and rational interpolation steps to achieve a convergence ratio of 1.87.
        // If the root is flat or steep, f(x) ~ c*(x - r)^m, the same steps are applied to sign(f)*|f|^(1/m), which is not.
        // The function must be continuous and have opposite signs at the ends of the bracket.
        [MethodImpl(MethodImplOptions.NoInlining)] // Inlined into a hot caller, it leaves its helpers as calls
        public static double RModAB(Func<double, double> f, double x1, double x2, out ReturnCode returnCode,
            double aTol = 1e-14, double rTol = 1e-14)
        {
            returnCode = ReturnCode.Invalid;
            if (!Initialize(f, x1, x2, aTol, rTol, out Node p1, out Node p2))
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
            var power = 1.0; // Exponent 1/m of the ordinates. Less than 1 while solving for a flat root and more for a steep one.
            var logScale = 0.0; // Large exponents need scaling of the ordinates, against overflow
            var flatRoot = new FlatRootDetector(); // Finds this exponent from the bisection steps in a row
            var steepRoot = new SteepRootDetector(); // The same for m < 1, from the slow interpolation steps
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
                var y = EvaluateAndCount(f, x);
                if (y == 0.0)
                    return x;

                if (double.IsNaN(y))
                {
                    returnCode = ReturnCode.Invalid;
                    return double.NaN;
                }
                var switching = false;
                if (isAB)
                {
                    if (power != 1.0)
                        y = Power(y, power, logScale);
                }
                else if (IsNearLinear(a.Y, b.Y, y, margin))
                    switching = true;
                else if (CanBePower(a.Y, b.Y, y))
                {
                    power = flatRoot.Power(a.Y, b.Y, b0.Y, y, margin);
                    switching = power != 1.0;
                }
                else
                    flatRoot.Reset();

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
                    flatRoot.Reset();
                    threshold = Math.Min(width, double.MaxValue);
                }
                else if (isAB)
                {
                    // The smaller residual of the bracket before this step. Its ends are now a and b0.
                    var yMin = Math.Min(Math.Abs(a.Y), Math.Abs(b0.Y));
                    var yAbs = Math.Abs(y);
                    var isLagging = !(Math.Abs(b.X - a.X) <= threshold);
                    // At a steep root, the steps are slow, but the bracket does not lag behind. A lagging step
                    // is not checked: a switch there would renew the limits below and weaken the worst case.
                    if (power == 1.0 && 6.0 * yAbs > yMin && !closing && !isLagging)
                    {
                        power = steepRoot.Power(a, b, b0, margin);
                        switching = power > 1.0;
                    }
                    if (switching)
                    {
                        weight = 1.0;
                        slowSteps = fastSteps = 0;
                        threshold = 0.5 * Math.Abs(b0.X - a.X);
                    }
                    else
                    {
                        // Return to bisection if the bracket lags behind, unless the residual drops 42
                        // times for up to 7 steps, or 4 times for up to 3 steps. A closing step that lags
                        // behind always returns. Each return makes the next switch stricter.
                        // The limits apply to the transformed residuals at a flat root. The true ones drop m
                        // times faster in digits, so they would let the bracket lag for too long.
                        // The power is wrong if the residual does not even halve at a flat root, or drop 8
                        // times at a steep one. In the second case, the interpolation goes on without it,
                        // unless the bracket lags behind.
                        var isWrongPower = power != 1.0 && (power < 1.0 ? 2.0 : 8.0) * yAbs > yMin;
                        if (!isLagging && !isWrongPower)
                            slowSteps = fastSteps = 0;
                        else if (closing || isWrongPower ||
                            !(42.0 * yAbs < yMin && ++fastSteps <= 7 ||
                               4.0 * yAbs < yMin && ++slowSteps <= 3))
                        {
                            isAB = power > 1.0 && isWrongPower && !closing && !isLagging;
                            weight = 1.0;
                            margin *= 0.5;
                            slowSteps = fastSteps = 0;
                            steepRoot.Reset();
                            if (power != 1.0) // Restore the ordinates
                            {
                                var m = 1.0 / power;
                                a.Y = InversePower(a.Y, m, logScale); a0.Y = InversePower(a0.Y, m, logScale);
                                b.Y = InversePower(b.Y, m, logScale); b0.Y = InversePower(b0.Y, m, logScale);
                                power = 1.0;
                            }
                        }
                        threshold *= 0.5;
                    }
                }
                if (switching && power != 1.0) // Transform the ordinates
                {
                    logScale = power > 1.0 ? Math.Log(Math.Max(Math.Abs(a.Y), Math.Abs(b.Y))) : 0.0;
                    a.Y = Power(a.Y, power, logScale); a0.Y = Power(a0.Y, power, logScale);
                    b.Y = Power(b.Y, power, logScale); b0.Y = Power(b0.Y, power, logScale);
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

        // Checks if c*(x - r)^m, with any m > 0, can pass through the ends of the bracket and its midpoint y3.
        // Then, the end on the side of y3 exceeds both y3 and the opposite end.
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private static bool CanBePower(double y1, double y2, double y3) => y3 > 0.0 ?
            y1 + y2 > 0.0 && (y1 > y3 || y2 > y3) :
            y1 + y2 < 0.0 && (y1 < y3 || y2 < y3);

        // The next two are called rarely, so they are kept out of the main loop.
        // sign(y)*|y/scale|^p for y != 0. It is faster than Math.Pow and exact enough here.
        // The result is never 0, so it keeps its sign.
        [MethodImpl(MethodImplOptions.NoInlining)]
        private static double Power(double y, double p, double logScale) =>
            Math.CopySign(Math.Max(Math.Exp(p * (Math.Log(Math.Abs(y)) - logScale)), double.Epsilon), y);

        // The opposite of Power, with p = 1/power
        [MethodImpl(MethodImplOptions.NoInlining)]
        private static double InversePower(double y, double p, double logScale) =>
            Math.CopySign(Math.Max(Math.Exp(p * Math.Log(Math.Abs(y)) + logScale), double.Epsilon), y);

        // An odd exponent within 10 % of m, or a multiple of 1/2, if m is that close to it. Otherwise 0.
        // A smooth function that changes its sign has an odd m, and its inverse an odd 1/m.
        private static double Snap(double m, double error, double margin)
        {
            var odd = 2.0 * Math.Round(0.5 * (m - 1.0)) + 1.0;
            if (Math.Abs(m - odd) <= 0.1 * margin * odd)
                return odd;

            var halves = Math.Round(2.0 * m);
            return Math.Abs(2.0 * m - halves) <= (error + 2e-3) * halves ? 0.5 * halves : 0.0;
        }

        // Exponents above this belong to jumps, or to functions like a logarithm
        private const double MaxExponent = 12.0;

        // Checks if the root is steep, f(x) ~ c*(x - r)^m with m < 1, by fitting this model to the interpolation
        // steps: to both ends of the bracket before the step, a and b0, and the point b inside.
        private struct SteepRootDetector
        {
            private const int MaxFits = 12;
            private int _fits;
            private double _p, _q; // The first step that looks steep. It is fitted only if the next one is.
            private double _c; // Its ratio of distances and then that of the last such step. 0 if there is none.
            private double _h; // The last exponent fitted, 0 if none was tried, or -1 if the fits failed

            public void Reset() => _c = _h = 0.0;

            // Returns the exponent 1/m > 1 that makes the function linear at the root, or 1 if it is not certain
            [MethodImpl(MethodImplOptions.NoInlining)] // Keeps it out of the main loop
            public double Power(Node a, Node b, Node b0, double margin)
            {
                if (_fits >= MaxFits)
                    return 1.0;

                var c = (b0.X - a.X) / (b.X - a.X);
                if ((b0.Y - a.Y) / (b.Y - a.Y) < 0.97 * c) // f grows less than linearly from b to b0
                    return FittedPower(b0.Y / b.Y, -a.Y / b.Y, c, margin);

                Reset();
                return 1.0;
            }

            private double FittedPower(double p, double q, double c, double margin)
            {
                var power = 1.0;
                if (_c != 0.0) // Not the first such step. Fast and closing steps between them are skipped.
                {
                    ++_fits;
                    var h = Fit(p, q, c);
                    if (!double.IsNaN(h))
                    {
                        if (_h == 0.0)
                            _h = Fit(_p, _q, _c);

                        var error = Math.Abs(h - _h);
                        _h = h;
                        if (error <= 0.05 * margin * h)
                        {
                            power = Snap(h, error / h, margin);
                            // An exponent that repeats within 0.1 % is not rounded by more than 0.2 %
                            if (power == 0.0 || error < 0.001 * h && Math.Abs(power - h) > 0.002 * h)
                                power = h;
                        }
                    }
                    else if (_h == 0.0)
                        _h = -1.0; // The next step has no exponent to agree with, so the first one is never fitted
                }
                else
                    (_p, _q) = (p, q);

                _c = c;
                return power;
            }

            // Fits h = 1/m > 1 to (p^h + q^h)/(1 + q^h) = c: the power function then passes through both ends of
            // the bracket and the point b between them. p and q are the ordinates at the ends on the side of b and
            // on the opposite one, relative to that of b, and c is the width of the bracket relative to the
            // distance from b to the opposite end. NaN if no such h up to MaxExponent is found.
            // The equation is solved as p^h = c + (c - 1)*q^h, divided by q^h if q > 1. Its residual
            // F(h) = a*h - ln(s + v*exp(-b*h)) is concave, and the exponential is at most 1 and known at h = 1.
            // The first crossing, on the rising branch, is found by Halley's method.
            // The result is an estimate, and the detector uses it only if two steps agree. If q > p, there are
            // two such h or none. A near miss at the maximum of F may also give a result.
            private static double Fit(double p, double q, double c)
            {
                if (!(p > 1.0 && q > 0.0 && c > 1.0 && double.IsFinite(p) && double.IsFinite(q) && double.IsFinite(c)))
                    return double.NaN;

                // The left side L(h) cannot reach c. These bounds need no logarithms and reject most steps
                // at kinks and jumps.
                if (q >= p)
                {
                    if (c >= 1.0 + p / q) // L(h) < 1 + (p/q)^h <= 1 + p/q
                        return double.NaN;
                }
                else if (p < 2.0)
                {
                    double p2 = p * p, p4 = p2 * p2;
                    if (p4 * p4 * p4 < c) // L(h) <= p^h <= p^MaxExponent
                        return double.NaN;
                }
                var (a, b, s, v, t) = q > 1.0 ? // t = exp(-b*h)
                    (Math.Log(p / q), Math.Log(q), c - 1.0, c, 1.0 / q) :
                    (Math.Log(p), -Math.Log(q), c, c - 1.0, q);
                var h = 1.0;
                for (var i = 0; i < 8; ++i)
                {
                    var u = v * t;
                    var w = s + u;
                    if (!double.IsFinite(w))
                        return double.NaN;

                    var d = a + b * (u / w); // F'
                    if (d <= 0.0) // Beyond the maximum
                        return double.NaN;

                    var g = Math.Log(w) - a * h; // -F
                    if (i == 0 && g <= 0.0) // m > 1
                        return double.NaN;

                    var k = b * b * (u / w) * (s / w); // -F''
                    var d2 = d * d;
                    if (d2 == 0.0)
                        return double.NaN;

                    // The step of Halley's method, at most twice that of Newton's. The next h is at most 4*h.
                    var dh = g * d / Math.Max(d2 - 0.5 * g * k, 0.5 * d2);
                    h = Math.Min(h + dh, 4.0 * h);
                    if (!(h >= 1.0 && h <= MaxExponent)) // Also for NaN
                        return double.NaN;

                    if (Math.Abs(dh) < 0.02 * h) // The stop is heuristic
                        return h;

                    t = Math.Exp(-b * h);
                }
                return double.NaN;
            }
        }

        // Checks if the root is flat, f(x) ~ c*(x - r)^m, by fitting this model to the bisection steps:
        // to both ends of the bracket and its midpoint. This needs no other evaluations of f.
        private struct FlatRootDetector
        {
            private const int MaxUnsettled = 12;
            private int _unsettled; // Steps with exponents that did not settle. At the limit, the fits stop.
            private int _steps; // Steps in a row that look flat
            private double _y1, _y2, _y3; // The first step in the row: both ends and the midpoint
            private double _h1, _h2; // Exponents fitted to the last two steps

            // Starts a new row of steps
            public void Reset() => _steps = 0;

            // Adds the bisection step from a and b to y. The end dropped by the previous step is b0.
            // The first two steps in a row are only counted.
            [MethodImpl(MethodImplOptions.AggressiveInlining)]
            public double Power(double ya, double yb, double yb0, double y, double margin)
            {
                if (++_steps == 1)
                    (_y1, _y2, _y3) = (ya, yb, y);
                else if (_steps >= 3 && _unsettled < MaxUnsettled)
                    return FittedPower(ya, yb, yb0, y, margin);

                return 1.0;
            }

            // Returns the exponent 1/m that makes the function linear at the root, or 1 if it is not certain:
            // the last three exponents must settle within 5 % (less after each return to bisection). Those of
            // a function like x³ - c, which looks flat only from far away, drift.
            [MethodImpl(MethodImplOptions.NoInlining)] // Rarely needed: keeps it out of the main loop
            private double FittedPower(double ya, double yb, double yb0, double y, double margin)
            {
                var (yp, yq) = (ya < 0.0) == (y < 0.0) ? (ya, yb) : (yb, ya);
                var p = yp / y; // The end on the same side as the midpoint
                var q = -yq / y; // The opposite end
                if (!(p > q && q > 0.0 && p > 1.0 && double.IsFinite(p))) // Out of range
                    return 1.0;

                if (_steps == 3)
                {
                    _h1 = 0.0; // Fitted only if the next two agree
                    _h2 = Fit(Math.Log(yb0 / yb), Math.Log(-ya / yb));
                }
                double lnp = Math.Log(p), lnq = Math.Log(q);
                var h = Fit(lnp, lnq);
                var limit = 0.05 * margin * h;
                var d2 = Math.Abs(h - _h2);
                if (_h1 == 0.0 && d2 <= limit)
                {
                    (yp, yq) = (_y1 < 0.0) == (_y3 < 0.0) ? (_y1, _y2) : (_y2, _y1);
                    _h1 = Fit(Math.Log(yp / _y3), Math.Log(-yq / _y3));
                }
                var d1 = Math.Abs(_h2 - _h1);
                (_h1, _h2) = (_h2, h);
                // For a pure power, both differences are just errors of the fit
                if (!(d2 <= limit && d2 <= d1 + 3e-3 * h)) // Not settled. Also for NaN, if the ratios overflow.
                {
                    ++_unsettled;
                    return 1.0;
                }

                if (!(h > 0.0 && h <= MaxExponent))
                    return 1.0;

                // After each return to bisection, m must be closer to an odd number. If it is neither odd, nor a
                // multiple of 1/2, as for x·|x|, it needs a more exact fit.
                var isSteep = h > 1.0;
                var estimate = isSteep ? h : 1.0 / h;
                var m = Snap(estimate, d2 / h, margin);
                if (m == 0.0)
                {
                    var refined = Refine(lnp, lnq, h);
                    return refined > 0.0 && refined <= MaxExponent ? refined : 1.0;
                }
                var power = isSteep ? m : 1.0 / m;
                // Three exponents that agree within 0.3 % are not rounded by more than 1 %, as for sign(x)·|x|^3.2.
                // Closer ones may only be biased, as at a root with different constants on its two sides.
                if (Math.Max(d1, d2) < 0.003 * h && Math.Abs(m - estimate) > 0.01 * m)
                {
                    var refined = Refine(lnp, lnq, h);
                    if (refined > 0.0 && refined <= MaxExponent && Math.Abs(refined - power) > 0.01 * power)
                        power = refined;
                }
                return power;
            }

            // Solves p^h - q^h = 2 for h = 1/m, which places the root of the power function in the bracket.
            // It takes the logarithms of p and q.
            // The product h*ln(p) depends only on r = ln(q)/ln(p), so a rational function of r replaces the
            // iterations. Its error is below 0.12 % for r <= 0.98. For larger r, the root is within 3.5 % of the half
            // width from the midpoint. The error grows there, but the result remains positive and finite.
            private static double Fit(double lnp, double lnq)
            {
                var r = lnq / lnp;
                return (1.09811 + r * (-1.562382 + r * (0.553924 + r * (-0.09719 + r * 0.03509)))) /
                    (lnp * (1.0 + r * (-1.752531 + r * (0.849116 + r * (-0.141262 + r * 0.050565)))));
            }

            // Makes the exponent from Fit more exact, with one step of Halley's method for
            // ln(2 + q^h) - h*ln(p) = 0. The step is limited to 10 times that of Newton's method.
            private static double Refine(double lnp, double lnq, double h)
            {
                var qh = Math.Exp(lnq * h);
                var t = 2.0 + qh;
                var g = Math.Log(t) - lnp * h;
                var d = lnp * t - lnq * qh; // The first derivative times -t
                var d2 = d * d;
                var k = g * lnq * lnq * qh; // From the second derivative
                return h + g * t * d / (d2 - (k < 0.9 * d2 ? k : 0.9 * d2));
            }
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