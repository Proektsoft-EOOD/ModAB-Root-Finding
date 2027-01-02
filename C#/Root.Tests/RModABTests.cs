using Proektsoft.Root;

namespace Root.Tests
{
    // Solver.EvaluationCount is a shared static, so the tests in this class must not run in
    // parallel with other tests that call the solvers (xUnit runs the methods of one class in
    // sequence).
    public class RModABTests
    {
        // A skewed monotone function with its root at 0.3: AB steps reduce the residual more than
        // fourfold but less than 42 times without shrinking the bracket enough. They should not
        // fall back to bisection straight away. Ported from the NonlinearSolve.jl ModAB test
        // "Anderson-Bjork keeps a few residual-only steps while the bracket lags".
        private static double Skewed(double x)
        {
            var q = x - 0.3;
            return q < 0.0 ? 0.001 * q : q * (1.0 + 10000.0 * q * q * q * q);
        }

        // The Julia test runs with maxiters = 20: 2 endpoint evaluations and at most 19 loop
        // iterations, one evaluation each. Solver.MaxIterations is a constant, so the C# test
        // checks the same budget on the evaluation count instead.
        private const int EvaluationBudget = 21;

        [Theory]
        [InlineData(1e-6)]  // Float32 tolerance of the Julia test
        [InlineData(1e-12)] // Float64 tolerance of the Julia test
        public void KeepsResidualOnlyStepsWhileBracketLags(double aTol)
        {
            var root = Solver.RModAB(Skewed, 0.0, 1.0, out var returnCode, aTol, 0.0);
            var evaluations = Solver.EvaluationCount;

            Assert.Equal(Solver.ReturnCode.Success, returnCode);
            Assert.True(Math.Abs(root - 0.3) <= aTol, $"|{root:R} - 0.3| > {aTol}");
            Assert.True(evaluations <= EvaluationBudget,
                $"{evaluations} evaluations, budget {EvaluationBudget}");
        }

        // Flat roots: f(x) ~ c*(x - r)^m. Bisection alone takes about 50 evaluations for these.
        [Theory]
        [InlineData(3)]
        [InlineData(5)]
        [InlineData(9)]
        public void SolvesFlatRootsFasterThanBisection(int m)
        {
            foreach (var sign in new[] { 1.0, -1.0 })
            {
                var root = Solver.RModAB(x => sign * Math.Pow(x - 0.3, m) * Math.Exp(x),
                    -1.0, 2.0, out var returnCode);
                var evaluations = Solver.EvaluationCount;

                Assert.Equal(Solver.ReturnCode.Success, returnCode);
                Assert.True(Math.Abs(root - 0.3) <= 2e-14, $"|{root:R} - 0.3| > 2e-14");
                Assert.True(evaluations <= 15, $"{evaluations} evaluations, budget 15");
            }
        }

        // The power is not an odd integer, so the fitted exponent is used as it is
        [Fact]
        public void SolvesFlatRootsWithFractionalPower()
        {
            var root = Solver.RModAB(x => Math.CopySign(Math.Pow(Math.Abs(x - 0.3), 2.5), x - 0.3) * Math.Exp(x),
                -1.0, 2.0, out var returnCode);
            var evaluations = Solver.EvaluationCount;

            Assert.Equal(Solver.ReturnCode.Success, returnCode);
            Assert.True(Math.Abs(root - 0.3) <= 2e-14, $"|{root:R} - 0.3| > 2e-14");
            Assert.True(evaluations <= 30, $"{evaluations} evaluations, budget 30");
        }

        // Powers close to an odd number or to its inverse, but not equal to it. Rounding them to 3 and 1/3
        // would leave a curved function, and then these take 15 and 12 evaluations.
        [Theory]
        [InlineData(3.2)]
        [InlineData(1.0 / 3.2)]
        public void DoesNotRoundPowersThatRepeat(double m)
        {
            var root = Solver.RModAB(x => Math.CopySign(Math.Pow(Math.Abs(x - 0.3), m), x - 0.3), -1.0, 2.0, out var returnCode);
            var evaluations = Solver.EvaluationCount;

            Assert.Equal(Solver.ReturnCode.Success, returnCode);
            Assert.True(Math.Abs(root - 0.3) <= 2e-14, $"|{root:R} - 0.3| > 2e-14");
            Assert.True(evaluations <= 10, $"{evaluations} evaluations, budget 10");
        }

        // Steep roots: f(x) ~ c*(x - r)^m with m < 1. Without the step for them, these take 26 to 52 evaluations.
        [Theory]
        [InlineData(0.2)]
        [InlineData(1.0 / 3.0)]
        [InlineData(0.5)]
        [InlineData(0.7)]
        public void SolvesSteepRootsFasterThanBisection(double m)
        {
            foreach (var sign in new[] { 1.0, -1.0 })
            {
                var root = Solver.RModAB(x => sign * Math.CopySign(Math.Pow(Math.Abs(x - 0.3), m), x - 0.3) * Math.Exp(x),
                    -1.0, 2.0, out var returnCode);
                var evaluations = Solver.EvaluationCount;

                Assert.Equal(Solver.ReturnCode.Success, returnCode);
                Assert.True(Math.Abs(root - 0.3) <= 2e-14, $"|{root:R} - 0.3| > 2e-14");
                Assert.True(evaluations <= 20, $"{evaluations} evaluations, budget 20");
            }
        }

        // The ordinates are scaled, so their powers do not overflow or underflow
        [Theory]
        [InlineData(1e-300)]
        [InlineData(1e300)]
        public void SolvesSteepRootsAtExtremeScales(double scale)
        {
            var root = Solver.RModAB(x => scale * Math.Cbrt(x - 0.3), -1.0, 2.0, out var returnCode);
            var evaluations = Solver.EvaluationCount;

            Assert.Equal(Solver.ReturnCode.Success, returnCode);
            Assert.True(Math.Abs(root - 0.3) <= 2e-14, $"|{root:R} - 0.3| > 2e-14");
            Assert.True(evaluations <= 20, $"{evaluations} evaluations, budget 20");
        }

        // These look steep from far away, but the root is simple
        [Fact]
        public void IsNotMisledByNearlySteepRoots()
        {
            var root = Solver.RModAB(x => Math.Asinh(1e4 * (x - 0.3)), -1.0, 2.0, out var returnCode);
            Assert.Equal(Solver.ReturnCode.Success, returnCode);
            Assert.True(Math.Abs(root - 0.3) <= 2e-14, $"|{root:R} - 0.3| > 2e-14");
            Assert.True(Solver.EvaluationCount <= 25, $"{Solver.EvaluationCount} evaluations, budget 25");

            root = Solver.RModAB(x => (x - 0.3) / Math.Sqrt(Math.Abs(x - 0.3) + 1e-3), -1.0, 2.0, out returnCode);
            Assert.Equal(Solver.ReturnCode.Success, returnCode);
            Assert.True(Math.Abs(root - 0.3) <= 2e-14, $"|{root:R} - 0.3| > 2e-14");
            Assert.True(Solver.EvaluationCount <= 25, $"{Solver.EvaluationCount} evaluations, budget 25");
        }

        // These look like a pure power from far away, but the root is simple (f92 and f37)
        [Fact]
        public void IsNotMisledByNearlyFlatRoots()
        {
            var root = Solver.RModAB(x => x * x * x - 0.001, -10.0, 10.0, out var returnCode);
            Assert.Equal(Solver.ReturnCode.Success, returnCode);
            Assert.True(Math.Abs(root - 0.1) <= 2e-14, $"|{root:R} - 0.1| > 2e-14");
            Assert.True(Solver.EvaluationCount <= 20, $"{Solver.EvaluationCount} evaluations, budget 20");

            root = Solver.RModAB(x => Math.Pow(x - 0.3, 3) + 1e-3 * (x - 0.3), -11.0, 9.0, out returnCode);
            Assert.Equal(Solver.ReturnCode.Success, returnCode);
            Assert.True(Math.Abs(root - 0.3) <= 2e-14, $"|{root:R} - 0.3| > 2e-14");
            Assert.True(Solver.EvaluationCount <= 20, $"{Solver.EvaluationCount} evaluations, budget 20");
        }
    }
}
