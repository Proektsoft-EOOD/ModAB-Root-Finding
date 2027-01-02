// @(#)root/mathcore:$Id$
// Authors: Nedelcho Ganchovski    03/03/2026

/**********************************************************************
 *                                                                    *
 * Copyright (c) 2026  CERN                                           *
 * All rights reserved.                                               *
 *                                                                    *
 * For the licensing terms see $ROOTSYS/LICENSE.                      *
 * For the list of contributors see $ROOTSYS/README/CREDITS.          *
 *                                                                    *
 **********************************************************************/

#include "Math/ModABRootFinder.h"
#include "Math/IFunctionfwd.h"
#include "Math/Error.h"
#include "ROOT/RConfig.hxx"
#include <cmath>
#include <limits>
#include <utility>

namespace ROOT::Math {

bool ModABRootFinder::SetFunction(const ROOT::Math::IGenFunction &f, double xmin, double xmax)
{
   // Set function to solve and the interval in where to look for the root.

   fFunction = &f;
   // invalid previous status
   fStatus = -1;
   if (xmin > xmax) {
      fXMin = xmax;
      fXMax = xmin;
   } else {
      fXMin = xmin;
      fXMax = xmax;
   }
   return true;
}

const char *ModABRootFinder::Name() const
{
   return "ModABRootFinder";
}

// The helpers below have the same names and the same order of operations as in the reference
// implementation (C#/Root/Solvers/RModAB.cs in https://github.com/Proektsoft-EOOD/ModAB-Root-Finding),
// so both versions evaluate the function at the same points.
namespace {

struct Node {
   double x, y;
};

// Returns true only when both values have the same non-zero sign.
// Comparisons with NaN are false, so NaN must be rejected separately.
inline bool SameSign(double x, double y)
{
   return (x < 0.0 && y < 0.0) || (x > 0.0 && y > 0.0);
}

// Checks if x is within the bracket, ends included. The order of a and b does not matter.
// False for NaN.
inline bool IsInside(double x, const Node &a, const Node &b)
{
   return a.x < b.x ? a.x <= x && x <= b.x : b.x <= x && x <= a.x;
}

// Closing step: x falls within eps/2 of an end of the bracket. Step inside from that end, to
// get to the other side of the root. At b, the step is eps/2. Returns an end of the bracket
// if there are no numbers inside.
inline double ClosingStep(double x, const Node &a, const Node &b, const Node &a0, double eps, double &threshold)
{
   const double h = 0.5 * eps;
   const double dx = a.x - b.x;
   if (std::fabs(x - a.x) <= h) {
      // At the retained end a, it is the step of the secant through a and the point dropped
      // beyond it, if that is longer and ends at least eps/2 before b. Otherwise only a step
      // that falls on a itself is moved.
      const double u = std::fabs(a.x - a0.x) * (std::fabs(a.y) / (std::fabs(a0.y) - std::fabs(a.y)));
      const bool isLonger = u > h && u < std::fabs(dx) - h;
      if (!isLonger && x != a.x)
         return x;

      x = a.x - std::copysign(isLonger ? u : h, dx);
      if (eps < threshold) // If a is just flat: bisect
         threshold = eps;
   } else {
      x = b.x + std::copysign(h, dx);
   }
   if (x != a.x && x != b.x)
      return x;

   // eps/2 is lost to rounding: take the next number inside
   return std::nextafter(x, x == a.x ? b.x : a.x);
}

// Compares the midpoint value y3 with that of the chord. The more symmetric the bracket, the
// larger the allowed deviation. Infinite values fail the test.
inline bool IsNearLinear(double y1, double y2, double y3, double margin)
{
   const double dy = y2 - y1;
   const double ym = 0.5 * (y1 + y2);
   const double r = 1.0 - std::fabs(ym / dy);
   const double k = margin * r * r;
   return std::isfinite(dy) && std::fabs(ym - y3) < k * std::fabs(ym) + k * std::fabs(y3);
}

// Checks if c*(x - r)^m, with any m > 0, can pass through the ends of the bracket and its midpoint y3.
// Then, the end on the side of y3 exceeds both y3 and the opposite end.
inline bool CanBePower(double y1, double y2, double y3)
{
   return y3 > 0.0 ? y1 + y2 > 0.0 && (y1 > y3 || y2 > y3) : y1 + y2 < 0.0 && (y1 < y3 || y2 < y3);
}

// The next two are called rarely, so they are kept out of the main loop.
// sign(y)*|y/scale|^p for y != 0. It is faster than std::pow and exact enough here.
// The result is never 0, so it keeps its sign.
R__NEVER_INLINE double SignedPower(double y, double p, double logScale)
{
   constexpr double kMin = std::numeric_limits<double>::denorm_min();
   const double t = std::exp(p * (std::log(std::fabs(y)) - logScale));
   return std::copysign(t < kMin ? kMin : t, y);
}

// The opposite of SignedPower, with p = 1/power
R__NEVER_INLINE double InversePower(double y, double p, double logScale)
{
   constexpr double kMin = std::numeric_limits<double>::denorm_min();
   const double t = std::exp(p * std::log(std::fabs(y)) + logScale);
   return std::copysign(t < kMin ? kMin : t, y);
}

// An odd exponent within 10 % of m, or a multiple of 1/2, if m is that close to it. Otherwise 0.
// A smooth function that changes its sign has an odd m, and its inverse an odd 1/m.
double SnapExponent(double m, double error, double margin)
{
   const double odd = 2.0 * std::nearbyint(0.5 * (m - 1.0)) + 1.0;
   if (std::fabs(m - odd) <= 0.1 * margin * odd)
      return odd;

   const double halves = std::nearbyint(2.0 * m);
   return std::fabs(2.0 * m - halves) <= (error + 2e-3) * halves ? 0.5 * halves : 0.0;
}

// Exponents above this belong to jumps, or to functions like a logarithm
constexpr double kMaxExponent = 12.0;

// Checks if the root is steep, f(x) ~ c*(x - r)^m with m < 1, by fitting this model to the
// interpolation steps: to both ends of the bracket before the step, a and b0, and the point b inside.
class SteepRootDetector {
public:
   // Forgets the last step, so the next one starts a new pair
   void Reset() { fC = fH = 0.0; }

   double Power(const Node &a, const Node &b, const Node &b0, double margin);

private:
   static constexpr int kMaxFits = 12;
   int fFits = 0;             // Fits made. At the limit, they stop.
   double fP = 0.0, fQ = 0.0; // The first step that looks steep. It is fitted only if the next one is.
   double fC = 0.0;           // Its ratio of distances and then that of the last such step. 0 if there is none.
   double fH = 0.0;           // The last exponent fitted, 0 if none was tried, or -1 if the fits failed

   static double Fit(double p, double q, double c);
};

// Called after an interpolation step that is slow, although the bracket does not lag behind. Returns
// the exponent 1/m > 1 that makes the function linear at the root, or 1 if it is not certain: the
// exponents of two such steps must agree within 5 % (less after each return to bisection).
// Rarely needed: not inlined, to keep it out of the main loop.
R__NEVER_INLINE double SteepRootDetector::Power(const Node &a, const Node &b, const Node &b0, double margin)
{
   if (fFits >= kMaxFits)
      return 1.0;

   const double c = (b0.x - a.x) / (b.x - a.x);
   if (!((b0.y - a.y) / (b.y - a.y) < 0.97 * c)) { // f does not grow less than linearly from b to b0
      Reset();
      return 1.0;
   }
   const double p = b0.y / b.y, q = -a.y / b.y;
   double power = 1.0;
   if (fC != 0.0) { // Not the first such step. Fast and closing steps between them are skipped.
      ++fFits;
      const double h = Fit(p, q, c);
      if (!std::isnan(h)) {
         if (fH == 0.0)
            fH = Fit(fP, fQ, fC);

         const double error = std::fabs(h - fH);
         fH = h;
         if (error <= 0.05 * margin * h) {
            power = SnapExponent(h, error / h, margin);
            // An exponent that repeats within 0.1 % is not rounded by more than 0.2 %
            if (power == 0.0 || (error < 0.001 * h && std::fabs(power - h) > 0.002 * h))
               power = h;
         }
      } else if (fH == 0.0) {
         fH = -1.0; // The next step has no exponent to agree with, so the first one is never fitted
      }
   } else {
      fP = p;
      fQ = q;
   }
   fC = c;
   return power;
}

// Fits h = 1/m > 1 to (p^h + q^h)/(1 + q^h) = c: the power function then passes through both ends of
// the bracket and the point b between them. p and q are the ordinates at the ends on the side of b and
// on the opposite one, relative to that of b, and c is the width of the bracket relative to the
// distance from b to the opposite end. NaN if no such h up to kMaxExponent is found.
// The equation is solved as p^h = c + (c - 1)*q^h, divided by q^h if q > 1. Its residual
// F(h) = a*h - ln(s + v*exp(-b*h)) is concave, and the exponential is at most 1 and known at h = 1.
// The first crossing, on the rising branch, is found by Halley's method.
// The result is an estimate, and the detector uses it only if two steps agree. If q > p, there are
// two such h or none. A near miss at the maximum of F may also give a result.
double SteepRootDetector::Fit(double p, double q, double c)
{
   constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
   if (!(p > 1.0 && q > 0.0 && c > 1.0 && std::isfinite(p) && std::isfinite(q) && std::isfinite(c)))
      return kNaN;

   // The left side L(h) cannot reach c. These bounds need no logarithms and reject most steps
   // at kinks and jumps.
   if (q >= p) {
      if (c >= 1.0 + p / q) // L(h) < 1 + (p/q)^h <= 1 + p/q
         return kNaN;
   } else if (p < 2.0) {
      const double p2 = p * p, p4 = p2 * p2;
      if (p4 * p4 * p4 < c) // L(h) <= p^h <= p^kMaxExponent
         return kNaN;
   }
   double a, b, s, v, t; // t = exp(-b*h)
   if (q > 1.0) {
      a = std::log(p / q);
      b = std::log(q);
      s = c - 1.0;
      v = c;
      t = 1.0 / q;
   } else {
      a = std::log(p);
      b = -std::log(q);
      s = c;
      v = c - 1.0;
      t = q;
   }
   double h = 1.0;
   for (int i = 0; i < 8; ++i) {
      const double u = v * t;
      const double w = s + u;
      if (!std::isfinite(w))
         return kNaN;

      const double d = a + b * (u / w); // F'
      if (d <= 0.0)                     // Beyond the maximum
         return kNaN;

      const double g = std::log(w) - a * h; // -F
      if (i == 0 && g <= 0.0)               // m > 1
         return kNaN;

      const double k = b * b * (u / w) * (s / w); // -F''
      const double d2 = d * d;
      if (d2 == 0.0)
         return kNaN;

      // The step of Halley's method, at most twice that of Newton's. The next h is at most 4*h.
      const double n = d2 - 0.5 * g * k, nMin = 0.5 * d2;
      const double dh = g * d / (n > nMin ? n : nMin);
      const double h4 = 4.0 * h;
      h += dh;
      if (h4 < h)
         h = h4;

      if (!(h >= 1.0 && h <= kMaxExponent)) // Also for NaN
         return kNaN;

      if (std::fabs(dh) < 0.02 * h) // The stop is heuristic
         return h;

      t = std::exp(-b * h);
   }
   return kNaN;
}

// Checks if the root is flat, f(x) ~ c*(x - r)^m, by fitting this model to the bisection steps:
// to both ends of the bracket and its midpoint. This needs no other evaluations of f.
// It finds a steep root too, if the bisection steps get to it first.
class FlatRootDetector {
public:
   // Starts a new row of steps
   void Reset() { fSteps = 0; }

   // Adds the bisection step from a and b to y. The end dropped by the previous step is b0.
   // The first two steps in a row are only counted.
   double Power(double ya, double yb, double yb0, double y, double margin)
   {
      if (++fSteps == 1) {
         fY1 = ya;
         fY2 = yb;
         fY3 = y;
      } else if (fSteps >= 3 && fUnsettled < kMaxUnsettled) {
         return FittedPower(ya, yb, yb0, y, margin);
      }
      return 1.0;
   }

private:
   static constexpr int kMaxUnsettled = 12;
   int fSteps = 0;                         // Steps in a row that look flat
   int fUnsettled = 0;                     // Steps with exponents that did not settle. At the limit, the fits stop.
   double fY1 = 0.0, fY2 = 0.0, fY3 = 0.0; // The first step in the row: both ends and the midpoint
   double fH1 = 0.0, fH2 = 0.0;            // Exponents fitted to the last two steps

   double FittedPower(double ya, double yb, double yb0, double y, double margin);
   static double Fit(double lnp, double lnq);
   static double Refine(double lnp, double lnq, double h);
};

// Returns the exponent 1/m that makes the function linear at the root, or 1 if it is not certain:
// the last three exponents must settle within 5 % (less after each return to bisection). Those of
// a function like x^3 - c, which looks flat only from far away, drift.
// Rarely needed: not inlined, to keep it out of the main loop.
R__NEVER_INLINE double FlatRootDetector::FittedPower(double ya, double yb, double yb0, double y, double margin)
{
   const bool isA = (ya < 0.0) == (y < 0.0);
   const double p = (isA ? ya : yb) / y;                       // The end on the same side as the midpoint
   const double q = -(isA ? yb : ya) / y;                      // The opposite end
   if (!(p > q && q > 0.0 && p > 1.0 && std::isfinite(p))) // Out of range
      return 1.0;

   if (fSteps == 3) {
      fH1 = 0.0; // Fitted only if the next two agree
      fH2 = Fit(std::log(yb0 / yb), std::log(-ya / yb));
   }
   const double lnp = std::log(p), lnq = std::log(q);
   const double h = Fit(lnp, lnq);
   const double limit = 0.05 * margin * h;
   const double d2 = std::fabs(h - fH2);
   if (fH1 == 0.0 && d2 <= limit) {
      const bool is1 = (fY1 < 0.0) == (fY3 < 0.0);
      fH1 = Fit(std::log((is1 ? fY1 : fY2) / fY3), std::log(-(is1 ? fY2 : fY1) / fY3));
   }
   const double d1 = std::fabs(fH2 - fH1);
   fH1 = fH2;
   fH2 = h;
   // For a pure power, both differences are just errors of the fit
   if (!(d2 <= limit && d2 <= d1 + 3e-3 * h)) { // Not settled. Also for NaN, if the ratios overflow.
      ++fUnsettled;
      return 1.0;
   }
   if (!(h > 0.0 && h <= kMaxExponent))
      return 1.0;

   // After each return to bisection, m must be closer to an odd number. If it is neither odd, nor a
   // multiple of 1/2, as for x*|x|, it needs a more exact fit.
   const bool isSteep = h > 1.0;
   const double estimate = isSteep ? h : 1.0 / h;
   const double m = SnapExponent(estimate, d2 / h, margin);
   if (m == 0.0) {
      const double refined = Refine(lnp, lnq, h);
      return refined > 0.0 && refined <= kMaxExponent ? refined : 1.0;
   }
   double power = isSteep ? m : 1.0 / m;
   // Three exponents that agree within 0.3 % are not rounded by more than 1 %, as for sign(x)*|x|^3.2.
   // Closer ones may only be biased, as at a root with different constants on its two sides.
   if ((d1 > d2 ? d1 : d2) < 0.003 * h && std::fabs(m - estimate) > 0.01 * m) {
      const double refined = Refine(lnp, lnq, h);
      if (refined > 0.0 && refined <= kMaxExponent && std::fabs(refined - power) > 0.01 * power)
         power = refined;
   }
   return power;
}

// Solves p^h - q^h = 2 for h = 1/m, which places the root of the power function in the bracket.
// It takes the logarithms of p and q.
// The product h*ln(p) depends only on r = ln(q)/ln(p), so a rational function of r replaces the
// iterations. Its error is below 0.12 % for r <= 0.98. For larger r, the root is within 3.5 % of the
// half width from the midpoint. The error grows there, but the result remains positive and finite.
double FlatRootDetector::Fit(double lnp, double lnq)
{
   const double r = lnq / lnp;
   return (1.09811 + r * (-1.562382 + r * (0.553924 + r * (-0.09719 + r * 0.03509)))) /
          (lnp * (1.0 + r * (-1.752531 + r * (0.849116 + r * (-0.141262 + r * 0.050565)))));
}

// Makes the exponent from Fit more exact, with one step of Halley's method for
// ln(2 + q^h) - h*ln(p) = 0. The step is limited to 10 times that of Newton's method.
double FlatRootDetector::Refine(double lnp, double lnq, double h)
{
   const double qh = std::exp(lnq * h);
   const double t = 2.0 + qh;
   const double g = std::log(t) - lnp * h;
   const double d = lnp * t - lnq * qh; // The first derivative times -t
   const double d2 = d * d;
   const double k = g * lnq * lnq * qh; // From the second derivative
   return h + g * t * d / (d2 - (k < 0.9 * d2 ? k : 0.9 * d2));
}

// Root of f(x) = (x - r)/(p*x^2 + q*x + s) through a, b (with the weight of a) and the dropped
// points a0, b0. A point at infinity turns it into the 3-point model with p = 0. Distances
// are relative to the bracket width and ordinates to fa - fb, so the scale does not matter.
inline double RationalStep(Node a, Node b, Node a0, Node b0, double weight)
{
   double fa = a.y * weight;
   double fb = b.y;
   if (std::fabs(fa) < std::fabs(fb)) { // Measure from the end with the smaller ordinate
      std::swap(a, b);
      std::swap(a0, b0);
      std::swap(fa, fb);
   }
   const double w = a.x - b.x;
   const double k = 1.0 / (fa - fb);
   const double yb = fb * k; // Within [-1/2, 0)
   double step = w * yb;     // The secant step. It cannot overflow.
   if (!std::isnormal(yb)) { // fa - fb or fb * k is out of range
      if (k == 0.0) {        // fa - fb is infinite: halve the ordinates. An infinite one gives bisection.
         return std::isinf(fa) ? std::numeric_limits<double>::quiet_NaN()
                               : b.x - w * (0.5 * fb / (0.5 * fa - 0.5 * fb));
      }
      if (!std::isfinite(k)) // fa - fb is subnormal: plain secant
         return b.x - w * (fb / (fa - fb));

      const double t = w * k; // fb * k has underflowed: multiply by the width first
      if (std::isfinite(t))
         step = t * fb;
   }
   const double u = w / (b.x - b0.x);
   const double v = w / (a0.x - a.x); // 0 for a point at infinity
   const double dy = a.y - b.y;
   const double db = dy - (b.y - b0.y) * u;
   const double da = (a0.y - a.y) * v - dy;
   // The curvature does not change sign: da and db have the same sign
   if (u == 0.0 || v == 0.0 || SameSign(da, db)) {
      const double ya = fa * k;
      const double ya0 = a0.y * k;
      const double yb0 = b0.y * k;
      const double A = ya0 * u * (1.0 + v);
      const double B = yb0 * v * (1.0 + u);
      const double dya = ya - ya0;
      // The step in units of the secant step
      const double s = -(B * dya * (1.0 + v) + A * (ya - yb0)) /
                       (B * (yb * dya * v + ya0) + A * (ya * (yb0 - yb) * u + yb0));
      if (std::isfinite(s))
         step *= s < 0.3 ? 0.3 : s > 1.7 ? 1.7 : s;
   }
   return b.x - step;
}

} // namespace

bool ModABRootFinder::Solve(int maxIter, double absTol, double relTol)
{
   // Finds the root within (xmin, xmax) by the rational version of the modified
   // Anderson-Bjorck method. Each iteration evaluates the function once.
   // If the root is flat (multiple) or steep, f(x) ~ c*(x - r)^m with m > 1 or m < 1,
   // the same steps are applied to sign(f)*|f|^(1/m), which has a simple root there.

   fStatus = -1;
   fNIter = 0;
   if (!fFunction) {
      MATH_ERROR_MSG("ModABRootFinder::Solve", "Function has not been set");
      return false;
   }
   // Written so that NaN fails too
   if (!(std::isfinite(fXMin) && std::isfinite(fXMax))) {
      MATH_ERROR_MSG("ModABRootFinder::Solve", "The interval endpoints must be finite");
      return false;
   }
   if (!(std::isfinite(absTol) && std::isfinite(relTol) && absTol >= 0.0 && relTol >= 0.0)) {
      MATH_ERROR_MSG("ModABRootFinder::Solve", "The tolerances must be finite and non-negative");
      return false;
   }

   const IGenFunction &f = *fFunction;
   auto found = [this](double x) {
      fRoot = x;
      fStatus = 0;
      return true;
   };

   // The bracket: b is the point evaluated last and a is the opposite end
   Node a{fXMin, f(fXMin)};
   if (a.y == 0.0)
      return found(a.x);
   Node b{fXMax, f(fXMax)};
   if (b.y == 0.0)
      return found(b.x);
   if (std::isnan(a.y) || std::isnan(b.y)) {
      MATH_ERROR_MSG("ModABRootFinder::Solve", "Function value at an interval endpoint is NaN");
      return false;
   }
   if (SameSign(a.y, b.y)) {
      MATH_ERROR_MSG("ModABRootFinder::Solve", "Function values at the interval endpoints have the same sign");
      return false;
   }

   // The points dropped last beyond a and b. A side that has none yet takes it at infinity.
   constexpr double kInf = std::numeric_limits<double>::infinity();
   Node a0{-kInf, a.y}, b0{kInf, b.y};
   bool isAB = false;
   double weight = 1.0;    // Anderson-Bjorck weight of a. The latest point b is never scaled.
   double margin = 1.0;    // Reduces the deviation allowed by the switching test: halved on each return to bisection
   double threshold = 0.0; // Bracket width that bisection would have reached, times 4
   int slowSteps = 0;      // Steps in a row that lag behind, with the residual dropping 4 times
   int fastSteps = 0;      // The same, dropping 42 times
   double power = 1.0;     // Exponent 1/m of the ordinates: below 1 while solving for a flat root, above for a steep one
   double logScale = 0.0;  // Large exponents need scaling of the ordinates, against overflow
   FlatRootDetector flatRoot;   // Finds this exponent from the bisection steps in a row
   SteepRootDetector steepRoot; // The same for m < 1, from the slow interpolation steps
   for (int i = 1; i <= maxIter; ++i) {
      double x = 0.5 * a.x + 0.5 * b.x; // Evaluate bracket midpoint
      if (isAB) {
         const double xs = RationalStep(a, b, a0, b0, weight);
         if (IsInside(xs, a, b))
            x = xs;
         // Otherwise, the step has overflowed or underflowed: keep the midpoint
      }
      const double eps = absTol + relTol * std::fabs(x);
      const double width = std::fabs(a.x - b.x);
      if (width <= eps)
         return found(x);

      const double distA = std::fabs(x - a.x), distB = std::fabs(x - b.x);
      const bool closing = (distA < distB ? distA : distB) <= 0.5 * eps;
      if (closing) {
         x = ClosingStep(x, a, b, a0, eps, threshold);
         if (x == a.x || x == b.x) // There are no numbers left inside the bracket
            break;
      }
      double y = f(x);
      fNIter = i;
      if (y == 0.0)
         return found(x);
      if (std::isnan(y)) {
         fRoot = x;
         MATH_ERROR_MSG("ModABRootFinder::Solve", "Function value is NaN");
         return false;
      }

      bool switching = false;
      if (isAB) {
         if (power != 1.0)
            y = SignedPower(y, power, logScale);
      } else if (IsNearLinear(a.y, b.y, y, margin)) {
         switching = true;
      } else if (CanBePower(a.y, b.y, y)) {
         power = flatRoot.Power(a.y, b.y, b0.y, y, margin);
         switching = power != 1.0;
      } else {
         flatRoot.Reset();
      }
      if ((b.y < 0.0) == (y < 0.0)) { // The same sign: neither of them is zero or NaN
         if (isAB) {                  // a is retained once more: Anderson-Bjorck
            const double m = 1.0 - y / b.y;
            weight *= m > 0.0 ? m : 0.5;
         }
         b0 = b;
      } else {
         a0 = b0;
         b0 = a;
         a = b;
         weight = 1.0;
      }
      b = {x, y};
      if (switching) {
         isAB = true;
         flatRoot.Reset();
         threshold = std::fmin(width, std::numeric_limits<double>::max());
      } else if (isAB) {
         // The smaller residual of the bracket before this step. Its ends are now a and b0.
         const double ya = std::fabs(a.y), yb = std::fabs(b0.y);
         const double yMin = ya < yb ? ya : yb;
         const double yAbs = std::fabs(y);
         const bool isLagging = !(std::fabs(b.x - a.x) <= threshold);
         // At a steep root, the steps are slow, but the bracket does not lag behind. A lagging step
         // is not checked: a switch there would renew the limits below and weaken the worst case.
         if (power == 1.0 && 6.0 * yAbs > yMin && !closing && !isLagging) {
            power = steepRoot.Power(a, b, b0, margin);
            switching = power > 1.0;
         }
         if (switching) {
            weight = 1.0;
            slowSteps = fastSteps = 0;
            threshold = 0.5 * std::fabs(b0.x - a.x);
         } else {
            // Return to bisection if the bracket lags behind, unless the residual drops 42
            // times for up to 7 steps, or 4 times for up to 3 steps. A closing step that lags
            // behind always returns. Each return makes the next switch stricter.
            // The limits apply to the transformed residuals at a flat root. The true ones drop m
            // times faster in digits, so they would let the bracket lag for too long.
            // The power is wrong if the residual does not even halve at a flat root, or drop 8
            // times at a steep one. In the second case, the interpolation goes on without it,
            // unless the bracket lags behind.
            const bool isWrongPower = power != 1.0 && (power < 1.0 ? 2.0 : 8.0) * yAbs > yMin;
            if (!isLagging && !isWrongPower) {
               slowSteps = fastSteps = 0;
            } else if (closing || isWrongPower ||
                       !((42.0 * yAbs < yMin && ++fastSteps <= 7) || (4.0 * yAbs < yMin && ++slowSteps <= 3))) {
               isAB = power > 1.0 && isWrongPower && !closing && !isLagging;
               weight = 1.0;
               margin *= 0.5;
               slowSteps = fastSteps = 0;
               steepRoot.Reset();
               if (power != 1.0) { // Restore the ordinates
                  const double m = 1.0 / power;
                  for (Node *p : {&a, &a0, &b, &b0})
                     p->y = InversePower(p->y, m, logScale);
                  power = 1.0;
               }
            }
            threshold *= 0.5;
         }
      }
      if (switching && power != 1.0) { // Transform the ordinates
         const double ya = std::fabs(a.y), yb = std::fabs(b.y);
         logScale = power > 1.0 ? std::log(ya > yb ? ya : yb) : 0.0;
         for (Node *p : {&a, &a0, &b, &b0})
            p->y = SignedPower(p->y, power, logScale);
      }
   }
   // Out of iterations, or of numbers inside the bracket. The tolerance is out of reach,
   // unless the end that is larger in size meets it.
   const double xMax = std::fabs(a.x) > std::fabs(b.x) ? a.x : b.x;
   if (std::fabs(a.x - b.x) <= absTol + relTol * std::fabs(xMax))
      return found(xMax);

   fRoot = b.x;
   fStatus = -2;
   MATH_ERROR_MSG("ModABRootFinder::Solve", "Search didn't converge");
   return false;
}
} // namespace ROOT::Math
