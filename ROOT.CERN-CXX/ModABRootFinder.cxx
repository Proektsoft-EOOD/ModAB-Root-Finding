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
      const double y = f(x);
      fNIter = i;
      if (y == 0.0)
         return found(x);
      if (std::isnan(y)) {
         fRoot = x;
         MATH_ERROR_MSG("ModABRootFinder::Solve", "Function value is NaN");
         return false;
      }

      const bool switching = !isAB && IsNearLinear(a.y, b.y, y, margin);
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
         threshold = std::fmin(width, std::numeric_limits<double>::max());
      } else if (isAB) {
         // Return to bisection if the bracket lags behind, unless the residual drops 42
         // times for up to 7 steps, or 4 times for up to 3 steps. A closing step that lags
         // behind always returns. Each return makes the next switch stricter.
         if (std::fabs(b.x - a.x) <= threshold) {
            slowSteps = fastSteps = 0;
         } else {
            // The smaller residual of the bracket before this step. Its ends are now a and b0.
            const double yMin = std::fmin(std::fabs(a.y), std::fabs(b0.y));
            const double yAbs = std::fabs(y);
            if (closing || !((42.0 * yAbs < yMin && ++fastSteps <= 7) || (4.0 * yAbs < yMin && ++slowSteps <= 3))) {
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
   const double xMax = std::fabs(a.x) > std::fabs(b.x) ? a.x : b.x;
   if (std::fabs(a.x - b.x) <= absTol + relTol * std::fabs(xMax))
      return found(xMax);

   fRoot = b.x;
   fStatus = -2;
   MATH_ERROR_MSG("ModABRootFinder::Solve", "Search didn't converge");
   return false;
}
} // namespace ROOT::Math
