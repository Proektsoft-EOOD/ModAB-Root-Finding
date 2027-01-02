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

// Header for the RootFinder
//
// Created by: Nedelcho Ganchovski  : Wed March 03 2026
//

#ifndef ROOT_Math_ModABRootFinder
#define ROOT_Math_ModABRootFinder

#include "Math/IFunction.h"
#include "Math/IRootFinderMethod.h"

namespace ROOT::Math {

//___________________________________________________________________________________________
/**
   Class for finding the root of a one dimensional function using the rational version of the
   Modified Anderson-Björck algorithm (RModAB). It starts with bisection and switches to
   Anderson-Björck steps, corrected by rational interpolation, when the function is close
   enough to linear within the bracket. If they do not shrink the bracket fast enough, it
   returns to bisection. This gives superlinear convergence on well-behaved functions, while
   retaining the robustness of bisection. Each iteration evaluates the function once.
   At a flat (multiple) root, f(x) ~ c*(x - r)^m with m > 1, it finds m from the bisection steps
   and solves for sign(f)*|f|^(1/m), which has a simple root there. At a steep root, m < 1, it
   finds m from the slow interpolation steps and does the same.

   N. Ganchovski, O. Smith, C. Rackauckas, L. Tomov, A. Traykov, Improvements to the Modified
   Anderson-Björck (modAB) Root-Finding Algorithm, Algorithms 2026, 19, 332,
   https://doi.org/10.3390/a19050332
   @ingroup RootFinders
 */

class ModABRootFinder : public IRootFinderMethod {
public:
   /** Set function to solve and the interval in where to look for the root.

       \@param f Function to be minimized.
       \@param xlow Lower bound of the search interval.
       \@param xup Upper bound of the search interval.
   */
   using IRootFinderMethod::SetFunction;
   bool SetFunction(const ROOT::Math::IGenFunction &f, double xlow, double xup) override;

   /** Returns the X value corresponding to the function value fy for (xmin<x<xmax).
       Method:
       The rational modified Anderson-Björck method is applied on the bracketed interval.
       The function must be continuous and have opposite signs at the ends of the interval.
       The search stops when the bracket is not wider than absTol + relTol * |x|.

       \@param maxIter maximum number of iterations.
       \@param absTol desired absolute error in the root position.
       \@param relTol desired relative error in the root position.
   */
   bool Solve(int maxIter = 100, double absTol = 1E-8, double relTol = 1E-10) override;

   /** Returns root value. Need to call first Solve(). */
   double Root() const override { return fRoot; }

   /** Returns status of last estimate: 0 is OK, -1 is invalid input or a NaN function value,
       -2 is no convergence to the tolerance within the maximum number of iterations */
   int Status() const override { return fStatus; }

   /** Return number of iteration used to find the root */
   int Iterations() const override { return fNIter; }

   /** Return name of root finder algorithm ("ModABRootFinder"). */
   const char *Name() const override;

private:
   const IGenFunction *fFunction = nullptr; // Pointer to the function.
   int fNIter = 0;                          // Number of iterations needed for the last estimation.
   int fStatus = -1;                        // Status of code of the last estimate
   double fXMin = 0.;                       // Lower bound of the search interval.
   double fXMax = 0.;                       // Upper bound of the search interval
   double fRoot = 0.;                       // Current estimation of the function root.
};
} // namespace ROOT::Math

#endif /* ROOT_Math_ModABRootFinder */
