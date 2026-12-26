#ifndef BRENT_MPFR_H
#define BRENT_MPFR_H

/*
 * Two Brent solvers in MPFR, for comparison with RModAB in the tests.
 * Both have the interface, return codes and conventions of
 * modab_mpfr_find_root: working precision = precision of root + 20 bits,
 * tol NULL = 2^(11 - working precision), maxsteps <= 0 = max(200, 2*wprec + e),
 * stop when the bracket is narrower than tol*max(1, |x|).
 *
 * brent_mpfr_find_root  Brent's method as he published it (zeroin):
 *     R. P. Brent, An algorithm with guaranteed convergence for finding a
 *     zero of a function, The Computer Journal 14(4), 1971, 422-425;
 *     Algorithms for Minimization without Derivatives, 1973, chapter 4.
 *     Translated from C#/Root/Solvers/Brent.cs, with its tolerance
 *     (aTol + rTol*|b|)/2 replaced by tol*max(1, |b|)/2, so it stops on the
 *     same bracket width as RModAB.
 *
 * brent_mpfr_mpmath  the Brent class of mpmath's development version
 *     (mpmath.calculus.optimization on GitHub; the textbook variant with
 *     mflag), driven as mpmath.findroot drives it. Each operation is done in
 *     the same order and rounding as in mpmath, so the roots and the
 *     evaluations are the same as test/brent_reference.py gives. It fails
 *     (MODAB_MPFR_NAN) where mpmath raises ZeroDivisionError.
 */

#include "modab_mpfr.h"

int brent_mpfr_find_root(mpfr_ptr root, modab_mpfr_func f, void *data,
                         mpfr_srcptr a, mpfr_srcptr b, mpfr_srcptr tol,
                         long maxsteps, long *evaluations);

int brent_mpfr_mpmath(mpfr_ptr root, modab_mpfr_func f, void *data,
                      mpfr_srcptr a, mpfr_srcptr b, mpfr_srcptr tol,
                      long maxsteps, long *evaluations);

#endif /* BRENT_MPFR_H */
