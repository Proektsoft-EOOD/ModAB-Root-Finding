#ifndef MODAB_MPFR_H
#define MODAB_MPFR_H

/*
 * Rational Modified Anderson-Bjorck (RModAB) root finder in arbitrary
 * precision with MPFR.
 *
 * A port of Python/mpmath/modab_rational.py (the 4-point RModAB of
 * C#/Root/Solvers/RModAB.cs). Every operation of the solver is done in the
 * same order and with the same rounding (round to nearest, ties to even) as
 * in mpmath, so for the same residuals the points, the root and the number of
 * evaluations are the same.
 *
 *     Ganchovski, N.; Smith, O.; Rackauckas, C.; Tomov, L.; Traykov, A.
 *     Improvements to the Modified Anderson-Bjorck (modAB) Root-Finding
 *     Algorithm. Algorithms 2026, 19, 332. https://doi.org/10.3390/a19050332
 */

#include <mpfr.h>

#ifdef __cplusplus
extern "C" {
#endif

/* Guard bits added to the precision of the root for the working precision,
 * as mpmath.findroot does. */
#define MODAB_MPFR_GUARD_BITS 20

/* The function f(x). It must set y = f(x). y and x both have the working
 * precision (the precision of the root + MODAB_MPFR_GUARD_BITS), and y must
 * not be changed to another precision. data is passed through unchanged. */
typedef void (*modab_mpfr_func)(mpfr_ptr y, mpfr_srcptr x, void *data);

enum {
    MODAB_MPFR_OK = 0,              /* converged, or f(x) == 0 found */
    MODAB_MPFR_MAXSTEPS = 1,        /* stopped at maxsteps; root holds the last point */
    MODAB_MPFR_NO_SIGN_CHANGE = -1, /* f(a) and f(b) have the same nonzero sign; root = NaN */
    MODAB_MPFR_NAN = -2             /* f returned NaN; root = NaN */
};

/*
 * Finds a root of f(x) = 0 in [a, b], where f(a) and f(b) have opposite signs
 * (or one of them is zero).
 *
 *   root        receives the root, rounded to its own precision. The working
 *               precision is mpfr_get_prec(root) + MODAB_MPFR_GUARD_BITS.
 *   f, data     the function and a pointer passed to it.
 *   a, b        the bracket, in any order; rounded to the working precision.
 *   tol         the search stops when the bracket is narrower than
 *               tol * max(1, |x|). NULL: 2^(11 - working precision), the
 *               default of mpmath.findroot (about 9 bits beyond the precision
 *               of the root).
 *   maxsteps    the maximum number of steps; <= 0: max(200, 2*wprec + e),
 *               where 2^(e-1) <= b - a < 2^e, enough for bisection alone.
 *   evaluations if not NULL, receives the number of calls to f.
 *
 * Returns one of the MODAB_MPFR_* codes. The MPFR exponent range is not
 * changed; with the default range, overflow cannot happen in practice.
 * The function is reentrant: it keeps no global state.
 */
int modab_mpfr_find_root(mpfr_ptr root, modab_mpfr_func f, void *data,
                         mpfr_srcptr a, mpfr_srcptr b, mpfr_srcptr tol,
                         long maxsteps, long *evaluations);

/* The number of bits for n decimal digits, as mpmath's dps_to_prec:
 * round((n + 1) * log2(10)). */
mpfr_prec_t modab_mpfr_dps_to_prec(long n);

#ifdef __cplusplus
}
#endif

#endif /* MODAB_MPFR_H */
