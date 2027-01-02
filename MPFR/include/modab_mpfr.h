#ifndef MODAB_MPFR_H
#define MODAB_MPFR_H

/*
 * Rational Modified Anderson-Bjorck (RModAB) root finder in arbitrary
 * precision with MPFR.
 *
 * A port of C#/Root/Solvers/RModAB.cs and C/src/ModAB.c, with the operations
 * of the solver in the same order. For roots of 172 bits (about 51 digits) or
 * more, f is evaluated at a lower precision while the bracket is still wide,
 * and the result is confirmed at the working precision. Below that, f always
 * has the working precision; with 53 bits and the same tolerance, it is
 * evaluated at the same points as in the C version, except at flat (multiple) and
 * steep roots, where the exponent of f is found more exactly here.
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

/* The function f(x). It must set y = f(x), to the precision of y, which must
 * not be changed. data is passed through unchanged.
 *
 * The precision of x and y can be different in each call, from 128 bits up to
 * the working precision (the precision of the root + MODAB_MPFR_GUARD_BITS).
 * Do not assume that they are equal: x is exact, and can have more bits than y.
 * f should calculate with the precision of y, mpfr_get_prec(y), also for its
 * constants. If it always calculates with the working precision, the result is
 * right, but no time is saved. */
typedef void (*modab_mpfr_func)(mpfr_ptr y, mpfr_srcptr x, void *data);

enum {
    MODAB_MPFR_OK = 0,              /* converged, or f(x) == 0 found */
    MODAB_MPFR_MAXSTEPS = 1,        /* tol not reached within maxsteps, or no numbers are
                                     * left in the bracket; root holds the last point */
    MODAB_MPFR_NO_SIGN_CHANGE = -1, /* f(a) and f(b) have the same nonzero sign; root = NaN */
    MODAB_MPFR_NAN = -2,            /* f returned NaN; root = NaN */
    MODAB_MPFR_INVALID = -3         /* a, b or tol is not finite, or tol < 0; root = NaN,
                                     * and f is not called */
};

/*
 * Finds a root of f(x) = 0 in [a, b], where f(a) and f(b) have opposite signs
 * (or one of them is zero).
 *
 *   root        receives the root, rounded to its own precision. The working
 *               precision is mpfr_get_prec(root) + MODAB_MPFR_GUARD_BITS.
 *               It can be the same variable as a or b.
 *   f, data     the function and a pointer passed to it.
 *   a, b        the bracket, in any order; rounded to the working precision.
 *   tol         the search stops when the bracket is not wider than
 *               tol * max(1, |x|). NULL: 2^(11 - working precision), the
 *               default of mpmath.findroot (about 9 bits beyond the precision
 *               of the root).
 *   maxsteps    the maximum number of steps; <= 0: max(200, 2*wprec + e),
 *               where 2^(e-1) <= b - a < 2^e, enough for bisection alone.
 *               If a sign of f was wrong at a lower precision, the search is
 *               repeated once at the working precision, with as many steps.
 *   evaluations if not NULL, receives the number of calls to f, at any
 *               precision.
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
