/*
 * Rational Modified Anderson-Bjorck (RModAB) root finder with MPFR.
 *
 * Port of _find_root_mpf in Python/mpmath/modab_rational.py: the same steps,
 * with every rounded operation of mpmath done here too, in the same order
 * and rounded to nearest at the working precision, so the points, the root
 * and the evaluations are the same. As in the mpmath version, the guards that
 * exist in the C# and C code only because of the range of doubles (scaling by
 * 1/y2 and 1/w, the overflow-safe secant and switching test) are dropped,
 * since MPFR's exponent range is practically unbounded (2^(+-(2^30 - 1)) by
 * default). Rounding guards (clamps to the bracket, reuse of endpoint
 * residuals, the closing step) are kept, and divisions by zero are avoided
 * explicitly, as mpmath raises ZeroDivisionError there.
 *
 * Performance. The following give the same values as mpmath's operations,
 * since rounding to nearest is symmetric (round(-x) = -round(x)):
 *  - |y1| + |y2| for residuals of opposite signs is |y1 - y2|, so the
 *    secant weight |y1|/(|y1| + |y2|) is y1/(y1 - y2): two operations
 *    instead of four, and no copies;
 *  - round(c*|y|) = |round(c*y)|, so a comparison of |y3| with c*|y1| is
 *    mpfr_cmpabs(y3, c*y1), with no copy for the absolute value;
 *  - round(a - b) has the sign of a - b, so where only the sign of a
 *    difference is used (the curvature test) the two terms are compared;
 *  - products with powers of 2 (margin, and the default tol) are exact, so
 *    they are exponent shifts.
 * Values that mpmath computes twice (the bracket width) are computed once,
 * and the solver's own numbers are allocated in one block with MPFR's custom
 * interface. When the bracket shrinks, no number is copied: the points and
 * residuals stay where they are and only the pointers to them move, and a
 * scaled residual that is still equal to the true one points to it.
 */
#include <stdint.h>
#include "modab_mpfr.h"

#define RND MPFR_RNDN
#define LEFT (-1)
#define RIGHT 1

/* The solver's own numbers, in one block of memory. The residuals that are
 * passed to f (y1, y2, y3, and yl, yr, which trade places with them) are
 * allocated by MPFR as usual, so that f may treat its argument y as any
 * other mpfr_t (swap it, for example). */
enum {
    X1, X2, X3, XL, XR, F1, F2, W, TOL, THR, ONE, M0, M1, M2,
    T0, T1, T2, T3, T4, T5, T6, T7, T8, T9, T10, T11, T12, T13, T14, T15,
    NBLOCK
};
enum { Y1, Y2, Y3, YL, YR, NRES };

/* Scratch numbers of the helpers: clamp_step, ab_secant and
 * curvature_changes_sign use t[0..4]; rational_step3 and rational_step4 use
 * t[5..15], since they call clamp_step and ab_secant. */
typedef struct {
    mpfr_ptr t[16];
} scratch;

/* Exchanges two pointers; the numbers stay where they are. */
static void swap_pointers(mpfr_ptr *a, mpfr_ptr *b) {
    mpfr_ptr p = *a;
    *a = *b;
    *b = p;
}

/* The new point replaces an endpoint of the bracket, the endpoint becomes the
 * dropped point of its side, and the storage of the point dropped before is
 * free for the next new point. */
static void shift_pointers(mpfr_ptr *dropped, mpfr_ptr *endpoint, mpfr_ptr *new_point) {
    mpfr_ptr p = *dropped;
    *dropped = *endpoint;
    *endpoint = *new_point;
    *new_point = p;
}

/* m = 1 - y3/y, or 0.5 unless m > 0: the Anderson-Bjorck factor. */
static void ab_factor(mpfr_ptr m, mpfr_srcptr y3, mpfr_srcptr y) {
    mpfr_div(m, y3, y, RND);
    mpfr_ui_sub(m, 1, m, RND);
    if (mpfr_nan_p(m) || mpfr_sgn(m) <= 0)
        mpfr_set_d(m, 0.5, RND);
}

/* s = |y1|/(|y1| + |y2|) for y1, y2 of opposite signs, as y1/(y1 - y2). */
static void secant_weight(mpfr_ptr s, mpfr_srcptr y1, mpfr_srcptr y2) {
    mpfr_sub(s, y1, y2, RND);
    mpfr_div(s, y1, s, RND);
}

/* Secant point of the bracket (x1, y1), (x2, y2) of width w, where y1 and y2
 * have opposite signs: x = x1 + w*s, s = |y1|/(|y1| + |y2|), at most x2.
 * The midpoint when both residuals are infinite (s is NaN). */
static void ab_secant(scratch *ws, mpfr_ptr x, mpfr_srcptr x1, mpfr_srcptr y1,
                      mpfr_srcptr x2, mpfr_srcptr y2, mpfr_srcptr w) {
    mpfr_ptr s = ws->t[0];
    secant_weight(s, y1, y2);
    if (mpfr_nan_p(s)) {
        mpfr_add(x, x1, x2, RND);
        mpfr_div_2ui(x, x, 1, RND);
        return;
    }
    mpfr_mul(x, w, s, RND);
    mpfr_add(x, x1, x, RND);
    if (mpfr_less_p(x2, x))
        mpfr_set(x, x2, RND);
}

/* x = left if x < left. The clamp limit xs - d of clamp_step is rounded. When
 * x1 is a power of 2, the numbers just below it are twice as dense as those
 * above it, so xs can round to x1 while xs - d rounds to the number below x1,
 * outside the bracket. */
static void enforce_lower_bound(mpfr_ptr x, mpfr_srcptr left) {
    if (mpfr_less_p(x, left))
        mpfr_set(x, left, RND);
}

/* Keeps the rational step x within 0.7*d of the secant point xs, where d is
 * the distance from xs to the nearer endpoint, and within [x1, x2]. */
static void clamp_step(scratch *ws, mpfr_ptr x, mpfr_srcptr x1, mpfr_srcptr y1,
                       mpfr_srcptr x2, mpfr_srcptr y2, mpfr_srcptr w) {
    mpfr_ptr s = ws->t[0], xs = ws->t[1], s1 = ws->t[2], d = ws->t[3],
             lim = ws->t[4];
    secant_weight(s, y1, y2);
    mpfr_mul(xs, w, s, RND);
    mpfr_add(xs, x1, xs, RND);
    mpfr_ui_sub(s1, 1, s, RND);
    mpfr_mul_d(d, w, 0.7, RND);
    mpfr_mul(d, d, mpfr_less_p(s1, s) ? s1 : s, RND);
    mpfr_sub(lim, xs, d, RND); /* lo */
    if (mpfr_less_p(x, lim)) {
        mpfr_swap(x, lim);
    } else {
        mpfr_add(lim, xs, d, RND); /* hi */
        if (mpfr_greater_p(x, lim))
            mpfr_swap(x, lim);
    }
    enforce_lower_bound(x, x1);
    if (mpfr_less_p(x2, x))
        mpfr_set(x, x2, RND);
}

/* Root of the model f(x) = (x - r)/(p*x + q) through the bracket (x1, y1),
 * (x2, y2) of width w, with Anderson-Bjorck scaled residuals, and the dropped
 * endpoint (x3, y3) outside it. For a straight line it gives the secant
 * point. Falls back to the secant point when there is no dropped endpoint
 * (has3 == 0), or when the model is degenerate or not finite. */
static void rational_step3(scratch *ws, mpfr_ptr x, mpfr_srcptr x1, mpfr_srcptr y1,
                           mpfr_srcptr x2, mpfr_srcptr y2, mpfr_srcptr w,
                           int has3, mpfr_srcptr x3, mpfr_srcptr y3) {
    if (has3) {
        mpfr_ptr u = ws->t[5], den = ws->t[6], p = ws->t[7], q = ws->t[8];
        mpfr_sub(u, x3, x1, RND);
        /* den = w*(y3 - y1)*y2 - u*y3*(y2 - y1) */
        mpfr_sub(den, y3, y1, RND);
        mpfr_mul(den, w, den, RND);
        mpfr_mul(den, den, y2, RND);
        mpfr_mul(p, u, y3, RND);
        mpfr_sub(q, y2, y1, RND);
        mpfr_mul(p, p, q, RND);
        mpfr_sub(den, den, p, RND);
        if (!mpfr_zero_p(den)) {
            /* t = w*u*y1*(y3 - y2)/den */
            mpfr_mul(p, w, u, RND);
            mpfr_mul(p, p, y1, RND);
            mpfr_sub(q, y3, y2, RND);
            mpfr_mul(p, p, q, RND);
            mpfr_div(p, p, den, RND);
            if (mpfr_number_p(p)) {
                mpfr_add(x, x1, p, RND);
                clamp_step(ws, x, x1, y1, x2, y2, w);
                return;
            }
        }
    }
    ab_secant(ws, x, x1, y1, x2, y2, w);
}

/* Root of the model f(x) = (x - r)/(p*x^2 + q*x + s) through the bracket
 * (x1, y1), (x2, y2) of width w, with Anderson-Bjorck scaled residuals, and
 * the dropped endpoints (xl, yl) left of it and (xr, yr) right of it. With
 * h = 1/f, r = x1 + h[x2, xl, xr]/h[x1, x2, xl, xr]; all h are multiplied by
 * y1*y2*yl*yr, so no division by a residual is needed. Falls back to the
 * secant point when the model is degenerate or not finite. */
static void rational_step4(scratch *ws, mpfr_ptr x, mpfr_srcptr x1, mpfr_srcptr y1,
                           mpfr_srcptr x2, mpfr_srcptr y2, mpfr_srcptr w,
                           mpfr_srcptr xl, mpfr_srcptr yl, mpfr_srcptr xr,
                           mpfr_srcptr yr) {
    mpfr_ptr u = ws->t[5], v = ws->t[6], d21 = ws->t[7], d2r = ws->t[8],
             wu = ws->t[9], wv = ws->t[10], A = ws->t[11], B = ws->t[12],
             C = ws->t[13], p = ws->t[14], q = ws->t[15];
    mpfr_sub(u, x1, xl, RND);
    mpfr_sub(v, xr, x2, RND);
    mpfr_sub(d21, y2, y1, RND);
    mpfr_sub(d2r, y2, yr, RND);
    mpfr_add(wu, w, u, RND);
    mpfr_add(wv, w, v, RND);
    /* A = yr*(yl*d21*u + (yl - y1)*y2*w) */
    mpfr_mul(p, yl, d21, RND);
    mpfr_mul(p, p, u, RND);
    mpfr_sub(q, yl, y1, RND);
    mpfr_mul(q, q, y2, RND);
    mpfr_mul(q, q, w, RND);
    mpfr_add(A, p, q, RND);
    mpfr_mul(A, yr, A, RND);
    /* B = yl*(y1*d2r*w + yr*d21*v) */
    mpfr_mul(p, y1, d2r, RND);
    mpfr_mul(p, p, w, RND);
    mpfr_mul(q, yr, d21, RND);
    mpfr_mul(q, q, v, RND);
    mpfr_add(B, p, q, RND);
    mpfr_mul(B, yl, B, RND);
    /* C = y1*(yl*d2r*(w + u) + yr*(y2 - yl)*v) */
    mpfr_mul(p, yl, d2r, RND);
    mpfr_mul(p, p, wu, RND);
    mpfr_sub(q, y2, yl, RND);
    mpfr_mul(q, yr, q, RND);
    mpfr_mul(q, q, v, RND);
    mpfr_add(C, p, q, RND);
    mpfr_mul(C, y1, C, RND);
    /* den = B*u*(w + u) + A*v*(w + v) */
    mpfr_mul(p, B, u, RND);
    mpfr_mul(p, p, wu, RND);
    mpfr_mul(q, A, v, RND);
    mpfr_mul(q, q, wv, RND);
    mpfr_add(p, p, q, RND);
    if (!mpfr_zero_p(p)) {
        /* t = w*C*u*(w + v)/den */
        mpfr_mul(q, w, C, RND);
        mpfr_mul(q, q, u, RND);
        mpfr_mul(q, q, wv, RND);
        mpfr_div(q, q, p, RND);
        if (mpfr_number_p(q)) {
            mpfr_add(x, x1, q, RND);
            clamp_step(ws, x, x1, y1, x2, y2, w);
            return;
        }
    }
    ab_secant(ws, x, x1, y1, x2, y2, w);
}

/* Sign of a - b, 0 if either is NaN (as the sign of round(a - b) in
 * mpmath, where NaN compares false both ways). */
static int sign_of_difference(mpfr_srcptr a, mpfr_srcptr b) {
    if (mpfr_nan_p(a) || mpfr_nan_p(b))
        return 0;
    return mpfr_cmp(a, b);
}

/* True if the second divided differences on (xl, x1, x2) and on
 * (x1, x2, xr) have opposite signs: an inflection within the bracket.
 *     pl = dy*(x1 - xl) - (y1 - yl)*w,   pr = (yr - y2)*w - dy*(xr - x2)
 * Only their signs are needed, so the two terms of each are compared. */
static int curvature_changes_sign(scratch *ws, mpfr_srcptr xl, mpfr_srcptr yl,
                                  mpfr_srcptr x1, mpfr_srcptr y1,
                                  mpfr_srcptr x2, mpfr_srcptr y2,
                                  mpfr_srcptr xr, mpfr_srcptr yr, mpfr_srcptr w) {
    mpfr_ptr dy = ws->t[0], p = ws->t[1], q = ws->t[2];
    mpfr_sub(dy, y2, y1, RND);
    mpfr_sub(p, x1, xl, RND);
    mpfr_mul(p, dy, p, RND);
    mpfr_sub(q, y1, yl, RND);
    mpfr_mul(q, q, w, RND);
    int sl = sign_of_difference(p, q);
    if (sl == 0)
        return 0;
    mpfr_sub(p, yr, y2, RND);
    mpfr_mul(p, p, w, RND);
    mpfr_sub(q, xr, x2, RND);
    mpfr_mul(q, dy, q, RND);
    int sr = sign_of_difference(p, q);
    return (sl < 0 && sr > 0) || (sl > 0 && sr < 0);
}

/* The tolerance tol*max(1, |x|), as mpmath computes it. When tol is a power
 * of 2, 2^tk (the default), the product is an exponent shift. */
typedef struct {
    mpfr_srcptr tol, one;
    int pow2;
    long tk;
} tolerance;

/* m = tol*max(1, |x|)*2^shift, shift <= 0 */
static void scaled_tol(mpfr_ptr m, const tolerance *t, mpfr_srcptr x, long shift) {
    if (mpfr_cmpabs(x, t->one) > 0) {
        if (t->pow2) {
            mpfr_mul_2si(m, x, t->tk + shift, RND);
            mpfr_abs(m, m, RND);
            return;
        }
        mpfr_abs(m, x, RND);
        mpfr_mul(m, t->tol, m, RND);
    } else {
        mpfr_set(m, t->tol, RND);
    }
    mpfr_mul_2si(m, m, shift, RND);
}

/* w < tol*max(1, |x|), with m as scratch */
static int below_tol(mpfr_srcptr w, const tolerance *t, mpfr_srcptr x, mpfr_ptr m) {
    if (mpfr_cmpabs(x, t->one) <= 0)
        return mpfr_less_p(w, t->tol);
    if (t->pow2) {
        mpfr_mul_2si(m, x, t->tk, RND);
        return mpfr_cmpabs(w, m) < 0; /* w >= 0 */
    }
    scaled_tol(m, t, x, 0);
    return mpfr_less_p(w, m);
}

mpfr_prec_t modab_mpfr_dps_to_prec(long n) {
    double p = (double)(n + 1) * 3.3219280948873626 + 0.5;
    return p < 1.0 ? 1 : (mpfr_prec_t)p;
}

int modab_mpfr_find_root(mpfr_ptr root, modab_mpfr_func f, void *data,
                         mpfr_srcptr a, mpfr_srcptr b, mpfr_srcptr tol_in,
                         long maxsteps, long *evaluations) {
    const mpfr_prec_t wprec = mpfr_get_prec(root) + MODAB_MPFR_GUARD_BITS;
    mpfr_t v[NBLOCK], y[NRES];
    long nf = 0, k = 0;
    int status = MODAB_MPFR_OK;

    /* One block for the solver's numbers, from GMP's allocator */
    void *(*alloc)(size_t);
    void (*release)(void *, size_t);
    mp_get_memory_functions(&alloc, NULL, &release);
    const size_t size = mpfr_custom_get_size(wprec);
    char *block = alloc(size * NBLOCK);
    for (int i = 0; i < NBLOCK; ++i) {
        void *p = block + i * size;
        mpfr_custom_init(p, wprec);
        mpfr_custom_init_set(v[i], MPFR_ZERO_KIND, 0, wprec, p);
    }
    for (int i = 0; i < NRES; ++i)
        mpfr_init2(y[i], wprec);

    mpfr_ptr x1 = v[X1], x2 = v[X2], x3 = v[X3], xl = v[XL], xr = v[XR],
             w = v[W], tol = v[TOL], threshold = v[THR],
             m0 = v[M0], m1 = v[M1], m2 = v[M2];
    mpfr_ptr y1 = y[Y1], y2 = y[Y2], y3 = y[Y3], yl = y[YL], yr = y[YR];
    scratch ws;
    for (int i = 0; i < 16; ++i)
        ws.t[i] = v[T0 + i];
    mpfr_set_ui(v[ONE], 1, RND);

    /* Enforce the ordering x1 <= x2 */
    if (mpfr_greater_p(a, b)) {
        mpfr_set(x1, b, RND);
        mpfr_set(x2, a, RND);
    } else {
        mpfr_set(x1, a, RND);
        mpfr_set(x2, b, RND);
    }
    tolerance tl = {tol, v[ONE], 0, 0};
    if (tol_in)
        mpfr_set(tol, tol_in, RND);
    else
        mpfr_set_ui_2exp(tol, 1, 11 - (mpfr_exp_t)wprec, RND);
    if (mpfr_regular_p(tol) &&
        mpfr_cmp_ui_2exp(tol, 1, mpfr_get_exp(tol) - 1) == 0) {
        tl.pow2 = 1;
        tl.tk = (long)mpfr_get_exp(tol) - 1;
    }
    if (maxsteps <= 0) {
        maxsteps = 200;
        mpfr_sub(w, x2, x1, RND);
        if (mpfr_regular_p(w)) {
            long n = 2 * (long)wprec + (long)mpfr_get_exp(w);
            if (n > maxsteps)
                maxsteps = n;
        }
    }

    f(y1, x1, data); ++nf;
    f(y2, x2, data); ++nf;
    if (mpfr_nan_p(y1) || mpfr_nan_p(y2)) {
        status = MODAB_MPFR_NAN;
        goto fail;
    }
    if (mpfr_sgn(y1) * mpfr_sgn(y2) > 0) {
        status = MODAB_MPFR_NO_SIGN_CHANGE;
        goto fail;
    }
    if (mpfr_zero_p(y1)) {
        mpfr_set(root, x1, RND);
        goto done;
    }
    if (mpfr_zero_p(y2)) {
        mpfr_set(root, x2, RND);
        goto done;
    }

    /* (x1, y1), (x2, y2): the bracket with the true residuals;
     * f1, f2: the Anderson-Bjorck scaled residuals of the bracket. They point
     * to y1, y2 until they are scaled, and to v[F1], v[F2] after that. */
    mpfr_srcptr f1 = y1, f2 = y2;
    int ab = 0;           /* Anderson-Bjorck phase */
    int side = 0;         /* side moved on the previous Anderson-Bjorck step */
    int residual_steps = 0;
    int last = 0;         /* endpoint set by the last evaluation */
    int has_l = 0, has_r = 0; /* (xl, yl), (xr, yr): endpoints last dropped on each side */
    long halvings = 0;    /* margin of the switching test = 2^-halvings */

    for (;;) {
        mpfr_sub(w, x2, x1, RND);
        if (ab) {
            if (!has_l || !has_r) {
                /* 3 points, with the endpoint dropped by the last update */
                if (last == LEFT)
                    rational_step3(&ws, x3, x1, f1, x2, f2, w, has_l, xl, yl);
                else
                    rational_step3(&ws, x3, x1, f1, x2, f2, w, has_r, xr, yr);
            } else if (curvature_changes_sign(&ws, xl, yl, x1, y1, x2, y2, xr, yr, w)) {
                /* An inflection within the bracket: the secant does better. */
                ab_secant(&ws, x3, x1, f1, x2, f2, w);
            } else {
                rational_step4(&ws, x3, x1, f1, x2, f2, w, xl, yl, xr, yr);
            }
            /* Closing step: when Anderson-Bjorck converges from one side, move
             * half a tolerance past the endpoint just evaluated, so that the
             * bracket closes over the root. m0 = h, m1 = distance, m2 = x +- h */
            scaled_tol(m0, &tl, x3, -1);
            if (last == LEFT) {
                mpfr_sub(m1, x3, x1, RND);
                if (mpfr_less_p(m1, m0)) {
                    mpfr_add(m2, x1, m0, RND);
                    if (mpfr_less_p(m2, x2))
                        mpfr_swap(x3, m2);
                }
            } else {
                mpfr_sub(m1, x2, x3, RND);
                if (mpfr_less_p(m1, m0)) {
                    mpfr_sub(m2, x2, m0, RND);
                    if (mpfr_greater_p(m2, x1))
                        mpfr_swap(x3, m2);
                }
            }
        } else {
            mpfr_add(x3, x1, x2, RND);
            mpfr_div_2ui(x3, x3, 1, RND);
        }

        /* Stop when the bracket is below tol*max(1, |x|) */
        ++k;
        if (below_tol(w, &tl, x3, m0))
            break;
        if (k >= maxsteps) {
            status = MODAB_MPFR_MAXSTEPS;
            break;
        }

        /* A point that rounded onto an endpoint reuses its residual. */
        if (mpfr_equal_p(x3, x1))
            mpfr_set(y3, y1, RND);
        else if (mpfr_equal_p(x3, x2))
            mpfr_set(y3, y2, RND);
        else {
            f(y3, x3, data);
            ++nf;
        }
        if (mpfr_zero_p(y3))
            break;
        if (mpfr_nan_p(y3)) {
            status = MODAB_MPFR_NAN;
            goto fail;
        }
        const int pos3 = mpfr_sgn(y3) > 0;
        const int pos1 = mpfr_sgn(y1) > 0;

        int switching = 0;
        if (!ab) {
            /* Switch to Anderson-Bjorck where f looks close to linear:
             * |ym - y3| < k*(|ym| + |y3|)*margin, k = r^2,
             * r = 1 - |ym/(y2 - y1)|, ym = (y1 + y2)/2. m0 = ym */
            mpfr_add(m0, y1, y2, RND);
            mpfr_div_2ui(m0, m0, 1, RND);
            if (!mpfr_nan_p(m0)) {
                mpfr_sub(m1, y2, y1, RND);
                mpfr_div(m1, m0, m1, RND);
                mpfr_abs(m1, m1, RND);
                mpfr_ui_sub(m1, 1, m1, RND);
                mpfr_sqr(m1, m1, RND); /* k */
                /* |ym| + |y3| = |ym +- y3| */
                if ((mpfr_sgn(m0) > 0) == pos3)
                    mpfr_add(m2, m0, y3, RND);
                else
                    mpfr_sub(m2, m0, y3, RND);
                mpfr_abs(m2, m2, RND);
                mpfr_mul(m2, m1, m2, RND);
                mpfr_mul_2si(m2, m2, -halvings, RND);
                mpfr_sub(m1, m0, y3, RND);
                if (!mpfr_nan_p(m1) && !mpfr_nan_p(m2) && mpfr_cmpabs(m1, m2) < 0) {
                    ab = switching = 1;
                    mpfr_mul_2ui(threshold, w, 1, RND);
                    f1 = y1;
                    f2 = y2;
                }
            }
        }

        if (ab) {
            /* min(|y1|, |y2|) of the bracket before the update. The number
             * stays in place until the next call to f. */
            mpfr_srcptr ymin = mpfr_cmpabs(y2, y1) < 0 ? y2 : y1;
            if (pos3 == pos1) {
                if (side == LEFT) {
                    ab_factor(m0, y3, f1);
                    mpfr_mul(v[F2], f2, m0, RND);
                    f2 = v[F2];
                } else if (!switching) {
                    side = LEFT;
                } else {
                    /* A switching bisection on a plateau starts afresh. */
                    mpfr_mul_d(m0, y1, 0.99, RND);
                    if (mpfr_cmpabs(y3, m0) <= 0)
                        side = LEFT;
                }
                if (mpfr_equal_p(x3, x1)) {
                    swap_pointers(&x1, &x3);
                    swap_pointers(&y1, &y3);
                } else {
                    shift_pointers(&xl, &x1, &x3);
                    shift_pointers(&yl, &y1, &y3);
                    has_l = 1;
                }
                f1 = y1;
                last = LEFT;
            } else {
                if (side == RIGHT) {
                    ab_factor(m0, y3, f2);
                    mpfr_mul(v[F1], f1, m0, RND);
                    f1 = v[F1];
                } else if (!switching) {
                    side = RIGHT;
                } else {
                    mpfr_mul_d(m0, y2, 0.99, RND);
                    if (mpfr_cmpabs(y3, m0) <= 0)
                        side = RIGHT;
                }
                if (mpfr_equal_p(x3, x2)) {
                    swap_pointers(&x2, &x3);
                    swap_pointers(&y2, &y3);
                } else {
                    shift_pointers(&xr, &x2, &x3);
                    shift_pointers(&yr, &y2, &y3);
                    has_r = 1;
                }
                f2 = y2;
                last = RIGHT;
            }

            /* Return to bisection if the bracket does not shrink fast enough,
             * unless the residual still drops more than 42 times, or more
             * than 4 times for at most 3 consecutive steps. */
            mpfr_sub(m0, x2, x1, RND);
            if (mpfr_greater_p(m0, threshold)) {
                mpfr_srcptr ynew = last == LEFT ? y1 : y2; /* the new residual */
                mpfr_mul_ui(m2, ynew, 42, RND);
                if (mpfr_cmpabs(m2, ymin) < 0) {
                    /* fast residual progress: needs no cap */
                } else if (residual_steps < 3 &&
                           (mpfr_mul_ui(m2, ynew, 4, RND), mpfr_cmpabs(m2, ymin) < 0)) {
                    ++residual_steps;
                } else {
                    ab = 0;
                    side = 0;
                    ++halvings;
                    residual_steps = 0;
                }
            } else {
                residual_steps = 0;
            }
            mpfr_div_2ui(threshold, threshold, 1, RND);
        } else if (pos3 == pos1) {
            shift_pointers(&xl, &x1, &x3);
            shift_pointers(&yl, &y1, &y3);
            has_l = 1;
            last = LEFT;
        } else {
            shift_pointers(&xr, &x2, &x3);
            shift_pointers(&yr, &y2, &y3);
            has_r = 1;
            last = RIGHT;
        }
    }
    mpfr_set(root, x3, RND);
    goto done;

fail:
    mpfr_set_nan(root);
done:
    if (evaluations)
        *evaluations = nf;
    for (int i = 0; i < NRES; ++i)
        mpfr_clear(y[i]);
    release(block, size * NBLOCK);
    return status;
}
