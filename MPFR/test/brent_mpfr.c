/*
 * Brent's method in MPFR, for comparison with RModAB. See brent_mpfr.h.
 */
#include "brent_mpfr.h"

#define RND MPFR_RNDN

/* The settings shared with modab_mpfr_find_root. */
static void setup(mpfr_ptr tol, mpfr_srcptr tol_in, long *maxsteps,
                  mpfr_srcptr a, mpfr_srcptr b, mpfr_ptr scratch,
                  mpfr_prec_t wprec) {
    if (tol_in)
        mpfr_set(tol, tol_in, RND);
    else
        mpfr_set_ui_2exp(tol, 1, 11 - (mpfr_exp_t)wprec, RND);
    if (*maxsteps <= 0) {
        *maxsteps = 200;
        mpfr_sub(scratch, b, a, RND);
        if (mpfr_regular_p(scratch)) {
            long n = 2 * (long)wprec + (long)mpfr_get_exp(scratch);
            if (n > *maxsteps)
                *maxsteps = n;
        }
    }
}

/* m = tol*max(1, |x|) */
static void scaled_tol(mpfr_ptr m, mpfr_srcptr tol, mpfr_srcptr x) {
    mpfr_abs(m, x, RND);
    if (mpfr_cmp_ui(m, 1) < 0)
        mpfr_set_ui(m, 1, RND);
    mpfr_mul(m, tol, m, RND);
}

static int same_sign(mpfr_srcptr x, mpfr_srcptr y) {
    int sx = mpfr_sgn(x), sy = mpfr_sgn(y);
    return (sx < 0 && sy < 0) || (sx > 0 && sy > 0);
}

/* ------------------------------------------------------------------------ */
/* Brent's zeroin, from C#/Root/Solvers/Brent.cs                            */
/* ------------------------------------------------------------------------ */

int brent_mpfr_find_root(mpfr_ptr root, modab_mpfr_func f, void *data,
                         mpfr_srcptr a_in, mpfr_srcptr b_in, mpfr_srcptr tol_in,
                         long maxsteps, long *evaluations) {
    const mpfr_prec_t wprec = mpfr_get_prec(root) + MODAB_MPFR_GUARD_BITS;
    mpfr_t a, b, c, fa, fb, fc, d, e, xm, xtol, tol, s, p, q, r, t1, t2;
    mpfr_inits2(wprec, a, b, c, fa, fb, fc, d, e, xm, xtol, tol, s, p, q, r,
                t1, t2, (mpfr_ptr)0);
    long nf = 0;
    int status = MODAB_MPFR_MAXSTEPS;

    /* a = p1, b = p2, c = p3 of Brent.cs; b is the best point, [b, c] the bracket */
    if (mpfr_greater_p(a_in, b_in)) {
        mpfr_set(a, b_in, RND);
        mpfr_set(b, a_in, RND);
    } else {
        mpfr_set(a, a_in, RND);
        mpfr_set(b, b_in, RND);
    }
    setup(tol, tol_in, &maxsteps, a, b, t1, wprec);

    f(fa, a, data); ++nf;
    f(fb, b, data); ++nf;
    if (mpfr_nan_p(fa) || mpfr_nan_p(fb)) {
        status = MODAB_MPFR_NAN;
        goto fail;
    }
    if (mpfr_sgn(fa) * mpfr_sgn(fb) > 0) {
        status = MODAB_MPFR_NO_SIGN_CHANGE;
        goto fail;
    }
    mpfr_set(c, b, RND);
    mpfr_set(fc, fb, RND);
    mpfr_set_ui(d, 0, RND);
    mpfr_set_ui(e, 0, RND);

    for (long k = 1; k <= maxsteps; ++k) {
        if (same_sign(fb, fc)) {
            /* Rename a, b, c and adjust the bounding interval */
            mpfr_set(c, a, RND);
            mpfr_set(fc, fa, RND);
            mpfr_sub(d, b, a, RND);
            mpfr_set(e, d, RND);
        }
        if (mpfr_cmpabs(fc, fb) < 0) {
            /* a = b; b = c; c = a */
            mpfr_set(a, b, RND);
            mpfr_set(fa, fb, RND);
            mpfr_swap(b, c);
            mpfr_swap(fb, fc);
        }
        mpfr_sub(xm, c, b, RND);
        mpfr_div_2ui(xm, xm, 1, RND);
        scaled_tol(xtol, tol, b);
        mpfr_div_2ui(xtol, xtol, 1, RND);
        if (mpfr_zero_p(fb) || mpfr_cmpabs(xm, xtol) <= 0) {
            status = MODAB_MPFR_OK;
            break;
        }

        int bisect = 1;
        if (mpfr_cmpabs(e, xtol) >= 0 && mpfr_cmpabs(fa, fb) > 0) {
            /* Attempt inverse quadratic interpolation */
            mpfr_div(s, fb, fa, RND);
            if (mpfr_equal_p(a, c)) {
                mpfr_mul_2ui(p, xm, 1, RND);         /* p = 2*xm*s */
                mpfr_mul(p, p, s, RND);
                mpfr_ui_sub(q, 1, s, RND);            /* q = 1 - s */
            } else {
                mpfr_div(q, fa, fc, RND);
                mpfr_div(r, fb, fc, RND);
                /* p = s*(2*xm*q*(q - r) - (b - a)*(r - 1)) */
                mpfr_mul_2ui(t1, xm, 1, RND);
                mpfr_mul(t1, t1, q, RND);
                mpfr_sub(t2, q, r, RND);
                mpfr_mul(t1, t1, t2, RND);
                mpfr_sub(t2, b, a, RND);
                mpfr_sub_ui(p, r, 1, RND);
                mpfr_mul(t2, t2, p, RND);
                mpfr_sub(t1, t1, t2, RND);
                mpfr_mul(p, s, t1, RND);
                /* q = (q - 1)*(r - 1)*(s - 1) */
                mpfr_sub_ui(q, q, 1, RND);
                mpfr_sub_ui(r, r, 1, RND);
                mpfr_mul(q, q, r, RND);
                mpfr_sub_ui(t1, s, 1, RND);
                mpfr_mul(q, q, t1, RND);
            }
            /* Check whether in bounds */
            if (mpfr_sgn(p) > 0)
                mpfr_neg(q, q, RND);
            mpfr_abs(p, p, RND);
            /* min1 = 3*xm*q - |xtol*q|, min2 = |e*q| */
            mpfr_mul_ui(t1, xm, 3, RND);
            mpfr_mul(t1, t1, q, RND);
            mpfr_mul(t2, xtol, q, RND);
            mpfr_abs(t2, t2, RND);
            mpfr_sub(t1, t1, t2, RND);
            mpfr_mul(t2, e, q, RND);
            mpfr_abs(t2, t2, RND);
            if (mpfr_less_p(t2, t1))
                mpfr_swap(t1, t2);
            mpfr_mul_2ui(p, p, 1, RND);              /* 2*p (p is not needed after) */
            if (mpfr_less_p(p, t1)) {
                /* Accept interpolation: d = p/q with the undoubled p */
                mpfr_set(e, d, RND);
                mpfr_div_2ui(p, p, 1, RND);
                mpfr_div(d, p, q, RND);
                bisect = 0;
            }
        }
        if (bisect) {
            /* Interpolation failed or the bounds decrease too slowly */
            mpfr_set(d, xm, RND);
            mpfr_set(e, d, RND);
        }
        /* Move the last best guess to a, and evaluate the new trial root */
        mpfr_set(a, b, RND);
        mpfr_set(fa, fb, RND);
        if (mpfr_cmpabs(d, xtol) > 0)
            mpfr_add(b, b, d, RND);
        else if (mpfr_sgn(xm) > 0)
            mpfr_add(b, b, xtol, RND);
        else if (mpfr_sgn(xm) < 0)
            mpfr_sub(b, b, xtol, RND);
        f(fb, b, data); ++nf;
        if (mpfr_nan_p(fb)) {
            status = MODAB_MPFR_NAN;
            goto fail;
        }
    }
    mpfr_set(root, b, RND);
    goto done;
fail:
    mpfr_set_nan(root);
done:
    if (evaluations)
        *evaluations = nf;
    mpfr_clears(a, b, c, fa, fb, fc, d, e, xm, xtol, tol, s, p, q, r, t1, t2,
                (mpfr_ptr)0);
    return status;
}

/* ------------------------------------------------------------------------ */
/* mpmath.calculus.optimization.Brent, driven as mpmath.findroot drives it  */
/* ------------------------------------------------------------------------ */

int brent_mpfr_mpmath(mpfr_ptr root, modab_mpfr_func f, void *data,
                      mpfr_srcptr a_in, mpfr_srcptr b_in, mpfr_srcptr tol_in,
                      long maxsteps, long *evaluations) {
    const mpfr_prec_t wprec = mpfr_get_prec(root) + MODAB_MPFR_GUARD_BITS;
    mpfr_t a, b, c, d, fa, fb, fc, fs, s, tol, err, m, bl, t1, t2, t3, n1, n2;
    mpfr_inits2(wprec, a, b, c, d, fa, fb, fc, fs, s, tol, err, m, bl, t1, t2,
                t3, n1, n2, (mpfr_ptr)0);
    long nf = 0, k = 0;
    int status = MODAB_MPFR_OK;

    /* The bracket in the order given, as mpmath takes it */
    mpfr_set(a, a_in, RND);
    mpfr_set(b, b_in, RND);
    if (mpfr_greater_p(a, b))
        setup(tol, tol_in, &maxsteps, b, a, t1, wprec);
    else
        setup(tol, tol_in, &maxsteps, a, b, t1, wprec);

    f(fa, a, data); ++nf;
    f(fb, b, data); ++nf;
    if (mpfr_nan_p(fa) || mpfr_nan_p(fb)) {
        status = MODAB_MPFR_NAN;
        goto fail;
    }
    /* fa*fb > 0: mpmath's products neither overflow nor underflow, so this
     * is the sign of the product */
    if (mpfr_sgn(fa) * mpfr_sgn(fb) > 0) {
        status = MODAB_MPFR_NO_SIGN_CHANGE;
        goto fail;
    }
    if (mpfr_cmpabs(fa, fb) < 0) {
        mpfr_swap(a, b);
        mpfr_swap(fa, fb);
    }
    mpfr_set(c, a, RND);
    mpfr_set(fc, fa, RND);
    mpfr_set(d, c, RND);
    int mflag = 1;

    for (;;) {
        /* yield b, abs(b - a); findroot stops when the error is below
         * tol*max(1, |x|) or at maxsteps */
        ++k;
        mpfr_sub(err, b, a, RND);
        mpfr_abs(err, err, RND);
        scaled_tol(m, tol, b);
        if (mpfr_less_p(err, m))
            break;
        if (k >= maxsteps) {
            status = MODAB_MPFR_MAXSTEPS;
            break;
        }

        if (!mpfr_equal_p(fa, fc) && !mpfr_equal_p(fb, fc)) {
            /* Inverse quadratic interpolation:
             * s = (a*fb*fc)/((fa - fb)*(fa - fc)) + (b*fa*fc)/((fb - fa)*(fb - fc))
             *   + (c*fa*fb)/((fc - fa)*(fc - fb)) */
            mpfr_mul(t1, a, fb, RND);
            mpfr_mul(t1, t1, fc, RND);
            mpfr_sub(n1, fa, fb, RND);
            mpfr_sub(n2, fa, fc, RND);
            mpfr_mul(n1, n1, n2, RND);
            if (mpfr_zero_p(n1))
                goto zero_division;
            mpfr_div(t1, t1, n1, RND);

            mpfr_mul(t2, b, fa, RND);
            mpfr_mul(t2, t2, fc, RND);
            mpfr_sub(n1, fb, fa, RND);
            mpfr_sub(n2, fb, fc, RND);
            mpfr_mul(n1, n1, n2, RND);
            if (mpfr_zero_p(n1))
                goto zero_division;
            mpfr_div(t2, t2, n1, RND);

            mpfr_mul(t3, c, fa, RND);
            mpfr_mul(t3, t3, fb, RND);
            mpfr_sub(n1, fc, fa, RND);
            mpfr_sub(n2, fc, fb, RND);
            mpfr_mul(n1, n1, n2, RND);
            if (mpfr_zero_p(n1))
                goto zero_division;
            mpfr_div(t3, t3, n1, RND);

            mpfr_add(s, t1, t2, RND);
            mpfr_add(s, s, t3, RND);
        } else {
            /* Secant: s = b - fb*(b - a)/(fb - fa) */
            mpfr_sub(n1, fb, fa, RND);
            if (mpfr_zero_p(n1))
                goto zero_division;
            mpfr_sub(t1, b, a, RND);
            mpfr_mul(t1, fb, t1, RND);
            mpfr_div(t1, t1, n1, RND);
            mpfr_sub(s, b, t1, RND);
        }

        /* bound_lower = (3*a + b)/4 */
        mpfr_mul_ui(bl, a, 3, RND);
        mpfr_add(bl, bl, b, RND);
        mpfr_div_2ui(bl, bl, 2, RND);
        int between = (mpfr_lessequal_p(bl, s) && mpfr_lessequal_p(s, b)) ||
                      (mpfr_lessequal_p(b, s) && mpfr_lessequal_p(s, bl));

        /* delta = eps*max(1, |b|), eps = 2^(1 - wprec) */
        mpfr_abs(m, b, RND);
        if (mpfr_cmp_ui(m, 1) < 0)
            mpfr_set_ui(m, 1, RND);
        mpfr_mul_2si(m, m, 1 - (long)wprec, RND);

        mpfr_sub(t1, s, b, RND);                      /* |s - b| */
        mpfr_abs(t1, t1, RND);
        int bisect = !between;
        if (mflag) {
            mpfr_sub(t2, b, c, RND);                  /* |b - c| */
            mpfr_abs(t2, t2, RND);
            mpfr_div_2ui(t3, t2, 1, RND);
            bisect = bisect || mpfr_greaterequal_p(t1, t3) || mpfr_less_p(t2, m);
        } else {
            mpfr_sub(t2, c, d, RND);                  /* |c - d| */
            mpfr_abs(t2, t2, RND);
            mpfr_div_2ui(t3, t2, 1, RND);
            bisect = bisect || mpfr_greaterequal_p(t1, t3) || mpfr_less_p(t2, m);
        }
        if (bisect) {
            mpfr_add(s, a, b, RND);
            mpfr_div_2ui(s, s, 1, RND);
            mflag = 1;
        } else {
            mflag = 0;
        }

        f(fs, s, data); ++nf;
        if (mpfr_nan_p(fs)) {
            status = MODAB_MPFR_NAN;
            goto fail;
        }

        /* d = c; c = b; fc = fb */
        mpfr_swap(d, c);
        mpfr_set(c, b, RND);
        mpfr_set(fc, fb, RND);
        if (mpfr_sgn(fa) * mpfr_sgn(fs) < 0) {
            mpfr_swap(b, s);
            mpfr_swap(fb, fs);
        } else {
            mpfr_swap(a, s);
            mpfr_swap(fa, fs);
        }
        if (mpfr_cmpabs(fa, fb) < 0) {
            mpfr_swap(a, b);
            mpfr_swap(fa, fb);
        }
    }
    mpfr_set(root, b, RND);
    goto done;
zero_division:
    status = MODAB_MPFR_NAN;
fail:
    mpfr_set_nan(root);
done:
    if (evaluations)
        *evaluations = nf;
    mpfr_clears(a, b, c, d, fa, fb, fc, fs, s, tol, err, m, bl, t1, t2, t3, n1,
                n2, (mpfr_ptr)0);
    return status;
}
