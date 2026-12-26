/*
 * Records every evaluated point of RModAB and of Brent's zeroin on the 101
 * test problems, for make_report.py.
 *
 *   trace [dps] > trace_<dps>.txt
 *
 * Each point is given as log10|x_k - x*|, where x* is a reference root found
 * by RModAB from the same bracket with 64 more bits (as on the page
 * docs/ModAB-multiple-precision), and as the kind of step that produced it:
 *   E  an endpoint of the initial bracket
 *   B  bisection: x is the rounded midpoint of the bracket, computed as the
 *      solver computes it ((x1 + x2)/2 for RModAB, b + (c - b)/2 for Brent),
 *      and rounded to the precision of f, which is incremental in RModAB
 *   C  a closing step (RModAB) or a minimal step (Brent): x is within
 *      tol*max(1, |x|) of an endpoint of the bracket
 *   I  an interpolation step: anything else
 * The bracket is followed from the signs of f, as both solvers keep it.
 * Brent runs with no step limit, so its convergence can be seen to the end.
 * RModAB can evaluate a point again at a higher precision. That counts as an
 * evaluation, but the point is recorded once, with its last sign.
 *
 * Output, one block per problem:
 *   P name prec wprec floorL tolL xstarL refstatus
 *   S solver status evals errRootL limit      (limit: the default step limit)
 *   X solver k el kind                        (one line per evaluation)
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "problems.h"
#include "brent_mpfr.h"

#define R MPFR_RNDN
#define LOG10_2 0.30102999566398120

typedef struct {
    const problem *p;
    mpfr_prec_t wprec;
    mpfr_t *x;
    int *sign;
    mpfr_prec_t *prec; /* of f */
    long n, cap;
    int merge; /* record repeated points once */
} recorder;

static void recorded(mpfr_ptr y, mpfr_srcptr x, void *data) {
    recorder *r = data;
    r->p->f(y, x, NULL);
    const int sign = mpfr_nan_p(y) ? 0 : mpfr_sgn(y);
    if (r->merge)
        for (long i = r->n - 1; i >= 0; --i)
            if (mpfr_equal_p(r->x[i], x)) {
                r->sign[i] = sign;
                return;
            }
    if (r->n == r->cap) {
        long cap = r->cap ? 2 * r->cap : 256;
        r->x = realloc(r->x, cap * sizeof *r->x);
        r->sign = realloc(r->sign, cap * sizeof *r->sign);
        r->prec = realloc(r->prec, cap * sizeof *r->prec);
        for (long i = r->cap; i < cap; ++i)
            mpfr_init2(r->x[i], r->wprec);
        r->cap = cap;
    }
    mpfr_set(r->x[r->n], x, R);
    r->sign[r->n] = sign;
    r->prec[r->n] = mpfr_get_prec(y);
    ++r->n;
}

static double log10abs(mpfr_srcptr v) {
    if (mpfr_zero_p(v))
        return -INFINITY;
    if (!mpfr_number_p(v))
        return NAN;
    long e;
    double d = mpfr_get_d_2exp(&e, v, R);
    return log10(fabs(d)) + (double)e * LOG10_2;
}

static void print_el(double el) {
    if (isinf(el))
        printf("-inf");
    else
        printf("%.4f", el);
}

/* The kinds of the recorded points; brent selects the bisection formula. */
static void classify(const recorder *r, int brent, char *kind) {
    const mpfr_prec_t w = r->wprec;
    mpfr_t lo, hi, m1, m2, d, t;
    mpfr_inits2(w, lo, hi, m1, m2, d, t, (mpfr_ptr)0);
    int slo = 0, shi = 0;
    for (long k = 0; k < r->n; ++k) {
        if (k < 2) {
            kind[k] = 'E';
            if (k == 1) {
                int first_low = mpfr_lessequal_p(r->x[0], r->x[1]);
                mpfr_set(lo, r->x[first_low ? 0 : 1], R);
                mpfr_set(hi, r->x[first_low ? 1 : 0], R);
                slo = r->sign[first_low ? 0 : 1];
                shi = r->sign[first_low ? 1 : 0];
            }
            continue;
        }
        mpfr_srcptr x = r->x[k];
        int bis;
        if (!brent) {
            mpfr_add(m1, lo, hi, R);
            mpfr_div_2ui(m1, m1, 1, R);
            mpfr_t m;
            mpfr_init2(m, r->prec[k]);
            mpfr_set(m, m1, R);
            bis = mpfr_equal_p(x, m);
            mpfr_clear(m);
        } else {
            mpfr_sub(m1, hi, lo, R);           /* b = lo, c = hi */
            mpfr_div_2ui(m1, m1, 1, R);
            mpfr_add(m1, lo, m1, R);
            mpfr_sub(m2, lo, hi, R);           /* b = hi, c = lo */
            mpfr_div_2ui(m2, m2, 1, R);
            mpfr_add(m2, hi, m2, R);
            bis = mpfr_equal_p(x, m1) || mpfr_equal_p(x, m2);
        }
        if (bis) {
            kind[k] = 'B';
        } else {
            /* tol*max(1, |x|), tol = 2^(11 - wprec), times 1.01 for rounding */
            mpfr_abs(t, x, R);
            if (mpfr_cmp_ui(t, 1) < 0)
                mpfr_set_ui(t, 1, R);
            mpfr_mul_2si(t, t, 11 - (long)w, R);
            mpfr_mul_d(t, t, 1.01, R);
            mpfr_sub(d, x, lo, R);
            mpfr_abs(d, d, R);
            int close = mpfr_lessequal_p(d, t);
            mpfr_sub(d, x, hi, R);
            mpfr_abs(d, d, R);
            close = close || mpfr_lessequal_p(d, t);
            kind[k] = close ? 'C' : 'I';
        }
        /* The new point replaces the endpoint with its sign */
        int s = r->sign[k];
        if (s == 0) {
            mpfr_set(lo, x, R);
            mpfr_set(hi, x, R);
        } else if (s == slo) {
            mpfr_set(lo, x, R);
        } else if (s == shi) {
            mpfr_set(hi, x, R);
        }
    }
    mpfr_clears(lo, hi, m1, m2, d, t, (mpfr_ptr)0);
}

static const char *status_name(int s) {
    switch (s) {
    case MODAB_MPFR_OK: return "ok";
    case MODAB_MPFR_MAXSTEPS: return "maxsteps";
    case MODAB_MPFR_NO_SIGN_CHANGE: return "nosign";
    default: return "nan";
    }
}

int main(int argc, char **argv) {
    long dps = argc > 1 ? strtol(argv[1], NULL, 10) : 1000;
    const mpfr_prec_t prec = modab_mpfr_dps_to_prec(dps);
    const mpfr_prec_t wprec = prec + MODAB_MPFR_GUARD_BITS;
    const mpfr_prec_t rprec = prec + 64;

    mpfr_t a, b, root, ref, diff, ab;
    mpfr_inits2(64, a, b, (mpfr_ptr)0);
    mpfr_init2(root, prec);
    mpfr_init2(ref, rprec);
    mpfr_init2(diff, rprec + 64);
    mpfr_init2(ab, wprec);

    recorder rec = {0};
    rec.wprec = wprec;
    char *kind = NULL;
    long kind_cap = 0;

    for (int i = 0; i < nproblems; ++i) {
        const problem *p = &problems[i];
        mpfr_set_d(a, p->a, R);
        mpfr_set_d(b, p->b, R);

        long nref = 0;
        int rs = modab_mpfr_find_root(ref, p->f, NULL, a, b, NULL, 0, &nref);

        /* The default step limit, as in modab_mpfr_find_root */
        long limit = 200;
        mpfr_sub(ab, b, a, R);
        mpfr_abs(ab, ab, R);
        if (mpfr_regular_p(ab) && 2 * (long)wprec + (long)mpfr_get_exp(ab) > limit)
            limit = 2 * (long)wprec + (long)mpfr_get_exp(ab);

        for (int s = 0; s < 2; ++s) {
            rec.p = p;
            rec.n = 0;
            rec.merge = s == 0;
            long n = 0;
            int st = s == 0
                ? modab_mpfr_find_root(root, recorded, &rec, a, b, NULL, 0, &n)
                : brent_mpfr_find_root(root, recorded, &rec, a, b, NULL, 1000000000L, &n);
            if (s == 0) {
                /* the reference: the root itself if the reference solve failed */
                if (rs != MODAB_MPFR_OK)
                    mpfr_set(ref, root, R);
                double xstar = log10abs(ref);
                double scale = xstar > 0 ? xstar : 0;
                printf("P %s %ld %ld %.4f %.4f ", p->name, (long)prec, (long)wprec,
                       (10 - (double)wprec) * LOG10_2 + scale,
                       (11 - (double)wprec) * LOG10_2 + scale);
                print_el(xstar);
                printf(" %s\n", status_name(rs));
            }
            const char *name = s == 0 ? "rmodab" : "brent";
            mpfr_sub(diff, root, ref, R);
            printf("S %s %s %ld ", name, status_name(st), n);
            print_el(log10abs(diff));
            printf(" %ld\n", limit);
            if (rec.n > kind_cap) {
                kind_cap = rec.n;
                kind = realloc(kind, kind_cap);
            }
            classify(&rec, s == 1, kind);
            for (long k = 0; k < rec.n; ++k) {
                mpfr_sub(diff, rec.x[k], ref, R);
                printf("X %s %ld ", name, k + 1);
                print_el(log10abs(diff));
                printf(" %c\n", kind[k]);
            }
        }
        fflush(stdout);
    }
    for (long i = 0; i < rec.cap; ++i)
        mpfr_clear(rec.x[i]);
    free(rec.x);
    free(rec.sign);
    free(rec.prec);
    free(kind);
    mpfr_clears(a, b, root, ref, diff, ab, (mpfr_ptr)0);
    problems_free();
    mpfr_free_cache();
    return 0;
}
