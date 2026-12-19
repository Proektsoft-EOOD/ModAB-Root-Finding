/*
 * Runs the MPFR ModAB on the 101 test problems.
 *
 *   modab_mpfr_test [dps] [-x] [-s solver] [-m maxsteps]
 *
 * dps  decimal digits (default 30); the root gets modab_mpfr_dps_to_prec(dps)
 *      bits, the solver works with 20 more, as mpmath's find_root_mp.
 * -x   print the exact roots (odd mantissa in hex, binary exponent) in the
 *      format of reference.py, to compare with mpmath:
 *          modab_mpfr_test 50 -x > c.txt
 *          python reference.py 50 > py.txt
 *          diff c.txt py.txt
 * -s   the solver: rmodab (default), brent (Brent's zeroin) or mpbrent
 *      (mpmath's Brent class); see brent_mpfr.h. The Brent solvers are
 *      compared with brent_reference.py <dps> brent|mpbrent.
 * -m   the step limit (default: the solver's, max(200, 2*wprec + e)).
 *
 * Each root is graded at the working precision:
 *   ok    f changes sign (or is 0) within 2^(1-prec)*max(1, |x|) of x,
 *         i.e. within one unit of the last bit of the returned precision
 *   weak  ... within 2^(-wprec/2)*max(1, |x|) (about half the digits)
 *   fail  otherwise, or an error
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <gmp.h>
#include "problems.h"
#include "brent_mpfr.h"

#define R MPFR_RNDN

/* Wall time in seconds (C11 timespec_get: 100 ns resolution on Windows, unlike clock()) */
static double now(void) {
    struct timespec ts;
    timespec_get(&ts, TIME_UTC);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

/* True if f(x) == 0 or f changes sign on [x - d, x + d]. */
static int sign_change_within(modab_mpfr_func f, mpfr_srcptr x, mpfr_srcptr d,
                              mpfr_prec_t wprec) {
    mpfr_t t, fx, lo, hi;
    mpfr_inits2(wprec, t, fx, lo, hi, (mpfr_ptr)0);
    f(fx, x, NULL);
    int ok = mpfr_zero_p(fx);
    if (!ok) {
        mpfr_sub(t, x, d, R);
        f(lo, t, NULL);
        mpfr_add(t, x, d, R);
        f(hi, t, NULL);
        /* (lo <= 0 <= hi) or (hi <= 0 <= lo); false for NaN */
        int lo_le = !mpfr_nan_p(lo) && mpfr_sgn(lo) <= 0;
        int lo_ge = !mpfr_nan_p(lo) && mpfr_sgn(lo) >= 0;
        int hi_le = !mpfr_nan_p(hi) && mpfr_sgn(hi) <= 0;
        int hi_ge = !mpfr_nan_p(hi) && mpfr_sgn(hi) >= 0;
        ok = (lo_le && hi_ge) || (hi_le && lo_ge);
    }
    mpfr_clears(t, fx, lo, hi, (mpfr_ptr)0);
    return ok;
}

static const char *grade(const problem *p, mpfr_srcptr root, mpfr_prec_t prec,
                         mpfr_prec_t wprec) {
    mpfr_t x, scale, d;
    mpfr_inits2(wprec, x, scale, d, (mpfr_ptr)0);
    mpfr_set(x, root, R);
    mpfr_abs(scale, x, R);
    if (mpfr_cmp_ui(scale, 1) < 0)
        mpfr_set_ui(scale, 1, R);
    const char *s;
    mpfr_mul_2si(d, scale, 1 - (long)prec, R);
    if (sign_change_within(p->f, x, d, wprec)) {
        s = "ok";
    } else {
        mpfr_mul_2si(d, scale, -(((long)wprec + 1) / 2), R);
        s = sign_change_within(p->f, x, d, wprec) ? "weak" : "fail";
    }
    mpfr_clears(x, scale, d, (mpfr_ptr)0);
    return s;
}

/* Prints x as an odd mantissa in hex and a binary exponent, as mpmath's
 * _mpf_ = (sign, man, exp, bc) with man odd. */
static void print_exact(mpfr_srcptr x) {
    if (mpfr_zero_p(x)) {
        printf("0 0");
        return;
    }
    if (!mpfr_number_p(x)) {
        mpfr_printf("%Rg", x);
        return;
    }
    mpz_t m;
    mpz_init(m);
    long e = (long)mpfr_get_z_2exp(m, x);
    int neg = mpz_sgn(m) < 0;
    mpz_abs(m, m);
    mp_bitcnt_t s = mpz_scan1(m, 0);
    mpz_fdiv_q_2exp(m, m, s);
    e += (long)s;
    gmp_printf("%s%Zx %ld", neg ? "-" : "", m, e);
    mpz_clear(m);
}

int main(int argc, char **argv) {
    long dps = 30;
    int exact = 0;
    long maxsteps = 0;
    const char *solver_name = "rmodab";
    int (*solve)(mpfr_ptr, modab_mpfr_func, void *, mpfr_srcptr, mpfr_srcptr,
                 mpfr_srcptr, long, long *) = modab_mpfr_find_root;
    for (int i = 1; i < argc; ++i) {
        if (strcmp(argv[i], "-x") == 0) {
            exact = 1;
        } else if (strcmp(argv[i], "-m") == 0 && i + 1 < argc) {
            maxsteps = strtol(argv[++i], NULL, 10);
        } else if (strcmp(argv[i], "-s") == 0 && i + 1 < argc) {
            solver_name = argv[++i];
            if (strcmp(solver_name, "brent") == 0)
                solve = brent_mpfr_find_root;
            else if (strcmp(solver_name, "mpbrent") == 0)
                solve = brent_mpfr_mpmath;
            else if (strcmp(solver_name, "rmodab") != 0) {
                fprintf(stderr, "unknown solver %s: rmodab, brent or mpbrent\n", solver_name);
                return 2;
            }
        } else {
            dps = strtol(argv[i], NULL, 10);
        }
    }
    const mpfr_prec_t prec = modab_mpfr_dps_to_prec(dps);
    const mpfr_prec_t wprec = prec + MODAB_MPFR_GUARD_BITS;

    mpfr_t root, a, b;
    mpfr_init2(root, prec);
    mpfr_inits2(64, a, b, (mpfr_ptr)0);

    long total = 0;
    int nok = 0, nweak = 0, nfail = 0, ncapped = 0;
    double seconds = 0;
    if (!exact)
        printf("%s, MPFR %s, %ld digits (%ld bits, working precision %ld)\n\n"
               "%-5s %6s  %-4s  %s\n", solver_name, mpfr_get_version(), dps,
               (long)prec, (long)wprec, "Func", "Evals", "", "Root");
    for (int i = 0; i < nproblems; ++i) {
        const problem *p = &problems[i];
        long n = 0;
        mpfr_set_d(a, p->a, R);
        mpfr_set_d(b, p->b, R);
        double t0 = now();
        int status = solve(root, p->f, NULL, a, b, NULL, maxsteps, &n);
        seconds += now() - t0;
        total += n;
        const char *g = status < 0 ? "fail" : grade(p, root, prec, wprec);
        nok += g[0] == 'o';
        nweak += g[0] == 'w';
        nfail += g[0] == 'f';
        ncapped += status == MODAB_MPFR_MAXSTEPS;
        if (exact) {
            printf("%s %ld %s ", p->name, n, status < 0 ? "error" : g);
            print_exact(root);
            printf("\n");
        } else {
            mpfr_printf("%-5s %6ld  %-4s  %.*Rg", p->name, n, g,
                        (int)(dps < 40 ? dps : 40), root);
            if (status == MODAB_MPFR_MAXSTEPS)
                printf("  (maxsteps)");
            else if (status < 0)
                printf("  (error %d)", status);
            printf("\n");
        }
    }
    if (exact)
        printf("total %ld\n", total);
    else
        printf("\nTotal evaluations: %ld\nok %d, weak %d, fail %d, stopped at maxsteps %d\n"
               "Time: %.4f s\n", total, nok, nweak, nfail, ncapped, seconds);

    mpfr_clears(root, a, b, (mpfr_ptr)0);
    problems_free();
    mpfr_free_cache();
    return nfail ? 1 : 0;
}
