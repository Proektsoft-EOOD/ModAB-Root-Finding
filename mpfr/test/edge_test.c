/* Edge cases of modab_mpfr_find_root: return codes, arguments, precisions. */
#include <stdio.h>
#include "modab_mpfr.h"

#define R MPFR_RNDN

static int failures = 0;

static void check(int cond, const char *what) {
    printf("%-58s %s\n", what, cond ? "ok" : "FAILED");
    failures += !cond;
}

/* y = x^2 - c, c = *(double *)data */
static void sq(mpfr_ptr y, mpfr_srcptr x, void *data) {
    mpfr_sqr(y, x, R);
    mpfr_sub_d(y, y, *(const double *)data, R);
}

/* x - 0.75, but NaN for lo < x < hi, (lo, hi) = data */
static void nan_band(mpfr_ptr y, mpfr_srcptr x, void *data) {
    const double *band = data;
    if (mpfr_cmp_d(x, band[0]) > 0 && mpfr_cmp_d(x, band[1]) < 0)
        mpfr_set_nan(y);
    else
        mpfr_sub_d(y, x, 0.75, R);
}

/* x - 1 */
static void lin(mpfr_ptr y, mpfr_srcptr x, void *data) {
    (void)data;
    mpfr_sub_ui(y, x, 1, R);
}

/* |x - sqrt(c)| <= d */
static int near_sqrt(mpfr_srcptr x, double c, double d) {
    mpfr_t s;
    mpfr_init2(s, mpfr_get_prec(x) + 10);
    mpfr_set_d(s, c, R);
    mpfr_sqrt(s, s, R);
    mpfr_sub(s, s, x, R);
    mpfr_abs(s, s, R);
    int ok = mpfr_cmp_d(s, d) <= 0;
    mpfr_clear(s);
    return ok;
}

int main(void) {
    mpfr_t root, a, b, tol, r2;
    long n, nfull;
    int st;
    double two = 2, minus1 = -1, zero = 0;
    mpfr_init2(root, 200);
    mpfr_init2(r2, 2);
    mpfr_inits2(64, a, b, tol, (mpfr_ptr)0);

    mpfr_set_ui(a, 0, R);
    mpfr_set_ui(b, 1, R);
    st = modab_mpfr_find_root(root, sq, &minus1, a, b, NULL, 0, &n);
    check(st == MODAB_MPFR_NO_SIGN_CHANGE && mpfr_nan_p(root) && n == 2,
          "x^2 + 1 on [0, 1]: no sign change, NaN, 2 evaluations");

    double right[2] = {0.9, 2};
    st = modab_mpfr_find_root(root, nan_band, right, a, b, NULL, 0, &n);
    check(st == MODAB_MPFR_NAN && mpfr_nan_p(root) && n == 2,
          "NaN at the endpoint b");

    double inside[2] = {0.3, 0.6};
    st = modab_mpfr_find_root(root, nan_band, inside, a, b, NULL, 0, &n);
    check(st == MODAB_MPFR_NAN && mpfr_nan_p(root) && n == 3,
          "NaN at the first midpoint 0.5");

    mpfr_set_ui(a, 2, R);
    mpfr_set_ui(b, 1, R);
    st = modab_mpfr_find_root(root, sq, &two, a, b, NULL, 0, &n);
    check(st == MODAB_MPFR_OK && near_sqrt(root, 2, 1e-59),
          "x^2 - 2 on the reversed bracket [2, 1]");

    mpfr_set_ui(a, 0, R);
    mpfr_set_ui(b, 1, R);
    st = modab_mpfr_find_root(root, sq, &zero, a, b, NULL, 0, &n);
    check(st == MODAB_MPFR_OK && mpfr_zero_p(root) && n == 2,
          "f(a) == 0 returns a after 2 evaluations");

    mpfr_set_ui(a, 1, R);
    mpfr_set_ui(b, 2, R);
    st = modab_mpfr_find_root(root, sq, &two, a, b, NULL, 3, &n);
    check(st == MODAB_MPFR_MAXSTEPS && mpfr_number_p(root) && n == 4,
          "maxsteps = 3: MODAB_MPFR_MAXSTEPS after 2 + 2 evaluations");

    modab_mpfr_find_root(root, sq, &two, a, b, NULL, 0, &nfull);
    mpfr_set_d(tol, 1e-12, R);
    st = modab_mpfr_find_root(root, sq, &two, a, b, tol, 0, &n);
    check(st == MODAB_MPFR_OK && near_sqrt(root, 2, 2e-12) && n < nfull,
          "tol = 1e-12: fewer evaluations, |x - sqrt 2| <= 2e-12");

    mpfr_set_d(a, -1e300, R);
    mpfr_set_d(b, 1e300, R);
    st = modab_mpfr_find_root(root, lin, NULL, a, b, NULL, 0, &n);
    check(st == MODAB_MPFR_OK && mpfr_cmp_ui(root, 1) == 0,
          "x - 1 on [-1e300, 1e300]");

    mpfr_set_ui(a, 1, R);
    mpfr_set_ui(b, 2, R);
    st = modab_mpfr_find_root(r2, sq, &two, a, b, NULL, 0, &n);
    check(st == MODAB_MPFR_OK && mpfr_cmp_d(r2, 1.5) == 0,
          "2-bit root of x^2 - 2 is 1.5");

    mpfr_set_prec(r2, 100000);
    st = modab_mpfr_find_root(r2, sq, &two, a, b, NULL, 0, &n);
    {
        mpfr_t s;
        mpfr_init2(s, 100000);
        mpfr_sqrt_ui(s, 2, R);
        int same = mpfr_equal_p(s, r2);
        check(st == MODAB_MPFR_OK && same,
              "100000-bit root of x^2 - 2 is the rounded sqrt(2)");
        printf("    (%ld evaluations)\n", n);
        mpfr_clear(s);
    }

    mpfr_clears(root, a, b, tol, r2, (mpfr_ptr)0);
    mpfr_free_cache();
    printf(failures ? "%d FAILED\n" : "All passed\n", failures);
    return failures != 0;
}
