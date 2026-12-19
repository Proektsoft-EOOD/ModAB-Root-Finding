/* cos(x) = x and a root of x^5 - x - 1 with the MPFR ModAB. */
#include <stdio.h>
#include "modab_mpfr.h"

/* y = cos(x) - x */
static void f(mpfr_ptr y, mpfr_srcptr x, void *data) {
    (void)data;
    mpfr_cos(y, x, MPFR_RNDN);
    mpfr_sub(y, y, x, MPFR_RNDN);
}

/* y = x^5 - x - c, with c passed through data */
static void g(mpfr_ptr y, mpfr_srcptr x, void *data) {
    mpfr_pow_ui(y, x, 5, MPFR_RNDN);
    mpfr_sub(y, y, x, MPFR_RNDN);
    mpfr_sub_d(y, y, *(const double *)data, MPFR_RNDN);
}

int main(void) {
    mpfr_t root, a, b;
    long n;
    mpfr_init2(root, modab_mpfr_dps_to_prec(50)); /* 50 digits */
    mpfr_inits2(53, a, b, (mpfr_ptr)0);

    mpfr_set_ui(a, 0, MPFR_RNDN);
    mpfr_set_ui(b, 1, MPFR_RNDN);
    if (modab_mpfr_find_root(root, f, NULL, a, b, NULL, 0, &n) == MODAB_MPFR_OK)
        mpfr_printf("cos(x) = x:     x = %.50Rf  (%ld evaluations)\n", root, n);

    double c = 1;
    mpfr_set_ui(b, 2, MPFR_RNDN);
    if (modab_mpfr_find_root(root, g, &c, a, b, NULL, 0, &n) == MODAB_MPFR_OK)
        mpfr_printf("x^5 - x - 1 = 0: x = %.50Rf  (%ld evaluations)\n", root, n);

    mpfr_clears(root, a, b, (mpfr_ptr)0);
    mpfr_free_cache();
    return 0;
}
