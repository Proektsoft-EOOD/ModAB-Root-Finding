/* Edge cases of modab_mpfr_find_root: return codes, arguments, precisions. */
#include <math.h>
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

/* x - r, or atan((x - r)*2^20) if steep; counts the points outside [lo, hi] */
typedef struct {
    mpfr_srcptr lo, hi, r;
    int steep;
    long outside;
} watched;

static void watch(mpfr_ptr y, mpfr_srcptr x, void *data) {
    watched *w = data;
    w->outside += mpfr_less_p(x, w->lo) || mpfr_greater_p(x, w->hi);
    mpfr_sub(y, x, w->r, R);
    if (w->steep) {
        mpfr_mul_2ui(y, y, 20, R);
        mpfr_atan(y, y, R);
    }
}

/* The root is next to an end of the bracket, and one end is a power of 2:
 * the numbers are twice as dense below it than above. */
static int stays_inside(mpfr_prec_t prec) {
    const mpfr_prec_t wprec = prec + MODAB_MPFR_GUARD_BITS;
    mpfr_t lo, hi, r, root;
    int ok = 1;
    mpfr_init2(root, prec);
    mpfr_inits2(wprec, lo, hi, r, (mpfr_ptr)0);
    for (int i = 0; i < 8 * (int)wprec; ++i) {
        mpfr_set_ui_2exp(lo, 1, i % 9 - 4, R);
        mpfr_mul_ui(hi, lo, 3, R);
        mpfr_mul_2si(r, lo, -(i >> 3), R); /* the distance from the end */
        if (i & 4)
            mpfr_sub(r, hi, r, R);
        else
            mpfr_add(r, lo, r, R);
        if (i & 1) {
            mpfr_swap(lo, hi);
            mpfr_neg(lo, lo, R);
            mpfr_neg(hi, hi, R);
            mpfr_neg(r, r, R);
        }
        watched w = {lo, hi, r, i & 2, 0};
        int st = modab_mpfr_find_root(root, watch, &w, lo, hi, NULL, 0, NULL);
        ok = ok && st == MODAB_MPFR_OK && w.outside == 0;
    }
    mpfr_clears(lo, hi, r, root, (mpfr_ptr)0);
    return ok;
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

/* Functions for which the precision of y is not what its size suggests.
 * The root is r = 1.2345..., or 1 for the polynomial. */
enum { CANCELLED, HIDDEN, POLYNOMIAL, SCALED, STEP, TINY_STEP, POLE, STEEP, MOVING, NOISY,
       WAVY, NDIFFICULT };

typedef struct {
    int kind;
    mpfr_prec_t least; /* the least precision of y */
} difficult;

static void difficult_function(mpfr_ptr y, mpfr_srcptr x, void *data) {
    difficult *d = data;
    const mpfr_prec_t p = mpfr_get_prec(y);
    mpfr_t r, u, v;
    if (p < d->least)
        d->least = p;
    mpfr_inits2(p, r, u, v, (mpfr_ptr)0);
    mpfr_set_str(r, "1.2345678909876543212345678909876543212345", 10, R);
    mpfr_sub(u, x, r, R);
    switch (d->kind) {
    case CANCELLED: /* x + 2^200 - r - 2^200 */
    case HIDDEN:    /* the same with 2^500: 0 at a lower precision */
        mpfr_set_ui_2exp(v, 1, d->kind == HIDDEN ? 500 : 200, R);
        mpfr_add(u, x, v, R);
        mpfr_sub(u, u, r, R);
        mpfr_sub(y, u, v, R);
        break;
    case POLYNOMIAL: /* (x - 1)*(x - 2)*...*(x - 20), expanded */
        {
            mpz_t c[21];
            for (int i = 0; i <= 20; ++i)
                mpz_init_set_ui(c[i], i == 0);
            for (unsigned long k = 1; k <= 20; ++k)
                for (int i = (int)k; i >= 0; --i) {
                    mpz_mul_ui(c[i], c[i], k);
                    mpz_neg(c[i], c[i]);
                    if (i > 0)
                        mpz_add(c[i], c[i], c[i - 1]);
                }
            mpfr_set_z(u, c[20], R);
            for (int i = 19; i >= 0; --i) {
                mpfr_mul(u, u, x, R);
                mpfr_add_z(u, u, c[i], R);
            }
            mpfr_set(y, u, R);
            for (int i = 0; i <= 20; ++i)
                mpz_clear(c[i]);
        }
        break;
    case SCALED: /* (exp(40*x) - exp(40*r))*2^-300 */
        mpfr_mul_ui(u, x, 40, R);
        mpfr_exp(u, u, R);
        mpfr_mul_ui(v, r, 40, R);
        mpfr_exp(v, v, R);
        mpfr_sub(y, u, v, R);
        mpfr_div_2ui(y, y, 300, R);
        break;
    case STEP:
        mpfr_set_si(y, mpfr_sgn(u) < 0 ? -1 : 1, R);
        break;
    case TINY_STEP: /* 1 far from the root, 2^-500 near it */
        mpfr_set_si(y, mpfr_sgn(u) < 0 ? -1 : 1, R);
        if (mpfr_zero_p(u) || mpfr_get_exp(u) < -1)
            mpfr_div_2ui(y, y, 500, R);
        break;
    case POLE: /* (x - r)/(2.5 - x) */
        mpfr_d_sub(v, 2.5, x, R);
        mpfr_div(y, u, v, R);
        break;
    case STEEP:
        mpfr_mul_2ui(u, u, 500, R);
        mpfr_atan(y, u, R);
        break;
    case MOVING: /* another root below 300 bits */
        if (p < 300) {
            mpfr_div_2ui(v, r, 40, R);
            mpfr_sub(u, u, v, R);
        }
        mpfr_set(y, u, R);
        break;
    case NOISY: /* errors of 2^-90 below 300 bits */
        if (p < 300) {
            mpfr_set_si_2exp(v, mpfr_get_exp(u) % 3 - 1, -90, R);
            mpfr_add(u, u, v, R);
        }
        mpfr_set(y, u, R);
        break;
    default: /* x - r + sin(1e30*x)/1000 */
        mpfr_set_str(v, "1e30", 10, R);
        mpfr_mul(v, v, x, R);
        mpfr_sin(v, v, R);
        mpfr_div_ui(v, v, 1000, R);
        mpfr_add(y, u, v, R);
    }
    mpfr_clears(r, u, v, (mpfr_ptr)0);
}

/* The sign of f at the working precision changes within 2 units of the last
 * bit of the root */
static int is_solved(int kind, mpfr_prec_t prec, mpfr_prec_t *least) {
    mpfr_t a, b, root, x, d, y;
    difficult data = {kind, MPFR_PREC_MAX};
    long n;
    mpfr_init2(root, prec);
    mpfr_inits2(prec + MODAB_MPFR_GUARD_BITS, a, b, x, d, y, (mpfr_ptr)0);
    mpfr_set_d(a, 0.6, R);
    mpfr_set_d(b, kind == POLYNOMIAL ? 1.7 : 2.25, R);
    int st = modab_mpfr_find_root(root, difficult_function, &data, a, b, NULL, 0, &n);
    *least = data.least;
    mpfr_set_ui_2exp(d, 1, 2 - (long)prec, R);
    mpfr_sub(x, root, d, R);
    difficult_function(y, x, &data);
    int s = mpfr_sgn(y);
    mpfr_add(x, root, d, R);
    difficult_function(y, x, &data);
    int ok = st == MODAB_MPFR_OK && s * mpfr_sgn(y) <= 0 && n < 2 * (long)prec + 50;
    mpfr_clears(a, b, root, x, d, y, (mpfr_ptr)0);
    return ok;
}

static void precision_tests(void) {
    static const char *names[NDIFFICULT] = {
        "x - r with 2^200 cancelled", "x - r with 2^500 cancelled", "expanded polynomial",
        "scaled by 2^-300", "step", "step of 2^-500 near the root", "root next to a pole",
        "very steep", "root that moves with the precision", "noise at a lower precision",
        "1000 waves of 1e-30" };
    char what[80];
    mpfr_prec_t least;
    for (int i = 0; i < NDIFFICULT; ++i) {
        int ok = is_solved(i, 171, &least) && least == 171 + MODAB_MPFR_GUARD_BITS;
        ok = ok && is_solved(i, 172, &least) && is_solved(i, 400, &least);
        ok = ok && is_solved(i, 1500, &least) && least == 128;
        snprintf(what, sizeof what, "Precision: %s", names[i]);
        check(ok, what);
    }
}

/* prec is the precision of the root. From 172 bits, the precision of f is incremental,
 * and a zero, NaN or no sign change is evaluated again. */
static void basic_tests(mpfr_prec_t prec) {
    const int varies = prec >= 172;
    const double exact = ldexp(1, 4 - (int)prec);
    mpfr_t root, a, b, tol;
    long n, nfull;
    int st;
    double two = 2, three = 3, minus1 = -1, zero = 0;
    printf("Root of %ld bits\n", (long)prec);
    mpfr_init2(root, prec);
    mpfr_inits2(64, a, b, tol, (mpfr_ptr)0);

    mpfr_set_ui(a, 0, R);
    mpfr_set_ui(b, 1, R);
    st = modab_mpfr_find_root(root, sq, &minus1, a, b, NULL, 0, &n);
    check(st == MODAB_MPFR_NO_SIGN_CHANGE && mpfr_nan_p(root) && n == (varies ? 4 : 2),
          "x^2 + 1 on [0, 1]: no sign change, NaN");

    double right[2] = {0.9, 2};
    st = modab_mpfr_find_root(root, nan_band, right, a, b, NULL, 0, &n);
    check(st == MODAB_MPFR_NAN && mpfr_nan_p(root) && n == (varies ? 4 : 2),
          "NaN at the endpoint b");

    double inside[2] = {0.3, 0.6};
    st = modab_mpfr_find_root(root, nan_band, inside, a, b, NULL, 0, &n);
    check(st == MODAB_MPFR_NAN && mpfr_nan_p(root) && n == (varies ? 6 : 3),
          "NaN at the first midpoint 0.5");

    mpfr_set_ui(a, 2, R);
    mpfr_set_ui(b, 1, R);
    st = modab_mpfr_find_root(root, sq, &two, a, b, NULL, 0, &n);
    check(st == MODAB_MPFR_OK && near_sqrt(root, 2, exact),
          "x^2 - 2 on the reversed bracket [2, 1]");

    mpfr_set_ui(a, 0, R);
    mpfr_set_ui(b, 1, R);
    st = modab_mpfr_find_root(root, sq, &zero, a, b, NULL, 0, &n);
    check(st == MODAB_MPFR_OK && mpfr_zero_p(root) && n == (varies ? 4 : 2),
          "f(a) == 0 returns a");

    st = modab_mpfr_find_root(root, lin, NULL, a, b, NULL, 0, &n);
    check(st == MODAB_MPFR_OK && mpfr_cmp_ui(root, 1) == 0 && n == (varies ? 4 : 2),
          "f(b) == 0 returns b");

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

    mpfr_set_zero(tol, 1);
    st = modab_mpfr_find_root(root, sq, &three, a, b, tol, 0, &n);
    check(st == MODAB_MPFR_MAXSTEPS && near_sqrt(root, 3, exact) && n < nfull + 10,
          "tol = 0: stops when no numbers are left in the bracket");

    mpfr_set_si(tol, -1, R);
    st = modab_mpfr_find_root(root, sq, &two, a, b, tol, 0, &n);
    check(st == MODAB_MPFR_INVALID && mpfr_nan_p(root) && n == 0, "tol < 0: invalid");

    mpfr_set_nan(tol);
    st = modab_mpfr_find_root(root, sq, &two, a, b, tol, 0, &n);
    check(st == MODAB_MPFR_INVALID && mpfr_nan_p(root) && n == 0, "tol = NaN: invalid");

    mpfr_set_inf(b, 1);
    st = modab_mpfr_find_root(root, sq, &two, a, b, NULL, 0, &n);
    check(st == MODAB_MPFR_INVALID && mpfr_nan_p(root) && n == 0, "b = infinity: invalid");

    check(stays_inside(2) && stays_inside(33) && stays_inside(100) && stays_inside(333),
          "root next to a power of 2: all points in the bracket");

    mpfr_set_d(a, -1e300, R);
    mpfr_set_d(b, 1e300, R);
    st = modab_mpfr_find_root(root, lin, NULL, a, b, NULL, 0, &n);
    check(st == MODAB_MPFR_OK && mpfr_cmp_ui(root, 1) == 0,
          "x - 1 on [-1e300, 1e300]");

    mpfr_clears(root, a, b, tol, (mpfr_ptr)0);
}

int main(void) {
    mpfr_t a, b, r2;
    double two = 2;
    long n;
    basic_tests(150);
    basic_tests(600);
    precision_tests();

    mpfr_init2(r2, 2);
    mpfr_inits2(64, a, b, (mpfr_ptr)0);
    mpfr_set_ui(a, 1, R);
    mpfr_set_ui(b, 2, R);
    int st = modab_mpfr_find_root(r2, sq, &two, a, b, NULL, 0, &n);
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

    mpfr_clears(a, b, r2, (mpfr_ptr)0);
    mpfr_free_cache();
    printf(failures ? "%d FAILED\n" : "All passed\n", failures);
    return failures != 0;
}
