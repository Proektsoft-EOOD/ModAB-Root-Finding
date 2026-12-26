/*
 * The 101 test problems of Python/mpmath/tests/ModAB_test.py in MPFR.
 *
 * Every function does the operations of its Python lambda in the same order
 * (Python evaluates left to right), each rounded to nearest at the precision
 * of y, so that the residuals match mpmath's up to the rounding of the
 * elementary functions (correctly rounded in MPFR, nearly so in mpmath).
 * Decimal constants written as mpf('0.1') in Python are parsed from strings
 * at the working precision; float constants (7.143, 5e3, the brackets) are
 * the exact doubles, as mpmath converts floats exactly.
 *
 * The functions share a static pool of temporaries, so they are not
 * thread-safe.
 */
#include <math.h>
#include "problems.h"

#define R MPFR_RNDN
#define NT 4

static mpfr_t T[NT];
static mpfr_prec_t Tprec = 0;

/* Sets the temporaries to the precision of y. */
static void use_prec(mpfr_srcptr y) {
    mpfr_prec_t p = mpfr_get_prec(y);
    if (p == Tprec)
        return;
    for (int i = 0; i < NT; ++i) {
        if (Tprec == 0)
            mpfr_init2(T[i], p);
        else
            mpfr_set_prec(T[i], p);
    }
    Tprec = p;
}

void problems_free(void) {
    if (Tprec) {
        for (int i = 0; i < NT; ++i)
            mpfr_clear(T[i]);
        Tprec = 0;
    }
}

/* t = mpf(s) */
static void S(mpfr_ptr t, const char *s) { mpfr_set_str(t, s, 10, R); }
/* float(x) as mpmath computes it: rounded to 53 bits, then converted to a
 * double, which rounds a second time in the subnormal range (to_float uses
 * math.ldexp). With one correct rounding (mpfr_get_d), f78 has its sign
 * change at a slightly different point near 1.5*2^-1074, and at 1000 digits
 * the root differs from mpmath's. */
static double py_float(mpfr_srcptr x) {
    mpfr_t t;
    mpfr_init2(t, 53);
    mpfr_set(t, x, R);
    double d = mpfr_get_d(t, R);
    mpfr_clear(t);
    return d;
}

/* t = mpf(n) / d */
static void Q(mpfr_ptr t, unsigned long n, unsigned long d) {
    mpfr_set_ui(t, n, R);
    mpfr_div_ui(t, t, d, R);
}

#define FN(name) static void name(mpfr_ptr y, mpfr_srcptr x, void *data)
#define BEGIN (void)data; use_prec(y)

/* Sergio Galdino. A family of regula falsi root-finding methods */

FN(f01) { BEGIN; mpfr_pow_ui(y, x, 3, R); mpfr_sub_ui(y, y, 1, R); }

/* x**2 * (x**2 / 3 + sqrt(2) * sin(x)) - sqrt(3) / 18 */
FN(f02) {
    BEGIN;
    mpfr_sqr(T[0], x, R);
    mpfr_div_ui(T[1], T[0], 3, R);
    mpfr_sqrt_ui(T[2], 2, R);
    mpfr_sin(T[3], x, R);
    mpfr_mul(T[2], T[2], T[3], R);
    mpfr_add(T[1], T[1], T[2], R);
    mpfr_mul(T[0], T[0], T[1], R);
    mpfr_sqrt_ui(T[2], 3, R);
    mpfr_div_ui(T[2], T[2], 18, R);
    mpfr_sub(y, T[0], T[2], R);
}

FN(f03) { BEGIN; mpfr_pow_ui(y, x, 11, R); mpfr_mul_ui(y, y, 11, R); mpfr_sub_ui(y, y, 1, R); }
FN(f04) { BEGIN; mpfr_pow_ui(y, x, 3, R); mpfr_add_ui(y, y, 1, R); }

FN(f05) {
    BEGIN;
    mpfr_pow_ui(T[0], x, 3, R);
    mpfr_mul_ui(T[1], x, 2, R);
    mpfr_sub(T[0], T[0], T[1], R);
    mpfr_sub_ui(y, T[0], 5, R);
}

/* 2 * x * exp(-n) + 1 - 2 * exp(-n * x) */
static void g06(mpfr_ptr y, mpfr_srcptr x, long n) {
    mpfr_mul_ui(T[0], x, 2, R);
    mpfr_set_si(T[1], -n, R);
    mpfr_exp(T[1], T[1], R);
    mpfr_mul(T[0], T[0], T[1], R);
    mpfr_add_ui(T[0], T[0], 1, R);
    mpfr_mul_si(T[1], x, -n, R);
    mpfr_exp(T[1], T[1], R);
    mpfr_mul_ui(T[1], T[1], 2, R);
    mpfr_sub(y, T[0], T[1], R);
}
FN(f06) { BEGIN; g06(y, x, 5); }
FN(f07) { BEGIN; g06(y, x, 10); }
FN(f08) { BEGIN; g06(y, x, 20); }

/* (1 + (1 - n)**2) * x**2 - (1 - n * x)**2 */
static void g09(mpfr_ptr y, mpfr_srcptr x, long n) {
    mpfr_sqr(T[0], x, R);
    mpfr_mul_ui(T[0], T[0], (unsigned long)(1 + (1 - n) * (1 - n)), R);
    mpfr_mul_ui(T[1], x, (unsigned long)n, R);
    mpfr_ui_sub(T[1], 1, T[1], R);
    mpfr_sqr(T[1], T[1], R);
    mpfr_sub(y, T[0], T[1], R);
}
FN(f09) { BEGIN; g09(y, x, 5); }
FN(f10) { BEGIN; g09(y, x, 10); }
FN(f11) { BEGIN; g09(y, x, 20); }

/* x**2 - (1 - x)**n */
static void g12(mpfr_ptr y, mpfr_srcptr x, unsigned long n) {
    mpfr_sqr(T[0], x, R);
    mpfr_ui_sub(T[1], 1, x, R);
    mpfr_pow_ui(T[1], T[1], n, R);
    mpfr_sub(y, T[0], T[1], R);
}
FN(f12) { BEGIN; g12(y, x, 5); }
FN(f13) { BEGIN; g12(y, x, 10); }
FN(f14) { BEGIN; g12(y, x, 20); }

/* (1 + (1 - n)**4) * x - (1 - n * x)**4 */
static void g15(mpfr_ptr y, mpfr_srcptr x, long n) {
    long c = (1 - n) * (1 - n);
    mpfr_mul_ui(T[0], x, (unsigned long)(1 + c * c), R);
    mpfr_mul_ui(T[1], x, (unsigned long)n, R);
    mpfr_ui_sub(T[1], 1, T[1], R);
    mpfr_pow_ui(T[1], T[1], 4, R);
    mpfr_sub(y, T[0], T[1], R);
}
FN(f15) { BEGIN; g15(y, x, 5); }
FN(f16) { BEGIN; g15(y, x, 10); }
FN(f17) { BEGIN; g15(y, x, 20); }

/* exp(-n * x) * (x - 1) + x**n */
static void g18(mpfr_ptr y, mpfr_srcptr x, long n) {
    mpfr_mul_si(T[0], x, -n, R);
    mpfr_exp(T[0], T[0], R);
    mpfr_sub_ui(T[1], x, 1, R);
    mpfr_mul(T[0], T[0], T[1], R);
    mpfr_pow_ui(T[1], x, (unsigned long)n, R);
    mpfr_add(y, T[0], T[1], R);
}
FN(f18) { BEGIN; g18(y, x, 5); }
FN(f19) { BEGIN; g18(y, x, 10); }
FN(f20) { BEGIN; g18(y, x, 20); }

/* x**2 + sin(x / n) - mpf('0.25') */
static void g21(mpfr_ptr y, mpfr_srcptr x, unsigned long n) {
    mpfr_sqr(T[0], x, R);
    mpfr_div_ui(T[1], x, n, R);
    mpfr_sin(T[1], T[1], R);
    mpfr_add(T[0], T[0], T[1], R);
    S(T[1], "0.25");
    mpfr_sub(y, T[0], T[1], R);
}
FN(f21) { BEGIN; g21(y, x, 5); }
FN(f22) { BEGIN; g21(y, x, 10); }
FN(f23) { BEGIN; g21(y, x, 20); }

/* (x + 2) * (x + 1) * (x - 3)**3 */
FN(f24) {
    BEGIN;
    mpfr_add_ui(T[0], x, 2, R);
    mpfr_add_ui(T[1], x, 1, R);
    mpfr_mul(T[0], T[0], T[1], R);
    mpfr_sub_ui(T[1], x, 3, R);
    mpfr_pow_ui(T[1], T[1], 3, R);
    mpfr_mul(y, T[0], T[1], R);
}

/* (x - 4)**5 * log(x) */
FN(f25) {
    BEGIN;
    mpfr_sub_ui(T[0], x, 4, R);
    mpfr_pow_ui(T[0], T[0], 5, R);
    mpfr_log(T[1], x, R);
    mpfr_mul(y, T[0], T[1], R);
}

/* (sin(x) - x / 4)**3 */
FN(f26) {
    BEGIN;
    mpfr_sin(T[0], x, R);
    mpfr_div_ui(T[1], x, 4, R);
    mpfr_sub(T[0], T[0], T[1], R);
    mpfr_pow_ui(y, T[0], 3, R);
}

/* P = x + 1.11111: (81 - P*(108 - P*(54 - P*(12 - P)))) * sign(3 - P) */
FN(f27) {
    BEGIN;
    mpfr_add_d(T[1], x, 1.11111, R);
    mpfr_ui_sub(T[0], 12, T[1], R);
    mpfr_mul(T[0], T[1], T[0], R);
    mpfr_ui_sub(T[0], 54, T[0], R);
    mpfr_mul(T[0], T[1], T[0], R);
    mpfr_ui_sub(T[0], 108, T[0], R);
    mpfr_mul(T[0], T[1], T[0], R);
    mpfr_ui_sub(T[0], 81, T[0], R);
    int c = mpfr_cmp_ui(T[1], 3);
    if (c < 0)
        mpfr_set(y, T[0], R);
    else if (c > 0)
        mpfr_neg(y, T[0], R);
    else
        mpfr_set_zero(y, 1);
}

/* sin((x - 7.143)**3) */
FN(f28) {
    BEGIN;
    mpfr_sub_d(T[0], x, 7.143, R);
    mpfr_pow_ui(T[0], T[0], 3, R);
    mpfr_sin(y, T[0], R);
}

/* exp((x - 3)**5) - 1 */
FN(f29) {
    BEGIN;
    mpfr_sub_ui(T[0], x, 3, R);
    mpfr_pow_ui(T[0], T[0], 5, R);
    mpfr_exp(T[0], T[0], R);
    mpfr_sub_ui(y, T[0], 1, R);
}

/* exp((x - 3)**5) - exp(x - 1) */
FN(f30) {
    BEGIN;
    mpfr_sub_ui(T[0], x, 3, R);
    mpfr_pow_ui(T[0], T[0], 5, R);
    mpfr_exp(T[0], T[0], R);
    mpfr_sub_ui(T[1], x, 1, R);
    mpfr_exp(T[1], T[1], R);
    mpfr_sub(y, T[0], T[1], R);
}

/* pi - 1 / x */
FN(f31) {
    BEGIN;
    mpfr_const_pi(T[0], R);
    mpfr_ui_div(T[1], 1, x, R);
    mpfr_sub(y, T[0], T[1], R);
}

FN(f32) { BEGIN; mpfr_tan(T[0], x, R); mpfr_ui_sub(y, 4, T[0], R); }

FN(f33) {
    BEGIN;
    mpfr_cos(T[0], x, R);
    mpfr_pow_ui(T[1], x, 3, R);
    mpfr_sub(y, T[0], T[1], R);
}

/* Steven A. Stage. Comments on An Improvement to the Brent's Method */

FN(f34) { BEGIN; mpfr_cos(T[0], x, R); mpfr_sub(y, T[0], x, R); }

/* sqrt(|x - 2/3|) * (1 if x <= 2/3 else -1) - mpf('0.1') */
FN(f35) {
    BEGIN;
    Q(T[0], 2, 3);
    mpfr_sub(T[1], x, T[0], R);
    mpfr_abs(T[1], T[1], R);
    mpfr_sqrt(T[1], T[1], R);
    if (!mpfr_lessequal_p(x, T[0]))
        mpfr_neg(T[1], T[1], R);
    S(T[2], "0.1");
    mpfr_sub(y, T[1], T[2], R);
}

/* |x - 2/3|**mpf('0.2') * (1 if x <= 2/3 else -1) */
FN(f36) {
    BEGIN;
    Q(T[0], 2, 3);
    mpfr_sub(T[1], x, T[0], R);
    mpfr_abs(T[1], T[1], R);
    S(T[2], "0.2");
    mpfr_pow(T[1], T[1], T[2], R);
    if (mpfr_lessequal_p(x, T[0]))
        mpfr_set(y, T[1], R);
    else
        mpfr_neg(y, T[1], R);
}

/* (x - 7/9)**3 + (x - 7/9) * mpf('1e-3') */
FN(f37) {
    BEGIN;
    Q(T[0], 7, 9);
    mpfr_sub(T[1], x, T[0], R);
    mpfr_pow_ui(T[2], T[1], 3, R);
    S(T[3], "1e-3");
    mpfr_mul(T[1], T[1], T[3], R);
    mpfr_add(y, T[2], T[1], R);
}

FN(f38) {
    BEGIN;
    Q(T[0], 1, 3);
    mpfr_set_d(y, mpfr_lessequal_p(x, T[0]) ? -0.5 : 0.5, R);
}

FN(f39) {
    BEGIN;
    Q(T[0], 1, 3);
    if (mpfr_lessequal_p(x, T[0])) {
        S(y, "-1e-3");
    } else {
        S(T[1], "1e-3");
        mpfr_ui_sub(y, 1, T[1], R);
    }
}

/* 0 if x == 0 else 1 / (x - 2/3) */
FN(f40) {
    BEGIN;
    if (mpfr_zero_p(x)) {
        mpfr_set_zero(y, 1);
        return;
    }
    Q(T[0], 2, 3);
    mpfr_sub(T[0], x, T[0], R);
    mpfr_ui_div(y, 1, T[0], R);
}

/* A. Swift and G.R. Lindfield. Comparison of a Continuation Method with Brents Method */

/* 2 * x * exp(-5) - 2 * exp(-5 * x) + 1 */
FN(f41) {
    BEGIN;
    mpfr_mul_ui(T[0], x, 2, R);
    mpfr_set_si(T[1], -5, R);
    mpfr_exp(T[1], T[1], R);
    mpfr_mul(T[0], T[0], T[1], R);
    mpfr_mul_si(T[1], x, -5, R);
    mpfr_exp(T[1], T[1], R);
    mpfr_mul_ui(T[1], T[1], 2, R);
    mpfr_sub(T[0], T[0], T[1], R);
    mpfr_add_ui(y, T[0], 1, R);
}

/* (x**2 - x - 6) * (x**2 - 3 * x + 2) */
FN(f42) {
    BEGIN;
    mpfr_sqr(T[0], x, R);
    mpfr_sub(T[0], T[0], x, R);
    mpfr_sub_ui(T[0], T[0], 6, R);
    mpfr_sqr(T[1], x, R);
    mpfr_mul_ui(T[2], x, 3, R);
    mpfr_sub(T[1], T[1], T[2], R);
    mpfr_add_ui(T[1], T[1], 2, R);
    mpfr_mul(y, T[0], T[1], R);
}

FN(f43) { BEGIN; mpfr_pow_ui(y, x, 3, R); }
FN(f44) { BEGIN; mpfr_pow_ui(y, x, 5, R); }
FN(f45) { BEGIN; mpfr_pow_ui(y, x, 7, R); }

/* (exp(-5 * x) - x - mpf('0.5')) / x**5 */
FN(f46) {
    BEGIN;
    mpfr_mul_si(T[0], x, -5, R);
    mpfr_exp(T[0], T[0], R);
    mpfr_sub(T[0], T[0], x, R);
    S(T[1], "0.5");
    mpfr_sub(T[0], T[0], T[1], R);
    mpfr_pow_ui(T[1], x, 5, R);
    mpfr_div(y, T[0], T[1], R);
}

/* 1 / sqrt(x) - 2 * log(c * sqrt(x)) + mpf('0.8') */
static void g47(mpfr_ptr y, mpfr_srcptr x, double c) {
    mpfr_sqrt(T[0], x, R);
    mpfr_ui_div(T[1], 1, T[0], R);
    mpfr_mul_d(T[2], T[0], c, R);
    mpfr_log(T[2], T[2], R);
    mpfr_mul_ui(T[2], T[2], 2, R);
    mpfr_sub(T[1], T[1], T[2], R);
    S(T[2], "0.8");
    mpfr_add(y, T[1], T[2], R);
}
FN(f47) { BEGIN; g47(y, x, 5e3); }
FN(f48) { BEGIN; g47(y, x, 5e7); }

/* (-x**3 - x - 1) if x <= 0 else (x**mpf('0.333333333333333') - x - 1) */
FN(f49) {
    BEGIN;
    if (mpfr_sgn(x) <= 0) {
        mpfr_pow_ui(T[0], x, 3, R);
        mpfr_neg(T[0], T[0], R);
    } else {
        S(T[0], "0.333333333333333");
        mpfr_pow(T[0], x, T[0], R);
    }
    mpfr_sub(T[0], T[0], x, R);
    mpfr_sub_ui(y, T[0], 1, R);
}

/* x**3 - 2 * x - x + 3 */
FN(f50) {
    BEGIN;
    mpfr_pow_ui(T[0], x, 3, R);
    mpfr_mul_ui(T[1], x, 2, R);
    mpfr_sub(T[0], T[0], T[1], R);
    mpfr_sub(T[0], T[0], x, R);
    mpfr_add_ui(y, T[0], 3, R);
}

FN(f51) { BEGIN; mpfr_log(y, x, R); }

/* (10 - x) * exp(-10 * x) - x**10 + 1 */
FN(f52) {
    BEGIN;
    mpfr_ui_sub(T[0], 10, x, R);
    mpfr_mul_si(T[1], x, -10, R);
    mpfr_exp(T[1], T[1], R);
    mpfr_mul(T[0], T[0], T[1], R);
    mpfr_pow_ui(T[1], x, 10, R);
    mpfr_sub(T[0], T[0], T[1], R);
    mpfr_add_ui(y, T[0], 1, R);
}

/* exp(sin(x)) - x - 1 */
FN(f53) {
    BEGIN;
    mpfr_sin(T[0], x, R);
    mpfr_exp(T[0], T[0], R);
    mpfr_sub(T[0], T[0], x, R);
    mpfr_sub_ui(y, T[0], 1, R);
}

FN(f54) { BEGIN; mpfr_sin(T[0], x, R); mpfr_mul_ui(T[0], T[0], 2, R); mpfr_sub_ui(y, T[0], 1, R); }

/* (x - 1) * exp(-x) */
FN(f55) {
    BEGIN;
    mpfr_sub_ui(T[0], x, 1, R);
    mpfr_neg(T[1], x, R);
    mpfr_exp(T[1], T[1], R);
    mpfr_mul(y, T[0], T[1], R);
}

FN(f56) { BEGIN; mpfr_sub_ui(T[0], x, 1, R); mpfr_pow_ui(T[0], T[0], 3, R); mpfr_sub_ui(y, T[0], 1, R); }

/* exp(x**2 + 7 * x - 30) - 1 */
FN(f57) {
    BEGIN;
    mpfr_sqr(T[0], x, R);
    mpfr_mul_ui(T[1], x, 7, R);
    mpfr_add(T[0], T[0], T[1], R);
    mpfr_sub_ui(T[0], T[0], 30, R);
    mpfr_exp(T[0], T[0], R);
    mpfr_sub_ui(y, T[0], 1, R);
}

FN(f58) { BEGIN; mpfr_atan(T[0], x, R); mpfr_sub_ui(y, T[0], 1, R); }

/* exp(x) - 2 * x - 1 */
FN(f59) {
    BEGIN;
    mpfr_exp(T[0], x, R);
    mpfr_mul_ui(T[1], x, 2, R);
    mpfr_sub(T[0], T[0], T[1], R);
    mpfr_sub_ui(y, T[0], 1, R);
}

/* exp(-x) - x - sin(x) */
FN(f60) {
    BEGIN;
    mpfr_neg(T[0], x, R);
    mpfr_exp(T[0], T[0], R);
    mpfr_sub(T[0], T[0], x, R);
    mpfr_sin(T[1], x, R);
    mpfr_sub(y, T[0], T[1], R);
}

/* x**2 - sin(x)**2 - 1 */
FN(f61) {
    BEGIN;
    mpfr_sqr(T[0], x, R);
    mpfr_sin(T[1], x, R);
    mpfr_sqr(T[1], T[1], R);
    mpfr_sub(T[0], T[0], T[1], R);
    mpfr_sub_ui(y, T[0], 1, R);
}

FN(f62) { BEGIN; mpfr_sin(T[0], x, R); mpfr_div_ui(T[1], x, 2, R); mpfr_sub(y, T[0], T[1], R); }

/* Oliveira I. F. D., Takahashi R. H. C. An Enhancement of the Bisection
 * Method Average Performance Preserving Minmax Optimality */

FN(f63) { BEGIN; mpfr_exp(T[0], x, R); mpfr_mul(T[0], x, T[0], R); mpfr_sub_ui(y, T[0], 1, R); }
FN(f64) { BEGIN; S(T[0], "0.1"); mpfr_sub(T[0], x, T[0], R); mpfr_tan(y, T[0], R); }
FN(f65) { BEGIN; mpfr_sin(T[0], x, R); S(T[1], "0.5"); mpfr_add(y, T[0], T[1], R); }

/* 4 * x**5 + x * x + 1 */
FN(f66) {
    BEGIN;
    mpfr_pow_ui(T[0], x, 5, R);
    mpfr_mul_ui(T[0], T[0], 4, R);
    mpfr_mul(T[1], x, x, R);
    mpfr_add(T[0], T[0], T[1], R);
    mpfr_add_ui(y, T[0], 1, R);
}

FN(f67) { BEGIN; mpfr_pow_ui(T[0], x, 10, R); mpfr_add(T[0], x, T[0], R); mpfr_sub_ui(y, T[0], 1, R); }

/* pi**x - e */
FN(f68) {
    BEGIN;
    mpfr_const_pi(T[0], R);
    mpfr_pow(T[0], T[0], x, R);
    mpfr_set_ui(T[1], 1, R);
    mpfr_exp(T[1], T[1], R);
    mpfr_sub(y, T[0], T[1], R);
}

/* log(|x - 10/9|) */
FN(f69) { BEGIN; Q(T[0], 10, 9); mpfr_sub(T[0], x, T[0], R); mpfr_abs(T[0], T[0], R); mpfr_log(y, T[0], R); }

/* 1/3 + sign(x) * |x|**mpf('0.333333333333333') + x**3 */
FN(f70) {
    BEGIN;
    Q(T[0], 1, 3);
    if (mpfr_zero_p(x)) {
        mpfr_set_zero(T[1], 1);
    } else {
        mpfr_abs(T[1], x, R);
        S(T[2], "0.333333333333333");
        mpfr_pow(T[1], T[1], T[2], R);
        if (mpfr_sgn(x) < 0)
            mpfr_neg(T[1], T[1], R);
    }
    mpfr_add(T[0], T[0], T[1], R);
    mpfr_pow_ui(T[1], x, 3, R);
    mpfr_add(y, T[0], T[1], R);
}

/* (x + 2/3) / (x + 101/100) */
FN(f71) {
    BEGIN;
    Q(T[0], 2, 3);
    mpfr_add(T[0], x, T[0], R);
    Q(T[1], 101, 100);
    mpfr_add(T[1], x, T[1], R);
    mpfr_div(y, T[0], T[1], R);
}

/* (x * 1e6 - 1)**3 */
FN(f72) { BEGIN; mpfr_mul_ui(T[0], x, 1000000, R); mpfr_sub_ui(T[0], T[0], 1, R); mpfr_pow_ui(y, T[0], 3, R); }

/* exp(x) * (x * 1e6 - 1)**3 */
FN(f73) {
    BEGIN;
    mpfr_exp(T[0], x, R);
    mpfr_mul_ui(T[1], x, 1000000, R);
    mpfr_sub_ui(T[1], T[1], 1, R);
    mpfr_pow_ui(T[1], T[1], 3, R);
    mpfr_mul(y, T[0], T[1], R);
}

/* (x - 1/3)**2 * atan(x - 1/3) */
FN(f74) {
    BEGIN;
    Q(T[0], 1, 3);
    mpfr_sub(T[1], x, T[0], R);
    mpfr_sqr(T[2], T[1], R);
    mpfr_atan(T[1], T[1], R);
    mpfr_mul(y, T[2], T[1], R);
}

/* sign(3 * x - 1) * (1 - sqrt(1 - (3 * x - 1)**2 / 81)) */
FN(f75) {
    BEGIN;
    mpfr_mul_ui(T[0], x, 3, R);
    mpfr_sub_ui(T[0], T[0], 1, R);
    int s = mpfr_sgn(T[0]);
    mpfr_sqr(T[1], T[0], R);
    mpfr_div_ui(T[1], T[1], 81, R);
    mpfr_ui_sub(T[1], 1, T[1], R);
    mpfr_sqrt(T[1], T[1], R);
    mpfr_ui_sub(T[1], 1, T[1], R);
    if (s > 0)
        mpfr_set(y, T[1], R);
    else if (s < 0)
        mpfr_neg(y, T[1], R);
    else
        mpfr_set_zero(y, 1);
}

/* (1 + 1e6) / 1e6 if x > (1 - 1e6) / 1e6 else -1 */
FN(f76) {
    BEGIN;
    mpfr_set_ui(T[0], 1000000, R);
    mpfr_ui_sub(T[1], 1, T[0], R);
    mpfr_div(T[1], T[1], T[0], R);
    if (mpfr_greater_p(x, T[1])) {
        mpfr_add_ui(T[1], T[0], 1, R);
        mpfr_div(y, T[1], T[0], R);
    } else {
        mpfr_set_si(y, -1, R);
    }
}

/* 1 / (21 * x - 1) if x != 1/21 else 0 */
FN(f77) {
    BEGIN;
    Q(T[0], 1, 21);
    if (mpfr_equal_p(x, T[0])) {
        mpfr_set_zero(y, 1);
        return;
    }
    mpfr_mul_ui(T[1], x, 21, R);
    mpfr_sub_ui(T[1], T[1], 1, R);
    mpfr_ui_div(y, 1, T[1], R);
}

/* x * x / 4 + ceil(float(x) / 2) - mpf('0.5') */
FN(f78) {
    BEGIN;
    double c = ceil(py_float(x) / 2);
    mpfr_mul(T[0], x, x, R);
    mpfr_div_ui(T[0], T[0], 4, R);
    mpfr_add_d(T[0], T[0], c, R);
    S(T[1], "0.5");
    mpfr_sub(y, T[0], T[1], R);
}

/* ceil(10 * float(x) - 1) + mpf('0.5') */
FN(f79) {
    BEGIN;
    double c = ceil(10 * py_float(x) - 1);
    S(T[0], "0.5");
    mpfr_add_d(y, T[0], c, R);
}

/* x + sin(x * 1e6) / 10 + mpf('1e-3') */
FN(f80) {
    BEGIN;
    mpfr_mul_ui(T[0], x, 1000000, R);
    mpfr_sin(T[0], T[0], R);
    mpfr_div_ui(T[0], T[0], 10, R);
    mpfr_add(T[0], x, T[0], R);
    S(T[1], "1e-3");
    mpfr_add(y, T[0], T[1], R);
}

/* 1 + sin(1 / (x + 1)) if x > -1 else -1 */
FN(f81) {
    BEGIN;
    if (mpfr_cmp_si(x, -1) > 0) {
        mpfr_add_ui(T[0], x, 1, R);
        mpfr_ui_div(T[0], 1, T[0], R);
        mpfr_sin(T[0], T[0], R);
        mpfr_add_ui(y, T[0], 1, R);
    } else {
        mpfr_set_si(y, -1, R);
    }
}

/* 202 * x - 2 * floor((2 * float(x) + 1e-2) / 2e-2) - mpf('0.1') */
static void g82(mpfr_ptr y, mpfr_srcptr x) {
    double n = floor((2 * py_float(x) + 1e-2) / 2e-2);
    mpfr_mul_ui(T[0], x, 202, R);
    mpfr_sub_d(T[0], T[0], 2 * n, R);
    S(T[1], "0.1");
    mpfr_sub(y, T[0], T[1], R);
}
FN(f82) { BEGIN; g82(y, x); }
FN(f83) { BEGIN; g82(y, x); mpfr_pow_ui(y, y, 3, R); }

/* SciML project benchmarks suite */

/* (x - 1) * (x - 2) * (x - 3) * (x - 4) * (x - 5) - mpf('0.05') */
FN(f84) {
    BEGIN;
    mpfr_sub_ui(T[0], x, 1, R);
    for (unsigned long k = 2; k <= 5; ++k) {
        mpfr_sub_ui(T[1], x, k, R);
        mpfr_mul(T[0], T[0], T[1], R);
    }
    S(T[1], "0.05");
    mpfr_sub(y, T[0], T[1], R);
}

/* sin(x) - mpf('0.5') * x - mpf('0.3') */
FN(f85) {
    BEGIN;
    mpfr_sin(T[0], x, R);
    S(T[1], "0.5");
    mpfr_mul(T[1], T[1], x, R);
    mpfr_sub(T[0], T[0], T[1], R);
    S(T[1], "0.3");
    mpfr_sub(y, T[0], T[1], R);
}

/* exp(x) - 1 - x - x * x / 2 - mpf('0.005') */
FN(f86) {
    BEGIN;
    mpfr_exp(T[0], x, R);
    mpfr_sub_ui(T[0], T[0], 1, R);
    mpfr_sub(T[0], T[0], x, R);
    mpfr_mul(T[1], x, x, R);
    mpfr_div_ui(T[1], T[1], 2, R);
    mpfr_sub(T[0], T[0], T[1], R);
    S(T[1], "0.005");
    mpfr_sub(y, T[0], T[1], R);
}

/* 1 / (x - mpf('0.5')) - 2 - mpf('0.05') */
FN(f87) {
    BEGIN;
    S(T[0], "0.5");
    mpfr_sub(T[0], x, T[0], R);
    mpfr_ui_div(T[0], 1, T[0], R);
    mpfr_sub_ui(T[0], T[0], 2, R);
    S(T[1], "0.05");
    mpfr_sub(y, T[0], T[1], R);
}

/* log(x) - x + 2 - mpf('0.05') */
FN(f88) {
    BEGIN;
    mpfr_log(T[0], x, R);
    mpfr_sub(T[0], T[0], x, R);
    mpfr_add_ui(T[0], T[0], 2, R);
    S(T[1], "0.05");
    mpfr_sub(y, T[0], T[1], R);
}

/* sin(20 * x) + mpf('0.1') * x - mpf('0.1') */
FN(f89) {
    BEGIN;
    mpfr_mul_ui(T[0], x, 20, R);
    mpfr_sin(T[0], T[0], R);
    S(T[1], "0.1");
    mpfr_mul(T[2], T[1], x, R);
    mpfr_add(T[0], T[0], T[2], R);
    mpfr_sub(y, T[0], T[1], R);
}

/* x**3 - 2 * x**2 + x - mpf('0.025') */
FN(f90) {
    BEGIN;
    mpfr_pow_ui(T[0], x, 3, R);
    mpfr_sqr(T[1], x, R);
    mpfr_mul_ui(T[1], T[1], 2, R);
    mpfr_sub(T[0], T[0], T[1], R);
    mpfr_add(T[0], T[0], x, R);
    S(T[1], "0.025");
    mpfr_sub(y, T[0], T[1], R);
}

/* x * sin(1 / x) - mpf('0.1') - mpf('0.01') */
FN(f91) {
    BEGIN;
    mpfr_ui_div(T[0], 1, x, R);
    mpfr_sin(T[0], T[0], R);
    mpfr_mul(T[0], x, T[0], R);
    S(T[1], "0.1");
    mpfr_sub(T[0], T[0], T[1], R);
    S(T[1], "0.01");
    mpfr_sub(y, T[0], T[1], R);
}

/* x**n - mpf('0.001') */
static void g92(mpfr_ptr y, mpfr_srcptr x, unsigned long n) {
    mpfr_pow_ui(T[0], x, n, R);
    S(T[1], "0.001");
    mpfr_sub(y, T[0], T[1], R);
}
FN(f92) { BEGIN; g92(y, x, 3); }
FN(f93) { BEGIN; g92(y, x, 5); }
FN(f94) { BEGIN; g92(y, x, 7); }
FN(f95) { BEGIN; g92(y, x, 9); }
FN(f96) { BEGIN; g92(y, x, 11); }
FN(f97) { BEGIN; g92(y, x, 13); }
FN(f98) { BEGIN; g92(y, x, 15); }
FN(f99) { BEGIN; g92(y, x, 17); }

/* Vertical tangent at the root x = 0.75: cbrt((4x - 3)/x), -inf at x = 0 */
FN(f100) {
    BEGIN;
    if (mpfr_zero_p(x)) {
        mpfr_set_inf(y, -1);
        return;
    }
    mpfr_mul_ui(T[0], x, 4, R);
    mpfr_sub_ui(T[0], T[0], 3, R);
    mpfr_div(T[0], T[0], x, R);
    mpfr_cbrt(y, T[0], R);
}

/* L. Tomov counterexample: -x * x if x < 0 else 7 * x * x */
FN(f101) {
    BEGIN;
    if (mpfr_sgn(x) < 0) {
        mpfr_neg(T[0], x, R);
        mpfr_mul(y, T[0], x, R);
    } else {
        mpfr_mul_ui(T[0], x, 7, R);
        mpfr_mul(y, T[0], x, R);
    }
}

#define PI 3.141592653589793
#define E 2.718281828459045

const problem problems[] = {
    {"f01", f01, 0.5, 1.5}, {"f02", f02, 0.1, 1}, {"f03", f03, 0.1, 1},
    {"f04", f04, -1.8, 0}, {"f05", f05, 2, 3},
    {"f06", f06, 0, 1}, {"f07", f07, 0, 1}, {"f08", f08, 0, 1},
    {"f09", f09, 0, 1}, {"f10", f10, 0, 1}, {"f11", f11, 0, 1},
    {"f12", f12, 0, 1}, {"f13", f13, 0, 1}, {"f14", f14, 0, 1},
    {"f15", f15, 0, 1}, {"f16", f16, 0, 1}, {"f17", f17, 0, 1},
    {"f18", f18, 0, 1}, {"f19", f19, 0, 1}, {"f20", f20, 0, 1},
    {"f21", f21, 0, 1}, {"f22", f22, 0, 1}, {"f23", f23, 0, 1},
    {"f24", f24, 2.6, 4.6}, {"f25", f25, 3.6, 5.6}, {"f26", f26, 2, 4},
    {"f27", f27, 1, 3}, {"f28", f28, 7, 8}, {"f29", f29, 2.6, 4.6},
    {"f30", f30, 4, 5}, {"f31", f31, 0.05, 5}, {"f32", f32, 0, 1.5},
    {"f33", f33, 0, 4},
    {"f34", f34, -11, 9}, {"f35", f35, -11, 9}, {"f36", f36, -11, 9},
    {"f37", f37, -11, 9}, {"f38", f38, -11, 9}, {"f39", f39, -11, 9},
    {"f40", f40, -11, 9},
    {"f41", f41, 0, 10}, {"f42", f42, 0, PI}, {"f43", f43, -1, 1.5},
    {"f44", f44, -1, 1.5}, {"f45", f45, -1, 1.5}, {"f46", f46, 0.09, 0.7},
    {"f47", f47, 0.0005, 0.5}, {"f48", f48, 0.0005, 0.5}, {"f49", f49, -1, 1},
    {"f50", f50, -3, 2}, {"f51", f51, 0.5, 5}, {"f52", f52, 0.5, 8},
    {"f53", f53, 1, 4}, {"f54", f54, 0.1, PI / 3}, {"f55", f55, 0, 1.5},
    {"f56", f56, 1.5, 3}, {"f57", f57, 2.6, 3.5}, {"f58", f58, 1, 8},
    {"f59", f59, 0.2, 3}, {"f60", f60, 0, 2}, {"f61", f61, -1, 2},
    {"f62", f62, PI / 2, PI},
    {"f63", f63, -1, 1}, {"f64", f64, -1, 1}, {"f65", f65, -1, 1},
    {"f66", f66, -1, 1}, {"f67", f67, -1, 1}, {"f68", f68, -1, 1},
    {"f69", f69, -1, 1}, {"f70", f70, -1, 1}, {"f71", f71, -1, 1},
    {"f72", f72, -1, 1}, {"f73", f73, -1, 1}, {"f74", f74, -1, 1},
    {"f75", f75, -1, 1}, {"f76", f76, -1, 1}, {"f77", f77, -1, 1},
    {"f78", f78, -1, 1}, {"f79", f79, -1, 1}, {"f80", f80, -1, 0.9},
    {"f81", f81, -1, 1}, {"f82", f82, -1, 1}, {"f83", f83, -1, 1},
    {"f84", f84, 0.5, 5.5}, {"f85", f85, -10, 10}, {"f86", f86, -2, 2},
    {"f87", f87, 0.6, 2}, {"f88", f88, 0.1, 3}, {"f89", f89, -4, 5},
    {"f90", f90, -1, 2}, {"f91", f91, 0.01, 1},
    {"f92", f92, -10, 10}, {"f93", f93, -10, 10}, {"f94", f94, -10, 10},
    {"f95", f95, -10, 10}, {"f96", f96, -10, 10}, {"f97", f97, -10, 10},
    {"f98", f98, -10, 10}, {"f99", f99, -10, 10},
    {"f100", f100, 0, E}, {"f101", f101, -PI, 1},
};

const int nproblems = (int)(sizeof problems / sizeof problems[0]);
