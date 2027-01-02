/*
 * Edge-case tests for modAB_find_root (RModAB) and its helpers.
 *
 * The 101-problem benchmark suite hardly ever produces a non-finite or overflowing
 * residual, or a step that is lost to rounding, so these branches are covered here.
 * The reference is C#/Root/Solvers/RModAB.cs.
 *
 * Build (from the C directory):
 *     gcc -O2 -Iinclude -Isrc -o edge_test test/ModAB_edge_test.c -lm
 */
#include <stdio.h>
#include <math.h>
#include <float.h>
/* The helpers are static inline, so the solver is pulled in directly. */
#include "../src/ModAB.c"

static int passed = 0, total = 0;

static void ck(const char *n, int i, double got, double want) {
    ++total;
    if ((isnan(got) && isnan(want)) || got == want) { ++passed; return; }
    printf("FAIL %s[%d]: got %.17g want %.17g\n", n, i, got, want);
}

static void ckb(const char *n, int i, int got, int want) {
    ++total;
    if (!got == !want) { ++passed; return; }
    printf("FAIL %s[%d]: got %d want %d\n", n, i, !!got, !!want);
}

static void ck_near(const char *n, int i, double got, double want, double tol) {
    ++total;
    if (fabs(got - want) <= tol) { ++passed; return; }
    printf("FAIL %s[%d]: got %.17g want %.17g\n", n, i, got, want);
}

static Node node(double x, double y) {
    Node p = { x, y };
    return p;
}

/* f(x) = x*1e-308 - 1.2; the root is 1.2e308 and x1 + x2 overflows. */
static double f_overflow(double x) { return x * 1e-308 - 1.2; }
/* |ym| + |y3| overflows at the first midpoint while |ym - y3| is finite. */
static double f_hump(double x) {
    return x <= 0 ? DBL_MAX * (-0.2 + 1.2 * (x + 1)) : DBL_MAX * (1 - 0.2 * x);
}
/* y2 - y1 overflows: switching is disabled until the residuals shrink. */
static double f_diff_overflow(double x) { return 1.7e308 * tanh(10 * (x - 0.3)); }
/* Infinite residuals at one or both ends of the bracket. */
static double f_inf_left(double x) { return x < -0.5 ? -INFINITY : x - 0.1; }
static double f_inf_both(double x) {
    return x < -0.5 ? -INFINITY : (x > 0.9 ? INFINITY : x - 0.1);
}
/* Tiny residuals: products with the Anderson-Bjorck weight underflow towards zero. */
static double f_subnormal(double x) { return 1e-300 * (x * x * x - 0.2); }
/* f101, L. Tomov counterexample: A&B keeps halving the residual without shrinking
   the bracket; the residual test must not keep it on A&B, but fall back to bisection. */
static double f_tomov(double x) { return x < 0.0 ? -x * x : 7.0 * x * x; }
/* The skewed function of C#/Root.Tests/RModABTests.cs: A&B steps reduce the residual more
   than 4 but less than 42 times while the bracket lags. They must not fall back at once. */
static double f_skewed(double x) {
    double q = x - 0.3;
    return q < 0.0 ? 0.001 * q : q * (1.0 + 10000.0 * q * q * q * q);
}
static double f_line(double x) { return x - 0.1; }
static double f_square(double x) { return x * x - 2.0; } /* Never 0 in doubles */
static double f_nan_inside(double x) { return x > 0.4 && x < 0.6 ? NAN : x - 0.5; }
/* Flat roots: f(x) ~ c*(x - r)^m. Bisection alone takes about 50 evaluations for these. */
static double f_flat3(double x) { return pow(x - 0.3, 3.0) * exp(x); }
static double f_flat9(double x) { return -pow(x - 0.3, 9.0) * exp(x); }
/* The power is not an odd integer, but a multiple of 1/2 */
static double f_flat2(double x) { return (x - 0.3) * fabs(x - 0.3); }
static double f_flat_frac(double x) { return copysign(pow(fabs(x - 0.3), 2.5), x - 0.3) * exp(x); }
/* The fitted exponent is made more exact */
static double f_flat_real(double x) { return copysign(pow(fabs(x - 0.3), 2.7), x - 0.3); }
/* These look like a pure power from far away, but the root is simple (f92 and f37) */
static double f_far(double x) { return x * x * x - 0.001; }
static double f_nearly_flat(double x) { return pow(x - 0.3, 3.0) + 1e-3 * (x - 0.3); }
/* A flat root with subnormal residuals, and one with infinite residuals far from it */
static double f_flat_tiny(double x) { return 1e-318 * pow(x - 0.3, 3.0); }
static double f_flat_huge(double x) { return pow(1e110 * (x - 0.3), 3.0); }
/* Steep roots: f(x) ~ c*(x - r)^m with m < 1. Without the step for them, these take 26 to 52 evaluations. */
static double steep_m, steep_sign;
static double f_steep(double x) { return steep_sign * copysign(pow(fabs(x - 0.3), steep_m), x - 0.3) * exp(x); }
/* The ordinates are scaled, so their powers do not overflow or underflow */
static double f_steep_tiny(double x) { return 1e-300 * cbrt(x - 0.3); }
static double f_steep_huge(double x) { return 1e300 * cbrt(x - 0.3); }
/* A power that is close to an odd number or to its inverse, but is not one */
static double f_signed_power(double x) { return copysign(pow(fabs(x - 0.3), steep_m), x - 0.3); }
/* These look steep from far away, but the root is simple */
static double f_far_steep(double x) { return asinh(1e4 * (x - 0.3)); }
static double f_nearly_steep(double x) { return (x - 0.3) / sqrt(fabs(x - 0.3) + 1e-3); }

static void ck_evals(const char *n, double (*f)(double), double a, double b, double want, int budget) {
    ck_near(n, 0, modAB_find_root(f, a, b, 1e-14, 1e-14, 200), want, 2e-14);
    ckb(n, 1, get_evaluation_count() <= budget, 1);
    ck_near(n, 2, modAB_find_root(f, b, a, 1e-14, 1e-14, 200), want, 2e-14);
    ckb(n, 3, get_evaluation_count() <= budget, 1);
}

static void ck_root(const char *n, double (*f)(double), double a, double b, double want) {
    double got = modAB_find_root(f, a, b, 1e-14, 1e-14, 200);
    ck_near(n, 0, got, want, 1e-13 * fmax(fabs(want), 1.0));
    got = modAB_find_root(f, b, a, 1e-14, 1e-14, 200); /* The order of the ends does not matter */
    ck_near(n, 1, got, want, 1e-13 * fmax(fabs(want), 1.0));
}

static void test_helpers(void) {
    const double next = 1.0 + DBL_EPSILON; /* The number after 1 */
    double t;

    ckb("same_sign", 0, same_sign(1.0, 2.0), 1);
    ckb("same_sign", 1, same_sign(-1.0, -2.0), 1);
    ckb("same_sign", 2, same_sign(1.0, -2.0), 0);
    ckb("same_sign", 3, same_sign(-1.0, 2.0), 0);
    ckb("same_sign", 4, same_sign(0.0, 1.0), 0);
    ckb("same_sign", 5, same_sign(1.0, 0.0), 0);
    ckb("same_sign", 6, same_sign(0.0, 0.0), 0);
    ckb("same_sign", 7, same_sign(-0.0, -1.0), 0);
    ckb("same_sign", 8, same_sign(NAN, 1.0), 0);
    ckb("same_sign", 9, same_sign(1.0, NAN), 0);
    ckb("same_sign", 10, same_sign(NAN, NAN), 0);
    ckb("same_sign", 11, same_sign(INFINITY, 1.0), 1);
    ckb("same_sign", 12, same_sign(-INFINITY, -1.0), 1);
    ckb("same_sign", 13, same_sign(INFINITY, -INFINITY), 0);

    ckb("is_inside", 0, is_inside(0.5, node(0, -1), node(1, 1)), 1);
    ckb("is_inside", 1, is_inside(0.5, node(1, 1), node(0, -1)), 1);
    ckb("is_inside", 2, is_inside(1.0, node(0, -1), node(1, 1)), 1);
    ckb("is_inside", 3, is_inside(1.5, node(0, -1), node(1, 1)), 0);
    ckb("is_inside", 4, is_inside(-0.5, node(1, 1), node(0, -1)), 0);
    ckb("is_inside", 5, is_inside(NAN, node(0, -1), node(1, 1)), 0);
    ckb("is_inside", 6, is_inside(INFINITY, node(0, -1), node(1, 1)), 0);

    /* At the latest end b: eps/2 inside, on either side of the root */
    t = 10.0;
    ck("closing_step", 0, closing_step(1.0, node(0, -1), node(1, 1), node(-INFINITY, -1), 0.5, &t), 0.75);
    ck("closing_step", 1, closing_step(0.0, node(1, 1), node(0, -1), node(INFINITY, 1), 0.5, &t), 0.25);
    /* Near the retained end a, but not on it, and no longer secant step: not moved */
    ck("closing_step", 2, closing_step(0.1, node(0, -1), node(1, 1), node(-INFINITY, -1), 0.5, &t), 0.1);
    ck("closing_step", 3, t, 10.0);
    /* On a: eps/2 inside, and bisect if that does not cross the root */
    ck("closing_step", 4, closing_step(0.0, node(0, -1), node(1, 1), node(-INFINITY, -1), 0.5, &t), 0.25);
    ck("closing_step", 5, t, 0.5);
    /* The secant through a and a0 = (-1, -3) steps 0.5 beyond a */
    ck("closing_step", 6, closing_step(0.1, node(0, -1), node(1, 1), node(-1, -3), 0.5, &t), 0.5);
    /* eps/2 is lost to rounding: the next number, or the other end if there are none between */
    ck("closing_step", 7, closing_step(1.0, node(1, -1), node(2, 1), node(-INFINITY, -1), 1e-20, &t), next);
    ck("closing_step", 8, closing_step(1.0, node(2, 1), node(1, -1), node(INFINITY, 1), 1e-20, &t), next);
    ck("closing_step", 9, closing_step(1.0, node(1, -1), node(next, 1), node(-INFINITY, -1), 1e-20, &t), next);

    ckb("is_near_linear", 0, is_near_linear(-1.0, 3.0, 1.0, 1.0), 1);
    ckb("is_near_linear", 1, is_near_linear(-1.0, 3.0, -1.0, 1.0), 0);
    ckb("is_near_linear", 2, is_near_linear(-1.0, 3.0, 1.5, 1.0), 1);
    ckb("is_near_linear", 3, is_near_linear(-1.0, 3.0, 1.5, 0.25), 0); /* Stricter margin */
    ckb("is_near_linear", 4, is_near_linear(-1.0, 3.0, INFINITY, 1.0), 0);
    ckb("is_near_linear", 5, is_near_linear(-INFINITY, 3.0, 1.0, 1.0), 0);
    ckb("is_near_linear", 6, is_near_linear(-INFINITY, INFINITY, 1.0, 1.0), 0);
    ckb("is_near_linear", 7, is_near_linear(-1.7e308, 1.7e308, 1.0, 1.0), 0);

    ckb("can_be_power", 0, can_be_power(-1.0, 27.0, 1.0), 1); /* Flat */
    ckb("can_be_power", 1, can_be_power(-27.0, 1.0, -1.0), 1);
    ckb("can_be_power", 2, can_be_power(-1.0, 3.0, 1.0), 1); /* Linear */
    ckb("can_be_power", 3, can_be_power(-1.0, 1.5, 1.0), 1); /* Steep */
    ckb("can_be_power", 4, can_be_power(-1.5, 1.0, -1.0), 1);
    ckb("can_be_power", 5, can_be_power(-1.0, 27.0, -1.0), 0); /* The root is not on the side of y3 */
    ckb("can_be_power", 6, can_be_power(-27.0, 1.0, 1.0), 0);
    ckb("can_be_power", 7, can_be_power(-1.0, 2.0, 3.0), 0); /* y3 exceeds the end on its side */
    ckb("can_be_power", 8, can_be_power(-2.0, 1.0, -3.0), 0);
    ckb("can_be_power", 9, can_be_power(-INFINITY, INFINITY, 1.0), 0);

    ck_near("signed_power", 0, signed_power(-8.0, 1.0 / 3.0, 0.0), -2.0, 1e-14);
    ck_near("signed_power", 1, signed_power(8.0, 3.0, log(4.0)), 8.0, 1e-13); /* (8/4)^3 */
    ck("signed_power", 2, signed_power(1e-300, 12.0, 0.0), DBL_TRUE_MIN); /* Not 0: the sign is kept */
    ck("signed_power", 3, signed_power(-1e-300, 12.0, 0.0), -DBL_TRUE_MIN);
    ck("signed_power", 4, signed_power(-INFINITY, 3.0, 0.0), -INFINITY);
    ck_near("inverse_power", 0, inverse_power(-8.0, 1.0 / 3.0, log(4.0)), -8.0, 1e-13); /* 8^(1/3)*4 */
    ck_near("inverse_power", 1, inverse_power(signed_power(1e300, 5.0, log(2e300)), 0.2, log(2e300)) / 1e300,
            1.0, 1e-13);
    ck("inverse_power", 2, inverse_power(-1e-300, 12.0, 0.0), -DBL_TRUE_MIN);

    ck("snap_exponent", 0, snap_exponent(3.2, 0.0, 1.0), 3.0); /* Within 10 % of an odd number */
    ck("snap_exponent", 1, snap_exponent(3.2, 0.0, 0.5), 0.0); /* Stricter margin */
    ck("snap_exponent", 2, snap_exponent(2.0, 0.0, 1.0), 2.0); /* Multiples of 1/2 */
    ck("snap_exponent", 3, snap_exponent(2.501, 0.0, 1.0), 2.5);
    ck("snap_exponent", 4, snap_exponent(2.3, 0.0, 1.0), 0.0);
    ck("snap_exponent", 5, snap_exponent(2.3, 0.1, 1.0), 2.5); /* A larger error of the fit allows more */

    /* f = sign(x)*|x|^(1/3) at a = -1, b = 0.5, b0 = 2, and at a = -2, b = 0.5, b0 = 1, where q > p */
    ck_near("fit_steep_exponent", 0, fit_steep_exponent(cbrt(4.0), cbrt(2.0), 2.0), 3.0, 6e-3);
    ck_near("fit_steep_exponent", 1, fit_steep_exponent(cbrt(2.0), cbrt(4.0), 1.2), 3.0, 6e-2);
    ck_near("fit_steep_exponent", 2, fit_steep_exponent(pow(4.0, 0.1), pow(2.0, 0.1), 2.0), 10.0, 2e-2);
    ck("fit_steep_exponent", 3, fit_steep_exponent(64.0, 8.0, 2.0), NAN); /* m = 3: a flat root */
    ck("fit_steep_exponent", 4, fit_steep_exponent(4.0, 2.0, 2.0), NAN); /* m = 1 */
    ck("fit_steep_exponent", 5, fit_steep_exponent(pow(4.0, 0.05), pow(2.0, 0.05), 2.0), NAN); /* 1/m = 20 */
    ck("fit_steep_exponent", 6, fit_steep_exponent(0.5, 2.0, 2.0), NAN); /* Out of range */
    ck("fit_steep_exponent", 7, fit_steep_exponent(2.0, -1.0, 2.0), NAN);
    ck("fit_steep_exponent", 8, fit_steep_exponent(2.0, 1.0, 1.0), NAN);
    ck("fit_steep_exponent", 9, fit_steep_exponent(INFINITY, 2.0, 2.0), NAN);
    ck("fit_steep_exponent", 10, fit_steep_exponent(2.0, INFINITY, 2.0), NAN);
    ck("fit_steep_exponent", 11, fit_steep_exponent(NAN, 2.0, 2.0), NAN);
    /* The error for m from 0.1 to 0.9, the root at 0, a = -1, and all b and b0 = 2*b, where p > q */
    double steep_err = 0.0;
    for (int j = 1; j <= 9; ++j)
        for (int i = 1; i < 100; ++i) {
            double m = 0.1 * j, xb = 1.01 + 0.1 * i;
            double hs = fit_steep_exponent(pow(2.0, m), pow(1.0 / xb, m), (2.0 * xb + 1.0) / (xb + 1.0));
            steep_err = fmax(steep_err, isnan(hs) ? 1.0 : fabs(m * hs - 1.0));
        }
    ck_near("fit_steep_exponent", 12, steep_err, 0.0, 2e-3);

    /* Steps without an exponent are found before any logarithm: those at a jump, with p > q or not */
    ck("fit_steep_exponent", 13, fit_steep_exponent(1.001, 1.0005, 1.9), NAN);
    ck("fit_steep_exponent", 14, fit_steep_exponent(1.001, 1.5, 2.5), NAN);
    /* A step of a power function with m >= 0.1 and p > q always has one, wherever a, b and b0 are */
    int rejected = 0;
    for (int j = 1; j <= 9; ++j)
        for (int i = 1; i < 100; ++i)
            for (int k = 1; k < 100; ++k) {
                double m = 0.1 * j, xb = 0.1 * i, xb0 = xb * (1.0 + 0.1 * k);
                double p = pow(xb0 / xb, m), q = pow(1.0 / xb, m);
                if (p > q && !(fabs(m * fit_steep_exponent(p, q, (xb0 + 1.0) / (xb + 1.0)) - 1.0) < 1e-3))
                    ++rejected;
            }
    ck("fit_steep_exponent", 15, rejected, 0);

    /* Two steps in a row that fit the cube root: the first one is only stored */
    SteepRootDetector steep = { 0 };
    ck("steep_root_power", 0, steep_root_power(&steep, node(-1, -1), node(0.5, cbrt(0.5)), node(2, cbrt(2.0)), 1.0), 1.0);
    ck("steep_root_power", 1, steep_root_power(&steep, node(-1, -1), node(0.25, cbrt(0.25)), node(0.5, cbrt(0.5)), 1.0), 3.0);
    /* A step that does not look steep starts over */
    ck("steep_root_power", 2, steep_root_power(&steep, node(-1, -1), node(0.25, 0.25), node(0.5, 0.5), 1.0), 1.0);
    ck("steep_root_power", 3, steep.c, 0.0);
    ck("steep_root_power", 4, steep_root_power(&steep, node(-1, -1), node(0.5, cbrt(0.5)), node(2, cbrt(2.0)), 1.0), 1.0);
    /* An exponent that is neither odd, nor a multiple of 1/2, is used as fitted: m = 0.44 */
    steep.c = steep.h = 0.0;
    steep_root_power(&steep, node(-1, -1), node(0.5, pow(0.5, 0.44)), node(2, pow(2.0, 0.44)), 1.0);
    ck_near("steep_root_power", 5, steep_root_power(&steep, node(-1, -1), node(0.25, pow(0.25, 0.44)),
                                                     node(0.5, pow(0.5, 0.44)), 1.0), 1.0 / 0.44, 2e-2);
    /* A fit that fails is not paired with the step before it, which is then not fitted at all */
    steep.c = steep.h = 0.0;
    steep_root_power(&steep, node(-1, -1), node(0.5, cbrt(0.5)), node(2, cbrt(2.0)), 1.0);
    ck("steep_root_power", 7, steep_root_power(&steep, node(0, -1.0005), node(1, 1), node(1.9, 1.001), 1.0), 1.0);
    ck("steep_root_power", 8, steep.h, -1.0);
    ck("steep_root_power", 9, steep_root_power(&steep, node(-1, -1), node(0.5, cbrt(0.5)), node(2, cbrt(2.0)), 1.0), 1.0);
    ck("steep_root_power", 10, steep_root_power(&steep, node(-1, -1), node(0.25, cbrt(0.25)), node(0.5, cbrt(0.5)), 1.0), 3.0);
    /* An exponent that repeats within 0.1 % is not rounded to an odd number more than 0.2 % away: m = 1/3.2 */
    steep.c = steep.h = 0.0;
    steep_root_power(&steep, node(-1, -1), node(0.5, pow(0.5, 0.3125)), node(2, pow(2.0, 0.3125)), 1.0);
    ck_near("steep_root_power", 11, steep_root_power(&steep, node(-1, -1), node(0.25, pow(0.25, 0.3125)),
                                                      node(0.5, pow(0.5, 0.3125)), 1.0), 3.2, 4e-3);
    /* The fits stop at the limit */
    steep.fits = MAX_FITS;
    ck("steep_root_power", 6, steep_root_power(&steep, node(-1, -1), node(0.25, cbrt(0.25)), node(0.5, cbrt(0.5)), 1.0), 1.0);

    /* f = (x - r)^m on [0, 1]: p = ((1 - r)/(1/2 - r))^m, q = (r/(1/2 - r))^m */
    ck_near("fit_exponent", 0, fit_exponent(log(64.0), log(8.0)), 1.0 / 3.0, 5e-4); /* r = 1/3, m = 3 */
    ck_near("fit_exponent", 1, fit_exponent(log(1048576.0), log(1024.0)), 0.1, 2e-4); /* m = 10 */
    ckb("fit_exponent", 2, fit_exponent(log(1e300), log(1e-300)) > 0.0, 1);
    /* The error for m = 3 and all r up to 3.5 % of the half width from the midpoint */
    double err = 0.0, h_min = 1.0, err2 = 0.0, h_min2 = 1.0;
    for (int i = 1; i < 1000; ++i) {
        double d = 0.001 * i;
        double lnp = 3.0 * log(1.0 / d + 1.0), lnq = 3.0 * log(1.0 / d - 1.0);
        double h = fit_exponent(lnp, lnq);
        double h2 = refine_exponent(lnp, lnq, h);
        if (d >= 0.035) {
            err = fmax(err, fabs(3.0 * h - 1.0));
            err2 = fmax(err2, fabs(3.0 * h2 - 1.0));
        }
        h_min = fmin(h_min, h);
        h_min2 = fmin(h_min2, h2);
    }
    ck_near("fit_exponent", 3, err, 0.0, 1.5e-3);
    ckb("fit_exponent", 4, h_min > 0.2, 1);
    ck_near("refine_exponent", 0, err2, 0.0, 1e-5);
    ckb("refine_exponent", 1, h_min2 > 0.2, 1);

    /* No dropped points: the secant */
    Node a0 = node(-INFINITY, -1), b0 = node(INFINITY, 1);
    ck("rational_step", 0, rational_step(node(0, -1), node(1, 1), a0, b0, 1.0), 0.5);
    ck_near("rational_step", 1, rational_step(node(0, -1), node(1, 1), a0, b0, 0.5), 1.0 / 3.0, 1e-15);
    /* fa - fb overflows, is subnormal, or has an infinite term */
    ck("rational_step", 2, rational_step(node(0, -1.7e308), node(1, 1.7e308), a0, b0, 1.0), 0.5);
    ck("rational_step", 3, rational_step(node(0, -5e-324), node(1, 5e-324), a0, b0, 1.0), 0.5);
    ck("rational_step", 4, rational_step(node(0, -INFINITY), node(1, 1), a0, b0, 1.0), NAN);
    ck("rational_step", 5, rational_step(node(0, -1), node(1, INFINITY), a0, b0, 1.0), NAN);
    /* fb * k underflows, but the step from b does not: 1e200 * 1e-320 */
    ck_near("rational_step", 6, rational_step(node(1e200, 1e160), node(0, -1e-160), node(INFINITY, 1e160),
                                              node(-INFINITY, -1e-160), 1.0) / 1e-120, 1.0, 1e-13);
    /* Both models are exact for f(x) = (x - 0.25)/(x + 1) */
    a0 = node(-0.5, -1.5); b0 = node(3.0, 0.6875);
    ck_near("rational_step", 7, rational_step(node(0, -0.25), node(1, 0.375),
                                              node(-INFINITY, -0.25), b0, 1.0), 0.25, 1e-15);
    ck_near("rational_step", 8, rational_step(node(0, -0.25), node(1, 0.375), a0, b0, 1.0), 0.25, 1e-15);
    ck_near("rational_step", 9, rational_step(node(1, 0.375), node(0, -0.25), b0, a0, 1.0), 0.25, 1e-15);
    /* The model has no root: its denominator is 0 and the ratio is infinite. The plain secant */
    ck("rational_step", 10, rational_step(node(0, -2), node(1, 2), node(-1, -0.25), node(1.5, 16), 1.0), 0.5);
    ck("rational_step", 11, rational_step(node(0, -2), node(1, 2), node(-0.5, -16), node(2, 0.25), 1.0), 0.5);
}

static void test_solver(void) {
    ck_near("overflowing bracket", 0, modAB_find_root(f_overflow, 1e308, 1.7e308, 1e-14, 1e-14, 200) / 1.2e308,
            1.0, 1e-13);
    ck_root("hump", f_hump, -1.0, 1.0, -5.0 / 6.0);
    ck_root("y2 - y1 overflow", f_diff_overflow, -1.0, 1.0, 0.3);
    ck_root("inf left", f_inf_left, -1.0, 1.0, 0.1);
    ck_root("inf both", f_inf_both, -1.0, 1.0, 0.1);
    ck_root("subnormal", f_subnormal, -1.0, 1.0, cbrt(0.2));
    ck_root("residual test", f_tomov, -acos(-1.0), 1.0, 0.0); /* [-pi, 1] */

    /* 2 evaluations at the ends and at most 19 steps */
    ck_near("skewed", 0, modAB_find_root(f_skewed, 0.0, 1.0, 1e-6, 0.0, 200), 0.3, 1e-6);
    ckb("skewed", 1, get_evaluation_count() <= 21, 1);
    ck_near("skewed", 2, modAB_find_root(f_skewed, 0.0, 1.0, 1e-12, 0.0, 200), 0.3, 1e-12);
    ckb("skewed", 3, get_evaluation_count() <= 21, 1);

    /* Root at an end */
    ck("root at end", 0, modAB_find_root(f_line, 0.1, 1.0, 1e-14, 1e-14, 200), 0.1);
    ck("root at end", 1, modAB_find_root(f_line, 0.0, 0.1, 1e-14, 1e-14, 200), 0.1);

    /* Invalid input is rejected without evaluating f */
    ck("invalid", 0, modAB_find_root(f_line, NAN, 1.0, 1e-14, 1e-14, 200), NAN);
    ck("invalid", 1, modAB_find_root(f_line, 0.0, NAN, 1e-14, 1e-14, 200), NAN);
    ck("invalid", 2, modAB_find_root(f_line, 0.0, INFINITY, 1e-14, 1e-14, 200), NAN);
    ck("invalid", 3, modAB_find_root(f_line, 0.0, 1.0, -1e-14, 1e-14, 200), NAN);
    ck("invalid", 4, modAB_find_root(f_line, 0.0, 1.0, 1e-14, NAN, 200), NAN);
    ck("invalid", 5, modAB_find_root(f_line, 0.0, 1.0, INFINITY, 0.0, 200), NAN);
    ck("invalid", 6, get_evaluation_count(), 0);
    ck("no sign change", 0, modAB_find_root(f_line, 0.2, 1.0, 1e-14, 1e-14, 200), NAN);
    ck("NaN inside", 0, modAB_find_root(f_nan_inside, 0.0, 1.0, 1e-14, 1e-14, 200), NAN);

    /* A tolerance that cannot be met ends when there are no numbers left in the bracket */
    ck("zero tolerance", 0, modAB_find_root(f_square, 1.0, 2.0, 0.0, 0.0, 200), NAN);
    ckb("zero tolerance", 1, get_evaluation_count() < 100, 1);
    ck("out of iterations", 0, modAB_find_root(f_square, 1.0, 2.0, 1e-14, 1e-14, 3), NAN);
    ck("out of iterations", 1, get_evaluation_count(), 5);

    ck_evals("flat m=3", f_flat3, -1, 2, 0.3, 15);
    ck_evals("flat m=9", f_flat9, -1, 2, 0.3, 15);
    ck_evals("flat m=2", f_flat2, -1, 2, 0.3, 12);
    ck_evals("flat m=2.5", f_flat_frac, -1, 2, 0.3, 20);
    ck_evals("flat m=2.7", f_flat_real, -1, 2, 0.3, 25);
    /* Rounding these powers to 3 and 1/3 would leave a curved function */
    steep_m = 3.2;
    ck_evals("flat m=3.2", f_signed_power, -1, 2, 0.3, 10);
    steep_m = 1.0 / 3.2;
    ck_evals("steep m=1/3.2", f_signed_power, -1, 2, 0.3, 10);
    ck_evals("flat from far", f_far, -10, 10, 0.1, 20);
    ck_evals("nearly flat", f_nearly_flat, -11, 9, 0.3, 20);
    ck_evals("flat huge", f_flat_huge, -1, 2, 0.3, 35);
    ckb("flat tiny", 0, !isnan(modAB_find_root(f_flat_tiny, -1, 2, 1e-14, 1e-14, 200)), 1);

    const double steep_powers[] = { 0.2, 1.0 / 3.0, 0.5, 0.7 };
    for (int i = 0; i < 4; ++i) {
        steep_m = steep_powers[i];
        steep_sign = 1.0;
        ck_evals("steep", f_steep, -1, 2, 0.3, 20);
        steep_sign = -1.0;
        ck_evals("steep, negative", f_steep, -1, 2, 0.3, 20);
    }
    ck_evals("steep tiny", f_steep_tiny, -1, 2, 0.3, 20);
    ck_evals("steep huge", f_steep_huge, -1, 2, 0.3, 20);
    ck_evals("steep from far", f_far_steep, -1, 2, 0.3, 25);
    ck_evals("nearly steep", f_nearly_steep, -1, 2, 0.3, 25);

    // The wrapper with the default tolerances
    double x = modAB_find_root(f_steep_tiny, -1, 2, 1e-14, 1e-14, 200);
    int n = get_evaluation_count();
    ck("default", 0, modAB_default(f_steep_tiny, -1, 2), x);
    ckb("default", 1, get_evaluation_count() == n, 1);
    ck("default", 2, modAB_default(f_steep_tiny, 1, 2), NAN);
}

int main(void) {
    test_helpers();
    test_solver();
    printf("C edge-cases: %d/%d %s\n", passed, total, passed == total ? "PASS" : "FAIL");
    return passed == total ? 0 : 1;
}
