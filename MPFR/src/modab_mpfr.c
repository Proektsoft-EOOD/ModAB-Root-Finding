/*
 * Rational Modified Anderson-Bjorck (RModAB) root finder with MPFR.
 *
 * Port of C#/Root/Solvers/RModAB.cs and C/src/ModAB.c: the helpers have the
 * same names and do the same operations in the same order, rounded to nearest
 * at the working precision. The code that exists there only because of the
 * range of doubles (the scaled secant for subnormal or infinite fa - fb, the
 * finite test of dy, the cap of the threshold) is left out, since MPFR's
 * exponent range is practically unbounded (2^(+-(2^30 - 1)) by default).
 *
 * Flat and steep roots. At a root where f(x) ~ c*(x - r)^m with m > 1 (flat, a multiple
 * root) or m < 1 (steep), the solver finds m and solves for sign(f)*|f|^(1/m), which has a
 * simple root there, as in C. It finds m from the bisection steps, and at a steep root also
 * from the slow interpolation steps. A higher precision takes many more steps, and an error
 * in m limits the digits won per step, so some things are different here:
 *  - the exponents are fitted as exactly as doubles allow, from logarithms, and there is
 *    no limit for the number of fits;
 *  - a multiple of 1/2 or 1/3 near m, or near 1/m at a steep root, is also taken as exact;
 *  - a power is used only for a limited number of steps, since it may not be exact;
 *  - after a wrong or inexact power, one step past the root narrows the bracket, so the next
 *    fit is much more exact (see overshoot);
 *  - while solving for a steep root, the precision of f follows the power of f, which is
 *    the one that is linear in x (see lost_bits).
 *
 * The step cannot leave the bracket, so it needs no separate bound at the
 * left end. It is measured from b, the end with the smaller scaled ordinate,
 * towards a, and it is at most 1.7 secant steps, or 0.85 of the width. So the
 * exact b.x - step is within the bracket, and rounding to nearest cannot take
 * it past b.x, which is itself a number of the working precision. This holds
 * also when b.x is a power of 2, with numbers twice as dense below it than
 * above. (The previous version computed a limit xs - d with two roundings,
 * and that one could fall below the left end.) The main loop still checks
 * the step with is_inside, which also turns a NaN into bisection.
 *
 * The precision of f. While the bracket is wide, x and f(x) need only a part of
 * the bits, so f is evaluated at a lower precision, which is raised as the
 * residuals become smaller (see eval_new). The arithmetic of the solver itself
 * stays at the working precision. The estimate of the bits needed can be wrong,
 * for example if f hides a cancellation, so:
 *  - a residual that is too small for its precision is evaluated again;
 *  - at the end, the signs of f at both ends of the bracket are confirmed at the
 *    working precision. If one was wrong, the search is repeated with all
 *    evaluations at the working precision.
 * Below VARY_FROM bits, f always has the working precision, and is evaluated at
 * the same points as in C, until a flat or a steep root is found.
 *
 * Performance. The following do not change any rounded result:
 *  - a comparison of |x| with |y| is mpfr_cmpabs, with no copies;
 *  - |ym| + |y3| is |ym + y3| or |ym - y3|, depending on the signs;
 *  - products with powers of 2 (margin, eps/2 and the default tol) are exact,
 *    so they are exponent shifts;
 *  - the switching test, which follows every bisection, is done in doubles,
 *    and in full precision only when that is too close to call;
 *  - when the bracket shrinks, no number is copied: the points stay where
 *    they are and only the pointers to them move;
 *  - the solver's own numbers are allocated in one block, with MPFR's custom
 *    interface.
 */
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include "modab_mpfr.h"

#define RND MPFR_RNDN

/* The solver's own numbers, in one block of memory: the abscissas, the
 * tolerance and scratch numbers. The ordinates are allocated by MPFR as
 * usual, so that f may treat its argument y as any other mpfr_t (swap it, for
 * example). */
enum { NPOINTS = 5, NSCRATCH = 12 };
enum { TOL = NPOINTS, HTOL, ONE, SMIN, SMAX, WEIGHT, THRESHOLD, WIDTH, EPS, H, SHOT, SCRATCH,
       NBLOCK = SCRATCH + NSCRATCH };

/* The precision of f, in bits */
enum {
    VARY_FROM = 192, /* the least working precision for incremental precision */
    MIN_PREC = 128,
    AB_FACTOR = 6,   /* bits of f for each lost bit in the Anderson-Bjorck phase */
    MARGIN = 96,     /* bits added to the estimate */
    SURE_BITS = 32   /* the least number of bits of a residual that can be trusted */
};

typedef struct {
    mpfr_ptr x, y;
    mpfr_prec_t prec; /* the precision at which y was evaluated */
    mpfr_exp_t exp;   /* the exponent of f(x), also when y is a power of it */
} node;

/* s = |s| with the sign of t */
static void copy_sign(mpfr_ptr s, mpfr_srcptr t) {
    mpfr_copysign(s, s, t, RND);
}

/* Checks if x is within the bracket, ends included. The order of a and b does
 * not matter. False for NaN. */
static bool is_inside(mpfr_srcptr x, node a, node b) {
    if (mpfr_nan_p(x))
        return false;
    return mpfr_less_p(a.x, b.x) ? mpfr_lessequal_p(a.x, x) && mpfr_lessequal_p(x, b.x)
                                 : mpfr_lessequal_p(b.x, x) && mpfr_lessequal_p(x, a.x);
}

/* Closing step: x falls within h = eps/2 of an end of the bracket. Step inside
 * from that end, to get to the other side of the root. At b, the step is eps/2.
 * x is an end of the bracket if there are no numbers inside. */
static void closing_step(mpfr_t *t, mpfr_ptr x, bool at_a, node a, node b, node a0,
                         mpfr_srcptr eps, mpfr_srcptr h, mpfr_ptr threshold) {
    mpfr_ptr dx = t[0], u = t[1], d = t[2];
    mpfr_sub(dx, a.x, b.x, RND);
    if (at_a) {
        /* At the retained end a, it is the step of the secant through a and the
         * point dropped beyond it, if that is longer and ends at least eps/2
         * before b. Otherwise only a step that falls on a itself is moved.
         * u = |a.x - a0.x|*(|a.y|/(|a0.y| - |a.y|)); a.y, a0.y have one sign */
        mpfr_sub(u, a0.y, a.y, RND);
        mpfr_div(u, a.y, u, RND);
        mpfr_sub(d, a.x, a0.x, RND);
        mpfr_abs(d, d, RND);
        mpfr_mul(u, d, u, RND);
        mpfr_abs(d, dx, RND);
        mpfr_sub(d, d, h, RND);
        bool is_longer = !mpfr_nan_p(u) && mpfr_greater_p(u, h) && mpfr_less_p(u, d);
        if (!is_longer && !mpfr_equal_p(x, a.x))
            return;

        if (!is_longer)
            mpfr_set(u, h, RND);
        copy_sign(u, dx);
        mpfr_sub(x, a.x, u, RND);
        if (mpfr_less_p(eps, threshold)) /* If a is just flat: bisect */
            mpfr_set(threshold, eps, RND);
    } else {
        mpfr_set(u, h, RND);
        copy_sign(u, dx);
        mpfr_add(x, b.x, u, RND);
    }
    /* eps/2 is lost to rounding: take the next number inside */
    if (mpfr_equal_p(x, a.x))
        mpfr_nexttoward(x, b.x);
    else if (mpfr_equal_p(x, b.x))
        mpfr_nexttoward(x, a.x);
}

/* d*2^e for e <= 0, or 0 if e < -1000. The power of 2 is built from its bits,
 * since ldexp is slow in some C libraries. */
static double scaled(double d, long e) {
    if (e < -1000)
        return 0.0;
    union { uint64_t bits; double value; } p = {(uint64_t)(e + 1023) << 52};
    return d * p.value;
}

/* is_near_linear in doubles, for finite values: 1 or 0 if the answer is certain,
 * or -1 if it is too close to call. */
static int is_near_linear_fast(mpfr_srcptr y1, mpfr_srcptr y2, mpfr_srcptr y3, long halvings) {
    long e1, e2, e3;
    double d1 = mpfr_get_d_2exp(&e1, y1, RND);
    double d2 = mpfr_get_d_2exp(&e2, y2, RND);
    double d3 = mpfr_get_d_2exp(&e3, y3, RND);
    long e = e1 > e2 ? e1 : e2;
    d1 = scaled(d1, e1 - e);
    d2 = scaled(d2, e2 - e);
    double ym = 0.5 * (d1 + d2);
    double r = 1.0 - fabs(ym / (d2 - d1));
    long em = e > e3 ? e : e3;
    ym = scaled(ym, e - em);
    d3 = scaled(d3, e3 - em);
    double lhs = fabs(ym - d3);
    double rhs = scaled(r * r, -halvings) * (fabs(ym) + fabs(d3));
    /* ym and d3 are at most 1 in size, so the rounding errors are below 2^-48,
     * and those of the full precision are smaller */
    return fabs(lhs - rhs) > 0x1p-45 ? lhs < rhs : -1;
}

/* Compares the midpoint value y3 with that of the chord. The more symmetric
 * the bracket, the larger the allowed deviation: |ym - y3| < k*(|ym| + |y3|),
 * k = r^2*2^-halvings, r = 1 - |ym/(y2 - y1)|, ym = (y1 + y2)/2.
 * Infinite values fail the test. The answer is only a yes or no, so doubles are
 * nearly always enough. The full precision decides the rest, so the answer is
 * the same as without the shortcut. */
static bool is_near_linear(mpfr_t *t, mpfr_srcptr y1, mpfr_srcptr y2, mpfr_srcptr y3,
                           long halvings) {
    if (!mpfr_number_p(y1) || !mpfr_number_p(y2) || !mpfr_number_p(y3))
        return false;
    if (mpfr_get_prec(y3) >= 64) {
        int res = is_near_linear_fast(y1, y2, y3, halvings);
        if (res >= 0)
            return res;
    }
    mpfr_ptr ym = t[0], k = t[1], s = t[2];
    mpfr_sub(k, y2, y1, RND);
    mpfr_add(ym, y1, y2, RND);
    mpfr_div_2ui(ym, ym, 1, RND);
    mpfr_div(k, ym, k, RND);
    mpfr_abs(k, k, RND);
    mpfr_ui_sub(k, 1, k, RND);
    mpfr_sqr(k, k, RND);
    if ((mpfr_sgn(ym) > 0) == (mpfr_sgn(y3) > 0))
        mpfr_add(s, ym, y3, RND);
    else
        mpfr_sub(s, ym, y3, RND);
    mpfr_mul(s, k, s, RND);
    mpfr_mul_2si(s, s, -halvings, RND);
    mpfr_sub(ym, ym, y3, RND);
    return mpfr_cmpabs(ym, s) < 0;
}

/* Checks if c*(x - r)^m, with any m > 0, can pass through the ends of the bracket and its
 * midpoint y3. Then, the end on the side of y3 exceeds both y3 and the opposite end. */
static bool can_be_power(mpfr_t *t, mpfr_srcptr y1, mpfr_srcptr y2, mpfr_srcptr y3) {
    if (!mpfr_number_p(y1) || !mpfr_number_p(y2) || !mpfr_number_p(y3))
        return false;
    mpfr_add(t[0], y1, y2, RND);
    const int sign = mpfr_sgn(y3);
    if (mpfr_sgn(t[0]) * sign <= 0)
        return false;
    return mpfr_cmpabs(mpfr_sgn(y1) == sign ? y1 : y2, y3) > 0;
}

/* The exponent 1/m of the ordinates that makes them linear at a flat or a steep root. */
typedef struct {
    unsigned long num, den; /* m = num/den, if den > 0. 1/1 for a simple root. */
    double h;               /* 1/m: below 1 at a flat root and above 1 at a steep one */
} exponent;

static const exponent NO_POWER = {1, 1, 1.0};

/* Exponents above this belong to jumps, or to functions like a logarithm */
#define MAX_EXPONENT 12.0

/* y = sign(y)*|y|^(1/m), or sign(y)*|y|^m if inverse. For a rational m, integer powers and
 * roots are faster than a general power and use the exact m. The result is never 0, so it
 * keeps its sign. */
static void signed_power(mpfr_t *t, mpfr_ptr y, const exponent *p, bool inverse) {
    if (p->h == 1.0 || !mpfr_regular_p(y))
        return;
    const bool is_negative = mpfr_signbit(y);
    mpfr_setsign(y, y, 0, RND);
    if (p->den > 0) {
        unsigned long root = inverse ? p->den : p->num, power = inverse ? p->num : p->den;
        if (power > 1)
            mpfr_pow_ui(y, y, power, RND);
        if (root > 1)
            mpfr_rootn_ui(y, y, root, RND);
    } else {
        mpfr_set_d(t[0], p->h, RND);
        if (inverse)
            mpfr_ui_div(t[0], 1, t[0], RND);
        mpfr_pow(y, y, t[0], RND);
    }
    if (mpfr_zero_p(y)) /* Underflow, far below any residual of a root finder */
        mpfr_nextabove(y);
    mpfr_setsign(y, y, is_negative, RND);
}

/* The next three take p and q as logarithms, lnp = ln(p) and lnq = ln(q).
 * Solves p^h - q^h = 2 for h = 1/m, which places the root of the power function in the
 * bracket. The product h*ln(p) depends only on r = ln(q)/ln(p), so a rational function of r
 * replaces the iterations. Its error is below 0.12 % for r <= 0.98. For larger r, the root is
 * within 3.5 % of the half width from the midpoint. The error grows there, but the result
 * remains positive and finite. */
static double fit_exponent(double lnp, double lnq) {
    double r = lnq / lnp;
    return (1.09811 + r * (-1.562382 + r * (0.553924 + r * (-0.09719 + r * 0.03509)))) /
        (lnp * (1.0 + r * (-1.752531 + r * (0.849116 + r * (-0.141262 + r * 0.050565)))));
}

/* Makes the exponent from fit_exponent more exact, with one step of Halley's method for
 * ln(2 + q^h) - h*ln(p) = 0. The step is limited to 10 times that of Newton's method. */
static double refine_exponent(double lnp, double lnq, double h) {
    double qh = exp(lnq * h);
    double t = 2.0 + qh;
    double g = log(t) - lnp * h;
    double d = lnp * t - lnq * qh; /* The first derivative times -t */
    double d2 = d * d;
    double k = g * lnq * lnq * qh; /* From the second derivative */
    return h + g * t * d / (d2 - (k < 0.9 * d2 ? k : 0.9 * d2));
}

/* The exponent to nearly all digits of a double: each step above triples the right ones */
static double exact_exponent(double lnp, double lnq) {
    double h = fit_exponent(lnp, lnq);
    for (int i = 0; i < 2; ++i)
        h = refine_exponent(lnp, lnq, h);
    return h;
}

/* A number as d*2^e: the fit needs only ratios of ordinates, in doubles */
typedef struct {
    double d;
    long e;
} ordinate;

static ordinate get_ordinate(mpfr_srcptr y) {
    ordinate o;
    o.d = mpfr_get_d_2exp(&o.e, y, RND);
    return o;
}

/* ln|a/b| */
static double log_ratio(ordinate a, ordinate b) {
    return log(fabs(a.d / b.d)) + 0.6931471805599453 * (double)(a.e - b.e);
}

/* Makes the exponent h = 1/m exact, if m (at a flat root) or 1/m (at a steep one) is close to a
 * simple fraction. A smooth function that changes its sign has an odd m, and its inverse an odd
 * 1/m. After each wrong exponent, it must be closer to an odd number. For any other, also try
 * the multiples of 1, 1/2 and 1/3 that are within the error of the fit, since an error in m
 * limits the digits won per step. False if the root is simple. */
static bool snap_exponent(double h, double error, int failures, exponent *power) {
    const bool is_steep = h > 1.0;
    const double k = is_steep ? h : 1.0 / h; /* m or 1/m, the one above 1 */
    const double odd = 2.0 * nearbyint(0.5 * (k - 1.0)) + 1.0;
    double num = 0.0, den = 0.0;
    if (fabs(k - odd) <= scaled(0.1, -failures) * odd + 1e-9) {
        num = odd;
        den = 1.0;
    } else {
        for (int d = 3; d >= 1; --d) {
            double n = nearbyint(k * d);
            if (fabs(k * d - n) <= (error + 1e-3) * n) {
                num = n;
                den = d;
            }
        }
    }
    if (den == 0.0)
        *power = (exponent){0, 0, h};
    else if (is_steep)
        *power = (exponent){(unsigned long)den, (unsigned long)num, num / den};
    else
        *power = (exponent){(unsigned long)num, (unsigned long)den, den / num};
    return power->h != 1.0;
}

/* Checks if the root is flat, f(x) ~ c*(x - r)^m, by fitting this model to the bisection
 * steps: to both ends of the bracket and its midpoint. This needs no other evaluations of f.
 * It finds a steep root too, if the bisection steps get to it first. */
typedef struct {
    int steps;           /* steps in a row that look flat or steep */
    ordinate y1, y2, y3; /* the first step in the row: both ends and the midpoint */
    double h1, h2;       /* exponents fitted to the last two steps */
} flat_root_detector;

/* Called for the third step in a row that looks flat or steep and the next ones, from a and b
 * to y. The end dropped by the previous step is b0. Finds the exponent 1/m that makes the
 * function linear at the root. False if it is not certain: the last three exponents must settle
 * within 5 % (less after each return to bisection). Those of a function like x^3 - c, which
 * looks flat only from far away, drift. failures is the number of exponents that turned out to
 * be wrong. */
static bool flat_root_power(flat_root_detector *s, mpfr_srcptr a, mpfr_srcptr b,
                            mpfr_srcptr b0, mpfr_srcptr c, long halvings, int failures,
                            exponent *power) {
    const ordinate ya = get_ordinate(a), yb = get_ordinate(b), y = get_ordinate(c);
    bool is_a = (ya.d < 0.0) == (y.d < 0.0);
    double lnp = log_ratio(is_a ? ya : yb, y); /* The end on the same side as the midpoint */
    double lnq = log_ratio(is_a ? yb : ya, y); /* The opposite end */
    if (s->steps == 3) {
        s->h1 = 0.0; /* Fitted only if the next two agree */
        s->h2 = exact_exponent(log_ratio(get_ordinate(b0), yb), log_ratio(ya, yb));
    }
    double h = exact_exponent(lnp, lnq);
    double limit = scaled(0.05, -halvings) * h;
    double d2 = fabs(h - s->h2);
    if (s->h1 == 0.0 && d2 <= limit) {
        bool is_1 = (s->y1.d < 0.0) == (s->y3.d < 0.0);
        s->h1 = exact_exponent(log_ratio(is_1 ? s->y1 : s->y2, s->y3),
                               log_ratio(is_1 ? s->y2 : s->y1, s->y3));
    }
    double d1 = fabs(s->h2 - s->h1);
    s->h1 = s->h2;
    s->h2 = h;
    /* Not settled, also for NaN, or flatter or steeper than any power */
    if (!(d2 <= limit && d2 <= d1 + 3e-3 * h) || h < 1e-6 || h > MAX_EXPONENT)
        return false;

    return snap_exponent(h, d2 / h, failures, power);
}

/* The same for a steep root, from logarithms too: lnc = ln(c).
 * Fits h = 1/m > 1 to (p^h + q^h)/(1 + q^h) = c: the power function then passes through both
 * ends of the bracket and the point b between them. p and q are the ordinates at the ends on
 * the side of b and on the opposite one, relative to that of b, and c is the width of the
 * bracket relative to the distance from b to the opposite end. NaN if no such h up to
 * MAX_EXPONENT is found. If q > p, the left side has a maximum, so there are two such h or
 * none. The lower one is found. */
static double fit_steep_exponent(double lnp, double lnq, double lnc) {
    if (!(lnp > 0.0 && lnc > 0.0 && isfinite(lnp) && isfinite(lnq) && isfinite(lnc)))
        return NAN;

    /* Both powers are divided by the larger one, against overflow. It becomes 1, as p > 1. */
    const bool is_larger = lnp > lnq;
    const double larger = is_larger ? lnp : lnq, smaller = is_larger ? lnq : lnp;
    double h = 1.0;
    for (int i = 0; i < 12; ++i) { /* Newton's method */
        double u = larger * h;
        double r = exp(smaller * h - u), e = exp(-u);
        double ph = is_larger ? 1.0 : r, qh = is_larger ? r : 1.0;
        double s1 = ph + qh, s2 = e + qh;
        double d = (ph * lnp + qh * lnq) / s1 - qh * lnq / s2;
        double g = log(s1 / s2) - lnc;
        if (d <= 0.0 || (h == 1.0 && g >= 0.0)) /* m > 1 */
            return NAN;

        double dh = g / d;
        double h4 = 4.0 * h;
        h -= dh;
        if (h4 < h)
            h = h4;

        if (!(h >= 1.0 && h <= MAX_EXPONENT)) /* Also for NaN */
            return NAN;

        if (fabs(dh) < 1e-12 * h)
            return h;
    }
    return NAN;
}

/* Checks if the root is steep, f(x) ~ c*(x - r)^m with m < 1, by fitting this model to the
 * interpolation steps: to both ends of the bracket before the step, a and b0, and the point b
 * inside. */
typedef struct {
    double lnp, lnq, lnc; /* the last step that looks steep, if lnc is not 0 */
    double h;             /* the last exponent fitted, or 0. It is of an earlier step, if the
                             last fit failed. */
} steep_root_detector;

/* Called after an interpolation step that is slow, although the bracket does not lag behind.
 * Finds the exponent 1/m > 1 that makes the function linear at the root. False if it is not
 * certain: the exponents of two such steps must agree within 5 % (less after each return to
 * bisection). */
static bool steep_root_power(steep_root_detector *s, mpfr_t *t, node a, node b, node b0,
                             long halvings, int failures, exponent *power) {
    mpfr_sub(t[0], b0.x, a.x, RND);
    mpfr_sub(t[1], b.x, a.x, RND);
    const double lnc = log_ratio(get_ordinate(t[0]), get_ordinate(t[1]));
    mpfr_sub(t[0], b0.y, a.y, RND);
    mpfr_sub(t[1], b.y, a.y, RND);
    /* f does not grow less than linearly from b to b0: the ratio is not below 0.97*c */
    if (!(log_ratio(get_ordinate(t[0]), get_ordinate(t[1])) < lnc - 0.030459207484708574)) {
        s->lnc = s->h = 0.0;
        return false;
    }
    const ordinate yb = get_ordinate(b.y);
    const double lnp = log_ratio(get_ordinate(b0.y), yb), lnq = log_ratio(get_ordinate(a.y), yb);
    bool is_found = false;
    /* Not the first such step. Fast and closing steps between them are skipped. */
    if (s->lnc != 0.0) {
        double h = fit_steep_exponent(lnp, lnq, lnc);
        if (!isnan(h)) {
            if (s->h == 0.0)
                s->h = fit_steep_exponent(s->lnp, s->lnq, s->lnc);

            double error = fabs(h - s->h);
            s->h = h;
            if (error <= scaled(0.05, -halvings) * h)
                is_found = snap_exponent(h, error / h, failures, power);
        }
    }
    s->lnp = lnp;
    s->lnq = lnq;
    s->lnc = lnc;
    return is_found;
}

/* Root of f(x) = (x - r)/(p*x^2 + q*x + s) through a, b (with the weight of a)
 * and the dropped points a0, b0. A point at infinity turns it into the 3-point
 * model with p = 0. Distances are relative to the bracket width and ordinates
 * to fa - fb. x is NaN if an ordinate of the bracket is infinite. */
static void rational_step(mpfr_t *t, mpfr_ptr x, node a, node b, node a0, node b0,
                          mpfr_srcptr weight, const mpfr_t *c) {
    mpfr_srcptr one = c[0], s_min = c[1], s_max = c[2]; /* 1, 0.3, 1.7 */
    mpfr_ptr w = t[0], k = t[1], yb = t[2], u = t[3], v = t[4], s = t[5],
             A = t[6], B = t[7], p = t[8], q = t[9], ya = t[10], fw = t[11];
    mpfr_srcptr fa = a.y, fb = b.y;
    if (weight) {
        mpfr_mul(fw, a.y, weight, RND);
        fa = fw;
    }
    if (mpfr_cmpabs(fa, fb) < 0) { /* Measure from the end with the smaller ordinate */
        node n = a, n0 = a0;
        mpfr_srcptr fn = fa;
        a = b; a0 = b0; fa = fb;
        b = n; b0 = n0; fb = fn;
    }
    mpfr_sub(k, fa, fb, RND);
    if (!mpfr_number_p(k)) {
        mpfr_set_nan(x);
        return;
    }
    mpfr_div(k, one, k, RND);
    mpfr_mul(yb, fb, k, RND); /* Within [-1/2, 0) */
    mpfr_sub(w, a.x, b.x, RND);
    mpfr_sub(u, b.x, b0.x, RND);
    mpfr_div(u, w, u, RND);
    mpfr_sub(v, a0.x, a.x, RND);
    mpfr_div(v, w, v, RND); /* 0 for a point at infinity */
    bool is_rational = mpfr_zero_p(u) || mpfr_zero_p(v);
    if (!is_rational) {
        /* The curvature does not change sign: da and db have the same sign */
        mpfr_ptr dy = p, da = A, db = B;
        mpfr_sub(dy, a.y, b.y, RND);
        mpfr_sub(db, b.y, b0.y, RND);
        mpfr_mul(db, db, u, RND);
        mpfr_sub(da, a0.y, a.y, RND);
        mpfr_mul(da, da, v, RND);
        /* db = dy - db, da = da - dy: only their signs are needed */
        if (!mpfr_nan_p(da) && !mpfr_nan_p(db)) {
            int sb = mpfr_cmp(dy, db), sa = mpfr_cmp(da, dy);
            is_rational = (sa < 0 && sb < 0) || (sa > 0 && sb > 0);
        }
    }
    mpfr_mul(w, w, yb, RND); /* The secant step */
    if (is_rational) {
        mpfr_ptr ya0 = t[1], yb0 = x, u1 = p, v1 = q, dya = s;
        mpfr_mul(ya, fa, k, RND);
        mpfr_mul(yb0, b0.y, k, RND);
        mpfr_mul(ya0, a0.y, k, RND); /* takes the place of k */
        mpfr_add(u1, u, one, RND);
        mpfr_add(v1, v, one, RND);
        mpfr_mul(A, ya0, u, RND);
        mpfr_mul(A, A, v1, RND);
        mpfr_mul(B, yb0, v, RND);
        mpfr_mul(B, B, u1, RND);
        mpfr_sub(dya, ya, ya0, RND);
        /* den = B*(yb*dya*v + ya0) + A*(ya*(yb0 - yb)*u + yb0) */
        mpfr_ptr den = p;
        mpfr_mul(den, yb, dya, RND);
        mpfr_mul(den, den, v, RND);
        mpfr_add(den, den, ya0, RND);
        mpfr_mul(den, B, den, RND);
        mpfr_sub(yb, yb0, yb, RND);
        mpfr_mul(yb, ya, yb, RND);
        mpfr_mul(yb, yb, u, RND);
        mpfr_add(yb, yb, yb0, RND);
        mpfr_mul(yb, A, yb, RND);
        mpfr_add(den, den, yb, RND);
        /* The step in units of the secant step:
         * s = -(B*dya*(1 + v) + A*(ya - yb0))/den */
        mpfr_mul(s, B, dya, RND);
        mpfr_mul(s, s, v1, RND);
        mpfr_sub(ya, ya, yb0, RND);
        mpfr_mul(ya, A, ya, RND);
        mpfr_add(s, s, ya, RND);
        mpfr_div(s, s, den, RND);
        mpfr_neg(s, s, RND);
        if (mpfr_number_p(s)) {
            if (mpfr_cmp(s, s_min) < 0)
                mpfr_mul(w, w, s_min, RND);
            else if (mpfr_cmp(s, s_max) > 0)
                mpfr_mul(w, w, s_max, RND);
            else
                mpfr_mul(w, w, s, RND);
        }
    }
    mpfr_sub(x, b.x, w, RND);
}

/* m = tol*max(1, |x|)*2^shift. When tol is a power of 2, 2^tk (the default),
 * the product is an exponent shift. */
typedef struct {
    mpfr_srcptr tol, half, one;
    bool pow2;
    long tk;
} tolerance;

/* eps = tol*max(1, |x|) and h = eps/2, with m0, m1 as storage */
static void get_eps(const tolerance *t, mpfr_srcptr x, mpfr_ptr m0, mpfr_ptr m1,
                    mpfr_srcptr *eps, mpfr_srcptr *h) {
    if (mpfr_cmpabs(x, t->one) <= 0) {
        *eps = t->tol;
        *h = t->half;
        return;
    }
    if (t->pow2) {
        mpfr_mul_2si(m0, x, t->tk, RND);
    } else {
        mpfr_mul(m0, t->tol, x, RND);
    }
    mpfr_abs(m0, m0, RND);
    mpfr_div_2ui(m1, m0, 1, RND);
    *eps = m0;
    *h = m1;
}

/* |d| <= h, where d = x - y is computed in m */
static bool is_within(mpfr_ptr m, mpfr_srcptr x, mpfr_srcptr y, mpfr_srcptr h) {
    mpfr_sub(m, x, y, RND);
    return mpfr_cmpabs(m, h) <= 0;
}

typedef struct {
    modab_mpfr_func f;
    void *data;
    mpfr_ptr x;        /* argument of f with a lower precision */
    mpfr_prec_t wprec;
    bool is_full;      /* evaluate at the working precision only */
    long scale;        /* exponent of the largest residual so far */
    long count;        /* number of evaluations */
    exponent power;    /* 1/m of the ordinates. It is not 1 only while solving for a flat or
                          a steep root. */
    mpfr_t *t;         /* scratch numbers for the power */
} evaluator;

/* n.y = f(n.x) at the precision prec, or its power 1/m at a flat root */
static void eval(evaluator *e, node *n, mpfr_prec_t prec) {
    mpfr_srcptr x = n->x;
    if (prec < e->wprec) {
        /* An end of the initial bracket can have more bits: x is always exact */
        mpfr_prec_t bits = mpfr_min_prec(n->x);
        mpfr_set_prec(e->x, bits > prec ? bits : prec);
        mpfr_set(e->x, n->x, RND);
        x = e->x;
    }
    mpfr_set_prec(n->y, prec);
    e->f(n->y, x, e->data);
    ++e->count;
    n->prec = prec;
    if (mpfr_regular_p(n->y)) {
        n->exp = mpfr_get_exp(n->y);
        if (n->exp > e->scale)
            e->scale = n->exp;
        signed_power(e->t, n->y, &e->power, false);
    }
}

/* Rounds a precision up to whole limbs, or to the working precision if it is close. The result
 * is never above the working precision. */
static mpfr_prec_t round_prec(double bits, mpfr_prec_t wprec) {
    if (bits <= MIN_PREC)
        return MIN_PREC;
    if (bits > 0.85 * wprec)
        return wprec;
    const mpfr_prec_t prec = ((mpfr_prec_t)bits + 63) / 64 * 64;
    return prec < wprec ? prec : wprec;
}

/* The number of bits by which f(x) at n is smaller than the largest residual. While solving
 * for a steep root, they are those of the power of f, which is the one that is linear in x. */
static double lost_bits(const evaluator *e, const node *n) {
    if (!mpfr_regular_p(n->y))
        return 0.0;
    const double lost = (double)e->scale - (double)n->exp;
    return e->power.h > 1.0 ? e->power.h * lost : lost;
}

/* Evaluates f at the new point c inside the bracket a, b, and rounds c.x to the
 * precision of f. A residual that is 2^-lost of the largest one has about prec - lost
 * right bits. Bisection needs only its sign. In the Anderson-Bjorck phase, the right
 * bits of the residual limit the next two steps. With factor*lost bits for f, the
 * lost bits L grow as L[n+1] = L[n] - L[n-1] + factor*L[n-2], which has the order q,
 * q^3 = q^2 - q + factor. That is 2 for the factor 6, above the order of the method,
 * 1.87. The factor 5 gives 1.87 here, but a little less in the tests, 1.81. From 3 to 8,
 * the time is about the same.
 * At a flat root, the lost bits are those of f, not of its power, so the bits are more than
 * enough. At a steep root, they would be too few, so they are those of the power. */
static void eval_new(evaluator *e, node *c, node a, node b, bool is_ab, mpfr_t *t) {
    mpfr_prec_t prec = e->wprec;
    if (!e->is_full) {
        double la = lost_bits(e, &a), lb = lost_bits(e, &b);
        double lost = la > lb ? la : lb;
        double bits = (is_ab ? AB_FACTOR * lost : lost) + MARGIN;
        prec = round_prec(bits, e->wprec);
        if (prec < e->wprec && mpfr_regular_p(c->x)) {
            /* The rounding must be small compared to the distance of x from the ends */
            mpfr_sub(t[0], c->x, a.x, RND);
            mpfr_sub(t[1], c->x, b.x, RND);
            mpfr_srcptr d = mpfr_cmpabs(t[0], t[1]) < 0 ? t[0] : t[1];
            double x_bits = (double)mpfr_get_exp(c->x) - (double)mpfr_get_exp(d) +
                            (is_ab ? MARGIN : SURE_BITS);
            if (x_bits > bits)
                prec = round_prec(x_bits, e->wprec);
            if (prec < e->wprec) {
                mpfr_set_prec(e->x, prec);
                mpfr_set(e->x, c->x, RND);
                mpfr_set(c->x, e->x, RND);
            }
        }
    }
    eval(e, c, prec);
    while (c->prec < e->wprec) {
        double lost = lost_bits(e, c);
        bool is_regular = mpfr_regular_p(c->y);
        if (is_regular && c->prec >= lost + SURE_BITS)
            return;
        /* Too few bits are right. Zero, infinity and NaN are also not to be trusted.
         * In the Anderson-Bjorck phase, the method converges faster than expected,
         * or the root moves with the precision: no incremental precision any more. */
        if (is_ab || !is_regular)
            e->is_full = true;
        eval(e, c, e->is_full ? e->wprec : round_prec(lost + MARGIN, e->wprec));
    }
}

enum { CONFIRMED, FOUND_ZERO, WRONG_SIGN };

/* Evaluates f at n again if it was not at the working precision */
static int confirm(evaluator *e, node *n, mpfr_srcptr *zero) {
    if (n->prec == e->wprec)
        return CONFIRMED;
    int sign = mpfr_sgn(n->y);
    eval(e, n, e->wprec);
    if (mpfr_nan_p(n->y))
        return WRONG_SIGN;
    if (mpfr_zero_p(n->y)) {
        *zero = n->x;
        return FOUND_ZERO;
    }
    return mpfr_sgn(n->y) == sign ? CONFIRMED : WRONG_SIGN;
}

/* Confirms the signs of f at both ends of the bracket. If f is 0 at one of them, zero = that end. */
static int confirm_bracket(evaluator *e, node *a, node *b, mpfr_srcptr *zero) {
    int res = confirm(e, b, zero);
    return res == CONFIRMED ? confirm(e, a, zero) : res;
}

mpfr_prec_t modab_mpfr_dps_to_prec(long n) {
    double p = (double)(n + 1) * 3.3219280948873626 + 0.5;
    return p < 1.0 ? 1 : (mpfr_prec_t)p;
}

/* x = the point past the root at twice the step of the secant through b0 and b, the last two
 * points on one side of it. With a power that is not exact, the points approach the root
 * from one side and the other end of the bracket stays far away. This point brings it close,
 * so the next exponent is fitted near the root and is much more exact. */
static void overshoot(mpfr_t *t, mpfr_ptr x, node b, node b0) {
    mpfr_sub(t[0], b0.y, b.y, RND);
    mpfr_div(t[0], b.y, t[0], RND);
    mpfr_sub(t[1], b.x, b0.x, RND);
    mpfr_mul(t[0], t[0], t[1], RND);
    mpfr_mul_2ui(t[0], t[0], 1, RND);
    mpfr_add(x, b.x, t[0], RND);
}

/* Replaces the ordinates of all points with their powers 1/m, or back if inverse */
static void transform(mpfr_t *t, node a, node b, node a0, node b0, const exponent *p,
                      bool inverse) {
    signed_power(t, a.y, p, inverse);
    signed_power(t, b.y, p, inverse);
    signed_power(t, a0.y, p, inverse);
    signed_power(t, b0.y, p, inverse);
}

enum { RESTART = 2 }; /* a sign in the bracket was wrong */

/* The search. Adds the number of evaluations to count. If is_full, f is always
 * evaluated at the working precision; otherwise RESTART can be returned. */
static int search(mpfr_ptr root, modab_mpfr_func f, void *data,
                  mpfr_srcptr x1, mpfr_srcptr x2, mpfr_srcptr tol_in,
                  long maxsteps, bool is_full, long *count) {
    const mpfr_prec_t wprec = mpfr_get_prec(root) + MODAB_MPFR_GUARD_BITS;

    /* One block for the solver's numbers, from GMP's allocator */
    void *(*alloc)(size_t);
    void (*release)(void *, size_t);
    mp_get_memory_functions(&alloc, NULL, &release);
    const size_t size = mpfr_custom_get_size(wprec);
    char *block = alloc(size * NBLOCK);
    mpfr_t v[NBLOCK], y[NPOINTS], x_low;
    for (int i = 0; i < NBLOCK; ++i) {
        void *p = block + i * size;
        mpfr_custom_init(p, wprec);
        mpfr_custom_init_set(v[i], MPFR_ZERO_KIND, 0, wprec, p);
    }
    for (int i = 0; i < NPOINTS; ++i)
        mpfr_init2(y[i], wprec);
    mpfr_init2(x_low, wprec);
    evaluator e = {f, data, x_low, wprec, is_full, MPFR_EMIN_DEFAULT, 0, NO_POWER, v + SCRATCH};

    /* The bracket: b is the point evaluated last and a is the opposite end.
     * a0, b0: the points dropped last beyond a and b. A side that has none yet
     * takes it at infinity. c: the new point. */
    node a = {v[0], y[0], 0, 0}, b = {v[1], y[1], 0, 0}, a0 = {v[2], y[2], 0, 0},
         b0 = {v[3], y[3], 0, 0}, c = {v[4], y[4], 0, 0};
    mpfr_ptr threshold = v[THRESHOLD], width = v[WIDTH];
    mpfr_t *t = v + SCRATCH;
    int status = MODAB_MPFR_OK;

    bool ordered = mpfr_lessequal_p(x1, x2);
    mpfr_set(a.x, ordered ? x1 : x2, RND);
    mpfr_set(b.x, ordered ? x2 : x1, RND);

    mpfr_set_ui(v[ONE], 1, RND);
    mpfr_set_d(v[SMIN], 0.3, RND);
    mpfr_set_d(v[SMAX], 1.7, RND);
    if (tol_in)
        mpfr_set(v[TOL], tol_in, RND);
    else
        mpfr_set_ui_2exp(v[TOL], 1, 11 - (mpfr_exp_t)wprec, RND);
    mpfr_div_2ui(v[HTOL], v[TOL], 1, RND);
    tolerance tol = {v[TOL], v[HTOL], v[ONE], false, 0};
    if (mpfr_regular_p(v[TOL]) &&
        mpfr_cmp_ui_2exp(v[TOL], 1, mpfr_get_exp(v[TOL]) - 1) == 0) {
        tol.pow2 = true;
        tol.tk = (long)mpfr_get_exp(v[TOL]) - 1;
    }
    if (maxsteps <= 0) {
        maxsteps = 200;
        mpfr_sub(width, b.x, a.x, RND);
        if (mpfr_regular_p(width)) {
            long n = 2 * (long)wprec + (long)mpfr_get_exp(width);
            if (n > maxsteps)
                maxsteps = n;
        }
    }

    mpfr_srcptr result = a.x;
    eval(&e, &a, is_full ? wprec : MIN_PREC);
    eval(&e, &b, is_full ? wprec : MIN_PREC);
    if (!is_full && !(mpfr_sgn(a.y) * mpfr_sgn(b.y) < 0)) {
        /* No sign change, zero or NaN: this must be certain */
        e.is_full = true;
        eval(&e, &a, wprec);
        eval(&e, &b, wprec);
    }
    if (mpfr_nan_p(a.y) || mpfr_nan_p(b.y)) {
        status = MODAB_MPFR_NAN;
        goto done;
    }
    if (mpfr_zero_p(a.y))
        goto done;
    if (mpfr_zero_p(b.y)) {
        result = b.x;
        goto done;
    }
    if (mpfr_signbit(a.y) == mpfr_signbit(b.y)) {
        status = MODAB_MPFR_NO_SIGN_CHANGE;
        goto done;
    }

    mpfr_set_inf(a0.x, -1);
    mpfr_set(a0.y, a.y, RND);
    mpfr_set_inf(b0.x, 1);
    mpfr_set(b0.y, b.y, RND);
    bool is_ab = false;
    /* Anderson-Bjorck weight of a, NULL for 1. The latest point b is never scaled. */
    mpfr_ptr weight = NULL;
    long halvings = 0;  /* margin of the switching test = 2^-halvings */
    int slow_steps = 0; /* steps in a row that lag behind, with the residual dropping 4 times */
    int fast_steps = 0; /* the same, dropping 42 times */
    bool shoot = false; /* the next point is v[SHOT] */
    flat_root_detector flat_root = {0}; /* finds the power from the bisection steps in a row */
    steep_root_detector steep_root = {0}; /* the same for m < 1, from the slow interpolation steps */
    int failures = 0;    /* powers that turned out to be wrong */
    int power_steps = 0; /* steps with the last power */
    /* The most fast steps: 7 for doubles. A higher precision takes more steps, since the right
     * digits grow at least 1.618 times per step, even when all points are on one side. */
    const int max_fast_steps =
        wprec > 53 ? 7 + (int)ceil(log((double)wprec / 53) / log(1.618)) : 7;
    for (long i = 1;; ++i) {
        result = c.x;
        if (is_ab)
            rational_step(t, c.x, a, b, a0, b0, weight, (const mpfr_t *)v + ONE);
        const bool is_shot = shoot && is_inside(v[SHOT], a, b);
        shoot = false;
        if (is_shot) {
            mpfr_set(c.x, v[SHOT], RND);
        } else if (!is_ab || !is_inside(c.x, a, b)) {
            mpfr_add(c.x, a.x, b.x, RND);
            mpfr_div_2ui(c.x, c.x, 1, RND);
            if (mpfr_inf_p(c.x)) { /* The sum has overflowed */
                mpfr_div_2ui(t[0], a.x, 1, RND);
                mpfr_div_2ui(c.x, b.x, 1, RND);
                mpfr_add(c.x, c.x, t[0], RND);
            }
        }
        mpfr_srcptr eps, h;
        get_eps(&tol, c.x, v[EPS], v[H], &eps, &h);
        mpfr_sub(width, a.x, b.x, RND);
        if (mpfr_cmpabs(width, eps) <= 0) {
            if (confirm_bracket(&e, &a, &b, &result) == WRONG_SIGN)
                status = RESTART;
            break;
        }
        if (i >= maxsteps) {
            status = MODAB_MPFR_MAXSTEPS;
            break;
        }

        bool at_a = is_within(t[0], c.x, a.x, h);
        bool closing = at_a || is_within(t[0], c.x, b.x, h);
        if (closing) {
            closing_step(t, c.x, at_a, a, b, a0, eps, h, threshold);
            if (mpfr_equal_p(c.x, a.x) || mpfr_equal_p(c.x, b.x)) {
                /* There are no numbers left inside the bracket: the tolerance
                 * is out of reach, unless the end that is larger in size meets it. */
                result = mpfr_cmpabs(a.x, b.x) > 0 ? a.x : b.x;
                get_eps(&tol, result, v[EPS], v[H], &eps, &h);
                if (mpfr_cmpabs(width, eps) > 0)
                    status = MODAB_MPFR_MAXSTEPS;
                int res = confirm_bracket(&e, &a, &b, &result);
                if (res != CONFIRMED)
                    status = res == FOUND_ZERO ? MODAB_MPFR_OK : RESTART;
                break;
            }
        }
        const bool was_full = e.is_full;
        eval_new(&e, &c, a, b, is_ab, t);
        if (e.is_full && !was_full) {
            /* The residuals so far may be wrong: confirm the bracket at once */
            int res = confirm_bracket(&e, &a, &b, &result);
            if (res != CONFIRMED) {
                if (res == WRONG_SIGN)
                    status = RESTART;
                break;
            }
        }
        if (mpfr_zero_p(c.y))
            break;
        if (mpfr_nan_p(c.y)) {
            status = MODAB_MPFR_NAN;
            break;
        }

        bool switching = false;
        exponent power = NO_POWER;
        if (is_ab) {
            /* c.y is already transformed */
        } else if (is_shot) {
            flat_root.steps = 0; /* not a midpoint */
        } else if (is_near_linear(t, a.y, b.y, c.y, halvings)) {
            switching = true;
        } else if (can_be_power(t, a.y, b.y, c.y)) {
            if (++flat_root.steps == 1) {
                flat_root.y1 = get_ordinate(a.y);
                flat_root.y2 = get_ordinate(b.y);
                flat_root.y3 = get_ordinate(c.y);
            } else if (flat_root.steps >= 3) {
                switching = flat_root_power(&flat_root, a.y, b.y, b0.y, c.y, halvings,
                                            failures, &power);
                if (!switching)
                    power = NO_POWER;
            }
        } else {
            flat_root.steps = 0;
        }
        node p; /* The storage of the point dropped before is free for the next one */
        if (mpfr_signbit(b.y) == mpfr_signbit(c.y)) {
            if (is_ab) { /* a is retained once more: Anderson-Bjorck, m = 1 - y/b.y */
                mpfr_div(t[0], c.y, b.y, RND);
                mpfr_sub(t[0], v[ONE], t[0], RND);
                if (mpfr_nan_p(t[0]) || mpfr_sgn(t[0]) <= 0)
                    mpfr_set_d(t[0], 0.5, RND);
                if (weight)
                    mpfr_mul(weight, weight, t[0], RND);
                else
                    mpfr_set(weight = v[WEIGHT], t[0], RND);
            }
            p = b0; b0 = b;
        } else {
            p = a0; a0 = b0; b0 = a; a = b;
            weight = NULL;
        }
        b = c; c = p;
        if (switching) {
            is_ab = true;
            flat_root.steps = power_steps = 0;
            mpfr_abs(threshold, width, RND); /* what bisection would have reached, times 4 */
            e.power = power;
            transform(t, a, b, a0, b0, &power, false);
        } else if (is_ab) {
            /* The smaller residual of the bracket before this step. Its ends are now a and b0. */
            mpfr_srcptr y_min = mpfr_cmpabs(a.y, b0.y) < 0 ? a.y : b0.y;
            mpfr_sub(width, b.x, a.x, RND);
            const bool is_lagging = !(mpfr_cmpabs(width, threshold) <= 0);
            /* At a steep root, the steps are slow, but the bracket does not lag behind. A lagging
             * step is not checked: a switch there would renew the limits below and weaken the
             * worst case. */
            if (e.power.h == 1.0 && !closing && !is_lagging &&
                (mpfr_mul_ui(t[0], b.y, 6, RND), mpfr_cmpabs(t[0], y_min) > 0))
                switching = steep_root_power(&steep_root, t, a, b, b0, halvings, failures, &power);
            if (switching) {
                weight = NULL;
                slow_steps = fast_steps = power_steps = 0;
                mpfr_sub(threshold, b0.x, a.x, RND);
                mpfr_abs(threshold, threshold, RND);
                mpfr_div_2ui(threshold, threshold, 1, RND);
                e.power = power;
                transform(t, a, b, a0, b0, &power, false);
            } else {
                /* Return to bisection if the bracket lags behind, unless the residual
                 * drops 42 times for up to max_fast_steps, or 4 times for up to 3
                 * steps. A closing step that lags behind always returns. Each return makes
                 * the next switch stricter.
                 * The limits apply to the transformed residuals at a flat or a steep root. There,
                 * the power is wrong if the residual does not even halve at a flat root, or drop
                 * 8 times at a steep one, and it is not exact if it takes too many steps. A wrong
                 * power of a steep root is only dropped: the interpolation goes on without it,
                 * unless the bracket lags behind. */
                const bool is_steep = e.power.h > 1.0;
                bool is_wrong_power = e.power.h != 1.0 &&
                    (++power_steps > max_fast_steps ||
                     (mpfr_mul_2ui(t[0], b.y, is_steep ? 3 : 1, RND),
                      mpfr_cmpabs(t[0], y_min) > 0));
                if (!is_lagging && !is_wrong_power) {
                    slow_steps = fast_steps = 0;
                } else if (closing || is_wrong_power ||
                    !((mpfr_mul_ui(t[0], b.y, 42, RND), mpfr_cmpabs(t[0], y_min) < 0 &&
                       ++fast_steps <= max_fast_steps) ||
                      (mpfr_mul_2ui(t[0], b.y, 2, RND), mpfr_cmpabs(t[0], y_min) < 0 &&
                       ++slow_steps <= 3))) {
                    is_ab = is_steep && is_wrong_power && !closing && !is_lagging;
                    weight = NULL;
                    ++halvings;
                    slow_steps = fast_steps = 0;
                    steep_root.lnc = steep_root.h = 0.0;
                    if (e.power.h != 1.0) {
                        if (mpfr_signbit(b.y) == mpfr_signbit(b0.y)) {
                            overshoot(t, v[SHOT], b, b0);
                            shoot = true;
                        }
                        ++failures;
                        transform(t, a, b, a0, b0, &e.power, true); /* Restore the ordinates */
                        e.power = NO_POWER;
                    }
                }
                mpfr_div_2ui(threshold, threshold, 1, RND);
            }
        }
    }

done:
    if (status < 0)
        mpfr_set_nan(root);
    else if (status != RESTART) /* root can be an end of the bracket, which the next search needs */
        mpfr_set(root, result, RND);
    *count += e.count;
    for (int i = 0; i < NPOINTS; ++i)
        mpfr_clear(y[i]);
    mpfr_clear(x_low);
    release(block, size * NBLOCK);
    return status;
}

int modab_mpfr_find_root(mpfr_ptr root, modab_mpfr_func f, void *data,
                         mpfr_srcptr a, mpfr_srcptr b, mpfr_srcptr tol,
                         long maxsteps, long *evaluations) {
    long count = 0;
    int status = MODAB_MPFR_INVALID;
    if (mpfr_number_p(a) && mpfr_number_p(b) &&
        (!tol || (mpfr_number_p(tol) && mpfr_sgn(tol) >= 0))) {
        bool is_full = mpfr_get_prec(root) + MODAB_MPFR_GUARD_BITS < VARY_FROM;
        status = search(root, f, data, a, b, tol, maxsteps, is_full, &count);
        if (status == RESTART)
            status = search(root, f, data, a, b, tol, maxsteps, true, &count);
    } else {
        mpfr_set_nan(root);
    }
    if (evaluations)
        *evaluations = count;
    return status;
}
