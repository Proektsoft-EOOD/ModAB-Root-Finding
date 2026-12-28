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
 * the same points as in C.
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
enum { TOL = NPOINTS, HTOL, ONE, SMIN, SMAX, WEIGHT, THRESHOLD, WIDTH, EPS, H, SCRATCH,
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
} evaluator;

/* n.y = f(n.x) at the precision prec */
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
    if (mpfr_regular_p(n->y) && mpfr_get_exp(n->y) > e->scale)
        e->scale = mpfr_get_exp(n->y);
}

/* Rounds a precision up to whole limbs, or to the working precision if it is close */
static mpfr_prec_t round_prec(double bits, mpfr_prec_t wprec) {
    if (bits <= MIN_PREC)
        return MIN_PREC;
    return bits > 0.85 * wprec ? wprec : ((mpfr_prec_t)bits + 63) / 64 * 64;
}

/* The number of bits by which y is smaller than the largest residual */
static double lost_bits(const evaluator *e, mpfr_srcptr y) {
    return mpfr_regular_p(y) ? (double)e->scale - (double)mpfr_get_exp(y) : 0.0;
}

/* Evaluates f at the new point c inside the bracket a, b, and rounds c.x to the
 * precision of f. A residual that is 2^-lost of the largest one has about prec - lost
 * right bits. Bisection needs only its sign. In the Anderson-Bjorck phase, the right
 * bits of the residual limit the next two steps. With factor*lost bits for f, the
 * lost bits L grow as L[n+1] = L[n] - L[n-1] + factor*L[n-2], which has the order q,
 * q^3 = q^2 - q + factor. That is 2 for the factor 6, above the order of the method,
 * 1.87. The factor 5 gives 1.87 here, but a little less in the tests, 1.81. From 3 to 8,
 * the time is about the same. */
static void eval_new(evaluator *e, node *c, node a, node b, bool is_ab, mpfr_t *t) {
    mpfr_prec_t prec = e->wprec;
    if (!e->is_full) {
        double la = lost_bits(e, a.y), lb = lost_bits(e, b.y);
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
        double lost = lost_bits(e, c->y);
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
    evaluator e = {f, data, x_low, wprec, is_full, MPFR_EMIN_DEFAULT, 0};

    /* The bracket: b is the point evaluated last and a is the opposite end.
     * a0, b0: the points dropped last beyond a and b. A side that has none yet
     * takes it at infinity. c: the new point. */
    node a = {v[0], y[0], 0}, b = {v[1], y[1], 0}, a0 = {v[2], y[2], 0},
         b0 = {v[3], y[3], 0}, c = {v[4], y[4], 0};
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
    /* The most fast steps: 7 for doubles. A higher precision takes more steps, since the right
     * digits grow at least 1.618 times per step, even when all points are on one side. */
    const int max_fast_steps =
        wprec > 53 ? 7 + (int)ceil(log((double)wprec / 53) / log(1.618)) : 7;
    for (long i = 1;; ++i) {
        result = c.x;
        if (is_ab)
            rational_step(t, c.x, a, b, a0, b0, weight, (const mpfr_t *)v + ONE);
        if (!is_ab || !is_inside(c.x, a, b)) {
            mpfr_add(c.x, a.x, b.x, RND);
            mpfr_div_2ui(c.x, c.x, 1, RND);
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

        bool switching = !is_ab && is_near_linear(t, a.y, b.y, c.y, halvings);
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
            mpfr_abs(threshold, width, RND); /* what bisection would have reached, times 4 */
        } else if (is_ab) {
            /* Return to bisection if the bracket lags behind, unless the residual
             * drops 42 times for up to max_fast_steps, or 4 times for up to 3
             * steps. A closing step that lags behind always returns. Each return makes
             * the next switch stricter. */
            mpfr_sub(width, b.x, a.x, RND);
            if (mpfr_cmpabs(width, threshold) <= 0) {
                slow_steps = fast_steps = 0;
            } else {
                /* The smaller residual of the bracket before this step. Its ends are now a and b0. */
                mpfr_srcptr y_min = mpfr_cmpabs(a.y, b0.y) < 0 ? a.y : b0.y;
                if (closing ||
                    !((mpfr_mul_ui(t[0], b.y, 42, RND), mpfr_cmpabs(t[0], y_min) < 0 &&
                       ++fast_steps <= max_fast_steps) ||
                      (mpfr_mul_2ui(t[0], b.y, 2, RND), mpfr_cmpabs(t[0], y_min) < 0 &&
                       ++slow_steps <= 3))) {
                    is_ab = false;
                    weight = NULL;
                    ++halvings;
                    slow_steps = fast_steps = 0;
                }
            }
            mpfr_div_2ui(threshold, threshold, 1, RND);
        }
    }

done:
    if (status < 0)
        mpfr_set_nan(root);
    else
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
