/*
 * Native CPython extension for PyModAB.
 *
 * Implements the modAB algorithm directly as a Python extension module, so that
 * Python callables are invoked through the C API instead of a ctypes/libffi
 * trampoline, and exceptions raised in f(x) propagate to the caller.
 * A raw C function pointer "double f(double)" (e.g. numba cfunc .address) can
 * also be passed as an int, in which case no Python code runs during the solve.
 *
 * Built against the Limited API (abi3), at one of two levels, which setup.py
 * selects by the Python that builds it:
 *   3.8  - one binary per platform serves all Python versions >= 3.8;
 *   3.12 - the same for Python >= 3.12, where the Limited API has the vectorcall
 *          protocol. f is called faster, and the arguments of find_root arrive
 *          without a tuple and a dict.
 */
#define PY_SSIZE_T_CLEAN
#include <Python.h>
#include <math.h>
#include <float.h>
#include <limits.h>

static int evaluation_count = 0;

/* Evaluator: returns f(x). On error sets *err = 1 (Python exception is set). */
typedef double (*eval_fn)(void *ctx, double x, int *err);

static double eval_python(void *ctx, double x, int *err) {
    PyObject *xo = PyFloat_FromDouble(x);
    if (xo == NULL) {
        *err = 1;
        return 0.0;
    }
#if !defined(Py_LIMITED_API) || Py_LIMITED_API + 0 >= 0x030C0000
    /* The free slot before the argument saves a temporary object if f is a bound method */
    PyObject *stack[2] = { NULL, xo };
    PyObject *yo = PyObject_Vectorcall((PyObject *)ctx, stack + 1, 1 | PY_VECTORCALL_ARGUMENTS_OFFSET, NULL);
#else
    PyObject *yo = PyObject_CallFunctionObjArgs((PyObject *)ctx, xo, NULL);
#endif
    Py_DECREF(xo);
    if (yo == NULL) {
        *err = 1;
        return 0.0;
    }
    double y = PyFloat_AsDouble(yo);
    Py_DECREF(yo);
    if (y == -1.0 && PyErr_Occurred())
        *err = 1;
    return y;
}

static double eval_cfunc(void *ctx, double x, int *err) {
    (void)err;
    return ((double (*)(double))ctx)(x);
}

/* -------------------------------------------------------------------------
 * The solver: the same algorithm as C/src/ModAB.c, with an abort path for
 * evaluator errors. The reference implementation is C#/Root/Solvers/RModAB.cs.
 * ------------------------------------------------------------------------- */

/* The helpers of the solver are always inlined, as in C#. With "inline" alone, Clang leaves them
   as calls, which makes the solver about 4 % slower.
   The search for flat and steep roots is rarely needed and NO_INLINE keeps it out of the main loop. */
#if defined(_MSC_VER)
    #define FORCE_INLINE static __forceinline
    #define NO_INLINE static __declspec(noinline)
#elif defined(__GNUC__) || defined(__clang__)
    #define FORCE_INLINE static inline __attribute__((always_inline))
    #define NO_INLINE static __attribute__((noinline))
#else
    #define FORCE_INLINE static inline
    #define NO_INLINE static
#endif

#ifndef DBL_TRUE_MIN /* The smallest positive number. It is in <float.h> since C11. */
    #define DBL_TRUE_MIN 4.9406564584124654e-324
#endif

typedef struct {
    double x, y;
} Node;

/* Swaps two nodes */
FORCE_INLINE void swap_nodes(Node *p, Node *q) {
    Node t = *p;
    *p = *q;
    *q = t;
}

/* True only when both values have the same non-zero sign.
   Comparisons with NaN are false, so NaN must be rejected separately. */
static inline int same_sign(double x, double y) {
    return (x < 0.0 && y < 0.0) || (x > 0.0 && y > 0.0);
}

/* Checks if x is within the bracket, ends included. The order of a and b does not matter.
   False for NaN. */
FORCE_INLINE int is_inside(double x, Node a, Node b) {
    return a.x < b.x ? a.x <= x && x <= b.x
                     : b.x <= x && x <= a.x;
}

/* Closing step: x falls within eps/2 of an end of the bracket. Step inside from that end, to
   get to the other side of the root. At b, the step is eps/2. Returns an end of the bracket
   if there are no numbers inside. */
FORCE_INLINE double closing_step(double x, Node a, Node b, Node a0, double eps, double *threshold) {
    double h = 0.5 * eps;
    double dx = a.x - b.x;
    if (fabs(x - a.x) <= h) {
        /* At the retained end a, it is the step of the secant through a and the point dropped
           beyond it, if that is longer and ends at least eps/2 before b. Otherwise only a step
           that falls on a itself is moved. */
        double u = fabs(a.x - a0.x) * (fabs(a.y) / (fabs(a0.y) - fabs(a.y)));
        int is_longer = u > h && u < fabs(dx) - h;
        if (!is_longer && x != a.x)
            return x;

        x = a.x - copysign(is_longer ? u : h, dx);
        if (eps < *threshold) /* If a is just flat: bisect */
            *threshold = eps;
    } else {
        x = b.x + copysign(h, dx);
    }
    if (x != a.x && x != b.x)
        return x;

    /* eps/2 is lost to rounding: take the next number inside */
    return nextafter(x, x == a.x ? b.x : a.x);
}

/* Compares the midpoint value y3 with that of the chord. The more symmetric the bracket, the
   larger the allowed deviation. Infinite values fail the test. */
FORCE_INLINE int is_near_linear(double y1, double y2, double y3, double margin) {
    double dy = y2 - y1;
    double ym = 0.5 * (y1 + y2);
    double r = 1.0 - fabs(ym / dy);
    double k = margin * r * r;
    return isfinite(dy) &&
           fabs(ym - y3) < k * fabs(ym) + k * fabs(y3);
}

/* Checks if c*(x - r)^m, with any m > 0, can pass through the ends of the bracket and its midpoint y3.
   Then, the end on the side of y3 exceeds both y3 and the opposite end. */
FORCE_INLINE int can_be_power(double y1, double y2, double y3) {
    return y3 > 0.0 ?
        y1 + y2 > 0.0 && (y1 > y3 || y2 > y3) :
        y1 + y2 < 0.0 && (y1 < y3 || y2 < y3);
}

/* The next two are called rarely, so they are kept out of the main loop.
   sign(y)*|y/scale|^p for y != 0. It is faster than pow and exact enough here.
   The result is never 0, so it keeps its sign. */
NO_INLINE double signed_power(double y, double p, double log_scale) {
    double t = exp(p * (log(fabs(y)) - log_scale));
    return copysign(t < DBL_TRUE_MIN ? DBL_TRUE_MIN : t, y);
}

/* The opposite of signed_power, with p = 1/power */
NO_INLINE double inverse_power(double y, double p, double log_scale) {
    double t = exp(p * log(fabs(y)) + log_scale);
    return copysign(t < DBL_TRUE_MIN ? DBL_TRUE_MIN : t, y);
}

/* An odd exponent within 10 % of m, or a multiple of 1/2, if m is that close to it. Otherwise 0.
   A smooth function that changes its sign has an odd m, and its inverse an odd 1/m. */
static double snap_exponent(double m, double error, double margin) {
    double odd = 2.0 * nearbyint(0.5 * (m - 1.0)) + 1.0;
    if (fabs(m - odd) <= 0.1 * margin * odd)
        return odd;

    double halves = nearbyint(2.0 * m);
    return fabs(2.0 * m - halves) <= (error + 2e-3) * halves ? 0.5 * halves : 0.0;
}

/* Exponents above this belong to jumps, or to functions like a logarithm */
#define MAX_EXPONENT 12.0

/* Fits h = 1/m > 1 to (p^h + q^h)/(1 + q^h) = c: the power function then passes through both ends of
   the bracket and the point b between them. p and q are the ordinates at the ends on the side of b and
   on the opposite one, relative to that of b, and c is the width of the bracket relative to the
   distance from b to the opposite end. NaN if no such h up to MAX_EXPONENT is found.
   The equation is solved as p^h = c + (c - 1)*q^h, divided by q^h if q > 1. Its residual
   F(h) = a*h - ln(s + v*exp(-b*h)) is concave, and the exponential is at most 1 and known at h = 1.
   The first crossing, on the rising branch, is found by Halley's method.
   The result is an estimate, and the detector uses it only if two steps agree. If q > p, there are
   two such h or none. A near miss at the maximum of F may also give a result. */
static double fit_steep_exponent(double p, double q, double c) {
    if (!(p > 1.0 && q > 0.0 && c > 1.0 && isfinite(p) && isfinite(q) && isfinite(c)))
        return NAN;

    /* The left side L(h) cannot reach c. These bounds need no logarithms and reject most steps
       at kinks and jumps. */
    if (q >= p) {
        if (c >= 1.0 + p / q) /* L(h) < 1 + (p/q)^h <= 1 + p/q */
            return NAN;
    } else if (p < 2.0) {
        double p2 = p * p, p4 = p2 * p2;
        if (p4 * p4 * p4 < c) /* L(h) <= p^h <= p^MAX_EXPONENT */
            return NAN;
    }
    double a, b, s, v, t; /* t = exp(-b*h) */
    if (q > 1.0) {
        a = log(p / q); b = log(q); s = c - 1.0; v = c; t = 1.0 / q;
    } else {
        a = log(p); b = -log(q); s = c; v = c - 1.0; t = q;
    }
    double h = 1.0;
    for (int i = 0; i < 8; ++i) {
        double u = v * t;
        double w = s + u;
        if (!isfinite(w))
            return NAN;

        double d = a + b * (u / w); /* F' */
        if (d <= 0.0) /* Beyond the maximum */
            return NAN;

        double g = log(w) - a * h; /* -F */
        if (i == 0 && g <= 0.0) /* m > 1 */
            return NAN;

        double k = b * b * (u / w) * (s / w); /* -F'' */
        double d2 = d * d;
        if (d2 == 0.0)
            return NAN;

        /* The step of Halley's method, at most twice that of Newton's. The next h is at most 4*h. */
        double n = d2 - 0.5 * g * k, n_min = 0.5 * d2;
        double dh = g * d / (n > n_min ? n : n_min);
        double h4 = 4.0 * h;
        h += dh;
        if (h4 < h)
            h = h4;

        if (!(h >= 1.0 && h <= MAX_EXPONENT)) /* Also for NaN */
            return NAN;

        if (fabs(dh) < 0.02 * h) /* The stop is heuristic */
            return h;

        t = exp(-b * h);
    }
    return NAN;
}

/* Checks if the root is steep, f(x) ~ c*(x - r)^m with m < 1, by fitting this model to the interpolation
   steps: to both ends of the bracket before the step, a and b0, and the point b inside. */
typedef struct {
    int fits; /* Fits made. At the limit, they stop. */
    double p, q; /* The first step that looks steep. It is fitted only if the next one is. */
    double c; /* Its ratio of distances and then that of the last such step. 0 if there is none. */
    double h; /* The last exponent fitted, 0 if none was tried, or -1 if the fits failed */
} SteepRootDetector;

#define MAX_FITS 12

/* Called after an interpolation step that is slow, although the bracket does not lag behind. Returns
   the exponent 1/m > 1 that makes the function linear at the root, or 1 if it is not certain: the
   exponents of two such steps must agree within 5 % (less after each return to bisection). */
NO_INLINE double steep_root_power(SteepRootDetector *s, Node a, Node b, Node b0, double margin) {
    if (s->fits >= MAX_FITS)
        return 1.0;

    double c = (b0.x - a.x) / (b.x - a.x);
    if (!((b0.y - a.y) / (b.y - a.y) < 0.97 * c)) { /* f does not grow less than linearly from b to b0 */
        s->c = s->h = 0.0;
        return 1.0;
    }
    double p = b0.y / b.y, q = -a.y / b.y;
    double power = 1.0;
    if (s->c != 0.0) { /* Not the first such step. Fast and closing steps between them are skipped. */
        ++s->fits;
        double h = fit_steep_exponent(p, q, c);
        if (!isnan(h)) {
            if (s->h == 0.0)
                s->h = fit_steep_exponent(s->p, s->q, s->c);

            double error = fabs(h - s->h);
            s->h = h;
            if (error <= 0.05 * margin * h) {
                power = snap_exponent(h, error / h, margin);
                /* An exponent that repeats within 0.1 % is not rounded by more than 0.2 % */
                if (power == 0.0 || (error < 0.001 * h && fabs(power - h) > 0.002 * h))
                    power = h;
            }
        } else if (s->h == 0.0) {
            s->h = -1.0; /* The next step has no exponent to agree with, so the first one is never fitted */
        }
    } else {
        s->p = p; s->q = q;
    }
    s->c = c;
    return power;
}

/* Solves p^h - q^h = 2 for h = 1/m, which places the root of the power function in the bracket.
   It takes the logarithms of p and q.
   The product h*ln(p) depends only on r = ln(q)/ln(p), so a rational function of r replaces the
   iterations. Its error is below 0.12 % for r <= 0.98. For larger r, the root is within 3.5 % of the half
   width from the midpoint. The error grows there, but the result remains positive and finite. */
static double fit_exponent(double lnp, double lnq) {
    double r = lnq / lnp;
    return (1.09811 + r * (-1.562382 + r * (0.553924 + r * (-0.09719 + r * 0.03509)))) /
        (lnp * (1.0 + r * (-1.752531 + r * (0.849116 + r * (-0.141262 + r * 0.050565)))));
}

/* Makes the exponent from fit_exponent more exact, with one step of Halley's method for
   ln(2 + q^h) - h*ln(p) = 0. The step is limited to 10 times that of Newton's method. */
static double refine_exponent(double lnp, double lnq, double h) {
    double qh = exp(lnq * h);
    double t = 2.0 + qh;
    double g = log(t) - lnp * h;
    double d = lnp * t - lnq * qh; /* The first derivative times -t */
    double d2 = d * d;
    double k = g * lnq * lnq * qh; /* From the second derivative */
    return h + g * t * d / (d2 - (k < 0.9 * d2 ? k : 0.9 * d2));
}

/* Checks if the root is flat, f(x) ~ c*(x - r)^m, by fitting this model to the bisection steps:
   to both ends of the bracket and its midpoint. This needs no other evaluations of f.
   It finds a steep root too, if the bisection steps get to it first. */
typedef struct {
    int steps; /* Steps in a row that look flat */
    int unsettled; /* Steps with exponents that did not settle. At the limit, the fits stop. */
    double y1, y2, y3; /* The first step in the row: both ends and the midpoint */
    double h1, h2; /* Exponents fitted to the last two steps */
} FlatRootDetector;

/* Called for the third step in a row that looks flat and the next ones, from a and b to y. The end
   dropped by the previous step is b0. Returns the exponent 1/m that makes the function linear at the
   root, or 1 if it is not certain: the last three exponents must settle within 5 % (less after each
   return to bisection). Those of a function like x^3 - c, which looks flat only from far away, drift. */
NO_INLINE double flat_root_power(FlatRootDetector *s, double ya, double yb, double yb0, double y, double margin) {
    int is_a = (ya < 0.0) == (y < 0.0);
    double p = (is_a ? ya : yb) / y; /* The end on the same side as the midpoint */
    double q = -(is_a ? yb : ya) / y; /* The opposite end */
    if (!(p > q && q > 0.0 && p > 1.0 && isfinite(p))) /* Out of range */
        return 1.0;

    if (s->steps == 3) {
        s->h1 = 0.0; /* Fitted only if the next two agree */
        s->h2 = fit_exponent(log(yb0 / yb), log(-ya / yb));
    }
    double lnp = log(p), lnq = log(q);
    double h = fit_exponent(lnp, lnq);
    double limit = 0.05 * margin * h;
    double d2 = fabs(h - s->h2);
    if (s->h1 == 0.0 && d2 <= limit) {
        int is_1 = (s->y1 < 0.0) == (s->y3 < 0.0);
        s->h1 = fit_exponent(log((is_1 ? s->y1 : s->y2) / s->y3), log(-(is_1 ? s->y2 : s->y1) / s->y3));
    }
    double d1 = fabs(s->h2 - s->h1);
    s->h1 = s->h2; s->h2 = h;
    /* For a pure power, both differences are just errors of the fit */
    if (!(d2 <= limit && d2 <= d1 + 3e-3 * h)) { /* Not settled. Also for NaN, if the ratios overflow. */
        ++s->unsettled;
        return 1.0;
    }
    if (!(h > 0.0 && h <= MAX_EXPONENT))
        return 1.0;

    /* After each return to bisection, m must be closer to an odd number. If it is neither odd, nor a
       multiple of 1/2, as for x*|x|, it needs a more exact fit. */
    int is_steep = h > 1.0;
    double estimate = is_steep ? h : 1.0 / h;
    double m = snap_exponent(estimate, d2 / h, margin);
    if (m == 0.0) {
        double refined = refine_exponent(lnp, lnq, h);
        return refined > 0.0 && refined <= MAX_EXPONENT ? refined : 1.0;
    }
    double power = is_steep ? m : 1.0 / m;
    /* Three exponents that agree within 0.3 % are not rounded by more than 1 %, as for sign(x)*|x|^3.2.
       Closer ones may only be biased, as at a root with different constants on its two sides. */
    if ((d1 > d2 ? d1 : d2) < 0.003 * h && fabs(m - estimate) > 0.01 * m) {
        double refined = refine_exponent(lnp, lnq, h);
        if (refined > 0.0 && refined <= MAX_EXPONENT && fabs(refined - power) > 0.01 * power)
            power = refined;
    }
    return power;
}

/* Root of f(x) = (x - r)/(p*x^2 + q*x + s) through a, b (with the weight of a) and the dropped
   points a0, b0. A point at infinity turns it into the 3-point model with p = 0. Distances
   are relative to the bracket width and ordinates to fa - fb, so the scale does not matter. */
FORCE_INLINE double rational_step(Node a, Node b, Node a0, Node b0, double weight) {
    double fa = a.y * weight;
    double fb = b.y;
    if (fabs(fa) < fabs(fb)) { /* Measure from the end with the smaller ordinate */
        swap_nodes(&a, &b);
        swap_nodes(&a0, &b0);
        double t = fa; fa = fb; fb = t;
    }
    double w = a.x - b.x;
    double k = 1.0 / (fa - fb);
    double yb = fb * k; /* Within [-1/2, 0) */
    double step = w * yb; /* The secant step. It cannot overflow. */
    if (!isnormal(yb)) { /* fa - fb or fb * k is out of range */
        if (k == 0.0) /* fa - fb is infinite: halve the ordinates. An infinite one gives bisection. */
            return isinf(fa) ? NAN : b.x - w * (0.5 * fb / (0.5 * fa - 0.5 * fb));

        if (!isfinite(k)) /* fa - fb is subnormal: plain secant */
            return b.x - w * (fb / (fa - fb));

        double t = w * k; /* fb * k has underflowed: multiply by the width first */
        if (isfinite(t))
            step = t * fb;
    }
    double u = w / (b.x - b0.x);
    double v = w / (a0.x - a.x); /* 0 for a point at infinity */
    double dy = a.y - b.y;
    double db = dy - (b.y - b0.y) * u;
    double da = (a0.y - a.y) * v - dy;
    /* The curvature does not change sign: da and db have the same sign */
    if (u == 0.0 || v == 0.0 || same_sign(da, db)) {
        double ya = fa * k;
        double ya0 = a0.y * k;
        double yb0 = b0.y * k;
        double A = ya0 * u * (1.0 + v);
        double B = yb0 * v * (1.0 + u);
        double dya = ya - ya0;
        /* The step in units of the secant step */
        double s = -(B * dya * (1.0 + v) + A * (ya - yb0)) /
                    (B * (yb * dya * v + ya0) + A * (ya * (yb0 - yb) * u + yb0));
        if (isfinite(s))
            step *= s < 0.3 ? 0.3 : s > 1.7 ? 1.7 : s;
    }
    return b.x - step;
}

/* Every call to f is counted here, so the count is exact on every exit path. */
#define EVAL(x) (++evaluation_count, f(ctx, (x), err)); if (*err) return NAN

static double modab_core(eval_fn f, void *ctx, double x1, double x2,
                         double aTol, double rTol, int maxIter, int *err) {
    evaluation_count = 0;
    /* Written so that NaN fails too */
    if (!(isfinite(x1) && isfinite(x2) && isfinite(aTol) && isfinite(rTol) && aTol >= 0.0 && rTol >= 0.0))
        return NAN;

    /* The bracket: b is the point evaluated last and a is the opposite end */
    Node a, b;
    a.x = x1 < x2 ? x1 : x2;
    b.x = x1 < x2 ? x2 : x1;
    a.y = EVAL(a.x);
    if (a.y == 0.0)
        return a.x;

    b.y = EVAL(b.x);
    if (b.y == 0.0)
        return b.x;

    if (isnan(a.y) || isnan(b.y) || same_sign(a.y, b.y))
        return NAN; /* No sign change - no root guaranteed */

    /* The points dropped last beyond a and b. A side that has none yet takes it at infinity. */
    Node a0 = { -INFINITY, a.y }, b0 = { INFINITY, b.y };
    int is_ab = 0;
    double weight = 1.0; /* Anderson-Bjorck weight of a. The latest point b is never scaled. */
    double margin = 1.0; /* Reduces the deviation allowed by the switching test: halved on each return to bisection */
    double threshold = 0.0; /* Bracket width that bisection would have reached, times 4 */
    int slow_steps = 0; /* Steps in a row that lag behind, with the residual dropping 4 times */
    int fast_steps = 0; /* The same, dropping 42 times */
    double power = 1.0; /* Exponent 1/m of the ordinates. Less than 1 while solving for a flat root and more for a steep one. */
    double log_scale = 0.0; /* Large exponents need scaling of the ordinates, against overflow */
    FlatRootDetector flat_root = { 0 }; /* Finds this exponent from the bisection steps in a row */
    SteepRootDetector steep_root = { 0 }; /* The same for m < 1, from the slow interpolation steps */
    for (int i = 1; i <= maxIter; ++i) {
        double x = 0.5 * a.x + 0.5 * b.x; /* Evaluate bracket midpoint */
        if (is_ab) {
            double xs = rational_step(a, b, a0, b0, weight);
            if (is_inside(xs, a, b))
                x = xs;
            /* Otherwise, the step has overflowed or underflowed: keep the midpoint */
        }
        double eps = aTol + rTol * fabs(x);
        double width = fabs(a.x - b.x);
        if (width <= eps)
            return x;

        double h = 0.5 * eps;
        double da = fabs(x - a.x), db = fabs(x - b.x);
        int closing = (da < db ? da : db) <= h; /* A single branch */
        if (closing) {
            x = closing_step(x, a, b, a0, eps, &threshold);
            if (x == a.x || x == b.x) /* There are no numbers left inside the bracket */
                break;
        }
        double y = EVAL(x);
        if (!(fabs(y) > 0.0)) /* Exit on zero or NaN with a single branch on the hot path */
            return y == 0.0 ? x : NAN;

        int switching = 0;
        if (is_ab) {
            if (power != 1.0)
                y = signed_power(y, power, log_scale);
        } else if (is_near_linear(a.y, b.y, y, margin)) {
            switching = 1;
        } else if (can_be_power(a.y, b.y, y)) {
            if (++flat_root.steps == 1) {
                flat_root.y1 = a.y; flat_root.y2 = b.y; flat_root.y3 = y;
            } else if (flat_root.steps >= 3 && flat_root.unsettled < 12) {
                power = flat_root_power(&flat_root, a.y, b.y, b0.y, y, margin);
                switching = power != 1.0;
            }
        } else {
            flat_root.steps = 0;
        }
        if ((b.y < 0.0) == (y < 0.0)) { /* The same sign: neither of them is zero or NaN */
            if (is_ab) { /* a is retained once more: Anderson-Bjorck */
                double m = 1.0 - y / b.y;
                weight *= m > 0.0 ? m : 0.5;
            }
            b0 = b;
        } else {
            a0 = b0; b0 = a; a = b;
            weight = 1.0;
        }
        b.x = x; b.y = y;
        if (switching) {
            is_ab = 1;
            flat_root.steps = 0;
            threshold = width < DBL_MAX ? width : DBL_MAX;
        } else if (is_ab) {
            /* The smaller residual of the bracket before this step. Its ends are now a and b0. */
            double ya = fabs(a.y), yb = fabs(b0.y);
            double y_min = ya < yb ? ya : yb;
            double y_abs = fabs(y);
            int is_lagging = !(fabs(b.x - a.x) <= threshold);
            /* At a steep root, the steps are slow, but the bracket does not lag behind. A lagging step
               is not checked: a switch there would renew the limits below and weaken the worst case. */
            if (power == 1.0 && 6.0 * y_abs > y_min && !closing && !is_lagging) {
                power = steep_root_power(&steep_root, a, b, b0, margin);
                switching = power > 1.0;
            }
            if (switching) {
                weight = 1.0;
                slow_steps = fast_steps = 0;
                threshold = 0.5 * fabs(b0.x - a.x);
            } else {
                /* Return to bisection if the bracket lags behind, unless the residual drops 42
                   times for up to 7 steps, or 4 times for up to 3 steps. A closing step that lags
                   behind always returns. Each return makes the next switch stricter.
                   The limits apply to the transformed residuals at a flat root. The true ones drop m
                   times faster in digits, so they would let the bracket lag for too long.
                   The power is wrong if the residual does not even halve at a flat root, or drop 8
                   times at a steep one. In the second case, the interpolation goes on without it,
                   unless the bracket lags behind. */
                int is_wrong_power = power != 1.0 && (power < 1.0 ? 2.0 : 8.0) * y_abs > y_min;
                if (!is_lagging && !is_wrong_power) {
                    slow_steps = fast_steps = 0;
                } else if (closing || is_wrong_power ||
                    !((42.0 * y_abs < y_min && ++fast_steps <= 7) ||
                      (4.0 * y_abs < y_min && ++slow_steps <= 3))) {
                    is_ab = power > 1.0 && is_wrong_power && !closing && !is_lagging;
                    weight = 1.0;
                    margin *= 0.5;
                    slow_steps = fast_steps = 0;
                    steep_root.c = steep_root.h = 0.0;
                    if (power != 1.0) { /* Restore the ordinates */
                        double m = 1.0 / power;
                        a.y = inverse_power(a.y, m, log_scale); a0.y = inverse_power(a0.y, m, log_scale);
                        b.y = inverse_power(b.y, m, log_scale); b0.y = inverse_power(b0.y, m, log_scale);
                        power = 1.0;
                    }
                }
                threshold *= 0.5;
            }
        }
        if (switching && power != 1.0) { /* Transform the ordinates */
            double ya = fabs(a.y), yb = fabs(b.y);
            log_scale = power > 1.0 ? log(ya > yb ? ya : yb) : 0.0;
            a.y = signed_power(a.y, power, log_scale); a0.y = signed_power(a0.y, power, log_scale);
            b.y = signed_power(b.y, power, log_scale); b0.y = signed_power(b0.y, power, log_scale);
        }
    }
    /* Out of iterations, or of numbers inside the bracket. The tolerance is out of reach,
       unless the end that is larger in size meets it. */
    double x_max = fabs(a.x) > fabs(b.x) ? a.x : b.x;
    return fabs(a.x - b.x) <= aTol + rTol * fabs(x_max) ? x_max : NAN;
}

#undef EVAL

/* -------------------------------------------------------------------------
 * The arguments of find_root. The standard parser takes about as long as a
 * whole search with a compiled f, so the usual calls are read directly: f, x1
 * and x2 by position, and atol, rtol and max_iter by position or by name.
 * Any other call, and any argument that cannot be converted, goes to the
 * standard parser, which accepts the same calls and reports all the errors.
 * ------------------------------------------------------------------------- */

/* METH_FASTCALL is in the Limited API since 3.10 */
#if !defined(Py_LIMITED_API) || Py_LIMITED_API + 0 >= 0x030A0000
    #define MODAB_FASTCALL 1
#endif

typedef struct {
    PyObject *f;
    double x1, x2, atol, rtol;
    int max_iter;
} Args;

#define ARGS_DEFAULT { NULL, 0.0, 0.0, 1e-14, 1e-14, 200 }

/* Interned names of atol, rtol and max_iter */
static PyObject *optional_names[3];

/* Converts the arguments that were read directly: o[0] to o[5] in the order of the signature,
   NULL for those not given. Returns 0 if the standard parser is needed. */
static int convert_args(PyObject **o, Args *p) {
    double *d[4] = { &p->x1, &p->x2, &p->atol, &p->rtol };
    p->f = o[0];
    for (int i = 0; i < 4; ++i) {
        if (o[i + 1] == NULL)
            continue;

        double v = PyFloat_AsDouble(o[i + 1]);
        if (v == -1.0 && PyErr_Occurred()) {
            PyErr_Clear();
            return 0;
        }
        *d[i] = v;
    }
    if (o[5] != NULL) {
        if (!PyLong_Check(o[5]))
            return 0;

        long m = PyLong_AsLong(o[5]);
        if (m == -1 && PyErr_Occurred()) {
            PyErr_Clear();
            return 0;
        }
        if (m > INT_MAX || m < INT_MIN)
            return 0;

        p->max_iter = (int)m;
    }
    return 1;
}

static int parse_args(PyObject *args, PyObject *kwargs, Args *p) {
    static char *kwlist[] = {"f", "x1", "x2", "atol", "rtol", "max_iter", NULL};
    return PyArg_ParseTupleAndKeywords(args, kwargs, "Odd|ddi:find_root", kwlist,
                                       &p->f, &p->x1, &p->x2, &p->atol, &p->rtol, &p->max_iter);
}

static PyObject *solve(const Args *p) {
    PyObject *f = p->f;
    int err = 0;
    double root;
    if (PyLong_Check(f)) {
        /* Raw address of a C function "double f(double)" */
        void *address = PyLong_AsVoidPtr(f);
        if (address == NULL) {
            if (!PyErr_Occurred())
                PyErr_SetString(PyExc_ValueError, "function address must not be NULL");
            return NULL;
        }
        Py_BEGIN_ALLOW_THREADS
        root = modab_core(eval_cfunc, address, p->x1, p->x2, p->atol, p->rtol, p->max_iter, &err);
        Py_END_ALLOW_THREADS
    } else if (PyCallable_Check(f)) {
        root = modab_core(eval_python, f, p->x1, p->x2, p->atol, p->rtol, p->max_iter, &err);
        if (err)
            return NULL;
    } else {
        PyErr_SetString(PyExc_TypeError,
                        "f must be a callable or the int address of a C function double(double)");
        return NULL;
    }
    return PyFloat_FromDouble(root);
}

#ifdef MODAB_FASTCALL

/* The arguments are in an array: those given by position first, then the values of those given by
   name, with the names in the tuple kwnames. Names written in a call are interned, so they are
   compared as pointers. */
static PyObject *py_find_root(PyObject *self, PyObject *const *args, Py_ssize_t nargs, PyObject *kwnames) {
    Args p = ARGS_DEFAULT;
    PyObject *o[6] = { NULL, NULL, NULL, NULL, NULL, NULL };
    Py_ssize_t nkw = kwnames == NULL ? 0 : PyTuple_Size(kwnames);
    int direct = nargs >= 3 && nargs <= 6;
    (void)self;
    if (direct) {
        for (Py_ssize_t i = 0; i < nargs; ++i)
            o[i] = args[i];

        for (Py_ssize_t k = 0; k < nkw; ++k) {
            PyObject *name = PyTuple_GetItem(kwnames, k);
            int i = name == optional_names[0] ? 3 :
                    name == optional_names[1] ? 4 :
                    name == optional_names[2] ? 5 : -1;
            if (i < 0 || o[i] != NULL) { /* Another name, or given twice */
                direct = 0;
                break;
            }
            o[i] = args[nargs + k];
        }
    }
    if (direct && convert_args(o, &p))
        return solve(&p);

    /* The standard parser needs a tuple and a dict */
    PyObject *result = NULL;
    PyObject *tuple = PyTuple_New(nargs);
    PyObject *dict = nkw > 0 ? PyDict_New() : NULL;
    int ok = tuple != NULL && (nkw == 0 || dict != NULL);
    for (Py_ssize_t i = 0; ok && i < nargs; ++i) {
        Py_INCREF(args[i]);
        ok = PyTuple_SetItem(tuple, i, args[i]) == 0; /* Takes over the reference, also if it fails */
    }
    for (Py_ssize_t k = 0; ok && k < nkw; ++k)
        ok = PyDict_SetItem(dict, PyTuple_GetItem(kwnames, k), args[nargs + k]) == 0;

    if (ok && parse_args(tuple, dict, &p))
        result = solve(&p); /* The tuple keeps f alive */

    Py_XDECREF(tuple);
    Py_XDECREF(dict);
    return result;
}

#else

static PyObject *py_find_root(PyObject *self, PyObject *args, PyObject *kwargs) {
    Args p = ARGS_DEFAULT;
    PyObject *o[6] = { NULL, NULL, NULL, NULL, NULL, NULL };
    Py_ssize_t nargs = PyTuple_Size(args);
    int direct = nargs >= 3 && nargs <= 6;
    (void)self;
    if (direct) {
        for (Py_ssize_t i = 0; i < nargs; ++i)
            o[i] = PyTuple_GetItem(args, i);

        Py_ssize_t left = kwargs == NULL ? 0 : PyDict_Size(kwargs);
        for (int i = 3; i < 6 && left > 0; ++i) {
            PyObject *value = PyDict_GetItemWithError(kwargs, optional_names[i - 3]);
            if (value != NULL) {
                if (o[i] != NULL) /* Given twice */
                    break;

                o[i] = value;
                --left;
            } else if (PyErr_Occurred()) {
                PyErr_Clear();
                break;
            }
        }
        direct = left == 0; /* Otherwise there are other names, or one of the above */
    }
    if (!(direct && convert_args(o, &p)) && !parse_args(args, kwargs, &p))
        return NULL;

    return solve(&p);
}

#endif

static PyObject *py_get_evaluation_count(PyObject *self, PyObject *unused) {
    (void)self; (void)unused;
    return PyLong_FromLong(evaluation_count);
}

static PyMethodDef modab_methods[] = {
    {"find_root", (PyCFunction)(void (*)(void))py_find_root,
#ifdef MODAB_FASTCALL
     METH_FASTCALL | METH_KEYWORDS,
#else
     METH_VARARGS | METH_KEYWORDS,
#endif
     "find_root(f, x1, x2, atol=1e-14, rtol=1e-14, max_iter=200)\n--\n\n"
     "Find the root of f(x) = 0 within the interval [x1, x2], using an improved\n"
     "version of the Modified Anderson-Bjork method.\n\n"
     "Parameters\n"
     "----------\n"
     "f : callable or int\n"
     "    A continuous function of one variable, or the address (int) of a\n"
     "    compiled C function double f(double), e.g. numba.cfunc(...).address.\n"
     "    A compiled function is called directly, without any Python overhead.\n"
     "x1, x2 : float\n"
     "    Bracket interval endpoints; f(x1) and f(x2) must have opposite signs.\n"
     "atol, rtol : float, optional\n"
     "    Absolute and relative tolerances (default: 1e-14).\n"
     "max_iter : int, optional\n"
     "    Maximum number of iterations (default: 200).\n\n"
     "Returns\n"
     "-------\n"
     "float\n"
     "    The root, or NaN if no root is found, the input is invalid or f(x1) and\n"
     "    f(x2) have the same sign.\n"
     "    Exceptions raised by f are propagated to the caller."},
    {"get_evaluation_count", py_get_evaluation_count, METH_NOARGS,
     "get_evaluation_count()\n--\n\n"
     "Number of function evaluations from the last find_root call."},
    {NULL, NULL, 0, NULL}
};

static struct PyModuleDef modab_module = {
    PyModuleDef_HEAD_INIT, "_modab", "Native modAB root finder.", -1, modab_methods
};

PyMODINIT_FUNC PyInit__modab(void) {
    static const char *const names[3] = {"atol", "rtol", "max_iter"};
    for (int i = 0; i < 3; ++i) {
        if (optional_names[i] == NULL)
            optional_names[i] = PyUnicode_InternFromString(names[i]);

        if (optional_names[i] == NULL)
            return NULL;
    }
    return PyModule_Create(&modab_module);
}
