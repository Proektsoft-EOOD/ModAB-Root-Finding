/*
 * Native CPython extension for PyModAB.
 *
 * Implements the modAB algorithm directly as a Python extension module, so that
 * Python callables are invoked through the C API instead of a ctypes/libffi
 * trampoline, and exceptions raised in f(x) propagate to the caller.
 * A raw C function pointer "double f(double)" (e.g. numba cfunc .address) can
 * also be passed as an int, in which case no Python code runs during the solve.
 *
 * Built against the Limited API (abi3), so one binary per platform serves all
 * Python versions >= 3.8.
 */
#define PY_SSIZE_T_CLEAN
#include <Python.h>
#include <math.h>
#include <float.h>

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
    PyObject *yo = PyObject_Vectorcall((PyObject *)ctx, &xo, 1, NULL);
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
   as calls, which makes the solver about 4 % slower. */
#if defined(_MSC_VER)
    #define FORCE_INLINE static __forceinline
#elif defined(__GNUC__) || defined(__clang__)
    #define FORCE_INLINE static inline __attribute__((always_inline))
#else
    #define FORCE_INLINE static inline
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
                    (B * (yb * dya * v + ya0) +
                     A * (ya * (yb0 - yb) * u + yb0));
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

        int switching = !is_ab && is_near_linear(a.y, b.y, y, margin);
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
            threshold = width < DBL_MAX ? width : DBL_MAX;
        } else if (is_ab) {
            /* Return to bisection if the bracket lags behind, unless the residual drops 42
               times for up to 7 steps, or 4 times for up to 3 steps. A closing step that lags
               behind always returns. Each return makes the next switch stricter. */
            if (fabs(b.x - a.x) <= threshold) {
                slow_steps = fast_steps = 0;
            } else {
                /* The smaller residual of the bracket before this step. Its ends are now a and b0. */
                double ya = fabs(a.y), yb = fabs(b0.y);
                double y_min = ya < yb ? ya : yb;
                double y_abs = fabs(y);
                if (closing ||
                    !((42.0 * y_abs < y_min && ++fast_steps <= 7) ||
                      (4.0 * y_abs < y_min && ++slow_steps <= 3))) {
                    is_ab = 0;
                    weight = 1.0;
                    margin *= 0.5;
                    slow_steps = fast_steps = 0;
                }
            }
            threshold *= 0.5;
        }
    }
    /* Out of iterations, or of numbers inside the bracket. The tolerance is out of reach,
       unless the end that is larger in size meets it. */
    double x_max = fabs(a.x) > fabs(b.x) ? a.x : b.x;
    return fabs(a.x - b.x) <= aTol + rTol * fabs(x_max) ? x_max : NAN;
}

#undef EVAL

static PyObject *py_find_root(PyObject *self, PyObject *args, PyObject *kwargs) {
    static char *kwlist[] = {"f", "x1", "x2", "atol", "rtol", "max_iter", NULL};
    PyObject *f;
    double x1, x2, atol = 1e-14, rtol = 1e-14;
    int max_iter = 200;
    (void)self;

    if (!PyArg_ParseTupleAndKeywords(args, kwargs, "Odd|ddi:find_root", kwlist,
                                     &f, &x1, &x2, &atol, &rtol, &max_iter))
        return NULL;

    int err = 0;
    double root;
    if (PyLong_Check(f)) {
        /* Raw address of a C function "double f(double)" */
        void *p = PyLong_AsVoidPtr(f);
        if (p == NULL) {
            if (!PyErr_Occurred())
                PyErr_SetString(PyExc_ValueError, "function address must not be NULL");
            return NULL;
        }
        Py_BEGIN_ALLOW_THREADS
        root = modab_core(eval_cfunc, p, x1, x2, atol, rtol, max_iter, &err);
        Py_END_ALLOW_THREADS
    } else if (PyCallable_Check(f)) {
        root = modab_core(eval_python, f, x1, x2, atol, rtol, max_iter, &err);
        if (err)
            return NULL;
    } else {
        PyErr_SetString(PyExc_TypeError,
                        "f must be a callable or the int address of a C function double(double)");
        return NULL;
    }
    return PyFloat_FromDouble(root);
}

static PyObject *py_get_evaluation_count(PyObject *self, PyObject *unused) {
    (void)self; (void)unused;
    return PyLong_FromLong(evaluation_count);
}

static PyMethodDef modab_methods[] = {
    {"find_root", (PyCFunction)(void (*)(void))py_find_root, METH_VARARGS | METH_KEYWORDS,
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
    return PyModule_Create(&modab_module);
}
