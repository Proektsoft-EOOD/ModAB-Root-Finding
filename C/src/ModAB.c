#include <math.h>
#include <float.h>
#include <stdbool.h>

// Cross-platform export macro
#ifdef _WIN32
    #define EXPORT __declspec(dllexport)
#else
    #define EXPORT __attribute__((visibility("default")))
#endif

// The helpers of the solver are always inlined, as in C#. With "inline" alone, Clang leaves them
// as calls, which makes the solver about 4 % slower.
#if defined(_MSC_VER)
    #define FORCE_INLINE static __forceinline
#elif defined(__GNUC__) || defined(__clang__)
    #define FORCE_INLINE static inline __attribute__((always_inline))
#else
    #define FORCE_INLINE static inline
#endif

// Static variable to store evaluation count
static int evaluation_count = 0;

// Function to get the evaluation count
EXPORT int get_evaluation_count(void) {
    return evaluation_count;
}

// This is the C form of the reference implementation in C#/Root/Solvers/RModAB.cs.
// The helpers below have the same names and the same order of operations there, so
// both versions evaluate f at the same points.

typedef struct {
    double x, y;
} Node;

// Swaps two nodes
FORCE_INLINE void swap_nodes(Node *p, Node *q) {
    Node t = *p;
    *p = *q;
    *q = t;
}

// Evaluates f(x) and counts the call, so the count is exact on every exit path
static inline double eval(double (*f)(double), double x) {
    ++evaluation_count;
    return f(x);
}

// Returns true only when both values have the same non-zero sign.
// Comparisons with NaN are false, so NaN must be rejected separately.
static inline bool same_sign(double x, double y) {
    return (x < 0.0 && y < 0.0) || (x > 0.0 && y > 0.0);
}

// Checks if x is within the bracket, ends included. The order of a and b does not matter.
// False for NaN.
FORCE_INLINE bool is_inside(double x, Node a, Node b) {
    return a.x < b.x ? 
        a.x <= x && x <= b.x: 
        b.x <= x && x <= a.x;
}

// Closing step: x falls within eps/2 of an end of the bracket. Step inside from that end, to
// get to the other side of the root. At b, the step is eps/2. Returns an end of the bracket
// if there are no numbers inside.
FORCE_INLINE double closing_step(double x, Node a, Node b, Node a0, double eps, double *threshold) {
    double h = 0.5 * eps;
    double dx = a.x - b.x;
    if (fabs(x - a.x) <= h) {
        // At the retained end a, it is the step of the secant through a and the point dropped
        // beyond it, if that is longer and ends at least eps/2 before b. Otherwise only a step
        // that falls on a itself is moved.
        double u = fabs(a.x - a0.x) * (fabs(a.y) / (fabs(a0.y) - fabs(a.y)));
        bool is_longer = u > h && u < fabs(dx) - h;
        if (!is_longer && x != a.x)
            return x;

        x = a.x - copysign(is_longer ? u : h, dx);
        if (eps < *threshold) // If a is just flat: bisect
            *threshold = eps;
    } else {
        x = b.x + copysign(h, dx);
    }
    if (x != a.x && x != b.x)
        return x;

    // eps/2 is lost to rounding: take the next number inside
    return nextafter(x, x == a.x ? b.x : a.x);
}

// Compares the midpoint value y3 with that of the chord. The more symmetric the bracket, the
// larger the allowed deviation. Infinite values fail the test.
FORCE_INLINE bool is_near_linear(double y1, double y2, double y3, double margin) {
    double dy = y2 - y1;
    double ym = 0.5 * (y1 + y2);
    double r = 1.0 - fabs(ym / dy);
    double k = margin * r * r;
    return isfinite(dy) &&
           fabs(ym - y3) < k * fabs(ym) + k * fabs(y3);
}

// Root of f(x) = (x - r)/(p*x^2 + q*x + s) through a, b (with the weight of a) and the dropped
// points a0, b0. A point at infinity turns it into the 3-point model with p = 0. Distances
// are relative to the bracket width and ordinates to fa - fb, so the scale does not matter.
FORCE_INLINE double rational_step(Node a, Node b, Node a0, Node b0, double weight) {
    double fa = a.y * weight;
    double fb = b.y;
    if (fabs(fa) < fabs(fb)) { // Measure from the end with the smaller ordinate
        swap_nodes(&a, &b);
        swap_nodes(&a0, &b0);
        double t = fa; fa = fb; fb = t;
    }
    double w = a.x - b.x;
    double k = 1.0 / (fa - fb);
    double yb = fb * k; // Within [-1/2, 0)
    double step = w * yb; // The secant step. It cannot overflow.
    if (!isnormal(yb)) { // fa - fb or fb * k is out of range
        if (k == 0.0) // fa - fb is infinite: halve the ordinates. An infinite one gives bisection.
            return isinf(fa) ? NAN : b.x - w * (0.5 * fb / (0.5 * fa - 0.5 * fb));

        if (!isfinite(k)) // fa - fb is subnormal: plain secant
            return b.x - w * (fb / (fa - fb));

        double t = w * k; // fb * k has underflowed: multiply by the width first
        if (isfinite(t))
            step = t * fb;
    }
    double u = w / (b.x - b0.x);
    double v = w / (a0.x - a.x); // 0 for a point at infinity
    double dy = a.y - b.y;
    double db = dy - (b.y - b0.y) * u;
    double da = (a0.y - a.y) * v - dy;
    // The curvature does not change sign: da and db have the same sign
    if (u == 0.0 || v == 0.0 || same_sign(da, db)) {
        double ya = fa * k;
        double ya0 = a0.y * k;
        double yb0 = b0.y * k;
        double A = ya0 * u * (1.0 + v);
        double B = yb0 * v * (1.0 + u);
        double dya = ya - ya0;
        // The step in units of the secant step
        double s = -(B * dya * (1.0 + v) + A * (ya - yb0)) /
                    (B * (yb * dya * v + ya0) + A * (ya * (yb0 - yb) * u + yb0));
        if (isfinite(s))
            step *= s < 0.3 ? 0.3 : s > 1.7 ? 1.7 : s;
    }
    return b.x - step;
}

// Finds the root of "f(x) = 0" within the interval [x1, x2]
// with the specified precisions - absolute: aTol and relative: rTol,
// using the rational version of the modified Anderson-Bjorck method (RModAB).
// It combines bisection, Anderson-Bjorck and rational interpolation:
//     Ganchovski, N.; Smith, O.; Rackauckas, C.; Tomov, L.; Traykov, A.
//     Improvements to the Modified Anderson-Bjorck (modAB) Root-Finding Algorithm.
//     Algorithms 2026, 19, 332. https://doi.org/10.3390/a19050332
// f(x) must be continuous and sign(f(x1)) != sign(f(x2)).
// Returns NAN if the input is invalid, f(x) is NaN or the tolerance is not reached
// within maxIter iterations.
EXPORT double modAB_find_root(double (*f)(double), double x1, double x2, double aTol, double rTol, int maxIter) {
    evaluation_count = 0;
    // Written so that NaN fails too
    if (!(isfinite(x1) && isfinite(x2) && isfinite(aTol) && isfinite(rTol) && aTol >= 0.0 && rTol >= 0.0))
        return NAN;

    // The bracket: b is the point evaluated last and a is the opposite end
    Node a, b;
    a.x = x1 < x2 ? x1 : x2;
    b.x = x1 < x2 ? x2 : x1;
    a.y = eval(f, a.x);
    if (a.y == 0.0) return a.x;
    b.y = eval(f, b.x);
    if (b.y == 0.0) return b.x;
    if (isnan(a.y) || isnan(b.y) || same_sign(a.y, b.y))
        return NAN; // No sign change - no root guaranteed

    // The points dropped last beyond a and b. A side that has none yet takes it at infinity.
    Node a0 = { -INFINITY, a.y }, b0 = { INFINITY, b.y };
    bool is_ab = false;
    double weight = 1.0; // Anderson-Bjorck weight of a. The latest point b is never scaled.
    double margin = 1.0; // Reduces the deviation allowed by the switching test: halved on each return to bisection
    double threshold = 0.0; // Bracket width that bisection would have reached, times 4
    int slow_steps = 0; // Steps in a row that lag behind, with the residual dropping 4 times
    int fast_steps = 0; // The same, dropping 42 times
    for (int i = 1; i <= maxIter; ++i) {
        double x = 0.5 * a.x + 0.5 * b.x; // Evaluate bracket midpoint
        if (is_ab) {
            double xs = rational_step(a, b, a0, b0, weight);
            if (is_inside(xs, a, b))
                x = xs;
            // Otherwise, the step has overflowed or underflowed: keep the midpoint
        }
        double eps = aTol + rTol * fabs(x);
        double width = fabs(a.x - b.x);
        if (width <= eps)
            return x;

        double h = 0.5 * eps;
        double da = fabs(x - a.x), db = fabs(x - b.x);
        bool closing = (da < db ? da : db) <= h; // A single branch
        if (closing) {
            x = closing_step(x, a, b, a0, eps, &threshold);
            if (x == a.x || x == b.x) // There are no numbers left inside the bracket
                break;
        }
        double y = eval(f, x);
        if (!(fabs(y) > 0.0)) // Exit on zero or NaN with a single branch on the hot path
            return y == 0.0 ? x : NAN;

        bool switching = !is_ab && is_near_linear(a.y, b.y, y, margin);
        if ((b.y < 0.0) == (y < 0.0)) { // The same sign: neither of them is zero or NaN
            if (is_ab) { // a is retained once more: Anderson-Bjorck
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
            is_ab = true;
            threshold = width < DBL_MAX ? width : DBL_MAX;
        } else if (is_ab) {
            // Return to bisection if the bracket lags behind, unless the residual drops 42
            // times for up to 7 steps, or 4 times for up to 3 steps. A closing step that lags
            // behind always returns. Each return makes the next switch stricter.
            if (fabs(b.x - a.x) <= threshold) {
                slow_steps = fast_steps = 0;
            } else {
                // The smaller residual of the bracket before this step. Its ends are now a and b0.
                double ya = fabs(a.y), yb = fabs(b0.y);
                double y_min = ya < yb ? ya : yb;
                double y_abs = fabs(y);
                if (closing ||
                    !((42.0 * y_abs < y_min && ++fast_steps <= 7) ||
                      (4.0 * y_abs < y_min && ++slow_steps <= 3))) {
                    is_ab = false;
                    weight = 1.0;
                    margin *= 0.5;
                    slow_steps = fast_steps = 0;
                }
            }
            threshold *= 0.5;
        }
    }
    // Out of iterations, or of numbers inside the bracket. The tolerance is out of reach,
    // unless the end that is larger in size meets it.
    double x_max = fabs(a.x) > fabs(b.x) ? a.x : b.x;
    return fabs(a.x - b.x) <= aTol + rTol * fabs(x_max) ? x_max : NAN;
}