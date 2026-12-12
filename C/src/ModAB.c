#include <math.h>
#include <stdbool.h>

// Cross-platform export macro
#ifdef _WIN32
    #define EXPORT __declspec(dllexport)
#else
    #define EXPORT __attribute__((visibility("default")))
#endif

// Static variable to store evaluation count
static int evaluation_count = 0;

// Function to get the evaluation count
EXPORT int get_evaluation_count(void) {
    return evaluation_count;
}

// ---------------------------------------------------------------------------
// Shared safeguards
//
// These helpers carry the overflow/NaN postconditions that the bracketing
// solvers rely on. They are the C form of the reference implementation in
// C#/Root/Node.cs and C#/Root/Solvers/{Solver,RModAB}.cs, so a change to the
// numerics belongs in one place per language rather than inline in the solver.
// ---------------------------------------------------------------------------

// Returns true only when both values have the same non-zero sign.
// Comparisons with NaN are false, so a caller must reject NaN before using this
// predicate to update a bracket.
static inline bool same_sign(double x, double y) {
    return (x < 0.0 && y < 0.0) || (x > 0.0 && y > 0.0);
}

// Midpoint without first forming x1 + x2, which can overflow for finite
// endpoints of the same sign. For finite ordered endpoints the result lies in
// the closed bracket, so callers need no extra clamp.
static inline double safe_midpoint(double x1, double x2) {
    return 0.5 * x1 + 0.5 * x2;
}

// Safeguarded false-position/secant point for an ordered bracket [x1, x2].
//
// The textbook formula (x1*y2 - x2*y1) / (y2 - y1) may overflow although the
// mathematical intersection is finite. With opposite-sign ordinates, writing
// a = |y1| and b = |y2| gives the equivalent convex combination
//
//     x = (b/(a+b))*x1 + (a/(a+b))*x2,
//
// whose weights lie in [0, 1] and sum to 1. This helper owns the complete
// postcondition every caller needs: the returned point is finite and lies in
// [x1, x2]. Where the secant geometry cannot deliver that, the safe midpoint is
// returned instead.
static inline double safe_secant(double x1, double y1, double x2, double y2) {
    double a = fabs(y1);
    double b = fabs(y2);
    double den = a + b;

    // One test on the denominator covers every unusable case: a NaN ordinate
    // propagates into it, two zero ordinates make it zero, and an infinite
    // ordinate or an overflowing sum makes it infinite. A zero magnitude does
    // NOT indicate a root here, because the ordinates may be Anderson-Bjorck
    // auxiliary values, so bisection is the safe and neutral fallback.
    if (!(den > 0.0))
        return safe_midpoint(x1, x2);

    if (isinf(den)) {
        // An infinite ordinate carries no usable slope. Otherwise a + b merely
        // overflowed, and halving both restores it without changing the ratio
        // that defines the weights.
        if (isinf(a) || isinf(b))
            return safe_midpoint(x1, x2);
        a *= 0.5;
        b *= 0.5;
        den = a + b;
    }

    double x = (b / den) * x1 + (a / den) * x2;

    // In exact arithmetic the convex combination is strictly inside the
    // bracket; the projection only corrects a possible last-ulp excursion.
    return x < x1 ? x1 : (x > x2 ? x2 : x);
}

// The Anderson-Bjorck contraction factor for the ordinate that did not move.
static inline double ab_factor(double y3, double y_moved) {
    double m = 1.0 - y3 / y_moved;
    return m > 0.0 ? m : 0.5;
}

// Root of the linear-fractional model  f(x) = (x - r) / (p*x + q)  through the bracket
// (x1, y1), (x2, y2) and a third point (x3, f3) outside it. The bracket ordinates are the
// A&B-corrected residuals and f3 is the true residual of the dropped endpoint. The model fits
// both nearly-quadratic shapes and functions with a pole; for a straight line it gives the
// secant point. With w = x2 - x1, u = x3 - x1 and the residuals relative to y2,
// q1 = y1/y2 and q3 = f3/y2 (so the step does not depend on the scale of f), and
// c = 1 - q1 > 1, the root is
//     r = x1 + t,   t = w*u*q1*(q3 - 1) / (w*(q3 - q1) - u*q3*c),
// two divisions per step, 1/y2 and this one. The A&B secant point is xs = x1 - w*q1/c and
// its distance to the nearer endpoint is d = w*min(|q1|, 1)/c. The step is kept within
// 0.7*d of xs (on a plateau the model degenerates towards a step function), so it stays
// at least 0.3*d inside the bracket. Multiplied by c, the test reads
//     |t*c + w*q1| <= 0.7*w*min(|q1|, 1),
// with no division. A step outside it is clamped to xs +- 0.7*d on the side the model
// points to; this did better than the A&B secant in randomized-bracket tests and on
// 200,000 random functions, where factors 0.6 to 0.9 differed little.
// A non-finite 1/y2 (a zero or subnormal y2) or a non-finite t (overflow in its terms, or a
// NaN third point when no endpoint was dropped on that side yet) falls back to the A&B
// secant. A step that rounds onto x2 returns x2. Its residual is already stored, so the
// caller reuses it instead of evaluating f; the closing step may first move the point to
// x2 - epsx/2.
static inline double rational_step(double x1, double y1, double x2, double y2,
                                   double x3, double f3) {
    double k = 1.0 / y2;
    if (!isfinite(k))
        return safe_secant(x1, y1, x2, y2);

    double q1 = y1 * k, q3 = f3 * k;
    double c = 1.0 - q1;
    double w = x2 - x1, u = x3 - x1;
    double t = w * u * q1 * (q3 - 1.0) / (w * (q3 - q1) - u * q3 * c);
    if (!isfinite(t))
        return safe_secant(x1, y1, x2, y2);

    double a = fabs(q1);
    double lim = 0.7 * (a < 1.0 ? w * a : w); // c * 0.7 * d
    double dev = t * c + w * q1;              // c * (x - xs)
    if (fabs(dev) > lim) // Clamp: t = ts +- 0.7*d
        t = (copysign(lim, dev) - w * q1) / c;

    double x = x1 + t;
    // Rounding can put x on x2 when the bracket is a few ulps wide.
    return x < x2 ? x : x2;
}

// Root of the model  f(x) = (x - r) / (p*x^2 + q*x + s)  through the bracket (x1, y1), (x2, y2)
// and the endpoints dropped on each side, (xl, fl) left of it and (xr, fr) right of it. The
// bracket ordinates are the A&B-corrected residuals and fl, fr are true residuals, as in
// rational_step. The model contains the 3-point one (p = 0) and the secant, so it is exact
// for them too. Through the four latest iterates such a model has order 1.928
// (t^4 = t^3 + t^2 + t + 1) against 1.839 for three; here the dropped endpoints can be older.
// With h = 1/f, the condition that (x - r)*h is a quadratic gives
//     r = x1 + h[x2, xl, xr] / h[x1, x2, xl, xr].
// The root does not change when all h are multiplied by one factor. With the residuals
// relative to y2 as in rational_step (q1 = y1/y2, ql = fl/y2, qr = fr/y2, c = 1 - q1) and h
// multiplied by q1*ql*qr, every h becomes a product of q's and needs no division. With the
// distances u = (x1 - xl)/w and v = (xr - x2)/w in units of w = x2 - x1, this is r = x1 + t,
//     A = qr*(ql*c*u + ql - q1),   B = ql*(q1*(1 - qr) + qr*c*v),
//     C = q1*(ql*(1 - qr)*(1 + u) + qr*(1 - ql)*v),
//     t = w*C*u*(1 + v) / (B*u*(1 + u) + A*v*(1 + v)),
// where -A and B are the left and right second divided differences of h, scaled. Three
// divisions: 1/y2 and 1/w, which are independent, and the one for t. The distances are taken
// in units of w so that the products of up to four of them do not underflow or overflow for
// brackets far from 1 in size (with w itself, the step broke when x was scaled by 2^+-300).
// The step is clamped as in rational_step, within 0.7 of the distance from the A&B secant
// point to the nearer endpoint.
// On the 101 benchmark problems (C#): 1844 evaluations against 1870 with three points; on
// 200,000 random functions -0.76 %, with no failures, and on random sub-brackets -1.2 %.
// A non-finite 1/y2 or t (a zero or subnormal y2 after A&B scaling, or overflow) falls back
// to the A&B secant.
// The dropped endpoints can lie from 1e-16 to 1e15 bracket widths away (u, v). A point very
// close to the bracket makes the divided difference sensitive to errors in f, but the 3-point
// step has the same exposure through the same point, and the clamp bounds the damage; a very
// distant point fixes only the model's far-field behaviour (p -> 0 as xr -> infinity while
// f(xr) stays away from 0), so the step tends to the 3-point one through the other dropped
// endpoint. Guards that skip such points (u or v outside [1e-8, inf), [1e-4, inf), [0, 1e4],
// [1e-6, 1e6], ...) were neutral or worse on the benchmark, on random brackets and functions,
// and on the benchmark with noise of 1e-14 to 1e-8 added to f.
static inline double rational_step4(double x1, double y1, double x2, double y2,
                                    double xl, double fl, double xr, double fr) {
    double k = 1.0 / y2;
    if (!isfinite(k))
        return safe_secant(x1, y1, x2, y2);

    double q1 = y1 * k, ql = fl * k, qr = fr * k;
    double c = 1.0 - q1;
    double w = x2 - x1;
    double s = 1.0 / w;
    double u = (x1 - xl) * s, v = (xr - x2) * s;
    double A = qr * (ql * c * u + (ql - q1));
    double qr1 = 1.0 - qr, u1 = 1.0 + u, v1 = 1.0 + v;
    double B = ql * (q1 * qr1 + qr * c * v);
    double C = q1 * (ql * qr1 * u1 + qr * (1.0 - ql) * v);
    double t = w * C * u * v1 / (B * u * u1 + A * v * v1);
    if (!isfinite(t))
        return safe_secant(x1, y1, x2, y2);

    double a = fabs(q1);
    double lim = 0.7 * (a < 1.0 ? w * a : w); // c * 0.7 * d, see rational_step
    double dev = t * c + w * q1;              // c * (x - xs)
    if (fabs(dev) > lim)
        t = (copysign(lim, dev) - w * q1) / c;

    double x = x1 + t;
    return x < x2 ? x : x2;
}

// True if the second divided differences on the left (xl, x1, x2) and on the right
// (x1, x2, xr) have opposite signs: an inflection within the bracket, where a model with
// one-signed curvature does worse than the secant. Scaled by positive factors, they are
//     pl = (f2 - f1)*(x1 - xl) - (f1 - fl)*(x2 - x1),
//     pr = (fr - f2)*(x2 - x1) - (f2 - f1)*(xr - x2),
// so only their signs are compared, with no division or product of the two.
// False when xl or xr is NaN (no endpoint dropped on that side yet).
static inline int curvature_changes_sign(double xl, double fl, double x1, double f1,
                                         double x2, double f2, double xr, double fr) {
    double df = f2 - f1, w = x2 - x1;
    double pl = df * (x1 - xl) - (f1 - fl) * w;
    double pr = (fr - f2) * w - df * (xr - x2);
    return (pl < 0.0 && pr > 0.0) || (pl > 0.0 && pr < 0.0);
}

// Evaluates f(x) and counts the call, so the count is exact on every exit path
static inline double eval(double (*f)(double), double x) {
    ++evaluation_count;
    return f(x);
}

static inline void swap(double *a, double *b) {
    double c = *a;
    *a = *b;
    *b = c;
}

// Finds the root of "F(x) = 0" within the interval [x1, x2]
// with the specified precisions - absolute: aTol and relative: rTol,
// using an improved version of the modified Anderson Bjork's method:
//     Ganchovski, N.; Smith, O.; Rackauckas, C.; Tomov, L.; Traykov, A.
//     Improvements to the Modified Anderson-Bjorck (modAB) Root-Finding Algorithm.
//     Algorithms 2026, 19, 332. https://doi.org/10.3390/a19050332
// Additional fixes proposed by L. Tomov are included in this version:
//     1. The secant point is clamped to the interval [x1, x2] before the X-convergence exit
//     2. The original function values y1 and y2 (without A&B corrections)
//        are stored for later use in bisection fallback
// The A&B phase adds two changes:
//     1. Rational correction: the A&B secant is corrected for curvature by a 4-point rational
//        model through the A&B-corrected bracket and the endpoints last dropped on each side
//        (3 points, with the endpoint most recently dropped, while one side has none yet),
//        with the step kept within 0.7 of the distance from the A&B secant point to the
//        nearer endpoint. The plain A&B secant is used when the curvature changes sign
//        within the bracket.
//     2. Closing step: an A&B point is kept at least epsx/2 away from the endpoint that was
//        just evaluated, so that one-sided convergence still closes the bracket.
// The overflow- and NaN-safe form of the interpolation lives in the shared
// safeguards above; the switching test is written so that it cannot overflow.
// F(x) must be continuous and sign(F(x1)) != sign(F(x2))
EXPORT double modAB_find_root(double (*f)(double), double x1, double x2, double aTol, double rTol, int maxIter) {
    evaluation_count = 0;
    if (x1 > x2) // Ensure x1 < x2
        swap(&x1, &x2);

    double y1 = eval(f, x1);
    if (y1 == 0.0) return x1;
    double y2 = eval(f, x2);
    if (y2 == 0.0) return x2;

    // NaN has no usable sign, and same_sign is false for it, so it must
    // be rejected before the predicate is used to update a bracket.
    if (isnan(y1) || isnan(y2) || same_sign(y1, y2))
        return NAN; // No sign change - no root guaranteed

    bool bisection = true;
    int side = 0; // -1 for left, 1 for right, 0 for none
    double threshold = x2 - x1; // Bisection fallback threshold
    double f1 = y1, f2 = y2; // True residuals, kept unmodified by A&B corrections
    const double C = 2.0; // Safety factor
    // A switching bisection whose midpoint reduces the residual of the replaced endpoint by less
    // than 1 % lies on a plateau; the first A&B step is then not rescaled.
    const double PLATEAU_RATIO = 0.99;
    // Each return from A&B to bisection halves the margin of the switching test, so that
    // borderline switches are rejected after unsuccessful A&B phases.
    double margin = 1.0;
    const int MAX_RESIDUAL_STEPS = 3; // Max consecutive A&B steps kept by a 4x residual reduction alone
    int residualSteps = 0;
    int last = 0; // Endpoint set by the last evaluation: 1 = x1, -1 = x2, 0 = none
    double xl = NAN, fl = NAN, xr = NAN, fr = NAN; // Last endpoints dropped on each side
    for (int i = 1; i <= maxIter; ++i) {
        double dx = x2 - x1; // Bracket width
        double x3, epsx;
        if (bisection) {
            x3 = safe_midpoint(x1, x2);
            epsx = aTol + rTol * fabs(x3);
        } else {
            // Rational correction through both dropped endpoints (4 points), or through the
            // one dropped by the last update while the other side has none yet (3 points),
            // or the A&B secant when the curvature changes sign within the bracket. A missing
            // endpoint is NaN, which fails the curvature test and the 3-point step, so it
            // needs no check of its own there. The 4-point model can follow an inflection,
            // but using it across one (even with a tighter clamp) helped atan/tanh/cubic by
            // 1-2 % and cost more on sign(x)|x|^q roots and on random sub-brackets.
            if (curvature_changes_sign(xl, fl, x1, f1, x2, f2, xr, fr))
                x3 = safe_secant(x1, y1, x2, y2);
            else if (!isnan(xl) && !isnan(xr))
                x3 = rational_step4(x1, y1, x2, y2, xl, fl, xr, fr);
            else
                x3 = last == 1 ? rational_step(x1, y1, x2, y2, xl, fl)
                               : rational_step(x1, y1, x2, y2, xr, fr);
            epsx = aTol + rTol * fabs(x3);
            // Closing step: when A&B converges from one side, its next point lands within epsx/2
            // of the endpoint just evaluated and the bracket does not shrink. A step of epsx/2
            // towards the far side then crosses the root and closes the bracket.
            double h = 0.5 * epsx;
            if (last == 1) {
                if (x3 - x1 < h && x1 + h < x2) x3 = x1 + h;
            } else if (x2 - x3 < h && x2 - h > x1) {
                x3 = x2 - h;
            }
        }
        // Check for x-convergence
        if (dx <= epsx) return x3;
        double y3;
        bool switching = false; // This bisection switches to A&B
        if (bisection) {
            y3 = eval(f, x3);
            double dy = f2 - f1;
            if (isfinite(dy)) { // Avoids overflow in the calculations below
                double ym = (f1 + f2) * 0.5; // Ordinate of chord at midpoint; f1, f2 have opposite signs
                double r = 1.0 - fabs(ym / dy); // Symmetry factor
                double k = r * r; // Deviation factor
                // Check if function is close enough to straight line.
                // k*|ym| + k*|y3| cannot overflow; an infinite y3 fails the test.
                if (fabs(ym - y3) < (k * fabs(ym) + k * fabs(y3)) * margin) {
                    bisection = false;
                    switching = true;
                    threshold = C * dx;
                    y1 = f1; y2 = f2; // A&B starts from the true residuals
                }
            }
        } else {
            // If x3 got clamped, reuse the true residual stored at the endpoint.
            y3 = (x3 == x1) ? f1 : 
                 (x3 == x2) ? f2 : 
                 eval(f, x3);
            threshold *= 0.5;
        }
        if (!(fabs(y3) > 0.0)) { // Exit on zero or NaN with a single branch on the hot path
            if (y3 == 0.0) return x3; // Check for y-convergence
            return NAN; // A NaN residual has no usable sign, so the bracket cannot be updated.
        }
        if (bisection)
        {
            if (same_sign(f1, y3)) {
                xl = x1; fl = f1;
                x1 = x3; f1 = y3; last = 1;
            } else {
                xr = x2; fr = f2;
                x2 = x3; f2 = y3; last = -1;
            }
        }
        else
        {
            double yl = f1, yr = f2; // True residuals of the bracket before the update
            if (same_sign(f1, y3)) {
                if (side == 1) {
                    y2 *= ab_factor(y3, y1); // Anderson-Bjork correction
                } else if (!switching || fabs(y3) <= PLATEAU_RATIO * fabs(yl)) {
                    side = 1; // A switching bisection on a plateau starts the A&B phase afresh
                }
                if (x3 != x1) { xl = x1; fl = f1; }
                x1 = x3; f1 = y1 = y3; last = 1;
            } else {
                if (side == -1) {
                    y1 *= ab_factor(y3, y2); // Anderson-Bjork correction
                } else if (!switching || fabs(y3) <= PLATEAU_RATIO * fabs(yr)) {
                    side = -1; // A switching bisection on a plateau starts the A&B phase afresh
                }
                if (x3 != x2) { xr = x2; fr = f2; }
                x2 = x3; f2 = y2 = y3; last = -1;
            }
            // Fallback if AB fails to reduce the bracket width, unless it still shrinks the residual more than 42 times
            // (2^(1074/200) = 41.4: at this rate the residual underflows within 200 steps from |y| = 1), or more than
            // 4 times for no more than MAX_RESIDUAL_STEPS consecutive steps. Near a root where |f| grows as x^2, a 4x
            // smaller residual halves the distance to the root, as bisection does.
            if (x2 - x1 > threshold) {
                double yMin = fmin(fabs(yl), fabs(yr)), ay3 = fabs(y3); // Best true residual of the bracket
                if (42.0 * ay3 < yMin) {
                    // Fast residual progress: needs no cap
                } else if (residualSteps < MAX_RESIDUAL_STEPS && 4.0 * ay3 < yMin) {
                    ++residualSteps;
                } else {
                    bisection = true;
                    side = 0;
                    margin *= 0.5;
                    residualSteps = 0;
                }
            } else {
                residualSteps = 0;
            }
        }
    }
    return NAN;
}
