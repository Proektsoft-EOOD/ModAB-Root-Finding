// modAB as published in Algorithms 2026, 19, 332 (https://doi.org/10.3390/a19050332), with the
// two later fixes: a C++ port of C#/Root/Solvers/ModAB.cs, with the same operations in the same
// order. The current method, RModAB, is not here: the benchmark compiles C/src/ModAB.c.
#pragma once

#include <cmath>
#include <limits>

namespace bench {

inline bool same_sign(double x, double y) {
    return (x < 0.0 && y < 0.0) || (x > 0.0 && y > 0.0);
}

inline double safe_midpoint(double x1, double x2) { return 0.5 * x1 + 0.5 * x2; }

inline double safe_secant(double x1, double y1, double x2, double y2) {
    double a = std::fabs(y1), b = std::fabs(y2), den = a + b;
    if (!(den > 0.0))
        return safe_midpoint(x1, x2);
    if (std::isinf(den)) {
        if (std::isinf(a) || std::isinf(b))
            return safe_midpoint(x1, x2);
        a *= 0.5;
        b *= 0.5;
        den = a + b;
    }
    double x = (b / den) * x1 + (a / den) * x2;
    return x < x1 ? x1 : x > x2 ? x2 : x;
}

template <class F>
double modab_2026(F f, double x1, double x2, double aTol, double rTol, int maxIter) {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    double y1 = f(x1), y2 = f(x2);
    if (std::isnan(y1) || std::isnan(y2) || same_sign(y1, y2))
        return nan;

    double f1 = y1, f2 = y2; // True residuals, without the Anderson-Bjorck corrections
    bool bisection = true;
    int side = 0; // -1 for left, 1 for right, 0 for none
    double threshold = x2 - x1;
    const double C = 16; // Fall back to bisection when 4 iterations behind it
    for (int i = 1; i <= maxIter; ++i) {
        double x3 = bisection ? safe_midpoint(x1, x2) : safe_secant(x1, y1, x2, y2);
        if (x2 - x1 <= aTol + rTol * std::fabs(x3))
            return x3;

        double y3;
        if (bisection) {
            y3 = f(x3);
            double ym = 0.5 * f1 + 0.5 * f2;
            double r = 1 - std::fabs(ym / (f2 - f1));
            double k = r * r;
            if (std::fabs(ym - y3) < k * (std::fabs(y3) + std::fabs(ym))) {
                bisection = false;
                threshold = (x2 - x1) * C;
            }
        } else {
            if (x3 <= x1) {
                x3 = x1;
                y3 = f1;
            } else if (x3 >= x2) {
                x3 = x2;
                y3 = f2;
            } else {
                y3 = f(x3);
            }
            threshold *= 0.5;
        }
        if (y3 == 0.0)
            return x3;
        if (std::isnan(y3))
            return nan;

        if (same_sign(y1, y3)) {
            if (side == 1) {
                double m = 1 - y3 / y1;
                y2 *= m <= 0 ? 0.5 : m;
            } else if (!bisection) {
                side = 1;
            }
            x1 = x3;
            y1 = f1 = y3;
        } else {
            if (side == -1) {
                double m = 1 - y3 / y2;
                y1 *= m <= 0 ? 0.5 : m;
            } else if (!bisection) {
                side = -1;
            }
            x2 = x3;
            y2 = f2 = y3;
        }
        if (x2 - x1 > threshold) {
            bisection = true;
            side = 0;
        }
    }
    return nan;
}

} // namespace bench
