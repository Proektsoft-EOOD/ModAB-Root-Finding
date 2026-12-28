"""
Edge-case tests for the shared modAB safeguards.

The benchmark suite hardly ever produces a non-finite or overflowing residual,
so the overflow/NaN branches of the helpers and of the solver are covered here.

The reference implementation is in C#/Root/Solvers/RModAB.cs.
"""
import math
import sys

INF = math.inf
NAN = math.nan

from ModAB import (modAB_root, same_sign, safe_midpoint, is_near_linear,
                   rational_step, closing_step)

passed = 0
total = 0


def ck(name, i, got, want):
    global passed, total
    total += 1
    if got == want or (isinstance(got, float) and isinstance(want, float)
                       and math.isnan(got) and math.isnan(want)):
        passed += 1
        return
    print(f"FAIL {name}[{i}]: got {got!r} want {want!r}")


def ck_near(name, got, want, tol=1e-15):
    global passed, total
    total += 1
    if abs(got - want) <= tol:
        passed += 1
        return
    print(f"FAIL {name}: got {got!r} want {want!r}")


# --- same_sign ---
ck("same_sign", 0, bool(same_sign(1.0, 2.0)), True)
ck("same_sign", 1, bool(same_sign(-1.0, -2.0)), True)
ck("same_sign", 2, bool(same_sign(1.0, -2.0)), False)
ck("same_sign", 3, bool(same_sign(-1.0, 2.0)), False)
ck("same_sign", 4, bool(same_sign(0.0, 1.0)), False)
ck("same_sign", 5, bool(same_sign(1.0, 0.0)), False)
ck("same_sign", 6, bool(same_sign(0.0, 0.0)), False)
ck("same_sign", 7, bool(same_sign(-0.0, -1.0)), False)
ck("same_sign", 8, bool(same_sign(NAN, 1.0)), False)
ck("same_sign", 9, bool(same_sign(1.0, NAN)), False)
ck("same_sign", 10, bool(same_sign(NAN, NAN)), False)
ck("same_sign", 11, bool(same_sign(INF, 1.0)), True)
ck("same_sign", 12, bool(same_sign(-INF, -1.0)), True)
ck("same_sign", 13, bool(same_sign(INF, -INF)), False)

# --- safe_midpoint ---
ck("safe_midpoint", 0, safe_midpoint(2.0, 4.0), 3.0)
ck("safe_midpoint", 1, safe_midpoint(1e+308, 1e+308), 1e+308)
ck("safe_midpoint", 2, safe_midpoint(-1e+308, 1e+308), 0.0)
ck("safe_midpoint", 3, safe_midpoint(1e+308, 1.7e+308), 1.35e+308)
ck("safe_midpoint", 4, safe_midpoint(-1.7e+308, -1e+308), -1.35e+308)
ck("safe_midpoint", 5, safe_midpoint(0.0, 1.0), 0.5)
ck("safe_midpoint", 6, safe_midpoint(-1.0, 1.0), 0.0)

# --- is_near_linear ---
ck("is_near_linear", 0, is_near_linear(-1.0, 1.0, 0.0, 1.0), False)  # 0 < 0
ck("is_near_linear", 1, is_near_linear(-1.0, 1.0, 0.5, 1.0), False)
ck("is_near_linear", 2, is_near_linear(-1.0, 3.0, 1.0, 1.0), True)
ck("is_near_linear", 3, is_near_linear(-1.0, 3.0, 2.0, 1.0), True)
ck("is_near_linear", 4, is_near_linear(-1.0, 3.0, 2.0, 0.5), False)
ck("is_near_linear", 5, is_near_linear(-1.7e308, 1.7e308, 0.0, 1.0), False)
ck("is_near_linear", 6, is_near_linear(-INF, 1.0, 1.0, 1.0), False)
ck("is_near_linear", 7, is_near_linear(-INF, INF, 1.0, 1.0), False)
ck("is_near_linear", 8, is_near_linear(-1.0, 3.0, INF, 1.0), False)


# --- rational_step without dropped points: the plain secant, overflow- and NaN-safe ---
def secant(x1, y1, x2, y2, weight=1.0):
    return rational_step(x1, y1, x2, y2, -INF, y1, INF, y2, weight)


ck("secant", 0, secant(0.0, -1.0, 1.0, 1.0), 0.5)
ck("secant", 1, secant(0.0, -1.0, 1.0, 3.0), 0.25)
ck("secant", 2, secant(0.0, -1e+308, 1.0, 1e+308), 0.5)
ck("secant", 3, secant(0.0, -1.7e+308, 1.0, 1.7e+308), 0.5)
# An infinite ordinate gives NaN, for which the solver takes the midpoint
ck("secant", 4, secant(0.0, INF, 1.0, -1.0), NAN)
ck("secant", 5, secant(0.0, -1.0, 1.0, INF), NAN)
ck("secant", 6, secant(0.0, -INF, 1.0, INF), NAN)
ck("secant", 7, secant(0.0, NAN, 1.0, 1.0), NAN)
ck("secant", 8, secant(0.0, -1e-300, 1.0, 1e+300), 0.0)
ck("secant", 9, secant(0.0, -1e+300, 1.0, 1e-300), 1.0)
ck("secant", 10, secant(1e+308, -1.0, 1.7e+308, 1.0), 1.35e+308)
ck("secant", 11, secant(0.0, -5e-324, 1.0, 5e-324), 0.5)  # Subnormal fa - fb
ck("secant", 12, secant(0.0, -1.0, 1.0, 1.0, 0.5), 1.0 / 3.0)  # Weight of a
ck("secant", 13, secant(0.0, -1.0, 1.0, 1.0, 0.0), 0.0)  # The weight has underflowed

# --- rational_step ---
# (x - 0.25)/(x + 2) through 3 points, and (x - 0.25)/(x^2 + x + 2) through 4 points
_f3 = lambda x: (x - 0.25) / (x + 2.0)
_f4 = lambda x: (x - 0.25) / (x * x + x + 2.0)
ck_near("3 points, right", rational_step(0.0, _f3(0.0), 1.0, _f3(1.0), -INF, _f3(0.0), 2.0, _f3(2.0)), 0.25)
ck_near("3 points, left", rational_step(0.0, _f3(0.0), 1.0, _f3(1.0), -1.0, _f3(-1.0), INF, _f3(1.0)), 0.25)
ck_near("4 points", rational_step(0.0, _f4(0.0), 0.5, _f4(0.5), -0.25, _f4(-0.25), 0.75, _f4(0.75)), 0.25)
ck_near("4 points, swapped", rational_step(0.5, _f4(0.5), 0.0, _f4(0.0), 0.75, _f4(0.75), -0.25, _f4(-0.25)), 0.25)
# The curvature changes sign: the plain secant
ck_near("inflection", rational_step(-1.0, -1.0, 2.0, 8.0, -2.0, -8.0, 3.0, 27.0), -2.0 / 3.0)
# The step is kept within 0.3 to 1.7 of the secant step, which is 0.5 here
ck_near("clamp, long", rational_step(0.0, -1.0, 1.0, 1.0, -INF, -1.0, 2.0, 1.0), 1.0 - 1.7 * 0.5)
ck_near("clamp, short", rational_step(0.0, -1.0, 1.0, 1.0, -INF, -1.0, 1.01, 1e6), 1.0 - 0.3 * 0.5)
# The model has no root: its denominator is 0 and the ratio is infinite. The plain secant
ck("no root", 0, rational_step(0.0, -2.0, 1.0, 2.0, -1.0, -0.25, 1.5, 16.0), 0.5)
ck("no root", 1, rational_step(0.0, -2.0, 1.0, 2.0, -0.5, -16.0, 2.0, 0.25), 0.5)

# --- closing_step ---
# At b: eps/2 inside
ck("closing_step", 0, closing_step(1.0, 0.0, -1.0, 1.0, -INF, -1.0, 0.25, 4.0), (0.875, 4.0))
# Within eps/2 of a, but not on it: kept
ck("closing_step", 1, closing_step(0.0625, 0.0, -1.0, 1.0, -INF, -1.0, 0.25, 4.0), (0.0625, 4.0))
# On a: eps/2 inside, and the threshold is lowered
ck("closing_step", 2, closing_step(0.0, 0.0, -1.0, 1.0, -INF, -1.0, 0.25, 4.0), (0.125, 0.25))
# At a: the secant step through a and the point dropped beyond it, if longer
ck("closing_step", 3, closing_step(0.0625, 0.0, -1.0, 1.0, -0.5, -2.0, 0.25, 4.0), (0.5, 0.25))
# eps/2 is lost to rounding: the next number inside, which is a when there are none
ck("closing_step", 4, closing_step(1.0, 0.0, -1.0, 1.0, -INF, -1.0, 0.0, 4.0),
   (math.nextafter(1.0, 0.0), 4.0))
ck("closing_step", 5, closing_step(1.0, math.nextafter(1.0, 0.0), -1.0, 1.0, -INF, -1.0, 0.0, 4.0),
   (math.nextafter(1.0, 0.0), 4.0))

# --- solver-level regression: x1 + x2 overflows, this returned inf before ---
total += 1
_root = modAB_root(lambda x: x * 1e-308 - 1.2, 1e308, 1.7e308, 0.0, 1e-14, 0.0, 200)
if abs(_root - 1.2e308) <= 1e-13 * 1.2e308:
    passed += 1
else:
    print(f"FAIL overflowing bracket: got {_root!r} want 1.2e308")


# --- solver-level: overflow and infinite residuals in the switching test ---
_M = 1.7976931348623157e308


def ck_root(name, f, a, b, want, rtol=1e-13):
    global passed, total
    total += 1
    got = modAB_root(f, a, b, 0.0, 1e-14, 0.0, 200)
    if abs(got - want) <= rtol * max(abs(want), 1.0):
        passed += 1
    else:
        print(f"FAIL {name}: got {got!r} want {want!r}")


# |ym| + |y3| overflows at the first midpoint while |ym - y3| is finite
ck_root("hump", lambda x: _M * (-0.2 + 1.2 * (x + 1)) if x <= 0 else _M * (1 - 0.2 * x),
        -1.0, 1.0, -5.0 / 6.0)
# f2 - f1 overflows: switching is disabled until the residuals shrink
ck_root("f2-f1 overflow", lambda x: 1.7e308 * math.tanh(10 * (x - 0.3)), -1.0, 1.0, 0.3)
# infinite residuals at one or both ends of the bracket
ck_root("inf left", lambda x: -INF if x < -0.5 else x - 0.1, -1.0, 1.0, 0.1)
ck_root("inf both", lambda x: -INF if x < -0.5 else (INF if x > 0.9 else x - 0.1),
        -1.0, 1.0, 0.1)
# subnormal residuals: AB corrections underflow towards zero
ck_root("subnormal", lambda x: 1e-300 * (x ** 3 - 0.2), -1.0, 1.0, 0.2 ** (1.0 / 3.0))

# A bracket that spans the whole range: its width overflows
ck_root("infinite width", lambda x: math.atan(x - 3.0), -1.7e308, 1.7e308, 3.0)
# The weight of the retained end, and then the residual, underflow
ck_root("tiny residuals", lambda x: 5e-324 if x > 0.3 else -5e-324, -1.0, 1.0, 0.3)


# --- solver-level: no root, or no convergence ---
ck("solver", 0, modAB_root(lambda x: x * x + 1.0, -1.0, 1.0, 0.0), NAN)  # No sign change
ck("solver", 1, modAB_root(lambda x: x, -INF, 1.0, 0.0), NAN)
ck("solver", 2, modAB_root(lambda x: x, -1.0, INF, 0.0), NAN)
ck("solver", 3, modAB_root(lambda x: x, NAN, 1.0, 0.0), NAN)
ck("solver", 4, modAB_root(lambda x: NAN if x > 0.9 else x, -1.0, 1.0, 0.0), NAN)
ck("solver", 5, modAB_root(lambda x: NAN if abs(x) < 0.5 else x, -1.0, 1.5, 0.0), NAN)
ck("solver", 6, modAB_root(lambda x: x ** 3 - 0.2, 0.0, 1.0, 0.0, maxiter=3), NAN)
# Roots at the ends, a reversed bracket, a nonzero y and a tolerance for y
ck("solver", 7, modAB_root(lambda x: x, 0.0, 1.0, 0.0), 0.0)
ck("solver", 8, modAB_root(lambda x: x, -1.0, 0.0, 0.0), 0.0)
ck_near("reversed", modAB_root(lambda x: x ** 3 - 0.2, 1.0, 0.0, 0.0), 0.2 ** (1.0 / 3.0), 1e-14)
ck_near("nonzero y", modAB_root(lambda x: x ** 3, 0.0, 3.0, 8.0), 2.0, 2e-14)
ck("ytol", 0, abs(modAB_root(lambda x: x ** 3, 0.0, 3.0, 8.0, 0.0, 1e-3) ** 3 - 8.0) <= 8e-3, True)
# Zero tolerance: stops when there are no numbers left inside the bracket
ck("no numbers left", 0, modAB_root(lambda x: x * x - 2.0, 1.0, 2.0, 0.0, 0.0), NAN)


# --- A&B keeps a few residual-only steps while the bracket lags (C#/Root.Tests/RModABTests.cs) ---
def ck_budget(xtol, budget=21):
    count = 0

    def skewed(x):
        nonlocal count
        count += 1
        q = x - 0.3
        return 0.001 * q if q < 0.0 else q * (1.0 + 10000.0 * q * q * q * q)

    ck_near(f"skewed {xtol}", modAB_root(skewed, 0.0, 1.0, 0.0, xtol), 0.3, xtol)
    ck(f"skewed {xtol}, {count} evaluations", 0, count <= budget, True)


ck_budget(1e-6)
ck_budget(1e-12)

print(f"Python edge-cases: {passed}/{total} "
      f"{'PASS' if passed == total else 'FAIL'}")
sys.exit(0 if passed == total else 1)
