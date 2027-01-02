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

import cymodab

# The helpers are `cdef inline` for speed; these are the test hooks.
modAB_root = cymodab.modAB_root
same_sign = cymodab.t_same_sign
is_near_linear = cymodab.t_is_near_linear
rational_step = cymodab.t_rational_step
closing_step = cymodab.t_closing_step
can_be_power = cymodab.t_can_be_power
signed_power = cymodab.t_signed_power
inverse_power = cymodab.t_inverse_power
snap_exponent = cymodab.t_snap_exponent
fit_steep_exponent = cymodab.t_fit_steep_exponent
SteepRootDetector = cymodab.t_SteepRootDetector
fit_exponent = cymodab.t_fit_exponent
refine_exponent = cymodab.t_refine_exponent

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
# The same if the ratio overflows
ck("infinite ratio", 0, rational_step(0.0, -1e-219, 1.0, 1e90, -5e4, -1e-275, 200.0, 1e107), secant(0.0, -1e-219, 1.0, 1e90))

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

# --- can_be_power ---
ck("can_be_power", 0, can_be_power(-1.0, 27.0, 1.0), True)  # Flat
ck("can_be_power", 1, can_be_power(-27.0, 1.0, -1.0), True)
ck("can_be_power", 2, can_be_power(-1.0, 3.0, 1.0), True)  # Linear
ck("can_be_power", 3, can_be_power(-1.0, 1.5, 1.0), True)  # Steep
ck("can_be_power", 4, can_be_power(-1.5, 1.0, -1.0), True)
ck("can_be_power", 5, can_be_power(-1.0, 27.0, -1.0), False)  # The root is not on the side of y3
ck("can_be_power", 6, can_be_power(-27.0, 1.0, 1.0), False)
ck("can_be_power", 7, can_be_power(-1.0, 2.0, 3.0), False)  # y3 exceeds the end on its side
ck("can_be_power", 8, can_be_power(-2.0, 1.0, -3.0), False)
ck("can_be_power", 9, can_be_power(-INF, INF, 1.0), False)

# --- signed_power and inverse_power ---
TRUE_MIN = 5e-324
ck_near("signed_power 0", signed_power(-8.0, 1.0 / 3.0, 0.0), -2.0, 1e-14)
ck_near("signed_power 1", signed_power(8.0, 3.0, math.log(4.0)), 8.0, 1e-13)  # (8/4)^3
ck("signed_power", 2, signed_power(1e-300, 12.0, 0.0), TRUE_MIN)  # Not 0: the sign is kept
ck("signed_power", 3, signed_power(-1e-300, 12.0, 0.0), -TRUE_MIN)
ck("signed_power", 4, signed_power(-INF, 3.0, 0.0), -INF)
ck("signed_power", 5, signed_power(-1e200, 3.0, 0.0), -INF)  # Overflow
ck_near("inverse_power 0", inverse_power(-8.0, 1.0 / 3.0, math.log(4.0)), -8.0, 1e-13)  # 8^(1/3)*4
ck_near("inverse_power 1", inverse_power(signed_power(1e300, 5.0, math.log(2e300)), 0.2, math.log(2e300)) / 1e300,
        1.0, 1e-13)
ck("inverse_power", 2, inverse_power(-1e-300, 12.0, 0.0), -TRUE_MIN)

# --- snap_exponent ---
ck("snap_exponent", 0, snap_exponent(3.2, 0.0, 1.0), 3.0)  # Within 10 % of an odd number
ck("snap_exponent", 1, snap_exponent(3.2, 0.0, 0.5), 0.0)  # Stricter margin
ck("snap_exponent", 2, snap_exponent(2.0, 0.0, 1.0), 2.0)  # Multiples of 1/2
ck("snap_exponent", 3, snap_exponent(2.501, 0.0, 1.0), 2.5)
ck("snap_exponent", 4, snap_exponent(2.3, 0.0, 1.0), 0.0)
ck("snap_exponent", 5, snap_exponent(2.3, 0.1, 1.0), 2.5)  # A larger error of the fit allows more

# --- fit_steep_exponent ---
# f = sign(x)*|x|^(1/3) at a = -1, b = 0.5, b0 = 2, and at a = -2, b = 0.5, b0 = 1, where q > p
cbrt = math.cbrt
ck_near("fit_steep_exponent 0", fit_steep_exponent(cbrt(4.0), cbrt(2.0), 2.0), 3.0, 6e-3)
ck_near("fit_steep_exponent 1", fit_steep_exponent(cbrt(2.0), cbrt(4.0), 1.2), 3.0, 6e-2)
ck_near("fit_steep_exponent 2", fit_steep_exponent(4.0 ** 0.1, 2.0 ** 0.1, 2.0), 10.0, 2e-2)
ck("fit_steep_exponent", 3, fit_steep_exponent(64.0, 8.0, 2.0), NAN)  # m = 3: a flat root
ck("fit_steep_exponent", 4, fit_steep_exponent(4.0, 2.0, 2.0), NAN)  # m = 1
ck("fit_steep_exponent", 5, fit_steep_exponent(4.0 ** 0.05, 2.0 ** 0.05, 2.0), NAN)  # 1/m = 20
ck("fit_steep_exponent", 6, fit_steep_exponent(0.5, 2.0, 2.0), NAN)  # Out of range
ck("fit_steep_exponent", 7, fit_steep_exponent(2.0, -1.0, 2.0), NAN)
ck("fit_steep_exponent", 8, fit_steep_exponent(2.0, 1.0, 1.0), NAN)
ck("fit_steep_exponent", 9, fit_steep_exponent(INF, 2.0, 2.0), NAN)
ck("fit_steep_exponent", 10, fit_steep_exponent(2.0, INF, 2.0), NAN)
ck("fit_steep_exponent", 11, fit_steep_exponent(NAN, 2.0, 2.0), NAN)
ck("fit_steep_exponent", 12, fit_steep_exponent(1e300, 1e-300, 2.0), NAN)  # Both powers underflow
# The error for m from 0.1 to 0.9, the root at 0, a = -1, and all b and b0 = 2*b, where p > q
steep_err = 0.0
for j in range(1, 10):
    for i in range(1, 100):
        m, xb = 0.1 * j, 1.01 + 0.1 * i
        hs = fit_steep_exponent(2.0 ** m, (1.0 / xb) ** m, (2.0 * xb + 1.0) / (xb + 1.0))
        steep_err = max(steep_err, 1.0 if math.isnan(hs) else abs(m * hs - 1.0))
ck_near("fit_steep_exponent 13", steep_err, 0.0, 2e-3)

# Steps without an exponent are found before any logarithm: those at a jump, with p > q or not
ck("fit_steep_exponent", 14, fit_steep_exponent(1.001, 1.0005, 1.9), NAN)
ck("fit_steep_exponent", 15, fit_steep_exponent(1.001, 1.5, 2.5), NAN)
# A step of a power function with m >= 0.1 and p > q always has one, wherever a, b and b0 are
rejected = 0
for j in range(1, 10):
    for i in range(1, 100):
        for k in range(1, 100):
            m, xb = 0.1 * j, 0.1 * i
            xb0 = xb * (1.0 + 0.1 * k)
            p, q = (xb0 / xb) ** m, (1.0 / xb) ** m
            if p > q and not abs(m * fit_steep_exponent(p, q, (xb0 + 1.0) / (xb + 1.0)) - 1.0) < 1e-3:
                rejected += 1
ck("fit_steep_exponent", 16, rejected, 0)

# --- SteepRootDetector ---
# Two steps in a row that fit the cube root: the first one is only stored
steep = SteepRootDetector()
ck("steep_root_power", 0, steep.power(-1.0, -1.0, 0.5, cbrt(0.5), 2.0, cbrt(2.0), 1.0), 1.0)
ck("steep_root_power", 1, steep.power(-1.0, -1.0, 0.25, cbrt(0.25), 0.5, cbrt(0.5), 1.0), 3.0)
# A step that does not look steep starts over
ck("steep_root_power", 2, steep.power(-1.0, -1.0, 0.25, 0.25, 0.5, 0.5, 1.0), 1.0)
ck("steep_root_power", 3, steep.c, 0.0)
ck("steep_root_power", 4, steep.power(-1.0, -1.0, 0.5, cbrt(0.5), 2.0, cbrt(2.0), 1.0), 1.0)
# An exponent that is neither odd, nor a multiple of 1/2, is used as fitted: m = 0.44
steep.reset()
steep.power(-1.0, -1.0, 0.5, 0.5 ** 0.44, 2.0, 2.0 ** 0.44, 1.0)
ck_near("steep_root_power 5", steep.power(-1.0, -1.0, 0.25, 0.25 ** 0.44, 0.5, 0.5 ** 0.44, 1.0), 1.0 / 0.44, 2e-2)
# A fit that fails is not paired with the step before it, which is then not fitted at all
steep.reset()
steep.power(-1.0, -1.0, 0.5, cbrt(0.5), 2.0, cbrt(2.0), 1.0)
ck("steep_root_power", 7, steep.power(0.0, -1.0005, 1.0, 1.0, 1.9, 1.001, 1.0), 1.0)
ck("steep_root_power", 8, steep.h, -1.0)
ck("steep_root_power", 9, steep.power(-1.0, -1.0, 0.5, cbrt(0.5), 2.0, cbrt(2.0), 1.0), 1.0)
ck("steep_root_power", 10, steep.power(-1.0, -1.0, 0.25, cbrt(0.25), 0.5, cbrt(0.5), 1.0), 3.0)
# An exponent that repeats within 0.1 % is not rounded to an odd number more than 0.2 % away: m = 1/3.2
steep.reset()
steep.power(-1.0, -1.0, 0.5, 0.5 ** 0.3125, 2.0, 2.0 ** 0.3125, 1.0)
ck_near("steep_root_power 11", steep.power(-1.0, -1.0, 0.25, 0.25 ** 0.3125, 0.5, 0.5 ** 0.3125, 1.0), 3.2, 4e-3)
# The fits stop at the limit
steep.fits = 12
ck("steep_root_power", 6, steep.power(-1.0, -1.0, 0.25, cbrt(0.25), 0.5, cbrt(0.5), 1.0), 1.0)

# --- fit_exponent ---
# f = (x - r)^m on [0, 1]: p = ((1 - r)/(1/2 - r))^m, q = (r/(1/2 - r))^m
ck_near("fit_exponent 0", fit_exponent(math.log(64.0), math.log(8.0)), 1.0 / 3.0, 5e-4)  # r = 1/3, m = 3
ck_near("fit_exponent 1", fit_exponent(math.log(1048576.0), math.log(1024.0)), 0.1, 2e-4)  # m = 10
ck("fit_exponent", 2, fit_exponent(math.log(1e300), math.log(1e-300)) > 0.0, True)
# The error for m = 3 and all r up to 3.5 % of the half width from the midpoint
ends = [(0.001 * i, (1000.0 / i + 1.0) ** 3, (1000.0 / i - 1.0) ** 3) for i in range(1, 1000)]
fits = [(d, fit_exponent(math.log(p), math.log(q))) for d, p, q in ends]
ck_near("fit_exponent 3", max(abs(3.0 * h - 1.0) for d, h in fits if d >= 0.035), 0.0, 1.5e-3)
ck("fit_exponent", 4, min(h for _, h in fits) > 0.2, True)
fits = [(d, refine_exponent(math.log(p), math.log(q), h)) for (d, h), (_, p, q) in zip(fits, ends)]
ck_near("refine_exponent 0", max(abs(3.0 * h - 1.0) for d, h in fits if d >= 0.035), 0.0, 1e-5)
ck("refine_exponent", 1, min(h for _, h in fits) > 0.2, True)

# --- solver-level regression: x1 + x2 overflows, this returned inf before ---
for _sign in (1.0, -1.0):
    total += 1
    _root = modAB_root(lambda x: x * 1e-308 - _sign * 1.2, *sorted((_sign * 1e308, _sign * 1.7e308)), 0.0, 1e-14, 0.0, 200)
    if abs(_root - _sign * 1.2e308) <= 1e-13 * 1.2e308:
        passed += 1
    else:
        print(f"FAIL overflowing bracket: got {_root!r} want {_sign * 1.2e308!r}")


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
# An infinite y makes the tolerance for f(x) infinite too, so any point would pass for a root
ck("infinite y", 0, modAB_root(lambda x: x ** 3, 0.0, 3.0, INF, 1e-14, 1e-3), NAN)
ck("infinite y", 1, modAB_root(lambda x: x ** 3, 0.0, 3.0, -INF, 1e-14, 1e-3), NAN)
# Zero tolerance: stops when there are no numbers left inside the bracket
ck("no numbers left", 0, modAB_root(lambda x: x * x - 2.0, 1.0, 2.0, 0.0, 0.0), NAN)


# The tolerance is absolute for |x| < 1 and relative above it. The number of bisection steps to
# a jump shows which one is used.
def ck_count(name, f, a, b, xtol, want):
    count = 0

    def g(x):
        nonlocal count
        count += 1
        return f(x)

    modAB_root(g, a, b, 0.0, xtol)
    ck(name, 0, count, want)


ck_count("relative tolerance", lambda x: 1.0 if x > 1000.5 else -1.0, 0.0, 3000.0, 1e-14, 51)
ck_count("absolute tolerance", lambda x: 1.0 if x > 1e-3 else -1.0, -1.0, 1.0, 1e-6, 23)


# An infinite value at an interpolation step: the next step is NaN, and the midpoint is taken
def ck_spike(call):
    count = 0

    def spike(x):
        nonlocal count
        count += 1
        t = math.exp(x) - math.exp(0.3)
        return math.copysign(INF, t) if count == call else t

    ck_root("infinite value inside", spike, -1.0, 2.0, 0.3)


ck_spike(5)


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


# --- flat roots, f(x) - y ~ c*(x - r)^m. Bisection alone takes about 50 evaluations for these ---
def ck_evals(name, f, a, b, want, budget, y=0.0):
    count = 0

    def counted(x):
        nonlocal count
        count += 1
        return f(x)

    for x1, x2 in ((a, b), (b, a)):
        count = 0
        ck_near(name, modAB_root(counted, x1, x2, y), want, 1e-14)
        ck(f"{name}, {count} evaluations", 0, count <= budget, True)


ck_evals("flat m=3", lambda x: (x - 0.3) ** 3 * math.exp(x), -1.0, 2.0, 0.3, 15)
ck_evals("flat m=9", lambda x: -(x - 0.3) ** 9 * math.exp(x), -1.0, 2.0, 0.3, 15)
# The power is not an odd integer, so the fitted exponent is used as it is
ck_evals("flat m=2.5", lambda x: math.copysign(abs(x - 0.3) ** 2.5, x - 0.3) * math.exp(x), -1.0, 2.0, 0.3, 30)
# Rounding these powers to 3 and 1/3 would leave a curved function
ck_evals("flat m=3.2", lambda x: math.copysign(abs(x - 0.3) ** 3.2, x - 0.3), -1.0, 2.0, 0.3, 10)
ck_evals("steep m=1/3.2", lambda x: math.copysign(abs(x - 0.3) ** 0.3125, x - 0.3), -1.0, 2.0, 0.3, 10)
# These look like a pure power from far away, but the root is simple (f92 and f37)
ck_evals("flat from far", lambda x: x * x * x - 0.001, -10.0, 10.0, 0.1, 20)
ck_evals("nearly flat", lambda x: (x - 0.3) ** 3 + 1e-3 * (x - 0.3), -11.0, 9.0, 0.3, 20)


# A flat root with infinite residuals far from it, and one with subnormal residuals
def huge(x):
    try:
        return (1e110 * (x - 0.3)) ** 3
    except OverflowError:
        return math.copysign(INF, x - 0.3)


ck_evals("flat huge", huge, -1.0, 2.0, 0.3, 35)
ck("flat tiny", 0, math.isnan(modAB_root(lambda x: 1e-318 * (x - 0.3) ** 3, -1.0, 2.0)), False)
# A nonzero y: the root of f(x) = y is flat, not that of f
ck_evals("flat, nonzero y", lambda x: 1.0 + (x - 0.3) ** 3, -1.0, 2.0, 0.3, 15, 1.0)
ck_evals("flat, large y", lambda x: 8.0 + 1e6 * (x - 0.3) ** 3, -1.0, 2.0, 0.3, 15, 8.0)
# The tolerance for y is that of the true residual, not of its root of power m
ck("flat ytol", 0, abs(modAB_root(lambda x: (x - 0.3) ** 3, -1.0, 2.0, 0.0, 0.0, 1e-9) - 0.3) <= 1e-3, True)

# --- steep roots, f(x) - y ~ c*(x - r)^m with m < 1. Without this step, they take 30 to 50 evaluations ---
for steep_m in (0.2, 1.0 / 3.0, 0.5, 0.7):
    for steep_sign in (1.0, -1.0):
        ck_evals(f"steep m={steep_m:.3g}",
                 lambda x: steep_sign * math.copysign(abs(x - 0.3) ** steep_m, x - 0.3) * math.exp(x),
                 -1.0, 2.0, 0.3, 20)
# The ordinates are scaled, so their powers do not overflow or underflow
ck_evals("steep tiny", lambda x: 1e-300 * math.cbrt(x - 0.3), -1.0, 2.0, 0.3, 20)
ck_evals("steep huge", lambda x: 1e300 * math.cbrt(x - 0.3), -1.0, 2.0, 0.3, 20)
# These look steep from far away, but the root is simple
ck_evals("steep from far", lambda x: math.asinh(1e4 * (x - 0.3)), -1.0, 2.0, 0.3, 25)
ck_evals("nearly steep", lambda x: (x - 0.3) / math.sqrt(abs(x - 0.3) + 1e-3), -1.0, 2.0, 0.3, 25)
# A nonzero y: the root of f(x) = y is steep, not that of f
ck_evals("steep, nonzero y", lambda x: 1.0 + math.cbrt(x - 0.3), -1.0, 2.0, 0.3, 20, 1.0)

print(f"Cython edge-cases: {passed}/{total} "
      f"{'PASS' if passed == total else 'FAIL'}")
sys.exit(0 if passed == total else 1)
