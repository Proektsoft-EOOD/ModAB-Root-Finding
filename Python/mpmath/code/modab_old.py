"""
ModAB as it was in mpmath (commit da32e879) before it was removed, kept for
comparison with modab_rational.py.

Usage:
    from mpmath import findroot
    from modab_old import ModAB
    findroot(f, (a, b), solver=ModAB)
"""


class ModAB:
    """
    1d-solver generating pairs of approximative root and error.

    Uses the Modified Anderson-Björck (modAB) hybrid method to find
    a root of f in [a, b]. It dynamically switches between Bisection
    and False Position (Secant) while correcting for stagnant endpoints.

    Pro:
    * Robust and guaranteed to converge (like Bisection)
    * Fast convergence on smooth functions (like Secant)

    Contra:
    * Needs an initial sign change bracket

    https://doi.org/10.3390/a19050332
    """
    maxsteps = 200

    def __init__(self, ctx, f, x0, **kwargs):
        self.ctx = ctx
        if len(x0) != 2:
            raise ValueError(f'expected interval of 2 points, got {len(x0)}')

        self.f = f

        # Enforce ordering: self.a as lower bound, self.b as upper bound
        self.a, self.b = x0
        if self.a > self.b:
            self.a, self.b = self.b, self.a

    def __iter__(self):
        ctx = self.ctx
        f = self.f

        a = self.a
        b = self.b
        fa = f(a)
        fb = f(b)

        # Check for initial bracketing
        if fa*fb > 0:
            raise ValueError("Function must have opposite signs at interval boundaries.")

        bisection = True
        side = 0 # -1 for left moved last, 1 for right, 0 for none
        threshold = b - a
        C = ctx.mpf(16) # Safety factor threshold scaling constant

        while True:
            if bisection:
                x3 = ctx.ldexp(a + b, -1)
            else:
                x3 = (a * fb - b * fa) / (fb - fa)

            # Yield the current best guess and the remaining interval length (error)
            yield x3, abs(b - a)

            # Evaluate function or handle out-of-bounds secant calculations
            if bisection:
                fx3 = f(x3)
                ym = ctx.ldexp(fa + fb, -1)

                # Check linearity to see if we can switch to secant
                r = ctx.one - ctx.fabs(ym / (fb - fa)) # Symmetry factor
                k = r * r                              # Deviation factor

                if ctx.fabs(ym - fx3) < k * (ctx.fabs(fx3) + ctx.fabs(ym)):
                    bisection = False
                    threshold = (b - a) * C
            else:
                # Clamp secant point safely within the bounds to handle floating-point rounding
                if x3 <= a:
                    x3, fx3 = a, fa
                elif x3 >= b:
                    x3, fx3 = b, fb
                else:
                    fx3 = f(x3)

                threshold *= 0.5

            # Check for exact root convergence
            if fx3 == ctx.zero:
                yield x3, ctx.zero

            # Update the interval and apply Anderson-Björck adjustments
            if fa*fx3 > 0:
                if side == 1:
                    m = ctx.one - (fx3 / fa)
                    fb *= ctx.ldexp(ctx.one, -1) if m <= 0 else m
                elif not bisection:
                    side = 1
                a, fa = x3, fx3
            else:
                if side == -1:
                    m = ctx.one - (fx3 / fb)
                    fa *= ctx.ldexp(ctx.one, -1) if m <= 0 else m
                elif not bisection:
                    side = -1
                b, fb = x3, fx3

            # Fallback check: If progress is too slow, force a bisection step next time
            if (b - a) > threshold:
                bisection = True
                side = 0
