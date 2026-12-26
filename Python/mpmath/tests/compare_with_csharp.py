"""
Checks the solver of modab_rational.py in doubles against Python/Native/ModAB.py,
which is the port of C#/Root/Solvers/RModAB.cs.

1. The rational step against that of the port on random doubles, and both
   against 200-bit values.
2. Exactness of the step on its own models.
3. The whole algorithm in mpmath's fp context (doubles) against the port, with
   the same tolerance: evaluation counts and roots.

Usage: python tests/compare_with_csharp.py > results/Compare-with-CSharp.md
"""
import math, os, random, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'code'))
sys.path.insert(1, os.path.join(HERE, '..', '..', 'Native'))

from mpmath import mp, fp, mpf
import ModAB as ref
import modab_rational as new


def step(ctx, prec, points, weight=1):
    """_rational_step of the numbers of ctx, for points = xa, ya, xb, yb, xa0, ..."""
    num = new._numbers(ctx, prec)
    v = [num.unwrap(ctx.convert(t)) for t in points]
    return num.wrap(new._rational_step(num, *zip(v[::2], v[1::2]),
                                       num.unwrap(ctx.convert(weight))))


def steps():
    print("## Rational step\n")
    print("20,000 random brackets: widths 1e-6 to 10, residuals 1e-5 to 1e3, dropped")
    print("endpoints 1e-4 to 1e3 widths away. Errors in units of the bracket width w.\n")
    random.seed(1)
    d3 = d4 = eC = eP = 0.0
    inf = math.inf
    for _ in range(20000):
        x1 = random.uniform(-2, 2); w = 10**random.uniform(-6, 1); x2 = x1 + w
        y1 = -10**random.uniform(-5, 3); y2 = 10**random.uniform(-5, 3)
        if random.random() < 0.5:
            y1, y2 = -y1, -y2
        xl = x1 - w*10**random.uniform(-4, 3); xr = x2 + w*10**random.uniform(-4, 3)
        yl = y1*random.uniform(1.01, 5); yr = y2*random.uniform(1.01, 5)
        w = x2 - x1
        m = random.uniform(0.1, 1)  # Anderson-Björck weight
        p3, p4 = (x1, y1, x2, y2, -inf, y1, xr, yr), (x1, y1, x2, y2, xl, yl, xr, yr)
        d3 = max(d3, abs(ref.rational_step(*p3, m) - step(fp, 53, p3, m))/w)
        a, b = ref.rational_step(*p4, m), step(fp, 53, p4, m)
        d4 = max(d4, abs(a - b)/w)
        with mp.workprec(200):
            exact = step(mp, 200, p4, m)
            eC = max(eC, float(abs(a - exact)/w)); eP = max(eP, float(abs(b - exact)/w))
    print("| check | max error / w |")
    print("|---|---|")
    print(f"| 3-point: mpmath port vs C# | {d3:.2e} |")
    print(f"| 4-point: mpmath port vs C# | {d4:.2e} |")
    print(f"| 4-point: C# vs 200-bit | {eC:.2e} |")
    print(f"| 4-point: mpmath port vs 200-bit | {eP:.2e} |")
    print()

    mp.dps = 50
    r = mpf('0.4')
    g3 = lambda x: (x - r)/(mpf('0.3')*x + 2)
    g4 = lambda x: (x - r)/(mpf('0.2')*x**2 + mpf('0.3')*x + 2)
    x1, x2, xl, xr = mpf('0.3'), mpf('0.5'), mpf('0.1'), mpf('0.9')
    e3 = step(mp, mp.prec, (x1, g3(x1), x2, g3(x2), xl, g3(xl), mp.inf, g3(x2))) - r
    e4 = step(mp, mp.prec, (x1, g4(x1), x2, g4(x2), xl, g4(xl), xr, g4(xr))) - r
    print("## Exactness on the models (50 digits)\n")
    print("| model | step - root |")
    print("|---|---|")
    print(f"| (x - r)/(p x + q), 3-point | {mp.nstr(e3, 5)} |")
    print(f"| (x - r)/(p x^2 + q x + s), 4-point | {mp.nstr(e4, 5)} |")
    print()


F = [
    ("x^3-2x-5", lambda x: x**3 - 2*x - 5, 2, 3),
    ("exp(x)-2", lambda x: math.exp(x) - 2, 0, 2),
    ("cos(x)-x", lambda x: math.cos(x) - x, 0, 1),
    ("x^10-1", lambda x: x**10 - 1, 0.1, 2),
    ("1-x^10", lambda x: 1 - x**10, 0.1, 2),
    ("atan(x-0.3)", lambda x: math.atan(x - 0.3), -1, 5),
    ("tanh(x-1)", lambda x: math.tanh(x - 1), -3, 4),
    ("x^3-3x+3", lambda x: x**3 - 3*x + 3, -3, 2),
    ("log(x)", lambda x: math.log(x), 0.5, 5),
    ("(x-1)^3", lambda x: (x - 1)**3, 0, 3.3),
    ("sign(x-1)sqrt\\|x-1\\|", lambda x: math.copysign(abs(x - 1)**0.5, x - 1), 0, 3.3),
    ("x e^-x - 0.1", lambda x: x*math.exp(-x) - 0.1, 0, 1),
    ("1/x - 2", lambda x: 1/x - 2, 0.1, 3),
    ("x^2-2 on [0, 1e6]", lambda x: x*x - 2, 0, 1e6),
    ("exp(x)-1e10", lambda x: math.exp(x) - 1e10, 0, 50),
    ("1e-30((x-.3)^3+(x-.3))", lambda x: 1e-30*((x - .3)**3 + (x - .3)), -2, 3),
    ("x^2-2e40", lambda x: x*x - 2e40, 0, 1e21),
    ("step: sin(x) / x-1", lambda x: math.sin(x) if x > 1 else x - 1, 0.4, 3.0),
]


def counted(solve):
    """Root and evaluations of solve(g), where g(f) counts the calls of f"""
    n = 0
    def g(f):
        def h(x):
            nonlocal n
            n += 1
            return f(x)
        return h
    x = solve(g)
    return x, n


def algorithm():
    tol = 2.0**-40
    print("## Whole algorithm in doubles: mpmath port (fp context) vs C#\n")
    print("tol = 2^-40, stop when the bracket is not wider than tol*max(1, |x|).\n")
    print("| function | C# evals | port evals | \\|root difference\\| |")
    print("|---|---|---|---|")
    for name, f, a, b in F:
        a, b = float(a), float(b)
        xr, nr = counted(lambda g: ref.modAB_root(g(f), a, b, 0.0, xtol=tol))
        xp, np_ = counted(lambda g: new.find_root_mp(g(f), a, b, tol=tol, ctx=fp))
        print(f"| {name} | {nr} | {np_} | {abs(xr - xp):.1e} |")
    print()


if __name__ == '__main__':
    sys.stdout.reconfigure(encoding='utf-8')
    print("# Rational ModAB: mpmath port vs C# RModAB\n")
    print("C# stands for its port in Python/Native/ModAB.py.\n")
    steps()
    algorithm()
