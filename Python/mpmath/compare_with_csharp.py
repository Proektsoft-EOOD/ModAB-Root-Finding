"""
Checks the mpmath port (modab_rational.py) against a line-by-line float port
of C#/Root/Solvers/RModAB.cs (ref_rmodab.py).

1. The rational steps, written without the 1/y2 and 1/w scaling, against the
   scaled C# formulas on random doubles, and against 200-bit values.
2. Exactness of the steps on their own models.
3. The whole algorithm in mpmath's fp context (doubles) against the C# port,
   with the same tolerance: evaluation counts and roots.

Usage: python compare_with_csharp.py > Compare-with-CSharp.md
"""
import math, os, random, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from mpmath import mp, fp, mpf
import ref_rmodab as ref
import modab_rational as new


def steps():
    print("## Rational steps: mpmath port vs C# formulas\n")
    print("20,000 random brackets: widths 1e-6 to 10, residuals 1e-5 to 1e3, dropped")
    print("endpoints 1e-4 to 1e3 widths away. Errors in units of the bracket width w.\n")
    random.seed(1)
    d3 = d4 = eC = eP = 0.0
    mp.prec = 200
    for _ in range(20000):
        x1 = random.uniform(-2, 2); w = 10**random.uniform(-6, 1); x2 = x1 + w
        y1 = -10**random.uniform(-5, 3); y2 = 10**random.uniform(-5, 3)
        if random.random() < 0.5:
            y1, y2 = -y1, -y2
        xl = x1 - w*10**random.uniform(-4, 3); xr = x2 + w*10**random.uniform(-4, 3)
        yl = y1*random.uniform(1.01, 5); yr = y2*random.uniform(1.01, 5)
        w = x2 - x1
        a = ref.rational_step(x1, y1, x2, y2, xl, yl)
        b = new._rational_step3(fp, x1, y1, x2, y2, xl, yl)
        d3 = max(d3, abs(a - b)/w)
        a = ref.rational_step4(x1, y1, x2, y2, xl, yl, xr, yr)
        b = new._rational_step4(fp, x1, y1, x2, y2, xl, yl, xr, yr)
        d4 = max(d4, abs(a - b)/w)
        exact = new._rational_step4(mp, *map(mpf, (x1, y1, x2, y2, xl, yl, xr, yr)))
        eC = max(eC, float(abs(a - exact)/w)); eP = max(eP, float(abs(b - exact)/w))
    print("| check | max error / w |")
    print("|---|---|")
    print(f"| 3-point: port vs C# | {d3:.2e} |")
    print(f"| 4-point: port vs C# | {d4:.2e} |")
    print(f"| 4-point: C# (scaled) vs 200-bit | {eC:.2e} |")
    print(f"| 4-point: port (unscaled) vs 200-bit | {eP:.2e} |")
    print()

    mp.dps = 50
    r = mpf('0.4')
    g3 = lambda x: (x - r)/(mpf('0.3')*x + 2)
    g4 = lambda x: (x - r)/(mpf('0.2')*x**2 + mpf('0.3')*x + 2)
    x1, x2, xl, xr = mpf('0.3'), mpf('0.5'), mpf('0.1'), mpf('0.9')
    e3 = new._rational_step3(mp, x1, g3(x1), x2, g3(x2), xl, g3(xl)) - r
    e4 = new._rational_step4(mp, x1, g4(x1), x2, g4(x2), xl, g4(xl), xr, g4(xr)) - r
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


def run_port(f, a, b, tol):
    n = 0
    def g(x):
        nonlocal n
        n += 1
        return f(x)
    it = new.ModAB(fp, g, (float(a), float(b)), tol=tol)
    for i, (x, err) in enumerate(it):
        if err < tol*max(1, abs(x)) or i >= it.maxsteps:
            return x, n


def algorithm():
    tol = 2.0**-40
    print("## Whole algorithm in doubles: port (fp context) vs C# port\n")
    print(f"tol = 2^-40, stop when the bracket is below tol*max(1, |x|).\n")
    print("| function | C# evals | port evals | \\|root difference\\| |")
    print("|---|---|---|---|")
    for name, f, a, b in F:
        xr, nr = ref.rmodab(f, a, b, tol)
        xp, np_ = run_port(f, a, b, tol)
        print(f"| {name} | {nr} | {np_} | {abs(xr - xp):.1e} |")
    print()


if __name__ == '__main__':
    sys.stdout.reconfigure(encoding='utf-8')
    print("# Rational ModAB: mpmath port vs C# RModAB\n")
    steps()
    algorithm()
