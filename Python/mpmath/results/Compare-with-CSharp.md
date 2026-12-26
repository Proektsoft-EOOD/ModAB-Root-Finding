# Rational ModAB: mpmath port vs C# RModAB

C# stands for its port in Python/Native/ModAB.py.

## Rational step

20,000 random brackets: widths 1e-6 to 10, residuals 1e-5 to 1e3, dropped
endpoints 1e-4 to 1e3 widths away. Errors in units of the bracket width w.

| check | max error / w |
|---|---|
| 3-point: mpmath port vs C# | 0.00e+00 |
| 4-point: mpmath port vs C# | 0.00e+00 |
| 4-point: C# vs 200-bit | 1.00e-10 |
| 4-point: mpmath port vs 200-bit | 1.00e-10 |

## Exactness on the models (50 digits)

| model | step - root |
|---|---|
| (x - r)/(p x + q), 3-point | 0.0 |
| (x - r)/(p x^2 + q x + s), 4-point | 0.0 |

## Whole algorithm in doubles: mpmath port (fp context) vs C#

tol = 2^-40, stop when the bracket is not wider than tol*max(1, |x|).

| function | C# evals | port evals | \|root difference\| |
|---|---|---|---|
| x^3-2x-5 | 8 | 8 | 0.0e+00 |
| exp(x)-2 | 7 | 7 | 0.0e+00 |
| cos(x)-x | 7 | 7 | 0.0e+00 |
| x^10-1 | 9 | 9 | 0.0e+00 |
| 1-x^10 | 9 | 9 | 0.0e+00 |
| atan(x-0.3) | 10 | 10 | 0.0e+00 |
| tanh(x-1) | 9 | 9 | 0.0e+00 |
| x^3-3x+3 | 10 | 10 | 0.0e+00 |
| log(x) | 8 | 8 | 0.0e+00 |
| (x-1)^3 | 44 | 44 | 0.0e+00 |
| sign(x-1)sqrt\|x-1\| | 32 | 32 | 0.0e+00 |
| x e^-x - 0.1 | 9 | 9 | 0.0e+00 |
| 1/x - 2 | 7 | 7 | 0.0e+00 |
| x^2-2 on [0, 1e6] | 28 | 28 | 0.0e+00 |
| exp(x)-1e10 | 12 | 12 | 0.0e+00 |
| 1e-30((x-.3)^3+(x-.3)) | 10 | 10 | 0.0e+00 |
| x^2-2e40 | 10 | 10 | 0.0e+00 |
| step: sin(x) / x-1 | 14 | 14 | 0.0e+00 |

