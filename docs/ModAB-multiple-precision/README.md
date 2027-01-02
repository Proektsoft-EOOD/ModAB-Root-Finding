# Rational ModAB in arbitrary precision with MPFR

A page that finds a root of f(x) on a bracket [a, b] to any number of digits
(5 to 100 000) with the Rational ModAB method (RModAB), computed with
[GNU MPFR](https://www.mpfr.org/) compiled to WebAssembly. It shows:

* the root, with all its digits, the number of function evaluations and
  iterations, the digits that agree with a reference root, and |f(root)|;
* a plot of f on the bracket, with a and b, the root and every evaluated
  point, colored by the kind of step (bisection, Anderson–Björck secant,
  3- or 4-point rational step, closing step, step past the root);
* the exponent m of f(x) ≈ c·(x − r)^m, if the steps show a flat (multiple) or a steep root;
* the convergence curve: log₁₀|xₖ − x*| and the bracket width against the
  number of the point, with the tolerance and the precision floor;
* the order of convergence: qₖ = 1 for bisection steps, which halve the bracket, and
  the measured qₖ = log(eₖ/eₖ₋₁) / log(eₖ₋₁/eₖ₋₂) for interpolation steps above the
  precision floor. The measured order is the geometric mean of qₖ over the last whole
  cycle of the sides of the new points (e.g. LRR), or over the last run of interpolation
  steps if the sides do not repeat. It can be compared with the reference values 1.618,
  √3, 1.839, 1.870 and 1.928. If the search ends with bisection, its order is 1. The
  mean over all steps is also given, but it depends on the number of digits;
* a table of the iterations, with the precision of f at each point, in bits.

Open it at

> https://proektsoft-eood.github.io/ModAB-Root-Finding/ModAB-multiple-precision/

## How it works

The solver is a line-by-line JavaScript port of
[`MPFR/src/modab_mpfr.c`](../../MPFR/src/modab_mpfr.c), calling the same MPFR
functions in the same order, rounded to nearest. It evaluates f at the same
points and precisions, bit for bit, as the C version. This was checked by
replaying all evaluations of 141 problems (the 101 of the benchmark, the 10 other
examples and 30 functions with flat and steep roots) at 15, 30, 50, 100, 300 and 1000 digits
through the C solver. The exponent m of a flat or a steep root is fitted in doubles with `exp` and
`log`, which can differ in the last bit between browsers and C libraries, so the replay used the
values of the browser.
As in the C version, the root gets ⌊(digits + 1)·log₂10 + ½⌋ bits, the solver
20 more, and it stops when the bracket is not wider than
2^(11 − working bits)·max(1, |x|).

At a flat (multiple) or a steep root, f(x) ≈ c·(x − r)^m with m > 1 or m < 1, the method
finds m from three or more bisection steps, or at a steep root from two slow interpolation
steps, and then solves for sign(f)·|f|^(1/m), which has a simple root at the same
point. The table shows m where it is found, e.g. *bisection → A&B, m = 3* or
*secant (inflection) → m = 1/3*. The plots and the table always show f itself.

f(x) is parsed in the page (Python-like syntax: `**` or `^`, `a if c else b`,
comparisons, `and`/`or`/`not`) and compiled to a tree of MPFR calls. Decimal
constants are read at the precision of the evaluation; parts without x are
computed once for each precision.

From 51 digits, f has an incremental precision: it is evaluated at a lower one
while the bracket is still wide, and the result is confirmed at the working
precision (see
[MPFR/README.md](../../MPFR/README.md)). The 101 problems take 0.6 s instead of
0.8 s at 1000 digits. The median measured order is 1.87 in both cases. For a
single function it can differ, mostly by less than 0.05, since the residuals
are only as accurate as needed. With
*Fixed precision of f*, all evaluations have the working precision, which shows
the order of the method itself. The C version has no such option.

The errors eₖ are measured against a reference root, solved again from the same
bracket with 64 more bits. Errors below 2¹⁰ units in the last place of the
working precision are rounding, so they are not used for the order.

MPFR and GMP come from [gmp-wasm](https://www.npmjs.com/package/gmp-wasm)
1.3.2 (LGPL-3.0), loaded from jsDelivr. Everything runs in a Web Worker, so the
page stays responsive, and *Cancel* stops a long run.

## Files

| File | Purpose |
| --- | --- |
| `index.html` | The whole page: CSS, the worker (parser, compiler, solver) and the plots, all inline. |
| `favicon.svg` | Tab icon, light and dark. |
| `og-image.png` | Social-card preview (1200×630): the page solving cos(x) = x to 1000 digits. |
| `.nojekyll` | Tells GitHub Pages to serve the files as they are. |

External requests: gmp-wasm from jsDelivr (needed) and Google Fonts (optional).

## Local preview

The worker loads its script from a `blob:` URL, so serve the folder over HTTP:

```sh
python3 -m http.server -d . 8000   # then open http://localhost:8000
```
