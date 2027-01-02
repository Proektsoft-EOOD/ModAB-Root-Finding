# RModAB vs Brent's method at 1000 digits (MPFR)

The 101 test problems solved to 1000 digits (3325 bits; the solvers work with 3345) by RModAB (`modab_mpfr_find_root`) and by Brent's zeroin (`brent_mpfr_find_root` in [test/brent_mpfr.c](../test/brent_mpfr.c)). Both stop when the bracket is narrower than 2^(11 − working bits)·max(1, |x|). Brent runs with no step limit. A † marks the problems where it needs more steps than the default limit, max(200, 2·working bits + log₂(b − a)), which RModAB never reaches. RModAB evaluates f at a lower precision while the bracket is wide, and Brent always at the working precision. All evaluations count the same here.

**Order** is the measured order of convergence, as on the page [ModAB-multiple-precision](../../docs/ModAB-multiple-precision/README.md). Every evaluated point gets its error eₖ = |xₖ − x*|, where x* is a reference root found by RModAB from the same bracket with 64 more bits. For two consecutive interpolation steps above the precision floor (2¹⁰ units in the last place of the working precision), qₖ = log(eₖ/eₖ₋₁) / log(eₖ₋₁/eₖ₋₂). The order is the geometric mean of qₖ over the last run of such steps, without its first step when the run has three or more; the number of steps used is in parentheses. (The page averages only the last whole cycle of the sides of the new points, which Brent's method does not have.) Bisection steps, RModAB's closing steps and Brent's minimal steps (a move of the tolerance) are not interpolation steps. A dash means there were no two consecutive interpolation steps above the floor (the root was found by bisection, or exactly). Reference values: 1.618 (secant), √3 ≈ 1.732, 1.839 (inverse quadratic interpolation) and 1.870 (RModAB's 4-point step, the typical case).

Charts of every problem: [RModAB-vs-Brent-1000.pdf](RModAB-vs-Brent-1000.pdf).

## Summary

| | RModAB | Brent | Brent / RModAB |
|---|---:|---:|---:|
| Evaluations, all 101 | 27448 | 155284 | 5.66 |
| Evaluations, the 90 problems without a triple root | 27305 | 48810 | 1.79 |
| Evaluations, the 11 problems with a triple root | 143 | 106474 | 744.57 |
| Geometric mean of the per-problem ratio | | | 3.12 |
| Median order (problems with 3 or more q values) | 1.845 (82) | 1.688 (71) | |

Brent takes fewer evaluations than RModAB on 9 problems, the same number on 6 and more on 86. It needs more steps than the default limit on 11 problems (f24, f25, f26, f28, f43, f44, f45, f72, f73, f74, f83): all have a triple root, where Brent's interpolation converges only linearly, while RModAB finds the multiplicity m and solves for sign(f)·|f|^(1/m), which has a simple root.

## Per problem

### Galdino, regula falsi family

| | f(x) | [a, b] | RModAB evals | Brent evals | Brent / RModAB | RModAB order | Brent order |
|---|---|---|---:|---:|---:|---:|---:|
| f01 | `x**3 - 1` | [0, 1.5] | 6 | 18 | 3.00 | — | 1.721 (13) |
| f02 | `x**2 * (x**2 / 3 + sqrt(2) * sin(x)) - sqrt(3) / 18` | [0.1, 1] | 17 | 21 | 1.24 | 1.886 (8) | 1.861 (13) |
| f03 | `11 * x**11 - 1` | [0.1, 1] | 17 | 20 | 1.18 | 1.937 (7) | 1.626 (10) |
| f04 | `x**3 + 1` | [-1.8, 0] | 15 | 18 | 1.20 | 1.845 (8) | 1.629 (10) |
| f05 | `x**3 - 2 * x - 5` | [2, 3] | 15 | 17 | 1.13 | 1.815 (8) | 1.660 (11) |
| f06 | `2 * x * exp(-5) + 1 - 2 * exp(-5 * x)` | [0, 1] | 16 | 19 | 1.19 | 1.832 (7) | 1.762 (10) |
| f07 | `2 * x * exp(-10) + 1 - 2 * exp(-10 * x)` | [0, 1] | 16 | 20 | 1.25 | 1.830 (7) | 1.762 (10) |
| f08 | `2 * x * exp(-20) + 1 - 2 * exp(-20 * x)` | [0, 1] | 18 | 21 | 1.17 | 1.892 (7) | 1.762 (10) |
| f09 | `(1 + (1 - 5)**2) * x**2 - (1 - 5 * x)**2` | [0, 1] | 16 | 17 | 1.06 | 1.877 (8) | 1.660 (11) |
| f10 | `(1 + (1 - 10)**2) * x**2 - (1 - 10 * x)**2` | [0, 1] | 18 | 18 | 1.00 | 1.612 (10) | 1.651 (11) |
| f11 | `(1 + (1 - 20)**2) * x**2 - (1 - 20 * x)**2` | [0, 1] | 19 | 17 | 0.89 | 1.598 (11) | 1.732 (10) |
| f12 | `x**2 - (1 - x)**5` | [0, 1] | 16 | 18 | 1.12 | 1.895 (8) | 1.622 (11) |
| f13 | `x**2 - (1 - x)**10` | [0, 1] | 20 | 19 | 0.95 | 1.612 (10) | 1.600 (12) |
| f14 | `x**2 - (1 - x)**20` | [0, 1] | 18 | 21 | 1.17 | 1.857 (8) | 1.623 (11) |
| f15 | `(1 + (1 - 5)**4) * x - (1 - 5 * x)**4` | [0, 1] | 14 | 16 | 1.14 | 1.943 (7) | 1.655 (9) |
| f16 | `(1 + (1 - 10)**4) * x - (1 - 10 * x)**4` | [0, 1] | 17 | 15 | 0.88 | 1.586 (9) | 1.637 (8) |
| f17 | `(1 + (1 - 20)**4) * x - (1 - 20 * x)**4` | [0, 1] | 17 | 15 | 0.88 | 1.579 (9) | 1.627 (8) |
| f18 | `exp(-5 * x) * (x - 1) + x**5` | [0, 1] | 19 | 17 | 0.89 | 1.604 (10) | 1.603 (10) |
| f19 | `exp(-10 * x) * (x - 1) + x**10` | [0, 1] | 18 | 18 | 1.00 | 1.877 (8) | 1.572 (11) |
| f20 | `exp(-20 * x) * (x - 1) + x**20` | [0, 1] | 19 | 21 | 1.11 | 1.897 (8) | 1.609 (11) |
| f21 | `x**2 + sin(x / 5) - 1 / 4` | [0, 1] | 16 | 18 | 1.12 | 1.861 (8) | 1.811 (13) |
| f22 | `x**2 + sin(x / 10) - 1 / 4` | [0, 1] | 17 | 18 | 1.06 | 1.625 (10) | 2.179 (13) |
| f23 | `x**2 + sin(x / 20) - 1 / 4` | [0, 1] | 18 | 19 | 1.06 | 1.612 (10) | 1.682 (11) |
| f24 | `(x + 2) * (x + 1) * (x - 3)**3` | [2.6, 4.6] | 16 | 10124 † | 632.75 | 1.830 (7) | 0.516 (2) |
| f25 | `(x - 4)**5 * log(x)` | [3.6, 5.6] | 16 | 8767 † | 547.94 | 1.832 (7) | 0.174 (1) |
| f26 | `(sin(x) - x / 4)**3` | [2, 4] | 18 | 10124 † | 562.44 | 1.832 (7) | 0.515 (2) |
| f27 | `(81 - (x + 1.11111) * (108 - (x + 1.11111) * (54 - (x + 1.11111) * (12 - (x + 1.11111))))) * (1 if (x + 1.11111) < 3 else (-1 if (x + 1.11111) > 3 else 0))` | [1, 3] | 10 | 2210 | 221.00 | — | 0.078 (1) |
| f28 | `sin((x - 7.143)**3)` | [7, 8] | 10 | 10116 † | 1011.60 | 3.265 (2) | 0.516 (2) |
| f29 | `exp((x - 3)**5) - 1` | [2.6, 4.6] | 13 | 1768 | 136.00 | 2.132 (6) | 0.009 (1) |
| f30 | `exp((x - 3)**5) - exp(x - 1)` | [4, 5] | 18 | 22 | 1.22 | 1.805 (7) | 1.658 (11) |
| f31 | `pi - 1 / x` | [0.05, 5] | 16 | 20 | 1.25 | 1.882 (5) | 1.741 (10) |
| f32 | `4 - tan(x)` | [0, 1.5] | 16 | 20 | 1.25 | 1.885 (6) | 1.688 (11) |
| f33 | `cos(x) - x**3` | [0, 4] | 19 | 23 | 1.21 | 1.651 (10) | 1.717 (13) |

### Stage, comments on Brent's method

| | f(x) | [a, b] | RModAB evals | Brent evals | Brent / RModAB | RModAB order | Brent order |
|---|---|---|---:|---:|---:|---:|---:|
| f34 | `cos(x) - x` | [-11, 9] | 16 | 17 | 1.06 | 1.955 (8) | 1.575 (12) |
| f35 | `sqrt(abs(x - 2 / 3)) * (1 if x <= 2 / 3 else -1) - 0.1` | [-11, 9] | 20 | 11 | 0.55 | 1.811 (10) | 0.628 (2) |
| f36 | `abs(x - 2 / 3)**0.2 * (1 if x <= 2 / 3 else -1)` | [-11, 9] | 11 | 2748 | 249.82 | 8.175 (2) | 0.772 (3) |
| f37 | `(x - 7 / 9)**3 + (x - 7 / 9) * 1e-3` | [-11, 9] | 20 | 40 | 2.00 | 1.608 (9) | 1.693 (13) |
| f38 | `-0.5 if x <= 1 / 3 else 0.5` | [-11, 9] | 3341 | 3341 | 1.00 | — | — |
| f39 | `-1e-3 if x <= 1 / 3 else 1 - 1e-3` | [-11, 9] | 3341 | 4953 | 1.48 | — | — |
| f40 | `0 if x == 0 else 1 / (x - 2 / 3)` | [-11, 9] | 3341 | 3343 | 1.00 | — | — |

### Swift and Lindfield, continuation vs Brent

| | f(x) | [a, b] | RModAB evals | Brent evals | Brent / RModAB | RModAB order | Brent order |
|---|---|---|---:|---:|---:|---:|---:|
| f41 | `2 * x * exp(-5) - 2 * exp(-5 * x) + 1` | [0, 10] | 17 | 22 | 1.29 | 1.813 (10) | 1.694 (10) |
| f42 | `(x**2 - x - 6) * (x**2 - 3 * x + 2)` | [0, pi] | 18 | 18 | 1.00 | 1.850 (8) | — |
| f43 | `x**3` | [-1, 1.5] | 9 | 8642 † | 960.22 | — | 0.237 (1) |
| f44 | `x**5` | [-1, 1.5] | 9 | 8778 † | 975.33 | — | 0.677 (2) |
| f45 | `x**7` | [-1, 1.5] | 9 | 9431 † | 1047.89 | — | 0.871 (1) |
| f46 | `(exp(-5 * x) - x - 0.5) / x**5` | [0.09, 0.7] | 20 | 24 | 1.20 | 1.834 (7) | 1.673 (11) |
| f47 | `1 / sqrt(x) - 2 * log(5e3 * sqrt(x)) + 0.8` | [0.0005, 0.5] | 21 | 24 | 1.14 | 1.912 (7) | 1.691 (11) |
| f48 | `1 / sqrt(x) - 2 * log(5e7 * sqrt(x)) + 0.8` | [0.0005, 0.5] | 18 | 24 | 1.33 | 1.897 (8) | 1.779 (10) |
| f49 | `(-x**3 - x - 1) if x <= 0 else (x**(1 / 3) - x - 1)` | [-1, 1] | 15 | 18 | 1.20 | 1.802 (7) | 1.787 (11) |
| f50 | `x**3 - 2 * x - x + 3` | [-3, 2] | 18 | 20 | 1.11 | 1.849 (9) | 1.738 (10) |
| f51 | `log(x)` | [0.5, 5] | 15 | 17 | 1.13 | 1.770 (9) | 1.663 (12) |
| f52 | `(10 - x) * exp(-10 * x) - x**10 + 1` | [0.5, 8] | 21 | 25 | 1.19 | 1.825 (8) | 1.727 (12) |
| f53 | `exp(sin(x)) - x - 1` | [1.0, 4] | 17 | 21 | 1.24 | 1.801 (11) | 1.697 (11) |
| f54 | `2 * sin(x) - 1` | [0.1, pi / 3] | 15 | 17 | 1.13 | 1.903 (7) | 1.693 (11) |
| f55 | `(x - 1) * exp(-x)` | [0.0, 1.5] | 15 | 18 | 1.20 | 1.919 (7) | 1.763 (13) |
| f56 | `(x - 1)**3 - 1` | [1.5, 3] | 16 | 18 | 1.12 | 1.844 (8) | 1.874 (13) |
| f57 | `exp(x**2 + 7 * x - 30) - 1` | [2.6, 3.5] | 15 | 20 | 1.33 | 1.953 (8) | 1.698 (10) |
| f58 | `atan(x) - 1` | [1.0, 8] | 14 | 19 | 1.36 | 1.838 (8) | 1.622 (13) |
| f59 | `exp(x) - 2 * x - 1` | [0.2, 3] | 17 | 21 | 1.24 | 1.882 (7) | 1.685 (11) |
| f60 | `exp(-x) - x - sin(x)` | [0.0, 2] | 14 | 16 | 1.14 | 1.828 (8) | 1.658 (11) |
| f61 | `x**2 - sin(x)**2 - 1` | [-1, 2] | 17 | 19 | 1.12 | 1.877 (8) | 1.742 (10) |
| f62 | `sin(x) - x / 2` | [pi / 2, pi] | 15 | 16 | 1.07 | 1.855 (9) | 1.688 (11) |

### Oliveira and Takahashi, ITP benchmark

| | f(x) | [a, b] | RModAB evals | Brent evals | Brent / RModAB | RModAB order | Brent order |
|---|---|---|---:|---:|---:|---:|---:|
| f63 | `x * exp(x) - 1` | [-1, 1] | 15 | 18 | 1.20 | 1.896 (7) | 1.756 (11) |
| f64 | `tan(x - 1 / 10)` | [-1, 1] | 14 | 17 | 1.21 | 1.830 (8) | 1.699 (12) |
| f65 | `sin(x) + 0.5` | [-1, 1] | 16 | 17 | 1.06 | 1.877 (9) | 1.727 (11) |
| f66 | `4 * x**5 + x * x + 1` | [-1, 1] | 17 | 19 | 1.12 | 1.710 (10) | 1.676 (10) |
| f67 | `x + x**10 - 1` | [-1, 1] | 19 | 21 | 1.11 | 1.880 (8) | 1.695 (12) |
| f68 | `pi**x - e` | [-1, 1] | 14 | 16 | 1.14 | 1.825 (8) | 1.797 (10) |
| f69 | `log(abs(x - 10 / 9))` | [-1, 1] | 15 | 17 | 1.13 | 1.921 (7) | 1.689 (12) |
| f70 | `1 / 3 + (1 if x > 0 else (-1 if x < 0 else 0)) * abs(x)**(1 / 3) + x**3` | [-1, 1] | 18 | 19 | 1.06 | 1.838 (10) | 1.593 (13) |
| f71 | `(x + 2 / 3) / (x + 101 / 100)` | [-1, 1] | 13 | 20 | 1.54 | 2.000 (4) | 1.652 (11) |
| f72 | `(x * 1e6 - 1)**3` | [-1, 1] | 11 | 10124 † | 920.36 | 1.000 (1) | 0.516 (2) |
| f73 | `exp(x) * (x * 1e6 - 1)**3` | [-1, 1] | 16 | 10127 † | 632.94 | 1.847 (6) | 0.516 (2) |
| f74 | `(x - 1 / 3)**2 * atan(x - 1 / 3)` | [-1, 1] | 14 | 10129 † | 723.50 | 2.080 (6) | 0.515 (2) |
| f75 | `(1 if 3 * x - 1 > 0 else (-1 if 3 * x - 1 < 0 else 0)) * (1 - sqrt(1 - (3 * x - 1)**2 / 81))` | [-1, 1] | 13 | 4819 | 370.69 | 1.940 (6) | 0.166 (1) |
| f76 | `(1 + 1e6) / 1e6 if x > (1 - 1e6) / 1e6 else -1` | [-1, 1] | 3340 | 3337 | 1.00 | 1.559 (1) | 0.152 (1) |
| f77 | `1 / (21 * x - 1) if x != 1 / 21 else 0` | [-1, 1] | 3337 | 3340 | 1.00 | — | — |
| f78 | `x * x / 4 + ceil(x / 2) - 0.5` | [-1, 1] | 2447 | 3338 | 1.36 | 0.924 (2) | 1.278 (1) |
| f79 | `ceil(10 * x - 1) + 0.5` | [-1, 1] | 3340 | 3334 | 1.00 | 2.493 (1) | 1.630 (1) |
| f80 | `x + sin(x * 1e6) / 10 + 1e-3` | [-1, 0.9] | 27 | 29 | 1.07 | 1.684 (12) | 0.204 (2) |
| f81 | `1 + sin(1 / (x + 1)) if x > -1 else -1` | [-1, 1] | 73 | 3480 | 47.67 | 1.058 (66) | 1.209 (1) |
| f82 | `202 * x - 2 * floor((2 * x + 1e-2) / 2e-2) - 0.1` | [-1, 1] | 10 | 4 | 0.40 | — | — |
| f83 | `(202 * x - 2 * floor((2 * x + 1e-2) / 2e-2) - 0.1)**3` | [-1, 1] | 15 | 10112 † | 674.13 | — | 11.434 (1) |

### SciML benchmark suite

| | f(x) | [a, b] | RModAB evals | Brent evals | Brent / RModAB | RModAB order | Brent order |
|---|---|---|---:|---:|---:|---:|---:|
| f84 | `(x - 1) * (x - 2) * (x - 3) * (x - 4) * (x - 5) - 0.05` | [0.5, 5.5] | 17 | 17 | 1.00 | 1.563 (10) | 1.948 (11) |
| f85 | `sin(x) - 0.5 * x - 0.3` | [-10.0, 10.0] | 20 | 20 | 1.00 | 1.934 (9) | 1.816 (11) |
| f86 | `exp(x) - 1 - x - x * x / 2 - 0.005` | [-2.0, 2.0] | 19 | 24 | 1.26 | 1.871 (8) | 1.781 (10) |
| f87 | `1 / (x - 0.5) - 2 - 0.05` | [0.6, 2.0] | 12 | 20 | 1.67 | 1.000 (1) | 1.686 (11) |
| f88 | `log(x) - x + 2 - 0.05` | [0.1, 3.0] | 16 | 21 | 1.31 | 1.832 (8) | 1.602 (13) |
| f89 | `sin(20 * x) + 0.1 * x - 0.1` | [-4.0, 5.0] | 20 | 25 | 1.25 | 1.647 (11) | 0.167 (1) |
| f90 | `x**3 - 2 * x**2 + x - 0.025` | [-1.0, 2.0] | 18 | 23 | 1.28 | 1.845 (9) | — |
| f91 | `x * sin(1 / x) - 0.1 - 0.01` | [0.01, 1.0] | 18 | 21 | 1.17 | 1.962 (9) | 0.054 (2) |
| f92 | `x**3 - 0.001` | [-10, 10] | 27 | 32 | 1.19 | 1.916 (7) | 1.654 (11) |

### Near-symmetric monomials, a vertical tangent and a counterexample (f93–f101)

| | f(x) | [a, b] | RModAB evals | Brent evals | Brent / RModAB | RModAB order | Brent order |
|---|---|---|---:|---:|---:|---:|---:|
| f93 | `x**5 - 0.001` | [-10, 10] | 25 | 30 | 1.20 | 1.914 (7) | 1.675 (11) |
| f94 | `x**7 - 0.001` | [-10, 10] | 25 | 31 | 1.24 | 1.824 (7) | 1.675 (13) |
| f95 | `x**9 - 0.001` | [-10, 10] | 26 | 29 | 1.12 | 1.613 (9) | 1.696 (11) |
| f96 | `x**11 - 0.001` | [-10, 10] | 25 | 30 | 1.20 | 1.816 (7) | 1.667 (11) |
| f97 | `x**13 - 0.001` | [-10, 10] | 26 | 29 | 1.12 | 1.919 (7) | 1.693 (10) |
| f98 | `x**15 - 0.001` | [-10, 10] | 25 | 26 | 1.04 | 1.842 (7) | 1.656 (11) |
| f99 | `x**17 - 0.001` | [-10, 10] | 26 | 30 | 1.15 | 1.921 (7) | 1.779 (14) |
| f100 | `cbrt((4*x - 3)/x)` | [0, e] | 18 | 2432 | 135.11 | 1.982 (10) | 0.377 (2) |
| f101 | `-x * x if x < 0 else 7 * x * x` | [-pi, 1] | 3332 | 4811 | 1.44 | 1.220 (2) | 1.000 (4792) |
