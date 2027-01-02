# RModAB vs Wolfram Language FindRoot on the 101 problems

Wolfram Language 15.0.0 (Windows-x86-64), run on 01.01.2027.

* `RModAB` - the rational Modified Anderson-Bjorck method, `RModAB.wl` (port of `Python/Native/ModAB.py`), xtol = 1e-14, ytol = 0, at most 200 iterations
* `Brent` - `FindRoot[f[x], {x, a, b}, Method -> "Brent"]`
* `Automatic` - `FindRoot[f[x], {x, a, b}]`, the method FindRoot picks for two starting values
* `Secant` - `FindRoot[f[x], {x, a, b}, Method -> "Secant"]`
* `Newton` - `FindRoot[f[x], {x, (a + b)/2}, Method -> "Newton"]`, derivatives by finite differences
* `ACNewton` - `FindRoot[f[x], {x, (a + b)/2}, Method -> "AffineCovariantNewton"]`

FindRoot runs with AccuracyGoal -> 14, PrecisionGoal -> 14 and MaxIterations -> 500, in machine precision. Every solver gets f as a black box (`f[x_?NumericQ]`) that counts its calls.

Every returned x is checked the same way: **ok** if f is 0 at x or changes sign within 4 * 1e-14 * max(1, |x|) of it, **o** if such a root lies outside the bracket [a, b], **F** (failed) otherwise, or if no number is returned.

## Summary

| | RModAB | Brent | Automatic | Secant | Newton | ACNewton |
|---|---:|---:|---:|---:|---:|---:|
| evals, all 101 | 1261 | 4131 | 4131 | 21877 | 25253 | 10314 |
| evals on the 99 problems RModAB and Brent both solve | 1196 | 4070 | 4070 | 20874 | 23591 | 8511 |
| evals on the 56 problems all methods solve | 529 | 692 | 692 | 1241 | 1314 | 2704 |
| relative to RModAB, on those 56 | 1.00 | 1.31 | 1.31 | 2.35 | 2.48 | 5.11 |
| ok | 101 | 99 | 99 | 71 | 69 | 77 |
| root outside the bracket | 0 | 0 | 0 | 7 | 1 | 1 |
| failed | 0 | 2 | 2 | 23 | 31 | 23 |

## RModAB vs each method, on the problems both solve

Each column compares RModAB with one method on the problems that both solve (ok). The Brent column is RModAB vs Brent.

| | Brent | Automatic | Secant | Newton | ACNewton |
|---|---:|---:|---:|---:|---:|
| Problems that both solve | 99 | 99 | 71 | 69 | 77 |
| Evaluations, RModAB | 1196 | 1196 | 703 | 668 | 763 |
| Evaluations, FindRoot method | 4070 | 4070 | 3178 | 2281 | 4399 |
| FindRoot method relative to RModAB | 3.40 | 3.40 | 4.52 | 3.41 | 5.77 |
| Average per problem, RModAB | 12.08 | 12.08 | 9.90 | 9.68 | 9.91 |
| Average per problem, FindRoot method | 41.11 | 41.11 | 44.76 | 33.06 | 57.13 |
| RModAB needs fewer | 79 | 79 | 71 | 68 | 65 |
| Same | 10 | 10 | 0 | 0 | 4 |
| Method needs fewer | 10 | 10 | 0 | 1 | 8 |

## Per problem

Function evaluations (o = root outside the bracket, F = failed).

| func | RModAB | Brent | Automatic | Secant | Newton | ACNewton |
|---|---:|---:|---:|---:|---:|---:|
| f01 | 3 | 10 | 10 | 19 | 1 | 1 |
| f02 | 10 | 14 | 14 | 24 | 18 | 12 |
| f03 | 10 | 12 | 12 | 21 | 31 | 20 |
| f04 | 8 | 10 | 10 | 23 | 15 | 11 |
| f05 | 8 | 8 | 8 | 14 | 18 | 11 |
| f06 | 8 | 10 | 10 | 23 | 30 | 18 |
| f07 | 10 | 12 | 12 | 24 | 23 | 19 |
| f08 | 10 | 12 | 12 | 24 | 36 | 26 |
| f09 | 9 | 10 | 10 | 17 | 23 | 15 |
| f10 | 10 | 10 | 10 | 16 | 22 | 20 |
| f11 | 9 | 9 | 9 | 16 | 16 | 20 |
| f12 | 9 | 9 | 9 | 18 | 15 | 11 |
| f13 | 11 | 10 | 10 | 18 | 18 | 11 |
| f14 | 11 | 14 | 14 | 22 | 21 | 13 |
| f15 | 8 | 8 | 8 | 16 | 18 | 13 |
| f16 | 8 | 7 | 7 | 17 | 18 | 13 |
| f17 | 8 | 7 | 7 | 21 | 18 | 13 |
| f18 | 10 | 8 | 8 | 14 | 12 | 9 |
| f19 | 11 | 10 | 10 | 16 | 15 | 10 |
| f20 | 12 | 13 | 13 | 18 | 18 | 11 |
| f21 | 8 | 11 | 11 | 19 | 15 | 10 |
| f22 | 9 | 11 | 11 | 19 | 15 | 10 |
| f23 | 10 | 10 | 10 | 21 | 15 | 10 |
| f24 | 9 | 140 | 140 | 208 | 1501 F | 113 |
| f25 | 9 | 122 | 122 | 366 F | 1501 F | 319 |
| f26 | 11 | 140 | 140 | 210 | 1501 F | 113 |
| f27 | 6 | 31 | 31 | 81 | 33 F | 45 F |
| f28 | 7 | 135 | 135 | 196 | 1501 F | 111 |
| f29 | 6 | 30 | 30 | 1000 F | 75 F | 91 |
| f30 | 11 | 14 | 14 | 1002 F | 33 | 30 |
| f31 | 9 | 12 | 12 | 42 | 39 | 25 |
| f32 | 10 | 13 | 13 | 29 o | 25 | 14 |
| f33 | 11 | 15 | 15 | 23 | 21 | 14 |
| f34 | 10 | 10 | 10 | 16 | 22 | 19 |
| f35 | 13 | 11 | 11 | 30 | 35 | 28 |
| f36 | 7 | 48 | 48 | 73 | 526 | 331 F |
| f37 | 11 | 31 | 31 | 50 | 48 | 26 |
| f38 | 53 | 58 | 58 | 1000 F | 3 F | 3 F |
| f39 | 53 | 91 | 91 | 1000 F | 3 F | 3 F |
| f40 | 53 | 60 F | 60 F | 1002 F | 1501 F | 1502 F |
| f41 | 10 | 13 | 13 | 26 | 40 | 1719 |
| f42 | 11 | 10 | 10 | 20 | 19 | 15 |
| f43 | 6 | 128 | 128 | 222 | 1501 F | 110 |
| f44 | 7 | 129 | 129 | 394 F | 1501 F | 314 F |
| f45 | 6 | 138 | 138 | 564 F | 1501 F | 474 F |
| f46 | 13 | 15 | 15 | 1002 F | 1501 F | 1502 F |
| f47 | 14 | 16 | 16 | 37 | 49 | 19 |
| f48 | 11 | 16 | 16 | 34 | 40 | 25 |
| f49 | 10 | 11 | 11 | 17 | 40 | 85 F |
| f50 | 11 | 12 | 12 | 1038 F | 26 | 19 F |
| f51 | 8 | 10 | 10 | 18 | 29 | 20 |
| f52 | 14 | 17 | 17 | 27 | 60 | 63 |
| f53 | 11 | 14 | 14 | 135 F | 18 | 12 |
| f54 | 8 | 8 | 8 | 14 | 13 | 9 |
| f55 | 9 | 11 | 11 | 21 | 18 | 12 |
| f56 | 9 | 11 | 11 | 21 | 18 | 11 |
| f57 | 9 | 12 | 12 | 26 | 18 | 12 |
| f58 | 8 | 10 | 10 | 19 | 37 | 15 |
| f59 | 10 | 13 | 13 | 16 o | 18 | 12 |
| f60 | 8 | 8 | 8 | 14 | 18 | 11 |
| f61 | 10 | 11 | 11 | 21 o | 22 | 20 |
| f62 | 8 | 9 | 9 | 16 | 18 | 11 |
| f63 | 9 | 10 | 10 | 22 | 22 | 13 |
| f64 | 8 | 9 | 9 | 12 | 12 | 9 |
| f65 | 9 | 8 | 8 | 14 | 15 | 11 |
| f66 | 11 | 11 | 11 | 24 | 54 F | 5 F |
| f67 | 11 | 12 | 12 | 21 o | 31 | 24 |
| f68 | 7 | 8 | 8 | 15 | 22 | 12 |
| f69 | 9 | 10 | 10 | 18 | 15 | 10 |
| f70 | 11 | 12 | 12 | 16 | 30 | 81 |
| f71 | 7 | 13 | 13 | 34 | 31 | 18 |
| f72 | 7 | 142 | 142 | 134 | 1501 F | 68 |
| f73 | 10 | 145 | 145 | 222 | 1501 F | 68 |
| f74 | 9 | 145 | 145 | 218 | 1501 F | 111 |
| f75 | 7 | 66 | 66 | 72 | 75 | 107 |
| f76 | 41 | 54 | 54 | 1000 F | 3 F | 3 F |
| f77 | 50 | 61 | 61 | 1002 F | 1501 F | 1502 F |
| f78 | 9 | 501 | 501 | 18 o | 26 | 5 |
| f79 | 14 | 108 | 108 | 1000 F | 26 | 5 |
| f80 | 15 | 25 | 25 | 29 | 18 | 17 |
| f81 | 10 | 56 | 56 | 59 F | 190 F | 85 F |
| f82 | 5 | 4 | 4 | 6 | 6 | 5 |
| f83 | 7 | 128 | 128 | 134 | 1501 F | 88 |
| f84 | 8 | 9 | 9 | 12 | 12 | 8 |
| f85 | 13 | 12 | 12 | 26 | 19 | 12 |
| f86 | 12 | 17 | 17 | 34 | 54 F | 5 F |
| f87 | 7 | 12 | 12 | 29 | 25 | 14 |
| f88 | 10 | 12 | 12 | 12 o | 18 o | 13 o |
| f89 | 13 | 17 | 17 | 17 o | 15 | 10 |
| f90 | 12 | 15 | 15 | 24 | 21 | 14 |
| f91 | 11 | 14 | 14 | 18 | 18 | 12 |
| f92 | 20 | 24 | 24 | 28 | 3 F | 3 F |
| f93 | 19 | 23 | 23 | 1000 F | 3 F | 3 F |
| f94 | 19 | 23 | 23 | 1000 F | 3 F | 3 F |
| f95 | 19 | 22 | 22 | 1000 F | 3 F | 3 F |
| f96 | 18 | 22 | 22 | 1000 F | 3 F | 3 F |
| f97 | 19 | 21 | 21 | 1000 F | 3 F | 3 F |
| f98 | 15 | 18 | 18 | 1000 F | 3 F | 3 F |
| f99 | 16 | 22 | 22 | 1000 F | 3 F | 3 F |
| f100 | 12 | 1 F | 1 F | 1 F | 161 | 301 |
| f101 | 42 | 501 | 501 | 136 | 1501 F | 70 |
