# ModAB in mpmath: old vs rational (4-point)

The 101 problems of ModAB_test.py. Each solver's generator is driven as
`findroot` drives it (precision + 20 bits, tol = eps·2^10, stop when the
error estimate is below tol·max(1, |x|)), with the same step cap for both,
4·prec + 400, instead of each solver's maxsteps. Counts are the solver's
own evaluations (findroot's extra evaluation of f(a) is left out).
A problem counts as superlinear when both need fewer evaluations than half
the bits of precision, otherwise as bisection-bound.

Times include the evaluations of f. The new ModAB is timed through
`modab_rational.find_root_mp`, which gives the same root and evaluations as the
`ModAB` class (checked below).

From 51 digits up, it evaluates f at a lower precision while the bracket is
wide (see Compare-precision.md); the old one always uses the working precision.

*new, gmpy2* is `modab_rational.find_root_mp` with `ctx=gmpy2`: the same solver
on the MPFR numbers of gmpy2 2.3.2 (MPFR 4.2.2), with f written with
the functions of gmpy2.

mpmath 1.5.0a2.dev39+g7783b37e7, backend: gmpy, Python 3.14.11.

## 30 digits (solver precision 123 bits)

| | problems | old | new | change |
|---|---|---|---|---|
| all | 101 | 3481 | 1850 | -46.9 % |
| superlinear | 81 | 1216 | 972 | -20.1 % |
| bisection-bound | 20 | 2265 | 878 | -61.2 % |

New better on 84, worse on 4, same on 13. Solved: old 101, new 101. More steps than the default maxsteps: old 0, new 0.

| time, s | old | new | new, gmpy2 |
|---|---:|---:|---:|
| all 101 | 0.129 | 0.091 | 0.025 |

`find_root_mp` gives the same root and evaluations as the new ModAB on all 101 problems.

On gmpy2 the root and the evaluations are the same on all 101 problems.

<details><summary>Per problem</summary>

| func | old | new | diff | notes |
|---|---:|---:|---:|---|
| f01 | 3 | 3 | +0 |  |
| f02 | 13 | 12 | -1 |  |
| f03 | 14 | 12 | -2 |  |
| f04 | 12 | 10 | -2 |  |
| f05 | 11 | 9 | -2 |  |
| f06 | 12 | 10 | -2 |  |
| f07 | 13 | 11 | -2 |  |
| f08 | 13 | 12 | -1 |  |
| f09 | 12 | 11 | -1 |  |
| f10 | 12 | 11 | -1 |  |
| f11 | 13 | 12 | -1 |  |
| f12 | 12 | 11 | -1 |  |
| f13 | 15 | 13 | -2 |  |
| f14 | 13 | 13 | +0 |  |
| f15 | 11 | 10 | -1 |  |
| f16 | 10 | 10 | +0 |  |
| f17 | 9 | 10 | +1 |  |
| f18 | 13 | 12 | -1 |  |
| f19 | 14 | 13 | -1 |  |
| f20 | 15 | 14 | -1 |  |
| f21 | 11 | 10 | -1 |  |
| f22 | 11 | 11 | +0 |  |
| f23 | 11 | 10 | -1 |  |
| f24 | 114 | 10 | -104 |  |
| f25 | 114 | 10 | -104 |  |
| f26 | 114 | 12 | -102 |  |
| f27 | 28 | 6 | -22 | different roots 1.88889 / 1.88889 |
| f28 | 52 | 8 | -44 |  |
| f29 | 26 | 7 | -19 | different roots 3.0 / 3.0 |
| f30 | 15 | 12 | -3 |  |
| f31 | 11 | 9 | -2 |  |
| f32 | 15 | 12 | -3 |  |
| f33 | 13 | 12 | -1 |  |
| f34 | 13 | 12 | -1 |  |
| f35 | 17 | 15 | -2 |  |
| f36 | 116 | 7 | -109 |  |
| f37 | 18 | 13 | -5 |  |
| f38 | 119 | 119 | +0 |  |
| f39 | 119 | 119 | +0 |  |
| f40 | 119 | 119 | +0 |  |
| f41 | 15 | 12 | -3 |  |
| f42 | 13 | 13 | +0 |  |
| f43 | 116 | 6 | -110 |  |
| f44 | 116 | 6 | -110 |  |
| f45 | 116 | 6 | -110 |  |
| f46 | 16 | 14 | -2 |  |
| f47 | 18 | 16 | -2 |  |
| f48 | 16 | 12 | -4 |  |
| f49 | 12 | 10 | -2 |  |
| f50 | 13 | 12 | -1 |  |
| f51 | 11 | 9 | -2 |  |
| f52 | 17 | 15 | -2 |  |
| f53 | 14 | 11 | -3 |  |
| f54 | 11 | 10 | -1 |  |
| f55 | 12 | 10 | -2 |  |
| f56 | 12 | 10 | -2 |  |
| f57 | 13 | 10 | -3 |  |
| f58 | 12 | 9 | -3 |  |
| f59 | 12 | 12 | +0 |  |
| f60 | 11 | 10 | -1 |  |
| f61 | 12 | 11 | -1 |  |
| f62 | 11 | 9 | -2 |  |
| f63 | 13 | 10 | -3 |  |
| f64 | 10 | 9 | -1 |  |
| f65 | 11 | 11 | +0 |  |
| f66 | 15 | 12 | -3 |  |
| f67 | 14 | 12 | -2 |  |
| f68 | 10 | 8 | -2 |  |
| f69 | 12 | 10 | -2 |  |
| f70 | 15 | 13 | -2 |  |
| f71 | 8 | 7 | -1 |  |
| f72 | 116 | 7 | -109 |  |
| f73 | 116 | 11 | -105 |  |
| f74 | 116 | 10 | -106 |  |
| f75 | 62 | 8 | -54 | different roots 0.33333333 / 0.33333333 |
| f76 | 110 | 114 | +4 |  |
| f77 | 116 | 115 | -1 |  |
| f78 | 10 | 10 | +0 |  |
| f79 | 79 | 79 | +0 |  |
| f80 | 19 | 21 | +2 | different roots -0.05057284 / -0.050905845 |
| f81 | 19 | 15 | -4 |  |
| f82 | 5 | 5 | +0 |  |
| f83 | 116 | 7 | -109 | different roots 0.19851485 / 0.05 |
| f84 | 21 | 10 | -11 | different roots 5.0020744 / 3.0125024 |
| f85 | 13 | 15 | +2 |  |
| f86 | 16 | 14 | -2 |  |
| f87 | 8 | 7 | -1 |  |
| f88 | 13 | 11 | -2 |  |
| f89 | 16 | 14 | -2 |  |
| f90 | 14 | 12 | -2 |  |
| f91 | 15 | 12 | -3 |  |
| f92 | 25 | 21 | -4 |  |
| f93 | 25 | 21 | -4 |  |
| f94 | 31 | 20 | -11 |  |
| f95 | 24 | 20 | -4 |  |
| f96 | 25 | 20 | -5 |  |
| f97 | 26 | 20 | -6 |  |
| f98 | 25 | 21 | -4 |  |
| f99 | 26 | 20 | -6 |  |
| f100 | 100 | 12 | -88 |  |
| f101 | 171 | 101 | -70 |  |

</details>

## 100 digits (solver precision 356 bits)

| | problems | old | new | change |
|---|---|---|---|---|
| all | 101 | 8323 | 3726 | -55.2 % |
| superlinear | 81 | 1441 | 1164 | -19.2 % |
| bisection-bound | 20 | 6882 | 2562 | -62.8 % |

New better on 83, worse on 10, same on 8. Solved: old 101, new 101. More steps than the default maxsteps: old 19, new 0.

| time, s | old | new | new, gmpy2 |
|---|---:|---:|---:|
| all 101 | 0.324 | 0.187 | 0.058 |

`find_root_mp` gives the same root and evaluations as the new ModAB on all 101 problems.

On gmpy2 the root and the evaluations are the same on all 101 problems.

<details><summary>Per problem</summary>

| func | old | new | diff | notes |
|---|---:|---:|---:|---|
| f01 | 3 | 6 | +3 |  |
| f02 | 14 | 13 | -1 |  |
| f03 | 16 | 14 | -2 |  |
| f04 | 13 | 11 | -2 |  |
| f05 | 13 | 11 | -2 |  |
| f06 | 14 | 11 | -3 |  |
| f07 | 15 | 12 | -3 |  |
| f08 | 16 | 13 | -3 |  |
| f09 | 14 | 13 | -1 |  |
| f10 | 14 | 13 | -1 |  |
| f11 | 14 | 14 | +0 |  |
| f12 | 14 | 13 | -1 |  |
| f13 | 17 | 15 | -2 |  |
| f14 | 16 | 15 | -1 |  |
| f15 | 12 | 11 | -1 |  |
| f16 | 12 | 12 | +0 |  |
| f17 | 10 | 12 | +2 |  |
| f18 | 15 | 15 | +0 |  |
| f19 | 15 | 14 | -1 |  |
| f20 | 17 | 16 | -1 |  |
| f21 | 13 | 12 | -1 |  |
| f22 | 14 | 13 | -1 |  |
| f23 | 13 | 14 | +1 |  |
| f24 | 347 | 12 | -335 | old > maxsteps |
| f25 | 346 | 12 | -334 | old > maxsteps |
| f26 | 347 | 14 | -333 | old > maxsteps |
| f27 | 51 | 26 | -25 | different roots 1.88889 / 1.88889 |
| f28 | 52 | 9 | -43 |  |
| f29 | 72 | 9 | -63 | different roots 3.0 / 3.0 |
| f30 | 17 | 14 | -3 |  |
| f31 | 12 | 13 | +1 |  |
| f32 | 17 | 13 | -4 |  |
| f33 | 16 | 15 | -1 |  |
| f34 | 15 | 14 | -1 |  |
| f35 | 20 | 16 | -4 |  |
| f36 | 358 | 11 | -347 | old > maxsteps |
| f37 | 22 | 15 | -7 |  |
| f38 | 352 | 352 | +0 | old > maxsteps |
| f39 | 352 | 352 | +0 | old > maxsteps |
| f40 | 352 | 352 | +0 | old > maxsteps |
| f41 | 17 | 14 | -3 |  |
| f42 | 15 | 14 | -1 |  |
| f43 | 349 | 9 | -340 | old > maxsteps |
| f44 | 349 | 9 | -340 | old > maxsteps |
| f45 | 349 | 9 | -340 | old > maxsteps |
| f46 | 19 | 16 | -3 |  |
| f47 | 22 | 18 | -4 |  |
| f48 | 18 | 14 | -4 |  |
| f49 | 15 | 13 | -2 |  |
| f50 | 15 | 14 | -1 |  |
| f51 | 13 | 11 | -2 |  |
| f52 | 19 | 17 | -2 |  |
| f53 | 16 | 13 | -3 |  |
| f54 | 13 | 11 | -2 |  |
| f55 | 15 | 12 | -3 |  |
| f56 | 14 | 12 | -2 |  |
| f57 | 16 | 12 | -4 |  |
| f58 | 14 | 11 | -3 |  |
| f59 | 15 | 14 | -1 |  |
| f60 | 13 | 12 | -1 |  |
| f61 | 15 | 13 | -2 |  |
| f62 | 14 | 11 | -3 |  |
| f63 | 14 | 12 | -2 |  |
| f64 | 14 | 11 | -3 |  |
| f65 | 12 | 12 | +0 |  |
| f66 | 17 | 14 | -3 |  |
| f67 | 15 | 14 | -1 |  |
| f68 | 12 | 11 | -1 |  |
| f69 | 14 | 12 | -2 |  |
| f70 | 16 | 15 | -1 |  |
| f71 | 9 | 10 | +1 |  |
| f72 | 349 | 7 | -342 | old > maxsteps |
| f73 | 349 | 13 | -336 | old > maxsteps |
| f74 | 349 | 11 | -338 | old > maxsteps |
| f75 | 179 | 10 | -169 | different roots 0.33333333 / 0.33333333 |
| f76 | 357 | 351 | -6 | old > maxsteps |
| f77 | 349 | 348 | -1 | old > maxsteps |
| f78 | 11 | 14 | +3 |  |
| f79 | 323 | 323 | +0 | old > maxsteps |
| f80 | 21 | 23 | +2 | different roots -0.05057284 / -0.050905845 |
| f81 | 29 | 26 | -3 |  |
| f82 | 5 | 10 | +5 |  |
| f83 | 349 | 15 | -334 | old > maxsteps; different roots 0.19851485 / 0.05 |
| f84 | 23 | 12 | -11 | different roots 5.0020744 / 3.0125024 |
| f85 | 15 | 16 | +1 |  |
| f86 | 17 | 16 | -1 |  |
| f87 | 9 | 12 | +3 |  |
| f88 | 15 | 13 | -2 |  |
| f89 | 17 | 16 | -1 |  |
| f90 | 16 | 14 | -2 |  |
| f91 | 17 | 14 | -3 |  |
| f92 | 27 | 23 | -4 |  |
| f93 | 27 | 22 | -5 |  |
| f94 | 27 | 22 | -5 |  |
| f95 | 26 | 22 | -4 |  |
| f96 | 27 | 22 | -5 |  |
| f97 | 28 | 22 | -6 |  |
| f98 | 27 | 23 | -4 |  |
| f99 | 28 | 22 | -6 |  |
| f100 | 286 | 14 | -272 | old > maxsteps |
| f101 | 491 | 338 | -153 | old > maxsteps |

</details>

## 300 digits (solver precision 1020 bits)

| | problems | old | new | change |
|---|---|---|---|---|
| all | 101 | 21823 | 8562 | -60.8 % |
| superlinear | 81 | 1779 | 1303 | -26.8 % |
| bisection-bound | 20 | 20044 | 7259 | -63.8 % |

New better on 85, worse on 8, same on 8. Solved: old 101, new 101. More steps than the default maxsteps: old 21, new 0.

| time, s | old | new | new, gmpy2 |
|---|---:|---:|---:|
| all 101 | 0.956 | 0.396 | 0.131 |

`find_root_mp` gives the same root and evaluations as the new ModAB on all 101 problems.

On gmpy2 the root and the evaluations are the same on all 101 problems.

<details><summary>Per problem</summary>

| func | old | new | diff | notes |
|---|---:|---:|---:|---|
| f01 | 3 | 6 | +3 |  |
| f02 | 17 | 15 | -2 |  |
| f03 | 18 | 15 | -3 |  |
| f04 | 16 | 13 | -3 |  |
| f05 | 15 | 13 | -2 |  |
| f06 | 16 | 13 | -3 |  |
| f07 | 18 | 14 | -4 |  |
| f08 | 18 | 15 | -3 |  |
| f09 | 16 | 14 | -2 |  |
| f10 | 16 | 15 | -1 |  |
| f11 | 16 | 16 | +0 |  |
| f12 | 16 | 14 | -2 |  |
| f13 | 18 | 17 | -1 |  |
| f14 | 18 | 16 | -2 |  |
| f15 | 16 | 13 | -3 |  |
| f16 | 13 | 15 | +2 |  |
| f17 | 14 | 14 | +0 |  |
| f18 | 17 | 17 | +0 |  |
| f19 | 18 | 16 | -2 |  |
| f20 | 19 | 17 | -2 |  |
| f21 | 16 | 14 | -2 |  |
| f22 | 16 | 16 | +0 |  |
| f23 | 16 | 15 | -1 |  |
| f24 | 1011 | 14 | -997 | old > maxsteps |
| f25 | 1010 | 13 | -997 | old > maxsteps |
| f26 | 1011 | 15 | -996 | old > maxsteps |
| f27 | 51 | 10 | -41 |  |
| f28 | 52 | 10 | -42 |  |
| f29 | 206 | 11 | -195 | old > maxsteps; different roots 3.0 / 3.0 |
| f30 | 19 | 16 | -3 |  |
| f31 | 12 | 15 | +3 |  |
| f32 | 19 | 15 | -4 |  |
| f33 | 17 | 17 | +0 |  |
| f34 | 17 | 14 | -3 |  |
| f35 | 22 | 18 | -4 |  |
| f36 | 1031 | 11 | -1020 | old > maxsteps |
| f37 | 24 | 17 | -7 |  |
| f38 | 1016 | 1016 | +0 | old > maxsteps |
| f39 | 1016 | 1016 | +0 | old > maxsteps |
| f40 | 1016 | 1016 | +0 | old > maxsteps |
| f41 | 19 | 15 | -4 |  |
| f42 | 17 | 15 | -2 |  |
| f43 | 1013 | 9 | -1004 | old > maxsteps |
| f44 | 1013 | 9 | -1004 | old > maxsteps |
| f45 | 1013 | 9 | -1004 | old > maxsteps |
| f46 | 22 | 18 | -4 |  |
| f47 | 23 | 19 | -4 |  |
| f48 | 21 | 16 | -5 |  |
| f49 | 17 | 14 | -3 |  |
| f50 | 18 | 16 | -2 |  |
| f51 | 15 | 13 | -2 |  |
| f52 | 21 | 18 | -3 |  |
| f53 | 19 | 16 | -3 |  |
| f54 | 14 | 12 | -2 |  |
| f55 | 16 | 14 | -2 |  |
| f56 | 16 | 14 | -2 |  |
| f57 | 17 | 13 | -4 |  |
| f58 | 15 | 13 | -2 |  |
| f59 | 17 | 14 | -3 |  |
| f60 | 14 | 12 | -2 |  |
| f61 | 16 | 14 | -2 |  |
| f62 | 16 | 14 | -2 |  |
| f63 | 16 | 13 | -3 |  |
| f64 | 15 | 12 | -3 |  |
| f65 | 15 | 13 | -2 |  |
| f66 | 18 | 15 | -3 |  |
| f67 | 19 | 17 | -2 |  |
| f68 | 15 | 12 | -3 |  |
| f69 | 16 | 14 | -2 |  |
| f70 | 19 | 17 | -2 |  |
| f71 | 8 | 11 | +3 |  |
| f72 | 1013 | 11 | -1002 | old > maxsteps |
| f73 | 1013 | 15 | -998 | old > maxsteps |
| f74 | 1013 | 13 | -1000 | old > maxsteps |
| f75 | 511 | 12 | -499 | old > maxsteps; different roots 0.33333333 / 0.33333333 |
| f76 | 1063 | 1015 | -48 | old > maxsteps |
| f77 | 1013 | 1012 | -1 | old > maxsteps |
| f78 | 45 | 29 | -16 |  |
| f79 | 1018 | 1015 | -3 | old > maxsteps |
| f80 | 23 | 25 | +2 | different roots -0.05057284 / -0.050905845 |
| f81 | 49 | 42 | -7 |  |
| f82 | 5 | 10 | +5 |  |
| f83 | 1013 | 17 | -996 | old > maxsteps; different roots 0.19851485 / 0.05 |
| f84 | 25 | 14 | -11 | different roots 5.0020744 / 3.0125024 |
| f85 | 17 | 18 | +1 |  |
| f86 | 21 | 17 | -4 |  |
| f87 | 8 | 12 | +4 |  |
| f88 | 18 | 14 | -4 |  |
| f89 | 19 | 18 | -1 |  |
| f90 | 18 | 17 | -1 |  |
| f91 | 19 | 16 | -3 |  |
| f92 | 29 | 24 | -5 |  |
| f93 | 29 | 24 | -5 |  |
| f94 | 29 | 24 | -5 |  |
| f95 | 28 | 25 | -3 |  |
| f96 | 28 | 22 | -6 |  |
| f97 | 30 | 24 | -6 |  |
| f98 | 30 | 24 | -6 |  |
| f99 | 30 | 24 | -6 |  |
| f100 | 838 | 16 | -822 | old > maxsteps |
| f101 | 1399 | 1005 | -394 | old > maxsteps |

</details>

## 1000 digits (solver precision 3345 bits)

| | problems | old | new | change |
|---|---|---|---|---|
| all | 101 | 72049 | 27412 | -62.0 % |
| superlinear | 80 | 2396 | 1454 | -39.3 % |
| bisection-bound | 21 | 69653 | 25958 | -62.7 % |

New better on 84, worse on 9, same on 8. Solved: old 101, new 101. More steps than the default maxsteps: old 22, new 0.

| time, s | old | new | new, gmpy2 |
|---|---:|---:|---:|
| all 101 | 5.415 | 1.317 | 0.633 |

`find_root_mp` gives the same root and evaluations as the new ModAB on all 101 problems.

On gmpy2 the root and the evaluations are the same on all 101 problems.

<details><summary>Per problem</summary>

| func | old | new | diff | notes |
|---|---:|---:|---:|---|
| f01 | 3 | 6 | +3 |  |
| f02 | 19 | 17 | -2 |  |
| f03 | 21 | 17 | -4 |  |
| f04 | 18 | 15 | -3 |  |
| f05 | 17 | 15 | -2 |  |
| f06 | 19 | 16 | -3 |  |
| f07 | 19 | 16 | -3 |  |
| f08 | 21 | 18 | -3 |  |
| f09 | 17 | 16 | -1 |  |
| f10 | 18 | 18 | +0 |  |
| f11 | 19 | 19 | +0 |  |
| f12 | 19 | 16 | -3 |  |
| f13 | 20 | 20 | +0 |  |
| f14 | 21 | 18 | -3 |  |
| f15 | 18 | 14 | -4 |  |
| f16 | 16 | 17 | +1 |  |
| f17 | 16 | 17 | +1 |  |
| f18 | 19 | 19 | +0 |  |
| f19 | 20 | 18 | -2 |  |
| f20 | 21 | 19 | -2 |  |
| f21 | 18 | 16 | -2 |  |
| f22 | 18 | 17 | -1 |  |
| f23 | 18 | 18 | +0 |  |
| f24 | 3336 | 16 | -3320 | old > maxsteps |
| f25 | 3335 | 16 | -3319 | old > maxsteps |
| f26 | 3336 | 18 | -3318 | old > maxsteps |
| f27 | 51 | 10 | -41 |  |
| f28 | 52 | 10 | -42 |  |
| f29 | 670 | 13 | -657 | old > maxsteps; different roots 3.0 / 3.0 |
| f30 | 21 | 18 | -3 |  |
| f31 | 11 | 16 | +5 |  |
| f32 | 21 | 16 | -5 |  |
| f33 | 20 | 19 | -1 |  |
| f34 | 19 | 16 | -3 |  |
| f35 | 24 | 20 | -4 |  |
| f36 | 3353 | 11 | -3342 | old > maxsteps |
| f37 | 25 | 20 | -5 |  |
| f38 | 3341 | 3341 | +0 | old > maxsteps |
| f39 | 3341 | 3341 | +0 | old > maxsteps |
| f40 | 3341 | 3341 | +0 | old > maxsteps |
| f41 | 20 | 17 | -3 |  |
| f42 | 19 | 18 | -1 |  |
| f43 | 3338 | 9 | -3329 | old > maxsteps |
| f44 | 3338 | 9 | -3329 | old > maxsteps |
| f45 | 3338 | 9 | -3329 | old > maxsteps |
| f46 | 23 | 20 | -3 |  |
| f47 | 24 | 21 | -3 |  |
| f48 | 22 | 18 | -4 |  |
| f49 | 19 | 15 | -4 |  |
| f50 | 20 | 18 | -2 |  |
| f51 | 18 | 15 | -3 |  |
| f52 | 23 | 21 | -2 |  |
| f53 | 21 | 17 | -4 |  |
| f54 | 17 | 15 | -2 |  |
| f55 | 18 | 15 | -3 |  |
| f56 | 18 | 16 | -2 |  |
| f57 | 19 | 15 | -4 |  |
| f58 | 17 | 14 | -3 |  |
| f59 | 19 | 17 | -2 |  |
| f60 | 17 | 14 | -3 |  |
| f61 | 20 | 17 | -3 |  |
| f62 | 18 | 15 | -3 |  |
| f63 | 18 | 15 | -3 |  |
| f64 | 21 | 14 | -7 |  |
| f65 | 18 | 16 | -2 |  |
| f66 | 21 | 17 | -4 |  |
| f67 | 21 | 19 | -2 |  |
| f68 | 16 | 14 | -2 |  |
| f69 | 18 | 15 | -3 |  |
| f70 | 21 | 18 | -3 |  |
| f71 | 8 | 13 | +5 |  |
| f72 | 3338 | 11 | -3327 | old > maxsteps |
| f73 | 3338 | 16 | -3322 | old > maxsteps |
| f74 | 3338 | 14 | -3324 | old > maxsteps |
| f75 | 1673 | 13 | -1660 | old > maxsteps; different roots 0.33333333 / 0.33333333 |
| f76 | 3532 | 3340 | -192 | old > maxsteps |
| f77 | 3338 | 3337 | -1 | old > maxsteps |
| f78 | 3501 | 2411 | -1090 | old > maxsteps |
| f79 | 3343 | 3340 | -3 | old > maxsteps |
| f80 | 26 | 27 | +1 | different roots -0.05057284 / -0.050905845 |
| f81 | 92 | 73 | -19 |  |
| f82 | 5 | 10 | +5 |  |
| f83 | 3338 | 15 | -3323 | old > maxsteps; different roots 0.19851485 / 0.05 |
| f84 | 27 | 17 | -10 | different roots 5.0020744 / 3.0125024 |
| f85 | 19 | 20 | +1 |  |
| f86 | 22 | 19 | -3 |  |
| f87 | 8 | 12 | +4 |  |
| f88 | 20 | 16 | -4 |  |
| f89 | 22 | 20 | -2 |  |
| f90 | 21 | 18 | -3 |  |
| f91 | 21 | 18 | -3 |  |
| f92 | 32 | 27 | -5 |  |
| f93 | 31 | 25 | -6 |  |
| f94 | 31 | 25 | -6 |  |
| f95 | 30 | 26 | -4 |  |
| f96 | 31 | 25 | -6 |  |
| f97 | 32 | 26 | -6 |  |
| f98 | 31 | 25 | -6 |  |
| f99 | 32 | 26 | -6 |  |
| f100 | 2782 | 18 | -2764 | old > maxsteps |
| f101 | 4735 | 3332 | -1403 | old > maxsteps |

</details>

