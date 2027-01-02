# find_root_mp on gmpy2 vs mpmath

The 101 problems of ModAB_test.py solved by `modab_rational.find_root_mp` with
mpmath's `mp` context and with `ctx=gmpy2`, with f written with the functions of
the same library. *Same* counts the problems with the same evaluations and the
same root, to the last bit. Times are for all problems, including f, best of 3.

mpmath 1.5.0a2.dev39+g7783b37e7, backend: gmpy, gmpy2 2.3.2 (MPFR 4.2.2), Python 3.14.11.

| Digits | Evals mpmath | Evals gmpy2 | Same | mpmath, s | gmpy2, s | Ratio |
|---:|---:|---:|---:|---:|---:|---:|
| 15 | 1418 | 1418 | 101 of 101 | 0.0645 | 0.0178 | 3.6 |
| 30 | 1850 | 1850 | 101 of 101 | 0.0826 | 0.0237 | 3.5 |
| 100 | 3726 | 3726 | 101 of 101 | 0.1833 | 0.0545 | 3.4 |
| 300 | 8562 | 8562 | 101 of 101 | 0.3802 | 0.1246 | 3.1 |
| 1000 | 27412 | 27412 | 101 of 101 | 1.2858 | 0.6001 | 2.1 |
