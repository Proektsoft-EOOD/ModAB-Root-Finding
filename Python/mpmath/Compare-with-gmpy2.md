# find_root_mp on gmpy2 vs mpmath

The 101 problems of ModAB_test.py solved by `modab_rational.find_root_mp` with
mpmath's `mp` context and with `ctx=gmpy2`, with f written with the functions of
the same library. *Same* counts the problems with the same evaluations and the
same root, to the last bit. Times are for all problems, including f, best of 3.

mpmath 1.5.0a2.dev39+g7783b37e7, backend: gmpy, gmpy2 2.3.2 (MPFR 4.2.2), Python 3.14.11.

| Digits | Evals mpmath | Evals gmpy2 | Same | mpmath, s | gmpy2, s | Ratio |
|---:|---:|---:|---:|---:|---:|---:|
| 15 | 2218 | 2218 | 101 of 101 | 0.0735 | 0.0148 | 5.0 |
| 30 | 3294 | 3294 | 101 of 101 | 0.1059 | 0.0208 | 5.1 |
| 100 | 8031 | 8031 | 101 of 101 | 0.2519 | 0.0603 | 4.2 |
| 300 | 21204 | 21204 | 101 of 101 | 0.6903 | 0.2270 | 3.0 |
| 1000 | 70111 | 70111 | 101 of 101 | 4.4739 | 2.4883 | 1.8 |
