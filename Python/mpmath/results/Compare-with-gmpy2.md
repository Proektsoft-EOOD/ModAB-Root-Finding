# find_root_mp on gmpy2 vs mpmath

The 101 problems of ModAB_test.py solved by `modab_rational.find_root_mp` with
mpmath's `mp` context and with `ctx=gmpy2`, with f written with the functions of
the same library. *Same* counts the problems with the same evaluations and the
same root, to the last bit. Times are for all problems, including f, best of 3.

mpmath 1.5.0a2.dev39+g7783b37e7, backend: gmpy, gmpy2 2.3.2 (MPFR 4.2.2), Python 3.14.11.

| Digits | Evals mpmath | Evals gmpy2 | Same | mpmath, s | gmpy2, s | Ratio |
|---:|---:|---:|---:|---:|---:|---:|
| 15 | 2212 | 2212 | 101 of 101 | 0.0784 | 0.0213 | 3.7 |
| 30 | 3285 | 3285 | 101 of 101 | 0.1203 | 0.0272 | 4.4 |
| 100 | 8045 | 8045 | 101 of 101 | 0.3177 | 0.0828 | 3.8 |
| 300 | 21199 | 21199 | 101 of 101 | 0.8491 | 0.2559 | 3.3 |
| 1000 | 69191 | 69191 | 101 of 101 | 4.7192 | 2.5294 | 1.9 |
