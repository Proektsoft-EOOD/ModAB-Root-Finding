### Results summary

Code and benchmarks are based on this [Roots-Fortran](https://github.com/jacobwilliams/roots-fortran) 
by [Jacob Williams](https://github.com/jacobwilliams) fork:   
https://github.com/Proektsoft-EOOD/roots-fortran

Relative number of evaluations to modAB:

<img height="500" alt="Relative number of evaluations to modAB" src="results/Relative_evaluations.png" />
 
 Summary of results from the 157 function tests (`modab` is the rational modab, RModAB):
Method | bisection | false pos | abkk | barycentr | zhang | ridders | illinois | blendtf | itp | bdqrf | rbp | pegasus | toms748 | brent | brentq | A&B | brenth | muller | modab | chandr
-- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | --
Sum | 10130 | 89207 | 5080 | 8605 | 3884 | 3489 | 5319 | 6322 | 3925 | 3503 | 24279 | 5995 | 3482 | 3229 | 3227 | 13968 | 3167 | 4371 | 2451 | 2634
Ave | 45.4 | 400.0 | 22.8 | 38.6 | 17.4 | 15.6 | 23.9 | 28.3 | 17.6 | 15.7 | 108.9 | 26.9 | 15.6 | 14.5 | 14.5 | 62.6 | 14.2 | 19.6 | 11.0 | 11.8
Max | 86 | 1086 | 100 | 334 | 92 | 94 | 175 | 104 | 54 | 92 | 2052 | 204 | 148 | 128 | 128 | 1086 | 128 | 339 | 52 | 54
Mean | 42.9 | 104.9 | 19.9 | 31.2 | 15.8 | 13.8 | 16.4 | 24.3 | 14.8 | 13.7 | 16.0 | 15.8 | 12.2 | 11.7 | 11.7 | 16.5 | 11.4 | 12.5 | 10.0 | 10.8
Best | 10 | 8 | 0 | 3 | 1 | 6 | 8 | 10 | 10 | 9 | 21 | 34 | 40 | 45 | 45 | 48 | 52 | 56 | 114 | 46
Worst | 92 | 108 | 1 | 11 | 0 | 0 | 0 | 0 | 0 | 0 | 10 | 0 | 0 | 0 | 0 | 8 | 0 | 1 | 0 | 0
Median | 47.0 | 57.0 | 20.0 | 30.0 | 16.0 | 14.0 | 12.0 | 26.0 | 13.0 | 14.0 | 12.0 | 11.0 | 11.0 | 11.0 | 11.0 | 10.0 | 10.0 | 10.0 | 10.0 | 10.0
Std Dev | 10.7 | 480.4 | 15.1 | 39.6 | 10.2 | 10.8 | 27.4 | 15.5 | 12.3 | 10.3 | 417.8 | 37.0 | 17.9 | 15.1 | 15.1 | 202.1 | 15.2 | 34.2 | 6.5 | 6.8
Std Error | 0.72 | 32.17 | 1.01 | 2.65 | 0.68 | 0.73 | 1.83 | 1.04 | 0.82 | 0.69 | 27.98 | 2.48 | 1.20 | 1.01 | 1.01 | 13.53 | 1.02 | 2.29 | 0.43 | 0.46
Rel | 4.13 | 36.40 | 2.07 | 3.51 | 1.58 | 1.42 | 2.17 | 2.58 | 1.60 | 1.43 | 9.91 | 2.45 | 1.42 | 1.32 | 1.32 | 5.70 | 1.29 | 1.78 | 1.00 | 1.07

Detailed results are available here:
[Test_results.pdf](/Fortran/results/Test_results.pdf)

### Timing results

Wall-clock time of each solver over the 223 cases, median of 35 passes over the whole
set, with the per-call overhead of the library API removed (see below):

| Method | Evals | Time, µs | Rel |
|---|--:|--:|--:|
| chandr | 2634 | 69.1 | 0.96 |
| **modab** | **2451** | **71.9** | **1.00** |
| brenth | 3167 | 78.6 | 1.09 |
| brentq | 3227 | 79.9 | 1.11 |
| brent | 3229 | 85.1 | 1.18 |
| zhang | 3884 | 87.3 | 1.22 |
| ridders | 3489 | 88.4 | 1.23 |
| bdqrf | 3503 | 100.5 | 1.40 |
| abkk | 5080 | 116.9 | 1.63 |
| toms748 | 3482 | 120.7 | 1.68 |
| blendtf | 6322 | 125.9 | 1.75 |
| illinois | 5319 | 142.9 | 1.99 |
| muller | 4371 | 147.4 | 2.05 |
| itp | 3925 | 170.6 | 2.37 |
| barycentr | 8605 | 172.9 | 2.41 |
| pegasus | 5995 | 194.3 | 2.70 |
| bisection | 10130 | 214.6 | 2.99 |
| A&B | 13968 | 423.7 | 5.90 |
| rbp | 24279 | 781.9 | 10.88 |
| false pos | 89207 | 2596.3 | 36.13 |

Rel is relative to modab. Chandrupatla is the fastest, 4 % ahead of the rational modab
(RModAB): modab needs the fewest evaluations, 7 % fewer than Chandrupatla, but with the
4-point rational step each costs about 29.3 ns against 26.2 ns. With the 3-point step,
timed on 08.11.2026 (2522 evaluations, 27.4 ns each), modab was 2 % ahead of Chandrupatla. The test functions
are cheap; with a costlier function the fewer evaluations count for more.

Through the library API every call also pays a fixed 3–7 µs (stack trampolines for
internal procedures; a system call on Windows), which is 10–20 times modab's own run
time and makes the methods hard to tell apart: 1449 µs per pass through `root_scalar`
and 699 µs through `solver%solve` for modab, against 1524 µs and 696 µs for Chandrupatla.

Intel Core i7-1065G7, Windows 11, gfortran 16.1, fpm `--profile release`.
Details and method: [Timing_results.md](/Fortran/results/Timing_results.md)
