
# ModAB Root-Finding Algorithm

This repository provides efficient implementations of the **Modified Anderson-Björck (ModAB)** bracketing root-finding algorithm [1] for solving nonlinear equations of the form `f(x) = 0`.

Available in **C**, **C#**, **C++ (ROOT.CERN framework)**, **Python**, **Julia**, **Zig**, **Rust**, **Java**, **TypeScript**, , **MATLAB/Octave**, and **Excel/VBA**.   

[![PyPI Downloads](https://static.pepy.tech/personalized-badge/pymodab?period=total&units=INTERNATIONAL_SYSTEM&left_color=BLACK&right_color=GREEN&left_text=downloads)](https://pepy.tech/projects/pymodab)

## ✨ Features

- **Guaranteed convergence** - Bracketing approach ensures the root is always found.
- **Great performance** - Fewer function evaluations than Brent, Ridders, and other popular methods. Being simple and lightweight, it has very little computational overhead per iteration.
- **Worst-case optimality** - Retains the worst-case optimality of Bisection for the hard cases.
- **Cross-platform** - Python package that works on Windows, Linux, and macOS.
- **Multiple languages** - Use in your preferred environment.
- **Extensive testing and benchmarking** - The algorithm is benchmark against a broad set of test functions of many different types.

## 📕 Algorithm Overview

The ModAB algorithm combines the reliability of bisection with the speed of the Anderson-Björck method:

1. **Bisection phase** - Starts with bisection to ensure stability
2. **Linearity detection** - Monitors when the function behavior is close enough to linear
3. **False-position acceleration** - Switches to false-position method when conditions are favorable
4. **Anderson-Björck correction** - Applies A&B corrections to prevent stalling
5. **[Rational interpolation](Notes_On_The_Rational_ModAB.pdf)** - Bends the secant step to follow the curvature of the function, using a rational model through the A&B-corrected bracket endpoints and the endpoints it dropped: a 4-point model with the last endpoint dropped on each side, or a 3-point model with the last dropped endpoint while one side has none yet; the step is kept within 0.7 of the distance from the A&B secant point to the nearer endpoint
6. **Closing step** - Keeps each new point at least half the tolerance away from the endpoint just evaluated, so a one-sided convergence still closes the bracket
7. **Adaptive fallback** - Returns to bisection if progress slows

This hybrid approach achieves superlinear convergence at simple roots while maintaining the worst-case optimality of bisection. With the 4-point model, the order is typically 1.870 per function evaluation. It drops to 1.618 when all new points fall on one side of the root, and can reach 2 for some functions, such as `exp(x) - 1`.
The current version with steps 5 and 6 is called **Rational ModAB (RModAB)**.

## 🎬 Interactive demos

Four browser demos, nothing to install:

| Demo | | What it shows |
| --- | :---: | --- |
| [**Interactive block scheme**](https://proektsoft-eood.github.io/ModAB-Root-Finding/Rational-ModAB-block-scheme/) | <a href="https://proektsoft-eood.github.io/ModAB-Root-Finding/Rational-ModAB-block-scheme/"><img src="docs/Rational-ModAB-block-scheme/favicon.svg" width="64" height="64" alt=""></a> | The six blocks of RModAB, each unfolding into its decisions and formulas. |
| [**Algorithm, step by step**](https://proektsoft-eood.github.io/ModAB-Root-Finding/ModAB-step-by-step/) | <a href="https://proektsoft-eood.github.io/ModAB-Root-Finding/ModAB-step-by-step/"><img src="docs/ModAB-step-by-step/favicon.svg" width="64" height="64" alt=""></a> | An animated walk through a single RModAB solve: the bisection phase, the switch to Anderson–Björck, the rational correction and the fallback. |
| [**Side by side with Brent and Chandrupatla**](https://proektsoft-eood.github.io/ModAB-Root-Finding/Side-by-side-benchmark-vs-Brent-and-Chandrupatla/) | <a href="https://proektsoft-eood.github.io/ModAB-Root-Finding/Side-by-side-benchmark-vs-Brent-and-Chandrupatla/"><img src="docs/Side-by-side-benchmark-vs-Brent-and-Chandrupatla/favicon.svg" width="64" height="64" alt=""></a> | The three methods on the same function and initial interval, one iteration per step, over the 101-function test set. Each panel draws the model its own method interpolates with. |
| [**Arbitrary precision with MPFR**](https://proektsoft-eood.github.io/ModAB-Root-Finding/ModAB-multiple-precision/) | <a href="https://proektsoft-eood.github.io/ModAB-Root-Finding/ModAB-multiple-precision/"><img src="docs/ModAB-multiple-precision/favicon.svg" width="64" height="64" alt=""></a> | A root to thousands of digits with RModAB on GNU MPFR in WebAssembly: the function with the bracket and the root, the convergence curve and the measured order of convergence. |

Sources in [`docs/`](docs).

## ⏱️ Benchmarks

&emsp;&emsp;[For 101 functions test set](Test%20functions.pdf)

<img width="600" alt="Function evaluations and execution time of each method relative to RModAB (C# benchmark, 101 test functions)" src="Benchmark_factors.png" />

### Times

| Method        | Mean      | Error    | StdDev   |
|-------------- |----------:|---------:|---------:|
| Bisection     |  91.06 us | 1.421 us | 1.259 us |
| FalsePosition | 369.86 us | 3.857 us | 3.419 us |
| Illinois      | 154.06 us | 1.957 us | 1.635 us |
| AndersonBjork | 219.20 us | 3.701 us | 3.462 us |
| ITP           | 238.97 us | 4.452 us | 4.165 us |
| Ridders       | 105.17 us | 2.015 us | 2.156 us |
| Brent         | 120.57 us | 2.048 us | 1.916 us |
| ModAB         |  58.04 us | 0.614 us | 0.574 us |
|**RModAB**     |**55.94 us**|**0.295 us**|**0.276 us**|

*BenchmarkDotNet v0.15.8, .NET 10.0.12 x64 RyuJIT x86-64-v4  
Windows 11 (10.0.26300.10251)  
Intel Core i7-1065G7 CPU 1.30GHz 8 logical and 4 physical cores + 16 GB RAM

### Number of Evaluations

|Func | bs | fp | ill | AB | ITP | Rid | Br | ModAB | **RModAB**
| --: | --: | --: | --: | --: | --: | --: | --: | --: | --: 
| SumAll |  4835 | 11192 |  4087 |  5267 |  3337 |  3354 |  3141 |  1992 |**1844**
|  Valid |  4428 | 10715 |  3486 |  4666 |  2925 |  2897 |  2699 |  1705 |**1561**
|    Ave |  47.6 | 115.2 |  37.5 |  50.2 |  31.5 |  31.2 |  29.0 |  18.3 |**16.8**
|   Mean |  45.2 |  68.4 |  22.1 |  22.6 |  24.8 |  22.2 |  17.2 |  14.7 |**13.2**
| StdDev |   8.9 |  88.2 |  49.4 |  69.6 |  19.1 |  33.7 |  39.4 |  14.7 |**14.3**
| Median |  49.0 | 202.0 |  15.0 |  13.0 |  23.0 |  17.0 |  12.0 |  12.0 |**11.0**
|    Max |    53 |   202 |   202 |   202 |    55 |   202 |   142 |    78 |**58**
| BestAt |    14 |     5 |     0 |    16 |     4 |     2 |    17 |    19 |**69**
|WorstAt |    38 |    50 |     5 |    13 |     2 |     3 |     0 |     1 |**1**
|   Succ |    93 |    46 |    88 |    80 |    93 |    91 |    93 |    93 |**93**
|Invalid |     8 |     8 |     8 |     8 |     8 |     8 |     8 |     8 |**8**
|  False |     0 |    19 |     0 |     0 |     0 |     2 |     0 |     0 |**0**
|MaxIter |     0 |    28 |     5 |    13 |     0 |     0 |     0 |     0 |**0**


[Detailed results](Benchmark%20results%20RModAB.md)

## 📄 License

MIT License - see the [LICENSE](C/LICENSE) file for details.

## 🧮 Implementations in other software/libraries

Calcpad - 					https://calcpad.eu   							- C#  
Root-Fortran - 				https://github.com/jacobwilliams/roots-fortran	- Fortran  
ROOT.CERN - 				https://github.com/root-project/root			- C++  
SCiML/NonlinearSolve.jl - 	https://github.com/SciML/NonlinearSolve.jl		- Julia  
JuliaMath/Roots.jl -		https://github.com/JuliaMath/Roots.jl			- Julia  
PyModAB - 					https://pypi.org/project/pymodab/				- Python/C

## 📖 References

1. Tomov, L.; Ganchovski, N. Global Convergence and Reliable Stopping in a Safeguarded Modified Anderson–Björck Method. Algorithms 2026, 19, 1067. https://doi.org/10.3390/a19121067

2. Ganchovski, N.; Smith, O.; Rackauckas, C.; Tomov, L.; Traykov, A. Improvements to the Modified Anderson–Björck (modAB) Root-Finding Algorithm. Algorithms 2026, 19, 332. https://doi.org/10.3390/a19050332

3. Ganchovski N. Structural Analysis by Functional Modeling in the Cloud.  PhD Thesis **2025**, UACEG, Sofia

4. Ganchovski, N.; Traykov, A. (2023). "Modified Anderson-Björck's method for solving non-linear equations in structural mechanics." *IOP Conference Series: Materials Science and Engineering*, 1276(1), 012010. [DOI: 10.1088/1757-899X/1276/1/012010](https://doi.org/10.1088/1757-899X/1276/1/012010)

5. Ganchovski, N.; Tomov, L. (2026). ["Notes on the rational modAB"](Notes_On_The_Rational_ModAB.pdf)

## 📚 Citations

1. Galvão, Henrique & Silva, Valdelírio. (2024). Classes de Métodos Numéricos não Convencionais para Determinação de Raízes de Funções. [DOI: 10.13140/RG.2.2.24088.57606](https://doi.org/10.13140/RG.2.2.24088.57606)

2. Błonka, Adrian. (2025). Optimization of Network Tied-Arch Bridges with Metaheuristic and Gradient-based Algorithms. https://www.researchgate.net/publication/405267708

3. Yarndley, Jack & Evans, Adam & Zhou, Xingyu & Wijayatunga, Minduli & Armellin, Roberto. (2026). Exoplanetary Tour Design with Solar Sails: TheAntipodes Results in the GTOC13 Problem. [DOI: 10.48550/arXiv.2607.10150](https://doi.org/10.48550/arXiv.2607.10150)

4. Pacchioni, P., Mercurio, A., Winkel, P., & Minganti, F. (2026). Diagonal, Switching, and Locally Optimal Unraveling for efficient quantum trajectories in metastable open quantum systems. https://arxiv.org/abs/2610.36067

## 🐝Contributing

Contributions are welcome. You can open an issue or submit a pull request.
