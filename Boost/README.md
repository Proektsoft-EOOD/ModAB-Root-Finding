## ModAB against the root finders of Boost.Math

A C++ benchmark of ModAB and RModAB against the generic root finders of [Boost.Math](https://www.boost.org/doc/libs/release/libs/math/doc/html/root_finding.html) 1.93 on the 101 test problems of this repository. The full output is in [Benchmark results.md](Benchmark%20results.md).

### 📊 Results

| | Boost `bisect` | Boost `toms748_solve` | ModAB | **RModAB** |
|:---|---:|---:|---:|---:|
| Problems solved, of 93 with a root | 93 | 92 | 93 | **93** |
| Evaluations, 93 problems | 4428 | 3233 | 1705 | **1559** |
| – 77 with a simple root | 3781 | 1091 | 992 | **866** |
| – 15 with a multiple root | **597** | 1940 | 671 | 651 |
| Evaluations per problem, 92,000 random brackets | 47.7 | 30.2 | 16.9 | **15.7** |
| Time, 100 problems | 99.0 µs | 162.0 µs | **54.1 µs** | 57.2 µs |
| Time, 77 problems with a simple root | 77.4 µs | 49.5 µs | **32.7 µs** | 33.4 µs |

* **Simple roots**: TOMS 748 needs 1.26 times the evaluations of RModAB. It takes 1.48 times as long, because its steps cost more arithmetic (about 45 against 39 ns per evaluation, f included).
* **ModAB and RModAB**: RModAB needs 9 % fewer evaluations than ModAB, but takes about 6 % longer here (2 % with Clang), because these functions are cheap and its rational step costs more arithmetic. It pays off when f takes longer to compute.
* **Multiple roots** (f ~ (x − r)ᵏ): TOMS 748 needs 3 times the evaluations, up to 185. It bisects only after three interpolation steps that together did not halve the bracket, so it can take four evaluations where bisection takes one. RModAB recognizes most of these roots as flat and uses plain bisection there. These 15 problems cause most of the difference in the totals.
* **Problem f100**: TOMS 748 fails, since f(0) = −∞ makes its first secant step NaN. With the left end at 1e-300 instead of 0 it finds the root in 27 evaluations.
* **Tighter tolerance**: with 4ε·|x|, the tightest one that Boost offers, TOMS 748 needs 1.25 times the evaluations of RModAB on simple roots. This tolerance is purely relative, so it cannot be met at a root x = 0: TOMS 748, ModAB and RModAB use up the 200 evaluations on f43, f44 and f101. TOMS 748 also does so on f45, f72 and f73.

### With derivatives

`newton_raphson_iterate`, `halley_iterate` and `schroder_iterate` start from the middle of the same bracket and get exact derivatives by automatic differentiation. Each value of f, f′ or f″ counts as one evaluation. They stop at the number of bits that the Boost documentation recommends.

| | Newton | Halley | Schröder | **RModAB** |
|:---|---:|---:|---:|---:|
| Problems solved, of 93 | 78 | 73 | 71 | **93** |
| – with 48 bits (7e-15) instead | 84 | 83 | 80 | **93** |
| Evaluations, 70 simple roots that all four solve | 1078 | 1218 | 1503 | **739** |
| Calls to the function object, same problems | 539 | **406** | 501 | 739 |

On these 70 problems they win if the derivatives are cheap: f′ below 0.37 of the cost of f for Newton, or f′ and f″ together below 0.82 for Halley and 0.48 for Schröder. They stay inside the interval but do not evaluate f at its ends, so they make no use of the sign change there and can fail. The starting point is a neutral choice; with a good initial guess they would do better.

### ⚖️ How the comparison is made

The methods themselves are described in the [main README](../README.md#-how-it-works).

* All bracketing methods stop at |b − a| ≤ 1e-14 + 1e-14·|x|. Boost gets it as a custom tolerance object, and its result is the middle of the bracket that it returns.
* Every method has a budget of 200 evaluations, including the two at the ends. A failure is charged 202, as in the C# benchmark. A root is accepted within the same tolerance of a known one.
* RModAB is [C/src/ModAB.c](../C/src/ModAB.c), compiled unchanged. [modab_2026.hpp](modab_2026.hpp) is a port of [ModAB.cs](../C%23/Root/Solvers/ModAB.cs). Their totals over the 101 problems, 1842 and 1992, equal those in [Benchmark results RModAB.md](../Benchmark%20results%20RModAB.md), and so does the 4835 of Boost's `bisect`.
* For the timing, every solver calls f through the same function pointer. Boost code that inlines a cheap f would be faster than here. The methods that use derivatives are not timed, since automatic differentiation costs more than hand-written derivatives.
* The random brackets are drawn around the roots of the same functions. Problem f27 is left out there: rounding errors change the sign of f many times around its quadruple root.
* `bracket_and_solve_root` is not included. It takes a guess instead of a bracket, and then calls `toms748_solve`.

Times: Intel Core i7-1065G7, Windows 11, GCC 16.2 (MSYS2 UCRT64), `-O3` for baseline x86-64, median of 300 rounds. The medians of three runs differed by up to 2 %. With Clang 21.1, RModAB is faster (53.4 µs for the 100 problems and 32.1 µs for the 77), and so is `bisect`, by 8–11 %. The other two change by 3 % or less.

### 🔨 Build

You need a C++20 compiler and the Boost headers, for example from the [release archive](https://github.com/boostorg/boost/releases). Nothing of Boost has to be built. The commands below were tested with GCC 16.2 of [MSYS2](https://www.msys2.org/) (package `mingw-w64-ucrt-x86_64-gcc`), in its UCRT64 shell; replace `path/to/boost` with the folder that contains `boost/math`:

```
mkdir bin
gcc -O3 -c ../C/src/ModAB.c -o bin/ModAB.o
g++ -std=c++20 -O3 -DBOOST_MATH_STANDALONE -isystem path/to/boost benchmark.cpp bin/ModAB.o -o bin/benchmark.exe
bin/benchmark.exe
```

With [Zig](https://ziglang.org/download/) 0.16, replace `gcc` with `zig cc` and `g++` with `zig c++`, and add `-target x86_64-windows-gnu`.

`benchmark counts`, `benchmark random` and `benchmark time` run only one part.
