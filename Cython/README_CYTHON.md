# Cython ModAB Implementation

## Building

To build the Cython extension:

```bash
python setup.py build_ext --inplace
```

This will generate a compiled extension module (`.pyd` on Windows, `.so` on Linux/Mac).

## Usage

```python
import cymodab

# Example: Find root of x^2 - 2 = 0 in interval [0, 2]
def f(x):
    return x * x - 2

root = cymodab.modAB_root(f, 0.0, 2.0)
print(f"Root: {root}")  # Should be approximately sqrt(2) ≈ 1.414
```

## Algorithm

`modAB_root(f, x1, x2, y=0.0, xtol=1e-14, ytol=0.0, maxiter=200)` finds the root of `f(x) = y` with the rational modified Anderson-Björck method (RModAB). It is a port of the reference implementation in `C#/Root/Solvers/RModAB.cs`, and evaluates `f` at the same points as [C/src/ModAB.c](../C/src/ModAB.c) for the same tolerance. By default, the two tolerances differ: here it is `xtol·max(1, |x|)`, and `aTol + rTol·|x|` in C and C#.

The method starts with bisection and switches to a rational interpolation through four points when the function is close enough to linear. Its order of convergence is typically 1.870 per evaluation. At [flat (multiple) roots](../README.md#flat-roots), it finds the multiplicity `m` during bisection and interpolates `|f|^(1/m)`, whose root is simple. It does the same at [steep roots](../README.md#steep-roots), where `m < 1`, which it finds from its slow interpolation steps. The full description is in the [main README](../README.md#-how-it-works).

## Optimizations Applied

1. **C-level types**: All variables use C types. The points of the bracket are C structs
2. **One Python call per evaluation**: `<double>f(x) - y` converts the result of `f` first and subtracts in C. Without the cast, the subtraction is done on Python objects, which allocates two more of them each time
3. **Forced inlining**: The helpers (`rational_step`, `closing_step`, etc.) are `cdef inline ... noexcept nogil`, and `setup.py` defines `CYTHON_INLINE` so that the compiler has to inline them
4. **IEEE-strict optimization**: Compiled with `/O2 /fp:precise` (MSVC) or `-O3 -ffp-contract=off` (GCC/Clang). Fast-math is not used: the solver relies on NaN/inf semantics, and reassociation changes the iterates
5. **C division**: `cdivision=True` skips the check for division by zero. The solver also needs it: a point at infinity makes some of the terms infinite or NaN

Calling `f` through `PyObject_Vectorcall` directly, or keeping the points in separate variables instead of structs, made no measurable difference.

## Performance

Total for the 101 problems of [RootBenchmark.py](RootBenchmark.py), 200 iterations each, with `f` in Python:

| | cybrentq | pymodab | **cymodab** |
|---|---:|---:|---:|
| Evaluations | 2811 | 1257 | **1259** |
| Time, ms | 108.4 | 49.9 | **49.9** |
| Factor | 2.17x | 1.00x | **1.00x** |

pymodab 1.2.9 is the same solver. Its tolerance is `atol + rtol·|x|` instead of `xtol·max(1, |x|)`, and its difference in evaluations comes from there (f23 and f52). The details are in [BenchmarkResults.md](BenchmarkResults.md).

Most of the time is spent in calling `f`: for `math.sin` with 8 evaluations, 430 of 605 ns, although it is a builtin. So, there is little left to gain in the solver itself.

## Annotation

The build process creates `cymodab.html` showing which lines are pure C (white) vs Python interaction (yellow). Review this to identify any remaining bottlenecks.
