from setuptools import setup, Extension
from setuptools.command.build_ext import build_ext
from Cython.Build import cythonize
import numpy as np

# IEEE-strict optimization flags per compiler. No fast-math: the solver relies on
# NaN/inf semantics, and reassociation changes the iterates. No -march=native: the
# binary must run on other CPUs. No FMA contraction, so results match other builds.
# CYTHON_INLINE is what Cython puts for `cdef inline`. The plain keyword leaves the helpers of
# the solver as calls (3 % slower on the benchmark, 7 % when f is a builtin), so it is forced.
GCC_ARGS = ['-O3', '-ffp-contract=off',
            '-DCYTHON_INLINE=inline __attribute__((always_inline))']
COMPILE_ARGS = {
    'msvc': ['/O2', '/fp:precise', '/DCYTHON_INLINE=__forceinline'],
    'unix': GCC_ARGS,     # GCC and Clang
    'mingw32': GCC_ARGS,
}


class BuildExt(build_ext):
    def build_extensions(self):
        args = COMPILE_ARGS.get(self.compiler.compiler_type, [])
        for ext in self.extensions:
            ext.extra_compile_args = args
        super().build_extensions()


extensions = [
    Extension(
        "cymodab",
        ["cymodab.pyx"],
    )
]

setup(
    name="cymodab",
    cmdclass={'build_ext': BuildExt},
    ext_modules=cythonize(
        extensions,
        compiler_directives={
            'language_level': "3",
            'boundscheck': False,
            'wraparound': False,
            'cdivision': True,
            'initializedcheck': False,
        },
        annotate=True,  # Creates HTML file showing Python/C interaction
    ),
)
