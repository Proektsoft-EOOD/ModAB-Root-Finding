"""
Build script for the optional native extension pymodab._modab.

The extension targets the CPython Limited API (abi3), so a single binary per
platform works on many Python versions. It is built at one of two levels:

  Python 3.12 and later build for the Limited API 3.12 (wheel tag cp312-abi3),
  which has the vectorcall protocol: f is called faster and the arguments of
  find_root are read without a tuple and a dict.
  Earlier versions build for the Limited API 3.8 (wheel tag cp38-abi3).

A release has both wheels for each platform, and pip takes the cp312 one on
Python 3.12 and later. Set PYMODAB_ABI=cp38 to build the 3.8 level with a later
Python, for testing.

If the extension cannot be compiled, the package still installs and falls back
to the ctypes wrapper around the shared libraries shipped in src/pymodab.

Set PYMODAB_PURE=1 to build a pure-Python (ctypes only) py3-none-any wheel.
"""

import os
import sys
import sysconfig

from setuptools import Extension, setup
from setuptools.command.build_ext import build_ext
from setuptools.command.bdist_wheel import bdist_wheel

if sys.version_info >= (3, 12) and os.environ.get("PYMODAB_ABI", "") != "cp38":
    LIMITED_API, ABI_TAG = 0x030C0000, "cp312"
else:
    LIMITED_API, ABI_TAG = 0x03080000, "cp38"
PURE = os.environ.get("PYMODAB_PURE", "") not in ("", "0")

# Prebuilt libraries for the ctypes fallback, shipped for every platform
FALLBACK_LIBS = {
    "ModAB.dll", "ModAB.lib", "ModAB.pdb",
    "libModAB.so", "libModAB_x64.dylib", "libModAB_arm64.dylib",
}


class BuildExt(build_ext):
    def run(self):
        super().run()
        # A wheel with the extension needs no ctypes libraries: they are dead
        # weight, and the wheel repair tools reject the foreign architectures
        # among them (an arm64 dylib cannot sit in an x86_64 macOS wheel).
        # The sdist and the pure wheel keep all of them.
        if self.extensions and all(os.path.exists(p) for p in self.get_outputs()):
            for lib in sorted(FALLBACK_LIBS):
                path = os.path.join(self.build_lib, "pymodab", lib)
                if os.path.exists(path):
                    self.announce(f"removing ctypes fallback library {lib}", level=2)
                    os.remove(path)

    def build_extensions(self):
        if self.compiler.compiler_type != "msvc":
            for ext in self.extensions:
                ext.extra_compile_args += ["-O2"]
                if sys.platform != "win32":
                    ext.libraries += ["m"]  # exp and log
        super().build_extensions()

    def get_libraries(self, ext):
        # With MinGW on Windows, link to python3.dll (stable ABI) instead of
        # python3XY.dll, so the abi3 binary works on every Python version.
        libs = super().get_libraries(ext)
        if sys.platform == "win32" and self.compiler.compiler_type != "msvc":
            libs = ["python3" if lib.startswith("python3") else lib for lib in libs]
        return libs


class BdistWheel(bdist_wheel):
    def finalize_options(self):
        super().finalize_options()
        if ext_modules:
            self.py_limited_api = ABI_TAG


ext_modules = []
# The Limited API is only available on CPython builds with the GIL
if (
    not PURE
    and sys.implementation.name == "cpython"
    and sysconfig.get_config_var("Py_GIL_DISABLED") != 1
):
    ext_modules.append(
        Extension(
            "pymodab._modab",
            ["src/pymodab/_modab.c"],
            define_macros=[("Py_LIMITED_API", hex(LIMITED_API))],
            py_limited_api=True,
            optional=True,
        )
    )

setup(
    ext_modules=ext_modules,
    cmdclass={"build_ext": BuildExt, "bdist_wheel": BdistWheel},
)
