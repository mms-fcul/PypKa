"""Build the Cython Monte Carlo extension.

Everything else is declared in pyproject.toml. The extension is compiled at
build time so that PypKa works on every supported CPython version instead of
relying on pre-built shared objects.
"""

import sys

from setuptools import Extension, setup

# Fused multiply-add changes rounding and can alter seeded MC trajectories.
flags = ["/fp:strict"] if sys.platform == "win32" else ["-ffp-contract=off"]

try:
    from Cython.Build import cythonize
except ImportError:  # pragma: no cover - Cython is a build requirement
    ext_modules = [Extension("pypka.mc.mc", ["pypka/mc/mc.c"], extra_compile_args=flags)]
else:
    ext_modules = cythonize(
        [Extension("pypka.mc.mc", ["pypka/mc/mc.pyx"], extra_compile_args=flags)],
        compiler_directives={"language_level": "3"},
    )

setup(ext_modules=ext_modules)
