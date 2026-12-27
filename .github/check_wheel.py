"""Check the installed release wheel or build a smoke-test wheel with Pixi."""

import os
from pathlib import Path
import shutil
from subprocess import check_call
import sys
from uuid import uuid4


def check_install():
    from importlib.machinery import EXTENSION_SUFFIXES

    import pypka
    from pypka.mc import mc
    from pypka.pb_backends import exit_guard

    # Pixi also exposes the editable checkout via system site-packages.
    root = Path(pypka.__file__).resolve().parent
    assert root.is_relative_to(sys.prefix), root
    for module, folder in ((mc, "mc"), (exit_guard, "pb_backends")):
        native = Path(module.__file__).resolve()
        assert native.parent == root / folder, native
        assert native.name.endswith(tuple(EXTENSION_SUFFIXES)), native
    tables = root / "clean" / "tables"
    for family in ("GROMOS", "AMBER", "CHARMM"):
        for suffix in ("DAT", "names"):
            data = tables / f"{family}.{suffix}"
            assert data.read_bytes().strip(), data
    for field in ("AMBER14SB", "CHARMM36m", "G54A7"):
        for name in ("DataBaseT.crg", "DataBaseT.siz", "sts/ASPtau1.st"):
            data = root / field / name
            assert data.read_bytes().strip(), data
    print(f"Verified package and native extensions in {root}")


def smoke_test():
    work = Path.cwd() / f".wheel-check-{uuid4().hex}"
    work.mkdir(mode=0o700)
    try:
        os.environ["TMPDIR"] = str(work)
        source = work / "source"
        source.mkdir()
        inputs = ("pyproject.toml", "setup.py", "MANIFEST.in", "README.md", "LICENSE")
        for name in inputs:
            shutil.copy(name, source)
        ignore = shutil.ignore_patterns("__pycache__", "*.so", "*.o", "mc.c", "build")
        shutil.copytree("pypka", source / "pypka", ignore=ignore)

        # Locked setuptools provides bdist_wheel without a separate wheel package.
        flags = ["--wheel", "--no-isolation", "--skip-dependency-check"]
        check_call([sys.executable, "-m", "build", *flags], cwd=source)
        (wheel,) = (source / "dist").glob("*.whl")

        check_call([sys.executable, "-m", "venv", "--system-site-packages", "env"], cwd=work)
        python = work / "env/bin/python"
        options = ["--no-index", "--no-deps", "--ignore-installed"]
        check_call([python, "-I", "-m", "pip", "install", *options, wheel], cwd=work)
        check_call([python, "-I", Path(__file__).resolve(), "--check"], cwd=work)
    finally:
        shutil.rmtree(work)


if __name__ == "__main__":
    if sys.argv[1:] == ["--check"]:
        check_install()
    else:
        smoke_test()
