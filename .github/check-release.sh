#!/usr/bin/env bash
set -euo pipefail

# Only the tests and artifacts, never the source package, enter the runtime.
cd "$(dirname "$0")/.."
python_version=${1:?Specify a Python version, e.g. 3.12}
mounts=()
if [[ -z ${PYPI_VERSION:-} ]]; then
    mounts+=(-v "$PWD/dist:/dist:ro")
    if [[ -n ${SOLVER_WHEELS:-} ]]; then
        mounts+=(-v "$SOLVER_WHEELS:/solver:ro")
    fi
fi
docker run --rm -i --platform linux/amd64 -w /check -e PYPI_VERSION \
    -v "$PWD/tests:/check/tests:ro" -v "$PWD/.github/check_wheel.py:/check/check_wheel.py:ro" \
    "${mounts[@]}" "python:$python_version-slim-bookworm" bash -eu -o pipefail <<'CHECK'
export PIP_ONLY_BINARY=:all: OMP_NUM_THREADS=1
if [[ -n ${PYPI_VERSION:-} ]]; then
    package=pypka
    version="==$PYPI_VERSION"
else
    abi=$(python -c 'import sys; print("cp%d%d" % sys.version_info[:2])')
    wheels=(/dist/pypka-*-"$abi-$abi"-*manylinux_2_28_x86_64*.whl)
    [[ ${#wheels[@]} == 1 && -f ${wheels[0]} ]]
    package=${wheels[0]}
    version=
    if [[ -d /solver ]]; then
        export PIP_FIND_LINKS=/solver
    fi
fi
python -m pip install "$package$version"
python -m pip check
python -I check_wheel.py --check
pypka doctor
python -c 'from importlib.util import find_spec; assert find_spec("delphi4py") is None'
python -m pip install pytest==8.4.2
python -m pytest -q -p no:cacheprovider tests/test_end_to_end.py::test_default_cli tests/test_replay.py
python -m pip install "$package[delphi]$version"
python -m pip check
python -c 'import delphi4py'
pypka doctor
python -m pytest -q -p no:cacheprovider tests/test_end_to_end.py::test_default_cli \
    tests/test_end_to_end.py::test_delphi_cli
CHECK
