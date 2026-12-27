#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")/.."
mkdir -p dist
if [[ -n "$(ls -A dist)" ]]; then
    echo "Use an empty dist directory to avoid mixing releases." >&2
    exit 1
fi

image=quay.io/pypa/manylinux_2_28_x86_64@sha256:277f0f39fe27975b3e40beaab66f459089f574bd0429b84baa319052a9fada8a
docker run --rm -i --platform linux/amd64 --user "$(id -u):$(id -g)" \
    -v "$PWD:/src:ro" -v "$PWD/dist:/out" -w /tmp -e HOME=/tmp \
    "$image" bash -eu -o pipefail <<'BUILD'
export PATH=/opt/python/cp312-cp312/bin:$PATH
python -m venv tools
tools/bin/python -m pip install build twine
mkdir source release
tar -C /src --exclude=__pycache__ --exclude='*.so' --exclude=mc.c \
    -cf - pyproject.toml setup.py MANIFEST.in README.md LICENSE pypka | tar -C source -xf -
tools/bin/python -m build --sdist --outdir release source
for abi in cp39 cp310 cp311 cp312 cp313 cp314; do
    python=/opt/python/$abi-$abi/bin/python
    "$python" -m pip wheel --no-deps --no-cache-dir -w raw release/*.tar.gz
    auditwheel repair --plat manylinux_2_28_x86_64 -w release raw/*-"$abi-$abi"-*.whl
    auditwheel show release/*-"$abi-$abi"-*.whl
done
tools/bin/python -m twine check release/*
cp release/* /out/
BUILD
