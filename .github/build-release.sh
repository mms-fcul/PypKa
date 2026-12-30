#!/usr/bin/env bash
set -euo pipefail

# Builds the sdist and the wheels for the host architecture into an empty dist/.
# Given an sdist, builds only the wheels from it. RELEASE_ARCH=x86_64 or aarch64
# selects another architecture, which Docker then runs under emulation.
cd "$(dirname "$0")/.."
arch=${RELEASE_ARCH:-$(uname -m)}
case $arch in
    x86_64)
        image=quay.io/pypa/manylinux_2_28_x86_64@sha256:277f0f39fe27975b3e40beaab66f459089f574bd0429b84baa319052a9fada8a
        platform=linux/amd64
        ;;
    aarch64 | arm64)
        image=quay.io/pypa/manylinux_2_28_aarch64@sha256:26d6f1dc5123defd732bff3c3684b6b641176f73f1fedd14bf232193169de671
        platform=linux/arm64
        ;;
    *)
        echo "Unsupported architecture: $arch" >&2
        exit 1
        ;;
esac
mounts=()
if (($#)); then
    if [[ $# != 1 || ! -f $1 || $1 != *.tar.gz ]]; then
        echo "Usage: $0 [sdist.tar.gz]" >&2
        exit 1
    fi
    sdist=$(realpath "$1")
    mounts+=(-v "$sdist:/sdist/${sdist##*/}:ro")
fi
mkdir -p dist
if [[ -n "$(ls -A dist)" ]]; then
    echo "Use an empty dist directory to avoid mixing releases." >&2
    exit 1
fi

docker run --rm -i --platform "$platform" --user "$(id -u):$(id -g)" \
    -v "$PWD:/src:ro" -v "$PWD/dist:/out" "${mounts[@]}" -w /tmp -e HOME=/tmp \
    "$image" bash -eu -o pipefail <<'BUILD'
export PATH=/opt/python/cp312-cp312/bin:$PATH
python -m venv tools
tools/bin/python -m pip install build twine
mkdir release
if [[ -d /sdist ]]; then
    cp /sdist/*.tar.gz release/
else
    mkdir source
    tar -C /src --exclude=__pycache__ --exclude='*.so' --exclude=mc.c \
        -cf - pyproject.toml setup.py MANIFEST.in README.md LICENSE pypka | tar -C source -xf -
    tools/bin/python -m build --sdist --outdir release source
fi
for abi in cp39 cp310 cp311 cp312 cp313 cp314; do
    python=/opt/python/$abi-$abi/bin/python
    "$python" -m pip wheel --no-deps --no-cache-dir -w raw release/*.tar.gz
    auditwheel repair --plat "$AUDITWHEEL_PLAT" -w release raw/*-"$abi-$abi"-*.whl
    auditwheel show release/*-"$abi-$abi"-*.whl
done
tools/bin/python -m twine check release/*
if [[ -d /sdist ]]; then
    cp release/*.whl /out/
else
    cp release/* /out/
fi
BUILD
