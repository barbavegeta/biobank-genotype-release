#!/usr/bin/env bash
# Build the project's own container images. Each is tagged with a hash of everything baked into it, and
# conf/image.config points the pipeline at those tags, so a code change changes the container name and
# Nextflow's -resume cannot reuse results computed with older code.
set -euo pipefail
cd "$(dirname "$0")/.."
VERSION=$(uv run python -c "import biobank_release; print(biobank_release.__version__)")
uv export --no-dev --no-hashes --no-emit-project --format requirements-txt > containers/python/requirements.txt
HASH=$(cat containers/python/Dockerfile containers/python/requirements.txt pyproject.toml \
       $(find src -name '*.py' | LC_ALL=C sort) | sha256sum | cut -c1-12)
TAG="biobank-release:${VERSION}-${HASH}"
rm -rf dist && uv build --wheel -q
docker build -q -t "$TAG" -t "biobank-release:${VERSION}" -f containers/python/Dockerfile . >/dev/null
echo "built $TAG"

# bgenix (BGEN reference implementation), tagged with a hash of its Dockerfile
BGENIX_TAG="bgenix:1.1.7-$(sha256sum containers/bgenix/Dockerfile | cut -c1-12)"
docker build -q -t "$BGENIX_TAG" -f containers/bgenix/Dockerfile containers/bgenix >/dev/null
echo "built $BGENIX_TAG"

printf "// Written by bin/build-images.sh: the images built from the current sources.\nparams.img_python = '%s'\nparams.img_bgenix = '%s'\n" \
    "$TAG" "$BGENIX_TAG" > conf/image.config
