#!/usr/bin/env bash
# Build the project's own container image. It is tagged with the package version and a hash of everything
# baked into it, and conf/image.config points the pipeline at that hash tag, so a code change changes the
# container name and Nextflow's -resume cannot reuse results computed with older code.
set -euo pipefail
cd "$(dirname "$0")/.."
VERSION=$(uv run python -c "import biobank_release; print(biobank_release.__version__)")
uv export --no-dev --no-hashes --no-emit-project --format requirements-txt > containers/python/requirements.txt
HASH=$(cat containers/python/Dockerfile containers/python/requirements.txt pyproject.toml \
       $(find src -name '*.py' | LC_ALL=C sort) | sha256sum | cut -c1-12)
TAG="biobank-release:${VERSION}-${HASH}"
rm -rf dist && uv build --wheel -q
docker build -q -t "$TAG" -t "biobank-release:${VERSION}" -f containers/python/Dockerfile . >/dev/null
printf "// Written by bin/build-images.sh: the image built from the current sources.\nparams.img_python = '%s'\n" "$TAG" > conf/image.config
echo "built $TAG"
