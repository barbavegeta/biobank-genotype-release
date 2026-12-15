#!/usr/bin/env bash
# Re-solve the format-benchmark image's conda environment and write its explicit lock file (every package by URL
# and MD5). Run by hand when a tool version changes; containers/formatbench/Dockerfile installs only from the lock.
set -euo pipefail
cd "$(dirname "$0")/.."
docker run --rm -u "$(id -u):$(id -g)" -e HOME=/tmp -v "$PWD/containers/formatbench:/out" \
    mambaorg/micromamba:2.10.0-ubuntu24.04@sha256:c3897a06f87c1c13f038188b3665a8c4162da62eac5109ae6a939d1e290dcefa \
    bash -c 'micromamba create -y -q -p /tmp/env -c conda-forge -c bioconda --override-channels --strict-channel-priority \
                 bcftools=1.25=h118bc1c_1 plink2=2.0.0a7.post13=hea6131b_0 bgenix=1.1.7=h6839a9a_6 \
                 bio2zarr=0.2.1=pyhdfd78af_0 time=1.9=h280c20c_1 procps-ng=4.0.6=h18c060e_0 >/dev/null
             micromamba env export -p /tmp/env --explicit --md5 > /out/conda-linux-64.lock'
echo "wrote containers/formatbench/conda-linux-64.lock"
