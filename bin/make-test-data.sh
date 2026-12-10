#!/usr/bin/env bash
# Regenerate the committed test-profile inputs in tests/data (deterministic) and index the VCFs.
set -euo pipefail
cd "$(dirname "$0")/.."
rm -rf tests/data && uv run biobank-release make-test-data --out tests/data
docker run --rm -u "$(id -u):$(id -g)" -v "$PWD/tests/data:/d" -w /d quay.io/biocontainers/bcftools:1.25--h118bc1c_1 \
    sh -c 'for f in kgp_hc_panel/*.vcf.gz kgp_omni25/*.vcf.gz giab/*.vcf.gz; do tabix -f -p vcf "$f"; done'
docker run --rm -u "$(id -u):$(id -g)" -v "$PWD/tests/data:/d" -w /d quay.io/biocontainers/samtools:1.25--h9dcdb79_0 \
    samtools faidx reference/test_reference.fa.gz
du -sh tests/data
