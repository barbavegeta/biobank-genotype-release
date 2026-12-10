#!/usr/bin/env bash
# Merge indexed single- or multi-sample VCF/BCFs into one BCF without joining records into multi-allelics.
#   merge_vcfs.sh FILE_LIST OUT.bcf [REGION]
set -euo pipefail
list=$1; out=$2; region=${3:-}
bcftools merge -m none ${region:+-r "$region"} -l "$list" -Ob -o "$out" --write-index=csi
