#!/usr/bin/env bash
# Print the file of a previous release that holds the region with the given coordinates (from its regions.bed),
# or fail: an incremental update must find every region of the new release, unchanged, in the previous one.
#
#   previous_region_file.sh RELEASE_DIR CHROM START END pvcf|bgen
set -euo pipefail
dir=$1; chrom=$2; start=$3; end=$4; kind=$5
case $kind in
    pvcf) col=6 ;;
    bgen) col=7 ;;
    *) echo "kind must be pvcf or bgen" >&2; exit 2 ;;
esac
f=$(awk -F'\t' -v c="$chrom" -v s="$start" -v e="$end" -v k="$col" \
    '$1 == c && $2 == s && $3 == e { print $k }' "$dir/regions.bed")
if [ -z "$f" ] || [ "$f" = "." ]; then
    echo "region $chrom:$start-$end has no $kind file in $dir" >&2
    exit 1
fi
echo "$dir/$f"
