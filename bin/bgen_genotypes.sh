#!/usr/bin/env bash
# Read a BGEN file back with bgenix (the reference implementation) and print the same genotype table that
#   bcftools query -f '%CHROM\t%POS\t%ID\t%REF\t%ALT[\t%GT]\n'
# prints for a VCF: bgenix writes GT (thresholded from the stored probabilities) and GP; only GT is kept, and the
# ID column is the BGEN rsid field. Sample IDs from the BGEN file go to SAMPLES_OUT, one per line.
#
#   bgen_genotypes.sh FILE.bgen SAMPLES_OUT
set -euo pipefail
bgen=$1; samples_out=$2
bgenix -g "$bgen" -vcf 2> /dev/null | awk -F'\t' -v OFS='\t' -v samples="$samples_out" '
    /^##/ { next }
    /^#CHROM/ { for (i = 10; i <= NF; i++) print $i > samples; next }
    { split($3, id, ";")
      line = $1 OFS $2 OFS id[1] OFS $4 OFS $5
      for (i = 10; i <= NF; i++) { split($i, f, ":"); line = line OFS f[1] }
      print line }'
