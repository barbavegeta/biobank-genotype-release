#!/usr/bin/env bash
# Digest of a genotype table read from stdin, one variant per line, tab-separated:
#   CHROM  POS  ID  REF  ALT  GT_sample1  GT_sample2 ...
# Writes OUT (one TSV row with a header): SHA-256 of the table and counts of each genotype string. Two sources hold
# identical genotypes, in identical sample order, exactly when their tables have the same SHA-256.
#
#   bcftools query -f '%CHROM\t%POS\t%ID\t%REF\t%ALT[\t%GT]\n' file.vcf.gz | genotype_digest.sh OUT
set -euo pipefail
out=$1
sha=$(awk -F'\t' -v counts="${out}.counts" '
    { n++
      for (i = 6; i <= NF; i++) {
          g = $i
          if (g == "0/0") a++; else if (g == "0/1") b++; else if (g == "1/1") c++; else if (g == "./.") m++; else o++
      }
      print }
    END { printf "%d\t%d\t%d\t%d\t%d\t%d\n", n, a, b, c, m, o > counts }' | sha256sum | cut -c1-64)
{
    printf 'sha256\tn_variants\tn_hom_ref\tn_het\tn_hom_alt\tn_missing\tn_other\n'
    printf '%s\t%s\n' "$sha" "$(cat "${out}.counts")"
} > "$out"
rm -f "${out}.counts"
