#!/usr/bin/env bash
# Format benchmark: one researcher query on one format, answered with the tool a researcher would use on it.
#
#   format_query.sh FORMAT QUERY PREFIX ARG OUT
#
#   QUERY    ARG                        selection
#   region   CHROM:FROM-TO              every variant with its position in the window, all samples
#   samples  file of sample IDs         every variant, those samples
#   variant  file holding one ID        that variant (ID = CHROM:POS:REF:ALT), all samples
#
#   FORMAT   files                                 tool
#   pvcf     PREFIX.vcf.gz + .tbi                  bcftools (region and variant through the tabix index)
#   bgen     PREFIX.bgen + .bgen.bgi + .sample     bgenix through the index, then PLINK 2 (samples: PLINK 2 alone)
#   pgen     PREFIX.pgen + .pvar.zst + .psam       PLINK 2
#   vcz      PREFIX.vcz                            Python, zarr and numpy (bin/vcz_counts.py)
#
# Every query decodes the selected genotypes and writes genotype counts per variant to OUT, in the tool's own form
# (bcftools: ID, NS, AC_Het, AC_Hom; PLINK 2: .gcount table; vcz_counts.py: ID, hom-ref, het, hom-alt, missing);
# biobank-release formats-check reads all three. Every tool runs single-threaded.
set -euo pipefail
format=$1; query=$2; prefix=$3; arg=$4; out=$5
tmp=$(mktemp -d "${TMPDIR:-/tmp}/fq.XXXXXX")
trap 'rm -rf "$tmp"' EXIT
plink=(--threads 1 --memory 1000 --silent --geno-counts --out "$tmp/out")

bcftools_counts() {    # stdin: BCF; stdout: per-variant sample and allele counts
    bcftools +fill-tags -Ou -- -t NS,AC_Het,AC_Hom | bcftools query -f '%ID\t%NS\t%AC_Het\t%AC_Hom\n'
}

case $format:$query in
    pvcf:region)
        bcftools view -I -r "$arg" --regions-overlap pos -Ou "$prefix.vcf.gz" | bcftools_counts > "$out" ;;
    pvcf:samples)
        bcftools view -I -S "$arg" -Ou "$prefix.vcf.gz" | bcftools_counts > "$out" ;;
    pvcf:variant)
        IFS=: read -r chrom pos _ < "$arg"
        bcftools view -I -r "$chrom:$pos" --regions-overlap pos -i "ID=@$arg" -Ou "$prefix.vcf.gz" \
            | bcftools_counts > "$out" ;;
    bgen:region)
        bgenix -g "$prefix.bgen" -incl-range "$arg" > "$tmp/sub.bgen" 2>/dev/null
        plink2 --bgen "$tmp/sub.bgen" ref-first --sample "$prefix.sample" "${plink[@]}"
        mv "$tmp/out.gcount" "$out" ;;
    bgen:samples)
        plink2 --bgen "$prefix.bgen" ref-first --sample "$prefix.sample" --keep "$arg" "${plink[@]}"
        mv "$tmp/out.gcount" "$out" ;;
    bgen:variant)
        bgenix -g "$prefix.bgen" -incl-rsids "$arg" > "$tmp/sub.bgen" 2>/dev/null
        plink2 --bgen "$tmp/sub.bgen" ref-first --sample "$prefix.sample" "${plink[@]}"
        mv "$tmp/out.gcount" "$out" ;;
    pgen:region)
        chrom=${arg%%:*}; range=${arg#*:}
        plink2 --pfile "$prefix" vzs --chr "$chrom" --from-bp "${range%-*}" --to-bp "${range#*-}" "${plink[@]}"
        mv "$tmp/out.gcount" "$out" ;;
    pgen:samples)
        plink2 --pfile "$prefix" vzs --keep "$arg" "${plink[@]}"
        mv "$tmp/out.gcount" "$out" ;;
    pgen:variant)
        plink2 --pfile "$prefix" vzs --extract "$arg" "${plink[@]}"
        mv "$tmp/out.gcount" "$out" ;;
    vcz:region|vcz:samples|vcz:variant)
        vcz_counts.py "$prefix.vcz" "--$query" "$arg" "$out" ;;
    *)
        echo "unknown format or query: $format $query" >&2; exit 2 ;;
esac
