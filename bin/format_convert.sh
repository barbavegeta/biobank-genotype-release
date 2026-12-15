#!/usr/bin/env bash
# Format benchmark: write one regional file of the release, given as pVCF, in another format.
#
#   format_convert.sh FORMAT VCF PSAM PREFIX
#
#   bgen  PREFIX.bgen, .bgen.bgi, .sample   the release's own commands (RELEASE_BGEN, RELEASE_BGI)
#   pgen  PREFIX.pgen, .pvar.zst, .psam     PLINK 2 with the variant table zstd-compressed (vzs)
#   vcz   PREFIX.vcz                        bio2zarr's two steps (explode, then encode), its default chunks
# PSAM lists the pVCF's samples with sex NA, as the release's BGEN export does. Every tool runs single-threaded.
set -euo pipefail
format=$1; vcf=$2; psam=$3; prefix=$4
case $format in
    bgen)
        plink2 --vcf "$vcf" --psam "$psam" --split-par hg38 --make-pgen --out "$prefix.split" \
            --threads 1 --memory 1000 --silent
        plink2 --pfile "$prefix.split" --merge-par --export bgen-1.2 bits=8 ref-first id-paste=iid --out "$prefix" \
            --threads 1 --memory 1000 --silent
        rm "$prefix.split".* "$prefix.log"
        bgenix -g "$prefix.bgen" -index -clobber 2>/dev/null
        ;;
    pgen)
        plink2 --vcf "$vcf" --psam "$psam" --make-pgen vzs --out "$prefix" --threads 1 --memory 1000 --silent
        rm "$prefix.log"
        ;;
    vcz)
        rm -rf "$prefix.icf" "$prefix.vcz"
        vcf2zarr explode -Q -p 0 "$vcf" "$prefix.icf"
        vcf2zarr encode -Q -p 0 "$prefix.icf" "$prefix.vcz"
        rm -rf "$prefix.icf"
        ;;
    *)
        echo "unknown format: $format" >&2; exit 2 ;;
esac
