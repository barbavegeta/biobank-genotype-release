#!/usr/bin/env bash
# Harmonise a merged genotype VCF/BCF to the release conventions (runs in the bcftools container).
#
#   harmonise_vcf.sh IN REF.fa OUT_PREFIX
#
#   1. split multi-allelic records into biallelic records          (bcftools norm -m -any)
#   2. check REF against GRCh38; swap/flip REF/ALT and recode GTs   (bcftools +fixref -m flip)
#      for non-ambiguous SNPs whose ALT (or reverse complement) matches the reference
#   3. left-normalise; exclude records whose REF still mismatches    (bcftools norm -f REF -c wx)
#   4. drop exact duplicate records                                  (bcftools norm -d exact)
#   5. canonical unphased heterozygote order 0/1 (swaps and splits can leave 1/0; array calls are unphased)
#   6. numeric chromosome names (20, X) and IDs CHR:POS:REF:ALT; INFO removed
#   7. verify: zero REF mismatches remain, all records biallelic, IDs unique, no 1/0 genotypes
#
# Writes OUT_PREFIX.bcf (+ .csi) and OUT_PREFIX.harmonise.tsv (step counts).
set -euo pipefail
in=$1; ref=$2; out=$3
stats=${out}.harmonise.tsv
count() { bcftools view -H "$1" | wc -l; }
log() { printf '%s\t%s\n' "$1" "$2" >> "$stats"; }
: > "$stats"

log records_in "$(count "$in")"
log multiallelic_records_in "$(bcftools view -H -m3 "$in" | wc -l)"

bcftools norm -m -any "$in" -Ob -o step1.bcf 2> step1.log
log records_after_split "$(count step1.bcf)"

bcftools +fixref step1.bcf -Ob -o step2.bcf -- -f "$ref" -m flip 2> step2.log
for t in none swap flip err skip; do
    log "fixref_${t}" "$(bcftools query -f '%INFO/FIXREF\n' step2.bcf | grep -c "^${t}" || true)"
done
log fixref_genotypes_recoded "$(bcftools query -f '%INFO/FIXREF\n' step2.bcf | grep -c 'GT' || true)"

bcftools norm -f "$ref" -c wx step2.bcf -Ob -o step3.bcf 2> step3.log
norm_field() { awk -F'\t' -v k="$2" '/^Lines/ {split($2, a, "/"); print a[k]}' "$1"; }
log ref_mismatch_excluded "$(norm_field step3.log 5)"
log realigned "$(norm_field step3.log 4)"

bcftools norm -d exact step3.bcf -Ob -o step4.bcf 2> step4.log
log duplicates_removed "$(( $(count step3.bcf) - $(count step4.bcf) ))"

log het_genotypes_reordered "$(bcftools query -f '[%GT\n]' step4.bcf | grep -c '^1/0$' || true)"
bcftools +setGT step4.bcf -Ob -o step5.bcf -- -t q -i 'GT="het"' -n c:0/1 2> step5.log

printf 'chr20\t20\nchr22\t22\nchrX\tX\nchrY\tY\nchrM\tMT\n' > chr_map.txt
bcftools annotate -x INFO --rename-chrs chr_map.txt step5.bcf -Ou \
  | bcftools annotate --set-id '%CHROM:%POS:%REF:%FIRST_ALT' -Ob -o "${out}.bcf" --write-index=csi
log records_out "$(count "${out}.bcf")"

# verification: fail the task on any violation
mism=$(bcftools norm -f "$ref" -c w step4.bcf -Ou 2>&1 >/dev/null | grep -c 'REF_MISMATCH' || true)
multi=$(bcftools view -H -m3 "${out}.bcf" | wc -l)
dups=$(bcftools query -f '%ID\n' "${out}.bcf" | sort | uniq -d | wc -l)
badchr=$(bcftools query -f '%CHROM\n' "${out}.bcf" | grep -vcE '^([0-9]+|X|Y|MT)$' || true)
revhet=$(bcftools query -f '[%GT\n]' "${out}.bcf" | grep -c '^1/0$' || true)
log check_ref_mismatches_remaining "$mism"
log check_multiallelic_remaining "$multi"
log check_duplicate_ids "$dups"
log check_non_numeric_chrom "$badchr"
log check_noncanonical_het "$revhet"
if [ "$mism" -ne 0 ] || [ "$multi" -ne 0 ] || [ "$dups" -ne 0 ] || [ "$badchr" -ne 0 ] || [ "$revhet" -ne 0 ]; then
    echo "harmonisation checks failed:" >&2; cat "$stats" >&2; exit 1
fi
