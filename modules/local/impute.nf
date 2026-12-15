// Imputation of a release. Beagle 5.5 phases and imputes the released participants' array genotypes against the
// held-out 1000 Genomes reference panel. chrX is imputed in three segments (PAR1, non-PAR, PAR2): outside the PARs
// male genotypes are haploid, as in the panel. Beagle's genotype probabilities are written to BGEN by the package
// (ploidy from genetic sex), read back by PLINK 2 as a check, and published only after validation. Scoring against
// the participants' true genotypes (restricted linkage) writes aggregate accuracy only.

// One chromosome's map from the Beagle map archive (PLINK format, chromosome names without 'chr')
process IMPUTE_MAP {
    tag "${chrom}"
    label 'bcftools'

    input:
    val chrom          // 20 | X
    path maps_zip

    output:
    tuple val(chrom), path("plink.chr${chrom}.GRCh38.map")

    script:
    """
    unzip -p ${maps_zip} no_chr_in_chrom_field/plink.chr${chrom}.GRCh38.map > plink.chr${chrom}.GRCh38.map
    test -s plink.chr${chrom}.GRCh38.map
    """
}

// Reference panel: the held-out samples' biallelic SNVs and indels polymorphic among them, GT only, release
// chromosome names and IDs (CHR:POS:REF:ALT), and their allele counts (frequency bins for scoring). Cut into the
// imputation segments: Beagle reads reference markers beyond its interval, and requires each sample's ploidy to be
// the same throughout the reference file (males are haploid on chrX only outside the PARs).
process IMPUTE_REFERENCE {
    tag "${chrom}"
    label 'bcftools'
    label 'process_medium'

    input:
    tuple val(chrom), path(vcf), path(tbi), val(segments)   // chrom 20 | X; the 1000 Genomes panel; [[name, span]]
    path reference_samples

    output:
    tuple val(chrom), path('segment_*.vcf.gz'), path('segment_*.vcf.gz.tbi'), emit: segments
    tuple val(chrom), path("reference_${chrom}.ac.tsv.gz"),                     emit: ac

    script:
    def cuts = segments.collect { name, span ->
        span == chrom
            ? "ln reference_${chrom}.vcf.gz segment_${name}.vcf.gz; ln reference_${chrom}.vcf.gz.tbi segment_${name}.vcf.gz.tbi"
            : "bcftools view --no-version -r ${span} reference_${chrom}.vcf.gz -Oz -o segment_${name}.vcf.gz; tabix -p vcf segment_${name}.vcf.gz"
    }.join('\n    ')
    """
    set -o pipefail
    tail -n +2 ${reference_samples} | cut -f1 > samples.txt
    echo "chr${chrom} ${chrom}" > rename.txt
    bcftools view --no-version -S samples.txt ${vcf} -Ou \\
        | bcftools view --no-version -m2 -M2 -v snps,indels -c 1:minor -Ou \\
        | bcftools annotate --no-version -x INFO,^FORMAT/GT --rename-chrs rename.txt \\
            --set-id '%CHROM:%POS:%REF:%ALT' -Ou \\
        | bcftools +fill-tags --no-version -Oz -o reference_${chrom}.vcf.gz --threads ${task.cpus} -- -t AC,AN
    tabix -p vcf reference_${chrom}.vcf.gz
    bcftools query -f '%ID\\t%AC\\t%AN\\n' reference_${chrom}.vcf.gz | bgzip -l 1 > reference_${chrom}.ac.tsv.gz
    ${cuts}
    """
}

// The release's regional pVCF files of one chromosome, joined; its sample order, males and females (genetic sex)
process IMPUTE_TARGET {
    tag "${chrom}"
    label 'bcftools'

    input:
    val chrom
    path release, stageAs: 'release'
    val release_id

    output:
    tuple val(chrom), path("target_${chrom}.vcf.gz"), path("target_${chrom}.vcf.gz.tbi"), path("order_${chrom}.txt"),
          path('males.txt'), path('females.txt')

    script:
    """
    ls release/pvcf/array_${release_id}_chr${chrom}_part*.vcf.gz | sort > parts.txt
    test -s parts.txt
    bcftools concat --no-version -f parts.txt -Oz -o target_${chrom}.vcf.gz
    tabix -p vcf target_${chrom}.vcf.gz
    bcftools query -l target_${chrom}.vcf.gz > order_${chrom}.txt
    awk 'NR > 2 && \$4 == 1 { print \$1 }' release/samples/array_${release_id}.sample > males.txt
    awk 'NR > 2 && \$4 == 2 { print \$1 }' release/samples/array_${release_id}.sample > females.txt
    """
}

// One segment of a chromosome. In the chrX non-PAR segment, male calls become haploid: homozygous calls keep their
// allele; heterozygous calls (impossible in a male outside the PARs) become missing, and are counted
process IMPUTE_SEGMENT {
    tag "${segment}"
    label 'bcftools'

    input:
    tuple val(chrom), val(segment), val(span), val(haploid_males), path(target), path(tbi), path(order),
          path(males), path(females)

    output:
    tuple val(chrom), val(segment), val(span), path("${segment}.vcf.gz"), path("${segment}.vcf.gz.tbi"), emit: vcf
    tuple val(chrom), val(segment), path("${segment}.stats.tsv"),                                         emit: stats

    script:
    def header = "printf 'segment\\tvariants\\tsamples\\tmales_haploid\\tmale_het_calls_set_missing\\n' > ${segment}.stats.tsv"
    if (haploid_males)
        """
        set -o pipefail
        bcftools view --no-version -r ${span} -S ${males} ${target} -Ou \\
            | bcftools +setGT --no-version -Ou -- -t q -i 'GT="het"' -n . 2> setgt.log \\
            | bcftools +fixploidy --no-version -Ob -o males.bcf -- -f 1
        bcftools index males.bcf
        bcftools view --no-version -r ${span} -S ${females} ${target} -Ob -o females.bcf --write-index
        # merge adds INFO/AC and INFO/AN: remove them; then restore the release's sample order
        bcftools merge --no-version -m none males.bcf females.bcf -Ou \\
            | bcftools annotate --no-version -x INFO -Ou \\
            | bcftools view --no-version -S ${order} -Oz -o ${segment}.vcf.gz
        tabix -p vcf ${segment}.vcf.gz
        het_alleles=\$(awk '/^Filled/ { print \$2 }' setgt.log)
        ${header}
        printf '%s\\t%s\\t%s\\t%s\\t%s\\n' ${segment} \$(bcftools index -n ${segment}.vcf.gz) \$(wc -l < ${order}) \\
            \$(wc -l < ${males}) \$(( \${het_alleles:-0} / 2 )) >> ${segment}.stats.tsv
        rm males.bcf* females.bcf*
        """
    else
        """
        bcftools view --no-version -r ${span} ${target} -Oz -o ${segment}.vcf.gz
        tabix -p vcf ${segment}.vcf.gz
        ${header}
        printf '%s\\t%s\\t%s\\t0\\t0\\n' ${segment} \$(bcftools index -n ${segment}.vcf.gz) \$(wc -l < ${order}) \\
            >> ${segment}.stats.tsv
        """
}

// Beagle 5.5: phasing and imputation together, with genotype probabilities. Results depend on the seed and the
// thread count, both fixed by params, so identical inputs give identical outputs.
// A reference segment in Beagle's bref3 format: the same phased genotypes, read faster and held in far less memory
// than VCF (the chrX non-PAR VCF reference left Beagle at its heap limit)
process IMPUTE_BREF3 {
    tag "${segment}"
    label 'beagle'
    memory 4.GB

    input:
    tuple val(segment), path(vcf)

    output:
    tuple val(segment), path("segment_${segment}.bref3")

    script:
    def xmx = (task.memory.toMega() * 0.85) as long
    """
    java -Xmx${xmx}m -jar /usr/local/share/bref3.jar ${vcf} > segment_${segment}.bref3
    """
}

process IMPUTE_BEAGLE {
    tag "${segment}"
    label 'beagle'
    cpus   { params.impute_threads }
    memory { params.impute_memory }

    input:
    tuple val(chrom), val(segment), val(span), path(target), path(tbi), path(reference), path(map)   // reference: bref3

    output:
    tuple val(chrom), val(segment), path("${segment}.imputed.vcf.gz"), emit: vcf
    path "${segment}.imputed.log",                                     emit: log

    script:
    def xmx = (task.memory.toMega() * 0.85) as long
    """
    beagle -Xmx${xmx}m gt=${target} ref=${reference} map=${map} chrom=${span} out=${segment}.imputed gp=true \\
        nthreads=${params.impute_threads} seed=${params.impute_seed}
    """
}

// A chromosome's segments, in genomic order, as text: the variant table (Beagle's AF, DR2 and imputed/typed flag),
// and every sample's dosage (DS) and genotype probabilities (GP)
process IMPUTE_DUMP {
    tag "${chrom}"
    label 'bcftools'
    label 'process_medium'

    input:
    tuple val(chrom), val(segments), path(vcfs)       // segments in genomic order

    output:
    tuple val(chrom), path("imputed_${chrom}.variants.tsv.gz"), path("imputed_${chrom}.ds.tsv.gz"),
          path("imputed_${chrom}.gp.tsv.gz")

    script:
    def files = segments.collect { s -> "${s}.imputed.vcf.gz" }.join(' ')
    """
    set -o pipefail
    { printf 'id\\tchrom\\tpos\\tref\\talt\\taf\\tdr2\\timputed\\n'
      for f in ${files}; do
          bcftools query -f '%ID\\t%CHROM\\t%POS\\t%REF\\t%ALT\\t%INFO/AF\\t%INFO/DR2\\t%INFO/IMP\\n' \$f
      done | awk -F'\\t' -v OFS='\\t' '{ \$8 = (\$8 == "1") ? 1 : 0; print }'
    } | bgzip -l 1 > imputed_${chrom}.variants.tsv.gz
    for f in ${files}; do bcftools query -f '%ID[\\t%DS]\\n' \$f; done | bgzip -@ 2 -l 1 > imputed_${chrom}.ds.tsv.gz &
    ds=\$!
    for f in ${files}; do bcftools query -f '%ID[\\t%GP]\\n' \$f; done | tr ',' '\\t' | bgzip -@ 2 -l 1 \\
        > imputed_${chrom}.gp.tsv.gz
    wait \$ds
    """
}

// BGEN v1.2 (8 bits, unphased) from Beagle's genotype probabilities, ploidy from genetic sex
process IMPUTE_BGEN {
    tag "${chrom}"
    label 'python'

    input:
    tuple val(chrom), path(variants), path(ds), path(gp), path(order)
    path release, stageAs: 'release'
    val release_id

    output:
    tuple val(chrom), path("imputed_${release_id}_chr${chrom}.bgen")

    script:
    """
    biobank-release impute-write-bgen --gp ${gp} --ds ${ds} --variants ${variants} --order ${order} \\
        --sample-file release/samples/array_${release_id}.sample --out imputed_${release_id}_chr${chrom}.bgen
    """
}

process IMPUTE_BGI {
    tag "${chrom}"
    label 'bgenix'

    input:
    tuple val(chrom), path(bgen)

    output:
    tuple val(chrom), path(bgen), path("${bgen}.bgi")

    script:
    """
    bgenix -g ${bgen} -index
    """
}

// Independent reader: PLINK 2 reads a random sample of each BGEN's variants and writes their dosages
process IMPUTE_READBACK {
    tag "${chrom}"
    label 'plink2'
    memory 2.GB

    input:
    tuple val(chrom), path(bgen), path(bgi)
    path release, stageAs: 'release'
    val release_id

    output:
    path "readback_${chrom}.vcf"

    script:
    def par = chrom == 'X' ? '--split-par hg38' : ''
    def mem = (task.memory.toMega() * 0.8) as long
    """
    plink2 --bgen ${bgen} ref-first --sample release/samples/array_${release_id}.sample ${par} \\
        --thin-count ${params.impute_readback_variants} --seed ${params.impute_seed} \\
        --export vcf vcf-dosage=DS-force id-paste=iid --out readback_${chrom} --threads ${task.cpus} --memory ${mem}
    """
}

// Imputed release laid out with its manifest, data dictionary and notes, in the work directory
process IMPUTE_ASSEMBLE {
    tag "${rel.id}"
    label 'python'

    input:
    val rel
    path bgen, stageAs: 'staged/*'
    path variants, stageAs: 'staged/*'
    path stats, stageAs: 'stats/*'
    path logs, stageAs: 'logs/*'
    path reference_ac, stageAs: 'reference/*'
    path release, stageAs: 'release'

    output:
    path "imputed_${rel.id}"

    script:
    """
    biobank-release impute-assemble --staged-dir staged --stats stats/* --beagle-logs logs/* \\
        --reference-ac reference/* --release-dir release --release-id ${rel.id} --freeze-date ${rel.freeze} \\
        --seed ${params.impute_seed} --threads ${params.impute_threads} --out-dir imputed_${rel.id}
    """
}

// Publishes the imputed release only if every check passes
process IMPUTE_VALIDATE {
    tag "${rel.id}"
    label 'python'
    publishDir path: { "${params.outdir}/imputation" }, mode: 'copy'

    input:
    val rel
    path imputed, stageAs: 'assembled'
    path dosage, stageAs: 'dosage/*'
    path readback, stageAs: 'readback/*'
    path release, stageAs: 'release'

    output:
    path "imputed_${rel.id}",                  emit: release
    path "validation_imputed_${rel.id}.json",  emit: report

    script:
    """
    biobank-release impute-validate --imputed-dir assembled --dosage dosage/* --readback readback/* \\
        --release-dir release --release-id ${rel.id} --out validation_imputed_${rel.id}.json
    cp -rL assembled imputed_${rel.id}
    """
}

// Restricted: the participants' true genotypes (1000 Genomes panel) in release order, for scoring only
process IMPUTE_TRUTH {
    tag "${chrom}"
    label 'bcftools'

    input:
    tuple val(chrom), path(vcf), path(tbi), path(order)
    path linkage

    output:
    tuple val(chrom), path("truth_${chrom}.tsv.gz")

    script:
    """
    set -o pipefail
    awk -F'\\t' 'NR == FNR { if (FNR > 1) k[\$1] = \$2; next } { print k[\$1] }' ${linkage} ${order} > kgp.txt
    if grep -qx '' kgp.txt; then echo "released participant without a linkage entry" >&2; exit 1; fi
    echo "chr${chrom} ${chrom}" > rename.txt
    bcftools view --no-version -S kgp.txt ${vcf} -Ou \\
        | bcftools view --no-version -m2 -M2 -v snps,indels -Ou \\
        | bcftools annotate --no-version -x INFO --rename-chrs rename.txt -Ou \\
        | bcftools query -f '%CHROM:%POS:%REF:%ALT[\\t%GT]\\n' | bgzip -@ 2 -l 1 > truth_${chrom}.tsv.gz
    """
}

// Accuracy of one chromosome against the truth: pooled sums by frequency bin, super-population and sex, and each
// imputed variant's true r2 beside Beagle's DR2
process IMPUTE_SCORE {
    tag "${chrom}"
    label 'python'
    memory 4.GB

    input:
    tuple val(chrom), path(variants), path(dosage), path(truth), path(reference_ac)
    path linkage
    path release, stageAs: 'release'
    val release_id

    output:
    path "score_${chrom}.json",              emit: sums
    path "score_${chrom}.variants.tsv.gz",   emit: variants

    script:
    """
    biobank-release impute-score --chrom ${chrom} --dosage ${dosage} --variants ${variants} --truth ${truth} \\
        --reference-ac ${reference_ac} --linkage ${linkage} --sample-file release/samples/array_${release_id}.sample \\
        --out-prefix score_${chrom}
    """
}

process IMPUTE_SCORE_SUMMARY {
    label 'python'
    publishDir "${params.outdir}/imputation/scoring", mode: 'copy'

    input:
    path sums, stageAs: 'sums/*'
    path variants, stageAs: 'variants/*'
    val release_id

    output:
    path "imputation_accuracy_${release_id}.json"
    path "*.tsv"
    path "*.png"

    script:
    """
    biobank-release impute-score-summary --sums sums/* --variants variants/* --release-id ${release_id} --out-dir .
    """
}
