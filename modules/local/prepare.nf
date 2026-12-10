// Data preparation: participant/reference split, array site list, and the array error model.

process KING_TABLE {
    tag "chr20"
    label 'plink2'
    label 'process_high'
    publishDir "${params.outdir}/restricted/split", mode: 'copy'

    input:
    tuple val(chrom), path(vcf), path(tbi)

    output:
    path 'king.kin0', emit: kin0
    path 'king.log',  emit: log

    script:
    """
    plink2 --vcf ${vcf} --snps-only just-acgt --max-alleles 2 \\
        --set-all-var-ids '@:#:\$r:\$a' --new-id-max-allele-len 300 missing --rm-dup exclude-all \\
        --maf ${params.king_maf} --make-king-table --king-table-filter 0.0442 \\
        --threads ${task.cpus} --memory ${(task.memory.toMega() * 0.8) as long} --out king
    """
}

process SPLIT_SAMPLES {
    label 'python'
    publishDir "${params.outdir}/restricted/split", mode: 'copy', pattern: '{split.tsv,king_screen_dropped.tsv}'
    publishDir "${params.outdir}/prepare", mode: 'copy', pattern: '{split_summary.json,reference_panel_samples.tsv}'

    input:
    path ped_population
    path pedigree
    path sample_info
    path related
    path kin0

    output:
    path 'split.tsv',              emit: split
    path 'split_summary.json',     emit: summary
    path 'king_screen_dropped.tsv'
    path 'reference_panel_samples.tsv', emit: reference_samples

    script:
    """
    biobank-release split --ped-population ${ped_population} --pedigree ${pedigree} \\
        --sample-info ${sample_info} --related ${related} --king ${kin0} \\
        --n-participants ${params.n_participants} --seed ${params.split_seed} --king-threshold ${params.king_threshold} \\
        --out-roles split.tsv --out-acted king_screen_dropped.tsv --out-summary split_summary.json \\
        --out-reference-samples reference_panel_samples.tsv
    """
}

process OMNI_SITES {
    label 'bcftools'

    input:
    tuple path(omni), path(omni_tbi)

    output:
    path 'omni_sites_grch37.tsv'

    script:
    """
    bcftools query -r 20,X -f '%CHROM\\t%POS\\t%ID\\t%REF\\t%ALT\\t%INFO/AC\\t%INFO/AN\\n' ${omni} > omni_sites_grch37.tsv
    """
}

process OMNI_BED {
    label 'python'

    input:
    path omni_sites

    output:
    path 'omni_grch37.bed'

    script:
    """
    biobank-release omni-bed --omni-sites ${omni_sites} --out omni_grch37.bed
    """
}

process LIFTOVER {
    label 'liftover'
    publishDir "${params.outdir}/prepare/array_sites", mode: 'copy', pattern: 'unmapped.bed'

    input:
    path bed
    path chain

    output:
    path 'lifted.bed',   emit: lifted
    path 'unmapped.bed', emit: unmapped

    script:
    """
    liftOver ${bed} ${chain} lifted.bed unmapped.bed
    """
}

process PANEL_SITES {
    tag "${chrom}"
    label 'bcftools'

    input:
    tuple val(chrom), path(vcf), path(tbi)
    path lifted

    output:
    path "panel_sites_${chrom}.tsv"

    script:
    """
    awk -v c=${chrom} 'BEGIN{OFS="\\t"} \$1==c {print \$1, \$3}' ${lifted} | sort -k2,2n -u > targets.tsv
    bcftools view -G -T targets.tsv ${vcf} -Ou | bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\n' > panel_sites_${chrom}.tsv
    """
}

process MATCH_SITES {
    label 'python'
    publishDir "${params.outdir}/prepare/array_sites", mode: 'copy'

    input:
    path omni_sites
    path lifted
    path panel_sites

    output:
    path 'array_sites.tsv',            emit: sites
    path 'array_sites_summary.json',   emit: summary
    path 'targets_grch38.tsv',         emit: targets38
    path 'targets_grch37.tsv',         emit: targets37

    script:
    """
    cat ${panel_sites} > panel_sites.tsv
    biobank-release match-sites --omni-sites ${omni_sites} --lifted ${lifted} --panel-sites panel_sites.tsv \\
        --out-sites array_sites.tsv --out-summary array_sites_summary.json \\
        --out-targets targets_grch38.tsv --out-omni-targets targets_grch37.tsv
    """
}

process OVERLAP_SAMPLES {
    label 'bcftools'

    input:
    tuple path(omni), path(omni_tbi)
    tuple val(chrom), path(vcf), path(tbi)
    path ped_population

    output:
    path 'overlap_samples.txt', emit: samples
    path 'sex.tsv',             emit: sex

    script:
    """
    bcftools query -l ${omni} | sort > omni.txt
    bcftools query -l ${vcf} | sort > panel.txt
    comm -12 omni.txt panel.txt > overlap_samples.txt
    awk 'BEGIN{OFS="\\t"; print "sample","sex"} NR>1 {print \$2, \$5}' ${ped_population} > sex.tsv
    """
}

process CALIB_OMNI_GT {
    label 'bcftools'
    label 'process_medium'

    input:
    tuple path(omni), path(omni_tbi)
    path targets37
    path samples

    output:
    tuple path('omni_cal.sites.tsv'), path('omni_cal.gt'), path('omni_cal.samples.txt')

    script:
    """
    bcftools view -r 20,X -T ${targets37} -S ${samples} ${omni} -Ou | bcftools norm -m -any -Ob -o sub.bcf
    bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\n' sub.bcf > omni_cal.sites.tsv
    bcftools query -f '[%GT]\\n' sub.bcf > omni_cal.gt
    bcftools query -l sub.bcf > omni_cal.samples.txt
    """
}

// Genotypes of `samples` at the array sites on one chromosome, made diploid (haploid male chrX calls
// become homozygous, as an array reports them) and dumped as fixed-width text.
process PANEL_GT {
    tag "${prefix}:${chrom}"
    label 'bcftools'
    label 'process_medium'

    input:
    tuple val(chrom), path(vcf), path(tbi)
    path targets38
    path samples
    val prefix

    output:
    tuple val(chrom), path("${prefix}_${chrom}.sites.tsv"), path("${prefix}_${chrom}.gt"), path("${prefix}_${chrom}.samples.txt")

    script:
    """
    awk -v c=${chrom} '\$1==c' ${targets38} > targets.tsv
    bcftools view -T targets.tsv ${vcf} -Ou | bcftools view -S ${samples} -Ou | bcftools +fixploidy -Ob -o sub.bcf -- -f 2
    bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\n' sub.bcf > ${prefix}_${chrom}.sites.tsv
    bcftools query -f '[%GT]\\n' sub.bcf > ${prefix}_${chrom}.gt
    bcftools query -l sub.bcf > ${prefix}_${chrom}.samples.txt
    """
}

// Concatenate per-chromosome dumps (chr20 then chrX); sample order must be identical.
process CONCAT_GT {
    tag "${prefix}"
    label 'bcftools'

    input:
    path parts
    val prefix

    output:
    tuple path("${prefix}.sites.tsv"), path("${prefix}.gt"), path("${prefix}.samples.txt")

    script:
    """
    for c in chr20 chrX; do
        cat ${prefix}_\${c}.sites.tsv >> ${prefix}.sites.tsv
        cat ${prefix}_\${c}.gt >> ${prefix}.gt
    done
    cmp ${prefix}_chr20.samples.txt ${prefix}_chrX.samples.txt
    cp ${prefix}_chr20.samples.txt ${prefix}.samples.txt
    """
}

process CALIBRATE {
    label 'python'
    label 'process_medium'
    publishDir "${params.outdir}/prepare/error_model", mode: 'copy'

    input:
    path sites
    tuple path(omni_sites), path(omni_gt), path(omni_samples)
    tuple path(panel_sites), path(panel_gt), path(panel_samples)
    path sex

    output:
    path 'array_sites_final.tsv',   emit: sites
    path 'error_model.json',        emit: model
    path 'site_error_model.tsv',    emit: site_errors
    path 'calibration_samples.tsv', emit: samples

    script:
    """
    biobank-release calibrate --sites ${sites} --omni-sites ${omni_sites} --omni-gt ${omni_gt} \\
        --omni-samples ${omni_samples} --panel-sites ${panel_sites} --panel-gt ${panel_gt} \\
        --panel-samples ${panel_samples} --sex ${sex} --out-dir .
    """
}
