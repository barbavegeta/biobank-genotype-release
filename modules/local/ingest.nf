// Ingest: verify the lab delivery, merge single-sample VCFs per plate and across plates per chromosome,
// and harmonise to the release conventions (GRCh38 REF check, biallelic, left-normalised, numeric
// chromosomes, CHR:POS:REF:ALT IDs).

process VERIFY_PLATE {
    tag "${plate_dir.name}"
    label 'bcftools'
    publishDir "${params.outdir}/ingest/delivery_checks", mode: 'copy'

    input:
    path plate_dir

    output:
    tuple val(plate_dir.name), path(plate_dir), emit: plate
    path "${plate_dir.name}.delivery_check.tsv",  emit: check

    script:
    def p = plate_dir.name
    """
    (cd ${p} && md5sum -c MD5SUMS) > md5.log
    n_files=\$(ls ${p}/*.vcf.gz | wc -l)
    n_report=\$(( \$(wc -l < ${p}/lab_qc_report.tsv) - 1 ))
    missing=0
    for b in \$(tail -n +2 ${p}/lab_qc_report.tsv | cut -f1); do [ -f ${p}/\$b.vcf.gz ] || missing=\$((missing + 1)); done
    printf 'plate\\tvcf_files\\tqc_report_rows\\tmissing_vcfs\\tmd5_ok\\tmd5_failed\\n' > ${p}.delivery_check.tsv
    printf '%s\\t%s\\t%s\\t%s\\t%s\\t%s\\n' ${p} \$n_files \$n_report \$missing \$(grep -c ': OK\$' md5.log) \$(grep -vc ': OK\$' md5.log || true) >> ${p}.delivery_check.tsv
    [ "\$n_files" -eq "\$n_report" ] && [ "\$missing" -eq 0 ]
    """
}

process MERGE_PLATE {
    tag "${plate}:${chrom}"
    label 'bcftools'

    input:
    tuple val(plate), path(plate_dir), val(chrom)

    output:
    tuple val(chrom), path("${plate}_${chrom}.bcf"), path("${plate}_${chrom}.bcf.csi")

    script:
    """
    ls ${plate_dir}/*.vcf.gz | sort > list.txt
    merge_vcfs.sh list.txt ${plate}_${chrom}.bcf ${chrom}
    """
}

process MERGE_COHORT {
    tag "${chrom}"
    label 'bcftools'
    label 'process_medium'

    input:
    tuple val(chrom), path(bcfs), path(csis)

    output:
    tuple val(chrom), path("cohort_${chrom}.bcf"), path("cohort_${chrom}.bcf.csi")

    script:
    """
    ls *_${chrom}.bcf | sort > list.txt
    merge_vcfs.sh list.txt cohort_${chrom}.bcf
    """
}

process PREP_REFERENCE {
    label 'samtools'

    input:
    path fasta

    output:
    tuple path(fasta), path("${fasta}.{fai,gzi}")   // .gzi only exists for a bgzipped FASTA

    script:
    """
    samtools faidx ${fasta}
    """
}

process HARMONISE {
    tag "${chrom}"
    label 'bcftools'
    label 'process_medium'
    publishDir "${params.outdir}/ingest/harmonised", mode: 'copy'

    input:
    tuple val(chrom), path(bcf), path(csi)
    tuple path(fasta), path(indexes)

    output:
    tuple val(chrom), path("harmonised_${chrom}.bcf"), path("harmonised_${chrom}.bcf.csi"), emit: bcf
    path "harmonised_${chrom}.harmonise.tsv",                                                 emit: stats

    script:
    """
    harmonise_vcf.sh ${bcf} ${fasta} harmonised_${chrom}
    """
}

process INGEST_REPORT {
    label 'python'
    publishDir "${params.outdir}/ingest", mode: 'copy'

    input:
    path checks
    path stats

    output:
    path 'ingest_report.json'

    script:
    """
    biobank-release ingest-report --checks ${checks} --stats ${stats} --out ingest_report.json
    """
}
