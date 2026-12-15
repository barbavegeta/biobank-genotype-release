// Simulated genotyping delivery: plan (layout, IDs, injected problems), truth genotypes, per-plate VCFs.

process SIM_PLAN {
    label 'python'
    publishDir "${params.outdir}/simulation/biobank", mode: 'copy', pattern: 'biobank/*', saveAs: { f -> f - 'biobank/' }
    publishDir "${params.outdir}/restricted", mode: 'copy', pattern: 'restricted/**', saveAs: { f -> f - 'restricted/' }

    input:
    path split
    path config
    path calibration_samples
    path sites

    output:
    path 'biobank/*',                              emit: biobank
    path 'restricted/ground_truth/wells_truth.tsv', emit: wells
    path 'restricted/ground_truth/lab_sites.tsv',   emit: lab_sites
    path 'restricted/ground_truth/ground_truth.json', emit: truth
    path 'restricted/linkage/participant_kgp_linkage.tsv', emit: linkage
    path 'restricted/**'
    path 'truth_samples.txt',                      emit: truth_samples

    script:
    """
    biobank-release simulate-plan --split ${split} --config ${config} --calibration-samples ${calibration_samples} --sites ${sites} \\
        --biobank-dir biobank --restricted-dir restricted --out-truth-samples truth_samples.txt
    """
}

process CONTIGS {
    label 'bcftools'

    input:
    tuple val(chrom), path(vcf), path(tbi)

    output:
    path "contigs_${chrom}.tsv"

    script:
    """
    bcftools view -h ${vcf} | grep -oP '^##contig=<ID=${chrom},length=\\K[0-9]+' | awk '{print "${chrom}\\t"\$1}' > contigs_${chrom}.tsv
    """
}

process TRUTH_MATRIX {
    label 'python'
    label 'process_medium'

    input:
    path sites
    tuple path(dump_sites), path(gt), path(samples)

    output:
    tuple path('truth.npy'), path(samples)

    script:
    """
    biobank-release truth-matrix --sites ${sites} --samples ${samples} --dump-sites ${dump_sites} --gt ${gt} --out truth.npy
    """
}

process SIM_PLATE {
    tag "${plate}"
    label 'python'

    input:
    each plate
    path wells
    path sites
    path site_errors
    path error_model
    path config
    path contigs
    tuple path(truth), path(truth_samples)

    output:
    tuple val(plate), path("${plate}/*.vcf.gz"), path("lab_qc_${plate}.tsv")

    script:
    """
    cat ${contigs} > contigs.fai
    biobank-release simulate-plate --wells ${wells} --plate ${plate} --sites ${sites} --site-errors ${site_errors} \\
        --error-model ${error_model} --config ${config} --fai contigs.fai --truth ${truth} \\
        --truth-samples ${truth_samples} --out-dir ${plate} --out-report lab_qc_${plate}.tsv
    """
}

// The lab's delivery for one plate: indexed VCFs, the QC report, and an md5 manifest of every file.
process PACKAGE_PLATE {
    tag "${plate}"
    label 'bcftools'
    publishDir "${params.outdir}/simulation/delivery", mode: 'copy'

    input:
    tuple val(plate), path(vcfs), path(report)

    output:
    path "${plate}", emit: dir

    script:
    """
    mkdir -p ${plate}
    for f in ${vcfs}; do
        mv \$f ${plate}/
        tabix -p vcf ${plate}/\$f
    done
    cp ${report} ${plate}/lab_qc_report.tsv
    (cd ${plate} && md5sum *.vcf.gz *.tbi lab_qc_report.tsv > MD5SUMS)
    """
}
