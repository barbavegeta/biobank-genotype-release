// Timing benchmark: the next release built both ways for one region, at cohorts k times the size of the delivery.
//   full rebuild   the release's own pVCF, BGEN and index commands, run on the scaled delivery
//   incremental    the release's own update commands, run on the previous release built from the same delivery
// Timed tasks carry the 'exclusive' label: each reserves every CPU of the executor, so no two timings overlap. The
// tools run single-threaded, as in the release processes. Each command runs once untimed (warm-up), then
// params.scaling_repeats times; the summary keeps the median.

// Sample lists for a cohort of k copies of the delivery (see biobank_release.scaling)
process SCALING_SAMPLES {
    tag "x${k}"
    label 'python'

    input:
    val k
    path sample_qc
    path previous_barcodes, stageAs: 'previous/*'
    path previous_headers, stageAs: 'previous/*'
    path next_barcodes, stageAs: 'next/*'
    path next_headers, stageAs: 'next/*'
    val chrom

    output:
    tuple val(k), path("x${k}"), emit: cohort
    path "cohort_x${k}.json",     emit: counts

    script:
    """
    biobank-release scaling-samples --sample-qc ${sample_qc} \\
        --previous-barcodes previous/barcodes.txt --previous-header previous/pvcf_header_${chrom}.txt \\
        --next-barcodes next/barcodes.txt --next-header next/pvcf_header_${chrom}.txt \\
        --copies ${k} --seed ${params.scaling_seed} --out-dir x${k}
    cp x${k}/cohort.json cohort_x${k}.json
    """
}

// The delivery's region, then k-1 copies of it: each with its wells in a random order under new barcodes
process SCALING_DELIVERY {
    tag "x${k}"
    label 'bcftools'

    input:
    tuple val(k), path(cohort)
    tuple val(span), path(bcf), path(csi)

    output:
    tuple val(k), path(cohort), path('delivery.bcf'), path('delivery.bcf.csi')

    script:
    """
    bcftools view --no-version -r ${span} --regions-overlap pos ${bcf} -Ob -o copy_01.bcf --write-index
    for j in \$(seq 2 ${k}); do
        jj=\$(printf '%02d' \$j)
        bcftools view --no-version -r ${span} --regions-overlap pos -S ${cohort}/perm_\$j.txt ${bcf} -Ob -o tmp.bcf
        bcftools reheader -s ${cohort}/rename_\$j.txt -o copy_\$jj.bcf tmp.bcf
        bcftools index copy_\$jj.bcf
        rm tmp.bcf
    done
    if [ ${k} -eq 1 ]; then
        mv copy_01.bcf delivery.bcf
        mv copy_01.bcf.csi delivery.bcf.csi
    else
        # merge adds INFO/AC and INFO/AN; the delivery has no INFO fields, so remove them again
        bcftools merge --no-version -m none copy_*.bcf -Ou \\
            | bcftools annotate --no-version -x INFO -Ob -o delivery.bcf --write-index
        rm copy_*.bcf copy_*.bcf.csi
    fi
    """
}

// Full rebuild, pVCF: RELEASE_PVCF's commands (the previous release is built once, as the incremental's input)
process SCALING_FULL_PVCF {
    tag "x${k} ${release}"
    label 'bcftools'
    label 'exclusive'

    input:
    tuple val(k), path(cohort), path(delivery), path(csi), val(release)
    val span

    output:
    tuple val(k), val(release), path(cohort), path("${release}_full.vcf.gz"), path("${release}_full.vcf.gz.tbi"), emit: vcf
    path "times_x${k}_${release}_full_pvcf.tsv", emit: times

    script:
    def repeats = release == 'next' ? params.scaling_repeats : 1
    """
    bench_repeat.sh times_x${k}_${release}_full_pvcf.tsv ${repeats} \\
        "{ cat ${cohort}/header_${release}.txt
           bcftools view --no-version -H -I -r ${span} --regions-overlap pos -S ${cohort}/barcodes_${release}.txt ${delivery}
         } | bgzip -c > ${release}_full.vcf.gz
         tabix -f -p vcf ${release}_full.vcf.gz" \\
        ${k} ${release} full pvcf
    """
}

// Full rebuild, BGEN: RELEASE_BGEN's commands
process SCALING_FULL_BGEN {
    tag "x${k} ${release}"
    label 'plink2'
    label 'exclusive'

    input:
    tuple val(k), val(release), path(cohort), path(vcf), path(tbi)

    output:
    tuple val(k), val(release), path(cohort), path("${release}_full.bgen"), emit: bgen
    path "times_x${k}_${release}_full_bgen.tsv",                         emit: times

    script:
    def repeats = release == 'next' ? params.scaling_repeats : 1
    def mem = (task.memory.toMega() * 0.8) as long
    """
    bench_repeat.sh times_x${k}_${release}_full_bgen.tsv ${repeats} \\
        "plink2 --vcf ${vcf} --psam ${cohort}/psam_${release}.psam --split-par hg38 --make-pgen --out split \\
             --threads 1 --memory ${mem}
         plink2 --pfile split --merge-par --export bgen-1.2 bits=8 ref-first id-paste=iid --out ${release}_full \\
             --threads 1 --memory ${mem}
         rm split.pgen split.pvar split.psam" \\
        ${k} ${release} full bgen
    """
}

// Incremental update, pVCF: RELEASE_UPDATE_PVCF's commands, on the previous release
process SCALING_INC_PVCF {
    tag "x${k}"
    label 'bcftools'
    label 'exclusive'

    input:
    tuple val(k), path(cohort), path(vcf), path(tbi)

    output:
    tuple val(k), path('next_incremental.vcf.gz'), path('next_incremental.vcf.gz.tbi'), emit: vcf
    path "times_x${k}_next_incremental_pvcf.tsv",                                          emit: times

    script:
    """
    bench_repeat.sh times_x${k}_next_incremental_pvcf.tsv ${params.scaling_repeats} \\
        "tail -n +3 ${cohort}/samples_next.sample | cut -d' ' -f1 > keep.txt
         { cat ${cohort}/header_next.txt
           bcftools view --no-version -H -I -S keep.txt ${vcf}
         } | bgzip -c > next_incremental.vcf.gz
         tabix -f -p vcf next_incremental.vcf.gz" \\
        ${k} next incremental pvcf
    """
}

// Incremental update, BGEN: RELEASE_UPDATE_BGEN's command, on the previous release
process SCALING_INC_BGEN {
    tag "x${k}"
    label 'python'
    label 'exclusive'

    input:
    tuple val(k), path(cohort), path(bgen)

    output:
    tuple val(k), path('next_incremental.bgen'), emit: bgen
    path "times_x${k}_next_incremental_bgen.tsv", emit: times

    script:
    """
    bench_repeat.sh times_x${k}_next_incremental_bgen.tsv ${params.scaling_repeats} \\
        "biobank-release release-subset-bgen --src ${bgen} --dst next_incremental.bgen \\
             --sample-file ${cohort}/samples_next.sample" \\
        ${k} next incremental bgen
    """
}

// BGEN index of the next release, for either build: RELEASE_BGI's command
process SCALING_BGI {
    tag "x${k} ${build}"
    label 'bgenix'
    label 'exclusive'

    input:
    tuple val(k), val(build), path(bgen)

    output:
    path "times_x${k}_next_${build}_bgi.tsv"

    script:
    """
    bench_repeat.sh times_x${k}_next_${build}_bgi.tsv ${params.scaling_repeats} "bgenix -g ${bgen} -index -clobber" \\
        ${k} next ${build} bgi
    """
}

// The next release's two builds at one cohort size: pVCF bytes, BGEN genotypes
process SCALING_COMPARE {
    tag "x${k}"
    label 'python'

    input:
    tuple val(k), path(full_vcf), path(full_tbi), path(full_bgen), path(inc_vcf), path(inc_tbi), path(inc_bgen)

    output:
    path "compare_x${k}.json"

    script:
    """
    biobank-release scaling-compare --copies ${k} --full-vcf ${full_vcf} --full-bgen ${full_bgen} \\
        --incremental-vcf ${inc_vcf} --incremental-bgen ${inc_bgen} --out compare_x${k}.json
    """
}

process SCALING_SUMMARY {
    label 'python'
    publishDir "${params.outdir}/release/scaling", mode: 'copy'

    input:
    path times, stageAs: 'times/*'
    path compares, stageAs: 'compares/*'
    path cohorts, stageAs: 'cohorts/*'
    val region

    output:
    path "scaling_${params.next_release_id}.json"
    path "scaling_${params.next_release_id}_per_step.tsv"

    script:
    """
    biobank-release scaling-summary --times times/* --compares compares/* --cohorts cohorts/* --region ${region} \\
        --out-prefix scaling_${params.next_release_id}
    """
}
