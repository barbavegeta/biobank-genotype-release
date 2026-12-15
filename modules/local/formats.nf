// File-format benchmark (biobank_release.formatbench): the next release's largest autosomal regional file, at the
// scaling stage's cohort sizes, as pVCF, BGEN, PGEN and VCF Zarr; size on disk, conversion from the pVCF, and three
// researcher queries answered with each format's own tool (bin/format_query.sh).
// Timed tasks run in one image (formatbench) under GNU time (bin/bench_measure.sh: wall clock, CPU time, peak
// memory), carry the 'exclusive' label so no two timings overlap, and run every tool single-threaded. Each command
// runs once untimed (warm-up), then params.formats_repeats times; the summary keeps the median.

// The three queries for one cohort, and their answers read directly from the pVCF
process FORMATS_TASKS {
    tag "x${k}"
    label 'python'

    input:
    tuple val(k), path(cohort), path(vcf), path(tbi)
    val span

    output:
    tuple val(k), path("tasks_x${k}")

    script:
    """
    biobank-release formats-tasks --vcf ${vcf} --copies ${k} --span ${span} --window-bp ${params.formats_window_bp} \\
        --samples ${params.formats_samples} --seed ${params.formats_seed} --out-dir tasks_x${k}
    """
}

// The release pVCF in another format (release.*)
process FORMATS_CONVERT {
    tag "x${k} ${format}"
    label 'formatbench'
    label 'exclusive'
    memory 6.GB

    input:
    tuple val(k), path(cohort), path(vcf), path(tbi), val(format)

    output:
    tuple val(k), val(format), path('release.*'), emit: files
    path "times_x${k}_${format}_convert.tsv",      emit: times

    script:
    """
    bench_measure.sh times_x${k}_${format}_convert.tsv ${params.formats_repeats} \\
        "format_convert.sh ${format} ${vcf} ${cohort}/psam_next.psam release" ${k} ${format} convert
    """
}

// The three queries on one format; its size on disk (every file of the format, indexes included)
process FORMATS_QUERY {
    tag "x${k} ${format}"
    label 'formatbench'
    label 'exclusive'

    input:
    tuple val(k), val(format), val(prefix), path(files), path(tasks)

    output:
    tuple val(k), path("answers/${format}_*.out"), emit: answers
    path "times_x${k}_${format}_queries.tsv",        emit: times
    path "size_x${k}_${format}.tsv",                 emit: size

    script:
    """
    mkdir answers
    for q in region samples variant; do
        case \$q in
            region)  arg=\$(cat ${tasks}/region.txt) ;;
            samples) arg=${tasks}/samples.txt ;;
            variant) arg=${tasks}/variant.txt ;;
        esac
        bench_measure.sh times_\$q.tsv ${params.formats_repeats} \\
            "format_query.sh ${format} \$q ${prefix} \$arg answers/${format}_\$q.out" ${k} ${format} \$q
    done
    cat times_region.tsv times_samples.tsv times_variant.tsv > times_x${k}_${format}_queries.tsv
    find -L ${files} -type f -printf '%s\\n' \\
        | awk -v k=${k} -v f=${format} '{ b += \$1; n++ } END { printf "%d\\t%s\\t%d\\t%d\\n", k, f, b, n }' \\
        > size_x${k}_${format}.tsv
    """
}

// Every format's answers against the pVCF's; fails the pipeline on any difference
process FORMATS_CHECK {
    tag "x${k}"
    label 'python'

    input:
    tuple val(k), path(tasks), path(answers, stageAs: 'answers/*')

    output:
    path "check_x${k}.json"

    script:
    """
    biobank-release formats-check --tasks-dir ${tasks} --answers-dir answers --out check_x${k}.json
    """
}

process FORMATS_SUMMARY {
    label 'python'
    publishDir "${params.outdir}/release/formats", mode: 'copy'

    input:
    path times, stageAs: 'times/*'
    path sizes, stageAs: 'sizes/*'
    path checks, stageAs: 'checks/*'
    val span

    output:
    path "formats_*"

    script:
    """
    biobank-release formats-summary --times times/* --sizes sizes/* --checks checks/* --region ${span} \\
        --release-id ${params.next_release_id} --out-dir .
    """
}
