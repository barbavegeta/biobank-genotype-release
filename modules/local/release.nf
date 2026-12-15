// Release build: per-region pVCF and BGEN files, sample files and documentation. A release is given as
// rel = [id: 'r1', freeze: '2026-12-01']. It is assembled in the work directory and published only by
// RELEASE_VALIDATE, after every validation check has passed.
//
// Two ways to build a release:
//   full rebuild   RELEASE_PVCF + RELEASE_BGEN: from the QC'd delivery
//   incremental    RELEASE_UPDATE_PVCF + RELEASE_UPDATE_BGEN: from the previous published release, removing
//                  participants who withdrew since (genotypes copied, never re-called or re-encoded)

// Positions and record count of the QC'd delivery, per chromosome
process RELEASE_SOURCE_SITES {
    tag "${chrom}"
    label 'bcftools'

    input:
    tuple val(chrom), path(bcf), path(csi)

    output:
    path "${chrom}.positions.tsv", emit: positions
    path "${chrom}.count",         emit: count

    script:
    """
    bcftools query -f '%CHROM\\t%POS\\n' ${bcf} > ${chrom}.positions.tsv
    bcftools index -s ${bcf} | cut -f1,3 > ${chrom}.count
    """
}

// Released samples, regions, pVCF headers and sample files: small, so written afresh for every release
process RELEASE_SAMPLES {
    tag "${rel.id}"
    label 'python'
    publishDir path: { "${params.outdir}/restricted/release_${rel.id}" }, mode: 'copy', pattern: 'release_wells.tsv'

    input:
    val rel
    path sample_qc
    path withdrawals
    path fai
    path positions

    output:
    path 'regions.tsv',                emit: regions
    path 'barcodes.txt',               emit: barcodes
    path 'pvcf_header_*.txt',          emit: headers
    path 'plink.psam',                 emit: psam
    path "array_${rel.id}.sample",     emit: sample_file
    path 'sample_qc_metrics.tsv',      emit: metrics
    path 'release_counts.json',        emit: counts
    path 'release_wells.tsv'           // barcode -> PID for the released wells (restricted)

    script:
    """
    biobank-release release-samples --sample-qc ${sample_qc} --withdrawals ${withdrawals} --fai ${fai} \\
        --positions ${positions} --freeze-date ${rel.freeze} --release-id ${rel.id} \\
        --region-size-bp ${params.release_region_bp} --out-dir .
    """
}

// Full rebuild of one region from the QC'd delivery: released wells in PID order under the release header
// (PIDs, contig length, GT only). -I stops bcftools adding INFO/AC and INFO/AN when it drops samples.
process RELEASE_PVCF {
    tag "${region}"
    label 'bcftools'

    input:
    tuple val(region), val(chrom), val(span), path(bcf), path(csi)
    path barcodes
    path headers

    output:
    tuple val(region), path("${region}.vcf.gz"), path("${region}.vcf.gz.tbi")

    script:
    """
    set -o pipefail
    { cat pvcf_header_${chrom}.txt
      bcftools view --no-version -H -I -r ${span} --regions-overlap pos -S ${barcodes} ${bcf}
    } | bgzip -c > ${region}.vcf.gz
    tabix -p vcf ${region}.vcf.gz
    """
}

// BGEN v1.2 from the regional pVCF. Sex is left unset so chrX stays diploid, exactly as in the pVCF; genetic sex
// is carried by the release .sample file instead. PLINK 2 refuses chrX pseudoautosomal variants unless they are
// split off (--split-par); merging them back (--merge-par) keeps them on chromosome X, as in the pVCF.
process RELEASE_BGEN {
    tag "${region}"
    label 'plink2'

    input:
    tuple val(region), path(vcf), path(tbi)
    path psam

    output:
    tuple val(region), path("${region}.bgen")

    script:
    def mem = (task.memory.toMega() * 0.8) as long
    """
    plink2 --vcf ${vcf} --psam ${psam} --split-par hg38 --make-pgen --out split --threads ${task.cpus} --memory ${mem}
    plink2 --pfile split --merge-par --export bgen-1.2 bits=8 ref-first id-paste=iid --out ${region} \\
        --threads ${task.cpus} --memory ${mem}
    rm split.pgen split.pvar split.psam
    """
}

// Incremental update of one region: the previous release's pVCF without the samples that left, same text,
// same compression, so a region rebuilt in full gives the same bytes
process RELEASE_UPDATE_PVCF {
    tag "${region}"
    label 'bcftools'

    input:
    tuple val(region), val(chrom), val(start), val(end)
    path previous, stageAs: 'previous'
    path sample_file
    path headers

    output:
    tuple val(region), path("${region}.vcf.gz"), path("${region}.vcf.gz.tbi")

    script:
    """
    set -o pipefail
    prev=\$(previous_region_file.sh previous ${chrom} ${start} ${end} pvcf)
    tail -n +3 ${sample_file} | cut -d' ' -f1 > keep.txt
    { cat pvcf_header_${chrom}.txt
      bcftools view --no-version -H -I -S keep.txt \$prev
    } | bgzip -c > ${region}.vcf.gz
    tabix -p vcf ${region}.vcf.gz
    """
}

// Incremental update of one region's BGEN: kept samples' stored probabilities copied byte for byte
process RELEASE_UPDATE_BGEN {
    tag "${region}"
    label 'python'

    input:
    tuple val(region), val(chrom), val(start), val(end)
    path previous, stageAs: 'previous'
    path sample_file

    output:
    tuple val(region), path("${region}.bgen")

    script:
    """
    prev=\$(previous_region_file.sh previous ${chrom} ${start} ${end} bgen)
    biobank-release release-subset-bgen --src \$prev --dst ${region}.bgen --sample-file ${sample_file}
    """
}

process RELEASE_BGI {
    tag "${region}"
    label 'bgenix'

    input:
    tuple val(region), path(bgen)

    output:
    tuple val(region), path("${bgen}.bgi")

    script:
    """
    bgenix -g ${bgen} -index
    """
}

process RELEASE_ASSEMBLE {
    tag "${rel.id}"
    label 'python'

    input:
    val rel
    path regions
    path regional, stageAs: 'staged/*'
    path sample_file
    path metrics
    path counts
    path qc_summary

    output:
    path "${rel.id}"

    script:
    """
    biobank-release release-assemble --regions ${regions} --staged-dir staged --sample-file ${sample_file} \\
        --metrics ${metrics} --counts ${counts} --qc-summary ${qc_summary} --release-id ${rel.id} \\
        --freeze-date ${rel.freeze} --policy-url '${params.policy_url}' \\
        --region-size-bp ${params.release_region_bp} --out-dir ${rel.id}
    """
}

// Validation dumps from the tool that owns each format: pVCF (and the QC'd delivery) with bcftools...
process RELEASE_DUMP_PVCF {
    tag "${region}"
    label 'bcftools'

    input:
    tuple val(region), val(chrom), val(span), path(bcf), path(csi)
    path release, stageAs: 'release'
    path barcodes

    output:
    path "${region}.*"

    script:
    def table = "'%CHROM\\t%POS\\t%ID\\t%REF\\t%ALT[\\t%GT]\\n'"
    """
    set -o pipefail
    f=release/pvcf/${region}.vcf.gz
    bcftools query -f ${table} \$f | genotype_digest.sh ${region}.pvcf.digest
    bcftools query -f '%CHROM\\t%POS\\t%ID\\t%REF\\t%ALT\\n' \$f > ${region}.pvcf.sites.tsv
    bcftools query -l \$f > ${region}.pvcf.samples.txt
    bcftools view -h \$f > ${region}.pvcf.header.txt
    bcftools query -f '%QUAL\\t%FILTER\\t%INFO\\n' \$f | sort -u > ${region}.pvcf.columns.txt
    bcftools view --no-version -I -r ${span} --regions-overlap pos -S ${barcodes} ${bcf} -Ou \\
        | bcftools query -f ${table} | genotype_digest.sh ${region}.source.digest
    """
}

// ...and BGEN read back with bgenix, the reference implementation
process RELEASE_DUMP_BGEN {
    tag "${region}"
    label 'bgenix'

    input:
    val region
    path release, stageAs: 'release'

    output:
    path "${region}.*"

    script:
    """
    set -o pipefail
    bgen_genotypes.sh release/bgen/${region}.bgen ${region}.bgen.samples.txt | genotype_digest.sh ${region}.bgen.digest
    """
}

// Publishes the release only if every check passes (a failed check exits 1 and stops the pipeline)
process RELEASE_VALIDATE {
    tag "${rel.id} -> ${publish_to}"
    label 'python'
    publishDir path: { "${params.outdir}/${publish_to}" }, mode: 'copy'

    input:
    val rel
    val publish_to
    path release, stageAs: 'assembled'
    path dumps, stageAs: 'dumps/*'
    path counts, stageAs: 'counts/*'
    path sample_qc
    path withdrawals
    path fai

    output:
    path "${rel.id}",                  emit: release
    path "validation_${rel.id}.json",  emit: report

    script:
    """
    cat counts/* > source_counts.tsv
    biobank-release release-validate --release-dir assembled --dumps dumps --source-counts source_counts.tsv \\
        --sample-qc ${sample_qc} --withdrawals ${withdrawals} --freeze-date ${rel.freeze} --fai ${fai} \\
        --release-id ${rel.id} --out validation_${rel.id}.json
    cp -rL assembled ${rel.id}
    """
}

// Full rebuild against incremental update of the same release: bytes, then genotypes
process RELEASE_COMPARE {
    tag "${rel.id}"
    label 'python'
    publishDir "${params.outdir}/release", mode: 'copy'

    input:
    val rel
    path full, stageAs: 'full/*'
    path full_dumps, stageAs: 'full_dumps/*'
    path incremental, stageAs: 'incremental/*'
    path incremental_dumps, stageAs: 'incremental_dumps/*'

    output:
    path "compare_${rel.id}_full_vs_incremental.json"

    script:
    """
    biobank-release release-compare --full full/${rel.id} --full-dumps full_dumps \\
        --incremental incremental/${rel.id} --incremental-dumps incremental_dumps \\
        --out compare_${rel.id}_full_vs_incremental.json
    """
}
