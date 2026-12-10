// Sample QC under the release policy, plus statistics that are reported but never drive exclusions
// (PCA, heterozygosity, relatedness, HWE). QC never reads the simulation ground truth; QC_SCORE does,
// as a separate step.

process QC_SAMPLESHEET {
    label 'python'

    input:
    path biobank       // plating record, questionnaire, ...
    path plate_dirs    // the delivery: one directory per plate

    output:
    path 'samplesheet.tsv',       emit: sheet
    path 'keep_unique_wells.txt', emit: keep

    script:
    """
    biobank-release qc-samplesheet --plating plating_record.tsv --questionnaire questionnaire.tsv \\
        --lab-reports */lab_qc_report.tsv --out samplesheet.tsv --out-keep-unique keep_unique_wells.txt
    """
}

process QC_GT_DUMP {
    tag "${chrom}"
    label 'bcftools'

    input:
    tuple val(chrom), path(bcf), path(csi)

    output:
    tuple val(chrom), path("qc_${chrom}.sites.tsv"), path("qc_${chrom}.gt"), path("qc_${chrom}.samples.txt")

    script:
    """
    bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\n' ${bcf} > qc_${chrom}.sites.tsv
    bcftools query -f '[%GT]\\n' ${bcf} > qc_${chrom}.gt
    bcftools query -l ${bcf} > qc_${chrom}.samples.txt
    """
}

// HG001 benchmark genotypes at the array positions (GRCh38 names), multi-allelics split.
process QC_GIAB {
    label 'bcftools'

    input:
    path sites
    tuple path(vcf_auto, stageAs: 'auto/*'), path(tbi_auto, stageAs: 'auto/*'), path(bed_auto, stageAs: 'auto/*')
    tuple path(vcf_x, stageAs: 'x/*'), path(tbi_x, stageAs: 'x/*'), path(bed_x, stageAs: 'x/*')

    output:
    path 'giab_at_array_sites.tsv'

    script:
    """
    cat ${sites} | awk -F'\\t' 'BEGIN{OFS="\\t"} {print "chr"\$1, \$2}' | sort -k1,1 -k2,2n -u > targets.tsv
    bcftools view -r chr20 -T targets.tsv ${vcf_auto} -Ou | bcftools norm -m -any -Ou \\
        | bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\t[%GT]\\n' > giab_at_array_sites.tsv
    bcftools view -r chrX -T targets.tsv ${vcf_x} -Ou | bcftools norm -m -any -Ou \\
        | bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\t[%GT]\\n' >> giab_at_array_sites.tsv
    """
}

process QC_CONCAT {
    label 'bcftools'

    input:
    path bcfs
    path csis

    output:
    path 'qc_all.bcf'

    script:
    """
    bcftools concat ${bcfs.sort { f -> f.name }.join(' ')} -Ob -o qc_all.bcf
    """
}

process QC_PLINK {
    label 'plink2'
    label 'process_medium'

    input:
    path bcf
    path keep

    output:
    tuple path('study.pgen'), path('study.pvar'), path('study.psam'), emit: pfile
    path 'sex.sexcheck', emit: sexcheck
    path 'het.het',      emit: het
    path 'king.kin0',    emit: kin0
    path 'hwe20.hardy',  emit: hardy_auto
    path 'hweX.hardy.x', emit: hardy_x

    script:
    def mem = (task.memory.toMega() * 0.8) as long
    def common = "--threads ${task.cpus} --memory ${mem}"
    """
    # chrX F statistic on the diploid array calls (thresholds from params.sex_*_f); PLINK also needs a sex to
    # import chrX, so the imputed sex is used for the chrX HWE test below
    plink2 --bcf ${bcf} --split-par hg38 --impute-sex max-female-xf=${params.sex_female_max_f} min-male-xf=${params.sex_male_min_f} --make-pgen --out study ${common}
    cp study.sexcheck sex.sexcheck
    plink2 --pfile study --chr 20 --keep ${keep} --freq --out freq20 ${common}
    plink2 --pfile study --chr 20 --keep ${keep} --maf 0.05 --indep-pairwise 500kb 0.2 --out prune ${common}
    plink2 --pfile study --chr 20 --extract prune.prune.in --read-freq freq20.afreq --het --out het ${common}
    plink2 --pfile study --chr 20 --maf 0.01 --make-king-table --king-table-filter 0.0442 --out king ${common}
    plink2 --pfile study --keep ${keep} --chr 20 --hardy --out hwe20 ${common}
    plink2 --pfile study --keep ${keep} --chr X --hardy --out hweX ${common}
    """
}

// 1000 Genomes reference-panel samples at the array's chr20 sites, named like the harmonised data.
process REF_PANEL_GT {
    label 'bcftools'

    input:
    tuple val(chrom), path(vcf), path(tbi)
    path sites_auto
    path reference_samples

    output:
    tuple path('ref_chr20.bcf'), path('array_ids_chr20.txt')

    script:
    """
    tail -n +2 ${reference_samples} | cut -f1 > ref_samples.txt
    awk -F'\\t' 'BEGIN{OFS="\\t"} {print "chr"\$1, \$2}' ${sites_auto} | sort -k2,2n -u > targets.tsv
    awk -F'\\t' '{print \$1":"\$2":"\$3":"\$4}' ${sites_auto} > array_ids_chr20.txt
    printf 'chr20\\t20\\n' > chr_map.txt
    bcftools view -S ref_samples.txt -T targets.tsv -m2 -M2 -v snps ${vcf} -Ou \\
        | bcftools annotate -x INFO --rename-chrs chr_map.txt -Ou \\
        | bcftools annotate --set-id '%CHROM:%POS:%REF:%FIRST_ALT' -Ob -o ref_chr20.bcf
    """
}

// PCs from the reference panel (pruned common SNVs), then reference and study projected onto them.
process REF_PCA {
    label 'plink2'
    label 'process_medium'

    input:
    tuple path(ref_bcf), path(array_ids)
    tuple path(pgen), path(pvar), path(psam)

    output:
    path 'ref_proj.sscore',   emit: ref
    path 'study_proj.sscore', emit: study

    script:
    def mem = (task.memory.toMega() * 0.8) as long
    def common = "--threads ${task.cpus} --memory ${mem}"
    def score = "--score refpca.eigenvec.allele 2 5 header-read no-mean-imputation variance-standardize --score-col-nums 6-15"
    """
    plink2 --bcf ${ref_bcf} --extract ${array_ids} --maf 0.05 --indep-pairwise 500kb 0.2 --out refprune ${common}
    plink2 --bcf ${ref_bcf} --extract refprune.prune.in --freq counts --pca 10 allele-wts vcols=chrom,ref,alt --out refpca ${common}
    plink2 --bcf ${ref_bcf} --extract refprune.prune.in --read-freq refpca.acount ${score} --out ref_proj ${common}
    plink2 --pfile study --extract refprune.prune.in --read-freq refpca.acount ${score} --out study_proj ${common}
    """
}

process QC_RULES {
    label 'python'
    label 'process_medium'
    publishDir "${params.outdir}/qc${params.qc_tag}", mode: 'copy'

    input:
    path samplesheet
    path dumps           // qc_<chrom>.{sites.tsv,gt,samples.txt}
    path giab
    path beds, stageAs: 'bed?/*'
    path sexcheck
    path het
    path kin0
    path hardy_auto
    path hardy_x
    path ref_proj
    path study_proj
    path reference_labels

    output:
    path 'sample_qc.tsv',      emit: sample_qc
    path 'plate_qc.tsv',       emit: plate_qc
    path 'qc_summary.json',    emit: summary
    path 'kinship_pairs.tsv'
    path 'sex_threshold_sensitivity.tsv'
    path 'plots/*.png'

    script:
    def lo = params.tga_range[0]
    def hi = params.tga_range[1]
    """
    biobank-release qc-run --samplesheet ${samplesheet} \\
        --sites qc_chr20.sites.tsv qc_chrX.sites.tsv --gt qc_chr20.gt qc_chrX.gt \\
        --samples qc_chr20.samples.txt qc_chrX.samples.txt --giab ${giab} --bed ${beds} \\
        --sexcheck ${sexcheck} --het ${het} --kin0 ${kin0} --hardy-auto ${hardy_auto} --hardy-x ${hardy_x} \\
        --ref-proj ${ref_proj} --study-proj ${study_proj} --reference-labels ${reference_labels} \\
        --tga-range ${lo} ${hi} --female-max-f ${params.sex_female_max_f} --male-min-f ${params.sex_male_min_f} --out-dir .
    """
}

// The only step that reads the hidden ground truth: compares QC decisions with the injected problems.
process QC_SCORE {
    label 'python'
    publishDir "${params.outdir}/qc_scoring${params.qc_tag}", mode: 'copy'

    input:
    path sample_qc
    path plate_qc
    path wells_truth
    path ground_truth
    path ingest_report

    output:
    path 'qc_detection.tsv'
    path 'qc_detection_summary.json'

    script:
    """
    biobank-release qc-score --sample-qc ${sample_qc} --plate-qc ${plate_qc} --truth-wells ${wells_truth} \\
        --truth ${ground_truth} --ingest-report ${ingest_report} --out-dir .
    """
}
