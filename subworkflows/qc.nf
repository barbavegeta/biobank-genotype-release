include { QC_SAMPLESHEET; QC_GT_DUMP; QC_GIAB; QC_CONCAT; QC_PLINK; REF_PANEL_GT; REF_PCA; QC_RULES;
          QC_SCORE } from '../modules/local/qc'

workflow QC {
    take:
    harmonised         // [chrom, bcf, csi] per chromosome
    delivery           // plate directories (lab QC reports)
    biobank            // plating record, questionnaire
    panel              // [chrom, vcf, tbi] 1000 Genomes panel
    reference_samples  // public labels of the reference-panel samples
    ingest_report
    wells_truth        // restricted: QC_SCORE only
    ground_truth       // restricted: QC_SCORE only

    main:
    giab_auto = channel.value([file(params.giab_auto_vcf, checkIfExists: true), file(params.giab_auto_vcf + '.tbi', checkIfExists: true),
                               file(params.giab_auto_bed, checkIfExists: true)])
    giab_x = channel.value([file(params.giab_x_vcf, checkIfExists: true), file(params.giab_x_vcf + '.tbi', checkIfExists: true),
                            file(params.giab_x_bed, checkIfExists: true)])
    QC_SAMPLESHEET(biobank, delivery.collect())
    QC_GT_DUMP(harmonised)
    QC_GIAB(QC_GT_DUMP.out.map { row -> row[1] }.collect(), giab_auto, giab_x)
    QC_CONCAT(harmonised.map { row -> row[1] }.collect(), harmonised.map { row -> row[2] }.collect())
    QC_PLINK(QC_CONCAT.out, QC_SAMPLESHEET.out.keep)
    REF_PANEL_GT(panel.filter { row -> row[0] == 'chr20' }.first(),
                 QC_GT_DUMP.out.filter { row -> row[0] == 'chr20' }.map { row -> row[1] }.first(), reference_samples)
    REF_PCA(REF_PANEL_GT.out, QC_PLINK.out.pfile)
    QC_RULES(QC_SAMPLESHEET.out.sheet, QC_GT_DUMP.out.map { row -> row[1..3] }.flatten().collect(), QC_GIAB.out,
             channel.value([file(params.giab_auto_bed), file(params.giab_x_bed)]),
             QC_PLINK.out.sexcheck, QC_PLINK.out.het, QC_PLINK.out.kin0, QC_PLINK.out.hardy_auto, QC_PLINK.out.hardy_x,
             REF_PCA.out.ref, REF_PCA.out.study, reference_samples)
    QC_SCORE(QC_RULES.out.sample_qc, QC_RULES.out.plate_qc, wells_truth, ground_truth, ingest_report)

    emit:
    sample_qc = QC_RULES.out.sample_qc
    plate_qc  = QC_RULES.out.plate_qc
    summary   = QC_RULES.out.summary
}
