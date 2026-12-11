include { RELEASE_SOURCE_SITES; RELEASE_SAMPLES; RELEASE_PVCF; RELEASE_BGEN; RELEASE_BGI; RELEASE_ASSEMBLE;
          RELEASE_DUMP_PVCF; RELEASE_DUMP_BGEN; RELEASE_VALIDATE } from '../modules/local/release'

workflow RELEASE {
    take:
    harmonised   // [chrom, bcf, csi] per chromosome (chr20, chrX): the QC'd delivery
    reference    // [fasta, index files]
    sample_qc
    qc_summary
    biobank      // biobank records, including the dated withdrawal list

    main:
    fai         = reference.map { row -> row[1] }.flatten().filter { f -> f.name.endsWith('.fai') }.first()
    withdrawals = biobank.flatten().filter { f -> f.name.startsWith('withdrawals') }.first()
    RELEASE_SOURCE_SITES(harmonised)
    RELEASE_SAMPLES(sample_qc, withdrawals, fai, RELEASE_SOURCE_SITES.out.positions.collect())
    barcodes = RELEASE_SAMPLES.out.barcodes.first()

    // regions holding variants -> [region, chrom, span, bcf, csi]
    regions = RELEASE_SAMPLES.out.regions
        .splitCsv(header: true, sep: '\t')
        .filter { r -> (r.n_variants as long) > 0 }
        .map { r -> ["chr${r.chrom}", r.region, r.chrom, "${r.chrom}:${(r.start as long) + 1}-${r.end}"] }
        .combine(harmonised, by: 0)
        .map { row -> row[1..5] }

    RELEASE_PVCF(regions, barcodes, RELEASE_SAMPLES.out.headers.first())
    RELEASE_BGEN(RELEASE_PVCF.out, RELEASE_SAMPLES.out.psam.first())
    RELEASE_BGI(RELEASE_BGEN.out)
    regional = RELEASE_PVCF.out.map { row -> row[1..2] }
        .mix(RELEASE_BGEN.out.join(RELEASE_BGI.out).map { row -> row[1..2] })
        .flatten()
        .collect()
    RELEASE_ASSEMBLE(RELEASE_SAMPLES.out.regions, regional, RELEASE_SAMPLES.out.sample_file,
                     RELEASE_SAMPLES.out.metrics, RELEASE_SAMPLES.out.counts, qc_summary)
    assembled = RELEASE_ASSEMBLE.out.first()

    RELEASE_DUMP_PVCF(regions, assembled, barcodes)
    RELEASE_DUMP_BGEN(regions.map { row -> row[0] }, assembled)
    RELEASE_VALIDATE(assembled, RELEASE_DUMP_PVCF.out.mix(RELEASE_DUMP_BGEN.out).flatten().collect(),
                     RELEASE_SOURCE_SITES.out.count.collect(), sample_qc, withdrawals, fai)

    emit:
    release = RELEASE_VALIDATE.out.release
    report  = RELEASE_VALIDATE.out.report
}
