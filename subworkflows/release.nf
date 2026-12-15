include { RELEASE_SOURCE_SITES; RELEASE_SAMPLES; RELEASE_PVCF; RELEASE_BGEN; RELEASE_UPDATE_PVCF; RELEASE_UPDATE_BGEN;
          RELEASE_BGI; RELEASE_ASSEMBLE; RELEASE_DUMP_PVCF; RELEASE_DUMP_BGEN; RELEASE_VALIDATE } from '../modules/local/release'

// Regions holding variants, from a regions.tsv channel: [region, chrom, span]
def regionsWithVariants(regions_tsv) {
    return regions_tsv
        .splitCsv(header: true, sep: '\t')
        .filter { r -> (r.n_variants as long) > 0 }
        .map { r -> [r.region, r.chrom, "${r.chrom}:${(r.start as long) + 1}-${r.end}"] }
}

// [region, chrom, span] with the QC'd delivery of its chromosome: [region, chrom, span, bcf, csi]
def withSource(regions, harmonised) {
    return regions
        .map { r -> ["chr${r[1]}", r[0], r[1], r[2]] }
        .combine(harmonised, by: 0)
        .map { row -> row[1..5] }
}

// Regional pVCF, BGEN and index files as one list, for assembly
def regionalFiles(pvcf, bgen, bgi) {
    return pvcf.map { row -> row[1..2] }
        .mix(bgen.join(bgi).map { row -> row[1..2] })
        .flatten()
        .collect()
}

// Inputs shared by every release: reference index, dated withdrawal list, the delivery's positions and counts
workflow RELEASE_INPUTS {
    take:
    harmonised   // [chrom, bcf, csi] per chromosome (chr20, chrX): the QC'd delivery
    reference    // [fasta, index files]
    biobank      // biobank records, including the dated withdrawal list

    main:
    RELEASE_SOURCE_SITES(harmonised)

    emit:
    fai         = reference.map { row -> row[1] }.flatten().filter { f -> f.name.endsWith('.fai') }.first()
    withdrawals = biobank.flatten().filter { f -> f.name.startsWith('withdrawals') }.first()
    positions   = RELEASE_SOURCE_SITES.out.positions.collect()
    counts      = RELEASE_SOURCE_SITES.out.count.collect()
}

// Full rebuild of a release from the QC'd delivery
workflow RELEASE_BUILD {
    take:
    rel
    harmonised
    fai
    sample_qc
    qc_summary
    withdrawals
    positions

    main:
    RELEASE_SAMPLES(rel, sample_qc, withdrawals, fai, positions)
    regions = withSource(regionsWithVariants(RELEASE_SAMPLES.out.regions), harmonised)
    RELEASE_PVCF(regions, RELEASE_SAMPLES.out.barcodes.first(), RELEASE_SAMPLES.out.headers.first())
    RELEASE_BGEN(RELEASE_PVCF.out, RELEASE_SAMPLES.out.psam.first())
    RELEASE_BGI(RELEASE_BGEN.out)
    RELEASE_ASSEMBLE(rel, RELEASE_SAMPLES.out.regions, regionalFiles(RELEASE_PVCF.out, RELEASE_BGEN.out, RELEASE_BGI.out),
                     RELEASE_SAMPLES.out.sample_file, RELEASE_SAMPLES.out.metrics, RELEASE_SAMPLES.out.counts, qc_summary)

    emit:
    assembled = RELEASE_ASSEMBLE.out
    regions   = RELEASE_SAMPLES.out.regions
    barcodes  = RELEASE_SAMPLES.out.barcodes
    headers   = RELEASE_SAMPLES.out.headers
}

// Incremental update: the previous published release minus participants who withdrew since. It can only remove
// samples and the regions must be unchanged: bcftools and the BGEN subsetter refuse unknown samples, and
// validation compares every genotype with the QC'd delivery.
workflow RELEASE_UPDATE {
    take:
    rel
    previous     // the previous release, as published
    fai
    sample_qc
    qc_summary
    withdrawals
    positions

    main:
    RELEASE_SAMPLES(rel, sample_qc, withdrawals, fai, positions)
    regions = RELEASE_SAMPLES.out.regions                          // [region, chrom, start, end]
        .splitCsv(header: true, sep: '\t')
        .filter { r -> (r.n_variants as long) > 0 }
        .map { r -> [r.region, r.chrom, r.start, r.end] }
    sample_file = RELEASE_SAMPLES.out.sample_file.first()
    RELEASE_UPDATE_PVCF(regions, previous, sample_file, RELEASE_SAMPLES.out.headers.first())
    RELEASE_UPDATE_BGEN(regions, previous, sample_file)
    RELEASE_BGI(RELEASE_UPDATE_BGEN.out)
    RELEASE_ASSEMBLE(rel, RELEASE_SAMPLES.out.regions,
                     regionalFiles(RELEASE_UPDATE_PVCF.out, RELEASE_UPDATE_BGEN.out, RELEASE_BGI.out),
                     RELEASE_SAMPLES.out.sample_file, RELEASE_SAMPLES.out.metrics, RELEASE_SAMPLES.out.counts, qc_summary)

    emit:
    assembled = RELEASE_ASSEMBLE.out
    regions   = RELEASE_SAMPLES.out.regions
    barcodes  = RELEASE_SAMPLES.out.barcodes
    headers   = RELEASE_SAMPLES.out.headers
}

// Validate an assembled release and publish it to outdir/<publish_to>/<release id> if every check passes
workflow RELEASE_CHECK {
    take:
    rel
    publish_to
    assembled
    regions_tsv
    harmonised
    barcodes
    fai
    sample_qc
    withdrawals
    counts

    main:
    regions = withSource(regionsWithVariants(regions_tsv), harmonised)
    RELEASE_DUMP_PVCF(regions, assembled, barcodes)
    RELEASE_DUMP_BGEN(regions.map { r -> r[0] }, assembled)
    dumps = RELEASE_DUMP_PVCF.out.mix(RELEASE_DUMP_BGEN.out).flatten().collect()
    RELEASE_VALIDATE(rel, publish_to, assembled, dumps, counts, sample_qc, withdrawals, fai)

    emit:
    release = RELEASE_VALIDATE.out.release
    report  = RELEASE_VALIDATE.out.report
    dumps   = dumps
}
