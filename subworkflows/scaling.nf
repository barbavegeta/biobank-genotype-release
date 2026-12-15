include { SCALING_SAMPLES; SCALING_DELIVERY; SCALING_FULL_PVCF; SCALING_FULL_BGEN; SCALING_INC_PVCF; SCALING_INC_BGEN;
          SCALING_BGI; SCALING_COMPARE; SCALING_SUMMARY } from '../modules/local/scaling'

// How the cost of the next release grows with cohort size, built both ways (full rebuild, incremental update),
// on the autosomal region with the most variants.
workflow RELEASE_SCALING {
    take:
    harmonised        // [chrom, bcf, csi] per chromosome: the QC'd delivery
    sample_qc
    previous_barcodes // the previous release's full build: released wells in release order
    previous_headers  //   pVCF headers, one per chromosome
    regions_tsv       //   regions
    next_barcodes     // the next release's full build: released wells
    next_headers      //   pVCF headers

    main:
    region = regions_tsv
        .splitCsv(header: true, sep: '\t')
        .filter { r -> r.chrom != 'X' && (r.n_variants as long) > 0 }
        .toSortedList { a, b -> (b.n_variants as long) <=> (a.n_variants as long) }
        .map { rs -> rs[0] }
    source = region     // [region, chrom, span, bcf, csi]
        .map { r -> ["chr${r.chrom}", r.region, r.chrom, "${r.chrom}:${(r.start as long) + 1}-${r.end}"] }
        .combine(harmonised, by: 0)
        .map { row -> row[1..5] }
        .first()
    copies = channel.fromList(params.scaling_copies.toString().tokenize(',').collect { c -> c.trim() as int })

    SCALING_SAMPLES(copies, sample_qc, previous_barcodes, previous_headers, next_barcodes, next_headers,
                    source.map { row -> row[1] })
    SCALING_DELIVERY(SCALING_SAMPLES.out.cohort, source.map { row -> row[2..4] })

    // full rebuild of both releases from the scaled delivery
    SCALING_FULL_PVCF(SCALING_DELIVERY.out.combine(channel.of('previous', 'next')), source.map { row -> row[2] })
    SCALING_FULL_BGEN(SCALING_FULL_PVCF.out.vcf)
    full_vcf  = SCALING_FULL_PVCF.out.vcf.branch { row -> previous: row[1] == 'previous'; next: true }
    full_bgen = SCALING_FULL_BGEN.out.bgen.branch { row -> previous: row[1] == 'previous'; next: true }

    // incremental update of the previous release
    SCALING_INC_PVCF(full_vcf.previous.map { k, _rel, cohort, vcf, tbi -> [k, cohort, vcf, tbi] })
    SCALING_INC_BGEN(full_bgen.previous.map { k, _rel, cohort, bgen -> [k, cohort, bgen] })

    next_full_bgen = full_bgen.next.map { k, _rel, _cohort, bgen -> [k, bgen] }
    SCALING_BGI(next_full_bgen.map { k, bgen -> [k, 'full', bgen] }
                    .mix(SCALING_INC_BGEN.out.bgen.map { k, bgen -> [k, 'incremental', bgen] }))
    SCALING_COMPARE(full_vcf.next.map { k, _rel, _cohort, vcf, tbi -> [k, vcf, tbi] }
                        .join(next_full_bgen)
                        .join(SCALING_INC_PVCF.out.vcf)
                        .join(SCALING_INC_BGEN.out.bgen))

    times = SCALING_FULL_PVCF.out.times
        .mix(SCALING_FULL_BGEN.out.times, SCALING_INC_PVCF.out.times, SCALING_INC_BGEN.out.times, SCALING_BGI.out)
        .collect()
    SCALING_SUMMARY(times, SCALING_COMPARE.out.collect(), SCALING_SAMPLES.out.counts.collect(),
                    source.map { row -> row[0] })

    emit:
    summary  = SCALING_SUMMARY.out[0]
    next_vcf = full_vcf.next.map { k, _rel, cohort, vcf, tbi -> [k, cohort, vcf, tbi] }  // next release, full build
    span     = source.map { row -> row[2] }                                              // CHROM:START-END
}
