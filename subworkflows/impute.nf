// Phasing and imputation of a published release, validation of the imputed release, and its accuracy against the
// participants' true genotypes (aggregates only)

include { IMPUTE_MAP; IMPUTE_REFERENCE; IMPUTE_TARGET; IMPUTE_SEGMENT; IMPUTE_BREF3; IMPUTE_BEAGLE; IMPUTE_DUMP; IMPUTE_BGEN;
          IMPUTE_BGI; IMPUTE_READBACK; IMPUTE_ASSEMBLE; IMPUTE_VALIDATE; IMPUTE_TRUTH; IMPUTE_SCORE;
          IMPUTE_SCORE_SUMMARY } from '../modules/local/impute'

// [segment, span, haploid males] per chromosome: chrX as PAR1, non-PAR, PAR2, named to sort in genomic order
def segmentsOf(String chrom) {
    if (chrom != 'X') {
        return [[chrom, chrom, false]]
    }
    def p1 = params.par1_end as long
    def p2 = params.par2_start as long
    return [['X_1_PAR1', "X:1-${p1}", false],
            ['X_2_nonPAR', "X:${p1 + 1}-${p2 - 1}", true],
            ['X_3_PAR2', "X:${p2}-${params.chrx_length}", false]]
}

def variantCount(stats) {
    return stats.readLines()[1].split('\t')[1] as long
}

workflow IMPUTE_RELEASE {
    take:
    rel                 // [id, freeze]
    release             // the published, validated release directory
    panel               // [chr20 | chrX, vcf, tbi]: 1000 Genomes high-coverage panel
    reference_samples   // held-out reference samples (split)
    linkage             // restricted: participant -> 1000 Genomes sample, for scoring only

    main:
    chroms     = channel.of('20', 'X')
    release_id = rel.map { r -> r.id }
    release_v  = release.collect()
    linkage_v  = linkage.collect()
    panel_c    = panel.map { c, vcf, tbi -> [c - 'chr', vcf, tbi] }

    maps = IMPUTE_MAP(chroms, file(params.beagle_maps, checkIfExists: true))
    IMPUTE_REFERENCE(panel_c.map { c, vcf, tbi -> [c, vcf, tbi, segmentsOf(c).collect { seg, span, hap -> [seg, span] }] },
                     reference_samples.collect())
    // [segment, vcf, tbi], from segment_<name>.vcf.gz
    ref_segments = IMPUTE_REFERENCE.out.segments.flatMap { c, vcfs, tbis ->
        [vcfs instanceof List ? vcfs : [vcfs], tbis instanceof List ? tbis : [tbis]].transpose().collect { v, t ->
            [v.name.replaceFirst(/^segment_/, '').replaceFirst(/\.vcf\.gz$/, ''), v, t]
        }
    }
    targets = IMPUTE_TARGET(chroms, release_v, release_id)
    orders  = targets.map { c, vcf, tbi, order, males, females -> [c, order] }

    IMPUTE_SEGMENT(targets.flatMap { c, vcf, tbi, order, males, females ->
        segmentsOf(c).collect { seg, span, hap -> [c, seg, span, hap, vcf, tbi, order, males, females] }
    })
    // a segment without array variants (PAR2 in the test data) is not imputed
    to_impute = IMPUTE_SEGMENT.out.vcf
        .map { c, seg, span, vcf, tbi -> [seg, c, span, vcf, tbi] }
        .join(IMPUTE_SEGMENT.out.stats.map { c, seg, stats -> [seg, stats] })
        .filter { seg, c, span, vcf, tbi, stats -> variantCount(stats) > 0 }
        .join(ref_segments)
        .map { seg, c, span, vcf, tbi, stats, ref, ref_tbi -> [seg, c, span, vcf, tbi, ref] }
    IMPUTE_BREF3(to_impute.map { seg, c, span, vcf, tbi, ref -> [seg, ref] })
    IMPUTE_BEAGLE(to_impute.map { seg, c, span, vcf, tbi, ref -> [seg, c, span, vcf, tbi] }
                      .join(IMPUTE_BREF3.out)
                      .map { seg, c, span, vcf, tbi, bref -> [c, seg, span, vcf, tbi, bref] }
                      .combine(maps, by: 0))

    by_chrom = IMPUTE_BEAGLE.out.vcf.groupTuple(by: 0).map { c, segs, vcfs ->
        def pairs = [segs, vcfs].transpose().sort { a, b -> a[0] <=> b[0] }
        [c, pairs.collect { p -> p[0] }, pairs.collect { p -> p[1] }]
    }
    IMPUTE_DUMP(by_chrom)
    IMPUTE_BGEN(IMPUTE_DUMP.out.join(orders), release_v, release_id)
    IMPUTE_BGI(IMPUTE_BGEN.out)
    IMPUTE_READBACK(IMPUTE_BGI.out, release_v, release_id)

    assembled = IMPUTE_ASSEMBLE(rel,
                                IMPUTE_BGI.out.flatMap { c, bgen, bgi -> [bgen, bgi] }.collect(),
                                IMPUTE_DUMP.out.map { c, variants, ds, gp -> variants }.collect(),
                                IMPUTE_SEGMENT.out.stats.map { c, seg, stats -> stats }.collect(),
                                IMPUTE_BEAGLE.out.log.collect(),
                                IMPUTE_REFERENCE.out.ac.map { c, ac -> ac }.collect(),
                                release_v)
    IMPUTE_VALIDATE(rel, assembled, IMPUTE_DUMP.out.map { c, variants, ds, gp -> ds }.collect(),
                    IMPUTE_READBACK.out.collect(), release_v)

    // accuracy against the truth: restricted inputs, aggregate outputs
    truth = IMPUTE_TRUTH(panel_c.join(orders), linkage_v)
    IMPUTE_SCORE(IMPUTE_DUMP.out.map { c, variants, ds, gp -> [c, variants, ds] }.join(truth).join(IMPUTE_REFERENCE.out.ac),
                 linkage_v, release_v, release_id)
    IMPUTE_SCORE_SUMMARY(IMPUTE_SCORE.out.sums.collect(), IMPUTE_SCORE.out.variants.collect(), release_id)

    emit:
    release = IMPUTE_VALIDATE.out.release
    report  = IMPUTE_VALIDATE.out.report
}
