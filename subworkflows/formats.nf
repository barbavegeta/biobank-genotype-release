include { FORMATS_TASKS; FORMATS_CONVERT; FORMATS_QUERY; FORMATS_CHECK; FORMATS_SUMMARY } from '../modules/local/formats'

// pVCF, BGEN, PGEN and VCF Zarr compared on the next release's benchmark region, at every scaling cohort size:
// the release's own file and cohorts k times its size.
workflow FORMAT_BENCHMARK {
    take:
    release_vcf   // [k, cohort, vcf, tbi]: the next release's region, built in full for k copies of the delivery
    span          // the region, CHROM:START-END

    main:
    FORMATS_TASKS(release_vcf, span)
    FORMATS_CONVERT(release_vcf.combine(channel.of('bgen', 'pgen', 'vcz')))

    pvcf = release_vcf.map { k, _cohort, vcf, tbi -> [k, 'pvcf', vcf.name.replaceAll(/\.vcf\.gz$/, ''), [vcf, tbi]] }
    converted = FORMATS_CONVERT.out.files.map { k, format, files -> [k, format, 'release', files] }
    FORMATS_QUERY(pvcf.mix(converted).combine(FORMATS_TASKS.out, by: 0))

    answers = FORMATS_QUERY.out.answers
        .groupTuple(size: 4)
        .map { k, files -> [k, files.flatten()] }
    FORMATS_CHECK(FORMATS_TASKS.out.join(answers))

    FORMATS_SUMMARY(FORMATS_CONVERT.out.times.mix(FORMATS_QUERY.out.times).collect(),
                    FORMATS_QUERY.out.size.collect(), FORMATS_CHECK.out.collect(), span)

    emit:
    summary = FORMATS_SUMMARY.out
}
