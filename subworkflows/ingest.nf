include { VERIFY_PLATE; MERGE_PLATE; MERGE_COHORT; PREP_REFERENCE; HARMONISE; INGEST_REPORT } from '../modules/local/ingest'

workflow INGEST {
    take:
    delivery     // one directory per plate

    main:
    VERIFY_PLATE(delivery)
    MERGE_PLATE(VERIFY_PLATE.out.plate.combine(channel.of('chr20', 'chrX')))
    MERGE_COHORT(MERGE_PLATE.out.groupTuple())
    PREP_REFERENCE(file(params.reference, checkIfExists: true))
    HARMONISE(MERGE_COHORT.out, PREP_REFERENCE.out)
    INGEST_REPORT(VERIFY_PLATE.out.check.collect(), HARMONISE.out.stats.collect())

    emit:
    bcf       = HARMONISE.out.bcf
    report    = INGEST_REPORT.out
    reference = PREP_REFERENCE.out
}
