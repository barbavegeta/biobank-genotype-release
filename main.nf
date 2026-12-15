#!/usr/bin/env nextflow
/*
 * Genotype-array QC, imputation and versioned data releases on simulated biobank data.
 * Stages run in order; --stop_after <stage> ends the run after that stage.
 */
include { PREPARE                          } from './subworkflows/prepare'
include { SIMULATE_PLAN; SIMULATE_DELIVERY } from './subworkflows/simulate'
include { INGEST                           } from './subworkflows/ingest'
include { QC                               } from './subworkflows/qc'
include { RELEASE_INPUTS; RELEASE_BUILD as BUILD_R1; RELEASE_BUILD as BUILD_R2_FULL;
          RELEASE_UPDATE as UPDATE_R2; RELEASE_CHECK as CHECK_R1; RELEASE_CHECK as CHECK_R2_FULL;
          RELEASE_CHECK as CHECK_R2 } from './subworkflows/release'
include { RELEASE_COMPARE                  } from './modules/local/release'
include { RELEASE_SCALING                  } from './subworkflows/scaling'
include { IMPUTE_RELEASE                   } from './subworkflows/impute'
include { FORMAT_BENCHMARK                 } from './subworkflows/formats'

def stageOrder() {
    return ['prepare', 'plan', 'simulate', 'ingest', 'qc', 'release', 'next_release', 'impute', 'scaling', 'formats', 'all']
}

// true when the run continues at least as far as `stage`
def reaches(String stage) {
    return stageOrder().indexOf(params.stop_after) >= stageOrder().indexOf(stage)
}

workflow {
    if (!stageOrder().contains(params.stop_after)) {
        error "--stop_after must be one of ${stageOrder()}"
    }
    PREPARE()
    if (reaches('plan')) {
        SIMULATE_PLAN(PREPARE.out.split, PREPARE.out.calib_samples, PREPARE.out.sites)
    }
    if (reaches('simulate')) {
        SIMULATE_DELIVERY(PREPARE.out.panel, PREPARE.out.sites, PREPARE.out.targets38, PREPARE.out.error_model,
                          PREPARE.out.site_errors, SIMULATE_PLAN.out.wells, SIMULATE_PLAN.out.lab_sites,
                          SIMULATE_PLAN.out.truth_samples)
    }
    if (reaches('ingest')) {
        INGEST(SIMULATE_DELIVERY.out)
    }
    if (reaches('qc')) {
        QC(INGEST.out.bcf, SIMULATE_DELIVERY.out, SIMULATE_PLAN.out.biobank, PREPARE.out.panel,
           PREPARE.out.reference_samples, INGEST.out.report, SIMULATE_PLAN.out.wells, SIMULATE_PLAN.out.ground_truth)
    }
    if (reaches('release')) {
        // first release: built in full from the QC'd delivery
        r1 = channel.value([id: params.release_id, freeze: params.release_freeze])
        RELEASE_INPUTS(INGEST.out.bcf, INGEST.out.reference, SIMULATE_PLAN.out.biobank)
        fai = RELEASE_INPUTS.out.fai
        withdrawals = RELEASE_INPUTS.out.withdrawals
        BUILD_R1(r1, INGEST.out.bcf, fai, QC.out.sample_qc, QC.out.summary, withdrawals, RELEASE_INPUTS.out.positions)
        CHECK_R1(r1, channel.value('release'), BUILD_R1.out.assembled, BUILD_R1.out.regions, INGEST.out.bcf,
                 BUILD_R1.out.barcodes, fai, QC.out.sample_qc, withdrawals, RELEASE_INPUTS.out.counts)
    }
    if (reaches('next_release')) {
        // next release after withdrawals, built both ways: incrementally from the published first release
        // (published as the release) and in full (published separately, as the reference to compare against)
        r2 = channel.value([id: params.next_release_id, freeze: params.next_release_freeze])
        UPDATE_R2(r2, CHECK_R1.out.release, fai, QC.out.sample_qc, QC.out.summary, withdrawals,
                  RELEASE_INPUTS.out.positions)
        CHECK_R2(r2, channel.value('release'), UPDATE_R2.out.assembled, UPDATE_R2.out.regions, INGEST.out.bcf,
                 UPDATE_R2.out.barcodes, fai, QC.out.sample_qc, withdrawals, RELEASE_INPUTS.out.counts)
        BUILD_R2_FULL(r2, INGEST.out.bcf, fai, QC.out.sample_qc, QC.out.summary, withdrawals,
                      RELEASE_INPUTS.out.positions)
        CHECK_R2_FULL(r2, channel.value('release_full_rebuild'), BUILD_R2_FULL.out.assembled, BUILD_R2_FULL.out.regions,
                      INGEST.out.bcf, BUILD_R2_FULL.out.barcodes, fai, QC.out.sample_qc, withdrawals,
                      RELEASE_INPUTS.out.counts)
        RELEASE_COMPARE(r2, CHECK_R2_FULL.out.release, CHECK_R2_FULL.out.dumps, CHECK_R2.out.release, CHECK_R2.out.dumps)
    }
    if (reaches('impute')) {
        // the next release phased and imputed, then scored against the participants' true genotypes
        IMPUTE_RELEASE(r2, CHECK_R2.out.release, PREPARE.out.panel, PREPARE.out.reference_samples,
                       SIMULATE_PLAN.out.linkage)
    }
    if (reaches('scaling')) {
        // how the cost of the next release grows with cohort size, built both ways
        RELEASE_SCALING(INGEST.out.bcf, QC.out.sample_qc, BUILD_R1.out.barcodes, BUILD_R1.out.headers,
                        BUILD_R1.out.regions, BUILD_R2_FULL.out.barcodes, BUILD_R2_FULL.out.headers)
    }
    if (reaches('formats')) {
        // pVCF, BGEN, PGEN and VCF Zarr on the next release's benchmark region, at the same cohort sizes
        FORMAT_BENCHMARK(RELEASE_SCALING.out.next_vcf, RELEASE_SCALING.out.span)
    }
}
