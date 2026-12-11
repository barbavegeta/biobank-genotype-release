#!/usr/bin/env nextflow
/*
 * Genotype-array QC, imputation and versioned data releases on simulated biobank data.
 * Stages run in order; --stop_after <stage> ends the run after that stage.
 */
include { PREPARE                          } from './subworkflows/prepare'
include { SIMULATE_PLAN; SIMULATE_DELIVERY } from './subworkflows/simulate'
include { INGEST                           } from './subworkflows/ingest'
include { QC                               } from './subworkflows/qc'
include { RELEASE                          } from './subworkflows/release'

def stageOrder() {
    return ['prepare', 'plan', 'simulate', 'ingest', 'qc', 'release', 'all']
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
        RELEASE(INGEST.out.bcf, INGEST.out.reference, QC.out.sample_qc, QC.out.summary, SIMULATE_PLAN.out.biobank)
    }
}
