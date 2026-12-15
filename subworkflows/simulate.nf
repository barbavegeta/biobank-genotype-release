include { PANEL_GT as TRUTH_GT; CONCAT_GT as TRUTH_CONCAT } from '../modules/local/prepare'
include { SIM_PLAN; CONTIGS; TRUTH_MATRIX; SIM_PLATE; PACKAGE_PLATE } from '../modules/local/simulate'

// Plate layout, IDs, injected problems and the hidden ground truth (no genotypes).
workflow SIMULATE_PLAN {
    take:
    split
    calib_samples
    sites

    main:
    SIM_PLAN(split, file(params.sim_config, checkIfExists: true), calib_samples, sites)

    emit:
    wells         = SIM_PLAN.out.wells
    lab_sites     = SIM_PLAN.out.lab_sites
    truth_samples = SIM_PLAN.out.truth_samples
    biobank       = SIM_PLAN.out.biobank
    ground_truth  = SIM_PLAN.out.truth     // restricted: read only by QC scoring
    linkage       = SIM_PLAN.out.linkage   // restricted: read only by imputation scoring
}

// The genotyping lab's delivery: one bgzipped single-sample VCF per well, per-plate QC report and checksums.
workflow SIMULATE_DELIVERY {
    take:
    panel
    sites
    targets38
    error_model
    site_errors
    wells
    lab_sites
    truth_samples

    main:
    config = file(params.sim_config, checkIfExists: true)
    TRUTH_GT(panel, targets38, truth_samples, 'truth')
    TRUTH_CONCAT(TRUTH_GT.out.map { row -> row[1..3] }.flatten().collect(), 'truth')
    TRUTH_MATRIX(sites, TRUTH_CONCAT.out)
    CONTIGS(panel)
    n_plates = new org.yaml.snakeyaml.Yaml().load(config.text).layout.n_plates as int
    plates = (1..n_plates).collect { n -> String.format('PL%04d', n) }
    SIM_PLATE(plates, wells, lab_sites, site_errors, error_model, config, CONTIGS.out.collect(), TRUTH_MATRIX.out)
    PACKAGE_PLATE(SIM_PLATE.out)

    emit:
    PACKAGE_PLATE.out.dir
}
