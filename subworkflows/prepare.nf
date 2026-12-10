include { KING_TABLE; SPLIT_SAMPLES; OMNI_SITES; OMNI_BED; LIFTOVER; PANEL_SITES; MATCH_SITES;
          OVERLAP_SAMPLES; CALIB_OMNI_GT; PANEL_GT as CALIB_PANEL_GT; CONCAT_GT as CALIB_CONCAT; CALIBRATE } from '../modules/local/prepare'

workflow PREPARE {
    main:
    panel = channel.of(
        ['chr20', file(params.panel_chr20, checkIfExists: true), file(params.panel_chr20 + '.tbi', checkIfExists: true)],
        ['chrX',  file(params.panel_chrX,  checkIfExists: true), file(params.panel_chrX + '.tbi',  checkIfExists: true)])
    panel_chr20 = panel.filter { row -> row[0] == 'chr20' }.first()
    omni  = channel.value([file(params.omni, checkIfExists: true), file(params.omni + '.tbi', checkIfExists: true)])
    ped_population = file(params.ped_population, checkIfExists: true)

    // participant / reference split, with a KING screen for undocumented relatives
    KING_TABLE(panel_chr20)
    SPLIT_SAMPLES(ped_population, file(params.pedigree, checkIfExists: true), file(params.sample_info, checkIfExists: true),
                  file(params.related, checkIfExists: true), KING_TABLE.out.kin0)

    // array sites: Omni2.5 (GRCh37) lifted to GRCh38 and matched to the panel
    OMNI_SITES(omni)
    OMNI_BED(OMNI_SITES.out)
    LIFTOVER(OMNI_BED.out, file(params.chain, checkIfExists: true))
    PANEL_SITES(panel, LIFTOVER.out.lifted)
    MATCH_SITES(OMNI_SITES.out, LIFTOVER.out.lifted, PANEL_SITES.out.collect())

    // error model: real Omni calls vs WGS genotypes for the samples present in both
    OVERLAP_SAMPLES(omni, panel_chr20, ped_population)
    CALIB_OMNI_GT(omni, MATCH_SITES.out.targets37, OVERLAP_SAMPLES.out.samples)
    CALIB_PANEL_GT(panel, MATCH_SITES.out.targets38, OVERLAP_SAMPLES.out.samples, 'calib_panel')
    CALIB_CONCAT(CALIB_PANEL_GT.out.map { row -> row[1..3] }.flatten().collect(), 'calib_panel')
    CALIBRATE(MATCH_SITES.out.sites, CALIB_OMNI_GT.out, CALIB_CONCAT.out, OVERLAP_SAMPLES.out.sex)

    emit:
    panel        = panel
    split        = SPLIT_SAMPLES.out.split
    reference_samples = SPLIT_SAMPLES.out.reference_samples
    sites        = CALIBRATE.out.sites
    targets38    = MATCH_SITES.out.targets38
    error_model  = CALIBRATE.out.model
    site_errors  = CALIBRATE.out.site_errors
    calib_samples = CALIBRATE.out.samples
}
