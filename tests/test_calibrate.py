import numpy as np
import pandas as pd

from biobank_release.calibrate import align_rows, calibrate, confusion


def test_confusion_counts():
    truth = np.array([[0, 1, 2, 0]], dtype=np.int8)
    call = np.array([[0, 2, -1, 1]], dtype=np.int8)
    cm = confusion(truth, call)
    assert cm[0, 0] == 1 and cm[1, 2] == 1 and cm[2, 3] == 1 and cm[0, 1] == 1
    assert cm.sum() == 4


def test_align_rows_maps_keys_and_fails_on_missing():
    target = pd.DataFrame({"chrom": ["chr20", "chr20"], "pos": [5, 3]})
    dump = pd.DataFrame({"chrom": ["chr20", "chr20", "chr20"], "pos": [3, 4, 5]})
    assert align_rows(target, dump, ["chrom", "pos"]).tolist() == [2, 0]
    try:
        align_rows(pd.DataFrame({"chrom": ["chr20"], "pos": [9]}), dump, ["chrom", "pos"])
    except ValueError:
        pass
    else:
        raise AssertionError("expected ValueError")


def test_calibrate_rates_by_class():
    sites = pd.DataFrame({"id": ["a", "b", "c"], "chrom": ["chr20", "chrX", "chrX"], "par": [False, False, True]})
    panel = np.array([[0, 1, 2, 0],
                      [0, 2, 0, 2],   # non-PAR X: samples 1 and 3 are male (haploid -> hom)
                      [1, 1, 0, 0]], dtype=np.int8)
    omni = np.array([[0, 1, 1, -1],   # one discordance, one missing
                     [0, 1, 0, 2],    # male het call on non-PAR X: discordant
                     [1, 1, 0, 0]], dtype=np.int8)
    male = np.array([False, True, False, True])
    site, smp, summary = calibrate(sites, omni, panel, male, ["s1", "s2", "s3", "s4"])
    assert site["n_discordant"].tolist() == [1, 1, 0]
    assert site["n_missing"].tolist() == [1, 0, 0]
    assert abs(summary["overall_discordance"] - 2 / 11) < 1e-12
    c = summary["confusion"]
    assert c["chrX_nonPAR_male"]["counts_truth_by_call_0_1_2_missing"][2][1] == 1
    assert c["chrX_nonPAR_female"]["discordance"] == 0.0
    assert smp.loc[smp["sample"] == "s4", "call_rate"].item() == 2 / 3


def test_merge_structure_separates_sets_and_removes_untyped_sites():
    from biobank_release.calibrate import merge_structure
    # 6 samples: 0-3 major set, 4-5 minor set. Site 0 intersection, site 1 major-only, site 2 minor-only.
    sites = pd.DataFrame({"omni_an": [12, 8, 4]})
    omni = np.array([[0, 1, 2, 0, 1, 0],
                     [0, 1, 1, 2, -1, -1],
                     [-1, -1, -1, -1, 1, 0]], dtype=np.int8)
    major, typed, info = merge_structure(sites, omni, minor_set_max_an=4, major_set_max_an=8)
    assert major.tolist() == [True, True, True, True, False, False]
    assert typed.tolist() == [True, True, False]
    assert info["samples_in_minor_set_excluded_from_calibration"] == 2
