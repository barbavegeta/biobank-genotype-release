import numpy as np
import pandas as pd

from biobank_release.qcmetrics import compute, in_regions, truth_dosage


def test_in_regions_half_open_bed():
    bed = pd.DataFrame({"chrom": ["20", "20"], "start": [99, 199], "end": [110, 200]})
    pos = pd.Series([99, 100, 110, 111, 200, 201])
    assert in_regions(pd.Series(["20"] * 6), pos, bed).tolist() == [False, True, True, False, True, False]


def test_truth_dosage_homref_default_and_allele_mismatch():
    sites = pd.DataFrame({"chrom": ["20"] * 4, "pos": [10, 20, 30, 40], "ref": ["A"] * 4, "alt": ["G"] * 4})
    giab = pd.DataFrame({"chrom": ["20", "20"], "pos": [20, 30], "g_ref": ["A", "A"], "g_alt": ["G", "T"], "gt": ["0|1", "1|1"]})
    t = truth_dosage(sites, giab, np.array([True, True, True, False]))
    assert t.tolist() == [0, 1, -1, -1]


def test_compute_replicate_and_control_concordance():
    wells = pd.DataFrame({"barcode": ["a", "b", "c"], "plate": "P1", "is_control": [False, False, True],
                          "technical_replicate": [True, True, False], "participant_id": ["p", "p", ""]})
    sites = pd.DataFrame({"chrom": ["20", "20", "X", "X"], "pos": [10, 20, 30, 40], "ref": "A", "alt": "G"})
    mat = np.array([[0, 0, 0], [1, 2, 1], [2, 2, -1], [0, 0, 0]], dtype=np.int8)
    dumps = [(sites.iloc[:2], mat[:2], ["a", "b", "c"]), (sites.iloc[2:].reset_index(drop=True), mat[2:], ["a", "b", "c"])]
    giab = pd.DataFrame({"chrom": ["20"], "pos": [20], "g_ref": ["A"], "g_alt": ["G"], "gt": ["0/1"]})
    bed = pd.DataFrame({"chrom": ["20", "X"], "start": [0, 0], "end": [100, 100]})
    m, plates, s = compute(wells, dumps, giab, bed)
    assert plates.loc["P1", "replicate_concordance"] == 0.75
    assert plates.loc["P1", "control_concordance"] == 1.0 and plates.loc["P1", "control_sites_compared"] == 3
    assert m.set_index("barcode").loc["c", "call_rate_computed"] == 0.75
    assert m.set_index("barcode").loc["c", "autosomal_call_rate"] == 1.0
