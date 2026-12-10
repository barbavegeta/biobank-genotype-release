import gzip
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from biobank_release.simulate import (
    WELLS,
    ErrorModel,
    generate_plate,
    is_edge,
    load_config,
    plan,
    simulate_calls,
    site_class,
)

CFG_PATH = Path(__file__).parents[1] / "config" / "simulate.yaml"


def _cfg(n_plates=10):
    cfg = load_config(CFG_PATH)
    cfg["layout"]["n_plates"] = n_plates
    return cfg


def _split(n_participants=940):
    rng = np.random.default_rng(0)
    ids = [f"HG{i:05d}" for i in range(n_participants)]
    df = pd.DataFrame({"sample": ids, "sex": rng.choice(["1", "2"], n_participants), "pop": "GBR",
                       "superpop": "EUR", "role": "participant_unrelated"})
    ctrl = pd.DataFrame({"sample": ["NA12878"], "sex": ["2"], "pop": ["CEU"], "superpop": ["EUR"], "role": ["control"]})
    return pd.concat([df, ctrl], ignore_index=True)


@pytest.fixture(scope="module")
def p():
    return plan(_split(), _cfg(), calib_call_rates=np.full(100, 0.997))


def test_layout_per_policy(p):
    w = p.wells
    for plate, g in w.groupby("plate"):
        assert len(g) == 96 and set(g["well"]) == set(WELLS)
        ctrl = g[g["is_control"]]
        assert ctrl["well"].tolist() == ["H12"] and ctrl["dna"].item() == "NA12878"
        parts = g[~g["is_control"]]
        assert parts["participant_id"].nunique() == 94
        rep = parts[parts["technical_replicate"]]
        assert len(rep) == 2 and rep["participant_id"].nunique() == 1
        assert sorted(rep["edge"].tolist()) == [False, True]          # one edge, one interior well
        assert rep["chip_barcode"].nunique() == 2                      # on different BeadChips
        assert g.groupby("chip_barcode").size().tolist() == [48, 48]


def test_ids_unique_and_pseudonymous(p):
    w = p.wells
    assert w["barcode"].is_unique
    assert not w.loc[~w["is_control"], "barcode"].str.contains("HG|NA").any()
    assert p.participants["participant_id"].is_unique


def test_column_swap_has_enough_opposite_sex_pairs(p):
    gt = p.ground_truth["plates"]
    swap = next(v for v in gt.values() if v["problem"] == "column_swap")
    assert swap["opposite_sex_pairs"] >= 5
    sw = p.wells[p.wells["problems"].map(lambda x: "column_swap" in x)]
    assert len(sw) == 16 and (sw["dna"] != sw["kgp_label"]).all()


def test_injection_counts_match_config(p):
    c = p.ground_truth["counts"]["problems"]
    cfg = _cfg()["injections"]
    assert c["low_call_rate"] == cfg["low_call_rate_samples"]["n"]
    assert c["sex_mislabel"] == cfg["sex_mislabel"]["n"]
    assert c["tga_out_of_range"] == cfg["tga_out_of_range"]["n"]
    assert c["no_questionnaire"] == cfg["missing_self_reported_sex"]["no_questionnaire"]
    assert c["replicate_low_concordance"] == 2 and c["control_low_concordance"] == 1
    q = p.questionnaire
    assert (q["self_reported_sex_at_birth"] == "Intersex").sum() == cfg["intersex"]["n"]
    assert len(q) == 940 - cfg["missing_self_reported_sex"]["no_questionnaire"]
    assert len(p.withdrawals) == cfg["withdrawals"]["n"]


def test_plan_is_deterministic():
    a = plan(_split(), _cfg(), np.full(100, 0.997))
    b = plan(_split(), _cfg(), np.full(100, 0.997))
    pd.testing.assert_frame_equal(a.wells, b.wells)
    assert json.dumps(a.ground_truth, default=str) == json.dumps(b.ground_truth, default=str)


def test_qc_facing_files_carry_no_kgp_ids(p):
    for df in (p.questionnaire, p.plating_record, p.lab_manifest, p.withdrawals):
        assert not df.astype(str).apply(lambda s: s.str.contains(r"HG\d{5}|NA\d{5}")).any().any()


def _em(n):
    off = {k: (1 - np.eye(3)) / 2 for k in ("autosome", "chrX_PAR", "chrX_nonPAR_female", "chrX_nonPAR_male")}
    return ErrorModel(site_missing=np.full(n, 0.003), site_error=np.full(n, 0.002), mean_missing=0.003, offdiag=off)


def test_discordance_target_met_with_heavy_tailed_site_errors():
    from biobank_release.simulate import multiplier_for_target
    rng = np.random.default_rng(5)
    n = 200_000
    site_error = np.where(rng.random(n) < 0.01, rng.uniform(0.3, 1.0, n), rng.exponential(0.001, n))  # bad-probe tail
    em = _em(n)
    em.site_error = site_error
    em.site_missing[:] = 0
    u = multiplier_for_target(site_error, 0.025, 0.5)
    assert abs(np.minimum(site_error * u, 0.5).mean() - 0.025) < 1e-6
    truth = rng.integers(0, 3, n).astype(np.int8)
    calls = simulate_calls(truth, np.zeros(n, dtype=np.int8), em, 0.0, 1.0, 0.025, 0.5, rng)
    assert abs((calls != truth).mean() - 0.025) < 0.002


def test_simulate_calls_hits_targets():
    n = 200_000
    rng = np.random.default_rng(1)
    truth = rng.integers(0, 3, n).astype(np.int8)
    cls = np.zeros(n, dtype=np.int8)
    calls = simulate_calls(truth, cls, _em(n), missing_rate=0.03, error_multiplier=1.0, discordance_target=0.025,
                           max_err=0.5, rng=rng)
    called = calls >= 0
    assert abs((~called).mean() - 0.03) < 0.002
    assert abs((calls[called] != truth[called]).mean() - 0.025) < 0.002


def test_generate_plate_writes_valid_bgzipped_vcf(tmp_path, p):
    sites = pd.DataFrame({"chrom": ["chr20", "chr20", "chrX"], "pos": [100, 200, 5_000_000], "ref": ["A", "C", "G"],
                          "alt": ["G", "T", "A"], "omni_id": ["s1", "s2", "s3"], "par": [False, False, False]})
    g = p.wells[p.wells["plate_no"] == 1]
    dnas = sorted(set(g["dna"]))
    truth = np.zeros((3, len(dnas)), dtype=np.int8)
    rep = generate_plate(g, truth, dnas, sites, _em(3), _cfg(), {"chr20": 64444167, "chrX": 156040895}, tmp_path)
    assert len(rep) == 96 and rep["call_rate"].between(0, 1).all()
    f = tmp_path / f"{g['barcode'].iloc[0]}.vcf.gz"
    raw = f.read_bytes()
    assert raw[12:14] == b"BC"                                   # BGZF extra field
    lines = gzip.decompress(raw).decode().splitlines()
    assert lines[0] == "##fileformat=VCFv4.2" and len([x for x in lines if not x.startswith("#")]) == 3


def test_merged_gt():
    from biobank_release.simulate import merged_gt
    assert merged_gt([1, 1]) == "1/2"
    assert merged_gt([0, 2]) == "2/2"
    assert merged_gt([0, 0]) == "0/0"
    assert merged_gt([2, 1]) == "./."      # inconsistent after errors -> no-call
    assert merged_gt([-1, 0]) == "./."


def test_generate_plate_merges_multiallelic_records(tmp_path, p):
    sites = pd.DataFrame({"chrom": ["chr20", "chr20", "chr20"], "pos": [100, 300, 300], "ref": ["A", "C", "C"],
                          "alt": ["G", "A", "T"], "omni_id": ["s1", "s2", "s2"], "par": [False] * 3,
                          "multi_group": ["", "m1", "m1"]})
    g = p.wells[p.wells["plate_no"] == 1]
    dnas = sorted(set(g["dna"]))
    truth = np.zeros((3, len(dnas)), dtype=np.int8)
    truth[1, :] = 1
    truth[2, :] = 1
    em = _em(3)
    em.site_error[:] = 0
    em.site_missing[:] = 0
    generate_plate(g, truth, dnas, sites, em, _cfg(), {"chr20": 64444167, "chrX": 156040895}, tmp_path)
    rec = [x for x in gzip.decompress((tmp_path / f"{g['barcode'].iloc[0]}.vcf.gz").read_bytes()).decode().splitlines()
           if not x.startswith("#")]
    assert len(rec) == 2
    assert rec[1].split("\t")[3:5] == ["C", "A,T"] and rec[1].split("\t")[-1] == "1/2"


def test_site_class():
    s = pd.DataFrame({"chrom": ["chr20", "chrX", "chrX"], "par": [False, True, False]})
    assert site_class(s, male=False).tolist() == [0, 1, 2]
    assert site_class(s, male=True).tolist() == [0, 1, 3]


def test_is_edge():
    assert is_edge("A5") and is_edge("C1") and is_edge("H12") and not is_edge("D6")


def test_ref_swap_sites_selected_and_written(tmp_path):
    rng = np.random.default_rng(3)
    n = 400
    ref = rng.choice(list("ACGT"), n)
    alt = np.array([{"A": "G", "C": "T", "G": "A", "T": "C"}[r] if i % 4 else {"A": "T", "C": "G", "G": "C", "T": "A"}[r]
                    for i, r in enumerate(ref)])
    sites = pd.DataFrame({"chrom": "chr20", "pos": np.arange(1, n + 1) * 100, "ref": ref, "alt": alt,
                          "id": [f"20:{(i + 1) * 100}:{r}:{a}" for i, (r, a) in enumerate(zip(ref, alt))],
                          "omni_id": [f"s{i}" for i in range(n)], "par": False, "multi_group": ""})
    pl = plan(_split(), _cfg(), np.full(100, 0.997), sites)
    sw = pl.lab_sites[pl.lab_sites["lab_ref_swapped"]]
    assert len(sw) == 20
    assert not (sw["ref"] + sw["alt"]).isin(["AT", "TA", "CG", "GC"]).any()
    assert sorted(sw["id"]) == pl.ground_truth["sites"]["ref_allele_swapped_in_lab_vcf"]

    g = pl.wells[pl.wells["plate_no"] == 1]
    dnas = sorted(set(g["dna"]))
    truth = np.zeros((n, len(dnas)), dtype=np.int8)
    em = _em(n)
    em.site_error[:] = 0
    em.site_missing[:] = 0
    generate_plate(g, truth, dnas, pl.lab_sites, em, _cfg(), {"chr20": 64444167, "chrX": 156040895}, tmp_path)
    recs = [x.split("\t") for x in gzip.decompress((tmp_path / f"{g['barcode'].iloc[0]}.vcf.gz").read_bytes()).decode()
            .splitlines() if not x.startswith("#")]
    i = int(sw.index[0])
    assert recs[i][3] == sw.loc[i, "alt"] and recs[i][4] == sw.loc[i, "ref"]   # alleles swapped
    assert recs[i][-1] == "1/1"                                                 # hom-ref truth recoded
