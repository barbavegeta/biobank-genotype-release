import pandas as pd
import pytest

from biobank_release.release import (
    chrom_lengths_from_fai,
    count_variants,
    pvcf_header,
    region_string,
    release_samples,
    sample_file,
    sample_qc_metrics,
    tile_regions,
    withdrawn_by,
)


def test_regions_tile_each_chromosome_without_gaps_or_overlaps():
    bed = tile_regions({"20": 64_444_167, "X": 30}, 20_000_000, "r1")
    c20 = bed[bed["chrom"] == "20"]
    assert c20["start"].tolist() == [0, 20_000_000, 40_000_000, 60_000_000]
    assert c20["end"].tolist() == [20_000_000, 40_000_000, 60_000_000, 64_444_167]
    assert (c20["start"].iloc[1:].to_numpy() == c20["end"].iloc[:-1].to_numpy()).all()
    assert bed[bed["chrom"] == "X"][["start", "end"]].values.tolist() == [[0, 30]]
    assert bed["region"].tolist()[:2] == ["array_r1_chr20_part01", "array_r1_chr20_part02"]
    assert region_string(bed.iloc[1]) == "20:20000001-40000000"


def test_region_size_exactly_divides_the_chromosome():
    bed = tile_regions({"20": 40}, 20, "r1")
    assert bed[["start", "end"]].values.tolist() == [[0, 20], [20, 40]]


def test_region_size_must_be_positive():
    with pytest.raises(ValueError):
        tile_regions({"20": 10}, 0, "r1")


def test_lengths_from_fai_strip_chr_prefix(tmp_path):
    fai = tmp_path / "ref.fa.fai"
    fai.write_text("chr20\t64444167\t7\t60\t61\nchrX\t156040895\t65518645\t60\t61\n")
    assert chrom_lengths_from_fai(fai, ["20", "X"]) == {"20": 64_444_167, "X": 156_040_895}
    with pytest.raises(ValueError):
        chrom_lengths_from_fai(fai, ["22"])


def _qc():
    rows = [
        # barcode, pid, participant, control, excluded, call rate, sex
        ("LB1", "P300", True, False, False, 0.995, "Female"),
        ("LB2", "P100", True, False, False, 0.990, "Male"),
        ("LB3", "P100", True, False, True, 0.985, "Male"),      # lower-call-rate replicate member
        ("LB4", "P200", True, False, True, 0.950, "Unknown"),   # failed QC
        ("LB5", "NA12878", False, True, True, 0.999, "Female"), # control
        ("LB6", "P400", True, False, False, 0.992, "Female"),   # withdraws before the freeze
        ("LB7", "P500", True, False, False, 0.991, "Unknown"),  # Intersex, released with unknown genetic sex
    ]
    df = pd.DataFrame(rows, columns=["barcode", "participant_id", "is_participant", "is_control", "excluded",
                                     "call_rate_computed", "genetic_sex"])
    return df.assign(batch="B01", autosomal_call_rate=df["call_rate_computed"], x_f=0.1, het_f=0.0,
                     het_outlier_3sd=False)


def _withdrawals():
    return pd.DataFrame({"participant_id": ["P400", "P300", "P200"],
                         "withdrawal_date": ["2026-11-30", "2027-03-01", "2026-01-01"]})


def test_withdrawals_apply_on_or_before_the_freeze_date():
    assert withdrawn_by(_withdrawals(), "2026-12-01") == {"P400", "P200"}
    assert withdrawn_by(_withdrawals(), "2027-03-01") == {"P400", "P300", "P200"}
    assert withdrawn_by(_withdrawals().iloc[0:0], "2026-12-01") == set()


def test_release_keeps_passing_participants_ordered_by_pid():
    rel, counts = release_samples(_qc(), _withdrawals(), "2026-12-01")
    assert rel["participant_id"].tolist() == ["P100", "P300", "P500"]
    assert rel["barcode"].tolist() == ["LB2", "LB1", "LB7"]
    assert counts == {"wells": 7, "participants_genotyped": 5, "participants_passing_qc": 4,
                      "withdrawals_on_or_before_freeze": 2, "withdrawn_after_passing_qc": 1,
                      "participants_released": 3}


def test_release_refuses_two_passing_wells_for_one_participant():
    qc = _qc()
    qc.loc[qc["barcode"] == "LB3", "excluded"] = False
    with pytest.raises(ValueError, match="P100"):
        release_samples(qc, _withdrawals(), "2026-12-01")


def test_sample_file_carries_pid_missingness_and_genetic_sex():
    rel, _ = release_samples(_qc(), _withdrawals(), "2026-12-01")
    assert sample_file(rel).splitlines() == [
        "ID_1 ID_2 missing sex",
        "0 0 0 D",
        "P100 P100 0.010000 1",
        "P300 P300 0.005000 2",
        "P500 P500 0.009000 NA",
    ]


def test_metrics_have_release_columns_and_no_lab_identifiers():
    rel, _ = release_samples(_qc(), _withdrawals(), "2026-12-01")
    m = sample_qc_metrics(rel)
    assert m.columns.tolist() == ["pid", "batch", "call_rate", "autosomal_call_rate", "chrx_f", "genetic_sex",
                                  "heterozygosity_f", "heterozygosity_outlier_3sd"]
    assert m["pid"].tolist() == ["P100", "P300", "P500"]
    assert not m.astype(str).apply(lambda col: col.str.startswith("LB")).any().any()


def test_pvcf_header_has_gt_contig_length_and_pids_only():
    h = pvcf_header("X", 156_040_895, ["P1", "P2"], "r1", "2026-12-01").splitlines()
    assert "##contig=<ID=X,length=156040895,assembly=GRCh38>" in h
    assert [line for line in h if line.startswith("##FORMAT")] == [
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">']
    assert h[-1].split("\t")[8:] == ["FORMAT", "P1", "P2"]
    assert not any("Command" in line for line in h)


def test_variants_are_counted_into_the_region_holding_their_position():
    bed = tile_regions({"20": 30, "X": 10}, 10, "r1")
    pos = pd.DataFrame({"chrom": ["20", "20", "20", "X"], "pos": [1, 10, 11, 10]})
    assert count_variants(bed, pos)["n_variants"].tolist() == [2, 1, 0, 1]
