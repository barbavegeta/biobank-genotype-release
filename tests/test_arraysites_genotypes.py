import numpy as np
import pandas as pd
import pytest

from biobank_release.arraysites import match_sites, omni_to_bed
from biobank_release.genotypes import gt_strings, parse_gt_dump


def test_parse_gt_dump_dosages_and_missing():
    data = b"0/00|11/1./.\n1|0./.0/11/1\n"
    d = parse_gt_dump(data, n_samples=4)
    assert d.tolist() == [[0, 1, 2, -1], [1, -1, 1, 2]]


def test_parse_gt_dump_rejects_haploid_or_multiallelic():
    with pytest.raises(ValueError):
        parse_gt_dump(b"0\n", 1)
    with pytest.raises(ValueError):
        parse_gt_dump(b"0/2\n", 1)


def test_gt_strings_roundtrip():
    d = np.array([[0, 1], [2, -1]], dtype=np.int8)
    assert gt_strings(d).tolist() == [["0/0", "0/1"], ["1/1", "./."]]
    assert parse_gt_dump(("".join(gt_strings(d)[0]) + "\n" + "".join(gt_strings(d)[1]) + "\n").encode(), 2).tolist() == d.tolist()


def _omni(rows):
    df = pd.DataFrame(rows, columns=["omni_chrom", "omni_pos", "omni_id", "omni_ref", "omni_alt", "omni_ac", "omni_an"])
    df["idx"] = range(len(df))
    return df


def test_match_sites_rules():
    omni = _omni([
        ("20", 100, "s_same", "A", "G", 5, 100),      # plain match
        ("20", 200, "s_flip", "C", "T", 5, 100),      # GRCh38 REF is the Omni ALT
        ("20", 300, "s_minus", "A", "C", 5, 100),     # minus-strand chain block: complement A/C -> T/G
        ("20", 400, "s_absent_mono", "A", "G", 0, 100),
        ("20", 500, "s_absent_poly", "A", "G", 3, 100),
        ("20", 600, "s_mismatch", "A", "G", 3, 100),
        ("20", 700, "s_otherchrom", "A", "G", 3, 100),
        ("X", 800, "s_par", "G", "A", 3, 100),
        ("20", 900, "s_triallelic", "A", "G", 3, 100),
        ("20", 1000, "s_multi", "A", "G,C", "5,2", 100),   # multi-allelic array record: both ALTs in the panel
    ])
    lifted = pd.DataFrame({
        "idx": range(10),
        "chrom": ["chr20", "chr20", "chr20", "chr20", "chr20", "chr20", "chr5", "chrX", "chr20", "chr20"],
        "pos": [1100, 1200, 1300, 1400, 1500, 1600, 1700, 50_000, 1900, 2000],
        "strand": ["+", "+", "-", "+", "+", "+", "+", "+", "+", "+"],
    })
    panel = pd.DataFrame({
        "chrom": ["chr20", "chr20", "chr20", "chr20", "chr20", "chrX", "chr20", "chr20", "chr20", "chr20"],
        "pos": [1100, 1200, 1300, 1600, 1600, 50_000, 1900, 1900, 2000, 2000],
        "ref": ["A", "T", "T", "A", "AT", "G", "A", "A", "A", "A"],
        "alt": ["G", "C", "G", "C", "A", "A", "G", "T", "C", "G"],
    })
    sites, summary = match_sites(omni, lifted, panel)
    multi = sites[sites["omni_id"] == "s_multi"]
    assert sorted(multi["alt"]) == ["C", "G"] and multi["multi_group"].nunique() == 1 and (multi["multi_group"] != "").all()
    assert multi.set_index("alt").loc["C", "omni_ac"] == 2
    kept = sites[sites["omni_id"] != "s_multi"].set_index("omni_id")
    assert set(kept.index) == {"s_same", "s_flip", "s_minus", "s_par", "s_triallelic"}
    assert (kept["multi_group"] == "").all()
    assert not kept.loc["s_same", "flip"] and kept.loc["s_flip", "flip"]
    assert (kept.loc["s_minus", ["ref", "alt"]] == ["T", "G"]).all()
    assert kept.loc["s_par", "par"] and kept.loc["s_par", "id"] == "X:50000:G:A"
    assert kept.loc["s_triallelic", "other_alts"] == "T"
    c = summary["counts"]
    assert c["dropped_absent_from_panel_monomorphic_on_array"] == 1
    assert c["dropped_absent_from_panel_polymorphic_on_array"] == 1
    assert c["dropped_allele_mismatch"] == 1
    assert c["dropped_records_lifted_to_other_chromosome"] == 1
    assert c["omni_multiallelic_records"] == 1
    assert c["kept"] == 7
    assert summary["kept_multiallelic_records"] == 1


def test_omni_to_bed_is_zero_based():
    bed = omni_to_bed(_omni([("20", 100, "x", "A", "G", 1, 2)]))
    assert bed == "chr20\t99\t100\t0\t0\t+\n"
