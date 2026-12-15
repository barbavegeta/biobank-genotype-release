import functools
import gzip
import json
import sqlite3

import numpy as np
import pandas as pd
import pytest

from biobank_release import impute
from biobank_release.impute import (assemble, bgen_dosages, parse_genotypes, parse_hundredths, region_class,
                                    round_to_bits, score_chromosome, summarise_scores, validate, write_bgen)

PIDS = ["P1000001", "P1000002", "P1000003", "P1000004"]
SEX = [1, 2, 1, 2]                                          # males first and third


def lines(*rows):
    return [("\t".join(r) + "\n").encode() for r in rows]


def gz(path, text):
    with gzip.open(path, "wt") as fh:
        fh.write(text)
    return path


def test_parse_hundredths_formats():
    keys, v = parse_hundredths(lines(["a", "0", "2", "0.5", "1.25", "0.01"], ["b", "1", "1.9", "0.07", "0", "2"]))
    assert keys == ["a", "b"]
    assert v.tolist() == [[0, 200, 50, 125, 1], [100, 190, 7, 0, 200]]


def test_parse_hundredths_missing_only_when_allowed():
    assert parse_hundredths(lines(["a", ".", "1"]), missing_ok=True)[1].tolist() == [[-1, 100]]
    with pytest.raises(ValueError, match="unexpected number"):
        parse_hundredths(lines(["a", ".", "1"]))


@pytest.mark.parametrize("tok", ["1e-3", ".5", "0.125", "-1", "nan", "", "1."])
def test_parse_hundredths_rejects_other_formats(tok):
    with pytest.raises(ValueError, match="unexpected number"):
        parse_hundredths(lines(["a", "0", tok]))


def test_parse_hundredths_rejects_ragged_blocks():
    with pytest.raises(ValueError, match="different numbers"):
        parse_hundredths(lines(["a", "0", "1"], ["b", "0"]))


def test_parse_genotypes():
    keys, count, ploidy = parse_genotypes(lines(["v", "0|0", "0|1", "1/0", "1|1", "1", "0", ".", "./.", ".|."]))
    assert keys == ["v"]
    assert np.array_equal(count[0], [0, 1, 1, 2, 1, 0, np.nan, np.nan, np.nan], equal_nan=True)
    assert ploidy[0].tolist() == [2, 2, 2, 2, 1, 1, 1, 2, 2]
    with pytest.raises(ValueError, match="unexpected genotype"):
        parse_genotypes(lines(["v", "0|2"]))


def test_round_to_bits_keeps_sums_and_precision():
    rng = np.random.default_rng(1)
    p = rng.dirichlet([0.3, 0.3, 0.3], size=5000)
    q = round_to_bits(p)
    assert (q.astype(int).sum(axis=1) == 255).all()
    assert np.abs(q / 255 - p).max() <= 1 / 255
    assert round_to_bits(np.array([[1 / 3, 1 / 3, 1 / 3]])).tolist() == [[85, 85, 85]]
    assert round_to_bits(np.array([[1.0, 0.0]])).tolist() == [[255, 0]]


def test_region_class():
    assert region_class("20", 5) == "chr20"
    assert region_class("X", 2_781_479) == "chrX_PAR"
    assert region_class("X", 2_781_480) == "chrX_nonPAR"
    assert region_class("X", 155_701_383) == "chrX_PAR"


def _variant_table(rows):
    head = "id\tchrom\tpos\tref\talt\taf\tdr2\timputed\n"
    return head + "".join("\t".join(map(str, r)) + "\n" for r in rows)


def _x_fixture(tmp_path):
    """Two chrX variants: one in PAR1 (all diploid), one outside (males haploid)."""
    variants = gz(tmp_path / "v.tsv.gz", _variant_table([
        ("X:1000:A:G", "X", 1000, "A", "G", 0.4, 0.9, 1),
        ("X:5000000:C:CT", "X", 5_000_000, "C", "CT", 0.3, 0.8, 1)]))
    # GP per sample: diploid 3 values; haploid (males outside the PARs) '.', as Beagle writes it
    gp = gz(tmp_path / "gp.tsv.gz",
            "X:1000:A:G\t0.1\t0.9\t0\t1\t0\t0\t0\t0.3\t0.7\t0.33\t0.33\t0.33\n"
            "X:5000000:C:CT\t.\t0\t0\t1\t.\t0\t0.5\t0.5\n")
    ds = gz(tmp_path / "imputed_X.ds.tsv.gz", "X:1000:A:G\t0.9\t0\t1.7\t1\nX:5000000:C:CT\t0.8\t2\t0\t1.5\n")
    return variants, gp, ds


def test_write_bgen_roundtrip_with_haploid_males(tmp_path):
    variants, gp, ds = _x_fixture(tmp_path)
    samples = pd.DataFrame({"pid": PIDS, "sex": SEX})
    counts = write_bgen(gp, ds, variants, PIDS, samples, tmp_path / "x.bgen")
    assert counts == {"variants": 2, "samples": 4, "variants_with_haploid_males": 1}
    rows = list(bgen_dosages(tmp_path / "x.bgen"))
    assert [r[0] for r in rows] == [r[1] for r in rows] == ["X:1000:A:G", "X:5000000:C:CT"]
    assert rows[0][3].tolist() == [2, 2, 2, 2]
    assert rows[1][3].tolist() == [1, 2, 1, 2]
    assert np.allclose(rows[0][2], [0.9, 0, 1.7, 1.0], atol=0.01)
    assert np.allclose(rows[1][2], [0.8, 2, 0, 1.5], atol=0.01)


def test_write_bgen_checks_order_and_widths(tmp_path):
    variants, gp, ds = _x_fixture(tmp_path)
    samples = pd.DataFrame({"pid": PIDS, "sex": SEX})
    with pytest.raises(ValueError, match="release order"):
        write_bgen(gp, ds, variants, PIDS[::-1], samples, tmp_path / "x.bgen")
    with pytest.raises(ValueError, match="GP values"):
        write_bgen(gp, ds, variants, PIDS, samples.assign(sex=2), tmp_path / "x.bgen")
    # same field count, but '.' where a female's diploid GP should be
    swapped = gz(tmp_path / "gp_swapped.tsv.gz",
                 gzip.decompress(gp.read_bytes()).decode().replace("CT\t.\t0\t0\t1\t.", "CT\t0\t0\t1\t.\t."))
    with pytest.raises(ValueError, match="missing for a diploid"):
        write_bgen(swapped, ds, variants, PIDS, samples, tmp_path / "x.bgen")


def _score_inputs(tmp_path, dosages):
    """chr20: a genotyped variant, two imputed ones; the truth and reference tables carry extra variants."""
    variants = gz(tmp_path / "v.tsv.gz", _variant_table([
        ("20:100:A:G", "20", 100, "A", "G", 0.5, 1, 0),
        ("20:200:C:T", "20", 200, "C", "T", 0.25, 0.95, 1),
        ("20:300:G:A", "20", 300, "G", "A", 0.375, 0.5, 1)]))
    ds = gz(tmp_path / "ds.tsv.gz", "".join(f"{k}\t" + "\t".join(d) + "\n" for k, d in dosages))
    truth = gz(tmp_path / "t.tsv.gz", "20:100:A:G\t0|1\t1|0\t0|0\t1|1\n20:150:T:C\t0|0\t0|0\t0|0\t0|1\n"
                                      "20:200:C:T\t0|1\t0|0\t0|0\t0|1\n20:300:G:A\t1|1\t0|1\t0|0\t0|1\n")
    ref = gz(tmp_path / "ac.tsv.gz", "20:100:A:G\t50\t100\n20:150:T:C\t1\t100\n20:200:C:T\t3\t100\n"
                                     "20:300:G:A\t3\t1000\n")
    samples = pd.DataFrame({"pid": PIDS, "sex": SEX, "superpop": ["AFR", "EUR", "EUR", "SAS"]})
    return ds, variants, truth, ref, samples


def test_score_chromosome_perfect_imputation(tmp_path):
    ds, variants, truth, ref, samples = _score_inputs(tmp_path, [
        ("20:100:A:G", ["1", "1", "0", "2"]), ("20:200:C:T", ["1", "0", "0", "1"]),
        ("20:300:G:A", ["2", "1", "0", "1"])])
    result, table = score_chromosome("20", ds, variants, truth, ref, samples)
    assert result["counts"] == {"variants_in_output": 3, "genotyped": 1, "imputed_scored": 2}
    assert table["id"].tolist() == ["20:200:C:T", "20:300:G:A"]
    assert table["maf_bin"].tolist() == ["1-5%", "0.1-0.5%"]
    assert np.allclose(table["r2_true"], 1)
    assert table["maf_participants"].tolist() == [0.25, 0.5]
    assert result["group_sizes"]["male"] == 2 and result["group_sizes"]["EUR"] == 2
    all_sums = {(s["class"], s["maf_bin"]): s["by_group"]["all"]["genotypes"] for s in result["sums"]}
    assert all_sums == {("chr20", "1-5%"): 4, ("chr20", "0.1-0.5%"): 4}


def test_score_chromosome_imperfect_and_out_of_step(tmp_path):
    ds, variants, truth, ref, samples = _score_inputs(tmp_path, [
        ("20:100:A:G", ["1", "1", "0", "2"]), ("20:200:C:T", ["0.5", "0.5", "0", "1"]),
        ("20:300:G:A", ["1", "1", "1", "1"])])
    _, table = score_chromosome("20", ds, variants, truth, ref, samples)
    x, y = np.array([1, 0, 0, 1]), np.array([0.5, 0.5, 0, 1])
    assert table["r2_true"].iloc[0] == pytest.approx(np.corrcoef(x, y)[0, 1] ** 2)
    assert np.isnan(table["r2_true"].iloc[1])                  # constant dosage: no r2
    bad = gz(tmp_path / "ds_bad.tsv.gz", "20:100:A:G\t1\t1\t0\t2\n20:300:G:A\t1\t1\t1\t1\n20:200:C:T\t0\t0\t0\t0\n")
    with pytest.raises(ValueError, match="out of step"):
        score_chromosome("20", bad, variants, truth, ref, samples)


def test_score_chromosome_block_ends_within_a_position(tmp_path, monkeypatch):
    """Three imputed variants share position 200 and a dosage block ends between them; the truth table also holds a
    variant at 200 that was not imputed."""
    monkeypatch.setattr(impute, "line_blocks", functools.partial(impute.line_blocks, n=2))
    variants = gz(tmp_path / "v.tsv.gz", _variant_table([
        ("20:100:A:G", "20", 100, "A", "G", 0.5, 1, 0),
        ("20:200:C:T", "20", 200, "C", "T", 0.25, 0.95, 1),
        ("20:200:C:CT", "20", 200, "C", "CT", 0.375, 0.9, 1),
        ("20:200:CT:C", "20", 200, "CT", "C", 0.375, 0.9, 1)]))
    ds = gz(tmp_path / "ds.tsv.gz", "20:100:A:G\t1\t1\t0\t2\n20:200:C:T\t1\t0\t0\t1\n"
                                    "20:200:C:CT\t2\t1\t0\t0\n20:200:CT:C\t0\t2\t1\t0\n")
    truth = gz(tmp_path / "t.tsv.gz", "20:100:A:G\t0|1\t1|0\t0|0\t1|1\n20:200:C:T\t0|1\t0|0\t0|0\t0|1\n"
                                      "20:200:C:CT\t1|1\t0|1\t0|0\t0|0\n20:200:CTT:C\t0|0\t0|0\t0|1\t0|0\n"
                                      "20:200:CT:C\t0|0\t1|1\t0|1\t0|0\n20:300:G:A\t1|1\t0|1\t0|0\t0|1\n")
    ref = gz(tmp_path / "ac.tsv.gz", "20:100:A:G\t50\t100\n20:200:C:T\t3\t100\n20:200:C:CT\t3\t100\n"
                                     "20:200:CTT:C\t1\t100\n20:200:CT:C\t3\t100\n20:300:G:A\t3\t1000\n")
    samples = pd.DataFrame({"pid": PIDS, "sex": SEX, "superpop": ["AFR", "EUR", "EUR", "SAS"]})
    result, table = score_chromosome("20", ds, variants, truth, ref, samples)
    assert result["counts"] == {"variants_in_output": 4, "genotyped": 1, "imputed_scored": 3}
    assert table["id"].tolist() == ["20:200:C:T", "20:200:C:CT", "20:200:CT:C"]
    assert np.allclose(table["r2_true"], 1)


def test_score_chrx_males_on_diploid_scale(tmp_path):
    variants = gz(tmp_path / "v.tsv.gz", _variant_table([("X:5000000:C:T", "X", 5_000_000, "C", "T", 0.5, 0.9, 1)]))
    ds = gz(tmp_path / "ds.tsv.gz", "X:5000000:C:T\t1\t1\t0\t2\n")
    truth = gz(tmp_path / "t.tsv.gz", "X:5000000:C:T\t1\t0|1\t0\t1|1\n")
    ref = gz(tmp_path / "ac.tsv.gz", "X:5000000:C:T\t30\t100\n")
    samples = pd.DataFrame({"pid": PIDS, "sex": SEX, "superpop": ["AFR"] * 4})
    result, table = score_chromosome("X", ds, variants, truth, ref, samples)
    assert table["class"].tolist() == ["chrX_nonPAR"]
    assert table["r2_true"].iloc[0] == pytest.approx(1)
    assert table["maf_participants"].iloc[0] == pytest.approx(1 / 3)  # 4 ALT alleles of 6
    male = result["sums"][0]["by_group"]["male"]
    assert male["sx"] == 2 and male["sy"] == 2                       # haploid 1 counted as 2


def test_summarise_scores_pools_sums(tmp_path):
    def sums(cls, sx, n=2):
        d = {"genotypes": n, "sx": sx, "sy": sx, "sxx": sx, "syy": sx, "sxy": sx}
        return {"class": cls, "maf_bin": ">5%", "variants": 1,
                "by_group": {g: d for g in ["all", "AFR", "AMR", "EAS", "EUR", "SAS", "female", "male"]}}
    for c, entries in {"20": [sums("chr20", 1)], "X": [sums("chrX_PAR", 1), sums("chrX_nonPAR", 1)]}.items():
        (tmp_path / f"s{c}.json").write_text(json.dumps({"chrom": c, "participants": 2, "group_sizes": {},
                                                         "counts": {}, "sums": entries}))
        pd.DataFrame({"class": [e["class"] for e in entries], "maf_bin": ">5%", "dr2": 0.9, "r2_true": 1.0}).to_csv(
            tmp_path / f"v{c}.tsv", sep="\t", index=False)
    s = summarise_scores([tmp_path / "s20.json", tmp_path / "sX.json"], [tmp_path / "v20.tsv", tmp_path / "vX.tsv"])
    agg = pd.DataFrame(s["aggregate_r2"])
    chrx = agg[(agg["class"] == "chrX") & (agg["group"] == "all")].iloc[0]
    assert chrx["variants"] == 2 and chrx["genotypes"] == 4 and chrx["aggregate_r2"] == 1
    assert set(agg["class"]) == {"chr20", "chrX", "chrX_PAR", "chrX_nonPAR"}
    assert {r["class"] for r in s["calibration_by_dr2"]} == {"chr20", "chrX", "chrX_PAR", "chrX_nonPAR"}


def _bgi(path):
    con = sqlite3.connect(path)
    con.execute("CREATE TABLE Metadata (filename TEXT, last_write_time INTEGER, index_creation_time TEXT)")
    con.execute("INSERT INTO Metadata VALUES ('x', 123, 'now')")
    con.commit()
    con.close()


def _imputed_release(tmp_path):
    variants, gp, ds = _x_fixture(tmp_path)
    release = tmp_path / "release"
    (release / "samples").mkdir(parents=True)
    (release / "samples" / "array_r2.sample").write_text(
        "ID_1 ID_2 missing sex\n0 0 0 D\n" + "".join(f"{p} {p} 0 {s}\n" for p, s in zip(PIDS, SEX)))
    staged = tmp_path / "staged"
    staged.mkdir()
    write_bgen(gp, ds, variants, PIDS, pd.DataFrame({"pid": PIDS, "sex": SEX}), staged / "imputed_r2_chrX.bgen")
    _bgi(staged / "imputed_r2_chrX.bgen.bgi")
    (staged / "imputed_X.variants.tsv.gz").write_bytes(variants.read_bytes())
    stats = tmp_path / "X_2_nonPAR.stats.tsv"
    stats.write_text("segment\tvariants\tsamples\tmales_haploid\tmale_het_calls_set_missing\nX_2_nonPAR\t1\t4\t2\t3\n")
    stats20 = tmp_path / "20.stats.tsv"
    stats20.write_text("segment\tvariants\tsamples\tmales_haploid\tmale_het_calls_set_missing\n20\t5\t4\t0\t0\n")
    log = tmp_path / "beagle.log"
    log.write_text("beagle.27Feb25.75f.jar (version 5.5)\n")
    ac = gz(tmp_path / "reference_X.ac.tsv.gz", "X:1000:A:G\t1\t10\nX:5000000:C:CT\t2\t10\n")
    counts = assemble(staged, [stats, stats20], [log], [ac], release, "r2", "2027-03-01", 7, 4, tmp_path / "imputed_r2")
    readback = tmp_path / "readback_X.vcf"
    dose = {r[1]: r[2] for r in bgen_dosages(staged / "imputed_r2_chrX.bgen")}
    # PLINK 2's two forms for haploid males: diploid GT with DS doubled (first male, 0.8), haploid GT (second, 0)
    d = dose["X:5000000:C:CT"]
    calls = [f"0/1:{2 * d[0]:.4f}", f"./.:{d[1]:.4f}", f"0:{d[2]:.4f}", f"./.:{d[3]:.4f}"]
    readback.write_text("##fileformat=VCFv4.3\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
                        + "\t".join(PIDS) + "\nX\t5000000\tX:5000000:C:CT\tC\tCT\t.\t.\t.\tGT:DS\t"
                        + "\t".join(calls) + "\n")
    return tmp_path / "imputed_r2", ds, readback, release, counts


def test_assemble_and_validate(tmp_path):
    imputed, ds, readback, release, counts = _imputed_release(tmp_path)
    assert counts["per_chromosome"]["X"] == {"variants": 2, "genotyped": 0, "imputed": 2,
                                             "imputed_dr2_at_least_0.3": 2, "imputed_dr2_at_least_0.8": 2,
                                             "reference_variants": 2}
    assert counts["male_het_calls_set_missing"] == 3
    con = sqlite3.connect(imputed / "bgen" / "imputed_r2_chrX.bgen.bgi")
    assert con.execute("SELECT last_write_time, index_creation_time FROM Metadata").fetchall() == [
        (0, "2027-03-01 00:00:00")]
    con.close()
    report = validate(imputed, [ds], [readback], release, "r2")
    assert report["passed"], report
    assert report["checks"]["plink2_readback"]["variants"] == 1


def test_validate_catches_dosage_and_readback_differences(tmp_path):
    imputed, ds, readback, release, _ = _imputed_release(tmp_path)
    (tmp_path / "wrong").mkdir()
    wrong = gz(tmp_path / "wrong" / "imputed_X.ds.tsv.gz", "X:1000:A:G\t0.9\t0\t1.7\t1\nX:5000000:C:CT\t0.8\t2\t1\t1.5\n")
    report = validate(imputed, [wrong], [readback], release, "r2")
    assert not report["checks"]["dosages"]["passed"]
    assert "./.:2.0000" in readback.read_text()
    readback.write_text(readback.read_text().replace("./.:2.0000", "./.:1.0000"))
    report = validate(imputed, [ds], [readback], release, "r2")
    assert not report["checks"]["plink2_readback"]["passed"]
    assert report["checks"]["dosages"]["passed"]
