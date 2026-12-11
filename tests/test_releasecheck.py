import gzip

import pandas as pd
import pytest
from release_helpers import POSITIONS, REGIONS, stage_release

from biobank_release.releasecheck import validate
from biobank_release.releasedocs import assemble

LENGTHS = {"20": 25, "X": 8}
DIGEST = ("sha256\tn_variants\tn_hom_ref\tn_het\tn_hom_alt\tn_missing\tn_other\n"
          "{sha}\t{n}\t0\t{het}\t0\t0\t0\n")


@pytest.fixture
def world(tmp_path):
    """An assembled release of P1-P3 plus the dumps, QC table and inputs its validation reads."""
    staged = stage_release(tmp_path)
    rel = tmp_path / "r1"
    assemble(rel, tmp_path / "regions.tsv", staged, tmp_path / "rel.sample", tmp_path / "metrics.tsv",
             tmp_path / "counts.json", tmp_path / "qc_summary.json", "r1", "2026-12-01", "https://policy.example", 10)
    dumps = tmp_path / "dumps"
    dumps.mkdir()
    for r in REGIONS[REGIONS["n_variants"] > 0].itertuples():
        pos = POSITIONS[r.region]
        for kind in ("pvcf", "bgen", "source"):
            (dumps / f"{r.region}.{kind}.digest").write_text(DIGEST.format(sha="ab" * 32, n=len(pos), het=3 * len(pos)))
        (dumps / f"{r.region}.pvcf.sites.tsv").write_text("".join(f"{r.chrom}\t{p}\t{r.chrom}:{p}:A:G\tA\tG\n"
                                                                  for p in pos))
        for kind in ("pvcf", "bgen"):
            (dumps / f"{r.region}.{kind}.samples.txt").write_text("P1\nP2\nP3\n")
        (dumps / f"{r.region}.pvcf.columns.txt").write_text(".\tPASS\t.\n")
        (dumps / f"{r.region}.pvcf.header.txt").write_text(
            f"##fileformat=VCFv4.2\n##contig=<ID={r.chrom},length={LENGTHS[r.chrom]},assembly=GRCh38>\n"
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n")
    (tmp_path / "source_counts.tsv").write_text("20\t3\nX\t3\n")
    (tmp_path / "ref.fa.fai").write_text("chr20\t25\t0\t60\t61\nchrX\t8\t0\t60\t61\n")
    qc = pd.DataFrame({"barcode": ["LB1", "LB2", "LB3", "LB4", "LB5"],
                       "participant_id": ["P1", "P2", "P3", "P4", "NA12878"],
                       "is_participant": [True, True, True, True, False],
                       "is_control": [False, False, False, False, True],
                       "excluded": [False, False, False, True, True]})
    qc.to_csv(tmp_path / "sample_qc.tsv", sep="\t", index=False)
    pd.DataFrame({"participant_id": ["P2"], "withdrawal_date": ["2027-03-01"]}).to_csv(
        tmp_path / "withdrawals.tsv", sep="\t", index=False)

    def run(freeze="2026-12-01"):
        return validate(rel, dumps, tmp_path / "source_counts.tsv", tmp_path / "sample_qc.tsv",
                        tmp_path / "withdrawals.tsv", freeze, tmp_path / "ref.fa.fai", ["20", "X"], "r1")

    return {"rel": rel, "dumps": dumps, "tmp": tmp_path, "run": run}


def _failed(report):
    return {name for name, c in report["checks"].items() if not c["passed"]}


def test_a_consistent_release_passes_every_check(world):
    report = world["run"]()
    assert report["passed"], report
    assert report["checks"]["genotypes"]["variants"] == 6
    assert report["checks"]["samples"]["sample_lists_compared"] == 3 + 3 * 3


def test_bgen_genotypes_differing_from_pvcf_fail(world):
    (world["dumps"] / "array_r1_chrX_part01.bgen.digest").write_text(DIGEST.format(sha="cd" * 32, n=3, het=9))
    assert _failed(world["run"]()) == {"genotypes"}


def test_release_differing_from_the_qcd_delivery_fails(world):
    (world["dumps"] / "array_r1_chr20_part02.source.digest").write_text(DIGEST.format(sha="ef" * 32, n=1, het=3))
    assert _failed(world["run"]()) == {"genotypes"}


def test_a_file_changed_after_the_manifest_fails(world):
    with open(world["rel"] / "bgen" / "array_r1_chr20_part01.bgen.bgi", "ab") as fh:
        fh.write(b"\0")
    assert _failed(world["run"]()) == {"files"}


def test_a_file_missing_from_the_manifest_fails(world):
    (world["rel"] / "extra.txt").write_text("x")
    assert _failed(world["run"]()) == {"files"}


def test_sample_order_differing_between_files_fails(world):
    (world["dumps"] / "array_r1_chr20_part02.pvcf.samples.txt").write_text("P2\nP1\nP3\n")
    assert _failed(world["run"]()) == {"samples"}


def test_a_withdrawn_participant_in_the_release_fails(world):
    report = world["run"](freeze="2027-03-01")
    assert _failed(report) == {"eligibility"}
    assert report["checks"]["eligibility"]["failures"] == ["released after withdrawing: P2"]


def test_an_excluded_participant_in_the_release_fails_and_a_missing_one_too(world):
    qc = pd.read_csv(world["tmp"] / "sample_qc.tsv", sep="\t")
    qc.loc[qc["participant_id"] == "P3", "excluded"] = True
    qc.loc[qc["participant_id"] == "P4", "excluded"] = False
    qc.to_csv(world["tmp"] / "sample_qc.tsv", sep="\t", index=False)
    assert world["run"]()["checks"]["eligibility"]["failures"] == [
        "released but no well passed QC: P3", "passed QC, not withdrawn, but not released: P4"]


def test_bad_or_duplicate_variant_ids_fail(world):
    (world["dumps"] / "array_r1_chrX_part01.pvcf.sites.tsv").write_text(
        "X\t3\tX:3:A:G\tA\tG\nX\t4\tX:3:A:G\tA\tG\nX\t8\tX:8:A:G\tA\tG\n")
    failures = world["run"]()["checks"]["variants"]["failures"]
    assert failures == ["ID is not CHR:POS:REF:ALT: X:3:A:G", "duplicate variant ID: X:3:A:G"]


def test_a_variant_outside_its_region_or_a_lost_variant_fails(world):
    (world["dumps"] / "array_r1_chr20_part01.pvcf.sites.tsv").write_text(
        "20\t2\t20:2:A:G\tA\tG\n20\t11\t20:11:A:G\tA\tG\n")
    (world["tmp"] / "source_counts.tsv").write_text("20\t4\nX\t3\n")
    failures = world["run"]()["checks"]["regions"]["failures"]
    assert "array_r1_chr20_part01: variant outside the region: 20:11:A:G" in failures
    assert "20: 3 variants released, QC'd delivery has 4" in failures


def test_regions_that_do_not_reach_the_chromosome_end_fail(world):
    (world["tmp"] / "ref.fa.fai").write_text("chr20\t26\t0\t60\t61\nchrX\t8\t0\t60\t61\n")
    failures = world["run"]()["checks"]["regions"]["failures"]
    assert failures == ["20: regions span 0-25, chromosome is 0-26"]


def test_an_empty_region_with_files_fails(world):
    (world["rel"] / "pvcf" / "array_r1_chr20_part03.vcf.gz").write_bytes(b"")
    failures = world["run"]()["checks"]["regions"]["failures"]
    assert failures == ["array_r1_chr20_part03: empty region with files"]


def test_extra_format_fields_fail(world):
    h = world["dumps"] / "array_r1_chrX_part01.pvcf.header.txt"
    h.write_text(h.read_text() + "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n")
    assert _failed(world["run"]()) == {"formats"}


def test_info_fields_in_records_fail(world):
    (world["dumps"] / "array_r1_chr20_part01.pvcf.columns.txt").write_text(".\tPASS\t.\n.\tPASS\tAC=3;AN=6\n")
    failures = world["run"]()["checks"]["formats"]["failures"]
    assert len(failures) == 1 and failures[0].startswith("array_r1_chr20_part01: QUAL/FILTER/INFO values other than")


def test_a_lab_barcode_or_1000_genomes_id_anywhere_in_the_release_fails(world):
    vcf = world["rel"] / "pvcf" / "array_r1_chr20_part01.vcf.gz"
    with gzip.open(vcf, "rt") as fh:
        text = fh.read()
    with gzip.open(vcf, "wt") as fh:
        fh.write("##note=sample LB2 from HG00096\n" + text)
    report = world["run"]()
    assert report["checks"]["privacy"]["failures"] == ["pvcf/array_r1_chr20_part01.vcf.gz: LB2",
                                                       "pvcf/array_r1_chr20_part01.vcf.gz: HG00096"]
    assert _failed(report) == {"privacy", "files"}
