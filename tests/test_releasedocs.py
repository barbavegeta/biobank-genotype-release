import hashlib
import sqlite3

import pandas as pd
from release_helpers import stage_release, write_bgen, write_bgi, write_vcf

from biobank_release.release import METRICS_COLUMNS
from biobank_release.releasedocs import (
    assemble,
    data_dictionary,
    normalise_bgi,
    read_bgen_header,
    vcf_samples_and_records,
)


def test_bgen_header_and_sample_ids(tmp_path):
    write_bgen(tmp_path / "a.bgen", 7, ["P1", "P22"], compression=2)
    h = read_bgen_header(tmp_path / "a.bgen")
    assert (h.n_variants, h.n_samples, h.compression, h.layout, h.sample_ids) == (7, 2, "zstd", 2, ["P1", "P22"])


def test_normalised_bgi_is_byte_identical_whatever_the_build_time(tmp_path):
    digests = []
    for k in range(2):
        p = tmp_path / f"{k}.bgi"
        write_bgi(p)
        con = sqlite3.connect(p)
        con.execute("UPDATE Metadata SET last_write_time = ?, index_creation_time = ?", (k, f"2026-12-1{k} 00:00:00"))
        con.commit()
        con.close()
        normalise_bgi(p, "2026-12-01")
        digests.append(hashlib.sha256(p.read_bytes()).hexdigest())
        row = sqlite3.connect(p).execute("SELECT last_write_time, index_creation_time FROM Metadata").fetchone()
        assert row == (0, "2026-12-01 00:00:00")
    assert digests[0] == digests[1]


def test_vcf_samples_and_records(tmp_path):
    write_vcf(tmp_path / "a.vcf.gz", "20", [5, 9, 12], ["P1", "P2"])
    assert vcf_samples_and_records(tmp_path / "a.vcf.gz") == (["P1", "P2"], 3)


def _assemble(tmp_path):
    staged = stage_release(tmp_path)
    out = tmp_path / "r1"
    assemble(out, tmp_path / "regions.tsv", staged, tmp_path / "rel.sample", tmp_path / "metrics.tsv",
             tmp_path / "counts.json", tmp_path / "qc_summary.json", "r1", "2026-12-01", "https://policy.example", 10)
    return out


def test_assembled_release_layout_and_region_index(tmp_path):
    out = _assemble(tmp_path)
    files = sorted(p.relative_to(out).as_posix() for p in out.rglob("*") if p.is_file())
    assert files == sorted([
        "data_dictionary.tsv", "manifest.tsv", "regions.bed", "release_notes.md",
        "samples/array_r1.sample", "samples/sample_qc_metrics.tsv",
        *[f"pvcf/array_r1_{r}.vcf.gz{e}" for r in ("chr20_part01", "chr20_part02", "chrX_part01") for e in ("", ".tbi")],
        *[f"bgen/array_r1_{r}.bgen{e}" for r in ("chr20_part01", "chr20_part02", "chrX_part01") for e in ("", ".bgi")],
    ])
    bed = pd.read_csv(out / "regions.bed", sep="\t", dtype={"#chrom": str})
    assert bed["n_variants"].tolist() == [2, 1, 0, 3]
    assert bed["pvcf"].tolist()[:3] == ["pvcf/array_r1_chr20_part01.vcf.gz", "pvcf/array_r1_chr20_part02.vcf.gz", "."]
    assert bed["bgen"].iloc[2] == "."


def test_manifest_checksums_and_counts(tmp_path):
    out = _assemble(tmp_path)
    m = pd.read_csv(out / "manifest.tsv", sep="\t", dtype={"chrom": str})
    assert "manifest.tsv" not in set(m["path"])
    for row in m.itertuples():
        data = (out / row.path).read_bytes()
        assert row.bytes == len(data) and row.sha256 == hashlib.sha256(data).hexdigest()
    by_path = m.set_index("path")
    assert by_path.loc["pvcf/array_r1_chrX_part01.vcf.gz", ["n_variants", "n_samples"]].tolist() == [3, 3]
    assert by_path.loc["bgen/array_r1_chr20_part02.bgen", ["file_type", "region"]].tolist() == [
        "bgen", "array_r1_chr20_part02"]
    assert by_path.loc["samples/array_r1.sample", "n_samples"] == 3


def test_release_notes_take_their_numbers_from_the_inputs(tmp_path):
    notes = (_assemble(tmp_path) / "release_notes.md").read_text()
    assert "| **Participants released** | **3** |" in notes
    assert "| 20 | 3 | 2 | 3 |" in notes and "| X | 1 | 1 | 3 |" in notes
    assert "including 1 region with no variants, which has no files." in notes
    assert "female F < 0.5, male F > 0.8" in notes
    assert "regions of 1e-05 Mb" in notes


def test_data_dictionary_documents_every_released_file_type(tmp_path):
    out = _assemble(tmp_path)
    dd = data_dictionary("r1", read_bgen_header(out / "bgen/array_r1_chr20_part01.bgen"))
    for kind in ("vcf.gz", "vcf.gz.tbi", "bgen", "bgen.bgi", ".sample", "sample_qc_metrics.tsv", "regions.bed",
                 "manifest.tsv", "release_notes.md", "data_dictionary.tsv"):
        assert dd["file"].str.endswith(kind).any(), kind
    metrics_fields = set(dd.loc[dd["file"].str.endswith("sample_qc_metrics.tsv"), "field"])
    assert metrics_fields == set(METRICS_COLUMNS)
    assert "BGEN v1.2, layout 2, zlib" in set(dd["type"])


def test_assembly_works_when_the_first_region_has_no_variants(tmp_path):
    staged = stage_release(tmp_path)
    regions = pd.read_csv(tmp_path / "regions.tsv", sep="\t", dtype={"chrom": str})
    empty_first = pd.concat([regions[regions["n_variants"] == 0], regions[regions["n_variants"] > 0]])
    empty_first.to_csv(tmp_path / "regions.tsv", sep="\t", index=False)
    out = tmp_path / "r1"
    assemble(out, tmp_path / "regions.tsv", staged, tmp_path / "rel.sample", tmp_path / "metrics.tsv",
             tmp_path / "counts.json", tmp_path / "qc_summary.json", "r1", "2026-12-01", "https://policy.example", 10)
    bed = pd.read_csv(out / "regions.bed", sep="\t", dtype={"#chrom": str})
    assert bed["n_variants"].tolist() == [0, 2, 1, 3]
    assert "BGEN v1.2, layout 2, zlib" in (out / "data_dictionary.tsv").read_text()
