import pandas as pd

from biobank_release.releasecompare import compare

DIGEST = "sha256\tn_variants\tn_hom_ref\tn_het\tn_hom_alt\tn_missing\tn_other\n{}\t2\t1\t1\t0\t0\t0\n"


def _build(root, name, shas, bgen_digest="aa"):
    rel, dumps = root / name, root / f"{name}_dumps"
    rel.mkdir()
    dumps.mkdir()
    pd.DataFrame({"path": list(shas), "sha256": list(shas.values())}).to_csv(rel / "manifest.tsv", sep="\t",
                                                                             index=False)
    pd.DataFrame({"#chrom": ["20", "20"], "start": [0, 10], "end": [10, 20], "region": ["p1", "p2"],
                  "n_variants": [2, 0]}).to_csv(rel / "regions.bed", sep="\t", index=False)
    (dumps / "p1.pvcf.digest").write_text(DIGEST.format("cc"))
    (dumps / "p1.bgen.digest").write_text(DIGEST.format(bgen_digest))
    return rel, dumps


SHAS = {"pvcf/p1.vcf.gz": "1", "pvcf/p1.vcf.gz.tbi": "2", "bgen/p1.bgen": "3", "bgen/p1.bgen.bgi": "4",
        "release_notes.md": "5"}


def test_identical_builds(tmp_path):
    full = _build(tmp_path, "full", SHAS)
    incr = _build(tmp_path, "incr", SHAS)
    r = compare(*full, *incr)
    assert (r["files_compared"], r["byte_identical"], r["byte_different"]) == (5, 5, [])
    assert r["genotype_identical"] and r["regions_compared"] == 1


def test_bgen_bytes_differ_but_genotypes_agree(tmp_path):
    full = _build(tmp_path, "full", SHAS)
    incr = _build(tmp_path, "incr", {**SHAS, "bgen/p1.bgen": "9", "bgen/p1.bgen.bgi": "8"})
    r = compare(*full, *incr)
    assert r["byte_different"] == ["bgen/p1.bgen", "bgen/p1.bgen.bgi"]
    assert r["by_file_type"]["bgen"] == {"files": 1, "byte_identical": 0}
    assert r["by_file_type"]["pvcf"] == {"files": 1, "byte_identical": 1}
    assert r["genotype_identical"]


def test_genotype_differences_and_missing_files_are_reported(tmp_path):
    full = _build(tmp_path, "full", SHAS)
    incr = _build(tmp_path, "incr", {k: v for k, v in SHAS.items() if k != "release_notes.md"}, bgen_digest="bb")
    r = compare(*full, *incr)
    assert r["genotype_mismatches"] == ["p1 bgen"]
    assert r["only_in_one_build"] == ["release_notes.md"]
    assert not r["genotype_identical"]
