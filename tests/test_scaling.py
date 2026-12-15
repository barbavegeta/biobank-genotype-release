import json

import pandas as pd
import pytest

from biobank_release.scaling import compare_builds, scale_samples, summarise
from test_bgensubset import write_bgen

WELLS = [f"LB{i:08d}" for i in range(12)]
HEADER_TOP = ["##fileformat=VCFv4.2\n", '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n']
CHROM = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT"


def release(barcodes, pids):
    return barcodes, HEADER_TOP + [CHROM + "\t" + "\t".join(pids) + "\n"]


def releases():
    # previous: 8 wells released; next: 6 of them (2 withdrew)
    prev_b = WELLS[:8]
    prev_p = [f"P{1000001 + i}" for i in range(8)]
    return {"previous": release(prev_b, prev_p), "next": release(prev_b[:3] + prev_b[5:], prev_p[:3] + prev_p[5:])}


def read_ids(out, name):
    return (out / f"header_{name}.txt").read_text().splitlines()[-1].split("\t")[9:]


def test_one_copy_is_the_release_itself(tmp_path):
    counts = scale_samples(WELLS, releases(), 1, 7, tmp_path)
    assert counts == {"copies": 1, "delivered_wells": 12, "released_previous": 8, "released_next": 6}
    for name, (barcodes, header) in releases().items():
        assert (tmp_path / f"barcodes_{name}.txt").read_text().split() == barcodes
        assert (tmp_path / f"header_{name}.txt").read_text() == "".join(header)
    assert not list(tmp_path.glob("perm_*"))


def test_copies_get_new_ids_sorted_and_consistent_across_releases(tmp_path):
    scale_samples(WELLS, releases(), 4, 7, tmp_path)
    prev_ids, next_ids = read_ids(tmp_path, "previous"), read_ids(tmp_path, "next")
    assert len(prev_ids) == len(set(prev_ids)) == 32 and len(next_ids) == 24
    assert prev_ids == sorted(prev_ids) and next_ids == sorted(next_ids)
    assert all(len(p) == 8 and p.startswith("P") for p in prev_ids)
    # the next release is the previous one minus the same participants in every copy
    prev = dict(zip((tmp_path / "barcodes_previous.txt").read_text().split(), prev_ids))
    nxt = dict(zip((tmp_path / "barcodes_next.txt").read_text().split(), next_ids))
    assert all(prev[b] == p for b, p in nxt.items())
    assert set(prev) - set(nxt) == {f"{w}{s}" for w in WELLS[3:5] for s in ("", "_02", "_03", "_04")}
    # psam and .sample list the same IDs in the same order
    psam = (tmp_path / "psam_next.psam").read_text().splitlines()
    assert psam[0] == "#IID\tSEX" and [r.split("\t")[0] for r in psam[1:]] == next_ids
    sample = (tmp_path / "samples_next.sample").read_text().splitlines()
    assert sample[:2] == ["ID_1 ID_2 missing sex", "0 0 0 D"] and [r.split()[0] for r in sample[2:]] == next_ids


def test_copies_are_shuffled_renamed_wells(tmp_path):
    scale_samples(WELLS, releases(), 3, 7, tmp_path)
    for j in (2, 3):
        perm = (tmp_path / f"perm_{j}.txt").read_text().split()
        assert sorted(perm) == sorted(WELLS) and perm != WELLS
        rename = [line.split() for line in (tmp_path / f"rename_{j}.txt").read_text().splitlines()]
        assert rename == [[w, f"{w}_{j:02d}"] for w in WELLS]
    assert (tmp_path / "perm_2.txt").read_text() != (tmp_path / "perm_3.txt").read_text()


def test_same_seed_same_cohort(tmp_path):
    scale_samples(WELLS, releases(), 3, 7, tmp_path / "a")
    scale_samples(WELLS, releases(), 3, 7, tmp_path / "b")
    for f in (tmp_path / "a").iterdir():
        assert f.read_bytes() == (tmp_path / "b" / f.name).read_bytes()


def test_released_wells_must_be_delivered(tmp_path):
    with pytest.raises(ValueError, match="missing from the delivery"):
        scale_samples(WELLS[1:], releases(), 2, 7, tmp_path)


def test_compare_builds(tmp_path):
    for build in ("full", "inc"):
        (tmp_path / f"{build}.vcf.gz").write_bytes(b"same text")
        (tmp_path / f"{build}.vcf.gz.tbi").write_bytes(b"same index")
    write_bgen(tmp_path / "full.bgen", ["P1", "P2"], [[0, 1], [2, -1]], level=6)
    write_bgen(tmp_path / "inc.bgen", ["P1", "P2"], [[0, 1], [2, -1]], level=1)
    row = compare_builds(2, tmp_path / "full.vcf.gz", tmp_path / "full.bgen", tmp_path / "inc.vcf.gz",
                         tmp_path / "inc.bgen")
    assert row["variants"] == 2 and row["samples"] == 2 and row["copies"] == 2
    assert row["pvcf_identical"] and row["pvcf_index_identical"] and row["bgen_genotypes_identical"]


def test_summary_medians_totals_and_linear_fit():
    rows = []
    for k in (1, 2, 4):
        for path, per in (("full", 1.0), ("incremental", 0.5)):
            for step, share in (("pvcf", 0.5), ("bgen", 0.4), ("bgi", 0.1)):
                for run, noise in enumerate((0.0, 0.3, -0.1), start=1):   # median is the noise-free value
                    rows.append([k, "next", path, step, run, per * k * share + noise])
        rows.append([k, "previous", "full", "pvcf", 1, 99.0])                 # untimed input build: ignored
    times = pd.DataFrame(rows, columns=["copies", "release", "path", "step", "repeat", "seconds"])
    compares = pd.DataFrame([{"copies": k, "variants": 1000, "samples": 500 * k, "pvcf_bytes": 100000 * k,
                              "bgen_bytes": 300000 * k, "bgen_bytes_incremental": 300000 * k,
                              "pvcf_identical": True, "pvcf_index_identical": True, "bgen_identical": False,
                              "bgen_genotypes_identical": True} for k in (1, 2, 4)])
    cohorts = pd.DataFrame([{"copies": k, "delivered_wells": 700 * k, "released_previous": 520 * k,
                             "released_next": 500 * k} for k in (1, 2, 4)])
    per_step, s = summarise(times, compares, cohorts, "array_r1_chr20_part03")
    assert len(per_step) == 18 and set(per_step["repeats"]) == {3}
    assert s["repeats"] == 3 and s["all_builds_agree"]
    k4 = s["cohorts"][2]
    assert k4["full"]["total_s"] == pytest.approx(4.0) and k4["incremental"]["total_s"] == pytest.approx(2.0)
    assert k4["incremental_over_full"] == pytest.approx(0.5)
    assert k4["pvcf_bytes_per_genotype"] == pytest.approx(0.2) and k4["genotypes_next"] == 2_000_000
    fit = s["linear_fit"]["full"]
    assert fit["s_per_million_genotypes"] == pytest.approx(2.0) and fit["r2"] == pytest.approx(1.0)
    json.dumps(s)   # serialisable
