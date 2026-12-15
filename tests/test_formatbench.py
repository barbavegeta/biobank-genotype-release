import gzip
import importlib.util
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from biobank_release.formatbench import (COUNTS, TIME_COLUMNS, centred_window, check_answers, gt_counts, make_tasks,
                                         read_answer, summarise)

SAMPLES = [f"P{1000001 + i}" for i in range(6)]
# (pos, GT per sample)
VARIANTS = [
    (100, ["0/0", "0/1", "1/1", "./.", "0/0", "0/0"]),
    (250, ["0/1", "0/1", "0/0", "0/0", "1/1", "0/0"]),
    (300, ["0/0", "0/0", "0/0", "0/0", "0/0", "0/1"]),
    (480, ["1/1", "./.", "0/1", "0/0", "0/0", "1/1"]),
    (900, ["0/0", "0/1", "0/0", "0/1", "0/0", "0/0"]),
]


def write_vcf(path: Path) -> Path:
    lines = ["##fileformat=VCFv4.2\n", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
             + "\t".join(SAMPLES) + "\n"]
    for pos, gts in VARIANTS:
        lines.append(f"20\t{pos}\t20:{pos}:A:G\tA\tG\t.\t.\t.\tGT\t" + "\t".join(gts) + "\n")
    with gzip.open(path, "wt") as fh:
        fh.writelines(lines)
    return path


def counts(gts):
    return list(gt_counts(gts))


def test_centred_window_and_clipping():
    assert centred_window("20:40000001-60000000", 1_000_000) == "20:49500001-50500000"
    assert centred_window("20:1-100", 1_000) == "20:1-100"


def test_gt_counts():
    assert gt_counts(["0/0", "0|1", "1/0", "1/1", "./.", "0/0"]) == (2, 2, 1, 1)
    with pytest.raises(ValueError, match="diploid"):
        gt_counts(["0"])
    with pytest.raises(ValueError, match="biallelic"):
        gt_counts(["0/2"])


def test_make_tasks_writes_queries_and_expected_answers(tmp_path):
    vcf = write_vcf(tmp_path / "r.vcf.gz")
    tasks = make_tasks(vcf, 1, "20:1-1000", 400, 3, 7, tmp_path / "t")
    t = tmp_path / "t"
    assert tasks["window"] == "20:301-700" and tasks["window_variants"] == 1
    assert tasks["variant"] == "20:300:A:G" and tasks["variants"] == 5 and tasks["samples"] == 6
    chosen = (t / "samples.txt").read_text().split()
    assert len(chosen) == 3 and chosen == sorted(chosen) and set(chosen) <= set(SAMPLES)
    region = pd.read_csv(t / "expected_region.tsv", sep="\t")
    assert region["id"].tolist() == ["20:480:A:G"]    # positions 300 and 900 lie outside the window
    assert region.iloc[0][COUNTS].tolist() == counts(VARIANTS[3][1]) == [2, 1, 2, 1]
    few = pd.read_csv(t / "expected_samples.tsv", sep="\t")
    cols = [SAMPLES.index(s) for s in chosen]
    assert few.iloc[0][COUNTS].tolist() == counts([VARIANTS[0][1][i] for i in cols])
    # the same seed and cohort size choose the same samples
    make_tasks(vcf, 1, "20:1-1000", 400, 3, 7, tmp_path / "again")
    assert (tmp_path / "again" / "samples.txt").read_text() == (t / "samples.txt").read_text()


def write_answers(d: Path, rows: list[tuple], n: int, query: str) -> None:
    """Every tool's output form for the same counts."""
    d.mkdir(exist_ok=True)
    with open(d / f"pvcf_{query}.out", "w") as fh:
        for vid, hr, het, ha, miss in rows:
            fh.write(f"{vid}\t{n - miss}\t{het}\t{2 * ha}\n")
    gcount = "#CHROM\tID\tREF\tALT\tHOM_REF_CT\tHET_REF_ALT_CTS\tTWO_ALT_GENO_CTS\tHAP_REF_CT\tHAP_ALT_CTS\tMISSING_CT\n"
    for fmt in ("bgen", "pgen"):
        (d / f"{fmt}_{query}.out").write_text(gcount + "".join(
            f"20\t{vid}\tA\tG\t{hr}\t{het}\t{ha}\t0\t0\t{miss}\n" for vid, hr, het, ha, miss in rows))
    (d / f"vcz_{query}.out").write_text("".join("\t".join(map(str, r)) + "\n" for r in rows))


def test_check_answers_reads_every_tool_form_and_flags_a_difference(tmp_path):
    vcf = write_vcf(tmp_path / "r.vcf.gz")
    make_tasks(vcf, 1, "20:1-1000", 400, 3, 7, tmp_path / "t")
    ans = tmp_path / "answers"
    for q, n in (("region", 6), ("samples", 3), ("variant", 6)):
        expected = pd.read_csv(tmp_path / "t" / f"expected_{q}.tsv", sep="\t")
        write_answers(ans, list(expected.itertuples(index=False)), n, q)
    paths = {(f, q): ans / f"{f}_{q}.out" for f in ("pvcf", "bgen", "pgen", "vcz")
             for q in ("region", "samples", "variant")}
    result = check_answers(tmp_path / "t", paths)
    assert result["all_agree"]

    # one het miscounted in PGEN's region answer
    text = (ans / "pgen_region.out").read_text().splitlines()
    f = text[1].split("\t")
    f[5] = str(int(f[5]) + 1)
    (ans / "pgen_region.out").write_text("\n".join([text[0], "\t".join(f)] + text[2:]) + "\n")
    result = check_answers(tmp_path / "t", paths)
    assert not result["all_agree"] and result["agree"]["region"] == {"pvcf": True, "bgen": True, "pgen": False,
                                                                     "vcz": True}


def test_read_answer_rejects_haploid_and_odd_counts(tmp_path):
    p = tmp_path / "a.out"
    p.write_text("20:1:A:G\t5\t1\t3\n")
    with pytest.raises(ValueError, match="odd"):
        read_answer(p, "pvcf", 5)
    p.write_text("#CHROM\tID\tREF\tALT\tHOM_REF_CT\tHET_REF_ALT_CTS\tTWO_ALT_GENO_CTS\tHAP_REF_CT\tHAP_ALT_CTS\t"
                 "MISSING_CT\n20\t20:1:A:G\tA\tG\t1\t1\t1\t1\t0\t0\n")
    with pytest.raises(ValueError, match="haploid"):
        read_answer(p, "pgen", 4)


def test_summarise_medians_sizes_and_growth():
    rows = []
    for k in (1, 2):
        for fmt in ("pvcf", "bgen", "pgen", "vcz"):
            ops = ("region", "samples", "variant") + (() if fmt == "pvcf" else ("convert",))
            for op in ops:
                for run, wall in enumerate((1.0 * k, 1.2 * k, 5.0 * k), 1):
                    rows.append((k, fmt, op, run, wall, wall, 1024 * k * run))
    times = pd.DataFrame(rows, columns=TIME_COLUMNS)
    sizes = pd.DataFrame([(k, f, 1000 * k, 3) for k in (1, 2) for f in ("pvcf", "bgen", "pgen", "vcz")],
                         columns=["copies", "format", "bytes", "files"])
    checks = [{"copies": k, "samples": 10 * k, "variants": 50, "window": "20:1-10", "window_variants": 5,
               "selected_samples": 3, "all_agree": True} for k in (1, 2)]
    per_op, s = summarise(times, sizes, checks, "20:1-100")
    assert len(per_op) == 2 * (4 * 3 + 3)
    one = s["cohorts"][0]["formats"]["bgen"]
    assert one["convert"] == {"wall_s": 1.2, "cpu_s": 1.2, "peak_rss_mib": 3.0}
    assert one["bytes_per_genotype"] == 2.0 and "convert" not in s["cohorts"][0]["formats"]["pvcf"]
    assert s["growth_largest_over_smallest"]["cohort_samples"] == 2.0
    assert s["growth_largest_over_smallest"]["vcz"] == {"bytes": 2.0, "convert_wall": 2.0, "region_wall": 2.0,
                                                        "samples_wall": 2.0, "variant_wall": 2.0}
    assert s["all_formats_agree"] and s["repeats"] == 3 and s["window"] == "20:1-10"
    assert s["linear_fit"]["pgen"]["convert"]["s_per_million_genotypes"] == pytest.approx(1.2e6 / 500, rel=1e-3)


# bin/vcz_counts.py, on a VCF Zarr store written here in the layout bio2zarr writes
zarr = pytest.importorskip("zarr")
_spec = importlib.util.spec_from_file_location("vcz_counts", Path(__file__).parents[1] / "bin" / "vcz_counts.py")
vcz_counts = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(vcz_counts)

GT = {"0/0": (0, 0), "0/1": (0, 1), "1/1": (1, 1), "./.": (-1, -1)}


def write_store(path: Path) -> Path:
    root = zarr.open_group(path, mode="w", zarr_format=2)
    calls = np.array([[GT[g] for g in gts] for _, gts in VARIANTS], dtype="i1")
    root.create_array("call_genotype", data=calls, chunks=(2, 4, 2))
    root.create_array("variant_position", data=np.array([p for p, _ in VARIANTS], dtype="i4"), chunks=(2,))
    root.create_array("variant_contig", data=np.zeros(len(VARIANTS), dtype="i1"), chunks=(2,))
    for name, values, chunk in (("variant_id", [f"20:{p}:A:G" for p, _ in VARIANTS], 2),
                                ("sample_id", SAMPLES, 4), ("contig_id", ["20"], 1)):
        a = root.create_array(name, shape=(len(values),), chunks=(chunk,), dtype=str)
        a[:] = np.array(values, dtype=object)
    return path


@pytest.mark.parametrize("query,arg,expected", [
    ("region", "20:240-480", [(f"20:{p}:A:G", *gt_counts(g)) for p, g in VARIANTS[1:4]]),
    ("variant", None, [("20:480:A:G", *gt_counts(VARIANTS[3][1]))]),
    ("samples", None, [(f"20:{p}:A:G", *gt_counts([g[1], g[4]])) for p, g in VARIANTS]),
])
def test_vcz_counts_matches_the_vcf(tmp_path, query, arg, expected):
    store = write_store(tmp_path / "r.vcz")
    if query == "variant":
        arg = str(tmp_path / "v.txt")
        Path(arg).write_text("20:480:A:G\n")
    if query == "samples":
        arg = str(tmp_path / "s.txt")
        Path(arg).write_text(f"{SAMPLES[4]}\n{SAMPLES[1]}\n")
    out = tmp_path / "out.tsv"
    vcz_counts.main([str(store), f"--{query}", arg, str(out)])
    got = [tuple([r[0]] + [int(x) for x in r[1:]]) for r in (line.split("\t") for line in out.read_text().splitlines())]
    assert got == expected


def test_vcz_counts_rejects_unknown_samples_and_variants(tmp_path):
    store = write_store(tmp_path / "r.vcz")
    (tmp_path / "s.txt").write_text("P9999999\n")
    with pytest.raises(ValueError, match="not in the store"):
        vcz_counts.main([str(store), "--samples", str(tmp_path / "s.txt"), str(tmp_path / "o")])
    (tmp_path / "v.txt").write_text("20:1:A:G\n")
    with pytest.raises(ValueError, match="0 matches"):
        vcz_counts.main([str(store), "--variant", str(tmp_path / "v.txt"), str(tmp_path / "o")])
    with pytest.raises(ValueError, match="contig"):
        vcz_counts.main([str(store), "--region", "21:1-10", str(tmp_path / "o")])


def test_json_roundtrip_of_tasks(tmp_path):
    make_tasks(write_vcf(tmp_path / "r.vcf.gz"), 2, "20:1-1000", 1000, 10, 7, tmp_path / "t")
    tasks = json.loads((tmp_path / "t" / "tasks.json").read_text())
    assert tasks["selected_samples"] == 6 and tasks["window_variants"] == 5 and tasks["copies"] == 2


def test_formats_summary_command_writes_tables_and_figures(tmp_path):
    from biobank_release.cli import main

    times, sizes, checks = [], [], []
    for k in (1, 2):
        t = tmp_path / f"times_x{k}.tsv"
        t.write_text("".join(f"{k}\t{f}\t{op}\t{run}\t{0.1 * k * run:.3f}\t{0.1 * k:.2f}\t{2048 * k}\n"
                             for f in ("pvcf", "bgen", "pgen", "vcz")
                             for op in ("region", "samples", "variant") + (() if f == "pvcf" else ("convert",))
                             for run in (1, 2, 3)))
        s = tmp_path / f"size_x{k}.tsv"
        s.write_text("".join(f"{k}\t{f}\t{1000 * k}\t2\n" for f in ("pvcf", "bgen", "pgen", "vcz")))
        c = tmp_path / f"check_x{k}.json"
        c.write_text(json.dumps({"copies": k, "samples": 10 * k, "variants": 50, "window": "20:1-10",
                                 "window_variants": 5, "selected_samples": 3, "all_agree": True}))
        times.append(str(t)), sizes.append(str(s)), checks.append(str(c))
    out = tmp_path / "out"
    main(["formats-summary", "--times", *times, "--sizes", *sizes, "--checks", *checks, "--region", "20:1-100",
          "--release-id", "r2", "--out-dir", str(out)])
    assert sorted(p.name for p in out.iterdir()) == ["formats_queries_r2.png", "formats_r2.json",
                                                     "formats_r2_per_operation.tsv", "formats_size_r2.png"]
    assert json.loads((out / "formats_r2.json").read_text())["all_formats_agree"]
