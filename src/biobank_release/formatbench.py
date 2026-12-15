"""File-format benchmark: the release's pVCF and BGEN against PLINK 2 PGEN and VCF Zarr.

It runs on the scaling stage's cohorts: the next release's largest autosomal regional file, built for k copies of
the delivery, so the release's own file is the smallest cohort and the larger ones show how each format grows.
BGEN, PGEN and VCF Zarr are each converted from that pVCF.

Three researcher queries, each answered in every format with that format's own tool (bin/format_query.sh):
  region   a window of the regional file, all samples
  samples  every variant, a few samples
  variant  one variant, all samples
Every query returns genotype counts per variant (hom-ref, het, hom-alt, missing), so the tool must decode exactly
the selected genotypes, and the answer is small enough to check. All four formats must give the counts read here
directly from the pVCF, or the benchmark fails.
"""

from __future__ import annotations

import gzip
import json
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

FORMATS = ("pvcf", "bgen", "pgen", "vcz")
FORMAT_NAMES = {"pvcf": "pVCF", "bgen": "BGEN", "pgen": "PGEN", "vcz": "VCF Zarr"}
QUERIES = ("region", "samples", "variant")
OPERATIONS = ("convert",) + QUERIES
COUNTS = ["hom_ref", "het", "hom_alt", "missing"]
TIME_COLUMNS = ["copies", "format", "operation", "run", "wall_s", "cpu_s", "peak_rss_kib"]


def centred_window(span: str, width: int) -> str:
    """CHROM:FROM-TO, `width` bp centred in the 1-based inclusive span CHROM:START-END (clipped to it)."""
    chrom, rng = span.split(":")
    start, end = (int(x) for x in rng.split("-"))
    lo = max(start, (start + end) // 2 - width // 2 + 1)
    hi = min(end, lo + width - 1)
    return f"{chrom}:{lo}-{hi}"


def _in_window(window: str, chrom: str, pos: int) -> bool:
    wchrom, rng = window.split(":")
    lo, hi = (int(x) for x in rng.split("-"))
    return chrom == wchrom and lo <= pos <= hi


def gt_counts(calls: list[str]) -> tuple[int, int, int, int]:
    """Hom-ref, het, hom-alt and missing counts of diploid biallelic GT strings."""
    out = [0, 0, 0, 0]
    for gt, n in Counter(calls).items():
        alleles = gt.replace("|", "/").split("/")
        if len(alleles) != 2:
            raise ValueError(f"not a diploid call: {gt}")
        if "." in alleles:
            out[3] += n
            continue
        if not set(alleles) <= {"0", "1"}:
            raise ValueError(f"not a biallelic call: {gt}")
        out[alleles.count("1")] += n
    return out[0], out[1], out[2], out[3]


def make_tasks(vcf: Path, k: int, span: str, width: int, n_samples: int, seed: int, out: Path) -> dict:
    """Choose the three queries for one cohort and write their expected answers, read directly from the pVCF.

    Writes region.txt (CHROM:FROM-TO), samples.txt (n_samples IDs drawn at random), variant.txt (the file's middle
    variant), expected_<query>.tsv (ID and the four counts) and tasks.json.
    """
    out.mkdir(parents=True, exist_ok=True)
    window = centred_window(span, width)
    rows = {q: [] for q in QUERIES}
    with gzip.open(vcf, "rt") as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            fields = line.rstrip("\n").split("\t")
            if line.startswith("#CHROM"):
                ids = fields[9:]
                rng = np.random.default_rng([seed, k])
                chosen = sorted(rng.choice(ids, size=min(n_samples, len(ids)), replace=False).tolist())
                cols = [ids.index(s) for s in chosen]
                continue
            if fields[8] != "GT":
                raise ValueError(f"{fields[2]}: FORMAT is {fields[8]}, not GT")
            calls = fields[9:]
            every = gt_counts(calls)
            rows["samples"].append((fields[2], *gt_counts([calls[i] for i in cols])))
            rows["variant"].append((fields[2], *every))
            if _in_window(window, fields[0], int(fields[1])):
                rows["region"].append((fields[2], *every))
    if not rows["variant"]:
        raise ValueError(f"{vcf}: no variants")
    middle = rows["variant"][len(rows["variant"]) // 2]
    rows["variant"] = [middle]

    (out / "region.txt").write_text(window + "\n")
    (out / "samples.txt").write_text("".join(f"{s}\n" for s in chosen))
    (out / "variant.txt").write_text(middle[0] + "\n")
    for q in QUERIES:
        pd.DataFrame(rows[q], columns=["id"] + COUNTS).to_csv(out / f"expected_{q}.tsv", sep="\t", index=False)
    tasks = {"copies": k, "samples": len(ids), "variants": len(rows["samples"]), "window": window,
             "window_variants": len(rows["region"]), "selected_samples": len(chosen), "variant": middle[0]}
    (out / "tasks.json").write_text(json.dumps(tasks, indent=1) + "\n")
    return tasks


def read_answer(path: Path, fmt: str, n_samples: int) -> pd.DataFrame:
    """One query's output, in the tool's own form, as ID and the four counts.

    pvcf  bcftools: ID, NS, AC_Het, AC_Hom (n_samples = samples the query selected, for the missing count)
    bgen, pgen  PLINK 2 .gcount
    vcz   bin/vcz_counts.py: ID and the four counts
    """
    if fmt == "pvcf":
        t = pd.read_csv(path, sep="\t", names=["id", "ns", "ac_het", "ac_hom"], dtype={"id": str})
        if (t["ac_hom"] % 2).any():
            raise ValueError(f"{path}: odd AC_Hom (not diploid)")
        d = pd.DataFrame({"id": t["id"], "het": t["ac_het"], "hom_alt": t["ac_hom"] // 2,
                          "missing": n_samples - t["ns"]})
        d["hom_ref"] = t["ns"] - d["het"] - d["hom_alt"]
        return d[["id"] + COUNTS]
    if fmt in ("bgen", "pgen"):
        t = pd.read_csv(path, sep="\t", dtype={"ID": str})
        if (t[["HAP_REF_CT", "HAP_ALT_CTS"]] != 0).any().any():
            raise ValueError(f"{path}: haploid calls")
        return pd.DataFrame({"id": t["ID"], "hom_ref": t["HOM_REF_CT"], "het": t["HET_REF_ALT_CTS"],
                             "hom_alt": t["TWO_ALT_GENO_CTS"], "missing": t["MISSING_CT"]})
    if fmt == "vcz":
        return pd.read_csv(path, sep="\t", names=["id"] + COUNTS, dtype={"id": str})
    raise ValueError(f"unknown format {fmt}")


def check_answers(tasks_dir: Path, answers: dict[tuple[str, str], Path]) -> dict:
    """Every format's answer to every query against the counts read from the pVCF."""
    tasks = json.loads((tasks_dir / "tasks.json").read_text())
    result = {"copies": tasks["copies"], "samples": tasks["samples"], "variants": tasks["variants"],
              "window": tasks["window"], "window_variants": tasks["window_variants"],
              "selected_samples": tasks["selected_samples"], "agree": {}}
    for q in QUERIES:
        expected = pd.read_csv(tasks_dir / f"expected_{q}.tsv", sep="\t", dtype={"id": str})
        n = tasks["selected_samples"] if q == "samples" else tasks["samples"]
        result["agree"][q] = {}
        for fmt in FORMATS:
            got = read_answer(answers[(fmt, q)], fmt, n)
            result["agree"][q][fmt] = bool(len(got) == len(expected) and len(got) > 0
                                           and got.reset_index(drop=True).equals(expected))
    result["all_agree"] = all(v for per_q in result["agree"].values() for v in per_q.values())
    return result


def _fit(x: np.ndarray, y: np.ndarray) -> dict:
    slope, intercept = np.polyfit(x, y, 1)
    pred = slope * x + intercept
    ss_tot = float(((y - y.mean()) ** 2).sum())
    r2 = 1 - float(((y - pred) ** 2).sum()) / ss_tot if ss_tot > 0 else float("nan")
    return {"s_per_million_genotypes": round(float(slope) * 1e6, 4), "intercept_s": round(float(intercept), 3),
            "r2": round(r2, 4)}


def summarise(times: pd.DataFrame, sizes: pd.DataFrame, checks: list[dict], region: str) -> tuple[
        pd.DataFrame, dict]:
    """Per (cohort, format, operation): median wall and CPU seconds over the repeats and the largest peak memory;
    per cohort and format: size on disk; across cohorts: how each cost grows."""
    per_op = (times.groupby(["copies", "format", "operation"])
              .agg(repeats=("run", "count"), median_wall_s=("wall_s", "median"), min_wall_s=("wall_s", "min"),
                   max_wall_s=("wall_s", "max"), median_cpu_s=("cpu_s", "median"),
                   peak_rss_mib=("peak_rss_kib", lambda s: s.max() / 1024))
              .reset_index())
    c = pd.DataFrame(checks).set_index("copies").sort_index()
    c["genotypes"] = c["samples"] * c["variants"]
    per_op = per_op.merge(c[["samples", "genotypes"]], left_on="copies", right_index=True)
    per_op["format"] = pd.Categorical(per_op["format"], FORMATS, ordered=True)
    per_op["operation"] = pd.Categorical(per_op["operation"], OPERATIONS, ordered=True)
    per_op = per_op.sort_values(["copies", "operation", "format"]).reset_index(drop=True)
    per_op[["format", "operation"]] = per_op[["format", "operation"]].astype(str)
    per_op = per_op[["copies", "samples", "genotypes", "format", "operation", "repeats", "median_wall_s",
                     "min_wall_s", "max_wall_s", "median_cpu_s", "peak_rss_mib"]].round(
        {"median_wall_s": 3, "min_wall_s": 3, "max_wall_s": 3, "median_cpu_s": 2, "peak_rss_mib": 1})

    sz = sizes.set_index(["copies", "format"])
    cohorts = []
    for k, r in c.iterrows():
        row = {"copies": int(k), "samples": int(r["samples"]), "variants": int(r["variants"]),
               "genotypes": int(r["genotypes"]), "window_variants": int(r["window_variants"]), "formats": {}}
        for fmt in FORMATS:
            b = int(sz.loc[(k, fmt), "bytes"])
            f = {"bytes": b, "files": int(sz.loc[(k, fmt), "files"]),
                 "bytes_per_genotype": round(b / r["genotypes"], 4)}
            for op in OPERATIONS:
                m = per_op[(per_op["copies"] == k) & (per_op["format"] == fmt) & (per_op["operation"] == op)]
                if len(m):
                    f[op] = {"wall_s": float(m["median_wall_s"].iloc[0]), "cpu_s": float(m["median_cpu_s"].iloc[0]),
                             "peak_rss_mib": float(m["peak_rss_mib"].iloc[0])}
            row["formats"][fmt] = f
        row["all_formats_agree"] = bool(r["all_agree"])
        cohorts.append(row)

    first, last = cohorts[0], cohorts[-1]
    growth = {}
    for fmt in FORMATS:
        growth[fmt] = {"bytes": round(last["formats"][fmt]["bytes"] / first["formats"][fmt]["bytes"], 2)}
        for op in OPERATIONS:
            if op in first["formats"][fmt]:
                growth[fmt][f"{op}_wall"] = round(last["formats"][fmt][op]["wall_s"]
                                                  / first["formats"][fmt][op]["wall_s"], 2)
    x = c["genotypes"].to_numpy(float)
    fits = {}
    for fmt in FORMATS:
        for op in ("convert", "samples"):
            y = per_op[(per_op["format"] == fmt) & (per_op["operation"] == op)].sort_values("copies")
            if len(y) == len(x) and len(x) > 1:
                fits.setdefault(fmt, {})[op] = _fit(x, y["median_wall_s"].to_numpy(float))
    summary = {
        "region": region,
        "window": str(c["window"].iloc[0]),
        "selected_samples": int(c["selected_samples"].iloc[0]),
        "repeats": int(per_op["repeats"].min()),
        "threads": 1,
        "cohorts": cohorts,
        "growth_largest_over_smallest": {"cohort_samples": round(last["samples"] / first["samples"], 2),
                                         **growth},
        "linear_fit": fits,
        "all_formats_agree": all(r["all_formats_agree"] for r in cohorts),
    }
    return per_op, summary
