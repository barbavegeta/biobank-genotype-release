"""Timing benchmark: the next release built both ways (full rebuild, incremental update) for larger cohorts.

A cohort k times the size of the delivery is made from k copies of every delivered well. Copy 1 is the delivery as
it is. Each further copy holds the same genotypes under new identifiers (lab barcodes with a copy suffix, and
pseudonymised IDs drawn at random from the unused ID space), with its wells in a random column order. Released
samples are sorted by ID, as in a real release, so the copies interleave at random and no run of genotypes repeats
along a variant's line, and the compressors find no repeated copies to exploit: each variant is compressed as a
cohort of that size with the same allele frequencies would be. The summary reports bytes per genotype at each size.

Both builds of the next release start from the same scaled delivery (the incremental one through the previous
release, built from it in full), so at every k they must agree: pVCF byte for byte, BGEN genotype for genotype.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

from .bgensubset import bgen_counts, same_genotypes

RELEASES = ("previous", "next")
STEPS = ("pvcf", "bgen", "bgi")


def _sample_ids(header_lines: list[str]) -> list[str]:
    return header_lines[-1].rstrip("\n").split("\t")[9:]


def scale_samples(wells: list[str], releases: dict[str, tuple[list[str], list[str]]], k: int, seed: int,
                  out: Path) -> dict:
    """Write the sample lists for a cohort of k copies of the delivery.

    `releases` maps 'previous' and 'next' to (released wells in release order, pVCF header lines whose #CHROM line
    names the released PIDs in the same order). Writes, per release, barcodes_<r>.txt (wells to select from the
    scaled delivery, in release order), header_<r>.txt, psam_<r>.psam and samples_<r>.sample; per copy j >= 2,
    perm_<j>.txt (the delivered wells in a random order) and rename_<j>.txt (well -> copy's well).
    """
    if k < 1:
        raise ValueError("copies must be at least 1")
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng([seed, k])
    released = {name: (barcodes, _sample_ids(header)) for name, (barcodes, header) in releases.items()}
    taken = {pid for _, pids in released.values() for pid in pids}
    for name, (barcodes, pids) in released.items():
        if len(barcodes) != len(pids):
            raise ValueError(f"{name}: {len(barcodes)} wells but {len(pids)} IDs in the header")
        if set(barcodes) - set(wells):
            raise ValueError(f"{name}: released wells missing from the delivery")

    # new pseudonyms in the release's own form (P + 7 digits), none already in use
    n_new = (k - 1) * len(wells)
    draw = rng.choice(9_000_000, size=n_new + len(taken), replace=False) + 1_000_000
    fresh = [p for p in (f"P{n}" for n in draw) if p not in taken][:n_new]
    new_pid = {}
    for j in range(2, k + 1):
        perm = rng.permutation(len(wells))
        (out / f"perm_{j}.txt").write_text("".join(f"{wells[i]}\n" for i in perm))
        (out / f"rename_{j}.txt").write_text("".join(f"{w} {w}_{j:02d}\n" for w in wells))
        for i, w in enumerate(wells):
            new_pid[(j, w)] = fresh[(j - 2) * len(wells) + i]

    counts = {"copies": k, "delivered_wells": k * len(wells)}
    for name, (barcodes, pids) in released.items():
        rows = list(zip(pids, barcodes))
        rows += [(new_pid[(j, b)], f"{b}_{j:02d}") for j in range(2, k + 1) for b in barcodes]
        rows.sort()
        ids = [p for p, _ in rows]
        (out / f"barcodes_{name}.txt").write_text("".join(f"{b}\n" for _, b in rows))
        header = releases[name][1]
        chrom_line = "\t".join(header[-1].rstrip("\n").split("\t")[:9] + ids) + "\n"
        (out / f"header_{name}.txt").write_text("".join(header[:-1]) + chrom_line)
        (out / f"psam_{name}.psam").write_text("#IID\tSEX\n" + "".join(f"{p}\tNA\n" for p in ids))
        (out / f"samples_{name}.sample").write_text("ID_1 ID_2 missing sex\n0 0 0 D\n" +
                                                    "".join(f"{p} {p} 0 0\n" for p in ids))
        counts[f"released_{name}"] = len(ids)
    (out / "cohort.json").write_text(json.dumps(counts, indent=1) + "\n")
    return counts


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def compare_builds(k: int, full_vcf: Path, full_bgen: Path, incremental_vcf: Path, incremental_bgen: Path) -> dict:
    """One cohort size: the next release's full rebuild against its incremental update."""
    n_var, n_samp = bgen_counts(full_bgen)
    tbi = lambda p: p.with_name(p.name + ".tbi")  # noqa: E731
    return {
        "copies": k,
        "variants": n_var,
        "samples": n_samp,
        "pvcf_bytes": full_vcf.stat().st_size,
        "bgen_bytes": full_bgen.stat().st_size,
        "bgen_bytes_incremental": incremental_bgen.stat().st_size,
        "pvcf_identical": _sha256(full_vcf) == _sha256(incremental_vcf),
        "pvcf_index_identical": _sha256(tbi(full_vcf)) == _sha256(tbi(incremental_vcf)),
        "bgen_identical": _sha256(full_bgen) == _sha256(incremental_bgen),
        "bgen_genotypes_identical": same_genotypes(full_bgen, incremental_bgen),
    }


def _fit(x: np.ndarray, y: np.ndarray) -> dict:
    slope, intercept = np.polyfit(x, y, 1)
    pred = slope * x + intercept
    ss_tot = float(((y - y.mean()) ** 2).sum())
    r2 = 1 - float(((y - pred) ** 2).sum()) / ss_tot if ss_tot > 0 else float("nan")
    return {"s_per_million_genotypes": round(float(slope) * 1e6, 4), "intercept_s": round(float(intercept), 3),
            "r2": round(r2, 4)}


def summarise(times: pd.DataFrame, compares: pd.DataFrame, cohorts: pd.DataFrame, region: str) -> tuple[
        pd.DataFrame, dict]:
    """Per-step timings (median over repeats) and the per-cohort comparison of the next release's two builds."""
    t = times[times["release"] == "next"]
    per_step = (t.groupby(["copies", "path", "step"])["seconds"]
                .agg(repeats="count", median_s="median", min_s="min", max_s="max").reset_index())
    per_step["step"] = pd.Categorical(per_step["step"], STEPS, ordered=True)
    per_step = per_step.sort_values(["copies", "path", "step"]).reset_index(drop=True)
    per_step["step"] = per_step["step"].astype(str)
    totals = per_step.groupby(["copies", "path"])["median_s"].sum().unstack("path")

    c = compares.set_index("copies").join(cohorts.set_index("copies")).sort_index()
    c["genotypes"] = c["samples"] * c["variants"]
    rows = []
    for k, r in c.iterrows():
        row = {"copies": int(k), "delivered_wells": int(r["delivered_wells"]),
               "released_previous": int(r["released_previous"]), "released_next": int(r["samples"]),
               "variants": int(r["variants"]), "genotypes_next": int(r["genotypes"])}
        for path in ("full", "incremental"):
            steps = per_step[(per_step["copies"] == k) & (per_step["path"] == path)].set_index("step")["median_s"]
            row[path] = {f"{s}_s": round(float(steps[s]), 3) for s in STEPS}
            row[path]["total_s"] = round(float(totals.loc[k, path]), 3)
            row[path]["s_per_million_genotypes"] = round(float(totals.loc[k, path]) / r["genotypes"] * 1e6, 4)
        row["incremental_over_full"] = round(float(totals.loc[k, "incremental"] / totals.loc[k, "full"]), 3)
        row["pvcf_bytes_per_genotype"] = round(r["pvcf_bytes"] / r["genotypes"], 4)
        row["bgen_bytes_per_genotype"] = round(r["bgen_bytes"] / r["genotypes"], 4)
        row["identical"] = {"pvcf": bool(r["pvcf_identical"]), "pvcf_index": bool(r["pvcf_index_identical"]),
                            "bgen_bytes": bool(r["bgen_identical"]),
                            "bgen_genotypes": bool(r["bgen_genotypes_identical"])}
        rows.append(row)

    x = c["genotypes"].to_numpy(float)
    summary = {
        "region": region,
        "repeats": int(per_step["repeats"].min()),
        "cohorts": rows,
        "linear_fit": {p: _fit(x, totals.loc[c.index, p].to_numpy(float)) for p in ("full", "incremental")},
        "all_builds_agree": all(r["identical"]["pvcf"] and r["identical"]["bgen_genotypes"] for r in rows),
    }
    return per_step, summary
