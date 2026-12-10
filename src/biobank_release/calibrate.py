"""Measure array genotyping error by comparing real Illumina HumanOmni2.5 calls (1000 Genomes release) with
the 30x WGS phased panel for the samples present in both.

Outputs feed the delivery simulator:
- per-site missing rate and discordance (each array site keeps its own empirical behaviour),
- per-sample call-rate distribution,
- genotype confusion matrices P(array call | WGS genotype) for autosomes, chrX PAR, chrX non-PAR in
  females, and chrX non-PAR in males (WGS haploid, coded as homozygous diploid like an array call).
The WGS panel is treated as truth; its own errors are folded into the measured rates.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

from .genotypes import MISSING, read_gt_dump

CLASSES = ("autosome", "chrX_PAR", "chrX_nonPAR_female", "chrX_nonPAR_male")


def align_rows(target_keys: pd.DataFrame, dump_sites: pd.DataFrame, key_cols: list[str]) -> np.ndarray:
    """Row index into the dump for each target key (first occurrence); raises if any key is missing."""
    dump = dump_sites.reset_index(drop=True).copy()
    dump["_row"] = dump.index
    dump = dump.drop_duplicates(key_cols, keep="first")
    m = target_keys[key_cols].merge(dump, on=key_cols, how="left", validate="many_to_one")
    if m["_row"].isna().any():
        raise ValueError(f"{int(m['_row'].isna().sum())} sites not found in the genotype dump")
    return m["_row"].to_numpy(dtype=np.int64)


def confusion(truth: np.ndarray, call: np.ndarray) -> np.ndarray:
    """4x4 counts: rows WGS genotype 0/1/2/missing, columns array call 0/1/2/missing."""
    t = np.where(truth < 0, 3, truth).astype(np.int64)
    c = np.where(call < 0, 3, call).astype(np.int64)
    return np.bincount((t * 4 + c).ravel(), minlength=16).reshape(4, 4)


def calibrate(sites: pd.DataFrame, omni: np.ndarray, panel: np.ndarray, male: np.ndarray,
              sample_ids: list[str]) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    """`omni` and `panel` are aligned (n_sites, n_samples) dosage matrices; omni already flipped to GRCh38 ALT."""
    is_x = (sites["chrom"] == "chrX").to_numpy()
    par = sites["par"].to_numpy(dtype=bool)
    called = omni != MISSING
    disc = called & (omni != panel)

    site = sites[["id"]].copy()
    site["n_samples"] = omni.shape[1]
    site["n_missing"] = (~called).sum(axis=1)
    site["n_called"] = called.sum(axis=1)
    site["n_discordant"] = disc.sum(axis=1)
    site["missing_rate"] = site["n_missing"] / site["n_samples"]
    site["discordance"] = np.where(site["n_called"] > 0, site["n_discordant"] / site["n_called"].clip(lower=1), np.nan)

    smp = pd.DataFrame({"sample": sample_ids, "male": male})
    smp["call_rate"] = called.mean(axis=0)
    smp["call_rate_autosomal"] = called[~is_x].mean(axis=0)
    smp["discordance"] = disc.sum(axis=0) / called.sum(axis=0)

    conf = {}
    masks = {"autosome": (~is_x, slice(None)), "chrX_PAR": (is_x & par, slice(None)),
             "chrX_nonPAR_female": (is_x & ~par, ~male), "chrX_nonPAR_male": (is_x & ~par, male)}
    for name, (rows, cols) in masks.items():
        cm = confusion(panel[rows][:, cols], omni[rows][:, cols])
        probs = cm[:3, :3] / cm[:3, :3].sum(axis=1, keepdims=True).clip(min=1)
        conf[name] = {"counts_truth_by_call_0_1_2_missing": cm.tolist(),
                      "p_call_given_truth_0_1_2": probs.round(8).tolist(),
                      "discordance": float((cm[:3, :3].sum() - np.trace(cm[:3, :3])) / max(1, cm[:3, :3].sum())),
                      "missing_rate": float(cm[:3, 3].sum() / max(1, cm[:3, :].sum()))}

    q = [0.0, 0.01, 0.05, 0.25, 0.5, 0.75, 0.95, 0.99, 1.0]
    summary = {
        "n_sites": int(len(sites)), "n_samples": int(omni.shape[1]),
        "n_male": int(male.sum()), "n_female": int((~male).sum()),
        "overall_missing_rate": float((~called).mean()),
        "overall_discordance": float(disc.sum() / called.sum()),
        "sample_call_rate_quantiles": dict(zip(map(str, q), np.quantile(smp["call_rate"], q).round(6).tolist())),
        "samples_below_97pct_call_rate": int((smp["call_rate"] < 0.97).sum()),
        "site_missing_rate_quantiles": dict(zip(map(str, q), np.quantile(site["missing_rate"], q).round(6).tolist())),
        "site_discordance_quantiles": dict(zip(map(str, q), np.nanquantile(site["discordance"], q).round(6).tolist())),
        "sites_discordance_over_5pct": int((site["discordance"] > 0.05).sum()),
        "sites_all_missing": int((site["n_called"] == 0).sum()),
        "confusion": conf,
    }
    return site, smp, summary


def merge_structure(sites: pd.DataFrame, omni: np.ndarray, minor_set_max_an: int, major_set_max_an: int,
                    min_missing_for_minor: float = 0.9) -> tuple[np.ndarray, np.ndarray, dict]:
    """Undo the structure left by merging two genotyping sets (1000 Genomes Omni2.5: Broad 2,141 samples and
    Sanger 177 samples, combined with GATK CombineVariants). Sites typed in only one set are 'missing' for
    every sample of the other set, which is not genotyping failure.

    - Sites whose AN fits within the major set but exceeds the minor set (minor_set_max_an < AN <=
      major_set_max_an) are candidates for 'typed in the major set only'; samples missing nearly all of them
      belong to the minor set.
    - Calibration uses major-set samples only; sites the major set never typed are removed from the array.
    Returns (major-set sample mask, typed site mask, summary)."""
    an = sites["omni_an"].to_numpy()
    cand = (an > minor_set_max_an) & (an <= major_set_max_an)
    if cand.any():
        miss_cand = (omni[cand] == MISSING).mean(axis=0)
        minor = miss_cand > min_missing_for_minor
    else:
        minor = np.zeros(omni.shape[1], dtype=bool)
    major = ~minor
    typed = (omni[:, major] != MISSING).mean(axis=1) > 0.01
    info = {"minor_set_max_an": int(minor_set_max_an), "major_set_max_an": int(major_set_max_an),
            "candidate_major_only_sites": int(cand.sum()),
            "samples_in_minor_set_excluded_from_calibration": int(minor.sum()),
            "samples_in_major_set_used": int(major.sum()),
            "sites_not_typed_in_major_set_removed_from_array": int((~typed).sum())}
    return major, typed, info


def run(sites_tsv: Path, omni_sites: Path, omni_gt: Path, omni_samples: Path, panel_sites: Path, panel_gt: Path,
        panel_samples: Path, sex_tsv: Path, out_dir: Path, minor_set_max_an: int = 354,
        major_set_max_an: int = 4282) -> dict:
    sites = pd.read_csv(sites_tsv, sep="\t", dtype={"omni_chrom": str})
    cols4 = ["chrom", "pos", "ref", "alt"]
    o_ids = Path(omni_samples).read_text().split()
    p_ids = Path(panel_samples).read_text().split()
    o_sites = pd.read_csv(omni_sites, sep="\t", header=None, names=["omni_chrom", "omni_pos", "omni_ref", "omni_alt"],
                          dtype={"omni_chrom": str})
    p_sites = pd.read_csv(panel_sites, sep="\t", header=None, names=cols4, dtype={"chrom": str})
    o_mat = read_gt_dump(omni_gt, len(o_ids))[align_rows(sites, o_sites, ["omni_chrom", "omni_pos", "omni_ref", "omni_alt"])]
    p_mat = read_gt_dump(panel_gt, len(p_ids))[align_rows(sites, p_sites, cols4)]
    common = sorted(set(o_ids) & set(p_ids))
    o_mat = o_mat[:, [o_ids.index(s) for s in common]]
    p_mat = p_mat[:, [p_ids.index(s) for s in common]]
    flip = sites["flip"].to_numpy(dtype=bool)
    o_mat[flip] = np.where(o_mat[flip] == MISSING, MISSING, 2 - o_mat[flip])
    sex = pd.read_csv(sex_tsv, sep="\t", dtype=str).set_index("sample")["sex"]
    male = np.array([sex[s] == "1" for s in common])
    major, typed, merge_info = merge_structure(sites, o_mat, minor_set_max_an, major_set_max_an)
    sites = sites[typed].reset_index(drop=True)
    o_mat, p_mat = o_mat[typed][:, major], p_mat[typed][:, major]
    male = male[major]
    common = [c for c, k in zip(common, major) if k]
    site, smp, summary = calibrate(sites, o_mat, p_mat, male, common)
    summary = {"merge_structure": merge_info, **summary}
    out_dir.mkdir(parents=True, exist_ok=True)
    sites.to_csv(out_dir / "array_sites_final.tsv", sep="\t", index=False)
    site.to_csv(out_dir / "site_error_model.tsv", sep="\t", index=False)
    smp.to_csv(out_dir / "calibration_samples.tsv", sep="\t", index=False)
    (out_dir / "error_model.json").write_text(json.dumps(summary, indent=1))
    return summary
