"""Per-well and per-plate metrics for sample QC, computed from the harmonised genotypes.

- autosomal and whole-genome call rate per well
- technical-replicate concordance per plate (both wells of the replicated participant)
- control concordance per plate: the NA12878 well against the GIAB HG001 benchmark, at array sites inside the
  benchmark regions. A site inside the regions with no GIAB record is homozygous reference in the truth; a
  site where GIAB records a different allele at the same position is not compared.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from .genotypes import MISSING, read_gt_dump
from .qc import concordance


def load_dump(sites_tsv: Path, gt: Path, samples: Path) -> tuple[pd.DataFrame, np.ndarray, list[str]]:
    ids = Path(samples).read_text().split()
    sites = pd.read_csv(sites_tsv, sep="\t", header=None, names=["chrom", "pos", "ref", "alt"], dtype={"chrom": str})
    mat = read_gt_dump(gt, len(ids))
    if len(sites) != mat.shape[0]:
        raise ValueError("site list and genotype dump differ in length")
    return sites, mat, ids


def in_regions(chrom: pd.Series, pos: pd.Series, bed: pd.DataFrame) -> np.ndarray:
    """1-based positions inside 0-based half-open BED intervals (intervals sorted, non-overlapping)."""
    out = np.zeros(len(pos), dtype=bool)
    for c, g in bed.groupby("chrom"):
        sel = (chrom == c).to_numpy()
        if not sel.any():
            continue
        starts, ends = g["start"].to_numpy(), g["end"].to_numpy()
        p = pos.to_numpy()[sel] - 1
        i = np.searchsorted(starts, p, side="right") - 1
        ok = (i >= 0) & (p < ends[np.clip(i, 0, None)])
        out[np.where(sel)[0]] = ok
    return out


def read_bed(path: Path, chrom_map: dict[str, str]) -> pd.DataFrame:
    bed = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"], dtype={"chrom": str})
    bed["chrom"] = bed["chrom"].map(lambda c: chrom_map.get(c, c))
    return bed.sort_values(["chrom", "start"]).reset_index(drop=True)


def truth_dosage(sites: pd.DataFrame, giab: pd.DataFrame, in_bench: np.ndarray) -> np.ndarray:
    """GIAB HG001 ALT dosage at each array site; -1 where not comparable (outside benchmark, or GIAB has a
    different allele at the position)."""
    out = np.full(len(sites), MISSING, dtype=np.int8)
    out[in_bench] = 0
    if len(giab):
        g = giab.copy()
        a = g["gt"].str.replace("|", "/", regex=False).str.split("/")
        g["dos"] = [sum(x == "1" for x in al) if all(x in ("0", "1") for x in al) else -9 for al in a]
        key = sites[["chrom", "pos", "ref", "alt"]].reset_index().merge(g, on=["chrom", "pos"], how="inner")
        same = (key["ref"] == key["g_ref"]) & (key["alt"] == key["g_alt"]) & (key["dos"] >= 0)
        idx_same = key.loc[same, "index"].to_numpy()
        out[idx_same] = key.loc[same, "dos"].to_numpy()
        diff = key.loc[~same, "index"].to_numpy()
        diff = np.setdiff1d(diff, idx_same)  # a site with a matching record is comparable even if others exist
        out[diff] = MISSING
    out[~in_bench] = MISSING
    return out


def compute(wells: pd.DataFrame, dumps: list[tuple[pd.DataFrame, np.ndarray, list[str]]], giab: pd.DataFrame,
            bed: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    """`wells`: one row per well (barcode, plate, is_control, technical_replicate, participant_id)."""
    ids = dumps[0][2]
    for _, _, other in dumps[1:]:
        if other != ids:
            raise ValueError("sample order differs between chromosomes")
    sites = pd.concat([d[0] for d in dumps], ignore_index=True)
    mat = np.concatenate([d[1] for d in dumps], axis=0)
    col = {s: i for i, s in enumerate(ids)}
    auto = (~sites["chrom"].isin(["X", "Y", "MT"])).to_numpy()
    called = mat != MISSING

    m = wells[["barcode"]].copy()
    ci = m["barcode"].map(col)
    if ci.isna().any():
        raise ValueError(f"{int(ci.isna().sum())} wells missing from the genotype data")
    ci = ci.astype(int).to_numpy()
    m["call_rate_computed"] = called[:, ci].mean(axis=0)
    m["autosomal_call_rate"] = called[auto][:, ci].mean(axis=0)
    m["n_variants"] = len(sites)

    in_bench = in_regions(sites["chrom"], sites["pos"], bed)
    truth = truth_dosage(sites, giab, in_bench)
    plates = []
    for plate, g in wells.groupby("plate"):
        row = {"plate": plate}
        rep = g[g["technical_replicate"]]
        if len(rep) == 2:
            n, same, c = concordance(mat[:, col[rep["barcode"].iloc[0]]], mat[:, col[rep["barcode"].iloc[1]]])
            row.update(replicate_sites_compared=n, replicate_concordance=c)
        ctrl = g[g["is_control"]]
        if len(ctrl) == 1:
            n, same, c = concordance(mat[:, col[ctrl["barcode"].iloc[0]]], truth)
            row.update(control_sites_compared=n, control_concordance=c)
        plates.append(row)
    summary = {"variants": int(len(sites)), "autosomal_variants": int(auto.sum()),
               "array_sites_in_giab_benchmark": int(in_bench.sum()),
               "array_sites_comparable_to_giab": int((truth != MISSING).sum()),
               "giab_nonref_at_comparable_sites": int((truth > 0).sum())}
    return m, pd.DataFrame(plates).set_index("plate"), summary
