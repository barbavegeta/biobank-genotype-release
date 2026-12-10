"""Array site list: Illumina HumanOmni2.5 sites (1000 Genomes release, GRCh37) lifted to GRCh38 and matched
to the 1000 Genomes high-coverage panel.

A site is kept when its lifted position lands on the same chromosome and the panel has a biallelic SNV
there with the same allele pair (after complementing for minus-strand chain blocks). `flip` marks sites
where the Omni ALT allele is the GRCh38 reference base, so Omni dosages must be mirrored (2 - d) to
compare with the panel. Every dropped site is counted by reason.
"""

from __future__ import annotations

from collections import Counter
from pathlib import Path

import pandas as pd

COMPLEMENT = str.maketrans("ACGT", "TGCA")
EXPECTED_CHROM = {"20": "chr20", "X": "chrX", "22": "chr22"}
# GRCh38 pseudo-autosomal regions on chrX (1-based, inclusive)
PAR_GRCH38 = [(10_001, 2_781_479), (155_701_383, 156_030_895)]


def in_par(chrom: str, pos: pd.Series) -> pd.Series:
    if chrom != "chrX":
        return pd.Series(False, index=pos.index)
    return pd.concat([(pos >= a) & (pos <= b) for a, b in PAR_GRCH38], axis=1).any(axis=1)


def read_omni_sites(path: Path) -> pd.DataFrame:
    """One row per Omni VCF record; multi-allelic records keep comma-separated ALT and AC lists."""
    cols = ["omni_chrom", "omni_pos", "omni_id", "omni_ref", "omni_alt", "omni_ac", "omni_an"]
    df = pd.read_csv(path, sep="\t", header=None, names=cols,
                     dtype={"omni_chrom": str, "omni_id": str, "omni_alt": str, "omni_ac": str})
    df["idx"] = range(len(df))
    return df


def omni_to_bed(omni: pd.DataFrame) -> str:
    """BED6 on UCSC names (chain files use chr-prefixed contigs); name = row index; strand '+'."""
    lines = [f"chr{c}\t{p - 1}\t{p}\t{i}\t0\t+" for c, p, i in omni[["omni_chrom", "omni_pos", "idx"]].itertuples(index=False)]
    return "\n".join(lines) + "\n"


def read_lifted(path: Path) -> pd.DataFrame:
    cols = ["chrom", "start", "end", "idx", "score", "strand"]
    df = pd.read_csv(path, sep="\t", header=None, names=cols, dtype={"chrom": str})
    df["pos"] = df["end"].astype(int)
    return df[["idx", "chrom", "pos", "strand"]]


def read_panel_sites(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", header=None, names=["chrom", "pos", "ref", "alt"], dtype={"chrom": str})


def match_sites(omni: pd.DataFrame, lifted: pd.DataFrame, panel: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    """Match allele by allele: a multi-allelic Omni record contributes one row per ALT allele, and rows from
    the same record share `multi_group` when more than one of its alleles is kept."""
    reasons: Counter = Counter()
    reasons["omni_records"] = len(omni)
    reasons["omni_multiallelic_records"] = int(omni["omni_alt"].astype(str).str.contains(",").sum())
    lifted = lifted.drop_duplicates("idx", keep=False)  # an interval that maps to several places is ambiguous
    df = omni.merge(lifted, on="idx", how="inner")
    reasons["dropped_records_liftover_failed_or_ambiguous"] = len(omni) - len(df)
    same = df["chrom"] == df["omni_chrom"].map(EXPECTED_CHROM)
    reasons["dropped_records_lifted_to_other_chromosome"] = int((~same).sum())
    df = df[same].copy()

    df["omni_alt"] = df["omni_alt"].astype(str)
    df["n_omni_alts"] = df["omni_alt"].str.count(",") + 1
    df["omni_alt"] = df["omni_alt"].str.split(",")
    df["omni_ac"] = df["omni_ac"].astype(str).str.split(",")
    df = df.explode(["omni_alt", "omni_ac"], ignore_index=True)
    df["omni_ac"] = pd.to_numeric(df["omni_ac"], errors="coerce").fillna(0).astype(int)
    df["rid"] = range(len(df))
    reasons["alleles_after_liftover"] = len(df)

    r, a = df["omni_ref"].str.upper(), df["omni_alt"].str.upper()
    minus = df["strand"] == "-"
    df["a1"] = r.where(~minus, r.str.translate(COMPLEMENT))
    df["a2"] = a.where(~minus, a.str.translate(COMPLEMENT))
    snv = (df["a1"].str.len() == 1) & (df["a2"].str.len() == 1) & df["a2"].isin(list("ACGT"))
    reasons["dropped_not_snv_or_no_alt"] = int((~snv).sum())
    df = df[snv]

    psnv = panel[(panel["ref"].str.len() == 1) & (panel["alt"].str.len() == 1)]
    other = psnv.groupby(["chrom", "pos"])["alt"].agg(lambda s: ",".join(sorted(s))).rename("panel_alts")
    m = df.merge(psnv, on=["chrom", "pos"], how="left")
    m["same"] = (m["ref"] == m["a1"]) & (m["alt"] == m["a2"])
    m["flip"] = (m["ref"] == m["a2"]) & (m["alt"] == m["a1"])
    m["ok"] = m["same"] | m["flip"]
    hit = m[m["ok"]].drop_duplicates("rid")
    multi_flip = (hit["n_omni_alts"] > 1) & hit["flip"]
    reasons["dropped_multiallelic_with_ref_switch"] = int(multi_flip.sum())
    hit = hit[~multi_flip]
    missed = df[~df["rid"].isin(hit["rid"])]
    missed = missed[~missed["rid"].isin(m.loc[m["ok"], "rid"])]
    at_pos = missed.merge(psnv[["chrom", "pos"]].drop_duplicates(), on=["chrom", "pos"], how="left", indicator=True)
    absent = at_pos["_merge"] == "left_only"
    reasons["dropped_absent_from_panel_monomorphic_on_array"] = int((absent & (at_pos["omni_ac"] == 0)).sum())
    reasons["dropped_absent_from_panel_polymorphic_on_array"] = int((absent & (at_pos["omni_ac"] > 0)).sum())
    reasons["dropped_allele_mismatch"] = int((~absent).sum())

    n_before = len(hit)
    hit = hit.drop_duplicates(["chrom", "pos", "ref", "alt"], keep="first")
    reasons["dropped_duplicate_after_liftover"] = n_before - len(hit)
    kept_per_record = hit.groupby("idx")["rid"].transform("count")
    hit = hit.assign(multi_group=[f"m{i}" if k > 1 else "" for i, k in zip(hit["idx"], kept_per_record)])

    hit = hit.merge(other, on=["chrom", "pos"], how="left")
    hit["other_alts"] = [",".join(x for x in alts.split(",") if x != alt)
                         for alts, alt in zip(hit["panel_alts"], hit["alt"])]
    hit["par"] = False
    for chrom in hit["chrom"].unique():
        sel = hit["chrom"] == chrom
        hit.loc[sel, "par"] = in_par(chrom, hit.loc[sel, "pos"]).to_numpy()
    hit["id"] = hit["chrom"].str.removeprefix("chr") + ":" + hit["pos"].astype(str) + ":" + hit["ref"] + ":" + hit["alt"]
    out = hit.sort_values(["chrom", "pos", "alt"])[
        ["chrom", "pos", "ref", "alt", "id", "other_alts", "multi_group", "par", "flip", "strand",
         "omni_chrom", "omni_pos", "omni_id", "omni_ref", "omni_alt", "omni_ac", "omni_an"]].reset_index(drop=True)
    reasons["kept"] = len(out)
    summary = {"counts": dict(reasons),
               "kept_by_chrom": {k: int(v) for k, v in out["chrom"].value_counts().sort_index().items()},
               "kept_ref_switch_vs_grch37": int(out["flip"].sum()),
               "kept_minus_strand_chain": int((out["strand"] == "-").sum()),
               "kept_in_par": int(out["par"].sum()),
               "kept_with_other_panel_alt_at_position": int((out["other_alts"] != "").sum()),
               "kept_multiallelic_records": int(out.loc[out["multi_group"] != "", "multi_group"].nunique()),
               "kept_alleles_in_multiallelic_records": int((out["multi_group"] != "").sum())}
    return out, summary
