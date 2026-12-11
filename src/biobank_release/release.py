"""Release building blocks: which samples are released, how each chromosome is cut into regional files, and the
sample-level files that ship with the genotypes (Oxford .sample file, sample QC metrics).

Released samples are the participants whose well passed every sample QC rule (the control and the lower-call-rate
replicate member are QC exclusions too), minus participants who withdrew on or before the release's data-freeze
date. Samples are ordered by pseudonymised participant ID (PID), never by plate position, and that order is the
same in every release file.
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd

SEX_CODE = {"Male": "1", "Female": "2"}          # Oxford .sample `sex` column; anything else is NA

METRICS_COLUMNS = {                               # release column <- sample QC column
    "pid": "participant_id",
    "batch": "batch",
    "call_rate": "call_rate_computed",
    "autosomal_call_rate": "autosomal_call_rate",
    "chrx_f": "x_f",
    "genetic_sex": "genetic_sex",
    "heterozygosity_f": "het_f",
    "heterozygosity_outlier_3sd": "het_outlier_3sd",
}


# ----------------------------------------------------------------------------------------------- regions

def chrom_lengths_from_fai(fai: Path, chroms: list[str]) -> dict[str, int]:
    """Lengths of the release chromosomes (`20`, `X`) from a FASTA index that may name them `chr20`, `chrX`."""
    fai_df = pd.read_csv(fai, sep="\t", header=None, usecols=[0, 1], names=["name", "length"], dtype={"name": str})
    lengths = {str(n).removeprefix("chr"): int(length) for n, length in zip(fai_df["name"], fai_df["length"])}
    missing = [c for c in chroms if c not in lengths]
    if missing:
        raise ValueError(f"chromosomes missing from {fai}: {missing}")
    return {c: lengths[c] for c in chroms}


def tile_regions(lengths: dict[str, int], size_bp: int, release_id: str) -> pd.DataFrame:
    """Cut each chromosome into contiguous regions of `size_bp` (the last one shorter), as BED rows.

    BED coordinates: 0-based start, end exclusive, so a region holds the variants with start < POS <= end.
    """
    if size_bp <= 0:
        raise ValueError("region size must be positive")
    rows = []
    for chrom, length in lengths.items():
        n = -(-length // size_bp)
        for k in range(n):
            start, end = k * size_bp, min((k + 1) * size_bp, length)
            rows.append({"chrom": chrom, "start": start, "end": end,
                         "region": f"array_{release_id}_chr{chrom}_part{k + 1:02d}"})
    return pd.DataFrame(rows, columns=["chrom", "start", "end", "region"])


def count_variants(regions: pd.DataFrame, positions: pd.DataFrame) -> pd.DataFrame:
    """Add each region's variant count (columns chrom, pos of the delivered variants). Regions with no variants
    stay in the table with n_variants 0: they keep the chromosome tiled but get no files."""
    counts = []
    for r in regions.itertuples(index=False):
        p = positions.loc[positions["chrom"] == r.chrom, "pos"]
        counts.append(int(((p > r.start) & (p <= r.end)).sum()))
    return regions.assign(n_variants=counts)


def region_string(row: pd.Series) -> str:
    """bcftools/bgenix region for a BED row: 1-based, closed."""
    return f"{row['chrom']}:{row['start'] + 1}-{row['end']}"


def pvcf_header(chrom: str, length: int, pids: list[str], release_id: str, freeze_date: str) -> str:
    """The complete header of a release pVCF: no processing history (it would carry lab file names and run times)."""
    cols = ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", *pids]
    return "\n".join([
        "##fileformat=VCFv4.2",
        '##FILTER=<ID=PASS,Description="All filters passed">',
        "##reference=GRCh38",
        f"##contig=<ID={chrom},length={length},assembly=GRCh38>",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        f"##release={release_id}",
        f"##dataFreeze={freeze_date}",
        "\t".join(cols),
    ]) + "\n"


# ----------------------------------------------------------------------------------------------- samples

def _bool(s: pd.Series) -> pd.Series:
    return s.astype(str).str.lower().isin({"true", "1"})


def withdrawn_by(withdrawals: pd.DataFrame, freeze_date: str) -> set[str]:
    """Participants whose withdrawal date is on or before the data-freeze date (ISO dates)."""
    if withdrawals.empty:
        return set()
    dates = pd.to_datetime(withdrawals["withdrawal_date"], format="%Y-%m-%d")
    return set(withdrawals.loc[dates <= pd.Timestamp(freeze_date), "participant_id"].astype(str))


def release_samples(sample_qc: pd.DataFrame, withdrawals: pd.DataFrame, freeze_date: str
                    ) -> tuple[pd.DataFrame, dict]:
    """The wells released, one per participant, ordered by PID; plus the counts behind that list."""
    qc = sample_qc.copy()
    qc["participant_id"] = qc["participant_id"].astype(str)
    participant = _bool(qc["is_participant"]) & ~_bool(qc["is_control"])
    passing = participant & ~_bool(qc["excluded"])
    gone = withdrawn_by(withdrawals, freeze_date)
    keep = qc[passing & ~qc["participant_id"].isin(gone)].sort_values("participant_id", kind="stable")
    dup = keep["participant_id"].duplicated(keep=False)
    if dup.any():
        raise ValueError(f"participants with more than one passing well: {sorted(set(keep.loc[dup, 'participant_id']))}")
    participants = set(qc.loc[participant, "participant_id"])
    passing_ids = set(qc.loc[passing, "participant_id"])
    counts = {
        "wells": int(len(qc)),
        "participants_genotyped": len(participants),
        "participants_passing_qc": len(passing_ids),
        "withdrawals_on_or_before_freeze": len(gone),
        "withdrawn_after_passing_qc": len(passing_ids & gone),
        "participants_released": int(len(keep)),
    }
    return keep.reset_index(drop=True), counts


def sample_file(released: pd.DataFrame) -> str:
    """Oxford .sample (BGEN companion): PID twice, per-sample missingness and estimated genetic sex."""
    lines = ["ID_1 ID_2 missing sex", "0 0 0 D"]
    for pid, cr, sex in zip(released["participant_id"], released["call_rate_computed"], released["genetic_sex"]):
        lines.append(f"{pid} {pid} {1 - float(cr):.6f} {SEX_CODE.get(sex, 'NA')}")
    return "\n".join(lines) + "\n"


def sample_qc_metrics(released: pd.DataFrame) -> pd.DataFrame:
    """Per-sample QC metrics shipped with the release, in release sample order (PIDs only, no lab identifiers)."""
    out = released[list(METRICS_COLUMNS.values())].rename(columns={v: k for k, v in METRICS_COLUMNS.items()})
    for c in ("call_rate", "autosomal_call_rate", "chrx_f", "heterozygosity_f"):
        out[c] = out[c].astype(float).round(6)
    out["heterozygosity_outlier_3sd"] = _bool(out["heterozygosity_outlier_3sd"])
    return out.reset_index(drop=True)
