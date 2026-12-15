"""Imputation figures (static PNG), in the QC figures' style: categorical slots 1-2 (chr20, chrX), greys for
reference marks, text in text inks."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from .impute import MAF_LABELS
from .qcplots import SERIES_1, SERIES_2, TEXT_2, _save, plt

SCOPES = [("chr20", "chr20", SERIES_1), ("chrX", "chrX", SERIES_2)]


def accuracy_by_maf(agg: pd.DataFrame, participants: int, out: Path) -> None:
    """Aggregate dosage r2 by reference MAF bin, all participants, chr20 and chrX."""
    fig, ax = plt.subplots(figsize=(6.4, 3.6))
    x = np.arange(len(MAF_LABELS))
    for scope, label, colour in SCOPES:
        d = agg[(agg["class"] == scope) & (agg["group"] == "all")].set_index("maf_bin").reindex(MAF_LABELS)
        if d["aggregate_r2"].isna().all():
            continue
        ax.plot(x, d["aggregate_r2"], color=colour, lw=2, marker="o", ms=5, label=label, zorder=3)
    ax.set_xticks(x, MAF_LABELS)
    ax.set_xlim(-0.3, len(MAF_LABELS) - 0.7)
    ax.set_ylim(0, 1)
    ax.set_xlabel("Minor allele frequency in the reference panel")
    ax.set_ylabel("Aggregate dosage r²")
    ax.set_title("Imputation accuracy by allele frequency")
    ax.text(0, -0.3, f"{participants} participants, imputed variants only, scored against their 1000 Genomes "
            "high-coverage genotypes", transform=ax.transAxes, fontsize=7.5, color=TEXT_2)
    ax.legend(loc="lower right", fontsize=8)
    _save(fig, out)


def calibration(by_dr2: pd.DataFrame, out: Path) -> None:
    """Mean true r2 against mean Beagle DR2, per DR2 bin 0.1 wide, chr20 and chrX."""
    fig, ax = plt.subplots(figsize=(4.6, 4.2))
    ax.plot([0, 1], [0, 1], color=TEXT_2, lw=1, ls=(0, (4, 3)), zorder=2)
    ax.annotate("DR2 = true r²", xy=(0.97, 0.97), xytext=(-4, 6), textcoords="offset points", ha="right",
                color=TEXT_2, fontsize=8, rotation=45, rotation_mode="anchor")
    for scope, label, colour in SCOPES:
        d = by_dr2[by_dr2["class"] == scope]
        if d.empty:
            continue
        ax.plot(d["mean_dr2"], d["mean_r2_true"], color=colour, lw=2, marker="o", ms=5, label=label, zorder=3)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_aspect("equal")
    ax.set_xlabel("Beagle DR2 (mean per bin of 0.1)")
    ax.set_ylabel("True r² (mean per bin)")
    ax.set_title("Beagle DR2 against true r²")
    ax.text(0, -0.2, "Imputed variants polymorphic among the participants", transform=ax.transAxes, fontsize=7.5,
            color=TEXT_2)
    ax.legend(loc="lower right", fontsize=8)
    _save(fig, out)
