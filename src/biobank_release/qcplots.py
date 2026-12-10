"""QC figures (static PNG). Colours follow the reference data-viz palette: categorical slots 1-2 only (they
validate for all-pairs use in scatter), neutral greys for context, text in text inks, recessive grid."""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

SERIES_1 = "#257de0"   # blue
SERIES_2 = "#f47230"   # orange
CONTEXT = "#c8c8c8"    # reference cloud / de-emphasised marks
TEXT = "#191919"
TEXT_2 = "#666666"
GRID = "#e6e6e6"
SURFACE = "#ffffff"

plt.rcParams.update({
    "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
    "axes.edgecolor": GRID, "axes.labelcolor": TEXT, "xtick.color": TEXT_2, "ytick.color": TEXT_2,
    "text.color": TEXT, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8,
    "axes.spines.top": False, "axes.spines.right": False, "axes.axisbelow": True, "font.size": 9, "axes.titlesize": 10,
    "axes.titleweight": "bold", "axes.titlelocation": "left", "legend.frameon": False,
})


def _threshold(ax, y=None, x=None, label="", where="right"):
    if y is not None:
        ax.axhline(y, color=TEXT_2, lw=1, ls=(0, (4, 3)), zorder=4)
        xpos = 1.0 if where == "right" else 0.0
        ax.annotate(label, xy=(xpos, y), xycoords=("axes fraction", "data"), xytext=(0, 3),
                    textcoords="offset points", ha=where, va="bottom", color=TEXT_2, fontsize=8)
    if x is not None:
        ax.axvline(x, color=TEXT_2, lw=1, ls=(0, (4, 3)), zorder=4)
        ax.annotate(label, xy=(x, 1.0), xycoords=("data", "axes fraction"), xytext=(3, -3),
                    textcoords="offset points", ha="left", va="top", color=TEXT_2, fontsize=8, rotation=90)


def _save(fig, out: Path):
    fig.tight_layout()
    fig.savefig(out, dpi=160)
    plt.close(fig)


def call_rate_by_plate(df: pd.DataFrame, out: Path):
    plates = sorted(df["plate"].unique())
    fig, ax = plt.subplots(figsize=(8, 3.6))
    rng = np.random.default_rng(0)
    for i, p in enumerate(plates):
        y = df.loc[df["plate"] == p, "call_rate"].to_numpy()
        ax.scatter(i + rng.uniform(-0.25, 0.25, len(y)), y * 100, s=7, color=SERIES_1, alpha=0.7, lw=0)
    _threshold(ax, y=97, label="97% exclusion threshold")
    ax.set_xticks(range(len(plates)), plates, rotation=0)
    ax.set_ylabel("Call rate, all variants (%)")
    ax.set_title("Call rate per well, by plate")
    _save(fig, out)


def sex_check(df: pd.DataFrame, out: Path, female_max: float, male_min: float):
    d = df[df["is_participant"]].copy()
    d["group"] = d["self_reported_sex"].fillna("No questionnaire")
    order = [g for g in ["Female", "Male", "Intersex", "Prefer not to answer", "No questionnaire"] if g in set(d["group"])]
    fig, ax = plt.subplots(figsize=(7, 3.6))
    rng = np.random.default_rng(1)
    for i, g in enumerate(order):
        y = d.loc[d["group"] == g, "x_f"].to_numpy()
        ax.scatter(i + rng.uniform(-0.25, 0.25, len(y)), y, s=7, color=SERIES_1, alpha=0.7, lw=0)
        ax.annotate(f"n={len(y)}", xy=(i, 1.0), xycoords=("data", "axes fraction"), ha="center", va="bottom",
                    color=TEXT_2, fontsize=8)
    _threshold(ax, y=female_max, label=f"F < {female_max}: female", where="left")
    _threshold(ax, y=male_min, label=f"F > {male_min}: male", where="left")
    ax.set_xticks(range(len(order)), order)
    ax.set_ylabel("chrX inbreeding coefficient F")
    ax.set_title("Genetic sex (chrX F) by self-reported sex at birth", pad=14)
    _save(fig, out)


def plate_sex_discordance(plates: pd.DataFrame, out: Path, threshold: float):
    fig, ax = plt.subplots(figsize=(8, 3.2))
    x = np.arange(len(plates))
    ax.bar(x, plates["sex_discordance_fraction"] * 100, width=0.6, color=SERIES_1, zorder=2)
    _threshold(ax, y=threshold * 100, label=f"{threshold:.0%} plate threshold")
    ax.set_xticks(x, plates.index)
    ax.set_ylabel("Sex-discordant samples (%)")
    ax.set_title("Sex discordance per plate (evaluable samples)")
    _save(fig, out)


def concordance_by_plate(plates: pd.DataFrame, out: Path, threshold: float):
    fig, ax = plt.subplots(figsize=(8, 3.4))
    x = np.arange(len(plates))
    ax.plot(x - 0.12, plates["replicate_concordance"] * 100, "o", ms=6, color=SERIES_1, label="Technical replicate pair")
    ax.plot(x + 0.12, plates["control_concordance"] * 100, "s", ms=6, color=SERIES_2, label="NA12878 control vs GIAB")
    _threshold(ax, y=threshold * 100, label=f"{threshold:.0%} threshold")
    ax.set_xticks(x, plates.index)
    ax.set_ylabel("Genotype concordance (%)")
    ax.set_title("Replicate and control concordance per plate", pad=24)
    ax.legend(loc="lower left", bbox_to_anchor=(0, 1.0), ncols=2, borderaxespad=0.2)
    _save(fig, out)


def heterozygosity(df: pd.DataFrame, out: Path):
    d = df.dropna(subset=["het_f"])
    fig, ax = plt.subplots(figsize=(5.5, 3.8))
    ax.scatter(d["call_rate"] * 100, d["het_f"], s=7, color=SERIES_1, alpha=0.7, lw=0)
    m, s = d["het_f"].mean(), d["het_f"].std()
    for k in (-3, 3):
        _threshold(ax, y=m + k * s, label=f"mean {'+' if k > 0 else '−'} 3 SD", where="left")
    ax.set_xlabel("Call rate (%)")
    ax.set_ylabel("Heterozygosity F (chr20, pruned)")
    ax.set_title("Heterozygosity vs call rate (reported, not excluded)")
    _save(fig, out)


def king(kin: pd.DataFrame, out: Path):
    fig, ax = plt.subplots(figsize=(5.5, 3.8))
    ax.scatter(kin["IBS0"], kin["KINSHIP"], s=10, color=SERIES_1, alpha=0.8, lw=0)
    for y, lab in [(0.354, "duplicate / MZ"), (0.177, "1st degree"), (0.0884, "2nd degree"), (0.0442, "3rd degree")]:
        _threshold(ax, y=y, label=lab)
    ax.set_xlabel("Proportion of sites with IBS0")
    ax.set_ylabel("KING kinship")
    ax.set_title("Pairwise relatedness (pairs with kinship > 0.0442)")
    _save(fig, out)


def hwe_qq(hardy: dict[str, pd.Series], out: Path):
    fig, ax = plt.subplots(figsize=(4.6, 4.2))
    top = 0
    for (name, p), color in zip(hardy.items(), [SERIES_1, SERIES_2]):
        p = np.sort(p.dropna().clip(lower=1e-300).to_numpy())
        exp = -np.log10((np.arange(1, len(p) + 1) - 0.5) / len(p))
        obs = -np.log10(p)
        ax.plot(exp, obs, ".", ms=3, color=color, label=f"{name} ({len(p):,} variants)")
        top = max(top, exp.max())
    ax.plot([0, top], [0, top], color=TEXT_2, lw=1)
    ax.set_xlabel("Expected −log10 p")
    ax.set_ylabel("Observed −log10 p")
    ax.set_title("Hardy-Weinberg QQ (reported, not filtered)")
    ax.legend(loc="upper left")
    _save(fig, out)


def pca_panels(ref: pd.DataFrame, study: pd.DataFrame, out: Path):
    """Small multiples, one per super-population: that group highlighted over the grey reference cloud,
    QC-passing participants overlaid (a five-colour scatter would not be distinguishable)."""
    sps = sorted(ref["superpop"].unique())
    fig, axes = plt.subplots(1, len(sps), figsize=(3.0 * len(sps), 3.2), sharex=True, sharey=True)
    for ax, sp in zip(np.atleast_1d(axes), sps):
        ax.scatter(ref["PC1"], ref["PC2"], s=4, color=CONTEXT, lw=0, zorder=1)
        hi = ref[ref["superpop"] == sp]
        ax.scatter(study["PC1"], study["PC2"], s=4, color=SERIES_2, lw=0, alpha=0.6, zorder=2, label="Participants")
        ax.scatter(hi["PC1"], hi["PC2"], s=6, color=SERIES_1, lw=0, zorder=3, label=f"Reference {sp}")
        ax.set_title(sp)
        ax.set_xlabel("PC1")
    np.atleast_1d(axes)[0].set_ylabel("PC2")
    handles, labels = np.atleast_1d(axes)[0].get_legend_handles_labels()
    fig.legend([handles[1], handles[0]], ["Reference super-population (panel title)", "Participants, projected"],
               loc="lower center", ncols=2, bbox_to_anchor=(0.5, -0.02))
    fig.suptitle("Participants projected onto 1000 Genomes reference PCs (chr20)", x=0.01, ha="left",
                 fontweight="bold", fontsize=10)
    fig.tight_layout(rect=(0, 0.06, 1, 1))
    fig.savefig(out, dpi=160)
    plt.close(fig)
