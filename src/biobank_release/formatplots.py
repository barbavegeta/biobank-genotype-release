"""Format benchmark figures (static PNG), in the QC figures' style: categorical slots 1-4 in fixed order (pVCF,
BGEN, PGEN, VCF Zarr; validated for adjacent use in line charts), a marker shape per format as a second cue, and
the numbers in formats_<release>_per_operation.tsv as the table view."""

from __future__ import annotations

from pathlib import Path

import pandas as pd
from matplotlib.ticker import FuncFormatter, LogLocator, NullFormatter

from .formatbench import FORMAT_NAMES, FORMATS
from .qcplots import SERIES_1, SERIES_2, TEXT_2, plt

COLOURS = {"pvcf": SERIES_1, "bgen": SERIES_2, "pgen": "#00b894", "vcz": "#f2a600"}
MARKERS = {"pvcf": "o", "bgen": "s", "pgen": "^", "vcz": "D"}
QUERY_TITLES = {"region": "One region, all samples", "samples": "All variants, a few samples",
                "variant": "One variant, all samples"}


def _lines(ax, d: pd.DataFrame, y: str, formats=FORMATS) -> None:
    for fmt in formats:
        s = d[d["format"] == fmt].sort_values("samples")
        if len(s):
            ax.plot(s["samples"], s[y], color=COLOURS[fmt], lw=2, marker=MARKERS[fmt], ms=6,
                    label=FORMAT_NAMES[fmt], zorder=3)


def _log_seconds(ax) -> None:
    """Log scale with plain-number ticks at 1, 2 and 5 per decade."""
    ax.set_yscale("log")
    ax.yaxis.set_major_locator(LogLocator(base=10, subs=(1, 2, 5)))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax.yaxis.set_minor_formatter(NullFormatter())


def _legend(fig, ax, top: float) -> None:
    """One legend for the figure, in a row above the panels."""
    handles, labels = ax.get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper left", bbox_to_anchor=(0.01, top), ncol=len(labels), fontsize=8.5,
               handlelength=2.6)


def _samples_axis(ax, samples: list[int]) -> None:
    ax.set_xscale("log", base=2)
    ax.set_xticks(samples, [f"{s:,}" for s in samples])
    ax.minorticks_off()
    ax.set_xlabel("Participants in the release")


def size_and_conversion(per_op: pd.DataFrame, sizes: pd.DataFrame, note: str, out: Path) -> None:
    """Bytes per genotype on disk, and the time to convert the pVCF, against cohort size."""
    samples = sorted(per_op["samples"].unique())
    fig, (a, b) = plt.subplots(1, 2, figsize=(9.6, 4.2))
    _lines(a, sizes, "bytes_per_genotype")
    _samples_axis(a, samples)
    a.set_ylim(bottom=0)
    a.set_ylabel("Bytes per genotype (all files)")
    a.set_title("Size on disk", pad=10)
    conv = per_op[per_op["operation"] == "convert"]
    _lines(b, conv, "median_wall_s", formats=("bgen", "pgen", "vcz"))
    _samples_axis(b, samples)
    _log_seconds(b)
    b.set_ylabel("Seconds (median, log scale)")
    b.set_title("Conversion from the release pVCF", pad=10)
    _legend(fig, a, 0.995)
    fig.text(0.01, 0.01, note, fontsize=7.5, color=TEXT_2)
    fig.tight_layout(rect=(0, 0.05, 1, 0.92))
    fig.savefig(out, dpi=160)
    plt.close(fig)


def queries(per_op: pd.DataFrame, note: str, out: Path) -> None:
    """Wall time and peak memory of the three queries against cohort size, one column per query."""
    samples = sorted(per_op["samples"].unique())
    fig, axes = plt.subplots(2, 3, figsize=(11.5, 6.8), sharex=True)
    for j, q in enumerate(("region", "samples", "variant")):
        d = per_op[per_op["operation"] == q]
        top, bottom = axes[0, j], axes[1, j]
        _lines(top, d, "median_wall_s")
        _log_seconds(top)
        top.set_title(QUERY_TITLES[q], pad=10)
        _lines(bottom, d, "peak_rss_mib")
        bottom.set_ylim(bottom=0)
        _samples_axis(bottom, samples)
        top.tick_params(labelbottom=False)
    axes[0, 0].set_ylabel("Seconds (median, log scale)")
    axes[1, 0].set_ylabel("Peak memory (MiB)")
    _legend(fig, axes[0, 0], 0.998)
    fig.text(0.01, 0.01, note, fontsize=7.5, color=TEXT_2)
    fig.tight_layout(rect=(0, 0.035, 1, 0.95))
    fig.savefig(out, dpi=160)
    plt.close(fig)
