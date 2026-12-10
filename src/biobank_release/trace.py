"""Summarise a Nextflow trace file into runtime and peak memory per process and per pipeline stage."""

from __future__ import annotations

import re
from pathlib import Path

import pandas as pd

_UNITS_S = {"ms": 1e-3, "s": 1.0, "m": 60.0, "h": 3600.0, "d": 86400.0}
_UNITS_B = {"B": 1, "KB": 1024, "MB": 1024 ** 2, "GB": 1024 ** 3, "TB": 1024 ** 4}


def parse_duration(text: str) -> float:
    """'1h 2m 3s' / '345ms' / '-' -> seconds."""
    if not isinstance(text, str) or text in ("-", ""):
        return float("nan")
    return sum(float(v) * _UNITS_S[u] for v, u in re.findall(r"([\d.]+)\s*(ms|s|m|h|d)\b", text))


def parse_bytes(text: str) -> float:
    if not isinstance(text, str) or text in ("-", ""):
        return float("nan")
    m = re.fullmatch(r"([\d.]+)\s*([KMGT]?B)", text.strip())
    return float(m.group(1)) * _UNITS_B[m.group(2)] if m else float("nan")


def summarise(trace: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    t = pd.read_csv(trace, sep="\t")
    t = t[t["status"].isin(["COMPLETED", "CACHED"])].copy()
    t["realtime_s"] = t["realtime"].map(parse_duration)
    t["duration_s"] = t["duration"].map(parse_duration) if "duration" in t else t["realtime_s"]
    t["peak_rss_bytes"] = t["peak_rss"].map(parse_bytes)
    t["stage"] = t["process"].str.split(":").str[0]
    t["step"] = t["process"].str.split(":").str[-1]
    per_process = (t.groupby(["stage", "step"], sort=False)
                   .agg(tasks=("task_id", "count"), cached=("status", lambda s: int((s == "CACHED").sum())),
                        total_realtime_s=("realtime_s", "sum"), total_wall_s=("duration_s", "sum"),
                        longest_task_wall_s=("duration_s", "max"),
                        peak_rss_gb=("peak_rss_bytes", lambda s: s.max() / 1024 ** 3))
                   .reset_index())
    per_stage = (per_process.groupby("stage", sort=False)
                 .agg(tasks=("tasks", "sum"), total_realtime_s=("total_realtime_s", "sum"),
                      total_task_wall_s=("total_wall_s", "sum"),
                      peak_rss_gb=("peak_rss_gb", "max"))
                 .reset_index())
    return per_process.round(3), per_stage.round(3)
