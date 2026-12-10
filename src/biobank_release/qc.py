"""Sample QC under the documented genotype release policy.

Each exclusion rule is a separate function returning a boolean per sample (or per plate). The inputs are
the lab's per-plate QC reports, the biobank's plating record and questionnaire, genetic sex and genotype
concordance computed from the delivered data. Nothing here reads the simulation's ground truth.

Policy text (quoted in the README) is implemented literally:
- call rate (all variants) < 97%
- self-reported sex at birth missing (no questionnaire, or 'Prefer not to answer')
- self-reported sex discordant with genetic sex; 'Intersex' is never discordant; genetic 'Unknown' is
  quarantined unless the participant reported 'Intersex'; genetic sex is 'Unknown' when the autosomal call
  rate is < 97%
- TGA control probe value outside the accepted range
- plate: technical-replicate concordance < 99% AND control-vs-WGS concordance < 99%
- plate: > 4% of samples sex-discordant, among samples with non-missing self-reported sex and genetic sex
  not 'Unknown'
- plate: >= 90 of 96 samples excluded by the call rate, TGA or sex discordance checks
- the 1000 Genomes control sample
- the replicate with the lower call rate (or, on a tie, the one closer to the plate edge)
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd

from .genotypes import MISSING

MISSING_SEX = {"Prefer not to answer"}


@dataclass(frozen=True)
class Thresholds:
    call_rate: float = 0.97
    autosomal_call_rate_for_sex: float = 0.97
    replicate_concordance: float = 0.99
    control_concordance: float = 0.99
    plate_sex_discordance: float = 0.04
    plate_failure_n: int = 90
    female_max_f: float = 0.5      # gap between female and male chrX F clusters (pooled-ancestry F shifts women up)
    male_min_f: float = 0.8        # PLINK --check-sex default
    tga_range: tuple[float, float] = (0.7, 1.3)


# ----------------------------------------------------------------------------------------------- per sample

def rule_call_rate(call_rate: pd.Series, t: Thresholds) -> pd.Series:
    return call_rate < t.call_rate


def genetic_sex(x_f: pd.Series, autosomal_call_rate: pd.Series, t: Thresholds) -> pd.Series:
    """'Female' (F < female_max_f), 'Male' (F > male_min_f), else 'Unknown'; 'Unknown' whenever autosomal call rate < 97%."""
    sex = pd.Series("Unknown", index=x_f.index, dtype=object)
    sex[x_f < t.female_max_f] = "Female"
    sex[x_f > t.male_min_f] = "Male"
    sex[(autosomal_call_rate < t.autosomal_call_rate_for_sex) | x_f.isna()] = "Unknown"
    return sex


def self_reported_missing(self_reported: pd.Series) -> pd.Series:
    return self_reported.isna() | self_reported.isin(MISSING_SEX)


def rule_missing_self_reported_sex(self_reported: pd.Series, is_participant: pd.Series) -> pd.Series:
    return is_participant & self_reported_missing(self_reported)


def rule_sex_discordance(self_reported: pd.Series, gen_sex: pd.Series, is_participant: pd.Series) -> pd.Series:
    known = is_participant & ~self_reported_missing(self_reported) & (self_reported != "Intersex")
    return known & ((gen_sex == "Unknown") | (gen_sex != self_reported))


def rule_tga(tga: pd.Series, t: Thresholds) -> pd.Series:
    lo, hi = t.tga_range
    return (tga < lo) | (tga > hi) | tga.isna()


def rule_control(is_control: pd.Series) -> pd.Series:
    return is_control.astype(bool)


def rule_replicate_lower_call_rate(df: pd.DataFrame) -> pd.Series:
    """Of each technical-replicate pair, the member with the lower call rate; on a tie, the edge well."""
    out = pd.Series(False, index=df.index)
    reps = df[df["technical_replicate"]]
    for _, pair in reps.groupby(["plate", "participant_id"]):
        if len(pair) != 2:
            continue
        a, b = pair.index
        if pair.at[a, "call_rate"] != pair.at[b, "call_rate"]:
            out[a if pair.at[a, "call_rate"] < pair.at[b, "call_rate"] else b] = True
        else:
            edge = pair.index[pair["edge"].astype(bool)]
            out[edge[0] if len(edge) == 1 else max(a, b)] = True
    return out


# ------------------------------------------------------------------------------------------------ per plate

def concordance(a: np.ndarray, b: np.ndarray) -> tuple[int, int, float]:
    """Genotype concordance over sites called in both."""
    both = (a != MISSING) & (b != MISSING)
    n = int(both.sum())
    same = int((a[both] == b[both]).sum())
    return n, same, (same / n if n else float("nan"))


def plate_rule_replicate_and_control(plates: pd.DataFrame, t: Thresholds) -> pd.Series:
    """`plates` indexed by plate with replicate_concordance and control_concordance."""
    rep_fail = plates["replicate_concordance"] < t.replicate_concordance
    ctrl_fail = plates["control_concordance"] < t.control_concordance
    return rep_fail & ctrl_fail


def plate_sex_discordance(df: pd.DataFrame, t: Thresholds) -> pd.DataFrame:
    """Per plate: discordant / evaluable, where evaluable = participant samples with non-missing self-reported
    sex and genetic sex not 'Unknown'; 'Intersex' is evaluable but never discordant."""
    ev = df["is_participant"] & ~self_reported_missing(df["self_reported_sex"]) & (df["genetic_sex"] != "Unknown")
    disc = ev & (df["self_reported_sex"] != "Intersex") & (df["genetic_sex"] != df["self_reported_sex"])
    g = pd.DataFrame({"plate": df["plate"], "ev": ev, "disc": disc}).groupby("plate").sum()
    g["sex_discordance_fraction"] = g["disc"] / g["ev"].where(g["ev"] > 0)
    g["fail_sex_discordance"] = g["sex_discordance_fraction"] > t.plate_sex_discordance
    return g.rename(columns={"ev": "sex_evaluable", "disc": "sex_discordant"})


def plate_rule_failure(df: pd.DataFrame, primary_excluded: pd.Series, t: Thresholds) -> pd.Series:
    """Plates with >= 90 samples excluded by the call rate, TGA or sex discordance checks."""
    return primary_excluded.groupby(df["plate"]).sum() >= t.plate_failure_n


# -------------------------------------------------------------------------------------------- policy driver

SAMPLE_RULES = ["excl_call_rate", "excl_missing_self_reported_sex", "excl_sex_discordance", "excl_tga",
                "excl_control", "excl_replicate_lower_call_rate"]
PLATE_RULES = ["excl_plate_replicate_and_control", "excl_plate_sex_discordance", "excl_plate_failure"]


def apply_policy(df: pd.DataFrame, plates: pd.DataFrame, t: Thresholds) -> tuple[pd.DataFrame, pd.DataFrame]:
    """`df`: one row per well with plate, well, edge, is_control, is_participant, participant_id,
    technical_replicate, call_rate, autosomal_call_rate, x_f, tga_control_value, self_reported_sex.
    `plates`: indexed by plate with replicate_concordance, control_concordance."""
    df = df.copy()
    df["genetic_sex"] = genetic_sex(df["x_f"], df["autosomal_call_rate"], t)
    df["excl_call_rate"] = rule_call_rate(df["call_rate"], t)
    df["excl_missing_self_reported_sex"] = rule_missing_self_reported_sex(df["self_reported_sex"], df["is_participant"])
    df["excl_sex_discordance"] = rule_sex_discordance(df["self_reported_sex"], df["genetic_sex"], df["is_participant"])
    df["excl_tga"] = rule_tga(df["tga_control_value"], t)
    df["excl_control"] = rule_control(df["is_control"])
    df["excl_replicate_lower_call_rate"] = rule_replicate_lower_call_rate(df)

    plates = plates.copy()
    plates = plates.join(plate_sex_discordance(df, t), how="outer")
    plates["fail_replicate_and_control"] = plate_rule_replicate_and_control(plates, t)
    primary = df["excl_call_rate"] | df["excl_tga"] | df["excl_sex_discordance"]
    plates["primary_excluded"] = primary.groupby(df["plate"]).sum()
    plates["fail_plate_failure"] = plate_rule_failure(df, primary, t)
    df["excl_plate_replicate_and_control"] = df["plate"].map(plates["fail_replicate_and_control"]).fillna(False).astype(bool)
    df["excl_plate_sex_discordance"] = df["plate"].map(plates["fail_sex_discordance"]).fillna(False).astype(bool)
    df["excl_plate_failure"] = df["plate"].map(plates["fail_plate_failure"]).fillna(False).astype(bool)

    rules = SAMPLE_RULES + PLATE_RULES
    df["excluded"] = df[rules].any(axis=1)
    df["exclusion_reasons"] = [",".join(r.removeprefix("excl_") for r in rules if row[r]) for _, row in df[rules].iterrows()]
    return df, plates


def rule_counts(df: pd.DataFrame) -> dict:
    rules = SAMPLE_RULES + PLATE_RULES
    out = {r.removeprefix("excl_"): int(df[r].sum()) for r in rules}
    only = df[rules].sum(axis=1) == 1
    out_only = {r.removeprefix("excl_"): int((df[r] & only).sum()) for r in rules}
    parts = df[df["is_participant"]]
    return {"wells": int(len(df)), "wells_excluded": int(df["excluded"].sum()),
            "participants": int(parts["participant_id"].nunique()),
            "participants_passing": int(parts.loc[~parts["excluded"], "participant_id"].nunique()),
            "wells_flagged_by_rule": out, "wells_flagged_by_this_rule_only": out_only}
