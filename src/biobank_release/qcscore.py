"""Score sample QC against the simulation's hidden ground truth (restricted). This is the only step that reads
both the QC output and the ground truth."""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

# injected problem -> rules that should catch it ("retained" = the policy should keep the sample)
EXPECTED = {
    "low_call_rate": ["call_rate"],
    "baseline_low_call_rate": ["call_rate"],
    "sex_mislabel": ["sex_discordance"],
    "self_reported_sex_prefer_not_to_answer": ["missing_self_reported_sex"],
    "no_questionnaire": ["missing_self_reported_sex"],
    "self_reported_intersex": ["retained"],
    "tga_out_of_range": ["tga"],
    "column_swap": ["plate_sex_discordance"],
    "on_column_swap_plate": ["plate_sex_discordance"],
    "control_low_concordance": ["control"],
    "on_replicate_and_control_fail_plate": ["plate_replicate_and_control"],
}
EXPECTED_FREE = {"control", "replicate_lower_call_rate"}  # always applied, never a false positive


def score(qc: pd.DataFrame, plates: pd.DataFrame, truth_wells: pd.DataFrame, truth: dict) -> tuple[pd.DataFrame, dict]:
    t = truth_wells[["barcode", "problems"]].copy()
    t["problems"] = t["problems"].fillna("").map(lambda s: [p for p in s.split(",") if p])
    d = qc[["barcode", "plate", "excluded", "exclusion_reasons", "is_participant"]].merge(t, on="barcode", validate="one_to_one")
    d["reasons"] = d["exclusion_reasons"].fillna("").map(lambda s: set(x for x in s.split(",") if x))

    rows = []
    for problem, rules in EXPECTED.items():
        sel = d[d["problems"].map(lambda ps: problem in ps)]
        if sel.empty:
            continue
        if rules == ["retained"]:
            caught = (~sel["reasons"].map(lambda r: bool(r & {"sex_discordance", "missing_self_reported_sex"}))).sum()
        else:
            caught = sel["reasons"].map(lambda r: bool(r & set(rules))).sum()
        rows.append({"injected_problem": problem, "expected_rule": ",".join(rules), "wells": len(sel),
                     "caught_by_expected_rule": int(caught), "excluded_any_rule": int(sel["excluded"].sum())})

    # plate-level scenarios
    rep_plate = next((p for p, v in truth["plates"].items() if v["problem"] == "replicate_low_concordance"), None)
    rc_plate = next((p for p, v in truth["plates"].items() if v["problem"] == "replicate_and_control_low_concordance"), None)
    swap_plate = next((p for p, v in truth["plates"].items() if v["problem"] == "column_swap"), None)
    batch_plate = next((p for p, v in truth["plates"].items() if v["problem"] == "batch_effect"), None)
    pl = plates.set_index("plate")
    plate_rows = []
    if rep_plate:
        plate_rows.append({"scenario": "replicate alone below 99% (must flag, must not exclude plate)", "plate": rep_plate,
                           "replicate_concordance": pl.at[rep_plate, "replicate_concordance"],
                           "control_concordance": pl.at[rep_plate, "control_concordance"],
                           "plate_excluded": bool(pl.at[rep_plate, "fail_replicate_and_control"])})
    if rc_plate:
        plate_rows.append({"scenario": "replicate and control below 99% (plate excluded)", "plate": rc_plate,
                           "replicate_concordance": pl.at[rc_plate, "replicate_concordance"],
                           "control_concordance": pl.at[rc_plate, "control_concordance"],
                           "plate_excluded": bool(pl.at[rc_plate, "fail_replicate_and_control"])})
    if swap_plate:
        plate_rows.append({"scenario": "column swap (sex discordance > 4%, plate excluded)", "plate": swap_plate,
                           "sex_discordance_fraction": pl.at[swap_plate, "sex_discordance_fraction"],
                           "plate_excluded": bool(pl.at[swap_plate, "fail_sex_discordance"])})
    if batch_plate:
        g = d[d["plate"] == batch_plate]
        plate_rows.append({"scenario": "batch effect (higher missingness and error)", "plate": batch_plate,
                           "wells_excluded_call_rate": int(g["reasons"].map(lambda r: "call_rate" in r).sum())})

    # wells with no injected problem: excluded by a sample-level rule = false positive; excluded only because
    # their plate failed = collateral loss, attributed to whatever made the plate fail
    plate_rules = {"plate_sex_discordance", "plate_replicate_and_control", "plate_failure"}
    clean = d[d["problems"].map(len) == 0]
    sample_level = clean["reasons"].map(lambda r: r - EXPECTED_FREE - plate_rules)
    fp = clean[sample_level.map(bool)]
    fp_reasons = pd.Series([x for r in sample_level for x in r]).value_counts().to_dict()
    collateral = clean[~sample_level.map(bool) & clean["reasons"].map(lambda r: bool(r & plate_rules))]
    injected_on_plate = d.groupby("plate")["problems"].agg(lambda ps: sorted({p for x in ps for p in x}))
    collateral_by_plate = {p: {"clean_wells_lost": int(n), "plate_rules": sorted({x for r in collateral.loc[collateral["plate"] == p, "reasons"] for x in r & plate_rules}),
                               "injected_problems_on_plate": injected_on_plate.get(p, [])}
                           for p, n in collateral["plate"].value_counts().sort_index().items()}
    summary = {"clean_wells": int(len(clean)),
               "clean_wells_excluded_by_sample_level_rule (false positives)": int(len(fp)),
               "false_positives_by_rule": {k: int(v) for k, v in fp_reasons.items()},
               "clean_wells_lost_to_plate_exclusions": collateral_by_plate,
               "plate_scenarios": plate_rows}
    return pd.DataFrame(rows), summary


def run(sample_qc: Path, plate_qc: Path, truth_wells: Path, truth_json: Path, ingest_report: Path, out_dir: Path) -> dict:
    qc = pd.read_csv(sample_qc, sep="\t", keep_default_na=False, na_values={"self_reported_sex": [""]})
    qc["excluded"] = qc["excluded"].astype(str).str.lower() == "true"
    plates = pd.read_csv(plate_qc, sep="\t")
    tw = pd.read_csv(truth_wells, sep="\t", keep_default_na=False)
    truth = json.loads(Path(truth_json).read_text())
    table, summary = score(qc, plates, tw, truth)
    ing = json.loads(Path(ingest_report).read_text())["harmonisation"]
    n_swap = len(truth.get("sites", {}).get("ref_allele_swapped_in_lab_vcf", []))
    summary["ref_allele_swaps"] = {"injected": n_swap, "fixed_by_ingest": int(sum(v["fixref_swap"] for v in ing.values()))}
    out_dir.mkdir(parents=True, exist_ok=True)
    table.to_csv(out_dir / "qc_detection.tsv", sep="\t", index=False)
    (out_dir / "qc_detection_summary.json").write_text(json.dumps(summary, indent=1, default=str))
    return summary
