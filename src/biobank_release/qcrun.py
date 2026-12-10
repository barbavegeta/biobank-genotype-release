"""Sample QC driver: assemble the well table, compute metrics, apply the policy, write tables and figures.
Inputs are the delivery (lab QC reports), the biobank's plating record and questionnaire, the harmonised
genotypes, GIAB truth, PLINK 2 outputs and the public reference-panel labels. No ground truth."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

from . import qcplots
from .qc import Thresholds, apply_policy, rule_counts
from .qcmetrics import compute, load_dump, read_bed
from .simulate import is_edge


def samplesheet(plating: pd.DataFrame, lab_reports: list[pd.DataFrame], questionnaire: pd.DataFrame) -> pd.DataFrame:
    lab = pd.concat(lab_reports, ignore_index=True)
    pr = plating[["barcode", "participant_id", "technical_replicate"]]
    df = lab.merge(pr, on="barcode", how="left", validate="one_to_one")
    df["is_participant"] = df["participant_id"].notna()
    df["is_control"] = ~df["is_participant"]
    bad = df[df["is_control"] & (df["well"] != "H12")]
    if len(bad):
        raise ValueError(f"wells absent from the plating record outside H12: {bad['barcode'].tolist()}")
    df["participant_id"] = df["participant_id"].fillna("")
    df["technical_replicate"] = df["technical_replicate"].fillna(False).astype(bool)
    df["edge"] = df["well"].map(is_edge)
    q = questionnaire.set_index("participant_id")["self_reported_sex_at_birth"]
    df["self_reported_sex"] = df["participant_id"].map(q)
    return df.sort_values(["plate", "well"]).reset_index(drop=True)


def unique_participant_wells(df: pd.DataFrame) -> pd.Series:
    """One well per participant (the first barcode of a replicate pair), controls excluded."""
    p = df[df["is_participant"]].sort_values("barcode")
    return p.drop_duplicates("participant_id")["barcode"]


def _read_plink(path: Path) -> pd.DataFrame:
    t = pd.read_csv(path, sep="\t")
    return t.rename(columns={c: c.lstrip("#") for c in t.columns})


def run(args) -> dict:
    t = Thresholds(tga_range=tuple(args.tga_range), female_max_f=args.female_max_f, male_min_f=args.male_min_f)
    out = Path(args.out_dir)
    (out / "plots").mkdir(parents=True, exist_ok=True)
    wells = pd.read_csv(args.samplesheet, sep="\t", dtype={"participant_id": str}, keep_default_na=False,
                        na_values={"self_reported_sex": [""]})
    dumps = [load_dump(Path(s), Path(g), Path(n)) for s, g, n in zip(args.sites, args.gt, args.samples)]
    giab = pd.read_csv(args.giab, sep="\t", header=None, names=["chrom", "pos", "g_ref", "g_alt", "gt"], dtype={"chrom": str})
    giab["chrom"] = giab["chrom"].str.removeprefix("chr")
    bed = pd.concat([read_bed(Path(b), {"chr20": "20", "chrX": "X", "chr22": "22"}) for b in args.bed], ignore_index=True)
    bed = bed[bed["chrom"].isin(set(pd.concat([d[0]["chrom"] for d in dumps])))]
    metrics, plates, metric_summary = compute(wells, dumps, giab, bed)
    df = wells.merge(metrics, on="barcode", how="left", validate="one_to_one")

    sex = _read_plink(Path(args.sexcheck))[["IID", "F"]].rename(columns={"IID": "barcode", "F": "x_f"})
    het = _read_plink(Path(args.het))[["IID", "F"]].rename(columns={"IID": "barcode", "F": "het_f"})
    df = df.merge(sex, on="barcode", how="left").merge(het, on="barcode", how="left")

    base = df.copy()
    df, plates = apply_policy(df, plates, t)
    counts = rule_counts(df)

    # how the genetic-sex thresholds drive exclusions (the policy's other rules unchanged)
    sens = []
    for fmax in (0.2, 0.3, 0.4, 0.5, 0.6):
        tt = Thresholds(tga_range=t.tga_range, female_max_f=fmax, male_min_f=max(t.male_min_f, fmax))
        d2, p2 = apply_policy(base, plates[["replicate_concordance", "control_concordance"]], tt)
        part = d2[d2["is_participant"]]
        sens.append({"female_max_f": fmax, "male_min_f": tt.male_min_f,
                     "female": int((part["genetic_sex"] == "Female").sum()),
                     "male": int((part["genetic_sex"] == "Male").sum()),
                     "unknown": int((part["genetic_sex"] == "Unknown").sum()),
                     "wells_sex_discordance": int(d2["excl_sex_discordance"].sum()),
                     "plates_failing_sex_discordance": int(p2["fail_sex_discordance"].sum()),
                     "wells_excluded": int(d2["excluded"].sum()),
                     "participants_passing": int(part.loc[~part["excluded"], "participant_id"].nunique())})
    pd.DataFrame(sens).to_csv(out / "sex_threshold_sensitivity.tsv", sep="\t", index=False)
    df["call_rate_lab_minus_computed"] = df["call_rate"] - df["call_rate_computed"]

    kin = _read_plink(Path(args.kin0))
    pid = dict(zip(df["barcode"], df["participant_id"]))
    ctrl = set(df.loc[df["is_control"], "barcode"])
    kin["expected_duplicate"] = [bool((a in ctrl and b in ctrl) or (pid.get(a) and pid.get(a) == pid.get(b)))
                                 for a, b in zip(kin["IID1"], kin["IID2"])]
    bins = [0.0442, 0.0884, 0.177, 0.354, 1.0]
    labels = ["3rd degree", "2nd degree", "1st degree", "duplicate or MZ"]
    kin["degree"] = pd.cut(kin["KINSHIP"], bins, labels=labels)
    unexpected = kin[~kin["expected_duplicate"]]
    kin_summary = {"pairs_reported": int(len(kin)),
                   "expected_duplicate_pairs (replicates, controls)": int(kin["expected_duplicate"].sum()),
                   "other_pairs_by_degree": {k: int(v) for k, v in unexpected["degree"].value_counts().reindex(labels).items()}}

    hardy = {}
    for name, path in (("chr20", args.hardy_auto), ("chrX (females)", args.hardy_x)):
        h = _read_plink(Path(path))
        pcol = "P" if "P" in h.columns else [c for c in h.columns if c.endswith("P")][0]
        hardy[name] = h[pcol]
    hwe_summary = {k: {"variants": int(v.notna().sum()), "p_below_1e-6": int((v < 1e-6).sum()),
                       "p_below_1e-10": int((v < 1e-10).sum())} for k, v in hardy.items()}

    ref = _read_plink(Path(args.ref_proj))
    labels_ref = pd.read_csv(args.reference_labels, sep="\t")
    ref = ref.merge(labels_ref.rename(columns={"sample": "IID"}), on="IID")
    study = _read_plink(Path(args.study_proj))
    pcs = [c for c in ref.columns if c.startswith("PC") and c.endswith("_AVG")]
    ref = ref.rename(columns={c: c.removesuffix("_AVG") for c in pcs})
    study = study.rename(columns={c: c.removesuffix("_AVG") for c in pcs})
    keep_wells = set(df.loc[~df["excluded"] & df["is_participant"], "barcode"])
    study_pass = study[study["IID"].isin(keep_wells)]
    het_mean, het_sd = df["het_f"].mean(), df["het_f"].std()
    df["het_outlier_3sd"] = (df["het_f"] - het_mean).abs() > 3 * het_sd

    summary = {"thresholds": t.__dict__, "rule_counts": counts, "metrics": metric_summary,
               "call_rate_lab_vs_computed_max_abs_diff": float(df["call_rate_lab_minus_computed"].abs().max()),
               "genetic_sex": df.loc[df["is_participant"], "genetic_sex"].value_counts().to_dict(),
               "heterozygosity_outliers_3sd (reported, not excluded)": int(df["het_outlier_3sd"].sum()),
               "kinship": kin_summary, "hwe": hwe_summary,
               "pca": {"reference_samples": int(len(ref)), "participants_projected": int(len(study_pass)),
                       "pcs": len(pcs)}}

    df.to_csv(out / "sample_qc.tsv", sep="\t", index=False)
    plates.reset_index().rename(columns={"index": "plate"}).to_csv(out / "plate_qc.tsv", sep="\t", index=False)
    kin.to_csv(out / "kinship_pairs.tsv", sep="\t", index=False)
    (out / "qc_summary.json").write_text(json.dumps(summary, indent=1, default=str))

    p = out / "plots"
    qcplots.call_rate_by_plate(df, p / "call_rate_by_plate.png")
    qcplots.sex_check(df, p / "sex_check.png", t.female_max_f, t.male_min_f)
    qcplots.plate_sex_discordance(plates, p / "plate_sex_discordance.png", t.plate_sex_discordance)
    qcplots.concordance_by_plate(plates, p / "replicate_control_concordance.png", t.replicate_concordance)
    qcplots.heterozygosity(df[df["is_participant"]], p / "heterozygosity.png")
    qcplots.king(kin[~kin["expected_duplicate"]], p / "king_relatedness.png")
    qcplots.hwe_qq(hardy, p / "hwe_qq.png")
    qcplots.pca_panels(ref, study_pass, p / "pca_projection.png")
    return summary
