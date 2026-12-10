"""Simulate a genotype-array delivery from true (WGS) genotypes at the array sites.

Two stages:
- `plan`: plate layout, pseudonymised IDs, questionnaire, injected problems, withdrawals and the hidden
  ground truth. Restricted outputs (1000 Genomes IDs, ground truth) are written to a separate directory.
- `generate_plate`: one bgzipped single-sample VCF per well plus the lab's per-plate QC report, using the
  per-site missingness/discordance and genotype confusion measured from real Omni2.5-vs-WGS data.

Plate layout follows the documented policy: 96-well plates with 94 participants, one participant plated
twice (one edge well, one interior well, on different 48-sample BeadChips), and the control in H12.
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

from .bgzf import write_bgzf
from .genotypes import MISSING

ROWS = "ABCDEFGH"
COLS = range(1, 13)
WELLS = [f"{r}{c}" for c in COLS for r in ROWS]  # column-major, the usual plate order
CLASS_NAMES = ("autosome", "chrX_PAR", "chrX_nonPAR_female", "chrX_nonPAR_male")


def well_row_col(well: str) -> tuple[str, int]:
    return well[0], int(well[1:])


def is_edge(well: str) -> bool:
    r, c = well_row_col(well)
    return r in "AH" or c in (1, 12)


def load_config(path: Path) -> dict:
    with open(path) as fh:
        return yaml.safe_load(fh)


def _rng(seed: int, *keys: int) -> np.random.Generator:
    return np.random.Generator(np.random.PCG64(np.random.SeedSequence([seed, *keys])))


def _unique_ids(rng: np.random.Generator, n: int, prefix: str, digits: int) -> list[str]:
    nums = rng.choice(10 ** digits - 10 ** (digits - 1), size=n, replace=False) + 10 ** (digits - 1)
    return [f"{prefix}{x}" for x in nums]


@dataclass
class Plan:
    wells: pd.DataFrame          # restricted: one row per well, includes the DNA actually in the well
    participants: pd.DataFrame   # restricted: participant_id <-> 1000 Genomes ID
    questionnaire: pd.DataFrame  # biobank: participant_id, self_reported_sex_at_birth
    plating_record: pd.DataFrame  # biobank: barcode -> participant_id, plate, well, technical_replicate
    lab_manifest: pd.DataFrame   # sent to the lab: plate, well, barcode (lab adds the control)
    withdrawals: pd.DataFrame    # biobank: participants withdrawn before release 2
    ground_truth: dict           # restricted
    lab_sites: pd.DataFrame | None = None  # array sites as the lab's VCFs present them (restricted)


def plan(split: pd.DataFrame, cfg: dict, calib_call_rates: np.ndarray, sites: pd.DataFrame | None = None) -> Plan:
    seed = cfg["seed"]
    lay, inj = cfg["layout"], cfg["injections"]
    rng = _rng(seed, 1)
    n_plates, per_plate = lay["n_plates"], lay["participants_per_plate"]

    parts = split[split["role"].str.startswith("participant")].sort_values("sample").reset_index(drop=True)
    if len(parts) != n_plates * per_plate:
        raise ValueError(f"{len(parts)} participants do not fill {n_plates} plates of {per_plate}")
    parts["participant_id"] = _unique_ids(rng, len(parts), cfg["ids"]["participant_prefix"], 7)
    parts["sex_label"] = parts["sex"].map({"1": "Male", "2": "Female"})
    sex_of = dict(zip(split["sample"], split["sex"]))
    order = rng.permutation(len(parts))
    control_well = lay["control_well"]
    chip_cols = lay["chip_columns"]

    barcodes = iter(_unique_ids(rng, n_plates * 96, cfg["ids"]["barcode_prefix"], 8))
    rows = []
    for p in range(n_plates):
        plate_id = f"{cfg['ids']['plate_prefix']}{p + 1:04d}"
        batch = f"B{p // lay['plates_per_batch'] + 1:02d}"
        chip_barcodes = [str(x) for x in rng.choice(9 * 10 ** 11, size=2, replace=False) + 10 ** 11]
        members = parts.iloc[order[p * per_plate:(p + 1) * per_plate]]
        rep_idx = int(rng.integers(per_plate))
        edge_chip = int(rng.integers(2))
        edge_wells = [w for w in WELLS if is_edge(w) and w != control_well and well_row_col(w)[1] in chip_cols[edge_chip]]
        int_wells = [w for w in WELLS if not is_edge(w) and well_row_col(w)[1] in chip_cols[1 - edge_chip]]
        rep_wells = [str(rng.choice(edge_wells)), str(rng.choice(int_wells))]
        free = [w for w in WELLS if w != control_well and w not in rep_wells]
        free = [free[i] for i in rng.permutation(len(free))]
        others = [i for i in range(per_plate) if i != rep_idx]
        assignment = {rep_wells[0]: rep_idx, rep_wells[1]: rep_idx}
        assignment.update({w: i for w, i in zip(free, others)})
        for w in WELLS:
            r, c = well_row_col(w)
            chip = 0 if c in chip_cols[0] else 1
            pos_in_chip = (chip_cols[chip].index(c)) * 8 + ROWS.index(r) + 1
            base = dict(plate=plate_id, plate_no=p + 1, batch=batch, well=w, row=r, col=c, edge=is_edge(w),
                        chip_barcode=chip_barcodes[chip], chip_position=f"R{pos_in_chip:02d}C01",
                        barcode=next(barcodes))
            if w == control_well:
                base.update(participant_id="", kgp_label=lay["control_sample"], dna=lay["control_sample"],
                            is_control=True, technical_replicate=False)
                base["barcode"] = f"{lay['control_sample']}_{plate_id}"
            else:
                m = members.iloc[assignment[w]]
                base.update(participant_id=m["participant_id"], kgp_label=m["sample"], dna=m["sample"],
                            is_control=False, technical_replicate=w in rep_wells)
            rows.append(base)
    wells = pd.DataFrame(rows)
    wells["dna_sex"] = wells["dna"].map(sex_of)
    wells["problems"] = [[] for _ in range(len(wells))]
    wells["missing_rate_target"] = np.nan
    wells["discordance_target"] = np.nan  # NaN: use the calibrated site error rates unchanged
    wells["error_multiplier"] = 1.0
    wells["tga_control_value"] = np.nan

    truth: dict = {"seed": seed, "plates": {}, "samples": {}, "sites": {}, "withdrawals": []}

    def add_problem(idx, name: str) -> None:
        wells.at[idx, "problems"] = wells.at[idx, "problems"] + [name]

    def plate_rows(plate_no: int) -> pd.Index:
        return wells.index[wells["plate_no"] == plate_no]

    special_plates = {inj[k]["plate"] for k in ("batch_effect_plate", "column_swap_plate", "replicate_low_concordance",
                                                "replicate_and_control_low_concordance")}
    if inj["tga_plate_failure"]["plate"]:
        special_plates.add(inj["tga_plate_failure"]["plate"])

    # --- baseline per-sample missingness: real Omni per-sample rates, mild plate effect ---
    plate_factor = np.exp(rng.normal(0, cfg["error_model"]["plate_missingness_lognormal_sd"], n_plates))
    base_missing = 1 - rng.choice(calib_call_rates, size=len(wells), replace=True)
    wells["missing_rate_target"] = base_missing * plate_factor[wells["plate_no"] - 1]
    wells["tga_control_value"] = rng.normal(cfg["tga"]["mean"], cfg["tga"]["sd"], len(wells)).round(4)
    lo, hi = cfg["tga"]["accepted_range"]
    wells["tga_control_value"] = wells["tga_control_value"].clip(lo + 0.05, hi - 0.05)

    # --- plate-level injections ---
    be = inj["batch_effect_plate"]
    idx = plate_rows(be["plate"])
    wells.loc[idx, "missing_rate_target"] *= be["missingness_multiplier"]
    wells.loc[idx, "error_multiplier"] *= be["error_multiplier"]
    for i in idx:
        add_problem(i, "batch_effect_plate")
    truth["plates"][wells.loc[idx[0], "plate"]] = {"problem": "batch_effect", **be}

    cs = inj["column_swap_plate"]
    idx = plate_rows(cs["plate"])
    pw = wells.loc[idx]
    swap = None
    for c in rng.permutation(np.arange(2, 11)):
        c = int(c)
        block = pw[pw["col"].isin([c, c + 1])]
        if block["is_control"].any() or block["technical_replicate"].any():
            continue
        left = block[block["col"] == c].sort_values("row")
        right = block[block["col"] == c + 1].sort_values("row")
        opp = int((left["dna_sex"].to_numpy() != right["dna_sex"].to_numpy()).sum())
        if opp >= cs["min_opposite_sex_pairs"]:
            swap = (c, left.index.to_numpy(), right.index.to_numpy(), opp)
            break
    if swap is None:
        raise RuntimeError("no adjacent column pair on the swap plate has enough opposite-sex pairs")
    c, li, ri = swap[0], swap[1], swap[2]
    dl, dr = wells.loc[li, "dna"].to_numpy(), wells.loc[ri, "dna"].to_numpy()
    wells.loc[li, "dna"], wells.loc[ri, "dna"] = dr, dl
    wells["dna_sex"] = wells["dna"].map(sex_of)
    for i in list(li) + list(ri):
        add_problem(i, "column_swap")
    for i in plate_rows(cs["plate"]):
        if "column_swap" not in wells.at[i, "problems"]:
            add_problem(i, "on_column_swap_plate")
    truth["plates"][wells.loc[li[0], "plate"]] = {"problem": "column_swap", "columns": [c, c + 1],
                                                  "opposite_sex_pairs": swap[3], "wells_swapped": 16}

    rl = inj["replicate_low_concordance"]
    idx = plate_rows(rl["plate"])
    reps = wells.loc[idx][wells.loc[idx, "technical_replicate"]].index
    bad = reps[int(rng.integers(2))]
    wells.at[bad, "discordance_target"] = rl["discordance"]
    add_problem(bad, "replicate_low_concordance")
    truth["plates"][wells.loc[bad, "plate"]] = {"problem": "replicate_low_concordance", **rl,
                                                "degraded_well": wells.loc[bad, "well"]}

    rc = inj["replicate_and_control_low_concordance"]
    idx = plate_rows(rc["plate"])
    reps = wells.loc[idx][wells.loc[idx, "technical_replicate"]].index
    bad = reps[int(rng.integers(2))]
    ctrl = wells.loc[idx][wells.loc[idx, "is_control"]].index[0]
    wells.at[bad, "discordance_target"] = rc["replicate_discordance"]
    wells.at[ctrl, "discordance_target"] = rc["control_discordance"]
    add_problem(bad, "replicate_low_concordance")
    add_problem(ctrl, "control_low_concordance")
    for i in idx:
        add_problem(i, "on_replicate_and_control_fail_plate")
    truth["plates"][wells.loc[bad, "plate"]] = {"problem": "replicate_and_control_low_concordance", **rc,
                                                "degraded_replicate_well": wells.loc[bad, "well"]}

    tf = inj["tga_plate_failure"]
    if tf["plate"]:
        idx = plate_rows(tf["plate"])
        fail = rng.random(len(idx)) < tf["fraction_failed"]
        wells.loc[idx[fail], "tga_control_value"] = rng.uniform(0.2, lo - 0.1, fail.sum()).round(4)
        for i in idx:
            add_problem(i, "tga_plate_failure")
        truth["plates"][wells.loc[idx[0], "plate"]] = {"problem": "tga_plate_failure", **tf}

    # --- sample-level injections: distinct participants, none on special plates, never a replicate/control ---
    eligible = wells[~wells["plate_no"].isin(special_plates) & ~wells["is_control"] & ~wells["technical_replicate"]]
    pool = list(rng.permutation(eligible.index.to_numpy()))

    def take(n: int) -> list[int]:
        out = [int(pool.pop()) for _ in range(n)]
        return out

    lc = inj["low_call_rate_samples"]
    for i in take(lc["n"]):
        wells.at[i, "missing_rate_target"] = 1 - rng.uniform(*lc["call_rate_range"])
        add_problem(i, "low_call_rate")
    for i in take(inj["tga_out_of_range"]["n"]):
        wells.at[i, "tga_control_value"] = float(rng.choice([rng.uniform(0.3, lo - 0.1), rng.uniform(hi + 0.1, 1.8)]).round(4))
        add_problem(i, "tga_out_of_range")

    q = parts[["participant_id", "sex_label"]].rename(columns={"sex_label": "self_reported_sex_at_birth"}).copy()
    qi = q.set_index("participant_id")
    pid_of_well = wells["participant_id"]
    for i in take(inj["sex_mislabel"]["n"]):
        pid = pid_of_well[i]
        qi.at[pid, "self_reported_sex_at_birth"] = {"Male": "Female", "Female": "Male"}[qi.at[pid, "self_reported_sex_at_birth"]]
        add_problem(i, "sex_mislabel")
    for i in take(inj["missing_self_reported_sex"]["prefer_not_to_answer"]):
        qi.at[pid_of_well[i], "self_reported_sex_at_birth"] = "Prefer not to answer"
        add_problem(i, "self_reported_sex_prefer_not_to_answer")
    no_q = []
    for i in take(inj["missing_self_reported_sex"]["no_questionnaire"]):
        no_q.append(pid_of_well[i])
        add_problem(i, "no_questionnaire")
    for i in take(inj["intersex"]["n"]):
        qi.at[pid_of_well[i], "self_reported_sex_at_birth"] = "Intersex"
        add_problem(i, "self_reported_intersex")
    questionnaire = qi.drop(index=no_q).reset_index()

    # --- withdrawals before release 2: any participant may withdraw ---
    wd = inj["withdrawals"]
    w_ids = sorted(rng.choice(parts["participant_id"].to_numpy(), size=wd["n"], replace=False).tolist())
    withdrawals = pd.DataFrame({"participant_id": w_ids, "withdrawal_date": wd["date"]})
    truth["withdrawals"] = w_ids

    # --- site-level: REF/ALT swapped in the lab's VCFs (strand-ambiguous A/T and C/G sites are never chosen,
    #     since a swap there cannot be told apart from a strand flip) ---
    lab_sites = None
    if sites is not None:
        lab_sites = sites.copy()
        lab_sites["lab_ref_swapped"] = False
        n_swap = inj["ref_allele_swap_sites"]["n"]
        if n_swap:
            pair = lab_sites["ref"] + lab_sites["alt"]
            ok = (lab_sites.get("multi_group", pd.Series("", index=lab_sites.index)).fillna("") == "") & \
                 ~pair.isin(["AT", "TA", "CG", "GC"])
            pick = rng.choice(lab_sites.index[ok].to_numpy(), size=n_swap, replace=False)
            lab_sites.loc[pick, "lab_ref_swapped"] = True
            truth["sites"]["ref_allele_swapped_in_lab_vcf"] = sorted(lab_sites.loc[pick, "id"].tolist())

    # wells whose resampled real call rate already falls below 97%: expected exclusions, not clean samples
    for i in wells.index[(1 - wells["missing_rate_target"]) < 0.97]:
        if not {"low_call_rate", "batch_effect_plate"} & set(wells.at[i, "problems"]):
            add_problem(i, "baseline_low_call_rate")

    for r in wells.itertuples():
        if r.problems:
            truth["samples"][r.barcode] = {"plate": r.plate, "well": r.well, "participant_id": r.participant_id,
                                           "problems": r.problems}
    truth["counts"] = {
        "wells": int(len(wells)),
        "wells_with_any_problem": int((wells["problems"].str.len() > 0).sum()),
        "problems": pd.Series([p for ps in wells["problems"] for p in ps]).value_counts().sort_index().to_dict(),
    }

    plating = wells.loc[~wells["is_control"], ["barcode", "participant_id", "plate", "well", "batch",
                                               "technical_replicate"]].reset_index(drop=True)
    lab_manifest = wells.loc[~wells["is_control"], ["plate", "well", "barcode"]].reset_index(drop=True)
    participants = parts[["participant_id", "sample", "sex", "pop", "superpop", "role"]].rename(
        columns={"sample": "kgp_id"})
    return Plan(wells, participants, questionnaire, plating, lab_manifest, withdrawals, truth, lab_sites)


def plan_summary(p: Plan) -> dict:
    """Planned (pre-generation) effects per plate: expected call rates from the per-well missingness targets."""
    w = p.wells.copy()
    w["planned_call_rate"] = 1 - w["missing_rate_target"].clip(upper=1)
    out = {}
    for plate, g in w.groupby("plate"):
        parts = g[~g["is_control"]]
        out[plate] = {
            "batch": g["batch"].iloc[0],
            "planned_call_rate_mean": round(float(g["planned_call_rate"].mean()), 5),
            "planned_call_rate_min": round(float(g["planned_call_rate"].min()), 5),
            "wells_planned_below_97pct": int((g["planned_call_rate"] < 0.97).sum()),
            "wells_with_injected_problem": int((g["problems"].str.len() > 0).sum()),
            "problems": sorted({x for ps in g["problems"] for x in ps}),
            "participants": int(parts["participant_id"].nunique()),
            "tga_out_of_range": int((~g["tga_control_value"].between(0.7, 1.3)).sum()),
        }
    return out


def write_plan(p: Plan, biobank_dir: Path, restricted_dir: Path) -> None:
    biobank_dir.mkdir(parents=True, exist_ok=True)
    (restricted_dir / "ground_truth").mkdir(parents=True, exist_ok=True)
    (restricted_dir / "linkage").mkdir(parents=True, exist_ok=True)
    p.questionnaire.to_csv(biobank_dir / "questionnaire.tsv", sep="\t", index=False)
    p.plating_record.to_csv(biobank_dir / "plating_record.tsv", sep="\t", index=False)
    p.lab_manifest.to_csv(biobank_dir / "lab_sample_manifest.tsv", sep="\t", index=False)
    p.withdrawals.to_csv(biobank_dir / "withdrawals_release2.tsv", sep="\t", index=False)
    p.participants.to_csv(restricted_dir / "linkage" / "participant_kgp_linkage.tsv", sep="\t", index=False)
    w = p.wells.copy()
    w["problems"] = w["problems"].map(lambda x: ",".join(x))
    w.to_csv(restricted_dir / "ground_truth" / "wells_truth.tsv", sep="\t", index=False)
    (restricted_dir / "ground_truth" / "ground_truth.json").write_text(json.dumps(p.ground_truth, indent=1, default=str))
    (restricted_dir / "ground_truth" / "plan_summary.json").write_text(json.dumps(plan_summary(p), indent=1))
    if p.lab_sites is not None:
        p.lab_sites.to_csv(restricted_dir / "ground_truth" / "lab_sites.tsv", sep="\t", index=False)


# ---------------------------------------------------------------------------------------------------------
# generation


@dataclass
class ErrorModel:
    site_missing: np.ndarray       # (n_sites,)
    site_error: np.ndarray         # (n_sites,) shrunk discordance
    mean_missing: float
    offdiag: dict[str, np.ndarray]  # class -> (3, 3) P(call | truth, call != truth), rows sum to 1


def build_error_model(sites: pd.DataFrame, site_stats: pd.DataFrame, summary: dict, prior_weight: float) -> ErrorModel:
    st = sites[["id"]].merge(site_stats, on="id", how="left", validate="one_to_one")
    if st["n_samples"].isna().any():
        raise ValueError("error model is missing sites")
    cls = site_class(sites, male=False)
    disc = np.zeros(len(st))
    for k, name in enumerate(CLASS_NAMES[:3]):
        sel = cls == k
        mean = summary["confusion"][name]["discordance"]
        disc[sel] = (st.loc[sel, "n_discordant"] + prior_weight * mean) / (st.loc[sel, "n_called"] + prior_weight)
    offdiag = {}
    for name in CLASS_NAMES:
        p = np.array(summary["confusion"][name]["p_call_given_truth_0_1_2"], dtype=float)
        np.fill_diagonal(p, 0.0)
        tot = p.sum(axis=1, keepdims=True)
        # a truth class never observed (e.g. heterozygous truth on male non-PAR X) falls back to uniform
        p = np.where(tot > 0, p / np.where(tot > 0, tot, 1), (1 - np.eye(3)) / 2)
        offdiag[name] = p
    miss = st["missing_rate"].to_numpy(dtype=float)
    return ErrorModel(miss, disc, float(miss.mean()), offdiag)


def site_class(sites: pd.DataFrame, male: bool) -> np.ndarray:
    """0 autosome, 1 chrX PAR, 2 chrX non-PAR female, 3 chrX non-PAR male."""
    is_x = (sites["chrom"] == "chrX").to_numpy()
    par = sites["par"].to_numpy(dtype=bool)
    cls = np.zeros(len(sites), dtype=np.int8)
    cls[is_x & par] = 1
    cls[is_x & ~par] = 3 if male else 2
    return cls


def multiplier_for_target(site_error: np.ndarray, target: float, max_err: float) -> float:
    """Multiplier u with mean(min(site_error * u, max_err)) == target (bisection; the cap makes the mean
    sub-linear in u, so dividing the target by the mean site error undershoots)."""
    if target >= max_err:
        raise ValueError("target discordance must be below the per-site error cap")
    lo, hi = 0.0, 1.0
    while np.minimum(site_error * hi, max_err).mean() < target:
        hi *= 2
    for _ in range(60):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if np.minimum(site_error * mid, max_err).mean() < target else (lo, mid)
    return hi


def simulate_calls(truth: np.ndarray, cls: np.ndarray, em: ErrorModel, missing_rate: float, error_multiplier: float,
                   discordance_target: float | None, max_err: float, rng: np.random.Generator) -> np.ndarray:
    n = len(truth)
    p_miss = np.clip(em.site_missing * (missing_rate / max(em.mean_missing, 1e-12)), 0, 1)
    if discordance_target is not None and not np.isnan(discordance_target):
        error_multiplier = multiplier_for_target(em.site_error, discordance_target, max_err)
    p_err = np.clip(em.site_error * error_multiplier, 0, max_err)
    calls = truth.copy()
    err = rng.random(n) < p_err
    if err.any():
        u = rng.random(int(err.sum()))
        t = truth[err]
        c = cls[err]
        new = t.copy()
        for k, name in enumerate(CLASS_NAMES):
            sel = c == k
            if not sel.any():
                continue
            pm = em.offdiag[name][t[sel]]          # rows: P(call | truth) off the diagonal
            cum = np.cumsum(pm, axis=1)
            new[sel] = np.minimum((u[sel, None] > cum).sum(axis=1), 2).astype(np.int8)
        calls[err] = new
    calls[rng.random(n) < p_miss] = MISSING
    return calls


def vcf_header(sample: str, contigs: dict[str, int]) -> str:
    lines = ["##fileformat=VCFv4.2", "##source=biobank-release simulated array delivery (GenCall-style calls)",
             "##reference=GRCh38"]
    lines += [f"##contig=<ID={c},length={n}>" for c, n in contigs.items()]
    lines += ['##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
              "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", sample])]
    return "\n".join(lines) + "\n"


GT_TEXT = np.array(["0/0", "0/1", "1/1", "./."], dtype=object)


def merged_gt(calls: list[int]) -> str:
    """Combine per-ALT dosages of one multi-allelic site into an unphased GT such as 1/2."""
    if any(c < 0 for c in calls) or sum(calls) > 2:
        return "./."
    alleles = sorted([k + 1 for k, c in enumerate(calls) for _ in range(c)] + [0] * (2 - sum(calls)))
    return f"{alleles[0]}/{alleles[1]}"


def generate_plate(plate_wells: pd.DataFrame, truth: np.ndarray, truth_ids: list[str], sites: pd.DataFrame,
                   em: ErrorModel, cfg: dict, contigs: dict[str, int], out_dir: Path) -> pd.DataFrame:
    """Write one bgzipped VCF per well and return the lab QC report rows for the plate.

    Array sites are biallelic rows; rows sharing `multi_group` came from one multi-allelic array record and
    are written back as a single multi-allelic VCF record (REF -> ALT1,ALT2), as the lab's VCF carries them."""
    out_dir.mkdir(parents=True, exist_ok=True)
    col = {s: i for i, s in enumerate(truth_ids)}
    cls_f, cls_m = site_class(sites, male=False), site_class(sites, male=True)
    groups = sites.get("multi_group", pd.Series("", index=sites.index)).fillna("").astype(str).to_numpy()
    members: dict[str, list[int]] = {}
    for i, g in enumerate(groups):
        if g:
            members.setdefault(g, []).append(i)
    swap_ref = sites.get("lab_ref_swapped", pd.Series(False, index=sites.index)).to_numpy(dtype=bool) & (groups == "")
    ref = np.where(swap_ref, sites["alt"], sites["ref"])
    alt = np.where(swap_ref, sites["ref"], sites["alt"]).astype(object)
    keep = np.ones(len(sites), dtype=bool)
    for rows in members.values():
        alt[rows[0]] = ",".join(sites["alt"].iloc[rows])
        keep[rows[1:]] = False
    prefix = (sites["chrom"].astype(str) + "\t" + sites["pos"].astype(str) + "\t" + sites["omni_id"].astype(str) + "\t"
              + ref + "\t" + alt + "\t.\tPASS\t.\tGT\t").to_numpy(dtype=object)
    max_err = cfg["error_model"]["max_error_probability"]
    report = []
    for w in plate_wells.itertuples():
        rng = _rng(cfg["seed"], 2, int(w.plate_no), WELLS.index(w.well))
        male = w.dna_sex == "1"
        calls = simulate_calls(truth[:, col[w.dna]], cls_m if male else cls_f, em, float(w.missing_rate_target),
                               float(w.error_multiplier), w.discordance_target, max_err, rng)
        coded = np.where(calls < 0, 3, np.where(swap_ref, 2 - calls, calls))
        gts = GT_TEXT[coded]
        for rows in members.values():
            gts[rows[0]] = merged_gt([int(calls[r]) for r in rows])
        body = "\n".join(prefix[keep] + gts[keep]) + "\n"
        write_bgzf(out_dir / f"{w.barcode}.vcf.gz", (vcf_header(w.barcode, contigs) + body).encode())
        report.append({"barcode": w.barcode, "plate": w.plate, "well": w.well, "batch": w.batch,
                       "chip_barcode": w.chip_barcode, "chip_position": w.chip_position,
                       "call_rate": round(float((gts[keep] != "./.").mean()), 6),
                       "tga_control_value": float(w.tga_control_value)})
    return pd.DataFrame(report)
