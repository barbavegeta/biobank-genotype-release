"""Render README.md from docs/readme/template.md and the files the pipeline wrote.

    uv run python docs/readme/render.py

Every number in the README comes from a file under results/ (or a parameter file under config/), read here and put
into the template's {{name}} slots; no number is typed into the template. The figures the README shows are copied
from results/ to docs/figures/. Rendering fails on a missing file, an unknown slot or a slot the template never
uses. A section whose run has not been made yet (the clean local run, the cloud run) renders as a marked
placeholder until its files exist.
"""

from __future__ import annotations

import json
import re
import shutil
import sys
from pathlib import Path

import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "results"
TEMPLATE = Path(__file__).with_name("template.md")
FIGURES = ROOT / "docs" / "figures"

FIGURE_SOURCES = {
    "sex_check.png": "qc/plots/sex_check.png",
    "plate_sex_discordance.png": "qc/plots/plate_sex_discordance.png",
    "replicate_control_concordance.png": "qc/plots/replicate_control_concordance.png",
    "pca_projection.png": "qc/plots/pca_projection.png",
    "imputation_r2_by_maf.png": "imputation/scoring/imputation_r2_by_maf_r2.png",
    "imputation_calibration.png": "imputation/scoring/imputation_calibration_r2.png",
    "formats_size.png": "release/formats/formats_size_r2.png",
    "formats_queries.png": "release/formats/formats_queries_r2.png",
}

PROBLEMS = {   # injected problem -> how the README names it
    "low_call_rate": "Low call rate (injected)",
    "baseline_low_call_rate": "Low call rate (already in the real array data)",
    "sex_mislabel": "Self-reported sex recorded as the opposite sex",
    "self_reported_sex_prefer_not_to_answer": "Self-reported sex: prefer not to answer",
    "no_questionnaire": "No questionnaire (sex missing)",
    "self_reported_intersex": "Self-reported intersex (must be kept)",
    "tga_out_of_range": "TGA control probe out of range",
    "column_swap": "Two columns of DNA swapped on one plate",
    "on_column_swap_plate": "Other wells on the column-swap plate",
    "control_low_concordance": "Control (NA12878) below 99% concordance",
    "on_replicate_and_control_fail_plate": "Wells on the plate whose replicate and control both fail",
}
RULES = {
    "call_rate": "Call rate < 97%",
    "missing_self_reported_sex": "Missing self-reported sex",
    "sex_discordance": "Self-reported vs genetic sex discordant",
    "tga": "TGA control out of range",
    "control": "Control sample (NA12878)",
    "replicate_lower_call_rate": "Lower-call-rate member of the technical replicate pair",
    "plate_replicate_and_control": "Plate: replicate and control both < 99% concordance",
    "plate_sex_discordance": "Plate: > 4% sex discordance",
    "plate_failure": "Plate: ≥ 90 of 96 wells excluded",
    "retained": "kept (no rule applies)",
}
FORMAT_NAMES = {"pvcf": "pVCF", "bgen": "BGEN", "pgen": "PGEN", "vcz": "VCF Zarr"}


def load_json(rel: str) -> dict:
    return json.loads((RES / rel).read_text())


def load_tsv(rel: str) -> pd.DataFrame:
    return pd.read_csv(RES / rel, sep="\t")


def n(x) -> str:            # integer with thousands separators
    return f"{int(round(float(x))):,}"


def f(x, d=3) -> str:       # fixed decimals
    return f"{float(x):.{d}f}"


def pct(x, d=1) -> str:     # fraction -> percent
    return f"{100 * float(x):.{d}f}%"


def mb(x, d=1) -> str:      # bytes -> MB (10^6)
    return f"{float(x) / 1e6:.{d}f} MB"


def table(header: list[str], rows: list[list], align: str | None = None) -> str:
    align = align or "l" + "r" * (len(header) - 1)
    sep = ["---:" if a == "r" else "---" for a in align]
    lines = ["| " + " | ".join(header) + " |", "| " + " | ".join(sep) + " |"]
    lines += ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]
    return "\n".join(lines)


def pending(what: str) -> str:
    return f"> **Pending:** {what}"


def simulation_values(v: dict) -> None:
    split = load_json("prepare/split_summary.json")
    after = split["after_king_screen"]
    roles = after["roles"]
    v["participants"] = n(roles["participant_related"] + roles["participant_unrelated"])
    v["participants_related"] = n(roles["participant_related"])
    v["reference_samples"] = n(roles["reference"])
    v["reference_dropped_king"] = n(split["reference_samples_dropped_by_king"])
    v["king_threshold"] = f(split["king_threshold"], 4)
    v["kgp_samples"] = n(after["n_total"])
    v["cross_set_edges"] = n(after["cross_set_edges"])
    pairs = after["relationship_pairs_among_participants"]
    v["pairs_po"], v["pairs_fs"], v["pairs_2nd"], v["pairs_3rd"] = (n(pairs[k]) for k in ("PO", "FS", "2nd", "3rd"))
    pops = ["AFR", "AMR", "EAS", "EUR", "SAS"]
    v["table:superpops"] = table(["", *pops], [
        ["Participants", *(n(after["participants_by_superpop"][p]) for p in pops)],
        ["Imputation reference panel", *(n(after["reference_by_superpop"][p]) for p in pops)]])

    sites = load_json("prepare/array_sites/array_sites_summary.json")
    c = sites["counts"]
    v["omni_records"] = n(c["omni_records"])
    v["sites_dropped_liftover"] = n(c["dropped_records_liftover_failed_or_ambiguous"])
    v["sites_dropped_absent"] = n(c["dropped_absent_from_panel_monomorphic_on_array"]
                                  + c["dropped_absent_from_panel_polymorphic_on_array"])
    v["sites_dropped_allele"] = n(c["dropped_allele_mismatch"])

    em = load_json("prepare/error_model/error_model.json")
    v["array_sites"] = n(em["n_sites"])
    v["calibration_samples"] = n(em["n_samples"])
    v["calibration_missing"] = pct(em["overall_missing_rate"], 2)
    v["calibration_discordance"] = pct(em["overall_discordance"], 2)
    v["calibration_sites_removed"] = n(em["merge_structure"]["sites_not_typed_in_major_set_removed_from_array"])

    sim = yaml.safe_load((ROOT / "config" / "simulate.yaml").read_text())
    lay, inj = sim["layout"], sim["injections"]
    v["plates"] = n(lay["n_plates"])
    v["per_plate"] = n(lay["participants_per_plate"])
    v["sim_seed"] = str(sim["seed"])
    v["batch_plate"] = f"PL{inj['batch_effect_plate']['plate']:04d}"
    v["batch_missing_x"] = f"{inj['batch_effect_plate']['missingness_multiplier']:g}"
    v["batch_error_x"] = f"{inj['batch_effect_plate']['error_multiplier']:g}"
    v["withdrawals_n"] = n(inj["withdrawals"]["n"])


def qc_values(v: dict) -> None:
    qc = load_json("qc/qc_summary.json")
    rc = qc["rule_counts"]
    v["wells"] = n(rc["wells"])
    v["wells_excluded"] = n(rc["wells_excluded"])
    v["participants_passing"] = n(rc["participants_passing"])
    v["variants"] = n(qc["metrics"]["variants"])
    v["autosomal_variants"] = n(qc["metrics"]["autosomal_variants"])
    v["chrx_variants"] = n(qc["metrics"]["variants"] - qc["metrics"]["autosomal_variants"])
    t = qc["thresholds"]
    v["female_max_f"] = f"{t['female_max_f']:g}"
    v["male_min_f"] = f"{t['male_min_f']:g}"
    v["tga_lo"], v["tga_hi"] = (f"{x:g}" for x in t["tga_range"])
    v["table:qc_rules"] = table(["Rule", "Wells flagged", "Flagged by this rule only"], [
        [RULES[k], n(rc["wells_flagged_by_rule"][k]), n(rc["wells_flagged_by_this_rule_only"][k])]
        for k in rc["wells_flagged_by_rule"]])
    sex = qc["genetic_sex"]
    v["sex_female"], v["sex_male"], v["sex_unknown"] = n(sex["Female"]), n(sex["Male"]), n(sex["Unknown"])
    v["sex_wells"] = n(sum(sex.values()))
    v["het_outliers"] = n(qc["heterozygosity_outliers_3sd (reported, not excluded)"])
    kin = qc["kinship"]
    v["kin_pairs"] = n(kin["pairs_reported"])
    v["kin_expected_dups"] = n(kin["expected_duplicate_pairs (replicates, controls)"])
    v["kin_1st"] = n(kin["other_pairs_by_degree"]["1st degree"])
    v["kin_2nd"] = n(kin["other_pairs_by_degree"]["2nd degree"])
    v["kin_3rd"] = n(kin["other_pairs_by_degree"]["3rd degree"])
    v["hwe_chr20_1e6"] = n(qc["hwe"]["chr20"]["p_below_1e-6"])
    v["pca_reference"] = n(qc["pca"]["reference_samples"])
    v["pca_participants"] = n(qc["pca"]["participants_projected"])

    det = load_tsv("qc_scoring/qc_detection.tsv")
    rows = [[PROBLEMS[r.injected_problem], RULES[r.expected_rule], n(r.wells), n(r.caught_by_expected_rule),
             n(r.excluded_any_rule)] for r in det.itertuples()]
    v["table:qc_detection"] = table(["Injected problem", "Expected outcome", "Wells", "Caught as expected",
                                     "Excluded"], rows, "llrrr")
    s = load_json("qc_scoring/qc_detection_summary.json")
    v["clean_wells"] = n(s["clean_wells"])
    v["false_positives"] = n(s["clean_wells_excluded_by_sample_level_rule (false positives)"])
    v["detected_all"] = "all" if (det["caught_by_expected_rule"] == det["wells"]).all() else "NOT all"
    sc = {x["plate"]: x for x in s["plate_scenarios"]}
    rep_only = next(x for x in s["plate_scenarios"] if x["scenario"].startswith("replicate alone"))
    both = next(x for x in s["plate_scenarios"] if x["scenario"].startswith("replicate and control"))
    swap = next(x for x in s["plate_scenarios"] if x["scenario"].startswith("column swap"))
    batch = next(x for x in s["plate_scenarios"] if x["scenario"].startswith("batch"))
    v["rep_only_plate"], v["rep_only_conc"] = rep_only["plate"], pct(rep_only["replicate_concordance"], 2)
    v["rep_only_excluded"] = "excluded" if rep_only["plate_excluded"] else "kept"
    v["both_plate"] = both["plate"]
    v["both_rep"], v["both_ctl"] = pct(both["replicate_concordance"], 2), pct(both["control_concordance"], 2)
    v["swap_plate"], v["swap_frac"] = swap["plate"], pct(swap["sex_discordance_fraction"], 1)
    v["batch_wells_call_rate"] = n(batch["wells_excluded_call_rate"])
    assert batch["plate"] == v["batch_plate"] and len(sc) == 4
    v["refswap_injected"] = n(s["ref_allele_swaps"]["injected"])
    v["refswap_fixed"] = n(s["ref_allele_swaps"]["fixed_by_ingest"])

    ing = load_json("ingest/ingest_report.json")
    v["delivery_vcfs"] = n(ing["delivery"]["vcf_files"])
    v["md5_failed"] = n(ing["delivery"]["md5_failed"])
    h = ing["harmonisation"]
    v["multiallelic_split"] = n(h["chr20"]["multiallelic_records_in"] + h["chrX"]["multiallelic_records_in"])


def release_values(v: dict) -> None:
    for r in ("r1", "r2"):
        val = load_json(f"release/validation_{r}.json")
        c = val["checks"]
        v[f"{r}_freeze"] = val["freeze_date"]
        v[f"{r}_samples"] = n(c["samples"]["samples"])
        v[f"{r}_checks"] = n(len(c))
        v[f"{r}_checks_passed"] = n(sum(x["passed"] for x in c.values()))
        v[f"{r}_files"] = n(c["files"]["files"])
        if r == "r1":
            v["r1_regions"] = n(c["regions"]["regions"])
        man = pd.read_csv(RES / "release" / r / "manifest.tsv", sep="\t")
        by = man.groupby("file_type")["bytes"].sum()
        v[f"{r}_bytes"] = mb(by.sum())
        v[f"{r}_pvcf_bytes"] = mb(by["pvcf"] + by["pvcf_index"])
        v[f"{r}_bgen_bytes"] = mb(by["bgen"] + by["bgen_index"])
        if r == "r2":
            g = c["genotypes"]
            v["r2_genotypes"] = n(sum(g[k] for k in ("genotypes_hom_ref", "genotypes_het", "genotypes_hom_alt",
                                                     "genotypes_missing")))
            v["r2_withdrawn"] = n(c["eligibility"]["withdrawn_by_freeze"])
            v["r2_removed"] = n(c["eligibility"]["passing_qc"] - c["eligibility"]["released"])
    regions = pd.read_csv(RES / "release" / "r2" / "regions.bed", sep="\t")
    v["region_mb"] = n((regions["end"] - regions["start"]).max() / 1e6)

    cmp_ = load_json("release/compare_r2_full_vs_incremental.json")
    bt = cmp_["by_file_type"]
    v["cmp_files"] = n(cmp_["files_compared"])
    v["cmp_identical"] = n(cmp_["byte_identical"])
    v["cmp_pvcf_identical"] = n(bt["pvcf"]["byte_identical"] + bt["pvcf_index"]["byte_identical"])
    v["cmp_bgen_files"] = n(bt["bgen"]["files"] + bt["bgen_index"]["files"])
    v["cmp_genotype_identical"] = "genotype-identical" if cmp_["genotype_identical"] else "NOT genotype-identical"

    sc = load_json("release/scaling/scaling_r2.json")
    rows = []
    for c in sc["cohorts"]:
        rows.append([n(c["released_next"]), n(c["genotypes_next"] / 1e6), f(c["full"]["total_s"], 2),
                     f(c["incremental"]["total_s"], 2), f(c["incremental_over_full"], 2) + "×",
                     "yes" if c["identical"]["pvcf"] and c["identical"]["bgen_genotypes"] else "NO"])
    v["table:scaling"] = table(["Participants released", "Genotypes (millions)", "Full rebuild (s)",
                                "Incremental update (s)", "Incremental / full", "Builds agree"], rows, "rrrrrl")
    v["scaling_variants"] = n(sc["cohorts"][0]["variants"])
    v["scaling_max_samples"] = n(sc["cohorts"][-1]["released_next"])
    v["scaling_repeats"] = n(sc["repeats"])
    copies = [c["copies"] for c in sc["cohorts"]]
    v["scaling_copies"] = f"{min(copies)}–{max(copies)}"
    lf = sc["linear_fit"]
    v["fit_full"] = f(lf["full"]["s_per_million_genotypes"], 3)
    v["fit_inc"] = f(lf["incremental"]["s_per_million_genotypes"], 3)
    v["fit_r2_min"] = f(min(lf["full"]["r2"], lf["incremental"]["r2"]), 3)
    ratios = [c["incremental_over_full"] for c in sc["cohorts"]]
    v["inc_ratio_lo"], v["inc_ratio_hi"] = f(min(ratios), 1), f(max(ratios), 1)


def imputation_values(v: dict) -> None:
    a = load_json("imputation/scoring/imputation_accuracy_r2.json")
    v["imp_participants"] = n(a["participants"])
    v["imp_chr20_variants"] = n(a["counts"]["20"]["variants_in_output"])
    v["imp_chrx_variants"] = n(a["counts"]["X"]["variants_in_output"])
    v["imp_chr20_scored"] = n(a["counts"]["20"]["imputed_scored"])
    v["imp_chrx_scored"] = n(a["counts"]["X"]["imputed_scored"])
    agg = pd.DataFrame(a["aggregate_r2"])
    bins = a["maf_bins"]

    def row(cls, group):
        d = agg[(agg["class"] == cls) & (agg["group"] == group)].set_index("maf_bin")
        return [f(d.loc[b, "aggregate_r2"], 3) for b in bins]

    hdr = [b.replace("<=", "≤") for b in bins]
    v["table:imp_maf"] = table(["Reference MAF", *hdr], [
        ["chr20", *row("chr20", "all")], ["chrX", *row("chrX", "all")],
        ["chrX pseudo-autosomal", *row("chrX_PAR", "all")], ["chrX outside PAR", *row("chrX_nonPAR", "all")]])
    groups = ["AFR", "AMR", "EAS", "EUR", "SAS"]
    sizes = a["group_sizes"]
    v["table:imp_superpop"] = table(["chr20, by super-population", *hdr],
                                    [[f"{g} ({n(sizes[g])})", *row("chr20", g)] for g in groups])
    v["table:imp_sex"] = table(["chrX, by sex", *hdr],
                               [[f"{g} ({n(sizes[g])})", *row("chrX", g)] for g in ("female", "male")])
    corr = a["dr2_vs_true_r2_correlation"]
    v["dr2_corr_chr20"], v["dr2_corr_chrx"] = f(corr["chr20"], 2), f(corr["chrX"], 2)
    cal = pd.DataFrame(a["calibration_by_dr2"])
    c20 = cal[cal["class"] == "chr20"].reset_index(drop=True)
    v["table:imp_calibration"] = table(
        ["Beagle DR2 bin (chr20)", "Variants", "Mean DR2", "Mean true r²"],
        [[r.dr2_bin.replace("(-0.001", "(0"), n(r.variants), f(r.mean_dr2, 2), f(r.mean_r2_true, 2)]
         for r in c20.itertuples()])
    mid = c20[c20["dr2_bin"] == "(0.4, 0.5]"].iloc[0]
    v["cal_mid_dr2"], v["cal_mid_true"] = f(mid["mean_dr2"], 2), f(mid["mean_r2_true"], 2)

    val = load_json("imputation/validation_imputed_r2.json")
    c = val["checks"]
    v["imp_checks"] = n(len(c))
    v["imp_checks_passed"] = n(sum(x["passed"] for x in c.values()))
    v["imp_dosages"] = n(c["dosages"]["genotypes"])
    v["imp_dosage_maxdiff"] = f(c["dosages"]["max_abs_difference"], 4)
    v["imp_readback_variants"] = n(c["plink2_readback"]["variants"])
    counts = json.loads((RES / "imputation" / "imputed_r2" / "counts.json").read_text())
    v["imp_male_het_missing"] = n(counts["male_het_calls_set_missing"])
    v["imp_dr2_08"] = n(counts["per_chromosome"]["20"]["imputed_dr2_at_least_0.8"])
    v["imp_beagle"] = counts["beagle"]
    v["imp_threads"] = n(counts["threads"])


def format_values(v: dict) -> None:
    d = load_json("release/formats/formats_r2.json")
    first, last = d["cohorts"][0], d["cohorts"][-1]
    v["fmt_region"] = d["region"]
    v["fmt_window"] = d["window"]
    lo, hi = (int(x) for x in d["window"].split(":")[1].split("-"))
    v["fmt_window_mb"] = f"{(hi - lo + 1) / 1e6:g}"
    v["fmt_window_variants"] = n(first["window_variants"])
    v["fmt_variants"] = n(first["variants"])
    v["fmt_selected"] = n(d["selected_samples"])
    v["fmt_repeats"] = n(d["repeats"])
    v["fmt_n_first"], v["fmt_n_last"] = n(first["samples"]), n(last["samples"])
    v["fmt_agree"] = "agree" if d["all_formats_agree"] else "DO NOT agree"

    def op(c, fmt, name, key="wall_s", digits=2):
        return f(c["formats"][fmt][name][key], digits) if name in c["formats"][fmt] else "–"

    rows = []
    for fmt in ("pvcf", "bgen", "pgen", "vcz"):
        rows.append([FORMAT_NAMES[fmt],
                     mb(first["formats"][fmt]["bytes"], 2), mb(last["formats"][fmt]["bytes"], 1),
                     f(last["formats"][fmt]["bytes_per_genotype"], 3),
                     op(first, fmt, "convert") + " / " + op(last, fmt, "convert") if fmt != "pvcf" else "(source)",
                     op(last, fmt, "region"), op(first, fmt, "samples") + " / " + op(last, fmt, "samples"),
                     op(last, fmt, "variant")])
    v["table:formats"] = table(
        ["Format", f"Size, {v['fmt_n_first']}", f"Size, {v['fmt_n_last']}", f"Bytes per genotype, {v['fmt_n_last']}",
         f"Convert (s), {v['fmt_n_first']} / {v['fmt_n_last']}", f"Region (s), {v['fmt_n_last']}",
         f"Few samples (s), {v['fmt_n_first']} / {v['fmt_n_last']}", f"One variant (s), {v['fmt_n_last']}"],
        rows, "lrrrrrrr")
    peak = {fmt: max(c["formats"][fmt][o]["peak_rss_mib"] for c in d["cohorts"]   # queries only
                     for o in ("region", "samples", "variant"))
            for fmt in FORMAT_NAMES}
    v["fmt_peak_pvcf"], v["fmt_peak_vcz"] = n(peak["pvcf"]), n(peak["vcz"])
    v["fmt_peak_convert"] = n(max(c["formats"][fmt]["convert"]["peak_rss_mib"] for c in d["cohorts"]
                                  for fmt in ("bgen", "pgen", "vcz")))
    g = d["growth_largest_over_smallest"]
    v["fmt_growth_cohort"] = f(g["cohort_samples"], 0)
    v["fmt_growth_pvcf_samples"] = f(g["pvcf"]["samples_wall"], 1)
    v["fmt_growth_bgen_bytes"] = f(g["bgen"]["bytes"], 1)
    v["fmt_growth_pvcf_bytes"] = f(g["pvcf"]["bytes"], 1)
    v["fmt_vcz_files"] = n(first["formats"]["vcz"]["files"])
    # where BGEN's bytes per genotype first falls below pVCF's
    cross = next((c["samples"] for c in d["cohorts"]
                  if c["formats"]["bgen"]["bytes_per_genotype"] < c["formats"]["pvcf"]["bytes_per_genotype"]), None)
    v["fmt_bgen_below_pvcf"] = n(cross) if cross else "never in this range"
    fit = d["linear_fit"]
    v["fmt_fit_vcz_convert"] = f(fit["vcz"]["convert"]["s_per_million_genotypes"], 3)
    v["fmt_fit_bgen_convert"] = f(fit["bgen"]["convert"]["s_per_million_genotypes"], 3)
    v["fmt_fit_pgen_convert"] = f(fit["pgen"]["convert"]["s_per_million_genotypes"], 3)
    v["fmt_vcz_floor"] = f(min(c["formats"]["vcz"]["variant"]["wall_s"] for c in d["cohorts"]), 1)
    v["fmt_pgen_samples_last"] = op(last, "pgen", "samples")
    v["fmt_pvcf_samples_last"] = op(last, "pvcf", "samples")
    v["fmt_conv_ratio_vcz_bgen"] = f(last["formats"]["vcz"]["convert"]["wall_s"]
                                     / last["formats"]["bgen"]["convert"]["wall_s"], 0)


def run_cost_values(v: dict) -> None:
    stages = RES / "pipeline_info" / "stages_clean_run_per_stage.tsv"
    if stages.exists():
        s = pd.read_csv(stages, sep="\t")
        trace = pd.read_csv(RES / "pipeline_info" / "trace_clean_run.tsv", sep="\t")
        # The only failures allowed are timed tasks whose repeats disagreed (exit 3, bin/bench_repeat.sh) and whose
        # retry completed; the text below states how many there were.
        done = trace[trace["status"].eq("COMPLETED")]
        redone = trace[~trace["status"].eq("COMPLETED")]
        retried = redone["status"].eq("FAILED") & redone["exit"].astype(str).eq("3") & redone["name"].isin(done["name"])
        if not retried.all():
            sys.exit("the clean run's trace has tasks that were cached, or failed other than as a retried timing")
        discarded = (
            f" {n(len(redone))} attempts at timed benchmark tasks were discarded because their repeats disagreed, and "
            "the pipeline ran those tasks again; the elapsed time includes the discarded attempts, the task time "
            "does not." if len(redone) else "")
        elapsed = pd.to_datetime(trace["complete"]).max() - pd.to_datetime(trace["submit"]).min()
        hours, minutes = divmod(round(elapsed.total_seconds() / 60), 60)
        local = re.search(r"local\s*\{([^}]*)\}", (ROOT / "nextflow.config").read_text()).group(1)
        cpus = re.search(r"executor\.cpus\s*=\s*(\d+)", local).group(1)
        mem = re.search(r"executor\.memory\s*=\s*(\d+)\.GB", local).group(1)
        v["table:local_run"] = (
            f"The whole pipeline ran in {hours} h {minutes:02d} min ({n(len(done))} tasks), with Nextflow allowed "
            f"{cpus} CPUs and {mem} GB of memory.{discarded} Task time is the sum over a stage's tasks, which overlap:\n\n"
            + table(["Stage", "Tasks", "Task time (min)", "Peak memory of one task (GB)"], [
                [f"`{r.stage}`", n(r.tasks), f(r.total_task_wall_s / 60, 1), f(r.peak_rss_gb, 1)]
                for r in s.itertuples()]))
    else:
        v["table:local_run"] = pending("one uninterrupted run from an empty work directory on the laptop, "
                                       "whose trace gives each stage's runtime and peak memory.")
    cloud = RES / "cloud" / "azure_run.json"
    if cloud.exists():
        c = json.loads(cloud.read_text())
        v["cloud_run"] = c["summary_markdown"]
    else:
        v["cloud_run"] = pending("the `azurebatch` profile's run on Azure Batch: wall time, cost and the Nextflow "
                                 "report, then the teardown check.")


def render() -> str:
    v: dict[str, str] = {}
    for fn in (simulation_values, qc_values, release_values, imputation_values, format_values, run_cost_values):
        fn(v)
    v["policy_url"] = re.search(r"policy_url\s*=\s*'([^']+)'", (ROOT / "nextflow.config").read_text()).group(1)
    text = TEMPLATE.read_text()
    used = set(re.findall(r"\{\{([^{}]+)\}\}", text))
    unknown = sorted(used - v.keys())
    unused = sorted(v.keys() - used)
    if unknown or unused:
        sys.exit(f"template and values disagree: unknown {unknown}, unused {unused}")
    return re.sub(r"\{\{([^{}]+)\}\}", lambda m: v[m.group(1)], text)


def main() -> None:
    FIGURES.mkdir(parents=True, exist_ok=True)
    for name, src in FIGURE_SOURCES.items():
        shutil.copyfile(RES / src, FIGURES / name)
    (ROOT / "README.md").write_text(render())
    print(f"wrote README.md and {len(FIGURE_SOURCES)} figures in docs/figures/")


if __name__ == "__main__":
    main()
