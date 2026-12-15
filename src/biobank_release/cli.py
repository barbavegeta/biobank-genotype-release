"""Command-line entry point: `biobank-release <command>`."""

from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path


def _fetch(args: argparse.Namespace) -> None:
    from .fetch import fetch_all

    fetch_all(Path(args.sources), Path(args.raw_dir), only=args.only, segments=args.segments)


def _split(args: argparse.Namespace) -> None:
    import json

    import pandas as pd

    from .split import SplitConfig, apply_king_screen, assign_roles, load_samples, relationship_edges, summarise

    samples = load_samples(Path(args.ped_population), Path(args.pedigree))
    edges = relationship_edges(set(samples["sample"]), Path(args.ped_population), Path(args.pedigree),
                               Path(args.sample_info), Path(args.related))
    roles = assign_roles(samples, edges, SplitConfig(n_participants=args.n_participants, seed=args.seed))
    before = summarise(roles, edges)
    king = pd.read_csv(args.king, sep="\t").rename(columns={"#IID1": "IID1"})
    roles, acted = apply_king_screen(roles, king, args.king_threshold)
    after = summarise(roles, edges)
    roles.to_csv(args.out_roles, sep="\t", index=False)
    acted.to_csv(args.out_acted, sep="\t", index=False)
    # public 1000 Genomes labels for the reference panel only (no participant information)
    roles.loc[roles["role"] == "reference", ["sample", "pop", "superpop"]].to_csv(
        args.out_reference_samples, sep="\t", index=False)
    pairs = king.assign(r1=king["IID1"].map(dict(zip(roles["sample"], roles["role"]))),
                        r2=king["IID2"].map(dict(zip(roles["sample"], roles["role"]))))
    def side(r):
        return "participant" if str(r).startswith("participant") else "reference" if r == "reference" else "other"
    pairs["sides"] = [ "/".join(sorted((side(a), side(b)))) for a, b in zip(pairs["r1"], pairs["r2"])]
    Path(args.out_summary).write_text(json.dumps({
        "before_king_screen": before, "after_king_screen": after,
        "king_threshold": args.king_threshold, "king_pairs_reported": int(len(king)),
        "king_pairs_above_threshold_by_sides": pairs[pairs["KINSHIP"] > args.king_threshold]["sides"].value_counts().to_dict(),
        "reference_samples_dropped_by_king": int(len(acted))}, indent=1))


def _omni_bed(args: argparse.Namespace) -> None:
    from .arraysites import omni_to_bed, read_omni_sites

    Path(args.out).write_text(omni_to_bed(read_omni_sites(Path(args.omni_sites))))


def _match_sites(args: argparse.Namespace) -> None:
    import json

    from .arraysites import match_sites, read_lifted, read_omni_sites, read_panel_sites

    sites, summary = match_sites(read_omni_sites(Path(args.omni_sites)), read_lifted(Path(args.lifted)),
                                 read_panel_sites(Path(args.panel_sites)))
    sites.to_csv(args.out_sites, sep="\t", index=False)
    Path(args.out_summary).write_text(json.dumps(summary, indent=1))
    sites[["chrom", "pos"]].drop_duplicates().to_csv(args.out_targets, sep="\t", index=False, header=False)
    sites[["omni_chrom", "omni_pos"]].drop_duplicates().sort_values(["omni_chrom", "omni_pos"]).to_csv(
        args.out_omni_targets, sep="\t", index=False, header=False)


def _calibrate(args: argparse.Namespace) -> None:
    from .calibrate import run

    run(Path(args.sites), Path(args.omni_sites), Path(args.omni_gt), Path(args.omni_samples), Path(args.panel_sites),
        Path(args.panel_gt), Path(args.panel_samples), Path(args.sex), Path(args.out_dir),
        args.minor_set_max_an, args.major_set_max_an)


def _truth_matrix(args: argparse.Namespace) -> None:
    import numpy as np
    import pandas as pd

    from .calibrate import align_rows
    from .genotypes import read_gt_dump

    sites = pd.read_csv(args.sites, sep="\t", dtype={"omni_chrom": str})
    ids = Path(args.samples).read_text().split()
    dump_sites = pd.read_csv(args.dump_sites, sep="\t", header=None, names=["chrom", "pos", "ref", "alt"], dtype={"chrom": str})
    mat = read_gt_dump(Path(args.gt), len(ids))[align_rows(sites, dump_sites, ["chrom", "pos", "ref", "alt"])]
    np.save(args.out, mat)


def _simulate_plan(args: argparse.Namespace) -> None:
    import pandas as pd

    from .simulate import load_config, plan, write_plan

    cfg = load_config(Path(args.config))
    split = pd.read_csv(args.split, sep="\t", dtype={"sex": str})
    calib = pd.read_csv(args.calibration_samples, sep="\t")
    sites = pd.read_csv(args.sites, sep="\t", dtype={"omni_chrom": str, "multi_group": str}, keep_default_na=False)
    p = plan(split, cfg, calib["call_rate"].to_numpy(), sites)
    write_plan(p, Path(args.biobank_dir), Path(args.restricted_dir))
    keep = sorted(set(p.wells["dna"]))
    Path(args.out_truth_samples).write_text("\n".join(keep) + "\n")


def _simulate_plate(args: argparse.Namespace) -> None:
    import json

    import numpy as np
    import pandas as pd

    from .simulate import build_error_model, generate_plate, load_config

    cfg = load_config(Path(args.config))
    wells = pd.read_csv(args.wells, sep="\t", dtype={"dna_sex": str, "participant_id": str}, keep_default_na=False,
                        na_values={"discordance_target": [""], "missing_rate_target": [""]})
    wells = wells[wells["plate"] == args.plate]
    sites = pd.read_csv(args.sites, sep="\t", dtype={"omni_chrom": str, "multi_group": str}, keep_default_na=False)
    em = build_error_model(sites, pd.read_csv(args.site_errors, sep="\t"), json.loads(Path(args.error_model).read_text()),
                           cfg["error_model"]["site_discordance_prior_weight"])
    contigs = {l.split("\t")[0]: int(l.split("\t")[1]) for l in Path(args.fai).read_text().splitlines()}
    truth = np.load(args.truth)
    ids = Path(args.truth_samples).read_text().split()
    rep = generate_plate(wells, truth, ids, sites, em, cfg, contigs, Path(args.out_dir))
    rep.to_csv(args.out_report, sep="\t", index=False)


def _make_test_data(args: argparse.Namespace) -> None:
    import json

    from .testdata import generate

    print(json.dumps(generate(Path(args.out), seed=args.seed), indent=1))


def _trace_report(args: argparse.Namespace) -> None:
    from .trace import summarise

    per_process, per_stage = summarise(Path(args.trace))
    per_process.to_csv(args.out_prefix + "_per_process.tsv", sep="\t", index=False)
    per_stage.to_csv(args.out_prefix + "_per_stage.tsv", sep="\t", index=False)
    print(per_stage.to_string(index=False))


def _ingest_report(args: argparse.Namespace) -> None:
    import json

    import pandas as pd

    checks = pd.concat([pd.read_csv(f, sep="\t") for f in args.checks], ignore_index=True).sort_values("plate")
    per_chrom = {}
    for f in args.stats:
        chrom = Path(f).name.removeprefix("harmonised_").removesuffix(".harmonise.tsv")
        rows = [line.split("\t") for line in Path(f).read_text().strip().splitlines()]
        per_chrom[chrom] = {k: (int(v) if v.lstrip("-").isdigit() else v) for k, v in rows}
    report = {"delivery": {"plates": int(len(checks)), "vcf_files": int(checks["vcf_files"].sum()),
                           "missing_vcfs": int(checks["missing_vcfs"].sum()), "md5_failed": int(checks["md5_failed"].sum()),
                           "per_plate": checks.to_dict(orient="records")},
              "harmonisation": dict(sorted(per_chrom.items()))}
    Path(args.out).write_text(json.dumps(report, indent=1))


def _qc_samplesheet(args: argparse.Namespace) -> None:
    import pandas as pd

    from .qcrun import samplesheet, unique_participant_wells

    plating = pd.read_csv(args.plating, sep="\t", dtype={"participant_id": str})
    labs = [pd.read_csv(f, sep="\t", dtype={"chip_barcode": str}) for f in args.lab_reports]
    q = pd.read_csv(args.questionnaire, sep="\t")
    df = samplesheet(plating, labs, q)
    df.to_csv(args.out, sep="\t", index=False)
    Path(args.out_keep_unique).write_text("\n".join(unique_participant_wells(df)) + "\n")


def _qc_run(args: argparse.Namespace) -> None:
    from .qcrun import run

    run(args)


def _qc_score(args: argparse.Namespace) -> None:
    from .qcscore import run

    run(Path(args.sample_qc), Path(args.plate_qc), Path(args.truth_wells), Path(args.truth), Path(args.ingest_report),
        Path(args.out_dir))


def _release_samples(args: argparse.Namespace) -> None:
    import json

    import pandas as pd

    from .release import (chrom_lengths_from_fai, count_variants, pvcf_header, release_samples, sample_file,
                          sample_qc_metrics, tile_regions)

    qc = pd.read_csv(args.sample_qc, sep="\t", dtype={"participant_id": str, "barcode": str})
    wd = pd.read_csv(args.withdrawals, sep="\t", dtype={"participant_id": str})
    rel, counts = release_samples(qc, wd, args.freeze_date)
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    lengths = chrom_lengths_from_fai(Path(args.fai), args.chroms)
    positions = pd.concat([pd.read_csv(f, sep="\t", header=None, names=["chrom", "pos"], dtype={"chrom": str})
                           for f in args.positions], ignore_index=True)
    regions = count_variants(tile_regions(lengths, args.region_size_bp, args.release_id), positions)
    regions.to_csv(out / "regions.tsv", sep="\t", index=False)
    pids = rel["participant_id"].tolist()
    for chrom, length in lengths.items():
        (out / f"pvcf_header_{chrom}.txt").write_text(
            pvcf_header(chrom, length, pids, args.release_id, args.freeze_date))
    (out / "barcodes.txt").write_text("".join(f"{b}\n" for b in rel["barcode"]))
    rel[["barcode", "participant_id"]].to_csv(out / "release_wells.tsv", sep="\t", index=False)  # restricted
    pd.DataFrame({"#IID": pids, "SEX": "NA"}).to_csv(out / "plink.psam", sep="\t", index=False)
    (out / f"array_{args.release_id}.sample").write_text(sample_file(rel))
    sample_qc_metrics(rel).to_csv(out / "sample_qc_metrics.tsv", sep="\t", index=False)
    (out / "release_counts.json").write_text(json.dumps(counts, indent=1) + "\n")


def _release_assemble(args: argparse.Namespace) -> None:
    from .releasedocs import assemble

    assemble(Path(args.out_dir), Path(args.regions), Path(args.staged_dir), Path(args.sample_file),
             Path(args.metrics), Path(args.counts), Path(args.qc_summary), args.release_id, args.freeze_date,
             args.policy_url, args.region_size_bp)


def _release_validate(args: argparse.Namespace) -> None:
    from .releasecheck import validate, write_report

    report = validate(Path(args.release_dir), Path(args.dumps), Path(args.source_counts), Path(args.sample_qc),
                      Path(args.withdrawals), args.freeze_date, Path(args.fai), args.chroms, args.release_id)
    write_report(report, Path(args.out))
    for name, check in report["checks"].items():
        logging.info("%-12s %s%s", name, "PASS" if check["passed"] else "FAIL",
                     "" if check["passed"] else f" ({check['n_failures']}): {check['failures'][:3]}")
    if not report["passed"]:
        sys.exit(1)


def _release_subset_bgen(args: argparse.Namespace) -> None:
    from .bgensubset import subset_bgen

    keep = [line.split()[0] for line in Path(args.sample_file).read_text().splitlines()[2:]]
    stats = subset_bgen(Path(args.src), Path(args.dst), keep)
    logging.info("%s: %d variants, %d -> %d samples", args.src, stats["variants"], stats["samples_in"],
                 stats["samples_out"])


def _release_compare(args: argparse.Namespace) -> None:
    from .releasecompare import compare, write_comparison

    report = compare(Path(args.full), Path(args.full_dumps), Path(args.incremental), Path(args.incremental_dumps))
    write_comparison(report, Path(args.out))


def _scaling_samples(args: argparse.Namespace) -> None:
    import pandas as pd

    from .scaling import scale_samples

    wells = pd.read_csv(args.sample_qc, sep="\t", usecols=["barcode"])["barcode"].tolist()
    releases = {name: (Path(getattr(args, f"{name}_barcodes")).read_text().split(),
                       Path(getattr(args, f"{name}_header")).read_text().splitlines(keepends=True))
                for name in ("previous", "next")}
    counts = scale_samples(wells, releases, args.copies, args.seed, Path(args.out_dir))
    logging.info("cohort x%d: %s", args.copies, counts)


def _scaling_compare(args: argparse.Namespace) -> None:
    import json

    from .scaling import compare_builds

    row = compare_builds(args.copies, Path(args.full_vcf), Path(args.full_bgen), Path(args.incremental_vcf),
                         Path(args.incremental_bgen))
    Path(args.out).write_text(json.dumps(row, indent=1) + "\n")


def _scaling_summary(args: argparse.Namespace) -> None:
    import json

    import pandas as pd

    from .scaling import summarise

    times = pd.concat([pd.read_csv(f, sep="\t", names=["copies", "release", "path", "step", "repeat", "seconds"])
                       for f in args.times], ignore_index=True)
    compares = pd.DataFrame([json.loads(Path(f).read_text()) for f in args.compares])
    cohorts = pd.DataFrame([json.loads(Path(f).read_text()) for f in args.cohorts])
    per_step, summary = summarise(times, compares, cohorts, args.region)
    per_step.to_csv(args.out_prefix + "_per_step.tsv", sep="\t", index=False)
    Path(args.out_prefix + ".json").write_text(json.dumps(summary, indent=1) + "\n")


def _impute_score(args: argparse.Namespace) -> None:
    import json

    import pandas as pd

    from .impute import read_sample_file, score_chromosome

    samples = read_sample_file(Path(args.sample_file))
    link = pd.read_csv(args.linkage, sep="\t", usecols=["participant_id", "superpop"])
    samples = samples.merge(link, left_on="pid", right_on="participant_id", how="left", validate="1:1")
    if samples["superpop"].isna().any():
        raise SystemExit("released participants without a linkage entry")
    result, table = score_chromosome(args.chrom, Path(args.dosage), Path(args.variants), Path(args.truth),
                                     Path(args.reference_ac), samples)
    Path(args.out_prefix + ".json").write_text(json.dumps(result, indent=1) + "\n")
    table.to_csv(args.out_prefix + ".variants.tsv.gz", sep="\t", index=False)
    logging.info("chr%s: %s", args.chrom, result["counts"])


def _impute_score_summary(args: argparse.Namespace) -> None:
    import json

    from .impute import summarise_scores
    from .imputeplots import accuracy_by_maf, calibration

    out = Path(args.out_dir)
    s = summarise_scores([Path(f) for f in args.sums], [Path(f) for f in args.variants])
    tables = s.pop("_tables")
    r = args.release_id
    tables["aggregate_r2"].to_csv(out / f"imputation_r2_by_maf_{r}.tsv", sep="\t", index=False)
    tables["calibration_by_dr2"].to_csv(out / f"imputation_calibration_by_dr2_{r}.tsv", sep="\t", index=False)
    tables["calibration_by_maf"].to_csv(out / f"imputation_calibration_by_maf_{r}.tsv", sep="\t", index=False)
    (out / f"imputation_accuracy_{r}.json").write_text(json.dumps(s, indent=1) + "\n")
    accuracy_by_maf(tables["aggregate_r2"], s["participants"], out / f"imputation_r2_by_maf_{r}.png")
    calibration(tables["calibration_by_dr2"], out / f"imputation_calibration_{r}.png")


def _impute_write_bgen(args: argparse.Namespace) -> None:
    from .impute import read_sample_file, write_bgen

    order = Path(args.order).read_text().split()
    counts = write_bgen(Path(args.gp), Path(args.ds), Path(args.variants), order,
                        read_sample_file(Path(args.sample_file)), Path(args.out))
    logging.info("%s: %s", args.out, counts)


def _impute_assemble(args: argparse.Namespace) -> None:
    from .impute import assemble

    counts = assemble(Path(args.staged_dir), [Path(f) for f in args.stats], [Path(f) for f in args.beagle_logs],
                      [Path(f) for f in args.reference_ac], Path(args.release_dir), args.release_id, args.freeze_date,
                      args.seed, args.threads, Path(args.out_dir))
    logging.info("imputed %s: %s", args.release_id, counts["per_chromosome"])


def _impute_validate(args: argparse.Namespace) -> None:
    import json

    from .impute import validate

    report = validate(Path(args.imputed_dir), [Path(f) for f in args.dosage], [Path(f) for f in args.readback],
                      Path(args.release_dir), args.release_id)
    Path(args.out).write_text(json.dumps(report, indent=1) + "\n")
    for name, c in report["checks"].items():
        logging.info("%s: %s", name, "passed" if c["passed"] else f"FAILED {c['failures'][:3]}")
    if not report["passed"]:
        sys.exit(1)


def _formats_tasks(args: argparse.Namespace) -> None:
    from .formatbench import make_tasks

    tasks = make_tasks(Path(args.vcf), args.copies, args.span, args.window_bp, args.samples, args.seed,
                       Path(args.out_dir))
    logging.info("cohort x%d: %s", args.copies, tasks)


def _formats_check(args: argparse.Namespace) -> None:
    import json

    from .formatbench import FORMATS, QUERIES, check_answers

    answers = {(f, q): Path(args.answers_dir) / f"{f}_{q}.out" for f in FORMATS for q in QUERIES}
    result = check_answers(Path(args.tasks_dir), answers)
    Path(args.out).write_text(json.dumps(result, indent=1) + "\n")
    for q, per_format in result["agree"].items():
        logging.info("%s: %s", q, per_format)
    if not result["all_agree"]:
        sys.exit(1)


def _formats_summary(args: argparse.Namespace) -> None:
    import json

    import pandas as pd

    from .formatbench import TIME_COLUMNS, summarise
    from .formatplots import queries, size_and_conversion

    times = pd.concat([pd.read_csv(f, sep="\t", names=TIME_COLUMNS) for f in args.times], ignore_index=True)
    sizes = pd.concat([pd.read_csv(f, sep="\t", names=["copies", "format", "bytes", "files"]) for f in args.sizes],
                      ignore_index=True)
    checks = [json.loads(Path(f).read_text()) for f in args.checks]
    per_op, summary = summarise(times, sizes, checks, args.region)
    out, r = Path(args.out_dir), args.release_id
    out.mkdir(parents=True, exist_ok=True)
    per_op.to_csv(out / f"formats_{r}_per_operation.tsv", sep="\t", index=False)
    (out / f"formats_{r}.json").write_text(json.dumps(summary, indent=1) + "\n")
    size_rows = pd.DataFrame([{"samples": c["samples"], "format": f, "bytes_per_genotype": v["bytes_per_genotype"]}
                              for c in summary["cohorts"] for f, v in c["formats"].items()])
    note = (f"{summary['region']}: {summary['cohorts'][0]['variants']:,} variants; the smallest cohort is the "
            f"release's own file. Single-threaded tools, warm page cache, median of {summary['repeats']} runs.")
    size_and_conversion(per_op, size_rows, note, out / f"formats_size_{r}.png")
    queries(per_op, note, out / f"formats_queries_{r}.png")


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(prog="biobank-release", description=__doc__)
    parser.add_argument("-v", "--verbose", action="store_true")
    sub = parser.add_subparsers(dest="command", required=True)

    p = sub.add_parser("fetch", help="download and verify the raw inputs in config/sources.yaml")
    p.add_argument("--sources", default="config/sources.yaml")
    p.add_argument("--raw-dir", default="data/raw")
    p.add_argument("--only", nargs="*", help="source ids to fetch (default: all)")
    p.add_argument("--segments", type=int, default=8, help="parallel range requests per file")
    p.set_defaults(func=_fetch)

    p = sub.add_parser("split", help="participant / reference split with KING screen")
    for a in ("ped-population", "pedigree", "sample-info", "related", "king", "out-roles", "out-acted", "out-summary",
              "out-reference-samples"):
        p.add_argument(f"--{a}", required=True)
    p.add_argument("--n-participants", type=int, default=940)
    p.add_argument("--seed", type=int, default=20261207)
    p.add_argument("--king-threshold", type=float, default=0.0884)
    p.set_defaults(func=_split)

    p = sub.add_parser("omni-bed", help="Omni GRCh37 sites -> BED6 for liftOver")
    p.add_argument("--omni-sites", required=True)
    p.add_argument("--out", required=True)
    p.set_defaults(func=_omni_bed)

    p = sub.add_parser("match-sites", help="match lifted Omni sites to the GRCh38 panel")
    for a in ("omni-sites", "lifted", "panel-sites", "out-sites", "out-summary", "out-targets", "out-omni-targets"):
        p.add_argument(f"--{a}", required=True)
    p.set_defaults(func=_match_sites)

    p = sub.add_parser("calibrate", help="array-vs-WGS error model")
    for a in ("sites", "omni-sites", "omni-gt", "omni-samples", "panel-sites", "panel-gt", "panel-samples", "sex", "out-dir"):
        p.add_argument(f"--{a}", required=True)
    p.add_argument("--minor-set-max-an", type=int, default=354, help="2 x samples in the smaller merged set (Sanger: 177)")
    p.add_argument("--major-set-max-an", type=int, default=4282, help="2 x samples in the larger merged set (Broad: 2,141)")
    p.set_defaults(func=_calibrate)

    p = sub.add_parser("truth-matrix", help="GT dump -> dosage matrix aligned to the array sites (.npy)")
    for a in ("sites", "samples", "dump-sites", "gt", "out"):
        p.add_argument(f"--{a}", required=True)
    p.set_defaults(func=_truth_matrix)

    p = sub.add_parser("simulate-plan", help="plate layout, IDs, injected problems, ground truth")
    for a in ("split", "config", "calibration-samples", "sites", "biobank-dir", "restricted-dir", "out-truth-samples"):
        p.add_argument(f"--{a}", required=True)
    p.set_defaults(func=_simulate_plan)

    p = sub.add_parser("simulate-plate", help="write one plate of single-sample VCFs + lab QC report")
    for a in ("wells", "plate", "sites", "site-errors", "error-model", "config", "fai", "truth", "truth-samples",
              "out-dir", "out-report"):
        p.add_argument(f"--{a}", required=True)
    p.set_defaults(func=_simulate_plate)

    p = sub.add_parser("make-test-data", help="tiny synthetic 1000G-like inputs for the test profile")
    p.add_argument("--out", default="tests/data")
    p.add_argument("--seed", type=int, default=7)
    p.set_defaults(func=_make_test_data)

    p = sub.add_parser("ingest-report", help="summarise delivery checks and harmonisation counts")
    p.add_argument("--checks", nargs="+", required=True)
    p.add_argument("--stats", nargs="+", required=True)
    p.add_argument("--out", required=True)
    p.set_defaults(func=_ingest_report)

    p = sub.add_parser("qc-samplesheet", help="well table from lab QC reports, plating record and questionnaire")
    p.add_argument("--plating", required=True)
    p.add_argument("--lab-reports", nargs="+", required=True)
    p.add_argument("--questionnaire", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--out-keep-unique", required=True)
    p.set_defaults(func=_qc_samplesheet)

    p = sub.add_parser("qc-run", help="sample QC under the release policy (tables, summary, figures)")
    p.add_argument("--samplesheet", required=True)
    p.add_argument("--sites", nargs="+", required=True)
    p.add_argument("--gt", nargs="+", required=True)
    p.add_argument("--samples", nargs="+", required=True)
    for a in ("giab", "sexcheck", "het", "kin0", "hardy-auto", "hardy-x", "ref-proj", "study-proj", "reference-labels",
              "out-dir"):
        p.add_argument(f"--{a}", required=True)
    p.add_argument("--bed", nargs="+", required=True)
    p.add_argument("--tga-range", nargs=2, type=float, default=[0.7, 1.3])
    p.add_argument("--female-max-f", type=float, default=0.5, help="chrX F below this: female")
    p.add_argument("--male-min-f", type=float, default=0.8, help="chrX F above this: male (PLINK default 0.8)")
    p.set_defaults(func=_qc_run)

    p = sub.add_parser("qc-score", help="score sample QC against the hidden simulation ground truth")
    for a in ("sample-qc", "plate-qc", "truth-wells", "truth", "ingest-report", "out-dir"):
        p.add_argument(f"--{a}", required=True)
    p.set_defaults(func=_qc_score)

    p = sub.add_parser("release-samples", help="released samples, regions, pVCF headers and sample files")
    for a in ("sample-qc", "withdrawals", "freeze-date", "fai", "release-id", "out-dir"):
        p.add_argument(f"--{a}", required=True)
    p.add_argument("--positions", nargs="+", required=True, help="CHROM<TAB>POS of the delivered variants")
    p.add_argument("--chroms", nargs="+", default=["20", "X"])
    p.add_argument("--region-size-bp", type=int, required=True)
    p.set_defaults(func=_release_samples)

    p = sub.add_parser("release-assemble", help="release layout, regional index, manifest, dictionary, notes")
    for a in ("regions", "staged-dir", "sample-file", "metrics", "counts", "qc-summary", "release-id", "freeze-date",
              "policy-url", "out-dir"):
        p.add_argument(f"--{a}", required=True)
    p.add_argument("--region-size-bp", type=int, required=True)
    p.set_defaults(func=_release_assemble)

    p = sub.add_parser("release-validate", help="validate an assembled release; exit 1 on any failure")
    for a in ("release-dir", "dumps", "source-counts", "sample-qc", "withdrawals", "freeze-date", "fai", "release-id",
              "out"):
        p.add_argument(f"--{a}", required=True)
    p.add_argument("--chroms", nargs="+", default=["20", "X"])
    p.set_defaults(func=_release_validate)

    p = sub.add_parser("release-subset-bgen", help="remove samples from a release BGEN without re-encoding")
    for a in ("src", "dst", "sample-file"):
        p.add_argument(f"--{a}", required=True)
    p.set_defaults(func=_release_subset_bgen)

    p = sub.add_parser("release-compare", help="compare a full rebuild and an incremental update of a release")
    for a in ("full", "full-dumps", "incremental", "incremental-dumps", "out"):
        p.add_argument(f"--{a}", required=True)
    p.set_defaults(func=_release_compare)

    p = sub.add_parser("scaling-samples", help="sample lists for a cohort of k copies of the delivery")
    for a in ("sample-qc", "previous-barcodes", "previous-header", "next-barcodes", "next-header", "out-dir"):
        p.add_argument(f"--{a}", required=True)
    p.add_argument("--copies", type=int, required=True)
    p.add_argument("--seed", type=int, required=True)
    p.set_defaults(func=_scaling_samples)

    p = sub.add_parser("scaling-compare", help="compare the next release's two builds at one cohort size")
    for a in ("full-vcf", "full-bgen", "incremental-vcf", "incremental-bgen", "out"):
        p.add_argument(f"--{a}", required=True)
    p.add_argument("--copies", type=int, required=True)
    p.set_defaults(func=_scaling_compare)

    p = sub.add_parser("scaling-summary", help="timings of both builds across cohort sizes")
    p.add_argument("--times", nargs="+", required=True)
    p.add_argument("--compares", nargs="+", required=True)
    p.add_argument("--cohorts", nargs="+", required=True)
    p.add_argument("--region", required=True)
    p.add_argument("--out-prefix", required=True)
    p.set_defaults(func=_scaling_summary)

    p = sub.add_parser("impute-score", help="accuracy of one imputed chromosome against the true genotypes")
    for a in ("chrom", "dosage", "variants", "truth", "reference-ac", "linkage", "sample-file", "out-prefix"):
        p.add_argument(f"--{a}", required=True)
    p.set_defaults(func=_impute_score)

    p = sub.add_parser("impute-score-summary", help="imputation accuracy and calibration tables and figures")
    p.add_argument("--sums", nargs="+", required=True)
    p.add_argument("--variants", nargs="+", required=True)
    for a in ("release-id", "out-dir"):
        p.add_argument(f"--{a}", required=True)
    p.set_defaults(func=_impute_score_summary)

    p = sub.add_parser("impute-write-bgen", help="BGEN v1.2 (8 bits, unphased) from Beagle's genotype probabilities")
    for a in ("gp", "ds", "variants", "order", "sample-file", "out"):
        p.add_argument(f"--{a}", required=True)
    p.set_defaults(func=_impute_write_bgen)

    p = sub.add_parser("impute-assemble", help="lay out the imputed release with manifest, dictionary and notes")
    for a in ("staged-dir", "release-dir", "release-id", "freeze-date", "out-dir"):
        p.add_argument(f"--{a}", required=True)
    for a in ("stats", "beagle-logs", "reference-ac"):
        p.add_argument(f"--{a}", nargs="+", required=True)
    p.add_argument("--seed", type=int, required=True)
    p.add_argument("--threads", type=int, required=True)
    p.set_defaults(func=_impute_assemble)

    p = sub.add_parser("impute-validate", help="validate the imputed release; exits 1 on any failure")
    for a in ("imputed-dir", "release-dir", "release-id", "out"):
        p.add_argument(f"--{a}", required=True)
    p.add_argument("--dosage", nargs="+", required=True)
    p.add_argument("--readback", nargs="+", required=True)
    p.set_defaults(func=_impute_validate)

    p = sub.add_parser("formats-tasks", help="format benchmark: the three queries for one cohort and their answers")
    for a in ("vcf", "span", "out-dir"):
        p.add_argument(f"--{a}", required=True)
    for a in ("copies", "window-bp", "samples", "seed"):
        p.add_argument(f"--{a}", type=int, required=True)
    p.set_defaults(func=_formats_tasks)

    p = sub.add_parser("formats-check", help="format benchmark: every format's answers; exits 1 on any mismatch")
    for a in ("tasks-dir", "answers-dir", "out"):
        p.add_argument(f"--{a}", required=True)
    p.set_defaults(func=_formats_check)

    p = sub.add_parser("formats-summary", help="format benchmark: sizes, timings and memory across cohort sizes")
    for a in ("times", "sizes", "checks"):
        p.add_argument(f"--{a}", nargs="+", required=True)
    for a in ("region", "release-id", "out-dir"):
        p.add_argument(f"--{a}", required=True)
    p.set_defaults(func=_formats_summary)

    p = sub.add_parser("trace-report", help="runtime and peak memory per stage from a Nextflow trace")
    p.add_argument("--trace", required=True)
    p.add_argument("--out-prefix", required=True)
    p.set_defaults(func=_trace_report)

    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.DEBUG if args.verbose else logging.INFO,
                        format="%(asctime)s %(levelname)s %(message)s", stream=sys.stderr)
    args.func(args)


if __name__ == "__main__":
    main()
