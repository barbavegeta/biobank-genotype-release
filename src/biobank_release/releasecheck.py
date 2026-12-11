"""Release validation. Every check must pass before a release is published; any failure fails the pipeline.

Inputs besides the assembled release directory are small per-region dumps written by the tools that own each format
(bin/genotype_digest.sh, bin/bgen_genotypes.sh): for the pVCF, the BGEN (read back with bgenix) and the QC'd
delivery subset to the released wells, a SHA-256 of the full genotype table plus genotype counts. Equal digests
mean identical variants, alleles, genotypes and sample order.

Checks
  files        every manifest entry exists with the recorded size and SHA-256; no file is missing from the manifest
  genotypes    per region, pVCF == BGEN == QC'd delivery (digest and counts); only 0/0, 0/1, 1/1 or ./. calls
  samples      identical sample order in every pVCF, BGEN, the .sample file and the QC metrics; IDs unique; PID order
  eligibility  every released participant passed sample QC and had not withdrawn by the freeze; none is missing
  variants     IDs are CHR:POS:REF:ALT and unique; numeric chromosome notation (except X)
  regions      regions tile each chromosome from 0 to its length with no gaps or overlaps; every variant lies in its
               region; regions without variants have no files; per-chromosome totals equal the QC'd delivery
  formats      pVCF has GT as its only FORMAT field, no INFO, QUAL '.', FILTER PASS and GRCh38 contig lengths;
               BGEN is v1.2 layout 2 with sample IDs
  privacy      no lab barcode or 1000 Genomes sample ID appears in any release file or header
"""

from __future__ import annotations

import gzip
import json
import re
from pathlib import Path

import pandas as pd

from .release import _bool, withdrawn_by
from .releasedocs import read_bgen_header, sha256

KGP_ID = re.compile(r"\b(?:HG|NA)\d{5}\b")
MAX_LISTED = 20


def _result(failures: list[str], **summary) -> dict:
    return {"passed": not failures, "n_failures": len(failures), "failures": failures[:MAX_LISTED], **summary}


def _read_lines(path: Path) -> list[str]:
    return path.read_text().split()


def _digest(path: Path) -> dict:
    return pd.read_csv(path, sep="\t", dtype={"sha256": str}).iloc[0].to_dict()


# ----------------------------------------------------------------------------------------------- checks

def check_files(release_dir: Path) -> dict:
    m = pd.read_csv(release_dir / "manifest.tsv", sep="\t", dtype={"sha256": str})
    on_disk = {p.relative_to(release_dir).as_posix() for p in release_dir.rglob("*") if p.is_file()} - {"manifest.tsv"}
    failures = [f"not in manifest: {p}" for p in sorted(on_disk - set(m["path"]))]
    for row in m.itertuples():
        p = release_dir / row.path
        if not p.is_file():
            failures.append(f"missing: {row.path}")
        elif p.stat().st_size != row.bytes:
            failures.append(f"size mismatch: {row.path}")
        elif sha256(p) != row.sha256:
            failures.append(f"checksum mismatch: {row.path}")
    return _result(failures, files=int(len(m)))


def check_genotypes(regions: list[str], dumps: Path) -> dict:
    failures, totals = [], {}
    for region in regions:
        d = {k: _digest(dumps / f"{region}.{k}.digest") for k in ("pvcf", "bgen", "source")}
        for other in ("bgen", "source"):
            if d[other] != d["pvcf"]:
                failures.append(f"{region}: pVCF and {other} genotypes differ")
        if d["pvcf"]["n_other"]:
            failures.append(f"{region}: {d['pvcf']['n_other']} calls that are not 0/0, 0/1, 1/1 or ./.")
        for k, v in d["pvcf"].items():
            if k.startswith("n_"):
                totals[k] = totals.get(k, 0) + int(v)
    return _result(failures, **{f"genotypes_{k.removeprefix('n_')}" if k != "n_variants" else "variants": v
                                for k, v in totals.items()})


def check_samples(release_dir: Path, regions: list[str], dumps: Path, release_id: str) -> dict:
    sample_file = (release_dir / "samples" / f"array_{release_id}.sample").read_text().splitlines()
    sf = [line.split() for line in sample_file[2:]]
    reference = [row[0] for row in sf]
    metrics = pd.read_csv(release_dir / "samples" / "sample_qc_metrics.tsv", sep="\t", dtype={"pid": str})
    lists = {".sample ID_1": reference, ".sample ID_2": [row[1] for row in sf], "QC metrics": metrics["pid"].tolist()}
    for region in regions:
        lists[f"{region} pVCF"] = _read_lines(dumps / f"{region}.pvcf.samples.txt")
        lists[f"{region} BGEN (bgenix)"] = _read_lines(dumps / f"{region}.bgen.samples.txt")
        lists[f"{region} BGEN header"] = read_bgen_header(release_dir / "bgen" / f"{region}.bgen").sample_ids or []
    failures = [f"sample order differs from the .sample file: {name}" for name, ids in lists.items() if ids != reference]
    if len(set(reference)) != len(reference):
        failures.append("duplicate sample IDs")
    if reference != sorted(reference):
        failures.append("samples are not ordered by PID")
    return _result(failures, samples=len(reference), sample_lists_compared=len(lists))


def check_eligibility(released: list[str], sample_qc: pd.DataFrame, withdrawals: pd.DataFrame,
                      freeze_date: str) -> dict:
    qc = sample_qc.assign(participant_id=sample_qc["participant_id"].astype(str))
    ok = _bool(qc["is_participant"]) & ~_bool(qc["is_control"]) & ~_bool(qc["excluded"])
    passing = set(qc.loc[ok, "participant_id"])
    gone = withdrawn_by(withdrawals, freeze_date)
    rel = set(released)
    failures = [f"released but no well passed QC: {p}" for p in sorted(rel - passing)]
    failures += [f"released after withdrawing: {p}" for p in sorted(rel & gone)]
    failures += [f"passed QC, not withdrawn, but not released: {p}" for p in sorted(passing - gone - rel)]
    return _result(failures, released=len(rel), passing_qc=len(passing), withdrawn_by_freeze=len(gone))


def _sites(dumps: Path, region: str) -> pd.DataFrame:
    return pd.read_csv(dumps / f"{region}.pvcf.sites.tsv", sep="\t", header=None,
                       names=["chrom", "pos", "id", "ref", "alt"], dtype={"chrom": str, "id": str})


def check_variants(regions: list[str], dumps: Path, chroms: list[str]) -> dict:
    sites = pd.concat([_sites(dumps, r) for r in regions], ignore_index=True)
    expected = sites["chrom"] + ":" + sites["pos"].astype(str) + ":" + sites["ref"] + ":" + sites["alt"]
    failures = [f"ID is not CHR:POS:REF:ALT: {i}" for i in sites.loc[sites["id"] != expected, "id"]]
    failures += [f"duplicate variant ID: {i}" for i in sites.loc[sites["id"].duplicated(), "id"]]
    failures += [f"chromosome not in release notation: {c}" for c in sorted(set(sites["chrom"]) - set(chroms))]
    return _result(failures, variants=int(len(sites)))


def check_regions(release_dir: Path, dumps: Path, lengths: dict[str, int], source_counts: dict[str, int]) -> dict:
    bed = pd.read_csv(release_dir / "regions.bed", sep="\t", dtype={"#chrom": str})
    failures = []
    for chrom, length in lengths.items():
        b = bed[bed["#chrom"] == chrom].sort_values("start")
        if b.empty:
            failures.append(f"{chrom}: no regions")
            continue
        if b["start"].iloc[0] != 0 or b["end"].iloc[-1] != length:
            failures.append(f"{chrom}: regions span {b['start'].iloc[0]}-{b['end'].iloc[-1]}, chromosome is 0-{length}")
        gaps = b["start"].iloc[1:].to_numpy() != b["end"].iloc[:-1].to_numpy()
        failures += [f"{chrom}: gap or overlap before {r}" for r in b["region"].iloc[1:][gaps]]
        total = 0
        for r in b.itertuples(index=False):
            if r.n_variants == 0:
                files = [f for d in ("pvcf", "bgen") for f in (release_dir / d).glob(f"{r.region}.*")]
                if (r.pvcf, r.bgen) != (".", ".") or files:
                    failures.append(f"{r.region}: empty region with files")
                continue
            s = _sites(dumps, r.region)
            total += len(s)
            if len(s) != r.n_variants:
                failures.append(f"{r.region}: regions.bed says {r.n_variants} variants, file has {len(s)}")
            outside = s[(s["chrom"] != chrom) | (s["pos"] <= r.start) | (s["pos"] > r.end)]
            failures += [f"{r.region}: variant outside the region: {i}" for i in outside["id"]]
        if total != source_counts.get(chrom):
            failures.append(f"{chrom}: {total} variants released, QC'd delivery has {source_counts.get(chrom)}")
    return _result(failures, regions=int(len(bed)))


def check_formats(release_dir: Path, regions: list[str], dumps: Path, lengths: dict[str, int],
                  n_samples: int) -> dict:
    failures = []
    for region in regions:
        header = (dumps / f"{region}.pvcf.header.txt").read_text().splitlines()
        fmt = [h for h in header if h.startswith("##FORMAT=")]
        if len(fmt) != 1 or not fmt[0].startswith("##FORMAT=<ID=GT,"):
            failures.append(f"{region}: FORMAT fields are not GT only")
        contigs = dict(re.findall(r"^##contig=<ID=([^,>]+),length=(\d+)", "\n".join(header), flags=re.M))
        for chrom, length in contigs.items():
            if lengths.get(chrom) != int(length):
                failures.append(f"{region}: contig {chrom} length {length}, GRCh38 has {lengths.get(chrom)}")
        if not contigs:
            failures.append(f"{region}: no contig lengths in the header")
        if any(h.startswith("##INFO=") for h in header):
            failures.append(f"{region}: INFO fields defined in the header")
        columns = (dumps / f"{region}.pvcf.columns.txt").read_text().splitlines()
        if columns != [".\tPASS\t."]:
            failures.append(f"{region}: QUAL/FILTER/INFO values other than '. PASS .': {columns[:3]}")
        h = read_bgen_header(release_dir / "bgen" / f"{region}.bgen")
        if h.layout != 2 or h.sample_ids is None:
            failures.append(f"{region}: BGEN is not v1.2 layout 2 with sample identifiers")
        if h.n_samples != n_samples or h.n_variants != len(_sites(dumps, region)):
            failures.append(f"{region}: BGEN header counts differ from the pVCF")
    return _result(failures)


def _text_of(path: Path) -> str:
    if path.name.endswith(".vcf.gz"):
        out = []
        with gzip.open(path, "rt") as fh:
            for line in fh:
                if not line.startswith("#"):
                    break
                out.append(line)
        return "".join(out)
    if path.suffix in (".bgen", ".bgi", ".tbi"):
        return ""
    return path.read_text()


def check_privacy(release_dir: Path, barcodes: set[str]) -> dict:
    failures = []
    for p in sorted(release_dir.rglob("*")):
        if not p.is_file():
            continue
        rel = p.relative_to(release_dir).as_posix()
        text = _text_of(p)
        if p.suffix == ".bgen":
            text = "\n".join(read_bgen_header(p).sample_ids or [])
        tokens = set(re.findall(r"[A-Za-z0-9_]+", text))
        hits = sorted(tokens & barcodes) + sorted(set(KGP_ID.findall(text)))
        failures += [f"{rel}: {h}" for h in hits]
    return _result(failures)


# ----------------------------------------------------------------------------------------------- driver

def validate(release_dir: Path, dumps: Path, source_counts: Path, sample_qc: Path, withdrawals: Path,
             freeze_date: str, fai: Path, chroms: list[str], release_id: str) -> dict:
    from .release import chrom_lengths_from_fai

    lengths = chrom_lengths_from_fai(fai, chroms)
    bed = pd.read_csv(release_dir / "regions.bed", sep="\t", dtype={"#chrom": str})
    regions = bed.loc[bed["n_variants"] > 0, "region"].tolist()   # regions with files
    counts = pd.read_csv(source_counts, sep="\t", header=None, names=["chrom", "n"], dtype={"chrom": str})
    qc = pd.read_csv(sample_qc, sep="\t", dtype={"participant_id": str, "barcode": str})
    wd = pd.read_csv(withdrawals, sep="\t", dtype={"participant_id": str})
    samples = check_samples(release_dir, regions, dumps, release_id)
    released = [line.split()[0] for line in
                (release_dir / "samples" / f"array_{release_id}.sample").read_text().splitlines()[2:]]
    checks = {
        "files": check_files(release_dir),
        "genotypes": check_genotypes(regions, dumps),
        "samples": samples,
        "eligibility": check_eligibility(released, qc, wd, freeze_date),
        "variants": check_variants(regions, dumps, chroms),
        "regions": check_regions(release_dir, dumps, lengths, dict(zip(counts["chrom"], counts["n"]))),
        "formats": check_formats(release_dir, regions, dumps, lengths, len(released)),
        "privacy": check_privacy(release_dir, set(qc["barcode"])),
    }
    return {"release_id": release_id, "freeze_date": freeze_date,
            "passed": all(c["passed"] for c in checks.values()), "checks": checks}


def write_report(report: dict, out: Path) -> None:
    out.write_text(json.dumps(report, indent=1, default=int) + "\n")
