"""Compare two builds of the same release (full rebuild and incremental update), both already validated.

Files are compared byte for byte through their manifest checksums. Where bytes differ, the genotype digests written
for validation (pVCF read with bcftools, BGEN read back with bgenix) show whether the genotypes still agree.
"""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd


def _manifest(release_dir: Path) -> pd.Series:
    m = pd.read_csv(release_dir / "manifest.tsv", sep="\t", dtype={"sha256": str})
    return m.set_index("path")["sha256"]


def _digest(dumps: Path, region: str, kind: str) -> dict:
    return pd.read_csv(dumps / f"{region}.{kind}.digest", sep="\t", dtype={"sha256": str}).iloc[0].to_dict()


def compare(full: Path, full_dumps: Path, incremental: Path, incremental_dumps: Path) -> dict:
    a, b = _manifest(full), _manifest(incremental)
    paths = sorted(set(a.index) | set(b.index))
    only = [p for p in paths if p not in a.index or p not in b.index]
    same = [p for p in paths if p in a.index and p in b.index and a[p] == b[p]]
    differ = [p for p in paths if p in a.index and p in b.index and a[p] != b[p]]
    bed = pd.read_csv(full / "regions.bed", sep="\t", dtype={"#chrom": str})
    regions = bed.loc[bed["n_variants"] > 0, "region"].tolist()
    genotype_mismatch = [f"{r} {k}" for r in regions for k in ("pvcf", "bgen")
                         if _digest(full_dumps, r, k) != _digest(incremental_dumps, r, k)]
    by_type = {}
    for p in paths:
        kind = ("pvcf" if p.endswith(".vcf.gz") else "pvcf_index" if p.endswith(".tbi") else
                "bgen" if p.endswith(".bgen") else "bgen_index" if p.endswith(".bgi") else p)
        t = by_type.setdefault(kind, {"files": 0, "byte_identical": 0})
        t["files"] += 1
        t["byte_identical"] += p in same
    return {
        "files_compared": len(paths),
        "byte_identical": len(same),
        "byte_different": differ,
        "only_in_one_build": only,
        "by_file_type": by_type,
        "regions_compared": len(regions),
        "genotype_identical": not genotype_mismatch and not only,
        "genotype_mismatches": genotype_mismatch,
    }


def write_comparison(report: dict, out: Path) -> None:
    out.write_text(json.dumps(report, indent=1) + "\n")
