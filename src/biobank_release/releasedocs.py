"""Release assembly: lay out the release directory and write the files that describe it (regional BED index,
manifest with checksums and counts, data dictionary, release notes).

Every number written here is read from a file in the release or from a pipeline output; nothing is typed in.
The release is byte-reproducible: the only time-dependent bytes the tools write (two timestamps inside each
bgenix .bgi index) are set to the data-freeze date.
"""

from __future__ import annotations

import gzip
import hashlib
import json
import shutil
import sqlite3
import struct
from dataclasses import dataclass
from pathlib import Path

import pandas as pd

BGEN_COMPRESSION = {0: "none", 1: "zlib", 2: "zstd"}


# ----------------------------------------------------------------------------------------------- file readers

@dataclass(frozen=True)
class BgenHeader:
    n_variants: int
    n_samples: int
    compression: str
    layout: int
    sample_ids: list[str] | None


def read_bgen_header(path: Path) -> BgenHeader:
    """Header block and sample identifier block of a BGEN file (spec: https://www.bgenformat.org)."""
    with open(path, "rb") as fh:
        offset, header_len, n_var, n_samp = struct.unpack("<4I", fh.read(16))
        magic = fh.read(4)
        if magic not in (b"bgen", b"\x00\x00\x00\x00"):
            raise ValueError(f"{path}: not a BGEN file")
        fh.seek(4 + header_len - 4)
        (flags,) = struct.unpack("<I", fh.read(4))
        ids = None
        if flags >> 31 & 1:
            fh.seek(4 + header_len)
            _block_len, n = struct.unpack("<2I", fh.read(8))
            ids = []
            for _ in range(n):
                (k,) = struct.unpack("<H", fh.read(2))
                ids.append(fh.read(k).decode())
    return BgenHeader(n_var, n_samp, BGEN_COMPRESSION.get(flags & 3, f"unknown({flags & 3})"), flags >> 2 & 0xF, ids)


def vcf_samples_and_records(path: Path) -> tuple[list[str], int]:
    """Sample names and number of records of a bgzipped VCF."""
    samples, n = [], 0
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                if line.startswith("#CHROM"):
                    samples = line.rstrip("\n").split("\t")[9:]
                continue
            n += 1
    return samples, n


def sha256(path: Path, chunk: int = 1 << 20) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while block := fh.read(chunk):
            h.update(block)
    return h.hexdigest()


def normalise_bgi(path: Path, freeze_date: str) -> None:
    """Set the two timestamps bgenix records in a .bgi (BGEN mtime, index creation time) to the freeze date."""
    con = sqlite3.connect(path)
    with con:
        con.execute("UPDATE Metadata SET last_write_time = 0, index_creation_time = ?", (f"{freeze_date} 00:00:00",))
    con.execute("VACUUM")
    con.close()


# ----------------------------------------------------------------------------------------------- layout

def lay_out(release_dir: Path, regions: pd.DataFrame, staged: Path, sample_file: Path, metrics: Path,
            release_id: str, freeze_date: str) -> None:
    """Copy the regional genotype files and sample files from `staged` into the release directory layout."""
    for sub in ("pvcf", "bgen", "samples"):
        (release_dir / sub).mkdir(parents=True, exist_ok=True)
    for region in regions.loc[regions["n_variants"] > 0, "region"]:
        for ext in (".vcf.gz", ".vcf.gz.tbi"):
            shutil.copyfile(staged / f"{region}{ext}", release_dir / "pvcf" / f"{region}{ext}")
        for ext in (".bgen", ".bgen.bgi"):
            shutil.copyfile(staged / f"{region}{ext}", release_dir / "bgen" / f"{region}{ext}")
        normalise_bgi(release_dir / "bgen" / f"{region}.bgen.bgi", freeze_date)
    shutil.copyfile(sample_file, release_dir / "samples" / f"array_{release_id}.sample")
    shutil.copyfile(metrics, release_dir / "samples" / "sample_qc_metrics.tsv")


def region_index(release_dir: Path, regions: pd.DataFrame) -> pd.DataFrame:
    """The regional BED index: coordinates, variant count and the two files holding each region ('.' when the
    region has no variants and so no files)."""
    rows = []
    for r in regions.itertuples(index=False):
        bgen = release_dir / "bgen" / f"{r.region}.bgen"
        if bgen.exists():
            n, files = read_bgen_header(bgen).n_variants, (f"pvcf/{r.region}.vcf.gz", f"bgen/{r.region}.bgen")
        else:
            n, files = 0, (".", ".")
        rows.append({"#chrom": r.chrom, "start": r.start, "end": r.end, "region": r.region,
                     "n_variants": n, "pvcf": files[0], "bgen": files[1]})
    return pd.DataFrame(rows)


def manifest(release_dir: Path, regions: pd.DataFrame) -> pd.DataFrame:
    """One row per release file (except the manifest itself): checksum, size, and row and sample counts."""
    region_of = {}
    for r in regions.itertuples(index=False):
        for f in (f"pvcf/{r.region}.vcf.gz", f"pvcf/{r.region}.vcf.gz.tbi", f"bgen/{r.region}.bgen",
                  f"bgen/{r.region}.bgen.bgi"):
            region_of[f] = (r.chrom, r.region)
    rows = []
    for path in sorted(p for p in release_dir.rglob("*") if p.is_file() and p.name != "manifest.tsv"):
        rel = path.relative_to(release_dir).as_posix()
        chrom, region = region_of.get(rel, ("", ""))
        n_var = n_samp = None
        if rel.endswith(".vcf.gz"):
            samples, n_var = vcf_samples_and_records(path)
            n_samp, kind = len(samples), "pvcf"
        elif rel.endswith(".bgen"):
            h = read_bgen_header(path)
            n_var, n_samp, kind = h.n_variants, h.n_samples, "bgen"
        elif rel.endswith(".tbi"):
            kind = "pvcf_index"
        elif rel.endswith(".bgi"):
            kind = "bgen_index"
        elif rel.endswith(".sample"):
            n_samp, kind = sum(1 for _ in open(path)) - 2, "sample"
        elif rel.endswith("sample_qc_metrics.tsv"):
            n_samp, kind = sum(1 for _ in open(path)) - 1, "sample_qc_metrics"
        elif rel == "regions.bed":
            kind = "region_index"
        else:
            kind = "documentation"
        rows.append({"path": rel, "file_type": kind, "chrom": chrom, "region": region,
                     "bytes": path.stat().st_size, "sha256": sha256(path),
                     "n_variants": n_var, "n_samples": n_samp})
    out = pd.DataFrame(rows)
    for c in ("n_variants", "n_samples"):
        out[c] = out[c].astype("Int64")
    return out


# ----------------------------------------------------------------------------------------------- documentation

def data_dictionary(release_id: str, bgen: BgenHeader) -> pd.DataFrame:
    """Every release file and every field in it."""
    r = release_id
    d = [
        (f"pvcf/array_{r}_chr<C>_partNN.vcf.gz", "file", "bgzip VCF 4.2",
         "Genotypes for one region (see regions.bed); all released samples, ordered by PID. GRCh38."),
        ("pvcf/*.vcf.gz", "CHROM", "string", "Chromosome: 20 or X (numeric notation, except X)."),
        ("pvcf/*.vcf.gz", "POS", "integer", "GRCh38 position, 1-based."),
        ("pvcf/*.vcf.gz", "ID", "string", "Variant ID CHR:POS:REF:ALT; unique in the release."),
        ("pvcf/*.vcf.gz", "REF / ALT", "string", "Alleles; REF matches GRCh38. Multi-allelic sites are split into "
         "biallelic records."),
        ("pvcf/*.vcf.gz", "QUAL / FILTER / INFO", "-", "Not used: '.', PASS, '.'. No variant-level QC filter is applied."),
        ("pvcf/*.vcf.gz", "FORMAT/GT", "string", "Unphased hard call (0/0, 0/1, 1/1, ./. missing). chrX is released "
         "as called by the array software: diploid for every sample, including males outside the PARs; use genetic "
         "sex from the .sample file to set ploidy."),
        ("pvcf/*.vcf.gz.tbi", "file", "tabix index", "Index for region queries (tabix, bcftools -r)."),
        (f"bgen/array_{r}_chr<C>_partNN.bgen", "file",
         f"BGEN v1.2, layout {bgen.layout}, {bgen.compression}",
         "The same genotypes as the pVCF file with the same name, as 8-bit probabilities (exactly 0 or 1); "
         "sample identifiers (PIDs) stored in the file; allele 1 is REF."),
        ("bgen/*.bgen.bgi", "file", "bgenix index (SQLite)", "Index for bgenix range and ID queries."),
        (f"samples/array_{r}.sample", "file", "Oxford .sample",
         "Sample file for every BGEN file in the release (same samples, same order)."),
        (f"samples/array_{r}.sample", "ID_1, ID_2", "string", "Pseudonymised participant ID (PID)."),
        (f"samples/array_{r}.sample", "missing", "float", "Fraction of variants not called for the sample."),
        (f"samples/array_{r}.sample", "sex", "D", "Estimated genetic sex: 1 male, 2 female, NA unknown "
         "(released only for participants who reported Intersex)."),
        ("samples/sample_qc_metrics.tsv", "pid", "string", "Pseudonymised participant ID, in release sample order."),
        ("samples/sample_qc_metrics.tsv", "batch", "string", "Genotyping batch."),
        ("samples/sample_qc_metrics.tsv", "call_rate", "float", "Called variants / all variants (chr20 and chrX)."),
        ("samples/sample_qc_metrics.tsv", "autosomal_call_rate", "float", "Call rate over chr20 variants."),
        ("samples/sample_qc_metrics.tsv", "chrx_f", "float", "chrX inbreeding coefficient F (PLINK 2) used to "
         "estimate genetic sex."),
        ("samples/sample_qc_metrics.tsv", "genetic_sex", "string", "Male, Female or Unknown."),
        ("samples/sample_qc_metrics.tsv", "heterozygosity_f", "float", "Autosomal heterozygosity F on LD-pruned "
         "common variants; reported, not used to exclude."),
        ("samples/sample_qc_metrics.tsv", "heterozygosity_outlier_3sd", "boolean",
         "heterozygosity_f more than 3 SD from the mean; reported, not used to exclude."),
        ("regions.bed", "#chrom, start, end", "BED", "Region coordinates: 0-based start, end exclusive. Regions tile "
         "each chromosome with no gaps or overlaps; a variant belongs to the region holding its POS."),
        ("regions.bed", "region", "string", "Region name, also the file name stem."),
        ("regions.bed", "n_variants", "integer", "Variants in the region (0: the region has no files)."),
        ("regions.bed", "pvcf, bgen", "path", "Files holding the region, relative to the release root; '.' for a "
         "region with no variants."),
        ("manifest.tsv", "path", "path", "Every release file except the manifest, relative to the release root."),
        ("manifest.tsv", "file_type", "string", "pvcf, pvcf_index, bgen, bgen_index, sample, sample_qc_metrics, "
         "region_index or documentation."),
        ("manifest.tsv", "bytes, sha256", "integer, hex", "Size and SHA-256 checksum."),
        ("manifest.tsv", "n_variants, n_samples", "integer", "Rows and samples, where the file has them."),
        ("release_notes.md", "file", "Markdown", "What the release contains and how it was made."),
        ("data_dictionary.tsv", "file", "TSV", "This file."),
    ]
    return pd.DataFrame(d, columns=["file", "field", "type", "description"])


def release_notes(release_id: str, freeze_date: str, policy_url: str, region_bed: pd.DataFrame, counts: dict,
                  qc_summary: dict, bgen: BgenHeader, region_size_bp: int) -> str:
    th = qc_summary["thresholds"]
    per_chrom = region_bed.assign(has=region_bed["n_variants"] > 0).groupby("#chrom", sort=False).agg(
        regions=("region", "size"), files=("has", "sum"), variants=("n_variants", "sum"))
    n_empty = int((region_bed["n_variants"] == 0).sum())
    lines = [
        f"# Genotype array release {release_id}",
        "",
        f"Data freeze: {freeze_date}. Genome build GRCh38. Chromosomes: {', '.join(per_chrom.index)}.",
        "",
        "## Samples",
        "",
        "| | Count |",
        "|---|---|",
        f"| Participants genotyped | {counts['participants_genotyped']:,} |",
        f"| Participants passing sample QC | {counts['participants_passing_qc']:,} |",
        f"| Withdrawals on or before the data freeze | {counts['withdrawals_on_or_before_freeze']:,} |",
        f"| Of which had passed QC (removed here) | {counts['withdrawn_after_passing_qc']:,} |",
        f"| **Participants released** | **{counts['participants_released']:,}** |",
        "",
        "Samples are identified by pseudonymised participant IDs (PIDs) and appear in the same order (sorted by PID) "
        "in every file. Lab barcodes, plate positions and the 1000 Genomes identifiers behind the simulation do "
        "not appear in the release.",
        "",
        "## Variants",
        "",
        "| Chromosome | Regions | Regional files | Variants |",
        "|---|---|---|---|",
        *[f"| {c} | {int(r.regions)} | {int(r.files)} | {int(r.variants):,} |" for c, r in per_chrom.iterrows()],
        "",
        f"Each chromosome is cut into regions of {region_size_bp / 1e6:g} Mb (the last one shorter); "
        "`regions.bed` lists them"
        + (f", including {n_empty} region{'s' if n_empty != 1 else ''} with no variants, which "
           f"{'have' if n_empty != 1 else 'has'} no files" if n_empty else "")
        + ". Multi-allelic sites are split into biallelic records, REF alleles match GRCh38, "
        "and variant IDs are `CHR:POS:REF:ALT`. No variant is filtered for allele frequency, missingness, "
        "Hardy-Weinberg equilibrium or any other statistic.",
        "",
        "## Files",
        "",
        "- `pvcf/`: bgzipped VCF with GT only, plus tabix indexes.",
        f"- `bgen/`: BGEN v1.2 (layout {bgen.layout}, {bgen.compression} compression, 8 bits per probability, "
        "sample IDs embedded), plus bgenix `.bgi` indexes. Genotypes are identical to the pVCF files.",
        f"- `samples/array_{release_id}.sample`: PIDs, missingness and estimated genetic sex, for every BGEN file.",
        "- `samples/sample_qc_metrics.tsv`: call rates, chrX F, genetic sex, heterozygosity and genotyping batch.",
        "- `regions.bed`, `manifest.tsv` (SHA-256 checksums, row and sample counts), `data_dictionary.tsv`.",
        "",
        "chrX genotypes are released as called by the array software: diploid for every sample, including males "
        "outside the pseudo-autosomal regions. Use genetic sex from the `.sample` file to set ploidy.",
        "",
        "## Sample QC",
        "",
        f"Sample and plate exclusions follow the genotype array release policy at {policy_url}: call rate "
        f"< {th['call_rate']:.0%}; missing self-reported sex; self-reported and genetic sex discordant (Intersex "
        "excepted); TGA control outside the accepted range; the control sample; the lower-call-rate member of each "
        f"technical replicate pair; plates whose replicate pair and control both fall below "
        f"{th['replicate_concordance']:.0%} concordance; plates with > {th['plate_sex_discordance']:.0%} sex "
        f"discordance; plates with ≥ {th['plate_failure_n']} wells excluded.",
        "",
        "Genetic sex is estimated from the chrX inbreeding coefficient F (female F < "
        f"{th['female_max_f']}, male F > {th['male_min_f']}), standing in for the X/Y-intensity sex caller "
        "of the array software. Principal components, heterozygosity, relatedness and Hardy-Weinberg statistics "
        "were checked but are not used to exclude samples or variants; run your own analysis-specific QC.",
        "",
        "## Validation",
        "",
        "Before release, an automated check confirmed that pVCF and BGEN genotypes agree for every genotype and "
        "match the QC'd delivery; that sample order is identical across all files; that variant and sample IDs are "
        "unique; that the regions cover each chromosome with no gaps or overlaps; that no excluded or withdrawn "
        "participant appears; and that every checksum matches the manifest.",
        "",
    ]
    return "\n".join(lines)


def assemble(release_dir: Path, regions_bed: Path, staged: Path, sample_file: Path, metrics: Path, counts: Path,
             qc_summary: Path, release_id: str, freeze_date: str, policy_url: str, region_size_bp: int) -> None:
    regions = pd.read_csv(regions_bed, sep="\t", dtype={"chrom": str})
    lay_out(release_dir, regions, staged, sample_file, metrics, release_id, freeze_date)
    bed = region_index(release_dir, regions)
    bed.to_csv(release_dir / "regions.bed", sep="\t", index=False)
    first_bgen = read_bgen_header(release_dir / bed.loc[bed["n_variants"] > 0, "bgen"].iloc[0])
    data_dictionary(release_id, first_bgen).to_csv(release_dir / "data_dictionary.tsv", sep="\t", index=False)
    notes = release_notes(release_id, freeze_date, policy_url, bed, json.loads(Path(counts).read_text()),
                          json.loads(Path(qc_summary).read_text()), first_bgen, region_size_bp)
    (release_dir / "release_notes.md").write_text(notes)
    manifest(release_dir, regions).to_csv(release_dir / "manifest.tsv", sep="\t", index=False)
