"""Small release inputs for the release tests: BGEN headers, VCFs, bgenix indexes and a staged region set."""

import gzip
import json
import sqlite3
import struct

import pandas as pd

POSITIONS = {"array_r1_chr20_part01": [2, 7], "array_r1_chr20_part02": [11], "array_r1_chr20_part03": [],
             "array_r1_chrX_part01": [3, 4, 8]}
REGIONS = pd.DataFrame({"chrom": ["20", "20", "20", "X"], "start": [0, 10, 15, 0], "end": [10, 15, 25, 8],
                        "region": list(POSITIONS), "n_variants": [len(p) for p in POSITIONS.values()]})


def write_bgen(path, n_variants, ids, compression=1, layout=2):
    """Header and sample-identifier blocks of a BGEN v1.2 file (no variant blocks needed for these tests)."""
    header_len = 20
    flags = compression | layout << 2 | 1 << 31
    samples = b"".join(struct.pack("<H", len(i)) + i.encode() for i in ids)
    block_len = 8 + len(samples)
    path.write_bytes(struct.pack("<4I", header_len + block_len, header_len, n_variants, len(ids)) + b"bgen"
                     + struct.pack("<I", flags) + struct.pack("<2I", block_len, len(ids)) + samples)


def write_vcf(path, chrom, positions, ids):
    head = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(ids) + "\n"
    body = "".join(f"{chrom}\t{p}\t{chrom}:{p}:A:G\tA\tG\t.\tPASS\t.\tGT" + "\t0/1" * len(ids) + "\n"
                   for p in positions)
    with gzip.open(path, "wt") as fh:
        fh.write(head + body)


def write_bgi(path):
    con = sqlite3.connect(path)
    con.execute("CREATE TABLE Metadata (filename TEXT, file_size INT, last_write_time INT, first_1000_bytes BLOB, "
                "index_creation_time INT)")
    con.execute("INSERT INTO Metadata VALUES ('x.bgen', 10, 1796926605, x'00', '2026-12-10 18:20:23')")
    con.commit()
    con.close()


def stage_release(tmp_path, ids=("P1", "P2", "P3")):
    """Regional files as the pipeline stages them for assembly, plus the region table and sample files."""
    staged = tmp_path / "staged"
    staged.mkdir()
    regions, positions = REGIONS, POSITIONS
    for r in regions[regions["n_variants"] > 0].itertuples():
        write_vcf(staged / f"{r.region}.vcf.gz", r.chrom, positions[r.region], ids)
        (staged / f"{r.region}.vcf.gz.tbi").write_bytes(b"tbi")
        write_bgen(staged / f"{r.region}.bgen", len(positions[r.region]), list(ids))
        write_bgi(staged / f"{r.region}.bgen.bgi")
    regions.to_csv(tmp_path / "regions.tsv", sep="\t", index=False)
    (tmp_path / "rel.sample").write_text("ID_1 ID_2 missing sex\n0 0 0 D\n" +
                                         "".join(f"{i} {i} 0.01 2\n" for i in ids))
    pd.DataFrame({"pid": list(ids), "batch": "B01"}).to_csv(tmp_path / "metrics.tsv", sep="\t", index=False)
    (tmp_path / "counts.json").write_text(json.dumps(
        {"wells": 5, "participants_genotyped": 4, "participants_passing_qc": 3, "withdrawals_on_or_before_freeze": 1,
         "withdrawn_after_passing_qc": 0, "participants_released": 3}))
    (tmp_path / "qc_summary.json").write_text(json.dumps({"thresholds": {
        "call_rate": 0.97, "replicate_concordance": 0.99, "plate_sex_discordance": 0.04, "plate_failure_n": 90,
        "female_max_f": 0.5, "male_min_f": 0.8}}))
    return staged
