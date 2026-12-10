import gzip
from pathlib import Path

DATA = Path(__file__).parent / "data"


def test_committed_panel_ref_alleles_match_the_test_reference():
    seq, chrom = {}, None
    parts: list[str] = []
    for line in gzip.open(DATA / "reference" / "test_reference.fa.gz", "rt"):
        if line.startswith(">"):
            if chrom:
                seq[chrom] = "".join(parts)
            chrom, parts = line[1:].strip(), []
        else:
            parts.append(line.strip())
    seq[chrom] = "".join(parts)
    for c in ("chr20", "chrX"):
        n = 0
        for line in gzip.open(DATA / "kgp_hc_panel" / f"panel_{c}.vcf.gz", "rt"):
            if line.startswith("#"):
                continue
            f = line.split("\t", 5)
            pos, ref = int(f[1]), f[3]
            assert seq[c][pos - 1: pos - 1 + len(ref)] == ref, (c, pos, ref)
            n += 1
        assert n > 0
