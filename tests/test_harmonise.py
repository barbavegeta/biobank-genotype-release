"""Step 3 rules on small fixtures, run with the pipeline's own scripts in the pinned bcftools container."""
import os
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest

from biobank_release.bgzf import write_bgzf

ROOT = Path(__file__).parents[1]
IMG = "quay.io/biocontainers/bcftools:1.25--h118bc1c_1"
pytestmark = pytest.mark.skipif(shutil.which("docker") is None, reason="docker not available")
COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}


def _run(workdir: Path, cmd: str) -> str:
    r = subprocess.run(["docker", "run", "--rm", "-u", f"{os.getuid()}:{os.getgid()}", "-v", f"{workdir}:/w",
                        "-v", f"{ROOT / 'bin'}:/bin_project",
                        "-w", "/w", IMG, "sh", "-c", f"export PATH=/bin_project:$PATH; {cmd}"],
                       capture_output=True, text=True)
    if r.returncode:
        raise AssertionError(r.stderr)
    return r.stdout


def _reference(tmp: Path) -> str:
    rng = np.random.default_rng(1)
    seq = list(rng.choice(list("ACGT"), 400))
    seq[198] = "C"; seq[199:205] = list("AAAAAA"); seq[205] = "G"     # homopolymer at 200-205 (1-based)
    seq[59] = "A"; seq[69] = "A"; seq[79] = "A"; seq[89] = "A"
    s = "".join(seq)
    (tmp / "ref.fa").write_text(">chr20\n" + s + "\n")
    (tmp / "ref.fa.fai").write_text(f"chr20\t{len(s)}\t7\t{len(s)}\t{len(s) + 1}\n")
    return s


def _vcf(tmp: Path, name: str, samples: list[str], records: list[tuple]) -> None:
    hdr = ["##fileformat=VCFv4.2", "##contig=<ID=chr20,length=400>",
           '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
           "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"] + samples)]
    body = ["\t".join(["chr20", str(p), "probe" + str(p), r, a, ".", "PASS", ".", "GT"] + list(g)) for p, r, a, g in records]
    write_bgzf(tmp / name, ("\n".join(hdr + body) + "\n").encode())


@pytest.fixture
def harmonised(tmp_path):
    s = _reference(tmp_path)
    snv_alt = next(b for b in "ACGT" if b != s[49] and b != COMP[s[49]])
    # two single-sample lab VCFs; position 60 has REF/ALT swapped (G/A for reference A), 90 is on the minus
    # strand (T/C for reference A/G), 70 is multi-allelic, 80 cannot be matched, 204 is an unnormalised deletion
    recs = lambda g: [
        (50, s[49], snv_alt, [g[0]]),
        (60, "G", "A", [g[1]]),
        (70, "A", "G,C", [g[2]]),
        (80, "C", "G", [g[3]]),
        (90, "T", "C", [g[4]]),
        (204, "AA", "A", [g[5]]),
    ]
    _vcf(tmp_path, "s1.vcf.gz", ["S1"], recs(["0/1", "1/1", "1/2", "0/1", "0/1", "0/1"]))
    _vcf(tmp_path, "s2.vcf.gz", ["S2"], recs(["0/0", "0/1", "0/2", "0/0", "1/1", "0/0"]))
    _run(tmp_path, "for f in s1 s2; do tabix -p vcf $f.vcf.gz; done; ls s*.vcf.gz > list.txt; "
                   "merge_vcfs.sh list.txt merged.bcf chr20 && harmonise_vcf.sh merged.bcf ref.fa out")
    out = _run(tmp_path, "bcftools query -f '%CHROM\\t%POS\\t%ID\\t%REF\\t%ALT[\\t%GT]\\n' out.bcf")
    rows = [line.split("\t") for line in out.strip().splitlines()]
    stats = dict(line.split("\t") for line in (tmp_path / "out.harmonise.tsv").read_text().strip().splitlines())
    return s, rows, stats


def test_merge_keeps_samples_and_records(harmonised):
    _, rows, stats = harmonised
    assert stats["records_in"] == "6" and len(rows[0]) == 7          # 5 fixed columns + 2 samples


def test_ref_swap_is_fixed_and_genotypes_recoded(harmonised):
    _, rows, stats = harmonised
    r60 = next(r for r in rows if r[1] == "60")
    assert r60[3:5] == ["A", "G"] and r60[5:] == ["0/0", "0/1"]
    assert stats["fixref_swap"] == "1"


def test_strand_flip_is_fixed(harmonised):
    _, rows, stats = harmonised
    r90 = next(r for r in rows if r[1] == "90")
    assert r90[3:5] == ["A", "G"] and r90[5:] == ["0/1", "1/1"]
    assert stats["fixref_flip"] == "1"


def test_multiallelic_site_split_into_biallelic_records(harmonised):
    _, rows, stats = harmonised
    r70 = [r for r in rows if r[1] == "70"]
    assert sorted((r[4], r[5], r[6]) for r in r70) == [("C", "0/1", "0/1"), ("G", "0/1", "0/0")]
    assert stats["multiallelic_records_in"] == "1" and stats["check_multiallelic_remaining"] == "0"


def test_unresolvable_ref_mismatch_is_excluded(harmonised):
    _, rows, stats = harmonised
    assert not any(r[1] == "80" for r in rows)
    assert stats["ref_mismatch_excluded"] == "1" and stats["check_ref_mismatches_remaining"] == "0"


def test_deletion_is_left_normalised(harmonised):
    _, rows, stats = harmonised
    d = next(r for r in rows if len(r[3]) == 2)
    assert d[1:5] == ["199", "20:199:CA:C", "CA", "C"]
    assert stats["realigned"] == "1"


def test_heterozygotes_in_canonical_order(harmonised):
    _, rows, stats = harmonised
    assert not any(g == "1/0" for r in rows for g in r[5:])
    assert int(stats["het_genotypes_reordered"]) >= 2 and stats["check_noncanonical_het"] == "0"


def test_numeric_chromosomes_and_cpra_ids(harmonised):
    _, rows, _ = harmonised
    assert {r[0] for r in rows} == {"20"}
    assert all(r[2] == f"{r[0]}:{r[1]}:{r[3]}:{r[4]}" for r in rows)
    assert len({r[2] for r in rows}) == len(rows)
