"""Generate a tiny synthetic 1000 Genomes-like world for the `test` profile and CI.

It mirrors every real input in format (file names differ): a phased WGS panel for chr20 and chrX with
trios, haploid males outside the PARs and five super-populations; an Omni-like GRCh37 array VCF with
genotyping errors, missing calls, REF switches and sites absent from the panel; a GRCh37->GRCh38 chain
file; and the four 1000 Genomes metadata files. Haplotypes are Li-Stephens mosaics of a small per-population
pool, so there is linkage disequilibrium and population structure. Everything is fixed by the seed.
"""

from __future__ import annotations

import json
import zipfile
from pathlib import Path

import numpy as np

from .bgzf import write_bgzf

SUPERPOPS = ["AFR", "AMR", "EAS", "EUR", "SAS"]
CONTIG_LEN = {"chr20": 64_444_167, "chrX": 156_040_895}
GRCH37_LEN = {"20": 63_025_520, "X": 155_270_560}
OFFSET = 100_000                     # GRCh38 = GRCh37 + OFFSET in the synthetic chain
REGIONS = {"chr20": (30_000_000, 31_500_000, 3000), "chrX": (2_600_000, 4_100_000, 3000)}  # start, end, n variants
PAR1_END = 2_781_479


def _haplotypes(rng, n_hap: int, n_var: int, freqs: np.ndarray, pool_size: int = 24, switch: float = 0.02,
                mut: float = 0.002) -> np.ndarray:
    pool = (rng.random((pool_size, n_var)) < freqs).astype(np.int8)
    out = np.empty((n_hap, n_var), dtype=np.int8)
    for h in range(n_hap):
        src = rng.integers(pool_size)
        sw = rng.random(n_var) < switch
        srcs = np.empty(n_var, dtype=np.int64)
        cur = src
        for j in range(n_var):
            if sw[j]:
                cur = rng.integers(pool_size)
            srcs[j] = cur
        hap = pool[srcs, np.arange(n_var)]
        flip = rng.random(n_var) < mut
        out[h] = np.where(flip, 1 - hap, hap)
    return out


def generate(out: Path, seed: int = 7) -> dict:
    rng = np.random.default_rng(seed)
    out.mkdir(parents=True, exist_ok=True)

    # ---------------- samples and pedigree ----------------
    rows, n = [], 0

    def new_id():
        nonlocal n
        n += 1
        return f"HG{n:05d}"

    pops = [(f"{sp}{i}", sp) for sp in SUPERPOPS for i in (1, 2)]
    trios, sibs = [], []
    for pop, sp in pops:
        for t in range(10):
            fa, mo = new_id(), new_id()
            kids = [new_id()] if t else [new_id(), new_id()]  # first family in each pop has two children
            rows += [[fa, "0", "0", "1", pop, sp], [mo, "0", "0", "2", pop, sp]]
            rows += [[k, fa, mo, str(1 + int(rng.integers(2))), pop, sp] for k in kids]
            trios.append((fa, mo, kids))
            if len(kids) == 2:
                sibs.append(tuple(kids))
        for i in range(42):
            rows.append([new_id(), "0", "0", str(1 + i % 2), pop, sp])
    rows += [["NA12891", "0", "0", "1", "CEU", "EUR"], ["NA12892", "0", "0", "2", "CEU", "EUR"],
             ["NA12878", "NA12891", "NA12892", "2", "CEU", "EUR"]]
    trios.append(("NA12891", "NA12892", ["NA12878"]))
    ids = [r[0] for r in rows]
    meta = {r[0]: r for r in rows}
    # a cryptic second-degree pair between two singletons, recorded only in sample_info
    singles = [r[0] for r in rows if r[1] == "0" and not any(r[0] in (t[0], t[1]) for t in trios)]
    second = (singles[5], singles[40])

    d = out / "kgp_metadata"
    d.mkdir(exist_ok=True)
    (d / "ped_population.txt").write_text(
        "FamilyID SampleID FatherID MotherID Sex Population Superpopulation\n" +
        "".join(f"{r[0]} {r[0]} {r[1]} {r[2]} {r[3]} {r[4]} {r[5]}\n" for r in rows))
    (d / "pedigree_info.txt").write_text("sampleID fatherID motherID sex\n" +
                                         "".join(f"{r[0]} {r[1]} {r[2]} {r[3]}\n" for r in rows))
    cols = ["Sample", "Family ID", "Population", "Population Description", "Gender", "Relationship",
            "Unexpected Parent/Child ", "Non Paternity", "Siblings", "Grandparents", "Avuncular", "Half Siblings",
            "Unknown Second Order", "Third Order", "Other Comments"]
    lines = ["\t".join(cols)]
    for a, b in sibs:
        lines.append("\t".join([a] + [""] * 7 + [b] + [""] * 6))
    lines.append("\t".join([second[0]] + [""] * 11 + [second[1], "", ""]))
    (d / "sample_info.txt").write_text("\n".join(lines) + "\n")
    (d / "related_individuals.txt").write_text("Sample \tPopulation\tGender\tReason for exclusion\n")

    # ---------------- haplotypes ----------------
    founders = [s for s in ids if meta[s][1] == "0"]
    panel_sites, haps = {}, {}
    seqs = {}
    for chrom, (start, end, nvar) in REGIONS.items():
        # reference: random bases around the variant region, N elsewhere (full GRCh38 contig length)
        region = rng.choice(np.frombuffer(b"ACGT", dtype=np.uint8), end - start + 2000)
        seqs[chrom] = (start - 1000, region)
        pos = np.sort(rng.choice(np.arange(start, end), nvar, replace=False))
        ref = np.array([chr(region[p - (start - 1000)]) for p in pos])
        alt = np.array([rng.choice([b for b in "ACGT" if b != r]) for r in ref])
        base_f = rng.beta(0.4, 0.8, nvar)
        h = {}
        for sp in SUPERPOPS:
            f = np.clip(base_f + rng.normal(0, 0.08, nvar), 0.002, 0.998)
            members = [s for s in founders if meta[s][5] == sp]
            hh = _haplotypes(rng, 2 * len(members), nvar, f)
            for k, s in enumerate(members):
                h[s] = hh[2 * k: 2 * k + 2]
        for fa, mo, kids in trios:
            for kid in kids:
                hk = np.empty((2, nvar), dtype=np.int8)
                for p_i, parent in enumerate((fa, mo)):
                    cut = rng.integers(nvar)
                    first = rng.integers(2)
                    hk[p_i] = np.concatenate([h[parent][first, :cut], h[parent][1 - first, cut:]])
                h[kid] = hk
        panel_sites[chrom] = (pos, ref, alt)
        haps[chrom] = h
    # second-degree pair: make them share a haplotype segment (half-sib-like)
    for chrom in haps:
        nv = len(panel_sites[chrom][0])
        haps[chrom][second[1]][0, : nv // 2] = haps[chrom][second[0]][0, : nv // 2]

    # four tri-allelic chr20 sites: a second ALT carried only on haplotypes without the first ALT
    extra: dict[str, dict[int, tuple[str, dict[str, np.ndarray]]]] = {c: {} for c in panel_sites}
    pos20, ref20, alt20 = panel_sites["chr20"]
    for j in rng.choice(np.arange(100, len(pos20) - 100), 4, replace=False):
        alt2 = str(rng.choice([b for b in "ACGT" if b not in (ref20[j], alt20[j])]))
        h2 = {s: ((haps["chr20"][s][:, j] == 0) & (rng.random(2) < 0.2)).astype(np.int8) for s in ids}
        extra["chr20"][int(j)] = (alt2, h2)

    # ---------------- panel VCFs ----------------
    d = out / "kgp_hc_panel"
    d.mkdir(exist_ok=True)
    male = {s: meta[s][3] == "1" for s in ids}
    for chrom, (pos, ref, alt) in panel_sites.items():
        H = np.stack([haps[chrom][s] for s in ids])  # (n_samples, 2, n_var)
        hdr = ["##fileformat=VCFv4.2", f"##contig=<ID={chrom},length={CONTIG_LEN[chrom]}>",
               '##INFO=<ID=AC,Number=A,Type=Integer,Description="Allele count">',
               '##INFO=<ID=AN,Number=1,Type=Integer,Description="Allele number">',
               '##FORMAT=<ID=GT,Number=1,Type=String,Description="Phased genotypes">',
               "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"] + ids)]
        body = []
        for j in range(len(pos)):
            nonpar = chrom == "chrX" and pos[j] > PAR1_END
            gts, ac, an = [], 0, 0
            for i, s in enumerate(ids):
                a, b = int(H[i, 0, j]), int(H[i, 1, j])
                if nonpar and male[s]:
                    gts.append(str(a)); ac += a; an += 1
                else:
                    gts.append(f"{a}|{b}"); ac += a + b; an += 2
            body.append("\t".join([chrom, str(pos[j]), f"{chrom}:{pos[j]}:{ref[j]}:{alt[j]}", ref[j], alt[j], ".", "PASS",
                                   f"AC={ac};AN={an}", "GT"] + gts))
            if j in extra[chrom]:  # split multi-allelic site: second ALT as its own biallelic record, as in the panel
                alt2, h2 = extra[chrom][j]
                g2 = [f"{h2[s][0]}|{h2[s][1]}" for s in ids]
                ac2 = int(sum(h2[s].sum() for s in ids))
                body.append("\t".join([chrom, str(pos[j]), f"{chrom}:{pos[j]}:{ref[j]}:{alt2}", ref[j], alt2, ".", "PASS",
                                       f"AC={ac2};AN={2 * len(ids)}", "GT"] + g2))
        write_bgzf(d / f"panel_{chrom}.vcf.gz", ("\n".join(hdr + body) + "\n").encode())

    # ---------------- Omni-like GRCh37 array VCF ----------------
    d = out / "kgp_omni25"
    d.mkdir(exist_ok=True)
    omni_samples = sorted(rng.choice(ids, int(0.7 * len(ids)), replace=False).tolist()) + ["NA19999"]
    hdr = ["##fileformat=VCFv4.1", "##contig=<ID=20,length=63025520,assembly=b37>",
           "##contig=<ID=X,length=155270560,assembly=b37>",
           '##INFO=<ID=AC,Number=A,Type=Integer,Description="Allele count">',
           '##INFO=<ID=AN,Number=1,Type=Integer,Description="Allele number">',
           '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
           "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"] + omni_samples)]
    body, n_flip = [], 0
    for chrom, (pos, ref, alt) in panel_sites.items():
        c37 = chrom.removeprefix("chr")
        pick = np.union1d(rng.choice(len(pos), int(0.35 * len(pos)), replace=False), np.array(list(extra[chrom]), dtype=int))
        recs = []
        for j in pick:
            if j in extra[chrom]:
                recs.append((pos[j] - OFFSET, j, ref[j], f"{alt[j]},{extra[chrom][j][0]}", False))
                continue
            flip = rng.random() < 0.05
            n_flip += flip
            r, a = (alt[j], ref[j]) if flip else (ref[j], alt[j])
            recs.append((pos[j] - OFFSET, j, r, a, flip))
        for k in range(6):  # sites absent from the panel: three monomorphic, three polymorphic
            p37 = int(REGIONS[chrom][0] - OFFSET + 50 + 97 * k)
            recs.append((p37, None, "A", "G", k >= 3))
        for p37, j, r, a, flip in sorted(recs, key=lambda x: x[0]):
            gts, ac, an = [], 0, 0
            if j in extra[chrom]:  # multi-allelic array record REF -> ALT1,ALT2
                h2 = extra[chrom][j][1]
                acs = [0, 0]
                for s in omni_samples:
                    if s not in haps[chrom]:
                        gts.append("0/0"); an += 2
                        continue
                    d1, d2 = int(haps[chrom][s][:, j].sum()), int(h2[s].sum())
                    al = sorted([1] * d1 + [2] * d2 + [0] * (2 - d1 - d2))
                    gts.append(f"{al[0]}/{al[1]}"); acs[0] += d1; acs[1] += d2; an += 2
                body.append("\t".join([c37, str(p37), f"SNP{c37}-{p37}", r, a, ".", "PASS",
                                       f"AC={acs[0]},{acs[1]};AN={an}", "GT"] + gts))
                continue
            for s in omni_samples:
                if j is None:
                    g = (1 if (s.endswith("1") and flip) else 0)
                    d_ = g
                elif s not in haps[chrom]:
                    d_ = int(rng.integers(0, 3))
                else:
                    hh = haps[chrom][s][:, j]
                    nonpar = chrom == "chrX" and (p37 + OFFSET) > PAR1_END
                    d_ = int(hh[0]) * 2 if (nonpar and male[s]) else int(hh.sum())
                    if flip:
                        d_ = 2 - d_
                    if rng.random() < 0.003:
                        d_ = int((d_ + rng.integers(1, 3)) % 3)
                if rng.random() < 0.003:
                    gts.append("./.")
                    continue
                gts.append(["0/0", "0/1", "1/1"][d_]); ac += d_; an += 2
            body.append("\t".join([c37, str(p37), f"SNP{c37}-{p37}", r, a, ".", "PASS", f"AC={ac};AN={an}", "GT"] + gts))
    write_bgzf(d / "omni_chr20_chrX.GRCh37.vcf.gz", ("\n".join(hdr + body) + "\n").encode())

    # ---------------- GIAB-like truth for the NA12878 control: its non-reference genotypes + benchmark BED ----
    d = out / "giab"
    d.mkdir(exist_ok=True)
    hdr = ["##fileformat=VCFv4.2"] + [f"##contig=<ID={c},length={CONTIG_LEN[c]}>" for c in panel_sites] + \
          ['##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
           "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", "HG001"])]
    body, bed = [], []
    for chrom, (pos, ref, alt) in panel_sites.items():
        h = haps[chrom]["NA12878"]
        for j in range(len(pos)):
            if h[:, j].sum():
                body.append("\t".join([chrom, str(pos[j]), ".", ref[j], alt[j], "50", "PASS", ".", "GT", f"{h[0, j]}|{h[1, j]}"]))
            if j in extra[chrom] and extra[chrom][j][1]["NA12878"].sum():
                h2 = extra[chrom][j][1]["NA12878"]
                body.append("\t".join([chrom, str(pos[j]), ".", ref[j], extra[chrom][j][0], "50", "PASS", ".", "GT",
                                       f"{h2[0]}|{h2[1]}"]))
        start, end = REGIONS[chrom][0], REGIONS[chrom][1]
        bed += [f"{chrom}\t{b}\t{min(b + 9000, end)}" for b in range(start - 1, end, 10_000)]  # 90% covered
    write_bgzf(d / "hg001_truth.vcf.gz", ("\n".join(hdr + body) + "\n").encode())
    (d / "hg001_benchmark.bed").write_text("\n".join(bed) + "\n")

    # ---------------- reference FASTA (bgzipped; indexed by bin/make-test-data.sh) ----------------
    d = out / "reference"
    d.mkdir(exist_ok=True)
    fasta = []
    for chrom, (offset, region) in seqs.items():
        full = bytearray(b"N" * CONTIG_LEN[chrom])
        full[offset - 1: offset - 1 + len(region)] = region.tobytes()
        fasta.append(f">{chrom}\n".encode())
        fasta += [bytes(full[i:i + 60]) + b"\n" for i in range(0, len(full), 60)]
    write_bgzf(d / "test_reference.fa.gz", b"".join(fasta))

    # ---------------- chain GRCh37 -> GRCh38 (one ungapped block per chromosome) ----------------
    d = out / "liftover"
    d.mkdir(exist_ok=True)
    chain = []
    for i, (c37, c38) in enumerate((("20", "chr20"), ("X", "chrX")), start=1):
        size = 60_000_000
        chain.append(f"chain 1000 chr{c37} {GRCH37_LEN[c37]} + 0 {size} {c38} {CONTIG_LEN[c38]} + {OFFSET} {OFFSET + size} {i}")
        chain.append(f"{size}\n")
    (d / "test.over.chain").write_text("\n".join(chain))

    # ---------------- genetic maps: the Beagle map archive's layout, PLINK format (chrom . cM pos) ----------------
    # A smooth synthetic rate around 1 cM/Mb over each test region (no random draws, so no other file changes)
    d = out / "genetic_maps"
    d.mkdir(exist_ok=True)
    with zipfile.ZipFile(d / "plink.GRCh38.map.zip", "w", zipfile.ZIP_STORED) as z:
        for chrom, (start, end, _) in REGIONS.items():
            pos = np.arange(start - 100_000, end + 100_001, 10_000)
            rate = 1.0 + 0.5 * np.sin(pos / 150_000)                    # cM per Mb
            cm = np.concatenate([[0.0], np.cumsum(rate[1:] * np.diff(pos) / 1e6)])
            c = chrom.removeprefix("chr")
            text = "".join(f"{c} . {m:.6f} {p}\n" for m, p in zip(cm, pos))
            info = zipfile.ZipInfo(f"no_chr_in_chrom_field/plink.{chrom}.GRCh38.map", date_time=(1980, 1, 1, 0, 0, 0))
            z.writestr(info, text)

    summary = {"seed": seed, "n_samples": len(ids), "n_founders": len(founders), "n_trios": len(trios),
               "panel_variants": {c: len(v[0]) for c, v in panel_sites.items()}, "omni_samples": len(omni_samples),
               "omni_ref_switched_sites": int(n_flip),
               "multiallelic_sites": int(sum(len(v) for v in extra.values()))}
    (out / "testdata_summary.json").write_text(json.dumps(summary, indent=1))
    return summary
