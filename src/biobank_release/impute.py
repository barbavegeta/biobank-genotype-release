"""Imputed release: BGEN writing, assembly, validation, and scoring against the participants' true genotypes.

Beagle 5.5 phases and imputes the released participants against the held-out reference panel. The BGEN v1.2 files
(layout 2, 8 bits, unphased) carry Beagle's genotype probabilities (GP), with ploidy set from genetic sex and
position: haploid for males on chrX outside the pseudoautosomal regions, diploid everywhere else. (PLINK 2's BGEN
export, after merging the PARs back into chrX, writes unphased male PAR genotypes as haploid, and keeps them diploid
only under a PAR1/PAR2 chromosome code; hence this writer.) PLINK 2 reads a sample of variants back as an independent
check. Scoring reads the restricted linkage to the 1000 Genomes genotypes and writes aggregates only.

Beagle prints DS and GP with at most two decimals (0, 0.5, 0.25, 1.75); the text dumps are parsed exactly, as
integer hundredths, by a vectorised byte-level parser that rejects any other number format.
"""

from __future__ import annotations

import gzip
import json
import re
import struct
import zlib
from dataclasses import dataclass
from itertools import zip_longest
from pathlib import Path

import numpy as np
import pandas as pd

from .bgensubset import ZLIB_LEVEL, _genotype_block, _read_header, _variant_id_block
from .releasedocs import normalise_bgi, sha256

MAF_BINS = [(0.0, 0.001), (0.001, 0.005), (0.005, 0.01), (0.01, 0.05), (0.05, 0.5)]   # (lo, hi]
MAF_LABELS = ["<=0.1%", "0.1-0.5%", "0.5-1%", "1-5%", ">5%"]
SUPERPOPS = ["AFR", "AMR", "EAS", "EUR", "SAS"]
GROUPS = ["all"] + SUPERPOPS + ["female", "male"]
SUMS = ["genotypes", "sx", "sy", "sxx", "syy", "sxy"]
PAR1_END, PAR2_START = 2_781_479, 155_701_383                        # GRCh38
BLOCK = 2000                                                         # lines per vectorised block
DS_TOLERANCE = 0.06        # BGEN dosage vs Beagle DS: both printed to 2 decimals, GP renormalised, 8-bit rounding
READBACK_TOLERANCE = 0.005  # PLINK 2's reading of the BGEN vs this module's reading


def region_class(chrom: str, pos: int) -> str:
    if chrom != "X":
        return f"chr{chrom}"
    return "chrX_PAR" if pos <= PAR1_END or pos >= PAR2_START else "chrX_nonPAR"


def maf_bin(maf: float) -> int:
    for i, (lo, hi) in enumerate(MAF_BINS):
        if lo < maf <= hi:
            return i
    raise ValueError(f"MAF {maf} outside (0, 0.5]")


def read_sample_file(path: Path) -> pd.DataFrame:
    """Release .sample file: ID and genetic sex (1 male, 2 female), in release order."""
    rows = [line.split() for line in Path(path).read_text().splitlines()[2:]]
    return pd.DataFrame({"pid": [r[0] for r in rows], "sex": [int(r[3]) for r in rows]})


def _open(path: Path, mode: str = "rt"):
    return gzip.open(path, mode) if str(path).endswith(".gz") else open(path, mode)


# ------------------------------------------------------------------------------------------------ text parsing

def line_blocks(path: Path, n: int = BLOCK):
    """Lines (bytes) of a text file in blocks of up to n; within a block, every line has the same number of fields
    (a block ends early where the count changes, as at a PAR boundary)."""
    with _open(path, "rb") as fh:
        pending: list[bytes] = []
        for line in fh:
            if pending and line.count(b"\t") != pending[0].count(b"\t"):
                yield pending
                pending = []
            pending.append(line)
            if len(pending) == n:
                yield pending
                pending = []
        if pending:
            yield pending


def _tokens(lines: list[bytes]):
    """'KEY<TAB>TOKEN<TAB>...<NL>' lines with equal field counts -> keys, bytes, token starts and lengths."""
    buf = b"".join(lines)
    if not buf.endswith(b"\n"):
        raise ValueError("unterminated line")
    b = np.frombuffer(buf + b"\0\0\0\0", dtype=np.uint8)
    ends = np.flatnonzero((b == 9) | (b == 10))
    n = len(lines)
    per = len(ends) // n
    if per < 2 or per * n != len(ends) or not (b[ends[per - 1::per]] == 10).all():
        raise ValueError("lines have different numbers of fields")
    starts = np.empty_like(ends)
    starts[0], starts[1:] = 0, ends[:-1] + 1
    keys = [line[:line.index(b"\t")].decode() for line in lines]
    return keys, b, starts.reshape(n, per)[:, 1:], (ends - starts).reshape(n, per)[:, 1:]


def _bad(b, s, L, ok, keys, what):
    i, j = map(int, np.argwhere(~ok)[0])
    tok = bytes(b[s[i, j]:s[i, j] + L[i, j]]).decode(errors="replace")
    raise ValueError(f"unexpected {what} {tok!r} at {keys[i]}")


MISSING = -1


def parse_hundredths(lines: list[bytes], missing_ok: bool = False) -> tuple[list[str], np.ndarray]:
    """Numbers printed with at most two decimals (0, 2, 0.5, 1.25) -> keys and exact int16 hundredths; with
    `missing_ok`, '.' is read as MISSING."""
    keys, b, s, L = _tokens(lines)
    d0, dot, d1, d2 = (b[s + k].astype(np.int16) for k in range(4))
    d0, d1, d2 = d0 - 48, d1 - 48, d2 - 48
    digit = lambda d: (d >= 0) & (d <= 9)                       # noqa: E731
    ok = digit(d0) & ((L == 1) | ((dot == 46) & digit(d1) & ((L == 3) | ((L == 4) & digit(d2)))))
    missing = (L == 1) & (d0 == -2) if missing_ok else np.zeros_like(ok)
    if not (ok | missing).all():
        _bad(b, s, L, ok | missing, keys, "number")
    v = d0 * 100 + np.where(L >= 3, d1 * 10, 0) + np.where(L == 4, d2, 0)
    return keys, np.where(missing, MISSING, v)


def parse_genotypes(lines: list[bytes]) -> tuple[list[str], np.ndarray, np.ndarray]:
    """Biallelic GT tokens ('0|1', '1/1', '0', '.', './.') -> keys, ALT allele counts (NaN missing), ploidy."""
    keys, b, s, L = _tokens(lines)
    a0, sep, a1 = (b[s + k].astype(np.int16) for k in range(3))
    dip = (L == 3) & ((sep == 124) | (sep == 47))
    allele = lambda a: (a == 48) | (a == 49)                    # noqa: E731
    missing = (a0 == 46) & ((L == 1) | (dip & (a1 == 46)))
    ok = missing | ((L == 1) & allele(a0)) | (dip & allele(a0) & allele(a1))
    if not ok.all():
        _bad(b, s, L, ok, keys, "genotype")
    count = np.where(dip, a0 + a1 - 96, a0 - 48).astype(float)
    count[missing] = np.nan
    return keys, count, np.where(L == 1, 1, 2)


# ------------------------------------------------------------------------------------------------ BGEN

def round_to_bits(p: np.ndarray, bits: int = 8) -> np.ndarray:
    """Rows of probabilities summing to 1 -> integers summing to 2^bits - 1, as the BGEN spec rounds them: floors,
    then +1 to the entries with the largest remainders. Each value is within 1/(2^bits - 1) of the scaled input."""
    scale = (1 << bits) - 1
    x = p * scale
    fl = np.floor(x)
    short = np.rint(scale - fl.sum(axis=1)).astype(np.int64)
    rank = np.argsort(np.argsort(-(x - fl), axis=1, kind="stable"), axis=1, kind="stable")
    return (fl + (rank < short[:, None])).astype(np.uint8)


@dataclass
class _Layout:
    """Where each sample's GP values sit in a dump line (Beagle writes three for a diploid genotype, '.' for a
    haploid one), and where its stored BGEN values sit in the probability block."""
    header: bytes
    n_gp: int
    gp_dip: np.ndarray
    gp_hap: np.ndarray
    hap: np.ndarray
    out_dip: np.ndarray
    out_hap: np.ndarray
    n_stored: int


def _layout(ploidy: np.ndarray) -> _Layout:
    width = np.where(ploidy == 2, 3, 1)
    gp_start = np.concatenate([[0], np.cumsum(width)[:-1]])
    out_start = np.concatenate([[0], np.cumsum(ploidy)[:-1]])
    dip, hap = ploidy == 2, ploidy == 1
    header = (struct.pack("<IHBB", len(ploidy), 2, int(ploidy.min()), int(ploidy.max()))
              + ploidy.astype(np.uint8).tobytes() + bytes([0, 8]))           # unphased, 8 bits
    return _Layout(header, int(width.sum()), gp_start[dip][:, None] + np.arange(3), gp_start[hap],
                   np.flatnonzero(hap), out_start[dip][:, None] + np.arange(2), out_start[hap], int(ploidy.sum()))


def _encode(gp: np.ndarray) -> np.ndarray:
    """(..., k) GP in hundredths -> 8-bit BGEN values (..., k), each row renormalised to sum to 1."""
    flat = gp.reshape(-1, gp.shape[-1]).astype(float)
    total = flat.sum(axis=1, keepdims=True)
    if (total <= 0).any():
        raise ValueError("genotype probabilities summing to zero")
    return round_to_bits(flat / total).reshape(gp.shape)


def _id_block(vid: str, chrom: str, pos: int, ref: str, alt: str) -> bytes:
    s16 = lambda t: struct.pack("<H", len(t)) + t                # noqa: E731
    s32 = lambda t: struct.pack("<I", len(t)) + t                # noqa: E731
    v = vid.encode()
    return s16(v) + s16(v) + s16(chrom.encode()) + struct.pack("<IH", pos, 2) + s32(ref.encode()) + s32(alt.encode())


def _bgen_header(samples: list[str], n_var: int) -> bytes:
    flags = 1 | 2 << 2 | 1 << 31                                 # zlib, layout 2, sample identifiers
    ids = b"".join(struct.pack("<H", len(s)) + s.encode() for s in samples)
    sample_block = struct.pack("<2I", 8 + len(ids), len(samples)) + ids
    return struct.pack("<4I", 20 + len(sample_block), 20, n_var, len(samples)) + b"bgen" + struct.pack("<I", flags) \
        + sample_block


def _variant_rows(path: Path):
    with _open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            yield dict(zip(header, line.rstrip("\n").split("\t")))


def write_bgen(gp_dump: Path, ds_dump: Path, variants: Path, order: list[str], samples: pd.DataFrame, out: Path,
               level: int = ZLIB_LEVEL) -> dict:
    """BGEN v1.2 from Beagle's output. `gp_dump` lines: ID, then every sample's GP values, tab-separated, samples in
    `order` ('.' for haploid genotypes, whose probabilities are their dosage: P(ALT) = DS); `ds_dump` lines: ID and
    every sample's DS; `variants`: the per-variant table, in the same order; `samples` (pid, sex): the BGEN order."""
    if order != samples["pid"].tolist():
        raise ValueError("Beagle output samples are not in release order")
    male = (samples["sex"] == 1).to_numpy()
    layouts = {"diploid": _layout(np.full(len(male), 2)), "haploid_males": _layout(np.where(male, 1, 2))}
    rows = _variant_rows(variants)
    n_var, n_haploid = 0, 0
    with open(out, "wb") as fh, _open(ds_dump, "rb") as ds_fh:
        fh.write(_bgen_header(order, 0))
        for lines in line_blocks(gp_dump):
            keys, gp = parse_hundredths(lines, missing_ok=True)
            meta = [next(rows) for _ in keys]
            ds_lines = [ds_fh.readline() for _ in keys]
            if not all(ds_lines):
                raise ValueError("dosage dump ends before the GP dump")
            ds_keys, ds = parse_hundredths(ds_lines)
            if [m["id"] for m in meta] != keys or ds_keys != keys:
                raise ValueError(f"GP dump, dosage dump and variant table out of step near {keys[0]}")
            kinds = {"haploid_males" if region_class(m["chrom"], int(m["pos"])) == "chrX_nonPAR" else "diploid"
                     for m in meta}
            if len(kinds) != 1:
                raise ValueError(f"block mixes ploidy layouts near {keys[0]}")
            kind = kinds.pop()
            lay = layouts[kind]
            if gp.shape[1] != lay.n_gp:
                raise ValueError(f"{keys[0]}: {gp.shape[1]} GP values, expected {lay.n_gp} for {kind}")
            stored = np.empty((len(keys), lay.n_stored), dtype=np.uint8)
            dip_gp = gp[:, lay.gp_dip]
            if (dip_gp == MISSING).any() or (gp[:, lay.gp_hap] != MISSING).any():
                raise ValueError(f"GP missing for a diploid genotype, or given for a haploid one, near {keys[0]}")
            stored[:, lay.out_dip] = _encode(dip_gp)[..., :2]
            if len(lay.out_hap):
                alt = ds[:, lay.hap]
                if (alt > 100).any():
                    raise ValueError(f"haploid dosage above 1 near {keys[0]}")
                stored[:, lay.out_hap] = _encode(np.stack([100 - alt, alt], axis=-1))[..., 0]
            for m, row in zip(meta, stored):
                raw = lay.header + row.tobytes()
                comp = zlib.compress(raw, level)
                fh.write(_id_block(m["id"], m["chrom"], int(m["pos"]), m["ref"], m["alt"])
                         + struct.pack("<2I", len(comp) + 4, len(raw)) + comp)
            n_var += len(keys)
            n_haploid += len(keys) if kind == "haploid_males" else 0
        if next(rows, None) is not None or ds_fh.readline():
            raise ValueError("variant table or dosage dump has more rows than the GP dump")
        fh.seek(8)
        fh.write(struct.pack("<I", n_var))
    return {"variants": n_var, "samples": len(order), "variants_with_haploid_males": n_haploid}


def bgen_dosages(path: Path):
    """Yield (variant id, rsid, ALT dosage per sample, ploidy per sample) from an unphased 8-bit BGEN v1.2
    (layout 2, REF first): diploid samples store P(REF/REF), P(REF/ALT); haploid ones P(REF)."""
    layouts: dict[bytes, tuple] = {}
    with open(path, "rb") as fh:
        _, n_var, _, _ = _read_header(fh)
        for _ in range(n_var):
            idb = _variant_id_block(fh)
            (k,) = struct.unpack("<H", idb[:2])
            varid = idb[2:2 + k].decode()
            (k2,) = struct.unpack("<H", idb[2 + k:4 + k])
            rsid = idb[4 + k:4 + k + k2].decode()
            raw = _genotype_block(fh)
            (n,) = struct.unpack("<I", raw[:4])
            if raw[8 + n] != 0 or raw[9 + n] != 8:
                raise ValueError(f"{rsid}: only unphased 8-bit BGEN is supported")
            ploidy_b = raw[8:8 + n]
            lay = layouts.get(ploidy_b)
            if lay is None:
                p = np.frombuffer(ploidy_b, dtype=np.uint8)
                pl = (p & 0x3F).astype(int)
                if set(np.unique(pl).tolist()) - {1, 2}:
                    raise ValueError("ploidy other than 1 or 2")
                start = np.concatenate([[0], np.cumsum(pl)[:-1]])
                lay = layouts[ploidy_b] = (pl, start, np.minimum(start + 1, int(pl.sum()) - 1), (p & 0x80) > 0)
            pl, start, second_at, missing = lay
            probs = np.frombuffer(raw, dtype=np.uint8, offset=10 + n).astype(float) / 255
            first, second = probs[start], np.where(pl == 2, probs[second_at], 0.0)
            dose = np.where(pl == 2, 2 - 2 * first - second, 1 - first)
            dose[missing] = np.nan
            yield varid, rsid, dose, pl


# ------------------------------------------------------------------------------------------------ scoring

def _block_sums(x: np.ndarray, y: np.ndarray, m: np.ndarray, onehot: np.ndarray) -> np.ndarray:
    """Per variant and sample group: genotypes, sum x, sum y, sum x2, sum y2, sum xy -> (variants, groups, 6)."""
    xm, ym = x * m, y * m
    return np.stack([m @ onehot, xm @ onehot, ym @ onehot, (xm * x) @ onehot, (ym * y) @ onehot, (xm * y) @ onehot],
                    axis=2)


def _r2(s: np.ndarray) -> np.ndarray:
    """Squared correlation from pooled sums (..., 6); NaN where either side does not vary."""
    n, sx, sy, sxx, syy, sxy = (s[..., i] for i in range(6))
    with np.errstate(invalid="ignore", divide="ignore"):
        vx, vy = sxx / n - (sx / n) ** 2, syy / n - (sy / n) ** 2
        r2 = (sxy / n - sx / n * sy / n) ** 2 / (vx * vy)
    return np.where((vx > 1e-9) & (vy > 1e-9), r2, np.nan)


class _Lines:
    """Text lines read in step with a sorted stream of variant keys (CHR:POS:REF:ALT): `take` returns the lines of the
    wanted keys among those up to a position, skipping the others. Several variants can share a position and a block
    can end between them, so unwanted lines at the block's last position are held for the next block."""

    def __init__(self, path: Path):
        self.fh = _open(path, "rb")
        self.next = self.fh.readline()
        self.held: dict[str, bytes] = {}

    @staticmethod
    def _pos(line: bytes) -> int:
        return int(line.split(b":", 2)[1])

    def take(self, wanted: set[str], up_to: int) -> dict[str, bytes]:
        found = {}
        held, self.held = self.held, {}

        def sort(key: str, line: bytes):
            if key in wanted:
                found[key] = line
            elif self._pos(line) == up_to:
                self.held[key] = line

        for key, line in held.items():
            sort(key, line)
        while self.next and self._pos(self.next) <= up_to:
            sort(self.next[:self.next.index(b"\t")].decode(), self.next)
            self.next = self.fh.readline()
        return found


def score_chromosome(chrom: str, dosage: Path, variants: Path, truth: Path, reference_ac: Path,
                     samples: pd.DataFrame) -> tuple[dict, pd.DataFrame]:
    """Accuracy of every imputed (not genotyped) variant of one chromosome against the true genotypes.

    `samples` (release order): pid, sex (1/2), superpop. Male haploid genotypes and dosages (chrX outside the PARs)
    are counted on the diploid scale (0 or 2) so they pool with females'. Returns pooled sums per region class, MAF
    bin (reference panel) and sample group, and a per-variant table: reference MAF, Beagle AF and DR2, true r2 over
    all participants, MAF among them.
    """
    n = len(samples)
    male = (samples["sex"] == 1).to_numpy()
    onehot = np.zeros((n, len(GROUPS)))
    onehot[:, 0] = 1
    for j, sp in enumerate(SUPERPOPS, start=1):
        onehot[:, j] = (samples["superpop"] == sp).to_numpy()
    onehot[:, 6], onehot[:, 7] = ~male, male

    ref_rows = _variant_rows_plain(reference_ac)
    truth_lines = _Lines(truth)
    rows = _variant_rows(variants)
    sums: dict[tuple[str, int], np.ndarray] = {}
    n_variants: dict[tuple[str, int], int] = {}
    table = []
    counts = {"variants_in_output": 0, "genotyped": 0, "imputed_scored": 0}
    for lines in line_blocks(dosage):
        keys, ds = parse_hundredths(lines)
        meta = [next(rows) for _ in keys]
        if [m["id"] for m in meta] != keys:
            raise ValueError(f"dosage dump and variant table out of step near {keys[0]}")
        counts["variants_in_output"] += len(keys)
        pick = [i for i, m in enumerate(meta) if m["imputed"] == "1"]
        counts["genotyped"] += len(keys) - len(pick)
        maf = {}
        for i in pick:
            vid, ac, an = _advance(ref_rows, keys[i])
            maf[i] = min(ac / an, 1 - ac / an)
        found = truth_lines.take({keys[i] for i in pick}, int(meta[-1]["pos"]))
        missing = [keys[i] for i in pick if keys[i] not in found]
        if missing:
            raise ValueError(f"no true genotypes for {len(missing)} imputed variants, e.g. {missing[0]}")
        if not pick:
            continue
        _, x, _ = parse_genotypes([found[keys[i]] for i in pick])
        y = ds[pick] / 100.0
        cls = [region_class(chrom, int(meta[i]["pos"])) for i in pick]
        nonpar = np.array([c == "chrX_nonPAR" for c in cls])
        hap = nonpar[:, None] & male[None, :]
        m = ~np.isnan(x)
        x = np.nan_to_num(x)
        alt, alleles = (x * m).sum(axis=1), (m * np.where(hap, 1, 2)).sum(axis=1)
        x, y = np.where(hap, 2 * x, x), np.where(hap, 2 * y, y)
        s = _block_sums(x, y, m.astype(float), onehot)
        r2 = _r2(s[:, 0, :])
        for k, i in enumerate(pick):
            b = maf_bin(maf[i])
            key = (cls[k], b)
            sums[key] = sums.get(key, 0) + s[k]
            n_variants[key] = n_variants.get(key, 0) + 1
            f = alt[k] / alleles[k]
            table.append((keys[i], cls[k], MAF_LABELS[b], maf[i], float(meta[i]["af"]), float(meta[i]["dr2"]), r2[k],
                          min(f, 1 - f)))
        counts["imputed_scored"] += len(pick)
    if next(rows, None) is not None:
        raise ValueError("variant table has more rows than the dosage dump")
    result = {"chrom": chrom, "counts": counts, "participants": n,
              "group_sizes": {g: int(onehot[:, j].sum()) for j, g in enumerate(GROUPS)},
              "sums": [{"class": c, "maf_bin": MAF_LABELS[b], "variants": n_variants[(c, b)],
                        "by_group": {g: dict(zip(SUMS, s[j].tolist())) for j, g in enumerate(GROUPS)}}
                       for (c, b), s in sorted(sums.items())]}
    return result, pd.DataFrame(table, columns=["id", "class", "maf_bin", "maf_reference", "af_beagle", "dr2",
                                                "r2_true", "maf_participants"])


def _variant_rows_plain(path: Path):
    with _open(path) as fh:
        for line in fh:
            vid, ac, an = line.rstrip("\n").split("\t")
            yield vid, int(ac), int(an)


def _advance(rows, key: str):
    """Next row of a reference table (same order as the imputed variants, a superset of them) with this key."""
    for row in rows:
        if row[0] == key:
            return row
    raise ValueError(f"{key} not in the reference allele counts")


def _pooled_r2(d: dict) -> float:
    return float(_r2(np.array([d[k] for k in SUMS])))


def summarise_scores(score_files: list[Path], variant_tables: list[Path]) -> dict:
    """Aggregate r2 by scope (region class, plus chrX as a whole), MAF bin and group; calibration of DR2."""
    scores = [json.loads(Path(f).read_text()) for f in score_files]
    pooled: dict[tuple[str, str], dict] = {}
    for sc in scores:
        for entry in sc["sums"]:
            for scope in [entry["class"]] + (["chrX"] if entry["class"].startswith("chrX_") else []):
                acc = pooled.setdefault((scope, entry["maf_bin"]),
                                        {"variants": 0, "by_group": {g: dict.fromkeys(SUMS, 0.0) for g in GROUPS}})
                acc["variants"] += entry["variants"]
                for g in GROUPS:
                    for k in SUMS:
                        acc["by_group"][g][k] += entry["by_group"][g][k]
    rank = {m: i for i, m in enumerate(MAF_LABELS)}
    agg = pd.DataFrame([{"class": scope, "maf_bin": mb, "group": g, "variants": acc["variants"],
                         "genotypes": int(acc["by_group"][g]["genotypes"]),
                         "aggregate_r2": round(_pooled_r2(acc["by_group"][g]), 4)}
                        for (scope, mb), acc in pooled.items() for g in GROUPS
                        if acc["by_group"][g]["genotypes"] > 0])
    agg = agg.sort_values(["class", "group", "maf_bin"], key=lambda c: c.map(rank) if c.name == "maf_bin" else c)

    per_var = pd.concat([pd.read_csv(f, sep="\t", usecols=["class", "maf_bin", "dr2", "r2_true"])
                         for f in variant_tables], ignore_index=True)
    no_r2 = int(per_var["r2_true"].isna().sum())
    per_var = pd.concat([per_var, per_var[per_var["class"].str.startswith("chrX_")].assign(**{"class": "chrX"})],
                        ignore_index=True).dropna(subset=["r2_true"])
    per_var["dr2_bin"] = pd.cut(per_var["dr2"].clip(0, 1), np.linspace(0, 1, 11), include_lowest=True)
    stats = {"variants": ("r2_true", "size"), "mean_dr2": ("dr2", "mean"), "mean_r2_true": ("r2_true", "mean")}
    by_dr2 = per_var.groupby(["class", "dr2_bin"], observed=True).agg(**stats).reset_index()
    by_dr2["dr2_bin"] = by_dr2["dr2_bin"].astype(str)
    by_maf = per_var.groupby(["class", "maf_bin"], observed=True).agg(**stats).reset_index()
    by_maf = by_maf.sort_values(["class", "maf_bin"], key=lambda c: c.map(rank) if c.name == "maf_bin" else c)
    corr = {c: round(float(np.corrcoef(g["dr2"], g["r2_true"])[0, 1]), 4) if len(g) > 2 and g["dr2"].std() > 0
            and g["r2_true"].std() > 0 else None for c, g in per_var.groupby("class")}
    return {
        "participants": scores[0]["participants"],
        "group_sizes": scores[0]["group_sizes"],
        "counts": {sc["chrom"]: sc["counts"] for sc in scores},
        "maf_bins": MAF_LABELS,
        "aggregate_r2": agg.to_dict(orient="records"),
        "calibration_by_dr2": by_dr2.round(4).to_dict(orient="records"),
        "calibration_by_maf": by_maf.round(4).to_dict(orient="records"),
        "dr2_vs_true_r2_correlation": corr,
        "imputed_variants_monomorphic_among_participants": no_r2,
        "_tables": {"aggregate_r2": agg, "calibration_by_dr2": by_dr2, "calibration_by_maf": by_maf},
    }


# ------------------------------------------------------------------------------------------------ assembly

def _beagle_version(log: Path) -> str:
    m = re.search(r"(beagle\.\S+\.jar)\s+\(version ([\d.]+)\)", Path(log).read_text())
    return f"Beagle {m.group(2)} ({m.group(1)})" if m else "Beagle 5.5"


def assemble(staged: Path, stats: list[Path], beagle_logs: list[Path], reference_ac: list[Path], release_dir: Path,
             release_id: str, freeze_date: str, seed: int, threads: int, out: Path) -> dict:
    """Lay out the imputed release: bgen/, samples/, variants/, manifest, data dictionary, notes, counts."""
    for sub in ("bgen", "samples", "variants"):
        (out / sub).mkdir(parents=True, exist_ok=True)
    chroms = []
    for bgen in sorted(staged.glob(f"imputed_{release_id}_chr*.bgen")):
        chrom = bgen.stem.split("_chr")[-1]
        chroms.append(chrom)
        (out / "bgen" / bgen.name).write_bytes(bgen.read_bytes())
        bgi = out / "bgen" / (bgen.name + ".bgi")
        bgi.write_bytes((staged / (bgen.name + ".bgi")).read_bytes())
        normalise_bgi(bgi, freeze_date)
        (out / "variants" / f"imputed_{release_id}_chr{chrom}.variants.tsv.gz").write_bytes(
            (staged / f"imputed_{chrom}.variants.tsv.gz").read_bytes())
    sample_src = release_dir / "samples" / f"array_{release_id}.sample"
    (out / "samples" / f"imputed_{release_id}.sample").write_bytes(sample_src.read_bytes())

    seg = pd.concat([pd.read_csv(f, sep="\t", dtype={"segment": str}) for f in stats],
                    ignore_index=True).sort_values("segment")
    ref_counts = {Path(f).name.split("_")[1].split(".")[0]: sum(1 for _ in _open(f)) for f in reference_ac}
    per_chrom = {}
    for c in chroms:
        v = pd.read_csv(out / "variants" / f"imputed_{release_id}_chr{c}.variants.tsv.gz", sep="\t",
                        usecols=["imputed", "dr2"])
        imp = v[v["imputed"] == 1]
        per_chrom[c] = {"variants": int(len(v)), "genotyped": int((v["imputed"] == 0).sum()), "imputed": int(len(imp)),
                        "imputed_dr2_at_least_0.3": int((imp["dr2"] >= 0.3).sum()),
                        "imputed_dr2_at_least_0.8": int((imp["dr2"] >= 0.8).sum()),
                        "reference_variants": ref_counts.get(c)}
    counts = {
        "release_id": release_id, "participants": len(read_sample_file(sample_src)), "per_chromosome": per_chrom,
        "segments": seg.to_dict(orient="records"),
        "male_het_calls_set_missing": int(seg["male_het_calls_set_missing"].sum()),
        "beagle": _beagle_version(beagle_logs[0]), "seed": seed, "threads": threads,
    }
    data_dictionary(release_id).to_csv(out / "data_dictionary.tsv", sep="\t", index=False)
    (out / "imputation_notes.md").write_text(notes(counts))
    (out / "counts.json").write_text(json.dumps(counts, indent=1) + "\n")
    rows = [{"path": p.relative_to(out).as_posix(), "bytes": p.stat().st_size, "sha256": sha256(p)}
            for p in sorted(out.rglob("*")) if p.is_file() and p.name != "manifest.tsv"]
    pd.DataFrame(rows).to_csv(out / "manifest.tsv", sep="\t", index=False)
    return counts


def data_dictionary(release_id: str) -> pd.DataFrame:
    rows = [
        ("bgen/imputed_{r}_chr<chrom>.bgen", "file", "Imputed genotypes: BGEN v1.2, layout 2, zlib, 8 bits, "
         "unphased, REF allele first. Probabilities are Beagle's genotype posteriors (GP), renormalised to sum to "
         "1; for haploid genotypes, which Beagle reports as a dosage only, P(ALT) = DS. Ploidy follows genetic sex: "
         "on chrX outside the PARs males are haploid; everywhere else every participant is diploid. Variant ID and rsid fields both hold CHR:POS:REF:ALT."),
        ("bgen/imputed_{r}_chr<chrom>.bgen.bgi", "file", "bgenix index of the BGEN file"),
        ("samples/imputed_{r}.sample", "file", "Participants in BGEN order (pseudonymised IDs), with genetic sex"),
        ("variants/imputed_{r}_chr<chrom>.variants.tsv.gz", "file", "One row per variant, in BGEN order"),
        ("id", "variants column", "Variant ID, CHR:POS:REF:ALT (GRCh38)"),
        ("chrom", "variants column", "Chromosome (20, X)"),
        ("pos", "variants column", "GRCh38 position"),
        ("ref", "variants column", "Reference allele"),
        ("alt", "variants column", "Alternate allele"),
        ("af", "variants column", "Beagle's estimated ALT allele frequency among the participants"),
        ("dr2", "variants column", "Beagle's dosage R-squared: estimated squared correlation between the imputed "
         "and the true ALT dosage"),
        ("imputed", "variants column", "1 if imputed, 0 if genotyped on the array"),
    ]
    return pd.DataFrame([(n.format(r=release_id), k, d) for n, k, d in rows], columns=["name", "kind", "description"])


def notes(c: dict) -> str:
    lines = [f"# Imputed genotypes, release {c['release_id']}", "",
             f"{c['participants']} participants of release {c['release_id']}, phased and imputed with {c['beagle']} "
             f"(seed {c['seed']}, {c['threads']} threads) against the held-out 1000 Genomes high-coverage reference "
             "panel (biallelic SNVs and indels polymorphic in the reference samples), with Beagle's GRCh38 "
             "PLINK-format genetic map.", "",
             "| Chromosome | Variants | Genotyped | Imputed | Imputed, DR2 >= 0.3 | Imputed, DR2 >= 0.8 |",
             "|---|---|---|---|---|---|"]
    for chrom, d in c["per_chromosome"].items():
        lines.append(f"| {chrom} | {d['variants']:,} | {d['genotyped']:,} | {d['imputed']:,} | "
                     f"{d['imputed_dr2_at_least_0.3']:,} | {d['imputed_dr2_at_least_0.8']:,} |")
    lines += ["", "chrX is imputed in three segments (PAR1, non-PAR, PAR2). Outside the PARs male genotypes are "
              "haploid, as in the reference panel: homozygous array calls keep their allele and heterozygous calls "
              f"in males ({c['male_het_calls_set_missing']:,}) are set to missing before imputation.", "",
              "Variants are not filtered on imputation quality: `dr2` in the variant tables is there for each "
              "analysis to choose its own threshold.", ""]
    return "\n".join(lines)


# ------------------------------------------------------------------------------------------------ validation

def read_vcf_ds(path: Path) -> tuple[list[str], dict[str, tuple[np.ndarray, np.ndarray]]]:
    """Samples, and per variant ID each sample's DS and GT ploidy, from a small VCF (PLINK 2's readback).

    PLINK 2 holds male chrX dosages on the diploid scale: its VCF export writes a haploid GT, with DS from 0 to 1,
    only for a homozygous hardcall, and otherwise a diploid GT with the dosage doubled. The GT ploidy says which."""
    samples, ds = [], {}
    with _open(path) as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            f = line.rstrip("\n").split("\t")
            if line.startswith("#"):
                samples = f[9:]
                continue
            keys = f[8].split(":")
            gt, k = keys.index("GT"), keys.index("DS")
            fields = [g.split(":") for g in f[9:]]
            ds[f[2]] = (np.array([g[k] for g in fields], dtype=float),
                        np.array([1 if len(re.split(r"[/|]", g[gt])) == 1 else 2 for g in fields]))
    return samples, ds


def _dosage_rows(path: Path):
    for lines in line_blocks(path):
        keys, ds = parse_hundredths(lines)
        yield from zip(keys, ds / 100.0)


def validate(imputed_dir: Path, dosage_files: list[Path], readback_files: list[Path], release_dir: Path,
             release_id: str) -> dict:
    """Checks before publishing; any failure fails the pipeline."""
    checks: dict[str, dict] = {}

    def check(name: str, failures: list, **extra):
        checks[name] = {"passed": not failures, "n_failures": len(failures), "failures": failures[:20], **extra}

    manifest = pd.read_csv(imputed_dir / "manifest.tsv", sep="\t")
    on_disk = {p.relative_to(imputed_dir).as_posix() for p in imputed_dir.rglob("*")
               if p.is_file() and p.name != "manifest.tsv"}
    fails = [f"not in manifest: {p}" for p in sorted(on_disk - set(manifest["path"]))]
    fails += [f"missing: {p}" for p in sorted(set(manifest["path"]) - on_disk)]
    fails += [f"checksum: {r.path}" for r in manifest.itertuples()
              if r.path in on_disk and sha256(imputed_dir / r.path) != r.sha256]
    check("files", fails, files=len(manifest))

    release = read_sample_file(release_dir / "samples" / f"array_{release_id}.sample")
    imputed_samples = read_sample_file(imputed_dir / "samples" / f"imputed_{release_id}.sample")
    sample_fails = [] if imputed_samples.equals(release) else ["sample file differs from the release's"]
    privacy = [p for p in imputed_samples["pid"] if not re.fullmatch(r"P\d{7}", p)]
    male = (release["sex"] == 1).to_numpy()

    def chrom_of(p: Path) -> str:
        return re.search(r"_(?:chr)?([0-9XY]+)\.", p.name).group(1)

    dosage_by_chrom = {chrom_of(Path(f)): Path(f) for f in dosage_files}
    readback = {chrom_of(Path(f)): read_vcf_ds(Path(f)) for f in readback_files}
    var_fails, dose_fails, ploidy_fails, rb_fails = [], [], [], []
    max_diff, sum_diff, n_geno, n_var, rb_n, rb_max = 0.0, 0.0, 0, 0, 0, 0.0
    for bgen in sorted((imputed_dir / "bgen").glob("*.bgen")):
        chrom = chrom_of(bgen)
        with open(bgen, "rb") as fh:
            _, nv, _, ids = _read_header(fh)
        if ids != release["pid"].tolist():
            sample_fails.append(f"{bgen.name}: samples differ from the release")
        rb_samples, rb_ds = readback.get(chrom, ([], {}))
        if rb_samples != release["pid"].tolist():
            rb_fails.append(f"{bgen.name}: PLINK 2 readback samples differ from the release")
        table = pd.read_csv(imputed_dir / "variants" / f"imputed_{release_id}_chr{chrom}.variants.tsv.gz",
                            sep="\t", dtype={"chrom": str})
        if len(table) != nv:
            var_fails.append(f"{bgen.name}: {nv} variants, table has {len(table)}")
        bad = table[~table["dr2"].between(0, 1) | ~table["af"].between(0, 1) | ~table["imputed"].isin([0, 1])]
        var_fails += [f"{bgen.name}: AF/DR2/imputed out of range at {v}" for v in bad["id"].head(5)]
        rb_seen = 0
        for dump_row, bgen_row, vid in zip_longest(_dosage_rows(dosage_by_chrom[chrom]), bgen_dosages(bgen),
                                                   table["id"]):
            if dump_row is None or bgen_row is None or vid is None:
                var_fails.append(f"{bgen.name}: BGEN, variant table and Beagle output differ in length")
                break
            (key, d), (varid, rsid, dose, pl) = dump_row, bgen_row
            if not key == vid == varid == rsid:
                var_fails.append(f"{bgen.name}: variant {n_var} is {rsid} in BGEN, {vid} in table, {key} in VCF")
                break
            diff = np.abs(dose - d)
            worst = float(diff.max()) if not np.isnan(diff).any() else np.inf
            if worst > DS_TOLERANCE:
                dose_fails.append(f"{bgen.name}: {vid} dosage differs from Beagle's DS by {worst:.4f}")
            max_diff, sum_diff = max(max_diff, worst), sum_diff + float(diff.sum())
            hap = male & (region_class(chrom, int(vid.split(":")[1])) == "chrX_nonPAR")
            if not np.array_equal(pl, np.where(hap, 1, 2)):
                ploidy_fails.append(f"{bgen.name}: ploidy at {vid}")
            if vid in rb_ds:
                rb_seen += 1
                rb_dose, rb_ploidy = rb_ds[vid]
                rb_diff = float(np.abs(rb_dose - np.where((pl == 1) & (rb_ploidy == 2), 2, 1) * dose).max())
                rb_max = max(rb_max, rb_diff)
                if rb_diff > READBACK_TOLERANCE:
                    rb_fails.append(f"{bgen.name}: PLINK 2 reads {vid} differently (by {rb_diff:.4f})")
            n_geno += len(d)
            n_var += 1
        if rb_seen != len(rb_ds) or not rb_ds:
            rb_fails.append(f"{bgen.name}: {rb_seen} of {len(rb_ds)} readback variants found")
        rb_n += rb_seen
    check("samples", sample_fails, samples=len(release))
    check("variants", var_fails, variants=n_var)
    check("dosages", dose_fails, genotypes=n_geno, tolerance=DS_TOLERANCE, max_abs_difference=round(max_diff, 4),
          mean_abs_difference=round(sum_diff / max(n_geno, 1), 5))
    check("ploidy", ploidy_fails)
    check("plink2_readback", rb_fails, variants=rb_n, tolerance=READBACK_TOLERANCE,
          max_abs_difference=round(rb_max, 5))
    check("privacy", privacy)
    return {"release_id": release_id, "passed": all(c["passed"] for c in checks.values()), "checks": checks}
