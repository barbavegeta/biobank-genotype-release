"""Remove samples from a BGEN v1.2 file without re-encoding any genotype: the incremental path of a release update.

Each variant's identifying block is copied unchanged; its genotype block is decompressed, the ploidy/missingness
byte and the stored probabilities of the kept samples are sliced out byte for byte, and the block is recompressed.
Supported input is what the release writes: layout 2, zlib, sample identifiers present, biallelic, unphased,
diploid, 8 bits per probability (2 stored bytes per sample). Anything else is refused rather than guessed.
Spec: https://www.bgenformat.org
"""

from __future__ import annotations

import struct
import zlib
from pathlib import Path

import numpy as np

ZLIB_LEVEL = 6


def _read_header(fh) -> tuple[bytes, int, int, list[str]]:
    offset, header_len, n_var, n_samp = struct.unpack("<4I", fh.read(16))
    rest = fh.read(header_len - 12)                  # magic, free data, flags
    (flags,) = struct.unpack("<I", rest[-4:])
    if flags & 3 != 1 or (flags >> 2) & 0xF != 2 or not flags >> 31 & 1:
        raise ValueError("only BGEN layout 2, zlib, with sample identifiers is supported")
    _block_len, n = struct.unpack("<2I", fh.read(8))
    if n != n_samp:
        raise ValueError("sample block count differs from the header")
    ids = []
    for _ in range(n):
        (k,) = struct.unpack("<H", fh.read(2))
        ids.append(fh.read(k).decode())
    fh.seek(4 + offset)
    return rest, n_var, n_samp, ids


def _variant_id_block(fh) -> bytes:
    parts = []
    for _ in range(3):                               # variant id, rsid, chromosome
        raw_len = fh.read(2)
        (k,) = struct.unpack("<H", raw_len)
        parts.append(raw_len + fh.read(k))
    pos_k = fh.read(6)
    (_, n_alleles) = struct.unpack("<IH", pos_k)
    if n_alleles != 2:
        raise ValueError("only biallelic variants are supported")
    parts.append(pos_k)
    for _ in range(n_alleles):
        raw_len = fh.read(4)
        (k,) = struct.unpack("<I", raw_len)
        parts.append(raw_len + fh.read(k))
    return b"".join(parts)


def _genotype_block(fh) -> bytes:
    """The next variant's genotype block, decompressed."""
    total_len, raw_len = struct.unpack("<2I", fh.read(8))
    raw = zlib.decompress(fh.read(total_len - 4))
    if len(raw) != raw_len:
        raise ValueError("genotype block length differs from its header")
    return raw


def same_genotypes(a: Path, b: Path) -> bool:
    """True if two BGEN files hold the same samples, variants and stored probabilities, however compressed."""
    with open(a, "rb") as fa, open(b, "rb") as fb:
        header_a, n_var, _, ids_a = _read_header(fa)
        header_b, n_var_b, _, ids_b = _read_header(fb)
        if (header_a, n_var, ids_a) != (header_b, n_var_b, ids_b):
            return False
        for _ in range(n_var):
            if _variant_id_block(fa) != _variant_id_block(fb) or _genotype_block(fa) != _genotype_block(fb):
                return False
        return not fa.read(1) and not fb.read(1)


def bgen_counts(path: Path) -> tuple[int, int]:
    """(variants, samples) from a BGEN header."""
    with open(path, "rb") as fh:
        _, _, n_var, n_samp = struct.unpack("<4I", fh.read(16))
    return n_var, n_samp


def _subset_genotypes(raw: bytes, n_samp: int, keep: np.ndarray) -> bytes:
    n, k, _pmin, _pmax = struct.unpack("<IHBB", raw[:8])
    ploidy = np.frombuffer(raw, dtype=np.uint8, count=n, offset=8)
    phased, bits = raw[8 + n], raw[9 + n]
    if n != n_samp or k != 2 or phased != 0 or bits != 8 or np.any(ploidy & 0x3F != 2):
        raise ValueError("only unphased, diploid, 8-bit genotype blocks are supported")
    probs = np.frombuffer(raw, dtype=np.uint8, offset=10 + n).reshape(n, 2)
    return b"".join([struct.pack("<IHBB", len(keep), 2, 2, 2), ploidy[keep].tobytes(), bytes([0, 8]),
                     probs[keep].tobytes()])


def subset_bgen(src: Path, dst: Path, keep_ids: list[str]) -> dict:
    """Write `dst`: `src` restricted to `keep_ids`, in that order. Returns counts for the update log."""
    with open(src, "rb") as fin:
        header_rest, n_var, n_samp, ids = _read_header(fin)
        index = {s: i for i, s in enumerate(ids)}
        missing = [s for s in keep_ids if s not in index]
        if missing:
            raise ValueError(f"{len(missing)} samples to keep are not in {src}: {missing[:5]}")
        keep = np.array([index[s] for s in keep_ids], dtype=np.int64)
        sample_block = b"".join(struct.pack("<H", len(s.encode())) + s.encode() for s in keep_ids)
        sample_block = struct.pack("<2I", 8 + len(sample_block), len(keep_ids)) + sample_block
        header_len = 12 + len(header_rest)
        with open(dst, "wb") as fout:
            fout.write(struct.pack("<4I", header_len + len(sample_block), header_len, n_var, len(keep_ids)))
            fout.write(header_rest)
            fout.write(sample_block)
            for _ in range(n_var):
                fout.write(_variant_id_block(fin))
                new = _subset_genotypes(_genotype_block(fin), n_samp, keep)
                comp = zlib.compress(new, ZLIB_LEVEL)
                fout.write(struct.pack("<2I", len(comp) + 4, len(new)) + comp)
            if fin.read(1):
                raise ValueError(f"{src} has data after its last variant")
    return {"variants": n_var, "samples_in": n_samp, "samples_out": len(keep_ids)}
