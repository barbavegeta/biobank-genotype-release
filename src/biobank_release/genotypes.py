"""Fast conversion between bcftools text dumps and numpy genotype matrices.

Genotype matrices are int8 arrays of shape (n_sites, n_samples) holding the ALT dosage 0/1/2,
with -1 for a missing call. Haploid calls must be made diploid upstream (`bcftools +fixploidy`), so every
GT in a `bcftools query -f '[%GT]\\n'` dump is exactly three bytes ("0/1", "1|1", "./.") and a whole
file reshapes into a matrix without per-field parsing.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np

MISSING = -1
_GT_TEXT = {0: "0/0", 1: "0/1", 2: "1/1", MISSING: "./."}


def parse_gt_dump(data: bytes, n_samples: int) -> np.ndarray:
    """Parse the output of `bcftools query -f '[%GT]\\n'` (biallelic, diploid) into dosages."""
    width = 3 * n_samples + 1
    if len(data) % width:
        raise ValueError(f"dump length {len(data)} is not a multiple of {width}: non-diploid or multi-allelic GT present")
    raw = np.frombuffer(data, dtype=np.uint8).reshape(-1, width)[:, :-1].reshape(-1, n_samples, 3)
    a, sep, b = raw[..., 0], raw[..., 1], raw[..., 2]
    if not np.isin(sep, (ord("/"), ord("|"))).all():
        raise ValueError("unexpected GT separator; are all calls diploid?")
    ok = np.isin(a, (ord("0"), ord("1"), ord("."))) & np.isin(b, (ord("0"), ord("1"), ord(".")))
    if not ok.all():
        raise ValueError("allele index other than 0/1 found; split multi-allelic sites first")
    dosage = (a == ord("1")).astype(np.int8) + (b == ord("1")).astype(np.int8)
    dosage[(a == ord(".")) | (b == ord("."))] = MISSING
    return dosage


def read_gt_dump(path: Path, n_samples: int) -> np.ndarray:
    return parse_gt_dump(Path(path).read_bytes(), n_samples)


def gt_strings(dosage: np.ndarray) -> np.ndarray:
    """Vectorised dosage -> unphased GT text."""
    lut = np.array([_GT_TEXT[0], _GT_TEXT[1], _GT_TEXT[2], _GT_TEXT[MISSING]], dtype=object)
    return lut[np.where(dosage < 0, 3, dosage)]
