"""Minimal BGZF writer (SAM/BAM spec section 4.1): gzip members of at most 64 KiB carrying a 'BC' extra
field with the block size, followed by the standard empty EOF block. Output is readable by htslib
(bcftools, tabix) and by any gzip reader."""

from __future__ import annotations

import struct
import zlib
from pathlib import Path

MAX_INPUT = 0xFF00  # leaves room for incompressible input to stay within a 64 KiB block
EOF_BLOCK = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")


def _block(data: bytes, level: int) -> bytes:
    comp = zlib.compressobj(level, zlib.DEFLATED, -15)
    payload = comp.compress(data) + comp.flush()
    bsize = len(payload) + 25  # header 18 + payload + crc 4 + isize 4, minus 1
    header = struct.pack("<4BI2BH2BHH", 0x1F, 0x8B, 8, 4, 0, 0, 0xFF, 6, ord("B"), ord("C"), 2, bsize)
    return header + payload + struct.pack("<II", zlib.crc32(data) & 0xFFFFFFFF, len(data))


def write_bgzf(path: Path, data: bytes, level: int = 6) -> None:
    with open(path, "wb") as out:
        for i in range(0, len(data), MAX_INPUT):
            out.write(_block(data[i:i + MAX_INPUT], level))
        out.write(EOF_BLOCK)
