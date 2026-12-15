import struct
import zlib

import numpy as np
import pytest

from biobank_release.bgensubset import bgen_counts, same_genotypes, subset_bgen

# genotype code -> (P(AA), P(AB)) as 8-bit values; -1 is missing (probabilities stored as zero)
PROBS = {0: (255, 0), 1: (0, 255), 2: (0, 0), -1: (0, 0)}


def write_bgen(path, ids, gts, layout=2, compression=1, bits=8, level=-1):
    """BGEN v1.2 layout 2 written to the spec: one biallelic variant per row of `gts` (samples in columns)."""
    flags = compression | layout << 2 | 1 << 31
    samples = b"".join(struct.pack("<H", len(i)) + i.encode() for i in ids)
    sample_block = struct.pack("<2I", 8 + len(samples), len(ids)) + samples
    out = [struct.pack("<4I", 20 + len(sample_block), 20, len(gts), len(ids)), b"bgen", struct.pack("<I", flags),
           sample_block]
    for v, row in enumerate(gts):
        vid = f"20:{100 + v}:A:G".encode()
        out.append(struct.pack("<H", 0) + struct.pack("<H", len(vid)) + vid + struct.pack("<H", 2) + b"20"
                   + struct.pack("<IH", 100 + v, 2) + struct.pack("<I", 1) + b"A" + struct.pack("<I", 1) + b"G")
        ploidy = bytes(0x82 if g == -1 else 2 for g in row)
        probs = b"".join(bytes(PROBS[g]) for g in row)
        raw = struct.pack("<IHBB", len(row), 2, 2, 2) + ploidy + bytes([0, bits]) + probs
        comp = zlib.compress(raw, level)
        out.append(struct.pack("<2I", len(comp) + 4, len(raw)) + comp)
    path.write_bytes(b"".join(out))


def read_bgen(path):
    """Sample IDs and genotype codes (-1 missing) of a file written as above."""
    data = path.read_bytes()
    offset, header_len, n_var, n = struct.unpack("<4I", data[:16])
    pos, ids = 4 + header_len + 8, []
    for _ in range(n):
        (k,) = struct.unpack("<H", data[pos:pos + 2])
        ids.append(data[pos + 2:pos + 2 + k].decode())
        pos += 2 + k
    pos, rows = 4 + offset, []
    for _ in range(n_var):
        for _ in range(3):
            (k,) = struct.unpack("<H", data[pos:pos + 2])
            pos += 2 + k
        pos += 6
        for _ in range(2):
            (k,) = struct.unpack("<I", data[pos:pos + 4])
            pos += 4 + k
        total, raw_len = struct.unpack("<2I", data[pos:pos + 8])
        raw = zlib.decompress(data[pos + 8:pos + 4 + total])
        assert len(raw) == raw_len
        pos += 4 + total
        m = struct.unpack("<I", raw[:4])[0]
        ploidy = np.frombuffer(raw, np.uint8, m, 8)
        p = np.frombuffer(raw, np.uint8, offset=10 + m).reshape(m, 2)
        code = np.where(p[:, 0] == 255, 0, np.where(p[:, 1] == 255, 1, 2))
        rows.append(np.where(ploidy & 0x80, -1, code).tolist())
    return ids, rows


IDS = ["P1", "P2", "P3", "P4"]
GTS = [[0, 1, 2, -1], [2, 2, 0, 1], [-1, 0, 1, 0]]


def test_subset_keeps_the_genotypes_of_the_kept_samples_exactly(tmp_path):
    write_bgen(tmp_path / "in.bgen", IDS, GTS)
    stats = subset_bgen(tmp_path / "in.bgen", tmp_path / "out.bgen", ["P1", "P3", "P4"])
    assert stats == {"variants": 3, "samples_in": 4, "samples_out": 3}
    ids, rows = read_bgen(tmp_path / "out.bgen")
    assert ids == ["P1", "P3", "P4"]
    assert rows == [[0, 2, -1], [2, 0, 1], [-1, 1, 0]]


def test_subset_follows_the_order_of_the_keep_list(tmp_path):
    write_bgen(tmp_path / "in.bgen", IDS, GTS)
    subset_bgen(tmp_path / "in.bgen", tmp_path / "out.bgen", ["P4", "P2"])
    assert read_bgen(tmp_path / "out.bgen") == (["P4", "P2"], [[-1, 1], [1, 2], [0, 0]])


def test_keeping_every_sample_reproduces_the_genotypes(tmp_path):
    write_bgen(tmp_path / "in.bgen", IDS, GTS)
    subset_bgen(tmp_path / "in.bgen", tmp_path / "out.bgen", IDS)
    assert read_bgen(tmp_path / "out.bgen") == (IDS, GTS)


def test_a_sample_not_in_the_file_is_refused(tmp_path):
    write_bgen(tmp_path / "in.bgen", IDS, GTS)
    with pytest.raises(ValueError, match="not in"):
        subset_bgen(tmp_path / "in.bgen", tmp_path / "out.bgen", ["P1", "P9"])


@pytest.mark.parametrize("kwargs", [{"layout": 1}, {"compression": 2}, {"bits": 16}])
def test_unsupported_encodings_are_refused(tmp_path, kwargs):
    write_bgen(tmp_path / "in.bgen", IDS, GTS, **kwargs)
    with pytest.raises(ValueError, match="supported"):
        subset_bgen(tmp_path / "in.bgen", tmp_path / "out.bgen", ["P1"])


def test_same_genotypes_ignores_compression_only(tmp_path):
    ids = ["P1", "P2", "P3"]
    gts = [[0, 1, 2], [1, -1, 0], [2, 2, 1]] * 20
    write_bgen(tmp_path / "a.bgen", ids, gts, level=1)
    write_bgen(tmp_path / "b.bgen", ids, gts, level=9)
    assert (tmp_path / "a.bgen").read_bytes() != (tmp_path / "b.bgen").read_bytes()
    assert same_genotypes(tmp_path / "a.bgen", tmp_path / "b.bgen")
    assert bgen_counts(tmp_path / "a.bgen") == (60, 3)


@pytest.mark.parametrize("ids, gts", [
    (["P1", "P2", "P3"], [[0, 1, 2], [1, -1, 1]]),     # one genotype differs
    (["P1", "P3", "P2"], [[0, 1, 2], [1, -1, 0]]),     # sample order differs
    (["P1", "P2", "P3"], [[0, 1, 2]]),                 # a variant is missing
])
def test_same_genotypes_finds_any_difference(tmp_path, ids, gts):
    write_bgen(tmp_path / "a.bgen", ["P1", "P2", "P3"], [[0, 1, 2], [1, -1, 0]])
    write_bgen(tmp_path / "b.bgen", ids, gts)
    assert not same_genotypes(tmp_path / "a.bgen", tmp_path / "b.bgen")
