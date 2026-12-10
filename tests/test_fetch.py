from pathlib import Path

from biobank_release import fetch
from biobank_release.bgzf import write_bgzf


def test_bad_bgzf_block_detected_and_repaired(tmp_path, monkeypatch):
    data = b"".join(f"line {i}\\n".encode() for i in range(40_000))
    good = tmp_path / "good.vcf.gz"
    write_bgzf(good, data)
    bad = tmp_path / "bad.vcf.gz"
    raw = bytearray(good.read_bytes())
    raw[70_000:70_200] = bytes(200)  # corrupt 200 bytes inside one block
    bad.write_bytes(bytes(raw))
    blocks = fetch.bad_bgzf_blocks(bad)
    assert len(blocks) == 1

    class Resp:
        def __init__(self, b): self.b = b
        def read(self): return self.b
        def __enter__(self): return self
        def __exit__(self, *a): return False

    monkeypatch.setattr(fetch, "_request", lambda url, s, e: Resp(good.read_bytes()[s:e + 1]))
    assert fetch.repair_bgzf("http://x", bad) == 1
    assert bad.read_bytes() == good.read_bytes()
    assert fetch.bad_bgzf_blocks(bad) == []
