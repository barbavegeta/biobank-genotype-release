"""Download the raw inputs listed in config/sources.yaml.

Downloads are resumable and split into parallel byte-range segments, because the
1000 Genomes FTP throttles single connections. Every file is checked against the
provider's published md5 where one exists; otherwise its sha256 is recorded on the
first download and verified on later runs.
"""

from __future__ import annotations

import concurrent.futures as cf
import hashlib
import logging
import struct
import time
import urllib.request
import zlib
from dataclasses import dataclass
from pathlib import Path

import yaml

log = logging.getLogger(__name__)

USER_AGENT = "biobank-release-fetch/0.1"
CHUNK = 1 << 20
SOCKET_TIMEOUT = 60
MAX_RETRIES = 200


@dataclass
class Source:
    id: str
    dir: str
    url: str
    size: int | None = None
    md5: str | None = None
    md5_source: str | None = None
    type: str = "file"
    fai_url: str | None = None
    dict_url: str | None = None
    contigs: list[str] | None = None
    filename: str | None = None

    @property
    def name(self) -> str:
        return self.filename or self.url.rstrip("/").rsplit("/", 1)[-1]


def load_sources(path: Path) -> list[Source]:
    with open(path) as fh:
        raw = yaml.safe_load(fh)
    return [Source(**entry) for entry in raw["sources"]]


def _request(url: str, start: int | None = None, end: int | None = None, method: str = "GET"):
    req = urllib.request.Request(url, method=method, headers={"User-Agent": USER_AGENT})
    if start is not None:
        req.add_header("Range", f"bytes={start}-{'' if end is None else end}")
    return urllib.request.urlopen(req, timeout=SOCKET_TIMEOUT)


def remote_size(url: str) -> int:
    with _request(url, method="HEAD") as resp:
        length = resp.headers.get("Content-Length")
    if length is None:
        raise RuntimeError(f"server gave no Content-Length for {url}")
    return int(length)


def _fetch_range(url: str, part: Path, start: int, end: int) -> None:
    """Fill `part` with bytes start..end (inclusive), resuming from whatever it already holds."""
    want = end - start + 1
    for attempt in range(MAX_RETRIES):
        have = part.stat().st_size if part.exists() else 0
        if have == want:
            return
        if have > want:
            part.unlink()
            continue
        try:
            with _request(url, start + have, end) as resp, open(part, "ab") as out:
                if resp.status != 206:
                    raise RuntimeError(f"expected HTTP 206 for a range request, got {resp.status}")
                while chunk := resp.read(CHUNK):
                    out.write(chunk)
        except Exception as exc:  # network stalls and resets are retried from the current offset
            wait = min(60, 5 * (attempt + 1))
            log.warning("%s bytes %d-%d: %s; retrying in %ds", part.name, start + have, end, exc, wait)
            time.sleep(wait)
    raise RuntimeError(f"giving up on {part} after {MAX_RETRIES} attempts")


def _segmented(url: str, dest: Path, start: int, end: int, segments: int) -> None:
    """Fetch bytes start..end of `url` into `dest` using parallel, resumable range requests."""
    size = end - start + 1
    dest.parent.mkdir(parents=True, exist_ok=True)
    n = max(1, min(segments, size // (4 * CHUNK) or 1))
    bounds = [(start + i * size // n, start + (i + 1) * size // n - 1) for i in range(n)]
    parts = [dest.with_name(f"{dest.name}.part{i:02d}") for i in range(n)]
    t0 = time.time()
    with cf.ThreadPoolExecutor(max_workers=n) as pool:
        futures = [pool.submit(_fetch_range, url, p, s, e) for p, (s, e) in zip(parts, bounds)]
        while not all(f.done() for f in futures):
            cf.wait(futures, timeout=30)
            got = sum(p.stat().st_size for p in parts if p.exists())
            log.info("%s: %.1f%% of %d bytes (%.0f kB/s)", dest.name, 100 * got / size, size,
                     got / 1e3 / max(1.0, time.time() - t0))
        for f in futures:
            f.result()
    tmp = dest.with_name(dest.name + ".tmp")
    with open(tmp, "wb") as out:
        for p in parts:
            with open(p, "rb") as fh:
                while chunk := fh.read(CHUNK):
                    out.write(chunk)
    if tmp.stat().st_size != size:
        raise RuntimeError(f"{dest}: expected {size} bytes, got {tmp.stat().st_size}")
    tmp.rename(dest)
    for p in parts:
        p.unlink()


def download(url: str, dest: Path, size: int | None = None, segments: int = 8) -> None:
    """Download the whole of `url` to `dest`."""
    size = size or remote_size(url)
    _segmented(url, dest, 0, size - 1, segments)


def file_digests(path: Path) -> tuple[str, str]:
    md5, sha = hashlib.md5(), hashlib.sha256()
    with open(path, "rb") as fh:
        while chunk := fh.read(CHUNK):
            md5.update(chunk)
            sha.update(chunk)
    return md5.hexdigest(), sha.hexdigest()


def _read_text(url: str) -> str:
    with _request(url) as resp:
        return resp.read().decode()


def fetch_fasta_contigs(src: Source, dest: Path, segments: int) -> None:
    """Fetch whole contigs from a remote, uncompressed, faidx-indexed FASTA by byte range.

    Each sequence is verified against the M5 (md5 of the upper-case sequence) in the .dict.
    """
    fai = {f[0]: f for f in (line.split("\t") for line in _read_text(src.fai_url).splitlines())}
    m5 = {}
    for line in _read_text(src.dict_url).splitlines():
        if line.startswith("@SQ"):
            tags = dict(t.split(":", 1) for t in line.split("\t")[1:])
            m5[tags["SN"]] = tags.get("M5")
    tmp = dest.with_name(dest.name + ".tmp")
    with open(tmp, "w") as out:
        for contig in src.contigs:
            _, length, offset, line_bases, line_width = fai[contig][:5]
            length, offset, line_bases, line_width = map(int, (length, offset, line_bases, line_width))
            full, rest = divmod(length, line_bases)
            nbytes = full * line_width + rest
            raw = dest.with_name(f"{contig}.raw")
            _segmented(src.url, raw, offset, offset + nbytes - 1, segments)
            seq = raw.read_bytes().replace(b"\n", b"").replace(b"\r", b"")
            raw.unlink()
            if len(seq) != length:
                raise RuntimeError(f"{contig}: expected {length} bases, got {len(seq)}")
            got = hashlib.md5(seq.upper()).hexdigest()
            if m5.get(contig) and got != m5[contig]:
                raise RuntimeError(f"{contig}: sequence md5 {got} != dict M5 {m5[contig]}")
            log.info("%s: %d bases, M5 %s verified", contig, length, got)
            out.write(f">{contig}\n")
            for i in range(0, length, 60):
                out.write(seq[i:i + 60].decode() + "\n")
    tmp.rename(dest)


def bad_bgzf_blocks(path: Path) -> list[tuple[int, int]]:
    """(offset, size) of every BGZF block whose inflate, CRC32 or ISIZE check fails."""
    bad = []
    with open(path, "rb") as fh:
        end = fh.seek(0, 2)
        off = 0
        while off < end:
            fh.seek(off)
            hdr = fh.read(18)
            if len(hdr) < 18 or hdr[:4] != b"\x1f\x8b\x08\x04" or hdr[12:14] != b"BC":
                raise RuntimeError(f"{path}: BGZF structure broken at offset {off}; re-download needed")
            size = struct.unpack("<H", hdr[16:18])[0] + 1
            block = hdr + fh.read(size - 18)
            try:
                raw = zlib.decompress(block[18:-8], -15)
                crc, isize = struct.unpack("<II", block[-8:])
                ok = (zlib.crc32(raw) & 0xFFFFFFFF) == crc and len(raw) == isize
            except zlib.error:
                ok = False
            if not ok:
                bad.append((off, size))
            off += size
    return bad


def repair_bgzf(url: str, path: Path) -> int:
    """Re-fetch and patch in place every corrupted BGZF block (each block carries its own CRC32)."""
    bad = bad_bgzf_blocks(path)
    for off, size in bad:
        with _request(url, off, off + size - 1) as resp:
            good = resp.read()
        if len(good) != size:
            raise RuntimeError(f"{path}: re-fetched block at {off} has {len(good)} bytes, expected {size}")
        with open(path, "r+b") as fh:
            fh.seek(off)
            fh.write(good)
        log.warning("%s: replaced corrupted BGZF block at offset %d (%d bytes)", path.name, off, size)
    return len(bad)


LEDGER_COLS = ["id", "path", "bytes", "md5", "sha256", "md5_expected", "md5_source"]


def _ledger_dir(raw_dir: Path) -> Path:
    return raw_dir / ".checksums"


def load_ledger(raw_dir: Path) -> dict[str, dict[str, str]]:
    """One TSV row per source, kept in separate files so parallel fetches don't collide."""
    out = {}
    for f in sorted(_ledger_dir(raw_dir).glob("*.tsv")):
        header, row = [line.split("\t") for line in f.read_text().splitlines()[:2]]
        out[row[0]] = dict(zip(header, row))
    return out


def write_ledger_entry(raw_dir: Path, entry: dict[str, str]) -> None:
    d = _ledger_dir(raw_dir)
    d.mkdir(parents=True, exist_ok=True)
    (d / f"{entry['id']}.tsv").write_text(
        "\t".join(LEDGER_COLS) + "\n" + "\t".join(entry.get(c, "") for c in LEDGER_COLS) + "\n")
    rows = load_ledger(raw_dir)
    (raw_dir / "CHECKSUMS.tsv").write_text("\t".join(LEDGER_COLS) + "\n" + "".join(
        "\t".join(rows[k].get(c, "") for c in LEDGER_COLS) + "\n" for k in sorted(rows)))


def fetch_all(sources_yaml: Path, raw_dir: Path, only: list[str] | None = None, segments: int = 8) -> None:
    sources = load_sources(sources_yaml)
    raw_dir.mkdir(parents=True, exist_ok=True)
    ledger = load_ledger(raw_dir)
    for src in sources:
        if only and src.id not in only:
            continue
        dest = raw_dir / src.dir / src.name
        dest.parent.mkdir(parents=True, exist_ok=True)
        if dest.exists() and (src.id in ledger or src.md5):
            log.info("%s: present, verifying", src.id)
        else:
            t0 = time.time()
            log.info("%s: downloading %s", src.id, src.url)
            if src.type == "fasta_contigs":
                fetch_fasta_contigs(src, dest, segments)
            else:
                download(src.url, dest, src.size, segments)
            log.info("%s: done in %.0fs", src.id, time.time() - t0)
        md5, sha = file_digests(dest)
        if src.md5 and md5 != src.md5 and dest.name.endswith(".gz") and src.type == "file":
            log.warning("%s: md5 mismatch; checking BGZF block CRCs", src.id)
            if repair_bgzf(src.url, dest):
                md5, sha = file_digests(dest)
        if src.md5 and md5 != src.md5:
            raise RuntimeError(f"{src.id}: md5 {md5} does not match published {src.md5}")
        prev = ledger.get(src.id)
        if prev and prev["sha256"] != sha:
            raise RuntimeError(f"{src.id}: sha256 changed since first download ({prev['sha256']} -> {sha})")
        entry = {"id": src.id, "path": str(dest.relative_to(raw_dir)), "bytes": str(dest.stat().st_size),
                          "md5": md5, "sha256": sha, "md5_expected": src.md5 or "",
                          "md5_source": src.md5_source or "recorded on first download"}
        write_ledger_entry(raw_dir, entry)
        log.info("%s: OK (%s bytes, md5 %s%s)", src.id, dest.stat().st_size, md5,
                 ", matches published" if src.md5 else "")
