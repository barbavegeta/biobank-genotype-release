#!/usr/bin/env python3
"""Format benchmark: genotype counts per variant from a VCF Zarr store, for one of the three queries.

    vcz_counts.py STORE --region CHROM:FROM-TO OUT     every variant with its position in the window, all samples
    vcz_counts.py STORE --samples FILE OUT             every variant, the samples listed in FILE
    vcz_counts.py STORE --variant FILE OUT             the variant whose ID is in FILE, all samples

Reads only the genotype chunks the selection touches (zarr's orthogonal indexing for samples), decodes them and
writes ID, hom-ref, het, hom-alt and missing counts per variant, tab-separated. Single-threaded, as every tool in
the benchmark: zarr's thread pool and Blosc's threads are both set to one.
"""

from __future__ import annotations

import argparse
import sys

import numcodecs.blosc
import numpy as np
import zarr

zarr.config.set({"threading.max_workers": 1})
numcodecs.blosc.use_threads = False


def genotype_counts(gt: np.ndarray) -> np.ndarray:
    """(variants, samples, ploidy) int8 calls (-1 missing) -> (variants, 4): hom-ref, het, hom-alt, missing."""
    if gt.shape[-1] != 2 or (gt < -1).any():
        raise ValueError("only diploid calls are supported (found ploidy padding)")
    missing = (gt < 0).any(axis=2)
    alt = (gt > 0).sum(axis=2)
    called = ~missing
    return np.stack([((alt == 0) & called).sum(axis=1), ((alt == 1) & called).sum(axis=1),
                     ((alt == 2) & called).sum(axis=1), missing.sum(axis=1)], axis=1)


def _lines(path: str) -> list[str]:
    with open(path) as fh:
        return [line.strip() for line in fh if line.strip()]


def select(root: zarr.Group, query: str, arg: str) -> tuple[np.ndarray, np.ndarray]:
    """The selected variants' IDs and their (variants, samples, ploidy) calls."""
    calls = root["call_genotype"]
    if query == "region":
        chrom, span = arg.split(":")
        start, end = (int(x) for x in span.split("-"))
        contigs = list(root["contig_id"][:])
        if chrom not in contigs:
            raise ValueError(f"contig {chrom} not in the store")
        pos = root["variant_position"][:]
        in_window = (root["variant_contig"][:] == contigs.index(chrom)) & (pos >= start) & (pos <= end)
        idx = np.flatnonzero(in_window)
        lo, hi = (int(idx[0]), int(idx[-1]) + 1) if idx.size else (0, 0)
        if hi - lo != idx.size:
            raise ValueError("variants are not sorted by position")
        return root["variant_id"][lo:hi], calls[lo:hi]
    if query == "samples":
        wanted = _lines(arg)
        position = {s: i for i, s in enumerate(root["sample_id"][:])}
        missing = [s for s in wanted if s not in position]
        if missing:
            raise ValueError(f"{len(missing)} samples not in the store, e.g. {missing[0]}")
        cols = np.sort([position[s] for s in wanted])
        return root["variant_id"][:], calls.oindex[:, cols, :]
    if query == "variant":
        (wanted,) = _lines(arg)
        idx = np.flatnonzero(root["variant_id"][:] == wanted)
        if idx.size != 1:
            raise ValueError(f"{wanted}: {idx.size} matches in the store")
        i = int(idx[0])
        return root["variant_id"][i:i + 1], calls[i:i + 1]
    raise ValueError(f"unknown query {query}")


def main(argv: list[str] | None = None) -> None:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("store")
    q = p.add_mutually_exclusive_group(required=True)
    for name in ("region", "samples", "variant"):
        q.add_argument(f"--{name}")
    p.add_argument("out")
    args = p.parse_args(argv)
    query = next(name for name in ("region", "samples", "variant") if getattr(args, name) is not None)
    root = zarr.open_group(args.store, mode="r")
    ids, gt = select(root, query, getattr(args, query))
    counts = genotype_counts(gt)
    with open(args.out, "w") as out:
        for vid, row in zip(ids, counts):
            out.write(f"{vid}\t{row[0]}\t{row[1]}\t{row[2]}\t{row[3]}\n")


if __name__ == "__main__":
    sys.exit(main())
