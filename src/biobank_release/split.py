"""Split 1000 Genomes samples into simulated biobank participants and a disjoint imputation reference panel.

Rules
- The relatedness graph is the union of every published relationship: both pedigree files and the
  phase 3 sample-info / related-individuals annotations (parent-offspring, siblings, 2nd and 3rd degree).
- A family (connected component of that graph) goes wholly to one side, so no participant has a relative
  in the reference panel.
- Within families that are not chosen as related clusters only a maximal unrelated subset (founders
  first) is used; the rest of the family is set aside as unused.
- A fixed number of related clusters is placed among the participants so that relatedness QC has
  parent-offspring, sibling, second- and third-degree pairs to find.
- The control sample (NA12878) is used only as the plate control; its relatives are used nowhere.
- Allocation is stratified by population and fully determined by the seed.
"""

from __future__ import annotations

import csv
import random
import re
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd

SAMPLE_RE = re.compile(r"(?:HG|NA)\d{5}")
SUPERPOPS = ("AFR", "AMR", "EAS", "EUR", "SAS")

# relationship columns in 20130606_sample_info.txt -> relationship class
INFO_COLUMNS = {
    "Unexpected Parent/Child": "PO",
    "Non Paternity": "PO",
    "Siblings": "FS",
    "Grandparents": "2nd",
    "Avuncular": "2nd",
    "Half Siblings": "2nd",
    "Unknown Second Order": "2nd",
    "Third Order": "3rd",
}
RELATED_REASONS = {"Sibling": "FS", "Second Order": "2nd", "Third Order": "3rd", "Parent": "PO", "Child": "PO"}

Edges = dict[frozenset, set[str]]


@dataclass
class SplitConfig:
    n_participants: int = 940
    seed: int = 20261207
    control: str = "NA12878"
    trios_per_superpop: int = 4
    extra_clusters: dict[str, int] = field(default_factory=lambda: {"FS": 2, "2nd": 2, "3rd": 2})
    max_cluster_size: int = 10


def load_samples(ped_population: Path, pedigree: Path) -> pd.DataFrame:
    """Sample table: sample, sex (1 male, 2 female), pop, superpop, father, mother (pedigree_info wins)."""
    pop = pd.read_csv(ped_population, sep=r"\s+", dtype=str)
    ped = pd.read_csv(pedigree, sep=r"\s+", dtype=str)
    df = pop.rename(columns={"SampleID": "sample", "Population": "pop", "Superpopulation": "superpop"})
    df = df[["sample", "pop", "superpop"]].merge(
        ped.rename(columns={"sampleID": "sample", "fatherID": "father", "motherID": "mother"}), on="sample",
        how="left", validate="one_to_one")
    if df[["father", "mother", "sex"]].isna().any().any():
        raise ValueError("samples missing from the pedigree file")
    return df.sort_values("sample").reset_index(drop=True)


def relationship_edges(ids: set[str], ped_population: Path, pedigree: Path, sample_info: Path | None,
                       related_individuals: Path | None) -> Edges:
    edges: Edges = defaultdict(set)

    def add(a: str, b: str, why: str) -> None:
        if a in ids and b in ids and a != b:
            edges[frozenset((a, b))].add(why)

    for table in (pd.read_csv(pedigree, sep=r"\s+", dtype=str).rename(
            columns={"sampleID": "SampleID", "fatherID": "FatherID", "motherID": "MotherID"}),
            pd.read_csv(ped_population, sep=r"\s+", dtype=str)):
        for s, fa, mo in table[["SampleID", "FatherID", "MotherID"]].itertuples(index=False):
            add(s, fa, "PO")
            add(s, mo, "PO")
    if sample_info is not None:
        with open(sample_info, encoding="latin-1") as fh:
            rows = list(csv.reader(fh, delimiter="\t"))
        header = [h.strip() for h in rows[0]]
        for row in rows[1:]:
            for col, kind in INFO_COLUMNS.items():
                i = header.index(col)
                for other in SAMPLE_RE.findall(row[i] if i < len(row) else ""):
                    add(row[0].strip(), other, kind)
    if related_individuals is not None:
        for line in Path(related_individuals).read_text().splitlines()[1:]:
            parts = line.split("\t")
            kind = RELATED_REASONS.get(parts[-1].split(":")[0].strip(), "2nd")
            for other in SAMPLE_RE.findall(parts[-1]):
                add(parts[0].strip(), other, kind)
    return dict(edges)


def neighbours(edges: Edges) -> dict[str, set[str]]:
    nb: dict[str, set[str]] = defaultdict(set)
    for e in edges:
        a, b = tuple(e)
        nb[a].add(b)
        nb[b].add(a)
    return nb


def families(ids: set[str], edges: Edges) -> list[list[str]]:
    nb = neighbours(edges)
    seen: set[str] = set()
    out = []
    for s in sorted(ids):
        if s in seen:
            continue
        stack, comp = [s], []
        while stack:
            x = stack.pop()
            if x in seen:
                continue
            seen.add(x)
            comp.append(x)
            stack.extend(nb[x] - seen)
        out.append(sorted(comp))
    return out


def relationship_kinds(family: list[str], edges: Edges) -> set[str]:
    members = set(family)
    return {k for e, kinds in edges.items() if e <= members for k in kinds}


def unrelated_subset(family: list[str], edges: Edges, has_parents: set[str]) -> list[str]:
    """Greedy maximal set with no relationship edge between members, founders first."""
    nb = neighbours(edges)
    chosen: list[str] = []
    for x in sorted(family, key=lambda s: (s in has_parents, s)):
        if not nb[x] & set(chosen):
            chosen.append(x)
    return chosen


def assign_roles(samples: pd.DataFrame, edges: Edges, cfg: SplitConfig) -> pd.DataFrame:
    rng = random.Random(cfg.seed)
    ids = set(samples["sample"])
    info = samples.set_index("sample")
    has_parents = set(samples.loc[(samples["father"] != "0") | (samples["mother"] != "0"), "sample"])
    fams = families(ids, edges)
    role: dict[str, str] = {}

    control_family = next(f for f in fams if cfg.control in f)
    for s in control_family:
        role[s] = "unused_control_family"
    role[cfg.control] = "control"

    rest = [f for f in fams if f is not control_family]
    rng.shuffle(rest)

    def majority(f: list[str], col: str) -> str:
        return Counter(info.loc[s, col] for s in f).most_common(1)[0][0]

    related: list[list[str]] = []
    for sp in SUPERPOPS:
        trios = [f for f in rest if len(f) == 3 and relationship_kinds(f, edges) == {"PO"}
                 and majority(f, "superpop") == sp]
        related += trios[: cfg.trios_per_superpop]
    for kind, n in cfg.extra_clusters.items():
        picks = [f for f in rest if kind in relationship_kinds(f, edges) and len(f) <= cfg.max_cluster_size
                 and f not in related]
        related += picks[:n]
    for f in related:
        for s in f:
            role[s] = "participant_related"
    n_related = sum(len(f) for f in related)
    if n_related >= cfg.n_participants:
        raise ValueError("related clusters alone exceed the participant count")

    pool = [f for f in rest if f not in related]
    unrel = {tuple(f): unrelated_subset(f, edges, has_parents) for f in pool}
    total_unrelated = sum(len(u) for u in unrel.values())
    frac = (cfg.n_participants - n_related) / total_unrelated
    by_pop: dict[str, list[list[str]]] = defaultdict(list)
    for f in pool:
        by_pop[majority(f, "pop")].append(f)
    for pop in sorted(by_pop):
        fams_p = by_pop[pop]
        target = frac * sum(len(unrel[tuple(f)]) for f in fams_p)
        got = 0
        for f in fams_p:
            u = unrel[tuple(f)]
            take = got + len(u) / 2 <= target
            for s in f:
                role[s] = "unused_relative_of_participant" if take else "unused_relative_of_reference"
            for s in u:
                role[s] = "participant_unrelated" if take else "reference"
            got += len(u) if take else 0

    participants = sorted(s for s, r in role.items() if r.startswith("participant"))
    delta = len(participants) - cfg.n_participants
    if delta > 0:
        unrelated_parts = sorted(s for s in participants if role[s] == "participant_unrelated")
        for s in rng.sample(unrelated_parts, delta):
            role[s] = "unused_trimmed"
    elif delta < 0:
        # promoting a reference sample is only safe if none of its relatives is a participant
        nb = neighbours(edges)
        candidates = sorted(s for s, r in role.items() if r == "reference"
                            and not any(role.get(o, "").startswith("participant") for o in nb[s]))
        for s in rng.sample(candidates, -delta):
            role[s] = "participant_unrelated"

    out = samples[["sample", "sex", "pop", "superpop"]].copy()
    out["role"] = out["sample"].map(role)
    if out["role"].isna().any():
        raise AssertionError("some samples were not assigned a role")
    return out


def cross_set_edges(roles: pd.DataFrame, edges: Edges) -> list[tuple[str, str]]:
    part = set(roles.loc[roles["role"].str.startswith("participant"), "sample"])
    ref = set(roles.loc[roles["role"] == "reference", "sample"])
    return sorted(tuple(sorted(e)) for e in edges if (e & part) and (e & ref))


def apply_king_screen(roles: pd.DataFrame, king: pd.DataFrame, threshold: float) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Drop reference samples whose KING kinship with a participant or another reference sample exceeds
    `threshold`. `king` has columns IID1, IID2, KINSHIP. Returns updated roles and the pairs acted on."""
    roles = roles.copy()
    role = dict(zip(roles["sample"], roles["role"]))
    hits = king[king["KINSHIP"] > threshold]
    acted = []
    for a, b, k in hits[["IID1", "IID2", "KINSHIP"]].sort_values("KINSHIP", ascending=False).itertuples(index=False):
        ra, rb = role.get(a, ""), role.get(b, "")
        pair = {ra.split("_")[0], rb.split("_")[0]}
        if ra == "reference" and rb.startswith("participant"):
            drop = a
        elif rb == "reference" and ra.startswith("participant"):
            drop = b
        elif ra == rb == "reference":
            drop = max(a, b)  # deterministic choice within the reference panel
        else:
            continue
        if role[drop] != "reference":
            continue
        role[drop] = "unused_king_related"
        acted.append({"sample_dropped": drop, "related_to": b if drop == a else a, "kinship": k,
                      "pair_roles": "/".join(sorted(pair))})
    roles["role"] = roles["sample"].map(role)
    return roles, pd.DataFrame(acted, columns=["sample_dropped", "related_to", "kinship", "pair_roles"])


def summarise(roles: pd.DataFrame, edges: Edges) -> dict:
    part = roles[roles["role"].str.startswith("participant")]
    ref = roles[roles["role"] == "reference"]
    pset = set(part["sample"])
    pairs = Counter(k for e, kinds in edges.items() if e <= pset for k in kinds)
    return {
        "n_total": int(len(roles)),
        "roles": {k: int(v) for k, v in sorted(Counter(roles["role"]).items())},
        "participants_by_superpop": {k: int(v) for k, v in sorted(Counter(part["superpop"]).items())},
        "reference_by_superpop": {k: int(v) for k, v in sorted(Counter(ref["superpop"]).items())},
        "participants_sex": {"male": int((part["sex"] == "1").sum()), "female": int((part["sex"] == "2").sum())},
        "reference_sex": {"male": int((ref["sex"] == "1").sum()), "female": int((ref["sex"] == "2").sum())},
        "relationship_pairs_among_participants": {k: int(v) for k, v in sorted(pairs.items())},
        "cross_set_edges": len(cross_set_edges(roles, edges)),
    }
