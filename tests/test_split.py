from pathlib import Path

import pandas as pd
import pytest

from biobank_release.split import (
    SplitConfig,
    apply_king_screen,
    assign_roles,
    cross_set_edges,
    families,
    load_samples,
    relationship_edges,
    unrelated_subset,
)


def _write_fixture(tmp: Path) -> dict[str, Path]:
    """Synthetic 1000G-style metadata: 10 populations x (6 trios + 20 singletons), a CEU-like control
    trio, two sibling pairs recorded only in sample_info and one third-degree pair across two trios."""
    rows, n = [], 0

    def new_id() -> str:
        nonlocal n
        n += 1
        return f"HG{n:05d}"

    pops = [(f"P{i}", sp) for i, sp in enumerate(["AFR", "AFR", "AMR", "AMR", "EAS", "EAS", "EUR", "EUR", "SAS", "SAS"])]
    for pop, sp in pops:
        for _ in range(6):
            fa, mo, ch = new_id(), new_id(), new_id()
            rows += [(fa, "0", "0", "1", pop, sp), (mo, "0", "0", "2", pop, sp), (ch, fa, mo, "2", pop, sp)]
        for i in range(20):
            rows.append((new_id(), "0", "0", str(1 + i % 2), pop, sp))
    rows += [("NA12891", "0", "0", "1", "CEU", "EUR"), ("NA12892", "0", "0", "2", "CEU", "EUR"),
             ("NA12878", "NA12891", "NA12892", "2", "CEU", "EUR")]
    singles = [r[0] for r in rows if r[1] == "0" and r[0].startswith("HG")]
    sibs = [(singles[3], singles[4]), (singles[50], singles[51])]
    third = (rows[2][0], rows[5][0])  # children of the first two trios

    pp = tmp / "ped_population.txt"
    pp.write_text("FamilyID SampleID FatherID MotherID Sex Population Superpopulation\n" +
                  "".join(f"{r[0]} {r[0]} {r[1]} {r[2]} {r[3]} {r[4]} {r[5]}\n" for r in rows))
    pi = tmp / "pedigree.txt"
    pi.write_text("sampleID fatherID motherID sex\n" + "".join(f"{r[0]} {r[1]} {r[2]} {r[3]}\n" for r in rows))
    cols = ["Sample", "Family ID", "Population", "Population Description", "Gender", "Relationship",
            "Unexpected Parent/Child ", "Non Paternity", "Siblings", "Grandparents", "Avuncular",
            "Half Siblings", "Unknown Second Order", "Third Order", "Other Comments"]
    lines = ["\t".join(cols)]
    for a, b in sibs:
        lines.append("\t".join([a] + [""] * 7 + [b] + [""] * 6))
    lines.append("\t".join([third[0]] + [""] * 12 + [third[1], ""]))
    si = tmp / "sample_info.txt"
    si.write_text("\n".join(lines) + "\n")
    ri = tmp / "related.txt"
    ri.write_text("Sample \tPopulation\tGender\tReason for exclusion\n")
    return {"pp": pp, "pi": pi, "si": si, "ri": ri}


@pytest.fixture
def meta(tmp_path):
    f = _write_fixture(tmp_path)
    samples = load_samples(f["pp"], f["pi"])
    edges = relationship_edges(set(samples["sample"]), f["pp"], f["pi"], f["si"], f["ri"])
    return samples, edges


CFG = SplitConfig(n_participants=94, seed=7, trios_per_superpop=1, extra_clusters={"FS": 1, "3rd": 1})


def test_edges_include_pedigree_and_annotations(meta):
    _, edges = meta
    kinds = {k for v in edges.values() for k in v}
    assert kinds == {"PO", "FS", "3rd"}


def test_exact_participant_count_and_no_cross_edges(meta):
    samples, edges = meta
    roles = assign_roles(samples, edges, CFG)
    assert (roles["role"].str.startswith("participant")).sum() == 94
    assert cross_set_edges(roles, edges) == []


def test_reference_is_mutually_unrelated(meta):
    samples, edges = meta
    roles = assign_roles(samples, edges, CFG)
    ref = set(roles.loc[roles["role"] == "reference", "sample"])
    assert not any(e <= ref for e in edges)


def test_families_are_never_split_across_sets(meta):
    samples, edges = meta
    roles = assign_roles(samples, edges, CFG).set_index("sample")["role"]
    for fam in families(set(samples["sample"]), edges):
        sides = {"P" if roles[s].startswith("participant") else "R" if roles[s] == "reference" else None
                 for s in fam} - {None}
        assert len(sides) <= 1, fam


def test_control_alone_and_its_family_unused(meta):
    samples, edges = meta
    roles = assign_roles(samples, edges, CFG).set_index("sample")["role"]
    assert roles["NA12878"] == "control"
    assert roles["NA12891"] == roles["NA12892"] == "unused_control_family"


def test_related_clusters_present_among_participants(meta):
    samples, edges = meta
    roles = assign_roles(samples, edges, CFG)
    part = set(roles.loc[roles["role"].str.startswith("participant"), "sample"])
    kinds = {k for e, v in edges.items() if e <= part for k in v}
    assert {"PO", "FS", "3rd"} <= kinds


def test_seed_determinism(meta):
    samples, edges = meta
    a = assign_roles(samples, edges, CFG)
    b = assign_roles(samples, edges, CFG)
    c = assign_roles(samples, edges, SplitConfig(**{**CFG.__dict__, "seed": 8}))
    pd.testing.assert_frame_equal(a, b)
    assert not a["role"].equals(c["role"])


def test_unrelated_subset_prefers_founders():
    edges = {frozenset(("F", "C")): {"PO"}, frozenset(("M", "C")): {"PO"}}
    assert unrelated_subset(["C", "F", "M"], edges, has_parents={"C"}) == ["F", "M"]


def test_king_screen_drops_reference_member(meta):
    samples, edges = meta
    roles = assign_roles(samples, edges, CFG)
    p = roles.loc[roles["role"].str.startswith("participant"), "sample"].iloc[0]
    r1, r2 = roles.loc[roles["role"] == "reference", "sample"].iloc[:2]
    king = pd.DataFrame({"IID1": [p, r1, p], "IID2": [r1, r2, r2], "KINSHIP": [0.12, 0.2, 0.01]})
    new, acted = apply_king_screen(roles, king, threshold=0.0884)
    new_role = new.set_index("sample")["role"]
    assert new_role[r1] == "unused_king_related"  # related to a participant
    assert new_role[p].startswith("participant")  # participants are never dropped by the screen
    for a, b, k in king.itertuples(index=False):  # no close pair survives on the reference side
        if k > 0.0884:
            assert not (new_role[a] == "reference" and (new_role[b] == "reference" or new_role[b].startswith("participant")))
            assert not (new_role[b] == "reference" and new_role[a].startswith("participant"))
    assert 1 <= len(acted) <= 2
