"""Exercise asymmetric genome panels, conditional duplication and loss evidence."""

from itertools import permutations

import pytest
from twig.locus.projection_calls import _call, _protect
from twig.locus.reference_graph import _Links, _relationships
from twig.locus.reference_index import _near_genes
from twig.seqlab.locus_evidence import _combine


def _links(*edges):
    links = _Links()
    for a, b in edges:
        links[a, a.lower(), b] = (b.lower(), 0)
        links[b, b.lower(), a] = (a.lower(), 0)
    return links


def _call_panel(order, links, *, absent="", tied="", wrong="", supplemental=""):
    targets = {
        t: {"role": "supplemental" if t in supplemental else "anchor"} for t in order
    }
    row = dict(placements={})
    for t in order:
        h = dict(disposition="concordant_unique", gene=t.lower())
        if t in absent:
            h.update(disposition="no_eligible_protein", gene="")
        elif t in tied:
            h.update(disposition="competing_protein_loci", near_loci=f"{t.lower()},dup")
        elif t in wrong:
            h.update(gene="wrong")
        row["placements"][t] = h
    _call(row, targets, links)
    return row


@pytest.mark.parametrize("absent", list("ABC"))
def test_missing_gene_in_any_anchor(absent):
    a, b = sorted(set("ABC") - {absent})
    links = _links((a, b))
    results = [_call_panel(p, links, absent=absent) for p in permutations("ABC")]
    assert all(r == results[0] for r in results)
    row = results[0]
    assert row["copy"] and row["support"] == "anchors"
    assert row["copy_loci"] == {a: a.lower(), b: b.lower()}
    assert row["missing_anchors"] == [absent]
    assert not _call_panel("ABC", links, absent=a + absent)["copy"]


def test_shared_labels_conflicts_and_coorthology():
    links = _links("AB", "BC", "AC")
    rows = [_call_panel("ABC", links, absent=t) for t in ("A", "B", "C", "")]
    assert {r["copy"] for r in rows} == {"A:a"}
    assert _call_panel("ABC", links, tied="C")["support"] == "anchors"
    assert not _call_panel("ABC", links, wrong="C")["copy"]
    bridge = _links("AB", "BC")
    assert _call_panel("ABC", bridge)["support"] == "review"
    assert (
        _call_panel("ABC", bridge, absent="A")["copy"]
        != _call_panel("ABC", bridge, absent="C")["copy"]
    )
    links = _links("AB")
    assert not _call_panel("ABC", links, tied="C")["copy"]
    for a in "AB":
        links.alternatives[a, a.lower(), "C"].update({"c", "dup"})
    tied = _call_panel("ABC", links, tied="C")
    assert tied["support"] == "anchors"
    assert tied["ambiguous_anchors"] == ["C"]
    assert set(tied["votes"]) == {"A", "B"}
    assert tied["copy"] == _call_panel("ABC", links, absent="C")["copy"]
    tied["placements"]["C"].update(
        genomic_genes="other", coding_identity=0.99, coding_query_coverage=1.0, mapq=60
    )
    _call(tied, {t: dict(role="anchor") for t in "ABC"}, links)
    assert not tied["copy"]


def test_supplement_and_strong_disagreement():
    links = _links("AB", "AC", "BC")
    assert _call_panel("ABC", links, wrong="C", supplemental="C")["copy"] == "A:a"
    assert not _call_panel("ABC", links, wrong="B", supplemental="C")["copy"]
    assert not _call_panel("ABC", links, absent="B", supplemental="C")["copy"]
    assert (
        _call_panel("ABC", links, tied="B", supplemental="C")["support"]
        == "supplemented"
    )


def _pair(left, right, extra=None):
    both = left.keys() & right.keys()
    f = {g: {g} for g in both}
    r = {g: {g} for g in both}
    for g, h in extra or []:
        f.setdefault(g, set()).add(h)
        r.setdefault(h, set()).add(g)
    return {
        (g, h): (n, status, shape, x, y)
        for g, h, n, status, shape, x, y in _relationships(f, r, left, right)
    }


def test_tandem_dispersed_and_inverted_neighborhoods():
    a = {g: ("chr", i) for i, g in enumerate("pxq")}
    b = {g: ("chr", i) for i, g in enumerate("qxyp")}
    tandem = _pair(a, b, [("x", "y")])
    assert tandem["x", "x"] == (2, "competing", "one_to_many", "", "tandem")
    assert tandem["x", "y"] == tandem["x", "x"]
    b["y"] = ("chr2", 100)
    dispersed = _pair(a, b, [("x", "y")])
    assert dispersed["x", "x"] == (
        2,
        "synteny_resolved",
        "one_to_many",
        "",
        "dispersed",
    )
    assert dispersed["x", "y"][1] == "competing"
    assert _pair(b, a, [("y", "x")])["x", "x"][:3] == (
        2,
        "synteny_resolved",
        "many_to_one",
    )
    a["z"] = ("chr2", 5)
    result = _pair(a, b, [("x", "y"), ("z", "x"), ("z", "y")])
    assert result["x", "x"][2] == "many_to_many"


def test_loss_and_differential_loss():
    a = {g: ("chr", i) for i, g in enumerate("pqxrs")}
    b = {g: ("chr", i) for i, g in enumerate("pqrs")}
    assert _pair(a, b)["x", ""][1] == "empty_interval"
    assert _pair(b, a)["", "x"][1] == "empty_interval"
    b["x"] = ("other", 11)
    assert _pair(a, b)["x", "x"][1] == "neighborhood_conflict"
    assert _pair(b, a)["x", "x"][1] == "neighborhood_conflict"
    # A contig break removing the right flank carries no evidence of loss.
    b = {"p": ("chr", 0), "q": ("chr", 1)}
    assert ("x", "") not in _pair(a, b)
    assert _pair({"x": ("chr", 1)}, {"x": ("chr2", 2)})["x", "x"][1] == "reciprocal"


def test_unverified_competitor_and_collapsed_isoforms(tmp_path):
    hits = tmp_path / "hits.tsv"
    hits.write_text(
        "".join(
            f"q\t{g}\t99\t1\t100\t100\t1\t100\t100\t{s}\n"
            for g, s in [("a", 100), ("b", 99), ("c", 94), ("d", 95)]
        )
    )
    f = _near_genes(hits, {"q": "x"}, {"a": "z", "b": "z", "c": "other"})
    assert f == {"x": {"z", None}}
    rows = list(_relationships(f, {"z": {"x"}}, {"x": ("x", 1)}, {"z": ("y", 1)}))
    assert rows[0][3] == "unverified_competitor"


def test_native_parent_disagreement_does_not_label_other_members():
    def record(label):
        return dict(
            parent_type="gff",
            parent="pg",
            assembly="P",
            contig="c",
            copy=label,
            flags=[],
            support="native",
            rank=2,
        )

    rows = {"p": record("A:a"), "q": record("B:b"), "r": dict(record(""), assembly="Q")}
    _combine(rows, {p: "same" for p in rows})
    assert rows["p"]["copy"] == rows["q"]["copy"] == ""
    assert rows["r"]["copy"] == "native/same"
    assert "native_projection_conflict" not in rows["r"]["flags"]


def test_preserve_one_anchor_duplicate_in_parent():
    rows = {}
    for gene in ("x", "y"):
        row = _call_panel("ABC", _links(), absent="AB")
        row.update(
            assembly="RNA",
            parent="Corset1",
            contig="",
            parent_type="assembler",
            votes={"C": gene},
        )
        rows[gene] = row
    _protect(rows)
    assert all(r["support"] == "single_anchor" and not r["copy"] for r in rows.values())
    assert rows["x"]["protect"] != rows["y"]["protect"]


def test_third_anchor_reveals_differential_loss():
    links = _links("AB", "AC")
    links["B", "b", "C"] = ("beta", 4)
    links["C", "beta", "B"] = ("b", 4)
    result = _call_panel("ABC", links, absent="C")
    assert result["support"] == "review"
    assert not result["copy"]
    # A supplemental panel remains advisory.
    assert _call_panel("ABC", links, absent="C", supplemental="C")["copy"]


def test_tied_transcript_hit_uses_all_competitors(monkeypatch):
    from twig.locus.projection_calls import _placement

    monkeypatch.setattr(
        "twig.locus.reference_projection._evaluate",
        lambda *args: dict(
            gene="one",
            near_loci="one,two",
            split_flag="",
            disposition="competing_protein_loci",
            transcript_genes="two",
        ),
    )
    row = dict(pid="p", source_pair="consistent", source_extraction="consistent")
    assert (
        _placement(row, {}, {}, {}, {}, {}, {})["disposition"]
        == "competing_protein_loci"
    )
