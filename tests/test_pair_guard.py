"""Control pair conservation and the wider survey of selection-only alignments."""

import pytest

from twig.cli.subcommands import get_parser_align
from twig.seqlab import indel_realign as ir
from twig.seqlab.insertion_homology import _screen
from twig.seqlab.pair_guard import _disagreements, _protect_edges
from twig.utils import TwigError


def _offset(names="ABCDEF", left="ABC"):
    return {
        n: "GCT" * 8
        + ("AACCTACGTACCGGATGT" if n in left else "CGTACCGGATGTTTTAAT")
        + "GCT" * 8
        for n in names
    }


def _check(rows, **kw):
    return _screen(rows, {n: n for n in rows}, **kw)


def test_no_gap_expands_only_in_scan():
    rows = _offset()
    for options in ({}, {"guarded": True}, {"realign": True}):
        assert _check(rows, **options)["status"] == "unchanged"
    report = _check(rows, scan=True)
    assert report == _check(dict(reversed(list(rows.items()))), scan=True)
    (w,) = report["intervals"]
    assert report["status"] == "realigned"
    assert report["anchors"] == 16 and not report["unbounded"]
    assert w["context"] == "ungapped" and w["added"] == 2
    assert w["source_columns"]["D"] == [None, None, 9, 10, 11, 12, 13, 14]
    for n, seq in rows.items():
        assert ir._project(seq, n, report, 3).replace("-", "") == seq


def test_flag_cannot_by_itself_trigger_an_edit():
    rows = _offset("ABCDE", "A")
    report = _check(rows, scan=True)
    (w,) = report["intervals"]
    assert report["status"] == "unchanged" and w["reason"] == "unsupported_column"
    assert w["suspects"] == [
        dict(copy="A", column=i, disagree=4, compared=4) for i in range(9, 15)
    ]
    assert ir._project(rows["A"], "A", report, 3) == rows["A"]


def test_conflicting_paralogs_and_scoring_paths_cannot_multiply_votes():
    active = {n: [5] for n in "ABCDE"}
    samples = dict(A="a", B="b", C="b", D="d", E="e")
    from itertools import combinations

    paths = {p: set() for p in combinations(active, 2)}
    assert [
        f for f in _disagreements(active, samples, (paths, paths)) if f["copy"] == "A"
    ] == [dict(copy="A", column=6, disagree=3, compared=3)]
    second = {**paths, ("A", "C"): {(5, 5)}}
    assert "A" not in {
        f["copy"] for f in _disagreements(active, samples, (paths, second))
    }


def test_protection_requires_replication_and_concordance():
    active = {n: [0, 1, 2] for n in "ABC"}
    rows = {n: ["GCC", "CCC", "TTT"] for n in active}
    proposed = {"A": [0, 1, 2, None], "B": [None, 0, 1, 2], "C": [None, 0, 1, 2]}
    paths = {("A", "B"): {(0, 0), (2, 2)}, ("A", "C"): set(), ("B", "C"): set()}
    samples = {n: n for n in rows}
    guide = {k: 1 for k in paths}
    original, edges = _protect_edges(
        active, proposed, rows, samples, guide, (paths, paths)
    )
    assert original == active
    assert edges == [dict(column=i, pairs=[["A", "B"]]) for i in (1, 3)]
    for t, p in [(dict(samples, C="B"), paths), (samples, dict.fromkeys(paths, set()))]:
        assert _protect_edges(active, proposed, rows, t, guide, (paths, p)) == (
            proposed,
            [],
        )


def test_reanchoring_cannot_damage_the_opposite_edge(monkeypatch):
    monkeypatch.setattr(ir, "_protect_edges", lambda a, p, *args: (p, [{"column": 9}]))
    monkeypatch.setattr(ir, "_broken_edges", lambda *args: {-1: {"column": 14}})
    result = _check(_offset(), scan=True)
    assert result["status"] == "unchanged"
    assert result["intervals"][0]["reason"] == "edge_conflict"


def test_no_anchors_empty_and_unbounded_regions():
    rows = _offset()
    assert _check({n: s[24:42] for n, s in rows.items()}, scan=True)["unbounded"] == [
        [1, 6]
    ]
    edges = _check({n: "NNN" + s + "TAA" for n, s in rows.items()}, scan=True)
    assert edges["unbounded"] == [[1, 1], [24, 24]]
    empty = _check({n: s[:24] + "---" + s[-24:] for n, s in rows.items()}, scan=True)
    assert empty["intervals"][0]["reason"] == "empty_window"


@pytest.mark.parametrize("mode", ["guarded", "scan"])
def test_cli_explicit_and_mutually_exclusive(mode):
    args = ["-i", "p", "-o", "a", "--selection-insertions", mode]
    assert get_parser_align().parse_args(args).selection_insertions == mode
    with pytest.raises(TwigError, match="separate comparison"):
        _check(_offset(), realign=True, **{mode: True})


@pytest.mark.parametrize("mode", ["guarded", "scan"])
def test_displaced_glycine_is_protected_without_abandoning_the_expansion(mode):
    fragments = ["ACCAAATTTTTT---GGC", "AAACCCGACACCGGCAAA", "GGCGGCGGCGACACCGGC"]
    rows = {
        n: "GCT" * 8 + ("AGC" if n != "F" else "ATT") + fragments[i // 2] + "GCT" * 8
        for i, n in enumerate("ABCDEF")
    }
    (original,) = _check(rows, realign=True)["intervals"]
    old = original["source_columns"]
    assert old["A"].index(15) != old["E"].index(15)
    (block,) = _check(rows, **{mode: True})["intervals"]
    assert (
        block["realigned"] and block["unconstrained"]["reason"] == "supported_expansion"
    )
    assert block["protected"][0]["column"] == 15
    assert all(v[-1] == 15 for v in block["source_columns"].values())
