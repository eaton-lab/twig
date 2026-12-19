"""Regression checks for experimental anchor selection and short-interval trimming."""

import pytest

from twig.seqlab.align_settings import _grid, _read_settings
from twig.seqlab.anchor_consensus import _compare
from twig.seqlab.fragment_review import _Trace, _review_fragments
from twig.seqlab.interval_alignment import _short_masks
from twig.utils import TwigError


def test_short_policy_is_opt_in():
    settings = _read_settings(None)
    assert settings["align-pre"]["fragment-policy"] == "reviewed"
    assert "enrichment-method" not in settings["align-cds"]
    grid = _grid(["align-pre.fragment-policy=reviewed,reviewed-short"], preset="hybrid")
    assert grid["profile-01"] == settings
    assert grid["profile-02"]["align-pre"]["fragment-policy"] == "reviewed-short"
    with pytest.raises(TwigError, match="requires homolog-blocks"):
        _grid(["align-pre.fragment-policy=reviewed-short"], preset="macse")


def test_competitor_with_better_continuity_wins():
    # Highest seed count belongs to a paralog that lacks a central segment.
    msa = {
        "a": "MAC-DDDDDDDDDD",
        "b": "MACEDDDDDDDDDD",
        "c": "MACEDDDDDDDDDD",
        "q2": "MACEDDDDDDDDDD",
    }
    protein = {k: v.replace("-", "") for k, v in msa.items()}
    triplets = "ATG GCT TGT GAA".split() + ["GAT"] * 10

    def pair(anchor, *_):
        path = list(enumerate(triplets))
        if len(anchor) == 13:
            path[3:] = [(None, triplets[3]), *enumerate(triplets[4:], 3)]
        return path

    report = {}
    path = _compare(
        msa,
        protein,
        dict(a=9, b=5, c=6, q2=15),
        "".join(triplets),
        [],
        dict(a="A", b="A", c="C", q="Q", q2="Q"),
        "q",
        10000,
        pair,
        report,
    )
    assert path == list(enumerate(triplets))
    assert [r["copy"] for r in report["anchors"]] == ["b", "c"]
    assert len(report["comparisons"]) == 3


def test_conflicting_equally_good_paralogs_abstain():
    msa = dict(a="MA-", b="-MA", c="MA-")
    report = {}
    path = _compare(
        msa,
        dict.fromkeys(msa, "MA"),
        dict.fromkeys(msa, 4),
        "ATGGCC",
        [],
        dict(a="A", b="A", c="C", q="Q"),
        "q",
        10000,
        lambda *_: [(0, "ATG"), (1, "GCC")],
        report,
    )
    assert path is None and report["ambiguous_samples"] == ["A"]
    assert report["decision"] == "insufficient_anchors"


def _gap(conflict=None):
    seq = "ATG" * 10 + "TAG" + "GTC" * 19 + "GCT" * 10
    bits = ((1 << 10) - 1) * (1 + (1 << 30))
    skip = _Trace(0, 20, 0, 20, bits, bits, ((30, 90),))
    peers = [(s, s, False, (False, False), skip) for s in ("B", "C", "D")]
    if conflict == "isoforms":
        peers = [("B", s, False, ends, t) for _, s, _, ends, t in peers]
    if conflict in {"minor", "reference", "frame", "edge"}:
        pos = 10 if conflict in {"edge", "reference"} else 20
        opposing = _Trace(int(conflict == "frame"), 40, 0, 40, 1 << pos, 1 << pos, ())
        peers.append(("E", "other", conflict == "reference", (False, False), opposing))
    report = {
        "supported": [(0, 30), (90, 120)],
        "terminal_review_intervals": [],
        "masked": [],
    }
    report["fragment_review"] = _review_fragments(
        seq, report, peers, "Q", 3, False, 50, 50
    )
    _short_masks(
        report,
        seq,
        peers,
        "Q",
        4 if conflict == "quorum" else 3,
        native=conflict == "native",
    )
    return report


@pytest.mark.parametrize(
    "guard", ["native", "quorum", "minor", "reference", "frame", "isoforms"]
)
def test_reviewed_short_vetoes(guard):
    report = _gap(guard)
    assert not report["masked"]
    assert not report["fragment_review"][0]["applied"]


@pytest.mark.parametrize("case", [None, "edge"])
def test_short_masks_preserve_original_evidence(case):
    report = _gap(case)
    assert report["masked"] == [(30, 90)]
    record = report["fragment_review"][0]
    assert (
        record["applied"]
        and record["original_reason"] == "stop_inside_disputed_interval"
    )
    assert record["short_review"]["stop_offsets"] == [30]
    assert record["short_review"]["samples"] == ["B", "C", "D"]


def test_terminal_extension_requires_stop_and_complete_peers():
    for stop, complete in [(True, True), (True, False), (False, True)]:
        seq = ("TGA" if stop else "AAA") + "GTC" * 19 + "ATG" + "GCT" * 19
        bits = ((1 << 20) - 1) << 20
        aligned = _Trace(0, 20, 0, 20, bits, bits, ())
        peers = [(s, s, False, (complete, False), aligned) for s in ("B", "C", "D")]
        report = {
            "supported": [(60, 120)],
            "terminal_review_intervals": [(0, 60)],
            "masked": [],
        }
        report["fragment_review"] = _review_fragments(
            seq, report, peers, "Q", 3, False, 50, 50
        )
        _short_masks(report, seq, peers, "Q", 3, native=False)
        assert report["masked"] == ([(0, 60)] if stop and complete else [])
