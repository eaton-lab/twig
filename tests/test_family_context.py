"""Controls for neighborhood-based family previews."""

import pytest

from twig.seqlab.family_context import (
    _assess,
    _blind,
    _checked,
    _layout,
    _markers,
    _match,
    _reference_vote,
    _windows,
)
from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file


def test_mixed_annotation(tmp_path):
    gff = tmp_path / "annotation.gff3"
    gff.write_text(
        "chr1\t.\tgene\t1\t30\t.\t+\t.\tID=g\n"
        "chr1\t.\tmRNA\t2\t28\t.\t+\t.\tID=dup;Parent=g\n"
        "chr2\t.\tmRNA\t5\t25\t.\t-\t.\tID=dup;Parent=h\n"
        "chr2\t.\tmRNA\t7\t29\t.\t-\t.\tID=t;Parent=h\n"
        "##FASTA\n>chr2\nAG\n"
    )
    genes, names = _layout(gff)
    assert genes == {"chr1": [(1, 30, "g")], "chr2": [(5, 29, "h")]}
    assert names == {"t": ("chr2", "h")}


def test_missing_neighbors_preserve_offsets_and_contig_boundaries():
    layout = {
        "A": [(i, i + 1, k) for i, k in enumerate("abcdefgg")],
        "B": [(1, 2, "b")],
    }
    labels = {("A", k): {k} for k in "acdfg"}
    labels["A", "e"] = {"e", "other"}
    result = {key: flanks for key, _, _, flanks in _windows(layout, labels)}
    assert ("A", "g") not in result
    assert result["B", "b"] == {}
    assert result["A", "d"] == {-3: "a", -1: "c", 2: "f"}


def test_tandem_and_focal_markers_excluded():
    chain = {-7: "x", -6: "a", -3: "z", -1: "x", 2: "b", 3: "c", 6: "d"}
    assert _markers(chain, "z") == {"b": 2, "c": 3}
    assert _markers(chain, "z", True) == {"a": -6, "d": 6}


def test_require_both_flanks_allow_inversion():
    left = {"a": -1, "b": 2}
    assert _match(left, {"a": 3, "b": -1}) == 2
    assert _match(left, {"a": -2, "b": -4}) == 0
    assert _match(left, {"a": 3}) == 0


def test_holdout_excludes_all_prediction_markers():
    distal = {"x": -7, "y": 6}
    assert _blind([("q", {}, distal), ("b", {}, distal), ("c", {"y": 2}, {})]) == [0, 0]


@pytest.mark.parametrize("score,expected", [(79, "a"), (80, "b"), (100, "b")])
def test_planted_paralog_conflict(score, expected):
    anchors = {"l": -1, "r": 1}
    distal = {"p": -7, "q": 9}
    loci = {
        "q": ("Q", anchors, distal),
        "a": ("A", {}, {}),
        "b": ("B", anchors, distal),
    }
    row = _assess("q", [("a", 100), ("b", score)], loci)
    assert row["local"] == row["outer"] == "b"
    assert row["combined"] == expected
    # Changing the independent evaluation label cannot change prediction.
    loci["a"] = ("A", {}, distal)
    other = _assess("q", [("a", 100), ("b", score)], loci)
    assert other["outer"] == "" and other["combined"] == expected


def test_parent_deduplication_and_abstention():
    loci = {p: (p[0], {}, {}) for p in ("q", "a1", "a2", "b")}
    candidates = [("a1", 99), ("a2", 92)]
    assert _assess("q", candidates, loci) is None
    row = _assess("q", candidates + [("b", 98)], loci)
    assert row["combined"] == "a1" and row["status"] == "insufficient"
    assert _assess("q", candidates + [("b", 99)], loci)["combined"] == ""


def test_ambiguous_reference():
    assert _reference_vote({}) is None
    assert _reference_vote({"a": 100, "b": 90}) is None
    assert _reference_vote({"a": 100, "b": 89}) == "a"


def test_membership_changed(tmp_path):
    path = tmp_path / "membership.tsv"
    path.write_text("OG1")
    original = digest_file(path)
    path.write_text("OG2")
    with pytest.raises(TwigError, match="checksum"):
        _checked(path, original)
