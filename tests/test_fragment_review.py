"""Verify independent interval evidence on the submitted CDS coordinate system."""

import pytest

from twig.seqlab.fragment_review import _review_fragments, _trace
from twig.utils import TwigError


def test_traceback_local_identity_and_subject_gaps():
    tr = _trace(1, 2, 11, 5, 14, 30, "2AC2-GT-4", [])
    assert tr.counts(4, 34) == (9, 8)
    assert tr.counts(4, 10) == (2, 2)
    with pytest.raises(TwigError, match="traceback"):
        _trace(0, 1, 5, 1, 4, 5, "5", [])
    with pytest.raises(TwigError, match="traceback"):
        _trace(0, 1, 5, 1, 5, 5, "2?3", [])


def three(subject, ends=(True, True)):
    return [(t, t + ".1", False, ends, subject) for t in "BCD"]


def run(seq, review, hits, genome=False):
    return _review_fragments(seq, review, hits, "A", 3, genome, 50, 50)[0]


def test_both_ends_require_complete_peer_markers_and_an_anomaly():
    # The query shares the annotated stop, which must survive a proposed 3' edit.
    seq = "ATG" + "GCT" * 79 + "TGA" + "GGA" * 30
    d = {"supported": [(0, 240)], "terminal_review_intervals": [(240, len(seq))]}
    tr = _trace(0, 1, 80, 1, 80, 81, "80", [])
    data = three(tr)
    record = run(seq, d, data)
    assert record["decision"] == "trim_candidate" and record["proposed_mask"] == [
        243,
        333,
    ]
    assert record["applied"] is False
    assert run(seq, d, data[:2] + [data[0]] * 6)["decision"] == "uncertain"
    assert run(seq, d, three(tr, (True, False)))["decision"] == "uncertain"
    assert run(seq, d, data, True)["reason"] == "check_own_genome_and_splice_junctions"
    assert run(seq.replace("TGA", "CGA"), d, data)["decision"] == "uncertain"
    x = "TAA" + "GCT" * 29 + "ATG" + "GCT" * 79
    tr = _trace(0, 31, 110, 1, 80, 80, "80", [])
    d = {"supported": [(90, 330)], "terminal_review_intervals": [(0, 90)]}
    assert run(x, d, three(tr))["proposed_mask"] == [0, 90]


def test_local_competing_copy_and_internal_disruption():
    seq = "GCT" * 100
    d = {"supported": [(0, 120), (180, 300)], "terminal_review_intervals": []}
    skip = _trace(
        0,
        1,
        100,
        1,
        80,
        80,
        "40" + "A-" * 20 + "40",
        [(0, 40, 0, 40), (60, 100, 40, 80)],
    )
    data = three(skip)
    assert run(seq, d, data)["decision"] == "trim_candidate"
    domain = _trace(0, 41, 60, 15, 34, 90, "20", [])
    assert (
        run(seq, d, data + [("E", "other", False, (True, True), domain)])["reason"]
        == "partial_or_competing_match"
    )
    full = _trace(0, 1, 100, 1, 100, 100, "100", [])
    alt = ("E", "alternative", False, (True, True), full)
    assert run(seq, d, data + [alt])["decision"] == "keep"
    assert (
        run(seq, d, data + [alt, ("R", "g1", True, (False, False), skip)])["reason"]
        == "conflicting_reference_placement_or_isoform"
    )
    assert (
        run(seq[:150] + "TAG" + seq[153:], d, data)["reason"]
        == "stop_inside_disputed_interval"
    )
    # A high scoring HSP across the family can still have a poor local match.
    poor = _trace(0, 1, 100, 1, 100, 100, "40" + "AC" * 20 + "40", [])
    assert (
        run(seq, d, data + [("E", "distant", False, (True, True), poor)])["decision"]
        == "uncertain"
    )


def test_proposal_does_not_clip_confirmed_core_or_hide_invalid_coordinates():
    from twig.seqlab.fragment_review import _anomalous_end

    # The only possible ATG begins one codon inside the peer-supported core.
    seq = "TAG" + "GCT" * 30 + "ATG" + "GCT" * 50
    assert _anomalous_end(seq, "left", 0, 90) == (None, None)
    seq = "GCT" * 28 + "TAG" + "GCT" * 40
    assert _anomalous_end(seq, "right", 90, len(seq)) == (None, None)
    with pytest.raises(TwigError, match="traceback coordinates"):
        _trace(0, 0, 5, 1, 5, 9, "5", [])
