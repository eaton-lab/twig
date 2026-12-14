"""Check screening uses no simulated labels and preserves codon coordinates."""

import pytest
from twig.seqlab.selection_guard import _gap_distance, _placements, _subset

from benchmarks.transfer.selection_audit import _contributions
from benchmarks.transfer.selection_trial import _ablation, _alternatives


def test_repeated_residues_are_tracked_by_ordinal():
    rows = {"a": "---GCTGCCGCA", "b": "GCAGCC---GCT"}
    assert _placements(rows, {"a": "A-AA", "b": "AAA-"}) == {1: 0, 2: 1, 3: 0, 4: 1}
    assert _gap_distance(rows) == {1: 2, 2: 1, 3: 0, 4: 1}
    with pytest.raises(ValueError):
        _placements(rows, {"a": "A-AA", "b": "AGA-"})
    with pytest.raises(ValueError):
        _gap_distance({"a": "AAA-AAGGA"})


def test_matched_width():
    raw = {"a": "GCTGGCTCC", "b": "---AGACTC"}
    choices = _alternatives(raw, {1: 0, 2: 1, 3: 0}, 16, "a")
    assert choices["stable"] == [1, 3] and len(choices["random"]) == 2
    assert _subset(raw, choices["stable"]) == {"a": "GCTTCC", "b": "---CTC"}
    for bad in [[2, 2], [0, 2], [1, 4], [3, 2], []]:
        with pytest.raises(ValueError):
            _subset(raw, bad)


def test_intervention_is_limited_to_mixed_peaks():
    rows = {"a": "CCCACA", "b": "CCCACA"}
    origins = {("a", 1): 1, ("b", 1): 2, ("a", 2): 3, ("b", 2): 3}
    src = {k: k[1] for k in origins}
    parts = list(_contributions(rows, origins, src, {1: 0, 2: 1}, [7, -2]))
    assert parts[0]["wrong_pairs"] == 1 and parts[1]["wrong_pairs"] == 0
    assert _ablation(rows, parts, "x") == {"omit_top": [2], "omit_control": [1]}
    parts[1]["delta"] = 8
    assert _ablation(rows, parts, "x") == {}
