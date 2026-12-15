"""Test known branch regimes, homology scoring and direction of selection tests."""

from collections import Counter

import pytest

from benchmarks.transfer.indel_results import _ancestry
from benchmarks.transfer.selection_calls import _validate, _wilson
from benchmarks.transfer.selection_control import _replace
from benchmarks.transfer.selection_panel import DESIGN, PROFILES, _draw
from benchmarks.transfer.selection_results import _scores
from twig.locus.annotation import _TABLE


def test_design_and_truth():
    assert Counter(r for r, _ in DESIGN) == dict(
        control=16, purifying=16, relaxed=16, positive=16
    )
    for i, (regime, rep) in enumerate(DESIGN):
        source, oracle, truth = _draw(2706, str(i), regime, rep)
        assert {n: s.replace("-", "") for n, s in oracle.items()} == source
        assert len(source) == 10
        k, low, high = PROFILES[regime]
        assert truth["k"] == k and truth["omega_test"] == [low, high]
        assert low == (0.08**k if k else 0.08)
        assert (high > 1) == (regime == "positive")
        assert len(truth["ends"]) == (3 if rep % 4 >= 2 else 0)
        # Independent insertions at the same breakpoint have distinct site IDs.
        collisions = [x[2] for x in truth["events"] if x[1] == 70]
        assert len(set(collisions)) == (2 if rep % 2 else 0)
        for n, s in oracle.items():
            seen = [
                j
                for col, j in enumerate(truth["oracle_order"])
                if s[3 * col : 3 * col + 3] != "---"
            ]
            assert seen == truth["sites"][n]
            assert all(
                _TABLE[source[n][j : j + 3]] != "*" for j in range(0, len(source[n]), 3)
            )


def test_matched_placement_retains_trim_and_separates_independent_insertions():
    raw = {"a": "AAAGTTGGG", "b": "AAATTAGGG"}
    primary = {"a": "GTTGGG", "b": "TTAGGG"}
    truth = {"sites": {"a": [0, 2, 1], "b": [0, 3, 1]}, "oracle_order": [0, 2, 3, 1]}
    assert _replace(raw, primary, truth) == {"a": "GTT---GGG", "b": "---TTAGGG"}


def test_pair_labels_use_ancestry():
    seqs = {"x": "AAATTTGCA", "y": "AAATTCGGA"}
    ids = {"x": [0, 1, 2], "y": [3, 1, 4]}
    counts = _scores(seqs, {1: 1, 2: 2, 3: 3}, _ancestry(seqs, ids), 3)
    assert counts["true_synonymous"] == 1
    assert counts["false_identical"] == counts["false_aa_difference"] == 1
    assert counts["true"] == 1 and counts["false"] == 2


@pytest.mark.parametrize("p,k,keep", [(0.049, 0.4, 1), (0.01, 1.6, 0), (0.05, 0.4, 0)])
def test_relax_direction_and_foreground(p, k, keep):
    branches = {n: "Test" for n in "F1 F2 F3 F4 F12 F34 Fore".split()}
    branches.update(
        {n: "Reference" for n in "A1 A2 B1 B2 R1 R2 A12 B12 Dup Ref".split()}
    )
    data = {
        "runtime": "2.5.93",
        "input": {
            "number of sequences": 10,
            "number of sites": 12,
            "trees": {"0": "tree"},
        },
        "tested": {"0": branches},
        "test results": {
            "p-value": p,
            "LRT": 1,
            "relaxation or intensification parameter": k,
        },
        "fits": {
            "RELAX alternative": {
                "Rate Distributions": {"Test": {"0": {"omega": 0.2, "proportion": 1}}}
            }
        },
    }
    result = _validate(data, "relax", 12, "tree")
    assert result["call"] == keep and result["significant"] == int(p < 0.05)
    branches["F1"] = "Reference"
    with pytest.raises(ValueError, match="branch assignment"):
        _validate(data, "relax", 12, "tree")


def test_small_null_panel_cannot_establish_zero_risk():
    lower, upper = _wilson(0, 32)
    assert lower == pytest.approx(0)
    assert 0.10 < upper < 0.11


def test_weak_panel_is_separate_and_reproducible(tmp_path):
    import json
    from benchmarks.transfer.selection_panel import _generate

    folder = tmp_path / "weak"
    _generate(folder, 756214103, weak=True)
    for group, regime in ((1, "relaxed"), (3, "positive")):
        truth = json.loads((folder / f"S{group:03}/truth.json").read_bytes())
        assert truth["regime"] == regime
        assert truth["omega_test"] == ([0.08**0.65, 1.0] if group == 1 else [0.08, 2.0])
    assert PROFILES["positive"][2] == 5 and PROFILES["relaxed"][0] == 0.2


def test_copy_projection_follows_residues_not_repeat_identity():
    from benchmarks.transfer.selection_comparison import _project

    primary = {"A": "GGAGGAGGA", "B": "GGAGGAGGA"}
    rows = {"A": "---GGANNN", "B": "GGAGGAGGA"}
    coord = {"A": [None, 1, 3], "B": [1, 2, 3]}
    sites = {(n, i): i for n in primary for i in range(1, 4)}
    projection = _project(rows, primary, coord, {1: 1, 2: 2, 3: 3}, sites)
    assert projection["A", 2] == 1 and projection["B", 2] == 2
    assert ("A", 3) not in projection
    coord["B"] = [2, 1, 3]
    with pytest.raises(ValueError, match="Reordered"):
        _project(rows, primary, coord, {1: 1, 2: 2, 3: 3}, sites)
