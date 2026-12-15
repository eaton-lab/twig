"""Check site ancestry, branch indels, planted errors and paired scores."""

from collections import Counter

import pytest
import toytree

from benchmarks.transfer.indel_boundary import _boundary
from benchmarks.transfer.indel_panel import DESIGN, _simulate
from benchmarks.transfer.indel_results import _ancestry, _interval, _metrics
from benchmarks.transfer.score import _pairs
from benchmarks.transfer.trees import _splits


def test_simulation_indel_truth():
    rows, data = _simulate(334356, DESIGN[-1])
    assert (rows, data) == _simulate(334356, DESIGN[-1])
    assert len(rows) == 16
    assert {e[1] for e in data["events"]} == {"ins", "del"}
    assert len(data["accelerated"]) == 3
    assert len(_splits(toytree.tree(data["tree"]), set(rows))) == 13
    inserted = Counter()
    for name, sites in data["sites"].items():
        assert 3 * len(sites) == len(rows[name])
        real = [i for i in sites if i >= 0]
        assert len(set(real)) == len(real)
        inserted.update(i for i in real if i >= data["root_size"])
    assert _pairs(inserted) > 0


@pytest.mark.parametrize("case", [DESIGN[4], DESIGN[-1]])
def test_independent_tract_removal_preserves_inherited_pairs(case):
    rows, data, raw = _boundary(21251, case)
    assert rows == {n: s.replace("-", "") for n, s in raw.items()}
    lookup = _ancestry(raw, data["sites"])
    start, end = data["boundary"]
    kept = {n: s[: 3 * (start - 1)] + s[3 * end :] for n, s in raw.items()}
    before = _metrics(raw, raw, data, lookup)
    after = _metrics(raw, kept, data, lookup)
    assert before["fp"] == before["foreign"] > 0
    assert before["tp"] == after["tp"]
    assert after["f1"] == after["fast_recall"] == 1
    assert after["fp"] == 0
    assert after["inserted"] == after["insertions"]


def test_coincident_bases_do_not_establish_homology():
    raw = {"sample1": "AAACCCGGG", "sample2": "AAACCCGGG"}
    data = dict(
        sites={"sample1": [0, 1, 2], "sample2": [0, 3, 2]}, fast=[0], root_size=1
    )
    metrics = _metrics(raw, raw, data, _ancestry(raw, data["sites"]))
    assert metrics["tp"] == 2 and metrics["fp"] == 1
    assert metrics["inserted"] == 1
    assert _interval([0] * 24) == (0.0, 0.0)
