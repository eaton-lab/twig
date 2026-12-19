"""Guard global calibration against ID, label, tie and coverage errors."""

import importlib
from pathlib import Path

import numpy as np
import pytest
from scipy.sparse import csr_matrix

from twig.utils import TwigError


@pytest.fixture
def modules(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "benchmarks"))
    return tuple(
        importlib.import_module("context_" + m)
        for m in ("global", "evidence", "global_score")
    )


def test_reordered_mcl_labels_and_singletons(modules, tmp_path):
    graph, _, _ = modules
    data = tmp_path / "m.tsv"
    ids = [("A", "a"), ("B", "b"), ("C", "c"), ("D", "d")]
    data.write_text(
        "orthogroup\tassembly\tprotein_id\nOG2\tA\ta\n\tB\tb\nOG2\tC\tc\n\tD\td\n"
    )
    assert np.array_equal(
        graph._partition([[3], [2, 0], [1]], 4), graph._baseline(data, ids)
    )
    with pytest.raises(TwigError):
        graph._partition([[3], [2, 0]], 4)
    with pytest.raises(TwigError):
        graph._baseline(data, ids[::-1])


def test_best_hits_exclude_tied_and_empty_rows(modules):
    _, ev, _ = modules
    scores, cols = ev._best(
        csr_matrix([[0, 0, 0], [9, 1, 9], [0, 0, 0], [1, 8, 4], [0, 0, 0]])
    )
    assert list(scores) == [0, 9, 0, 8, 0]
    assert list(cols) == [-1, -1, -1, 1, -1]


def test_complete_and_eligible_are_separate(modules):
    _, _, s = modules
    labels = np.array([0, 0, 0, 0, 0, 0, 0, 7, 7, 7, 7])
    samples = np.array([0, 1, 0, 2, 3, 4, 5, 0, 0, 1, 2])
    sizes = s._sizes(labels, samples)
    assert (sizes[0], sizes[7]) == (6, 3)
    idx = np.array([[0, 1, 2, 3], [7, 8, 9, 10], [0, 1, 7, 3], [0, 8, 2, 3]])
    signals = s._signal(labels, sizes, idx)
    assert list(signals["pair"]) == [True, True, True, False]
    assert list(signals["complete"]) == [True, True, False, False]
    assert list(signals["eligible"]) == [True, False, False, False]


def test_scoring_does_not_borrow_missing_evidence_or_test_outcomes(modules):
    _, _, s = modules
    metrics = s._anchor_stats([np.array([1, 0.5]), np.array([np.nan, 0.25])], [0])
    assert metrics["negative_n"] == 0 and metrics["balanced"] == ""
    panel = [
        dict(inflation=value, fold=fold, rate=score)
        for value, fold, score in [
            (3, "test", 1),
            (1.4, "train", 0.8),
            (1.2, "train", 0.8),
            (1.1, "train", 0.7),
        ]
    ]
    assert s._best(panel, "rate") == 1.2
    assert [s._bin(n) for n in (20, 21, 100, 101, 500, 501)] == [
        "6-20",
        "21-100",
        "21-100",
        "101-500",
        "101-500",
        "501+",
    ]
