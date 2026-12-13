"""Check held-out reference and inflation benchmarks against small labelled panels."""

import importlib
from pathlib import Path

import pytest
from scipy.sparse import csr_matrix


@pytest.fixture
def trials(monkeypatch):
    # These two entry points are standalone scripts outside the installed package.
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "benchmarks"))
    return tuple(
        importlib.import_module("context_" + m) for m in ("references", "inflation")
    )


def test_reference_ambiguity_within_and_between_loci(trials):
    ref, _ = trials
    matrix = csr_matrix(
        [
            [100, 100, 0, 0],
            [100, 0, 90, 0],
            [100, 0, 0, 95],
            [100, 0, 89, 0],
            [0, 0, 0, 0],
        ]
    )
    loci = {"p": "L1", "q": "L1", "r": "L2"}
    assert ref._predict(matrix, list("abcde"), list("pqrs"), loci) == {
        "a": "L1",
        "d": "L1",
    }


def test_consensus_does_not_count_missing_or_ignore_conflicts(trials):
    ref, _ = trials
    assert ref._consensus(["same", "?", "same"], 2) == "same"
    assert ref._consensus(["distinct", "?", "?"], 2) == "?"
    assert ref._consensus(["same", "same", "distinct"], 2) == "?"
    assert ref._vote("a", "b", {}) == "?"


def test_difficult_examples_are_within_family_and_not_double_counted(trials):
    ref, _ = trials
    matrix = csr_matrix([[0, 11, 9, 10], [11, 0, 8, 0], [9, 8, 0, 0], [10, 0, 0, 0]])
    pairs = ref._challenges(
        matrix, list("abcd"), dict(a=1, b=1, c=2, d=3), dict(a=1, b=1, c=1, d=2)
    )
    assert pairs == [("a", "b"), ("a", "c")]


def test_two_distinct_track_labels(trials):
    _, inf = trials
    a = {"x": -1, "y": 2}
    b = {"p": -1, "q": 3}
    assert inf._pairs("AABB", [a, b, a, b]) == ({(0, 2), (1, 3)}, {(0, 3), (1, 2)})
    assert inf._pairs("AABB", [a, b, a, a]) == (set(), set())
    # Two unambiguous assignments can still have conserved alternative flanks.
    aa = {**a, "z": 3}
    ab = {**a, **b, "z": 3}
    assert inf._pairs("AABB", [aa, b, ab, b]) == ({(0, 2)}, set())


def test_macro_precision_and_missing_labels(trials):
    _, inf = trials
    cases = [
        dict(
            n=20,
            positive=n,
            lost=loss,
            negative=0,
            separated=0,
            rbh=3,
            cut=0,
            under_six=0,
            seconds=0,
        )
        for n, loss in [(100, 0), (1, 1), (0, 0)]
    ]
    stats = inf._stats(cases)
    assert stats["retain"] == 0.5 and stats["balanced"] is None


def test_no_holdout_tuning_and_no_split_fallback(trials):
    _, inf = trials
    rows = [
        dict(fold=fold, inflation=v, balanced=s, retain=1, reciprocal_cut=r)
        for fold, v, s, r in [
            ("test", 3, 1, 0),
            ("train", 0, 0.5, 0),
            ("train", 2, 0.8, 0.06),
            ("train", 1.8, 0.8, 0.07),
        ]
    ]
    assert inf._select(rows) == dict(balanced=1.8, guarded=0)
