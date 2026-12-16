"""Distinguish shared and coincident insertion events with repeated codons."""

import pytest

from benchmarks.transfer.boundary_accuracy import score_boundaries


def _data():
    # Site 3 was deleted. Insertion 2 must still start at site 4.
    a, b = [0, 2, 1], [0, 4, 1]
    rows = {"a": a, "b": a, "c": b, "d": b}
    trial = {
        "a": [0, 2, None, 1],
        "b": [0, 2, None, 1],
        "c": [0, None, 4, 1],
        "d": [0, None, 4, 1],
    }
    t = dict(
        root_size=2,
        sites=rows,
        oracle_order=[0, 2, 4, 1],
        events=[("x", 0, 1, 2), ("y", 0, 2, 1)],
    )
    report = {
        "intervals": [
            dict(start=2, end=2, output_start=2, output_end=3, realigned=True)
        ]
    }
    return rows, trial, report, t


def test_coincident_insertion_and_flank_cost():
    rows, trial, audit, t = _data()
    dropped = {n: row[:-1] for n, row in trial.items()}
    r = score_boundaries(rows, trial, rows, dropped, audit, t)
    assert r["baseline_raw"]["bad_independent"] == 4
    assert r["raw_changes"]["lost_false_independent"] == 4
    assert r["trial_raw"]["wrong"] == 0
    assert r["trial_post"]["right_insert"] == 2
    assert r["trial_post"]["right_near"] == 6
    assert r["post_changes"]["lost_true_near"] == 6
    assert r["windows"][0]["wrong_before"] == 4


def test_shift_and_missing_tip():
    rows, trial, audit, t = _data()
    other = dict(trial, c=[None, 0, 4, 1])
    r = score_boundaries(rows, trial, rows, other, audit, t)
    assert r["trial_post"]["bad_mixed"] == 2
    assert r["trial_post"]["wrong_ends_near"] == 2
    with pytest.raises(ValueError):
        score_boundaries(rows, trial, rows, dict(other, c=[1, 4, 0, None]), audit, t)
    with pytest.raises(ValueError):
        score_boundaries(rows, trial, rows, {}, audit, t)
