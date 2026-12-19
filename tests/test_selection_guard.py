"""Check screening uses no simulated labels and preserves codon coordinates."""

import pytest
from twig.seqlab.selection_guard import _gap_distance, _placements, _subset

from benchmarks.transfer.selection_audit import _contributions
from benchmarks.transfer.selection_trial import _ablation, _alternatives


def test_design_pairs_same_tree_before_counting_calls(monkeypatch, tmp_path):
    from benchmarks.transfer import selection_report

    rows = [
        dict(
            group=f"N{i:04}",
            samples=str(n),
            method="busted",
            arm=arm,
            regime="null",
            foreground="terminal",
            tree_sha="same",
            call=int((i, n, arm) == (4, 16, "phylogeny")),
        )
        for i in range(400)
        for n in [8, 16, 32, 64]
        for arm in ["oracle", "phylogeny", "realigned", "selection"]
    ]
    monkeypatch.setattr(selection_report, "_read", lambda path: rows)
    peaks = [dict(group="N0004", samples="16", arm="phylogeny", mixed=1)]
    result = selection_report._design_summary(tmp_path, peaks)
    (summary,) = [
        r
        for r in result
        if r["samples"] == "16"
        and r["cohort"] == "heldout"
        and r["foreground"] == "terminal"
    ]
    assert summary["n"] == 320
    assert summary["mixed_peak"] == summary["only_primary_vs_oracle"] == 1
    with pytest.raises(ValueError, match="peak"):
        selection_report._design_summary(tmp_path, [])
    rows[0]["tree_sha"] = "changed"
    with pytest.raises(ValueError, match="Non-comparable"):
        selection_report._design_summary(tmp_path, peaks)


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


def test_features_do_not_use_p_values_or_truth():
    from benchmarks.transfer.selection_risk import _features

    row = dict(
        samples="16",
        foreground="multiple",
        codons="5",
        shared_codons="4",
        replicated_codons="3",
        informative_nt="6",
    )
    for side in ("test", "reference"):
        row.update(
            {
                side + "_callable": "8",
                side + "_tips": "2",
                side + "_synonymous_columns": "3",
            }
        )
    context = {"near": "0.2", "chosen": "configured"}
    x = _features(row, context, 0.2)
    row.update(p=0.0001, call=1, correct=12, regime="positive", test_length="3.0")
    assert _features(row, context, 0.2) == x
    assert set(x) == {"design", "information", "context", "stability"}


def test_held_out_families_cannot_train_their_own_scores():
    import numpy as np

    from benchmarks.transfer.selection_risk import _auc, _predict

    folds = np.repeat(np.arange(5), 4)
    x = np.arange(40).reshape(20, 2)
    y = np.tile([0, 1, 0, 1], 5)
    pred = _predict(x, y, folds)
    y[:4] = 1
    assert np.allclose(pred[:4], _predict(x, y, folds)[:4])
    assert _auc(y, np.full(20, 0.5)) == 0.5
    assert _auc(y, y) == 1


def test_majority_and_tie(monkeypatch):
    from twig.seqlab import selection_guard as guard

    raw = {"a": "GCT---GCC", "b": "GCCGCCGCC", "c": "GCCGCC---"}
    shifted = {"a": "A-A", "b": "AAA", "c": "A-A"}
    masks = guard._placements(raw, shifted, per_copy=True)
    assert masks == {1: set(), 2: {"b", "c"}, 3: set()}
    assert guard._minority({"a": 0, "b": 1, "c": 0}) == {"b"}
    monkeypatch.setattr(guard, "_perturb", lambda *a, **k: masks)
    result = guard._mask_split_copies(raw, raw, {1: 1, 2: 2, 3: 3})
    assert result == {"a": "GCT---GCC", "b": "GCCNNNGCC", "c": "GCCNNN---"}
    assert raw["b"] == "GCCGCCGCC"


def test_site_support_uses_fully_optimized_null(tmp_path):
    import json

    from benchmarks.transfer.selection_audit import _support
    from benchmarks.transfer.simulate import _digest

    root = tmp_path / "N0000/16/fits/phylogeny/busted"
    root.mkdir(parents=True)
    result = root / "result.json"
    result.write_text(
        json.dumps(
            {
                "Site Log Likelihood": {
                    "unconstrained": [[-1, -3]],
                    "optimized null": [[-4, -2]],
                    "constrained": [[-9, -1]],
                }
            }
        )
    )
    receipt = dict(sha="a", tree_sha="b", digest=_digest(result), path=result.name)
    (root / "receipt.json").write_text(json.dumps(receipt))
    row = dict(
        group="N0000",
        samples="16",
        fit="phylogeny",
        sha="a",
        tree_sha="b",
        result_sha=receipt["digest"],
        codons=2,
        lrt=4,
    )
    assert _support(tmp_path, row) == [6, -2]
    with pytest.raises(ValueError, match="statistic"):
        _support(tmp_path, dict(row, lrt=14))
    result.write_text("{}")
    with pytest.raises(ValueError, match="Unmatched"):
        _support(tmp_path, row)
