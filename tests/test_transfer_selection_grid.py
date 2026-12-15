"""Regression checks for the paired selection and partner-disagreement benchmarks."""

import hashlib
import json
import math
from collections import Counter

import pytest

from benchmarks.transfer.selection_grid import MODELS, _check, _crossfit, _model, _rank
from benchmarks.transfer.selection_partners import (
    _agree,
    _coordinates,
    _frontier,
    _weight,
)


def _example(srv, sink):
    tested = {t: "Test" for t in "F1 F2 F3 F4 F12 F34 Fore".split()}
    tested.update(
        {t: "Background" for t in "A1 A2 B1 B2 R1 R2 A12 B12 Dup Ref".split()}
    )
    rates = {
        str(int(sink) + i): dict(omega=omega, proportion=mass)
        for i, (omega, mass) in enumerate([(0.25, 0.79 if sink else 0.8), (2, 0.2)])
    }
    if sink:
        rates["0"] = dict(omega=100, proportion=0.01)
    classes = {"Test": rates, "Background": rates}
    if srv:
        classes["Synonymous site-to-site rates"] = {
            str(i): dict(proportion=1 / 3, rate=i * 0.5) for i in range(3)
        }
    return dict(
        runtime="2.5.93",
        tested={"0": tested},
        input={"number of sequences": 10, "number of sites": 11, "trees": {"0": "t"}},
        analysis={
            "settings": {
                "error-sink": int(sink),
                "srv": "Yes" if srv else "No",
                "mss": "No",
                "multiple-hit": "None",
            }
        },
        fits={
            "Unconstrained model": {
                "Rate Distributions": classes,
                "Log Likelihood": -10,
            },
            "Constrained model": {"Log Likelihood": -13},
        },
        **{"test results": {"LRT": 6, "p-value": 0.5 * math.exp(-3)}},
    )


@pytest.mark.parametrize("model", MODELS)
def test_verify_four_models_and_swapped_result(model):
    report = _example(*MODELS[model])
    result = _model(report, model, 11, "t")
    assert result["call"] == 1 and not result["numerical_warning"]
    with pytest.raises(ValueError, match="model"):
        _model(report, "baseline" if model != "baseline" else "both", 11, "t")
    with pytest.raises(ValueError, match="input"):
        _model(report, model, 13, "t")
    report["tested"]["0"]["F3"] = "Background"
    with pytest.raises(ValueError, match="branch"):
        _model(report, model, 11, "t")


def test_error_class_and_calibration_audit():
    report = _example(True, True)
    report["fits"]["Unconstrained model"]["Rate Distributions"]["Test"]["0"][
        "omega"
    ] = 99
    with pytest.raises(ValueError, match="error class"):
        _model(report, "both", 11, "t")
    report = _example(True, False)
    report["test results"]["p-value"] = 0.001
    with pytest.raises(ValueError, match="Inconsistent"):
        _model(report, "srv", 11, "t")


def test_fit_receipt_checks_matrix_path_tree_and_timer(tmp_path):
    folder = tmp_path / "fits" / "F0001-srv"
    folder.mkdir(parents=True)
    args = (
        "hyphy CPU=1 LIBPATH=/lib busted --alignment /project/inputs/F0001.fa "
        "--tree /project/inputs/tree.nwk --branches Test --rates 2 --srv Yes "
        "--kill-zero-lengths No --error-sink No --grid-size 25 --output result.json"
    )
    report = _example(True, False)
    report["input"]["file name"] = "/project/inputs/F0001.fa"
    report["timers"] = {"Overall": {"timer": 102}}

    def read_fit(command):
        blob = json.dumps(report).encode()
        (folder / "result.json").write_bytes(blob)
        (folder / "command").write_text(command)
        (folder / "done").write_text(hashlib.sha256(blob).hexdigest() + "  result.json")
        return _check(tmp_path, {"tag": "F0001"}, "srv", "t", 11)

    assert read_fit(args)["hyphy_seconds"] == 102
    with pytest.raises(ValueError, match="model arguments"):
        read_fit(args.replace("tree.nwk", "other.nwk"))
    with pytest.raises(ValueError, match="model arguments"):
        read_fit(args + " --rates 3")
    report["input"]["file name"] = "/elsewhere/inputs/F0001.fa"
    with pytest.raises(ValueError, match="Wrong matrix"):
        read_fit(args)
    report["input"]["file name"] = "/project/inputs/F0001.fa"
    report["timers"]["Overall"]["timer"] = -1
    with pytest.raises(ValueError, match="timer"):
        read_fit(args)


def test_crossfit_uses_only_opposite_panel_negatives():
    rows = [
        dict(batch=b, regime="control", lrt=i + offset)
        for b, offset in [("a", 0), ("b", 10)]
        for i in range(96)
    ]
    rows.extend(
        [
            dict(batch="a", regime="positive", lrt=100),
            dict(batch="b", regime="positive", lrt=100),
        ]
    )
    _crossfit(rows)
    assert [r["heldout_cutoff"] for r in rows[-2:]] == [101, 91]
    assert [r["heldout_call"] for r in rows[-2:]] == [0, 1]
    with pytest.raises(ValueError):
        _crossfit(rows[1:])


def test_rank_pairs_do_not_cross_challenges():
    rows = [
        dict(
            batch="a",
            challenge=c,
            panel="weak",
            regime=r,
            lrt=value + int(r == "positive" and c == "x"),
        )
        for c, value in [("x", 0), ("y", 9)]
        for r in ("control", "positive")
        for _ in range(12)
    ]
    assert _rank(rows) == 0.75


def test_partner_ordinal_mask_and_repeat():
    seqs = {"a": "GGGGGGAAA", "b": "GGGAAA"}
    _, original = _coordinates({"a": seqs["a"], "b": "---GGGAAA"}, seqs)
    _, moved = _coordinates({"a": seqs["a"], "b": "GGG---AAA"}, seqs)
    assert _agree(original, ("a", 1), ("b", 0))
    assert not _agree(moved, ("a", 1), ("b", 0))
    _, masked = _coordinates({"a": "GGGNNNAAA", "b": "---NNNAAA"}, seqs, masked=True)
    assert not _agree(masked, ("a", 1), ("b", 0))
    assert _agree(masked, ("a", 2), ("b", 1))
    with pytest.raises(ValueError, match="preserve"):
        _coordinates({"a": seqs["a"], "b": "---TTTAAA"}, seqs)


def test_cost_budget_counts_tied_predictions_fractionally():
    scores = {
        2: Counter(correct=2, wrong=6),
        1: Counter(correct=4, wrong=2),
        0: Counter(correct=2, wrong=2),
    }
    assert _weight(scores, 3) == {2: 1, 1: 0.25}
    assert _weight(scores, 0) == {}
    assert 0 not in _weight(scores, 10)


def test_context_matched_control_and_cost():
    base = dict(
        group="g",
        gap=0,
        same_aa=1,
        within=0,
        location="root",
        end=0,
        paralog=0,
        coherent=0,
    )
    rows = [
        dict(base, state=state, n=n, indels=m, macse=f, readd=f * 2, combined=f * 4)
        for state, n, m, f in [
            ("true", 4, 1, 1),
            ("true", 4, 0, 1),
            ("wrong", 2, 0, 1),
            ("true", 8, 0, 0),
        ]
    ]
    summary, _ = _frontier(rows, "one")
    lookup = {r["method"]: r for r in summary}
    assert lookup["combined"]["lost"] == 4
    assert lookup["combined"]["errors_found"] == 1
    assert lookup["random"]["errors_found"] == pytest.approx(4 / 9)
    assert lookup["indels"]["errors_found"] == 0


def test_error_component_does_not_make_biological_boundary_positive():
    report = _example(False, True)
    report["fits"]["Unconstrained model"]["Rate Distributions"]["Test"]["2"][
        "omega"
    ] = 1
    report["test results"] = {"p-value": 0.5, "LRT": 0}
    fit = _model(report, "error", 11, "t")
    assert fit["boundary"] == 1 and not fit["call"] and not fit["numerical_warning"]
    assert fit["lrt_delta"] == 6


def test_partner_graph_preserves_supported_bridges_and_input_rows():
    from benchmarks.transfer.selection_components import _split

    # A single independent link to C protects its relationship to A's
    # whole lineage. Only D is disconnected in the first column.
    observed = {"a": "ACC", "b": "GTT", "c": "GCT", "d": "GTA"}
    independent = {
        "a": "ACC------",
        "b": "---GTT---",
        "c": "GCT------",
        "d": "------GTA",
    }
    lineages = dict(a=1, b=1, c=2, d=3)
    out, changes = _split(observed, independent, observed, lineages)
    assert out == {"a": "ACC---", "b": "GTT---", "c": "GCT---", "d": "---GTA"}
    assert [r["copies"] for r in changes] == ["a,b,c", "d"]
    assert observed["a"] == "ACC"


def test_split_only_never_joins_two_old_columns():
    from benchmarks.transfer.selection_components import _split

    initial = {"a": "GTC---", "b": "---GTC"}
    independent = {"a": "GTC", "b": "GTC"}
    output, edits = _split(initial, independent, independent, dict(a=1, b=2))
    assert output == initial and not edits


def test_disagreement_must_improve_both_batches_before_trial():
    from benchmarks.transfer.selection_components import _check_budget

    examples = []
    for batch in ["a", "b"]:
        examples.extend(
            [
                dict(batch=batch, method="macse", eligible_cost=5, eligible_errors=10),
                dict(batch=batch, method="indels", lost=6, errors_found=8),
            ]
        )
    _check_budget(examples)
    examples[-2]["eligible_cost"] = 7
    with pytest.raises(ValueError, match="insufficient"):
        _check_budget(examples)
