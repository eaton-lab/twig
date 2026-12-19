"""Independent regression checks for the simulated DTL benchmark."""

import contextlib
import io
import random
import shutil
from collections import Counter

import numpy as np
import pytest
import toytree

from benchmarks.transfer.check import _check
from benchmarks.transfer.child_first import _merge
from benchmarks.transfer.history import SCENARIOS, SAMPLES, TRANSFER, _history
from benchmarks.transfer.placement import _counts, _measure
from benchmarks.transfer.score import _coverage, _read
from benchmarks.transfer.simulate import _evolve, _rng, _simulate
from benchmarks.transfer.trees import _contrast, _matrix, _splits


def test_reproducible_separate_inputs_and_truth(tmp_path):
    with contextlib.redirect_stdout(io.StringIO()):
        for name in ("a", "b"):
            _simulate(tmp_path / name, 42, 2)
    a = tmp_path / "a"
    assert (a / "dataset.json").read_bytes() == (
        tmp_path / "b/dataset.json"
    ).read_bytes()
    result = _check(a)
    assert result["histories"] == 66 and result["gains"] == 36
    rows = _read(a / "truth/families.tsv")
    assert Counter((r["fold"], r["scenario"]) for r in rows) == {
        (f, s): 3 for f in ("test", "train") for s in SCENARIOS
    }
    assert all("truth" not in p.read_text() for p in (a / "inputs").iterdir())
    with pytest.raises(FileExistsError):
        _simulate(a, 42, 2)
    p = a / "inputs" / "R1.pep"
    p.write_text("invalid")
    with pytest.raises(ValueError, match="R1.pep"):
        _check(a)


@pytest.mark.parametrize("scenario", SCENARIOS)
def test_event_history_is_not_a_tree_discordance_label(scenario):
    tree, events, roles = _history(scenario, random.Random(71))
    seqs = _evolve(tree, _rng(7), 100, "deep")
    names = {k: "__".join(k) for k in seqs}
    is_transfer = any(e["event"] == "transfer" for e in events)
    assert is_transfer == (scenario in TRANSFER)
    assert [t for t in SAMPLES if (t, "X") in seqs] or not is_transfer
    inferred = toytree.tree(tree._newick(names))
    marked = _contrast(_splits(inferred, set(names.values())))
    if is_transfer:
        assert marked == {n for n in names.values() if n.endswith("__X")}
    elif scenario == "hidden_paralogy":
        assert marked == {roles["focal"] + "__B"}
    else:
        assert not marked
    if scenario == "ancestral_loss":
        assert (roles["sister"], "X") not in seqs
        assert sum(e["event"] == "loss" for e in events) == 1


def test_event_scoring_ancestral_descendants_and_replacement():
    h = dict(focal="R1", sister="R2", donor="D1")
    rows = {
        name: dict(assembly=name[:2], locus=name[2])
        for name in ("R1A", "R2A", "D1A", "R1X", "R2X")
    }
    labels = dict.fromkeys(rows, 1)
    assert _coverage(h, rows, labels, {1}) == (1, 1)
    assert _coverage(h, rows, labels, set()) == (0, 0)
    assert _coverage(h, rows, {**labels, "R2X": 2}, {1, 2}) == (0, 0)
    assert _coverage(h, rows, {**labels, "R1A": 2}, {1, 2}) == (1, 0)
    del rows["R1A"]
    assert _coverage(h, rows, labels, {1}) == (1, None)


def test_known_misalignment_filter_loss_and_insertions():
    source = {"x": "ATGAAAGCT", "y": "ATGGCT"}
    trim = {k: dict(retained_intervals=[[0, len(v)]]) for k, v in source.items()}
    copies = {k: dict(family="F") for k in source}
    sites = {"x": [0, -1, 1], "y": [0, 1]}
    clean = {"x": source["x"], "y": "ATG---GCT"}
    raw, post = _measure(clean, {"x": "ATG", "y": "ATG"}, trim, source, sites, copies)
    assert raw["f1"] == 1 and post["precision"] == 1 and post["recall"] == 0.5
    wrong = {"x": source["x"], "y": "ATGGCT---"}
    raw, _ = _measure(wrong, {}, trim, source, sites, copies)
    assert raw["precision"] == raw["recall"] == 0.5
    # A shared integer site ID from different histories is never homologous.
    assert _counts([("F", [0], [(1, 0)], 0), ("G", [0], [(1, 0)], 0)])["correct"] == 0
    with pytest.raises(ValueError, match="round-trip"):
        _measure({**wrong, "x": "ATGCCCGCT"}, {}, trim, source, sites, copies)


def test_distances_match_toytree():
    rows = dict(a="TTTCAGC-", b="ACT-NNCA", c="TGCAAGCN", d="TTTCAACT")
    expected = toytree.infer.sequence_distance_matrix(rows, model="p")
    np.testing.assert_allclose(_matrix(rows), expected)


@pytest.mark.skipif(not shutil.which("mafft"), reason="requires MAFFT")
def test_early_merge_recovers_opaque_codons(tmp_path):
    profiles = [
        dict(a="ATGNNNGCTTAA", b="ATG---GCTTAA"),
        dict(c="ATGTT!GCT", d="ATGTTCGCC"),
    ]
    result = _merge(profiles, tmp_path)
    assert {k: v.replace("---", "") for k, v in result.items()} == {
        n: s.replace("---", "") for p in profiles for n, s in p.items()
    }


def test_column_map_resolves_a_repeat_across_rows():
    from benchmarks.transfer.placement import _column_map

    raw = {"x": "GCTGCT", "y": "AAAAAC"}
    assert _column_map(raw, {"x": "GCT"}) == {}
    assert _column_map(raw, {"x": "GCT", "y": "AAC"}) == {2: 1}


def test_partition_counts_disjoint_pair_classes():
    from benchmarks.transfer.placement import _partition

    guide = dict(child=dict(a=1, b=1, c=2, d=3), eligible=[1, 2])
    rows = {name: ("F", [0], [(1, 0)], 0) for name in "abcd"}
    rows["c"] = ("F", [0], [(2, 0)], 0)
    s = _partition(rows, guide)
    assert s["within"] == dict(correct=1, proposed=1, possible=1)
    assert s["between"] == dict(correct=0, proposed=0, possible=2)
    assert s["residual"] == dict(correct=2, proposed=2, possible=3)


def test_pairing_uses_histories_and_rejects_changed_panels():
    import pandas as pd

    from benchmarks.transfer.report import _paired

    a = pd.DataFrame({"family": ["one", "one", "two"], "f1": [0.5, 0.5, 0.5]})
    b = a.assign(f1=[0.7, 0.7, 0.3])
    v = _paired(a, b.iloc[::-1])
    assert v["better"] == v["worse"] == 1
    assert v["mean_pp"] == pytest.approx(0)
    with pytest.raises(ValueError, match="Unpaired"):
        _paired(a, b.iloc[1:])


def test_silent_self_hit_loss_rejected(tmp_path):
    import gzip
    import json

    from benchmarks.transfer.score import _audit_search
    from benchmarks.transfer.simulate import _digest

    p = tmp_path / "pairs.gz"
    with gzip.open(p, "wt") as f:
        f.write("0\t0\t43\n")
    record = dict(
        samples=[dict(count=2)],
        hits=[dict(query=0, target=0, path=p.name, sha256=_digest(p))],
    )
    (tmp_path / "search.json").write_text(json.dumps(record))
    with pytest.raises(ValueError, match="Missing self hits"):
        _audit_search(tmp_path)
