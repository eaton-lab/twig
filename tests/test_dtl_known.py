"""Check known-rate simulation, root blinding and event identity."""

import json
import random

import pytest
import toytree

from benchmarks.dtl.evaluate import R, _events, _vector
from benchmarks.dtl.report import _metrics, _truth
from benchmarks.dtl.simulate import CHILDREN, DEST, SHIFTED, TREE, _batch, _history


def test_eligible_destinations_and_clade():
    assert "R12" not in DEST["R1"]
    assert "Anc30" not in DEST["Anc18"]
    assert set(DEST["Anc30"]) == set(CHILDREN) - {"Anc30"}
    assert DEST["R1"] == sorted(
        set(CHILDREN) - {"R1", "R12", "Anc18", "Anc22", "Anc30"}
    )
    assert SHIFTED == R


@pytest.mark.parametrize("rare", [False, True])
def test_forward_process_replay(rare):
    rng = random.Random(34)
    mirror = random.Random(34)
    for _ in range(100):
        h = _history(rng, True, rare)
        assert h == _history(mirror, True, rare)
        if h is None:
            continue
        tree = toytree.tree(h["tree"])
        assert not tree.is_rooted()
        assert set(tree.get_tip_labels()) == set(h["links"])
        assert set(h["links"].values()) <= set(TREE.get_tip_labels())
        assert tree.distance.get_treedist_rf(toytree.tree(h["rooted"]).unroot()) == 0
        for kind, s, r, left, right in h["events"]:
            if kind == "T":
                assert r in DEST[s]
            assert not set(left) & set(right)
            assert set(left + right) <= set(h["links"])


def test_truth_separate_and_training_nested(tmp_path):
    (tmp_path / "inputs/trees").mkdir(parents=True)
    _batch(tmp_path, "H1", 101, 1, True)
    p = tmp_path / "inputs"
    assert (p / "H1-101.txt").read_text().startswith((p / "H1-100.txt").read_text())
    assert not list(p.rglob("*.jsonl"))
    row = json.loads((tmp_path / "H1.jsonl").read_text().splitlines()[0])
    assert (p / "trees/H1G00001.nwk").read_text().strip() == row["tree"]


def test_copy_and_branch_are_required_even_when_one_descendant_survives():
    row = dict(
        family="f",
        links={"X": "R1"},
        events=[["T", "S1", "R12", [], ["X"]], ["T", "S2", "R2", ["X"], []]],
    )
    assert _truth(row) == {("f", "R12", "X"): ("S1", "ancestral", 1, False)}
    r = _metrics(set(), set(_truth(row)), {("f", "R1", "X"), ("g", "R1", "Y")}, {"g"})
    assert (r["hits"], r["wrong"], r["exact_copy"], r["false_families"]) == (0, 2, 1, 1)


def test_sampled_xml_event_votes():
    xml = b"""<xml><recGeneTree><clade><name>NULL</name><eventsRec>
    <transferBack destinationSpecies="R12"/><transferBack destinationSpecies="R12"/>
    </eventsRec><clade><name>X2</name><eventsRec/></clade>
    <clade><name>X1</name><eventsRec/></clade>
    <clade><name>loss</name><eventsRec><transferBack destinationSpecies="S4"/></eventsRec></clade>
    </clade></recGeneTree></xml>"""
    assert _events(xml, ["X1", "X2"]) == {("R12", "X1,X2")}
    with pytest.raises(ValueError, match="tip aliases"):
        _events(xml, ["X1"])


def test_known_vector_uses_checkpoint_order(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    p = tmp_path / "fit/H1-100-C"
    (p / "model_parameters").mkdir(parents=True)
    (p / "model_parameters/per_species_rates.tsv").write_text(
        "species\tD\tL\tT\nR1\t1\t2\t3\nD1\t4\t5\t3\n"
    )
    (p / "checkpoint").mkdir()
    (p / "checkpoint/H1G00001.txt").write_text("3 31\n4 5 3 1 2 3")
    rates, vec = _vector("L-oracle")
    assert tuple(map(float, vec.split()[2:])) == rates["D1"] + rates["R1"]
    assert rates["R1"] == (0.075, 0.16, 0.0015)
