"""Tests for the next round of controlled profile and DTL comparisons."""

import pandas as pd
import pytest
import toytree

from benchmarks.transfer.events import _events
from benchmarks.transfer.mergers import _consensus, _evaluate, _restore, _validate
from benchmarks.transfer.placement import _fasta
from benchmarks.transfer.routing import _fit, _sharing, _within
from benchmarks.transfer.score import _read
from benchmarks.transfer.stress import _check, _stress


def test_profile_invariants():
    p = [dict(a="XK-L", b="-KTL"), dict(c="AAL")]
    assert _consensus(p[0]) == "XKTL"
    out = _restore(p, {"0": "XKTL", "1": "AA-L"})
    _validate(p, out)
    with pytest.raises(ValueError, match="Consensus"):
        _restore(p, {"0": "XKTL", "1": "AT-L"})
    with pytest.raises(ValueError, match="Child alignment"):
        _validate(p, {**out, "b": "KT-L"})
    with pytest.raises(ValueError, match="All-gap"):
        _consensus({"a": "-"})


def test_codon_site_alignment_score():
    proteins = {"a": "AAG", "b": "AG"}
    sites = {"a": [1, 2, 3], "b": [1, 3]}
    guide = dict(child={"a": "x", "b": "y"}, eligible=["x", "y"])
    ok = _evaluate(dict(a="AAG", b="A-G"), proteins, sites, guide)
    assert ok["f1"] == ok["between"] == 1
    err = _evaluate(dict(a="AAG", b="-AG"), proteins, sites, guide)
    assert err["f1"] == err["between"] == 0.5


def test_router_uses_only_raw_words():
    proteins = dict(a="ABCDE", b="ABCDE", c="KKKKKK", d="XXXX")
    mapping = dict(a="x", b="x", c="y", d="z")
    assert _sharing(proteins, mapping) == 0
    assert _within(proteins, mapping) == 1
    assert _within(dict(a="XXX", b="YYY"), mapping) == 0
    assert _within(dict(a="ABCDA", b="ABCDC"), mapping) == 0.5


def test_router_rejects_large_loss_and_duplicated_histories():
    data = pd.DataFrame(
        [
            dict(
                group=g,
                mode=m,
                family=g,
                f1=0.95,
                seconds=10 if m == "standard" else 3,
                sharing=0.5,
                feature_s=0.02,
            )
            for g in range(10)
            for m in ("standard", "current")
        ]
    )
    assert _fit(data)["cutoff"] == 0
    assert _fit(data.assign(family="one"))["cutoff"] is None
    data.loc[1, "f1"] = 0.939
    assert _fit(data)["cutoff"] is None


def test_xml_scoring_tracks_target_descendants_once():
    xml = b"""<recPhylo xmlns="urn:rec"><recGeneTree><phylogeny><clade>
    <eventsRec><transferBack destinationSpecies="R12"/><transferBack destinationSpecies="R12"/></eventsRec>
    <clade><name>x</name></clade><clade><name>y</name></clade>
    </clade></phylogeny></recGeneTree></recPhylo>"""
    assert _events(xml, {"x": "R2__z", "y": "R1__w"}) == {("R12", ("R1__w", "R2__z"))}
    with pytest.raises(ValueError, match="labels"):
        _events(xml, {"x": "R2__z"})


def test_stress_annotations_and_observation_controls(tmp_path):
    sample = tmp_path / "simulation"
    _stress(sample, replicates=2)
    histories = _read(sample / "truth/histories.tsv")
    assert len(histories) == 6
    for h in histories:
        assert h["transfer"] == "0"
        assert toytree.tree(h["tree1"]).ntips == 16
        assert (h["tree1"] == h["tree2"]) == (h["mosaic"] == "0")
    observed = _fasta(sample / "frameshift-challenge.fa")
    for r in _read(sample / "truth/deletions.tsv"):
        t, g = r["protein"].split("__")
        seq = _fasta(sample / "inputs" / (t + ".cds"))[g]
        pos = int(r["position_1based"]) - 1
        assert r["deleted"] == seq[pos]
        assert observed[r["protein"]] == seq[:pos] + seq[pos + 1 :]
    path = sample / "inputs/R1.genome"
    path.write_text(">chr1\nAAA\n")
    with pytest.raises(ValueError):
        _check(sample / "inputs", "R1")


def test_collinearity_bound():
    from benchmarks.transfer.order import _collinear

    assert _collinear([0, 1, 2, 3, 4], [0, 1, 3, 4]) == 4
    assert _collinear([0, 1, 2, 3, 4], [2, 3, 4, 0, 1]) == 3
    assert _collinear([0, 1], [2, 3]) == 0
    with pytest.raises(ValueError, match="unique"):
        _collinear([1, 1], [1, 2])
