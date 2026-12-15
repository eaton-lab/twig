"""Tests of matched-copy gene tree and post-filter benchmarking."""

import json

import pytest
import toytree

from benchmarks.transfer.ml_score import _attachment
from benchmarks.transfer.ml_trial import _callable, _stages
from benchmarks.transfer.simulate import _digest
from benchmarks.transfer.trees import _splits


@pytest.mark.parametrize("focal", ["X", "(X,Y)"])
def test_attachment_locality(focal):
    truth = toytree.tree(f"(({focal},A),((B,C),(D,E)));")
    distant_change = toytree.tree(f"(({focal},A),((B,D),(C,E)));")
    misplaced = toytree.tree(f"(({focal},B),((A,C),(D,E)));")
    tips = set(truth.get_tip_labels())
    targets = tips & {"X", "Y"}
    expected = _splits(truth, tips)
    assert _attachment(expected, _splits(distant_change, tips), tips, targets) == 1
    assert _attachment(expected, _splits(misplaced, tips), tips, targets) == 0
    assert _attachment(expected, expected, tips, set()) is None


def test_attachment_checks_both_neighboring_subtrees():
    tips = set("ABCDEFX")
    expected = _splits(toytree.tree("(X,(A,B),((C,D),(E,F)));"), tips)
    changed = _splits(toytree.tree("((A,B),(X,(C,D)),(E,F));"), tips)
    assert _attachment(expected, changed, tips, {"X"}) == 0


def test_matched_rows_ignore_excluded_and_preserve_order(tmp_path):
    base = tmp_path / "twig-post" / "OG1"
    hist = base / "filtered.provenance" / "stamp"
    hist.mkdir(parents=True)
    final = base / "filtered.nt.fa"
    final.write_text(">b\nNNG\n>a\nACT\n")
    (base / "family.json").write_text(
        json.dumps(
            {
                "family": [
                    "OG1",
                    "completed",
                    "eligible",
                    3,
                    2,
                    "twig-post/OG1/filtered.nt.fa",
                    _digest(final),
                ]
            }
        )
    )
    records = []
    for stage in ("input", "edge_trim", "final_export"):
        file = hist / stage
        file.write_text(
            final.read_text()
            if stage == "final_export"
            else ">a\nACT\n>third\nACT\n>b\n!!G\n"
        )
        records.append(dict(path=stage, role=stage, sha256=_digest(file)))
    (hist / "manifest.json").write_text(json.dumps({"artifacts": records}))
    msas = _stages(tmp_path, "OG1")
    assert all(list(msa) == ["b", "a"] and _callable(msa) == 4 for msa in msas.values())
    (hist / "edge_trim").write_text("changed")
    with pytest.raises(ValueError, match="checksum"):
        _stages(tmp_path, "OG1")
