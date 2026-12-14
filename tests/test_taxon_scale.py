"""Validate the paired sampling design, exports and alignment summaries."""

import json
from collections import Counter

import pytest

from benchmarks.transfer.taxon_scale import SIZES, _case, _layout, _prune, _tips
from twig.seqlab.align import _name_products
from twig.seqlab.informativeness import _information


@pytest.mark.parametrize("where", ["clade", "terminal", "multiple"])
def test_nested_branches(where):
    layout = _layout(where)
    previous = set()
    for size in SIZES:
        names = _tips(size)
        assert previous < names and len(names) == size + 2
        previous = names
        tree, labels = _prune(layout, names)
        assert len(labels) == 2 * len(names) - 3
        assert (
            tree.count("{Test}")
            == {"terminal": 1, "clade": size // 2 - 1, "multiple": size - 2}[where]
        )
        assert all((labels[n] == "Test") == (n in layout["test"]) for n in names)


def test_grid():
    cases = [_case(i) for i in range(400)]
    assert Counter(r["regime"] for r in cases) == dict(
        null=200, relaxed=100, positive=100
    )
    for regime, field in (("relaxed", "k"), ("positive", "omega")):
        counts = Counter(
            (x["length"], x["foreground"], x[field])
            for x in cases
            if x["regime"] == regime
        )
        assert len(counts) == 27 and min(counts.values()) >= 3


def test_shared_codons_require_calls_on_both_sides():
    info = _information(
        {"A": "AAATTT", "B": "AAGNNN", "C": "GGT---", "D": "GGC" + "TAA"}, {"A", "B"}
    )
    assert info["shared_codons"] == info["replicated_codons"] == 1
    assert info["test_synonymous_columns"] == info["reference_synonymous_columns"] == 1
    assert info["reference_callable"] == 2 and info["test_callable"] == 3
    with pytest.raises(ValueError):
        _information({"A": "AAA"}, {"A"})


@pytest.mark.parametrize("mode", [None, "unchanged", "advisory", "unassessed"])
def test_named_alignment_handoff(tmp_path, mode):
    post = tmp_path / "filtered"
    local = tmp_path / "filtered.candidates/local"
    local.mkdir(parents=True)
    for ext in ("nt", "aa"):
        (tmp_path / f"filtered.{ext}.fa").write_text("primary")
        (local / f"filtered.{ext}.fa").write_text("alternative")
    review = {"status": mode}
    if mode == "advisory":
        review["preview"] = "local"
    (tmp_path / "filtered.adaptive.json").write_text(
        json.dumps({"local_homology": review})
    )
    _name_products(post, "selection-mask" if mode else None)
    for ext in ("nt", "aa"):
        assert (tmp_path / f"phylogeny.{ext}.fa").read_text() == "primary"
        dest = tmp_path / f"selection.{ext}.fa"
        if mode in (None, "unassessed"):
            assert not dest.exists()
        else:
            assert dest.read_text() == (
                "alternative" if mode == "advisory" else "primary"
            )


def test_resume_fit_keeps_simulated_and_estimated_k(tmp_path, monkeypatch):
    """Rejoin cached fits with truth without overwriting the simulated K."""
    from benchmarks.transfer import scale_fits as fits

    row = dict(
        k="0.5",
        fit="oracle",
        sha="abc",
        tree_sha="def",
        codons="5",
        tips="10",
        regime="relaxed",
    )
    labels = {"F00": "Test", "B00": "Reference"}
    monkeypatch.setattr(
        fits, "_validate_panel", lambda *args: (tmp_path, "tree", labels, [row])
    )
    for method in ("busted", "relax"):
        folder = tmp_path / "fits" / "oracle" / method
        folder.mkdir(parents=True)
        result = folder / "result.json"
        attrs = {n: {"Nucleotide GTR": 0.25} for n in labels}
        result.write_text(json.dumps({"branch attributes": {"0": attrs}}))
        (folder / "receipt.json").write_text(
            json.dumps(
                dict(
                    sha="abc",
                    tree_sha="def",
                    path=result.name,
                    digest=fits._digest(result),
                    seconds=1,
                )
            )
        )
    monkeypatch.setattr(
        fits,
        "_validate",
        lambda data, method, *args, **kwargs: dict(
            k=0.42 if method == "relax" else None, p=0.03
        ),
    )
    fits._run(tmp_path, 0, 8, tmp_path)
    rows = list(fits._read(tmp_path / "hyphy.tsv"))
    assert [(r["method"], r["k"], r["fitted_k"]) for r in rows] == [
        ("busted", "0.5", ""),
        ("relax", "0.5", "0.42"),
    ]
