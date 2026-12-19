"""Validate the paired sampling design, exports and alignment summaries."""

import json
from collections import Counter

import pytest

from benchmarks.transfer.assembly_scale import SIZES, _case, _layout, _prune, _tips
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


@pytest.mark.parametrize("method", ["busted", "relax"])
def test_preserve_zero_length_branch_and_check_result(tmp_path, monkeypatch, method):
    """Require the original branch even when the GTR estimate is zero."""
    from benchmarks.transfer import scale_fits as fits
    from types import SimpleNamespace

    labels = {
        "FG": "Test",
        "BG": "Reference",
        "RN8X15": "Reference",
        "R08": "Reference",
        "R12": "Reference",
    }
    row = dict(fit="phylogeny", sha="a", tree_sha="b", codons="5", tips="4")
    calls = []

    def fake_engine(cmd, cwd, stdout, **kwargs):
        calls.append(cmd)
        assert cmd[cmd.index("--kill-zero-lengths") + 1] == "No"
        if method == "relax" and len(calls) == 1:
            stdout.write("RecoverAncestralSequences")
            return SimpleNamespace(returncode=1)
        reference = "background" if method == "busted" else "reference"
        tested = {"FG": "test", "BG": reference, "R08": reference, "R12": reference}
        if not omit:
            tested["RN8X15"] = reference
        model = "Unconstrained model" if method == "busted" else "RELAX alternative"
        obj = {
            "runtime": "2.5.93",
            "input": {
                "number of sequences": 4,
                "number of sites": 5,
                "trees": {"0": "(FG,BG,(R08,R12)RN8X15)"},
            },
            "tested": {"0": tested},
            "test results": {
                "p-value": 0.87,
                "LRT": 0.01,
                "relaxation or intensification parameter": 1,
            },
            "fits": {
                model: {
                    "Rate Distributions": {"Test": {"0": {"omega": 1, "proportion": 1}}}
                }
            },
            "branch attributes": {
                "0": {
                    n: {"Nucleotide GTR": 0 if n == "RN8X15" else 0.25} for n in tested
                }
            },
        }
        (cwd / "result.json").write_text(json.dumps(obj))
        return SimpleNamespace(returncode=0)

    monkeypatch.setattr(fits.subprocess, "run", fake_engine)
    args = (
        tmp_path,
        row,
        "(FG,BG,(R08,R12)RN8X15);",
        labels,
        method,
        tmp_path / "bin/hyphy",
        tmp_path / "fallback.bf",
    )
    omit = True
    with pytest.raises(ValueError, match="Mismatched branch"):
        fits._fit(*args)
    assert not list(tmp_path.rglob("receipt.json"))
    omit = False
    assert fits._fit(*args)["reference_length"] == 0.75
    assert len(calls) == (2 if method == "busted" else 3)
