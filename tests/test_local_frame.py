"""Regression tests for opt-in codon placement on a fixed backbone."""

import random

import pytest

from twig.locus.annotation import _translate
from twig.seqlab.align_settings import _grid, _resolve
from twig.seqlab.local_frame import _local_plan, _merge_paths, _pair, _support
from twig.utils import TwigError

DNA = "".join(
    random.Random(168).choices(
        "AGC GCT TGT GAG AAC TTT GGT GTC CTA CAA CCT".split(), k=140
    )
)
AA = _translate(DNA)


def _path(s):
    return _pair(AA, s, [_translate(s[i:]) for i in range(3)])


def test_recovery():
    for s in (DNA, DNA[24:120], DNA[:99] + DNA[150:], DNA[:99] + "TGG" * 5 + DNA[99:]):
        path = _path(s)
        assert _support(path, AA)["partial_codons"] == 0
        assert "".join(c for i, c in path) == s
    for k in (1, 2):
        path = _path(DNA[:121] + DNA[121 + k :])
        assert _support(path, AA)["partial_codons"] == 1


def test_fragment_and_compensating_indel_routing():
    rows = {
        "b": DNA,
        "full": DNA,
        "short": DNA[30:150],
        "hidden": DNA[:120] + DNA[121:180] + "A" + DNA[180:],
    }
    for method in ("local-frame", "guarded", "independent"):
        plan = {n: dict(route="addfragments" if n == "short" else "add") for n in rows}
        paths = _local_plan({"b": AA}, rows, plan, method)
        assert plan["hidden"]["local_frame"]["partial_codons"] >= 2
        if method == "independent":
            assert len(paths) == 3
            out = _merge_paths({"b": DNA}, paths)
            assert all(
                out[n].replace("!", "").replace("-", "") == v for n, v in rows.items()
            )
        else:
            assert plan["full"]["route"] == "add"
            assert plan["hidden"]["route"] == "macse"
            assert plan["short"]["route"] == (
                "macse" if method == "guarded" else "addfragments"
            )


def test_independent_paths():
    base = {"x": "ATG---GCC", "y": "ATGGCT---"}
    paths = {
        "a": ("x", [(0, "ATG"), (None, "A!!"), (1, "GCC")]),
        "b": ("x", [(0, "ATG"), (None, "CCC"), (1, "GCC")]),
        "c": ("x", [(0, "ATG"), (None, "CCC"), (1, "GCC")]),
    }
    out = _merge_paths(base, paths)
    assert out["x"] == "ATG---------GCC"
    assert out["y"] == "ATGGCT---------"
    assert out["a"] == "ATG---A!!---GCC"
    assert out["b"] == out["c"] == "ATG------CCCGCC"
    assert out == _merge_paths(base, dict(reversed(list(paths.items()))))
    with pytest.raises(TwigError):
        _merge_paths(base, {"a": ("x", [(1, "GCC"), (0, "ATG")])})


def test_weak_anchor_and_profiles():
    opts = _grid(["align-cds.enrichment-method=macse,local-frame,guarded,independent"])
    assert opts["profile-01"] == _resolve({}, preset="hybrid")
    assert len(opts) == 4
    plan = {"b": {}, "short": dict(route="addfragments")}
    assert not _local_plan(
        {"b": AA}, {"b": DNA, "short": "GCT" * 50}, plan, "independent"
    )
    assert plan["short"]["route"] == "macse"
