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
    for method in ("guarded", "independent-local"):
        plan = {n: dict(route="addfragments" if n == "short" else "add") for n in rows}
        paths = _local_plan({"b": AA}, rows, plan, method)
        assert plan["hidden"]["local_frame"]["partial_codons"] >= 2
        if method == "independent-local":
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
    opts = _grid(["align-cds.enrichment-method=macse,guarded,independent-local"])
    assert opts["profile-01"] == _resolve({}, preset="hybrid")
    assert len(opts) == 3
    plan = {"b": {}, "short": dict(route="addfragments")}
    assert not _local_plan(
        {"b": AA}, {"b": DNA, "short": "GCT" * 50}, plan, "independent-local"
    )
    assert plan["short"]["route"] == "macse"


def test_settings_and_usage():
    from twig.seqlab.align_calibrate import _setting_use
    from twig.seqlab.align_settings import _argv

    profile = _resolve(
        {
            "align-cds": {
                "engine": "hybrid",
                "enrichment-method": "independent-local",
                "traceback-mb": 64,
            }
        }
    )
    assert "--traceback-mb" in _argv(profile["align-cds"])
    assert "traceback-mb" not in _resolve({}, preset="hybrid")["align-cds"]
    for key in ("enrichment-method", "traceback-mb"):
        assert (
            _setting_use(
                "align-cds",
                key,
                profile,
                {"align-cds": {"status": "completed"}},
                {"seconds": {"local_frame": 1}, "placements": {"q": {"anchor": "b"}}},
            )
            == "exercised"
        )
    with pytest.raises(TwigError):
        _resolve({"align-cds": {"traceback-mb": 64}}, preset="hybrid")
    with pytest.raises(TwigError):
        _resolve(
            {
                "align-cds": {
                    "enrichment-method": "independent-local",
                    "traceback-mb": -1,
                }
            },
            preset="hybrid",
        )


def test_memory_guard(monkeypatch):
    from twig.seqlab import local_frame

    monkeypatch.setattr(local_frame, "_MAX_CELLS", 100)
    rows = {"b": DNA, "q": DNA}
    plan = {"b": {}, "q": {"route": "macse"}}
    assert _local_plan({"b": AA}, rows, plan, "independent-local") == {}
    assert plan["q"]["local_reason"] == "traceback_limit"
    assert "q" in _local_plan(
        {"b": AA}, rows, plan, "independent-local", traceback_mb=1
    )


def test_mixed_enrichment_and_replay(tmp_path, monkeypatch):
    import json

    from twig.cli.subcommands import get_parser_align_cds
    from twig.locus.annotation import _unique_fasta
    from twig.seqlab import align_cds, protein_alignment
    from twig.seqlab.align_cds import _write_fasta_records, run_align_cds

    # One unresolved copy must fall back to MACSE without making its
    # columns part of the independent anchor selection.
    src = tmp_path / "in.fa"
    dest = tmp_path / "out.fa"
    records = {f"{n}__gene": DNA for n in "ABC"}
    records["X__shift"] = DNA[:81] + DNA[82:]
    records["Y__no_seed"] = "N" * len(DNA)
    _write_fasta_records(list(records.items()), src)
    monkeypatch.setattr(align_cds, "BIN_MACSE", __file__)
    monkeypatch.setattr(protein_alignment, "_protein_msa", lambda seq, work: seq)

    def mock_enrich(args, backbone, *a, **kw):
        msa = dict(_unique_fasta(backbone))
        queries = dict(_unique_fasta(args.input))
        assert list(queries) == ["copy4"]
        _write_fasta_records(list((msa | queries).items()), args.outpath)

    monkeypatch.setattr(align_cds, "_align_to_backbone", mock_enrich)
    monkeypatch.setattr(protein_alignment, "capture_artifact", lambda *args: None)
    args = get_parser_align_cds().parse_args(
        [
            "-i",
            str(src),
            "-o",
            str(dest),
            "--engine",
            "hybrid",
            "--enrichment-method",
            "independent-local",
            "--traceback-mb",
            "64",
        ]
    )
    run_align_cds(args)
    data = dict(_unique_fasta(dest))
    assert list(data) == list(records)
    assert "!" in data["X__shift"]
    assert data["Y__no_seed"] == records["Y__no_seed"]
    info = json.loads((tmp_path / "out.fa.engine.json").read_text())
    assert info["placements"]["X__shift"]["placed_by"] == "independent"
    assert info["placements"]["Y__no_seed"]["placed_by"] == "macse"
    assert info["hybrid_settings"]["traceback-mb"] == 64
    args.traceback_mb = 0
    with pytest.raises(TwigError, match="Existing alignment"):
        run_align_cds(args)
