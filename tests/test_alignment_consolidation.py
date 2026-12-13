"""Check stage integrity, historical settings and family-local calibration reuse."""

from argparse import Namespace

import pytest

from twig.seqlab import alignment_provenance, alignment_products, family_workflow
from twig.seqlab.align_settings import _resolve
from twig.seqlab.calibration_reuse import _cached_operation, _reuse_scope
from twig.utils import TwigError


@pytest.mark.parametrize(
    "name", ["adaptive", "adaptive-evidence", "local-frame", "independent"]
)
def test_retired_methods_are_never_translated(name):
    with pytest.raises(TwigError, match="Retired enrichment"):
        _resolve({"align-cds": {"enrichment-method": name}}, preset="hybrid")


@pytest.mark.parametrize(
    "settings",
    [
        {"align-cds": {"max-refine-iter": 1}},
        {"align-cds": {"traceback-mb": 2}},
        {"align-pre": {"reuse-identical-cds": True}},
    ],
)
def test_invalid_grid_before_workers(settings):
    with pytest.raises(TwigError):
        _resolve(settings, preset="hybrid")


def test_standalone_post_validates_both_products_and_input(tmp_path, monkeypatch):
    monkeypatch.setattr(alignment_provenance, "_alignment_code", lambda root: {})
    args = Namespace(
        input=tmp_path / "raw.fa", out_prefix=tmp_path / "filtered", force=False
    )
    args.input.write_text("original")
    commit = alignment_products._start_stage(args, "post")
    nt, aa = tmp_path / "filtered.nt.fa", tmp_path / "filtered.aa.fa"
    nt.write_text("ATG")
    with pytest.raises(TwigError, match="Missing"):
        commit()
    aa.write_text("M")
    commit()
    assert alignment_products._start_stage(args, "post") is None
    for path in (aa, nt, args.input):
        before = path.read_bytes()
        path.unlink()
        if path != args.input:
            with pytest.raises(TwigError, match="unverified"):
                alignment_products._start_stage(args, "post")
        path.write_text("changed")
        with pytest.raises(TwigError, match="unverified"):
            alignment_products._start_stage(args, "post")
        path.write_bytes(before)
    args.force = True
    alignment_products._start_stage(args, "post")
    args.force = False
    with pytest.raises(TwigError, match="unverified"):
        alignment_products._start_stage(args, "post")


def test_reuse_order_failure_and_isolation(tmp_path):
    cache = {}
    calls = []

    def trial(profile, inputs, store, status="completed"):
        path = tmp_path / profile
        receipt = dict(seconds=1, status=status)

        def compute():
            calls.append(profile)
            path.write_text("AT!")
            return {"a": ["M"]}

        with _reuse_scope(store, profile, receipt):
            result = _cached_operation("test", inputs, compute, (path,))
            assert result["a"] == ["M"]
            result["a"].clear()
        assert path.read_text() == "AT!"
        return receipt

    trial("failed", {"a": 1, "b": 2}, cache, "failed")
    trial("ok", {"a": 1, "b": 2}, cache)
    assert (
        trial("same", {"a": 1, "b": 2}, cache)["reused_operations"][0]["source_profile"]
        == "ok"
    )
    trial("other", {"b": 2, "a": 1}, cache)
    trial("family2", {"a": 1, "b": 2}, {})
    assert calls == ["failed", "ok", "other", "family2"]


def test_equal_nt_reuses_post_only_with_same_filters(tmp_path, monkeypatch):
    calls = []

    def stage(operation, parser, options, expected, prefix):
        calls.append(operation.__name__)
        expected.write_text("ATG")
        if expected.name == "filtered.nt.fa":
            prefix.with_suffix(".aa.fa").write_text("M")
        return {"status": "completed", "seconds": 1}

    monkeypatch.setattr(family_workflow, "_run_stage", stage)
    cache = {}
    for i in range(3):
        out = tmp_path / str(i)
        out.mkdir()
        settings = _resolve(
            {
                "align-cds": {"backbone-min-sites": 25 + i},
                "align-post": {"min-pair-overlap": 10 + int(i == 2)},
            },
            preset="hybrid",
        )
        stages = family_workflow._align_steps(
            tmp_path / "input",
            None,
            out / "pre",
            out / "aligned",
            out / "filtered",
            {},
            [],
            settings=settings,
            cache=cache,
        )
        assert ("reused_from" in stages["align-post"]) == (i == 1)
        assert (out / "filtered.aa.fa").read_text() == "M"
    assert calls.count("run_align_post") == 2
