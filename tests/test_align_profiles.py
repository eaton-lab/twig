"""Scientific settings, stage reuse and case-wise calibration ranking."""

import json

import pytest

from twig.cli.subcommands import get_parser_align_calibrate
from twig.seqlab import align_calibrate, align_settings, family_workflow
from twig.utils import TwigError


def test_grid_replay_stage_flags_and_cache(tmp_path, monkeypatch):
    axes = [
        "align-pre.mem-length=6,5",
        "align-cds.max-refine-iter=-1,10",
        "align-post.trimal-algorithm=automated1,gappyout",
    ]
    profiles = align_settings._grid(axes)
    assert len(profiles) == 8
    assert profiles["profile-01"] == align_settings._read_settings(None)
    calls = []

    def stage(operation, factory, options, expected, prefix):
        args = factory().parse_args(list(map(str, options)))
        name = operation.__name__
        if name.endswith("align_pre"):
            assert args.isoform_parent_map == tmp_path / "parents.tsv"
            output = str(args.mem_length)
        elif name.endswith("align_cds"):
            output = args.input.read_text() + f"/{args.max_refine_iter}"
        else:
            assert args.min_taxa_map == tmp_path / "coverage.tsv"
            output = args.input.read_text() + "/" + args.trimal_algorithm
        calls.append(name)
        expected.write_text(output)
        return {"status": "completed", "seconds": 1}

    monkeypatch.setattr(family_workflow, "_run_stage", stage)

    def execute(name, settings, cache):
        dest = tmp_path / name
        dest.mkdir()
        return family_workflow._align_steps(
            tmp_path / "cds",
            tmp_path / "parents.tsv",
            dest / "pre",
            dest / "msa",
            dest / "filtered",
            {},
            [
                "--min-taxa-map",
                tmp_path / "coverage.tsv",
                "--samples",
                tmp_path / "samples.tsv",
            ],
            settings=settings,
            cache=cache,
        )

    cache = {}
    for name, profile in profiles.items():
        execute(name, profile, cache)
    assert [
        calls.count("run_" + stage)
        for stage in ("align_pre", "align_cds", "align_post")
    ] == [2, 4, 8]
    path = tmp_path / "saved.json"
    path.write_text(json.dumps({"schema_version": 1, "stages": profiles["profile-08"]}))
    stages = execute("replay", align_settings._read_settings(path), None)
    assert all("reused_from" not in receipt for receipt in stages.values())
    for name in ("profile-08", "replay"):
        assert (tmp_path / name / "filtered.nt.fa").read_text() == "5/10/gappyout"


@pytest.mark.parametrize(
    "axes",
    [
        ["align-post.unknown=1"],
        ["align-pre.mem-length=0"],
        ["align-post.edge-min-coverage=NaN"],
        ["align-cds.max-refine-iter=-2"],
        ["align-post.skip-trimal=maybe"],
        ["align-pre.mem-length=5,05"],
        ["align-pre.mem-length=5", "align-pre.mem-length=6"],
        ["align-cds.backbone=sequences.fa"],
    ],
)
def test_invalid_grid(axes):
    with pytest.raises(TwigError):
        align_settings._grid(axes)


def test_typed_partial_settings_and_cli_exclusivity(tmp_path):
    path = tmp_path / "settings"
    path.write_text('{"schema_version":1,"stages":{"align-post":{"skip-trimal":true}}}')
    assert (
        align_settings._argv(align_settings._read_settings(path)["align-post"]).count(
            "--skip-trimal"
        )
        == 1
    )
    for text in (
        '{"schema_version":2,"stages":{}}',
        '{"schema_version":1,"stages":{}, "stages":{}}',
        '{"schema_version":1,"stages":{"align-cds":{"max-refine-iter":true}}}',
    ):
        path.write_text(text)
        with pytest.raises(TwigError):
            align_settings._read_settings(path)
    with pytest.raises(SystemExit):
        get_parser_align_calibrate().parse_args(
            "--prepared x -o y --mem-lengths 6 --vary align-pre.mem-length=5".split()
        )


def test_recommendation_tradeoffs_and_failures():
    # A second copy from one taxon cannot inflate either measure.
    seqs = {"A__1": "AAA---", "A__2": "AAA---", "B__1": "AAA---", "C__1": "NNNTTT"}
    assert align_calibrate._codon_support(seqs, set("ABCD")) == (1, 3 / 8)
    profiles = {
        "alternate": {},
        "baseline": align_settings._resolve({}),
        "broken": {},
        "lost": {},
    }
    rows = [
        dict(
            setting=n,
            orthogroup=g,
            stage_status="completed",
            coverage="eligible",
            shared_codons=20 if n == "alternate" else 10,
            taxon_codon_occupancy=0.4 if n == "alternate" else 0.9,
        )
        for n in profiles
        for g in ("OG1", "OG2")
    ]
    rows[4].update(stage_status="failed", coverage="unavailable")
    rows[6].update(stage_status="rejected", coverage="unavailable")
    for weight, first in [(0, "baseline"), (1, "alternate")]:
        result = align_calibrate._recommend(rows, profiles, weight)
        assert result["tied_best"] == [first]
        assert result["ranking"][-1]["setting"] == "broken"
    for row in rows:
        row["coverage"] = "below_min_taxa"
    assert align_calibrate._recommend(rows, profiles, 0.5)["preferred_profile"] is None


def test_resume_requires_same_effective_settings(tmp_path, monkeypatch):
    from argparse import Namespace
    from twig.seqlab import align

    args = Namespace(
        prepared=tmp_path,
        output=tmp_path / "run",
        groups=None,
        settings=None,
        workers=1,
        timeout=None,
        resume=False,
    )
    monkeypatch.setattr(
        align, "_load_panel", lambda *_a, **_kw: ({}, {"min_taxa": 6}, [], "pin")
    )
    align.run_align(args)
    args.resume = True
    args.settings = tmp_path / "profile.json"
    args.settings.write_text(
        json.dumps({"schema_version": 1, "stages": {"align-pre": {"mem-length": 6}}})
    )
    align.run_align(args)
    args.settings.write_text(
        json.dumps({"schema_version": 1, "stages": {"align-pre": {"mem-length": 5}}})
    )
    with pytest.raises(TwigError, match="different inputs, settings or executables"):
        align.run_align(args)
