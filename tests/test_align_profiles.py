"""Scientific settings, stage reuse and case-wise calibration ranking."""

import csv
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
    profiles = align_settings._grid(axes, preset="macse")
    assert len(profiles) == 8
    assert profiles["profile-01"] == align_settings._read_settings(None, preset="macse")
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
        trial = execute(name, profile, cache)
        assert sum(r.get("source_seconds", r["seconds"]) for r in trial.values()) == 3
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
        ["align-cds.backbone-min-taxa=1"],
        ["align-cds.backbone-min-sites=0"],
        ["align-cds.fallback-max-refine-iter=-2"],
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
    assert align_settings._read_settings(path)["align-pre"]["trim-method"] == "macse"
    assert align_settings._read_settings(path)["align-cds"]["engine"] == "macse"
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


def test_default_panel_tunes_hybrid_with_reviewed_pretrim():
    parser = get_parser_align_calibrate()
    flags = ["--prepared", "prepared", "-o", "trial"]
    profiles, metadata = align_calibrate._load_settings(parser.parse_args(flags))
    hybrid = align_settings._read_settings(None)
    assert metadata["preset"] == "hybrid" and len(metadata["vary"]) == 3
    assert len(profiles) == 12
    assert profiles["profile-01"] == hybrid
    assert all(
        p["align-pre"]["trim-method"] == "homolog-blocks"
        and p["align-pre"]["fragment-policy"] == "reviewed"
        and p["align-cds"]["engine"] == "hybrid"
        for p in profiles.values()
    )
    legacy, metadata = align_calibrate._load_settings(
        parser.parse_args([*flags, "--mem-lengths", "6", "5"])
    )
    assert metadata == {"preset": "macse"}
    assert legacy["mem-6"] == align_settings._read_settings(None, preset="macse")
    assert legacy["mem-5"]["align-pre"]["mem-length"] == 5
    grid, _ = align_calibrate._load_settings(
        parser.parse_args(
            [*flags, "--vary", "align-pre.trim-method=homolog-blocks,macse"]
        )
    )
    assert grid["profile-01"] == hybrid
    assert grid["profile-02"]["align-pre"]["fragment-policy"] == "original"
    assert grid["profile-02"]["align-cds"]["engine"] == "hybrid"


def test_calibration_artifacts_point_to_replayable_profile(tmp_path):
    profiles = tmp_path / "settings"
    profiles.mkdir()
    calibration = tmp_path / "calibration.json"
    calibration.write_text('{"reference_setting":"hybrid","settings":{}}')
    recommendation = tmp_path / "recommendation.json"
    recommendation.write_text('{"preferred_profile":"settings/joint-macse.json"}')
    with pytest.raises(TwigError, match="preferred_profile in .*recommendation.json"):
        align_settings._read_settings(calibration)
    with pytest.raises(TwigError, match="--settings .*settings/joint-macse.json"):
        align_settings._read_settings(recommendation)
    with pytest.raises(TwigError, match="is a directory.*one profile JSON"):
        align_settings._read_settings(profiles)
    recommendation.write_text('{"preferred_profile":null}')
    with pytest.raises(TwigError, match="recommends no profile"):
        align_settings._read_settings(recommendation)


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


def test_best_tested_for_each_engine_uses_common_scores_and_preserves_ties():
    profiles = align_settings._grid(
        [
            "align-cds.engine=hybrid,macse",
            "align-post.trimal-algorithm=automated1,gappyout",
        ]
    )
    rows = [
        dict(
            setting=name,
            orthogroup="OG1",
            coverage="eligible",
            stage_status="completed",
            shared_codons=codons,
            taxon_codon_occupancy=0.9,
            estimated_serial_seconds=seconds,
        )
        for name, codons, seconds in zip(profiles, (90, 100, 80, 80), (4, 4, 15, 16))
    ]
    report = align_calibrate._recommend(rows, profiles, 0.5, preset="hybrid")
    assert (
        report["by_engine"]["hybrid"]["preferred_profile"] == "settings/profile-02.json"
    )
    macse = report["by_engine"]["macse"]
    assert macse["mean_utility"] == 0.85
    assert macse["tied_best"] == ["profile-03", "profile-04"]
    assert macse["estimated_serial_seconds"] == 15
    for r in rows[2:]:
        r["coverage"] = "below_min_taxa"
    assert (
        align_calibrate._recommend(rows, profiles, 0.5)["by_engine"]["macse"][
            "preferred_profile"
        ]
        is None
    )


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
    (tmp_path / "prepare.json").write_text("{}")
    args.output.mkdir()
    calibration = args.output / "calibration.json"
    calibration.write_text("{}")
    with pytest.raises(TwigError, match="calibration directory.*new directory with -o"):
        align.run_align(args)
    assert not (args.output / ".align.lock").exists()
    calibration.unlink()
    args.output.rmdir()
    mafft = tmp_path / "mafft"
    mafft.write_text("test binary")
    monkeypatch.setattr(align.shutil, "which", lambda _: str(mafft))
    align.run_align(args)
    defaults = align_settings._read_settings(None)
    signature = json.loads((args.output / "run.json").read_text())["signature"]
    assert signature["settings"] == defaults
    args.resume = True
    args.settings = tmp_path / "profile.json"
    profile = {"schema_version": 1, "stages": defaults}
    args.settings.write_text(json.dumps(profile))
    align.run_align(args)
    defaults["align-pre"]["min-homology-coverage"] = 4
    args.settings.write_text(json.dumps(profile))
    with pytest.raises(TwigError, match="different inputs, settings or executables"):
        align.run_align(args)


def test_calibration_keeps_nested_logs_with_the_trial(tmp_path, monkeypatch, capsys):
    import sys

    from loguru import logger

    from twig.utils import set_log_level

    def stage(*args, **kwargs):
        set_log_level("INFO")
        logger.info("per-family diagnostic")
        print("nested output")
        print("nested warning", file=sys.stderr)
        return {"align-pre": {"status": "rejected"}}

    monkeypatch.setattr(align_calibrate, "_align_steps", stage)
    result = align_calibrate._trial(
        tmp_path,
        "OG1",
        tmp_path / "input.fa",
        None,
        "hybrid",
        align_settings._read_settings(None),
        [],
        {},
    )
    logger.info("outer CLI restored")
    outer = capsys.readouterr()
    log = (tmp_path / "OG1/hybrid/stages.log").read_text()
    assert all(
        text in log
        for text in ["per-family diagnostic", "nested output", "nested warning"]
    )
    assert "outer CLI restored" in outer.err
    assert "nested" not in outer.out + outer.err
    assert result["stages"]["align-pre"]["status"] == "rejected"


def test_usage_counts_distinct_routes_and_reused_receipts(tmp_path):
    profile = align_settings._resolve({}, preset="hybrid")
    stages = {stage: {"status": "completed"} for stage in profile}
    profiles = {"post-a": profile, "post-b": profile}
    results = []
    for family, route in [
        (
            "OG1",
            {
                "fallback": "too_few_independent_backbone_copies",
                "backbone_taxon_check": True,
                "backbone_site_check": False,
            },
        ),
        (
            "OG2",
            {
                "fallback": None,
                "backbone_taxon_check": True,
                "backbone_site_check": True,
            },
        ),
        ("OG3", None),
    ]:
        for name in profiles:
            dest = tmp_path / family / name
            dest.mkdir(parents=True)
            if route is not None:
                if name == "post-a":
                    (dest / "aligned.nt.fa").touch()
                    (dest / "aligned.nt.fa.engine.json").write_text(json.dumps(route))
                else:
                    (dest / "aligned.nt.fa").symlink_to("../post-a/aligned.nt.fa")
            results.append({"orthogroup": family, "setting": name, "stages": stages})
    align_calibrate._write_usage(tmp_path, results, profiles)
    with (tmp_path / "setting-usage.tsv").open() as stream:
        rows = {
            (r["profile"], r["setting"]): tuple(
                int(r[k]) for k in ("exercised", "inactive", "unassessed")
            )
            for r in csv.DictReader(stream, delimiter="\t")
        }
    for name in profiles:
        assert rows[name, "align-cds.backbone-min-sites"] == (1, 1, 1)
        assert rows[name, "align-cds.fallback-max-refine-iter"] == (1, 1, 1)
        assert rows[name, "align-cds.backbone-min-taxa"] == (2, 0, 1)
        assert rows[name, "align-post.trimal-algorithm"] == (3, 0, 0)
        assert rows[name, "align-cds.max-refine-iter"] == (0, 3, 0)
    assert all(sum(counts) == 3 for counts in rows.values())
