"""Scientific settings, stage reuse and case-wise calibration ranking."""

import csv
import json

import pytest

from twig.cli.main import main
from twig.cli.subcommands import get_parser_align_calibrate
from twig.seqlab import align_calibrate, align_settings, family_workflow
from twig.utils import TwigError


def test_align_controller_does_not_import_stage_backends():
    import subprocess
    import sys

    subprocess.run(
        [
            sys.executable,
            "-c",
            """
import sys
from twig.seqlab.align import run_align

assert callable(run_align)
for module in ("numpy", "align_pre", "align_cds", "align_post", "shared_core"):
    name = module if module == "numpy" else f"twig.seqlab.{module}"
    assert name not in sys.modules, name
""",
        ],
        check=True,
    )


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
            assert args.min_samples_map == tmp_path / "coverage.tsv"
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
                "--min-samples-map",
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
        ["align-cds.backbone-min-samples=1"],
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
    assert len(profiles) == 20
    assert [align_calibrate._filter(v) for v in profiles.values()] == [
        "trimal"
    ] * 12 + ["adaptive"] * 4 + ["local"] * 4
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
    with pytest.raises(TwigError, match="recommended profile, pass --settings"):
        align_settings._read_settings(calibration)
    with pytest.raises(TwigError, match="first-ranked profile, pass --settings"):
        align_settings._read_settings(recommendation)
    with pytest.raises(TwigError, match="is a directory.*individual profile JSON"):
        align_settings._read_settings(profiles)
    recommendation.write_text('{"preferred_profile":null}')
    with pytest.raises(TwigError, match="recommends no profile"):
        align_settings._read_settings(recommendation)


def test_recommendation_tradeoffs_and_failures():
    # A second copy from one assembly cannot inflate either measure.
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
            assembly_codon_occupancy=0.4 if n == "alternate" else 0.9,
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
        row["coverage"] = "below_min_samples"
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
            assembly_codon_occupancy=0.9,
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
        r["coverage"] = "below_min_samples"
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
        align, "_load_panel", lambda *_a, **_kw: ({}, {"min_samples": 6}, [], "pin")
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
    args._command = ["twig", "align", "-o", str(args.output)]
    align.run_align(args)
    initial = (args.output / "run.json").read_bytes()
    original_attempt = json.loads((args.output / "align.json").read_text())
    assert original_attempt["command"] == args._command
    assert original_attempt["status"] == "completed"
    assert original_attempt["elapsed_seconds"] >= 0
    defaults = align_settings._read_settings(None)
    signature = json.loads((args.output / "run.json").read_text())["signature"]
    assert signature["settings"] == defaults
    args.resume = True
    args.settings = tmp_path / "profile.json"
    profile = {"schema_version": 1, "stages": defaults}
    args.settings.write_text(json.dumps(profile))
    args._command = [*args._command, "--resume"]
    align.run_align(args)
    assert (args.output / "run.json").read_bytes() == initial
    resumed = json.loads((args.output / "align.json").read_text())
    assert resumed["command"] == args._command
    assert resumed["attempt_id"] != original_attempt["attempt_id"]
    saved = args.output / "invocations" / (original_attempt["attempt_id"] + ".json")
    assert json.loads(saved.read_text()) == original_attempt
    defaults["align-pre"]["min-homology-coverage"] = 4
    args.settings.write_text(json.dumps(profile))
    with pytest.raises(TwigError, match="different inputs, settings or executables"):
        align.run_align(args)


def test_align_uses_existing_ids_for_ranges_and_prepared_batches(tmp_path, monkeypatch):
    from twig.cli.subcommands import get_parser_align
    from twig.seqlab import align
    from twig.utils.provenance_schema import digest_file

    root = tmp_path / "prepare"
    selection = root / "orthogroups" / "selection" / "eligible.tsv"
    selection.parent.mkdir(parents=True)
    header = "orthogroup\tbatch\tmembers\tmax_cds_bases\tsha256\n"
    entries = [
        ("OG0000000", 0),
        ("OG0000002", 1),
        ("OG100", 0),
        ("OG101", 1),
        ("Custom", 0),
    ]
    with selection.open("w") as stream:
        stream.write(header)
        for group, batch in entries:
            cds = selection.parent.parent / group / "input.cds.fa"
            cds.parent.mkdir()
            cds.write_text(">A__one\nATGTAA\n")
            stream.write(f"{group}\t{batch}\t1\t6\t{digest_file(cds)}\n")
    (root / "prepare.json").write_text(
        json.dumps(
            {
                "orthogroups": {
                    "selection": {
                        "min_samples": 1,
                        "eligible_sha256": digest_file(selection),
                    }
                }
            }
        )
    )
    mafft = tmp_path / "mafft"
    mafft.write_text("fixture executable")
    monkeypatch.setattr(align.shutil, "which", lambda _: str(mafft))
    results = []

    def record_panel(panel, *args):
        results.append(tuple(panel))
        return []

    monkeypatch.setattr(align, "_run_panel", record_panel)

    def run(name, *options):
        out = tmp_path / name
        args = get_parser_align().parse_args(
            ["-i", str(root), "-o", str(out), *options]
        )
        align.run_align(args)
        return json.loads((out / "run.json").read_text())["signature"]["groups"]

    assert run("range", "--group-range", "0:100") == ["OG0000000", "OG0000002", "OG100"]
    assert run("batch", "--batch", "0") == ["Custom", "OG0000000", "OG100"]
    assert run("ids", "--groups", "Custom") == ["Custom"]
    assert results == [
        ("OG0000000", "OG0000002", "OG100"),
        ("OG0000000", "OG100", "Custom"),
        ("Custom",),
    ]
    for name, options, error in [
        ("bad-range", ("--group-range", "100:1"), "start must not exceed"),
        ("empty-range", ("--group-range", "3:99"), "No eligible groups"),
        ("bad-batch", ("--batch", "2"), "No eligible groups match batch 2"),
    ]:
        with pytest.raises(TwigError, match=error):
            run(name, *options)
        assert not (tmp_path / name).exists()


def test_alignment_fingerprint_tracks_stages_and_shared_parser_scope(tmp_path):
    from twig.seqlab.alignment_provenance import _alignment_code

    source = tmp_path / "twig"
    for name in ("cli", "seqlab", "locus"):
        (source / name).mkdir(parents=True)
        (source / name / "__init__.py").touch()
    parser = source / "cli/subcommands.py"
    code = (
        "def get_parser_align_pre(): return 3\n"
        "def get_parser_align_cds(): return 2\n"
        "def get_parser_align_post(): return 1\n"
        "def get_parser_unrelated(): return 1\n"
    )
    parser.write_text(code)
    worker = source / "seqlab/align_pre.py"
    worker.write_text("from twig.cli.subcommands import get_parser_align_pre\n")
    unrelated = source / "locus/unrelated.py"
    unrelated.write_text("version = 1\n")
    original = _alignment_code(source)

    unrelated.write_text("version = 2\n")
    parser.write_text(
        code.replace(
            "get_parser_unrelated(): return 1", "get_parser_unrelated(): return 2"
        )
    )
    assert _alignment_code(source) == original
    parser.write_text(
        code.replace(
            "get_parser_align_pre(): return 3", "get_parser_align_pre(): return 4"
        )
    )
    assert (
        _alignment_code(source)["cli/subcommands.py"] != original["cli/subcommands.py"]
    )
    worker.write_text("from twig.locus import unrelated\n")
    assert "locus/unrelated.py" in _alignment_code(source)


def test_legacy_alignment_resume_keeps_original_checkpoint_signature(tmp_path):
    from twig.seqlab.alignment_provenance import (
        _alignment_code,
        _resume_signature,
    )
    from twig.utils.provenance_schema import digest_file

    source = tmp_path / "twig"
    (source / "seqlab").mkdir(parents=True)
    worker = source / "seqlab/align_pre.py"
    worker.write_text("value = 1\n")
    saved = {
        "settings": {"min_sites": 25},
        "code_and_tools": {
            "seqlab/align_pre.py": digest_file(worker),
            "binary:mafft": "bin",
        },
    }
    current = {
        "settings": saved["settings"],
        "code_and_tools": {"binary:mafft": "bin"},
        "alignment_code": _alignment_code(source),
    }
    proof = tmp_path / ".align-code.json"
    with pytest.raises(TwigError, match="--resume-source"):
        _resume_signature(tmp_path, saved, current, None)
    assert _resume_signature(tmp_path, saved, current, source) == saved
    assert proof.is_file()
    assert _resume_signature(tmp_path, saved, current, None) == saved
    with pytest.raises(TwigError, match="different inputs, settings or executables"):
        _resume_signature(
            tmp_path,
            saved,
            {**current, "code_and_tools": {"binary:mafft": "different"}},
            None,
        )
    worker.write_text("value = 2\n")
    changed = {**current, "alignment_code": _alignment_code(source)}
    with pytest.raises(TwigError, match="Alignment code differs"):
        _resume_signature(tmp_path, saved, changed, None)
    proof.unlink()
    with pytest.raises(TwigError, match="does not match.*pinned Python files"):
        _resume_signature(tmp_path, saved, changed, source)


@pytest.fixture
def saved_calibration(tmp_path):
    from twig.seqlab.orthogroup_cds import _sha256

    root = tmp_path / "calibration"
    (root / "settings").mkdir(parents=True)
    profiles = align_settings._grid(
        ["align-cds.backbone-min-sites=25,40"], preset="hybrid"
    )
    for name, profile in profiles.items():
        (root / "settings" / f"{name}.json").write_text(
            json.dumps({"schema_version": 1, "stages": profile})
        )
    (root / "calibration.json").write_text(json.dumps({"settings": profiles}))
    table = root / "comparison.tsv"
    table.write_text("frozen comparison\n")
    (root / "recommendation.json").write_text(
        json.dumps(
            {
                "preferred_profile": "settings/profile-02.json",
                "comparison_sha256": _sha256(table),
            }
        )
    )
    return root, profiles["profile-02"]


def test_align_records_calibration_winner(
    saved_calibration, tmp_path, monkeypatch, capsys
):
    from twig.seqlab import align
    from twig.seqlab.orthogroup_cds import _sha256

    calibration, settings = saved_calibration
    (tmp_path / "prepare.json").write_text("{}")
    mafft = tmp_path / "mafft"
    mafft.write_text("test binary")
    monkeypatch.setattr(align.shutil, "which", lambda _: str(mafft))
    monkeypatch.setattr(
        align, "_load_panel", lambda *_a, **_kw: ({}, {"min_samples": 6}, [], "pin")
    )
    output = tmp_path / "aligned"
    command = f"align -i {tmp_path} -o {output} --settings"
    assert main(f"{command} {calibration}") == 0
    captured = capsys.readouterr()
    assert " | INFO | Starting family alignment" in captured.err
    assert "Using recommended calibration profile" in captured.err
    profile_path = calibration / "settings" / "profile-02.json"
    receipt = json.loads((output / "run.json").read_text())
    assert receipt["signature"]["settings"] == settings
    assert receipt["calibration_profile"]["profile"] == str(profile_path)
    assert receipt["calibration_profile"]["profile_sha256"] == _sha256(profile_path)
    assert main(f"{command} {profile_path} --resume") == 0
    resumed = json.loads((output / "run.json").read_text())
    assert resumed["calibration_profile"] == receipt["calibration_profile"]


@pytest.mark.parametrize(
    "case,expected",
    [
        ("missing_recommendation", "Cannot read calibration recommendation"),
        ("no_winner", "recommends no profile"),
        ("escape", "must name a JSON file in settings/"),
        ("missing_profile", "Cannot find recommended profile"),
        ("modified_profile", "differs from the saved calibration settings"),
        ("modified_comparison", "checksum differs"),
    ],
)
def test_invalid_calibration_winner(saved_calibration, case, expected):
    calibration, _ = saved_calibration
    recommendation = calibration / "recommendation.json"
    profile = calibration / "settings" / "profile-02.json"
    if case == "missing_recommendation":
        recommendation.unlink()
    elif case in {"no_winner", "escape"}:
        ranking = json.loads(recommendation.read_text())
        ranking["preferred_profile"] = (
            None if case == "no_winner" else "../profile.json"
        )
        recommendation.write_text(json.dumps(ranking))
    elif case == "missing_profile":
        profile.unlink()
    elif case == "modified_profile":
        settings = json.loads(profile.read_text())
        settings["stages"]["align-cds"]["backbone-min-sites"] = 45
        profile.write_text(json.dumps(settings))
    elif case == "modified_comparison":
        (calibration / "comparison.tsv").write_text("changed")
    with pytest.raises(TwigError, match=expected):
        align_settings._calibration_profile(calibration)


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


@pytest.mark.parametrize(
    "outcome,expected_status,exit_code",
    [
        ("rejected", "completed", 0),
        ("failed", "failed", 1),
        ("interrupt", "interrupted", 1),
    ],
)
def test_calibration_console_and_run_receipt(
    tmp_path, monkeypatch, capsys, outcome, expected_status, exit_code
):
    prepared = tmp_path / "prepared"
    output = tmp_path / "calibration"
    source = tmp_path / "input.fa"
    source.write_text(">A__p\nATGATG\n")
    receipt_path = output / "calibration.json"
    monkeypatch.setattr(
        align_calibrate,
        "_load_panel",
        lambda args: ({"OG1": (source, None)}, {"min_samples": 1}, [], "eligible-pin"),
    )

    def trial(*args, **kwargs):
        running = json.loads(receipt_path.read_text())
        assert running["status"] == "running"
        assert running["elapsed_seconds"] is None
        if outcome == "interrupt":
            raise KeyboardInterrupt
        return {"align-pre": {"status": outcome}}

    monkeypatch.setattr(align_calibrate, "_align_steps", trial)
    invocation = (
        f"align-calibrate -i {prepared} -o {output} "
        "--sample-size 2 --vary align-cds.backbone-min-sites=25"
    )
    assert main(invocation) == exit_code
    captured = capsys.readouterr()
    assert " | INFO | Starting alignment calibration" in captured.err
    assert " | WARNING | Requested 2 families" in captured.err
    assert "Calibration grid (families × profiles): 1 × 1. Trials: 1." in captured.err
    assert f"Calibration {expected_status} in " in captured.err
    saved = receipt_path.read_bytes()
    receipt = json.loads(saved)
    assert receipt["command"] == ["twig", *invocation.split()]
    assert receipt["started_at"].endswith("+00:00")
    assert receipt["finished_at"] >= receipt["started_at"]
    assert receipt["elapsed_seconds"] >= 0
    assert receipt["status"] == expected_status and receipt["trials_planned"] == 1
    if outcome == "interrupt":
        assert receipt["trials_recorded"] == 0
        return
    assert "Trials recorded: 1/1" in captured.err
    assert receipt["trials_recorded"] == 1
    assert receipt["trial_outcomes"] == {outcome: 1}
    assert (output / "recommendation.json").is_file()
    if outcome == "rejected":
        assert main(f"align-calibrate --rank-only {output}") == 0
        rank = capsys.readouterr()
        assert json.loads(rank.out)["preferred_profile"] is None
        assert " | INFO | Ranking saved calibration" in rank.err
        assert receipt_path.read_bytes() == saved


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
                "backbone_assembly_check": True,
                "backbone_site_check": False,
            },
        ),
        (
            "OG2",
            {
                "fallback": None,
                "backbone_assembly_check": True,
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
        assert rows[name, "align-cds.backbone-min-samples"] == (2, 0, 1)
        assert rows[name, "align-post.trimal-algorithm"] == (3, 0, 0)
        assert rows[name, "align-cds.max-refine-iter"] == (0, 3, 0)
    assert all(sum(counts) == 3 for counts in rows.values())


def test_inactive_grid_axes_are_collapsed():
    grid = align_settings._grid(
        [
            "align-post.trimal-algorithm=automated1,strict",
            "align-post.local-post=true,false",
        ]
    )
    assert len(grid) == 3
    with pytest.raises(TwigError):
        align_settings._grid(
            ["align-post.adaptive-post=true", "align-post.skip-trimal=true"]
        )
