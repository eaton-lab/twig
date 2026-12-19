"""Exercise the public help entry point and presentation across terminal widths."""

import csv
import gzip
import re
import shlex
from argparse import _SubParsersAction
from collections import Counter, defaultdict
from pathlib import Path

import pytest

from twig.cli import subcommands
from twig.cli.help import WORKFLOW_COMMANDS, TwigHelpFormatter
from twig.cli.main import DISPATCH, main, setup_parsers
from twig.cli.names import public_name


def test_every_command_documents_its_options():
    root = setup_parsers()
    commands = root.add_subparsers()
    pages = [
        getattr(subcommands, "get_parser_" + name.replace("-", "_"))(commands)
        for name in DISPATCH
    ]
    for page in pages:
        assert page.formatter_class is TwigHelpFormatter, page.prog
        assert page.format_help()
        for action in page._actions:
            if isinstance(action, _SubParsersAction):
                pages.extend(action.choices.values())
            elif action.option_strings:
                assert action.help, (page.prog, action.dest)


@pytest.mark.parametrize("width", [80, 120])
@pytest.mark.parametrize(
    "command,section",
    [
        ("search", "DIAMOND search"),
        ("families", "Family clustering"),
        ("families-refine", "Calibration"),
        ("graft", "Family membership"),
        ("align", "Alignment profile"),
        ("align-calibrate", "Alignment profiles"),
        ("align-pre", "Fragment trimming"),
        ("review", "Optional biological evidence"),
        ("review serve", "SSH connection"),
        ("format-fasta", "Sequence labels"),
    ],
)
def test_terminal_layout(monkeypatch, capsys, width, command, section):
    monkeypatch.setenv("COLUMNS", str(width))
    with pytest.raises(SystemExit) as exit_info:
        main(command + " --help")
    assert exit_info.value.code == 0
    help_text = capsys.readouterr().out
    assert help_text.startswith("usage: twig " + command)
    assert f"\n{section}:\n" in help_text
    # Legacy banners and shell examples retain their author's line breaks.
    options = help_text.split("options:\n", 1)[1].split("\nExamples", 1)[0]
    assert all(len(line) <= width for line in options.splitlines())
    if command == "search":
        io = options.split("Input and output:\n", 1)[1].split("\n\n", 1)[0]
        flags = [
            line.strip() for line in io.splitlines() if line.lstrip().startswith("-")
        ]
        assert flags[0].startswith("-i, --samples TSV")
        assert flags[1].startswith("-o, --outdir DIR")
        assert "--more-sensitive" in help_text.split("options:", 1)[0]
        assert "default: 0.001" in options
        assert "DIAMOND default: 25" in " ".join(options.split())
    if command == "families":
        assert "-i, --search" in options
        row = next(line for line in options.splitlines() if "--output" in line)
        assert "-o, --output DIR" in row and "memberships.tsv" in row
        assert "inventory.tsv" in help_text and "search.json" in help_text
        for default in ("pair-fit", "1.2", "1", "mcl on PATH"):
            assert f"(default: {default})" in " ".join(options.split())
        assert "\nExamples\n--------\n" in help_text
    if command == "align-calibrate":
        io = options.split("Input and output:\n", 1)[1].split("\n\n", 1)[0]
        flags = [
            line.strip().split()[0].rstrip(",")
            for line in io.splitlines()
            if line.lstrip().startswith("-")
        ]
        assert flags == ["-i", "-o", "--rank-only"]
    if command == "graft":
        assert "-e, --external-reference TSV" in options
        assert "More batches can reduce memory per worker." in " ".join(options.split())
        assert "--workers controls concurrency." in " ".join(options.split())
        assert "--unassigned TSV" in options and "@others" in options
        assert "\nExamples\n--------\n" in help_text
    if command in {
        "search",
        "families",
        "families-refine",
        "graft",
        "align",
        "align-calibrate",
        "align-pre",
        "review",
    }:
        description = help_text.split("\n\n", 1)[1].split("\n\noptions:", 1)[0]
        lines = description.splitlines()
        assert lines[0] == lines[2] == lines[-1] == "-" * 67
        assert all(
            line.startswith("| ") and line.endswith(" |") and len(line) == 67
            for line in [lines[1], *lines[3:-1]]
        )
        assert "https://eaton-lab.org/twig/" in help_text
        assert '"schema_version"' not in help_text


def test_families_and_prepare_input_aliases():
    families = subcommands.get_parser_families()
    for flag in ("-i", "--search", "-s"):
        assert families.parse_args([flag, "search/", "-o", "families/"]).search == Path(
            "search/"
        )
    prepare = subcommands.get_parser_prepare()
    for flag in ("-e", "--external-reference"):
        args = prepare.parse_args(
            ["-i", "samples.tsv", "-o", "prepared/", flag, "reference.tsv"]
        )
        assert args.external_reference == Path("reference.tsv")
        assert args.batches == 64 and args.workers == 1


def test_command_help_registers_only_selected_parser(monkeypatch):
    def unexpected_parser(*args):
        pytest.fail("Unrelated parser was registered")

    monkeypatch.setattr(subcommands, "get_parser_families", unexpected_parser)
    with pytest.raises(SystemExit) as exit_info:
        main("diamond-pw --help")
    assert exit_info.value.code == 0


@pytest.mark.parametrize("flag", ["-v", "--version"])
def test_version_skips_command_parser_registration(monkeypatch, capsys, flag):
    from twig import __version__

    def unexpected_parser(*args):
        pytest.fail("A command parser was registered for --version")

    monkeypatch.setattr(subcommands, "get_parser_diamond_pw", unexpected_parser)
    with pytest.raises(SystemExit) as exit_info:
        main(flag)
    assert exit_info.value.code == 0
    assert capsys.readouterr().out == f"twig {__version__}\n"


def test_top_level_command_list(monkeypatch, capsys):
    monkeypatch.setenv("COLUMNS", "100")
    with pytest.raises(SystemExit) as exit_info:
        main("--help-all")
    assert exit_info.value.code == 0
    core, extra = (
        capsys.readouterr()
        .out.split("Core workflow:\n", 1)[1]
        .split("Supplemental tools:\n", 1)
    )
    assert [line.split()[0] for line in core.splitlines() if line.strip()] == list(
        WORKFLOW_COMMANDS
    )
    tools = extra.split("\n\n", 1)[0].splitlines()
    assert [line.split()[0] for line in tools] == sorted(
        set(map(public_name, DISPATCH)) - set(WORKFLOW_COMMANDS)
    )
    assert all(len(line.split()) > 1 for line in tools)


def test_public_worked_commands_cover_the_shipped_panel():
    docs = Path(__file__).resolve().parents[1] / "docs"
    options = {}
    for name, page in (("prepare", "graft"), ("align-calibrate", "align-calibrate")):
        section = (docs / f"{page}.md").read_text().split("## Worked example", 1)[1]
        command = re.search(rf"^```bash\ntwig {page} (.*?)\n```", section, re.M | re.S)
        assert command
        args = []
        for line in command[1].splitlines():
            words = shlex.split(line.removesuffix("\\"))
            if words and words[0].startswith("-"):
                assert sum(word.startswith("-") for word in words) == 1
                args.extend(words)
        parser = getattr(subcommands, "get_parser_" + name.replace("-", "_"))()
        options[name] = parser.parse_args(args)
    assert options["prepare"].output == options["align-calibrate"].prepared
    copies, samples = Counter(), defaultdict(set)
    with gzip.open(docs / "examples/public-200/records.tsv.gz", "rt") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            copies[row["orthogroup"]] += 1
            samples[row["orthogroup"]].add(row["assembly"])
    assert len(set.union(*samples.values())) == 50
    assert len(copies) == options["align-calibrate"].sample_size == 200
    assert max(copies.values()) <= options["align-calibrate"].max_members
    root = docs / "examples/public-200"
    with (root / options["prepare"].min_samples_map).open() as f:
        rules = list(csv.DictReader(f, delimiter="\t"))
    assert options["prepare"].min_samples is None
    assert [r["min_samples"] for r in rules] == ["3", "3", "10"]
    named = {
        t for r in rules if r["samples"] != "@others" for t in r["samples"].split(",")
    }
    all_samples = set.union(*samples.values())
    assert named <= all_samples
    for rule in rules:
        members = (
            all_samples - named
            if rule["samples"] == "@others"
            else set(rule["samples"].split(","))
        )
        assert all(
            len(present & members) >= int(rule["min_samples"])
            for present in samples.values()
        )
    assert options["align-calibrate"].vary == [
        "align-cds.engine=hybrid,macse",
        "align-post.trimal-algorithm=automated1,gappyout",
    ]


def test_public_calibration_receipts_match_prepared_families():
    import json

    root = Path(__file__).resolve().parents[1] / "docs/examples/public-200"
    with gzip.open(root / "records.tsv.gz", "rt") as f:
        expected = {r["orthogroup"] for r in csv.DictReader(f, delimiter="\t")}
    with (root / "outcomes.tsv").open() as f:
        outcomes = list(csv.DictReader(f, delimiter="\t"))
    ranking = json.loads((root / "recommendation.json").read_text())
    matched = json.loads((root / "matched-ranking.json").read_text())
    profiles = [r["setting"] for r in ranking["ranking"]]
    pairs = {(r["orthogroup"], r["profile"]) for r in outcomes}
    assert len(outcomes) == len(pairs) == len(expected) * len(profiles)
    assert pairs == {(g, s) for g in expected for s in profiles}
    exclusions = {
        r["orthogroup"]
        for r in outcomes
        if r["stage_status"] == "failed" or int(r["changed_aligned_copies"] or 0)
    }
    assert sorted(exclusions) == matched["excluded_families"]
    assert len(expected - exclusions) == matched["families"]
    for r in outcomes:
        if r["coverage"] == "eligible":
            assert int(r["parasites"]) >= 3
            assert int(r["outgroups"]) >= 3
            assert int(r["background"]) >= 10


def test_public_align_command_replays_documented_profile():
    page = Path(__file__).resolve().parents[1] / "docs/align.md"
    block = page.read_text().split("```bash\ntwig align ", 1)[1].split("  >", 1)[0]
    words = shlex.split(block.replace("\\\n", " "))
    args = subcommands.get_parser_align().parse_args(words)
    assert args.prepared == Path("prepared")
    assert args.output == Path("aligned-profile-05")
    assert args.settings == Path("calibration-hybrid-grid")
    assert args.workers == 12


def test_public_hybrid_summary_matches_current_grid_and_usage():
    root = Path(__file__).resolve().parents[1] / "docs/examples/public-200"
    parser = subcommands.get_parser_align_calibrate()
    from twig.seqlab.align_calibrate import _load_settings

    profiles, _ = _load_settings(parser.parse_args(["-i", "prepared/", "-o", "cal/"]))
    with (root / "hybrid-profiles.tsv").open() as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    with (root / "hybrid-setting-usage.tsv").open() as stream:
        usage = {
            (r["profile"], r["setting"]): r
            for r in csv.DictReader(stream, delimiter="\t")
        }
    assert [r["profile"] for r in rows] == list(profiles)[:12]
    for row in rows:
        profile = profiles[row["profile"]]
        assert profile["align-post"]["trimal-algorithm"] == row["trimal"]
        assert profile["align-pre"]["min-homology-coverage"] == int(row["peer_samples"])
        assert profile["align-cds"]["backbone-min-sites"] == int(row["backbone_sites"])
        count = int(row["families"])
        assert count == 200
        assert (
            sum(
                int(row[engine])
                for engine in ("protein_projection", "macse_addition", "joint_fallback")
            )
            == count
        )
        for stage, options in profile.items():
            for key, value in options.items():
                u = usage[row["profile"], f"{stage}.{key}"]
                assert u["value"] == str(value)
                assert (
                    sum(int(u[k]) for k in ("exercised", "inactive", "unassessed"))
                    == count
                )
        assert int(
            usage[row["profile"], "align-cds.fallback-max-refine-iter"]["exercised"]
        ) == int(row["joint_fallback"])


def test_workflow_and_specialist_help(capsys):
    from twig.cli.main import _MODES

    with pytest.raises(SystemExit) as outcome:
        main("--help")
    assert not outcome.value.code
    concise = capsys.readouterr().out
    assert "Core workflow" in concise and "--help-all" in concise
    assert "Supplemental tools" not in concise
    for mode, (old, _, _) in _MODES.items():
        assert old not in DISPATCH
        command = public_name(mode[0]) + " " + mode[1]
        with pytest.raises(SystemExit) as outcome:
            main(command + " --help")
        assert not outcome.value.code
        assert "twig " + command in capsys.readouterr().out


def test_newick_specialist_preserves_support(tmp_path):
    trees = tmp_path / "in.nwk"
    trees.write_text("((A:1,B:1)91:1,C:1,D:1);\n((E:1,B:1)84:1,C:1,D:1);\n")
    for args, count, labels in [
        ("-r A", 1, ["91"]),
        ("-r A -x", 1, ["84"]),
        ("--mad", 2, ["91", "84"]),
    ]:
        out = tmp_path / (str(labels) + ".nwk").replace(" ", "")
        assert main(f"tree-root newick -i {trees} -o {out} {args}") == 0
        assert len(out.read_text().splitlines()) == count
        assert all(label in out.read_text() for label in labels)


def test_prepare_deferred_slurm_quotes_inputs_and_does_not_submit(
    tmp_path, monkeypatch
):
    import subprocess

    monkeypatch.chdir(tmp_path)
    command = [
        "twig",
        "graft",
        "-i",
        "samples $foo.tsv",
        "-g",
        "families.tsv",
        "-o",
        "PREP",
        "--workers",
        "3",
        "--slurm-scripts=JOBS",
        "--slurm-init",
        "cpus-per-task=8",
        "partition=short",
    ]
    monkeypatch.setattr("sys.argv", command)
    assert main() == 0
    job = Path("JOBS/prepare.sbatch").read_text()
    assert "#SBATCH --cpus-per-task=3" in job
    assert "#SBATCH --partition=short" in job
    assert shlex.split(job.splitlines()[-1]) == [
        "exec",
        *[a for a in command if not a.startswith("--slurm-scripts")],
    ]
    for path in Path("JOBS").glob("*.sbatch"):
        subprocess.run(["bash", "-n", str(path)], check=True)
    assert not Path("PREP").exists()
    assert main() == 1
    assert main("prepare -o OUT --slurm-scripts scripts --slurm-init") == 1
    assert (
        main(
            "prepare -i missing -g groups -o OUT --slurm-scripts scripts --slurm-init array=0"
        )
        == 1
    )
    assert not Path("scripts").exists()
