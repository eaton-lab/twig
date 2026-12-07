"""Exercise the public help entry point and presentation across terminal widths."""

from argparse import _SubParsersAction

import pytest

from twig.cli import subcommands
from twig.cli.help import TwigHelpFormatter
from twig.cli.main import DISPATCH, main, setup_parsers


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
        ("families", "Family clustering"),
        ("prepare", "Family membership"),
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
    if command == "families":
        row = next(line for line in options.splitlines() if "--output" in line)
        assert "-o, --output DIR" in row and "memberships.tsv" in row
        assert "inventory.tsv" in help_text and "search.json" in help_text
    if command == "prepare":
        assert "--unassigned TSV" in options and "@others" in options


def test_top_level_command_list(monkeypatch, capsys):
    monkeypatch.setenv("COLUMNS", "100")
    with pytest.raises(SystemExit) as exit_info:
        main("--help")
    assert exit_info.value.code == 0
    rows = capsys.readouterr().out.split("Commands:\n", 1)[1].split("\n\n", 1)[0]
    assert [line.split()[0] for line in rows.splitlines()] == sorted(DISPATCH)
    assert all(len(line.split()) > 1 for line in rows.splitlines())
