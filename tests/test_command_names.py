"""Public command names, deprecated aliases and help text rewriting."""

import pytest

from twig.cli.main import main
from twig.cli.names import (
    INTERNAL,
    RENAMED,
    internal_name,
    public_name,
    public_text,
)


def test_names_round_trip():
    for old, new in RENAMED.items():
        assert public_name(old) == new
        assert internal_name(new) == old
        assert internal_name(old) == old
    assert public_name("families") == "families"
    assert set(INTERNAL) == set(RENAMED.values())


def test_public_text_rewrites_only_whole_command_names():
    text = "twig tree-root -i x\ntwig tree-rooter -i y\nrun twig prepare."
    assert public_text(text) == (
        "twig root-gtrees -i x\ntwig tree-rooter -i y\nrun twig graft."
    )
    assert public_text(None) is None


@pytest.mark.parametrize("old,new", sorted(RENAMED.items()))
def test_old_name_prints_notice_and_runs_new_command(old, new, capsys):
    with pytest.raises(SystemExit) as stop:
        main(f"{old} --help")
    assert stop.value.code == 0
    captured = capsys.readouterr()
    assert f"twig {old} is now twig {new}" in captured.err
    assert f"usage: twig {new}" in captured.out


@pytest.mark.parametrize("new", sorted(INTERNAL))
def test_new_name_has_no_notice(new, capsys):
    with pytest.raises(SystemExit):
        main(f"{new} --help")
    captured = capsys.readouterr()
    assert "is now twig" not in captured.err
    assert f"usage: twig {new}" in captured.out


def test_top_level_help_lists_public_workflow(capsys):
    with pytest.raises(SystemExit):
        main("--help")
    out = capsys.readouterr().out
    order = [out.index(f"    {name} ") for name in ("ingest", "search", "graft")]
    assert order == sorted(order)
    for old in ("diamond-pw", "extract", "tree-infer"):
        assert f"    {old} " not in out


@pytest.mark.parametrize(
    "words,label",
    [
        ("prepare parents", "twig graft parents"),
        ("graft parents", "twig graft parents"),
        ("root-gtrees newick", "twig root-gtrees newick"),
        ("revise recover", "twig revise recover"),
    ],
)
def test_modes_accept_public_and_old_parents(words, label, capsys):
    with pytest.raises(SystemExit) as stop:
        main(f"{words} --help")
    assert stop.value.code == 0
    assert f"usage: {label}" in capsys.readouterr().out


def test_old_option_names_are_rewritten_with_a_notice():
    from twig.cli.names import rename_options

    argv, notices = rename_options(["graft", "--min-taxa", "4", "--min-taxa-map=x"])
    assert argv == ["graft", "--min-samples", "4", "--min-samples-map=x"]
    assert notices[0].startswith("--min-taxa is now --min-samples")


def test_legacy_receipt_keys_are_translated():
    from twig.utils.legacy import renamed

    old = {"min_taxa": 4, "groups": [{"status": "below_min_taxa"}]}
    assert renamed(old) == {
        "min_samples": 4,
        "groups": [{"status": "below_min_samples"}],
    }
    assert renamed({"min_taxa": 1, "min_samples": 2}) == {"min_samples": 2}


def test_old_table_columns_read_under_new_names():
    import io

    from twig.utils.legacy import DictReader

    old = DictReader(
        io.StringIO("orthogroup\ttaxon\tmin_taxa\nOG1\tA\t2\n"), delimiter="\t"
    )
    assert next(old) == {"orthogroup": "OG1", "assembly": "A", "min_samples": "2"}
    both = DictReader(io.StringIO("taxon\tassembly\nX\tY\n"), delimiter="\t")
    assert both.fieldnames == ["taxon", "assembly"]


def test_old_receipt_keys_read_under_new_names():
    from twig.utils.legacy import upgrade_receipt

    search = {
        "samples": [{"assembly": "A_h1"}],
        "assemblies": {"A_h1": {"sample": "A", "haplotype": "h1"}},
        "within_sample": True,
    }
    assert upgrade_receipt(search) == {
        "assemblies": [{"assembly": "A_h1"}],
        "assembly_identities": {"A_h1": {"sample": "A", "haplotype": "h1"}},
        "within_assembly": True,
    }
    prepared = {
        "samples": {"A": {"gff": {}}},
        "translation_qc": {"by_sample": {"A": {}}},
        "neighborhoods": {"samples": ["A"]},
        "locus_validation_samples": 1,
    }
    upgrade_receipt(prepared)
    assert prepared["assemblies"] == {"A": {"gff": {}}}
    assert prepared["translation_qc"] == {"by_assembly": {"A": {}}}
    assert prepared["neighborhoods"] == {"assemblies": ["A"]}
    assert prepared["locus_validation_assemblies"] == 1
    # A current receipt is left as it is.
    current = {"assemblies": {"A": {"gff": {}}}}
    assert upgrade_receipt(dict(current)) == current
