"""Root identity, support retention and copy-ledger regressions."""

import csv
import json
from argparse import Namespace

import pytest
import toytree
from twig.cli.subcommands import get_parser_tree_root
from twig.treelab.tree_root import _edges, _evaluate, _restrict, run_tree_root
from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file


def example():
    tree = toytree.tree(
        "((a:1,b:1)91/87:1,c:1,(d:1,e:1)88/82:1);", internal_labels="name"
    )
    species = toytree.tree("(C,(B,A));")
    return tree, species, dict(a="A", b="A", c="B", d="C", e="C")


def test_multicopy_and_support():
    tree, species, m = example()
    rooted, s = _evaluate(tree, species, m, (3, 1, 0))
    assert _edges(rooted) == _edges(tree)
    assert {v for v in _edges(rooted)[1].values() if v} == {"91/87", "88/82"}
    assert len(s["edges"]) == 7
    assert all(e["cost"] == 3 * e["duplications"] + e["losses"] for e in s["edges"])
    assert len({tuple(e["side"]) for e in s["edges"]}) == 7


def test_all_optima_are_reported():
    tree, species, m = example()
    _, s = _evaluate(tree, species, m, (0, 0, 0))
    assert s["tied_optima"] == 7 and s["next_cost_gap"] is None
    assert all(e["optimal"] for e in s["edges"])
    assert sum(e["displayed"] for e in s["edges"]) == 1


def test_primary_weights_preserve_equal_cost_splits():
    tree, species, _ = example()
    mapping = dict(zip("abcde", "ACABC"))
    _, result = _evaluate(tree, species, mapping, (3, 1, 0))
    winners = {tuple(e["side"]) for e in result["edges"] if e["optimal"]}
    assert winners == {("a", "b"), ("d", "e"), ("c",)}
    assert result["tied_optima"] == 3
    assert result["next_cost_gap"] == 5


def test_missing_tip_mapping():
    tree, species, m = example()
    del m["e"]
    with pytest.raises(TwigError, match="mapping"):
        _evaluate(tree, species, m, (3, 1, 0))


def test_projected_root_can_disappear_or_change_polarity():
    assert _restrict(["x"], set("abcx"), set("abc")) is None
    assert _restrict(["a", "x"], set("abcx"), set("abc")) == ("a",)
    assert _restrict(["b", "c"], set("abcx"), set("abc")) == ("a",)


def test_cli_roundtrip(tmp_path):
    tree, species, m = example()
    src = tmp_path / "inferred"
    src.mkdir()
    (src / "run.json").write_text('{"status":"completed"}')
    tree.write(
        src / "input.nwk", internal_labels="name", internal_labels_formatter=None
    )
    sha = digest_file(src / "input.nwk")
    (src / "trees.tsv").write_text(
        "orthogroup\tstatus\ttree\ttree_sha256\ttips\n"
        + f"OG0001\tcompleted\tinput.nwk\t{sha}\t5\n"
    )
    (src / "copies.tsv").write_text(
        "orthogroup\tprotein_id\tassembly\tin_inferred_tree\ttree_sha256\n"
        + "".join(f"OG0001\t{k}\t{v}\tTrue\t{sha}\n" for k, v in m.items())
    )
    st = tmp_path / "species.nwk"
    species.write(st)
    args = get_parser_tree_root().parse_args(
        [
            "--inferred",
            str(src),
            "--species-tree",
            str(st),
            "-o",
            str(tmp_path / "result"),
        ]
    )
    out = run_tree_root(args)
    assert json.loads((out / "run.json").read_text())["status"] == "completed"
    assert digest_file(out / "OG0001/unrooted.nwk") == sha
    with (out / "copies.tsv").open() as f:
        assert all(
            r["root_evidence"] == "OG0001/edges.json"
            for r in csv.DictReader(f, delimiter="\t")
        )
    (src / "input.nwk").write_text("(A,B,C);")
    with pytest.raises(TwigError, match="checksum"):
        run_tree_root(Namespace(**{**vars(args), "output": tmp_path / "stale"}))
