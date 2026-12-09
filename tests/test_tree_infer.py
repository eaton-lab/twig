"""Regression checks for the public reviewed-tree workflow and identity bindings."""

import csv
import json

import pytest
import toytree

from twig.cli.main import main
from twig.cli.subcommands import get_parser_tree_infer
from twig.treelab.tree_infer import run_tree_infer
from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file


def _write(path, columns, rows):
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(columns.split())
        writer.writerows(rows)


def _read(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def _fixture(root):
    review = root / "reviewed"
    trees = review / "gene-trees"
    trees.mkdir(parents=True)
    alignment = trees / "family.fa"
    alignment.write_text(
        ">plant__id:1\nATG!!!\n>plant__duplicate\nATG!!!\n>out__a\nATGCCC\n>out__b\nATGAAA\n"
    )
    sha = digest_file(alignment)
    binding = ("gene-trees/family.fa", sha)
    _write(
        trees / "input-manifest.tsv",
        "orthogroup alignment_from_project_root sha256 decision",
        [("OG1", *binding, "alternative")],
    )
    _write(
        review / "families.tsv",
        "orthogroup decision reason selected_alignment sha256",
        [
            ("OG1", "alternative", "added outgroup", *binding),
            ("OG2", "hold", "competing copy", "", ""),
        ],
    )
    _write(
        review / "copies.tsv",
        "orthogroup protein_id decision tree_included alignment_sha256 disruption_status selection_eligibility",
        [
            ("OG1", name, "alternative", True, sha, "candidate", "ineligible")
            for name in ["plant__id:1", "plant__duplicate", "out__a", "out__b"]
        ]
        + [
            ("OG1", "removed", "alternative", False, sha, "candidate", "unassessed"),
            ("OG2", "held", "hold", False, "", "candidate", "unassessed"),
        ],
    )
    binary = root / "fake-iqtree"
    binary.write_text("""#!/usr/bin/env python3
from pathlib import Path
import sys
if '--version' in sys.argv:
    print('fixture IQ-TREE')
else:
    Path('ml.treefile').write_text('((T000001:0,T000002:0)90/99:0.2,T000003:0.1,T000004:0.1);')
""")
    binary.chmod(0o755)
    return review, binary, alignment


def _args(review, binary, output):
    return get_parser_tree_infer().parse_args(
        ["--reviewed", str(review), "--iqtree", str(binary), "-o", str(output)]
    )


def test_public_tree_handoff(tmp_path):
    review, binary, alignment = _fixture(tmp_path)
    out = tmp_path / "out"
    assert main(f"tree-infer --reviewed {review} --iqtree {binary} -o {out}") == 0
    receipt = json.loads((out / "run.json").read_text())
    assert receipt["command"] == [
        "twig", "tree-infer", "--reviewed", str(review), "--iqtree", str(binary), "-o", str(out)
    ]
    assert receipt["started_at"].endswith("+00:00")
    assert receipt["elapsed_seconds"] >= 0
    trees = _read(out / "trees.tsv")
    assert [r["status"] for r in trees] == ["completed", "held"] and not (
        out / "families/OG2"
    ).exists()
    p = out / trees[0]["tree"]
    assert digest_file(p) == trees[0]["tree_sha256"]
    tree = toytree.tree(p, internal_labels="name")
    names = set(tree.get_tip_labels())
    assert (
        len(names) == 4
        and "plant__id:1" in names
        and any(n.name == "90/99" for n in tree if not n.is_leaf())
    )
    for row, orig in zip(
        _read(out / "copies.tsv"), _read(review / "copies.tsv"), strict=True
    ):
        assert all(row[k] == v for k, v in orig.items())
        assert (row["in_inferred_tree"] == "True") == (row["protein_id"] in names)
    evidence = json.loads((p.parent / "command.json").read_text())
    assert evidence["masked_frameshift_markers"] == 6
    assert (
        digest_file(alignment)
        == digest_file(p.parent / "reviewed.nt.fa")
        == evidence["alignment_sha256"]
    )
    assert (
        "!" not in (p.parent / "input.fa").read_text()
        and "-keep-ident" in evidence["command"]
    )
    with pytest.raises(TwigError, match="new output"):
        run_tree_infer(_args(review, binary, out))


@pytest.mark.parametrize(
    "change", ["sha", "copy", "tip", "hold", "duplicate", "backend"]
)
def test_audit_failures(tmp_path, change):
    review, binary, alignment = _fixture(tmp_path)
    if change == "sha":
        alignment.write_text(alignment.read_text().replace("ATGCCC", "ATGAAA"))
    elif change == "copy":
        p = review / "copies.tsv"
        p.write_text(
            p.read_text().replace(
                "out__a\talternative\tTrue", "out__a\talternative\tFalse"
            )
        )
    elif change == "tip":
        binary.write_text(binary.read_text().replace("T000003", "T000002"))
    elif change == "hold":
        p = review / "families.tsv"
        p.write_text(p.read_text().replace("OG1\talternative", "OG1\thold"))
    elif change == "duplicate":
        p = review / "gene-trees/input-manifest.tsv"
        with p.open("a") as stream:
            stream.write(p.read_text().splitlines()[1] + "\n")
    else:
        binary.write_text(
            binary.read_text().replace(
                "Path('ml.treefile')", "sys.exit(17)\n    Path('ml.treefile')"
            )
        )
    out = tmp_path / "out"
    with pytest.raises(TwigError):
        run_tree_infer(_args(review, binary, out))
    if change in {"hold", "duplicate"}:
        assert not out.exists()
    else:
        assert json.loads((out / "run.json").read_text())["status"] == "failed"
        row = _read(out / "trees.tsv")[0]
        assert row["status"] == "failed" and row["error"] and not row["tree"]
        assert all(r["in_inferred_tree"] == "False" for r in _read(out / "copies.tsv"))
