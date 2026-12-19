"""Regression tests for the opt-in rescue warning and tree-infer bindings."""

import csv
from argparse import Namespace

import pytest

from twig.cli.main import main
from twig.treelab.tree_rescue_check import (
    _profiles,
    _screen_copy,
    run_tree_rescue_check,
)
from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file


def _screen(query, branch=1.0, anchors=None):
    seqs = {"query": query, **(anchors or {n: "GCG" * 50 for n in "ABC"})}
    aa, gc3 = _profiles(seqs)
    lengths = {n: 0.1 for n in seqs} | {"query": branch}
    return _screen_copy(
        "query", list(seqs)[1:], {n: n[0] for n in seqs}, lengths, aa, gc3
    )


@pytest.mark.parametrize(
    ("query", "branch", "warning"),
    [
        ("TTT" * 50, 1, "priority_review"),  # lower identity, long branch, GC3 shift
        ("TTC" * 50, 1, "isolated_copy"),  # lower identity and long branch alone
        ("GCT" * 50, 1, "no_joint_warning"),  # equally translated protein
        ("TTT" * 50, 0.1, "no_joint_warning"),
        ("TAA---!!!NNN" * 10 + "NNN" * 10, 1, "insufficient_evidence"),
        ("TTT" * 29 + "---" * 21, 1, "insufficient_evidence"),
    ],
)
def test_screen_requires_complementary_signals(query, branch, warning):
    assert _screen(query, branch)["warning"] == warning


def test_matched_sites_and_assembly_weight():
    anchors = {n: "GCG" * 40 + "TTC" * 10 for n in "ABC"}
    anchors["B"] = "TTT" * 40 + "ATG" * 10
    r = _screen("TTT" * 40 + "!!!" * 10, anchors=anchors)
    assert (
        r["backbone_identity"] == 0
    )  # Across three assembly pairs the median is zero.
    assert r["warning"] == "insufficient_evidence"
    anchors["B"] = "GCC" * 40 + "ATG" * 10
    r = _screen("TTT" * 40 + "!!!" * 10, anchors=anchors)
    assert r["backbone_identity"] == 1 and r["median_shared_codons"] == 40
    assert r == _screen("TTT" * 40 + "!!!" * 10, anchors=anchors | {"B2": anchors["B"]})


def _table(p, rows):
    with p.open("w") as f:
        w = csv.DictWriter(f, rows[0], delimiter="\t")
        w.writeheader()
        w.writerows(rows)


def test_cli_multiple_rescues_and_checksum(tmp_path):
    src = tmp_path / "fit"
    work = src / "families/OG1"
    work.mkdir(parents=True)
    (src / "run.json").write_text('{"status":"completed"}')
    tree = work / "gene-tree.nwk"
    tree.write_text("((A:0.1,B:0.1):0.2,C:0.1,(D:1,E:1):0.1);")
    alignment = work / "reviewed.nt.fa"
    alignment.write_text(
        "".join(
            f">{n}\n{c*50}\n"
            for n, c in zip("ABCDE", ["GCG", "GCG", "GCG", "TTT", "TTC"])
        )
    )
    original = alignment.read_bytes()
    info = dict(
        orthogroup="OG1",
        decision="alternative",
        alignment_sha256=digest_file(alignment),
        tree_sha256=digest_file(tree),
    )
    _table(
        src / "trees.tsv",
        [dict(info, status="completed", tree=str(tree.relative_to(src)), tips=5)],
    )
    _table(
        src / "copies.tsv",
        [
            dict(
                info,
                protein_id=n,
                assembly=n,
                baseline_status="excluded" if n in "DE" else "retained",
                in_inferred_tree=True,
            )
            for n in "ABCDE"
        ],
    )
    out = tmp_path / "screen.tsv"
    assert main(f"review screen --inferred {src} -o {out}") == 0
    with out.open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    assert [(r["protein_id"], r["warning"], r["comparison_samples"]) for r in rows] == [
        ("D", "priority_review", "3"),
        ("E", "isolated_copy", "3"),
    ]
    assert alignment.read_bytes() == original
    alignment.write_bytes(original + b"\n")
    fresh = tmp_path / "second.tsv"
    with pytest.raises(TwigError, match="checksum"):
        run_tree_rescue_check(Namespace(inferred=src, output=fresh))
    assert not fresh.exists()
