"""Regression tests for strand-aware block boundaries and unrooted affinity screens."""

import csv
import hashlib
import json
from argparse import Namespace

import pytest
import toytree

from twig.cli.subcommands import get_parser_hgt_evidence
from twig.hgt.block_compare import _checked, _load
from twig.hgt.block_dna import _bounds, _chain, _pieces
from twig.hgt.block_trees import _affinity, _assess_tree, _parents
from twig.utils import TwigError


def test_split_internal_indels_before_projecting_reverse_coordinates():
    pieces = list(_pieces(10, 500, -1, "100" + "-A" * 41 + "80"))
    assert pieces == [(10, 109, 500, 401, 100, 100), (110, 189, 359, 280, 80, 80)]
    assert list(_pieces(10, 100, 1, "100" + "A-" * 40 + "80"))[1][:4] == (
        150,
        229,
        200,
        279,
    )
    assert list(_pieces(1, 1, 1, "30AT30-A30")) == [(1, 91, 1, 92, 92, 90)]


def test_competing_hit_cannot_define_boundary():
    dup1 = (10, 130, 1, 121, 121, 119)
    dup2 = (10, 130, 180, 300, 121, 118)
    strong = (300, 450, 410, 560, 151, 139)
    invert = (500, 800, 1000, 700, 301, 290)
    status, selected = _chain([dup1, dup2, strong, invert])
    assert status == ["competing", "competing", "chain", "inverted"]
    assert selected == [2]


def test_bounds_native_coordinates_both_strands_and_open_boundaries():
    chain = [(1, 50, 1, 50, 50, 49), (151, 250, 61, 160, 100, 95)]
    a = dict(lo=1001, hi=1250, orientation="+")
    b = dict(lo=2001, hi=2160, orientation="-")
    row = _bounds(chain, a, b, 1071, 1120)
    assert (
        row["source_left"],
        row["source_right"],
        row["target_left"],
        row["target_right"],
    ) == (1050, 1151, 2111, 2100)
    assert row["source_gap_bp"] == 100 and row["target_gap_bp"] == 10
    assert row["finding"] == "bracketed_gap"
    assert _bounds(chain[:1], a, b, 1071, 1120)["finding"] == "open_boundary"
    assert _bounds(chain, a, b, 1100, 1200)["finding"] == "internal_matches"
    assert _bounds(chain, a, b, 1010, 1020)["finding"] == "continuous_match"


def test_affinity_uses_unrooted_both_sides_and_preserves_competing_samples():
    tree = toytree.tree("((x,y)0.83,(a,b)0.98,s,o);")
    tips = {k: {"assembly": k} for k in tree.get_tip_labels()}
    # The eligible split is {a,b}, regardless of Newick root or the order of the samples.
    state, score, members = _affinity(tree, tips, "a", "b", {"a"})
    assert (state, score, set(members.split(","))) == (
        "supported_affinity",
        0.98,
        {"a", "b"},
    )
    state, score, members = _affinity(tree, tips, "a", "s", {"a"})
    assert state == "other_tips_in_split" and "b" in members.split(",")
    assert _affinity(tree, tips, "a", "missing", {"a"})[0] == "no_qualifying_donor_hit"
    assert (
        _affinity(tree, tips, "a", "a", {"a"})[0]
        == "query_belongs_to_affinity_assembly"
    )
    missing = toytree.tree("((x,y)0.83,(a,b),s,o);")
    assert _affinity(missing, tips, "a", "b", {"a"})[0] == "unassessed_edge_support"
    weak = toytree.tree("((x,y)0.83,(a,b)0.75,s,o);")
    assert _affinity(weak, tips, "a", "b", {"a"})[:2] == ("weak_exclusive_split", 0.75)
    opposite = toytree.tree("(a,b,(x,y,s,o)0.97);")
    assert _affinity(opposite, tips, "a", "b", {"a"})[:2] == (
        "supported_affinity",
        0.97,
    )


def test_checksum_and_competing_gene_alias(tmp_path):
    p = tmp_path / "map.tsv"
    p.write_text(
        "protein_id\tsource_protein_id\tcontig\tsource_gene_id\nA\told\tc1\tg\nB\told\tc2\tg\n"
    )
    receipt = {"checksums": {p.name: hashlib.sha256(p.read_bytes()).hexdigest()}}
    assert _checked(tmp_path, receipt, p.name) == p
    assert _parents(p, {("c1", "g")}) == {"A": ("c1", "g")}
    parents = _parents(p)
    assert parents == {"A": ("c1", "g"), "old": None, "B": ("c2", "g")}
    p.write_text("changed")
    with pytest.raises(TwigError, match="changed"):
        _checked(tmp_path, receipt, p.name)


def test_manifest_mode_requires_exactly_one_entry_point():
    parser = get_parser_hgt_evidence()
    base = ["--samples", "samples.tsv", "--parent-maps", "maps", "-o", "out"]
    with pytest.raises(SystemExit):
        parser.parse_args(base)
    with pytest.raises(SystemExit):
        parser.parse_args(base + ["--compare-block", "old", "--anchors", "a.tsv"])
    assert (
        parser.parse_args(base + ["--compare-block", "old"]).compare_block.name == "old"
    )


def test_replay_checks_exact_dna_and_reverse_complements_only_display(tmp_path):
    prior = tmp_path / "old"
    prior.mkdir()
    samples = {}
    interval_header = "neighborhood assembly anchor_status focal_evidence contig start1 end1 orientation left_gene right_gene annotated_focal_genes window_sha256".split()
    rows = []
    for t, orientation in [("A", "+"), ("B", "-")]:
        (prior / t).mkdir()
        (prior / t / "protein-hits.tsv").write_text(
            "gene\tcontig\tstart1\tend1\tstrand\nL\tc\t1\t3\t+\nR\tc\t8\t10\t-\n"
        )
        p = tmp_path / (t + ".fa")
        p.write_text(">c\nAAACCGATTT\n")
        samples[t] = ({"genome": p}, {})
        rows.append(
            [
                "n",
                t,
                "resolved",
                "no_detectable_interval_hit",
                "c",
                4,
                7,
                orientation,
                "L",
                "R",
                "",
                hashlib.sha256(b"CCGA").hexdigest(),
            ]
        )
    (prior / "genes.tsv").write_text(
        "neighborhood\tassembly\tcontig\tstart1\tend1\tstrand\tgene\tfeature\tname\toverlaps_boundary\n"
    )
    with (prior / "intervals.tsv").open("w") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(interval_header)
        w.writerows(rows)
    (prior / "run.json").write_text(
        json.dumps(
            {
                "checksums": {
                    str(p.relative_to(prior)): hashlib.sha256(
                        p.read_bytes()
                    ).hexdigest()
                    for p in prior.rglob("*.tsv")
                }
            }
        )
    )
    out = tmp_path / "out"
    out.mkdir()
    args = Namespace(compare_block=prior, neighborhood="n")
    windows, genes = _load(args, samples, out)
    assert windows["B"]["fasta"].read_text().splitlines()[1] == "AAATCGGTTT"
    assert len(genes) == 4 and all(g["role"].endswith("anchor") for g in genes)
    samples["B"][0]["genome"].write_text(">c\nAAACCAATTT\n")
    with pytest.raises(TwigError, match="differs"):
        _load(args, samples, out)


def test_mixed_fasttree_labels_survive_identical_tips(tmp_path):
    # A missing label on the first duplicate-tip pair previously made all
    # numeric internal labels in the same tree silently become node names.
    p = tmp_path / "fasttree.nwk"
    p.write_text("((u:0,v:0):0.4,((a:0.1,b:0.2)0.971:0.2,c:0.2)0.83:0.1,o:0.2);")
    tips = {k: {"assembly": k} for k in "uvabco"}
    assert _assess_tree(p, tips, "a", "b", {"a"})[:2] == ("supported_affinity", 0.971)
    with pytest.raises(TwigError, match="tree and sampled proteins differ"):
        _assess_tree(p, {}, "a", "b", {"a"})
