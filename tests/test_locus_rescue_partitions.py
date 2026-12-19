"""Regressions for locus-level review, support-preserving roots and codon partitions."""

import csv
from argparse import Namespace

import pytest
import toytree

from twig.cli.subcommands import get_parser_tree_rooter
from twig.seqlab.locus_rescue_review import _review_loci, _overlap
from twig.seqlab.partition_cds import run_partition_cds
from twig.treelab.root_checks import _edges
from twig.treelab.tree_rooter import run_tree_rooter
from twig.utils import TwigError


@pytest.mark.parametrize("number", [2, 3])
def test_partitions_tile_wrapped_alignment(tmp_path, capsys, number):
    fasta = tmp_path / "cds.fa"
    fasta.write_text(">a\nAT\nGAAA\n>b\nATG\nCCC\n")
    run_partition_cds(Namespace(input=fasta, number=number, model=["GTR+G4"]))
    groups = []
    for line in capsys.readouterr().out.splitlines():
        ranges = line.split(" = ")[1].split(", ")
        cols = []
        for r in ranges:
            interval, stride = r.split("\\")
            start, end = interval.split("-")
            cols.extend(range(int(start), int(end) + 1, int(stride)))
        groups.append(sorted(cols))
    assert groups == (
        [[1, 2, 4, 5], [3, 6]] if number == 2 else [[1, 4], [2, 5], [3, 6]]
    )


@pytest.mark.parametrize("bad", [">a\nATG\n>b\nATGATG\n", ">a\nATGC\n>b\nATGC\n"])
def test_partition_rejects_invalid_codon_alignment(tmp_path, bad):
    f = tmp_path / "bad.fa"
    f.write_text(bad)
    with pytest.raises(TwigError):
        run_partition_cds(Namespace(input=f, number=2, model=["GTR"]))


def test_overlapping_copies_count_distinct_samples():
    assert _overlap(
        "ATGAAATTT", {"a": ["ATGAAA---", "ATGAAA---"], "b": ["---AAATTT"]}
    ) == (3, [2])


def test_missing_locus_in_represented_assembly(tmp_path):
    args = Namespace(
        input=tmp_path / "in.fa",
        pre=tmp_path / "pre.fa",
        isoform_parent_map=tmp_path / "parents.tsv",
    )
    args.input.touch()
    args.pre.touch()
    names = ["A__l1", "A__iso", "A__l2", "A__unresolved", "B__l1", "C__l1"]
    args.isoform_parent_map.write_text(
        "protein_id\tassembly\tcontig\tgene_id\n"
        + "".join(
            f"{n}\t{n[0]}\tctg\t{parent}\n"
            for n, parent in zip(names, ["l1", "l1", "l2", "", "l1", "l1"])
            if parent
        )
    )
    sources = dict.fromkeys(names, "ATG")
    baseline = {n: sources[n] for n in ("A__l1", "B__l1", "C__l1")}
    evidence = {
        n: dict(homology_status="supported", model_status="intact") for n in names
    }
    calls = []

    def trial(work, members):
        calls.append(members)
        return dict(status="alternative_ready_for_review", placement={}), {
            **baseline,
            "A__l2": "ATG",
        }

    _review_loci(
        args,
        tmp_path,
        baseline,
        baseline,
        baseline,
        sources,
        {},
        evidence,
        tmp_path / "manifest.json",
        trial,
    )
    assert calls == [["A__l2"]]
    with (tmp_path / "samples.tsv").open() as f:
        a = next(csv.DictReader(f, delimiter="\t"))
    assert [
        a[k]
        for k in (
            "reviewed",
            "rescued",
            "held",
            "represented_by_isoform",
            "unresolved_parent",
        )
    ] == ["1", "1", "0", "1", "1"]


@pytest.mark.parametrize("options", [["-r", "a"], ["--mad"]])
def test_legacy_rooter_retains_edge_support(tmp_path, options):
    path = tmp_path / "genes.nwk"
    path.write_text("((a:1,b:1)91/87:1,c:2,(d:1,e:1)88/82:1);\n")
    out = tmp_path / "roots.nwk"
    args = get_parser_tree_rooter().parse_args(
        ["-i", str(path), "-o", str(out), *options]
    )
    run_tree_rooter(args)
    t = toytree.tree(out, internal_labels="name")
    assert t.is_rooted()
    assert _edges(t) == _edges(toytree.tree(path, internal_labels="name"))
