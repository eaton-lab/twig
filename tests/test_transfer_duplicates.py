"""Validate inherited duplicates, sampling, fragmentation and split scoring."""

import pytest
import toytree

from benchmarks.transfer.duplication_panel import DESIGN, _generate
from benchmarks.transfer.duplication_results import _clades
from benchmarks.transfer.trees import _splits


@pytest.mark.parametrize("index", [0, 7, 8, 15, 65, 95])
def test_inherited_copies_and_observation(index):
    rows, truth = _generate(778034, index)
    assert (rows, truth) == _generate(778034, index)
    _, _, depth, missing, partial, _ = DESIGN[index]
    event = truth["duplication"]
    assert event["child_age"] < event["age"] < event["parent_age"]
    tree = toytree.tree(truth["tree"])
    assert tree.ntips == 16 + depth
    assert len({n.split("__")[0] for n in rows}) == 16 - missing
    assert set(rows) == {
        n for n in tree.get_tip_labels() if n.split("__")[0] not in truth["missing"]
    }
    assert len(truth["fragments"]) == (len(rows) // 3 if partial else 0)
    for n, row in rows.items():
        ids = truth["sites"][n]
        assert len(row) == 3 * len(ids)
        assert len(set(i for i in ids if i >= 0)) == sum(i >= 0 for i in ids)
        if n in truth["fragments"]:
            a, b, size = truth["fragments"][n]
            assert 0 <= a < b <= size and b - a == len(ids) < size
    # Both descendant loci have independent branch histories. They still
    # share inherited site identities across the duplication breakpoint.
    siblings = [(n[:-1], n) for n in rows if n.endswith("__copyB")]
    assert len(siblings) >= 2
    assert all(rows[a] != rows[b] for a, b in siblings)
    assert any(
        set(truth["sites"][a]) & set(truth["sites"][b]) - {-1} for a, b in siblings
    )
    splits = _splits(tree, set(rows))
    groups = _clades(set(rows), event["stem"])
    assert len(groups) == 2 and groups <= splits
    assert len(splits) == len(rows) - 3


def test_one_surviving_secondary_is_unassessed():
    tips = {"R1__copy", "R2__copy", "R1__copyB", "D1__copy", "S1__copy"}
    assert not _clades(tips, "R")


def test_species_clustering_is_not_a_correct_duplication():
    tree = toytree.tree(
        "(((R1__copy,R1__copyB),(R2__copy,R2__copyB)),(O1__copy,O2__copy));"
    )
    tips = set(tree.get_tip_labels())
    assert not _clades(tips, "R") & _splits(tree, tips)


def test_count_pairs_involving_duplicates_and_fragments():
    from benchmarks.transfer.duplication_results import _insertion_context
    from benchmarks.transfer.indel_results import _ancestry

    rows = {n: "AAA" for n in ["R1__copy", "R1__copyB", "S2__copy", "D3__copy"]}
    truth = dict(
        sites={n: [4] for n in rows}, root_size=4, fragments={"S2__copy": [0, 1, 3]}
    )
    result = _insertion_context(rows, truth, _ancestry(rows, truth["sites"]), {1: 1})
    # Five of six pairs include at least one R1 copy. Three involve S2.
    assert result == dict(
        multi_insertions=5,
        multi_inserted=5,
        single_insertions=1,
        single_inserted=1,
        fragment_insertions=3,
        fragment_inserted=3,
    )


def test_disconnected_pairs_and_residue_labels():
    from benchmarks.transfer.paralog_codons import _connected, _pair_type

    seq = {"A": "TTT", "B": "TTT", "C": "GCA", "D": "GCA"}
    run = dict(start=1, end=1, copies=list(seq))
    assert not _connected(seq, run)
    assert _connected({n: "TTT" for n in seq}, run)
    assert _pair_type("TTT", "TTT") == "identical"
    assert _pair_type("TTT", "TTC") == "synonymous"
    assert _pair_type("TTT", "GCA") == "aa_difference"
