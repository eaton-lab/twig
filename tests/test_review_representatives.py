"""Exact-CDS proposals distinguish tree duplicates from trimming artifacts."""

import pytest

from twig.review.representatives import _representative_events, _representatives
from twig.utils import TwigError


def _family():
    a, b = ("TRINITY_DN1_c0_g1_i1.p1", "TRINITY_DN1_c0_g1_i2.p1")
    return dict(
        copies={p: {"assembly": "voucher"} for p in (a, b)},
        source_parents={
            p: {"kind": "assembler", "contig": "", "gene": str(i)}
            for i, p in enumerate((a, b))
        },
        seqs=dict.fromkeys((a, b), "ATG"),
        overview={"flagged_ids": [a, b], "reference_loci": {"flags": {}}},
        markers={p: {"Original CDS": {"unambiguous_sha256": "same"}} for p in (a, b)},
        placements={
            p: {"chrom": "chr1", "strand": "+", "gstart": "40", "gend": "99"}
            for p in (a, b)
        },
        exceptions=[],
    )


def test_proposal_uses_spans_and_only_targets_verified_members():
    family = _family()
    a, b = family["seqs"]
    proposals = _representatives(family, {}, {(b, "chr1", "+"): 500})
    assert proposals[0]["members"] == [b, a]
    event = {"target": b, "proposal": proposals[0]["key"]}
    assert [
        (r["target"], r["value"])
        for r in _representative_events("OG1", event, proposals)
    ] == [(b, "include"), (a, "exclude")]
    for invalid in [dict(event, target="other"), dict(event, proposal="old")]:
        with pytest.raises(TwigError):
            _representative_events("OG1", invalid, proposals)
    assert not _representatives(family, {"full": {b: {"value": "include"}}}, {})


@pytest.mark.parametrize(
    "conflict", ["cds", "row", "unverified", "assembly", "locus", "split", "ends"]
)
def test_proposal_requires_matching_sequences_and_compatible_evidence(conflict):
    f = _family()
    _, b = f["seqs"]
    if conflict == "cds":
        f["markers"][b]["Original CDS"]["unambiguous_sha256"] = "different"
    elif conflict == "row":
        f["seqs"][b] = "ATN"
    elif conflict == "unverified":
        f["markers"][b].clear()
    elif conflict == "assembly":
        f["copies"][b]["assembly"] = "another"
    elif conflict == "locus":
        f["placements"][b].update(gstart="200", gend="250")
    elif conflict == "split":
        f["placements"][b]["split_flag"] = "split"
    else:
        f["terminal_intervals"] = {b: [{"decision": "uncertain"}]}
    assert not _representatives(f, {}, {})


def _reference_family():
    family = _family()
    a, b = family["seqs"]
    family["markers"][b]["Original CDS"]["unambiguous_sha256"] = "other"
    for index, p in enumerate((a, b)):
        family["placements"][p].update(
            parent=str(index),
            parent_type="assembler",
            source_pair="consistent",
            source_extraction="consistent",
            disposition="concordant_unique",
            near_loci="gene1",
            gene="gene1",
            protein="protein1",
            split_flag="",
            reference_exception="0",
            transcript_genes="gene1",
            aa_start=0,
            aa_end=90 - index * 10,
            aa_target_len=100,
        )
    return family


def test_reference_approval_is_directional_and_records_tree_only_basis():
    f = _reference_family()
    a, b = f["seqs"]
    (proposal,) = _representatives(f, {}, {})
    assert proposal["members"] == [a, b]
    assert "90.0% versus 80.0%" in proposal["reason"]
    event = {"proposal": proposal["key"], "target": a}
    result = _representative_events("OG1", event, [proposal])
    assert [(r["target"], r["scope"], r["value"]) for r in result] == [
        (a, "full", "include"),
        (b, "full", "exclude"),
    ]
    assert all("Full CDSs differ" in r["reason"] for r in result)
    with pytest.raises(TwigError):
        _representative_events("OG1", dict(event, target=b), [proposal])
    f["placements"][a]["aa_end"] = 95
    with pytest.raises(TwigError):
        _representative_events("OG1", event, _representatives(f, {}, {}))
    assert not _representatives(f, {"full": {b: {"value": "include"}}}, {})


@pytest.mark.parametrize(
    "changes",
    [
        {"transcript_genes": "gene2"},
        {"reference_exception": "1"},
        {"aa_start": 10, "aa_end": 99},
        {"aa_end": 81},
        {"gene": "gene2"},
        {"protein": "other"},
        {"parent": "0"},
        {"disposition": "competing_protein_loci"},
        {"split_flag": "split"},
        {"source_pair": "unassessed"},
        {"aa_target_len": 101},
        {"aa_end": ""},
    ],
)
def test_reference_ties_abstain_on_incomplete_or_contradictory_evidence(changes):
    f = _reference_family()
    _, b = f["seqs"]
    f["placements"][b].update(changes)
    assert not _representatives(f, {}, {})


def test_reference_ties_require_other_copy_corroboration_and_no_independent_warning():
    f = _reference_family()
    _, b = f["seqs"]
    f["placements"][b]["disposition"] = "protein_only_or_ambiguous_genome"
    assert _representatives(f, {}, {})
    f["placements"][b]["transcript_genes"] = ""
    assert not _representatives(f, {}, {})
    del f["placements"][b]["transcript_genes"]
    assert not _representatives(f, {}, {})
    f["placements"][b]["transcript_genes"] = "gene1"
    f["terminal_intervals"] = {b: [{"decision": "uncertain"}]}
    assert not _representatives(f, {}, {})
