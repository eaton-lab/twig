"""Check uncertainty, coordinate tracing and independent anchor safeguards."""

import json
from pathlib import Path

import pytest
from twig.review.evidence import _markers
from twig.seqlab.anchor_consensus import _compare, _vote
from twig.seqlab.frame_table import (
    _baseline_frames,
    _events,
    _export_baseline,
    _write_frames,
)
from twig.seqlab.local_frame import _merge_paths
from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file


def test_disputed_sites_and_masks():
    audit = dict(
        supported_events=[
            dict(offset=3, missing=2, peers={"B": {}, "C": {}}, marked=False)
        ]
    )
    (event,) = _events("AAA---TGACCC", "---TGA", [[3, 6], [12, 18]], audit)
    assert (event["original_nt"], event["raw_codon"], event["filtered_codon"]) == (
        13,
        3,
        2,
    )
    assert not event["observed"]
    assert event["kind"] == "internal_partial"
    (event,) = _events("ATGCT!", "ATGNNN", [[0, 5]], {})
    assert event["kind"] == "terminal_padding"
    assert event["projection"] == "masked"
    (event,) = _events("ATGCT!", "NNN", [[0, 5]], {})
    assert event["filtered_codon"] is None
    assert event["projection"] == "removed_or_ambiguous"
    assert _events("ATGCT!", None, [[0, 5]], {})[0]["projection"] == "copy_excluded"


@pytest.mark.parametrize("prefix", ["", "attempts/abc/"])
def test_review_and_revision_pin_frame_table(tmp_path, prefix):
    group = "OG1"
    path = tmp_path / "twig-post" / group / "family.json"
    path.parent.mkdir(parents=True)
    dest = tmp_path / prefix / "twig-post" / group
    dest.mkdir(exist_ok=True, parents=True)
    pre, raw = tmp_path / "pre.fa", tmp_path / "raw.fa"
    ev = Path(str(pre) + ".homolog-blocks.json")
    pre.write_text(">A__1\nATGCC\n")
    raw.write_text(">A__1\nATGCC!\n")
    ev.write_text(
        json.dumps(dict(sequences={"A__1": dict(retained_intervals=[[3, 8]])}))
    )
    (dest / "filtered.nt.fa").write_text(">A__1\nATGNNN\n")
    engine = dict(
        input_sha256=digest_file(pre),
        output_sha256=digest_file(raw),
        pre_evidence_sha256=digest_file(ev),
        placements={"A__1": dict(placed_by="joint")},
        frame_audit=dict(copies={}),
    )
    pin = _write_frames(pre, raw, dest / "filtered", engine=engine)
    table = dest / pin["file"]
    record = dict(files={str(table.relative_to(tmp_path)): pin["sha256"]})
    path.write_text(json.dumps(record))
    view = _markers(tmp_path, group, 1, {})
    (event,) = view["A__1"]["Frame audit"]["events"]
    assert event["original_nt"] == 7 and event["filtered_codon"] == 2
    assert _baseline_frames(tmp_path, group, record)["sha256"] == pin["sha256"]
    dest = tmp_path / "baseline-frames.tsv"
    assert _export_baseline(
        tmp_path, {group: _baseline_frames(tmp_path, group, record)}
    ) == digest_file(dest)
    assert dest.read_text().splitlines()[1].startswith("OG1\tA__1\t")
    table.write_text("changed")
    with pytest.raises(TwigError):
        _markers(tmp_path, group, 1, {})
    with pytest.raises(TwigError):
        _baseline_frames(tmp_path, group, record)
    pre.write_text("changed")
    with pytest.raises(TwigError):
        _write_frames(pre, raw, dest / "filtered", engine=engine)


def test_agreement_at_msa_columns_and_lifting_after_addition():
    msa = {"a": "M-G", "b": "MAG", "c": "MAG"}
    paths = {
        "a": [(0, "ATG"), (None, "GCT"), (1, "GGA")],
        "b": [(0, "ATG"), (1, "GCT"), (2, "GGA")],
    }
    report = {}
    assert _vote(msa, paths, report) is None
    paths["c"] = paths["b"]
    path = _vote(msa, paths, report)
    assert report["changed_codons"] == 1
    assert report["disputed_offsets"] == [3]
    projected = {
        "a": "ATG------GGA",
        "b": "ATG---GCTGGA",
        "c": "ATG---GCTGGA",
        "other": "ATGTTTGCTGGA",
    }
    assert _merge_paths(projected, {"q": (tuple(msa), path)})["q"] == "ATG---GCTGGA"


def test_same_assembly_or_query_never_makes_a_quorum():
    anchors = dict(a="MAG", b="MAG", c="MAG")
    report = {}
    assert (
        _compare(
            anchors,
            anchors,
            dict.fromkeys(anchors, 5),
            "ATGGCTGGA",
            [],
            dict(a="A", b="B", c="B", q="A"),
            "q",
            1000,
            lambda *_: [(0, "ATG"), (1, "GCT"), (2, "GGA")],
            report,
        )
        is None
    )
    assert report["decision"] == "insufficient_anchors"
    assert len(report["anchors"]) == 1
