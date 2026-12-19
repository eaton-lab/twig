"""Exercise coverage and frame diagnostics on the chosen alignment attempt."""

import csv
import json
from io import StringIO

import pytest
from loguru import logger

from twig.seqlab.core_report import _core_report, _coverage
from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file


def _fixture(root):
    scratch = root / "summary"
    scratch.mkdir()
    (scratch / "families.tsv").write_text(
        "orthogroup\tstatus\tcoverage\tsha256\n"
        "OG1\tcompleted\tbelow_min_samples\t\n"
        "OG2\tdeferred\tunassessed\t\n"
        "OG3\ttimeout\tunassessed\t\n"
    )
    attempt = root / "attempts/retry"
    path = attempt / "twig-align/OG1/aligned.nt.fa.engine.json"
    path.parent.mkdir(parents=True)
    post = attempt / "twig-post/OG1/filtered.nt.fa"
    post.parent.mkdir(parents=True)
    post.write_text(
        ">A desc\natg---NNNTAA\n>B\nACCCTTGCT---\n>C\nGCTNNNGCN---\n>D\nCCC---AAANNN\n"
    )
    reviews = dict(
        route="macse",
        reason="unresolved_local_frame",
        macse="internal_partial_codon",
        markers=[dict(offset=3, missing=2, internal=True, overlaps_hit=True)],
        partial_codons_1based=[2],
    )
    placements = {
        "A desc": dict(placed_by="backbone", reason=None),
        "B": dict(
            placed_by="backbone",
            reason=None,
            frame_review=dict(route="original_frame", reason="discarded_isoforms_only"),
        ),
        "C": dict(
            placed_by="macse",
            reason=None,
            overlap=0.8,
            identity=0.9,
            frame_review=reviews,
        ),
        "D": dict(placed_by="addfragments", reason=None),
        "E": dict(placed_by="excluded", reason="low_overlap", overlap=0.2),
        "F": dict(placed_by="addfragments", reason=None),
    }
    flags = {
        name: ["alternative_frame_hit"] if "frame_review" in val else []
        for name, val in placements.items()
    }
    path.write_text(
        json.dumps(dict(used="core-first", flags=flags, placements=placements))
    )
    receipt = root / "twig-post/OG1/family.json"
    receipt.parent.mkdir(parents=True)
    # A stale first attempt must never supply the coverage for the selected retry.
    (receipt.parent / post.name).write_text("stale")
    receipt.write_text(
        json.dumps(
            dict(
                family=["OG1", "completed", "below_min_samples", 7, 4, "", ""],
                copies=[
                    [
                        "OG1",
                        x,
                        x,
                        "excluded" if x == "G" else "retained",
                        "retained" if x in "ABCD" else "excluded",
                    ]
                    for x in "ABCDEFG"
                ],
                files={str(p.relative_to(root)): digest_file(p) for p in (path, post)},
            )
        )
    )
    return scratch, path, post


def test_coverage_and_frame_decisions(tmp_path):
    scratch, engine, post = _fixture(tmp_path)
    before = digest_file(post)
    stream = StringIO()
    sink = logger.add(stream, level="WARNING")
    try:
        _core_report(tmp_path, scratch)
    finally:
        logger.remove(sink)
    assert "core 1, additions 1, tree-eligible 0" in stream.getvalue()
    assert digest_file(post) == before
    with (scratch / "core-audit.tsv").open() as f:
        rows = {r["protein_id"]: r for r in csv.DictReader(f, delimiter="\t")}
    assert list(rows) == list("ABCDEF")
    assert all(r["tree_eligible"] == "0" for r in rows.values())
    assert rows["A"]["engine_path"] == str(engine.relative_to(tmp_path))
    assert rows["A"]["post_coverage"] == "0.25"
    assert rows["B"]["frame_reason"] == "discarded_isoforms_only"
    assert rows["C"]["flags"] == "alternative_frame_hit"
    assert rows["C"]["overlap"] == "0.8" and rows["C"]["identity"] == "0.9"
    assert rows["C"]["macse"] == "internal_partial_codon"
    assert json.loads(rows["C"]["markers"])[0]["offset"] == 3
    assert rows["C"]["partial_codons_1based"] == "2"
    assert rows["D"]["post_coverage"] == "0.5"
    assert [r["low_coverage"] for r in rows.values()] == ["1", "0", "1", "0", "", ""]
    assert rows["E"]["placement_reason"] == "low_overlap"
    assert (
        rows["F"]["placed_by"] == "addfragments"
        and rows["F"]["post_status"] == "excluded"
    )


@pytest.mark.parametrize("index", [1, 2])
def test_stale_core_evidence(tmp_path, index):
    paths = _fixture(tmp_path)
    paths[index].write_text("changed")
    with pytest.raises(TwigError, match="invalid core-first evidence"):
        _core_report(tmp_path, paths[0])


@pytest.mark.parametrize("data", [">A\nATGC\n", ">A\nAAA\n>B\nAAAAAA\n", ">B\nATG\n"])
def test_invalid_final_alignment(tmp_path, data):
    post = tmp_path / "post.nt.fa"
    post.write_text(data)
    with pytest.raises(TwigError):
        _coverage(post, {"A"})
