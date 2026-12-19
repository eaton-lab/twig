"""Read-only evidence packets and cumulative, bound proposal previews."""

import csv
import json
from argparse import Namespace

import pytest
from test_live_review import G1, G2, _args, _completed, _decide

from twig.cli.main import main
from twig.review.live import _LiveReview
from twig.review.packet import _cases, _outcome, _proposal
from twig.review.session import _history
from twig.utils import TwigError


def _read(path):
    return [json.loads(line) for line in path.read_text().splitlines()]


def test_packet_preview_cli_reads_session_without_changing_it(tmp_path):
    live = _LiveReview(_args(tmp_path))
    _completed(live.roots[G1], G1)
    live._refresh()
    _decide(live, G1, value="hold", reason="uncertain alignment")
    config = live.config.read_bytes(), live.config.stat().st_mtime_ns
    history = _history(live.db)
    packet = tmp_path / "packet"
    assert main(f"review packet -i {live.directory} -o {packet}") == 0
    families = list(csv.DictReader((packet / "families.tsv").open(), delimiter="\t"))
    assert [(r["family"], r["decision"]) for r in families] == sorted(
        [(G1, "hold"), (G2, "waiting")]
    )
    cases = _read(packet / "cases.jsonl")
    family = next(c for c in cases if c["scope"] == "inference")
    assert (
        family["family"] == G1
        and family["evidence"]["tree"]["status"] == "No gene tree supplied"
    )
    proposal = next(
        r
        for r in _read(packet / "proposals.template.jsonl")
        if r["case"] == family["id"]
    )
    proposal.update(
        action="baseline",
        reason="Inspect effect of releasing hold",
        evidence=["alignment"],
    )
    requests = tmp_path / "request.jsonl"
    requests.write_text(json.dumps(proposal) + "\n")
    preview = tmp_path / "preview"
    cmd = f"review preview -i {packet} --proposals {requests} -o {preview}"
    assert main(cmd) == 0
    (result,) = _read(preview / "preview.jsonl")
    assert (
        result["before"]["tree_ready"] is False
        and result["after"]["tree_ready"] is True
    )
    assert result["after"]["tips"] == 5 and result["proposals"] == [proposal]
    assert (live.config.read_bytes(), live.config.stat().st_mtime_ns) == config
    assert _history(live.db) == history
    assert not (live.directory / "published").exists()
    assert main(cmd) == 1  # immutable output
    for key, value in [
        ("packet", "stale"),
        ("case", "unknown"),
        ("evidence", ["unknown"]),
        ("reason", ""),
    ]:
        requests.write_text(json.dumps({**proposal, key: value}) + "\n")
        bad = tmp_path / ("bad-" + key)
        assert main(f"review preview -i {packet} --proposals {requests} -o {bad}") == 1
        assert not bad.exists()
    requests.write_text((json.dumps(proposal) + "\n") * 2)
    assert (
        main(
            f"review preview -i {packet} --proposals {requests} -o {tmp_path/'conflict'}"
        )
        == 1
    )
    with (packet / "cases.jsonl").open("a") as f:
        f.write("\n")
    assert (
        main(
            f"review preview -i {packet} --proposals {requests} -o {tmp_path/'tampered'}"
        )
        == 1
    )


def test_packet_reference_ties_use_native_loci_and_existing_representative_choices():
    from twig.seqlab.protein_identity import _encode

    ids = ["A__" + _encode(f"TRINITY_DN1_c0_g1_i{i}.p1") for i in (1, 2, 3)]
    a, b, c = ids
    item = dict(
        seqs=dict.fromkeys(ids, "ATG"),
        copies={p: {"assembly": "A"} for p in ids},
        overview=dict(
            flagged_ids=ids, tree_status="unassessed", issues=[], reference_loci={}
        ),
        tree=None,
        family=dict(
            selected_source="rows.fa",
            sha256="sha",
            decision="baseline",
            reason="passed",
        ),
        exceptions=[],
        terminal_intervals={},
        placements={},
        hits={},
        markers={},
        source_parents={},
        representatives=[dict(key="p", members=[a, b], reason="identical")],
    )
    _, group = list(_cases(G1, item, {}, "receipt", "version"))
    assert set(group["members"]) == set(ids)
    row = dict(
        action="representative",
        proposal="p",
        target=a,
        reason="same CDS and filtered row",
        evidence=["representatives"],
    )
    assert _proposal(group, row) == [("full", a, "include"), ("full", b, "exclude")]
    item.update(
        source_parents={
            p: dict(kind="gff", contig="chr", gene=f"g{i}") for i, p in enumerate(ids)
        },
        representatives=[],
    )
    _, *groups = list(_cases(G1, item, {}, "r", "v"))
    assert len(groups) == 3 and all(
        "representative" not in g["actions"] for g in groups
    )


def test_preview_rechecks_coverage_for_the_whole_batch():
    f = dict(
        family=G1,
        prior_gate="baseline",
        excluded=[],
        evidence={"gate": {"value": "baseline"}},
        roster=dict(a="A", a2="A", b="B", c="C", d="D", e="E"),
    )
    policy = {"coverage_groups": {"outgroup": {"min_samples": 1, "samples": ["A"]}}}
    outcome = _outcome(
        "digest", f, policy, [], {("full", "a"): "exclude", ("full", "a2"): "exclude"}
    )
    assert outcome["before"]["tree_ready"] and not outcome["after"]["tree_ready"]
    assert outcome["after"]["tips"] == 4 and outcome["after"]["coverage"]["failed"] == [
        "outgroup"
    ]
    assert f["excluded"] == []


def test_export_cannot_initialize_missing_session(tmp_path):
    from twig.review.packet import _packet

    session = tmp_path / "missing"
    with pytest.raises(TwigError, match="existing live review"):
        _packet(Namespace(session=session, groups=None, output=tmp_path / "out"))
    assert not session.exists()
