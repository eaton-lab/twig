"""Rescue evidence may route a candidate for review without admitting it."""

import csv

import pytest

from twig.review.evidence import _check, _pin
from twig.review.overview import _archived_record, _overview
from twig.review.rescues import _attach_rescues
from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file


@pytest.fixture
def rescue_fit(tmp_path):
    # Use a noncanonical path to ensure the snapshot pins the actual inferred fit.
    fit = tmp_path / "fit"
    fit.mkdir()
    (tmp_path / "run.json").write_text('{"status":"completed"}')
    tree = fit / "original.nwk"
    tree.write_text("((A:0.1,B:0.1):0.2,C:0.1,D:1);")
    alignment = fit / "reviewed.nt.fa"
    alignment.write_text(
        "".join(
            f">{pid}\n{codon*50}\n"
            for pid, codon in zip("ABCD", ["GCG", "GCG", "GCG", "TTT"])
        )
    )
    sha = digest_file(alignment)
    common = dict(
        orthogroup="OG1",
        decision="alternative",
        alignment_sha256=sha,
        tree_sha256=digest_file(tree),
    )
    roster = {
        pid: dict(
            assembly=pid, baseline_status="excluded" if pid == "D" else "retained"
        )
        for pid in "ABCD"
    }
    ledgers = {
        "trees.tsv": [
            dict(common, status="completed", tips=4, tree="fit/original.nwk")
        ],
        "copies.tsv": [
            dict(common, protein_id=p, in_inferred_tree=True, **r)
            for p, r in roster.items()
        ],
    }
    for name, records in ledgers.items():
        with (tmp_path / name).open("w") as stream:
            writer = csv.DictWriter(stream, records[0], delimiter="\t")
            writer.writeheader()
            writer.writerows(records)
    item = dict(
        family=dict(sha256="", selected_source=""),
        copies=roster,
        seqs={},
        tree=None,
        markers={},
        exceptions=[
            dict(
                protein_id="",
                trigger="below_min_samples",
                candidate_alignment_sha256=sha,
            )
        ],
    )
    return {"OG1": item}, sha, tree


def test_trial_provenance_and_priority(rescue_fit, tmp_path):
    families, sha, tree = rescue_fit
    item = families["OG1"]
    pins = {}
    for _ in range(2):
        _attach_rescues(families, tmp_path, pins, _pin, {"OG1"}, diagnostic=True)
    [row] = item["rescue_screen"]
    assert (row["warning"], row["alignment_role"]) == (
        "priority_review",
        "candidate only",
    )
    assert _overview(item, False)["flagged_ids"] == ["D"]
    assert str(tree) in pins
    record = _archived_record(dict(families=families, pins=pins), "OG1", "D", {})
    assert (record["stage"], record["sha256"], record["sequence"]) == (
        "Nominated rescue alignment",
        sha,
        "TTT" * 50,
    )
    assert item["seqs"] == {} and item["family"]["sha256"] == ""
    tree.write_text(tree.read_text() + "\n")
    with pytest.raises(TwigError, match="modified"):
        _check(pins)


def test_only_admit_matching_candidate_and_roster(rescue_fit, tmp_path):
    families, sha, _ = rescue_fit
    item = families["OG1"]
    with pytest.raises(TwigError, match="selected or nominated"):
        _attach_rescues(families, tmp_path, {}, _pin, {"OG1"})
    item["exceptions"][0]["candidate_alignment_sha256"] = "stale"
    with pytest.raises(TwigError, match="selected or nominated"):
        _attach_rescues(families, tmp_path, {}, _pin, {"OG1"}, diagnostic=True)
    item["family"]["sha256"] = sha
    _attach_rescues(families, tmp_path, {}, _pin, {"OG1"})
    assert item["rescue_screen"][0]["alignment_role"] == "selected"
    item["copies"]["D"]["assembly"] = "unrelated"
    with pytest.raises(TwigError, match="original copy roster"):
        _attach_rescues(families, tmp_path, {}, _pin, {"OG1"})


def test_exclusions_use_only_pinned_family_attempt(tmp_path):
    import json
    from twig.review.overview import _exclusion_events

    receipt = tmp_path / "twig-post/OG1/family.json"
    receipt.parent.mkdir(parents=True)
    log = tmp_path / "attempts/retry/twig-pre/OG1/pre.nt.fa.provenance/run/events.jsonl"
    log.parent.mkdir(parents=True)
    events = [
        dict(action="exclude", stage="isoform", sequence_id="i2", selected="i1"),
        dict(
            action="exclude",
            stage="min_length",
            sequence_id="i1",
            observed=17,
            threshold=20,
        ),
        dict(action="metrics", stage="isoform_grouping"),
    ]
    log.write_text("".join(json.dumps(e) + "\n" for e in events))
    receipt.write_text(
        json.dumps({"files": {str(log.relative_to(tmp_path)): digest_file(log)}})
    )
    pins = {str(receipt): digest_file(receipt)}
    reasons = _exclusion_events(receipt, pins)
    assert set(reasons) == {"i1", "i2"}
    assert reasons["i2"][0]["selected"] == "i1"
    assert reasons["i1"][0]["stage"] == "min_length"
    assert reasons["i2"][0]["line"] == 1
    assert _exclusion_events(None, {}) == {}
    log.write_text("{}")
    with pytest.raises(TwigError, match="modified"):
        _exclusion_events(receipt, pins)
