"""Peer evidence for changes in coding frame remains separate from the MSA."""

import random

import pytest

from twig.seqlab.align_settings import _resolve, _argv
from twig.seqlab.frame_audit import _audit_frames, _markers, _windows
from twig.utils import TwigError

DNA = "".join(
    random.Random(168).choices(
        "AGC GCT TGT GAG AAC TTT GGT GTC CTA CAA CCT".split(), k=140
    )
)
END = DNA[:300] + "G" + DNA[300:-1]
MID = DNA[:120] + DNA[121:180] + "A" + DNA[180:]


def _trial(query, *, same=False, aligned=None):
    records = {"a__1": DNA, "b__1": DNA, "q__1": query}
    evidence = {
        "a__1": {},
        "b__1": {"biological_taxon": "a" if same else "b"},
        "q__1": dict(
            flags=["alternative_frame_hit"],
            peers=[[t, t + "__1", i, 50] for i in (1, 2) for t in "ab"],
            alternate_frame=[[100, 417]],
        ),
    }
    return _audit_frames(records, evidence, {"q__1": aligned or query})["q__1"]


@pytest.mark.parametrize(
    "query,events", [(END, [(300, 2), (418, 1)]), (MID, [(120, 1), (179, 2)])]
)
def test_compensating_and_terminal(query, events):
    assert [
        (e["offset"], e["missing"]) for e in _trial(query)["supported_events"]
    ] == events
    assert not _trial(query, same=True)["supported_events"]
    assert not _trial(DNA)["supported_events"]


def test_audit_separates_observed_events():
    marked = END[:300] + "!!" + END[300:-2] + "!" + END[-2:]
    assert list(_markers("---" + marked)) == [(300, 2), (418, 1)]
    assert all(e["marked"] for e in _trial(END, aligned=marked)["supported_events"])
    assert not any(e["marked"] for e in _trial(END)["supported_events"])


def test_masked_regions():
    r = dict(retained_intervals=[[60, 150], [210, 300]], alternate_frame=[[110, 220]])
    assert _windows(r, 180) == [(0, 90), (90, 180)]
    with pytest.raises(TwigError):
        _windows(r, 200)


def test_profiles():
    assert "audit-frames" not in _resolve({}, preset="hybrid")["align-cds"]
    stages = {"align-cds": {"audit-frames": True}}
    assert "--audit-frames" in _argv(_resolve(stages, preset="hybrid")["align-cds"])
    with pytest.raises(TwigError):
        _resolve(stages, preset="macse")


def test_strong_pair_needs_three_taxa_and_same_copy():
    from twig.seqlab.frame_audit import _paired_intervals

    trial = _trial(END)
    events = trial["supported_events"]
    assert not trial["paired_intervals"]
    for e in events:
        e["peers"]["c"] = {"copy": "third", "matching_codons": 17}
    assert _paired_intervals(events) == [
        dict(start=301, end=418, taxa=["a", "b", "c"], both_marked=False)
    ]
    events[1]["peers"]["c"]["copy"] = "paralog"
    assert not _paired_intervals(events)


def test_changes_with_shared_postfilters(tmp_path):
    import hashlib
    import json
    from twig.seqlab.align_calibrate import _frame_changes

    base = tmp_path / "OG1"
    for i, text in enumerate(["A!!TGGAT!", "ATGGAT---"]):
        p = base / str(i) / "aligned.nt.fa"
        p.parent.mkdir(parents=True)
        p.write_text(f">a\n{text}\n")
        p.with_suffix(".fa.engine.json").write_text(
            json.dumps(
                dict(
                    input_sha256="test",
                    output_sha256=hashlib.sha256(p.read_bytes()).hexdigest(),
                )
            )
        )
        second = base / str(i + 2) / p.name
        second.parent.mkdir()
        second.symlink_to(p)
    target = tmp_path / "diff.tsv"
    assert _frame_changes(tmp_path, ["OG1"], list("0123"), target) == dict(
        standard_only=1
    )
    assert "[[0, 2], [4, 1]]" in target.read_text()
    p.write_text(">a\nATGGAG---\n")
    with pytest.raises(TwigError, match="Changed calibration"):
        _frame_changes(tmp_path, ["OG1"], list("01"), tmp_path / "bad.tsv")
