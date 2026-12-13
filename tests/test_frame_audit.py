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
