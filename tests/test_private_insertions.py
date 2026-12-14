"""Verify opt-in compaction, evidence coordinates and conservative placement."""

import hashlib
import json
import random

import pytest
from twig.cli.subcommands import get_parser_align_cds
from twig.seqlab.align_settings import _argv, _grid, _resolve
from twig.seqlab.frame_table import _events
from twig.seqlab.local_frame import _check_paths, _merge_paths
from twig.seqlab.private_insertions import _restore_private, _source_positions
from twig.utils import TwigError


def test_policy_validation_and_default():
    grid = _grid(
        [
            "align-cds.enrichment-method=independent-local",
            "align-cds.insertion-policy=all,shared,checked",
        ]
    )
    original = _resolve(
        {"align-cds": {"enrichment-method": "independent-local"}}, preset="hybrid"
    )
    assert grid["profile-01"] == original
    assert "insertion-policy" not in original["align-cds"]
    for profile, policy in zip(
        grid.values(), ("all", "shared", "checked"), strict=True
    ):
        args = get_parser_align_cds().parse_args(
            ["-i", "a", "-o", "b", *_argv(profile["align-cds"])]
        )
        assert args.insertion_policy == policy
    for invalid in ["unknown", "shared", "checked"]:
        with pytest.raises(TwigError, match="insertion-policy"):
            _grid(["align-cds.insertion-policy=" + invalid])


def test_reject_changed_private_codon_even_without_marker():
    ledger = [dict(compact_nt=3, expanded_nt=3, start_nt=3, end_nt=6, sequence="ACT")]
    digest = hashlib.sha256(b"GCTACTTTC").hexdigest()
    args = ("GCTTTC", None, [(0, 9)], {})
    assert _events(*args, ledger, expected_sha256=digest) == []
    for changed in [[], [dict(ledger[0], sequence="ACG")]]:
        with pytest.raises(TwigError, match="pretrimmed CDS"):
            _events(*args, changed, expected_sha256=digest)


def test_compact_roundtrip_with_frames_and_original_intervals():
    path = [
        (None, "CGT"),
        (0, "ATG"),
        (None, "A!!"),
        (None, "CAA"),
        (None, "TAA"),
        (None, "NNN"),
        (None, "GGG"),
        (1, "CT!"),
        (None, "TCT"),
    ]
    ledger = {}
    rows = _merge_paths({"A": "ATGCTG"}, {"B": ("A", path)}, private=ledger)
    assert rows["B"] == "ATGA!!TAANNNCT!"
    entries = ledger["B"]
    restored = _restore_private(rows["B"], entries, annotate=True)
    assert restored == "".join(c for _, c in path)
    assert [(e["start_nt"], e["end_nt"]) for e in entries] == [
        (0, 3),
        (7, 10),
        (16, 19),
        (21, 24),
    ]
    assert list(_source_positions(rows["B"], entries)) == [
        3,
        4,
        5,
        6,
        10,
        11,
        12,
        13,
        14,
        15,
        19,
        20,
    ]
    audit = {"supported_events": [{"offset": 7, "missing": 1, "marked": False}]}
    events = _events(rows["B"], rows["B"], [(0, 9), (15, 30)], audit, entries)
    assert [(e["original_nt"], e["pretrim_nt"], e["raw_codon"]) for e in events] == [
        (7, 7, 2),
        (8, 8, None),
        (26, 20, 5),
    ]
    assert events[1]["projection"] == "private_insertion"
    entries[-1]["start_nt"] += 1
    with pytest.raises(TwigError, match="offset"):
        _events(rows["B"], None, [(0, 24)], {}, entries)


def test_shared_is_exact_projection_of_uncompressed_rows(tmp_path):
    rng = random.Random(431)
    for trial in range(20):
        base = {"a": "ATG---TTTGGC", "b": "ATGCATTTTGGC"}
        paths = {}
        for q in range(9):
            path = []
            for i in range(4):
                for _ in range(rng.randrange(4)):
                    path.append(
                        (None, rng.choice(("CCC", "CGT", "CTA", "A!!", "NCA", "TGA")))
                    )
                path.append((i, "AGC"))
            paths[str(q)] = ("b", path)
        original = _merge_paths(base, paths, local_work=tmp_path)
        ledger = {}
        retained = _merge_paths(base, paths, local_work=tmp_path, private=ledger)
        assert retained.keys() == original.keys()
        # Reinflate even the gaps on other copies to check the entire original MSA.
        events = sorted(
            (ev["compact_nt"], ev["expanded_nt"], n, ev["sequence"])
            for n, lst in ledger.items()
            for ev in lst
        )
        for name, row in retained.items():
            expanded = row
            for pos, _, target, seq in reversed(events):
                expanded = (
                    expanded[:pos]
                    + (seq if name == target else "-" * len(seq))
                    + expanded[pos:]
                )
            assert expanded == original[name]
            orig = _restore_private(row, ledger.get(name), annotate=True)
            assert orig.replace("-", "") == original[name].replace("-", "")


def test_checked_routes_only_conflicts():
    names = ["protected", "spurious", "missing", "weak", "ok"]
    plan = {
        n: dict(
            route="independent",
            defects=[],
            weak_competition=False,
            local_frame=dict(
                identity=0.2 if n == "weak" else 0.8,
                paired=15,
                partial_codons=int(n == "spurious"),
            ),
        )
        for n in names
    }
    flags = {n: [] for n in names}
    flags["protected"] = ["user_designated_uncertain"]
    flags["missing"] = ["alternative_frame_hit"]
    paths = {n: ("a", [(i, "ATG") for i in range(16)]) for n in names}
    paths["spurious"][1][1:4] = [(None, "GCA"), (2, "CA!"), (3, "T!!")]
    plan["spurious"]["local_frame"]["partial_codons"] = 2
    _check_paths(paths, plan, flags)
    assert list(paths) == ["ok"]
    assert plan["spurious"]["local_frame"]["proposed_markers"] == [
        {"offset": 6, "missing": 1},
        {"offset": 8, "missing": 2},
    ]
    assert plan["missing"]["local_frame"]["proposed_markers"] == []
    assert "proposed_markers" not in plan["ok"]["local_frame"]
    assert [plan[n]["local_reason"] for n in names[:-1]] == [
        "protected_copy",
        "frame_conflict",
        "frame_conflict",
        "weak_anchor",
    ]
    assert all(plan[n]["route"] == "macse" for n in names[:-1])


def test_ledger_keeps_shared_variant_and_separates_private_copy():
    paths = {
        n: ("a", [(0, "GCT"), (None, s), (1, "TTC")])
        for n, s in [("x", "ACT"), ("y", "ACT"), ("z", "TCG")]
    }
    ledger = {}
    result = _merge_paths({"a": "GCTTTC"}, paths, private=ledger)
    assert result["x"] == result["y"] == "GCTACTTTC"
    assert result["z"] == "GCT---TTC"
    assert set(ledger) == {"z"}
    assert _restore_private(result["z"], ledger["z"], annotate=True) == "GCT---TCGTTC"
    assert (
        _restore_private(result["z"], json.loads(json.dumps(ledger["z"])))
        == "GCT---TCGTTC"
    )
