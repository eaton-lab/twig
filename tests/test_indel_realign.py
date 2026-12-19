"""Regression checks for bounded expansion of the selection alignment."""

import json

import pytest

from twig.cli.subcommands import get_parser_align
from twig.locus.annotation import _TABLE
from twig.seqlab import indel_realign as ir
from twig.seqlab.codon_confidence import _path
from twig.seqlab.insertion_homology import _screen, _write_insertions
from twig.seqlab.local_homology import _read
from twig.utils import TwigError


def _rows():
    # A and D carry unique segments on opposite sides of two phenylalanines.
    # No fixed-width shift can pair both Phe residues while preserving order.
    return {
        n: "GCT" * 8
        + ("AAA" * 3 + "TTT" * 2 if n in "ABC" else "---" + "TTT" * 2 + "CCC" * 2)
        + "GCT" * 8
        for n in "ABCDEF"
    }


def _audit(rows, samples=None):
    return _screen(rows, samples or {n: n for n in rows}, realign=True)


def test_opposite_gaps_require_explicit_opt_in():
    a = [("AAA",)]
    b = [("CCC",)] * 3
    assert any(i is not None and j is not None for i, j in _path(a, b))
    for x, y in [(a, b), (b, a)]:
        path = _path(x, y, adjacent=True)
        assert len(path) == 4
        assert all((i is None) != (j is None) for i, j in path)


def test_realign_joins_shared_segment_and_retains_all_source_ordinals():
    rows = _rows()
    audit = _audit(rows)
    assert audit == _audit(dict(reversed(list(rows.items()))))
    assert audit["status"] == "realigned"
    assert audit["output_columns"] == 23
    (block,) = audit["intervals"]
    assert (
        block["start"],
        block["end"],
        block["output_start"],
        block["output_end"],
    ) == (9, 13, 9, 15)
    assert block["source_columns"]["A"] == [9, 10, 11, 12, 13, None, None]
    assert block["source_columns"]["D"] == [None, None, None, 10, 11, 12, 13]
    assert block["votes"]["favor"] == block["conventional"]["favor"] == 9
    assert _screen(rows, {n: n for n in rows})["status"] == "unchanged"
    for n, s in rows.items():
        moved = ir._project(s, n, audit, 3)
        assert moved[33:39] == "TTT" * 2
        assert moved[:24] == s[:24] and moved[-24:] == s[-24:]
        assert moved.replace("-", "") == s.replace("-", "")


def test_disjoint_windows_use_primary_coordinates_and_pad_absent_copy():
    rows = {n: s * 2 for n, s in _rows().items()}
    rows["extra"] = "---" * 42
    result = _audit(rows)
    assert [w["output_start"] for w in result["intervals"]] == [9, 32]
    assert result["output_columns"] == 46
    assert ir._project(rows["extra"], "extra", result, 3) == "---" * 46
    single = _audit(_rows())
    for n, s in _rows().items():
        assert ir._project(rows[n], n, result, 3) == 2 * ir._project(s, n, single, 3)


@pytest.mark.parametrize("marker", ["NNN", "TAA", "!AG", "--A"])
def test_unresolved_symbols_do_not_silently_disappear(marker):
    rows = _rows()
    rows["A"] = rows["A"][:27] + marker + rows["A"][30:]
    audit = _audit(rows)
    assert audit["status"] == "unchanged"
    assert audit["intervals"][0]["reason"] == "disrupted"


def test_missing_flanks_and_single_assembly_gap_evidence():
    rows = _rows()
    assert (
        _audit({n: s[18:] for n, s in rows.items()})["intervals"][0]["reason"]
        == "short_flanks"
    )
    assert (
        _audit(rows, dict(A="a", B="b", C="c", D="d", E="d", F="d"))["intervals"][0][
            "reason"
        ]
        == "unreplicated_gap"
    )
    rows["A"] = "---" * 8 + rows["A"][24:]
    assert _audit(rows)["intervals"][0]["reason"] == "partial_edge"


def test_agreement_weights_and_abstention(monkeypatch):
    original = {"x": [0, None], "y": [0, 1], "z": [0, 1]}
    proposal = {"x": [None, 0], "y": [0, 1], "z": [0, 1]}
    votes = ir._agreement(
        original,
        proposal,
        {("x", "y"): {(0, 0)}, ("x", "z"): {(0, 1)}},
        {"x": "X", "y": "Y", "z": "Y"},
    )
    assert votes == dict(gain=0, favor=0, oppose=0)
    monkeypatch.setattr(
        ir, "_agreement", lambda *args: dict(gain=7, favor=10, oppose=0)
    )
    assert _audit(_rows())["intervals"][0]["reason"] == "weak_support"


def test_complexity_limits_never_publish_an_edited_prefix(monkeypatch):
    rows = _rows()
    monkeypatch.setattr(ir, "_MAX_WORK", 550)
    audit = _audit({n: s * 2 for n, s in rows.items()})
    assert audit["reason"] == "work_limit" and audit["status"] == "unassessed"
    assert not audit["intervals"] and audit["columns"] == audit["output_columns"]
    monkeypatch.setattr(ir, "_MAX_TIPS", 5)
    assert _audit(rows)["reason"] == "profile_limit"


def test_conflicting_modes_and_stale_projection_are_rejected():
    rows = _rows()
    with pytest.raises(TwigError, match="separate comparison"):
        _screen(rows, {n: n for n in rows}, realign=True, shift=True)
    audit = _audit(rows)
    audit["intervals"][0]["source_columns"]["D"][3] = 11
    with pytest.raises(TwigError, match="codon order"):
        ir._project(rows["D"], "D", audit, 3)


@pytest.mark.parametrize("masked", [True, False])
def test_mask_and_aa_track_moved_triplets(tmp_path, masked):
    rows = _rows()
    for label in ["filtered", "selection"]:
        nts = []
        aas = []
        for n, s in rows.items():
            if label == "selection" and n == "D":
                s = s.replace("TTT", "NNN", 1)
            aa = "".join(
                _TABLE.get(s[i : i + 3], "-" if s[i : i + 3] == "---" else "X")
                for i in range(0, len(s), 3)
            )
            nts.append(f">{n} desc\n{s}\n")
            aas.append(f">{n} desc\n{aa}\n")
        (tmp_path / f"{label}.nt.fa").write_text("".join(nts))
        (tmp_path / f"{label}.aa.fa").write_text("".join(aas))
    before = {p: p.read_bytes() for p in tmp_path.iterdir()}
    audit = _write_insertions(tmp_path / "filtered", {"realign": True}, masked=masked)
    assert audit["method"] == "insertion-realign-v1"
    assert audit == json.loads((tmp_path / "selection.insertions.json").read_bytes())
    nt = _read(tmp_path / "selection.insertions.nt.fa")
    aa = _read(tmp_path / "selection.insertions.aa.fa")
    assert nt["D"][33:39] == ("NNNTTT" if masked else "TTTTTT")
    assert aa["D"][11:13] == ("XF" if masked else "FF")
    assert all(p.read_bytes() == v for p, v in before.items())
    assert "D desc" in (tmp_path / "selection.insertions.nt.fa").read_text()


def test_command_default_and_explicit_policy():
    parser = get_parser_align()
    args = ["-i", "prepared", "-o", "results"]
    assert not parser.parse_args(args).selection_insertions
    assert (
        parser.parse_args(
            args + ["--selection-insertions", "realign"]
        ).selection_insertions
        == "realign"
    )
