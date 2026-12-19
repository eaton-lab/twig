"""Test conservative, selection-only displacement of short internal gaps."""

import json

import pytest

from twig.cli.subcommands import get_parser_align
from twig.locus.annotation import _TABLE
from twig.seqlab.gap_placement import _shift
from twig.seqlab.insertion_boundaries import _resolve
from twig.seqlab.insertion_homology import _screen, _write_insertions
from twig.seqlab.local_homology import _read
from twig.utils import TwigError


def _rows(width=3, step=1):
    # A shifted gap should reunite the identical Phe or Phe-Lys pair.
    common = "TTCAAGGAT"[: 3 * abs(step)]
    return {
        n: "GCT" * 10
        + (common if n in "AB" and step < 0 else "")
        + (
            "---" * width
            if n in "AB"
            else (common + "CCA" * width if step > 0 else "CCA" * width + common)
        )
        + (common if n in "AB" and step > 0 else "")
        + "GCT" * 10
        for n in "ABCD"
    }


def _audit(rows, samples=None):
    return _screen(rows, samples or {n: n for n in rows}, shift=True)


@pytest.mark.parametrize(
    "width,step", [(1, 1), (2, -1), (3, 1), (4, -2), (7, 3), (1, 2)]
)
def test_shift_moves_one_gap_without_changing_residues(width, step):
    rows = _rows(width, step)
    audit = _audit(rows)
    assert audit["status"] == "shifted"
    assert audit == _audit(dict(reversed(list(rows.items()))))
    (item,) = audit["intervals"]
    assert item["shift"] == step and item["copies"] == ["A", "B"]
    for n, s in rows.items():
        after = _shift(s, n, audit, 3)
        assert len(after) == len(s) and after.replace("-", "") == s.replace("-", "")
        if n in "AB":
            assert after.index("---") == s.index("---") + 3 * step
        else:
            assert after == s
    assert _screen(rows, {n: n for n in rows})["status"] == "unchanged"


@pytest.mark.parametrize("value", ["NNN", "TAA", "!!A", "--T", "---"])
def test_shift_abstains_on_disrupted_copies(value):
    rows = _rows()
    rows["D"] = rows["D"][:33] + value + rows["D"][36:]
    assert _audit(rows)["status"] == "unchanged"


def test_short_flanks_low_support_and_repeats_are_not_resolved():
    rows = _rows()
    assert _audit({n: s[24:] for n, s in rows.items()})["status"] == "unchanged"
    assert _audit(rows, dict(A="A", B="B", C="A", D="D"))["status"] == "unchanged"
    assert _audit(rows, dict(A="A", B="B", C="C", D="C"))["status"] == "unchanged"
    assert (
        _audit({n: s.replace("CCA", "TTC") for n, s in rows.items()})["status"]
        == "unchanged"
    )
    assert _audit(_rows(width=8))["status"] == "unchanged"


def test_reject_competing_placements_and_inconsistent_sources():
    blocks = [dict(start=i, end=i + 4, shift=1) for i in (7, 4, 11)]
    _resolve(blocks, action="shift")
    assert all("shift" not in b for b in blocks)
    with pytest.raises(TwigError, match="disagrees"):
        _shift(_rows()["C"], "A", _audit(_rows()), 3)


def test_cli_and_masked_pair_keep_primary_unchanged(tmp_path):
    opts = get_parser_align().parse_args(
        ["-i", "prepared", "-o", "result", "--selection-insertions", "shift"]
    )
    assert opts.selection_insertions == "shift"
    rows = _rows()
    for kind in ("filtered", "selection"):
        aa, nt = [], []
        for n, s in rows.items():
            if kind == "selection" and n == "B":
                s = s.replace("TTC", "NNN")
            p = "".join(
                _TABLE.get(s[i : i + 3], "X" if s[i : i + 3] == "NNN" else "-")
                for i in range(0, len(s), 3)
            )
            aa.append(f">{n}\n{p}\n")
            nt.append(f">{n}\n{s}\n")
        (tmp_path / f"{kind}.nt.fa").write_text("".join(nt))
        (tmp_path / f"{kind}.aa.fa").write_text("".join(aa))
    before = {f: f.read_bytes() for f in tmp_path.iterdir()}
    audit = _write_insertions(tmp_path / "filtered", {"shift": True}, masked=True)
    assert audit["status"] == "shifted"
    assert audit == json.loads((tmp_path / "selection.insertions.json").read_text())
    assert (
        _read(tmp_path / "selection.insertions.nt.fa")["B"][30:42] == "NNN" + "---" * 3
    )
    assert _read(tmp_path / "selection.insertions.aa.fa")["B"][10:14] == "X---"
    assert all(f.read_bytes() == s for f, s in before.items())


def test_shift_abstains_on_equal_positive_gain_and_conflicting_paralog():
    rows = _rows()
    # The two neighboring placements reunite the same number of residues.
    tied = {
        n: "GCT" * 9
        + ("TTC" + "---" * 3 + "TTC" if n in "AB" else "CCATTC" + "CCA" + "TTCCCA")
        + "GCT" * 10
        for n in rows
    }
    (item,) = _audit(tied)["intervals"]
    assert item["reason"] == "ambiguous_placement"
    assert item["candidates"][0]["gain"] == item["candidates"][1]["gain"] > 0
    samples = {n: n for n in rows}
    duplicate = dict(rows, A2=rows["A"])
    outcome = _audit(duplicate, dict(samples, A2="A"))
    assert (
        outcome["intervals"][0]["candidates"]
        == _audit(rows)["intervals"][0]["candidates"]
    )
    duplicate["A2"] = rows["A"].replace("TTC", "CCA")
    assert _audit(duplicate, dict(samples, A2="A"))["status"] == "unchanged"


def test_shift_does_not_require_an_exact_amino_acid_match():
    # Even when amino acids differ throughout, the new nucleotide placement
    # can be favored by every copy on both sides of a well-anchored gap.
    rows = {
        n: "GCT" * 10
        + ("---" * 3 + "TCG" if n in "AB" else "TGGTCTCACGGC")
        + "GCT" * 10
        for n in "ABCD"
    }
    (item,) = _audit(rows)["intervals"]
    assert item["shift"] == 1
    bad = {n: (s if n in "AB" else "AAA" * 7 + s[21:]) for n, s in rows.items()}
    assert _audit(bad)["intervals"][0]["reason"] == "weak_flanks"


def test_disjoint_shifts_keep_stable_coordinates_and_modes_are_exclusive():
    rows = {n: s + _rows(step=-1)[n] for n, s in _rows().items()}
    report = _audit(rows)
    assert [b["shift"] for b in report["intervals"]] == [1, -1]
    assert _shift(rows["A"], "A", report, 3) == (
        "GCT" * 10 + "TTC" + "---" * 3 + "GCT" * 20 + "---" * 3 + "TTC" + "GCT" * 10
    )
    with pytest.raises(TwigError, match="separate comparisons"):
        _screen(rows, {n: n for n in rows}, shift=True, discontinuous=True)
