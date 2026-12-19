"""Test selection-only separation, boundaries and evidence on synthetic fixtures."""

import json

import pytest

from benchmarks.transfer.selection_panel import _draw
from twig.cli.subcommands import get_parser_align
from twig.locus.annotation import _TABLE
from twig.seqlab import align, insertion_homology as ih
from twig.seqlab.insertion_boundaries import _resolve
from twig.seqlab.local_homology import _read
from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file


def _rows():
    # Synonymous changes in both flanks establish the two candidate groups.
    return {
        n: flank * 12 + block * 4 + flank * 12
        for n, flank, block in (
            ("A", "GCT", "TTC"),
            ("B", "GCT", "TTC"),
            ("C", "GCC", "AAG"),
            ("D", "GCC", "AAG"),
            ("E", "GCA", "---"),
            ("F", "GCT", "---"),
        )
    }


def _audit(rows):
    return ih._screen(rows, {n: n for n in rows})


def test_insertion_split_preserves_rows_and_flanking_coordinates():
    rows = _rows()
    audit = _audit(rows)
    (item,) = audit["intervals"]
    assert item["output_intervals"] == [[13, 16], [17, 20]]
    assert audit["output_columns"] == 32 and audit == _audit(
        dict(reversed(list(rows.items())))
    )
    for n, seq in rows.items():
        expanded = ih._expand(seq, n, audit, 3)
        assert expanded[:36] == seq[:36] and expanded[60:] == seq[48:]
        assert expanded[36:48] == ("TTC" * 4 if n in "AB" else "-" * 12)
        assert expanded[48:60] == ("AAG" * 4 if n in "CD" else "-" * 12)


@pytest.mark.parametrize(
    "problem",
    [
        "shared",
        "same_flanks",
        "truncated",
        "stop",
        "partial",
        "multicopy",
        "one_witness",
        "masked",
        "weak",
        "conflict",
    ],
)
def test_requires_both_lineages_and_flank_evidence(problem):
    rows = _rows()
    samples = {n: n for n in rows}
    if problem == "shared":
        rows = {n: s.replace("AAG", "TTC") for n, s in rows.items()}
    elif problem == "same_flanks":
        rows = {n: s.replace("GCC", "GCT") for n, s in rows.items()}
    elif problem == "truncated":
        rows["F"] = "---" * 16 + "GCT" * 12
    elif problem == "multicopy":
        samples["B"] = "A"
    elif problem == "one_witness":
        samples["F"] = "E"
    elif problem == "weak":
        rows["A"] = rows["A"].replace("TTC", "GAG")
    elif problem == "conflict":
        for n in "BC":
            rows[n] = rows[n][:48] + ("GCC" if n == "B" else "GCT") * 12
    else:
        rows["A"] = rows["A"].replace(
            "TTC", {"partial": "---", "stop": "TGA", "masked": "NNN"}[problem], 1
        )
    assert ih._screen(rows, samples)["status"] == "unchanged"


def test_two_intervals_and_size_limit(monkeypatch):
    rows = {n: s + s for n, s in _rows().items()}
    assert _audit(rows)["intervals"][1]["output_intervals"] == [[45, 48], [49, 52]]
    monkeypatch.setattr(ih, "_MAX_CELLS", 10)
    assert _audit(rows)["status"] == "unassessed"
    with pytest.raises(TwigError):
        _audit(dict(rows, A="ACT"))


@pytest.mark.parametrize("masked", [True, False])
@pytest.mark.parametrize("policy", ["boundaries", "discontinuous", "whole"])
def test_separate_exports_and_receipts(tmp_path, masked, policy):
    rows = _rows()
    if policy == "discontinuous":
        rows = _interrupted()
    for label in ("filtered", "selection"):
        for ext in ("nt", "aa"):
            text = ""
            for n, s in rows.items():
                if label == "selection" and n == "A":
                    s = s.replace("TTC", "NNN", 1)
                if ext == "aa":
                    s = "".join(
                        _TABLE.get(s[i : i + 3], "-" if s[i : i + 3] == "---" else "X")
                        for i in range(0, len(s), 3)
                    )
                text += f">{n} notes\n{s}\n"
            (tmp_path / f"{label}.{ext}.fa").write_text(text)
    before = {p: digest_file(p) for p in tmp_path.iterdir()}
    ih._write_insertions(tmp_path / "filtered", {policy: True}, masked=masked)
    doc = json.loads((tmp_path / "selection.insertions.json").read_bytes())
    assert doc["status"] == "separated"
    assert doc["method"] == f"insertion-{'homology' if policy=='whole' else policy}-v1"
    if policy == "discontinuous":
        assert len(doc["intervals"]) == 2 and doc["output_columns"] == 41
    assert all(digest_file(p) == sha for p, sha in before.items())
    for ext in ("nt", "aa"):
        path = tmp_path / f"selection.insertions.{ext}.fa"
        assert path.read_text().startswith(">A notes")
        assert digest_file(path) == doc["output_sha256"][ext]
        marker = "X" if ext == "aa" else "NNN"
        assert (marker in _read(path)["A"]) == masked
        assert _read(path)["A"].replace("-", "") == _read(
            tmp_path / f"{doc['source']}.{ext}.fa"
        )["A"].replace("-", "")


def test_cli_defaults_and_inheritance():
    p = get_parser_align()
    assert not p.parse_args(["-i", "in", "-o", "out"]).selection_insertions
    with pytest.raises(TwigError, match="inherit"):
        align.run_align(
            p.parse_args(["-o", "out", "--batch", "1", "--selection-insertions"])
        )


@pytest.mark.parametrize("rep", [0, 1])
def test_focal_challenge_matches_carriers_but_changes_ancestry(rep):
    _, _, truth = _draw(8934, "test", "positive", rep, focal=(75, 6))
    focus = set(truth["focal"]["sites"])
    hits = {n: set(s) & focus for n, s in truth["sites"].items()}
    assert {n for n, s in hits.items() if s} == {"F1", "F2", "F3", "F4"}
    assert hits["F1"] == hits["F2"] and hits["F3"] == hits["F4"]
    assert len(hits["F1"] & hits["F3"]) == (0 if rep else 6)


def _bounded(rows):
    return ih._screen(rows, {n: n for n in rows}, boundaries=True)


def _interrupted(left=4, right=4, *, shared=False):
    rows = {}
    for n, s in _rows().items():
        insert = s[36:39]
        # Carriers C and D lack the middle codon. Witnesses E and F
        # lack the entire interval and agree on its outer coordinates.
        middle = "CAG" if n in "AB" else "---"
        second = "GGT" if shared and n in "ABCD" else insert
        rows[n] = s[:36] + insert * left + middle + second * right + s[48:]
    return rows


def _pieces(rows):
    return ih._screen(rows, {n: n for n in rows}, discontinuous=True)


def test_discontinuous_checks_separate_runs_and_preserve_interruption():
    rows = _interrupted()
    assert _bounded(rows)["status"] == _audit(rows)["status"] == "unchanged"
    doc = _pieces(rows)
    assert doc == _pieces(dict(reversed(list(rows.items()))))
    first, last = doc["intervals"]
    assert (first["piece"], last["piece"]) == (1, 2)
    assert all(
        (x["gap_start"], x["gap_end"], x["pieces"]) == (13, 21, 2)
        for x in (first, last)
    )
    assert first["groups"] == last["groups"]
    assert first["output_intervals"] == [[13, 16], [17, 20]]
    assert last["output_intervals"] == [[22, 25], [26, 29]]
    for n, row in rows.items():
        out = ih._expand(row, n, doc, 3)
        assert out[60:63] == row[48:51]
        assert out[:36] == row[:36] and out[87:] == row[63:]
        assert out.replace("-", "") == row.replace("-", "")


@pytest.mark.parametrize(
    ("left", "right", "shared", "reasons"),
    [
        (3, 3, False, ["short_overlap", "short_overlap"]),
        (3, 4, False, ["short_overlap", "lineage_contrast"]),
        (4, 4, True, ["lineage_contrast", "insufficient_contrast"]),
        (4, 3, False, ["lineage_contrast", "short_overlap"]),
    ],
)
def test_discontinuous_never_pools_length_or_support(left, right, shared, reasons):
    doc = _pieces(_interrupted(left, right, shared=shared))
    assert [r["reason"] for r in doc["intervals"]] == reasons
    assert doc["output_columns"] - doc["columns"] == 4 * reasons.count(
        "lineage_contrast"
    )


def test_discontinuous_rejects_disruption_missing_overlap_and_repeated_samples():
    rows = _interrupted()
    disrupted = dict(rows, A=rows["A"].replace("CAG", "NNN"))
    assert _pieces(disrupted)["intervals"][0]["reason"] == "disrupted_block"
    samples = {**{n: n for n in rows}, "B": "A"}
    doc = ih._screen(rows, samples, discontinuous=True)
    assert [r["reason"] for r in doc["intervals"]] == ["repeated_carrier_assembly"] * 2
    disjoint = {
        n: s[:36] + (s[36:48] + "-" * 15 if n in "AB" else "-" * 15 + s[51:63]) + s[63:]
        for n, s in rows.items()
    }
    assert _pieces(disjoint)["status"] == "unchanged"
    assert "no_common_overlap" in {r["reason"] for r in _pieces(disjoint)["intervals"]}


@pytest.mark.parametrize("edge", ["GGT", "---"])
def test_common_core_spares_matching_and_unpaired_edges(edge):
    rows = {}
    for n, s in _rows().items():
        # Only the middle four columns should be separated. End bases
        # either match between clades or occur in just one of the two.
        left = "GGT" if n in "AB" else edge if n in "CD" else "---"
        rows[n] = s[:36] + left + s[36:]
    result = _bounded(rows)
    (item,) = result["intervals"]
    assert (item["gap_start"], item["gap_end"]) == (13, 17)
    assert item["overlap"] == [13 if edge == "GGT" else 14, 17]
    assert item["output_intervals"] == [[14, 17], [18, 21]]
    assert item["scores"] == ([-1] if edge == "GGT" else []) + [1] * 4
    assert result == _bounded(dict(reversed(list(rows.items()))))
    for n, seq in rows.items():
        moved = ih._expand(seq, n, result, 3)
        assert moved[:39] == seq[:39] and moved[63:] == seq[51:]
    original = _audit(rows)
    assert original["output_columns"] == (34 if edge == "GGT" else 29)


def test_boundary_abstains_on_weak_four_codon_split():
    rows = _rows()
    rows["B"] = rows["B"][:39] + "GAG" + rows["B"][42:]
    assert _audit(rows)["status"] == "separated"
    (item,) = _bounded(rows)["intervals"]
    assert item["scores"] == [1, -1, 1, 1]
    assert item["reason"] == "uncertain_boundary" and not item.get("split")


@pytest.mark.parametrize("invalid", ["---", "NNN", "TGA", "A!G"])
def test_boundary_does_not_bridge_a_gap_or_a_disruption(invalid):
    rows = {
        n: s[:48] + (invalid if n == "A" else s[36:39]) + s[36:]
        for n, s in _rows().items()
    }
    (item,) = _bounded(rows)["intervals"]
    assert item["reason"] == (
        "discontinuous_overlap" if invalid == "---" else "disrupted_block"
    )


def test_equal_scoring_blocks_and_overlapping_proposals_abstain():
    # A divergent stretch in just one carrier yields two equally supported
    # four-codon ends while the whole interval still passes the contrast gate.
    rows = {
        n: s[:48] + ("GAG" if n == "A" else s[36:39]) * 5 + s[36:]
        for n, s in _rows().items()
    }
    (item,) = _bounded(rows)["intervals"]
    assert item["scores"] == [1] * 4 + [-1] * 5 + [1] * 4
    assert item["reason"] == "uncertain_boundary"
    assert _bounded({n: s + s for n, s in _rows().items()})["intervals"][1][
        "output_intervals"
    ] == [[45, 48], [49, 52]]
    spans = [
        dict(start=a, end=b, split=True)
        for a, b in [(18, 22), (1, 6), (10, 14), (5, 10)]
    ]
    _resolve(spans)
    assert [i.get("split", False) for i in spans] == [False, False, False, True]
    assert all(i["reason"] == "overlapping_proposals" for i in spans[:3])


@pytest.mark.parametrize(
    ("challenge", "rep"),
    [("divergent", 0), ("unequal", 1), ("adjacent", 0), ("adjacent", 1)],
)
def test_challenge_truth_tracks_inherited_residues(challenge, rep):
    raw, true, history = _draw(
        778, "test", "control", rep, focal=(75, 6), challenge=challenge
    )
    info = history["focal"]
    assert raw == {n: s.replace("-", "") for n, s in true.items()}
    left, right = [set(history["sites"][n]) & set(info["sites"]) for n in ("F1", "F3")]
    assert len(left & right) == (0 if rep else 6)
    assert (2 <= abs(len(left) - len(right)) <= 4) == (challenge == "unequal")
    assert info["rate_multiplier"] == (6 if challenge == "divergent" else 1)
    assert bool(info["deleted"]) == (challenge == "adjacent")
    for site in info["deleted"]:
        for n in ("F1", "F2", "F3", "F4"):
            assert (site not in history["sites"][n]) == (n[1] in info["branch"])
