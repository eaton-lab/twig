"""Check that exploratory edits preserve the selected alignment and tip identities."""

from types import SimpleNamespace

import pytest

from twig.cli.subcommands import get_parser_align
from twig.seqlab import homology_preview as preview
from twig.seqlab.local_homology import _read
from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file

_LIMITS = SimpleNamespace(min_pair_overlap=10, min_retained_nt_length=25)
_CODONS = {"A": "GCA", "L": "CTG", "G": "GGT", "F": "TTT", "-": "---"}


def _source(root, label, rows):
    folder = root / label
    folder.mkdir()
    trial = {"coverage": "eligible"}
    for ext in ("aa", "nt"):
        path = folder / f"filtered.{ext}.fa"
        with path.open("w") as out:
            for name, residues in rows.items():
                sequence = (
                    residues if ext == "aa" else "".join(_CODONS[c] for c in residues)
                )
                out.write(f">{name}__p\n{sequence}\n")
        trial[ext + "_sha256"] = digest_file(path)
    return trial


def _inputs(root):
    primary = {n: "A" * 20 + "L" * 20 for n in "ABCDEF"}
    expanded = {
        n: "A" * 20 + ("GGG" if n in "AB" else "---") + "L" * 20 for n in primary
    }
    return {
        "configured": _source(root, "configured", primary),
        "skip-trimal": _source(root, "skip-trimal", expanded),
    }


def test_optional_modes():
    parser = get_parser_align()
    args = ["-i", "prepared", "-o", "aligned"]
    assert parser.parse_args(args).homology_preview is None
    for mode in preview.MODES:
        command = args + ["--adaptive-post", "--homology-preview", mode]
        assert parser.parse_args(command).homology_preview == mode
        with pytest.raises(SystemExit):
            parser.parse_args(command + ["--check-alignment-blocks"])


def test_insertion_coordinates_and_sources(tmp_path):
    trials = _inputs(tmp_path)
    out = tmp_path / "local"
    audit, trial = preview._preview(
        tmp_path, trials, "configured", {"homology_preview": "insertions"}, _LIMITS, out
    )
    assert audit["insertions"] == [
        dict(after=20, start=21, end=23, copies=["A__p", "B__p"])
    ]
    assert audit["columns"][19:24] == [
        ["primary", 20],
        ["skip-trimal", 21],
        ["skip-trimal", 22],
        ["skip-trimal", 23],
        ["primary", 21],
    ]
    for ext in ("aa", "nt"):
        src = f"filtered.{ext}.fa"
        assert _read(out / src) == _read(tmp_path / "skip-trimal" / src)
        assert trial[ext + "_sha256"] == digest_file(out / src)
        assert (
            digest_file(tmp_path / "configured" / src)
            == trials["configured"][ext + "_sha256"]
        )


def test_haplotypes_cannot_supply_independent_votes(tmp_path):
    trials = _inputs(tmp_path)
    policy = {"homology_preview": "insertions", "assembly_map": {"B": "A"}}
    audit, trial = preview._preview(
        tmp_path, trials, "configured", policy, _LIMITS, tmp_path / "local"
    )
    assert trial is None and audit["status"] == "unchanged"


def test_stale_or_ineligible(tmp_path):
    trials = _inputs(tmp_path)
    args = (
        tmp_path,
        trials,
        "configured",
        {"homology_preview": "insertions"},
        _LIMITS,
        tmp_path / "local",
    )
    trials["configured"]["coverage"] = "ineligible"
    assert preview._preview(*args)[0]["reason"] == "ineligible_primary"
    trials["configured"]["coverage"] = "eligible"
    (tmp_path / "skip-trimal" / "filtered.nt.fa").write_text("changed")
    with pytest.raises(TwigError, match="Changed skip-trimal"):
        preview._preview(*args)


def test_copy_mask_and_coverage(tmp_path):
    rows = {n: "A" * 39 + ("F" if n == "A" else "A") * 21 + "A" * 39 for n in "ABCDEF"}
    trials = {"configured": _source(tmp_path, "configured", rows)}
    args = (tmp_path, trials, "configured", {"homology_preview": "copies"})
    strict = SimpleNamespace(min_pair_overlap=10, min_retained_nt_length=10000)
    audit, trial = preview._preview(*args, strict, tmp_path / "short")
    assert trial is None and audit["reason"] == "preview_coverage"
    out = tmp_path / "local"
    audit, trial = preview._preview(*args, _LIMITS, out)
    assert set(audit["masks"]) == {"A__p"}
    nt, aa = preview._inputs(tmp_path, "local", {"local": trial})
    assert aa["A__p"][48] == "X" and nt["A__p"][144:147] == "NNN"
    assert aa["B__p"] == rows["B"] and set(nt) == {n + "__p" for n in rows}


@pytest.mark.parametrize(
    "pairs,support,trim", [(2, 0, False), (3, 2, False), (3, 1, True)]
)
def test_replicated_protection(monkeypatch, pairs, support, trim):
    block = dict(start=13, end=24, status="protected")
    monkeypatch.setattr(preview, "_scan_alignment", lambda *a, **kw: ([block], {}))
    monkeypatch.setattr(preview, "_refine_edges", lambda *a: (13, 24))
    monkeypatch.setattr(
        preview, "_block", lambda *a: {"status": "weak", "start": 13, "end": 24}
    )
    comparisons = [
        dict(aa_excess=0, nt_excess=0.2 if i < support else 0) for i in range(pairs)
    ]
    monkeypatch.setattr(
        preview, "_close_support", lambda *a: dict(pairs=pairs, comparisons=comparisons)
    )
    assert preview._cuts({}, {"A": "A" * 60}, {}, {}) == (
        set(range(12, 24)) if trim else set()
    )


def test_repeated_column_and_changed_tips_are_inconclusive(tmp_path):
    trials = _inputs(tmp_path)
    policy = {"homology_preview": "insertions"}
    args = (tmp_path, trials, "configured", policy, _LIMITS, tmp_path / "local")
    extra = tmp_path / "skip-trimal"
    for ext, tail in (("nt", "GCA"), ("aa", "A")):
        path = extra / f"filtered.{ext}.fa"
        rows = _read(path)
        # Duplicating the first column creates two equally valid source paths.
        path.write_text("".join(f">{k}\n{tail}{v}\n" for k, v in rows.items()))
        trials["skip-trimal"][ext + "_sha256"] = digest_file(path)
    audit, trial = preview._preview(*args)
    assert trial is None and audit["insertion_status"] == "ambiguous_projection"
    for ext in ("nt", "aa"):
        path = extra / f"filtered.{ext}.fa"
        path.write_text(path.read_text().replace(">A__p", ">Z__p"))
        trials["skip-trimal"][ext + "_sha256"] = digest_file(path)
    audit, trial = preview._preview(*args)
    assert trial is None and audit["insertion_status"] == "different_tips"


@pytest.mark.parametrize(
    "case",
    ["supported", "tie", "conflicting", "short", "same_assembly", "single_multi"],
)
def test_paralog_insertion_requires_independent_bilateral_winners(tmp_path, case):
    # Two copies per voucher. The competing sequence must be assessed on
    # exactly the sites used by the carrier, even when the rival is gappy.
    left, right = "A" * 20, "L" * 20
    other_left, other_right = "F" * 20, "F" * 20
    if case == "tie":
        other_left = left
    if case == "short":
        other_left = "-" * 12 + "F" * 8
    samples = {"Ar": "A", "Br": "B"}
    if case == "same_assembly":
        samples["B"] = "A"
    if case == "single_multi":
        samples.pop("Br")
    parts = {n: (left, right) for n in "ABCDEF"}
    parts.update(
        Ar=(other_left, other_right),
        Br=("F" * 20, right if case == "conflicting" else "F" * 20),
    )
    primary = {n: a + b for n, (a, b) in parts.items()}
    expanded = {
        n: a + ("GGG" if n in ("A", "B") else "---") + b for n, (a, b) in parts.items()
    }
    trials = {
        "configured": _source(tmp_path, "configured", primary),
        "skip-trimal": _source(tmp_path, "skip-trimal", expanded),
    }
    policy = {"homology_preview": "insertions", "assembly_map": samples}
    _, before = preview._preview(
        tmp_path, trials, "configured", policy, _LIMITS, tmp_path / "old"
    )
    assert before is None
    policy["homology_preview"] = "paralog-insertions"
    audit, trial = preview._preview(
        tmp_path, trials, "configured", policy, _LIMITS, tmp_path / "new"
    )
    assert (trial is not None) == (case == "supported")
    if trial:
        match = audit["insertions"][0]["flank_matches"][0]
        assert match["ids"] == ["A__p", "B__p"]
        assert all(
            match[s]["score"] > match[s]["competitor"] for s in ("left", "right")
        )
        assert _read(tmp_path / "new" / "filtered.nt.fa") == _read(
            tmp_path / "skip-trimal" / "filtered.nt.fa"
        )


def test_paralog_block_veto_never_introduces_a_cut():
    from twig.seqlab.paralog_flanks import _protect

    rows = {
        "A": "A" * 20 + "GL" * 8 + "L" * 20,
        "B": "A" * 20 + "GL" * 8 + "L" * 20,
        "Ar": "F" * 56,
    }
    nt = {n: "".join(_CODONS[x] for x in s) for n, s in rows.items()}
    blocks = [
        dict(start=21, end=36, status=s) for s in ("weak", "supported", "unassessed")
    ]
    _protect(rows, nt, {"A": "A", "B": "B", "Ar": "A"}, blocks)
    assert [b["status"] for b in blocks] == ["protected", "supported", "unassessed"]
    assert blocks[0]["reason"] == "paralog_flank_support"


def test_connected_rejects_two_independent_pairs(tmp_path):
    primary = {n: "A" * 18 + "L" * 18 for n in "ABCDEFGH"}
    intervals = {"A": "GGG", "B": "GGG", "C": "FFF", "D": "FFF"}
    expanded = {n: "A" * 18 + intervals.get(n, "---") + "L" * 18 for n in primary}
    trials = {
        "configured": _source(tmp_path, "configured", primary),
        "skip-trimal": _source(tmp_path, "skip-trimal", expanded),
    }
    policy = {"homology_preview": "paralog-insertions"}
    _, old = preview._preview(
        tmp_path, trials, "configured", policy, _LIMITS, tmp_path / "old"
    )
    assert old is not None
    policy["homology_preview"] = "connected-insertions"
    audit, trial = preview._preview(
        tmp_path, trials, "configured", policy, _LIMITS, tmp_path / "new"
    )
    assert trial is None and audit["status"] == "unchanged"
    assert audit["disconnected"] == [
        dict(start=19, end=21, after=18, copies=[n + "__p" for n in "ABCD"])
    ]
    assert not (tmp_path / "new").exists()


def test_connected_support_can_be_transitive():
    # Each neighboring pair differs by one residue of four. Endpoints fail
    # direct support, but all three carriers connect through the middle one.
    rows = {"A": "GCA" * 4, "B": "TTT" + "GCA" * 3, "C": "TTT" * 2 + "GCA" * 2}
    assert preview._connected(rows, ("C", "A", "B"), range(4))
    assert not preview._connected(rows, ("A", "C"), range(4))
    assert not preview._connected({"A": "GCG", "B": "GCA"}, ("A", "B"), [0])


def _disputed(tmp_path, mode, patterns):
    tmp_path.mkdir(exist_ok=True)
    rows = {n: "A" * 18 + middle + "L" * 18 for n, middle in zip("ABCDEF", patterns)}
    trial = _source(tmp_path, "configured", rows)
    out = tmp_path / "preview"
    before = (tmp_path / "configured/filtered.nt.fa").read_bytes()
    audit, proposal = preview._preview(
        tmp_path,
        {"configured": trial},
        "configured",
        {"homology_preview": mode},
        _LIMITS,
        out,
    )
    assert (tmp_path / "configured/filtered.nt.fa").read_bytes() == before
    assert proposal and audit["status"] == "advisory"
    nt = _read(out / "filtered.nt.fa")
    aa = _read(out / "filtered.aa.fa")
    assert set(nt) == set(aa) == {n + "__p" for n in rows}
    for n, s in aa.items():
        assert "".join({"X": "NNN", **_CODONS}[c] for c in s) == nt[n]
        for residue, src in zip(s, audit["primary_by_copy"][n], strict=True):
            if src is None:
                assert residue == "-"
            elif residue == "X":
                assert any(a <= src <= b for a, b in audit["masks"][n]["intervals"])
            else:
                assert residue == rows[n[0]][src - 1]
    return audit, aa


def test_per_copy_confidence_masks_without_changing_width(tmp_path):
    audit, aa = _disputed(tmp_path, "codon-confidence", ["GGGFFF"] * 4 + ["FFFGGG"] * 2)
    assert set(audit["masks"]) == {"E__p", "F__p"}
    assert audit["masks"]["E__p"]["intervals"] == [[19, 24]]
    assert aa["E__p"][18:24] == "XXXXXX"
    assert aa["A__p"][18:24] == "GGGFFF"


def test_bounded_realignment_preserves_residues(tmp_path):
    audit, aa = _disputed(
        tmp_path, "local-realign", ["GGGFFF---"] * 3 + ["---GGGFFF"] * 3
    )
    assert set(aa.values()) == {"A" * 18 + "GGGFFF" + "L" * 18}
    assert audit["windows"][0]["proposed_disagreement"] == 0
    assert audit["windows"][0]["realigned"]


def test_selection_mask_omits_only_residual_conflicts(tmp_path):
    patterns = ["GGGFFF"] * 2 + ["FFFGGG"] * 2 + ["GLLGFG"] * 2
    audit, aa = _disputed(tmp_path / "mask", "selection-mask", patterns)
    original, before = _disputed(tmp_path / "realign", "local-realign", patterns)
    assert audit["windows"][0]["realigned"]
    assert sum(r["omit"] for r in audit["windows"][0]["risks"]) == 1
    assert all(len(aa[n]) + 1 == len(before[n]) for n in aa)


def test_confidence_requires_three_independent_peer_samples():
    from twig.seqlab.codon_confidence import _votes

    block = {n: [0] for n in "ABCD"}
    expected = {(a, b): set() for a in block for b in block if a < b}
    peers = {n: [] for n in block}
    peers["A"] = [("B", "tax1"), ("C", "tax1"), ("D", "tax2")]
    assert list(_votes(block, expected, peers)) == [(0, {})]


@pytest.mark.parametrize(
    "mode", ["local-realign", "selection-mask", "codon-confidence"]
)
def test_masked_and_terminal_regions_are_protected(mode):
    from twig.seqlab.codon_confidence import _placements

    aa = {
        n: ("GGGFFF" if n in "AB" else "FFFGGG")
        + "AAA"
        + ("GGXFFF" if n in "AB" else "FFFGGG")
        + "AAAA"
        for n in "ABCDEF"
    }
    nt = {n: "".join({"X": "NNN", **_CODONS}[c] for c in row) for n, row in aa.items()}
    audit = {}
    mapping, masks = _placements(nt, aa, {n: n for n in aa}, mode, audit)
    assert not masks and not audit["windows"]
    assert all(cols == list(range(len(aa[n]))) for n, cols in mapping.items())
