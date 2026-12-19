"""Regression cases for the opt-in check of recovered codon blocks."""

import pytest
from twig.cli.subcommands import get_parser_align
from twig.seqlab.align import run_align
from twig.seqlab.local_homology import _block, _check_blocks
from twig.utils import TwigError


def _inputs(root, *, matched=False, repeated=False):
    aa = ["ATGLVPQKIEFR", "LKQIEFTAVPGR", "RAIFTELPGVKQ"]
    if matched:
        aa = aa[:1] * 3
    codons = dict(
        zip(
            "ATGLVPQKIEFR",
            "GCT ACT GGT CTT GTT CCT CAA AAA ATT GAA TTT CGT".split(),
            strict=True,
        )
    )
    for name in ("configured", "skip-trimal"):
        folder = root / name
        folder.mkdir()
        with (folder / "filtered.nt.fa").open("w") as nt, (
            folder / "filtered.aa.fa"
        ).open("w") as protein:
            for t, seq in zip("ABC", aa, strict=True):
                value = "M" + (seq if name == "skip-trimal" else "") + "W"
                if repeated:
                    value = "M" * len(value)
                bases = "".join({**codons, "M": "ATG", "W": "TGG"}[a] for a in value)
                print(f">{t}__id\n{bases}", file=nt)
                print(f">{t}__id\n{value}", file=protein)
    return {name: {"coverage": "eligible"} for name in ("configured", "skip-trimal")}


def test_opt_in_requires_adaptive(tmp_path):
    parser = get_parser_align()
    args = parser.parse_args(["-i", "in", "-o", str(tmp_path)])
    assert not args.check_recovered_blocks
    args.check_recovered_blocks = True
    with pytest.raises(TwigError, match="requires --adaptive-post"):
        run_align(args)


def test_weak_and_supported(tmp_path):
    trials = _inputs(tmp_path)
    chosen, report = _check_blocks(tmp_path, {}, trials, "skip-trimal")
    assert chosen == "configured"
    assert report["status"] == "veto"
    (block,) = report["blocks"]
    assert (block["start"], block["end"]) == (2, 13)
    assert block["status"] == "weak"
    trials["configured"]["coverage"] = "below_min_samples"
    assert _check_blocks(tmp_path, {}, trials, "skip-trimal")[0] == "skip-trimal"


def test_supported_retained_and_duplicate_samples_do_not_vote_twice(tmp_path):
    trials = _inputs(tmp_path, matched=True)
    chosen, report = _check_blocks(tmp_path, {}, trials, "skip-trimal")
    assert chosen == "skip-trimal" and report["status"] == "supported"
    chosen, report = _check_blocks(
        tmp_path, {"assembly_map": {"A": "B"}}, trials, "skip-trimal"
    )
    assert chosen == "skip-trimal" and report["status"] == "unassessed"


def test_ambiguous_columns_do_not_trigger_veto(tmp_path):
    trials = _inputs(tmp_path, repeated=True)
    chosen, report = _check_blocks(tmp_path, {}, trials, "skip-trimal")
    assert chosen == "skip-trimal" and report["reason"] == "ambiguous_column_map"


def test_invariant_composition_is_uninformative_and_missing_residues_do_not_count():
    rows = {"a": "A" * 12, "b": "A" * 12, "c": "A" * 12}
    samples = {name: name for name in rows}
    result = _block(rows, samples, 1, 12)
    assert result["excess"] == 0 and result["status"] == "unassessed"
    rows["a"] = "A" * 10 + "X!"
    assert _block(rows, samples, 1, 12)["status"] == "unassessed"


def test_misaligned_translation_rejected(tmp_path):
    trials = _inputs(tmp_path)
    (tmp_path / "skip-trimal/filtered.aa.fa").write_text(">X\nAA\n")
    with pytest.raises(TwigError, match="Mismatched"):
        _check_blocks(tmp_path, {}, trials, "skip-trimal")


def test_local_mask_preserves_all_other_codons_and_rejects_changed_input():
    from twig.seqlab.local_homology import _masked_rows

    rows = {"a": "AT!GAA---TAAGGA", "b": "TTTGCNCTA---CCT"}
    mask = {"width": 15, "sha256": "fixed", "intervals": [[2, 2], [5, 5]]}
    assert _masked_rows(rows, mask, "fixed") == {"a": "AT!---TAA", "b": "TTTCTA---"}
    with pytest.raises(TwigError, match="edge alignment"):
        _masked_rows(rows, mask, "changed")
    for intervals in ([[0, 1]], [[2, 6]], [[1, 5]], [[2, 4], [4, 5]], [[2, 1]]):
        with pytest.raises(TwigError, match="Recovered block|recovered block"):
            _masked_rows(rows, dict(mask, intervals=intervals), "fixed")


def test_full_scan_requires_opt_in(tmp_path):
    parser = get_parser_align()
    args = parser.parse_args(["-i", "input", "-o", str(tmp_path)])
    assert not args.check_alignment_blocks
    args.check_alignment_blocks = True
    with pytest.raises(TwigError, match="requires --adaptive-post"):
        run_align(args)
    with pytest.raises(SystemExit):
        parser.parse_args(
            [
                "-i",
                "input",
                "-o",
                str(tmp_path),
                "--adaptive-post",
                "--check-recovered-blocks",
                "--check-alignment-blocks",
            ]
        )


def test_projection_across_missing_gap_columns(tmp_path):
    from twig.seqlab.local_homology import _project_mask

    source, export = tmp_path / "source.fa", tmp_path / "final.fa"
    source.write_text(">A\nAAATTT------GGGCCC\n")
    export.write_text(">A\nAAATTTGGGCCC\n")
    mask = {"intervals": [[2, 3]], "width": 12}
    _project_mask(mask, source, export)
    assert mask == {"intervals": [[2, 2], [5, 5]], "width": 18}
    source.write_text(">A\nAAATTTTTTGGGCCC\n")
    with pytest.raises(TwigError, match="Ambiguous"):
        _project_mask({"intervals": [[2, 3]]}, source, export)


@pytest.mark.parametrize("related", [True, False])
def test_full_scan_at_terminal_offset(related):
    from twig.locus.annotation import _TABLE
    from twig.seqlab.local_homology import _scan_alignment

    codons = {v: k for k, v in _TABLE.items() if v != "*"}
    alphabet = "ACDEFGHIKLMN"
    # Each pair shares outside sequence. Only the protected test retains
    # within-pair similarity across the divergent terminal interval.
    aa = {}
    for i in range(12):
        k = i // 2 if related else i
        aa[str(i)] = (alphabet * 7)[:73] + (alphabet * 2)[k : k + 12]
    nt = {n: "".join(codons[a] for a in seq) for n, seq in aa.items()}
    blocks, counts = _scan_alignment(aa, nt, {n: n for n in aa})
    assert counts["weak"] >= 1
    assert len(blocks) == 1 and blocks[0]["end"] == 85
    assert blocks[0]["status"] == ("protected" if related else "weak")
    assert blocks[0]["flank_pairs"]["pairs"] == 6
    blocks, _ = _scan_alignment(aa, nt, {n: str(int(n) // 2) for n in aa})
    assert all(b["status"] != "weak" for b in blocks)


def test_short_and_all_gap_windows_are_never_cut():
    from twig.seqlab.local_homology import _scan_alignment

    for seq in ("---" * 20, "A" * 11):
        rows = {n: seq for n in "ABCDEF"}
        assert (
            _scan_alignment(rows, {n: seq * 3 for n in rows}, {n: n for n in rows})[0]
            == []
        )


def test_local_mask_cannot_restore_excluded_copies():
    from twig.seqlab.local_homology import _masked_rows

    mask = dict(width=9, intervals=[[2, 2]], sha256="fixed", retained=["B"])
    rows = {"A": "AAATTTCCC", "B": "GGGTTTCCC"}
    assert _masked_rows(rows, mask, "fixed") == {"B": "GGGCCC"}
    with pytest.raises(TwigError, match="copy set"):
        _masked_rows(rows, dict(mask, retained=["C"]), "fixed")


def test_refine_inward_only_and_preserve_protected_cases():
    from twig.locus.annotation import _TABLE
    from twig.seqlab.local_homology import _refine_edges, _scan_alignment

    letters = "ACDEFGHIKLMN"
    codons = {v: k for k, v in _TABLE.items() if v != "*"}
    aa = {str(i): "A" + (letters * 3)[i : i + 18] + "GG" for i in range(12)}
    samples = {n: n for n in aa}
    assert _refine_edges(aa, samples, 1, 21) == (2, 19)
    for paired in (True, False):
        aa = {
            str(i): letters * 6 + (letters * 3)[k : k + 18] + letters * 6
            for i in range(12)
            for k in [i // 2 if paired else i]
        }
        nt = {n: "".join(codons[a] for a in row) for n, row in aa.items()}
        old, _ = _scan_alignment(aa, nt, samples)
        new, _ = _scan_alignment(aa, nt, samples, refine=True)
        assert len(new) == len(old) == 1
        if paired:
            assert new == old and new[0]["status"] == "protected"
        else:
            assert new[0]["status"] == "weak"
            assert old[0]["start"] <= new[0]["start"] <= new[0]["end"] <= old[0]["end"]


def test_advisory_is_opt_in_and_exclusive(tmp_path):
    parser = get_parser_align()
    args = parser.parse_args(["-i", "prepared", "-o", str(tmp_path)])
    assert not args.review_alignment_blocks
    args.review_alignment_blocks = True
    with pytest.raises(TwigError, match="requires --adaptive-post"):
        run_align(args)
    with pytest.raises(SystemExit):
        parser.parse_args(
            [
                "-i",
                "in",
                "-o",
                "out",
                "--adaptive-post",
                "--review-alignment-blocks",
                "--check-alignment-blocks",
            ]
        )
