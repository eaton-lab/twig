"""Protect supported codons, both products, and worker semantics."""

import json

import pytest

from twig.cli.subcommands import get_parser_align
from twig.seqlab import align, selection_copy_mask as mask
from twig.seqlab.local_homology import _read
from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file


def _rows():
    return {n: "GCT" * 20 for n in "ABCD"}


def _shift(monkeypatch, start, count):
    # Repeated residues must be identified by ordinal, not residue identity.
    def alternate(rows, fast):
        assert fast
        return {
            n: "A" * start
            + ("-" + "A" * count if n.partition("__")[0] == "A" else "A" * count + "-")
            + "A" * (len(s) // 3 - start - count)
            for n, s in rows.items()
        }

    monkeypatch.setattr(mask, "_reversed_msa", alternate)


def test_same_assembly_paralogs_do_not_outvote_peers():
    placements = {"A1": 1, "A2": 1, "A3": 1, "B": 2, "C": 2}
    samples = {k: k[0] for k in placements}
    assert mask._votes(placements, samples) == (2, 2, 3)
    placements["A1"] = 2
    assert mask._votes(placements, samples) is None
    assert mask._votes(dict(A=1, B=1, C=2, D=2), dict(zip("ABCD", "ABCD"))) is None


def test_short_terminal_mask_preserves_full_headers_and_phylogeny(
    tmp_path, monkeypatch
):
    _shift(monkeypatch, 1, 2)
    for ext, seq in [("nt", "GCT" * 20), ("aa", "A" * 20)]:
        (tmp_path / f"filtered.{ext}.fa").write_text(
            "".join(f">{n}__t notes\n{seq}\n" for n in "ABCD")
        )
    post = tmp_path / "filtered"
    masks = mask._write_copy_mask(post, {})
    align._name_products(post, None)
    assert masks["masked"] == 2
    assert [r["codon"] for r in masks["changes"]] == [2, 3]
    assert all(r["near_end"] and not r["near_gap"] for r in masks["changes"])
    assert json.loads((tmp_path / "selection.copy-mask.json").read_bytes()) == masks
    for ext, token in [("nt", "GCT"), ("aa", "A")]:
        phy = tmp_path / f"phylogeny.{ext}.fa"
        select = tmp_path / f"selection.{ext}.fa"
        assert digest_file(phy) == masks["source_sha256"][ext]
        assert digest_file(select) == masks["output_sha256"][ext]
        assert _read(phy)["A__t"] == token * 20
        assert (
            _read(select)["A__t"]
            == token + ("NNN" if ext == "nt" else "X") * 2 + token * 17
        )
        assert _read(select)["B__t"] == token * 20
        assert select.read_text().startswith(">A__t notes\n")


@pytest.mark.parametrize("width", [3, 20])
def test_indels_only_rejects_end_only_disagreement(monkeypatch, width):
    rows = {n: "GCT" * width for n in "ABCD"}
    _shift(monkeypatch, 1, 1)
    samples = {k: k for k in rows}
    if width >= 4:
        assert mask._screen(rows, samples)["masked"] == 1
    result = mask._screen(rows, samples, indels_only=True)
    assert result["indels_only"] and result["status"] == "unchanged"
    assert result["abstentions"] == {"outside_context_cells": 1}


def test_partial_end_is_not_an_indel(monkeypatch):
    rows = _rows()
    rows["E"] = "---" * 3 + "GCT" * 17
    samples = {k: k for k in rows}
    monkeypatch.setattr(
        mask,
        "_reversed_msa",
        lambda *a, **k: {
            "A": "-A" + "A" * 19,
            "E": "----" + "A" * 17,
            **{n: "A-" + "A" * 19 for n in "BCD"},
        },
    )
    assert mask._screen(rows, samples, indels_only=True)["changes"] == []
    # A terminal codon can still disagree next to a genuine internal gap.
    rows["E"] = "GCT" + "---" * 3 + "GCT" * 16
    monkeypatch.setattr(
        mask,
        "_reversed_msa",
        lambda *a, **k: {
            "A": "-A" + "A" * 19,
            "E": "A----" + "A" * 16,
            **{n: "A-" + "A" * 19 for n in "BCD"},
        },
    )
    (change,) = mask._screen(rows, samples, indels_only=True)["changes"]
    assert change["near_end"] and change["near_gap"] and change["copy"] == "A"


def test_internal_indel_and_abstention(monkeypatch):
    _shift(monkeypatch, 9, 2)
    rows = _rows()
    samples = {k: k for k in rows}
    assert mask._screen(rows, samples)["status"] == "unchanged"
    # Add a fifth row with an internal deletion. It must remain a gap.
    rows["E"] = "GCT" * 9 + "---" * 2 + "GCT" * 9
    samples["E"] = "E"
    monkeypatch.setattr(
        mask,
        "_reversed_msa",
        lambda *a, **k: {
            "A": "A" * 9 + "-" + "A" * 11,
            "E": "A" * 9 + "---" + "A" * 9,
            **{n: "A" * 11 + "-" + "A" * 9 for n in "BCD"},
        },
    )
    result = mask._screen(rows, samples)
    assert [(r["copy"], r["codon"]) for r in result["changes"]] == [
        ("A", 10),
        ("A", 11),
    ]
    assert all(r["near_gap"] and not r["near_end"] for r in result["changes"])
    assert mask._screen(rows, samples, indels_only=True)["changes"] == result["changes"]


def test_indels_only_applies_radius_before_copy_limit(monkeypatch):
    rows = _rows()
    samples = {n: n for n in rows}
    # A six-codon disagreement would exceed the 25% limit. Only four
    # proposals are within range of the internal deletion at column 7.
    _shift(monkeypatch, 0, 6)
    monkeypatch.setattr(
        mask, "_gap_distance", lambda _: {j: abs(j - 7) for j in range(1, 21)}
    )
    assert mask._screen(rows, samples)["abstentions"] == {"extensive_cells": 6}
    audit = mask._screen(rows, samples, indels_only=True)
    assert [r["codon"] for r in audit["changes"]] == [3, 4, 5, 6]
    assert audit["abstentions"] == {"outside_context_cells": 2}


def test_stop_unknown_and_frameshift_cannot_vote_or_be_masked(monkeypatch):
    rows = _rows()
    rows["A"] = "TGA" + "NNN" + "A!-" + "GCT" * 17

    def compare(clean, fast):
        assert clean["A"].startswith("NNN" * 3)
        return {"A": "-XXX" + "A" * 17, **{n: "AAA-" + "A" * 17 for n in "BCD"}}

    monkeypatch.setattr(mask, "_reversed_msa", compare)
    assert mask._screen(rows, {k: k for k in rows})["masked"] == 0


def test_long_runs_and_excessive_mask_are_withheld(monkeypatch):
    rows = {n: "GCT" * 60 for n in "ABCD"}
    samples = {k: k for k in rows}
    monkeypatch.setattr(
        mask, "_gap_distance", lambda clean: dict.fromkeys(range(1, 61), 1)
    )
    _shift(monkeypatch, 5, 12)
    assert mask._screen(rows, samples)["abstentions"] == {"long_run_cells": 12}
    _shift(monkeypatch, 5, 16)
    assert mask._screen(rows, samples)["abstentions"] == {"extensive_cells": 16}


def test_invalid_and_undersampled(monkeypatch):
    rows = _rows()
    with pytest.raises(TwigError):
        mask._screen(rows, {})
    with pytest.raises(TwigError):
        mask._screen({"a": "AAA", "b": "A"}, {"a": "a", "b": "b"})
    assert (
        mask._screen(rows, dict.fromkeys(rows, "A"))["reason"] == "insufficient_samples"
    )
    monkeypatch.setattr(mask, "_MAX_CELLS", 12)
    assert mask._screen(rows, dict.fromkeys(rows, "A"))["reason"] == "size_limit"


def test_cli_is_opt_in_and_rejects_competing_selection_writers():
    parser = get_parser_align()
    opts = "-i prepared -o output".split()
    assert not parser.parse_args(opts).selection_copy_mask
    args = parser.parse_args(
        opts
        + [
            "--selection-copy-mask",
            "--adaptive-post",
            "--homology-preview",
            "selection-mask",
        ]
    )
    with pytest.raises(TwigError, match="one selection"):
        align.run_align(args)
    with pytest.raises(TwigError, match="inherit"):
        align.run_align(
            parser.parse_args(["-o", "out", "--batch", "0", "--selection-copy-mask"])
        )


@pytest.mark.parametrize("outcome", ["deferred", "rejected", "completed"])
def test_worker_gates_copy_mask(tmp_path, monkeypatch, outcome):
    spec = tmp_path / "inputs.json"
    spec.write_text(
        json.dumps(
            dict(
                group="OG1",
                project=str(tmp_path),
                attempt_root=str(tmp_path),
                identity={},
                cds="test.fa",
                parents=None,
                post_options=[],
                mask_policy={"assembly_map": {"A": "t"}},
            )
        )
    )
    key = "align-post" if outcome == "completed" else "align-pre"
    monkeypatch.setattr(
        align, "_align_steps", lambda *a, **k: {key: {"status": outcome}}
    )
    calls = []
    monkeypatch.setattr(mask, "_write_copy_mask", lambda *a: calls.append(a))
    align._worker(spec)
    assert calls == (
        [(tmp_path / "twig-post/OG1/filtered", {"assembly_map": {"A": "t"}})]
        if outcome == "completed"
        else []
    )
