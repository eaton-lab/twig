"""Regression tests for the paired inputs and missing-output handling of trimAl."""

from pathlib import Path
from subprocess import CompletedProcess

import pytest

from twig.seqlab import align_post


def test_paired_mask_preserves_raw_exports_and_original_columns(tmp_path, monkeypatch):
    aa_file = tmp_path / "in.aa"
    nt_file = tmp_path / "in.nt"
    aa_file.write_text(">A:1\nM-*!*\n>B,2\nM-XKK\n")
    nt_file.write_text(">A:1\nATG---TAAG!!TAG\n>B,2\nATG---NNNAAAAAA\n")
    inputs = {p: p.read_bytes() for p in (aa_file, nt_file)}
    original = {"A:1": "CCC---ATGTAAG!!---TAGGGG", "B,2": "ATG---NNNAAAAAA"}
    events = []
    monkeypatch.setattr(
        align_post, "record_event", lambda *args, **kw: events.append((args, kw))
    )

    def run(cmd, step):
        aa = align_post.parse_fasta_to_dict(Path(cmd[cmd.index("-in") + 1]))
        nt = align_post.parse_fasta_to_dict(Path(cmd[cmd.index("-backtrans") + 1]))
        assert aa == {"TRIMAL_000001": "M-XXX", "TRIMAL_000002": "M-XKK"}
        assert nt == {"TRIMAL_000001": "ATGNNNNNNNNN", "TRIMAL_000002": "ATGNNNAAAAAA"}
        Path(cmd[cmd.index("-out") + 1]).write_text(">TRIMAL_000002\nATGNNNAAAAAA\n")
        return CompletedProcess(cmd, 0, "", "")

    monkeypatch.setattr(align_post, "run_checked", run)
    output, removed, width = align_post.call_trimal(
        aa_file, nt_file, 0.25, 0.25, "automated1", source_alignment=original
    )
    assert width == 12 and removed == ["A:1"]
    assert align_post.parse_fasta_to_dict(output) == {"B,2": "ATGNNNAAAAAA"}
    assert all(p.read_bytes() == old for p, old in inputs.items())
    (event,) = [kw for args, kw in events if args == ("trimal", "mask_codons")]
    assert event["sequence_id"] == "A:1"
    assert [
        (
            m["original_codon"],
            m["original_aa"],
            m["edge_nt_start_1based"],
            m["input_nt_starts_1based"],
        )
        for m in event["masks"]
    ] == [("TAA", "*", 7, [10]), ("G!!", "!", 10, [13]), ("TAG", "*", 13, [19])]


@pytest.mark.parametrize("source,positions", [("TAA---TAA", [1, 7]), ("CTGATC", [])])
def test_uncertain_coordinates_preserve_evidence(monkeypatch, source, positions):
    events = []
    monkeypatch.setattr(
        align_post, "record_event", lambda *args, **kw: events.append(kw)
    )
    assert align_post._mask_trimal_row("a", "*", "TAA", source) == ("X", "NNN")
    assert events[0]["masks"][0]["input_nt_starts_1based"] == positions


def test_inconsistent_widths_fail_before_trimal():
    with pytest.raises(align_post.TwigError, match="inconsistent widths"):
        align_post._mask_trimal_row("a", "M*", "ATGT", "ATGT")


def test_nt_marker_is_recorded_even_if_protein_is_already_unknown(monkeypatch):
    events = []
    monkeypatch.setattr(
        align_post, "record_event", lambda *args, **kw: events.append(kw)
    )
    assert align_post._mask_trimal_row("a", "MX", "ATG!TA", "ATG!TA") == (
        "MX",
        "ATGNNN",
    )
    assert events[0]["masks"] == [
        dict(
            original_aa="X",
            original_codon="!TA",
            edge_nt_start_1based=4,
            input_nt_starts_1based=[4],
        )
    ]


@pytest.mark.parametrize(
    "reported", [[], ["TRIMAL_000001"], ["TRIMAL_000001", "TRIMAL_000002"]]
)
def test_missing_output_needs_evidence_for_every_row(tmp_path, monkeypatch, reported):
    aa = tmp_path / "edge.aa"
    nt = tmp_path / "edge.nt"
    aa.write_text(">a\nM\n>b\nM\n")
    nt.write_text(">a\nATG\n>b\nATG\n")
    stale = aa.with_suffix(".aa.in_trimmed.backtranslated")
    stale.write_text(">TRIMAL_000001\nATG\n")
    stderr = "\n".join(
        f"Removing sequence '{n}' composed only by gaps" for n in reported
    )
    monkeypatch.setattr(
        align_post,
        "run_checked",
        lambda cmd, step: CompletedProcess(cmd, 0, "", stderr),
    )
    events = []
    monkeypatch.setattr(
        align_post, "record_event", lambda *args, **kw: events.append(args)
    )
    rejected = len(reported) == 2
    error = "no sequences remain" if rejected else "without the expected output"
    with pytest.raises(align_post.TwigError, match=error):
        align_post.call_trimal(
            aa, nt, 0.25, 0.25, "automated1", source_alignment={"a": "ATG", "b": "ATG"}
        )
    assert (("trimal", "reject_locus") in events) == rejected
    assert not stale.exists() or stale.read_bytes() == b""
