#!/usr/bin/env python

"""Unit tests for `align-cds --seq-lr` support."""

import tempfile
import unittest
from argparse import Namespace
from pathlib import Path
from subprocess import CompletedProcess
from unittest import mock

from twig.cli.subcommands import get_parser_align_cds
from twig.seqlab import align_cds
from twig.utils.exceptions import TwigError


class TestAlignCdsSeqLr(unittest.TestCase):
    def test_load_seq_lr_selectors_from_file_ignores_comments_and_blank_lines(self):
        with tempfile.TemporaryDirectory() as td:
            selector_file = Path(td) / "seq_lr_patterns.txt"
            selector_file.write_text("# comment\n" "\n" "^pseudo_\n" "partial$\n")

            selectors = align_cds._load_seq_lr_selectors([str(selector_file)])

        self.assertEqual(selectors, ["^pseudo_", "partial$"])

    def test_split_records_by_selectors_preserves_input_order(self):
        records = [
            ("good_1", "AAAA"),
            ("pseudo_1", "CCCC"),
            ("good_2", "GGGG"),
            ("partial", "TTTT"),
        ]

        reliable_records, less_reliable_records = align_cds._split_records_by_selectors(
            records,
            ["^pseudo_", "partial$"],
        )

        self.assertEqual(
            [name for name, _ in reliable_records],
            ["good_1", "good_2"],
        )
        self.assertEqual(
            [name for name, _ in less_reliable_records],
            ["pseudo_1", "partial"],
        )

    def test_parser_accepts_seq_lr(self):
        parser = get_parser_align_cds()

        args = parser.parse_args(
            [
                "-i",
                "input.fa",
                "-o",
                "out.fa",
                "--seq-lr",
                "^pseudo_",
                "^partial_",
            ]
        )

        self.assertEqual(args.seq_lr, ["^pseudo_", "^partial_"])

    def test_run_align_cds_zero_matches_warns_and_omits_seq_lr(self):
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            input_fasta = td_path / "input.fa"
            fake_macse = td_path / "macse"
            outpath = td_path / "out.msa.nt.fa"
            input_fasta.write_text(">good_1\nAAAA\n>good_2\nCCCC\n")
            fake_macse.write_text("")

            args = Namespace(
                input=input_fasta,
                outpath=outpath,
                max_refine_iter=-1,
                seq_lr=["^pseudo_"],
                verbose=False,
                force=True,
                log_level="INFO",
            )

            captured: dict[str, list[str]] = {}

            def fake_run(cmd, **kwargs):
                captured["cmd"] = cmd
                Path(cmd[cmd.index("-out_NT") + 1]).write_text(input_fasta.read_text())
                return CompletedProcess(cmd, 0, stdout="", stderr="")

            with mock.patch.object(align_cds, "BIN_MACSE", str(fake_macse)):
                with mock.patch.object(align_cds, "set_log_level"):
                    with mock.patch.object(
                        align_cds.logger,
                        "warning",
                    ) as mock_warning:
                        with mock.patch(
                            "twig.seqlab.align_cds.subprocess.run",
                            side_effect=fake_run,
                        ):
                            result = align_cds.run_align_cds(args)

            self.assertEqual(result, 0)
            self.assertIn("-seq", captured["cmd"])
            self.assertNotIn("-seq_lr", captured["cmd"])
            self.assertTrue(
                any(
                    "--seq-lr did not match any input records" in str(call.args[0])
                    for call in mock_warning.call_args_list
                )
            )

    def test_run_align_cds_partial_match_writes_split_fastas_and_uses_seq_lr(self):
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            input_fasta = td_path / "input.fa"
            fake_macse = td_path / "macse"
            outpath = td_path / "out.msa.nt.fa"
            input_fasta.write_text(
                ">good_1\nAAAA\n" ">pseudo_1\nCCCC\n" ">good_2\nGGGG\n"
            )
            fake_macse.write_text("")

            args = Namespace(
                input=input_fasta,
                outpath=outpath,
                max_refine_iter=25,
                seq_lr=["^pseudo_"],
                verbose=False,
                force=True,
                log_level="INFO",
            )

            captured: dict[str, str] = {}

            def fake_run(cmd, **kwargs):
                reliable_path = Path(cmd[cmd.index("-seq") + 1])
                less_reliable_path = Path(cmd[cmd.index("-seq_lr") + 1])
                captured["cmd"] = " ".join(cmd)
                captured["reliable_text"] = reliable_path.read_text()
                captured["less_reliable_text"] = less_reliable_path.read_text()
                captured["reliable_path"] = str(reliable_path)
                captured["less_reliable_path"] = str(less_reliable_path)
                Path(cmd[cmd.index("-out_NT") + 1]).write_text(input_fasta.read_text())
                return CompletedProcess(cmd, 0, stdout="", stderr="")

            with mock.patch.object(align_cds, "BIN_MACSE", str(fake_macse)):
                with mock.patch.object(align_cds, "set_log_level"):
                    with mock.patch(
                        "twig.seqlab.align_cds.subprocess.run",
                        side_effect=fake_run,
                    ):
                        result = align_cds.run_align_cds(args)

            self.assertEqual(result, 0)
            self.assertIn("-seq_lr", captured["cmd"])
            self.assertEqual(
                captured["reliable_text"],
                ">good_1\nAAAA\n>good_2\nGGGG\n",
            )
            self.assertEqual(
                captured["less_reliable_text"],
                ">pseudo_1\nCCCC\n",
            )
            self.assertFalse(Path(captured["reliable_path"]).exists())
            self.assertFalse(Path(captured["less_reliable_path"]).exists())

    def test_run_align_cds_all_matches_raise_twigerror(self):
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            input_fasta = td_path / "input.fa"
            fake_macse = td_path / "macse"
            outpath = td_path / "out.msa.nt.fa"
            input_fasta.write_text(">pseudo_1\nAAAA\n>pseudo_2\nCCCC\n")
            fake_macse.write_text("")

            args = Namespace(
                input=input_fasta,
                outpath=outpath,
                max_refine_iter=-1,
                seq_lr=["^pseudo_"],
                verbose=False,
                force=True,
                log_level="INFO",
            )

            with mock.patch.object(align_cds, "BIN_MACSE", str(fake_macse)):
                with mock.patch.object(align_cds, "set_log_level"):
                    with self.assertRaises(TwigError):
                        align_cds.run_align_cds(args)

    def test_profile_addition_checks_columns_and_retains_decisions(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            backbone = root / "backbone.fa"
            additions = root / "add.fa"
            output = root / "result.fa"
            tool = root / "macse"
            original = ">a\nATGTAA\n>b\nATGK!G\n"
            backbone.write_text(original)
            additions.write_text(">partial\nATGSAATAA\n>discarded\nATGCCC\n")
            tool.touch()
            args = get_parser_align_cds().parse_args(
                [
                    "-i",
                    str(additions),
                    "-o",
                    str(output),
                    "--backbone",
                    str(backbone),
                    "--allow-backbone-insertions",
                    "--seq-lr",
                    ".*",
                ]
            )

            def fake(command, **_):
                self.assertEqual(command[1:3], ["-prog", "enrichAlignment"])
                self.assertEqual(command[command.index("-fs") + 1], "10")
                self.assertNotIn("-seq_lr", command)
                self.assertNotIn("-fixed_alignment_ON", command)
                Path(command[command.index("-out_NT") + 1]).write_text(
                    ">a\nATG---TAA\n>b\nATG---!NG\n>partial\nATGNAATAA\n"
                )
                Path(command[command.index("-out_tested_seq_info") + 1]).write_text(
                    "name;added;FS_inSeq\npartial;yes;0\ndiscarded;no;0\n"
                )
                return CompletedProcess(command, 0, "", "")

            with mock.patch.object(align_cds, "BIN_MACSE", str(tool)), mock.patch(
                "twig.utils.provenance.subprocess.run", side_effect=fake
            ):
                self.assertEqual(align_cds.run_align_cds(args), 0)
            self.assertEqual(backbone.read_text(), original)
            self.assertIn(">b\nATG---K!G", output.read_text())
            self.assertIn(">partial\nATGSAATAA", output.read_text())
            self.assertIn(
                "discarded\tno", (root / "result.fa.additions.tsv").read_text()
            )

    def test_profile_projection_preserves_backbone_and_archives_full_alignment(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            initial = root / "initial.fa"
            additions = root / "add.fa"
            output = root / "result.fa"
            tool = root / "macse"
            initial.write_text(">a\nATGCCC\n>b\nATGC!G\n")
            additions.write_text(">d\nATGAAAACG\n>gap\nTGG\n")
            tool.touch()
            args = get_parser_align_cds().parse_args(
                [
                    "-i",
                    str(additions),
                    "-o",
                    str(output),
                    "--backbone",
                    str(initial),
                    "--project-backbone",
                ]
            )
            raw = ">a\nATG---CCC\n>b\nATG---!CG\n>d\nATGAAAACG\n>gap\n---TGG---\n"

            def fake(command, **_):
                self.assertNotIn("-fixed_alignment_ON", command)
                Path(command[command.index("-out_NT") + 1]).write_text(raw)
                Path(command[command.index("-out_tested_seq_info") + 1]).write_text(
                    "name;added\nd;yes\ngap;yes\n"
                )
                return CompletedProcess(command, 0, "", "")

            with mock.patch.object(align_cds, "BIN_MACSE", str(tool)), mock.patch(
                "twig.utils.provenance.subprocess.run", side_effect=fake
            ):
                align_cds.run_align_cds(args)
            self.assertEqual(output.read_text(), initial.read_text() + ">d\nATGACG\n")
            self.assertIn(
                "gap\tyes\tFalse\t0", (root / "result.fa.additions.tsv").read_text()
            )
            artifacts = list(root.glob("result.fa.provenance/*/*-aligned.nt.fa"))
            self.assertEqual([path.read_text() for path in artifacts], [raw])
            events = next(root.glob("result.fa.provenance/*/events.jsonl"))
            self.assertIn('"restored_backbone_markers"', events.read_text())

    def test_profile_verification_rejects_changes_to_backbone_or_candidate(self):
        backbone = {"a": "ATGCAT", "b": "ATGC!C"}
        additions = {"test": "ATGCAC"}
        decisions = {"test": {"added": "yes"}}
        altered = {"a": "ATGAAA", "b": "ATGC!C", "test": "ATGCAC"}
        changed_bases = {"a": "ATGCAT", "b": "ATGC!C", "test": "ATGCAA"}
        changed_backbone_marker = altered | {"a": "ATGCAT", "b": "ATGC!!"}
        across_codons = altered | {"a": "ATGCAT", "b": "AT!GCC"}
        for result, error in (
            (altered, "backbone columns"),
            (changed_bases, "changed input bases"),
            (changed_backbone_marker, "backbone columns"),
            (across_codons, "backbone columns"),
        ):
            with self.subTest(error=error):
                with self.assertRaisesRegex(TwigError, error):
                    align_cds._verify_profile(
                        backbone, additions, result, decisions, True
                    )


if __name__ == "__main__":
    unittest.main(verbosity=2)


def test_restore_iupac_around_markers_and_gaps():
    source = "RYSWKMBDHVNACGT"
    aligned = "--NN!NNNN-NNNNNACGT"
    assert align_cds._restore_bases("barley", source, aligned) == "--RY!SWKM-BDHVNACGT"


def test_restore_rejects_changes_to_submitted_stream():
    import pytest

    for observed, pos in [("ANG", 3), ("AN", 3), ("ANCA", 4), ("ASC", 2)]:
        with pytest.raises(TwigError, match=f"barley at CDS position {pos}"):
            align_cds._restore_bases("barley", "ASC", observed)


def test_joint_preserves_iupac_and_rejects_invalid_result(tmp_path, monkeypatch):
    import pytest

    source = tmp_path / "source.fa"
    dest = tmp_path / "aligned.fa"
    source.write_text(">barley\nAKC\n")
    result = ">barley\nA!!--NC\n"

    def backend(cmd, **kwargs):
        assert Path(cmd[cmd.index("-seq") + 1]).read_text() == ">barley\nANC\n"
        Path(cmd[cmd.index("-out_NT") + 1]).write_text(result)
        return CompletedProcess(cmd, 0, "", "")

    monkeypatch.setattr(align_cds, "run_command", backend)
    align_cds.call_macse_align(source, dest, -1, False)
    assert dest.read_text() == ">barley\nA!!--KC\n"
    result = ">barley\nTNC\n"
    with pytest.raises(TwigError, match="barley at CDS position 1"):
        align_cds.call_macse_align(source, dest, -1, False)
    assert dest.read_text() == ">barley\nA!!--KC\n"


def test_parallel_enrichment_merges_insertions_per_copy(tmp_path, monkeypatch):
    """Each copy is placed alone; insertions at one anchor stay in own columns."""
    backbone = tmp_path / "backbone.fa"
    additions = tmp_path / "add.fa"
    output = tmp_path / "result.fa"
    tool = tmp_path / "macse"
    tool.touch()
    backbone.write_text(">a\nATGCCCTAA\n>b\nATGCCCTAA\n")
    additions.write_text(
        ">x1\nATGGGGCCCTAA\n>x2\nATGAAACCCTAA\n>x3\nATGCCCTAA\n>drop\nATGTTT\n"
    )
    args = get_parser_align_cds().parse_args(
        [
            "-i",
            str(additions),
            "-o",
            str(output),
            "--backbone",
            str(backbone),
            "--allow-backbone-insertions",
            "--seq-lr",
            ".*",
            "--enrichment-workers",
            "3",
        ]
    )
    calls = []

    def fake(command, **_):
        seq_file = Path(command[command.index("-seq") + 1])
        ((name, seq),) = align_cds._parse_fasta_records(seq_file)
        calls.append(name)
        rows = {"a": "ATGCCCTAA", "b": "ATGCCCTAA"}
        if len(seq) == 12:
            rows = {k: "ATG---CCCTAA" for k in rows}
        if name != "drop":
            rows[name] = seq
        Path(command[command.index("-out_NT") + 1]).write_text(
            "".join(f">{k}\n{v}\n" for k, v in rows.items())
        )
        added = "no" if name == "drop" else "yes"
        Path(command[command.index("-out_tested_seq_info") + 1]).write_text(
            f"name;added;FS_inSeq\n{name};{added};0\n"
        )
        return CompletedProcess(command, 0, "", "")

    monkeypatch.setattr(align_cds, "_PARALLEL_MIN_ADDITIONS", 2)
    monkeypatch.setattr(align_cds, "BIN_MACSE", str(tool))
    monkeypatch.setattr("twig.utils.provenance.subprocess.run", fake)
    assert align_cds.run_align_cds(args) == 0
    assert sorted(calls) == ["drop", "x1", "x2", "x3"]
    rows = dict(align_cds._parse_fasta_records(output))
    assert rows == {
        "a": "ATG------CCCTAA",
        "b": "ATG------CCCTAA",
        "x1": "ATGGGG---CCCTAA",
        "x2": "ATG---AAACCCTAA",
        "x3": "ATG------CCCTAA",
    }
    report = (tmp_path / "result.fa.additions.tsv").read_text()
    assert "drop\tno" in report and "x1\tyes" in report


def test_merge_enrichments_keeps_terminal_insertions():
    backbone = {"a": "ATGTAA"}
    chunks = [
        ({"a": "---ATGTAA", "x": "CCCATGTAA"}, [3, 6]),
        ({"a": "ATGTAA---", "y": "ATGTAAGGG"}, [0, 3]),
    ]
    merged = align_cds._merge_enrichments(backbone, chunks)
    assert merged == {"a": "---ATGTAA---", "x": "CCCATGTAA---", "y": "---ATGTAAGGG"}
