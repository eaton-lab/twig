"""Regression tests for durable evidence without changes to filtering results."""

import hashlib
import json
import subprocess
import tempfile
import unittest
from argparse import Namespace
from pathlib import Path
from unittest.mock import patch

from twig.cli.subcommands import get_parser_align_post, get_parser_align_pre
from twig.seqlab import align_cds, align_post, align_pre
from twig.seqlab.isoform_naming import groups_from_parent_map
from twig.utils.exceptions import TwigError
from twig.utils.provenance import provenance_workflow, record_stage, run_command


def read_run(prefix):
    root = next(Path(f"{prefix}.provenance").iterdir())
    manifest = json.loads((root / "manifest.json").read_text())
    events = [
        json.loads(line) for line in (root / "events.jsonl").read_text().splitlines()
    ]
    return root, manifest, events


class TestProvenance(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.source = self.root / "input.fa"
        self.source.write_text(
            ">a.1\nATGAAA\n>a.2\nATG\n>b.1\nATGCCC\n>short\nAT\n>user\nATGTTT\n"
        )
        self.out = self.root / "result.fa"
        self.tool = self.root / "macse"
        self.tool.touch()

    def pre_args(self):
        args = get_parser_align_pre().parse_args(
            ["-i", str(self.source), "-o", str(self.out)]
        )
        args.skip_macse_trim = True
        args.exclude = ["^user$"]
        args.isoform_group_split = (".", 1)
        args.min_retained_nt_length = 3
        args.min_retained_seqs = 2
        return args

    def test_pre_exclusions_recoverable_after_cleanup(self):
        args = self.pre_args()
        with patch.object(align_pre, "BIN_MACSE", str(self.tool)):
            align_pre.run_align_pre(args)
        self.assertEqual(self.out.read_text(), ">a.1\nATGAAA\n>b.1\nATGCCC\n")
        root, manifest, events = read_run(self.out)
        self.assertEqual(manifest["status"], "completed")
        excluded = {e["sequence_id"] for e in events if e["action"] == "exclude"}
        self.assertEqual(excluded, {"a.2", "short", "user"})
        isoform = next(e for e in events if e["stage"] == "isoform")
        self.assertEqual(isoform["selected"], "a.1")
        self.assertFalse(Path(f"{self.out}.tmp").exists())
        for artifact in manifest["artifacts"]:
            data = (root / artifact["path"]).read_bytes()
            self.assertEqual(hashlib.sha256(data).hexdigest(), artifact["sha256"])
        self.assertEqual(
            (root / manifest["artifacts"][0]["path"]).read_text(),
            self.source.read_text(),
        )

    def test_rejected_locus_and_forced_rerun_keep_separate_history(self):
        args = self.pre_args()
        args.min_retained_seqs = 10
        with patch.object(align_pre, "BIN_MACSE", str(self.tool)):
            align_pre.run_align_pre(args)
            self.assertFalse(self.out.exists())
            _, manifest, events = read_run(self.out)
            self.assertEqual(manifest["status"], "rejected")
            self.assertTrue(any(e["action"] == "reject_locus" for e in events))
            args.force = True
            args.min_retained_seqs = 2
            align_pre.run_align_pre(args)
        self.assertEqual(len(list(Path(f"{self.out}.provenance").iterdir())), 2)

    def test_namespaced_isoform_rules_preserve_loci_and_unmatched_accessions(self):
        self.source.write_text(
            ">Plant_A__g1.t1\nATGAAA\n>Plant_A__g1.t2\nATG\n"
            ">Plant_A__g2.t1\nATGCCC\n>Plant_B__g1.t1\nATGTTT\n"
            ">Plant_A__XP_5f1.1\nATGTTT\n>Plant_A__XP_5f1.2\nATGGGG\n"
        )
        rules = self.root / "naming.tsv"
        rules.write_text(
            "taxon\tpattern\n"
            + r"Plant_A\t(?P<gene>g[0-9]+)\.t[0-9]+".replace(r"\t", "\t")
            + "\n"
            + r"Plant_B\t(?P<gene>g[0-9]+)\.t[0-9]+".replace(r"\t", "\t")
            + "\n"
        )
        args = get_parser_align_pre().parse_args(
            [
                "-i",
                str(self.source),
                "-o",
                str(self.out),
                "-A",
                "--isoform-naming-rules",
                str(rules),
            ]
        )
        with patch.object(align_pre, "BIN_MACSE", str(self.tool)):
            align_pre.run_align_pre(args)
        names = set(align_pre.parse_fasta(self.out))
        self.assertIn("Plant_A__g1.t1", names)
        self.assertNotIn("Plant_A__g1.t2", names)
        self.assertEqual(len(names), 5)
        _, manifest, events = read_run(self.out)
        self.assertTrue(
            any(x["role"] == "isoform_naming_rules" for x in manifest["artifacts"])
        )
        ev = next(x for x in events if x["stage"] == "isoform_grouping")
        self.assertEqual(
            ev["naming_evidence"]["Plant_A__XP_5f1.1"], "unmatched_naming_rule"
        )

    def test_explicit_parent_map_preserves_distinct_loci(self):
        self.source.write_text(
            ">Plant_A__XP.1 description\nATGAAA\n>Plant_A__XR.2\nATG\n"
            ">Plant_A__YT.3\nATGCCC\n>Plant_B__ZT.4\nATGTTT\n"
            ">Plant_A__unresolved\nATGTTT\n>Plant_A__absent\nATGGGG\n"
        )
        parents = self.root / "parents.tsv"
        parents.write_text(
            "protein_id\ttaxon\tcontig\tgene_id\n"
            "Plant_A__XP.1\tPlant_A\tchr1\tgene\n"
            "Plant_A__XR.2\tPlant_A\tchr1\tgene\n"
            "Plant_A__YT.3\tPlant_A\tchr2\tgene\n"
            "Plant_B__ZT.4\tPlant_B\tchr1\tgene\n"
            "Plant_A__unresolved\tPlant_A\t\t\n"
        )
        args = get_parser_align_pre().parse_args(
            [
                "-i",
                str(self.source),
                "-o",
                str(self.out),
                "-A",
                "--isoform-parent-map",
                str(parents),
            ]
        )
        with patch.object(align_pre, "BIN_MACSE", str(self.tool)):
            align_pre.run_align_pre(args)
        self.assertEqual(
            set(align_pre.parse_fasta(self.out)),
            {
                "Plant_A__XP.1 description",
                "Plant_A__YT.3",
                "Plant_B__ZT.4",
                "Plant_A__unresolved",
                "Plant_A__absent",
            },
        )
        _, manifest, events = read_run(self.out)
        self.assertTrue(
            any(x["role"] == "isoform_parent_map" for x in manifest["artifacts"])
        )
        grouping = next(x for x in events if x["stage"] == "isoform_grouping")
        self.assertEqual(
            grouping["parent_evidence"]["Plant_A__unresolved"], "unresolved_parent"
        )
        self.assertEqual(
            grouping["parent_evidence"]["Plant_A__absent"], "no_parent_map_entry"
        )
        pruned = next(x for x in events if x["stage"] == "isoform")
        self.assertEqual(pruned["sequence_id"], "Plant_A__XR.2")
        self.assertEqual(pruned["selected"], "Plant_A__XP.1 description")
        args.isoform_naming_rules = parents
        with patch.object(align_pre, "BIN_MACSE", str(self.tool)):
            with self.assertRaisesRegex(TwigError, "choose one"):
                align_pre.run_align_pre(args)

    def test_parent_map_rejects_ambiguous_ids(self):
        parents = self.root / "parents.tsv"
        header = "protein_id\ttaxon\tcontig\tgene_id\n"
        row = "Plant_A__XP.1\tPlant_A\tchr1\tgene\n"
        with self.assertRaisesRegex(TwigError, "repeated protein entry"):
            parents.write_text(header + row * 2)
            groups_from_parent_map(["Plant_A__XP.1"], parents)
        parents.write_text(header + row.replace("\tPlant_A\t", "\tPlant_B\t"))
        with self.assertRaisesRegex(TwigError, "disagrees"):
            groups_from_parent_map(["Plant_A__XP.1"], parents)
        parents.write_text(header + row)
        self.source.write_text(">Plant_A__XP.1\nATG\n>Plant_A__XP.1\nAAA\n")
        args = get_parser_align_pre().parse_args(
            [
                "-i",
                str(self.source),
                "-o",
                str(self.out),
                "-A",
                "--isoform-parent-map",
                str(parents),
            ]
        )
        with patch.object(align_pre, "BIN_MACSE", str(self.tool)):
            with self.assertRaisesRegex(TwigError, "repeated FASTA identifier"):
                align_pre.run_align_pre(args)
        self.assertFalse(self.out.exists())

    def test_skipped_output_not_claimed_as_new_result(self):
        self.out.write_text("existing output")
        with patch.object(align_pre, "BIN_MACSE", str(self.tool)):
            align_pre.run_align_pre(self.pre_args())
        _, manifest, events = read_run(self.out)
        self.assertEqual(manifest["status"], "skipped")
        self.assertEqual(self.out.read_text(), "existing output")
        self.assertTrue(
            any(e.get("reason") == "existing_output_unvalidated" for e in events)
        )

    def test_failed_command_preserves_partial_output_and_exception(self):
        @provenance_workflow
        def workflow(args):
            run_command(
                [str(self.tool), "-seq", str(args.input), "-out_NT", str(args.outpath)],
                check=True,
            )

        def fail(cmd, **kwargs):
            self.out.write_text(">a\nAT!\n")
            raise subprocess.CalledProcessError(
                3, cmd, output="partial", stderr="failure"
            )

        with patch("twig.utils.provenance.subprocess.run", side_effect=fail):
            with self.assertRaises(subprocess.CalledProcessError):
                workflow(Namespace(input=self.source, outpath=self.out))
        root, manifest, events = read_run(self.out)
        self.assertEqual(manifest["status"], "failed")
        self.assertTrue(
            any(
                (root / a["path"]).read_text() == ">a\nAT!\n"
                for a in manifest["artifacts"]
            )
        )
        self.assertTrue(
            any(e.get("returncode") == 3 and e["stderr"] == "failure" for e in events)
        )

    def test_post_rejection_keeps_edge_evidence_after_finally_cleanup(self):
        self.source.write_text(">a\nATGAAA\n>b\nATGCCC\n")
        args = get_parser_align_post().parse_args(
            ["-i", str(self.source), "-o", str(self.out)]
        )
        args.skip_trimal = True
        args.min_retained_nt_length = 100

        def fake_run(cmd, **kwargs):
            Path(cmd[cmd.index("-out_NT") + 1]).write_text(">a\nATG\n")
            Path(cmd[cmd.index("-out_trim_info") + 1]).write_text("edge evidence")
            return subprocess.CompletedProcess(cmd, 0, "", "")

        with patch.object(align_post, "BIN_MACSE", str(self.tool)), patch(
            "twig.utils.provenance.subprocess.run", side_effect=fake_run
        ):
            with self.assertRaises(align_post.TwigError):
                align_post.run_align_post(args)
        root, manifest, events = read_run(self.out)
        self.assertEqual(manifest["status"], "rejected")
        self.assertFalse(Path(f"{self.out}.post.edge_trimmed.info").exists())
        self.assertTrue(
            any(
                (root / a["path"]).read_text() == "edge evidence"
                for a in manifest["artifacts"]
            )
        )
        self.assertTrue(
            any(
                e.get("sequence_id") == "b" and e["stage"] == "edge_trim"
                for e in events
            )
        )

    def test_post_coverage_reports_missing_outgroup_and_counts_taxa_once(self):
        self.source.write_text(
            ">Focal__a\nATG\n>Outgroup__b\nATG\n>Other__c\nATG\n>Other__d\nATG\n"
        )
        roster = self.root / "samples.tsv"
        roster.write_text("taxon\nFocal\nOutgroup\nOther\nMissing\n")
        coverage = self.root / "coverage.tsv"
        coverage.write_text(
            "group\tmin_taxa\ttaxa\nbackground\t2\t@others\n"
            "focal\t1\tFocal\noutgroup\t1\tOutgroup\n"
        )
        retained = ">Focal__a\nATG\n>Other__c\nATG\n>Other__d\nATG\n"
        args = get_parser_align_post().parse_args(
            [
                "-i",
                str(self.source),
                "-o",
                str(self.out),
                "--skip-trimal",
                "--min-pair-overlap",
                "1",
                "--min-retained-nt-length",
                "3",
                "--min-retained-seqs",
                "3",
                "--samples",
                str(roster),
                "--min-taxa-map",
                str(coverage),
            ]
        )

        def fake_run(cmd, **kwargs):
            Path(cmd[cmd.index("-out_NT") + 1]).write_text(retained)
            if "-out_AA" in cmd:
                Path(cmd[cmd.index("-out_AA") + 1]).write_text(
                    ">Focal__a\nM\n>Other__c\nM\n>Other__d\nM\n"
                )
            return subprocess.CompletedProcess(cmd, 0, "", "")

        with patch.object(align_post, "BIN_MACSE", str(self.tool)), patch(
            "twig.utils.provenance.subprocess.run", side_effect=fake_run
        ):
            align_post.run_align_post(args)
        _, manifest, events = read_run(self.out)
        self.assertEqual(manifest["status"], "completed")
        self.assertEqual(Path(f"{self.out}.nt.fa").read_text(), retained)
        report = json.loads(Path(f"{self.out}.coverage.json").read_text())
        self.assertEqual(report["coverage_status"], "below_min_taxa")
        self.assertEqual(report["failed_coverage_groups"], ["background", "outgroup"])
        self.assertEqual(
            report["coverage_groups"]["background"]["taxa"], ["Missing", "Other"]
        )
        self.assertEqual(report["coverage_groups"]["background"]["observed"], 1)
        self.assertTrue(any(e["stage"] == "final_taxon_coverage" for e in events))

    def test_cds_split_and_aa_survive_temporary_cleanup(self):
        args = Namespace(
            input=self.source,
            outpath=self.out,
            seq_lr=["^short$"],
            force=False,
            max_refine_iter=1,
            verbose=False,
            log_level="ERROR",
        )

        def fake_run(cmd, **kwargs):
            Path(cmd[cmd.index("-out_NT") + 1]).write_text(self.source.read_text())
            Path(cmd[cmd.index("-out_AA") + 1]).write_text(">short\n!\n")
            return subprocess.CompletedProcess(cmd, 0, "", "")

        with patch.object(align_cds, "BIN_MACSE", str(self.tool)), patch(
            "twig.utils.provenance.subprocess.run", side_effect=fake_run
        ):
            align_cds.run_align_cds(args)
        root, manifest, events = read_run(self.out)
        self.assertFalse(Path(f"{self.out}.tmp.aa.fa").exists())
        self.assertTrue(
            any(
                (root / a["path"]).read_text() == ">short\n!\n"
                for a in manifest["artifacts"]
            )
        )
        self.assertTrue(any(e.get("less_reliable_ids") == ["short"] for e in events))
        self.assertTrue(
            any(a["role"].endswith("input:-seq_lr") for a in manifest["artifacts"])
        )

    def test_stage_tracks_full_identifiers_and_empty_result(self):
        self.source.write_text(">a:1 description\nATG\n>b,2\nATG\n")

        @provenance_workflow
        def workflow(args):
            args.outpath.touch()
            record_stage(args.outpath, "filter")

        workflow(Namespace(input=self.source, outpath=self.out))
        _, _, events = read_run(self.out)
        self.assertEqual(
            {e["sequence_id"] for e in events if e["action"] == "exclude"},
            {"a:1 description", "b,2"},
        )


if __name__ == "__main__":
    unittest.main()
