"""Regression tests for exact joins, historical attempts, and unbiased counts."""

import copy
import hashlib
import json
import tempfile
import unittest
from pathlib import Path

from twig.locus.cli import get_parser_locus_summary
from twig.locus.locus_summary import run_locus_summary
from twig.utils import TwigError
from twig.utils.provenance_schema import EvidenceRun, digest_file


def _hash(sequence):
    return hashlib.sha256(sequence.encode()).hexdigest()


class TestLocusSummary(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.sequence = "ATG" * 30
        self.header = "source.1 functional annotation"
        self.context = self._context()
        self.data = {
            "schema_version": 1,
            "universe": [{"family_id": "family", "sample_id": "target"}],
            "subjects": [self._subject()],
            "attempts": [],
            "sequences": [],
        }
        self.input = self.root / "join.json"
        self.args = get_parser_locus_summary().parse_args(
            ["--manifest", str(self.input), "-o", str(self.root / "out")]
        )

    def _subject(self, sid="subject", model="model", copy_id="copy"):
        return {
            "subject_id": sid,
            "family_id": "family",
            "sample_id": "target",
            "copy_id": copy_id,
            "context_run": str(self.context),
            "case_id": model,
            "source_model_id": model,
            "variant": "default",
        }

    def _context(self, models=("model",), candidate=True, issue=False):
        run = EvidenceRun(self.root / "context", "locus-context", {})
        originals, contexts, comparisons = [], [], []
        for model in models:
            entity = {
                "model_id": model,
                "sample_id": "target",
                "assembly_id": "assembly",
                "annotation_id": "annotation",
            }
            record = {
                "entity": entity,
                "original_cds_records": [
                    {"header": self.header, "sequence": self.sequence}
                ],
                "model_integrity": "no_disruption_detected",
                "pair_consistency": "mismatch" if issue else "consistent",
                "extraction_consistency": "consistent",
                "features": [],
                "observations": [],
            }
            result = {
                "entity": entity,
                "rule_version": "locus-context-2",
                "priority_interior_lesions": int(candidate),
                "strong_frame_support_by_offset": {}
                if candidate
                else {"0": ["ref1", "ref2"]},
                "candidate_metrics": [
                    {
                        "independent_reference": True,
                        "original_CDS_coverage": 1,
                        "query_coverage": 1,
                        "ambiguous_inferred_CDS_bases": 0,
                    }
                ],
                "lesions": [],
                "uncertainty_flags": [],
            }
            originals.append(
                {"case": {"case_id": model, "family_id": "family"}, "record": record}
            )
            contexts.append(
                {
                    "case_id": model,
                    "variant": "default",
                    "status": "candidates_found",
                    "context": result,
                }
            )
            comparisons.append(
                {
                    "case_id": model,
                    "comparison": {"priority_lesions_shared_by_all_variants": []},
                }
            )
        for name, rows in (
            ("originals", originals),
            ("contexts", contexts),
            ("sensitivity", comparisons),
        ):
            path = run.root / (name + ".jsonl")
            path.write_text("".join(json.dumps(r) + "\n" for r in rows))
            run.artifact(path, "output_" + path.name, retain=False)
        run.finish("completed")
        return run.root

    def _stage(
        self,
        workflow="align_pre",
        source=None,
        output=None,
        status="completed",
        exclude=False,
        reject=False,
    ):
        directory = self.root / f"alignment-{len(list(self.root.glob('alignment-*')))}"
        directory.mkdir()
        source = source if source is not None else f">renamed\n{self.sequence}\n"
        output = source if output is None else output
        events, artifacts = [], []
        final = {
            "align_pre": "sequence_filters",
            "align_cds": "alignment",
            "align_post": "final_export",
        }[workflow]
        for stage, content, name in (
            ("input", source, "input.fa"),
            (final, output, "output.fa"),
        ):
            path = directory / name
            path.write_text(content)
            artifacts.append(
                {
                    "path": name,
                    "source": str(path),
                    "role": stage,
                    "sha256": digest_file(path),
                    "bytes": path.stat().st_size,
                }
            )
            events.append(
                {
                    "stage": stage,
                    "action": "snapshot",
                    "artifact": name,
                    "sequence_count": content.count(">"),
                }
            )
        if exclude:
            # Detailed and snapshot reasons describe one removed sequence.
            events.extend(
                [
                    {
                        "stage": "min_length",
                        "action": "exclude",
                        "sequence_id": "renamed",
                    },
                    {
                        "stage": final,
                        "action": "exclude",
                        "sequence_id": "renamed",
                        "reason": final,
                    },
                ]
            )
        if reject:
            events.append(
                {
                    "stage": "min_count",
                    "action": "reject_locus",
                    "remaining_ids": ["renamed"],
                    "observed": 1,
                    "threshold": 4,
                }
            )
        manifest = {
            "schema_version": 1,
            "run_id": directory.name,
            "workflow": workflow,
            "status": status,
            "artifacts": artifacts,
            "parameters": {},
        }
        (directory / "manifest.json").write_text(json.dumps(manifest))
        (directory / "events.jsonl").write_text(
            "".join(json.dumps(e) + "\n" for e in events)
        )
        return {
            "run": str(directory),
            "manifest_sha256": digest_file(directory / "manifest.json"),
            "events_sha256": digest_file(directory / "events.jsonl"),
        }

    def _attempt(
        self, stages, aid="attempt", selected=True, sid="subject", header="renamed"
    ):
        self.data["attempts"].append(
            {
                "attempt_id": aid,
                "family_id": "family",
                "selected": selected,
                "stages": stages,
            }
        )
        self.data["sequences"].append(
            {
                "subject_id": sid,
                "attempt_id": aid,
                "alignment_header": header,
                "source_kind": "original_cds",
                "source_header": self.header,
                "sequence_sha256": _hash(self.sequence),
            }
        )

    def _run(self):
        self.input.write_text(json.dumps(self.data))
        return run_locus_summary(self.args)

    def _rows(self, root, name):
        return [
            json.loads(line)
            for line in (root / (name + ".jsonl")).read_text().splitlines()
        ]

    def test_excluded_disruption_remains_counted_once(self):
        self._attempt([self._stage(output="", exclude=True)])
        result = self._run()
        row = self._rows(result, "sequence-attempts")[0]
        self.assertEqual(row["participation"], "excluded")
        self.assertEqual(row["original_headers"], [self.header])
        self.assertEqual(row["genomic_assessment"], "candidate_disruption")
        summary = self._rows(result, "sample-summary")[0]
        self.assertEqual(summary["excluded_loci"], 1)
        self.assertEqual(summary["candidate_disruption_loci"], 1)
        self.assertIsNone(summary["confirmed_gene_loss_loci"])
        self.assertTrue(
            all(
                r["distinct_loci"] == 1
                for r in self._rows(result, "sample-exclusion-reasons")
            )
        )

    def test_complete_chain_retention_and_post_exclusion(self):
        initial = f">renamed\n{self.sequence}\n"
        aligned = f">renamed\n---{self.sequence}\n"
        self._attempt(
            [
                self._stage(),
                self._stage("align_cds", source=initial, output=aligned),
                self._stage("align_post", source=aligned),
            ]
        )
        result = self._run()
        row = self._rows(result, "sequence-attempts")[0]
        self.assertEqual(row["participation"], "retained")
        self.assertTrue(row["sequence_changed"])
        self.assertEqual(
            row["coordinate_map_status"], "unavailable_in_alignment_provenance_v1"
        )
        self.data["attempts"][0]["stages"][-1] = self._stage(
            "align_post", source=aligned, output="", exclude=True
        )
        result = self._run()
        self.assertEqual(
            self._rows(result, "sequence-attempts")[0]["participation"], "excluded"
        )

    def test_locus_rejection_is_not_individual_exclusion(self):
        self._attempt([self._stage(status="rejected", reject=True)])
        row = self._rows(self._run(), "sequence-attempts")[0]
        self.assertEqual(row["participation"], "locus_rejected")
        self.assertFalse(row["exclusions"])
        self.assertTrue(row["locus_rejections"])

    def test_failed_skipped_and_running_are_not_retained(self):
        for state, expected in (
            ("failed", "failed"),
            ("skipped", "unvalidated_skip"),
            ("running", "incomplete"),
        ):
            with self.subTest(state=state):
                self.data["attempts"], self.data["sequences"] = [], []
                self._attempt([self._stage("align_post", status=state)])
                row = self._rows(self._run(), "sequence-attempts")[0]
                self.assertEqual(row["participation"], expected)

    def test_unfinished_chain_not_called_final_retention(self):
        self._attempt([self._stage()])
        self.assertEqual(
            self._rows(self._run(), "sequence-attempts")[0]["participation"],
            "incomplete",
        )

    def test_selected_attempt_not_latest_and_history_retained(self):
        self._attempt([self._stage(output="", exclude=True)], aid="original")
        self._attempt([self._stage("align_post")], aid="alternative", selected=False)
        result = self._run()
        self.assertEqual(len(self._rows(result, "sequence-attempts")), 2)
        self.assertEqual(
            self._rows(result, "locus-sample")[0]["participation"], "excluded"
        )
        self.data["attempts"][0]["selected"] = False
        self.assertEqual(
            self._rows(self._run(), "locus-sample")[0]["participation"], "not_linked"
        )
        for attempt in self.data["attempts"]:
            attempt["selected"] = True
        with self.assertRaisesRegex(TwigError, "at most one"):
            self._run()

    def test_missing_subject_and_not_supplied_are_not_absence(self):
        self.data["universe"].append({"family_id": "missing", "sample_id": "target"})
        self._attempt([self._stage(source=">other\nATG\n")])
        result = self._run()
        rows = self._rows(result, "locus-sample")
        self.assertEqual(
            [r["participation"] for r in rows], ["not_supplied", "not_linked"]
        )
        self.assertTrue(all(r["loss_status"] == "not_assessed" for r in rows))
        self.assertEqual(self._rows(result, "sample-summary")[0]["requested_loci"], 2)

    def test_isoforms_copies_and_attempts_do_not_inflate_locus_counts(self):
        self.context = self._context(models=("model", "isoform", "paralog"))
        self.data["subjects"] = [
            self._subject(),
            self._subject("isoform", "isoform"),
            self._subject("paralog", "paralog", "copy2"),
        ]
        self._attempt([self._stage(output="", exclude=True)])
        result = self._run()
        locus = self._rows(result, "locus-sample")[0]
        self.assertEqual((locus["copy_count"], locus["subject_count"]), (2, 3))
        self.assertEqual(locus["participation"], "mixed")
        self.assertEqual(locus["component_participation"], ["excluded", "not_linked"])
        self.assertEqual(
            self._rows(result, "sample-summary")[0]["candidate_disruption_loci"], 1
        )

    def test_intact_copy_does_not_erase_disrupted_copy(self):
        other = self._context(models=("intact",), candidate=False, issue=True)
        spec = self._subject("intact", "intact", "copy2")
        spec["context_run"] = str(other)
        self.data["subjects"].append(spec)
        source = f">renamed\n{self.sequence}\n>intact\n{self.sequence}\n"
        output = f">intact\n{self.sequence}\n"
        self._attempt([self._stage("align_post", source=source, output=output)])
        self.data["sequences"].append(
            {
                **self.data["sequences"][0],
                "subject_id": "intact",
                "alignment_header": "intact",
            }
        )
        result = self._run()
        locus = self._rows(result, "locus-sample")[0]
        self.assertTrue(locus["candidate_disruption"])
        self.assertTrue(locus["intact_coding_model_supported"])
        self.assertTrue(locus["annotation_or_extraction_problem"])
        self.assertEqual(locus["participation"], "retained")
        self.assertEqual(
            locus["category_participation"]["candidate_disruption"]["participation"],
            "excluded",
        )
        cross = self._rows(result, "sample-category-participation")
        self.assertEqual(
            next(
                r["loci"]
                for r in cross
                if r["category"] == "candidate_disruption"
                and r["participation"] == "excluded"
            ),
            1,
        )
        self.assertEqual(
            next(
                r["loci"]
                for r in cross
                if r["category"] == "candidate_disruption"
                and r["participation"] == "retained"
            ),
            0,
        )

    def test_wrong_model_and_wrong_sequence_rejected(self):
        self.data["subjects"][0]["source_model_id"] = "other-release"
        with self.assertRaises(TwigError):
            self._run()
        self.data["subjects"][0]["source_model_id"] = "model"
        self._attempt([self._stage(source=">renamed\nATGAAA\n")])
        with self.assertRaisesRegex(TwigError, "differs"):
            self._run()

    def test_modified_events_or_artifacts_rejected(self):
        stage = self._stage()
        self._attempt([stage])
        path = Path(stage["run"]) / "events.jsonl"
        old = path.read_text()
        path.write_text(old + "\n")
        with self.assertRaisesRegex(TwigError, "Modified alignment events"):
            self._run()
        path.write_text(old)
        (path.parent / "input.fa").write_text(">renamed\nATG\n")
        with self.assertRaisesRegex(TwigError, "Modified alignment artifact"):
            self._run()

    def test_broken_stage_chain_and_context_checksums_rejected(self):
        self._attempt(
            [self._stage(), self._stage("align_cds", source=">renamed\nATG\n")]
        )
        with self.assertRaisesRegex(TwigError, "hashes do not match"):
            self._run()
        self.data["attempts"], self.data["sequences"] = [], []
        with (self.context / "contexts.jsonl").open("a") as stream:
            stream.write("\n")
        with self.assertRaisesRegex(TwigError, "modified locus-context"):
            self._run()

    def test_duplicate_identity_or_universe_rejected(self):
        original = copy.deepcopy(self.data)
        self.data["universe"] *= 2
        with self.assertRaisesRegex(TwigError, "Duplicate"):
            self._run()
        self.data = original
        duplicate = copy.deepcopy(self.data["subjects"][0])
        duplicate["subject_id"] = "alias"
        self.data["subjects"].append(duplicate)
        with self.assertRaisesRegex(TwigError, "Repeated source model"):
            self._run()

    def test_reviewed_export_binding_requires_same_model_and_export_hash(self):
        export = EvidenceRun(self.root / "export", "locus-export", {})
        original = self._rows(self.context, "originals")[0]["record"]
        revised = self.sequence[3:]
        header = "source.1 [twig_reviewed]"
        record = {
            "entity": original["entity"],
            "disposition": "reviewed",
            "exported_sequence_sha256": {"cds": _hash(revised)},
        }
        for name, content in (
            ("records.jsonl", json.dumps(record) + "\n"),
            ("reviewed.cds.fa", f">{header}\n{revised}\n"),
        ):
            p = export.root / name
            p.write_text(content)
            export.artifact(p, "output_" + name, retain=False)
        export.finish("completed")
        self._attempt([self._stage("align_post", source=f">renamed\n{revised}\n")])
        self.data["sequences"][0].update(
            source_kind="reviewed_cds",
            source_header=header,
            export_run=str(export.root),
            sequence_sha256=_hash(revised),
        )
        row = self._rows(self._run(), "sequence-attempts")[0]
        self.assertEqual(row["participation"], "retained")
        self.assertNotEqual(row["sequence_sha256"], row["original_sequence_sha256"][0])

    def test_completed_evidence_is_retained_and_failed_run_preserves_latest(self):
        self._attempt([self._stage("align_post")])
        root = self._run()
        pointer = (self.root / "out/latest.json").read_text()
        manifest = json.loads((root / "manifest.json").read_text())
        for a in manifest["artifacts"]:
            path = (
                root / a["retained_path"]
                if a["retained_path"]
                else Path(a["source_path"])
            )
            self.assertEqual(digest_file(path), a["sha256"])
        self.data["sequences"][0]["sequence_sha256"] = "0" * 64
        with self.assertRaises(TwigError):
            self._run()
        self.assertEqual((self.root / "out/latest.json").read_text(), pointer)

    def test_dispatch_registration(self):
        from twig.cli.main import DISPATCH
        from twig.cli.subcommands import get_parser_locus_summary as get_parser

        self.assertEqual(DISPATCH["locus-summary"], "..locus")
        self.assertEqual(get_parser().prog, "twig locus-summary")

    def test_manifest_and_provenance_schema(self):
        try:
            import jsonschema
        except ImportError:
            self.skipTest("Optional JSON Schema checker is not installed")
        self._attempt([self._stage("align_post")])
        result = self._run()
        schemas = Path(__file__).parents[1] / "docs/schemas"
        schema = json.loads(
            (schemas / "locus-summary-manifest-v1.schema.json").read_text()
        )
        jsonschema.validate(self.data, schema)
        provenance = json.loads((schemas / "provenance-v2.schema.json").read_text())
        jsonschema.validate(
            json.loads((result / "manifest.json").read_text()), provenance
        )
        events = self._rows(result, "events")
        self.assertEqual(len(events), 1)
        for event in events:
            jsonschema.validate(event, provenance)
        del self.data["attempts"][0]["stages"][0]["events_sha256"]
        with self.assertRaises(jsonschema.ValidationError):
            jsonschema.validate(self.data, schema)
        with self.assertRaisesRegex(TwigError, "events_sha256"):
            self._run()


if __name__ == "__main__":
    unittest.main()
