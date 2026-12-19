"""Regression tests for bounded revisions, exact evidence and no silent repairs."""

import copy
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from twig.locus.cli import get_parser_locus_revise, get_parser_locus_validate
from twig.locus.locus_revise import (
    _decision,
    _positions,
    _proposals,
    _trace,
    run_locus_revise,
)
from twig.locus.locus_validate import run_locus_validate
from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file


def _record(sequence="ATGAAACCCTAA"):
    return dict(
        entity=dict(model_id="model"),
        original_cds_records=[dict(header="g1 annotation", sequence=sequence)],
        original_protein_records=[dict(header="g1 protein", sequence="MKP*")],
        features=[
            dict(
                contig="chr",
                start=10,
                end=22,
                strand="+",
                phase=0,
                sequence="ATGAAACCCTAA",
            )
        ],
        reconstructed_phase_adjusted_CDS="ATGAAACCCTAA",
        model_integrity="no_disruption_detected",
        pair_consistency="consistent",
        extraction_consistency="consistent",
    )


class TestRevisionRules(unittest.TestCase):
    def test_verified_extraction_proposal_retains_original(self):
        record = _record("ATGGAACCCTAA")
        record.update(extraction_consistency="mismatch", pair_consistency="mismatch")
        before = copy.deepcopy(record)
        proposals, _ = _proposals(record, None, [], 2)
        self.assertEqual(
            [p["kind"] for p in proposals],
            ["original", "annotation_consistent_extraction"],
        )
        self.assertIsNone(proposals[0]["positions"])
        self.assertEqual(proposals[1]["sequence"], "ATGAAACCCTAA")
        self.assertEqual(record, before)
        self.assertEqual(
            _decision(proposals[1]["kind"], None, dict(participation="retained")),
            "needs_review",
        )

    def test_unresolved_phase_never_repaired_by_stop_free_translation(self):
        record = _record("AATGAAACCCTAA")
        record.update(
            phase_resolution=dict(status="ambiguous"), model_integrity="unassessed"
        )
        self.assertEqual(len(_proposals(record, None, [], 2)[0]), 1)

    def test_disrupted_genome_never_replaced_with_reference(self):
        record = _record("ATGTAACCCTAA")
        record.update(
            model_integrity="disrupted", reconstructed_phase_adjusted_CDS="ATGTAACCCTAA"
        )
        self.assertEqual(len(_proposals(record, None, [], 2)[0]), 1)

    def test_negative_strand_split_exons_exact_mapping(self):
        features = [
            dict(contig="c", start=1, end=4, strand="-", phase=0, sequence="AAA"),
            dict(contig="c", start=10, end=13, strand="-", phase=0, sequence="ATG"),
        ]
        self.assertEqual(
            _positions(features, "TGAAA", 1),
            [
                ("c", "-", 11),
                ("c", "-", 10),
                ("c", "-", 3),
                ("c", "-", 2),
                ("c", "-", 1),
            ],
        )
        self.assertIsNone(_positions(features, "AAAAAA"))

    def test_genomic_hypotheses_bounded_deduplicated_and_unrepaired(self):
        record = _record()
        model = dict(
            candidate_id="a",
            features=record["features"],
            inferred_exon_concatenation="ATGAAACCCTAA",
        )
        record["original_cds_records"][0]["sequence"] = "AAA"
        record["model_integrity"] = "unassessed"
        context = dict(
            candidate_metrics=[
                dict(
                    candidate_id=x,
                    independent_reference=True,
                    shared_original_coding_bases=3,
                )
                for x in ["a", "b"]
            ]
        )
        props, omitted = _proposals(
            record, context, [model, dict(model, candidate_id="b")], 1
        )
        self.assertEqual(len(props), 2)
        self.assertEqual(props[1]["source_ids"], ["a", "b"])
        self.assertEqual(omitted, [])
        self.assertEqual(
            _decision("genomic_hypothesis", None, dict(participation="retained")),
            "needs_review",
        )
        self.assertEqual(len(_proposals(record, context, [model], 0)[1]), 1)

    def test_coverage_rescue_never_becomes_verified_revision(self):
        for kind in ["original", "genomic_hypothesis", "verified_phase"]:
            self.assertEqual(
                _decision(kind, 2, dict(participation="retained")), "sensitivity_only"
            )

    def test_pretrim_trace_retains_removed_lesion(self):
        with tempfile.TemporaryDirectory() as name:
            root = Path(name)
            (root / "mask.fa").write_text(">g\nATGaaaCCCtaa\n")
            proposal = dict(
                sequence="ATGAAACCCTAA",
                positions=_positions(_record()["features"], "ATGAAACCCTAA"),
            )
            lesion = dict(
                contig="chr",
                strand="+",
                segments=[[13, 16]],
                interior_concordant_candidate=True,
            )
            runs = [
                dict(
                    root=str(root),
                    manifest=dict(workflow="align_pre"),
                    artifacts={
                        "mask.fa": dict(
                            role="command_output:-out_mask_detail", path="mask.fa"
                        )
                    },
                    snapshots=[
                        dict(
                            stage="sequence_filters",
                            records={"g": "ATGCCC"},
                            artifact="pre.fa",
                        )
                    ],
                )
            ]
            trace = _trace(proposal, dict(lesions=[lesion]), runs, "g")
            self.assertEqual(trace["lesions"][0]["bases_after_pretrim"], 0)
            self.assertEqual(trace["lesions"][0]["original_lesion"], lesion)
            self.assertEqual(trace["posttrim_genomic_map"], "not_inferred")
            (root / "mask.fa").write_text(">g\nATGaaaCCGtaa\n")
            with self.assertRaisesRegex(TwigError, "mask"):
                _trace(proposal, dict(lesions=[lesion]), runs, "g")

    def test_posttrim_trace_reports_masked_bases_with_unique_anchor(self):
        sequence = "AAACCTAA"
        proposal = {
            "sequence": sequence,
            "positions": [("chr", "+", pos) for pos in range(10, 18)],
        }
        lesion = dict(contig="chr", strand="+", segments=[[13, 15]])
        runs = [
            dict(
                root="/unused",
                manifest=dict(workflow=workflow),
                artifacts={},
                snapshots=[dict(stage=stage, records=records, artifact="record.fa")],
            )
            for workflow, stage, records in [
                ("align_pre", "sequence_filters", {"g": sequence}),
                ("align_cds", "alignment", {"g": "AAA!CCTAA", "ref": "GGGCCCTAG"}),
                ("align_post", "final_export", {"g": "NNN", "ref": "CCC"}),
            ]
        ]
        trace = _trace(proposal, {"lesions": [lesion]}, runs, "g")
        self.assertEqual(trace["posttrim_genomic_map"], "exact_codon_subsequence")
        self.assertEqual(trace["lesions"][0]["final_nt_columns_0based"], [1, 2])
        self.assertEqual(trace["lesions"][0]["final_site_bases"], "NN")

        # The retained pattern could now map to either of two raw codons.
        runs[1]["snapshots"][0]["records"]["g"] = "AAA!CC!TA"
        runs[1]["snapshots"][0]["records"]["ref"] = "GGGCCCCCC"
        proposal["sequence"] = "AAACCTA"
        proposal["positions"].pop()
        trace = _trace(proposal, {"lesions": [lesion]}, runs, "g")
        self.assertEqual(trace["posttrim_genomic_map"], "not_inferred")
        self.assertNotIn("final_nt_columns_0based", trace["lesions"][0])


class TestRevisionCLI(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        for name, value in {
            "genome.fa": ">chr\nATGAAACCCTAA\n",
            "cds.fa": ">g1 original annotation\nATGAAACCCTAA\n",
            "pep.fa": ">g1\nMKP*\n",
            "gff": "chr\tt\tCDS\t1\t12\t.\t+\t0\tParent=g1\n",
        }.items():
            (self.root / name).write_text(value)
        manifest = self.root / "baseline.json"
        manifest.write_text(
            json.dumps(
                dict(
                    schema_version=1,
                    samples=[
                        dict(
                            sample_id="test",
                            assembly_release="a",
                            annotation_release="a",
                            compartment="nuclear",
                            genetic_code=1,
                            genome="genome.fa",
                            cds="cds.fa",
                            pep="pep.fa",
                            gff="gff",
                        )
                    ],
                )
            )
        )
        validation = run_locus_validate(
            get_parser_locus_validate().parse_args(
                ["--manifest", str(manifest), "-o", str(self.root / "validation")]
            )
        )
        record = json.loads((validation / "loci.jsonl").read_text().splitlines()[0])
        self.case = dict(
            case_id="control",
            source=dict(
                kind="validation_model",
                run=str(validation),
                model_id=record["entity"]["model_id"],
            ),
            input_fasta="cds.fa",
            input_sha256=digest_file(self.root / "cds.fa"),
            alignment_header="g1 original annotation",
        )
        self.path = self.root / "revise.json"
        self.path.write_text(json.dumps(dict(schema_version=1, cases=[self.case])))
        tool = self.root / "backend"
        tool.write_text("#!/bin/sh\nexit 0\n")
        tool.chmod(0o755)
        self.args = get_parser_locus_revise().parse_args(
            [
                "--manifest",
                str(self.path),
                "--macse",
                str(tool),
                "--trimal",
                str(tool),
                "--cache-dir",
                str(self.root / "cache"),
                "-o",
                str(self.root / "out"),
            ]
        )

    def _execute(self, directory, records, coverage, tools, timeout):
        text = "".join(f">{h}\n{s}\n" for h, s in records.items())
        stages = []
        for workflow, final in [
            ("align_pre", "sequence_filters"),
            ("align_cds", "alignment"),
            ("align_post", "final_export"),
        ]:
            root = directory / workflow
            root.mkdir()
            artifacts = []
            events = []
            for stage in ["input", final]:
                p = root / (stage + ".fa")
                p.write_text(text)
                artifacts.append(
                    dict(
                        path=p.name,
                        role=stage,
                        sha256=digest_file(p),
                        bytes=p.stat().st_size,
                    )
                )
                events.append(
                    dict(
                        stage=stage,
                        action="snapshot",
                        artifact=p.name,
                        sequence_count=len(records),
                    )
                )
            (root / "manifest.json").write_text(
                json.dumps(
                    dict(
                        schema_version=1,
                        run_id=workflow,
                        workflow=workflow,
                        status="completed",
                        artifacts=artifacts,
                    )
                )
            )
            (root / "events.jsonl").write_text(
                "".join(json.dumps(e) + "\n" for e in events)
            )
            stages.append(
                dict(
                    run=str(root),
                    manifest_sha256=digest_file(root / "manifest.json"),
                    events_sha256=digest_file(root / "events.jsonl"),
                )
            )
        (directory / "attempt.json").write_text(json.dumps(dict(stages=stages)))
        (directory / "inventory.json").write_text(
            json.dumps(
                {
                    str(p.relative_to(directory)): digest_file(p)
                    for p in directory.rglob("*")
                    if p.is_file()
                }
            )
        )

    def test_cold_warm_and_corrupt_artifact_recompute(self):
        original = (self.root / "cds.fa").read_bytes()
        with patch(
            "twig.locus.locus_revise._execute", side_effect=self._execute
        ) as backend:
            cold = run_locus_revise(self.args)
            warm = run_locus_revise(self.args)
            self.assertEqual(backend.call_count, 1)
            row = json.loads((warm / "trials.jsonl").read_text())
            self.assertEqual(row["cache"]["status"], "hit")
            self.assertFalse(row["promoted"])
            self.assertEqual(row["participation"], "retained")
            self.assertIn("original annotation", (cold / "inputs.jsonl").read_text())
            path = Path(row["execution_directory"]) / "align_post/final_export.fa"
            path.write_text("tampered")
            refreshed = run_locus_revise(self.args)
            row = json.loads((refreshed / "trials.jsonl").read_text())
            self.assertTrue(row["cache"]["invalid_previous_artifacts"])
            self.assertEqual(backend.call_count, 2)
        self.assertEqual((self.root / "cds.fa").read_bytes(), original)

    def test_modified_input_rejected_before_execution(self):
        (self.root / "cds.fa").write_text(">g1\nATG\n")
        with patch(
            "twig.locus.locus_revise._execute"
        ) as backend, self.assertRaisesRegex(TwigError, "Modified"):
            run_locus_revise(self.args)
        backend.assert_not_called()

    def test_failure_retained_and_not_cached_as_success(self):
        def failure(directory, *args):
            (directory / "execution.log").write_text("failed backend")
            raise TwigError("failed backend")

        with patch(
            "twig.locus.locus_revise._execute", side_effect=failure
        ), self.assertRaises(TwigError):
            run_locus_revise(self.args)
        self.assertFalse(list((self.root / "cache").rglob("complete.json")))
        self.assertEqual(len(list((self.root / "cache").rglob("execution.log"))), 1)
        with patch("twig.locus.locus_revise._execute", side_effect=self._execute):
            self.assertTrue(run_locus_revise(self.args).exists())


class TestRevisionWorker(unittest.TestCase):
    def test_real_stage_parsers_and_worker_termination(self):
        self._worker(False)

    def test_filter_rejection_is_a_completed_trial(self):
        self._worker(True)

    def test_anchor_sensitivity_changes_only_pretrim_anchor(self):
        self._worker(False, anchor=5)

    def test_backend_failure_keeps_diagnostic(self):
        with self.assertRaisesRegex(TwigError, "MACSE test failure"):
            self._worker(False, fail=True)

    def test_completed_stage_missing_output_fails(self):
        with self.assertRaisesRegex(TwigError, "Missing expected stage output"):
            self._worker(False, missing=True)

    def _worker(self, reject, anchor=None, *, fail=False, missing=False):
        import os
        from contextlib import ExitStack
        from twig.locus.revise_worker import _main
        from twig.seqlab import align_cds, align_post, align_pre, family_workflow
        from twig.utils.provenance import provenance_workflow, record_event
        from twig.utils.stages import _run_stage

        with tempfile.TemporaryDirectory() as name:
            root = Path(name)
            (root / "input.fa").write_text(">g\nATG\n")
            (root / "worker.json").write_text(
                json.dumps(
                    dict(
                        macse="/unused",
                        trimal="/unused",
                        coverage=None if anchor else 2,
                        mem_length=anchor,
                    )
                )
            )
            seen = []

            def stage(args, workflow):
                seen.append((workflow, vars(args)))
                output = args.out_prefix if workflow == "align_post" else args.outpath
                if workflow == "align_post":
                    output = output.with_suffix(".nt.fa")
                    if fail:
                        raise TwigError("MACSE test failure")
                    if missing:
                        return
                output.write_text(args.input.read_text())
                if reject and workflow == "align_post":
                    record_event("test", "reject_locus")
                    raise TwigError("expected filter rejection")

            # Old receipts beside a stage must never be attached to a fresh trial.
            (root / "pre.fa.provenance" / "older").mkdir(parents=True)
            (root / "pre.fa.provenance" / "older" / "manifest.json").write_text("{}")
            cwd = Path.cwd()

            # Substitute only the backend at dispatch so this test still exercises
            # the production stage parser, status handling and evidence writer.
            def dispatch(operation, parser, options, expected, prefix):
                def run(args):
                    stage(args, operation.__name__.removeprefix("run_"))

                run.__name__ = operation.__name__
                return _run_stage(
                    provenance_workflow(run), parser, options, expected, prefix
                )

            try:
                with ExitStack() as stack:
                    for module in [align_pre, align_cds, align_post]:
                        stack.enter_context(patch.object(module, "BIN_MACSE"))
                    stack.enter_context(
                        patch.object(family_workflow, "_run_stage", dispatch)
                    )
                    stack.enter_context(patch.object(align_post, "BIN_TRIMAL"))
                    _main(root / "worker.json")
            finally:
                os.chdir(cwd)
            self.assertEqual(
                [w for w, _ in seen], ["align_pre", "align_cds", "align_post"]
            )
            self.assertEqual(seen[0][1]["min_homology_coverage"], 3 if anchor else 2)
            self.assertTrue(seen[0][1]["keep"] and seen[2][1]["keep"])
            self.assertEqual(seen[0][1]["mem_length"], anchor or 6)
            self.assertEqual(seen[0][1]["min_homology_full"], 0.1)
            self.assertEqual(seen[0][1]["min_homology_internal"], 0.5)
            self.assertEqual(
                len(json.loads((root / "attempt.json").read_text())["stages"]), 3
            )
