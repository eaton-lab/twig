"""Reviewed exports and recovery must preserve failures, alternatives and evidence."""

import json
import os
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from twig.locus.annotation import _records
from twig.locus.cache import _cached_stage
from twig.locus.cli import get_parser_homolog_recover, get_parser_locus_export
from twig.locus.homolog_recover import _attach_genome_evidence, run_homolog_recover
from twig.locus.locus_export import _export_reasons, run_locus_export
from twig.locus.locus_validate import _assess
from twig.locus.phase import PHASE_POLICY
from twig.locus.miniprot import _parse_miniprot
from twig.utils import TwigError
import test_locus_validate_unittest as fixtures


class TestReviewedExport(unittest.TestCase):
    setUp = fixtures.TestBaselineValidation.setUp
    _inputs = fixtures.TestBaselineValidation._inputs
    _run = fixtures.TestBaselineValidation._run

    def export(self, root):
        return run_locus_export(
            get_parser_locus_export().parse_args(
                [
                    "--validation",
                    str(root),
                    "--policy",
                    "verified-phase",
                    "-o",
                    str(self.root / "export"),
                ]
            )
        )

    def test_export_preserves_ids_headers_and_separates_unresolved(self):
        root, rows = self._run()
        result = self.export(root)
        self.assertEqual(
            _records(result / "reviewed.pep.fa")["g1"][0]["sequence"], "MKP"
        )
        decision = json.loads((result / "records.jsonl").read_text())
        self.assertEqual(
            decision["original_headers"]["cds"], ["g1 functional description"]
        )
        self.assertTrue(decision["terminal_stop_omitted_from_protein"])
        self.assertEqual((result / "unresolved.loci.jsonl").read_text(), "")
        self._inputs(protein="MFFF*")
        root, rows = self._run()
        result = self.export(root)
        self.assertEqual((result / "reviewed.pep.fa").read_text(), "")
        self.assertEqual(
            _records(result / "unresolved.pep.fa")["g1"][0]["sequence"], "MFFF*"
        )
        self.assertEqual(
            json.loads((result / "unresolved.loci.jsonl").read_text()), rows[0]
        )

    def test_initial_offset_and_partial_bases_are_explicit_not_repaired(self):
        self._inputs(
            sequence="AATGAAATAAC",
            cds="ATGAAATAAC",
            protein="MK*",
            gff="chr\tt\tCDS\t1\t11\t.\t+\t1\tParent=g1\n",
        )
        root, _ = self._run()
        result = self.export(root)
        decision = json.loads((result / "records.jsonl").read_text())
        self.assertEqual(decision["disposition"], "reviewed")
        self.assertEqual(decision["initial_bases_removed_from_raw_genomic_CDS"], 1)
        self.assertEqual(decision["terminal_partial_bases_retained"], 1)
        self.assertEqual(
            _records(result / "reviewed.cds.fa")["g1"][0]["sequence"], "ATGAAATAAC"
        )

    def test_ambiguous_phase_and_disruptions_never_exported_as_reviewed(self):
        _, rows = self._run()
        r = rows[0]
        r["phase_resolution"] = {"status": "ambiguous"}
        self.assertIn("unresolved_phase", _export_reasons(r))
        r["phase_resolution"]["status"] = "resolved"
        r["reconstructed_phase_adjusted_CDS"] = "ATGTAATAA"
        self.assertIn("internal_stop_in_reviewed_frame", _export_reasons(r))

    def test_real_kansu_reviewed_and_unresolved_phase_decisions(self):
        fixtures_path = Path(
            os.environ.get(
                "TWIG_PHASE_FIXTURE",
                Path(__file__).parent / "fixtures/locus/synthetic-phase.json",
            )
        )
        for fixture in json.loads(fixtures_path.read_text()):
            if fixture["assembly"] not in {"Pedicularis_kansuensis", "SyntheticReview"}:
                continue
            original = fixture["record"]
            with self.subTest(model=original["source_sequence_id"]):
                result = _assess(
                    original["source_sequence_id"],
                    original["cds_id"],
                    original["protein_id"],
                    {
                        "features": original["features"],
                        "stop_features": original["stop_features"],
                        "issues": [],
                    },
                    {original["cds_id"]: original["original_cds_records"]},
                    {original["protein_id"]: original["original_protein_records"]},
                    1,
                    {"policy": PHASE_POLICY},
                )
                reasons = _export_reasons(result)
                if fixture["expected_status"] == "ambiguous":
                    self.assertIn("unresolved_phase", reasons)
                else:
                    self.assertEqual(reasons, [])
                self.assertEqual(
                    result["source_phase_assessment"]["model_integrity"],
                    original["model_integrity"],
                )

    def test_corrupted_validation_not_accepted(self):
        root, _ = self._run()
        with (root / "loci.jsonl").open("a") as stream:
            stream.write("\n")
        with self.assertRaisesRegex(TwigError, "modified validation"):
            self.export(root)
        self.assertFalse((self.root / "export/latest.json").exists())


def gff(query="q", strand="+", fs=1, stops=2):
    return (
        "##gff-version 3\n"
        f"##PAF\t{query}\t31\t0\t31\t{strand}\tchr\t100\t0\t93\t90\t93\t0\tfs:i:{fs}\tst:i:{stops}\tcg:Z:31M\n"
        f"chr\tminiprot\tmRNA\t1\t96\t10\t{strand}\t.\tID=MP1;Target={query} 1 31\n"
        f"chr\tminiprot\tCDS\t1\t93\t10\t{strand}\t0\tParent=MP1\n"
        f"chr\tminiprot\tstop_codon\t94\t96\t.\t{strand}\t0\tParent=MP1\n"
    )


class TestBackendEvidence(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.output = self.root / "out.gff"
        self.refs = {"q": {"sequence": "M" + "K" * 30}}

    def test_stops_frameshifts_and_softmask_retained_on_both_strands(self):
        genome = self.root / "genome.fa"
        sequence = "atg" + "AAA" * 30 + "taa"
        genome.write_text(">chr original\n" + sequence + "\n")
        for strand in ("+", "-"):
            self.output.write_text(gff(strand=strand))
            models = _parse_miniprot(self.output, self.refs)
            _attach_genome_evidence(genome, models, 10)
            self.assertEqual(models[0]["backend_frameshifts"], 1)
            self.assertEqual(models[0]["backend_internal_stops"], 2)
            self.assertEqual(models[0]["genomic_window"]["sequence"], sequence)
            self.assertEqual(
                models[0]["inferred_exon_concatenation"],
                sequence[:93] if strand == "+" else "TTT" * 30 + "cat",
            )
            self.assertTrue(models[0]["genomic_window"]["left_flank_clipped"])

    def test_nohit_distinct_from_empty_truncated_unknown_or_mismatched_output(self):
        self.output.write_text("##gff-version 3\n")
        self.assertEqual(_parse_miniprot(self.output, self.refs), [])
        for text in (
            "",
            gff(query="unknown"),
            gff().split("chr\tminiprot")[0],
            gff().replace("q\t31", "q\t32"),
            gff().replace("Parent=MP1", "Parent=absent"),
        ):
            self.output.write_text(text)
            with self.assertRaises(TwigError):
                _parse_miniprot(self.output, self.refs)

    def test_alternative_hits_are_not_merged(self):
        self.output.write_text(gff() + gff(strand="-").replace("MP1", "MP2"))
        self.assertEqual(len(_parse_miniprot(self.output, self.refs)), 2)

    def test_cache_warm_corrupted_and_failed_generations(self):
        calls = []

        def produce(directory):
            calls.append(directory)
            (directory / "out").write_text("evidence")
            (directory / "stderr.log").write_text("log")

        def cached():
            return _cached_stage(
                self.root,
                "search",
                {"version": 1},
                ["out", "stderr.log"],
                produce,
                "run1",
                "reuse",
            )

        cold, _ = cached()
        warm, result = cached()
        self.assertEqual(cold, warm)
        self.assertEqual(result["status"], "hit")
        (cold / "stderr.log").write_text("corrupted")
        new, result = cached()
        self.assertNotEqual(new, cold)
        self.assertEqual(len(calls), 2)
        self.assertTrue(cold.exists())

        def fail(directory):
            (directory / "out").write_text("incomplete")
            raise TwigError("failed")

        with self.assertRaises(TwigError):
            _cached_stage(self.root, "failure", {}, ["out"], fail, "r", "reuse")
        self.assertEqual(list((self.root / "failure").glob("*/latest.json")), [])


class TestRecoveryWorkflow(unittest.TestCase):
    setUp = fixtures.TestBaselineValidation.setUp
    _inputs = fixtures.TestBaselineValidation._inputs
    _run = fixtures.TestBaselineValidation._run

    def prepare(self):
        self._inputs(sequence="ATG" + "AAA" * 30 + "TAA", protein="M" + "K" * 30 + "*")
        root, rows = self._run()
        model = rows[0]
        ref = {
            k: model["entity"][k]
            for k in ("sample_id", "assembly_release", "annotation_release")
        }
        ref.update(
            reference_id="ref1",
            family_id="family1",
            protein_fasta=str(self.root / "pep.fa"),
            protein_id="g1",
            validation_run=str(root),
            source_model_id=model["entity"]["model_id"],
        )
        (self.root / "references.json").write_text(
            json.dumps({"schema_version": 1, "references": [ref]})
        )
        manifest = json.loads(self.manifest.read_text())
        manifest["samples"][0]["sample_id"] = "target"
        manifest["samples"].append(
            {**manifest["samples"][0], "sample_id": "unavailable", "genome": None}
        )
        self.manifest.write_text(json.dumps(manifest))
        (self.root / "targets.tsv").write_text(
            "family_id\tsample_id\treason\nfamily1\ttarget\theldout\nfamily1\tunavailable\tmissing_genome\nunknown\ttarget\tno_reference\n"
        )
        backend = self.root / "miniprot"
        backend.write_text("#!/bin/sh\necho mock-version\n")
        backend.chmod(0o755)
        return get_parser_homolog_recover().parse_args(
            [
                "--manifest",
                str(self.manifest),
                "--references",
                str(self.root / "references.json"),
                "--targets",
                str(self.root / "targets.tsv"),
                "--miniprot",
                str(backend),
                "--cache-dir",
                str(self.root / "cache"),
                "-o",
                str(self.root / "recovery"),
            ]
        )

    def backend(self, argv, directory, stdout, timeout):
        (directory / "command.json").write_text(json.dumps(argv))
        (directory / "stderr.log").write_text("backend evidence")
        if "-d" in argv:
            (directory / "index.mpi").write_bytes(b"index")
            (directory / stdout).touch()
        else:
            query = Path(argv[-1]).read_text().splitlines()[0][1:]
            (directory / stdout).write_text(gff(query=query, fs=0, stops=0))

    def test_cold_warm_all_requests_and_source_evidence(self):
        args = self.prepare()
        with patch(
            "twig.locus.homolog_recover._command", side_effect=self.backend
        ) as execute:
            cold = run_homolog_recover(args)
            warm = run_homolog_recover(args)
        self.assertEqual(execute.call_count, 2)
        self.assertEqual(
            (cold / "candidates.jsonl").read_bytes(),
            (warm / "candidates.jsonl").read_bytes(),
        )
        rows = [
            json.loads(line)
            for line in (warm / "requests.jsonl").read_text().splitlines()
        ]
        self.assertEqual(len(rows), 3)
        found = next(r for r in rows if r["status"] == "candidates_found")
        self.assertEqual(found["search_cache"]["status"], "hit")
        c = json.loads((warm / "candidates.jsonl").read_text())
        self.assertEqual(c["overlapping_annotation_models"], ["g1"])
        self.assertIsNone(c["biological_classification"])
        self.assertIn("source_mRNA_feature", c)
        manifest = json.loads((warm / "manifest.json").read_text())
        self.assertEqual(len(manifest["parent_run_ids"]), 1)
        self.assertTrue(
            any(a["role"] == "raw_miniprot_output" for a in manifest["artifacts"])
        )

    def test_failed_backend_keeps_requests_and_does_not_publish(self):
        args = self.prepare()
        with patch(
            "twig.locus.homolog_recover._command",
            side_effect=TwigError("execution failed"),
        ):
            with self.assertRaisesRegex(TwigError, "requests retained"):
                run_homolog_recover(args)
        self.assertFalse((args.outdir / "latest.json").exists())
        root = next((args.outdir / "runs").iterdir())
        rows = (root / "requests.jsonl").read_text().splitlines()
        self.assertEqual(len(rows), 3)
        self.assertTrue(all(json.loads(r)["status"] == "not_assessable" for r in rows))

    def test_target_review_binding_rejects_wrong_release_before_indexing(self):
        args = self.prepare()
        data = json.loads(args.manifest.read_text())
        reference = json.loads(args.references.read_text())["references"][0]
        data["samples"][0]["validation_run"] = reference["validation_run"]
        args.manifest.write_text(json.dumps(data))
        with patch("twig.locus.homolog_recover._command") as execute:
            with self.assertRaises(TwigError):
                run_homolog_recover(args)
        execute.assert_not_called()
        root = next((args.outdir / "runs").iterdir())
        self.assertIn(
            "Target validation release mismatch", (root / "requests.jsonl").read_text()
        )

    def test_nohit_and_dryrun_are_not_absence_or_execution_failures(self):
        args = self.prepare()
        args.dry_run = True
        with patch("twig.locus.homolog_recover._command") as execute:
            plan = run_homolog_recover(args)
        execute.assert_not_called()
        self.assertFalse((args.outdir / "latest.json").exists())
        self.assertFalse(
            json.loads((plan / "dry-run.json").read_text())["content_validated"]
        )
        args.dry_run = False

        def nohit(argv, directory, stdout, timeout):
            self.backend(argv, directory, stdout, timeout)
            if "-d" not in argv:
                (directory / stdout).write_text("##gff-version 3\n")

        with patch("twig.locus.homolog_recover._command", side_effect=nohit):
            root = run_homolog_recover(args)
        rows = [
            json.loads(x) for x in (root / "requests.jsonl").read_text().splitlines()
        ]
        self.assertEqual([r["status"] for r in rows].count("not_recovered"), 1)
        self.assertEqual((root / "candidates.jsonl").read_text(), "")
        try:
            import jsonschema
        except ImportError:
            self.skipTest("jsonschema not installed")
        schema = json.loads(
            (
                Path(__file__).parents[1] / "docs/schemas/provenance-v2.schema.json"
            ).read_text()
        )
        jsonschema.validate(json.loads((root / "manifest.json").read_text()), schema)
        for line in (root / "events.jsonl").read_text().splitlines():
            jsonschema.validate(json.loads(line), schema)

    def test_wrong_reference_release_retained_as_excluded(self):
        args = self.prepare()
        data = json.loads(args.references.read_text())
        data["references"][0]["annotation_release"] = "older"
        args.references.write_text(json.dumps(data))
        with patch("twig.locus.homolog_recover._command") as execute:
            root = run_homolog_recover(args)
        execute.assert_not_called()
        ref = json.loads((root / "references.jsonl").read_text())
        self.assertIn("reference_release_mismatch", ref["reasons"])
        self.assertEqual(ref["status"], "excluded")


if __name__ == "__main__":
    unittest.main()
