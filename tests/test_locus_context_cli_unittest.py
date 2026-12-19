"""Integration regressions for bound context inputs, cache behavior, and failures."""

import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from twig.locus.cli import get_parser_locus_validate
from twig.locus.locus_validate import run_locus_validate
from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file


class TestContextCLI(unittest.TestCase):
    def test_manifest_context_and_provenance_schemas(self):
        try:
            import jsonschema
        except ImportError:
            self.skipTest("Optional JSON Schema checker is not installed")
        schemas = Path(__file__).parents[1] / "docs/schemas"
        jsonschema.validate(
            json.loads(self.manifest.read_text()),
            json.loads((schemas / "locus-context-manifest-v1.schema.json").read_text()),
        )
        with patch("twig.locus.locus_context._command", side_effect=self._backend):
            root = run_locus_validate(self.args)
        jsonschema.validate(
            self._rows(root, "contexts.jsonl")[0]["context"],
            json.loads((schemas / "locus-context-v2.schema.json").read_text()),
        )
        schema = json.loads((schemas / "provenance-v2.schema.json").read_text())
        jsonschema.validate(json.loads((root / "manifest.json").read_text()), schema)
        for event in self._rows(root, "events.jsonl"):
            jsonschema.validate(event, schema)

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.reference = self._baseline("reference")
        self.target = self._baseline("target")
        backend = self.root / "miniprot"
        backend.write_text("#!/bin/sh\necho mock-backend\n")
        backend.chmod(0o755)
        rr = self.reference[1]
        self.ref = {
            k: rr["entity"][k]
            for k in ("sample_id", "assembly_release", "annotation_release")
        }
        self.ref.update(
            reference_id="r1",
            family_id="family",
            protein_fasta=str(self.root / "reference/pep.fa"),
            protein_id="g1",
            validation_run=str(self.reference[0]),
            source_model_id=rr["entity"]["model_id"],
        )
        self.case = {
            "case_id": "target:g1",
            "family_id": "family",
            "validation_run": str(self.target[0]),
            "source_model_id": self.target[1]["entity"]["model_id"],
        }
        self.manifest = self.root / "context.json"
        self._manifest()
        self.args = get_parser_locus_validate().parse_args(
            [
                "--manifest",
                str(self.manifest),
                "--stage",
                "contextual",
                "--miniprot",
                str(backend),
                "--cache-dir",
                str(self.root / "cache"),
                "-o",
                str(self.root / "out"),
            ]
        )

    def _manifest(self, cases=None, refs=None, evidence=None):
        self.manifest.write_text(
            json.dumps(
                {
                    "schema_version": 1,
                    "cases": [self.case] if cases is None else cases,
                    "references": [self.ref] if refs is None else refs,
                    "supporting_evidence": evidence or [],
                }
            )
        )

    def _baseline(self, assembly, missing=False):
        directory = self.root / assembly
        directory.mkdir(exist_ok=True)
        sequence = "ATG" + "AAA" * 30 + "TAA"
        (directory / "genome.fa").write_text(">chr\n" + sequence + "\n")
        (directory / "cds.fa").write_text(
            ">g1 original functional annotation\n" + sequence + "\n"
        )
        (directory / "pep.fa").write_text(
            ">g1 protein annotation\nM" + "K" * 30 + "*\n"
        )
        (directory / "model.gff").write_text(
            "chr\tt\tCDS\t1\t96\t.\t+\t0\tParent="
            + ("other" if missing else "g1")
            + "\n"
        )
        manifest = directory / "manifest.json"
        manifest.write_text(
            json.dumps(
                {
                    "schema_version": 1,
                    "samples": [
                        {
                            "sample_id": assembly,
                            "assembly_release": "assembly1",
                            "annotation_release": "annotation1",
                            "compartment": "nuclear",
                            "genetic_code": 1,
                            "genome": "genome.fa",
                            "gff": "model.gff",
                            "cds": "cds.fa",
                            "pep": "pep.fa",
                        }
                    ],
                }
            )
        )
        root = run_locus_validate(
            get_parser_locus_validate().parse_args(
                ["--manifest", str(manifest), "-o", str(directory / "baseline")]
            )
        )
        rows = [json.loads(x) for x in (root / "loci.jsonl").read_text().splitlines()]
        return root, next(r for r in rows if r["cds_id"] == "g1")

    def _backend(self, argv, directory, stdout, timeout):
        query = Path(argv[-1]).read_text().splitlines()[0][1:]
        (directory / "command.json").write_text(json.dumps(argv))
        (directory / "stderr.log").write_text("backend log\n")
        (directory / stdout).write_text(
            "##gff-version 3\n"
            f"##PAF\t{query}\t31\t0\t31\t+\twindow\t96\t0\t93\t31\t31\t60\tcg:Z:31M\tfs:i:0\tst:i:0\n"
            f"window\tminiprot\tmRNA\t1\t96\t.\t+\t.\tID=m1;Target={query} 1 31\n"
            "window\tminiprot\tCDS\t1\t93\t.\t+\t0\tParent=m1\n"
            "window\tminiprot\tstop_codon\t94\t96\t.\t+\t0\tParent=m1\n"
        )

    def _rows(self, root, name):
        return [json.loads(x) for x in (root / name).read_text().splitlines()]

    def test_cold_warm_retain_raw_and_originals_without_exporting_sequences(self):
        original_hashes = {
            p: digest_file(p)
            for assembly in ("target", "reference")
            for p in (self.root / assembly).glob("*.fa")
        }
        with patch(
            "twig.locus.locus_context._command", side_effect=self._backend
        ) as execute:
            cold = run_locus_validate(self.args)
            warm = run_locus_validate(self.args)
        self.assertEqual(execute.call_count, 1)
        self.assertEqual(
            (cold / "candidates.jsonl").read_bytes(),
            (warm / "candidates.jsonl").read_bytes(),
        )
        self.assertEqual(
            self._rows(warm, "requests.jsonl")[0]["search_cache"]["status"], "hit"
        )
        context = self._rows(warm, "contexts.jsonl")[0]["context"]
        self.assertEqual(
            context["strong_frame_support_by_offset"], {"0": ["reference"]}
        )
        self.assertIsNone(context["biological_classification"])
        self.assertEqual(context["analysis_eligibility"], "not_evaluated")
        self.assertEqual(original_hashes, {p: digest_file(p) for p in original_hashes})
        self.assertFalse((warm / "reviewed.cds.fa").exists())
        manifest = json.loads((warm / "manifest.json").read_text())
        self.assertTrue(
            any(
                a["role"] == "window_search_alignments.gff" and a["retained_path"]
                for a in manifest["artifacts"]
            )
        )
        self.assertIn(
            "original functional annotation", (warm / "originals.jsonl").read_text()
        )

    def test_source_model_and_genome_mismatches_fail_before_search(self):
        self._manifest(cases=[{**self.case, "source_model_id": "wrong-version"}])
        with patch("twig.locus.locus_context._command") as execute, self.assertRaises(
            TwigError
        ):
            run_locus_validate(self.args)
        execute.assert_not_called()
        self._manifest()
        with (self.root / "target/genome.fa").open("a") as stream:
            stream.write("A\n")
        with patch(
            "twig.locus.locus_context._command"
        ) as execute, self.assertRaisesRegex(TwigError, "checksum"):
            run_locus_validate(self.args)
        execute.assert_not_called()

    def test_tampered_validation_and_supporting_evidence_rejected(self):
        attachment = self.root / "prior-review.json"
        attachment.write_text("{}")
        self._manifest(
            evidence=[
                {"path": str(attachment), "sha256": "0" * 64, "role": "prior_review"}
            ]
        )
        with self.assertRaisesRegex(TwigError, "Supporting evidence"):
            run_locus_validate(self.args)
        self._manifest()
        with (self.target[0] / "loci.jsonl").open("a") as stream:
            stream.write("\n")
        with self.assertRaisesRegex(TwigError, "modified validation"):
            run_locus_validate(self.args)

    def test_missing_coordinates_no_references_and_successful_nohit_differ(self):
        missing_root, missing = self._baseline("unmapped", missing=True)
        self._manifest(
            cases=[
                self.case,
                {
                    "case_id": "missing",
                    "family_id": "family",
                    "validation_run": str(missing_root),
                    "source_model_id": missing["entity"]["model_id"],
                },
                {**self.case, "case_id": "no-reference", "family_id": "other-family"},
            ]
        )

        def nohit(argv, directory, stdout, timeout):
            self._backend(argv, directory, stdout, timeout)
            (directory / stdout).write_text("##gff-version 3\n")

        with patch("twig.locus.locus_context._command", side_effect=nohit):
            root = run_locus_validate(self.args)
        rows = self._rows(root, "requests.jsonl")
        self.assertEqual(
            [r["status"] for r in rows],
            ["not_recovered", "not_assessable", "not_assessable"],
        )
        self.assertEqual(rows[1]["reason"], "missing_original_coordinates")
        self.assertEqual(rows[2]["reason"], "no_eligible_nonself_references")
        self.assertIn("not_an_absence_call", (root / "contexts.jsonl").read_text())
        self.assertIsNone(self._rows(root, "sensitivity.jsonl")[1]["comparison"])

    def test_failed_or_truncated_backend_keeps_attempt_and_successful_pointer(self):
        with patch("twig.locus.locus_context._command", side_effect=self._backend):
            good = run_locus_validate(self.args)
        pointer = (self.args.outdir / "latest.json").read_bytes()
        self.args.cache_mode = "refresh"

        def truncated(argv, directory, stdout, timeout):
            self._backend(argv, directory, stdout, timeout)
            (directory / stdout).write_text("")

        with patch(
            "twig.locus.locus_context._command", side_effect=truncated
        ), self.assertRaisesRegex(TwigError, "evidence retained"):
            run_locus_validate(self.args)
        self.assertEqual((self.args.outdir / "latest.json").read_bytes(), pointer)
        failed = next(p for p in (self.args.outdir / "runs").iterdir() if p != good)
        manifest = json.loads((failed / "manifest.json").read_text())
        self.assertEqual(manifest["status"], "failed")
        self.assertTrue(
            any(
                a["role"] == "failed_window_search_alignments.gff"
                for a in manifest["artifacts"]
            )
        )
        self.assertEqual(self._rows(failed, "requests.jsonl")[0]["status"], "failed")
        self.assertIsNone(self._rows(failed, "sensitivity.jsonl")[0]["comparison"])

    def test_corrupt_cache_recomputed_and_parameter_change_has_separate_key(self):
        with patch(
            "twig.locus.locus_context._command", side_effect=self._backend
        ) as execute:
            cold = run_locus_validate(self.args)
            raw = next(
                (self.args.cache_dir / "context-window").glob("*/*/alignments.gff")
            )
            raw.write_text("corrupt")
            repaired = run_locus_validate(self.args)
            self.args.splice_model = 0
            changed = run_locus_validate(self.args)
        self.assertEqual(execute.call_count, 3)
        a = self._rows(cold, "requests.jsonl")[0]["search_cache"]
        b = self._rows(repaired, "requests.jsonl")[0]["search_cache"]
        c = self._rows(changed, "requests.jsonl")[0]["search_cache"]
        self.assertEqual(a["key"], b["key"])
        self.assertEqual(b["status"], "recomputed")
        self.assertNotEqual(a["key"], c["key"])
        self.assertEqual(raw.read_text(), "corrupt")
        # Completed runs retain raw bytes even after cache damage.
        m = json.loads((cold / "manifest.json").read_text())
        artifact = next(
            x for x in m["artifacts"] if x["role"] == "window_search_alignments.gff"
        )
        self.assertEqual(
            digest_file(cold / artifact["retained_path"]), artifact["sha256"]
        )

    def test_self_reference_is_excluded_and_dryrun_does_not_publish(self):
        reference = {
            **self.ref,
            "sample_id": "target",
            "protein_fasta": str(self.root / "target/pep.fa"),
            "validation_run": str(self.target[0]),
            "source_model_id": self.target[1]["entity"]["model_id"],
        }
        self._manifest(refs=[reference])
        with patch("twig.locus.locus_context._command") as execute:
            root = run_locus_validate(self.args)
        execute.assert_not_called()
        self.assertEqual(
            self._rows(root, "requests.jsonl")[0]["reason"],
            "no_eligible_nonself_references",
        )
        pointer = (self.args.outdir / "latest.json").read_bytes()
        self.args.dry_run = True
        run_locus_validate(self.args)
        self.assertEqual(pointer, (self.args.outdir / "latest.json").read_bytes())

    def test_sensitivity_and_no_cache_mode_have_full_case_accounting(self):
        self.args.sensitivity = True
        self.args.cache_mode = "off"
        with patch("twig.locus.locus_context._command", side_effect=self._backend):
            root = run_locus_validate(self.args)
        self.assertEqual(len(self._rows(root, "requests.jsonl")), 5)
        self.assertEqual(len(self._rows(root, "contexts.jsonl")), 5)
        comparison = self._rows(root, "sensitivity.jsonl")[0]
        self.assertEqual(comparison["status"], "assessed")
        self.assertEqual(len(comparison["comparison"]["variants"]), 5)
        self.assertTrue((root / "private-cache").exists())


if __name__ == "__main__":
    unittest.main()
