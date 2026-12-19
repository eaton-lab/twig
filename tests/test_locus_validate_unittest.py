"""Regression tests for annotation identity, extraction, and retained evidence."""

import gzip
import os
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from twig.locus.annotation import _annotation, _extract, _translate
from twig.locus.cli import get_parser_locus_validate
from twig.locus.locus_validate import _assess, run_locus_validate
from twig.locus.phase import PHASE_POLICY, _resolve_phases
from twig.utils import TwigError
from twig.utils.provenance_schema import EvidenceRun, digest_file


class TestBaselineValidation(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.out = self.root / "output"
        self.manifest = self.root / "inputs.json"
        self._inputs()

    def _inputs(self, sequence="ATGAAACCCTAA", protein="MKP*", cds=None, gff=None):
        (self.root / "genome.fa").write_text(f">chr original contig\n{sequence}\n")
        (self.root / "cds.fa").write_text(
            f">g1 functional description\n{sequence if cds is None else cds}\n"
        )
        (self.root / "pep.fa").write_text(f">g1 protein description\n{protein}\n")
        (self.root / "model.gff").write_text(
            gff or f"chr\ttest\tCDS\t1\t{len(sequence)}\t.\t+\t0\tParent=g1\n"
        )
        row = {
            "sample_id": "plant",
            "specimen_id": "sample",
            "assembly_release": "A1",
            "annotation_release": "2025",
            "genetic_code": 1,
            "compartment": "nuclear",
            "genome": "genome.fa",
            "gff": "model.gff",
            "cds": "cds.fa",
            "pep": "pep.fa",
        }
        self.manifest.write_text(json.dumps({"schema_version": 1, "samples": [row]}))

    def _run(self, extra=()):
        args = get_parser_locus_validate().parse_args(
            ["--manifest", str(self.manifest), "-o", str(self.out), *extra]
        )
        root = run_locus_validate(args)
        rows = (
            [json.loads(x) for x in (root / "loci.jsonl").read_text().splitlines()]
            if (root / "loci.jsonl").exists()
            else []
        )
        return root, rows

    def _codes(self, result):
        return {r["code"] for r in result["observations"]}

    def test_intact_inputs_untouched_full_headers_and_hashes_retained(self):
        originals = {p: p.read_bytes() for p in self.root.iterdir()}
        root, rows = self._run()
        r = rows[0]
        self.assertEqual(r["pair_consistency"], "consistent")
        self.assertEqual(r["extraction_consistency"], "consistent")
        self.assertEqual(r["model_integrity"], "no_disruption_detected")
        self.assertIsNone(r["biological_classification"])
        self.assertEqual(
            r["original_cds_records"][0]["header"], "g1 functional description"
        )
        for p, data in originals.items():
            self.assertEqual(p.read_bytes(), data)
        manifest = json.loads((root / "manifest.json").read_text())
        self.assertEqual(manifest["schema_version"], 2)
        self.assertEqual(manifest["status"], "completed")
        for artifact in manifest["artifacts"]:
            path = (
                root / artifact["retained_path"]
                if artifact["retained_path"]
                else Path(artifact["source_path"])
            )
            self.assertEqual(digest_file(path), artifact["sha256"])
        events = [
            json.loads(x) for x in (root / "events.jsonl").read_text().splitlines()
        ]
        self.assertEqual(events[-1]["action"], "classify")
        self.assertEqual(events[-1]["details"]["analysis_eligibility"], "not_evaluated")

    def test_ncbi_gene_parent_keeps_distinct_protein_isoforms(self):
        # SHERM exports multiple CDS IDs under one gene, with no mRNA features.
        gff = (
            "chr\tt\tCDS\t1\t6\t.\t+\t0\tID=cds-P1;Parent=gene-G;protein_id=P1\n"
            "chr\tt\tCDS\t10\t15\t.\t+\t0\tID=cds-P1;Parent=gene-G;protein_id=P1\n"
            "chr\tt\tCDS\t1\t9\t.\t+\t0\tID=cds-P2;Parent=gene-G;protein_id=P2\n"
            "chr\tt\tgene\t1\t15\t.\t+\t.\tID=gene-G\n"
        )
        self._inputs(gff=gff)
        models = _annotation(self.root / "model.gff")
        self.assertEqual(set(models), {"cds-P1", "cds-P2"})
        self.assertEqual(len(models["cds-P1"]["features"]), 2)
        self.assertEqual(len(models["cds-P2"]["features"]), 1)
        self.assertEqual(models["cds-P1"]["attributes"]["Parent"], "gene-G")
        self.assertFalse(models["cds-P1"]["issues"])
        self.assertFalse(models["cds-P2"]["issues"])

    def test_plus_exon_phase_keeps_split_codon_bases(self):
        self._inputs(
            sequence="ATGAgggggAACCCTAA",
            cds="ATGAAACCCTAA",
            gff="chr\tt\tCDS\t1\t4\t.\t+\t0\tParent=g1\nchr\tt\tCDS\t10\t17\t.\t+\t2\tParent=g1\n",
        )
        _, rows = self._run()
        self.assertEqual(rows[0]["reconstructed_phase_adjusted_CDS"], "ATGAAACCCTAA")
        self.assertNotIn("phase_inconsistency", self._codes(rows[0]))
        self.assertEqual(rows[0]["extraction_consistency"], "consistent")

    def test_minus_gtf_transcript_order_and_phase(self):
        gff = 'chr\tt\tCDS\t1\t8\t.\t-\t2\tgene_id "gene"; transcript_id "g1";\nchr\tt\tCDS\t14\t17\t.\t-\t0\tgene_id "gene"; transcript_id "g1";\n'
        self._inputs(sequence="TTAGGGTTgggggTCAT", cds="ATGAAACCCTAA", gff=gff)
        _, rows = self._run()
        self.assertEqual(rows[0]["reconstructed_raw_CDS"], "ATGAAACCCTAA")
        self.assertEqual(rows[0]["extraction_consistency"], "consistent")
        self.assertNotIn("phase_inconsistency", self._codes(rows[0]))

    def test_stop_coordinates_span_exon_boundary(self):
        self._inputs(
            sequence="ATGTgggggAATTTTAA",
            cds="ATGTAATTTTAA",
            protein="M*F*",
            gff="chr\tt\tCDS\t1\t4\t.\t+\t0\tParent=g1\nchr\tt\tCDS\t10\t17\t.\t+\t2\tParent=g1\n",
        )
        _, rows = self._run()
        stop = next(x for x in rows[0]["observations"] if x["code"] == "internal_stop")
        self.assertEqual(stop["segments"], [[3, 4], [9, 11]])
        self.assertEqual(stop["amino_acid_position_1based"], 2)
        self.assertEqual(rows[0]["pair_consistency"], "consistent")
        self.assertEqual(rows[0]["model_integrity"], "disrupted")

    def test_minus_split_stop_coordinates(self):
        self._inputs(
            sequence="TTAAAATTgggggACAT",
            cds="ATGTAATTTTAA",
            protein="M*F*",
            gff="chr\tt\tCDS\t1\t8\t.\t-\t2\tParent=g1\nchr\tt\tCDS\t14\t17\t.\t-\t0\tParent=g1\n",
        )
        _, rows = self._run()
        stop = next(x for x in rows[0]["observations"] if x["code"] == "internal_stop")
        self.assertEqual(stop["segments"], [[13, 14], [6, 8]])

    def test_pair_matches_but_wrong_genome_or_annotation_detected(self):
        self._inputs(cds="ATGTTTCCCTAA", protein="MFP*")
        _, rows = self._run()
        self.assertEqual(rows[0]["pair_consistency"], "consistent")
        self.assertEqual(rows[0]["extraction_consistency"], "mismatch")
        self.assertIn("genome_CDS_mismatch", self._codes(rows[0]))

    def test_reused_id_mismatched_pep_is_not_pseudogene(self):
        self._inputs(protein="MFFF*")
        _, rows = self._run()
        self.assertEqual(rows[0]["pair_consistency"], "mismatch")
        self.assertEqual(rows[0]["extraction_consistency"], "consistent")
        self.assertEqual(rows[0]["model_integrity"], "no_disruption_detected")
        self.assertIsNone(rows[0]["biological_classification"])

    def test_annotation_versions_namespace_same_id(self):
        data = json.loads(self.manifest.read_text())
        data["samples"].append({**data["samples"][0], "annotation_release": "older"})
        self.manifest.write_text(json.dumps(data))
        _, rows = self._run()
        self.assertEqual(len(rows), 2)
        self.assertNotEqual(
            rows[0]["entity"]["model_id"], rows[1]["entity"]["model_id"]
        )

    def test_initial_phase_and_no_stop_free_frame_repair(self):
        self._inputs(
            sequence="AATGAAATAA",
            cds="ATGAAATAA",
            protein="MK*",
            gff="chr\tt\tCDS\t1\t10\t.\t+\t1\tParent=g1\n",
        )
        _, rows = self._run()
        self.assertEqual(rows[0]["extraction_consistency"], "consistent")
        self.assertEqual(rows[0]["model_integrity"], "partial")
        self._inputs(
            sequence="AATGAAATAA",
            cds="AATGAAATAA",
            protein="MK*",
            gff="chr\tt\tCDS\t1\t10\t.\t+\t0\tParent=g1\n",
        )
        _, rows = self._run()
        self.assertEqual(rows[0]["pair_consistency"], "mismatch")
        self.assertEqual(rows[0]["reconstructed_phase_adjusted_CDS"], "AATGAAATAA")

    def test_inconsistent_phase_does_not_produce_biological_call(self):
        self._inputs(
            sequence="ATGAgggggAACCCTAA",
            cds="ATGAAACCCTAA",
            gff="chr\tt\tCDS\t1\t4\t.\t+\t0\tParent=g1\nchr\tt\tCDS\t10\t17\t.\t+\t0\tParent=g1\n",
        )
        _, rows = self._run()
        self.assertIn("phase_inconsistency", self._codes(rows[0]))
        self.assertEqual(rows[0]["model_integrity"], "unassessed")

    def test_partial_X_and_terminal_stop_conventions(self):
        self._inputs(sequence="ATGAAAA", protein="MKX")
        _, rows = self._run()
        self.assertEqual(rows[0]["pair_consistency"], "consistent_under_convention")
        self.assertEqual(rows[0]["model_integrity"], "partial")
        self._inputs(protein="MKP")
        _, rows = self._run()
        self.assertEqual(rows[0]["pair_consistency"], "consistent")

    def test_ambiguous_codons_not_artificial_stops(self):
        self.assertEqual(_translate("GCNTANTAR"), "AX*")

    def test_duplicate_and_orphan_sequences_retained(self):
        with (self.root / "cds.fa").open("a") as f:
            f.write(">g1 duplicate\nATG\n>orphan\nATGAAA\n")
        _, rows = self._run()
        self.assertIn("duplicate_cds_id", self._codes(rows[0]))
        self.assertEqual(len(rows[0]["original_cds_records"]), 2)
        self.assertIn("missing_annotation_model", self._codes(rows[1]))
        self.assertEqual(rows[1]["source_sequence_id"], "orphan")

    def test_missing_contig_and_overlapping_cds(self):
        (self.root / "model.gff").write_text(
            "unknown\tt\tCDS\t1\t12\t.\t+\t0\tParent=g1\n"
        )
        _, rows = self._run()
        self.assertIn("missing_genome_contig", self._codes(rows[0]))
        (self.root / "model.gff").write_text(
            "chr\tt\tCDS\t1\t12\t.\t+\t0\tParent=g1\n" * 2
        )
        _, rows = self._run()
        self.assertIn("overlapping_or_duplicate_CDS", self._codes(rows[0]))
        self.assertEqual(rows[0]["extraction_consistency"], "unassessed")

    def test_explicit_id_mapping_preserves_source_headers(self):
        (self.root / "pep.fa").write_text(">different info\nMKP*\n")
        (self.root / "map.tsv").write_text(
            "transcript_id\tcds_id\tprotein_id\ng1\tg1\tdifferent\n"
        )
        data = json.loads(self.manifest.read_text())
        data["samples"][0]["id_map"] = "map.tsv"
        self.manifest.write_text(json.dumps(data))
        _, rows = self._run()
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0]["pair_consistency"], "consistent")
        self.assertEqual(
            rows[0]["original_protein_records"][0]["header"], "different info"
        )

    def test_exception_is_unassessed_not_a_pseudogene(self):
        self._inputs(
            sequence="ATGTGATAA",
            protein="MU*",
            gff="chr\tt\tCDS\t1\t9\t.\t+\t0\tParent=g1;transl_except=(pos:4..6,aa:Sec)\n",
        )
        _, rows = self._run()
        self.assertIn("unsupported_convention", self._codes(rows[0]))
        self.assertEqual(rows[0]["model_integrity"], "unassessed")
        self.assertEqual(rows[0]["pair_consistency"], "unassessed")

    def test_gzip_fasta_and_gff3_escaped_parent(self):
        self._inputs(gff="chr\tt\tCDS\t1\t12\t.\t+\t0\tParent=g%3B1\n")
        (self.root / "cds.fa").write_text(">g;1\nATGAAACCCTAA\n")
        with gzip.open(self.root / "pep.fa.gz", "wt") as f:
            f.write(">g;1\nMKP*\n")
        data = json.loads(self.manifest.read_text())
        data["samples"][0]["pep"] = "pep.fa.gz"
        self.manifest.write_text(json.dumps(data))
        _, rows = self._run()
        self.assertEqual(rows[0]["source_sequence_id"], "g;1")
        self.assertEqual(rows[0]["pair_consistency"], "consistent")

    def test_failed_run_and_dry_run_do_not_replace_success(self):
        good, _ = self._run()
        original = (self.out / "latest.json").read_bytes()
        dry, _ = self._run(["--dry-run"])
        self.assertNotEqual(good, dry)
        self.assertEqual((self.out / "latest.json").read_bytes(), original)
        (self.root / "model.gff").write_text("broken\n")
        with self.assertRaises(TwigError):
            self._run()
        self.assertEqual((self.out / "latest.json").read_bytes(), original)
        manifests = [
            json.loads(p.read_text())
            for p in (self.out / "runs").glob("*/manifest.json")
        ]
        self.assertEqual(sum(x["status"] == "failed" for x in manifests), 1)

    def test_source_change_invalidates_run(self):
        def mutate(path, models):
            _extract(path, models)
            path.write_text(">chr\nATG\n")

        with patch("twig.locus.locus_validate._extract", side_effect=mutate):
            with self.assertRaisesRegex(TwigError, "Input changed"):
                self._run()
        self.assertFalse((self.out / "latest.json").exists())

    def test_repeated_internal_stops_are_retained(self):
        for count in (69, 131):
            with self.subTest(count=count):
                self._inputs(
                    sequence="ATG" + "TAAGCC" * count + "TGA",
                    protein="M" + "*A" * count + "*",
                )
                _, rows = self._run()
                result = rows[0]
                self.assertEqual(result["pair_consistency"], "consistent")
                self.assertEqual(result["extraction_consistency"], "consistent")
                self.assertEqual(result["model_integrity"], "disrupted")
                self.assertEqual(
                    sum(x["code"] == "internal_stop" for x in result["observations"]),
                    count,
                )
                self.assertIsNone(result["biological_classification"])

    def test_separate_gtf_stop_codon_is_an_extraction_convention(self):
        self._inputs(
            gff='chr\tt\tCDS\t1\t9\t.\t+\t0\ttranscript_id "g1";\nchr\tt\tstop_codon\t10\t12\t.\t+\t0\ttranscript_id "g1";\n'
        )
        _, rows = self._run()
        self.assertEqual(
            rows[0]["extraction_consistency"], "consistent_under_convention"
        )
        self.assertIn("CDS_includes_separate_stop_codon", self._codes(rows[0]))
        self.assertNotIn("terminal_stop_absent", self._codes(rows[0]))

    def test_duplicate_annotation_id_is_not_merged_into_valid_gene(self):
        self._inputs(
            gff="chr\tt\tmRNA\t1\t12\t.\t+\t.\tID=g1\n" * 2
            + "chr\tt\tCDS\t1\t12\t.\t+\t0\tParent=g1\n"
        )
        _, rows = self._run()
        self.assertIn("duplicate_annotation_id", self._codes(rows[0]))
        self.assertEqual(rows[0]["extraction_consistency"], "unassessed")

    def test_alternative_start_and_unsupported_genetic_code(self):
        self._inputs(sequence="TTGAAACCCTAA", protein="MKP*")
        _, rows = self._run()
        self.assertEqual(rows[0]["pair_consistency"], "consistent_under_convention")
        data = json.loads(self.manifest.read_text())
        data["samples"][0]["genetic_code"] = 11
        self.manifest.write_text(json.dumps(data))
        _, rows = self._run()
        self.assertIn("unsupported_genetic_code", self._codes(rows[0]))
        self.assertEqual(rows[0]["pair_consistency"], "unassessed")
        self.assertEqual(rows[0]["model_integrity"], "unassessed")

    def test_cli_registration_and_unknown_stages_not_exposed(self):
        from twig.cli.main import main

        self.assertEqual(
            main(f"locus-validate --manifest {self.manifest} -o {self.out}"), 0
        )
        with self.assertRaises(SystemExit):
            get_parser_locus_validate().parse_args(
                [
                    "--manifest",
                    str(self.manifest),
                    "-o",
                    str(self.out),
                    "--stage",
                    "automatic-repair",
                ]
            )

    def test_initial_phase_in_export_explains_protein(self):
        self._inputs(
            sequence="AATGAAATAA",
            protein="MK*",
            gff="chr\tt\tCDS\t1\t10\t.\t+\t1\tParent=g1\n",
        )
        _, rows = self._run()
        self.assertEqual(rows[0]["pair_consistency"], "consistent_under_convention")
        self.assertEqual(
            rows[0]["extraction_consistency"], "consistent_under_convention"
        )
        self.assertIn("protein_matches_GFF_initial_phase", self._codes(rows[0]))

    def _review(self):
        data = json.loads(self.manifest.read_text())
        row = data["samples"][0]
        review = {
            "schema_version": 1,
            "policy": PHASE_POLICY,
            **{
                k: row[k]
                for k in ("sample_id", "assembly_release", "annotation_release")
            },
            "source_sha256": {
                k: digest_file(self.root / row[k])
                for k in ("genome", "gff", "cds", "pep")
            },
            "evidence": {"method": "Synthetic continuity regression"},
            "parent_run_id": "original-pilot",
        }
        (self.root / "review.json").write_text(json.dumps(review))
        row["phase_review"] = "review.json"
        self.manifest.write_text(json.dumps(data))

    def test_reviewed_inverse_preserves_source_phases_and_literal_assessment(self):
        self._inputs(
            sequence="ATGAGGGGGAACCCTAA",
            cds="ATGAAACCCTAA",
            gff="chr\tt\tCDS\t1\t4\t.\t+\t0\tParent=g1\nchr\tt\tCDS\t10\t17\t.\t+\t1\tParent=g1\n",
        )
        old_root, old = self._run()
        old_bytes = (old_root / "loci.jsonl").read_bytes()
        self._review()
        root, rows = self._run()
        r = rows[0]
        self.assertEqual(r["phase_resolution"]["selected_encoding"], "codon_offset")
        self.assertEqual([f["phase"] for f in r["features"]], [0, 1])
        self.assertEqual(r["phase_resolution"]["effective_phases"], [0, 2])
        self.assertEqual(r["model_integrity"], "no_disruption_detected")
        self.assertEqual(r["source_phase_assessment"]["model_integrity"], "unassessed")
        self.assertEqual(
            r["source_phase_assessment"]["observations"], old[0]["observations"]
        )
        self.assertEqual((old_root / "loci.jsonl").read_bytes(), old_bytes)
        manifest = json.loads((root / "manifest.json").read_text())
        self.assertEqual(manifest["parent_run_ids"], ["original-pilot"])
        self.assertIn("phase_review", {a["role"] for a in manifest["artifacts"]})
        self.assertTrue(
            any(
                json.loads(line)["stage"] == "source_phase"
                for line in (root / "events.jsonl").read_text().splitlines()
            )
        )

    def test_review_does_not_hide_real_stop_in_resolved_frame(self):
        self._inputs(
            sequence="ATGTGGGGGAGCCCTAA",
            cds="ATGTAGCCCTAA",
            protein="M*P*",
            gff="chr\tt\tCDS\t1\t4\t.\t+\t0\tParent=g1\nchr\tt\tCDS\t10\t17\t.\t+\t1\tParent=g1\n",
        )
        self._review()
        _, rows = self._run()
        self.assertEqual(rows[0]["model_integrity"], "disrupted")
        stop = next(o for o in rows[0]["observations"] if o["code"] == "internal_stop")
        self.assertEqual(stop["segments"], [[3, 4], [9, 11]])

    def test_review_ambiguous_initial_offset_retains_literal_stops_without_selecting_frame(
        self,
    ):
        self._inputs(
            sequence="AATGAAATAA",
            cds="AATGAAATAA",
            protein="NEI",
            gff="chr\tt\tCDS\t1\t10\t.\t+\t2\tParent=g1\n",
        )
        self._review()
        _, rows = self._run()
        r = rows[0]
        self.assertEqual(r["phase_resolution"]["status"], "ambiguous")
        self.assertIsNone(r["reconstructed_phase_adjusted_CDS"])
        self.assertEqual(r["model_integrity"], "unassessed")
        self.assertEqual(r["source_phase_assessment"]["model_integrity"], "disrupted")
        self.assertIn(
            "internal_stop",
            {o["code"] for o in r["source_phase_assessment"]["observations"]},
        )
        self.assertNotIn("internal_stop", self._codes(r))
        self.assertNotIn(
            "phase_convention_review",
            {o["code"] for o in r["source_phase_assessment"]["observations"]},
        )
        self.assertEqual(r["pair_consistency"], "consistent")

    def test_review_both_invalid_is_not_repaired(self):
        self._inputs(
            sequence="ATGAGGGGGAACCCTAA",
            cds="ATGAAACCCTAA",
            gff="chr\tt\tCDS\t1\t4\t.\t+\t0\tParent=g1\nchr\tt\tCDS\t10\t17\t.\t+\t0\tParent=g1\n",
        )
        self._review()
        _, rows = self._run()
        self.assertEqual(rows[0]["phase_resolution"]["status"], "conflicting")
        self.assertEqual(rows[0]["model_integrity"], "unassessed")

    def test_ambiguous_review_does_not_use_literal_phase_to_explain_pair(self):
        self._inputs(
            sequence="AATGAAATAA",
            cds="AATGAAATAA",
            protein="MK*",
            gff="chr\tt\tCDS\t1\t10\t.\t+\t1\tParent=g1\n",
        )
        self._review()
        _, rows = self._run()
        self.assertEqual(
            rows[0]["source_phase_assessment"]["pair_consistency"],
            "consistent_under_convention",
        )
        self.assertEqual(rows[0]["pair_consistency"], "mismatch")
        self.assertEqual(rows[0]["phase_resolution"]["status"], "ambiguous")

    def test_multiple_exons_do_not_guarantee_unique_initial_offset(self):
        result = _resolve_phases(
            [
                {"phase": 1, "start": 0, "end": 6, "line": 1},
                {"phase": 1, "start": 8, "end": 14, "line": 2},
            ]
        )
        self.assertEqual(result["status"], "ambiguous")
        self.assertIsNone(result["effective_phases"])

    def test_phase_review_rejects_wrong_release_or_modified_sources(self):
        for change in ("release", "source", "policy", "evidence"):
            with self.subTest(change=change):
                self._inputs()
                self._review()
                review = json.loads((self.root / "review.json").read_text())
                if change == "release":
                    review["annotation_release"] = "unreviewed"
                elif change == "source":
                    (self.root / "model.gff").write_text(
                        (self.root / "model.gff").read_text() + "# changed\n"
                    )
                elif change == "policy":
                    review["policy"] = "pick_stopfree"
                else:
                    review["evidence"] = {}
                (self.root / "review.json").write_text(json.dumps(review))
                with self.assertRaises(TwigError):
                    self._run()
                self.assertFalse((self.out / "latest.json").exists())

    def test_phase_continuity_distinguishes_initial_partial_offset(self):
        features = [
            {"phase": 1, "start": 0, "end": 4, "line": 1},
            {"phase": 2, "start": 8, "end": 15, "line": 2},
        ]
        result = _resolve_phases(features)
        self.assertEqual(result["selected_encoding"], "codon_offset")
        self.assertEqual(result["effective_phases"], [2, 1])

    def test_real_release_phase_regressions(self):
        path = Path(
            os.environ.get(
                "TWIG_PHASE_FIXTURE",
                Path(__file__).parent / "fixtures/locus/synthetic-phase.json",
            )
        )
        for fixture in json.loads(path.read_text()):
            r = fixture["record"]
            with self.subTest(
                assembly=fixture["assembly"], model=r["source_sequence_id"]
            ):
                model = {
                    "features": r["features"],
                    "stop_features": r["stop_features"],
                    "issues": [],
                }
                original = json.dumps(model, sort_keys=True)
                result = _assess(
                    r["source_sequence_id"],
                    r["cds_id"],
                    r["protein_id"],
                    model,
                    {r["cds_id"]: r["original_cds_records"]},
                    {r["protein_id"]: r["original_protein_records"]},
                    1,
                    {"policy": PHASE_POLICY},
                )
                kind = fixture["expected_status"]
                expected = {
                    "inverse_only": "resolved",
                    "standard_only": "resolved",
                    "neither": "conflicting",
                }.get(kind, kind)
                self.assertEqual(result["phase_resolution"]["status"], expected)
                self.assertEqual(
                    result["source_phase_assessment"]["model_integrity"],
                    r["model_integrity"],
                )
                self.assertEqual(json.dumps(model, sort_keys=True), original)
                if expected in {"conflicting", "ambiguous"}:
                    self.assertEqual(result["model_integrity"], "unassessed")
                if kind == "inverse_only":
                    self.assertEqual(
                        result["phase_resolution"]["selected_encoding"], "codon_offset"
                    )

    def test_reviewed_bundle_and_policy_match_schemas(self):
        try:
            import jsonschema
        except ImportError:
            self.skipTest("jsonschema not installed")
        self._review()
        root, _ = self._run()
        schema_root = Path(__file__).parents[1] / "docs/schemas"
        policy_schema = json.loads(
            (schema_root / "locus-phase-review-v1.schema.json").read_text()
        )
        jsonschema.validate(
            json.loads((self.root / "review.json").read_text()), policy_schema
        )
        provenance_schema = json.loads(
            (schema_root / "provenance-v2.schema.json").read_text()
        )
        jsonschema.validate(
            json.loads((root / "manifest.json").read_text()), provenance_schema
        )
        for line in (root / "events.jsonl").read_text().splitlines():
            jsonschema.validate(json.loads(line), provenance_schema)

    def test_v2_bundles_validate_against_shared_schema(self):
        try:
            import jsonschema
        except ImportError:
            self.skipTest("Optional JSON Schema checker is not installed")
        schema_path = (
            Path(__file__).parents[1] / "docs/schemas/provenance-v2.schema.json"
        )
        schema = json.loads(schema_path.read_text())
        root, _ = self._run()
        jsonschema.validate(json.loads((root / "manifest.json").read_text()), schema)
        for line in (root / "events.jsonl").read_text().splitlines():
            jsonschema.validate(json.loads(line), schema)


class TestSharedEvidence(unittest.TestCase):
    def test_unknown_links_and_finalized_run_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            run = EvidenceRun(Path(directory), "test", {})
            with self.assertRaises(ValueError):
                run.event("test", "observe", {}, {}, ["missing"])
            run.finish("completed")
            with self.assertRaises(RuntimeError):
                run.event("test", "observe", {}, {}, [])


if __name__ == "__main__":
    unittest.main()
