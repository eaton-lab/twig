"""Read-evidence regressions: competing copies cannot silently repair a model."""

import copy
import json
import tempfile
import unittest
from pathlib import Path

from twig.locus.read_evidence import (
    _attach_read_evidence,
    _load_read_evidence,
    _read_flags,
    _retain_inherited_read_evidence,
)
from twig.utils import TwigError
from twig.utils.provenance_schema import EvidenceRun, digest_file


def _review(entity):
    location = {
        "assembly_id": entity["assembly_id"],
        "contig": "scaffold",
        "start": 10,
        "end": 13,
        "strand": "+",
        "coordinate_space": "genome_0based_half_open",
    }
    common = {
        "rationale": "reviewed evidence",
        "evidence_ids": ["counts"],
        "location": location,
        "details": {},
        "molecule": "DNA",
        "assignment": "cross_reference_consistent",
        "specimen_match": "unknown",
        "count_unit": "fragment",
    }
    return {
        "review_id": "review1",
        "reviewed_by": "test reviewer",
        "reviewed_at": "2026-10-22",
        "entity": entity,
        "rationale": "DNA review",
        "limitations": ["Specimen identity not established; not gene-family loss"],
        "observations": [
            {
                **common,
                "observation_id": "stop",
                "kind": "disruption",
                "status": "supported",
                "lesion": "stop",
                "supporting_count": 10,
                "callable_count": 10,
            },
            {
                **common,
                "observation_id": "hp",
                "kind": "homopolymer_discrepancy",
                "status": "unresolved",
                "details": {
                    "assembly": "A9",
                    "Illumina": "A8",
                    "automatic_correction": False,
                },
            },
            {
                "observation_id": "copy",
                "kind": "competing_copy",
                "status": "duplicate_favored",
                "location": location,
                "other_location": {**location, "contig": "chr2"},
                "rationale": "Intact expressed homolog remains",
                "relationship": "unresolved",
                "intact_coding_model": True,
                "details": {},
                "evidence_ids": ["counts"],
            },
            {
                **common,
                "observation_id": "rna",
                "kind": "transcript_assignment",
                "status": "ambiguous",
                "molecule": "RNA",
                "assignment": "ambiguous",
                "details": {"previous_MAPQ": 60, "competitive_MAPQ": [8, 10]},
            },
        ],
    }


def _write_review(root, entity):
    evidence = root / "counts.json"
    evidence.write_text('{"original_counts": [10, 10], "unchanged": true}\n')
    data = {
        "schema_version": 1,
        "sources": [
            {
                "evidence_id": "counts",
                "path": str(evidence),
                "sha256": digest_file(evidence),
                "role": "counts",
            }
        ],
        "reviews": [_review(entity)],
    }
    path = root / "read-review.json"
    path.write_text(json.dumps(data))
    return path, data


class TestReadEvidence(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.entity = {
            "sample_id": "target",
            "model_id": "model",
            "assembly_id": "assembly",
            "annotation_id": "annotation",
        }
        self.path, self.data = _write_review(self.root, self.entity)

    def _load(self):
        self.path.write_text(json.dumps(self.data))
        run = EvidenceRun(self.root / "runs", "test", {})
        return _load_read_evidence(self.path, run), run

    def test_schema_and_inherited_evidence_hashes(self):
        try:
            import jsonschema
        except ImportError:
            jsonschema = None
        if jsonschema:
            schema = json.loads(
                (
                    Path(__file__).parents[1]
                    / "docs/schemas/locus-read-evidence-v1.schema.json"
                ).read_text()
            )
            jsonschema.validate(self.data, schema)
        reviews, _ = self._load()
        record = {"entity": self.entity}
        _attach_read_evidence([record], reviews)
        run = EvidenceRun(self.root / "inherited", "test", {})
        _retain_inherited_read_evidence([record], run)
        self.assertTrue(run.manifest["artifacts"])
        (self.root / "counts.json").write_text("changed source")
        with self.assertRaisesRegex(TwigError, "inherited checksum mismatch"):
            _retain_inherited_read_evidence([record], run)

    def test_supported_disruption_and_unresolved_tract_coexist(self):
        reviews, run = self._load()
        record = {
            "entity": self.entity,
            "sequence": "ATGAAA",
            "analysis_eligibility": "not_evaluated",
        }
        original = copy.deepcopy(record)
        _attach_read_evidence([record], reviews)
        flags = _read_flags(record)
        for key in (
            "dna_supported_disruption",
            "unresolved_homopolymer",
            "competing_copy_evidence",
            "copy_relationship_unresolved",
            "ambiguous_transcript_evidence",
            "intact_homolog_evidence",
        ):
            self.assertTrue(flags[key], key)
        self.assertEqual({k: record[k] for k in original}, original)
        _attach_read_evidence([record], reviews)
        self.assertEqual(len(record["read_evidence"]["reviews"]), 1)
        for artifact in run.manifest["artifacts"]:
            self.assertEqual(
                digest_file(run.root / artifact["retained_path"]), artifact["sha256"]
            )

    def test_bad_hash_unknown_link_and_invalid_counts_rejected(self):
        for change in ("hash", "link", "count", "coordinate", "bool_count"):
            with self.subTest(change=change):
                self.path, self.data = _write_review(self.root, self.entity)
                obs = self.data["reviews"][0]["observations"][0]
                if change == "hash":
                    self.data["sources"][0]["sha256"] = "0" * 64
                if change == "link":
                    obs["evidence_ids"] = ["missing"]
                if change == "count":
                    obs["supporting_count"] = 11
                if change == "coordinate":
                    obs["location"]["end"] = 1
                if change == "bool_count":
                    obs["supporting_count"] = True
                with self.assertRaises(TwigError):
                    self._load()

    def test_wrong_version_and_duplicate_review_rejected(self):
        reviews, _ = self._load()
        with self.assertRaisesRegex(TwigError, "version mismatch"):
            _attach_read_evidence(
                [{"entity": {**self.entity, "annotation_id": "other"}}], reviews
            )
        self.data["reviews"].append(copy.deepcopy(self.data["reviews"][0]))
        with self.assertRaisesRegex(TwigError, "duplicate review_id"):
            self._load()

    def test_rna_ambiguous_single_reference_and_different_specimen_cannot_confirm(self):
        for field, value in [
            ("molecule", "RNA"),
            ("assignment", "ambiguous"),
            ("assignment", "single_reference"),
            ("specimen_match", "different"),
        ]:
            review = _review(self.entity)
            review["observations"][0][field] = value
            self.assertFalse(
                _read_flags({"read_evidence": {"reviews": [review]}})[
                    "dna_supported_disruption"
                ]
            )
        self.assertFalse(_read_flags({})["read_evidence_assessed"])

    def test_conflicting_same_site_does_not_override(self):
        review = _review(self.entity)
        alternate = copy.deepcopy(review["observations"][0])
        alternate.update(
            observation_id="refutation", status="refuted", supporting_count=0
        )
        review["observations"].append(alternate)
        flags = _read_flags({"read_evidence": {"reviews": [review]}})
        self.assertTrue(flags["conflicting_disruption_evidence"])
        self.assertFalse(flags["dna_supported_disruption"])

    def test_summary_joins_read_evidence_without_changing_participation(self):
        import test_locus_summary_unittest as summary_tests

        fixture = summary_tests.TestLocusSummary()
        fixture.setUp()
        self.addCleanup(fixture.doCleanups)
        before = fixture._run()
        path, _ = _write_review(fixture.root, self.entity)
        fixture.args.read_evidence = path
        after = fixture._run()
        rows = fixture._rows(after, "subjects")
        self.assertTrue(rows[0]["dna_supported_disruption"])
        for name in ("subjects", "locus-sample", "copy-assessments"):
            old, new = fixture._rows(before, name), fixture._rows(after, name)
            self.assertEqual(
                [r["participation"] for r in old], [r["participation"] for r in new]
            )
        locus = fixture._rows(after, "locus-sample")[0]
        self.assertEqual(locus["loss_status"], "not_assessed")
        self.assertIsNone(locus["validated_disruption"])
        self.assertEqual(locus["copy_count"], 1)
        self.assertTrue(locus["unresolved_homopolymer"])
        sample = fixture._rows(after, "sample-summary")[0]
        self.assertEqual(sample["dna_supported_disruption_loci"], 1)
        self.assertIsNone(sample["confirmed_gene_loss_loci"])

    def test_context_review_changes_reuse_search_cache_and_preserve_evidence(self):
        from unittest.mock import patch

        import test_locus_context_cli_unittest as context_tests
        from twig.locus.locus_validate import run_locus_validate

        fixture = context_tests.TestContextCLI()
        fixture.setUp()
        self.addCleanup(fixture.doCleanups)
        path, data = _write_review(fixture.root, fixture.target[1]["entity"])
        with patch(
            "twig.locus.locus_context._command", side_effect=fixture._backend
        ) as execute:
            original = run_locus_validate(fixture.args)
            fixture.args.read_evidence = path
            reviewed = run_locus_validate(fixture.args)
            data["reviews"][0]["observations"][0]["assignment"] = "ambiguous"
            path.write_text(json.dumps(data))
            changed = run_locus_validate(fixture.args)
        self.assertEqual(execute.call_count, 1)
        self.assertEqual(
            (original / "candidates.jsonl").read_bytes(),
            (reviewed / "candidates.jsonl").read_bytes(),
        )
        first = fixture._rows(reviewed, "originals.jsonl")[0]["record"]
        second = fixture._rows(changed, "originals.jsonl")[0]["record"]
        self.assertTrue(_read_flags(first)["dna_supported_disruption"])
        self.assertFalse(_read_flags(second)["dna_supported_disruption"])
        self.assertEqual(
            fixture._rows(changed, "requests.jsonl")[0]["search_cache"]["status"], "hit"
        )

    def test_baseline_retains_original_assessment(self):
        import test_locus_validate_unittest as baseline_tests

        fixture = baseline_tests.TestBaselineValidation()
        fixture.setUp()
        self.addCleanup(fixture.doCleanups)
        _, old = fixture._run()
        path, _ = _write_review(fixture.root, old[0]["entity"])
        _, new = fixture._run(["--read-evidence", str(path)])
        for key in (
            "original_cds_records",
            "features",
            "model_integrity",
            "pair_consistency",
            "extraction_consistency",
            "analysis_eligibility",
            "entity",
        ):
            self.assertEqual(old[0][key], new[0][key])
        self.assertTrue(
            new[0]["read_evidence"]["assessment"]["dna_supported_disruption"]
        )


if __name__ == "__main__":
    unittest.main()
