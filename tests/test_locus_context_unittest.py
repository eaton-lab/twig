"""Regression tests for context, copy identity, ambiguity, and lesion provenance."""

import copy
import json
import unittest
from pathlib import Path

from twig.locus.context import (
    _phase_support,
    compare_locus_contexts,
    evaluate_locus_context,
    frameshift_events,
    lift_window_alignment,
)
from twig.utils import TwigError


def _feature(start, end, strand="+", phase=0):
    return {
        "contig": "chr",
        "start": start,
        "end": end,
        "strand": strand,
        "phase": phase,
    }


def _case(sequence=None, cigar="30M", frameshifts=0, stops=0):
    sequence = sequence or "ATG" * 30
    f = {**_feature(100, 100 + len(sequence)), "sequence": sequence}
    original = {
        "entity": {
            "sample_id": "target",
            "assembly_id": "assembly",
            "model_id": "original",
        },
        "features": [f],
    }
    model = {
        "candidate_id": "c",
        "reference_id": "r1",
        "assembly_id": "assembly",
        "sample_id": "target",
        "location": copy.deepcopy(f),
        "features": [copy.deepcopy(f)],
        "stop_features": [],
        "genomic_window": {
            "contig": "chr",
            "start": 100,
            "end": 100 + len(sequence),
            "sequence": sequence,
        },
        "inferred_exon_concatenation": sequence,
        "query_coverage": 1,
        "paf_fields": [
            "query",
            "30",
            "0",
            "30",
            "+",
            "chr",
            "1000",
            "100",
            str(100 + len(sequence)),
        ],
        "protein_cigar": cigar,
        "backend_frameshifts": frameshifts,
        "backend_internal_stops": stops,
    }
    refs = {
        "r1": {"sample_id": "ref1", "protein_id": "p1"},
        "r2": {"sample_id": "ref2", "protein_id": "p2"},
    }
    return original, model, refs


class TestLocusContext(unittest.TestCase):
    def test_context_record_schema_keeps_biological_claims_unset(self):
        try:
            import jsonschema
        except ImportError:
            self.skipTest("Optional JSON Schema checker is not installed")
        schema = json.loads(
            (
                Path(__file__).parents[1] / "docs/schemas/locus-context-v2.schema.json"
            ).read_text()
        )
        original, c, refs = _case("ATG" * 10 + "A" + "ATG" * 20, "10M1F20M", 1)
        result = evaluate_locus_context(
            original, [c, {**c, "reference_id": "r2"}], refs
        )
        jsonschema.validate(result, schema)
        result["biological_classification"] = "confirmed_pseudogene"
        with self.assertRaises(jsonschema.ValidationError):
            jsonschema.validate(result, schema)

    def test_parameter_changes_keep_disappearing_lesions_visible(self):
        original, c, refs = _case("ATG" * 10 + "A" + "ATG" * 20, "10M1F20M", 1)
        a = evaluate_locus_context(original, [c, {**c, "reference_id": "r2"}], refs)
        b = evaluate_locus_context(original, [c], refs)
        result = compare_locus_contexts({"default": a, "alternative": b})
        self.assertTrue(result["evidence_changes_across_variants"])
        self.assertFalse(result["priority_lesions_shared_by_all_variants"])
        self.assertEqual(len(result["variants"]["default"]["priority_lesions"]), 1)
        other = copy.deepcopy(b)
        other["entity"]["assembly_id"] = "other"
        with self.assertRaises(TwigError):
            compare_locus_contexts({"default": a, "different_assembly": other})

    def test_intact_evidence_is_not_a_functional_or_pseudogene_call(self):
        original, c, refs = _case()
        saved = copy.deepcopy((original, c, refs))
        result = evaluate_locus_context(original, [c], refs)
        self.assertEqual(result["strong_frame_support_by_offset"], {"0": ["ref1"]})
        self.assertIsNone(result["biological_classification"])
        self.assertEqual(result["analysis_eligibility"], "not_evaluated")
        self.assertEqual((original, c, refs), saved)

    def test_assembly_and_assembly_mismatch_are_errors(self):
        for key in ("assembly_id", "sample_id"):
            original, c, refs = _case()
            c[key] = "other"
            with self.assertRaises(TwigError):
                evaluate_locus_context(original, [c], refs)

    def test_missing_reference_is_not_an_empty_result(self):
        original, c, _ = _case()
        with self.assertRaises(TwigError):
            evaluate_locus_context(original, [c], {})

    def test_genomic_ambiguity_is_explicit_despite_no_backend_disruption(self):
        original, c, refs = _case("ATG" * 10 + "NNN" + "ATG" * 19)
        result = evaluate_locus_context(original, [c], refs)
        self.assertIn("ambiguous_genomic_sequence", result["uncertainty_flags"])
        self.assertEqual(result["strong_frame_support_by_offset"], {})
        self.assertTrue(
            result["candidate_metrics"][0]["no_alignment_disruption_observed"]
        )

    def test_original_gap_remains_visible_when_alignment_skips_it(self):
        original, c, refs = _case()
        original["features"][0]["sequence"] = "NNN" + "ATG" * 29
        result = evaluate_locus_context(original, [c], refs)
        self.assertEqual(result["original_CDS_ambiguous_bases"], 3)
        self.assertIn("ambiguous_genomic_sequence", result["uncertainty_flags"])

    def test_intact_off_locus_copy_cannot_validate_target(self):
        original, c, refs = _case()
        original["features"] = [_feature(1000, 1090)]
        result = evaluate_locus_context(original, [c], refs)
        self.assertEqual(result["strong_frame_support_by_offset"], {})
        self.assertEqual(
            result["candidate_metrics"][0]["shared_original_coding_bases"], 0
        )

    def test_opposite_strand_homology_does_not_vote_for_frame(self):
        original, c, refs = _case()
        original["features"][0]["strand"] = "-"
        result = evaluate_locus_context(original, [c], refs)
        self.assertIn("opposite_strand_homology", result["uncertainty_flags"])
        self.assertFalse(result["strong_frame_support_by_offset"])

    def test_missing_coordinates_and_no_hits_are_not_absence(self):
        original, _, refs = _case()
        original["features"] = []
        result = evaluate_locus_context(original, [], refs)
        self.assertIn("missing_original_coordinates", result["uncertainty_flags"])
        self.assertIn(
            "no_reported_candidates_not_an_absence_call", result["uncertainty_flags"]
        )

    def test_self_reference_is_technical_evidence_only(self):
        original, c, refs = _case()
        refs["r1"]["sample_id"] = "target"
        result = evaluate_locus_context(original, [c], refs)
        self.assertTrue(result["candidate_metrics"][0]["strong_frame_support"])
        self.assertFalse(result["strong_frame_support_by_offset"])

    def test_query_coverage_does_not_replace_original_coding_coverage(self):
        original, c, refs = _case()
        original["features"] = [_feature(100, 400)]
        result = evaluate_locus_context(original, [c], refs)
        self.assertAlmostEqual(
            result["candidate_metrics"][0]["original_CDS_coverage"], 0.3
        )
        self.assertFalse(result["strong_frame_support_by_offset"])

    def test_independent_samples_concordant_interior_indel_is_only_a_candidate(self):
        original, c, refs = _case("ATG" * 10 + "A" + "ATG" * 20, "10M1F20M", 1)
        other = {**c, "reference_id": "r2"}
        result = evaluate_locus_context(original, [c, other], refs)
        self.assertEqual(result["priority_interior_lesions"], 1)
        self.assertEqual(result["lesions"][0]["segments"], [[130, 131]])
        self.assertEqual(result["lesions"][0]["DNA_read_validation"], "not_assessed")

    def test_duplicate_scopes_and_isoforms_do_not_inflate_assembly_support(self):
        original, c, refs = _case("ATG" * 10 + "A" + "ATG" * 20, "10M1F20M", 1)
        refs["r2"]["sample_id"] = "ref1"
        other = {**c, "reference_id": "r2", "search_scope": "local"}
        result = evaluate_locus_context(original, [c, c, other], refs)
        self.assertEqual(result["priority_interior_lesions"], 0)
        self.assertEqual(result["lesions"][0]["supporting_reference_samples"], ["ref1"])

    def test_lesion_query_positions_stay_bound_to_each_reference(self):
        original, c, refs = _case("ATG" * 10 + "A" + "ATG" * 20, "10M1F20M", 1)
        other = copy.deepcopy(c)
        other["reference_id"] = "r2"
        other["paf_fields"][1] = "37"
        other["paf_fields"][2] = "7"
        other["paf_fields"][3] = "37"
        before = evaluate_locus_context(original, [c, other], refs)
        after = evaluate_locus_context(original, [other, c], refs)
        self.assertEqual(before["lesions"], after["lesions"])
        lesion = before["lesions"][0]
        self.assertNotIn("query_amino_acid_position_0based", lesion)
        positions = {
            row["reference_id"]: row["query_amino_acid_position_0based"]
            for row in lesion["observations"]
        }
        self.assertEqual(positions, {"r1": 10, "r2": 17})

    def test_terminal_stop_and_extensions_are_retained_not_prioritized(self):
        original, c, refs = _case("ATG" * 10 + "TAA" + "ATG" * 19, stops=1)
        original["features"] = [_feature(100, 133)]
        result = evaluate_locus_context(
            original, [c, {**c, "reference_id": "r2"}], refs
        )
        self.assertTrue(
            result["lesions"][0]["observations"][0]["matches_annotated_terminal_codon"]
        )
        self.assertEqual(result["priority_interior_lesions"], 0)
        original["features"] = [_feature(100, 130)]
        result = evaluate_locus_context(original, [c], refs)
        self.assertFalse(result["lesions"][0]["observations"][0]["inside_original_CDS"])

    def test_unrepaired_stops_are_not_localized_after_a_frameshift(self):
        original, c, refs = _case("ATG" * 10 + "A" + "ATG" * 20, "10M1F20M", 1)
        result = evaluate_locus_context(original, [c], refs)
        self.assertEqual(
            {e["kind"] for e in result["lesions"]}, {"alignment_frameshift"}
        )

    def test_corrupt_sequence_and_overlapping_exons_fail_closed(self):
        original, c, refs = _case()
        c["inferred_exon_concatenation"] = "GTA" * 30
        with self.assertRaises(TwigError):
            evaluate_locus_context(original, [c], refs)
        original, c, refs = _case()
        original["features"].append(_feature(120, 150))
        with self.assertRaises(TwigError):
            evaluate_locus_context(original, [c], refs)

    def test_phase_support_handles_reverse_strands_and_split_codons(self):
        result = _phase_support([_feature(100, 200, "-")], [_feature(100, 198, "-")])
        self.assertEqual(result["dominant_offset"], 2)
        result = _phase_support(
            [_feature(0, 4), _feature(10, 18)], [_feature(1, 4), _feature(10, 18)]
        )
        self.assertEqual(result["dominant_offset"], 1)
        self.assertEqual(result["agreement"], 1)

    def test_cigar_reverse_lifting_and_strict_consumption(self):
        _, c, _ = _case("ATG" * 10 + "A" + "ATG" * 20, "10M1F20M", 1)
        c["location"]["strand"] = "-"
        c["paf_fields"][4] = "-"
        c["search_window"] = {"start": 1000}
        self.assertEqual(frameshift_events(c)[0]["segments"], [[1160, 1161]])
        c["protein_cigar"] = "10M1F21M"
        with self.assertRaises(TwigError):
            frameshift_events(c)

    def test_lift_retains_raw_coordinates_and_refuses_double_lift(self):
        _, c, _ = _case()
        saved = copy.deepcopy(c)
        result = lift_window_alignment(
            c, {"contig": "assembly_chr", "start": 1000, "end": 1500}
        )
        self.assertEqual(result["location"]["start"], 1100)
        self.assertEqual(result["window_alignment"]["location"]["start"], 100)
        self.assertEqual(result["paf_fields"], c["paf_fields"])
        self.assertEqual(c, saved)
        with self.assertRaises(TwigError):
            lift_window_alignment(result, {"contig": "chr", "start": 1000, "end": 1500})


if __name__ == "__main__":
    unittest.main()
