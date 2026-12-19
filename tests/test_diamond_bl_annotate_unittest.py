#!/usr/bin/env python

import tempfile
import unittest
from pathlib import Path

from twig.seqlab.diamond_bl_annotate import expand_rows_with_annotations, load_annotations
from twig.seqlab.diamond_bl import build_go_consensus_rows, filter_and_rank_rows


class TestDiamondBlAnnotate(unittest.TestCase):
    def test_exact_match_kept(self):
        rows = [{"qseqid": "OG_1", "sseqid": "AT5G66300"}]
        annots = {"AT5G66300": [{"go_id": "GO:0003700"}]}
        out = expand_rows_with_annotations(
            rows,
            annots,
            annot_cols=["go_id"],
            match_mode="exact_then_gene_fallback",
        )
        self.assertEqual(len(out), 1)
        self.assertEqual(out[0]["go_id"], "GO:0003700")

    def test_isoform_fallback_match_for_go_mode(self):
        rows = [{"qseqid": "OG_9999", "sseqid": "AT5G66300.1"}]
        annots = {"AT5G66300": [{"go_id": "GO:0003700"}]}
        out = expand_rows_with_annotations(
            rows,
            annots,
            annot_cols=["go_id"],
            match_mode="exact_then_gene_fallback",
        )
        self.assertEqual(len(out), 1)
        self.assertEqual(out[0]["go_id"], "GO:0003700")

    def test_non_numeric_dot_suffix_does_not_fallback(self):
        rows = [{"qseqid": "OG_2", "sseqid": "AT5G66300.alpha"}]
        annots = {"AT5G66300": [{"go_id": "GO:0003700"}]}
        out = expand_rows_with_annotations(
            rows,
            annots,
            annot_cols=["go_id"],
            match_mode="exact_then_gene_fallback",
        )
        self.assertEqual(len(out), 1)
        self.assertEqual(out[0]["go_id"], "")

    def test_exact_only_mode_keeps_tsv_style_matching(self):
        rows = [{"qseqid": "OG_3", "sseqid": "AT5G66300.1"}]
        annots = {"AT5G66300": [{"annotation": "nac105"}]}
        out = expand_rows_with_annotations(
            rows,
            annots,
            annot_cols=["annotation"],
            match_mode="exact",
        )
        self.assertEqual(len(out), 1)
        self.assertEqual(out[0]["annotation"], "")

    def test_multiple_annotation_records_expand_row_count(self):
        rows = [{"qseqid": "OG_4", "sseqid": "AT5G66300.1"}]
        annots = {
            "AT5G66300": [
                {"go_id": "GO:0003700"},
                {"go_id": "GO:0043565"},
            ]
        }
        out = expand_rows_with_annotations(
            rows,
            annots,
            annot_cols=["go_id"],
            match_mode="exact_then_gene_fallback",
        )
        self.assertEqual(len(out), 2)
        self.assertEqual({row["go_id"] for row in out}, {"GO:0003700", "GO:0043565"})

    def test_gaf_defaults_include_gene_identity_fields(self):
        with tempfile.TemporaryDirectory() as td:
            gaf = Path(td) / "mini.gaf"
            gaf.write_text(
                "!gaf-version: 2.2\n"
                "AGI_LocusCode\tAT5G66300\tNAC105\tenables\tGO:0003700\tTAIR:Communication:501789215\tISS\tUniProtKB:Q9LVA1\tF\tArabidopsis NAC domain containing protein 105\tAT5G66300|ANAC105\tprotein\tassembly:3702\t20240419\tUniProt\t\tTAIR:locus:2155046\n"
            )
            annots, cols = load_annotations(gaf, "gaf", "sseqid", None)
            self.assertTrue({"db_object_id", "db_object_symbol", "db_object_name"}.issubset(set(cols)))
            self.assertEqual(annots["AT5G66300"][0]["db_object_id"], "AT5G66300")
            self.assertEqual(annots["AT5G66300"][0]["db_object_symbol"], "NAC105")
            self.assertEqual(
                annots["AT5G66300"][0]["db_object_name"],
                "Arabidopsis NAC domain containing protein 105",
            )

    def test_gaf_specific_fields_can_be_requested(self):
        with tempfile.TemporaryDirectory() as td:
            gaf = Path(td) / "mini.gaf"
            gaf.write_text(
                "!gaf-version: 2.2\n"
                "AGI_LocusCode\tAT5G66300\tNAC105\tenables\tGO:0003700\tTAIR:Communication:501789215\tISS\tUniProtKB:Q9LVA1\tF\tArabidopsis NAC domain containing protein 105\tAT5G66300|ANAC105\tprotein\tassembly:3702\t20240419\tUniProt\t\tTAIR:locus:2155046\n"
            )
            annots, cols = load_annotations(
                gaf,
                "gaf",
                "sseqid",
                ["db_object_id", "db_object_symbol", "db_object_name", "go_id"],
            )
            self.assertEqual(cols, ["db_object_id", "db_object_symbol", "db_object_name", "go_id"])
            self.assertEqual(annots["AT5G66300"][0]["db_object_symbol"], "NAC105")

    def test_gpa_rejects_gaf_specific_fields(self):
        with tempfile.TemporaryDirectory() as td:
            gpa = Path(td) / "mini.gpa"
            gpa.write_text(
                "!gpa-version: 1.2\n"
                "AGI_LocusCode\tAT5G66300\tenables\tGO:0003700\tTAIR:Communication:501789215\tISS\tUniProtKB:Q9LVA1\t\t\tUniProt\n"
            )
            with self.assertRaises(ValueError):
                load_annotations(gpa, "gpa", "sseqid", ["db_object_name"])

    def test_build_go_consensus_rows_support_and_sorting(self):
        rows = [
            {"qseqid": "q1", "go_id": "GO:0001"},
            {"qseqid": "q1", "go_id": "GO:0001"},  # duplicate should not increase support_n
            {"qseqid": "q2", "go_id": "GO:0001"},
            {"qseqid": "q2", "go_id": "GO:0002"},
            {"qseqid": "q3", "go_id": "GO:0002"},
            {"qseqid": "q3", "go_id": ""},
        ]
        out = build_go_consensus_rows(
            rows=rows,
            consensus_id="OG_9999",
            n_queries_total=3,
            min_support=0.0,
            include_failed=False,
        )
        self.assertEqual(len(out), 2)
        self.assertEqual(out[0]["go_id"], "GO:0001")
        self.assertEqual(out[0]["support_n_queries"], "2")
        self.assertEqual(out[0]["n_queries_total"], "3")
        self.assertEqual(out[0]["support_frac_queries"], "0.666667")
        self.assertEqual(out[0]["passes_min_support"], "true")
        self.assertEqual(out[0]["consensus_qseqid"], "OG_9999")

    def test_build_go_consensus_rows_ge_threshold_and_include_failed(self):
        rows = [
            {"qseqid": "q1", "go_id": "GO:0001"},
            {"qseqid": "q2", "go_id": "GO:0001"},
            {"qseqid": "q3", "go_id": "GO:0002"},
        ]
        # GO:0001 support=2/3=0.666667; GO:0002 support=1/3=0.333333
        out = build_go_consensus_rows(
            rows=rows,
            consensus_id="OG_X",
            n_queries_total=3,
            min_support=2 / 3,  # >= threshold, so GO:0001 should pass at equality
            include_failed=True,
        )
        by_go = {row["go_id"]: row for row in out}
        self.assertEqual(by_go["GO:0001"]["passes_min_support"], "true")
        self.assertEqual(by_go["GO:0002"]["passes_min_support"], "false")

        out2 = build_go_consensus_rows(
            rows=rows,
            consensus_id="OG_X",
            n_queries_total=3,
            min_support=0.5,
            include_failed=False,
        )
        self.assertEqual([row["go_id"] for row in out2], ["GO:0001"])

    def test_filter_and_rank_rows_uses_fraction_for_coverage_thresholds(self):
        rows = [
            {"qseqid": "q1", "sseqid": "s1", "bitscore": "100", "evalue": "1e-20", "qcovhsp": "60.0", "scovhsp": "40.0"},
            {"qseqid": "q1", "sseqid": "s2", "bitscore": "90", "evalue": "1e-10", "qcovhsp": "49.9", "scovhsp": "90.0"},
        ]
        out = filter_and_rank_rows(
            rows=rows,
            min_qcov=0.5,
            min_scov=0.4,
            best_hit_only=False,
            top_hits=None,
        )
        self.assertEqual(len(out), 1)
        self.assertEqual(out[0]["sseqid"], "s1")


if __name__ == "__main__":
    unittest.main(verbosity=2)
