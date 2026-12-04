#!/usr/bin/env python

import tempfile
import unittest
from pathlib import Path

from twig.seqlab.align_post import (
    TwigError,
    build_trimal_id_maps,
    parse_fasta_to_dict,
    restore_trimal_headers,
    write_renamed_fasta,
)


class TestAlignPostTrimalIds(unittest.TestCase):
    def test_build_trimal_id_maps_roundtrip(self):
        names = ["A:1", "B,2", "C 3"]
        orig_to_tmp, tmp_to_orig = build_trimal_id_maps(names)
        self.assertEqual(orig_to_tmp["A:1"], "TRIMAL_000001")
        self.assertEqual(orig_to_tmp["C 3"], "TRIMAL_000003")
        self.assertEqual(tmp_to_orig["TRIMAL_000002"], "B,2")

    def test_write_renamed_fasta_and_restore_headers(self):
        with tempfile.TemporaryDirectory() as td:
            src = Path(td) / "in.fa"
            dst = Path(td) / "safe.fa"
            src.write_text(">A:1\nAAAA\n>B,2\nCCCC\n")

            orig_to_tmp, tmp_to_orig = build_trimal_id_maps(["A:1", "B,2"])
            write_renamed_fasta(src, dst, orig_to_tmp)
            safe = parse_fasta_to_dict(dst)
            self.assertEqual(list(safe.keys()), ["TRIMAL_000001", "TRIMAL_000002"])

            # Simulate trimal reordering output by temporary IDs.
            shuffled = {"TRIMAL_000002": "CCCC", "TRIMAL_000001": "AAAA"}
            restored = restore_trimal_headers(shuffled, tmp_to_orig)
            self.assertEqual(list(restored.keys()), ["B,2", "A:1"])
            self.assertEqual(restored["A:1"], "AAAA")

    def test_restore_trimal_headers_unknown_id_raises(self):
        _, tmp_to_orig = build_trimal_id_maps(["A"])
        with self.assertRaises(TwigError):
            restore_trimal_headers({"TRIMAL_999999": "AAAA"}, tmp_to_orig)


if __name__ == "__main__":
    unittest.main(verbosity=2)
