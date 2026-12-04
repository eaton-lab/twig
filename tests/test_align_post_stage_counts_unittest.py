#!/usr/bin/env python

import unittest

from twig.seqlab.align_post import TwigError, get_stage_removed


class TestAlignPostStageCounts(unittest.TestCase):
    def test_get_stage_removed_preserves_previous_order(self):
        prev_names = ["a", "b", "c", "d"]
        next_names = ["d", "a"]
        self.assertEqual(get_stage_removed(prev_names, next_names, "test stage"), ["b", "c"])

    def test_get_stage_removed_raises_if_new_ids_appear(self):
        prev_names = ["a", "b"]
        next_names = ["a", "x"]
        with self.assertRaises(TwigError):
            get_stage_removed(prev_names, next_names, "test stage")


if __name__ == "__main__":
    unittest.main(verbosity=2)
