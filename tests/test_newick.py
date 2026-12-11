import re
import unittest

from augur2itol.auspice import AuspiceDataset
from augur2itol.newick import escape_name, format_length, missing_branch_lengths, to_newick

from .fixtures import tiny_auspice

#: A branch length is a colon immediately followed by a number.
BRANCH_LENGTH_RE = re.compile(r":(\d+(?:\.\d+)?(?:[eE][-+]?\d+)?)")


class NewickTests(unittest.TestCase):
    def setUp(self):
        self.dataset = AuspiceDataset(tiny_auspice())

    def test_divergence_branch_lengths_are_written(self):
        text = to_newick(self.dataset, branch_lengths="divergence")
        self.assertTrue(text.endswith(";"))
        # every non-root node contributes one branch length; a colon inside a
        # quoted label is not one, so match only a colon followed by a number
        self.assertEqual(len(BRANCH_LENGTH_RE.findall(text)), len(self.dataset) - 1)

    def test_topology_only_has_no_branch_lengths(self):
        text = to_newick(self.dataset, branch_lengths="none")
        self.assertEqual(BRANCH_LENGTH_RE.findall(text), [])

    def test_time_branch_lengths_differ_from_divergence(self):
        self.assertNotEqual(
            to_newick(self.dataset, branch_lengths="time"),
            to_newick(self.dataset, branch_lengths="divergence"),
        )

    def test_branch_lengths_are_non_negative(self):
        text = to_newick(self.dataset, branch_lengths="divergence")
        values = [float(v) for v in BRANCH_LENGTH_RE.findall(text)]
        self.assertTrue(all(v >= 0 for v in values))
        self.assertTrue(any(v > 0 for v in values))

    def test_unsafe_names_are_quoted(self):
        text = to_newick(self.dataset)
        self.assertIn("'TIP C (odd:name)'", text)
        self.assertEqual(escape_name("plain"), "plain")
        self.assertEqual(escape_name("has'quote"), "'has''quote'")

    def test_format_length_never_empty(self):
        self.assertEqual(format_length(0.0), "0")
        self.assertEqual(format_length(0.5), "0.5")

    def test_missing_branch_lengths_counts_nodes(self):
        self.assertEqual(missing_branch_lengths(self.dataset, "divergence"), 0)
        self.assertEqual(missing_branch_lengths(self.dataset, "none"), 0)

    def test_rejects_unknown_mode(self):
        with self.assertRaises(ValueError):
            to_newick(self.dataset, branch_lengths="guess")


if __name__ == "__main__":
    unittest.main()
