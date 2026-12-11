import unittest

from augur2itol.auspice import AuspiceDataset
from augur2itol.mutations import build_index, flatten_positions, parse_position, summarise

from .fixtures import tiny_auspice


class MutationTests(unittest.TestCase):
    def setUp(self):
        self.dataset = AuspiceDataset(tiny_auspice())

    def test_parse_position(self):
        self.assertEqual(parse_position("S145N"), 145)
        self.assertEqual(parse_position("145N"), 145)
        self.assertEqual(parse_position("S145*"), 145)
        self.assertIsNone(parse_position("not-a-mutation"))

    def test_branch_only_index(self):
        index = build_index(self.dataset, cumulative=False)
        self.assertEqual(index["TIP_B"]["mutations"], ["E:D30E"])
        self.assertEqual(index["TIP C (odd:name)"]["mutations"], [])

    def test_cumulative_index_accumulates_along_the_path(self):
        index = build_index(self.dataset, cumulative=True)
        # TIP_B inherits S20N from NODE_1 and adds D30E
        self.assertEqual(index["TIP_B"]["mutations"], ["E:S20N", "E:D30E"])
        # a tip with no mutation of its own still inherits its ancestors'
        self.assertEqual(index["TIP C (odd:name)"]["mutations"], ["E:S20N"])
        self.assertEqual(index["TIP_B"]["convention"], "cumulative-from-root")

    def test_positions_are_sorted_and_unique(self):
        index = build_index(self.dataset)
        self.assertEqual(index["TIP_B"]["residue_positions"]["E"], [20, 30])
        self.assertEqual(flatten_positions(index["TIP_B"], "E"), [20, 30])

    def test_gene_filter(self):
        index = build_index(self.dataset, genes=["absent"])
        self.assertEqual(index["TIP_B"]["mutations"], [])

    def test_summary(self):
        summary = summarise(build_index(self.dataset), "E")
        self.assertEqual(summary["tips"], 5)
        self.assertEqual(summary["internal_nodes"], 3)
        self.assertEqual(summary["tips_with_mutations"], 5)
        self.assertEqual(summary["position_range"], [10, 50])


if __name__ == "__main__":
    unittest.main()
