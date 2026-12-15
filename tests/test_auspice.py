import json
import tempfile
import unittest
from pathlib import Path

from augur2itol.auspice import (AuspiceDataset, AuspiceError, get_attr,
                                get_confidence, get_number, is_leaf)

from .fixtures import tiny_auspice


class AuspiceTests(unittest.TestCase):
    def setUp(self):
        self.dataset = AuspiceDataset(tiny_auspice())

    def test_counts(self):
        self.assertEqual(len(self.dataset), 8)
        self.assertEqual(len(self.dataset.leaves), 5)
        self.assertEqual(len(self.dataset.internals), 3)

    def test_parent_map(self):
        root = self.dataset.tree
        self.assertIsNone(self.dataset.parent_of(root))
        child = root["children"][0]
        self.assertIs(self.dataset.parent_of(child), root)

    def test_tips_below(self):
        node = [n for n in self.dataset.iter_nodes() if n["name"] == "NODE_1"][0]
        self.assertEqual(self.dataset.tips_below(node), 4)
        tip = [n for n in self.dataset.iter_nodes() if n["name"] == "TIP_A"][0]
        self.assertEqual(self.dataset.tips_below(tip), 1)
        self.assertTrue(is_leaf(tip))

    def test_bare_numeric_attribute_is_accepted(self):
        # 'div' is stored as a bare float by augur export, not as {"value": ...}
        node = self.dataset.tree["children"][0]
        self.assertEqual(get_number(node, "div"), 0.001)
        self.assertEqual(get_attr(node, "div"), "0.001")

    def test_confidence_lookup(self):
        node = [n for n in self.dataset.iter_nodes() if n["name"] == "NODE_1"][0]
        self.assertAlmostEqual(get_confidence(node, "country", "Focalia"), 0.95)
        self.assertIsNone(get_confidence(node, "country", "Nowhere"))
        self.assertIsNone(get_confidence(node, "region", "Region A"))

    def test_missing_attribute_returns_default(self):
        node = self.dataset.tree
        self.assertEqual(get_attr(node, "clade", "n/a"), "n/a")

    def test_genes(self):
        self.assertEqual(self.dataset.genes(), ["E"])

    def test_reference_sequence_is_returned_only_when_the_document_carries_it(self):
        self.assertIsNone(self.dataset.reference_sequence("E"))
        self.dataset.data["root_sequence"] = {"E": "MKVLATSGDE", "nuc": "ATG"}
        self.assertEqual(self.dataset.reference_sequence("E"), "MKVLATSGDE")
        self.assertIsNone(self.dataset.reference_sequence("NS5"))

    def test_rejects_non_auspice_json(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "bad.json"
            path.write_text(json.dumps({"nope": 1}), encoding="utf-8")
            with self.assertRaises(AuspiceError):
                AuspiceDataset.from_path(path)


if __name__ == "__main__":
    unittest.main()
