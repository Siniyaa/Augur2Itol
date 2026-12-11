import tempfile
import unittest

from augur2itol.structure import (offset_from_sequence, read_structure, scan_offsets,
                                  validate_mapping)

from .fixtures import write_mini_pdb


class StructureTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.structure = read_structure(write_mini_pdb(self.tmp.name))

    def tearDown(self):
        self.tmp.cleanup()

    def test_reads_residues(self):
        self.assertEqual(self.structure.chain_ids, ["A"])
        self.assertEqual(self.structure.residues(), {10: "A", 20: "S", 30: "D"})
        self.assertEqual(self.structure.span("A"), (10, 30))

    def test_sequence_is_ordered_by_residue_number(self):
        sequence, numbers = self.structure.sequence("A")
        self.assertEqual(sequence, "ASD")
        self.assertEqual(numbers, [10, 20, 30])

    def test_correct_offset_agrees(self):
        report = validate_mapping(["A10T", "S20N", "D30E"], self.structure, offset=0)
        self.assertEqual(report.positions_total, 3)
        self.assertEqual(report.positions_in_model, 3)
        self.assertEqual(report.identity_agree, 3)
        self.assertEqual(report.identity_agreement, 1.0)
        self.assertTrue(report.verdict().startswith("consistent"))

    def test_wrong_offset_is_detected(self):
        report = validate_mapping(["A10T", "S20N", "D30E"], self.structure, offset=10)
        self.assertLess(report.identity_agreement, 0.5)
        self.assertTrue(report.verdict().startswith("inconsistent"))

    def test_positions_outside_the_model_are_listed(self):
        report = validate_mapping(["A10T", "Q99R"], self.structure, offset=0)
        self.assertEqual(report.positions_outside_model, [99])
        self.assertAlmostEqual(report.coverage, 0.5)

    def test_gene_prefix_is_stripped(self):
        report = validate_mapping(["E:S20N"], self.structure, offset=0)
        self.assertEqual(report.identity_agree, 1)

    def test_scan_ranks_the_correct_offset_first(self):
        reports = scan_offsets(["A10T", "S20N", "D30E"], self.structure, range(-5, 6))
        self.assertEqual(reports[0].offset, 0)

    def test_offset_from_sequence_needs_a_long_match(self):
        self.assertIsNone(offset_from_sequence("ASD", self.structure, "A"))

    def test_report_serialises(self):
        payload = validate_mapping(["S20N"], self.structure).as_dict()
        self.assertIn("identity_agreement", payload)
        self.assertIn("verdict", payload)


if __name__ == "__main__":
    unittest.main()
