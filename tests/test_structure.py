import tempfile
import unittest

from augur2itol.structure import (identity_to_reference, offset_from_sequence,
                                  offsets_by_chain, parse_offset, read_structure,
                                  scan_offsets, validate_mapping)

from .fixtures import TWO_CHAIN_SEQUENCES, write_mini_pdb, write_two_chain_pdb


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


class OffsetSpecTests(unittest.TestCase):
    def test_a_plain_integer_is_read_as_one_offset(self):
        self.assertEqual(parse_offset("12"), 12)
        self.assertEqual(parse_offset("-3"), -3)
        self.assertEqual(parse_offset(7), 7)

    def test_pairs_are_read_as_one_offset_per_chain(self):
        self.assertEqual(parse_offset("A=0,B=12"), {"A": 0, "B": 12})

    def test_nonsense_is_refused_rather_than_guessed(self):
        with self.assertRaises(ValueError):
            parse_offset("twelve")
        with self.assertRaises(ValueError):
            parse_offset("A=")


class IndependentlyNumberedChainTests(unittest.TestCase):
    """Two proteins in one file, each numbered from 1."""

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.structure = read_structure(write_two_chain_pdb(self.tmp.name))
        self.reference = TWO_CHAIN_SEQUENCES["A"]
        # Positions 1-10 of chain A; chain B holds tryptophan at every one.
        self.mutations = [f"{code}{position}G" for position, code
                          in enumerate(self.reference, start=1)]

    def tearDown(self):
        self.tmp.cleanup()

    def test_offsets_are_derived_only_for_chains_that_align(self):
        derived = offsets_by_chain(self.reference, self.structure)
        self.assertEqual(derived, {"A": 0})

    def test_merging_the_chains_hides_one_protein_behind_the_other(self):
        merged = self.structure.residues()
        self.assertEqual(merged[1], self.reference[0])
        self.assertEqual(self.structure.chains["B"][1], "W")

    def test_per_chain_offsets_read_each_chain_under_its_own_numbering(self):
        report = validate_mapping(self.mutations, self.structure, {"A": 0})
        self.assertEqual(report.offsets, {"A": 0})
        self.assertEqual(report.chains, ["A"])
        self.assertEqual(report.identity_agreement, 1.0)

    def test_a_chain_set_mixing_two_proteins_is_reported_not_resolved(self):
        report = validate_mapping(self.mutations, self.structure, {"A": 0, "B": 0})
        self.assertLess(report.identity_agreement, 1.0)
        self.assertEqual(report.disagreements[0]["by_chain"], {"A": "M", "B": "W"})

    def test_the_shared_offset_is_reported_when_every_chain_agrees(self):
        report = validate_mapping(self.mutations, self.structure, {"A": 0, "B": 0})
        self.assertEqual(report.offset, 0)
        payload = report.as_dict()
        self.assertEqual(payload["offsets"], {"A": 0, "B": 0})

    def test_identity_counts_every_modelled_residue_not_only_substituted_ones(self):
        summary = identity_to_reference(self.reference, self.structure, {"A": 0})
        self.assertEqual(summary["A"], {"matching": 10, "compared": 10, "identity": 1.0})

    def test_identity_falls_away_for_a_chain_of_another_protein(self):
        summary = identity_to_reference(self.reference, self.structure, {"B": 0})
        self.assertEqual(summary["B"]["matching"], 0)
        self.assertEqual(summary["B"]["identity"], 0.0)

    def test_residues_modelled_outside_the_reference_are_not_counted(self):
        summary = identity_to_reference(self.reference[:4], self.structure, {"A": 0})
        self.assertEqual(summary["A"]["compared"], 4)

    def test_no_shared_offset_is_claimed_when_chains_differ(self):
        report = validate_mapping(self.mutations, self.structure, {"A": 0, "B": 5})
        self.assertIsNone(report.offset)


if __name__ == "__main__":
    unittest.main()
