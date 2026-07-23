import unittest

from groundtruth_bundle import (
    GroundtruthBundleError,
    _validate_reference_assignments,
)


class GroundtruthReferenceValidationTest(unittest.TestCase):
    def test_accepts_gap_and_signed_or_unsigned_residue_positions(self):
        _validate_reference_assignments(
            ("structure_id", "1.50", "n.01", "c.01"),
            [
                {
                    "structure_id": "reference",
                    "1.50": "K216",
                    "n.01": "M-2",
                    "c.01": "-",
                }
            ],
        )

    def test_rejects_malformed_non_gap_assignment(self):
        with self.assertRaisesRegex(
            GroundtruthBundleError,
            "Malformed GRN assignment for TARA_A/5.451",
        ):
            _validate_reference_assignments(
                ("structure_id", "5.451"),
                [{"structure_id": "TARA_A", "5.451": "not-a-residue"}],
            )

    def test_rejects_duplicate_grn_columns(self):
        with self.assertRaisesRegex(
            GroundtruthBundleError,
            "duplicate columns",
        ):
            _validate_reference_assignments(
                ("structure_id", "7.50", "7.50"),
                [{"structure_id": "reference", "7.50": "K216"}],
            )


if __name__ == "__main__":
    unittest.main()
