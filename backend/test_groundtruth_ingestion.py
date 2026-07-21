import unittest

import numpy as np

import main


class GroundtruthIngestionTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.catalog = main.get_catalog().entries
        cls.manifest = main.get_structures().entries

    def test_st5_catalog_is_the_only_property_source(self):
        self.assertEqual(len(self.catalog), 128)
        pdb_ids = {(entry.pdb_id or "").casefold() for entry in self.catalog}
        self.assertIn("9jws", pdb_ids)
        self.assertNotIn("8wew", pdb_ids)
        self.assertTrue(all(entry.method for entry in self.catalog))
        self.assertEqual(sum(entry.method == "Modelled" for entry in self.catalog), 58)

    def test_manifest_has_129_primary_entries_plus_tara_b(self):
        structure_ids = {entry.structure_id for entry in self.manifest}
        self.assertEqual(len(structure_ids), 130)
        self.assertEqual(len(structure_ids - {"TARA_B"}), 129)
        self.assertIn("TARA_A", structure_ids)
        self.assertIn("TARA_B", structure_ids)
        self.assertTrue(all(entry.name for entry in self.manifest))

    def test_both_tara_domains_are_independently_annotated(self):
        tara_a = main.get_structure("TARA_A")
        tara_b = main.get_structure("TARA_B")
        self.assertEqual(len(tara_a.residue_grn), 233)
        self.assertEqual(len(tara_b.residue_grn), 242)
        self.assertEqual(tara_a.grn_residue["5.451"].res1, "I")
        self.assertNotIn("5.451", tara_b.grn_residue)
        self.assertNotEqual(tara_a.residue_grn, tara_b.residue_grn)
        self.assertEqual(tara_a.metadata.name, "Tara_RRB")
        self.assertEqual(tara_b.metadata.name, "Tara_RRB")

    def test_every_manifest_structure_is_loadable_and_counted(self):
        failures = []
        for entry in self.manifest:
            try:
                structure = main.get_structure(entry.structure_id)
            except Exception as exc:  # pragma: no cover - diagnostic payload
                failures.append((entry.structure_id, repr(exc)))
                continue
            if entry.structure_id.casefold() in main.TANDEM_DOMAIN_STRUCTURES:
                count_matches_display_policy = (
                    len(structure.residue_grn) < entry.n_grn_residues
                )
            else:
                count_matches_display_policy = (
                    len(structure.residue_grn) == entry.n_grn_residues
                )
            if not count_matches_display_policy:
                failures.append(
                    (
                        entry.structure_id,
                        len(structure.residue_grn),
                        entry.n_grn_residues,
                    )
                )
        self.assertEqual(failures, [])

    def test_structure_view_payload_contains_only_protein_and_retinal(self):
        structure = main.get_structure("1c3w")
        displayed_chains = {
            line[21]
            for line in structure.pdb.splitlines()
            if line.startswith(("ATOM", "HETATM"))
        }
        self.assertEqual(displayed_chains, {main.STRUCTURE_DISPLAY_CHAIN})
        unexpected_hetero = [
            line
            for line in structure.pdb.splitlines()
            if line.startswith("HETATM")
            and line[17:20].strip() != "RET"
            and int(line[22:26]) not in structure.residue_grn
        ]
        self.assertEqual(unexpected_hetero, [])
        self.assertNotIn("HOH", structure.pdb)

    def test_every_structure_payload_contains_only_display_chain_a(self):
        failures = []
        for entry in self.manifest:
            structure = main.get_structure(entry.structure_id)
            displayed_chains = {
                line[21]
                for line in structure.pdb.splitlines()
                if line.startswith(("ATOM", "HETATM"))
            }
            if displayed_chains != {main.STRUCTURE_DISPLAY_CHAIN}:
                failures.append((entry.structure_id, displayed_chains))
        self.assertEqual(failures, [])

    def test_tara_domains_omit_annotated_terminal_tails(self):
        for structure_id in ("TARA_A", "TARA_B"):
            structure = main.get_structure(structure_id)
            terminal = [
                grn
                for grn in structure.residue_grn.values()
                if grn.lower().startswith(("n.", "c."))
            ]
            self.assertEqual(terminal, [], structure_id)

    def test_structure_payloads_share_the_cached_canonical_coordinate_frame(self):
        self.assertEqual(
            main.ALIGNED_STRUCTURES,
            main.GROUNDTRUTH_DIR / "structures",
        )

        def ca_by_grn(structure):
            result = {}
            for line in structure.pdb.splitlines():
                if not line.startswith(("ATOM", "HETATM")):
                    continue
                if line[12:16].strip() != "CA":
                    continue
                residue_number = int(line[22:26])
                grn = structure.residue_grn.get(residue_number)
                if grn and grn[0] in "1234567" and grn[1:2] == ".":
                    result.setdefault(
                        grn,
                        np.array(
                            [float(line[30:38]), float(line[38:46]), float(line[46:54])]
                        ),
                    )
            return result

        reference = ca_by_grn(main.get_structure("7bmh"))
        for structure_id in ("1c3w", "TARA_A", "zipacr_model_0"):
            observed = ca_by_grn(main.get_structure(structure_id))
            common = sorted(set(reference).intersection(observed))
            delta = np.stack([reference[grn] - observed[grn] for grn in common])
            direct_rmsd = float(np.sqrt(np.mean(np.sum(delta * delta, axis=1))))
            self.assertLess(direct_rmsd, 4.0, (structure_id, direct_rmsd))

    def test_reference_and_function_cards_use_the_same_bundle(self):
        reference = main.get_reference(min_occupancy=0)
        cards = main.get_grn_functions()
        self.assertEqual(len(reference.rows), 130)
        self.assertTrue(all(row.metadata is not None for row in reference.rows))
        self.assertEqual(len(cards["cards"]), 84)
        self.assertEqual(len({card["family"] for card in cards["cards"]}), 13)
        self.assertIn(main.GROUNDTRUTH_DOI, cards["source"])

    def test_sparse_5451_insertion_is_visible_and_numerically_ordered(self):
        reference = main.get_reference()
        insertion_index = reference.columns.index("5.451")
        self.assertEqual(reference.columns[insertion_index - 1], "5.45")
        self.assertEqual(reference.columns[insertion_index + 1], "5.46")

    def test_health_reports_the_validated_artifact(self):
        health = main.health()
        self.assertEqual(health["status"], "ok")
        self.assertEqual(health["groundtruth"]["doi"], main.GROUNDTRUTH_DOI)
        self.assertEqual(health["groundtruth"]["counts"]["structure_files"], 130)


if __name__ == "__main__":
    unittest.main()
