import unittest
from pathlib import Path

from grn_cards import EXPECTED_HEADERS, load_grn_function_cards


class GRNFunctionCardsTest(unittest.TestCase):
    def test_generated_v2_dataset_is_complete_and_valid(self):
        path = Path(__file__).parent / "data" / "grn_function_cards_v2.csv"
        cards = load_grn_function_cards(path)

        self.assertTrue(cards)
        self.assertEqual(tuple(cards[0]), EXPECTED_HEADERS)
        self.assertTrue(all(card["family"].strip() for card in cards))
        self.assertTrue(all(card["grn"].strip() for card in cards))
        self.assertTrue(all(card["function"].strip() for card in cards))


if __name__ == "__main__":
    unittest.main()
