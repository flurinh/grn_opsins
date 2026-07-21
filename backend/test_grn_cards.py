import unittest
import tempfile
from pathlib import Path

from grn_cards import EXPECTED_HEADERS, load_grn_function_cards


class GRNFunctionCardsTest(unittest.TestCase):
    def test_canonical_card_schema_is_strictly_loaded(self):
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "function_cards.csv"
            path.write_text(
                ",".join(EXPECTED_HEADERS) + "\n"
                "Framework anchors,Cross-family numbering framework,HsBR,7.50,Schiff base lysine\n",
                encoding="utf-8",
            )
            cards = load_grn_function_cards(path)

        self.assertEqual(len(cards), 1)
        self.assertEqual(tuple(cards[0]), EXPECTED_HEADERS)
        self.assertTrue(all(card["family"].strip() for card in cards))
        self.assertTrue(all(card["grn"].strip() for card in cards))
        self.assertTrue(all(card["function"].strip() for card in cards))


if __name__ == "__main__":
    unittest.main()
