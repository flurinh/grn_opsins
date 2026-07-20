"""Load the generated V2 GRN function-card dataset."""

from __future__ import annotations

import csv
from pathlib import Path
from typing import Dict, List


EXPECTED_HEADERS = ("family", "protein function", "protein example", "grn", "function")


def load_grn_function_cards(path: Path) -> List[Dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        if tuple(reader.fieldnames or ()) != EXPECTED_HEADERS:
            raise ValueError(
                f"Unexpected GRN function-card columns: {reader.fieldnames!r}; "
                f"expected {list(EXPECTED_HEADERS)!r}"
            )

        cards: List[Dict[str, str]] = []
        for row_number, raw in enumerate(reader, start=2):
            card = {column: (raw.get(column) or "").strip() for column in EXPECTED_HEADERS}
            if not any(card.values()):
                continue
            missing = [column for column, value in card.items() if not value]
            if missing:
                raise ValueError(
                    f"GRN function-card row {row_number} is missing: {', '.join(missing)}"
                )
            cards.append(card)

    if not cards:
        raise ValueError("GRN function-card dataset is empty")
    return cards
