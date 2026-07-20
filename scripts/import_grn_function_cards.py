#!/usr/bin/env python3
"""Generate the runtime GRN function-card CSV from the authoritative V2 workbook."""

from __future__ import annotations

import argparse
import csv
import io
import re
from pathlib import Path
from typing import Iterable

from openpyxl import load_workbook


REPO_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_SOURCE = REPO_ROOT / "grn_function_cards_v2_ST1_UTF8_HEK2.xlsx"
DEFAULT_OUTPUT = REPO_ROOT / "backend" / "data" / "grn_function_cards_v2.csv"
EXPECTED_HEADERS = ("family", "protein function", "protein example", "grn", "function")
GRN_PATTERN = re.compile(r"^[1-7]\.\d{2,3}$")


def clean_text(value: object) -> str:
    if value is None:
        return ""
    return str(value).strip()


def clean_grn(value: object) -> str:
    if isinstance(value, float):
        return format(value, ".15g")
    return clean_text(value)


def workbook_rows(source: Path) -> Iterable[tuple[str, str, str, str, str]]:
    workbook = load_workbook(source, read_only=True, data_only=True)
    if len(workbook.worksheets) != 1:
        raise ValueError(f"Expected one worksheet, found {len(workbook.worksheets)}")

    sheet = workbook.worksheets[0]
    values = sheet.iter_rows(values_only=True)
    try:
        header = tuple(clean_text(value) for value in next(values))
    except StopIteration as exc:
        raise ValueError("Workbook is empty") from exc
    if header != EXPECTED_HEADERS:
        raise ValueError(f"Unexpected workbook header: {header!r}")

    for row_number, raw_row in enumerate(values, start=2):
        row = tuple(clean_text(value) for value in raw_row[:3]) + (
            clean_grn(raw_row[3]),
            clean_text(raw_row[4]),
        )
        if not any(row):
            continue
        if len(row) != len(EXPECTED_HEADERS) or not all(row):
            raise ValueError(f"Row {row_number} has missing required values: {row!r}")
        if not GRN_PATTERN.fullmatch(row[3]):
            raise ValueError(f"Row {row_number} has invalid GRN {row[3]!r}")
        yield row


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--source", type=Path, default=DEFAULT_SOURCE)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument(
        "--check",
        action="store_true",
        help="Fail if the existing output is not an exact regeneration of the workbook.",
    )
    args = parser.parse_args()

    rows = list(workbook_rows(args.source))
    if not rows:
        raise ValueError("Workbook contains no function cards")

    buffer = io.StringIO(newline="")
    writer = csv.writer(buffer, lineterminator="\n")
    writer.writerow(EXPECTED_HEADERS)
    writer.writerows(rows)
    generated = buffer.getvalue()

    if args.check:
        if not args.output.exists() or args.output.read_text(encoding="utf-8") != generated:
            raise SystemExit(
                f"{args.output} is stale; run {Path(__file__).name} to regenerate it"
            )
    else:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        with args.output.open("w", encoding="utf-8", newline="") as handle:
            handle.write(generated)

    family_count = len({row[0] for row in rows})
    action = "Verified" if args.check else "Wrote"
    print(f"{action} {len(rows)} cards across {family_count} families in {args.output}")


if __name__ == "__main__":
    main()
