# GRN function cards

`grn_function_cards_v2_ST1_UTF8_HEK2.xlsx` is the authoritative card dataset.
The application does not contain a second hardcoded copy of its families or
card text.

Generate the runtime CSV after editing the workbook:

```bash
python scripts/import_grn_function_cards.py
```

The command validates the exact five-column schema, ignores fully blank rows,
rejects partially populated rows or malformed GRNs, and writes
`backend/data/grn_function_cards_v2.csv`. The backend reads that CSV for
`GET /grn-functions`; the frontend groups the returned records by `family`.

Check that the generated file is current without changing it:

```bash
python scripts/import_grn_function_cards.py --check
```
