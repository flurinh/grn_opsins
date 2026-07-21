# GRN function cards

`function_cards.csv` in Zenodo record `10.5281/zenodo.21473640` is the
authoritative website card dataset. It is generated from
`grn_function_cards_v2_ST1_UTF8_HEK2.xlsx` by the MOGRN release workflow.
The application does not contain a second runtime copy of its families or card
text. The backend reads the deposited CSV for `GET /grn-functions`; the
frontend groups those returned records by `family`.

Card changes are made in the MOGRN release checkout, where the HEK2 workbook is
validated against ST5-HEK1 names and converted to the canonical five-column
CSV. Publish a new Zenodo artifact version, then update the immutable record
and archive checksum in `backend/fetch_groundtruth_bundle.py`.
