"""Validate the canonical GRN opsin ground-truth bundle.

The website deliberately has no legacy-data fallback.  A missing, incomplete,
or internally inconsistent bundle is a deployment error and prevents startup.
"""

from __future__ import annotations

import csv
import hashlib
import json
import re
from pathlib import Path
from typing import Any


BUNDLE_SCHEMA = "grn_opsins_groundtruth/v1"
PROPERTY_COLUMNS = (
    "short_name",
    "name",
    "species",
    "domain",
    "function",
    "function_detail",
    "pdb_id",
    "method",
    "resolution",
    "reference",
    "reference_year",
    "length",
    "uniprot_id",
    "sequence",
)
FUNCTION_CARD_COLUMNS = (
    "family",
    "protein function",
    "protein example",
    "grn",
    "function",
)
MANIFEST_COLUMNS = (
    "structure_id",
    "structure_type",
    "n_atoms",
    "n_grn_residues",
    "file",
)
REQUIRED_ROOT_FILES = {
    "bundle.json",
    "property.csv",
    "grn_reference.csv",
    "grn_config.json",
    "function_cards.csv",
    "structures",
}


class GroundtruthBundleError(RuntimeError):
    """Raised when the canonical website data artifact is unusable."""


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _read_csv(path: Path) -> tuple[tuple[str, ...], list[dict[str, str]]]:
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        columns = tuple(reader.fieldnames or ())
        return columns, list(reader)


def _require(condition: bool, message: str) -> None:
    if not condition:
        raise GroundtruthBundleError(message)


def _validate_reference_assignments(
    columns: tuple[str, ...], rows: list[dict[str, str]]
) -> None:
    """Reject malformed non-gap residue assignments before they reach the app."""

    _require(
        len(columns) == len(set(columns)),
        "grn_reference.csv has duplicate columns",
    )
    for row in rows:
        structure_id = row.get("structure_id", "")
        for grn in columns[1:]:
            assignment = row.get(grn, "").strip()
            _require(
                assignment == "-" or re.fullmatch(r"[A-Z]-?\d+", assignment) is not None,
                f"Malformed GRN assignment for {structure_id}/{grn}: {assignment!r}",
            )


def validate_groundtruth_bundle(root: Path) -> dict[str, Any]:
    """Validate *root* and return its trusted metadata and summary."""

    root = root.resolve()
    _require(root.is_dir(), f"Canonical ground-truth bundle is missing: {root}")
    actual_root = {path.name for path in root.iterdir()}
    _require(
        actual_root == REQUIRED_ROOT_FILES,
        "Canonical ground-truth bundle has unexpected root contents: "
        f"missing={sorted(REQUIRED_ROOT_FILES - actual_root)}, "
        f"extra={sorted(actual_root - REQUIRED_ROOT_FILES)}",
    )

    try:
        metadata = json.loads((root / "bundle.json").read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise GroundtruthBundleError(f"Invalid bundle.json: {exc}") from exc

    _require(metadata.get("schema") == BUNDLE_SCHEMA, "Unsupported bundle schema")
    _require(metadata.get("validation", {}).get("passed") is True, "Bundle validation is not marked as passed")
    sources = metadata.get("sources", {})
    expected_sources = {
        "property": "mo_exp_ST5_HEK1.xlsx",
        "grn_reference": "type_I_opsins.csv",
        "function_cards": "grn_function_cards_v2_ST1_UTF8_HEK2.xlsx",
    }
    for key, filename in expected_sources.items():
        observed = Path(str(sources.get(key, {}).get("file", ""))).name
        _require(observed == filename, f"Unexpected {key} provenance: {observed!r}")
    card_reconciliation = metadata.get("validation", {}).get("function_card_sources", {})
    _require(card_reconciliation.get("matching") is True, "Function-card names were not reconciled to ST5")
    _require(not card_reconciliation.get("unresolved_examples"), "Function cards contain unresolved protein examples")

    components = metadata.get("components")
    _require(isinstance(components, dict) and components, "bundle.json has no component inventory")
    for relative, record in components.items():
        path = (root / relative).resolve()
        _require(root in path.parents, f"Component escapes bundle root: {relative}")
        _require(path.is_file(), f"Bundle component is missing: {relative}")
        expected = str(record.get("sha256", ""))
        observed = _sha256(path)
        _require(observed == expected, f"SHA-256 mismatch for {relative}: {observed} != {expected}")

    property_columns, property_rows = _read_csv(root / "property.csv")
    _require(property_columns == PROPERTY_COLUMNS, f"Unexpected property.csv columns: {property_columns}")
    _require(len(property_rows) == 128, f"Expected 128 ST5-HEK1 property rows, found {len(property_rows)}")
    short_names = [row["short_name"].strip() for row in property_rows]
    _require(all(short_names) and len(short_names) == len(set(short_names)), "property.csv short_name values are empty or duplicated")
    pdb_ids = {row["pdb_id"].strip().casefold() for row in property_rows if row["pdb_id"].strip()}
    _require("9jws" in pdb_ids and "8wew" not in pdb_ids, "property.csv does not contain the ST5 9JWS replacement")

    reference_columns, reference_rows = _read_csv(root / "grn_reference.csv")
    _require(reference_columns and reference_columns[0] == "structure_id", "grn_reference.csv must begin with structure_id")
    _require(len(reference_rows) == 130, f"Expected 130 GRN reference rows, found {len(reference_rows)}")
    reference_ids = [row["structure_id"] for row in reference_rows]
    _require(len(reference_ids) == len(set(reference_ids)), "grn_reference.csv has duplicate structure_id values")
    _validate_reference_assignments(reference_columns, reference_rows)
    _require({"TARA_A", "TARA_B"}.issubset(reference_ids), "GRN reference lacks separate TARA_A and TARA_B rows")
    reference_by_id = {row["structure_id"]: row for row in reference_rows}
    tara_a_count = sum(value != "-" for key, value in reference_by_id["TARA_A"].items() if key != "structure_id")
    tara_b_count = sum(value != "-" for key, value in reference_by_id["TARA_B"].items() if key != "structure_id")
    _require(tara_a_count == 301 and tara_b_count == 329, "TARA reference domains have unexpected GRN counts")
    _require(
        reference_by_id["TARA_A"].get("5.451") == "I189"
        and reference_by_id["TARA_B"].get("5.451") == "-",
        "TARA_A/TARA_B insertion mapping is not distinct",
    )

    card_columns, card_rows = _read_csv(root / "function_cards.csv")
    _require(card_columns == FUNCTION_CARD_COLUMNS, f"Unexpected function_cards.csv columns: {card_columns}")
    _require(len(card_rows) == 84, f"Expected 84 function cards, found {len(card_rows)}")
    families = {row["family"].strip() for row in card_rows}
    _require(len(families) == 13, f"Expected 13 function-card families, found {len(families)}")

    manifest_columns, manifest_rows = _read_csv(root / "structures" / "manifest.csv")
    _require(manifest_columns == MANIFEST_COLUMNS, f"Unexpected structures/manifest.csv columns: {manifest_columns}")
    _require(len(manifest_rows) == 130, f"Expected 130 structure rows, found {len(manifest_rows)}")
    manifest_ids = [row["structure_id"] for row in manifest_rows]
    _require(len(manifest_ids) == len(set(manifest_ids)), "Structure manifest has duplicate structure_id values")
    _require(set(manifest_ids) == set(reference_ids), "Structure manifest and GRN reference identifiers differ")
    _require({"TARA_A", "TARA_B"}.issubset(manifest_ids), "Structure manifest lacks separate TARA domains")
    manifest_by_id = {row["structure_id"]: row for row in manifest_rows}
    _require(
        manifest_by_id["TARA_A"]["n_grn_residues"] == "301"
        and manifest_by_id["TARA_B"]["n_grn_residues"] == "329",
        "TARA structure manifest counts do not match the reference rows",
    )

    expected_structure_files: set[Path] = set()
    for row in manifest_rows:
        relative = Path(row["file"])
        _require(not relative.is_absolute() and ".." not in relative.parts, f"Unsafe structure path: {relative}")
        path = (root / relative).resolve()
        _require(root in path.parents and path.is_file(), f"Manifest structure file is missing: {relative}")
        expected_structure_files.add(path)
    actual_structure_files = {path.resolve() for path in (root / "structures").glob("*.csv.gz")}
    _require(actual_structure_files == expected_structure_files, "Structure file set does not exactly match manifest.csv")

    counts = metadata.get("counts", {})
    expected_counts = {
        "property_records": 128,
        "grn_reference_rows": 130,
        "structure_files": 130,
        "function_cards": 84,
        "function_card_families": 13,
    }
    _require(all(counts.get(key) == value for key, value in expected_counts.items()), "bundle.json counts do not match canonical counts")

    return {
        "root": str(root),
        "schema": BUNDLE_SCHEMA,
        "created_at": metadata.get("created_at"),
        "counts": expected_counts,
        "structure_ids": tuple(manifest_ids),
        "metadata": metadata,
    }


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bundle", type=Path)
    args = parser.parse_args()
    result = validate_groundtruth_bundle(args.bundle)
    print(json.dumps({key: value for key, value in result.items() if key not in {"metadata", "structure_ids"}}, indent=2))
