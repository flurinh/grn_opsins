"""Fetch and safely install the immutable Zenodo ground-truth artifact."""

from __future__ import annotations

import argparse
import hashlib
import shutil
import tempfile
import urllib.request
import zipfile
from pathlib import Path, PurePosixPath

from groundtruth_bundle import validate_groundtruth_bundle


ZENODO_RECORD = "21473640"
ZENODO_DOI = "10.5281/zenodo.21473640"
ARCHIVE_NAME = "grn_opsins_groundtruth.zip"
ARCHIVE_URL = (
    f"https://zenodo.org/api/records/{ZENODO_RECORD}/files/"
    f"{ARCHIVE_NAME}/content"
)
ARCHIVE_SHA256 = "4b66fa07f97ab5d18848fb198a2750d0e6be9a7ce74718a62f0fde00651c7fbe"
BUNDLE_ROOT = "grn_opsins_groundtruth"


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def fetch_bundle(output: Path, url: str = ARCHIVE_URL) -> dict:
    """Download, verify, validate, and atomically install the bundle."""

    output = output.resolve()
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="grn-groundtruth-") as temporary:
        temporary_path = Path(temporary)
        archive_path = temporary_path / ARCHIVE_NAME
        with urllib.request.urlopen(url, timeout=180) as response, archive_path.open("wb") as target:
            shutil.copyfileobj(response, target, length=1024 * 1024)
        observed = _sha256(archive_path)
        if observed != ARCHIVE_SHA256:
            raise RuntimeError(f"Zenodo archive SHA-256 mismatch: {observed} != {ARCHIVE_SHA256}")

        extract_root = temporary_path / "extracted"
        extract_root.mkdir()
        with zipfile.ZipFile(archive_path) as archive:
            for member in archive.infolist():
                path = PurePosixPath(member.filename)
                if path.is_absolute() or ".." in path.parts or not path.parts or path.parts[0] != BUNDLE_ROOT:
                    raise RuntimeError(f"Unsafe or unexpected archive member: {member.filename}")
            archive.extractall(extract_root)

        staged = extract_root / BUNDLE_ROOT
        summary = validate_groundtruth_bundle(staged)
        if output.exists():
            shutil.rmtree(output)
        shutil.move(str(staged), str(output))
        summary["root"] = str(output)
        return summary


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--url", default=ARCHIVE_URL)
    args = parser.parse_args()
    result = fetch_bundle(args.output, args.url)
    print(
        f"Installed {ZENODO_DOI} at {result['root']} "
        f"with {result['counts']['structure_files']} structures"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
