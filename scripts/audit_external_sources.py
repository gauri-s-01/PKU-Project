#!/usr/bin/env python
"""Audit the external-source catalog and downloaded files."""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import pandas as pd


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--catalog", type=Path, default=Path("data/external_sources_catalog.csv"))
    parser.add_argument("--download-dir", type=Path, default=Path("data/external"))
    parser.add_argument("--output-dir", type=Path, default=Path("processed/external"))
    args = parser.parse_args()
    catalog = pd.read_csv(args.catalog.resolve())
    output_dir = args.output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    catalog.to_csv(output_dir / "external_sources_catalog.csv", index=False)

    download_dir = args.download_dir.resolve()
    download_rows = []
    if download_dir.exists():
        for path in sorted(download_dir.iterdir()):
            if path.is_file() and path.name != "download_manifest.json":
                download_rows.append({
                    "file_name": path.name,
                    "size_bytes": path.stat().st_size,
                    "sha256": sha256(path),
                })
    pd.DataFrame(download_rows).to_csv(
        output_dir / "downloaded_external_files.csv", index=False
    )
    print(json.dumps({
        "catalog_rows": len(catalog),
        "downloaded_files": len(download_rows),
    }, indent=2))


if __name__ == "__main__":
    main()
