#!/usr/bin/env python
"""Download public PKU and PKU-model data sources documented in the project."""

from __future__ import annotations

import argparse
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path
from urllib.request import Request, urlopen


FILES = {
    "GSE294755_series_matrix.txt.gz": (
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE294nnn/GSE294755/matrix/"
        "GSE294755_series_matrix.txt.gz"
    ),
    "GSE294755_RAW.tar": (
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE294nnn/GSE294755/suppl/"
        "GSE294755_RAW.tar"
    ),
    "GSE148349-GPL24247_series_matrix.txt.gz": (
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE148nnn/GSE148349/matrix/"
        "GSE148349-GPL24247_series_matrix.txt.gz"
    ),
    "GSE148349-GPL24676_series_matrix.txt.gz": (
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE148nnn/GSE148349/matrix/"
        "GSE148349-GPL24676_series_matrix.txt.gz"
    ),
}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def download(url: str, destination: Path) -> None:
    request = Request(url, headers={"User-Agent": "PKU-Project-Reproducible-Pipeline/1.0"})
    with urlopen(request, timeout=180) as response:
        destination.parent.mkdir(parents=True, exist_ok=True)
        with destination.open("wb") as output:
            while True:
                chunk = response.read(1024 * 1024)
                if not chunk:
                    break
                output.write(chunk)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output-dir", type=Path, default=Path("data/external"))
    args = parser.parse_args()
    output_dir = args.output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)

    manifest = {
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "files": {},
    }
    for name, url in FILES.items():
        destination = output_dir / name
        if not destination.exists():
            print(f"Downloading {name}", flush=True)
            download(url, destination)
        manifest["files"][name] = {
            "url": url,
            "size_bytes": destination.stat().st_size,
            "sha256": sha256(destination),
        }
    (output_dir / "download_manifest.json").write_text(
        json.dumps(manifest, indent=2), encoding="utf-8"
    )
    print(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    main()
