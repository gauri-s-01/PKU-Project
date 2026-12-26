#!/usr/bin/env python
"""Validate and aggregate a user-provided measured virome abundance table."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd


REQUIRED = {"sample_id", "virus_name", "relative_abundance"}
OPTIONAL = {"group", "study_id", "run_id", "taxonomy", "detected_contig"}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, default=Path("processed/virome"))
    args = parser.parse_args()

    input_path = args.input.resolve()
    frame = pd.read_csv(input_path)
    missing = sorted(REQUIRED - set(frame.columns))
    if missing:
        raise ValueError(f"Missing required virome columns: {missing}")

    frame = frame.copy()
    frame["relative_abundance"] = pd.to_numeric(
        frame["relative_abundance"], errors="coerce"
    )
    if frame["relative_abundance"].isna().any():
        raise ValueError("relative_abundance contains missing or non-numeric values")
    frame = frame[frame["relative_abundance"] >= 0].copy()

    output_dir = args.output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    clean_path = output_dir / "virome_abundance_clean.csv"
    frame.to_csv(clean_path, index=False)

    summary = (
        frame.groupby(["sample_id", "virus_name"], as_index=False)["relative_abundance"]
        .sum()
        .sort_values(["sample_id", "relative_abundance"], ascending=[True, False])
    )
    summary.to_csv(output_dir / "virome_abundance_summary.csv", index=False)

    manifest = {
        "source_file": str(input_path),
        "rows": len(frame),
        "samples": int(frame["sample_id"].nunique()),
        "viruses": int(frame["virus_name"].nunique()),
        "groups": (
            sorted(frame["group"].dropna().unique().tolist())
            if "group" in frame.columns
            else []
        ),
        "requires_independent_validation": True,
        "detection_warning": (
            "This import assumes relative abundances come from a validated viral "
            "detection/abundance pipeline. It does not verify the raw FASTQ or contigs."
        ),
    }
    (output_dir / "virome_import_manifest.json").write_text(
        json.dumps(manifest, indent=2), encoding="utf-8"
    )
    print(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    main()
