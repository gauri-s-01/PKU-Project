#!/usr/bin/env python
"""Create an evidence-based external cohort catalog for model scope and training decisions."""

from __future__ import annotations

import argparse
import json
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--catalog",
        type=Path,
        default=Path("data/external_sources_catalog.csv"),
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("processed/external"),
    )
    args = parser.parse_args()

    catalog = pd.read_csv(args.catalog.resolve())
    pku_microbiome = catalog[catalog["source_id"].isin([
        "prjna447916",
        "prjna355863",
        "prjna908845",
    ])].copy()
    data_dir = Path("data/external").resolve()
    metadata_counts = {}
    for accession in ("PRJNA447916", "PRJNA355863", "PRJNA908845"):
        path = data_dir / f"{accession}_ena_metadata.csv"
        if path.exists():
            metadata = pd.read_csv(path, sep="\t")
            sample_column = (
                "sample_accession"
                if "sample_accession" in metadata.columns
                else "run_accession"
            )
            metadata_counts[accession] = {
                "run_count": int(len(metadata)),
                "sample_count": int(metadata[sample_column].nunique()) if sample_column in metadata.columns else 0,
            }
    output_dir = args.output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    pku_microbiome.to_csv(output_dir / "external_pku_microbiome_cohorts.csv", index=False)

    manifest = {
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "model_relevant_cohort_count": int(len(pku_microbiome)),
        "downloaded_metadata_counts": metadata_counts,
        "total_claimed_pku_controls_not_combinable": "Counts vary by study and no harmonized genus table was supplied",
        "why_not_merged": [
            "Different 16S primers and sequencing platforms",
            "Different taxonomic classifiers",
            "Different diets and phenotype definitions",
            "No patient-level matched counts in this package",
        ],
        "ready_for_raw_feature_training": False,
        "cohorts": pku_microbiome.to_dict("records"),
    }
    (output_dir / "external_training_manifest.json").write_text(
        json.dumps(manifest, indent=2), encoding="utf-8"
    )
    print(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    main()
