#!/usr/bin/env python
"""Audit whether the available gut datasets contain actual virome information."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--label",
        type=Path,
        default=Path("data/attached/pediatric_labels.csv"),
    )
    parser.add_argument("--output-dir", type=Path, default=Path("processed/attached_tracks"))
    args = parser.parse_args()

    output_dir = args.output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    labels = pd.read_csv(args.label.resolve())
    result = {
        "assay": "16S rRNA V4 amplicon",
        "host_source": "human stool",
        "n_samples": int(len(labels)),
        "n_pku": int((labels["group"] == "PKU").sum()),
        "n_control": int((labels["group"] == "control").sum()),
        "direct_virome_reads": False,
        "can_test_virus_presence": False,
        "can_test_virus_abundance": False,
        "can_correlate_measured_virome_to_pku": False,
        "indirect_output_available": "Bacteria-to-known-phage host associations from Virus-Host DB",
        "interpretation": (
            "16S reads may be contaminated with trace non-bacterial DNA, but there is "
            "no validated protocol for recovering actual gut viral abundance from this assay."
        ),
        "required_next_data": [
            "Matched stool samples from PKU and controls",
            "Shotgun metagenomic or metatranscriptomic sequencing",
            "Preferably viral-like-particle enrichment for metavirome sequencing",
            "Predefined PKU/control and diet/metabolic-control labels",
            "Enough samples for cohort-level PERMANOVA and sparse models",
        ],
    }
    (output_dir / "virome_eligibility.json").write_text(
        json.dumps(result, indent=2), encoding="utf-8"
    )
    pd.DataFrame([result]).to_csv(output_dir / "virome_eligibility.csv", index=False)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
