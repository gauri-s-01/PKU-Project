#!/usr/bin/env python
"""Audit GSE148349 sample metadata without mixing species or experimental models."""

from __future__ import annotations

import argparse
import gzip
import re
from pathlib import Path

import pandas as pd


def parse_matrix(path: Path) -> pd.DataFrame:
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        lines = handle.readlines()

    records: list[dict[str, str]] = []
    for accession_line, title_line, organism_line in zip(
        [line for line in lines if line.startswith("!Sample_geo_accession")],
        [line for line in lines if line.startswith("!Sample_title")],
        [line for line in lines if line.startswith("!Sample_organism_ch1")],
    ):
        gsm_ids = re.findall(r"GSM\d+", accession_line)
        titles = re.findall(r'"([^"]*)"', title_line)
        organisms = re.findall(r'"([^"]*)"', organism_line)
        if not (len(gsm_ids) == len(titles) == len(organisms)):
            continue
        for gsm, title, organism in zip(gsm_ids, titles, organisms):
            lower = title.lower()
            model = "mouse Pah-enu2 liver study" if organism == "Mus musculus" else "human cell line"
            records.append({
                "gsm": gsm,
                "title": title,
                "species": organism,
                "model_or_tissue": model,
                "is_pah_mouse_model": organism == "Mus musculus",
                "treatment_or_condition": (
                    "untreated" if "untreated" in lower
                    else "LNP" if "lnp" in lower
                    else "AAV" if "aav" in lower
                    else "base-editor condition" if "high" in lower or "rep" in lower
                    else "unknown"
                ),
                "source": "GSE148349",
                "classifier_relevance": (
                    "limited; mouse model"
                    if organism == "Mus musculus"
                    else "excluded; human cell-line/editing study"
                ),
            })
    return pd.DataFrame(records)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--matrix-dir", type=Path, default=Path("data/external"))
    parser.add_argument("--output-dir", type=Path, default=Path("processed/external"))
    args = parser.parse_args()
    output_dir = args.output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)

    frames = []
    for matrix in sorted(args.matrix_dir.resolve().glob("GSE148349-*_series_matrix.txt.gz")):
        frame = parse_matrix(matrix)
        frame["platform_matrix"] = matrix.name
        frames.append(frame)
    metadata = pd.concat(frames, ignore_index=True).drop_duplicates("gsm")
    metadata.to_csv(output_dir / "gse148349_sample_metadata.csv", index=False)
    print(metadata["species"].value_counts().to_dict())
    print(metadata["model_or_tissue"].value_counts().to_dict())


if __name__ == "__main__":
    main()
