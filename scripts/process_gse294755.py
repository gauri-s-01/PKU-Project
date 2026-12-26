#!/usr/bin/env python
"""Parse GSE294755 series-matrix metadata and label the 19 microarray samples."""

from __future__ import annotations

import argparse
import gzip
import re
from pathlib import Path

import pandas as pd


def read_series_matrix(path: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    metadata: dict[str, str] = {}
    sample_metadata: dict[str, dict[str, str]] = {}
    expression_start = None

    with gzip.open(path, "rt", encoding="utf-8", errors="replace", newline="") as handle:
        lines = handle.readlines()
    for line_number, line in enumerate(lines):
        if line.startswith("!series_matrix_table_begin"):
            expression_start = line_number + 1
            break
        match = re.match(r'^!([!A-Za-z0-9_.]+)\s+"?(.*)"?$', line.rstrip("\n"))
        if not match:
            continue
        key, value = match.groups()
        value = value.strip().strip('"')
        if key == "!Series_geo_accession":
            metadata["series_accession"] = value
        elif key == "!Series_sample_id":
            metadata["sample_ids"] = value
        elif key.startswith("!Sample_") and key not in {
            "!Sample_title",
            "!Sample_characteristics_ch1",
        }:
            continue

    sample_columns = re.findall(r"GSM\d+", metadata.get("sample_ids", ""))
    expression_lines = lines[expression_start:] if expression_start is not None else []
    table_lines = [
        line for line in expression_lines
        if not line.startswith("!series_matrix_table_end")
    ]
    temp = path.with_suffix(".parsed.tsv")
    temp.write_text("".join(table_lines), encoding="utf-8")
    expression = pd.read_csv(temp, sep="\t", low_memory=False)
    temp.unlink(missing_ok=True)

    with gzip.open(path, "rt", encoding="utf-8", errors="replace", newline="") as handle:
        lines = handle.readlines()
    accession_line = next(
        (line for line in lines if line.startswith("!Sample_geo_accession")),
        "",
    )
    gsm_ids = re.findall(r"GSM\d+", accession_line)
    for gsm in gsm_ids:
        sample_metadata.setdefault(gsm, {})

    title_line = next(
        (line for line in lines if line.startswith("!Sample_title")),
        "",
    )
    title_values = re.findall(r'"([^"]*)"', title_line)
    if len(title_values) == len(gsm_ids):
        for gsm, title in zip(gsm_ids, title_values):
            sample_metadata[gsm]["title"] = title

    for line in lines:
        if not line.startswith("!Sample_characteristics_ch1"):
            continue
        characteristic_values = re.findall(r'"([^"]*)"', line)
        if len(characteristic_values) == len(gsm_ids):
            for gsm, characteristics in zip(gsm_ids, characteristic_values):
                existing = sample_metadata[gsm].get("characteristics", "")
                sample_metadata[gsm]["characteristics"] = (
                    f"{existing}; {characteristics}" if existing else characteristics
                )

    sample_ids = [column for column in expression.columns if column.startswith("GSM")]
    records = []
    for gsm in sample_ids:
        title = sample_metadata.get(gsm, {}).get("title", "")
        text = f"{title} {sample_metadata.get(gsm, {}).get('characteristics', '')}".lower()
        is_high = "high phe" in text
        is_low = "low phe" in text
        is_noncarrier = title.lower().startswith("noncarrier")
        is_carrier = title.lower().startswith("carrier")
        records.append({
            "gsm": gsm,
            "title": title,
            "phe_condition": "high_Phe" if is_high else ("low_Phe" if is_low else "unknown"),
            "slc7a5_group": (
                "carrier" if is_carrier else ("noncarrier" if is_noncarrier else "unknown")
            ),
            "source": "GSE294755",
            "species": "Homo sapiens",
            "sample_type": "patient-derived cultured iPSC cells",
        })
    labels = pd.DataFrame(records)
    expression = expression.rename(columns={column: f"expr__{column}" for column in sample_ids})
    return labels, expression


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--matrix", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, default=Path("processed/external"))
    args = parser.parse_args()
    output_dir = args.output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    labels, expression = read_series_matrix(args.matrix.resolve())
    labels.to_csv(output_dir / "gse294755_sample_labels.csv", index=False)
    expression.to_parquet(output_dir / "gse294755_expression.parquet", index=False)
    print(labels["phe_condition"].value_counts().to_dict())
    print(labels["slc7a5_group"].value_counts().to_dict())


if __name__ == "__main__":
    main()
