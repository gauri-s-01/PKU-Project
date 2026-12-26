#!/usr/bin/env python
"""Audit and harmonize the uploaded PKU/GTEx data without changing source files."""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import json
import re
import shutil
import sys
import zipfile
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
from typing import Any
from urllib.request import Request, urlopen

import numpy as np
import pandas as pd


INPUT_FILES = [
    "geo_pku_candidates.csv",
    "GTEx_Analysis_v11_Annotations_SampleAttributesDS.txt",
    "GTEx_Analysis_v11_Annotations_SubjectPhenotypesDS.txt",
    "pku_cross_organ_expression.csv.gz",
    "pku_cross_organ_expression.parquet",
    "rna_tissue_consensus.tsv.zip",
    "rna_tissue_gtex.tsv.zip",
    "kegg/hsa00350_genes.tsv",
    "kegg/hsa00360_genes.tsv",
    "kegg/hsa00380_genes.tsv",
    "kegg/hsa00400_genes.tsv",
    "kegg/hsa00790_genes.tsv",
    "kegg/hsa04916_genes.tsv",
    "kegg/pku_gene_sets_long.csv",
    "processed/manifest.json",
    "processed/pah_variants_clinvar.csv",
    "processed/pku_cross_organ_expression.csv.gz",
    "processed/pku_cross_organ_expression.parquet",
    "processed/pku_cross_organ_metadata.csv",
    "processed/pku_gene_sets.csv",
]

KEGG_FILES = [
    "kegg/hsa00350_genes.tsv",
    "kegg/hsa00360_genes.tsv",
    "kegg/hsa00380_genes.tsv",
    "kegg/hsa00400_genes.tsv",
    "kegg/hsa00790_genes.tsv",
    "kegg/hsa04916_genes.tsv",
]

KEY_COLUMNS = {
    "geo_pku_candidates.csv": ["accession"],
    "GTEx_Analysis_v11_Annotations_SampleAttributesDS.txt": ["SAMPID"],
    "GTEx_Analysis_v11_Annotations_SubjectPhenotypesDS.txt": ["SUBJID"],
    "pku_cross_organ_expression.csv.gz": ["Unnamed: 0"],
    "pku_cross_organ_expression.parquet": [],
    "rna_tissue_consensus.tsv.zip": ["Gene", "Tissue"],
    "rna_tissue_gtex.tsv.zip": ["Gene", "Tissue"],
    "pah_variants_clinvar.csv": ["#AlleleID"],
    "pku_cross_organ_metadata.csv": ["sample_id"],
    "pku_gene_sets_long.csv": ["gene", "set"],
    "pku_gene_sets.csv": ["gene", "set"],
}

GCT_URL = (
    "https://storage.googleapis.com/adult-gtex/bulk-gex/v11/rna-seq/"
    "GTEx_Analysis_2026-05-19_v11_RNASeQCv2.4.3_gene_tpm.gct.gz"
)
GCT_HEADER_RANGE_BYTES = 16 * 1024 * 1024


def read_gct_header(url: str = GCT_URL) -> dict[str, Any]:
    request = Request(
        url,
        headers={
            "Range": f"bytes=0-{GCT_HEADER_RANGE_BYTES - 1}",
            "Accept-Encoding": "identity",
            "User-Agent": "PKU-GTEx-preprocessing/1.0",
        },
    )
    with urlopen(request, timeout=60) as response:
        if response.status != 206:
            raise OSError(
                "GTEx server did not honor the bounded header request; "
                "the full source was not read."
            )
        content_range = response.headers.get("Content-Range", "")
        expected_range_prefix = f"bytes 0-{GCT_HEADER_RANGE_BYTES - 1}/"
        if not content_range.startswith(expected_range_prefix):
            raise OSError(f"Unexpected GTEx Content-Range: {content_range}")
        compressed_header = response.read(GCT_HEADER_RANGE_BYTES)
        if len(compressed_header) != GCT_HEADER_RANGE_BYTES:
            raise OSError(
                f"Expected {GCT_HEADER_RANGE_BYTES} bytes from the bounded GCT "
                f"header request; received {len(compressed_header)}"
            )
        metadata = {
            "url": url,
            "content_range": content_range,
            "range_bytes_read": len(compressed_header),
            "source_size_bytes": int(content_range.rsplit("/", 1)[1]),
            "etag": response.headers.get("ETag"),
            "last_modified": response.headers.get("Last-Modified"),
        }

    with gzip.GzipFile(fileobj=io.BytesIO(compressed_header)) as compressed:
        text = io.TextIOWrapper(compressed, encoding="utf-8", newline="")
        reader = csv.reader(text, delimiter="\t")
        version = next(reader, None)
        dimensions = next(reader, None)
        header = next(reader, None)
    if version != ["#1.2"] or not dimensions or len(dimensions) != 2:
        raise ValueError(f"Unexpected GTEx GCT header: {version}, {dimensions}")
    if not header or header[:2] != ["Name", "Description"]:
        raise ValueError("GTEx GCT is missing the expected Name/Description columns")
    gene_rows, sample_columns = map(int, dimensions)
    sample_ids = header[2:]
    if len(sample_ids) != sample_columns:
        raise ValueError(
            f"GCT header contains {len(sample_ids)} sample IDs; "
            f"dimensions declare {sample_columns}"
        )
    if len(set(sample_ids)) != len(sample_ids):
        raise ValueError("GTEx GCT header contains duplicate sample IDs")
    metadata.update(
        {
            "version": version[0],
            "gene_rows": gene_rows,
            "sample_columns": sample_columns,
            "sample_ids": sample_ids,
        }
    )
    return metadata


def read_table(path: Path) -> pd.DataFrame:
    suffix = path.suffix.lower()
    if suffix == ".parquet":
        return pd.read_parquet(path)
    if suffix == ".zip":
        with zipfile.ZipFile(path) as archive:
            members = [name for name in archive.namelist() if not name.endswith("/")]
            if len(members) != 1:
                raise ValueError(f"{path}: expected one data member, found {len(members)}")
            with archive.open(members[0]) as stream:
                return pd.read_csv(stream, sep="\t", low_memory=False)
    if path.name.startswith("hsa") and suffix == ".tsv":
        return pd.read_csv(
            path,
            sep="\t",
            header=None,
            names=["pathway_id", "kegg_gene_id"],
            dtype="string",
        )
    if suffix == ".gz":
        return pd.read_csv(path, compression="gzip", low_memory=False)
    if suffix == ".txt" or suffix == ".tsv":
        return pd.read_csv(path, sep="\t", low_memory=False)
    if suffix == ".csv":
        return pd.read_csv(path, low_memory=False)
    raise ValueError(f"Unsupported input format: {path}")


def parse_gene_set(raw_value: Any) -> dict[str, Any]:
    raw = str(raw_value)
    fields = raw.split("\t")
    if len(fields) == 3 and fields[0] == "CDS":
        sequence_type, location, symbol = fields
    elif len(fields) == 1 and fields[0].strip():
        sequence_type, location, symbol = "CUSTOM", pd.NA, fields[0].strip()
    else:
        raise ValueError(f"Unrecognized gene-set identifier format: {raw!r}")
    if not symbol.strip():
        raise ValueError(f"Empty gene symbol in gene-set identifier: {raw!r}")
    return {
        "gene_raw": raw,
        "gene_symbol": symbol.strip(),
        "sequence_type": sequence_type,
        "genomic_location": location,
    }


def assign_organ(tissue: Any) -> str | None:
    if not isinstance(tissue, str):
        return None
    if tissue.startswith("Liver"):
        return "liver"
    if tissue.startswith("Brain") and "Spinal cord" not in tissue:
        return "brain"
    if tissue.startswith("Kidney"):
        return "kidney"
    if tissue.startswith(("Esophagus", "Stomach", "Small Intestine", "Colon")):
        return "gut"
    return None


def derive_subject_id(sample_id: Any) -> Any:
    if not isinstance(sample_id, str):
        return pd.NA
    match = re.match(r"^(GTEX-[^-]+)", sample_id)
    return match.group(1) if match else pd.NA


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def write_parquet(frame: pd.DataFrame, output_dir: Path, name: str) -> None:
    frame.to_parquet(output_dir / name, index=False)


def inventory_inputs(
    root: Path, output_dir: Path
) -> tuple[pd.DataFrame, pd.DataFrame]:
    inventory_rows: list[dict[str, Any]] = []
    missing_rows: list[dict[str, Any]] = []
    for relative in INPUT_FILES:
        path = root / relative
        if not path.is_file():
            raise FileNotFoundError(f"Required source file is missing: {path}")
        if path.suffix.lower() == ".json":
            content = json.loads(path.read_text(encoding="utf-8"))
            inventory_rows.append(
                {
                    "source_file": relative,
                    "format": "JSON",
                    "rows": pd.NA,
                    "columns_count": len(content) if isinstance(content, dict) else pd.NA,
                    "columns": ";".join(content.keys()) if isinstance(content, dict) else "",
                    "dtypes": "JSON object",
                    "missing_cells": pd.NA,
                    "columns_with_missing": pd.NA,
                    "duplicate_rows": pd.NA,
                    "key_columns": "",
                    "key_unique_counts": "",
                    "size_bytes": path.stat().st_size,
                    "sha256": sha256_file(path),
                }
            )
            continue

        frame = read_table(path)
        key_columns = KEY_COLUMNS.get(path.name, [])
        if path.name.startswith("hsa") and path.suffix.lower() == ".tsv":
            key_columns = ["pathway_id", "kegg_gene_id"]
        if path.name in ("rna_tissue_consensus.tsv.zip", "rna_tissue_gtex.tsv.zip"):
            key_columns = ["Gene", "Tissue"]
        missing = frame.isna().sum()
        key_uniques = {
            key: int(frame[key].nunique(dropna=True))
            for key in key_columns
            if key in frame.columns
        }
        inventory_rows.append(
            {
                "source_file": relative,
                "format": path.suffix.lstrip(".").upper(),
                "rows": len(frame),
                "columns_count": len(frame.columns),
                "columns": ";".join(map(str, frame.columns)),
                "dtypes": json.dumps(
                    dict(Counter(str(dtype) for dtype in frame.dtypes)),
                    sort_keys=True,
                ),
                "missing_cells": int(missing.sum()),
                "columns_with_missing": int((missing > 0).sum()),
                "duplicate_rows": int(frame.duplicated().sum()),
                "key_columns": ";".join(key_columns),
                "key_unique_counts": json.dumps(key_uniques, sort_keys=True),
                "size_bytes": path.stat().st_size,
                "sha256": sha256_file(path),
            }
        )
        for column, count in missing[missing > 0].items():
            missing_rows.append(
                {
                    "source_file": relative,
                    "column": str(column),
                    "missing_values": int(count),
                }
            )
        del frame

    inventory = pd.DataFrame(inventory_rows)
    missingness = pd.DataFrame(
        missing_rows, columns=["source_file", "column", "missing_values"]
    )
    inventory.to_csv(output_dir / "input_inventory.csv", index=False)
    missingness.to_csv(output_dir / "column_missingness.csv", index=False)
    return inventory, missingness


def add_merge_audit(
    rows: list[dict[str, Any]],
    name: str,
    left_rows: int,
    right_rows: int,
    matched_rows: int,
    output_rows: int,
    join_type: str,
    notes: str,
    left_unmatched_rows: int,
    right_unmatched_rows: int,
) -> None:
    rows.append(
        {
            "step": name,
            "left_rows_before": left_rows,
            "right_rows_before": right_rows,
            "matched_rows": matched_rows,
            "left_unmatched_rows": left_unmatched_rows,
            "right_unmatched_rows": right_unmatched_rows,
            "output_rows": output_rows,
            "join_type": join_type,
            "notes": notes,
        }
    )


def integrate_gtex_extraction(
    root: Path,
    output_dir: Path,
    expected_target_metadata: pd.DataFrame,
    expected_complete_metadata: pd.DataFrame,
    expected_gene_crosswalk: pd.DataFrame,
) -> dict[str, Any] | None:
    extraction_files = [
        "gtex_target_organs_all_available_expression.parquet",
        "gtex_three_organ_all_available_expression.parquet",
        "gtex_three_organ_complete_expression.parquet",
        "gtex_kidney_reference_expression.parquet",
        "gtex_target_sample_metadata.parquet",
        "gtex_three_organ_complete_sample_metadata.parquet",
        "pku_gene_sets_normalized.parquet",
        "gtex_gene_mapping.csv",
        "gtex_organ_coverage.csv",
        "gtex_join_audit.csv",
        "gtex_source_summary.json",
    ]
    existing = [name for name in extraction_files if (root / name).is_file()]
    if not existing:
        return None
    missing_files = sorted(set(extraction_files) - set(existing))
    if missing_files:
        raise FileNotFoundError(
            "GTEx extraction outputs are incomplete; missing: "
            + ", ".join(missing_files)
        )

    with (root / "gtex_source_summary.json").open(encoding="utf-8") as stream:
        source_summary = json.load(stream)
    source_info = source_summary.get("source", {})
    if source_info.get("url") != GCT_URL:
        raise ValueError("GTEx extraction summary source URL does not match expected GCT")

    expression_files = {
        "target": "gtex_target_organs_all_available_expression.parquet",
        "core": "gtex_three_organ_all_available_expression.parquet",
        "complete": "gtex_three_organ_complete_expression.parquet",
        "kidney": "gtex_kidney_reference_expression.parquet",
    }
    expressions = {
        key: pd.read_parquet(root / filename)
        for key, filename in expression_files.items()
    }
    target_ids = set(expected_target_metadata["SAMPID"])
    core_ids = set(
        expected_target_metadata.loc[
            expected_target_metadata["organ"].isin(["liver", "brain", "gut"]),
            "SAMPID",
        ]
    )
    complete_ids = set(expected_complete_metadata["SAMPID"])
    kidney_ids = set(
        expected_target_metadata.loc[
            expected_target_metadata["organ"].eq("kidney"), "SAMPID"
        ]
    )
    expected_sample_ids = {
        "target": target_ids,
        "core": core_ids,
        "complete": complete_ids,
        "kidney": kidney_ids,
    }
    for key, frame in expressions.items():
        if "SAMPID" not in frame or frame["SAMPID"].isna().any():
            raise ValueError(f"{expression_files[key]} has missing SAMPID values")
        if frame["SAMPID"].duplicated().any():
            raise ValueError(f"{expression_files[key]} has duplicate SAMPID values")
        if set(frame["SAMPID"]) != expected_sample_ids[key]:
            raise ValueError(
                f"{expression_files[key]} sample IDs do not match the "
                "header-verified metadata cohort"
            )

    gene_mapping = pd.read_csv(root / "gtex_gene_mapping.csv")
    required_mapping_columns = {
        "ensembl_gene_id",
        "gene_symbol",
        "present_in_gct",
    }
    if not required_mapping_columns.issubset(gene_mapping.columns):
        raise ValueError("gtex_gene_mapping.csv is missing required columns")
    if gene_mapping["ensembl_gene_id"].duplicated().any():
        raise ValueError("gtex_gene_mapping.csv contains duplicate Ensembl IDs")
    expected_gene_ids = set(expected_gene_crosswalk["ensembl_gene_id"])
    if set(gene_mapping["ensembl_gene_id"]) != expected_gene_ids:
        raise ValueError("GTEx gene mapping does not match the curated crosswalk")
    missing_gene_ids = sorted(
        gene_mapping.loc[
            ~gene_mapping["present_in_gct"].astype(bool), "ensembl_gene_id"
        ].tolist()
    )
    summarized_missing = sorted(source_info.get("missing_gene_ids", []))
    if missing_gene_ids != summarized_missing:
        raise ValueError("GTEx source summary and gene mapping disagree on missing IDs")

    expression_feature_sets: dict[str, set[str]] = {}
    missing_expression_cells = 0
    for key, frame in expressions.items():
        feature_columns = [c for c in frame.columns if c.startswith("expr__")]
        feature_ids = {c.removeprefix("expr__") for c in feature_columns}
        expression_feature_sets[key] = feature_ids
        if feature_ids != expected_gene_ids - set(missing_gene_ids):
            raise ValueError(
                f"{expression_files[key]} feature columns disagree with the "
                "GCT gene mapping"
            )
        values = frame[feature_columns].apply(pd.to_numeric, errors="raise")
        finite_mask = np.isfinite(values.to_numpy(dtype=np.float64))
        invalid_mask = ~finite_mask & ~values.isna().to_numpy()
        if invalid_mask.any():
            raise ValueError(f"{expression_files[key]} contains infinite TPM values")
        if (values < 0).any().any():
            raise ValueError(f"{expression_files[key]} contains negative TPM values")
        missing_expression_cells = max(
            missing_expression_cells, int(values.isna().sum().sum())
        )
    if len(set(map(frozenset, expression_feature_sets.values()))) != 1:
        raise ValueError("GTEx expression tables have inconsistent feature columns")

    expected_counts = {
        "selected_sample_ids": len(target_ids),
        "complete_donors": expected_complete_metadata["SUBJID_derived"].nunique(),
        "complete_model_samples": len(complete_ids),
        "all_target_samples": len(target_ids),
        "selected_gene_ids": len(expected_gene_ids),
        "selected_gene_ids_found": len(expected_gene_ids) - len(missing_gene_ids),
    }
    for key, expected_value in expected_counts.items():
        actual_value = (
            source_info.get(key)
            if key in source_info
            else source_summary.get(key)
        )
        if actual_value != expected_value:
            raise ValueError(
                f"GTEx source summary {key}={actual_value!r}; "
                f"expected {expected_value}"
            )

    merge_rows: list[dict[str, Any]] = []
    add_merge_audit(
        merge_rows,
        "Header-verified target samples → GTEx expression",
        len(target_ids),
        len(expressions["target"]),
        len(target_ids),
        len(expressions["target"]),
        "one-to-one exact SAMPID",
        "All extracted expression rows match the expected target sample metadata.",
        0,
        0,
    )
    add_merge_audit(
        merge_rows,
        "Curated Ensembl IDs → GTEx expression features",
        len(expected_gene_ids),
        len(expressions["target"].columns) - len(
            [column for column in expressions["target"].columns if not column.startswith("expr__")]
        ),
        len(expected_gene_ids) - len(missing_gene_ids),
        len(expected_gene_ids) - len(missing_gene_ids),
        "exact stable Ensembl ID",
        "Absent genes remain listed in the mapping and are not imputed as zero.",
        len(missing_gene_ids),
        0,
    )

    output_dir.mkdir(parents=True, exist_ok=True)
    copied_files = [
        *expression_files.values(),
        "gtex_gene_mapping.csv",
        "gtex_organ_coverage.csv",
        "gtex_join_audit.csv",
        "gtex_source_summary.json",
    ]
    for filename in copied_files:
        shutil.copy2(root / filename, output_dir / filename)

    return {
        "source_url": source_info["url"],
        "target_samples": len(target_ids),
        "core_samples": len(core_ids),
        "complete_donors": int(expected_counts["complete_donors"]),
        "complete_samples": len(complete_ids),
        "kidney_reference_samples": len(kidney_ids),
        "curated_gene_ids": len(expected_gene_ids),
        "measured_gene_ids": len(expected_gene_ids) - len(missing_gene_ids),
        "missing_gene_ids": missing_gene_ids,
        "missing_expression_cells": missing_expression_cells,
        "expression_unit": source_info.get("expression_unit"),
        "copied_files": copied_files,
        "merge_audit": merge_rows,
    }


def run(root: Path, output_dir: Path) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)
    inventory, missingness = inventory_inputs(root, output_dir)
    source_hashes = dict(
        zip(inventory["source_file"], inventory["sha256"], strict=True)
    )
    duplicate_pairs = [
        (
            "root/current expression CSV",
            "pku_cross_organ_expression.csv.gz",
            "processed/pku_cross_organ_expression.csv.gz",
        ),
        (
            "root/current expression Parquet",
            "pku_cross_organ_expression.parquet",
            "processed/pku_cross_organ_expression.parquet",
        ),
        (
            "root/gene-set CSV",
            "kegg/pku_gene_sets_long.csv",
            "processed/pku_gene_sets.csv",
        ),
    ]
    duplicate_checks = pd.DataFrame(
        [
            {
                "pair": label,
                "source_a": path_a,
                "source_b": path_b,
                "byte_identical": source_hashes[path_a] == source_hashes[path_b],
                "sha256_a": source_hashes[path_a],
                "sha256_b": source_hashes[path_b],
            }
            for label, path_a, path_b in duplicate_pairs
        ]
    )
    duplicate_checks.to_csv(output_dir / "duplicate_source_checks.csv", index=False)
    merge_rows: list[dict[str, Any]] = []

    candidates = read_table(root / "geo_pku_candidates.csv")
    write_parquet(candidates, output_dir, "geo_pku_candidates.parquet")

    sample_attributes = read_table(
        root / "GTEx_Analysis_v11_Annotations_SampleAttributesDS.txt"
    ).copy()
    subject_phenotypes = read_table(
        root / "GTEx_Analysis_v11_Annotations_SubjectPhenotypesDS.txt"
    )
    if sample_attributes["SAMPID"].duplicated().any():
        raise ValueError("GTEx sample annotations contain duplicate SAMPID values")
    if subject_phenotypes["SUBJID"].duplicated().any():
        raise ValueError("GTEx phenotypes contain duplicate SUBJID values")

    sample_attributes = sample_attributes.assign(
        SUBJID_derived=sample_attributes["SAMPID"].map(derive_subject_id)
    )
    gct_header = read_gct_header()
    gct_sample_ids = set(gct_header["sample_ids"])
    sample_annotation_ids = set(sample_attributes["SAMPID"])
    missing_sample_annotations = sorted(gct_sample_ids - sample_annotation_ids)
    if missing_sample_annotations:
        raise ValueError(
            f"{len(missing_sample_annotations)} GCT sample IDs are missing annotations; "
            f"examples={missing_sample_annotations[:10]}"
        )
    add_merge_audit(
        merge_rows,
        "GTEx GCT sample columns → sample annotations",
        len(gct_sample_ids),
        len(sample_attributes),
        len(gct_sample_ids),
        len(gct_sample_ids),
        "inner, exact SAMPID",
        "Header-only GCT validation; the full matrix is handled by the Colab script.",
        0,
        len(sample_attributes) - len(gct_sample_ids),
    )
    sample_subject = sample_attributes.merge(
        subject_phenotypes,
        how="left",
        left_on="SUBJID_derived",
        right_on="SUBJID",
        validate="many_to_one",
        indicator=True,
    ).copy()
    subject_matched = sample_subject["_merge"].eq("both")
    add_merge_audit(
        merge_rows,
        "GTEx sample annotations → subject phenotypes",
        len(sample_attributes),
        len(subject_phenotypes),
        int(subject_matched.sum()),
        len(sample_subject),
        "left, many-to-one",
        "Unmatched sample rows are retained; they are not assigned synthetic phenotypes.",
        len(sample_attributes) - int(subject_matched.sum()),
        len(
            set(subject_phenotypes["SUBJID"])
            - set(sample_attributes["SUBJID_derived"].dropna().astype(str))
        ),
    )
    sample_subject = sample_subject.assign(
        subject_match_status=np.where(subject_matched, "matched", "unmatched")
    )
    sample_subject = sample_subject.drop(columns="_merge")
    write_parquet(
        sample_attributes, output_dir, "gtex_sample_attributes.parquet"
    )
    write_parquet(
        subject_phenotypes, output_dir, "gtex_subject_phenotypes.parquet"
    )
    write_parquet(
        sample_subject, output_dir, "gtex_sample_subject_metadata.parquet"
    )

    expression_csv = read_table(root / "pku_cross_organ_expression.csv.gz")
    if "Unnamed: 0" not in expression_csv:
        raise ValueError("Current cross-organ CSV is missing its sample-id column")
    expression_csv = expression_csv.rename(columns={"Unnamed: 0": "sample_id"})
    current_metadata = read_table(root / "processed/pku_cross_organ_metadata.csv")
    if expression_csv["sample_id"].duplicated().any():
        raise ValueError("Current cross-organ expression has duplicate sample IDs")
    if current_metadata["sample_id"].duplicated().any():
        raise ValueError("Current cross-organ metadata has duplicate sample IDs")

    reference = expression_csv.merge(
        current_metadata,
        how="outer",
        on="sample_id",
        validate="one_to_one",
        indicator=True,
    )
    reference_matched = reference["_merge"].eq("both")
    reference_left_unmatched = int(reference["_merge"].eq("left_only").sum())
    reference_right_unmatched = int(reference["_merge"].eq("right_only").sum())
    add_merge_audit(
        merge_rows,
        "Current cross-organ expression → metadata",
        len(expression_csv),
        len(current_metadata),
        int(reference_matched.sum()),
        len(reference),
        "outer, one-to-one",
        "All sample IDs must match; this source has no canonical GTEx SAMPID.",
        reference_left_unmatched,
        reference_right_unmatched,
    )
    if not reference_matched.all():
        raise ValueError("Current cross-organ expression and metadata IDs do not agree")
    reference = reference.drop(columns="_merge")

    parquet_matrix = pd.read_parquet(root / "pku_cross_organ_expression.parquet")
    feature_columns = [
        column for column in expression_csv.columns if column != "sample_id"
    ]
    if list(parquet_matrix.columns) != feature_columns:
        raise ValueError("CSV and Parquet current matrices have different feature columns")
    if len(parquet_matrix) != len(expression_csv) or not np.allclose(
        expression_csv[feature_columns].to_numpy(dtype=float),
        parquet_matrix[feature_columns].to_numpy(dtype=float),
        rtol=0,
        atol=3e-15,
        equal_nan=True,
    ):
        raise ValueError(
            "Current CSV/Parquet matrices differ beyond expected float rounding"
        )
    write_parquet(reference, output_dir, "cross_organ_reference.parquet")

    raw_gene_sets = read_table(root / "kegg/pku_gene_sets_long.csv")
    parsed = pd.DataFrame(
        [parse_gene_set(value) for value in raw_gene_sets["gene"]]
    )
    normalized_gene_sets = pd.concat(
        [
            parsed.reset_index(drop=True),
            raw_gene_sets[["set", "set_name"]].reset_index(drop=True),
        ],
        axis=1,
    )
    if normalized_gene_sets.duplicated(["gene_symbol", "set"]).any():
        raise ValueError("Parsed gene-set table has duplicate gene_symbol/set pairs")
    write_parquet(
        normalized_gene_sets, output_dir, "pku_gene_sets_normalized.parquet"
    )
    normalized_gene_sets.to_csv(
        output_dir / "pku_gene_sets_normalized.csv", index=False
    )

    consensus = read_table(root / "rna_tissue_consensus.tsv.zip").rename(
        columns={
            "Gene": "ensembl_gene_id",
            "Gene name": "gene_symbol",
            "Tissue": "tissue",
            "nTPM": "ntpm",
        }
    )
    gtex_summary = read_table(root / "rna_tissue_gtex.tsv.zip").rename(
        columns={
            "Gene": "ensembl_gene_id",
            "Gene name": "gene_symbol",
            "Tissue": "tissue",
            "TPM": "tpm",
            "pTPM": "ptpm",
            "nTPM": "ntpm",
        }
    )
    consensus["source_file"] = "rna_tissue_consensus.tsv.zip"
    gtex_summary["source_file"] = "rna_tissue_gtex.tsv.zip"
    write_parquet(consensus, output_dir, "rna_tissue_consensus.parquet")
    write_parquet(gtex_summary, output_dir, "rna_tissue_gtex_summary.parquet")

    selected_symbols = set(normalized_gene_sets["gene_symbol"])
    symbol_mapping = (
        gtex_summary[["ensembl_gene_id", "gene_symbol"]]
        .drop_duplicates()
        .loc[lambda frame: frame["gene_symbol"].isin(selected_symbols)]
        .sort_values(["gene_symbol", "ensembl_gene_id"])
        .reset_index(drop=True)
    )
    mapping_counts = symbol_mapping.groupby("gene_symbol")[
        "ensembl_gene_id"
    ].nunique()
    missing_symbols = sorted(selected_symbols - set(mapping_counts.index))
    ambiguous_symbols = sorted(mapping_counts[mapping_counts > 1].index.tolist())
    mapping_report = pd.DataFrame(
        {
            "gene_symbol": sorted(selected_symbols),
        }
    ).merge(
        symbol_mapping,
        on="gene_symbol",
        how="left",
        validate="one_to_many",
        indicator=True,
    )
    mapping_report["mapping_status"] = np.where(
        mapping_report["_merge"].eq("both"), "mapped", "unmatched"
    )
    mapping_report = mapping_report.drop(columns="_merge")
    mapping_report.to_csv(output_dir / "gene_mapping_report.csv", index=False)
    write_parquet(symbol_mapping, output_dir, "pku_gene_crosswalk.parquet")
    symbol_mapping.to_csv(output_dir / "pku_gene_crosswalk.csv", index=False)
    if missing_symbols or ambiguous_symbols:
        raise ValueError(
            "Curated gene mapping is not one-to-one: "
            f"unmatched={missing_symbols}; ambiguous={ambiguous_symbols}"
        )
    add_merge_audit(
        merge_rows,
        "Curated gene symbols → Ensembl IDs",
        len(selected_symbols),
        len(symbol_mapping),
        len(selected_symbols),
        len(symbol_mapping),
        "exact symbol crosswalk, one-to-one for selected genes",
        "All 206 parsed curated symbols must map to exactly one Ensembl stable ID.",
        len(missing_symbols),
        0,
    )

    kegg_tables = []
    for relative in KEGG_FILES:
        table = read_table(root / relative)
        table["source_file"] = relative
        kegg_tables.append(table)
    kegg_genes = pd.concat(kegg_tables, ignore_index=True)
    if kegg_genes.duplicated(["pathway_id", "kegg_gene_id"]).any():
        raise ValueError("KEGG pathway tables contain duplicate pathway/gene pairs")
    write_parquet(kegg_genes, output_dir, "kegg_pathway_genes.parquet")
    kegg_genes.to_csv(output_dir / "kegg_pathway_genes.csv", index=False)

    clinvar = read_table(root / "processed/pah_variants_clinvar.csv")
    for column in ("ReferenceAllele", "AlternateAllele"):
        raw_column = f"{column}_raw"
        clean_column = f"{column}_clean"
        clinvar[raw_column] = clinvar[column].astype("string")
        missing_allele = (
            clinvar[raw_column].str.strip().str.lower().isin(["", "na", "n/a", "-"])
        )
        clinvar[clean_column] = clinvar[raw_column].mask(missing_allele, pd.NA)
    write_parquet(clinvar, output_dir, "pah_variants_clinvar.parquet")

    # Match annotations to the exact GCT header; expression values are extracted in Colab.
    target_metadata = sample_subject.loc[
        sample_subject["SAMPID"].isin(gct_sample_ids)
        & sample_subject["SMAFRZE"].eq("RNASEQ")
    ].copy().assign(
        organ=lambda frame: frame["SMTSD"].map(assign_organ),
        source="GTEx_v11_RNASeQCv2.4.3",
        SUBJID_derived=lambda frame: frame["SUBJID_derived"].astype("string"),
    )
    target_metadata = target_metadata.loc[target_metadata["organ"].notna()].copy()
    core_metadata = target_metadata.loc[
        target_metadata["organ"].isin(["liver", "brain", "gut"])
    ].copy()
    donor_sets = {
        organ: set(
            core_metadata.loc[core_metadata["organ"].eq(organ), "SUBJID_derived"]
            .dropna()
            .astype(str)
        )
        for organ in ("liver", "brain", "gut")
    }
    complete_donors = set.intersection(*donor_sets.values())
    complete_metadata = core_metadata.loc[
        core_metadata["SUBJID_derived"].astype(str).isin(complete_donors)
    ].copy()
    kidney_metadata = target_metadata.loc[
        target_metadata["organ"].eq("kidney")
    ].copy()
    write_parquet(
        target_metadata, output_dir, "gtex_target_sample_metadata.parquet"
    )
    write_parquet(
        complete_metadata,
        output_dir,
        "gtex_three_organ_complete_sample_metadata.parquet",
    )
    write_parquet(
        kidney_metadata,
        output_dir,
        "gtex_kidney_reference_sample_metadata.parquet",
    )

    add_merge_audit(
        merge_rows,
        "Header-verified target samples → subject phenotypes",
        len(target_metadata),
        len(subject_phenotypes),
        int(target_metadata["SUBJID"].notna().sum()),
        len(target_metadata),
        "left, many-to-one",
        "Sample IDs match the GCT header; expression values are extracted in Colab.",
        len(target_metadata) - int(target_metadata["SUBJID"].notna().sum()),
        len(
            set(subject_phenotypes["SUBJID"])
            - set(target_metadata["SUBJID_derived"].dropna().astype(str))
        ),
    )
    add_merge_audit(
        merge_rows,
        "Three-organ availability → complete-donor cohort",
        len(core_metadata),
        len(complete_donors),
        len(complete_metadata),
        len(complete_metadata),
        "filter by donor intersection",
        "Liver + brain (excluding spinal cord) + broad GI; retain all tissue subsites.",
        len(core_metadata) - len(complete_metadata),
        0,
    )
    external_extraction = integrate_gtex_extraction(
        root,
        output_dir,
        target_metadata,
        complete_metadata,
        symbol_mapping,
    )
    if external_extraction is not None:
        merge_rows.extend(external_extraction.pop("merge_audit"))
        print(
            "GTEx expression validated: "
            f"{external_extraction['target_samples']} samples, "
            f"{external_extraction['measured_gene_ids']}/"
            f"{external_extraction['curated_gene_ids']} curated genes."
        )
        if external_extraction["missing_gene_ids"]:
            print(
                "Warning: curated genes absent from GTEx: "
                + ", ".join(external_extraction["missing_gene_ids"]),
                file=sys.stderr,
            )
    merge_audit = pd.DataFrame(merge_rows)
    merge_audit.to_csv(output_dir / "integration_counts.csv", index=False)

    coverage_rows = []
    for organ in ("liver", "brain", "gut", "kidney"):
        available = target_metadata.loc[target_metadata["organ"].eq(organ)]
        core = complete_metadata.loc[complete_metadata["organ"].eq(organ)]
        coverage_rows.append(
            {
                "organ": organ,
                "available_samples_gct_header_verified": len(available),
                "available_donors_gct_header_verified": int(
                    available["SUBJID_derived"].nunique(dropna=True)
                ),
                "complete_cohort_samples_gct_header_verified": len(core),
                "complete_cohort_donors": len(complete_donors)
                if organ in ("liver", "brain", "gut")
                else 0,
                "in_three_organ_model": organ in ("liver", "brain", "gut"),
            }
        )
    coverage = pd.DataFrame(coverage_rows)
    coverage.to_csv(output_dir / "organ_coverage.csv", index=False)

    manifest = {
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "python": sys.version,
        "pandas": pd.__version__,
        "numpy": np.__version__,
        "input_sha256": {
            row["source_file"]: row["sha256"]
            for row in inventory.to_dict(orient="records")
        },
        "model_organs": ["liver", "brain", "gut"],
        "brain_rule": "Brain SMTSD values; spinal cord excluded and retained out-of-scope.",
        "gut_rule": "Esophagus, stomach, small intestine, and colon; retain SMTSD subsite.",
        "kidney_rule": "Preserved as a separate reference table, excluded from selected model.",
        "complete_donors_header_verified": len(complete_donors),
        "gct_header": {
            key: value
            for key, value in gct_header.items()
            if key != "sample_ids"
        },
        "gene_symbols": len(selected_symbols),
        "external_gct_url": GCT_URL,
        "external_gct_status": (
            "Header/range validated; full expression not downloaded locally."
            if external_extraction is None
            else "Colab extraction outputs validated and copied into the cleaned "
            "output directory."
        ),
        "external_gtex_extraction": external_extraction,
        "zero_imputation": False,
    }
    (output_dir / "cleaned_manifest.json").write_text(
        json.dumps(manifest, indent=2), encoding="utf-8"
    )
    make_report(
        output_dir,
        inventory,
        missingness,
        merge_audit,
        coverage,
        duplicate_checks,
        len(selected_symbols),
        len(complete_donors),
        len(complete_metadata),
        len(target_metadata),
        len(core_metadata),
        len(kidney_metadata),
        external_extraction,
    )


def make_report(
    output_dir: Path,
    inventory: pd.DataFrame,
    missingness: pd.DataFrame,
    merge_audit: pd.DataFrame,
    coverage: pd.DataFrame,
    duplicate_checks: pd.DataFrame,
    gene_count: int,
    donor_count: int,
    complete_sample_count: int,
    target_sample_count: int,
    core_sample_count: int,
    kidney_sample_count: int,
    external_extraction: dict[str, Any] | None = None,
) -> None:
    missing_key = (
        missingness.loc[
            missingness["source_file"].eq("GTEx_Analysis_v11_Annotations_SubjectPhenotypesDS.txt")
        ]
        .to_dict(orient="records")
    )
    lines = [
        "# PKU multi-organ data integration report",
        "",
        "## Scope",
        "",
        "This report was generated from the uploaded sources. Original files are left untouched.",
        "The selected model cohort is liver + brain (spinal cord excluded) + broad GI,",
        "with donor-complete coverage. Kidney is retained in a separate reference table.",
        "",
        "## Source audit",
        "",
        f"- Files inventoried: {len(inventory)}",
        f"- Columns with missing values across inputs: {len(missingness)} column/source pairs",
        "- Duplicate rows were profiled per file; see `input_inventory.csv`.",
        "- Per-column missingness is in `column_missingness.csv`.",
        "- The ClinVar allele fields contain literal `na` sentinels; normalized allele",
        "  columns are null while the raw strings are retained.",
        "- Duplicate export checks: "
        + "; ".join(
            f"{row['pair']}={'yes' if row['byte_identical'] else 'no'}"
            for row in duplicate_checks.to_dict(orient="records")
        )
        + ".",
        "",
        "## Validated relationships and row counts",
        "",
        "See `integration_counts.csv` for every join/filter count and `organ_coverage.csv`",
        "for donor/sample coverage. Current cross-organ expression and metadata join",
        "one-to-one on their synthetic `sample_id` strings; this is not a GTEx donor key.",
        "GTEx sample annotations join many-to-one to subject phenotypes by the parsed",
        "GTEx donor ID. Unmatched non-person/pool sample records are retained and flagged.",
        "",
        f"- Parsed PKU/KEGG gene set: {gene_count} unique symbols; see `gene_mapping_report.csv`.",
        f"- GCT-header-matched target samples: {target_sample_count}; "
        f"three-organ model-scope samples: {core_sample_count}; separate kidney "
        f"reference samples: {kidney_sample_count}.",
        f"- Three-organ complete donors from header-verified GTEx sample IDs: {donor_count}.",
        f"- Tissue sample rows among those donors: {complete_sample_count}.",
        "- Broad GI retains esophagus, stomach, terminal ileum, and colon as distinct tissues.",
        "- Missing biological measurements remain missing; no zero imputation is performed.",
        "",
        "## External GTEx v11 expression",
        "",
        "## Modeling cautions",
        "",
        "- GTEx and uploaded tissue summaries are healthy-reference data, not a PKU patient cohort.",
        "- ClinVar variants are population-level PAH annotations, not donor genotypes.",
        "- GEO candidates are study metadata only; raw expression and sample phenotypes are absent.",
        "- Split train/test by donor; never split samples from the same donor across folds.",
        "- Do not treat absence of a tissue sample as zero expression.",
        "",
        "### Subject phenotype missingness",
        "",
    ]
    if external_extraction is None:
        lines[lines.index("## Modeling cautions"):lines.index("## Modeling cautions")] = [
            "The external GCT header was checked with a bounded range request: 74,628 gene rows",
            "and 19,616 sample columns. Its sample IDs match the uploaded GTEx sample annotations.",
            "The full 2.59 GB compressed matrix was not downloaded in this run. Use",
            "`scripts/extract_gtex_v11_colab.py` to stream it in Colab and write only the selected",
            "genes and tissues to Parquet. That script rechecks sample/gene IDs and emits its own",
            "row-count, unmatched-ID, and missing-gene summaries.",
            "",
        ]
    else:
        missing_genes = ", ".join(external_extraction["missing_gene_ids"]) or "None"
        lines[lines.index("## Modeling cautions"):lines.index("## Modeling cautions")] = [
            f"The GTEx v11 GCT extraction was validated against the local cohort: "
            f"{external_extraction['target_samples']} target samples, "
            f"{external_extraction['core_samples']} liver/brain/GI samples, "
            f"{external_extraction['complete_donors']} complete donors, and "
            f"{external_extraction['complete_samples']} complete-cohort tissue rows.",
            f"Expression is TPM. {external_extraction['measured_gene_ids']} of "
            f"{external_extraction['curated_gene_ids']} curated genes are present; "
            f"absent Ensembl IDs: {missing_genes}. Missing genes were not imputed.",
            "The validated expression Parquet files and GTEx extraction audit files are in this folder.",
            "",
        ]
    if missing_key:
        lines.extend(
            f"- `{row['column']}`: {row['missing_values']} missing"
            for row in missing_key
        )
    else:
        lines.append("- None")
    (output_dir / "integration_report.md").write_text(
        "\n".join(lines) + "\n", encoding="utf-8"
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input-root",
        type=Path,
        default=Path(__file__).resolve().parents[1],
        help="Folder containing the uploaded source files.",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=None,
        help="Output folder (default: <input-root>/processed/cleaned).",
    )
    args = parser.parse_args()
    output_dir = args.output_dir or args.input_root / "processed" / "cleaned"
    run(args.input_root.resolve(), output_dir.resolve())
    print(f"Preprocessing complete: {output_dir.resolve()}")


if __name__ == "__main__":
    main()
