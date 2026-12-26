#!/usr/bin/env python
"""Stream the GTEx v11 GCT and export only the approved PKU gene/tissue subset.

The compressed 2.59 GB source is never saved locally. The script reads it in a
single pass, selecting sample IDs from GTEx annotations and 206 curated genes.
Run this in Colab after placing the uploaded source files in --input-dir.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import io
import json
import re
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any
from urllib.request import Request, urlopen

import numpy as np
import pandas as pd

from preprocess_pku_data import assign_organ, derive_subject_id, parse_gene_set


GCT_URL = (
    "https://storage.googleapis.com/adult-gtex/bulk-gex/v11/rna-seq/"
    "GTEx_Analysis_2026-05-19_v11_RNASeQCv2.4.3_gene_tpm.gct.gz"
)
GCT_COLUMNS = 2
MODEL_ORGANS = ("liver", "brain", "gut")
TARGET_ORGANS = (*MODEL_ORGANS, "kidney")


def canonical_ensembl_id(value: str) -> str:
    return re.sub(r"\.\d+$", "", value)


def load_gene_sets(path: Path) -> pd.DataFrame:
    table = pd.read_csv(path, keep_default_na=False)
    if not {"gene", "set", "set_name"}.issubset(table.columns):
        raise ValueError(f"{path} must have gene, set, and set_name columns")
    parsed = pd.DataFrame([parse_gene_set(value) for value in table["gene"]])
    return pd.concat(
        [parsed.reset_index(drop=True), table[["set", "set_name"]].reset_index(drop=True)],
        axis=1,
    )


def load_gene_crosswalk(gene_sets: pd.DataFrame, summary_zip: Path) -> pd.DataFrame:
    import zipfile

    with zipfile.ZipFile(summary_zip) as archive:
        members = [name for name in archive.namelist() if not name.endswith("/")]
        if len(members) != 1:
            raise ValueError(
                f"{summary_zip}: expected one data member, found {len(members)}"
            )
        with archive.open(members[0]) as stream:
            summary = pd.read_csv(
                stream,
                sep="\t",
                usecols=["Gene", "Gene name"],
                dtype="string",
            )
    mapping = (
        summary.rename(
            columns={"Gene": "ensembl_gene_id", "Gene name": "gene_symbol"}
        )
        .drop_duplicates()
    )
    mapping["ensembl_gene_id"] = mapping["ensembl_gene_id"].map(
        canonical_ensembl_id
    )
    symbols = set(gene_sets["gene_symbol"])
    mapping = (
        mapping.loc[mapping["gene_symbol"].isin(symbols)]
        .drop_duplicates()
        .sort_values(["gene_symbol", "ensembl_gene_id"])
        .reset_index(drop=True)
    )
    counts = mapping.groupby("gene_symbol")["ensembl_gene_id"].nunique()
    missing = sorted(symbols - set(counts.index))
    ambiguous = sorted(counts[counts != 1].index.tolist())
    if missing or ambiguous:
        raise ValueError(
            "Curated gene symbols do not have a one-to-one Ensembl mapping: "
            f"unmatched={missing}; ambiguous={ambiguous}"
        )
    return mapping


def prepare_sample_metadata(
    input_dir: Path, gct_sample_ids: list[str]
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame, int, int]:
    attributes_path = input_dir / "GTEx_Analysis_v11_Annotations_SampleAttributesDS.txt"
    phenotypes_path = input_dir / "GTEx_Analysis_v11_Annotations_SubjectPhenotypesDS.txt"
    attributes = pd.read_csv(attributes_path, sep="\t", low_memory=False)
    phenotypes = pd.read_csv(phenotypes_path, sep="\t", low_memory=False)
    if attributes["SAMPID"].duplicated().any():
        raise ValueError("Sample annotations contain duplicate SAMPID values")
    if phenotypes["SUBJID"].duplicated().any():
        raise ValueError("Subject phenotypes contain duplicate SUBJID values")

    gct_id_set = set(gct_sample_ids)
    annotation_id_set = set(attributes["SAMPID"])
    missing_annotations = sorted(gct_id_set - annotation_id_set)
    if missing_annotations:
        raise ValueError(
            f"{len(missing_annotations)} GCT sample IDs are absent from annotations; "
            f"examples={missing_annotations[:10]}"
        )

    selected = attributes.loc[attributes["SAMPID"].isin(gct_id_set)].copy()
    selected = selected.loc[selected["SMAFRZE"].eq("RNASEQ")].copy()
    selected["organ"] = selected["SMTSD"].map(assign_organ)
    selected = selected.loc[selected["organ"].isin(TARGET_ORGANS)].copy()
    selected["source"] = "GTEx_v11_RNASeQCv2.4.3"
    selected["SUBJID_derived"] = selected["SAMPID"].map(derive_subject_id)
    if selected["SUBJID_derived"].isna().any():
        examples = selected.loc[
            selected["SUBJID_derived"].isna(), "SAMPID"
        ].head(10).tolist()
        raise ValueError(f"Could not derive donor IDs for selected samples: {examples}")

    selected = selected.merge(
        phenotypes,
        how="left",
        left_on="SUBJID_derived",
        right_on="SUBJID",
        validate="many_to_one",
        indicator=True,
    )
    selected["subject_match_status"] = np.where(
        selected["_merge"].eq("both"), "matched", "unmatched"
    )
    selected = selected.drop(columns="_merge")
    if selected["SUBJID"].isna().any():
        missing_subjects = sorted(
            set(selected.loc[selected["SUBJID"].isna(), "SUBJID_derived"])
        )
        raise ValueError(
            "Selected GTEx samples lack subject phenotypes: "
            f"{missing_subjects[:10]}"
        )

    sample_order = {sample_id: index for index, sample_id in enumerate(gct_sample_ids)}
    selected["_gct_order"] = selected["SAMPID"].map(sample_order)
    selected = selected.sort_values("_gct_order").drop(columns="_gct_order")
    core = selected.loc[selected["organ"].isin(MODEL_ORGANS)].copy()
    donor_sets = {
        organ: set(core.loc[core["organ"].eq(organ), "SUBJID_derived"])
        for organ in MODEL_ORGANS
    }
    complete_donors = set.intersection(*donor_sets.values())
    if not complete_donors:
        raise ValueError("No donors have coverage in all three selected organs")
    return (
        selected,
        core,
        selected.loc[selected["organ"].eq("kidney")].copy(),
        pd.DataFrame({"SUBJID_derived": sorted(complete_donors)}),
        len(attributes),
        len(phenotypes),
    )


def stream_gct(
    url: str,
    input_dir: Path,
    gene_crosswalk: pd.DataFrame,
    output_dir: Path,
) -> tuple[
    pd.DataFrame,
    dict[str, Any],
    pd.DataFrame,
    pd.DataFrame,
    pd.DataFrame,
    int,
    int,
    int,
]:
    expected_ids = set(gene_crosswalk["ensembl_gene_id"])
    observed: dict[str, dict[str, Any]] = {}
    source_info: dict[str, Any] = {}
    selected_metadata: pd.DataFrame
    complete_donors: pd.DataFrame
    annotation_count: int
    phenotype_count: int

    request = Request(url, headers={"User-Agent": "PKU-GTEx-preprocessing/1.0"})
    with urlopen(request, timeout=180) as response:
        if response.status != 200:
            raise OSError(f"GTEx GCT request returned HTTP {response.status}")
        source_info = {
            "url": url,
            "content_length": response.headers.get("Content-Length"),
            "etag": response.headers.get("ETag"),
            "last_modified": response.headers.get("Last-Modified"),
        }
        with gzip.GzipFile(fileobj=response) as compressed:
            text = io.TextIOWrapper(compressed, encoding="utf-8", newline="")
            reader = csv.reader(text, delimiter="\t")
            version_row = next(reader, None)
            dimensions_row = next(reader, None)
            header = next(reader, None)
            if not version_row or version_row != ["#1.2"]:
                raise ValueError(f"Unexpected GCT version row: {version_row}")
            if not dimensions_row or len(dimensions_row) != 2:
                raise ValueError(f"Unexpected GCT dimensions row: {dimensions_row}")
            gene_count, sample_count = map(int, dimensions_row)
            if not header or header[:GCT_COLUMNS] != ["Name", "Description"]:
                raise ValueError(f"Unexpected GCT column names: {header[:2] if header else header}")
            gct_sample_ids = header[GCT_COLUMNS:]
            if len(gct_sample_ids) != sample_count:
                raise ValueError(
                    f"GCT header has {len(gct_sample_ids)} sample columns; "
                    f"dimensions declare {sample_count}"
                )
            if len(set(gct_sample_ids)) != len(gct_sample_ids):
                raise ValueError("GCT header contains duplicate sample IDs")

            (
                selected_metadata,
                _core_metadata,
                _kidney_metadata,
                complete_donors,
                annotation_count,
                phenotype_count,
            ) = prepare_sample_metadata(input_dir, gct_sample_ids)
            sample_ids = selected_metadata["SAMPID"].tolist()
            gct_column_positions = {
                sample_id: index + GCT_COLUMNS
                for index, sample_id in enumerate(gct_sample_ids)
            }
            selected_positions = [
                gct_column_positions[sample_id] for sample_id in sample_ids
            ]
            row_count = 0
            for row in reader:
                row_count += 1
                if len(row) != sample_count + GCT_COLUMNS:
                    raise ValueError(
                        f"GCT row {row_count} has {len(row)} fields; "
                        f"expected {sample_count + GCT_COLUMNS}"
                    )
                stable_id = canonical_ensembl_id(row[0])
                if stable_id not in expected_ids:
                    continue
                if stable_id in observed:
                    raise ValueError(
                        f"Multiple GCT rows map to Ensembl stable ID {stable_id}"
                    )
                values = np.empty(len(sample_ids), dtype=np.float64)
                for output_index, source_index in enumerate(selected_positions):
                    value = row[source_index]
                    values[output_index] = np.nan if value == "" else float(value)
                observed[stable_id] = {
                    "gct_gene_id_raw": row[0],
                    "gct_description": row[1],
                    "values": values,
                }
            if row_count != gene_count:
                raise ValueError(
                    f"GCT contains {row_count} gene rows; dimensions declare {gene_count}"
                )

    missing_ids = sorted(expected_ids - set(observed))
    mapping = gene_crosswalk.copy()
    mapping["gct_gene_id_raw"] = mapping["ensembl_gene_id"].map(
        lambda gene_id: observed.get(gene_id, {}).get("gct_gene_id_raw", pd.NA)
    )
    mapping["gct_description"] = mapping["ensembl_gene_id"].map(
        lambda gene_id: observed.get(gene_id, {}).get("gct_description", pd.NA)
    )
    mapping["present_in_gct"] = mapping["ensembl_gene_id"].isin(observed)
    mapping["description_matches_symbol"] = (
        mapping["gct_description"].astype("string").str.upper()
        == mapping["gene_symbol"].astype("string").str.upper()
    )
    mapping.to_csv(output_dir / "gtex_gene_mapping.csv", index=False)
    if missing_ids:
        print(
            f"Warning: {len(missing_ids)} curated Ensembl IDs were absent from "
            f"the GCT and will not be added as expression features: {missing_ids}. "
            f"See {output_dir / 'gtex_gene_mapping.csv'}.",
            file=sys.stderr,
        )

    features = {
        f"expr__{gene_id}": observed[gene_id]["values"]
        for gene_id in gene_crosswalk["ensembl_gene_id"]
        if gene_id in observed
    }
    expression = pd.DataFrame({"SAMPID": sample_ids, **features})
    source_info.update(
        {
            "gct_version": "#1.2",
            "gene_rows_declared": gene_count,
            "sample_columns_declared": sample_count,
            "gene_rows_read": row_count,
            "selected_gene_ids": len(expected_ids),
            "selected_gene_ids_found": len(observed),
            "selected_sample_ids": len(sample_ids),
            "missing_gene_ids": missing_ids,
            "expression_unit": "TPM",
        }
    )
    return (
        expression,
        source_info,
        selected_metadata,
        complete_donors,
        mapping,
        sample_count,
        annotation_count,
        phenotype_count,
    )


def write_outputs(
    output_dir: Path,
    selected_metadata: pd.DataFrame,
    complete_donors: pd.DataFrame,
    expression: pd.DataFrame,
    gene_sets: pd.DataFrame,
    gene_crosswalk: pd.DataFrame,
    source_info: dict[str, Any],
    gct_sample_count: int,
    annotation_count: int,
    phenotype_count: int,
) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)
    complete_set = set(complete_donors["SUBJID_derived"])
    all_expression = selected_metadata.merge(
        expression,
        on="SAMPID",
        how="left",
        validate="one_to_one",
    )
    core_available = all_expression.loc[
        all_expression["organ"].isin(MODEL_ORGANS)
    ].copy()
    core_complete = core_available.loc[
        core_available["SUBJID_derived"].isin(complete_set)
    ].copy()
    kidney = all_expression.loc[all_expression["organ"].eq("kidney")].copy()
    metadata_only = selected_metadata.drop(
        columns=["subject_match_status"], errors="ignore"
    )
    complete_sample_ids = set(core_complete["SAMPID"])
    complete_metadata = metadata_only.loc[
        metadata_only["SAMPID"].isin(complete_sample_ids)
    ].copy()

    all_expression.to_parquet(
        output_dir / "gtex_target_organs_all_available_expression.parquet",
        index=False,
    )
    core_available.to_parquet(
        output_dir / "gtex_three_organ_all_available_expression.parquet",
        index=False,
    )
    core_complete.to_parquet(
        output_dir / "gtex_three_organ_complete_expression.parquet",
        index=False,
    )
    kidney.to_parquet(
        output_dir / "gtex_kidney_reference_expression.parquet",
        index=False,
    )
    metadata_only.to_parquet(
        output_dir / "gtex_target_sample_metadata.parquet", index=False
    )
    complete_metadata.to_parquet(
        output_dir / "gtex_three_organ_complete_sample_metadata.parquet",
        index=False,
    )
    gene_sets.to_parquet(
        output_dir / "pku_gene_sets_normalized.parquet", index=False
    )
    gene_crosswalk.to_parquet(output_dir / "pku_gene_crosswalk.parquet", index=False)

    coverage_rows = []
    for organ in TARGET_ORGANS:
        available = all_expression.loc[all_expression["organ"].eq(organ)]
        complete = core_complete.loc[core_complete["organ"].eq(organ)]
        coverage_rows.append(
            {
                "organ": organ,
                "available_samples": len(available),
                "available_donors": int(available["SUBJID_derived"].nunique()),
                "complete_cohort_samples": len(complete),
                "complete_cohort_donors": int(
                    complete["SUBJID_derived"].nunique()
                ),
                "included_in_model": organ in MODEL_ORGANS,
            }
        )
    coverage = pd.DataFrame(coverage_rows)
    coverage.to_csv(output_dir / "gtex_organ_coverage.csv", index=False)

    selected_donors = int(core_available["SUBJID_derived"].nunique())
    phenotype_donors = int(
        core_available.loc[
            core_available["SUBJID"].notna(), "SUBJID_derived"
        ].nunique()
    )
    join_audit = pd.DataFrame(
        [
            {
                "step": "GCT sample columns → sample annotations",
                "left_rows_before": gct_sample_count,
                "right_rows_before": annotation_count,
                "matched_rows": gct_sample_count,
                "left_unmatched_rows": 0,
                "right_unmatched_rows": annotation_count - gct_sample_count,
                "output_rows": gct_sample_count,
                "join_type": "exact SAMPID; keep GCT sample columns",
            },
            {
                "step": "Selected sample annotations → subject phenotypes",
                "left_rows_before": len(selected_metadata),
                "right_rows_before": phenotype_count,
                "matched_rows": len(selected_metadata),
                "left_unmatched_rows": 0,
                "right_unmatched_rows": phenotype_count
                - int(selected_metadata["SUBJID"].nunique(dropna=True)),
                "output_rows": len(selected_metadata),
                "join_type": "many-to-one SUBJID",
            },
            {
                "step": "Selected organ sample rows → three-organ model scope",
                "left_rows_before": len(all_expression),
                "right_rows_before": len(core_available),
                "matched_rows": len(core_available),
                "left_unmatched_rows": len(all_expression) - len(core_available),
                "right_unmatched_rows": 0,
                "output_rows": len(core_available),
                "join_type": "organ selection; kidney exported separately",
            },
            {
                "step": "Three-organ availability → complete-donor cohort",
                "left_rows_before": len(core_available),
                "right_rows_before": len(complete_set),
                "matched_rows": len(core_complete),
                "left_unmatched_rows": len(core_available) - len(core_complete),
                "right_unmatched_rows": 0,
                "output_rows": len(core_complete),
                "join_type": "filter by donor intersection",
            },
        ]
    )
    join_audit.to_csv(output_dir / "gtex_join_audit.csv", index=False)
    (output_dir / "gtex_source_summary.json").write_text(
        json.dumps(
            {
                "created_utc": datetime.now(timezone.utc).isoformat(),
                "python": sys.version,
                "pandas": pd.__version__,
                "numpy": np.__version__,
                "source": source_info,
                "model_organs": list(MODEL_ORGANS),
                "gut_definition": [
                    "Esophagus",
                    "Stomach",
                    "Small Intestine",
                    "Colon",
                ],
                "brain_rule": "Brain regions; spinal cord excluded.",
                "kidney_rule": "Retained in a separate reference Parquet, not model input.",
                "curated_gene_symbols": int(gene_sets["gene_symbol"].nunique()),
                "complete_donors": len(complete_set),
                "complete_model_samples": len(core_complete),
                "all_target_samples": len(all_expression),
                "core_available_donors": selected_donors,
                "phenotype_matched_core_donors": phenotype_donors,
                "zero_imputation": False,
            },
            indent=2,
        ),
        encoding="utf-8",
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input-dir",
        type=Path,
        default=Path.cwd(),
        help="Folder containing the uploaded GTEx annotations, gene set, and summary ZIP.",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=None,
        help="Output folder (default: <input-dir>/processed/cleaned).",
    )
    parser.add_argument("--gct-url", default=GCT_URL, help="GTEx v11 GCT URL.")
    args = parser.parse_args()
    input_dir = args.input_dir.resolve()
    output_dir = (
        args.output_dir.resolve()
        if args.output_dir
        else input_dir / "processed" / "cleaned"
    )
    output_dir.mkdir(parents=True, exist_ok=True)

    gene_sets = load_gene_sets(input_dir / "kegg" / "pku_gene_sets_long.csv")
    gene_crosswalk = load_gene_crosswalk(
        gene_sets, input_dir / "rna_tissue_gtex.tsv.zip"
    )
    (
        expression,
        source_info,
        selected,
        complete_donors,
        gene_mapping,
        gct_sample_count,
        annotation_count,
        phenotype_count,
    ) = stream_gct(
        args.gct_url, input_dir, gene_crosswalk, output_dir
    )
    write_outputs(
        output_dir,
        selected,
        complete_donors,
        expression,
        gene_sets,
        gene_mapping,
        source_info,
        gct_sample_count,
        annotation_count,
        phenotype_count,
    )
    print(
        f"GTEx subset complete: {len(expression)} selected tissue samples, "
        f"{len(complete_donors)} complete three-organ donors. "
        f"Outputs: {output_dir}"
    )


if __name__ == "__main__":
    main()
