#!/usr/bin/env python
"""Build a curated, non-destructive PKU/GTEx model-input package."""

from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd


MODEL_ORGANS = ("liver", "brain", "gut")
EXPRESSION_FILE = "gtex_three_organ_complete_expression.parquet"


def build_gene_graph_tables(
    crosswalk: pd.DataFrame,
    gene_sets: pd.DataFrame,
    measured_gene_ids: set[str],
    organs: tuple[str, ...] = MODEL_ORGANS,
) -> dict[str, pd.DataFrame]:
    required_crosswalk = {"ensembl_gene_id", "gene_symbol"}
    required_sets = {"gene_symbol", "set", "set_name"}
    if not required_crosswalk.issubset(crosswalk.columns):
        raise ValueError("Gene crosswalk is missing required columns")
    if not required_sets.issubset(gene_sets.columns):
        raise ValueError("Normalized gene sets are missing required columns")
    if crosswalk["ensembl_gene_id"].duplicated().any():
        raise ValueError("Gene crosswalk contains duplicate Ensembl IDs")
    if crosswalk["gene_symbol"].duplicated().any():
        raise ValueError("Gene crosswalk contains ambiguous gene symbols")

    memberships = gene_sets[["gene_symbol", "set", "set_name"]].drop_duplicates()
    unknown_symbols = sorted(set(memberships["gene_symbol"]) - set(crosswalk["gene_symbol"]))
    if unknown_symbols:
        raise ValueError(f"Gene-set symbols are absent from crosswalk: {unknown_symbols}")
    memberships = memberships.merge(
        crosswalk,
        on="gene_symbol",
        how="left",
        validate="many_to_one",
    )
    memberships["expression_available"] = memberships["ensembl_gene_id"].isin(
        measured_gene_ids
    )

    gene_nodes = crosswalk.copy()
    membership_counts = (
        memberships.groupby("gene_symbol")["set"].nunique().rename("gene_set_count")
    )
    gene_nodes = gene_nodes.merge(
        membership_counts,
        on="gene_symbol",
        how="left",
        validate="one_to_one",
    )
    gene_nodes["gene_set_count"] = gene_nodes["gene_set_count"].fillna(0).astype("int64")
    gene_nodes["expression_available"] = gene_nodes["ensembl_gene_id"].isin(
        measured_gene_ids
    )

    organ_frame = pd.DataFrame({"organ": organs})
    measured_nodes = gene_nodes.loc[gene_nodes["expression_available"]].copy()
    organ_gene_nodes = measured_nodes.merge(organ_frame, how="cross")
    organ_gene_nodes["node_id"] = (
        "gene::"
        + organ_gene_nodes["organ"]
        + "::"
        + organ_gene_nodes["ensembl_gene_id"]
    )
    organ_gene_nodes["node_type"] = "gene"

    pathway_nodes = (
        memberships[["set", "set_name"]]
        .drop_duplicates()
        .sort_values(["set", "set_name"])
        .reset_index(drop=True)
    )
    organ_pathway_nodes = pathway_nodes.merge(organ_frame, how="cross")
    organ_pathway_nodes["node_id"] = (
        "pathway::" + organ_pathway_nodes["organ"] + "::" + organ_pathway_nodes["set"]
    )
    organ_pathway_nodes["node_type"] = "pathway"

    intraorgan_edges = memberships.loc[memberships["expression_available"]].merge(
        organ_frame, how="cross"
    )
    intraorgan_edges["source_node_id"] = (
        "gene::"
        + intraorgan_edges["organ"]
        + "::"
        + intraorgan_edges["ensembl_gene_id"]
    )
    intraorgan_edges["target_node_id"] = (
        "pathway::" + intraorgan_edges["organ"] + "::" + intraorgan_edges["set"]
    )
    intraorgan_edges["edge_type"] = "gene_set_membership"
    intraorgan_edges["direction"] = "undirected"

    interorgan_rows = []
    for row in measured_nodes.itertuples(index=False):
        for source_organ, target_organ in itertools.combinations(organs, 2):
            interorgan_rows.append(
                {
                    "source_node_id": (
                        f"gene::{source_organ}::{row.ensembl_gene_id}"
                    ),
                    "target_node_id": (
                        f"gene::{target_organ}::{row.ensembl_gene_id}"
                    ),
                    "ensembl_gene_id": row.ensembl_gene_id,
                    "gene_symbol": row.gene_symbol,
                    "source_organ": source_organ,
                    "target_organ": target_organ,
                    "edge_type": "same_gene_across_organs",
                    "direction": "undirected",
                }
            )
    interorgan_edges = pd.DataFrame(interorgan_rows)

    return {
        "gene_nodes": gene_nodes.sort_values("ensembl_gene_id").reset_index(drop=True),
        "organ_gene_nodes": organ_gene_nodes.sort_values(
            ["organ", "ensembl_gene_id"]
        ).reset_index(drop=True),
        "pathway_nodes": pathway_nodes,
        "organ_pathway_nodes": organ_pathway_nodes.sort_values(
            ["organ", "set"]
        ).reset_index(drop=True),
        "curated_gene_set_memberships": memberships.sort_values(
            ["set", "ensembl_gene_id"]
        ).reset_index(drop=True),
        "intraorgan_gene_pathway_edges": intraorgan_edges[
            [
                "source_node_id",
                "target_node_id",
                "organ",
                "ensembl_gene_id",
                "gene_symbol",
                "set",
                "set_name",
                "edge_type",
                "direction",
            ]
        ].sort_values(["organ", "set", "ensembl_gene_id"]).reset_index(drop=True),
        "interorgan_same_gene_edges": interorgan_edges,
    }


def prepare_clinvar_variants(clinvar: pd.DataFrame) -> pd.DataFrame:
    columns = {
        "#AlleleID": "clinvar_allele_id",
        "Type": "variant_type",
        "Name": "variant_name",
        "GeneID": "gene_entrez_id",
        "GeneSymbol": "gene_symbol",
        "HGNC_ID": "hgnc_id",
        "ClinicalSignificance": "clinical_significance",
        "PhenotypeList": "phenotype_list",
        "Origin": "origin",
        "Assembly": "assembly",
        "Chromosome": "chromosome",
        "Start": "start",
        "Stop": "stop",
        "ReferenceAlleleVCF": "ref_allele_vcf",
        "AlternateAlleleVCF": "alt_allele_vcf",
        "ReviewStatus": "review_status",
        "NumberSubmitters": "number_submitters",
        "LastEvaluated": "last_evaluated",
    }
    missing_columns = sorted(set(columns) - set(clinvar.columns))
    if missing_columns:
        raise ValueError(f"ClinVar input is missing columns: {missing_columns}")
    variants = clinvar[list(columns)].rename(columns=columns).copy()
    if variants["clinvar_allele_id"].duplicated().any():
        raise ValueError("ClinVar contains duplicate allele IDs")
    if set(variants["gene_symbol"].dropna()) != {"PAH"}:
        raise ValueError("ClinVar source does not contain only the expected PAH records")
    if set(variants["assembly"].dropna()) != {"GRCh38"}:
        raise ValueError("ClinVar records do not consistently use GRCh38")
    if set(variants["chromosome"].astype(str)) != {"12"}:
        raise ValueError("PAH ClinVar records are not consistently on chromosome 12")
    if variants[["ref_allele_vcf", "alt_allele_vcf"]].isna().any().any():
        raise ValueError("ClinVar VCF reference/alternate alleles contain missing values")
    variants["start"] = pd.to_numeric(variants["start"], errors="raise").astype("int64")
    variants["stop"] = pd.to_numeric(variants["stop"], errors="raise").astype("int64")
    return variants.sort_values("clinvar_allele_id").reset_index(drop=True)


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def run(input_root: Path, cleaned_dir: Path, output_dir: Path) -> None:
    expression_path = cleaned_dir / EXPRESSION_FILE
    expression = pd.read_parquet(expression_path)
    crosswalk = pd.read_parquet(cleaned_dir / "pku_gene_crosswalk.parquet")
    gene_sets = pd.read_parquet(cleaned_dir / "pku_gene_sets_normalized.parquet")
    clinvar_source = pd.read_parquet(cleaned_dir / "pah_variants_clinvar.parquet")
    gtex_reference = pd.read_parquet(cleaned_dir / "rna_tissue_gtex_summary.parquet")
    consensus_reference = pd.read_parquet(
        cleaned_dir / "rna_tissue_consensus.parquet"
    )

    feature_columns = [column for column in expression if column.startswith("expr__")]
    measured_gene_ids = {column.removeprefix("expr__") for column in feature_columns}
    expected_gene_ids = set(crosswalk["ensembl_gene_id"])
    if measured_gene_ids - expected_gene_ids:
        raise ValueError("Expression features contain IDs absent from the gene crosswalk")
    missing_gene_ids = sorted(expected_gene_ids - measured_gene_ids)
    missing_genes = crosswalk.loc[
        crosswalk["ensembl_gene_id"].isin(missing_gene_ids),
        ["gene_symbol", "ensembl_gene_id"],
    ].to_dict(orient="records")
    if expression["SAMPID"].duplicated().any():
        raise ValueError("Complete-cohort expression contains duplicate SAMPID values")
    if set(expression["organ"]) != set(MODEL_ORGANS):
        raise ValueError("Expression table does not contain the approved three organs")

    sample_columns = [
        column
        for column in (
            "SAMPID",
            "SUBJID_derived",
            "SUBJID",
            "organ",
            "SMTSD",
            "SMTS",
            "SEX",
            "AGE",
            "DTHHRDY",
        )
        if column in expression.columns
    ]
    sample_index = expression[sample_columns].copy()
    expression_wide = expression[["SAMPID", *feature_columns]].copy()
    expression_wide[feature_columns] = expression_wide[feature_columns].apply(
        pd.to_numeric, errors="raise"
    )
    expression_long = expression_wide.melt(
        id_vars=["SAMPID"],
        value_vars=feature_columns,
        var_name="expression_feature",
        value_name="tpm",
    )
    expression_long["ensembl_gene_id"] = expression_long[
        "expression_feature"
    ].str.removeprefix("expr__")
    expression_long = expression_long.drop(columns="expression_feature").merge(
        crosswalk,
        on="ensembl_gene_id",
        how="left",
        validate="many_to_one",
    )
    if expression_long["gene_symbol"].isna().any():
        raise ValueError("Expression long table contains unmapped genes")
    expression_long = expression_long.merge(
        sample_index,
        on="SAMPID",
        how="left",
        validate="many_to_one",
    )
    expression_long = expression_long[
        [
            "SAMPID",
            "SUBJID_derived",
            "organ",
            "SMTSD",
            "ensembl_gene_id",
            "gene_symbol",
            "tpm",
        ]
    ]
    if expression_long.duplicated(["SAMPID", "ensembl_gene_id"]).any():
        raise ValueError("Expression long table has duplicate sample/gene pairs")

    graph_tables = build_gene_graph_tables(
        crosswalk, gene_sets, measured_gene_ids, MODEL_ORGANS
    )
    clinvar_variants = prepare_clinvar_variants(clinvar_source)
    gtex_panel = gtex_reference.loc[
        gtex_reference["ensembl_gene_id"].isin(expected_gene_ids)
    ].copy()
    consensus_panel = consensus_reference.loc[
        consensus_reference["ensembl_gene_id"].isin(expected_gene_ids)
    ].copy()
    if gtex_panel["ensembl_gene_id"].nunique() != len(expected_gene_ids):
        raise ValueError("GTEx tissue reference does not cover every curated gene")
    if consensus_panel["ensembl_gene_id"].nunique() != len(expected_gene_ids):
        raise ValueError("Consensus tissue reference does not cover every curated gene")

    output_dir.mkdir(parents=True, exist_ok=True)
    tables = {
        "gene_nodes.parquet": graph_tables["gene_nodes"],
        "organ_gene_nodes.parquet": graph_tables["organ_gene_nodes"],
        "pathway_nodes.parquet": graph_tables["pathway_nodes"],
        "organ_pathway_nodes.parquet": graph_tables["organ_pathway_nodes"],
        "curated_gene_set_memberships.parquet": graph_tables[
            "curated_gene_set_memberships"
        ],
        "intraorgan_gene_pathway_edges.parquet": graph_tables[
            "intraorgan_gene_pathway_edges"
        ],
        "interorgan_same_gene_edges.parquet": graph_tables[
            "interorgan_same_gene_edges"
        ],
        "gtex_complete_expression_wide.parquet": expression_wide,
        "gtex_complete_expression_long.parquet": expression_long,
        "gtex_complete_sample_index.parquet": sample_index,
        "pah_clinvar_variants.parquet": clinvar_variants,
        "tissue_reference_gtex_panel.parquet": gtex_panel,
        "tissue_reference_consensus_panel.parquet": consensus_panel,
    }
    for filename, frame in tables.items():
        frame.to_parquet(output_dir / filename, index=False)

    significance = (
        clinvar_variants["clinical_significance"]
        .value_counts(dropna=False)
        .rename_axis("clinical_significance")
        .reset_index(name="variant_count")
    )
    significance.to_csv(
        output_dir / "pah_clinvar_significance_counts.csv", index=False
    )

    selection_rows = [
        {
            "source": "GTEx v11 complete three-organ expression",
            "decision": "model input",
            "use": "Sample-level TPM for liver, brain, and broad GI; retain each tissue sample.",
            "join_or_key": "SAMPID; expression features map by stable Ensembl ID.",
            "limitation": "Healthy-reference data, not a PKU case/control cohort.",
        },
        {
            "source": "GTEx sample attributes and subject phenotypes",
            "decision": "metadata only",
            "use": "Sample/tissue labels and donor grouping; demographic fields are kept separate from expression.",
            "join_or_key": "SAMPID and parsed SUBJID.",
            "limitation": "Do not use donor IDs as model features; split all samples by donor.",
        },
        {
            "source": "Curated gene crosswalk and normalized gene sets",
            "decision": "graph prior",
            "use": "Stable gene nodes and gene-to-pathway membership edges.",
            "join_or_key": "Exact gene symbol crosswalk to Ensembl stable ID.",
            "limitation": "Membership is not evidence of direct physical interaction.",
        },
        {
            "source": "ClinVar PAH variants",
            "decision": "separate knowledge table",
            "use": "PAH variant interpretation using GRCh38 coordinates and VCF alleles.",
            "join_or_key": "ClinVar AlleleID; PAH maps to its stable Ensembl gene ID.",
            "limitation": "No GTEx donor genotypes; never join variants to donors.",
        },
        {
            "source": "GTEx and consensus tissue summaries",
            "decision": "reference only",
            "use": "Curated-panel tissue expression references for external comparison.",
            "join_or_key": "Stable Ensembl ID, while retaining each source's tissue labels.",
            "limitation": "Different summary datasets; not merged into sample-level v11 TPM.",
        },
        {
            "source": "KEGG raw pathway files",
            "decision": "do not join directly",
            "use": "Retain as provenance; use normalized curated gene-symbol memberships instead.",
            "join_or_key": "Raw files use hsa: Entrez identifiers.",
            "limitation": "No verified Entrez-to-Ensembl crosswalk is supplied.",
        },
        {
            "source": "Legacy brain/liver/skin cross-organ matrix",
            "decision": "exclude from selected model",
            "use": "Retain as a separate legacy reference only.",
            "join_or_key": "Synthetic sample IDs do not match canonical GTEx SAMPID.",
            "limitation": "Skin replaces gut and is not the selected complete-donor cohort.",
        },
        {
            "source": "GEO candidate studies",
            "decision": "study catalog only",
            "use": "Use to identify possible future PKU datasets.",
            "join_or_key": "GEO accession.",
            "limitation": "Candidate metadata only; no expression matrix or donor-level phenotype.",
        },
        {
            "source": "Kidney GTEx expression",
            "decision": "separate reference",
            "use": "Keep available for a future four-organ cohort.",
            "join_or_key": "SAMPID and Ensembl stable ID.",
            "limitation": "Excluded from the approved three-organ complete-donor model.",
        },
    ]
    source_selection = pd.DataFrame(selection_rows)
    source_selection.to_csv(output_dir / "source_selection.csv", index=False)

    input_files = [
        cleaned_dir / EXPRESSION_FILE,
        cleaned_dir / "pku_gene_crosswalk.parquet",
        cleaned_dir / "pku_gene_sets_normalized.parquet",
        cleaned_dir / "pah_variants_clinvar.parquet",
        cleaned_dir / "rna_tissue_gtex_summary.parquet",
        cleaned_dir / "rna_tissue_consensus.parquet",
    ]
    input_hashes = {
        str(path.relative_to(input_root)): sha256_file(path) for path in input_files
    }
    sample_counts = sample_index.groupby("organ")["SAMPID"].nunique().to_dict()
    missing_expression_values = int(expression_wide[feature_columns].isna().sum().sum())
    counts = {
        "sample_rows": len(expression_wide),
        "unique_donors": int(sample_index["SUBJID_derived"].nunique()),
        "unique_sample_gene_measurements": len(expression_long),
        "measured_genes": len(measured_gene_ids),
        "curated_genes": len(expected_gene_ids),
        "missing_gene_ids": missing_gene_ids,
        "missing_genes": missing_genes,
        "samples_by_organ": sample_counts,
        "gene_set_memberships": len(graph_tables["curated_gene_set_memberships"]),
        "intraorgan_gene_pathway_edges": len(
            graph_tables["intraorgan_gene_pathway_edges"]
        ),
        "interorgan_same_gene_edges": len(
            graph_tables["interorgan_same_gene_edges"]
        ),
        "clinvar_pah_variants": len(clinvar_variants),
        "gtex_tissue_reference_rows": len(gtex_panel),
        "consensus_tissue_reference_rows": len(consensus_panel),
        "missing_expression_cells": missing_expression_values,
        "sample_aggregation": "none; tissue-level samples preserved",
    }
    manifest = {
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "python": sys.version,
        "pandas": pd.__version__,
        "numpy": np.__version__,
        "model_organs": list(MODEL_ORGANS),
        "model_scope": "Three-organ complete-donor GTEx reference cohort.",
        "expression_unit": "TPM",
        "input_sha256": input_hashes,
        "counts": counts,
        "warnings": [
            "GTEx contains healthy-reference samples, not PKU patient cases.",
            "Curated gene(s) absent from GTEx v11: "
            + (
                ", ".join(
                    f"{gene['gene_symbol']} ({gene['ensembl_gene_id']})"
                    for gene in missing_genes
                )
                if missing_genes
                else "none"
            )
            + ".",
            "ClinVar variants are not donor genotypes.",
            "Donor IDs are grouping keys only; split train/test by donor.",
            "Gene-set membership is a pathway prior, not direct molecular interaction.",
        ],
        "output_files": sorted(
            [
                *tables,
                "model_input_report.md",
                "model_inputs_manifest.json",
                "pah_clinvar_significance_counts.csv",
                "source_selection.csv",
            ]
        ),
    }
    (output_dir / "model_inputs_manifest.json").write_text(
        json.dumps(manifest, indent=2), encoding="utf-8"
    )
    report_lines = [
        "# Curated PKU/GTEx model-input package",
        "",
        "Original sources and the broader cleaned outputs are retained unchanged. This folder contains a selected, reproducible model-input view.",
        "",
        "## Included model inputs",
        "",
        f"- {counts['sample_rows']} GTEx tissue samples from {counts['unique_donors']} donors across liver, brain, and broad GI.",
        f"- {counts['measured_genes']} measured expression features; {counts['curated_genes']} curated genes are catalogued.",
        f"- {counts['unique_sample_gene_measurements']} sample/gene TPM rows in the long table.",
        f"- {counts['gene_set_memberships']} curated gene/pathway memberships; expression-available intra-organ memberships are replicated per organ.",
        f"- {counts['interorgan_same_gene_edges']} same-gene links connect organ-specific gene nodes across the three organs.",
        "- Tissue-level samples are preserved; no donor-organ aggregation was performed.",
        "",
        "## Separate knowledge/reference sources",
        "",
        f"- ClinVar: {counts['clinvar_pah_variants']} PAH variants, retained separately with GRCh38 coordinates and VCF alleles. No donor genotype join is possible.",
        f"- GTEx tissue summary panel: {counts['gtex_tissue_reference_rows']} rows; consensus tissue panel: {counts['consensus_tissue_reference_rows']} rows. These remain independent of sample-level GTEx v11 TPM.",
        "- Kidney expression remains a separate reference and is not included in the approved three-organ cohort.",
        "",
        "## Exclusions and cautions",
        "",
        "- The legacy brain/liver/skin matrix is excluded from this model view: synthetic sample IDs are not canonical GTEx IDs and the tissue scope differs.",
        "- GEO candidates are study metadata only; no candidate expression matrix was supplied.",
        "- Raw KEGG tables use Entrez IDs without a verified mapping in the project; graph pathway links come from the normalized symbol-based gene sets.",
        "- Missing curated gene(s): "
        + (
            ", ".join(
                f"{gene['gene_symbol']} ({gene['ensembl_gene_id']})"
                for gene in missing_genes
            )
            if missing_genes
            else "none"
        )
        + ". Missing genes are not filled with zero.",
        "- GTEx is healthy-reference data. This package is not a supervised PKU disease dataset.",
        "- Split samples by donor, not by row, to prevent donor leakage.",
        "",
        "See `source_selection.csv` for source-by-source decisions and `model_inputs_manifest.json` for hashes and dimensions.",
    ]
    (output_dir / "model_input_report.md").write_text(
        "\n".join(report_lines) + "\n", encoding="utf-8"
    )
    print(
        f"Model-input package created: {output_dir}; "
        f"{counts['sample_rows']} samples, {counts['measured_genes']} genes, "
        f"{counts['unique_donors']} donors."
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input-root",
        type=Path,
        default=Path(__file__).resolve().parents[1],
        help="Project root containing processed/cleaned outputs.",
    )
    parser.add_argument(
        "--cleaned-dir",
        type=Path,
        default=None,
        help="Cleaned source directory (default: <input-root>/processed/cleaned).",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=None,
        help="Model-input folder (default: <input-root>/processed/model_ready).",
    )
    args = parser.parse_args()
    input_root = args.input_root.resolve()
    cleaned_dir = (
        args.cleaned_dir.resolve()
        if args.cleaned_dir
        else input_root / "processed" / "cleaned"
    )
    output_dir = (
        args.output_dir.resolve()
        if args.output_dir
        else input_root / "processed" / "model_ready"
    )
    run(input_root, cleaned_dir, output_dir)


if __name__ == "__main__":
    main()
