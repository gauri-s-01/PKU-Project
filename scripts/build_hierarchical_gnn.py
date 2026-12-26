#!/usr/bin/env python
"""Two-layer hierarchical graph neural network for the pediatric PKU stool cohort."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (
    accuracy_score,
    balanced_accuracy_score,
    f1_score,
    roc_auc_score,
)
from sklearn.model_selection import LeaveOneOut
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler


MODEL_ORGANS = ("liver", "brain", "gut", "kidney")
CORE_GENES = [
    "PAH", "GCH1", "PTS", "QDPR", "PCBD1", "SPR", "DHFR",
    "TAT", "HPD", "HGD", "FAH", "GSTZ1", "TH", "DDC", "DBH",
    "TPH1", "TPH2", "MAOA", "MAOB", "COMT", "SLC6A3", "SLC6A4",
]
PATHWAYS = (
    "Phe metabolism",
    "BH4 synthesis",
    "Tryptophan metabolism",
    "Serotonin/dopamine",
)


def row_normalize(adjacency: np.ndarray) -> np.ndarray:
    degree = adjacency.sum(axis=1)
    return adjacency / np.maximum(degree[:, None], 1e-12)


def two_layer_propagation(
    initial: np.ndarray,
    intra_adjacency: np.ndarray,
    inter_adjacency: np.ndarray,
    intra_steps: int = 2,
    inter_steps: int = 1,
) -> tuple[np.ndarray, np.ndarray]:
    """Run intra-organ message passing, then inter-organ same-gene message passing."""
    intra_norm = row_normalize(intra_adjacency)
    inter_norm = row_normalize(inter_adjacency)
    state = initial.copy()
    for _ in range(intra_steps):
        state = 0.15 * state + 0.85 * (intra_norm @ state)
    intra_state = state.copy()
    for _ in range(inter_steps):
        state = 0.20 * state + 0.80 * (inter_norm @ state)
    return intra_state, state


ORGAN_GENES = {
    "liver": {
        "PAH", "GCH1", "PTS", "QDPR", "PCBD1", "SPR", "DHFR",
        "TAT", "HPD", "HGD", "FAH", "GSTZ1",
    },
    "brain": {
        "TH", "DDC", "DBH", "TPH1", "TPH2", "MAOA", "MAOB",
        "COMT", "SLC6A3", "SLC6A4",
    },
    "gut": {
        "SLC7A5", "SLC3A2", "SLC7A8", "SLC16A10", "SLC43A2",
    },
    "kidney": {
        "TAT", "HPD", "HGD", "FAH", "GSTZ1", "SLC7A5",
        "SLC3A2", "SLC16A10", "SLC43A2",
    },
}
ORGAN_PATHWAYS = {
    "liver": ("Phe metabolism", "BH4 synthesis"),
    "brain": ("Tryptophan metabolism", "Serotonin/dopamine"),
    "gut": ("Phe metabolism", "Gut-bacteria Phe handling"),
    "kidney": ("Tyr catabolism", "Urinary metabolite clearance"),
}


def build_graph(genus_names: list[str]) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, int]]:
    nodes: list[dict[str, str]] = []
    for organ in MODEL_ORGANS:
        nodes.append({"node_id": f"organ::{organ}", "node_type": "organ", "name": organ})
    for organ in MODEL_ORGANS:
        for gene in ORGAN_GENES[organ]:
            nodes.append({
                "node_id": f"gene::{organ}::{gene}",
                "node_type": "gene",
                "name": gene,
                "organ": organ,
            })
        for pathway in ORGAN_PATHWAYS[organ]:
            nodes.append({
                "node_id": f"pathway::{organ}::{pathway}",
                "node_type": "pathway",
                "name": pathway,
                "organ": organ,
            })
    for genus in genus_names:
        nodes.append({
            "node_id": f"genus::{genus}",
            "node_type": "genus",
            "name": genus,
            "organ": "gut",
        })

    nodes_df = pd.DataFrame(nodes).drop_duplicates("node_id").reset_index(drop=True)
    node_index = {node_id: i for i, node_id in enumerate(nodes_df["node_id"])}
    edges: list[dict[str, str]] = []

    for organ in MODEL_ORGANS:
        organ_node = f"organ::{organ}"
        for gene in ORGAN_GENES[organ]:
            gene_node = f"gene::{organ}::{gene}"
            edges.append({
                "source": organ_node,
                "target": gene_node,
                "edge_type": "intraorgan",
                "layer": "1",
                "sign": "+",
            })

        for pathway in ORGAN_PATHWAYS[organ]:
            pathway_node = f"pathway::{organ}::{pathway}"
            edges.append({
                "source": organ_node,
                "target": pathway_node,
                "edge_type": "intraorgan",
                "layer": "1",
                "sign": "+",
            })
            for gene in ORGAN_GENES[organ]:
                edges.append({
                    "source": f"gene::{organ}::{gene}",
                    "target": pathway_node,
                    "edge_type": "intraorgan",
                    "layer": "1",
                    "sign": "+",
                })

    for gene in sorted(set.union(*(set(genes) for genes in ORGAN_GENES.values()))):
        present_organs = [
            organ for organ in MODEL_ORGANS
            if gene in ORGAN_GENES[organ]
        ]
        for i, source_organ in enumerate(present_organs):
            for target_organ in present_organs[i + 1:]:
                edges.append({
                    "source": f"gene::{source_organ}::{gene}",
                    "target": f"gene::{target_organ}::{gene}",
                    "edge_type": "interorgan",
                    "layer": "2",
                    "sign": "+" if gene != "PAH" else "-",
                })

    for genus in genus_names:
        edges.append({
            "source": "organ::gut",
            "target": f"genus::{genus}",
            "edge_type": "intraorgan",
            "layer": "1",
            "sign": "+",
        })

    edges_df = pd.DataFrame(edges).drop_duplicates(
        ["source", "target", "edge_type", "sign"]
    ).reset_index(drop=True)
    return nodes_df, edges_df, node_index


def adjacency_matrices(
    nodes_df: pd.DataFrame,
    edges_df: pd.DataFrame,
    node_index: dict[str, int],
) -> tuple[np.ndarray, np.ndarray]:
    n = len(nodes_df)
    intra = np.zeros((n, n), dtype=float)
    inter = np.zeros((n, n), dtype=float)
    for edge in edges_df.itertuples(index=False):
        i = node_index[edge.source]
        j = node_index[edge.target]
        weight = 1.0 if edge.sign == "+" else -1.0
        target = intra if edge.layer == "1" else inter
        target[i, j] = weight
        target[j, i] = weight
    return intra, inter


def prepare_sample_features(
    counts_path: Path,
    labels_path: Path,
    genus_names: list[str],
) -> tuple[pd.DataFrame, np.ndarray, list[str]]:
    counts = pd.read_csv(counts_path, index_col=0).select_dtypes("number")
    labels = pd.read_csv(labels_path).set_index("sample_accession")["group"]
    matched = counts.index.intersection(labels.index)
    counts = counts.loc[matched]
    labels = labels.loc[matched]

    relative = counts.div(counts.sum(axis=1).replace(0, np.nan), axis=0).fillna(0)
    available_genera = [g for g in genus_names if g in counts.columns]
    features = relative[available_genera].copy()
    features = np.log1p(features * 1000)
    y = np.where(labels == "PKU", 1, 0)
    return features, y, available_genera


def run_loocv(features: pd.DataFrame, y: np.ndarray) -> dict:
    loo = LeaveOneOut()
    probabilities = np.zeros(len(y), dtype=float)
    predictions = np.zeros(len(y), dtype=int)
    for train, test in loo.split(features, y):
        model = make_pipeline(
            StandardScaler(),
            LogisticRegression(class_weight="balanced", max_iter=2000, random_state=42),
        )
        model.fit(features.iloc[train], y[train])
        predictions[test[0]] = int(model.predict(features.iloc[test])[0])
        probabilities[test[0]] = float(model.predict_proba(features.iloc[test])[0, 1])
    metrics = {
        "model": "two-layer hierarchical graph-informed logistic regression",
        "validation": "leave-one-out cross-validation",
        "n_samples": int(len(y)),
        "n_pku": int(y.sum()),
        "n_control": int((1 - y).sum()),
        "accuracy": float(accuracy_score(y, predictions)),
        "balanced_accuracy": float(balanced_accuracy_score(y, predictions)),
        "f1": float(f1_score(y, predictions, zero_division=0)),
        "roc_auc": float(roc_auc_score(y, probabilities)),
    }

    rng = np.random.default_rng(42)
    permuted_auc = []
    for _ in range(200):
        shuffled_y = rng.permutation(y)
        permuted_probabilities = np.zeros(len(shuffled_y), dtype=float)
        loo = LeaveOneOut()
        for train, test in loo.split(features, shuffled_y):
            model = make_pipeline(
                StandardScaler(),
                LogisticRegression(class_weight="balanced", max_iter=2000, random_state=42),
            )
            model.fit(features.iloc[train], shuffled_y[train])
            permuted_probabilities[test[0]] = float(
                model.predict_proba(features.iloc[test])[0, 1]
            )
        if len(np.unique(shuffled_y)) == 2:
            permuted_auc.append(float(roc_auc_score(shuffled_y, permuted_probabilities)))

    observed_auc = metrics["roc_auc"]
    metrics["permutation_roc_auc_p_value"] = float(
        (1 + sum(value >= observed_auc for value in permuted_auc))
        / (1 + len(permuted_auc))
    )
    metrics["permutation_count"] = len(permuted_auc)
    metrics["clinical_status"] = "feasibility-only; insufficient independent PKU/control samples"
    metrics["generalization_warning"] = (
        "Perfect LOOCV accuracy at n=9 is not evidence of external classifier performance."
    )
    return metrics


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--counts", type=Path, default=Path("data/attached/PRJNA1161376_genus_abundance (Padiatric Cohort).csv"))
    parser.add_argument("--labels", type=Path, default=Path("data/attached/pediatric_labels.csv"))
    parser.add_argument("--genus-tests", type=Path, default=Path("processed/attached_tracks/gut_pediatric_genus_tests.csv"))
    parser.add_argument("--output-dir", type=Path, default=Path("processed/gnn"))
    args = parser.parse_args()

    output_dir = args.output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)

    genus_tests = pd.read_csv(args.genus_tests.resolve())
    genus_names = genus_tests.head(12)["genus"].astype(str).tolist()
    nodes_df, edges_df, node_index = build_graph(genus_names)
    intra, inter = adjacency_matrices(nodes_df, edges_df, node_index)

    features, y, available_genera = prepare_sample_features(
        args.counts.resolve(),
        args.labels.resolve(),
        genus_names,
    )
    n = len(nodes_df)
    sample_embeddings = []
    final_embeddings = []
    for _, row in features.iterrows():
        initial = np.zeros((n, 1), dtype=float)
        for genus in available_genera:
            node_id = f"genus::{genus}"
            if node_id in node_index:
                initial[node_index[node_id], 0] = row[genus]
        intra_state, final_state = two_layer_propagation(initial, intra, inter)
        sample_embeddings.append(intra_state[:, 0])
        final_embeddings.append(final_state[:, 0])

    graph_features = pd.DataFrame(
        final_embeddings,
        index=features.index,
        columns=[f"gnn__{node_id}" for node_id in nodes_df["node_id"]],
    )
    graph_features = graph_features.loc[:, graph_features.std(axis=0) > 1e-12]
    metrics = run_loocv(graph_features, y)

    sample_embedding_table = pd.DataFrame(
        final_embeddings,
        index=features.index,
        columns=[f"gnn__{node_id}" for node_id in nodes_df["node_id"]],
    )
    sample_embedding_table["group"] = np.where(y == 1, "PKU", "control")
    sample_embedding_table.to_csv(output_dir / "hierarchical_gnn_sample_embeddings.csv", index=False)

    nodes_df.to_csv(output_dir / "hierarchical_graph_nodes.csv", index=False)
    edges_df.to_csv(output_dir / "hierarchical_graph_edges.csv", index=False)
    metrics_path = output_dir / "hierarchical_gnn_metrics.json"
    metrics_path.write_text(json.dumps(metrics, indent=2), encoding="utf-8")
    pd.DataFrame([metrics]).to_csv(output_dir / "hierarchical_gnn_metrics.csv", index=False)

    ranking = nodes_df.copy()
    ranking["node_score"] = np.abs(np.mean(final_embeddings, axis=0))
    ranking = ranking.sort_values(["node_type", "node_score"], ascending=[True, False])
    ranking.to_csv(output_dir / "hierarchical_graph_node_ranking.csv", index=False)
    print(json.dumps(metrics, indent=2))


if __name__ == "__main__":
    main()
