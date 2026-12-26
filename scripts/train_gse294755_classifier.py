#!/usr/bin/env python
"""Nested leave-one-out classifiers for GSE294755 expression data."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd


def mcfadden_r2(y_true: np.ndarray, probability: np.ndarray) -> float:
    eps = np.finfo(float).eps
    probability = np.clip(probability, eps, 1 - eps)
    y_true = y_true.astype(float)
    log_likelihood = np.sum(y_true * np.log(probability) + (1 - y_true) * np.log(1 - probability))
    null_probability = np.clip(y_true.mean(), eps, 1 - eps)
    null_log_likelihood = np.sum(
        y_true * np.log(null_probability)
        + (1 - y_true) * np.log(1 - null_probability)
    )
    if null_log_likelihood == 0:
        return 0.0
    return float(1 - log_likelihood / null_log_likelihood)


def roc_auc(y_true: np.ndarray, probability: np.ndarray) -> float:
    order = np.argsort(probability)
    ranks = np.empty(len(y_true), dtype=float)
    ranks[order] = np.arange(1, len(y_true) + 1)
    positives = y_true == 1
    n_positive = positives.sum()
    n_negative = (~positives).sum()
    if n_positive == 0 or n_negative == 0:
        return 0.0
    return float(
        (ranks[positives].sum() - n_positive * (n_positive + 1) / 2)
        / (n_positive * n_negative)
    )


def run_task(
    expression: pd.DataFrame,
    labels: pd.DataFrame,
    task: str,
    label_column: str,
    feature_count: int,
    permutations: int,
) -> dict:
    label_map = {"carrier": 1, "noncarrier": 0} if task == "carrier" else {
        "high_Phe": 1,
        "low_Phe": 0,
    }
    label = labels.set_index("gsm")[label_column].map(label_map)
    sample_columns = [column for column in expression.columns if column.startswith("expr__GSM")]
    X = expression[sample_columns].T.copy()
    X.index = [column.removeprefix("expr__") for column in X.index]
    X = X.loc[label.index]
    values = X.to_numpy(dtype=float)
    nan_mask = ~np.isfinite(values)
    if nan_mask.any():
        column_medians = np.nanmedian(np.where(nan_mask, np.nan, values), axis=0)
        column_medians = np.where(np.isfinite(column_medians), column_medians, 0)
        values[nan_mask] = np.take(column_medians, np.where(nan_mask)[1])
    else:
        column_medians = None
    feature_pool = min(500, values.shape[1])
    variances = values.var(axis=0)
    selected_pool = np.argsort(variances)[-feature_pool:]
    X = pd.DataFrame(values[:, selected_pool], index=X.index, columns=[
        f"probe_{i}" for i in selected_pool
    ])
    y = label.to_numpy(dtype=int)

    predictions = np.zeros(len(y), dtype=int)
    probability = np.zeros(len(y), dtype=float)
    selected_features = []
    values = X.to_numpy(dtype=float)

    for test_index in range(len(y)):
        train_index = np.arange(len(y)) != test_index
        train_x = values[train_index]
        train_y = y[train_index]
        mean = train_x.mean(axis=0)
        std = train_x.std(axis=0)
        std = np.where(std > 1e-12, std, 1.0)
        train_z = (train_x - mean) / std
        test_z = (values[test_index] - mean) / std

        class0 = train_z[train_y == 0]
        class1 = train_z[train_y == 1]
        if len(class0) == 0 or len(class1) == 0:
            continue
        score = np.abs(class1.mean(axis=0) - class0.mean(axis=0))
        selected = np.argsort(score)[-min(feature_count, len(score)):]
        selected_features.append(set(X.columns[selected].tolist()))
        centroid0 = class0[:, selected].mean(axis=0)
        centroid1 = class1[:, selected].mean(axis=0)
        test_selected = test_z[selected]
        distance0 = np.sum((test_selected - centroid0) ** 2)
        distance1 = np.sum((test_selected - centroid1) ** 2)
        difference = distance0 - distance1
        probability[test_index] = float(1 / (1 + np.exp(-difference)))
        predictions[test_index] = int(probability[test_index] >= 0.5)

    common_features = sorted(set.intersection(*selected_features))
    metrics = {
        "task": task,
        "validation": "leave-one-out cross-validation",
        "n_samples": int(len(y)),
        "positive_class": int(y.sum()),
        "negative_class": int((1 - y).sum()),
        "accuracy": float(np.mean(predictions == y)),
        "balanced_accuracy": float(
            0.5 * (
                np.mean(predictions[y == 0] == y[y == 0])
                + np.mean(predictions[y == 1] == y[y == 1])
            )
        ),
        "f1": float(
            2 * np.sum((predictions == 1) & (y == 1))
            / max(
                1,
                2 * np.sum((predictions == 1) & (y == 1))
                + np.sum((predictions == 1) & (y == 0))
                + np.sum((predictions == 0) & (y == 1)),
            )
        ),
        "roc_auc": roc_auc(y, probability),
        "mcfadden_pseudo_r2": mcfadden_r2(y, probability),
        "common_selected_features_across_folds": len(common_features),
        "feature_selection_per_fold": feature_count,
    }

    metrics["permutation_roc_auc_p_value"] = None
    metrics["permutation_count"] = 0
    return metrics


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--expression",
        type=Path,
        default=Path("processed/external/gse294755_expression.parquet"),
    )
    parser.add_argument(
        "--labels",
        type=Path,
        default=Path("processed/external/gse294755_sample_labels.csv"),
    )
    parser.add_argument("--output-dir", type=Path, default=Path("processed/external"))
    parser.add_argument("--feature-count", type=int, default=50)
    parser.add_argument("--permutations", type=int, default=50)
    args = parser.parse_args()

    expression = pd.read_parquet(args.expression.resolve())
    labels = pd.read_csv(args.labels.resolve())
    output_dir = args.output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)

    tasks = [
        run_task(expression, labels, "carrier", "slc7a5_group", args.feature_count, args.permutations),
        run_task(expression, labels, "phe_level", "phe_condition", args.feature_count, args.permutations),
    ]
    metrics = pd.DataFrame(tasks)
    metrics.to_csv(output_dir / "gse294755_loocv_metrics.csv", index=False)
    (output_dir / "gse294755_loocv_metrics.json").write_text(
        json.dumps(tasks, indent=2), encoding="utf-8"
    )
    print(json.dumps(tasks, indent=2))


if __name__ == "__main__":
    main()
