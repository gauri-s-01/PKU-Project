#!/usr/bin/env python
"""Clean and audit the gut, urine, graph and exclusion-track datasets."""

from __future__ import annotations

import argparse
import hashlib
import json
import re
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from scipy.spatial.distance import pdist, squareform


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def fdr_bh(p_values: pd.Series) -> pd.Series:
    p = np.asarray(p_values, dtype=float)
    n = len(p)
    order = np.argsort(p)
    ranked = p[order]
    adjusted = np.minimum.accumulate((ranked * n / np.arange(1, n + 1))[::-1])[::-1]
    adjusted = np.minimum(adjusted, 1.0)
    result = np.empty(n)
    result[order] = adjusted
    return pd.Series(result, index=p_values.index)


def shannon(counts: pd.Series) -> float:
    values = counts[counts > 0].astype(float)
    if values.sum() <= 0:
        return np.nan
    proportions = values / values.sum()
    return float(-(proportions * np.log(proportions)).sum())


def pcoa(bray_curtis: np.ndarray) -> np.ndarray:
    n = len(bray_curtis)
    centered = np.eye(n) - np.ones((n, n)) / n
    inner = -0.5 * centered @ (bray_curtis ** 2) @ centered
    values, vectors = np.linalg.eigh(inner)
    order = np.argsort(values)[::-1][:2]
    positive = np.maximum(values[order], 0)
    return vectors[:, order] * np.sqrt(positive)


def permanova(distance: np.ndarray, labels: pd.Series, n_perm: int = 999) -> tuple[float, float]:
    labels = np.asarray(labels)
    n = len(labels)

    def statistic(group_labels: np.ndarray) -> float:
        groups = np.unique(group_labels)
        if len(groups) < 2:
            return np.nan
        sst = np.square(distance).sum() / n
        ssw = 0.0
        for group in groups:
            idx = np.where(group_labels == group)[0]
            if len(idx) < 2:
                continue
            sub = distance[np.ix_(idx, idx)]
            ssw += np.square(sub).sum() / len(idx)
        return ((sst - ssw) / (len(groups) - 1)) / (ssw / (n - len(groups)))

    observed = statistic(labels)
    rng = np.random.default_rng(42)
    permutations = [statistic(rng.permutation(labels)) for _ in range(n_perm)]
    finite = [value for value in permutations if np.isfinite(value)]
    p_value = (1 + sum(value >= observed for value in finite)) / (len(finite) + 1)
    return float(observed), float(p_value)


def parse_urine(raw_path: Path) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    raw = pd.read_csv(raw_path, index_col=0)
    factor_rows = [idx for idx in raw.index if str(idx).strip().lower().startswith("factor")]
    if not factor_rows:
        raise ValueError("Urine table has no Factors row")
    factor_row = factor_rows[0]
    factor = raw.loc[factor_row].astype(str)
    data = raw.drop(index=factor_row).apply(pd.to_numeric, errors="coerce")
    data = data[~data.index.duplicated()].dropna(how="all")

    records = []
    duplicate_keys = []
    for column in data.columns:
        match = re.match(r"^(?P<patient>.+)_V(?P<visit>1|4|6)(?:\.(?P<replicate>[0-9]+))?$", str(column))
        if not match:
            continue
        patient = match.group("patient")
        visit = f"V{match.group('visit')}"
        replicate = match.group("replicate")
        replicate_id = int(replicate) if replicate is not None else 0
        factor_text = str(factor[column])
        factor_lower = factor_text.lower()
        if "untreated" in factor_lower:
            arm = "Untreated"
        elif "treated" in factor_lower:
            arm = "Treated"
        else:
            arm = "Unknown"
        for metabolite, value in data[column].items():
            records.append({
                "patient_id": patient,
                "visit": visit,
                "raw_sample_column": str(column),
                "replicate_id": replicate_id,
                "arm": arm,
                "metabolite": str(metabolite),
                "scaled_intensity": float(value) if pd.notna(value) else np.nan,
                "source": "ST002297/SONIA 2",
                "disease_context": "alkaptonuria positive-control trial",
            })
    long = pd.DataFrame(records)
    key_counts = long.drop_duplicates(["patient_id", "visit", "replicate_id"])[
        ["patient_id", "visit", "replicate_id"]
    ].value_counts(["patient_id", "visit"])
    duplicate_keys = key_counts[key_counts > 1].index.tolist()

    keep = []
    for metabolite in long["metabolite"].unique():
        row = long[long["metabolite"] == metabolite]["scaled_intensity"].dropna()
        top_share = float(row.round(6).value_counts(normalize=True).iloc[0]) if len(row) else 1.0
        if top_share <= 0.50:
            keep.append(metabolite)
    long = long[long["metabolite"].isin(keep)].copy()

    baseline = long[long["visit"] == "V1"]
    arm_by_patient = baseline.drop_duplicates("patient_id").set_index("patient_id")["arm"]
    change_records = []
    for patient_id in long["patient_id"].unique():
        patient = long[long["patient_id"] == patient_id]
        arm = arm_by_patient.get(patient_id, "Unknown")
        for replicate_id in sorted(patient["replicate_id"].unique()):
            rep = patient[patient["replicate_id"] == replicate_id]
            for visit in ("V4", "V6"):
                for metabolite in keep:
                    base_rows = rep[(rep["visit"] == "V1") & (rep["metabolite"] == metabolite)]
                    visit_rows = rep[(rep["visit"] == visit) & (rep["metabolite"] == metabolite)]
                    if len(base_rows) and len(visit_rows):
                        base = float(base_rows["scaled_intensity"].iloc[0])
                        value = float(visit_rows["scaled_intensity"].iloc[0])
                        if np.isfinite(base) and np.isfinite(value):
                            change_records.append({
                                "patient_id": patient_id,
                                "replicate_id": replicate_id,
                                "visit": visit,
                                "arm": arm,
                                "metabolite": metabolite,
                                "change_from_v1_scaled": value - base,
                            })
    changes = pd.DataFrame(change_records)
    test_rows = []
    for visit in ("V4", "V6"):
        visit_changes = changes[changes["visit"] == visit]
        for metabolite in keep:
            subset = visit_changes[visit_changes["metabolite"] == metabolite]
            subset = (
                subset.groupby(["patient_id", "arm"], as_index=False)["change_from_v1_scaled"]
                .mean()
            )
            treated = subset.loc[subset["arm"] == "Treated", "change_from_v1_scaled"].dropna()
            untreated = subset.loc[subset["arm"] == "Untreated", "change_from_v1_scaled"].dropna()
            if len(treated) >= 3 and len(untreated) >= 3:
                test_rows.append({
                    "visit": visit,
                    "metabolite": metabolite,
                    "n_treated": len(treated),
                    "n_untreated": len(untreated),
                    "median_change_treated": float(treated.median()),
                    "median_change_untreated": float(untreated.median()),
                    "median_difference": float(treated.median() - untreated.median()),
                    "p_value": float(stats.mannwhitneyu(treated, untreated, alternative="two-sided").pvalue),
                })
    tests = pd.DataFrame(test_rows)
    if not tests.empty:
        tests["q_value"] = tests.groupby("visit", group_keys=False)["p_value"].apply(fdr_bh)

    metadata = {
        "disease_context": "alkaptonuria, not PKU",
        "n_patients": int(long["patient_id"].nunique()),
        "n_treated": int((arm_by_patient == "Treated").sum()),
        "n_untreated": int((arm_by_patient == "Untreated").sum()),
        "n_metabolites_before_filter": int(raw.shape[0] - 1),
        "n_metabolites_after_filter": int(len(keep)),
        "raw_duplicate_column_base_keys": duplicate_keys,
        "duplicate_column_definition": (
            "Columns ending in .1/.1.1 are preserved as separate replicate_id values "
            "(P63/P64/P65 and perhaps other late-sample suffixes); they are not silently renamed."
        ),
        "intensity_unit": "scaled intensity",
    }
    return long, tests, metadata


def process_pediatric_gut(counts_path: Path, labels_path: Path) -> tuple[pd.DataFrame, pd.DataFrame, dict, pd.DataFrame]:
    counts = pd.read_csv(counts_path, index_col=0).select_dtypes("number")
    n_genera_before_filter = int(counts.shape[1])
    labels = pd.read_csv(labels_path).set_index("sample_accession")["group"]
    matched = counts.index.intersection(labels.index)
    counts = counts.loc[matched]
    labels = labels.loc[matched]
    counts = counts.loc[:, (counts > 0).mean(axis=0) >= 0.20]
    relative = counts.div(counts.sum(axis=1).replace(0, np.nan), axis=0).fillna(0)
    diversity = counts.apply(shannon, axis=1)

    test_rows = []
    for genus in counts.columns:
        positive = counts[[genus]].astype(float)
        clr_value = np.log((positive[genus].to_numpy() + 0.5) / np.exp(np.mean(np.log(counts.to_numpy() + 0.5), axis=1)))
        case = pd.Series(clr_value, index=counts.index)[labels == "PKU"]
        control = pd.Series(clr_value, index=counts.index)[labels == "control"]
        test_rows.append({
            "genus": str(genus).strip("[] "),
            "median_clr_difference_pku_minus_control": float(case.median() - control.median()),
            "mean_relative_abundance": float(relative[genus].mean()),
            "p_value": float(stats.mannwhitneyu(case, control, alternative="two-sided").pvalue),
            "n_pku": len(case),
            "n_control": len(control),
        })
    genus_tests = pd.DataFrame(test_rows)
    genus_tests["q_value"] = fdr_bh(genus_tests["p_value"])
    genus_tests = genus_tests.sort_values("p_value").reset_index(drop=True)

    alpha_case = diversity[labels == "PKU"]
    alpha_control = diversity[labels == "control"]
    p_alpha = float(stats.mannwhitneyu(alpha_case, alpha_control, alternative="two-sided").pvalue)
    distance = squareform(pdist(relative.to_numpy(), "braycurtis"))
    f_stat, p_permanova = permanova(distance, labels)

    shannon_table = pd.DataFrame({
        "sample_accession": diversity.index,
        "group": labels.values,
        "shannon": diversity.values,
    })
    summary = {
        "study": "PRJNA1161376 pediatric 16S",
        "n_pku": int((labels == "PKU").sum()),
        "n_control": int((labels == "control").sum()),
        "n_genera_before_filter": n_genera_before_filter,
        "n_genera_after_20_percent_prevalence": int(counts.shape[1]),
        "shannon_p_value": p_alpha,
        "permanova_pseudo_f": f_stat,
        "permanova_p_value": p_permanova,
        "q_lt_0_1_count": int((genus_tests["q_value"] < 0.1).sum()),
        "interpretation": "Small-sample null; no significant result is not evidence of no difference.",
    }
    pcoa_table = pd.DataFrame(pcoa(distance), index=counts.index, columns=["PCoA1", "PCoA2"])
    pcoa_table["group"] = labels
    pcoa_table["sample_accession"] = pcoa_table.index
    return shannon_table, genus_tests, summary, pcoa_table


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input-dir", type=Path, default=Path("data/attached"))
    parser.add_argument("--output-dir", type=Path, default=Path("processed/attached_tracks"))
    args = parser.parse_args()

    input_dir = args.input_dir.resolve()
    output_dir = args.output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    audits = []

    urine_path = input_dir / "ST002297_AN003752_urine_metabolites.csv"
    urine_long, urine_tests, urine_meta = parse_urine(urine_path)
    urine_long.to_parquet(output_dir / "urine_alkaptonuria_long.parquet", index=False)
    urine_tests.to_csv(output_dir / "urine_treated_vs_untreated_tests.csv", index=False)
    audits.append({"dataset": "urine", "input": urine_path.name, "sha256": sha256(urine_path), **urine_meta})

    gut_counts = input_dir / "PRJNA1161376_genus_abundance (Padiatric Cohort).csv"
    gut_labels = input_dir / "pediatric_labels.csv"
    gut_diversity, gut_genus, gut_meta, gut_pcoa = process_pediatric_gut(gut_counts, gut_labels)
    gut_diversity.to_csv(output_dir / "gut_pediatric_diversity.csv", index=False)
    gut_genus.to_csv(output_dir / "gut_pediatric_genus_tests.csv", index=False)
    gut_pcoa.to_csv(output_dir / "gut_pediatric_pcoa.csv", index=False)
    audits.append({
        "dataset": "pediatric gut",
        "input": gut_counts.name,
        "sha256": sha256(gut_counts),
        "labels_sha256": sha256(gut_labels),
        **gut_meta,
    })

    adult = input_dir / "adult_16S_PRJEB43936_ena_metadata.csv"
    adult_df = pd.read_csv(adult)
    adult_summary = pd.DataFrame([{
        "dataset": "adult 16S PRJEB43936",
        "rows": len(adult_df),
        "unique_studies": adult_df["study_accession"].nunique(),
        "scientific_names": "; ".join(sorted(adult_df["scientific_name"].dropna().unique())),
        "status": "excluded: marine metagenome, no PKU labels",
        "sha256": sha256(adult),
    }])
    adult_summary.to_csv(output_dir / "excluded_adult_marine_audit.csv", index=False)
    audits.append(adult_summary.iloc[0].to_dict())

    rat = input_dir / "PRJNA816829_ena_metadata.csv"
    if rat.exists():
        rat_df = pd.read_csv(rat)
        rat_summary = pd.DataFrame([{
            "dataset": "rat PRJNA816829",
            "rows": len(rat_df),
            "scientific_names": "; ".join(sorted(rat_df["scientific_name"].dropna().unique())),
            "status": "excluded: rat gut metagenome, no validated PKU phenotype",
            "sha256": sha256(rat),
        }])
        rat_summary.to_csv(output_dir / "excluded_rat_audit.csv", index=False)
        audits.append(rat_summary.iloc[0].to_dict())

    audit = pd.DataFrame(audits)
    audit.to_csv(output_dir / "attached_track_audit.csv", index=False)
    manifest = {
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "input_dir": str(input_dir),
        "output_dir": str(output_dir),
        "files": sorted(str(path.name) for path in output_dir.iterdir() if path.is_file()),
        "urine": urine_meta,
        "pediatric_gut": gut_meta,
    }
    (output_dir / "attached_track_manifest.json").write_text(
        json.dumps(manifest, indent=2), encoding="utf-8"
    )
    print(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    main()
