#!/usr/bin/env python
"""Rank interventions from a transparent synthetic rule model."""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd


def score_row(row: pd.Series) -> pd.DataFrame:
    rows = []

    protein_score = 30 + 25 * row["diet_adherence"] + 25 * (row["phe_umol_l"] > 360)
    if row["metabolic_control"] == "poor":
        protein_score += 15
    rows.append(("Phe-free protein substitute", protein_score, "diet", "PAH/phenylalanine exposure"))

    sapro_score = 5
    if row["bh4_responsive"] == 1:
        sapro_score = 80 + 10 * (row["phe_umol_l"] > 600)
    rows.append(("Sapropterin", sapro_score, "pharmacotherapy", "PAH cofactor/BH4"))

    peg_score = 20
    if row["age"] >= 18:
        peg_score += 35
    if row["phe_umol_l"] > 600:
        peg_score += 30
    rows.append(("Pegvaliase", peg_score, "pharmacotherapy", "circulating phenylalanine"))

    lnaa_score = 35 + 30 * (row["phe_umol_l"] > 600)
    if row["slc7a5_carrier"] == 1:
        lnaa_score += 15
    rows.append(("Large neutral amino acids", lnaa_score, "nutrient therapy", "LAT1/SLC7A5-SLC3A2"))

    synb_score = 25 + 35 * (row["phe_umol_l"] > 600)
    rows.append(("Engineered E. coli Nissle", synb_score, "live biotherapeutic", "gut phenylalanine degradation"))

    rows.append((
        "Glycomacropeptide medical food",
        30 + 20 * row["diet_adherence"],
        "medical diet",
        "low-Phe protein source",
    ))
    result = pd.DataFrame(rows, columns=["intervention", "score", "type", "target"])
    result["score"] = result["score"].clip(0, 100)
    result["patient_id"] = row["patient_id"]
    result["data_origin"] = row["data_origin"]
    result["recommendation_level"] = pd.cut(
        result["score"],
        bins=[-1, 39, 69, 84, 101],
        labels=["low", "exploratory", "consider-with-specialist", "high-evidence-needed"],
    )
    return result


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--input",
        type=Path,
        default=Path("processed/external/virtual_pku_patients.csv"),
    )
    parser.add_argument("--output-dir", type=Path, default=Path("processed/external"))
    args = parser.parse_args()
    patients = pd.read_csv(args.input.resolve())
    frames = [score_row(row) for _, row in patients.iterrows()]
    ranking = pd.concat(frames, ignore_index=True)
    output_dir = args.output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    ranking.to_csv(output_dir / "virtual_intervention_rankings.csv", index=False)
    print(ranking.head(12).to_string(index=False))


if __name__ == "__main__":
    main()
