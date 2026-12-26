#!/usr/bin/env python
"""Generate clearly labeled virtual PKU patient profiles for dashboard exploration."""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--n", type=int, default=30)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--output-dir", type=Path, default=Path("processed/external"))
    args = parser.parse_args()

    rng = np.random.default_rng(args.seed)
    n = args.n
    phenotype = rng.choice(
        ["classical PKU", "moderate PKU", "mild PKU", "mild HPA"],
        size=n,
        p=[0.45, 0.15, 0.15, 0.25],
    )
    base_phe = {
        "classical PKU": (1200, 500),
        "moderate PKU": (1050, 150),
        "mild PKU": (700, 150),
        "mild HPA": (400, 100),
    }
    phe = np.array([
        max(120, rng.normal(*base_phe[value]))
        for value in phenotype
    ])
    tyr = np.clip(rng.normal(55, 12, n), 20, 120)
    bh4_responsive = np.where(
        (phenotype == "mild HPA") | (phe < 900),
        rng.binomial(1, 0.65, n),
        rng.binomial(1, 0.15, n),
    )
    diet_adherence = np.clip(rng.normal(0.72, 0.18, n), 0.20, 1.0)
    age = np.clip(rng.integers(4, 35, n), 4, 34)
    pah_residual = np.clip(rng.beta(1.8, 3.5, n), 0.02, 0.95)

    frame = pd.DataFrame({
        "patient_id": [f"Virtual-PKU-{index + 1:03d}" for index in range(n)],
        "data_origin": "synthetic virtual",
        "age": age,
        "phenotype": phenotype,
        "phe_umol_l": phe.round(1),
        "tyr_umol_l": tyr.round(1),
        "phe_tyr_ratio": (phe / tyr).round(2),
        "diet_adherence": diet_adherence.round(3),
        "bh4_responsive": bh4_responsive,
        "pah_residual_activity": pah_residual.round(3),
        "metabolic_control": np.where(phe < 360, "good", np.where(phe < 600, "moderate", "poor")),
        "slc7a5_carrier": rng.binomial(1, 0.22, n),
    })

    output_dir = args.output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    frame.to_csv(output_dir / "virtual_pku_patients.csv", index=False)
    print(frame.to_string(index=False))


if __name__ == "__main__":
    main()
