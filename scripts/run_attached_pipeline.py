#!/usr/bin/env python
"""Run all attached-track preprocessing and graph-pipeline stages."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def run(script: str, *args: str) -> None:
    command = [sys.executable, str(ROOT / "scripts" / script), *args]
    print("+", " ".join(command), flush=True)
    subprocess.run(command, cwd=ROOT, check=True)


if __name__ == "__main__":
    run("preprocess_attached_tracks.py")
    run("build_hierarchical_gnn.py")
