#!/usr/bin/env python3
"""Reproduce every result and figure from the cached raw arrays.

Usage (from the run directory):
    python code/run_all.py

The first step parses the official xlsb attachments if results/cache is empty.
"""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PY = sys.executable


def run(script: str) -> None:
    print(f"\n=== {script} ===", flush=True)
    subprocess.run([PY, str(ROOT / "code" / script)], cwd=ROOT, check=True)


def main() -> None:
    cache = ROOT / "results" / "cache"
    cache.mkdir(parents=True, exist_ok=True)
    if not any(cache.glob("*.npz")):
        run("io_data.py")
    run("q1_spectra.py")
    run("q2_timeseries.py")
    run("q3_prediction.py")
    run("make_figures.py")
    print("\nAll results and figures reproduced.")


if __name__ == "__main__":
    main()
