"""Shared data utilities for the 2026 APMCM Problem B solution.

Only standard scientific Python packages are used.  All paths are relative to
the run directory (the parent of ``code/``).
"""
from __future__ import annotations

import json
import os
from pathlib import Path
from typing import Iterable

import numpy as np
from scipy.ndimage import median_filter
from scipy.signal import savgol_filter

ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT / "results" / "cache"
CLEAN = ROOT / "results" / "clean"
Q2DIR = ROOT / "results" / "q2"
Q3DIR = ROOT / "results" / "q3"
FIG = ROOT / "figures"

DT = 0.5  # s

# The ten official heats, in attachment order.
HEATS = [
    "6B03205", "6B03206", "6B03270", "6B03271", "6C02057",
    "6C02058", "6C02059", "6C02060", "6C02107", "6C02108",
]
# Attachment 1 has all-zero CO2/CO columns.
UNLABELED = {"6B03205"}


def ensure_dirs() -> None:
    for d in (CLEAN, Q2DIR, Q3DIR, FIG, ROOT / "results" / "tables"):
        d.mkdir(parents=True, exist_ok=True)


def load_heat(name: str) -> dict:
    """Load one cached heat (raw arrays, float32 where appropriate)."""
    d = np.load(CACHE / f"{name}.npz", allow_pickle=False)
    return {k: d[k] for k in d.files}


def save_json(path: Path, obj) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(obj, fh, indent=2, ensure_ascii=False, default=float)


def hampel(x: np.ndarray, window: int = 9, kappa: float = 4.0) -> np.ndarray:
    """Boolean mask of Hampel outliers along the last axis."""
    x = np.asarray(x, dtype=float)
    med = median_filter(x, size=window, mode="nearest")
    mad = 1.4826 * np.median(np.abs(x - med)) + 1e-12
    return np.abs(x - med) > kappa * mad


def repair_1d(x: np.ndarray, bad: np.ndarray) -> np.ndarray:
    """Replace bad samples by linear interpolation, preserving edges."""
    x = np.asarray(x, dtype=float).copy()
    good = ~bad
    if good.sum() < 2:
        return x
    idx = np.arange(len(x))
    x[bad] = np.interp(idx[bad], idx[good], x[good])
    return x


def sg(x: np.ndarray, window: int = 11, poly: int = 3, deriv: int = 0,
       delta: float = DT) -> np.ndarray:
    if len(x) < window:
        return np.asarray(x, dtype=float).copy()
    return savgol_filter(x, window, poly, deriv=deriv, delta=delta, mode="interp")


def clean_series(x: np.ndarray, window: int = 9, kappa: float = 4.0,
                 sg_win: int = 11, sg_poly: int = 3) -> np.ndarray:
    """Robust cleaning for a non-negative flue-gas signal (no differentiation)."""
    x = np.asarray(x, dtype=float).copy()
    x = np.clip(x, 0.0, None)
    bad = hampel(x, window, kappa)
    x = repair_1d(x, bad)
    return np.clip(sg(x, sg_win, sg_poly), 0.0, None)


def pava_flow(cum: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Monotone (isotonic) reconstruction of cumulative oxygen and its flow.

    Returns (V_iso, q) with q in m^3/s, non-negative.
    """
    from sklearn.isotonic import IsotonicRegression

    cum = np.asarray(cum, dtype=float)
    idx = np.arange(len(cum), dtype=float)
    iso = IsotonicRegression(increasing=True, out_of_bounds="clip").fit_transform(idx, cum)
    q = sg(iso, 31, 2, deriv=1, delta=DT)
    return iso, np.clip(q, 0.0, None)


def relative_time(n: int) -> np.ndarray:
    return np.arange(n) * DT


def heat_descriptor(name: str) -> dict:
    """Label-free heat-level descriptors used by the similarity ensemble."""
    d = load_heat(name)
    cum = d["cum"].astype(float)
    iso, q = pava_flow(cum)
    active = q > 0.2 * np.percentile(q, 99)
    return {
        "name": name,
        "n": int(len(cum)),
        "duration_s": float((len(cum) - 1) * DT),
        "total_oxygen": float(iso[-1] - iso[0]),
        "mean_flow": float(q[active].mean()) if active.any() else 0.0,
        "max_flow": float(q.max()),
        "flow_cv": float(q.std() / (q.mean() + 1e-9)),
        "series": name[:3],
    }
