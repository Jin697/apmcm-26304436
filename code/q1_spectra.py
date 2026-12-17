"""Q1: robust outlier removal and continuous reconstruction of flame spectra.

Pipeline
--------
1. Saturation mask (uint16 ceiling 65535).
2. Temporal isolated-spike filter (large deviation, isolated in time).
3. Wavelength-domain isolated-spike filter (isolated in wavelength).
4. Cubic interpolation repair, then a 7x5 median pre-filter and separable
   Savitzky--Golay denoising. The median pre-filter removes residual hot pixels
   and single-frame glitches that would otherwise make the cubic polynomial
   undershoot at sharp emission lines; without it the SG filter produces large
   negative excursions that are clipped to zero and create spurious walls in the
   continuous surface.
5. Validation: synthetic clean grid (precision/recall/F1), injection recall on
   real spectra, and repeated blocked hold-out reconstruction against a linear
   baseline (20 independent block placements; medians and IQRs are reported).
6. Save cleaned spectra for Q3 and statistics for the paper.

Run directly:  python code/q1_spectra.py
"""
from __future__ import annotations

import csv
import json
import time

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.ndimage import median_filter
from scipy.signal import savgol_filter

from common import CLEAN, HEATS, ROOT, ensure_dirs, load_heat, save_json

SAT = 65534.0


def detect_outliers(X: np.ndarray, kappa_t: float = 10.0, win_t: int = 9,
                    kappa_l: float = 8.0, win_l: int = 5,
                    rel_t: float = 0.5) -> dict:
    """Return component masks and their union (Section 4.2 of model_plan.md)."""
    X = np.asarray(X, dtype=np.float32)
    sat = X >= SAT
    Xf = np.where(sat, 0.0, X)

    # ---- temporal isolated spikes ----
    med_t = median_filter(Xf, size=(win_t, 1), mode="nearest")
    dev_t = np.abs(X - med_t)
    mad_t = np.median(dev_t, axis=0, keepdims=True) * 1.4826 + 1e-6
    up = np.roll(dev_t, 1, axis=0)
    dn = np.roll(dev_t, -1, axis=0)
    out_t = ((dev_t > kappa_t * mad_t) & (dev_t > rel_t * med_t)
             & (up < 0.5 * dev_t) & (dn < 0.5 * dev_t))
    out_t[0, :] = False
    out_t[-1, :] = False
    out_t |= sat

    # ---- wavelength isolated spikes ----
    med_l = median_filter(Xf, size=(1, win_l), mode="nearest")
    dev_l = np.abs(X - med_l)
    mad_l = np.median(dev_l, axis=1, keepdims=True) * 1.4826 + 1e-6
    left = np.roll(dev_l, 1, axis=1)
    right = np.roll(dev_l, -1, axis=1)
    out_l = ((dev_l > kappa_l * mad_l) & (left < 0.5 * dev_l)
             & (right < 0.5 * dev_l))
    out_l[:, 0] = False
    out_l[:, -1] = False
    out_l |= sat

    return {"sat": sat, "time": out_t, "wavelength": out_l,
            "union": out_t | out_l}


def repair_spectra(X: np.ndarray, mask: np.ndarray) -> np.ndarray:
    """Repair masked samples by cubic interpolation along time."""
    Y = np.array(X, dtype=np.float32, copy=True)
    N, P = Y.shape
    idx = np.arange(N)
    for j in range(P):
        bad = mask[:, j]
        if not bad.any():
            continue
        good = ~bad
        if good.sum() < 4:
            Y[bad, j] = Y[good, j].mean() if good.any() else 0.0
            continue
        cs = CubicSpline(idx[good], Y[good, j], extrapolate=True)
        Y[bad, j] = cs(idx[bad])
    return Y


def denoise_spectra(X: np.ndarray, win_t: int = 9, win_l: int = 9,
                    poly: int = 3, med_t: int = 7,
                    med_l: int = 5) -> np.ndarray:
    """Robust denoising: median pre-filter followed by separable SG.

    The 7 (time) x 5 (wavelength) median pre-filter removes residual isolated
    hot pixels and short frame-level dropouts.  It is essential for numerical
    stability: the cubic SG polynomial fitted to a sharp line after spike repair
    can undershoot by thousands of counts; clipping that undershoot at zero
    produces thin zero walls in the reconstructed surface.  A median pre-filter
    bounds this overshoot while preserving ridges that are wider than the
    wavelength window.
    """
    Y = np.asarray(X, dtype=np.float32)
    if Y.shape[0] >= med_t and Y.shape[1] >= med_l:
        Y = median_filter(Y, size=(med_t, med_l), mode="nearest")
    if Y.shape[0] >= win_t:
        Y = savgol_filter(Y, win_t, poly, axis=0, mode="interp")
    if Y.shape[1] >= win_l:
        Y = savgol_filter(Y, win_l, poly, axis=1, mode="interp")
    Y = np.clip(Y, 0.0, None)
    # Residual numerical zeros (raw intensities are all above ~90 counts) would
    # otherwise create thin walls in the 3-D surface.  Replace values below one
    # count by the local 7x7 median; this affects <0.05% of samples.
    low = Y < 1.0
    if low.any():
        med = median_filter(Y, size=(7, 7), mode="nearest")
        Y = np.where(low, med, Y)
    return Y.astype(np.float32)


def synthetic_clean_validation(rng: np.random.Generator,
                               N: int = 400, P: int = 512,
                               n_spike: int = 1000) -> dict:
    """Detector validation on a synthetic grid with known ground truth."""
    t = np.linspace(0, 4 * np.pi, N)[:, None]
    lam = np.linspace(0, 6 * np.pi, P)[None, :]
    base = (800 + 300 * np.sin(t) * np.cos(lam / 3) + 200 * np.sin(lam / 5)
            + 500 * np.exp(-((t - 6) / 2) ** 2))
    j = np.arange(P)
    for c in (100, 250, 400):
        base += 400 * np.exp(-((j - c) / 2.0) ** 2)[None, :] * np.linspace(0.2, 1, N)[:, None]
    X = np.clip(base * (1 + 0.03 * rng.standard_normal((N, P))), 1, None)
    rr = rng.integers(2, N - 2, n_spike)
    cc = rng.integers(2, P - 2, n_spike)
    amp = rng.choice([0.5, 1.0], n_spike)
    X[rr, cc] *= 1 + amp
    m = detect_outliers(X)["union"]
    hit = m[rr, cc]
    rec = float(hit.mean())
    prec = float(hit.sum() / max(m.sum(), 1))
    f1 = float(2 * prec * rec / max(prec + rec, 1e-9))
    return {"n": int(N * P), "n_injected": int(n_spike), "recall": rec,
            "precision": prec, "f1": f1,
            "flagged_fraction": float(m.mean())}


def injection_validation(X: np.ndarray, mask: np.ndarray,
                         rng: np.random.Generator, n_spike: int = 1500) -> dict:
    """Inject spikes into repaired real spectra and report detection recall."""
    Xclean = repair_spectra(X, mask)
    N, P = Xclean.shape
    rr = rng.integers(2, N - 2, n_spike)
    cc = rng.integers(2, P - 2, n_spike)
    out = {}
    for amp in (0.5, 1.0):
        base = Xclean.copy()
        base[rr, cc] *= 1 + amp
        det = detect_outliers(base)["union"]
        out[f"recall_amp{int(amp*100)}"] = float(det[rr, cc].mean())
        out[f"flagged_amp{int(amp*100)}"] = float(det.mean())
    return out


def _single_holdout(Z: np.ndarray, seed: int,
                    n_blocks: int = 8, block: int = 6) -> dict:
    """One blocked hold-out reconstruction (cubic vs linear)."""
    N, P = Z.shape
    rng = np.random.default_rng(seed)
    t_idx = np.arange(N)
    gap = np.zeros(N, dtype=bool)
    starts = rng.choice(np.arange(5, N - block - 5), n_blocks, replace=False)
    for s in starts:
        gap[s:s + block] = True
    se_c, se_l, vals, r2_cols = [], [], [], []
    for j in range(0, P, 3):
        y = Z[:, j]
        good = ~gap
        cs = CubicSpline(t_idx[good], y[good], extrapolate=False)
        ec = (cs(t_idx[gap]) - y[gap]) ** 2
        el = (np.interp(t_idx[gap], t_idx[good], y[good]) - y[gap]) ** 2
        se_c.append(ec)
        se_l.append(el)
        vals.append(y[gap])
        ss = np.sum((y[gap] - y[gap].mean()) ** 2) + 1e-12
        r2_cols.append(1 - ec.sum() / ss)
    se_c = np.concatenate(se_c)
    se_l = np.concatenate(se_l)
    vals = np.concatenate(vals)
    rmse_c = float(np.sqrt(np.mean(se_c)))
    rmse_l = float(np.sqrt(np.mean(se_l)))
    denom = float(np.std(vals) + 1e-9)
    ss_tot = float(np.sum((vals - vals.mean()) ** 2) + 1e-12)
    return {"rmse_cubic": rmse_c, "rmse_linear": rmse_l,
            "nrmse_cubic_pct": 100 * rmse_c / denom,
            "r2_cubic": float(1 - se_c.sum() / ss_tot),
            "r2_linear": float(1 - se_l.sum() / ss_tot),
            "r2_temporal_median": float(np.median(r2_cols)),
            "improvement_pct": float(100 * (rmse_l - rmse_c) / (rmse_l + 1e-12)),
            "n_holdout": int(len(se_c))}


def holdout_validation(Z: np.ndarray, rng: np.random.Generator | None = None,
                       n_draws: int = 20, n_blocks: int = 8,
                       block: int = 6) -> dict:
    """Repeated blocked hold-out reconstruction.

    A single random placement of the eight blocks can be dominated by one
    unlucky block on a steep transition; the published single-draw temporal
    score even became negative for one heat.  We therefore repeat the draw
    ``n_draws`` times with fixed seeds and report medians and interquartile
    ranges.  This is the same estimator, just with a stable summary.
    """
    runs = [_single_holdout(Z, 20261126 + d, n_blocks, block)
            for d in range(n_draws)]
    keys = ["rmse_cubic", "rmse_linear", "nrmse_cubic_pct", "r2_cubic",
            "r2_linear", "r2_temporal_median", "improvement_pct"]
    out = {}
    for k in keys:
        vals = np.asarray([r[k] for r in runs], dtype=float)
        out[k] = float(np.median(vals))
        out[k + "_q25"] = float(np.percentile(vals, 25))
        out[k + "_q75"] = float(np.percentile(vals, 75))
    out["n_holdout"] = int(runs[0]["n_holdout"])
    out["n_draws"] = int(n_draws)
    return out


def process_heat(name: str, rng: np.random.Generator) -> dict:
    t0 = time.time()
    d = load_heat(name)
    X = d["X"].astype(np.float32)
    wl = d["wl"].astype(np.float32)
    masks = detect_outliers(X)
    Xr = repair_spectra(X, masks["union"])
    Z = denoise_spectra(Xr)
    np.savez_compressed(CLEAN / f"{name}_spectra.npz", X=Z, wl=wl,
                        mask=masks["union"], sat=masks["sat"])
    inj = injection_validation(X, masks["union"], rng)
    hold = holdout_validation(Z, rng)
    N, P = X.shape
    return {
        "name": name, "n": int(N), "n_wavelengths": int(P),
        "sat_fraction": float(masks["sat"].mean()),
        "time_outlier_fraction": float((masks["time"] & ~masks["sat"]).mean()),
        "wavelength_outlier_fraction": float((masks["wavelength"] & ~masks["sat"]).mean()),
        "total_outlier_fraction": float(masks["union"].mean()),
        "reconstruction_rmse": hold["rmse_cubic"],
        "nrmse_pct": hold["nrmse_cubic_pct"],
        "r2_cubic": hold["r2_cubic"],
        "r2_linear": hold["r2_linear"],
        "r2_temporal_median": hold["r2_temporal_median"],
        "linear_baseline_rmse": hold["rmse_linear"],
        "rmse_improvement_pct": hold["improvement_pct"],
        "holdout_draws": hold["n_draws"],
        "r2_cubic_iqr": [hold["r2_cubic_q25"], hold["r2_cubic_q75"]],
        "r2_temporal_iqr": [hold["r2_temporal_median_q25"],
                            hold["r2_temporal_median_q75"]],
        "rmse_improvement_iqr": [hold["improvement_pct_q25"],
                                 hold["improvement_pct_q75"]],
        "injection": inj,
        "runtime_s": time.time() - t0,
    }



def sensitivity_scan(rng: np.random.Generator) -> list[dict]:
    """Small grid scan on the synthetic clean grid (known spike positions)."""
    rows = []
    for kt in (8, 10, 12):
        for kl in (6, 8, 10):
            for wt in (5, 9, 13):
                # re-use synthetic_clean_validation but pass parameters
                N, P = 400, 512
                t = np.linspace(0, 4 * np.pi, N)[:, None]
                lam = np.linspace(0, 6 * np.pi, P)[None, :]
                base = (800 + 300 * np.sin(t) * np.cos(lam / 3) + 200 * np.sin(lam / 5)
                        + 500 * np.exp(-((t - 6) / 2) ** 2))
                j = np.arange(P)
                for c in (100, 250, 400):
                    base += 400 * np.exp(-((j - c) / 2.0) ** 2)[None, :] * np.linspace(0.2, 1, N)[:, None]
                X = np.clip(base * (1 + 0.03 * rng.standard_normal((N, P))), 1, None)
                rr = rng.integers(2, N - 2, 1000)
                cc = rng.integers(2, P - 2, 1000)
                X[rr, cc] *= 1 + rng.choice([0.5, 1.0], 1000)
                m = detect_outliers(X, kappa_t=kt, win_t=wt, kappa_l=kl)["union"]
                hit = m[rr, cc]
                rec = float(hit.mean())
                prec = float(hit.sum() / max(m.sum(), 1))
                f1 = float(2 * prec * rec / max(prec + rec, 1e-9))
                rows.append({"kappa_t": kt, "kappa_l": kl, "win_t": wt,
                             "precision": prec, "recall": rec, "f1": f1,
                             "flagged_fraction": float(m.mean())})
    return rows


def main() -> None:
    ensure_dirs()
    rng = np.random.default_rng(20261126)
    syn = synthetic_clean_validation(rng)
    print(f"synthetic clean validation: precision {syn['precision']:.3f}, "
          f"recall {syn['recall']:.3f}, F1 {syn['f1']:.3f}", flush=True)
    stats = []
    for name in HEATS:
        st = process_heat(name, rng)
        stats.append(st)
        print(f"{name}: outliers {100*st['total_outlier_fraction']:.2f}% "
              f"(sat {100*st['sat_fraction']:.3f}%); "
              f"R2 {st['r2_cubic']:.3f} {st['r2_cubic_iqr']}, "
              f"R2_t {st['r2_temporal_median']:.3f} {st['r2_temporal_iqr']}; "
              f"NRMSE {st['nrmse_pct']:.1f}% "
              f"({st['rmse_improvement_pct']:.1f}% better than linear); "
              f"recall+100% {st['injection']['recall_amp100']:.3f}; "
              f"{st['runtime_s']:.1f}s", flush=True)

    sens = sensitivity_scan(rng)
    save_json(ROOT / "results" / "q1_sensitivity.json", {"runs": sens})
    save_json(ROOT / "results" / "q1_stats.json",
              {"synthetic_validation": syn, "heats": stats, "sensitivity_runs": len(sens)})
    with open(ROOT / "results" / "tables" / "q1_stats.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["heat", "n", "sat_pct", "outlier_pct", "nrmse_pct",
                    "r2_cubic", "r2_cubic_q25", "r2_cubic_q75",
                    "r2_temporal_median", "r2_temporal_q25", "r2_temporal_q75",
                    "rmse_cubic", "rmse_linear", "improvement_pct",
                    "improvement_q25", "improvement_q75",
                    "recall_50", "recall_100"])
        for s in stats:
            w.writerow([s["name"], s["n"], 100 * s["sat_fraction"],
                        100 * s["total_outlier_fraction"], s["nrmse_pct"],
                        s["r2_cubic"], s["r2_cubic_iqr"][0], s["r2_cubic_iqr"][1],
                        s["r2_temporal_median"],
                        s["r2_temporal_iqr"][0], s["r2_temporal_iqr"][1],
                        s["reconstruction_rmse"], s["linear_baseline_rmse"],
                        s["rmse_improvement_pct"],
                        s["rmse_improvement_iqr"][0], s["rmse_improvement_iqr"][1],
                        s["injection"]["recall_amp50"],
                        s["injection"]["recall_amp100"]])
    print("Q1 done")


if __name__ == "__main__":
    main()
