"""Q2: continuous oxygen/flue-gas signals, relationships, and flow-dependent delay.

Main delay estimator
--------------------
Within a sliding 150 s window we fit the local model

    q_g(t) = eta(t) * q_O2(t - tau),   eta(t) = a0 + a1 t' + a2 t'^2,

by least squares on a grid of tau in [0, 60] s, and retain the tau that
maximises R^2.  The time-varying gain eta(t) absorbs the slow carbon-availability
trend, so tau is identified from the fast lance-flow variations.  Window
estimates are pooled with heat fixed effects and weighted medians.

Run directly:  python code/q2_timeseries.py
"""
from __future__ import annotations

import csv
import json

import numpy as np

from common import (HEATS, Q2DIR, ROOT, DT, clean_series, ensure_dirs,
                    load_heat, pava_flow, relative_time, save_json)

LABELED = [h for h in HEATS if h != "6B03205"]


def reconstruct(name: str) -> dict:
    d = load_heat(name)
    cum = d["cum"].astype(float)
    V, q = pava_flow(cum)
    co2 = clean_series(d["co2"].astype(float))
    co = clean_series(d["co"].astype(float))
    t = relative_time(len(cum))
    E2 = np.concatenate([[0.0], np.cumsum(0.5 * (co2[1:] + co2[:-1]) * DT)])
    Ec = np.concatenate([[0.0], np.cumsum(0.5 * (co[1:] + co[:-1]) * DT)])
    return {"name": name, "t": t, "V": V, "q": q, "co2": co2, "co": co,
            "E2": E2, "Ec": Ec, "raw_cum": cum}


def local_lag(q: np.ndarray, y: np.ndarray, max_lag: int = 120,
              gain_degree: int = 2) -> tuple[float, float]:
    """Estimate tau and fit quality for one window (samples, DT=0.5 s)."""
    n = len(q)
    tn = np.linspace(-1.0, 1.0, n)
    best_r2, best_lag = -9.0, 0.0
    for lag in range(0, max_lag + 1):
        x = q[: n - lag] if lag > 0 else q
        z = y[lag:] if lag > 0 else y
        if np.std(x) < 1e-6:
            continue
        tt = tn[lag:]
        cols = [x]
        for d in range(1, gain_degree + 1):
            cols.append(x * tt ** d)
        A = np.column_stack(cols)
        coef = np.linalg.lstsq(A, z, rcond=None)[0]
        pred = A @ coef
        ss = np.sum((z - z.mean()) ** 2) + 1e-12
        r2 = 1.0 - np.sum((z - pred) ** 2) / ss
        if r2 > best_r2:
            best_r2, best_lag = r2, lag * DT
    return best_lag, best_r2


def window_lags(sig: dict, gas: str, win_s: float = 150.0, step_s: float = 10.0,
                r2_min: float = 0.3, gain_degree: int = 2) -> np.ndarray:
    q = sig["q"]
    y = sig[gas if gas in ("co2", "co") else "co2"]
    W = int(win_s / DT)
    step = int(step_s / DT)
    rows = []
    for st in range(0, len(q) - W + 1, step):
        sl = slice(st, st + W)
        lag, r2 = local_lag(q[sl], y[sl], 120, gain_degree)
        if r2 >= r2_min:
            rows.append((st * DT, float(q[sl].mean()), float(lag), float(r2)))
    return np.asarray(rows)


def fixed_effects_beta(rowsets: dict[str, np.ndarray], gas: int) -> dict:
    """Weighted fixed-effects regression tau = alpha_h + beta * q."""
    hs, qs, ls = [], [], []
    for i, (name, rows) in enumerate(rowsets.items()):
        if len(rows) == 0:
            continue
        hs.extend([i] * len(rows))
        qs.extend(rows[:, 1])
        ls.extend(rows[:, 2])
    hs = np.asarray(hs, int)
    qs = np.asarray(qs, float)
    ls = np.asarray(ls, float)
    if len(np.unique(hs)) < 2:
        return {"beta": None, "n": int(len(ls))}
    D = np.zeros((len(hs), len(np.unique(hs))))
    for j, h in enumerate(np.unique(hs)):
        D[hs == h, j] = 1.0
    X = np.column_stack([D, qs])
    coef = np.linalg.lstsq(X, ls, rcond=None)[0]
    beta = float(coef[-1])
    # cluster bootstrap by heat
    rng = np.random.default_rng(20261126)
    uniq = np.unique(hs)
    betas = []
    for _ in range(400):
        pick = rng.choice(uniq, len(uniq), replace=True)
        idx = np.concatenate([np.where(hs == h)[0] for h in pick])
        hb = hs[idx]
        qb = qs[idx]
        lb = ls[idx]
        Db = np.zeros((len(idx), len(np.unique(hb))))
        for j, h in enumerate(np.unique(hb)):
            Db[hb == h, j] = 1.0
        Xb = np.column_stack([Db, qb])
        try:
            bb = np.linalg.lstsq(Xb, lb, rcond=None)[0][-1]
        except np.linalg.LinAlgError:
            continue
        betas.append(bb)
    ci = np.percentile(betas, [2.5, 97.5]) if betas else [np.nan, np.nan]
    return {"beta": beta, "ci95": [float(ci[0]), float(ci[1])],
            "n": int(len(ls)), "n_heats": int(len(np.unique(hs))),
            "beta_per_1_m3s": beta}


def synthetic_shift_validation(sig: dict, gas: str, rng: np.random.Generator,
                               shifts=(5.0, 10.0, 20.0, 30.0)) -> dict:
    """Shift a gas signal by known tau and check the windowed estimator."""
    y = sig[gas]
    t_idx = np.arange(len(y)) * DT
    out = []
    for tau0 in shifts:
        y_shift = np.interp(t_idx, t_idx + tau0, y, left=y[0], right=y[-1])
        rows = []
        W = int(150 / DT)
        for st in range(0, len(y) - W, int(20 / DT)):
            sl = slice(st, st + W)
            lag, r2 = local_lag(sig["q"][sl], y_shift[sl], 120)
            if r2 >= 0.3:
                rows.append(lag)
        rows = np.asarray(rows)
        if len(rows):
            out.append({"tau_true": tau0, "tau_est_median": float(np.median(rows)),
                        "bias": float(np.median(rows) - tau0), "n": int(len(rows))})
    if out:
        biases = np.array([o["bias"] for o in out])
        rmse = float(np.sqrt(np.mean(biases ** 2)))
        bias_mean = float(np.mean(biases))
    else:
        rmse, bias_mean = float("nan"), float("nan")
    return {"per_shift": out, "bias": bias_mean, "rmse": rmse}


def cumulative_onset(sig: dict, gas: str, frac: float = 0.1) -> float:
    """Cross-time of cumulative emission vs cumulative oxygen at a fraction."""
    t = sig["t"]
    V = sig["V"]
    E = sig["E2"] if gas == "co2" else sig["Ec"]

    def cross(y):
        rng_ = y[-1] - y[0]
        if rng_ <= 0:
            return np.nan
        idx = np.flatnonzero((y - y[0]) / rng_ >= frac)
        return t[idx[0]] if len(idx) else np.nan

    a, b = cross(V), cross(E)
    return float(b - a) if np.isfinite(a) and np.isfinite(b) else float("nan")


def onset_power_fit(q: np.ndarray, tau: np.ndarray,
                    rng: np.random.Generator | None = None,
                    n_boot: int = 2000) -> dict:
    """Fit tau = A q^(-gamma) by least squares in log space.

    The fit is descriptive: with nine labelled heats and only one at the
    high-flow end, the exponent is driven by that single heat.  We report a
    heat-level bootstrap interval and do not treat the exponent as a precise
    physical constant.
    """
    q = np.asarray(q, float)
    tau = np.asarray(tau, float)
    ok = np.isfinite(tau) & (tau > 1.0) & (q > 0.5)
    q, tau = q[ok], tau[ok]
    if len(q) < 3:
        return {"A": None, "gamma": None}
    X = np.column_stack([np.ones(len(q)), np.log(q)])
    y = np.log(tau)
    coef = np.linalg.lstsq(X, y, rcond=None)[0]
    A, gamma = float(np.exp(coef[0])), float(coef[1])
    pred = np.exp(X @ coef)
    r2_log = float(1 - np.sum((y - X @ coef) ** 2)
                   / np.sum((y - y.mean()) ** 2))
    r2 = float(1 - np.sum((tau - pred) ** 2)
               / np.sum((tau - tau.mean()) ** 2))
    out = {"A": A, "gamma": gamma, "r2_log": r2_log, "r2": r2,
           "n": int(len(q))}
    if rng is not None:
        boot = []
        for _ in range(n_boot):
            idx = rng.integers(0, len(q), len(q))
            Xb, yb = X[idx], y[idx]
            try:
                cb = np.linalg.lstsq(Xb, yb, rcond=None)[0]
            except np.linalg.LinAlgError:
                continue
            boot.append([np.exp(cb[0]), cb[1]])
        if boot:
            boot = np.asarray(boot)
            out["ci_A"] = [float(np.percentile(boot[:, 0], 2.5)),
                           float(np.percentile(boot[:, 0], 97.5))]
            out["ci_gamma"] = [float(np.percentile(boot[:, 1], 2.5)),
                               float(np.percentile(boot[:, 1], 97.5))]
    return out


def main() -> None:
    ensure_dirs()
    sigs = {h: reconstruct(h) for h in HEATS}

    # ---------- persist continuous curves ----------
    for h, s in sigs.items():
        np.savez_compressed(Q2DIR / f"{h}_continuous.npz",
                            t=s["t"], V=s["V"], q=s["q"], co2=s["co2"],
                            co=s["co"], E2=s["E2"], Ec=s["Ec"])

    # ---------- descriptive table ----------
    desc = []
    for h in HEATS:
        s = sigs[h]
        desc.append({
            "heat": h, "duration_s": float(s["t"][-1]),
            "mean_flow": float(s["q"][s["q"] > 0.2 * np.percentile(s["q"], 99)].mean()),
            "total_oxygen_m3": float(s["V"][-1] - s["V"][0]),
            "co2_max": float(s["co2"].max()), "co_max": float(s["co"].max()),
            "E2_end": float(s["E2"][-1]), "Ec_end": float(s["Ec"][-1]),
        })
    save_json(Q2DIR / "series_summary.json", {"heats": desc})
    with open(ROOT / "results" / "tables" / "q2_series_summary.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["heat", "duration_s", "mean_flow", "total_oxygen_m3",
                    "co2_max", "co_max", "E2_end", "Ec_end"])
        for d in desc:
            w.writerow([d[k] for k in ["heat", "duration_s", "mean_flow",
                                       "total_oxygen_m3", "co2_max", "co_max",
                                       "E2_end", "Ec_end"]])

    # ---------- relationships ----------
    rel = []
    stages = []
    for h in LABELED:
        s = sigs[h]
        V, q = s["V"], s["q"]
        rec = {"heat": h}
        for gas, E in (("co2", s["E2"]), ("co", s["Ec"])):
            g = s[gas]
            A = np.column_stack([V, np.ones_like(V)])
            a, b = np.linalg.lstsq(A, E, rcond=None)[0]
            pred = A @ [a, b]
            r2 = 1 - np.sum((E - pred) ** 2) / np.sum((E - E.mean()) ** 2)
            rec[f"{gas}_r_V_conc"] = float(np.corrcoef(V, g)[0, 1])
            rec[f"{gas}_r_V_cum"] = float(np.corrcoef(V, E)[0, 1])
            rec[f"{gas}_slope"] = float(a)
            rec[f"{gas}_intercept"] = float(b)
            rec[f"{gas}_r2"] = float(r2)
            rec[f"{gas}_end_ratio"] = float(E[-1] / (V[-1] - V[0]))
        # stage means by V fraction
        vn = (V - V[0]) / (V[-1] - V[0])
        for k in range(5):
            m = (vn >= k / 5) & (vn < (k + 1) / 5)
            if m.sum() > 0:
                stages.append({"heat": h, "stage": k + 1,
                               "co2_mean": float(s["co2"][m].mean()),
                               "co_mean": float(s["co"][m].mean()),
                               "co_co2_ratio": float(s["co"][m].sum() / (s["co2"][m].sum() + 1e-9))})
        rel.append(rec)
    save_json(Q2DIR / "relationships.json", {"heats": rel, "stages": stages})

    # ---------- delays ----------
    delay_rows = {}
    delay_summary = {}
    for gas in ("co2", "co"):
        rowsets = {h: window_lags(sigs[h], gas) for h in LABELED}
        delay_rows[gas] = {h: rowsets[h].tolist() for h in LABELED}
        allrows = np.vstack([r for r in rowsets.values() if len(r)]) if any(len(r) for r in rowsets.values()) else np.empty((0, 4))
        fe = fixed_effects_beta(rowsets, 0 if gas == "co2" else 1)
        per_heat = []
        for h in LABELED:
            r = rowsets[h]
            if len(r):
                per_heat.append({"heat": h, "n": int(len(r)),
                                 "lag_median": float(np.median(r[:, 2])),
                                 "lag_iqr": [float(np.percentile(r[:, 2], 25)),
                                             float(np.percentile(r[:, 2], 75))],
                                 "mean_flow": float(np.median(r[:, 1]))})
        bins = []
        if len(allrows):
            qs = allrows[:, 1]
            ls = allrows[:, 2]
            for lo, hi in ((0, 4.5), (4.5, 5.0), (5.0, 5.5), (5.5, 7.0), (7.0, 20.0)):
                m = (qs >= lo) & (qs < hi)
                if m.sum() >= 3:
                    bins.append({"q_lo": lo, "q_hi": hi, "n": int(m.sum()),
                                 "lag_median": float(np.median(ls[m])),
                                 "lag_iqr": [float(np.percentile(ls[m], 25)),
                                             float(np.percentile(ls[m], 75))]})
        # ---------------- response-onset delay ----------------
        # tau_on(f) is the lag between cumulative oxygen and cumulative
        # emission reaching f of their respective final ranges.  It measures
        # the delay before the flue-gas record first responds; unlike the
        # windowed lag it is not tied to the fast lance oscillations, but it
        # includes the finite rise time of the cumulative gas curve.
        flow_map = {d["heat"]: d["mean_flow"] for d in desc}
        onset_fracs = (0.02, 0.05, 0.10)
        onset = {h: {f: cumulative_onset(sigs[h], gas, f)
                     for f in onset_fracs} for h in LABELED}
        rng_on = np.random.default_rng(20261127)
        fits = {}
        for f in onset_fracs:
            qs = np.array([flow_map[h] for h in LABELED], float)
            ts = np.array([onset[h][f] for h in LABELED], float)
            fits[str(f)] = onset_power_fit(qs, ts, rng_on)
        frac0 = 0.05
        qs = np.array([flow_map[h] for h in LABELED], float)
        ts = np.array([onset[h][frac0] for h in LABELED], float)
        normal = ts[qs < 6.5]
        high = ts[qs >= 7.0]
        onset_per_heat = [{
            "heat": h, "mean_flow": float(flow_map[h]),
            **{f"tau_on_{int(f*100)}": (None if not np.isfinite(onset[h][f])
                                        else float(onset[h][f]))
               for f in onset_fracs},
        } for h in LABELED]
        delay_summary[gas] = {
            "n_windows": int(len(allrows)),
            "lag_median": float(np.median(allrows[:, 2])) if len(allrows) else None,
            "lag_iqr": [float(np.percentile(allrows[:, 2], 25)),
                        float(np.percentile(allrows[:, 2], 75))] if len(allrows) else None,
            "fixed_effects": fe, "per_heat": per_heat, "bins": bins,
            "onset_delay_10pct": {h: onset[h][0.10] for h in LABELED},
            "onset_response": {
                "fraction_primary": frac0,
                "per_heat": onset_per_heat,
                "fit_primary": fits[str(frac0)],
                "fits": fits,
                "normal_flow_median_s": float(np.median(normal)) if len(normal) else None,
                "high_flow_s": float(np.median(high)) if len(high) else None,
                "reduction_pct": (float(100 * (1 - np.median(high) / np.median(normal)))
                                  if len(normal) and len(high) else None),
            },
        }
        on = delay_summary[gas]["onset_response"]
        print(f"{gas}: {len(allrows)} windows, lag median "
              f"{np.median(allrows[:,2]) if len(allrows) else float('nan'):.1f}s, "
              f"beta={fe['beta']:.2f} CI {fe['ci95']}; "
              f"onset(f=0.05) normal {on['normal_flow_median_s']:.1f} s, "
              f"high {on['high_flow_s']:.1f} s, "
              f"fit gamma={on['fit_primary'].get('gamma')}", flush=True)

    save_json(Q2DIR / "delay_windows.json", delay_rows)
    save_json(Q2DIR / "delay_summary.json", delay_summary)

    # ---------- synthetic shift validation ----------
    val = {}
    rng = np.random.default_rng(20261126)
    for h in ("6B03206", "6C02058", "6C02108"):
        for gas in ("co2", "co"):
            val[f"{h}_{gas}"] = synthetic_shift_validation(sigs[h], gas, rng)
    save_json(Q2DIR / "delay_shift_validation.json", val)
    print("shift validation:", json.dumps({k: {"bias": v["bias"], "rmse": v["rmse"]}
                                            for k, v in val.items()}, indent=1), flush=True)

    # ---------- sensitivity ----------
    sens = []
    for win in (120, 150, 200):
        for gas in ("co2", "co"):
            rowsets = {h: window_lags(sigs[h], gas, win_s=win) for h in LABELED}
            allrows = np.vstack([r for r in rowsets.values() if len(r)]) if any(len(r) for r in rowsets.values()) else np.empty((0, 4))
            fe = fixed_effects_beta(rowsets, 0 if gas == "co2" else 1)
            sens.append({"window_s": win, "gas": gas,
                         "n": int(len(allrows)),
                         "lag_median": float(np.median(allrows[:, 2])) if len(allrows) else None,
                         "beta": fe.get("beta"), "ci95": fe.get("ci95")})
    for thr in (0.2, 0.4):
        for gas in ("co2", "co"):
            rowsets = {h: window_lags(sigs[h], gas, r2_min=thr) for h in LABELED}
            allrows = np.vstack([r for r in rowsets.values() if len(r)]) if any(len(r) for r in rowsets.values()) else np.empty((0, 4))
            fe = fixed_effects_beta(rowsets, 0 if gas == "co2" else 1)
            sens.append({"r2_min": thr, "gas": gas,
                         "n": int(len(allrows)),
                         "lag_median": float(np.median(allrows[:, 2])) if len(allrows) else None,
                         "beta": fe.get("beta"), "ci95": fe.get("ci95")})
    save_json(Q2DIR / "delay_sensitivity.json", {"runs": sens})
    print("Q2 done")


if __name__ == "__main__":
    main()
