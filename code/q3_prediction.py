"""Q3: real-time prediction of flue-gas information from flame spectra.

Main model (M)
--------------
A blend of a global histogram-gradient-boosting model (B2) and the
mean-profile prior (B0):

    y_hat(t) = w * y_B2(t) + (1 - w) * y_B0(t),   w = 0.50,

Features for B2 at target time t are taken at the delayed instant
t - tau_g(q(t)), with

    tau_g(q) = clip(tau_ref,g + beta_g * max(q - 6, 0), 5, 60)  [s],

where tau_ref and beta come from the Q2 windowed delay regression.
The formula keeps the baseline delay in the normal flow regime, shortens it
at high lance flow, and floors it at 5 s because the Q2 zero bins are censored.
The similarity-weighted per-heat profile ensemble (B3) and the two-group
profile model (B4) are also reported as alternatives; their per-heat models
are combined by an RBF kernel on label-free
heat descriptors computed from the first 60 s (mean flow, early cumulative
oxygen, flow CV, plant group and early intensity statistics).

Validation: leave-one-heat-out (LOHO) over the nine labelled heats.  All
standardisation, PCA, clustering and blending weights are fitted on the
training heats only.

Run directly:  python code/q3_prediction.py
"""
from __future__ import annotations

import json
import time

import numpy as np
from sklearn.cluster import KMeans
from sklearn.decomposition import PCA
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.linear_model import RidgeCV
from sklearn.preprocessing import StandardScaler

from common import (CLEAN, DT, HEATS, Q2DIR, Q3DIR, ROOT, UNLABELED,
                    ensure_dirs, save_json)

N_BANDS = 128
LAM0, LAM1 = 340.535, 1023.303
GRID = np.linspace(LAM0, LAM1, 1024)
TAU_REF = {"co2": 24.5, "co": 20.0}
BETA = {"co2": -9.32, "co": -13.43}
Q_KNEE = 6.0
V_NOM = 3400.0
MIN_TARGET_T = 60.0
TAU_FLOOR = 5.0
SEED = 20261126
LABELED = [h for h in HEATS if h not in UNLABELED]
BLEND_W = 0.50


# ---------------------------------------------------------------------------
# Features
# ---------------------------------------------------------------------------
def build_base(name: str) -> dict:
    d = np.load(CLEAN / f"{name}_spectra.npz", allow_pickle=False)
    Z = d["X"].astype(np.float32)
    wl = d["wl"].astype(np.float32)
    n = Z.shape[0]
    G = np.empty((n, len(GRID)), dtype=np.float32)
    good = np.isfinite(wl)
    for i in range(n):
        G[i] = np.interp(GRID, wl[good], Z[i, good])
    band = G.reshape(n, N_BANDS, len(GRID) // N_BANDS).mean(axis=2)
    mean = band.mean(axis=1, keepdims=True) + 1e-6
    shape = (band / mean).astype(np.float32)
    logmean = np.log1p(mean[:, 0]).astype(np.float32)
    d2 = np.load(Q2DIR / f"{name}_continuous.npz", allow_pickle=False)
    q = d2["q"].astype(float)
    V = d2["V"].astype(float)
    t = d2["t"].astype(float)
    m0 = min(n, int(60.0 / DT))
    desc = np.array([
        float(q[:m0].mean()),
        float(V[:m0][-1] - V[0]),
        float(q[:m0].std() / (q[:m0].mean() + 1e-9)),
        1.0 if name.startswith("6B") else 0.0,
        float(logmean[:m0].mean()),
        float(logmean[:m0].std()),
    ], dtype=np.float32)
    return {"name": name, "shape": shape, "logmean": logmean,
            "q": q, "V": V, "t": t, "desc": desc,
            "co2": d2["co2"].astype(float), "co": d2["co"].astype(float),
            "E2": d2["E2"].astype(float), "Ec": d2["Ec"].astype(float)}


def rolling_mean(x: np.ndarray, w: int) -> np.ndarray:
    c = np.cumsum(np.vstack([np.zeros((1, x.shape[1])), x]), axis=0)
    out = np.empty_like(x)
    for i in range(len(x)):
        lo = max(0, i - w + 1)
        out[i] = (c[i + 1] - c[lo]) / (i - lo + 1)
    return out


def make_features(base: dict, pca: PCA | None, mu: np.ndarray,
                  use_spectra: bool = True, use_oxygen: bool = True) -> np.ndarray:
    parts = []
    if use_spectra:
        sh = base["shape"] - mu
        parts.append(sh)
        parts.append(base["logmean"][:, None])
        if pca is not None:
            z = pca.transform(sh)
            parts.append(z)
            for ds in (2, 5, 10):
                lag = int(ds / DT)
                dz = np.zeros_like(z)
                dz[lag:] = z[lag:] - z[:-lag]
                parts.append(dz)
            for w in (15, 30):
                parts.append(rolling_mean(z, int(w / DT)))
    if use_oxygen:
        parts.append(np.c_[base["q"], base["V"], base["t"]])
    return np.concatenate(parts, axis=1).astype(np.float32)


def make_small(base: dict, pca: PCA | None, mu: np.ndarray) -> np.ndarray:
    """Low-dimensional, well-conditioned feature set for the linear baseline."""
    parts = []
    if pca is not None:
        z = pca.transform(base["shape"] - mu)[:, :3]
        parts.append(z)
    parts.append(base["logmean"][:, None])
    parts.append(np.c_[base["q"], base["V"], base["t"]])
    return np.concatenate(parts, axis=1).astype(np.float32)


def tau_curve(q: np.ndarray, tau_ref: float, beta: float,
              scale: float = 1.0) -> np.ndarray:
    tau = tau_ref + beta * np.maximum(q - Q_KNEE, 0.0)
    return np.clip(tau * scale, TAU_FLOOR, 60.0)


def align_var(X: np.ndarray, y: np.ndarray | None, q: np.ndarray,
              tau_ref: float, beta: float, scale: float = 1.0):
    n = len(X)
    tau = tau_curve(q, tau_ref, beta, scale)
    lag = np.round(tau / DT).astype(int)
    idx = np.arange(n)
    src = idx - lag
    keep = (src >= 0) & (idx * DT >= MIN_TARGET_T)
    Xa = X[src[keep]]
    ya = None if y is None else y[keep]
    return Xa, ya, keep, tau[keep]


def fit_delay_params(train_names, gas: str) -> tuple[float, float]:
    """Re-estimate the Q2 delay summary inside a fold (no test heat)."""
    import json
    path = Q2DIR / "delay_windows.json"
    try:
        with open(path, encoding="utf-8") as fh:
            dw = json.load(fh)[gas]
    except Exception:
        return TAU_REF[gas], BETA[gas]
    hs, qs, ls = [], [], []
    for i, k in enumerate(train_names):
        rows = np.asarray(dw.get(k, []), dtype=float)
        if len(rows):
            hs.extend([i] * len(rows))
            qs.extend(rows[:, 1])
            ls.extend(rows[:, 2])
    if len(ls) < 10:
        return TAU_REF[gas], BETA[gas]
    hs = np.asarray(hs, int)
    qs = np.asarray(qs, float)
    ls = np.asarray(ls, float)
    D = np.zeros((len(hs), len(np.unique(hs))))
    for j, h in enumerate(np.unique(hs)):
        D[hs == h, j] = 1.0
    X = np.column_stack([D, qs])
    beta = float(np.linalg.lstsq(X, ls, rcond=None)[0][-1])
    beta = min(0.0, beta)
    return float(np.median(ls)), beta


def metrics(y: np.ndarray, p: np.ndarray) -> dict:
    ss = np.sum((y - y.mean()) ** 2) + 1e-12
    return {"r2": float(1 - np.sum((y - p) ** 2) / ss),
            "rmse": float(np.sqrt(np.mean((y - p) ** 2))),
            "mae": float(np.mean(np.abs(y - p)))}


# ---------------------------------------------------------------------------
# Profile helpers
# ---------------------------------------------------------------------------
def heat_profile(base: dict, gas: str, nbins: int = 30):
    u = base["V"] / V_NOM
    y = base[gas]
    edges = np.linspace(0.0, 1.1, nbins + 1)
    cs, ms = [], []
    for k in range(nbins):
        m = (u >= edges[k]) & (u < edges[k + 1])
        if m.sum():
            cs.append(0.5 * (edges[k] + edges[k + 1]))
            ms.append(y[m].mean())
    return np.asarray(cs), np.asarray(ms)


def profile_at(profile, rel_t):
    cs, ms = profile
    return np.interp(rel_t, cs, ms)


# ---------------------------------------------------------------------------
# Fold model
# ---------------------------------------------------------------------------
class FoldModel:
    def __init__(self, train_names, bases, gas, tau_ref, beta,
                 use_spectra=True, use_oxygen=True, n_pca=20):
        self.gas = gas
        self.tau_ref = tau_ref
        self.beta = beta
        self.train_names = list(train_names)
        self.use_spectra = use_spectra
        self.use_oxygen = use_oxygen
        if use_spectra:
            sh = np.vstack([bases[k]["shape"][::3] for k in train_names]).astype(np.float64)
            self.mu = sh.mean(axis=0, keepdims=True)
            self.pca = PCA(n_components=n_pca, random_state=SEED).fit(sh - self.mu)
        else:
            self.mu = np.zeros((1, N_BANDS))
            self.pca = None
        D = np.vstack([bases[k]["desc"] for k in train_names])
        self.desc_scaler = StandardScaler().fit(D)
        self.Dz = self.desc_scaler.transform(D)
        self.kmeans = KMeans(n_clusters=2, n_init=20, random_state=SEED).fit(self.Dz)
        self.clusters = {g: [i for i, lab in enumerate(self.kmeans.labels_)
                             if int(lab) == g] for g in range(2)}

        Xtr, ytr = [], []
        for k in train_names:
            X = make_features(bases[k], self.pca, self.mu,
                              use_spectra, use_oxygen)
            Xa, ya, _, _ = align_var(X, bases[k][gas], bases[k]["q"], self.tau_ref, self.beta)
            Xtr.append(Xa[::2])
            ytr.append(ya[::2])
        self.Xtr = np.vstack(Xtr)
        self.ytr = np.concatenate(ytr)

        # linear baseline fitted to the residual of the mean-profile model
        self.profiles = {k: heat_profile(bases[k], gas) for k in train_names}
        self.prof_all = heat_profile_from_dict(self.profiles)
        Ltr, rtr = [], []
        for k in train_names:
            L = make_small(bases[k], self.pca, self.mu)
            La, _, keep, _ = align_var(L, None, bases[k]["q"], self.tau_ref, self.beta)
            ya = bases[k][gas][keep]
            rel = bases[k]["V"][keep] / V_NOM
            base_pred = profile_at(self.prof_all, rel)
            Ltr.append(La[::2])
            rtr.append((ya - base_pred)[::2])
        self.Ltr = np.vstack(Ltr)
        self.rtr = np.concatenate(rtr)
        self.lin_scaler = StandardScaler().fit(self.Ltr)
        Ztr = np.clip(self.lin_scaler.transform(self.Ltr), -8, 8)
        self.ridge = RidgeCV(alphas=[1.0, 10.0, 100.0, 1000.0], cv=5).fit(Ztr, self.rtr)

        self.hgb = HistGradientBoostingRegressor(
            max_iter=200, learning_rate=0.08, max_leaf_nodes=31,
            min_samples_leaf=30, l2_regularization=1.0,
            early_stopping=False, random_state=SEED).fit(self.Xtr, self.ytr)

    def predict(self, base, tau_scale=1.0, noise=0.0, seed=SEED):
        X = make_features(base, self.pca, self.mu,
                          self.use_spectra, self.use_oxygen)
        Xa, _, keep, _ = align_var(X, None, base["q"], self.tau_ref, self.beta, tau_scale)
        if noise > 0:
            rng = np.random.default_rng(seed)
            Xa = Xa + noise * Xa.std(axis=0, keepdims=True) * rng.standard_normal(Xa.shape)
        out = {}
        t_align = base["t"][keep][::2]
        rel = base["V"][keep][::2] / V_NOM
        out["hgb"] = self.hgb.predict(Xa[::2])
        L = make_small(base, self.pca, self.mu)
        La, _, _, _ = align_var(L, None, base["q"], self.tau_ref, self.beta, tau_scale)
        Z = np.clip(self.lin_scaler.transform(La), -8, 8)
        out["ridge"] = profile_at(self.prof_all, rel) + self.ridge.predict(Z[::2])
        # global mean profile
        cs, ms = heat_profile_from_dict(self.profiles)
        out["mean"] = profile_at((cs, ms), rel)
        # similarity-weighted per-heat profiles (B3)
        d = self.desc_scaler.transform(base["desc"][None, :])[0]
        dist = np.sum((self.Dz - d) ** 2, axis=1)
        w = np.exp(-(dist - dist.min()) / (2 * 1.0 ** 2))
        if w.sum() <= 0:
            w = np.zeros_like(w)
            w[np.argmin(dist)] = 1.0
        w = w / w.sum()
        ens = np.zeros(len(rel))
        for i, k in enumerate(self.train_names):
            ens += w[i] * profile_at(self.profiles[k], rel)
        out["expert"] = ens
        # group mean profile (B4)
        g = int(self.kmeans.predict(d.reshape(1, -1))[0])
        members = [self.profiles[self.train_names[i]] for i in self.clusters[g]]
        if members:
            csg, msg = heat_profile_from_dict(members)
            out["group"] = profile_at((csg, msg), rel)
        else:
            out["group"] = out["mean"]
        out["combined"] = BLEND_W * out["hgb"] + (1 - BLEND_W) * out["mean"]
        return out, t_align, keep


def heat_profile_from_dict(profiles):
    """Average of a list/dict of profiles on a common grid."""
    if isinstance(profiles, dict):
        profiles = list(profiles.values())
    grid = np.linspace(0.01, 1.05, 49)
    vals = np.vstack([profile_at(p, grid) for p in profiles])
    return grid, vals.mean(axis=0)


# ---------------------------------------------------------------------------
# LOHO
# ---------------------------------------------------------------------------
def evaluate(bases, gas, model_names=("mean", "ridge", "hgb", "expert",
                                       "group", "combined"),
             use_spectra=True, use_oxygen=True, n_pca=20,
             tau_scale=1.0, noise=0.0, collect=False, train_size=None):
    per = {m: [] for m in model_names}
    store = {}
    for test in LABELED:
        train = [h for h in LABELED if h != test]
        if train_size is not None and train_size < len(train):
            train = train[:train_size]
        tau_ref, beta = fit_delay_params(train, gas)
        fm = FoldModel(train, bases, gas, tau_ref, beta, use_spectra, use_oxygen, n_pca)
        out, t_align, keep = fm.predict(bases[test], tau_scale=tau_scale, noise=noise)
        y = bases[test][gas][keep][::2]
        for m in model_names:
            per[m].append({"heat": test, **metrics(y, out[m])})
        if collect:
            store[test] = {"t": t_align, "y": y,
                           **{m: out[m] for m in model_names}}
    rows = {}
    for m in model_names:
        rs = per[m]
        rows[m] = {"mean_r2": float(np.mean([r["r2"] for r in rs])),
                   "std_r2": float(np.std([r["r2"] for r in rs])),
                   "mean_rmse": float(np.mean([r["rmse"] for r in rs])),
                   "mean_mae": float(np.mean([r["mae"] for r in rs])),
                   "per_heat": rs}
        if collect and store:
            yy = np.concatenate([store[h]["y"] for h in store])
            pp = np.concatenate([store[h][m] for h in store])
            rows[m]["pooled"] = metrics(yy, pp)
    return rows, store


def cumulative_error(bases, gas, store):
    """Endpoint error of integrated predicted gas (m^3)."""
    errs = []
    for h, d in store.items():
        t = d["t"]
        yp = d["combined"]
        # predicted integral from first aligned time to test end
        ip = np.trapezoid(yp, t)
        # true integral over the same window
        base = bases[h]
        idx0 = np.searchsorted(base["t"], t[0])
        E = base["E2"] if gas == "co2" else base["Ec"]
        it = E[-1] - E[idx0]
        errs.append({"heat": h, "true": float(it), "pred": float(ip),
                     "rel_error_pct": float(100 * (ip - it) / (it + 1e-9))})
    return errs



def evaluate_scenarios(bases, gas, scales=(0.8, 1.0, 1.2),
                       noises=(0.005, 0.01, 0.02)):
    """Train once per fold, evaluate several delay/noise scenarios."""
    res = {"delay": {s: [] for s in scales}, "noise": {n: [] for n in noises}}
    for test in LABELED:
        train = [h for h in LABELED if h != test]
        tau_ref, beta = fit_delay_params(train, gas)
        fm = FoldModel(train, bases, gas, tau_ref, beta)
        for s in scales:
            out, t_a, keep = fm.predict(bases[test], tau_scale=s)
            y = bases[test][gas][keep][::2]
            res["delay"][s].append(metrics(y, out["combined"])["r2"])
        for n in noises:
            out, t_a, keep = fm.predict(bases[test], noise=n)
            y = bases[test][gas][keep][::2]
            res["noise"][n].append(metrics(y, out["combined"])["r2"])
    return {k: {kk: float(np.mean(vv)) for kk, vv in d.items()}
            for k, d in res.items()}

def main() -> None:
    ensure_dirs()
    t0 = time.time()
    bases = {h: build_base(h) for h in HEATS}
    for h, b in bases.items():
        np.savez_compressed(Q3DIR / f"base_{h}.npz", shape=b["shape"],
                            logmean=b["logmean"], q=b["q"], V=b["V"],
                            t=b["t"], desc=b["desc"])
    print("features built", time.time() - t0, flush=True)

    results = {}
    preds = {}
    for gas in ("co2", "co"):
        rows, store = evaluate(bases, gas, collect=True)
        results[gas] = rows
        preds[gas] = store
        print(f"\n=== {gas} ===", flush=True)
        for m, r in rows.items():
            print(f"  {m:9s}: R2={r['mean_r2']:.3f} RMSE={r['mean_rmse']:.3f} "
                  f"MAE={r['mean_mae']:.3f}", flush=True)
            print("    " + " ".join(f"{x['heat']}:{x['r2']:.2f}"
                                     for x in r["per_heat"]), flush=True)
    save_json(Q3DIR / "loho_results.json", results)

    # persistence of predictions
    np.savez_compressed(Q3DIR / "combined_predictions.npz", **{
        f"{gas}_{h}_{key}": val
        for gas, store in preds.items()
        for h, d in store.items()
        for key, val in d.items()
    })

    # cumulative endpoint errors
    cum = {}
    for gas in ("co2", "co"):
        cum[gas] = cumulative_error(bases, gas, preds[gas])
    save_json(Q3DIR / "cumulative_errors.json", cum)
    print("cumulative endpoint MAPE:",
          {g: float(np.mean([abs(e["rel_error_pct"]) for e in cum[g]])) for g in cum},
          flush=True)

    # heat 1 unlabeled forecast (final model on all nine labelled heats)
    final = {}
    for gas in ("co2", "co"):
        tau_ref, beta = fit_delay_params(LABELED, gas)
        fm = FoldModel(LABELED, bases, gas, tau_ref, beta)
        out, t_align, keep = fm.predict(bases["6B03205"])
        final[gas] = {"t": t_align, **out}
    np.savez_compressed(Q3DIR / "heat1_forecast.npz", **{
        f"{gas}_{m}": final[gas][m] for gas in final for m in final[gas]})

    # ---------- ablations (global HGB and combined model) ----------
    abl = {}
    for name, kwargs in {
        "full": {},
        "no_spectra": {"use_spectra": False},
        "no_oxygen": {"use_oxygen": False},
    }.items():
        for gas in ("co2", "co"):
            rows, _ = evaluate(bases, gas, model_names=("hgb", "combined"), **kwargs)
            abl[name + ("_co2" if gas == "co2" else "_co")] = rows["hgb"]["mean_r2"]
            abl[name + ("_co2_comb" if gas == "co2" else "_co_comb")] = \
                rows["combined"]["mean_r2"]
        print("ablation", name, {k: round(v, 3) for k, v in abl.items()
                                 if k.startswith(name)}, flush=True)
    save_json(Q3DIR / "ablations.json", abl)

    # ---------- sensitivity (train once per fold, evaluate scenarios) ----------
    sens = {"delay": [], "noise": [], "blend": []}
    sc2 = evaluate_scenarios(bases, "co2")
    sco = evaluate_scenarios(bases, "co")
    for scale in (0.8, 1.0, 1.2):
        sens["delay"].append({"tau_scale": scale,
                              "co2_r2": sc2["delay"][scale],
                              "co_r2": sco["delay"][scale]})
    for noise in (0.005, 0.01, 0.02):
        sens["noise"].append({"noise": noise,
                              "co2_r2": sc2["noise"][noise],
                              "co_r2": sco["noise"][noise]})
    for w in (0.0, 0.25, 0.5, 0.75, 1.0):
        vals = {}
        for gas in ("co2", "co"):
            rs = []
            for h, d in preds[gas].items():
                p = w * d["hgb"] + (1 - w) * d["mean"]
                rs.append(metrics(d["y"], p)["r2"])
            vals[gas] = float(np.mean(rs))
        sens["blend"].append({"w_hgb": w, **vals})
    save_json(Q3DIR / "sensitivity.json", sens)

    # ---------- spectral-gas lag analysis (complementary relation) ----------
    lagres = {}
    for h in LABELED:
        b = bases[h]
        d = np.load(CLEAN / f"{h}_spectra.npz", allow_pickle=False)
        Z = d["X"].astype(np.float32)
        wl = d["wl"].astype(np.float32)
        G = np.empty((len(Z), len(GRID)), dtype=np.float32)
        for i in range(len(Z)):
            G[i] = np.interp(GRID, wl, Z[i])
        band = G.reshape(len(Z), N_BANDS, 8).mean(2)
        shape = band / (band.mean(1, keepdims=True) + 1e-6)
        sh = shape[::3]
        p = PCA(n_components=3, random_state=SEED).fit(sh - sh.mean(0))
        z = p.transform(shape - sh.mean(0))[::2]
        yy = {g: b[g][::2] for g in ("co2", "co")}
        lags = np.arange(0, 121)  # 0..60 s
        rec = {}
        for gas in ("co2", "co"):
            y = (yy[gas] - yy[gas].mean()) / (yy[gas].std() + 1e-9)
            r = []
            for L in lags:
                x = z[:len(z) - L, 0] if L > 0 else z[:, 0]
                t = y[L:] if L > 0 else y
                x = (x - x.mean()) / (x.std() + 1e-9)
                r.append(np.mean(x * t))
            r = np.array(r)
            j = int(np.argmax(r))
            rec[gas] = {"lag_s": j * DT, "r": float(r[j])}
        lagres[h] = rec
    save_json(Q3DIR / "spectral_gas_lag.json", lagres)
    print("Q3 done", time.time() - t0, flush=True)


if __name__ == "__main__":
    main()
