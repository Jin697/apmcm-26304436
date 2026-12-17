"""Generate all publication figures for the paper."""
from __future__ import annotations

import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import MaxNLocator
from scipy.interpolate import RectBivariateSpline

from common import CLEAN, FIG, HEATS, Q2DIR, Q3DIR, ROOT, ensure_dirs
from plot_helpers import PALETTE, save, use_style

use_style("code/apmcm.mplstyle")


def load_json(path):
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


# ---------------------------------------------------------------------------
# Q1: 3D reconstructed spectra
# ---------------------------------------------------------------------------
def fig_q1_3d_all(heats, fname="fig_q1_3d"):
    """One ten-panel comparison with a common intensity scale.

    All panels share the same colour scale and the same wavelength window
    (430--930 nm); the time axis keeps each heat's measured span, so the short
    high-flow heat is not stretched.  The cleaned grid is the median/SG output,
    which removes the zero walls produced by polynomial undershoot at sharp
    lines.
    """
    nrow, ncol = 2, 5
    fig = plt.figure(figsize=(8.4, 4.6))
    surf = []
    zlo, zhi = np.inf, -np.inf
    for k, h in enumerate(heats):
        ax = fig.add_subplot(nrow, ncol, k + 1, projection="3d")
        d = np.load(CLEAN / f"{h}_spectra.npz", allow_pickle=False)
        Z = d["X"].astype(float)
        wl = d["wl"].astype(float)
        N, P = Z.shape
        T = np.arange(N) * 0.5
        ti = np.unique(np.linspace(0, N - 1, min(160, N)).astype(int))
        wj = np.unique(np.linspace(0, P - 1, min(256, P)).astype(int))
        spl = RectBivariateSpline(T[ti], wl[wj], Z[np.ix_(ti, wj)],
                                  kx=3, ky=3, s=0)
        Tg = np.linspace(T[ti[0]], T[ti[-1]], 180)
        Lg = np.linspace(max(float(wl.min()), 430.0),
                         min(float(wl.max()), 930.0), 240)
        Zg = np.log1p(np.clip(spl(Tg, Lg), 0, None))
        zlo, zhi = min(zlo, float(Zg.min())), max(zhi, float(Zg.max()))
        L, TT = np.meshgrid(Lg, Tg)
        s = ax.plot_surface(TT, L, Zg, cmap="viridis", linewidth=0,
                            antialiased=True, rstride=1, cstride=1,
                            vmin=zlo, vmax=zhi, rasterized=True)
        surf.append(s)
        ax.set_xlabel("t (s)", labelpad=-5, fontsize=5)
        ax.set_ylabel(r"$\lambda$ (nm)", labelpad=-5, fontsize=5)
        ax.set_zlabel("log(1+I)", labelpad=-6, fontsize=5)
        ax.set_title(h, fontsize=6.5, pad=-2)
        ax.tick_params(labelsize=4, pad=-1)
        ax.view_init(elev=24, azim=-62)
    for s in surf:
        s.set_clim(zlo, zhi)
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    cax = fig.add_axes([0.30, 0.015, 0.40, 0.018])
    fig.colorbar(surf[0], cax=cax, orientation="horizontal",
                 label="log(1 + intensity) (common scale)")
    save(fig, fname, FIG)


# ---------------------------------------------------------------------------
# Q2: continuous curves
# ---------------------------------------------------------------------------
def fig_q2_curves():
    h = "6B03206"
    d = np.load(Q2DIR / f"{h}_continuous.npz", allow_pickle=False)
    t = d["t"]
    fig, axs = plt.subplots(2, 3, figsize=(7.4, 4.2))
    series = [
        ("Oxygen flow $q$ (m$^3$/s)", d["q"]),
        ("Cumulative oxygen $V$ (m$^3$)", d["V"]),
        ("CO$_2$ flow (m$^3$/s)", d["co2"]),
        ("CO flow (m$^3$/s)", d["co"]),
        ("Cumulative CO$_2$ emission (m$^3$)", d["E2"]),
        ("Cumulative CO emission (m$^3$)", d["Ec"]),
    ]
    for ax, (lab, y) in zip(axs.ravel(), series):
        ax.plot(t, y, color=PALETTE[0], lw=1.4)
        ax.set_xlabel("Time (s)")
        ax.set_ylabel(lab)
        ax.margins(x=0.01)
        ax.xaxis.set_major_locator(MaxNLocator(4))
    fig.tight_layout()
    save(fig, "fig_q2_curves", FIG)


def fig_q2_grid():
    fig, axs = plt.subplots(2, 5, figsize=(8.3, 4.0), sharex=False)
    for ax, h in zip(axs.ravel(), HEATS):
        d = np.load(Q2DIR / f"{h}_continuous.npz", allow_pickle=False)
        t = d["t"]
        ax.plot(t, d["q"], color=PALETTE[0], lw=1.2)
        ax.set_title(h, fontsize=7)
        ax.tick_params(labelsize=6)
        ax.set_xlabel("t (s)", fontsize=6)
        ax.set_ylabel("q (m$^3$/s)", fontsize=6, color=PALETTE[0])
        ax2 = ax.twinx()
        ax2.plot(t, d["co2"], color=PALETTE[1], lw=0.9, label="CO$_2$")
        ax2.plot(t, d["co"], color=PALETTE[2], lw=0.9, label="CO")
        ax2.set_ylabel("CO$_2$ / CO (m$^3$/s)", fontsize=6)
        ax2.tick_params(labelsize=6)
        ax2.grid(False)
        if h == "6B03205":
            ax2.text(0.5, 0.18, "no gas labels", transform=ax.transAxes,
                     ha="center", fontsize=6, color="0.35")
            ax2.legend(fontsize=5, loc="upper right", frameon=False)
    fig.tight_layout()
    save(fig, "fig_q2_grid", FIG)


def fig_q2_delay():
    dw = load_json(Q2DIR / "delay_windows.json")
    ds = load_json(Q2DIR / "delay_summary.json")
    val = load_json(Q2DIR / "delay_shift_validation.json")
    fig, axs = plt.subplots(1, 3, figsize=(8.4, 2.9))
    colors = {"co2": PALETTE[1], "co": PALETTE[0]}
    labels = {"co2": "CO$_2$", "co": "CO"}

    # (a) onset response delay and the descriptive inverse-flow fit
    for gas in ("co2", "co"):
        per = ds[gas]["onset_response"]["per_heat"]
        q = np.array([p["mean_flow"] for p in per])
        y = np.array([p["tau_on_5"] for p in per], float)
        axs[0].scatter(q, y, s=20, color=colors[gas], zorder=3,
                       label=labels[gas])
        fit = ds[gas]["onset_response"]["fit_primary"]
        if fit.get("A"):
            qq = np.linspace(4.3, 9.5, 80)
            axs[0].plot(qq, fit["A"] * qq ** fit["gamma"], "--",
                        color=colors[gas], lw=1.0)
            axs[0].annotate(
                rf"$Aq^{{{fit['gamma']:.2f}}}$, $R^2$={fit['r2_log']:.2f}",
                xy=(5.9, fit["A"] * 5.9 ** fit["gamma"]),
                fontsize=5.5, color=colors[gas])
    axs[0].annotate("6C02057", xy=(9.1, 19.5), xytext=(7.2, 30.0),
                    fontsize=5.5, arrowprops=dict(arrowstyle="-", lw=0.5))
    axs[0].set_yscale("log")
    axs[0].set_xlabel("Mean lance flow (m$^3$/s)")
    axs[0].set_ylabel("Onset response delay (s)")
    axs[0].set_title("(a) Response onset ($f=5\\%$)")
    axs[0].legend(fontsize=6, loc="upper right")

    # (b) windowed cross-correlation estimates
    for gas in ("co2", "co"):
        rows = [np.asarray(v) for v in dw[gas].values() if len(v)]
        A = np.vstack(rows)
        ax = axs[1]
        ax.scatter(A[:, 1], A[:, 2], s=5, alpha=0.16, color=colors[gas],
                   linewidths=0, label=labels[gas])
        bins = ds[gas]["bins"]
        qm = [0.5 * (b["q_lo"] + b["q_hi"]) for b in bins]
        lm = [b["lag_median"] for b in bins]
        ax.plot(qm, lm, "o-", color=colors[gas], lw=1.2, ms=3.5,
                label=labels[gas] + " binned")
    axs[1].set_xlabel("Mean lance flow in window (m$^3$/s)")
    axs[1].set_ylabel("Windowed lag (s)")
    axs[1].set_title("(b) Windowed cross-correlation")
    axs[1].legend(fontsize=5.5, loc="upper right")
    axs[1].set_ylim(-2, 65)

    # (c) known-shift validation of the windowed estimator
    styles = {"co2": "-", "co": "--"}
    for key in ("6B03206_co2", "6C02058_co2", "6C02108_co2",
                "6B03206_co", "6C02058_co", "6C02108_co"):
        if key not in val:
            continue
        gas = "co2" if key.endswith("co2") else "co"
        ps = val[key]["per_shift"]
        xs = [p["tau_true"] for p in ps]
        ys = [p["bias"] for p in ps]
        axs[2].plot(xs, ys, marker="o", ms=3, lw=0.9, ls=styles[gas],
                    color=colors[gas], alpha=0.8)
    axs[2].axhline(0, color="0.3", lw=0.7)
    axs[2].set_xlabel("Injected shift (s)")
    axs[2].set_ylabel("Estimated $-$ true (s)")
    axs[2].set_title("(c) Windowed known-shift bias")
    for ax in axs:
        ax.margins(x=0.05)
    fig.tight_layout()
    save(fig, "fig_q2_delay", FIG)


# ---------------------------------------------------------------------------
# Q3
# ---------------------------------------------------------------------------
def fig_q3_pred():
    d = np.load(Q3DIR / "combined_predictions.npz")
    lo = load_json(Q3DIR / "loho_results.json")
    heats = ["6B03206", "6C02057", "6C02108"]
    fig, axs = plt.subplots(2, 3, figsize=(8.2, 4.2), sharex=False)
    for row, gas in enumerate(("co2", "co")):
        for col, h in enumerate(heats):
            ax = axs[row, col]
            t = d[f"{gas}_{h}_t"]
            y = d[f"{gas}_{h}_y"]
            p = d[f"{gas}_{h}_combined"]
            ax.plot(t, y, color="0.15", lw=1.3, label="Measured")
            ax.plot(t, p, color=PALETTE[1] if gas == "co2" else PALETTE[0],
                    lw=1.2, label="Predicted")
            r2 = [x["r2"] for x in lo[gas]["combined"]["per_heat"] if x["heat"] == h][0]
            ax.text(0.04, 0.90, f"$R^2$={r2:.2f}", transform=ax.transAxes,
                    fontsize=7)
            ax.set_title(f"{h}", fontsize=8)
            ax.set_xlabel("Time (s)", fontsize=7)
            ax.set_ylabel(("CO$_2$ (m$^3$/s)" if gas == "co2" else "CO (m$^3$/s)"),
                          fontsize=7)
            ax.tick_params(labelsize=6)
            if row == 0 and col == 0:
                ax.legend(fontsize=6, loc="lower right")
    fig.tight_layout()
    save(fig, "fig_q3_pred", FIG)


def fig_q3_r2():
    lo = load_json(Q3DIR / "loho_results.json")
    heats = [x["heat"] for x in lo["co2"]["combined"]["per_heat"]]
    fig, axs = plt.subplots(1, 2, figsize=(8.2, 2.9), sharey=True)
    models = [("mean", "Mean profile"), ("ridge", "Ridge"),
              ("hgb", "HGB"), ("combined", "Combined")]
    x = np.arange(len(heats))
    width = 0.8 / len(models)
    for ax, gas, lab in zip(axs, ("co2", "co"),
                            ("CO$_2$", "CO")):
        for i, (m, mlab) in enumerate(models):
            vals = [x["r2"] for x in lo[gas][m]["per_heat"]]
            ax.bar(x + (i - 1.5) * width, vals, width, label=mlab,
                   color=PALETTE[i], zorder=3)
        ax.set_xticks(x)
        ax.set_xticklabels([h[2:] for h in heats], rotation=35, ha="right",
                           fontsize=6)
        ax.set_ylim(-0.8, 1.0)
        ax.axhline(0, color="0.3", lw=0.7)
        ax.set_ylabel("LOHO $R^2$")
        ax.set_title(f"{lab} (mean $R^2$: " +
                     f"{lo[gas]['combined']['mean_r2']:.3f})", fontsize=8)
        ax.tick_params(labelsize=6)
    axs[0].legend(fontsize=6, ncol=2, loc="upper left")
    fig.tight_layout()
    save(fig, "fig_q3_r2", FIG)


def fig_q3_sens():
    s = load_json(Q3DIR / "sensitivity.json")
    fig, axs = plt.subplots(1, 3, figsize=(8.2, 2.6))
    w = [x["w_hgb"] for x in s["blend"]]
    axs[0].plot(w, [x["co2"] for x in s["blend"]], "o-", color=PALETTE[1],
                label="CO$_2$")
    axs[0].plot(w, [x["co"] for x in s["blend"]], "o-", color=PALETTE[0],
                label="CO")
    axs[0].axvline(0.5, color="0.4", ls="--", lw=0.8)
    axs[0].set_xlabel("Blend weight $w$")
    axs[0].set_ylabel("LOHO mean $R^2$")
    axs[0].set_title("(a) Model blending")
    axs[0].legend(fontsize=7)

    sc = [x["tau_scale"] for x in s["delay"]]
    axs[1].plot(sc, [x["co2_r2"] for x in s["delay"]], "o-", color=PALETTE[1],
                label="CO$_2$")
    axs[1].plot(sc, [x["co_r2"] for x in s["delay"]], "o-", color=PALETTE[0],
                label="CO")
    axs[1].set_xlabel("Delay scale factor")
    axs[1].set_ylabel("LOHO mean $R^2$")
    axs[1].set_title("(b) Delay robustness")
    axs[1].legend(fontsize=6)

    nz = [100 * x["noise"] for x in s["noise"]]
    axs[2].plot(nz, [x["co2_r2"] for x in s["noise"]], "s-", color=PALETTE[1],
                label="CO$_2$")
    axs[2].plot(nz, [x["co_r2"] for x in s["noise"]], "s-", color=PALETTE[0],
                label="CO")
    axs[2].set_xlabel("Feature noise level (%)")
    axs[2].set_ylabel("LOHO mean $R^2$")
    axs[2].set_title("(c) Feature noise")
    axs[2].legend(fontsize=6)
    fig.tight_layout()
    save(fig, "fig_q3_sens", FIG)


def fig_q3_heat1():
    d = np.load(Q3DIR / "heat1_forecast.npz")
    fig, axs = plt.subplots(2, 1, figsize=(6.8, 3.6), sharex=True)
    for ax, gas, lab in zip(axs, ("co2", "co"), ("CO$_2$", "CO")):
        t = d[f"{gas}_t"]
        ax.plot(t, d[f"{gas}_combined"], color=PALETTE[1], lw=1.3,
                label="Combined prediction")
        ax.plot(t, d[f"{gas}_hgb"], color=PALETTE[0], lw=1.0, alpha=0.7,
                label="HGB")
        ax.set_ylabel(f"{lab} (m$^3$/s)")
        ax.tick_params(labelsize=7)
    axs[0].set_title("Heat 6B03205 (no flue-gas labels)", fontsize=8)
    axs[0].legend(fontsize=6)
    axs[-1].set_xlabel("Time (s)")
    fig.tight_layout()
    save(fig, "fig_q3_heat1", FIG)


def fig_q1_validation():
    d = load_json(ROOT / "results" / "q1_stats.json")
    heats = [s["name"] for s in d["heats"]]
    out = [100 * s["total_outlier_fraction"] for s in d["heats"]]
    r2 = [s["r2_cubic"] for s in d["heats"]]
    fig, axs = plt.subplots(1, 2, figsize=(7.4, 2.6))
    axs[0].bar(range(len(heats)), out, color=PALETTE[0], zorder=3)
    axs[0].set_xticks(range(len(heats)))
    axs[0].set_xticklabels([h[2:] for h in heats], rotation=40, ha="right",
                           fontsize=6)
    axs[0].set_ylabel("Flagged outliers (%)")
    axs[0].set_ylim(0, 2.0)
    axs[0].set_title("(a) Outlier fraction", fontsize=8)
    rt = [s["r2_temporal_median"] for s in d["heats"]]
    x = np.arange(len(heats))
    axs[1].bar(x - 0.2, r2, 0.4, color=PALETTE[2], zorder=3,
               label="all held-out points")
    axs[1].bar(x + 0.2, rt, 0.4, color=PALETTE[3], zorder=3,
               label="per-wavelength median")
    r2lo = [s["r2_cubic_iqr"][0] for s in d["heats"]]
    r2hi = [s["r2_cubic_iqr"][1] for s in d["heats"]]
    rtlo = [s["r2_temporal_iqr"][0] for s in d["heats"]]
    rthi = [s["r2_temporal_iqr"][1] for s in d["heats"]]
    axs[1].errorbar(x - 0.2, r2,
                    yerr=[np.array(r2) - r2lo, np.array(r2hi) - r2],
                    fmt="none", ecolor="0.25", elinewidth=0.7, capsize=1.5)
    axs[1].errorbar(x + 0.2, rt,
                    yerr=[np.array(rt) - rtlo, np.array(rthi) - rt],
                    fmt="none", ecolor="0.25", elinewidth=0.7, capsize=1.5)
    axs[1].axhline(1.0, color="0.5", ls="--", lw=0.8)
    axs[1].axhline(0.0, color="0.5", ls=":", lw=0.7)
    axs[1].set_ylim(0.0, 1.05)
    axs[1].set_xticks(x)
    axs[1].set_xticklabels([h[2:] for h in heats], rotation=40, ha="right",
                           fontsize=6)
    axs[1].set_ylabel("Hold-out reconstruction $R^2$")
    axs[1].set_title("(b) Cubic reconstruction", fontsize=8)
    axs[1].legend(fontsize=5.5)
    fig.tight_layout()
    save(fig, "fig_q1_validation", FIG)


def main():
    ensure_dirs()
    import sys
    sys.path.insert(0, "code")
    fig_q1_3d_all(HEATS)
    fig_q1_validation()
    fig_q2_curves()
    fig_q2_grid()
    fig_q2_delay()
    fig_q3_pred()
    fig_q3_r2()
    fig_q3_sens()
    fig_q3_heat1()
    print("figures done")


if __name__ == "__main__":
    main()
