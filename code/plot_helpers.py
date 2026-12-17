"""亚太杯论文绘图工具（零第三方依赖，仅需 numpy + matplotlib）。

使用方式：
    cp .claude/skills/apmcm-figures/assets/plot_helpers.py workspace/<run>/code/
    cp .claude/skills/apmcm-figures/assets/apmcm.mplstyle workspace/<run>/code/

    from plot_helpers import use_style, save, line_series, comparison_bar, ...
    plt = use_style()

所有函数返回 matplotlib 对象，最后调用 save(fig, "q1_comparison", FIGURES_DIR)。
"""
from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LogNorm

PALETTE = ["#0072B2", "#D55E00", "#009E73", "#E69F00",
           "#CC79A7", "#56B4E9", "#F0E442", "#000000"]


def use_style(style_path: str | Path | None = None):
    """加载 apmcm.mplstyle；找不到则用内置等价 rcParams。"""
    if style_path is None:
        style_path = Path(__file__).with_name("apmcm.mplstyle")
    style_path = Path(style_path)
    if style_path.exists():
        plt.style.use(str(style_path))
    else:
        plt.rcParams.update({
            "figure.figsize": (6.4, 3.8),
            "figure.constrained_layout.use": True,
            "font.family": "DejaVu Sans",
            "font.size": 9,
            "axes.titlesize": 10,
            "axes.labelsize": 9,
            "legend.fontsize": 8,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.grid": True,
            "axes.grid.axis": "y",
            "grid.alpha": 0.5,
            "mathtext.fontset": "dejavusans",
            "axes.unicode_minus": False,
            "pdf.fonttype": 42,
        })
    # 色板单独设置，避免 mplstyle 的 cycler 解析问题
    plt.rcParams["axes.prop_cycle"] = plt.cycler("color", PALETTE)
    return plt


def save(fig, name: str, outdir: str | Path = "figures",
         formats=("pdf", "png"), close: bool = True):
    """保存矢量 PDF + 300dpi PNG，返回路径列表。"""
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    paths = []
    for fmt in formats:
        path = outdir / f"{name}.{fmt}"
        fig.savefig(path, dpi=300, bbox_inches="tight")
        paths.append(path)
    if close:
        plt.close(fig)
    return paths


def finish(ax, xlabel: str = "", ylabel: str = "", title: str | None = None,
           legend: bool = True):
    if xlabel:
        ax.set_xlabel(xlabel)
    if ylabel:
        ax.set_ylabel(ylabel)
    if title:
        ax.set_title(title)
    if legend and ax.get_legend_handles_labels()[0]:
        ax.legend()
    return ax


# ---------------------------------------------------------------------------
# 常用图型
# ---------------------------------------------------------------------------
def line_series(x, series: dict, xlabel: str = "", ylabel: str = "",
                title: str | None = None, annotate: dict | None = None,
                marker: bool = False, ax=None):
    """多序列折线。series: {label: y}；annotate: {label: (x_value, text)}。"""
    if ax is None:
        _, ax = plt.subplots()
    x = np.asarray(x)
    for i, (label, y) in enumerate(series.items()):
        ax.plot(x, np.asarray(y), label=label,
                marker="o" if marker else None,
                color=PALETTE[i % len(PALETTE)], zorder=3)
    if annotate:
        for label, (xv, text) in annotate.items():
            y = np.asarray(series[label])
            idx = int(np.argmin(np.abs(x - xv)))
            ax.annotate(text, xy=(x[idx], y[idx]),
                        xytext=(6, 6), textcoords="offset points",
                        fontsize=8, color="#333333")
    return finish(ax, xlabel, ylabel, title)


def comparison_bar(categories, series: dict, ylabel: str = "",
                   title: str | None = None, annotate_values: bool = True,
                   yerr: dict | None = None, ax=None):
    """分组柱状图。categories: 类别名；series: {label: values}；yerr: {label: errors}。"""
    if ax is None:
        _, ax = plt.subplots()
    cats = list(categories)
    n = len(series)
    width = 0.8 / max(n, 1)
    x = np.arange(len(cats))
    for i, (label, values) in enumerate(series.items()):
        offsets = x + (i - (n - 1) / 2) * width
        err = None
        if yerr and label in yerr:
            err = np.asarray(yerr[label])
        bars = ax.bar(offsets, np.asarray(values), width * 0.92,
                      label=label, color=PALETTE[i % len(PALETTE)],
                      yerr=err, capsize=2.5 if err is not None else 0,
                      error_kw={"elinewidth": 0.8}, zorder=3)
        if annotate_values:
            for bar in bars:
                height = bar.get_height()
                ax.annotate(f"{height:.3g}",
                            xy=(bar.get_x() + bar.get_width() / 2, height),
                            xytext=(0, 3), textcoords="offset points",
                            ha="center", va="bottom", fontsize=7)
    ax.set_xticks(x)
    ax.set_xticklabels(cats)
    ax.margins(y=0.15)
    return finish(ax, "", ylabel, title)


def heatmap(matrix, xlabels, ylabels, xlabel: str = "", ylabel: str = "",
            cbar_label: str = "", fmt: str = "{:.2f}", ax=None,
            cmap: str = "viridis", annotate: bool = True):
    """带色标的热力图；自动选黑白标注色。"""
    if ax is None:
        _, ax = plt.subplots()
    data = np.asarray(matrix, dtype=float)
    im = ax.imshow(data, aspect="auto", cmap=cmap, origin="lower")
    ax.set_xticks(np.arange(len(xlabels)))
    ax.set_yticks(np.arange(len(ylabels)))
    ax.set_xticklabels(xlabels)
    ax.set_yticklabels(ylabels)
    ax.grid(False)
    cbar = ax.figure.colorbar(im, ax=ax)
    if cbar_label:
        cbar.set_label(cbar_label)
    if annotate:
        vmin, vmax = np.nanmin(data), np.nanmax(data)
        span = (vmax - vmin) or 1.0
        for i in range(data.shape[0]):
            for j in range(data.shape[1]):
                val = data[i, j]
                color = "white" if (val - vmin) / span < 0.55 else "black"
                ax.text(j, i, fmt.format(val), ha="center", va="center",
                        fontsize=7, color=color)
    return finish(ax, xlabel, ylabel, None, legend=False)


def tornado(labels, low, high, base_value: float, xlabel: str = "",
            title: str | None = None, ax=None, sort: bool = True):
    """敏感性 tornado 图。low/high: 参数取小/大值时的输出。"""
    if ax is None:
        _, ax = plt.subplots()
    labels = list(labels)
    low = np.asarray(low, float)
    high = np.asarray(high, float)
    delta_lo = low - base_value
    delta_hi = high - base_value
    order = np.argsort(np.maximum(np.abs(delta_lo), np.abs(delta_hi)))
    if sort:
        order = order[::-1]
    y = np.arange(len(labels))
    ax.barh(y, delta_lo[order], color=PALETTE[0], alpha=0.9,
            label="Low value", zorder=3)
    ax.barh(y, delta_hi[order], color=PALETTE[1], alpha=0.9,
            label="High value", zorder=3)
    ax.set_yticks(y)
    ax.set_yticklabels([labels[i] for i in order])
    ax.axvline(0, color="#333333", linewidth=0.8)
    ax.grid(axis="x")
    ax.grid(axis="y", visible=False)
    return finish(ax, xlabel, "", title)


def convergence(curves: dict, xlabel: str = "Iteration",
                ylabel: str = "Objective", title: str | None = None,
                ax=None, logy: bool = False):
    """收敛曲线。curves: {label: 1D array} 或多条曲线 {label: 2D array(n_runs, T)}。"""
    if ax is None:
        _, ax = plt.subplots()
    for i, (label, arr) in enumerate(curves.items()):
        arr = np.asarray(arr, float)
        color = PALETTE[i % len(PALETTE)]
        if arr.ndim == 2:
            mean = arr.mean(axis=0)
            std = arr.std(axis=0)
            it = np.arange(arr.shape[1])
            ax.fill_between(it, mean - std, mean + std, color=color, alpha=0.18,
                            linewidth=0)
            ax.plot(it, mean, label=label, color=color, zorder=3)
        else:
            ax.plot(np.arange(len(arr)), arr, label=label, color=color, zorder=3)
    if logy:
        ax.set_yscale("log")
    return finish(ax, xlabel, ylabel, title)


def confusion_matrix(cm, labels, normalize: bool = False,
                     xlabel: str = "Predicted", ylabel: str = "Actual",
                     title: str | None = None, ax=None, cmap: str = "Blues"):
    """混淆矩阵（行=真实，列=预测）。"""
    if ax is None:
        _, ax = plt.subplots()
    mat = np.asarray(cm, float)
    if normalize:
        row_sums = mat.sum(axis=1, keepdims=True)
        mat = np.divide(mat, row_sums, out=np.zeros_like(mat), where=row_sums != 0)
    im = ax.imshow(mat, cmap=cmap)
    ax.set_xticks(np.arange(len(labels)))
    ax.set_yticks(np.arange(len(labels)))
    ax.set_xticklabels(labels, rotation=30, ha="right")
    ax.set_yticklabels(labels)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.grid(False)
    vmax = mat.max() or 1.0
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            txt = f"{mat[i, j]:.2f}" if normalize else f"{int(mat[i, j])}"
            ax.text(j, i, txt, ha="center", va="center", fontsize=8,
                    color="white" if mat[i, j] > 0.6 * vmax else "black")
    ax.figure.colorbar(im, ax=ax)
    if title:
        ax.set_title(title)
    return ax


def pareto(f1, f2, xlabel: str = "Objective 1", ylabel: str = "Objective 2",
           title: str | None = None, highlight: int | None = None, ax=None):
    """Pareto 前沿散点；highlight 标注某个索引。"""
    if ax is None:
        _, ax = plt.subplots()
    f1 = np.asarray(f1, float)
    f2 = np.asarray(f2, float)
    order = np.argsort(f1)
    ax.plot(f1[order], f2[order], "-", color="#999999", linewidth=1.0, zorder=2)
    ax.scatter(f1, f2, s=22, color=PALETTE[0], zorder=3,
               edgecolor="white", linewidth=0.5)
    if highlight is not None:
        ax.scatter([f1[highlight]], [f2[highlight]], s=70, facecolor="none",
                   edgecolor=PALETTE[1], linewidth=1.5, zorder=4)
        ax.annotate("selected", (f1[highlight], f2[highlight]),
                    xytext=(8, 6), textcoords="offset points", fontsize=8,
                    color=PALETTE[1])
    return finish(ax, xlabel, ylabel, title, legend=False)


def residual_plot(y_true, y_pred, xlabel: str = "Predicted value",
                  ylabel: str = "Residual", title: str | None = None, ax=None):
    """残差图：残差 vs 预测值 + 零线。"""
    if ax is None:
        _, ax = plt.subplots()
    y_true = np.asarray(y_true, float)
    y_pred = np.asarray(y_pred, float)
    resid = y_true - y_pred
    ax.axhline(0, color="#666666", linewidth=0.8, zorder=2)
    ax.scatter(y_pred, resid, s=16, color=PALETTE[0], alpha=0.8, zorder=3)
    return finish(ax, xlabel, ylabel, title, legend=False)


def error_band(x, mean, std, label: str = "Model", xlabel: str = "",
               ylabel: str = "", title: str | None = None, ax=None):
    """均值 ± 标准差带（用于多种子/多次重复）。"""
    if ax is None:
        _, ax = plt.subplots()
    x = np.asarray(x)
    mean = np.asarray(mean, float)
    std = np.asarray(std, float)
    ax.fill_between(x, mean - std, mean + std, color=PALETTE[0],
                    alpha=0.18, linewidth=0)
    ax.plot(x, mean, color=PALETTE[0], label=label, zorder=3)
    return finish(ax, xlabel, ylabel, title)


def annotate_point(ax, x, y, text: str, color: str = "#333333",
                   offset=(8, 6), arrow: bool = True):
    ax.annotate(text, xy=(x, y), xytext=offset, textcoords="offset points",
                fontsize=8, color=color,
                arrowprops={"arrowstyle": "-", "color": color,
                            "linewidth": 0.7} if arrow else None)
    return ax
