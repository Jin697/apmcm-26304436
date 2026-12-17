# Figure Plan — 2026-B / B2

| 图 | 文件 | 结论 | 数据来源 | 放置 |
|---|---|---|---|---|
| 1 | fig_q1_3d | 十炉连续重建光谱面，统一色标 | results/clean/*_spectra.npz | Q1 |
| 2 | fig_q1_validation | 异常比例与 20 次留块重建 R²（含 IQR） | results/q1_stats.json | Q1 |
| 3 | fig_q2_curves | 单炉 6 条连续曲线 | results/q2/*_continuous.npz | Q2 |
| 4 | fig_q2_grid | 10 炉流量/烟气总览 | 同上 | Q2 |
| 5 | fig_q2_delay | (a) 响应起始时延与幂律拟合；(b) 分窗互相关；(c) 已知平移偏差 | results/q2/delay_summary.json, delay_shift_validation.json | Q2 |
| 6 | fig_q3_pred | 三炉实测 vs 预测 | results/q3/combined_predictions.npz | Q3 |
| 7 | fig_q3_r2 | 分炉 LOHO R² | results/q3/loho_results.json | Q3 |
| 8 | fig_q3_sens | blend 权重 / 时延与噪声敏感性 | results/q3/sensitivity.json | Q3/敏感性 |
| 9 | fig_q3_heat1 | 无标签炉预测 | results/q3/heat1_forecast.npz | Q3 |

所有图由 `code/make_figures.py` 生成，PDF 矢量 + 300 dpi PNG；统一使用
`code/apmcm.mplstyle` 与色盲友好色板。Q1 的十幅曲面共用同一 `log(1+I)` 色标，
时间轴保留各炉实际跨度；Q2 的三联图把可复现的 onset 时延与有偏的窗口
时延分开呈现。
