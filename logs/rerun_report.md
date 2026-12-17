# 复现记录 — 2026-11-30

从原始 xlsb 重跑全流程，核对是否复现提交版结果。

## 环境

| 项 | 值 |
|---|---|
| 解释器 | CPython 3.14.6（/opt/homebrew/opt/python@3.14），uv 建独立 venv |
| venv | `~/.hermes/venvs/apmcm-b2`（放在 Documents 外，避免 iCloud 同步 235 MB） |
| 包版本 | numpy 2.5.2 / scipy 1.18.1 / pandas 3.0.5 / matplotlib 3.11.1 / scikit-learn 1.9.1 / pyxlsb 1.0.10 / openpyxl 3.1.5（与论文附录声明逐项一致） |
| 未装 | LaTeX（latexmk/xelatex 缺失），故本次未重编译论文 |

## 命令

```bash
~/.hermes/venvs/apmcm-b2/bin/python code/io_data.py     # 重新解析 10 个 xlsb → results/cache
~/.hermes/venvs/apmcm-b2/bin/python code/run_all.py     # q1 → q2 → q3 → figures
```

日志：`logs/rerun.log`。全程约 15 分钟（xlsb 解析约 8 分钟，建模约 2 分钟，出图约 3 分钟）。

## 结果核对（对比 `_backup_before_rerun/`，忽略 *runtime* 计时字段）

| 结果文件 | 叶子数 | 最大相对偏差 |
|---|---|---|
| `cache/meta.json` | 20 | 0 |
| `key_numbers.json` | 220 | 0（论文引用的 44 个关键数字全部一致） |
| `q1_sensitivity.json` | 189 | 0 |
| `q1_stats.json` | 257 | 8.3e-10 |
| `q2/delay_summary.json` | 376 | 0 |
| `q2/delay_windows.json` | 2936 | 0 |
| `q2/relationships.json` | 342 | 0 |
| `q2/series_summary.json` | 80 | 0 |
| `q2/delay_sensitivity.json` | 70 | 0 |
| `q2/delay_shift_validation.json` | 108 | 0 |
| `q3/loho_results.json` | 516 | 2.9e-3（最大绝对差 MAE 0.012） |
| `q3/ablations.json` | 12 | 2.5e-3 |
| `q3/cumulative_errors.json` | 72 | 2.6e-3（单点预测差 4.6 m³ / 19570 m³） |
| `q3/spectral_gas_lag.json` | 36 | 1.0e-6 |
| `q3/sensitivity.json` | 33 | 2.0e-5 |

Q1/Q2 完全确定（Q2 逐比特一致）；Q3 的差异来自 HistGradientBoosting 多线程归约顺序，量级 ≤0.3%，
所有三位小数报数不变（唯一例外：CO 的 RMSE 本次 6.0194，论文写 6.020，差 0.001）。

## 图表核对

- 9 幅图重新生成（PDF 矢量 + 300 dpi PNG）
- 7 幅 PNG 与提交版逐像素一致
- `fig_q3_r2.png` 11 个像素不同；`fig_q3_sens.png` 0.14% 像素不同（最大 9/255）——源自 Q3 数值抖动

## 论文 PDF 核对（pypdf，替代缺失的 check_paper.py）

- 总页数 70；每页均含 `Team # apmcm26304436`
- 第 1 页 Summary Sheet，第 2 页 Contents，页眉 `Page x of 70`

## 未能复跑的部分

- `tools/check_paper.py`、`tools/package_submission.py` 未随目录拷贝（原工作区在 /Users/a/...），
  自动格式检查与打包无法复跑；本次用 pypdf 做了等效抽查
- 论文未重编译（无 LaTeX）；`submission/Bapmcm26304436.pdf` 仍是 11-29 21:32 的版本，未受影响

## 备份

`_backup_before_rerun/`：重跑前的全部 results JSON/CSV 与 9 幅图（4.5 MB）。
外层 `B2_apmcm26304436.zip`（320 MB）保留完整原始工作区。
