# Problem Brief — 2026-B (B2_apmcm26304436 工作区)

> 赛题：2026 APMCM Problem B — Dual-modal Temporal Information Fusion Modeling for
> Converter Steelmaking Process
> 工作区：`/Users/a/Desktop/Temporary/亚太杯/B2_apmcm26304436`　题号：B　参赛编号：`apmcm26304436`
> 截止：2026-11-30 09:00（北京时间）

## 0. 赛题原文（Q1–Q3 关键段落，逐字摘录）

> The spectral data in Attachment 1-10 are discrete values ordered in time and wavelength.
> There are outlier points in these data. Please remove outliers and perform continuous
> reconstruction for discrete data. Draw continuous 3D spectral figures for all ten heats.

> Cumulative-oxygen-consumption data and flue-gas data from Attachment 1-10 are discrete
> time-series data with outliers. Use mathematical methods to remove outliers and reconstruct
> continuous signals. Plot continuous curves for oxygen-lance flow rate, cumulative oxygen
> consumption, CO2 concentration, CO concentration, total CO2 emission and total CO emission
> against time. Study how cumulative oxygen consumption relates to CO2 concentration, CO
> concentration, total CO2 emission and total CO emission. Requirements: Flue-gas signals lag
> behind changes of cumulative oxygen consumption and lance flow rate. Higher lance flow rates
> correspond to smaller time delays for flue-gas signals. Calculate the time delay of flue-gas
> signals under different oxygen-lance flow rates.

> Cumulative oxygen-consumption data and spectral data show real-time information for
> physical-chemical reactions inside the converter bath. Flue-gas data give delayed descriptions
> of these reactions. Using the continuous-signal models and time-delay results obtained from
> Question (1) and Question (2), study the complementary real-time / delayed relationship between
> spectral data and flue-gas data along the time axis. Use converter-mouth flame spectral data to
> predict flue-gas information in real time. Test your prediction model using all ten attachment
> datasets. Important note: Models trained from different attachment datasets are different.
> These models should be combined either as a whole or by groups. The combined model should have
> good generalizability and work well on all ten datasets for validation.

## 1. 任务分解

| 编号 | 要算什么 | 输入 | 输出形式 | 关键变量 | 隐含要求 |
|---|---|---|---|---|---|
| Q1 | 光谱异常点识别/剔除 + 连续重建；10 个炉次 3D 光谱图 | Att.1–10：~1300×2047 强度矩阵 + 2047 波长 | 清洗数据、离群点统计、连续曲面函数、10 幅 3D 图、重建误差 | I(t,λ)；饱和 65535；时/波长域离群 | 3D 图必须覆盖全部 10 炉；需能说明“连续”而非折线 |
| Q2 | 氧累积量/烟气时序清洗+连续重建；流量、累积氧、CO₂、CO、累积排放曲线；关系分析；不同枪流量下的时延 | 累积氧（m³）、CO₂/CO 体积流量（m³/s），Δt=0.5s | 6 类连续曲线×10 炉、关系模型/系数、时延–流量曲线与拟合 | q_O2(t)=dV_O2/dt；E_CO2=∫q_CO2dt；τ(q) | 时延须随流量变化；高流量→小时延；需给出量化关系 |
| Q3 | 用火焰光谱实时预测烟气；10 炉验证；跨炉次模型组合/分组 | Q1 光谱特征 + Q2 连续信号与时延 | 模型、留一炉次验证指标（R²/RMSE/MAE）、分组/集成对比、预测图 | 特征 X(t)、目标 y(t+τ) | 训练/验证必须按炉次划分；需证明泛化；模型可组合 |

## 2. 数据清单（实测，非题面转述）

| 文件 | 炉次 | 行数 | 波长网格 (nm) | 光谱范围 (W/cm²) | 累积氧终点 (m³) | CO₂ 最大 (m³/s) | CO 最大 (m³/s) |
|---|---|---|---|---|---|---|---|
| Attachment 1 | 6B03205 | 1479 | 340.535–1027.963 (2047) | 237–62398 | 3393.5 | 0（全零，缺失） | 0（全零，缺失） |
| Attachment 2 | 6B03206 | 1311 | 340.535–1027.963 | 233–65535 | 3321.1 | 24.39 | 52.87 |
| Attachment 3 | 6B03270 | 1413 | 340.535–1027.963 | 197–61485 | 3331.2 | 23.52 | 63.79 |
| Attachment 4 | 6B03271 | 1420 | 340.535–1027.963 | 246–65535 | 3427.2 | 24.55 | 48.27 |
| Attachment 5 | 6C02057 | 775 | 339.390–1023.303 | 104–65535 | 3539.6 | 19.74 | 43.78 |
| Attachment 6 | 6C02058 | 1343 | 339.390–1023.303 | 93–65535 | 3340.4 | 20.87 | 49.83 |
| Attachment 7 | 6C02059 | 1555 | 339.390–1023.303 | 122–65535 | 3601.4 | 22.69 | 47.15 |
| Attachment 8 | 6C02060 | 1373 | 339.390–1023.303 | 115–65535 | 3306.6 | 20.50 | 48.68 |
| Attachment 9 | 6C02107 | 1459 | 339.390–1023.303 | 149–65535 | 3406.1 | 20.95 | 50.94 |
| Attachment 10 | 6C02108 | 1461 | 339.390–1023.303 | 183–65535 | 3489.3 | 20.67 | 47.05 |

关键数据事实（`results/cache` 实测）：

1. **两套波长网格**：6B0320x 为 340.535–1027.963 nm，6C02xxx 为 339.390–1023.303 nm；
   2047 点近似均匀。跨炉建模需重采样到公共网格。
2. **Attachment 1 的 CO₂/CO 两列全为 0**：该炉次无有效烟气标签（探针/分析仪缺失或数据未记录）。
   Q2 对该炉只报告氧侧曲线；Q3 监督训练/验证使用其余 9 炉，对第 1 炉只输出无标签预测。
3. 光谱为 16 位整数强度；**65535 为饱和削顶**（5 个炉次出现 0.003%–0.263%）。
4. 光谱无 NaN/负值；存在尖峰（时间域 Hampel 5-MAD 检出 0.8%–7.2%，
   波长域孤立尖峰 1.3%–4.9%），需要稳健剔除。
5. 累积氧为 2 位小数、呈阶梯更新（增量多为 0/2.3/4.7 m³ 每 0.5 s），
   直接差分会出现 0/9.4 m³/s 锯齿；需先稳健平滑再求流量。
6. 各炉长度 775–1555 行（387–777 s）；全程喷氧、无负增量；起始/结束可能处于吹炼中段。
7. 烟气 CO₂ 峰值出现早于 CO 峰值，CO 在吹炼后期占主导——与脱碳反应阶段一致。

## 3. 歧义与决策

| 歧义/缺失 | 采用解释 | 理由 | 影响 | 论文声明 |
|---|---|---|---|---|
| Attachment 1 烟气全 0 | 视为缺失，不当作“0 浓度” | 若为真实 0，吹炼 739 s、耗氧 3394 m³ 不可能无 CO/CO₂ | Q2 仅 9 炉做气侧分析；Q3 第 1 炉不参与监督指标 | 是（Data/Assumption） |
| 65535 是否为真实高强度 | 视为传感器饱和/削顶，按缺失处理 | 16 位上限，且多波长同时出现；真实火焰强度不会精确等于 65535 | Q1 清洗 | 是 |
| 时间零点 | 每个 Attachment 的第 1 行记为 t=0，Δt=0.5 s | 题面：相邻时间点 0.5 s | 时延以秒表示 | 是 |
| “总 CO₂/CO 排放”单位 | E=∫q dt，单位 m³ | 题面：浓度为瞬时体积流量 m³/s | 累积排放曲线 | 是 |
| 流量定义 | q_O2(t)=dV_O2/dt（m³/s），连续重建后求导 | 题面“oxygen-lance flow rate” | 时延分析输入 | 是 |
| 时延符号/基准 | τ>0 表示烟气滞后于氧信号 | 题面“lag behind” | Q2/Q3 对齐 | 是 |
| “10 炉测试”与无标签炉 | 9 炉定量验证，第 1 炉给出预测并单独说明 | 无标签无法算误差 | Q3 指标口径 | 是 |
| 模型组合方式 | 全局模型 + 分组专家 + 相似度加权集成，按炉次留一验证 | 题面要求“as a whole or by groups” | Q3 主模型 | 是 |

## 4. 初步方法与风险

| 小问 | 数据特征 | 可能模型族 | 最大风险 |
|---|---|---|---|
| Q1 | 3M 点/炉、16 位、尖峰+饱和、双波长网格 | 稳健 Hampel + 饱和掩膜；张量积三次样条/Savitzky–Golay；留点插值验证 | 把真实火焰闪烁当异常剔除；过度平滑发射谱线 |
| Q2 | 阶梯累积量、Δ=0.5s、烟气滞后、流量近似平台但有 0/9.4 变化 | PCHIP/单调样条+稳健平滑求导；滑动互相关估计时延；τ–q 反比拟合；质量平衡回归 | 阶梯量化造成伪流量；互相关受共趋势干扰；时延随窗口漂移 |
| Q3 | 2047 维强相关光谱、仅 9 炉标签、跨炉分布差异大 | 波段+PCA 特征；Ridge 基线；梯度提升树/核方法；留一炉次；分组/相似度集成；时延对齐消融 | 过拟合单炉；把氧流量当捷径；跨炉尺度漂移；延迟对齐泄漏 |

## 5. 提交与 AI

- 格式：APMCM 2026 英文主赛项；摘要页第 1 页、目录第 2 页；正文（含摘要/目录）≤25 页；
  每页 `Team # apmcm26304436 Page x of N`；附录含软件与全部源程序；全文英文（AI 中文声明除外）。
- 交付：`Bapmcm26304436.pdf`、支撑材料 `Bapmcm26304436fj.zip`、`AI工具使用详情.pdf`；
  承诺书需队员签名（本框架不生成）。
- **AI 使用：是**。工具：Claude Code（Anthropic，2026-11-26 使用）。
  用途：题意梳理、代码草稿、绘图与排版、语言润色、一致性检查。
  核心建模/推导/结果解释必须由队员复核并改写；正文用 `\aiassist` 标注，
  参考文献列 AI 条目，文末写使用说明，并生成 `AI工具使用详情.pdf`。
- 原创性：不复制任何其他文件夹/语料/往届论文的代码、文字或结果；全部由本题数据重新计算。

## 6. 时间预算（2026-11-26 起）

| 阶段 | 目标完成 | 备注 |
|---|---|---|
| P0/P1 | 11-26 晚 | 本文档 + model_plan |
| P2/P3 | 11-27 | 全流程代码、结果、敏感性 |
| P4 | 11-27 | 图表 |
| P5 | 11-28 | 英文论文 |
| P6/P7 | 11-29 | 审稿、编译、AI 合规、打包 |
