# 2026 APMCM Problem B — supporting materials

Run directory: `/Users/a/Desktop/Temporary/亚太杯/B2_apmcm26304436`
Paper: `submission/Bapmcm26304436.pdf` (70 pages total; 24 pages body incl. summary and contents)
AI details: `submission/AI工具使用详情.pdf`
Supporting materials: `submission/Bapmcm26304436fj.zip` (lean archive: code, results, figures, paper source, AI records)

## What is included

- `code/`: complete Python source. `run_all.py` reproduces everything from the official attachments.
- `results/`: all machine-generated numbers used in the paper (`key_numbers.json`, `q1_stats.json`, `q2/`, `q3/`, `tables/`). The large raw/clean spectral caches are excluded from the zip to keep it small; `code/q1_spectra.py` regenerates them from the official `xlsb` files.
- `figures/`: vector PDF and 300 dpi PNG for every figure.
- `paper/`: LaTeX source and main PDF.
- `reports/`: automated checks and AI usage records.
- `ai_usage.json`, `AI_USAGE.md`: structured AI-use log.

## Reproduce

1. Put the ten official `xlsb` attachments under `problem/Data/`.
2. From the run directory:
```bash
python code/run_all.py
```
The pipeline caches the raw arrays, performs Q1/Q2/Q3 modelling and regenerates the figures. Reported metrics are written to `results/`.

## Important before submission

- The team number `apmcm26304436` is written into `paper/preamble.tex` and the archive/PDF names. If the registration system reports a different number, change it and rebuild/repack.
- The team must independently verify the formulas, code and results, rewrite the key passages, and check every reference and AI interaction record. The framework output is a draft, not a substitute for the team's independent work.
- The raw data and the official problem statement are not redistributed in the lean zip; they are supplied by the contest.
