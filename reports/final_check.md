# Final Check — 2026-B / B2_apmcm26304436

Date: 2026-11-29
Run: `/Users/a/Desktop/Temporary/亚太杯/B2_apmcm26304436`

## Deliverables

| Item | Path | Status |
|---|---|---|
| Paper PDF | `submission/Bapmcm26304436.pdf` | 70 pages total, 24 body pages (incl. summary + contents) |
| AI tool details PDF | `submission/AI工具使用详情.pdf` | 4 pages, six interaction records (AI-1 … AI-6) |
| Supporting materials | `submission/Bapmcm26304436fj.zip` | lean archive: code, results, figures, paper source, AI records |
| Commitment letter | `Bapmcm26304436cns.pdf` | **not generated**; team must sign |
| Team number | `apmcm26304436` | confirmed in the preamble, headers and file names |

## Automated checks

- `check_paper.py --final`: PASS, 0 hard failures.
- Body pages: 24 / 25; appendix 46 pages.
- Abstract on page 1; contents on page 2; body starts page 3.
- Every page has `Team # apmcm26304436 Page x of N`.
- 9 figures, 8 tables, 11 citations; 44 key numbers all found.
- AI markers: 9; AI-details PDF includes the 2026-11-29 optimization record.
- Appendix contains environment, commands and source listings.

## Key changes in the 2026-11-29 optimization

- Q1: added a 7×5 median pre-filter before separable SG. This suppresses residual hot
  pixels and short frame dropouts that made the cubic polynomial undershoot and clip
  to zero, producing zero walls in the 3-D surfaces. Blocked hold-out now repeats the
  draw 20 times: cross-grid R² 0.978–0.997, temporal R² 0.928–0.993, cubic over
  linear RMSE improvement 34.9–51.5% in every heat.
- Q2: added a response-onset delay τ_on(f=5%), its fraction sensitivity, and a
  descriptive power-law fit with a heat-level bootstrap interval. Windowed delay is
  retained for the flow-effect sign and Q3 alignment; the known-shift bias remains
  −24.5 to +37.0 s.
- Q3: added pooled R² alongside the per-heat mean, and full/ no-spectra / spectra-only
  ablations for both HGB and the combined model. Combined LOHO R² is now 0.674/0.849
  (pooled 0.720/0.864); cumulative MAPE 6.12%/10.08%.
- Not adopted: the reference paper's claim that Attachment 5 is sampled at 1.0 s.
  The raw cumulative-oxygen increments and CO₂/CO magnitudes identify 6C02057 as a
  genuinely high-flow, 0.5 s-sampled short heat.

## Known warnings / risks

- Chinese statement appears after the references; this is the official AI exception.
- Q3 6C02057 CO₂ R² remains 0.27 (extrapolation to a single high-flow heat).
- Onset-law exponent bootstrap interval includes zero; reported as descriptive.
- Hold-out R² is computed on the cleaned grid; it measures interpolation fidelity,
  not raw-noise removal. The independent spike-recall test covers outlier removal.
- References must be re-verified by the team; the AI interaction records must be
  checked for accuracy. If the registration system reports a different team number,
  update `paper/preamble.tex` and repack.
- The paper is an AI-assisted draft; the team must independently verify and rewrite
  key passages (official core-work requirement).

## Reproduction

```bash
cd /Users/a/Desktop/Temporary/亚太杯/B2_apmcm26304436
python code/run_all.py
```

Raw xlsb files are expected in `problem/Data/`; the large caches are not included
in the zip.
