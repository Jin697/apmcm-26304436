# Independent Review — Round 1

Score: 65/100; verdict FAIL (five hard-fail findings, references/format below the 60% floor).

Main findings:
1. Q3 was not leakage-free: full-heat descriptors and endpoint-normalised time were tiled into the held-out heat; the delay constants used all nine heats including the test heat.
2. Q1's stated tensor-product spline was not implemented; the Hampel scale in Eq. (2) was local while the code used a per-wavelength global MAD.
3. Q2 reported only three CO2 bins; the CO high-flow bins (30.0 and 19.0 s) and CO2 0.0 s bins were omitted; the known-shift validation was not disclosed in the abstract.
4. Several validation claims were untraceable (Q1 threshold scan, Q2 mass-balance perturbation, ±16 s delay bias).
5. AI disclosure contradicted itself (paper said all AI text marked; four markers; AI details claimed independent core work while listing adopted core modelling).

Actions taken: the paper was substantially revised. Q3 was made causal (first-60-s descriptors, fixed V/3400 progress, t>=60 targets, fold-specific delay, no early-stopping split). Q1 now uses a genuine RectBivariateSpline surface, reports cross-grid and per-wavelength temporal R2, and a 27-run threshold scan. Q2 reports all five bins for both gases and the known-shift bias range. The AI statement and details PDF were corrected. See `review_round2.md`.
