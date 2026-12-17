# Independent Review — Round 2

Score: 81/100; verdict FAIL (below 85; one remaining hard fail). All dimensions above 60%.

Remaining hard fail and must-fix items:
1. Q3 paper–code mismatch: paper said 220 trees/early stopping while code used 200 fixed iterations; B1 description mentioned descriptors that the code does not use; appendix docstring still said w=0.60 and B2+B3.
2. Q1 sensitivity flagged-fraction range 0.50–0.70% did not match the file (0.494–0.654%); "six heats above 0.6" should be seven; Eq. (3) used an undefined sigma_ij.
3. Q3 Table 6 values were rounded inconsistently (2-dp padding vs 3-dp).
4. Q2 still contained one over-general statement about high-flow windows and "supports the same ordering"; the ±20% delay sweep was described as a calibrated uncertainty.
5. Q3 "accurate enough for endpoint control" was unsupported; the MAPE window was not stated.
6. Duplicate References heading; Assumption A2 said 3394 m3 instead of 3391; appendix omitted plot_helpers.py; AI details had a tense/status contradiction.
7. Team number is a sample placeholder.

Final actions after this review:
- HGB text and appendix now say 200 fixed iterations, no early stopping; B1 descriptors removed; appendix docstring updated to w=0.50, B2+B0, delay floor 5 s.
- Q1 range corrected to 0.494–0.654%, seven heats, sigma_j.
- Q3 table regenerated at 3-dp from `loho_results.json`.
- Q2 claims narrowed; ±20% explicitly labelled a robustness sweep; onset statement limited to the high-flow heat.
- Q3 endpoint claim softened; MAPE window (t>=60 s) stated.
- Duplicate References heading removed; A2 corrected to 3391 m3; plot_helpers.py added to appendix; AI-details statement made internally consistent.
- Final Q3 values: LOHO 0.659/0.837; cumulative MAPE 6.77%/10.08%; ablations 0.589→0.579, 0.809→0.817, spectra-only −0.136/0.580.

A third human/independent review is still recommended before submission, particularly for the AI core-work declaration and the placeholder team number. Final automated check: PASS, 0 hard failures, body 24/25 pages.
