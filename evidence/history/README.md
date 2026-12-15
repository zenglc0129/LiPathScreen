# Historical aggregate checks

From the release root, run `python -B scripts/historical_crosscheck.py`. The command uses Python's standard library and prints its results as JSON. Run `python -B scripts/replay_risks.py` to recompute the later 5,000-draw host intervals in Table I from the released paired scalars.

| File | Contents and use |
|---|---|
| `historical_outcomes.json` | Registered partition counts, successful three-model profiles, fitted training support, original screening and conditional-classification decisions, calibration and test coverage, and replay comparisons. The fixed-threshold Table I checks also use the released median-error and common-sign summaries. |
| `agreement_support.csv` | Event and host counts in the original low-spread strata for training, development and test. These counts establish H1 class support and the training prevalence used for the constant Brier predictor. |
| `replay_seeds.csv` | One test aggregate per policy, seed and acquisition budget. The 60 rows reproduce the means at 32, 64 and 128 labels, the normalized trapezoidal areas, their dispersion across five seeds and the point differences in Table S9. |
| `provenance.json` | SHA-256 of each of the three local numerical inputs, the public R49 history receipt, the earlier archive, and the nine source aggregates. Each source entry includes its extraction method. |

For Table S1, the metadata correction distinguishes 237 registered training hosts from 236 fitted hosts. The cohort, signed counts and class-support fields originate in the R48 denominator audit, the original development-profile receipt, the test scoring summaries and the training metadata correction. The original acceptance criteria supply the class minima, thresholds and replay budgets. R48's negative-result audit supplies the archived screening ceilings, radii and replay intervals.

At the registered B screening threshold, the baseline's false fraction sets the ceiling. The matched-shortlist sensitivity uses the baseline's false fraction among the same number of selected events. The checker evaluates both. For calibration it recomputes the finite-sample rank and the event and simultaneous-host coverage fractions from their numerators and denominators. The package contains the saved radii. Recovering the original calibration order statistic would require the individual calibration scores, which were transient.

The original H2 and H3 confidence limits use 2,000 paired test-host draws. The replay seeds stay fixed across those draws. The per-seed aggregate MAEs reproduce the point estimates in Table S9. Its fixed-control intervals and the separate best-control-within-draw interval come from the historical audit. Regenerating those limits would require the per-host losses. This release supports aggregate replay and validation of the archived outcomes. Training, calibration fitting and label acquisition were performed in the original study.
