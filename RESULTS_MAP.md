# Result to evidence map

| Result | Executable source | Input | Verification status |
| --- | --- | --- | --- |
| Constructed S1–S4 tests and anchor arithmetic | `test_benchmark.py`, `test_regressions.py` | Fixed annotated fixtures | Executed; software verification only |
| Agreement-statistic edge cases | `test_agreement.py` | Hand-calculated small matrices | Executed |
| 446 papers; 167 reporting timing; 131 papers and 1,224 predictors | `reproduce_summaries.py` | `data/archive` | Counts and intervals recomputed; screening judgments not independently re-reviewed |
| ST2 T/R/C counts including NA | `verify_archive.py` | `data/archive/variable_registry.csv` | Recomputed; 6 EARLYDRAIN and 1 coiling entry are NA for T/C |
| Five-rater Fleiss/alpha/per-rater Cohen and CIs | `multi_rater_agreement.py` | Five forms and key; 5,000 resamples, seed 42 | All 21 archived rows match at reported precision |
| Group kappas, matrices, disagreement list and consensus alternatives | `rater_details.py` | Same forms; explicit group map in script | Recomputed; ties require disclosed handling |
| CTU 4,784/4,830 pooled agreement | `verify_archive.py` | Archived recording-level availability table | Recomputed 0.990476; not waveform re-extraction |
| CTU original header crosscheck and feature computability | Historical `make_experiment_C.py` | Raw headers, outcomes_raw.csv and features_windows.csv | Raw headers/feature matrices and extractor not bundled; historical output only |
| CTU W1/W2/W3 predictive AUC and MESI | No complete producing pipeline supplied | Raw traces, fold assignments, predictions | Not rerun; not reproduced by Experiment C |
| EARLYDRAIN randomized contrast | `reproduce_summaries.py` | Archived event counts | RR and Wald interval recomputed |
| EARLYDRAIN Pre16/Post24, 500 bootstrap draws, 10 seeds | No complete producing pipeline supplied | Required patient data, covariate definitions and per-run outputs | Not rerun; detailed outputs absent from supplied package |
| Coiling and familial refits | No complete producing pipeline supplied | Required cohort data and model outputs | Not rerun |
| 77-scenario causal simulation | `reproduce_summaries.py` reads `simulation_bias_results.json` | Archived aggregate scenario outputs | Aggregate summaries only; 600 replicates per cell not rerun |
| Experiment B 14-variable battery / repeated 30-pass counts | Historical `make_dtaa_validation_sim.py` | Hard-coded annotations | Not independent classification validation; historical T1 result superseded |
| Sepsis reconstruction | Historical `make_sepsis_audit.py`, `make_sepsis_ext.py` | GEO matrices plus probe2sym.json | Source reviewed; no end-to-end rerun, methodological issues documented |

The originally cited commit `b289320` did not contain the newly supplied
Experiment B/C, multi-rater or sepsis sources. The current commit adds those
sources with explicit evidence boundaries; it does not retroactively make the
old availability statement correct.
