# Historical analysis sources

These four files are copied without modification from the supplied v11 release
package. They document how historical claims were produced; they are **not a
validated reproduction pipeline**. Do not run them as the supported quick start.
They contain original absolute `/workspace` and `/mnt` paths.

| Source | Known limitations |
| --- | --- |
| `make_dtaa_validation_sim.py` | Repeats fixed annotations with different IDs; no random values or seed 20261207 are used. Mapping is a check of encoded rules. Thirty identical repetitions do not support independent binomial sensitivity estimates. Its T1 assertion treats unshared and uncertain values as future values, contradicting the intended definitions. It is incompatible with the corrected core by design. |
| `make_experiment_C.py` | Reads `features_windows.csv` and `outcomes_raw.csv`; does not extract waveform features. Those input matrices and their extractor are absent from the supplied package. It uses a >30-minute restriction for W2. Header agreement is against a prior extraction of the same source. The overall field is an unweighted cell mean; `verify_archive.py` separately computes pooled agreement from archived recording-level outputs. |
| `make_sepsis_audit.py` | Needs four GEO series matrices and a frozen `probe2sym.json`, not supplied here. Whole-series z-scoring precedes folds; the DEG difference is in standardized units, not log2 fold change. There is one CV loop, no inner model-selection loop. Quantiles of 25 fold AUCs are not a confidence interval. Full-training feature selection alone does not leak external labels into an external test. |
| `make_sepsis_ext.py` | Requires the same unavailable inputs and uses evaluation-series normalization. Estimates are reconstruction-specific, not exact reproduction of the retracted model. |

No historical values have been silently regenerated or replaced with new
analyses. Repairing these analyses requires raw/derived inputs, frozen mappings,
appropriate resampling and a fresh manuscript-wide numerical update.
