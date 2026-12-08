# DTAA analysis and verification

Code and archived analysis inputs for *Auditing predictor availability at the
point of clinical decision making*. This repository provides audit arithmetic,
constructed software tests and verification of archived summaries and ratings.
It does **not** provide end-to-end reproduction of every manuscript result.

The 2026-12-08 review corrected anchor-dependent index calculations and added
inputs and executable verification. See [changes](CHANGELOG.md),
[result coverage](RESULTS_MAP.md) and [source provenance](PROVENANCE.md).
Historical annotations and model estimates are preserved as historical inputs;
their inclusion does not certify their clinical interpretation.

## Quick start

Python 3.11 or later; no GPU. From the repository root:

```sh
python -m pip install -r requirements.txt
python test_benchmark.py
python -m unittest test_regressions test_agreement -v
python reproduce_summaries.py --archive data/archive
python verify_archive.py
python multi_rater_agreement.py --forms "data/rater_study/form_R*.csv" --key data/rater_study/answer_key_withheld_full_v11.csv --out verification/rater_recomputed.csv --report verification/rater_recomputed.md
python rater_details.py
```

The seven original benchmark tests and 19 regression/statistical tests pass.
They verify software behavior, not independent clinical classification accuracy.
The supported verification environment is recorded in
`verification/environment.json`. Historical raw-data scripts require additional
dependencies and inputs and are not covered by this quick start.

## Scope of the corrected audit core

`dtaa_audit` consumes **already annotated specifications**. It does not infer
timing, clinical accessibility or causal roles from clinical records. DAI uses
eligible candidate predictors; PAVR and PUR use eligible predictors marked
`in_model=1`. PAVR counts known post-anchor values from temporal status, including
mediators and outcome-descendant predictors. PUR counts uncertain timing; it is
never added to PAVR. Outcomes and identifiers are excluded from predictor
denominators; excluded model entries are counted in the output.

For compatibility, T1 explicitly assumes that late results have returned and
become accessible. This is a scenario assumption, not an inferred clinical
event. `clinically_accessible_T1` can override access without changing temporal
existence. Unshared pre-decision values remain temporally available, and sharing
stays a separate layer. Use an explicit anchor-specific specification for real
audits, especially windowed features; arbitrary later anchors are not inferred.

## Literature and registry summaries

The archive reproduces 925 deduplicated records, 446 included papers,
167/446 reporting timing or a decision point, and 131 extractable papers with
1,224 predictors. The final era is labelled **2023–2026**, preserving recorded
issue years. PubMed metadata checked on 2026-12-08 confirm 2025 electronic
publication dates for all eleven 2026-issue papers; see
`data/pubmed_date_check.json`. `[PDAT]` covers publication dates, not exclusively
electronic dates.

Registry counts explicitly retain `NA` separately from `U`. Diabetes admission
and discharge summaries concern candidate features, because no readmission model
was fitted. Both archived discharge annotations (DAI_C 46/47) and the stricter
timing sensitivity (37/47) are reported; neither assumption is silently substituted
for the other. The archived UCI CTG classification is unresolved: whole-trace
summary values cannot establish early-window availability or performance.

## Rater calculations and provenance

The five 114-item forms reproduce dimension-specific Fleiss kappa
0.727, 0.725 and 0.750, including the archived 5,000-resample intervals. The
authors confirmed these are human-completed forms and that earlier filenames
containing `simulated` were naming errors. This is an author-provided provenance
statement; recomputing agreement does not independently verify recruitment,
blinding, reference freezing or decision-point selection.

`rater_details.py` also exports confusion matrices, all disagreements, explicitly
defined clinician/nonclinician groups and consensus sensitivities. D3 has three
2–2–1 ties and D4 one. The previously reported consensus kappas are obtained by
lexicographic tie-breaking, which is a computational rule, not an absolute
majority or clinical adjudication. The output also reports unique-plurality
results with ties excluded and the resulting denominators. These sensitivity
results are not replacements for the primary Fleiss analysis.

The reference key is public for verification. Do not reuse this public set as a
new blinded study without designing a fresh holdout set.

## Historical results requiring further work

`historical_scripts/` contains unmodified supplied sources with an explicit
limitations note. The old classification battery repeats fixed annotations,
not independent random datasets. Its reported Wilson intervals do not establish
classification sensitivity. The CTU script reads precomputed features and lacks
the waveform extractor and feature matrices. The sepsis scripts require a
frozen probe map and raw matrices, standardize whole series before folds, and
do not implement nested model selection. Their fold quantiles are not confidence
intervals. Cohort DML seed/bootstrap outputs and complete model refits remain
unavailable in this package. See [RESULTS_MAP.md](RESULTS_MAP.md).
