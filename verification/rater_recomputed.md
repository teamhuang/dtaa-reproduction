# DTAA multi-rater agreement report (v11 full set)

- raters: 5 (R01, R02, R03, R04, R05); backgrounds: R01=神经外科主治医师, R02=神经介入科医师, R03=神经重症监护医师, R04=临床研究数据管理员, R05=流行病学与医学信息学研究者
- items rated: 114 (key: 114)
- bootstrap: 5000 item resamples, percentile 95% CI, seed 42
- primary statistics: Fleiss kappa and Krippendorff alpha (nominal) per dimension; dimensions are never pooled; no weighted kappa.

## D1 temporal availability

| Statistic | Value | 95% CI | n items |
| --- | --- | --- | --- |
| Fleiss kappa | 0.727 | [0.659, 0.786] | 114 |
| Krippendorff alpha (nominal) | 0.728 | [0.662, 0.787] | 114 |

| Rater | Cohen kappa vs key | Raw agreement | 95% CI | n |
| --- | --- | --- | --- | --- |
| R01 (神经外科主治医师) | 0.853 | 0.895 | [0.771, 0.926] | 114 |
| R02 (神经介入科医师) | 0.875 | 0.912 | [0.795, 0.943] | 114 |
| R03 (神经重症监护医师) | 0.861 | 0.904 | [0.776, 0.935] | 114 |
| R04 (临床研究数据管理员) | 0.826 | 0.877 | [0.735, 0.904] | 114 |
| R05 (流行病学与医学信息学研究者) | 0.826 | 0.877 | [0.737, 0.906] | 114 |

## D3 causal role

| Statistic | Value | 95% CI | n items |
| --- | --- | --- | --- |
| Fleiss kappa | 0.725 | [0.661, 0.783] | 114 |
| Krippendorff alpha (nominal) | 0.726 | [0.662, 0.784] | 114 |

| Rater | Cohen kappa vs key | Raw agreement | 95% CI | n |
| --- | --- | --- | --- | --- |
| R01 (神经外科主治医师) | 0.849 | 0.895 | [0.761, 0.925] | 114 |
| R02 (神经介入科医师) | 0.812 | 0.868 | [0.715, 0.894] | 114 |
| R03 (神经重症监护医师) | 0.825 | 0.877 | [0.737, 0.901] | 114 |
| R04 (临床研究数据管理员) | 0.838 | 0.886 | [0.753, 0.913] | 114 |
| R05 (流行病学与医学信息学研究者) | 0.923 | 0.947 | [0.857, 0.975] | 114 |

## D4 reproducibility

| Statistic | Value | 95% CI | n items |
| --- | --- | --- | --- |
| Fleiss kappa | 0.750 | [0.662, 0.827] | 114 |
| Krippendorff alpha (nominal) | 0.750 | [0.663, 0.829] | 114 |

| Rater | Cohen kappa vs key | Raw agreement | 95% CI | n |
| --- | --- | --- | --- | --- |
| R01 (神经外科主治医师) | 0.804 | 0.912 | [0.679, 0.908] | 114 |
| R02 (神经介入科医师) | 0.790 | 0.904 | [0.659, 0.899] | 114 |
| R03 (神经重症监护医师) | 0.847 | 0.930 | [0.739, 0.942] | 114 |
| R04 (临床研究数据管理员) | 0.922 | 0.965 | [0.836, 0.982] | 114 |
| R05 (流行病学与医学信息学研究者) | 0.922 | 0.965 | [0.834, 0.982] | 114 |

## Disputed items (D1 vs key) - for adjudication only

- V001: key=T1_post_decision; disagreeing: R03=T0_available, R04=T0_available; agreeing: R01=T1_post_decision, R02=T1_post_decision, R05=T1_post_decision
- V003: key=T1_post_decision; disagreeing: R04=outcome; agreeing: R01=T1_post_decision, R02=T1_post_decision, R03=T1_post_decision, R05=T1_post_decision
- V006: key=outcome; disagreeing: R01=T1_post_decision; agreeing: R02=outcome, R03=outcome, R04=outcome, R05=outcome
- V009: key=T1_post_decision; disagreeing: R02=T1_available, R03=timing_unclear; agreeing: R01=T1_post_decision, R04=T1_post_decision, R05=T1_post_decision
- V012: key=timing_unclear; disagreeing: R04=T1_post_decision; agreeing: R01=timing_unclear, R02=timing_unclear, R03=timing_unclear, R05=timing_unclear
- V013: key=timing_unclear; disagreeing: R02=T1_post_decision, R03=T0_available, R04=identifier; agreeing: R01=timing_unclear, R05=timing_unclear
- V014: key=T0_available; disagreeing: R02=outcome; agreeing: R01=T0_available, R03=T0_available, R04=T0_available, R05=T0_available
- V015: key=T1_post_decision; disagreeing: R05=T1_available; agreeing: R01=T1_post_decision, R02=T1_post_decision, R03=T1_post_decision, R04=T1_post_decision
- V021: key=T0_available; disagreeing: R04=identifier; agreeing: R01=T0_available, R02=T0_available, R03=T0_available, R05=T0_available
- V024: key=T0_available; disagreeing: R01=T1_available, R05=timing_unclear; agreeing: R02=T0_available, R03=T0_available, R04=T0_available
- V028: key=T0_available; disagreeing: R02=T1_available; agreeing: R01=T0_available, R03=T0_available, R04=T0_available, R05=T0_available
- V031: key=T1_post_decision; disagreeing: R03=T0_available; agreeing: R01=T1_post_decision, R02=T1_post_decision, R04=T1_post_decision, R05=T1_post_decision
- V036: key=identifier; disagreeing: R05=T0_available; agreeing: R01=identifier, R02=identifier, R03=identifier, R04=identifier
- V037: key=T1_post_decision; disagreeing: R02=T1_available; agreeing: R01=T1_post_decision, R03=T1_post_decision, R04=T1_post_decision, R05=T1_post_decision
- V040: key=timing_unclear; disagreeing: R05=identifier; agreeing: R01=timing_unclear, R02=timing_unclear, R03=timing_unclear, R04=timing_unclear
- V041: key=T0_available; disagreeing: R01=T1_post_decision; agreeing: R02=T0_available, R03=T0_available, R04=T0_available, R05=T0_available
- V042: key=exposure; disagreeing: R05=timing_unclear; agreeing: R01=exposure, R02=exposure, R03=exposure, R04=exposure
- V044: key=T0_available; disagreeing: R04=T1_available; agreeing: R01=T0_available, R02=T0_available, R03=T0_available, R05=T0_available
- V046: key=T0_available; disagreeing: R03=T1_available, R04=outcome; agreeing: R01=T0_available, R02=T0_available, R05=T0_available
- V047: key=identifier; disagreeing: R02=outcome, R03=outcome; agreeing: R01=identifier, R04=identifier, R05=identifier
- V048: key=T1_post_decision; disagreeing: R01=timing_unclear, R05=outcome; agreeing: R02=T1_post_decision, R03=T1_post_decision, R04=T1_post_decision
- V049: key=T0_available; disagreeing: R01=timing_unclear, R05=outcome; agreeing: R02=T0_available, R03=T0_available, R04=T0_available
- V050: key=T0_available; disagreeing: R02=outcome; agreeing: R01=T0_available, R03=T0_available, R04=T0_available, R05=T0_available
- V057: key=outcome; disagreeing: R04=T0_available; agreeing: R01=outcome, R02=outcome, R03=outcome, R05=outcome
- V061: key=T0_available; disagreeing: R01=outcome; agreeing: R02=T0_available, R03=T0_available, R04=T0_available, R05=T0_available
- V063: key=T0_available; disagreeing: R05=outcome; agreeing: R01=T0_available, R02=T0_available, R03=T0_available, R04=T0_available
- V069: key=T0_available; disagreeing: R04=T1_available, R05=T1_post_decision; agreeing: R01=T0_available, R02=T0_available, R03=T0_available
- V070: key=T1_post_decision; disagreeing: R01=T0_available; agreeing: R02=T1_post_decision, R03=T1_post_decision, R04=T1_post_decision, R05=T1_post_decision
- V082: key=outcome; disagreeing: R02=T0_available; agreeing: R01=outcome, R03=outcome, R04=outcome, R05=outcome
- V083: key=T0_available; disagreeing: R05=timing_unclear; agreeing: R01=T0_available, R02=T0_available, R03=T0_available, R04=T0_available
- V085: key=T0_available; disagreeing: R01=T1_available; agreeing: R02=T0_available, R03=T0_available, R04=T0_available, R05=T0_available
- V086: key=T0_available; disagreeing: R01=timing_unclear; agreeing: R02=T0_available, R03=T0_available, R04=T0_available, R05=T0_available
- V090: key=T0_available; disagreeing: R04=outcome; agreeing: R01=T0_available, R02=T0_available, R03=T0_available, R05=T0_available
- V092: key=T0_available; disagreeing: R05=T1_post_decision; agreeing: R01=T0_available, R02=T0_available, R03=T0_available, R04=T0_available
- V096: key=T0_available; disagreeing: R01=timing_unclear, R02=T1_post_decision; agreeing: R03=T0_available, R04=T0_available, R05=T0_available
- V097: key=outcome; disagreeing: R05=T1_post_decision; agreeing: R01=outcome, R02=outcome, R03=outcome, R04=outcome
- V098: key=outcome; disagreeing: R01=T1_post_decision; agreeing: R02=outcome, R03=outcome, R04=outcome, R05=outcome
- V101: key=T0_available; disagreeing: R03=T1_available; agreeing: R01=T0_available, R02=T0_available, R04=T0_available, R05=T0_available
- V103: key=T1_available; disagreeing: R01=T1_intra, R05=T1_post_decision; agreeing: R02=T1_available, R03=T1_available, R04=T1_available
- V104: key=outcome; disagreeing: R04=T1_post_decision; agreeing: R01=outcome, R02=outcome, R03=outcome, R05=outcome
- V105: key=T0_available; disagreeing: R03=timing_unclear; agreeing: R01=T0_available, R02=T0_available, R04=T0_available, R05=T0_available
- V106: key=timing_unclear; disagreeing: R03=T0_available; agreeing: R01=timing_unclear, R02=timing_unclear, R04=timing_unclear, R05=timing_unclear
- V107: key=T0_available; disagreeing: R02=outcome, R04=outcome, R05=outcome; agreeing: R01=T0_available, R03=T0_available
- V110: key=identifier; disagreeing: R04=outcome; agreeing: R01=identifier, R02=identifier, R03=identifier, R05=identifier
- V111: key=T0_available; disagreeing: R04=T1_post_decision; agreeing: R01=T0_available, R02=T0_available, R03=T0_available, R05=T0_available
- V112: key=T0_available; disagreeing: R03=T1_available; agreeing: R01=T0_available, R02=T0_available, R04=T0_available, R05=T0_available
- V114: key=outcome; disagreeing: R03=T1_post_decision; agreeing: R01=outcome, R02=outcome, R04=outcome, R05=outcome
