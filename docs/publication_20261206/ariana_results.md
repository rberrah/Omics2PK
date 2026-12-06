# ARIANA original-source clinical trough benchmark — 6 December 2026

**Executed, exploratory** — [run 47672528999](https://github.com/rberrah/Omics2PK/actions/runs/47672528999), job 146154714741, SHA 2dfd8e1ce0198b1527570069e992027bd5e71464. Protocol frozen at 3cf12cb61424decb2672429264fb9281a793944b before numeric outcomes were read. Source workbook published by Sarömba et al. (DOI 10.3389/fphar.2026.1812007), exact Git blob 8a489ec94cd9402d1c5540ae5cad7843a0cb3de9 and SHA256 7397b13e43cd546b93f83a20b2dc84b6d49e97633173d56711c39973beedfe37. All 47 source patients had complete cases. All five source correlations reproduced within tolerance. An independent in-memory JavaScript ZIP/XLSX reader and closed-form standardized ridge calculation reproduced the eight primary LOPO MAEs with maximum absolute difference 6.395e-14 ng/mL. No raw records stored or printed. [Aggregate JSON](ariana_results.json).

## Primary fixed arms
The target is raw measured metoprolol trough, not the drug metabolite ratio or dose-weighted concentration. Source clinical covariates: age, sex, log daily dose, CYP2D6 inhibitor use; PGx = source AS. Endogenous markers and trough were measured contemporaneously at steady dosing. All models use training-only standardization and fixed Ridge(alpha=1) of log trough, then exponentiation.

| Arm | MAE ng/mL | RMSE ng/mL | P20 % | MALE | Bias ng/mL |
|---|---:|---:|---:|---:|---:|
| geometric_mean | 58.663 | 101.606 | 10.64 | 0.886 | -32.039 |
| clinical | 51.207 | 86.946 | 8.51 | 0.758 | -22.349 |
| clinical_PGx | 47.453 | 80.071 | 12.77 | 0.689 | -20.041 |
| OH_solanidine_only | 66.537 | 127.772 | 14.89 | 0.827 | -15.561 |
| clinical_OH | 40.803 | 62.761 | 23.40 | 0.581 | -5.284 |
| clinical_PGx_OH | 42.889 | 70.315 | 19.15 | 0.592 | -4.381 |
| clinical_PGx_SSDA | 36.720 | 57.098 | 31.91 | 0.464 | -3.356 |
| clinical_PGx_mean | 42.322 | 75.074 | 25.53 | 0.516 | -0.668 |

Primary incremental OH contrast (clinical + AS + OH vs clinical + AS): delta MAE = -4.5637 ng/mL (-9.617%). RMSE and P20 improve. 199 within-dose/sex-stratum permutations: empirical one-sided p = 0.010; null delta quantiles [-2.688, 0.746, 4.085] ng/mL. This is diagnostic only: shuffling disrupts marker dependence on PGx, age and inhibitor status, and does not provide an exact conditional p value. Refit bootstrap: 199/199 successes, delta quantiles [-16.157, +3.798, +601.521] ng/mL. The large upper tail and positive median indicate marked resampling instability. No favorable interval claim. The resampling quantiles are descriptive, not calibrated external risk intervals. No selective trimming or exclusion was applied.

Primary MAE reductions persist with raw-response Ridge (-7.35%) and log-response OLS (-6.18%). However raw-response models can produce clipped zero predictions, and their MALE is highly sensitive to the 1e-12 numerical floor; this is a limitation rather than an interpretable improvement. The raw-response intercept-only arm is the arithmetic mean despite the historical output key geometric_mean. Secondary SSDA and mean-marker arms show MAE reductions of -22.62% and -10.81% vs clinical+PGx. They were prespecified secondary point-estimate comparisons, not independently confirmed or tested by the primary bootstrap/permutation. Do not select the best arm as primary. Clinical+OH without AS gives a lower point MAE than clinical+AS+OH; this is consistent with redundancy, but cannot demonstrate that genotype is useless. OH alone is worse than the mean in raw MAE. The absolute P20 remains low even for SSDA.

## Interpretation and limits
**Verdict: favorable exploratory signal, not established predictive superiority.** A genuinely targeted biochemical phenotype can add useful information to clinical and PGx predictors in this cohort under fixed LOPO models, but the refit bootstrap does not establish a robust population gain. Comparison with metformin and midazolam suggests a hypothesis of mechanistic targeting; it does not isolate a causal effect of targeted vs untargeted measurement because drugs, outcomes, cohorts and designs differ.

The 47 patients have a stable regimen, one sampled concentration and contemporaneous biomarkers, no dense concentration-time curves, no AUC or CL, no prospective initial-dose prediction, no independent test cohort. The original paper already reported regression and correlation, including trough results; novelty of this reanalysis is limited to fixed held-person-out incremental comparison and diagnostic uncertainty. Raw data were author-linked but no repository license was detected; reuse rights for manuscript and source attribution require author review. No raw redistribution.

## Post hoc instability diagnosis (6 December 2026)

[Diagnostic run 47678945053](https://github.com/rberrah/Omics2PK/actions/runs/47678945053), exact source and 199 original bootstrap resamples reproduced, including MAE delta quantiles to numerical tolerance; [aggregate JSON](ariana_bootstrap_diagnostic.json). No model, source row or primary criterion was changed.

| Diagnostic | Result |
|---|---:|
| Refit bootstrap fraction with lower MAE | 38.69% |
| Refit bootstrap fraction with lower MALE | 82.41% |
| Delta MALE quantiles (2.5th / median / 97.5th) | -0.2208 / -0.0741 / +0.0966 |
| Median maximum held-out standardized predictor distance: upper delta-MAE decile | 8.55 |
| Same distance, other resamples | 5.01 |
| Pearson r of log1p(max(delta MAE,0)) with maximum standardized distance | 0.735 |
| Nested leave-one-person-deleted sensitivity, n=47 deletions | 93.62% lower MAE |
| Relative delta MAE deletion quantiles | -15.06% / -10.06% / +4.90% |
| Delta MALE deletion quantiles | -0.1120 / -0.0961 / -0.0706 |

The maximum standardized distance is the largest absolute held-out z-score across all predictors and held-out folds of the augmented model within one resample; it is not a Mahalanobis distance or an individual-level clinical threshold. The upper decile is an outcome-defined diagnostic partition, not a population subgroup. All original resamples had at least one augmented test vector outside a training feature range. The association of large positive errors with distance is consistent with extrapolation and exponential back-transformation amplifying errors, but does not identify a causal predictor or prove a single source of instability. The more favorable MALE sensitivity does not replace the primary MAE or establish external benefit. The deleted-person analyses overlap and are not independent replications; no person or bootstrap resample was removed from the reported primary analysis. No further tuning on ARIANA is warranted.

## Decision
Retain the primary and secondary outcomes (positive and uncertain) without altering the metformin conclusions or recoding the study as external validation. ARIANA is a third clinical dataset, a different endpoint and a targeted marker. No more parameter or score optimization on the same people. A future study with independent prospective outcomes could test the prespecified CYP2D6 phenotype.
