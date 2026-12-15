# Omics2PK — complete supporting information

Author-review version | 15 December 2026 | Exploratory original research | Provisional target: Pharmacology Research & Perspectives

This consolidated supplement reproduces Tables S1–S15 (including lettered subtables), Methods S1–S4, and links to the original source-qualified aggregate outputs and code. Main Tables 1–2 are included in the manuscript. Historical comparisons and follow-ups use different folds where specified; no pooled risk estimate across heterogeneous endpoints or independence assumption is justified. No subject-level data are redistributed.

## Table S1. Historical contrasts
[41 original matched-unit comparisons](aggregate_contrasts.csv), raw endpoint-specific MAEs and descriptive intervals, source and comparator definitions. This is the original frozen inventory, not the complete revised manuscript evidence inventory.

## Table S2. Original clinical robustness
[Metformin results](metformin_robustness_results.json), [ARIANA original results](ariana_results.json), [ARIANA instability diagnostic](ariana_bootstrap_diagnostic.json). The original primary OH comparison is unchanged.

## Table S3. EPA targeting
[Revision results and full table](revision_results_20261207.md) and [all eight individual transcript comparator scores and uncertainty](revision_epa_results.json), common n92; 99.375% paired-loss descriptive intervals (not fully refitted). Wrong-gene comparators can be informative due to shared regulation.

## Table S4A. Human Liver Cohort — historical source, fixed Ridge

Source: [HLC original report](../HLC_ORIGINAL_400_LIVER_CYP_RNA_GENOTYPE_RESULTS_20261018.md). Original matched private files previously executed, no fresh run on private bytes in this revision. Activity in source numerical units, source physical units require confirmation. Target-RNA increment intervals are descriptive 99.5% paired-loss, not refitted. Same study donors across endpoints; not ten independent studies.

| Measured activity | n | Age+sex MAE | + matching RNA MAE | + broad panel MAE | Target − baseline interval |
|---|---:|---:|---:|---:|---|
| CYP1A2 | 397 | 477.107 | 399.395 | 554.614 | [-113.245, -44.562] |
| CYP2A6 | 396 | 627.885 | 557.330 | 584.425 | [-110.415, -28.594] |
| CYP2B6 | 397 | 234.057 | 206.682 | 231.987 | [-42.034, -12.299] |
| CYP2C8 | 387 | 58.848 | 49.797 | 51.936 | [-12.301, -5.417] |
| CYP2C9 | 397 | 272.456 | 244.353 | 250.047 | [-44.931, -12.455] |
| CYP2C19 | 397 | 46.342 | 43.838 | 41.937 | [-4.462, -0.342] |
| CYP2D6 | 396 | 115.655 | 98.380 | 103.049 | [-28.123, -6.933] |
| CYP2E1 | 397 | 1281.911 | 1234.069 | 2899.692 | [-99.409, +4.543] |
| CYP3A4 midazolam | 396 | 851.109 | 719.247 | 733.487 | [-188.052, -80.654] |
| CYP3A4 testosterone | 396 | 3571.417 | 3144.195 | 3206.573 | [-625.198, -241.424] |

## Table S4B. Targeted vs whole transcriptome PCA8, historical

| Assay | n | + target probes | + PCA8 | + both |
|---|---:|---:|---:|---:|
| CYP1A2 | 397 | 399.395 | 430.359 | 399.753 |
| CYP2C9 | 397 | 244.353 | 245.010 | 242.664 |
| CYP2D6 | 396 | 98.380 | 113.015 | 96.098 |
| CYP3A4 midazolam | 396 | 719.247 | 814.962 | 705.895 |
| CYP3A4 testosterone | 396 | 3144.195 | 3466.780 | 3057.984 |

## Table S4C. Limited matched SNP subset, historical

| Assay | n | Age+sex | + RNA | + SNP | + RNA and SNP |
|---|---:|---:|---:|---:|---:|
| CYP3A4 midazolam | 171 | 706.771 | 641.842 | 697.803 | 641.836 |
| CYP3A4 testosterone | 171 | 3452.323 | 3188.553 | 3453.227 | 3176.100 |
| CYP2C9 | 172 | 182.367 | 172.270 | 183.260 | 173.455 |

Fixed SNP calls (rs776746 or rs1799853) are limited, not full PGx. RNA alone vs SNP alone are alternative arms; RNA+SNP vs SNP directly addresses incremental RNA beyond the limited genotype. Fixed XGBoost sensitivity and negative controls are in the original HLC report. HLC and EPA potential source donor overlap is unknown. All measures are in-vitro functional activity.

## Table S5. ARIANA body size and secondary uncertainty
[Complete revision table](revision_results_20261207.md) and [aggregate JSON](revision_ariana_results.json). Same n47; no independent prospective or clinical utility validation.

**Absolute clinical accuracy (body-weight-adjusted models, historical leave-one-person-out):** P20 is the proportion with absolute prediction error divided by observed trough ≤0.20; the threshold is descriptive, not a therapeutic acceptance criterion. Source: `revision_ariana_results.json`, metrics.weight.metrics; all arms use the same 47 people.

| Model | Raw MAE (ng/mL) | P20 (%) | Within 20% (n/47) |
|---|---:|---:|---:|
| Clinical + AS + weight | 47.92 | 12.77 | 6 |
| + OH (primary marker) | 43.13 | 19.15 | 9 |
| + SSDA (secondary marker) | 36.89 | 34.04 | 16 |

Source study Sarömba et al. (doi:10.3389/fphar.2026.1812007) reports semi-quantitative SSDA without an analytical standard, no NFIB rs28379954 genotyping and no discernment of CYP2D6/CYP2D7 hybrids. Copy number variation was assessed; do not describe the genotype comparator as entirely uncharacterized. The observed gains do not isolate non-genetic information from incomplete genotype characterization. No primary switch.

## Table S6. Ancillary pharmacodynamic context (excluded from main PK claims)

NCI60 (47 cross-study matched cell-line identities): tumor-adjusted RNA PCA MAE 0.334666 vs RNA+metabolite PCA 0.351537 (+5.04%); paired-line descriptive delta interval [+0.00611,+0.02858]. Without tumor adjustment RNA 0.308916 vs joint 0.318915 (+3.24%), interval [-0.00190,+0.02220]. Different biological evidence level; not measured PK. [Source report](../RESULTS_NCI60_TWOOMICS_20261016.md).

RACE/CaPS (225 unique matched patients): baseline dual-platform metabolomics and 90-day outcome, not systemic drug PK. Retained positive and negative outcomes; two metabolomic assays rather than distinct omics classes. Fixed same folds and clinical/treatment reference.

| Model | AUROC | Brier | Log loss |
|---|---:|---:|---:|
| Clinical + assigned treatment | 0.724037 | 0.215019 | 0.624823 |
| + LCMS PCA3 | 0.742746 | 0.206803 | 0.603147 |
| + NMR PCA3 | 0.763755 | 0.199114 | 0.591150 |
| + both | 0.759553 | 0.199573 | 0.588787 |
| + both × treatment interactions | 0.744094 | 0.207318 | 0.610574 |

See [source report](../CAPS_RACE_PUBLIC_ORIGINAL_PD_BENCHMARK_20261018.md); no causal treatment heterogeneity inferred.

## Methods S1
[Source-family eligibility and dependency audit](source_selection_audit_20261207.md), [fixed revision protocol](revision_protocol_20261207.md), [clinical reporting audit](tripod_ai_audit.md). Historical study contracts, original source hashes and scripts linked in source reports. Clinical outcomes and assay activity must not be pooled as comparable estimates.

## Table S7. Clinical same-person renal marker comparison
Successful original-source run [47806321552](https://github.com/rberrah/Omics2PK/actions/runs/47806321552), job 146585065989. Both endpoints n32; all arms same complete people; no individual values exported. MAE in original numeric source units.

| Outcome | n | Clinical | + PCA1 | + PCA2 | + PCA3 | + creatinine | + creatinine and urea | markers only |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| AUC | 32 | 2826.05 | 2911.47 | 2990.19 | 2821.30 | 2401.36 | 2419.10 | 2136.32 |
| Renal CL | 32 | 115.11 | 118.60 | 122.19 | 118.09 | 104.99 | 111.10 | 113.78 |

| Endpoint | Creatinine vs PCA1 relative delta | Two markers vs PCA2 relative delta | 199-refit quantiles target − PCA1 (2.5 / 50 / 97.5%) | Target − clinical |
|---|---:|---:|---|---|
| AUC | -17.52% | -19.10% | -1274.86 / -342.57 / 212.49 | -1013.73 / -282.43 / 285.54 |
| Renal CL | -11.48% | -9.08% | -39.26 / -7.79 / 12.44 | -32.32 / -2.92 / 11.72 |

All refits completed. No superiority established, no transporter-specific activity inferred. Full MAE/RMSE/P20/MALE/bias and provenance in [JSON](revision_rotroff_targeting.json); [source schema](revision_rotroff_schema.json). Creatinine and urea are named GC-TOF predose intensity features, not the unqualified serum creatinine field. No independent predose clinical kidney-function measure or transporter genotype was qualified. The historical global-PCA result is unchanged; follow-up uses full SVD and final design scaling.


## Table S8. Final dimension-matched PLS1 score comparison

Fixed protocol [round3_protocol.md](round3_protocol.md); [executed results and schema checks](round3_results.md). Same donors and train-only transformations; prior target/PCA1 MAEs reproduced. EPA descriptive 99.375% paired-loss raw delta ranges; metformin 199 donor-refitted descriptive delta ranges. Negative delta favors targeted feature. Not calibrated external-risk intervals.

| Assay | n | Baseline MAE | Target MAE | PCA1 MAE | PLS1 MAE | Target vs PLS1 (%) | Raw delta range |
|---|---:|---:|---:|---:|---:|---:|---|
| CYP1A2 | 92 | 30.64 | 25.91 | 29.88 | 29.14 | -11.08 | -5.8948 to -0.7792 |
| CYP2B6 | 92 | 60.17 | 46.98 | 50.80 | 49.72 | -5.52 | -8.1578 to 2.2506 |
| CYP2C9 | 92 | 614.18 | 591.44 | 580.57 | 576.76 | 2.55 | -10.8718 to 40.1381 |
| CYP2C19 | 92 | 70.05 | 69.22 | 70.39 | 76.79 | -9.86 | -15.8074 to -0.3603 |
| CYP2D6 | 92 | 139.49 | 116.72 | 137.01 | 130.67 | -10.68 | -28.7281 to 0.0062 |
| CYP2E1 | 92 | 987.85 | 979.31 | 956.36 | 954.80 | 2.57 | -60.8677 to 109.3073 |
| CYP3A4 | 92 | 2063.09 | 1747.03 | 1894.15 | 1838.43 | -4.97 | -233.6622 to 55.1464 |
| CYP4A11 | 92 | 616.75 | 605.18 | 587.45 | 584.12 | 3.60 | -22.9208 to 61.1017 |
| Metformin AUC | 32 | 2826.05 | 2401.36 | 2911.47 | 2712.29 | -11.46 | -1083.09 to 550.06 |
| Metformin CLr | 32 | 115.11 | 104.99 | 118.60 | 157.69 | -33.42 | -105.44 to 3.21 |

Figures [S1 EPA](figures/figureS1_supervised_EPA.svg) and [S2 metformin](figures/figureS2_supervised_metformin.svg). Full machine-readable [EPA](round3_epa_results.json) and [Rotroff](round3_rotroff_results.json). All 199 refits per clinical endpoint succeeded. The two metformin refit ranges cross zero. The EPA CYP2D6 upper bound is +0.0062, not zero. PLS1 is an endpoint-supervised score fitted on training-only molecular features, followed by the same ridge estimator; not pure PLS regression. Source schema: CYP2C8 activity has 75 numeric values in Figure 2 but no matched transcript header in Table 3. Rotroff A/B/C each have 33 x 384 finite cells; upstream imputation is unverified. Different EPA and HLC procurement pathways do not establish donor independence.

## Table S9. Final source provenance, units and reuse

See [final source and editorial audit](final_source_and_editorial_audit_20261208.md) and [executed aggregate check](final_source_units_audit.json). Metformin AUC ng·h/mL and CLr mL/min confirmed on 32/32 rows. Jarmusch metadata scale remains unverified. Full source bibliography: [22 references](references_20261208.md). No historical result modified.

## Table S10A. EPA: matrix of specificity comparisons

Relative MAE change (%) vs age/sex, same 92 donors. Rows: measured enzyme activity; columns: candidate transcript. Negative values denote better predictions. Shared donors and genes; no significance test treating 64 comparisons as independent.

| Activity | CYP1A2 | CYP2B6 | CYP2C9 | CYP2C19 | CYP2D6 | CYP2E1 | CYP3A4 | CYP4A11 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| CYP1A2 | -15.45 | -2.66 | -1.47 | -3.15 | 1.67 | 1.66 | -1.23 | 0.89 |
| CYP2B6 | -4.77 | -21.93 | -12.01 | -15.38 | 0.07 | -0.87 | -12.57 | -3.14 |
| CYP2C9 | -7.05 | -2.08 | -3.70 | -7.00 | 0.74 | 0.78 | -4.33 | -0.38 |
| CYP2C19 | -0.87 | 0.46 | 0.96 | -1.19 | 1.48 | 1.88 | 0.67 | 1.13 |
| CYP2D6 | 1.27 | -0.07 | -1.33 | -0.00 | -16.32 | 0.39 | 2.28 | 1.94 |
| CYP2E1 | -1.05 | -3.55 | -4.35 | -3.75 | 0.83 | -0.86 | -0.13 | 0.25 |
| CYP3A4 | -6.05 | -11.02 | -4.18 | -8.74 | 0.61 | 0.61 | -15.32 | -1.49 |
| CYP4A11 | -9.37 | -5.11 | -3.23 | -5.62 | -0.39 | 0.73 | -1.24 | -1.88 |

Diagonal mean -9.582%, off-diagonal mean -2.291%; within-assay median contrast versus other-transcript median -6.643 pp. Matching best 5/8, better than alternative median 6/8.

## Table S10B. Conditional-information diagnostics

| Marker | n | OOF marker R² | Residual Pearson r | Log-response MSE reduction (%) |
|---|---:|---:|---:|---:|
| CYP1A2 | 92 | -0.041 | 0.531 | 26.03 |
| CYP2B6 | 92 | 0.001 | 0.577 | 31.84 |
| CYP2C9 | 92 | -0.018 | 0.252 | 4.56 |
| CYP2C19 | 92 | -0.050 | 0.134 | 0.15 |
| CYP2D6 | 92 | -0.019 | 0.539 | 27.70 |
| CYP2E1 | 92 | 0.016 | 0.207 | -0.31 |
| CYP3A4 | 92 | 0.043 | 0.482 | 21.77 |
| CYP4A11 | 92 | -0.030 | 0.164 | 1.18 |
| OH | 47 | 0.041 | -0.529 | 23.11 |
| SSDA | 47 | 0.080 | -0.746 | 52.48 |

EPA log1p; ARIANA log trough, historical reference without body-size term. Correlations of residuals and gains are mathematically related, not independent evidence. Source [EPA](when_why_epa_results.json) and [ARIANA](when_why_ariana_results.json).

## Table S10C/D. Historical clinical model arms

See [original ARIANA](ariana_results.json) and [historical contrasts](aggregate_contrasts.csv). Original reference and all fixed arms remain unchanged. The Word supplement retains prior Table 2 and 3 as S10C/D.

## Table S11. All 72 synthetic settings

| f | Reference activity R² | Marker SD | n train | Oracle MSE gain | Linear approximation | Median fitted gain | Improved replicates (%) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0 | 0.1 | 32 | 0.0000000 | 0.0000000 | -0.0006506 | 12.5 |
| 0 | 0 | 0.1 | 400 | 0.0000000 | 0.0000000 | -0.0000451 | 9.0 |
| 0 | 0 | 0.5 | 32 | 0.0000000 | 0.0000000 | -0.0006132 | 11.0 |
| 0 | 0 | 0.5 | 400 | 0.0000000 | 0.0000000 | -0.0000360 | 20.5 |
| 0 | 0 | 1 | 32 | 0.0000000 | 0.0000000 | -0.0006287 | 12.0 |
| 0 | 0 | 1 | 400 | 0.0000000 | 0.0000000 | -0.0000421 | 23.5 |
| 0 | 0.75 | 0.1 | 32 | 0.0000000 | 0.0000000 | -0.0004521 | 15.0 |
| 0 | 0.75 | 0.1 | 400 | 0.0000000 | 0.0000000 | -0.0000363 | 14.0 |
| 0 | 0.75 | 0.5 | 32 | 0.0000000 | 0.0000000 | -0.0005474 | 13.0 |
| 0 | 0.75 | 0.5 | 400 | 0.0000000 | 0.0000000 | -0.0000417 | 23.0 |
| 0 | 0.75 | 1 | 32 | 0.0000000 | 0.0000000 | -0.0005335 | 18.5 |
| 0 | 0.75 | 1 | 400 | 0.0000000 | 0.0000000 | -0.0000380 | 26.5 |
| 0 | 1 | 0.1 | 32 | 0.0000000 | 0.0000000 | -0.0000583 | 26.5 |
| 0 | 1 | 0.1 | 400 | 0.0000000 | 0.0000000 | -0.0000282 | 34.0 |
| 0 | 1 | 0.5 | 32 | 0.0000000 | 0.0000000 | -0.0004932 | 18.0 |
| 0 | 1 | 0.5 | 400 | 0.0000000 | 0.0000000 | -0.0000401 | 31.5 |
| 0 | 1 | 1 | 32 | 0.0000000 | 0.0000000 | -0.0005443 | 17.5 |
| 0 | 1 | 1 | 400 | 0.0000000 | 0.0000000 | -0.0000405 | 31.5 |
| 0.2 | 0 | 0.1 | 32 | 0.0118649 | 0.0096154 | 0.0103249 | 99.5 |
| 0.2 | 0 | 0.1 | 400 | 0.0118649 | 0.0096154 | 0.0111749 | 100.0 |
| 0.2 | 0 | 0.5 | 32 | 0.0061565 | 0.0050000 | 0.0052432 | 95.0 |
| 0.2 | 0 | 0.5 | 400 | 0.0061565 | 0.0050000 | 0.0062075 | 100.0 |
| 0.2 | 0 | 1 | 32 | 0.0024128 | 0.0020000 | 0.0018352 | 78.0 |
| 0.2 | 0 | 1 | 400 | 0.0024128 | 0.0020000 | 0.0027533 | 100.0 |
| 0.2 | 0.75 | 0.1 | 32 | 0.0028240 | 0.0021552 | 0.0018287 | 88.5 |
| 0.2 | 0.75 | 0.1 | 400 | 0.0028240 | 0.0021552 | 0.0025493 | 100.0 |
| 0.2 | 0.75 | 0.5 | 32 | 0.0006763 | 0.0005000 | 0.0001663 | 52.5 |
| 0.2 | 0.75 | 0.5 | 400 | 0.0006763 | 0.0005000 | 0.0007233 | 99.5 |
| 0.2 | 0.75 | 1 | 32 | 0.0001992 | 0.0001471 | -0.0003987 | 37.5 |
| 0.2 | 0.75 | 1 | 400 | 0.0001992 | 0.0001471 | 0.0002632 | 91.0 |
| 0.2 | 1 | 0.1 | 32 | 0.0000000 | 0.0000000 | -0.0000621 | 32.0 |
| 0.2 | 1 | 0.1 | 400 | 0.0000000 | 0.0000000 | -0.0000283 | 35.0 |
| 0.2 | 1 | 0.5 | 32 | 0.0000000 | 0.0000000 | -0.0004493 | 11.0 |
| 0.2 | 1 | 0.5 | 400 | 0.0000000 | 0.0000000 | -0.0000397 | 33.0 |
| 0.2 | 1 | 1 | 32 | 0.0000000 | 0.0000000 | -0.0005098 | 13.5 |
| 0.2 | 1 | 1 | 400 | 0.0000000 | 0.0000000 | -0.0000414 | 31.0 |
| 0.8 | 0 | 0.1 | 32 | 0.1541810 | 0.1538462 | 0.1568028 | 100.0 |
| 0.8 | 0 | 0.1 | 400 | 0.1541810 | 0.1538462 | 0.1528200 | 100.0 |
| 0.8 | 0 | 0.5 | 32 | 0.0822480 | 0.0800000 | 0.0817081 | 100.0 |
| 0.8 | 0 | 0.5 | 400 | 0.0822480 | 0.0800000 | 0.0815626 | 100.0 |
| 0.8 | 0 | 1 | 32 | 0.0330177 | 0.0320000 | 0.0326982 | 100.0 |
| 0.8 | 0 | 1 | 400 | 0.0330177 | 0.0320000 | 0.0347399 | 100.0 |
| 0.8 | 0.75 | 0.1 | 32 | 0.0352618 | 0.0344828 | 0.0343226 | 100.0 |
| 0.8 | 0.75 | 0.1 | 400 | 0.0352618 | 0.0344828 | 0.0345351 | 100.0 |
| 0.8 | 0.75 | 0.5 | 32 | 0.0084041 | 0.0080000 | 0.0078568 | 94.5 |
| 0.8 | 0.75 | 0.5 | 400 | 0.0084041 | 0.0080000 | 0.0089655 | 100.0 |
| 0.8 | 0.75 | 1 | 32 | 0.0024635 | 0.0023529 | 0.0018292 | 71.0 |
| 0.8 | 0.75 | 1 | 400 | 0.0024635 | 0.0023529 | 0.0030461 | 100.0 |
| 0.8 | 1 | 0.1 | 32 | 0.0000000 | 0.0000000 | -0.0003144 | 21.0 |
| 0.8 | 1 | 0.1 | 400 | 0.0000000 | 0.0000000 | -0.0000245 | 33.0 |
| 0.8 | 1 | 0.5 | 32 | 0.0000000 | 0.0000000 | -0.0004248 | 18.5 |
| 0.8 | 1 | 0.5 | 400 | 0.0000000 | 0.0000000 | -0.0000428 | 32.5 |
| 0.8 | 1 | 1 | 32 | 0.0000000 | 0.0000000 | -0.0004839 | 15.5 |
| 0.8 | 1 | 1 | 400 | 0.0000000 | 0.0000000 | -0.0000428 | 31.5 |
| 1 | 0 | 0.1 | 32 | 0.2457092 | 0.2403846 | 0.2519430 | 100.0 |
| 1 | 0 | 0.1 | 400 | 0.2457092 | 0.2403846 | 0.2441862 | 100.0 |
| 1 | 0 | 0.5 | 32 | 0.1320200 | 0.1250000 | 0.1309056 | 100.0 |
| 1 | 0 | 0.5 | 400 | 0.1320200 | 0.1250000 | 0.1299006 | 100.0 |
| 1 | 0 | 1 | 32 | 0.0530540 | 0.0500000 | 0.0529522 | 100.0 |
| 1 | 0 | 1 | 400 | 0.0530540 | 0.0500000 | 0.0551027 | 100.0 |
| 1 | 0.75 | 0.1 | 32 | 0.0557338 | 0.0538793 | 0.0556105 | 100.0 |
| 1 | 0.75 | 0.1 | 400 | 0.0557338 | 0.0538793 | 0.0552239 | 100.0 |
| 1 | 0.75 | 0.5 | 32 | 0.0132635 | 0.0125000 | 0.0129268 | 97.5 |
| 1 | 0.75 | 0.5 | 400 | 0.0132635 | 0.0125000 | 0.0141852 | 100.0 |
| 1 | 0.75 | 1 | 32 | 0.0038848 | 0.0036765 | 0.0030897 | 75.0 |
| 1 | 0.75 | 1 | 400 | 0.0038848 | 0.0036765 | 0.0048209 | 100.0 |
| 1 | 1 | 0.1 | 32 | 0.0000000 | 0.0000000 | -0.0005477 | 16.0 |
| 1 | 1 | 0.1 | 400 | 0.0000000 | 0.0000000 | -0.0000270 | 34.0 |
| 1 | 1 | 0.5 | 32 | 0.0000000 | 0.0000000 | -0.0005114 | 15.0 |
| 1 | 1 | 0.5 | 400 | 0.0000000 | 0.0000000 | -0.0000312 | 31.5 |
| 1 | 1 | 1 | 32 | 0.0000000 | 0.0000000 | -0.0004159 | 13.0 |
| 1 | 1 | 1 | 400 | 0.0000000 | 0.0000000 | -0.0000364 | 32.5 |

200 training replicates per scenario; common random numbers; one shared independent 2000-person synthetic test set. Not patient frequencies. [Full machine-readable output](when_why_offline_results.json).

## Table S12. Tucatinib HLM prior-transfer pilot

| Fixed activity model | MAE | Δ vs equal | 95% descriptive paired-loss range |
|---|---:|---:|---|
| recombinant_prior_27_73 | 1.7353 | -0.3557 | -1.0496 to 0.2397 |
| equal_50_50 | 2.0910 | 0.0000 | 0.0000 to 0.0000 |
| reverse_73_27 | 2.8153 | 0.7244 | 0.0308 to 1.5495 |
| CYP2C8_only | 3.9624 | 1.8715 | 0.4949 to 3.6908 |
| CYP3A_only | 2.3350 | 0.2441 | -0.5320 to 0.9908 |

Historical training mean 6.245714, two-protein ridge 2.041447, two-activity ridge 1.940258 (no interval vs ridge). Units µL/min/mg; n=21 same original donors. Fixed weights are recombinant-enzyme candidate prior, not measured donor HLM fractions. [Exact aggregate output](when_why_tucatinib_results.json).

## Methods S2. Derivation and reproduction

For square-integrable Y, conditional expectations are orthogonal projections. Write μ0=E[Y|B] and μ1=E[Y|B,M]. Expanding E[(Y−μ0)²]−E[(Y−μ1)²] gives E[(μ1−μ0)²] because the cross-term vanishes conditional on B,M. Under the scalar Gaussian model, Var(Z|B,M)=vτ²/(v+τ²). The conditional risk reduction is s²[v−vτ²/(v+τ²)]=s²v²/(v+τ²). Independent Gaussian measurement error, mean-independent outcome noise and constant sensitivity/conditional variance are assumed. For correlated Gaussian activities with measurement operator H and independent noise covariance R, Σpost=Σ−ΣHᵀ(HΣHᵀ+R)⁻¹HΣ, so conditional gain is sᵀ(Σ−Σpost)s. These are standard variance-decomposition/Gaussian-updating identities, not new mathematical laws.

The simulation uses Z=0.5√R² B + √(0.25(1−R²)) U, independent standard normal B,U, M=Z+τV and Y=−log(1−f+f exp Z)+0.2W with independent standard normal V,W. Oracle conditional means use 24-node Gauss–Hermite quadrature. Estimated regressions are ridge alpha=1 with training-only centering/scaling. Seed 20261209. Reproduction: python scripts/pretest_publication_when_why.py --epa docs/publication_20261206/revision_epa_results.json --output /tmp/when_why.json; python -m scripts.pretest_publication_when_why_original epa (or ariana, tucatinib). [Run 48250025278](https://github.com/rberrah/Omics2PK/actions/runs/48250025278), all four jobs passed at SHA 4fd8ccbfe33523adeccc0dafd47d4aea7e610f86. No individual data exported and no new fitting for the 10 December manuscript rewrite.


## Table S13. Evidence-to-claim map: determinants of molecular predictive utility

| Determinant | Direct evidence in this study | Interpretation and boundary | Required next evidence |
|---|---|---|---|
| Biological relevance | EPA, 92 donors: complete matched/alternative transcript comparison; target vs PCA1 and PLS1. HLC historical matched RNA, broad and global comparisons. | Specificity often beneficial at functional level, not universal; no causal mechanism identified. | Paired RNA, protein and substrate-turnover data on same donors; fixed comparators and independent source. |
| Cross-layer complementarity | Latham: protein vs activity vs both in same microsome donors; HLC limited SNP + RNA comparisons. | Functional probe activity is not a second omics layer. No comparison of RNA and protein on identical donors in this study. | Qualified Zhang/Ohtsuki/Jamwal individual source matrices; or new matched experiments. |
| Conditional information | EPA/ARIANA held-out residuals and incremental prediction; metformin demographic reference vs named renal proxy and fixed scores. | Reference-dependent signals; correlated residual and gain diagnostics are not independent. Clinical renal/PGx/TDM references incomplete. | Verified predecision routine covariates, genotype and prior TDM; same subjects and splits. |
| PK sensitivity | Analytical additive-clearance model; nonlinear simulations; one tucatinib recombinant-prior transfer pilot. | Exact risk identities under assumptions; simulated consequences and exploratory in-vitro transfer only. | Independently estimated context-specific sensitivities across drugs, pathways and endpoints, evaluated against external incremental prediction. |
| Tissue and measurement fidelity | Wegler matched microsome/hepatocyte protein and CLint; general conditional-Gaussian marker extension. | System-dependent results do not directly identify tissue-to-blood mapping or marker measurement variance. Wenzel/Achour are contextual publications, not new model fits. | Paired accessible fluid and relevant tissue/functional assay; technical replicates, QC, stability, independent evaluation. |
| Time and intended use | Predose metformin/midazolam vs contemporaneous ARIANA; no longitudinal molecular state model fitted. | Størset, Phapale and Zhu provide external context, not reanalyzed cohorts. Cannot establish an optimal marker time window or dynamic-state gain from these heterogeneous studies. | Repeated timed molecular measurements before prediction, actual dose and concentration history, phenotype perturbations and independent future PK endpoints. |
| Joint criterion | Training-only conditional-information proxy (Table S14); full criterion not jointly measured. | No validated biomarker utility score, layer ranking, clinical prediction threshold or external clinical utility. | Prospective study estimating sensitivity, conditional variation and measurement fidelity independently of final test outcomes. |

**Literature context only (not additional fitted cohorts):** Ohtsuki 2012 (10.1124/dmd.111.042259), Zhang 2016 (10.1124/jpet.116.233635), Hakkola 2020 (10.1007/s00204-020-02936-7), Hartauer 2026 (10.1002/cpt.70418), Wenzel 2024 (10.1002/cpt.3055), Achour 2021 (10.1002/cpt.2102), Parab 2026 (10.1016/j.dmd.2026.100374), Størset 2017 (10.1111/bcp.13248), Phapale 2010 (10.1038/clpt.2009.296), Zhu 2022 (10.3389/fphar.2022.1045843).

The extended scalar conditional-Gaussian result follows because E[Z|B,M]−E[Z|B] = Cov(Z,M|B)/Var(M|B) × (M−E[M|B]); substituting in Eq. 1 gives the expectation of the squared covariance divided by conditional marker variance, multiplied by s². The same derivation can use the activity relevant to a future outcome as Z. It is not a fitted lag model. A low covariance may reflect tissue mismatch, marker turnover or biological/analytical variation. No quantitative separation of these causes was performed here.

## Table S14. Training-only anticipation of incremental conditional information

Exploratory protocol fixed before the new fits ([protocol](review4_training_only_protocol_20261215.md)); previous cohort findings known. Source SHA and common donor gates preserved. [Run 49558308905](https://github.com/rberrah/Omics2PK/actions/runs/49558308905), both original-source jobs succeeded at head e690f65bb16fa536a668001d9cef53937492cb44. Exact JSON: [EPA](review4_training_proxy_epa.json), [ARIANA](review4_training_proxy_ariana.json).

| Activity / outcome | Marker | Anticipated relative log-MSE gain (%) | Realized relative log-MSE gain (%) |
|---|---|---:|---:|
| CYP1A2 | CYP1A2 (matched) | 28.32 | 22.48 |
| CYP1A2 | CYP2B6 | 5.61 | 3.61 |
| CYP1A2 | CYP2C9 | 5.23 | 2.49 |
| CYP1A2 | CYP2C19 | 10.09 | 6.86 |
| CYP1A2 | CYP2D6 | 0.56 | -1.93 |
| CYP1A2 | CYP2E1 | 2.22 | -1.84 |
| CYP1A2 | CYP3A4 | 4.58 | 2.58 |
| CYP1A2 | CYP4A11 | 0.57 | -2.53 |
| CYP2B6 | CYP1A2 | 18.17 | 14.28 |
| CYP2B6 | CYP2B6 (matched) | 33.38 | 32.50 |
| CYP2B6 | CYP2C9 | 22.90 | 20.54 |
| CYP2B6 | CYP2C19 | 26.81 | 25.96 |
| CYP2B6 | CYP2D6 | 2.39 | 0.24 |
| CYP2B6 | CYP2E1 | 1.95 | -1.74 |
| CYP2B6 | CYP3A4 | 21.78 | 19.64 |
| CYP2B6 | CYP4A11 | 7.40 | 5.01 |
| CYP2C9 | CYP1A2 | 11.34 | 8.30 |
| CYP2C9 | CYP2B6 | 3.87 | 1.88 |
| CYP2C9 | CYP2C9 (matched) | 7.04 | 2.39 |
| CYP2C9 | CYP2C19 | 11.70 | 8.88 |
| CYP2C9 | CYP2D6 | 1.10 | -3.82 |
| CYP2C9 | CYP2E1 | 2.97 | -3.22 |
| CYP2C9 | CYP3A4 | 8.06 | 4.13 |
| CYP2C9 | CYP4A11 | 2.16 | 0.41 |
| CYP2C19 | CYP1A2 | 2.39 | 0.83 |
| CYP2C19 | CYP2B6 | 0.70 | -2.25 |
| CYP2C19 | CYP2C9 | 0.39 | -1.77 |
| CYP2C19 | CYP2C19 (matched) | 1.96 | 0.28 |
| CYP2C19 | CYP2D6 | 0.73 | -3.81 |
| CYP2C19 | CYP2E1 | 0.33 | -2.04 |
| CYP2C19 | CYP3A4 | 0.28 | -2.10 |
| CYP2C19 | CYP4A11 | 0.51 | 0.03 |
| CYP2D6 | CYP1A2 | 2.71 | -2.59 |
| CYP2D6 | CYP2B6 | 6.45 | 2.84 |
| CYP2D6 | CYP2C9 | 7.74 | 0.94 |
| CYP2D6 | CYP2C19 | 7.08 | 1.68 |
| CYP2D6 | CYP2D6 (matched) | 28.78 | 28.90 |
| CYP2D6 | CYP2E1 | 1.82 | 1.05 |
| CYP2D6 | CYP3A4 | 9.30 | 1.78 |
| CYP2D6 | CYP4A11 | 1.30 | -1.31 |
| CYP2E1 | CYP1A2 | 7.85 | 4.04 |
| CYP2E1 | CYP2B6 | 9.96 | 6.59 |
| CYP2E1 | CYP2C9 | 10.04 | 8.18 |
| CYP2E1 | CYP2C19 | 9.46 | 5.81 |
| CYP2E1 | CYP2D6 | 3.41 | -3.68 |
| CYP2E1 | CYP2E1 (matched) | 5.03 | -2.72 |
| CYP2E1 | CYP3A4 | 1.70 | -3.01 |
| CYP2E1 | CYP4A11 | 1.78 | 0.39 |
| CYP3A4 | CYP1A2 | 12.11 | 8.26 |
| CYP3A4 | CYP2B6 | 15.14 | 14.11 |
| CYP3A4 | CYP2C9 | 6.75 | 4.93 |
| CYP3A4 | CYP2C19 | 13.25 | 11.93 |
| CYP3A4 | CYP2D6 | 0.39 | -2.07 |
| CYP3A4 | CYP2E1 | 0.40 | 0.05 |
| CYP3A4 | CYP3A4 (matched) | 23.75 | 23.09 |
| CYP3A4 | CYP4A11 | 1.81 | -2.55 |
| CYP4A11 | CYP1A2 | 10.94 | 8.89 |
| CYP4A11 | CYP2B6 | 9.96 | 10.12 |
| CYP4A11 | CYP2C9 | 6.92 | 6.52 |
| CYP4A11 | CYP2C19 | 9.11 | 8.74 |
| CYP4A11 | CYP2D6 | 0.98 | -1.18 |
| CYP4A11 | CYP2E1 | 0.59 | -1.07 |
| CYP4A11 | CYP3A4 | 3.24 | 0.32 |
| CYP4A11 | CYP4A11 (matched) | 2.75 | 1.69 |
| Metoprolol trough | OH | 28.41 | 21.23 |
| Metoprolol trough | SSDA | 55.55 | 45.64 |

EPA same 92 donors; ARIANA same 47 people, historical clinical+AS baseline. The 64 dependent comparisons give descriptive Spearman 0.887, mean anticipated-minus-realized gain +2.86 percentage points, 20 negative realized gains. Matched mean 16.38% anticipated and 13.58% realized; alternatives 6.23% and 3.36%. No independent-pair significance test. These are **five-fold log-MSE results**, distinct from historical LOO raw MAE and residual diagnostics. No primary switch, no new marker selection, no new clinical dataset.

### Table S14B. Post-hoc within-assay ranking audit

| Activity assay | Within-assay Spearman | Highest anticipated transcript | Its realized gain (%) | Highest realized transcript | Best realized gain (%) | Negative realized gains (n/8) |
|---|---:|---|---:|---|---:|---:|
| CYP1A2 | 0.952 | CYP1A2 | 22.48 | CYP1A2 | 22.48 | 3 |
| CYP2B6 | 1.000 | CYP2B6 | 32.50 | CYP2B6 | 32.50 | 1 |
| CYP2C9 | 0.976 | CYP2C19 | 8.88 | CYP2C19 | 8.88 | 2 |
| CYP2C19 | 0.405 | CYP1A2 | 0.83 | CYP1A2 | 0.83 | 5 |
| CYP2D6 | 0.667 | CYP2D6 | 28.90 | CYP2D6 | 28.90 | 2 |
| CYP2E1 | 0.881 | CYP2C9 | 8.18 | CYP2C9 | 8.18 | 3 |
| CYP3A4 | 0.929 | CYP3A4 | 23.09 | CYP3A4 | 23.09 | 2 |
| CYP4A11 | 0.929 | CYP1A2 | 8.89 | CYP2B6 | 10.12 | 2 |

The unweighted mean of the eight assay-specific correlations is 0.842, compared with pooled Spearman 0.887; range 0.405–1.000. The highest anticipated and realized gains agree in 7/8 assays; 62/64 anticipated gains exceed their realized counterparts. These are post-hoc descriptions of the archived fold-aggregated values, not independent samples or an estimate of the performance of selecting a marker in each outer training fold. No thresholds, new predictor fitting, marker switches or significance tests. Reproduce from `review4_training_proxy_epa.json`: within each activity, rank the eight `anticipated_gain_pct` and eight `realized_gain_pct` values (average tied ranks) and compute the Pearson correlation of the ranks; then compare the two argmax indices. The eight assays have equal weight in the mean, but share the same donors. All results are in percentage points on relative log-MSE gain scale. An actual selection-policy test must choose a marker using only the training subset of each outer fold and evaluate that choice on its held-out donors; external validation is still required.

## Methods S3. Internal anticipation diagnostic and prospective qualification design

For each outer training set, use ordinary least-squares projections of transformed Y and M on B (intercept included); define eY and eM as training residuals. The plug-in proxy is Q=Cov(eY,eM)^2 / Var(eM) divided by Var(eY), using population moments. This equals squared training partial correlation when both residual variances are positive. Constant conditional covariance and linear conditional expectation are the simplifying assumptions. The proxy is a normalized oracle approximation; it is not a separately estimated PK elasticity or empirical assay reliability. Its test-size-weighted average is compared with pooled held-out log-MSE improvement from the fixed ridge reference versus augmented model. Shared shuffled five-fold splits, seed 20261215; scaling and both outcome fits use training subjects only. No threshold, ranking-based selection, tuning, or test-outcome input into Q. Different test-fold covariate distributions and finite estimation error can affect calibration. The proxy is always nonnegative; negative realized gains are reported. This internal test anticipates gains within known cohorts using their training outcomes, not prediction for unstudied drugs. The code at scripts/validate_publication_training_proxy.py and original-source jobs are pinned to the execution commit above. No individual records exported.

**Confirmatory study (not executed):** define candidate drug–pathway–marker–endpoint combinations, reference covariates, sampling compartment, decision time and horizon independently of final outcomes. Estimate endpoint sensitivity s from an independently qualified mechanistic PK model or perturbation; estimate residual biological variance v and marker covariance/fidelity from paired repeated assays with technical replicates, after conventional covariates. Fix the predicted gain and evaluation model before independent PK outcomes are released. For a panel, freeze the order or joint selection rule using training information alone; compare each added layer conditional on earlier layers on the same donors. An acquisition policy must also specify a minimum worthwhile improvement and assay burden before validation. On a held-out cohort/site/drug, estimate realized incremental MSE against the same reference, report calibration (intercept/slope and absolute discrepancy with uncertainty), ranking and false-positive selections under a prespecified clinically meaningful margin. Account for donor and pathway clustering and propagate uncertainty in s, v and fidelity. Do not select or recalibrate on test outcomes. If sensitivity, fidelity or independent matched outcomes cannot be measured, report an incomplete test rather than impute invented fractions or claim validation. A paired inter-layer comparison should use the same donor intersection and conventional reference, RNA alone, protein alone, RNA+protein, with independent catalytic function and replicate measurement QC. A metformin follow-up should use verified predose filtration assessment and targeted tubular markers, without using postdose or outcome-derived covariates. Neither study is possible from the currently qualified matrices alone.


## Table S15. Exploratory fold-wise marker-selection comparison

Source: [protocol](review5_selection_protocol_20261215.md), [original-source run 49571236098](https://github.com/rberrah/Omics2PK/actions/runs/49571236098), [aggregate output](review5_selection_epa_results.json). All three training-proxy jobs passed at commit `531fca5217f97911073bec834c87c04be7657ae9`. The fixed matching arm and reference reproduce archived five-fold log-MSE at the prespecified numerical tolerance. No donor-level records or predictions exported.

### S15A. Relative log-MSE gain (%) versus age/sex (positive favors the marker policy)

| Activity | Matching transcript | Univariate training correlation | Conditional training correlation | Inner CV including reference |
|---|---:|---:|---:|---:|
| CYP1A2 | 22.48 | 22.48 | 22.48 | 22.48 |
| CYP2B6 | 32.50 | 32.50 | 32.50 | 32.50 |
| CYP2C9 | 2.39 | 5.56 | 1.33 | 7.12 |
| CYP2C19 | 0.28 | -5.56 | -4.92 | -4.86 |
| CYP2D6 | 28.90 | 28.90 | 28.90 | 28.90 |
| CYP2E1 | -2.72 | 2.42 | 2.42 | 0.53 |
| CYP3A4 | 23.09 | 23.09 | 23.09 | 23.09 |
| CYP4A11 | 1.69 | 6.32 | 6.32 | 6.31 |

### S15B. Relative raw MAE change (%) versus age/sex (negative favors the marker policy)

| Activity | Matching transcript | Univariate training correlation | Conditional training correlation | Inner CV including reference |
|---|---:|---:|---:|---:|
| CYP1A2 | -13.53 | -13.53 | -13.53 | -13.53 |
| CYP2B6 | -20.97 | -20.97 | -20.97 | -20.97 |
| CYP2C9 | -2.74 | -3.78 | -1.17 | -5.82 |
| CYP2C19 | -0.86 | 2.75 | 2.26 | 2.64 |
| CYP2D6 | -16.60 | -16.60 | -16.60 | -16.60 |
| CYP2E1 | -0.16 | -1.49 | -1.49 | -1.16 |
| CYP3A4 | -15.27 | -15.27 | -15.27 | -15.27 |
| CYP4A11 | -1.40 | -8.48 | -8.48 | -7.92 |

### S15C. Descriptive summaries

| Strategy | Mean relative log-MSE gain (%) | Mean relative raw MAE change (%) | Improved log-MSE (n/8) | Improved MAE (n/8) | No marker selected (n/40) |
|---|---:|---:|---:|---:|---:|
| Reference only | 0.00 | 0.00 | 0 | 0 | 40 |
| Matching transcript | 13.58 | -8.94 | 7 | 8 | 0 |
| Univariate training correlation | 14.46 | -9.67 | 7 | 7 | 0 |
| Conditional training correlation | 14.01 | -9.41 | 7 | 7 | 0 |
| Inner CV including reference | 14.51 | -9.83 | 7 | 7 | 2 |

All strategies use the same 92 complete donors, eight endpoints and five shared outer folds; the reference has zero relative change by definition. Relative gains are averaged across the eight assays with equal weight; these are not estimates from independent assays. There are 40 selection decisions per policy, not 40 independent replicates. The inner-CV policy selected the reference twice, both for CYP2C19; it still worsened aggregate log-MSE for that endpoint. No tests or margins of superiority/noninferiority were specified. The close point estimates do not establish equivalence. Detailed selected-fold counts and raw error metrics are in the aggregate JSON. All results are on the five-fold partition; do not combine with the historical leave-one-out MAE results.

## Methods S4. Fold-wise selection policies

Use the source-qualified same 92 EPA donors, shared five-fold split (seed 20261215), log1p-transformed RNA/activity, age/sex baseline, ridge alpha=1 and train-only standardization. In each outer training set, choose (1) the same-enzyme transcript based on biological identity, (2) the maximum squared training Pearson correlation with log1p activity, (3) the maximum squared training partial correlation with log1p activity after OLS projections on age/sex and an intercept, or (4) the minimum pooled inner four-fold log-MSE among eight one-transcript models and the baseline. The reference fits no transcript. Inner folds are shuffled with seed 20261215 plus the zero-based outer fold number; ties use fixed candidate order, reference first for the inner-CV policy. Refit the chosen model on the full outer training set. Pool held-out losses per endpoint and report relative log-MSE gain and raw MAE change after back-transformation (expm1, floor at zero, transformed predictions capped at 30 as a numerical guard). No outer test outcome informs a training choice; each donor is predicted once per policy and outcome. Source hash, common-donor/covariate checks, finite data, and archived fixed-arm parity are mandatory gates. This is post-hoc internal evaluation on previously studied endpoints, not independent validation of a method to select assays before acquisition. Code: `python -m scripts.validate_publication_training_proxy selection_epa`.

## Supplementary figures

![Figure S1. EPA supervised/unsupervised comparisons](figures/figureS1_supervised_EPA.svg)

[Vector Figure S1](figures/figureS1_supervised_EPA.svg)

![Figure S2. Metformin supervised/unsupervised comparisons](figures/figureS2_supervised_metformin.svg)

[Vector Figure S2](figures/figureS2_supervised_metformin.svg)
