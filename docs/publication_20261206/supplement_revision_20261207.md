# Supplement to major revision — 7 December 2026

All data are aggregate, source-specific and exploratory. No pooled risk estimate across endpoints. Historical results are retained unchanged; exact values in prior source reports and JSON. Negative findings remain.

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
