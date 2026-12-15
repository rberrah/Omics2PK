# Final supervised comparison — round 3, 7 December 2026

Protocol [round3_protocol.md](round3_protocol.md), fixed before new fits; exploratory. Successful original source jobs EPA [47872212977](https://github.com/rberrah/Omics2PK/actions/runs/47872212977), job 146814417967; Rotroff [47872027592](https://github.com/rberrah/Omics2PK/actions/runs/47872027592), job 146813763149. Initial EPA job failed at serialization of aggregate NumPy integer counts; native integer conversion fixed it, no statistical change. Both target and PCA1 MAEs matched the earlier results within relative tolerance 1e-8. Full aggregate outputs [EPA](round3_epa_results.json), [Rotroff](round3_rotroff_results.json). No individual records exported.

## EPA: equal-dimensional supervised comparison, same 92 donors

All models: age/sex + one additional representation (or age/sex alone), fixed Ridge(alpha=1), log1p outcome, original log1p qPCR. PLSRegression one component scale=False fits train-only standardized transcript matrix and training log1p outcome; held-out score obtained by transforming X alone. Final design standardized in train. This is PLS1 score + Ridge, not a pure PLS regression estimator. No test outcome enters preprocessing or selection, no search over components. Both source comparisons reproduced. MAE in original activity units, intervals descriptive 99.375% paired-loss delta target minus PLS1, 1999 shared donor resamples, not refitted.

| CYP | Baseline MAE | Target MAE | PCA1 MAE | PLS1 score MAE | Relative target vs PLS1 | Descriptive interval (raw delta) |
|---|---:|---:|---:|---:|---:|---|
| CYP1A2 | 30.64 | 25.91 | 29.88 | 29.14 | -11.08% | -5.89 / -0.78 |
| CYP2B6 | 60.17 | 46.98 | 50.80 | 49.72 | -5.52% | -8.16 / 2.25 |
| CYP2C9 | 614.18 | 591.44 | 580.57 | 576.76 | 2.55% | -10.87 / 40.14 |
| CYP2C19 | 70.05 | 69.22 | 70.39 | 76.79 | -9.86% | -15.81 / -0.36 |
| CYP2D6 | 139.49 | 116.72 | 137.01 | 130.67 | -10.68% | -28.73 / 0.01 |
| CYP2E1 | 987.85 | 979.31 | 956.36 | 954.80 | 2.57% | -60.87 / 109.31 |
| CYP3A4 | 2063.09 | 1747.03 | 1894.15 | 1838.43 | -4.97% | -233.66 / 55.15 |
| CYP4A11 | 616.75 | 605.18 | 587.45 | 584.12 | 3.60% | -22.92 / 61.10 |

Target wins versus PLS1 in 5/8, same five as against PCA1; median relative target-vs-PLS1 delta -5.25%. Two intervals favor targeted RNA (CYP1A2, CYP2C19); CYP2D6 upper bound +0.0062 includes zero. Not a familywise calibrated test. PLS1 reduces MAE compared with PCA1 for 7/8 endpoints, worsens CYP2C19. The biologically matched feature can outperform a supervised representation, but not universally. No claim of superiority over optimized supervised feature selection, PLS with other dimensions, residualized PLS, or arbitrary machine learning.

## Rotroff: same 32 people per endpoint, predose creatinine feature vs PLS1

Same fixed models, source, train-only imputation/scaling/feature coverage and LOPO as previous renal proxy comparison; PLS1 trained on log1p endpoint, final Ridge identical. MAE source numeric units, not externally verified physical units.

| Endpoint | Baseline | Target | PCA1 | PLS1 | Target vs PLS1 | Refit delta quantiles (2.5/50/97.5%) | Success |
|---|---:|---:|---:|---:|---:|---|---|
| AUC | 2826.05 | 2401.36 | 2911.47 | 2712.29 | -11.46% | -1083.09 / -332.76 / 550.06 | 199/199 |
| CLr | 115.11 | 104.99 | 118.60 | 157.69 | -33.42% | -105.44 / -29.58 / 3.21 | 199/199 |

Both point contrasts favor the renal proxy; both refitted descriptive intervals include zero. In high p/n Rotroff, a supervised one-component score can still use many fitted molecular weights; equal output dimension does not equal effective estimation complexity. This is precisely why mechanistic feature restriction can help, but the result does not isolate a causal biological-specificity effect. PLS1 improves AUC versus PCA1 and demographic reference, worsens CLr, no selective exclusion. Refits are sensitivity to changed unique training size, not calibrated external risk intervals. No routine predose renal lab or transporter PGx qualified.

## Source checks

- EPA source checksum confirmed. Figure 2 contains CYP2C8 activity (75 numeric entries); Table 3 has no CYP2C8 transcript header. Figure 1 also lacks a CYP2C8 header. The released workbook thus does not supply the matched transcript predictor in the qualified transcript table, explaining the eight-pair panel despite nine isoforms described in the article. No new CYP2C8 outcome fitting.
- Rotroff exact two original workbook hashes verified. All 33 A, 33 B and 33 C samples have 384 numeric features (0 missing/nonfinite cells in each group); A/B no zeros, C two zeros. Complete numerical release is consistent with prior preprocessing or complete measurement; cannot determine imputation scope or transformation from counts alone. The paper describes log(x+1) and population-mean imputation; source processing cannot be undone. No post-dose samples used as predictors by our model, but cannot certify upstream independence. SrCR and derived clearance columns remain excluded.
- EPA XenoTech vs HLC Vanderbilt/Pittsburgh/Merck procurement documented in source audit; donor non-overlap unproven, no identity linkage attempted.

## Verdict
Close the final comparator cycle. Additional data or novel independently qualified clinical measurements—not more fitting on these same cohorts—would be required for stronger clinical claims. No external validation. Retain all results.
