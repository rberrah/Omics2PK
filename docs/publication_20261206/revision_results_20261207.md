# Major revision: executed results — 7 December 2026

Frozen follow-up protocol: [revision_protocol_20261207.md](revision_protocol_20261207.md). Original runs: [47805240752](https://github.com/rberrah/Omics2PK/actions/runs/47805240752), jobs 146581352663 (EPA), 146581353087 (ARIANA). Both completed successfully on authenticated source bytes. Historical primary outcomes are unchanged. No individual data exported.

## EPA: targeting on identical donors

Common-case n=92 of 100 original donors, eight transcripts and eight measured functional assays, no clinical PK endpoint. Relative MAE changes versus age+sex. Final design, including PCA scores, standardized in training fold. Paired loss bootstrap uses the same resampled donor indices across endpoints, 1999 draws; 99.375% descriptive intervals for targeted minus PCA1 raw MAE differences. Intervals do not include full model refits or guarantee external risk calibration.

| Assay | Targeted | PCA1 | PCA3 | All8 RNA | Target rank among 8 individual RNA | Target − PCA1 ΔMAE [99.375%] |
|---|---:|---:|---:|---:|---:|---|
| CYP1A2 | -15.45% | -2.50% | -1.74% | -21.70% | 1/8 | -3.97 [-7.26, -0.92] |
| CYP2B6 | -21.93% | -15.57% | -17.67% | -19.34% | 1/8 | -3.82 [-9.54, 1.42] |
| CYP2C9 | -3.70% | -5.47% | -3.06% | -2.21% | 4/8 | 10.87 [-10.95, 32.66] |
| CYP2C19 | -1.19% | +0.49% | +3.98% | +0.17% | 1/8 | -1.18 [-3.24, 0.77] |
| CYP2D6 | -16.32% | -1.78% | -8.13% | -11.42% | 1/8 | -20.29 [-36.60, -4.59] |
| CYP2E1 | -0.86% | -3.19% | -2.07% | -1.02% | 5/8 | 22.95 [-61.37, 104.35] |
| CYP3A4 | -15.32% | -8.19% | -11.32% | -13.78% | 1/8 | -147.12 [-324.75, 27.46] |
| CYP4A11 | -1.88% | -4.75% | -4.28% | -5.69% | 5/8 | 17.73 [-21.19, 55.21] |

Targeted beats dimension-matched PCA1 in 5/8 and the median of seven other individual transcript models in 6/8, median relative change vs PCA1 -4.60%. Two descriptive multiplicity-width intervals favor the target (CYP1A2, CYP2D6). The matching transcript ranks first for five endpoints; it does not always beat alternative transcripts, which may share biological regulation. No assertion that other CYP transcripts are inert controls. This is a fixed exploratory comparison, not a causal demonstration or a new predictor-selection procedure. EPA qPCR panel is limited to eight transcripts; the HLC historical genome-wide comparison complements it. No pooled inference across repeated endpoints. [Complete output](revision_epa_results.json).

## ARIANA: clinical+PGx comparator with body size

n=47 same complete patients; source weights and BMI verified; body size entered separately, no simultaneous weight+BMI. Reference clinical+AS as before with or without log body-size term. Raw C0 ng/mL.

| Reference variant | Clinical + PGx MAE | + OH ratio (relative change) | + SSDA ratio (relative change) | + mean score MAE |
|---|---:|---:|---:|---:|
| weight | 47.92 | 43.13 (-10.00%) | 36.89 (-23.02%) | 42.67 |
| BMI | 48.02 | 42.84 (-10.78%) | 36.35 (-24.30%) | 42.26 |
| historical | 47.45 | 42.89 (-9.62%) | 36.72 (-22.62%) | 42.32 |

| Contrast | ΔMAE (ng/mL) | Diagnostic permutation p | Group-refit bootstrap 2.5 / 50 / 97.5% quantiles | Successful refits |
|---|---:|---:|---|---:|
| weight_OH | -4.79 | 0.010 | -16.32 / 2.93 / 628.64 | 199/199 |
| weight_SSDA | -11.03 | 0.010 | -25.68 / -8.39 / 12.86 | 199/199 |
| historical_SSDA | -10.73 | 0.010 | -26.00 / -7.27 / 16.54 | 199/199 |

All three sets of 199 refits completed. Weight-adjusted primary OH retains ~10% point gain but remains very unstable. Secondary SSDA shows ~23% lower point MAE and substantially less extreme resampling uncertainty than OH, yet the 95% descriptive range includes zero. Its diagnostic permutation p=0.010 is not an exact conditional association test, nor multiplicity-adjusted confirmation. No replacement of primary marker, no retrospective model selection. Body-size terms do not improve the clinical+PGx baseline here; they address comparator adequacy, not an efficacy gain. Individual hepatic and renal laboratory measurements are not released in the qualified workbook. Source has contemporaneous diet-derived solanidine metabolites, not predose endogenous biomarkers. [Complete output](revision_ariana_results.json).

## Metformin
The initial source-only audit failed with HTTPError; the bounded retry succeeded (job 146582665613, [schema output](revision_rotroff_schema.json)). The PK worksheet contains SrCR (mg/dL), CLsrM, CLsrC-G, CLsrEGFR, renal clearance and urine metformin amount. The related Stocker protocol describes serum creatinine measurement after the second metformin dose, so the exact SrCR field cannot be qualified as predose. No recognized PGx header is present. Neither outcome-derived clearance nor serum creatinine of unverified chronology is used. Predose metabolomics contains named creatinine and urea features. The fixed R3b analysis then completed on 32 people per endpoint (run 47806321552, job 146585065989): creatinine vs PCA1 relative MAE −17.52% (AUC), −11.48% (CLr), vs clinical −15.03% and −8.79%; 199/199 refits for each, descriptive intervals spanning zero. Two-marker vs PCA2 relative changes −19.10% and −9.08%. See Table S7 of the [supplement](supplement_revision_20261207.md) and [full JSON](revision_rotroff_targeting.json). Same-patient physiological targeting assessed; no specific transporter phenotype or stronger independently measured renal reference qualified.

## Decision
Functional-level targeting and a limited same-person clinical renal-proxy head-to-head are now directly tested; pathway-specific transporter phenotype and independent clinical replication remain untested. HLC historical direct comparisons reintegrated, without a new private data run. ARIANA comparator strengthened and secondary uncertainty quantified. No more outcome-guided tuning; manuscript revised accordingly.
