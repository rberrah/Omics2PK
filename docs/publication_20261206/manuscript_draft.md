# When do molecular phenotypes improve pharmacological prediction? Omics2PK, a multi-dataset evaluation of incremental predictive information

**Working manuscript — 6 December 2026.** Draft based on existing real-data reports, the executed exploratory metformin robustness analysis and a new author-linked ARIANA clinical reanalysis; retrospective selection of datasets. Not submission-ready. Authorship, affiliations, declarations, final source-unit checks and clinical comparator limitations require author review. No external clinical validation is claimed. Provisional format: CPT: Pharmacometrics & Systems Pharmacology original article; journal selection and author approval remain open.

## Abstract

Molecular measurements may characterize drug metabolism without necessarily improving prediction beyond conventional covariates. We evaluated their incremental value in original-source reanalyses of hepatic CYP activity (100 donors), intrinsic clearance (15 donors), kinase inhibitor metabolism (21 shared donors), sulfamethoxazole formation (15 common-case donors), and three clinical cohorts: metformin (32 participants), midazolam (12–13 participants) and metoprolol (47 patients). Fixed regression models were evaluated using held-biological-unit-out predictions; relative changes in mean absolute error (MAE) were reported without pooling heterogeneous endpoints. Corresponding CYP transcripts improved activity predictions in seven of eight assays, with favorable multiplicity-adjusted descriptive intervals for three. In hepatocytes, targeted protein abundance reduced log-MAE by 38.6–62.6% for three of five substrates; microsomal results were weaker. Adding untargeted predose metabolomic principal components did not establish incremental clinical gains for metformin exposure/renal clearance or midazolam apparent oral clearance. Adding a contemporaneous targeted CYP2D6 phenotype (OH-solanidine/solanidine) to clinical and pharmacogenetic predictors reduced metoprolol trough MAE by 9.6% (47.45 to 42.89 ng/mL), but donor-refitted bootstrap quantiles were wide (−16.16 to +601.52 ng/mL). The prespecified secondary SSDA marker reduced MAE by 22.6%. These findings suggest that molecular predictive value depends on pharmacological context and reference information. Targeted in-vitro predictors showed gains, and the targeted clinical phenotype showed an uncertain signal. Independent validation remains necessary before extrapolating these results to prospective exposure prediction or dose individualization.

## Introduction

Individual variability in drug exposure is partly attributable to drug-metabolizing enzymes, transporters, physiology and environmental factors. Pharmacogenetic variation describes one component of this variability; measured RNA, protein and metabolite profiles may reflect additional determinants or downstream functional states. The presence of a molecular association, however, does not imply incremental predictive utility once standard information is available. A molecular measurement may be redundant, insufficiently proximal to the drug-specific process, affected by tissue or sampling time, or statistically unstable in high-dimensional small samples.

The objective was to characterize the value and limitations of molecular predictors using original datasets with traceable biological identity and measured pharmacological outcomes. We distinguish molecular prediction of an enzyme activity, substrate clearance in vitro, and clinical PK from pharmacodynamic response. The central comparison is the same-person/same-donor added value of a molecular measurement, rather than maximization of in-sample association or comparison of unrelated cohorts.

## Materials and methods

### Study selection and evidence levels

This study is a retrospective, structured synthesis of previously conducted Omics2PK original-source reanalyses, not a systematic review of all pharmacometabolomic studies. The selected datasets address activity, in-vitro drug metabolism and clinical PK, with an ancillary PD example. Eligibility required an original quantified outcome and traceable biological matching, with relevant predictor information and a comparable evaluation arm. Studies without accessible individual joint outcomes (e.g., rosuvastatin n40/n54, busulfan n132, tacrolimus candidate cohorts) are documented as unavailable rather than counted as negative experiments. The source inventory and exclusion decisions are available in the repository. No patient-level data are redistributed.

### Comparators and validation

The historical protocols used fixed Ridge regression (alpha=1) and leave-one-donor/person-out validation for the principal activity, clearance and clinical PK comparisons. Baseline arms varied: training mean where no qualified conventional predictors were provided; age/sex or age/sex/weight where measured; limited CYP3A genotype data in the midazolam study. RNA qPCR, targeted proteins, functional probe activities and untargeted metabolomic PCs were distinct feature classes. The NCI60 ancillary analysis used repeated cell-line-disjoint folds and a tumor-type comparator. Endpoint-specific transformations and prediction scales were retained; therefore absolute MAEs cannot be compared across studies.

Imputation, scaling, PCA and outcome regressions in the clinical historical benchmarks were fitted on training subjects. The metformin source reader initially screened feature availability across all baseline samples; the Jarmusch source matrix was globally processed upstream. These are unsupervised transductive dependencies, not demonstrated outcome leakage. A subsequent exploratory sensitivity analysis screened feature availability solely in each training fold (at least 75% of distinct training donors), compared fixed PCA dimensions 1, 3 and 5 and a log-response alternative, and re-estimated all models in 199 within-sex molecular-matching permutations and 199 donor bootstraps. In each bootstrap, all copies of the held-out donor were excluded from training and losses were weighted by donor multiplicity. These bootstrap quantiles describe sensitivity to donor resampling and model fitting, not a calibrated confidence interval for external performance. The source and historical estimates were first reproduced. The random seed for randomized PCA also changed; the sensitivity analysis does not isolate the effect of feature filtering alone.

For ARIANA, the exploratory protocol was fixed before individual numeric outcomes were read or models fitted, with prior published correlations already known. Source identity, 47 unique complete records, raw measured trough units and five published correlations were verified. A fixed log-response Ridge(alpha=1) and training-only scaling were applied using identical leave-one-person-out splits. Clinical predictors were age, sex, log dose and CYP2D6 inhibitor use; the primary reference additionally included the genotype-derived CYP2D6 activity score. The main augmented model added ln(OH-solanidine/solanidine). SSDA/solanidine and the mean of both log ratios were prespecified secondary predictors; clinical-only, marker-only and clinical-plus-marker models were also compared. No drug-derived metabolite ratio or outcome-derived dose-normalized concentration was used as a predictor. Raw-response Ridge and log-response ordinary least squares were sensitivity analyses. For the primary contrast, 199 within-dose/sex-stratum marker permutations and 199 donor-resampled refits were performed, excluding all copies of each held-out donor in bootstrap training. The diagnostic permutation does not preserve all covariate-marker dependencies; bootstrap quantiles are descriptive rather than calibrated external-risk intervals.

Each historical contrast was recalculated as 100 × (MAE_augmented/MAE_reference − 1). Negative values denote reduced error. Historical paired-loss bootstrap intervals were preserved in their original scale; they do not capture all model-estimation variability or independent-site generalization. For EPA, both multiplicity-adjusted bootstrap intervals and 199 within-sex RNA-matching permutations were available; these address distinct questions. Because studies, outcomes and arms are heterogeneous and repeated within donors, no pooled effect, global significance test or ranking of molecular layers was estimated. This synthesis is exploratory.

A post hoc ARIANA instability diagnostic reused the exact original 199 bootstrap samples. It quantified the maximum absolute standardized held-out predictor across folds within each resample, and compared its median in the upper delta-MAE decile against other resamples. A separate nested leave-one-person-deleted analysis re-evaluated all 47 reduced datasets; none was selected for the final model. MALE was a sensitivity endpoint only.

### Molecular and clinical sources

Liu et al. provided paired hepatic qPCR and microsomal activities for eight CYP enzymes. Wegler et al. provided paired human hepatocyte and liver microsome CYP abundance and derived intrinsic clearance for five substrates. The Latham studies shared a 21-donor microsome panel and functional probes; imatinib clearance was quantifiable in 17 donors, while metabolite formation was a separate endpoint. Lanphier et al. provided NAT genotype-derived phenotype, probe activities, targeted peptide abundance and sulfamethoxazole metabolite formation, permitting four alternative models in 15 common-case donors. Rotroff et al. provided 384 predose GC-TOF features and individual metformin AUC and renal clearance for 32 of 33 subjects. Jarmusch et al. provided a locally acquired GNPS processed MS1 archive with 13 baseline plasma samples matched to apparent oral midazolam clearance and limited CYP3A PGx (12 with a day-9 endpoint after cefprozil). Day 9 is a later measurement in the same cohort, not an external validation. Sarömba et al. provided an author-linked workbook of 47 patients on stable twice-daily metoprolol (95 or 190 mg/day) with raw measured trough, dose, clinical variables, CYP2D6 genotype-derived activity score and two targeted solanidine-derived log metabolic ratios. Biomarkers and trough were measured contemporaneously; this supports cross-sectional held-person prediction, not prospective initial dosing. The separate NCI60 analysis matched 47 cell-line identities across sources, not contemporaneous specimens.

## Results

### Molecular expression and function
In the EPA panel (Figure 1A), corresponding RNA improved point-estimate activity prediction for seven of eight CYPs (range of MAE reductions among those seven: 2.1–17.9%). CYP2E1 showed a 0.49% increase in MAE. CYP1A2, CYP2B6 and CYP3A4 had favorable Bonferroni-adjusted descriptive paired-loss intervals. Four endpoints, including CYP2D6, beat all 199 within-sex molecular mismatches. The CYP2D6 adjusted bootstrap interval included zero; the negative control therefore does not establish a robust predictive gain by both criteria.

### Targeted protein abundance and in-vitro drug metabolism
Relative log-MAE reductions (Figure 1B) for midazolam, omeprazole and diclofenac in intact hepatocytes were 62.6%, 52.4% and 38.6%, with favorable unadjusted descriptive intervals. Bupropion showed little change; bufuralol worsened. In microsomes none of the five individual unadjusted intervals excluded zero. The same donor panel was used across systems; no formal between-system interaction was estimated.

For tucatinib and imatinib, targeted CYP protein predictors reduced source-scale MAE by 67.3% and 50.9% relative to training means. These are comparisons with a weak but available reference, not with a full clinical or genomic model. Additional enzyme-probe activities reduced MAE relative to proteins alone by 12.7% and 3.9%, respectively, but both intervals included zero. For N-desmethyl-imatinib formation, the combination improved on protein alone but not on activity alone. The shared donors and nonquantifiable imatinib outcomes restrict inference. In the 15 common-case NAT donors, protein alone was worse than the training mean, whereas functional activity and genotype-derived phenotype were numerically better; all descriptive intervals included zero. The findings demonstrate that case matching can change apparent conclusions.

### Clinical pharmacokinetics

Figure 2 summarizes clinical incremental comparisons without pooling the studies.

| Endpoint | Biological n | Reference MAE | Added-omics MAE | Relative delta (%) | Historical paired loss delta 95% interval (source units) |
|---|---:|---:|---:|---:|---|
| Metformin AUClast 0–24 | 32 | 2826.0472 | 2825.0240 | −0.04 | −592.81, +681.07 |
| Metformin renal clearance | 32 | 115.1113 | 118.1449 | +2.64 | −11.97, +21.60 |
| Midazolam oral CL/F day 1 | 13 | 7.343413 | 9.888019 | +34.65 | +0.4421, +5.9959 |
| Midazolam oral CL/F day 9 | 12 | 4.601193 | 4.748841 | +3.21 | −0.4273, +0.6899 |

Absolute units require source-table confirmation; relative differences are dimensionless within the historical analysis. In metformin, the near-zero AUC MAE reduction accompanied worse RMSE and P20 (56.25% to 50%); renal clearance RMSE also increased. The omics-only AUC model had a lower MAE than clinical-only, but was a distinct exploratory comparator, not evidence that adding omics improves prediction. In midazolam, omics increased MAE relative to clinical plus limited PGx at both dates. Relative to sex/weight alone, adding PGx and omics increased MAE by 43.82% and 19.19%, respectively; this contrast does not isolate an omic effect. The day-1 model also performed worse than all 25 historical molecular-matching negative controls. Small sample size and incomplete clinical covariates preclude a general claim against metabolomics.

### Clinical sensitivity analysis (metformin)

The original data and historical primary MAEs were reproduced within 0.1%. All 384 features qualified in each ordinary training fold. Relative MAE differences (augmented vs demographic reference) for PCA1/3/5 were +3.15%, −0.04% and −3.38% for AUC, and +3.13%, +2.64% and +4.56% for renal clearance. The log-response sensitivity yielded −0.04% and +2.64%, respectively. For PCA3, clinical-only, omics-only and combined MAEs were 2826.05, 2672.98 and 2824.94 (AUC), and 115.11, 121.34 and 118.15 (renal clearance). AUC P20 declined from 56.25% to 50.0%; renal clearance P20 remained 37.5%. The one-sided empirical permutation p values were 0.295 and 0.410, respectively (199 within-sex permutations per endpoint; not an exact conditional association test). All 199 donor-resampled refits per outcome completed; the descriptive 2.5–97.5% delta-MAE quantiles were [−939.71, +1270.65] and [−21.86, +37.27], respectively. These sensitivity results do not establish incremental benefit or equivalence. Full aggregate outputs and execution provenance are provided in [the robustness report](metformin_robustness_results.md).

The Rotroff cohort comprised non-diabetic adults with normal screening laboratories; the molecular sample was obtained before a two-dose metformin protocol. The related Stocker study reports transporter genotyping and creatinine clearance, but the verified Rotroff PK worksheet contains no recognizable genotype column and a single renal candidate header of unverified baseline timing. Genotypes from group-level published results and postdose or outcome-derived renal measures cannot be used as baseline predictors. Source-scale units were retained pending exact workbook mapping; Stocker provides likely AUC and clearance units but not a verified row-level mapping for this extraction.

### Targeted clinical molecular phenotype: metoprolol (ARIANA)

All 47 original patients contributed to every arm (Figure 3). The published correlations of both endogenous ratios with the drug-derived ratio were reproduced (0.9071 and 0.9464); correlations with raw trough were −0.5131 and −0.5332, and that of the CYP2D6 activity score was −0.2877. An independent numerical implementation reproduced the eight primary MAEs within 10⁻⁸ ng/mL.

| Fixed log-response Ridge model | MAE (ng/mL) | RMSE (ng/mL) | P20 (%) |
|---|---:|---:|---:|
| Training geometric mean | 58.66 | 101.61 | 10.64 |
| Clinical | 51.21 | 86.95 | 8.51 |
| Clinical + PGx | 47.45 | 80.07 | 12.77 |
| OH-solanidine ratio alone | 66.54 | 127.77 | 14.89 |
| Clinical + OH-solanidine ratio | 40.80 | 62.76 | 23.40 |
| Clinical + PGx + OH-solanidine ratio (primary) | 42.89 | 70.32 | 19.15 |
| Clinical + PGx + SSDA ratio (secondary) | 36.72 | 57.10 | 31.91 |
| Clinical + PGx + mean log-ratio score (secondary) | 42.32 | 75.07 | 25.53 |

Adding the primary OH ratio reduced MAE by 4.56 ng/mL (9.62%). The directional gain persisted with raw-response Ridge (7.35%) and log-response OLS (6.18%). The 199 diagnostic permutations gave an empirical one-sided p of 0.010. However, the 199 donor-refitted bootstrap delta-MAE quantiles were [−16.16, +3.80, +601.52] ng/mL (2.5th, median and 97.5th percentiles). This marked instability does not establish predictive superiority. The SSDA and mean-score secondary point estimates reduced MAE by 22.62% and 10.81%; these were not evaluated by the primary uncertainty procedure. Clinical plus OH without genotype had a lower point MAE than clinical plus genotype plus OH; this does not establish genotype redundancy. The marker-only arm worsened raw MAE and even the best P20 remained low. A post hoc diagnostic reproduced all original bootstrap MAE quantiles. The augmented model reduced MALE in 82.4% of resamples, but MAE in only 38.7%. Median maximum held-out standardized predictor distance was 8.55 in the upper delta-MAE decile versus 5.01 otherwise; the association of maximum distance with log1p of positive delta-MAE was r=0.735. Across 47 overlapping nested leave-one-person-deleted datasets, 93.6% retained a favorable MAE contrast. The findings are consistent with resampling-induced extrapolation amplifying errors on the original concentration scale, not a proof of a specific causal predictor. No case or resample was removed; the primary criterion was unchanged. See [ARIANA protocol](ariana_protocol.md), [results](ariana_results.md) and aggregate execution output. This independent cohort from the earlier drug tasks provides a complementary clinical example, not external validation of a trained model.

### Ancillary PD analysis
In 47 matched NCI60 line identities, adding metabolomic PCs to RNA PCs increased MAE for doxorubicin growth inhibition (3.24% without tumor adjustment and 5.04% with adjustment). This supports neither a clinical PK conclusion nor superiority of a specific molecular layer. Tissue/assay differences and upstream processing complicate interpretation.

## Discussion

The principal observation is not universal failure or universal benefit. Targeted molecular measurements sometimes carried substantial predictive information for a mechanistically proximal measured function. By contrast, the tested global predose metabolomic representations did not establish incremental clinical PK improvement. The ARIANA targeted CYP2D6 phenotype yielded a favorable but unstable held-person-out signal. The source authors already established associations with trough concentrations; our incremental fixed-model evaluation adds a prediction-focused perspective rather than a new biomarker discovery. In particular, resampling highlighted instability under covariate extrapolation. Because the regression is fitted on log concentrations, modest errors on that scale may become large absolute errors after exponentiation. The favorable relative-error diagnostic does not rescue the primary raw-scale MAE contrast. A mechanistically targeted feature is plausible, but these observational comparisons do not isolate targeting from differences in drug, endpoint, population, assay and baseline. Neither the negative broad-omics findings nor the targeted signal can be generalized to all clinical PK.

Biological proximity is a plausible explanation: abundance of a relevant enzyme can inform substrate metabolism, while broad metabolomic variation may be driven by processes unrelated to the drug's disposition. Intact-cell and microsomal systems differ in transport, binding and experimental conditions. The observed protein performance across systems is not a controlled mechanistic experiment, and causal attribution to these differences is not justified. Metformin renal handling is strongly influenced by transport and renal function, whereas midazolam oral CL/F also includes bioavailability. Therefore neither the untargeted PCs nor a weak baseline can be assumed to quantify drug-specific functional state.

The contrast between molecular association and predictive information is particularly important for precision dosing. A biomarker may be biologically plausible yet add little to the patient-specific information already available. Conversely, an apparent gain against the training mean does not demonstrate added value beyond measured genotype, function or clinical covariates. Comparing all layers requires simultaneous measurements in the same biological units; this is not available across the evaluated clinical studies. Functional probe activity is not a second omics layer. RNA-based network methods cannot be assessed against untargeted metabolomics as though both measured the same representation. No claim is made for SWEET, NetPK, multiomics superiority, PopPK estimation, or clinical dose selection.

The proposed evidence framework therefore separates (i) source integrity and timing; (ii) prediction of molecularly proximal functions; (iii) incremental clinical PK prediction over the best available conventional reference; and (iv) transportability and decision utility. A future study should prioritize matched measurements, adequate sample size, mechanistically specified features and genuine independent validation.

### Limitations
Retrospective selection of available datasets, heterogeneous outcome definitions and predictor sets, correlated donor endpoints, limited sample sizes, potentially transductive upstream feature processing, incomplete source-unit verification for two clinical datasets, limited PGx and renal covariate adjustment, and absence of independent clinical validation. Historical paired-loss intervals do not include full refitting variability. The additional metformin donor-resampled refits address sensitivity to retraining but are not independent validation or calibrated intervals for the external prediction risk. The selected protein studies mostly compare with a training mean. Missing or unavailable data are not failed efficacy tests. This work does not compare the intrinsic merit of RNA, protein and metabolites across independent cohorts. No causal or clinical benefit claims are warranted.

## Conclusion
The incremental predictive value of molecular measurements is context-dependent. In the evaluated datasets, several targeted in-vitro associations translated into improved held-donor predictions, but broad clinical predose metabolomics did not establish meaningful gains. A targeted CYP2D6 clinical biomarker showed an exploratory gain with marked resampling instability. Future evaluations should prioritize same-patient molecular–PK linkage, an adequate conventional comparator, prospective timing and external validation.

## Study highlights

**What is the current knowledge on the topic?** Molecular measurements may reflect pharmacological variability, but biological association does not establish added predictive value.

**What question did this study address?** Do molecular features improve held-biological-unit-out prediction beyond conventional information in available paired pharmacological datasets?

**What does this study add to our knowledge?** Targeted molecular measurements improved several in-vitro predictions. Untargeted predose metabolomics did not establish clinical PK gains, whereas a targeted CYP2D6 phenotype yielded a favorable but unstable clinical signal.

**How might this change drug discovery, development, and/or therapeutics?** Molecular covariates should be qualified against credible references, with matched biological units, appropriate sampling chronology and independent validation rather than assuming that additional layers improve prediction.

## Acknowledgements and declarations — author review required

AI assistance was used in drafting, figure preparation, coding and checking analyses; authors must independently verify all scientific decisions and outputs and confirm compliance with the chosen journal’s AI policy before submission. Authorship, affiliations, corresponding author, funding, conflicts, original-study approvals and institutional requirements for secondary analyses are to be verified and completed by the authors. No new enrollment or intervention is reported. No new IRB exemption or approval is asserted.

## References — primary source identifiers (final bibliographic formatting pending)
- Liu et al. DOI 10.1080/00498254.2020.1867929; data DOI 10.23719/1519197.
- Wegler et al. DOI 10.1021/acs.molpharmaceut.1c00053.
- Latham et al. DOI 10.1016/j.dmd.2025.100061 and 10.1016/j.dmd.2025.100196.
- Lanphier et al. DOI 10.1016/j.dmd.2025.100195.
- Rotroff et al. DOI 10.3389/fphar.2016.00135.
- Stocker et al. DOI 10.1038/clpt.2012.210 (related clinical protocol and PK calculation context).
- Jarmusch et al. DOI 10.1111/cts.12785.
- Sarömba et al. DOI 10.3389/fphar.2026.1812007 (ARIANA metoprolol; author-linked original workbook).
- NCI60 mixOmics and IntLIM source references: verify exact citations from original reports before submission.
- Context for renal handling: Graham et al. Clinical pharmacokinetics of metformin, PMID 21241070.
- Context for CYP3A phenotype biomarker specificity: Yee et al. DOI 10.1002/cpt.70489 (not a reanalyzed dataset).


## Data and code availability
Original sources and analysis provenance are linked by the [aggregate table](aggregate_contrasts.csv) and existing source-specific reports. Private or rights-restricted source rows are not redistributed. The source scripts and aggregate summary are available subject to the repository license and upstream rights. The ARIANA author-linked workbook was analyzed in memory; no individual values are redistributed, and reuse conditions need author review. No claims of independent clinical reproducibility for the locally sourced Jarmusch archive. Final ethical/data governance and author contribution statements are pending.

## Figure legends

**Figure 1. Targeted in-vitro molecular predictors.** Relative MAE change after adding the measured corresponding CYP transcript to age and sex (A) or using a measured corresponding CYP protein versus a training mean for log intrinsic clearance (B). HH, human hepatocytes; HLM, human liver microsomes. Negative values denote lower errors. Original study-specific uncertainty and the shared-donor structure are reported in the aggregate table. No comparison across different outcome scales is inferred. [Vector figure](figures/figure1_in_vitro.svg).

**Figure 2. Incremental clinical molecular information.** Untargeted predose metabolomic PCs (A) and targeted contemporaneous CYP2D6 phenotypes (B) compared with each study's available clinical or clinical-plus-PGx reference. Estimates are internal held-person predictions. Differences between panels do not isolate the effect of mechanistic targeting; populations, assays, endpoints and timing differ. Secondary ARIANA markers are labeled as such. [Vector figure](figures/figure2_clinical.svg).

**Figure 3. Fixed ARIANA regression models.** Mean absolute error (A) and percentage of predictions within 20% of the observed concentration (B) for raw metoprolol trough in 47 complete cases. Gray denotes the clinical-plus-PGx reference, dark teal the primary augmented model. Other arms are alternative or secondary comparisons; their numerical rankings do not constitute confirmed superiority. [Vector figure](figures/figure3_ariana.svg).

## Supporting information

Table S1. Historical aggregate contrasts and source-specific uncertainty (41 comparisons). Table S2. Additional original-source metformin robustness and ARIANA aggregate outputs, including diagnostic uncertainty. Methods S1. Source identity, timing, fixed-model contracts, reproduction commands and interpretation boundaries. These are currently repository files; journal-ready supplement packaging and author review remain to be completed.
