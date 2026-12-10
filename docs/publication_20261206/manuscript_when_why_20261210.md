# When and why can molecular phenotypes improve pharmacokinetic prediction? A mechanistically informed multi-cohort evaluation

Author-review manuscript | 10 December 2026 | Clinical and Translational Science — Original Research (provisional)

## Abstract

Molecular measurements may capture determinants of drug disposition beyond conventional covariates, but their predictive value is heterogeneous. We examined three determinants: relevance of the measured pathway, information remaining after conventional predictors, and sensitivity of pharmacokinetic (PK) outcomes to pathway activity. An analytical model linked these determinants to the potential reduction in prediction error; simulations illustrated the effects of measurement noise and sample size. In 92 human liver donors, matching cytochrome P450 (CYP) transcripts reduced held-donor mean absolute error (MAE) by 9.6% on average, versus 2.3% for alternative CYP transcripts, and outperformed both fixed unsupervised and supervised one-component representations in five of eight activity assays. In 47 metoprolol-treated patients, adding solanidine-derived CYP2D6 markers to clinical and genotype-derived predictors reduced trough MAE by 9.6% (primary) and 22.6% (secondary); corresponding log-trough mean squared error (MSE) reductions were 23.1% and 52.5%. Raw-scale refit ranges included zero. A predose creatinine feature improved metformin point predictions relative to global metabolomic components, but added value beyond measured renal function was unestablished. In 21 liver microsome donors, a literature-weighted CYP activity score reduced tucatinib clearance MAE by 17.0% versus equal weighting, with descriptive uncertainty spanning zero. These exploratory findings support qualification of molecular predictors according to pathway relevance, conditional information and PK sensitivity rather than molecular data volume alone. Clinical utility requires independent prospective validation.

## Introduction

Interindividual variability in drug disposition arises from genetic, physiological, environmental and treatment-related factors. Transcript abundance, protein abundance and metabolites can provide information about the functional state of drug-metabolizing enzymes, transporters or organs that is not captured by conventional covariates. Mechanism-informed molecular biomarkers have therefore been proposed to improve exposure and drug–drug interaction prediction. [1–3] However, biological association is not equivalent to useful prediction in a new individual.

Three distinct questions arise before a molecular measurement is added to a PK model. Does it reflect a relevant biological process? Does it provide information not already captured by the reference predictors? Does variation in that process materially affect the PK outcome of interest? Even when all three conditions are met, measurement noise and estimation error can limit the attainable improvement. The same marker can consequently be informative for one drug, endpoint or clinical setting but not another.

Studies linking hepatic expression and protein abundance to enzyme activity [4–7] and clinical pharmacometabolomic studies [8,9] provide complementary opportunities to examine these questions. We used an analytical model, controlled simulations and exploratory reanalyses of matched human tissue and clinical datasets to investigate when and why molecular phenotypes may improve prediction. The objective was not to discover a new biomarker or regression algorithm, but to examine determinants of incremental prediction and the limits of translation from biological function to clinical PK.

## Materials and methods

### Study design and reference models

We conducted a retrospective structured reanalysis of original-source datasets with traceable biological matching, measured pharmacological outcomes and a comparative prediction arm (Table 1). The source-family inventory (Methods S1) documents eligible, unavailable and excluded datasets. This is not a systematic literature review or a prospectively registered confirmatory study. Historical results were known before the follow-up protocols; all follow-ups are exploratory. Pharmacodynamic datasets are reported separately in Supporting Information.

Principal models used fixed ridge regression (alpha=1) and leave-one-donor/person-out validation; historical Human Liver Cohort (HLC) analyses used five donor-disjoint folds. References differed according to available data: training mean, age and sex, demographic variables, or clinical predictors with limited pharmacogenetics (PGx). Final-stage preprocessing and regressions were fitted within training folds. Upstream source processing could have involved the entire cohort. Relative MAE change was 100 × (MAE augmented / MAE reference − 1); negative values indicate lower error. Log-response MSE was a supplemental diagnostic, not a replacement for raw-scale MAE. Historical paired-loss bootstrap ranges do not capture full refitting variability. Grouped refits excluded all copies of the held-out unit and weighted losses by resampled multiplicity; their quantiles characterize resampling instability rather than calibrated external-risk confidence intervals. Outcomes and donors recur across comparisons, so no pooled effect or global significance test was estimated.

### An information–sensitivity framework

Let Y be a transformed PK outcome, B the available reference information, Z a latent relative pathway activity on the log scale, and M a molecular marker. For squared-error prediction, the difference between the optimal prediction risks using B and using (B,M) is

ΔR = E[(E[Y | B,M] − E[Y | B])²].                                      (1)

This follows from conditional expectation and does not assume a particular predictor. To illustrate its pharmacological interpretation, suppose Y = g(B) + sZ + ε, with E[ε | B,Z,M]=0; Z | B is Gaussian with constant variance v; M = Z + η, where η is independent Gaussian noise with variance τ². Then

ΔR = s² v²/(v + τ²) = s² × v × v/(v + τ²).                            (2)

The factors represent sensitivity of the endpoint to pathway activity, residual activity variability conditional on B, and conditional measurement reliability. The expression is an oracle MSE reduction under these assumptions, not an MAE formula, a causal effect or an empirical decision threshold. A marker must first measure or predict the relevant process; a mismatched marker need not satisfy this measurement model. For multiple correlated Gaussian activities with linear sensitivity vector s and conditional covariance Σ, the analogous conditional risk reduction is sᵀ(Σ − Σpost)s, where Σpost is the Gaussian posterior covariance after measurement.

For linear PK with constant dose and bioavailability and additive parallel clearances, let f be the pathway's fractional contribution at reference activity. Then CL/CLref = (1−f) + f exp(Z), and the change in log AUC relative to reference is −log[(1−f) + f exp(Z)]. Its local sensitivity at Z=0 is −f. Variable bioavailability, extraction, nonlinear clearance or changing dosing can alter this sensitivity; a fraction metabolized is not a universal sensitivity for every PK endpoint.

We simulated this nonlinear log-AUC model in 72 settings: f ∈ {0, 0.2, 0.8, 1}; reference R² for log activity ∈ {0, 0.75, 1}; marker noise SD ∈ {0.1, 0.5, 1}; training n ∈ {32, 400}. Total log-activity variance was 0.25, independent log-AUC noise SD 0.2. Each setting used 200 training replicates and a shared independent 2,000-person test set (seed 20261209). Conditional means were calculated by 24-node Gauss–Hermite quadrature; oracle gain was averaged over the test draws. Fixed ridge models with training-only scaling estimated prediction performance. Simulations illustrate the model's implications, not empirical frequencies or drug-specific thresholds.

### Biological relevance and functional measurements

In Liu et al.'s liver qPCR/activity data [4], eight matched transcript/activity pairs were qualified (CYP2C8 activity was available but its paired transcript was not). The common-case analysis used 92 donors and identical folds for age/sex alone, age/sex plus each of eight log1p-transformed CYP transcripts, one or three principal components (PCA), all eight transcripts, or one supervised partial least squares score (PLS1). Outcomes were log1p activity, back-transformed for raw MAE. PLS1 was fitted on train-standardized molecular features and the training log1p outcome; held-out scores used X alone. The clinical-plus-score design was standardized and fitted by the same ridge procedure. Equal score dimension does not imply equal estimation complexity. Alternative CYPs are specificity comparators, not inert controls. The 64 comparisons share donors and genes; matrix summaries and ranks are descriptive. For targeted versus PCA1 and PLS1, 1,999 common-index paired-loss resamples gave 99.375% descriptive ranges for eight assays.

Historical HLC analyses [5,6] compared matching probes, a broader CYP/POR/transporter panel, and whole-transcriptome PCA8 for five prespecified activities, with a limited matched SNP subset for three activities. HLC and EPA have different documented tissue procurement pathways but donor non-overlap is unverified. Wegler et al. [7] provided matched human hepatocyte and liver microsome protein abundance and intrinsic clearance. Selected clearance columns used conventional scaling of substrate-depletion-derived unbound clearance, not CYP-normalized outcomes; shared denominators may still induce coupling. Fixed ridge on log clearance compared corresponding log protein abundance with the training mean. Latham et al. [10,11] provided the same 21 microsome donors for tucatinib and imatinib; four nonquantifiable imatinib clearances were retained as missing. Proteins, functional probe activities and their combination were compared. Lanphier et al. [12] supplied an additional NAT/SMX formation dataset (15 common-case donors; Table S1). Functional activity is not a second omics layer.

### Conditional information and clinical PK

For EPA and ARIANA, we fitted separate ridge models of the transformed outcome and marker on the reference covariates, excluding each evaluated donor/person. We summarized the Pearson correlation between held-out residuals, marker out-of-fold R² relative to a training-mean prediction, and incremental log-response MSE. Raw MAE parity with the historical analyses was required before reporting. Residual association and prediction gain are mathematically related and calculated on the same overlapping folds; the diagnostic is not independent confirmation or a causal estimate.

Rotroff et al. [8] supplied 384 predose metabolomic features and measured metformin exposure and renal clearance for 32 participants per endpoint. Age, sex and weight formed the reference. The global PCA analysis and its fold-local screening sensitivity were retained; the original availability screen used all baseline subjects. On identical subjects, a named creatinine feature was compared with PCA1 and PLS1; creatinine plus urea versus PCA2 was secondary. Features were screened for availability and imputed, scaled and summarized using training donors only. The source protocol [13] includes postdose serum creatinine measurement; the worksheet serum creatinine field has unverified timing and was excluded, as were outcome-derived renal measures. Metabolomic intensity is not a calibrated renal laboratory value or specific OCT2/MATE phenotype. The original source dimensional identity verified AUC units (ng·h/mL) and renal clearance (mL/min; Table S9). Jarmusch et al. [9] supplied 13 baseline and 12 later midazolam CL/F observations in the same participants, with predose global PCs and limited CYP3A genotype. Day 9 is not an independent cohort.

In ARIANA [14], 47 patients had measured metoprolol trough, clinical variables (age, sex, log dose, inhibitor intake), genotype-derived CYP2D6 activity score (AS), and contemporaneous dietary solanidine-derived log ratios: OH-solanidine/solanidine (OH) and 3,4-secosolanidine-3,4-dioic acid/solanidine (SSDA). The fixed primary marker was OH; SSDA and mean score were secondary. Ridge predicted log trough. Clinical, clinical+AS, clinical+marker and clinical+AS+marker models were compared on the same participants, with log weight or BMI added separately as sensitivity analyses. Drug-derived metabolite ratio was not a predictor. For metformin and ARIANA, selected contrasts underwent 199 grouped refits. Details of historical permutations, missingness, transformations and uncertainty are in Methods S1 and Tables S1–S9.

### Pathway-weighting pilot

To explore whether pharmacological weights can improve the mapping from functional phenotype to metabolism, we evaluated tucatinib on the 21 original Latham microsome donors. [10] The source reports recombinant CYP2C8/CYP3A4 relative contributions of 27/73%, which differ from clinical DDI estimates. We used these as a candidate prior, not as measured donor-specific microsome fractions. CYP2C8 and CYP3A probe activities were normalized by their respective training-fold medians and combined using fixed weights 27/73, 50/50, reversed 73/27, or either probe alone. A nonnegative scale through the origin was fitted in each training fold. We reproduced the historical two-protein and two-activity ridge MAEs before comparison and calculated descriptive paired-loss ranges versus equal weighting (1,999 resamples). This evaluates functional-phenotype mapping for one drug, not the value of adding an omics layer or a cross-drug test of fraction metabolized.

## Results

### PK sensitivity, residual variability and measurement noise

In simulation, the oracle gain was zero when the pathway had no influence on AUC (f=0) or when B fully explained its activity (reference R²=1). At marker noise SD 0.5 and training n=32, the estimated model improved MSE in 52.5% of replicates for f=0.2 and reference R²=0.75, compared with 94.5% for f=0.8 at the same R² (Figure 1). With f=0.2 and R²=0.75, reducing noise SD from 1 to 0.1 increased this fraction from 37.5% to 88.5%; increasing training n from 32 to 400 at noise SD 0.5 increased it from 52.5% to 99.5%. At f=0, adding a noisy marker typically worsened estimated performance despite zero oracle gain. These outcomes are conditional on the specified simulated data-generating process.

### Biological specificity is informative but imperfect

In the 92 complete EPA donors, the matched transcript reduced raw MAE by 9.58% on average across eight assays versus 2.29% for the 56 alternative transcript–activity combinations (Figure 2A). The matched transcript ranked first in five of eight assays and beat the median of alternative transcripts in six; the median within-assay difference was −6.64 percentage points. Matching RNA outperformed both PCA1 and PLS1 for the same five assays. The descriptive 99.375% ranges favored targeting against PCA1 for CYP1A2 and CYP2D6, and against PLS1 for CYP1A2 and CYP2C19. The exceptions, CYP2C9, CYP2E1 and CYP4A11, show that matching identity alone does not ensure the best prediction.

Historical HLC results (387–397 donors per assay) showed improved MAE with targeted transcripts versus age/sex in ten of ten assays; targeted probes beat the broader panel in nine of ten and whole-transcriptome PCA8 in five prespecified assays (Table S4). In Wegler, protein abundance reduced log-MAE by 38.6–62.6% for three of five hepatocyte substrates; microsomal estimates were less consistent (Table S1). These results support pathway-informed selection at the functional level without establishing an optimal molecular layer.

### Information beyond the available reference

In EPA, RNA residual correlations with activity ranged from 0.13 to 0.58. CYP2B6, CYP2D6, CYP1A2 and CYP3A4 had log-response MSE reductions of 31.8%, 27.7%, 26.0% and 21.8%, respectively, while CYP2C19 and CYP2E1 had little or no gain (Figure 2B). Thus, a poorly predicted marker is not necessarily a useful marker: residual association with the target also matters. In HLC, RNA improved all three limited SNP-adjusted point predictions, but adding the SNP to RNA gave small or inconsistent gains. In the Latham panel, adding probe activity to protein abundance reduced point MAE by 12.7% for tucatinib and 3.9% for imatinib; both paired-loss ranges crossed zero. Protein plus activity did not outperform activity alone for the metabolite peak-area-ratio endpoint.

Global predose metabolomics did not establish incremental gains for metformin and midazolam (Table S1). The historical metformin PCA3 reduced AUC MAE by only 0.04% and increased renal-clearance MAE by 2.64% versus demographics. Midazolam day-1 and day-9 global-PC models increased MAE by 34.65% and 3.21% versus the available clinical+PGx reference; these observations came from the same small cohort. In metformin, the creatinine feature reduced point MAE by 15.0% for AUC and 8.8% for renal clearance versus demographics, by 17.5% and 11.5% versus PCA1, and by 11.5% and 33.4% versus PLS1 (Figure 3A). All favorable grouped-refit ranges included zero (Table 2). The two-marker comparison was also favorable versus PCA2, but no verified routine predose renal covariate was available.

In ARIANA, adding OH to clinical predictors lowered MAE from 51.21 to 40.80 ng/mL (20.3%), whereas adding it to clinical+AS lowered MAE from 47.45 to 42.89 ng/mL (9.6%; Figure 3B). Marker out-of-fold R² from clinical+AS was 0.041 for OH and 0.080 for SSDA; residual correlations with log trough were −0.529 and −0.746, respectively. Log-trough MSE fell by 23.1% and 52.5%. These descriptive diagnostics indicate information not captured by the specified reference model, not biological independence from genotype. After weight adjustment, raw MAE was 47.92 ng/mL for clinical+AS, 43.13 with OH and 36.89 with SSDA (reductions of 10.0% and 23.0%; Table 2). Uncertainty was substantial, especially for OH; even the secondary SSDA range included zero. No primary-marker switch was made.

### Mechanistic weighting of functional phenotype

For tucatinib, the candidate recombinant-informed activity score yielded MAE 1.735 µL/min/mg versus 2.091 with equal weighting, 2.815 with reversed weighting and 3.962 or 2.335 with CYP2C8 or CYP3A alone (Figure 4). The literature-weighted point estimate was 17.0% lower than equal weighting; the paired difference was −0.356 with descriptive 95% range [−1.050, +0.240]. Historical two-protein and two-activity ridge MAEs were 2.041 and 1.940, respectively. No paired uncertainty versus ridge was calculated. This pilot supports the plausibility of pathway-informed mapping; it does not establish a transferable quantitative relationship between pathway fraction and clinical benefit.

## Discussion

The principal finding is that molecular predictive value depends on the relationship between the measurement, the available information and the pharmacological outcome. A matching transcript was often more informative than alternative transcripts or fixed statistical summaries, but not universally. A marker could be poorly predicted from conventional covariates and still fail to explain activity. Moreover, a biologically relevant measurement may yield little improvement if the pathway has low influence on exposure or its activity is already adequately described. These distinctions provide a rationale for the heterogeneous results and complement existing mechanism-informed biomarker frameworks. [1–3]

The information–sensitivity model clarifies what would need to be established before clinical use. First, the measurement must reflect the relevant process in the relevant tissue and time window. Second, its conditional information should be evaluated against the clinical, genetic and exposure history actually available at the intended decision time. Third, the pathway's influence on the drug-specific endpoint should be quantified. Under the simplified assumptions, a highly reliable measure of a minor clearance pathway can contribute little to AUC prediction, while an imperfect measure of a major pathway may contribute substantially. Sample size and estimation complexity determine how much of the theoretical gain can be realized. This is an analytical explanation and simulation illustration, not an empirically validated scoring rule.

The liver comparisons provide direct evidence for the first condition and identify exceptions. Expression, protein abundance and functional activity are distinct quantities; post-transcriptional regulation, assay context and shared regulation could explain why matching RNA is not always optimal. [4–7] The HLC and EPA results cannot identify these mechanisms individually. The tucatinib pilot illustrates how a functional phenotype might be mapped to drug metabolism, but recombinant contributions and clinical DDI fractions are not interchangeable. [10] Quantitative pathway sensitivity must be matched to the system and endpoint, particularly when transport, binding or bioavailability intervene.

The clinical data illustrate the second condition. Metformin creatinine intensity may recover a conventional renal signal missing from the demographic reference; kidney function is already a recognized determinant of metformin disposition. [13,15] It is therefore not evidence of a novel renal biomarker or benefit over eGFR. In ARIANA, the reduced incremental OH gain after adding AS illustrates reference dependence. Solanidine-derived ratios can reflect CYP2D6 activity, but dietary exposure and sampling time matter. [3,14,16] The favorable residual diagnostic was obtained in the same patients as the prediction comparison and cannot establish the causes of residual variability. The wider absolute-scale refit ranges also caution against interpreting log-error improvement as reliable clinical utility. Prospective sampling, verified routine covariates, adherence and dosing history are needed.

Our findings motivate an explicit qualification strategy rather than indiscriminate inclusion of molecular variables. A future study should prespecify the drug, PK endpoint, decision time and reference predictors; estimate pathway sensitivity from independent PK/mechanistic information; characterize the conditional variation and measurement reliability of the biological process; and test incremental prediction on independent individuals. The relationship between predicted information gain and realized external improvement would then be a falsifiable quantitative hypothesis. Such qualification is consistent with criteria for omics-based predictors. [17] It is not possible to estimate all three factors independently from the present cohorts.

### Limitations

This is an exploratory reanalysis of available heterogeneous datasets, not a comprehensive or confirmatory review. Historical outcomes informed the follow-ups. Tissue assays are not systemic PK, repeated endpoints share donors, and HLC/EPA donor overlap is unknown. Reference models sometimes lack clinically important variables, particularly measured predose renal function; training mean is a weak functional comparator. The fixed PCA1 and PLS1 comparisons are not exhaustive supervised-learning benchmarks. The simulation assumes a single pathway, Gaussian activity and noise, additive clearance and constant bioavailability, and does not calibrate a clinical threshold. The pathway-weighting pilot is restricted to one drug and uses a prior from a different system. Residual diagnostics are mathematically related to gains and are not independent validation. Clinical sample sizes are small, refit ranges describe instability rather than calibrated external risk, and no prospective clinical utility has been established. Source-wide preprocessing of Rotroff, Jarmusch and HLC cannot be undone by fold-local modeling. The Rotroff workbook contains 38,016 finite integer values, inconsistent with an ordinary unrounded log1p matrix, but prior imputation remains unverified. HLC and processed Jarmusch private archives were not freshly rerun, and exact correspondence of the Jarmusch metadata scale to published CL/F units remains unverified. Full source and access conditions are reported in Table S9.

## Conclusion

Biologically selected molecular features can improve prediction of particular drug-metabolizing functions and yield favorable but uncertain clinical PK estimates. Their potential value is governed by pathway relevance, information beyond the reference model, measurement fidelity and sensitivity of the PK outcome. Independent studies are needed to quantify these determinants and validate the resulting predictions in clinical use.

## Study highlights

**What is the current knowledge on the topic?** Molecular phenotypes can reflect drug disposition, but biological association does not establish added predictive value.

**What question did this study address?** Under what pharmacological and informational conditions can molecular measurements improve PK prediction?

**What does this study add to our knowledge?** Matched-donor comparisons show imperfect biological specificity. Clinical residual diagnostics and simulations illustrate reference dependence, measurement reliability and pathway sensitivity. Clinical gains remain uncertain.

**How might this change clinical pharmacology or translational science?** Biomarker qualification should prioritize relevant pathways, credible reference information, measurement timing and prospective independent evaluation.

## Declarations

This secondary analysis did not involve new recruitment or interventions. Original-study approvals and access terms apply; institutional determination for this secondary analysis, authorship, contributions, affiliations, funding and conflicts require author confirmation. AI assistance included drafting, figure preparation, code generation, scientific planning and checking. Authors must independently verify the scientific decisions, executable code and outputs and confirm journal-policy eligibility before submission.

## Data and code availability

Analysis code, aggregate outputs, source checksums and execution provenance are available in Omics2PK (https://github.com/rberrah/Omics2PK/pull/151). Underlying data are available through original providers subject to their terms (Table S9). Original individual records are not redistributed. Reporting was informed by TRIPOD+AI. [18] Ancillary PD source references are [19–22].

## Tables and figure legends

Table 1. Study populations, measured outcomes and available reference information. [Table](supplement_when_why_20261210.md#main-table-1-study-populations). Donor numbers are per assay or shared panel, not independent pooled samples.

Table 2. Selected clinical incremental contrasts and 199 grouped-refit descriptive raw-scale delta-MAE ranges. [Table](supplement_when_why_20261210.md#main-table-2-selected-clinical-incremental-contrasts). Negative values favor the molecular predictor. Different outcomes and references must not be pooled.

Figure 1. Simulated information–sensitivity model. A, fraction of estimated models with lower log-AUC MSE at training n=32 and marker noise SD 0.5. B, gain frequency as marker noise and training size vary at f=0.2, reference R²=0.75. These are synthetic replicates, not clinical probabilities. [Vector figure](figures/when_why_figure1_simulation.svg).

Figure 2. Biological relevance and conditional information. A, EPA 8 × 8 relative raw MAE change matrix, with matching transcript/activity pairs outlined; n=92 common donors. B, held-out residual association and log-response MSE gain for the eight matched transcripts. The quantities in B are mathematically related and not independent evidence. [Vector figure](figures/when_why_figure2_specificity.svg).

Figure 3. Clinical reference dependence. A, fixed single-feature/score comparisons for metformin AUC and renal clearance on the same 32 participants per endpoint, relative to demographics. B, metoprolol raw trough MAE with clinical information, AS, OH or both on the same 47 people, without a body-size term. Weight/BMI-adjusted contrasts and descriptive uncertainty are reported in Table 2 and Table S5. [Vector figure](figures/when_why_figure3_clinical.svg).

Figure 4. Tucatinib functional-phenotype mapping in 21 microsome donors. Raw MAE for fixed candidate activity weights and historical ridge/mean references. The 27/73 prior was derived from recombinant enzymes, not donor-specific fractions; paired-loss ranges versus equal weighting are reported in Table S12. [Vector figure](figures/when_why_figure4_tucatinib.svg).

## Supporting information

Tables S1–S9 and Methods S1 preserve prior historical results, sensitivity analyses and source audits. Table S10: complete specificity matrix and conditional-information diagnostics. Table S11: simulation design and aggregate results. Table S12: tucatinib pathway-weighting pilot and paired-loss ranges. Figures S1–S2: historical supervised/unsupervised comparisons. All follow-ups remain exploratory. [New supplementary tables and derivation](supplement_when_why_20261210.md).

## References

1. Prasad B. Predicting pharmacokinetic variability and drug interaction risk using omics-based biomarkers. Clin Transl Sci. 2026;19:e70591. doi:10.1111/cts.70591.

2. Decaix T, et al. Plasma lipidomic analysis to investigate putative biomarkers of P-glycoprotein activity in healthy volunteers. Clin Transl Sci. 2023;16:1935–1946. doi:10.1111/cts.13601.

3. Bae S, et al. Exploratory evaluation of solanidine as an endogenous marker for CYP2D6-mediated drug-drug-gene interactions of venlafaxine in Koreans. Clin Transl Sci. 2026;19:e70564. doi:10.1111/cts.70564.

4. Liu J, et al. Expression of cytochrome P450 isozyme transcripts and activities in human livers. Xenobiotica. 2021. doi:10.1080/00498254.2020.1867929. Data: doi:10.23719/1519197.

5. Schadt EE, et al. Mapping the genetic architecture of gene expression in human liver. PLoS Biol. 2008;6:e107. doi:10.1371/journal.pbio.0060107.

6. Yang X, et al. Systematic genetic and genomic analysis of cytochrome P450 enzyme activities in human liver. Genome Res. 2010;20:1020–1036. doi:10.1101/gr.103341.109.

7. Wegler C, et al. Influence of proteome profiles and intracellular drug exposure on differences in CYP activity in donor-matched human liver microsomes and hepatocytes. Mol Pharm. 2021;18:1792–1805. doi:10.1021/acs.molpharmaceut.1c00053.

8. Rotroff DM, et al. Pharmacometabolomic assessment of metformin in non-diabetic, African Americans. Front Pharmacol. 2016;7:135. doi:10.3389/fphar.2016.00135.

9. Jarmusch AK, et al. Enhanced characterization of drug metabolism and the influence of the intestinal microbiome: a pharmacokinetic, microbiome, and untargeted metabolomics study. Clin Transl Sci. 2020;13:972–984. doi:10.1111/cts.12785.

10. Latham BD, et al. Impact of variation in CYP3A and CYP2C8 on tucatinib metabolic clearance in human liver microsomes. Drug Metab Dispos. 2025;53:100061. doi:10.1016/j.dmd.2025.100061.

11. Latham BD, et al. Interindividual variability in imatinib metabolism in human liver microsomes and primary human hepatocytes: impact of CYP2C8 and CYP3A phenotypes. Drug Metab Dispos. 2025;53:100196. doi:10.1016/j.dmd.2025.100196.

12. Lanphier RM, et al. NAT1 and NAT2 enzyme activity drive interindividual variability in sulfamethoxazole N-acetylation. Drug Metab Dispos. 2025;53:100195. doi:10.1016/j.dmd.2025.100195.

13. Stocker SL, et al. The effect of novel promoter variants in MATE1 and MATE2 on the pharmacokinetics and pharmacodynamics of metformin. Clin Pharmacol Ther. 2013;93:186–194. doi:10.1038/clpt.2012.210.

14. Sarömba JA, et al. Very strong correlations of metoprolol- and solanidine-derived metabolic ratios in a real-world cohort with a stable metoprolol drug regimen. Front Pharmacol. 2026;17:1812007. doi:10.3389/fphar.2026.1812007.

15. Graham GG, et al. Clinical pharmacokinetics of metformin. Clin Pharmacokinet. 2011;50:81–98. doi:10.2165/11534750-000000000-00000.

16. Müller JP, et al. Solanidine metabolic ratios for CYP2D6 phenotyping after a standardized potato meal. Front Pharmacol. 2026;17:1886427. doi:10.3389/fphar.2026.1886427.

17. McShane LM, et al. Criteria for the use of omics-based predictors in clinical trials: explanation and elaboration. BMC Med. 2013;11:220. doi:10.1186/1741-7015-11-220.

18. Collins GS, et al. TRIPOD+AI statement: updated guidance for reporting clinical prediction models that use regression or machine learning methods. BMJ. 2024;385:e078378. doi:10.1136/bmj-2023-078378.

19. Szakács G, et al. Predicting drug sensitivity and resistance: profiling ABC transporter genes in cancer cells. Cancer Cell. 2004;6:171–182. doi:10.1016/j.ccr.2004.06.026.

20. Rohart F, et al. mixOmics: an R package for 'omics feature selection and multiple data integration. PLoS Comput Biol. 2017;13:e1005752. doi:10.1371/journal.pcbi.1005752.

21. Siddiqui JK, et al. IntLIM: integration using linear models of metabolomics and gene expression data. BMC Bioinformatics. 2018;19:81. doi:10.1186/s12859-018-2085-6.

22. Puskarich MA, et al. Pharmacometabolomics identifies candidate predictor metabolites of an L-carnitine treatment mortality benefit in septic shock. Clin Transl Sci. 2021;14:2288–2299. doi:10.1111/cts.13088.
