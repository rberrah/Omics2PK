# Metformin robustness — original-source execution, 6 December 2026

**Executed, exploratory** — [run 47659012339](https://github.com/rberrah/Omics2PK/actions/runs/47659012339), job 146111999913, head b441fba14ab335769b31a305852d24b1f233bd22. Source hashes reproduced, historical primary MAEs within 0.1%, aggregate audit and synthetic guards passed. See [complete aggregate output](metformin_robustness_results.json). No individual records exported.

| Outcome | Clinical MAE | Omics-only MAE | Clinical + PCA3 MAE | Delta | Relative delta | Permutation p | Refit bootstrap descriptive 95% range |
|---|---:|---:|---:|---:|---:|---:|---|
| AUC | 2826.0472 | 2672.9811 | 2824.9352 | -1.1120 | -0.039% | 0.295 | [-939.714, 1270.647] |
| Renal clearance | 115.1113 | 121.3359 | 118.1497 | +3.0384 | +2.640% | 0.410 | [-21.857, 37.270] |

The 384 source-defined features qualified in every ordinary LOPO training fold. Both endpoints completed 199 permutations and 199/199 donor-resampled refits without failure. PCA1/3/5 relative changes: AUC +3.148%, -0.039%, -3.380%; renal CL +3.134%, +2.640%, +4.562%. Log-response sensitivity: -0.039% and +2.637%. P20 for AUC 56.25% reference vs 50% augmented; renal CL 37.5% both. No selection of best PCA count. Historical estimates remain separately archived. The randomized PCA seed also differs from the original; differences cannot be attributed exclusively to the fold-local feature filter.

**Verdict:** no incremental benefit demonstrated under evaluated models and available demographic baseline; no equivalence claim. Refitted bootstrap quantiles describe sensitivity to donor resampling, not a calibrated external-validation CI. The negative control preserves sex only, not conditional exchangeability given all covariates.

## Source and comparator audit

Rotroff et al. (https://doi.org/10.3389/fphar.2016.00135) enrolled 33 healthy non-diabetic adults of African-American ancestry with normal screening labs. Sample A is fasting before either metformin dose; a two-dose protocol (1000 then 850 mg) follows. The underlying Stocker et al. study (https://doi.org/10.1038/clpt.2012.210) reports AUC0–24 in ng·h/mL and renal clearance in mL/min, calculated after the second dose, and collected blood/urine during treatment. These support the likely physical scales but the exact Rotroff workbook mapping/units remain unconfirmed; retain source units until checked. Stocker reports transporter genotyping in 57 volunteers including 33 African-American participants. Do not infer patient-level genotype from published groups. The exact Rotroff clinical worksheet audit detected one renal candidate header and no recognizable PGx header; chronology not established. Do not use a post-dose or outcome-derived creatinine clearance as a baseline covariate. Check original header and independent baseline screening data if available, or report absence explicitly. Results do not demonstrate added value beyond a complete renal/PGx reference.

## Independent clinical source gate

Yee et al. (https://doi.org/10.1002/cpt.70489, 23 September 2026) evaluated an investigational substrate in a fixed-sequence itraconazole study; the 11-person metabolomic analysis compares paired control/inhibition phases, including pooled postdose samples. The bile-acid AUCs described in the article are endogenous biomarker outcomes, not independent drug PK endpoints. Two XLSX files are listed; individual substrate PK and exact pairing are not confirmed. No new PK benchmark, no claim of external validation, and no downloading/mining of rights-restricted files without appropriate permission. Use published candidate biomarkers only as scientific context for future targeted testing. Other candidate sources remain subject to the 24 October acquisition gate.

### Additional literature candidates reviewed (6 December 2026)

- Shin et al., https://doi.org/10.1038/clpt.2013.128: endogenous metabolite concentrations/ratios and CYP3A5 genotype associated with IV midazolam clearance. Relevant antecedent to the proposed context-dependent value of targeted phenotypes. The publisher lists a DOC supplement, but no authenticated paired individual matrix was acquired in this review. A follow-up study (PMID 31088714) reported a model with multiple urinary markers under inhibition/induction, integrating a previous study. Verify cohort overlap and donor-disjoint evaluation before treating it as replication. Status: potential targeted-marker source; no new fit.
- Magliocco et al., https://doi.org/10.1111/bph.15651: CYP2D6 biomarkers against urinary dextromethorphan metabolic ratios. This is functional phenotyping, not a systemic drug AUC or clearance benchmark.
- ARIANA 2026, PMID 42292851: n47 stable metoprolol regimen; solanidine-derived and metoprolol-derived metabolic ratios strongly associated. This is a relevant positive biological comparator from the literature, not an independently reanalyzed PK dataset or evidence of incremental prediction beyond a clinical+PGx comparator. Do not mix it with the clinical MAE table.
- Inherited and acquired determinants of hepatic CYP3A activity (PMID 32973880): midazolam and endogenous CYP3A markers; individual source rows not verified (article access barrier during this check). Candidate only.

No newly qualified independent clinical dataset emerged from this targeted literature check. The literature is relevant precisely because targeted markers can be informative in settings that differ from global metabolomic PCA; it prevents a sweeping negative claim. The scope of the paper is a structured reanalysis, not a systematic review of all biomarkers.

## Decision
Close the prespecified metformin robustness block as executed with no demonstrated incremental gain. No further PCA tuning or repeated search for a positive result on these same 32 people. Remaining submission gates: source-unit and baseline provenance; rights-qualified Jarmusch rerun if archive available; critical review of source coverage and manuscript with authors. No requirement to obtain ABIS for an exploratory article.
