# Source selection and endpoint dependency audit — 7 December 2026

Retrospective inventory, NOT systematic literature review or prospective inclusion protocol. The scientific question is comparative held-biological-unit-out prediction from measured molecular predictors with measured pharmacological targets. To avoid excluding inconvenient results, the main analysis includes qualified real human tissue functional/metabolic outcomes and clinical PK. PD endpoints and PK-only or omics-only software qualifications are separately documented. Source accessibility/rights and reproducibility must be disclosed per source, not used to suppress results. Historical evidence is not promoted to independent confirmation by this revision.

| Source family | Eligibility and decision | Evidence location / caveat |
|---|---|---|
| EPA 100 livers | Include: 8 measured CYP activities and qPCR; same-person targeting revision | EPA_100_LIVER_EIGHT_CYP_BONFERRONI_REAL_RESULTS_20261017.md |
| HLC 466 expression donors | **Include**: historical 387–397 per assay, ten measured activities, targeted vs broad panel, whole-array PCA, same-donor SNP subset | HLC_ORIGINAL_400_LIVER_CYP_RNA_GENOTYPE_RESULTS_20261018.md; original private data previously analyzed, not mounted or rerun now; overlap with EPA not established, do not claim independent replication across distinct donors without verification |
| Wegler 15 livers | Include: unbound CLint measured by substrate depletion, conventionally scaled | WEGLER_SOURCE_STRUCTURE_RESULTS_20261016.md; shared donor panel |
| Latham tucatinib/imatinib | Include: same 21 donor panel, 17 imatinib quantifiable CL | MEASURED_TKI_TWO_DRUG_ORIGINAL_RESULTS_20261017.md and fusion report |
| Lanphier NAT/SMX | Include: 15 common-case donors; formation not systemic clearance | SMX_NAT_26_ORIGINAL_MEASURED_LODO_RESULTS_20261017.md |
| Rotroff, Jarmusch, ARIANA | Include: measured clinical PK summaries / measured trough and matched molecular predictors | Source-specific reports; Jarmusch historical private archive; contemporaneous ARIANA |
| NCI60 | Ancillary PD only, move to supplement | RESULTS_NCI60_DOXORUBICIN_20261016.md and RESULTS_NCI60_TWOOMICS_20261016.md |
| RACE/CaPS | Ancillary clinical PD only, include positive AND negative results in supplemental context | CAPS_RACE_PUBLIC_ORIGINAL_PD_BENCHMARK_20261018.md; two metabolomics platforms, not two molecular layers |
| Mavoglurant | Exclude main: PK observations without matched molecular predictors | MAVOGLURANT_ADAPTIVE_GH_NLME_ORIGINAL_RESULTS_20261016.md; computational qualification not joint omics-PK |
| SWEET TCGA / GSE9588, BIOMARGIN | Exclude as prediction evidence: no qualified measured pharmacological target on matched subjects for these runs | EVIDENCE_MATRIX.md; HLC private measured data distinct from unlinked GEO-only test; BIOMARGIN alias gate |
| Zhang, Ohtsuki, Jamwal, Tanner, Bhatt | Unqualified matched source rows, not negative experiments | HEPATIC_PUBLIC_DATA_EXECUTED_SOURCE_AUDIT_20261018.md |
| Wenzel | No drug-specific functional outcome | same audit |
| Phapale/Zhu/He tacrolimus, ABIS-BIOMARGIN, Vanhove | Paired data unavailable or governed, no new benchmark | EXTERNAL_DATA_ACQUISITION_MATRIX_20261024.md; BIOMARGIN and TAC source gates |
| Tee metformin n17, Silveira and Wegler rosuvastatin, McCune busulfan | Incomplete or unavailable patient-level joint data | EXTERNAL_DATA_ACQUISITION_MATRIX_20261024.md and specific reports |
| Synthetic, software gates, simulated clinical datasets | Exclude as empirical evidence | EVIDENCE_MATRIX.md |
| Other candidate biomarker studies (Shin, Yee, etc.) | Literature context only, no qualified individual joint data here | metformin_robustness_results.md |

This table groups overlapping source reports; it is not a PRISMA flow or a count of all searches. Some HLC results were absent from the first draft despite meeting eligibility, a material omission corrected in the revision. No primary PK study was removed on the basis of performance.

## Wegler target dependency
Primary paper DOI 10.1021/acs.molpharmaceut.1c00053, published main-text eq 7 uses substrate-depletion-derived unbound intrinsic clearance (main-text eq 1) times fixed literature scaling constants (microsomal protein per liver mass, or hepatocellularity, and liver/body mass). Table S3 labels "eq1" (HLM) and "eq4" (HH) are supporting-table column labels, not main-text equation numbers. The repository parser maps these to the conventional scaled CLint values and verifies the published midazolam aggregates and bufuralol nonquantifiable values. These selected columns do not explicitly divide by or multiply by the corresponding CYP abundance. Exclude main-text eq8 and eq9 CYP-normalized / Kpuu-adjusted outcomes from predictive evidence. Shared denominators, measured total protein and other assay-system effects can still create mathematical/statistical coupling; absence of direct CYP-normalization does not establish biological causation. See https://doi.org/10.1021/acs.molpharmaceut.1c00053, Methods, eqs 1–9, Figure 1 and Table S3.

## HLC scope
Historical reported target RNA improves age/sex MAE in 10/10 measured activities and beats broad mechanistic panel in 9/10, whole-transcriptome PCA8 in 5/5 prespecified endpoints. Fixed XGBoost gives target improvement 10/10 versus its baseline, targeted vs broad 7/10; XGB versus Ridge targeted 5/10. Limited SNP subsets n171–172: compare SNP plus RNA versus SNP only as well as RNA versus RNA+SNP; do not conflate adding genotype to RNA with adding RNA to genotype. No reexecution of private data in this revision. The results are internal, with shared donors across outcomes, possible upstream array preprocessing and incomplete genotyping. Dimension not matched in HLC, addressed separately by new EPA comparison. Original report and fixed code remain unchanged.

## Source-family selection schematic

```mermaid
flowchart TD
    A["Repository source-family inventory (retrospective)"] --> B{"Qualified paired measured molecular predictors and pharmacological outcomes?"}
    B -->|Yes| C{"Outcome is tissue function, drug metabolism or clinical PK?"}
    C -->|Yes| D["Main: EPA, HLC, Wegler, Latham, Lanphier, Rotroff, Jarmusch, ARIANA"]
    C -->|PD only| E["Supplement: NCI60, RACE"]
    B -->|Joint rows unavailable or unqualified| F["Source acquisition gates / not evaluated"]
    B -->|PK-only, omics-only or synthetic| G["Software and feasibility evidence only"]
```

This is a schematic of the documented source-family inventory, not a counted systematic-review flow. The included historical HLC and Jarmusch private-source analyses are distinguished from the newly executed original-source analyses.

## Round 3: source procurement and preprocessing

Liu et al. (2021, https://doi.org/10.1080/00498254.2020.1867929) report 100 livers purchased from XenoTech, age 0–79 years. Yang et al. (2010, https://doi.org/10.1101/gr.103341.109) and Schadt et al. (2008, https://doi.org/10.1371/journal.pbio.0060107; GEO GSE9588) describe Vanderbilt, University of Pittsburgh and Merck collections of the HLC. The different documented procurement pathways support separate source panels, but do not establish donor-level non-overlap. No attempt to identify or link protected donors was made. HLC is not an external validation of a trained EPA model.

Rotroff et al. (2016, https://doi.org/10.3389/fphar.2016.00135) describe log(x+1) and population-mean imputation in their analysis. Their article does not establish that the released workbook is untouched raw data or document which imputation operations are already incorporated. A/B/C counts and missingness diagnostics from the round-3 audit cannot establish absence of transductive preprocessing. SrCR remains of unverified chronology. HLC original microarray processing used a pooled reference from 192 liver samples (Yang et al. Methods); this is also source-level preprocessing, not removed by downstream CV. Do not equate fold-local model fitting with fully independent upstream assay processing.
