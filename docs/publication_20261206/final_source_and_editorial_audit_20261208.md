# Final source and editorial audit — 8 December 2026

**Decision:** scientific author-review version complete. No new fits, no model selection, no external validation. This is a source and editorial audit, not a legal authorization or institutional ethics determination.

## Source access, units and reuse

| Source | Provenance and measurement scale | Access/reuse |
|---|---|---|
| EPA / Liu | DOI 10.23719/1519197, original XenoTech workbook; 8 matched transcript/activity pairs, activity pmol/min/mg protein. CYP2C8 has activity (75 numeric) but no transcript column. | EPA catalog identifies non-EPA-generated data and source producer rights; no blanket public-domain claim. Cite and link original source; only new aggregate outputs. |
| HLC | GSE9588, dbGaP phs000253, locally acquired HLC archive. Original README describes activity in nmol/min/mg protein; retain historical numeric scale. 466 expression profiles, 387–397 per assay. | Controlled-access and source terms apply; no reidentification or redistribution. Original archive not remounted. EPA/HLC different procurement but non-overlap unproven. |
| Wegler | Original Supporting Table S3, eq1/eq4 scaled CLint in mL/min/kg body weight, MAE on log scale; not CYP-normalized eq8 or eq9. | Article CC BY 4.0; original supplement cited; no raw donor tables republished. |
| Latham/Lanphier | Original Tables 1, PXD057282/PXD066482/PXD066786; apparent microsomal CL µL/min/mg, N-desmethyl-imatinib peak area ratio, N-acetyl-SMX pmol/min/million cells. | Publisher-protected articles; historical local transcriptions, only new aggregate outputs. Verify relevant access/processing terms institutionally. |
| Rotroff/Stocker | Original two supplementary XLSX hashes reproduced, AUC ng·h/mL, CLr mL/min; 32/32 dimensional matches within 1%. A/B/C 33×384 finite integers each. SrCR timing remains unverified, hence excluded. | Article CC BY; link original workbooks, no original rows redistributed. |
| Jarmusch | MassIVE MSV000082493; GNPS job b3966445abad4658a3cdc63c8198a666 processed BIOM plus metadata used historically, original GNPS_quant.csv absent. Table 1 prints CL/F in mL/hour; exact correspondence to metadata numeric scale not established. | Raw MassIVE MS files CC0; do not extend licence automatically to processed clinical metadata. Archive not freshly rerun. |
| ARIANA | Author-linked original workbook github.com/katjajust/Solandine-Metoprolol-Correlations; 47, measured raw trough ng/mL. | Article CC BY, no separate workbook licence verified. Only aggregate outputs; no blanket authorization. |
| NCI60/RACE | mixOmics and IntLIM source references, RACE ST001319 and CaPS_TimeZero. PD only. | Original data and software terms apply separately. No patient/cell-line matrices redistributed. |

## Executed dimensional and processing check

[Run 48158690247](https://github.com/rberrah/Omics2PK/actions/runs/48158690247), job 147804991826 passed. [Aggregate JSON](final_source_units_audit.json). Script scripts/audit_publication_final_source_units.py. Renal clearance computed as 10^6 * urinary amount mg / (60 * AUC ng·h/mL). Ratio median 0.9996771, median absolute relative discrepancy 0.000532596, 32/32 within 1%; agrees with Stocker DOI 10.1038/clpt.2012.210. Physical units verified. Metabolome: 38,016 finite integer values, 33,399 >100, two zeros in C. Five pooled cells match their leave-one-out mean at relative tolerance 1e-8, twelve at 1e-4. These counts do not prove an imputation method, but are inconsistent with ordinary unrounded log1p-transformed intensities. Rotroff reports log(x+1) and population-mean imputation in its original analysis. Exact preprocessing history of the distributed workbook cannot be independently established; downstream fold-local processing does not undo global peak detection/imputation. No postdose predictors included. No raw records exported.

## Writing and references

Main text rewritten around the clinical question, with contextual citations to Prasad (CTS, doi:10.1111/cts.70591), Decaix (CTS, doi:10.1111/cts.13601), Bae (CTS, doi:10.1111/cts.70564) and Jarmusch (CTS, doi:10.1111/cts.12785). Original bibliographic identifiers and supplementary PD sources are listed in [references](references_20261208.md). Source bibliography includes 22 DOI-resolved references; manuscript uses numbered citations. No quotations from these papers were reused. Main results remain unchanged.

CTS original research instructions: https://ascpt.onlinelibrary.wiley.com/page/journal/17528062/guidetoauthors . Abstract 250 words, main text 4,000 words, 50 references, 7 combined main figures/tables; Study Highlights after Discussion. Word author-review adaptation contains 210-word abstract, approximately 3,550 main-text words (excluding tables), 3 main tables, 4 main figures, supplementary S1–S9 and S1–S2 panels. The Markdown repository draft retains additional detail; journal submission packaging is an author step. Actual AI assistance included drafting, figures, code generation, scientific planning and checking. CTS policy restricts AI use and requires disclosure; authors must independently verify code and analyses, and confirm editorial eligibility rather than describing assistance as language editing only.

## Residual author decisions

Authorship/affiliations, funding, conflicts, author contributions, secondary-analysis institutional determination, access/processing rights under specific data-use terms and journal eligibility are not certified by a bibliographic search. Original-author documentation would be needed to establish the exact imputation history and GNPS metadata scale. These facts are explicitly reported rather than left as generic TODOs. No request for new experiments, no PR merge or submission.
