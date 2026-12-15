# Submission readiness audit — 6 December 2026

**Decision: ready for scientific author review; NOT cleared for submission.** Proposed journal formatting is CPT:PSP original article, not a decision to submit. No merge or site publication.

## Evidence delivered
- Historical 41 matched-unit contrasts: verified calculations, provenance and uncertainty; not a pooled meta-analysis. The new ARIANA and metformin sensitivity results are separate machine-readable aggregate files; the historical CSV remains unchanged.
- Metformin original-source reconstruction and fixed robustness successful, [run 47659012339](https://github.com/rberrah/Omics2PK/actions/runs/47659012339). No incremental gain established.
- ARIANA original-source fixed comparison, [run 47672528999](https://github.com/rberrah/Omics2PK/actions/runs/47672528999), 47 complete cases, independent primary calculation verified. Favorable point estimates, primary uncertainty inconclusive.
- Exact 199 bootstrap resamples reproduced and diagnostic run successful, [run 47678945053](https://github.com/rberrah/Omics2PK/actions/runs/47678945053). No outcome-driven model selection or deletion. The finding is association with extrapolation, not a demonstrated causal explanation.
- Three editable SVG figures generated using the aggregate tables and JSON; historical point estimates, with no error bars pretending to be calibrated external CIs. Figure 1 uses separate assay/reference panels; Figure 2 separates study-specific clinical contrasts; Figure 3 shows all fixed ARIANA arms. Figure legends explain scales and uncertainty. Source aggregate files are the authoritative numbers; final export to journal-specified raster/vector format and visual inspection at column width still required.

## Scientific reviewer gates
- Verify manuscript novelty relative to original studies, especially Sarömba 2026 (already showed trough associations), and assess whether an exploratory cross-dataset benchmark with simple regressions meets the chosen journal’s novelty bar. No claim of novel CYP2D6 biomarker, multiomics superiority, or fitted PopPK model.
- Confirm inclusion/exclusion rationale across the entire repository (retrospective structured evaluation, not a systematic review). Consider ancillary NCI60 PD results in supplement rather than extending the main PK claims.
- Verify clinical baseline adequacy (metformin renal function/PGx, ARIANA available body-size variables, midazolam limited PGx), without selecting new models using these test data. Report limitations if qualified covariates absent. No additional tuning on the 32 or 47 people.
- Confirm exact original units for metformin and Jarmusch. Keep source numeric scales if metadata do not substantiate units; prefer relative error in the main manuscript. Jarmusch original private archive is not available in this branch and was not freshly rerun. Document reproducibility scope and provide controlled instructions rather than raw redistribution.
- Confirm source permission and secondary-analysis ethics. Sarömba et al. explicitly link their original workbook in the article (DOI 10.3389/fphar.2026.1812007), report consent and ethics approval EK 234/21, but the GitHub workbook has no explicit repo license. No new ethics approval, exemption or consent is asserted for this reanalysis. Check institutional requirements and all upstream rights before submission.
- No validation on an independent test cohort of any trained clinical model. ARIANA is a distinct clinical task, not external validation of metformin or midazolam. No clinical dosing recommendation.

## Provisional journal preparation
Official [CPT:PSP instructions](https://ascpt.onlinelibrary.wiley.com/page/journal/21638306/guidetoauthors), consulted 6 Dec 2026: original article 4,000 words, abstract 250, 50 references and 7 figures/tables; study highlights <150 words excluding questions. Current approximate count: abstract 218 words, main text 2,601 words excluding markdown table rows; 3 figures and 2 main tables. Final journal word count, exact citation order, title page, graphical abstract requirement, figure file specifications, supplementary packaging, page/line numbering and reference metadata remain to be checked. Current manuscript is Markdown, not submission-formatted DOCX. Do not invent author identities, affiliations, funding, COI, acknowledgements or ethics declarations.

The journal describes AI use for drafting/readability and figures/tables and requires disclosure. Here AI assistance also included coding and analysis checking, as explicitly documented; authors must independently review the code, rerun key results as appropriate, assume scientific responsibility, and confirm journal policy/editorial suitability before submission. A language-only AI declaration would be inaccurate.

## Next action
Author/coauthor review of scientific scope and numerical evidence; resolve remaining unit, data access, permission, ethics and journal-format issues. No new source-search loop or generic software development requested. If scientific novelty or source permissions are insufficient, narrow/reposition the manuscript or hold submission. No publication/acceptance guarantee.

## Superseding scientific readiness assessment — 7 December 2026

See [second review](second_external_review_20261207.md) and [major-revision results](revision_results_20261207.md). Historical 6 December metrics and provisional CPT:PSP format above are retained as dated history, not current submission requirements. New EPA/ARIANA/Rotroff source runs succeeded; HLC reinstated. Four figures and three main tables in the Word review copy. CTS or PR&P provisional journal choice only. Not submission-cleared: source preprocessing, CYP2C8 eligibility, source units, private reproduction, rights/ethics and author verification remain unresolved. No new statistical fits in second audit.

## Third-revision assessment — 7 December 2026

[Round 3 results](round3_results.md) and [third review](third_external_review_20261207.md) supersede earlier scientific readiness assessment. Fixed PLS1 comparisons executed successfully on original EPA and Rotroff; target and PCA1 reproduced. CYP2C8 exclusion resolved. Clinical benefit beyond complete conventional covariates and external validation remain unestablished. Complete source preprocessing provenance, private-source verification, data permissions, ethics, declarations and references before submitting. Ready for JBW review, not cleared for submission; no further model optimization.