# Omics2PK — dossier de consolidation pour publication (6 décembre 2026)

**Statut :** travail de synthèse rétrospectif, pas un protocole confirmatoire, pas de validation externe, pas de dispositif clinique. Les rapports historiques et leurs critères sont gelés et inchangés. Cette branche est distincte du site Explain.

## Question
Une information moléculaire mesurée améliore-t-elle la prédiction de la pharmacologie au-delà de l'information disponible conventionnellement ? Distinguer une première couche informative, la contribution incrémentale après ajout à une référence, et la fusion de deux couches. Ne pas assimiler RNA/protéines/activité/PGx et ne pas convertir un résultat in vitro en PK systémique.

## Livrables
- [aggregate_contrasts.csv](aggregate_contrasts.csv) : 41 contrastes de sept groupes de sources historiques sélectionnés pour la synthèse, y compris les résultats défavorables. Les MAE proviennent de rapports antérieurs exécutés sur de vraies données. Les différences et ratios ont été recalculés le 06/12. Pas de nouvelle réestimation sur données originales dans ce tableau.
- [manuscript_draft.md](manuscript_draft.md) : version anglaise révisée avec metformine, ARIANA, diagnostic et légendes; abstract de 218 mots, à relire.
- [robustness_protocol.md](robustness_protocol.md) : analyses exploratoires complémentaires bornées, et audit de sources.
- [metformin_robustness_results.md](metformin_robustness_results.md) and [full JSON](metformin_robustness_results.json): successful original-source run, fixed sensitivity analyses, permutations and refits; not external validation.
- [ARIANA protocol](ariana_protocol.md), [results](ariana_results.md) and [full JSON](ariana_results.json): new real-source 47-patient metoprolol trough analysis with clinical+PGx comparison, fixed targeted endogenous markers, refits and diagnostic permutations. Favorable point estimates, unstable primary uncertainty; not external validation.
- [ARIANA diagnostic](ariana_bootstrap_diagnostic.json): 199 historical refits reproduced; nested deletion and extrapolation-associated instability, post hoc only.
- Figures: [in vitro](figures/figure1_in_vitro.svg), [clinical contrasts](figures/figure2_clinical.svg), [ARIANA arms](figures/figure3_ariana.svg), vector originals with captions in the manuscript.
- [Submission audit](submission_audit.md): evidence boundaries and human approval checklist.
- [check_aggregate.py](check_aggregate.py) : vérifie les 41 calculs, les intervalles historiques et les effectifs ; produit le résumé agrégé sans accès à des personnes.

## Règles d'analyse
Relative delta (%) = 100 × (MAE_augmenté / MAE_référence − 1). Valeur négative = réduction d'erreur. L'intervalle de delta est conservé dans les unités de la MAE historique, et non traité comme un IC exact du ratio. Une MAE log et une MAE en unités physiques ne mesurent pas la même chose. Les contrastes sont présentés individuellement : ni moyenne globale, ni méta-analyse, ni test groupant les lignes comme indépendantes. Les groupes EPA et Wegler comportent des mesures répétées sur les mêmes donneurs ; les deux articles Latham utilisent un même panel ; les deux dates Jarmusch sont les mêmes volontaires. Les comparaisons alternatives et de sensibilité ne sont pas des gains incrémentaux. NCI60 relève du PD, pas de la PK. Les données de Jarmusch nécessitent l'archive légitime locale et ne doivent pas être exportées.

## Points à clôturer avant soumission
1. TERMINÉ : sensibilité metformine aux filtres train-only, modèles fixes, permutations et bootstrap refitté (run 47659012339). Aucun gain incrémental démontré. Ne pas relancer une recherche de résultat positif sur ces 32 personnes.
2. Vérifier les unités et l'éligibilité des covariables conventionnelles dans les sources, particulièrement fonction rénale et PGx pour metformine ; marquer les champs absents/chronologie non vérifiée.
3. Reproduire Jarmusch si l'archive autorisée est disponible ; sinon déclarer le résultat historique et son périmètre de reproductibilité. La dépendance au prétraitement global upstream ne peut être écartée sans données originales.
4. TERMINÉ pour le cycle ciblé : ARIANA, 47 patients, source auteur vérifiée, nouvelle analyse exécutée (run 47672528999). Signal clinique favorable mais incertain. Cohorte distincte des précédents médicaments, pas validation externe d'un modèle entraîné. Pas de nouvelle optimisation de marqueurs. Confirmer les droits de réutilisation avant soumission ; cette sélection de sources n'est pas une revue systématique exhaustive.
5. Validation par l'auteur et les co-auteurs, revue des droits de réutilisation, références originales, figures, politique de partage, limitations ; décider GO manuscrit exploratoire / NO-GO. Aucun seuil d'efficacité ni promesse de soumission ne sont posés a posteriori.


## Major revision — 7 December 2026

[Revised manuscript](manuscript_draft.md) • [point-by-point response](response_to_internal_review_20261207.md) • [executed revision results](revision_results_20261207.md) • [supplement](supplement_revision_20261207.md) • [source selection](source_selection_audit_20261207.md) • [TRIPOD+AI-informed audit](tripod_ai_audit.md).

Three new original-source analyses: EPA targeted vs dimension-matched PCA/alternative transcripts; ARIANA strengthened body-size comparator and secondary marker uncertainty; Rotroff predose renal-proxy vs dimension-matched PCA. Historical HLC reinstated, PD separated. Four main figures (1/2 updated uncertainty; 4 direct targeting). Source data and frozen historical reports unchanged. No external validation. Review complete for this bounded cycle; no new tuning. Prior Word export is superseded by this Markdown revision.

## Second review — 7 December 2026

[Second simulated external review](second_external_review_20261207.md) records remaining scientific limitations, source metadata checks and one optional supervised dimension-matched comparator if a stronger claim is intended. Manuscript inconsistencies corrected; clinical figures refreshed and renumbered by first citation (legacy filenames preserved). The new Word author-review export is delivered separately with three main tables and S1–S7; no binary uploaded to GitHub. All original fit outputs and protocols remain unchanged. Ready for coauthor review, not cleared for submission.

## Third revision — 7 December 2026

[Fixed protocol](round3_protocol.md) • [executed PLS1 results and source audit](round3_results.md) • [third simulated review](third_external_review_20261207.md). Both original-source comparisons succeeded, previous scores reproduced. CYP2C8 omission resolved, Rotroff upstream imputation remains unverified. Updated manuscript, Table S8 and supplementary Figures S1–S2. Experimental cycle closed under the exploratory scope; no new model search requested. Word author-review copy delivered separately. No external validation, no merge/submission.
## Final CTS author-review edition — 8 December 2026

[Manuscript](manuscript_draft.md) • [22-reference bibliography](references_20261208.md) • [Final provenance and editorial audit](final_source_and_editorial_audit_20261208.md) • [Executed dimensional/processing audit](final_source_units_audit.json). Scientific text finalized for author reading; underlying fits unchanged. Word author-review copy delivered separately. Remaining source limitations are documented, not certified away. Institutional and journal author decisions remain; no further model search, merge or submission.

## New scientific axis — when and why omics improves PK (9 December 2026)

[Protocol](when_why_pretest_protocol_20261209.md) • [Executed preliminary results](when_why_pretest_results_20261209.md) • [Original and synthetic outputs](when_why_offline_results.json). Local VM aggregate/synthetic experiment and all four CI jobs succeeded. Original EPA/ARIANA residual diagnostics and tucatinib mechanistic weight transfer pilot archived; limits clearly distinguished. Prior CTS manuscript unchanged pending owner decision on reframing. No external validation or new model tuning.


## Current author-review manuscript — 10 December 2026 (supersedes 8 December draft)

[When and why can molecular phenotypes improve pharmacokinetic prediction?](manuscript_when_why_20261210.md) • [Supplement S10–S12 and Methods S2](supplement_when_why_20261210.md) • [Author-review audit](when_why_author_review_audit_20261210.md).

The new manuscript reframes the existing original-source experiments around biological relevance, information beyond the reference, and PK sensitivity, with analytical/synthetic illustration. Four new figures, two main tables. Historical S1–S9 and old draft retained. New Word manuscript and separate Supporting Information delivered in the conversation. No new source fits in this writing pass; previous when/why workflow passed all four jobs. Experimental cycle closed for this scoped exploratory article; do not claim independent clinical validation or a calibrated universal utility rule. No merge or submission.

Final author-review Word export: `Omics2PK_When_and_Why_Manuscript.docx` (13 pages) and `Omics2PK_When_and_Why_Supporting_Information.docx` (20 pages), delivered separately in chat. Local 72-setting synthetic reproduction passed key parity checks. No new original-source fitting, no changes to scientific claims or frozen results, no binary committed.

## Current revision — 15 December 2026

[Revised manuscript](manuscript_when_why_20261210.md) and [Supplement S13](supplement_when_why_20261210.md) now incorporate cross-layer, tissue and temporal biomarker evidence, 32 references, and a conditional-Gaussian extension for imperfect markers. [Literature revision and data decision](literature_revision_data_decision_20261215.md) documents what is possible now, the data-acquisition boundary and optional deferred PhenoPass molecular concept. No new fits or numerical changes. Earlier author-review Word versions are historical.

## Reviewer-response revision — 15 December 2026

[Response and audit](reviewer_response_20261215.md) • [Training-only protocol](review4_training_only_protocol_20261215.md) • [EPA](review4_training_proxy_epa.json) • [ARIANA](review4_training_proxy_ariana.json). Both original-source jobs passed. Updated manuscript, Figures 2–4, Table S14 and Methods S3; 34 references. Word manuscript and separate Supporting Information delivered in chat. Full joint prospective validation and same-donor layer comparisons remain data-blocked. No merge or submission.
