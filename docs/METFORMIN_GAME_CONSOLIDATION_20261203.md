# Omics2PK Game metformin — consolidation phase 1, 2026-12-03

Status: **REWORK, candidate for coordinator review; not release-qualified.** No merge, Pages deployment, new workflow, or phase 2/3 work.

## Audit and scope

Read Explain-Core coordination/PEDAGOGY.md, GENERAL.md, VISUAL-CHARTER.md, COORDINATOR.md (latest accessible entries). No separate Omics2PK coordination log was located; the common contract and coordinator entries are the applicable reference. Existing Game was a six-stage frozen aggregate replay: target, timing and fold choices were gated on the one correct answer before any results. The actual E3 benchmark is scientifically useful and retained. The candidate changes only the metformin Game, its scoped CSS, tests and this handoff. The default demo rendering of metformin_explore is unchanged; the Game suppresses the supplied interpretation until the learner has inspected the real outputs.

## Investigation

1. Choose drug AUC, renal clearance or a distinct glucose-response endpoint, before seeing performance.
2. Choose predose A versus inclusion of postdose measurements. The original source has 33 matched A/B/C triplets, 384 predose features, 32 people with both measured PK endpoints; technical rows are not people.
3. Choose training mean or a clinical-variable baseline, raw intensities or training-fitted centering/scaling, supervised molecular signature selection inside each LOPO fold or deliberately using all 32 outcomes before separation, and one of two explicitly fictional signal-generating mechanisms.
4. Execute the synthetic development evaluation, then freeze the strategy before opening independent fictional evaluation. Plot paired delta-MAE and descriptive uncertainty. A final postdose predictor prevents prospective evaluation (not a fabricated independent score); a pre-dose final predictor can be evaluated independently, but this does not validate any post-dose fold predictions. Display selected marker and fold stability, explicitly distinguishing globally imposed selections. Retain up to 8 distinct strategy plans in the sensitivity log; after observing independent outcomes, revisiting strategies is educational sensitivity analysis, not a fresh independent test.
5. Confront the separately labelled, frozen real E3 aggregate benchmark (Rotroff 2016, DOI 10.3389/fphar.2016.00135; Omics2PK report docs/E3_REAL_METFORMIN33_PREDOSE_384_OMICS_AUC_CLR_HELDOUT_20261018.md). The independently accessible #interpret-results path skips synthetic fitting and retains separate state.
6. State a defensible conclusion and inspect a report recording strategy, simulated deltas, real limitations, and an optional learner-authored justification stored only in local browser state. The wrong initial PD target is retained as a traceable design error rather than silently relabelled; a general positive claim or equivalence claim is not accepted as a final scientific conclusion.

## Synthetic model design (not clinical evidence)

Seed 381729; 32 development and 96 independent fictional people, one Gaussian clinical proxy, 96 Gaussian candidate molecular signals measured on five scales from 0.01 to 100, Gaussian outcome noise. Outcome coefficients are illustrative, not PK parameters; signal-present coefficient 1.8 and outcome-derived postdose proxy noise 0.08 are chosen teaching mechanisms. Reference is a mean or univariate penalized regression (penalty 1); choose a single candidate by maximum absolute residual covariance, either on raw intensities or after centering and scaling estimated on the fitting subset, then fit a penalized residual regression on that scale. Development LOPO; global selection intentionally uses held-out outcomes. Independent prediction refits the fixed method to the full 32-person development set, without independent outcome selection. Paired bootstrap 999 resamples of already predicted absolute-error differences, descriptive only. Synthetic scores are dimensionless and not a numerical replication of PCA/Ridge/log1p from the real study.

Exact deterministic examples (AUC-like synthetic target, clinical baseline; scaled unless stated otherwise; delta MAE = enriched minus baseline):

| Scenario | LOPO delta | Independent delta |
|---|---:|---:|
| Null, fold-local | +0.044470 | +0.095053 |
| Null, global selection | -0.029116 | +0.095053 |
| True simulated signal, fold-local | -0.314062 | -0.704469 |
| True simulated signal, fold-local, raw intensities | +0.388227 | -0.044325 |
| Null, postdose proxy, fold-local | -0.282555 | unavailable prospectively |

The real E3 remains distinct: AUC delta -1.023245 [-592.810886, 681.066112]; CLr delta +3.033606 [-11.968748, 21.604118], source numeric units only. No added molecular value established, no equivalence, causality or clinical utility established. The real reference lacks renal function and the internal LOO is not independent external validation. No individual data, clinical refit, new patient results or implied renal transporter measurement.

## Evidence actually executed

- 1665 assertions from the updated site/scripts/test_metformin_game.mjs executed against exact retrieved JS source in connector V8, with import/export wrappers stripped and an equivalent JSON-deep-equality / truth assertion implementation. All passed. Covers 96 plans, deterministic replay, finite metrics, delta identity, RMSE >= MAE, uncertainty ordering, external opening, signal and leak contrasts, wrong-path progression/recovery, state invalidation, history, reset, independent interpretation, scaling effects, marker stability and optional justification. This is not a native Node or browser run.
- 9 matching markup/runtime control markers checked by source inspection. Scientific source report and prior real aggregate numbers preserved. CSS additions scoped to Game.
- Native Python full-site build/unit suite, native Node runner, actual HTTP/Playwright/axe and screenshots **not executed**. Normal local git ls-remote failed DNS resolution of github.com; do not bypass the environment policy. Browser tests adapted to the new interactions, including 320/390/1440 representative FR/EN and light/dark states, numerical checks, recovery, independent results, reload/language/theme persistence, keyboard focus, overflow and scoped axe. No claim these pass. Full Cartesian visual review and comparison to PMx remain coordinator acceptance gates.
- Existing central mounted qualification may still assert the old quiz-gating flow (target=pk, forced correct timing/fold, forced both endpoints). Update that spec during coordinated assembly rather than silently preserving obsolete gate assertions. No central repo edit here.

## Candidate inventory

Runtime/test head before this handoff: a432420d92300c4a3c436487f57e613a8167967a, base f95b5dcb2ddd8ed6e982dc12113624bd5cfaeea7, zero behind base, 7 scoped code/test paths.

| Path | Git blob |
|---|---|
| site/assets/metformin-simulation.mjs | 8eab3e65aea2f145442666eb8dedc8f0d70f29e7 |
| site/assets/metformin-game.mjs | 4debb2f883f51d598590ca77a367059ba9d830d5 |
| site/assets/styles.css | 7fc850ac738b235ab5fd6732f8cd130284591e9b |
| site/build_site.py | 30e8acc91c329bd709f48d95350af0cf5cd90ce9 |
| site/scripts/test_metformin_game.mjs | bb0c8cd4f4abc1bf253ba749160b1678b2cc7fb9 |
| site/scripts/test_metformin_browser.mjs | 3a744105a34986100f634559fd1510c12f325d81 |
| tests/test_omics2pk_pages.py | 9bf059d6761bf34a56f9ca12a64dd1856f5050a4 |

Remaining acceptance: native build, Node, browser, mounted integration and exact export manifest/hash verification, scientific and visual review. No independent clinical validation available. Simulation compares raw and standardized intensities and fold-local vs global selection; no missing-data or PCA sensitivity experiments are claimed. Storage namespace v4 is intentionally separate from v3 because the plan schema has changed. No changes to Tools or Courses/Exercises. Do not proceed to phase 2 until coordinator acceptance.

Qualification is requested through the existing pull-request-only candidate workflow `omics2pk-pages.yml` (artifact preview, no deployment); no workflow configuration change. Coordinator acceptance remains mandatory.
