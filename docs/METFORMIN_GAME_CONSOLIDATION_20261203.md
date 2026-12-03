# Omics2PK Game metformin — consolidation phase 1, 2026-12-03

Status: **REWORK, candidate for coordinator review; not release-qualified.** No merge, Pages deployment, new workflow, or phase 2/3 work.

## Audit and scope

Read Explain-Core coordination/PEDAGOGY.md, GENERAL.md, VISUAL-CHARTER.md, COORDINATOR.md (latest accessible entries). No separate Omics2PK coordination log was located; the common contract and coordinator entries are the applicable reference. Existing Game was a six-stage frozen aggregate replay: target, timing and fold choices were gated on the one correct answer before any results. The actual E3 benchmark is scientifically useful and retained. The candidate changes only the metformin Game, its scoped CSS, tests and this handoff. The default demo rendering of metformin_explore is unchanged; the Game suppresses the supplied interpretation until the learner has inspected the real outputs.

## Investigation

1. Choose drug AUC, renal clearance or a distinct glucose-response endpoint, before seeing performance.
2. Choose predose A versus inclusion of postdose measurements. The original source has 33 matched A/B/C triplets, 384 predose features, 32 people with both measured PK endpoints; technical rows are not people.
3. Choose training mean or a clinical-variable baseline, supervised molecular signature selection inside each LOPO fold or deliberately using all 32 outcomes before separation, and one of two explicitly fictional signal-generating mechanisms.
4. Execute the synthetic development evaluation, then freeze the strategy before opening independent fictional evaluation. Plot paired delta-MAE and descriptive uncertainty. A postdose predictor prevents prospective evaluation (not a fabricated independent score). Retain up to 8 distinct strategy plans in the sensitivity log; after observing independent outcomes, revisiting strategies is educational sensitivity analysis, not a fresh independent test.
5. Confront the separately labelled, frozen real E3 aggregate benchmark (Rotroff 2016, DOI 10.3389/fphar.2016.00135; Omics2PK report docs/E3_REAL_METFORMIN33_PREDOSE_384_OMICS_AUC_CLR_HELDOUT_20261018.md). The independently accessible #interpret-results path skips synthetic fitting and retains separate state.
6. State a defensible conclusion and inspect a report recording strategy, simulated deltas, and real limitations. The wrong initial PD target is retained as a traceable design error rather than silently relabelled; a general positive claim or equivalence claim is not accepted as a final scientific conclusion.

## Synthetic model design (not clinical evidence)

Seed 381729; 32 development and 96 independent fictional people, one Gaussian clinical proxy, 96 Gaussian candidate molecular signals, Gaussian outcome noise. Outcome coefficients are illustrative, not PK parameters; signal-present coefficient 1.8 and outcome-derived postdose proxy noise 0.08 are chosen teaching mechanisms. Reference is a mean or univariate penalized regression (penalty 1); choose a single candidate by standardized residual association, then fit a penalized residual regression. Development LOPO; global selection intentionally uses held-out outcomes. Independent prediction refits the fixed method to the full 32-person development set, without independent outcome selection. Paired bootstrap 999 resamples of already predicted absolute-error differences, descriptive only. Synthetic scores are dimensionless and not a numerical replication of PCA/Ridge/log1p from the real study.

Exact deterministic examples (AUC-like synthetic target, clinical baseline; delta MAE = enriched minus baseline):

| Scenario | LOPO delta | Independent delta |
|---|---:|---:|
| Null, fold-local | +0.043997 | +0.095101 |
| Null, global selection | -0.029215 | +0.095101 |
| True simulated signal, fold-local | -0.312957 | -0.695572 |
| Null, postdose proxy, fold-local | -0.283423 | unavailable prospectively |

The real E3 remains distinct: AUC delta -1.023245 [-592.810886, 681.066112]; CLr delta +3.033606 [-11.968748, 21.604118], source numeric units only. No added molecular value established, no equivalence, causality or clinical utility established. The real reference lacks renal function and the internal LOO is not independent external validation. No individual data, clinical refit, new patient results or implied renal transporter measurement.

## Evidence actually executed

- 601 assertions from the updated site/scripts/test_metformin_game.mjs executed against exact retrieved JS source in connector V8, with import/export wrappers stripped and an equivalent JSON-deep-equality / truth assertion implementation. All passed. Covers 48 plans, deterministic replay, finite metrics, delta identity, RMSE >= MAE, uncertainty ordering, external opening, signal and leak contrasts, wrong-path progression/recovery, state invalidation, history, reset and independent interpretation. This is not a native Node or browser run.
- 9 matching markup/runtime control markers checked by source inspection. Scientific source report and prior real aggregate numbers preserved. CSS additions scoped to Game.
- Native Python full-site build/unit suite, native Node runner, actual HTTP/Playwright/axe and screenshots **not executed**. Normal local git ls-remote failed DNS resolution of github.com; do not bypass the environment policy. Browser tests adapted to the new interactions, including 320/390/1440 representative FR/EN and light/dark states, numerical checks, recovery, independent results, reload/language/theme persistence, keyboard focus, overflow and scoped axe. No claim these pass. Full Cartesian visual review and comparison to PMx remain coordinator acceptance gates.
- Existing central mounted qualification may still assert the old quiz-gating flow (target=pk, forced correct timing/fold, forced both endpoints). Update that spec during coordinated assembly rather than silently preserving obsolete gate assertions. No central repo edit here.

## Candidate inventory

Runtime/test head before this handoff: 54222cdf95a0229ec53474980e6f841fa5e14455, base f95b5dcb2ddd8ed6e982dc12113624bd5cfaeea7, zero behind base, 7 scoped code/test paths.

| Path | Git blob |
|---|---|
| site/assets/metformin-simulation.mjs | 3a56e232bb4ea42f82a9b747c2bdd2873d8ed22f |
| site/assets/metformin-game.mjs | d6f1b71c8a7863e6b0d89412c2393ad870e60ad4 |
| site/assets/styles.css | 802a79e83c7c1706c105b78948a1d7ada32d7e33 |
| site/build_site.py | f1c64278c6fcfc54789d22936ce89120706e8f92 |
| site/scripts/test_metformin_game.mjs | 1bab173cb18f1977e9af8be5e47301e294a054b1 |
| site/scripts/test_metformin_browser.mjs | 4509e2f74210ab467728b4e3c87ca1679717ad77 |
| tests/test_omics2pk_pages.py | 1fbce9c52c41f18848c6918ba389294c71c57561 |

Remaining acceptance: native build, Node, browser, mounted integration and exact export manifest/hash verification, scientific and visual review. No independent clinical validation available. Simulation illustrates one feature-selection preprocessing contrast, not every normalization/imputation/PCA variant. No changes to Tools or Courses/Exercises. Do not proceed to phase 2 until coordinator acceptance.
