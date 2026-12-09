# When and why molecular phenotypes help PK — pretest results, 9 December 2026

**Verdict: GO for a bounded, hypothesis-driven scientific reframing; NOT empirical confirmation of a universal criterion.** Three axes tested in a local offline VM and on authenticated original sources in CI. The earlier CTS manuscript and its primary results are not changed. All new analyses are exploratory, previous findings known. No individual data exported.

Protocol: [when_why_pretest_protocol_20261209.md](when_why_pretest_protocol_20261209.md). Reproduction: `python scripts/pretest_publication_when_why.py --epa docs/publication_20261206/revision_epa_results.json --output /tmp/when_why.json`. The local VM had NumPy 2.3.5, SciPy 1.17.0, scikit-learn 1.8.0; DNS prevented new original-source downloads. The local execution used a manually copied **aggregate-only** EPA fixture, with the original archived MAEs, and synthetic training/test data. Independent CI execution used the canonical archived JSON rather than the manually copied fixture. [Run 48250025278](https://github.com/rberrah/Omics2PK/actions/runs/48250025278): all four jobs succeeded (offline 148117836219, EPA 148117836659, ARIANA 148117836569, tucatinib 148117836476). See execution SHA 4fd8ccbfe33523adeccc0dafd47d4aea7e610f86. CI source diagnostics reproduced the historical raw MAEs before interpretation.

## H1 — relevance of the measured mechanism

EPA n=92, 8 matching and 56 alternative single-transcript held-donor-out contrasts with common donors and same age/sex baseline. Mean relative MAE change −9.582% for the matched transcript versus −2.291% for other transcripts; median within-activity contrast against the median of seven alternatives −6.643 percentage points. The matched feature ranks first for 5/8 and beats the alternative median for 6/8. Ranks [1,1,4,1,1,5,1,5]. The matrix demonstrates imperfect biological specificity, not a general superiority test or an independent sample of 64 experiments. Shared biology and nonexchangeable genes preclude random-label significance inference. See [matrix and simulation output](when_why_offline_results.json). HLC 10 activities already have matching-feature comparisons, but a full 10×gene cross-matrix is blocked pending private archives.

## H2 — relevance conditional on the conventional reference

For each donor/person excluded from training, fit two nuisance regressions: transformed outcome on available conventional predictors and marker on the same predictors, both fixed Ridge alpha=1 and training-only scaling. Relate the two held-out residuals descriptively; independently compare the original conventional vs augmented outcome predictions. The same source bytes and historical raw-scale MAEs were verified. This is **not** an estimate of causal effects, conditional mutual information, or independent confirmatory evidence. The association and gain are calculated on the same overlapping LOOCV folds and are mathematically related. Negative marker OOF R² is possible; it indicates poor prediction from the specified conventional model, not negative biological explained variance.

| Marker | n | OOF marker R² | Residual Pearson r | Log-response MSE reduction |
|---|---:|---:|---:|---:|
| CYP1A2 RNA | 92 | -0.041 | 0.531 | 26.03% |
| CYP2B6 RNA | 92 | 0.001 | 0.577 | 31.84% |
| CYP2C9 RNA | 92 | -0.018 | 0.252 | 4.56% |
| CYP2C19 RNA | 92 | -0.050 | 0.134 | 0.15% |
| CYP2D6 RNA | 92 | -0.019 | 0.539 | 27.70% |
| CYP2E1 RNA | 92 | 0.016 | 0.207 | -0.31% |
| CYP3A4 RNA | 92 | 0.043 | 0.482 | 21.77% |
| CYP4A11 RNA | 92 | -0.030 | 0.164 | 1.18% |
| ARIANA OH ratio | 47 | 0.041 | -0.529 | 23.11% |
| ARIANA SSDA ratio | 47 | 0.080 | -0.746 | 52.48% |

EPA outcome and RNA log1p; ARIANA log trough, historical reference age, sex, log dose, inhibitor intake and AS (no new body-size modification in this diagnostic). The prior raw-scale primary/secondary ordering remains. The log-MSE metric is supplemental, not a replacement for raw MAE or its unstable refit intervals. [EPA aggregate](when_why_epa_results.json), [ARIANA aggregate](when_why_ariana_results.json).

### Complementarity and reference dependence (existing matched arms)

ARIANA no-body-size arm: clinical 51.2073, clinical+PGx 47.4528, clinical+OH 40.8034, clinical+PGx+OH 42.8891 ng/mL. OH incremental raw MAE reduction changes from 20.32% without PGx to 9.62% with PGx; PGx improves clinical-only MAE by 7.33%, but worsens clinical+OH by 5.11%. This is compatible with reference-dependent predictive information and estimation variability, not proof genotype is redundant. Latham shared-donor results: adding activity to proteins reduces MAE 12.66% for tucatinib (2.041447→1.783073), 3.85% for imatinib (14.166086→13.620372), 28.15% for N-desmethyl-imatinib peak area ratio (0.082222→0.059077). Adding protein to activity gives −8.10%, −2.90%, +1.31% relative MAE changes respectively. The clearance fusion descriptive intervals include zero; PAR is not clearance. HLC limited SNP subset historical evidence: adding RNA to age/sex+SNP improves all three point MAEs, adding SNP to RNA gives small/inconsistent gains. These distinct study-specific comparisons cannot rank modalities or establish redundancy biologically. Metformin predose renal laboratory comparator remains unqualified.

## H3 — sensitivity of a PK endpoint to pathway activity

At reference activity, the derivative of log AUC with respect to log relative pathway activity equals −f for additive parallel CL, linear PK and constant F/dose. For the linearized Gaussian model with baseline conditional variance v, independent measurement noise variance tau² and sensitivity s, the oracle MSE reduction is s² v²/(v+tau²). Equivalently, sensitivity squared × residual biological variance × conditional reliability. This is a consequence of conditional variance decomposition and Gaussian updating, not a novel theorem. Multivariate extension requires the covariance matrix and PK sensitivity vector; correlations between mechanisms matter. For oral F variation, high extraction, saturable metabolism or time-varying dosing, f_m alone need not describe endpoint sensitivity.

### Local VM: simulation of finite-sample prediction versus oracle

72 scenarios (36 mechanistic/information combinations × 2 training sizes), 200 independent training replicates per scenario, one independent shared 2,000-person synthetic test set, seed 20261209. Nonlinear logAUC function, Gaussian log activity and noisy measurement, exact conditional expectations by quadrature, fixed Ridge for estimated performance. Zero oracle gain reproduced at f=0 or baseline R²=1. Selected examples with marker noise SD 0.5:

| f | Baseline activity R² | n | Oracle log-AUC MSE gain | Median estimated MSE gain | Fraction improved |
|---|---:|---:|---:|---:|---:|
| 0 | 0 | 32 | 0.00000 | -0.00061 | 11.0% |
| 0.2 | 0.75 | 32 | 0.00068 | 0.00017 | 52.5% |
| 0.2 | 0.75 | 400 | 0.00068 | 0.00072 | 99.5% |
| 0.8 | 0 | 32 | 0.08225 | 0.08171 | 100.0% |
| 0.8 | 0.75 | 32 | 0.00840 | 0.00786 | 94.5% |
| 0.8 | 1 | 32 | 0.00000 | -0.00042 | 18.5% |

At f=.2, baseline R²=.75 and n=32, reducing marker noise SD from 1 to .1 changes the fraction of simulations with positive estimated gain from 37.5% to 88.5%. All numbers are conditional on this illustrative DGP, not a clinical frequency, no empirical threshold. Shared test draws induce dependence across simulation settings. Estimation can deteriorate despite positive oracle information. Complete results archived above.

### Original tucatinib HLM pilot: mechanistic prior transfer

Latham et al. (2025), doi:10.1016/j.dmd.2025.100061, report previous recombinant CYP2C8/CYP3A4 relative shares 27/73% but clinical DDI estimates 75/10%. These are different systems and not interchangeable. Wegler et al. doi:10.1021/acs.molpharmaceut.1c00053 also describe multiple contributors to probe CLint and intracellular exposure. Only the recombinant shares were used as a candidate prior in a microsomal pilot, NOT a known HLM donor fraction; CYP3A activity probe can include CYP3A5. Source Table 1, same 21 donor identities, historical raw MAEs reproduced. Normalize each positive probe by training-fold median, use fixed weights and fit a single nonnegative scaling coefficient through the origin. No fitting of weights or test-set preprocessing. Same folds for all arms.

| Fixed activity model | MAE (µL/min/mg) | Δ vs equal | 95% descriptive paired-loss range |
|---|---:|---:|---|
| CYP2C8/CYP3A 27/73 | 1.7353 | -0.3557 | [-1.0496, +0.2397] |
| Equal 50/50 | 2.0910 | 0 | reference |
| Reversed 73/27 | 2.8153 | +0.7244 | [+0.0308, +1.5495] |
| CYP2C8 only | 3.9624 | +1.8715 | [+0.4949, +3.6908] |
| CYP3A only | 2.3350 | +0.2441 | [-0.5320, +0.9908] |

Historical two-activity Ridge MAE 1.940258; two-protein Ridge 2.041447; training mean 6.245714. Correct candidate prior gives 17.01% lower point MAE than equal and 10.57% lower than historical activity Ridge, but comparisons are exploratory and correct-vs-equal paired range includes zero; no paired uncertainty vs Ridge calculated. Reversed weight and single-CYP2C8 arms perform worse. The activity measurements are functional probes, not omics; this tests the pharmacological mapping of a phenotype to metabolism, not the information gain of adding an omics layer. Only one compound, one source system; no general empirical f_m relationship. [Original aggregate output](when_why_tucatinib_results.json).

## Interpretation and manuscript decision

Three distinct determinants now have testable evidence or illustrative limits: mechanistic specificity (EPA); nonredundant residual information relative to a specified reference (EPA/ARIANA); pathway weighting and PK sensitivity (synthetic theory + one original HLM transfer pilot). Avoid presenting these as a calibrated universal decision rule. H1/H2 use previously evaluated cohorts and remain exploratory; H3 requires independent context-matched quantitative sensitivity data for a genuine cross-drug test. Prior CTS manuscript remains frozen. Proposed research question: *When and why do molecular phenotypes improve pharmacokinetic prediction? A mechanistically informed multi-cohort evaluation*. Before editing the manuscript, owner review of this new axis; integrate the original-source matrix, residual diagnostics and pilot as exploratory, use simulation as explanatory mechanism rather than a substitute for clinical evidence. No new architecture, new tuned thresholds, invented drug fractions or claims of validation. All four run jobs completed; no further runs required for this bounded pretest.
