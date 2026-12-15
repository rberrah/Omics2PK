# Clinical reporting audit (TRIPOD+AI-informed, not a compliance certificate)

Reference: Collins et al., BMJ 2024;385:e078378, https://doi.org/10.1136/bmj-2023-078378. Applied to the three exploratory clinical tasks, not to in-vitro assays as if patients. This is a review aid rather than the official completed 27-item checklist.

| Reporting domain | Current manuscript status | Remaining action |
|---|---|---|
| Title, abstract, background, purpose | Internal prediction / secondary reanalysis, no dosing claim | Identify exploratory design explicitly in title or abstract |
| Source population / eligibility / timing | Rotroff predose, Jarmusch baseline, ARIANA contemporaneous | Verify recruitment details and source units; do not label ARIANA prospective |
| Outcome / predictors | Measured AUC, CLr, oral CL/F, trough; separate molecular classes | Confirm exact PK units, renal and PGx availability; body-size sensitivity |
| Sample size / missingness | Actual eligible n, matched comparisons | Add source-by-source flow; report reasons and missingness without identities |
| Model development / evaluation | Fixed ridge; fold-local preprocessing; patient-disjoint internal evaluation | Fully specify per-source transformations; no external validation |
| Performance / uncertainty | MAE, RMSE, P20 and sensitivity; descriptive bootstrap | Calibration and clinical utility not established; no selective results |
| Reproducibility / open science | Source manifests, code, aggregate runs | Rights/ethics and private-source availability; formal data statement |
| Subgroups / fairness | Small and heterogeneous cohorts | No reliable subgroup inference; note population scope and limitations |
| Interpretation / intended use | No clinical use, no causal or clinical benefit claim | Independent prospective evaluation required |
| Patient involvement / funding / COI / authorship | Not verified | Author confirmation, do not invent declarations |

Formal journal-specific checklist with manuscript page references is pending after final formatting.
