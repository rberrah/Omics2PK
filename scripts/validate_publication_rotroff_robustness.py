"""Exploratory metformin publication robustness. Only aggregate outputs.

Historical protocol and code untouched. Public original source is checksum-gated
and processed in memory. All duplicate bootstrap copies of a test person are
excluded from training; no test-dependent feature filtering or imputation.
"""
import argparse
import json
import math
import re
from urllib.request import Request, urlopen

import numpy as np
from sklearn.decomposition import PCA
from sklearn.impute import SimpleImputer
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler
from threadpoolctl import threadpool_limits

SEED = 20261206
B = 199
NAMES = ("clinical", "omics", "clinical_plus_omics")


def fit_predict(x, m, y, train, test, k=3, transform="log1p"):
    train = np.asarray(train, dtype=int)
    test = np.asarray(test, dtype=int)
    unique_train = np.unique(train)
    assert not np.intersect1d(unique_train, test).size
    if len(unique_train) <= k:
        raise ValueError("Insufficient independent training donors")
    # Filter using independent training donors only, including in bootstraps.
    keep = np.isfinite(m[unique_train]).sum(axis=0) >= math.ceil(.75 * len(unique_train))
    if keep.sum() < k:
        raise ValueError("Insufficient train-qualified features")
    cs = StandardScaler().fit(x[train])
    a, b = cs.transform(x[train]), cs.transform(x[test])
    imp = SimpleImputer(strategy="median").fit(m[train][:, keep])
    p, q = imp.transform(m[train][:, keep]), imp.transform(m[test][:, keep])
    ss = StandardScaler().fit(p)
    p, q = ss.transform(p), ss.transform(q)
    pca = PCA(n_components=k, svd_solver="randomized", random_state=SEED)
    p, q = pca.fit_transform(p), pca.transform(q)
    log_y = np.log1p(y[train]) if transform == "log1p" else np.log(y[train])
    out = {}
    for name, tr, te in ((NAMES[0], a, b), (NAMES[1], p, q),
                         (NAMES[2], np.column_stack((a, p)), np.column_stack((b, q)))):
        model = Ridge(alpha=1).fit(tr, log_y)
        raw = np.minimum(model.predict(te), 30)
        value = np.maximum(0, np.expm1(raw) if transform == "log1p" else np.exp(raw))
        if not np.all(np.isfinite(value)):
            raise ValueError("Nonfinite prediction")
        out[name] = value
    return out, int(keep.sum())


def loo(x, m, y, k=3, transform="log1p", counts=None):
    n = len(y)
    counts = np.ones(n, dtype=int) if counts is None else np.asarray(counts)
    test = np.flatnonzero(counts)
    if len(test) <= k + 1:
        raise ValueError("Insufficient distinct bootstrap donors")
    draws = np.repeat(np.arange(n), counts)
    pred = {name: [] for name in NAMES}
    features = []
    for h in test:
        # Never fit any copy of a held-out biological person.
        fitted, nf = fit_predict(x, m, y, draws[draws != h], [h], k, transform)
        for name in NAMES:
            pred[name].append(float(fitted[name][0]))
        features.append(nf)
    metrics = {}
    for name in NAMES:
        e = np.array(pred[name]) - y[test]
        w = counts[test]
        metrics[name] = {
            "MAE": float(np.average(abs(e), weights=w)),
            "RMSE": float(np.sqrt(np.average(e * e, weights=w))),
            "bias": float(np.average(e, weights=w)),
            "P20_pct": float(100 * np.average(abs(e) / y[test] <= .2, weights=w)),
        }
    base = metrics["clinical"]["MAE"]
    aug = metrics["clinical_plus_omics"]["MAE"]
    return {"metrics": metrics, "delta_MAE": aug - base,
            "relative_delta_pct": 100 * (aug / base - 1) if base > 0 else None,
            "fold_feature_count_range": [min(features), max(features)]}


def endpoint(x, m, y):
    primary = loo(x, m, y)
    sensitivity = {"PCA1": loo(x, m, y, k=1),
                   "PCA5": loo(x, m, y, k=5),
                   "log_response": loo(x, m, y, transform="log")}
    rng = np.random.default_rng(SEED)
    null = []
    for _ in range(B):
        perm = np.arange(len(y))
        for sex in np.unique(x[:, 1]):
            ind = np.flatnonzero(x[:, 1] == sex)
            perm[ind] = rng.permutation(ind)
        null.append(loo(x, m[perm], y)["delta_MAE"])
    boot, failures = [], 0
    for _ in range(B):
        counts = np.bincount(rng.integers(len(y), size=len(y)), minlength=len(y))
        try:
            boot.append(loo(x, m, y, counts=counts)["delta_MAE"])
        except (ValueError, FloatingPointError):
            failures += 1
    return {"n": len(y), "primary_fold_local": primary, "sensitivity": sensitivity,
            "permutation": {"n": B, "empirical_one_sided_p": (1 + sum(v <= primary["delta_MAE"] for v in null))/(B+1),
                            "null_delta_quantiles": np.quantile(null, [.025,.5,.975]).tolist()},
            "refitted_group_bootstrap": {"n_requested": B, "n_success": len(boot),
                                         "n_failed": failures,
                                         "descriptive_delta_quantiles": np.quantile(boot,[.025,.5,.975]).tolist() if boot else None}}


def original():
    from scripts.audit_rotroff33_metformin_original_pk_omics import LIMIT, SUPPLEMENT, _as_float
    from scripts.qualify_rotroff33_original_metformin_patient_keys import SAMPLE
    from omics2pk.rotroff33_clinical_e3 import measured_original_data, actual_original_tables, evaluate_e3_original
    with urlopen(Request(SUPPLEMENT, headers={"User-Agent": "Omics2PK-publication-robustness/1.0"}), timeout=65) as res:
        data = res.read(LIMIT+1)
    records, provenance = measured_original_data(data)
    historic = evaluate_e3_original(records, provenance)
    # Reproduce historical primary MAEs before continuing.
    expected = {"metformin_AUClast_0_24_original_units": (2826.0472, 2825.0240),
                "metformin_CLr_renal_clearance_original_units": (115.1113, 118.1449)}
    for key, pair in expected.items():
        h = historic["endpoint_results"][key]["performance"]
        for name, value in zip(("clinical_age_sex_weight", "clinical_plus_3_predose_omics_PCs"), pair):
            if abs(h[name]["MAE_original_source_PK_table_units"]/value-1) > .001:
                raise ValueError("Historical aggregate reproduction outside 0.1% tolerance")
    clinical, omics = actual_original_tables(data)
    mol = omics[0]
    # Source-defined header only; do not screen numeric availability across people.
    columns = sorted(set(mol[0]) - {0})
    if not 300 <= len(columns) <= 500:
        raise ValueError("Unexpected original feature header schema")
    baseline = {}
    for row in mol[1:]:
        match = SAMPLE.fullmatch(row.get(0, "").strip())
        if match and match.groups()[2] == "A":
            key = match.groups()[1]
            if key in baseline:
                raise ValueError("Duplicate baseline")
            baseline[key] = row
    if set(baseline) != {r["internal_patient_id"] for r in records}:
        raise ValueError("Baseline join mismatch")
    # Schema presence only; baseline eligibility and timing not inferred.
    headers = [str(v) for v in clinical[2][0].values()]
    schema = {"renal_candidate_header_count": sum(bool(re.search(r"creatinine|eGFR|cystatin", h, re.I)) for h in headers),
              "PGx_candidate_header_count": sum(bool(re.search(r"genotype|rs[0-9]+|SLC22A|SLC47A|OCT[12]|MATE[12]", h, re.I)) for h in headers),
              "predose_availability_not_established": True}
    results = {}
    for target in expected:
        subset = [r for r in records if r["targets"][target] is not None]
        x = np.asarray([r["clinical"] for r in subset], dtype=float)
        y = np.asarray([r["targets"][target] for r in subset], dtype=float)
        values = [[_as_float(baseline[r["internal_patient_id"]].get(c)) for c in columns] for r in subset]
        m = np.asarray([[np.nan if v is None else v for v in row] for row in values], dtype=float)
        m[~np.isfinite(m)] = np.nan
        results[target] = endpoint(x, m, y)
    return {"status": "EXPLORATORY_ORIGINAL_SOURCE_REESTIMATION",
            "historical_reproduced_within_0.1_pct": True, "source_provenance": provenance,
            "schema": schema, "endpoints": results, "individual_rows_exported": False,
            "not_external_validation": True, "bootstrap_not_calibrated_CI": True}


def self_test():
    rng = np.random.default_rng(42)
    n = 12
    x = rng.normal(size=(n, 3))
    x[:,1] = np.arange(n) % 2
    m = rng.normal(size=(n, 10))
    y = np.exp(2 + .2*x[:,0] + .1*m[:,0])
    # A feature missing from more than 25% of TRAIN must be excluded,
    # even if observed in test; changing test availability cannot qualify it.
    m[:4,-1] = np.nan
    train, test = np.arange(n-1), [n-1]
    a, nf = fit_predict(x,m,y,train,test)
    changed = m.copy(); changed[-1,-1] = 100000
    b, nf2 = fit_predict(x,changed,y,train,test)
    assert nf == nf2 == 9
    for k in NAMES:
        np.testing.assert_allclose(a[k],b[k],rtol=0,atol=1e-10)
    # Duplicate held-out identity must be rejected.
    try:
        fit_predict(x,m,y,np.r_[train,n-1],[n-1])
    except AssertionError:
        pass
    else:
        raise AssertionError("Group leakage not rejected")
    assert math.isfinite(loo(x,m,y)["delta_MAE"])
    counts = np.array([2,0,1,1,1,1,1,1,1,1,1,1])
    assert math.isfinite(loo(x,m,y,counts=counts)["delta_MAE"])
    return {"status":"SYNTHETIC_GUARD_TESTS_PASS", "not_scientific_evidence":True}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    try:
        with threadpool_limits(limits=1):
            result = self_test() if args.self_test else original()
        print(json.dumps(result, indent=2, allow_nan=False))
    except Exception as exc:
        # Do not expose source records or exception messages to public logs.
        print(json.dumps({"status":"ABSTAIN_OR_FAILED", "error_type":type(exc).__name__}))
        raise SystemExit(2)
