"""Post hoc diagnosis of ARIANA resampling instability, not a new efficacy test.

Same verified source, models, seeds and 199 resamples as the frozen benchmark.
No person-level outputs, fitted coefficients, or source observations exported.
"""
import json
import numpy as np
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler
from scripts.validate_publication_ariana import source, evaluate, SEED, B, REF, AUG, ARMS


def primary_boot(x,y,counts):
    test=np.flatnonzero(counts)
    draws=np.repeat(np.arange(len(y)),counts)
    errs={}
    logerrs={}
    max_z=0.
    extrap=False
    for name in (REF,AUG):
        raw_losses=[]
        log_losses=[]
        cols=ARMS[name]
        for h in test:
            train=draws[draws!=h]
            assert h not in train
            tr=x[train][:,cols]
            te=x[h:h+1,cols]
            scaler=StandardScaler().fit(tr)
            z=scaler.transform(te)
            model=Ridge(alpha=1).fit(scaler.transform(tr),np.log(y[train]))
            raw=float(model.predict(z)[0])
            p=np.exp(min(raw,30.))
            raw_losses.append(abs(p-y[h]))
            log_losses.append(abs(np.log(p/y[h])))
            if name==AUG:
                max_z=max(max_z,float(np.max(np.abs(z))))
                extrap=extrap or bool(np.any((te<tr.min(axis=0))|(te>tr.max(axis=0))))
        errs[name]=np.average(raw_losses,weights=counts[test])
        logerrs[name]=np.average(log_losses,weights=counts[test])
    return float(errs[AUG]-errs[REF]),float(logerrs[AUG]-logerrs[REF]),max_z,extrap


def q(v):
    return np.quantile(v,[.025,.5,.975]).tolist()


def main():
    x,y,prov=source()
    if x is None:
        raise ValueError("unqualified source")
    rng=np.random.default_rng(SEED)
    # Consume exactly the same random permutations as the frozen benchmark.
    for _ in range(B):
        for sex in np.unique(x[:,1]):
            for dose in np.unique(x[:,2]):
                ind=np.flatnonzero((x[:,1]==sex)&(x[:,2]==dose))
                rng.permutation(ind)
    results=[]
    for _ in range(B):
        counts=np.bincount(rng.integers(len(y),size=len(y)),minlength=len(y))
        results.append(primary_boot(x,y,counts))
    a=np.asarray(results)
    expected=[-16.15674771216467,3.7978865182279478,601.5213660779232]
    if not np.allclose(q(a[:,0]),expected,rtol=1e-8,atol=1e-8):
        raise ValueError("historical bootstrap not reproduced")
    # Diagnostic partition fixed before examination: upper decile of delta-MAE
    # (not a population subgroup and never excluded from the primary analysis).
    upper=a[:,0]>=np.quantile(a[:,0],.9)
    # All n leave-one-person-deleted datasets are re-evaluated, never select
    # any deletion for the final model. Report only aggregate ranges.
    deletion=[]
    for h in range(len(y)):
        keep=np.arange(len(y))!=h
        r=evaluate(x[keep],y[keep],arms={k:ARMS[k] for k in (REF,AUG)})
        deletion.append([r["delta_MAE"],r["relative_delta_pct"],
                         r["metrics"][AUG]["MALE"]-r["metrics"][REF]["MALE"]])
    d=np.asarray(deletion)
    return {
        "status":"POSTHOC_DIAGNOSTIC_ONLY","n":len(y),"n_refits":len(a),
        "reproduces_frozen_MAE_bootstrap":True,
        "delta_MAE_quantiles":q(a[:,0]),
        "delta_MALE_quantiles":q(a[:,1]),
        "proportion_bootstrap_delta_MAE_below_zero":float(np.mean(a[:,0]<0)),
        "proportion_bootstrap_delta_MALE_below_zero":float(np.mean(a[:,1]<0)),
        "max_test_standardized_distance_median_upper_decile":float(np.median(a[upper,2])),
        "max_test_standardized_distance_median_other":float(np.median(a[~upper,2])),
        "proportion_any_outside_training_range":float(np.mean(a[:,3])),
        "pearson_log1p_positive_delta_vs_max_z":float(np.corrcoef(np.log1p(np.maximum(a[:,0],0)),a[:,2])[0,1]),
        "deletion_n":len(d),
        "deletion_relative_delta_MAE_quantiles":q(d[:,1]),
        "deletion_fraction_favorable_MAE":float(np.mean(d[:,0]<0)),
        "deletion_delta_MALE_quantiles":q(d[:,2]),
        "individual_rows_exported":False,"no_new_model_selection":True
    }


if __name__=="__main__":
    try:
        print(json.dumps(main(),indent=2,allow_nan=False))
    except Exception as e:
        print(json.dumps({"status":"ABSTAIN_OR_FAILED","error_type":type(e).__name__}))
        raise SystemExit(2)
