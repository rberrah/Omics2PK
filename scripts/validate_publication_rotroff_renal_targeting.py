"""Reviewer-driven metformin renal marker comparison, 2026-12-07.
Fixed post-schema protocol R3b. No original individual rows exported.
"""
import json
import math
from urllib.request import Request,urlopen
import numpy as np
from sklearn.decomposition import PCA
from sklearn.impute import SimpleImputer
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import Ridge
from scripts.audit_rotroff33_metformin_original_pk_omics import LIMIT,SUPPLEMENT,_as_float
from scripts.qualify_rotroff33_original_metformin_patient_keys import SAMPLE
from omics2pk.rotroff33_clinical_e3 import actual_original_tables,measured_original_data

B=199
SEED=20261207
ARMS=("clinical","PCA1","PCA2","PCA3","creatinine","creatinine_urea","renal_markers_only")

def evaluate(x,m,y,cols,counts=None,arms=ARMS):
    n=len(y);counts=np.ones(n,dtype=int) if counts is None else counts
    ids=np.flatnonzero(counts)
    if len(ids)<8: raise ValueError("too few distinct donors")
    draws=np.repeat(np.arange(n),counts)
    predictions={k:[] for k in arms}
    for h in ids:
        train=draws[draws!=h]
        unique=np.unique(train)
        assert h not in train
        keep=np.isfinite(m[unique]).sum(axis=0)>=math.ceil(.75*len(unique))
        if keep.sum()<3 or not keep[cols].all(): raise ValueError("feature availability")
        sc=StandardScaler().fit(x[train])
        a,b=sc.transform(x[train]),sc.transform(x[h:h+1])
        imp=SimpleImputer(strategy="median").fit(m[train][:,keep])
        u,v=imp.transform(m[train][:,keep]),imp.transform(m[h:h+1,keep])
        ms=StandardScaler().fit(u)
        u,v=ms.transform(u),ms.transform(v)
        marker_pos=[int(np.flatnonzero(np.flatnonzero(keep)==c)[0]) for c in cols]
        pca=PCA(n_components=3,svd_solver="full").fit(u)
        p,q=pca.transform(u),pca.transform(v)
        pairs={"clinical":(a,b),"PCA1":(np.c_[a,p[:,:1]],np.c_[b,q[:,:1]]),
               "PCA2":(np.c_[a,p[:,:2]],np.c_[b,q[:,:2]]),"PCA3":(np.c_[a,p],np.c_[b,q]),
               "creatinine":(np.c_[a,u[:,marker_pos[:1]]],np.c_[b,v[:,marker_pos[:1]]]),
               "creatinine_urea":(np.c_[a,u[:,marker_pos]],np.c_[b,v[:,marker_pos]]),
               "renal_markers_only":(u[:,marker_pos],v[:,marker_pos])}
        for name in arms:
            xx,xt=pairs[name];scale=StandardScaler().fit(xx)
            fit=Ridge(alpha=1).fit(scale.transform(xx),np.log1p(y[train]))
            p0=max(0.,np.expm1(min(float(fit.predict(scale.transform(xt))[0]),30)))
            predictions[name].append(p0)
    out={}
    for name,p in predictions.items():
        p=np.asarray(p);e=p-y[ids];w=counts[ids]
        out[name]={"MAE":float(np.average(abs(e),weights=w)),
                   "RMSE":float(np.sqrt(np.average(e*e,weights=w))),
                   "P20_pct":float(100*np.average(abs(e)/y[ids]<=.2,weights=w)),
                   "MALE":float(np.average(abs(np.log(np.maximum(p,1e-12)/y[ids])),weights=w)),
                   "bias":float(np.average(e,weights=w))}
    return out

def endpoint(x,m,y,cols):
    primary=evaluate(x,m,y,cols)
    rng=np.random.default_rng(SEED)
    values=[];fails=0
    for _ in range(B):
        counts=np.bincount(rng.integers(len(y),size=len(y)),minlength=len(y))
        try:
            a=evaluate(x,m,y,cols,counts,("clinical","PCA1","creatinine"))
            values.append([a["creatinine"]["MAE"]-a["PCA1"]["MAE"],a["creatinine"]["MAE"]-a["clinical"]["MAE"]])
        except (ValueError,FloatingPointError,OverflowError):fails+=1
    v=np.asarray(values)
    return {"n":len(y),"metrics":primary,"relative_pct_vs_clinical":{k:100*(r["MAE"]/primary["clinical"]["MAE"]-1) for k,r in primary.items()},
            "creatinine_vs_PCA1_delta_MAE":primary["creatinine"]["MAE"]-primary["PCA1"]["MAE"],
            "creatinine_vs_PCA1_relative_pct":100*(primary["creatinine"]["MAE"]/primary["PCA1"]["MAE"]-1),
            "two_markers_vs_PCA2_relative_pct":100*(primary["creatinine_urea"]["MAE"]/primary["PCA2"]["MAE"]-1),
            "bootstrap_n_success":len(v),"bootstrap_n_failed":fails,
            "descriptive_refit_quantiles_target_minus_PCA1":np.quantile(v[:,0],[.025,.5,.975]).tolist() if len(v) else None,
            "descriptive_refit_quantiles_target_minus_clinical":np.quantile(v[:,1],[.025,.5,.975]).tolist() if len(v) else None}

def main():
    with urlopen(Request(SUPPLEMENT,headers={"User-Agent":"Omics2PK-renal-marker-revision"}),timeout=65) as f:
        data=f.read(LIMIT+1)
    records,prov=measured_original_data(data)
    clinical,omics=actual_original_tables(data);mol=omics[0]
    features=sorted(set(mol[0])-{0})
    marker=[]
    for name in ("creatinine","urea"):
        matches=[i for i,c in enumerate(features) if str(mol[0][c]).strip().lower()==name]
        if len(matches)!=1: raise ValueError("exact marker header")
        marker.append(matches[0])
    baseline={}
    for row in mol[1:]:
        match=SAMPLE.fullmatch(row.get(0,"").strip())
        if match and match.groups()[2]=="A":
            key=match.groups()[1]
            if key in baseline: raise ValueError("duplicate source baseline")
            baseline[key]=row
    if set(baseline)!={r["internal_patient_id"] for r in records}: raise ValueError("source join mismatch")
    out={}
    for target in records[0]["targets"]:
        chosen=[r for r in records if r["targets"][target] is not None]
        m=np.asarray([[np.nan if (v:=_as_float(baseline[r["internal_patient_id"]].get(c))) is None else v for c in features] for r in chosen],dtype=float)
        ok=np.all(np.isfinite(m[:,marker]),axis=1)
        if ok.sum()<28:raise ValueError("insufficient common-case renal markers")
        x=np.asarray([r["clinical"] for r in chosen]);y=np.asarray([r["targets"][target] for r in chosen])
        out[target]=endpoint(x[ok],m[ok],y[ok],marker)
    return {"status":"METFORMIN_RENAL_PROXY_TARGETING_EXPLORATORY_EXECUTED","source":prov,
            "marker_names":["creatinine","urea"],"independent_predose_clinical_renal_covariate":False,
            "no_rows_exported":True,"not_transporter_specific":True,"endpoints":out}

if __name__=="__main__":
    try: print(json.dumps(main(),indent=2,allow_nan=False))
    except Exception as e:
        print(json.dumps({"status":"ABSTAIN_OR_FAILED","error_type":type(e).__name__}))
        raise SystemExit(2)
