"""Round 3 fixed supervised one-component comparison; aggregate output only."""
import hashlib
import json
import numpy as np
from sklearn.cross_decomposition import PLSRegression
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
from sklearn.impute import SimpleImputer
from sklearn.linear_model import Ridge
from scripts.validate_publication_major_revision import (
    _get, EXPECTED_SHA, read_paired_epa, parse_epa_workbook, EXPECTED_GENES
)
from scripts.validate_publication_rotroff_renal_targeting import (
    LIMIT, SUPPLEMENT, _as_float, SAMPLE, actual_original_tables, measured_original_data
)
from urllib.request import Request, urlopen
import math
from pathlib import Path

DIR=Path(__file__).resolve().parents[1]/"docs/publication_20261206"
SEED=20261207
ARMS=("baseline","target","PCA1","PLS1")

def predict(x,m,y,cols,counts=None):
    n=len(y);counts=np.ones(n,dtype=int) if counts is None else counts
    ids=np.flatnonzero(counts)
    if len(ids)<8: raise ValueError("too few distinct donors")
    draws=np.repeat(np.arange(n),counts)
    p={k:[] for k in ARMS}
    for h in ids:
        train=draws[draws!=h]
        unique=np.unique(train)
        assert h not in train
        keep=np.isfinite(m[unique]).sum(axis=0)>=math.ceil(.75*len(unique))
        if not keep[cols] or keep.sum()<3: raise ValueError("feature availability")
        sc=StandardScaler().fit(x[train])
        a,b=sc.transform(x[train]),sc.transform(x[h:h+1])
        im=SimpleImputer(strategy="median").fit(m[train][:,keep])
        u,v=im.transform(m[train][:,keep]),im.transform(m[h:h+1,keep])
        ms=StandardScaler().fit(u)
        u,v=ms.transform(u),ms.transform(v)
        marker=int(np.flatnonzero(np.flatnonzero(keep)==cols)[0])
        pc=PCA(n_components=3,svd_solver="full").fit(u)
        pt,pq=pc.transform(u)[:,:1],pc.transform(v)[:,:1]
        yt=np.log1p(y[train])
        pls=PLSRegression(n_components=1,scale=False).fit(u,yt)
        st,sq=pls.transform(u),pls.transform(v)
        pairs={"baseline":(a,b),"target":(np.c_[a,u[:,marker]],np.c_[b,v[:,marker]]),
               "PCA1":(np.c_[a,pt],np.c_[b,pq]),"PLS1":(np.c_[a,st],np.c_[b,sq])}
        for name,(xx,xt) in pairs.items():
            scale=StandardScaler().fit(xx)
            fit=Ridge(alpha=1).fit(scale.transform(xx),yt)
            p[name].append(max(0.,np.expm1(min(float(fit.predict(scale.transform(xt))[0]),30))))
    losses={k:np.abs(np.array(v)-y[ids]) for k,v in p.items()}
    w=counts[ids]
    metrics={}
    for k,v in p.items():
        v=np.asarray(v);e=v-y[ids]
        metrics[k]={"MAE":float(np.average(abs(e),weights=w)),
                    "RMSE":float(np.sqrt(np.average(e*e,weights=w))),
                    "P20_pct":float(100*np.average(abs(e)/np.maximum(y[ids],1e-12)<=.2,weights=w)),
                    "bias":float(np.average(e,weights=w))}
    return metrics,losses

def match(metrics,target,pca):
    for k,v in [("target",target),("PCA1",pca)]:
        if not np.isclose(metrics[k]["MAE"],v,rtol=1e-8,atol=1e-10):
            raise ValueError("Historical MAE mismatch")

def epa():
    raw=_get()
    if hashlib.sha256(raw).hexdigest()!=EXPECTED_SHA: raise ValueError("EPA source identity")
    wb=parse_epa_workbook(raw)
    records,qc=read_paired_epa(wb)
    indexed={g:{r[0]:r for r in records[g]} for g in EXPECTED_GENES}
    ids=sorted(set.intersection(*(set(d) for d in indexed.values())))
    if len(ids)!=92:raise ValueError("EPA matched n")
    x=np.asarray([indexed[EXPECTED_GENES[0]][i][3:] for i in ids])
    for g in EXPECTED_GENES:
        if not np.array_equal(x,np.asarray([indexed[g][i][3:] for i in ids])):raise ValueError("demographic mismatch")
    m=np.log1p(np.asarray([[indexed[g][i][1] for g in EXPECTED_GENES] for i in ids]))
    historical=json.loads((DIR/"revision_epa_results.json").read_text())["endpoints"]
    indices=np.random.default_rng(SEED).integers(len(ids),size=(1999,len(ids)))
    out={}
    for j,g in enumerate(EXPECTED_GENES):
        y=np.asarray([indexed[g][i][2] for i in ids])
        metrics,loss=predict(x,m,y,j)
        match(metrics,historical[g]["mae"][g],historical[g]["mae"]["PCA1"])
        d=loss["target"]-loss["PLS1"]
        out[g]={"metrics":metrics,"target_vs_PLS1_relative_pct":100*(metrics["target"]["MAE"]/metrics["PLS1"]["MAE"]-1),
                "target_vs_PLS1_delta_MAE":float(d.mean()),
                "descriptive_99_375pct_interval":np.quantile(d[indices].mean(axis=1),[.003125,.996875]).tolist()}
    schema={}
    for sheet,(header,rows) in wb.items():
        matched=[(i,h) for i,h in enumerate(header) if "2c8" in h.lower()]
        schema[sheet]={"CYP2C8_headers":[h for i,h in matched],"numeric_counts":[int(sum(i<len(r) and isinstance(r[i],(int,float)) and not isinstance(r[i],bool) and np.isfinite(r[i]) for r in rows)) for i,h in matched]}
    return {"status":"EPA_ROUND3_EXECUTED","n":len(ids),"endpoints":out,"CYP2C8_schema":schema,
            "historical_reproduced":True,"no_rows_exported":True}

def rotroff():
    with urlopen(Request(SUPPLEMENT,headers={"User-Agent":"Omics2PK-round3"}),timeout=65) as f:
        data=f.read(LIMIT+1)
    records,prov=measured_original_data(data)
    clinical,omics=actual_original_tables(data);mol=omics[0]
    features=sorted(set(mol[0])-{0})
    marker=[]
    for name in ("creatinine","urea"):
        matches=[i for i,c in enumerate(features) if str(mol[0][c]).strip().lower()==name]
        if len(matches)!=1: raise ValueError("exact marker header")
        marker.append(matches[0])
    baseline={};groups={k:[] for k in "ABC"}
    for row in mol[1:]:
        matchid=SAMPLE.fullmatch(row.get(0,"").strip())
        if matchid:
            cat=matchid.groups()[2]
            if cat in groups:groups[cat].append(row)
            if cat=="A":
                key=matchid.groups()[1]
                if key in baseline:raise ValueError("duplicate baseline")
                baseline[key]=row
    if set(baseline)!={r["internal_patient_id"] for r in records}:raise ValueError("source join mismatch")
    def matrix(rows):
        return np.asarray([[np.nan if (v:=_as_float(r.get(c))) is None else v for c in features] for r in rows],dtype=float)
    schemas={}
    for k,rows in groups.items():
        a=matrix(rows)
        schemas[k]={"n_samples":len(rows),"n_features":len(features),"nonfinite_cells":int((~np.isfinite(a)).sum()),
                    "zero_cells":int((a==0).sum()),"negative_cells":int((a<0).sum())}
    hist=json.loads((DIR/"revision_rotroff_targeting.json").read_text())["endpoints"]
    out={}
    for target in records[0]["targets"]:
        chosen=[r for r in records if r["targets"][target] is not None]
        m=matrix([baseline[r["internal_patient_id"]] for r in chosen])
        ok=np.all(np.isfinite(m[:,marker]),axis=1)
        if ok.sum()!=32:raise ValueError("common-case n changed")
        x=np.asarray([r["clinical"] for r in chosen])[ok]
        y=np.asarray([r["targets"][target] for r in chosen])[ok];m=m[ok]
        metrics,_=predict(x,m,y,marker[0])
        match(metrics,hist[target]["metrics"]["creatinine"]["MAE"],hist[target]["metrics"]["PCA1"]["MAE"])
        rng=np.random.default_rng(SEED)
        vals=[];fails=0
        for _ in range(199):
            counts=np.bincount(rng.integers(len(y),size=len(y)),minlength=len(y))
            try:
                a,_=predict(x,m,y,marker[0],counts)
                vals.append(a["target"]["MAE"]-a["PLS1"]["MAE"])
            except (ValueError,FloatingPointError,OverflowError):fails+=1
        out[target]={"n":32,"metrics":metrics,"target_vs_PLS1_relative_pct":100*(metrics["target"]["MAE"]/metrics["PLS1"]["MAE"]-1),
                     "target_vs_PLS1_delta_MAE":metrics["target"]["MAE"]-metrics["PLS1"]["MAE"],
                     "bootstrap_n_success":len(vals),"bootstrap_n_failed":fails,
                     "descriptive_refit_quantiles":np.quantile(vals,[.025,.5,.975]).tolist() if vals else None}
    return {"status":"ROTROFF_ROUND3_EXECUTED","source":prov,"endpoints":out,"source_schema":schemas,
            "source_upstream_preprocessing_verified":False,"historical_reproduced":True,"no_rows_exported":True}

if __name__=="__main__":
    import sys
    try:print(json.dumps({"epa":epa,"rotroff":rotroff}[sys.argv[1]](),indent=2,allow_nan=False))
    except Exception as e:
        import traceback
        frames=traceback.extract_tb(e.__traceback__)
        print(json.dumps({"status":"ABSTAIN_OR_FAILED","error_type":type(e).__name__,"code_frames":[[Path(f.filename).name,f.lineno,f.name] for f in frames]}))
        raise SystemExit(2)
