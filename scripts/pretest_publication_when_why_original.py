"""Optional original-source diagnostics after offline pretest (exploratory).
No subject-level values, residuals or predictions are exported.
"""
import json, hashlib, sys
from pathlib import Path
import numpy as np
from scipy.stats import spearmanr
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler
from scripts.validate_publication_major_revision import (
    _get, EXPECTED_SHA, read_paired_epa, parse_epa_workbook, EXPECTED_GENES, ariana_source
)
from scripts.benchmark_original_hepatic_tki_protein_activity import SOURCES, _official_source_rows
from omics2pk.matched_tki_metabolism import qualify_pair, _lodo

DIR=Path(__file__).resolve().parents[1]/"docs/publication_20261206"

def fit(x,y,xt):
    sc=StandardScaler().fit(x)
    return float(Ridge(alpha=1).fit(sc.transform(x),y).predict(sc.transform(xt))[0])

def residual_diag(x,m,y,transform):
    yt=np.log1p(y) if transform=="log1p" else np.log(y)
    n=len(y);p0=[];p1=[];pm=[];mm=[]
    for h in range(n):
        tr=np.arange(n)!=h
        x1=np.c_[x,m]
        p0.append(fit(x[tr],yt[tr],x[~tr]))
        p1.append(fit(x1[tr],yt[tr],x1[~tr]))
        pm.append(fit(x[tr],m[tr],x[~tr]))
        mm.append(float(np.mean(m[tr])))
    p0,p1,pm,mm=map(np.asarray,(p0,p1,pm,mm))
    ry=yt-p0;rm=m-pm
    back=(lambda a:np.maximum(0,np.expm1(np.minimum(a,30)))) if transform=="log1p" else (lambda a:np.exp(np.minimum(a,30)))
    mse0=np.mean(ry**2);mse1=np.mean((yt-p1)**2)
    return {"n":n,"marker_OOF_R2_vs_training_mean":float(1-np.mean(rm**2)/np.mean((m-mm)**2)),
            "OOF_residual_pearson_descriptive":float(np.corrcoef(ry,rm)[0,1]),
            "OOF_residual_spearman_descriptive":float(spearmanr(ry,rm).statistic),
            "baseline_log_MSE":float(mse0),"augmented_log_MSE":float(mse1),
            "relative_log_MSE_gain_pct":float(100*(1-mse1/mse0)),
            "baseline_raw_MAE":float(np.mean(abs(back(p0)-y))),
            "augmented_raw_MAE":float(np.mean(abs(back(p1)-y)))}

def check(a,b,c):
    if not np.allclose([a["baseline_raw_MAE"],a["augmented_raw_MAE"]],[b,c],rtol=1e-8,atol=1e-9):
        raise ValueError("Historical raw MAE parity failed")

def epa():
    raw=_get()
    if hashlib.sha256(raw).hexdigest()!=EXPECTED_SHA:raise ValueError("source hash")
    rec,_=read_paired_epa(parse_epa_workbook(raw))
    indexed={g:{r[0]:r for r in rec[g]} for g in EXPECTED_GENES}
    ids=sorted(set.intersection(*(set(d) for d in indexed.values())))
    if len(ids)!=92:raise ValueError("common donor gate")
    x=np.asarray([indexed[EXPECTED_GENES[0]][i][3:] for i in ids])
    hist=json.loads((DIR/"revision_epa_results.json").read_text())["endpoints"]
    out={}
    for g in EXPECTED_GENES:
        if not np.array_equal(x,np.asarray([indexed[g][i][3:] for i in ids])):raise ValueError("demography")
        m=np.log1p(np.asarray([indexed[g][i][1] for i in ids]))
        y=np.asarray([indexed[g][i][2] for i in ids])
        a=residual_diag(x,m,y,"log1p");check(a,hist[g]["mae"]["baseline"],hist[g]["mae"][g]);out[g]=a
    return {"status":"EPA_H2_EXPLORATORY_ORIGINAL_SOURCE","endpoints":out,"historical_parity":True,"no_rows_exported":True}

def ariana():
    x,y,prov=ariana_source()
    if x is None or len(y)!=47:raise ValueError("source gate")
    hist=json.loads((DIR/"revision_ariana_results.json").read_text())["metrics"]["historical"]["metrics"]
    out={}
    for name,col,arm in [("OH",5,"clinical_PGx_OH"),("SSDA",6,"clinical_PGx_SSDA")]:
        a=residual_diag(x[:,:5],x[:,col],y,"log")
        check(a,hist["clinical_PGx"]["MAE"],hist[arm]["MAE"]);out[name]=a
    return {"status":"ARIANA_H2_EXPLORATORY_ORIGINAL_SOURCE","endpoints":out,"historical_parity":True,"no_rows_exported":True}

def tucatinib():
    rows={};hashes={}
    for name,(pmcid,doi) in SOURCES.items():
        rows[name],hashes[name],_=_official_source_rows(pmcid,doi)
    paired,_=qualify_pair(rows["tucatinib"],rows["imatinib"],verify_reference=True)
    old=_lodo(paired,1)["heldout_donor_MAE"]
    if not np.allclose([old["baseline"],old["protein"],old["activity"]],[6.245714,2.041447,1.940258],atol=2e-6,rtol=0):
        raise ValueError("historical MAE parity")
    x=np.asarray([r[5] for r in paired]);y=np.asarray([r[1] for r in paired])
    if len(y)!=21 or np.any(x<=0):raise ValueError("activity gate")
    weights={"recombinant_prior_27_73":[.27,.73],"equal_50_50":[.5,.5],"reverse_73_27":[.73,.27],"CYP2C8_only":[1,0],"CYP3A_only":[0,1]}
    errs={k:[] for k in weights}
    for h in range(len(y)):
        tr=np.arange(len(y))!=h;median=np.median(x[tr],axis=0)
        for k,w in weights.items():
            a=(x[tr]/median)@np.asarray(w);b=(x[h]/median)@np.asarray(w)
            scale=max(0.,float(a@y[tr]/(a@a)))
            errs[k].append(abs(scale*b-y[h]))
    ind=np.random.default_rng(20261209).integers(len(y),size=(1999,len(y)))
    out={}
    for k,v in errs.items():
        d=np.asarray(v)-np.asarray(errs["equal_50_50"])
        out[k]={"MAE":float(np.mean(v)),"delta_vs_equal":float(np.mean(d)),"descriptive_paired_loss_quantiles":np.quantile(d[ind].mean(axis=1),[.025,.975]).tolist()}
    return {"status":"TUCATINIB_H3_EXPLORATORY_PRIOR_TRANSFER","n":21,"original_source_hashes":hashes,"historical_raw_MAE":old,"arms":out,
            "prior_not_same_system_fraction":True,"no_clinical_validation":True,"no_rows_exported":True}

if __name__=="__main__":
    try: print(json.dumps({"epa":epa,"ariana":ariana,"tucatinib":tucatinib}[sys.argv[1]](),indent=2,allow_nan=False))
    except Exception as e:
        print(json.dumps({"status":"ABSTAIN_OR_FAILED","error_type":type(e).__name__}))
        raise SystemExit(2)
