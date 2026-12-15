"""Reviewer follow-up: training-only conditional-information proxy; no individual export."""
import hashlib, json, sys
import numpy as np
from sklearn.model_selection import KFold
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import Ridge
from scipy.stats import spearmanr
from scripts.pretest_publication_when_why_original import (
    _get, EXPECTED_SHA, read_paired_epa, parse_epa_workbook, EXPECTED_GENES, ariana_source
)
SEED=20261215
def fit(x,y,xt):
    sc=StandardScaler().fit(x)
    return Ridge(alpha=1).fit(sc.transform(x),y).predict(sc.transform(xt))
def pair(x,m,y,folds):
    q=[]; weights=[]; base=[]; aug=[]
    for tr,te in folds:
        assert not set(tr)&set(te)
        design=np.c_[np.ones(len(tr)),x[tr]]
        ey=y[tr]-design@np.linalg.lstsq(design,y[tr],rcond=None)[0]
        em=m[tr]-design@np.linalg.lstsq(design,m[tr],rcond=None)[0]
        ey-=ey.mean();em-=em.mean()
        v=np.mean(ey**2); vm=np.mean(em**2)
        q.append(float(np.mean(ey*em)**2/(v*vm)) if v>0 and vm>0 else 0.)
        weights.append(len(te))
        a=np.c_[x,m]
        base.extend((y[te]-fit(x[tr],y[tr],x[te]))**2)
        aug.extend((y[te]-fit(a[tr],y[tr],a[te]))**2)
    return {"anticipated_gain_pct":float(100*np.average(q,weights=weights)),
            "realized_gain_pct":float(100*(1-np.mean(aug)/np.mean(base))),
            "baseline_log_MSE":float(np.mean(base)),"augmented_log_MSE":float(np.mean(aug))}
def splits(n):return list(KFold(5,shuffle=True,random_state=SEED).split(np.arange(n)))
def epa():
    raw=_get()
    if hashlib.sha256(raw).hexdigest()!=EXPECTED_SHA:raise ValueError("source hash")
    rec,_=read_paired_epa(parse_epa_workbook(raw))
    indexed={g:{r[0]:r for r in rec[g]} for g in EXPECTED_GENES}
    ids=sorted(set.intersection(*(set(d) for d in indexed.values())))
    if len(ids)!=92:raise ValueError("n")
    x=np.asarray([indexed[EXPECTED_GENES[0]][i][3:] for i in ids])
    for g in EXPECTED_GENES:
        if not np.array_equal(x,np.asarray([indexed[g][i][3:] for i in ids])):raise ValueError("covariate mismatch")
    folds=splits(len(ids)); out={}
    for g in EXPECTED_GENES:
        y=np.log1p(np.asarray([indexed[g][i][2] for i in ids]))
        out[g]={h:pair(x,np.log1p(np.asarray([indexed[h][i][1] for i in ids])),y,folds) for h in EXPECTED_GENES}
    allpairs=[v for row in out.values() for v in row.values()]
    p=np.asarray([v["anticipated_gain_pct"] for v in allpairs]);r=np.asarray([v["realized_gain_pct"] for v in allpairs])
    diag=[out[g][g] for g in EXPECTED_GENES];off=[out[g][h] for g in EXPECTED_GENES for h in EXPECTED_GENES if g!=h]
    return {"status":"TRAINING_PROXY_EPA_EXECUTED","n":92,"pairs":out,
            "descriptive_spearman":float(spearmanr(p,r).statistic),
            "n_negative_realized":int((r<0).sum()),
            "mean_optimism_pp":float(np.mean(p-r)),
            "matched_mean_predicted":float(np.mean([v["anticipated_gain_pct"] for v in diag])),
            "matched_mean_realized":float(np.mean([v["realized_gain_pct"] for v in diag])),
            "alternative_mean_predicted":float(np.mean([v["anticipated_gain_pct"] for v in off])),
            "alternative_mean_realized":float(np.mean([v["realized_gain_pct"] for v in off])),
            "no_rows_exported":True}
def ariana():
    x,y,_=ariana_source()
    if x is None or len(y)!=47:raise ValueError("source gate")
    return {"status":"TRAINING_PROXY_ARIANA_EXECUTED","n":47,
        "arms":{name:pair(x[:,:5],x[:,col],np.log(y),splits(47)) for name,col in [("OH",5),("SSDA",6)]},
        "no_rows_exported":True}
if __name__=="__main__":
    print(json.dumps({"epa":epa,"ariana":ariana}[sys.argv[1]](),indent=2,allow_nan=False))
