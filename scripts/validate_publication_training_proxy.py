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
def selection_policy(x, markers, y, matching, folds):
    """Fixed outer-fold selection; inner CV option includes baseline."""
    names=list(EXPECTED_GENES)
    designs=[x]+[np.c_[x,markers[:,i]] for i in range(len(names))]
    strategies=["reference","mechanistic","univariate","conditional","inner_cv_or_none"]
    pred={k:np.full(len(y),np.nan) for k in strategies}
    counts={k:{h:0 for h in ["none"]+names} for k in strategies}
    seen=np.zeros(len(y),dtype=int)
    def score(a,b):
        a=a-a.mean(); b=b-b.mean()
        den=np.dot(a,a)*np.dot(b,b)
        return float(np.dot(a,b)**2/den) if den>0 else 0.
    for i,(tr,te) in enumerate(folds):
        assert not set(tr)&set(te)
        seen[te]+=1
        z=np.c_[np.ones(len(tr)),x[tr]]
        yt=y[tr]
        ey=yt-z@np.linalg.lstsq(z,yt,rcond=None)[0]
        mt=markers[tr]
        em=mt-z@np.linalg.lstsq(z,mt,rcond=None)[0]
        uni=[score(yt,mt[:,h]) for h in range(len(names))]
        cond=[score(ey,em[:,h]) for h in range(len(names))]
        inner=list(KFold(4,shuffle=True,random_state=SEED+i).split(tr))
        inner_losses=[]
        for d in designs:
            loss=0.
            for a,b in inner:
                assert not set(tr[a])&set(te) and not set(tr[b])&set(te)
                loss+=float(np.sum((yt[b]-fit(d[tr[a]],yt[a],d[tr[b]]))**2))
            inner_losses.append(loss/len(tr))
        choices=[0,1+names.index(matching),1+int(np.argmax(uni)),1+int(np.argmax(cond)),int(np.argmin(inner_losses))]
        for k,choice in zip(strategies,choices):
            d=designs[choice]
            pred[k][te]=fit(d[tr],y[tr],d[te])
            counts[k][(["none"]+names)[choice]]+=1
    assert np.all(seen==1)
    assert all(np.isfinite(v).all() for v in pred.values())
    back=lambda a:np.maximum(0,np.expm1(np.minimum(a,30)))
    observed=np.expm1(y)
    mse={k:float(np.mean((v-y)**2)) for k,v in pred.items()}
    mae={k:float(np.mean(np.abs(back(v)-observed))) for k,v in pred.items()}
    if mse["reference"]<=0 or mae["reference"]<=0:raise ValueError("degenerate baseline")
    return {k:{"log_MSE":mse[k],"relative_log_MSE_gain_pct":100*(1-mse[k]/mse["reference"]),
               "raw_MAE":mae[k],"relative_raw_MAE_change_pct":100*(mae[k]/mae["reference"]-1),
               "selected_fold_counts":counts[k]} for k in strategies}

def selection_epa():
    from pathlib import Path
    raw=_get()
    if hashlib.sha256(raw).hexdigest()!=EXPECTED_SHA:raise ValueError("source hash")
    rec,_=read_paired_epa(parse_epa_workbook(raw))
    indexed={g:{r[0]:r for r in rec[g]} for g in EXPECTED_GENES}
    ids=sorted(set.intersection(*(set(d) for d in indexed.values())))
    if len(ids)!=92:raise ValueError("n")
    x=np.asarray([indexed[EXPECTED_GENES[0]][i][3:] for i in ids])
    for g in EXPECTED_GENES:
        if not np.array_equal(x,np.asarray([indexed[g][i][3:] for i in ids])):raise ValueError("covariate mismatch")
    markers=np.log1p(np.asarray([[indexed[g][i][1] for g in EXPECTED_GENES] for i in ids]))
    if not np.isfinite(markers).all():raise ValueError("marker domain")
    archive=json.loads((Path(__file__).resolve().parents[1]/"docs/publication_20261206/review4_training_proxy_epa.json").read_text())["pairs"]
    folds=splits(len(ids)); out={}
    for g in EXPECTED_GENES:
        y=np.log1p(np.asarray([indexed[g][i][2] for i in ids]))
        if not np.isfinite(y).all():raise ValueError("outcome domain")
        a=selection_policy(x,markers,y,g,folds)
        expected=archive[g][g]
        if not np.allclose([a["reference"]["log_MSE"],a["mechanistic"]["log_MSE"]],
                           [expected["baseline_log_MSE"],expected["augmented_log_MSE"]],rtol=1e-8,atol=1e-9):
            raise ValueError("archived fixed-arm parity")
        out[g]=a
    summary={}
    for k in next(iter(out.values())):
        gain=[a[k]["relative_log_MSE_gain_pct"] for a in out.values()]
        mae=[a[k]["relative_raw_MAE_change_pct"] for a in out.values()]
        summary[k]={"mean_relative_log_MSE_gain_pct":float(np.mean(gain)),
                    "mean_relative_raw_MAE_change_pct":float(np.mean(mae)),
                    "n_log_MSE_improved":int(sum(v>1e-9 for v in gain)),
                    "n_log_MSE_worsened":int(sum(v< -1e-9 for v in gain)),
                    "n_raw_MAE_improved":int(sum(v< -1e-9 for v in mae)),
                    "n_raw_MAE_worsened":int(sum(v>1e-9 for v in mae)),
                    "selected_fold_counts":{h:sum(a[k]["selected_fold_counts"][h] for a in out.values()) for h in ["none"]+list(EXPECTED_GENES)}}
    return {"status":"EPA_FOLD_SELECTION_EXECUTED","n":92,"outer_folds":5,"endpoints":out,
            "summary":summary,"archived_fixed_arm_parity":True,"no_rows_exported":True,
            "exploratory_not_external_validation":True}

def ariana():
    x,y,_=ariana_source()
    if x is None or len(y)!=47:raise ValueError("source gate")
    return {"status":"TRAINING_PROXY_ARIANA_EXECUTED","n":47,
        "arms":{name:pair(x[:,:5],x[:,col],np.log(y),splits(47)) for name,col in [("OH",5),("SSDA",6)]},
        "no_rows_exported":True}
if __name__=="__main__":
    print(json.dumps({"epa":epa,"ariana":ariana,"selection_epa":selection_epa}[sys.argv[1]](),indent=2,allow_nan=False))
