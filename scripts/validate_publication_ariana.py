"""Author-published ARIANA data; aggregate-only scholarly reanalysis.

Protocol: docs/publication_20261206/ariana_protocol.md, frozen before fit.
No source row, patient identifier, fitted individual value, or workbook saved.
"""
import hashlib
import io
import json
import math
from urllib.request import Request, urlopen

import numpy as np
from openpyxl import load_workbook
from sklearn.linear_model import Ridge, LinearRegression
from sklearn.preprocessing import StandardScaler

SOURCE = "https://raw.githubusercontent.com/katjajust/Solandine-Metoprolol-Correlations/main/Solanidine_metoprolol_ratios_PGx.xlsx"
GIT_BLOB = "8a489ec94cd9402d1c5540ae5cad7843a0cb3de9"
SEED = 20261206
B = 199
ARMS = {
    "geometric_mean": [],
    "clinical": [0,1,2,3],
    "clinical_PGx": [0,1,2,3,4],
    "OH_solanidine_only": [5],
    "clinical_OH": [0,1,2,3,5],
    "clinical_PGx_OH": [0,1,2,3,4,5],
    "clinical_PGx_SSDA": [0,1,2,3,4,6],
    "clinical_PGx_mean": [0,1,2,3,4,7],
}
REF, AUG = "clinical_PGx", "clinical_PGx_OH"


def num(v):
    if v is None or (isinstance(v,str) and not v.strip()):
        return None
    if isinstance(v,bool):
        return float(v)
    try:
        v = float(v)
    except (ValueError,TypeError):
        raise ValueError("unrecognized numeric cell") from None
    if not math.isfinite(v):
        raise ValueError("nonfinite numeric cell")
    return v


def binary(v, mapping):
    if isinstance(v,str) and v.strip().casefold() in mapping:
        return float(mapping[v.strip().casefold()])
    z = num(v)
    if z not in (0.,1.,None):
        raise ValueError("unexpected binary coding")
    return z


def source():
    with urlopen(Request(SOURCE, headers={"User-Agent":"Omics2PK-research"}), timeout=45) as f:
        blob = f.read(1000001)
    if len(blob)>1000000:
        raise ValueError("source size")
    digest = hashlib.sha1(("blob %d\0" % len(blob)).encode()+blob).hexdigest()
    if digest!=GIT_BLOB:
        raise ValueError("source blob mismatch")
    book = load_workbook(io.BytesIO(blob), read_only=True, data_only=True)
    if len(book.sheetnames)!=1:
        raise ValueError("source sheet count")
    rows=list(book.active.values)
    book.close()
    required={0:"ID",3:"AS",5:"c(Metoprolol)[ng/ml]",6:"Daily Dose Metoprolol",
              8:"lnMR OH-metoprolol/metoprolol",9:"lnMR OH-solanidine/solanidine",
              10:"lnMR SSDA/solanidine",11:"Age (years)",12:"male sex",15:"CYP2D6 inhibitor intake"}
    if any(str(rows[0][i]).strip()!=v for i,v in required.items()):
        raise ValueError("header mismatch")
    rows=[r for r in rows[1:] if any(v is not None for v in r)]
    if len(rows)!=47 or len({str(r[0]).strip() for r in rows})!=47 or any(r[0] is None or not str(r[0]).strip() for r in rows):
        raise ValueError("identity mismatch")
    vals=[]
    for r in rows:
        age=num(r[11])
        sex=binary(r[12],{"yes":1,"no":0,"male":1,"female":0,"m":1,"f":0,"true":1,"false":0})
        dose=num(r[6])
        inh=binary(r[15],{"yes":1,"no":0,"true":1,"false":0,"ja":1,"nein":0})
        ascore,oh,ssda,c,mr=map(num,(r[3],r[9],r[10],r[5],r[8]))
        if any(z is None for z in (age,sex,dose,inh,ascore,oh,ssda,c,mr)):
            continue
        if not (age>=50 and dose in (95.,190.) and c>0 and ascore>=0):
            raise ValueError("source eligibility")
        vals.append([age,sex,math.log(dose),inh,ascore,oh,ssda,(oh+ssda)/2,c,mr])
    a=np.asarray(vals)
    if len(a)<35:
        raise ValueError("insufficient common-case donors")
    x,y,mr=a[:,:8],a[:,8],a[:,9]
    def corr(a,b): return float(np.corrcoef(a,b)[0,1])
    corr_checks={"OH_vs_drug_MR":corr(x[:,5],mr),"SSDA_vs_drug_MR":corr(x[:,6],mr),
                 "OH_vs_raw_C0":corr(x[:,5],y),"SSDA_vs_raw_C0":corr(x[:,6],y),"AS_vs_raw_C0":corr(x[:,4],y)}
    expected={"OH_vs_drug_MR":.907,"SSDA_vs_drug_MR":.946,"OH_vs_raw_C0":-.513,"SSDA_vs_raw_C0":-.533,"AS_vs_raw_C0":-.288}
    if any(abs(corr_checks[k]-v)>(.015 if "MR" in k else .03) for k,v in expected.items()):
        return None,None,{"status":"ABSTAIN_SOURCE_CORRELATION_MISMATCH","correlations":corr_checks,"n_common":len(a)}
    return x,y,{"source_git_blob":digest,"source_sha256":hashlib.sha256(blob).hexdigest(),
                "n_source":47,"n_common":len(a),"n_excluded":47-len(a),"correlations":corr_checks}


def evaluate(x,y,counts=None,transform="log",ols=False,arms=ARMS):
    n=len(y)
    counts=np.ones(n,dtype=int) if counts is None else np.asarray(counts)
    test=np.flatnonzero(counts)
    if len(test)<10:
        raise ValueError("too few distinct training people")
    draws=np.repeat(np.arange(n),counts)
    predictions={name:[] for name in arms}
    for h in test:
        train=draws[draws!=h]
        assert h not in train
        target=np.log(y[train]) if transform=="log" else y[train]
        for name,cols in arms.items():
            if not cols:
                raw=float(np.mean(target))
            else:
                tr=x[train][:,cols]
                scaler=StandardScaler().fit(tr)
                model=LinearRegression() if ols else Ridge(alpha=1)
                model.fit(scaler.transform(tr),target)
                raw=float(model.predict(scaler.transform(x[h:h+1,cols]))[0])
            p=math.exp(min(raw,30)) if transform=="log" else max(0.,raw)
            predictions[name].append(p)
    w=counts[test]
    metrics={}
    for name,p in predictions.items():
        p=np.asarray(p)
        e=p-y[test]
        metrics[name]={"MAE":float(np.average(abs(e),weights=w)),
                       "RMSE":float(np.sqrt(np.average(e*e,weights=w))),
                       "bias":float(np.average(e,weights=w)),
                       "P20_pct":float(100*np.average(abs(e)/y[test]<=.2,weights=w)),
                       "MALE":float(np.average(abs(np.log(np.maximum(p,1e-12)/y[test])),weights=w))}
    delta=metrics[AUG]["MAE"]-metrics[REF]["MAE"]
    return {"metrics":metrics,"delta_MAE":delta,
            "relative_delta_pct":100*delta/metrics[REF]["MAE"]}


def main():
    x,y,provenance=source()
    if x is None:
        print(json.dumps(provenance,indent=2))
        raise SystemExit(2)
    primary=evaluate(x,y)
    sensitivity={"raw_ridge":evaluate(x,y,transform="raw"),"log_OLS":evaluate(x,y,ols=True)}
    reduced={k:ARMS[k] for k in (REF,AUG)}
    rng=np.random.default_rng(SEED)
    null=[]
    for _ in range(B):
        z=x.copy()
        for sex in np.unique(x[:,1]):
            for dose in np.unique(x[:,2]):
                ind=np.flatnonzero((x[:,1]==sex)&(x[:,2]==dose))
                z[ind,5]=x[rng.permutation(ind),5]
        null.append(evaluate(z,y,arms=reduced)["delta_MAE"])
    boot=[]
    for _ in range(B):
        counts=np.bincount(rng.integers(len(y),size=len(y)),minlength=len(y))
        try:
            boot.append(evaluate(x,y,counts=counts,arms=reduced)["delta_MAE"])
        except (ValueError,FloatingPointError,OverflowError):
            pass
    return {"status":"ARIANA_ORIGINAL_EXPLORATORY_REANALYSIS","provenance":provenance,
            "primary":primary,"sensitivity":sensitivity,
            "permutations":{"n":B,"p":(1+sum(v<=primary["delta_MAE"] for v in null))/(B+1),
                            "delta_quantiles":np.quantile(null,[.025,.5,.975]).tolist()},
            "refit_bootstrap":{"n_requested":B,"n_success":len(boot),"n_failed":B-len(boot),
                               "delta_quantiles":np.quantile(boot,[.025,.5,.975]).tolist() if boot else None},
            "not_external_validation":True,"not_prospective":True,"individual_rows_exported":False}


if __name__=="__main__":
    try:
        print(json.dumps(main(),indent=2,allow_nan=False))
    except Exception as e:
        print(json.dumps({"status":"ABSTAIN_OR_FAILED","error_type":type(e).__name__}))
        raise SystemExit(2)
