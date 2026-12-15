"""Bounded major-revision analyses, 2026-12-07; aggregate-only, exploratory.
Do not modify historical benchmarks. Source identities must be verified.
"""
import json
import hashlib
import io
import re
from urllib.request import Request, urlopen
import numpy as np
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import Ridge
from openpyxl import load_workbook
from scripts.validate_publication_ariana import (
    source as ariana_source, evaluate, REF, AUG, ARMS, SOURCE, GIT_BLOB, SEED, B, num
)
from scripts.audit_epa_liver_rna_activity import _get
from scripts.inspect_epa_liver_crosswalk import parse_epa_workbook
from scripts.validate_epa_liver_rna_cyp import EXPECTED_SHA
from omics2pk.epa_liver_cyp_validation import read_paired_epa, EXPECTED_GENES
from scripts.audit_rotroff33_metformin_original_pk_omics import SUPPLEMENT, LIMIT
from omics2pk.rotroff33_clinical_e3 import actual_original_tables, measured_original_data

NEW_SEED=20261207

def epa():
    raw=_get()
    if hashlib.sha256(raw).hexdigest()!=EXPECTED_SHA:
        raise ValueError("EPA source identity")
    records,qc=read_paired_epa(parse_epa_workbook(raw))
    indexed={g:{r[0]:r for r in records[g]} for g in EXPECTED_GENES}
    ids=sorted(set.intersection(*(set(d) for d in indexed.values())))
    if not 80<=len(ids)<=100:
        raise ValueError("insufficient common-case donors")
    demo=np.asarray([indexed[EXPECTED_GENES[0]][i][3:] for i in ids])
    for g in EXPECTED_GENES:
        if not np.array_equal(demo,np.asarray([indexed[g][i][3:] for i in ids])):
            raise ValueError("demographic mismatch")
    x=np.log1p(np.asarray([[indexed[g][i][1] for g in EXPECTED_GENES] for i in ids]))
    y=np.asarray([[indexed[g][i][2] for g in EXPECTED_GENES] for i in ids])
    n,k=y.shape
    names=["baseline","PCA1","PCA3","all8"]+list(EXPECTED_GENES)
    preds={a:np.zeros_like(y) for a in names}
    for h in range(n):
        tr=np.arange(n)!=h
        ds=StandardScaler().fit(demo[tr])
        dt,dq=ds.transform(demo[tr]),ds.transform(demo[~tr])
        xs=StandardScaler().fit(x[tr])
        xt,xq=xs.transform(x[tr]),xs.transform(x[~tr])
        pca=PCA(n_components=3,svd_solver="full").fit(xt)
        pt,pq=pca.transform(xt),pca.transform(xq)
        pairs={"baseline":(dt,dq),"PCA1":(np.c_[dt,pt[:,:1]],np.c_[dq,pq[:,:1]]),
               "PCA3":(np.c_[dt,pt],np.c_[dq,pq]),"all8":(np.c_[dt,xt],np.c_[dq,xq])}
        for j,g in enumerate(EXPECTED_GENES):
            pairs[g]=(np.c_[dt,xt[:,j]],np.c_[dq,xq[:,j]])
        for name,(u,v) in pairs.items():
            # Standardize each actual final design, including PCA scores, inside the fold.
            sc=StandardScaler().fit(u)
            fit=Ridge(alpha=1).fit(sc.transform(u),np.log1p(y[tr]))
            preds[name][h]=np.maximum(0,np.expm1(np.minimum(fit.predict(sc.transform(v))[0],30)))
    losses={a:np.abs(p-y) for a,p in preds.items()}
    means={a:l.mean(axis=0) for a,l in losses.items()}
    rng=np.random.default_rng(NEW_SEED)
    indices=rng.integers(n,size=(1999,n))
    out={}
    for j,g in enumerate(EXPECTED_GENES):
        b=means["baseline"][j]
        delta=losses[g][:,j]-losses["PCA1"][:,j]
        boot=delta[indices].mean(axis=1)
        rank=1+sum(means[a][j]<means[g][j] for a in EXPECTED_GENES if a!=g)
        out[g]={"mae":{a:float(means[a][j]) for a in names},
                "relative_pct_vs_baseline":{a:float(100*(means[a][j]/b-1)) for a in names},
                "target_vs_PCA1_delta_MAE":float(delta.mean()),
                "target_vs_PCA1_relative_pct":float(100*(means[g][j]/means["PCA1"][j]-1)),
                "target_vs_PCA1_descriptive_99_375pct_interval":np.quantile(boot,[.003125,.996875]).tolist(),
                "target_transcript_rank_of_8":int(rank),
                "other_transcripts_median_MAE":float(np.median([means[a][j] for a in EXPECTED_GENES if a!=g]))}
    return {"status":"EPA_TARGETING_EXPLORATORY_EXECUTED","n_common":n,"n_source":100,
            "source_sha256":EXPECTED_SHA,"endpoints":out,
            "n_target_better_PCA1":sum(v["target_vs_PCA1_delta_MAE"]<0 for v in out.values()),
            "n_target_better_other_median":sum(v["mae"][g]<v["other_transcripts_median_MAE"] for g,v in out.items()),
            "median_target_vs_PCA1_relative_pct":float(np.median([v["target_vs_PCA1_relative_pct"] for v in out.values()])),
            "no_rows_exported":True,"not_external_validation":True}


def ariana():
    x,y,prov=ariana_source()
    if x is None or len(y)!=47: raise ValueError("source gate")
    with urlopen(Request(SOURCE,headers={"User-Agent":"Omics2PK-revision"}),timeout=45) as f:
        blob=f.read(1000001)
    if hashlib.sha1(("blob %d\0"%len(blob)).encode()+blob).hexdigest()!=GIT_BLOB:
        raise ValueError("source blob mismatch")
    wb=load_workbook(io.BytesIO(blob),read_only=True,data_only=True)
    rows=list(wb.active.values)
    wb.close()
    if str(rows[0][13]).strip()!="BMI" or str(rows[0][14]).strip()!="weight":
        raise ValueError("body size header")
    rows=[r for r in rows[1:] if any(v is not None for v in r)]
    # Confirm same original order as qualified source using all numeric non-binary fields.
    matrix=np.asarray([[num(r[11]),np.log(num(r[6])),num(r[3]),num(r[9]),num(r[10]),num(r[5])] for r in rows])
    if not np.allclose(matrix,np.c_[x[:,[0,2,4,5,6]],y],rtol=0,atol=1e-10):
        raise ValueError("body size source order mismatch")
    weight=np.asarray([num(r[14]) for r in rows],dtype=float)
    bmi=np.asarray([num(r[13]) for r in rows],dtype=float)
    if not (np.all(np.isfinite(weight)) and np.all(weight>0) and np.all(np.isfinite(bmi)) and np.all(bmi>0)):
        raise ValueError("missing body size, matched sensitivity abstain")
    xw=np.c_[x,np.log(weight/70.)]
    xb=np.c_[x,np.log(bmi/25.)]
    def sized():
        return {key:cols+[8] if key not in ("geometric_mean","OH_solanidine_only") else cols
                for key,cols in ARMS.items()}
    metrics={"weight":evaluate(xw,y,arms=sized()),"BMI":evaluate(xb,y,arms=sized()),
             "historical":evaluate(x,y)}
    # Exact same random stream as original OH test, used for all contrasts.
    rng=np.random.default_rng(SEED)
    perms=[]
    for _ in range(B):
        perm=np.arange(len(y))
        for sex in np.unique(x[:,1]):
            for dose in np.unique(x[:,2]):
                ind=np.flatnonzero((x[:,1]==sex)&(x[:,2]==dose))
                perm[ind]=rng.permutation(ind)
        perms.append(perm)
    boots=[np.bincount(rng.integers(len(y),size=len(y)),minlength=len(y)) for _ in range(B)]
    def uncertainty(xx,base,col):
        arms={REF:base,AUG:base+[col]}
        actual=evaluate(xx,y,arms=arms)
        null=[]
        for perm in perms:
            z=xx.copy();z[:,col]=xx[perm,col]
            null.append(evaluate(z,y,arms=arms)["delta_MAE"])
        vals=[];fails=0
        for counts in boots:
            try: vals.append(evaluate(xx,y,counts=counts,arms=arms)["delta_MAE"])
            except (ValueError,FloatingPointError,OverflowError): fails+=1
        return {"actual":actual,"permutation_n":B,
                "diagnostic_permutation_p":float((1+sum(v<=actual["delta_MAE"] for v in null))/(B+1)),
                "bootstrap_n_success":len(vals),"bootstrap_n_failed":fails,
                "descriptive_delta_MAE_quantiles":np.quantile(vals,[.025,.5,.975]).tolist() if vals else None}
    uq={"weight_OH":uncertainty(xw,[0,1,2,3,4,8],5),
        "weight_SSDA":uncertainty(xw,[0,1,2,3,4,8],6),
        "historical_SSDA":uncertainty(x,[0,1,2,3,4],6)}
    return {"status":"ARIANA_BODY_SIZE_EXPLORATORY_EXECUTED","n":47,"source":prov,
            "metrics":metrics,"uncertainty":uq,"no_rows_exported":True,
            "not_external_validation":True}


def rotroff():
    with urlopen(Request(SUPPLEMENT,headers={"User-Agent":"Omics2PK-review-schema"}),timeout=65) as f:
        raw=f.read(LIMIT+1)
    records,prov=measured_original_data(raw)
    clinical,omics=actual_original_tables(raw)
    headers=[str(v) for v in clinical[2][0].values()]
    # Only output column labels, not person rows. Candidate renal fields are not
    # automatically eligible; an explicit predose timestamp is needed.
    renal=[h for h in headers if re.search(r"creatinine|eGFR|cystatin|renal clearance",h,re.I)]
    pgx=[h for h in headers if re.search(r"genotype|rs[0-9]+|SLC22A|SLC47A|OCT[12]|MATE[12]",h,re.I)]
    named=[str(v) for v in omics[0][0].values() if re.search(r"\bcreatinine\b|\burea\b|cystatin",str(v),re.I)]
    # Any other clinical sheet requires explicit verified linkage and chronology.
    return {"status":"METFORMIN_SCHEMA_ONLY","source":prov,"clinical_PK_column_labels":headers,
            "renal_candidate_headers":renal,"PGx_candidate_headers":pgx,
            "candidate_molecular_headers":named,
            "predose_renal_covariate_verified":False,
            "stronger_renal_baseline_status":"BLOCKED_PENDING_INDEPENDENT_BASELINE_PROVENANCE",
            "no_rows_exported":True}


def main():
    import sys
    mode=sys.argv[1]
    result={"epa":epa,"ariana":ariana,"rotroff":rotroff}[mode]()
    print(json.dumps(result,indent=2,allow_nan=False))

if __name__=="__main__":
    try: main()
    except Exception as e:
        print(json.dumps({"status":"ABSTAIN_OR_FAILED","error_type":type(e).__name__}))
        raise SystemExit(2)
