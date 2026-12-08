"""Metadata and dimensional consistency audit, no model fitting or source-row export."""
import json, hashlib, re
from io import BytesIO
from zipfile import ZipFile
from xml.etree import ElementTree as ET
from urllib.request import Request,urlopen
import numpy as np
from scripts.audit_rotroff33_metformin_original_pk_omics import LIMIT,SUPPLEMENT,_as_float
from scripts.qualify_rotroff33_original_metformin_patient_keys import SAMPLE
from omics2pk.rotroff33_clinical_e3 import actual_original_tables,measured_original_data

def main():
    with urlopen(Request(SUPPLEMENT,headers={"User-Agent":"Omics2PK-final-metadata-audit"}),timeout=65) as f:
        raw=f.read(LIMIT+1)
    records,prov=measured_original_data(raw)
    clinical,omics=actual_original_tables(raw)
    pk=clinical[2]
    assert pk[0][9]=="Amount of metformin in urine (0-24) (mg)"
    assert pk[0][4]=="AUClast (0-24)" and pk[0][10]=="CLr_renal clearance"
    ratios=[]
    for row in pk[1:]:
        auc,amount,clr=[_as_float(row.get(c)) for c in (4,9,10)]
        if all(v is not None and v>0 for v in (auc,amount,clr)):
            ratios.append((amount*1e6/(60*auc))/clr)
    ratios=np.asarray(ratios)
    # AUC ng*h/mL, urinary amount mg, renal CL mL/min imply ratio 1.
    unit={"n_complete_identity":len(ratios),"median_ratio":float(np.median(ratios)),
          "median_abs_relative_discrepancy":float(np.median(abs(ratios-1))),
          "n_within_1pct":int(np.sum(abs(ratios-1)<=.01)),
          "n_within_5pct":int(np.sum(abs(ratios-1)<=.05))}
    mol=omics[0]
    cols=sorted(set(mol[0])-{0})
    groups={k:[] for k in "ABC"}
    for row in mol[1:]:
        m=SAMPLE.fullmatch(row.get(0,"").strip())
        if m and m.groups()[2] in groups:
            groups[m.groups()[2]].append([_as_float(row.get(c)) for c in cols])
    matrices={k:np.asarray(v,dtype=float) for k,v in groups.items()}
    def diag(a):
        # A value equal to its leave-one-out mean is a clue, not proof of imputation.
        means=(a.sum(axis=0)-a)/(len(a)-1)
        return {"n_samples":len(a),"n_features":a.shape[1],
                "n_mean_like_cells_rel1e_8":int(np.isclose(a,means,rtol=1e-8,atol=1e-10).sum()),
                "n_mean_like_cells_rel1e_4":int(np.isclose(a,means,rtol=1e-4,atol=1e-10).sum()),
                "n_values_gt_100":int((a>100).sum()),
                "n_exact_integer_values":int((a==np.floor(a)).sum()),
                "n_zero":int((a==0).sum())}
    return {"status":"FINAL_SOURCE_DIMENSIONAL_AUDIT","source":prov,
            "metformin_units_identity":unit,
            "metabolome_numeric_scale_diagnostic":{**{k:diag(a) for k,a in matrices.items()},"ABC":diag(np.vstack(list(matrices.values())))},
            "upstream_preprocessing_not_certified":True,"no_individual_rows_exported":True}
if __name__=="__main__":
    try: print(json.dumps(main(),indent=2,allow_nan=False))
    except Exception as e:
        print(json.dumps({"status":"ABSTAIN_OR_FAILED","error_type":type(e).__name__}))
        raise SystemExit(2)
