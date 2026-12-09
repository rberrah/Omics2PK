"""Offline preliminary analysis: archived aggregate evidence + synthetic PK.
No original donor records, new clinical fits, or claim of empirical confirmation.
"""
import argparse, itertools, json
from pathlib import Path
import numpy as np
from numpy.polynomial.hermite import hermgauss

SEED = 20261209
GENES = ['CYP1A2','CYP2B6','CYP2C9','CYP2C19','CYP2D6','CYP2E1','CYP3A4','CYP4A11']

def specificity(source):
    a = json.loads(Path(source).read_text())
    assert a['n_common'] == 92 and set(a['endpoints']) == set(GENES)
    mat = np.array([[100*(a['endpoints'][g]['mae'][h]/a['endpoints'][g]['mae']['baseline']-1) for h in GENES] for g in GENES])
    diag = np.diag(mat)
    off = np.array([np.delete(mat[i],i) for i in range(8)])
    d = diag - np.median(off,axis=1)
    # Descriptive ranks, NOT a valid significance test: genes are not exchangeable.
    ranks = 1+(mat < diag[:,None]).sum(axis=1)
    return {'genes':GENES,'relative_MAE_matrix_pct':mat.tolist(), 'n_diagonal_best':int((ranks==1).sum()),'n_diagonal_beats_other_median':int((d<0).sum()),'median_diagonal_minus_other_median_pp':float(np.median(d)), 'mean_diagonal_pct':float(diag.mean()), 'mean_off_diagonal_pct':float(off.mean()),'per_endpoint_ranks':ranks.tolist(), 'no_independent_gene_p_value':True}

def fit(x,y,xt):
    mu=x.mean(0);sd=x.std(0);sd[sd==0]=1
    a=(x-mu)/sd;b=(xt-mu)/sd
    w=np.linalg.solve(a.T@a+np.eye(x.shape[1]),a.T@(y-y.mean()))
    return y.mean()+b@w

def logauc(z,f):
    if f==0:return np.zeros_like(z)
    if f==1:return -z
    return -np.logaddexp(np.log1p(-f),np.log(f)+z)

def simulation():
    # Fixed independent training/test draws, common random numbers across scenarios.
    rng=np.random.default_rng(SEED); reps=200; nt=2000
    nodes,weights=hermgauss(24); weights/=np.sqrt(np.pi)
    test=rng.normal(size=(nt,4)); train=rng.normal(size=(reps,400,4))
    out=[]
    for f,r2,tau in itertools.product([0.,.2,.8,1.],[0.,.75,1.],[.1,.5,1.]):
        # log pathway activity variance .25; r2 explained by baseline B.
        v=.25*(1-r2); b=.5*np.sqrt(r2)
        z=b*test[:,0]+np.sqrt(v)*test[:,1]; m=z+tau*test[:,2]
        y=logauc(z,f)+.2*test[:,3]
        mu0=b*test[:,0]; postv=v*tau*tau/(v+tau*tau)
        mu1=mu0+v/(v+tau*tau)*(m-mu0)
        def expect(mu,var):return logauc(mu[:,None]+np.sqrt(2*var)*nodes,f)@weights
        o0,o1=expect(mu0,v),expect(mu1,postv)
        # E[(E[Y|B,M]-E[Y|B])^2], nonnegative oracle gain; MC over B,M.
        oracle=float(np.mean((o1-o0)**2)); linear=f*f*v*v/(v+tau*tau)
        for n in [32,400]:
            deltas=[]
            for a in train[:,:n]:
                zz=b*a[:,0]+np.sqrt(v)*a[:,1];mm=zz+tau*a[:,2];yy=logauc(zz,f)+.2*a[:,3]
                p0=fit(a[:,[0]],yy,test[:,[0]])
                p1=fit(np.c_[a[:,0],mm],yy,np.c_[test[:,0],m])
                d=np.mean((y-p0)**2)-np.mean((y-p1)**2);deltas.append(d)
            d=np.asarray(deltas)
            out.append({'f_reference':f,'baseline_R2_for_log_activity':r2,'marker_noise_sd':tau,'n_train':n,'oracle_gain_logAUC_MSE':oracle,'local_linear_gain':linear,'median_estimated_MSE_gain':float(np.median(d)),'fraction_training_replicates_gain':float(np.mean(d>0))})
    assert all(x['oracle_gain_logAUC_MSE']<1e-25 for x in out if x['f_reference']==0 or x['baseline_R2_for_log_activity']==1)
    assert all(abs(x['oracle_gain_logAUC_MSE']-x['local_linear_gain'])<.015 for x in out if x['f_reference']==1)
    return {'status':'SYNTHETIC_ILLUSTRATION_ONLY','seed':SEED,'reps':reps,'test_n':nt,'scenarios':out}

def main():
    p=argparse.ArgumentParser();p.add_argument('--epa',required=True);p.add_argument('--output',required=True);a=p.parse_args()
    result={'status':'OFFLINE_PRETEST','specificity_archived_aggregate':specificity(a.epa),'synthetic':simulation()}
    Path(a.output).write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(json.dumps({'specificity':result['specificity_archived_aggregate'],'selected_synthetic_scenarios':[x for x in result['synthetic']['scenarios'] if x['marker_noise_sd']==.5 and x['f_reference'] in [0,.2,.8] and x['baseline_R2_for_log_activity'] in [0,.75,1]]},indent=2))
if __name__=='__main__':main()
