"""Numerical-only repair of the observer fixed-effect nuisance projection."""
import json
import sys
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.sparse.linalg import lsmr
from analysis.v5 import part2_life_stage_thermal as M

OUT=M.ROOT/"part2_life_stage_thermal_sparse"
ORIGINAL=M.residualize
DIAG=[]

def sparse_projection(a,groups,w,maxiter=1000,tol=1e-9):
    if len(groups)<4:
        return ORIGINAL(a,groups,w,maxiter,tol)
    # For a singleton nuisance level the corresponding row residual is exactly zero.
    # Recursive peeling preserves the least-squares residual on all other rows.
    keep=np.ones(len(w),bool);rounds=0
    while keep.any():
        ix=np.flatnonzero(keep);drop=np.zeros(len(ix),bool)
        for g in groups:
            counts=np.bincount(g[ix],minlength=int(g.max())+1)
            drop|=counts[g[ix]]==1
        if not drop.any():break
        keep[ix[drop]]=False;rounds+=1
    ix=np.flatnonzero(keep);z=np.zeros_like(a)
    info=dict(records=len(w),effective_rows=len(ix),singleton_zero_rows=int((~keep).sum()),peeling_rounds=rounds,groups=len(groups))
    if len(ix)==0:
        DIAG.append(dict(**info,status="all_singletons",iterations=0,orthogonality=0.0))
        return z,0,0.0
    root=np.sqrt(w[ix]);gi=[np.unique(g[ix],return_inverse=True)[1] for g in groups]
    sizes=[int(g.max())+1 for g in gi];offsets=np.r_[0,np.cumsum(sizes)]
    cols=np.concatenate([g+offsets[j] for j,g in enumerate(gi)])
    rows=np.tile(np.arange(len(ix)),len(gi))
    vals=np.tile(root,len(gi))
    X=sparse.csr_matrix((vals,(rows,cols)),shape=(len(ix),int(offsets[-1])))
    scale=np.sqrt(np.asarray(X.power(2).sum(axis=0)).ravel())
    assert np.all(scale>0)
    X=(X@sparse.diags(1/scale)).tocsr()
    maxit=0;maxerr=0.
    def error(v):
        return max(float(np.max(abs(np.bincount(g,weights=w[ix]*v)/np.bincount(g,weights=w[ix])))) for g in gi)
    for j in range(a.shape[1]):
        rhs=root*a[ix,j];res=rhs.copy()
        # Residual correction is on the identical weighted projection, not a different model.
        for _ in range(3):
            fit=lsmr(X,res,atol=1e-13,btol=1e-13,conlim=1e14,maxiter=20000)
            maxit=max(maxit,int(fit[2]));res-=X@fit[0]
            e=error(res/root)
            if e<10*tol:break
        if not np.isfinite(e) or e>=10*tol:
            DIAG.append(dict(**info,status="orthogonality_failed",iterations=maxit,orthogonality=float(e) if np.isfinite(e) else None))
            return None,maxit,np.nan
        z[ix,j]=res/root;maxerr=max(maxerr,e)
    # Certify weighted group mean zero on the full original roster, including peeled rows.
    for g in groups:
        den=np.bincount(g,weights=w)
        for j in range(a.shape[1]):
            e=float(np.max(abs(np.bincount(g,weights=w*z[:,j])[den>0]/den[den>0])))
            maxerr=max(maxerr,e)
    assert maxerr<10*tol
    DIAG.append(dict(**info,status="complete",iterations=maxit,orthogonality=maxerr))
    return z,maxit,maxerr

def self_test():
    M.self_test()
    rng=np.random.default_rng(261)
    for n in (80,130):
        groups=[rng.integers(0,k,n) for k in (7,9,5,25)]
        groups=[np.unique(g,return_inverse=True)[1] for g in groups]
        a=rng.normal(size=(n,5));w=rng.uniform(.1,3,n)
        z,it,e=sparse_projection(a,groups,w)
        assert z is not None and e<1e-8
        D=np.column_stack([np.eye(g.max()+1)[g] for g in groups])
        root=np.sqrt(w)[:,None]
        dense=a-D@np.linalg.lstsq(D*root,a*root,rcond=None)[0]
        np.testing.assert_allclose(z,dense,atol=1e-8,rtol=1e-8)
    DIAG.clear()
    print("PASS sparse weighted nuisance projection versus dense least squares",flush=True)

def main():
    self_test()
    M.residualize=sparse_projection
    M.OUT=OUT
    M.main()
    pd.DataFrame(DIAG).to_csv(OUT/"observer_projection_diagnostics.csv",index=False)
    p=OUT/"receipt.json";r=json.loads(p.read_text())
    r["numerical_repair"]="weighted sparse nuisance projection; identical estimator and original roster"
    r["observer_projection_diagnostics"]=len(DIAG)
    r["rows"]["observer_projection_diagnostics"]=len(DIAG)
    p.write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")

if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
