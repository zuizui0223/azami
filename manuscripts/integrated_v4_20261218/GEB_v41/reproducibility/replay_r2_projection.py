"""Aggregate partial-residual bins of the exact adopted R2 estimator; no observations exported."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v5 import part1_v143_v18_regional_covariance as M

def main():
    ap=argparse.ArgumentParser()
    for k in ('source','receipt','out'):ap.add_argument('--'+k,type=Path,required=True)
    a=ap.parse_args()
    d,_=M.load_source(a.source,a.receipt,M.EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    c,_=M.geo_aggregate(d,1,M.EXTRA)
    z,scales=M.standardise_cells(c,M.EXTRA)
    taxa=M.h.eligible_taxa(z)
    for t,(k,g) in zip(taxa,z.groupby('accepted_key',sort=True),strict=True):
        assert t['taxon']==str(k)
        t['x']=np.column_stack([t['x'],g[['_z6','_z7']].to_numpy()])
    assert (len(taxa),len(z),int(c.n_photos.sum()))==M.EXPECTED[1]
    beta,_,sup=M.projection(taxa)
    ref=pd.read_csv(M.REF)
    ref=ref[(ref['sample']=='all_cells')&(ref['scale']=='within_pair')&(ref.degrees==1)]
    for j,axis in enumerate(M.B.AXES):
        for k,trait in enumerate(M.TRAITS):
            q=ref[(ref.axis==axis)&(ref.trait==trait)]
            assert len(q)==1
            np.testing.assert_allclose(beta[j,k],float(q.beta.iloc[0]),atol=1e-10,rtol=1e-9)
    rng=np.random.default_rng(20261109)
    sector=np.array([t['sector'] for t in taxa])
    X=[];Y=[];W=[]; TX=np.zeros((len(taxa),5,5)); TY=np.zeros((len(taxa),5,3))
    for _ in range(24):
        ix=[rng.choice(len(t['x']),8,replace=False) for t in taxa]
        x=np.stack([t['x'][p] for t,p in zip(taxa,ix,strict=True)])
        y=np.stack([t['y'][p] for t,p in zip(taxa,ix,strict=True)])
        i,j,status=M.climate_pair_indices(x,sector)
        if status!='qualified':continue
        deg=np.bincount(np.r_[i,j],minlength=len(taxa))
        w=np.repeat(deg/(8*len(i)),8)
        xc=x-x.mean(1,keepdims=True); yc=y-y.mean(1,keepdims=True)
        TX+=np.einsum("nsi,nsj,n->nij",xc,xc,deg/(8*len(i)))
        TY+=np.einsum("nsi,nsj,n->nij",xc,yc,deg/(8*len(i)))
        X.append(xc.reshape(-1,5))
        Y.append((y-y.mean(1,keepdims=True)).reshape(-1,3))
        W.append(w)
    assert len(X)==sup['qualified_draws']
    x=np.concatenate(X);y=np.concatenate(Y);w=np.concatenate(W)
    keep=w>0;x=x[keep];y=y[keep];w=w[keep]
    np.testing.assert_allclose(np.linalg.solve(x.T@(w[:,None]*x),x.T@(w[:,None]*y)),beta,atol=1e-10)
    rows=[]
    for axis,trait in [('annual_rain','angle'),('radiation','angle'),('precipitation_seasonality','chroma')]:
        j=list(M.B.AXES).index(axis);k=list(M.TRAITS).index(trait)
        xx=x[:,j];pr=y[:,k]-x@beta[:,k]+xx*beta[j,k]
        order=np.argsort(xx,kind='stable')
        cut=np.interp(np.linspace(0,1,11),np.cumsum(w[order])/w.sum(),xx[order])
        cut=np.unique(cut)
        group=np.clip(np.searchsorted(cut,xx,side='right')-1,0,len(cut)-2)
        for i in range(len(cut)-1):
            mask=group==i
            if not mask.any():continue
            assert mask.sum()>=10
            rows.append(dict(axis=axis,trait=trait,bin=i+1,climate=np.average(xx[mask],weights=w[mask]),partial_residual=np.average(pr[mask],weights=w[mask]),weight_fraction=w[mask].sum()/w.sum(),endpoint_draws=int(mask.sum()),beta=beta[j,k]))
    a.out.mkdir(parents=True,exist_ok=True)
    pd.DataFrame(rows).to_csv(a.out/'r2_partial_bins.csv',index=False)
    # Sufficient statistics for all fifteen point estimates, no observations or coordinates.
    xx=x.T@(w[:,None]*x); xy=x.T@(w[:,None]*y)
    np.savez_compressed(a.out/'r2_projection_sufficient.npz',xtwx=xx,xtwy=xy,
                        axes=np.array(M.B.AXES),traits=np.array(M.TRAITS))
    np.testing.assert_allclose(np.linalg.solve(xx,xy),beta,atol=1e-10)
    import json
    local=np.full((len(taxa),5,3),np.nan)
    for i in range(len(taxa)):
        if np.linalg.matrix_rank(TX[i])==5:
            local[i]=np.linalg.solve(TX[i],TY[i])
    out=[]
    for axis,trait,sign in [('annual_rain','angle',1),('radiation','angle',-1),('precipitation_seasonality','chroma',1)]:
        j=list(M.B.AXES).index(axis); k=list(M.TRAITS).index(trait)
        vals=local[:,j,k]; valid=np.isfinite(vals)
        out.append(dict(axis=axis,trait=trait,eligible=len(taxa),estimable=int(valid.sum()),same_sign=int((vals[valid]*sign>0).sum()),opposite_sign=int((vals[valid]*sign<0).sum()),zero=int((vals[valid]==0).sum()),median=float(np.median(vals[valid]))))
    pd.DataFrame(out).to_csv(a.out/'r2_taxon_signs.csv',index=False)
    (a.out/'r2_scales.json').write_text(json.dumps(scales,indent=2)+'\n')
    print(out,scales,flush=True)
    print('PASS all 15 frozen coefficients; aggregate bins',len(rows),'from',sup,flush=True)
if __name__=='__main__':main()


