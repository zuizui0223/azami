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
    z,_=M.standardise_cells(c,M.EXTRA)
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
    X=[];Y=[];W=[]
    for _ in range(24):
        ix=[rng.choice(len(t['x']),8,replace=False) for t in taxa]
        x=np.stack([t['x'][p] for t,p in zip(taxa,ix,strict=True)])
        y=np.stack([t['y'][p] for t,p in zip(taxa,ix,strict=True)])
        i,j,status=M.climate_pair_indices(x,sector)
        if status!='qualified':continue
        deg=np.bincount(np.r_[i,j],minlength=len(taxa))
        w=np.repeat(deg/(8*len(i)),8)
        X.append((x-x.mean(1,keepdims=True)).reshape(-1,5))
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
    print('PASS all 15 frozen coefficients; aggregate bins',len(rows),'from',sup,flush=True)
if __name__=='__main__':main()
