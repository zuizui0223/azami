"""Slopes per pooled (equal-range prior) temperature seasonality SD.
All resampling units are physical 5-degree blocks. Fixed spline basis.
"""
import warnings
import numpy as np
import pandas as pd
from sklearn.preprocessing import SplineTransformer
from sklearn.linear_model import LogisticRegression
from sklearn.exceptions import ConvergenceWarning

def moments(z, region, w):
    # First column is seasonality, last column is chroma.
    mass=np.bincount(region,weights=w)
    active=mass>0
    m=mass[active]
    means=np.column_stack([np.bincount(region,weights=w*v)[active]/m for v in z.T])
    grand=w@z
    a=z-grand
    b=means-grand
    total=(a.T*w)@a
    between=(b.T*m)@b
    return total,between,total-between,1/(m@m),m.max()

def slopes(z,r,blocks,w):
    w=w/w.sum()
    total,between,within,eff,largest=moments(z,r,w)
    ans={'regESS':eff,'maxShare':largest,'obsESS':1/(w@w),
         'blockESS':1/np.sum(np.bincount(blocks,weights=w)**2),
         'mean':w@z[:,-1],'between_fraction':between[0,0]/total[0,0]}
    for key,c in [('all',total),('between',between),('within',within)]:
        ans[key]=c[0,-1]/c[0,0]
        ans[key+'_adj']=np.linalg.lstsq(c[:-1,:-1],c[:-1,-1],rcond=1e-10)[0][0]
        ans[key+'_sd']=np.sqrt(max(0,c[0,0]))
    return ans

def panel(x,y,d,regions,blocks,species,panel_name,reps=199):
    assert np.isfinite(x).all() and np.isfinite(y).all() and x.shape==(len(y),5)
    prior=.5/np.bincount(d)[d]
    def scale(a):
        a=a-prior@a
        sd=np.sqrt(prior@(a*a))
        return a[:,sd>1e-10]/sd[sd>1e-10]
    unit=np.sqrt(prior@((x[:,0]-prior@x[:,0])**2))
    x=scale(x)
    z=np.column_stack([x,y])
    spline=SplineTransformer(n_knots=5,degree=3,knots='quantile',include_bias=False,extrapolation='linear')
    design=np.ascontiguousarray(scale(np.column_stack([x,spline.fit_transform(x)]+[x[:,i]*x[:,j] for i in range(5) for j in range(i+1,5)])))
    block=np.unique(blocks,return_inverse=True)[1]
    masks=[d==i for i in (0,1)]
    arms=[(z[m],np.unique(regions[m],return_inverse=True)[1],block[m]) for m in masks]
    model=LogisticRegression(C=1e6,solver='newton-cholesky',max_iter=200,tol=1e-8,warm_start=True)
    def run(mult):
        w=mult/np.bincount(d,weights=mult)[d]
        with warnings.catch_warnings():
            warnings.simplefilter('error',ConvergenceWarning)
            model.fit(design,d,sample_weight=w*(len(d)/2))
        p=model.predict_proba(design)[:,1].clip(1e-8,1-1e-8)
        q=w*np.where(d==0,p,1-p)
        q/=np.bincount(d,weights=q)[d]
        bal=np.max(abs((q*(2*d-1))@design))
        if bal>.001: raise ValueError('balance')
        out={}
        for kind,v in [('raw',w),('overlap',q)]:
            a,b=[slopes(*arm,v[m]) for arm,m in zip(arms,masks)]
            for k in a:
                out[kind,k,'native']=a[k]
                out[kind,k,'introduced']=b[k]
                out[kind,k,'delta']=b[k]-a[k]
            out[kind,'imbalance','both']=np.max(abs((v*(2*d-1))@design))
        for k in a:
            out['change',k,'delta']=out['overlap',k,'delta']-out['raw',k,'delta']
        return out
    base=run(np.ones(len(y)))
    print(species,panel_name,[(k,round(v,4)) for k,v in base.items() if k[1] in ('between','within','mean')],flush=True)
    rng=np.random.default_rng(20261216)
    draws=[]
    for i in range(reps):
        try:
            draws.append(run(rng.exponential(size=block.max()+1)[block]))
        except (ConvergenceWarning,ValueError,np.linalg.LinAlgError):
            model.warm_start=False
        if i%50==49: print('spatial refits',i+1,len(draws),flush=True)
    rows=[]
    for k,v in base.items():
        lo,hi=np.quantile([s[k] for s in draws],[.025,.975]) if len(draws)>=.95*reps and draws else (np.nan,np.nan)
        rows.append(dict(species=species,panel=panel_name,weight=k[0],metric=k[1],arm=k[2],
                         estimate=v,lo=lo,hi=hi,refits=len(draws),unit=unit,
                         native_n=sum(masks[0]),intro_n=sum(masks[1]),
                         native_regions=len(set(regions[masks[0]])),intro_regions=len(set(regions[masks[1]]))))
    return pd.DataFrame(rows)
