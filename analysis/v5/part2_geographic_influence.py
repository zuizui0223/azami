"""Influence of continents and botanical regions. Only aggregate output."""
import numpy as np
import pandas as pd
from pathlib import Path
from sklearn.preprocessing import SplineTransformer
from sklearn.linear_model import LogisticRegression
from sklearn.exceptions import ConvergenceWarning
import warnings

def design(x,d):
    prior=.5/np.bincount(d)[d]
    def std(a):
        a=a-prior@a
        s=np.sqrt(prior@(a*a))
        return a[:,s>1e-10]/s[s>1e-10]
    x=std(x)
    spline=SplineTransformer(n_knots=5,degree=3,knots='quantile',include_bias=False,extrapolation='linear')
    return np.ascontiguousarray(std(np.column_stack([x,spline.fit_transform(x)]+[x[:,i]*x[:,j] for i in range(5) for j in range(i+1,5)])))

def stats(g):
    w,x,y=g.T
    w=w/w.sum()
    dx=x-w@x
    return (w*dx)@y/((w*dx)@dx)

def analyze(x,y,d,c,r,b,reps=199):
    assert np.isfinite(x).all() and np.isfinite(y).all()
    prior=.5/np.bincount(d)[d]
    sd=np.sqrt(prior@((x[:,0]-prior@x[:,0])**2))
    z=(x[:,0]-prior@x[:,0])/sd
    out=Path('attribution')
    out.mkdir(exist_ok=True)
    block=np.unique(b,return_inverse=True)[1]
    def setup(t):
        a=design(x[t],d[t])
        h=d[t]
        model=LogisticRegression(C=1e6,solver='newton-cholesky',max_iter=200,tol=1e-8,warm_start=True)
        def fit(mult):
            w=mult[t]/np.bincount(h,weights=mult[t])[h]
            with warnings.catch_warnings():
                warnings.simplefilter('error',ConvergenceWarning)
                model.fit(a,h,sample_weight=w*len(h)/2)
            p=model.predict_proba(a)[:,1].clip(1e-8,1-1e-8)
            q=w*np.where(h==0,p,1-p)
            q/=np.bincount(h,weights=q)[h]
            err=max(abs((q*(2*h-1))@a))
            if err>.001:raise ValueError('balance')
            v=np.zeros(len(d))
            v[t]=q
            return v,err
        return fit
    arms=[d==0,d==1]
    full=np.ones(len(d),bool)
    eu=(d==1)|(c==1)
    na=(d==0)|(c==7)
    one=np.ones(len(d))
    F=setup(full)
    E=setup(eu&na)
    q,err=F(one)
    l,err2=E(one)
    rows=[]
    influence=[]
    def moments(w,t):
        ids,i=np.unique(r[t],return_inverse=True)
        mass=np.bincount(i,weights=w[t])
        g=np.column_stack([mass,np.bincount(i,weights=w[t]*z[t])/mass,np.bincount(i,weights=w[t]*y[t])/mass])
        return ids,g
    def summary(name,t,v,mode,balance=np.nan,details=False):
        for j,arm in enumerate(arms):
            u=arm&t&(v>0)
            ids,g=moments(v,u)
            w,X,Y=g.T
            w=w/w.sum()
            beta=stats(g)
            den=w@((X-w@X)**2)
            rows.append(dict(panel=name,mode=mode,arm=j,n=u.sum(),regions=len(w),ess=1/(w@w),slope=beta,mean=w@Y,bio4_sd=sd,imbalance=balance))
            if not details:continue
            counts=np.array([(u&(r==k)).sum() for k in ids])
            codes=np.array([c[u&(r==k)][0] for k in ids])
            contrib=w*(X-w@X)*(Y-w@Y)/den
            assert abs(sum(contrib)-beta)<1e-8
            for level,groups in [('continent',codes),('TDWG3',ids)]:
                for k in np.unique(groups):
                    m=groups==k
                    if counts[m].sum()<20:continue
                    a=w[m]/w[m].sum()
                    within=w[m]@((X[m]-a@X[m])*(Y[m]-a@Y[m]))/den
                    influence.append(dict(panel=name,mode=mode,arm=j,level=level,code=k,parent=codes[m][0],n=counts[m].sum(),mass=w[m].sum(),mean_z=a@X[m],mean_y=a@Y[m],contrib=contrib[m].sum(),internal=within,centroid=contrib[m].sum()-within,omit=stats(g[~m]) if (~m).sum()>1 else np.nan))
    summary('global',full,q,'refit',err,True)
    summary('EU_NA',eu&na,l,'refit',err2,True)
    summary('global',full,one,'raw',details=True)
    panels={'EU_all':eu,'all_NA':na,'EU_NA':eu&na}
    for j,code in [(0,3),(1,2),(1,5),(1,7),(1,8)]:
        panels['drop_%d_%d'%(j,code)]=~((d==j)&(c==code))
    for code in [2,5,8]:
        panels['NA_plus_'+str(code)]=na|((d==1)&(c==code))
    candidates=pd.DataFrame(influence)
    for arm in [0,1]:
        v=candidates.query("panel=='global' and mode=='refit' and level=='TDWG3' and arm==@arm")
        base=rows[arm]['slope']
        for key in v.loc[(v.omit-base).abs().nlargest(5).index,'code']:
            panels['remove_'+str(arm)+'_'+key]=~((d==arm)&(r==key))
    for name,t in panels.items():
        summary(name,t,q,'fixed')
        if name!='EU_NA':
            v,e=setup(t)(one)
            summary(name,t,v,'refit',e)
    pd.DataFrame(rows).to_csv(out/'panels.csv',index=False)
    candidates.to_csv(out/'influence.csv',index=False)
    # Paired reweightings use identical multipliers across geographic scopes.
    def contrast(a,h):
        def slope(v,t):
            return stats(moments(v,t)[1])
        intro=d==1
        north=intro&(c==7)
        glob=slope(a,intro)
        keep=slope(a,north)
        local=slope(h,north)
        values=dict(global_intro=glob,north_fixed=keep,north_refit=local,composition=keep-glob,refitting=local-keep,total=local-glob)
        for code in [2,5,7,8]:
            values['drop_'+str(code)]=slope(a,intro&(c!=code))-glob
        return values
    point=contrast(q,l)
    rng=np.random.default_rng(20261217)
    draws=[]
    for i in range(reps):
        mult=rng.exponential(size=block.max()+1)[block]
        try:draws.append(contrast(F(mult)[0],E(mult)[0]))
        except (ValueError,ConvergenceWarning,np.linalg.LinAlgError):continue
    assert len(draws)>=.95*reps
    dist=pd.DataFrame(draws)
    pd.DataFrame(dict(point=point,lo=dist.quantile(.025),hi=dist.quantile(.975),n=len(draws))).to_csv(out/'paired.csv')
    print(point,len(draws),flush=True)

def main():
    from .part2_vulgare_overlap import restore,U,P,SimpleNamespace
    root=Path('work/submission/private')
    f=restore(SimpleNamespace(original=root/'original.zip.enc',measurements=root/'measurements.zip.enc',authority=root/'authority.zip'))
    a=f.loc[f.taxon_name.eq('Cirsium vulgare')].copy()
    assert len(a)==89810
    axes=sorted(U.A.AXES,key=lambda k:k!='chelsa_bio04')
    assert axes[0]=='chelsa_bio04'
    analyze(a[axes].to_numpy(float),a.corolla_lab_chroma_median.to_numpy(float),a.range_state.eq('introduced').to_numpy(int),a.tdwg1.to_numpy(int),a.tdwg_level3_code.to_numpy(str),P.physical_blocks(a))
if __name__=='__main__':main()
