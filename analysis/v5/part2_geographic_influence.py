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

def analyze(x,y,d,c,r,b,small,reps=199):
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
    full=np.ones(len(d),bool)
    north=(d==1)&(c==7)
    F=setup(full)
    E=setup(north|((d==0)&(c==1)))
    from itertools import product
    def prep(key):
        ids,i=np.unique(key[north],return_inverse=True)
        def agg(weights):
            w=weights[north]
            m=np.bincount(i,weights=w)
            return (m/m.sum(),np.bincount(i,weights=w*z[north])/m,np.bincount(i,weights=w*y[north])/m)
        return agg,ids,np.bincount(i)
    geos={'TDWG3':prep(r),'5deg':prep(b),'2deg':prep(small)}
    def split(A,B,ids,detail):
        betas={}
        extra={}
        for h in product([0,1],repeat=3):
            label=''.join(map(str,h))
            w,u,v=[(A,B)[h[j]][j] for j in range(3)]
            du=u-w@u
            variance=w@(du*du)
            betas[label]=((w*du)@v)/variance
            if label in ('000','111'):
                extra['var'+label]=variance
                extra['cov'+label]=(w*du)@v
                extra['ESS'+label]=1/(w@w)
                if detail:
                    # Each unordered pair contributes w_i w_j (x_i-x_j)(y_i-y_j) / Var(x).
                    j,k=np.triu_indices(len(w),1)
                    pair=w[j]*w[k]*(u[j]-u[k])*(v[j]-v[k])/variance
                    assert abs(pair.sum()-betas[label])<1e-8
                    g=np.select([np.isin(ids,['MAN','MIN','ONT','WIS']),np.isin(ids,['BRC','WAS','ORE']),ids=='CAL'],[0,1,2],3)
                    for a in range(4):
                        for h2 in range(a,4):
                            mask=(np.minimum(g[j],g[k])==a)&(np.maximum(g[j],g[k])==h2)
                            extra[f'pair{a}{h2}_{label}']=pair[mask].sum()
        t=betas
        total=t['111']-t['000']
        mass=.5*((t['100']-t['000'])+(t['111']-t['011']))
        climate=.25*sum(t[q+'1'+s]-t[q+'0'+s] for q in '01' for s in '01')
        colour=.25*sum(t[q+s+'1']-t[q+s+'0'] for q in '01' for s in '01')
        assert abs(mass+climate+colour-total)<1e-8
        return dict(**t,**extra,total=total,mass=mass,means=total-mass,climate=climate,colour=colour,
                    interaction=t['111']-t['011']-t['100']+t['000'])
    def run(mult):
        q,e=F(mult)
        l,f=E(mult)
        result={}
        for key,(agg,ids,n) in geos.items():
            A,B=agg(q),agg(l)
            result[key]=split(A,B,ids,key=='TDWG3')
            if key=='TDWG3':
                mask=n>=20
                def sub(t):
                    w,u,v=t
                    return w[mask]/w[mask].sum(),u[mask],v[mask]
                result['n20']=split(sub(A),sub(B),ids[mask],False)
                for a in range(4):
                    for j in range(a,4):
                        name=f'pair{a}{j}'
                        result[key][name+'_delta']=result[key][name+'_111']-result[key][name+'_000']
                result[key]['imbalance']=max(e,f)
        return result
    point=run(np.ones(len(d)))
    rng=np.random.default_rng(20261217)
    draws=[]
    for i in range(reps):
        try:draws.append(run(rng.exponential(size=block.max()+1)[block]))
        except (ValueError,ConvergenceWarning,np.linalg.LinAlgError):continue
    assert len(draws)>=.95*reps
    rows=[]
    for geo,t in point.items():
        nreg=len(geos[geo][1]) if geo!='n20' else int(sum(geos['TDWG3'][2]>=20))
        for metric,value in t.items():
            lo,hi=np.quantile([a[geo][metric] for a in draws],[.025,.975])
            rows.append(dict(geo=geo,regions=nreg,metric=metric,estimate=value,lo=lo,hi=hi,reps=len(draws)))
    pd.DataFrame(rows).to_csv(out/'decomposition.csv',index=False)
def main():
    from .part2_vulgare_overlap import restore,U,P,SimpleNamespace
    root=Path('work/submission/private')
    f=restore(SimpleNamespace(original=root/'original.zip.enc',measurements=root/'measurements.zip.enc',authority=root/'authority.zip'))
    a=f.loc[f.taxon_name.eq('Cirsium vulgare')].copy()
    assert len(a)==89810
    axes=sorted(U.A.AXES,key=lambda k:k!='chelsa_bio04')
    assert axes[0]=='chelsa_bio04'
    analyze(a[axes].to_numpy(float),a.corolla_lab_chroma_median.to_numpy(float),a.range_state.eq('introduced').to_numpy(int),a.tdwg1.to_numpy(int),a.tdwg_level3_code.to_numpy(str),P.physical_blocks(a),np.floor((a.latitude.to_numpy(float)+90)/2)*180+np.floor(((a.longitude.to_numpy(float)+180)%360)/2))
if __name__=='__main__':main()
