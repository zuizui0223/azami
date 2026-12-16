"""Paired geographic restriction and climate reweighting. No record-level exports."""
from pathlib import Path
from types import SimpleNamespace
from concurrent.futures import ProcessPoolExecutor
import warnings
import os
import numpy as np
import pandas as pd
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import SplineTransformer
from ..date_slopes.fit import AXES, prepare, by_arm

METRICS=['between','between_month_adjusted','within_month','within_month_year']
ARMS=['native','introduced','difference']


def design(x,arm):
    prior=.5/np.bincount(arm)[arm]
    def scale(a):
        a=a-prior@a
        s=np.sqrt(prior@(a*a))
        return a[:,s>1e-10]/s[s>1e-10]
    x=scale(x)
    spline=SplineTransformer(n_knots=5,degree=3,knots='quantile',include_bias=False,extrapolation='linear')
    return np.ascontiguousarray(scale(np.column_stack([x,spline.fit_transform(x)]+
        [x[:,i]*x[:,j] for i in range(5) for j in range(i+1,5)])))


def model():
    return LogisticRegression(C=1e6,solver='newton-cholesky',max_iter=200,tol=1e-8,warm_start=True)


def weights(X,d,u,fit):
    w=u/np.bincount(d,weights=u)[d]
    with warnings.catch_warnings():
        warnings.simplefilter('error',ConvergenceWarning)
        fit.fit(X,d,sample_weight=w*len(w)/2)
    p=fit.predict_proba(X)[:,1].clip(1e-8,1-1e-8)
    q=w*np.where(d==0,p,1-p)
    q/=np.bincount(d,weights=q)[d]
    if np.max(abs((q*(2*d-1))@X))>.001:
        raise ValueError('climate imbalance')
    return q


def setup(t):
    d=t.range_state.eq('introduced').to_numpy(int)
    ix=[d==j for j in (0,1)]
    data=[prepare(t.loc[m],t.loc[m,AXES].to_numpy(float),
                  t.loc[m,'corolla_lab_chroma_median'].to_numpy(float),
                  t.loc[m,'block'].to_numpy())[0] for m in ix]
    def slopes(q):
        v=np.array([[a['BIO4',k] for k in METRICS] for a in
                    [by_arm(dat,q[m]) for dat,m in zip(data,ix)]])
        return np.vstack([v,v[1]-v[0]]).T
    return d,design(t[AXES].to_numpy(float),d),slopes


def delete(t):
    d,X,slopes=setup(t)
    codes=t.tdwg_level3_code.to_numpy()
    rows=[]
    for j,side in enumerate(ARMS[:2]):
        for code in sorted(set(codes[d==j])):
            keep=(codes!=code)|(d!=j)
            a,b,f=setup(t[keep])
            v=f(weights(b,a,np.ones(len(a)),model()))
            rows.append([side,code if (~keep).sum()>=20 else 'small',*v.flatten()])
    return pd.DataFrame(rows,columns=['removed_from','region']+[k+'_'+s for k in METRICS for s in ARMS])


def paired(t,reps=199):
    mask=((t.range_state.eq('native')&t.tdwg1.eq(1))|(t.range_state.eq('introduced')&t.tdwg1.eq(7))).to_numpy()
    d,X,f=setup(t)
    e,Z,g=setup(t[mask])
    m1,m2=model(),model()
    b=pd.factorize(t.block,sort=True)[0]
    rng=np.random.default_rng(20261217)
    draws=[]
    for i in range(-1,reps):
        u=np.ones(len(t)) if i<0 else rng.exponential(size=b.max()+1)[b]
        try:
            w=weights(X,d,u,m1)
            q=weights(Z,e,u[mask],m2)
        except (ConvergenceWarning,ValueError,np.linalg.LinAlgError):
            if i<0: raise
            m1,m2=model(),model()
            continue
        A,B,C=f(w),g(w[mask]),g(q)
        draws.append(np.stack([A,B,C,B-A,C-B,C-A]))
    v=np.stack(draws)
    assert np.isfinite(v).all() and len(v)-1>=.95*reps
    np.testing.assert_allclose(v[:,3]+v[:,4],v[:,5],atol=1e-8)
    lo,hi=np.quantile(v[1:],[.025,.975],axis=0)
    rows=[]
    for i,label in enumerate(['global','restricted','refitted','selection','weight_change','total_change']):
        for j,k in enumerate(METRICS):
            for l,s in enumerate(ARMS):
                rows.append([label,k,s,v[0,i,j,l],lo[i,j,l],hi[i,j,l],len(v)-1])
    return pd.DataFrame(rows,columns=['stage','metric','arm','estimate','low','high','refits'])


def scale(t):
    t=t.copy()
    x=t[AXES].to_numpy(float)
    d=t.range_state.eq('introduced').to_numpy(int)
    p=.5/np.bincount(d)[d]
    x-=p@x
    sd=np.sqrt(p@(x*x))
    t[AXES]=x/sd
    return t,sd[0]


def main():
    from ..part2_vulgare_overlap import restore,P
    root=Path('work/submission/private')
    f=restore(SimpleNamespace(original=root/'original.zip.enc',measurements=root/'measurements.zip.enc',authority=root/'authority.zip'))
    for key in ('AZAMI_METADATA_KEY','AZAMI_MEASUREMENTS_KEY'):
        os.environ.pop(key,None)
    t=f.loc[f.taxon_name.eq('Cirsium vulgare')].copy()
    t['block']=P.physical_blocks(t)
    assert len(t)==89810 and t.native_primary.sum()==37104
    t,sd=scale(t[AXES+['block','latitude','longitude','tdwg_level3_code','range_state','tdwg1','observed_on','corolla_lab_chroma_median']])
    with ProcessPoolExecutor(max_workers=2) as pool:
        a=pool.submit(delete,t)
        b=pool.submit(paired,t)
        de,pa=a.result(),b.result()
    assert len(de)==147 and np.isfinite(de.iloc[:,2:]).all().all()
    for stage,panel in [('global','global'),('refitted','EU_NA')]:
        ref=pd.read_csv('analysis/v5/results/date_slopes/'+panel+'/slopes.csv')
        ref=ref[(ref.weight=='overlap')&(ref.axis=='BIO4')&(ref.species=='Cirsium vulgare')]
        check=pa[pa.stage==stage].merge(ref,on=['metric','arm'],validate='one_to_one')
        assert len(check)==12
        np.testing.assert_allclose(check.estimate_x,check.estimate_y*sd/check.sd,atol=1e-4)
    out=Path('influence')
    out.mkdir(exist_ok=True)
    for label,df in [('deletions',de),('paired',pa)]:
        df.to_csv(out/(label+'.csv'),index=False,float_format='%.12g')
        for line in (out/(label+'.csv')).read_text().splitlines():
            print('RESULT_'+label+' '+line)
    with open(os.environ['GITHUB_STEP_SUMMARY'],'a') as h:
        print('## Month-adjusted between-region slopes per global BIO4 SD',file=h)
        for r in pa[(pa.metric=='between_month_adjusted')&(pa.arm=='difference')].itertuples():
            print(f'- {r.stage} {r.estimate:.3f} [{r.low:.3f}, {r.high:.3f}]',file=h)
        print('Opposite signs after removing one region',sum((de.between_month_adjusted_native<0)&(de.between_month_adjusted_introduced>0)), 'of',len(de),file=h)


if __name__=='__main__':
    main()
