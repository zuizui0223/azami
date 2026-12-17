"""Calendar-year adjustment and repeated-area temporal gradients of photo chroma."""
from .run import scale, setup, model, weights, ARMS, AXES, ConvergenceWarning
from ..date_slopes.fit import encode, gram, coefficient
import numpy as np
import pandas as pd
from pathlib import Path
from types import SimpleNamespace
import os

KEYS=['month','month_year','year_adjustment','region_month_per_year','cell_month_per_year']


def panel(t):
    dt=pd.to_datetime(t.observed_on,format='mixed',errors='raise')
    year=dt.dt.year.to_numpy(int)
    month=(dt.dt.month.to_numpy()-1+6*(t.latitude.to_numpy()<0))%12
    region=encode(t.tdwg_level3_code)
    y=t.corolla_lab_chroma_median.to_numpy(float)
    z=np.column_stack([t[AXES].to_numpy(float),y-y.mean()])
    yr=encode(year)
    nr,ny=region.max()+1,yr.max()+1
    recent=(year>=2016)&(year<=2025)
    cell=encode(region,np.floor(t.latitude),np.floor(t.longitude))
    strata=[encode(g[recent],month[recent]) for g in (region,cell)]
    a=np.column_stack([year[recent]-2020,z[recent]])
    support=[len(t),year.min(),year.max(),ny,recent.sum()]
    for g in strata:
        lo=np.full(g.max()+1,9999)
        hi=np.zeros(len(lo))
        np.minimum.at(lo,g,year[recent])
        np.maximum.at(hi,g,year[recent])
        support.extend([(hi>lo).sum(),(hi>lo)[g].sum()])
        assert (hi>lo).any()

    def fit(w):
        w=w/w.sum()
        mass=np.bincount(region,weights=w)
        def sums(g):
            return np.column_stack([np.bincount(g,weights=w*v) for v in z.T])
        def table(i,j,n,m):
            return np.bincount(i*m+j,weights=w,minlength=n*m).reshape(n,m)
        rz=sums(region)
        between=rz.T@(rz/mass[:,None])
        within=(z.T*w)@z-between
        mu=w@z
        between-=np.outer(mu,mu)
        counts=np.column_stack([table(region,month,nr,12),table(region,yr,nr,ny)])
        share=counts/mass[:,None]
        mat=np.diag(counts.sum(0))
        mat[:12,12:]=table(month,yr,12,ny)
        mat[12:,:12]=mat[:12,12:].T
        mat-=share.T@counts
        cross=np.vstack([np.pad(sums(month),((0,11-month.max()),(0,0))),sums(yr)])-share.T@rz
        proj=np.linalg.lstsq(within[:5,:5],cross[:,:5].T,rcond=1e-10)[0]
        mat-=cross[:,:5]@proj
        rhs=cross[:,5]-proj.T@within[:5,5]
        slopes=[]
        for n in (12,12+ny):
            beta=np.linalg.lstsq(mat[:n,:n],rhs[:n],rcond=1e-10)[0]
            cov=between.copy()
            cov[:5,5]-=(rz[:,:5]-mass[:,None]*mu[:5]).T@(share[:,:n]@beta)
            slopes.append(coefficient(cov)[0])
        slopes.append(slopes[1]-slopes[0])
        u=w[recent]
        total=(a.T*u)@a
        for g in strata:
            slopes.append(coefficient(total-gram(a,u,g))[0])
        return np.array(slopes)
    return fit,support


def scan(t,reps=199):
    d,x,ref=setup(t)
    panels=[panel(t[d==j]) for j in (0,1)]
    blocks=pd.factorize(t.block,sort=True)[0]
    rng=np.random.default_rng(20261217)
    solver=model()
    values=[]
    for i in range(-1,reps):
        u=np.ones(len(t)) if i<0 else rng.exponential(size=blocks.max()+1)[blocks]
        try:
            q=weights(x,d,u,solver)
        except (ConvergenceWarning,ValueError,np.linalg.LinAlgError):
            if i<0:
                raise
            solver=model()
            continue
        pair=[]
        for w in (u,q):
            one,two=[p[0](w[d==j]) for j,p in enumerate(panels)]
            matrix=np.stack([one,two,two-one],axis=1)
            if i<0:
                np.testing.assert_allclose(matrix[0],ref(w)[1],atol=1e-7)
            pair.append(matrix)
        values.append(pair)
    v=np.asarray(values)
    assert len(v)-1>=.95*reps and np.isfinite(v).all()
    rows=[]
    for j,label in enumerate(['raw','overlap']):
        for k,key in enumerate(KEYS):
            for h,side in enumerate(ARMS):
                z=v[:,j,k,h]
                rows.append([label,key,side,z[0],*np.quantile(z[1:],[.025,.975]),len(z)-1])
    return (pd.DataFrame(rows,columns=['weight','metric','arm','estimate','low','high','draws']),
            pd.DataFrame([[ARMS[j],*p[1]] for j,p in enumerate(panels)],
                columns=['arm','n','first','last','years','n2016_25','region_months','region_n','cell_months','cell_n']))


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
    slopes,support=scan(t)
    for label,df in [('calendar',slopes),('coverage',support)]:
        df.to_csv(label+'.csv',index=False,float_format='%.12g')
        for line in Path(label+'.csv').read_text().splitlines():
            print('RESULT_'+label+' '+line)


if __name__=='__main__':
    main()
