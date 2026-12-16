"""Interpolate normalized observation and overlap weights within each range."""
from .run import scale, setup, model, weights, ARMS, AXES, METRICS, ConvergenceWarning
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
from pathlib import Path
import os
from types import SimpleNamespace

GRID=sorted(set(range(0,101,5))|{1,2,3,4,96,97,98,99})
CHECK=[0,25,50,75,90,95,99,100]


def scan(name,t,reps=199):
    d,x,f=setup(t)
    b=pd.factorize(t.block,sort=True)[0]
    rng=np.random.default_rng(20261217)
    fit=model()
    samples=[]
    for i in range(-1,reps):
        u=np.ones(len(t)) if i<0 else rng.exponential(size=b.max()+1)[b]
        a=u/np.bincount(d,weights=u)[d]
        try:
            q=weights(x,d,u,fit)
        except (ConvergenceWarning,ValueError,np.linalg.LinAlgError):
            if i<0:
                raise
            fit=model()
            continue
        if i<0:
            rows=[]
            for k in GRID:
                w=((100-k)*a+k*q)/100
                stats=[]
                for j in (0,1):
                    mass=np.bincount(b[d==j],weights=w[d==j])
                    stats.extend([1/(mass@mass),mass.max()])
                rows.append([name,k,*stats,np.max(abs((w*(2*d-1))@x)),*f(w)[1]])
        else:
            samples.append([f(((100-k)*a+k*q)/100)[1] for k in CHECK])
    v=np.asarray(samples)
    assert len(v)>=.9*reps and np.isfinite(v).all()
    intervals=[]
    for j,k in enumerate(CHECK):
        for h,side in enumerate(ARMS):
            z=v[:,j,h]
            intervals.append([name,k,side,*np.quantile(z,[.025,.975]),len(z),int(sum(z>0))])
    return rows,intervals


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
    target=t[~(t.range_state.eq('introduced')&t.tdwg1.eq(7))]
    assert len(target)==46888
    with ProcessPoolExecutor(max_workers=2) as p:
        panels=list(p.map(scan,['global','remove_introduced_7'],[t,target]))
    curve=pd.DataFrame(panels[0][0]+panels[1][0],columns=['stage','pct','native_eff','native_max','introduced_eff','introduced_max','imbalance',*ARMS])
    limits=pd.DataFrame(panels[0][1]+panels[1][1],columns=['stage','pct','arm','low','high','draws','positive'])
    ref=Path('analysis/v5/results/date_continents')
    base=pd.read_csv(ref/'omissions.csv').set_index('stage')
    raw=pd.read_csv(ref/'outside.csv')
    raw=raw[raw.metric=='between_month_adjusted'].set_index('arm')
    assert np.isfinite(curve.iloc[:,1:].to_numpy()).all()
    for r in curve.itertuples():
        for side in ARMS:
            if r.pct==100:
                np.testing.assert_allclose(getattr(r,side),base.loc[r.stage,'between_month_adjusted_'+side],atol=1e-6)
            if r.pct==0 and r.stage!='global':
                np.testing.assert_allclose(getattr(r,side),raw.loc[side,'raw'],atol=1e-6)
    for label,df in [('curve',curve),('limits',limits)]:
        df.to_csv(label+'.csv',index=False,float_format='%.12g')
        for line in Path(label+'.csv').read_text().splitlines():
            print('RESULT_'+label+' '+line)


if __name__=='__main__':
    main()
