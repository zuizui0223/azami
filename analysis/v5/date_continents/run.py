"""Geographic sensitivity of BIO4 slopes. Only aggregate outputs."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from types import SimpleNamespace
import os
import numpy as np
import pandas as pd
from sklearn.exceptions import ConvergenceWarning
from ..date_influence.run import ARMS, AXES, METRICS, scale, setup, weights, model

LABELS=['global','Europe_native','NA_introduced','Europe_NA']


def evaluate(t, reps=199):
    # Codes refer to the original global block vector even after restriction.
    a,x,slopes=setup(t)
    b=t.block_id.to_numpy()
    rng=np.random.default_rng(20261217)
    values=[]
    fit=model()
    for i in range(-1,reps):
        u=np.ones(len(a)) if i==-1 else rng.exponential(size=t.attrs['n_blocks'])[b]
        try:
            w=weights(x,a,u,fit)
        except (ConvergenceWarning,ValueError,np.linalg.LinAlgError):
            if i==-1:
                raise
            fit=model()
            values.append(np.full((4,3),np.nan))
            continue
        if i==-1:
            stats=[]
            for j in [0,1]:
                m=a==j
                mass=np.bincount(b[m],weights=w[m])
                stats += [int(m.sum()),t.loc[m,'tdwg_level3_code'].nunique(),1/(mass@mass),mass.max()]
        values.append(slopes(w))
    return np.stack(values),stats


def run(t,reps=199):
    t=t.copy()
    assert t.tdwg1.notna().all()
    t['block_id']=pd.factorize(t.block,sort=True)[0]
    t.attrs['n_blocks']=t.block.nunique()
    native=t.range_state.eq('native')
    eu=~native|t.tdwg1.eq(1)
    na=native|t.tdwg1.eq(7)
    frames=[t,t[eu],t[na],t[eu&na]]
    with ProcessPoolExecutor(max_workers=2) as pool:
        jobs=[pool.submit(evaluate,p,reps) for p in frames]
        panels=[job.result() for job in jobs]
    values=np.stack([p[0] for p in panels],axis=1)
    values=values[np.isfinite(values).all(axis=(1,2,3))]
    assert len(values)-1>=.95*reps
    a,b,c,d=values.transpose(1,0,2,3)
    eu_eff=((b-a)+(d-c))/2
    na_eff=((c-a)+(d-b))/2
    np.testing.assert_allclose(eu_eff+na_eff,d-a,atol=1e-8)
    variants=[a,b,c,d,b-a,c-a,d-b,d-c,eu_eff,na_eff,d-a,d-c-b+a]
    labels=LABELS+['EU_first','NA_first','NA_after_EU','EU_after_NA',
                   'EU_average','NA_average','total_change','interaction']
    rows=[]
    for name,m in zip(labels,variants):
        bounds=np.quantile(m[1:],[.025,.975],axis=0)
        for j,k in enumerate(METRICS):
            for l,arm in enumerate(ARMS):
                rows.append([name,k,arm,m[0,j,l],*bounds[:,j,l],len(m)-1])
    summary=pd.DataFrame(rows,columns=['stage','metric','arm','estimate','low','high','refits'])
    stats=[[*p[1],*p[0][0].flatten()] for p in panels]
    labels=LABELS.copy()
    for side in ARMS[:2]:
        for code in sorted(t.loc[t.range_state==side,'tdwg1'].unique()):
            remove=(t.range_state==side)&(t.tdwg1==code)
            if t.loc[~remove & (t.range_state==side),'tdwg_level3_code'].nunique()<7:
                raise ValueError('insufficient geography')
            v,s=evaluate(t[~remove],0)
            stats.append([*s,*v[0].flatten()])
            labels.append('remove_'+side+'_'+str(int(code)))
    cols=[s+'_'+k for s in ARMS[:2] for k in ['n','regions','effective_blocks','largest_share']]
    support=pd.DataFrame(stats,columns=cols+[k+'_'+s for k in METRICS for s in ARMS])
    assert np.isfinite(support.to_numpy()).all()
    support.insert(0,'stage',labels)
    return summary,support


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
    summary,support=run(t)
    old=pd.read_csv('analysis/v5/results/date_influence/paired.csv')
    old.stage=old.stage.replace({'refitted':'Europe_NA'})
    check=summary.merge(old,on=['stage','metric','arm'],validate='one_to_one')
    assert len(check)==36
    np.testing.assert_allclose(check.estimate_x,check.estimate_y,atol=1e-5)
    for label,df in [('factorial',summary),('omissions',support)]:
        df.to_csv(label+'.csv',index=False,float_format='%.12g')
        for line in Path(label+'.csv').read_text().splitlines():
            print('RESULT_'+label+' '+line)
    with open(os.environ['GITHUB_STEP_SUMMARY'],'a') as h:
        print('## Introduced minus native regional BIO4 slopes, adjusted for observation month',file=h)
        for r in summary[(summary.metric=='between_month_adjusted')&(summary.arm=='difference')].itertuples():
            print(f'- {r.stage} {r.estimate:.3f} [{r.low:.3f}, {r.high:.3f}]',file=h)


if __name__=='__main__':
    main()
