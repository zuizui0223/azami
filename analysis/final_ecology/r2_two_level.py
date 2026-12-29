"""Within/between R2 on a single complete native panel. No regional sampling."""
from pathlib import Path
import os,sys,json
import numpy as np
import pandas as pd
from scipy.stats import t
from statsmodels.stats.multitest import multipletests

def fit(k):
    from r2_original_complete import prepare,H,M,S1
    V=M.H
    V.RANGE_BOUNDS=(np.log(.1),np.log(5000.))
    root=Path('work/bio18_geo/private/decoded')
    out=Path('work/replay-public');out.mkdir(parents=True)
    raw,panels=prepare(root/'observations.csv.gz',root/'measurement_receipt.json',Path('work/final/observations-three-traits.aesgcm'),out)
    d=panels['final_full'].copy()
    assert (len(d),d.accepted_key.nunique())==(158607,242) and d.accepted_key.notna().all()
    mp0=pd.read_csv(M.S.MAP);assert mp0.species.is_unique
    mp=dict(zip(mp0.species,mp0.scheme+":"+mp0.section))
    cols=list(H.CLIMATE+M.EXTRA)+list(S1)
    w=1/d.groupby('accepted_key').accepted_key.transform('size').to_numpy()
    z=d[cols].to_numpy(float)
    z-=np.average(z,axis=0,weights=w)
    z/=np.sqrt(np.average(z*z,axis=0,weights=w))
    assert np.isfinite(z).all()
    d[cols]=z
    keys=[];taxa=[]
    for key,g in d.groupby('accepted_key',sort=True):
        keys.append(key)
        taxa.append(dict(z=g[cols[:5]+[S1[k]]].to_numpy(),geo=g[['latitude','longitude']].to_numpy()))
    lab=M.resolve(raw,keys,mp)
    trait=M.TRAITS[k]
    T=V.prepare(taxa,lab,20261208,6)
    for r in T:np.testing.assert_allclose(r['A'][:,6:11].mean(0),0,atol=1e-9)
    theta,det,dg,var,scale=V.estimate(T,True)
    assert dg['converged'] and np.isfinite(theta).all()
    rows,variance=V.summaries(det,dg,var,scale,T,trait,'full_grabcut',6)
    a=pd.DataFrame(rows)
    a['model_p']=2*t.sf(abs(a.estimate/a.model_se),a.clusters-1)
    assert len(a)==15 and np.isfinite(a.select_dtypes('number')).all().all()
    diag=dict(trait=trait,observations=len(d),taxa=len(T),mapped_taxa=int(sum(lab!='unmapped')),
        mapped_obs=sum(r['n'] for r in T if r['label']!='unmapped'),sections=len(set(lab)-{'unmapped'}),
        singleton_taxa=sum(r['n']==1 for r in T),clusters=int(det['clusters']),range_km=float(scale),
        converged=bool(dg['converged']),both_starts=bool(dg['both_starts_converged']),
        gap=float(dg['start_objective_gap']),boundaries=int(dg['boundaries']))
    print('DIAG',diag,flush=True)
    a.to_csv(out/'effects.csv',index=False)
    pd.DataFrame([diag]).to_csv(out/'fit.csv',index=False)
    pd.DataFrame(variance).to_csv(out/'variances.csv',index=False)

def combine():
    out=Path('combined');out.mkdir()
    def read(n):
        parts=sorted(Path('fits').rglob(n+'.csv'))
        assert len(parts)==3
        return pd.concat([pd.read_csv(p) for p in parts],ignore_index=True)
    a=read('effects');f=read('fit')
    assert len(a)==45 and not a.duplicated(['trait','axis','level']).any()
    assert f.trait.nunique()==3 and f.drop(columns=['trait','range_km','gap','boundaries','both_starts']).nunique().eq(1).all()
    p=a.pivot(index=['trait','axis'],columns='level',values='estimate')
    np.testing.assert_allclose(p.among_taxa-p.within_taxon,p.among_minus_within,atol=1e-10)
    np.testing.assert_allclose(a.p,2*t.sf(abs(a.estimate/a.cluster_se),a.clusters-1),atol=1e-10)
    diff=a.level=='among_minus_within'
    for mask,n in [(~diff,30),(diff,15)]:
        assert mask.sum()==n
        a.loc[mask,'holm']=multipletests(a.loc[mask,'p'],method='holm')[1]
    a['holm45']=multipletests(a.p,method='holm')[1]
    a['family']=np.where(diff,'15 differences','30 slopes')
    for name,x in [('effects',a),('diagnostics',f),('variances',read('variances'))]:
        x.to_csv(out/(name+'.csv'),index=False)
        print('TABLE_'+name,x.to_csv(index=False),flush=True)
    lines=['# Full GrabCut two-level R2','', 'Common native observations. Holm adjustment across 30 slopes and separately across 15 direct contrasts.','',
           '|Trait|Axis|Level|Estimate|95% CI|P|Holm|','|---|---|---|---:|---|---:|---:|']
    for r in a.itertuples():
        lines.append(f'|{r.trait}|{r.axis}|{r.level}|{r.estimate:.4f}|[{r.lo:.4f}, {r.hi:.4f}]|{r.p:.4g}|{r.holm:.4g}|')
    Path(os.environ['GITHUB_STEP_SUMMARY']).write_text('\n'.join(lines)+'\n')
if __name__=='__main__':
    if sys.argv[1]=='combine':combine()
    else:fit(int(sys.argv[1]))
