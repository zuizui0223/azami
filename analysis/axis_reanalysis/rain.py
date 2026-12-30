"""Fixed 1-degree R2, five rain windows. Export only aggregate statistics."""
from pathlib import Path
import json, time, os, hashlib
from concurrent.futures import ThreadPoolExecutor
import numpy as np, pandas as pd
from scipy.stats import norm
from statsmodels.stats.multitest import multipletests
from analysis.v5 import part1_grid_free_chelsa_month as C
from analysis.v5 import part1_v143_v18_regional_covariance as M
from r2_compact import projection
from axis_join import pair,read_axis
from verify_r2 import verify

root=Path('work/bio18_geo/private')
out=Path('work/results')
source=root/'decoded/observations.csv.gz'
rain='chelsa_bio12'
windows=['annual','warmest3','growing5','photo','prior3']
focal=[('annual_rain','angle'),('radiation','angle'),('precipitation_seasonality','chroma')]

def periods(p,t,m):
    assert p.shape==t.shape==(len(m),12) and np.isfinite(p).all() and np.isfinite(t).all()
    assert np.all(p>=0) and np.all((m>=1)&(m<=12))
    i=np.arange(len(m))
    q=sum(np.roll(t,-j,axis=1) for j in range(3)).round(7)
    start=q.argmax(1)
    warm=sum(p[i,(start+j)%12] for j in range(3))
    grow=np.where(t>=5,p,0).sum(1)
    return dict(warmest3=warm,growing5=grow,photo=p[i,m-1],prior3=sum(p[i,(m-1-j)%12] for j in (1,2,3)))

def monthly(d):
    import rasterio
    h=json.loads(Path(__file__).with_name('monthly_hashes.json').read_text())
    grid=json.loads(C.GRID_CONTRACT.read_text())['chelsa_bio01']
    def layer(key):
        var,month=key.split(':')
        path=root/(var+month+'.tif')
        for trial in range(4):
            try:
                rec=C.retrieve_month(C.SOURCE_TEMPLATE.replace('os.unil.cloud.switch.ch','zhc-c.s3.cloud.switch.ch').format(var=var,month=int(month)),path)
                assert rec['download_sha256']==h[key]
                with rasterio.open(path) as ds:
                    assert ds.count==1 and ds.crs.to_epsg()==4326
                    assert (ds.width,ds.height)==(grid['width'],grid['height'])
                    np.testing.assert_allclose(list(ds.transform)[:6],grid['transform'],rtol=0,atol=1e-9)
                v,diag=C.sample_grid(path,var,d[['latitude','longitude']])
                if var=='tas':v=C.physical_temperature(v)[0]
                print('verified',key,int(np.isfinite(v).sum()),flush=True)
                return np.asarray(v)
            except Exception as e:
                print(key,type(e).__name__,str(e)[:120],trial,flush=True)
                if trial==3:raise
                time.sleep(10*(trial+1))
            finally:path.unlink(missing_ok=True)
    with ThreadPoolExecutor(3) as pool:
        data=list(pool.map(layer,[f'{v}:{m}' for v in ['pr','tas'] for m in range(1,13)]))
    return np.column_stack(data[:12]),np.column_stack(data[12:])

def fixed(taxa,draws):
    x=np.vstack([t['x'] for t in taxa])
    y=np.vstack([t['y'] for t in taxa])
    sizes=np.array([len(t['x']) for t in taxa])
    start=sizes.cumsum()-sizes
    w=np.zeros_like(x)
    for ix,weights in draws:
        ii=start[:,None]+ix
        v=x[ii]
        w[ii]+=(v-v.mean(1,keepdims=True))*weights[:,None,None]*8
    a=w.T@x
    assert np.linalg.cond(a)<1e8
    l=np.linalg.solve((a+a.T)/2,w.T)
    return l@y,np.split(l,start[1:],axis=1)

def fit(name,taxa,draws,lab):
    b,L=fixed(taxa,draws)
    rows=[]
    for k,trait in enumerate(M.TRAITS):
        seed=20261208+10000*k
        T=M.H.prepare([dict(z=np.column_stack([t['x'],t['y'][:,k]]),geo=t['geo']) for t in taxa],lab,seed,M.H.M)
        theta,det,dg,_,scale=M.H.estimate(T,True)
        assert dg['converged'] and np.isfinite(theta).all()
        cov,_=M.projection_cov(T,L,theta,det['nugget'],seed)
        for j,axis in enumerate(M.B.AXES):
            se=np.sqrt(cov[j,j]);beta=b[j,k];delta=norm.ppf(.975)*se
            rows.append(dict(window=name,axis=axis,trait=trait,beta=beta,se=se,lo=beta-delta,hi=beta+delta,
                p=2*norm.sf(abs(beta/se)),focal=(axis,trait) in focal,range_km=scale,boundaries=dg['boundaries']))
    return pd.DataFrame(rows)

def main():
    out.mkdir(exist_ok=True)
    d,_=M.load_source(source,source.with_name('measurement_receipt.json'),M.EXTRA)
    cols=['obs_id','accepted_key','taxon_name']
    if 'observed_on' in pd.read_csv(source,nrows=0):cols.append('observed_on')
    raw=pd.read_csv(source,usecols=cols,dtype={'obs_id':str},low_memory=False)
    _,d,_=pair(d,raw.loc[d.index,'obs_id'],read_axis(root/'axis'))
    assert (len(d),d.accepted_key.nunique())==(157493,241)
    c,_=M.geo_aggregate(d,1,M.EXTRA)
    z,sc=M.standardise_cells(c,M.EXTRA)
    taxa=M.h.eligible_taxa(z)
    keys=[]
    for t,(k,g) in zip(taxa,z.groupby('accepted_key',sort=True),strict=True):
        assert t['taxon']==str(k)
        keys.append(k)
        t['x']=np.column_stack([t['x'],g[['_z6','_z7']].to_numpy()])
        t['geo']=g[['latitude','longitude']].to_numpy()
    d=d[d.accepted_key.isin(keys)].copy()
    assert (len(d),len(c),len(taxa))==(153527,7112,63)
    draws=[]
    b,L,sup=projection(taxa,draws=draws)
    assert len(draws)==24 and sup['represented_taxa']==56
    beta,ll=fixed(taxa,draws)
    np.testing.assert_allclose(np.hstack(L),np.hstack(ll),atol=1e-10,rtol=0)
    ref=Path(os.environ['LOCK'])/'r2_axis_only_pointwise_1deg.csv'
    date=pd.to_datetime(C.date_column(raw,root/'original-metadata.aesgcm').loc[d.index],format='mixed',errors='coerce',utc=True)
    print('fixed',len(d),len(c),sup,'dates',date.notna().sum(),flush=True)
    assert date.notna().all()
    with ThreadPoolExecutor(1) as pool:
        task=pool.submit(monthly,d)
        verify(taxa,z,source,ref,b,L,sup)
        p,t=task.result()
    alt=periods(p,t,date.dt.month.to_numpy(int))
    m=pd.read_csv(M.S.MAP)
    lab=M.resolve(raw,keys,dict(zip(m.species,m.scheme+':'+m.section)))
    results=[pd.read_csv(ref).query("cohort=='axis_only_matched'")[['axis','trait','beta','se','lo','hi','p']].copy()]
    results[0]['window']='annual'
    results[0]['focal']=[(a,b) in focal for a,b in zip(results[0].axis,results[0].trait)]
    xs={'annual':c[rain].to_numpy()}
    for name,v in alt.items():
        cells,_=M.geo_aggregate(d.assign(chelsa_bio12=v),1,M.EXTRA)
        pd.testing.assert_frame_equal(c.drop(columns=rain).reset_index(drop=True),cells.drop(columns=rain).reset_index(drop=True))
        xs[name]=cells[rain].to_numpy()
        zz,_=M.standardise_cells(cells,M.EXTRA)
        ts=[]
        for r,(k,g) in zip(taxa,zz.groupby('accepted_key',sort=True),strict=True):
            assert str(k)==r['taxon']
            x=r['x'].copy();x[:,0]=g['_z0'].to_numpy()
            ts.append(dict(r,x=x))
        print('refitting',name,flush=True)
        results.append(fit(name,ts,draws,lab))
    q=pd.concat(results,ignore_index=True)
    assert len(q)==75 and q.focal.sum()==15 and q.p.notna().all()
    q['holm15']=q.groupby('window').p.transform(lambda a:multipletests(a,method='holm')[1])
    q['holm75']=multipletests(q.p,method='holm')[1]
    q.loc[q.focal,'holm_focal15']=multipletests(q.loc[q.focal,'p'],method='holm')[1]
    q.to_csv(out/'all.csv',index=False)
    s=q[q.focal][['window','axis','trait','beta','lo','hi','p','holm15','holm_focal15','holm75']]
    s.to_csv(out/'focal.csv',index=False)
    print('FINAL',s.to_string(index=False),flush=True)
    Path(os.environ['GITHUB_STEP_SUMMARY']).write_text('### Fixed R2 seasonal rain comparison\n153,527 observations, 7,112 cells, 24 fixed annual draws. Annual rain label denotes the window in column one.\n\n'+s.to_markdown(index=False,floatfmt='.5g'))
    pd.DataFrame(xs).corr().to_csv(out/'cell_correlations.csv')
    (out/'coverage.json').write_text(json.dumps(dict(n=len(d),cells=len(c),dates=len(date),draws=len(draws),taxa=len(taxa),represented=56,
        no_month_above_threshold=int((t.max(1)<5).sum()),annual_vs_sum_r=float(np.corrcoef(d[rain],p.sum(1))[0,1])),indent=2))

if __name__=='__main__':main()
