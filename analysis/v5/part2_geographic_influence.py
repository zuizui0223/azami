"""Direct tests of high corolla chroma across local summer climates."""
import pandas as pd
import numpy as np
from pathlib import Path

def analyze(a,out,reps=999):
    out.mkdir(exist_ok=True)
    y='corolla_lab_chroma_median'
    native=a.loc[a.native_primary,y].to_numpy(float)
    assert len(native)==37104
    cutoff=np.quantile(native,.8)
    f=a.loc[a.range_state.eq('introduced')&a.tdwg1.eq(7)].copy().reset_index(drop=True)
    assert len(f)==42922
    lat=f.latitude.to_numpy(float);lon=f.longitude.to_numpy(float)
    for k,v in world(lat,lon,out).items():f[k]=v
    dt=pd.to_datetime(f.observed_on,format='mixed',errors='coerce')
    f['month']=dt.dt.month;f['year']=dt.dt.year
    for grid in [1,2,5]:f['b'+str(grid)]=np.floor(lat/grid)*10000+np.floor(lon/grid)
    f['region']=f.tdwg_level3_code
    f['high']=100*(f[y]>=cutoff).astype(float)
    f['C']=f[y]
    west=['WAS','ORE','BRC'];inland=['MAN','ONT','MIN','WIS']
    f['area']=np.select([f.region.isin(west),f.region.isin(inland)],['PNW','Interior'],'Other')
    f['allNA']='NA'
    fields=['C','high','JJA_temp','JJA_rain','JJA_rad','elevation','chelsa_bio04']
    keep=f.dropna(subset=fields+['month','year']).copy()
    for v in ['JJA_temp','JJA_rain']:
        keep[v+'_median']=keep.groupby('region')[v].transform('median')
    cold=keep.JJA_temp<keep.JJA_temp_median
    wet=keep.JJA_rain>keep.JJA_rain_median
    hot=keep.JJA_temp>keep.JJA_temp_median
    dry=keep.JJA_rain<keep.JJA_rain_median
    keep['band']=np.select([cold&wet,hot&dry,cold&dry,hot&wet],['CW','HD','CD','HW'],'tie')
    keep['year5']=(keep.year//5)*5
    results=[];stats=[]
    rng=np.random.default_rng(20261219)
    for name in west+inland+['PNW','Interior','Other','NA']:
        def get(df):
            col='allNA' if name=='NA' else 'area' if name in ('PNW','Interior','Other') else 'region'
            return df.loc[df[col]==name]
        g=get(keep)
        for band in ['all','CW','HD','CD','HW','tie']:
            t=g if band=='all' else g[g.band==band]
            if len(t)<20:continue
            stats.append(dict(area=name,band=band,n=len(t),available=len(get(f)),native80=cutoff,blocks=t.b1.nunique(),
                         **t[fields].mean().to_dict(),medC=t.C.median(),tmed=t.JJA_temp_median.mean(),pmed=t.JJA_rain_median.mean()))
        def compare(t,group,cols,grid=1,equal=False):
            # Each stratum contributes proportional to n0*n1/(n0+n1).
            ids=pd.MultiIndex.from_frame(t[cols]).factorize()[0]
            j=t.flag.to_numpy(int)
            cluster=np.unique(t['b'+str(grid)].to_numpy(),return_inverse=True)[1]
            n=ids.max()+1
            x=ids*2+j
            cnt=np.bincount(x,minlength=2*n).reshape(n,2)
            usable=(cnt.min(axis=1)>0)
            both=usable[ids]
            if both.sum()<40 or min(np.bincount(j[both],minlength=2))<15:return
            arms=j[both];cl=cluster[both];x=x[both]
            Y=t[['C','high']].to_numpy()[both]
            nb=np.unique(cl).size
            if nb<3:return
            def est(w):
                size=np.bincount(x,weights=w,minlength=2*n).reshape(n,2)[usable]
                h=np.ones(len(size)) if equal else size[:,0]*size[:,1]/size.sum(axis=1)
                h/=h.sum()
                def calc(v):
                    sums=np.bincount(x,weights=w*v,minlength=2*n).reshape(n,2)[usable]
                    return h@(sums/size)
                return np.concatenate([calc(v) for v in Y.T])
            z=est(np.ones(len(x)))
            vals=[]
            for _ in range(reps):
                v=est(rng.exponential(size=cl.max()+1)[cl])
                vals.append(v[1::2]-v[::2])
            for k,key in enumerate(['C','high']):
                lo,hi=np.quantile(np.array(vals)[:,k],[.025,.975])
                results.append(dict(area=name,model=group,response=key,ref=z[2*k],target=z[2*k+1],diff=z[2*k+1]-z[2*k],lo=lo,hi=hi,
                       n0=(arms==0).sum(),n1=arms.sum(),blocks=nb,strata=usable.sum(),grid=grid,reps=reps))
        for axis,target,ref in [('CW_HD',['CW'],['HD']),('CW_other',['CW'],['HD','CD','HW']),('cool',['CW','CD'],['HD','HW']),('wet',['CW','HW'],['HD','CD'])]:
            t=g[g.band.isin(target+ref)].copy()
            if not len(t):continue
            t['flag']=t.band.isin(target)
            compare(t,axis+'_state',['region'])
            compare(t,axis+'_month',['region','month'])
            if axis=='CW_HD':
                compare(t,axis+'_date',['region','month','year'])
                compare(t,axis+'_local',['region','month','b1'])
                compare(t,axis+'_coarse',['region','month'],grid=5)
                compare(t,axis+'_equal',['region','month'],equal=True)
        if name in ['PNW','Interior','Other','NA','WAS','ORE','BRC']:
            # Continuous climate contrasts within 1 degree cell and month.
            for level,cols in [('state',['region','month']),('local',['region','month','b1'])]:
                feats=['JJA_temp','JJA_rain','JJA_rad','elevation']
                X=g[feats+['C','high']].to_numpy(float)
                X[:,:4]/=np.array([1,50,1000,100])
                idx=pd.MultiIndex.from_frame(g[cols]).factorize()[0]
                X-=pd.DataFrame(X).groupby(idx).transform('mean').to_numpy()
                b=np.unique(g.b1,return_inverse=True)[1]
                # Local FE is fixed within bootstrap blocks. For state/month use a cluster sandwich.
                for spec,ix in [('summer',[0,1]),('full',[0,1,2,3])]:
                    Z=X[:,ix];Y=X[:,4:]
                    inv=np.linalg.pinv(Z.T@Z);beta=inv@Z.T@Y
                    res=Y-Z@beta
                    for col,key in enumerate(['C','high']):
                        scores=np.column_stack([np.bincount(b,weights=z*res[:,col]) for z in Z.T])
                        se=np.sqrt(np.maximum(np.diag(inv@scores.T@scores@inv),0))
                        for h,i in enumerate(ix):
                            v=beta[h,col]
                            results.append(dict(area=name,model=spec+'_'+level+'_'+feats[i],response=key,diff=v,lo=v-1.96*se[h],hi=v+1.96*se[h],blocks=len(scores),strata=idx.max()+1,grid=1,reps=0))
    pd.DataFrame(stats).to_csv(out/'summaries.csv',index=False)
    pd.DataFrame(results).to_csv(out/'effects.csv',index=False)
def world(lat,lon,out):
    import requests,zipfile,hashlib,rasterio,tempfile
    from rasterio.windows import Window
    results={};receipts=[]
    for kind,label in [('elev','elevation'),('prec','JJA_rain'),('srad','JJA_rad'),('tavg','JJA_temp')]:
        for res in ['2.5m','2.5m']:
            url=f'https://geodata.ucdavis.edu/climate/worldclim/2_1/base/wc2.1_{res}_{kind}.zip'
            try:
                with tempfile.TemporaryDirectory() as tmp:
                    dest=Path(tmp)/'data.zip'
                    digest=hashlib.sha256()
                    with requests.get(url,stream=True,timeout=(15,60)) as response,dest.open('wb') as h:
                        response.raise_for_status()
                        for chunk in response.iter_content(1<<20):
                            h.write(chunk);digest.update(chunk)
                    with zipfile.ZipFile(dest) as arc:
                        names=[n for n in arc.namelist() if n.endswith('.tif') and (kind=='elev' or n.endswith(('_06.tif','_07.tif','_08.tif')))]
                        assert len(names)==(1 if kind=='elev' else 3)
                        data=[]
                        for name in names:
                            path=Path(tmp)/'a.tif'
                            with path.open('wb') as wh:wh.write(arc.read(name))
                            with rasterio.open(path) as ds:
                                assert ds.crs.to_epsg()==4326 and ds.width==(8640 if res=='2.5m' else 4320)
                                i,j=map(np.asarray,rasterio.transform.rowcol(ds.transform,lon,lat))
                                arr=ds.read(1,window=Window(j.min(),i.min(),np.ptp(j)+1,np.ptp(i)+1),masked=True).astype(float).filled(np.nan)
                                data.append(arr[i-i.min(),j-j.min()]*ds.scales[0]+ds.offsets[0])
                    v=np.sum(data,axis=0) if kind=='prec' else np.mean(data,axis=0)
                    assert np.isfinite(v).sum()>len(v)*.7
                    receipts.append([label,url,digest.hexdigest(),np.isfinite(v).sum(),'ok'])
                    results[label]=v
                    break
            except Exception as exc:
                receipts.append([label,url,'',0,type(exc).__name__])
    pd.DataFrame(receipts,columns='field url sha256 n status'.split()).to_csv(out/'sources.csv',index=False)
    return results
def main():
    from .part2_vulgare_overlap import restore,U,P,SimpleNamespace
    root=Path('work/submission/private')
    f=restore(SimpleNamespace(original=root/'original.zip.enc',measurements=root/'measurements.zip.enc',authority=root/'authority.zip'))
    a=f.loc[f.taxon_name.eq('Cirsium vulgare')].copy()
    assert len(a)==89810
    analyze(a,Path('attribution'))
if __name__=='__main__':main()
