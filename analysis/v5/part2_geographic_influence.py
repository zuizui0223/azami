"""Direct tests of high corolla chroma across local summer climates."""
import pandas as pd
import numpy as np
from pathlib import Path

def analyze(a,out,reps=1999):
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
    g=keep.loc[keep.area!='Other'].copy()
    resp=['C','high','q70','q90','JJA_temp','JJA_rain']
    for q in (70,90):
        g['q'+str(q)]=100*(g.C>=np.quantile(native,q/100)).astype(float)
    # Shared coverage of absolute temperature and precipitation, without fitting colours.
    cover=[]
    for t,p in [(1,25),(2,50)]:
        for shift in [0,.5]:
            for bymonth in [False,True]:
                bins=[np.floor(g.JJA_temp/t+shift),np.floor(g.JJA_rain/p+shift)]
                if bymonth:bins.append(g.month)
                counts=g.groupby(bins+['area']).size().unstack(fill_value=0)
                both=counts.min(axis=1)>0
                share=counts/counts.sum()
                cover.append(dict(temp_width=t,rain_width=p,offset=shift,month=bymonth,overlap=share.min(axis=1).sum(),shared_bins=both.sum(),west=share.PNW[both].sum(),interior=share.Interior[both].sum()))
    pd.DataFrame(cover).to_csv(out/'coverage.csv',index=False)
    rows=[];support=[]
    for grid in [1,2,5]:
        rng=np.random.default_rng(20261220+grid)
        block='b'+str(grid)
        keys,idx=np.unique(g[block],return_inverse=True)
        mult=np.vstack([np.ones(len(keys)),rng.exponential(size=(reps,len(keys)))])
        g['block_index']=idx
        panels={'month':['region','month']}
        if grid==1:
            panels.update(date=['region','month','year'],local=['region','month','b1'],region=['region'])
        for spec,cols in panels.items():
            data={}
            for reg in west+inland:
                t=g.loc[g.region.eq(reg)&g.band.isin(['CW','HD'])].copy()
                if not len(t):continue
                ids=pd.MultiIndex.from_frame(t[cols]).factorize()[0]
                h=t.band.eq('CW').to_numpy(int)
                n=ids.max()+1
                j=ids*2+h
                use=np.bincount(j,minlength=2*n).reshape(-1,2).min(axis=1)>0
                take=use[ids]
                if not take.any():continue
                Y=t[resp].to_numpy(float)[take]
                b=t.block_index.to_numpy(int)[take]
                j=j[take]
                def run(w):
                    cnt=np.bincount(j,weights=w,minlength=2*n).reshape(n,2)[use]
                    weight=cnt[:,0]*cnt[:,1]/cnt.sum(axis=1)
                    means=np.stack([np.bincount(j,weights=w*v,minlength=2*n).reshape(n,2)[use]/cnt for v in Y.T])
                    return np.r_[weight.sum(),(means[:,:,1]-means[:,:,0])@weight]
                z=np.stack([run(m[b]) for m in mult])
                data[reg]=(z,h[take],set(b))
            def combine(regs,equal):
                selected=[data[k] for k in regs if k in data]
                if not selected:return None
                vals=np.stack([v[0] for v in selected])
                s=vals.sum(axis=0)
                est=np.mean(vals[:,:,1:]/vals[:,:,:1],axis=0) if equal else s[:,1:]/s[:,:1]
                target=np.concatenate([v[1] for v in selected])
                return est,int(sum(target)),len(target)-int(sum(target)),len(set.union(*[v[2] for v in selected])),len(selected)
            cases=[('all',[],False)]
            if grid==1 and spec in ('month','local'):
                cases+=[('equal_regions',[],True)]+[('omit_'+k,[k],False) for k in west+inland if k in data]+[('omit_WAS_ONT',['WAS','ONT'],False)]
            for case,omit,equal in cases:
                A=combine([k for k in west if k not in omit],equal)
                B=combine([k for k in inland if k not in omit],equal)
                if A is None or B is None:continue
                if min(A[1],A[2],B[1],B[2])<15:continue
                support.append([spec,grid,case,*A[1:],*B[1:]])
                for side,D in [('PNW',A[0]),('Interior',B[0]),('interaction',A[0]-B[0])]:
                    for k,key in enumerate(resp):
                        lo,hi=np.quantile(D[1:,k],[.025,.975])
                        rows.append([spec,grid,case,side,key,D[0,k],lo,hi,reps])
    pd.DataFrame(rows,columns='adjust grid case area outcome estimate lo hi reps'.split()).to_csv(out/'interactions.csv',index=False)
    pd.DataFrame(support,columns='adjust grid case westCW westHD westBlocks westRegions inlandCW inlandHD inlandBlocks inlandRegions'.split()).to_csv(out/'support.csv',index=False)
    # The same absolute-unit summer slopes on both sides; joint covariance by shared 1-degree blocks.
    regrows=[]
    for spec,cols in [('state',['region','month']),('local',['region','month','b1'])]:
        for model,feat in [('summer',['JJA_temp','JJA_rain']),('full',['JJA_temp','JJA_rain','JJA_rad','elevation'])]:
            for omitted in [[],['WAS'],['ONT'],['WAS','ONT']]:
                t=g.loc[~g.region.isin(omitted)].copy()
                mat=t[feat+['C','high']].astype(float)
                z=(mat-mat.groupby([t[k] for k in cols]).transform('mean')).to_numpy()
                X=z[:,:len(feat)]/np.array([1,50,1000,100])[:len(feat)]
                y=z[:,-2:]
                J=t.area.eq('PNW').to_numpy()[:,None]
                X=np.column_stack([X,X*J])
                inv=np.linalg.pinv(X.T@X)
                beta=inv@X.T@y
                b=np.unique(t.b1,return_inverse=True)[1]
                for col,key in enumerate(['C','high']):
                    e=(y-X@beta)[:,col]
                    scores=np.column_stack([np.bincount(b,weights=v*e) for v in X.T])
                    se=np.sqrt(np.maximum(np.diag(inv@scores.T@scores@inv),0))
                    for j,k in enumerate(feat):
                        i=j+len(feat)
                        delta=beta[i,col]
                        regrows.append([spec,model,'_'.join(omitted) or 'none',key,k,beta[j,col]+delta,beta[j,col],delta,delta-1.96*se[i],delta+1.96*se[i]])
    pd.DataFrame(regrows,columns='adjust model omit outcome variable west inland diff lo hi'.split()).to_csv(out/'continuous.csv',index=False)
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
