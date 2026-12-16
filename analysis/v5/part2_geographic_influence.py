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
    g=keep[keep.area!='Other'].copy().reset_index(drop=True)
    g['interior']=(g.area=='Interior').astype(int)
    for q in (70,90):g['q'+str(q)]=100*(g.C>=np.quantile(native,q/100)).astype(float)
    fields+=['year','q70','q90']
    rows=[];info=[];regions=[]
    rng=np.random.default_rng(20261221)
    def compare(t,name,idx,grid=1,mode='minimum'):
        print("Scenario",name,flush=True)
        arm=t.interior.to_numpy(int)
        ids=np.unique(idx,return_inverse=True)[1]
        j=ids*2+arm
        cnt=np.bincount(j,minlength=ids.max()*2+2).reshape(-1,2)
        both=cnt.min(axis=1)>0
        use=both[ids]
        selected=cnt[both].sum(axis=0)
        if min(selected)<20:return
        X=t[fields].to_numpy(float)[use]
        block=np.unique(t['b'+str(grid)].to_numpy()[use],return_inverse=True)[1]
        jj=np.cumsum(both)[ids[use]]*2-2+arm[use]
        nn=int(both.sum())
        def weight(w):
            count=np.bincount(jj,weights=w,minlength=nn*2).reshape(nn,2)
            if mode=='minimum':
                z=np.min(count/np.bincount(arm),axis=1)
            elif mode=='harmonic':
                z=np.prod(count,axis=1)/count.sum(axis=1)
            else:z=np.ones(nn)
            return w*(z/z.sum())[jj//2]/count.ravel()[jj]
        w=weight(np.ones(len(X)))
        u=arm[use]
        assert np.allclose(np.bincount(jj,weights=w).reshape(-1,2)[:,0],np.bincount(jj,weights=w).reshape(-1,2)[:,1])
        vals=[]
        for i,key in enumerate(['PNW','Interior']):
            m=u==i
            assert abs(w[m].sum()-1)<1e-8
            mass=np.bincount(block[m],weights=w[m])
            vals.append(w[m]@X[m])
            info.append([name,key,nn,int(m.sum()),int((mass>0).sum()),1/(w[m]@w[m]),1/(mass@mass),mass.max(),w[m].max(),np.min(cnt/np.bincount(arm),axis=1).sum()])
            for reg in np.unique(t.region.to_numpy()[use][m]):
                mask=t.region.to_numpy()[use]==reg
                regions.append([name,reg,int(mask.sum()),w[mask].sum()])
        draws=np.array([(weight(rng.exponential(size=block.max()+1)[block])*(2*u-1))@X for _ in range(reps)])
        for k,v in enumerate(fields):
            lo,hi=np.quantile(draws[:,k],[.025,.975])
            rows.append([name,v,vals[0][k],vals[1][k],vals[1][k]-vals[0][k],lo,hi,reps])
    def bins(t,temp=1,rain=25,off=0,month=True):
        cols=[np.floor(t.JJA_temp/temp+off),np.floor(t.JJA_rain/rain+off)]
        if month:cols.append(t.month)
        return pd.MultiIndex.from_arrays(cols).factorize()[0]
    compare(g,'raw',np.zeros(len(g)))
    compare(g,'month',g.month)
    for temp,rain in [(1,25),(2,50),(.5,12.5)]:
        for off in (0,.5):
            for month in [True,False]:
                name=f'bin{temp}_{rain}_{off}_'+('m' if month else 'all')
                compare(g,name,bins(g,temp,rain,off,month))
    for grid in [2,5]:compare(g,'block'+str(grid),bins(g),grid)
    compare(g,'harmonic',bins(g),mode='harmonic')
    compare(g,'equal_bins',bins(g),mode='equal')
    for reg in west+inland+['both']:
        h=g[~g.region.isin([reg] if reg!='both' else ['WAS','ONT'])]
        compare(h,'omit_'+reg,bins(h))
    # Maximum cardinality and, subject to it, minimum climate distance.
    from scipy.spatial import cKDTree
    from scipy.optimize import linear_sum_assignment
    for temp,rain in [(.5,12.5),(1,25),(2,50)]:
        A=[];B=[]
        for mo,t in g.groupby('month'):
            a=t[t.interior==0];b=t[t.interior==1]
            if a.empty or b.empty:continue
            x=a[['JJA_temp','JJA_rain']].to_numpy()/[temp,rain]
            y=b[['JJA_temp','JJA_rain']].to_numpy()/[temp,rain]
            dist=cKDTree(x).sparse_distance_matrix(cKDTree(y),1,p=np.inf,output_type='coo_matrix')
            left,ir=np.unique(dist.row,return_inverse=True)
            right,jr=np.unique(dist.col,return_inverse=True)
            if not len(left):continue
            n=len(left)
            G=np.full((n,len(right)+n),np.inf)
            G[np.arange(n),len(right)+np.arange(n)]=2*n+5
            G[ir,jr]=np.sum((x[dist.row]-y[dist.col])**2,axis=1)
            i,j=linear_sum_assignment(G)
            ok=j<len(right)
            A.extend(a.index[left[i[ok]]]);B.extend(b.index[right[j[ok]]])
        if len(A)<20:continue
        assert len(set(A+B))==2*len(A)
        assert np.all(g.loc[A,'month'].to_numpy()==g.loc[B,'month'].to_numpy())
        for key,delta in [('JJA_temp',temp),('JJA_rain',rain)]:
            assert np.max(abs(g.loc[A,key].to_numpy()-g.loc[B,key].to_numpy()))<delta+1e-6
        compare(g.loc[A+B],'pair'+str(temp),np.tile(np.arange(len(A)),2),mode='harmonic')
    pd.DataFrame(rows,columns='method field west inland diff lo hi reps'.split()).to_csv(out/'contrasts.csv',index=False)
    pd.DataFrame(info,columns='method area bins n blocks ess block_ess max_block max_record overlap'.split()).to_csv(out/'support.csv',index=False)
    pd.DataFrame(regions,columns='method region n weight'.split()).to_csv(out/'composition.csv',index=False)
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
