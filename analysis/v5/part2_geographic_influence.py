"""Pacific Northwest regional mean shifts under alternative climate weights."""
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

def analyze(x,y,d,c,r,b,a,reps=99):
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
    keep=north&np.isin(r,['BRC','WAS','ORE'])
    f=a.loc[keep].copy()
    lat=f.latitude.to_numpy(float)
    lon=f.longitude.to_numpy(float)
    dt=pd.to_datetime(f.observed_on,errors='coerce',format='mixed')
    def cell(k):return np.floor(lat/k)*10000+np.floor(lon/k)
    fields=dict(C=y[keep],DOY=dt.dt.dayofyear.to_numpy(float),year=dt.dt.year.to_numpy(float),
                JJA_photo=dt.dt.month.isin([6,7,8]).to_numpy(float),west122=(lon< -122).astype(float),
                annual_rad=f.chelsa_rsds_mean.to_numpy(float),BIO4=f.chelsa_bio04.to_numpy(float),
                annual_rain=f.chelsa_bio12.to_numpy(float))
    strata=dict(month=dt.dt.month.fillna(0).to_numpy(int),year=dt.dt.year.fillna(0).to_numpy(int),
                fortnight=dt.dt.dayofyear.fillna(0).to_numpy(int)//14,
                west122=fields['west122'],cell1=cell(1),cell025=cell(.25),cell01=cell(.1))
    def bins(k,v):
        fields[k]=v
        strata[k]=np.searchsorted(np.unique(np.nanquantile(v,np.arange(1,10)/10)),v)
        strata[k][~np.isfinite(v)]=-1
    bins('annual_rad',fields['annual_rad'])
    for key,v in world(lat,lon,out).items():bins(key,v)
    if 'JJA_rain' in fields and 'elevation' in fields:
        strata['rain_elev']=strata['JJA_rain']*100+strata['elevation']
    if 'JJA_rain' in fields and 'JJA_rad' in fields:
        strata['rain_rad']=strata['JJA_rain']*100+strata['JJA_rad']
    specs={}
    for k in ['WAS','ORE','BRC']:
        m=r[keep]==k
        specs[k]=(m,{n:np.unique(v[m],return_inverse=True)[1] for n,v in strata.items()})
    def evaluate(mult,details=False):
        w0,err=F(mult)
        w1,err2=E(mult)
        results={}
        for k,(m,groups) in specs.items():
            p=w0[keep][m];q=w1[keep][m]
            p=p/p.sum();q=q/q.sum()
            colour=y[keep][m]
            diff=(q-p)@colour
            vals={'C':diff}
            for name,v in fields.items():
                u=v[m]
                good=np.isfinite(u)
                if good.sum()<20:continue
                h=p[good]/p[good].sum();j=q[good]/q[good].sum()
                vals[name]=(j-h)@u[good]
                if details:
                    rows.append([k,name,len(p),good.sum(),p[good].sum(),q[good].sum(),h@u[good],j@u[good],h@colour[good],j@colour[good]])
            for name,i in groups.items():
                g,h=[np.bincount(i,weights=v) for v in (p,q)]
                A,B=[np.bincount(i,weights=v*colour)/u for v,u in [(p,g),(q,h)]]
                between=(h-g)@((A+B)/2)
                within=((g+h)/2)@(B-A)
                assert abs(between+within-diff)<1e-7
                vals['between_'+name]=between
                vals['within_'+name]=within
                if details:
                    overlaps.append([k,name,len(g),np.minimum(g,h).sum(),1/(g@g),1/(h@h),g.max(),h.max()])
            if details:
                for label,v in [('global',p),('Europe',q)]:
                    top=np.argsort(-v)
                    ess.append([k,label,1/(v@v),v.max(),v[top[:10]].sum(),np.median(colour),colour[np.argsort(colour)[np.searchsorted(np.cumsum(v[np.argsort(colour)]),.5)]]])
            def cap(v):
                a=np.minimum(v,np.quantile(v,.99))
                return a/a.sum()
            vals['cap99']=(cap(q)-cap(p))@colour
            vals['trim_colour']=(q-p)@np.clip(colour,*np.quantile(colour,[.05,.95]))
            for name in ['cell1','cell025']:
                i=groups[name]
                G,H=[np.bincount(i,weights=v) for v in (p,q)]
                vals['delete_'+name+'_min']=np.min((q@colour-np.bincount(i,weights=q*colour))/(1-H)-(p@colour-np.bincount(i,weights=p*colour))/(1-G))
            results[k]=vals
        return results
    rows=[];overlaps=[];ess=[]
    base=evaluate(np.ones(len(d)),True)
    pd.DataFrame(rows,columns='region field n valid mass_G mass_E G E C_G C_E'.split()).to_csv(out/'means.csv',index=False)
    pd.DataFrame(overlaps,columns='region group n overlap ess_G ess_E max_G max_E'.split()).to_csv(out/'overlap.csv',index=False)
    pd.DataFrame(ess,columns='region weight ess top1 top10 median weighted_median'.split()).to_csv(out/'support.csv',index=False)
    rng=np.random.default_rng(20261218)
    draws=[]
    for _ in range(reps):
        try:draws.append(evaluate(rng.exponential(size=block.max()+1)[block]))
        except (ValueError,ConvergenceWarning,np.linalg.LinAlgError):continue
    assert len(draws)>=.95*reps
    summary=[]
    for k,vals in base.items():
        for n,v in vals.items():
            lo,hi=np.quantile([s[k][n] for s in draws],[.025,.975])
            summary.append([k,n,v,lo,hi,len(draws)])
    pd.DataFrame(summary,columns='region field estimate lo hi reps'.split()).to_csv(out/'contrasts.csv',index=False)

def world(lat,lon,out):
    import requests,zipfile,hashlib,rasterio,tempfile
    from rasterio.windows import Window
    results={};receipts=[]
    for kind,label in [('elev','elevation'),('prec','JJA_rain'),('srad','JJA_rad'),('tavg','JJA_temp')]:
        for res in ['2.5m','5m']:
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
    axes=sorted(U.A.AXES,key=lambda k:k!='chelsa_bio04')
    assert axes[0]=='chelsa_bio04'
    analyze(a[axes].to_numpy(float),a.corolla_lab_chroma_median.to_numpy(float),a.range_state.eq('introduced').to_numpy(int),a.tdwg1.to_numpy(int),a.tdwg_level3_code.to_numpy(str),np.floor(a.latitude.to_numpy(float))*10000+np.floor(a.longitude.to_numpy(float)),a)
if __name__=='__main__':main()
