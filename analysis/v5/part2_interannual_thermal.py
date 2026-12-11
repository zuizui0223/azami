"""Fixed CRU TS actual interannual weather contrast; aggregate-only outputs."""
import hashlib
import gzip
import json
import shutil
import sys
from pathlib import Path
import numpy as np
import pandas as pd

ROOT=Path("work/submission")
TEMP=ROOT/"temp/cru_ts_4_10"
OUT=ROOT/"part2_interannual_thermal"
URL="https://crudata.uea.ac.uk/cru/data/hrg/cru_ts_4.10/cruts.2604091129.v4.10"
PERIODS=((1991,2000),(2001,2010),(2011,2020),(2021,2025))
VARS=("tmp","pre","cld")
SCALE=np.array([1.,100.,10.])
TERMS=["temp_anomaly_C","prec_anomaly_100mm","cloud_anomaly_10pp"]
TRAITS=["chroma","angle","outline"]
ENDPOINTS=[f"{kind}_{tr}" for kind in ("mean","low","high") for tr in TRAITS]
KEY=["species","comparison","scale","region","continent","weight"]
NMONTH=35*12
TOL=1e-9

def sha(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda:f.read(8*1024*1024),b""):h.update(b)
    return h.hexdigest()

def source_file(var,a,b):
    name=f"cru_ts4.10.{a}.{b}.{var}.dat.nc"
    return f"{URL}/{var}/{name}.gz",TEMP/name

def inspect_source(path,var,a,b):
    from netCDF4 import Dataset,num2date
    with Dataset(path) as ds:
        assert {"time","lat","lon","stn",var}<=set(ds.variables)
        lat=np.asarray(ds["lat"][:]);lon=np.asarray(ds["lon"][:])
        np.testing.assert_allclose(lat,np.arange(-89.75,90,.5),atol=1e-6,rtol=0)
        np.testing.assert_allclose(lon,np.arange(-179.75,180,.5),atol=1e-6,rtol=0)
        tv=ds["time"]
        dates=num2date(tv[:],tv.units,calendar=getattr(tv,"calendar","standard"))
        expected=[(y,m) for y in range(a,b+1) for m in range(1,13)]
        assert [(d.year,d.month) for d in dates]==expected
        q=ds[var];st=ds["stn"]
        assert q.dimensions==st.dimensions==("time","lat","lon")
        assert q.shape==st.shape==(len(expected),360,720)
        units=str(q.units).lower().strip()
        if var=="tmp":
            assert units in {"degrees celsius","degree celsius","degc","degrees_celsius","degree_celsius","celsius","degrees c","degree c","c","°c","deg c"},units
        if var=="pre":assert "mm" in units,units
        if var=="cld":assert "%" in units or "percent" in units,units
        return dict(variable=var,first_year=a,last_year=b,units=str(q.units),
                    dimensions=list(q.dimensions),shape=list(q.shape),time_units=str(tv.units),
                    calendar=str(getattr(tv,"calendar","standard")),station_variable="stn",
                    title=str(getattr(ds,"title","")),source=str(getattr(ds,"source","")))

def prepare_public():
    import requests
    TEMP.mkdir(parents=True,exist_ok=True);receipts=[]
    for var in VARS:
        for a,b in PERIODS:
            url,path=source_file(var,a,b);gz=path.with_suffix(".nc.gz")
            if not gz.exists():
                partial=gz.with_suffix(".gz.part")
                partial.unlink(missing_ok=True)
                with requests.get(url,stream=True,timeout=(30,150),
                                  headers={"User-Agent":"azami-interannual-thermal/20261211"}) as r:
                    r.raise_for_status()
                    n=0
                    with partial.open("wb") as f:
                        for data in r.iter_content(chunk_size=1024*1024):
                            if not data:continue
                            n+=len(data)
                            if n>300_000_000:raise ValueError("CRU_ARCHIVE_SIZE_GATE")
                            f.write(data)
                    assert n>1_000_000
                    if r.headers.get("Content-Length") and not r.headers.get("Content-Encoding"):
                        assert n==int(r.headers["Content-Length"])
                partial.replace(gz)
            if not path.exists():
                partial=path.with_suffix(".nc.part")
                with gzip.open(gz,"rb") as f, partial.open("wb") as g:
                    shutil.copyfileobj(f,g,8*1024*1024)
                partial.replace(path)
            rec=inspect_source(path,var,a,b)
            rec.update(url=url,compressed_sha256=sha(gz),netcdf_sha256=sha(path),
                       compressed_bytes=gz.stat().st_size,netcdf_bytes=path.stat().st_size)
            receipts.append(rec)
            print("PUBLIC SOURCE OK",var,a,b,rec["compressed_sha256"],flush=True)
    assert len(receipts)==12
    (TEMP/"source_receipt.json").write_text(json.dumps(receipts,indent=2,allow_nan=False)+"\n")
    return receipts

def pix_index(lat,lon):
    lat=np.asarray(lat,float);lon=np.asarray(lon,float)
    assert np.isfinite(lat).all() and np.isfinite(lon).all()
    assert np.all(abs(lat)<=90) and np.all(abs(lon)<=180)
    row=np.minimum(np.floor((lat+90)*2).astype(int),359)
    col=np.floor(((lon+180)%360)*2).astype(int)
    assert np.all((row>=0)&(row<360)&(col>=0)&(col<720))
    return row*720+col

def sampled_anomalies(pixels,receipts):
    from netCDF4 import Dataset
    assert len(np.unique(pixels))==len(pixels)
    rows=pixels//720;cols=pixels%720
    x=np.full((NMONTH,len(pixels),3),np.nan,dtype=np.float32)
    station=np.zeros((NMONTH,len(pixels),3),bool)
    for j,var in enumerate(VARS):
        for a,b in PERIODS:
            url,path=source_file(var,a,b)
            rec=next(r for r in receipts if r["variable"]==var and r["first_year"]==a)
            assert sha(path)==rec["netcdf_sha256"]
            with Dataset(path) as ds:
                v=ds[var];s=ds["stn"];off=(a-1991)*12
                for k in range(v.shape[0]):
                    values=np.ma.asarray(v[k,:,:],dtype=float).filled(np.nan)[rows,cols]
                    st=np.ma.asarray(s[k,:,:],dtype=float).filled(0)[rows,cols]
                    ok=np.isfinite(values)&(st>0)
                    assert np.all(st[ok]<=8),("station_count",var,a)
                    if var=="tmp":assert np.all((values[ok]>=-100)&(values[ok]<=70))
                    if var=="pre":assert np.all(values[ok]>=0)
                    if var=="cld":assert np.all((values[ok]>=0)&(values[ok]<=100))
                    x[off+k,:,j]=np.where(ok,values,np.nan)
                    station[off+k,:,j]=ok
            print("SAMPLED PUBLIC MONTHS",var,a,b,"pixels",len(pixels),flush=True)
    assert np.array_equal(np.isfinite(x),station)
    z,count=anomaly(x)
    diagnostics=[]
    for j,var in enumerate(VARS):
        diagnostics.append(dict(variable=var,pixels=len(pixels),months=NMONTH,
            station_supported_pixel_months=int(station[:,:,j].sum()),
            baseline_eligible_pixel_calendar_months=int((count[:,:,j]>=20).sum()),
            anomaly_finite_pixel_months=int(np.isfinite(z[:,:,j]).sum())))
    return z,diagnostics

def anomaly(x):
    assert x.shape[0]>=360
    base=x[:360].reshape(30,12,*x.shape[1:])
    count=np.isfinite(base).sum(0)
    mean=np.divide(np.nansum(base,axis=0,dtype=float),count,
                   out=np.full(count.shape,np.nan),where=count>=20)
    return (x-mean[np.arange(len(x))%12]).astype(np.float32),count

def window(z,month_id,px,lead=0):
    # Exclude entire photo month, including for photos on its final day.
    idx=month_id[:,None]+lead+np.array([-3,-2,-1])
    ok=np.all((idx>=0)&(idx<len(z)),axis=1)
    v=z[np.clip(idx,0,len(z)-1),px[:,None],:].astype(float)
    a=v.mean(1)/SCALE
    a[~ok]=np.nan
    return a

def indices(a):
    return np.unique(a,return_inverse=True)[1].reshape(-1)

def multiyear(pixel,month,year):
    g=pixel*12+month
    pairs=np.unique(np.column_stack((g,year)),axis=0)
    v,c=np.unique(pairs[:,0],return_counts=True)
    return np.isin(g,v[c>=2])

def cluster(s,g):
    g=indices(g)
    return np.array([np.sum(np.bincount(g,weights=s[:,j])**2) for j in range(s.shape[1])])

def twoway(s,g,u):
    # Uncorrected two-way conditional sandwich, same convention as PR261.
    v1=cluster(s,g);v2=cluster(s,u)
    ij=np.unique(np.column_stack((g,u)),axis=0,return_inverse=True)[1].reshape(-1)
    vi=cluster(s,ij)
    v=v1+v2-vi
    return np.sqrt(np.where(v>=0,v,np.nan)),v

def fit_one(x,y,pixel,month,year,user,block,w,observer):
    from analysis.v5 import part2_life_stage_thermal_sparse as S
    g=[indices(pixel*12+month),indices(year*12+month)]
    if observer:g.append(indices(user))
    # Redundant intercept levels merely route to the same sparse solver; unchanged projection.
    while len(g)<4:g.append(np.zeros(len(w),int))
    before=len(S.DIAG)
    z,it,err=S.sparse_projection(np.column_stack((x,y)),g,w)
    assert len(S.DIAG)==before+1
    d=dict(S.DIAG[-1])
    if z is None:return None,dict(**d,fit_status="projection_failed")
    p=x.shape[1];a=z[:,:p];b=z[:,p:]
    cross=a.T@(w[:,None]*a)
    cond=float(np.linalg.cond(cross))
    d.update(rank=int(np.linalg.matrix_rank(cross)),condition=cond,
             residual_temp_sd=float(np.sqrt(np.average(a[:,0]**2,weights=w))))
    if d["rank"]<p or not np.isfinite(cond) or cond>1e12:
        return None,dict(**d,fit_status="rank_or_condition_gate")
    inv=np.linalg.inv(cross);beta=inv@(a.T@(w[:,None]*b));e=b-a@beta
    score=w[:,None,None]*(a@inv)[:,:,None]*e[:,None,:]
    # The nuisance groups' projection is certified; score linear identity also checked.
    np.testing.assert_allclose(a.T@(w[:,None]*e),0,atol=1e-6,rtol=0)
    return (beta,score),dict(**d,fit_status="complete")

def analyse_species(sp,frame,n,y,cut,past,lead,pixel,month,year,date_ok):
    # IDs and exact locations used internally only. No rows or IDs exported.
    u=indices(frame.user_id.astype(str).to_numpy())
    lat=frame.latitude.to_numpy(float);lon=frame.longitude.to_numpy(float)
    block=np.minimum(np.floor((lat+90)/20).astype(int),8)*18+np.minimum(np.floor((lon+180)/20).astype(int),17)
    Y=np.column_stack((y,(y<cut[0]).astype(float),(y>cut[1]).astype(float)))
    out=[];support=[];coverage=[];saved={}
    for rg,mask in (("native",np.arange(len(frame))<n),("introduced",np.arange(len(frame))>=n)):
        valid=mask&date_ok&np.isfinite(past).all(1)
        primary=np.flatnonzero(valid)
        primary=primary[multiyear(pixel[primary],month[primary],year[primary])]
        q=primary[np.isfinite(lead[primary]).all(1)]
        q=q[multiyear(pixel[q],month[q],year[q])]
        coverage.append(dict(species=sp,range_state=rg,original_records=int(mask.sum()),
            dated_in_2001_2025=int((mask&date_ok).sum()),
            temp_complete=int((mask&date_ok&np.isfinite(past[:,0])).sum()),
            precip_complete=int((mask&date_ok&np.isfinite(past[:,1])).sum()),
            cloud_complete=int((mask&date_ok&np.isfinite(past[:,2])).sum()),
            all_three_complete=int(valid.sum()),primary_multiyear_records=len(primary),
            primary_pixels=len(np.unique(pixel[primary])),primary_observers=len(np.unique(u[primary])),
            lead_common_records=len(q),lead_common_pixels=len(np.unique(pixel[q]))))
        for spec,ix,include_lead in (("primary",primary,False),
            ("lead_subset_base",q,False),("lead_subset_joint",q,True)):
            names=TERMS+["lead_temp_anomaly_C"] if include_lead else TERMS
            x=np.column_stack((past[ix],lead[ix,0])) if include_lead else past[ix]
            for weight in ("record","observer"):
                for observer in (False,True):
                    meta=dict(species=sp,range_state=rg,spec=spec,weight=weight,observer_FE=observer)
                    w=np.ones(len(ix))
                    p=pixel[ix];uu=u[ix];bb=block[ix]
                    npix=len(np.unique(p));nu=len(np.unique(uu));nb=len(np.unique(bb))
                    base=dict(**meta,records=len(ix),pixels=npix,observers=nu,blocks=nb)
                    if len(ix)<100 or min(npix,nu)<20:
                        support.append(dict(**base,fit_status="insufficient_support"));continue
                    if weight=="observer":
                        gi=indices(uu);w=1/np.bincount(gi)[gi]
                    w=w/w.mean()
                    result,d=fit_one(x,Y[ix],p,month[ix],year[ix],uu,bb,w,observer)
                    d.pop("records",None)
                    support.append(dict(**base,**d))
                    if result is None:continue
                    beta,score=result
                    for j,term in enumerate(names):
                        spix,vpix=twoway(score[:,j,:],p,uu)
                        sblock,vblock=twoway(score[:,j,:],bb,uu)
                        if nb<8:sblock[:]=np.nan
                        for k,ep in enumerate(ENDPOINTS):
                            b=float(beta[j,k]);se=float(spix[k]);sb=float(sblock[k])
                            out.append(dict(**base,term=term,endpoint=ep,coefficient=b,
                                pixel_observer_se=se,pixel_observer_lower=b-1.96*se,pixel_observer_upper=b+1.96*se,
                                block_observer_se=sb,block_observer_lower=b-1.96*sb,block_observer_upper=b+1.96*sb,
                                pixel_observer_variance=vpix[k],block_observer_variance=vblock[k]))
                    if spec=="primary":
                        saved[(rg,weight,observer)]=(beta[0],score[:,0,:],p,uu,bb)
                    if spec=="lead_subset_joint":
                        # Direct antecedent-minus-lead coefficient; identical rows and covariance.
                        b=beta[0]-beta[-1];s=score[:,0,:]-score[:,-1,:]
                        se,v=twoway(s,p,uu);sb,vb=twoway(s,bb,uu)
                        if nb<8:sb[:]=np.nan
                        for k,ep in enumerate(ENDPOINTS):
                            out.append(dict(**base,term="antecedent_minus_lead",endpoint=ep,coefficient=b[k],
                                pixel_observer_se=se[k],pixel_observer_lower=b[k]-1.96*se[k],pixel_observer_upper=b[k]+1.96*se[k],
                                block_observer_se=sb[k],block_observer_lower=b[k]-1.96*sb[k],block_observer_upper=b[k]+1.96*sb[k],
                                pixel_observer_variance=v[k],block_observer_variance=vb[k]))
    direct=[]
    for weight in ("record","observer"):
        for obs in (False,True):
            a=saved.get(("native",weight,obs));b=saved.get(("introduced",weight,obs))
            if a is None or b is None:continue
            d=b[0]-a[0];s=np.vstack((-a[1],b[1]))
            p=np.r_[a[2],b[2]];u2=np.r_[a[3],b[3]];bl=np.r_[a[4],b[4]]
            se,v=twoway(s,p,u2);sb,vb=twoway(s,bl,u2)
            if len(np.unique(bl))<8:sb[:]=np.nan
            for k,ep in enumerate(ENDPOINTS):
                direct.append(dict(species=sp,weight=weight,observer_FE=obs,endpoint=ep,term="temp_anomaly_C",
                    coefficient=d[k],pixel_observer_se=se[k],pixel_observer_lower=d[k]-1.96*se[k],
                    pixel_observer_upper=d[k]+1.96*se[k],block_observer_se=sb[k],
                    block_observer_lower=d[k]-1.96*sb[k],block_observer_upper=d[k]+1.96*sb[k],
                    pixel_observer_variance=v[k],block_observer_variance=vb[k]))
    return out,support,coverage,direct

def self_test():
    # Year boundaries, missing station baselines and no inclusion of observation month.
    raw=np.tile(np.arange(12,dtype=float),(35,1)).reshape(420,1,1)
    raw=np.repeat(raw,3,axis=2)
    raw[360:]+=2
    z,count=anomaly(raw)
    assert count.min()==30
    a=window(z,np.array([363,360,0]),np.zeros(3,int))
    np.testing.assert_allclose(a[0],[2,.02,.2])
    np.testing.assert_allclose(a[1],[0,0,0]);assert np.isnan(a[2]).all()
    raw[:360:12,:,0]=np.nan
    q,count=anomaly(raw);assert np.isnan(q[::12,:,0]).all()
    np.testing.assert_array_equal(multiyear(np.array([1,1,1,2]),np.array([0,0,1,0]),
                                            np.array([2020,2021,2020,2020])),[True,True,False,False])
    rng=np.random.default_rng(61211)
    n=180;pixel=np.tile(np.arange(10),18);year=np.repeat(np.arange(18)+2000,10)
    month=np.zeros(n,int);u=np.tile(np.arange(30),6);block=pixel//3
    x=rng.normal(size=(n,3));b=np.array([.4,-.3,.2])
    y=(x@b+rng.normal(size=10)[pixel]+rng.normal(size=18)[year-2000]+rng.normal(size=30)[u])[:,None]
    w=rng.uniform(.2,2,n)
    result,d=fit_one(x,y,pixel,month,year,u,block,w,True)
    assert result is not None
    np.testing.assert_allclose(result[0][:,0],b,atol=1e-8)
    print("PASS baseline support, completed-month indexing, cross-year groups, exact FE coefficients",flush=True)

def main():
    self_test()
    from analysis.v5 import part2_signed_five_axis_regional as P
    from analysis.v5 import part2_native_calibrated_redistribution as R
    from analysis.v5 import part2_thermal_extremes as E
    A,N,T=R.A,R.N,R.T
    receipt=json.loads((TEMP/"source_receipt.json").read_text())
    assert len(receipt)==12
    bench=E.read_bench();old=P.load(234,"regional.csv");old=old[old.weight.isin(P.WEIGHTS)].copy()
    support=P.load(234,"support.csv").set_index(P.KEY);scales=P.load(256,"native_scale.csv")
    auth=A.authority_source((A.ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(A.ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    assert len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all()
    wild["_cell"]=A.angular_cells(wild.latitude,wild.longitude)
    ref_ids=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).obs_id
    assert len(ref_ids)==144178
    land=A.background_mesh(auth)
    wild,land,_=A.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=A.ROOT/"private/rasters")
    measured=A.load_three_axis(A.ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[k for k in measured if k!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    rows=[];seen=set();errors=[];total=0;parts=[]
    for sp,g in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,_,x,t=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
        total+=len(sn)+len(si);P.collect_species(sp,sn,si,x,t,old,support,scales,rows,seen,errors)
        parts.append((sp,sn,si))
    assert total==161089 and len(seen)==201 and len(rows)==402
    v=P.add_endpoints(pd.DataFrame(rows)).merge(bench,on=KEY,validate="one_to_one",suffixes=("","_old"))
    assert len(v)==402
    original=P.add_endpoints(pd.DataFrame(rows))
    replay=float(max(np.nanmax(abs(v[c]-v[c+"_old"])) for c in original if c not in KEY and c!="replay_error"))
    assert replay<TOL,replay
    allf=pd.concat([pd.concat([sn,si],ignore_index=True) for _,sn,si in parts],ignore_index=True)
    pix=pix_index(allf.latitude,allf.longitude)
    pixels,pi=np.unique(pix,return_inverse=True)
    z,climate_support=sampled_anomalies(pixels,receipt)
    coeff=[];fits=[];coverage=[];diff=[];offset=0
    for sp,sn,si in parts:
        f=pd.concat([sn,si],ignore_index=True);n=len(sn);ix=slice(offset,offset+len(f))
        offset+=len(f)
        d=pd.to_datetime(f.observed_on,format="mixed",errors="coerce",utc=True)
        year=d.dt.year.fillna(-9999).to_numpy(int);month=d.dt.month.fillna(1).to_numpy(int)-1
        date_ok=d.notna().to_numpy()&(year>=2001)&(year<=2025)
        mi=(year-1991)*12+month
        past=window(z,mi,pi[ix]);lead=window(z,mi,pi[ix],12)
        past[~date_ok]=np.nan;lead[~date_ok]=np.nan
        # Require actual next-year source data, not just a partial trailing window.
        lead[year>=2025]=np.nan
        yn,yi=R.F.zscale(sn[R.R.cols()].to_numpy(float),si[R.R.cols()].to_numpy(float))
        cut=np.quantile(yn,[.2,.8],axis=0)
        a,b,c,d=analyse_species(sp,f,n,np.vstack((yn,yi)),cut,past,lead,pix[ix],month,year,date_ok)
        coeff.extend(a);fits.extend(b);coverage.extend(c);diff.extend(d)
        print("INTERANNUAL FITS COMPLETE",sp,flush=True)
    assert offset==161089 and len(coverage)==4 and sum(x["original_records"] for x in coverage)==161089
    OUT.mkdir(parents=True,exist_ok=False)
    tabs={"coefficients":pd.DataFrame(coeff),"fit_support":pd.DataFrame(fits),
          "coverage":pd.DataFrame(coverage),"range_difference":pd.DataFrame(diff),
          "climate_support":pd.DataFrame(climate_support)}
    for name,tab in tabs.items():
        assert not set(tab)&{"obs_id","user_id","latitude","longitude","pixel_id","date","observed_on"}
        tab.to_csv(OUT/f"{name}.csv",index=False)
    result=dict(status="COMPLETE",source_cohort=total,regional_benchmark_replay=replay,
                source_version="CRU TS v4.10",baseline="1991-2020, station count positive, >=20 years",
                photo_years="2001-2025",window="three completed months before photo month",
                source_receipts=receipt,rows={k:len(v) for k,v in tabs.items()},
                aggregate_only=True,causal_selection=False,synthetic_checks="PASS")
    (OUT/"receipt.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print(json.dumps({k:v for k,v in result.items() if k!="source_receipts"},indent=2),flush=True)

if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    elif "--prepare-public" in sys.argv:prepare_public()
    else:main()
