"""Global LC100 habitat context, locally sampled, original climate weights."""
import hashlib,json,sys,shutil,time
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
from analysis.v5 import part2_global_ecoregion_context as E
from analysis.v5 import part2_lc100_public_readiness as Q
I,B,J,A,C,G,D,T,R,F,N=E.I,E.B,E.J,E.A,E.C,E.G,E.D,E.T,E.R,E.F,E.N
BASE,SHA,KEY,TOL=E.BASE,E.SHA,E.KEY,E.TOL
BIO=I.BIO
OUT=A.ROOT/"part2_global_lc100_habitat_context"
ECO_SHA="be36d6209e443038d02e309f0447c6e7f2a62f5fe60c605ffe90d064952f2a60"
LC_SIZE=7262041349
EPS=1e-12
BANDS=("G0_25","G25_50","G50_75","G75_100","UNKNOWN")
CONTEXTS=("bio4","bio4_cover","biome_bio4","biome_bio4_cover")
PARENT={"bio4_cover":"bio4","biome_bio4_cover":"biome_bio4"}

def download_raster():
    import requests,rasterio
    folder=A.ROOT/"temp"/"lc100";folder.mkdir(parents=True,exist_ok=True)
    path=folder/Q.FILE
    r=requests.get("https://zenodo.org/api/records/3939050",timeout=(20,45));r.raise_for_status()
    d=r.json();assert str(d["id"])=="3939050"
    f=[v for v in d["files"] if v["key"]==Q.FILE];assert len(f)==1;f=f[0]
    assert f["checksum"]==Q.MD5 and int(f["size"])==LC_SIZE
    free=shutil.disk_usage(folder).free
    assert free>LC_SIZE+1_500_000_000,("INSUFFICIENT_DISK",free)
    m=hashlib.md5();h=hashlib.sha256();n=0;start=time.monotonic()
    with requests.get(f["links"]["self"],headers={"Accept-Encoding":"identity"},stream=True,timeout=(30,180)) as resp:
        resp.raise_for_status();assert resp.status_code==200
        with path.open("wb") as out:
            for v in resp.iter_content(8*1024*1024):
                n+=len(v);assert n<=LC_SIZE and time.monotonic()-start<9000
                out.write(v);m.update(v);h.update(v)
                if n//500_000_000!=(n-len(v))//500_000_000:print("LC100 download bytes",n,flush=True)
    assert n==LC_SIZE and "md5:"+m.hexdigest()==Q.MD5
    with rasterio.open(path) as z:
        assert z.count==1 and z.crs.to_epsg()==4326 and (z.width,z.height)==(362880,141120)
        assert z.dtypes[0]=="uint8" and z.nodata==255 and z.block_shapes==[(256,256)]
        np.testing.assert_allclose(tuple(z.transform)[:6],[1/1008,0,-180,0,-1/1008,80],atol=1e-10,rtol=0)
        public=[int(v[0]) for v in z.sample([(15.5,48.5),(-100.5,40.5),(147.5,-35.5)])]
        assert public==[21,34,74],public
        receipt=dict(file=Q.FILE,url=f["links"]["self"],bytes=n,md5=m.hexdigest(),sha256=h.hexdigest(),
            width=z.width,height=z.height,crs=str(z.crs),affine=list(z.transform)[:6],nodata=z.nodata,
            test_values=public,download_seconds=time.monotonic()-start,free_bytes_before=free,epoch=2019)
    return path,receipt

def sample_local(path,frame):
    import rasterio
    from rasterio.windows import Window
    n=len(frame);point=np.full(n,np.nan);near=point.copy()
    with rasterio.open(path) as z:
        inv=~z.transform
        cf,rf=inv*(frame.longitude.to_numpy(float),frame.latitude.to_numpy(float))
        inside=np.isfinite(cf)&np.isfinite(rf)&(cf>=0)&(cf<z.width)&(rf>=0)&(rf<z.height)
        rows=np.floor(np.where(inside,rf,0)).astype(np.int64)
        cols=np.floor(np.where(inside,cf,0)).astype(np.int64)
        ids=np.flatnonzero(inside);ncol=(z.width+255)//256
        keys=rows[ids]//256*ncol+cols[ids]//256
        order=np.argsort(keys,kind="stable");ids=ids[order];keys=keys[order]
        stops=np.r_[0,np.flatnonzero(np.diff(keys))+1,len(ids)]
        for lo,hi in zip(stops[:-1],stops[1:]):
            if hi==lo:continue
            ix=ids[lo:hi];r0=int(rows[ix[0]]//256*256);c0=int(cols[ix[0]]//256*256)
            # Include one pixel of halo around each tile. At global edges, wrap longitude
            # via additional reads only for observations on the seam; no latitude wrap.
            y0=max(0,r0-1);y1=min(z.height,r0+257);x0=max(0,c0-1);x1=min(z.width,c0+257)
            tile=z.read(1,window=Window(x0,y0,x1-x0,y1-y0))
            rr=rows[ix]-y0;cc=cols[ix]-x0
            v=tile[rr,cc].astype(float);point[ix]=np.where(v<=100,v,np.nan)
            acc=np.zeros(len(ix));count=np.zeros(len(ix),int)
            for dy in (-1,0,1):
                for dx in (-1,0,1):
                    r1=rr+dy;c1=cc+dx
                    ok=(r1>=0)&(r1<tile.shape[0])&(c1>=0)&(c1<tile.shape[1])
                    vv=np.full(len(ix),255,dtype=np.uint8)
                    vv[ok]=tile[r1[ok],c1[ok]]
                    seam=(~ok)&(rows[ix]+dy>=0)&(rows[ix]+dy<z.height)&((cols[ix]+dx<0)|(cols[ix]+dx>=z.width))
                    for j in np.flatnonzero(seam):
                        vv[j]=z.read(1,window=Window(int((cols[ix[j]]+dx)%z.width),int(rows[ix[j]]+dy),1,1))[0,0]
                    yes=vv<=100;acc+=np.where(yes,vv,0);count+=yes
            near[ix]=np.divide(acc,count,out=np.full(len(ix),np.nan),where=count>=5)
    return point,near,inside

def cover_labels(v):
    v=np.asarray(v,float)
    assert np.all((~np.isfinite(v))|((v>=0)&(v<=100)))
    k=np.searchsorted([25.,50.,75.],np.where(np.isfinite(v),v,0),side="right")
    return np.where(np.isfinite(v),k,4).astype(int)

def bounds_mean(v,w,sel):
    mass=float(w[sel].sum())
    good=sel&np.isfinite(v)
    known=float(w[good].sum());total=float(w[good]@v[good])
    return dict(mass=mass,valid_mass=known,known_mean=total/known if known>EPS else np.nan,
                lower=total/mass if mass>EPS else np.nan,
                upper=(total+100*(mass-known))/mass if mass>EPS else np.nan)

def events(a,lab):
    yield "climate","low_bio4",(lab==0)
    yield "climate","high_bio4",(lab==2)
    for j,t in enumerate(B.TRAITS):
        for k,l in enumerate(B.LEVELS):
            yield t,l,a["labels"][:,j]==k

def contexts(bio,cover,biome):
    bb=np.array([str(v) for v in bio]);cc=np.array([BANDS[v] for v in cover])
    bc=np.char.add(np.char.add(bb,":"),cc)
    bz=np.char.add(np.char.add(biome.astype(str),":"),bb)
    return {"bio4":bb,"bio4_cover":bc,"biome_bio4":bz,"biome_bio4_cover":np.char.add(np.char.add(bz,":"),cc)}

def supported(g,u,w):
    keep=w>0
    d=pd.DataFrame(dict(g=g[keep],u=u[keep])).drop_duplicates().groupby("g").size()
    return set(d[d>=10].index)

def distribution(g,w,ev,levels):
    ix=np.searchsorted(levels,g)
    return np.bincount(ix,weights=w,minlength=len(levels)),np.bincount(ix,weights=w*ev,minlength=len(levels))

def ratio(j,p):return np.divide(j,p,out=np.zeros_like(p),where=p>EPS)

def finite_difference(a,b):
    return dict(lower=b["lower"]-a["upper"],upper=b["upper"]-a["lower"],
        known_mean_difference=b["known_mean"]-a["known_mean"])

def compute(meta,arms,frames,users,bio,cover_column,panel,out):
    # Use the exact original weights. The 2019 sensitivity is a restricted
    # observation panel; original trait and climate thresholds remain fixed.
    v=[f[cover_column].to_numpy(float) for f in frames]
    years=[pd.to_datetime(f.observed_on,format="mixed",errors="coerce",utc=True).dt.year.to_numpy(float) for f in frames]
    masks=[np.ones(len(y),bool) if panel=="all_years" else y==2019 for y in years]
    mass=[float(a["w"][m].sum()) for a,m in zip(arms,masks)]
    if min(mass)<=EPS:
        out["panel_status"].append(dict(meta,panel=panel,scale=cover_column,status="empty_arm",native_mass=mass[0],introduced_mass=mass[1]));return
    w=[a["w"]*m/s for a,m,s in zip(arms,masks,mass)]
    cb=[cover_labels(x) for x in v]
    ctx=[contexts(b,c,f.biocode.to_numpy(str)) for b,c,f in zip(bio,cb,frames)]
    valid=[float(ww[np.isfinite(x)].sum()) for ww,x in zip(w,v)]
    status="coverage_ok" if min(valid)>=.9 else "coverage_below_90pct"
    k=dict(meta,panel=panel,scale=cover_column)
    out["panel_status"].append(dict(**k,status=status,native_mass=mass[0],introduced_mass=mass[1]))
    evlist=[list(events(a,l)) for a,l in zip(arms,bio)]
    for arm,a,f,u,ww,x,c,year,mask,evs in zip(("reference","target"),arms,frames,users,w,v,cb,years,masks,evlist):
        ka=dict(**k,arm=arm);sel=ww>0;known=np.isfinite(x)
        out["coverage"].append(dict(**ka,records=int(mask.sum()),positive_records=int(sel.sum()),
            valid_records=int((mask&known).sum()),valid_mass=float(ww[known].sum()),observers=len(np.unique(u[sel])),
            valid_observers=len(np.unique(u[sel&known])),year_unknown_mass=float(ww[~np.isfinite(year)].sum()),
            pre2019_mass=float(ww[year<2019].sum()),year2019_mass=float(ww[year==2019].sum()),post2019_mass=float(ww[year>2019].sum())))
        overall=bounds_mean(x,ww,np.ones(len(x),bool))
        out["means"].append(dict(**ka,trait="all",level="all",group="all",**overall))
        for trait,level,e in evs:
            a0=bounds_mean(x,ww,~e);a1=bounds_mean(x,ww,e)
            for name,b in (("event",a1),("complement",a0)):
                out["means"].append(dict(**ka,trait=trait,level=level,group=name,**b))
            out["within_cover_contrast"].append(dict(**ka,trait=trait,level=level,**finite_difference(a0,a1)))
            for j,name in enumerate(BANDS):
                selc=c==j;cm=float(ww[selc].sum());joint=float(ww[selc&e].sum());em=float(ww[e].sum())
                out["band"].append(dict(**ka,trait=trait,level=level,cover_band=name,mass=cm,joint=joint,event_mass=em,
                    event_given_band=joint/cm if cm>EPS else np.nan,band_given_event=joint/em if em>EPS else np.nan))
        # All 5 original climate axes on identical complete-case cover rows, no outcome-dependent model choice.
        take=(ww>0)&known
        if take.sum()<100 or len(np.unique(u[take]))<20:
            out["fit_support"].append(dict(**ka,status="insufficient",records=int(take.sum())));continue
        wt=ww[take]/ww[take].sum();root=np.sqrt(wt);xx=a["all_x"][take];g=x[take]/10
        X=np.column_stack((np.ones(len(g)),xx,g))
        Y=np.column_stack([yy[take] for _,_,yy in B.endpoints(a)])
        fit,_,rank,sv=np.linalg.lstsq(X*root[:,None],Y*root[:,None],rcond=None)
        cond=float(sv[0]/sv[-1]) if sv[-1]>0 else np.inf
        ok=rank==7 and cond<1e6
        out["fit_support"].append(dict(**ka,status="complete" if ok else "rank_or_condition_gate",records=len(g),rank=int(rank),condition=cond))
        if not ok:continue
        Z=X[:,:-1];A0=np.column_stack((g,Y));res=A0-Z@np.linalg.lstsq(Z*root[:,None],A0*root[:,None],rcond=None)[0]
        for j,(trait,level,_) in enumerate(B.endpoints(a)):
            d=E.cov_partition(res[:,0],res[:,j+1],wt,f.ecocode.to_numpy(str)[take])
            np.testing.assert_allclose(d["total_slope"],fit[-1,j],atol=TOL)
            out["partial"].append(dict(**ka,trait=trait,level=level,bio4_beta=fit[BIO+1,j],cover_beta_per10pp=fit[-1,j],**d))
    overall=[bounds_mean(x,ww,np.ones(len(x),bool)) for x,ww in zip(v,w)]
    out["range_cover_contrast"].append(dict(**k,trait="all",level="all",**finite_difference(*overall)))
    for (t,l,e),(t1,l1,e1) in zip(*evlist):
        assert (t,l)==(t1,l1)
        aa=[bounds_mean(x,ww,sel) for x,ww,sel in zip(v,w,(e,e1))]
        out["range_cover_contrast"].append(dict(**k,trait=t,level=l,**finite_difference(*aa)))
        p,q=[np.bincount(c,weights=ww,minlength=5) for c,ww in zip(cb,w)]
        a,b=[np.bincount(c,weights=ww*sel,minlength=5) for c,ww,sel in zip(cb,w,(e,e1))]
        hn,hi=ratio(a,p),ratio(b,q)
        # Symmetric components require conditional frequencies in both arms;
        # unavailable bands are retained as nonidentified, not zero-imputed.
        comp=.5*(q-p)*(hn+hi);within=.5*(p+q)*(hi-hn)
        common=(p>EPS)&(q>EPS);empty=(p<=EPS)&(q<=EPS)
        valid=common|empty
        if valid.all():np.testing.assert_allclose((comp+within).sum(),b.sum()-a.sum(),atol=TOL)
        for j,name in enumerate(BANDS):
            out["band_decomposition"].append(dict(**k,trait=t,level=l,cover_band=name,
                status="both_supported" if common[j] else ("empty_both" if empty[j] else "one_arm_only"),
                composition=comp[j] if valid[j] else np.nan,conditional=within[j] if valid[j] else np.nan,net=b[j]-a[j]))
    # All nine trait categories; parent predictions evaluated on the same fine shared mass.
    for name in CONTEXTS:
        g0,g1=[c[name] for c in ctx];levels=np.unique(np.r_[g0,g1])
        p,_=distribution(g0,w[0],np.ones(len(g0)),levels)
        q,_=distribution(g1,w[1],np.ones(len(g1)),levels)
        support=set.intersection(supported(g0,users[0],w[0]),supported(g1,users[1],w[1]))
        ok=np.array([(l in support) and "UNKNOWN" not in l for l in levels])
        shared=np.where(ok,np.minimum(p,q),0);alpha=float(shared.sum())
        missing=float(q[~ok].sum());assert 0<=missing<=1+TOL
        if name in PARENT:
            pg0,pg1=[c[PARENT[name]] for c in ctx]
            # The fine cell label is exactly its parent label plus :cover.
            parent_levels=np.unique(np.r_[pg0,pg1]);pi=np.searchsorted(parent_levels,[v.rsplit(":",1)[0] for v in levels])
            parent_p,_=distribution(pg0,w[0],np.ones(len(pg0)),parent_levels)
        for (t,l,e),(t1,l1,e1) in zip(*evlist):
            if t=="climate":continue
            _,a=distribution(g0,w[0],e,levels);_,b=distribution(g1,w[1],e1,levels)
            hn,hi=ratio(a,p),ratio(b,q)
            pred=float(q[ok]@hn[ok]);actual=float(b.sum());delta=float(shared@(hi-hn))
            row=dict(**k,context=name,trait=t,level=l,observed_change=actual-float(a.sum()),
                actual_target=actual,predicted_lower=pred,predicted_upper=pred+missing,
                residual_lower=actual-pred-missing,residual_upper=actual-pred,
                supported_target_mass=1-missing,shared_mass=alpha,shared_component=delta,
                shared_delta=delta/alpha if alpha>EPS else np.nan)
            if name in PARENT:
                _,parent_a=distribution(pg0,w[0],e,parent_levels)
                baseline=ratio(parent_a,parent_p)[pi]
                row["parent_shared_residual"]=float(shared@(hi-baseline)/alpha) if alpha>EPS else np.nan
                row["child_shared_residual"]=row["shared_delta"]
                row["child_minus_parent_shared_residual"]=float(shared@(baseline-hn)/alpha) if alpha>EPS else np.nan
            out["transport"].append(row)
            for j,name0 in enumerate(levels):
                if ok[j]:
                    out["shared_context"].append(dict(**k,context=name,trait=t,level=l,cell=name0,reference_mass=p[j],
                        target_mass=q[j],reference_joint=a[j],target_joint=b[j],shared_mass=shared[j],shared_component=shared[j]*(hi[j]-hn[j])))

def analyze(L0,L1,x0,x1,y0,y1,u0,u1,r10,r11,r30,r31,B0,B1,cut,meta,out,frame0,frame1,prior):
    _,_,f0,f1=D.analog(B0,B1)
    for adj,fs in (("raw",(np.ones(L0.shape),np.ones(L1.shape))),("common_availability",(f0,f1))):
        arms=[B.full_arm(L,f,x,y,cut,rr,reg) for L,f,x,y,rr,reg in zip((L0,L1),fs,(x0,x1),(y0,y1),(r10,r11),(r30,r31))]
        key=dict(**meta,adjustment=adj);oldkey=tuple(key[k] for k in KEY+["adjustment"])
        threshold=B.P.quantile(arms[0]["x"],arms[0]["w"])
        np.testing.assert_allclose(threshold,prior["thresholds"].loc[oldkey,["q05","q50","q95"]].to_numpy(float),atol=TOL)
        bio=[B.climate_labels(a["x"],threshold) for a in arms];err=0.
        for arm,a,lab in zip(("reference","target"),arms,bio):
            for j,t in enumerate(B.TRAITS):
                for k,l in enumerate(B.LEVELS):
                    for c,climate in enumerate(B.CLIMATES):
                        joint=float(a["w"][(lab==c)&(a["labels"][:,j]==k)].sum())
                        old=prior["strata"].loc[oldkey+(t,l,climate),arm+"_joint_mass"]
                        err=max(err,abs(joint-float(old)))
        assert err<TOL
        out["replay"].append(dict(**key,max_abs_error=err))
        for scale in ("lc100_point","lc100_3x3"):
            for panel in ("all_years","2019"):
                compute(key,arms,(frame0,frame1),(u0,u1),bio,scale,panel,out)

def self_test():
    E.self_test()
    np.testing.assert_array_equal(cover_labels(np.array([0,24.9,25,50,75,100,np.nan])),[0,0,1,2,3,3,4])
    b=bounds_mean(np.array([10.,np.nan,80.]),np.array([.2,.3,.5]),np.ones(3,bool))
    np.testing.assert_allclose([b["known_mean"],b["lower"],b["upper"]],[60,42,72])
    c=contexts(np.array([0,1]),np.array([0,4]),np.array(["B1","UNKNOWN"]))
    assert c["biome_bio4_cover"].tolist()==["B1:0:G0_25","UNKNOWN:1:UNKNOWN"]
    assert supported(np.array(["a"]*20),np.arange(20),np.ones(20))=={"a"}
    # Test local raster sample with a tiny raster, including invalid pixel handling.
    import tempfile,rasterio
    from rasterio.transform import from_origin
    with tempfile.TemporaryDirectory() as d:
        p=Path(d)/"test.tif"
        data=np.full((16,16),50,dtype=np.uint8);data[3,3]=255
        with rasterio.open(p,"w",driver="GTiff",width=16,height=16,count=1,dtype="uint8",
            crs="EPSG:4326",transform=from_origin(0,16,1,1),nodata=255) as z:z.write(data,1)
        f=pd.DataFrame(dict(longitude=[3.5,5.5,17],latitude=[12.5,10.5,4]))
        point,near,inside=sample_local(p,f)
        np.testing.assert_allclose(point,[np.nan,50,np.nan],equal_nan=True)
        np.testing.assert_allclose(near,[50,50,np.nan],equal_nan=True)
        np.testing.assert_array_equal(inside,[True,True,False])
    # Exercise the actual compute() path with the inherited scale="all" metadata,
    # both panels, partial/transport outputs, missing cover, and an empty year arm.
    rng=np.random.default_rng(1212)
    frames=[];arms=[];users=[];bio=[]
    for arm in range(2):
        n=960
        xx=rng.normal(size=(n,5));yy=rng.normal(size=(n,3))
        labels=np.searchsorted([-0.65,0.65],yy)
        w=rng.uniform(.5,1.5,n);w/=w.sum()
        z=rng.uniform(0,100,n);z[:12]=np.nan
        date=np.where(np.arange(n)%2==0,"2019-06-15","2020-06-15")
        f=pd.DataFrame(dict(lc100_point=z,observed_on=date,biocode=np.where(np.arange(n)%2==0,"B4","B5"),
            ecocode=np.where(np.arange(n)%3==0,"E1","E2")))
        frames.append(f);arms.append(dict(w=w,all_x=xx,x=xx[:,BIO],y=yy,labels=labels))
        users.append(np.arange(n)+arm*n);bio.append(np.arange(n)%3)
    meta=dict(species="synthetic",comparison="introduced_vs_native",scale="all",region="all",continent="all",
        background="test",weight="record",adjustment="raw")
    keys=("panel_status","coverage","means","within_cover_contrast","range_cover_contrast",
        "band","band_decomposition","fit_support","partial","transport","shared_context")
    result={k:[] for k in keys}
    for panel in ("all_years","2019"):compute(meta,arms,frames,users,bio,"lc100_point",panel,result)
    assert meta["scale"]=="all"
    assert len(result["panel_status"])==2 and all(r["scale"]=="lc100_point" and r["status"]=="coverage_ok" for r in result["panel_status"])
    assert len(result["transport"])==72 and len(result["partial"])==48
    assert len(result["band"])==220 and len(result["band_decomposition"])==110
    assert all(r["status"]=="complete" for r in result["fit_support"])
    for r in result["transport"]:
        np.testing.assert_allclose(r["predicted_upper"]-r["predicted_lower"],1-r["supported_target_mass"],atol=TOL)
        assert r["residual_lower"]<=r["residual_upper"]+TOL
        if r["context"] in PARENT and r["shared_mass"]>EPS:
            np.testing.assert_allclose(r["child_shared_residual"]-r["parent_shared_residual"],r["child_minus_parent_shared_residual"],atol=TOL)
    frames[1]["observed_on"]="2020-06-15"
    compute(meta,arms,frames,users,bio,"lc100_point","2019",result)
    assert result["panel_status"][-1]["status"]=="empty_arm"
    print("PASS exact bands, bounds, context labels, local sampling and full compute path",flush=True)

def main():
    self_test()
    OUT.mkdir(parents=True,exist_ok=False);T.OUT=OUT
    assert hashlib.sha256(BASE.read_bytes()).hexdigest()==SHA
    with ZipFile(BASE) as z:
        assert z.testzip() is None
        r=json.load(z.open("receipt.json"))
        old=pd.read_csv(z.open("comparisons.csv"),dtype={"region":str,"continent":str})
    assert r["cohort"]==161089 and len(old)==1188
    assert not old.duplicated(KEY).any()
    ref=old[old.scale.eq("all")].set_index(KEY)
    assert len(ref)==16 and ref.status.eq("descriptive").all()
    prior=E.prior_tables()
    eco,source=E.load_ecoregions()
    assert source['sha256']==ECO_SHA
    I.infer=analyze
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
    # Climate inputs have already been sampled into memory; discard only the disposable raster cache.
    shutil.rmtree(A.ROOT/"private/rasters",ignore_errors=True)
    path,lc=download_raster()
    total=0;out={k:[] for k in ("panel_status","coverage","means","within_cover_contrast","range_cover_contrast","band","band_decomposition","fit_support","partial","transport","shared_context","replay","eco_coverage")};replays=[]
    for sp,g in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,_,x,t=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
        assert (len(sn),len(si))=={"Cirsium arvense":(45875,40577),"Cirsium vulgare":(30560,44077)}[sp]
        sn,si=sn.copy(),si.copy()
        for f in (sn,si):
            f["ecocode"],f["biocode"],f["eco_status"]=E.assign(f,eco)
            f["lc100_point"],f["lc100_3x3"],inside=sample_local(path,f)
            row=dict(species=sp,range_state=f.range_state.iloc[0],records=len(f),
                     unique_eco=int((f.eco_status=="unique").sum()),inside_raster=int(inside.sum()),
                     valid_point=int(f.lc100_point.notna().sum()),valid_3x3=int(f.lc100_3x3.notna().sum()))
            expected={("Cirsium arvense","native"):45211,("Cirsium arvense","introduced"):39968,
                ("Cirsium vulgare","native"):30043,("Cirsium vulgare","introduced"):43567}
            assert row["unique_eco"]==expected[(sp,row["range_state"])]
            out["eco_coverage"].append(row);print(json.dumps(row),flush=True)
        total+=len(sn)+len(si)
        I.species(sp,sn,si,x,t,env,g,ref,out,replays,prior)
    assert total==161089 and len(replays)==8 and len(out["replay"])==16
    tabs={k:pd.DataFrame(v) for k,v in out.items()};tabs["D1_replay"]=pd.DataFrame(replays)
    for k,d in tabs.items():
        assert len(d)>0,(k,"EMPTY_OUTPUT")
        assert not set(d)&{"obs_id","user_id","latitude","longitude","observed_on"}
        d.to_csv(OUT/(k+".csv"),index=False)
    receipt=dict(status="COMPLETE_LC100_CONTEXT",source=total,rows={k:len(v) for k,v in tabs.items()},
        source_receipt=source,lc100_receipt=lc,max_replay=float(tabs["replay"].max_abs_error.max()),
        aggregate_only=True,no_regional_eligibility_filter=True,competition_measured=False)
    (OUT/"receipt.json").write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n")
    print(json.dumps(receipt,indent=2),flush=True)
if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
