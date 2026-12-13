"""Fixed local LC100 discrete habitat context; no area or causal interpretation."""
import hashlib,json,sys,shutil,time
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
from analysis.v5 import part2_global_lc100_habitat_context as L
E=L.E
I,B,J,A,C,G,D,T,R,F,N=L.I,L.B,L.J,L.A,L.C,L.G,L.D,L.T,L.R,L.F,L.N
BASE,SHA,KEY,TOL,BIO,ECO_SHA,EPS=L.BASE,L.SHA,L.KEY,L.TOL,L.BIO,L.ECO_SHA,L.EPS
OUT=A.ROOT/"part2_forest_edge_context"
TEMP=A.ROOT/"temp"/"forest_edge"
FILE="PROBAV_LC100_global_v3.0.1_2019-nrt_Discrete-Classification-map_EPSG-4326.tif"
MD5="6898fbe3fb46a1110cd65e3a81ed7624"
SCALES=("habitat_point","habitat_3x3","habitat_9x9")
FOREST=np.array([111,112,113,114,115,116,121,122,123,124,125,126])
OPEN=np.array([20,30,40])
VALID=np.r_[FOREST,OPEN,[50,60,70,80,90,100,200]]
BANDS=("CLOSED_FOREST","OPEN_FOREST","HERBACEOUS","SHRUB","CROP","BUILT","OTHER","FOREST_EDGE","OPEN_EDGE","UNKNOWN")

def digest(path,alg):
    h=hashlib.new(alg)
    with path.open("rb") as f:
        for x in iter(lambda:f.read(8*1024*1024),b""):h.update(x)
    return h.hexdigest()

def prepare():
    import requests,rasterio
    TEMP.mkdir(parents=True,exist_ok=False)
    path=TEMP/FILE
    r=requests.get("https://zenodo.org/api/records/3939050",timeout=(30,60));r.raise_for_status()
    record=r.json();assert str(record["id"])=="3939050"
    files=[v for v in record["files"] if v["key"]==FILE];assert len(files)==1
    f=files[0];size=int(f["size"])
    assert f["checksum"]=="md5:"+MD5 and 1_500_000_000<size<2_100_000_000
    assert shutil.disk_usage(TEMP).free>size+2_000_000_000
    m=hashlib.md5();h=hashlib.sha256();n=0;start=time.monotonic()
    with requests.get(f["links"]["self"],headers={"Accept-Encoding":"identity"},stream=True,timeout=(30,180)) as resp:
        resp.raise_for_status();assert resp.status_code==200
        with path.open("wb") as out:
            for v in resp.iter_content(8*1024*1024):
                n+=len(v);assert n<=size and time.monotonic()-start<9000
                m.update(v);h.update(v);out.write(v)
                if n//250_000_000!=(n-len(v))//250_000_000:print("public raster bytes",n,flush=True)
    assert n==size and m.hexdigest()==MD5
    with rasterio.open(path) as z:
        assert z.count==1 and z.crs.to_epsg()==4326 and (z.width,z.height)==(362880,141120)
        assert z.dtypes[0]=="uint8" and z.block_shapes==[(256,256)]
        np.testing.assert_allclose(tuple(z.transform)[:6],[1/1008,0,-180,0,-1/1008,80],atol=1e-10,rtol=0)
        public=[int(x[0]) for x in z.sample([(15.5,48.5),(-100.5,40.5),(147.5,-35.5)])]
        assert all(v in VALID for v in public),public
        receipt=dict(file=FILE,url=f["links"]["self"],bytes=n,md5=m.hexdigest(),sha256=h.hexdigest(),
             width=z.width,height=z.height,crs=str(z.crs),affine=list(z.transform)[:6],nodata=z.nodata,
             sample_codes=public,epoch=2019)
    (TEMP/"source_receipt.json").write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n")
    print(json.dumps(receipt),flush=True)

def prepared():
    path=TEMP/FILE
    rec=json.loads((TEMP/"source_receipt.json").read_text())
    assert rec["file"]==FILE and rec["md5"]==MD5 and path.stat().st_size==rec["bytes"]
    assert digest(path,"sha256")==rec["sha256"]
    return path,rec

def classify(center):
    c=np.asarray(center)
    v=np.full(c.shape,"UNKNOWN",dtype="<U24")
    v[np.isin(c,FOREST[:6])]="CLOSED_FOREST"
    v[np.isin(c,FOREST[6:])]="OPEN_FOREST"
    for k,s in [(30,"HERBACEOUS"),(20,"SHRUB"),(40,"CROP"),(50,"BUILT")]:v[c==k]=s
    v[np.isin(c,[60,70,80,90,100,200])]="OTHER"
    return v

def edge(center,forest,opened,nvalid,radius):
    v=classify(center)
    v[np.isin(center,FOREST)&opened]="FOREST_EDGE"
    v[np.isin(center,OPEN)&forest]="OPEN_EDGE"
    v[nvalid<np.ceil(.8*(2*radius+1)**2)]="UNKNOWN"
    return v

def sample_local(path,frame):
    import rasterio
    from rasterio.windows import Window
    n=len(frame);out=[np.full(n,"UNKNOWN",dtype="<U24") for _ in SCALES]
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
            y0=max(0,r0-4);y1=min(z.height,r0+260);x0=max(0,c0-4);x1=min(z.width,c0+260)
            tile=z.read(1,window=Window(x0,y0,x1-x0,y1-y0))
            rr=rows[ix]-y0;cc=cols[ix]-x0
            center=tile[rr,cc];out[0][ix]=classify(center)
            forest=np.zeros(len(ix),bool);opened=forest.copy();count=np.zeros(len(ix),int)
            # Process central 3x3 first, then its 9x9 expansion, with no double counting.
            for j,radius in enumerate((1,4),start=1):
                for dy in range(-radius,radius+1):
                    for dx in range(-radius,radius+1):
                        if radius==4 and max(abs(dx),abs(dy))<=1:continue
                        r=rr+dy;c=cc+dx
                        ok=(r>=0)&(r<tile.shape[0])&(c>=0)&(c<tile.shape[1])
                        v=np.full(len(ix),255,dtype=np.uint8);v[ok]=tile[r[ok],c[ok]]
                        seam=(~ok)&(rows[ix]+dy>=0)&(rows[ix]+dy<z.height)&((cols[ix]+dx<0)|(cols[ix]+dx>=z.width))
                        for k in np.flatnonzero(seam):
                            v[k]=z.read(1,window=Window(int((cols[ix[k]]+dx)%z.width),int(rows[ix[k]]+dy),1,1))[0,0]
                        forest|=np.isin(v,FOREST);opened|=np.isin(v,OPEN);count+=np.isin(v,VALID)
                out[j][ix]=edge(center,forest,opened,count,radius)
    return out,inside

def combine(a,b):
    return np.char.add(np.char.add(np.asarray(a,dtype=str),":"),np.asarray(b,dtype=str))

def summarize(k,parents,habs,labels,weights,users,names,out):
    # Fine labels include the parent prefix; unknown and sparse contexts cannot be filled.
    fine=[combine(p,h) for p,h in zip(parents,habs)]
    levels=np.unique(np.r_[fine[0],fine[1]])
    mass=[];joint=[];nusers=[]
    for f,y,w,u in zip(fine,labels,weights,users):
        ix=np.searchsorted(levels,f)
        mass.append(np.bincount(ix,weights=w,minlength=len(levels)))
        joint.append(np.column_stack([np.bincount(ix,weights=w*(y==c),minlength=len(levels)) for c in range(3)]))
        d=pd.DataFrame(dict(g=f[w>0],u=u[w>0])).drop_duplicates().groupby("g").size()
        nusers.append(d.reindex(levels,fill_value=0).to_numpy())
    p,q=mass;a,b=joint
    np.testing.assert_allclose(a.sum(1),p,atol=TOL);np.testing.assert_allclose(b.sum(1),q,atol=TOL)
    ok=(nusers[0]>=10)&(nusers[1]>=10)&np.array(["UNKNOWN" not in v for v in levels])
    h0=np.divide(a,p[:,None],out=np.zeros_like(a),where=p[:,None]>EPS)
    h1=np.divide(b,q[:,None],out=np.zeros_like(b),where=q[:,None]>EPS)
    sw=np.where(ok,np.minimum(p,q),0.);alpha=float(sw.sum());retained=float(q[ok].sum())
    parent=np.array([v.rsplit(":",1)[0] for v in levels]);pb=np.zeros_like(a)
    for v in np.unique(parent[ok]):
        ix=(parent==v)&ok
        pb[ix]=a[ix].sum(0)/p[ix].sum()
    # Parent and child use exactly the same eligible native fine-cell roster.
    # Child vs parent evaluation uses identical shared fine-cell weights.
    for j,v in enumerate(levels):
        out["cell"].append(dict(**k,cell=v,status="supported" if ok[j] else "unsupported",
           reference_mass=p[j],target_mass=q[j],reference_observers=int(nusers[0][j]),target_observers=int(nusers[1][j]),
           shared_mass=sw[j],**{f"native_{l}":a[j,c] for c,l in enumerate(names)},
           **{f"target_{l}":b[j,c] for c,l in enumerate(names)}))
    # Full target bounds only for child transport, with unobserved support unrestricted.
    known=q[ok]@h0[ok];actual=b.sum(0)
    for c,l in enumerate(names):
        out["transport"].append(dict(**k,level=l,actual_target=float(actual[c]),actual_native=float(a.sum(0)[c]),
          supported_target_mass=retained,predicted_lower=float(known[c]),predicted_upper=float(known[c]+1-retained),
          residual_lower=float(actual[c]-known[c]-(1-retained)),residual_upper=float(actual[c]-known[c])))
    if alpha<=EPS:
        out["contrast"].append(dict(**k,status="no_common_support",shared_mass=alpha,supported_target_mass=retained))
        return
    w=sw/alpha
    target=w@h1;parent_pred=w@pb;child=w@h0
    for v in (target,parent_pred,child):np.testing.assert_allclose(v.sum(),1.,atol=TOL)
    ptv=float(.5*np.abs(target-parent_pred).sum());ctv=float(.5*np.abs(target-child).sum())
    pctv=float(w@(.5*np.abs(h1-pb).sum(1)));cctv=float(w@(.5*np.abs(h1-h0).sum(1)))
    assert ptv<=pctv+TOL and ctv<=cctv+TOL
    out["contrast"].append(dict(**k,status="descriptive",shared_mass=alpha,supported_target_mass=retained,
       parent_marginal_TV=ptv,child_marginal_TV=ctv,marginal_TV_gain=ptv-ctv,
       parent_conditional_TV=pctv,child_conditional_TV=cctv,conditional_TV_gain=pctv-cctv,
       **{f"parent_residual_{l}":float(target[c]-parent_pred[c]) for c,l in enumerate(names)},
       **{f"child_residual_{l}":float(target[c]-child[c]) for c,l in enumerate(names)}))

def compute(meta,arms,frames,users,bio,scale,panel,out):
    years=[pd.to_datetime(f.observed_on,format="mixed",errors="coerce",utc=True).dt.year.to_numpy(float) for f in frames]
    mask=[np.ones(len(y),bool) if panel=="all_years" else y==2019 for y in years]
    masses=[float(a["w"][m].sum()) for a,m in zip(arms,mask)]
    k=dict(meta,panel=panel,scale=scale)
    if min(masses)<=EPS:
        out["coverage"].append(dict(**k,arm="both",status="empty_arm",records=0,valid_mass=0.))
        return
    w=[a["w"]*m/s for a,m,s in zip(arms,mask,masses)]
    h=[f[scale].to_numpy(str) for f in frames]
    for arm,hh,ww,u,m in zip(("reference","target"),h,w,users,mask):
        v=float(ww[hh!="UNKNOWN"].sum())
        out["coverage"].append(dict(**k,arm=arm,status="coverage_ok" if v>=.9 else "coverage_below_90pct",
            records=int(m.sum()),valid_records=int((m&(hh!="UNKNOWN")).sum()),valid_mass=v))
        for l in BANDS:
            ix=(hh==l)&(ww>0)
            out["habitat_mass"].append(dict(**k,arm=arm,habitat=l,mass=float(ww[ix].sum()),records=int(ix.sum()),observers=int(len(np.unique(u[ix])))))
    biome=[f.biocode.to_numpy(str) for f in frames]
    b=[np.asarray(v,dtype=str) for v in bio]
    for name,pa in (("pooled",[np.full(len(v),"all") for v in h]),("biome",biome)):
        summarize(dict(**k,outcome="BIO4",parent=name),pa,h,bio,w,users,("low","middle","high"),out)
    for j,tr in enumerate(B.TRAITS):
        labs=[a["labels"][:,j] for a in arms]
        for name,pa in (("BIO4",b),("biome_BIO4",[combine(v,z) for v,z in zip(biome,b)])):
            summarize(dict(**k,outcome=tr,parent=name),pa,h,labs,w,users,("low","middle","high"),out)

def self_test():
    import tempfile,rasterio
    from rasterio.transform import from_origin
    np.testing.assert_array_equal(classify([111,122,30,20,40,50,90,0,255]),list(BANDS[:7])+["UNKNOWN","UNKNOWN"])
    with tempfile.TemporaryDirectory() as d:
        path=Path(d)/"test.tif";data=np.full((24,24),30,dtype=np.uint8);data[:,:12]=111
        data[0:5,0:5]=255
        with rasterio.open(path,"w",driver="GTiff",width=24,height=24,count=1,dtype="uint8",crs="EPSG:4326",transform=from_origin(0,24,1,1),nodata=255) as z:z.write(data,1)
        f=pd.DataFrame(dict(longitude=[7.5,11.5,12.5,18.5,2.5,30],latitude=[12.5,12.5,12.5,12.5,21.5,12.5]))
        v,inside=sample_local(path,f)
        assert v[0].tolist()==["CLOSED_FOREST","CLOSED_FOREST","HERBACEOUS","HERBACEOUS","UNKNOWN","UNKNOWN"]
        assert v[1].tolist()==["CLOSED_FOREST","FOREST_EDGE","OPEN_EDGE","HERBACEOUS","UNKNOWN","UNKNOWN"]
        assert v[2][1:3].tolist()==["FOREST_EDGE","OPEN_EDGE"] and not inside[-1]
    # Exact composition explanation: each habitat has an invariant label distribution,
    # but the marginal composition differs. Equal fine weights prevent cohort drift.
    h0=np.array(["HERBACEOUS"]*100+["CLOSED_FOREST"]*100)
    h1=np.array(["HERBACEOUS"]*150+["CLOSED_FOREST"]*50)
    out={k:[] for k in ("cell","contrast","transport")}
    summarize({},[np.full(200,"all")]*2,[h0,h1],[(h0=="CLOSED_FOREST").astype(int),(h1=="CLOSED_FOREST").astype(int)],
              [np.full(200,.005)]*2,[np.arange(200),np.arange(200)+200],("low","middle","high"),out)
    r=out["contrast"][0]
    np.testing.assert_allclose([r["shared_mass"],r["child_marginal_TV"],r["child_conditional_TV"]],[.75,0,0],atol=TOL)
    assert r["parent_conditional_TV"]>0
    rng=np.random.default_rng(42);n=960
    frames=[];arms=[];u=[];bio=[]
    for j in range(2):
        f=pd.DataFrame(dict(observed_on=np.where(np.arange(n)%2,"2019-06-01","2020-06-01"),
            habitat_3x3=np.resize(np.array(BANDS),n),biocode=np.where(np.arange(n)%2,"B4","B5")))
        frames.append(f);arms.append(dict(w=np.full(n,1/n),labels=rng.integers(0,3,(n,3))))
        u.append(np.arange(n)+n*j);bio.append(rng.integers(0,3,n))
    result={k:[] for k in ("coverage","habitat_mass","cell","contrast","transport")}
    for panel in ("all_years","2019"):compute(dict(scale="all"),arms,frames,u,bio,"habitat_3x3",panel,result)
    assert len(result["contrast"])==16 and len(result["transport"])==48 and len(result["coverage"])==4
    for r in result["transport"]:np.testing.assert_allclose(r["predicted_upper"]-r["predicted_lower"],1-r["supported_target_mass"],atol=TOL)
    print("PASS class codes, neighborhood sampling, support, transport and both full compute panels",flush=True)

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
        for scale in SCALES:
            for panel in ("all_years","2019"):
                compute(key,arms,(frame0,frame1),(u0,u1),bio,scale,panel,out)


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
    path,lc=prepared()
    total=0;out={k:[] for k in ("coverage","habitat_mass","cell","contrast","transport","replay","eco_coverage")};replays=[]
    for sp,g in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,_,x,t=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
        assert (len(sn),len(si))=={"Cirsium arvense":(45875,40577),"Cirsium vulgare":(30560,44077)}[sp]
        sn,si=sn.copy(),si.copy()
        for f in (sn,si):
            f["ecocode"],f["biocode"],f["eco_status"]=E.assign(f,eco)
            vals,inside=sample_local(path,f)
            for s,v in zip(SCALES,vals):f[s]=v
            row=dict(species=sp,range_state=f.range_state.iloc[0],records=len(f),
                     unique_eco=int((f.eco_status=="unique").sum()),inside_raster=int(inside.sum()),
                     valid_point=int(f.habitat_point.ne("UNKNOWN").sum()),valid_3x3=int(f.habitat_3x3.ne("UNKNOWN").sum()),valid_9x9=int(f.habitat_9x9.ne("UNKNOWN").sum()))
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
    receipt=dict(status="COMPLETE_FOREST_EDGE_CONTEXT",source=total,rows={k:len(v) for k,v in tabs.items()},
        source_receipt=source,lc100_receipt=lc,max_replay=float(tabs["replay"].max_abs_error.max()),
        aggregate_only=True,no_regional_eligibility_filter=True,competition_measured=False,edge_field_validated=False,area_opportunity_tested=False)
    (OUT/"receipt.json").write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n")
    print(json.dumps(receipt,indent=2),flush=True)
if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    elif "--prepare" in sys.argv:prepare()
    else:main()
