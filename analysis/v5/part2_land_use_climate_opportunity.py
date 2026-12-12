"""Test whether native joint climate/landscape use transfers beyond biome opportunity."""
import hashlib,json,sys,shutil
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
from analysis.v5 import part2_biome_climate_availability as P
D,E,A,N,T,G,U=P.D,P.E,P.A,P.N,P.T,P.G,P.U
OUT=A.ROOT/"part2_land_use_climate_opportunity"
TEMP=A.ROOT/"temp"/"land_use"
CROP="https://glad.geog.umd.edu/Potapov/Global_Crop/Data/Global_cropland_3km_2019.tif"
BUILT="https://jeodpp.jrc.ec.europa.eu/ftp/jrc-opendata/GHSL/GHS_BUILT_S_GLOBE_R2023A/GHS_BUILT_S_E2020_GLOBE_R2023A_54009_1000/V1-0/GHS_BUILT_S_E2020_GLOBE_R2023A_54009_1000_V1_0.zip"
SHA293="1d7fda3b69c20644d3429d70cfadf85ecc545cdec2495b6d29e2969e4a36c470"
CLASSES=("C0U0","C0U1","C1U0","C1U1","UNKNOWN")
MODELS=("opportunity","climate_use","landscape_use","joint_use")
EPS,TOL=P.EPS,P.TOL

def download(url,path,limit):
    import requests
    h=hashlib.sha256();n=0
    with requests.get(url,stream=True,timeout=(30,180)) as r:
        r.raise_for_status()
        with path.open("wb") as f:
            for c in r.iter_content(1024*1024):
                n+=len(c);assert n<=limit
                h.update(c);f.write(c)
        final=r.url
    assert n>10000
    return dict(url=url,final_url=final,bytes=n,sha256=h.hexdigest())

def aggregate(path,kind):
    import rasterio
    from rasterio.warp import reproject,Resampling
    from rasterio.transform import from_origin
    with rasterio.open(path) as s:
        assert s.count==1 and s.crs is not None
        if kind=="crop":
            assert s.crs.to_epsg()==4326 and np.allclose(s.res,[.025,.025],atol=1e-6)
            scale=100.
        else:
            assert s.crs.is_projected and np.allclose(s.res,[1000,1000],atol=.1)
            assert s.nodata==4294967295
            scale=1e6
        # Check actual raster values across every block, excluding metadata nodata.
        low=np.inf;high=-np.inf;valid=0
        for _,win in s.block_windows(1):
            a=s.read(1,window=win,masked=True).compressed()
            if a.size:
                low=min(low,float(a.min()));high=max(high,float(a.max()));valid+=a.size
        assert valid>0 and 0<=low<=high<=scale
        v=np.full((360,720),np.nan,dtype=np.float32)
        with rasterio.Env(CHECK_WITH_INVERT_PROJ="YES",GDAL_CACHEMAX=256*1024*1024):
            reproject(source=rasterio.band(s,1),destination=v,src_transform=s.transform,src_crs=s.crs,
                src_nodata=s.nodata,dst_transform=from_origin(-180,90,.5,.5),dst_crs="EPSG:4326",
                dst_nodata=np.nan,resampling=Resampling.average,num_threads=2,warp_mem_limit=256)
        v=v.astype(float)/scale
        ok=np.isfinite(v);assert ok.sum()>10000 and v[ok].min()>=-TOL and v[ok].max()<=1+TOL
        return v,dict(crs=str(s.crs),shape=[s.height,s.width],resolution=list(s.res),nodata=s.nodata,
            dtype=s.dtypes[0],valid_source_pixels=int(valid),raw_range=[low,high],
            valid_grid_cells=int(ok.sum()),aggregated_range=[float(v[ok].min()),float(v[ok].max())],
            transform=list(s.transform),unit_divisor=scale)

def prepare():
    TEMP.mkdir(parents=True,exist_ok=True)
    crop=TEMP/"crop.tif";built=TEMP/"built.zip";tif=TEMP/"built.tif"
    rec={"crop":download(CROP,crop,400_000_000),"built":download(BUILT,built,600_000_000)}
    with ZipFile(built) as z:
        assert z.testzip() is None
        names=[n for n in z.namelist() if n.lower().endswith(".tif")]
        assert len(names)==1 and "GHS_BUILT_S_E2020" in names[0]
        info=z.getinfo(names[0]);assert info.file_size<5_000_000_000
        with z.open(info) as src,tif.open("wb") as dst:shutil.copyfileobj(src,dst)
        rec["built"]["member"]=names[0];rec["built"]["member_crc32"]=f"{info.CRC:08x}"
    c,cr=aggregate(crop,"crop");b,br=aggregate(tif,"built")
    rec["crop"]["raster"]=cr;rec["built"]["raster"]=br
    # Hash the numerical analysis input, not just the downloaded archive.
    np.savez_compressed(TEMP/"grid.npz",crop=c,built=b)
    rec["grid_sha256"]=hashlib.sha256((TEMP/"grid.npz").read_bytes()).hexdigest()
    rec["joint_valid_cells"]=int((np.isfinite(c)&np.isfinite(b)).sum())
    assert rec["joint_valid_cells"]>10000
    (TEMP/"source_receipt.json").write_text(json.dumps(rec,indent=2,allow_nan=False)+"\n")
    print(json.dumps(rec),flush=True)

def labels(c,b):
    out=np.full(len(c),"UNKNOWN",dtype="U7");ok=np.isfinite(c)&np.isfinite(b)
    for i in (0,1):
        for j in (0,1):
            k=ok&((c>=.20)==bool(i))&((b>=.01)==bool(j));out[k]=f"C{i}U{j}"
    return out

def assign(frame,grids):
    lat=frame.latitude.to_numpy(float);lon=(frame.longitude.to_numpy(float)+180)%360-180
    row=np.clip(np.floor((90-lat)*2).astype(int),0,359);col=np.clip(np.floor((lon+180)*2).astype(int),0,719)
    return labels(grids[0][row,col],grids[1][row,col])

def joint_models(pn,bn,ph,bh,bi,mask,p_mass,b_mass,i_mass):
    # All input climate distributions are normalized BEFORE truncation.
    # The class masses are from full parent biome, not from the recipient's observed classes.
    assert min(p_mass,b_mass,i_mass)>0
    a=bi*i_mass*mask
    n=np.divide(pn,bn,out=np.zeros_like(bn),where=mask)
    h=np.divide(ph,bh,out=np.zeros_like(bh),where=mask)
    return (a,a*n,a*(p_mass/b_mass),a*h*(p_mass/b_mass))

def fit_class(meta,h,x,u,w,bb,extent,parent_mask,pn,bn,out):
    i,j=[np.flatnonzero(f==h) for f in meta.pop("_labels")]
    # weights and background area weights are normalized over the whole parent biome.
    outrow=dict(**meta,landscape=h,reference_records=len(i),target_records=len(j),
        reference_observers=len(np.unique(u[0][i])),target_observers=len(np.unique(u[1][j])),
        reference_occurrence_mass=float(w[0][i].sum()),target_occurrence_mass=float(w[1][j].sum()))
    a,b=bb
    h0=a[a.landscape.eq(h)];h1=b[b.landscape.eq(h)]
    bm0=float(h0._area_weight.sum()/a._area_weight.sum());bm1=float(h1._area_weight.sum()/b._area_weight.sum())
    outrow.update(reference_background_points=len(h0),target_background_points=len(h1),
                  reference_background_mass=bm0,target_background_mass=bm1)
    def fail(s,**kw):
        out.append(dict(**outrow,status=s,**kw));return None
    if h=="UNKNOWN":return fail("unknown_landscape")
    if min(len(i),len(j))<D.MIN_ESS or min(outrow["reference_observers"],outrow["target_observers"])<D.MIN_OBS_ESS:
        return fail("insufficient_occurrences")
    if min(len(h0),len(h1))<D.MIN_BG:return fail("insufficient_background")
    L0=D.Lattice(x[0][i],w[0][i],extent);L1=D.Lattice(x[1][j],w[1][j],extent)
    B0=D.Lattice(h0[["pc0","pc1","pc2"]].to_numpy(float),h0._area_weight.to_numpy(float),extent).p
    B1=D.Lattice(h1[["pc0","pc1","pc2"]].to_numpy(float),h1._area_weight.to_numpy(float),extent).p
    mask,_,_,_=D.analog(B0,B1);mask &= parent_mask
    m0=float((L0.p*mask).sum());m1=float((L1.p*mask).sum())
    outrow.update(reference_analogue_fraction=m0,target_analogue_fraction=m1,analogue_cells=int(mask.sum()))
    if min(m0,m1)<=EPS:return fail("insufficient_analogue_mass")
    v0=D.C.adjoint(L0,mask.astype(float));v1=D.C.adjoint(L1,mask.astype(float))
    P.check([L0.w@v0,L1.w@v1],[m0,m1])
    e0=D.effective(L0.w*v0/m0,u[0][i]);e1=D.effective(L1.w*v1/m1,u[1][j])
    outrow.update(reference_record_ESS=e0[0],reference_observer_ESS=e0[1],target_record_ESS=e1[0],target_observer_ESS=e1[1])
    if not(D.adequate(e0) and D.adequate(e1)):return fail("insufficient_analogue_ESS")
    q=L1.p*mask*outrow["target_occurrence_mass"]
    pred=joint_models(pn,bn,L0.p,B0,B1,mask,outrow["reference_occurrence_mass"],bm0,bm1)
    if min(v.sum() for v in pred)<=EPS:return fail("insufficient_model_mass")
    out.append(dict(**outrow,status="descriptive",target_retained_within_biome=float(q.sum())))
    return q,pred

def parent(meta,e,u,w,obs0,obs1,a,b,extent,P0,P1,B0,B1,global_mask,prev,out,classes,biomes):
    habitat=meta["biome"];tmp=[]
    m={k:v for k,v in meta.items() if k!="biome"}
    old=P.compare_biome(m,habitat,e,u,*w,obs0,obs1,a,b,extent,P0,P1,B0,B1,global_mask,tmp)
    t=tmp[0];assert t["status"]==prev.status,(meta,t["status"],prev.status)
    err=0.
    for k in ("reference_occurrence_mass","target_occurrence_mass","reference_background_points","target_background_points"):
        err=max(err,abs(float(t[k])-float(prev[k])))
    if old is None:
        biomes.append(dict(**meta,status="parent_unsupported",parent_status=t["status"],max_parent_replay=err))
        for h in CLASSES:out.append(dict(**meta,landscape=h,status="parent_unsupported"))
        return None
    for k in ("target_retained_mass","target_opportunity_TV","biome_native_use_TV","reference_analogue_fraction","target_analogue_fraction"):
        err=max(err,abs(float(t[k])-float(prev[k])))
    assert err<TOL
    xx=(e[0][obs0],e[1][obs1]);uu=(u[0][obs0],u[1][obs1])
    ww=(D.normalize(w[0][obs0]),D.normalize(w[1][obs1]))
    L0=D.Lattice(xx[0],ww[0],extent);L1=D.Lattice(xx[1],ww[1],extent)
    bn=D.Lattice(a[["pc0","pc1","pc2"]].to_numpy(float),a._area_weight.to_numpy(float),extent).p
    bi=D.Lattice(b[["pc0","pc1","pc2"]].to_numpy(float),b._area_weight.to_numpy(float),extent).p
    mask,_,_,_=D.analog(bn,bi);mask &= global_mask
    fits=[];roster=[]
    for h in CLASSES:
        z=fit_class(dict(**meta,_labels=(classes[0][obs0],classes[1][obs1])),h,xx,uu,ww,(a,b),extent,mask,L0.p,bn,out)
        if z is not None:fits.append(z);roster.append(h)
    row=dict(**meta,parent_status=t["status"],max_parent_replay=err,parent_target_retained_mass=t["target_retained_mass"],supported_classes=len(fits))
    if not fits:
        biomes.append(dict(**row,status="no_supported_class",target_retained_mass=0.));return None
    q=[z[0] for z in fits];mass=sum(v.sum() for v in q);Q=sum(q)/mass
    assert np.max(sum(q)-L1.p)<TOL
    assert mass<=t["target_analogue_fraction"]+TOL
    q=[v/mass for v in q];pred=[]
    for k,name in enumerate(MODELS):
        ps=[z[1][k] for z in fits];s=sum(v.sum() for v in ps);ps=[v/s for v in ps];v=sum(ps)
        tv=D.tv(v,Q);joint=.5*sum(float(np.abs(a-b).sum()) for a,b in zip(ps,q))
        ctv=.5*sum(abs(float(a.sum()-b.sum())) for a,b in zip(ps,q))
        assert max(tv,ctv)<=joint+TOL
        row.update({name+"_climate_TV":tv,name+"_joint_TV":joint,name+"_class_TV":ctv})
        for h,p,qq in zip(roster,ps,q):
            out.append(dict(**meta,landscape=h,status="model_mass",model=name,
                predicted_class_mass=float(p.sum()),observed_class_mass=float(qq.sum())))
        pred.append(v)
    total=t["target_occurrence_mass"]*mass
    biomes.append(dict(**row,status="descriptive",target_retained_mass=total))
    return total,Q,pred

def evaluate(meta,frames,e,env,wn,wi,prior,d1,out,biomes,summary):
    u=tuple(f.user_id.astype(str).to_numpy() for f in frames)
    eco=tuple(f.biocode.to_numpy(str) for f in frames);lc=tuple(f.landscape.to_numpy(str) for f in frames)
    bn=env[env._range.eq("native")];bi=env[env._range.eq("introduced")]
    for bg in D.BACKGROUNDS:
        a=D.buffer(bn,wn) if bg=="buffer200km" else bn
        b=D.buffer(bi,wi) if bg=="buffer200km" else bi
        x,z=[f[["pc0","pc1","pc2"]].to_numpy(float) for f in (a,b)]
        extent=D.bounds(np.vstack((*e,x,z)))
        B0,B1=[D.Lattice(v,f._area_weight.to_numpy(float),extent).p for v,f in zip((x,z),(a,b))]
        mask,_,_,_=D.analog(B0,B1)
        for mode in U.MODES:
            mm=dict(**meta,background=bg,weight=mode);w=tuple(G.weight(v,mode) for v in u)
            P0,P1=[D.Lattice(v,ww,extent).p for v,ww in zip(e,w)]
            old=d1.loc[(meta["species"],bg,mode)]
            err=np.max(np.abs([D.tv(P0,P1)-old.raw_TV,D.tv(D.normalize(P0*mask),D.normalize(P1*mask))-old.analogue_raw_TV,
                D.tv(D.transfer(P0,B0,B1,mask),D.normalize(P1*mask))-old.native_to_target_availability_TV]))
            assert err<TOL
            q=np.zeros_like(P1);pred=[np.zeros_like(P1) for _ in MODELS];mass=0.;count=0;start=len(biomes)
            for h in P.BIOMES:
                i,j=[np.flatnonzero(v==h) for v in eco]
                v=parent(dict(**mm,biome=h),e,u,w,i,j,a[a.biocode.eq(h)],b[b.biocode.eq(h)],extent,P0,P1,B0,B1,mask,
                    prior.loc[(meta["species"],bg,mode,h)],out,lc,biomes)
                if v is not None:
                    m,t,p=v;mass+=m;count+=1;q+=m*t
                    for k,pp in enumerate(p):pred[k]+=m*pp
            assert np.max(q-P1)<TOL
            row=dict(**mm,status="descriptive" if mass>EPS else "no_supported_biome",target_retained_mass=mass,
                supported_biomes=count,max_D1_replay=float(err))
            if mass>EPS:
                for k,name in enumerate(MODELS):
                    v=D.tv(pred[k]/mass,q/mass);lo,hi=P.full_bounds(pred[k],P1,mass)
                    t=sum(r["target_retained_mass"]*r[name+"_climate_TV"] for r in biomes[start:] if r["status"]=="descriptive")/mass
                    assert v<=t+TOL
                    row.update({name+"_pooled_TV":v,name+"_conditional_TV":t,name+"_full_lower":lo,name+"_full_upper":hi})
            summary.append(row);print(mm,"landscape support",mass,"biomes",count,flush=True)

def self_test():
    a=np.array([.6,.4]);b=np.array([.3,.7]);p=np.array([.4,.6]);m=np.ones(2,bool)
    y=joint_models(a,a,p,p,b,m,.2,.2,.5)
    for x in y:P.check(x,b*.5)
    y=joint_models(a,a,p,p,b,m,.4,.2,.5)
    P.check(y[2],b);P.check(y[3],b)
    assert labels(np.array([.19,.2,.3,np.nan]),np.array([.01,0,.01,0])).tolist()==["C0U1","C1U0","C1U1","UNKNOWN"]
    # Sum of two classes: relative use changes predicted class mass without target occurrence input.
    a0=joint_models(a,a,p,p,b,m,.8,.2,.2)
    a1=joint_models(a,a,p,p,b,m,.2,.8,.8)
    P.check(a0[3].sum()/(a0[3].sum()+a1[3].sum()),.8)
    print("PASS fixed land-use labels and joint relative-use mass identity",flush=True)

def main():
    self_test();OUT.mkdir(parents=True,exist_ok=False);T.OUT=OUT
    rec=json.loads((TEMP/"source_receipt.json").read_text());f=TEMP/"grid.npz"
    assert hashlib.sha256(f.read_bytes()).hexdigest()==rec["grid_sha256"]
    with np.load(f) as z:grids=(z["crop"],z["built"])
    def read(name,sha,table):
        p=A.ROOT/"private"/name;assert hashlib.sha256(p.read_bytes()).hexdigest()==sha
        with ZipFile(p) as z:
            assert z.testzip() is None
            return pd.read_csv(z.open(table+".csv"),float_precision="round_trip")
    d1=read("jtnm_d1_reference.zip",P.SHA_D1,"comparisons").query('scale=="all" and comparison=="introduced_vs_native"').set_index(["species","background","weight"])
    prior=read("pr293_reference.zip",SHA293,"biomes").set_index(["species","background","weight","biome"])
    assert len(d1)==8 and len(prior)==120 and prior.index.is_unique
    eco,source=E.load_ecoregions();assert source["sha256"]==P.SHA_ECO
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


    out=[];biomes=[];summary=[];coverage=[];total=0
    for sp,g in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,_,x,t=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
        n,m=len(sn),len(si);total+=n+m
        assert (n,m)=={"Cirsium arvense":(45875,40577),"Cirsium vulgare":(30560,44077)}[sp]
        sn,si,env=sn.copy(),si.copy(),env.copy()
        for name,f in (("native_observed",sn),("introduced_observed",si),("background",env)):
            f["ecocode"],f["biocode"],f["eco_status"]=E.assign(f,eco);f["landscape"]=assign(f,grids)
            for h,k in f.landscape.value_counts().items():coverage.append(dict(species=sp,scope=name,landscape=h,records=int(k)))
        z,env=D.scale_annual(sn,si,env,x,t)
        evaluate(dict(species=sp),(sn,si),(z[:n],z[n:]),env,g[g.range_state.eq("native")],g[g.range_state.eq("introduced")],prior,d1,out,biomes,summary)
    assert total==161089 and len(biomes)==120 and len(summary)==8
    tabs={"classes":pd.DataFrame(out),"biomes":pd.DataFrame(biomes),"summary":pd.DataFrame(summary),"coverage":pd.DataFrame(coverage)}
    for k,d in tabs.items():
        assert not set(d)&{"obs_id","user_id","latitude","longitude","observed_on"}
        d.to_csv(OUT/(k+".csv"),index=False)
    receipt=dict(status="COMPLETE",source=total,aggregate_only=True,external_experiment=False,fitness_estimated=False,
        source_receipt=rec,biome_source=source,rows={k:len(v) for k,v in tabs.items()},
        max_parent_replay=float(tabs["biomes"].max_parent_replay.max()),max_D1_replay=float(tabs["summary"].max_D1_replay.max()))
    (OUT/"receipt.json").write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n")
    print(json.dumps(receipt),flush=True)
if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    elif "--prepare" in sys.argv:prepare()
    else:main()
