"""TerraClimate climatological water environment and calibrated annual occupancy."""
import hashlib,json,sys,re,time
from pathlib import Path
from zipfile import ZipFile
from html.parser import HTMLParser
from urllib.parse import urljoin,urlsplit,urlunsplit
from xml.etree import ElementTree as ET
import numpy as np
import pandas as pd
from analysis.v5 import part2_seasonal_opportunity_transfer as S
P,D,E,A,N,T,G,U,M=S.P,S.D,S.E,S.A,S.N,S.T,S.G,S.U,S.M
OUT=A.ROOT/"part2_water_climate_opportunity"
TEMP=A.ROOT/"temp"/"water_opportunity"
HOME="https://www.climatologylab.org/terraclimate.html"
HOSTS={"thredds.northwestknowledge.net","tds-proxy.nkn.uidaho.edu"}
MODELS=("area","annual","water","water_calibrated")
CONTEXTS=S.CONTEXTS
TOL,EPS=S.TOL,S.EPS
SHA293=S.SHA293
PERIOD="19812010"
VARS=("def","soil")
PINNED={"def":"0212a7d2d4b8e3e03ed2001b6031f0c98788d043deeda1fa67033cdcc72ab0be",
        "soil":"2d66f1de6876c1f165e5bd6a9e1cc9e3a657c5d473216c196bb10f2da11f79e7"}

class Links(HTMLParser):
    def __init__(self):super().__init__();self.href=None;self.label=[];self.links=[]
    def handle_starttag(self,tag,attrs):
        if tag=="a":self.href=dict(attrs).get("href");self.label=[]
    def handle_data(self,data):
        if self.href is not None:self.label.append(data)
    def handle_endtag(self,tag):
        if tag=="a" and self.href is not None:
            self.links.append((self.href," ".join(self.label)));self.href=None;self.label=[]

def official_catalog(session):
    r=session.get(HOME,timeout=(25,90));r.raise_for_status()
    home_sha=hashlib.sha256(r.content).hexdigest()
    p=Links();p.feed(r.text)
    links=[]
    for href,label in p.links:
        u=urljoin(r.url,href);v=urlsplit(u)
        if v.hostname in HOSTS and "/thredds/catalog/" in v.path and ("climatolog" in label.lower() or "climatology" in v.path.lower()):
            if "climatolog" in label.lower() and "scenario" not in label.lower():links.append(u)
    assert links,"official climatology catalogue link not found"
    candidates=[]
    for u in dict.fromkeys(links):
        v=urlsplit(u)
        if v.path.endswith("catalog.html"):v=v._replace(path=v.path[:-4]+"xml")
        if v.path.endswith("catalog.xml"):
            # Try secure equivalent of producer's link, then exact published link.
            if v.scheme=="http":candidates.append(urlunsplit(v._replace(scheme="https",netloc=v.hostname)))
            candidates.append(urlunsplit(v))
    errors=[]
    for u in dict.fromkeys(candidates):
        try:
            z=session.get(u,timeout=(25,90));z.raise_for_status()
            assert urlsplit(z.url).hostname in HOSTS
            doc=ET.fromstring(z.content)
            assert doc.tag.split("}")[-1]=="catalog"
            entries={}
            for e in doc.iter():
                if e.tag.split("}")[-1]!="dataset":continue
                path=e.attrib.get("urlPath","")
                m=re.fullmatch(r"TerraClimate_?19812010_(def|soil)\.nc",Path(path).name,re.I)
                if not m:continue
                v=m.group(1).lower()
                assert ".." not in Path(path).parts and not path.startswith("/")
                assert v not in entries or entries[v]==path
                entries[v]=path
            assert set(entries)==set(VARS),("catalogue lacks unique requested layers",entries)
            origin=urlsplit(z.url)
            # THREDDS HTTPServer base must be declared by the catalogue.
            services=[e.attrib.get("base","") for e in doc.iter() if e.tag.split("}")[-1]=="service" and e.attrib.get("serviceType","").lower()=="httpserver"]
            services=sorted(set(s for s in services if s.startswith("/thredds/fileServer/")))
            assert len(services)==1,("missing or ambiguous HTTPServer service",services)
            base=urlunsplit((origin.scheme,origin.netloc,services[0],"",""))
            return dict(home=HOME,home_sha256=home_sha,producer_links=links,catalog_url=z.url,
                        catalog_sha256=hashlib.sha256(z.content).hexdigest(),catalog_name=doc.attrib.get("name",""),
                        period="1981-2010",entries={k:urljoin(base,entries[k]) for k in VARS})
        except Exception as e:errors.append(f"{u}: {type(e).__name__}: {str(e)[:300]}")
    raise RuntimeError("TERRACLIMATE_OFFICIAL_CATALOGUE_GATE: "+"; ".join(errors))

def retrieve(session,url,path):
    assert urlsplit(url).hostname in HOSTS
    digest=hashlib.sha256();n=0;started=time.monotonic()
    tmp=path.with_suffix(".nc.part")
    try:
        with session.get(url,stream=True,timeout=(40,180),headers={"Accept-Encoding":"identity"}) as r:
            r.raise_for_status()
            assert urlsplit(r.url).hostname in HOSTS
            with tmp.open("wb") as f:
                for chunk in r.iter_content(1<<20):
                    if not chunk:continue
                    n+=len(chunk);assert n<3_000_000_000 and time.monotonic()-started<1800,"source download budget"
                    digest.update(chunk);f.write(chunk)
            if r.headers.get("Content-Length") and r.headers.get("Content-Encoding","identity")=="identity":
                assert n==int(r.headers["Content-Length"])
            final=r.url;modified=r.headers.get("Last-Modified");etag=r.headers.get("ETag")
        assert n>1000000
        tmp.replace(path)
        return dict(url=url,final_url=final,bytes=n,sha256=digest.hexdigest(),last_modified=modified,etag=etag)
    finally:tmp.unlink(missing_ok=True)

def inspect(ds,key):
    from netCDF4 import num2date
    assert key in ds.variables
    v=ds[key]
    assert len(v.dimensions)==3
    dims=list(v.dimensions)
    def one(names):
        q=[k for k in dims if k.lower() in names]
        assert len(q)==1,(key,dims,names)
        return q[0]
    t,y,x=one(("time","month")),one(("lat","latitude")),one(("lon","longitude"))
    coords=[]
    for a in (t,y,x):
        z=np.ma.asarray(ds[a][:]).astype(float)
        assert not np.ma.getmaskarray(z).any() and np.isfinite(z).all()
        coords.append(np.asarray(z))
    tt,lat,lon=coords
    assert len(tt)==12
    units=str(getattr(ds[t],"units",""))
    if "since" in units.lower():
        dates=num2date(tt,units,calendar=str(getattr(ds[t],"calendar","standard")))
        mm=[int(d.month) for d in dates]
    else:
        assert np.array_equal(tt,np.arange(1,13)) or np.array_equal(tt,np.arange(12))
        mm=(tt+(1 if tt.min()==0 else 0)).astype(int).tolist()
    assert sorted(mm)==list(range(1,13))
    assert str(v.units).strip().lower() in ("mm","millimeter","millimeters","millimetre","millimetres"),(key,v.units)
    for c in (lat,lon):
        delta=np.diff(c);assert len(c)>1000 and (np.all(delta>0) or np.all(delta<0))
        np.testing.assert_allclose(delta,delta[0],atol=2e-5,rtol=0)
        assert .02<=abs(delta[0])<=.06
    assert lat.min()>=-90 and lat.max()<=90 and lat.max()>80 and lat.min()<-50
    assert lon.min()>=-180 and lon.max()<=360 and lon.max()-lon.min()>359
    assert len(np.unique(np.round((lon+180)%360,5)))==len(lon)
    rec=dict(dimensions=dims,shape=list(v.shape),units=str(v.units),dtype=str(v.dtype),
             time_units=units,months=mm,lat_range=[float(lat.min()),float(lat.max())],
             lon_range=[float(lon.min()),float(lon.max())],
             lat_step=float(lat[1]-lat[0]),lon_step=float(lon[1]-lon[0]),
             variable_attributes={k:str(v.getncattr(k)) for k in v.ncattrs()},
             global_attributes={k:str(ds.getncattr(k)) for k in ds.ncattrs()})
    return v,(dims.index(t),dims.index(y),dims.index(x)),lat,lon,mm,rec

def slab(v,order,a,b):
    idx=[slice(None)]*3;idx[order[1]]=slice(a,b)
    arr=np.ma.asarray(v[tuple(idx)]).astype(np.float64).filled(np.nan)
    arr=np.transpose(arr,order)
    assert arr.shape[0]==12
    return arr

def accumulate(lat,lon,deficit,storage,acc):
    # Identical valid source-pixel roster; spherical-area weights, no imputation.
    assert deficit.shape==storage.shape==(len(lat),len(lon))
    good=np.isfinite(deficit)&np.isfinite(storage)
    j=np.clip(np.floor((90-lat)*2).astype(int),0,359)
    k=np.clip(np.floor(((lon+180)%360)*2).astype(int),0,719)
    ids=(j[:,None]*720+k[None,:])[good]
    w=np.broadcast_to(np.cos(np.deg2rad(lat))[:,None],good.shape)[good]
    acc[0]+=np.bincount(ids,weights=w,minlength=360*720)
    acc[1]+=np.bincount(ids,weights=w*deficit[good],minlength=360*720)
    acc[2]+=np.bincount(ids,weights=w*storage[good],minlength=360*720)
    return int(good.sum())

def source_grid(paths,rec):
    from netCDF4 import Dataset
    with Dataset(paths["def"]) as a,Dataset(paths["soil"]) as b:
        aa=inspect(a,"def");bb=inspect(b,"soil")
        v0,o0,lat,lon,mm,m0=aa;v1,o1,lat1,lon1,mm1,m1=bb
        np.testing.assert_array_equal(lat,lat1);np.testing.assert_array_equal(lon,lon1)
        assert sorted(mm)==sorted(mm1)
        rec["layers"]["def"].update(m0);rec["layers"]["soil"].update(m1)
        assert m0["variable_attributes"].get("version")==m1["variable_attributes"].get("version")=="v1.1"
        assert all("1981-2010" in m["global_attributes"].get("summary","") for m in (m0,m1))
        acc=np.zeros((3,360*720));count=0
        monthly=np.zeros((2,12),dtype=np.int64);both_month=np.zeros(12,dtype=np.int64)
        all_months=np.zeros(2,dtype=np.int64);joint_count=0
        # Match months explicitly even though sum/min is invariant to their order.
        month0=np.argsort(mm);month1=np.argsort(mm1)
        # Independent raw-encoding vs auto-decoding audit at fixed latitude slabs.
        decode_checks=[]
        low=np.full(2,np.inf);high=np.full(2,-np.inf);valid=np.zeros(2,dtype=np.int64)
        for start in range(0,len(lat),96):
            end=min(len(lat),start+96)
            u=slab(v0,o0,start,end)[month0];v=slab(v1,o1,start,end)[month1]
            um=np.isfinite(u);vm=np.isfinite(v)
            monthly[0]+=um.sum(axis=(1,2));monthly[1]+=vm.sum(axis=(1,2))
            both_month+=(um&vm).sum(axis=(1,2))
            ua=um.all(axis=0);va=vm.all(axis=0)
            all_months+=np.array([ua.sum(),va.sum()],dtype=np.int64)
            joint_count+=int((ua&va).sum())
            if start in (0,96,192,960,1920,2880,3840):
                for key,var,order,auto,mord in (("def",v0,o0,u,month0),("soil",v1,o1,v,month1)):
                    # Probe the complete spatial slab with the variable's original encoding.
                    # netCDF4 default mask+scale must match explicit fill/scale/offset decoding.
                    ix=[slice(None)]*3;ix[order[1]]=slice(start,end)
                    var.set_auto_maskandscale(False)
                    try:raw=np.transpose(np.asarray(var[tuple(ix)]),order)[mord]
                    finally:var.set_auto_maskandscale(True)
                    mask=np.zeros(raw.shape,bool)
                    for k in ("_FillValue","missing_value"):
                        if k in var.ncattrs():
                            for val in np.atleast_1d(var.getncattr(k)):mask|=raw==val
                    rawfinite=np.isfinite(raw)&~mask
                    decoded=raw.astype(float)*float(getattr(var,"scale_factor",1.))+float(getattr(var,"add_offset",0.))
                    finite=np.isfinite(auto)
                    common=finite&rawfinite
                    err=float(np.max(np.abs(auto[common]-decoded[common]))) if common.any() else 0.
                    decode_checks.append(dict(variable=key,slab=start,raw_valid=int(rawfinite.sum()),auto_valid=int(finite.sum()),
                         mask_mismatch=int((rawfinite!=finite).sum()),max_decoded_error=err))
                    assert err<=.001,"CF scale decoding disagreement"
            for j,x in enumerate((u,v)):
                ok=np.isfinite(x)
                if ok.any():
                    lo=float(x[ok].min());hi=float(x[ok].max())
                    assert 0<=lo<=hi<=10000,(j,lo,hi)
                    low[j]=min(low[j],lo);high[j]=max(high[j],hi);valid[j]+=int(ok.sum())
            # Require both variables complete in all twelve months per source pixel.
            d=np.sum(u,axis=0);s=np.min(v,axis=0)
            count+=accumulate(lat[start:end],lon,d,s,acc)
        good=acc[0]>0
        # Always write diagnostic counts before the unchanged readiness gates.
        rec.update(source_pixel_total=int(len(lat)*len(lon)),
            monthly_valid_pixels={k:monthly[j].tolist() for j,k in enumerate(VARS)},
            monthly_joint_valid_pixels=both_month.tolist(),
            all_month_valid_pixels={k:int(all_months[j]) for j,k in enumerate(VARS)},
            joint_complete_source_pixels=int(count),independent_joint_complete_pixels=int(joint_count),
            joint_grid_valid_cells=int(good.sum()),raw_decoding_checks=decode_checks)
        assert count==joint_count,"aggregation and independent joint mask counts disagree"
        assert count>100000, f"GLOBAL_JOINT_MONTH_COVERAGE: {count} complete pixels; minimum >100000"
        assert good.sum()>10000, f"GLOBAL_COARSE_GRID_COVERAGE: {int(good.sum())} cells; minimum >10000"
        grids=[np.divide(acc[j],acc[0],out=np.full(360*720,np.nan),where=good).reshape(360,720) for j in (1,2)]
        assert np.array_equal(np.isfinite(grids[0]),np.isfinite(grids[1]))
        for j,k in enumerate(VARS):
            rec["layers"][k].update(decoded_monthly_range=[float(low[j]),float(high[j])],valid_month_pixels=int(valid[j]))
        rec.update(joint_complete_source_pixels=count,joint_grid_valid_cells=int(good.sum()),
                   aggregation="source-pixel 12-month sum(def) / min(soil); common complete pixels; cos(latitude) weighted 0.5-degree mean",
                   grid_ranges=[[float(np.nanmin(v)),float(np.nanmax(v))] for v in grids])
        return grids

def prepare():
    import requests
    TEMP.mkdir(parents=True,exist_ok=True)
    rec=dict(status="SOURCE_NOT_READY",product="TerraClimate producer-linked official climatology",period="1981-2010")
    try:
        with requests.Session() as session:
            rec.update(official_catalog(session))
            rec["layers"]={};paths={}
            for k in VARS:
                paths[k]=TEMP/(k+".nc")
                rec["layers"][k]=retrieve(session,rec["entries"][k],paths[k])
                assert rec["layers"][k]["sha256"]==PINNED[k], ("SOURCE_BYTES_CHANGED",k)
            d,s=source_grid(paths,rec)
        np.savez_compressed(TEMP/"water_grid.npz",deficit=d,storage=s)
        rec["grid_sha256"]=hashlib.sha256((TEMP/"water_grid.npz").read_bytes()).hexdigest()
        rec["status"]="SOURCE_READY"
    except Exception as e:
        rec["error_type"]=type(e).__name__;rec["error"]=str(e)[:2000]
        raise
    finally:
        (TEMP/"source_receipt.json").write_text(json.dumps(rec,indent=2,allow_nan=False)+"\n")
        print(json.dumps(rec,indent=2),flush=True)
        for k in VARS:(TEMP/(k+".nc")).unlink(missing_ok=True)

def assign(frame,grids):
    lat=frame.latitude.to_numpy(float);lon=frame.longitude.to_numpy(float)
    good=np.isfinite(lat)&np.isfinite(lon)&(abs(lat)<=90)&(abs(lon)<=180)
    out=np.full((len(frame),2),np.nan)
    row=np.clip(np.floor((90-lat[good])*2).astype(int),0,359)
    col=np.clip(np.floor(((lon[good]+180)%360)*2).astype(int),0,719)
    out[good]=np.column_stack([v[row,col] for v in grids])
    return out

def select(f,h,mode,area=False):
    return S.select(f,h,mode,area=area)

def compare(meta,frames):
    names=("native","target","native_area","target_area")
    row=dict(**meta,status="insufficient_complete_support")
    parts=[];base=[];valid=[]
    for name,f in zip(names,frames):
        r=float(f._w.sum());base.append(r)
        g=f.loc[f._valid].copy();v=float(g._w.sum());valid.append(v);parts.append(g)
        row.update({name+"_records":len(f),name+"_complete":len(g),name+"_global_mass":r,
                    name+"_complete_global_mass":v,name+"_complete_fraction":v/r if r>0 else np.nan})
        if "user_id" in f:row[name+"_complete_observers"]=int(g.user_id.nunique())
    n,i,a,b=parts
    if min(len(a),len(b))<D.MIN_BG:return row
    if min(len(n),len(i))<D.MIN_ESS or min(n.user_id.nunique(),i.user_id.nunique())<D.MIN_OBS_ESS:return row
    if min(valid)<=EPS:return row
    w=[D.normalize(f._w.to_numpy(float)) for f in parts]
    annual=[f[["pc0","pc1","pc2"]].to_numpy(float) for f in parts]
    water=[np.column_stack((f[["water0","water1"]].to_numpy(float),np.zeros(len(f)))) for f in parts]
    try:
        exa=S.extent(np.vstack(annual));exs=S.extent(np.vstack(water))
    except ValueError as e:
        if "lattice memory gate" not in str(e):raise
        row["status"]="lattice_memory_gate";return row
    AL=[D.Lattice(v,ww,exa) for v,ww in zip(annual,w)]
    SL=[D.Lattice(v,ww,exs) for v,ww in zip(water,w)]
    row.update(raw_annual_TV=D.tv(AL[0].p,AL[1].p),raw_water_TV=D.tv(SL[0].p,SL[1].p))
    # Use a genuinely two-dimensional water HDR, not the padded third-axis HDR.
    hA=S.hdr(AL[0].p)
    h2=S.hdr(SL[0].p.sum(axis=2))
    hW=np.broadcast_to(h2[:,:,None],SL[0].shape).astype(float)
    core=D.C.adjoint(AL[1],hA.astype(float))
    wh=[D.C.adjoint(L,hW) for L in SL]
    for name,ww,v,sl,f0 in zip(names,w,wh,SL,parts):
        mm=float(ww@v);P.check(mm,float(sl.p.sum(axis=2)[h2].sum()))
        row[name+"_native_water_HDR_mass"]=mm
        phys=f0[["water_def_mm","water_min_storage_mm"]].to_numpy(float)
        mu=ww@phys;va=ww@((phys-mu)**2)
        for j,k in enumerate(("deficit_mm","min_storage_mm")):
            row[name+"_"+k+"_mean"]=float(mu[j])
            row[name+"_"+k+"_variance"]=float(va[j])
    c=float(w[1]@core);P.check(c,float(AL[1].p[hA].sum()))
    row["target_annual_core_mass"]=c;row["target_annual_exterior_mass"]=1-c
    total=0.
    for name,ww in (("core",w[1]*core),("exterior",w[1]*(1-core))):
        mass0=float(ww.sum());v=float(ww@wh[1]);total+=v
        row[name+"_water_HDR_joint_mass"]=v
        if mass0>EPS:
            ef=D.effective(ww,i.user_id.astype(str).to_numpy())
            row[name+"_record_ESS"],row[name+"_observer_ESS"]=map(float,ef)
            if D.adequate(ef):row[name+"_water_HDR_conditional_mass"]=v/mass0
    P.check(total,row["target_native_water_HDR_mass"])
    sm,_,_,_=D.analog(SL[2].p,SL[3].p)
    if not sm.any():
        row["status"]="no_common_water_mass";return row
    site=[D.C.adjoint(L,sm.astype(float)) for L in SL]
    mass=np.array([ww@v for ww,v in zip(w,site)])
    for name,v,sl in zip(names,mass,SL):
        row[name+"_water_support_mass"]=float(v);P.check(v,float((sl.p*sm).sum()))
    if mass.min()<=EPS:
        row["status"]="no_common_water_mass";return row
    aa=[L.smooth(v)/m for L,v,m in zip(AL,site,mass)]
    for v in aa:P.check(v.sum(),1.)
    # Native water use; fit from native focal and area, never target focal water.
    r=np.divide(SL[0].p,SL[2].p,out=np.zeros_like(SL[0].p),where=sm)
    peak=float(r.max());row["max_water_relative_use"]=peak
    if not np.isfinite(peak) or peak<=EPS:
        row["status"]="no_native_water_use";return row
    sw=[D.C.adjoint(L,r/peak) for L in SL[2:]]
    for u,v in zip(sw,site[2:]):assert np.max(u-v)<TOL
    gm=[float(ww@v) for ww,v in zip(w[2:],sw)]
    row.update(native_area_water_weighted_mass=gm[0],target_area_water_weighted_mass=gm[1])
    if min(gm)<=EPS:
        row["status"]="no_water_weighted_area";return row
    cc=[L.smooth(v)/m for L,v,m in zip(AL[2:],sw,gm)]
    for v in cc:P.check(v.sum(),1.)
    p,q,b0,b1=aa;h0,h1=cc
    m0,_,_,_=D.analog(b0,b1);m1,_,_,_=D.analog(h0,h1);am=m0&m1
    row["annual_analogue_cells"]=int(am.sum())
    if not am.any():
        row["status"]="no_common_annual_mass";return row
    av=[D.C.adjoint(L,am.astype(float)) for L in AL]
    joint=np.array([ww@(u*v) for ww,u,v in zip(w,site,av)])
    for name,v,pp,m in zip(names,joint,aa,mass):
        row[name+"_joint_support_mass"]=float(v);P.check(v,m*float((pp*am).sum()))
    if joint.min()<=EPS:
        row["status"]="no_common_annual_mass";return row
    for j in (0,1):
        f=parts[j];ef=D.effective(w[j]*site[j]*av[j]/joint[j],f.user_id.astype(str).to_numpy())
        row[names[j]+"_joint_record_ESS"],row[names[j]+"_joint_observer_ESS"]=map(float,ef)
        if not D.adequate(ef):
            row["status"]="insufficient_joint_ESS";return row
    for j,name in enumerate(("native","target")):
        v=w[j+2]*sw[j]*av[j+2]
        s=float(v.sum());row[name+"_water_weighted_joint_mass"]=s
        if s<=EPS:
            row["status"]="no_water_weighted_joint_mass";return row
        row[name+"_water_weighted_background_ESS"]=float(s*s/(v@v))
        if row[name+"_water_weighted_background_ESS"]<D.MIN_ESS-TOL:
            row["status"]="insufficient_water_weighted_background_ESS";return row
    target=D.normalize(q*am);alpha=float(joint[1])
    assert np.max(alpha*target-AL[1].p)<TOL
    pred=[D.normalize(b1*am),D.transfer(p,b0,b1,am),D.normalize(h1*am),D.transfer(p,h0,h1,am)]
    # M3 exactly reconstructs native annual occupancy, without multiplying climate preference twice.
    cal=D.transfer(p,h0,h0,am)
    err=float(np.max(np.abs(cal-D.normalize(p*am))));assert err<TOL
    f=float(valid[1]/base[1])
    row.update(status="descriptive",native_calibration_max_error=err,
               target_retained_global_mass=float(valid[1]*alpha),target_retained_context_mass=f*alpha,
               raw_common_annual_TV=D.tv(D.normalize(p*am),target))
    for name,v in zip(MODELS,pred):
        row[name+"_TV"]=D.tv(v,target)
        lo,hi=P.full_bounds(alpha*v,AL[1].p,alpha)
        row[name+"_complete_full_lower"]=lo;row[name+"_complete_full_upper"]=hi
        row[name+"_original_lower"]=max(0.,f*lo-(1-f))
        row[name+"_original_upper"]=min(1.,f*hi+1-f)
    row["water_increment"]=row["annual_TV"]-row["water_calibrated_TV"]
    row["water_only_gain"]=row["area_TV"]-row["water_TV"]
    row["climate_increment_after_water"]=row["water_TV"]-row["water_calibrated_TV"]
    return row

def self_test():
    rng=np.random.default_rng(21);x=rng.normal(size=(240,3));s=rng.normal(size=(240,2))
    fs=[]
    for j in range(4):
        f=pd.DataFrame(x,columns=["pc0","pc1","pc2"]);f[["water0","water1"]]=s
        f[["water_def_mm","water_min_storage_mm"]]=np.exp(s)*100.
        f["_valid"]=True;f["_w"]=1/240
        if j<2:f["user_id"]=[f"{j}-{k}" for k in range(240)]
        fs.append(f)
    r=compare({},fs);assert r["status"]=="descriptive",r
    P.check([r[n+"_TV"] for n in MODELS],0.)
    P.check(r["core_water_HDR_joint_mass"]+r["exterior_water_HDR_joint_mass"],r["target_native_water_HDR_mass"])
    # Water-response calibration is exact even with strongly changed climate-water association.
    p=np.array([.3,.4,.3]);a=np.array([.6,.1,.3]);b=np.array([.15,.5,.35]);m=np.ones(3,bool)
    P.check(D.transfer(p,a,a,m),p)
    P.check(D.transfer(p,a,b,m),D.normalize(p*b/a))
    z=np.full((360,720),7.)
    f=pd.DataFrame(dict(latitude=[0,90,-90,np.nan],longitude=[180,-180,0,0]))
    q=assign(f,(z,z*2));P.check(q[:3],[[7,14]]*3);assert np.isnan(q[-1]).all()
    acc=np.zeros((3,360*720))
    n=accumulate(np.array([0.1,0.2]),np.array([0.1,0.2]),
        np.array([[2.,4.],[6.,np.nan]]),np.array([[8.,10.],[12.,14.]]),acc)
    assert n==3
    ww=np.cos(np.deg2rad([0.1,0.1,0.2]))
    P.check(acc[0].sum(),ww.sum())
    P.check(acc[1].sum(),ww@np.array([2.,4.,6.]))
    P.check(acc[2].sum(),ww@np.array([8.,10.,12.]))
    print("PASS fixed water grid assignment, paired source-pixel aggregation, equal-response reconstruction, native calibration",flush=True)

def main():
    self_test();OUT.mkdir(parents=True,exist_ok=False);T.OUT=OUT
    f=A.ROOT/"private/pr293_reference.zip";assert hashlib.sha256(f.read_bytes()).hexdigest()==SHA293
    with ZipFile(f) as z:
        assert z.testzip() is None
        old=pd.read_csv(z.open("summary.csv")).query('background=="full_WCVP"').set_index(["species","weight"])
        assert json.load(z.open("receipt.json"))["source"]==161089
    assert len(old)==4 and old.index.is_unique
    rec=json.loads((TEMP/"source_receipt.json").read_text())
    f=TEMP/"water_grid.npz";assert hashlib.sha256(f.read_bytes()).hexdigest()==rec["grid_sha256"]
    with np.load(f) as z:grids=(z["deficit"],z["storage"])
    eco,es=E.load_ecoregions();assert es["sha256"]==P.SHA_ECO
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

    out=[];coverage=[];replay=[];scales=[];total=0
    for sp,g in wild.groupby("taxon_name",sort=True):
        g=g.sort_values("obs_id",kind="stable").reset_index(drop=True)
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,_,x,t=T.cohort(sp,g,env,ref_ids);n,m=len(sn),len(si);total+=n+m
        assert (n,m)=={"Cirsium arvense":(45875,40577),"Cirsium vulgare":(30560,44077)}[sp]
        e,env=D.scale_annual(sn,si,env,x,t)
        raw=sn[list(A.AXES)].to_numpy(float);mu=raw.mean(0);sd=raw.std(0)
        _,_,V=np.linalg.svd(x,full_matrices=False);sc=(x@V[:3].T).std(0)
        g[["pc0","pc1","pc2"]]=((g[list(A.AXES)].to_numpy(float)-mu)/sd)@V[:3].T/sc
        j0=pd.Index(g.obs_id).get_indexer(sn.obs_id);j1=pd.Index(g.obs_id).get_indexer(si.obs_id)
        assert min(j0.min(),j1.min())>=0
        P.check(np.vstack((g.iloc[j0][["pc0","pc1","pc2"]],g.iloc[j1][["pc0","pc1","pc2"]])),e)
        for mode in U.MODES:
            w0=G.weight(sn.user_id.astype(str).to_numpy(),mode);w1=G.weight(si.user_id.astype(str).to_numpy(),mode)
            ex=D.bounds(e);p=D.Lattice(e[:n],w0,ex).p;q=D.Lattice(e[n:],w1,ex).p
            val=D.tv(p,q);err=abs(val-float(old.loc[(sp,mode),"raw_TV"]))
            assert err<TOL;replay.append(dict(species=sp,weight=mode,annual_TV=val,absolute_error=err))
        env=env.copy()
        ep=assign(env,grids);good=env._range.eq("native").to_numpy()&np.isfinite(ep).all(1)
        assert good.sum()>=D.MIN_BG
        aw=D.normalize(env.loc[good,"_area_weight"].to_numpy(float));sm=aw@ep[good]
        ss=np.sqrt(aw@((ep[good]-sm)**2));assert np.isfinite(ss).all() and (ss>EPS).all()
        scales.append(dict(species=sp,axes=["annual_deficit_mm","minimum_climatological_monthly_storage_mm"],mean=sm.tolist(),sd=ss.tolist()))
        for f in (g,env):
            f["ecocode"],f["biocode"],f["eco_status"]=E.assign(f,eco)
            water=ep if f is env else assign(f,grids)
            f[["water0","water1"]]=(water-sm)/ss
            f[["water_def_mm","water_min_storage_mm"]]=water
            f["_valid"]=np.isfinite(water).all(1)&np.isfinite(f[["pc0","pc1","pc2"]].to_numpy(float)).all(1)
        g["_half"]=M.observer_fold(g)
        src={"joint":(g.iloc[j0],g.iloc[j1]),"all_wild":tuple(g.loc[g.range_state.eq(a)] for a in ("native","introduced"))}
        bg=tuple(env.loc[env._range.eq(a)] for a in ("native","introduced"))
        for name,frames in list(src.items())+[("area",bg)]:
            for arm,f in zip(("native","introduced"),frames):
                coverage.append(dict(species=sp,cohort=name,arm=arm,records=len(f),complete=int(f._valid.sum()),
                    water_complete=int(np.isfinite(f[["water0","water1"]].to_numpy(float)).all(1).sum()),known_biome=int(f.biocode.ne("UNKNOWN").sum())))
        for cohort,frames in src.items():
            for mode in U.MODES:
                for h in (0,1):
                    a=select(frames[0],1-h,mode);b=select(frames[1],h,mode)
                    assert not np.intersect1d(a.user_id.astype(str),b.user_id.astype(str)).size
                    c,d=[select(f,-1,mode,area=True) for f in bg]
                    for context in CONTEXTS:
                        out.append(compare(dict(species=sp,cohort=cohort,weight=mode,half=h,context=context),
                                           [S.region(f,context) for f in (a,b,c,d)]))
        print(sp,"water opportunity reconstruction complete",flush=True)
    assert total==161089 and len(out)==240 and len(coverage)==12 and len(replay)==4
    tabs={"scores":pd.DataFrame(out),"coverage":pd.DataFrame(coverage),"replay":pd.DataFrame(replay)}
    for k,d in tabs.items():
        assert not set(d)&{"obs_id","user_id","latitude","longitude","observed_on","cell_id","_row"}
        d.to_csv(OUT/(k+".csv"),index=False)
    r=dict(status="COMPLETE",source=total,all_wild=len(wild),aggregate_only=True,external_experiment=False,
        fitness_estimated=False,water_source=rec,water_scales=scales,biome_source=es,rows={k:len(v) for k,v in tabs.items()},
        max_annual_replay=float(tabs["replay"].absolute_error.max()),
        interpretation="separable calibrated modeled water opportunity; not measured root water potential or physiological response")
    (OUT/"receipt.json").write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
    print(json.dumps(r,indent=2),flush=True)
if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    elif "--prepare" in sys.argv:prepare()
    else:main()
