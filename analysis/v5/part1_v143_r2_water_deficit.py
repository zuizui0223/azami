"""One additional water-deficit predictor in the frozen V14.3 regional R2."""
import argparse
import gc
import hashlib
import io
import json
import os
import time
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
import rasterio
import requests
from scipy.stats import norm
from analysis.v5 import part1_v143_r2_six_predictor as X
from analysis.v4.s1_s2_extreme_environment import sample_grid

C,H,S,B,h=X.C,X.H,X.S,X.B,X.h
AXES=(*X.AXES,"climatic_water_deficit_3m")
TRAITS=X.TRAITS
SOURCE_TEMPLATE="https://os.unil.cloud.switch.ch/chelsa02/chelsa/global/climatologies/{var}/1981-2010/CHELSA_{var}_{month:02d}_1981-2010_V.2.1.tif"
GRID_CONTRACT=Path("analysis/v4/environment_source_metadata.json")
PR267_SHA="9bf8a6719ea6dd12c2318d8f4ea28b17fed527f2319db560273e3b5ea2372ea5"
N_BOOT=1999
SEED=20261209
N_BLOCKS=162
DRAWS=24
# Exact date authentication, download and precipitation hashes from PR192.
ORIGINAL_SHA="2f216652602a0b3c42b64780d9b31a3ecb2e7fc1300b28b303e8c369b31884ae"
ORIGINAL_SEALED_SHA="dfa98fa162a8029cb6477adf4c26ffc5819cc916a0513d32da14d78d845ab4b0"
ORIGINAL_AAD=b"azami-original-metadata-v1"

def date_column(frame,metadata):
    if "observed_on" in frame:
        return frame.observed_on
    from cryptography.hazmat.primitives.ciphers.aead import AESGCM
    sealed=metadata.read_bytes()
    assert hashlib.sha256(sealed).hexdigest()==ORIGINAL_SEALED_SHA
    raw=AESGCM(bytes.fromhex(os.environ["AZAMI_METADATA_KEY"])).decrypt(sealed[:12],sealed[12:],ORIGINAL_AAD)
    assert hashlib.sha256(raw).hexdigest()==ORIGINAL_SHA
    with ZipFile(io.BytesIO(raw)) as archive,archive.open("photo_metadata_merged.csv") as f:
        d=pd.read_csv(f,usecols=["obs_id","observed_on"],dtype={"obs_id":str}).drop_duplicates()
    assert d.obs_id.is_unique
    return frame.obs_id.map(d.set_index("obs_id").observed_on)


def retrieve_month(url,target):
    started=time.monotonic();n=0;digest=hashlib.sha256()
    tmp=target.with_suffix(".tif.part")
    try:
        with requests.get(url,stream=True,timeout=(30,120),
                          headers={"User-Agent":"azami-chelsa-monthly-sensitivity/20261208"}) as r:
            r.raise_for_status()
            with tmp.open("wb") as f:
                for chunk in r.iter_content(chunk_size=1<<20):
                    if not chunk:continue
                    n+=len(chunk)
                    if n>3500000000 or time.monotonic()-started>900:
                        raise RuntimeError("CHELSA_LAYER_DOWNLOAD_BUDGET")
                    digest.update(chunk);f.write(chunk)
            expected=r.headers.get("Content-Length")
            if expected and r.headers.get("Content-Encoding","identity")=="identity":
                assert n==int(expected),"incomplete download"
        assert n>=10000000,"unexpectedly small CHELSA global TIFF"
        tmp.replace(target)
        return dict(url=url,download_bytes=n,download_sha256=digest.hexdigest())
    finally:
        tmp.unlink(missing_ok=True)


EXPECTED_HASHES=json.loads('{"tas:1":"7a5dd952882a19358a9e3c0efa9cbcb4ebf26d534f095a93a28a78da3a7c68b1","pr:1":"1657fe39e8eafee5c29bd7f211e144b1cc8422bf8d51af7d22b5583b615ac642","rsds:1":"f17dd9595b3c6dcfc610efa191d80b057ec039575fba1410b5535efeda6658ec","tas:2":"84278fec453ae609d6e433ecf12bde9b90072142fbe8fe60fb2dd1bcc0345346","pr:2":"3a3006c0d2128b75638cd515f914e1edd2d03b369503e5c96e499631974bd9cc","rsds:2":"abe327936e21bea2b2808108007b06f274c7ad1ff9c7e3baff8655f74e14a313","tas:3":"914f1fd8d52e9a9cf154ffab8cbc91b33c571fa0d7ea63c059875e4e24e6c7a3","pr:3":"9f43a227c3f4a68b812cf717d0d6290682e4bd5b0403fa5807bffb7c4692ea26","rsds:3":"3da1d2a3fb62e199a7cf47af78248d03ad56ce3f971b470c8721b146126327c7","tas:4":"8755ca0683ba53bd0faa07981cf021af53ceec3b4c8a83ed53b2b82e482195f3","pr:4":"d5709f61daed306428af6abf9e3f6e9c263c45e1d1d113ab9a00b36fef84c53e","rsds:4":"bebe3664b2862350732e1d591f54d62f27beca2a90f2ce0d521745f9c4cbb01d","tas:5":"9284a6a6877ba1f0bb1d2dbd6e506bb7c4ac9fa35efac80671736f102e1e2947","pr:5":"37a0fd48d53cfde0d2a76daea650d417fc2a575aeb415469939987b93f4282f5","rsds:5":"831d951b509bc266020e57d6ac8842ff3752596b9c8977219defd538417df050","tas:6":"7ecf2e13334808701479f29c9768c85ac4e2c9ee3011dfd0ca66ff23ad4835d3","pr:6":"5f2fd40e8e03b36faaf8c7e8dca38186a75eb2d48bec6e6de3ed05e01866cc0f","rsds:6":"e22e876d4782c17073e9477317f1d3127f726f0d70f18ef1349d192e04ba0609","tas:7":"0cab109454993eab20034b0c98092407285fd3eefbde15b776b94a2b5feafeea","pr:7":"7cbc319f68db465d7f75409d8f583b0c4c2385c2fc7ccd8deb772884b5ee783f","rsds:7":"a1d24c7a6c2df3ab4755694e95133e0ad7e458c5c1a6829f5aded0439b8410fa","tas:8":"afde4ec086d54d3479e56a8441c33fc17ba28cb1e568f1b0cb8cee9d555e1e11","pr:8":"c0af8e4b7d1ecc122a245428cc794c6404135bc03133f54bbd4d834ae474dec7","rsds:8":"6896f0c8449a599218eeb970eb0ead030fe42e074bfc042d895098cf9a269c31","tas:9":"7884f7049d43ff4dffc8a10f95e5c926f06aa9cd06212ac7cc3b3448120aa005","pr:9":"aa97ca7737c9471d9ecb738b0f4ce7be9760f578f41283502e1204f760088bb2","rsds:9":"f3168229a4a84378a680c649c2d644671d7bad57d678ff745335206be059f132","tas:10":"97824147ed4304555fd07697469bea8797982f6eaaf500d69fa54d53a826fe11","pr:10":"7858ab0e4d2979b0582fef9f37e1ad7c193eabf8f80dd0bec83cb184bd91ba7f","rsds:10":"d35c5627d9610d3d0b18c6b5edead44cb694d1029caf57d8261c9ac5f77182fa","tas:11":"208928ee46bb6a2315cb60900537643e34682f1cd88ad06c409a8fb840a2256e","pr:11":"5ea59a5603fdb9b93cb220c3055fec7c1c22fbfdc6c8ce7d9e6c36b7a0d805ac","rsds:11":"ce3d24c2b78e4f588347b804aafbaf267b0835f62613772011e594382729d40d","tas:12":"d2b9b2724a08b69874872b52f6a8f7b24ba0a7c5dee1473d5e5b2ec716c00c89","pr:12":"a004e17d99eed0523515a33db6a219124b22836c39344fc08e2b5b2e6833dc3c","rsds:12":"36df205e015e1b77d8d43c5d7c54e55c88636f1ac3ef26429e68b1dc759a5384"}')
# Original PR185 endpoint-moment and geographic resampling implementation.
def geographic_blocks(coords):
    """Fixed 20-degree blocks anchored at -90/-180, not selected by results."""
    a=np.asarray(coords,float)
    if a.ndim!=2 or a.shape[1]!=2 or not np.isfinite(a).all():
        raise ValueError("Invalid cell representative coordinates")
    if (np.abs(a[:,0])>90).any() or (np.abs(a[:,1])>180).any():
        raise ValueError("Invalid coordinate extent")
    lat=np.minimum(8,np.floor((a[:,0]+90)/20).astype(int))
    lon=np.minimum(17,np.floor((a[:,1]+180)/20).astype(int))
    return (lat*18+lon).astype(np.int64)

def endpoint_moments(x,y,w):
    """Weighted covariance for each taxon; cross-endpoint covariance of a
    signed difference equals the sum of the two endpoint covariances when
    all combinations have product weights and are centered within a pair."""
    w=np.asarray(w,float)
    w=w/w.sum(axis=-1,keepdims=True)
    mx=np.einsum("bkn,kni->bki",w,x)
    my=np.einsum("bkn,kni->bki",w,y)
    xc=x[None,:,:,:]-mx[:,:,None,:]
    yc=y[None,:,:,:]-my[:,:,None,:]
    xx=np.einsum("bkn,bkni,bknj->bkij",w,xc,xc,optimize=True)
    xy=np.einsum("bkn,bkni,bknj->bkij",w,xc,yc,optimize=True)
    return xx,xy

def node_weights(mult,i,j,k):
    group=mult[:,i].astype(float)*mult[:,j]
    d=group.sum(axis=1)
    ok=d>0
    inc=np.zeros((len(i),k))
    inc[np.arange(len(i)),i]=1
    inc[np.arange(len(i)),j]=1
    nw=(group/np.where(ok,d,1)[:,None])@inc
    return nw,ok

def pool(nw,m):
    if m.shape[0]==1:
        return np.einsum("bk,kij->bij",nw,m[0],optimize=True)
    return np.einsum("bk,bkij->bij",nw,m,optimize=True)

def fit(xx,xy,ok):
    finite=np.isfinite(xx).all(axis=(1,2))&np.isfinite(xy).all(axis=(1,2))
    ids=np.flatnonzero(ok&finite)
    eigen=np.linalg.eigvalsh(xx[ids])
    ids=ids[(eigen[:,-1]>0)&(eigen[:,0]>1e-12*eigen[:,-1])]
    out=np.full_like(xy,np.nan)
    out[ids]=np.linalg.solve(xx[ids],xy[ids])
    return out



def deficit(month,pr,pet):
    assert pr.shape==pet.shape==(len(month),12)
    ok=np.isfinite(month)&(month>=1)&(month<=12)&(month==np.floor(month))
    mi=np.where(ok,month-1,0).astype(int)
    idx=(mi[:,None]-np.arange(3)[None,:])%12
    p=np.take_along_axis(pr,idx,axis=1)
    e=np.take_along_axis(pet,idx,axis=1)
    ok&=np.isfinite(p).all(1)&np.isfinite(e).all(1)&(p>=0).all(1)&(e>=0).all(1)
    d=np.maximum(e-p,0).sum(1);d[~ok]=np.nan
    return d

def monthly(frame,folder):
    folder.mkdir(parents=True,exist_ok=True)
    contract=json.loads(GRID_CONTRACT.read_text())["chelsa_bio01"]
    values={v:np.full((len(frame),12),np.nan) for v in ("pr","pet")}
    layers=[];signatures={}
    for m in range(1,13):
        for var in ("pr","pet"):
            url=SOURCE_TEMPLATE.format(var=var,month=m)
            path=folder/f"{var}_{m:02d}.tif"
            print("FETCH",var,m,flush=True)
            try:
                rec=retrieve_month(url,path)
                if var=="pr":
                    assert rec["download_sha256"]==EXPECTED_HASHES[f"pr:{m}"],"Historical monthly precipitation hash mismatch"
                with rasterio.open(path) as ds:
                    assert ds.count==1 and ds.crs.to_epsg()==4326
                    assert (ds.width,ds.height)==(contract["width"],contract["height"])
                    np.testing.assert_allclose(list(ds.transform)[:6],contract["transform"],rtol=0,atol=1e-9)
                    tags=ds.tags()
                    if tags.get("variable"):assert tags["variable"].lower()==var
                    # The official climatology definition uses water mass per area per month.
                    # Archive raster tags rather than infer units from the generic sampler.
                    meta=dict(transform=list(ds.transform)[:6],tags=tags,units=list(ds.units))
                val,diag=sample_grid(path,var,frame)
                diag.pop("variable_unit",None)
                finite=val[np.isfinite(val)]
                assert len(finite)>0 and finite.min()>=0,"Negative monthly water amount"
                sig=(diag["scale"],diag["offset"],str(meta["units"]),str(tags.get("variable_unit")))
                if var in signatures:assert signatures[var]==sig,"Month encoding changed"
                else:signatures[var]=sig
                values[var][:,m-1]=val
                layers.append(dict(**rec,**diag,**meta,month=m,
                    decoded_quantiles=np.quantile(finite,[0,.01,.5,.99,1]).tolist()))
                print("PASS",var,m,"finite",len(finite),"SHA256",rec["download_sha256"],flush=True)
            finally:
                path.unlink(missing_ok=True)
    assert len(layers)==24
    return values,dict(product="CHELSA v2.1 climatologies 1981-2010",physical_unit="kg m-2 month-1",
        source="https://www.chelsa-climate.org/datasets/chelsa_climatologies",
        source_template=SOURCE_TEMPLATE,layers=layers)

def augment(t):
    return np.column_stack((X.augment(t["x"]),t["deficit"]))

def projection(taxa,check_direct=False):
    z=[augment(t) for t in taxa]
    sector=np.array([t["sector"] for t in taxa]);rng=np.random.default_rng(20261109)
    L=[np.zeros((7,len(v))) for v in z]
    dx2=np.zeros((7,7));dxy=np.zeros((7,3));counts=[];used=set()
    for _ in range(DRAWS):
        ix=[rng.choice(len(t["x"]),8,replace=False) for t in taxa]
        x0=np.stack([t["x"][p] for t,p in zip(taxa,ix,strict=True)])
        x=np.stack([v[p] for v,p in zip(z,ix,strict=True)])
        y=np.stack([t["y"][p] for t,p in zip(taxa,ix,strict=True)])
        pairs,support=h.matched_pairs(x0,y,sector,C.THRESH)
        assert support["status"]=="qualified"
        i,j=pairs["i"],pairs["j"];n=len(i)
        degree=np.bincount(np.r_[i,j],minlength=len(taxa));counts.append(n)
        used.update(np.flatnonzero(degree).tolist())
        for k,p in enumerate(ix):
            L[k][:,p]+=(x[k]-x[k].mean(0)).T*(degree[k]/(8*n))
        if check_direct:
            dx=(x[i,:,None,:]-x[j,None,:,:]).reshape(n,64,7)
            dy=(y[i,:,None,:]-y[j,None,:,:]).reshape(n,64,3)
            dx-=dx.mean(1,keepdims=True);dy-=dy.mean(1,keepdims=True)
            dx2+=np.einsum("nki,nkj->ij",dx,dx)/(64*n)
            dxy+=np.einsum("nki,nkj->ij",dx,dy)/(64*n)
    A=sum(s@v for s,v in zip(L,z,strict=True))/DRAWS;A=(A+A.T)/2
    cond=float(np.linalg.cond(A));assert cond<1e8
    L=[np.linalg.solve(A,s/DRAWS) for s in L]
    np.testing.assert_allclose(sum(s@v for s,v in zip(L,z,strict=True)),np.eye(7),atol=1e-10)
    for s in L:np.testing.assert_allclose(s.sum(1),0,atol=1e-10)
    beta=sum(s@t["y"] for s,t in zip(L,taxa,strict=True))
    if check_direct:np.testing.assert_allclose(beta,np.linalg.solve(dx2,dxy),atol=1e-10,rtol=1e-9)
    return beta,L,A,dict(qualified_draws=len(counts),mean_pairs_per_draw=float(np.mean(counts)),
        represented_taxa=len(used),design_condition=cond)

def bootstrap(taxa,grain,replicates=N_BOOT):
    k=len(taxa);z=[augment(t) for t in taxa]
    sector=np.array([t["sector"] for t in taxa])
    blocks=[geographic_blocks(t["geo"]) for t in taxa]
    mult=np.random.default_rng(SEED+grain).multinomial(k,np.full(k,1/k),size=replicates)
    bm=np.random.default_rng(SEED).exponential(size=(replicates,N_BLOCKS))
    modes={"point":np.ones((1,k)),"taxon":mult,"crossed":mult}
    acc={key:[np.zeros((len(v),7,7)),np.zeros((len(v),7,3)),np.ones(len(v),bool)] for key,v in modes.items()}
    rng=np.random.default_rng(20261109)
    for _ in range(DRAWS):
        ix=[rng.choice(len(t["x"]),8,replace=False) for t in taxa]
        x0=np.stack([t["x"][p] for t,p in zip(taxa,ix,strict=True)])
        x=np.stack([v[p] for v,p in zip(z,ix,strict=True)])
        y=np.stack([t["y"][p] for t,p in zip(taxa,ix,strict=True)])
        b=np.stack([v[p] for v,p in zip(blocks,ix,strict=True)])
        pairs,support=h.matched_pairs(x0,y,sector,C.THRESH)
        assert support["status"]=="qualified"
        i,j=pairs["i"],pairs["j"]
        base=endpoint_moments(x,y,np.ones((1,k,8)))
        cross=endpoint_moments(x,y,bm[:,b])
        for key,m in modes.items():
            nw,ok=node_weights(m,i,j,k)
            cx,cy=cross if key=="crossed" else base
            acc[key][0]+=pool(nw,cx)/DRAWS
            acc[key][1]+=pool(nw,cy)/DRAWS
            acc[key][2]&=ok
    out={}
    for key,(xx,xy,ok) in acc.items():
        q6=fit(xx[:,:6,:6],xy[:,:6],ok);q7=fit(xx,xy,ok)
        out[key]=(q6,q7)
    return out

def selftest():
    X.selftest()
    pr=np.full((3,12),10.);pet=np.full((3,12),20.)
    pet[0,[10,11,0]]=[5,30,40]
    got=deficit(np.array([1.,7.,np.nan]),pr,pet)
    np.testing.assert_allclose(got,[50,30,np.nan],equal_nan=True)
    rng=np.random.default_rng(411)
    taxa=[dict(x=rng.normal(0,.1,(12,5)),y=rng.normal(size=(12,3)),sector=i%3,
        deficit=rng.normal(size=12),geo=rng.uniform([-70,-175],[70,175],(12,2))) for i in range(12)]
    truth=rng.normal(size=(7,3))
    for t in taxa:t["y"]=augment(t)@truth+rng.normal(size=(1,3))
    b,L,A,s=projection(taxa,True);np.testing.assert_allclose(b,truth,atol=1e-9)
    b6,L6,s6=X.projection6(taxa,True)
    for k in ("qualified_draws","mean_pairs_per_draw","represented_taxa"):assert s[k]==s6[k]
    boot=bootstrap(taxa,1,16)
    np.testing.assert_allclose(boot["point"][0][0],b6,atol=1e-10)
    np.testing.assert_allclose(boot["point"][1][0],b,atol=1e-10)
    print("PASS 3-month wraparound deficit and exact seven-column projection/resampling",flush=True)

def load_prior(path):
    assert hashlib.sha256(path.read_bytes()).hexdigest()==PR267_SHA
    with ZipFile(path) as z:
        assert z.testzip() is None
        f=pd.read_csv(z.open("coefficients.csv"));cv=pd.read_csv(z.open("joint_covariance.csv"))
        rec=json.loads(z.read("receipt.json"))
    assert len(f)==66 and len(cv)==726 and rec["status"]=="V143_R2_SIX_PREDICTOR_COMPLETE"
    f=f[f.model=="M1_product"].set_index(["degrees","trait","axis"])
    assert len(f)==36 and f.index.is_unique
    return f,cv

def qinterval(x):
    ok=np.isfinite(x).all(axis=(1,2))
    assert ok.sum()>=.95*len(ok)
    return np.quantile(x[ok],[.025,.975],axis=0),int(ok.sum())

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--self-test",action="store_true")
    for k in ("source","receipt","metadata","prior","climate-dir","out"):
        ap.add_argument("--"+k,type=Path)
    a=ap.parse_args();selftest()
    if a.self_test:return
    assert all(getattr(a,k) is not None for k in ("source","receipt","metadata","prior","climate_dir","out"))
    prior,prior_cov=load_prior(a.prior)
    d,prov=C.load_source(a.source,a.receipt,C.EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    header=pd.read_csv(a.source,nrows=0).columns
    cols=["obs_id","accepted_key","taxon_name","latitude","longitude"]
    raw=pd.read_csv(a.source,usecols=cols+(["observed_on"] if "observed_on" in header else []),
        dtype={"obs_id":str},low_memory=False)
    assert len(raw)==313350 and raw.obs_id.is_unique
    frame=raw.loc[d.index].copy()
    np.testing.assert_array_equal(frame[["accepted_key","latitude","longitude"]].to_numpy(),
        d[["accepted_key","latitude","longitude"]].to_numpy())
    dates=pd.to_datetime(date_column(frame,a.metadata),format="mixed",errors="coerce",utc=True)
    month=dates.dt.month.to_numpy(float)
    vals,clim=monthly(frame,a.climate_dir)
    d["water_deficit"]=deficit(month,vals["pr"],vals["pet"])
    valid=np.isfinite(d.water_deficit)
    coverage=[dict(grain="all_original",records=len(d),valid_records=int(valid.sum()),
        dated_records=int(np.isfinite(month).sum()),taxa=d.accepted_key.nunique(),
        valid_taxa=d.loc[valid,"accepted_key"].nunique())]
    for deg in (1,5):
        c,_=C.geo_aggregate(d,deg,C.EXTRA)
        keys=c[["accepted_key","_latcell","_loncell"]]
        t=d.assign(_latcell=np.floor((d.latitude+90)/deg).astype(int),_loncell=np.floor((d.longitude+180)/deg).astype(int))
        s=t.merge(keys,on=["accepted_key","_latcell","_loncell"],how="inner",validate="many_to_one")
        good=s[np.isfinite(s.water_deficit)]
        coverage.append(dict(grain=deg,records=len(s),valid_records=len(good),taxa=c.accepted_key.nunique(),
            valid_taxa=good.accepted_key.nunique(),cells=len(c),
            cells_with_valid=good.groupby(["accepted_key","_latcell","_loncell"]).ngroups))
    a.out.mkdir(parents=True,exist_ok=False)
    pd.DataFrame(coverage).to_csv(a.out/"coverage.csv",index=False)
    (a.out/"climate_receipt.json").write_text(json.dumps(clim,indent=2)+"\n")
    print("COVERAGE",coverage,flush=True)
    if not valid.all():
        (a.out/"receipt.json").write_text(json.dumps(dict(status="FULL_SUPPORT_INCOMPLETE",source=prov,
            reason="Missing observation month or required pr/PET value. No fit or imputation."),indent=2)+"\n")
        return
    del vals,frame;gc.collect()
    diag=pd.read_csv(io.StringIO(X.DIAG_CSV)).set_index(["degrees","trait"])
    mp0=pd.read_csv(S.MAP);assert len(mp0)==174 and mp0.species.is_unique
    mp=dict(zip(mp0.species,mp0.scheme+":"+mp0.section))
    rows=[];changes=[];support=[];covrows=[];climrows=[]
    crit=norm.ppf(.975)
    for deg in (1,5):
        c,_=C.geo_aggregate(d,deg,(*C.EXTRA,"water_deficit"))
        z,sc=C.standardise_cells(c,(*C.EXTRA,"water_deficit"))
        taxa=h.eligible_taxa(z);keys=[]
        for t,(k,g) in zip(taxa,z.groupby("accepted_key",sort=True),strict=True):
            assert t["taxon"]==str(k);keys.append(k)
            t["x"]=np.column_stack([t["x"],g[["_z6","_z7"]].to_numpy()])
            t["geo"]=g[["latitude","longitude"]].to_numpy()
            t["deficit"]=g["_z8"].to_numpy()
        assert (len(taxa),len(z),int(c.n_photos.sum()))==C.EXPECTED[deg]
        b6,L6,s6=X.projection6(taxa,True)
        b7,L7,A,s7=projection(taxa,True)
        for k in ("qualified_draws","mean_pairs_per_draw","represented_taxa"):assert s6[k]==s7[k]
        lab=C.resolve(raw,keys,mp);assert int((lab!="unmapped").sum())=={1:53,5:29}[deg]
        boot=bootstrap(taxa,deg)
        for j,b in enumerate((b6,b7)):np.testing.assert_allclose(boot["point"][j][0],b,atol=1e-10)
        intervals={};valid_counts={};deltas={}
        for mode in ("taxon","crossed"):
            q6,q7=boot[mode]
            for j,arr in enumerate((q6,q7)):
                intervals[mode,j],valid_counts[f"{mode}_{6+j}"]=qinterval(arr)
            deltas[mode],valid_counts[f"{mode}_paired"]=qinterval(q7[:,:6]-q6)
        joint=[np.vstack((u,v)) for u,v in zip(L6,L7,strict=True)]
        support.append(dict(degrees=deg,taxa=len(taxa),cells=len(z),records=int(c.n_photos.sum()),
            deficit_mean=sc["global_mean"]["water_deficit"],deficit_sd=sc["global_sd"]["water_deficit"],
            deficit_cell_zero_fraction=float((c.water_deficit==0).mean()),**s7,**valid_counts))
        xx=np.vstack([augment(t) for t in taxa])
        w=np.concatenate([np.full(len(t["x"]),1/(len(taxa)*len(t["x"]))) for t in taxa])
        xc=xx-w@xx;v=(xc*w[:,None]).T@xc
        for j,axis in enumerate(AXES[:-1]):
            climrows.append(dict(degrees=deg,axis=axis,
                equal_taxon_correlation=float(v[j,6]/np.sqrt(v[j,j]*v[6,6])),
                projected_within_correlation=float(A[j,6]/np.sqrt(A[j,j]*A[6,6]))))
        for k,trait in enumerate(TRAITS):
            q=diag.loc[(deg,trait)];assert bool(q.converged)
            nug=float(q.estimated_nugget)
            vv=q[["taxon_intercept_variance","taxon_slope_variance","section_intercept_variance","section_slope_variance","spatial_gp_nominal_variance"]].to_numpy(float)
            theta=np.log(np.r_[vv/nug,float(q.fitted_gp_scale_km)])
            seed=20261208+10000*k
            T=H.prepare([dict(z=np.column_stack((t["x"],t["y"][:,k])),geo=t["geo"]) for t in taxa],lab,seed,H.M)
            cv,parts=X.covariance(T,joint,theta,nug,seed)
            old=prior_cov[(prior_cov.degrees==deg)&(prior_cov.trait==trait)].pivot(index="i",columns="j",values="cov").to_numpy()[5:,5:]
            np.testing.assert_allclose(cv[:6,:6],old,atol=1e-8,rtol=1e-7)
            for model,j,bb,start,axes in (("M1_product",0,b6,0,AXES[:6]),("M4_water_deficit",1,b7,6,AXES)):
                for i,axis in enumerate(axes):
                    idx=start+i;b=float(bb[i,k]);se,lo,hi=X.interval(b,cv[idx,idx],crit)
                    tlo,thi=intervals["taxon",j][:,i,k];clo,chi=intervals["crossed",j][:,i,k]
                    if j==0:
                        ref=prior.loc[(deg,trait,axis)]
                        np.testing.assert_allclose([b,se,lo,hi,tlo,thi,clo,chi],
                            ref[["beta","conditional_model_se","conditional_model_lo","conditional_model_hi","prior_taxon_lo","prior_taxon_hi","prior_crossed_lo","prior_crossed_hi"]].to_numpy(float),atol=1e-8,rtol=1e-7)
                    rows.append(dict(degrees=deg,trait=trait,model=model,axis=axis,beta=b,
                        conditional_model_se=se,conditional_model_lo=lo,conditional_model_hi=hi,
                        nominal_p=float(2*norm.sf(abs(b/se))) if se>0 else np.nan,
                        taxon_lo=tlo,taxon_hi=thi,crossed_lo=clo,crossed_hi=chi,
                        primary=(j==1 and i==6 and trait=="chroma" and deg==1)))
            for i,axis in enumerate(AXES[:6]):
                u=np.zeros(13);u[i]=-1;u[6+i]=1
                delta=float(b7[i,k]-b6[i,k]);se,lo,hi=X.interval(delta,u@cv@u,crit)
                tlo,thi=deltas["taxon"][:,i,k];clo,chi=deltas["crossed"][:,i,k]
                changes.append(dict(degrees=deg,trait=trait,axis=axis,beta_change=delta,
                    se=se,lo=lo,hi=hi,taxon_lo=tlo,taxon_hi=thi,crossed_lo=clo,crossed_hi=chi))
            for i in range(13):
                for j in range(13):covrows.append(dict(degrees=deg,trait=trait,i=i,j=j,cov=float(cv[i,j])))
            del T;gc.collect()
        print("PASS matched original six-column coefficients and covariance plus water deficit",deg,flush=True)
    assert len(rows)==78 and len(changes)==36 and len(support)==2 and len(covrows)==1014 and len(climrows)==12
    for name,tab in (("coefficients",rows),("paired_changes",changes),("support",support),("joint_covariance",covrows),("climate_structure",climrows)):
        pd.DataFrame(tab).to_csv(a.out/(name+".csv"),index=False)
    (a.out/"receipt.json").write_text(json.dumps(dict(status="V143_R2_WATER_DEFICIT_COMPLETE",source=prov,
        original_six_predictor_replays=36,prior_sha256=PR267_SHA,
        limitations="Same historical regional support and fixed covariance, no new random slopes. Monthly normals, not actual water stress. Post hoc nominal conditional and crossed sensitivity; chroma 1-degree focal. No causal or independent replication claim."),indent=2)+"\n")
    print(pd.DataFrame(rows).query("axis=='climatic_water_deficit_3m'").to_csv(index=False),flush=True)

if __name__=="__main__":main()
