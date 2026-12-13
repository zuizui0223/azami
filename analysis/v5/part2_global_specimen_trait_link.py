"""Connect pre-2018 public specimen documentation to modern S2 traits.

Historical class is documentary, not arrival time or a population ancestry label.
All private outputs are range/adequately supported region aggregates.
"""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v5 import part2_global_specimen_clock as H
from analysis.v5 import part2_distribution_forest_transfer as F
from analysis.v5 import part2_forest_tail_ablation as A

ROOT=Path("work/submission")
OUT=ROOT/"part2_global_specimen_trait_link"
ENDPOINTS=("mean_angle","mean_chroma","mean_outline")+A.ENDPOINTS
SPLITS=("all","early_half0","early_half1")
MIN_CELL=20
MIN_USERS=8
MIN_CONTEXT=5
MIN_CONTEXT_USERS=3
MAX_CLIMATE_RMS=.5
MAX_KM=1000.
BOOT=399

def period_month(f):
    date=pd.to_datetime(f.observed_on,format="mixed",utc=True,errors="coerce")
    year=date.dt.year.fillna(0).to_numpy(int)
    month=date.dt.month.fillna(0).to_numpy(int)
    p=np.where((2018<=year)&(year<=2021),1,np.where((2022<=year)&(year<=2025),2,0))
    return p,month

def xyz(lat,lon):
    a,b=np.deg2rad(lat),np.deg2rad(lon)
    return np.column_stack([np.cos(a)*np.cos(b),np.cos(a)*np.sin(b),np.sin(a)])

def cell_key(f,grain):
    x,y=H.PROJECT.transform(f.longitude.to_numpy(float),f.latitude.to_numpy(float))
    assert np.isfinite(x).all() and np.isfinite(y).all()
    return pd.DataFrame(dict(range_state=f.range_state.to_numpy(str),
        region=f.tdwg_level3_code.fillna("").astype(str).to_numpy(),
        gx=np.floor(x/(grain*1000)).astype(int),gy=np.floor(y/(grain*1000)).astype(int)))

def join_clock(f,tab,grain,quality):
    keys=["range_state","region","gx","gy"]
    q=tab[(tab.grain==grain)&(tab.quality==quality)].copy()
    assert not q.duplicated(keys).any()
    g=cell_key(f,grain)
    g["_order"]=np.arange(len(g))
    g=g.merge(q[keys+["documentation","family_support"]],on=keys,how="left",validate="many_to_one")
    assert np.array_equal(g._order,np.arange(len(f)))
    h=g.documentation.fillna("undocumented").to_numpy(str)
    support=g.family_support.eq(True).to_numpy()
    eligible=np.isin(h,["early","late"])&support
    reason=h.astype(object)
    reason[np.isin(h,["early","late"])&~support]="family_support_missing"
    reason[eligible]=h[eligible]
    g["clock"]=h;g["status"]=reason;g["eligible"]=eligible
    return g

def profile(ix,u,x,contexts,coords):
    if len(ix)<MIN_CELL or len(set(u[ix]))<MIN_USERS:return None
    v=coords[ix].mean(0)
    v=v/np.linalg.norm(v)
    ct={}
    for c in np.unique(contexts[ix]):
        j=ix[contexts[ix]==c]
        if len(j)<MIN_CONTEXT or len(set(u[j]))<MIN_CONTEXT_USERS:continue
        w=F.weights(u[j],"observer")
        ct[int(c)]=(j,w@x[j])
    if len(ct)<2:return None
    return v,ct

def candidate(a,b,u):
    va,ca=a;vb,cb=b
    km=6371.0088*np.arccos(np.clip(va@vb,-1.,1.))
    if km>MAX_KM:return None
    parts=[]
    for k in sorted(set(ca)&set(cb)):
        ia,xa=ca[k];ib,xb=cb[k]
        dist=float(np.sqrt(np.mean((xa-xb)**2)))
        if dist<=MAX_CLIMATE_RMS:
            parts.append((ia,ib,dist))
    if len(parts)<2:return None
    ia=np.concatenate([p[0] for p in parts]);ib=np.concatenate([p[1] for p in parts])
    if min(len(ia),len(ib))<MIN_CELL or min(len(set(u[ia])),len(set(u[ib])))<MIN_USERS:return None
    return float(np.mean([p[2] for p in parts])),float(km),parts

def pair_cells(g,u,x,y,coords,contexts,recent,split):
    good=g.eligible.to_numpy()&recent
    h=g.clock.to_numpy(str);b=F.observer_bucket(u)%2
    if split!="all":
        k=int(split[-1]);good&=((h=="early")&(b==k))|((h=="late")&(b==1-k))
    cols=["range_state","region","gx","gy","clock"]
    # Profile keys only for internal matching. Never export cell keys.
    index=g.loc[good,cols].copy()
    profiles={};totals={}
    for key,ix in index.groupby(cols,sort=True).groups.items():
        ids=np.asarray(ix,int)
        kk=(key[0],key[1])
        stats=totals.setdefault(kk,dict(early_cells=0,late_cells=0,early_candidate=0,late_candidate=0,edges=0))
        stats[key[-1]+"_cells"]+=1
        p=profile(ids,u,x,contexts,coords)
        if p is not None:
            profiles[key]=p;stats[key[-1]+"_candidate"]+=1
    pairs=[]
    for kk,stats in sorted(totals.items()):
        keys=[k for k in profiles if k[:2]==kk]
        early=[k for k in keys if k[-1]=="early"];late=[k for k in keys if k[-1]=="late"]
        edges=[]
        for a in early:
            for b in late:
                q=candidate(profiles[a],profiles[b],u)
                if q is not None:edges.append((q[0],q[1],a,b,q[2]))
        stats["edges"]=len(edges)
        used=set()
        for dist,km,a,b,parts in sorted(edges,key=lambda v:v[:4]):
            if a in used or b in used:continue
            used.update((a,b))
            ia=np.concatenate([z[0] for z in parts]);ib=np.concatenate([z[1] for z in parts])
            if split!="all":assert not set(u[ia])&set(u[ib])
            assert a[:2]==b[:2] and a[2:4]!=b[2:4]
            delta={}
            for mode in ("record","observer"):
                ds=[]
                for p,q,_ in parts:
                    ds.append(F.weights(u[q],mode)@y[q]-F.weights(u[p],mode)@y[p])
                delta[mode]=np.mean(ds,axis=0)
            pairs.append(dict(range_state=kk[0],region=kk[1],contexts=len(parts),climate_rms=dist,
                distance_km=km,early_records=len(ia),late_records=len(ib),
                early_users=len(set(u[ia])),late_users=len(set(u[ib])),
                delta=delta))
    assert len(pairs)*2<=len(profiles)
    return pairs,totals

def summarize(pairs,totals,meta):
    result=[];regions=[];support=[]
    for arm in ("native","introduced"):
        p=[v for v in pairs if v["range_state"]==arm]
        ts=[v for k,v in totals.items() if k[0]==arm]
        d=dict(**meta,range_state=arm,cell_pairs=len(p),
            regions=len(set(v["region"] for v in p)),
            early_records=sum(v["early_records"] for v in p),late_records=sum(v["late_records"] for v in p),
            matched_contexts=sum(v["contexts"] for v in p),
            average_climate_rms=float(np.mean([v["climate_rms"] for v in p])) if p else np.nan,
            average_distance_km=float(np.mean([v["distance_km"] for v in p])) if p else np.nan)
        for k in ("early_cells","late_cells","early_candidate","late_candidate","edges"):
            d[k]=sum(v[k] for v in ts)
        assert len(p)<=min(d["early_candidate"],d["late_candidate"])
        support.append(d)
        if not p:continue
        roster=sorted(set(v["region"] for v in p))
        for mode in ("record","observer"):
            ar=[]
            for reg in roster:
                z=[v for v in p if v["region"]==reg]
                m=np.mean([v["delta"][mode] for v in z],axis=0);ar.append(m)
                if len(z)>=2:
                    for j,e in enumerate(ENDPOINTS):
                        regions.append(dict(**meta,range_state=arm,region=reg,weight=mode,
                                            cell_pairs=len(z),endpoint=e,late_minus_early=m[j]))
            ar=np.stack(ar);estimate=ar.mean(0)
            intervals=len(ar)>=8 and len(p)>=20
            if intervals:
                rng=np.random.default_rng(F.stable_seed((meta["species"],meta["grain"],meta["quality"],meta["split"],arm)))
                ids=rng.integers(0,len(ar),(BOOT,len(ar)))
                draw=ar[ids].mean(1)
                lo,hi=np.quantile(draw,[.025,.975],axis=0)
            else:lo=hi=np.full(len(ENDPOINTS),np.nan)
            for j,e in enumerate(ENDPOINTS):
                result.append(dict(**d,weight=mode,endpoint=e,late_minus_early=estimate[j],
                    lo=lo[j],hi=hi[j],positive_regions=int((ar[:,j]>0).sum()),
                    status="conditional_region_bootstrap" if intervals else "descriptive_only"))
    return support,result,regions

def run(species):
    from analysis.v5 import part2_native_repertoire_breadth as B
    receipt=json.loads((H.OUT/"receipt.json").read_text())
    assert receipt["species"]==species
    tab=pd.read_csv(H.OUT/"clock_cells.csv",dtype={"region":str},keep_default_na=False,
                    na_values={"third":[""],"family_pre1950":[""],"family_post1949":[""]})
    assert len(tab)==receipt["rows"]["clock_cells"]
    assert tab.family_support.isin([True,False]).all()
    sn,si=B.load("Cirsium "+species)
    assert (len(sn),len(si))==F.COUNTS[species]
    f=pd.concat([sn,si],ignore_index=True);assert f.obs_id.is_unique
    native=f.range_state.to_numpy()=="native";u=f.user_id.astype(str).to_numpy()
    t,m=period_month(f);recent=(t>0)&(m>0);contexts=t*12+m
    x=f[B.CLIMATE].to_numpy(float)
    mu,sd=x[native].mean(0),x[native].std(0)
    assert x.shape[1]==5 and np.isfinite(x).all() and (sd>1e-10).all()
    x=(x-mu)/sd
    y=(f[list(F.COLS)].to_numpy(float)-F.CENTER)/F.SCALE
    y=np.column_stack([y,A.tails(y,*np.quantile(y[native],[.2,.8],axis=0))])
    assert np.isfinite(y).all()
    coords=xyz(f.latitude.to_numpy(float),f.longitude.to_numpy(float))
    coverage=[];supports=[];scores=[];regions=[]
    for grain in H.GRAINS:
        for quality in H.QUALITIES:
            g=join_clock(f,tab,grain,quality)
            meta=dict(species=species,grain=grain,quality=quality)
            for side,arm in ((native,"native"),(~native,"introduced")):
                for time,mask in (("all",side),("2018_2025",side&recent)):
                    n=int(mask.sum())
                    for status in ("undocumented","insufficient","ambiguous","family_support_missing","early","late"):
                        a=mask&(g.status.to_numpy()==status)
                        coverage.append(dict(**meta,range_state=arm,period=time,status=status,
                            records=int(a.sum()),fraction=float(a.sum()/n) if n else np.nan,
                            arm_records=n))
                    assert sum(v["records"] for v in coverage if all(v[k]==w for k,w in meta.items()) and v["range_state"]==arm and v["period"]==time)==n
            for split in SPLITS:
                pairs,totals=pair_cells(g,u,x,y,coords,contexts,recent,split)
                a,b,c=summarize(pairs,totals,dict(**meta,split=split))
                supports.extend(a);scores.extend(b);regions.extend(c)
                print(species,grain,quality,split,"matched pairs",len(pairs),flush=True)
    OUT.mkdir(parents=True,exist_ok=True)
    for name,v in (("coverage",coverage),("support",supports),("effects",scores),("regional_effects",regions)):
        pd.DataFrame(v if v else [{"status":"no_supported_rows"}]).to_csv(OUT/(name+".csv"),index=False)
    s=dict(species=species,records=len(f),native_records=int(native.sum()),introduced_records=int((~native).sum()),
           modern_records=int(recent.sum()),public_snapshot_sha256=receipt["source"]["snapshot_sha256"],
           public_family_reference_status=receipt["family_reference_status"],rows=dict(coverage=len(coverage),
           support=len(supports),effects=len(scores),regional_effects=len(regions)),
           limitations="historical documentation contrast, no arrival age or causal mechanism")
    (OUT/"summary.json").write_text(json.dumps(s,indent=2)+"\n")
    print(json.dumps(s),flush=True)

def self_test():
    H.self_test()
    n=40;u=np.array([str(i) for i in range(n)])
    xx=np.zeros((n,5));yy=np.zeros((n,9));yy[20:]=1
    c=np.r_[np.repeat([13,14],10),np.repeat([13,14],10)]
    q=np.tile([1.,0.,0.],(n,1))
    g=pd.DataFrame(dict(range_state=["native"]*n,region=["X"]*n,gx=np.repeat([1,2],20),gy=[0]*n,
           clock=np.repeat(["early","late"],20),eligible=[True]*n))
    p,t=pair_cells(g,u,xx,yy,q,c,np.ones(n,bool),"all")
    assert len(p)==1 and p[0]["contexts"]==2
    for k in ("record","observer"):np.testing.assert_allclose(p[0]["delta"][k],1.)
    s,e,r=summarize(p,t,dict(species="test",grain=200,quality="all_eligible",split="all"))
    assert len(s)==2 and len(e)==18 and len(r)==0 and all(z["status"]=="descriptive_only" for z in e)
    xx[20:]=2
    p,t=pair_cells(g,u,xx,yy,q,c,np.ones(n,bool),"all")
    assert not p
    print("PASS fixed season, climate and observer matching, region aggregation")

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--species",choices=tuple(F.COUNTS));p.add_argument("--self-test",action="store_true")
    a=p.parse_args()
    if a.self_test:self_test()
    elif a.species:run(a.species)
    else:p.error("species required")
