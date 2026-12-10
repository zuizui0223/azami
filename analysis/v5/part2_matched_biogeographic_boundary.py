"""Direct matched realm-boundary comparison of observed trait distributions.
Uses disjoint observer halves, climate/geography-matched anchored triplets.
No donor transfer, rarity response, or trait-dependent matching."""
import hashlib,sys
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from analysis.v5 import part2_biotic_distribution_response as D
T,C,R,F,A,N,ECO,B=D.T,D.C,D.R,D.F,D.A,D.N,D.ECO,D.B
OUT=A.ROOT/"part2_matched_biogeographic_boundary"
SEED=20261210
MODES=("observer","record")
DOMAINS=("annual","flowering")
MIN_HALF_OBSERVERS=8
GEO_RATIO=1.25
METRICS=("joint_crossfit_squared_distance","kernel_half_1","kernel_half_2",
         "mean_vector_crossfit_squared_distance","bee_taxonomic_simpson","bee_phylogenetic_simpson",
         "geo_km","annual_RMS","flowering_RMS")

def fold(user):
    return hashlib.sha256((str(user)+":"+str(SEED)).encode()).digest()[0]%2

def unit_data(sp,si,t,u,z,hexes,eco,out):
    users=si.user_id.astype(str).to_numpy()
    half=np.array([fold(v) for v in users])
    block=R.block(si);xyz=R.unit(si.latitude,si.longitude)
    known=(hexes>=0)&(eco[:,1]!=ECO.MISSING)&(eco[:,2]!=ECO.MISSING)
    keys=pd.DataFrame(dict(hex=hexes,realm=eco[:,2],biome=eco[:,1],block=block))
    response=np.column_stack((D.phi(z),z))
    units=[];candidates=[]
    for k,g in keys.loc[known].groupby(["hex","realm","biome","block"],sort=True):
        ix=g.index.to_numpy()
        ii=[ix[half[ix]==h] for h in (0,1)]
        ns=[len(np.unique(users[j])) for j in ii]
        good=min(ns)>=MIN_HALF_OBSERVERS
        candidates.append(dict(realm=k[1],records=len(ix),eligible=good))
        if not good:continue
        w=C.E.weights(users[ix])
        pos=w@xyz[ix];norm=np.linalg.norm(pos)
        if norm<1e-8:raise ValueError("degenerate geographic centroid")
        pos=pos/norm
        mu=np.empty((2,2,response.shape[1]))
        for h,j in enumerate(ii):
            for m in (0,1):
                v=C.E.weights(users[j]) if m==0 else np.ones(len(j))/len(j)
                mu[m,h]=v@response[j]
        units.append(dict(hex=int(k[0]),realm=str(k[1]),biome=str(k[2]),block=int(k[3]),
            users=set(users[ix]),n=len(ix),pos=pos,annual=w@t[ix],flowering=w@u[ix],mu=mu,
            hemisphere="south" if pos[2]<0 else "north"))
    for scope in ["all",*sorted(set(eco[known,2]))]:
        mask=known if scope=="all" else known&(eco[:,2]==scope)
        q=[a for a in candidates if scope=="all" or a["realm"]==scope]
        v=[a for a in units if scope=="all" or a["realm"]==scope]
        out["units"].append(dict(species=sp,realm=scope,assigned_records=int(mask.sum()),
            input_records=len(si) if scope=="all" else int(mask.sum()),
            candidate_units=len(q),eligible_units=len(v),eligible_records=sum(a["n"] for a in v),
            eligible_hexes=len(set(a["hex"] for a in v)),eligible_blocks=len(set(a["block"] for a in v))))
    return units

def matrices(units):
    x=np.stack([u["annual"] for u in units]);s=np.stack([u["flowering"] for u in units])
    geo=R.km(cdist(np.stack([u["pos"] for u in units]),np.stack([u["pos"] for u in units])))
    a=cdist(x,x)/np.sqrt(x.shape[1]);f=cdist(s,s)/np.sqrt(s.shape[1])
    ag=(a<=A.CALIPER+1e-10)&(cdist(x,x,"chebyshev")<=A.MAX_AXIS+1e-10)
    fg=(f<=A.CALIPER+1e-10)&(cdist(s,s,"chebyshev")<=A.MAX_AXIS+1e-10)
    return geo,a,f,ag,fg

def matches(units,domain,mm):
    geo,a,f,ag,fg=mm
    hexes=np.array([u["hex"] for u in units]);realms=np.array([u["realm"] for u in units])
    biomes=np.array([u["biome"] for u in units])
    analog=ag if domain=="annual" else fg
    rows=[];support=[]
    for i,u in enumerate(units):
        base=(hexes!=hexes[i])&(biomes==biomes[i])&analog[i]&(geo[i]>1e-6)
        w=np.flatnonzero(base&(realms==realms[i]))
        x=np.flatnonzero(base&(realms!=realms[i]))
        s=dict(anchor=i,within_candidates=len(w),cross_candidates=len(x),joint_candidates=0)
        if len(w) and len(x):
            ww,xx=np.meshgrid(w,x,indexing="ij")
            w0=ww.ravel();x0=xx.ravel()
            ratio=np.abs(np.log(geo[i,w0]/geo[i,x0]))
            keep=(hexes[w0]!=hexes[x0])&(ratio<=np.log(GEO_RATIO)+1e-10)&ag[w0,x0]&fg[w0,x0]
            s["joint_candidates"]=int(keep.sum())
            if keep.any():
                j=w0[keep];k=x0[keep]
                cost=(ratio[keep]/np.log(GEO_RATIO))**2+(a[j,k]/A.CALIPER)**2+(f[j,k]/A.CALIPER)**2
                # Stable ordering defined by unit IDs, never trait outcomes.
                b=np.lexsort((k,j,cost))[0]
                rows.append(dict(i=i,j=int(j[b]),k=int(k[b]),cost=float(cost[b])))
        support.append(s)
    return rows,support

def pair(u,v,mm,dist,i,j,mode):
    geo,a,f,_,_=mm
    d=u["mu"][mode]-v["mu"][mode];m=D.M
    h1=np.r_[0:m//2,m:m+m//2];h2=np.r_[m//2:m,m+m//2:2*m]
    q=d[0]*d[1]
    tax,_,phy,_,_,_=dist
    return np.array([q[:2*m].sum(),2*q[h1].sum(),2*q[h2].sum(),q[2*m:].sum(),
                     tax[u["hex"],v["hex"]],phy[u["hex"],v["hex"]],geo[i,j],a[i,j],f[i,j]])

def disjoint(rows,units):
    used_hex=set();used_block=set();used_user=set();keep=[]
    for r in sorted(rows,key=lambda p:(p["cost"],p["i"],p["j"],p["k"])):
        us=[units[r[k]] for k in ("i","j","k")]
        h={u["hex"] for u in us};b={u["block"] for u in us};v=set.union(*(u["users"] for u in us))
        if h&used_hex or b&used_block or v&used_user:continue
        keep.append(r);used_hex.update(h);used_block.update(b);used_user.update(v)
    return keep

def summary(sp,domain,units,rows,sup,mm,dist,out):
    for scope in ("all","north","south"):
        allowed={i for i,u in enumerate(units) if scope=="all" or u["hemisphere"]==scope}
        ss=[s for s in sup if s["anchor"] in allowed]
        rr=[r for r in rows if r["i"] in allowed]
        meta=dict(species=sp,domain=domain,anchor_scope=scope)
        chosen=disjoint(rr,units)
        allid=set(r[k] for r in rr for k in ("i","j","k"))
        out["support"].append(dict(**meta,eligible_anchor_units=len(allowed),
             anchors_with_within=sum(s["within_candidates"]>0 for s in ss),
             anchors_with_cross=sum(s["cross_candidates"]>0 for s in ss),
             anchors_with_both=sum(s["within_candidates"]>0 and s["cross_candidates"]>0 for s in ss),
             matched_anchors=len(rr),matched_candidate_triplets=sum(s["joint_candidates"] for s in ss),
             all_endpoint_hexes=len({units[i]["hex"] for i in allid}),
             all_endpoint_blocks=len({units[i]["block"] for i in allid}),
             disjoint_triplets=len(chosen),interval_gate=len(chosen)>=8))
        for label,group in (("all_anchor",rr),("disjoint",chosen)):
            if not group:continue
            if label=="all_anchor":
                h=np.array([units[r["i"]]["hex"] for r in group])
                _,iv,cnt=np.unique(h,return_inverse=True,return_counts=True)
                w=1/cnt[iv];w=w/w.sum()
            else:w=np.ones(len(group))/len(group)
            draw=None
            if label=="disjoint" and len(group)>=8:
                draw=np.random.default_rng(SEED).multinomial(len(group),w,size=399)/len(group)
            for m,mode in enumerate(MODES):
                ww=np.stack([pair(units[r["i"]],units[r["j"]],mm,dist,r["i"],r["j"],m) for r in group])
                xx=np.stack([pair(units[r["i"]],units[r["k"]],mm,dist,r["i"],r["k"],m) for r in group])
                v=xx-ww
                np.testing.assert_allclose(v[:,0],v[:,1:3].mean(1),atol=1e-12)
                for j,name in enumerate(METRICS):
                    lo=hi=np.nan
                    if draw is not None:lo,hi=np.quantile(draw@v[:,j],[.025,.975])
                    out["contrasts"].append(dict(**meta,subset=label,weight=mode,metric=name,
                          within=float(w@ww[:,j]),cross=float(w@xx[:,j]),delta=float(w@v[:,j]),
                          lo=lo,hi=hi,triplets=len(group)))
            a,f=mm[1:3]
            out["balance"].append(dict(**meta,subset=label,triplets=len(group),
                partner_annual_RMS=float(w@np.array([a[r["j"],r["k"]] for r in group])),
                partner_flowering_RMS=float(w@np.array([f[r["j"],r["k"]] for r in group])),
                geo_ratio_max=max(max(mm[0][r["i"],r["j"]],mm[0][r["i"],r["k"]])/min(mm[0][r["i"],r["j"]],mm[0][r["i"],r["k"]]) for r in group)))

def self_test():
    # Opposite fold differences can yield negative cross product; don't truncate.
    p=np.zeros((2,2,2*D.M+3));q=p.copy();q[:,0,0]=1;q[:,1,0]=-1
    a=dict(mu=p,hex=0);b=dict(mu=q,hex=1)
    z=np.zeros((2,2));mm=(z,z,z,z,z);dist=(z,z,z,z,z,z)
    r=pair(a,b,mm,dist,0,1,0)
    np.testing.assert_allclose(r[:3],[-1,-2,0])
    # Same anchor, 100 vs 110 km, matched climate. Different realm contrast.
    u=[dict(hex=i,realm=("A" if i<2 else "B"),biome="1",block=i,users={str(i)}) for i in range(3)]
    geo=np.array([[0,100,110],[100,0,180],[110,180,0]],float)
    z=np.zeros((3,3));ok=np.ones((3,3),bool)
    r,s=matches(u,"annual",(geo,z,z,ok,ok))
    assert any(a["i"]==0 and a["j"]==1 and a["k"]==2 for a in r)
    assert len(disjoint(r,u))==1
    print("PASS signed cross-fold distribution discrepancy, fixed covariate matching, disjoint triplets",flush=True)

def main():
    OUT.mkdir(parents=True,exist_ok=True);T.OUT=OUT
    grid,pr,tree,shared=T.source()
    assert len(shared)==3369 and len(grid)==2647
    auth=A.authority_source((A.ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(A.ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    assert len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all()
    wild["_cell"]=A.angular_cells(wild.latitude,wild.longitude)
    ref_ids=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).obs_id
    assert len(ref_ids)==144178
    land=A.background_mesh(auth)
    wild,land,_=A.apply_original_five_CHELSA(wild,land,source_meta=D.Path("analysis/v4/environment_source_metadata.json"),work=A.ROOT/"private/rasters")
    measured=A.load_three_axis(A.ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[k for k in measured if k!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    items=[];sites=set()
    for sp,f in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,lab,x,t=T.cohort(sp,f.sort_values("obs_id",kind="stable"),env,ref_ids)
        frame=pd.concat((sn,si),ignore_index=True);n=len(sn)
        ab,_=B.exposure(frame);assert np.isfinite(ab).all()
        mu,sd=B.scale_exposure(ab[:n],C.cellweights(sn));ab=(ab-mu)/sd
        a=T.assign(grid,si);sites.update(a)
        eco,rc=ECO.assign(si,C.ECO_ROOT);assert rc["status"]=="SOURCE_GATE_PASSED"
        _,z=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float))
        items.append((sp,si,t,ab[n:],z,a,eco,n))
    assert sum(len(q[1])+q[-1] for q in items)==161089
    dist,row=T.distances(pr,tree,shared,sorted(sites-{""}))
    out={k:[] for k in ("units","support","contrasts","balance")}
    for sp,si,t,u,z,a,eco,_ in items:
        h=np.array([row.get(k,-1) for k in a])
        units=unit_data(sp,si,t,u,z,h,eco,out)
        print(sp,"eligible units",len(units),flush=True)
        if not units:
            for domain in DOMAINS:
                summary(sp,domain,[],[],[],None,dist,out)
            continue
        mm=matrices(units)
        for domain in DOMAINS:
            rr,ss=matches(units,domain,mm)
            summary(sp,domain,units,rr,ss,mm,dist,out)
            print(sp,domain,"matched anchors",len(rr),"disjoint",len(disjoint(rr,units)),flush=True)
    for k,rr in out.items():
        d=pd.DataFrame(rr)
        assert not set(d)&{"obs_id","user_id","siteid","hex","latitude","longitude"}
        d.to_csv(OUT/(k+".csv"),index=False)
    T.receipt("receipt",dict(status="COMPLETE",scope="introduced-only anchored same-vs-cross realm contrast",
         feature_count=2*D.M,bandwidth=D.H,observer_seed=SEED,min_observers_per_half=MIN_HALF_OBSERVERS,
         geo_ratio=GEO_RATIO,annual_flowering_caliper=A.CALIPER,max_axis=A.MAX_AXIS,
         no_outcome_matching=True,all_anchor_descriptive=True,disjoint_min_triplets=8,
         no_new_p_values=True,no_causal_claim=True,aggregate_only=True))
    print(pd.DataFrame(out["support"]).to_string(index=False),flush=True)
    if out["contrasts"]:
        d=pd.DataFrame(out["contrasts"])
        print(d.query("metric == 'joint_crossfit_squared_distance'").to_string(index=False),flush=True)

if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    elif "--source-only" in sys.argv:
        OUT.mkdir(parents=True,exist_ok=True);T.OUT=OUT;T.source()
    else:main()
