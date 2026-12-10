"""Local ecosystem-context contrast, separate from failed realm-level test.
Fixed observer halves, 100 km, both climate domains, no outcome-based match.
No bee-grid restriction, no rarity, no raw exports."""
import sys,json
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v5 import part2_matched_biogeographic_boundary as M
D,T,C,R,F,A,N,ECO,B=M.D,M.T,M.C,M.R,M.F,M.A,M.N,M.ECO,M.B
OUT=A.ROOT/"part2_local_ecoregion_boundary"
SEED=M.SEED
MODES=M.MODES
RADIUS=100.
NAMES=("joint_crossfit_squared_distance","kernel_half_1","kernel_half_2",
       "mean_vector_crossfit_squared_distance","geo_km","annual_RMS","flowering_RMS")

def units_for(sp,si,t,u,eco,out):
    users=si.user_id.astype(str).to_numpy()
    half=np.array([M.fold(v) for v in users])
    block=R.block(si);xyz=R.unit(si.latitude,si.longitude)
    cell=C.cellids(si);region=si.tdwg1.astype(str).to_numpy()
    known=np.all(eco!=ECO.MISSING,axis=1)
    keys=pd.DataFrame(dict(cell=cell,eco=eco[:,0],biome=eco[:,1],realm=eco[:,2],block=block,region=region))
    units=[];cand=[]
    for k,g in keys.loc[known].groupby(list(keys.columns),sort=True):
        ix=g.index.to_numpy();ii=[ix[half[ix]==h] for h in (0,1)]
        counts=[len(np.unique(users[j])) for j in ii]
        w=C.E.weights(users[ix]);pos=w@xyz[ix];norm=np.linalg.norm(pos)
        assert norm>1e-8
        pos/=norm;hem="south" if pos[2]<0 else "north"
        q=dict(cell=int(k[0]),eco=str(k[1]),biome=str(k[2]),realm=str(k[3]),
               block=int(k[4]),region=str(k[5]),hemisphere=hem,
               n=len(ix),eligible=min(counts)>=M.MIN_HALF_OBSERVERS)
        cand.append(q)
        if not q["eligible"]:continue
        units.append(dict(**q,users=set(users[ix]),indices=ii,pos=pos,
                          annual=w@t[ix],flowering=w@u[ix]))
    scopes=["all","north","south",*["realm_"+r for r in sorted(set(eco[known,2]))]]
    def keep(q,scope):
        return scope=="all" or q["hemisphere"]==scope or scope=="realm_"+q["realm"]
    for scope in scopes:
        q=[v for v in cand if keep(v,scope)]
        g=[v for v in units if keep(v,scope)]
        out["units"].append(dict(species=sp,scope=scope,input_records=len(si) if scope=="all" else sum(v["n"] for v in q),
             assigned_records=sum(v["n"] for v in q),candidate_units=len(q),
             eligible_units=len(g),eligible_records=sum(v["n"] for v in g),
             eligible_cells=len({v["cell"] for v in g}),eligible_ecoregions=len({v["eco"] for v in g}),
             eligible_blocks=len({v["block"] for v in g})))
    return units,scopes,users

def matches(units,mm):
    geo,a,f,ag,fg=mm
    eco=np.array([u["eco"] for u in units])
    context=[(u["realm"],u["biome"],u["block"],u["region"]) for u in units]
    rr=[];ss=[]
    for i,u in enumerate(units):
        base=np.array([v==context[i] for v in context])&(geo[i]>1e-6)&(geo[i]<=RADIUS+1e-10)
        w=base&(eco==eco[i]);x=base&(eco!=eco[i])
        both=ag[i]&fg[i]
        s=dict(anchor=i,within_local=int(w.sum()),cross_local=int(x.sum()),
          within_annual=int((w&ag[i]).sum()),cross_annual=int((x&ag[i]).sum()),
          within_flowering=int((w&fg[i]).sum()),cross_flowering=int((x&fg[i]).sum()),
          within_both=int((w&both).sum()),cross_both=int((x&both).sum()),
          triplets_before_ratio=0,triplets_after_ratio=0,triplets_after_partner_annual=0,triplets_final=0)
        j0=np.flatnonzero(w&both);k0=np.flatnonzero(x&both)
        if len(j0) and len(k0):
            jj,kk=np.meshgrid(j0,k0,indexing="ij");j=jj.ravel();k=kk.ravel()
            ratio=np.abs(np.log(geo[i,j]/geo[i,k]))
            keep=ratio<=np.log(M.GEO_RATIO)+1e-10
            s["triplets_before_ratio"]=len(j);s["triplets_after_ratio"]=int(keep.sum())
            keep &= ag[j,k];s["triplets_after_partner_annual"]=int(keep.sum())
            keep &= fg[j,k];s["triplets_final"]=int(keep.sum())
            if keep.any():
                j,k,r=j[keep],k[keep],ratio[keep]
                cost=(r/np.log(M.GEO_RATIO))**2+(a[j,k]/A.CALIPER)**2+(f[j,k]/A.CALIPER)**2
                b=np.lexsort((k,j,cost))[0]
                rr.append(dict(i=i,j=int(j[b]),k=int(k[b]),cost=float(cost[b])))
        ss.append(s)
    return rr,ss

def disjoint(rows,units):
    used_cells=set();used_blocks=set();used_users=set();ans=[]
    for r in sorted(rows,key=lambda p:(p["cost"],p["i"],p["j"],p["k"])):
        q=[units[r[k]] for k in ("i","j","k")]
        cells={v["cell"] for v in q};blocks={v["block"] for v in q}
        users=set.union(*(v["users"] for v in q))
        if cells&used_cells or blocks&used_blocks or users&used_users:continue
        ans.append(r);used_cells.update(cells);used_blocks.update(blocks);used_users.update(users)
    return ans

def pair(u,v,mm,i,j,mode):
    geo,a,f=mm[:3];m=D.M
    d=u["mu"][mode]-v["mu"][mode];q=d[0]*d[1]
    h1=np.r_[0:m//2,m:m+m//2];h2=np.r_[m//2:m,m+m//2:2*m]
    return np.array([q[:2*m].sum(),2*q[h1].sum(),2*q[h2].sum(),q[2*m:].sum(),
                     geo[i,j],a[i,j],f[i,j]])

def summarize(sp,units,scopes,rr,ss,mm,out):
    for scope in scopes:
        ids={i for i,u in enumerate(units) if scope=="all" or scope==u["hemisphere"] or scope=="realm_"+u["realm"]}
        s=[v for v in ss if v["anchor"] in ids];r=[v for v in rr if v["i"] in ids];d=disjoint(r,units)
        allids={v[k] for v in r for k in ("i","j","k")}
        meta=dict(species=sp,scope=scope)
        row=dict(**meta,eligible_anchors=len(ids),matched_anchors=len(r),disjoint_triplets=len(d),
                 endpoint_cells=len({units[i]["cell"] for i in allids}),
                 endpoint_ecoregions=len({units[i]["eco"] for i in allids}),
                 endpoint_blocks=len({units[i]["block"] for i in allids}),interval_gate=len(d)>=8)
        for k in ("local","annual","flowering","both"):
            row["anchors_with_within_"+k]=sum(v["within_"+k]>0 for v in s)
            row["anchors_with_cross_"+k]=sum(v["cross_"+k]>0 for v in s)
            row["anchors_with_both_"+k]=sum(v["within_"+k]>0 and v["cross_"+k]>0 for v in s)
        for k in ("triplets_before_ratio","triplets_after_ratio","triplets_after_partner_annual","triplets_final"):
            row[k]=sum(v[k] for v in s);row["anchors_"+k]=sum(v[k]>0 for v in s)
        out["support"].append(row)
        for label,g in (("all_anchor",r),("disjoint",d)):
            if not g:continue
            if label=="all_anchor":
                h=[units[v["i"]]["cell"] for v in g];_,iv,cnt=np.unique(h,return_inverse=True,return_counts=True)
                w=1/cnt[iv];w=w/w.sum()
            else:w=np.ones(len(g))/len(g)
            draw=None
            if label=="disjoint" and len(g)>=8:
                draw=np.random.default_rng(SEED).multinomial(len(g),w,size=399)/len(g)
            for m,mode in enumerate(MODES):
                ww=np.stack([pair(units[v["i"]],units[v["j"]],mm,v["i"],v["j"],m) for v in g])
                xx=np.stack([pair(units[v["i"]],units[v["k"]],mm,v["i"],v["k"],m) for v in g])
                delta=xx-ww
                np.testing.assert_allclose(delta[:,0],delta[:,1:3].mean(1),atol=1e-12)
                for j,name in enumerate(NAMES):
                    lo=hi=np.nan
                    if draw is not None:lo,hi=np.quantile(draw@delta[:,j],[.025,.975])
                    out["contrasts"].append(dict(**meta,subset=label,weight=mode,metric=name,
                        within=float(w@ww[:,j]),cross=float(w@xx[:,j]),delta=float(w@delta[:,j]),
                        lo=lo,hi=hi,triplets=len(g)))
            geo,a,f=mm[:3]
            out["balance"].append(dict(**meta,subset=label,triplets=len(g),
                partner_annual_RMS=float(w@np.array([a[v["j"],v["k"]] for v in g])),
                partner_flowering_RMS=float(w@np.array([f[v["j"],v["k"]] for v in g])),
                max_geo_ratio=max(max(geo[v["i"],v["j"]],geo[v["i"],v["k"]])/min(geo[v["i"],v["j"]],geo[v["i"],v["k"]]) for v in g)))

def species(sp,sn,si,t,u,eco,out):
    units,scopes,users=units_for(sp,si,t,u,eco,out)
    if not units:
        summarize(sp,units,scopes,[],[],None,out);return
    mm=M.matrices(units)
    rr,ss=matches(units,mm)
    print(sp,"eligible units",len(units),"matched anchors",len(rr),"disjoint",len(disjoint(rr,units)),flush=True)
    # Only after fixed matching is complete, evaluate observed trait embeddings.
    if rr:
        _,z=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float))
        p=np.column_stack((D.phi(z),z))
        needed={v[k] for v in rr for k in ("i","j","k")}
        for i in needed:
            u=units[i];mu=np.empty((2,2,p.shape[1]))
            for h,j in enumerate(u["indices"]):
                mu[0,h]=C.E.weights(users[j])@p[j]
                mu[1,h]=p[j].mean(0)
            u["mu"]=mu
    summarize(sp,units,scopes,rr,ss,mm,out)

def self_test():
    u=[dict(cell=i,eco="A" if i<2 else "B",realm="R",biome="1",
            region="T",block=0,users={str(i)}) for i in range(3)]
    geo=np.array([[0,50,55],[50,0,80],[55,80,0]],float)
    z=np.zeros((3,3));ok=np.ones((3,3),bool)
    r,s=matches(u,(geo,z,z,ok,ok))
    assert any(v["i"]==0 and v["j"]==1 and v["k"]==2 for v in r)
    assert len(disjoint(r,u))==1
    bad=geo.copy();bad[0,2]=bad[2,0]=110
    r,s=matches(u,(bad,z,z,ok,ok));assert not any(v["i"]==0 for v in r)
    off=ok.copy();off[1,2]=off[2,1]=False
    r,s=matches(u,(geo,z,z,ok,off));assert not any(v["i"]==0 for v in r)
    p=np.zeros((2,2,2*D.M+3));q=p.copy();q[:,0,0]=1;q[:,1,0]=-1
    np.testing.assert_allclose(pair(dict(mu=p),dict(mu=q),(geo,z,z),0,1,0)[:3],[-1,-2,0])
    print("PASS local radius, dual climate gates, disjoint support, signed kernel discrepancy",flush=True)

def main():
    OUT.mkdir(parents=True,exist_ok=True);T.OUT=OUT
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
    out={k:[] for k in ("units","support","contrasts","balance")};total=0
    for sp,f in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,lab,x,t=T.cohort(sp,f.sort_values("obs_id",kind="stable"),env,ref_ids)
        frame=pd.concat((sn,si),ignore_index=True);n=len(sn);total+=len(frame)
        ab,_=B.exposure(frame);assert np.isfinite(ab).all()
        mu,sd=B.scale_exposure(ab[:n],C.cellweights(sn));ab=(ab-mu)/sd
        eco,rc=ECO.assign(si,C.ECO_ROOT);assert rc["status"]=="SOURCE_GATE_PASSED"
        expected={"Cirsium arvense":39968,"Cirsium vulgare":43567}
        assert int((eco[:,0]!=ECO.MISSING).sum())==expected[sp]
        species(sp,sn,si,t,ab[n:],eco,out)
    assert total==161089
    for k,rr in out.items():
        df=pd.DataFrame(rr)
        assert not set(df)&{"obs_id","user_id","siteid","hex","cell","eco","latitude","longitude"}
        df.to_csv(OUT/(k+".csv"),index=False)
    T.receipt("receipt",dict(status="COMPLETE",scope="introduced local same-vs-cross RESOLVE ecoregion within macro context",
        eligible=total,radius_km=RADIUS,ratio=M.GEO_RATIO,min_observers_per_half=M.MIN_HALF_OBSERVERS,
        bandwidth=D.H,feature_count=2*D.M,caliper=A.CALIPER,max_axis=A.MAX_AXIS,
        both_climate_domains=True,disjoint_min_triplets=8,no_bee_grid_filter=True,
        no_outcome_matching=True,no_new_p_values=True,aggregate_only=True,no_causal_claim=True))
    print(pd.DataFrame(out["support"]).to_string(index=False),flush=True)
    if out["contrasts"]:print(pd.DataFrame(out["contrasts"]).query("metric=='joint_crossfit_squared_distance'").to_string(index=False),flush=True)
if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
