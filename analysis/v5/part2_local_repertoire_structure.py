"""R4 local repertoire structure: independent-observer audit of R3 central rarity.

Keep the original R-cell native Gaussian references and three continuous traits.
The geographic units define hierarchical localities, not independent plants.
Measured observation vectors, not just medians, enter rarity and heldout scores.
No frequency-bin search, new p-values or new R hypervolume fits.
"""
from pathlib import Path
import json,sys
import numpy as np
import pandas as pd
from analysis.v5 import part2_rarity_distance as Q
G,R,F,A,E=Q.G,Q.R,Q.F,Q.A,Q.E
ROOT=Q.ROOT
OUT=ROOT/"part2_local_repertoire_structure"
SEED=20261209
MIN_USERS=E.MIN_USERS
DRAWS=8
assert MIN_USERS==8
DIMS=Q.DIMS
METRICS=("median_rarity","observed_nearest_median_rarity","mean_observation_rarity",
         "median_minus_mean","observed_nearest_minus_mean","median_minus_observed_nearest",
         "within_local_trace")
MODES=("all_observer_balanced","eight_observers_rarefied")

def percentile(reference,x):
    # Common transform of mean-over-split negative log density. The same
    # empirical CDF is applied to actual observations and every prototype.
    a=np.sort(reference)
    return (np.searchsorted(a,x,side="left")+np.searchsorted(a,x,side="right"))/(2*len(a))

def median(z,w):
    out=[]
    for j in range(z.shape[1]):
        ix=np.argsort(z[:,j],kind="stable")
        c=np.cumsum(w[ix])
        out.append(z[ix[min(len(ix)-1,np.searchsorted(c,.5,side="left"))],j])
    return np.asarray(out)

def representative(z,w,sd):
    m=median(z,w)
    d=np.sum(((z-m)/sd)**2,axis=1)
    k=int(np.argmin(d))
    center=w@z
    trace=float(w@np.sum(((z-center)/sd)**2,axis=1))
    return m,k,trace,float(d[k])

def make_cases(si,rc,idx,sd,rng):
    y=si[G.T].to_numpy(float)
    users=si.user_id.to_numpy();fold=E.obs_fold(users)
    cases=[];eligible=[];support=[]
    for k in range(len(rc)):
        ii=np.flatnonzero(idx==k)
        halves=[ii[fold[ii]==h] for h in (0,1)]
        uu=[np.unique(users[a]) for a in halves]
        assert not set(uu[0])&set(uu[1])
        ok=min(map(len,uu))>=MIN_USERS
        support.append((k,len(ii),len(uu[0]),len(uu[1]),ok))
        if not ok:continue
        eligible.append(k)
        for h,ix in enumerate(halves):
            people=uu[h]
            roster={u:ix[users[ix]==u] for u in people}
            for mode,nrep in ((MODES[0],1),(MODES[1],DRAWS)):
                for rep in range(nrep):
                    if mode==MODES[0]:
                        use=ix;w=E.weights(users[use])
                    else:
                        chosen=rng.choice(people,MIN_USERS,replace=False)
                        use=np.array([rng.choice(roster[u]) for u in chosen])
                        w=np.ones(MIN_USERS)/MIN_USERS
                    m,j,tr,dist=representative(y[use],w,sd)
                    cases.append(dict(cell=k,half=h,mode=mode,rep=rep,use=use,w=w,median=m,
                       nearest=use[j],trace=tr,nearest_sqdist=dist))
    return cases,np.asarray(eligible,int),support

def replay_scores(n,i,si,rc,cases,oldrank,sp):
    proto=np.array([np.r_[rc.iloc[v["cell"]][list(G.VARIABLES)].to_numpy(float),v["median"]] for v in cases])
    if not cases:proto=np.empty((0,len(DIMS)))
    qs=[i[DIMS].to_numpy(float),si[DIMS].to_numpy(float),rc[DIMS].to_numpy(float)]
    if len(proto):qs.append(proto)
    accum=[np.zeros((len(z),2)) for z in qs]
    splits=G.native_splits(n.block.to_numpy());assert len(splits)==32
    for j,(tr,cal) in enumerate(splits):
        assert not set(n.block.to_numpy()[tr])&set(n.block.to_numpy()[cal])
        for a,b in zip(accum,Q.density_scores(n.iloc[tr],qs)):a+=b/32
        if (j+1)%8==0:print(sp,"R3 reference draw",j+1,flush=True)
    r=G.rank_test(sp,"geographic_32_splits",accum[0][:,0],accum[0][:,1],i.block.to_numpy())
    ref=oldrank[(oldrank.species==sp)&(oldrank.scope=="geographic_32_splits")].iloc[0]
    np.testing.assert_allclose([r["rho_within_region"],r["p"]],[ref.rho_within_region,ref.p],atol=1e-10)
    return accum,r

def observer_support(sp,p,si,idx,support,out):
    tab=pd.DataFrame(support,columns=["cell_index","records","users0","users1","eligible"])
    assert tab.records.sum()==len(si)
    for scope,mask in (("all",np.ones(len(p),bool)),("north",p.south.to_numpy()==0),("south",p.south.to_numpy()==1)):
        a=tab.loc[mask];b=a[a.eligible]
        m=np.isin(idx,b.cell_index)
        out["support"].append(dict(species=sp,scope=scope,total_cells=len(a),total_records=int(a.records.sum()),
            eligible_cells=len(b),eligible_records=int(b.records.sum()),eligible_blocks=p.loc[b.cell_index,"block"].nunique(),
            eligible_strata=p.loc[b.cell_index,"group"].nunique(),distinct_eligible_observers=si.loc[m,"user_id"].nunique(),
            min_observers_each_half=MIN_USERS))
    # Coverage only; no cells, coordinates or individual records are exported.

def half_table(cases,sc,rawrank):
    rows=[]
    for q,v in enumerate(cases):
        m=float(sc[q]);a=float(rawrank[v["nearest"]]);b=float(v["w"]@rawrank[v["use"]])
        rows.append(dict(cell=v["cell"],half=v["half"],mode=v["mode"],rep=v["rep"],
            median_rarity=m,observed_nearest_median_rarity=a,mean_observation_rarity=b,
            median_minus_mean=m-b,observed_nearest_minus_mean=a-b,median_minus_observed_nearest=m-a,
            within_local_trace=v["trace"],nearest_median_sqdistance=v["nearest_sqdist"]))
    return pd.DataFrame(rows)

def projection(sp,mode,scope,fold,p,df,scale,out):
    # Same common raw-reference percentile transform, same x and weights.
    # Linear projections of the signed gaps give paired slope contrasts.
    idx=df.index.to_numpy(int)
    a=p.iloc[idx].copy().reset_index(drop=True)
    y=df[list(METRICS)].to_numpy(float)
    a["geo_z"]=a.geo/scale
    x=a[["climate_rank","geo_z"]].to_numpy(float)
    w=Q.weights(a,"records")
    beta={}
    for j,k in enumerate(METRICS):
        m,b,l,h=Q.weighted_fit(a,x,y[:,j],w)
        base=dict(species=sp,mode=mode,scope=scope,observer_half=fold,
                  outcome=k,geo_log_km_scale=scale,**m)
        for t,term in enumerate(("climate_rarity","geographic_distance")):
            out["slopes"].append(dict(**base,term=term,estimate=float(b[t]) if b is not None else np.nan,
                                       lo=float(l[t]) if l is not None else np.nan,
                                       hi=float(h[t]) if h is not None else np.nan))
        if b is not None:beta[k]=b
    if len(beta)==len(METRICS):
        for target,a1,a2 in (("median_minus_mean","median_rarity","mean_observation_rarity"),
             ("observed_nearest_minus_mean","observed_nearest_median_rarity","mean_observation_rarity"),
             ("median_minus_observed_nearest","median_rarity","observed_nearest_median_rarity")):
            np.testing.assert_allclose(beta[target],beta[a1]-beta[a2],atol=1e-10)
    # All-observation within-local dispersion is descriptive, not a selection
    # coefficient or evidence of a causal variance-mediated mechanism.

def heldout(sp,si,p,cases,sd,out):
    y=si[G.T].to_numpy(float)/sd
    # Disjoint observer halves globally. Predict raw target photographs from
    # the other half's local median versus mean of other eligible-locality
    # medians in the same broad stratum (excluding the target locality).
    for mode in MODES:
        sub=[v for v in cases if v["mode"]==mode]
        reps=1 if mode==MODES[0] else DRAWS
        rows=[]
        for rep in range(reps):
            q=[v for v in sub if v["rep"]==rep]
            by={(v["cell"],v["half"]):v for v in q}
            assert len(by)==len(q)
            for h in (0,1):
                tr=[v for v in q if v["half"]==h]
                gs={}
                for v in tr:gs.setdefault(p.iloc[v["cell"]].group,[]).append(v)
                for vs in gs.values():
                    if len(vs)<2:continue
                    centers=np.stack([v["median"]/sd for v in vs])
                    sums=centers.sum(0)
                    for j,v in enumerate(vs):
                        k=v["cell"];b=by[k,1-h];z=y[b["use"]];w=b["w"]
                        assert not set(si.user_id.to_numpy()[v["use"]])&set(si.user_id.to_numpy()[b["use"]])
                        a=float(w@np.sum((z-centers[j])**2,axis=1)/3)
                        other=(sums-centers[j])/(len(vs)-1)
                        c=float(w@np.sum((z-other)**2,axis=1)/3)
                        rows.append(dict(cell=k,rep=rep,half=h,local_mse=a,other_localities_mse=c,gain=c-a))
        if not rows:continue
        d=pd.DataFrame(rows).groupby("cell",sort=True)[["local_mse","other_localities_mse","gain"]].mean()
        for scope,m in (("all",np.ones(len(d),bool)),("north",p.loc[d.index,"south"].to_numpy()==0),("south",p.loc[d.index,"south"].to_numpy()==1)):
            z=d.loc[m];a=p.loc[z.index].reset_index(drop=True)
            if len(z)==0:continue
            w=Q.weights(a,"records")
            for k in ("local_mse","other_localities_mse","gain"):
                q=E.estimate(z[k].to_numpy(float),a.block.to_numpy(),w,SEED)
                out["observer_holdout"].append(dict(species=sp,mode=mode,scope=scope,metric=k,
                    eligible_strata=a.group.nunique(),**q))

def analyze(sp,raw,old,oldrank,out,index):
    sn0=old.loc[old.range_state=="native"].dropna(subset=list(G.VARIABLES))
    si0=old.loc[old.range_state=="introduced"].dropna(subset=list(G.VARIABLES))
    n=G.make_joint_cells(sn0);i=G.make_joint_cells(si0)
    assert (len(n),len(i))==G.EXPECTED[sp][:2]
    sn,si=[R.eligible(raw.loc[raw.range_state==k]) for k in A.RANGES]
    assert (len(sn),len(si))==F.COUNTS[sp]
    for q in (sn,si):
        np.testing.assert_allclose(q[G.T].to_numpy(float),q[R.cols()].to_numpy(float)[:,[1,0,2]],rtol=0,atol=1e-10)
    rc,idx=Q.raw_cell_table(si)
    assert len(rc)=={"Cirsium arvense":897,"Cirsium vulgare":1188}[sp]
    p=Q.meta(rc,n,False)
    sd=n[G.T].to_numpy(float).std(0);assert (sd>0).all()
    cases,eligible,support=make_cases(si,rc,idx,sd,np.random.default_rng(SEED+index*1000))
    observer_support(sp,p,si,idx,support,out)
    scores,r=replay_scores(n,i,si,rc,cases,oldrank,sp)
    out["historical_replay"].append(dict(species=sp,rho=r["rho_within_region"],p=r["p"],cells=r["cells"],blocks=r["blocks"]))
    if len(eligible)==0:return
    rawrank=percentile(scores[1][:,1],scores[1][:,1])
    p["climate_rank"]=percentile(scores[1][:,0],scores[2][:,0])
    table=half_table(cases,percentile(scores[1][:,1],scores[3][:,1]),rawrank)
    a=p.iloc[eligible].reset_index(drop=True)
    w=Q.weights(a,"records")
    scale=float(np.sqrt(np.average(R.center(a.geo.to_numpy(),a.group.to_numpy(),w)**2,weights=w)))
    assert scale>1e-10
    for mode in MODES:
        df=table[table["mode"]==mode]
        # Average rarefaction draws first; repeated draws are not independent.
        b=df.groupby(["cell","half"],sort=True)[list(METRICS)+["nearest_median_sqdistance"]].mean()
        assert len(b)==2*len(eligible)
        for h in ("both",0,1):
            z=b.groupby("cell").mean() if h=="both" else b.xs(h,level="half")
            assert np.array_equal(z.index.to_numpy(),eligible)
            for scope,m in (("all",np.ones(len(z),bool)),("north",p.loc[z.index,"south"].to_numpy()==0),("south",p.loc[z.index,"south"].to_numpy()==1)):
                if not m.any():continue
                v=z.loc[m];aa=p.loc[v.index].reset_index(drop=True);w=Q.weights(aa,"records")
                projection(sp,mode,scope,str(h),p,v,scale,out)
                if h=="both":
                    for k in list(METRICS)+["nearest_median_sqdistance"]:
                        out["profile"].append(dict(species=sp,mode=mode,scope=scope,metric=k,
                            **E.estimate(v[k].to_numpy(float),aa.block.to_numpy(),w,SEED)))
    heldout(sp,si,p,cases,sd,out)
    print(sp,"eligible observed localities",len(eligible),"records",int(np.isin(idx,eligible).sum()),flush=True)

def self_test():
    z=np.array([[0.,2.,0.],[2.,0.,0.],[0.,0.,2.]])
    w=np.ones(3)/3
    m,j,tr,d=representative(z,w,np.ones(3))
    np.testing.assert_allclose(m,[0,0,0])
    assert d==4 and tr>0 and np.array_equal(z[j],z[0])
    np.testing.assert_allclose(percentile(np.array([0.,1.,1.,2.]),[0,1,2]),[.125,.5,.875])
    # Same linear projection must add across signed score gaps.
    rng=np.random.default_rng(3);g=np.repeat(np.arange(10),10)
    p=pd.DataFrame(dict(group=g.astype(str),block=g,observer=np.arange(len(g)).astype(str)))
    x=rng.normal(size=(len(g),2));a=x@np.array([.4,.1])+g;b=x@np.array([-.2,.3])+g
    ws=Q.weights(p,"records")
    ba=Q.weighted_fit(p,x,a,ws)[1];bb=Q.weighted_fit(p,x,b,ws)[1]
    np.testing.assert_allclose(Q.weighted_fit(p,x,a-b,ws)[1],ba-bb,atol=1e-10)
    print("PASS synthetic median not observed, real nearest prototype, common percentile, paired slope identities",flush=True)

def main():
    OUT.mkdir(parents=True,exist_ok=True)
    auth=G.authority_source((ROOT/"private/authority350.zip").read_bytes())
    raw=pd.read_csv(ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    assert len(raw)==297622 and raw.obs_id.is_unique and raw.user_id.notna().all()
    raw["_cell"]=G.angular_cells(raw.latitude,raw.longitude)
    land=G.background_mesh(auth)
    raw,land,_=G.apply_original_five_CHELSA(raw,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=ROOT/"private/rasters")
    m=A.load_three_axis(ROOT/"private/original-measured.csv.gz")
    raw=raw.drop(columns=[k for k in m if k!="obs_id"],errors="ignore").merge(m,on="obs_id",how="left",validate="one_to_one")
    raw=raw.sort_values("obs_id",kind="stable")
    old=raw.drop_duplicates(["taxon_name","range_state","_cell","user_id"]).copy()
    assert len(old)==144178
    with Q.load_ref(Q.REF,Q.G_SHA) as z:oldrank=Q.read(z,"rank")
    out={k:[] for k in ("historical_replay","support","slopes","profile","observer_holdout")}
    for j,(sp,f) in enumerate(raw.groupby("taxon_name",sort=True)):
        analyze(sp,f,old.loc[old.taxon_name==sp],oldrank,out,j)
    assert len(out["historical_replay"])==2
    for k,v in out.items():
        d=pd.DataFrame(v)
        assert not set(d)&{"cell","cell_index","block","group","obs_id","user_id","latitude","longitude","observer"}
        d.to_csv(OUT/(k+".csv"),index=False)
        if k=="slopes" and len(d):
            d=d[(d.observer_half=="both")&(d.term=="climate_rarity")]
        print(k+"\n"+d.to_string(index=False),flush=True)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",source_records=161089,
       historical_reference="32 original native cell Gaussian h=.5 geographic splits; exact rho/P replay",
       geographic_units="same raw localities 1 degree x TDWG x hemisphere x block; no one-to-one matching",
       observer_split="original V19 global observer hash; disjoint observers; >=8 each half",
       rarefaction="fixed 8 draws, eight distinct observers/half, one observation each; average draws first",
       rarity="common all-introduced-observation mid-CDF of mean negative log density; same transform for all summaries",
       projections="within destination/block/hemisphere climate rank and nearest native cell log distance; paired signed gaps",
       heldout="predict raw traits from other observer half local median vs mean of other locality medians in stratum",
       limitations="conditional retrospective descriptive audit, no true populations, genetic selection, fitness or adaptation mechanism",
       intervals="399 conditional spatial-block bootstrap; >=8 blocks; no new p values",aggregate_only=True),indent=2)+"\n")
if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
