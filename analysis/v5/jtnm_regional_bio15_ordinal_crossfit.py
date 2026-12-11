"""Climate-conditioned ordinal signature with disjoint original-record roles.
Aggregate-only, no new fitted niche model or rank-density bandwidth.
"""
import hashlib,json,sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from analysis.v5 import jtnm_regional_bio15_rank_first as RF
from analysis.v5 import jtnm_ordinal_crossfit_core as C
G,J,M,Q=RF.G,RF.J,RF.M,RF.Q
A,N,T,F,R=RF.A,RF.N,RF.T,RF.F,RF.R
KEY=RF.KEY
INTRO,NATIVE=RF.INTRO,RF.NATIVE
SUPPORTS=("role_supported","stable")
METRICS=("mean",)+C.FEATURES
TYPES=("naive","cross","disagreement")
ENDPOINTS=tuple(t+"_"+m for t in TYPES for m in METRICS)
OUT=A.ROOT/"regional_bio15_ordinal_crossfit"
REGIONAL_SHA="98b387377f4294ccf0513053c9dd0ad57fd54b8ceca3585fe6f2f7abc0103541"
WHOLE_SHA="1b576537093f24947a9485dc6d08566061ebc9f4772278e677a168cdaecc4f0c"

def close(a,b):np.testing.assert_allclose(a,b,atol=C.TOL,rtol=0)
def seed(key,r):return int.from_bytes(hashlib.sha256(repr((20261211,"ordinal",key,r)).encode()).digest()[:8],"little")
def labels(n,key):return [C.role_labels(n,seed(key,r)) for r in range(C.N_SPLITS)]
def arm(t,k,groups):
    assert len(t)==len(k)>0 and len(groups)==C.N_SPLITS
    p=k.sum(0)/len(t);sq=(k*k).sum(0)/(len(t)**2)
    ess=np.divide(p*p,sq,out=np.zeros_like(p),where=sq>0)
    close(p.sum(),1.)
    sig=[];valid=[];re=[]
    for lab in groups:
        a,b,c=C.signature(t,k,lab);sig.append(a);valid.append(b);re.append(c)
    return dict(n=len(t),p=p,ess=ess,sig=np.stack(sig),valid=np.logical_and.reduce(valid),role_ess=np.min(re,axis=0))

def pair(a,b):
    m=np.minimum(a["p"],b["p"]);alpha=float(m.sum())
    orig=(a["ess"]>=20)&(b["ess"]>=20)
    role=(m>0)&a["valid"]&b["valid"]
    stable=role&orig&(a["role_ess"]>=2)&(b["role_ess"]>=2)
    assert np.all(~stable|role)
    rows=[]
    for support,ok in zip(SUPPORTS,(role,stable)):
        w=m[ok];mass=float(w.sum())
        row=dict(support=support,status="COMPLETE" if mass>0 else "NO_COMMON_MASS",
            reference_records=a["n"],target_records=b["n"],full_common_mass=alpha,
            original_ESS20_mass=float(m[orig].sum()),common_mass=mass,
            retained_fraction=mass/alpha if alpha>0 else 0.,slices=int(ok.sum()))
        if not mass>0:rows.append((row,[]));continue
        w=w/mass
        row.update(reference_mean_ESS=float(w@a["ess"][ok]),target_mean_ESS=float(w@b["ess"][ok]),
            reference_min_role_ESS=float(a["role_ess"][ok].min()),target_min_role_ESS=float(b["role_ess"][ok].min()),
            reference_mean_min_role_ESS=float(w@a["role_ess"][ok]),target_mean_min_role_ESS=float(w@b["role_ess"][ok]))
        reps=[]
        for r in range(C.N_SPLITS):
            u,v=a["sig"][r],b["sig"][r]
            n,c,g=C.distance(u,v);vv=np.stack([w@n[ok],w@c[ok],w@g[ok]])
            values=np.column_stack((vv.mean(axis=1),vv))
            z=dict(split=r+1)
            for j,typ in enumerate(TYPES):
                for l,metric in enumerate(METRICS):z[typ+"_"+metric]=float(values[j,l])
            close(values[0],values[1]+values[2]);assert (values[2]>=-C.TOL).all()
            reps.append(z)
        for ep in ENDPOINTS:row[ep]=float(np.mean([z[ep] for z in reps]))
        for metric in METRICS:
            s=[z["cross_"+metric] for z in reps]
            row["cross_"+metric+"_min"]=min(s);row["cross_"+metric+"_max"]=max(s)
            row["cross_"+metric+"_positive_splits"]=int(sum(x>0 for x in s))
            close(row["naive_"+metric],row["cross_"+metric]+row["disagreement_"+metric])
        rows.append((row,reps))
    return rows

def save(meta,rows,out,whole=False):
    dest="whole" if whole else "regional";sp="whole_splits" if whole else "splits"
    for row,reps in rows:
        out[dest].append(dict(**meta,**row))
        for r in reps:out[sp].append(dict(**meta,support=row["support"],**r))

def recheck(rows,prior):
    for row,_ in rows:
        close(row["full_common_mass"],prior.loc["all_common"].full_common_mass)
        close(row["original_ESS20_mass"],prior.loc["ESS20"].common_mass)
        if "reference_records" in prior.columns:
            assert row["reference_records"]==int(prior.loc["all_common"].reference_records)
            assert row["target_records"]==int(prior.loc["all_common"].target_records)
    return max(abs(rows[0][0]["full_common_mass"]-prior.loc["all_common"].full_common_mass),
               abs(rows[0][0]["original_ESS20_mass"]-prior.loc["ESS20"].common_mass))

def species(sp,sn,si,x,t,env,wild,old,out):
    selected,means,reg,whole=old
    y,z=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float))
    j=M.AXES.index("chelsa_bio15");grid=Q.grid_for(x[:,j],t[:,j])
    k,l=Q.kernel(x[:,j],grid),Q.kernel(t[:,j],grid)
    native_groups=labels(len(y),(sp,"whole_native"))
    ref=arm(y,k,native_groups);intro=arm(z,l,labels(len(z),(sp,"whole_introduced")))
    rows=pair(ref,intro)
    b=whole.loc[sp].copy();b["reference_records"]=len(y);b["target_records"]=len(z)
    e=recheck(rows,b);out["replay"].append(dict(species=sp,comparison="whole",region="",max_overlap_replay_error=e))
    save(dict(species=sp),rows,out,whole=True)
    seen=set()
    for comp,f,t0,k0 in ((INTRO,si,z,l),(NATIVE,sn,y,k)):
        for scale,region,continent,mask in G.S.groups(f):
            key=(sp,comp,scale,region,continent)
            if key not in selected:continue
            mask=np.asarray(mask,bool);target=arm(t0[mask],k0[mask],labels(int(mask.sum()),key+("target",)))
            base=ref if comp==INTRO else arm(y[~mask],k[~mask],[g[~mask] for g in native_groups])
            bm=y if comp==INTRO else y[~mask]
            q=means.loc[key].set_index("endpoint")
            assert len(q)==3 and int(q.target_records.iloc[0])==target["n"]
            for j0,trait in enumerate(G.TRAITS):
                row=q.loc["mean_"+trait]
                close([bm[:,j0].mean(),t0[mask,j0].mean()],[row.reference,row.target])
            rows=pair(base,target);e=recheck(rows,reg.loc[key])
            out["replay"].append(dict(species=sp,comparison=comp,region=region,max_overlap_replay_error=e))
            save(dict(zip(KEY,key)),rows,out)
            seen.add(key);print("ORDINAL_REGION",sp,comp,region,len(seen),flush=True)
    assert seen=={k for k in selected if k[0]==sp}

def rho(n,y):
    return float(spearmanr(n,y).statistic) if len(n)>2 and len(set(n))>1 and len(set(y))>1 else None

def summarize(d,prior_pairs):
    rows=[];matched=[];ms=[]
    for sp,g in d.groupby("species",sort=True):
        for scope,a in RF.scopes(g):
            for support,s in a.groupby("support",sort=True):
                z=s[s.status.eq("COMPLETE")]
                r=dict(species=sp,scope=scope,support=support,regions=len(s),complete=len(z),
                    mean_overlap=float(s.full_common_mass.mean()),mean_retained_fraction=float(s.retained_fraction.mean()))
                for ep in ENDPOINTS:
                    r["mean_"+ep]=float(z[ep].mean()) if len(z) else None
                    r["weighted_"+ep]=float(np.average(z[ep],weights=z.target_records)) if len(z) else None
                    r["positive_"+ep]=int((z[ep]>0).sum())
                    r["count_rho_"+ep]=rho(z.target_records,z[ep]) if len(z) else None
                rows.append(r)
        ix=g.set_index(["comparison","region","support"]);assert ix.index.is_unique
        old=prior_pairs[prior_pairs.species.eq(sp)]
        for (scope,rule),s in old.groupby(["scope","rule"],sort=True):
            for support in SUPPORTS:
                block=[]
                for row in s.itertuples(index=False):
                    x,y=ix.loc[(INTRO,row.introduced_region,support)],ix.loc[(NATIVE,row.native_region,support)]
                    assert x.target_records==row.introduced_records and y.target_records==row.native_records
                    close([x.full_common_mass,y.full_common_mass],[row.introduced_overlap,row.native_overlap])
                    r=dict(species=sp,scope=scope,rule=rule,support=support,introduced_region=row.introduced_region,
                        native_region=row.native_region,introduced_records=int(x.target_records),native_records=int(y.target_records),
                        absolute_overlap_difference=float(row.absolute_overlap_difference),
                        absolute_log2_count_ratio=float(row.absolute_log2_count_ratio),
                        introduced_retained_fraction=float(x.retained_fraction),native_retained_fraction=float(y.retained_fraction),
                        status="COMPLETE" if x.status==y.status=="COMPLETE" else "NO_COMMON_MASS")
                    if r["status"]=="COMPLETE":
                        for ep in ENDPOINTS:
                            r[ep+"_introduced"]=float(x[ep]);r[ep+"_native"]=float(y[ep]);r[ep+"_delta"]=float(x[ep]-y[ep])
                        block.append(r)
                    matched.append(r)
                h=pd.DataFrame(block)
                for ep in ENDPOINTS:
                    r=dict(species=sp,scope=scope,rule=rule,support=support,endpoint=ep,pairs=len(s),complete=len(h))
                    if len(h):
                        a=h[ep+"_delta"].to_numpy();n=len(a)
                        r.update(mean_delta=float(a.mean()),median_delta=float(np.median(a)),
                            positive_pairs=int((a>0).sum()),negative_pairs=int((a<0).sum()),
                            mean_introduced=float(h[ep+"_introduced"].mean()),mean_native=float(h[ep+"_native"].mean()))
                        if n>1:
                            r["leave_one_pair_min"]=float(((a.sum()-a)/(n-1)).min())
                            r["leave_one_pair_max"]=float(((a.sum()-a)/(n-1)).max())
                    ms.append(r)
    return pd.DataFrame(rows),pd.DataFrame(matched),pd.DataFrame(ms)

def selftest():
    r=C.selftest()
    rng=np.random.default_rng(61);t=rng.normal(size=(48,3));x=rng.normal(0,.3,len(t))
    grid=Q.grid_for(x,x);k=Q.kernel(x,grid);lab=labels(len(t),("test",))
    a=arm(t,k,lab);b=arm(np.exp(t),k,lab)
    for row,_ in pair(a,b):
        if row["status"]=="COMPLETE":close([row[ep] for ep in ENDPOINTS],0.)
    # Disjoint climate support. No substitution of zeros for distance.
    grid=Q.grid_for(x,x+30);a=arm(t,Q.kernel(x,grid),lab);b=arm(t,Q.kernel(x+30,grid),lab)
    assert all(row["status"]=="NO_COMMON_MASS" for row,_ in pair(a,b))
    print("ORDINAL_SELFTEST",json.dumps(r),flush=True)

def main():
    prior=G.load("regional234.zip","02615e39ee78e2e775d924c4cf0e9a2370cae81139a21614944c73bd2bb866a2","regional","cohort")
    assert len(prior)==7839
    prior=prior[prior.weight.eq("record")&prior.endpoint.isin(["mean_"+t for t in G.TRAITS])]
    assert len(prior)==603 and not prior.duplicated(KEY+["endpoint"]).any()
    selected=set(map(tuple,prior[KEY].drop_duplicates().to_numpy()));assert len(selected)==201
    prior=prior.set_index(KEY)
    reg=G.load("ordinal_regional_reference.zip",REGIONAL_SHA,"regional","source")
    assert len(reg)==402 and not reg.duplicated(KEY+["support"]).any()
    assert set(map(tuple,reg[KEY].drop_duplicates().to_numpy()))==selected
    reg=reg.set_index(KEY+["support"])
    mp=G.load("ordinal_regional_reference.zip",REGIONAL_SHA,"matched_pairs","source")
    assert len(mp)==446;mp=mp[mp.support.eq("all_common")].copy();assert len(mp)==223
    assert not mp.duplicated(["species","scope","rule","introduced_region"]).any()
    assert not mp.duplicated(["species","scope","rule","native_region"]).any()
    whole=J.loadzip("rank_first_reference.zip",WHOLE_SHA,"summary",12)
    whole=whole[whole.background.eq("none")].set_index(["species","support"]);assert len(whole)==4 and whole.index.is_unique
    old=(selected,prior,reg,whole)
    auth=A.authority_source((A.ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(A.ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    assert len(wild)==297622 and wild.obs_id.is_unique
    wild["_cell"]=A.angular_cells(wild.latitude,wild.longitude)
    ref_ids=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).obs_id
    assert len(ref_ids)==144178
    land=A.background_mesh(auth)
    wild,land,_=A.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=A.ROOT/"private/rasters")
    measured=A.load_three_axis(A.ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[k for k in measured if k!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    total=0;out={"regional":[],"splits":[],"whole":[],"whole_splits":[],"replay":[]}
    for sp,g in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,_,x,t=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
        assert (len(sn),len(si))=={"Cirsium arvense":(45875,40577),"Cirsium vulgare":(30560,44077)}[sp]
        total+=len(sn)+len(si)
        species(sp,sn,si,x,t,env,g,old,out)
    assert total==161089 and len(out["regional"])==402 and len(out["whole"])==4 and len(out["replay"])==203
    d=pd.DataFrame(out["regional"]);w=pd.DataFrame(out["whole"])
    assert not d.duplicated(KEY+["support"]).any()
    assert not w.duplicated(["species","support"]).any()
    assert len(out["splits"])==C.N_SPLITS*int(d.status.eq("COMPLETE").sum())
    assert len(out["whole_splits"])==C.N_SPLITS*int(w.status.eq("COMPLETE").sum())
    s,p,m=summarize(d,mp);assert len(s)==16 and len(p)==446 and len(m)==360
    tabs={name:pd.DataFrame(v) for name,v in out.items()}
    tabs.update(summary=s,matched_pairs=p,matched_summary=m)
    OUT.mkdir(parents=True,exist_ok=False);counts={}
    for name,tab in tabs.items():
        assert not set(tab)&{"obs_id","user_id","latitude","longitude","tdwg_level3_code"}
        tab.to_csv(OUT/(name+".csv"),index=False);counts[name]=len(tab)
    rec=dict(status="COMPLETE",source=total,regions=201,rows=counts,complete=int(d.status.eq("COMPLETE").sum()),
        whole_complete=int(w.status.eq("COMPLETE").sum()),splits=C.N_SPLITS,roles=C.N_ROLES,record_only=True,
        annual_only=True,aggregate_only=True,signed_cross_distance=True,prior_matching_fixed=True,no_pvalues=True,no_causal_inference=True)
    (OUT/"receipt.json").write_text(json.dumps(rec,indent=2)+"\n")
    print("ORDINAL_RECEIPT",json.dumps(rec),flush=True)
    for _,r in s.iterrows():print("ORDINAL_SUMMARY",r.to_json(),flush=True)

if __name__=="__main__":
    if "--self-test" in sys.argv:selftest()
    else:main()
