"""Regional conditional rank-first comparisons on the frozen S2 roster.
Same rank and climate kernel as the verified whole-range analysis.
"""
import json,sys
import numpy as np
import pandas as pd
from pathlib import Path
from scipy.optimize import linear_sum_assignment
from analysis.v5 import jtnm_continuous_bio15_rank_first as RF
from analysis.v5 import part2_regional_continuous_common_climate as G
C,J,M,Q=RF.C,RF.J,RF.M,RF.Q
A,D,N,T,F,R=RF.A,RF.D,RF.N,RF.T,RF.F,RF.R
KEY=G.KEY
INTRO="introduced_vs_native";NATIVE="native_leave_region_out"
SUPPORTS=RF.SUPPORTS
ARMS=("between","reference_within","target_within")
OUT=A.ROOT/"regional_bio15_rank_first"
SHA="1b576537093f24947a9485dc6d08566061ebc9f4772278e677a168cdaecc4f0c"
METRICS=C.METRICS
ENDPOINTS=tuple("rank_first_"+s+"_TV" for s in METRICS)+tuple("resampled_excess_over_mean_within_"+s+"_TV" for s in METRICS)

def arm(trait,kernel):
    assert len(trait)==len(kernel)>0
    w=kernel/len(trait);p=w.sum(0);C.check(p.sum(),1.)
    return dict(t=trait,k=w,p=p)

def rank(arm,j,cache=None):
    if cache is not None and j in cache:return cache[j]
    w=arm["k"][:,j]/arm["p"][j]
    h,e,z=C.empirical_rank(arm["t"],w);h,e2=C.smooth(h)
    r=h,max(e,e2),z
    if cache is not None:cache[j]=r
    return r

def compare(a,b,grid,key,cache=None,bootstrap=True):
    p,q=a["p"],b["p"];m=np.minimum(p,q);alpha=float(m.sum())
    totals=np.zeros(2);counts=np.zeros(2,int)
    values=np.zeros((2,4));pooled=np.zeros((2,2,C.K,C.K,C.K))
    boot=np.zeros((2,C.REPS,3,4));mins=np.full((2,2),np.inf);means=np.zeros((2,2))
    err=zero=0.
    for j in np.flatnonzero(m>0):
        wn=a["k"][:,j]/p[j];wi=b["k"][:,j]/q[j]
        C.check([wn.sum(),wi.sum()],1.)
        ess=np.array([1/(wn@wn),1/(wi@wi)])
        h,e,z=rank(a,j,cache);k,e2,z2=rank(b,j)
        err=max(err,e,e2);zero=max(zero,z,z2)
        v=C.compare(h,k)
        if bootstrap:
            cal,e3,z3=C.resample(a["t"],b["t"],wn,wi,RF.seed_for(key,int(grid[j])))
            err=max(err,e3);zero=max(zero,z3)
        for i in range(2):
            if i==1 and ess.min()<20:continue
            mass=float(m[j]);totals[i]+=mass;counts[i]+=1;values[i]+=mass*v
            pooled[i,0]+=mass*h;pooled[i,1]+=mass*k
            if bootstrap:boot[i]+=mass*cal
            mins[i]=np.minimum(mins[i],ess);means[i]+=mass*ess
    C.check(totals[0],alpha);assert totals[1]<=alpha+C.TOL
    result=[]
    for i,lab in enumerate(SUPPORTS):
        mass=float(totals[i])
        row=dict(support=lab,status="COMPLETE" if mass>0 else "NO_COMMON_MASS",
           full_common_mass=alpha,common_mass=mass,retained_fraction=mass/alpha if alpha>0 else 0.,
           slices=int(counts[i]),reference_records=len(a["t"]),target_records=len(b["t"]),
           max_projection_error=err,max_limiting_rank_atom_mass=zero)
        if mass<=0:
            result.append((row,None));continue
        row.update(reference_min_ESS=float(mins[i,0]),target_min_ESS=float(mins[i,1]),
          reference_mean_ESS=float(means[i,0]/mass),target_mean_ESS=float(means[i,1]/mass))
        v=values[i]/mass;pv=C.compare(pooled[i,0]/mass,pooled[i,1]/mass)
        assert np.all(v>=pv-C.TOL) and v[0]>=v[1:].max()-C.TOL
        for j,t in enumerate(METRICS):
            row["rank_first_"+t+"_TV"]=float(v[j])
            row["pooled_rank_"+t+"_TV"]=float(pv[j])
            row["rank_cancellation_"+t+"_TV"]=float(v[j]-pv[j])
        row["rank_first_joint_minus_max_pair"]=float(v[0]-v[1:].max())
        if bootstrap:
            cal=boot[i]/mass
            for j,t in enumerate(METRICS):
                for l,arm_name in enumerate(ARMS):
                    row["resampled_"+arm_name+"_"+t+"_TV"]=float(cal[:,l,j].mean())
                d=cal[:,0,j]-cal[:,1:,j].mean(1);dd=cal[:,0,j]-cal[:,1:,j].max(1)
                row["resampled_excess_over_mean_within_"+t+"_TV"]=float(d.mean())
                row["resampled_excess_over_mean_within_"+t+"_min"]=float(d.min())
                row["resampled_excess_over_mean_within_"+t+"_max"]=float(d.max())
                row["resampled_positive_over_mean_"+t]=int((d>0).sum())
                row["resampled_positive_over_max_"+t]=int((dd>0).sum())
            result.append((row,cal))
        else:result.append((row,None))
    return result

def save_pair(meta,results,out):
    for row,cal in results:
        out["regional"].append(dict(**meta,**row))
        if cal is None:continue
        for i in range(C.REPS):
            r=dict(**meta,support=row["support"],replicate=i+1,depth=C.DEPTH)
            for j,t in enumerate(METRICS):
                for h,arm_name in enumerate(ARMS):r[arm_name+"_"+t+"_TV"]=float(cal[i,h,j])
                r["excess_over_mean_within_"+t+"_TV"]=float(cal[i,0,j]-cal[i,1:,j].mean())
                r["excess_over_max_within_"+t+"_TV"]=float(cal[i,0,j]-cal[i,1:,j].max())
            out["resamples"].append(r)

def scopes(d):
    a=d[d.comparison.eq(INTRO)];n=d[d.comparison.eq(NATIVE)]
    return (("all_introduced",a),("north_america",a[a.continent.eq("7")]),
            ("outside_north_america",a[~a.continent.eq("7")]),("native_LOO",n))

def assignment(a,b,count_match):
    # Fixed prior maximum-cardinality, minimum scaled cost assignment.
    a=a.sort_values("region").reset_index(drop=True);b=b.sort_values("region").reset_index(drop=True)
    n,m=len(a),len(b)
    if n==0 or m==0:return []
    c=np.abs(a.full_common_mass.to_numpy()[:,None]-b.full_common_mass.to_numpy()[None,:])
    d=np.abs(np.log2(a.target_records.to_numpy()[:,None]/b.target_records.to_numpy()[None,:]))
    ok=c<=.05+1e-12
    if count_match:ok &= d<=1.+1e-12
    cost=c/.05+(d if count_match else 0.)
    dummy=4*(n+1);bad=2*dummy
    matrix=np.column_stack((np.where(ok,cost,bad),np.full((n,n),dummy)))
    i,j=linear_sum_assignment(matrix)
    out=[]
    for u,v in zip(i,j):
        if v>=m:continue
        assert ok[u,v]
        out.append((a.iloc[u].region,b.iloc[v].region,float(c[u,v]),float(d[u,v])))
    assert len({r[0] for r in out})==len(out)==len({r[1] for r in out})
    return out

def summarize(d):
    rows=[];matched=[];ms=[]
    for sp,g in d.groupby("species",sort=True):
        for scope,z in scopes(g):
            for support,s in z.groupby("support",sort=True):
                q=s[s.status.eq("COMPLETE")]
                r=dict(species=sp,scope=scope,support=support,regions=len(s),complete=len(q),
                   target_records=int(s.target_records.sum()),
                   mean_overlap=float(s.full_common_mass.mean()),
                   mean_retained_fraction=float(s.retained_fraction.mean()))
                for ep in ENDPOINTS:
                    r["mean_"+ep]=float(q[ep].mean()) if len(q) else None
                    r["weighted_"+ep]=float(np.average(q[ep],weights=q.target_records)) if len(q) else None
                    r["positive_"+ep]=int((q[ep]>0).sum())
                rows.append(r)
        raw=g[g.support.eq("all_common") & g.status.eq("COMPLETE")]
        native=raw[raw.comparison.eq(NATIVE)]
        ix=g.set_index(["comparison","region","support"]);assert ix.index.is_unique
        for scope,a in scopes(raw):
            if scope=="native_LOO":continue
            for rule in ("climate_only","climate_and_count"):
                pairs=assignment(a,native,rule=="climate_and_count")
                for support in SUPPORTS:
                    block=[]
                    for u,v,da,dc in pairs:
                        x,y=ix.loc[(INTRO,u,support)],ix.loc[(NATIVE,v,support)]
                        r=dict(species=sp,scope=scope,rule=rule,support=support,
                           introduced_region=u,native_region=v,absolute_overlap_difference=da,
                           absolute_log2_count_ratio=dc,introduced_records=int(x.target_records),
                           native_records=int(y.target_records),
                           introduced_overlap=float(x.full_common_mass),native_overlap=float(y.full_common_mass),
                           introduced_retained_fraction=float(x.retained_fraction),native_retained_fraction=float(y.retained_fraction),
                           status="COMPLETE" if x.status==y.status=="COMPLETE" else "NO_COMMON_MASS")
                        if r["status"]=="COMPLETE":
                            for ep in ENDPOINTS:
                                r[ep+"_introduced"]=float(x[ep]);r[ep+"_native"]=float(y[ep]);r[ep+"_delta"]=float(x[ep]-y[ep])
                            block.append(r)
                        matched.append(r)
                    h=pd.DataFrame(block)
                    for ep in ENDPOINTS:
                        r=dict(species=sp,scope=scope,rule=rule,support=support,endpoint=ep,
                             introduced_available=len(a),native_available=len(native),pairs=len(pairs),complete=len(h),
                             unmatched_introduced=len(a)-len(pairs),unmatched_native=len(native)-len(pairs))
                        if len(h):
                            z=h[ep+"_delta"].to_numpy();n=len(z)
                            r.update(mean_delta=float(z.mean()),median_delta=float(np.median(z)),
                                positive_pairs=int((z>0).sum()),negative_pairs=int((z<0).sum()),
                                mean_introduced=float(h[ep+"_introduced"].mean()),
                                mean_native=float(h[ep+"_native"].mean()),
                                mean_absolute_overlap_difference=float(h.absolute_overlap_difference.mean()),
                                mean_absolute_log2_count_ratio=float(h.absolute_log2_count_ratio.mean()))
                            if n>1:
                                r["leave_one_pair_min"]=float(((z.sum()-z)/(n-1)).min())
                                r["leave_one_pair_max"]=float(((z.sum()-z)/(n-1)).max())
                        ms.append(r)
    return pd.DataFrame(rows),pd.DataFrame(matched),pd.DataFrame(ms)

def species(sp,sn,si,x,t,env,wild,old,out):
    selected,prior,bench=old
    y,z=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float))
    b=M.AXES.index("chelsa_bio15")
    grid=Q.grid_for(x[:,b],t[:,b])
    k,l=Q.kernel(x[:,b],grid),Q.kernel(t[:,b],grid)
    ref=arm(y,k);intro=arm(z,l);cache={}
    # Same raw whole-range estimator, no need to repeat resampling of the
    # already verified whole-range result. Exact conditional metrics replay.
    raw=compare(ref,intro,grid,(sp,"whole_raw"),cache,bootstrap=False)
    for row,_ in raw:
        q=bench.loc[(sp,row["support"])]
        fields=("common_mass","full_common_mass","retained_fraction","slices")+tuple("rank_first_"+v+"_TV" for v in METRICS)
        e=max(abs(float(row[f])-float(q[f])) for f in fields)
        for i,j in (("reference","native"),("target","introduced")):
            e=max(e,*[abs(float(row[i+"_"+s])-float(q[j+"_"+s])) for s in ("min_ESS","mean_ESS")])
        # ESS is on an absolute count scale; use scaled tolerance for it.
        C.check([row[f] for f in fields],[q[f] for f in fields])
        for i,j in (("reference","native"),("target","introduced")):
            np.testing.assert_allclose([row[i+"_min_ESS"],row[i+"_mean_ESS"]],[q[j+"_min_ESS"],q[j+"_mean_ESS"]],atol=1e-7,rtol=1e-10)
        out["replay"].append(dict(species=sp,support=row["support"],max_absolute_error=e))
    seen=set()
    for comp,f,t0,k0 in ((INTRO,si,z,l),(NATIVE,sn,y,k)):
        for scale,region,continent,mask in G.S.groups(f):
            key=(sp,comp,scale,region,continent)
            if key not in selected:continue
            mask=np.asarray(mask,bool);target=arm(t0[mask],k0[mask])
            base=ref if comp==INTRO else arm(y[~mask],k[~mask])
            q=prior.loc[key].set_index("endpoint")
            assert len(q)==3 and int(q.target_records.iloc[0])==len(target["t"])
            for j,trait in enumerate(G.TRAITS):
                row=q.loc["mean_"+trait]
                C.check([base["t"][:,j].mean(),target["t"][:,j].mean()],
                        [row.reference,row.target])
            save_pair(dict(zip(KEY,key)),compare(base,target,grid,key,cache if comp==INTRO else None),out)
            seen.add(key)
            print("REGIONAL_RANK",sp,comp,region,len(seen),flush=True)
    assert seen=={key for key in selected if key[0]==sp}

def selftest():
    rng=np.random.default_rng(731)
    x=rng.normal(0,.3,40);t=rng.normal(size=(40,3));g=Q.grid_for(x,x)
    a=arm(t,Q.kernel(x,g));b=arm(np.exp(t),Q.kernel(x,g))
    r=compare(a,b,g,("same",),bootstrap=False)
    for row,_ in r:
        if row["status"]=="COMPLETE":C.check([row["rank_first_"+s+"_TV"] for s in METRICS],0.)
    g=Q.grid_for(x,x+30)
    a=arm(t,Q.kernel(x,g));b=arm(t,Q.kernel(x+30,g))
    assert all(row["status"]=="NO_COMMON_MASS" for row,_ in compare(a,b,g,("disjoint",),bootstrap=False))
    a=pd.DataFrame({"region":["a","b"],"full_common_mass":[.1,.16],"target_records":[100,100]})
    b=pd.DataFrame({"region":["c","d"],"full_common_mass":[.12,.06],"target_records":[100,100]})
    assert len(assignment(a,b,True))==2
    a.target_records=[1000,1000];assert not assignment(a,b,True)
    print("PASS regional monotone invariance, disjoint climate and maximum-cardinality assignment",flush=True)

def main():
    prior=G.load("regional234.zip","02615e39ee78e2e775d924c4cf0e9a2370cae81139a21614944c73bd2bb866a2","regional","cohort")
    assert len(prior)==7839
    prior=prior[prior.weight.eq("record")&prior.endpoint.isin(["mean_"+s for s in G.TRAITS])]
    assert len(prior)==603 and not prior.duplicated(KEY+["endpoint"]).any()
    selected=set(map(tuple,prior[KEY].drop_duplicates().to_numpy()));assert len(selected)==201
    prior=prior.set_index(KEY)
    bench=J.loadzip("rank_first_reference.zip",SHA,"summary",12)
    bench=bench[bench.background.eq("none")].set_index(["species","support"]);assert len(bench)==4 and bench.index.is_unique
    old=(selected,prior,bench)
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
    total=0;out={"regional":[],"resamples":[],"replay":[]}
    for sp,g in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,_,x,t=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
        assert (len(sn),len(si))=={"Cirsium arvense":(45875,40577),"Cirsium vulgare":(30560,44077)}[sp]
        total+=len(sn)+len(si)
        species(sp,sn,si,x,t,env,g,old,out)
    assert total==161089 and len(out["regional"])==402 and len(out["replay"])==4
    d=pd.DataFrame(out["regional"]);assert not d.duplicated(KEY+["support"]).any()
    assert len(out["resamples"])==C.REPS*int(d.status.eq("COMPLETE").sum())
    s,p,m=summarize(d)
    tabs={"regional":d,"resamples":pd.DataFrame(out["resamples"]),"replay":pd.DataFrame(out["replay"]),
          "summary":s,"matched_pairs":p,"matched_summary":m}
    OUT.mkdir(parents=True,exist_ok=False);counts={}
    for name,tab in tabs.items():
        assert not set(tab)&{"obs_id","user_id","latitude","longitude","tdwg_level3_code"}
        tab.to_csv(OUT/(name+".csv"),index=False);counts[name]=len(tab)
    rec=dict(status="COMPLETE",source=total,regions=201,rows=counts,
       complete=int(d.status.eq("COMPLETE").sum()),rank_cells=C.K,rank_bandwidth=C.H,
       resampling_depth=C.DEPTH,resampling_replicates=C.REPS,record_only=True,annual_only=True,
       aggregate_only=True,no_pvalues=True,no_causal_inference=True)
    (OUT/"receipt.json").write_text(json.dumps(rec,indent=2)+"\n")
    print("REGIONAL_RANK_RECEIPT",json.dumps(rec),flush=True)
    for _,r in s.iterrows():print("REGIONAL_RANK_SUMMARY",r.to_json(),flush=True)

if __name__=="__main__":
    if "--self-test" in sys.argv:selftest()
    else:main()
