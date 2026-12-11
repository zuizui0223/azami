"""Fixed rank-first vs smooth-first conditional dependence on annual BIO15.
Only aggregated comparison and finite-depth resampling diagnostics exported.
"""
import hashlib,json,sys
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v5 import jtnm_continuous_bio15_conditional_product as B
from analysis.v5 import jtnm_rank_first_core as C
J,M,Q,P=B.J,B.M,B.Q,B.P
A,D,N,T,F,R=B.A,B.D,B.N,B.T,B.F,B.R
KEY=B.KEY
OUT=A.ROOT/"continuous_bio15_rank_first"
SHA="6e011502705672b190d88f5e89b05e638401026b4c3eb6f52641f482d980eddb"
SUPPORTS=("all_common","ESS20")
MODES=("rank_first","smooth_first_same_rank")
ARM_PAIRS=("between","native_within","introduced_within")

def seed_for(key,j):
    return int.from_bytes(hashlib.sha256(repr((20261211,key,j)).encode()).digest()[:8],"little")

def estimate(x,y,t,z,w,v,key):
    eg,tg=J.grids(x,y),J.grids(t,z)
    a,b=M.ClimateGrid(t,tg),M.ClimateGrid(z,tg)
    k=Q.kernel(x[:,0],eg[0])*w[:,None];l=Q.kernel(y[:,0],eg[0])*v[:,None]
    p,q=k.sum(0),l.sum(0)
    alpha=float(np.minimum(p,q).sum());assert alpha>0
    totals=np.zeros(2);counts=np.zeros(2,dtype=int)
    exact=np.zeros((2,2,4));boot=np.zeros((2,C.REPS,3,4))
    min_ess=np.full((2,2),np.inf);weighted_ess=np.zeros((2,2))
    err=zero=0.
    def stream():
        nonlocal err,zero
        for j in range(len(p)):
            u=a.smooth(k[:,j]);s=b.smooth(l[:,j])
            m=min(p[j],q[j])
            if m>0:
                wn=k[:,j]/p[j];wi=l[:,j]/q[j]
                C.check([wn.sum(),wi.sum()],1.)
                ess=np.array([1/float(wn@wn),1/float(wi@wi)])
                left,right=[],[]
                for x0,x1,ww in ((t,u.reshape(a.shape)/p[j],wn),(z,s.reshape(b.shape)/q[j],wi)):
                    r,e,g=C.empirical_rank(x0,ww);r,e2=C.smooth(r)
                    h,e3,g2=C.histogram_rank(x1);h,e4=C.smooth(h)
                    err=max(err,e,e2,e3,e4);zero=max(zero,g,g2)
                    left.append(r);right.append(h)
                values=np.stack([C.compare(*left),C.compare(*right)])
                cal,e,g=C.resample(t,z,wn,wi,seed_for(key,j));err=max(err,e);zero=max(zero,g)
                for idx in range(2):
                    if idx==1 and ess.min()<20:continue
                    totals[idx]+=m;counts[idx]+=1;exact[idx]+=m*values;boot[idx]+=m*cal
                    min_ess[idx]=np.minimum(min_ess[idx],ess);weighted_ess[idx]+=m*ess
            yield j,u,s
    # This consumes all original slices and independently repeats the previous
    # exact product-reference computations, not just the rank estimator.
    original=B.integrate(p,q,a.shape,stream())
    C.check(totals[0],alpha);C.check(original["alpha"],alpha)
    assert totals[1]<=totals[0]+C.TOL
    result=[]
    for idx,lab in enumerate(SUPPORTS):
        mass=totals[idx]
        row=dict(support=lab,common_mass=mass,full_common_mass=alpha,
                 retained_fraction=float(mass/alpha),slices=int(counts[idx]),
                 max_projection_error=err,max_limiting_rank_atom_mass=zero,
                 status="COMPLETE" if mass>0 else "NO_COMMON_MASS")
        if mass<=0:
            result.append((row,None));continue
        row.update(native_min_ESS=float(min_ess[idx,0]),introduced_min_ESS=float(min_ess[idx,1]),
                   native_mean_ESS=float(weighted_ess[idx,0]/mass),introduced_mean_ESS=float(weighted_ess[idx,1]/mass))
        vals=exact[idx]/mass;cal=boot[idx]/mass
        for h,mode in enumerate(MODES):
            for j,metric in enumerate(C.METRICS):row[mode+"_"+metric+"_TV"]=float(vals[h,j])
            row[mode+"_joint_minus_max_pair"]=float(vals[h,0]-max(vals[h,1:]))
            assert row[mode+"_joint_minus_max_pair"]>=-C.TOL
        for j,metric in enumerate(C.METRICS):
            row["rank_first_minus_smooth_first_"+metric+"_TV"]=float(vals[0,j]-vals[1,j])
            for l0,arm in enumerate(ARM_PAIRS):row["resampled_"+arm+"_"+metric+"_TV"]=float(cal[:,l0,j].mean())
            d=cal[:,0,j]-cal[:,1:,j].mean(axis=1)
            row["resampled_excess_over_mean_within_"+metric+"_TV"]=float(d.mean())
            row["resampled_excess_over_mean_within_"+metric+"_min"]=float(d.min())
            row["resampled_excess_over_mean_within_"+metric+"_max"]=float(d.max())
        result.append((row,cal))
    return original,result

def evaluate(meta,x,z,y,t,w,v,e0,e1,old,out):
    key=tuple(meta[k] for k in KEY);b=M.AXES.index("chelsa_bio15")
    original,results=estimate(x[:,[b]],z[:,[b]],y,t,w,v,key)
    ref=old.loc[key]
    replay=max(abs(float(original[c])-float(ref[c])) for c in original)
    assert replay<C.TOL,(replay,"previous product replay")
    for row,cal in results:
        keep=dict(**meta,climate_domain="chelsa_bio15",previous_product_replay_max=replay,
                  previous_exact_smoothed_rank_TV=float(ref.conditional_rank_TV))
        out["summary"].append(dict(**keep,**row))
        if cal is not None:
            for i in range(C.REPS):
                r=dict(**keep,support=row["support"],replicate=i+1,depth=C.DEPTH)
                for j,metric in enumerate(C.METRICS):
                    for h,arm in enumerate(ARM_PAIRS):r[arm+"_"+metric+"_TV"]=float(cal[i,h,j])
                    r["excess_over_mean_within_"+metric+"_TV"]=float(cal[i,0,j]-cal[i,1:,j].mean())
                    r["excess_over_max_within_"+metric+"_TV"]=float(cal[i,0,j]-cal[i,1:,j].max())
                out["resamples"].append(r)
        print("RANK_FIRST_RESULT",json.dumps(out["summary"][-1],allow_nan=False),flush=True)

def selftest():
    result=C.selftest()
    rng=np.random.default_rng(27)
    x=rng.normal(0,.3,(35,1));y=rng.normal(.1,.4,(39,1))
    t=rng.normal(size=(35,3));z=rng.normal(size=(39,3))
    w=np.ones(len(t))/len(t);v=np.ones(len(z))/len(z)
    # Small independent climate slice check. 4D conditional kernel replay
    # remains original-coordinate exact. Main estimator's invariance
    # applies after conditioning, before any original-coordinate smoothing.
    a,b=estimate(x,y,t,z,w,v,("synthetic",))
    ref=B.run(x,y,t,z,w,v)
    C.check([a[k] for k in ref],[ref[k] for k in ref])
    assert len(b)==2 and b[0][0]["status"]=="COMPLETE"
    print("RANK_FIRST_SELFTEST",json.dumps(result,allow_nan=False),flush=True)

def main():
    old=J.loadzip("continuous_bio15_rank_reference.zip",SHA,"summary",6).set_index(KEY)
    assert old.index.is_unique and old.status.eq("COMPLETE").all()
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
    total=0;out={"summary":[],"resamples":[]}
    for sp,g in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,_,x,t=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
        assert (len(sn),len(si))=={"Cirsium arvense":(45875,40577),"Cirsium vulgare":(30560,44077)}[sp]
        total+=len(sn)+len(si)
        species(sp,sn,si,x,t,env,g,old,out)
    assert total==161089 and len(out["summary"])==12
    OUT.mkdir(parents=True,exist_ok=False)
    counts={}
    for name,rows in out.items():
        d=pd.DataFrame(rows)
        assert not set(d)&{"obs_id","user_id","latitude","longitude","tdwg_level3_code"}
        keys=KEY+["support"]+(["replicate"] if name=="resamples" else [])
        assert not d.duplicated(keys).any()
        d.to_csv(OUT/(name+".csv"),index=False);counts[name]=len(d)
    rec=dict(status="COMPLETE",source=total,rows=counts,prior_rank_sha256=SHA,
        rank_cells=C.K,rank_bandwidth=C.H,resampling_depth=C.DEPTH,resampling_replicates=C.REPS,
        continuous_rank_quadrature=True,record_only=True,annual_only=True,aggregate_only=True,
        no_pvalues=True,no_causal_inference=True)
    (OUT/"receipt.json").write_text(json.dumps(rec,indent=2)+"\n")
    print("RANK_FIRST_RECEIPT",json.dumps(rec),flush=True)

def species(sp,sn,si,x,t,env,wild,old,out):
    n,m=len(sn),len(si)
    y,z=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float))
    e,env=D.scale_annual(sn,si,env,x,t)
    def run(bg,adj,w,v):
        evaluate(dict(species=sp,background=bg,adjustment=adj,weight="record"),x,t,y,z,w,v,e[:n],e[n:],old,out)
    run("none","raw_coordinates",np.ones(n)/n,np.ones(m)/m)
    bn=env.loc[env._range.eq("native")];bi=env.loc[env._range.eq("introduced")]
    wn=wild.loc[wild.range_state.eq("native")];wi=wild.loc[wild.range_state.eq("introduced")]
    for bg in D.BACKGROUNDS:
        nbg=D.buffer(bn,wn) if bg=="buffer200km" else bn
        ibg=D.buffer(bi,wi) if bg=="buffer200km" else bi
        p=nbg[["pc0","pc1","pc2"]].to_numpy(float);q=ibg[["pc0","pc1","pc2"]].to_numpy(float)
        ext=P.bounds(np.vstack((e,p,q)))
        L0=P.Lattice(e[:n],np.ones(n)/n,ext);L1=P.Lattice(e[n:],np.ones(m)/m,ext)
        B0=P.Lattice(p,nbg._area_weight.to_numpy(float),ext).p
        B1=P.Lattice(q,ibg._area_weight.to_numpy(float),ext).p
        _,_,f0,f1=D.analog(B0,B1)
        coords=[np.arange(lo,hi)*P.G.STEP for lo,hi in zip(L0.lo,L0.hi)]
        w=P.H.record_moments(L0,f0,coords)[0];v=P.H.record_moments(L1,f1,coords)[0]
        run(bg,"common_availability",w,v)

if __name__=="__main__":
    if "--self-test" in sys.argv:selftest()
    else:main()
