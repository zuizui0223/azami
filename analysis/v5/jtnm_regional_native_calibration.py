"""Fixed-depth reciprocal JTNM regional calibration; aggregate output only."""
import hashlib
import json
import sys
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd
from analysis.v5 import jtnm_continuous_joint_phenotype as J
from analysis.v5 import part2_unconditioned_niche_phenotype as U

A,N,T,F,R,S=U.A,U.N,U.T,U.F,U.R,U.S
KEY=U.KEY
DOMAINS=("chelsa_bio15","annual_PC3")
COUNTS={"Cirsium arvense":(45875,40577),"Cirsium vulgare":(30560,44077)}
NS=32768
EPS=float(np.sqrt(np.log(2*201*4*3/.05)/(2*NS)))
TOL=1e-8
SHA_A="ccac0c789d45929a450bc61c9acae19c936fd1442e47b3db16981947a3472e0f"
SHA_P="98b387377f4294ccf0513053c9dd0ad57fd54b8ceca3585fe6f2f7abc0103541"
ENDPOINTS=("forward_excess","reverse_excess","gap","forward_cancellation","reverse_cancellation")

def close(a,b):
    np.testing.assert_allclose(a,b,atol=TOL,rtol=0)

def read(path,sha,member):
    assert hashlib.sha256(path.read_bytes()).hexdigest()==sha
    with ZipFile(path) as z:
        assert z.testzip() is None
        return pd.read_csv(z.open(member),dtype={"region":str,"continent":str})

def mass(points,x,w):
    """Exactly the same finite kernel as J.PointEvaluator, vectorized at depth16."""
    pos=x/J.STEP
    base=np.floor(pos).astype(np.int64)
    frac=pos-base
    out=np.empty(len(points))
    for i in range(0,len(points),512):
        p=points[i:i+512]
        d=p[:,None,:]-base[None,:,:]
        k=np.prod((1-frac[None,:,:])*J.kernel_values(d)+frac[None,:,:]*J.kernel_values(d-1),axis=2)
        out[i:i+len(p)]=k@w
    return out

def compare_pc3(x,y,t,z,w,v,seed):
    eg,tg=J.grids(x,y),J.grids(t,z)
    a,b=J.M.ClimateGrid(t,tg),J.M.ClimateGrid(z,tg)
    e,i=J.M.ClimateGrid(x,eg),J.M.ClimateGrid(y,eg)
    f,g=a.smooth(w),b.smooth(v)
    p,q=e.smooth(w),i.smooth(v)
    fr,r0,r1,_,_=J.budget(e,i,p,q,a,b,f,g,w,v)
    rr,u0,u1,_,_=J.budget(a,b,f,g,e,i,p,q,w,v)
    xx,yy=np.column_stack((x,t)),np.column_stack((y,z))
    pts=J.sample(xx,yy,w,v,NS,seed)
    left,right=mass(pts,xx,w),mass(pts,yy,v)
    den=left+right
    assert (den>0).all()
    ei=J.lookup(eg,pts[:,:x.shape[1]])
    ti=J.lookup(tg,pts[:,x.shape[1]:])
    h=np.column_stack((np.abs(right-left)/den,
        np.abs(r1[ei]*right-r0[ei]*left)/den,
        np.abs(u1[ti]*right-u0[ti]*left)/den))
    assert np.isfinite(h).all() and h.min()>=0 and h.max()<=1+TOL
    return dict(forward=fr,reverse=rr,est=h.mean(0),se=h.std(0,ddof=1)/np.sqrt(NS),
        climate_grid_cells=e.size,trait_grid_cells=a.size,exact=False)

def measures(res):
    row={}
    f,r=res["forward"],res["reverse"]
    vals=res["est"]
    # Conditioning overlap is the complement of the opposite direction\'s output marginal TV.
    close([f["alpha"]+r["D"],r["alpha"]+f["D"]],[1.,1.])
    eps=0. if res["exact"] else EPS
    row.update(joint_TV=float(vals[0]),numeric_halfwidth=eps,
        climate_grid_cells=res["climate_grid_cells"],trait_grid_cells=res["trait_grid_cells"])
    ok=True
    for name,a,c in (("forward",f,vals[1]),("reverse",r,vals[2])):
        alpha,d,s=float(a["alpha"]),float(a["D"]),float(a["S"])
        row.update({name+"_alpha":alpha,name+"_D":d,name+"_C":float(c),name+"_S":s})
        lo=max(0.,s,float(c)-eps)
        hi=min(alpha,float(c)+eps)
        row.update({name+"_C_lower":lo,name+"_C_upper":hi})
        if alpha<=1e-12 or lo>hi+1e-12:
            ok=False
            continue
        if lo>hi:lo=hi # roundoff only, explicitly bounded above
        cond,pooled=float(c)/alpha,s/alpha
        row.update({name+"_conditional_TV":cond,name+"_pooled_TV":pooled,
            name+"_excess":cond-d,name+"_excess_lower":lo/alpha-d,name+"_excess_upper":hi/alpha-d,
            name+"_cancellation":cond-pooled,name+"_cancellation_lower":lo/alpha-pooled,
            name+"_cancellation_upper":hi/alpha-pooled})
        close(cond-d,(cond-pooled)+(pooled-d))
    row["status"]="COMPLETE" if ok else "UNDEFINED_OR_NUMERIC_CONSTRAINT"
    if ok:
        row.update(gap=row["forward_excess"]-row["reverse_excess"],
            gap_lower=row["forward_excess_lower"]-row["reverse_excess_upper"],
            gap_upper=row["forward_excess_upper"]-row["reverse_excess_lower"])
        close(row["reverse_conditional_TV"]-row["forward_conditional_TV"],
            row["reverse_D"]-row["forward_D"]-row["gap"])
    return row

def selftest():
    rng=np.random.default_rng(20261213)
    w=np.ones(16)/16
    for _ in range(8):
        x=rng.normal(0,.4,(16,6))
        y=rng.normal(.1,.4,(16,6))
        pts=J.sample(x,y,w,w,512,4)
        close(mass(pts,x,w),J.PointEvaluator(x,w).mass(pts))
        close(mass(pts,y,w),J.PointEvaluator(y,w).mass(pts))
    a=rng.normal(0,.4,(16,3));b=rng.normal(.2,.4,(16,3))
    t=rng.normal(0,.4,(16,3));z=rng.normal(.1,.4,(16,3))
    exact=measures(J.compare(a[:,:1],b[:,:1],t,z,w,w,1,exact=True))
    assert exact["status"]=="COMPLETE"
    close(exact["gap"],exact["gap_lower"])
    close(exact["gap"],exact["gap_upper"])
    mc=measures(compare_pc3(a[:,:1],b[:,:1],t,z,w,w,1))
    assert mc["status"]=="COMPLETE"
    for k in ENDPOINTS:
        assert mc[k+"_lower"]-TOL<=exact[k]<=mc[k+"_upper"]+TOL
    same=measures(compare_pc3(a,a,t,t,w,w,2))
    close([same["gap"],same["forward_excess"],same["reverse_excess"]],0.)
    print("PASS finite-kernel vectorization, exact streaming/MC parity and identical-distribution invariance",flush=True)

def run_region(sp,meta,ix,jx,user,fold,e,bio,t,prior,rows,replay):
    n,i=U.group(ix,user,fold),U.group(jx,user,fold)
    old=prior.loc[tuple(meta[k] for k in KEY)]
    assert (len(ix),len(jx))==(int(old.reference_records),int(old.target_records))
    assert len(n["users"])==int(old.reference_observers) and len(i["users"])==int(old.target_observers)
    draws=U.depth_draws(sp,meta,n,i)
    assert draws is not None and len(draws)==4
    w=np.ones(16)/16
    for rep,(a,b) in enumerate(draws):
        assert len(a)==len(b)==16 and len(np.unique(user[a]))==len(np.unique(user[b]))==16
        assert not np.intersect1d(user[a],user[b]).size
        assert all((fold[c]==h).sum()==8 for c in (a,b) for h in (0,1))
        for domain,x in zip(DOMAINS,(bio,e)):
            seed=S.stable_seed(sp,meta["comparison"],meta["scale"],meta["region"],domain,"JTNM_depth16",rep)
            row=dict(**meta,domain=domain,rep=rep)
            try:
                q=J.compare(x[a],x[b],t[a],t[b],w,w,seed,exact=True) if domain==DOMAINS[0] else compare_pc3(x[a],x[b],t[a],t[b],w,w,seed)
                row.update(measures(q))
            except ValueError as err:
                if "lattice_memory_gate" not in str(err):raise
                row.update(status="MEMORY_GATE")
            rows.append(row)
    print("JTNM_REGION",sp,meta["comparison"],meta["region"],flush=True)

def summarize(draws,pairs,old,sp):
    regions=[]
    for key,d in draws.groupby(KEY+["domain"],sort=True):
        assert len(d)==4
        z=dict(zip(KEY+["domain"],key))
        complete=d.status.eq("COMPLETE")
        z.update(complete_draws=int(complete.sum()),status="COMPLETE" if complete.all() else "INCOMPLETE")
        for k in ("forward_alpha","reverse_alpha","forward_D","reverse_D"):
            z[k]=float(d[k].mean()) if k in d and d[k].notna().all() else np.nan
        if complete.all():
            for k in ENDPOINTS:
                for s in ("","_lower","_upper"):
                    z[k+s]=float(d[k+s].mean())
        regions.append(z)
    r=pd.DataFrame(regions)
    replay=[]
    for key,d in draws.groupby(KEY+["domain"],sort=True):
        ref=old.loc[key[:-1]].set_index("space")
        for space,col in (("trait3","forward_D"),("annual3","reverse_D")):
            if space=="annual3" and key[-1]!="annual_PC3":continue
            z=dict(zip(KEY+["domain"],key),space=space)
            if col not in d or d[col].isna().any():
                replay.append(dict(**z,status="UNAVAILABLE"))
                continue
            expected=ref.loc[space]
            v=d[col].to_numpy()
            a=[v.mean(),v.min(),v.max()]
            b=[expected.TV,expected.TV_rep_min,expected.TV_rep_max]
            close(a,b)
            replay.append(dict(**z,status="PASS",max_error=float(np.max(np.abs(np.asarray(a)-b)))))
    ix=r.set_index(["comparison","region","domain"])
    assert ix.index.is_unique
    p=[]
    for m in pairs[pairs.species.eq(sp)].itertuples(index=False):
        for domain in DOMAINS:
            a=ix.loc[("introduced_vs_native",m.introduced_region,domain)]
            b=ix.loc[("native_leave_region_out",m.native_region,domain)]
            row=dict(species=sp,scope=m.scope,rule=m.rule,introduced_region=m.introduced_region,
                native_region=m.native_region,domain=domain,original_BIO15_overlap_difference=m.absolute_overlap_difference,
                original_log2_count_ratio=m.absolute_log2_count_ratio,
                status="COMPLETE" if a.status==b.status=="COMPLETE" else "INCOMPLETE")
            if row["status"]=="COMPLETE":
                for k in ENDPOINTS:
                    row[k+"_introduced"]=float(a[k])
                    row[k+"_native"]=float(b[k])
                    row[k+"_delta"]=float(a[k]-b[k])
                    row[k+"_delta_lower"]=float(a[k+"_lower"]-b[k+"_upper"])
                    row[k+"_delta_upper"]=float(a[k+"_upper"]-b[k+"_lower"])
            p.append(row)
    p=pd.DataFrame(p)
    summaries=[]
    for key,d in p.groupby(["species","scope","rule","domain"],sort=True):
        c=d[d.status.eq("COMPLETE")]
        for k in ENDPOINTS:
            row=dict(zip(["species","scope","rule","domain"],key),endpoint=k,pairs=len(d),complete=len(c))
            if len(c):
                row.update(mean_delta=float(c[k+"_delta"].mean()),mean_numeric_lower=float(c[k+"_delta_lower"].mean()),
                    mean_numeric_upper=float(c[k+"_delta_upper"].mean()),positive=int((c[k+"_delta"]>0).sum()),
                    positive_numeric_lower=int((c[k+"_delta_lower"]>0).sum()),negative_numeric_upper=int((c[k+"_delta_upper"]<0).sum()))
            summaries.append(row)
    return r,p,pd.DataFrame(summaries),pd.DataFrame(replay)

def main(sp):
    assert sp in COUNTS
    private=A.ROOT/"private"
    roster=read(private/"pr218a_reference.zip",SHA_A,"support.csv")
    roster=roster[roster.scale.eq("TDWG3")&roster.depth16_eligible].copy()
    assert len(roster)==201
    old=read(private/"pr218a_reference.zip",SHA_A,"comparison.csv")
    old=old[(old.weight=="depth16")&old.space.isin(["trait3","annual3"])&(old.status=="descriptive")].set_index(KEY)
    pairs=read(private/"ordinal_regional_reference.zip",SHA_P,"matched_pairs.csv")
    pairs=pairs[pairs.support.eq("all_common")].copy()
    assert len(pairs)==223
    auth=A.authority_source((private/"authority350.zip").read_bytes())
    wild=pd.read_csv(private/"focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    assert len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all()
    wild["_cell"]=A.angular_cells(wild.latitude,wild.longitude)
    ref_ids=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).obs_id
    assert len(ref_ids)==144178
    land=A.background_mesh(auth)
    wild,land,_=A.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=private/"rasters")
    measured=A.load_three_axis(private/"original-measured.csv.gz")
    wild=wild.drop(columns=[k for k in measured if k!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    g=wild[wild.taxon_name.eq(sp)]
    env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
    sn,si,_,x,z=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
    n,m=len(sn),len(si)
    assert (n,m)==COUNTS[sp]
    f=pd.concat((sn,si),ignore_index=True)
    t=np.vstack(F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float)))
    a,b,_=U.pca3(x,z)
    e=np.vstack((a,b))
    j=J.M.AXES.index("chelsa_bio15")
    bio=np.vstack((x[:,[j]],z[:,[j]]))
    names,user=np.unique(f.user_id.astype(str).to_numpy(),return_inverse=True)
    fold=np.array([S.M.fold(v) for v in names])[user]
    ni=np.arange(n);ii=np.arange(n,n+m)
    selected=roster[roster.species.eq(sp)]
    prior=selected.set_index(KEY)
    rows=[]
    for r in selected.itertuples(index=False):
        meta={k:getattr(r,k) for k in KEY}
        if r.comparison=="introduced_vs_native":
            ix=ni
            jx=ii[si.tdwg_level3_code.astype(str).eq(r.region)]
        else:
            assert r.comparison=="native_leave_region_out"
            mask=sn.tdwg_level3_code.astype(str).eq(r.region).to_numpy()
            ix,jx=ni[~mask],ni[mask]
        run_region(sp,meta,ix,jx,user,fold,e,bio,t,prior,rows,[])
    d=pd.DataFrame(rows)
    assert len(d)==len(selected)*8 and not d.duplicated(KEY+["domain","rep"]).any()
    r,p,s,replay=summarize(d,pairs,old,sp)
    assert len(r)==2*len(selected)
    assert len(p)==2*sum(pairs.species.eq(sp))
    out=A.ROOT/"jtnm_regional_native_calibration"
    out.mkdir(parents=True,exist_ok=False)
    tabs={"draws":d,"regions":r,"matched_pairs":p,"matched_summary":s,"replay":replay}
    for name,tab in tabs.items():
        assert not set(tab)&{"obs_id","user_id","latitude","longitude","tdwg_level3_code"}
        tab.to_csv(out/(name+".csv"),index=False)
    rec=dict(status="COMPLETE",species=sp,source_records=n+m,regions=len(selected),rows={k:len(v) for k,v in tabs.items()},
        depth=16,reps=4,MC_draws=NS,simultaneous_numeric_halfwidth=EPS,complete_draws=int(d.status.eq("COMPLETE").sum()),
        aggregate_only=True,observed_distributions=True,prior_pairs_fixed=True,no_causal_inference=True)
    (out/"receipt.json").write_text(json.dumps(rec,indent=2)+"\n")
    print("JTNM_REGIONAL_RECEIPT",json.dumps(rec),flush=True)

if __name__=="__main__":
    if "--self-test" in sys.argv:selftest()
    else:main(sys.argv[1])
