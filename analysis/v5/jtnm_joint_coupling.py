"""JTNM v0.1: finite soft joint distributions; fixed A roster, aggregate only."""
import sys
import json
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v5 import part2_climate_mass_redistribution as P

U,S,R,F,A,N,T=P.U,P.S,P.R,P.F,P.A,P.N,P.T
KEY=P.KEY
OUT=A.ROOT/"jtnm_joint_coupling"
H=(.6,1.2)
TOL=1e-10
check=P.check

def soft(x,h):
    x=np.asarray(x,float)
    check(x.ndim==2 and x.shape[1]==3 and np.isfinite(x).all(),"soft input")
    z=-.5*((x[:,:,None]-np.array([-1.5,0.,1.5]))/h)**2
    z-=z.max(axis=2,keepdims=True)
    q=np.maximum(np.exp(z),1e-12)
    q/=q.sum(axis=2,keepdims=True)
    q=np.einsum("ni,nj,nk->nijk",q[:,0],q[:,1],q[:,2]).reshape(len(x),27)
    np.testing.assert_allclose(q.sum(1),1.,rtol=0,atol=TOL)
    return q

def joint(a,b,w):
    j=(a*w[:,None]).T@b
    check(np.isfinite(j).all() and j.min()>0 and abs(j.sum()-1)<TOL,"joint probability")
    return j/j.sum()

def kl(a,b):
    k=a>0
    check(np.all(b[k]>0),"KL support")
    return float(np.sum(a[k]*np.log2(a[k]/b[k])))

def js(a,b):
    m=(a+b)/2
    return .5*(kl(a,m)+kl(b,m))

def tv(a,b):
    return .5*float(np.abs(a-b).sum())

def mi(j):
    return kl(j,np.outer(j.sum(1),j.sum(0)))

def conditional_js(a,b):
    # Range information conditional on trait, including nonuniform range odds by trait.
    m=(a+b)/2
    k=m/m.sum(1)[:,None]
    return .5*(kl(a,a.sum(1)[:,None]*k)+kl(b,b.sum(1)[:,None]*k))

def matched(a,b):
    pa,pb=a.sum(1),b.sum(1)
    m=np.minimum(pa,pb);alpha=float(m.sum());m/=alpha
    ca=a/pa[:,None];cb=b/pb[:,None]
    am,bm=m[:,None]*ca,m[:,None]*cb
    mean=tv(am,bm);marg=tv(am.sum(0),bm.sum(0))
    check(marg<=mean+TOL,"conditional TV triangle")
    return alpha,mean,marg

def balance(j,t,e):
    k=j.copy()
    for step in range(1,1001):
        k*= (t/k.sum(1))[:,None]
        k*= (e/k.sum(0))[None,:]
        err=max(np.abs(k.sum(1)-t).sum(),np.abs(k.sum(0)-e).sum())
        if err<TOL:
            ratio=float(np.max(k/j))
            check(np.isfinite(ratio) and k.min()>0,"IPF finite support")
            # Row/column multiplication preserves all log odds-ratios.
            l=np.log(k)-np.log(j)
            check(np.max(np.abs(l-l[:,[0]]-l[[0],:]+l[0,0]))<1e-7,"IPF odds ratio")
            return k,ratio,step
    return None,None,1000

def metrics(a,b):
    jt=js(a,b);ts=js(a.sum(1),b.sum(1));es=js(a.sum(0),b.sum(0))
    ct=conditional_js(a,b);ce=conditional_js(a.T,b.T)
    np.testing.assert_allclose([ts+ct,es+ce],jt,rtol=0,atol=TOL)
    at,mt,dt=matched(a,b);ae,me,de=matched(a.T,b.T)
    out=dict(joint_JS_bits=jt,trait_JS_bits=ts,climate_JS_bits=es,
        climate_given_trait_JS_bits=ct,trait_given_climate_JS_bits=ce,
        reference_MI_bits=mi(a),target_MI_bits=mi(b),
        trait_common_mass=at,climate_common_mass=ae,
        trait_matched_mean_conditional_climate_TV=mt,trait_matched_marginal_climate_TV=dt,
        climate_matched_mean_conditional_trait_TV=me,climate_matched_marginal_trait_TV=de)
    t=np.minimum(a.sum(1),b.sum(1))/at;e=np.minimum(a.sum(0),b.sum(0))/ae
    aa,ar,ai=balance(a,t,e);bb,br,bi=balance(b,t,e)
    out.update(IPF_reference_iterations=ai,IPF_target_iterations=bi,IPF_status="nonconverged")
    if aa is None or bb is None:
        return out
    np.testing.assert_allclose(aa.sum(1),bb.sum(1),rtol=0,atol=2*TOL)
    np.testing.assert_allclose(aa.sum(0),bb.sum(0),rtol=0,atol=2*TOL)
    out.update(IPF_status="extreme_reweight" if max(ar,br)>20 or min(at,ae)<.25 else "balanced",
        balanced_joint_TV=tv(aa,bb),balanced_joint_JS_bits=js(aa,bb),
        balanced_reference_MI_bits=mi(aa),balanced_target_MI_bits=mi(bb),
        IPF_reference_max_ratio=ar,IPF_target_max_ratio=br,
        IPF_reference_retained_bound=1/ar,IPF_target_retained_bound=1/br)
    return out

def trace(x,w):
    return float(w@np.sum((x-w@x)**2,axis=1))

def self_test():
    # Equal marginals; direction and U-shaped dependence vs independence.
    e=np.array([-4.,-2.,2.,4.])
    j=np.array([[.25,.25,0.,0.],[0.,0.,.25,.25]])
    k=np.array([[.25,0.,0.,.25],[0.,.25,.25,0.]])
    n=np.ones((2,4))/8
    for q,frac,bits in ((j,.9,1.),(k,0.,1.),(n,0.,0.)):
        means=(q@e)/q.sum(1)
        np.testing.assert_allclose([(q.sum(1)@means**2)/(q.sum(0)@e**2),mi(q)],[frac,bits],atol=TOL)
    a=np.outer([.8,.2],[.3,.7]);b=np.outer([.4,.6],[.9,.1])
    m=metrics(a,b)
    assert m["joint_JS_bits"]>0 and m["balanced_joint_JS_bits"]<TOL
    c=np.array([[.45,.05],[.05,.45]])
    d=np.array([[.05,.45],[.45,.05]])
    m=metrics(c,d)
    np.testing.assert_allclose([m["trait_JS_bits"],m["climate_JS_bits"],m["balanced_joint_TV"]],[0.,0.,.8],atol=TOL)
    x=np.random.default_rng(10).normal(size=(300,3))
    y=np.column_stack([x[:,0]**2,x[:,1],x[:,2]])
    w=np.ones(len(x))/len(x)
    for h in H:
        sx,sy=soft(x,h),soft(y,h)
        z=joint(sx,sy,w)
        np.testing.assert_allclose(z,joint(sx[::-1],sy[::-1],w[::-1]),atol=TOL)
        assert mi(z)>0
        assert metrics(z,z)["balanced_joint_JS_bits"]<TOL
    print("PASS exact directional/nonlinear MI, JS chain, matched-TV triangle, IPF independence/odds ratios, row-order invariance",flush=True)

def compare(meta,n,i,spaces,features,user,fold,selected,out,cache=None):
    ok=min(len(n["ix"]),len(i["ix"]))>=20 and min(len(n["users"]),len(i["users"]))>=10
    split=ok and min(len(v) for g in (n,i) for v in g["uf"])>=U.HALF
    draws=U.depth_draws(meta["species"],meta,n,i) if split else None
    out["support"].append(P.group_support(meta,n,i,draws))
    if tuple(meta[k] for k in KEY) not in selected:return
    check(draws is not None and len(draws)==U.REPS,"original A depth roster")
    for mode,rep,aa,bb in [(m,-1,n,i) for m in U.MODES]+[
        ("record",j,U.group(a,user,fold),U.group(b,user,fold)) for j,(a,b) in enumerate(draws)]:
        wi,wj=aa["weights"][mode],bb["weights"][mode]
        ni,ii=aa["ix"],bb["ix"]
        for domain in P.DOMAINS:
            for h in H:
                x,y=features[(domain,h)],features[("trait3",h)]
                ck=(mode,domain,h)
                if cache is not None and rep==-1 and ck in cache:
                    an=cache[ck]
                else:
                    an=joint(y[ni],x[ni],wi)
                    if cache is not None and rep==-1:cache[ck]=an
                bi=joint(y[ii],x[ii],wj)
                row=dict(**meta,weight=mode if rep==-1 else "depth16",replicate=rep,domain=domain,bandwidth=h,
                    reference_ITV_trace=trace(spaces["trait3"][ni],wi),target_ITV_trace=trace(spaces["trait3"][ii],wj),
                    reference_climate_trace=trace(spaces[domain][ni],wi),target_climate_trace=trace(spaces[domain][ii],wj))
                row.update(metrics(an,bi))
                out["metrics"].append(row)

def species(sp,sn,si,x,t,selected,out):
    n,m=len(sn),len(si)
    check((n,m)==P.COUNTS[sp] and P.TRAITS==("chroma","angle","outline"),"species source contract")
    frame=pd.concat([sn,si],ignore_index=True)
    y,z=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float))
    a,b,_=U.pca3(x,t)
    exp,_=S.B.exposure(frame)
    check(np.isfinite(exp).all(),"monthly source")
    s,u=F.zscale(exp[:n],exp[n:])
    spaces=dict(annual3=np.vstack((a,b)),flowering3=np.vstack((s,u)),trait3=np.vstack((y,z)))
    features={(name,h):soft(val,h) for name,val in spaces.items() for h in H}
    names,user=np.unique(frame.user_id.astype(str).to_numpy(),return_inverse=True)
    fold=np.array([S.M.fold(v) for v in names])[user]
    native=np.arange(n);intro=np.arange(n,n+m)
    ng=U.group(native,user,fold);cache={}
    for scale,region,continent,mask in S.groups(si):
        meta=dict(species=sp,comparison="introduced_vs_native",scale=scale,region=region,continent=continent)
        compare(meta,ng,U.group(intro[mask],user,fold),spaces,features,user,fold,selected,out,cache)
    for scale,region,continent,mask in S.groups(sn):
        if scale!="TDWG3":continue
        meta=dict(species=sp,comparison="native_leave_region_out",scale=scale,region=region,continent=continent)
        compare(meta,U.group(native[~mask],user,fold),U.group(native[mask],user,fold),spaces,features,user,fold,selected,out)
    meta=dict(species=sp,comparison="native_split_observer",scale="all",region="all",continent="all")
    compare(meta,U.group(native[fold[:n]==0],user,fold),U.group(native[fold[:n]==1],user,fold),spaces,features,user,fold,selected,out)
    print(sp,"JTNM joint coupling complete",flush=True)

def main():
    OUT.mkdir(parents=True,exist_ok=False)
    with P.archive(P.A_ARCH,P.A_SHA) as z:
        old=pd.read_csv(z.open("paired_space_contrasts.csv"),dtype={"region":str,"continent":str})
        old_s=pd.read_csv(z.open("support.csv"),dtype={"region":str,"continent":str})
    old=old[old.complete_weights==3].copy()
    selected=set(map(tuple,old[KEY].drop_duplicates().to_numpy()))
    check(len(selected)==215 and len(old)==645,"original A roster")
    auth=A.authority_source((A.ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(A.ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    check(len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all(),"source roster")
    wild["_cell"]=A.angular_cells(wild.latitude,wild.longitude)
    ref_ids=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).obs_id
    check(len(ref_ids)==144178,"original reference roster")
    land=A.background_mesh(auth)
    wild,land,_=A.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=A.ROOT/"private/rasters")
    measured=A.load_three_axis(A.ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[k for k in measured if k!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    out={"support":[],"metrics":[]};total=0
    for sp,g in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,_,x,t=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
        total+=len(sn)+len(si)
        species(sp,sn,si,x,t,selected,out)
    check(total==161089,"original joint cohort")
    support=pd.DataFrame(out["support"])[old_s.columns]
    pd.testing.assert_frame_equal(support.sort_values(KEY).reset_index(drop=True),old_s.sort_values(KEY).reset_index(drop=True),check_dtype=False)
    d=pd.DataFrame(out["metrics"])
    key=KEY+["weight","replicate","domain","bandwidth"]
    check(len(d)==215*6*2*2 and not d.duplicated(key).any(),"full draw roster")
    # Keep all IPF failures and sensitivity flags. Summaries never silently drop failures.
    for col in ("joint_JS_bits","trait_JS_bits","climate_JS_bits","climate_given_trait_JS_bits","trait_given_climate_JS_bits"):
        check(np.isfinite(d[col]).all() and d[col].between(-TOL,1+TOL).all(),"invalid JS")
    summary=[]
    for key,g in d.groupby(["species","comparison","scale","weight","domain","bandwidth"],sort=True):
        row=dict(zip(["species","comparison","scale","weight","domain","bandwidth"],key))
        row.update(groups=len(g[KEY].drop_duplicates()),draw_rows=len(g),nonconverged=int(g.IPF_status.eq("nonconverged").sum()),extreme=int(g.IPF_status.eq("extreme_reweight").sum()))
        for c in d.select_dtypes(include=np.number):
            if c not in ("replicate","bandwidth"):
                row[c]=g[c].mean()
        summary.append(row)
    s=pd.DataFrame(summary)
    for name,v in (("support",support),("metrics",d),("summary",s)):
        check(not set(v)&{"obs_id","user_id","latitude","longitude","siteid"},"protected column")
        v.to_csv(OUT/(name+".csv"),index=False)
    rec=dict(status="COMPLETE",source=total,groups=215,metric_rows=len(d),
        A_SHA256=P.A_SHA,bandwidths=list(H),landmarks=[-1.5,0.,1.5],aggregate_only=True,
        IPF_nonconverged=int(d.IPF_status.eq("nonconverged").sum()),IPF_extreme=int(d.IPF_status.eq("extreme_reweight").sum()),
        no_pvalues=True,no_causal_inference=True,finite_soft_representation=True)
    (OUT/"receipt.json").write_text(json.dumps(rec,indent=2)+"\n")
    print(s[(s.scale=="all")&(s.bandwidth==.6)].to_string(index=False),flush=True)
    print(json.dumps(rec),flush=True)

if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
