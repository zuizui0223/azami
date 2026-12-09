"""Fixed chroma-only sensitivity on the PR215 premeasurement denominators.

Reopen only measured chroma excluded by the angle/outline eligibility gate.
Retain the native joint-cohort reference, group membership, and all cutoffs.
"""
import json,sys
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v5 import r4_measurement_eligibility as Q
V,M,A,F,R,N,C,P=Q.V,Q.M,Q.A,Q.F,Q.R,Q.N,Q.C,Q.P
EXPECTED=Q.EXPECTED
pair_denominators,local_denominators=Q.pair_denominators,Q.local_denominators
OUT=A.ROOT/"r4_chroma_eligibility_sensitivity"
METRICS=("mean","within_group_variance","between_group_variance","total_variance",
         "low_frequency","middle_frequency","high_frequency")
def stats(z,w,cut):
    assert len(z)>0 and np.isfinite(z).all()
    m=w@z
    l=z<cut[0];h=z>=cut[1];c=~(l|h)
    return np.array([m,w@(z*z),m*m,w@l,w@c,w@h])
def combine(s,W):
    r=W@s
    m,second,m2,low,mid,high=r.T
    np.testing.assert_allclose(low+mid+high,1,atol=1e-10)
    return np.column_stack((m,second-m2,m2-m*m,second-m*m,low,mid,high))
def rows(out,sp,scope,mode,contrast,est,boot,gate):
    for j,metric in enumerate(METRICS):
        lo,hi=V.interval(boot[:,j],gate)
        out["effects"].append(dict(species=sp,scope=scope,weight=mode,
            contrast=contrast,metric=metric,estimate=float(est[j]),lo=lo,hi=hi))
def run_scope(sp,name,si0,si,z,cut,sel,pos,groups,denoms,out,seed):
    blocks=len({g["block"] for g in groups})
    gate=blocks>=8 and (name=="introduced_local" or M.gate(groups))
    W=V.resample(groups,seed)
    for observer in (False,True):
        mode="observer_balanced" if observer else "equal_group_class"
        moments=[]
        for k,label in enumerate(("core","edge")):
            all_rows=[];joint_rows=[];count=[0,0];rates=[]
            for q,d in zip(groups,denoms):
                jj=d[k];joint=pos[q[label]]
                np.testing.assert_array_equal(np.sort(joint),np.sort(jj[sel[jj]]))
                a=jj[np.isfinite(z[jj])]
                assert len(a)>=len(joint)>0 and np.isfinite(z[joint]).all()
                count[0]+=len(a);count[1]+=len(joint)
                wa=M.wclass(si0,a,observer);wj=M.wclass(si0,joint,observer)
                ar=stats(z[a],wa,cut);jr=stats(z[joint],wj,cut)
                all_rows.append(ar);joint_rows.append(jr)
                if not observer:
                    e=sel[a].mean()
                    extra=a[~sel[a]]
                    # With record weights only, the added measured-color records
                    # exactly reconstruct the original color-only frequency.
                    if len(extra):
                        er=stats(z[extra],np.full(len(extra),1/len(extra)),cut)
                        np.testing.assert_allclose(ar[[0,1,3,4,5]],(e*jr+(1-e)*er)[[0,1,3,4,5]],atol=1e-10)
                    else:np.testing.assert_allclose(ar,jr,atol=1e-10)
                    rates.append([e,np.mean(sel[a]&(z[a]<cut[0])),np.mean(z[a]<cut[0])])
            aa=combine(np.stack(all_rows),W);jj=combine(np.stack(joint_rows),W)
            moments.append((jj,aa))
            for cohort,a in (("joint",jj),("chroma_available",aa)):
                for h,metric in enumerate(METRICS):
                    lo,hi=V.interval(a[:,h],gate)
                    out["levels"].append(dict(species=sp,scope=name,weight=mode,
                        climate_class=label,cohort=cohort,metric=metric,estimate=float(a[0,h]),lo=lo,hi=hi))
            out["support"].append(dict(species=sp,scope=name,weight=mode,climate_class=label,
                groups=len(groups),blocks=blocks,source_records=sum(len(d[k]) for d in denoms),
                chroma_records=count[0],joint_records=count[1],added_chroma_records=count[0]-count[1],gate=gate))
            if not observer:
                e,el,l=(W@np.asarray(rates))[0]
                # Rates conditional on measured chroma, not all wild records.
                out["selection"].append(dict(species=sp,scope=name,climate_class=label,
                    joint_given_chroma=float(e),joint_given_low=float(el/l) if l>0 else np.nan,
                    joint_given_nonlow=float((e-el)/(1-l)) if l<1 else np.nan))
        (j0,a0),(j1,a1)=moments
        jdelta=j1-j0;adelta=a1-a0;shift=adelta-jdelta
        ref=V.PAIR[(sp,name,observer)][3] if name=="introduced_pairs" else V.LOCAL[(sp,observer)][6]
        np.testing.assert_allclose(jdelta[0,4],ref,atol=2e-7,rtol=0)
        for contrast,d in (("joint",jdelta),("chroma_available",adelta),
                           ("chroma_available_minus_joint_contrast",shift)):
            rows(out,sp,name,mode,contrast,d[0],d,gate)
def species(sp,f,env,ref_ids,out,index):
    cf=f.dropna(subset=list(A.AXES))
    sn0,si0=[cf.loc[cf.range_state==k].reset_index(drop=True) for k in A.RANGES]
    en=env[env._range=="native"];ei=env[env._range=="introduced"]
    rn,ri=[cf.loc[(cf.range_state==k)&cf.obs_id.isin(ref_ids)] for k in A.RANGES]
    tr,edges,on,oi=N._pca_env_2d(en,ei,rn,ri,return_grid=True)
    np.testing.assert_allclose(1-abs(on-oi).sum()/2,F.OLD_D[sp],atol=1e-5)
    nat,inv=F.raw_pca(tr,edges,en,ei,sn0,si0)["records"]
    sn,si=[R.eligible(f.loc[f.range_state==k]) for k in A.RANGES]
    assert (len(sn),len(si))==F.COUNTS[sp]
    sl=F.labels(si,tr,edges,nat,inv,"core95")
    fl=F.labels(si0,tr,edges,nat,inv,"core95")
    assert tuple(int((sl==k).sum()) for k in (0,1,-1))==P.P.EXPECTED[sp]
    x0,x1=F.zscale(sn[list(A.AXES)].to_numpy(float),si[list(A.AXES)].to_numpy(float))
    z0,z1=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float))
    cut=np.quantile(z0,[.2,.8],axis=0)
    low=z1[:,0]<cut[0,0]
    pairs,_=M.make_pairs(si,sl,x1,"introduced");local=V.local_strata(si,sl)
    n1,n2,c1,e1,c2,e2=EXPECTED[sp]
    assert (len(pairs),len(local))==(n1,n2)
    assert tuple(sum(len(q[k]) for q in groups) for groups in (pairs,local) for k in ("core","edge"))==(c1,e1,c2,e2)
    pos=pd.Index(si0.obs_id).get_indexer(si.obs_id)
    assert (pos>=0).all()
    np.testing.assert_array_equal(fl[pos],sl)
    sel=np.zeros(len(si0),bool);sel[pos]=True
    vv=si0[R.cols()].to_numpy(float)
    valid=np.isfinite(vv);valid[:,1]&=(vv[:,1]>=0)&(vv[:,1]<=180)
    np.testing.assert_array_equal(valid.all(1),sel)
    # Exact original native reference: no recalibration on the newly included records.
    raw=sn[R.cols()[0]].to_numpy(float)
    z=(vv[:,0]-raw.mean())/raw.std()
    np.testing.assert_allclose(z[pos],z1[:,0],atol=1e-10)
    for i,(name,groups,denoms) in enumerate((
        ("introduced_pairs",pairs,pair_denominators(si0,fl,si,sl,pairs)),
        ("introduced_local",local,local_denominators(si0,fl,si,sl,local)))):
        run_scope(sp,name,si0,si,z,cut[:,0],sel,pos,groups,denoms,out,V.SEED+100*index+i)
def self_test():
    z=np.array([-2.,0.,1.,3.]);w=np.ones(4)/4
    a=stats(z,w,np.array([-1.,2.]))
    r=combine(a[None,:],np.ones((1,1)))[0]
    np.testing.assert_allclose(r,[z.mean(),z.var(),0.,z.var(),.25,.5,.25],atol=1e-12)
    print("PASS exact chroma-only variance and frequency identities",flush=True)
def main():
    OUT.mkdir(parents=True,exist_ok=True)
    auth=A.authority_source((A.ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(A.ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    assert len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all()
    wild["_cell"]=A.angular_cells(wild.latitude,wild.longitude)
    ref_ids=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).obs_id
    assert len(ref_ids)==144178
    land=A.background_mesh(auth)
    wild,land,_=A.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=A.ROOT/"private/rasters")
    measured=A.load_three_axis(A.ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[c for c in measured if c!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    raw=pd.read_csv(A.ROOT/"private/original-measured.csv.gz",usecols=["obs_id"],dtype={"obs_id":str})
    assert raw.obs_id.is_unique
    wild["_measurement_row"]=wild.obs_id.isin(raw.obs_id)
    out={k:[] for k in ("levels","effects","support","selection")}
    for i,(sp,f) in enumerate(wild.groupby("taxon_name",sort=True)):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        species(sp,f.sort_values("obs_id",kind="stable"),env,ref_ids,out,i)
    for k,v in out.items():
        d=pd.DataFrame(v)
        assert not set(d)&{"obs_id","user_id","latitude","longitude","accepted_key","cell","block"}
        d.to_csv(OUT/(k+".csv"),index=False)
        if k=="effects":d=d[d.metric.isin(("low_frequency","middle_frequency","high_frequency","total_variance"))]
        if k!="levels":print(k+"\n"+d.to_string(index=False),flush=True)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",source="authenticated S2",
        aggregate_only=True,matching_replayed=True,low_frequency_replays=8,
        method="fixed original native scale and cutoffs, compare existing joint vs expanded measured-chroma records on frozen denominators, conditional block bootstrap; no new models or P values",
        limits="only additional complete-case selection conditional on observed chroma; does not address unavailable or mismeasured chroma, flowering stage, biology or causal selection"),indent=2)+"\n")
if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
