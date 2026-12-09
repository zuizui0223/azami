"""R4 observation eligibility and partial identification diagnostic.
No new ecological models, no phenotype imputation, no matching changes.
"""
import json,sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from analysis.v5 import r4_dispersion_decomposition as V
M,A,F,R,N,C,P=V.M,V.A,V.F,V.R,V.N,V.C,V.P
OUT=A.ROOT/"r4_measurement_eligibility"
EXPECTED={
 "Cirsium arvense":(20,13,2039,3601,6689,6547),
 "Cirsium vulgare":(31,21,6648,2983,9705,7184),
}
def keys(f,lab):
    return list(zip(R.region(f),R.block(f),f["_cell"].astype(str),lab))
def stratum(f):
    return np.array([f"{a}:{b}" for a,b in zip(R.region(f),R.block(f))])
def pair_denominators(full,flab,selected,slab,pairs):
    fk=keys(full,flab);sk=keys(selected,slab)
    lookup={}
    for i,k in enumerate(fk):lookup.setdefault(k,[]).append(i)
    out=[]
    for q in pairs:
        group=[]
        for name in ("core","edge"):
            ii=q[name];k=sk[ii[0]]
            assert all(sk[i]==k for i in ii)
            group.append(np.asarray(lookup[k],int))
        out.append(group)
    return out
def local_denominators(full,flab,selected,slab,groups):
    fg=stratum(full);sg=stratum(selected)
    fr=R.region(full);sr=R.region(selected)
    a=R.unit(full.latitude,full.longitude);b=R.unit(selected.latitude,selected.longitude)
    keep=np.zeros(len(full),bool)
    for reg in np.unique(sr):
        for k in (0,1):
            i=np.flatnonzero((fr==reg)&(flab==k));j=np.flatnonzero((sr==reg)&(slab==1-k))
            if len(i) and len(j):
                keep[i]=cKDTree(b[j]).query(a[i],k=1)[0]<=R.chord(R.LOCAL)+1e-12
    out=[]
    for q in groups:
        group=[]
        for k,name in enumerate(("core","edge")):
            ii=q[name];g=sg[ii[0]]
            assert np.all(sg[ii]==g)
            group.append(np.flatnonzero(keep&(fg==g)&(flab==k)))
        out.append(group)
    return out
def bounds(e,p):
    return e*p,e*p+1-e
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
    stages={"measurement_row":si0["_measurement_row"].to_numpy(bool),
            "chroma_available":valid[:,0],"angle_available":valid[:,1],
            "outline_available":valid[:,2],"joint_eligible":sel}
    assert np.all(~sel|stages["measurement_row"])
    month=pd.to_numeric(si0.observed_on.astype(str).str.slice(5,7),errors="coerce").fillna(0).to_numpy(int)
    month[(month<1)|(month>12)]=0
    for name,groups,denoms in (
      ("introduced_pairs",pairs,pair_denominators(si0,fl,si,sl,pairs)),
      ("introduced_local",local,local_denominators(si0,fl,si,sl,local))):
        lows=[];bounds_by_class=[]
        for k,label in enumerate(("core","edge")):
            a=[q[label] for q in groups];b=[q[k] for q in denoms]
            assert len(np.unique(np.concatenate(b)))==sum(map(len,b))
            for ii,jj in zip(a,b):
                np.testing.assert_array_equal(np.sort(pos[ii]),np.sort(jj[sel[jj]]))
            p=np.array([low[ii].mean() for ii in a])
            e=np.array([sel[jj].mean() for jj in b])
            l,u=bounds(e,p)
            lows.append(float(p.mean()));bounds_by_class.append((float(l.mean()),float(u.mean())))
            for stage,v in stages.items():
                out["eligibility"].append(dict(species=sp,scope=name,climate_class=label,stage=stage,
                   groups=len(groups),source_records=sum(map(len,b)),stage_records=int(sum(v[jj].sum() for jj in b)),
                   equal_group_rate=float(np.mean([v[jj].mean() for jj in b]))))
            out["bounds"].append(dict(species=sp,scope=name,climate_class=label,observed_low=float(p.mean()),
                joint_eligibility=float(e.mean()),latent_lower=float(l.mean()),latent_upper=float(u.mean())))
            for m in range(13):
                out["calendar_proxy"].append(dict(species=sp,scope=name,climate_class=label,month=m,
                    all_source_mass=float(np.mean([(month[jj]==m).mean() for jj in b])),
                    eligible_mass=float(np.mean([(month[pos[ii]]==m).mean() for ii in a]))))
        ref=V.PAIR[(sp,name,False)][3] if name=="introduced_pairs" else V.LOCAL[(sp,False)][6]
        np.testing.assert_allclose(lows[1]-lows[0],ref,atol=2e-7,rtol=0)
        (l0,u0),(l1,u1)=bounds_by_class
        out["contrast"].append(dict(species=sp,scope=name,observed_difference=lows[1]-lows[0],
            latent_difference_lower=l1-u0,latent_difference_upper=u1-l0,
            zero_compatible=bool(l1-u0<=0<=u1-l0)))
def self_test():
    e=np.array([.5,1.]);p=np.array([.2,.3])
    l,u=bounds(e,p)
    np.testing.assert_allclose(l,[.1,.3])
    np.testing.assert_allclose(u,[.6,.3])
    assert np.all((l<=p)&(p<=u))
    print("PASS sharp hypothetical binary missingness bounds")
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
    out={k:[] for k in ("eligibility","bounds","contrast","calendar_proxy")}
    for i,(sp,f) in enumerate(wild.groupby("taxon_name",sort=True)):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        species(sp,f.sort_values("obs_id",kind="stable"),env,ref_ids,out,i)
    for k,v in out.items():
        d=pd.DataFrame(v);assert not set(d)&{"obs_id","user_id","latitude","longitude","accepted_key","cell","block"}
        d.to_csv(OUT/(k+".csv"),index=False)
        if k!="calendar_proxy":print(k+"\n"+d.to_string(index=False),flush=True)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",source="authenticated S2",
        aggregate_only=True,matching_replayed=True,no_new_models=True,
        limits="missingness bounds hypothetical binary target for all wild photo observations, including nonflowering; no flowering-stage or measurement-error validation; no imputed trait values"),indent=2)+"\n")
if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
