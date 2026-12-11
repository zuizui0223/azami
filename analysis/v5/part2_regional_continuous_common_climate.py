"""Regional continuous trait location on identical shared annual climate density.
Replays the existing regional roster. No raw record or lattice exports.
"""
import hashlib,json,sys
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
from analysis.v5 import part2_original_climate_geographic_attribution as P

A,D,N,T,F,R,S,U,C=P.A,P.D,P.N,P.T,P.F,P.R,P.S,P.U,P.C
Lattice=P.Lattice
OUT=A.ROOT/"regional_continuous_common_climate"
KEY=["species","comparison","scale","region","continent"]
TRAITS=("chroma","angle","outline")
FLOORS=("all_common","native_represented","both_represented")
TOL=1e-8

def close(a,b):np.testing.assert_allclose(a,b,atol=TOL,rtol=TOL)

def load(name,sha,member,field):
    p=A.ROOT/"private"/name
    assert hashlib.sha256(p.read_bytes()).hexdigest()==sha
    with ZipFile(p) as z:
        assert z.testzip() is None
        r=json.loads(z.read("receipt.json"));assert r["status"]=="COMPLETE" and r[field]==161089
        return pd.read_csv(z.open(member+".csv"),dtype={"region":str,"continent":str})

def arm(e,y):
    assert len(e)==len(y)>0 and np.isfinite(e).all() and np.isfinite(y).all()
    L=Lattice(e,np.ones(len(e))/len(e))
    mu=y.mean(0)
    nums=[L.smooth(y[:,j]) for j in range(3)]
    close([z.sum() for z in nums],mu)
    return L,mu,nums

def ess(L,sl,common):
    p=L.p[sl]
    ratio=np.divide(common,p,out=np.zeros_like(common),where=p>0)
    f=np.zeros(L.shape);f[sl]=ratio
    mass=float(common.sum())
    w=L.w*C.adjoint(L,f)
    close(w.sum(),mass)
    return float(mass*mass/(w@w)) if mass>0 and w@w>0 else None

def compare(meta,a,b,out,old=None,prev=None):
    ln,mn,nn=a;li,mi,ni=b
    if old is not None:
        q=old.loc[tuple(meta[k] for k in KEY)]
        assert len(q)==3
        for j,t in enumerate(TRAITS):
            r=q.loc[q.endpoint.eq("mean_"+t)].iloc[0]
            assert int(r.target_records)==len(li.w)
            close([mn[j],mi[j],mi[j]-mn[j]],[r.reference,r.target,r.delta])
    ix=C.slices(ln,li)
    if ix is None:
        alpha=0.
    else:
        p,q=ln.p[ix[0]],li.p[ix[1]]
        common=np.minimum(p,q);alpha=float(common.sum())
    if prev is not None:close(alpha,prev.loc[tuple(meta[k] for k in KEY)].alpha)
    if alpha<=0:
        for floor in FLOORS:
            for j,t in enumerate(TRAITS):
                out.append(dict(**meta,trait=t,support=floor,status="NO_COMMON_MASS",reference_records=len(ln.w),
                    target_records=len(li.w),alpha=alpha,retained_common_mass=0.,
                    native_mean=float(mn[j]),target_mean=float(mi[j]),raw_delta=float(mi[j]-mn[j])))
        return
    masks={"all_common":common>0,"native_represented":(common>0)&(p>=1e-4*ln.p.max()),
           "both_represented":(common>0)&(p>=1e-4*ln.p.max())&(q>=1e-4*li.p.max())}
    for floor,mask in masks.items():
        mm=common*mask;mass=float(mm.sum())
        if mass>0:
            en,ei=ess(ln,ix[0],mm),ess(li,ix[1],mm)
        else:en=ei=None
        for j,t in enumerate(TRAITS):
            row=dict(**meta,trait=t,support=floor,status="COMPLETE" if mass>0 else "NO_REPRESENTED_COMMON_MASS",
                reference_records=len(ln.w),target_records=len(li.w),alpha=alpha,retained_common_mass=mass,
                fraction_of_common_mass=mass/alpha,native_mean=float(mn[j]),target_mean=float(mi[j]),
                raw_delta=float(mi[j]-mn[j]),reference_record_ESS=en,target_record_ESS=ei,
                ESS20=bool(en is not None and ei is not None and min(en,ei)>=20))
            if mass>0:
                hn=np.divide(nn[j][ix[0]],p,out=np.zeros_like(p),where=p>0)
                hi=np.divide(ni[j][ix[1]],q,out=np.zeros_like(q),where=q>0)
                cn=float(np.sum(mm*hn)/mass);ci=float(np.sum(mm*hi)/mass)
                d=hi-hn;delta=ci-cn
                pos=float(mm[d>TOL].sum()/mass);neg=float(mm[d<-TOL].sum()/mass)
                same=float(mm[abs(d)<=TOL].sum()/mass)
                close(pos+neg+same,1.)
                close(np.sum(mm*d),mass*delta)
                row.update(common_reference_mean=cn,common_target_mean=ci,common_delta=delta,
                    shared_mean_contribution=mass*delta,remaining_mean_contribution=float(mi[j]-mn[j]-mass*delta),
                    positive_conditional_mass=pos,negative_conditional_mass=neg,equal_conditional_mass=same)
            out.append(row)

def species(sp,sn,si,x,t,selected,old,prev,out):
    n,m=len(sn),len(si)
    y,z=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float))
    a,b,_=U.pca3(x,t)
    ref=arm(a,y);seen=set()
    for scale,region,continent,mask in S.groups(si):
        key=(sp,"introduced_vs_native",scale,region,continent)
        if key not in selected:continue
        compare(dict(zip(KEY,key)),ref,arm(b[mask],z[mask]),out,old,prev);seen.add(key)
    del ref
    for scale,region,continent,mask in S.groups(sn):
        key=(sp,"native_leave_region_out",scale,region,continent)
        if key not in selected:continue
        compare(dict(zip(KEY,key)),arm(a[~mask],y[~mask]),arm(a[mask],y[mask]),out,old,prev);seen.add(key)
    assert seen=={k for k in selected if k[0]==sp}
    print(sp,len(seen),"regional continuous comparisons complete",flush=True)

def summarize(d):
    rows=[]
    for sp,g in d.groupby("species",sort=True):
        i=g[g.comparison.eq("introduced_vs_native")];n=g[g.comparison.eq("native_leave_region_out")]
        for label,h in (("all_introduced",i),("north_america",i[i.continent.eq("7")]),
                        ("outside_north_america",i[~i.continent.eq("7")]),("native_LOO",n)):
            for (trait,support),z in h.groupby(["trait","support"],sort=True):
                good=z[z.status.eq("COMPLETE")]
                ok=good[good.ESS20]
                row=dict(species=sp,scope=label,trait=trait,support=support,regions=len(z),
                         complete=len(good),ESS20_regions=len(ok),raw_positive=int((z.raw_delta>TOL).sum()),
                         mean_raw_delta=float(z.raw_delta.mean()))
                for suffix,q in (("all",good),("ESS20",ok)):
                    row["mean_common_delta_"+suffix]=float(q.common_delta.mean()) if len(q) else None
                    row["positive_common_"+suffix]=int((q.common_delta>TOL).sum())
                    row["mean_common_mass_"+suffix]=float(q.retained_common_mass.mean()) if len(q) else None
                    row["record_weighted_common_delta_"+suffix]=float(np.average(q.common_delta,weights=q.target_records)) if len(q) else None
                    row["mean_positive_conditional_mass_"+suffix]=float(q.positive_conditional_mass.mean()) if len(q) else None
                rows.append(row)
    return pd.DataFrame(rows)

def selftest():
    rng=np.random.default_rng(73);e=rng.normal(size=(40,3));y=rng.normal(size=(40,3));a=arm(e,y)
    out=[];compare({},a,a,out)
    close([z["common_delta"] for z in out],0.)
    shift=np.array([.5,-.2,.1]);b=arm(e,y+shift)
    out=[];compare({},a,b,out)
    close([z["common_delta"] for z in out],np.tile(shift,3))
    close([z["positive_conditional_mass"] for z in out],np.tile([1.,0.,1.],3))
    print("PASS exact signed continuous moments, identical and known-shift comparisons",flush=True)

def benchmarks():
    old=load("regional234.zip","02615e39ee78e2e775d924c4cf0e9a2370cae81139a21614944c73bd2bb866a2","regional","cohort")
    prev=load("regional243.zip","a1abe903f072fad54748e1b3ff971c64a83d937b6745fbe13f2887b872699ec3","effects","source")
    assert len(old)==7839 and len(prev)==61920
    old=old[old.weight.eq("record")&old.endpoint.isin(["mean_"+t for t in TRAITS])].copy()
    assert len(old)==603 and not old.duplicated(KEY+["endpoint"]).any()
    selected=set(map(tuple,old[KEY].drop_duplicates().to_numpy()));assert len(selected)==201
    prev=prev[prev.weight.eq("record")&prev.scale.eq("TDWG3")&prev.domain.eq("annual3")&
              prev.endpoint.eq("high_chroma")&prev.floor.eq("represented")&prev.functional.eq("full")].copy()
    assert len(prev)==201 and not prev.duplicated(KEY).any() and set(map(tuple,prev[KEY].to_numpy()))==selected
    old=old.set_index(KEY);prev=prev.set_index(KEY)
    return selected,old,prev

def main():
    selected,old,prev=benchmarks()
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
    total=0;out=[]
    for sp,g in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,_,x,t=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
        assert (len(sn),len(si))=={"Cirsium arvense":(45875,40577),"Cirsium vulgare":(30560,44077)}[sp]
        total+=len(sn)+len(si);species(sp,sn,si,x,t,selected,old,prev,out)
    assert total==161089 and len(out)==1809
    d=pd.DataFrame(out)
    assert not d.duplicated(KEY+["trait","support"]).any()
    s=summarize(d);assert len(s)==72
    OUT.mkdir(parents=True,exist_ok=False)
    for name,tab in (("regional",d),("summary",s)):
        assert not set(tab)&{"obs_id","user_id","latitude","longitude","tdwg1","tdwg_level3_code"}
        tab.to_csv(OUT/(name+".csv"),index=False)
    rec=dict(status="COMPLETE",source=total,regions=201,regional_rows=len(d),summary_rows=len(s),
        completed_rows=int(d.status.eq("COMPLETE").sum()),record_only=True,annual_only=True,
        continuous=True,no_new_support_selection=True,aggregate_only=True,no_pvalues=True)
    (OUT/"receipt.json").write_text(json.dumps(rec,indent=2)+"\n")
    print("REGIONAL_CONTINUOUS_RECEIPT",json.dumps(rec),flush=True)
    for _,row in s.iterrows():print("REGIONAL_CONTINUOUS_SUMMARY",row.to_json(),flush=True)

if __name__=="__main__":
    if "--self-test" in sys.argv:selftest()
    elif "--check-benchmarks" in sys.argv:
        selected,old,prev=benchmarks()
        print("PASS verified archive member names, checksums, and complete benchmark roster",len(selected),len(old),len(prev),flush=True)
    else:main()
