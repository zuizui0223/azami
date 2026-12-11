"""Strict observed trait windows within fixed TDWG3 regional units.
Only aggregate diagnostics; original annual scales, measures and cohort.
"""
import json,sys
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v5 import itv_joint_window_climate_breadth as W
from analysis.v5 import itv_within_region_core as C
from analysis.v5 import part2_regional_continuous_common_climate as G
J,P,Q,M=W.J,W.P,W.Q,W.M
A,D,N,T,F,R=W.A,W.D,W.N,W.T,W.F,W.R
KEY=W.KEY
REG_KEY=G.KEY
TRAITS=W.TRAITS
AXES=W.AXES
CENTERS=W.C.CENTERS
WIDTHS=W.C.WIDTHS
FLOORS=(20,50)
MODES=("equal_region","common_region_mass")
CENTER_COLS=["center_chroma","center_angle","center_outline"]
WK=KEY+CENTER_COLS+["halfwidth","range_state"]
METRICS={"itv":slice(0,3),"climate":slice(3,8),**{v:j for j,v in enumerate(TRAITS+AXES)}}
OUT=A.ROOT/"itv_within_region_breadth"
SHA="4362dc2a23dd7651d87ba130867d08900d00c28969b6bc4ae1f321bec6d5af4f"
close=C.close

def val(v,metric):
    return float(np.sum(v[METRICS[metric]]))

def calc_ratios(row,base,sub,j):
    a,b=base["var"][j],sub["var"][j]
    for metric in METRICS:
        x,y=val(a,metric),val(b,metric)
        row[metric+"_full_variance"]=x
        row[metric+"_restricted_variance"]=y
        row[metric+"_ratio"]=C.ratio(y,x)
        row[metric+"_pair_dispersion_ratio"]=C.pair_ratio(y,x,sub["ess"][j],base["ess"][j])
    for i,m in enumerate(TRAITS+AXES):row[m+"_mean_shift"]=float(sub["mean"][j,i]-base["mean"][j,i])

def replay_window(meta,base,sub,w,prior,out):
    key=tuple(meta[k] for k in WK);r=prior.loc[key]
    m=float(w.sum());ess=float(m*m/(w@w)) if m>0 else 0.
    status="COMPLETE" if ess>=20 else ("LOW_ESS" if m>0 else "NO_MASS")
    assert status==r.status and int((w>0).sum())==int(r.positive_records)
    close([m,ess],[r.retained_mass,r.record_ESS])
    error=max(abs(m-r.retained_mass),abs(ess-r.record_ESS))
    if status=="COMPLETE":
        q=C.partition(sub,sub["mass"]/m)
        p=C.partition(base,base["mass"]/base["mass"].sum())
        got=[val(q[2],"itv"),val(q[2],"climate"),q[2,6],val(q[0],"climate"),q[0,6],val(p[2],"itv"),val(p[2],"climate")]
        expected=[r.recorded_trait_trace,r.climate_trace,r.BIO15_variance,r.climate_trace_within_TDWG3,r.BIO15_within_TDWG3,r.full_recorded_trait_trace,r.full_climate_trace]
        close(got,expected);error=max(error,float(np.max(abs(np.array(got)-expected))))
    out["replay_windows"].append(dict(**meta,status=status,max_absolute_replay_error=error,retained_mass=m,record_ESS=ess))

def standardize(meta,base,sub,eligible,scope,out):
    for floor in FLOORS:
        for mode in MODES:
            r,p,q,ok=C.fixed_weights(base,sub,eligible,floor,mode)
            row=dict(**meta,scope=scope,ess_floor=floor,region_weight=mode,**r,status="COMPLETE" if p is not None else "NO_SUPPORTED_REGION")
            if p is not None:
                for metric in METRICS:
                    for j,component in enumerate(("within","between","total")):
                        x,y=val(p[j],metric),val(q[j],metric)
                        row[metric+"_"+component+"_full"]=x
                        row[metric+"_"+component+"_restricted"]=y
                        row[metric+"_"+component+"_ratio"]=C.ratio(y,x)
                    a=np.sum(base["var"][ok, METRICS[metric]],axis=1) if isinstance(METRICS[metric],slice) else base["var"][ok,METRICS[metric]]
                    b=np.sum(sub["var"][ok, METRICS[metric]],axis=1) if isinstance(METRICS[metric],slice) else sub["var"][ok,METRICS[metric]]
                    valid=a>0
                    row[metric+"_local_ratio_count"]=int(valid.sum())
                    row[metric+"_median_local_ratio"]=float(np.median(b[valid]/a[valid])) if valid.any() else None
            out["standardized"].append(row)

def arm(meta,frame,y,x,w,roster,prior,full_prior,out):
    z=np.column_stack((y,x))
    codes=frame.tdwg_level3_code.astype(str).to_numpy()
    major=frame.tdwg1.astype(int).astype(str).to_numpy()
    regions,g=np.unique(codes,return_inverse=True);n=len(regions)
    cont=np.array([np.unique(major[g==j])[0] for j in range(n)])
    assert all(len(np.unique(major[g==j]))==1 for j in range(n))
    raw_count=np.bincount(g,minlength=n)
    comp="introduced_vs_native" if meta["range_state"]=="introduced" else "native_leave_region_out"
    eligible=np.zeros(n,bool)
    for j,region in enumerate(regions):
        k=(meta["species"],comp,"TDWG3",region,cont[j])
        if k not in roster.index:continue
        r=roster.loc[k].set_index("endpoint")
        assert len(r)==3 and raw_count[j]==int(r.target_records.iloc[0])
        for i,trait in enumerate(TRAITS):close(y[g==j,i].mean(),r.loc["mean_"+trait].target)
        eligible[j]=True
    assert eligible.sum()==len(roster.loc[(meta["species"],comp)].index.unique())
    # Reconstruct all-regions full variance including ineligible regions.
    base=C.group_stats(z,w,g,n);full=C.partition(base,base["mass"]/base["mass"].sum())
    r=full_prior.loc[tuple(meta[k] for k in KEY+["range_state"])]
    close([val(full[2],"itv"),val(full[2],"climate")],[r.full_recorded_trait_trace,r.full_climate_trace])
    out["replay_full"].append(dict(**meta,regions_all=n,roster_regions=int(eligible.sum()),full_trait_trace=val(full[2],"itv"),full_climate_trace=val(full[2],"climate"),max_replay_error=max(abs(val(full[2],"itv")-r.full_recorded_trait_trace),abs(val(full[2],"climate")-r.full_climate_trace))))
    scopes=[("all",eligible)]
    if meta["range_state"]=="introduced":scopes.extend([("north_america",eligible&(cont=="7")),("outside_north_america",eligible&(cont!="7"))])
    for center in CENTERS:
        for hw in WIDTHS:
            mask=np.all(abs(y-np.asarray(center))<=hw,axis=1);weights=w*mask
            sub=C.group_stats(z,weights,g,n)
            k0=dict(**meta,center_chroma=center[0],center_angle=center[1],center_outline=center[2],halfwidth=hw)
            replay_window(k0,base,sub,weights,prior,out)
            for j in np.flatnonzero(eligible):
                a,b=float(base["mass"][j]),float(sub["mass"][j])
                status="COMPLETE" if min(base["ess"][j],sub["ess"][j])>=20 else ("NO_RESTRICTED_MASS" if b<=0 else "LOW_ESS")
                row=dict(**k0,region=regions[j],continent=cont[j],status=status,
                    original_records=int(raw_count[j]),base_positive_records=int(base["count"][j]),restricted_positive_records=int(sub["count"][j]),
                    base_mass=a,restricted_mass=b,retained_within_region_mass=C.ratio(b,a),base_ESS=float(base["ess"][j]),restricted_ESS=float(sub["ess"][j]))
                if status=="COMPLETE":calc_ratios(row,base,sub,j)
                out["regional"].append(row)
            for label,elig in scopes:standardize(k0,base,sub,elig,label,out)

def evaluate(meta,x,z,y,t,w,v,e0,e1,old,out,sn,si):
    roster,prior,full_prior=old
    arm(dict(**meta,range_state="native"),sn,y,x,w,roster,prior,full_prior,out)
    arm(dict(**meta,range_state="introduced"),si,t,z,v,roster,prior,full_prior,out)
    print("WITHIN_REGION_COMPLETE",meta,flush=True)

def width_summary(d):
    rows=[]
    for key,g in d.groupby(KEY+["range_state"],sort=True):
        base=dict(zip(KEY+["range_state"],key))
        scopes=[("all",g)]
        if base["range_state"]=="introduced":scopes.extend([("north_america",g[g.continent.eq("7")]),("outside_north_america",g[~g.continent.eq("7")])])
        for label,z in scopes:
            for floor in FLOORS:
                good=z[(z.status=="COMPLETE")&(z.base_ESS>=floor)&(z.restricted_ESS>=floor)]
                ids=["region"]+CENTER_COLS
                fields=["itv_ratio","climate_ratio","chelsa_bio15_ratio","climate_pair_dispersion_ratio"]
                a=good.pivot(index=ids,columns="halfwidth",values=fields)
                # Complete support for all three widths and both primary trace ratios.
                needed=pd.MultiIndex.from_product([["itv_ratio","climate_ratio"],WIDTHS])
                a=a.reindex(columns=pd.MultiIndex.from_product([fields,WIDTHS]))
                a=a.dropna(subset=list(needed))
                row=dict(**base,scope=label,ess_floor=floor,eligible_regions=int(z.region.nunique()),
                         supported_region_centers=len(a),supported_regions=int(a.index.get_level_values("region").nunique()),
                         status="COMPLETE" if len(a) else "NO_COMPLETE_WIDTH_SEQUENCE")
                if len(a):
                    for field in fields:
                        h=a[field].dropna()
                        if not len(h):continue
                        for width in WIDTHS:
                            row[field+"_width_"+str(width)]=float(h[width].groupby(level="region").median().mean())
                        delta=h[.25]-h[1.]
                        row[field+"_narrow_minus_wide"]=float(delta.groupby(level="region").median().mean())
                        row[field+"_positive_center_deltas"]=int((delta>0).sum())
                rows.append(row)
    return pd.DataFrame(rows)

def main():
    roster=G.load("regional234.zip","02615e39ee78e2e775d924c4cf0e9a2370cae81139a21614944c73bd2bb866a2","regional","cohort")
    assert len(roster)==7839
    roster=roster[roster.weight.eq("record")&roster.endpoint.isin(["mean_"+t for t in TRAITS])]
    assert len(roster)==603 and not roster.duplicated(REG_KEY+["endpoint"]).any()
    roster=roster.set_index(REG_KEY)
    prior=J.loadzip("joint_window_reference.zip",SHA,"windows",2916)
    prior=prior[prior.measure.eq("own_recorded")].set_index(WK);assert len(prior)==972 and prior.index.is_unique
    full_prior=J.loadzip("joint_window_reference.zip",SHA,"replay",12).set_index(KEY+["range_state"]);assert full_prior.index.is_unique
    old=(roster,prior,full_prior)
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
    total=0;out={k:[] for k in ("regional","standardized","replay_windows","replay_full")}
    for sp,g in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,_,x,t=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
        assert (len(sn),len(si))=={"Cirsium arvense":(45875,40577),"Cirsium vulgare":(30560,44077)}[sp]
        total+=len(sn)+len(si)
        species(sp,sn,si,x,t,env,g,old,out)
    assert total==161089
    expected={"regional":48843,"standardized":7776,"replay_windows":972,"replay_full":12}
    assert {k:len(v) for k,v in out.items()}==expected, {k:len(v) for k,v in out.items()}
    tabs={k:pd.DataFrame(v) for k,v in out.items()}
    assert not tabs["regional"].duplicated(WK+["region"]).any()
    assert not tabs["standardized"].duplicated(WK+["scope","ess_floor","region_weight"]).any()
    tabs["width_summary"]=width_summary(tabs["regional"]);assert len(tabs["width_summary"])==48
    OUT.mkdir(parents=True,exist_ok=False)
    counts={}
    for name,d in tabs.items():
        assert not set(d)&{"obs_id","user_id","latitude","longitude","tdwg_level3_code"}
        d.to_csv(OUT/(name+".csv"),index=False);counts[name]=len(d)
    rec=dict(status="COMPLETE",source=total,regions=201,rows=counts,record_only=True,annual_only=True,
             raw_recorded_windows=True,fixed_region_roster=True,ess_floors=list(FLOORS),aggregate_only=True,no_causal_inference=True)
    (OUT/"receipt.json").write_text(json.dumps(rec,indent=2)+"\n")
    print("ITV_WITHIN_REGION_RECEIPT",json.dumps(rec),flush=True)

def species(sp,sn,si,x,t,env,wild,old,out):
    n,m=len(sn),len(si)
    y,z=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float))
    e,env=D.scale_annual(sn,si,env,x,t)
    def run(bg,adj,w,v):
        evaluate(dict(species=sp,background=bg,adjustment=adj,weight="record"),x,t,y,z,w,v,e[:n],e[n:],old,out,sn,si)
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
    if "--self-test" in sys.argv:C.selftest()
    else:main()
