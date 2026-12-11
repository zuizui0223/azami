"""Joint ITV restriction: exact original kernel weights and strict recorded windows."""
import json,sys
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v5 import jtnm_continuous_joint_phenotype as J
from analysis.v5 import itv_joint_window_core as C
P,Q,M=J.P,J.Q,J.M
A,D,N,T,F,R=J.A,J.D,J.N,J.T,J.F,J.R
KEY=J.KEY
AXES=tuple(M.AXES)
TRAITS=("chroma","angle","outline")
MEASURES=("own_smoothed","shared_smoothed","own_recorded")
COMP=("within_TDWG3","between_TDWG3_within_TDWG1","between_TDWG1","total")
OUT=A.ROOT/"itv_joint_window_breadth"
GEO_SHA="b4a2167948ad3d20b586f33cbc08219b24471f671d32e0c5cffa0825a7dc3a6e"
COV_SHA="4aa3992e0f36a28879fa396840e7980b967a8278f17ff5734e1deee15a802c5c"
close=C.close

def fullgrid_crop(p,grids):
    ans=np.zeros((len(C.INNER),)*3)
    src=[];dest=[]
    for g in grids:
        a,b,c=np.intersect1d(g,C.INNER,return_indices=True)
        src.append(b);dest.append(c)
    ans[np.ix_(*dest)]=p.reshape(tuple(len(g) for g in grids))[np.ix_(*src)]
    return ans

def grid_variance(p,grids):
    p=p.reshape(tuple(len(g) for g in grids));close(p.sum(),1.)
    v=[]
    for j,g in enumerate(grids):
        q=p.sum(axis=tuple(k for k in range(3) if k!=j));z=g*C.STEP
        v.append(q@((z-q@z)**2))
    return np.array(v)

def describe(meta,mom,w,sv,full_sv,raw_mask,out):
    mass=float(w.sum());ess=float(mass**2/(w@w)) if mass>0 else 0.
    status="COMPLETE" if ess>=20 else ("LOW_ESS" if mass>0 else "NO_MASS")
    row=dict(**meta,status=status,retained_mass=mass,record_ESS=ess,
             positive_records=int((w>0).sum()),raw_inside_mass_fraction=float(w[raw_mask].sum()/mass) if mass>0 else None)
    vals={}
    if status=="COMPLETE":
        v=mom.compute(w);full=mom.full
        tt=v["trait_variance"];tf=full["trait_variance"]
        cv=v["climate_components"];cf=full["climate_components"]
        row.update(regions=v["regions"],major_regions=v["major_regions"],region_ESS=v["region_ESS"],
            recorded_trait_trace=float(tt.sum()),full_recorded_trait_trace=float(tf.sum()),
            recorded_trait_trace_ratio=float(tt.sum()/tf.sum()),
            climate_trace=float(cv[3].sum()),full_climate_trace=float(cf[3].sum()),
            climate_trace_ratio=float(cv[3].sum()/cf[3].sum()),
            BIO15_variance=float(cv[3,3]),BIO15_variance_ratio=float(cv[3,3]/cf[3,3]))
        for j,trait in enumerate(TRAITS):
            row[trait+"_recorded_variance"]=float(tt[j])
            row[trait+"_recorded_variance_ratio"]=float(tt[j]/tf[j])
        for j,name in enumerate(COMP):
            row["climate_trace_"+name]=float(cv[j].sum())
            row["BIO15_"+name]=float(cv[j,3])
        if sv is not None:
            row.update(smoothed_trait_trace=float(sv.sum()),full_smoothed_trait_trace=float(full_sv.sum()),smoothed_trait_trace_ratio=float(sv.sum()/full_sv.sum()))
            for j,trait in enumerate(TRAITS):
                row[trait+"_smoothed_variance"]=float(sv[j])
                row[trait+"_smoothed_variance_ratio"]=float(sv[j]/full_sv[j])
        vals=dict(v=v,full=full)
    out["windows"].append(row)
    for j,axis in enumerate(AXES):
        r=dict(**meta,axis=axis,status=status,retained_mass=mass,record_ESS=ess)
        if vals:
            a=vals["v"]["climate_components"][:,j];b=vals["full"]["climate_components"][:,j]
            for k,name in enumerate(COMP):r[name]=float(a[k]);r["full_"+name]=float(b[k])
            r.update(climate_variance_ratio=float(a[3]/b[3]),climate_mean=float(vals["v"]["climate_mean"][j]))
        out["axes"].append(r)
    return row

def evaluate(meta,x,z,y,t,w,v,e0,e1,old,out,r10,r30,r11,r31):
    ref,cov=old;key=tuple(meta[k] for k in KEY)
    grid=J.grids(y,t)
    a,b=M.ClimateGrid(y,grid),M.ClimateGrid(t,grid)
    fp,fq=a.smooth(w),b.smooth(v)
    alpha=float(np.minimum(fp,fq).sum());close(alpha,ref.loc[key].common_mass)
    mats=[C.WindowGrid(y),C.WindowGrid(t)]
    probs=[mats[0].mass(w),mats[1].mass(v)];common=np.minimum(*probs)
    for p,q in zip(probs,(fp,fq)):close(p,fullgrid_crop(q,grid))
    moms=[C.Moments(y,x,r10,r30,w),C.Moments(t,z,r11,r31,v)]
    sm=[C.full_smoothed_marginal(y,w),C.full_smoothed_marginal(t,v)]
    for k,p in enumerate((fp,fq)):
        close(sm[k],grid_variance(p,grid))
        r=cov.loc[key]
        # Prior full raw-coordinate geographic covariance partition, each diagonal.
        want=np.stack([r[r.component.eq(name)].set_index("variable1").loc[list(AXES),"reference" if k==0 else "target"].to_numpy() for name in COMP])
        got=moms[k].full["climate_components"];close(got,want)
        out["replay"].append(dict(**meta,range_state=("native","introduced")[k],joint_overlap=alpha,full_climate_trace=float(got[3].sum()),max_geographic_variance_error=float(abs(got-want).max()),
                                  full_recorded_trait_trace=float(moms[k].full["trait_variance"].sum()),full_smoothed_trait_trace=float(sm[k].sum())))
    coords=np.stack(np.meshgrid(*([C.INNER*C.STEP]*3),indexing="ij"),axis=-1)
    for center in C.CENTERS:
        for hw in C.WIDTHS:
            mask=np.all(abs(coords-np.array(center))<=hw,axis=-1)
            raw_masks=[np.all(abs(q-np.array(center))<=hw,axis=1) for q in (y,t)]
            for measure in MEASURES:
                k0=dict(**meta,center_chroma=center[0],center_angle=center[1],center_outline=center[2],halfwidth=hw,measure=measure)
                rows=[]
                for i,base in enumerate((w,v)):
                    sv=None
                    if measure=="own_recorded":
                        weights=base*raw_masks[i]
                    else:
                        density=probs[i] if measure=="own_smoothed" else common
                        field=np.divide(density*mask,probs[i],out=np.zeros_like(density),where=probs[i]>0)
                        assert field.min()>=0 and field.max()<=1+C.TOL
                        weights=base*mats[i].adjoint(field)
                        mass=float((density*mask).sum());close(weights.sum(),mass)
                        if mass>0:sv=C.cube_moments(density,mask)
                        if sv is not None:assert (sv<=hw*hw+C.TOL).all()
                    row=describe(dict(**k0,range_state=("native","introduced")[i]),moms[i],weights,sv,sm[i],raw_masks[i],out)
                    if measure=="own_recorded" and row["status"]=="COMPLETE":
                        assert all(row[j+"_recorded_variance"]<=hw*hw+C.TOL for j in TRAITS)
                    rows.append(row)
                n,s=rows
                if measure=="shared_smoothed":
                    close(n["retained_mass"],s["retained_mass"])
                    if n["status"]==s["status"]=="COMPLETE":close(n["smoothed_trait_trace"],s["smoothed_trait_trace"])
                pair=dict(**k0,status="COMPLETE" if n["status"]==s["status"]=="COMPLETE" else "INSUFFICIENT_SUPPORT",
                    native_status=n["status"],introduced_status=s["status"],
                    native_mass=n["retained_mass"],introduced_mass=s["retained_mass"],native_record_ESS=n["record_ESS"],introduced_record_ESS=s["record_ESS"])
                if pair["status"]=="COMPLETE":
                    for name in ("recorded_trait_trace_ratio","climate_trace_ratio","BIO15_variance_ratio","raw_inside_mass_fraction"):
                        pair["native_"+name]=n[name];pair["introduced_"+name]=s[name]
                    if measure!="own_recorded":
                        pair["native_smoothed_trait_trace_ratio"]=n["smoothed_trait_trace_ratio"];pair["introduced_smoothed_trait_trace_ratio"]=s["smoothed_trait_trace_ratio"]
                    pair.update(climate_trace_delta=s["climate_trace"]-n["climate_trace"],BIO15_delta=s["BIO15_variance"]-n["BIO15_variance"],
                                introduced_over_native_climate_trace=s["climate_trace"]/n["climate_trace"] if n["climate_trace"]>0 else None,
                                introduced_over_native_BIO15=s["BIO15_variance"]/n["BIO15_variance"] if n["BIO15_variance"]>0 else None)
                    for name in COMP[:3]:
                        pair["climate_delta_"+name]=s["climate_trace_"+name]-n["climate_trace_"+name]
                        pair["BIO15_delta_"+name]=s["BIO15_"+name]-n["BIO15_"+name]
                    close(sum(pair["BIO15_delta_"+a] for a in COMP[:3]),pair["BIO15_delta"])
                    close(sum(pair["climate_delta_"+a] for a in COMP[:3]),pair["climate_trace_delta"])
                out["pairs"].append(pair)
    print("JOINT_WINDOW_COMPLETE",meta,flush=True)

def main():
    ref=J.loadzip("continuous_geographic_reference.zip",GEO_SHA,"summary",40)
    ref=ref[(ref.projection=="joint")&(ref.adjustment!="raw")].set_index(KEY)
    assert len(ref)==6 and ref.index.is_unique
    cov=J.loadzip("original_climate_reference.zip",COV_SHA,"covariance",59520)
    cov=cov.query('comparison=="introduced_vs_native" and weight=="record" and kind=="summary" and label=="unconditional" and variable1==variable2').copy()
    cov=cov[(cov.adjustment!="raw")|(cov.background=="buffer200km")]
    cov.loc[cov.adjustment=="raw","background"]="none";cov.loc[cov.adjustment=="raw","adjustment"]="raw_coordinates"
    cov=cov.set_index(KEY);assert len(cov)==120
    old=(ref,cov)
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
    total=0;out={k:[] for k in ("windows","axes","pairs","replay")}
    for sp,g in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,_,x,t=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
        assert (len(sn),len(si))=={"Cirsium arvense":(45875,40577),"Cirsium vulgare":(30560,44077)}[sp]
        total+=len(sn)+len(si)
        species(sp,sn,si,x,t,env,g,old,out)
    assert total==161089
    expected={"windows":2916,"axes":14580,"pairs":1458,"replay":12}
    assert {k:len(v) for k,v in out.items()}==expected
    OUT.mkdir(parents=True,exist_ok=False)
    for name,rows in out.items():
        d=pd.DataFrame(rows);assert not set(d)&{"obs_id","user_id","latitude","longitude","tdwg_level3_code"}
        d.to_csv(OUT/(name+".csv"),index=False)
    receipt=dict(status="COMPLETE",source=total,rows=expected,record_only=True,annual_only=True,aggregate_only=True,
                 joint_trait_window=True,raw_window_distinct=True,halfwidths=list(C.WIDTHS),center_count=len(C.CENTERS),
                 min_record_ESS=20,climate_partition="recorded coordinates after window weighting",no_causal_inference=True)
    (OUT/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print("ITV_JOINT_WINDOW_RECEIPT",json.dumps(receipt),flush=True)

def species(sp,sn,si,x,t,env,wild,old,out):
    n,m=len(sn),len(si)
    y,z=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float))
    e,env=D.scale_annual(sn,si,env,x,t)
    r10=sn.tdwg1.astype(int).astype(str).to_numpy();r11=si.tdwg1.astype(int).astype(str).to_numpy()
    r30=sn.tdwg_level3_code.astype(str).to_numpy();r31=si.tdwg_level3_code.astype(str).to_numpy()
    def run(bg,adj,w,v):
        evaluate(dict(species=sp,background=bg,adjustment=adj,weight="record"),x,t,y,z,w,v,e[:n],e[n:],old,out,r10,r30,r11,r31)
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
