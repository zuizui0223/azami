"""Empirical continuous phenotype and geography decomposition.
Runs only inside the existing authorized PR253 source workflow.
No source download, decryption, credentials, observer weighting or row export.
"""
import hashlib,json,sys
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
from analysis.v5 import part2_geographic_conditional_breadth as P
from analysis.v5 import itv_azami_continuous_geographic_niche as J

A,D,N,T,F,R=P.A,P.D,P.N,P.T,P.F,P.R
Lattice,bounds=P.Lattice,P.bounds
OUT=A.ROOT/"continuous_geographic_empirical"
B_SOURCE=A.ROOT/"private/continuous_B_reference.zip"
B_SHA="73d9c9b1bf14fc9b680a849d3caa2f531ef8a1a82649720564958d5c7091ffb3"
TOL=1e-8
MIN_DISPLAY_ESS=20
NAMES={"chroma":"chroma","angle":"angle","outline":"outline","joint":"chroma+angle+outline"}

def close(a,b):
    np.testing.assert_allclose(a,b,atol=TOL,rtol=TOL)

def display_support(t,m,arm):
    """Exact 1D local effective record count for the numerical trait KDE."""
    t=np.asarray(t,float).ravel();m=np.asarray(m,float)
    lo,hi=arm["ext"]
    assert len(lo)==1
    pos=t/J.STEP;base=np.floor(pos).astype(int);frac=pos-base
    rad=int(4*J.H/J.STEP+.5)
    off=np.arange(-rad,rad+1)
    g=np.exp(-.5*(off/(J.H/J.STEP))**2);g/=g.sum()
    def lookup(k):
        hit=abs(k)<=rad
        return np.where(hit,g[np.clip(k+rad,0,len(g)-1)],0.)
    ess=[];mass=[]
    for ix in range(int(lo[0]),int(hi[0])):
        k=(1-frac)*lookup(ix-base)+frac*lookup(ix-base-1)
        v=m*k;z=float(v.sum());ss=float(v@v)
        ess.append(z*z/ss if ss>0 else 0.);mass.append(z)
    close(mass,arm["p"])
    return np.asarray(ess)

def scalar_or_none(x):
    return float(x) if np.isfinite(x) else None

def field_summary(meta,t0,t1,mom0,mom1,r10,r30,r11,r31,bref,out,curves):
    for name,ix in J.PROJECTIONS.items():
        row=dict(**meta,projection=name)
        y0=t0[:,ix];y1=t1[:,ix]
        try:
            n,i,res=J.compare(y0,*mom0,r10,r30,y1,*mom1,r11,r31)
        except ValueError as exc:
            if str(exc)!="trait_lattice_memory_gate":raise
            out.append(dict(**row,status="trait_lattice_memory_gate"))
            print("CONTINUOUS_EMPIRICAL",json.dumps(out[-1]),flush=True)
            continue
        row.update(status=res["status"],common_mass=float(res["common_mass"]))
        if res["status"]!="COMPLETE":
            out.append(row);print("CONTINUOUS_EMPIRICAL",json.dumps(row),flush=True);continue
        p,q=n["p"],i["p"]
        common=np.minimum(p,q);alpha=common.sum();keep=common>0
        w=common[keep]/alpha
        diff=i["conditional"][:,keep]-n["conditional"][:,keep]
        dens=(q-p)[keep]
        row.update(trait_TV=res["trait_TV"],reference_total_climate_trace=n["total_climate_trace"],
          target_total_climate_trace=i["total_climate_trace"],reference_between_trait=n["between_trait"],
          target_between_trait=i["between_trait"],
          reference_within_trait=res["reference_within_trait"],target_within_trait=res["target_within_trait"])
        for label,arm in (("reference",n),("target",i)):
            for k,v in zip(J.COMP,arm["numer"].reshape(len(J.COMP),-1).sum(1)):
                row[label+"_integrated_"+k]=float(v)
        for k,v in res["common_weighted_delta"].items():
            row["common_delta_"+k]=v
        for k,v in res["common_density_breadth_mass"].items():
            row["common_"+k+"_mass"]=v
        for name2,sel in (("gain",dens>J.TOL*common[keep]),("loss",dens<-J.TOL*common[keep]),
                          ("same",abs(dens)<=J.TOL*common[keep])):
            z=float(w[sel].sum())
            row["common_density_"+name2+"_mass"]=z
            for k,v in zip(J.COMP,diff[:,sel]@w[sel]/z if z>0 else np.full(len(J.COMP),np.nan)):
                row["density_"+name2+"_mean_delta_"+k]=scalar_or_none(v)
        row["common_broadening_mass"]=float(w[diff[-1]>J.TOL].sum())
        row["common_narrowing_mass"]=float(w[diff[-1]<-J.TOL].sum())
        # A fixed publication/support guard is applied ONLY to the displayed
        # scalar curves, never to integrated probabilities.
        if len(ix)==1:
            ess0=display_support(y0,mom0[0],n);ess1=display_support(y1,mom1[0],i)
            ok=(ess0>=MIN_DISPLAY_ESS)&(ess1>=MIN_DISPLAY_ESS)&(common>0)
            row.update(curve_display_common_mass=float(common[ok].sum()/alpha),
              curve_display_native_mass=float(p[ok].sum()),curve_display_introduced_mass=float(q[ok].sum()),
              curve_display_points=int(ok.sum()))
            coord=np.arange(int(n["ext"][0][0]),int(n["ext"][1][0]))*J.STEP
            for h in np.flatnonzero(ok):
                z=dict(**meta,projection=name,trait_native_SD=float(coord[h]),
                     native_density=float(n["density"][h]),introduced_density=float(i["density"][h]),
                     native_record_ESS=float(ess0[h]),introduced_record_ESS=float(ess1[h]))
                for k,a,b in zip(J.COMP,n["conditional"][:,h],i["conditional"][:,h]):
                    z["native_"+k]=float(a);z["introduced_"+k]=float(b)
                curves.append(z)
        if meta["adjustment"]=="raw_coordinates":
            # Exact replay of the earlier raw-coordinate continuous analysis.
            for label,ra in (("reference","native"),("target","introduced")):
                z=bref.loc[(meta["species"],ra,NAMES[name])]
                close([row[label+"_total_climate_trace"],row[label+"_within_trait"],row[label+"_between_trait"]],
                      [z["total"],z["within"],z["between"]])
        out.append(row)
        print("CONTINUOUS_EMPIRICAL",json.dumps(row,allow_nan=False),flush=True)
        del n,i

def unconditional_replay(meta,mom0,mom1,r10,r30,r11,r31,gref):
    # Compare to already-computed exact PR253 unconditional trace.
    z=gref.loc[(meta["species"],meta["background"],meta["adjustment"])]
    for label,mom,r1,r3 in (("reference",mom0,r10,r30),("target",mom1,r11,r31)):
        # Constant numerical phenotype integrates away the conditioning.
        n=J.continuous_arm(np.zeros((len(mom[0]),1)),*mom,r1,r3)
        v=n["numer"].reshape(len(J.COMP),-1).sum(1)
        close([v[0]+v[1],v[2],v[3],v[4]],[z[label+"_within_TDWG3"],
            z[label+"_between_TDWG3_within_TDWG1"],z[label+"_between_TDWG1"],z[label+"_total"]])

def species(sp,sn,si,x,t,env,wild,bref,gref,dref,out,curves):
    n=len(sn);m=len(si)
    y0,y1=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float))
    e,env=D.scale_annual(sn,si,env,x,t)
    e0,e1=e[:n],e[n:]
    r10=sn.tdwg1.astype(int).astype(str).to_numpy();r11=si.tdwg1.astype(int).astype(str).to_numpy()
    r30=sn.tdwg_level3_code.astype(str).to_numpy();r31=si.tdwg_level3_code.astype(str).to_numpy()
    P.geocodes(np.r_[r10,r11],np.r_[r30,r31])
    base=dict(species=sp,reference_records=n,target_records=m,weight="record")
    a0,a1=J.raw_moments(e0),J.raw_moments(e1)
    field_summary(dict(**base,background="none",adjustment="raw_coordinates"),y0,y1,a0,a1,
                  r10,r30,r11,r31,bref,out,curves)
    bn=env.loc[env._range.eq("native")];bi=env.loc[env._range.eq("introduced")]
    wn=wild.loc[wild.range_state.eq("native")];wi=wild.loc[wild.range_state.eq("introduced")]
    for bg in D.BACKGROUNDS:
        nbg=D.buffer(bn,wn) if bg=="buffer200km" else bn
        ibg=D.buffer(bi,wi) if bg=="buffer200km" else bi
        xx=nbg[["pc0","pc1","pc2"]].to_numpy(float);zz=ibg[["pc0","pc1","pc2"]].to_numpy(float)
        ext=bounds(np.vstack((e,xx,zz)))
        L0=Lattice(e0,np.ones(n)/n,ext);L1=Lattice(e1,np.ones(m)/m,ext)
        B0=Lattice(xx,nbg._area_weight.to_numpy(float),ext).p
        B1=Lattice(zz,ibg._area_weight.to_numpy(float),ext).p
        _,_,f0,f1=D.analog(B0,B1)
        coords=[np.arange(lo,hi)*P.G.STEP for lo,hi in zip(L0.lo,L0.hi)]
        for adjustment,fs in (("raw",(np.ones(L0.shape),np.ones(L1.shape))),("common_availability",(f0,f1))):
            meta=dict(**base,background=bg,adjustment=adjustment,
                 reference_retained_mass=float((L0.p*fs[0]).sum()),target_retained_mass=float((L1.p*fs[1]).sum()))
            mom0=P.record_moments(L0,fs[0],coords);mom1=P.record_moments(L1,fs[1],coords)
            unconditional_replay(meta,mom0,mom1,r10,r30,r11,r31,gref)
            if adjustment=="common_availability":
                old=dref.loc[(sp,bg)]
                close([meta["reference_retained_mass"],meta["target_retained_mass"]],
                      [old.reference_standardization_mass,old.target_standardization_mass])
            first=len(out)
            field_summary(meta,y0,y1,mom0,mom1,r10,r30,r11,r31,bref,out,curves)
            if adjustment=="common_availability":
                joint=[v for v in out[first:] if v["projection"]=="joint"][0]
                if joint["status"]=="COMPLETE":
                    close(joint["common_mass"],old.background_standardized_trait_overlap)
            del mom0,mom1
        del L0,L1,B0,B1,f0,f1
    print(sp,"continuous empirical complete",flush=True)

def main():
    OUT.mkdir(parents=True,exist_ok=False)
    # Exact existing aggregate sources, no additional private restoration.
    assert hashlib.sha256(B_SOURCE.read_bytes()).hexdigest()==B_SHA
    with ZipFile(B_SOURCE) as z:
        assert z.testzip() is None and json.loads(z.read("receipt.json"))["status"]=="COMPLETE"
        b=pd.read_csv(z.open("variance.csv"))
    assert len(b)==1568
    b=b.loc[b.scope.eq("all")&b.weight.eq("record")&b.domain.eq("annual3")&b.axis.eq("trace")]
    bref=b.set_index(["species","range_state","subset"])
    assert len(bref)==28 and bref.index.is_unique
    g=pd.read_csv(P.OUT/"metrics.csv")
    assert json.loads((P.OUT/"receipt.json").read_text())["status"]=="COMPLETE" and len(g)==384
    gref=g.loc[g.comparison.eq("introduced_vs_native")&g.weight.eq("record")&
               g.estimand.eq("unconditional")&g.axis.eq("trace")].set_index(["species","background","adjustment"])
    assert len(gref)==8 and gref.index.is_unique
    assert hashlib.sha256(P.BASE.read_bytes()).hexdigest()==P.SHA
    with ZipFile(P.BASE) as z:
        assert z.testzip() is None
        d=pd.read_csv(z.open("comparisons.csv"),dtype={"region":str,"continent":str})
    dref=d.loc[d.comparison.eq("introduced_vs_native")&d.scale.eq("all")&d.weight.eq("record")].set_index(["species","background"])
    assert len(dref)==4 and dref.index.is_unique and dref.status.eq("descriptive").all()
    # This is the same in-memory source assembly already used by PR253.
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
    total=0;out=[];curves=[]
    for sp,g in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,_,x,t=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
        assert (len(sn),len(si))=={"Cirsium arvense":(45875,40577),"Cirsium vulgare":(30560,44077)}[sp]
        total+=len(sn)+len(si)
        species(sp,sn,si,x,t,env,g,bref,gref,dref,out,curves)
    assert total==161089 and len(out)==40
    a=pd.DataFrame(out);c=pd.DataFrame(curves)
    assert not a.duplicated(["species","background","adjustment","projection"]).any()
    assert not c.duplicated(["species","background","adjustment","projection","trait_native_SD"]).any()
    assert (c[["native_record_ESS","introduced_record_ESS"]]>=MIN_DISPLAY_ESS).all().all()
    for name,table in (("summary",a),("scalar_curves",c)):
        assert not set(table)&{"obs_id","user_id","latitude","longitude","region1_code","region3_code","tdwg1","tdwg_level3_code"}
        table.to_csv(OUT/(name+".csv"),index=False)
    rec=dict(status="COMPLETE",source=total,summary_rows=len(a),curve_rows=len(c),
        complete_rows=int(a.status.eq("COMPLETE").sum()),memory_gate_rows=int(a.status.eq("trait_lattice_memory_gate").sum()),
        annual_only=True,record_only=True,hard_trait_classes=False,display_record_ESS=MIN_DISPLAY_ESS,
        integrated_all_common_mass=True,no_pvalues=True,aggregate_only=True,source_workflow_unchanged_authorization=True)
    (OUT/"receipt.json").write_text(json.dumps(rec,indent=2)+"\n")
    print("CONTINUOUS_EMPIRICAL_RECEIPT",json.dumps(rec),flush=True)

def selftest():
    J.selftest()
    rng=np.random.default_rng(11)
    y=rng.normal(size=(45,1));e=rng.normal(size=(45,3));m,a,b=J.raw_moments(e)
    r3=np.arange(45)%5;r1=r3//2
    z=J.continuous_arm(y,m,a,b,r1,r3)
    ess=display_support(y,m,z)
    assert np.max(ess)<=len(y)+TOL and np.max(ess)>1
    print("PASS exact scalar local record ESS reconstruction",flush=True)

if __name__=="__main__":
    if "--self-test" in sys.argv:selftest()
    else:main()
