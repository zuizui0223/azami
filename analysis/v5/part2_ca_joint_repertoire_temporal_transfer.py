"""Exact CA mirror of verified CV PR313; same conditional transfer models."""
import hashlib,json,sys,shutil
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
from analysis.v5 import part2_cv_joint_repertoire_temporal_transfer as P
R,K,J,E,I,B,A,D,T,N,F,S=P.R,P.K,P.J,P.E,P.I,P.B,P.A,P.D,P.T,P.N,P.F,P.S
BASE,SHA,KEY,TOL,ECO_SHA,EPS=P.BASE,P.SHA,P.KEY,P.TOL,P.ECO_SHA,P.EPS
OUT=A.ROOT/"part2_ca_joint_repertoire_temporal_transfer"
COMP_SHA="d0f1ce813ace765a04158654c62f407703f0f7399878b838accb87d5e88eb038"
CV_SHA="38b4efcf88ba638faefdfe68f7cb7c560c38ba7fbde2363e6eeb1614dc74c135"
ST,TRAITS=P.ST,P.TRAITS

def load_ca_components():
    f=A.ROOT/"private/pr309_component_reference.zip"
    assert hashlib.sha256(f.read_bytes()).hexdigest()==COMP_SHA
    with ZipFile(f) as z:
        assert z.testzip() is None
        R.COMP_REF=pd.read_csv(z.open("component_replay.csv")).set_index("component")
    assert R.COMP_REF.index.is_unique and R.COMP_REF.species.eq("Cirsium arvense").all()
    assert tuple(int(R.COMP_REF.loc[v,"records"]) for v in ("N001","I001"))==(45279,39551)
    # Verify actual prior CV reference for subsequent matched-label comparison.
    f=A.ROOT/"private/pr313_reference.zip"
    assert hashlib.sha256(f.read_bytes()).hexdigest()==CV_SHA
    with ZipFile(f) as z:
        assert z.testzip() is None
        rec=json.load(z.open("receipt.json"))
        assert rec["source"]==161089 and rec["rows"]["scores"]==128 and rec["rows"]["models"]==992
        assert rec["observer_temporal_holdout"] and not rec["heldout_introduced_margins_used_for_fit"]

def standardize(meta,arms,frames,users,bio,out):
    assert tuple(B.TRAITS)==TRAITS
    weights=[a["w"] for a in arms];u=[np.asarray(v,str) for v in users]
    comp=[f.component.to_numpy(str) for f in frames]
    yr=[pd.to_datetime(f.observed_on,format="mixed",errors="coerce",utc=True).dt.year.to_numpy(float) for f in frames]
    base=[R.combine(f.biocode.to_numpy(str),b) for f,b in zip(frames,bio)]
    soil=[f.soil_class.to_numpy(str) for f in frames];h3=[f.habitat_3x3.to_numpy(str) for f in frames];h9=[f.habitat_9x9.to_numpy(str) for f in frames]
    pc=R.pc_bins(arms)
    ctx=(base,[R.combine(a,b,c) for a,b,c in zip(base,soil,h3)],[R.combine(a,b,c) for a,b,c in zip(base,soil,h9)],
         [R.combine(a,b,c,d) for a,b,c,d in zip(base,soil,h3,pc)])
    state=[np.asarray(a["state"],int) for a in arms]
    for a,y in zip(arms,state):np.testing.assert_array_equal(ST[y],a["labels"])
    half=[K.hashes(v,"cv_joint_repertoire_observer_v1")%2 for v in u]
    periods=[[(y>=2018)&(y<=2021),(y>=2022)&(y<=2025)] for y in yr]
    for trainperiod in (0,1):
        for trainhalf in (0,1):
            sides=(0,1,0,1)
            masks=[(comp[i]==("N001" if i==0 else "I001"))&(weights[i]>0)&periods[i][trainperiod if j<2 else 1-trainperiod]&(half[i]==(trainhalf if j<2 else 1-trainhalf)) for j,i in enumerate(sides)]
            assert not (set(u[0][masks[0]])|set(u[1][masks[1]]))&(set(u[0][masks[2]])|set(u[1][masks[3]]))
            broad=None
            for context,c in zip(R.CONTEXTS,ctx):
                tabs=[P.table(c[i],state[i],u[i],weights[i],m) for i,m in zip(sides,masks)]
                co=P.evaluate(dict(**meta,context=context,train_period=("early","late")[trainperiod],train_half=trainhalf),tabs,out,broad)
                if context=="soil_habitat_3x3":broad=co


def replay_and_compare(key,arms,frames,users,bio,out):
    # Preserve the original PR307 replay for both species. Do not invoke CV-only PR310.
    tmp={k:[] for k in ("cell","scores","coverage")}
    J.compute(key,arms,frames,users,bio,"habitat_3x3","all_years",tmp)
    assert len(tmp["scores"])==8
    for row in tmp["scores"]:
        old=K.PRIOR.loc[tuple(row[k] for k in KEY+["adjustment","outcome","parent"])]
        err=0.;n=0
        assert row["status"]==old.status
        for k,v in row.items():
            if k not in old.index or k in ("panel","status"):continue
            if isinstance(v,(int,float,np.number)):
                x=float(old[k]);assert np.isfinite(x)==np.isfinite(v)
                if np.isfinite(x):err=max(err,abs(float(v)-x));n+=1
        assert err<TOL and n>90,(err,n)
        out["joint_replay"].append(dict(**key,outcome=row["outcome"],parent=row["parent"],numeric_checks=n,max_error=err))
    if key["species"]=="Cirsium arvense":standardize(key,arms,frames,users,bio,out)

def main():
    P.self_test();K.load_prior();load_ca_components()
    OUT.mkdir(parents=True,exist_ok=False);T.OUT=OUT
    assert hashlib.sha256(BASE.read_bytes()).hexdigest()==SHA
    with ZipFile(BASE) as z:
        assert z.testzip() is None
        r=json.load(z.open("receipt.json"))
        old=pd.read_csv(z.open("comparisons.csv"),dtype={"region":str,"continent":str})
    assert r["cohort"]==161089 and len(old)==1188
    assert not old.duplicated(KEY).any()
    ref=old[old.scale.eq("all")].set_index(KEY)
    assert len(ref)==16 and ref.status.eq("descriptive").all()
    prior=E.prior_tables()
    eco,source=E.load_ecoregions()
    assert source['sha256']==ECO_SHA
    I.infer=K.analyze
    K.replay_and_calibrate=replay_and_compare
    auth=A.authority_source((A.ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(A.ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    assert len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all()
    wild["_cell"]=A.angular_cells(wild.latitude,wild.longitude)
    ref_ids=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).obs_id
    assert len(ref_ids)==144178
    land=A.background_mesh(auth)
    wild,land,_=A.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=A.ROOT/"private/rasters")
    measured=A.load_three_axis(A.ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[k for k in measured if k!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    # Climate inputs have already been sampled into memory; discard only the disposable raster cache.
    shutil.rmtree(A.ROOT/"private/rasters",ignore_errors=True)
    path,lc=F.prepared()
    grids,soil_receipt=J.soil_prepared()
    total=0;out={k:[] for k in ("component_replay","scores","models","states","coefficients","replay","joint_replay","eco_coverage")};replays=[]
    for sp,g in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,_,x,t=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
        assert (len(sn),len(si))=={"Cirsium arvense":(45875,40577),"Cirsium vulgare":(30560,44077)}[sp]
        sn,si=sn.copy(),si.copy()
        for f in (sn,si):
            f["ecocode"],f["biocode"],f["eco_status"]=E.assign(f,eco)
            vals,inside=F.sample_local(path,f)
            for s,v in zip(F.SCALES,vals):f[s]=v
            f['soil_class']=J.soil_class(S.assign(f,grids))
            row=dict(species=sp,range_state=f.range_state.iloc[0],records=len(f),
                     unique_eco=int((f.eco_status=="unique").sum()),inside_raster=int(inside.sum()),
                     valid_point=int(f.habitat_point.ne("UNKNOWN").sum()),valid_3x3=int(f.habitat_3x3.ne("UNKNOWN").sum()),valid_9x9=int(f.habitat_9x9.ne("UNKNOWN").sum()),valid_soil=int(f.soil_class.ne("UNKNOWN").sum()))
            expected={("Cirsium arvense","native"):45211,("Cirsium arvense","introduced"):39968,
                ("Cirsium vulgare","native"):30043,("Cirsium vulgare","introduced"):43567}
            assert row["unique_eco"]==expected[(sp,row["range_state"])]
            out["eco_coverage"].append(row);print(json.dumps(row),flush=True)
        if sp=='Cirsium arvense':
            for f,prefix in ((sn,'N'),(si,'I')):f['component']=R.assign_components(f,prefix,out)
        total+=len(sn)+len(si)
        I.species(sp,sn,si,x,t,env,g,ref,out,replays,prior)
    assert total==161089 and len(replays)==8 and len(out["replay"])==16
    assert len(out["scores"])==128 and len(out["models"])==992 and len(out["joint_replay"])==128
    tabs={k:pd.DataFrame(v) for k,v in out.items()};tabs["D1_replay"]=pd.DataFrame(replays)
    for k,d in tabs.items():
        assert len(d)>0,(k,"EMPTY_OUTPUT")
        assert not set(d)&{"obs_id","user_id","latitude","longitude","observed_on"}
        d.to_csv(OUT/(k+".csv"),index=False)
    receipt=dict(status="COMPLETE_CA_JOINT_REPERTOIRE_TEMPORAL_TRANSFER",source=total,rows={k:len(v) for k,v in tabs.items()},
        source_receipt=source,lc100_receipt=lc,soil_receipt=soil_receipt,max_replay=float(tabs["replay"].max_abs_error.max()),
        aggregate_only=True,no_regional_eligibility_filter=True,competition_measured=False,edge_field_validated=False,area_opportunity_tested=False,observer_temporal_holdout=True,heldout_introduced_margins_used_for_fit=False,mirror_cv_reference_sha256=CV_SHA,prior_joint_sha256=K.PRIOR_SHA,prior_component_sha256=COMP_SHA)
    (OUT/"receipt.json").write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n")
    print(json.dumps(receipt,indent=2),flush=True)



if __name__=="__main__":
    if "--self-test" in sys.argv:P.self_test()
    elif "--prepare" in sys.argv:S.prepare();J.soil_prepared();F.prepare()
    else:main()
