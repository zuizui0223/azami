"""Grid-free probability counterpart to Part II R3/R4.
Frozen climate labels and local support from verified S2 pipeline.
No angular cell as phenotype comparison unit; block IDs only for conditional
uncertainty and shared local-support strata. All outputs aggregate.
"""
import json,sys
import numpy as np
import pandas as pd
from analysis.v5 import probability_distribution_pilot as P
from analysis.v5 import v143_part2_raw_observations as raw
from analysis.v5 import v143_part2_raw_full_sequence as full
from analysis.v5 import v143_part2_raw_full_redistribution as red
from analysis.v5 import v143_part2_raw_regional_same_cohort as reg
from analysis.v5 import phenotype_continuous_enrichment as n
from analysis.v5 import part2_matched_continuous as r

OUT=r.ROOT/"part2_probability_pilot"
BOOT=399
SEED=20261208
EXPECTED={"Cirsium arvense":(30390,10182,5),"Cirsium vulgare":(30540,13536,1)}
Q=np.array([.2,.8])
TRAIT_ENDS=("joint",*raw.TRAITS)

def shared_weights(frame,lab):
    g=np.array([f"{a}:{b}" for a,b in zip(raw.region(frame),raw.block(frame))])
    w=np.ones(len(frame))
    for k in np.unique(g):
        for l in (0,1):
            ix=(g==k)&(lab==l)
            if not ix.any():raise ValueError("both classes required in shared stratum")
            w[ix]=1./ix.sum()
    return w

def metrics(a,b,support):
    a,b=P.normalize(a),P.normalize(b)
    gain=np.maximum(b-a,0)
    den=gain.sum(-1)
    num=gain[...,support].sum(-1)
    frac=np.divide(num,den,out=np.full_like(den,np.nan),where=den>1e-12)
    return dict(overlap=P.overlap(a,b),total_positive_gain=den,
          comparison_mass_in_native_bins=b[...,support].sum(-1),native_supported_gain_fraction=frac)

def summ(value,draw,ok):
    if ok:
        lo,hi,valid=P.interval(draw)
    else:lo=hi=np.nan;valid=0
    return dict(estimate=float(value),lo=float(lo),hi=float(hi),valid=int(valid))

def compare(sp,section,definition,scope,space,va,vb,fa,fb,reference,cut,weights,endpoints,seed,rows,freq):
    if min(len(fa),len(fb))<5:return
    ba,bb=raw.block(fa),raw.block(fb);ids=np.union1d(ba,bb)
    rng=np.random.default_rng(seed)
    W=rng.multinomial(len(ids),np.full(len(ids),1/len(ids)),size=BOOT)
    infer=min(len(np.unique(ba)),len(np.unique(bb)))>=8
    j1,m1,k=P.codes(va,cut);j2,m2,_=P.codes(vb,cut);jr,mr,_=P.codes(reference,cut)
    A=[j1]+[m1[:,j] for j in range(m1.shape[1])]
    B=[j2]+[m2[:,j] for j in range(m2.shape[1])]
    R=[jr]+[mr[:,j] for j in range(mr.shape[1])]
    dim=[k**m1.shape[1]]+[k]*m1.shape[1]
    for mode,(wa,wb) in weights.items():
        for i,ep in enumerate(endpoints):
            size=dim[i]
            ca=P.by_block(A[i],ba,wa,size,ids);cb=P.by_block(B[i],bb,wb,size,ids)
            support=np.bincount(R[i],minlength=size)>0
            a,b=ca.sum(0),cb.sum(0)
            aa,ab=W@ca,W@cb
            ma=metrics(a,b,support);mb=metrics(aa,ab,support)
            meta=dict(species=sp,section=section,definition=definition,scope=scope,space=space,
                endpoint=ep,weight=mode,reference_records=len(fa),comparison_records=len(fb),
                reference_blocks=len(np.unique(ba)),comparison_blocks=len(np.unique(bb)),
                conditional_spatial_bootstrap=infer)
            for metric,value in ma.items():
                rows.append(dict(**meta,metric=metric,**summ(value,mb[metric],infer)))
            # Retain marginal low/mid/high fractions and every joint bin in a fixed order.
            pa,pb=P.normalize(a),P.normalize(b)
            da,db=P.normalize(aa),P.normalize(ab)
            for j in range(size):
                fq=dict(**meta,bin_index=j,native_bin_present=bool(support[j]),
                    reference_probability=float(pa[j]),comparison_probability=float(pb[j]))
                freq.append(dict(**fq,**summ(pb[j]-pa[j],db[:,j]-da[:,j],infer)))

def weight_pair(a,b):
    return {"records":(np.ones(len(a)),np.ones(len(b)))}

def local_comparisons(sp,definition,sn,si,lab,v,u,cut,out,index):
    g=np.array([f"{a}:{b}" for a,b in zip(raw.region(si),raw.block(si))])
    keep=red.both_classes(g,lab,raw.local_support(si,lab)&(lab>=0))
    f=si.loc[keep].reset_index(drop=True);ll=lab[keep];x=u[keep]
    if len(f)<60 or min(np.bincount(ll,minlength=2))<20:
        out["coverage"].append(dict(species=sp,definition=definition,section="R4_local",reference_records=int((ll==0).sum()),
              comparison_records=int((ll==1).sum()),status="insufficient_support"));return
    wa=shared_weights(f,ll);a,b=ll==0,ll==1
    out["coverage"].append(dict(species=sp,definition=definition,section="R4_local",
           reference_records=int(a.sum()),comparison_records=int(b.sum()),status="estimated"))
    compare(sp,"R4_local",definition,"all","trait3",x[a],x[b],f.loc[a],f.loc[b],v,cut,
        {"records":(np.ones(a.sum()),np.ones(b.sum())),
         "shared_stratum_record":(wa[a],wa[b])},TRAIT_ENDS,SEED+index,
        out["probability"],out["frequencies"])

def species(sp,f,env,ref_ids,out,index):
    cf=f.dropna(subset=list(r.AXES));sn0,si0=[cf.loc[cf.range_state==k] for k in r.RANGES]
    en=env[env._range=="native"];ei=env[env._range=="introduced"]
    rn,ri=[cf.loc[(cf.range_state==k)&cf.obs_id.isin(ref_ids)] for k in r.RANGES]
    tr,edges,oldnat,oldinv=n._pca_env_2d(en,ei,rn,ri,return_grid=True)
    old=1-abs(oldnat-oldinv).sum()/2
    np.testing.assert_allclose(old,full.OLD_D[sp],atol=1e-5)
    nat,inv=full.raw_pca(tr,edges,en,ei,sn0,si0)["records"]
    sn,si=[raw.eligible(f.loc[f.range_state==k]) for k in r.RANGES]
    assert (len(sn),len(si))==full.COUNTS[sp]
    lab=full.labels(si,tr,edges,nat,inv,"core95")
    assert tuple(int((lab==k).sum()) for k in (0,1,-1))==EXPECTED[sp]
    oldlab=full.labels(si,tr,edges,oldnat,oldinv,"core95")
    alt=full.labels(si,tr,edges,nat,inv,"surplus")
    v,u=sn[raw.cols()].to_numpy(float),si[raw.cols()].to_numpy(float)
    tc=P.cuts(v,Q)
    a,b=full.zscale(sn[list(r.AXES)].to_numpy(float),si[list(r.AXES)].to_numpy(float))
    ca,cb,expl=reg.pca3(a,b)
    cc=P.cuts(ca,Q)
    out["climate_reference"].append(dict(species=sp,old_schoener_d=old,raw_schoener_d=1-abs(nat-inv).sum()/2,
           raw_novel_density_mass=float(inv[~n._probability_content(nat,.95)].sum()),
           native_records=len(sn),introduced_records=len(si),
           analogous_records=int((lab==0).sum()),novel_records=int((lab==1).sum()),
           outside_records=int((lab==-1).sum()),climate3_explained_variance=expl,
           trait_cutpoints=tc.tolist(),climate3_cutpoints=cc.tolist()))
    for j,(name,ll) in enumerate((("raw_core95",lab),("old_core95",oldlab),("raw_density_surplus",alt))):
        scopes={"all":np.ones(len(si),bool),"south":si.latitude.to_numpy()<0}
        for scope,mask in scopes.items():
            use=(ll==1)&mask
            out["coverage"].append(dict(species=sp,definition=name,section="R3_"+scope,
                reference_records=len(sn),comparison_records=int(use.sum()),status="estimated" if use.sum()>=5 else "insufficient_support"))
            if use.sum()<5:continue
            fv=si.loc[use]
            weights=weight_pair(sn,fv)
            ss=SEED+100*index+10*j+int(scope=="south")
            # Exactly the same records, 3 dimensions and fixed native quantiles.
            compare(sp,"R3_native_novel",name,scope,"trait3",v,u[use],sn,fv,v,tc,weights,TRAIT_ENDS,ss,
                   out["probability"],out["frequencies"])
            compare(sp,"R3_native_novel",name,scope,"climate3",ca,cb[use],sn,fv,ca,cc,weights,
                   ("joint","PC1","PC2","PC3"),ss,out["probability"],out["frequencies"])
        local_comparisons(sp,name,sn,si,ll,v,u,tc,out,100*index+j)
    # Shared climatic support baseline using the earlier continuous five-axis caliper.
    na,nb=red.analogue(a,b),red.analogue(b,a)
    if min(na.sum(),nb.sum())>=5:
        compare(sp,"R4_native_introduced_shared_climate","continuous_analogue","all","trait3",v[na],u[nb],
           sn.loc[na],si.loc[nb],v,tc,weight_pair(sn.loc[na],si.loc[nb]),TRAIT_ENDS,SEED+1000+index,
           out["probability"],out["frequencies"])
    print(sp,"probability pilot complete",flush=True)

def self_test():
    P.self_test()
    z=metrics(np.array([2.,2.,0.]),np.array([0.,2.,2.]),np.array([True,True,False]))
    assert np.isclose(z["overlap"],.5) and np.isclose(z["total_positive_gain"],.5)
    assert np.isclose(z["native_supported_gain_fraction"],0)
    # Same class mass per retained stratum; no geographic-cell weighting.
    f=pd.DataFrame(dict(latitude=[40.,40.1,40.2],longitude=[1.,1.1,1.2]))
    w=shared_weights(f,np.array([0,0,1]))
    np.testing.assert_allclose(w,[.5,.5,1.])
    print("PASS shared-support probability and redistribution tests")

def main():
    OUT.mkdir(parents=True,exist_ok=True)
    auth=r.authority_source((r.ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(r.ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    assert len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all()
    # This legacy angular cell is used solely to replay the immutable old climate-reference
    # subsampling and verify its D; no phenotype probabilities are aggregated by cell.
    wild["_cell"]=r.angular_cells(wild.latitude,wild.longitude)
    ref_ids=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).obs_id
    assert len(ref_ids)==144178
    land=r.background_mesh(auth)
    wild,land,_=r.apply_original_five_CHELSA(wild,land,source_meta=__import__("pathlib").Path("analysis/v4/environment_source_metadata.json"),work=r.ROOT/"private/rasters")
    measured=r.load_three_axis(r.ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[c for c in measured if c!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    out={k:[] for k in ("probability","frequencies","climate_reference","coverage")}
    for i,(sp,f) in enumerate(wild.groupby("taxon_name",sort=True)):
        env,_=n._background_species_audit(auth,land.dropna(subset=list(n.VARIABLES)),sp,land)
        species(sp,f.sort_values("obs_id",kind="stable"),env,ref_ids,out,i)
    for k,rows in out.items():
        df=pd.DataFrame(rows)
        assert not set(df)&{"obs_id","user_id","latitude","longitude","accepted_key"}
        df.to_csv(OUT/(k+".csv"),index=False)
        if k=="probability":
            mask=df.section.eq("R3_native_novel")&df.definition.eq("raw_core95")&df.endpoint.eq("joint")&df.metric.eq("overlap")
            print(df.loc[mask].to_string(index=False),flush=True)
        elif k=="frequencies":
            mask=df.section.eq("R4_local")&df.endpoint.eq("chroma")&df.definition.eq("raw_core95")&df.bin_index.isin([0,2])
            print(df.loc[mask].to_string(index=False),flush=True)
        elif k=="coverage":print(df.to_string(index=False),flush=True)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",aggregate_only=True,
        analysis_unit="original observation",no_angular_phenotype_comparison_cells=True,
        legacy_reference_replay_only=True,primary="raw_core95; original record weight",
        shared_support_sensitivity="equal stratum mass, no cell averaging",
        cutpoints="native record-weighted 20/80 quantiles; 27 joint bins",
        paired_spatial_block_bootstrap=BOOT,conditional_on_climate_boundary_and_cutpoints=True,
        no_fitted_detection_or_observer_correction=True,no_new_p_values=True),indent=2)+"\n")
if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
