"""Part II continuous spatial probability field counterpart.
Same authenticated S2 observations and existing PCA-env novelty definitions.
Field predictions at original locations only; no grid-based phenotype aggregation.
Spatial blocks are used only for holdout/conditional uncertainty and existing
local comparison support. No new inferred observation process.
"""
import json,sys
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v5 import phenotype_probability_field as F
from analysis.v5 import probability_distribution_pilot as P
from analysis.v5 import part2_probability_pilot as pilot
from analysis.v5 import v143_part2_raw_observations as raw
from analysis.v5 import v143_part2_raw_full_sequence as full
from analysis.v5 import v143_part2_raw_full_redistribution as red
from analysis.v5 import v143_part2_raw_regional_same_cohort as reg
from analysis.v5 import phenotype_continuous_enrichment as n
from analysis.v5 import part2_matched_continuous as r

OUT=r.ROOT/"part2_probability_field"
BOOT=399
SEED=20261208
TRAITS=("angle","chroma","outline")
ENDS=("joint",*TRAITS)
Q=np.array([.2,.8])
EXPECTED={"Cirsium arvense":(30390,10182,5),"Cirsium vulgare":(30540,13536,1)}

def onehot(y):
    return np.eye(27,dtype=np.float32)[y]

def geometry(f):
    return f[["latitude","longitude"]].to_numpy(float)

def block_plan(fa,fb,seed):
    ba,bb=F.block(geometry(fa)),F.block(geometry(fb))
    ids=np.union1d(ba,bb)
    rng=np.random.default_rng(seed)
    W=rng.multinomial(len(ids),np.full(len(ids),1/len(ids)),size=BOOT)
    return ba,bb,ids,np.vstack([np.ones(len(ids)),W])

def aggregate(p,w,b,ids,W):
    p=np.asarray(p,float);w=np.asarray(w,float)
    i=np.searchsorted(ids,b)
    assert np.all(ids[i]==b)
    M=np.column_stack([np.bincount(i,weights=w*p[:,j],minlength=len(ids)) for j in range(p.shape[1])])
    return P.normalize(W@M)

def interval(v,ok):
    v=np.asarray(v,float)
    if ok:lo,hi,valid=P.interval(v[1:])
    else:lo=hi=np.nan;valid=0
    return dict(estimate=float(v[0]),lo=float(lo),hi=float(hi),valid=int(valid))

def compare(meta,pa,pb,fa,fb,native_observed,weights,ends,seed,out):
    """Estimate mass overlap and frequency contrast on observed geographic support.
    Identical block resampling for climate and trait metrics on the same rows.
    """
    if min(len(fa),len(fb))<5:return None
    ba,bb,ids,W=block_plan(fa,fb,seed)
    ok=min(len(np.unique(ba)),len(np.unique(bb)))>=8
    ma,mb=F.marginal(pa),F.marginal(pb)
    ref=F.marginal(native_observed)
    results={}
    for mode,(wa,wb) in weights.items():
        for j,ep in enumerate(ends):
            a=pa if j==0 else ma[:,j-1,:]
            b=pb if j==0 else mb[:,j-1,:]
            u=native_observed if j==0 else ref[:,j-1,:]
            x=aggregate(a,wa,ba,ids,W);y=aggregate(b,wb,bb,ids,W)
            s=u.sum(0)>0
            gain=np.maximum(y-x,0);den=gain.sum(1)
            sup=np.divide(gain[:,s].sum(1),den,out=np.full(len(den),np.nan),where=den>1e-12)
            vals={"overlap":P.overlap(x,y),"positive_mass_gain":den,
                  "comparison_mass_in_observed_native_bins":y[:,s].sum(1),"native_supported_gain_fraction":sup}
            base=dict(**meta,weight=mode,endpoint=ep,reference_records=len(fa),comparison_records=len(fb),
                      reference_blocks=len(np.unique(ba)),comparison_blocks=len(np.unique(bb)),
                      conditional_interval=ok)
            for name,v in vals.items():
                out["probability"].append(dict(**base,metric=name,**interval(v,ok)))
            for k in range(x.shape[1]):
                out["frequencies"].append(dict(**base,bin_index=k,native_bin_present=bool(s[k]),
                    reference_probability=float(x[0,k]),comparison_probability=float(y[0,k]),**interval(y[:,k]-x[:,k],ok)))
            if j==0:results[mode]=(vals["overlap"],ok)
    return results

def check_validation(sp,y,p0,p1,geo,fold,mask,name,out):
    if mask.sum()<5:return
    bl=F.block(geo[mask]);ids,iv=np.unique(bl,return_inverse=True)
    rng=np.random.default_rng(SEED+9)
    W=np.vstack([np.ones(len(ids)),rng.multinomial(len(ids),np.full(len(ids),1/len(ids)),size=BOOT)])
    cnt=np.bincount(iv)
    vals=np.column_stack([F.losses(p0[mask],y[mask]),F.losses(p1[mask],y[mask]),
                         F.brier(p0[mask],y[mask]),F.brier(p1[mask],y[mask])])
    A=np.column_stack([np.bincount(iv,weights=vals[:,j]) for j in range(4)])
    q=(W@A)/(W@cnt)[:,None]
    for j,metric in enumerate(("log_loss","brier")):
        out["validation"].append(dict(species=sp,scope=name,metric=metric,records=int(mask.sum()),blocks=len(ids),
             space_only=float(q[0,2*j]),climate_space=float(q[0,2*j+1]),**interval(q[:,2*j]-q[:,2*j+1],len(ids)>=8)))
        for k in range(F.NFOLD):
            sel=fold[mask]==k
            if sel.any():
                out["validation"].append(dict(species=sp,scope=name,metric=metric,fold=k,
                    records=int(sel.sum()),estimate=float((vals[sel,2*j]-vals[sel,2*j+1]).mean())))

def species(sp,f,env,ref_ids,out,index):
    cf=f.dropna(subset=list(r.AXES))
    sn0,si0=[cf.loc[cf.range_state==k] for k in r.RANGES]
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
    # Canonical angle/chroma/outline order shared with Part I; species-specific
    # native reference cutpoints preserve Part II's biological question.
    v,u=[z[raw.cols()].to_numpy(float)[:,[1,0,2]] for z in (sn,si)]
    cut=P.cuts(v,Q)
    yn,_,_=P.codes(v,cut);yi,_,_=P.codes(u,cut)
    a,b=full.zscale(sn[list(r.AXES)].to_numpy(float),si[list(r.AXES)].to_numpy(float))
    ca,cb,expl=reg.pca3(a,b);cc=P.cuts(ca,Q)
    yc,_,_=P.codes(ca,cc);yd,_,_=P.codes(cb,cc)
    nn=len(sn);ni=len(si);geo=np.vstack([geometry(sn),geometry(si)])
    group=np.r_[np.zeros(nn,int),np.ones(ni,int)]
    y=np.r_[yn,yi]
    p0,p1,_,fold,diag=F.crossfit(geo,group,np.vstack([a,b]),y,with_derivatives=False)
    out["fit_diagnostics"].extend(dict(species=sp,**d) for d in diag)
    pred={"observed":(onehot(yn),onehot(yi)),"space_only":(p0[:nn],p0[nn:]),
          "climate_space":(p1[:nn],p1[nn:])}
    ref=pred["observed"][0]
    for mask,name in ((group==0,"native"),(group==1,"introduced"),
        (np.r_[np.zeros(nn,bool),lab==0],"introduced_analogous"),
        (np.r_[np.zeros(nn,bool),lab==1],"introduced_novel")):
        check_validation(sp,y,p0,p1,geo,fold,mask,name,out)
    out["climate_reference"].append(dict(species=sp,native_records=nn,introduced_records=ni,
         raw_schoener_d=float(1-abs(nat-inv).sum()/2),old_schoener_d=float(old),
         analogous=int((lab==0).sum()),novel=int((lab==1).sum()),outside=int((lab==-1).sum()),
         climate3_explained_variance=expl,trait_cutpoints=cut.tolist(),climate_cutpoints=cc.tolist()))
    for j,(definition,ll) in enumerate((("raw_core95",lab),("old_core95",oldlab),("raw_density_surplus",alt))):
        for scope,mask in (("all",np.ones(ni,bool)),("south",si.latitude.to_numpy()<0)):
            use=(ll==1)&mask
            out["coverage"].append(dict(species=sp,section="R3",definition=definition,scope=scope,
                 reference_records=nn,comparison_records=int(use.sum()),status="estimated" if use.sum()>=5 else "insufficient"))
            if use.sum()<5:continue
            fb=si.loc[use];seed=SEED+100*index+10*j+int(scope=="south")
            weights={"records":(np.ones(nn),np.ones(use.sum()))}
            base=dict(species=sp,section="R3_native_novel",definition=definition,scope=scope)
            c=compare(dict(**base,space="climate3",model="observed"),onehot(yc),onehot(yd[use]),sn,fb,
                onehot(yc),weights,("joint","PC1","PC2","PC3"),seed,out)
            for model,(pn,pi) in pred.items():
                t=compare(dict(**base,space="trait3",model=model),pn,pi[use],sn,fb,ref,weights,ENDS,seed,out)
                cv,ok=c["records"];tv,tok=t["records"]
                out["contrasts"].append(dict(**base,model=model,weight="records",climate_overlap=float(cv[0]),
                        trait_overlap=float(tv[0]),**interval(tv-cv,ok and tok)))
        # Original local comparison support and shared destination/block strata;
        # no region-level trait aggregation or change to climate membership.
        g=np.array([f"{a}:{b}" for a,b in zip(raw.region(si),raw.block(si))])
        keep=red.both_classes(g,ll,raw.local_support(si,ll)&(ll>=0))
        fr=si.loc[keep].reset_index(drop=True);local=ll[keep]
        z0,z1=local==0,local==1
        enough=min(z0.sum(),z1.sum())>=20 and len(fr)>=60
        out["coverage"].append(dict(species=sp,section="R4_local",definition=definition,scope="all",
             reference_records=int(z0.sum()),comparison_records=int(z1.sum()),status="estimated" if enough else "insufficient"))
        if enough:
            w=pilot.shared_weights(fr,local)
            weights={"records":(np.ones(z0.sum()),np.ones(z1.sum())),"shared_stratum_record":(w[z0],w[z1])}
            for model,(_,pi) in pred.items():
                q=pi[keep]
                compare(dict(species=sp,section="R4_local",definition=definition,scope="all",space="trait3",model=model),
                    q[z0],q[z1],fr.loc[z0],fr.loc[z1],ref,weights,ENDS,SEED+1000+100*index+j,out)
    na,nb=red.analogue(a,b),red.analogue(b,a)
    if min(na.sum(),nb.sum())>=5:
        for model,(pn,pi) in pred.items():
            compare(dict(species=sp,section="R4_native_introduced_shared_climate",definition="continuous_analogue",scope="all",
                space="trait3",model=model),pn[na],pi[nb],sn.loc[na],si.loc[nb],ref,
                {"records":(np.ones(na.sum()),np.ones(nb.sum()))},ENDS,SEED+2000+index,out)
    print(sp,"continuous field results complete",flush=True)

def self_test():
    F.self_test()
    f=pd.DataFrame(dict(latitude=np.repeat([10.,35.,-25.],10),longitude=np.tile(np.arange(10),3)))
    rng=np.random.default_rng(1);p=rng.dirichlet(np.ones(27),size=30)
    out={"probability":[],"frequencies":[]}
    q=compare(dict(species="synthetic",section="test",definition="test",scope="all",space="trait3",model="space_only"),
            p,p,f,f,p,{"records":(np.ones(30),np.ones(30))},ENDS,SEED,out)
    assert np.isclose(q["records"][0][0],1) and not q["records"][1]
    assert all(np.isclose(x["estimate"],0) for x in out["frequencies"])
    print("PASS matched probability overlap and zero-redistribution contracts")

def main():
    OUT.mkdir(parents=True,exist_ok=True)
    auth=r.authority_source((r.ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(r.ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    assert len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all()
    # Existing reference replay uses its immutable old sampling key; not a
    # phenotype comparison unit in this analysis.
    wild["_cell"]=r.angular_cells(wild.latitude,wild.longitude)
    ref_ids=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).obs_id
    assert len(ref_ids)==144178
    land=r.background_mesh(auth)
    wild,land,_=r.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=r.ROOT/"private/rasters")
    measured=r.load_three_axis(r.ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[c for c in measured if c!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    out={k:[] for k in ("fit_diagnostics","validation","probability","frequencies","contrasts","coverage","climate_reference")}
    for i,(sp,f) in enumerate(wild.groupby("taxon_name",sort=True)):
        env,_=n._background_species_audit(auth,land.dropna(subset=list(n.VARIABLES)),sp,land)
        species(sp,f.sort_values("obs_id",kind="stable"),env,ref_ids,out,i)
    for k,rows in out.items():
        df=pd.DataFrame(rows)
        assert not set(df)&{"obs_id","user_id","latitude","longitude","accepted_key"}
        df.to_csv(OUT/(k+".csv"),index=False)
        if k=="contrasts":print(df[(df.definition=="raw_core95")&(df.scope=="all")].to_string(index=False),flush=True)
        elif k=="validation":print(df[df.fold.isna()].to_string(index=False),flush=True)
        elif k=="frequencies":
            mask=df.section.eq("R4_local")&df.definition.eq("raw_core95")&df.endpoint.eq("chroma")&df.bin_index.isin([0,2])
            print(df[mask].to_string(index=False),flush=True)
        elif k=="coverage":print(df.to_string(index=False),flush=True)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",aggregate_only=True,
        no_phenotype_cell_comparison=True,model="same ridge-penalized spherical probability field as Part I",
        species_reference_cutpoints="native 20/80 quantiles; canonical angle/chroma/outline",
        primary_weight="records",field_support_km=F.SUPPORT_KM,knots=F.N_KNOTS,folds=F.NFOLD,
        conditional_spatial_block_bootstrap=BOOT,all_fits_converged=all(x["converged"] for x in out["fit_diagnostics"]),
        geographic_holdout_predictions_only=True,raw_novel_definition_replayed=True,
        no_fitted_observation_bias_correction=True,no_new_p_values=True),indent=2)+"\n")
if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
