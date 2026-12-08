"""Part II joint dependence: four thermal/hydrological climate axes primary,
five-axis climate novelty and model sensitivity. Exact original source cohorts,
no phenotype cell aggregation. Species-specific fields; a section effect is
not identifiable within either one-species analysis.
"""
import json,sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter
from analysis.v5 import phenotype_probability_field as F
from analysis.v5 import phenotype_joint_dependence_field as J
from analysis.v5 import probability_distribution_pilot as P
from analysis.v5 import part2_probability_field as K
from analysis.v5 import part2_probability_pilot as pilot
from analysis.v5 import v143_part2_raw_observations as raw
from analysis.v5 import v143_part2_raw_full_sequence as full
from analysis.v5 import v143_part2_raw_full_redistribution as red
from analysis.v5 import v143_part2_raw_regional_same_cohort as reg
from analysis.v5 import phenotype_continuous_enrichment as n
from analysis.v5 import part2_matched_continuous as r
from analysis.v5 import native_pca_env as npe

OUT=r.ROOT/"part2_joint_dependence_field"
BOOT=399
SEED=20261208
ENDS=K.ENDS
RAD=list(r.AXES).index("chelsa_rsds_mean")
IX=[i for i in range(5) if i!=RAD]
FOUR=[r.AXES[i] for i in IX]

def raw_environment(en,ei,sn,si,axes):
    """Same area-weighted pooled background PCA-env geometry and 80-bin
    density smoothing as historical analysis, with only the named axes.
    Occurrence weights are raw records; climate-space bins are numerical
    density quadrature, never geographic phenotype units.
    """
    assert min(len(en),len(ei))>=npe.MIN_BACKGROUND_POINTS
    assert min(len(sn),len(si))>=npe.MIN_OCCURRENCE_POINTS
    v=np.vstack([en[axes].to_numpy(float),ei[axes].to_numpy(float)])
    w=np.r_[en._area_weight.to_numpy(float)/en._area_weight.sum()/2,
            ei._area_weight.to_numpy(float)/ei._area_weight.sum()/2]
    center=np.average(v,axis=0,weights=w)
    scale=np.sqrt(np.average((v-center)**2,axis=0,weights=w))
    assert np.all(scale>0)
    z=(v-center)/scale;cov=(z*w[:,None]).T@z
    eig,vec=np.linalg.eigh(cov);order=np.argsort(eig)[::-1]
    load=vec[:,order[:2]].copy()
    for k in range(2):
        j=int(np.argmax(abs(load[:,k])))
        if load[j,k]<0:load[:,k]*=-1
    def tr(f):return ((f[axes].to_numpy(float)-center)/scale)@load
    eb=z@load;lo,hi=np.quantile(eb,[.005,.995],axis=0)
    margin=np.maximum((hi-lo)*.1,.1)
    edges=[np.linspace(lo[j]-margin[j],hi[j]+margin[j],npe.BINS+1) for j in range(2)]
    def density(env,occ):
        e,o=tr(env),tr(occ)
        ew=env._area_weight.to_numpy(float);ew=ew/ew.sum()
        h=np.histogram2d(e[:,0],e[:,1],bins=edges,weights=ew)[0]
        q=np.histogram2d(o[:,0],o[:,1],bins=edges,weights=np.full(len(o),1/len(o)))[0]
        assert h.sum()>=.95 and q.sum()>=.80
        h=gaussian_filter(h,npe.KDE_SIGMA_BINS,mode="constant")
        q=gaussian_filter(q,npe.KDE_SIGMA_BINS,mode="constant")
        floor=max(h.max()*.0001,1e-12)
        q/=np.maximum(h,floor);q[h<floor]=0
        assert q.sum()>0
        return q/q.sum()
    return tr,edges,density(en,sn),density(ei,si),float(eig[order[:2]].sum()/eig.sum())

def dependencies(meta,pa,pb,fa,fb,weights,seed,out):
    """Compare pooled compositions after fixing marginal probabilities.
    Signed per-bin change equals marginal-only + association component.
    TV distances are not assumed additive. Conditional local log-odds and
    covariance estimated only for field distributions, not one-hot records.
    """
    if min(len(fa),len(fb))<5:return
    ba,bb,ids,W=K.block_plan(fa,fb,seed)
    enough=min(len(np.unique(ba)),len(np.unique(bb)))>=8
    for wm,(wa,wb) in weights.items():
        a=K.aggregate(pa,wa,ba,ids,W);b=K.aggregate(pb,wb,bb,ids,W)
        finite=np.isfinite(a).all(1)&np.isfinite(b).all(1)
        if not finite[0]:continue
        qa=J.independence(a[finite]);qb=J.independence(b[finite])
        av,bv=a[finite],b[finite]
        def tv(x,y):return .5*np.abs(x-y).sum(1)
        meta0=dict(**meta,weight=wm,reference_records=len(fa),comparison_records=len(fb),
            reference_blocks=len(np.unique(ba)),comparison_blocks=len(np.unique(bb)))
        def emit(metric,v,sel=finite,component="pooled"):
            z=np.full(len(a),np.nan);z[sel]=v
            out["dependence"].append(dict(**meta0,metric=metric,component=component,**K.interval(z,enough)))
        emit("joint_tv",tv(av,bv))
        emit("independent_tv",tv(qa,qb))
        emit("joint_minus_independent_tv",tv(av,bv)-tv(qa,qb))
        aa,ab=J.stats(av),J.stats(bv)
        for j,k in enumerate(J.PAIR_NAMES):
            emit("ordinal_cov_delta_"+k,ab[:,6+j]-aa[:,6+j])
            emit("high_high_excess_delta_"+k,ab[:,9+j]-aa[:,9+j])
        # Avoid log odds and IPF on zero observed bins. Report support.
        pos=finite&(a>0).all(1)&(b>0).all(1)
        if pos[0]:
            q,ok,err=J.rake_chunk(a[pos],b[pos]);ix=np.flatnonzero(pos)
            good=ix[ok]
            if len(good) and good[0]==0:
                target=b[good];start=a[good];ref=q[ok]
                np.testing.assert_allclose(target-start,(ref-start)+(target-ref),atol=1e-12)
                sel=np.zeros(len(a),bool);sel[good]=True
                emit("margin_only_tv",tv(start,ref),sel)
                emit("association_remainder_tv",tv(ref,target),sel)
                for j,k in enumerate(J.PAIR_NAMES):
                    d=J.stats(target)[:,-3+j]-J.stats(start)[:,-3+j]
                    emit("conditional_logOR_delta_"+k,d,sel)
                for j in range(27):
                    for component,v in (("marginal_only",ref[:,j]-start[:,j]),("association_remainder",target[:,j]-ref[:,j])):
                        z=np.full(len(a),np.nan);z[good]=v
                        out["bin_decomposition"].append(dict(**meta0,bin_index=j,component=component,**K.interval(z,enough)))
        out["dependence_support"].append(dict(**meta0,all_positive_point=bool(pos[0]),positive_draws=int(pos.sum())))
        if meta["model"]!="observed":
            # Pointwise conditional effects are different from pooled effects;
            # averaging conditional covariance avoids mixing between-site means.
            sa,sb=J.stats(pa),J.stats(pb)
            for j,k in enumerate(J.NAMES[6:],6):
                # K.aggregate normalizes mass, so aggregate signed statistics
                # using sums over block weights directly.
                def mean(z,w,blocks):
                    ii=np.searchsorted(ids,blocks);den=np.bincount(ii,weights=w,minlength=len(ids))
                    num=np.bincount(ii,weights=w*z,minlength=len(ids))
                    d=W@den
                    return np.divide(W@num,d,out=np.full(len(d),np.nan),where=d>0)
                z=mean(sb[:,j],wb,bb)-mean(sa[:,j],wa,ba)
                out["dependence"].append(dict(**meta0,metric=k+"_delta",component="within_site",**K.interval(z,enough)))

def validation(sp,geo,y,preds,fold,masks,out):
    val=J.dependence_validation(preds,y);blocks=F.block(geo)
    for scope,mask in masks.items():
        for model,m in val.items():
            for metric,v in m.items():
                if metric in ("rake_ok","rake_error"):continue
                keep=mask&np.isfinite(v)
                if keep.sum()<5:continue
                z=J.block_draw(v[keep],np.ones(keep.sum()),blocks[keep],boot=BOOT)[:,0]
                out["validation"].append(dict(species=sp,scope=scope,model=model,metric=metric,records=int(keep.sum()),**K.interval(z,len(np.unique(blocks[keep]))>=8)))
            if model!="space_only" and mask.sum()>=5:
                v=(val["space_only"]["joint_loss"]-m["joint_loss"])[mask]
                z=J.block_draw(v,np.ones(len(v)),blocks[mask],boot=BOOT)[:,0]
                out["validation"].append(dict(species=sp,scope=scope,model=model,metric="space_minus_joint_logloss",records=len(v),**K.interval(z,len(np.unique(blocks[mask]))>=8)))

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
    lab5=full.labels(si,tr,edges,nat,inv,"core95")
    assert tuple(int((lab5==k).sum()) for k in (0,1,-1))==K.EXPECTED[sp]
    tr4,e4,n4,i4,pca4=raw_environment(en,ei,sn0,si0,FOUR)
    lab4=full.labels(si,tr4,e4,n4,i4,"core95")
    v,u=[z[raw.cols()].to_numpy(float)[:,[1,0,2]] for z in (sn,si)]
    cut=P.cuts(v,np.array([.2,.8]));yn,_,_=P.codes(v,cut);yi,_,_=P.codes(u,cut)
    a,b=full.zscale(sn[list(r.AXES)].to_numpy(float),si[list(r.AXES)].to_numpy(float))
    nn,ni=len(sn),len(si);geo=np.vstack([K.geometry(sn),K.geometry(si)])
    group=np.r_[np.zeros(nn,int),np.ones(ni,int)]
    y=np.r_[yn,yi]
    preds,_,fold,diag=J.fit_models(geo,group,np.vstack([a,b]),y,RAD,with_derivatives=False)
    out["fit_diagnostics"].extend(dict(species=sp,**d) for d in diag)
    pred={"observed":(K.onehot(yn),K.onehot(yi))}
    pred.update({model:(p[:nn],p[nn:]) for model,p in preds.items()})
    ref=pred["observed"][0]
    masks={"native":group==0,"introduced":group==1}
    for label,ll in (("four",lab4),("five",lab5)):
        for k,name in ((0,"analogous"),(1,"novel")):
            masks[label+"_"+name]=np.r_[np.zeros(nn,bool),ll==k]
    validation(sp,geo,y,preds,fold,masks,out)
    out["residual_spatial"].extend(dict(species=sp,**z) for z in J.residual_spatial(geo,group,y,preds,fold))
    for j,(definition,ll,ix,den0,den1) in enumerate((("four_axis_core95",lab4,IX,n4,i4),("five_axis_core95",lab5,list(range(5)),nat,inv))):
        ca,cb,expl=reg.pca3(a[:,ix],b[:,ix]);cc=P.cuts(ca,np.array([.2,.8]))
        yc,_,_=P.codes(ca,cc);yd,_,_=P.codes(cb,cc)
        out["climate_reference"].append(dict(species=sp,definition=definition,native_records=nn,introduced_records=ni,
            schoener_d=float(1-abs(den0-den1).sum()/2),analogous=int((ll==0).sum()),novel=int((ll==1).sum()),outside=int((ll==-1).sum()),
            climate3_explained_variance=expl,trait_cutpoints=cut.tolist(),climate_cutpoints=cc.tolist()))
        for scope,mask in (("all",np.ones(ni,bool)),("south",si.latitude.to_numpy()<0)):
            use=(ll==1)&mask
            out["coverage"].append(dict(species=sp,section="R3",definition=definition,scope=scope,reference_records=nn,
                comparison_records=int(use.sum()),status="estimated" if use.sum()>=5 else "insufficient"))
            if use.sum()<5:continue
            fb=si.loc[use];seed=SEED+100*index+10*j+int(scope=="south")
            weights={"records":(np.ones(nn),np.ones(use.sum()))}
            base=dict(species=sp,section="R3_native_novel",definition=definition,scope=scope)
            c=K.compare(dict(**base,space="climate3",model="observed"),K.onehot(yc),K.onehot(yd[use]),sn,fb,
                K.onehot(yc),weights,("joint","PC1","PC2","PC3"),seed,out)
            for model,(pn,pi) in pred.items():
                meta=dict(**base,space="trait3",model=model)
                t=K.compare(meta,pn,pi[use],sn,fb,ref,weights,ENDS,seed,out)
                cv,ok=c["records"];tv,tok=t["records"]
                out["contrasts"].append(dict(**base,model=model,weight="records",climate_overlap=float(cv[0]),trait_overlap=float(tv[0]),**K.interval(tv-cv,ok and tok)))
                dependencies(meta,pn,pi[use],sn,fb,weights,seed,out)
        g=np.array([f"{a}:{b}" for a,b in zip(raw.region(si),raw.block(si))])
        keep=red.both_classes(g,ll,raw.local_support(si,ll)&(ll>=0))
        fr=si.loc[keep].reset_index(drop=True);local=ll[keep]
        z0,z1=local==0,local==1
        enough=min(z0.sum(),z1.sum())>=20 and len(fr)>=60
        out["coverage"].append(dict(species=sp,section="R4_local",definition=definition,scope="all",reference_records=int(z0.sum()),comparison_records=int(z1.sum()),status="estimated" if enough else "insufficient"))
        if enough:
            w=pilot.shared_weights(fr,local)
            weights={"records":(np.ones(z0.sum()),np.ones(z1.sum())),"shared_stratum_record":(w[z0],w[z1])}
            for model,(_,pi) in pred.items():
                q=pi[keep];seed=SEED+1000+100*index+j
                meta=dict(species=sp,section="R4_local",definition=definition,scope="all",space="trait3",model=model)
                K.compare(meta,q[z0],q[z1],fr.loc[z0],fr.loc[z1],ref,weights,ENDS,seed,out)
                dependencies(meta,q[z0],q[z1],fr.loc[z0],fr.loc[z1],weights,seed,out)
        na,nb=red.analogue(a[:,ix],b[:,ix]),red.analogue(b[:,ix],a[:,ix])
        if min(na.sum(),nb.sum())>=5:
            weights={"records":(np.ones(na.sum()),np.ones(nb.sum()))}
            for model,(pn,pi) in pred.items():
                meta=dict(species=sp,section="R4_native_introduced_shared_climate",definition=definition,scope="all",space="trait3",model=model)
                seed=SEED+2000+100*index+j
                K.compare(meta,pn[na],pi[nb],sn.loc[na],si.loc[nb],ref,weights,ENDS,seed,out)
                dependencies(meta,pn[na],pi[nb],sn.loc[na],si.loc[nb],weights,seed,out)
    print(sp,"joint dependence field results complete",flush=True)

def self_test():
    J.self_test()
    rng=np.random.default_rng(3)
    p=rng.dirichlet(np.ones(27),size=30)
    f=pd.DataFrame(dict(latitude=np.repeat([10.,35.,-25.],10),longitude=np.tile(np.arange(10),3)))
    out={k:[] for k in ("dependence","bin_decomposition","dependence_support")}
    dependencies(dict(model="four_axis",species="synthetic"),p,p,f,f,{"records":(np.ones(30),np.ones(30))},SEED,out)
    assert all(abs(x["estimate"])<1e-7 for x in out["dependence"])
    assert all(abs(x["estimate"])<1e-7 for x in out["bin_decomposition"])
    z=rng.normal(size=(400,4))
    e=pd.DataFrame(z,columns=FOUR);e["_area_weight"]=1.
    t,edge,nat,inv,var=raw_environment(e,e,e,e,FOUR)
    np.testing.assert_allclose(nat,inv,atol=1e-12)
    assert np.isclose(nat.sum(),1.) and 0<var<=1 and t(e).shape==(400,2)
    print("PASS R4 joint/marginal decomposition and four-axis climate reference")

def main():
    OUT.mkdir(parents=True,exist_ok=True)
    auth=r.authority_source((r.ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(r.ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    assert len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all()
    wild["_cell"]=r.angular_cells(wild.latitude,wild.longitude)
    ref_ids=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).obs_id
    assert len(ref_ids)==144178
    land=r.background_mesh(auth)
    wild,land,_=r.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=r.ROOT/"private/rasters")
    measured=r.load_three_axis(r.ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[c for c in measured if c!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    out={k:[] for k in ("fit_diagnostics","validation","probability","frequencies","contrasts","coverage","climate_reference","dependence","dependence_support","bin_decomposition","residual_spatial")}
    for i,(sp,f) in enumerate(wild.groupby("taxon_name",sort=True)):
        env,_=n._background_species_audit(auth,land.dropna(subset=list(n.VARIABLES)),sp,land)
        species(sp,f.sort_values("obs_id",kind="stable"),env,ref_ids,out,i)
    for name,rows in out.items():
        df=pd.DataFrame(rows)
        assert not set(df)&{"obs_id","user_id","latitude","longitude","accepted_key"}
        df.to_csv(OUT/(name+".csv"),index=False)
        if name in ("coverage","validation","residual_spatial","contrasts"):print(name+"\n"+df.to_string(index=False),flush=True)
        elif name=="dependence":print(name+"\n"+df[(df.section=="R4_local")&(df.definition=="four_axis_core95")&(df.weight=="shared_stratum_record")].to_string(index=False),flush=True)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",aggregate_only=True,primary_axes=FOUR,
        sensitivity_axes=list(r.AXES),five_axis_source_replayed=True,model="species-specific two-scale spherical spatial fields, range-group effects",
        section_effect="not identifiable within either focal species; Part I uses historical sections",broad_support_km=F.SUPPORT_KM,fine_support_km=J.FINE_SUPPORT_KM,
        all_fits_certified=all(d["converged"] for d in out["fit_diagnostics"]),no_detection_correction=True,no_phenotype_cell_comparison=True,
        conditional_bootstrap=BOOT,no_new_p_values=True),indent=2)+"\n")
if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
