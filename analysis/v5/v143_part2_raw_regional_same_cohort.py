"""Raw same-record regional climate/trait HDR comparison and native calibration."""
import sys,json
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v5 import v143_part2_raw_full_sequence as full
from analysis.v5 import v143_part2_raw_observations as raw
from analysis.v5 import phenotype_continuous_enrichment as n
from analysis.v5 import part2_matched_continuous as r

OUT=r.ROOT/"part2_raw_regional_same_cohort"
SEED=20261208
M=12000
S=1500
B=199
MODES=full.MODES
COUNTS={"Cirsium arvense":(30390,10182,5),"Cirsium vulgare":(30540,13536,1)}
SPACES=("climate5","climate3","trait3")

def weights(f):
    w=raw.weights(f)
    return np.column_stack([w[k] for k in MODES])

def strata(f,lab):
    reg=raw.region(f);south=f.latitude.to_numpy()<0
    key=np.array([f"{a}:{int(b)}:{int(c)}" for a,b,c in zip(reg,south,lab)])
    keys=np.unique(key)
    return [np.flatnonzero(key==k) for k in keys]

def group_masks(f,lab):
    return {(kind,name,cl):m & (np.ones(len(f),bool) if cl=="all" else lab==int(cl=="novel"))
            for (kind,name),m in raw.masks(f).items() for cl in ("all","analogous","novel")}

def pca3(a,b):
    _,_,V=np.linalg.svd(a,full_matrices=False)
    A=a@V[:3].T;C=b@V[:3].T
    sd=A.std(0)
    assert (sd>0).all()
    return A/sd,C/sd,float(np.sum(sd**2)/np.sum(a.var(0)))

def proposal(a,b,parts,rng):
    q=[a[rng.integers(len(a),size=M)],b[rng.integers(len(b),size=M)]]
    draws=np.array([S if len(ix)>=20 else 0 for ix in parts],int)
    for ix,k in zip(parts,draws):
        if k:q.append(b[ix[rng.integers(len(ix),size=k)]])
    q=np.vstack(q);q+=rng.normal(0,full.H,q.shape)
    return q,draws

def assemble(dens,mass,keep):
    return np.sum([dens[i]*mass[i] for i in keep],axis=0)/mass[keep].sum(0)

def density(x,q):
    return full.native_density(x,q)

def geometry(sp,space,a,b,sn,si,lab,parts,groups,w1,w2,plans,out,seed):
    rng=np.random.default_rng(seed)
    q,draws=proposal(a,b,parts,rng)
    ga,gb=raw.block(sn),raw.block(si)
    ids=np.union1d(ga,gb)
    aa,am=full.kernel_blocks(q,a,w1,ga,ids)
    A=aa.sum(1);ds=[];ms=[]
    # Only two scopes need block-resolved comparison density for synchronized bootstrap.
    bd={k:np.zeros((len(q),len(ids))) for k in plans}
    bm={k:np.zeros(len(ids)) for k in plans}
    for ix in parts:
        d,m=full.kernel_blocks(q,b[ix],w2[ix],gb[ix],np.unique(gb[ix]))
        ds.append(d.sum(1));ms.append(w2[ix].sum(0))
        for name,plan in plans.items():
            if plan["mask"][ix].all():
                j=np.searchsorted(ids,np.unique(gb[ix]))
                bd[name][:,j]+=d[:,:,0]*len(ix)
                bm[name][j]+=m[:,0]*len(ix)
            else:assert not plan["mask"][ix].any()
    ms=np.array(ms)
    C=assemble(ds,ms,list(range(len(parts))))
    p=(M*A[:,0]+M*C[:,0]+sum((k*z[:,0] for k,z in zip(draws,ds)),start=np.zeros(len(q))))/len(q)
    assert (p>0).all()
    # Alternating indices preserve half of each even-sized proposal component.
    half=[np.arange(i,len(q),2) for i in (0,1)]
    for (kind,name,cl),mask in groups.items():
        N=int(mask.sum());nb=len(np.unique(gb[mask]))
        meta=dict(species=sp,space=space,group_type=kind,group=name,climate_class=cl,
                  native_records=len(a),comparison_records=N,native_blocks=len(np.unique(ga)),
                  comparison_blocks=nb,proposal_points=len(q))
        keep=[j for j,ix in enumerate(parts) if mask[ix].all()]
        assert sum(len(parts[j]) for j in keep)==N
        if N<20:
            for mode in MODES:out["geometry"].append(dict(**meta,weight=mode,status="insufficient_records"))
            continue
        D=assemble(ds,ms,keep)
        for j,mode in enumerate(MODES):
            z=full.geom_stats(A[:,j],D[:,j],p)
            status="low_mc_ess" if min(z["native_volume_ess"],z["comparison_volume_ess"])<100 else ("sparse_spatial" if nb<3 else "descriptive")
            out["geometry"].append(dict(**meta,weight=mode,status=status,**z))
        for j,ix in enumerate(half):
            z=full.geom_stats(A[ix,0],D[ix,0],p[ix])
            out["halves"].append(dict(**meta,half=j+1,shared_fraction=z["shared_fraction"],
                                     volume_ratio=z["volume_ratio"],native_mass=z["native_mass"],comparison_mass=z["comparison_mass"]))
    for name,plan in plans.items():
        ix=np.searchsorted(ids,plan["ids"]);N=plan["mask"].sum()
        np.testing.assert_allclose(bm[name].sum(),N)
        for j,row in enumerate(plan["draws"]):
            ma=am[ix,0]@row;mb=bm[name][ix]@row
            if min(ma,mb)<=0:continue
            fa=aa[:,ix,0]@row/ma;fb=bd[name][:,ix]@row/mb
            z=full.geom_stats(fa,fb,p)
            if min(z["native_volume_ess"],z["comparison_volume_ess"])<100:continue
            out["bootstrap"].append(dict(species=sp,scope=name,space=space,draw=j+1,shared_fraction=z["shared_fraction"]))
    if space=="trait3":
        calibrate(sp,a,b,sn,si,lab,q,p,aa,am,ids,A,C,ds,ms,parts,out,rng)
    print(sp,space,"regional geometry complete",flush=True)

def calibrate(sp,a,b,sn,si,lab,q,p,aa,am,ids,A,C,ds,ms,parts,out,rng):
    ga=raw.block(sn);v=b[lab==1]
    keep=[j for j,ix in enumerate(parts) if (lab[ix]==1).all()]
    novel=assemble(ds,ms,keep)[:,0]
    native_cut,_=full.cutoff(A[:,0],p)
    g=np.unique(ga)
    vd,_=full.kernel_blocks(v,a,np.ones((len(a),1)),ga,g)
    vf=vd.sum(1)[:,0]
    # Full reference membership is a diagnostic; cutoff estimated from new common proposal.
    out["calibration"].append(dict(species=sp,reference="full",reference_records=len(a),
        novel_records=len(v),novel_inside=int((vf>=native_cut).sum()),novel_share=float(np.mean(vf>=native_cut))))
    for j,k in enumerate(g):
        held=ga==k;train=~held
        i=np.searchsorted(ids,k)
        if train.sum()<20:continue
        ref=np.maximum(A[:,0]-aa[:,i,0],0)/(1-am[i,0])
        cut,mass=full.cutoff(ref,p)
        hold=density(a[train],a[held])
        nov=np.maximum(vf-vd[:,j,0],0)/train.mean()
        out["calibration"].append(dict(species=sp,reference="native_block_omitted",draw=j+1,
            reference_records=int(train.sum()),heldout_records=int(held.sum()),heldout_inside=int((hold>=cut).sum()),
            heldout_share=float(np.mean(hold>=cut)),novel_records=len(v),novel_inside=int((nov>=cut).sum()),
            novel_share=float(np.mean(nov>=cut)),reference_mass=mass))
    for j in range(4):
        sub=rng.choice(len(a),len(v),replace=False)
        f=density(a[sub],q)
        z=full.geom_stats(f,novel,p)
        out["equal_n"].append(dict(species=sp,draw=j+1,native_records=len(sub),novel_records=len(v),
                                    reference_blocks=len(np.unique(ga[sub])),**z))

def species(sp,f,env,ref_ids,out,i):
    cf=f.dropna(subset=list(r.AXES))
    sn0,si0=[cf.loc[cf.range_state==s] for s in r.RANGES]
    en=env[env._range=="native"];ei=env[env._range=="introduced"]
    rn,ri=[cf.loc[(cf.range_state==s)&cf.obs_id.isin(ref_ids)] for s in r.RANGES]
    tr,edges,oldnat,oldinv=n._pca_env_2d(en,ei,rn,ri,return_grid=True)
    np.testing.assert_allclose(1-abs(oldnat-oldinv).sum()/2,full.OLD_D[sp],atol=1e-5)
    nat,inv=full.raw_pca(tr,edges,en,ei,sn0,si0)["records"]
    sn,si=[raw.eligible(f.loc[f.range_state==s]) for s in r.RANGES]
    assert (len(sn),len(si))==full.COUNTS[sp]
    lab=full.labels(si,tr,edges,nat,inv,"core95")
    assert tuple((lab==k).sum() for k in (0,1,-1))==COUNTS[sp]
    ca,cb=full.zscale(sn[list(r.AXES)].to_numpy(float),si[list(r.AXES)].to_numpy(float))
    pa,pb,expl=pca3(ca,cb)
    ta,tb=full.zscale(sn[raw.cols()].to_numpy(float),si[raw.cols()].to_numpy(float))
    out["cohort"].append(dict(species=sp,native_records=len(sn),introduced_records=len(si),
        analogous=int((lab==0).sum()),novel=int((lab==1).sum()),outside=int((lab==-1).sum()),
        climate3_explained_variance=expl))
    groups=group_masks(si,lab);parts=strata(si,lab);w1=weights(sn);w2=weights(si)
    ga,gb=raw.block(sn),raw.block(si);plans={}
    for name,mask in (("pooled",lab==1),("south",(lab==1)&(si.latitude.to_numpy()<0))):
        nb=len(np.unique(ga));ni=len(np.unique(gb[mask]))
        if min(nb,ni)<8:
            out["bootstrap_support"].append(dict(species=sp,scope=name,native_blocks=nb,comparison_blocks=ni,
                                                 planned=B,status="insufficient_blocks"))
            continue
        ids=np.union1d(ga,gb[mask])
        rng=np.random.default_rng(SEED+100*i+47+int(name=="south"))
        draws=rng.multinomial(len(ids),np.ones(len(ids))/len(ids),size=B)
        plans[name]=dict(mask=mask,ids=ids,draws=draws)
        out["bootstrap_support"].append(dict(species=sp,scope=name,native_blocks=nb,comparison_blocks=ni,
                                             planned=B,status="attempted"))
    for j,(space,a,b) in enumerate(zip(SPACES,(ca,pa,ta),(cb,pb,tb))):
        geometry(sp,space,a,b,sn,si,lab,parts,groups,w1,w2,plans,out,SEED+100*i+j)

def comparisons(out):
    d=pd.DataFrame(out["geometry"]);keys=["species","group_type","group","climate_class","weight"]
    for k,g in d.groupby(keys,sort=False):
        assert len(g)==3
        row=dict(zip(keys,k))
        z=g.set_index("space")
        row.update(records=int(z.comparison_records.iloc[0]),blocks=int(z.comparison_blocks.iloc[0]))
        for s in SPACES:row[s+"_status"]=z.loc[s,"status"]
        if set(z.status).issubset({"descriptive","sparse_spatial"}):
            for s in SPACES:row[s+"_share"]=z.loc[s,"shared_fraction"]
            row["trait_minus_climate5"]=row["trait3_share"]-row["climate5_share"]
            row["trait_minus_climate3"]=row["trait3_share"]-row["climate3_share"]
        out["contrasts"].append(row)
    bb=pd.DataFrame(out["bootstrap"])
    for s in out["bootstrap_support"]:
        row=s.copy()
        if s["status"]=="attempted":
            g=bb[(bb.species==s["species"])&(bb.scope==s["scope"])]
            p=g.pivot(index="draw",columns="space",values="shared_fraction").dropna()
            row.update(valid=len(p))
            row["status"]="conditional_interval" if len(p)>=190 else "insufficient_valid_draws"
            if len(p)>=190:
                for k in SPACES:
                    row[k+"_lo"],row[k+"_hi"]=np.quantile(p[k],[.0125,.9875])
                for k in ("climate5","climate3"):
                    row["trait_minus_"+k+"_lo"],row["trait_minus_"+k+"_hi"]=np.quantile(p["trait3"]-p[k],[.0125,.9875])
        out["intervals"].append(row)

def self_test():
    rng=np.random.default_rng(17)
    a=rng.normal(size=(50,5));a=(a-a.mean(0))/a.std(0);b=a[:20]+.3
    x,y,e=pca3(a,b)
    np.testing.assert_allclose(x.std(0),1)
    assert .6<=e<=1 and y.shape==(20,3)
    ds=[np.array([[1.,2.],[3.,4.]]),np.array([[5.,6.],[7.,8.]])]
    ms=np.array([[2.,3.],[4.,1.]])
    np.testing.assert_allclose(assemble(ds,ms,[0,1]),(ds[0]*ms[0]+ds[1]*ms[1])/ms.sum(0))
    # Exercise the actual group integration with synthetic observations:
    # two introduced destinations, two climate classes, including one sparse group.
    # Same native cutoff must be independent of the comparison group.
    global M,S
    old_m,old_s=M,S
    M,S=1000,500
    try:
        sn=pd.DataFrame(dict(latitude=np.linspace(41,42,60),longitude=np.linspace(1,2,60),
            user_id=[str(i) for i in range(60)]))
        si=pd.DataFrame(dict(latitude=np.r_[np.full(40,-33.),np.full(40,-35.)],
            longitude=np.r_[np.linspace(145,146,40),np.linspace(-70,-69,40)],
            user_id=[str(i+60) for i in range(80)]))
        lab=np.tile(np.repeat([0,1],20),2)
        a=rng.normal(size=(60,3));b=rng.normal(size=(80,3))+.2
        out={k:[] for k in ("geometry","halves","bootstrap","calibration","equal_n")}
        geometry("synthetic","climate3",a,b,sn,si,lab,strata(si,lab),group_masks(si,lab),
                 np.ones((60,3)),np.ones((80,3)),{},out,17)
        d=pd.DataFrame(out["geometry"]);good=d[d.native_cutoff.notna()]
        assert len(d)==99 and len(good)>0
        assert good.groupby("weight").native_cutoff.nunique().eq(1).all()
        z=good[(good.group_type=="pooled")&(good.climate_class=="novel")]
        assert (z.comparison_records==40).all()
        assert np.allclose(good.union,good.native_volume+good.comparison_volume-good.intersection)
    finally:
        M,S=old_m,old_s
    full.self_test()
    print("regional mixture, actual synthetic integration, native cutoff invariance, and dimension-matched PCA checks passed")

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
    keys=("cohort","geometry","halves","bootstrap","bootstrap_support","calibration","equal_n","contrasts","intervals")
    out={k:[] for k in keys}
    for i,(sp,f) in enumerate(wild.groupby("taxon_name",sort=True)):
        env,_=n._background_species_audit(auth,land.dropna(subset=list(n.VARIABLES)),sp,land)
        species(sp,f.sort_values("obs_id",kind="stable"),env,ref_ids,out,i)
    comparisons(out)
    for k,rows in out.items():pd.DataFrame(rows).to_csv(OUT/(k+".csv"),index=False)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",aggregate_only=True,analysis_unit="original observation",
        h=full.H,q=full.Q,native_proposal=M,introduced_proposal=M,stratum_proposal=S,draws=B,
        modes=MODES,spaces=SPACES,new_p_values=0),indent=2)+"\n")
if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
