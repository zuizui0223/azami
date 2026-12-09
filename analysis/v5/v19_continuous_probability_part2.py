"""V19 R3/R4: continuous probability overlap and redistribution.
Use fixed S2 sources, native scaling and original raw five-axis core95 labels.
R4 geographically matched local support, equal strata. Continuous KDE density;
within-stratum product of marginals benchmark preserves mixture geography.
All exported rows are aggregate; no inference about genetic selection.
"""
from pathlib import Path
import json,sys
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from analysis.v5 import v143_part2_raw_full_sequence as F
from analysis.v5 import v143_part2_raw_observations as R
from analysis.v5 import v143_part2_raw_full_redistribution as D
from analysis.v5 import v143_part2_raw_regional_same_cohort as C
from analysis.v5 import part2_probability_pilot as P
from analysis.v5 import phenotype_continuous_enrichment as N
from analysis.v5 import part2_matched_continuous as A

OUT=A.ROOT/"v19_continuous_probability_part2"
H=F.H
SEED=20261209
M=8192
L=4096
BOOT=199
LOCAL_BOOT=399
NAMES=tuple(R.TRAITS)
PAIRS=((0,1),(0,2),(1,2))
MODES=("equal_stratum","equal_stratum_observer")

def proposal(x,w,n,rng):
    w=np.asarray(w,float);w=w/w.sum()
    return x[rng.choice(len(x),n,p=w)]+rng.normal(0,H,(n,x.shape[1]))

def normalize(f,ref):
    mass=np.mean(f/ref,axis=0)
    if not np.all(np.isfinite(mass)&(mass>0)):raise ValueError("zero integration mass")
    return f/mass,mass

def density_stats(a,b,p,hdr=None):
    """Numerical mass normalization, then exact algebra on proposal measure.
    Directional volume share is not density overlap or HDR probability mass.
    """
    a,ma=normalize(a,p);b,mb=normalize(b,p)
    gain=np.maximum(b-a,0)
    total=np.mean(gain/p)
    overlap=np.mean(np.minimum(a,b)/p)
    np.testing.assert_allclose(total+overlap,1.,atol=1e-10)
    out=dict(overlap=overlap,total_positive_gain=total,
             native_integration_mass=ma,comparison_integration_mass=mb)
    if hdr is not None:
        inside=hdr
        out.update(comparison_mass_in_native_HDR=np.mean(b*inside/p),
                   native_mass_in_native_HDR=np.mean(a*inside/p),
                   gain_inside_native_HDR=np.mean(gain*inside/p),
                   native_HDR_gain_fraction=np.mean(gain*inside/p)/total if total>1e-10 else np.nan)
    return out

def mass_rows(rows,meta,pt,draws,ok,level=.95):
    for k,v in pt.items():
        d=np.array([q.get(k,np.nan) for q in draws],float)
        d=d[np.isfinite(d)]
        valid=ok and len(d)>=.90*len(draws) and len(d)>0 and np.isfinite(v)
        lo,hi=np.quantile(d,[(1-level)/2,(1+level)/2]) if valid else (np.nan,np.nan)
        rows.append(dict(**meta,metric=k,estimate=float(v),lo=float(lo),hi=float(hi),
                         bootstrap_valid=len(d),interval_level=level if valid else np.nan))

def r3_density(sp,space,a,b,fa,fb,seed,out):
    rng=np.random.default_rng(seed)
    q=np.vstack([proposal(a,np.ones(len(a)),M,rng),proposal(b,np.ones(len(b)),M,rng)])
    ga,gb=R.block(fa),R.block(fb);ids=np.union1d(ga,gb)
    aa,am=F.kernel_blocks(q,a,np.ones((len(a),1)),ga,ids)
    bb,bm=F.kernel_blocks(q,b,np.ones((len(b),1)),gb,ids)
    aa,bb,am,bm=aa[:,:,0],bb[:,:,0],am[:,0],bm[:,0]
    av,bv=aa.sum(1),bb.sum(1);p=(av+bv)/2
    assert np.all(p>0)
    def metrics(x,y,ref):
        ca,_=F.cutoff(x,ref)
        g=F.geom_stats(x,y,ref)
        rr=density_stats(x,y,ref,x>=ca)
        rr.update(HDR_volume_shared_fraction=g["shared_fraction"],HDR_volume_ratio=g["volume_ratio"],
                  HDR_volume_ess_min=min(g["native_volume_ess"],g["comparison_volume_ess"]))
        return rr,ca
    point,cut=metrics(av,bv,p)
    W=np.vstack([np.ones(len(ids),int),np.random.default_rng(seed+100).multinomial(len(ids),np.full(len(ids),1/len(ids)),size=BOOT)])
    vals=[]
    for w in W[1:]:
        ma,mb=w@am,w@bm
        if min(ma,mb)<=0:
            vals.append({});continue
        rr,_=metrics(aa@w/ma,bb@w/mb,p)
        if rr["HDR_volume_ess_min"]<100:
            # Retain overlap and mass, but withhold unstable geometry.
            rr["HDR_volume_shared_fraction"]=np.nan;rr["HDR_volume_ratio"]=np.nan
        vals.append(rr)
    ok=min(len(np.unique(ga)),len(np.unique(gb)))>=8
    meta=dict(species=sp,section="R3_native_novel",space=space,weight="records",
              native_records=len(a),comparison_records=len(b),native_blocks=len(np.unique(ga)),
              comparison_blocks=len(np.unique(gb)))
    mass_rows(out["probability"],meta,point,vals,ok,.975)
    for half in range(2):
        ix=np.r_[np.arange(half*M//2,(half+1)*M//2),np.arange(M+half*M//2,M+(half+1)*M//2)]
        rr,_=metrics(av[ix],bv[ix],p[ix])
        out["mc_halves"].append(dict(**meta,half=half+1,**rr))
    print("R3",sp,space,"overlap",point["overlap"],"HDR share",point["HDR_volume_shared_fraction"],flush=True)
    return cut,point,vals

def local_design(si,lab):
    g=np.array([f"{a}:{b}" for a,b in zip(R.region(si),R.block(si))])
    keep=D.both_classes(g,lab,R.local_support(si,lab)&(lab>=0))
    f=si.loc[keep].reset_index(drop=True)
    ll=lab[keep];group=g[keep]
    return f,ll,group,keep

def local_parts(f,z,ll,g):
    """Each stratum has exactly the same mass in both climate groups.
    Observer sensitivity: equal observer within stratum/class, not independent observers.
    """
    groups=np.unique(g);parts=[[],[]]
    for h in groups:
        for k in (0,1):
            ix=np.flatnonzero((g==h)&(ll==k))
            assert len(ix)
            _,iv,cnt=np.unique(f.user_id.to_numpy()[ix],return_inverse=True,return_counts=True)
            w=np.column_stack([np.ones(len(ix)),1/cnt[iv]])
            w/=w.sum(0)
            blocks=np.unique(R.block(f.iloc[ix]));assert len(blocks)==1
            parts[k].append(dict(x=z[ix],w=w,block=int(blocks[0]),n=len(ix)))
    return parts

def draw_local(parts,n,rng,ind=False):
    """Sample the equal-stratum KDE or the within-stratum product of its margins."""
    strata=rng.integers(len(parts),size=n)
    q=np.empty((n,3))
    for k,s in enumerate(parts):
        ix=np.flatnonzero(strata==k)
        if not len(ix):continue
        x,w=s["x"],s["w"][:,0]
        if ind:
            for j in range(3):q[ix,j]=x[rng.choice(len(x),len(ix),p=w),j]
        else:q[ix]=x[rng.choice(len(x),len(ix),p=w)]
    return q+rng.normal(0,H,q.shape)

def local_dens(q,parts,ids):
    """Exact Gaussian mixture and product of Gaussian marginal KDEs per stratum.
    Same geographic mixing weights for joint and independent. Not a pooled
    independence null: geographic mixture can induce pooled association.
    """
    den=np.zeros((len(q),len(ids),len(MODES),2))
    mass=np.zeros(len(ids))
    const=1/(H*np.sqrt(2*np.pi))
    for s in parts:
        j=int(np.searchsorted(ids,s["block"]));mass[j]+=1/len(parts)
        x,w=s["x"],s["w"]
        for k in range(0,len(q),max(32,min(512,2000000//len(x)))):
            step=max(32,min(512,2000000//len(x)))
            sl=slice(k,k+step)
            v=cdist(q[sl],x,"sqeuclidean");v*=(-.5/H**2);np.exp(v,out=v)
            joint=const**3*(v@w)
            marg=np.ones_like(joint)
            for h in range(3):
                z=(q[sl,h,None]-x[None,:,h])**2
                z*=(-.5/H**2);np.exp(z,out=z)
                marg*=const*(z@w)
            den[sl,j,:,0]+=joint/len(parts)
            den[sl,j,:,1]+=marg/len(parts)
    np.testing.assert_allclose(mass.sum(),1)
    return den,mass

def local_metrics(a,b,ai,bi,p,hdr):
    # Normalize the four densities independently in the quadrature measure.
    a,ma=normalize(a,p);b,mb=normalize(b,p)
    ai,mi=normalize(ai,p);bi,mj=normalize(bi,p)
    # The signed decomposition is exact, but its absolute components are not additive.
    total=b-a;marg=bi-ai;assoc=(b-bi)-(a-ai)
    np.testing.assert_allclose(total,marg+assoc,atol=1e-12)
    gain=np.maximum(total,0);tg=np.mean(gain/p)
    return dict(overlap=np.mean(np.minimum(a,b)/p),
                independent_local_overlap=np.mean(np.minimum(ai,bi)/p),
                total_positive_gain=tg,
                marginal_only_TV=.5*np.mean(np.abs(marg)/p),
                association_component_half_L1=.5*np.mean(np.abs(assoc)/p),
                joint_minus_independent_TV=tg-.5*np.mean(np.abs(marg)/p),
                native_HDR_gain_fraction=np.mean(gain*hdr/p)/tg if tg>1e-10 else np.nan,
                analogous_mass_in_native_HDR=np.mean(a*hdr/p),
                novel_mass_in_native_HDR=np.mean(b*hdr/p),
                native_HDR_mass_delta=np.mean(total*hdr/p),
                integration_mass_min=min(ma,mb,mi,mj),integration_mass_max=max(ma,mb,mi,mj))

def moment_stats(parts,q20,q80,mode):
    rows=[]
    for s in parts:
        x=s["x"];w=s["w"][:,mode];m=w@x
        v=x-m;c=v.T@(v*w[:,None]);sd=np.sqrt(np.diag(c))
        cor=np.array([c[i,j]/(sd[i]*sd[j]) if min(sd[i],sd[j])>1e-9 else np.nan for i,j in PAIRS])
        rows.append(dict(mu=m,sd=sd,corr=cor,low=w@(x<q20),high=w@(x>=q80),
                         block=s["block"],n=s["n"],ess=1/(w@w)))
    return rows

def local_moments(sp,parts,q20,q80,W,ids,out):
    for mode,name in enumerate(MODES):
        a,b=[moment_stats(p,q20,q80,mode) for p in parts]
        block=np.array([s["block"] for s in a]);assert np.array_equal(block,[s["block"] for s in b])
        ww=W[:,np.searchsorted(ids,block)]
        for k,trait in (("mu",NAMES),("sd",NAMES),("low",NAMES),("high",NAMES),
                        ("corr",tuple(NAMES[i]+"__"+NAMES[j] for i,j in PAIRS))):
            va=np.stack([s[k] for s in a]);vb=np.stack([s[k] for s in b])
            for h,t in enumerate(trait):
                ok=np.isfinite(va[:,h])&np.isfinite(vb[:,h])
                if k=="corr":
                    ok &= (np.array([s["ess"] for s in a])>=4)&(np.array([s["ess"] for s in b])>=4)
                if not ok.any():continue
                weights=ww[:,ok];den=weights.sum(1)
                delta=np.divide(weights@(vb[ok,h]-va[ok,h]),den,out=np.full(len(W),np.nan),where=den>0)
                good=np.isfinite(delta[1:])
                nblocks=len(np.unique(block[ok]))
                lo,hi=np.quantile(delta[1:][good],[.025,.975]) if nblocks>=8 and good.sum()>=.9*LOCAL_BOOT else (np.nan,np.nan)
                out["local_moments"].append(dict(species=sp,weight=name,metric=k,trait=t,
                    analogous=float(va[ok,h].mean()),novel=float(vb[ok,h].mean()),estimate=float(delta[0]),
                    lo=lo,hi=hi,strata=int(ok.sum()),blocks=nblocks,bootstrap_valid=int(good.sum())))

def r4_density(sp,sn,si,lab,ta,tb,native_cut,seed,out):
    f,ll,g,keep=local_design(si,lab);z=tb[keep]
    a,b=ll==0,ll==1
    nstr=len(np.unique(g))
    coverage=dict(species=sp,section="R4_local",analogous_records=int(a.sum()),novel_records=int(b.sum()),
                  strata=nstr,blocks=len(np.unique(R.block(f))))
    if min(a.sum(),b.sum())<20 or len(f)<60:
        out["coverage"].append(dict(**coverage,status="insufficient"));return
    parts=local_parts(f,z,ll,g)
    coverage.update(status="estimated",min_analogous_per_stratum=min(s["n"] for s in parts[0]),
                    min_novel_per_stratum=min(s["n"] for s in parts[1]))
    out["coverage"].append(coverage)
    rng=np.random.default_rng(seed)
    q=np.vstack([draw_local(p,L,rng,ind) for p in parts for ind in (False,True)])
    ids=np.unique(R.block(f))
    aa,am=local_dens(q,parts[0],ids);bb,bm=local_dens(q,parts[1],ids)
    np.testing.assert_allclose(am,bm)
    A,B=aa.sum(1),bb.sum(1)
    p=(A[:,0,0]+A[:,0,1]+B[:,0,0]+B[:,0,1])/4
    assert np.all(p>0)
    native_density=F.native_density(ta,q)
    hdr=native_density>=native_cut # fixed whole-native HDR, not redefined per local class
    W=np.vstack([np.ones(len(ids),int),np.random.default_rng(seed+200).multinomial(len(ids),np.full(len(ids),1/len(ids)),size=LOCAL_BOOT)])
    for mode,name in enumerate(MODES):
        point=local_metrics(A[:,mode,0],B[:,mode,0],A[:,mode,1],B[:,mode,1],p,hdr)
        draws=[]
        for w in W[1:]:
            mass=w@am
            if mass<=0:
                draws.append({});continue
            rr=local_metrics(aa[:,:,mode,0]@w/mass,bb[:,:,mode,0]@w/mass,
                             aa[:,:,mode,1]@w/mass,bb[:,:,mode,1]@w/mass,p,hdr)
            draws.append(rr)
        meta=dict(species=sp,section="R4_local",space="trait3",weight=name,
                  native_records=int(a.sum()),comparison_records=int(b.sum()),
                  native_blocks=len(ids),comparison_blocks=len(ids))
        mass_rows(out["probability"],meta,point,draws,len(ids)>=8)
        for h in (0,1):
            # Balanced halves from all four proposal distributions.
            ix=np.concatenate([np.arange(k*L+h*L//2,k*L+(h+1)*L//2) for k in range(4)])
            rr=local_metrics(A[ix,mode,0],B[ix,mode,0],A[ix,mode,1],B[ix,mode,1],p[ix],hdr[ix])
            out["mc_halves"].append(dict(**meta,half=h+1,**rr))
        print("R4",sp,name,"TV",point["total_positive_gain"],"marginal TV",point["marginal_only_TV"],
              "association half L1",point["association_component_half_L1"],flush=True)
    q20,q80=np.quantile(ta,[.2,.8],axis=0)
    local_moments(sp,parts,q20,q80,W,ids,out)

def species(sp,f,env,ref_ids,out,index):
    cf=f.dropna(subset=list(A.AXES))
    sn0,si0=[cf.loc[cf.range_state==k] for k in A.RANGES]
    en=env[env._range=="native"];ei=env[env._range=="introduced"]
    rn,ri=[cf.loc[(cf.range_state==k)&cf.obs_id.isin(ref_ids)] for k in A.RANGES]
    tr,edges,on,oi=N._pca_env_2d(en,ei,rn,ri,return_grid=True)
    old=1-abs(on-oi).sum()/2
    np.testing.assert_allclose(old,F.OLD_D[sp],atol=1e-5)
    nat,inv=F.raw_pca(tr,edges,en,ei,sn0,si0)["records"]
    sn,si=[R.eligible(f.loc[f.range_state==k]) for k in A.RANGES]
    assert (len(sn),len(si))==F.COUNTS[sp]
    lab=F.labels(si,tr,edges,nat,inv,"core95")
    assert tuple(int((lab==k).sum()) for k in (0,1,-1))==P.EXPECTED[sp]
    ta,tb=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float))
    ca,cb=F.zscale(sn[list(A.AXES)].to_numpy(float),si[list(A.AXES)].to_numpy(float))
    ca,cb,expl=C.pca3(ca,cb)
    out["coverage"].append(dict(species=sp,section="R3_native_novel",native_records=len(sn),
        introduced_records=len(si),analogous_records=int((lab==0).sum()),novel_records=int((lab==1).sum()),
        outside_records=int((lab==-1).sum()),native_PC3_explained_variance=expl,
        old_schoener_D=old,raw_schoener_D=float(1-abs(nat-inv).sum()/2),status="estimated"))
    use=lab==1
    seed=SEED+1000*index
    cut,tp,td=r3_density(sp,"trait3",ta,tb[use],sn,si.loc[use],seed,out)
    _,cp,cd=r3_density(sp,"climate3",ca,cb[use],sn,si.loc[use],seed,out)
    # Common support, 3 dimensions and native scaling; PCs capture only part of climate.
    mass_rows(out["contrast"],dict(species=sp,section="R3",space="trait3_minus_climate3",
        weight="records"),{"overlap_difference":tp["overlap"]-cp["overlap"]},
        [{"overlap_difference":t.get("overlap",np.nan)-c.get("overlap",np.nan)} for t,c in zip(td,cd)],
        min(len(np.unique(R.block(sn))),len(np.unique(R.block(si.loc[use]))))>=8,.975)
    native_supported=F.native_density(ta,tb[use])>=cut
    out["membership"].append(dict(species=sp,novel_records=int(use.sum()),
        native_HDR_member_records=int(native_supported.sum()),fraction=float(native_supported.mean())))
    r4_density(sp,sn,si,lab,ta,tb,cut,seed+500,out)
    print("species complete",sp,flush=True)

def self_test():
    rng=np.random.default_rng(13)
    x=rng.normal(size=(20,3));w=np.ones((20,2))/20
    parts=[dict(x=x,w=w,block=0,n=20)]
    q=np.vstack([draw_local(parts,1200,rng,False),draw_local(parts,1200,rng,True)])
    den,m=local_dens(q,parts,np.array([0]))
    p=den[:,0,0,:].mean(1)
    np.testing.assert_allclose(den[:,0,0,0],F.native_density(x,q),rtol=1e-10)
    rr=local_metrics(den[:,0,0,0],den[:,0,0,0],den[:,0,0,1],den[:,0,0,1],p,np.ones(len(p),bool))
    np.testing.assert_allclose([rr["overlap"],rr["total_positive_gain"],rr["association_component_half_L1"]],[1,0,0],atol=1e-12)
    aa=np.array([.8,.2]);bb=np.array([.2,.8]);pp=np.array([.5,.5])
    d=density_stats(aa,bb,pp,np.array([True,False]))
    np.testing.assert_allclose([d["overlap"],d["total_positive_gain"],d["native_HDR_gain_fraction"]],[.4,.6,0])
    print("PASS continuous density, local marginal product, normalization, redistribution identities",flush=True)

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
    out={k:[] for k in ("probability","contrast","coverage","membership","local_moments","mc_halves")}
    for i,(sp,f) in enumerate(wild.groupby("taxon_name",sort=True)):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        species(sp,f.sort_values("obs_id",kind="stable"),env,ref_ids,out,i)
    for name,rows in out.items():
        df=pd.DataFrame(rows)
        assert not set(df)&{"obs_id","user_id","latitude","longitude","accepted_key"}
        df.to_csv(OUT/(name+".csv"),index=False)
        if name!="mc_halves":print(name+"\n"+df.to_string(index=False),flush=True)
    receipt=dict(status="COMPLETE",source="same authenticated original S2 and historical five-axis climate replay",
        eligible_counts=F.COUNTS,definition="raw five-axis PCA-env core95",
        H=H,trait_reference="species-specific native z-scale",R3_MC_per_group=M,R4_MC_per_proposal=L,
        R3_block_boot=BOOT,R4_block_boot=LOCAL_BOOT,intervals="conditional on fixed climate labels and numerical proposals; R4 native HDR fixed",
        local_support="historical same destination, 100 km opposite class, shared destination/block strata",
        local_weights=list(MODES),marginal_null="within-stratum product KDE, then equal-stratum mixture",
        no_new_p_values=True,no_genetic_causal_claim=True,aggregate_only=True)
    (OUT/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
