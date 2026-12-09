"""V18 R4: local within-ecoregion multivariate redistribution.
All locally supported observations, no geographic-cell aggregation.
Conditional region sign-symmetry test of coherent joint density differences.
"""
import argparse,json,subprocess
from pathlib import Path
from itertools import product
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter
from scipy.sparse import csr_matrix,vstack
from statsmodels.stats.multitest import multipletests
from v18_part2_ecoregion_support import (
    SOURCE,EXPECTED,assign_points,load_ecos,raw,F,n,r,local_support,
    selftest as support_selftest
)
from v18_part2_ecoregion_bridge import VECTOR_SHA,hdr as region_hdr

H=.5;Q=.95;STEPS=(.25,.5);B=399;N_PERM=1999;SEED=20261209
EXPECTED_LOCAL={"Cirsium arvense":(45,6231,4582),"Cirsium vulgare":(65,6693,5421)}
class Grid:
    def __init__(self,z,step):
        assert z.ndim==2 and z.shape[1]==3 and np.isfinite(z).all()
        self.step=step;self.sigma=H/step
        u=z/step;b=np.floor(u).astype(np.int64);f=u-b
        pad=int(np.ceil(4*self.sigma))+1
        lo=b.min(0)-pad;hi=b.max(0)+pad+2
        self.lo=lo;self.shape=tuple(hi-lo);self.size=int(np.prod(self.shape,dtype=np.int64))
        assert self.size<=30000000
        ix=[];w=[]
        for off in product((0,1),repeat=3):
            o=np.array(off);idx=b+o-lo
            ix.append(np.ravel_multi_index(idx.T,self.shape))
            w.append(np.prod(np.where(o,f,1-f),axis=1))
        self.ix=np.stack(ix);self.w=np.stack(w)
        np.testing.assert_allclose(self.w.sum(0),1.,atol=1e-12)
    def density(self,weights,normalize=True):
        total=float(np.sum(weights))
        assert total>0 and np.isfinite(weights).all() and (weights>=0).all()
        v=np.bincount(self.ix.ravel(),weights=(self.w*weights[None,:]).ravel(),minlength=self.size)
        a=gaussian_filter(v.reshape(self.shape),self.sigma,mode="constant",truncate=4.).ravel()
        np.testing.assert_allclose(a.sum(),total,rtol=1e-10,atol=1e-10)
        return a/total if normalize else a

def hdr(p):
    v=np.sort(p)[::-1]
    th=v[min(np.searchsorted(np.cumsum(v),Q),len(v)-1)]
    assert th>0
    m=p>=th
    assert p[m].sum()>=Q-1e-10
    return m

def metrics(a,b,step):
    ma,mb=hdr(a),hdr(b);both=ma&mb;union=ma|mb
    va=ma.sum();vb=mb.sum();i=both.sum()
    pa=float(a[both].sum());pb=float(b[both].sum())
    d=.5*abs(a-b);tv=float(d.sum());over=float(np.minimum(a,b).sum())
    inner=float(d[both].sum());outer=float(d[ma^mb].sum());tail=float(d[~union].sum())
    np.testing.assert_allclose(tv+over,1,atol=1e-9)
    np.testing.assert_allclose(inner+outer+tail,tv,atol=1e-9)
    return dict(jaccard=float(i/union.sum()),comparison_shared=float(i/vb),
        reference_shared=float(i/va),volume_ratio=float(vb/va),reference_volume=float(va*step**3),
        comparison_volume=float(vb*step**3),density_overlap=over,total_variation=tv,
        reference_mass_in_shared=pa,comparison_mass_in_shared=pb,tv_shared_hdr=inner,
        tv_exclusive_hdr=outer,tv_outside_both=tail,
        shared_fraction_of_tv=inner/tv if tv>1e-12 else np.nan,
        conditional_density_overlap_shared=float(np.minimum(a[both]/pa,b[both]/pb).sum()) if min(pa,pb)>0 else np.nan)


def sparse_row(p,local,whole):
    ix=np.flatnonzero(p>0);coords=np.asarray(np.unravel_index(ix,local.shape)).T
    coords=coords+local.lo-whole.lo
    j=np.ravel_multi_index(coords.T,whole.shape)
    return csr_matrix((p[ix],(np.zeros(len(j),int),j)),shape=(1,whole.size))

def observer_weights(g):
    m=g.user_id.map(g.user_id.value_counts()).to_numpy(float)
    return 1/m

def tail_profile(z,w,q20,q80):
    w=w/w.sum()
    return np.r_[w@z,w@(z<q20),w@(z>=q80)]

def matrices(z,f,lab,step,mode,q20,q80):
    # Common feature-space origin, local supports to limit memory.
    whole=Grid(z,step)
    AA=[];BB=[];profiles=[];volumes=[]
    regions=sorted(f.eco.unique())
    for g in regions:
        mask=f.eco.eq(g).to_numpy();v=z[mask];fr=f.loc[mask].reset_index(drop=True);cl=lab[mask]
        assert set(cl)=={0,1}
        local=Grid(v,step)
        pp=[];pr=[]
        for arm in (0,1):
            keep=cl==arm
            w=np.ones(len(v))
            if mode=="equal_observer_within_region_arm":
                w[keep]=observer_weights(fr.loc[keep])
            w=w*keep
            p=local.density(w)
            pp.append(p);pr.append(tail_profile(v[keep],w[keep],q20,q80))
        AA.append(sparse_row(pp[0],local,whole));BB.append(sparse_row(pp[1],local,whole))
        profiles.append(np.stack(pr))
        volumes.append(metrics(pp[0],pp[1],step))
    A=vstack(AA,format="csr");B0=vstack(BB,format="csr")
    active=np.union1d(A.indices,B0.indices);A=A[:,active];B0=B0[:,active]
    np.testing.assert_allclose(np.asarray(A.sum(1)).ravel(),1,atol=1e-9)
    np.testing.assert_allclose(np.asarray(B0.sum(1)).ravel(),1,atol=1e-9)
    return A,B0,active,whole,np.stack(profiles),pd.DataFrame(volumes)

def native_membership(zn,active,whole,step):
    h=region_hdr(zn,step)
    coord=np.asarray(np.unravel_index(active,whole.shape)).T+whole.lo-h["lo"]
    inside=((coord>=0)&(coord<np.array(h["mask"].shape))).all(1)
    out=np.zeros(len(active),bool)
    out[inside]=h["mask"][tuple(coord[inside].T)]
    return out

def pooled(A,B0,w):
    w=np.asarray(w,float);w=w/w.sum()
    return np.asarray(w@A).ravel(),np.asarray(w@B0).ravel()

def decompose(a,b,step,inside):
    x=metrics(a,b,step);tv=x["total_variation"]
    inn=.5*abs(a[inside]-b[inside]).sum()
    x.update(tv_inside_native_hdr=float(inn),tv_outside_native_hdr=float(tv-inn),
             fraction_tv_inside_native_hdr=float(inn/tv) if tv>1e-12 else np.nan,
             reference_mass_in_native_hdr=float(a[inside].sum()),
             comparison_mass_in_native_hdr=float(b[inside].sum()))
    return x

def sign_null(D,seed):
    # Swap each region's entire two density functions, not individual records.
    # Under a conditional sign-symmetry null, tests coherent, pooled change.
    R,P=D.shape;rng=np.random.default_rng(seed)
    signs=np.vstack([np.ones(R),rng.choice([-1.,1.],size=(N_PERM,R))])
    v=np.zeros(len(signs))
    for j in range(0,P,4096):
        d=D[:,j:j+4096].toarray()
        v+=.5*np.abs(signs@d).sum(1)/R
    return dict(observed_tv=float(v[0]),null_median=float(np.median(v[1:])),
                null_q95=float(np.quantile(v[1:],.95)),p=float(np.mean(v>=v[0]-1e-12)),
                permutations=len(v),regions=R)

def test_row(meta,perm):
    # Region count is present in both records; verify rather than overwrite.
    assert meta['regions']==perm['regions']
    assert set(meta).intersection(perm)=={'regions'}
    return {**meta,**perm}

def selftest():
    support_selftest()
    z=np.array([[0.,0.,0.],[1.,0.,0.],[0.,0.,0.],[1.,0.,0.]])
    g=Grid(z,.25)
    a=g.density(np.array([1.,0.,1.,0.]));b=g.density(np.array([0.,1.,0.,1.]))
    x=decompose(a,a,.25,np.ones(len(a),bool))
    np.testing.assert_allclose([x["jaccard"],x["density_overlap"],x["total_variation"]],[1,1,0],atol=1e-10)
    A=vstack([csr_matrix(a),csr_matrix(b)]);B0=vstack([csr_matrix(b),csr_matrix(a)])
    perm=sign_null(B0-A,SEED)
    assert perm["observed_tv"]<1e-10
    row=test_row(dict(species="synthetic",regions=2),perm)
    assert row["regions"]==2 and row["permutations"]==N_PERM+1 and row["p"]==1.0
    print("PASS density and regional cancellation contracts",flush=True)

def analyze(sp,sn,si,lab,index):
    near=local_support(si,lab)
    f=si.loc[near].reset_index(drop=True);ll=lab[near]
    R,n0,n1=EXPECTED_LOCAL[sp]
    assert (f.eco.nunique(),int((ll==0).sum()),int((ll==1).sum()))==(R,n0,n1)
    vn=sn[raw.cols()].to_numpy(float);v=f[raw.cols()].to_numpy(float)
    mu=vn.mean(0);sd=vn.std(0);assert (sd>0).all()
    zn=(vn-mu)/sd;z=(v-mu)/sd
    q20,q80=np.quantile(zn,[.2,.8],axis=0)
    out=[];ints=[];tests=[];tails=[];balance=[]
    counts=f.assign(_lab=ll).groupby(["eco","_lab"]).size().unstack(fill_value=0)
    assert (counts>0).all().all()
    for step in STEPS:
        for mode in ("equal_region_equal_record","equal_observer_within_region_arm"):
            # Fixed point-weight sensitivity only for the observer variant.
            if step==.5 and mode!="equal_region_equal_record":continue
            A,B0,active,whole,profile,vol=matrices(z,f,ll,step,mode,q20,q80)
            inside=native_membership(zn,active,whole,step)
            a,b=pooled(A,B0,np.ones(R));m=decompose(a,b,step,inside)
            average_tv=float(vol.total_variation.mean())
            assert m["total_variation"]<=average_tv+1e-9
            meta=dict(species=sp,step=step,weight=mode,regions=R,analogous_records=n0,novel_records=n1)
            out.append(dict(**meta,**m,mean_local_tv=average_tv,mean_local_jaccard=float(vol.jaccard.mean()),
                    mean_local_density_overlap=float(vol.density_overlap.mean()),
                    pooled_to_mean_local_tv=float(m["total_variation"]/average_tv) if average_tv>0 else np.nan,
                    feature_voxels=whole.size,active_voxels=len(active)))
            delta=profile[:,1]-profile[:,0]
            for k,trait in enumerate(raw.cols()):
                for j,metric in enumerate(("mean_z","below_native_q20","at_or_above_native_q80")):
                    t=j*3+k
                    tails.append(dict(**meta,trait=trait,metric=metric,
                        native_z_threshold20=float(q20[k]),native_z_threshold80=float(q80[k]),
                        native_raw_threshold20=float(q20[k]*sd[k]+mu[k]),native_raw_threshold80=float(q80[k]*sd[k]+mu[k]),
                        analogous=float(profile[:,0,t].mean()),novel=float(profile[:,1,t].mean()),
                        difference=float(delta[:,t].mean()),positive_regions=int((delta[:,t]>0).sum()),
                        negative_regions=int((delta[:,t]<0).sum())))
            if step==.25 and mode=="equal_region_equal_record":
                perm=sign_null(B0-A,SEED+index)
                np.testing.assert_allclose(perm["observed_tv"],m["total_variation"],atol=1e-9)
                tests.append(test_row(meta,perm))
                rng=np.random.default_rng(SEED+index)
                # Fixed ecoregion bootstrap; intervals describe sampling
                # variation of the finite-sample estimator, not a zero-TV test.
                draws=[]
                for _ in range(B):
                    w=rng.multinomial(R,np.repeat(1/R,R))
                    aa,bb=pooled(A,B0,w);mm=decompose(aa,bb,step,inside)
                    draws.append(dict(**mm,mean_local_tv=float(w@vol.total_variation/R),
                        mean_local_jaccard=float(w@vol.jaccard/R)))
                for key in ("jaccard","density_overlap","total_variation","mean_local_tv","mean_local_jaccard",
                            "fraction_tv_inside_native_hdr","tv_inside_native_hdr","tv_outside_native_hdr",
                            "reference_mass_in_native_hdr","comparison_mass_in_native_hdr",
                            "conditional_density_overlap_shared"):
                    arr=pd.DataFrame(draws)[key].dropna().to_numpy()
                    q=np.quantile(arr,[.0125,.025,.975,.9875]) if len(arr)>=.95*B else [np.nan]*4
                    ints.append(dict(**meta,metric=key,lo975=q[0],lo95=q[1],hi95=q[2],hi975=q[3],valid=len(arr)))
            print("PASS R4 local density",sp,step,mode,R,"active",len(active),flush=True)
    balance.append(dict(species=sp,regions=R,analogous_records=n0,novel_records=n1,
        analogous_observers=f.loc[ll==0,"user_id"].nunique(),novel_observers=f.loc[ll==1,"user_id"].nunique(),
        shared_observers=len(set(f.loc[ll==0,"user_id"])&set(f.loc[ll==1,"user_id"])),
        region_arm_min=int(counts.to_numpy().min()),regions_both_ge20=int((counts>=20).all(1).sum()),
        median_analogous_records=float(counts[0].median()),median_novel_records=float(counts[1].median())))
    return out,ints,tests,tails,balance

def main():
    ap=argparse.ArgumentParser();ap.add_argument("--vector",type=Path,required=True);ap.add_argument("--vector-sha",required=True);ap.add_argument("--out",type=Path,required=True)
    args=ap.parse_args()
    assert subprocess.check_output(["git","rev-parse","HEAD"],text=True).strip()==SOURCE
    selftest()
    assert args.vector_sha==VECTOR_SHA
    geoms,code,keys,va=load_ecos(args.vector,args.vector_sha)
    auth=r.authority_source((r.ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(r.ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    assert len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all()
    # Historical reference replay only, not phenotype subsampling or a new grid target.
    wild["_cell"]=r.angular_cells(wild.latitude,wild.longitude)
    ref_ids=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).obs_id
    assert len(ref_ids)==144178
    land=r.background_mesh(auth)
    wild,land,_=r.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=r.ROOT/"private/rasters")
    measured=r.load_three_axis(r.ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[c for c in measured if c!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    xy=wild[["longitude","latitude"]].to_numpy(float)
    assert np.isfinite(xy).all() and np.all(abs(xy[:,0])<=180) and np.all(abs(xy[:,1])<=90)
    wild["_eco_code"]=assign_points(xy,geoms,code)
    k=keys.set_index("_code")
    # Internal unique ecological category index is not exported.
    wild["eco"]=wild["_eco_code"].where(wild["_eco_code"]>=0)
    wild["biome"]=wild["_eco_code"].map(k.BIOME_NUM)
    wild["realm"]=wild["_eco_code"].map(k.REALM)
    print("PASS polygon assignment",json.dumps(va),flush=True)


    rows=[];intervals=[];tests=[];tails=[];balance=[]
    for i,(sp,f) in enumerate(wild.groupby("taxon_name",sort=True)):
        f=f.sort_values("obs_id",kind="stable")
        cf=f.dropna(subset=list(r.AXES))
        sn0,si0=[cf.loc[cf.range_state==v] for v in r.RANGES]
        rn,ri=[cf.loc[(cf.range_state==v)&cf.obs_id.isin(ref_ids)] for v in r.RANGES]
        env,_=n._background_species_audit(auth,land.dropna(subset=list(n.VARIABLES)),sp,land)
        en=env[env._range=="native"];ei=env[env._range=="introduced"]
        tr,edges,oldnat,oldinv=n._pca_env_2d(en,ei,rn,ri,return_grid=True)
        np.testing.assert_allclose(1-abs(oldnat-oldinv).sum()/2,F.OLD_D[sp],atol=1e-5)
        nat,inv=F.raw_pca(tr,edges,en,ei,sn0,si0)["records"]
        sn,si=[raw.eligible(f.loc[f.range_state==v]) for v in r.RANGES]
        lab=F.labels(si,tr,edges,nat,inv,"core95")
        assert (len(sn),len(si),int((lab==0).sum()),int((lab==1).sum()),int((lab==-1).sum()))==EXPECTED[sp]
        a,b,c,d,e=analyze(sp,sn,si,lab,i)
        rows.extend(a);intervals.extend(b);tests.extend(c);tails.extend(d);balance.extend(e)
    t=pd.DataFrame(tests);assert len(t)==2;t["holm2"]=multipletests(t.p,method="holm")[1]
    args.out.mkdir(parents=True,exist_ok=True)
    for name,df in (("r4_density",pd.DataFrame(rows)),("r4_intervals",pd.DataFrame(intervals)),
                    ("r4_sign_test",t),("r4_trait_profiles",pd.DataFrame(tails)),("r4_support",pd.DataFrame(balance))):
        df.to_csv(args.out/(name+".csv"),index=False)
        print(name.upper()+"_BEGIN\n"+df.to_csv(index=False,float_format="%.10g")+name.upper()+"_END",flush=True)
    receipt=dict(status="V18_R4_ECOREGION_LOCAL_COMPLETE",source=SOURCE,vector=va,
        original_cohorts_replayed=True,local_same_ecoregion_opposite_class_km=100,geographic_aggregation=False,
        all_locally_supported_records=True,primary_weight="equal_ecoregion_then_equal_record_per_arm",
        primary_joint_test="conditional_region_sign_symmetry_Holm2",permutations=N_PERM+1,
        feature_steps=STEPS,bandwidth=H,hdr_probability=Q,region_bootstrap=B,
        no_independent_introduction_or_causal_claim=True,no_raw_exports=True,R1_R2_R3_unchanged=True)
    (args.out/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print("RECEIPT",json.dumps(receipt),flush=True)
if __name__=="__main__":main()
