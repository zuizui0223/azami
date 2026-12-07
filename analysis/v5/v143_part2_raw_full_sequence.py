"""Full raw observation Part II: continuous Gaussian HDR geometry and membership.
All source observations retained; geographic blocks only for dependence/uncertainty.
Full Gaussian KDE importance integration, not a bitwise R hypervolume replay.
"""
from pathlib import Path
import sys,json
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from scipy.ndimage import gaussian_filter
from scipy.stats import rankdata
from statsmodels.stats.multitest import multipletests
from analysis.v5 import v143_part2_raw_observations as raw
from analysis.v5 import v143_part2_invasion_distance as base
from analysis.v5 import phenotype_continuous_enrichment as n
from analysis.v5 import part2_matched_continuous as r
from analysis.v5 import v143_part2_raw_full_redistribution as red

OUT=r.ROOT/"part2_raw_full_sequence"
H=.5
Q=.95
M=16000
B=199
SEED=20261208
MODES=("records","observer_balanced","local_density_balanced")
OLD_D={"Cirsium arvense":.47393796854546466,"Cirsium vulgare":.4424543915282124}
COUNTS={"Cirsium arvense":(45875,40577),"Cirsium vulgare":(30560,44077)}

def raw_pca(tr,edges,en,ei,sn,si):
    def hist(f,w):
        p=tr(f)
        return np.histogram2d(p[:,0],p[:,1],bins=edges,weights=w/w.sum())[0]
    def corrected(env,occ,w):
        a=gaussian_filter(hist(env,env._area_weight.to_numpy(float)),1.5,mode="constant")
        b=hist(occ,w)
        assert b.sum()>=.80
        b=gaussian_filter(b,1.5,mode="constant")
        floor=max(a.max()*.0001,1e-12)
        z=b/np.maximum(a,floor);z[a<floor]=0
        assert z.sum()>0
        return z/z.sum()
    wn,wi=raw.weights(sn),raw.weights(si)
    return {k:(corrected(en,sn,wn[k]),corrected(ei,si,wi[k])) for k in MODES}

def labels(f,tr,edges,nat,inv,definition):
    if definition=="core95":return raw.classify(f,tr,edges,nat)
    p=tr(f);uv=np.column_stack([np.searchsorted(e,p[:,j],side="right")-1 for j,e in enumerate(edges)])
    for j,e in enumerate(edges):uv[p[:,j]==e[-1],j]=len(e)-1-1
    ok=np.all((uv>=0)&(uv<np.array([len(e)-1 for e in edges])),axis=1)
    lab=np.full(len(f),-1,int)
    a,b=uv[ok].T
    valid=inv[a,b]>0
    lab[np.flatnonzero(ok)[valid]]=(inv[a[valid],b[valid]]>nat[a[valid],b[valid]]).astype(int)
    return lab

def zscale(a,b):
    mu=a.mean(0);sd=a.std(0)
    assert np.isfinite(a).all() and np.isfinite(b).all() and np.all(sd>0)
    return (a-mu)/sd,(b-mu)/sd

def kernel_blocks(q,x,w,g,ids):
    """Exact mixture kernel sums by dependence block, all weight modes.
    No approximation by geographic cell means. Collapse *only* in summation.
    """
    d=x.shape[1];const=(H*np.sqrt(2*np.pi))**(-d)
    w=np.asarray(w,float);w=w/w.sum(axis=0)
    assert w.ndim==2 and len(w)==len(x)
    den=np.zeros((len(q),len(ids),w.shape[1]))
    mass=np.zeros((len(ids),w.shape[1]))
    for i,k in enumerate(ids):
        ix=g==k
        if not ix.any():continue
        x0=x[ix];w0=w[ix];mass[i]=w0.sum(0)
        step=max(32,min(512,4000000//len(x0)))
        for j in range(0,len(q),step):
            sl=slice(j,j+step)
            v=cdist(q[sl],x0,metric="sqeuclidean")
            v*=(-.5/H**2);np.exp(v,out=v)
            den[sl,i]=const*(v@w0)
    np.testing.assert_allclose(mass.sum(0),1,atol=1e-10)
    return den,mass

def cutoff(f,p):
    assert (p>0).all() and np.isfinite(f).all() and (f>=0).all()
    ix=np.argsort(f,kind="stable")[::-1]
    w=f[ix]/p[ix];cum=np.cumsum(w)
    if cum[-1]<=0:raise ValueError("zero integrated KDE mass")
    j=min(np.searchsorted(cum,Q*cum[-1]),len(ix)-1)
    return f[ix[j]],float(cum[-1]/len(p))

def geom_stats(f,g,p):
    ca,ma=cutoff(f,p);cb,mb=cutoff(g,p)
    a=f>=ca;b=g>=cb
    w=1/p;va=np.mean(w*a);vb=np.mean(w*b);i=np.mean(w*(a&b));u=np.mean(w*(a|b))
    assert min(va,vb,u)>0 and np.isclose(u,va+vb-i,rtol=1e-10)
    def ess(k):
        v=w[k];return float(v.sum()**2/(v@v)) if len(v) else 0.
    return dict(native_volume=va,comparison_volume=vb,intersection=i,union=u,
        native_unique=va-i,comparison_unique=vb-i,volume_ratio=vb/va,
        shared_fraction=i/vb,novel_only_fraction=1-i/vb,jaccard=i/u,sorensen=2*i/(va+vb),
        native_cutoff=ca,comparison_cutoff=cb,native_mass=ma,comparison_mass=mb,
        native_volume_ess=ess(a),comparison_volume_ess=ess(b),intersection_ess=ess(a&b))

def matrix_weights(f):
    w=raw.weights(f)
    return np.column_stack([w[k] for k in MODES])

def geometry(sp,space,design,a,b,fa,fb,out,seed,bootstrap):
    meta=dict(species=sp,space=space,design=design,dimensions=a.shape[1],
              native_records=len(a),comparison_records=len(b),native_blocks=len(np.unique(raw.block(fa))),
              comparison_blocks=len(np.unique(raw.block(fb))))
    if min(len(a),len(b))<20:
        out["geometry"].append(dict(**meta,weight="records",status="insufficient_records"))
        return None
    rng=np.random.default_rng(seed)
    q=np.vstack([a[rng.integers(len(a),size=M)],b[rng.integers(len(b),size=M)]])
    q+=rng.normal(0,H,size=q.shape)
    ga,gb=raw.block(fa),raw.block(fb);ids=np.union1d(ga,gb)
    aa,am=kernel_blocks(q,a,matrix_weights(fa),ga,ids)
    bb,bm=kernel_blocks(q,b,matrix_weights(fb),gb,ids)
    A=aa.sum(1);C=bb.sum(1);p=(A[:,0]+C[:,0])/2
    assert (p>0).all()
    primary=None
    for j,k in enumerate(MODES):
        z=geom_stats(A[:,j],C[:,j],p)
        status="estimated" if min(z["native_volume_ess"],z["comparison_volume_ess"])>=100 else "low_mc_ess"
        out["geometry"].append(dict(**meta,weight=k,status=status,**z))
        if j==0:primary=z
    # Two balanced half-proposals, not two independent biological replicates.
    for j in (0,1):
        ix=np.r_[np.arange(j*M//2,(j+1)*M//2),np.arange(M+j*M//2,M+(j+1)*M//2)]
        z=geom_stats(A[ix,0],C[ix,0],p[ix])
        out["mc_halves"].append(dict(**meta,half=j+1,**z))
    if bootstrap:
        draws=rng.multinomial(len(ids),np.ones(len(ids))/len(ids),size=B)
        valid=[]
        for k,row in enumerate(draws):
            ma=am[:,0]@row;mb=bm[:,0]@row
            if min(ma,mb)<=0:continue
            av=aa[:,:,0]@row/ma;bv=bb[:,:,0]@row/mb
            z=geom_stats(av,bv,p)
            if min(z["native_volume_ess"],z["comparison_volume_ess"])<100:continue
            valid.append(z)
            out["bootstrap"].append(dict(**meta,draw=k+1,volume_ratio=z["volume_ratio"],
                shared_fraction=z["shared_fraction"],jaccard=z["jaccard"]))
        for endpoint in ("volume_ratio","shared_fraction","jaccard"):
            z=np.array([v[endpoint] for v in valid])
            rr=dict(**meta,endpoint=endpoint,estimate=primary[endpoint],planned=B,valid=len(z),
                status="estimated" if len(z)>=190 and min(primary["native_volume_ess"],primary["comparison_volume_ess"])>=100 else "limited_mc_or_block_support")
            if rr["status"]=="estimated":rr.update(lo=np.quantile(z,.0125),hi=np.quantile(z,.9875))
            out["intervals"].append(rr)
    print(sp,space,design,"geometry complete",flush=True)
    return primary

def native_density(x,q):
    ids=np.array([0]);den,_=kernel_blocks(q,x,np.ones((len(x),1)),np.zeros(len(x),int),ids)
    return den[:,0,0]

def membership(sp,si,lab,oldlab,cd,td,clim,trait,out):
    v=si[raw.cols()].to_numpy(float)
    gc=cd>=clim["native_cutoff"];gt=td>=trait["native_cutoff"]
    for (kind,label),mask in raw.masks(si).items():
        for definition,ll in (("raw_core95",lab),("old_core95",oldlab),("gaussian_climate_HDR",(~gc).astype(int))):
            for group in (-1,0,1):
                sel=mask&(ll==group)
                for inside in (False,True):
                    ix=sel&(gt==inside)
                    rr=dict(species=sp,group_type=kind,group=label,definition=definition,climate_novel=group,
                            trait_native_supported=inside,records=int(ix.sum()),blocks=len(np.unique(raw.block(si)[ix])),
                            observers=si.loc[ix,"user_id"].nunique())
                    if ix.sum()>=5:rr.update(**{t+"_mean":v[ix,j].mean() for j,t in enumerate(raw.TRAITS)})
                    out["membership"].append(rr)
    # Within-destination ranks of rarity; rank correlation after equal-record centering.
    reg=raw.region(si);keep=np.zeros(len(si),bool);bl=raw.block(si)
    for k in np.unique(reg):
        ix=reg==k
        if ix.sum()>=20 and len(np.unique(bl[ix]))>=2:keep|=ix
    a=-np.log(np.maximum(cd[keep],np.finfo(float).tiny))
    b=-np.log(np.maximum(td[keep],np.finfo(float).tiny))
    g=reg[keep];x=np.zeros(len(a));y=x.copy()
    for k in np.unique(g):
        ix=g==k
        x[ix]=rankdata(a[ix])/ix.sum();y[ix]=rankdata(b[ix])/ix.sum()
    x=raw.center(x,g,np.ones(len(x)));y=raw.center(y,g,np.ones(len(y)))
    if len(x)>=60 and x.std()>0 and y.std()>0:
        x=x/x.std();y=y/y.std()
    raw.fit_rows(sp,si.loc[keep],x[:,None],{"trait_rarity":y},g,2,raw.weights(si.loc[keep]),
                 ("climate_rarity",),"all",out["rarity"],standardize=False)
    return gt

def species(sp,f,env,ref_ids,out,index):
    cf=f.dropna(subset=list(r.AXES))
    sn0,si0=[cf.loc[cf.range_state==s] for s in r.RANGES]
    en=env[env._range=="native"];ei=env[env._range=="introduced"]
    rn,ri=[cf.loc[(cf.range_state==s)&cf.obs_id.isin(ref_ids)] for s in r.RANGES]
    tr,edges,oldnat,oldinv=n._pca_env_2d(en,ei,rn,ri,return_grid=True)
    old=1-abs(oldnat-oldinv).sum()/2
    np.testing.assert_allclose(old,OLD_D[sp],atol=1e-5)
    distributions=raw_pca(tr,edges,en,ei,sn0,si0)
    for k,(nat,inv) in [("old_reference",(oldnat,oldinv)),*distributions.items()]:
        out["climate_pca"].append(dict(species=sp,weight=k,native_climate_records=len(sn0),
            introduced_climate_records=len(si0),schoener_d=1-abs(nat-inv).sum()/2,
            introduced_mass_outside_native_core95=inv[~n._probability_content(nat,Q)].sum()))
    nat,inv=distributions["records"]
    sn,si=[raw.eligible(f.loc[f.range_state==s]) for s in r.RANGES]
    assert (len(sn),len(si))==COUNTS[sp]
    lab=labels(si,tr,edges,nat,inv,"core95");alt=labels(si,tr,edges,nat,inv,"surplus")
    oldlab=labels(si,tr,edges,oldnat,oldinv,"core95")
    for (kind,name),ix in raw.masks(si).items():
        for k,ll in (("raw_core95",lab),("raw_surplus",alt),("old_core95",oldlab)):
            for g in (-1,0,1):
                q=ix&(ll==g);out["classification"].append(dict(species=sp,group_type=kind,group=name,
                    definition=k,novel=g,records=int(q.sum())))
    ca,cb=zscale(sn[list(r.AXES)].to_numpy(float),si[list(r.AXES)].to_numpy(float))
    ta,tb=zscale(sn[raw.cols()].to_numpy(float),si[raw.cols()].to_numpy(float))
    seed=SEED+100*index
    cfit=geometry(sp,"climate","native_all",ca,cb,sn,si,out,seed,True)
    tfit=geometry(sp,"trait","native_novel",ta,tb[lab==1],sn,si.loc[lab==1],out,seed+1,True)
    if cfit is None or tfit is None:raise ValueError("primary geometry insufficient")
    for j,(name,ll) in enumerate((("native_analogous",lab==0),("native_old_core95_novel",oldlab==1))):
        geometry(sp,"trait",name,ta,tb[ll],sn,si.loc[ll],out,seed+2+j,False)
    cd=native_density(ca,cb);td=native_density(ta,tb)
    inside=membership(sp,si,lab,oldlab,cd,td,cfit,tfit,out)
    red.analyze(sp,sn,si,lab,alt,inside,ca,cb,out)
    print(sp,"full sequence complete",flush=True)

def self_test():
    rng=np.random.default_rng(28);x=rng.normal(size=(40,3));q=rng.normal(size=(120,3))
    ids=np.array([0,1]);g=np.repeat(ids,20)
    d,m=kernel_blocks(q,x,np.ones((len(x),2)),g,ids)
    expected=np.exp(-cdist(q,x,"sqeuclidean")/(2*H**2)).mean(1)/(H*np.sqrt(2*np.pi))**3
    np.testing.assert_allclose(d.sum(1)[:,0],expected,rtol=1e-10)
    f=d.sum(1)[:,0];z=geom_stats(f,f,f)
    np.testing.assert_allclose([z["volume_ratio"],z["shared_fraction"],z["jaccard"]],1)
    assert z["native_mass"]==1
    red.self_test()
    print("exact kernel, identical-set, and raw conditional model checks passed")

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
    keys=("climate_pca","classification","geometry","mc_halves","bootstrap","intervals","membership","rarity",
          "curve_coefficients","trait_tests","curves","local_profiles","joint_gains","same_climate")
    out={k:[] for k in keys}
    for i,(sp,f) in enumerate(wild.groupby("taxon_name",sort=True)):
        env,_=n._background_species_audit(auth,land.dropna(subset=list(n.VARIABLES)),sp,land)
        species(sp,f.sort_values("obs_id",kind="stable"),env,ref_ids,out,i)
    for key,rows in out.items():
        d=pd.DataFrame(rows)
        if key in ("rarity","curve_coefficients","trait_tests"):
            if "p" not in d:d["p"]=np.nan
            mask=d.weight.eq("records")
            if key!="rarity":mask &= d.subset.eq("all_local")
            size={"rarity":2,"curve_coefficients":24,"trait_tests":12}[key]
            assert mask.sum()==size,(key,mask.sum(),size)
            d.loc[mask,"holm"]=multipletests(d.loc[mask,"p"].fillna(1),method="holm")[1]
            d.loc[d.p.isna(),"holm"]=np.nan
        d.to_csv(OUT/(key+".csv"),index=False)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",aggregate_only=True,
        analysis_unit="original observation",native_and_introduced_eligible_counts=COUNTS,
        gaussian_bandwidth=H,hdr_probability=Q,importance_draws_per_group=M,block_bootstrap_draws=B,
        method="full Gaussian mixture KDE importance integration, not exact R replay",
        planned_families={"rarity":2,"curve_coefficients":24,"trait_tests":12}),indent=2)+"\n")
if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
