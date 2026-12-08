"""Controlled A/B/C aggregation of the same original phenotype records.

A = equal-cell medians; B = equal-cell raw records; C = equal-record raw;
D = equal-cell, equal-observer-within-cell raw. Original observations stay private.
Primary 1-degree grid; spherical cylindrical equal-area grids are sensitivities.
"""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from analysis.v5 import v143_part2_raw_full_sequence as full
from analysis.v5 import v143_part2_raw_full_redistribution as red
from analysis.v5 import v143_part2_raw_observations as raw
from analysis.v5 import phenotype_continuous_enrichment as n
from analysis.v5 import part2_matched_continuous as r

ROOT=r.ROOT/"part2_controlled_aggregation"
SEED=20261208
M=4000
B=199
MODES=("A","B","C","D")
PAIRS=("AA","AB","BA","BB","BC","CB","CC","DD")
EXPECTED={"Cirsium arvense":(10182,404),"Cirsium vulgare":(13536,4956)}

def cell_ids(f,grain):
    lat=f.latitude.to_numpy(float);lon=(f.longitude.to_numpy(float)+180)%360-180
    if grain=="degree1":
        a=np.minimum(np.floor(lat+90),179).astype(int)
        b=np.floor(lon+180).astype(int)
    else:
        # Spherical Lambert cylindrical equal-area, standard parallel 30 degrees.
        d=float(grain.removeprefix("area").removesuffix("km"))
        x=6371.0088*np.cos(np.pi/6)*np.radians(lon)
        y=6371.0088*np.sin(np.radians(lat))/np.cos(np.pi/6)
        a=np.floor(y/d).astype(int);b=np.floor(x/d).astype(int)
    return np.unique(np.column_stack([a,b]),axis=0,return_inverse=True)[1]

def prepare(x,f,grain,bootstrap):
    cell=cell_ids(f,grain);blocks=raw.block(f)
    G=int(cell.max())+1;cnt=np.bincount(cell)
    obs=pd.DataFrame({"cell":cell,"user":f.user_id.to_numpy()})
    _,iu,ic=np.unique(obs[["cell","user"]].astype(str).to_numpy().astype("U"),axis=0,return_inverse=True,return_counts=True)
    oc=obs.drop_duplicates().groupby("cell").size().reindex(np.arange(G)).to_numpy()
    wB=1/(G*cnt[cell]);wC=np.ones(len(x))/len(x);wD=1/(G*oc[cell]*ic[iu])
    w=np.column_stack([wB,wC,wD]);np.testing.assert_allclose(w.sum(0),1)
    np.testing.assert_allclose(np.bincount(cell,weights=wB),np.full(G,1/G))
    np.testing.assert_allclose(np.bincount(cell,weights=wD),np.full(G,1/G))
    med=pd.DataFrame(x).groupby(cell,sort=True).median().to_numpy()
    means=np.column_stack([np.bincount(cell,weights=x[:,j])/cnt for j in range(x.shape[1])])
    first=np.full(G,len(x),int);np.minimum.at(first,cell,np.arange(len(x)))
    if bootstrap:
        assert grain=="degree1"
        assert np.array_equal(blocks,blocks[first][cell]),"cell crosses bootstrap block"
        g=blocks;gm=blocks[first]
    else:g=np.zeros(len(x),int);gm=np.zeros(G,int)
    mu=means.mean(0);between=(means-mu).T@(means-mu)/G
    resid=x-means[cell];within=resid.T@(wB[:,None]*resid)
    total=(x-mu).T@(wB[:,None]*(x-mu))
    np.testing.assert_allclose(total,between+within,atol=1e-9)
    return dict(x=x,med=med,w=w,g=g,gm=gm,cells=G,records=len(x),observers=f.user_id.nunique(),
                blocks=len(np.unique(blocks)),within=within,between=between,total=total)

def kernel(q,x,w,g,ids,h):
    w=np.asarray(w,float);w=w/w.sum(0);d=x.shape[1];const=(h*np.sqrt(2*np.pi))**(-d)
    den=np.zeros((len(q),len(ids),w.shape[1]));mass=np.zeros((len(ids),w.shape[1]))
    for j,k in enumerate(ids):
        take=g==k
        if not take.any():continue
        v=x[take];a=w[take];mass[j]=a.sum(0)
        step=max(32,min(512,4000000//len(v)))
        for i in range(0,len(q),step):
            sl=slice(i,i+step);z=cdist(q[sl],v,"sqeuclidean")
            z*=(-.5/h**2);np.exp(z,out=z)
            den[sl,j]=const*(z@a)
    np.testing.assert_allclose(mass.sum(0),1,atol=1e-9)
    return den,mass

def densities(q,d,ids,h):
    a,am=kernel(q,d["med"],np.ones((len(d["med"]),1)),d["gm"],ids,h)
    b,bm=kernel(q,d["x"],d["w"],d["g"],ids,h)
    return np.concatenate([a,b],axis=2),np.concatenate([am,bm],axis=1)

def proposal(a,b,h,seed):
    rng=np.random.default_rng(seed);q=[]
    for d in (a,b):
        q.append(d["med"][rng.integers(len(d["med"]),size=M)])
        for j in range(3):
            q.append(d["x"][rng.choice(len(d["x"]),size=M,p=d["w"][:,j])])
    q=np.vstack(q);return q+rng.normal(0,h,q.shape)

def boundary(f,p,cov):
    idx=np.argsort(f,kind="stable")[::-1]
    cum=np.cumsum(f[idx]/p[idx])
    assert cum[-1]>0
    j=min(np.searchsorted(cum,cov*cum[-1]),len(idx)-1)
    cut=f[idx[j]];sel=f>=cut
    w=1/p;v=np.mean(w*sel);m=cum[-1]/len(p);x=w[sel]
    ess=x.sum()**2/(x@x)
    return sel,v,cut,m,ess

def evaluate(a,b,p,cov):
    aa=[boundary(a[:,j],p,cov) for j in range(4)]
    bb=[boundary(b[:,j],p,cov) for j in range(4)]
    out={}
    for pair in PAIRS:
        x,va,ca,ma,ea=aa[MODES.index(pair[0])]
        y,vb,cb,mb,eb=bb[MODES.index(pair[1])]
        i=np.mean((x&y)/p);u=va+vb-i
        out[pair]=dict(native_volume=va,novel_volume=vb,intersection=i,union=u,
            novel_share=i/vb,native_share=i/va,jaccard=i/u,volume_ratio=vb/va,
            native_cutoff=ca,novel_cutoff=cb,native_mass=ma,novel_mass=mb,
            native_ess=ea,novel_ess=eb)
    return out,aa

def contrasts(v):
    a,b,c,d,e,f,g,h=[v[k]["novel_share"] for k in PAIRS]
    # A→B effects averaged over the other side's two levels (Shapley split).
    nn=((c-a)+(d-b))/2;ii=((b-a)+(d-c))/2
    ww=g-d
    assert np.isclose(nn+ii+ww,g-a)
    return dict(native_aggregation=nn,novel_aggregation=ii,aggregation_interaction=d-c-b+a,
        native_at_A=c-a,native_at_B=d-b,novel_at_A=b-a,novel_at_B=d-c,
        total_aggregation=d-a,weighting=ww,weighting_native=((f-d)+(g-e))/2,
        weighting_novel=((e-d)+(g-f))/2,total_C_minus_A=g-a,observer_within_cell=h-d)

def run_geom(sp,definition,grain,h,coverages,xa,xb,sn,sv,out,seed,boot):
    a=prepare(xa,sn,grain,boot);b=prepare(xb,sv,grain,boot)
    q=proposal(a,b,h,seed)
    ids=np.union1d(a["g"],b["g"])
    ad,am=densities(q,a,ids,h);bd,bm=densities(q,b,ids,h)
    A=ad.sum(1);C=bd.sum(1);p=(A.sum(1)+C.sum(1))/8
    assert (p>0).all()
    meta=dict(species=sp,definition=definition,grain=grain,bandwidth=h,
        native_records=a["records"],novel_records=b["records"],native_cells=a["cells"],
        novel_cells=b["cells"],native_blocks=a["blocks"],novel_blocks=b["blocks"])
    for side,d in (("native",a),("novel",b)):
        for j,t in enumerate(raw.TRAITS):
            out["variance"].append(dict(**meta,side=side,trait=t,observers=d["observers"],
                within=d["within"][j,j],between=d["between"][j,j],total=d["total"][j,j],
                within_fraction=d["within"][j,j]/d["total"][j,j] if d["total"][j,j]>0 else np.nan))
        for j in range(3):
            for k in range(j+1,3):
                out["covariance"].append(dict(**meta,side=side,trait1=raw.TRAITS[j],trait2=raw.TRAITS[k],
                    within=d["within"][j,k],between=d["between"][j,k],total=d["total"][j,k]))
    for cov in coverages:
        mm=dict(**meta,coverage=cov)
        val,cut=evaluate(A,C,p,cov)
        for pair,z in val.items():
            out["geometry"].append(dict(**mm,pair=pair,**z,status="estimated" if min(z["native_ess"],z["novel_ess"])>=100 else "low_mc_ess"))
        out["contrasts"].append(dict(**mm,**contrasts(val)))
        for half in (0,1):
            ix=np.arange(half,len(q),2)
            vv,_=evaluate(A[ix],C[ix],p[ix],cov)
            for pair,z in vv.items():out["halves"].append(dict(**mm,half=half+1,pair=pair,novel_share=z["novel_share"]))
        if boot and cov==.95:
            # Actual observations in the same novel cohort, compared with each native representation.
            v,_=densities(xb,a,ids,h);v=v.sum(1)
            for j,mode in enumerate(MODES):
                inside=v[:,j]>=cut[j][2]
                out["membership"].append(dict(**mm,native_mode=mode,inside=int(inside.sum()),
                    observation_share=inside.mean(),cell_weighted_share=np.dot(inside,b["w"][:,0])))
            rng=np.random.default_rng(seed+701);valid=[]
            for i,row in enumerate(rng.multinomial(len(ids),np.ones(len(ids))/len(ids),size=B)):
                ma=row@am;mb=row@bm
                if min(ma.min(),mb.min())<=0:continue
                aa=np.einsum("qbm,b->qm",ad,row)/ma;bb=np.einsum("qbm,b->qm",bd,row)/mb
                vv,_=evaluate(aa,bb,p,cov)
                if min(min(z["native_ess"],z["novel_ess"]) for z in vv.values())<100:continue
                cc=contrasts(vv);valid.append(cc)
                out["bootstrap"].append(dict(**mm,draw=i+1,**cc,**{k+"_share":v["novel_share"] for k,v in vv.items()}))
            for k,v in contrasts(val).items():
                z=np.array([x[k] for x in valid])
                row=dict(**mm,endpoint=k,estimate=v,valid=len(z),planned=B,status="conditional_interval" if len(z)>=190 else "insufficient_valid_draws")
                if len(z)>=190:row.update(lo=np.quantile(z,.0125),hi=np.quantile(z,.9875))
                out["intervals"].append(row)
    print(sp,definition,grain,h,"complete",flush=True)

def local(sp,definition,sn,si,lab,out):
    native=sn[raw.cols()].to_numpy(float);v=si[raw.cols()].to_numpy(float)
    center=np.median(native,axis=0);scale=native.std(0)
    g=np.array([f"{a}:{b}" for a,b in zip(raw.region(si),raw.block(si))])
    keep=red.both_classes(g,lab,raw.local_support(si,lab)&(lab>=0))
    fr=si.loc[keep].reset_index(drop=True);ll=lab[keep];gg=g[keep];x=v[keep]
    if len(fr)<60 or min(np.bincount(ll,minlength=2))<20:return
    q20,q80=np.quantile(native,[.2,.8],axis=0)
    cell=cell_ids(fr,"degree1");z=(x-center)/scale
    # Each shared spatial stratum gets equal total mass in each class.
    # Only within-stratum/class weighting changes between C and B.
    wR=np.ones(len(fr));wC=np.zeros(len(fr));wB=np.zeros(len(fr))
    for k in np.unique(gg):
        for l in (0,1):
            ix=(gg==k)&(ll==l)
            if not ix.any():continue
            _,inv,cnt=np.unique(cell[ix],return_inverse=True,return_counts=True)
            wC[ix]=1/ix.sum();wB[ix]=1/(len(cnt)*cnt[inv])
    for mode,w in (("records",wR),("shared_stratum_record",wC),("shared_stratum_cell",wB)):
        assert np.all(w>0)
        beta=None;status="descriptive"
        try:beta,_,_=red.conditional(z,ll,gg,raw.block(fr),fr.user_id.to_numpy(),w)
        except (ValueError,np.linalg.LinAlgError,RuntimeError,red.PerfectSeparationError):status="model_failed"
        for j,tr in enumerate(raw.TRAITS):
            rr=dict(species=sp,definition=definition,weight=mode,trait=tr,records=len(fr),
                    analogous=int((ll==0).sum()),novel=int((ll==1).sum()),status=status)
            for l,label in ((0,"analogous"),(1,"novel")):
                ix=ll==l
                rr[label+"_low"]=np.average(x[ix,j]<q20[j],weights=w[ix])
                rr[label+"_high"]=np.average(x[ix,j]>=q80[j],weights=w[ix])
            if beta is not None:rr.update(linear=beta[j],quadratic=beta[j+3])
            out["local"].append(rr)

def species(sp,f,env,ref_ids,stage,out,index):
    cf=f.dropna(subset=list(r.AXES));sn0,si0=[cf.loc[cf.range_state==k] for k in r.RANGES]
    rn,ri=[cf.loc[(cf.range_state==k)&cf.obs_id.isin(ref_ids)] for k in r.RANGES]
    en=env[env._range=="native"];ei=env[env._range=="introduced"]
    tr,edges,oldnat,oldinv=n._pca_env_2d(en,ei,rn,ri,return_grid=True)
    np.testing.assert_allclose(1-abs(oldnat-oldinv).sum()/2,full.OLD_D[sp],atol=1e-5)
    nat,inv=full.raw_pca(tr,edges,en,ei,sn0,si0)["records"]
    sn,si=[raw.eligible(f.loc[f.range_state==k]) for k in r.RANGES]
    assert (len(sn),len(si))==full.COUNTS[sp]
    lab=full.labels(si,tr,edges,nat,inv,"core95");old=full.labels(si,tr,edges,oldnat,oldinv,"core95")
    assert tuple(int((x==1).sum()) for x in (lab,old))==EXPECTED[sp]
    xa,xb=full.zscale(sn[raw.cols()].to_numpy(float),si[raw.cols()].to_numpy(float))
    if stage=="primary":
        settings=[("raw_core95",lab,"degree1",.5,[.95],True),
                  ("old_core95",old,"degree1",.5,[.95],True)]
    else:
        settings=[("raw_core95",lab,"degree1",.5,[.90,.99],False),
                  ("raw_core95",lab,"degree1",.25,[.95],False),
                  ("raw_core95",lab,"degree1",.75,[.95],False)]
        settings += [("raw_core95",lab,g,.5,[.95],False) for g in ("area50km","area100km","area200km")]
    for j,(definition,ll,grain,h,coverage,boot) in enumerate(settings):
        sel=ll==1
        run_geom(sp,definition,grain,h,coverage,xa,xb[sel],sn,si.loc[sel],out,SEED+100*index+j,boot)
    if stage=="primary":
        local(sp,"raw_core95",sn,si,lab,out)
        local(sp,"old_core95",sn,si,old,out)
        local(sp,"raw_density_surplus",sn,si,full.labels(si,tr,edges,nat,inv,"surplus"),out)

def self_test():
    global M,B
    rng=np.random.default_rng(12);N=60
    f=pd.DataFrame(dict(latitude=np.repeat([40.2,41.2,60.2],20),
        longitude=np.tile(np.repeat([1.2,2.2],10),3),user_id=np.tile(np.arange(10).astype(str),6)))
    x=rng.normal(size=(N,3));y=x+.3
    d=prepare(x,f,"degree1",True)
    assert d["cells"]==6
    np.testing.assert_allclose(d["total"],d["within"]+d["between"])
    oldM,oldB=M,B;M,B=500,5
    try:
        out={k:[] for k in ("geometry","contrasts","halves","variance","covariance","membership","bootstrap","intervals","local")}
        run_geom("synthetic","fixed","degree1",.5,[.95],x,y,f,f,out,12,True)
        assert len(out["geometry"])==8 and len(out["membership"])==4
        for v in out["geometry"]:assert np.isclose(v["union"],v["native_volume"]+v["novel_volume"]-v["intersection"])
        v=out["contrasts"][0];assert np.isclose(v["total_C_minus_A"],v["native_aggregation"]+v["novel_aggregation"]+v["weighting"])
    finally:M,B=oldM,oldB
    print("cell mass, covariance decomposition, cross-aggregation KDE, membership and paired resampling tests passed")

def main():
    p=argparse.ArgumentParser();p.add_argument("--stage",choices=("primary","sensitivity"),default="primary");p.add_argument("--self-test",action="store_true");args=p.parse_args()
    if args.self_test:self_test();return
    outdir=ROOT/args.stage;outdir.mkdir(parents=True,exist_ok=True)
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
    keys=("geometry","contrasts","halves","variance","covariance","membership","bootstrap","intervals","local")
    out={k:[] for k in keys}
    for i,(sp,f) in enumerate(wild.groupby("taxon_name",sort=True)):
        env,_=n._background_species_audit(auth,land.dropna(subset=list(n.VARIABLES)),sp,land)
        species(sp,f.sort_values("obs_id",kind="stable"),env,ref_ids,args.stage,out,i)
    for k,rows in out.items():
        if rows:pd.DataFrame(rows).to_csv(outdir/(k+".csv"),index=False)
    (outdir/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",stage=args.stage,aggregate_only=True,
        fixed_raw_native_scale=True,original_observation_counts=full.COUNTS,novel_counts=EXPECTED,
        modes=MODES,pairs=PAIRS,proposal_draws_per_component=M,bootstrap_draws=B,new_p_values=0),indent=2)+"\n")
if __name__=="__main__":main()
