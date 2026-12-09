"""V18 Part II R3: native ecological variation as benchmark for introduced regions.
No geographic-cell aggregation, no new traits, no raw exports.
Pair-level climate affinity matching is not point-level climate equivalence.
"""
import argparse,json,subprocess
from pathlib import Path
from itertools import product
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter
from scipy.spatial.distance import cdist
from scipy.special import ndtri
from scipy.stats import qmc,t as student_t
from scipy.optimize import linear_sum_assignment
from statsmodels.stats.multitest import multipletests
from v18_part2_ecoregion_support import (
    SOURCE,EXPECTED,assign_points,load_ecos,raw,F,n,r,selftest as support_selftest
)

H=.5; Q=.95; STEPS=(.25,.5)
SEEDS=(20261209,20261210)
M=12

def hdr(z,step):
    # Trilinear deposition on a common feature-space lattice, then Gaussian smoothing.
    u=z/step; b=np.floor(u).astype(np.int64); f=u-b
    sig=H/step;pad=int(np.ceil(4*sig))+1
    lo=b.min(0)-pad;hi=b.max(0)+pad+2
    shape=tuple(hi-lo)
    if np.prod(shape,dtype=np.int64)>30_000_000:raise ValueError("feature lattice exceeds fixed memory gate")
    p=np.zeros(shape,dtype=np.float64)
    for o in product((0,1),repeat=3):
        o=np.array(o);idx=b+o-lo
        w=np.prod(np.where(o,f,1-f),axis=1)/len(z)
        np.add.at(p,tuple(idx.T),w)
    np.testing.assert_allclose(p.sum(),1.,atol=1e-10)
    p=gaussian_filter(p,sigma=sig,mode="constant",truncate=4.)
    np.testing.assert_allclose(p.sum(),1.,atol=1e-8)
    v=np.sort(p.ravel())[::-1];th=v[np.searchsorted(np.cumsum(v),Q)]
    mask=p>=th
    mass=float(p[mask].sum());assert mass>=Q-1e-10 and th>0
    return dict(lo=lo,hi=hi,p=p.astype(np.float32),mask=mask,n=int(mask.sum()),mass=mass)

def trait_pair(a,b):
    lo=np.maximum(a["lo"],b["lo"]);hi=np.minimum(a["hi"],b["hi"])
    if (hi<=lo).any(): inter=0;over=0.
    else:
        sa=tuple(slice(int(i),int(j)) for i,j in zip(lo-a["lo"],hi-a["lo"]))
        sb=tuple(slice(int(i),int(j)) for i,j in zip(lo-b["lo"],hi-b["lo"]))
        inter=int(np.count_nonzero(a["mask"][sa]&b["mask"][sb]))
        over=float(np.minimum(a["p"][sa],b["p"][sb]).sum(dtype=np.float64))
    return (inter/(a["n"]+b["n"]-inter),min(1.,over),
            inter/a["n"],inter/b["n"])

def climate_gram(clim,seed):
    u=qmc.Sobol(d=5,scramble=True,seed=seed).random_base2(M)
    omega=ndtri(np.clip(u,1e-12,1-1e-12))/(np.sqrt(2)*H)
    feat=[]
    for z in clim:
        c=np.zeros(len(omega));s=c.copy()
        for i in range(0,len(z),512):
            a=z[i:i+512]@omega.T
            c+=np.cos(a).sum(0);s+=np.sin(a).sum(0)
        feat.append(np.r_[c,s]/(len(z)*np.sqrt(len(omega))))
    F=np.stack(feat)
    return F@F.T

def normalized(K):
    sd=np.sqrt(np.diag(K));assert np.min(sd)>0
    C=K/np.outer(sd,sd)
    return np.clip(C,0,1),int((C<0).sum()),float(C.min())

def exact_k(x,y):
    return np.exp(-cdist(x,y,"sqeuclidean")/(4*H*H)).mean()

def validate_climate(clim,C):
    n=np.array([len(z) for z in clim]);small=np.flatnonzero(n<=64)
    ii,jj=np.triu_indices(len(small),1)
    rng=np.random.default_rng(20261211);sel=rng.choice(len(ii),min(256,len(ii)),replace=False)
    errs=[]
    for i,j in zip(small[ii[sel]],small[jj[sel]]):
        true=exact_k(clim[i],clim[j])/np.sqrt(exact_k(clim[i],clim[i])*exact_k(clim[j],clim[j]))
        errs.append(C[i,j]-true)
    errs=np.asarray(errs)
    return dict(exact_sparse_pairs=len(errs),rmse=float(np.sqrt(np.mean(errs**2))),max_abs=float(np.max(abs(errs))))

def corr(x,y):
    a=x-x.mean();b=y-y.mean()
    return float(a@b/np.sqrt((a@a)*(b@b)))


AFF=.05; LOGN=np.log(2.)
VECTOR_SHA="be36d6209e443038d02e309f0447c6e7f2a62f5fe60c605ffe90d064952f2a60"
METRICS=("hdr_jaccard","density_overlap","reference_containment","target_containment")
EXPECT_REGIONS={"Cirsium arvense":(115,87,45211,39968),"Cirsium vulgare":(81,146,30043,43567)}

def selftest():
    support_selftest()
    a=hdr(np.array([[0.,0.,0.],[1.,0.,0.]]),.25)
    np.testing.assert_allclose(trait_pair(a,a),(1,1,1,1),atol=1e-7)
    C=np.array([[1.,.1,.2,.11,.9],[.1,1.,.3,.2,.3],[.2,.3,1.,.3,.2],
                [.11,.2,.3,1.,.1],[.9,.3,.2,.1,1.]])
    r=np.array([0,0,0,1,1]);b=np.ones(5,int);nn=np.array([1,10,10,12,12])
    z=match_triples(C,nn,b,r)
    assert ((z[:,0]==0)&(z[:,1]==1)&(z[:,2]==3)).any()
    print("PASS matching and identical distribution checks",flush=True)

def match_triples(C,counts,biomes,states):
    trip=[]
    ln=np.log(counts)
    for i in np.flatnonzero(states==0):
        for bio in np.unique(biomes):
            j=np.flatnonzero((states==0)&(biomes==bio)&(np.arange(len(states))!=i))
            k=np.flatnonzero((states==1)&(biomes==bio))
            if not len(j) or not len(k):continue
            dc=abs(C[i,j,None]-C[i,k][None,:])
            dn=abs(ln[j,None]-ln[k][None,:])
            valid=(dc<=AFF+1e-12)&(dn<=LOGN+1e-12)
            # Maximum cardinality first, then minimum standardized mismatch.
            # One target per arm per reference and biome; reuse across references.
            P=3*(len(j)+len(k)+1)
            cost=np.where(valid,(dc/AFF)**2+(dn/LOGN)**2,2*P)
            u,v=linear_sum_assignment(np.c_[cost,np.full((len(j),len(j)),P)])
            keep=v<len(k)
            assert valid[u[keep],v[keep]].all()
            trip.extend((i,int(j[a]),int(k[b])) for a,b in zip(u[keep],v[keep]))
    x=np.asarray(trip,dtype=int).reshape(-1,3)
    if len(x):
        i,j,k=x.T
        assert np.all(i!=j) and np.all(biomes[j]==biomes[k])
        assert np.max(abs(C[i,j]-C[i,k]))<=AFF+1e-12
        assert np.max(abs(ln[j]-ln[k]))<=LOGN+1e-12
        assert len(np.unique(x[:,:2],axis=0))==len(x)==len(np.unique(x[:,[0,2]],axis=0))
    return x

def equal_reference(v,trip):
    _,ix=np.unique(trip[:,0],return_inverse=True)
    count=np.bincount(ix)
    w=1/count[ix];w=w/w.sum()
    return w@v

def matched_summary(trip,values,states,all_nodes):
    d=values[:,1]-values[:,0]
    obs=float(equal_reference(d,trip))
    vals=[]
    # Conditional on the frozen, outcome-blind match set; all three node roles
    # are removed together and reference weights renormalized.
    for g in all_nodes:
        keep=~np.any(trip==g,axis=1)
        if keep.any():vals.append(float(equal_reference(d[keep],trip[keep])))
    row=dict(estimate=obs,native_similarity=float(equal_reference(values[:,0],trip)),
             introduced_similarity=float(equal_reference(values[:,1],trip)),
             references=len(np.unique(trip[:,0])),native_targets=len(np.unique(trip[:,1])),
             introduced_targets=len(np.unique(trip[:,2])),triples=len(trip),
             node_deletions=len(vals),used_nodes=len(all_nodes))
    if len(vals)==len(all_nodes) and len(all_nodes)>=20 and min(row["references"],row["native_targets"],row["introduced_targets"])>=8:
        a=np.asarray(vals)
        se=float(np.sqrt((len(a)-1)/len(a)*np.sum((a-a.mean())**2)))
        if se>0:
            crit=student_t.ppf(.975,len(a)-1)
            row.update(se=se,lo=obs-crit*se,hi=obs+crit*se,p=float(2*student_t.sf(abs(obs/se),len(a)-1)))
    return row

def analyze(sp,sn,si):
    n0,i0,nr,ir=EXPECT_REGIONS[sp]
    a=sn.loc[sn.eco.notna()];b=si.loc[si.eco.notna()]
    assert (a.eco.nunique(),b.eco.nunique(),len(a),len(b))==(n0,i0,nr,ir)
    assert not set(a.eco)&set(b.eco)
    cols=list(r.AXES)+raw.cols()
    x=sn[cols].to_numpy(float);mu=x.mean(0);sd=x.std(0);assert (sd>0).all()
    z=[];state=[];bio=[];centroids=[]
    for label,f in enumerate((a,b)):
        for _,g in f.groupby("eco",sort=True):
            assert g.biome.nunique()==1
            z.append((g[cols].to_numpy(float)-mu)/sd)
            bio.append(int(g.biome.iloc[0]));state.append(label)
            xyz=raw.unit(g.latitude.to_numpy(),g.longitude.to_numpy()).mean(0)
            assert np.linalg.norm(xyz)>0
            centroids.append(xyz/np.linalg.norm(xyz))
    state=np.asarray(state);bio=np.asarray(bio);cnt=np.array([len(v) for v in z]);G=np.stack(centroids)
    assert len(z)==n0+i0 and cnt.sum()==nr+ir
    clim=[v[:,:5] for v in z]
    g1=climate_gram(clim,SEEDS[0]);g2=climate_gram(clim,SEEDS[1])
    C1,_,_=normalized(g1);C2,_,_=normalized(g2)
    C,neg,minimum=normalized((g1+g2)/2)
    ii,jj=np.triu_indices(len(z),1)
    qa=validate_climate(clim,C)
    qa.update(species=sp,regions=len(z),bank_mean_abs=float(np.mean(abs(C1[ii,jj]-C2[ii,jj]))),
              bank_max_abs=float(np.max(abs(C1[ii,jj]-C2[ii,jj]))),negative_unclipped=neg,minimum_unclipped=minimum)
    qa["pass"]=bool(qa["rmse"]<=.03 and qa["bank_mean_abs"]<=.03)
    assert qa["pass"],qa
    trip=match_triples(C,cnt,bio,state);assert len(trip)>0
    i,j,k=trip.T
    distance=lambda u,v:6371.0088*np.arccos(np.clip(np.sum(G[u]*G[v],axis=1),-1,1))
    bal=dict(species=sp,triples=len(trip),references=len(np.unique(i)),
        native_targets=len(np.unique(j)),introduced_targets=len(np.unique(k)),
        native_regions=n0,introduced_regions=i0,native_records=nr,introduced_records=ir,
        reference_equal_native_climate_affinity=float(equal_reference(C[i,j],trip)),
        reference_equal_introduced_climate_affinity=float(equal_reference(C[i,k],trip)),
        mean_abs_affinity_mismatch=float(equal_reference(abs(C[i,j]-C[i,k]),trip)),
        mean_abs_log_count_mismatch=float(equal_reference(abs(np.log(cnt[j]/cnt[k])),trip)),
        mean_target_target_climate_affinity=float(equal_reference(C[j,k],trip)),
        mean_native_target_records=float(equal_reference(cnt[j],trip)),
        mean_introduced_target_records=float(equal_reference(cnt[k],trip)),
        singleton_target_triples=int(np.sum((cnt[j]==1)|(cnt[k]==1))),
        mean_native_centroid_km=float(equal_reference(distance(i,j),trip)),
        mean_introduced_centroid_km=float(equal_reference(distance(i,k),trip)),
        target_biomes=len(np.unique(bio[j])))
    rows=[];tests=[];support=[]
    for step in STEPS:
        A=[hdr(v[:,5:],step) for v in z]
        mat=np.zeros((len(z),len(z),4))
        for u,v in zip(ii,jj):
            q=trait_pair(A[u],A[v]);mat[u,v]=q;mat[v,u]=q[:2]+q[:1:-1]
        assert (mat>=0).all() and (mat<=1).all()
        # All-pair summaries keep all observed regions, including singleton nodes.
        for label,sel in (("native_native",(state[ii]==0)&(state[jj]==0)),
                          ("native_introduced",state[ii]!=state[jj]),
                          ("introduced_introduced",(state[ii]==1)&(state[jj]==1))):
            u,v=ii[sel],jj[sel]
            for m in range(2):
                q=mat[u,v,m]
                rows.append(dict(species=sp,step=step,pair_type=label,metric=METRICS[m],
                    pairs=len(q),mean_climate_affinity=float(C[u,v].mean()),
                    mean_overlap=float(q.mean()),median_overlap=float(np.median(q)),
                    climate_overlap_pearson_descriptive=corr(C[u,v],q)))
        for m in range(4):
            vals=np.column_stack([mat[i,j,m],mat[i,k,m]])
            ans=matched_summary(trip,vals,state,np.unique(trip))
            # Only the two prespecified similarity endpoints get p values.
            if m>=2:
                for key in ("p","se","lo","hi"):ans.pop(key,None)
            tests.append(dict(species=sp,step=step,metric=METRICS[m],**ans))
        # Fixed support strata are descriptive, not alternate primary tests.
        for name,mask in (("all",np.ones(len(trip),bool)),("all_three_ge20",np.min(cnt[trip],axis=1)>=20),
                           ("any_singleton",np.min(cnt[trip],axis=1)==1)):
            if not mask.any():continue
            for m in range(2):
                vals=mat[i,k,m]-mat[i,j,m]
                support.append(dict(species=sp,step=step,subset=name,metric=METRICS[m],
                    triples=int(mask.sum()),references=len(np.unique(i[mask])),
                    mean_difference=float(equal_reference(vals[mask],trip[mask]))))
        print("PASS all ecological region pair overlaps",sp,step,len(z),len(ii),len(trip),flush=True)
    return rows,tests,support,bal,qa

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

    rows=[];tests=[];support=[];balance=[];audits=[]
    for sp,f in wild.groupby("taxon_name",sort=True):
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
        a,b,c,d,e=analyze(sp,sn,si);rows.extend(a);tests.extend(b);support.extend(c);balance.append(d);audits.append(e)
    tests=pd.DataFrame(tests)
    for step in STEPS:
        k=tests.step.eq(step)&tests.metric.isin(METRICS[:2])
        assert k.sum()==4
        tests.loc[k,"holm4"]=multipletests(tests.loc[k,"p"].fillna(1),method="holm")[1]
        tests.loc[k&tests.p.isna(),"holm4"]=np.nan
    args.out.mkdir(parents=True,exist_ok=True)
    for name,df in (("all_pair_summary",pd.DataFrame(rows)),("matched_bridge",tests),
                    ("match_balance",pd.DataFrame(balance)),("count_strata",pd.DataFrame(support)),
                    ("numerical_audit",pd.DataFrame(audits))):
        df.to_csv(args.out/(name+".csv"),index=False)
        print(name.upper()+"_BEGIN\n"+df.to_csv(index=False,float_format="%.10g")+name.upper()+"_END",flush=True)
    receipt=dict(status="V18_R3_ECOREGION_BRIDGE_COMPLETE",source=SOURCE,vector=va,
        original_cohorts_replayed=True,climate_axes=5,trait_axes=3,no_geographic_aggregation=True,
        bandwidth=H,hdr_content=Q,feature_steps=STEPS,match_affinity_caliper=AFF,
        target_count_ratio_max=2,same_target_biome=True,reference_equal_weight=True,
        conditional_fixed_match_node_deletion=True,climate_matching_not_full_point_support=True,
        primary_tests=4,not_causal_invasion_effect=True,no_raw_exports=True,R1_R2_R4_unchanged=True)
    (args.out/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print("RECEIPT",json.dumps(receipt),flush=True)
if __name__=="__main__":main()
