"""V18 R1 distributional extension: Part II-inspired all-taxon overlap.
Feature-space quadrature is not geographic aggregation. No outcome-tuned gates.
"""
import argparse,json,gc
from pathlib import Path
from itertools import product
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter
from scipy.spatial.distance import cdist
from scipy.special import ndtri
from scipy.stats import qmc,t as student_t,spearmanr
from statsmodels.stats.multitest import multipletests
from analysis.v5 import part1_common_scale_bridge as B
from analysis.v5 import part1_grid_free_sections as S
from analysis.v5.part1_section_integration import resolve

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

def jackknife(x,y,ii,jj,groups):
    est=corr(x,y);u=np.unique(groups);vals=[]
    for g in u:
        keep=(groups[ii]!=g)&(groups[jj]!=g)
        vals.append(corr(x[keep],y[keep]))
    a=np.asarray(vals);se=float(np.sqrt((len(a)-1)/len(a)*np.sum((a-a.mean())**2)))
    crit=student_t.ppf(.975,len(a)-1)
    pv=float(2*student_t.sf(abs(est/se),len(a)-1)) if se>0 else np.nan
    return dict(estimate=est,se=se,lo=est-crit*se,hi=est+crit*se,p=pv,blocks=len(a))

def summarize(v):
    return dict(mean=float(np.mean(v)),median=float(np.median(v)),q05=float(np.quantile(v,.05)),q95=float(np.quantile(v,.95)))

def selftest():
    a=hdr(np.array([[0.,0.,0.],[1.,0.,0.]]),.25)
    np.testing.assert_allclose(trait_pair(a,a),(1,1,1,1),atol=1e-7)
    b=hdr(np.array([[100.,100.,100.]]),.25)
    np.testing.assert_allclose(trait_pair(a,b),(0,0,0,0),atol=1e-12)
    C,_,_=normalized(climate_gram([np.zeros((2,5)),np.zeros((1,5))],SEEDS[0]))
    np.testing.assert_allclose(C,1,atol=1e-12)
    print("PASS distribution overlap identities",flush=True)

def main():
    p=argparse.ArgumentParser()
    for k in ("source","receipt","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();selftest()
    d,prov=B.load_source(a.source,a.receipt,B.EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    taxa,mean,sd=B.prepare(d,"photo_equal")
    z=[(t["z"]-mean)/sd for t in taxa]
    n=np.array([len(v) for v in z]);keys=list(d.groupby("accepted_key",sort=True).groups)
    assert len(keys)==len(z)==242 and n.sum()==157822
    raw=pd.read_csv(a.source,usecols=["accepted_key","taxon_name"],low_memory=False)
    table=pd.read_csv(S.MAP);assert len(table)==174 and table.species.is_unique
    labs=resolve(raw,keys,dict(zip(table.species,table.scheme+":"+table.section)))
    groups=np.array([("section:"+s) if s!="unmapped" else ("taxon:"+str(i)) for i,s in enumerate(labs)])
    ii,jj=np.triu_indices(242,1);assert len(ii)==29161
    clim=[v[:,:5] for v in z]
    g1=climate_gram(clim,SEEDS[0]);g2=climate_gram(clim,SEEDS[1])
    C1,_,_=normalized(g1);C2,_,_=normalized(g2)
    C,neg,minraw=normalized((g1+g2)/2)
    X=C[ii,jj]
    qa=validate_climate(clim,C)
    qa.update(bank_mean_abs=float(np.mean(abs(C1[ii,jj]-C2[ii,jj]))),bank_max_abs=float(np.max(abs(C1[ii,jj]-C2[ii,jj]))),
              negative_unclipped_entries=neg,minimum_unclipped=minraw)
    qa["numerical_gate_pass"]=bool(qa["rmse"]<=.03 and qa["bank_mean_abs"]<=.03)
    print("CLIMATE_AUDIT",json.dumps(qa),flush=True)
    results=[];overlaps=[];support=[];vectors={}
    for step in STEPS:
        A=[hdr(v[:,5:],step) for v in z]
        support.append(dict(step=step,taxa=len(A),records=int(n.sum()),singletons=int((n==1).sum()),
                            median_hdr_volume=float(np.median([t["n"]*step**3 for t in A])),
                            min_hdr_mass=float(min(t["mass"] for t in A)),max_hdr_mass=float(max(t["mass"] for t in A)),
                            allocated_feature_voxels=int(sum(t["p"].size for t in A))))
        v=np.array([trait_pair(A[i],A[j]) for i,j in zip(ii,jj)])
        assert np.isfinite(v).all() and (v>=0).all() and (v<=1).all()
        vectors[step]=v
        # All taxon pairs, equally weighted. Historical observation-count groups descriptive only.
        cats={"all":np.ones(len(ii),bool),"both_ge40":(n[ii]>=40)&(n[jj]>=40),
              "either_lt40":(n[ii]<40)|(n[jj]<40),"both_singleton":(n[ii]==1)&(n[jj]==1)}
        for subset,mask in cats.items():
            if not mask.any():continue
            metrics={"climate_density_affinity":X,"trait_hdr_jaccard":v[:,0],
                     "trait_density_overlap":v[:,1],"trait_smaller_containment":np.maximum(v[:,2],v[:,3]),
                     "trait_larger_containment":np.minimum(v[:,2],v[:,3])}
            for name,val in metrics.items():overlaps.append(dict(step=step,subset=subset,pairs=int(mask.sum()),metric=name,**summarize(val[mask])))
        for k,metric in enumerate(("trait_hdr_jaccard","trait_density_overlap")):
            for name,grp in (("delete_taxon",np.arange(242)),("delete_modeled_block",groups)):
                results.append(dict(step=step,metric=metric,uncertainty=name,pairs=len(ii),
                                    spearman_descriptive=float(spearmanr(X,v[:,k]).statistic),**jackknife(X,v[:,k],ii,jj,grp)))
        print("PASS trait overlap",step,"all pairs",len(v),"lattice voxels",support[-1]["allocated_feature_voxels"],flush=True)
        del A;gc.collect()
    out=pd.DataFrame(results)
    for _,ix in out.groupby(["step","uncertainty"]).groups.items():
        assert len(ix)==2;out.loc[ix,"holm_p"]=multipletests(out.loc[ix,"p"].fillna(1),method="holm")[1]
    resolutions=[]
    for i,name in enumerate(("trait_hdr_jaccard","trait_density_overlap","direction_a","direction_b")):
        u=vectors[.25][:,i];v=vectors[.5][:,i]
        resolutions.append(dict(metric=name,mean_abs_difference=float(np.mean(abs(u-v))),max_abs_difference=float(np.max(abs(u-v))),correlation=corr(u,v)))
    a.out.mkdir(parents=True,exist_ok=True)
    for name,f in (("associations",out),("overlap_summary",pd.DataFrame(overlaps)),("support",pd.DataFrame(support)),("resolution",pd.DataFrame(resolutions))):
        f.to_csv(a.out/(name+".csv"),index=False)
        print(name.upper()+"_BEGIN\n"+f.to_csv(index=False,float_format="%.10g")+name.upper()+"_END",flush=True)
    receipt=dict(source=prov,climate_audit=qa,all_taxa=242,all_pairs=29161,known_mapped_taxa=int((labs!="unmapped").sum()),
                 modeled_blocks=len(np.unique(groups)),domain_medians_not_same_head=True,
                 climate_metric="normalized_L2_Gaussian_KDE_inner_product_QMC",
                 trait_metrics="95pct_HDR_Jaccard_and_density_min_integral",
                 common_bandwidth=H,hdr_content=Q,feature_space_steps=STEPS,no_geographic_cells=True,
                 inference="conditional_delete_node_or_modeled_block_jackknife_Holm2_not_spatially_calibrated",
                 within_taxon_not_newly_fit=True,part2_unchanged=True,no_raw_exports=True)
    (a.out/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print("RECEIPT",json.dumps(receipt),flush=True)
if __name__=="__main__":main()
