"""Direct marginal endpoints for Figure 5; same frozen matches, no curve refit."""
from pathlib import Path
import json,sys
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests
from analysis.v5 import part2_matched_continuous as r, phenotype_continuous_enrichment as n
from analysis.v5.phenotype_redistribution import weighted_quantile
from analysis.v5.phenotype_within_species_enrichment import sign_patterns,group_sums

OUT=r.ROOT/"part2_direct_marginal"
SEED=20261201
B=3999
def width(x,w):
    q=weighted_quantile(x,w,[.1,.9])
    return float(q[1]-q[0]),q
def resample_block_weights(a,b,rng):
    # Joint geographic endpoint bootstrap; one draw for a region shared
    # by both ranges, stratified by endpoint membership. Pair weights are
    # products of endpoint multiplicities (one multiplicity for self-loops).
    ids=np.unique(np.r_[a,b])
    ia=np.searchsorted(ids,a);ib=np.searchsorted(ids,b)
    st=np.isin(ids,a).astype(int)+2*np.isin(ids,b).astype(int)
    counts=np.zeros(len(ids),int)
    for k in np.unique(st):
        j=np.flatnonzero(st==k)
        counts[j]=np.bincount(rng.integers(len(j),size=len(j)),minlength=len(j))
    w=counts[ia]*counts[ib]
    w[ia==ib]=counts[ia[ia==ib]]
    return w
def range_width(sp,frame):
    (a,va,ia),(b,vb,ib)=[r.cell_data(frame.loc[frame.range_state==label],1) for label in r.RANGES]
    ca=a[list(r.AXES)].to_numpy();cb=b[list(r.AXES)].to_numpy()
    mu=ca.mean(0);sd=ca.std(0)
    l,h=r.match_one((ca-mu)/sd,(cb-mu)/sd,tuple(range(5)))
    expect=457 if sp.endswith("arvense") else 338
    assert len(l)==len(h)==expect
    gn=a.block.to_numpy()[l];gi=b.block.to_numpy()[h]
    data=[]
    for (c,v,ix),ids in zip(((a,va,ia),(b,vb,ib)),(l,h)):
        mapping=np.full(len(c),-1,int);mapping[ids]=np.arange(len(ids))
        keep=mapping[ix]>=0
        j=r.NAMES.index("chroma")
        val=v[keep,j];w=1/c["count"].to_numpy()[ix[keep]]
        p=mapping[ix[keep]]
        np.testing.assert_allclose(np.bincount(p,weights=w,minlength=expect),1,atol=1e-10)
        data.append((val,w,p))
    def calc(pairweights):
        return [width(v,w*pairweights[p]) for v,w,p in data]
    aa,bb=calc(np.ones(expect));base=bb[0]-aa[0]
    if sp.endswith("vulgare"):
        np.testing.assert_allclose(np.r_[aa[1],bb[1]],[13.42,47.92,12.37,51.87],atol=.015,rtol=0)
    rng=np.random.default_rng(SEED)
    draws=[]
    for i in range(B):
        w=resample_block_weights(gn,gi,rng)
        if w.sum()==0:continue
        x,y=calc(w);draws.append(y[0]-x[0])
    assert len(draws)>=.95*B
    q=np.quantile(draws,[.0125,.025,.5,.975,.9875])
    return dict(species=sp,contrast="range_width",pairs=expect,reference_regions=len(np.unique(gn)),
                comparison_regions=len(np.unique(gi)),reference=aa[0],comparison=bb[0],
                reference_q10=aa[1][0],reference_q90=aa[1][1],comparison_q10=bb[1][0],comparison_q90=bb[1][1],
                difference=base,relative_change=bb[0]/aa[0]-1,
                q0125=q[0],q025=q[1],bootstrap_median=q[2],q975=q[3],q9875=q[4],resamples=len(draws),
                method="joint_endpoint_block_bootstrap_percentile_CI")
def novel_low(sp,sn,si,env):
    tr,edges,nat,inv=n._pca_env_2d(env[env._range=="native"],env[env._range=="introduced"],sn,si,return_grid=True)
    coords=tr(si)
    uv=np.column_stack([np.searchsorted(e,coords[:,k],side="right")-1 for k,e in enumerate(edges)])
    for k,e in enumerate(edges):uv[coords[:,k]==e[-1],k]=len(e)-2
    inside=np.all((uv>=0)&(uv<np.array([len(e)-1 for e in edges])),axis=1)
    lab=si.loc[inside].copy();lab["novel"]=(~n._probability_content(nat,.95)[uv[inside,0],uv[inside,1]]).astype(int)
    c=n.make_cells(lab);c=c.loc[c.novel!=.5].reset_index(drop=True)
    native=n.make_cells(sn,True)
    nv,ni,nw=n.joint_records(n.eligible(sn),native,n.COLS,False)
    iv,ii,_=n.joint_records(n.eligible(si),c,n.COLS,False)
    cuts,lo,hi=n.native_cuts(nv,nw)
    nc,nvalid=n.rank_codes(nv,cuts,lo,hi)
    assert nvalid.all()
    support=np.bincount(nc,minlength=n.K)>0
    assert support.sum()==125
    h,tot,kept=n.cell_hist(iv,ii,len(c),cuts,lo,hi,support)
    pairs=n.match_cells(c)
    left=np.concatenate([l for l,r in pairs]);right=np.concatenate([r for l,r in pairs])
    blocks=c.iloc[left].block.to_numpy()
    np.testing.assert_array_equal(blocks,c.iloc[right].block.to_numpy())
    expect=30 if sp.endswith("arvense") else 146
    assert len(left)==len(right)==expect
    j=n.NAMES.index("chroma")
    low=((np.arange(n.K)//(5**(2-j)))%5)==0
    a=h[left][:,low].sum(1);b=h[right][:,low].sum(1)
    if sp.endswith("vulgare"):
        assert (kept[left].sum(),kept[right].sum())==(2188,2071)
        np.testing.assert_allclose([a.mean(),b.mean()],[.203,.109],atol=.0015,rtol=0)
    else:
        assert (kept[left].sum(),kept[right].sum())==(813,167)
    delta=b-a
    scores=group_sums(delta[:,None],blocks).ravel()
    null=sign_patterns(blocks)@scores/len(left)
    obs=float(delta.mean())
    p=float(np.mean(abs(null)>=abs(obs)-1e-12))
    counts=np.array([(blocks==k).sum() for k in np.unique(blocks)])
    rng=np.random.default_rng(SEED)
    mult=rng.multinomial(len(counts),np.full(len(counts),1/len(counts)),size=B)
    z=(mult@scores)/(mult@counts)
    q=np.quantile(z,[.0125,.025,.5,.975,.9875])
    return dict(species=sp,contrast="novel_low_chroma",pairs=expect,
                reference_regions=len(counts),comparison_regions=len(counts),
                reference=float(a.mean()),comparison=float(b.mean()),difference=obs,
                reference_native_q20=float(cuts[j,0]),reference_records=int(kept[left].sum()),
                comparison_records=int(kept[right].sum()),p=p,permutations=len(null),
                q0125=q[0],q025=q[1],bootstrap_median=q[2],q975=q[3],q9875=q[4],
                resamples=B,method="whole_region_sign_reversal_and_paired_block_bootstrap")
def main():
    OUT.mkdir(parents=True,exist_ok=True)
    auth=r.authority_source((r.ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(r.ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str},low_memory=False)
    assert len(wild)==297622
    wild["_cell"]=r.angular_cells(wild.latitude,wild.longitude)
    wild=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).copy()
    land=r.background_mesh(auth)
    wild,land,_=r.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=r.ROOT/"private/rasters")
    measured=r.load_three_axis(r.ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[c for c in measured if c!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    assert set(wild.taxon_name.unique())==set(r.SPECIES)
    out=[]
    for sp,frame in wild.groupby("taxon_name"):
        f=frame.dropna(subset=list(r.AXES))
        env,_=n._background_species_audit(auth,land.dropna(subset=list(n.VARIABLES)),sp,land)
        out.append(range_width(sp,f))
        out.append(novel_low(sp,f[f.range_state=="native"],f[f.range_state=="introduced"],env))
    d=pd.DataFrame(out)
    assert len(d)==4
    k=d.contrast.eq("novel_low_chroma")
    d.loc[k,"holm2"]=multipletests(d.loc[k,"p"],method="holm")[1]
    d.to_csv(OUT/"direct_marginal.csv",index=False)
    print("All four marginal endpoints calculated; aggregate only.",flush=True)
def selftest():
    rng=np.random.default_rng(19)
    for i in range(20):
        w=resample_block_weights(np.array([1,2,2,3]),np.array([2,3,4,4]),rng)
        assert len(w)==4 and (w>=0).all()
    np.testing.assert_allclose(width(np.arange(10),np.ones(10))[0],8)
    assert len(sign_patterns(np.repeat(np.arange(9),2)))==512
    print("Synthetic marginal endpoints passed")
if __name__=="__main__":
    selftest() if "--self-test" in sys.argv else main()
