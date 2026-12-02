"""Private preparation for exact direct-marginal replay. No cell records exported."""
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v5 import part2_matched_continuous as r, phenotype_continuous_enrichment as n
PRIVATE=Path("work/v143_part2_marginal_private")

def prepare_range(sp,frame):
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
    # Preserve sorted endpoint membership/order but remove original geographic IDs.
    region=np.unique(np.r_[gn,gi])
    gn=np.searchsorted(region,gn);gi=np.searchsorted(region,gi)
    arrays={"gn":gn,"gi":gi}
    for k,(v,w,p) in enumerate(data):
        arrays.update({f"v{k}":v,f"w{k}":w,f"p{k}":p})
    np.savez_compressed(PRIVATE/(sp.split()[-1]+"_range.npz"),**arrays)
    print(sp,"range matched input",expect,flush=True)

def prepare_novel(sp,sn,si,env):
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
    # Store only paired marginal proportions and ordered regional membership.
    blocks=np.searchsorted(np.unique(blocks),blocks)
    np.savez_compressed(PRIVATE/(sp.split()[-1]+"_novel.npz"),
        a=a,b=b,blocks=blocks,native_q20=np.float64(cuts[j,0]),
        reference_records=np.int64(kept[left].sum()),
        comparison_records=np.int64(kept[right].sum()))
    print(sp,"novel matched input",expect,flush=True)

def main():
    PRIVATE.mkdir(parents=True,exist_ok=True)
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
    for sp,frame in wild.groupby("taxon_name"):
        f=frame.dropna(subset=list(r.AXES))
        env,_=n._background_species_audit(auth,land.dropna(subset=list(n.VARIABLES)),sp,land)
        prepare_range(sp,f)
        prepare_novel(sp,f[f.range_state=="native"],f[f.range_state=="introduced"],env)
    assert len(list(PRIVATE.glob("*.npz")))==4
if __name__=="__main__":main()
