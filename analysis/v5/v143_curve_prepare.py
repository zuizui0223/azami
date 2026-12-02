"""Private prepared curve inputs. Original matching and feature construction retained."""
import json
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v5 import phenotype_continuous_enrichment as n
from analysis.v5 import part2_matched_continuous as r
PRIVATE=Path("work/v143_curve_private")
ROOT=r.ROOT
def save(sp,label,d,gn,gi,center,scale,qq,old=None):
    assert set(("f","p","y","w","blocks"))<=set(d)
    # Preserve endpoint equality and sorted region order, without region coordinates.
    reg=np.unique(np.r_[gn,gi]);gn=np.searchsorted(reg,gn);gi=np.searchsorted(reg,gi)
    x={k:d[k] for k in ("f","p","y","w")}
    x.update(gn=gn,gi=gi,center=center,scale=scale,qq=qq)
    if old is not None:x["old"]=old
    assert all(np.asarray(v).dtype.kind in "fiu" and np.isfinite(v).all() for v in x.values())
    for group in (0,1):
        np.testing.assert_allclose(np.bincount(x["p"][x["y"]==group],
            weights=x["w"][x["y"]==group],minlength=len(gn)),1,atol=1e-10,rtol=0)
    np.savez_compressed(PRIVATE/(sp.split()[-1]+"_"+label+".npz"),**x)

def prepare_range(sp,frame):
    (a,va,ia),(b,vb,ib)=[r.cell_data(frame.loc[frame.range_state==k],1) for k in r.RANGES]
    ca=a[list(r.AXES)].to_numpy();cb=b[list(r.AXES)].to_numpy()
    mean,sd=ca.mean(0),ca.std(0)
    left,right=r.match_one((ca-mean)/sd,(cb-mean)/sd,tuple(range(5)))
    gn,gi=a.block.to_numpy()[left],b.block.to_numpy()[right]
    ac=a["count"].to_numpy()
    center,scale,qq=n.native_reference(va,ia,1/ac[ia],len(a))
    v=np.vstack([va,vb])
    d=n.raw_pairs(v,np.r_[ia,ib+len(a)],np.ones(len(v),bool),left,right+len(a),
        np.r_[ac,b["count"].to_numpy()],center,scale,gn)
    assert len(gn)==(457 if sp.endswith("arvense") else 338)
    save(sp,"range",d,gn,gi,center,scale,qq)

def prepare_novel(sp,definition,native,c,pairs,fn,fi):
    nv,ni,nw=n.joint_records(fn,native,n.COLS,False)
    iv,ii,_=n.joint_records(fi,c,n.COLS,False)
    assert len(nv)==n.EXPECTED[sp][4]
    cuts,lo,hi=n.native_cuts(nv,nw)
    nc,nvalid=n.rank_codes(nv,cuts,lo,hi);assert nvalid.all()
    support=np.bincount(nc,minlength=n.K)>0;assert support.sum()==125
    hist,tot,kept=n.cell_hist(iv,ii,len(c),cuts,lo,hi,support)
    code,valid=n.rank_codes(iv,cuts,lo,hi);valid&=support[code]
    np.testing.assert_array_equal(np.bincount(ii[valid],minlength=len(c)),kept)
    left=np.concatenate([l for l,r in pairs]);right=np.concatenate([r for l,r in pairs])
    g=c.iloc[left].block.to_numpy();np.testing.assert_array_equal(g,c.iloc[right].block.to_numpy())
    old=n.fit(hist[left],hist[right],n.X,np.arange(6))[0]
    np.testing.assert_allclose(old,n.EXPECTED_BETA[(sp,definition)],atol=1e-6,rtol=0)
    center,scale,qq=n.native_reference(nv,ni,nw,len(native))
    d=n.raw_pairs(iv,ii,valid,left,right,kept,center,scale,g)
    save(sp,definition,d,g,g,center,scale,qq,old)

def main():
    PRIVATE.mkdir(parents=True,exist_ok=True)
    auth=r.authority_source((ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str},low_memory=False)
    assert len(wild)==297622
    wild["_cell"]=r.angular_cells(wild.latitude,wild.longitude)
    wild=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).copy()
    land=r.background_mesh(auth)
    wild,land,_=r.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=ROOT/"private/rasters")
    measured=r.load_three_axis(ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[c for c in measured if c!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    wild=wild.dropna(subset=list(r.AXES)).copy();assert len(wild)==144178
    frozen=json.loads(Path("analysis/v4/results/20261021_unified_abcde/S2_TWO_SPECIES_FULL_WCVP_NICHE_VERIFIED_20261021.json").read_text())
    for sp,frame in wild.groupby("taxon_name"):
        prepare_range(sp,frame)
        env,_=n._background_species_audit(auth,land.dropna(subset=list(n.VARIABLES)),sp,land)
        sn=frame.loc[frame.range_state=="native"];si=frame.loc[frame.range_state=="introduced"]
        transform,edges,nat,inv=n._pca_env_2d(env[env._range=="native"],env[env._range=="introduced"],sn,si,return_grid=True)
        assert abs(1-abs(nat-inv).sum()/2-frozen["species"][sp]["PCA_env_background_corrected_Schoener_D"])<1e-5
        fn,fi=n.eligible(sn),n.eligible(si)
        native=n.make_cells(sn,True);full=n.make_cells(si,True);ex=n.EXPECTED[sp]
        assert (len(native),len(full))==ex[:2]
        coords=transform(si)
        uv=np.column_stack([np.searchsorted(e,coords[:,k],side="right")-1 for k,e in enumerate(edges)])
        for k,e in enumerate(edges):uv[coords[:,k]==e[-1],k]=len(e)-2
        inside=np.all((uv>=0)&(uv<np.array([len(e)-1 for e in edges])),axis=1)
        labeled=si.loc[inside].copy()
        labeled["novel"]=(~n._probability_content(nat,.95)[uv[inside,0],uv[inside,1]]).astype(int)
        c=n.make_cells(labeled);c=c.loc[c.novel!=.5].reset_index(drop=True)
        pairs=n.match_cells(c);assert sum(len(l) for l,r in pairs)==ex[2]
        prepare_novel(sp,"native_core95",native,c,pairs,fn,fi)
        hc=n.head_cells(si,transform,edges)[["i","j","u","v"]]
        c=full.merge(hc,on=["i","j"],validate="one_to_one")
        u,v=c.u.to_numpy(),c.v.to_numpy()
        c=c.loc[inv[u,v]>0].reset_index(drop=True);u,v=c.u.to_numpy(),c.v.to_numpy()
        c["novel"]=(inv[u,v]>nat[u,v]).astype(int)
        pairs=n.match_cells(c);assert sum(len(l) for l,r in pairs)==ex[3]
        prepare_novel(sp,"density_surplus",native,c,pairs,fn,fi)
    assert len(list(PRIVATE.glob("*.npz")))==6
    print("Six fixed curve input matrices prepared privately.",flush=True)
if __name__=="__main__":main()
