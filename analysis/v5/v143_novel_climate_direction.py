"""Supervisor's starred question: opposite directions of novel climate.
Frozen V14.3 source, native PCA-env core, original geographic pairs and R4 tail.
No rematching, no change to R3/R4, no protected row-level export.
"""
from pathlib import Path
from itertools import product
import json, sys
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from statsmodels.stats.multitest import multipletests
from analysis.v5.v143_dryseason_bridge_part2 import r,n,make_joint_cells,EXPECT
from analysis.v5.novel_head_overlap import T

OUT=r.ROOT/"novel_climate_direction"
GROUPS=("PC1_negative","PC1_positive","PC2_negative","PC2_positive","mixed")
PRIMARY=("PC1_negative","PC1_positive")
B=3999
SEED=20261208
MIN_PAIRS=20
MIN_BLOCKS=8
MIN_DESC=5
MIN_DESC_BLOCKS=3

def direction_bins(uv,edges,core):
    """Nearest native-core grid center in original PC coordinates.
    Resolve nearest-center ties by fixed row-major order, axis ties as PC1.
    """
    centers=[(e[1:]+e[:-1])/2 for e in edges]
    core_ij=np.argwhere(core)
    unique,back=np.unique(uv,axis=0,return_inverse=True)
    def xy(a):
        return np.column_stack([centers[0][a[:,0]],centers[1][a[:,1]]])
    p=xy(unique);q=xy(core_ij)
    nearest=np.argmin(cdist(p,q),axis=1)
    d=p-q[nearest]
    assert np.all(np.max(abs(d),axis=1)>0)
    axis=np.argmax(abs(d),axis=1)
    sign=d[np.arange(len(d)),axis]>0
    label=np.asarray(GROUPS)[2*axis+sign.astype(int)]
    return label[back]

def classified(sn,si,env):
    tr,edges,nat,inv=n._pca_env_2d(env[env._range=="native"],env[env._range=="introduced"],sn,si,return_grid=True)
    core=n._probability_content(nat,.95)
    coords=tr(si)
    uv=np.column_stack([np.searchsorted(e,coords[:,j],side="right")-1 for j,e in enumerate(edges)])
    for j,e in enumerate(edges):uv[coords[:,j]==e[-1],j]=len(e)-2
    inside=np.all((uv>=0)&(uv<np.array([len(e)-1 for e in edges])),axis=1)
    lab=si.loc[inside].copy()
    bins=uv[inside]
    outside=~core[bins[:,0],bins[:,1]]
    lab["novel"]=outside.astype(int)
    lab["direction"]="inside"
    lab.loc[outside,"direction"]=direction_bins(bins[outside],edges,core)
    c=n.make_cells(lab)
    cc=make_joint_cells(lab)
    pd.testing.assert_frame_equal(c[["i","j",*T]].reset_index(drop=True),cc[["i","j",*T]].reset_index(drop=True))
    c=c.merge(cc[["i","j",*n.VARIABLES]],on=["i","j"],validate="one_to_one",sort=False)
    c=c.loc[c.novel!=.5].reset_index(drop=True)
    # Direction is the strict majority among outside-core records contributing
    # to the original complete-head cell median; no trait values enter direction.
    d=lab.loc[(lab.novel==1)&lab[T[0]].between(0,180)].dropna(subset=T).copy()
    d["i"]=np.minimum(179,np.floor(d.latitude+90)).astype(int)
    d["j"]=np.floor((d.longitude+180)%360).astype(int)
    counts=d.groupby(["i","j","direction"]).size().unstack(fill_value=0).reindex(columns=GROUPS[:4],fill_value=0)
    majority=counts.idxmax(axis=1).where(counts.max(axis=1)>counts.sum(axis=1)/2,"mixed")
    c=c.merge(majority.rename("direction").reset_index(),on=["i","j"],how="left",validate="one_to_one",sort=False)
    c.loc[c.novel==0,"direction"]="inside"
    assert c.loc[c.novel==1,"direction"].isin(GROUPS).all()
    return c

def block_stats(delta,g,min_pairs=MIN_PAIRS):
    delta=np.asarray(delta,float);g=np.asarray(g)
    assert len(delta)==len(g) and np.isfinite(delta).all()
    ids=np.unique(g);k=len(ids)
    result=dict(pairs=len(g),blocks=k,status="limited_support")
    if len(g)<MIN_DESC or k<MIN_DESC_BLOCKS:return result
    ns=np.array([(g==i).sum() for i in ids]);s=np.array([delta[g==i].sum() for i in ids])
    w=np.random.default_rng(SEED).multinomial(k,np.full(k,1/k),size=B)
    q=np.quantile((w@s)/(w@ns),[.025,.975])
    result.update(difference_pp=float(delta.mean()),region_equal_pp=float(np.mean(s/ns)),
                  pointwise_lo=float(q[0]),pointwise_hi=float(q[1]),status="descriptive")
    if len(g)>=min_pairs and MIN_BLOCKS<=k<=15:
        flips=np.array(list(product([1.,-1.],repeat=k)))
        null=flips@s/len(g)
        result.update(p=float(np.mean(abs(null)>=abs(delta.mean())-1e-12)),
                      permutations=len(null),status="tested_exploratory")
    return result

def summarize(sp,c,left,right,h,kept,out):
    group=c.iloc[right].direction.to_numpy()
    block=c.iloc[right].block.to_numpy()
    np.testing.assert_array_equal(block,c.iloc[left].block.to_numpy())
    assert np.isin(group,GROUPS).all()
    axes=list(n.VARIABLES)+list(T)
    index=n.NAMES.index("chroma")
    low=((np.arange(n.K)//(5**(2-index)))%5)==0
    aa=h[left][:,low].sum(1)*100;bb=h[right][:,low].sum(1)*100
    delta=bb-aa
    contributions=0.
    for label in ("all",)+GROUPS:
        m=np.ones(len(left),bool) if label=="all" else group==label
        a,b=left[m],right[m]
        g=block[m]
        total=c.loc[c.novel==1]
        if label!="all":total=total.loc[total.direction==label]
        desc=len(a)>=MIN_DESC and len(np.unique(g))>=MIN_DESC_BLOCKS
        out["counts"].append(dict(species=sp,direction=label,novel_cells=len(total),novel_blocks=total.block.nunique(),
             matched_pairs=len(a),matched_blocks=len(np.unique(g)),status="descriptive" if desc else "limited_support"))
        if label!="all":contributions+=delta[m].sum()
        for name in axes:
            x=c.iloc[a][name].to_numpy(float);y=c.iloc[b][name].to_numpy(float)
            row=dict(species=sp,direction=label,axis=name,pairs=len(a),blocks=len(np.unique(g)))
            if desc:row.update(analogous_mean=float(x.mean()),novel_mean=float(y.mean()),
                analogous_median=float(np.median(x)),novel_median=float(np.median(y)),
                paired_difference=float((y-x).mean()))
            out["profiles"].append(row)
        for j,name in enumerate(n.NAMES):
            ranks=(np.arange(n.K)//(5**(2-j)))%5
            for tail,k in (("lower20",0),("upper20",4)):
                u=h[a][:,ranks==k].sum(1)*100;v=h[b][:,ranks==k].sum(1)*100
                row=dict(species=sp,direction=label,trait=name,tail=tail,pairs=len(a),blocks=len(np.unique(g)))
                if desc:row.update(analogous_pct=float(u.mean()),novel_pct=float(v.mean()),difference_pp=float((v-u).mean()))
                out["tails"].append(row)
    np.testing.assert_allclose(contributions,delta.sum(),atol=1e-9)
    # The supervisor specifically singled out CV. All three focal tests remain
    # in the Holm family even when insufficient support prevents estimation.
    if not sp.endswith("vulgare"):return
    rows=[]
    for label in PRIMARY:
        m=group==label
        row=block_stats(delta[m],block[m])
        rows.append(dict(species=sp,contrast=label,estimand="pair_equal_novel_minus_analogous",**row))
    # Compare directions directly only within blocks having BOTH directions.
    common=np.intersect1d(block[group==PRIMARY[0]],block[group==PRIMARY[1]])
    pneg=np.isin(block,common)&(group==PRIMARY[0])
    ppos=np.isin(block,common)&(group==PRIMARY[1])
    diff=np.array([delta[(block==g)&(group==PRIMARY[1])].mean()-delta[(block==g)&(group==PRIMARY[0])].mean() for g in common])
    row=block_stats(diff,common,min_pairs=MIN_BLOCKS)
    if min(pneg.sum(),ppos.sum())<MIN_PAIRS:
        row.pop("p",None);row.pop("permutations",None)
        if row["status"]=="tested_exploratory":row["status"]="descriptive"
    rows.append(dict(species=sp,contrast="PC1_positive_minus_negative",
        estimand="within_common_block_difference_of_pair_differences_region_equal",
        negative_pairs=int(pneg.sum()),positive_pairs=int(ppos.sum()),**row))
    adjusted=multipletests([row.get("p",1.) for row in rows],method="holm")[1]
    for row,p in zip(rows,adjusted):
        if "p" in row:row["holm3"]=float(p)
    out["tests"].extend(rows)

def main():
    selftest()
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
    wild=wild.dropna(subset=list(r.AXES)).copy();assert len(wild)==144178
    old=pd.read_csv("manuscripts/v5_two_part_20261126/part2_direct_marginal_20261201.csv")
    out={k:[] for k in ("counts","profiles","tails","tests","replay")}
    for sp,f in wild.groupby("taxon_name"):
        sn,si=[f[f.range_state==key] for key in r.RANGES]
        env,_=n._background_species_audit(auth,land.dropna(subset=list(n.VARIABLES)),sp,land)
        native=make_joint_cells(sn);full=make_joint_cells(si);c=classified(sn,si,env)
        ex=EXPECT[sp]
        assert (len(native),len(full))==ex[:2]
        assert int((c.novel==1).sum())==(30 if sp.endswith("arvense") else 190)
        pairs=n.match_cells(c);l=np.concatenate([a for a,b in pairs]);u=np.concatenate([b for a,b in pairs])
        assert (len(l),len(pairs))==ex[2:4]
        nv,ni,nw=n.joint_records(n.eligible(sn),native,n.COLS,False)
        iv,ii,_=n.joint_records(n.eligible(si),c,n.COLS,False)
        cuts,lo,hi=n.native_cuts(nv,nw)
        nc,ok=n.rank_codes(nv,cuts,lo,hi);assert ok.all()
        support=np.bincount(nc,minlength=n.K)>0;assert support.sum()==125
        h,_,kept=n.cell_hist(iv,ii,len(c),cuts,lo,hi,support)
        assert (kept[l].sum(),kept[u].sum())==ex[4:]
        assert np.isfinite(h[np.r_[l,u]]).all()
        j=n.NAMES.index("chroma");low=((np.arange(n.K)//(5**(2-j)))%5)==0
        a=h[l][:,low].sum(1);b=h[u][:,low].sum(1)
        original=old[(old.species==sp)&(old.contrast=="novel_low_chroma")]
        assert len(original)==1
        np.testing.assert_allclose([a.mean(),b.mean(),(b-a).mean()],original[["reference","comparison","difference"]].iloc[0].to_numpy(float),rtol=1e-8,atol=1e-10)
        out["replay"].append(dict(species=sp,pairs=len(l),regions=len(pairs),analogous=float(a.mean()),novel=float(b.mean()),difference=float((b-a).mean()),replay_pass=True))
        summarize(sp,c,l,u,h,kept,out)
        print(sp,"original R4 replay passed; directional summaries complete",flush=True)
    assert [len(out[k]) for k in ("counts","profiles","tails","tests","replay")]==[12,96,72,3,2]
    for key,rows in out.items():pd.DataFrame(rows).to_csv(OUT/(key+".csv"),index=False)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="NOVEL_CLIMATE_DIRECTION_COMPLETE",original_r4_replayed=True,
        direction="nearest native core grid center; dominant absolute displacement in original PC coordinates; majority of eligible outside-core records per cell; mixed if no strict majority",
        min_pairs=MIN_PAIRS,min_blocks=MIN_BLOCKS,bootstrap_draws=B,holm_family=3,
        scope="CV primary; CA and other endpoints descriptive; fixed post-result exploratory direction comparison, conditional on observed matching and sign symmetry; not causal, not selection; no private rows or IDs"),indent=2)+"\n")

def selftest():
    core=np.zeros((5,5),bool);core[2,2]=True
    edges=[np.arange(6,dtype=float)]*2
    uv=np.array([[0,2],[4,2],[2,0],[2,4],[4,4]])
    assert direction_bins(uv,edges,core).tolist()==[GROUPS[0],GROUPS[1],GROUPS[2],GROUPS[3],GROUPS[1]]
    g=np.repeat(np.arange(9),3);d=np.ones(len(g))*-10
    z=block_stats(d,g);assert z["status"]=="tested_exploratory" and z["p"]==2/512
    assert block_stats(d[:2],g[:2])["status"]=="limited_support"
    assert block_stats(d[:15],g[:15])["status"]=="descriptive"
    print("Synthetic direction and inference checks passed",flush=True)

if __name__=="__main__":
    selftest() if "--self-test" in sys.argv else main()
