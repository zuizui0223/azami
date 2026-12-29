"""One-degree, outcome-independent R2 angle support decomposition.

Original angle values/eligibility and full historical point estimator retained.
No confidence intervals or significance tuning for counterfactual support panels.
All eight new-only eligibility-group subsets are evaluated. Original and final
full arms and both single-update arms must reproduce previously archived betas.
"""
import argparse,itertools,json,math
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v4 import s1_climate_trait_hypervolume as H
from analysis.v5 import part1_v143_v18_regional_covariance as M
from final_bridge import read_final,S1,FIELDS

COLS=["accepted_key","latitude","longitude",*H.AXES,*M.EXTRA]
KEYS=["accepted_key","_latcell","_loncell"]
GROUPS=("chroma_rescue","outline_rescue","both_rescue")
AXES=M.B.AXES

def evaluate_cells(c):
    z,scales=M.standardise_cells(c,M.EXTRA)
    taxa=M.h.eligible_taxa(z);keys=[]
    for t,(k,g) in zip(taxa,z.groupby("accepted_key",sort=True),strict=True):
        assert t["taxon"]==str(k);keys.append(k)
        t["x"]=np.column_stack([t["x"],g[["_z6","_z7"]].to_numpy()])
        t["geo"]=g[["latitude","longitude"]].to_numpy()
    beta,L,sup=M.projection(taxa)
    return beta[:,0],dict(taxa=len(taxa),cells=len(z),records=int(c.n_photos.sum()),**sup),L,taxa,scales

def aggregate(d):
    c,_=M.geo_aggregate(d,1,M.EXTRA)
    return c

def explicit_draws(taxa):
    rng=np.random.default_rng(20261109)
    return [[rng.choice(len(t["x"]),8,replace=False) for t in taxa] for _ in range(24)]

def projection_with_draws(taxa,draws):
    # Exact algebra and climate-pair graph from the historical M.projection.
    # The sole diagnostic variation is to supply the precomputed draw list.
    L=[np.zeros((5,len(t["x"]))) for t in taxa]
    sector=np.array([t["sector"] for t in taxa])
    success=0;pair_counts=[];represented=set()
    for ix in draws:
        x=np.stack([t["x"][p] for t,p in zip(taxa,ix,strict=True)])
        i,j,status=M.climate_pair_indices(x,sector)
        if status!="qualified":continue
        count=len(i)
        degree=np.bincount(np.r_[i,j],minlength=len(taxa))
        success+=1;pair_counts.append(count)
        represented.update(np.flatnonzero(degree).tolist())
        for k,p in enumerate(ix):
            L[k][:,p]+=(x[k]-x[k].mean(0)).T*(degree[k]/(8*count))
    assert success>=M.h.MIN_SUCCESSFUL_DRAWS
    A=sum(s@t["x"] for s,t in zip(L,taxa,strict=True))/success
    A=(A+A.T)/2
    assert np.linalg.cond(A)<1e8
    L=[np.linalg.solve(A,s/success) for s in L]
    np.testing.assert_allclose(sum(s@t["x"] for s,t in zip(L,taxa,strict=True)),np.eye(5),atol=1e-10)
    for s in L:np.testing.assert_allclose(s.sum(1),0,atol=1e-10)
    beta=sum(s@t["y"] for s,t in zip(L,taxa,strict=True))
    return beta[:,0],dict(qualified_draws=success,mean_pairs_per_draw=float(np.mean(pair_counts)),represented_taxa=len(represented))

def sampling_diagnosis(stored,out):
    a=stored["final_all_cells_fixed_core_taxa"]
    b=stored["final_full"]
    ta,tb=a[3],b[3]
    ida=[t["taxon"] for t in ta];idb=[t["taxon"] for t in tb]
    assert len(ida)==62 and len(idb)==63 and set(ida).issubset(idb)
    idxa={k:i for i,k in enumerate(ida)}
    idxb={k:i for i,k in enumerate(idb)}
    # Confirm that all existing taxon cell order/positions match.
    for k in ida:
        np.testing.assert_array_equal(ta[idxa[k]]["geo"],tb[idxb[k]]["geo"])
        assert len(ta[idxa[k]]["x"])==len(tb[idxb[k]]["x"])
    da,db=explicit_draws(ta),explicit_draws(tb)
    aa,sa=projection_with_draws(ta,da);bb,sb=projection_with_draws(tb,db)
    np.testing.assert_allclose(aa,a[0],atol=1e-12)
    np.testing.assert_allclose(bb,b[0],atol=1e-12)
    # Use all-63 scaling for the existing 62 taxa, with their old draw lists.
    scaled=[tb[idxb[k]] for k in ida]
    scales,ss=projection_with_draws(scaled,da)
    # Preserve all existing taxa's EXACT 24 draw lists; added taxon uses the
    # exact draw list it receives under the actual sorted 63-taxon model.
    mixed=[[da[r][idxa[k]] if k in idxa else db[r][idxb[k]] for k in idb] for r in range(24)]
    added,sd=projection_with_draws(tb,mixed)
    changed=sum(not np.array_equal(np.sort(da[r][idxa[k]]),np.sort(db[r][idxb[k]])) for r in range(24) for k in ida)
    stats=[("62_taxa_original_scaling_and_draws",aa,sa),
           ("62_taxa_using_63_taxa_scaling_fixed_draws",scales,ss),
           ("63_taxa_preserving_existing_draws",added,sd),
           ("63_taxa_actual_sorted_original_workflow",bb,sb)]
    rows=[]
    for i,(stage,vec,meta) in enumerate(stats):
        prev=stats[max(0,i-1)][1]
        for axis,x,dx in zip(AXES,vec,vec-prev,strict=True):
            rows.append(dict(stage=stage,axis=axis,beta=float(x),delta_beta=float(dx),**meta))
    pd.DataFrame(rows).to_csv(out/"sampling_decomposition.csv",index=False)
    (out/"sampling_receipt.json").write_text(json.dumps(dict(
        existing_taxon_draws_compared=24*len(ida),
        existing_taxon_draw_cell_sets_changed=changed,
        new_taxon_position_in_sorted_order=int(next(i for i,k in enumerate(idb) if k not in idxa))+1,
        original_estimator_reproduction_pass=True,
        new_taxon_kept_actual_draws=True,diagnostic_only=True),indent=2))

def main(source,receipt,new,out):
    out.mkdir(parents=True,exist_ok=False)
    old,_=M.load_source(source,receipt,M.EXTRA)
    raw=pd.read_csv(source,usecols=[*H._required_cols(),*M.EXTRA,"taxon_name"],dtype={"obs_id":str},low_memory=False)
    assert len(raw)==H.SOURCE_N and raw.obs_id.is_unique and raw.obs_id.notna().all()
    pd.testing.assert_frame_equal(old,raw.loc[old.index,old.columns])
    v=read_final(new).set_index("obs_id").reindex(raw.obs_id.to_numpy()).set_index(raw.index)
    base=np.isfinite(raw[list(H.CLIMATE+M.EXTRA)+["latitude","longitude"]].to_numpy(float)).all(axis=1)
    angle=base&raw[S1[0]+"__eligible"].fillna(False).eq(True)&raw[S1[0]].between(0,180)
    valid_old=lambda k: np.isfinite(raw[S1[k]])&raw[S1[k]+"__eligible"].fillna(False).eq(True)
    valid_new=lambda k: np.isfinite(v[FIELDS[k]])
    oc,oo=valid_old(1),valid_old(2);nc,no=valid_new(1),valid_new(2)
    masks={"original_full":angle&oc&oo,"chroma_only":angle&nc&oo,
           "outline_only":angle&oc&no,"final_full":angle&nc&no}
    o,bc,bo,f=[masks[k] for k in ("original_full","chroma_only","outline_only","final_full")]
    np.testing.assert_array_equal(raw.index[o].to_numpy(),old.index.to_numpy())
    assert tuple(int(m.sum()) for m in masks.values())==(157822,150731,154821,158607)
    common=o&f;new_only=f&~o
    groups=[new_only&bc,new_only&bo,new_only&~bc&~bo]
    assert not (groups[0]&groups[1]).any()
    assert int(common.sum())==149022 and sum(int(g.sum()) for g in groups)==int(new_only.sum())==9585
    overlap=angle&v[FIELDS[0]].notna()
    np.testing.assert_allclose(raw.loc[overlap,S1[0]],v.loc[overlap,FIELDS[0]],atol=1e-10,rtol=0)
    group_rows=[]
    for name,m in [("common",common),("old_only",o&~f),*zip(GROUPS,groups),("chroma_only_new_not_final",bc&~o&~f),("outline_only_new_not_final",bo&~o&~f)]:
        group_rows.append(dict(group=name,records=int(m.sum()),taxa=int(raw.loc[m,"accepted_key"].nunique()),
            angle_median=float(raw.loc[m,S1[0]].median()),annual_rain_median=float(raw.loc[m,H.CLIMATE[0]].median())))
    pd.DataFrame(group_rows).to_csv(out/"eligibility_groups.csv",index=False)

    # No changes of non-measurements. Other traits only supply the finite
    # placeholders required by the historical multivariate aggregation;
    # the angle projection, climate scaling and angle scaling do not use
    # chroma/outline values. The four primary arms use their exact values.
    def frame(arm):
        d=raw.loc[masks[arm],COLS].copy()
        for k in {"original_full":(),"chroma_only":(1,),"outline_only":(2,),"final_full":(1,2)}[arm]:
            d[S1[k]]=v.loc[d.index,FIELDS[k]].to_numpy()
        assert np.isfinite(d[list(H.AXES+M.EXTRA)]).all().all()
        return d

    prior=pd.read_csv(Path(__file__).parent/"measurement_factorial_1deg/r2_measurement_factorial_1deg.csv").query('trait=="angle"')
    rows=[];stored={}
    def record(name,c,source_n=None):
        b,s,L,t,sc=evaluate_cells(c)
        for a,x in zip(AXES,b,strict=True):
            rows.append(dict(panel=name,axis=a,beta=float(x),eligible_source_records=source_n,**s))
        stored[name]=(b,s,L,t,sc,c)
        print(name,s,flush=True)
        return b
    for arm in masks:
        d=frame(arm);b=record(arm,aggregate(d),len(d))
        q=prior[prior.cohort.eq(arm)].set_index("axis").loc[list(AXES)]
        np.testing.assert_allclose(b,q.beta,atol=1e-10,rtol=1e-9)
        assert stored[arm][1]["taxa"]==int(q.taxa.iloc[0])
        assert stored[arm][1]["cells"]==int(q.cells.iloc[0])
    # Shared-core + ALL subsets of new-only groups; no post-result selection.
    core=frame("original_full").loc[raw.index[common]].copy()
    nf=frame("final_full")
    add=[nf.loc[raw.index[g]].copy() for g in groups]
    subset={}
    for bits in range(8):
        d=pd.concat([core,*[add[i] for i in range(3) if bits&(1<<i)]],axis=0).sort_index()
        assert d.index.is_unique
        subset[bits]=record("core_plus_"+str(bits),aggregate(d),len(d))
    np.testing.assert_allclose(subset[7],stored["final_full"][0],atol=1e-10,rtol=1e-9)
    # Exact descriptive Shapley decomposition of the change due to additions.
    sh=np.zeros((3,5))
    for perm in itertools.permutations(range(3)):
        bits=0
        for i in perm:
            b2=bits|(1<<i)
            sh[i]+=subset[b2]-subset[bits]
            bits=b2
    sh/=math.factorial(3)
    np.testing.assert_allclose(sh.sum(axis=0),subset[7]-subset[0],atol=1e-12)
    pd.DataFrame([dict(group=g,axis=a,delta_beta=float(sh[i,j]))
                  for i,g in enumerate(GROUPS) for j,a in enumerate(AXES)]).to_csv(out/"addition_shapley.csv",index=False)
    # Fixed common cell/taxon support: separate angle-cell medians, climate
    # medians/scaling, newly available cells, and newly qualifying taxa.
    core_b,core_s,core_L,core_t,core_sc,core_c=stored["core_plus_0"]
    f_c=stored["final_full"][5]
    old_keys=pd.MultiIndex.from_frame(core_c[KEYS])
    fidx=f_c.set_index(KEYS)
    assert old_keys.isin(fidx.index).all()
    fixed=fidx.loc[old_keys].reset_index()
    np.testing.assert_array_equal(fixed[KEYS].to_numpy(),core_c[KEYS].to_numpy())
    mu=core_sc["global_mean"][S1[0]];sd=core_sc["global_sd"][S1[0]]
    new_y=[(g[S1[0]].to_numpy(float)-mu)/sd for _,g in fixed.groupby("accepted_key",sort=True)]
    b_fixed_y=sum(L@y for L,y in zip(core_L,new_y,strict=True))
    b_fixed=record("final_medians_fixed_core_cells",fixed)
    core_taxa=set(core_c.accepted_key.unique())
    same_taxa=f_c[f_c.accepted_key.isin(core_taxa)].copy()
    b_same_taxa=record("final_all_cells_fixed_core_taxa",same_taxa)
    b_all=stored["final_full"][0]
    steps=[("old_full",stored["original_full"][0]),("common_core",core_b),
           ("new_angle_medians_fixed_original_projection_and_scale",b_fixed_y),
           ("new_climate_medians_and_scales_fixed_core_cells",b_fixed),
           ("add_cells_within_core_taxa",b_same_taxa),("add_newly_qualified_taxa",b_all)]
    desc=[]
    for idx,(stage,b) in enumerate(steps):
        prev=steps[max(idx-1,0)][1]
        for a,x,dx in zip(AXES,b,b-prev,strict=True):
            desc.append(dict(stage=stage,axis=a,beta=float(x),delta_beta=float(dx)))
    pd.DataFrame(desc).to_csv(out/"step_decomposition.csv",index=False)
    sampling_diagnosis(stored,out)
    pd.DataFrame(rows).to_csv(out/"point_estimates.csv",index=False)
    (out/"receipt.json").write_text(json.dumps(dict(native_records=len(raw),grain_degrees=1,
        original_workflow_unchanged=True,historical_four_arms_reproduced=True,
        angle_value_flags_unchanged=True,all_8_addition_subsets=True,
        old_common_qualified_taxa=core_s["taxa"],old_common_qualified_cells=core_s["cells"],
        final_fixed_core_taxa_cells=len(same_taxa),final_qualified_taxa=stored["final_full"][1]["taxa"],
        final_qualified_cells=stored["final_full"][1]["cells"],
        newly_qualified_taxa=len(set(f_c.accepted_key)-core_taxa),no_new_p_values=True),indent=2))
    print("PASS historical 1-degree angle estimator; all support decompositions complete",flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("source","receipt","new","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();main(a.source,a.receipt,a.new,a.out)
