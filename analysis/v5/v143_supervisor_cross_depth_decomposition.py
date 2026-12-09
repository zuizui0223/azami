"""Descriptive depth accounting, same original 1-degree native cohort.
No new hypothesis test. All outputs aggregate.
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from analysis.v5 import v143_supervisor_result1_depth as d
OUT=Path("work/submission/supervisor_cross_depth_decomposition")

def full_group(t,u,ia,ib):
    v,m,a=d.stats(t,u,ia,ib,False)
    if v is None:return None
    # Additional descriptive means, calculated in bounded memory.
    sy=sa=0.
    for lo in range(0,len(ia),128):
        ix=ia[lo:lo+128]
        y=cdist(t["y"][ix],u["y"][ib])
        mask=cdist(t["x"][ix],u["x"][ib])<=d.THRESH
        sy+=y.sum();sa+=y[mask].sum()
    mean=sy/m;analog=sa/a
    np.testing.assert_allclose(mean-analog,v[18],atol=1e-8,rtol=1e-8)
    return v,m,a,mean,analog

def row(label,v,n,group_draws):
    return dict(stage=label,distinct_groups=n,group_draws=group_draws,**d.base_result(v))

def main():
    d.selftest()
    OUT.mkdir(parents=True,exist_ok=True)
    frame=d.recover_native()
    cells,_=d.geo_aggregate(frame,1,d.EXTRA)
    z,_=d.standardise_cells(cells,d.EXTRA)
    taxa=d.h.eligible_taxa(z)
    assert (len(taxa),len(cells),int(cells.n_photos.sum()))==d.EXPECTED[1]
    for t,(key,g) in zip(taxa,z.groupby("accepted_key",sort=True),strict=True):
        assert t["taxon"]==str(key)
        t["x"]=np.column_stack([t["x"],g[["_z6","_z7"]].to_numpy()])
        t["geo"]=g[["latitude","longitude"]].to_numpy()
    n=[len(t["x"]) for t in taxa];k=len(taxa)
    cross=[(i,j) for i in range(k) for j in range(i+1,k) if taxa[i]["sector"]!=taxa[j]["sector"]]
    rng=np.random.default_rng(20261109)
    old=[];oldmom=[];oldpair=oldanalog=0
    for _ in range(d.DRAWS):
        ids=[rng.choice(nn,8,replace=False) for nn in n]
        g,qualified=d.draw_groups(taxa,ids,cross,False)
        assert qualified
        rr=g["cross_taxon"]
        old.append([(i,j) for i,j,*_ in rr])
        oldmom.append(np.stack([v for i,j,v,m,a in rr]).mean(0))
        oldpair+=sum(m for i,j,v,m,a in rr);oldanalog+=sum(a for i,j,v,m,a in rr)
    union=set(ij for group in old for ij in group)
    assert (len(union),sum(map(len,old)),oldpair,oldanalog)==(296,2582,165248,22041)
    print("Original group-draw roster reproduced.",flush=True)
    full={}
    for i,j in cross:
        v=full_group(taxa[i],taxa[j],np.arange(n[i]),np.arange(n[j]))
        if v is not None:full[i,j]=v
    assert union<=set(full)
    new=set(full)-union
    assert (len(full),len(new),sum(v[1] for v in full.values()),sum(v[2] for v in full.values()))==(469,173,10366592,314411)
    A=np.mean(oldmom,axis=0)
    B=np.mean([np.mean([full[ij][0] for ij in group],axis=0) for group in old],axis=0)
    C=np.mean([full[ij][0] for ij in sorted(union)],axis=0)
    D=np.mean([v[0] for v in full.values()],axis=0)
    rows=[row("A_original_8",A,296,2582),row("B_full_cells_original_draw_weights",B,296,2582),
          row("C_full_cells_old_union_equal_weights",C,296,296),row("D_full_cells_all_pairs",D,469,469)]
    for a,ref in [(rows[0],[.0304851320465808,.0347100219854262,.8666381322886219,10.407497994643371]),
                  (rows[-1],[-.0672175393630628,-.0587291492358925,.9598455942610692,285.44831778528766])]:
        np.testing.assert_allclose([a["original_observed"],a["adjusted_original_scale"],a["mean_nonanalogue_fraction"],a["mean_inverse_analogue_fraction"]],ref,atol=1e-8,rtol=1e-8)
    for i,a in enumerate(rows):
        for v in ("original_observed","adjusted_original_scale"):
            a["change_in_"+v]=a[v]-rows[i-1][v] if i else 0.
    desc=[]
    for label,keys in [("previously_represented",union),("newly_eligible",new),("all",set(full))]:
        vs=[full[ij] for ij in sorted(keys)]
        desc.append(dict(group=label,pairs=len(vs),informative_taxa=len(set(i for ij in keys for i in ij)),
            all_cell_pairs=sum(v[1] for v in vs),analogue_cell_pairs=sum(v[2] for v in vs),
            mean_analogue_fraction=float(np.mean([v[2]/v[1] for v in vs])),
            mean_all_trait_distance=float(np.mean([v[3] for v in vs])),
            mean_analogue_trait_distance=float(np.mean([v[4] for v in vs])),
            raw_T=float(np.mean([v[0][18] for v in vs]))))
    np.testing.assert_allclose(sum(v["pairs"]*v["raw_T"] for v in desc[:2])/469,rows[-1]["original_observed"],atol=1e-10)
    # Both directions of the same contrast; descriptive, not pair-level significance.
    directions=[]
    for label,keys in [("previously_represented",union),("newly_eligible",new),("all",set(full))]:
        v=np.array([full[ij][0] for ij in sorted(keys)])
        for scale,t in [("raw_T",v[:,18]),
                        ("common_geography_adjusted_T",v[:,18]-rows[-1]["geo_linear"]*v[:,19]-rows[-1]["geo_quadratic"]*v[:,20])]:
            # Fixed numerical zero tolerance, not an ecological effect threshold.
            pos=t>1e-10;neg=t< -1e-10;zero=~(pos|neg)
            directions.append(dict(group=label,scale=scale,pairs=len(t),positive=int(pos.sum()),
                negative=int(neg.sum()),zero=int(zero.sum()),mean=float(t.mean()),
                median=float(np.median(t)),q25=float(np.quantile(t,.25)),q75=float(np.quantile(t,.75)),
                positive_contribution=float(np.maximum(t,0).mean()),
                negative_contribution=float(np.minimum(t,0).mean())))
    np.testing.assert_allclose(directions[-1]["mean"],rows[-1]["adjusted_original_scale"],atol=1e-8)
    for a in desc:np.testing.assert_allclose(a["mean_all_trait_distance"]-a["mean_analogue_trait_distance"],a["raw_T"],atol=1e-10)
    for v in ("original_observed","adjusted_original_scale"):
        np.testing.assert_allclose(sum(a["change_in_"+v] for a in rows),rows[-1][v]-rows[0][v],atol=1e-10)
    pd.DataFrame(rows).to_csv(OUT/"stage_decomposition.csv",index=False)
    pd.DataFrame(desc).to_csv(OUT/"group_composition.csv",index=False)
    pd.DataFrame(directions).to_csv(OUT/"contrast_directions.csv",index=False)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="CROSS_DEPTH_DECOMPOSITION_COMPLETE",
        original_8_and_full_point_estimates_replayed=True,original_group_counts_replayed=True,
        source_records=len(frame),source_rows_exported=0,grain=1,scope="cross_taxon",
        interpretation="Descriptive, order-dependent decomposition; no new tests or causal attribution."),indent=2)+"\n")
    print("Descriptive stages complete.",flush=True)
if __name__=="__main__":main()
