"""Fixed original 146 matched CV pairs: continuous chroma redistribution.
Post-result exploratory diagnostic, not selection or independent replication.
Only aggregate outputs; no record, cell, pair or region identifiers leave the job.
"""
import json
from itertools import product
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import ndtr
from statsmodels.stats.multitest import multipletests
import statsmodels.api as sm
from analysis.v5 import phenotype_water_interaction as w
from analysis.v5.expansion_consistency import mass_rank
from analysis.v5.phenotype_redistribution import cellkeys

ROOT=w.ROOT
OUT=ROOT/"supervisor_paired_chroma_direction"
SP="Cirsium vulgare"
AXES=list(w.VARIABLES)
SEED=20261207
BOOT=3999

def superiority(a,b):
    """Equal weight within each cell, positive means novel shifted higher."""
    a=np.sort(np.asarray(a,float))
    b=np.asarray(b,float)
    if min(len(a),len(b))==0:raise ValueError("empty cell")
    l=np.searchsorted(a,b,side="left")
    r=np.searchsorted(a,b,side="right")
    return float(100*(np.mean((l+r)/(2*len(a)))-.5))

def smooth_score(a,b,bw):
    # Same Gaussian bandwidth convention as the archived empirical curves.
    return float(100*(ndtr((np.asarray(b)[:,None]-np.asarray(a)[None,:])/(np.sqrt(2)*bw)).mean()-.5))

def within(x,g):
    x=np.asarray(x,float).copy()
    for r in np.unique(g):
        m=g==r
        x[m]-=x[m].mean(axis=0)
    return x

def block_summary(y,g):
    ids,gi=np.unique(g,return_inverse=True)
    n=np.bincount(gi);s=np.bincount(gi,weights=y)
    rng=np.random.default_rng(SEED)
    b=rng.multinomial(len(ids),np.full(len(ids),1/len(ids)),size=BOOT)
    q=np.quantile((b@s)/(b@n),[.025,.975])
    return dict(pairs=len(y),regions=len(ids),mean=float(y.mean()),lo=float(q[0]),hi=float(q[1]),
        positive_pairs=int((y>0).sum()),positive_regions=int((s>0).sum()),
        equal_region_mean=float(np.mean(s/n)),median=float(np.median(y)))

def regression(X,y,g,names):
    X=np.asarray(X,float)
    y=np.asarray(y,float);g=np.asarray(g)
    Z=within(X,g);Y=within(y,g)
    valid=np.linalg.norm(Z,axis=1)>1e-12
    ids=np.unique(g[valid])
    if len(ids)<8 or len(y)<25 or np.linalg.matrix_rank(Z)<Z.shape[1]:
        return [dict(term=n,status="insufficient_support",p_score=1.,regions=len(ids)) for n in names]
    # Fit region intercepts explicitly so finite-sample correction includes them.
    _,gi=np.unique(g,return_inverse=True)
    D=np.eye(len(np.unique(g)))[gi]
    A=np.column_stack([D,X])
    fit=sm.OLS(y,A).fit(cov_type="cluster",cov_kwds={"groups":g},use_t=True)
    params=np.asarray(fit.params)[-len(names):]
    intervals=np.asarray(fit.conf_int())[-len(names):]
    allids=np.unique(g)
    flips=np.array(list(product([-1,1],repeat=len(allids)))) if len(allids)<=15 else np.random.default_rng(SEED).choice([-1,1],size=(9999,len(allids)))
    loo=[]
    for r in allids:
        m=g!=r
        if np.linalg.matrix_rank(Z[m])==Z.shape[1]:loo.append(np.linalg.lstsq(Z[m],Y[m],rcond=None)[0])
    loo=np.asarray(loo)
    rows=[]
    for j,name in enumerate(names):
        N=np.delete(Z,j,axis=1)
        xr=Z[:,j].copy();yr=Y.copy()
        if N.shape[1]:
            xr-=N@np.linalg.lstsq(N,xr,rcond=None)[0]
            yr-=N@np.linalg.lstsq(N,yr,rcond=None)[0]
        scores=np.array([xr[g==r]@yr[g==r] for r in allids])
        obs=abs(scores.sum())
        null=abs(flips@scores)
        extra=int(len(allids)>15)
        p=(np.count_nonzero(null>=obs-1e-12)+extra)/(len(null)+extra)
        rows.append(dict(term=name,status="estimated",pairs=len(y),regions=len(ids),
            beta=float(params[j]),lo=float(intervals[j,0]),hi=float(intervals[j,1]),p_score=float(p),
            loo_min=float(loo[:,j].min()) if len(loo) else np.nan,
            loo_max=float(loo[:,j].max()) if len(loo) else np.nan,
            loo_positive=int((loo[:,j]>0).sum()) if len(loo) else 0,loo_total=len(loo)))
    return rows

def heldout(X,y,g):
    """Compare within-region variation against a zero within-region baseline.
    Training-only slope fit, fixed ridge 1 after training-only scaling.
    Test response centering is only for evaluating within-region association.
    """
    X=np.asarray(X,float);y=np.asarray(y,float);g=np.asarray(g)
    err=base=cross=predss=0.;n=0;regions=0;better=0
    for r in np.unique(g):
        tr=g!=r;te=~tr
        if te.sum()<2:continue
        Z=within(X[tr],g[tr]);Y=within(y[tr],g[tr])
        scale=np.sqrt(np.mean(Z**2,axis=0))
        if np.any(scale<=1e-12):continue
        z=Z/scale
        beta=np.linalg.solve(z.T@z+np.eye(z.shape[1]),z.T@Y)
        yy=within(y[te],g[te]);pp=(within(X[te],g[te])/scale)@beta
        e=float(((yy-pp)**2).sum());b=float(yy@yy)
        err+=e;base+=b;cross+=float(yy@pp);predss+=float(pp@pp)
        n+=int(te.sum());regions+=1;better+=int(e<b)
    return dict(heldout_pairs=n,heldout_regions=regions,regions_improved=better,
        error_ratio=err/base if base>0 else np.nan,
        within_region_r=cross/np.sqrt(base*predss) if base*predss>0 else np.nan)

def run(sn,si,transform,edges,nat,inv):
    fn,fi=w.eligible(sn),w.eligible(si)
    n=w.make_cells(sn,True);full=w.make_cells(si,True)
    assert (len(n),len(full))==(1113,1139)
    coords=transform(si)
    uv=np.column_stack([np.searchsorted(e,coords[:,k],side="right")-1 for k,e in enumerate(edges)])
    for k,e in enumerate(edges):uv[coords[:,k]==e[-1],k]=len(e)-2
    inside=np.all((uv>=0)&(uv<np.array([len(e)-1 for e in edges])),axis=1)
    lab=si.loc[inside].copy()
    u,v=uv[inside].T
    lab["novel"]=(~w._probability_content(nat,.95)[u,v]).astype(int)
    rank=mass_rank(nat)
    lab["native_rarity"]=rank[u,v]
    c=w.make_cells(lab);c=c.loc[c.novel!=.5].reset_index(drop=True)
    pairs=w.match_cells(c)
    left=np.concatenate([a for a,b in pairs]);right=np.concatenate([b for a,b in pairs])
    g=c.iloc[left].block.to_numpy()
    np.testing.assert_array_equal(g,c.iloc[right].block.to_numpy())
    assert len(left)==len(right)==146 and len(np.unique(g))==14
    assert len(np.unique(np.r_[left,right]))==292
    # Exact frozen coefficient and native reference gate, plus independent
    # reproduction of the published marginal low-tail contrast.
    gate={};w.analyze(SP,"native_core95",n,c,pairs,fn,fi,gate)
    old=gate[(SP,"native_core95")]
    nv,ni,nw=w.joint_records(fn,n,w.COLS,False)
    iv,ii,_=w.joint_records(fi,c,w.COLS,False)
    assert len(nv)==13115
    k=w.NAMES.index("chroma")
    cuts,lo,hi=w.native_cuts(nv,nw)
    nc,valid=w.rank_codes(nv,cuts,lo,hi);assert valid.all()
    support=np.bincount(nc,minlength=w.K)>0;assert support.sum()==125
    h,tot,kept=w.cell_hist(iv,ii,len(c),cuts,lo,hi,support)
    low=((np.arange(w.K)//(5**(2-k)))%5)==0
    tail=[float(h[j][:,low].sum(1).mean()) for j in (left,right)]
    assert (kept[left].sum(),kept[right].sum())==(2188,2071)
    np.testing.assert_allclose(tail,[.2026,.1087],atol=.0001,rtol=0)
    z=iv[:,k]
    groups=[z[ii==j] for j in range(len(c))]
    a=[groups[j] for j in left];b=[groups[j] for j in right]
    mu=np.average(nv[:,k],weights=nw)
    bw=.25*np.sqrt(np.average((nv[:,k]-mu)**2,weights=nw))
    y=np.array([superiority(x,z) for x,z in zip(a,b)])
    ys=np.array([smooth_score(x,z,bw) for x,z in zip(a,b)])
    means=np.array([z.mean()-x.mean() for x,z in zip(a,b)])
    native_sd=old["native_climate"].std(0)
    assert np.all(native_sd>0)
    dx=(old["right"]-old["left"])/native_sd
    novelty=w.eligible(lab).groupby("cellkey").native_rarity.median().reindex(cellkeys(c)).to_numpy()
    assert np.isfinite(novelty[np.r_[left,right]]).all()
    dr=novelty[right]-novelty[left]
    dist=np.linalg.norm(dx,axis=1)
    summary=[]
    for name,val in [("continuous_direction_pp",y),("smoothed_direction_pp",ys),
                     ("mean_Cstar_difference",means),("rarity_change",dr),("five_axis_distance",dist)]:
        summary.append(dict(metric=name,**block_summary(val,g)))
    for j,axis in enumerate(AXES):summary.append(dict(metric="delta_"+axis,**block_summary(dx[:,j],g)))
    # Fixed three model families: one rarity difference, one magnitude,
    # and five signed axis differences. All seven tests in one Holm family.
    tests=[];cv=[]
    for name,X,names in [("native_rarity_change",dr[:,None],["rarity_change"]),
                         ("climate_displacement",dist[:,None],["five_axis_distance"]),
                         ("signed_climate_displacement",dx,AXES)]:
        tests.extend(dict(model=name,**r) for r in regression(X,y,g,names))
        cv.append(dict(model=name,**heldout(X,y,g)))
    tests=pd.DataFrame(tests);assert len(tests)==7
    tests["holm7"]=multipletests(tests.p_score.fillna(1),method="holm")[1]
    info=dict(species=SP,pairs=len(left),regions=len(np.unique(g)),native_cells=len(n),
        native_records=len(nv),analogous_records=int(tot[left].sum()),novel_records=int(tot[right].sum()),
        analogous_supported_records=int(kept[left].sum()),novel_supported_records=int(kept[right].sum()),
        frozen_analogous_low20=tail[0],frozen_novel_low20=tail[1],
        rarity_zero_variance_within_regions=int(np.linalg.norm(within(dr,g))<=1e-12))
    return pd.DataFrame([info]),pd.DataFrame(summary),tests,pd.DataFrame(cv)

def main():
    OUT.mkdir(parents=True,exist_ok=True)
    auth=w.authority_source((ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str},low_memory=False)
    assert len(wild)==297622
    wild["_cell"]=w.angular_cells(wild.latitude,wild.longitude)
    wild=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).copy()
    land=w.background_mesh(auth)
    wild,land,_=w.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=ROOT/"private/rasters")
    measured=w.load_three_axis(ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[c for c in measured if c!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    s=wild.loc[wild.taxon_name==SP].dropna(subset=AXES)
    sn=s.loc[s.range_state=="native"];si=s.loc[s.range_state=="introduced"]
    assert (len(sn),len(si))==(26161,49088)
    env,_=w._background_species_audit(auth,land.dropna(subset=AXES),SP,land)
    tr,edges,nat,inv=w._pca_env_2d(env[env._range=="native"],env[env._range=="introduced"],sn,si,return_grid=True)
    frozen=json.loads(Path("analysis/v4/results/20261021_unified_abcde/S2_TWO_SPECIES_FULL_WCVP_NICHE_VERIFIED_20261021.json").read_text())
    assert abs(1-abs(nat-inv).sum()/2-frozen["species"][SP]["PCA_env_background_corrected_Schoener_D"])<1e-5
    for name,d in zip(("cohort","summary","tests","validation"),run(sn,si,tr,edges,nat,inv)):
        d.to_csv(OUT/(name+".csv"),index=False)
        print(name.upper()+"_BEGIN\n"+d.to_csv(index=False,float_format="%.9g")+name.upper()+"_END",flush=True)
    (OUT/"design.json").write_text(json.dumps(dict(status="exploratory_post_result",
        cohort="original 146 geographical matched CV core95 pairs, no rematching",
        response="100*(P(novel Cstar > analogue Cstar)+0.5 P(tie)-0.5), observed records equal within cells, pairs equally weighted",
        sensitivity="Gaussian smooth 0.25 native SD, descriptive only",
        tests="within 20 degree region, seven two-sided score sign-flip tests Holm7",
        novelty="change in original PCA-env native occupancy mass rank, not metric distance",
        displacement="norm and signed coordinates of five-axis climate change in native-cell SD",
        validation="region holdout, within-region prediction relative to no variation, ridge=1",
        figure_130_subset="not reconstructed; exact native trait-space membership unavailable on this branch; no substitute",
        no_causal_inference=True),indent=2)+"\n")
    print("PASS fixed 146 pairs, frozen low-tail and coefficient gates, seven paired-direction tests",flush=True)

if __name__=="__main__":main()
