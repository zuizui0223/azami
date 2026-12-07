"""Native climate breadth of existing chroma types, fixed CV cohort.
Exploratory, not physiological tolerance or genetic adaptation.
No raw data, locations, or region IDs in aggregate outputs.
"""
import json
from pathlib import Path
from itertools import product
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from statsmodels.stats.multitest import multipletests
from analysis.v5.supervisor_paired_chroma_direction import (
    w, ROOT, SP, AXES, SEED, BOOT, mass_rank, cellkeys, block_summary,
)
from analysis.v5.supervisor_low_chroma_depletion import partition_hist

OUT=ROOT/"supervisor_chroma_niche_breadth"
TYPES=("low20","middle60","high20")
BW=.5
MIN_ESS=5
MIN_REGIONS=8
K_SUPPORT=20

def moments(x,p):
    """Cell-composition weighted climate centroid and corrected diagonal variance.
    Variance is half expected squared difference for distinct weighted cells.
    """
    x=np.asarray(x,float);p=np.asarray(p,float)
    s=p.sum()
    if s<=0:return np.full(x.shape[1],np.nan),np.full(x.shape[1],np.nan),0.
    q=p/s
    ess=1/(q@q)
    mu=q@x
    var=q@((x-mu)**2)
    if ess>1+1e-10:var/=1-1/ess
    else:var[:]=np.nan
    return mu,var,float(ess)

def sign_test(delta):
    delta=np.asarray(delta,float)
    flips=np.array(list(product([-1,1],repeat=len(delta))))
    return float(np.mean(abs(flips@delta)>=abs(delta.sum())-1e-12))

def bootstrap_means(x):
    rng=np.random.default_rng(SEED)
    n=len(x)
    b=rng.multinomial(n,np.full(n,1/n),size=BOOT)
    return np.quantile((b@x)/n,[.025,.975],axis=0)

def breadth(x,p,g):
    rows=[];axes=[];tests=[]
    # All types have identical underlying eligible cells; differences reflect
    # frequencies, not presence-only sample size or unequal sampling effort.
    for j,name in enumerate(TYPES):
        mu,var,ess=moments(x,p[:,j])
        rows.append(dict(scope="pooled_native_cells",type=name,regions=len(np.unique(g)),
            cells=len(x),mass=float(p[:,j].mean()),effective_cells=ess,
            variance_trace=float(var.sum()),rms_width=float(np.sqrt(var.sum()))))
        for i,axis in enumerate(AXES):axes.append(dict(scope="pooled_native_cells",type=name,
            axis=axis,centroid=float(mu[i]),variance=float(var[i])))
    vv=[];ee=[]
    for r in np.unique(g):
        m=g==r
        z=[moments(x[m],p[m,j]) for j in range(3)]
        if min(t[2] for t in z)<MIN_ESS:continue
        vv.append([t[1] for t in z]);ee.append([t[2] for t in z])
    if not vv:
        return pd.DataFrame(rows),pd.DataFrame(axes),pd.DataFrame([
            dict(contrast="low_narrower_than_"+name,status="insufficient_support",regions=0,p=1.)
            for name in TYPES[1:]])
    v=np.array(vv);ess=np.array(ee);tr=v.sum(2)
    for j,name in enumerate(TYPES):
        rows.append(dict(scope="equal_region_within_region",type=name,regions=len(v),
            cells=np.nan,mass=np.nan,effective_cells=float(np.median(ess[:,j])),
            variance_trace=float(tr[:,j].mean()),rms_width=float(np.sqrt(tr[:,j].mean()))))
        for i,axis in enumerate(AXES):axes.append(dict(scope="equal_region_within_region",type=name,
            axis=axis,centroid=np.nan,variance=float(v[:,j,i].mean())))
    for j,name in enumerate(TYPES[1:],1):
        d=tr[:,j]-tr[:,0]
        info=dict(contrast="low_narrower_than_"+name,regions=len(d),estimate=float(d.mean()),
            positive_regions=int((d>0).sum()))
        if len(d)<MIN_REGIONS:
            tests.append(dict(**info,status="insufficient_support",p=1.))
        else:
            lo,hi=bootstrap_means(d)
            loo=(d.sum()-d)/(len(d)-1)
            tests.append(dict(**info,status="estimated",lo=float(lo),hi=float(hi),
                p=sign_test(d),loo_min=float(loo.min()),loo_max=float(loo.max())))
    tests=pd.DataFrame(tests);tests["holm2"]=multipletests(tests.p,method="holm")[1]
    return pd.DataFrame(rows),pd.DataFrame(axes),tests

def density_predict(x,p,t):
    """One fixed shared-bandwidth Gaussian occupancy model.
    Fit using native training cells only. Predict phenotype composition conditional
    on climate by Bayes normalization of type-specific weighted climate density.
    """
    center=x.mean(0);scale=x.std(0)
    if np.any(scale<=0) or len(x)<K_SUPPORT:raise ValueError("insufficient climate training")
    d=cdist((t-center)/scale,(x-center)/scale,"sqeuclidean")
    z=-d/(2*BW**2)
    z-=z.max(1,keepdims=True)
    W=np.exp(z);W/=W.sum(1,keepdims=True)
    pred=W@p
    np.testing.assert_allclose(pred.sum(1),1,atol=1e-10)
    return pred,np.sqrt(np.partition(d,K_SUPPORT-1,axis=1)[:,K_SUPPORT-1])

def validate(x,p,g):
    rows=[];dist=[]
    for r in np.unique(g):
        a=g!=r;b=~a
        if b.sum()<5 or a.sum()<100:continue
        pred,d=density_predict(x[a],p[a],x[b])
        dist.extend(d)
        base=p[a].mean(0)
        e=(pred-p[b])**2;z=(base-p[b])**2
        rows.append(dict(cells=int(b.sum()),low_error=float(e[:,0].sum()),low_base=float(z[:,0].sum()),
            joint_error=float(e.sum()),joint_base=float(z.sum())))
    a=pd.DataFrame(rows)
    if len(a)<MIN_REGIONS:return dict(status="insufficient_support",regions=len(a)),np.nan
    low=a.low_error/a.cells;base=a.low_base/a.cells
    delta=(base-low).to_numpy()
    if a.low_base.sum()<=1e-12 or base.mean()<=1e-12:
        return dict(status="native_prediction_not_validated",regions=len(a),cells=int(a.cells.sum()),reason="constant_native_low_tail"),float(np.quantile(dist,.95))
    q2=1-a.low_error.sum()/a.low_base.sum()
    equal=1-low.mean()/base.mean()
    pval=sign_test(delta)
    radius=float(np.quantile(dist,.95))
    result=dict(status="validated" if q2>0 and equal>0 and pval<.05 else "native_prediction_not_validated",
        regions=len(a),cells=int(a.cells.sum()),low_q2_cell=float(q2),low_q2_region=float(equal),
        low_improved_regions=int((delta>0).sum()),p_region_sign=pval,
        joint_q2_cell=float(1-a.joint_error.sum()/a.joint_base.sum()),
        joint_q2_region=float(1-(a.joint_error/a.cells).mean()/(a.joint_base/a.cells).mean()),
        native_heldout_k20_distance_q95=radius)
    return result,radius

def transfer(x,p,left,right,actual_a,actual_b,g,validation,radius):
    if not np.isfinite(radius):return pd.DataFrame([dict(status="native_support_not_calibrated")])
    # Even if native performance fails, assess climate support, NOT transport
    # predictions. No introduced outcomes used for model fit, bandwidth, or gate.
    pa,da=density_predict(x,p,left);pb,db=density_predict(x,p,right)
    ok=(da<=radius)&(db<=radius)
    result=dict(pairs_total=len(g),pairs_supported=int(ok.sum()),regions_supported=len(np.unique(g[ok])),
        analogue_supported=int((da<=radius).sum()),novel_supported=int((db<=radius).sum()))
    if validation["status"]!="validated":
        return pd.DataFrame([dict(**result,status="native_prediction_not_validated")])
    if ok.sum()<25 or len(np.unique(g[ok]))<MIN_REGIONS:
        return pd.DataFrame([dict(**result,status="insufficient_introduced_support")])
    obs=100*(actual_a[ok,0]-actual_b[ok,0])
    pred=100*(pa[ok,0]-pb[ok,0])
    rows=[]
    for name,values in [("observed_depletion",obs),("predicted_depletion",pred),("observed_minus_predicted",obs-pred)]:
        rows.append(dict(**result,status="estimated",metric=name,**block_summary(values,g[ok])))
    return pd.DataFrame(rows)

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


    native_h,nt,nk=w.cell_hist(nv,ni,len(n),cuts,lo,hi,support)
    assert np.all(nt==nk)
    p=partition_hist(native_h,k,w.K)
    np.testing.assert_allclose(p.sum(1),1,atol=1e-10)
    np.testing.assert_allclose(p.mean(0),[.2,.6,.2],atol=.002)
    a=partition_hist(h[left],k,w.K);b=partition_hist(h[right],k,w.K)
    raw=old["native_climate"];center=raw.mean(0);scale=raw.std(0)
    assert np.all(scale>0)
    x=(raw-center)/scale
    g0=n.block.to_numpy()
    assert len(np.unique(g0))==13
    widths,axes,tests=breadth(x,p,g0)
    valid,radius=validate(raw,p,g0)
    tr=transfer(raw,p,old["left"],old["right"],a,b,g,valid,radius)
    cohort=pd.DataFrame([dict(species=SP,native_cells=len(n),native_records=len(nv),
        native_regions=len(np.unique(g0)),intro_pairs=len(g),intro_regions=len(np.unique(g)),
        native_low_q20=float(cuts[k,0]),native_high_q80=float(cuts[k,-1]),
        original_analogous_low20=tail[0],original_novel_low20=tail[1])])
    return cohort,widths,axes,tests,pd.DataFrame([valid]),tr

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


    for name,d in zip(("cohort","breadth","axis_variance","breadth_tests","native_validation","transfer"),run(sn,si,tr,edges,nat,inv)):
        d.to_csv(OUT/(name+".csv"),index=False)
        print(name.upper()+"_BEGIN\n"+d.to_csv(index=False,float_format="%.9g")+name.upper()+"_END",flush=True)
    (OUT/"design.json").write_text(json.dumps(dict(status="exploratory_post_result",
       cohort="frozen CV native 1113 cells 13115 records, three traits complete; original 146 paired introduced cells",
       types="fixed native lowest20/middle60/highest20 percentiles; fractional cell frequencies",
       breadth="sum of five native-cell SD scaled weighted variances, own centroid, distinct cell correction",
       primary="within-region variance contrasts, region equal, all three type ESS >=5, >=8 regions, paired region sign test Holm2",
       validation="one fixed Gaussian KDE bandwidth .5 native SD, leave native 20-degree region out, low-tail squared error vs training mean, pooled & equal-region Q2 positive and two-sided region sign p<.05; no new model search",
       support="both endpoints within native heldout 95th percentile 20th-neighbor distance; >=25 pairs >=8 regions",
       no_transfer_if_native_gate_fails=True,no_causal_inference=True,no_region_ids=True),indent=2)+"\n")
    print("PASS original pair and native reference gates; type breadth and gated native-only composition model",flush=True)

if __name__=="__main__":main()
