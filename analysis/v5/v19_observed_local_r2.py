"""V19 R2 observational audit: local trait distributions on the fixed
grid-free R1 support. No fitted climate probabilities used as observations.
Raw signed within-taxon slopes and a same-support cross-fitted spatial
diagnostic; not a biological selection test or independent replication.
"""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v5 import v19_grid_free_wendland_r1 as G
from analysis.v5 import v19_r2_event_probabilities as E
from analysis.v4.s1_h3_climate_analogue_alignment import geographic_sector

S,R,B,D,F,J=G.S,G.R,G.B,G.D,G.F,G.J
ENDPOINTS=tuple("mean_"+t for t in B.TRAITS)+tuple("variance_"+t for t in B.TRAITS)+E.EVENTS[:9]+tuple("excess_"+v for v in E.EVENTS[9:])
SCOPES=("observed_all","observed_same_fold","space_residual_same_fold")
SEED=20261209

def local_stats(y,w,cut):
    """Weighted photo mean, variance and event probabilities. Weighted
    finite-sample correction for second moments and indicator covariance
    is valid under independent observations with fixed weights; shared
    observer/individual/spatial sampling dependence remains possible."""
    w=w/w.sum()
    den=1-w@w
    if den<=1e-10:raise ValueError("insufficient effective support")
    mu=w@y
    var=w@((y-mu)**2)/den
    p=w@E.event_observed(y,cut)
    ex=[]
    k=9
    for i,j in E.PAIRS:
        for a in (0,2):
            for b in (0,2):
                ex.append((p[k]-p[3*i+a]*p[3*j+b])/den);k+=1
    np.testing.assert_allclose(p[:9].reshape(3,3).sum(1),1,atol=1e-10)
    return np.r_[mu,var,p[:9],ex]

def prepare(d,x,y,fold,g,sections,cut):
    geo=d[["latitude","longitude"]].to_numpy(float)
    taxa=[];anchor_rows=[];covered=0;sec=[]
    for k in np.unique(g):
        ii=np.flatnonzero(g==k)
        if len(ii)<R.MIN_TAXON:continue
        local=G.anchors_for_taxon(geo[ii],x[ii],y[ii],y[ii],fold[ii])
        if len(local)<R.RARE:continue
        count=len(np.unique(np.concatenate([a["ix"] for a in local])))
        if count<R.MIN_TAXON:continue
        t=len(taxa);ids=[];covered+=count;sec.append(sections[k])
        for a in local:
            ids.append(len(anchor_rows))
            anchor_rows.append(dict(group=t,geo=a["geo"],h=a["h"],fold=a["fold"],x=a["x"],
                                    y=local_stats(y[ii][a["ix"]],a["w"],cut)))
        sector=int(np.bincount(geographic_sector(np.array([a["geo"][1] for a in local])),minlength=3).argmax())
        taxa.append(dict(anchors=local,ids=np.array(ids),sector=sector))
    mat={k:np.stack([v[k] for v in anchor_rows]) for k in anchor_rows[0]}
    return taxa,mat,np.asarray(sec),dict(eligible_taxa=len(taxa),eligible_anchors=len(anchor_rows),
                                       eligible_unique_records=covered,same_fold_anchors=int((mat["fold"]>=0).sum()))

def residualize(mat,sections):
    """Climate-free V19 basis applied to BOTH local climate predictors and
    local outcomes. Fit on pure-fold anchors only, then predict heldout folds.
    This is a diagnostic, not causal removal or independent ecological sample."""
    x,y=mat["x"],mat["y"]
    X,_,_=J.hierarchy_design(mat["geo"],mat["group"],x,sections)
    a=np.column_stack((x,y));result=np.full_like(a,np.nan)
    cert=[]
    for k in range(F.NFOLD):
        train=(mat["fold"]>=0)&(mat["fold"]!=k);test=mat["fold"]==k
        assert train.any() and test.any()
        for j in range(0,a.shape[1],3):
            col=a[:,j:j+3]
            n=col.shape[1]
            v=np.pad(col,((0,0),(0,3-n)))
            b,di=S.fit(X[train],v[train])
            result[test,j:j+n]=col[test]-X[test]@b[:,:n]
            cert.append(dict(fold=k,first_column=j,columns=n,**di))
    assert np.isfinite(result[mat["fold"]>=0]).all()
    return result[:,:5],result[:,5:],cert

def draw_ids(taxa,rng):
    """Replay exact grid-free R1 anchor sampling, including consumption of
    RNG for its unused MC photo sample. Here use full weighted local moments."""
    ids=[]
    for t in taxa:
        for j in rng.choice(len(t["anchors"]),R.RARE,replace=False):
            a=t["anchors"][j]
            rng.choice(a["ix"],R.CAP,replace=True,p=a["w"])
            ids.append(t["ids"][j])
    return np.asarray(ids).reshape(len(taxa),R.RARE)

def pair_moments(mat,rx,ry,i,j,scope):
    km=D.great_circle(mat["geo"][i],mat["geo"][j])
    valid,same=G.pair_masks(km,mat["h"][i],mat["h"][j],mat["fold"][i],mat["fold"][j],True)
    mask=valid if scope=="observed_all" else same
    n=int(mask.sum())
    if n<G.MIN_PAIRS:return None
    i=i[mask];j=j[mask]
    x,y=(rx,ry) if scope=="space_residual_same_fold" else (mat["x"],mat["y"])
    dx=x[i]-x[j];dy=y[i]-y[j]
    # Signed differences through origin: reversing endpoints has no effect.
    return dx.T@dx/n,dx.T@dy/n,n

def pooled(xx,xy,nr,W):
    keep=nr>=R.DRAWS//2
    out=np.full((len(W),5,len(ENDPOINTS)),np.nan)
    ids=np.arange(len(keep))
    if not D.support(ids,ids,keep):return out,keep
    w=W[:,keep].astype(float)
    a=np.einsum("bg,gij->bij",w,xx[keep]/nr[keep,None,None])
    b=np.einsum("bg,gij->bij",w,xy[keep]/nr[keep,None,None])
    ev=np.linalg.eigvalsh(a)
    ok=(ev[:,0]>1e-10)&(ev[:,-1]<1e8*ev[:,0])&((w>0).sum(1)>=3)
    if ok.any():out[ok]=np.linalg.solve(a[ok],b[ok])
    return out,keep

def analyze(taxa,mat,rx,ry):
    rng=np.random.default_rng(SEED+101)
    W=D.taxon_weights(np.array([t["sector"] for t in taxa]),R.BOOT,np.random.default_rng(SEED))
    n=len(taxa);p=len(ENDPOINTS)
    sums={s:dict(xx=np.zeros((n,5,5)),xy=np.zeros((n,5,p)),nr=np.zeros(n,int),npairs=np.zeros(n,int)) for s in SCOPES}
    uu,vv=np.triu_indices(R.RARE,1)
    for k in range(R.DRAWS):
        ids=draw_ids(taxa,rng)
        for t in range(n):
            i,j=ids[t,uu],ids[t,vv]
            for scope,a in sums.items():
                z=pair_moments(mat,rx,ry,i,j,scope)
                if z is None:continue
                xx,xy,c=z
                a["xx"][t]+=xx;a["xy"][t]+=xy;a["nr"][t]+=1;a["npairs"][t]+=c
    rows=[];support=[]
    for scope,a in sums.items():
        b,keep=pooled(a["xx"],a["xy"],a["nr"],W)
        support.append(dict(scope=scope,groups=int(keep.sum()),taxa=int(keep.sum()),
                            eligible_pair_draws=int(a["npairs"][keep].sum())))
        for j,axis in enumerate(B.AXES):
            for h,t in enumerate(ENDPOINTS):
                v=b[1:,j,h];v=v[np.isfinite(v)]
                lo,hi=np.quantile(v,[.025,.975]) if np.isfinite(b[0,j,h]) and len(v)>=.9*R.BOOT else (np.nan,np.nan)
                rows.append(dict(scope=scope,level="within_taxon",axis=axis,endpoint=t,
                    estimate=b[0,j,h],lo=lo,hi=hi,valid=len(v),taxa=int(keep.sum())))
    return pd.DataFrame(rows),pd.DataFrame(support)

def self_test():
    rng=np.random.default_rng(19);y=rng.normal(size=(24,3));w=np.ones(len(y))/len(y)
    cut=np.array([[-.8,-.8,-.8],[.8,.8,.8]])
    z=local_stats(y,w,cut)
    np.testing.assert_allclose(z[:3],y.mean(0))
    np.testing.assert_allclose(z[3:6],y.var(0,ddof=1))
    obs=E.event_observed(y,cut)
    np.testing.assert_allclose(z[6:15],obs[:,:9].mean(0))
    np.testing.assert_allclose(z[15],np.cov(obs[:,0],obs[:,3],ddof=1)[0,1])
    # Difference regression is invariant to arbitrary endpoint ordering.
    x=rng.normal(size=(30,5));q=rng.normal(size=(5,len(ENDPOINTS)));y=x@q
    geo=np.column_stack((np.zeros(30),np.arange(30)*3.))
    mat=dict(geo=geo,h=np.full(30,1.),fold=np.zeros(30,int),x=x,y=y)
    i,j=np.arange(15),np.arange(15,30)
    a=pair_moments(mat,x,y,i,j,"observed_all")
    b=pair_moments(mat,x,y,j,i,"observed_all")
    for v,u in zip(a,b):np.testing.assert_allclose(v,u)
    np.testing.assert_allclose(np.linalg.solve(a[0],a[1]),q)
    print("PASS direct local probability/variance/excess and signed pair reversal checks",flush=True)

def main():
    ap=argparse.ArgumentParser()
    for k in ("source","receipt","out","baseline"):ap.add_argument("--"+k,type=Path,required=True)
    a=ap.parse_args()
    d,_=B.load_source(a.source,a.receipt,B.EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    _,center,sd=B.prepare(d,"photo_equal")
    x=(d[list(B.CLIMATE+B.EXTRA)].to_numpy(float)-center[:5])/sd[:5]
    y=(d[list(B.PHENOTYPE)].to_numpy(float)-center[5:])/sd[5:]
    g,keys=pd.factorize(d.accepted_key,sort=True)
    raw=pd.read_csv(a.source,usecols=["accepted_key","taxon_name"],low_memory=False)
    table=pd.read_csv(S.MAP);assert len(table)==174 and table.species.is_unique
    sections=S.resolve(raw,list(keys),dict(zip(table.species,table.scheme+":"+table.section)))
    geo=d[["latitude","longitude"]].to_numpy(float);fold=F.folds(geo)
    # Full native descriptive reference, NOT heldout predictive cutpoints.
    cut=E.quantiles(y,g,np.ones(len(g),bool))
    taxa,mat,sec,coverage=prepare(d,x,y,fold,g,sections,cut)
    ref=pd.read_csv(a.baseline/"coverage.csv").iloc[0]
    for k,v in coverage.items():assert v==ref[k],("GRID_FREE_COVERAGE_DRIFT",k,v,ref[k])
    rx,ry,cert=residualize(mat,sec)
    slopes,support=analyze(taxa,mat,rx,ry)
    old=pd.read_csv(a.baseline/"grid_free_distances.csv")
    old=old[(old.level=="within_taxon")&(old.term=="climate_distance")&(old.metric=="energy_joint")].copy()
    old["scope"]=old.scope.replace({"space_only_residual_same_fold":"space_residual_same_fold"})
    merged=support.merge(old[["scope","groups","taxa","eligible_pair_draws"]],on="scope",suffixes=("_new","_old"),validate="one_to_one")
    assert len(merged)==3
    for k in ("groups","taxa","eligible_pair_draws"):
        np.testing.assert_array_equal(merged[k+"_new"],merged[k+"_old"])
    a.out.mkdir(parents=True,exist_ok=True)
    for name,df in (("observed_signed_slopes",slopes),("support_replay",merged),
                    ("coverage",pd.DataFrame([coverage])),("spatial_fit_certificates",pd.DataFrame(cert)),
                    ("native_cutpoints",pd.DataFrame(dict(trait=B.TRAITS,low=cut[0],high=cut[1])))):
        df.to_csv(a.out/(name+".csv"),index=False)
    print("PASS exact grid-free anchor and within-pair support",coverage,flush=True)
    print(support.to_string(index=False),flush=True)
    print("observed chroma and local variance atlas\n"+slopes[slopes.endpoint.str.contains("chroma")|slopes.endpoint.str.startswith("variance_")].to_string(index=False),flush=True)
    receipt=dict(status="COMPLETE",source_records=len(d),candidate_taxa=242,**coverage,
       baseline=48243175879,support_replay="all three within-taxon scopes",axes=list(B.AXES),endpoints=list(ENDPOINTS),
       cuts="full native equal-taxon q20/q80 descriptive, not predictive",
       estimator="signed differences of full weighted empirical local summaries, five simultaneous climate axes, equal taxon",
       spatial_diagnostic="cross-fit climate-free Wendland on anchor predictors and outcomes, same-fold pure anchors only",
       intervals="conditional taxon-node bootstrap, no spatial refit or record-sampling uncertainty",
       limitations="local photo distributions not populations; overlap of supports across pairs; finite-sample moment correction assumes independent records; residualization changes estimand",
       no_new_p_values=True,aggregate_only=True)
    (a.out/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
if __name__=="__main__":
    import sys
    if "--self-test" in sys.argv:self_test()
    else:main()
