"""Part I field pilot: 157822 original native photos, no region aggregation.
R1: climate-blind cross-fitted probability-field dissimilarities and held-out
observed category mismatches on the same continuous-location dyads.
R2: climate-space vs space-only heldout prediction and partial probability slopes.
Numerical evaluation samples are not fit samples or geographic comparison cells.
"""
import argparse,json,sys
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v5 import phenotype_probability_field as F
from analysis.v5 import probability_distribution_pilot as P
from analysis.v5 import part1_common_scale_bridge as B
from analysis.v5 import part1_all_eligible as A
from analysis.v5 import part1_bidirectional_distance as D
from analysis.v4.s1_h3_climate_analogue_alignment import geographic_sector

SEED=20261208
BOOT=999
MAX_POINTS=64
MAX_PAIR=256
CLIM=B.CLIMATE+B.EXTRA
TRAITS=B.TRAITS
ENDS=("joint",*TRAITS)
METRICS=("space_only_tv","climate_space_tv","space_only_expected_mismatch","heldout_observed_mismatch")

def interval(v):
    v=np.asarray(v,float);q=v[1:][np.isfinite(v[1:])]
    if not np.isfinite(v[0]) or len(q)<.9*BOOT:return dict(estimate=float(v[0]),lo=np.nan,hi=np.nan,valid=len(q))
    lo,hi=np.quantile(q,[.025,.975])
    return dict(estimate=float(v[0]),lo=float(lo),hi=float(hi),valid=len(q))

def aggregate(y,w,blocks,seed=SEED):
    y=np.asarray(y,float);w=np.asarray(w,float)
    if y.ndim==1:y=y[:,None]
    ids,g=np.unique(blocks,return_inverse=True)
    mass=np.bincount(g,weights=w)
    a=np.column_stack([np.bincount(g,weights=w*y[:,j]) for j in range(y.shape[1])])
    rng=np.random.default_rng(seed)
    W=np.vstack([np.ones(len(ids)),rng.multinomial(len(ids),np.full(len(ids),1/len(ids)),size=BOOT)])
    return (W@a)/(W@mass)[:,None]

def sample_points(g,geo,f):
    rng=np.random.default_rng(SEED)
    samples=[]
    for k in range(g.max()+1):
        ii=np.flatnonzero(g==k)
        perm=rng.permutation(ii)
        _,u=np.unique(geo[perm],axis=0,return_index=True)
        ix=perm[u]
        if len(ix)>MAX_POINTS:ix=rng.choice(ix,MAX_POINTS,replace=False)
        samples.append(np.sort(ix))
    return samples

def pair_indices(ia,ib,f,within,rng):
    if within:
        u,v=np.triu_indices(len(ia),1)
    else:u,v=np.indices((len(ia),len(ib))).reshape(2,-1)
    i,j=ia[u],ib[v]
    ok=f[i]==f[j] # both observations excluded from this fold's fit
    i,j=i[ok],j[ok]
    if len(i)>MAX_PAIR:
        s=rng.choice(len(i),MAX_PAIR,replace=False);i,j=i[s],j[s]
    return i,j

def pair_values(i,j,x,geo,y,m,p0,p1,m0,m1):
    dx=abs(x[i]-x[j])
    geo_d=np.log1p(D.great_circle(geo[i],geo[j])/100)
    d=np.column_stack([np.linalg.norm(dx,axis=1)/np.sqrt(5),geo_d])
    ax=np.column_stack([dx,geo_d])
    tv=lambda p,pm:np.column_stack([.5*abs(p[i]-p[j]).sum(1),.5*abs(pm[i]-pm[j]).sum(2)])
    mm=lambda p,pm:np.column_stack([1-(p[i]*p[j]).sum(1),1-(pm[i]*pm[j]).sum(2)])
    obs=np.column_stack([y[i]!=y[j],m[i]!=m[j]]).astype(float)
    Y=np.stack([tv(p0,m0),tv(p1,m1),mm(p0,m0),obs],axis=1)
    return d,ax,Y

def moments(d,ax,Y):
    z=d-d.mean(0);a=ax-ax.mean(0);v=Y-Y.mean(0)
    near=d[:,0]<=D.ANALOGUE_RMS
    m=A.nearest_match(d[:,1],Y.reshape(len(Y),-1),near,D.GEO_TOL)
    return dict(xx=z.T@z/len(d),ax=a.T@a/len(d),xy=np.einsum("ni,njk->ijk",z,v)/len(d),
        axy=np.einsum("ni,njk->ijk",a,v)/len(d),yy=Y.mean(0),
        pairs=len(d),near=int(near.sum()),matched=0 if m is None else m[1],
        contrast=np.full((len(METRICS),len(ENDS)),np.nan) if m is None else m[0].reshape(len(METRICS),len(ENDS)))

def R1(x,geo,g,y,m,p0,p1,f):
    samples=sample_points(g,geo,f);m0=F.marginal(p0);m1=F.marginal(p1)
    sec=np.array([np.bincount(geographic_sector(geo[g==k,1]),minlength=3).argmax() for k in range(len(samples))])
    rng=np.random.default_rng(SEED+1)
    rows=[];axes=[];support=[]
    for within in (True,False):
        level="within_taxon" if within else "cross_sector_taxon_pair"
        G=[];aa=[];bb=[]
        for a,ia in enumerate(samples):
            for b in ([a] if within else range(a+1,len(samples))):
                if not within and sec[a]==sec[b]:continue
                i,j=pair_indices(ia,samples[b],f,within,rng)
                if len(i)<8:continue
                d,ax,Y=pair_values(i,j,x,geo,y,m,p0,p1,m0,m1)
                G.append(moments(d,ax,Y));aa.append(a);bb.append(b)
        a,b=np.asarray(aa,int),np.asarray(bb,int)
        mask=np.ones(len(a),bool)
        gate=len(a)>0 and D.support(a,b,mask)
        match=np.array([v["matched"]>0 for v in G],bool)
        mgate=len(a)>0 and D.support(a,b,match)
        support.append(dict(level=level,taxa=len(np.unique(np.r_[a,b])),groups=len(a),pairs=sum(v["pairs"] for v in G),
             analogue_pairs=sum(v["near"] for v in G),matched_pairs=sum(v["matched"] for v in G),
             regression_gate=gate,match_gate=mgate))
        if not len(a):continue
        W=D.taxon_weights(sec,BOOT,np.random.default_rng(SEED+2))
        def agg(k,select=mask):
            return A.weighted_groups(np.stack([v[k] for v in G]),W,a,b,within,select)
        mean=agg("yy")
        X=agg("xx");AX=agg("ax");C=agg("xy");AC=agg("axy")
        co=agg("contrast",match) if mgate else np.full((BOOT+1,len(METRICS),len(ENDS)),np.nan)
        for j,metric in enumerate(METRICS):
            c=A.safe_slopes(X,C[:,:,j,:]) if gate else np.full((BOOT+1,2,len(ENDS)),np.nan)
            ac=A.safe_slopes(AX,AC[:,:,j,:]) if gate else np.full((BOOT+1,6,len(ENDS)),np.nan)
            for k,ep in enumerate(ENDS):
                for h,term in enumerate(("climate_distance","geographic_distance","analogue_minus_control","mean_distance")):
                    v=c[:,h,k] if h<2 else co[:,j,k] if h==2 else mean[:,j,k]
                    rows.append(dict(level=level,metric=metric,endpoint=ep,term=term,**interval(v)))
                for h,axis in enumerate((*B.AXES,"geographic_distance")):
                    axes.append(dict(level=level,metric=metric,endpoint=ep,axis=axis,**interval(ac[:,h,k])))
    return pd.DataFrame(rows),pd.DataFrame(axes),pd.DataFrame(support)

def R2(geo,g,y,p0,p1,deriv,fold):
    bl=F.block(geo);n=np.bincount(g);res=[];val=[]
    for mode,w in (("record",np.ones(len(g))),("equal_taxon",1/n[g])):
        losses=np.column_stack([F.losses(p0,y),F.losses(p1,y),F.brier(p0,y),F.brier(p1,y)])
        a=aggregate(losses,w,bl)
        for j,metric in enumerate(("log_loss","brier")):
            v=a[:,2*j]-a[:,2*j+1]
            val.append(dict(weight=mode,metric=metric,space_only=float(a[0,2*j]),climate_space=float(a[0,2*j+1]),
                      **interval(v),positive="climate_space improves"))
        for k in range(F.NFOLD):
            test=fold==k
            for j,metric in enumerate(("log_loss","brier")):
                v=np.average(losses[test,2*j]-losses[test,2*j+1],weights=w[test])
                val.append(dict(weight=mode,metric=metric,fold=k,estimate=v,positive="climate_space improves"))
        a=aggregate(deriv.reshape(len(g),-1),w,bl).reshape(-1,2,5,6)
        for lev in range(2):
            for i,axis in enumerate(B.AXES):
                for j,trait in enumerate(TRAITS):
                    for k,tail in enumerate(("low","high")):
                        v=a[:,lev,i,2*j+k]
                        fs=[np.average(deriv[fold==h,lev,i,2*j+k],weights=w[fold==h]) for h in range(F.NFOLD)]
                        res.append(dict(weight=mode,level=("within_taxon","among_taxa")[lev],axis=axis,trait=trait,tail=tail,
                             fold_min=min(fs),fold_max=max(fs),**interval(v)))
    return pd.DataFrame(res),pd.DataFrame(val)

def self_test():
    F.self_test()
    rng=np.random.default_rng(4);p=rng.dirichlet(np.ones(27),size=16)
    geo=rng.uniform([-60,-170],[60,170],size=(16,2));x=rng.normal(size=(16,5))
    y=rng.integers(27,size=16);m=np.column_stack([y//9,y//3%3,y%3])
    i,j=np.triu_indices(16,1)
    d,ax,v=pair_values(i,j,x,geo,y,m,p,p,F.marginal(p),F.marginal(p))
    assert v.shape==(120,4,4) and np.allclose(v[:,0],v[:,1])
    q=moments(d,ax,v)
    assert q["xy"].shape==(2,4,4) and np.isfinite(q["xy"]).all()
    print("PASS native paired continuous-field endpoints")

def main():
    ap=argparse.ArgumentParser()
    for k in ("source","receipt","out"):ap.add_argument("--"+k,type=Path,required=True)
    a=ap.parse_args()
    d,prov=B.load_source(a.source,a.receipt,B.EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    _,mean,sd=B.prepare(d,"photo_equal")
    g=pd.factorize(d.accepted_key,sort=True)[0]
    geo=d[["latitude","longitude"]].to_numpy(float);x=(d[list(CLIM)].to_numpy(float)-mean[:5])/sd[:5]
    v=d[list(B.PHENOTYPE)].to_numpy(float)
    cut=P.cuts(v,[.2,.8],1/np.bincount(g)[g]);y,m,k=P.codes(v,cut)
    assert k==3
    p0,p1,deriv,fold,diag=F.crossfit(geo,g,x,y)
    a.out.mkdir(parents=True,exist_ok=True)
    pd.DataFrame(diag).to_csv(a.out/"fit_diagnostics.csv",index=False)
    r1,ax,support=R1(x,geo,g,y,m,p0,p1,fold)
    r2,validation=R2(geo,g,y,p0,p1,deriv,fold)
    for name,df in (("R1_distances",r1),("R1_axes",ax),("R1_support",support),("R2_slopes",r2),("heldout_validation",validation)):
        assert not set(df)&{"obs_id","accepted_key","latitude","longitude"}
        df.to_csv(a.out/(name+".csv"),index=False)
        if name=="R1_support" or name=="heldout_validation":print(df.to_string(index=False),flush=True)
        elif name=="R1_distances":print(df[df.endpoint.eq("joint")&df.metric.isin(["space_only_tv","heldout_observed_mismatch"])].to_string(index=False),flush=True)
        elif name=="R2_slopes":print(df[(df.trait=="chroma")&(df.weight=="equal_taxon")].to_string(index=False),flush=True)
    (a.out/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",source=prov,records=len(d),taxa=242,
        knots=F.N_KNOTS,support_km=F.SUPPORT_KM,model="ridge-penalized spherical Wendland logit field",
        no_cells_or_region_aggregation=True,validation_blocks="20 degree; holdout only",
        same_fold_dyads=True,point_cap_per_taxon=MAX_POINTS,pair_cap_per_group=MAX_PAIR,
        absolute_native_cutpoints=cut.tolist(),intervals="conditional block or taxon-node resampling; not posterior",
        all_fits_converged=all(z["converged"] for z in diag),no_fitted_bias_correction=True,aggregate_only=True),indent=2)+"\n")
if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
