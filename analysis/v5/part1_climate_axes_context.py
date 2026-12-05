"""Exploratory, direction-neutral decomposition of native climate-distance effects.
Same verified 157822 observations and rarefactions as Part I distance analysis.
No identifiers, locations, or per-taxon estimates exported.
"""
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests
from analysis.v5.part1_bidirectional_distance import (
    EXTRA, ENDPOINTS, DRAWS, RAREFY, great_circle, groups_for, taxon_weights, support,
)

AXES=("annual_rain","mean_temperature","radiation","temperature_seasonality","precipitation_seasonality")
NBOOT=4999
SEED=20261206
CTX=.5
NAMES={
    "axis":tuple("distance_"+s for s in AXES)+("geographic_distance",),
    "context":("climate_distance","geographic_distance")+tuple("mid_"+s for s in AXES)+
              tuple("climate_x_"+s for s in AXES)+tuple("geo_x_"+s for s in AXES),
}


def design(x,y,geo,i,j,within):
    u,v=np.triu_indices(RAREFY,1) if within else np.indices((RAREFY,RAREFY)).reshape(2,-1)
    left,right=x[i,u],x[j,v]
    a=np.abs(left-right)
    m=(left+right)/2
    d=np.linalg.norm(a,axis=1)/np.sqrt(5)
    g=np.log1p(great_circle(geo[i,u],geo[j,v])/100)
    f=np.abs(y[i,u]-y[j,v])
    out=np.column_stack([np.linalg.norm(f,axis=1),f])
    return {"axis":np.column_stack([a,g]),
            "context":np.column_stack([d,g,m,d[:,None]*m,g[:,None]*m])},out,m


def centered_moments(x,y):
    xc=x-x.mean(0); yc=y-y.mean(0)
    return xc.T@xc/len(x),xc.T@yc/len(x),np.mean(yc**2,axis=0)


def assemble(taxa,within,draws=DRAWS,seed=20261109):
    sec=np.array([t["sector"] for t in taxa])
    i,j=groups_for(sec,within)
    n=len(i)
    mats={k:[np.zeros((n,len(names),len(names))),np.zeros((n,len(names),4)),np.zeros((n,4))]
          for k,names in NAMES.items()}
    # Empirical climate context centroids for descriptive conditional slopes.
    # Each bin uses midpoint of a dyad; low/high cutoff is fixed before fitting.
    cs=np.zeros((n,5,2,5))
    cn=np.zeros((n,5,2))
    rng=np.random.default_rng(seed)
    for _ in range(draws):
        ids=[rng.choice(len(t["x"]),RAREFY,replace=False) for t in taxa]
        x,y,geo=(np.stack([t[k][p] for t,p in zip(taxa,ids)]) for k in ("x","y","geo"))
        for h,(a,b) in enumerate(zip(i,j)):
            ds,f,m=design(x,y,geo,a,b,within)
            for k,z in ds.items():
                for target,moment in zip(mats[k],centered_moments(z,f)):
                    target[h]+=moment/draws
            for k in range(5):
                for side,ok in enumerate((m[:,k]<=-CTX,m[:,k]>=CTX)):
                    cs[h,k,side]+=m[ok].sum(0)
                    cn[h,k,side]+=ok.sum()
    return dict(i=i,j=j,sector=sec,mats=mats,cs=cs,cn=cn)


def fitted(a,b,v):
    """Return raw slopes, predictor SD, outcome SD; fail closed if collinear."""
    sd=np.sqrt(np.clip(np.diagonal(a,axis1=-2,axis2=-1),0,None))
    sy=np.sqrt(np.clip(v,0,None))
    raw=np.full_like(b,np.nan)
    valid=(sd>1e-10).all(axis=1)&(sy>1e-10).all(axis=1)
    idx=np.flatnonzero(valid)
    if len(idx):
        s=sd[idx]
        corr=a[idx]/s[:,:,None]/s[:,None,:]
        eig=np.linalg.eigvalsh(corr)
        good=(eig[:,0]>1e-7)&(eig[:,-1]/np.maximum(eig[:,0],1e-20)<1e6)
        ix=idx[good]
        if len(ix):
            raw[ix]=np.linalg.solve(a[ix],b[ix])
    return raw,sd,sy


def weight_matrix(a,node):
    i,j=a["i"],a["j"]
    w=node[:,i].astype(float)
    if not np.array_equal(i,j):
        w*=node[:,j]
    return w


def weighted_fit(mats,w):
    n,p,_=mats[0].shape
    raw=[]; xs=[]; ys=[]
    for start in range(0,len(w),256):
        ww=w[start:start+256].copy()
        total=ww.sum(1)
        ww=np.divide(ww,total[:,None],out=np.zeros_like(ww),where=total[:,None]>0)
        a=(ww@mats[0].reshape(n,-1)).reshape(-1,p,p)
        b=(ww@mats[1].reshape(n,-1)).reshape(-1,p,4)
        v=ww@mats[2]
        r,s,t=fitted(a,b,v)
        raw.append(r);xs.append(s);ys.append(t)
    return tuple(np.concatenate(v,axis=0) for v in (raw,xs,ys))


def statistics(samples):
    point=samples[0]
    v=samples[1:]
    v=v[np.isfinite(v)]
    if not np.isfinite(point) or len(v)<.9*(len(samples)-1):
        return point,np.nan,np.nan,np.nan,len(v)
    lo,hi=np.quantile(v,[.025,.975])
    p=(1+np.count_nonzero(np.abs(v-point)>=abs(point)))/(1+len(v))
    return point,lo,hi,p,len(v)


def context_centroids(a):
    out=[]
    for k in range(5):
        for side in range(2):
            n=a["cn"][:,k,side]
            ok=n>=DRAWS # >= one dyad per draw on average; descriptive only
            good=support(a["i"],a["j"],ok)
            count=int(ok.sum())
            nt=int(np.unique(np.r_[a["i"][ok],a["j"][ok]]).size)
            center=np.mean(a["cs"][ok,k,side]/n[ok,None],axis=0) if good else np.full(5,np.nan)
            out.append((k,side,center,count,nt))
    return out


def summarize(a,deg,within,nboot=NBOOT):
    sec=a["sector"]
    node=taxon_weights(sec,nboot,np.random.default_rng(SEED))
    w=weight_matrix(a,node)
    omit=np.repeat(node[:1],len(np.unique(sec)),axis=0)
    for row,s in zip(omit,np.unique(sec)):
        row[sec==s]=0
    wo=weight_matrix(a,omit)
    ok_o=np.array([support(a["i"],a["j"],q>0) for q in wo])
    level="within_taxon" if within else "cross_sector_taxon_pair"
    rows=[];contexts=[];diagnostics=[]
    for model,mats in a["mats"].items():
        raw,sd,sy=weighted_fit(mats,np.vstack([w,wo]))
        # Use original climate-midpoint z units for the modifier.
        # Axis model standardized slope; context interaction = change in
        # standardized climate-distance slope per +1 pooled cell z unit.
        if model=="axis":
            effects=raw[:,:5]*sd[:,:5,None]/sy[:,None,:]
        else:
            effects=raw[:,7:12]*sd[:,0,None,None]/sy[:,None,:]
        sample=effects[:nboot+1]
        leave=effects[nboot+1:][ok_o]
        point_group_ok=support(a["i"],a["j"],w[0]>0)
        if not point_group_ok:
            sample[:]=np.nan
        # report point-design maximum VIF / condition number
        aa=np.mean(mats[0],axis=0)
        s=np.sqrt(np.diag(aa))
        if np.all(s>1e-10):
            cc=aa/s[:,None]/s[None,:]
            cond=float(np.linalg.cond(cc))
            vif=float(np.diag(np.linalg.inv(cc)).max()) if cond<1e6 else np.nan
        else:
            cond=np.nan;vif=np.nan
        diagnostics.append(dict(degrees=deg,level=level,model=model,groups=len(a["i"]),taxa=len(sec),
                                design_condition=cond,max_vif=vif))
        for k,axis in enumerate(AXES):
            for t,endpoint in enumerate(ENDPOINTS):
                est,lo,hi,p,n=statistics(sample[:,k,t])
                lv=leave[:,k,t];lv=lv[np.isfinite(lv)]
                rows.append(dict(degrees=deg,level=level,model=model,axis=axis,endpoint=endpoint,
                    estimate=est,lo=lo,hi=hi,p=p,bootstrap_valid=n,groups=len(a["i"]),taxa=len(sec),
                    leave_valid=len(lv),leave_min=lv.min() if len(lv) else np.nan,
                    leave_max=lv.max() if len(lv) else np.nan))
        if model=="context":
            for k,side,center,ng,nt in context_centroids(a):
                # All other axes at their empirical joint context centroid,
                # not an unsupported Cartesian combination of climates.
                slopes=(raw[:nboot+1,0,:]+np.einsum("bkt,k->bt",raw[:nboot+1,7:12,:],center))*sd[:nboot+1,0,None]/sy[:nboot+1]
                for t,endpoint in enumerate(ENDPOINTS):
                    est,lo,hi,_,n=statistics(slopes[:,t])
                    contexts.append(dict(degrees=deg,level=level,axis=AXES[k],context=("low","high")[side],
                        endpoint=endpoint,estimate=est,lo=lo,hi=hi,groups=ng,taxa=nt,
                        focal_context_mean=center[k],bootstrap_valid=n))
    return rows,contexts,diagnostics


def main():
    from analysis.v4.s1_climate_trait_hypervolume import load_source,geo_aggregate,standardise_cells
    from analysis.v4.s1_h3_climate_analogue_alignment import geographic_sector
    p=argparse.ArgumentParser()
    for name in ("source","receipt","out"):
        p.add_argument("--"+name,type=Path,required=True)
    args=p.parse_args()
    d,provenance=load_source(args.source,args.receipt,EXTRA)
    if len(d)!=157822: raise ValueError("SOURCE_COHORT_DRIFT")
    rows=[];ctx=[];diag=[];coverage=[]
    for deg,expected in ((1,(63,7117)),(5,(31,814))):
        cells,_=geo_aggregate(d,deg,EXTRA)
        z,_=standardise_cells(cells,EXTRA)
        taxa=[]
        for _,t in z.groupby("accepted_key",sort=True):
            if len(t)<RAREFY: continue
            sec=geographic_sector(t.longitude.to_numpy(float))
            taxa.append(dict(sector=np.bincount(sec,minlength=3).argmax(),
                x=t[["_z0","_z1","_z2","_z6","_z7"]].to_numpy(float),
                y=t[["_z3","_z4","_z5"]].to_numpy(float),
                geo=t[["latitude","longitude"]].to_numpy(float)))
        if (len(taxa),len(z))!=expected: raise ValueError("CELL_COHORT_DRIFT")
        coverage.append(dict(degrees=deg,taxa=len(taxa),cells=len(z)))
        for within in (True,False):
            a=assemble(taxa,within)
            r,c,g=summarize(a,deg,within)
            rows.extend(r);ctx.extend(c);diag.extend(g)
    t=pd.DataFrame(rows);c=pd.DataFrame(ctx);g=pd.DataFrame(diag)
    t["holm"]=np.nan
    for joint in (True,False):
        m=t.endpoint.eq("joint")==joint
        vals=t.loc[m,"p"]
        t.loc[m,"holm"]=np.where(vals.notna(),multipletests(vals.fillna(1),method="holm")[1],np.nan)
    assert (len(t),len(c),len(g))==(160,160,8)
    args.out.mkdir(parents=True,exist_ok=True)
    t.to_csv(args.out/"part1_climate_axes_context_tests.csv",index=False)
    c.to_csv(args.out/"part1_climate_context_slopes_descriptive.csv",index=False)
    g.to_csv(args.out/"part1_climate_context_diagnostics.csv",index=False)
    (args.out/"part1_climate_context_receipt.json").write_text(json.dumps(dict(
        status="exploratory_post_result",source=provenance,coverage=coverage,
        draws=DRAWS,bootstrap=NBOOT,axis_order=AXES,primary_joint_family=40,
        component_family=120,context_threshold_cell_z=CTX,
        context_slopes_descriptive_pointwise=True,
        context_interactions_control_geo_interactions=True,
        no_causal_evolutionary_inference=True),indent=2)+"\n")
    print("TESTS_CSV_BEGIN\n"+t.to_csv(index=False,float_format="%.8g")+"TESTS_CSV_END",flush=True)
    print("CONTEXT_CSV_BEGIN\n"+c.to_csv(index=False,float_format="%.8g")+"CONTEXT_CSV_END",flush=True)
    print("DIAGNOSTICS_CSV_BEGIN\n"+g.to_csv(index=False,float_format="%.8g")+"DIAGNOSTICS_CSV_END",flush=True)


if __name__=="__main__": main()
