"""Plot-only aggregates on the authenticated Part I source. No new significance tests.
Binned observations, exact existing partial regressions; no source IDs or rows exported.
"""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v5.part1_bidirectional_distance import EXTRA,RAREFY,DRAWS,ANALOGUE_RMS,groups_for,group_distances,great_circle,moments
from analysis.v5.part1_climate_axes_context import design,centered_moments
from analysis.v4 import s1_h3_climate_analogue_alignment as h
from analysis.v4.s1_climate_trait_hypervolume import load_source,geo_aggregate,standardise_cells


def cohort(z):
    taxa=[]
    for _,t in z.groupby("accepted_key",sort=True):
        if len(t)<RAREFY: continue
        sec=h.geographic_sector(t.longitude.to_numpy(float))
        taxa.append(dict(sector=np.bincount(sec,minlength=3).argmax(),
            x=t[["_z0","_z1","_z2","_z6","_z7"]].to_numpy(float),
            y=t[["_z3","_z4","_z5"]].to_numpy(float),
            geo=t[["latitude","longitude"]].to_numpy(float)))
    return taxa


def draws(taxa):
    rng=np.random.default_rng(20261109)
    for _ in range(DRAWS):
        ids=[rng.choice(len(t["x"]),RAREFY,replace=False) for t in taxa]
        yield tuple(np.stack([t[k][p] for t,p in zip(taxa,ids)]) for k in ("x","y","geo"))


def analogue_curves(taxa,deg):
    sec=np.array([t["sector"] for t in taxa])
    edges=[0,ANALOGUE_RMS,.8,1.1,1.5,2.0,np.inf]
    rows=[]
    for within in (True,False):
        acc=[[] for _ in range(len(edges)-1)]
        for x,y,geo in draws(taxa):
            if within:
                i,j=groups_for(sec,True)
            else:
                p,meta=h.matched_pairs(x,y,sec,ANALOGUE_RMS*np.sqrt(5))
                if meta["status"]!="qualified": continue
                i,j=p["i"],p["j"]
            cur=[[] for _ in acc]
            for a,b in zip(i,j):
                d,f=group_distances(x,y,geo,a,b,within)
                near=d[:,0]<=ANALOGUE_RMS
                if within and not (2<=near.sum()<len(near)): continue
                # Within each eligible group/draw subtract its all-pair mean.
                z=f[:,0]-f[:,0].mean()
                for k in range(len(acc)):
                    mask=(d[:,0]>=edges[k] if k==0 else d[:,0]>edges[k])&(d[:,0]<=edges[k+1])
                    if mask.any(): cur[k].append((d[mask,0].mean(),z[mask].mean()))
            for k,vals in enumerate(cur):
                if vals: acc[k].append((*np.mean(vals,axis=0),len(vals)))
        for k,vals in enumerate(acc):
            if len(vals)<12: continue
            x,y,n=np.mean(vals,axis=0)
            rows.append(dict(degrees=deg,level="within" if within else "between",bin=k,x=x,y=y,
                             mean_groups=n,draws=len(vals),edge_low=edges[k],
                             edge_high=edges[k+1] if np.isfinite(edges[k+1]) else np.nan))
    return rows


def partial_curve(taxa,deg,kind,scale,endpoint):
    # Reproduce the group/draw-centered covariance normal equations, equal group
    # and rarefaction weights, for existing distance and axis-distance models.
    sec=np.array([t["sector"] for t in taxa]); i,j=groups_for(sec,True)
    X=[];Y=[];XC=[];YC=[]
    for x,y,geo in draws(taxa):
        for a,b in zip(i,j):
            if kind=="geography":
                z,f=group_distances(x,y,geo,a,b,True); k=1
            else:
                ds,f,_=design(x,y,geo,a,b,True); z=ds["axis"]; k=4
            X.append(z);Y.append(f[:,endpoint]);XC.append(z-z.mean(0));YC.append(f[:,endpoint]-f[:,endpoint].mean())
    X,Y,XC,YC=map(np.concatenate,(X,Y,XC,YC))
    coef=np.linalg.solve(XC.T@XC,XC.T@YC)
    beta=coef[k]*XC[:,k].std()/YC.std()
    raw=X[:,k]
    # Partial residual at raw focal distance; preserve the grand response mean.
    # It is not the unadjusted observed distance and not a simulated datapoint.
    adjusted=YC-XC@coef+coef[k]*(raw-raw.mean())+Y.mean()
    if kind=="geography":
        back=lambda v: 100*np.expm1(v)
    else:
        back=lambda v: v*scale
    edges=np.unique(np.quantile(raw,np.linspace(0,1,8)))
    rows=[]
    for b,(low,high) in enumerate(zip(edges[:-1],edges[1:])):
        keep=(raw>=low if b==0 else raw>low)&(raw<=high)
        if not keep.any(): continue
        xx=raw[keep].mean()
        rows.append(dict(degrees=deg,kind=kind,endpoint=("joint","angle","chroma","outline")[endpoint],
            bin=b,x=float(back(xx)),y=float(adjusted[keep].mean()),
            fit=float(Y.mean()+coef[k]*(xx-raw.mean())),pairs=int(keep.sum()),
            x_low=float(back(low)),x_high=float(back(high)),beta=float(beta),
            overall_y=float(Y.mean())))
    return rows


def main():
    p=argparse.ArgumentParser()
    for n in ("source","receipt","out"): p.add_argument("--"+n,type=Path,required=True)
    a=p.parse_args()
    df,prov=load_source(a.source,a.receipt,EXTRA)
    assert len(df)==157822
    ar=[]; pr=[]
    for deg,expected in ((1,(63,7117)),(5,(31,814))):
        c,_=geo_aggregate(df,deg,EXTRA);z,meta=standardise_cells(c,EXTRA)
        taxa=cohort(z); assert (len(taxa),len(z))==expected
        if deg==5:
            ar.extend(analogue_curves(taxa,deg))
            pr.extend(partial_curve(taxa,deg,"seasonality",meta["global_sd"]["chelsa_bio15"],3))
            pr.extend(partial_curve(taxa,deg,"seasonality",meta["global_sd"]["chelsa_bio15"],0))
        if deg==1: pr.extend(partial_curve(taxa,deg,"geography",1.,0))
    ac=pd.DataFrame(ar);pc=pd.DataFrame(pr)
    # Regression coefficient match to the already archived empirical estimates.
    for kind,endpoint,expected in [("geography","joint",.077955),
                                   ("seasonality","outline",.12201873),
                                   ("seasonality","joint",.13591882)]:
        s=pc[(pc.kind==kind)&(pc.endpoint==endpoint)]
        assert len(s)==7 and np.allclose(s.beta,expected,atol=2e-6,rtol=0), (kind,endpoint,s.beta.to_list())
    near=ac[(ac.level=="within")&(ac.bin==0)].y.item()
    assert abs(near+.23860971009581933)<2e-6, near
    a.out.mkdir(parents=True,exist_ok=True)
    for tag,t,name in [("ANALOGUE",ac,"part1_poster_analogue_bins.csv"),("PARTIAL",pc,"part1_poster_partial_bins.csv")]:
        t.to_csv(a.out/name,index=False)
        print(tag+"_CSV_BEGIN\n"+t.to_csv(index=False,float_format="%.9g")+tag+"_CSV_END",flush=True)
    print("PASS source-matched aggregate plot points and existing coefficients",flush=True)

if __name__=="__main__": main()
