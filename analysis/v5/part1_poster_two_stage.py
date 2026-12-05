"""Two-stage poster panels: display the matched contrast in both directions.
Only group-level distribution counts and aggregate binned curves are exported.
No additional significance tests or raw observations are released.
"""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v5.part1_bidirectional_distance import EXTRA,RAREFY,DRAWS,ANALOGUE_RMS,GEO_TOL,groups_for,group_distances,analogue_contrast
from analysis.v5.part1_poster_distance_curves import cohort,draws,partial_curve
from analysis.v4.s1_climate_trait_hypervolume import load_source,geo_aggregate,standardise_cells


def match_distributions(taxa,deg):
    sec=np.array([t["sector"] for t in taxa])
    summary=[];hist=[]
    edges=np.array([-np.inf,-1,-.75,-.5,-.25,0,.25,.5,.75,1,np.inf])
    for within in (True,False):
        i,j=groups_for(sec,within)
        sums=np.zeros((len(i),2));n=np.zeros(len(i),int)
        for x,y,geo in draws(taxa):
            for k,(a,b) in enumerate(zip(i,j)):
                d,f=group_distances(x,y,geo,a,b,within)
                near=np.flatnonzero(d[:,0]<=ANALOGUE_RMS)
                far=np.flatnonzero(d[:,0]>ANALOGUE_RMS)
                if not len(near) or not len(far): continue
                gap=np.abs(d[near,1,None]-d[far,1])
                best=gap.min(1);valid=best<=GEO_TOL
                if not valid.any(): continue
                ties=np.isclose(gap[valid],best[valid,None],rtol=0,atol=1e-12)
                reference=(ties@f[far,0])/ties.sum(1)
                v=np.array([f[near[valid],0].mean(),reference.mean()])
                check=analogue_contrast(d,f)
                np.testing.assert_allclose(v[0]-v[1],check[0][0],atol=1e-12)
                sums[k]+=v;n[k]+=1
        ok=n>=(DRAWS+1)//2
        v=sums[ok]/n[ok,None]
        delta=v[:,0]-v[:,1]
        level="within" if within else "between"
        summary.append(dict(degrees=deg,level=level,groups=len(v),near=v[:,0].mean(),control=v[:,1].mean(),
          delta=delta.mean(),negative=int((delta<0).sum()),positive=int((delta>0).sum()),zero=int((delta==0).sum())))
        counts,_=np.histogram(delta,edges)
        assert counts.sum()==len(v)
        for k,count in enumerate(counts):
            hist.append(dict(degrees=deg,level=level,bin=k,lo=edges[k],hi=edges[k+1],count=int(count),groups=len(v)))
    return summary,hist


def main():
    p=argparse.ArgumentParser()
    for n in ("source","receipt","out"):p.add_argument("--"+n,type=Path,required=True)
    args=p.parse_args()
    df,_=load_source(args.source,args.receipt,EXTRA)
    assert len(df)==157822
    ss=[];hh=[];curves=[]
    for deg,expected in [(1,(63,7117)),(5,(31,814))]:
        c,_=geo_aggregate(df,deg,EXTRA);z,meta=standardise_cells(c,EXTRA)
        taxa=cohort(z);assert (len(taxa),len(z))==expected
        s,h=match_distributions(taxa,deg);ss.extend(s);hh.extend(h)
        if deg==1:curves.extend(partial_curve(taxa,deg,"geography",1.,0))
        else:
            scale=meta["global_sd"]["chelsa_bio15"]
            for endpoint in (0,3):
                v=partial_curve(taxa,deg,"seasonality",scale,endpoint)
                if endpoint==3:
                    # Convert adjusted outline distance from standardized units
                    # back to absolute differences in the original H/W ratio.
                    scale_y=meta["global_sd"]["capitulum_outline_aspect_ratio"]
                    for row in v:row["y_original"]=row["y"]*scale_y;row["fit_original"]=row["fit"]*scale_y
                curves.extend(v)
    s=pd.DataFrame(ss);h=pd.DataFrame(hh);c=pd.DataFrame(curves)
    assert len(s)==4 and len(h)==40 and len(c)==21
    expected=[-.038326,-.015939,-.261277,-.102035]
    np.testing.assert_allclose(s.delta,expected,atol=2e-6,rtol=0)
    np.testing.assert_array_equal(s.groups,[58,240,30,123])
    for kind,endpoint,beta in [("geography","joint",.077955),("seasonality","joint",.135919),("seasonality","outline",.122019)]:
        np.testing.assert_allclose(c[(c.kind==kind)&(c.endpoint==endpoint)].beta,beta,atol=2e-6,rtol=0)
    args.out.mkdir(parents=True,exist_ok=True)
    for tag,t in [("MATCH",s),("HIST",h),("CURVES",c)]:
        t.to_csv(args.out/("poster_"+tag.lower()+".csv"),index=False)
        print(tag+"_CSV_BEGIN\n"+t.to_csv(index=False,float_format="%.9g")+tag+"_CSV_END",flush=True)
    print("PASS exact matched effects, group counts and regression coefficients")
if __name__=="__main__":main()
