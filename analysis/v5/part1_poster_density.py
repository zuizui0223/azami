"""Aggregate density panels for a photograph-based native-trait poster.
No new tests; no cell-, observation- or taxon-level records exported.
"""
import argparse,json
from pathlib import Path
import numpy as np
from analysis.v5.part1_bidirectional_distance import EXTRA,RAREFY,DRAWS,ANALOGUE_RMS,GEO_TOL,groups_for,group_distances
from analysis.v5.part1_poster_distance_curves import cohort,draws
from analysis.v5.part1_climate_axes_context import design
from analysis.v4.s1_climate_trait_hypervolume import load_source,geo_aggregate,standardise_cells

def matched_grid(taxa):
    sec=np.array([t["sector"] for t in taxa])
    out={}
    for within in (True,False):
        i,j=groups_for(sec,within)
        sums=np.zeros((len(i),2));n=np.zeros(len(i),int)
        for x,y,geo in draws(taxa):
            for k,(a,b) in enumerate(zip(i,j)):
                d,f=group_distances(x,y,geo,a,b,within)
                near=np.flatnonzero(d[:,0]<=ANALOGUE_RMS)
                far=np.flatnonzero(d[:,0]>ANALOGUE_RMS)
                if not len(near) or not len(far):continue
                gap=np.abs(d[near,1,None]-d[far,1]);best=gap.min(1);ok=best<=GEO_TOL
                if not ok.any():continue
                ties=np.isclose(gap[ok],best[ok,None],rtol=0,atol=1e-12)
                ref=(ties@f[far,0])/ties.sum(1)
                sums[k]+=[ref.mean(),f[near[ok],0].mean()];n[k]+=1
        ok=n>=(DRAWS+1)//2
        v=sums[ok]/n[ok,None]
        delta=v[:,1]-v[:,0]
        # Broad grid; retain counts, not individual group values.
        lim=max(4.,np.ceil(v.max()*2)/2); e=np.linspace(0,lim,13)
        h=np.histogram2d(v[:,0],v[:,1],bins=[e,e])[0].astype(int)
        assert h.sum()==len(v)
        expected=(-.261276664,30,22,8) if within else (-.102034852,123,80,43)
        assert np.isclose(delta.mean(),expected[0],atol=2e-6)
        assert (len(v),(delta<0).sum(),(delta>0).sum())==expected[1:]
        out["within" if within else "between"]=dict(edges=e.tolist(),counts=h.T.tolist(),
            n=len(v),mean=v.mean(0).tolist(),delta=delta.mean(),lower=int((delta<0).sum()),higher=int((delta>0).sum()))
    return out

def partial_density(taxa,deg,kind,scale_x,scale_y,endpoint):
    X=[];Y=[];XC=[];YC=[]
    for x,y,geo in draws(taxa):
        for a in range(len(taxa)):
            if kind=="geography":
                z,f=group_distances(x,y,geo,a,a,True);k=1
            else:
                ds,f,_=design(x,y,geo,a,a,True);z=ds["axis"];k=4
            X.append(z);Y.append(f[:,endpoint]);XC.append(z-z.mean(0));YC.append(f[:,endpoint]-f[:,endpoint].mean())
    X,Y,XC,YC=map(np.concatenate,(X,Y,XC,YC))
    coef=np.linalg.solve(XC.T@XC,XC.T@YC)
    beta=coef[k]*XC[:,k].std()/YC.std()
    x=X[:,k]; adj=(YC-XC@coef+coef[k]*(x-x.mean())+Y.mean())*scale_y
    exp={("geography",0):.0779553073,("seasonality",3):.122018732,("seasonality",0):.135918823}[kind,endpoint]
    assert np.isclose(beta,exp,atol=2e-6)
    xe=np.linspace(0,x.max(),25)
    ye=np.linspace(adj.min(),adj.max(),25)
    h=np.histogram2d(x,adj,bins=[xe,ye])[0].astype(int)
    assert h.sum()==len(x)
    be=np.unique(np.quantile(x,np.linspace(0,1,8)))
    bx=[];by=[]
    for b,(l,r) in enumerate(zip(be[:-1],be[1:])):
        mask=(x>=l if b==0 else x>l)&(x<=r)
        bx.append(x[mask].mean());by.append(adj[mask].mean())
    return dict(x_edges=(xe*scale_x).tolist(),y_edges=ye.tolist(),counts=h.T.tolist(),n=len(x),
        bin_x=(np.array(bx)*scale_x).tolist(),bin_y=by,
        line_x=(np.array([0,x.max()])*scale_x).tolist(),
        line_y=((Y.mean()+coef[k]*(np.array([0,x.max()])-x.mean()))*scale_y).tolist(),
        beta=beta,degrees=deg,kind=kind,endpoint=endpoint,
        x_transform="log1p(km/100)" if kind=="geography" else "BIO15 difference")

def main():
    p=argparse.ArgumentParser()
    for n in ("source","receipt","out"):p.add_argument("--"+n,type=Path,required=True)
    a=p.parse_args();d,_=load_source(a.source,a.receipt,EXTRA);assert len(d)==157822
    result=dict(n_obs=len(d),native_traits={})
    for key,col in [("angle","orientation_image_vertical_angle"),("chroma","corolla_lab_chroma"),("outline","capitulum_outline_aspect_ratio")]:
        v=d[col].to_numpy(float)
        q=np.quantile(v,[0,.05,.25,.5,.75,.95,1])
        # Aggregate histogram over central 98% to prevent rare extreme values
        # from dominating the visible axis; keep and disclose omitted tails.
        l,r=np.quantile(v,[.01,.99]);e=np.linspace(l,r,25)
        h=np.histogram(v,e)[0]
        result["native_traits"][key]=dict(quantiles=q.tolist(),edges=e.tolist(),counts=h.tolist(),shown=int(h.sum()))
    for deg,expected in [(1,(63,7117)),(5,(31,814))]:
        c,_=geo_aggregate(d,deg,EXTRA);z,meta=standardise_cells(c,EXTRA)
        taxa=cohort(z);assert (len(taxa),len(z))==expected
        if deg==1:
            result["geo"]=partial_density(taxa,deg,"geography",1,1,0)
        else:
            result["match"]=matched_grid(taxa)
            sx=meta["global_sd"]["chelsa_bio15"]; sy=meta["global_sd"]["capitulum_outline_aspect_ratio"]
            result["season_outline"]=partial_density(taxa,deg,"seasonality",sx,sy,3)
            result["season_joint"]=partial_density(taxa,deg,"seasonality",sx,1,0)
    a.out.mkdir(parents=True,exist_ok=True)
    (a.out/"poster_density_aggregates.json").write_text(json.dumps(result,indent=2)+"\n")
    print("POSTER_DENSITY_BEGIN")
    for k,v in result.items():print(k+"="+json.dumps(v,separators=(",",":")))
    print("POSTER_DENSITY_END")
    print("PASS verified cohort, exact matched contrasts and distance coefficients, aggregate counts only")
if __name__=="__main__":main()
