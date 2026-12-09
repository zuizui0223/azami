"""V19 R1: direct observed continuous regional distributions, not a fitted
Wendland response. Fixed legacy geographic grains, common five-axis/three-trait
cohort, finite-sample corrected distances, direction-neutral contrasts.
Only aggregate outputs. No independent-individual or causal interpretation.
"""
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from analysis.v5 import part1_common_scale_bridge as B
from analysis.v5 import part1_bidirectional_distance as D
from analysis.v4.s1_h3_climate_analogue_alignment import geographic_sector

SEED=20261209
DRAWS=24
RARE=8
CAP=16
MIN_CELL=4
MIN_TAXON=40
BOOT=1999
METRICS=("energy_joint","energy_angle","energy_chroma","energy_outline",
         "mean_shift_sq","marginal_variance_shift_sq","offdiag_covariance_shift_sq","median_euclidean")
TERMS=("climate_distance","geographic_distance","analogue_minus_control")
UP=np.triu_indices(3,1)

def cells_by_taxon(d,deg,center,sd):
    """Original angular grain, common scale, cells chosen without trait values.
    Retain >=4 eligible records per cell for two independent >=2 record halves.
    A taxon needs >=8 retained cells and >=40 retained records.
    """
    xyz=d[["latitude","longitude"]].to_numpy(float)
    arr=(d[list(B.CLIMATE+B.EXTRA)+list(B.PHENOTYPE)].to_numpy(float)-center)/sd
    kk=B.codes(xyz,deg)
    g=pd.factorize(d.accepted_key,sort=True)[0]
    order=np.lexsort((kk[:,1],kk[:,0],g))
    labels=np.column_stack((g,kk))[order]
    starts=np.r_[0,1+np.flatnonzero((labels[1:]!=labels[:-1]).any(1)),len(order)]
    groups={};raw_n=len(starts)-1;eligible_n=0;eligible_records=0
    for a,b in zip(starts[:-1],starts[1:]):
        if b-a<MIN_CELL:continue
        ix=order[a:b]
        eligible_n+=1;eligible_records+=len(ix)
        groups.setdefault(int(g[ix[0]]),[]).append(
            dict(x=np.median(arr[ix,:5],axis=0),y=arr[ix,5:],
                 median=np.median(arr[ix,5:],axis=0),geo=np.median(xyz[ix],axis=0)))
    taxa=[];cell_count=0;records=0
    for group,cells in sorted(groups.items()):
        n=sum(len(c["y"]) for c in cells)
        if len(cells)<RARE or n<MIN_TAXON:continue
        longitudes=np.array([c["geo"][1] for c in cells])
        sector=int(np.bincount(geographic_sector(longitudes),minlength=3).argmax())
        taxa.append(dict(cells=cells,sector=sector))
        records+=n;cell_count+=len(cells)
    coverage=dict(degrees=deg,source_records=len(d),candidate_taxa=int(np.unique(g).size),
                  all_cells=raw_n,cells_min4=eligible_n,records_in_min4_cells=eligible_records,
                  taxa_min4_cells=len(groups),eligible_taxa=len(taxa),
                  eligible_cells=cell_count,eligible_records=records)
    return taxa,coverage

def sample_cell(c,rng):
    m=min(len(c["y"]),CAP)
    y=c["y"][rng.choice(len(c["y"]),m,replace=False)]
    z=np.zeros((CAP,3));z[:m]=y
    mask=np.arange(CAP)<m
    delta=np.abs(y[:,None,:]-y[None,:,:])
    a=np.concatenate(([np.linalg.norm(delta,axis=-1).sum()],delta.sum((0,1))))/(m*(m-1))
    h=m//2
    aa,bb=y[:h],y[h:]
    return dict(z=z,mask=mask,m=m,within=a,x=c["x"],geo=c["geo"],median=c["median"],
                mu1=aa.mean(0),mu2=bb.mean(0),c1=np.cov(aa,rowvar=False),c2=np.cov(bb,rowvar=False))

def array_cells(taxa,rng):
    out=[sample_cell(t["cells"][i],rng) for t in taxa
         for i in rng.choice(len(t["cells"]),RARE,replace=False)]
    return {k:np.stack([c[k] for c in out]) for k in out[0]}

def metrics(c,i,j):
    """U-statistic energy (can be negative in finite samples). The three
    moment contrasts are cross-products of differences from disjoint halves,
    estimating squared differences of means/variances/off-diagonal covariances
    under independent record sampling, not a decomposition of energy.
    Off-diagonal covariance is NOT pure correlation/dependence.
    """
    delta=np.abs(c["z"][i,:,None,:]-c["z"][j,None,:,:])
    mask=c["mask"][i,:,None]&c["mask"][j,None,:]
    denom=c["m"][i]*c["m"][j]
    cross=np.concatenate(((np.linalg.norm(delta,axis=-1)*mask).sum((1,2))[:,None],
                          (delta*mask[:,:,:,None]).sum((1,2))),axis=1)/denom[:,None]
    en=2*cross-c["within"][i]-c["within"][j]
    a,b=c["mu1"][i]-c["mu1"][j],c["mu2"][i]-c["mu2"][j]
    mean=(a*b).sum(1)
    a,b=c["c1"][i]-c["c1"][j],c["c2"][i]-c["c2"][j]
    var=(np.diagonal(a,axis1=1,axis2=2)*np.diagonal(b,axis1=1,axis2=2)).sum(1)
    off=(a[:,UP[0],UP[1]]*b[:,UP[0],UP[1]]).sum(1)
    med=np.linalg.norm(c["median"][i]-c["median"][j],axis=1)
    return np.column_stack((en,mean,var,off,med))

def group_stats(c,a,b,within):
    uu,vv=np.triu_indices(RARE,1) if within else np.indices((RARE,RARE)).reshape(2,-1)
    i=(a[:,None]*RARE+uu).ravel();j=(b[:,None]*RARE+vv).ravel()
    xd=np.linalg.norm(c["x"][i]-c["x"][j],axis=1)/np.sqrt(5)
    gd=np.log1p(D.great_circle(c["geo"][i],c["geo"][j])/100)
    x=np.column_stack((xd,gd)).reshape(len(a),len(uu),2)
    y=metrics(c,i,j).reshape(len(a),len(uu),len(METRICS))
    xx=x-x.mean(1,keepdims=True);yy=y-y.mean(1,keepdims=True)
    q=np.einsum("gni,gnj->gij",xx,xx)/len(uu)
    r=np.einsum("gni,gnj->gij",xx,yy)/len(uu)
    ac=np.full((len(a),len(METRICS)),np.nan);n=np.zeros(len(a),int)
    for k in range(len(a)):
        m=D.analogue_contrast(x[k],y[k])
        if m is not None:ac[k],n[k]=m
    return q,r,ac,n

def pooled(xx,xy,ac,eligible,a,b,W):
    # Shared taxon-node weights for all incident dyads and all metrics.
    w=(W[:,a] if np.array_equal(a,b) else W[:,a]*W[:,b]).astype(float)
    den=w.sum(1)
    q=np.einsum("bg,gij->bij",w,xx)
    r=np.einsum("bg,gij->bij",w,xy)
    eig=np.linalg.eigvalsh(q)
    good=(den>0)&(eig[:,0]>1e-10)&(eig[:,1]<1e8*eig[:,0])&((w>0).sum(1)>=3)
    out=np.full((len(w),3,len(METRICS)),np.nan)
    if good.any():out[good,:2]=np.linalg.solve(q[good],r[good])
    ok=eligible
    if ok.any():
        v=w[:,ok];z=v.sum(1)
        use=(z>0)&((v>0).sum(1)>=3)
        out[use,2]=(v[use]@ac[ok])/z[use,None]
    if not D.support(a,b,np.ones(len(a),bool)):out[:,:2]=np.nan
    if not D.support(a,b,ok):out[:,2]=np.nan
    return out

def analyze(taxa,deg):
    rows=[]
    sector=np.array([t["sector"] for t in taxa],int)
    W=D.taxon_weights(sector,BOOT,np.random.default_rng(SEED)) if len(taxa) else None
    rng=np.random.default_rng(SEED+deg)
    specs=[]
    for within in (True,False):
        a,b=D.groups_for(sector,within)
        specs.append(dict(within=within,a=a,b=b,xx=np.zeros((len(a),2,2)),
                          xy=np.zeros((len(a),2,len(METRICS))),ac=np.zeros((len(a),len(METRICS))),
                          nd=np.zeros(len(a),int),matches=np.zeros(len(a),int)))
    if len(taxa):
        for draw in range(DRAWS):
            c=array_cells(taxa,rng)
            for s in specs:
                a,b=s["a"],s["b"]
                for start in range(0,len(a),32):
                    sl=slice(start,min(start+32,len(a)))
                    q,r,ac,n=group_stats(c,a[sl],b[sl],s["within"])
                    s["xx"][sl]+=q;s["xy"][sl]+=r
                    s["ac"][sl]+=np.nan_to_num(ac,nan=0.)
                    s["nd"][sl]+=n>0;s["matches"][sl]+=n
            if (draw+1)%8==0:print("grain",deg,"completed draws",draw+1,flush=True)
    for s in specs:
        a,b=s["a"],s["b"];ok=s["nd"]>=DRAWS//2
        if len(a):
            ac=np.divide(s["ac"],s["nd"][:,None],out=np.zeros_like(s["ac"]),where=s["nd"][:,None]>0)
            v=pooled(s["xx"]/DRAWS,s["xy"]/DRAWS,ac,ok,a,b,W)
        else:v=np.full((BOOT+1,3,len(METRICS)),np.nan)
        for k,term in enumerate(TERMS):
            support=ok if k==2 else np.ones(len(a),bool)
            for j,metric in enumerate(METRICS):
                z=v[1:,k,j];z=z[np.isfinite(z)]
                lo,hi=np.quantile(z,[.025,.975]) if len(z)>=.9*BOOT and np.isfinite(v[0,k,j]) else (np.nan,np.nan)
                rows.append(dict(degrees=deg,level="within_taxon" if s["within"] else "cross_sector_taxon_pair",
                                 term=term,metric=metric,estimate=v[0,k,j],lo=lo,hi=hi,
                                 bootstrap_valid=len(z),groups=int(support.sum()),
                                 taxa=int(np.unique(np.r_[a[support],b[support]]).size),
                                 matched_pairs=int(s["matches"][support].sum()) if k==2 else 0))
    return rows

def self_test():
    rng=np.random.default_rng(77)
    def cell(y):
        return dict(y=y,x=np.zeros(5),geo=np.zeros(2),median=np.median(y,axis=0))
    a=rng.normal(size=(7,3));b=rng.normal(size=(11,3))+1.
    c0,c1=[sample_cell(cell(y),rng) for y in (a,b)]
    c={k:np.stack((c0[k],c1[k])) for k in c0}
    q=metrics(c,np.array([0]),np.array([1]))[0]
    for j,axis in enumerate((slice(None),0,1,2)):
        aa=a[:,axis].reshape(len(a),-1);bb=b[:,axis].reshape(len(b),-1)
        ref=2*cdist(aa,bb).mean()-cdist(aa,aa).sum()/(len(a)*(len(a)-1))-cdist(bb,bb).sum()/(len(b)*(len(b)-1))
        np.testing.assert_allclose(q[j],ref,atol=1e-12)
    # Exact deterministic center shift; zero variance/covariance shift.
    a=np.zeros((4,3));b=np.tile([1.,2.,3.],(4,1))
    cc=[sample_cell(cell(y),rng) for y in (a,b)]
    c={k:np.stack([r[k] for r in cc]) for k in cc[0]}
    q=metrics(c,np.array([0]),np.array([1]))[0]
    np.testing.assert_allclose(q,[2*np.sqrt(14),2,4,6,14,0,0,np.sqrt(14)])
    # Real moment/distance engine on synthetic spatial cells; no ecological claim.
    taxa=[]
    for t in range(22):
        cells=[]
        for j in range(9):
            x=rng.normal(size=5)
            y=rng.normal(size=(4+j%3,3))+x[:3]
            cells.append(dict(y=y,x=x,geo=np.array([t-10.,j+t%2*80.]),median=np.median(y,axis=0)))
        taxa.append(dict(cells=cells,sector=t%2))
    c=array_cells(taxa,rng)
    aa,bb=D.groups_for(np.array([t["sector"] for t in taxa]),True)
    xx,xy,ac,n=group_stats(c,aa,bb,True)
    v=pooled(xx,xy,np.nan_to_num(ac),n>0,aa,bb,np.ones((1,len(taxa))))
    assert np.isfinite(v[0,:2]).all()
    print("PASS exact U-energy, unequal n, split moment identities, group regression and support checks",flush=True)

def main():
    ap=argparse.ArgumentParser()
    for k in ("source","receipt","out"):ap.add_argument("--"+k,type=Path,required=True)
    a=ap.parse_args()
    d,_=B.load_source(a.source,a.receipt,B.EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    _,center,sd=B.prepare(d,"photo_equal")
    rows=[];coverage=[]
    for deg in (1,5):
        taxa,c=cells_by_taxon(d,deg,center,sd)
        coverage.append(c)
        print("coverage",c,flush=True)
        rows.extend(analyze(taxa,deg))
    f=pd.DataFrame(rows);co=pd.DataFrame(coverage)
    a.out.mkdir(parents=True,exist_ok=True)
    f.to_csv(a.out/"observed_distribution_distances.csv",index=False)
    co.to_csv(a.out/"coverage.csv",index=False)
    print(f.to_string(index=False),flush=True)
    receipt=dict(status="COMPLETE",records=len(d),candidate_taxa=242,grains=[1,5],
                 min_records_cell=MIN_CELL,min_cells_taxon=RARE,min_records_taxon=MIN_TAXON,cap_per_cell=CAP,draws=DRAWS,
                 climate_axes=list(B.AXES),traits=list(B.TRAITS),common_scale="equal-taxon all common eligible records",
                 energy="U-statistic 2 cross-minus within distinct pairs; negative finite estimates retained",
                 moment_metrics="split-sample cross-products, not additive energy components or correlation",
                 comparisons="within-taxon, cross-dominant-longitude-sector taxon pairs, equal group, direction-neutral",
                 uncertainty="conditional shared taxon-node resampling; not spatially calibrated or source-record-refit",
                 bootstrap=BOOT,no_new_significance_test=True,no_model_predictions=True,aggregate_only=True)
    (a.out/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
if __name__=="__main__":
    import sys
    if "--self-test" in sys.argv:self_test()
    else:main()
