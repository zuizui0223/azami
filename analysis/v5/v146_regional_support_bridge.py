"""V14.6 legacy regional aggregation bridge; no raw exports or new endpoints."""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.sparse import csr_matrix
from analysis.v4.s1_climate_trait_hypervolume import load_source,geo_aggregate,standardise_cells,CLIMATE,PHENOTYPE
from analysis.v4 import s1_h3_climate_analogue_alignment as H
EXTRA=("chelsa_bio04","chelsa_bio15")
COLS=CLIMATE+EXTRA+PHENOTYPE
AXES=("annual_rain","mean_temperature","radiation","temperature_seasonality","precipitation_seasonality")
TRAITS=("angle","chroma","outline")
R=6371.0088
THRESH=.9*np.sqrt(5/3)
EXPECTED={1:(63,7117,153843,.083954,.030485,.117065,.205943),
          5:(31,814,132998,.238610,.066621,.182860,.226287)}

def xyz(geo):
    a,b=np.radians(geo).T
    return np.column_stack([np.cos(a)*np.cos(b),np.cos(a)*np.sin(b),np.sin(a)])

def wmedian(z,w):
    ix=np.argsort(z,axis=0,kind="stable")
    x=np.take_along_axis(z,ix,axis=0)
    q=np.cumsum(w[ix],axis=0)
    mid=q[-1]/2
    j=(q<mid).sum(0);c=np.arange(z.shape[1])
    k=np.minimum(j+1,len(z)-1)
    return np.where(np.isclose(q[j,c],mid,rtol=1e-13,atol=0),(x[j,c]+x[k,c])/2,x[j,c])

def kernel(z,pos,centers,h):
    tree=cKDTree(pos);med=[];ess=[];rows=[];cols=[];weights=[]
    chord=2*np.sin(3*h/(2*R))
    for i,c in enumerate(centers):
        k=np.asarray(tree.query_ball_point(c,chord+1e-12),int)
        d=2*R*np.arcsin(np.clip(np.linalg.norm(pos[k]-c,axis=1)/2,0,1))
        keep=d<=3*h+1e-8;k=k[keep];d=d[keep]
        w=np.exp(-.5*(d/h)**2);w/=w.sum()
        med.append(wmedian(z[k],w));ess.append(1/(w@w))
        rows.extend([i]*len(k));cols.extend(k.tolist());weights.extend(w.tolist())
    W=csr_matrix((weights,(rows,cols)),shape=(len(centers),len(z)))
    np.testing.assert_allclose(np.asarray(W.sum(1)).ravel(),1,atol=1e-12)
    return np.stack(med),np.asarray(ess),W

def prepare(d,deg):
    cells,_=geo_aggregate(d,deg,EXTRA)
    cells,scale=standardise_cells(cells,EXTRA)
    m=np.array([scale["global_mean"][c] for c in COLS]);s=np.array([scale["global_sd"][c] for c in COLS])
    h=111.195*deg/np.sqrt(12);taxa=[]
    for key,cell in cells.groupby("accepted_key",sort=True):
        raw=d.loc[d.accepted_key.eq(key)].copy().reset_index(drop=True)
        raw["_latcell"]=np.floor((raw.latitude+90)/deg).astype(int)
        raw["_loncell"]=np.floor((raw.longitude+180)/deg).astype(int)
        pos=xyz(raw[["latitude","longitude"]].to_numpy(float))
        lookup=raw.groupby(["_latcell","_loncell"],sort=True).indices
        centers=[]
        for a,b in cell[["_latcell","_loncell"]].itertuples(index=False,name=None):
            ii=lookup[(a,b)];center=pos[ii].mean(0)
            centers.append(ii[np.argmax(pos[ii]@center)])
        z=(raw[list(COLS)].to_numpy(float)-m)/s
        old=(cell[list(COLS)].to_numpy(float)-m)/s
        sm,ess,W=kernel(z,pos,pos[centers],h)
        sec=int(np.argmax(np.bincount(H.geographic_sector(cell.longitude),minlength=3)))
        taxa.append(dict(old=old,anchor=z[centers],smooth=sm,ess=ess,W=W,sector=sec,n=len(raw)))
    assert (len(taxa),len(cells),sum(t["n"] for t in taxa))==EXPECTED[deg][:3]
    return taxa,h

def endpoints(a,b):
    v=np.abs(a-b)
    return np.concatenate([np.linalg.norm(v,axis=-1,keepdims=True),v],axis=-1)

def contrast(d,m):
    return d.mean(1)-(d*m[...,None]).sum(1)/m.sum(1)[:,None]

def qualify(mask,within):
    if within:return (mask.sum(1)>=2)&(mask.sum(1)<mask.shape[1])
    q=mask.reshape(-1,8,8)
    return (q.sum((1,2))>=3)&(q.any(1).sum(1)>=2)&(q.any(2).sum(1)>=2)

def signed(x,y,i,j):
    dx=(x[i,:,None,:]-x[j,None,:,:]).reshape(-1,64,5)
    dy=(y[i,:,None,:]-y[j,None,:,:]).reshape(-1,64,3)
    dx-=dx.mean(1,keepdims=True);dy-=dy.mean(1,keepdims=True)
    return (np.einsum("gni,gnj->ij",dx,dx)/(64*len(i)),
            np.einsum("gni,gnj->ij",dx,dy)/(64*len(i)))

def run(taxa,deg,h):
    rng=np.random.default_rng(20261109)
    u,v=np.triu_indices(8,1);a,b=np.indices((8,8)).reshape(2,-1)
    sector=np.array([t["sector"] for t in taxa])
    sums={};grams={};counts=[];overlap=[]
    def add(key,value):sums.setdefault(key,[]).append(value)
    for k in range(24):
        picks=[rng.choice(len(t["old"]),8,replace=False) for t in taxa]
        reps={name:np.stack([t[name][ix] for t,ix in zip(taxa,picks)]) for name in ("old","anchor","smooth")}
        x=reps["old"][...,:5];y=reps["old"][...,5:]
        pair,meta=H.matched_pairs(x,y,sector,THRESH)
        if meta["status"]!="qualified":continue
        i,j=pair["i"],pair["j"]
        for name,z in reps.items():grams.setdefault(name,[]).append(signed(z[...,:5],z[...,5:],i,j))
        for within in (True,False):
            if within:ii=jj=np.arange(len(taxa));aa,bb=u,v
            else:ii,jj=i,j;aa,bb=a,b
            masks={};dist={}
            for name,z in reps.items():
                p,q=z[ii[:,None],aa[None,:]],z[jj[:,None],bb[None,:]]
                masks[name]=np.linalg.norm(p[...,:5]-q[...,:5],axis=-1)<=THRESH
                dist[name]=endpoints(p[...,5:],q[...,5:])
            scope="within" if within else "among"
            base=qualify(masks["old"],within);assert base.any()
            for name in reps:
                add((scope,"fixed_legacy_labels",name),contrast(dist[name][base],masks["old"][base]).mean(0))
            for name in ("anchor","smooth"):
                use=base&qualify(masks[name],within)
                counts.append(dict(draw=k,scope=scope,comparison=name,old_groups=int(base.sum()),common_groups=int(use.sum())))
                if use.any():
                    add((scope,"common_"+name,"old"),contrast(dist["old"][use],masks["old"][use]).mean(0))
                    add((scope,"common_"+name,name),contrast(dist[name][use],masks[name][use]).mean(0))
        for t,ix in zip(taxa,picks):
            W=t["W"][ix];ss=np.sqrt(np.asarray(W.multiply(W).sum(1)).ravel())
            C=(W@W.T).toarray()/np.outer(ss,ss)
            overlap.append([C[u,v].mean(),np.mean(C[u,v]>1e-12),np.mean(t["ess"][ix]<5)])
    rows=[]
    for (scope,mode,name),values in sums.items():
        if len(values)<12:continue
        for ep,val in zip(("joint",)+TRAITS,np.mean(values,axis=0)):
            rows.append(dict(degrees=deg,h_km=h,result="R1",scope=scope,comparison=mode,
                             representation=name,endpoint=ep,axis="",estimate=val,draws=len(values)))
    betas={}
    for name,values in grams.items():
        assert len(values)>=12
        beta=np.linalg.solve(np.mean([q[0] for q in values],0),np.mean([q[1] for q in values],0));betas[name]=beta
        for a,ax in enumerate(AXES):
            for t,tr in enumerate(TRAITS):
                rows.append(dict(degrees=deg,h_km=h,result="R2",scope="within_taxon_pair",
                                 comparison="fixed_legacy_pairs",representation=name,endpoint=tr,axis=ax,
                                 estimate=beta[a,t],draws=len(values)))
    expected=EXPECTED[deg]
    np.testing.assert_allclose(betas["old"][[0,4],[0,1]],expected[5:],atol=5e-6,rtol=0)
    np.testing.assert_allclose(
        [np.mean(sums[(s,"fixed_legacy_labels","old")],axis=0)[0] for s in ("within","among")],
        expected[3:5],atol=5e-6,rtol=0)
    print("PASS original V14.3 point replay",deg,flush=True)
    sup=pd.DataFrame(counts).groupby(["scope","comparison"],as_index=False).agg(old_groups=("old_groups","mean"),common_groups=("common_groups","mean"))
    sup["degrees"]=deg;ov=np.mean(overlap,axis=0)
    diag=dict(degrees=deg,h_km=h,taxa=len(taxa),cells=sum(len(t["old"]) for t in taxa),observations=sum(t["n"] for t in taxa),
              median_taxon_median_ess=float(np.median([np.median(t["ess"]) for t in taxa])),
              mean_within_taxon_kernel_cosine=ov[0],fraction_nonzero_overlap=ov[1],fraction_anchor_ess_lt5=ov[2],
              qualified_draws=len(grams["old"]))
    return pd.DataFrame(rows),sup,diag

def self_test():
    z=np.array([[0.,3.],[2.,1.],[10.,0.],[12.,4.]])
    np.testing.assert_allclose(wmedian(z,np.ones(4)),np.median(z,axis=0))
    np.testing.assert_allclose(wmedian(z,np.array([1.,10.,1.,1.])),z[1])
    pos=xyz(np.array([[0.,179.9],[0.,-179.9],[0.,0.],[1.,179.9]]))
    med,ess,W=kernel(z,pos,pos[:2],32.1)
    assert W[0,1]>0 and W[0,2]==0 and np.all(ess>1)
    rng=np.random.default_rng(42)
    x=rng.normal(size=(4,8,5));coef=rng.normal(size=(5,3));y=x@coef
    xx,xy=signed(x,y,np.array([0,1,2]),np.array([1,2,3]))
    np.testing.assert_allclose(np.linalg.solve(xx,xy),coef,atol=1e-12)
    d=endpoints(np.array([[[1.,0.,0.],[3.,0.,0.]]]),np.zeros((1,2,3)))
    np.testing.assert_allclose(contrast(d,np.array([[True,False]])),[[1,1,0,0]])
    np.testing.assert_allclose(contrast(d,np.array([[False,True]])),[[-1,-1,0,0]])
    print("PASS synthetic median, spherical support, signed regression, both R1 directions",flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true")
    for name in ("source","receipt","out"):p.add_argument("--"+name,type=Path)
    a=p.parse_args();self_test()
    if a.self_test:return
    if any(v is None for v in (a.source,a.receipt,a.out)):p.error("source receipt out required")
    d,prov=load_source(a.source,a.receipt,EXTRA);assert (len(d),d.accepted_key.nunique())==(157822,242)
    rows=[];sup=[];diag=[]
    for deg in (1,5):
        taxa,h=prepare(d,deg);r,s,q=run(taxa,deg,h)
        rows.append(r);sup.append(s);diag.append(q)
    a.out.mkdir(parents=True,exist_ok=True)
    for n,t in {"estimates":pd.concat(rows,ignore_index=True),"support":pd.concat(sup,ignore_index=True),"overlap":pd.DataFrame(diag)}.items():
        t.to_csv(a.out/(n+".csv"),index=False)
        print(n.upper()+"_BEGIN\n"+t.to_csv(index=False,float_format="%.10g")+n.upper()+"_END",flush=True)
    (a.out/"receipt.json").write_text(json.dumps(dict(status="legacy_representation_bridge",source=prov,
        not_same_head=True,not_new_scientific_result=True,draws=24,seed=20261109,original_cell_equal_target=True,
        anchor="actual record nearest spherical cell centroid",kernel="Gaussian great-circle, 3h truncation",
        old_scales_per_grain=True,uncertainty="not estimated; overlap diagnostic only",no_raw_exports=True),indent=2)+"\n")
if __name__=="__main__":main()
