"""Observer-disjoint replicated regional within-taxon climate associations.

No cross-taxon analogue gate, rarefaction, new spatial scale or climate
selection. Same matched regions in A/B; equal taxon, equal region weights.
Uncertainty uses shared taxon resampling and geographic block multipliers.
"""
import argparse,hashlib,json
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v4.s1_climate_trait_hypervolume import standardise_cells
from analysis.v5 import v143_equalarea_taxonomy as old
from analysis.v5 import v143_single_spatial_support as meta

SEED=20261101
B=1999
BOOTSEED=20261209
GRAINS=(1,5)
XIDX=[0,1,2,6,7]
YIDX=[3,4,5]
AXES=("annual_rain","mean_temperature","radiation","temperature_seasonality","precipitation_seasonality")
TRAITS=("angle","chroma","outline")
MIN_HALF_OBSERVERS=3
KEYS=["accepted_key","_iy","_ix"]

def bit(x):
    return hashlib.sha256((str(SEED)+"|"+str(x)).encode()).digest()[0]&1

def blocks(lat,lon):
    return np.minimum(8,np.floor((np.asarray(lat)+90)/20).astype(int))*18+np.minimum(17,np.floor((np.asarray(lon)+180)/20).astype(int))

def prepare(f,deg):
    m=f[["accepted_key","latitude","longitude","user_id","half",*old.COLS]].copy()
    m["_iy"]=np.floor((m.latitude+90)/deg).astype(int)
    m["_ix"]=np.floor((m.longitude+180)/deg).astype(int)
    n0=m.groupby(KEYS,sort=True).ngroups
    # One summary per observer per taxon-cell. A median uses all their records,
    # not a randomly selected photo. Observer mass is equal within a half.
    obs=m.groupby(KEYS+["half","user_id"],sort=True,observed=True).agg(
        **{v:(v,"median") for v in old.COLS},records=("latitude","size")).reset_index()
    g=obs.groupby(KEYS+["half"],sort=True,observed=True)
    q=g.agg(**{v:(v,"median") for v in old.COLS},n_obs=("user_id","size"),records=("records","sum")).reset_index()
    q=q.loc[q.n_obs>=MIN_HALF_OBSERVERS]
    aa=q.loc[q.half==0].drop(columns="half")
    bb=q.loc[q.half==1].drop(columns="half")
    c=aa.merge(bb,on=KEYS,suffixes=("_A","_B"),validate="one_to_one")
    before=len(c)
    counts=c.groupby("accepted_key").size()
    # Two supported regions suffice for a contribution to the pooled
    # within-taxon covariance. No claim that each species has five estimable slopes.
    c=c.loc[c.accepted_key.isin(counts.index[counts>=2])].copy()
    A=c[[v+"_A" for v in old.COLS]].to_numpy(float)
    D=c[[v+"_B" for v in old.COLS]].to_numpy(float)
    c["block"]=blocks(-90+(c._iy+.5)*deg,-180+(c._ix+.5)*deg)
    r=dict(grain=deg,candidate_cells=n0,replicated_cells_before_taxon_gate=before,
        taxa=int(c.accepted_key.nunique()),regions=len(c),records_A=int(c.records_A.sum()),
        records_B=int(c.records_B.sum()),observer_cell_units_A=int(c.n_obs_A.sum()),
        observer_cell_units_B=int(c.n_obs_B.sum()),
        median_half_A_observers=float(c.n_obs_A.median()) if len(c) else None,
        median_half_B_observers=float(c.n_obs_B.median()) if len(c) else None,
        geo_blocks=int(c.block.nunique()))
    return c,A,D,r

def moments(x,y,w):
    # w is bootstrap-by-region; each row normalized within taxon.
    w=np.asarray(w,float)
    w=w/w.sum(1,keepdims=True)
    mx=w@x;my=w@y
    xx=np.einsum("bn,ni,nj->bij",w,x,x,optimize=True)-np.einsum("bi,bj->bij",mx,mx)
    xy=np.einsum("bn,ni,nj->bij",w,x,y,optimize=True)-np.einsum("bi,bj->bij",mx,my)
    yy=np.einsum("bn,ni,nj->bij",w,y,y,optimize=True)-np.einsum("bi,bj->bij",my,my)
    return xx,xy,yy

def solve(xx,xy):
    eig=np.linalg.eigvalsh(xx)
    ok=(eig[:,-1]>0)&(eig[:,0]>1e-10*eig[:,-1])
    z=np.full_like(xy,np.nan)
    z[ok]=np.linalg.solve(xx[ok],xy[ok])
    return z,ok

def pool(c,A,D,lookup,taxmult,blockmult):
    # Common regional X: mean of both observer-half climate medians.
    x=(A[:,XIDX]+D[:,XIDX])/2
    y=np.column_stack([A[:,YIDX],D[:,YIDX]])
    nboot=len(taxmult)
    xx=np.zeros((nboot,5,5));xy=np.zeros((nboot,5,6));yy=np.zeros((nboot,6,6));mass=np.zeros(nboot)
    for key,ids in c.groupby("accepted_key",sort=True).indices.items():
        ids=np.asarray(ids,int)
        m=taxmult[:,lookup[key]].astype(float)
        w=blockmult[:,c.block.to_numpy()[ids]]
        a,b,d=moments(x[ids],y[ids],w)
        xx+=m[:,None,None]*a;xy+=m[:,None,None]*b;yy+=m[:,None,None]*d
        mass+=m
    bet,ok=solve(xx,xy)
    diag=np.diagonal(yy,axis1=1,axis2=2)
    den=np.sqrt(np.maximum(0,diag[:,:3]*diag[:,3:]))
    r=np.divide(yy[:,np.arange(3),np.arange(3)+3],den,out=np.full((nboot,3),np.nan),where=den>0)
    return bet,ok,r,xx,mass

def derive(b):
    # Two directly estimated observer slopes; their exact average and
    # difference are linear contrasts on identical X and weights.
    a,d=b[:,:,:3],b[:,:,3:]
    return np.stack((a,d,(a+d)/2,a-d),axis=1)

def selftest():
    rng=np.random.default_rng(43)
    x=rng.normal(size=(16,5));beta=rng.normal(size=(5,3))
    y=np.column_stack([x@beta+3,x@beta-4])
    q,w,r=moments(x,y,np.ones((1,len(x))))
    b,ok=solve(q,w)
    assert ok.all()
    np.testing.assert_allclose(b[0,:,:3],beta,atol=1e-10)
    np.testing.assert_allclose(b[0,:,3:],beta,atol=1e-10)
    np.testing.assert_allclose(derive(b)[0,3],0,atol=1e-10)
    # Test center weighted covariance against explicit weighted differences.
    u=rng.uniform(.2,2,(1,len(x)));a,d,_=moments(x,y,u)
    ww=u[0]/u.sum();dx=x[:,None]-x[None,:];dy=y[:,None]-y[None,:]
    np.testing.assert_allclose(a[0],np.einsum("i,j,ijk,ijl->kl",ww,ww,dx,dx)/2,atol=1e-12)
    np.testing.assert_allclose(d[0],np.einsum("i,j,ijk,ijl->kl",ww,ww,dx,dy)/2,atol=1e-12)
    assert bit("observer")==bit("observer") and blocks([90,-90],[180,-180]).tolist()==[161,0]
    # Common observer IDs never appear in both halves, even across taxa.
    ids=pd.Series(["a","b","a","c"]);s=ids.map(bit)
    assert s.iloc[0]==s.iloc[2]
    print("PASS pooled within-taxon slopes, weighted covariance and observer split identity",flush=True)

def evaluate(frame,out):
    selftest()
    assert (len(frame),frame.accepted_key.nunique())==(157822,242)
    out=Path(out);out.mkdir(parents=True,exist_ok=False)
    f=frame.copy()
    m=meta.metadata(f)
    f["user_id"]=m.user_id
    assert f.user_id.notna().all()
    u={s:bit(s) for s in f.user_id.unique()}
    f["half"]=f.user_id.map(u)
    # Same global raw equal-taxon z reference at both grains and halves.
    _,sc=standardise_cells(f,old.EXTRA)
    mu=np.array([sc["global_mean"][v] for v in old.COLS])
    sd=np.array([sc["global_sd"][v] for v in old.COLS])
    keys=sorted(f.accepted_key.unique())
    lookup={k:i for i,k in enumerate(keys)}
    rng=np.random.default_rng(BOOTSEED)
    tm=np.vstack([np.ones(len(keys),int),rng.multinomial(len(keys),np.full(len(keys),1/len(keys)),size=B)])
    bm=np.vstack([np.ones(162),np.random.default_rng(BOOTSEED+1).exponential(size=(B,162))])
    summary=[];allfit=[];allrep=[];results=[]
    for deg in GRAINS:
        c,A,D,r=prepare(f,deg)
        summary.append(r)
        print("REPLICATED_SUPPORT",json.dumps(r),flush=True)
        if c.accepted_key.nunique()<2:
            r["status"]="INSUFFICIENT_SUPPORT";continue
        A=(A-mu)/sd;D=(D-mu)/sd
        fits={};reps={}
        for name,W in (("taxon",np.ones_like(bm)),("crossed",bm)):
            # Batch size bounded, same multipliers across all endpoints.
            bet=[];cor=[]
            for i in range(0,len(tm),64):
                b,ok,rr,xx,mass=pool(c,A,D,lookup,tm[i:i+64],W[i:i+64])
                bet.append(b);cor.append(rr)
                if i==0:
                    if not ok[0]:break
                    r["climate_gram_condition"]=float(np.linalg.cond(xx[0]))
            if not bet or not np.isfinite(bet[0][0]).all():
                r["status"]="RANK_GATE_FAILED";break
            arr=np.concatenate(bet);rr=np.concatenate(cor)
            assert len(arr)==B+1
            fits[name]=derive(arr)
            reps[name]=rr
        if len(fits)!=2:continue
        r["status"]="ESTIMATED"
        np.testing.assert_allclose(fits["taxon"][0],fits["crossed"][0],atol=1e-12)
        for name,arr in fits.items():
            good=np.isfinite(arr).all(axis=(1,2,3));good[0]=False
            r[name+"_valid"]=int(good.sum())
            if good.sum()<.95*B:
                r["status"]="BOOTSTRAP_GATE_FAILED"
                continue
            lo,hi=np.quantile(arr[good],[.025,.975],axis=0)
            for k,label in enumerate(("observer_A","observer_B","half_average","A_minus_B")):
                for i,axis in enumerate(AXES):
                    for j,trait in enumerate(TRAITS):
                        allfit.append(dict(grain=deg,uncertainty=name,estimand=label,axis=axis,trait=trait,
                            beta=float(arr[0,k,i,j]),lo=float(lo[k,i,j]),hi=float(hi[k,i,j]),valid=int(good.sum())))
            rr=reps[name];gg=np.isfinite(rr).all(1);gg[0]=False
            if gg.sum()>=.95*B:
                l,h=np.quantile(rr[gg],[.025,.975],axis=0)
                for j,t in enumerate(TRAITS):
                    allrep.append(dict(grain=deg,uncertainty=name,trait=t,correlation=float(rr[0,j]),lo=float(l[j]),hi=float(h[j]),valid=int(gg.sum())))
        if r["status"]=="ESTIMATED":
            results.append((deg,fits["crossed"][:,2].reshape(B+1,15)))
    # One fixed simultaneous descriptive bootstrap family for the 30
    # half-average coefficients. Do not select significant cells or shrink family.
    simultaneous=[]
    if len(results)==2:
        a=np.concatenate([v for _,v in results],axis=1)
        good=np.isfinite(a).all(1);good[0]=False
        if good.sum()>=.95*B:
            sd0=a[good].std(0,ddof=1)
            if (sd0>1e-10).all():
                crit=float(np.quantile(np.max(np.abs((a[good]-a[0])/sd0),axis=1),.95))
                for k,deg in enumerate(GRAINS):
                    for i,axis in enumerate(AXES):
                        for j,t in enumerate(TRAITS):
                            l=k*15+i*3+j
                            simultaneous.append(dict(grain=deg,axis=axis,trait=t,beta=float(a[0,l]),
                                simultaneous_lo=float(a[0,l]-crit*sd0[l]),simultaneous_hi=float(a[0,l]+crit*sd0[l]),
                                max_standardized_deviation_q95=crit,valid=int(good.sum())))
    for filename,rows in (("support.csv",summary),("replicated_slopes.csv",allfit),("observer_repeatability.csv",allrep),("simultaneous_half_average.csv",simultaneous)):
        pd.DataFrame(rows).to_csv(out/filename,index=False)
    receipt=dict(status="REPLICATED_R2_EVALUATED",source_records=len(f),source_taxa=len(keys),
        observer_A=sum(v==0 for v in u.values()),observer_B=sum(v==1 for v in u.values()),
        split_seed=SEED,bootstrap=B,grains=list(GRAINS),slope_rows=len(allfit),repeatability_rows=len(allrep),
        simultaneous_rows=len(simultaneous),support=summary,
        estimand="Equal-taxon pooled within-taxon regional partial slopes on common A/B replicated cells, identical predictors and weights. Different target from V14.3; no R1 pair gate or rarefaction.",
        uncertainty="Taxon and crossed shared 20 degree geographic multiplier sensitivity, conditional on observed support and observer split; not calibrated spatial null or independent biological evidence. Does not refit observer assignment or fully model shared observers across cells, source measurement error or phylogeny.")
    (out/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    for label,rows in (("SLOPES",allfit),("REPEATABILITY",allrep),("SIMULTANEOUS",simultaneous)):
        print(label+"_BEGIN\n"+pd.DataFrame(rows).to_csv(index=False,float_format="%.10g")+label+"_END",flush=True)
    print("REPLICATED_RECEIPT",json.dumps(receipt),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true",required=True)
    p.parse_args();selftest()
