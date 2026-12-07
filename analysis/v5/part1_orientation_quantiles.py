"""Do rainfall-angle slopes increase continuously along the angle quantile curve?

Cell empirical quantile profiles, not individual-level conditional quantile
regression. Use degrees of the image angle for all quantiles (no quantile-specific
standardization). Test a single linear rank gradient of the slope curve.
"""
import argparse,json,hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import comb
from analysis.v4.s1_climate_trait_hypervolume import load_source,geo_aggregate,standardise_cells,PHENOTYPE
from analysis.v4 import s1_h3_climate_analogue_alignment as h
from analysis.v5.part1_section_workflow import design,EXTRA,THRESH,MAP,AXES
from analysis.v5.part1_section_integration import resolve
from analysis.v5.part1_orientation_types import bootstrap_nodes,KEY,XCOL,YCOL,SCOPES,BOOT,DRAWS
from analysis.v5.part1_all_community_sensitivity import interval

Q=np.arange(1,20,dtype=float)/20
TREND=(Q-Q.mean())/np.sum((Q-Q.mean())**2)
METRICS=[f"q{int(round(q*100)):02d}" for q in Q]+["rank_gradient","q90_minus_q10"]
M=len(METRICS)
RANK=M-2
RARE_N=5
EXPECTED={1:(63,7117),5:(31,814)}
MIN_TAXA=8

def profile(a,k=None):
    """Linear empirical quantile (type 7), exact expected k-photo subsample."""
    a=np.sort(np.asarray(a,float));n=len(a)
    if k is None:return np.quantile(a,Q,method="linear")
    if n<k:return np.full(len(Q),np.nan)
    # Order statistic j (1-based) from a uniform subset without replacement.
    i=np.arange(n,dtype=float)
    order=[]
    for j in range(1,k+1):
        w=comb(i,j-1)*comb(n-i-1,k-j)/comb(n,k)
        np.testing.assert_allclose(w.sum(),1,atol=1e-10)
        order.append(w@a)
    return np.interp(Q,np.linspace(0,1,k),order)

def extend(q):
    q=np.asarray(q,float)
    return np.concatenate([q,(q@TREND)[...,None],(q[...,17]-q[...,1])[...,None]],axis=-1)

def center_moments(X,Y,region=None):
    if region is None:
        X=X-X.mean(0);Y=Y-Y.mean(0)
    else:
        X=X.copy();Y=Y.copy()
        for r in np.unique(region):
            ix=region==r
            X[ix]-=X[ix].mean(0);Y[ix]-=Y[ix].mean(0)
    return np.concatenate([(X.T@X/len(X)).ravel(),(X.T@Y/len(X)).ravel()])

def fit_moments(A):
    p=5;d=(A.shape[-1]-p*p)//p
    a=A[:,:25].reshape(-1,p,p);b=A[:,25:].reshape(-1,p,d)
    sd=np.sqrt(np.maximum(np.diagonal(a,axis1=1,axis2=2),0))
    safe=np.where(sd>1e-12,sd,1)
    c=a/safe[:,:,None]/safe[:,None,:]
    e=np.linalg.eigvalsh(c)
    ok=(sd>1e-12).all(1)&(e[:,0]>1e-9)&(e[:,0]*1e9>e[:,-1])
    out=np.full((len(A),p,d),np.nan)
    if ok.any():out[ok]=np.linalg.solve(c[ok],b[ok]/safe[ok,:,None])/safe[ok,:,None]
    return out

def weighted(A,W):
    den=W.sum(1)
    return np.divide(W@A,den[:,None],out=np.zeros((len(W),A.shape[1])),where=den[:,None]>0)

def intervals(v):
    return interval(v,BOOT)

def report(deg,level,scope,v,base,nt,ng,photos,ndraw=0):
    # 19 pointwise intervals + one simultaneous band across the 19 q slopes.
    v=v[:,0,:M] # annual_rain, other 4 axes partialled out
    assert np.isfinite(v[0]).all()
    np.testing.assert_allclose(v[:,RANK],v[:,:19]@TREND,equal_nan=True,atol=2e-9)
    np.testing.assert_allclose(v[:,-1],v[:,17]-v[:,1],equal_nan=True,atol=2e-9)
    good=np.isfinite(v[1:,:19]).all(1)
    band=np.nan
    if good.sum()>=.9*BOOT:
        r=v[1:,:19][good];sd=r.std(0,ddof=1)
        if np.all(sd>1e-12):
            band=np.quantile(np.max(abs(r-v[0,:19])/sd,axis=1),.95)*sd
    rows=[]
    for j,m in enumerate(METRICS):
        rr=intervals(v[:,j])
        rows.append(dict(degrees=deg,level=level,scope=scope,metric=m,
            mean_observed_cell_quantile_deg=float(base[j]) if j<19 else np.nan,
            units="degrees_per_rain_SD_per_unit_quantile_rank" if m=="rank_gradient" else "degrees_per_rain_SD",
            taxa=nt,groups=ng,observations=photos,draws=ndraw,
            simultaneous_lo=float(v[0,j]-band[j]) if j<19 and np.ndim(band) else np.nan,
            simultaneous_hi=float(v[0,j]+band[j]) if j<19 and np.ndim(band) else np.nan,**rr))
    return rows

def build_cells(d,deg):
    c,_=geo_aggregate(d,deg,EXTRA);z,meta=standardise_cells(c,EXTRA)
    assert (z.accepted_key.nunique(),len(z))==EXPECTED[deg]
    q=d[["accepted_key","latitude","longitude",PHENOTYPE[0]]].copy()
    q["_latcell"]=np.floor((q.latitude+90)/deg).astype(int)
    q["_loncell"]=np.floor((q.longitude+180)/deg).astype(int)
    q=q.merge(z[KEY],on=KEY,how="inner",validate="many_to_one")
    data=[]
    for key,g in q.groupby(KEY,sort=True):
        a=g[PHENOTYPE[0]].to_numpy(float)
        data.append((*key,*profile(a),*profile(a,RARE_N)))
    names=[f"f{j}" for j in range(19)];rare=[f"r{j}" for j in range(19)]
    z=z.merge(pd.DataFrame(data,columns=KEY+names+rare),on=KEY,validate="one_to_one")
    assert len(z)==len(c)
    np.testing.assert_allclose(z["f9"],z[PHENOTYPE[0]],atol=1e-10)
    # Same continuous-angle data and scale, median included exactly.
    return z,meta,names,rare

def within(taxa,lab,deg,scopes,W0,W1):
    rows=[];support=[]
    # Both all-photo profiles and equal five-photo expected profiles.
    specs=[("within_taxon",False,False,False),
           ("within_taxon_region20",True,False,False),
           ("within_taxon_min5",False,True,False),
           ("within_taxon_equal5",False,True,True),
           ("within_taxon_region20_equal5",True,True,True)]
    for level,regional,min5,rarefied in specs:
        A=[];means=[];nc=[];npht=[]
        for t in taxa:
            keep=(t["n"]>=5) if min5 else np.ones(len(t["n"]),bool)
            if regional:
                for r in np.unique(t["region"]):
                    ix=t["region"]==r
                    if np.sum(keep&ix)<2:keep[ix]=False
            n=keep.sum();nc.append(n);npht.append(t["n"][keep].sum())
            if n<8:
                A.append(np.zeros(25+5*M));means.append(np.zeros(M));continue
            Y=extend(t["rare" if rarefied else "full"][keep])
            assert np.isfinite(Y).all()
            X=t["x"][keep]
            A.append(center_moments(X,Y,t["region"][keep] if regional else None))
            means.append(Y.mean(0))
        A=np.stack(A);means=np.stack(means);nc=np.array(nc);npht=np.array(npht)
        for s,f0 in scopes.items():
            f=f0*(nc>=8);keep=f>0;nt=int(keep.sum());ng=int(nc[keep].sum());photos=int(npht[keep].sum())
            support.append(dict(degrees=deg,level=level,scope=s,taxa=nt,taxon_cells=ng,observations=photos))
            if nt<MIN_TAXA:continue
            W=W0 if s=="all_reference" else W1
            v=fit_moments(weighted(A,W*f[None,:]))
            v[(W*f[None,:]).sum(1)==0]=np.nan
            rows+=report(deg,level,s,v,f@means/f.sum(),nt,ng,photos)
    return rows,support

def paired(taxa,lab,deg,scopes,W0,W1,meta):
    """Same original R2 matched pairs/draws, quantile differences centered.

    With all 64 Cartesian pairs, the centered X'X and X'Y are sums of the
    two within-draw cell moment matrices; verify against explicit differences.
    """
    n=len(taxa);sec=np.array([t["sector"] for t in taxa]);rng=np.random.default_rng(20261109)
    acc={s:np.zeros((BOOT+1,25+5*M)) for s in scopes};valid={s:np.ones(BOOT+1,bool) for s in scopes}
    sup={s:[] for s in scopes};base={s:[] for s in scopes}
    for draw in range(DRAWS):
        picks=[rng.choice(len(t["x"]),8,replace=False) for t in taxa]
        x,y,old=(np.stack([t[k][i] for t,i in zip(taxa,picks)]) for k in ("x","full","original_traits"))
        y=extend(y)
        pair,pmeta=h.matched_pairs(x,old,sec,THRESH)
        assert pmeta["status"]=="qualified"
        a,b=pair["i"],pair["j"]
        T=np.stack([center_moments(xx,yy) for xx,yy in zip(x,y)])
        G=T[a]+T[b]
        if draw==0:
            dd=(x[a[0],:,None,:]-x[b[0],None,:,:]).reshape(64,5)
            dy=(y[a[0],:,None,:]-y[b[0],None,:,:]).reshape(64,M)
            np.testing.assert_allclose(G[0],center_moments(dd,dy),atol=1e-9)
        for s,f in scopes.items():
            fac=f[a]*f[b];ok=fac>0;nt=len(np.unique(np.r_[a[ok],b[ok]]));ng=int(ok.sum())
            if nt<8 or ng<10:continue
            sup[s].append((nt,ng))
            base[s].append(np.average((y[a].mean(1)+y[b].mean(1))/2,weights=fac,axis=0))
            W=W0 if s=="all_reference" else W1
            for start in range(0,BOOT+1,512):
                end=min(BOOT+1,start+512);w=W[start:end,a]*W[start:end,b]*fac[None,:]
                valid[s][start:end]&=w.sum(1)>0
                acc[s][start:end]+=weighted(G,w)
    rows=[]
    ref=pd.read_csv("analysis/v5/results/part1_final_frozen/primary_tests_log_precision.csv")
    sd=meta["global_sd"][PHENOTYPE[0]]
    for s in scopes:
        nd=len(sup[s])
        if nd<12:continue
        v=fit_moments(acc[s]/nd);v[~valid[s]]=np.nan
        # All five axis slopes at q50, expressed in old angle-z units.
        rr=ref[(ref.degrees==deg)&(ref.scope==s)&(ref.module=="signed")&(ref.level=="all_cells:within_pair")&(ref.endpoint=="angle")].set_index("term")
        np.testing.assert_allclose(v[0,:,9]/sd,rr.loc[list(AXES),"estimate"],atol=1e-8,rtol=1e-8)
        rows+=report(deg,"original_cross_sector_pair",s,v,np.mean(base[s],axis=0),min(t[0] for t in sup[s]),min(t[1] for t in sup[s]),np.nan,nd)
    return rows

def main():
    p=argparse.ArgumentParser()
    for k in ("source","receipt","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();d,prov=load_source(a.source,a.receipt,EXTRA);assert len(d)==157822
    raw=pd.read_csv(a.source,usecols=["accepted_key","taxon_name"],low_memory=False);assert len(raw)==313350
    t=pd.read_csv(MAP);assert len(t)==174 and t.species.is_unique
    mp=dict(zip(t.species,t.scheme+":"+t.section))
    rows=[];support=[]
    for deg in (1,5):
        z,meta,full,rare=build_cells(d,deg);taxa=[];keys=[]
        for key,g in z.groupby("accepted_key",sort=True):
            keys.append(key)
            r=(np.floor((g.latitude+90)/20)*18+np.floor((g.longitude+180)/20)).astype(int).to_numpy()
            taxa.append(dict(x=g[XCOL].to_numpy(float),full=g[full].to_numpy(float),rare=g[rare].to_numpy(float),
                original_traits=g[YCOL].to_numpy(float),n=g.n_photos.to_numpy(int),region=r,
                sector=int(np.bincount(h.geographic_sector(g.longitude.to_numpy()),minlength=3).argmax())))
        lab=resolve(raw,keys,mp);scopes,_=design(lab);scopes={s:scopes[s] for s in SCOPES}
        assert int((lab!="unmapped").sum())=={1:53,5:29}[deg]
        W0,W1=bootstrap_nodes(lab,deg)
        r,s=within(taxa,lab,deg,scopes,W0,W1);rows+=r;support+=s
        rows+=paired(taxa,lab,deg,scopes,W0,W1,meta)
        print("PASS exact median and signed R2 slopes, quantile linear contrast",deg,flush=True)
    a.out.mkdir(parents=True,exist_ok=True)
    for name,tab in [("quantile_effects",pd.DataFrame(rows)),("support",pd.DataFrame(support))]:
        assert not any(c in tab for c in ("obs_id","accepted_key","taxon_name","latitude","longitude"))
        tab.to_csv(a.out/(name+".csv"),index=False)
        # All planned rank tests plus complete all-reference curves. No filter by result.
        if name=="quantile_effects":tab=tab[(tab.scope=="all_reference")|tab.metric.isin(["rank_gradient","q90_minus_q10","q10","q50","q90"])]
        print(name.upper()+"_BEGIN\n"+tab.to_csv(index=False,float_format="%.9g")+name.upper()+"_END",flush=True)
    (a.out/"receipt.json").write_text(json.dumps(dict(status="exploratory_quantile_profile",source=prov,
        map_sha256=hashlib.sha256(MAP.read_bytes()).hexdigest(),q=Q.tolist(),bootstrap=BOOT,draws=DRAWS,
        estimand="taxon-cell empirical linear interpolated quantile profiles; same angle degree units",
        primary_contrast="linear regression slope of 19 quantile-specific rainfall effects versus quantile rank; positive means larger estimated degree shift at higher within-cell ranks, not necessarily monotone",
        rarefied="exact expected 5-photo quantile under uniform subsample without replacement, min 5 photos, same cells as full profile min5",
        inference="pointwise percentile node bootstrap intervals, approximate centered-tail p, max standardized centered bootstrap simultaneous band across 19 points within curve; no selection by p",
        original_result2_all_scopes_median_replayed=True,unknown_not_section=True,no_new_community=True,no_PGLS=True,no_poster_changes=True,no_raw_export=True),indent=2)+"\n")
if __name__=="__main__":main()
