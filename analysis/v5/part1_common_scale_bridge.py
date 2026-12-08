"""Fixed-cohort bridge: exact nested covariances and squared-distance identity.
All published tables are aggregate. Historical photo/gridded estimands unchanged.
"""
import argparse, json
from pathlib import Path
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests
from analysis.v4.s1_climate_trait_hypervolume import load_source, geo_aggregate, CLIMATE, PHENOTYPE
from analysis.v5.part1_raw_observations import local_weights, xyz
from analysis.v5.part1_section_workflow import AXES, EXTRA
from analysis.v5.part1_bidirectional_distance import great_circle

BOOT = 1999
TRAITS = ("angle", "chroma", "outline")
ENDPOINTS = ("joint",) + TRAITS
COMPONENTS = ("center", "spread", "expected_photo")
WEIGHTS = ("density100", "photo_equal")

def norm(w):
    return w / w.sum()

def cov(z, w):
    m = w @ z
    q = z - m
    return q.T @ (q*w[:,None])

def codes(geo, degree):
    # Historical grid origin, including boundary conventions.
    return np.floor((geo + [90., 180.])/degree).astype(int)

def cell_moments(z, geo, w, degree):
    keys, idx = np.unique(codes(geo, degree), axis=0, return_inverse=True)
    n = len(keys)
    mass = np.bincount(idx, weights=w, minlength=n)
    count = np.bincount(idx, minlength=n)
    def means(v):
        return np.column_stack([np.bincount(idx, weights=w*v[:,j], minlength=n) for j in range(v.shape[1])])/mass[:,None]
    m = means(z)
    residual = z - m[idx]
    local = residual.T @ (residual*w[:,None])
    within_var = means(residual[:,5:]**2)
    kish_inv = np.bincount(idx, weights=w*w, minlength=n)/mass**2
    g = means(xyz(geo))
    g /= np.linalg.norm(g, axis=1)[:,None]
    latlon = np.degrees(np.column_stack([np.arcsin(np.clip(g[:,2],-1,1)),np.arctan2(g[:,1],g[:,0])]))
    regional = cov(m,mass)
    np.testing.assert_allclose(local+regional,cov(z,w),atol=1e-10)
    return dict(keys=keys,mass=mass,mu=m,local=local,regional=regional,var=within_var,
                geo=latlon,count=count,kish_inv=kish_inv)

def prepare(d, weight):
    taxa=[]
    for _,g in d.groupby("accepted_key",sort=True):
        geo=g[["latitude","longitude"]].to_numpy(float)
        z=g[list(CLIMATE+EXTRA)+list(PHENOTYPE)].to_numpy(float)
        w=norm(local_weights(geo,100)) if weight=="density100" else np.full(len(g),1/len(g))
        taxa.append(dict(z=z,geo=geo,w=w))
    mean=np.mean([t["w"]@t["z"] for t in taxa],axis=0)
    sd=np.sqrt(np.mean([t["w"]@(t["z"]**2) for t in taxa],axis=0)-mean**2)
    assert (sd>0).all() and np.isfinite(sd).all()
    return taxa,mean,sd

def batched_cov(mu,W):
    M=W@mu
    second=np.einsum("bt,tij->bij",W,np.einsum("ti,tj->tij",mu,mu))
    return second-np.einsum("bi,bj->bij",M,M)

def aggregate(M,W):
    return np.einsum("bt,tij->bij",W,M)

def slopes(A,B):
    # Fixed global z units, with numerical conditioning checks.
    sd=np.sqrt(np.maximum(np.diagonal(A,axis1=-2,axis2=-1),0))
    good=(sd>1e-10).all(1)
    safe=np.where(sd>1e-10,sd,1.)
    cor=A/safe[:,:,None]/safe[:,None,:]
    ev=np.linalg.eigvalsh(cor)
    good &= (ev[:,0]>1e-9)&(ev[:,-1]<1e9*ev[:,0])
    out=np.full(B.shape,np.nan)
    if good.any():
        out[good]=np.linalg.solve(cor[good],B[good]/safe[good,:,None])/safe[good,:,None]
    return out

def report(v, infer=True):
    v=np.asarray(v)
    if not np.isfinite(v[0]):
        return dict(estimate=np.nan,lo=np.nan,hi=np.nan,p=np.nan,valid=0)
    u=v[1:][np.isfinite(v[1:])]
    if len(u)<.9*BOOT:
        return dict(estimate=float(v[0]),lo=np.nan,hi=np.nan,p=np.nan,valid=len(u))
    lo,hi=np.quantile(u,[.025,.975])
    p=(1+np.sum(np.abs(u-v[0])>=abs(v[0])-1e-12))/(len(u)+1)
    return dict(estimate=float(v[0]),lo=float(lo),hi=float(hi),p=float(p) if infer else np.nan,valid=len(u))

def covariance_stage(taxa, mean, sd, W, weight):
    mus=[];whole=[];by={1:[],5:[]};coverage=[]
    for t in taxa:
        z=(t["z"]-mean)/sd;w=t["w"];g=t["geo"]
        mus.append(w@z);whole.append(cov(z,w))
        for grain in (1,5):
            by[grain].append(cell_moments(z,g,w,grain))
    within=aggregate(np.stack(whole),W)
    between=batched_cov(np.stack(mus),W)
    total=within+between
    mats={grain:{k:aggregate(np.stack([c[k] for c in by[grain]]),W) for k in ("local","regional")} for grain in (1,5)}
    for q in mats.values():
        np.testing.assert_allclose(q["local"]+q["regional"],within,atol=1e-9)
    middle=mats[5]["local"]-mats[1]["local"]
    assert np.linalg.eigvalsh(middle).min()>-1e-8
    np.testing.assert_allclose(mats[1]["local"]+middle+mats[5]["regional"]+between,total,atol=1e-9)
    frames=[];signed=[]
    def cvrows(grain,level,C):
        V=C[:,5:,5:];T=total[:,5:,5:]
        diag=np.diagonal(V,axis1=1,axis2=2);td=np.diagonal(T,axis1=1,axis2=2)
        metrics={"trace_share":np.trace(V,axis1=1,axis2=2)/np.trace(T,axis1=1,axis2=2)}
        for j,t in enumerate(TRAITS):
            metrics["variance_"+t]=diag[:,j]
            metrics["share_"+t]=diag[:,j]/td[:,j]
        for j,k in ((0,1),(0,2),(1,2)):
            metrics["cov_"+TRAITS[j]+"_"+TRAITS[k]]=V[:,j,k]
        for metric,v in metrics.items():
            frames.append(dict(weight=weight,grain=grain,level=level,metric=metric,**report(v,False)))
    for level,C in (("within_1",mats[1]["local"]),("among_1_within_5",middle),("among_5_within_taxon",mats[5]["regional"]),("among_taxa",between),("total",total)):
        cvrows("nested",level,C)
    for grain in (1,5):
        q=mats[grain]
        for level,C in (("local",q["local"]),("regional",q["regional"]),("within_taxon",within),("among_taxa",between),("total",total)):
            cvrows(str(grain),level,C)
        B={k:slopes(C[:,:5,:5],C[:,:5,5:]) for k,C in (("local",q["local"]),("regional",q["regional"]),("within_taxon",within),("among_taxa",between))}
        B["regional_minus_local"]=B["regional"]-B["local"]
        B["among_taxa_minus_regional"]=B["among_taxa"]-B["regional"]
        for level,b in B.items():
            for i,axis in enumerate(AXES):
                for j,trait in enumerate(TRAITS):
                    signed.append(dict(weight=weight,grain=grain,level=level,axis=axis,trait=trait,**report(b[:,i,j],weight=="density100")))
        cells=by[grain]
        # IID-only plug-in mean noise proxy for cell mean variance, not a correction.
        proxies=[]
        for c in cells:
            h=c["kish_inv"]
            u=np.divide(h,1-h,out=np.full_like(h,np.nan),where=h<1-1e-12)
            valid=np.isfinite(u)
            proxies.append(np.sum(c["mass"][valid,None]*u[valid,None]*c["var"][valid],axis=0))
        coverage.append(dict(weight=weight,grain=grain,taxa=len(taxa),records=sum(len(t["z"]) for t in taxa),
            cells=sum(len(c["mass"]) for c in cells),singletons=sum(int((c["count"]==1).sum()) for c in cells),
            singleton_weight=float(np.mean([c["mass"][c["count"]==1].sum() for c in cells])),
            iid_mean_noise_proxy_trace=float(np.mean(proxies,axis=0).sum())))
    return frames,signed,coverage,by

def pair_moments(a,b,within):
    # All distinct within-taxon cell pairs or full between-taxon Cartesian pairs.
    # Centered group moments on identical pairs for all components.
    n=len(a["mass"]);m=len(b["mass"])
    sx=np.zeros(2);sy=np.zeros(12);xx=np.zeros((2,2));xy=np.zeros((2,12));mass=0.;pairs=0
    for start in range(0,n,128):
        stop=min(start+128,n)
        i,j=np.indices((stop-start,m));i=i.ravel()+start;j=j.ravel()
        if within:
            k=i<j;i,j=i[k],j[k]
        if not len(i):continue
        w=a["mass"][i]*b["mass"][j]
        diff=a["mu"][i]-b["mu"][j]
        x=np.column_stack([np.linalg.norm(diff[:,:5],axis=1)/np.sqrt(5),
                         np.log1p(great_circle(a["geo"][i],b["geo"][j])/100)])
        center=diff[:,5:]**2;spread=a["var"][i]+b["var"][j]
        c=np.column_stack([center.sum(1),center]);s=np.column_stack([spread.sum(1),spread])
        y=np.column_stack([c,s,c+s])
        mass+=w.sum();pairs+=len(i);sx+=w@x;sy+=w@y
        xx+=x.T@(x*w[:,None]);xy+=x.T@(y*w[:,None])
    if mass<=0:raise ValueError("NO_CELL_PAIR_SUPPORT")
    xx=xx/mass-np.outer(sx/mass,sx/mass)
    xy=xy/mass-np.outer(sx/mass,sy/mass)
    np.testing.assert_allclose(xy[:,:4]+xy[:,4:8],xy[:,8:],atol=1e-9)
    return xx,xy,pairs

def distance_stage(by,W):
    rows=[]
    n=W.shape[1]
    for grain in (1,5):
        cells=by[grain]
        for within in (True,False):
            if within:
                a=np.arange(n);b=a.copy()
            else:
                a,b=np.triu_indices(n,1)
            moments=[pair_moments(cells[i],cells[j],within) for i,j in zip(a,b)]
            g=W[:,a] if within else W[:,a]*W[:,b]
            den=g.sum(1)
            g=np.divide(g,den[:,None],out=np.zeros_like(g),where=den[:,None]>0)
            X=aggregate(np.stack([r[0] for r in moments]),g)
            Y=aggregate(np.stack([r[1] for r in moments]),g)
            beta=slopes(X,Y)
            np.testing.assert_allclose(beta[:,:,:4]+beta[:,:,4:8],beta[:,:,8:],atol=1e-8,equal_nan=True)
            for p,pred in enumerate(("climate_rms","log_geographic_distance")):
                for k,component in enumerate(COMPONENTS):
                    for j,t in enumerate(ENDPOINTS):
                        rows.append(dict(grain=grain,level="within_taxon" if within else "between_taxon_pair",
                            predictor=pred,component=component,trait=t,taxa=n,groups=len(a),cell_pairs=sum(r[2] for r in moments),**report(beta[:,p,k*4+j])))
            print("PASS squared distance identity",grain,within,len(a),flush=True)
    return rows

def holm(frame, mask):
    frame["holm_p"]=np.nan
    frame.loc[mask,"holm_p"]=multipletests(frame.loc[mask,"p"].fillna(1),method="holm")[1]
    frame.loc[frame.p.isna(),"holm_p"]=np.nan
    return frame

def main():
    p=argparse.ArgumentParser()
    for k in ("source","receipt","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    d,prov=load_source(a.source,a.receipt,EXTRA)
    assert len(d)==157822 and d.accepted_key.nunique()==242
    c1,_=geo_aggregate(d,1,EXTRA);c5,_=geo_aggregate(d,5,EXTRA)
    u1=set(c1.accepted_key);u5=set(c5.accepted_key)
    assert (len(u1),len(u5))==(63,31)
    common=u1&u5;assert len(common)==31
    d=d[d.accepted_key.isin(common)].copy()
    n=len(common)
    W=np.vstack([np.ones(n),np.random.default_rng(202612071).multinomial(n,np.full(n,1/n),size=BOOT)])
    W=W/W.sum(1,keepdims=True)
    # Fix scaling from density100 main sample and reuse even for equal-photo sensitivity.
    taxa,mean,sd=prepare(d,"density100")
    A=[];R=[];C=[];D=[]
    for weight in WEIGHTS:
        t=taxa if weight=="density100" else prepare(d,weight)[0]
        v,s,c,by=covariance_stage(t,mean,sd,W,weight)
        A+=v;R+=s;C+=c
        print("PASS common-cohort nested covariance and slopes",weight,flush=True)
        if weight=="density100":D=distance_stage(by,W)
    frames={"covariance":pd.DataFrame(A),"signed":holm(pd.DataFrame(R),pd.DataFrame(R).weight.eq("density100")),
            "distance":holm(pd.DataFrame(D),np.ones(len(D),bool)),"coverage":pd.DataFrame(C)}
    assert len(D)==96 and len(R)==360
    a.out.mkdir(parents=True,exist_ok=True)
    for k,f in frames.items():
        assert not set(f)&{"accepted_key","taxon_name","obs_id","latitude","longitude","keys"}
        f.to_csv(a.out/(k+".csv"),index=False)
        if k=="covariance":f=f[f.metric=="trace_share"]
        if k=="signed":f=f[(f.weight=="density100") & ((f.axis=="annual_rain")&(f.trait=="angle")|(f.axis=="precipitation_seasonality")&(f.trait=="chroma"))]
        if k=="distance":f=f[f.trait=="joint"]
        print(k.upper()+"_BEGIN\n"+f.to_csv(index=False,float_format="%.10g")+k.upper()+"_END",flush=True)
    receipt=dict(status="exploratory_stage1_common_scale_bridge",source=prov,common_taxa=n,
        common_records=len(d),original_eligible_taxa=[len(u1),len(u5)],bootstrap=BOOT,
        common_scale_mean=dict(zip(AXES+TRAITS,mean)),common_scale_sd=dict(zip(AXES+TRAITS,sd)),
        primary_weight="equal taxa; inverse within-taxon 100km photo density",
        signed_family=180,distance_family=96,
        conditional_taxon_bootstrap=True,spatial_block_and_partial_pooling_pending=True,
        no_raw_exports=True,no_main_or_part2_change=True)
    (a.out/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print("RECEIPT_BEGIN\n"+json.dumps(receipt)+"\nRECEIPT_END",flush=True)
    print("PASS common-scale bridge Stage 1",flush=True)
if __name__=="__main__":main()
