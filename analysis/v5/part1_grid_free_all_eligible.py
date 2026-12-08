"""Grid-free all eligible native observations: exact all-pair moments.

No geographic cell construction, minimum records per taxon, regional sectors,
or rarefaction. All exports aggregate. Squared distances are continuous.
"""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests
from analysis.v5 import part1_common_scale_bridge as B
from analysis.v5.part1_all_eligible import trait_cohorts

BOOT=9999
CLIM=B.CLIMATE+B.EXTRA
TRAITS=B.TRAITS
MODES=("equal_taxon","equal_record")
LEVELS=("within_taxon","cross_taxon_pair_centered","between_taxon_means")

def counts(n,seed):
    return np.vstack([np.ones(n),np.random.default_rng(seed).multinomial(n,np.full(n,1/n),size=BOOT)])

def normalize(W):
    d=W.sum(1)
    return np.divide(W,d[:,None],out=np.zeros_like(W,dtype=float),where=d[:,None]>0)

def report(v,infer=False):
    v=np.asarray(v,float);q=v[1:][np.isfinite(v[1:])]
    if not np.isfinite(v[0]) or len(q)<.9*BOOT:
        return dict(estimate=float(v[0]),lo=np.nan,hi=np.nan,p=np.nan,valid=len(q))
    lo,hi=np.quantile(q,[.025,.975])
    p=(1+np.sum(abs(q-v[0])>=abs(v[0])-1e-12))/(len(q)+1)
    return dict(estimate=float(v[0]),lo=float(lo),hi=float(hi),p=float(p) if infer else np.nan,valid=len(q))

def prepare(d,cohort,mean,sd):
    traits=TRAITS if cohort=="joint" else (cohort,)
    ix=list(range(5))+[5+TRAITS.index(t) for t in traits]
    cols=list(CLIM)+[B.PHENOTYPE[TRAITS.index(t)] for t in traits]
    out=[]
    for _,g in d.groupby("accepted_key",sort=True):
        z=(g[cols].to_numpy(float)-mean[ix])/sd[ix]
        geo=g[["latitude","longitude"]].to_numpy(float)
        out.append(dict(z=z,geo=geo,n=len(z),v=np.column_stack([z,B.xyz(geo)])))
    assert sum(t["n"] for t in out)==len(d)
    return out,traits

def fit(A,C):
    ok=np.isfinite(A).all((1,2))&np.isfinite(C).all((1,2))
    res=np.full(C.shape,np.nan)
    if ok.any():res[ok]=B.slopes(A[ok],C[ok])
    return res

def endpoints(traits):
    return ("joint3","joint2_angle_chroma")+traits if len(traits)==3 else traits

def maps(traits):
    k=len(traits);n=5+k+3
    x=np.zeros((n,7));x[:5,0]=.2;x[5+k:,1]=1
    x[:5,2:]=np.eye(5)
    y=np.zeros((n,len(endpoints(traits))))
    if k==3:
        y[5:8,0]=1;y[5:7,1]=1;y[5:8,2:]=np.eye(3)
    else:y[5,0]=1
    return x,y

def moment(v):
    """Uniform records within taxon. All first-to-fourth moments."""
    n=len(v);s=v*v
    return dict(n=n,mu=v.mean(0),second=s.mean(0),
        M=v.T@v/n,T=s.T@v/n,Q=s.T@s/n)

def pair_raw(a,b,within=False):
    """Mean and raw second moment of coordinate-wise squared differences.

    Across: all Cartesian pairs. Within: all ordered distinct-record pairs.
    Self-pair contributions are identically zero; divide by 1-1/n.
    """
    if within and a["n"]<2:return None
    u,v=a["mu"],b["mu"];s,t=a["second"],b["second"]
    mu=s+t-2*u*v
    neg=a["T"]*v[None,:]+b["T"]*u[None,:]
    # Terms E[A_j^2 A_k] E[B_k] and their transposes.
    raw=a["Q"]+b["Q"]+np.outer(s,t)+np.outer(t,s)-2*(neg+neg.T)+4*a["M"]*b["M"]
    if within:
        h=1-1/a["n"];mu/=h;raw/=h
    mu=np.maximum(mu,0.)
    raw=(raw+raw.T)/2
    return mu,raw

def agg_group(arr,W,ii,jj,base):
    """Weighted average using taxon-node bootstrap multiplicities."""
    arr=np.asarray(arr);shape=arr.shape[1:];flat=arr.reshape(len(arr),int(np.prod(shape)))
    out=np.full((len(W),flat.shape[1]),np.nan)
    if not len(arr):return out.reshape((len(W),)+shape)
    for start in range(0,len(W),128):
        w=W[start:start+128,ii]
        if jj is not None:w=w*W[start:start+128,jj]
        w=w*base[None,:];den=w.sum(1)
        out[start:start+len(w)]=np.divide(w@flat,den[:,None],
            out=np.full((len(w),flat.shape[1]),np.nan),where=den[:,None]>0)
    return out.reshape((len(W),)+shape)

def pair_dataset(data,traits):
    X,Y=maps(traits);m=[moment(t["v"]) for t in data];n=len(m)
    datasets={}
    for level in LEVELS:
        rows=[];ii=[];jj=[]
        for i in range(n):
            js=[i] if level=="within_taxon" else range(i+1,n)
            for j in js:
                a,b=m[i],m[j];within=i==j
                if within and a["n"]<2:continue
                u,raw=pair_raw(a,b,within)
                xm=u@X;ym=u@Y
                if level=="between_taxon_means":
                    d=(a["mu"]-b["mu"])**2
                    # Use expected cross-record chord distance, not an artificial centroid site.
                    d[-3:]=u[-3:]
                    x=d@X;y=d@Y
                    A=np.outer(x,x);C=np.outer(x,y)
                    xm,ym=x,y
                else:
                    R=raw-np.outer(u,u)
                    A=X.T@R@X;C=X.T@R@Y
                rows.append((A,C,xm,ym))
                ii.append(i);jj.append(j)
        A,C,x,y=(np.stack([r[k] for r in rows]) for k in range(4))
        ii=np.asarray(ii);jj=np.asarray(jj)
        N=np.array([t["n"] for t in data]);num=N[ii]*(N[ii]-1)//2 if level=="within_taxon" else N[ii]*N[jj]
        datasets[level]=dict(A=A,C=C,x=x,y=y,i=ii,j=None if level=="within_taxon" else jj,pairs=num,
            taxa=np.unique(np.r_[ii,jj]).size)
    # Exact decomposition of expected cross-record phenotype distance.
    cross=datasets["cross_taxon_pair_centered"];means=datasets["between_taxon_means"]
    np.testing.assert_array_equal(cross["i"],means["i"]);np.testing.assert_array_equal(cross["j"],means["j"])
    spread=np.stack([(m[i]["second"]-m[i]["mu"]**2+m[j]["second"]-m[j]["mu"]**2)@Y
                     for i,j in zip(cross["i"],cross["j"])])
    np.testing.assert_allclose(cross["y"],means["y"]+spread,atol=1e-9)
    return datasets,spread

def distance_analysis(data,traits,cohort,W):
    sets,spread=pair_dataset(data,traits);rows=[];support=[];parts=[]
    ends=endpoints(traits)
    for level,D in sets.items():
        i,j=D["i"],D["j"]
        for mode in MODES:
            base=np.ones(len(i)) if mode=="equal_taxon" else D["pairs"].astype(float)
            primary=cohort=="joint" and mode=="equal_taxon"
            # Stack moments for one shared taxon-node aggregation.
            A,C,x,y=D["A"],D["C"],D["x"],D["y"]
            nX=x.shape[1];nY=y.shape[1]
            F=np.column_stack([A.reshape(len(i),-1),C.reshape(len(i),-1),x,y])
            Z=agg_group(F,W,i,j,base)
            aa=Z[:,:nX*nX].reshape(-1,nX,nX)
            cc=Z[:,nX*nX:nX*nX+nX*nY].reshape(-1,nX,nY)
            xm=Z[:,nX*nX+nX*nY:nX*nX+nX*nY+nX];ym=Z[:,-nY:]
            if level=="between_taxon_means":
                aa-=xm[:,:,None]*xm[:,None,:];cc-=xm[:,:,None]*ym[:,None,:]
            for family,ix,names in (("continuous",[0,1],("climate_squared_rms","geography_chord_squared")),
                      ("axes",[2,3,4,5,6,1],B.AXES+("geography_chord_squared",))):
                b=fit(aa[:,ix][:,:,ix],cc[:,ix,:])
                for p,pred in enumerate(names):
                    for k,t in enumerate(ends):
                        rows.append(dict(cohort=cohort,mode=mode,level=level,family=family,predictor=pred,trait=t,
                          taxa=int(D["taxa"]),groups=len(i),record_pairs=int(D["pairs"].sum()),
                          **report(b[:,p,k],primary and not (family=="axes" and pred=="geography_chord_squared"))))
            if level!="between_taxon_means":
                diag=np.diagonal(A,axis1=1,axis2=2)
                support.append(dict(cohort=cohort,mode=mode,level=level,taxa=int(D["taxa"]),groups=len(i),
                    record_pairs=int(D["pairs"].sum()),groups_with_climate_variation=int((diag[:,0]>1e-12).sum()),
                    groups_with_geography_variation=int((diag[:,1]>1e-12).sum())))
            else:
                support.append(dict(cohort=cohort,mode=mode,level=level,taxa=int(D["taxa"]),groups=len(i),
                    record_pairs=int(D["pairs"].sum()),groups_with_climate_variation=np.nan,groups_with_geography_variation=np.nan))
            if level=="cross_taxon_pair_centered":
                meanpart=agg_group(sets["between_taxon_means"]["y"],W,i,j,base)
                withinpart=agg_group(spread,W,i,j,base)
                np.testing.assert_allclose(meanpart+withinpart,ym,atol=1e-8,equal_nan=True)
                for k,t in enumerate(ends):
                    for name,v in (("mean_distance",meanpart[:,k]),("within_dispersion",withinpart[:,k]),("expected_observation_distance",ym[:,k]),
                                   ("mean_distance_fraction",np.divide(meanpart[:,k],ym[:,k],out=np.full(len(W),np.nan),where=ym[:,k]>1e-12))):
                        parts.append(dict(cohort=cohort,mode=mode,trait=t,component=name,**report(v)))
        print("PASS exact all-record pairs",cohort,level,len(i),int(D["pairs"].sum()),flush=True)
    return rows,support,parts

def variance_and_signed(data,traits,cohort,W):
    N=np.array([t["n"] for t in data]);n=len(N);k=len(traits)
    mu=np.stack([t["z"].mean(0) for t in data])
    V=np.stack([B.cov(t["z"],np.full(t["n"],1/t["n"])) for t in data])
    # Add continuous unit-sphere coordinates as a separate partial-regression sensitivity.
    Vg=np.stack([B.cov(t["v"],np.full(t["n"],1/t["n"])) for t in data])
    mug=np.stack([t["v"].mean(0) for t in data])
    rows=[];signed=[];support=[]
    for mode in MODES:
        w=normalize(W*(N[None,:] if mode=="equal_record" else 1.))
        within=B.aggregate(V,w);between=B.batched_cov(mu,w);total=within+between
        assert np.linalg.eigvalsh(total).min()>-1e-8
        den=np.diagonal(total[:,5:,5:],axis1=1,axis2=2)
        for level,M in (("within_taxon",within),("among_taxa",between)):
            d=np.diagonal(M[:,5:,5:],axis1=1,axis2=2)
            for j,t in enumerate(traits):
                rows.append(dict(cohort=cohort,mode=mode,level=level,trait=t,**report(d[:,j]/den[:,j])))
            if k==3:
                for t,sl in (("joint3",slice(None)),("joint2_angle_chroma",slice(0,2))):
                    rows.append(dict(cohort=cohort,mode=mode,level=level,trait=t,**report(d[:,sl].sum(1)/den[:,sl].sum(1))))
        geoW=B.aggregate(Vg,w);geoB=B.batched_cov(mug,w)
        b={}
        for spec,mi,ma in (("climate_only",within,between),("continuous_position",geoW,geoB)):
            ix=list(range(5)) if spec=="climate_only" else list(range(5))+list(range(5+k,8+k))
            yy=list(range(5,5+k))
            b["within_taxon"]=fit(mi[:,ix][:,:,ix],mi[:,ix][:,:,yy])[:,:5]
            b["among_taxa"]=fit(ma[:,ix][:,:,ix],ma[:,ix][:,:,yy])[:,:5]
            b["among_minus_within"]=b["among_taxa"]-b["within_taxon"]
            for level,coef in b.items():
                for i,a in enumerate(B.AXES):
                    for j,t in enumerate(traits):
                        signed.append(dict(cohort=cohort,mode=mode,spec=spec,level=level,axis=a,trait=t,taxa=n,
                            taxa_with_within_axis_variation=int((V[:,i,i]>1e-12).sum()),**report(coef[:,i,j],
                            cohort=="joint" and mode=="equal_taxon" and spec=="climate_only")))
        support.append(dict(cohort=cohort,mode=mode,taxa=n,records=int(N.sum()),singletons=int((N==1).sum()),
            taxa_with_distinct_record_pairs=int((N>=2).sum()),median_records=float(np.median(N)),
            min_records=int(N.min()),max_records=int(N.max()),effective_taxa=float(1/(w[0]@w[0]))))
    return rows,signed,support

def adjust(df,mask,expected):
    if "holm_p" not in df:df["holm_p"]=np.nan
    assert mask.sum()==expected,(int(mask.sum()),expected)
    df.loc[mask,"holm_p"]=multipletests(df.loc[mask,"p"].fillna(1),method="holm")[1]
    df.loc[df.p.isna(),"holm_p"]=np.nan

def main():
    p=argparse.ArgumentParser()
    for k in ("source","receipt","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();d,prov=B.load_source(a.source,a.receipt,B.EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    # Same all-joint equal-taxonomy pooled standardization as previous successful full cohort.
    _,mean,sd=B.prepare(d,"photo_equal")
    single,coverage=trait_cohorts(a.source)
    assert [(len(single[t]),single[t].accepted_key.nunique()) for t in TRAITS]==[(170066,244),(186439,244),(176048,243)]
    coverage.append(dict(cohort="joint",eligible_records=len(d),eligible_taxa=d.accepted_key.nunique()))
    A=[];S=[];U=[];D=[];P=[];C=[]
    for n,(cohort,df) in enumerate((("joint",d),*single.items())):
        data,traits=prepare(df,cohort,mean,sd);W=counts(len(data),202612081+n)
        r,s,u=variance_and_signed(data,traits,cohort,W);A+=r;S+=s;U+=u
        r,p,c=distance_analysis(data,traits,cohort,W);D+=r;P+=p;C+=c
        print("PASS grid-free cohort",cohort,len(data),len(df),flush=True)
    S=pd.DataFrame(S);D=pd.DataFrame(D)
    adjust(S,S.cohort.eq("joint")&S["mode"].eq("equal_taxon")&S.spec.eq("climate_only"),45)
    m=D.cohort.eq("joint")&D["mode"].eq("equal_taxon")
    adjust(D,m&D.family.eq("continuous"),30)
    adjust(D,m&D.family.eq("axes")&D.predictor.ne("geography_chord_squared"),75)
    frames={"source_coverage":pd.DataFrame(coverage),"variance":pd.DataFrame(A),"signed":S,"taxon_support":pd.DataFrame(U),
            "distance":D,"pair_support":pd.DataFrame(P),"cross_taxon_distance_partition":pd.DataFrame(C)}
    a.out.mkdir(parents=True,exist_ok=True)
    for k,f in frames.items():
        assert not set(f)&{"accepted_key","taxon_name","obs_id","latitude","longitude","keys"}
        f.to_csv(a.out/(k+".csv"),index=False)
        if k=="signed":f=f[f.cohort.eq("joint")&f["mode"].eq("equal_taxon")&f.spec.eq("climate_only")]
        elif k=="distance":f=f[f.cohort.eq("joint")&f["mode"].eq("equal_taxon")]
        print(k.upper()+"_BEGIN\n"+f.to_csv(index=False,float_format="%.10g")+k.upper()+"_END",flush=True)
    receipt=dict(status="grid_free_all_eligible_A_B",source=prov,bootstrap=BOOT,joint_records=157822,joint_taxa=242,
        no_geographic_cells=True,no_taxon_cutoff=True,no_pair_rarefaction=True,all_pairs_exact_moments=True,
        chord_squared="unit sphere squared chord, monotone in geodesic separation, not linear kilometers",
        equal_record_pair_sensitivity="within taxon group weight n(n-1)/2, across taxon group weight ni*nj",
        fixed_scale_mean=dict(zip(B.AXES+TRAITS,mean)),fixed_scale_sd=dict(zip(B.AXES+TRAITS,sd)),
        primary_families=[45,30,75],conditional_taxon_node_bootstrap=True,no_raw_exports=True)
    (a.out/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print("PASS grid-free all eligible Part I A/B",flush=True)
if __name__=="__main__":main()
