"""Section-inclusive descriptive covariance partition, original native Part I cohort.

Regional historical section concepts are deliberately not interpreted as
monophyletic clades. No PGLS, community richness, or community composition.
"""
import argparse,json,re
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v4.s1_climate_trait_hypervolume import load_source,geo_aggregate,standardise_cells
from analysis.v5.part1_community_context import EXTRA,EXPECTED,DRAWS,RAREFY,UV
from analysis.v5.part1_all_community_sensitivity import gram,solve,aggregate,interval,THRESH,BREF
from analysis.v5.part1_bidirectional_distance import great_circle
from analysis.v5.part1_section_sensitivity import binomial

MAP=Path("analysis/v5/taxonomy/section_regional_explicit.csv")
AXES=("annual_rain","mean_temperature","radiation","temperature_seasonality","precipitation_seasonality")
TRAITS=("angle","chroma","outline")
XCOL=["_z0","_z1","_z2","_z6","_z7"]
YCOL=["_z3","_z4","_z5"]
BOOT=1999
MIN_GROUP=3
MIN_SLOPE=8
MIN_RESID=10

def resolve(raw,keys,mp):
    names=raw.groupby("accepted_key").taxon_name.agg(lambda v:set(v.dropna().astype(str)))
    out=[]
    for k in keys:
        s=binomial(k)
        if s is not None:
            out.append(mp.get(s,"unmapped"));continue
        # All observed source binomials must map to same prefixed section.
        ns=names.get(k,set())
        m={mp.get(binomial(n),"unmapped") for n in ns}
        out.append(next(iter(m)) if len(m)==1 else "unmapped")
    return np.array(out,dtype=str)

def centers(Z,groups,w):
    out=np.zeros_like(Z)
    for s in np.unique(groups):
        ix=groups==s
        out[ix]=(w[ix]@Z[ix])/w[ix].sum()
    return out

def cov(Z,w):
    c=Z-w@Z
    return (c*w[:,None]).T@c

def matrices(mu,V,lab,weights=None):
    n=len(mu)
    w=np.ones(n)/n if weights is None else np.array(weights,dtype=float)/sum(weights)
    W=np.einsum("i,ijk->jk",w,V)
    B=cov(mu,w)
    if lab is None:
        return {"total":W+B,"within_taxon":W,"between_taxa":B}
    assert not np.any(lab=="unmapped")
    M=centers(mu,lab,w)
    resid=mu-M
    bs=cov(M,w);bt=(resid*w[:,None]).T@resid
    np.testing.assert_allclose(B,bs+bt,atol=1e-10)
    return {"total":W+B,"within_taxon":W,"between_taxa":B,
            "between_taxa_within_section":bt,"between_sections":bs}

def residual_cov(M):
    """Climate partial slopes in original pooled z units, no penalty."""
    a,b,c=M[:5,:5],M[:5,5:],M[5:,5:]
    if np.linalg.matrix_rank(a)<5 or np.linalg.cond(a)>1e8:return None,None
    beta=np.linalg.solve(a,b)
    R=c-b.T@beta
    R=(R+R.T)/2
    if np.linalg.eigvalsh(R).min()<-1e-8:return None,None
    return beta,R

def flatcov(M):
    T=M[5:,5:]
    diag=np.diag(T)
    out={f"var_{t}":float(diag[j]) for j,t in enumerate(TRAITS)}
    out["trace"]=float(np.trace(T))
    for i,j in ((0,1),(0,2),(1,2)):
        out[f"cov_{TRAITS[i]}_{TRAITS[j]}"]=float(T[i,j])
        out[f"r_{TRAITS[i]}_{TRAITS[j]}"]=float(T[i,j]/np.sqrt(diag[i]*diag[j])) if diag[i]>0 and diag[j]>0 else np.nan
    return out

def covrows(mats,deg,scope,nt,ng):
    total=np.trace(mats["total"][5:,5:])
    rows=[]
    for level,M in mats.items():
        f=flatcov(M)
        rows.append(dict(degrees=deg,scope=scope,level=level,taxa=nt,sections=ng,**f,trace_share=f["trace"]/total))
        if level in ("within_taxon","between_taxa","between_taxa_within_section"):
            beta,R=residual_cov(M)
            if beta is not None:
                Z=M.copy();Z[5:,5:]=R
                f=flatcov(Z)
                rows.append(dict(degrees=deg,scope=scope,level=level+"_climate_residual",taxa=nt,sections=ng,**f,trace_share=f["trace"]/total))
    return rows

def regression(mats,deg,scope,nt,ng):
    rows=[];r2=[]
    for name in ("within_taxon","between_taxa","between_taxa_within_section"):
        if name not in mats:continue
        if name=="between_taxa" and nt-1-5<MIN_RESID:continue
        if name=="between_taxa_within_section" and (ng<2 or nt-ng-5<MIN_RESID):continue
        beta,R=residual_cov(mats[name])
        if beta is None:continue
        denom=np.trace(mats[name][5:,5:])
        r2.append(dict(degrees=deg,scope=scope,level=name,taxa=nt,sections=ng,
            trace_r2=1-np.trace(R)/denom,condition=np.linalg.cond(mats[name][:5,:5])))
        for i,a in enumerate(AXES):
            for j,t in enumerate(TRAITS):
                rows.append(dict(degrees=deg,scope=scope,level=name,taxa=nt,sections=ng,axis=a,trait=t,beta=beta[i,j]))
    if "between_sections" in mats:
        # Between-taxon variance partition for additive fixed effects (all taxa equal).
        # Pure climate/section fractions are descriptive in-sample sums of squares,
        # not causal attribution or comparable to phylogenetic variance.
        B=mats["between_taxa"];S=mats["between_taxa_within_section"]
        b,R0=residual_cov(B);c,R1=residual_cov(S)
        if b is not None and c is not None and nt-ng-5>=MIN_RESID and ng>=2:
            total=np.trace(B[5:,5:]);within=np.trace(S[5:,5:])
            env=1-np.trace(R0)/total;section=1-within/total;joint=1-np.trace(R1)/total
            r2.append(dict(degrees=deg,scope=scope,level="between_taxa_partition",taxa=nt,sections=ng,
                trace_r2=joint,climate_only=env,section_only=section,
                unique_climate=joint-section,unique_section=joint-env,shared=env+section-joint,
                unexplained=1-joint,condition=np.linalg.cond(S[:5,:5])))
    return rows,r2

def bootstrap(mu,V,lab,deg,scope):
    # Conditional on observed sections and taxa (within-section resampling);
    # no claim about unobserved sections or phylogenetic independence.
    if lab is None:
        strata=[np.arange(len(mu))]
    else:strata=[np.flatnonzero(lab==s) for s in np.unique(lab)]
    rng=np.random.default_rng(20261207+deg)
    vals={}
    for _ in range(BOOT):
        ix=np.concatenate([rng.choice(s,len(s),replace=True) for s in strata])
        mm=matrices(mu[ix],V[ix],None if lab is None else lab[ix])
        total=np.trace(mm["total"][5:,5:])
        for k,M in mm.items():
            f=flatcov(M);f["trace_share"]=f["trace"]/total
            for key,v in f.items():
                if key.startswith("r_") or key=="trace_share":vals.setdefault((k,key),[]).append(v)
        for k in ("within_taxon","between_taxa","between_taxa_within_section"):
            if k not in mm:continue
            if k=="between_taxa" and len(mu)-1-5<MIN_RESID:continue
            if k=="between_taxa_within_section" and (len(strata)<2 or len(mu)-len(strata)-5<MIN_RESID):continue
            b,R=residual_cov(mm[k])
            if b is not None:
                for i,a in enumerate(AXES):
                    for j,t in enumerate(TRAITS):vals.setdefault((k,a+"_to_"+t),[]).append(b[i,j])
    result=[]
    for (k,m),v in vals.items():
        z=np.asarray(v);z=z[np.isfinite(z)]
        lo,hi=np.quantile(z,[.025,.975]) if len(z)>=.9*BOOT else (np.nan,np.nan)
        result.append(dict(degrees=deg,scope=scope,level=k,metric=m,lo=lo,hi=hi,valid=len(z)))
    return result

def distance_moments(taxa):
    # Section-specific slopes on exact original rarefied cells. Group-centering
    # already removes fixed section/taxon intercept; these are descriptive
    # slope interactions with section, rather than adding a redundant intercept.
    n=len(taxa);u,v=UV
    store={key:np.zeros((n,p+1,p+1)) for key,p in (("B",3),("C_geo",2),("C_axis",6))}
    info=np.zeros(n,int)
    rng=np.random.default_rng(20261109)
    for _ in range(DRAWS):
        picks=[rng.choice(len(t["z"]),RAREFY,replace=False) for t in taxa]
        for i,(t,ix) in enumerate(zip(taxa,picks)):
            z=t["z"][ix];geo=t["geo"][ix]
            dx=z[u,:5]-z[v,:5];dy=np.linalg.norm(z[u,5:]-z[v,5:],axis=1)
            l=np.log1p(great_circle(geo[u],geo[v])/100)
            c=np.linalg.norm(dx,axis=1)
            b=(c>THRESH).astype(float);info[i]+=int(np.ptp(b)>0)
            for k,X in (("B",np.column_stack([b,l,l*l])),("C_geo",np.column_stack([c/np.sqrt(5),l])),("C_axis",np.column_stack([abs(dx),l]))):
                store[k][i]+=gram(X,dy[:,None])/DRAWS
    return store,info

def distance_rows(taxa,lab,deg):
    mats,info=distance_moments(taxa);n=len(taxa)
    masks={"all":np.ones(n,bool),"mapped":lab!="unmapped"}
    for s in np.unique(lab):
        if s!="unmapped" and (lab==s).sum()>=MIN_SLOPE:masks[s]=lab==s
    rows=[]
    for scope,ix in masks.items():
        if ix.sum()<MIN_SLOPE:continue
        # Conditional taxon bootstrap, equal taxon weighting on fixed cohort.
        rng=np.random.default_rng(20261207+deg)
        W=np.vstack([np.ones(ix.sum(),int),rng.multinomial(ix.sum(),np.full(ix.sum(),1/ix.sum()),size=BOOT)])
        for key,p,j in (("B",3,0),("C_geo",2,1),("C_axis",6,4)):
            M=aggregate(mats[key][ix],W)
            b=solve(M,p,1)[:,j,0]
            if key!="B":
                b=b*np.sqrt(np.maximum(M[:,j,j],0))/np.sqrt(np.maximum(M[:,p,p],0))
            if key=="B" and ((info>0)&ix).sum()<MIN_SLOPE:b[:]=np.nan
            if scope=="all":
                if key=="B":np.testing.assert_allclose(b[0],BREF[deg,"within"],atol=1e-8)
                elif key=="C_geo":
                    np.testing.assert_allclose(b[0],{1:.0779553073,5:.0797841469}[deg],atol=1e-8)
                else:np.testing.assert_allclose(b[0],{1:.0316564839,5:.135918823}[deg],atol=1e-8)
            rr=interval(b,BOOT)
            rows.append(dict(degrees=deg,scope=scope,analysis=key,taxa=int(ix.sum()),informative_taxa=int(((info>0)&ix).sum()),**rr))
    return rows

def run(d,raw,deg,mp):
    cells,_=geo_aggregate(d,deg,EXTRA);z,_=standardise_cells(cells,EXTRA)
    taxa=[];keys=[]
    for key,g in z.groupby("accepted_key",sort=True):
        keys.append(key)
        a=g[XCOL+YCOL].to_numpy(float)
        taxa.append(dict(z=a,geo=g[["latitude","longitude"]].to_numpy(float),n=len(a)))
    n=len(taxa);assert (n,len(z))==EXPECTED[deg]
    lab=resolve(raw,keys,mp)
    mu=np.stack([t["z"].mean(0) for t in taxa])
    V=np.stack([cov(t["z"],np.full(t["n"],1/t["n"])) for t in taxa])
    counts=np.array([t["n"] for t in taxa])
    coverage=[]
    for s in sorted(set(mp.values())|{"unmapped"}):
        m=lab==s
        coverage.append(dict(degrees=deg,section=s,taxa=int(m.sum()),taxon_cells=int(counts[m].sum())))
    mapped=lab!="unmapped";large=np.isin(lab,[s for s in np.unique(lab[mapped]) if (lab==s).sum()>=MIN_GROUP])
    scopes={"all":(np.ones(n,bool),False),"mapped":(mapped,True),"sections_ge3":(large,True)}
    for s in np.unique(lab[mapped]):
        if (lab==s).sum()>=MIN_SLOPE:scopes[s]=(lab==s,False)
    cr=[];rr=[];r2=[];ci=[];support=[]
    for s,(m,grouped) in scopes.items():
        nt=int(m.sum());ng=len(np.unique(lab[m])) if grouped else (1 if s not in ("all","mapped","sections_ge3") else 0)
        support.append(dict(degrees=deg,scope=s,taxa=nt,taxon_cells=int(counts[m].sum()),sections=ng,coverage_fraction=nt/n,
                            enough_between_fixed_effect_df=bool(grouped and ng>=2 and nt-ng-5>=MIN_RESID)))
        if nt<MIN_GROUP:continue
        L=lab[m] if grouped else None
        M=matrices(mu[m],V[m],L)
        cr+=covrows(M,deg,s,nt,ng)
        a,b=regression(M,deg,s,nt,ng);rr+=a;r2+=b
        ci+=bootstrap(mu[m],V[m],L,deg,s)
    return coverage,support,cr,rr,r2,ci,distance_rows(taxa,lab,deg)

def main():
    p=argparse.ArgumentParser()
    for k in ("source","receipt","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();d,prov=load_source(a.source,a.receipt,EXTRA)
    assert len(d)==157822 and d.accepted_key.nunique()==242
    raw=pd.read_csv(a.source,usecols=["accepted_key","taxon_name"],low_memory=False)
    assert len(raw)==313350
    t=pd.read_csv(MAP);assert t.species.is_unique and t.source_url.notna().all()
    mp=dict(zip(t.species,t.scheme+":"+t.section))
    names=("section_coverage","support","covariance","climate_slopes","variance_partition","intervals","distance_slopes")
    out={k:[] for k in names}
    for deg in (1,5):
        for k,v in zip(names,run(d,raw,deg,mp),strict=True):out[k]+=v
    a.out.mkdir(parents=True,exist_ok=True)
    for k,v in out.items():
        q=pd.DataFrame(v);q.to_csv(a.out/(k+".csv"),index=False)
        assert not any(c in q for c in ("obs_id","accepted_key","taxon_name","latitude","longitude"))
        # Preserve all aggregate data in artifact, core tables in log.
        if k=="intervals":continue
        if k=="climate_slopes":q=q[((q.axis=="annual_rain")&(q.trait=="angle"))|((q.axis=="precipitation_seasonality")&(q.trait=="chroma"))]
        print(k.upper()+"_BEGIN\n"+q.to_csv(index=False,float_format="%.9g")+k.upper()+"_END",flush=True)
    (a.out/"receipt.json").write_text(json.dumps(dict(status="exploratory_section_inclusive_covariance",
        source=prov,mapping_rows=len(t),section_concepts=len(set(mp.values())),
        weighting="original pooled z, equal taxon total weight, equal cells within taxon",
        decomposition="within taxon + between taxa within section + between observed sections (mapped cohort)",
        unknown="unmapped excluded only from section-inclusive partition; all-taxon covariance retained",
        section_fixed_effect="center taxon means within explicit prefixed regional concepts, same mapped cohort",
        inference="conditional taxon bootstrap pointwise; descriptive, no new significance claims",
        sections_ge3="omit singleton/small sections for same-cohort diagnostic, not significance selection",
        no_community_adjustment=True,no_pgls=True,no_raw_exports=True),indent=2)+"\n")
    print("PASS original cohort and within-distance point gates; hierarchical covariance identity",flush=True)

if __name__=="__main__":main()
