"""Section-balanced reanalysis of all displayed Part I endpoints.

Original within-taxon or taxon-pair centering absorbs section intercepts.
Equal weighting of adequately supported sections / section pairs changes the
target population, not the causal estimand. No community variables or PGLS.
"""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests
from analysis.v4 import s1_h3_climate_analogue_alignment as h
from analysis.v4.s1_climate_trait_hypervolume import load_source,geo_aggregate,standardise_cells
from analysis.v5.part1_community_context import EXTRA,EXPECTED,DRAWS,RAREFY,UV
from analysis.v5.part1_bidirectional_distance import great_circle
from analysis.v5.part1_all_community_sensitivity import THRESH,BREF,CROSS,AXES,TRAITS,gram,solve,aggregate,interval
from analysis.v5.part1_section_integration import resolve,cov,matrices,flatcov

MAP=Path("analysis/v5/taxonomy/section_regional_explicit_v3.csv")
REF=Path("analysis/v5/results/part1_bidirectional_distance")
RREF=Path("analysis/v5/results/native_seasonality/v5_signed_pairs_seasonal.csv")
Y=("joint","angle","chroma","outline")
MODELS={"B":(3,("nonanalogue","log_geo","log_geo2"),1),
        "C_geo":(2,("climate_distance","geographic_distance"),4),
        "C_axis":(6,AXES+("geographic_distance",),4)}
FOCUS={"B":0,"C_geo":1,"C_axis":4}
SECTIONS=("America_Petrak1917:Onotrophe","WestEurasia_traditional:Cirsium")
NBOOT=1999
RBOOT=499
MIN_SECTION=3
MIN_TAXA=8
MIN_CROSS=10

def node_weights(lab,boot,seed):
    rng=np.random.default_rng(seed)
    W=np.ones((boot+1,len(lab)),int)
    # Fixed observed composition: bootstrap taxa independently inside each
    # observed section; unknowns form a sampling stratum only, never a section.
    for g in np.unique(lab):
        ix=np.flatnonzero(lab==g)
        W[1:,ix]=rng.multinomial(len(ix),np.full(len(ix),1/len(ix)),size=boot)
    return W

def group_labels(lab,a,b,within):
    if within:return lab[a].copy()
    return np.array(["|".join(sorted((lab[i],lab[j]))) for i,j in zip(a,b)])

def group_support(lab,a,b,within,mask):
    """Section/pair support determined by names and sampling, not outcomes."""
    labels=group_labels(lab,a,b,within)
    good=mask.copy()
    for s in np.unique(labels[mask]):
        q=mask&(labels==s)
        if within:
            ok=q.sum()>=MIN_SECTION
        else:
            pair=s.split("|")
            involved=np.unique(np.r_[a[q],b[q]])
            ok=q.sum()>=3 and all(np.sum(lab[involved]==v)>=MIN_SECTION for v in set(pair))
        if not ok:good[q]=False
    return labels,good

def balanced(w,labels,mask):
    """Equal total weight to each fixed represented stratum.
    Empty stratum in a bootstrap makes that replicate unsupported."""
    W=np.zeros_like(w,dtype=float)
    ok=np.ones(len(w),bool)
    strata=np.unique(labels[mask])
    for s in strata:
        m=mask&(labels==s)
        z=w[:,m].astype(float);den=z.sum(1)
        ok&=den>0
        W[:,m]=np.divide(z,den[:,None],out=np.zeros_like(z),where=den[:,None]>0)
    if not len(strata):ok[:]=False
    return W,ok,len(strata)

def fsolve(M,p,k,std=False):
    b=solve(M,p,k)
    if std:
        x=np.sqrt(np.maximum(np.diagonal(M[:,:p,:p],axis1=1,axis2=2),0))
        y=np.sqrt(np.maximum(np.diagonal(M[:,p:,p:],axis1=1,axis2=2),0))
        b=np.divide(b*x[:,:,None],y[:,None,:],out=np.full_like(b,np.nan),where=y[:,None,:]>0)
    return b

def stats(v,boot):
    rr=interval(v,boot)
    return {**rr,"status":"estimated" if np.isfinite(rr["lo"]) else "insufficient_support"}

def original_pairs(taxa,sector,lab):
    n=len(taxa);i,j=np.triu_indices(n,1);keep=sector[i]!=sector[j]
    groups={"within":(np.arange(n),np.arange(n)),"cross":(i[keep],j[keep])}
    acc={lev:{k:np.zeros((len(a),p+t,p+t)) for k,(p,_,t) in MODELS.items()} for lev,(a,b) in groups.items()}
    info={lev:np.zeros(len(a),int) for lev,(a,b) in groups.items()}
    # R2: four original signed estimands and three section-weighting variants.
    specs=[(s,l) for s in ("all_cells","analogues") for l in ("within_pair","pair_mean")]
    rscopes=("all","mapped","supported","section_equal")
    sm={(s,l,v):np.zeros((RBOOT+1,8,8)) for s,l in specs for v in rscopes}
    sv={k:np.ones(RBOOT+1,bool) for k in sm}
    support={v:[] for v in rscopes}
    nst=np.vstack([np.ones(n,int),np.random.default_rng(20261112).multinomial(n,np.full(n,1/n),size=RBOOT)])
    nsec=node_weights(lab,RBOOT,202612071)
    rng=np.random.default_rng(20261109)
    for _ in range(DRAWS):
        picks=[rng.choice(len(t["x"]),RAREFY,replace=False) for t in taxa]
        x,y,g=(np.stack([t[k][a] for t,a in zip(taxa,picks)]) for k in ("x","y","geo"))
        for lev,(a,b) in groups.items():
            u,v=UV if lev=="within" else CROSS
            dx=x[a[:,None],u]-x[b[:,None],v]
            dy=np.abs(y[a[:,None],u]-y[b[:,None],v])
            joint=np.linalg.norm(dy,axis=2,keepdims=True)
            Y4=np.concatenate([joint,dy],axis=2)
            c=np.linalg.norm(dx,axis=2)
            l=np.log1p(great_circle(g[a[:,None],u],g[b[:,None],v])/100)
            ind=(c>THRESH).astype(float)
            info[lev]+=np.ptp(ind,axis=1)>0
            for k,X,Y_ in [("B",np.stack([ind,l,l*l],axis=2),joint),
                           ("C_geo",np.stack([c/np.sqrt(5),l],axis=2),Y4),
                           ("C_axis",np.concatenate([abs(dx),l[:,:,None]],axis=2),Y4)]:
                Z=np.concatenate([X,Y_],axis=2);Z-=Z.mean(1,keepdims=True)
                acc[lev][k]+=np.einsum("nki,nkj->nij",Z,Z)/len(u)/DRAWS
        pair,meta=h.matched_pairs(x,y,sector,THRESH)
        assert meta["status"]=="qualified"
        a,b=pair["i"],pair["j"];u,v=CROSS
        X=x[a[:,None],u]-x[b[:,None],v]
        Y_=y[a[:,None],u]-y[b[:,None],v]
        Q=np.concatenate([X,Y_],axis=2)
        W0=nst[:,a]*nst[:,b];W1=nsec[:,a]*nsec[:,b]
        mapped=(lab[a]!="unmapped")&(lab[b]!="unmapped")
        labels,good=group_support(lab,a,b,False,mapped)
        bal,balok,nstr=balanced(W1,labels,good)
        for scope,W,keep,valid,nstrata in [
            ("all",W0,np.ones(len(a),bool),np.ones(RBOOT+1,bool),0),
            ("mapped",W1*mapped[None,:],mapped,np.ones(RBOOT+1,bool),len(np.unique(labels[mapped]))),
            ("supported",W1*good[None,:],good,np.ones(RBOOT+1,bool),nstr),
            ("section_equal",bal,good,balok,nstr)]:
            nt=len(np.unique(np.r_[a[keep],b[keep]]));ng=int(keep.sum())
            support[scope].append((nt,ng,nstrata))
            if scope=="section_equal" and nstrata<2:valid[:]=False
            valid=valid&(W.sum(1)>0)&(nt>=MIN_CROSS)&(ng>=MIN_CROSS)
            for sample,scale in specs:
                w=np.ones(Q.shape[:2]) if sample=="all_cells" else pair["mask"].reshape(len(a),64).astype(float)
                w=w/w.sum(1,keepdims=True)
                m=(Q*w[:,:,None]).sum(1)
                if scale=="pair_mean":G=m[:,:,None]*m[:,None,:]
                else:
                    q=Q-m[:,None,:]
                    G=np.einsum("nki,nkj,nk->nij",q,q,w)
                key=(sample,scale,scope)
                sm[key]+=aggregate(G,W)/DRAWS
                sv[key]&=valid
    return groups,acc,info,sm,sv,support

def distance_rows(deg,lab,groups,acc,info):
    rows=[];changes=[];supports=[];tests=[]
    Wn=node_weights(lab,NBOOT,202612071)
    refgeo=pd.read_csv(REF/"part1_distance_log_rounded.csv")
    refaxis=pd.read_csv(REF/"part1_climate_axes_context_tests_log_precision.csv")
    for lev,(a,b) in groups.items():
        w=Wn[:,a].astype(float)
        if lev=="cross":w*=Wn[:,b]
        mapped=(lab[a]!="unmapped")&(lab[b]!="unmapped")
        labels,good=group_support(lab,a,b,lev=="within",mapped)
        bal,bok,nstr=balanced(w,labels,good)
        scopes={"all":(w,np.ones(len(a),bool),np.ones(len(w),bool),0),
                "mapped":(w*mapped[None,:],mapped,np.ones(len(w),bool),len(np.unique(labels[mapped]))),
                "supported":(w*good[None,:],good,np.ones(len(w),bool),nstr),
                "section_equal":(bal,good,bok&(nstr>=2),nstr)}
        if lev=="within":
            for s in SECTIONS:
                keep=(lab[a]==s)
                scopes[s]=(w*keep[None,:],keep,np.ones(len(w),bool),1)
        for scope,(W,keep,ok,nstrata) in scopes.items():
            nt=len(np.unique(np.r_[a[keep],b[keep]]));ng=int(keep.sum())
            ni=len(np.unique(np.r_[a[keep&(info[lev]>0)],b[keep&(info[lev]>0)]]))
            supports.append(dict(degrees=deg,analysis="distance",level=lev,scope=scope,taxa=nt,groups=ng,strata=nstrata,informative_taxa=ni))
        for key,(p,terms,k) in MODELS.items():
            estimates={}
            for scope,(W,keep,ok,nstrata) in scopes.items():
                nt=len(np.unique(np.r_[a[keep],b[keep]]));ng=int(keep.sum())
                M=aggregate(acc[lev][key],W)
                raw=fsolve(M,p,k);v=raw if key=="B" else fsolve(M,p,k,True)
                allowed=ok&(W.sum(1)>0)&(nt>=MIN_TAXA)&(ng>=MIN_TAXA)
                if key=="B":
                    q=keep&(info[lev]>0)
                    allowed&=len(np.unique(np.r_[a[q],b[q]]))>=MIN_TAXA
                v[~allowed]=np.nan;raw[~allowed]=np.nan
                estimates[scope]=(v,raw)
                if scope=="all":
                    if key=="B":np.testing.assert_allclose(v[0,0,0],BREF[deg,lev],atol=1e-8,rtol=0)
                    else:
                        ref=refgeo if key=="C_geo" else refaxis
                        oldlev="within_taxon" if lev=="within" else "cross_sector_taxon_pair"
                        ref=ref[(ref.degrees==deg)&(ref.level==oldlev)]
                        for j,term in enumerate(terms):
                            if key=="C_axis" and j==5:continue
                            for t,trait in enumerate(Y):
                                r=ref[(ref.endpoint==trait)&(ref.effect==term)] if key=="C_geo" else ref[(ref.endpoint==trait)&(ref.model=="axis")&(ref.axis==term)]
                                np.testing.assert_allclose(v[0,j,t],r.estimate.iloc[0],atol=1e-6,rtol=0)
                ix=range(1) if key=="B" else range(p if key=="C_geo" else 5)
                for j in ix:
                    for t in range(k):
                        rows.append(dict(degrees=deg,analysis=key,level=lev,scope=scope,term=terms[j],trait=Y[t],
                            **stats(v[:,j,t],NBOOT)))
            j=FOCUS[key]
            u=estimates["supported"][0][:,j,0];v=estimates["section_equal"][0][:,j,0]
            changes.append(dict(degrees=deg,analysis=key,level=lev,comparison="equal_section_minus_same_supported",term=terms[j],trait="joint",**stats(v-u,NBOOT)))
            if lev=="within":
                # Formal difference of raw slopes in original common scales.
                a0=estimates[SECTIONS[0]][1][:,j,0];b0=estimates[SECTIONS[1]][1][:,j,0]
                tests.append(dict(degrees=deg,analysis=key,level=lev,comparison="America_minus_WestEurasia_raw_slope",term=terms[j],trait="joint",**stats(a0-b0,NBOOT)))
    return rows,changes,supports,tests

def signed_rows(deg,sm,sv,support):
    rows=[];changes=[];ss=[]
    ref=pd.read_csv(RREF);ref=ref[ref.degrees==deg]
    vals={}
    for (sample,scale,scope),M in sm.items():
        v=solve(M,5,3);v[~sv[sample,scale,scope]]=np.nan
        vals[sample,scale,scope]=v
        for j,axis in enumerate(AXES):
            for k,t in enumerate(TRAITS):
                if scope=="all":
                    r=ref[(ref["sample"]==sample)&(ref.scale==scale)&(ref.axis==axis)&(ref.trait==t)].iloc[0]
                    np.testing.assert_allclose(v[0,j,k],r.beta,atol=1e-9,rtol=1e-8)
                    np.testing.assert_allclose(np.quantile(v[1:,j,k],[.025,.975]),[r.lo,r.hi],atol=1e-9,rtol=1e-8)
                rows.append(dict(degrees=deg,analysis="R2",level=sample+":"+scale,scope=scope,term=axis,trait=t,**stats(v[:,j,k],RBOOT)))
    for scope,s in support.items():
        ss.append(dict(degrees=deg,analysis="signed",level="all_original_specs",scope=scope,taxa=min(q[0] for q in s),groups=min(q[1] for q in s),strata=min(q[2] for q in s),informative_taxa=np.nan))
    for sample,scale in [(s,l) for s in ("all_cells","analogues") for l in ("within_pair","pair_mean")]:
        for j,k in ((0,0),(4,1)):
            a=vals[sample,scale,"supported"][:,j,k];b=vals[sample,scale,"section_equal"][:,j,k]
            changes.append(dict(degrees=deg,analysis="R2",level=sample+":"+scale,comparison="equal_section_pair_minus_same_supported",term=AXES[j],trait=TRAITS[k],**stats(b-a,RBOOT)))
    return rows,changes,ss

def within_signed(deg,taxa,lab):
    # Additional section × climate interaction in within-taxon signed gradients,
    # not the original R2 cross-sector taxon-pair estimand.
    Z=[np.column_stack([t["x"],t["y"]]) for t in taxa]
    M=np.stack([cov(z,np.full(len(z),1/len(z))) for z in Z])
    w=node_weights(lab,NBOOT,202612071)
    vals={};rows=[];tests=[]
    for s in SECTIONS:
        m=lab==s
        v=solve(aggregate(M,w*m[None,:]),5,3)
        if m.sum()<MIN_TAXA:v[:]=np.nan
        vals[s]=v
        for j,a in enumerate(AXES):
            for k,t in enumerate(TRAITS):
                rows.append(dict(degrees=deg,analysis="within_signed",level="within_taxon",scope=s,term=a,trait=t,**stats(v[:,j,k],NBOOT)))
    for j,k in ((0,0),(4,1)):
        a=vals[SECTIONS[0]][:,j,k];b=vals[SECTIONS[1]][:,j,k]
        tests.append(dict(degrees=deg,analysis="within_signed",level="within_taxon",comparison="America_minus_WestEurasia_raw_slope",term=AXES[j],trait=TRAITS[k],**stats(a-b,NBOOT)))
    return rows,tests

def run(deg,d,raw,mp):
    cells,_=geo_aggregate(d,deg,EXTRA);z,_=standardise_cells(cells,EXTRA)
    taxa=h.eligible_taxa(z);n=len(taxa);assert (n,len(z))==EXPECTED[deg]
    keys=[]
    for t,(key,g) in zip(taxa,z.groupby("accepted_key",sort=True),strict=True):
        assert t["taxon"]==str(key);keys.append(key)
        t["x"]=np.column_stack([t["x"],g[["_z6","_z7"]].to_numpy()])
        t["geo"]=g[["latitude","longitude"]].to_numpy()
    lab=resolve(raw,keys,mp)
    sector=np.array([t["sector"] for t in taxa])
    a,b,c,sm,sv,support=original_pairs(taxa,sector,lab)
    rows,ch,ss,tt=distance_rows(deg,lab,a,b,c)
    r,cc,s=signed_rows(deg,sm,sv,support)
    q,t=within_signed(deg,taxa,lab)
    return rows+r+q,ch+cc,ss+s,tt+t

def main():
    p=argparse.ArgumentParser()
    for k in ("source","receipt","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();d,prov=load_source(a.source,a.receipt,EXTRA)
    assert len(d)==157822
    raw=pd.read_csv(a.source,usecols=["accepted_key","taxon_name"],low_memory=False);assert len(raw)==313350
    t=pd.read_csv(MAP);assert t.species.is_unique
    mp=dict(zip(t.species,t.scheme+":"+t.section))
    out={k:[] for k in ("coefficients","changes","support","section_contrasts")}
    for deg in (1,5):
        for k,v in zip(out,run(deg,d,raw,mp),strict=True):out[k]+=v
    a.out.mkdir(parents=True,exist_ok=True)
    for k,v in out.items():
        q=pd.DataFrame(v)
        if k=="section_contrasts":
            assert len(q)==10
            pv=q.p;q["holm10"]=np.where(pv.notna(),multipletests(pv.fillna(1),method="holm")[1],np.nan)
        q.to_csv(a.out/(k+".csv"),index=False)
        assert not any(c in q for c in ("obs_id","accepted_key","taxon_name","latitude","longitude"))
        if k=="coefficients":
            q=q[((q.analysis=="B")|(q.analysis=="C_geo")&(q.term=="geographic_distance")|(q.analysis=="C_axis")&(q.term=="precipitation_seasonality"))&(q.trait=="joint")|
                q.analysis.isin(["R2","within_signed"])&(((q.term=="annual_rain")&(q.trait=="angle"))|((q.term=="precipitation_seasonality")&(q.trait=="chroma")))&q.level.isin(["all_cells:within_pair","within_taxon"])]
        print(k.upper()+"_BEGIN\n"+q.to_csv(index=False,float_format="%.9g")+k.upper()+"_END",flush=True)
    (a.out/"receipt.json").write_text(json.dumps(dict(status="section_only_reanalysis",source=prov,
        mapping_rows=len(t),rarefy=8,draws=24,boot_distance=NBOOT,boot_signed_original=RBOOT,
        all_original_point_gates=True,all_120_original_R2_point_and_interval_gates=True,
        section_equal="fixed adequately supported sections or section pairs equal weight; same-support baseline; >=3 taxa per represented section in each stratum; >=2 strata for equal weighting; >=8 taxa/groups (R2 >=10)",
        section_contrasts="ten fixed raw slope contrasts, America historic Onotrophe versus West Eurasia historic Cirsium; Holm10",
        unknown="never assigned to a section; resampling stratum only",
        inference="conditional taxa bootstrap; no causal, phylogenetic or section-wide generalization",
        no_community_adjustment=True,no_pgls=True,no_raw_exports=True),indent=2)+"\n")
    print("PASS B/C original points, R2 all 120 original points and intervals; complete section-only sensitivity",flush=True)

if __name__=="__main__":main()
