"""Restore historical section structure without geographic cells.
All outputs aggregate; unmapped taxa stay in the previously verified global run.
"""
import argparse,hashlib,json
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v5 import part1_grid_free_all_eligible as G
from analysis.v5 import part1_common_scale_bridge as B
from analysis.v5.part1_all_eligible import trait_cohorts
from analysis.v5.part1_section_integration import resolve
from analysis.v5.part1_section_reanalysis import node_weights

MAP=Path("analysis/v5/taxonomy/section_regional_explicit_v3.csv")
LEVELS=("within_taxon","among_taxa","within_section_mean","among_sections","section_adjusted_minus_within_taxon")

def mapped_data(df,cohort,mean,sd,raw,mp):
    keys=list(df.groupby("accepted_key",sort=True).groups)
    data,traits=G.prepare(df,cohort,mean,sd)
    lab=resolve(raw,keys,mp)
    assert len(lab)==len(data)
    keep=lab!="unmapped"
    return [t for t,k in zip(data,keep) if k],traits,lab[keep],lab,data

def factors(lab):
    names,c=np.unique(lab,return_counts=True);count=dict(zip(names,c))
    n=np.array([count[s] for s in lab])
    return {"mapped_equal_taxon":np.ones(len(lab)),"mapped_equal_section":1/n,
            "supported_equal_taxon":(n>=3).astype(float),
            "supported_equal_section":np.where(n>=3,1/n,0.)}

def section_cov(mu,V,lab,W):
    """W rows sum to one; conditional covariance hierarchy on known sections."""
    within=B.aggregate(V,W);between=B.batched_cov(mu,W)
    means=np.zeros_like(between)
    center=W@mu
    for s in np.unique(lab):
        ix=lab==s;w=W[:,ix];mass=w.sum(1)
        m=np.divide(w@mu[ix],mass[:,None],out=np.zeros_like(center),where=mass[:,None]>0)
        d=m-center
        means+=mass[:,None,None]*d[:,:,None]*d[:,None,:]
    inner=between-means
    np.testing.assert_allclose(within+inner+means,within+between,atol=1e-9)
    return dict(within_taxon=within,among_taxa=between,within_section_mean=inner,among_sections=means,total=within+between)

def info_report(v,infer=False,point=False):
    if point:
        return dict(estimate=float(v[0]),lo=np.nan,hi=np.nan,p=np.nan,valid=0)
    return G.report(v,infer)

def trait_shares(M,k):
    D=np.diagonal(M[:,5:5+k,5:5+k],axis1=1,axis2=2)
    return np.column_stack([D.sum(1),D[:,:2].sum(1),D]) if k==3 else D

def fit_cov(M,k,geo=False):
    ix=list(range(5))+(list(range(5+k,8+k)) if geo else [])
    yy=list(range(5,5+k))
    return G.fit(M[:,ix][:,:,ix],M[:,ix][:,:,yy])[:,:5]

def r2(M,k):
    A=M[:,:5,:5];C=M[:,:5,5:5+k];beta=G.fit(A,C)
    var=np.trace(M[:,5:5+k,5:5+k],axis1=1,axis2=2)
    explained=np.sum(beta*C,axis=(1,2))
    return np.divide(explained,var,out=np.full(len(var),np.nan),where=var>1e-12),var

def direct(data,traits,lab,cohort,W):
    k=len(traits);N=np.array([t["n"] for t in data])
    mu=np.stack([t["v"].mean(0) for t in data])
    V=np.stack([B.cov(t["v"],np.full(t["n"],1/t["n"])) for t in data])
    var=[];signed=[];part=[];support=[]
    scopes=factors(lab)
    # Keep every section, even if its individual regression is unsupported.
    scopes.update({"section:"+s:(lab==s).astype(float) for s in np.unique(lab)})
    scopes.update({"omit:"+s:(lab!=s).astype(float) for s in np.unique(lab)})
    for scope,f in scopes.items():
        ix=f>0
        if not ix.any():continue
        n=int(ix.sum());ns=int(np.unique(lab[ix]).size)
        point=scope.startswith("omit:") or (scope.startswith("section:") and n<8)
        w=G.normalize(W[:1 if point else len(W)]*f[None,:])
        M=section_cov(mu,V,lab,w)
        meta=dict(cohort=cohort,scope=scope,taxa=n,sections=ns,records=int(N[ix].sum()))
        support.append(dict(**meta,singletons=int((N[ix]==1).sum()),
            taxa_with_within_climate_variation=int((np.trace(V[ix,:5,:5],axis1=1,axis2=2)>1e-12).sum())))
        if not scope.startswith("omit:"):
            den=trait_shares(M["total"],k)
            for level in ("within_taxon","among_taxa","within_section_mean","among_sections"):
                values=np.divide(trait_shares(M[level],k),den,out=np.full_like(den,np.nan),where=den>1e-12)
                for j,t in enumerate(G.endpoints(traits)):
                    var.append(dict(**meta,level=level,trait=t,metric="variance_share",**info_report(values[:,j],point=point)))
                if k==3:
                    q=M[level][:,5:8,5:8]
                    for i,j in ((0,1),(0,2),(1,2)):
                        v=q[:,i,j];d=np.sqrt(np.maximum(q[:,i,i]*q[:,j,j],0))
                        var.append(dict(**meta,level=level,trait=traits[i]+"__"+traits[j],metric="covariance",**info_report(v,point=point)))
                        var.append(dict(**meta,level=level,trait=traits[i]+"__"+traits[j],metric="correlation",
                                        **info_report(np.divide(v,d,out=np.full(len(v),np.nan),where=d>1e-12),point=point)))
            # Climate and historical section partition among taxon means.
            # Both climate-only and section-adjusted R2 on same empirical weights.
            ra,va=r2(M["among_taxa"],k);ri,vi=r2(M["within_section_mean"],k)
            section=np.divide(va-vi,va,out=np.full(len(va),np.nan),where=va>1e-12)
            unique=np.divide(ri*vi,va,out=np.full(len(va),np.nan),where=va>1e-12)
            joint=section+unique
            for name,v in (("unique_climate",unique),("unique_section",joint-ra),
                           ("shared",ra-unique),("unexplained",1-joint)):
                part.append(dict(**meta,component=name,**info_report(v,point=point)))
        for spec in ("climate_only","continuous_position"):
            coef={name:fit_cov(M[name],k,spec=="continuous_position") for name in LEVELS[:-1]}
            coef[LEVELS[-1]]=coef["within_section_mean"]-coef["within_taxon"]
            for level,b in coef.items():
                for i,axis in enumerate(B.AXES):
                    for j,t in enumerate(traits):
                        infer=(cohort=="joint" and scope=="mapped_equal_taxon" and spec=="climate_only"
                               and level in ("within_section_mean",LEVELS[-1]))
                        signed.append(dict(**meta,spec=spec,level=level,axis=axis,trait=t,
                            taxa_with_axis_variation=int((V[ix,i,i]>1e-12).sum()),
                            **info_report(b[:,i,j],infer,point)))
    return var,signed,part,support

def pair_strata(lab,i,j):
    if j is None:return lab[i]
    return np.array(["|".join(sorted((lab[a],lab[b]))) for a,b in zip(i,j)])

def balanced_aggregate(F,W,i,j,labels):
    """Each represented section(/pair) gets equal mass in each valid draw."""
    parts=[]
    for s in np.unique(labels):
        mask=labels==s
        parts.append(G.agg_group(F[mask],W,i[mask],None if j is None else j[mask],np.ones(mask.sum())))
    return np.mean(parts,axis=0)

def pair_fit(Z,level,nx,ny):
    A=Z[:,:nx*nx].reshape(-1,nx,nx).copy()
    C=Z[:,nx*nx:nx*nx+nx*ny].reshape(-1,nx,ny).copy()
    x=Z[:,nx*nx+nx*ny:nx*nx+nx*ny+nx];y=Z[:,-ny:]
    if level=="between_taxon_means":
        A-=x[:,:,None]*x[:,None,:];C-=x[:,:,None]*y[:,None,:]
    models={}
    for family,ix,names in (("continuous",[0,1],("climate_squared_rms","geography_chord_squared")),
                              ("axes",[2,3,4,5,6,1],B.AXES+("geography_chord_squared",))):
        models[family]=(G.fit(A[:,ix][:,:,ix],C[:,ix,:]),names)
    return models

def distance(data,traits,lab,cohort,W):
    sets,_=G.pair_dataset(data,traits);ends=G.endpoints(traits)
    f=factors(lab);supported=f["supported_equal_taxon"]>0
    rows=[];support=[]
    for level,D in sets.items():
        i,j=D["i"],D["j"];x,y=D["x"],D["y"];nx=x.shape[1];ny=y.shape[1]
        F=np.column_stack([D["A"].reshape(len(i),-1),D["C"].reshape(len(i),-1),x,y])
        labels=pair_strata(lab,i,j)
        supp=supported[i] if j is None else supported[i]&supported[j]
        scopes=[("mapped_equal_taxon",np.ones(len(i),bool),False,False),
                ("mapped_equal_section",np.ones(len(i),bool),True,False),
                ("supported_equal_taxon",supp,False,False),
                ("supported_equal_section",supp,True,False)]
        if j is not None:
            same=lab[i]==lab[j]
            scopes += [("same_section",same,False,False),("different_section",~same,False,False)]
        scopes += [("stratum:"+s,labels==s,False,True) for s in np.unique(labels)]
        fitted={}
        for scope,mask,balanced,point in scopes:
            if not mask.any():continue
            a=i[mask];b=None if j is None else j[mask];ids=np.unique(a if b is None else np.r_[a,b])
            strata=labels[mask]
            ww=W[:1] if point else W
            Z=balanced_aggregate(F[mask],ww,a,b,strata) if balanced else G.agg_group(F[mask],ww,a,b,np.ones(mask.sum()))
            models=pair_fit(Z,level,nx,ny)
            fitted[scope]=models
            meta=dict(cohort=cohort,level=level,scope=scope,taxa=len(ids),sections=len(np.unique(lab[ids])),
                      groups=int(mask.sum()),record_pairs=int(D["pairs"][mask].sum()),strata=len(np.unique(strata)))
            support.append(meta)
            for family,(beta,names) in models.items():
                for p,name in enumerate(names):
                    for k,t in enumerate(ends):
                        rows.append(dict(**meta,family=family,predictor=name,trait=t,**info_report(beta[:,p,k],point=point)))
        if "same_section" in fitted and "different_section" in fitted:
            for family,(a,names) in fitted["different_section"].items():
                b=fitted["same_section"][family][0]
                delta=a-b
                for p,name in enumerate(names):
                    for k,t in enumerate(ends):
                        rows.append(dict(cohort=cohort,level=level,scope="different_minus_same",taxa=len(np.unique(np.r_[i,j])),
                            sections=len(np.unique(lab)),groups=len(i),record_pairs=int(D["pairs"].sum()),
                            strata=len(np.unique(labels)),family=family,predictor=name,trait=t,
                            **info_report(delta[:,p,k],cohort=="joint" and family=="continuous")))
        print("PASS mapped all-pair section projections",cohort,level,len(i),flush=True)
    return rows,support

def main():
    p=argparse.ArgumentParser()
    for name in ("source","receipt","out"):p.add_argument("--"+name,type=Path,required=True)
    a=p.parse_args();d,prov=B.load_source(a.source,a.receipt,B.EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    _,mean,sd=B.prepare(d,"photo_equal")
    raw=pd.read_csv(a.source,usecols=["accepted_key","taxon_name"],low_memory=False);assert len(raw)==313350
    table=pd.read_csv(MAP);assert len(table)==174 and table.species.is_unique
    mp=dict(zip(table.species,table.scheme+":"+table.section))
    single,coverage=trait_cohorts(a.source)
    assert [(len(single[t]),single[t].accepted_key.nunique()) for t in G.TRAITS]==[(170066,244),(186439,244),(176048,243)]
    A=[];S=[];P=[];U=[];D=[];Q=[];C=[]
    for z,(cohort,df) in enumerate((("joint",d),*single.items())):
        data,traits,lab,all_lab,all_data=mapped_data(df,cohort,mean,sd,raw,mp)
        assert len(all_data)==df.accepted_key.nunique()
        C.append(dict(cohort=cohort,section="ALL_ELIGIBLE",taxa=len(all_data),records=len(df)))
        for name in np.unique(all_lab):
            ix=all_lab==name
            C.append(dict(cohort=cohort,section=name,taxa=int(ix.sum()),records=sum(t["n"] for t,k in zip(all_data,ix) if k)))
        W=node_weights(lab,G.BOOT,202612081+z).astype(float)
        r,s,p,u=direct(data,traits,lab,cohort,W);A+=r;S+=s;P+=p;U+=u
        r,q=distance(data,traits,lab,cohort,W);D+=r;Q+=q
        print("PASS section cohort",cohort,len(data),sum(t["n"] for t in data),flush=True)
    S=pd.DataFrame(S);D=pd.DataFrame(D)
    G.adjust(S,S.cohort.eq("joint")&S.scope.eq("mapped_equal_taxon")&S.spec.eq("climate_only")&
        S.level.isin(["within_section_mean",LEVELS[-1]]),30)
    G.adjust(D,D.cohort.eq("joint")&D.scope.eq("different_minus_same")&D.family.eq("continuous"),20)
    frames={"section_coverage":pd.DataFrame(C),"variance":pd.DataFrame(A),"signed":S,"climate_section_partition":pd.DataFrame(P),
            "signed_support":pd.DataFrame(U),"distance":D,"pair_support":pd.DataFrame(Q)}
    a.out.mkdir(parents=True,exist_ok=True)
    for name,f in frames.items():
        assert not set(f)&{"accepted_key","taxon_name","obs_id","latitude","longitude","keys"}
        f.to_csv(a.out/(name+".csv"),index=False)
        if name=="variance":f=f[f.cohort.eq("joint")&f.metric.eq("variance_share")&f.trait.eq("joint3")&~f.scope.str.startswith("section:")]
        elif name=="signed":f=f[f.cohort.eq("joint")&f.spec.eq("climate_only")&
            ((f.scope.eq("mapped_equal_taxon"))|((f.axis.eq("annual_rain")&f.trait.eq("angle"))|(f.axis.isin(["annual_rain","radiation","precipitation_seasonality"])&f.trait.eq("chroma"))))]
        elif name=="distance":f=f[f.cohort.eq("joint")&f.family.eq("continuous")&f.trait.isin(["joint3","joint2_angle_chroma"])&~f.scope.str.startswith("stratum:")]
        elif name=="pair_support":f=f[f.cohort.eq("joint")&~f.scope.str.startswith("stratum:")]
        elif name in ("climate_section_partition","signed_support"):f=f[f.cohort.eq("joint")&~f.scope.str.startswith("section:")&~f.scope.str.startswith("omit:")]
        print(name.upper()+"_BEGIN\n"+f.to_csv(index=False,float_format="%.10g")+name.upper()+"_END",flush=True)
    receipt=dict(status="grid_free_section_A_B",source=prov,map_sha256=hashlib.sha256(MAP.read_bytes()).hexdigest(),
        mapping_names=174,bootstrap=G.BOOT,conditional_on_historical_sections=True,no_geographic_cells=True,
        no_taxon_record_cutoff=True,no_pair_rarefaction=True,all_global_reference_retained=True,
        families=[30,20],same_section_is_not_phylogeny=True,no_raw_exports=True)
    (a.out/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print("PASS grid-free section A/B",flush=True)
if __name__=="__main__":main()
