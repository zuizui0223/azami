"""Section-only Part I audit and fixed leave-section-out sensitivity.

Taxonomic assignments from the explicitly checked East Asian section scheme.
No PGLS, community covariates, trait-defined groups, or inferred unknown labels.
Outputs aggregate counts and results, never eligible taxon names or locations.
"""
import argparse,json,re
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v4.s1_climate_trait_hypervolume import load_source,geo_aggregate,standardise_cells
from analysis.v4 import s1_h3_climate_analogue_alignment as h
from analysis.v5.part1_community_context import EXTRA,EXPECTED,DRAWS,RAREFY,UV,BOOT,SEED,NBOOT,AXIS_SEED,taxon_weights,great_circle
from analysis.v5.part1_all_community_sensitivity import gram,solve,aggregate,interval,THRESH,BREF,BS,SS,CROSS,AXES,TRAITS

MAP=Path("analysis/v5/taxonomy/section_east_asia_verified.csv")
R2REF=Path("analysis/v5/results/native_seasonality/v5_signed_pairs_seasonal.csv")
MIN_SECTION=8
MIN_CROSS=10
MIN_LEAVE=20

def binomial(name):
    # Accept explicit species and named infraspecific source labels, not hybrids.
    s=str(name).strip()
    if "×" in s or re.search(r"\s[xX]\s",s):return None
    m=re.match(r"^(Cirsium [a-z][a-z-]+)(?:\s|$)",s)
    return m.group(1) if m else None

def labels(source,keys):
    t=pd.read_csv(MAP)
    assert not t.species.duplicated().any() and t.source_url.notna().all()
    mp=dict(zip(t.species,t.section))
    names=source.groupby("accepted_key").taxon_name.agg(lambda v:set(v.dropna().astype(str)))
    result={}
    for k in keys:
        explicit=binomial(k)
        if explicit in mp:result[k]=mp[explicit];continue
        # If an accepted key is a scientific name, do not override an unverified
        # accepted name with a source synonym. For opaque keys require ALL
        # source binomials to be covered and agree on section.
        if explicit is not None:result[k]="unmapped";continue
        q={mp.get(binomial(s),"unmapped") for s in names.get(k,set())}
        result[k]=next(iter(q)) if len(q)==1 else "unmapped"
    return result,sorted(set(t.section))

def scenarios(lab,sects):
    scopes={"all":np.ones(len(lab),bool)}
    for s in sects:
        m=lab==s
        if m.any():
            scopes["only:"+s]=m
            scopes["omit:"+s]=~m
    return scopes

def pca_rows(y,labels,scopes,deg):
    out=[]
    for scope,m in scopes.items():
        if m.sum()<2:continue
        Y=np.concatenate([t for t,k in zip(y,m) if k])
        w=np.concatenate([np.repeat(1/len(t),len(t)) for t,k in zip(y,m) if k])
        w/=w.sum();z=Y-w@Y;ev=np.linalg.eigvalsh((z*w[:,None]).T@z)[::-1]
        for j,e in enumerate(ev):
            out.append(dict(degrees=deg,scope=scope,taxa=int(m.sum()),pc=j+1,fraction=float(e/ev.sum())))
    return out

def standardized(m,p):
    v=solve(m,p,1)[:,:,0]
    sd=np.sqrt(np.maximum(np.diagonal(m[:,:p,:p],axis1=1,axis2=2),0))
    sy=np.sqrt(np.maximum(m[:,p,p],0))
    return np.divide(v*sd,sy[:,None],out=np.full_like(v,np.nan),where=sy[:,None]>0)

def add_distance(store,x,y,geo,i,j,u,v,scope):
    dx=x[i,u]-x[j,v];dy=np.linalg.norm(y[i,u]-y[j,v],axis=1)
    l=np.log1p(great_circle(geo[i,u],geo[j,v])/100)
    c=np.linalg.norm(dx,axis=1)
    for key,Z in [
        ("B",np.column_stack([c>THRESH,l,l*l])),
        ("C_geo",np.column_stack([c/np.sqrt(5),l])),
        ("C_axis",np.column_stack([abs(dx),l]))]:
        store[key][scope]+=gram(Z,dy[:,None])/DRAWS

def run(deg,d,raw):
    cells,_=geo_aggregate(d,deg,EXTRA);z,_=standardise_cells(cells,EXTRA)
    taxa=h.eligible_taxa(z);n=len(taxa)
    assert (n,len(cells))==EXPECTED[deg]
    keys=[]
    for t,(key,g) in zip(taxa,z.groupby("accepted_key",sort=True),strict=True):
        assert t["taxon"]==str(key)
        keys.append(key);t["x"]=np.column_stack([t["x"],g[["_z6","_z7"]].to_numpy()])
        t["geo"]=g[["latitude","longitude"]].to_numpy()
    label,sects=labels(raw,keys);lab=np.array([label[k] for k in keys]);sc=scenarios(lab,sects)
    sec=np.array([t["sector"] for t in taxa])
    i,j=np.triu_indices(n,1);m=sec[i]!=sec[j];i,j=i[m],j[m]
    groups={"within":(np.arange(n),np.arange(n)),"cross":(i,j)}
    mats={level:{key:np.zeros((len(a),p+1,p+1)) for key,p in (("B",3),("C_geo",2),("C_axis",6))}
          for level,(a,b) in groups.items()}
    sm={s:np.zeros((SS+1,8,8)) for s in sc};sv={s:np.ones(SS+1,bool) for s in sc}
    support={s:[] for s in sc}
    ws=np.vstack([np.ones(n,int),np.random.default_rng(20261112).multinomial(n,np.full(n,1/n),size=SS)])
    rng=np.random.default_rng(20261109)
    for rep in range(DRAWS):
        ids=[rng.choice(len(t["x"]),RAREFY,replace=False) for t in taxa]
        x,y,g=(np.stack([t[k][a] for t,a in zip(taxa,ids)]) for k in ("x","y","geo"))
        pair,stat=h.matched_pairs(x,y,sec,THRESH);assert stat["status"]=="qualified"
        for level,(a,b) in groups.items():
            u,v=UV if level=="within" else CROSS
            for q,(ii,jj) in enumerate(zip(a,b)):
                add_distance(mats[level],x,y,g,ii,jj,u,v,q)
        a,b=pair["i"],pair["j"];u,v=CROSS
        X=x[a[:,None],u]-x[b[:,None],v]
        Y=y[a[:,None],u]-y[b[:,None],v]
        Q=np.concatenate([X,Y],axis=2);Q-=Q.mean(1,keepdims=True)
        G=np.einsum("nki,nkj->nij",Q,Q)/64
        ww=ws[:,a]*ws[:,b]
        for s,mask in sc.items():
            ok=mask[a]&mask[b]
            nt=len(set(a[ok])|set(b[ok]));ng=int(ok.sum())
            support[s].append((nt,ng))
            if nt<MIN_CROSS or ng<MIN_CROSS:sv[s][:]=False
            w=ww*ok[None,:];sv[s]&=w.sum(1)>0
            sm[s]+=aggregate(G,w)/DRAWS
    rows=[];cover=[]
    for s,mask in sc.items():
        ct=z.groupby("accepted_key").size().reindex(keys).to_numpy()
        cover.append(dict(degrees=deg,scope=s,taxa=int(mask.sum()),taxon_cells=int(ct[mask].sum()),
            dominant_sectors=len(set(sec[mask])),r2_min_taxa=min(a for a,b in support[s]),
            r2_min_pairs=min(b for a,b in support[s]),r2_mean_pairs=float(np.mean([b for a,b in support[s]]))))
    for level,(a,b) in groups.items():
        for key,p,term in (("B",3,"nonanalogue"),("C_geo",2,"geographic_distance"),("C_axis",6,"precipitation_seasonality")):
            if key=="B":
                boot=BS;node=np.vstack([np.ones(n,int),np.random.default_rng(20261205).multinomial(n,np.full(n,1/n),size=BS)])
                ix=0
            else:
                boot,seed=(BOOT,SEED) if key=="C_geo" else (NBOOT,AXIS_SEED)
                node=taxon_weights(sec,boot,np.random.default_rng(seed));ix=1 if key=="C_geo" else 4
            w=node[:,a].astype(float)
            if level=="cross":w*=node[:,b]
            for s,mask in sc.items():
                keep=mask[a]&mask[b]
                nt=len(set(a[keep])|set(b[keep]));ng=int(keep.sum())
                minimum=MIN_SECTION if s.startswith("only:") else MIN_LEAVE
                ok=nt>=minimum and ng>=minimum
                if key=="B":
                    # Require within-group contrast in the indicator, not merely
                    # nominal membership. This is a sensitivity, not new evidence.
                    info=keep&(mats[level][key][:,0,0]>1e-12)
                    ni=len(set(a[info])|set(b[info]))
                    ok&=ni>=minimum
                else:ni=nt
                M=aggregate(mats[level][key],w*keep[None,:])
                vv=solve(M,p,1)[:,ix,0] if key=="B" else standardized(M,p)[:,ix]
                if not ok:vv[:]=np.nan
                if s=="all":
                    if key=="B":np.testing.assert_allclose(vv[0],BREF[deg,level],atol=1e-8,rtol=0)
                    else:
                        f="part1_distance_log_rounded.csv" if key=="C_geo" else "part1_climate_axes_context_tests_log_precision.csv"
                        r=pd.read_csv(Path("analysis/v5/results/part1_bidirectional_distance")/f)
                        r=r[(r.degrees==deg)&(r.level==("within_taxon" if level=="within" else "cross_sector_taxon_pair"))&(r.endpoint=="joint")]
                        r=r[r.effect=="geographic_distance"] if key=="C_geo" else r[(r.model=="axis")&(r.axis=="precipitation_seasonality")]
                        np.testing.assert_allclose(vv[0],r.estimate.iloc[0],atol=1e-6,rtol=0)
                rr=interval(vv,boot)
                rows.append(dict(degrees=deg,analysis=key,level=level,scope=s,term=term,taxa=nt,groups=ng,informative_taxa=ni,
                    status="estimated" if np.isfinite(rr["lo"]) else "insufficient_support",**rr))
    ref=pd.read_csv(R2REF);ref=ref[(ref.degrees==deg)&(ref["sample"]=="all_cells")&(ref.scale=="within_pair")].set_index(["axis","trait"])
    for s,mask in sc.items():
        v=solve(sm[s],5,3);v[~sv[s]]=np.nan
        if s=="all":
            for k,ax in enumerate(AXES):
                for t,tr in enumerate(TRAITS):
                    r=ref.loc[(ax,tr)]
                    np.testing.assert_allclose(v[0,k,t],r.beta,atol=1e-9,rtol=1e-8)
                    np.testing.assert_allclose(np.quantile(v[1:,k,t],[.025,.975]),[r.lo,r.hi],atol=1e-9,rtol=1e-8)
        for k,t in ((0,0),(4,1)):
            rr=interval(v[:,k,t],SS)
            rows.append(dict(degrees=deg,analysis="R2",level="cross_signed",scope=s,term=AXES[k]+"_to_"+TRAITS[t],
                taxa=min(a for a,b in support[s]),groups=min(b for a,b in support[s]),informative_taxa=np.nan,
                status="estimated" if np.isfinite(rr["lo"]) else "insufficient_support",**rr))
    return rows,cover,pca_rows([t["y"] for t in taxa],lab,sc,deg),[
        dict(degrees=deg,section=s,taxa=int((lab==s).sum()),taxon_cells=int(z.groupby("accepted_key").size().reindex(keys).to_numpy()[lab==s].sum())) for s in [*sects,"unmapped"]]

def main():
    p=argparse.ArgumentParser()
    for k in ("source","receipt","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    d,prov=load_source(a.source,a.receipt,EXTRA);assert len(d)==157822
    # The source-name field is used only in the runner. Do not export mapping
    # of confidential cohort names or accepted keys.
    raw=pd.read_csv(a.source,usecols=["accepted_key","taxon_name"],low_memory=False)
    assert len(raw)==313350
    rows=[];cov=[];pca=[];counts=[]
    for deg in (1,5):
        r,c,p,n=run(deg,d,raw);rows+=r;cov+=c;pca+=p;counts+=n
    a.out.mkdir(parents=True,exist_ok=True)
    tables={"coefficients":pd.DataFrame(rows),"support":pd.DataFrame(cov),"pca":pd.DataFrame(pca),"section_coverage":pd.DataFrame(counts)}
    # This pilot audits consistency and coverage, not a new significance search.
    # Preserve unadjusted intervals, no new corrected significance declaration.
    for name,t in tables.items():
        t.to_csv(a.out/(name+".csv"),index=False)
        print(name.upper()+"_BEGIN\n"+t.to_csv(index=False,float_format="%.9g")+name.upper()+"_END",flush=True)
    (a.out/"receipt.json").write_text(json.dumps(dict(status="section_only_regional_coverage_pilot",
        source=prov,classification="East Asian section scheme, verified explicit mapping only",
        mapping_rows=len(pd.read_csv(MAP)),unknown_not_pooled=True,
        no_community_adjustment=True,no_pgls=True,draws=24,rarefy=8,
        min_only_taxa=MIN_SECTION,min_leave_taxa=MIN_LEAVE,min_cross_taxa_per_draw=MIN_CROSS,
        inference="pointwise descriptive bootstrap intervals; no new significance family",
        original_B_C_R2_replayed=True,no_identifiers=True),indent=2)+"\n")
    print("PASS exact cohort, original B/C and signed R2 gates; section audit complete",flush=True)

if __name__=="__main__":main()
