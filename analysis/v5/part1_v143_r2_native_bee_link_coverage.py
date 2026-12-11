"""Archived native bee-link coverage and fixed V14.3 design support; no new trait fit."""
import argparse
import hashlib
import json
import re
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
import requests

from analysis.v5 import part1_v143_r2_six_predictor as X

C, h = X.C, X.h
URL="https://zenodo.org/records/18303036/files/GloBI_Curated.csv?download=1"
MD5="a8e280aad62f2f6d99ff00f84ef30cd1"
BYTES=611932610
ROWS=981982
FIELDS=("id","bee_species","bee_genus","bee_tribe","bee_family","interactionTypeName",
        "plant_species","plant_genus","plant_family","x","y","coordinated",
        "plant_level","database","sourceCitation","referenceCitation","referenceDoi",
        "referenceUrl","sourceArchiveURI","sourceDOI","sourceCatalogNumber",
        "sourceInstitutionCode","sourceCollectionCode","taxonomy_status","bee_endemic","plant_endemic")
USE=("bee_species","bee_genus","interactionTypeName","plant_species","plant_genus",
     "plant_level","x","y","referenceCitation","sourceCitation","referenceDoi")
SCOPES=("all_associations","visit_or_pollinates","pollinates_only")
MASKS=("all_cells","any_bee_visit_cell","any_cirsium_visit_cell","focal_visit_cell",
       "focal_visit_2refs_cell","focal_pollinates_cell","focal_pollinates_2refs_cell")

def digest(path,algorithm):
    d=hashlib.new(algorithm)
    with Path(path).open("rb") as f:
        for b in iter(lambda:f.read(1024*1024),b""):d.update(b)
    return d.hexdigest()

def known(v):
    s=v.astype(str).str.strip()
    return s.ne("")&~s.str.lower().isin(("nan","none","null","na","unknown"))

def binomial(name):
    s=str(name).strip()
    if "×" in s or re.search(r"\s[xX]\s",s):return None
    m=re.match(r"^(Cirsium [a-z][a-z-]+)(?:\s|$)",s)
    return m.group(1) if m else None

def taxon_map(raw,keys):
    groups=raw.groupby("accepted_key",sort=False).taxon_name.agg(lambda s:tuple(s.drop_duplicates()))
    candidate={};reason={}
    for key in keys:
        b=binomial(key)
        if b is not None:
            candidate[key]=b;reason[key]="accepted_name"
            continue
        ns=groups.get(key,())
        bs={binomial(s) for s in ns}
        if len(bs)==1 and None not in bs:
            candidate[key]=next(iter(bs));reason[key]="unambiguous_source_name"
        else:reason[key]="unresolved_source_names"
    count=Counter(candidate.values())
    for key,b in list(candidate.items()):
        if count[b]>1:
            reason[key]="multiple_keys_same_binomial";del candidate[key]
    assert len(set(candidate.values()))==len(candidate)
    return candidate,reason

def masks(d):
    t=d.interactionTypeName.str.lower().str.replace(r"[^a-z]","",regex=True)
    return {"all_associations":np.ones(len(d),bool),
            "visit_or_pollinates":t.isin(("visitsflowersof","pollinates")).to_numpy(),
            "pollinates_only":t.eq("pollinates").to_numpy()}

def cell_ids(lat,lon,deg):
    a=np.floor((np.asarray(lat,float)+90)/deg).astype(np.int64)
    b=np.floor((np.asarray(lon,float)+180)/deg).astype(np.int64)
    return a,b

def read_public(path):
    assert Path(path).stat().st_size==BYTES
    assert digest(path,"md5")==MD5
    columns=pd.read_csv(path,nrows=0,encoding="latin-1").columns.tolist()
    assert tuple(columns)==FIELDS,columns
    assert not any(re.search(r"date|month|year|time",x,re.I) for x in columns)
    allrows=0;parts=[]
    context={deg:{"any":set(),"cirsium":set()} for deg in (1,5)}
    for q in pd.read_csv(path,usecols=list(USE),dtype=str,encoding="latin-1",
                         keep_default_na=False,chunksize=100000,on_bad_lines="error"):
        allrows+=len(q)
        cir=q.plant_genus.eq("Cirsium")|q.plant_species.str.startswith("Cirsium ")
        q["latitude"]=pd.to_numeric(q.y,errors="coerce")
        q["longitude"]=pd.to_numeric(q.x,errors="coerce")
        q["valid_coordinates"]=q.latitude.between(-90,90)&q.longitude.between(-180,180)
        visit=masks(q)["visit_or_pollinates"]&q.valid_coordinates.to_numpy()
        for deg in (1,5):
            for lab,m in (("any",visit),("cirsium",visit&cir.to_numpy())):
                a,b=cell_ids(q.loc[m,"latitude"],q.loc[m,"longitude"],deg)
                context[deg][lab].update(zip(a.tolist(),b.tolist()))
        parts.append(q.loc[cir].copy())
    assert allrows==ROWS
    d=pd.concat(parts,ignore_index=True)
    receipt=dict(url=URL,md5=MD5,sha256=digest(path,"sha256"),bytes=BYTES,rows=allrows,
                 columns=columns,event_date_available=False,cirsium_rows=len(d),
                 encoding="latin-1 reversible byte mapping",status="HASH_SCHEMA_COUNT_VERIFIED")
    return d,context,receipt

def known_count(v):
    return int(v.loc[known(v)].nunique())

def public_inventory(d):
    rows=[]
    for scope,m in masks(d).items():
        q=d.loc[m]
        for label,r in (("all_cirsium",q),("species_level",q[q.plant_level.eq("species_level")]),
                        ("genus_or_other_level",q[~q.plant_level.eq("species_level")])):
            rows.append(dict(scope=scope,plant_scope=label,records=len(r),
                valid_coordinates=int(r.valid_coordinates.sum()),
                plant_names=known_count(r.plant_species),bee_names=known_count(r.bee_species),
                bee_genera=known_count(r.bee_genus),reference_strings=known_count(r.referenceCitation),
                source_strings=known_count(r.sourceCitation)))
    return rows

def cell_links(q,deg):
    p=q.loc[q.valid_coordinates].copy()
    p["_latcell"],p["_loncell"]=cell_ids(p.latitude,p.longitude,deg)
    key=["plant_species","_latcell","_loncell"]
    return p.groupby(key,sort=True).agg(
        link_records=("plant_species","size"),bee_names=("bee_species",known_count),
        bee_genera=("bee_genus",known_count),reference_strings=("referenceCitation",known_count),
        source_strings=("sourceCitation",known_count))

def link_columns(c,d,ctx,mp,deg):
    c=c.copy()
    c["plant_species"]=c.accepted_key.map(mp)
    key=pd.MultiIndex.from_arrays([c.plant_species,c._latcell,c._loncell],
                                   names=["plant_species","_latcell","_loncell"])
    coords=list(zip(c._latcell.tolist(),c._loncell.tolist()))
    c["all_cells"]=True
    c["any_bee_visit_cell"]=[a in ctx["any"] for a in coords]
    c["any_cirsium_visit_cell"]=[a in ctx["cirsium"] for a in coords]
    mm=masks(d)
    for name,scope in (("focal_visit","visit_or_pollinates"),("focal_pollinates","pollinates_only")):
        s=cell_links(d.loc[mm[scope]&d.plant_level.eq("species_level").to_numpy()],deg)
        s=s.reindex(key).fillna(0)
        for col in s.columns:c[name+"_"+col]=s[col].to_numpy(dtype=np.int64)
        c[name+"_cell"]=c[name+"_link_records"]>0
        c[name+"_2refs_cell"]=c[name+"_cell"]&(c[name+"_reference_strings"]>=2)
    assert (c.focal_pollinates_cell<=c.focal_visit_cell).all()
    assert (c.focal_visit_cell<=c.any_cirsium_visit_cell).all()
    assert (c.any_cirsium_visit_cell<=c.any_bee_visit_cell).all()
    return c

def roster_audit(c,d,mp,reason,deg,photos_by_key):
    keys=list(photos_by_key.index) if c is None else c.accepted_key.unique().tolist()
    rows=[]
    for scope,m in masks(d).items():
        q=d.loc[m&d.plant_level.eq("species_level").to_numpy()]
        names=set(q.plant_species)
        coord_names=set(q.loc[q.valid_coordinates,"plant_species"])
        covered=[k for k in keys if mp.get(k) in names]
        coordinate_covered=[k for k in keys if mp.get(k) in coord_names]
        nmap=sum(k in mp for k in keys)
        rows.append(dict(grain=deg,scope=scope,taxa=len(keys),mapped_taxa=nmap,
                         accepted_name_taxa=sum(reason[k]=="accepted_name" for k in keys),
                         source_name_taxa=sum(reason[k]=="unambiguous_source_name" for k in keys),
                         unresolved_taxa=sum(reason[k]=="unresolved_source_names" for k in keys),
                         ambiguous_keys=sum(reason[k]=="multiple_keys_same_binomial" for k in keys),
                         taxa_with_public_links=len(covered),
                         taxa_with_georeferenced_public_links=len(coordinate_covered),
                         photos=int(photos_by_key.loc[keys].sum()),
                         photos_in_taxa_with_public_links=int(photos_by_key.reindex(covered).sum())))
    return rows

def coverage_rows(c,deg):
    out=[]
    for name in MASKS:
        q=c.loc[c[name]]
        v=q.groupby("accepted_key").size()
        row=dict(degrees=deg,scope=name,total_cells=len(c),total_taxa=c.accepted_key.nunique(),
                 total_photos=int(c.n_photos.sum()),covered_cells=len(q),
                 covered_taxa=len(v),taxa_with_2plus_covered_cells=int((v>=2).sum()),
                 covered_photos=int(q.n_photos.sum()))
        for lab in ("focal_visit","focal_pollinates"):
            qq=q.loc[q[lab+"_cell"]]
            row[lab+"_records_sum"]=int(qq[lab+"_link_records"].sum())
            for field in ("bee_names","bee_genera","reference_strings","source_strings"):
                x=qq[lab+"_"+field].to_numpy(float)
                row[lab+"_"+field+"_cell_median"]=float(np.median(x)) if len(x) else None
                row[lab+"_"+field+"_cell_max"]=float(x.max()) if len(x) else None
        out.append(row)
    return out

def gram_covered(x,keep,degree,count):
    # Original endpoint weight, original eight-cell denominator; retained
    # mass is not inflated by conditioning on cells with positive records.
    A=np.zeros((x.shape[-1],x.shape[-1]))
    for z,m,p in zip(x,keep,degree,strict=True):
        if p==0 or m.sum()<2:continue
        q=z[m];q=q-q.mean(0)
        A+=(p/(x.shape[1]*count))*(q.T@q)
    return (A+A.T)/2

def residual_info(A):
    j=4;other=[i for i in range(len(A)) if i!=j]
    Q=A[np.ix_(other,other)];v=A[other,j]
    return float(max(0.,A[j,j]-v@np.linalg.pinv(Q,hermitian=True,rcond=1e-12)@v))

def design_support(taxa,c,deg):
    # Align c's row order with original eligible_taxa groups.
    covmask=[]
    for t,(key,g) in zip(taxa,c.groupby("accepted_key",sort=True),strict=True):
        assert str(key)==t["taxon"] and len(g)==len(t["x"])
        covmask.append(g[list(MASKS)].to_numpy(bool))
    sector=np.array([t["sector"] for t in taxa])
    rng=np.random.default_rng(20261109)
    G={name:np.zeros((6,6)) for name in MASKS}
    rows=[]
    for draw in range(24):
        ix=[rng.choice(len(t["x"]),8,replace=False) for t in taxa]
        x0=np.stack([t["x"][p] for t,p in zip(taxa,ix,strict=True)])
        x=np.concatenate((x0,(x0[:,:,0]*x0[:,:,4])[...,None]),axis=2)
        y=np.stack([t["y"][p] for t,p in zip(taxa,ix,strict=True)])
        keep=np.stack([m[p] for m,p in zip(covmask,ix,strict=True)])
        pairs,support=h.matched_pairs(x0,y,sector,C.THRESH)
        assert support["status"]=="qualified"
        i,j=pairs["i"],pairs["j"];n=len(i)
        degree=np.bincount(np.r_[i,j],minlength=len(taxa))
        for col,name in enumerate(MASKS):
            m=keep[:,:,col];ncell=m.sum(1);enough=ncell>=2
            A=gram_covered(x,m,degree,n)
            G[name]+=A/24
            rows.append(dict(degrees=deg,draw=draw,scope=name,
                pairs_original=n,pairs_both_endpoints_2plus=int((enough[i]&enough[j]).sum()),
                represented_taxa=int((degree>0).sum()),
                represented_taxa_2plus=int(((degree>0)&enough).sum()),
                retained_endpoint_mass=float(degree@ncell/(8*degree.sum())),
                trace=float(np.trace(A))))
    base=G["all_cells"];bi=residual_info(base)
    assert bi>0 and np.linalg.matrix_rank(base)==6
    f=pd.DataFrame(rows)
    summary=[]
    for name,A in G.items():
        assert np.linalg.eigvalsh(base-A).min()>-1e-9
        q=f[f.scope==name]
        rank=int(np.linalg.matrix_rank(A,tol=np.linalg.norm(base,2)*1e-10))
        summary.append(dict(degrees=deg,scope=name,draws=len(q),rank=rank,
            condition=float(np.linalg.cond(A)) if rank==6 else None,
            trace_retained=float(np.trace(A)/np.trace(base)),
            BIO15_residual_information_retained=residual_info(A)/bi,
            mean_retained_endpoint_mass=float(q.retained_endpoint_mass.mean()),
            mean_represented_taxa_2plus=float(q.represented_taxa_2plus.mean()),
            min_represented_taxa_2plus=int(q.represented_taxa_2plus.min()),
            mean_pairs_both_2plus=float(q.pairs_both_endpoints_2plus.mean()),
            total_pairs_both_2plus=int(q.pairs_both_endpoints_2plus.sum()),
            total_original_pairs=int(q.pairs_original.sum())))
    return summary,rows

def selftest():
    X.selftest()
    a=pd.DataFrame(dict(accepted_key=["a","a","b","c","d","Cirsium arvense","e"],
        taxon_name=["Cirsium foo","Cirsium foo subsp. bar","Cirsium foo","Cirsium bar","Cirsium × test","Cirsium arvense","Cirsium baz"]))
    mp,reason=taxon_map(a,list(a.accepted_key.unique()))
    assert mp=={"c":"Cirsium bar","Cirsium arvense":"Cirsium arvense","e":"Cirsium baz"}
    assert reason["a"]==reason["b"]=="multiple_keys_same_binomial" and reason["d"]=="unresolved_source_names"
    rng=np.random.default_rng(44);z=rng.normal(size=(4,8,6))
    k=rng.random((4,8))>.4
    deg=np.array([1,2,2,1])
    g=gram_covered(z,k,deg,3)
    want=np.zeros((6,6))
    for x,m,p in zip(z,k,deg,strict=True):
        y=x[m]
        if len(y)<2:continue
        delta=(y[:,None,:]-y[None,:,:]).reshape(-1,6)
        want+=(p*len(y)/(8*3))*(delta.T@delta/(2*len(y)**2))
    np.testing.assert_allclose(g,want,atol=1e-12)
    assert np.linalg.eigvalsh(gram_covered(z,np.ones_like(k),deg,3)-g).min()>-1e-10
    print("PASS unambiguous taxon matching and retained-information identity",flush=True)

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--self-test",action="store_true")
    ap.add_argument("--public-only",action="store_true")
    for k in ("public","source","receipt","prior","out"):
        ap.add_argument("--"+k,type=Path)
    a=ap.parse_args();selftest()
    if a.self_test:return
    assert a.public is not None and a.out is not None
    d,context,public=read_public(a.public)
    inventory=public_inventory(d)
    if a.public_only:
        a.out.mkdir(parents=True,exist_ok=False)
        pd.DataFrame(inventory).to_csv(a.out/"public_inventory.csv",index=False)
        (a.out/"public_receipt.json").write_text(json.dumps(public,indent=2)+"\n")
        print(pd.DataFrame(inventory).to_csv(index=False),flush=True)
        return
    assert all(getattr(a,k) is not None for k in ("source","receipt","prior"))
    from analysis.v5.part1_v143_r2_water_deficit import load_prior
    prior,_=load_prior(a.prior)
    photo,prov=C.load_source(a.source,a.receipt,C.EXTRA)
    assert (len(photo),photo.accepted_key.nunique())==(157822,242)
    raw=pd.read_csv(a.source,usecols=["accepted_key","taxon_name"],low_memory=False)
    assert len(raw)==313350
    keys=photo.accepted_key.unique().tolist()
    mp,reason=taxon_map(raw,keys)
    rosters=roster_audit(None,d,mp,reason,"joint",photo.groupby("accepted_key").size())
    cov=[];info=[];draws=[]
    for deg in (1,5):
        c,_=C.geo_aggregate(photo,deg,C.EXTRA)
        z,_=C.standardise_cells(c,C.EXTRA)
        taxa=h.eligible_taxa(z)
        for t,(key,g) in zip(taxa,z.groupby("accepted_key",sort=True),strict=True):
            assert str(key)==t["taxon"]
            t["x"]=np.column_stack((t["x"],g[["_z6","_z7"]].to_numpy()))
            t["geo"]=g[["latitude","longitude"]].to_numpy()
        assert (len(taxa),len(c),int(c.n_photos.sum()))==C.EXPECTED[deg]
        b,_,_=X.projection6(taxa,True)
        for j,axis in enumerate(X.AXES):
            for k,trait in enumerate(X.TRAITS):
                ref=prior.loc[(deg,trait,axis)]
                np.testing.assert_allclose(b[j,k],float(ref.beta),atol=1e-8,rtol=1e-7)
        c=link_columns(c,d,context[deg],mp,deg)
        rosters+=roster_audit(c,d,mp,reason,str(deg),c.groupby("accepted_key").n_photos.sum())
        cov+=coverage_rows(c,deg)
        x,y=design_support(taxa,c,deg);info+=x;draws+=y
    assert len(rosters)==9 and len(cov)==14 and len(info)==14 and len(draws)==336
    a.out.mkdir(parents=True,exist_ok=False)
    for name,tab in (("public_inventory",inventory),("taxon_coverage",rosters),
                     ("cell_coverage",cov),("design_support",info),("draw_support",draws)):
        pd.DataFrame(tab).to_csv(a.out/(name+".csv"),index=False)
    (a.out/"public_receipt.json").write_text(json.dumps(public,indent=2)+"\n")
    (a.out/"receipt.json").write_text(json.dumps(dict(status="V143_R2_NATIVE_BEE_LINK_COVERAGE_COMPLETE",
        source=prov,original_coefficients_replayed=36,source_md5=MD5,
        limitations="Archived bee association coverage only, not complete pollinator assemblage, effort, abundance, date or pollination effectiveness. Same-cell records are not visits to photographed heads. No phenotype-pollinator regression or new trait fit. No private identifiers or cell coordinates exported."),indent=2)+"\n")
    print(pd.DataFrame(rosters).to_csv(index=False),flush=True)
    print(pd.DataFrame(cov).to_csv(index=False),flush=True)
    print(pd.DataFrame(info).to_csv(index=False),flush=True)

if __name__=="__main__":main()
