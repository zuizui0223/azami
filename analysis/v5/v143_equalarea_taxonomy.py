"""Fixed design bridge: angular to equal-area cells, with authority-resolved
historical sections. V14.3 estimands retained; exploratory point diagnostics
only. No private names, coordinates, cell or taxon arrays exported."""
import argparse
import json
import hashlib
import re
from pathlib import Path
import numpy as np
import pandas as pd
from pyproj import Transformer
from analysis.v4.s1_climate_trait_hypervolume import (
    AXES, PHENOTYPE, MIN_CELLS, MIN_PHOTOS, geo_aggregate, standardise_cells
)
from analysis.v4 import s1_h3_climate_analogue_alignment as h
from analysis.v5.v143_part1_refined_workflow import endpoint_moments, AXES as CLIM, TRAITS

EXTRA=("chelsa_bio04","chelsa_bio15")
COLS=list(AXES+EXTRA)
XC=["_z0","_z1","_z2","_z6","_z7"]
YC=["_z3","_z4","_z5"]
MAP=Path("analysis/v5/taxonomy/section_regional_explicit_v3.csv")
DRAWS=24
REF=Path("analysis/v5/results/native_seasonality/v5_signed_pairs_seasonal.csv")
THRESH=h.CLIMATE_ANALOG_Z*np.sqrt(5/3)
METRICS=("joint",*TRAITS)
SCOPES=("angular_all","angular_common","equalarea_common","equalarea_all",
        "equalarea_supported_taxon","equalarea_supported_section")
TRANSFORM=Transformer.from_crs("EPSG:4326","EPSG:8857",always_xy=True)
EXPECTED={1:(63,7117,153843),5:(31,814,132998)}

def binomial(name):
    s=str(name).strip()
    if "×" in s or re.search(r"\s[xX]\s",s):return None
    m=re.match(r"^(Cirsium [a-z][a-z-]+)(?:\s|$)",s)
    return m.group(1) if m else None

def section_labels(names,keys):
    m=pd.read_csv(MAP)
    assert m.species.is_unique and m[["scheme","section","source_url"]].notna().all().all()
    mp=dict(zip(m.species,m.scheme+"::"+m.section))
    labels={}
    for key,g in names.groupby("accepted_key",sort=False):
        # No source-synonym override of a conflicting or unmapped accepted name.
        b={binomial(v) for v in g.accepted_name}
        if len(b)==1 and None not in b:
            labels[key]=mp.get(next(iter(b)),"unmapped")
        else:
            labels[key]="unmapped"
    return {k:labels.get(k,"unmapped") for k in keys}

def area_indices(lon,lat,degree):
    lon=np.asarray(lon,float);lat=np.asarray(lat,float)
    assert np.isfinite(lon).all() and np.isfinite(lat).all()
    assert (np.abs(lon)<=180).all() and (np.abs(lat)<=90).all()
    # Canonicalize antimeridian; projected squares of identical area.
    x,y=TRANSFORM.transform((lon+180)%360-180,lat)
    width=6371008.8*np.pi/180*degree
    assert np.isfinite(x).all() and np.isfinite(y).all()
    return np.floor(x/width).astype(np.int64),np.floor(y/width).astype(np.int64)

def cell_table(frame,deg,kind):
    work=frame[["accepted_key","latitude","longitude",*COLS]].copy()
    if kind=="angular":
        work["_ix"]=np.floor((work.longitude+180)/deg).astype(int)
        work["_iy"]=np.floor((work.latitude+90)/deg).astype(int)
    else:
        work["_ix"],work["_iy"]=area_indices(work.longitude,work.latitude,deg)
    # Both climate and traits aggregated on exactly the same records.
    agg=work.groupby(["accepted_key","_iy","_ix"],sort=True).agg(
        **{c:(c,"median") for c in COLS},
        latitude=("latitude","median"),longitude=("longitude","median"),
        n_photos=(PHENOTYPE[0],"size")).reset_index()
    return agg

def qualified(c):
    n=c.groupby("accepted_key",sort=True).n_photos.agg(["size","sum"])
    return set(n.index[(n["size"]>=MIN_CELLS)&(n["sum"]>=MIN_PHOTOS)])

def sector_lookup(c):
    return {key:int(np.argmax(np.bincount(h.geographic_sector(g.longitude.to_numpy()),minlength=3)))
            for key,g in c.groupby("accepted_key",sort=True)}

def scale(c,sc):
    c=c.copy()
    for i,col in enumerate(COLS):
        c["_z"+str(i)]=(c[col]-sc["global_mean"][col])/sc["global_sd"][col]
    assert np.isfinite(c[XC+YC].to_numpy()).all()
    return c

def pack(c,keys,sector):
    parts={k:g for k,g in c.groupby("accepted_key",sort=True)}
    keys=sorted(keys)
    return [{"key":k,"x":parts[k][XC].to_numpy(float),"y":parts[k][YC].to_numpy(float),
             "sector":sector[k]} for k in keys]

def metrics(delta):
    return np.concatenate([np.linalg.norm(delta,axis=-1)[...,None],np.abs(delta)],axis=-1)

def contrast(d,mask):
    # d has group,pair,metric axes. Analogues defined from joint climate distance.
    return d.mean(1)-(d*mask[...,None]).sum(1)/mask.sum(1)[:,None]

def scopes_for(keys,common,sections,geometry):
    k=np.asarray(keys)
    full=np.ones(len(k))
    shared=np.isin(k,list(common)).astype(float)
    if geometry=="angular":
        return {"angular_all":full,"angular_common":shared}
    lab=np.array([sections[x] for x in keys])
    good={s for s in set(lab) if s!="unmapped" and np.sum(lab==s)>=3}
    supp=np.isin(lab,list(good)).astype(float)
    balanced=np.array([1./np.sum(lab==s) if s in good else 0 for s in lab])
    return {"equalarea_all":full,"equalarea_common":shared,
            "equalarea_supported_taxon":supp,"equalarea_supported_section":balanced}

def trace_partition(taxa,w,sections):
    ids=np.flatnonzero(w>0)
    if len(ids)==0:return {}
    a=w[ids]/w[ids].sum()
    mu=np.array([taxa[i]["y"].mean(0) for i in ids])
    W=np.array([np.sum(np.var(taxa[i]["y"],axis=0)) for i in ids])
    center=a@mu
    within=float(a@W)
    between=float(a@np.sum((mu-center)**2,axis=1))
    total=within+between
    if total<=0:return {}
    out=dict(within_taxon=within/total,between_taxa=between/total)
    lab=np.array([sections[taxa[i]["key"]] for i in ids])
    if "unmapped" not in lab:
        sec=0.
        for s in np.unique(lab):
            m=lab==s;v=a[m];u=(v@mu[m])/v.sum()
            sec+=v.sum()*float(np.sum((u-center)**2))
        assert -1e-9<=sec<=between+1e-9
        out.update(between_taxa_within_section=(between-sec)/total,between_sections=sec/total)
    return out

def run_geometry(taxa,scopes,deg,sections):
    k=len(taxa)
    sector=np.array([t["sector"] for t in taxa])
    rng=np.random.default_rng(20261109)
    u,v=np.triu_indices(8,1)
    buf={s:dict(within=[],among=[],xx=[],xy=[],within_taxa=set(),among_taxa=set(),
                within_counts=[],among_counts=[]) for s in scopes}
    for _ in range(DRAWS):
        picks=[rng.choice(len(t["x"]),8,replace=False) for t in taxa]
        x=np.stack([t["x"][a] for t,a in zip(taxa,picks,strict=True)])
        y=np.stack([t["y"][a] for t,a in zip(taxa,picks,strict=True)])
        near=np.linalg.norm(x[:,u]-x[:,v],axis=-1)<=THRESH
        ok=(near.sum(1)>=2)&(near.sum(1)<len(u))
        iw=np.flatnonzero(ok)
        wt=contrast(metrics(y[iw][:,u]-y[iw][:,v]),near[iw]) if len(iw) else np.empty((0,4))
        p,meta=h.matched_pairs(x,y,sector,THRESH)
        ex,ey=endpoint_moments(x,y,np.ones((1,k,8)))
        for s,w in scopes.items():
            r=buf[s]
            # Within is evaluated on its own valid draw for the diagnostic.
            # Original full cohort must have all 24 among-draws qualified too.
            eligible=w[iw]>0
            if eligible.any():
                ids=iw[eligible]
                r["within"].append(np.average(wt[eligible],axis=0,weights=w[ids]))
                r["within_taxa"].update(ids.tolist())
                r["within_counts"].append(len(ids))
            if p is None:continue
            mask=(w[p["i"]]>0)&(w[p["j"]]>0)
            i,j=p["i"][mask],p["j"][mask]
            types={tuple(sorted((sector[a],sector[b]))) for a,b in zip(i,j,strict=True)}
            if len(i)<h.MIN_ELIGIBLE_TAXON_PAIRS or len(types)<h.MIN_SECTOR_PAIR_TYPES:
                continue
            pair_w=w[i]*w[j];pair_w/=pair_w.sum()
            d=metrics(y[i,:,None,:]-y[j,None,:,:]).reshape(len(i),64,4)
            r["among"].append(pair_w@contrast(d,p["mask"][mask].reshape(len(i),64)))
            r["among_taxa"].update(np.unique(np.r_[i,j]).tolist())
            r["among_counts"].append(len(i))
            r["xx"].append(np.einsum("g,gij->ij",pair_w,ex[0,i]+ex[0,j]))
            r["xy"].append(np.einsum("g,gij->ij",pair_w,ey[0,i]+ey[0,j]))
    out=[];support=[];partition=[]
    for s,w in scopes.items():
        r=buf[s]
        ids=np.flatnonzero(w>0)
        for label in ("within","among"):
            vals=r[label];ok=len(vals)>=12
            z=np.mean(vals,axis=0) if ok else np.full(4,np.nan)
            for e,b in zip(METRICS,z,strict=True):
                out.append(dict(degrees=deg,scope=s,module="R1_observed_all_minus_analogue",
                    comparison=label,axis="",trait=e,estimate=b,draws=len(vals),
                    status="estimated" if ok else "insufficient"))
        valid=False;beta=np.full((5,3),np.nan)
        if len(r["xx"])>=12:
            xx=np.mean(r["xx"],axis=0);xy=np.mean(r["xy"],axis=0)
            if np.linalg.matrix_rank(xx)==5 and np.linalg.cond(xx)<1e10:
                beta=np.linalg.solve(xx,xy);valid=True
        for a,axis in enumerate(CLIM):
            for t,trait in enumerate(TRAITS):
                out.append(dict(degrees=deg,scope=s,module="R2_signed_within_pair",
                    comparison="cross_sector",axis=axis,trait=trait,estimate=beta[a,t],
                    draws=len(r["xx"]),status="estimated" if valid else "insufficient"))
        mapped=[sections[taxa[i]["key"]] for i in ids if sections[taxa[i]["key"]]!="unmapped"]
        support.append(dict(degrees=deg,scope=s,taxa=len(ids),
            cells=sum(len(taxa[i]["x"]) for i in ids),mapped_taxa=len(mapped),
            sections=len(set(mapped)),within_draws=len(r["within"]),among_draws=len(r["among"]),
            informative_within_taxa=len(r["within_taxa"]),informative_among_taxa=len(r["among_taxa"]),
            mean_within_groups=float(np.mean(r["within_counts"])) if r["within_counts"] else np.nan,
            mean_among_groups=float(np.mean(r["among_counts"])) if r["among_counts"] else np.nan,
            R2_estimable=valid))
        for term,b in trace_partition(taxa,w,sections).items():
            partition.append(dict(degrees=deg,scope=s,component=term,share=b))
    return out,support,partition

def coverage(c,qs,sections,deg,kind):
    n=c.groupby("accepted_key").n_photos.agg(["size","sum"])
    records=int(n["sum"].sum())
    return dict(degrees=deg,geometry=kind,source_taxa=len(n),source_records=records,
        occupied_taxon_cells=len(c),eligible_taxa=len(qs),
        eligible_records=int(n.loc[n.index.isin(qs),"sum"].sum()),
        eligible_cells=int(n.loc[n.index.isin(qs),"size"].sum()),
        mapped_source_taxa=sum(sections[k]!="unmapped" for k in n.index),
        mapped_eligible_taxa=sum(sections[k]!="unmapped" for k in qs),
        one_cell=int((n["size"]==1).sum()),two_to_seven_cells=int(n["size"].between(2,7).sum()),
        eight_or_more_cells=int((n["size"]>=8).sum()),
        enough_records_not_cells=int(((n["sum"]>=40)&(n["size"]<8)).sum()))

def selftest():
    # Deterministic global projected area and canonical dateline.
    a,b=area_indices([0,180,-180,45],[0,20,20,80],1)
    assert a[1]==a[2] and b[1]==b[2]
    assert np.isfinite(a).all()
    assert binomial("Cirsium vulgare (Savi) Ten.")=="Cirsium vulgare"
    assert binomial("Cirsium x vulgare") is None
    assert binomial("Cirsium ×vulgare") is None
    d=np.array([[[0.,1.],[1.,3.],[2.,5.]]])
    np.testing.assert_allclose(contrast(d,np.array([[True,False,False]])),[[1.,2.]])
    assert set(scopes_for([1,2,3,4],{1,2},{1:"a",2:"a",3:"a",4:"unmapped"},"equalarea"))=={
        "equalarea_all","equalarea_common","equalarea_supported_taxon","equalarea_supported_section"}
    # A section with three members carries the same total weight as another.
    w=scopes_for([1,2,3,4,5,6,7],set(),{i:("a" if i<=3 else "b") for i in range(1,8)},"equalarea")["equalarea_supported_section"]
    np.testing.assert_allclose([w[:3].sum(),w[3:].sum()],[1,1])
    print("Equal-area indexing, taxon-name guard and balanced weighting checks passed.",flush=True)

def evaluate(frame,names,output):
    selftest()
    assert (len(frame),frame.accepted_key.nunique())==(157822,242)
    output=Path(output)
    if output.exists():raise ValueError("Refuse stale output")
    sections=section_labels(names,frame.accepted_key.unique())
    rows=[];support=[];partition=[];cover=[]
    ref=pd.read_csv(REF)
    oldwithin=pd.read_csv(REF.parent/"v5_within_analogue_seasonal.csv")
    for deg in (1,5):
        aa=cell_table(frame,deg,"angular")
        ea=cell_table(frame,deg,"equalarea")
        assert aa.n_photos.sum()==ea.n_photos.sum()==len(frame)
        qa,qe=qualified(aa),qualified(ea)
        old,_=geo_aggregate(frame,deg,EXTRA)
        assert (len(qa),len(old),int(old.n_photos.sum()))==EXPECTED[deg]
        assert qa==set(old.accepted_key)
        # Same old scale for every branch within a grain; no favorable rescaling.
        az,sc=standardise_cells(old,EXTRA)
        sectors=sector_lookup(aa)
        common=qa&qe
        for c,q,geo in ((aa,qa,"angular"),(ea,qe,"equalarea")):
            info=coverage(c,q,sections,deg,geo)
            info.update(common_taxa=len(common),lost_vs_angular=len(qa-qe),
                        added_vs_angular=len(qe-qa),cell_side_km=111.1950802335329*deg if geo=="equalarea" else np.nan)
            cover.append(info)
            z=az if geo=="angular" else scale(c.loc[c.accepted_key.isin(q)],sc)
            taxa=pack(z,q,sectors)
            scopes=scopes_for([t["key"] for t in taxa],common,sections,geo)
            a,b,d=run_geometry(taxa,scopes,deg,sections)
            rows.extend(a);support.extend(b);partition.extend(d)
            if geo=="angular":
                actual=pd.DataFrame(a)
                actual=actual[(actual.scope=="angular_all")&(actual.module=="R2_signed_within_pair")]
                target=ref[(ref.degrees==deg)&(ref["sample"]=="all_cells")&(ref.scale=="within_pair")]
                g=actual.merge(target,on=["axis","trait"],validate="one_to_one")
                assert len(g)==15 and (actual.draws==24).all()
                np.testing.assert_allclose(g.estimate,g.beta,atol=1e-10,rtol=1e-8)
                wt=[x for x in a if x["scope"]=="angular_all" and x["module"]=="R1_observed_all_minus_analogue" and x["comparison"]=="within" and x["trait"]=="joint"]
                assert len(wt)==1 and wt[0]["draws"]==24
                np.testing.assert_allclose(wt[0]["estimate"],oldwithin.loc[oldwithin.degrees==deg,"observed"].iloc[0],atol=1e-10,rtol=1e-8)
        print(f"Grain {deg}: angular reference replay passed. Equal-area design evaluated.",flush=True)
    assert len(rows)==2*len(SCOPES)*23 and len(support)==2*len(SCOPES) and len(cover)==4
    output.mkdir(parents=True)
    pd.DataFrame(rows).to_csv(output/"design_estimates.csv",index=False)
    pd.DataFrame(support).to_csv(output/"design_support.csv",index=False)
    pd.DataFrame(partition).to_csv(output/"taxonomic_trace.csv",index=False)
    pd.DataFrame(cover).to_csv(output/"coverage.csv",index=False)
    (output/"receipt.json").write_text(json.dumps(dict(
        status="DESIGN_BRIDGE_VERIFIED",original_R2_point_rows_replayed=30,
        original_R1_within_observed_rows_replayed=2,
        source_records=157822,source_taxa=242,projection="EPSG:8857",
        section_map_sha256=hashlib.sha256(MAP.read_bytes()).hexdigest(),
        scope="Point diagnostic only, no new primary inference, no outcome-driven choice. Same scales, climate/trait definitions, original angular standardization per grain, original angular dominant longitude sectors and legacy pair gates. Equal-area occupied squares are equal regional weight, not whole range coverage. Section names are historical/source-specific, not phylogenetic. All 242 taxa retained in inventory; regional support gate unchanged. No private identifiers or coordinates exported."
    ),indent=2)+"\n")
    print("Design bridge complete: all 276 endpoint rows, 12 support rows and four coverage rows.",flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--self-test",action="store_true",required=True)
    p.parse_args()
    selftest()
