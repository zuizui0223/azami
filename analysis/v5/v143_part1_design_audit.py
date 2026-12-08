"""Audit frozen V14.3 taxonomy and regional support; do not change the estimator.

Only aggregate diagnostics leave the authorized runner. No raw names, accepted
keys, locations, observations, per-taxon cells, or observer identifiers.
"""
from pathlib import Path
import argparse
import hashlib
import json
import re
import numpy as np
import pandas as pd
from analysis.v4 import s1_climate_trait_hypervolume as original
from analysis.v4 import s1_h3_climate_analogue_alignment as alignment
from analysis.v5.v143_part1_processed_inputs import read_processed, EXTRA
from analysis.v5.v143_part1_refined_workflow import geographic_blocks, sidecar

CONTRACT=Path("analysis/v5/v143_part1_frozen_contract.json")
MAP=Path("analysis/v5/taxonomy/section_regional_explicit_v3.csv")
COLS=list(original.AXES+EXTRA)
XIDX=[0,1,2,6,7]
YIDX=[3,4,5]
KEYS=["accepted_key","_latcell","_loncell"]

def git_blob(p):
    b=Path(p).read_bytes()
    return hashlib.sha1(f"blob {len(b)}\0".encode()+b).hexdigest()

def check_contract():
    c=json.loads(CONTRACT.read_text())
    assert (original.MIN_PHOTOS,original.MIN_CELLS,alignment.RAREFIED_CELLS,alignment.N_DRAWS)==(
        c["min_records"],c["min_cells"],c["rarefied_cells"],c["draws"])
    assert list(original.PHENOTYPE)==c["traits"]
    assert list(original.CLIMATE+EXTRA)==c["climate_axes"]
    assert git_blob(MAP)==c["section_map_blob"]
    for path,sha in c["pinned_blobs"].items():
        if git_blob(path)!=sha:
            raise ValueError("Frozen analysis implementation changed: "+path)
    return c

def binomial(name):
    name=str(name).strip()
    if "×" in name or re.search(r"\s[xX]\s",name):return None
    m=re.match(r"^(Cirsium [a-z][a-z-]+)(?:\s|$)",name)
    return m.group(1) if m else None

def taxonomy(frame):
    m=pd.read_csv(MAP)
    assert m.species.is_unique and m[["scheme","section","source_url"]].notna().all().all()
    mp=dict(zip(m.species,m.scheme+"::"+m.section))
    tax={}
    for key,g in frame.groupby("accepted_key",sort=True):
        names=set(g.accepted_name.dropna().astype(str).str.strip())-{""}
        source=set(g.taxon_name.dropna().astype(str).str.strip())-{""}
        bs={binomial(n) for n in names}
        b=next(iter(bs)) if len(bs)==1 and None not in bs else None
        tax[key]=dict(n_names=len(names),n_source_names=len(source),
                      binomial=b,section=mp.get(b,"unmapped"),
                      mapped=b in mp,records=len(g))
    return tax

def tax_counts(tax,keys,scope):
    t=[tax[k] for k in keys]
    names=[a["binomial"] for a in t if a["binomial"] is not None]
    sec=[a["section"] for a in t if a["mapped"]]
    return dict(scope=scope,taxa=len(t),records=sum(a["records"] for a in t),
        multiple_source_names=sum(a["n_source_names"]>1 for a in t),
        no_accepted_name=sum(a["n_names"]==0 for a in t),
        multiple_accepted_names=sum(a["n_names"]>1 for a in t),
        unique_binomial_resolved_keys=len(names),
        distinct_resolved_binomials=len(set(names)),
        historical_section_mapped_keys=len(sec),historical_sections=len(set(sec)),
        historical_section_unmapped_keys=len(t)-len(sec))

def cells(frame,deg):
    # Independent assembly of the original angular-cell support, with
    # explicit metadata-only observer counts. No exclusion based on observers.
    f=frame[["accepted_key","latitude","longitude","user_id",*COLS]].copy()
    f["_latcell"]=np.floor((f.latitude+90)/deg).astype(np.int64)
    f["_loncell"]=np.floor((f.longitude+180)/deg).astype(np.int64)
    u=f.user_id.astype("string").str.strip()
    f["user_id"]=u.mask(u.str.lower().isin(["","nan","none","<na>","0"]))
    g=f.groupby(KEYS,sort=True,observed=True)
    a=g[COLS+["latitude","longitude"]].median()
    a["n_photos"]=g.size()
    a["known_observers"]=g.user_id.nunique()
    a=a.reset_index()
    counts=a.groupby("accepted_key",sort=True,observed=True).n_photos.agg(["size","sum"])
    assert int(counts["sum"].sum())==len(frame)
    return a,counts

def eligible(counts):
    cell=counts["size"]>=original.MIN_CELLS
    record=counts["sum"]>=original.MIN_PHOTOS
    return dict(eligible=cell&record,records_only=~cell&record,
                cells_only=cell&~record,neither=~cell&~record)

def nominal_area(latcell,deg):
    # Legacy grid cells are not equal-area. This reports nominal full-cell
    # spherical area, not occupied habitat or land area.
    lo=np.clip(-90+deg*np.asarray(latcell,float),-90,90)
    hi=np.clip(lo+deg,-90,90)
    return 6371.0088**2*np.deg2rad(deg)*(np.sin(np.deg2rad(hi))-np.sin(np.deg2rad(lo)))

def audit_grain(frame,deg,matrix_dir,block_dir,contract):
    allc,counts=cells(frame,deg)
    gates=eligible(counts)
    q=set(counts.index[gates["eligible"]])
    a=allc.loc[allc.accepted_key.isin(q)].copy()
    expected=contract["grains"][str(deg)]
    assert (len(q),len(a),int(a.n_photos.sum()))==(expected["taxa"],expected["cells"],expected["records"])
    ref,n,_=read_processed(matrix_dir/f"grain_{deg}.npz",deg)
    # Independent equal-taxon moments: mean each taxon's equal-cell mean;
    # then mean each taxon's squared deviations about the global mean.
    parts=[g for _,g in a.groupby("accepted_key",sort=True,observed=True)]
    values=[g[COLS].to_numpy(float) for g in parts]
    mu=np.mean([x.mean(0) for x in values],axis=0)
    sd=np.sqrt(np.mean([((x-mu)**2).mean(0) for x in values],axis=0))
    assert (sd>1e-10).all()
    errors=[]
    for g,x,t in zip(parts,values,ref,strict=True):
        z=(x-mu)/sd
        assert int(np.argmax(np.bincount(alignment.geographic_sector(g.longitude.to_numpy()),minlength=3)))==t["sector"]
        np.testing.assert_allclose(z[:,XIDX],t["x"],rtol=1e-10,atol=1e-10)
        np.testing.assert_allclose(z[:,YIDX],t["y"],rtol=1e-10,atol=1e-10)
        errors.extend([float(np.max(abs(z[:,XIDX]-t["x"]))),float(np.max(abs(z[:,YIDX]-t["y"])))])
    if block_dir is not None:
        assert Path(block_dir).resolve()==Path(matrix_dir).resolve()
        blocks=sidecar(matrix_dir,deg,len(q),n)
        for g,b in zip(parts,blocks,strict=True):
            np.testing.assert_array_equal(geographic_blocks(g[["latitude","longitude"]].to_numpy()),b)
    areas=nominal_area(a._latcell,deg)
    row=dict(degrees=deg,source_taxa=len(counts),occupied_taxon_cells=len(allc),
        eligible_taxa=len(q),eligible_cells=len(a),eligible_records=int(a.n_photos.sum()),
        cells_fail_only=int(gates["records_only"].sum()),
        records_fail_only=int(gates["cells_only"].sum()),
        both_fail=int(gates["neither"].sum()),
        eligible_cells_one_record=int((a.n_photos==1).sum()),
        eligible_cells_two_or_more_known_observers=int((a.known_observers>=2).sum()),
        median_records_per_eligible_cell=float(a.n_photos.median()),
        nominal_cell_area_min_km2=float(areas.min()),
        nominal_cell_area_median_km2=float(np.median(areas)),
        nominal_cell_area_max_km2=float(areas.max()),
        independently_reconstructed_matrix_max_abs_error=max(errors),
        sector_and_private_block_alignment_verified=block_dir is not None)
    assert sum(row[k] for k in ("eligible_taxa","cells_fail_only","records_fail_only","both_fail"))==len(counts)
    return row,q,allc

def selftest():
    np.testing.assert_allclose(nominal_area([89,90],1),nominal_area([90,89],1),atol=1e-8)
    assert nominal_area([179],1)[0]<nominal_area([90],1)[0]
    assert binomial("Cirsium vulgare (Savi) Ten.")=="Cirsium vulgare"
    assert binomial("Cirsium ×vulgare") is None
    z=pd.DataFrame({"size":[8,7,8,7],"sum":[40,40,39,39]})
    e=eligible(z)
    assert [int(v.sum()) for v in e.values()]==[1,1,1,1]
    print("Frozen coverage-gate, name-resolution and angular-area tests passed.",flush=True)

def audit(frame,matrix_dir,output,joint_screen,block_dir):
    selftest()
    c=check_contract()
    matrix_dir=Path(matrix_dir)
    output=Path(output)
    if output.exists():raise ValueError("Refuse stale design audit")
    assert (len(frame),frame.accepted_key.nunique())==(157822,242)
    assert frame.obs_id.is_unique and frame.accepted_key.notna().all()
    assert frame.latitude.between(-90,90).all() and frame.longitude.between(-180,180).all()
    assert np.isfinite(frame[COLS].to_numpy()).all()
    tax=taxonomy(frame)
    taxa=[tax_counts(tax,list(tax),"all_qc_eligible")]
    rows=[];rosters={};allcells={}
    for d in (1,5):
        r,q,a=audit_grain(frame,d,matrix_dir,block_dir,c)
        rows.append(r);rosters[d]=q;allcells[d]=a
        taxa.append(tax_counts(tax,q,f"eligible_{d}deg"))
        taxa[-1]["records"]=r["eligible_records"]
    # Same angular origin and integer nesting. Verify aggregation count
    # conservation independently from the trait values.
    fine=allcells[1].copy()
    fine["_latcell"]//=5
    fine["_loncell"]//=5
    x=fine.groupby(KEYS,sort=True,observed=True).n_photos.sum()
    y=allcells[5].set_index(KEYS).n_photos.sort_index()
    pd.testing.assert_series_equal(x,y,check_dtype=False)
    assert rosters[5]<=rosters[1]
    taxa.append(tax_counts(tax,rosters[1]&rosters[5],"common_roster"))
    taxa[-1]["records"]=rows[1]["eligible_records"]
    output.mkdir(parents=True)
    pd.DataFrame(rows).to_csv(output/"regional_support_audit.csv",index=False)
    pd.DataFrame(taxa).to_csv(output/"taxonomic_coverage_audit.csv",index=False)
    pd.DataFrame([
        dict(stage="WCVP_native_pre_trait",records=c["cohort"]["native_before_screen"],taxa=306),
        dict(stage="joint_trait_screen_before_climate",records=joint_screen[0],taxa=joint_screen[1]),
        dict(stage="joint_trait_and_climate_screen",records=len(frame),taxa=len(tax)),
        *[dict(stage=f"qualified_{r['degrees']}deg",records=r["eligible_records"],taxa=r["eligible_taxa"]) for r in rows]
    ]).to_csv(output/"coverage_flow.csv",index=False)
    (output/"design_receipt.json").write_text(json.dumps(dict(
        status="FROZEN_DESIGN_AUDITED",reference=c["scientific_reference"],
        contract_sha256=hashlib.sha256(CONTRACT.read_bytes()).hexdigest(),
        pinned_blobs_verified=True,original_cohorts_verified=True,
        independent_matrix_checks=True,angular_cell_count_nesting_verified=True,
        coarse_roster_subset_of_fine=True,common_roster_taxa=len(rosters[5]),
        interpretation=c["interpretation"],
        limitations="Historical section map is a source-specific name correspondence, not a phylogeny. Nominal spherical cell area is not land area. Observer counts are diagnostics only. No new inclusion criterion, regrouping, taxon merge, model, or effect estimate. All identifiers and cell-level arrays remain private."
    ),indent=2)+"\n")
    print("Frozen V14.3 taxonomy and spatial support audited: original matrices, gates and nested count identities verified.",flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--self-test",action="store_true",required=True)
    p.parse_args()
    selftest()
    check_contract()
