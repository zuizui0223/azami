"""Select one equal-area analysis support using observer/location metadata only.
Preserve the previous regional R1/R2 definitions, conditional on new support.
Operational sampling design, NOT an estimate of the ecological autocorrelation
range. No outcome-driven scale search and no new primary significance test.
"""
from pathlib import Path
import argparse
import json
import hashlib
import numpy as np
import pandas as pd
from analysis.v5 import v143_equalarea_taxonomy as old
from analysis.v4.s1_climate_trait_hypervolume import MIN_CELLS, MIN_PHOTOS, standardise_cells

SIDES=tuple(2**i for i in range(13))  # 1..4096 km, nested, fixed origin
MIN_OBSERVERS=2
KEYS=["accepted_key","_iy","_ix"]

def project(meta):
    assert meta.latitude.between(-90,90).all() and meta.longitude.between(-180,180).all()
    x,y=old.TRANSFORM.transform((meta.longitude.to_numpy()+180)%360-180,meta.latitude.to_numpy())
    assert np.isfinite(x).all() and np.isfinite(y).all()
    return x,y

def ids(x,y,side):
    return np.floor(x/(1000*side)).astype(np.int64),np.floor(y/(1000*side)).astype(np.int64)

def metadata(frame):
    # Deliberately exclude every climate/trait value before choosing scale.
    m=frame[["accepted_key","latitude","longitude","user_id"]].copy()
    u=m.user_id.astype("string").str.strip()
    m["user_id"]=u.mask(u.str.lower().isin(["","nan","none","<na>","0"]))
    return m

def cell_support(meta,x,y,side):
    m=meta[["accepted_key","user_id"]].copy()
    m["_ix"],m["_iy"]=ids(x,y,side)
    return m.groupby(KEYS,sort=True,observed=True).agg(
        records=("user_id","size"),observers=("user_id","nunique")).reset_index()

def eligible_cells(c):
    rep=c.loc[c.observers>=MIN_OBSERVERS]
    counts=rep.groupby("accepted_key",observed=True).records.agg(["size","sum"])
    q=set(counts.index[(counts["size"]>=MIN_CELLS)&(counts["sum"]>=MIN_PHOTOS)])
    return q,rep

def support_summary(c,side):
    q,rep=eligible_cells(c)
    selected=rep.loc[rep.accepted_key.isin(q)]
    allc=c.groupby("accepted_key",observed=True).records.agg(["size","sum"])
    allq=set(allc.index[(allc["size"]>=MIN_CELLS)&(allc["sum"]>=MIN_PHOTOS)])
    return dict(cell_side_km=side,occupied_cells=len(c),
        replicated_cells=len(rep),qualified_replicated_taxa=len(q),
        qualified_replicated_cells=len(selected),
        qualified_replicated_records=int(selected.records.sum()),
        qualified_all_occupied_taxa=len(allq),total_taxa=int(c.accepted_key.nunique()),
        total_records=int(c.records.sum()))

def choose(rows):
    # Lexicographic rule fixed before accessing any phenotype estimates:
    # maximize replicated taxon coverage, then retain finest resolution.
    ranked=sorted(rows,key=lambda r:(-r["qualified_replicated_taxa"],r["cell_side_km"]))
    if not ranked or ranked[0]["qualified_replicated_taxa"]==0:
        return None
    return int(ranked[0]["cell_side_km"])

def calibrated(meta,x,y):
    rows=[]
    for side in SIDES:
        rows.append(support_summary(cell_support(meta,x,y,side),side))
    return choose(rows),rows

def cells(frame,c,x,y,side):
    w=frame[["accepted_key","latitude","longitude",*old.COLS]].copy()
    w["_ix"],w["_iy"]=ids(x,y,side)
    a=w.groupby(KEYS,sort=True,observed=True).agg(
        **{col:(col,"median") for col in old.COLS},
        latitude=("latitude","median"),longitude=("longitude","median"),
        n_photos=("latitude","size")).reset_index()
    a=a.merge(c,on=KEYS,how="outer",validate="one_to_one",indicator=True)
    assert a["_merge"].eq("both").all()
    assert (a.n_photos==a.records).all()
    return a.drop(columns="_merge")

def evaluate(frame,names,output):
    selftest()
    assert (len(frame),frame.accepted_key.nunique())==(157822,242)
    output=Path(output)
    if output.exists():raise ValueError("Refuse stale outputs")
    meta=metadata(frame)
    x,y=project(meta)
    side,rows=calibrated(meta,x,y)
    for row in rows:
        row["selected"]=row["cell_side_km"]==side
    output.mkdir(parents=True)
    pd.DataFrame(rows).to_csv(output/"scale_calibration.csv",index=False)
    receipt=dict(status="CALIBRATION_NO_SUPPORT" if side is None else "SINGLE_SCALE_CALIBRATED",
        source_records=len(meta),source_taxa=int(meta.accepted_key.nunique()),
        known_observer_records=int(meta.user_id.notna().sum()),
        candidate_sides_km=list(SIDES),selected_side_km=side,
        calibration="Maximize number of taxa with >=8 occupied cells each containing >=2 distinct known observer IDs and >=40 total records across those cells; ties select finest. Coordinates and observer IDs only. Distinct IDs are not proven independent biological replicates.",
        support="Fixed EPSG:8857 nested squares, origin zero. The primary design uses only replicated cells. All occupied cells on identical taxon roster are a diagnostic. Equal cell weight within taxon, equal taxon and group/draw weights. Single selected scale only; retain the historical 1/5-degree results unchanged.",
        inference="Point diagnostic, not a calibrated spatial test or ecological correlation length. No new P values, no significance selection. Remaining arbitrary inherited >=8 cells/>=40 records and new >=2 observer criterion are design choices. Coarse/narrow-range and unreplicated taxa remain in coverage, not necessarily R1/R2. No private identifiers, coordinates or cell-level rows exported.")
    if side is None:
        (output/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
        print("No replicated taxon cohort meets the fixed design. Stop without trying other criteria.",flush=True)
        return
    # Freeze calibration independently before using any trait or climate value.
    (output/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print(f"Metadata-only selection: {side} km, {max(r['qualified_replicated_taxa'] for r in rows)} qualified taxa.",flush=True)
    # PR187 metadata-only selection was independently verified. This branch
    # must reproduce that support, not optimize the spatial scale again.
    if side != 8:
        raise ValueError("Frozen 8 km support changed")
    c=cell_support(meta,x,y,side)
    q,_=eligible_cells(c)
    a=cells(frame,c,x,y,side)
    a=a.loc[a.accepted_key.isin(q)].copy()
    rep=a.loc[a.observers>=MIN_OBSERVERS].copy()
    assert set(rep.accepted_key)==q
    assert rep.groupby("accepted_key").size().min()>=MIN_CELLS
    assert rep.groupby("accepted_key").n_photos.sum().min()>=MIN_PHOTOS
    sections=old.section_labels(names,frame.accepted_key.unique())
    # Standardization/sector roster fitted once to selected replicated support,
    # not to the more favorable outcome. Both representations share them.
    z,sc=standardise_cells(rep,old.EXTRA)
    sector=old.sector_lookup(rep)
    tax=old.pack(z,q,sector)
    keys=[t["key"] for t in tax]
    weights=old.scopes_for(keys,q,sections,"equalarea")
    scopes={"replicated_all":weights["equalarea_all"],
            "replicated_supported_taxon":weights["equalarea_supported_taxon"],
            "replicated_supported_section":weights["equalarea_supported_section"]}
    estimates,support,partition=old.run_geometry(tax,scopes,side,sections)
    tax_all=old.pack(old.scale(a,sc),q,sector)
    es,su,pa=old.run_geometry(tax_all,{"all_occupied_same_taxa":np.ones(len(q))},side,sections)
    estimates+=es;support+=su;partition+=pa
    assert len(estimates)==4*23 and len(support)==4
    assert (len(q),len(rep),int(rep.n_photos.sum()),len(a),int(a.n_photos.sum()))==(64,18036,109189,55133,154924)
    from analysis.v5.v143_single_support_inference import verify_points, infer, aligned_blocks
    verify_points(estimates)
    boot= infer(tax,scopes,aligned_blocks(tax,z),estimates)
    boot+=infer(tax_all,{"all_occupied_same_taxa":np.ones(len(q))},
                aligned_blocks(tax_all,a),estimates)
    assert len(boot)==92
    pd.DataFrame(boot).to_csv(output/"selected_intervals.csv",index=False)
    for filename,table in (("selected_estimates.csv",estimates),("selected_support.csv",support),("selected_taxonomic_trace.csv",partition)):
        pd.DataFrame(table).rename(columns={"degrees":"cell_side_km"}).to_csv(output/filename,index=False)
    receipt.update(status="SINGLE_SCALE_DESIGN_COMPLETE",
        selected_taxa=len(q),selected_replicated_cells=len(rep),
        selected_replicated_records=int(rep.n_photos.sum()),
        all_occupied_same_taxa_cells=len(a),all_occupied_same_taxa_records=int(a.n_photos.sum()),
        section_map_sha256=hashlib.sha256(old.MAP.read_bytes()).hexdigest(),
        qualified_signed_family=bool(next(s["R2_estimable"] for s in support if s["scope"]=="replicated_all")),
        endpoint_rows=len(estimates),
        conditional_interval_rows=len(boot),
        uncertainty_scope="1999 shared taxon bootstrap replicates and fixed 20-degree geographic block exponential endpoint weights; conditional on selected 8 km cells, summaries, eligibility, scales and draws. Pointwise, not calibrated significance tests or phylogenetic correction.")
    (output/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print("Single selected scale evaluated. Unsupported endpoints retained, no model/scale reselection.",flush=True)

def selftest():
    assert SIDES[0]==1 and SIDES[-1]==4096
    x=np.array([-2001.,-1000.,0.,999.,1000.,2001.])
    y=x.copy()
    a,b=ids(x,y,1);c,d=ids(x,y,2)
    np.testing.assert_array_equal(np.floor_divide(a,2),c)
    np.testing.assert_array_equal(np.floor_divide(b,2),d)
    f=pd.DataFrame({"accepted_key":[1,1,1,2,2,2],"latitude":[0]*6,
        "longitude":[0]*6,"user_id":["5","5","6","7","7",None],
        "ignored_trait":[0,1,2,3,4,5]})
    m=metadata(f)
    assert "ignored_trait" not in m
    c=cell_support(m,np.zeros(6),np.zeros(6),1)
    assert c.records.tolist()==[3,3] and c.observers.tolist()==[2,1]
    assert choose([{"cell_side_km":1,"qualified_replicated_taxa":2},
        {"cell_side_km":8,"qualified_replicated_taxa":4},
        {"cell_side_km":4,"qualified_replicated_taxa":4}])==4
    assert choose([{"cell_side_km":1,"qualified_replicated_taxa":0}]) is None
    print("Metadata-only input, observer deduplication, nested grids and fixed tie rule passed.",flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--self-test",action="store_true",required=True)
    p.parse_args()
    selftest()
