"""Read-only historical geography support audit of three existing aggregate archives.

No private observations, estimated arrival date, per-subregion age assignment,
phenotype refit or age regression. National-core unions are contextual support,
not full-country polygons and not independent introduction events.
"""
import argparse, hashlib, json, zipfile
from pathlib import Path
import pandas as pd

SHA={
    "history":"f153b1637efb638f3b403a3d8784fbefe7142d8ca31f1c31cc0a4f798699591c",
    "atlas":"009e226a9260a428c5bc839fcc6faf87b166f65c3c39a2026a277fbbf75fde87",
    "authority":"ec0e3b67c2fb81d4d1dd8a9215585e4523abcbf8085959854ec80dc826a56ca1"
}
COUNTS={"Cirsium arvense":40577,"Cirsium vulgare":44077}
EXACT={"85":"FAL","200":"AZO","255":"HAW","206":"REU","248":"TAI","21":"TAS"}

def load(path,key):
    assert hashlib.sha256(Path(path).read_bytes()).hexdigest()==SHA[key]
    z=zipfile.ZipFile(path);assert z.testzip() is None
    return z

def run(history,atlas,authority):
    with load(history,"history") as z:
        h=pd.read_csv(z.open("focal_first_records.csv"),dtype=str,keep_default_na=False)
        l=pd.read_csv(z.open("focal_locations.csv"),dtype=str,keep_default_na=False)
    assert len(h)==33 and not h.duplicated(["taxon","location"]).any()
    with load(atlas,"atlas") as z:
        s=pd.read_csv(z.open("support.csv")).query("support=='all' and weight=='cell_observer' and scale=='TDWG3'")
        a=pd.read_csv(z.open("regional.csv")).query("support=='all' and weight=='cell_observer' and scale=='TDWG3'")
    assert len(s)==150 and len(a)==127
    assert s.groupby("species").records.sum().to_dict()==COUNTS
    assert not s.duplicated(["species","region"]).any()
    with load(authority,"authority") as z:
        raw=z.read("native_sources_350.json")
    assert hashlib.sha256(raw).hexdigest()=="a5bf23efffbf8e8f9459d5c3391a0136adcedd8f9dbff0117caa969ab545c2bd"
    auth=json.loads(raw);g=pd.DataFrame([f["properties"] for f in auth["geometry"]["features"]]).drop_duplicates()
    assert not g.LEVEL3_COD.duplicated().any()
    names=l.groupby("locationID").location.agg(lambda x:tuple(sorted(set(x)))).to_dict()
    keys={r["input_name"]:r["accepted_key"] for r in auth["resolutions"] if r["input_name"] in COUNTS}
    # Only explicit core unions. Hawaii and Australian Tasmania (CV) are
    # disjoint historical scopes; no subregional propagation of national dates.
    national={
        "256":set(g.loc[g.LEVEL2_COD.between(73,78),"LEVEL3_COD"])|{"ASK","ALU"},
        "48":set(g.loc[g.LEVEL2_COD.isin([71,72]),"LEVEL3_COD"])|{"NUN","NWT","YUK"},
        "20":set(g.loc[g.LEVEL2_COD==50,"LEVEL3_COD"])-{"NFK","TAS"},
        "188":{"NZN","NZS"},"51":{"CLC","CLN","CLS"},
        "273":{"CPP","NAT","OFS","TVL"},
        "159":set(g.loc[g.LEVEL2_COD==79,"LEVEL3_COD"])
    }
    scope={**national,**{k:{v} for k,v in EXACT.items()}}
    rows=[];used={sp:set() for sp in COUNTS}
    for _,r in h.iterrows():
        sp=r.taxon;lid=r.locationID
        name=names[lid][0] if lid in names and len(names[lid])==1 else r.location
        out=dict(species=sp,locationID=lid,location=name,standardized_year=r.firstRecordEvent,
                 verbatim_year=r.verbatimFirstRecordEvent,date_precision=r.confidenceFirstRecordEvent,
                 citation=r.bibliographicCitation,scope="unmapped",records=None,supported_subregions=None,
                 records_in_supported_subregions=None,observed_codes="",reason="No compatible scope selected")
        if lid in scope:
            codes=set(scope[lid])
            if sp=="Cirsium arvense" and lid=="20":codes.add("TAS")
            out["scope"]="label_equivalent_TDWG3" if lid in EXACT else "national_core_context_union"
            # Exact labels also require introduced WCVP status. No reclassification.
            if lid in EXACT:
                choices=set()
                for d in auth["distributions"].get(str(keys[sp]),[]):
                    if d["locationId"].removeprefix("TDWG:").upper() not in codes:continue
                    m=str(d.get("establishmentMeans") or "").upper()
                    o=str(d.get("occurrenceStatus") or "").upper()
                    choices.add("uncertain" if o in {"DOUBTFUL","ABSENT","PRESENT_DOUBTFUL"} else
                                "native" if m in {"","NATIVE"} else "introduced" if m=="INTRODUCED" else "uncertain")
                if choices!={"introduced"}:
                    out["reason"]="Exact candidate not explicitly introduced in frozen WCVP"
                    out["authority_status"]="unlisted" if not choices else "/".join(sorted(choices))
                    rows.append(out);continue
                out["authority_status"]="introduced"
            q=s[(s.species==sp)&s.region.isin(codes)]
            assert not (used[sp]&set(q.region))
            used[sp].update(q.region)
            out.update(records=int(q.records.sum()),observed_codes=",".join(sorted(q.region)),
                       supported_subregions=int(q.status.eq("descriptive").sum()),
                       records_in_supported_subregions=int(q[q.status.eq("descriptive")].records.sum()),
                       reason="Contextual geographic coverage only; no age assigned to records")
        rows.append(out)
    d=pd.DataFrame(rows);assert len(d)==33
    summary={}
    for sp,n in COUNTS.items():
        t=d[(d.species==sp)&d.records.notna()]
        v=t.records.to_numpy(float)
        exact=t[t.scope=="label_equivalent_TDWG3"]
        assert v.sum()<=n
        summary[sp]=dict(all_introduced_records=n,covered_records=int(v.sum()),
            contextual_coverage=float(v.sum()/n),occupied_history_scopes=int((v>0).sum()),
            scopes_with_supported_subregion=int((t.supported_subregions>0).sum()),
            usa_nonhawaii_records=int(t.loc[t.locationID.eq("256"),"records"].sum()),
            concentration_effective_scopes=float(v.sum()**2/(v@v)),
            exact_label_records=int(exact.records.sum()),
            exact_label_supported_regions=int((exact.supported_subregions>0).sum()),
            exact_label_supported_records=int(exact.records_in_supported_subregions.sum()))
    # The archived regional TPDs exist for only three exact historical candidates.
    selected=d[(d.scope=="label_equivalent_TDWG3")&(d.supported_subregions>0)]
    out=[]
    for _,r in selected.iterrows():
        q=a[(a.species==r.species)&(a.region==r.observed_codes)]
        assert len(q)==1
        row=q.iloc[0]
        out.append(dict(species=r.species,location=r.location,year=r.standardized_year,
            region=r.observed_codes,records=int(row.records),observers=int(row.observers),
            TPD_overlap=float(row.TPD_overlap),annual_W1=float(row.annual_W1),
            split_crossproduct=None if pd.isna(row.observer_split_crossproduct) else float(row.observer_split_crossproduct)))
    return d,summary,out

def main():
    p=argparse.ArgumentParser()
    for k in ("history","atlas","authority","out"):
        p.add_argument("--"+k,required=True,type=Path)
    v=p.parse_args();d,s,e=run(v.history,v.atlas,v.authority)
    v.out.mkdir(parents=True,exist_ok=False)
    d.to_csv(v.out/"history_scope_support.csv",index=False)
    (v.out/"receipt.json").write_text(json.dumps(dict(support=s,exact_region_TPD=e,
        age_assignment=False,age_regression=False,source_ancestry_inferred=False),indent=2)+"\n")
    print(json.dumps(s,indent=2))
if __name__=="__main__":main()
