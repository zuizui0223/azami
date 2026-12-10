"""Bounded field-level diagnostic after failed GBIF occurrence predicate replay."""
import json
from collections import Counter
from pathlib import Path
from part2_historical_herbarium_spread import APIClient,resolve,params,SPECIES,BACKBONE
OUT=Path("work/public_herbarium_schema")
FIELDS=("speciesKey","taxonKey","acceptedTaxonKey","species","country","countryCode","basisOfRecord","occurrenceStatus","hasGeospatialIssues")
def main():
    api=APIClient();out=[]
    for sp in SPECIES:
        key,tax=resolve(api,sp,"SPECIES")
        for c in ("CA","US","AU"):
            q=api.get("occurrence/search",dict(params(key,c,True),year="1800,2024",limit=300))
            r=q["results"]
            freq={k:dict(Counter(json.dumps(x.get(k),ensure_ascii=False,sort_keys=True) for x in r)) for k in FIELDS}
            class_schema=Counter()
            backbone_rows=Counter()
            for x in r:
                cl=x.get("classifications")
                if isinstance(cl,dict):
                    class_schema.update(cl.keys())
                    b=cl.get(BACKBONE)
                    if isinstance(b,dict):
                        backbone_rows[json.dumps({k:b.get(k) for k in ("speciesKey","taxonKey","acceptedTaxonKey","species","taxonRank")},sort_keys=True)]+=1
                else:class_schema.update([str(type(cl).__name__)])
            checks=Counter()
            for x in r:
                for f,v in (("speciesKey",key),("countryCode",c),("basisOfRecord","PRESERVED_SPECIMEN"),("occurrenceStatus","PRESENT")):
                    if x.get(f)!=v:checks[f]+=1
            out.append(dict(species=sp,country=c,query_count=q["count"],sample_rows=len(r),expected_key=key,
                field_frequencies=freq,classification_keys=dict(class_schema),backbone_classification_fields=dict(backbone_rows),
                mismatches=dict(checks),response_field_names=sorted(set().union(*(set(x) for x in r))) if r else []))
    OUT.mkdir(parents=True,exist_ok=True)
    (OUT/"schema.json").write_text(json.dumps(out,indent=2,ensure_ascii=False)+"\n")
    (OUT/"queries.json").write_text(json.dumps(api.log,indent=2)+"\n")
    print(json.dumps([{k:x[k] for k in ("species","country","sample_rows","mismatches","classification_keys")} for x in out]))
if __name__=="__main__":main()
