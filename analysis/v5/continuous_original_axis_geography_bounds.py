"""Bounds on geographic variance conditional on the continuous traits.
Only verified aggregate archives are read. No raw data access or state classes.
"""
import hashlib, json, sys
from pathlib import Path
from zipfile import ZipFile
import pandas as pd

ROOT=Path(sys.argv[1])
OUT=Path(sys.argv[2])
INPUTS=[
    ("azami-continuous-B-aggregate.zip","73d9c9b1bf14fc9b680a849d3caa2f531ef8a1a82649720564958d5c7091ffb3","variance.csv"),
    ("azami-original-climate-geographic-aggregate.zip","4aa3992e0f36a28879fa396840e7980b967a8278f17ff5734e1deee15a802c5c","covariance.csv"),
]
tables=[]
for name,sha,member in INPUTS:
    p=ROOT/name
    assert hashlib.sha256(p.read_bytes()).hexdigest()==sha
    with ZipFile(p) as z:
        assert z.testzip() is None
        tables.append(pd.read_csv(z.open(member)))
a,b=tables
assert len(a)==1568 and len(b)==59520
a=a.query('scope=="all" and weight=="record" and domain=="annual5" and axis!="trace"').copy()
b=b.query('comparison=="introduced_vs_native" and scale=="all" and background=="buffer200km" and weight=="record" and adjustment=="raw" and kind=="summary" and label=="unconditional" and variable1==variable2').copy()
rows=[]
for (sp,subset,axis),g in a.groupby(["species","subset","axis"]):
    c=b[(b.species==sp)&(b.variable1==axis)].set_index("component")
    row=dict(species=sp,subset=subset,axis=axis)
    assert len(g)==2 and len(c)==4
    for arm,label in (("reference","native"),("target","introduced")):
        t=g[g.range_state==label].iloc[0]
        v,bt=t["total"],t["between"]
        br=c.loc["between_TDWG3_within_TDWG1",arm]+c.loc["between_TDWG1",arm]
        assert abs(v-c.loc["total",arm])<1e-8
        row.update({label+"_total":v,label+"_trait_between":bt,label+"_geo_between":br,label+"_within_trait":t["within"],label+"_conditional_geo_lower":max(0,br-bt),label+"_conditional_geo_upper":v-bt})
    row["conditional_geo_delta_lower"]=row["introduced_conditional_geo_lower"]-row["native_conditional_geo_upper"]
    row["conditional_geo_delta_upper"]=row["introduced_conditional_geo_upper"]-row["native_conditional_geo_lower"]
    row["within_trait_delta"]=row["introduced_within_trait"]-row["native_within_trait"]
    rows.append(row)
d=pd.DataFrame(rows)
assert len(d)==70 and (d.conditional_geo_delta_lower<=d.conditional_geo_delta_upper+1e-10).all()
OUT.mkdir(parents=True,exist_ok=True)
d.to_csv(OUT/"original_axis_geography_bounds.csv",index=False)
(OUT/"original_axis_geography_bounds_receipt.json").write_text(json.dumps(dict(status="COMPLETE",rows=len(d),inputs={x[0]:x[1] for x in INPUTS},raw_record_weight=True,no_new_raw_data=True,deterministic_not_sampling_intervals=True),indent=2)+"\n")
print(d.query('subset=="chroma+angle+outline"').to_string(index=False))
