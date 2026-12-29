"""Exact matched-cohort bridge for the verified final three-trait export."""
import gzip, io, json, os
from pathlib import Path
import numpy as np
import pandas as pd
from cryptography.hazmat.primitives.ciphers.aead import AESGCM

# Order matches the historical angle, chroma, outline response vector.
FIELDS=("orientation_final_median","chroma_final_median","outline_final_median")
S1=("orientation_image_vertical_angle","corolla_lab_chroma","capitulum_outline_aspect_ratio")

def read_final(path):
    p=Path(path)
    b=p.read_bytes()
    clear=AESGCM(bytes.fromhex(os.environ["AZAMI_METADATA_KEY"])).decrypt(
        b[:12],b[12:],b"azami-three-traits-observation-v1")
    d=pd.read_csv(io.BytesIO(gzip.decompress(clear)),dtype={"obs_id":str})
    assert set(d)=={"obs_id",*FIELDS} and len(d)==406582
    assert d.obs_id.notna().all() and d.obs_id.is_unique
    receipt=json.loads((p.parent/"three_traits_receipt.json").read_text())
    assert receipt["observations"]==len(d)
    assert receipt["complete"]==int(d[list(FIELDS)].notna().all(axis=1).sum())
    for k in FIELDS:
        assert receipt["available"][k]==int(d[k].notna().sum())
        assert np.isfinite(d[k].dropna()).all()
    assert d[FIELDS[0]].dropna().between(0,180).all()
    assert d[FIELDS[1]].dropna().ge(0).all()
    assert d[FIELDS[2]].dropna().gt(0).all()
    return d

def pair_final(original, measurement, cols, group):
    cols=list(cols)
    assert len(cols)==3 and len(set(cols))==3
    # Historical R3 orders chroma first; map by semantic name, never by position.
    pick=lambda terms: [c for c in cols if any(t in c.lower() for t in terms)]
    angle,chroma,shape=pick(("angle","orientation")),pick(("chroma",)),pick(("outline","aspect"))
    assert len(angle)==len(chroma)==len(shape)==1
    cols=angle+chroma+shape
    assert original.obs_id.is_unique and original.obs_id.notna().all()
    assert measurement.obs_id.is_unique and measurement.obs_id.notna().all()
    assert np.isfinite(original[cols]).all().all()
    idx=measurement.set_index("obs_id")
    vals=idx.reindex(original.obs_id.to_numpy())[list(FIELDS)].set_index(original.index)
    valid=(np.isfinite(vals).all(axis=1)&vals[FIELDS[0]].between(0,180)&
           vals[FIELDS[1]].ge(0)&vals[FIELDS[2]].gt(0))
    assert valid.any()
    old=original.loc[valid].copy()
    shape=old.copy()
    shape[cols[2]]=vals.loc[valid,FIELDS[2]].to_numpy()
    final=old.copy()
    final[cols]=vals.loc[valid,list(FIELDS)].to_numpy()
    # No other fields (including climate, locations, range or observation IDs) may change.
    pd.testing.assert_frame_equal(old.drop(columns=cols),final.drop(columns=cols))
    pd.testing.assert_frame_equal(old.drop(columns=cols[2]),shape.drop(columns=cols[2]))
    count=original[group].assign(available=valid.to_numpy()).groupby(group,dropna=False).available.agg(["size","sum"])
    delta=final[cols]-old[cols]
    receipt={"original_n":len(original),"paired_n":int(valid.sum()),"coverage":float(valid.mean()),
             "not_in_archive":int((~original.obs_id.isin(measurement.obs_id)).sum()),
             "missing_by_trait":{k:int(vals[k].isna().sum()) for k in FIELDS},
             "groups":len(count),"groups_lost":int(count["sum"].eq(0).sum()),
             "min_group_coverage":float((count["sum"]/count["size"]).min()),
             "median_abs_difference":{c:float(delta[c].abs().median()) for c in cols},
             "max_abs_angle_difference":float(delta[cols[0]].abs().max()),
             "unchanged_nontrait_fields":True}
    return old,shape,final,receipt

def selftest():
    d=pd.DataFrame({"obs_id":["03","01","02","04"],"taxon":["a","a","b","b"],
          S1[0]:[90.,70.,45.,30.],S1[1]:[1.,2.,3.,4.],S1[2]:[1.,2.,3.,4.],"climate":[0,1,2,3]})
    m=pd.DataFrame({"obs_id":["01","03","02"],FIELDS[0]:[70.,90.,45.],
                    FIELDS[1]:[5.,6.,np.nan],FIELDS[2]:[1.3,2.,1.5]})
    old,shape,final,r=pair_final(d,m,S1,["taxon"])
    assert old.obs_id.tolist()==["03","01"]
    assert shape[S1[1]].tolist()==[1.,2.] and final[S1[1]].tolist()==[6.,5.]
    assert final[S1[2]].tolist()==[2.,1.3] and r["paired_n"]==2 and r["not_in_archive"]==1
    assert r["max_abs_angle_difference"]==0
    print("PASS exact ID join, all-trait finite support, shape-only and final arms")
if __name__=="__main__":selftest()
