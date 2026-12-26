"""Private fixed-cohort pairing; only aggregate diagnostics may leave the runner."""
import gzip,io,json,os,sys
from pathlib import Path
import numpy as np
import pandas as pd
from cryptography.hazmat.primitives.ciphers.aead import AESGCM

AXIS="capitulum_outline_aspect_ratio"
NEW="projected_axis_extent_ratio_median"

def read_axis(root):
    root=Path(root)
    meta=json.loads((root/"aggregate_receipt.json").read_text())
    assert meta["method"]=="legacy_axis"
    assert (meta["heads"],meta["photos"])==(1255791,637745)
    source=(root/"observation-outline.aesgcm").read_bytes()
    clear=AESGCM(bytes.fromhex(os.environ["AZAMI_METADATA_KEY"])).decrypt(source[:12],source[12:],b"azami-outline-observation-v1")
    axis=pd.read_csv(io.BytesIO(gzip.decompress(clear)),dtype={"obs_id":str}).set_index("obs_id",verify_integrity=True)
    assert len(axis)==meta["observations"]
    assert axis[NEW].notna().sum()==meta["observations_with_shape"]
    assert np.isfinite(axis.loc[axis[NEW].notna(),NEW]).all() and axis[NEW].dropna().gt(0).all()
    print("AXIS_RECEIPT",json.dumps({k:meta[k] for k in ("heads","photos","observations","observations_with_shape","statuses","method")}),flush=True)
    return axis[NEW]

def pair(d, ids, axis, field=AXIS):
    assert field in d.columns
    assert d.index.equals(ids.index) and ids.is_unique and ids.notna().all()
    obtained=ids.map(axis)
    usable=np.isfinite(obtained)&obtained.gt(0)
    a=d.loc[usable].copy()
    b=a.copy()
    b[field]=obtained.loc[usable].to_numpy()
    assert a.index.equals(b.index) and a.drop(columns=field).equals(b.drop(columns=field))
    return a,b,dict(historical=len(d),matched=len(a),unmatched_id=int((~ids.isin(axis.index)).sum()),invalid_axis=int((ids.isin(axis.index)&~usable).sum()))

def selftest():
    d=pd.DataFrame({AXIS:[2.,3.,4.,5.],"angle":[5,6,7,8]},index=[8,2,9,3])
    ids=pd.Series(["a","b","c","d"],index=d.index)
    m=pd.Series({"d":2.5,"a":1.5,"c":float("nan"),"new":9.})
    x,y,n=pair(d,ids,m)
    assert list(x.index)==[8,3] and y[AXIS].tolist()==[1.5,2.5] and x[AXIS].tolist()==[2.,5.]
    assert n==dict(historical=4,matched=2,unmatched_id=1,invalid_axis=1)
    try:
        pair(d,pd.Series(["a","b","b","d"],index=d.index),m)
    except AssertionError:
        pass
    else:
        raise AssertionError("duplicate ID allowed")
    _, alt, _=pair(d.rename(columns={AXIS:"shape_aspect_ratio_median"}),ids,m,field="shape_aspect_ratio_median")
    assert alt["shape_aspect_ratio_median"].tolist()==[1.5,2.5]
    print("PASS keyed pairing, no new rows, missing axis, unchanged other traits")

if __name__=="__main__":
    selftest()
