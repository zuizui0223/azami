"""Pair frozen eligible observations with new projected outline.
Never export record-level data, never use archived outline as a fallback.
Caller must construct the original eligible cohort using the frozen analysis.
"""
import gzip
import io
import json
import os
from pathlib import Path
import numpy as np
import pandas as pd
from cryptography.hazmat.primitives.ciphers.aead import AESGCM

NEW = "projected_axis_extent_ratio_median"

def read_grabcut(path):
    data = Path(path).read_bytes()
    clear = AESGCM(bytes.fromhex(os.environ["AZAMI_METADATA_KEY"])).decrypt(
        data[:12], data[12:], b"azami-outline-observation-v1")
    d = pd.read_csv(io.BytesIO(gzip.decompress(clear)), dtype={"obs_id": str})
    assert d.obs_id.notna().all() and d.obs_id.is_unique
    assert (d.n_shape_measured <= d.n_heads).all() and (d.n_shape_measured >= 0).all()
    assert d[NEW].notna().eq(d.n_shape_measured.gt(0)).all()
    return d

def pair_frames(original, measurement, shape, group):
    """Returns old/new matched inputs in original order and group-level counts.
    Both copies retain original eligibility and all other columns verbatim.
    Missing new values are excluded from BOTH copies, never imputed.
    """
    assert original.obs_id.notna().all() and original.obs_id.is_unique
    assert measurement.obs_id.notna().all() and measurement.obs_id.is_unique
    assert original[shape].notna().all()
    vals = original.obs_id.map(measurement.set_index("obs_id")[NEW])
    available = np.isfinite(vals) & vals.gt(0)
    n = len(original)
    old = original.loc[available].copy()
    new = old.copy()
    new[shape] = vals.loc[available].to_numpy()
    pd.testing.assert_frame_equal(old.drop(columns=shape), new.drop(columns=shape))
    counts = original[group].assign(available=available.to_numpy()).groupby(group, dropna=False).available.agg(["size","sum"])
    receipt = dict(original_n=n, paired_n=int(available.sum()),
                   missing_new=int((~available).sum()),
                   not_in_archive=int((~original.obs_id.isin(measurement.obs_id)).sum()),
                   number_of_groups=len(counts),
                   groups_without_new=int(counts["sum"].eq(0).sum()),
                   min_group_coverage=float((counts["sum"]/counts["size"]).min()),
                   coverage=float(available.mean()),
                   same_non_shape_data=True,
                   projected_ratio_not_anatomical=True)
    return old, new, counts, receipt

def selftest():
    a = pd.DataFrame({"obs_id":["01","02","03","04"],"taxon":["a","a","b","b"],
                      "shape":[2.,3.,4.,5.],"climate":[10.,20.,30.,40.]})
    m = pd.DataFrame({"obs_id":["03","01","02"],NEW:[1.2,1.5,np.nan]})
    old,new,counts,r = pair_frames(a,m,"shape",["taxon"])
    assert old.obs_id.tolist()==["01","03"] and new["shape"].tolist()==[1.5,1.2]
    assert r["paired_n"]==2 and r["missing_new"]==2 and r["not_in_archive"]==1
    assert counts["sum"].tolist()==[1,1]
    print("PASS pairing, missingness, original order and non-shape identity")
if __name__=="__main__":
    selftest()
