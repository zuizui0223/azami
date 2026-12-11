"""Prepare the original S2 input only inside the already authorized source job.

No source discovery, decryption keys, permissions or exports are handled here.
The caller's authenticated restore must have completed successfully.
Canonical CSV and integrity receipt stay under work/submission/private.
The original PR258 cohort selector and archived moment replays are mandatory.
"""
import os
from pathlib import Path
import numpy as np
import pandas as pd
import run_authorized as adapter
from analysis.v5 import jtnm_state_niche as Q

A,N,R,T=Q.A,Q.N,Q.R,Q.T
PRIVATE=A.ROOT/"private"
OUTPUT=PRIVATE/"jtnm_rain_authorized_s2.csv"
CHECKSUM=PRIVATE/"jtnm_rain_authorized_s2.sha256"

def main():
    assert PRIVATE.is_dir() and not OUTPUT.exists() and not CHECKSUM.exists()
    assert tuple(R.TRAITS)==tuple(adapter.TRAITS)
    assert set(A.AXES)==set(adapter.COLMAP.values())
    auth=A.authority_source((PRIVATE/"authority350.zip").read_bytes())
    wild=pd.read_csv(PRIVATE/"focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    assert len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all()
    wild["_cell"]=A.angular_cells(wild.latitude,wild.longitude)
    ref_ids=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).obs_id
    assert len(ref_ids)==144178
    land=A.background_mesh(auth)
    wild,land,_=A.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=PRIVATE/"rasters")
    measured=A.load_three_axis(PRIVATE/"original-measured.csv.gz")
    wild=wild.drop(columns=[k for k in measured if k!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    cols={"obs_id":"observation_id","taxon_name":"species","range_state":"range","latitude":"latitude","longitude":"longitude"}
    cols.update({v:k for k,v in adapter.COLMAP.items()})
    cols.update(dict(zip(R.cols(),adapter.TRAITS)))
    assert len(cols)==len(adapter.COLS) and set(cols.values())==set(adapter.COLS)
    parts=[]
    for sp,g in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,_,x,t=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
        expected=adapter.model.COUNTS[sp]
        assert (len(sn),len(si))==(expected["native"],expected["introduced"])
        f=pd.concat((sn,si),ignore_index=True)
        part=f[list(cols)].rename(columns=cols)[adapter.COLS].copy()
        assert part["species"].eq(sp).all()
        raw=part[adapter.CLIMATE].to_numpy(float)
        n=len(sn); mu=raw[:n].mean(0); sd=raw[:n].std(0)
        order=[list(A.AXES).index(adapter.COLMAP[k]) for k in adapter.CLIMATE]
        np.testing.assert_allclose((raw-mu)/sd,np.vstack((x,t))[:,order],atol=1e-8,rtol=0)
        parts.append(part)
    frame=pd.concat(parts,ignore_index=True)
    assert len(frame)==161089 and frame.observation_id.is_unique
    inputs,error=adapter.prepare(frame,adapter.load_refs())
    assert len(inputs)==6 and error<adapter.TOL
    del inputs
    # Keep the canonical data and hash only in the ephemeral private directory.
    os.umask(0o077)
    frame.to_csv(OUTPUT,index=False)
    digest=adapter.sha(OUTPUT)
    CHECKSUM.write_text(digest+"  "+str(OUTPUT)+"\n")
    print("Authenticated S2 canonical cohort prepared:",len(frame),"records; archived moment max error:",error,flush=True)

if __name__=="__main__":
    main()
