"""Restore all eligible photographic observations for actual R hypervolume 3.1.7.
No observer-cell thinning or geographical trait aggregation. The historical
observer-cell reference is used only to replay the existing climate label.
Private inputs remain in the authorized runner.
"""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from analysis.v5 import v143_part2_raw_full_sequence as F
from analysis.v5 import v143_part2_raw_observations as R
from analysis.v5 import part2_rarity_distance as Q
from analysis.v5 import part2_probability_pilot as P
G,A=Q.G,Q.A
ROOT=G.ROOT
OUT=ROOT/"part2_raw_r_hypervolume"
PRIVATE=ROOT/"private/raw_r_hypervolume"
def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--species",choices=("arvense","vulgare"),required=True)
    args=ap.parse_args()
    sp="Cirsium "+args.species
    OUT.mkdir(parents=True,exist_ok=True);PRIVATE.mkdir(parents=True,exist_ok=True)
    auth=G.authority_source((ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    assert len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all()
    wild["_cell"]=G.angular_cells(wild.latitude,wild.longitude)
    ref_ids=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).obs_id
    assert len(ref_ids)==144178
    land=G.background_mesh(auth)
    f=wild.loc[wild.taxon_name==sp].copy()
    f,land,_=G.apply_original_five_CHELSA(f,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=ROOT/"private/rasters")
    m=A.load_three_axis(ROOT/"private/original-measured.csv.gz")
    f=f.drop(columns=[k for k in m if k!="obs_id"],errors="ignore").merge(m,on="obs_id",how="left",validate="one_to_one")
    f=f.sort_values("obs_id",kind="stable")
    env,_=G._background_species_audit(auth,land.dropna(subset=list(G.VARIABLES)),sp,land)
    en=env[env._range=="native"];ei=env[env._range=="introduced"]
    cf=f.dropna(subset=list(G.VARIABLES))
    sn0,si0=[cf[cf.range_state==k] for k in A.RANGES]
    rn,ri=[cf[(cf.range_state==k)&cf.obs_id.isin(ref_ids)] for k in A.RANGES]
    tr,edges,oldnat,oldinv=G._pca_env_2d(en,ei,rn,ri,return_grid=True)
    np.testing.assert_allclose(1-abs(oldnat-oldinv).sum()/2,F.OLD_D[sp],atol=1e-5)
    nat,inv=F.raw_pca(tr,edges,en,ei,sn0,si0)["records"]
    sn,si=[R.eligible(f[f.range_state==k]) for k in A.RANGES]
    assert (len(sn),len(si))==F.COUNTS[sp]
    lab=F.labels(si,tr,edges,nat,inv,"core95")
    assert tuple(int((lab==k).sum()) for k in (0,1,-1))==P.EXPECTED[sp]
    for q in (sn,si):
        np.testing.assert_allclose(q[G.T].to_numpy(float),q[R.cols()].to_numpy(float)[:,[1,0,2]],rtol=0,atol=1e-10)
    clim=list(G.VARIABLES);traits=list(G.T)
    cols=clim+traits
    mu=sn[cols].mean().to_numpy();sd=sn[cols].std(ddof=0).to_numpy()
    assert (sd>0).all()
    zcols=["c"+str(i) for i in range(1,6)]+["t"+str(i) for i in range(1,4)]
    geo=R.km(cKDTree(R.unit(sn.latitude,sn.longitude)).query(R.unit(si.latitude,si.longitude),k=1)[0])
    rows=[]
    for group,q,labels in (("native",sn,np.full(len(sn),-2)),("introduced",si,lab)):
        d=pd.DataFrame((q[cols].to_numpy(float)-mu)/sd,columns=zcols)
        assert np.isfinite(d[zcols].to_numpy()).all()
        d["group"]=group;d["core95"]=labels
        d["block"]=R.block(q);d["destination"]=q.tdwg1.to_numpy()
        d["south"]=(q.latitude.to_numpy()<0).astype(int)
        d["observer"]=pd.factorize(q.user_id,sort=True)[0]
        d["log_native_km"]=0. if group=="native" else np.log1p(geo)
        rows.append(d)
    pd.concat(rows,ignore_index=True).to_csv(PRIVATE/"input.csv",index=False)
    pd.DataFrame(dict(species=[sp],native=[len(sn)],introduced=[len(si)],
       analogous=[int((lab==0).sum())],outside_core95=[int((lab==1).sum())],outside_grid=[int((lab==-1).sum())],
       old_D=[1-abs(oldnat-oldinv).sum()/2],raw_D=[1-abs(nat-inv).sum()/2])).to_csv(OUT/"cohort.csv",index=False)
    print("PASS full raw original cohort and climate labels",sp,len(sn),len(si),flush=True)
if __name__=="__main__":main()
