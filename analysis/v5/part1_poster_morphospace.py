"""Presentation-only PCA of the original native 1-degree cell medians.
The three pictured heads are pre-existing, publicly archived measurement
examples with verified photo credits. They are projected using the same
cell-derived scaling but are not represented as cell medians or matched pairs.
No new raw source records, identifiers or precise locations are released.
"""
import argparse, json, hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v4.s1_climate_trait_hypervolume import load_source,geo_aggregate,standardise_cells,PHENOTYPE
from analysis.v5.part1_bidirectional_distance import EXTRA

ROOT=Path(__file__).resolve().parents[2]
SOURCE=ROOT/"legacy/v3/reproducibility/figures/source/Figure_1_real_photo_measurement_provenance.csv"
CREDITS=ROOT/"manuscripts/v4_s1_s2_frozen_20261025/FIGURE1_PHOTO_CREDITS_20261030.json"

def main():
    p=argparse.ArgumentParser()
    for n in ("source","receipt","out"):p.add_argument("--"+n,type=Path,required=True)
    a=p.parse_args()
    d,prov=load_source(a.source,a.receipt,EXTRA)
    assert len(d)==157822
    c,_=geo_aggregate(d,1,EXTRA); z,meta=standardise_cells(c,EXTRA)
    assert (len(z),z.accepted_key.nunique(),int(c.n_photos.sum()))==(7117,63,153843)
    X=z[["_z3","_z4","_z5"]].to_numpy(float)
    w=z.accepted_key.map(1/z.groupby("accepted_key").size()).to_numpy(float); w/=w.sum()
    center=np.average(X,axis=0,weights=w)
    Y=X-center
    val,V=np.linalg.eigh((Y*w[:,None]).T@Y)
    ix=np.argsort(val)[::-1];val=val[ix];V=V[:,ix]
    for k in range(3):
        j=np.argmax(np.abs(V[:,k]))
        if V[j,k]<0:V[:,k]*=-1
    P=Y@V[:,:2]
    assert np.allclose(np.diag((P*w[:,None]).T@P),val[:2])
    source=SOURCE.read_bytes()
    assert hashlib.sha256(source).hexdigest()=="f69be11eb4496cddfe7720f6371ff19dca85fac4356b43c2b0dcaac26e5e7c22"
    old=pd.read_csv(SOURCE,dtype={"obs_id":str,"photo_id":str})
    rights=json.loads(CREDITS.read_text())
    assert rights["rights_status"]=="source_photo_pages_and_api_verified"
    v=old[["orientation_angle_degrees","corolla_lab_chroma","shape_aspect_ratio"]].to_numpy(float)
    assert len(v)==3
    mean=np.array([meta["global_mean"][k] for k in PHENOTYPE])
    sd=np.array([meta["global_sd"][k] for k in PHENOTYPE])
    ez=(v-mean)/sd; ep=(ez-center)@V[:,:2]
    # Check membership against the screened native cohort in private; report
    # counts only, no newly linked record IDs or cell locations/medians.
    ids=pd.read_csv(a.source,usecols=["obs_id"],dtype={"obs_id":str}).obs_id
    eligible_ids=set(ids.loc[d.index])
    eligible_n=sum(o in eligible_ids for o in old.obs_id)
    # Fixed projection with 40x40 broad count bins; protect no per-cell coordinates.
    # Show full observed range; no selected points discarded.
    edges=[np.linspace(P[:,k].min()-1e-9,P[:,k].max()+1e-9,41) for k in range(2)]
    hist=np.histogram2d(P[:,0],P[:,1],bins=edges)[0].astype(int)
    assert hist.sum()==7117
    examples=[]
    for k,credit in enumerate(rights["photographs"]):
        assert str(credit["photo_id"])==old.photo_id.iloc[k]
        assert credit["source_page_license_verified"] and credit["verified_license"] in ("CC BY 4.0","CC0 1.0")
        examples.append(dict(label=chr(65+k),taxon=credit["taxon"],values=v[k].tolist(),
            z=ez[k].tolist(),pc=ep[k].tolist(),license=credit["verified_license"],
            credit=credit["source_display_name"],source_url=credit["source_page_url"]))
    out=dict(source=prov,n_cells=7117,n_taxa=63,n_cell_observations=153843,eligible_archived_observations_count=int(eligible_n),
        grain=1,axes=list(PHENOTYPE),cell_scale_mean=mean.tolist(),cell_scale_sd=sd.tolist(),
        variance_fraction=(val/val.sum()).tolist(),loadings=V.tolist(),x_edges=edges[0].tolist(),y_edges=edges[1].tolist(),
        counts=hist.T.tolist(),examples=examples,scope="PCA display only; equal-taxon fitted axes, cell-count density, head-level archived examples projected as references; no matched-pair or new inferential claim")
    a.out.mkdir(parents=True,exist_ok=True)
    (a.out/"morphospace_aggregate.json").write_text(json.dumps(out,indent=2)+"\n")
    print("MORPHOSPACE_META="+json.dumps({k:v for k,v in out.items() if k!="counts"}))
    print("PASS authenticated source, 7117 cells, 3 archived head projections, photo credit manifest")
if __name__=="__main__":main()
