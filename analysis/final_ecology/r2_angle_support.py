"""Diagnose support changes in angle gradient; fixed historical taxa and cells.
This is a sample-composition decomposition required by original-target request,
not a new primary family or search for significant conditions.
"""
import argparse,json
from pathlib import Path
import numpy as np,pandas as pd
from analysis.v5 import part1_v143_v18_regional_covariance as M
from final_bridge import read_final,S1,FIELDS
from r2_traitwise import CLIM,fit

def main(source,receipt,new,out):
    full,_=M.load_source(source,receipt,M.EXTRA)
    assert (len(full),full.accepted_key.nunique())==(157822,242)
    c,_=M.geo_aggregate(full,1,M.EXTRA)
    assert (c.accepted_key.nunique(),len(c),int(c.n_photos.sum()))==(63,7117,153843)
    keys=["accepted_key","_latcell","_loncell"]
    legacy_cells=pd.MultiIndex.from_frame(c[keys])
    assert legacy_cells.is_unique
    col=S1[0];fcol=FIELDS[0]
    raw=pd.read_csv(source,usecols=["obs_id","accepted_key","taxon_name","latitude","longitude",
        *CLIM,col,col+"__eligible"],dtype={"obs_id":str},low_memory=False)
    assert len(raw)==313350 and raw.obs_id.is_unique
    latest=read_final(new).set_index("obs_id")
    v=raw.obs_id.map(latest[fcol])
    base=np.isfinite(raw[list(CLIM)+["latitude","longitude"]].to_numpy(float)).all(axis=1)
    base &= raw.latitude.between(-90,90).to_numpy()&raw.longitude.between(-180,180).to_numpy()
    old=base&raw[col].between(0,180)&raw[col+"__eligible"].fillna(False).eq(True)
    new=base&v.between(0,180)
    np.testing.assert_array_equal(old.to_numpy(),new.to_numpy())
    np.testing.assert_allclose(raw.loc[old,col],v.loc[new],atol=1e-10,rtol=0)
    assert int(new.sum())==170066
    cols=["accepted_key","latitude","longitude",*CLIM,col]
    final=raw.loc[new,cols].copy();final[col]=v.loc[new]
    final["_latcell"]=np.floor(final.latitude+90).astype(int)
    final["_loncell"]=np.floor(final.longitude+180).astype(int)
    fixed_cells=final.loc[pd.MultiIndex.from_frame(final[keys]).isin(legacy_cells),cols]
    fixed_taxa=final.loc[final.accepted_key.isin(c.accepted_key.unique()),cols]
    mp0=pd.read_csv(M.S.MAP);mp=dict(zip(mp0.species,mp0.scheme+":"+mp0.section))
    out.mkdir(parents=True,exist_ok=False)
    rows=[];diags=[]
    for label,f,exp in (("fixed_original_cells",fixed_cells,(63,7117)),
                        ("fixed_original_taxa",fixed_taxa,(63,None))):
        r,diag=fit(f,col,0,raw,mp,label)
        assert r[0]["taxa"]==exp[0]
        if exp[1] is not None:assert r[0]["cells"]==exp[1]
        rows.extend(r);diags.append(diag)
        print(label,json.dumps(r),flush=True)
    pd.DataFrame(rows).to_csv(out/"angle_support_diagnostic.csv",index=False)
    pd.DataFrame(diags).to_csv(out/"diagnostics.csv",index=False)
    print("PASS fixed support data; all five climate coefficients reported per scope")
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("source","receipt","new","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();main(a.source,a.receipt,a.new,a.out)
