"""Read-only audit of original climate-blind atlas artifacts, no source refit.
Usage: python -m analysis.v5.verify_part2_climate_blind_spatial_atlas ZIP SHA256
"""
import hashlib,io,json,sys,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from PIL import Image

COUNTS={"Cirsium arvense":(45875,40577),"Cirsium vulgare":(30560,44077)}
RANGES=("native","introduced")
MODES=("observer","block_and_observer")
METRICS=("marginal_brier","joint_brier","mean_mse")
NAMES=["mean_angle","mean_chroma","mean_outline","trace","joint_frequency_TV_to_native","observer_half_TV"]+[t+"_"+k for t in ("angle","chroma","outline") for k in ("low","middle","high")]
FORBIDDEN={"latitude","longitude","lat","lon","obs_id","user_id","cell","block","observer"}

def verify(path,digest):
    sha=hashlib.sha256(Path(path).read_bytes()).hexdigest()
    assert sha==digest.removeprefix("sha256:"),"DIGEST_MISMATCH"
    with zipfile.ZipFile(path) as z:
        assert z.testzip() is None
        assert sorted(z.namelist())==["coverage.csv","field_summary.csv","frequency_fields.png","mean_variation_fields.png","receipt.json","reference.csv","validation.csv"]
        rec=json.loads(z.read("receipt.json"))
        cov,val,summ,ref=[pd.read_csv(io.BytesIO(z.read(n+".csv"))) for n in ("coverage","validation","field_summary","reference")]
        figures={}
        for n in ("frequency_fields.png","mean_variation_fields.png"):
            with Image.open(io.BytesIO(z.read(n))) as im:
                assert im.format=="PNG" and min(im.size)>700
                figures[n]=im.size
                im.verify()
    sp=rec["species"]
    assert rec["status"]=="COMPLETE" and rec["climate_predictors"] is False and rec["aggregate_only"] is True
    assert (rec["native"],rec["introduced"])==COUNTS[sp]
    for k,v in dict(support_km=900,display_grain_degrees=5,min_tile_users=20,min_half_users=8,min_cells=3).items():assert rec[k]==v
    for f,keys in ((cov,["range_state","TDWG1"]),(val,["range_state","validation","metric"]),(summ,["range_state","metric"]),(ref,["trait"])):
        assert set(f.species)=={sp} and not f.duplicated(keys).any() and not FORBIDDEN&set(f.columns)
    assert set(cov.range_state)==set(RANGES) and set(ref.trait)=={"angle","chroma","outline"}
    assert len(val)==12 and len(summ)==30 and len(ref)==3
    assert (cov.tiles_mapped<=cov.tiles_total).all()
    assert (cov.block_validation_tiles<=cov.observer_validation_tiles).all()
    assert (cov.observer_validation_tiles==cov.tiles_mapped).all()
    assert (cov.records_in_mapped_tiles<=cov.records_total).all()
    assert (cov.records_in_mapped_tiles>=20*cov.tiles_mapped).all()
    assert cov.tiles_mapped.sum()==rec["displayed_tiles"]
    np.testing.assert_allclose(ref[["native_low","native_middle","native_high"]].sum(1),1,atol=1e-10)
    assert (ref.low_q20_z<=ref.high_q80_z).all() and (ref.native_reference_sd>0).all()
    for rg,n in zip(RANGES,COUNTS[sp]):
        c=cov[cov.range_state==rg];s=summ[summ.range_state==rg].set_index("metric");v=val[val.range_state==rg]
        assert int(c.records_total.sum())==n
        assert set(s.index)==set(NAMES) and (s.tiles==c.tiles_mapped.sum()).all()
        if c.tiles_mapped.sum()>0:
            assert np.isfinite(s[["mean","q10","median","q90"]].to_numpy()).all()
            assert (s.q10<=s["median"]).all() and (s["median"]<=s.q90).all()
            for t in ("angle","chroma","outline"):
                a=s.loc[[t+"_low",t+"_middle",t+"_high"]]
                np.testing.assert_allclose(a["mean"].sum(),1,atol=1e-10)
                assert (a[["mean","q10","median","q90"]].to_numpy()>=-1e-12).all()
                assert (a[["mean","q10","median","q90"]].to_numpy()<=1+1e-12).all()
        for mode,cn in zip(MODES,("observer_validation_tiles","block_validation_tiles")):
            a=v[v.validation==mode]
            assert set(a.metric)==set(METRICS) and (a.tiles==c[cn].sum()).all()
            assert a.blocks.nunique()==1
            nb=int(a.blocks.iloc[0])
            assert nb<=a.tiles.iloc[0]
            expected="conditional_pointwise" if nb>=8 else ("descriptive_only" if nb else "insufficient_support")
            assert set(a.status)=={expected}
            if nb:
                assert np.isfinite(a[["baseline_loss","field_loss","gain"]].to_numpy()).all()
                np.testing.assert_allclose(a.gain,a.baseline_loss-a.field_loss,atol=1e-10)
                assert (a[["baseline_loss","field_loss"]].to_numpy()>=-1e-12).all()
            else:assert a[["baseline_loss","field_loss","gain"]].isna().all().all()
            assert np.isfinite(a[["lo","hi"]].to_numpy()).all()==(nb>=8)
            if nb>=8:assert (a.lo<=a.hi).all()
    return {"species":sp,"sha256":sha,"members":7,"figures":figures,"tiles":int(cov.tiles_mapped.sum()),
            "validation_rows":len(val),"field_summary_rows":len(summ),"reference_rows":len(ref)}

if __name__=="__main__":
    print(json.dumps(verify(sys.argv[1],sys.argv[2]),indent=2))
