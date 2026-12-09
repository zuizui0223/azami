"""Ordered numeric cell inputs for V14.3 Part I. Private preparation; no cell arrays exported."""
from pathlib import Path
import hashlib
import numpy as np
EXPECTED={1:(63,7117),5:(31,814)}
KEYS={"degrees","source_eligible_count","offsets","sector","x","y"}
EXTRA=("chelsa_bio04","chelsa_bio15")

def read_processed(path,deg,width=5):
    if deg not in EXPECTED or width not in (3,5):
        raise ValueError("Unexpected analysis grain or width")
    k,n=EXPECTED[deg]
    with np.load(path,allow_pickle=False) as f:
        if set(f.files)!=KEYS: raise ValueError("Unexpected input fields")
        a={name:f[name] for name in KEYS}
    if any(v.dtype.kind not in "fiu" for v in a.values()):
        raise ValueError("Non-numeric input")
    if a["degrees"].shape!=() or int(a["degrees"])!=deg or a["source_eligible_count"].shape!=() or int(a["source_eligible_count"])!=157822:
        raise ValueError("Original cohort drift")
    o,s,x,y=(a[v] for v in ("offsets","sector","x","y"))
    if o.dtype.kind not in "iu" or s.dtype.kind not in "iu" or o.shape!=(k+1,) or s.shape!=(k,) or o[0]!=0 or o[-1]!=n or np.any(np.diff(o)<8) or not np.isin(s,[0,1,2]).all():
        raise ValueError("Taxon order or sector drift")
    if x.shape!=(n,5) or y.shape!=(n,3) or x.dtype!=np.float64 or y.dtype!=np.float64 or not np.isfinite(x).all() or not np.isfinite(y).all():
        raise ValueError("Numeric matrix drift")
    taxa=[{"taxon":str(i),"sector":int(s[i]),"x":x[o[i]:o[i+1],:width].copy(),
           "y":y[o[i]:o[i+1]].copy()} for i in range(k)]
    return taxa,n,int(a["source_eligible_count"])

def prepare(decoded,output):
    from analysis.v4.s1_climate_trait_hypervolume import load_source
    decoded=Path(decoded)
    df,_=load_source(decoded/"observations.csv.gz",decoded/"measurement_receipt.json",EXTRA)
    prepare_frame(df,output)

def prepare_frame(df,output,block_output=None):
    from analysis.v4.s1_climate_trait_hypervolume import geo_aggregate,standardise_cells
    from analysis.v4 import s1_h3_climate_analogue_alignment as h
    output=Path(output)
    if len(df)!=157822 or df.accepted_key.nunique()!=242: raise ValueError("Source eligible count drift")
    output.mkdir(parents=True,exist_ok=True)
    for deg,(k,n) in EXPECTED.items():
        cells,_=geo_aggregate(df,deg,EXTRA)
        z,_=standardise_cells(cells,EXTRA)
        taxa=h.eligible_taxa(z)
        if (len(taxa),len(cells))!=(k,n): raise ValueError("Qualified cohort drift")
        if int(cells.n_photos.sum())!={1:153843,5:132998}[deg]: raise ValueError("Qualified observation count drift")
        for t,(key,part) in zip(taxa,z.groupby("accepted_key",sort=True),strict=True):
            if t["taxon"]!=str(key):raise ValueError("Taxon ordering drift")
            t["x"]=np.column_stack([t["x"],part[["_z6","_z7"]].to_numpy()])
        offsets=np.r_[0,np.cumsum([len(t["x"]) for t in taxa])].astype(np.int64)
        path=output/f"grain_{deg}.npz"
        np.savez_compressed(path,degrees=np.int64(deg),source_eligible_count=np.int64(len(df)),
            offsets=offsets,sector=np.asarray([t["sector"] for t in taxa],np.int64),
            x=np.ascontiguousarray(np.vstack([t["x"] for t in taxa]),dtype=np.float64),
            y=np.ascontiguousarray(np.vstack([t["y"] for t in taxa]),dtype=np.float64))
        recovered,n_read,source=read_processed(path,deg)
        for a,b in zip(taxa,recovered,strict=True):
            assert a["sector"]==b["sector"]
            np.testing.assert_array_equal(a["x"],b["x"])
            np.testing.assert_array_equal(a["y"],b["y"])
        if block_output is not None:
            # Private sidecar only. Same group and cell order as the original NPZ.
            from analysis.v5.v143_part1_refined_workflow import geographic_blocks
            block_output=Path(block_output)
            block_output.mkdir(parents=True,exist_ok=True)
            coords=np.vstack([part[["latitude","longitude"]].to_numpy(float)
                              for _,part in z.groupby("accepted_key",sort=True)])
            blocks=geographic_blocks(coords)
            assert blocks.shape==(n,)
            np.savez_compressed(block_output/f"grain_{deg}_blocks.npz",
                blocks=blocks, matrix_sha256=np.array(hashlib.sha256(path.read_bytes()).hexdigest()))
        print(f"Grain {deg}: {k} taxa; {n} cells; numeric input round-trip verified")
if __name__=="__main__":
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument("--decoded",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    prepare(a.decoded,a.output)
