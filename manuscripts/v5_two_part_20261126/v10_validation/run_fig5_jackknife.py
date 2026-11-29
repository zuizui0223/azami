"""Restore the frozen matched fit and export only aggregate geographic sensitivity results.

Run with the azami repository on PYTHONPATH. A local environment that has
restored the observer-balanced wild climate frame may supply --wild as a
trusted private .pkl file; .csv[.gz] and .parquet inputs are also accepted.
The optional frozen tables are the original part2_matched_continuous CSVs.
"""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v5.part2_matched_continuous import AXES, load_three_axis
from fig5_dyadic_sensitivity import analyse_frame, write_results

def read_wild(path):
    if path.suffix==".pkl":
        return pd.read_pickle(path)
    if path.suffix==".parquet":
        return pd.read_parquet(path)
    return pd.read_csv(path,dtype={"obs_id":str},low_memory=False)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for flag in ("wild","measured","output"):
        parser.add_argument("--"+flag,type=Path,required=True)
    parser.add_argument("--frozen-tables",type=Path)
    args=parser.parse_args()
    wild=read_wild(args.wild)
    assert len(wild)==144178 and wild.obs_id.is_unique
    measured=load_three_axis(args.measured)
    frame=wild.drop(columns=[c for c in measured if c!="obs_id"],errors="ignore").merge(
        measured,on="obs_id",how="left",validate="one_to_one")
    rows,grids,contrasts=[],[],[]
    for sp,data in frame.groupby("taxon_name"):
        rows.extend(analyse_frame(sp,data.dropna(subset=list(AXES)),curve_rows=grids,contrast_rows=contrasts))
    result=write_results(rows,args.output)
    grid=pd.DataFrame(grids)
    fixed=pd.DataFrame(contrasts)
    assert len(grid)==202 and len(fixed)==18 and (result.failed_deletions==0).all()
    if args.frozen_tables:
        orig=pd.read_csv(args.frozen_tables/"coefficients.csv")
        join=result.merge(orig[["species","trait","term","beta","lower","upper","se","holm12"]],
                         on=["species","trait","term"],suffixes=("","_original"),validate="one_to_one")
        np.testing.assert_allclose(join.beta,join.beta_original,atol=1e-8,rtol=0)
        join.to_csv(args.output/"fig5a_jackknife_vs_original.csv",index=False)
        old=pd.read_csv(args.frozen_tables/"curves.csv").query("trait=='chroma'").sort_values(["species","value"])
        new=grid.sort_values(["species","value"])
        for a,b in (("value","value"),("native_z","native_z"),("relative_density","ratio"),
                    ("lower","original_lower"),("upper","original_upper")):
            np.testing.assert_allclose(old[a],new[b],rtol=0,atol=2e-12)
    grid.to_csv(args.output/"fig5a_chroma_jackknife_grid.csv",index=False)
    fixed.to_csv(args.output/"fig5a_chroma_jackknife_contrasts.csv",index=False)

if __name__=="__main__":
    main()
