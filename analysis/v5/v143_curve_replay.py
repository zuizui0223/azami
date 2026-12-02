"""Recompute adopted conditional estimates and curves from numeric matrices alone."""
from pathlib import Path
import sys,json,hashlib,zipfile,io,shutil
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests
from analysis.v5 import phenotype_continuous_enrichment as n
sys.path.insert(0,"manuscripts/v5_two_part_20261126/v10_validation")
import fig5_dyadic_sensitivity as j
PRIVATE=Path("work/v143_curve_private")
OUT=Path("work/v143_curve_receipt")
REF=Path("manuscripts/v5_two_part_20261126/v10_validation")
SPECIES=("Cirsium arvense","Cirsium vulgare")
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(sp,label):
    with np.load(PRIVATE/(sp.split()[-1]+"_"+label+".npz"),allow_pickle=False) as f:a={k:f[k] for k in f.files}
    keys={"f","p","y","w","gn","gi","center","scale","qq"}
    assert set(a)==(keys if label=="range" else keys|{"old"})
    assert all(v.dtype.kind in "fiu" and np.isfinite(v).all() for v in a.values())
    d={k:a[k] for k in ("f","p","y","w")};d["blocks"]=a["gn"]
    return a,d
def compare(name,ref,new,keys,cols=None):
    if cols is not None:ref=ref[cols];new=new[cols]
    else:assert set(ref.columns)==set(new.columns)
    a=ref.sort_values(keys).reset_index(drop=True)
    b=new[a.columns].sort_values(keys).reset_index(drop=True)
    assert len(a)==len(b)
    pd.testing.assert_frame_equal(a,b,check_dtype=False,rtol=1e-7,atol=1e-9)
    for c in ("p_score","holm_all24","holm_definition12"):
        if c in a:np.testing.assert_array_equal(a[c].to_numpy(),b[c].to_numpy())
    num=a.select_dtypes(include=[np.number]).columns
    diff=float(np.nanmax(np.abs(a[num].to_numpy(float)-b[num].to_numpy(float))))
    b.to_csv(OUT/(name+".csv"),index=False)
    return {"file":name+".csv","rows":len(b),"max_absolute_difference":diff}
def main():
    OUT.mkdir(parents=True,exist_ok=True)
    rr=[];grids=[];contrasts=[];coef=[];curves=[]
    for sp in SPECIES:
        a,d=read(sp,"range")
        rr.extend(j.analyse_species(sp,d,a["gn"],a["gi"],(a["center"][0],a["scale"][0],a["qq"][0],grids,contrasts)))
        for label in ("native_core95","density_surplus"):
            a,d=read(sp,label);assert np.array_equal(a["gn"],a["gi"])
            beta,cov,crit,rows=n.inference(d)
            meta=dict(species=sp,definition=label,pairs=len(a["gn"]),regions=len(np.unique(a["gn"])))
            for row in rows:
                k=n.NAMES.index(row["trait"]);idx=k+3*(row["term"]=="quadratic")
                coef.append(dict(**meta,old_rank_coefficient=float(a["old"][idx]),
                    native_center=float(a["center"][k]),native_sd=float(a["scale"][k]),**row))
            for k,trait in enumerate(n.NAMES):
                for value in n.curve_grid(a["qq"],k):
                    curves.append(dict(**meta,trait=trait,value=float(value),native_z=float((value-a["center"][k])/a["scale"][k]),
                        **n.relative_curve(value,k,a["center"],a["scale"],beta,cov,crit)))
    range_result=j.write_results(rr,OUT)
    assert (range_result.failed_deletions==0).all()
    ref_range=pd.read_csv(REF/"fig5a_jackknife_vs_original.csv")
    ref_grid=pd.read_csv(REF/"fig5a_chroma_jackknife_grid.csv")
    ref_contrast=pd.read_csv(REF/"fig5a_chroma_jackknife_contrasts.csv")
    summary=[compare("range_coefficients",ref_range,range_result,["species","trait","term"],list(range_result.columns)),
             compare("range_chroma_curves",ref_grid,pd.DataFrame(grids),["species","value"]),
             compare("range_fixed_contrasts",ref_contrast,pd.DataFrame(contrasts),["species","numerator_percentile","denominator_percentile"])]
    c=pd.DataFrame(coef)
    assert len(c)==24
    c["holm_all24"]=multipletests(c.p_score.fillna(1),method="holm")[1]
    c["holm_definition12"]=c.groupby("definition").p_score.transform(lambda v:multipletests(v.fillna(1),method="holm")[1])
    archive=Path("work/v143_curve_reference.zip")
    assert sha(archive)=="4e82494de32ca775f24c5b443430cc3916f50cafdb73a3f622b062b032428bcd"
    with zipfile.ZipFile(archive) as z:
        rc=pd.read_csv(io.BytesIO(z.read("continuous_coefficients.csv")))
        rg=pd.read_csv(io.BytesIO(z.read("curves.csv")))
    summary.extend([compare("novelty_coefficients",rc,c,["species","definition","trait","term"]),
                    compare("novelty_curves",rg,pd.DataFrame(curves),["species","definition","trait","value"])])
    (OUT/"receipt.json").write_text(json.dumps(dict(status="CONDITIONAL_CURVE_REPLAY_VERIFIED",tables=summary,
        source_commit="00f0c29b1d8496701ad6168cfa6e130fdaeb0efb",
        novelty_reference_artifact=15177324704,novelty_reference_sha256=sha(archive),
        input_hashes={p.name:sha(p) for p in sorted(PRIVATE.glob("*.npz"))},
        scope="Refits fixed matched pair models, regional deletion jackknife and exact novelty score sign reversals. Does not independently reconstruct image measurements. No raw or processed numeric inputs released."),indent=2)+"\n")
    for name in ["v143_curve_prepare.py","v143_curve_replay.py"]:shutil.copyfile(Path("analysis/v5")/name,OUT/name)
    print("All five frozen conditional result tables verified.",flush=True)
if __name__=="__main__":main()
