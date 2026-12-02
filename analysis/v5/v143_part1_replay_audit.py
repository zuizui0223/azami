"""Compare all seven frozen Part I outputs; export only aggregate audit and code."""
import argparse,hashlib,json,platform,shutil
from pathlib import Path
import numpy as np
import pandas as pd
import scipy,statsmodels
from analysis.v5.v143_part1_processed_inputs import read_processed
EXPECTED={
 "v5_cross_analogue_seasonal.csv":2,
 "v5_within_analogue_seasonal.csv":2,
 "v5_signed_pairs_seasonal.csv":120,
 "v5_seasonal_collinearity.csv":40,
 "v5_cross_analogue_matched3.csv":2,
 "v5_within_analogue_matched3.csv":2,
 "v5_signed_pairs_matched3.csv":72,
}
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    p=argparse.ArgumentParser()
    p.add_argument("--input",type=Path,required=True)
    p.add_argument("--replay",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    ref=Path("analysis/v5/results/native_seasonality")
    a.output.mkdir(parents=True,exist_ok=True)
    assert set(p.name for p in a.replay.glob("*.csv"))==set(EXPECTED)
    rows=[]
    for name,n in EXPECTED.items():
        x,y=pd.read_csv(ref/name),pd.read_csv(a.replay/name)
        assert len(x)==len(y)==n
        pd.testing.assert_frame_equal(x,y,check_dtype=False,rtol=1e-8,atol=1e-10)
        for c in ("p","holm"):
            if c in x:np.testing.assert_array_equal(x[c],y[c])
        numeric=x.select_dtypes(include=[np.number]).columns
        delta=np.max(np.abs(x[numeric].to_numpy(float)-y[numeric].to_numpy(float)))
        rows.append({"file":name,"rows":n,"max_absolute_difference":float(delta),
                     "reference_sha256":sha(ref/name),"replay_sha256":sha(a.replay/name),
                     "exact_p_and_holm":True if "p" in x else None,"status":"matched"})
        shutil.copyfile(a.replay/name,a.output/name)
    cohorts=[]
    for deg in (1,5):
        f=a.input/f"grain_{deg}.npz"
        taxa,n,ns=read_processed(f,deg)
        cohorts.append({"degrees":deg,"taxa":len(taxa),"cells":n,"source_eligible":ns,
                        "private_npz_sha256":sha(f)})
    pd.DataFrame(rows).to_csv(a.output/"comparison_receipt.csv",index=False)
    (a.output/"receipt.json").write_text(json.dumps({
        "status":"PROCESSED_INPUT_REPLAY_VERIFIED","scientific_source_commit":"00f0c29b1d8496701ad6168cfa6e130fdaeb0efb",
        "tables":rows,"cohorts":cohorts,"total_rows":sum(EXPECTED.values()),
        "tolerances":{"rtol":1e-8,"atol":1e-10,"p_and_holm_exact":True},
        "versions":{"python":platform.python_version(),"numpy":np.__version__,"pandas":pd.__version__,"scipy":scipy.__version__,"statsmodels":statsmodels.__version__},
        "scope":"Recomputed original rarefaction, permutations and taxon bootstrap from ordered standardized cell inputs. Does not independently validate original image measurement, geography, climate extraction or scaling. No source or processed cell records released. Rights clearance pending."},indent=2)+"\n")
    shutil.copyfile(Path("work/v143_part1_source_receipt.json"),a.output/"source_recovery.json")
    for name in ["v143_part1_processed_inputs.py","v143_part1_replay_kernel.py","v143_part1_replay_audit.py","v143_part1_restore_native.py"]:
        shutil.copyfile(Path("analysis/v5")/name,a.output/name)
    print(f"Verified {len(rows)} tables, {sum(EXPECTED.values())} rows. All permutation p values and Holm corrections equal.")
if __name__=="__main__":main()
