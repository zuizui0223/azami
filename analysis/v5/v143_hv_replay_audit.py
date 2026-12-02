"""V14.3 primary R hypervolume replay; original numerical settings unchanged."""
import csv,hashlib,json,shutil,zipfile,io
from pathlib import Path
import numpy as np
import pandas as pd
ROOT=Path("work/submission")
OUT=Path("work/v143_hv_replay_receipt")
TEMP=Path("work/v143_hv_private")
REFERENCE=Path("work/v143_hv_reference.zip")
EXPECTED="0966054331a64d90c85ba92ce7dc3fa6b226c7939e2a1638f5be9405beddaddd"
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def prepare():
    p=ROOT/"private/r_hypervolume_inputs.csv"
    TEMP.mkdir(parents=True,exist_ok=True)
    target=TEMP/"r_hypervolume_inputs.csv"
    expected={"x1","x2","x3","x4","x5","species","space","design","group"}
    counts={}
    with p.open(newline="") as fi,target.open("w",newline="") as fo:
        reader=csv.DictReader(fi)
        assert set(reader.fieldnames)==expected
        w=csv.DictWriter(fo,fieldnames=reader.fieldnames)
        w.writeheader()
        for row in reader:
            space,design=row["space"],row["design"]
            if (space,design) not in {("trait","native_novel"),("climate_raw","native_all")}:continue
            k=3 if space=="trait" else 5
            assert np.isfinite([float(row[f"x{i}"]) for i in range(1,k+1)]).all()
            assert all(row[f"x{i}"]=="" for i in range(k+1,6))
            key=(row["species"],space,row["group"])
            counts[key]=counts.get(key,0)+1
            w.writerow(row)
    assert counts=={("Cirsium arvense","trait","native"):1366,("Cirsium arvense","trait","novel"):30,
        ("Cirsium vulgare","trait","native"):1113,("Cirsium vulgare","trait","novel"):190,
        ("Cirsium arvense","climate_raw","native"):1366,("Cirsium arvense","climate_raw","introduced"):860,
        ("Cirsium vulgare","climate_raw","native"):1113,("Cirsium vulgare","climate_raw","introduced"):1139}
    shutil.rmtree(ROOT/"private")
    (ROOT/"private").mkdir()
    shutil.move(target,p)
    assert list((ROOT/"private").iterdir())==[p]
    print("Primary numeric inputs validated; transient source records removed.")
def compare():
    assert sha(REFERENCE)==EXPECTED
    with zipfile.ZipFile(REFERENCE) as z:
        a=pd.read_csv(io.BytesIO(z.read("comparisons.csv")))
    folder=ROOT/"part2_r_hypervolume"
    b=pd.read_csv(folder/"comparisons.csv")
    keys=["species","space","design","scenario"]
    a=a.sort_values(keys).reset_index(drop=True)
    b=b.sort_values(keys).reset_index(drop=True)
    assert len(a)==len(b)==4
    pd.testing.assert_frame_equal(a,b,check_dtype=False,rtol=1e-8,atol=1e-10)
    num=a.select_dtypes(include=[np.number]).columns
    diff=float(np.max(np.abs(a[num].to_numpy(float)-b[num].to_numpy(float))))
    OUT.mkdir(parents=True,exist_ok=True)
    shutil.copyfile(folder/"comparisons.csv",OUT/"primary_replay.csv")
    shutil.copyfile(folder/"session_info.txt",OUT/"session_info.txt")
    (OUT/"receipt.json").write_text(json.dumps({"status":"PRIMARY_HYPERVOLUME_REPLAY_VERIFIED",
        "source_commit":"00f0c29b1d8496701ad6168cfa6e130fdaeb0efb",
        "reference_artifact":15248972769,"reference_sha256":EXPECTED,
        "rows":4,"max_absolute_difference":diff,
        "private_processed_input_sha256":sha(ROOT/"private/r_hypervolume_inputs.csv"),
        "scope":"Four original primary Gaussian hypervolume point estimates and set operations from prepared standardized cell matrices. No new bootstrap refits. The 796 archived bootstrap draws have been checked separately. No original records, processed matrices or modeled point clouds exported."},indent=2)+"\n")
    for name in ["v143_hv_primary_replay.R","v143_hv_replay_audit.py"]:
        shutil.copyfile(Path("analysis/v5")/name,OUT/name)
    print("All four original primary hypervolume comparisons reproduced.")
if __name__=="__main__":
    import sys
    {"prepare":prepare,"compare":compare}[sys.argv[1]]()
