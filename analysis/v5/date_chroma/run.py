"""Run both analyses, audit results and publish only aggregates."""
import hashlib
import json
import os
from pathlib import Path
import numpy as np
import pandas as pd
from .source import load_frame
from .analyze import AX, SP, main

PRIVATE = Path("work/submission/private")
OUTPUT = Path("date_full_aggregates")


def check(folder, receipt):
    def table(name):
        t = pd.read_csv(folder / (name + ".csv"))
        assert {"obs_id", "user_id", "photo_id", "latitude", "longitude",
                "block", "observed_on", "date"}.isdisjoint(t.columns)
        assert len(t)
        return t

    f = table("native_flow")
    a = table("native_taxa")
    n = table("native_summary")
    s = table("scores")
    u = table("shifts")
    d = table("design")
    c = table("calibration")
    flow = f[f["sample"].eq("joint")]
    assert flow["sum"].sum() == receipt["part1_dated"]
    v = s.query("sample=='joint' and subset=='all' and model=='analog'")
    assert len(v) == 6 and v[v.test!="transfer"].n.sum() == receipt["part2_dated"]
    assert len(d) == 30
    assert (a.n >= 40).all() and (a.blocks >= 5).all()
    for t in [s, a]:
        np.testing.assert_allclose(t.gap, t.timing-t.chroma, atol=1e-8)
        np.testing.assert_allclose(t.timing, 100*(1-t.loss1_date/t.loss0_date), atol=1e-8)
        np.testing.assert_allclose(t.chroma, 100*(1-t.loss1_C/t.loss0_C), atol=1e-8)
    for metric in ["timing","chroma"]:
        np.testing.assert_allclose(u[metric+"_total"],u[metric+"_mean_pp"]+u[metric+"_within_pp"],atol=1e-8)
    np.testing.assert_allclose(u.C_pred, u.C_level_pred-u.C_level_train, atol=1e-8)
    np.testing.assert_allclose(c[c.synthetic_slope_sd==0].chroma_skill.to_numpy(),v.chroma,atol=1e-8)
    for row in n.itertuples():
        t = a[(a["sample"]==row.sample) & (a.model==row.model)]
        if row.group == "nonfocal":
            t = t[~t.focal]
        assert (len(t), t.n.sum(), (t.gap>0).sum()) == (row.taxa,row.n,row.gap_pos)
        np.testing.assert_allclose(np.median(t.gap), row.gap_med, atol=1e-8)
    print(n.query("sample=='joint' and model=='analog'").to_string(index=False))
    print(v[["species","test","n","timing","chroma","gap"]].to_string(index=False))


def run():
    x, receipt = load_frame()
    for var in ("AZAMI_METADATA_KEY","AZAMI_MEASUREMENTS_KEY"):
        os.environ.pop(var, None)
    print("Verified cohort totals", receipt, flush=True)
    columns = AX + ["latitude","longitude","taxon_name","user_id","date","native_primary","joint_valid","chroma"]
    focus = x.loc[x.joint_valid & x.taxon_name.isin(SP), columns]
    focus.to_pickle(PRIVATE/"focal.pkl")
    main(x,OUTPUT)
    check(OUTPUT, receipt)
    receipt.update(status="COMPLETE",commit=os.environ.get("GITHUB_SHA","local"),
                   tables={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in OUTPUT.glob("*.csv")})
    (OUTPUT/"receipt.json").write_text(json.dumps(receipt,indent=2,default=int)+"\n")


if __name__=="__main__":
    run()
