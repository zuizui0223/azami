"""Fixed descriptive support audit for 0.5/1/2/5 degree angular grains.
No phenotype value is used after the historical common-source QC screen.
No ecological regression, P value, bootstrap, scale selection or observer split.
"""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v4.s1_climate_trait_hypervolume import MIN_PHOTOS,MIN_CELLS,CLIMATE

AXES=CLIMATE+("chelsa_bio04","chelsa_bio15")
GRAINS=(0.5,1,2,5)
KEYS=["accepted_key","iy","ix"]
EXPECTED={1:(63,7117,153843),5:(31,814,132998)}

def grid(frame,deg):
    d=frame.copy()
    d["iy"]=np.floor((d.latitude+90)/deg).astype(int)
    d["ix"]=np.floor((d.longitude+180)/deg).astype(int)
    return d

def qualified(d):
    c=d.groupby(KEYS,sort=True).size().rename("n").reset_index()
    s=c.groupby("accepted_key").n.agg(["size","sum"])
    return set(s.index[(s["size"]>=MIN_CELLS)&(s["sum"]>=MIN_PHOTOS)])

def reference_sd(f):
    x=f[list(AXES)].to_numpy(float)
    w=f.accepted_key.map(1/f.groupby("accepted_key").size()).to_numpy(float)
    w/=w.sum()
    mu=w@x
    sd=np.sqrt(w@((x-mu)**2))
    assert (sd>0).all() and np.isfinite(sd).all()
    return sd

def summarize(d,deg,scope,sd):
    d=d.copy()
    g=d.groupby(KEYS,sort=True)
    counts=g.size().rename("n")
    med=g[list(AXES)].transform("median")
    err=((d[list(AXES)].to_numpy(float)-med.to_numpy(float))/sd)**2
    sq=pd.DataFrame(err,columns=AXES,index=d.index)
    for k in KEYS:sq[k]=d[k]
    # Average squared deviations within observed cells, then cells equally
    # within taxon, then taxa equally. No imputation of unobserved climates.
    percell=sq.groupby(KEYS,sort=True)[list(AXES)].mean()
    assert percell.index.equals(counts.index)
    ax=percell.groupby(level=0).mean().mean().to_numpy()
    mult=percell.loc[counts>=2]
    non_single=(mult.groupby(level=0).mean().mean().to_numpy() if len(mult)
                else np.full(len(AXES),np.nan))
    assert np.isfinite(ax).all() and (ax>=0).all()
    r=dict(grain_deg=deg,scope=scope,taxa=int(d.accepted_key.nunique()),regions=len(counts),
           records=len(d),median_records=float(counts.median()),q25_records=float(counts.quantile(.25)),
           q75_records=float(counts.quantile(.75)),singleton_regions=int((counts==1).sum()),
           singleton_fraction=float((counts==1).mean()),regions_ge5_fraction=float((counts>=5).mean()),
           climate_rms=float(np.sqrt(ax.mean())),
           climate_rms_nonsingle=float(np.sqrt(non_single.mean())))
    axes=[dict(grain_deg=deg,scope=scope,axis=name,climate_rms=float(np.sqrt(v)),
               climate_rms_nonsingle=float(np.sqrt(v2))) for name,v,v2 in zip(AXES,ax,non_single,strict=True)]
    return r,axes

def selftest():
    f=pd.DataFrame(dict(accepted_key=[1,1,1,2,2,2],latitude=[0.1,.2,1.2,0.1,.2,1.2],
        longitude=[.1,.2,1.2,.1,.2,1.2],**{k:[0.,2.,5.,0.,2.,5.] for k in AXES}))
    d=grid(f,1)
    r,_=summarize(d,1,"test",np.ones(5))
    assert (r["taxa"],r["regions"],r["records"],r["singleton_regions"])==(2,4,6,2)
    np.testing.assert_allclose(r["climate_rms"],np.sqrt(.5))
    np.testing.assert_allclose(r["climate_rms_nonsingle"],1.)
    g=grid(f,5)
    r,_=summarize(g,5,"test",np.ones(5))
    np.testing.assert_allclose(r["climate_rms"],np.sqrt(13/3))
    assert not qualified(d)
    print("PASS angular grid, exact climate representation RMS, singleton diagnostic",flush=True)

def evaluate(frame,out):
    selftest()
    # Remove phenotype, observer and record identifiers before this audit.
    f=frame[["accepted_key","latitude","longitude",*AXES]].copy()
    assert (len(f),f.accepted_key.nunique())==(157822,242)
    assert np.isfinite(f[["latitude","longitude",*AXES]].to_numpy(float)).all()
    sd=reference_sd(f)
    grids={d:grid(f,d) for d in GRAINS}
    rosters={d:qualified(g) for d,g in grids.items()}
    common=set.intersection(*rosters.values())
    assert common
    rows=[];axes=[]
    for d,g in grids.items():
        for scope,q in (("eligible",rosters[d]),("common_all_four",common)):
            sub=g.loc[g.accepted_key.isin(q)]
            r,ar=summarize(sub,d,scope,sd)
            if scope=="eligible" and d in EXPECTED:
                assert (r["taxa"],r["regions"],r["records"])==EXPECTED[d]
            rows.append(r);axes.extend(ar)
    out=Path(out);out.mkdir(parents=True,exist_ok=False)
    assert len(rows)==8 and len(axes)==40
    for name,table in (("grain_support.csv",rows),("climate_axes.csv",axes)):
        pd.DataFrame(table).to_csv(out/name,index=False)
    receipt=dict(status="GRAIN_SUPPORT_AUDIT_COMPLETE",source_records=len(f),source_taxa=int(f.accepted_key.nunique()),
        grains=list(GRAINS),minimum_records=MIN_PHOTOS,minimum_occupied_cells=MIN_CELLS,common_taxa=len(common),
        common_records=int(f.accepted_key.isin(common).sum()),support_rows=len(rows),axis_rows=len(axes),
        climate_rms="RMS deviations of observed climate values from their taxon-cell median in fixed taxon-equal raw climate SD units; equally average squared error over records within cell, cells within taxon, taxa and axes. Separate nonsingleton diagnostic.",
        caveat="Sampled locations only; singletons have zero empirical dispersion, not proven homogeneous climate. Eligible rosters vary; common roster uses identical records. Angular cell areas vary with latitude. No trait values after common QC, observer data, regression or inferential test. No unique optimal grain selected.")
    (out/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print("GRAIN_SUPPORT_BEGIN\n"+pd.DataFrame(rows).to_csv(index=False,float_format="%.10g")+"GRAIN_SUPPORT_END",flush=True)
    print("GRAIN_AXES_BEGIN\n"+pd.DataFrame(axes).to_csv(index=False,float_format="%.10g")+"GRAIN_AXES_END",flush=True)
    print("GRAIN_RECEIPT",json.dumps(receipt),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true",required=True)
    p.parse_args();selftest()
