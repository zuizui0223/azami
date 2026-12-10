"""Read-only verification of a downloaded original PR224 aggregate ZIP.
Usage: python -m analysis.v5.verify_part2_frequency_composition ZIP SHA256
No protected source access, model fit, or scientific threshold change.
"""
import hashlib,io,json,sys,zipfile
from pathlib import Path
from itertools import product
import numpy as np
import pandas as pd

COUNTS={"Cirsium arvense":(45875,40577),"Cirsium vulgare":(30560,44077)}
RANGES=("native","introduced")
REFS=RANGES+("symmetric",)
MODELS=("constant","annual","monthly","joint","calendar")
CATS=("low","middle","high")
JOINT=list(product(CATS,repeat=3))
MARG=np.column_stack([[float(row[i]==k) for row in JOINT] for i in range(3) for k in CATS])
ENDPOINTS=tuple("joint_"+"_".join(x) for x in JOINT)+tuple(t+"_"+k for t in ("angle","chroma","outline") for k in CATS)+("mean_angle","mean_chroma","mean_outline")
COMPONENTS=("full_paired","common","support_difference","composition","residual_difference","native_residual","introduced_residual")
CONTRASTS=((0,1),(0,2),(0,3),(0,4),(4,2),(1,3))
SCORE_MODELS=MODELS+tuple(MODELS[i]+"_minus_"+MODELS[j] for i,j in CONTRASTS)
SCORE_NAMES=("joint_brier","marginal_brier")+ENDPOINTS[27:36]

def verify(path,sha):
    digest=hashlib.sha256(Path(path).read_bytes()).hexdigest()
    assert digest==sha.removeprefix("sha256:"),"ZIP_DIGEST_MISMATCH"
    members=("decomposition","scores","coverage","paired_splits","support","full_observed")
    with zipfile.ZipFile(path) as z:
        assert z.testzip() is None
        assert set(z.namelist())=={"receipt.json"}|{x+".csv" for x in members}
        r=json.loads(z.read("receipt.json"))
        d={n:pd.read_csv(io.BytesIO(z.read(n+".csv"))) for n in members}
    sp=r["species"]
    assert r["status"]=="COMPLETE" and r["aggregate_only"] is True and r["climate_core_filter"] is False
    assert (r["native"],r["introduced"])==COUNTS[sp]
    a,s,c,p,t,f=[d[n] for n in members]
    for q,keys in ((a,["reference","model","component","endpoint"]),(s,["target_range","reference","model_or_contrast","metric"]),(c,["fold","half","range_state","TDWG1"]),(p,["fold","half"]),(t,["range_state"]),(f,["endpoint"])):
        assert not set(q.columns)&{"latitude","longitude","obs_id","user_id","block","observer","cell"}
        assert not q.duplicated(keys).any() and set(q.species)=={sp}
    assert len(a)==4095 and len(s)==484 and len(p)==6 and len(t)==2
    assert set(a.status)==set(s.status) and len(set(a.status))==1
    assert set(a.paired_splits)==set(s.paired_splits)=={int(p.paired_common.sum())}
    assert (c.common_records<=c.records).all() and (c.common_observers<=c.observers).all()
    assert (c.common_mass<=c.base_mass+1e-10).all()
    for m in MODELS:
        for rg in RANGES:assert (c[m+"_support_"+rg]<=c.records).all()
        assert (c.common_records<=c[m+"_support_both"]).all()
    np.testing.assert_allclose(c.groupby(["fold","half","range_state"]).base_mass.sum(),1,atol=1e-10)
    for rg,n in zip(RANGES,COUNTS[sp]):
        v=c[c.range_state==rg];u=t[t.range_state==rg].iloc[0]
        assert v.records.sum()==u.all_records==n
        assert v.common_records.sum()==u.all_common_records
        assert v.loc[v.paired_common,"common_records"].sum()==u.paired_common_records
        assert v.loc[v.paired_common,"records"].sum()==u.paired_full_records
    status=a.status.iloc[0];err=0.
    if status!="insufficient_support":
        index=pd.MultiIndex.from_product([REFS,MODELS,COMPONENTS,ENDPOINTS],names=["reference","model","component","endpoint"])
        x=a.set_index(index.names).loc[index,"estimate"].to_numpy().reshape(3,5,7,39)
        assert np.isfinite(x).all()
        for u,v in [(x[:,:,0],x[:,:,2]+x[:,:,3]+x[:,:,4]),(x[:,:,1],x[:,:,3]+x[:,:,4]),(x[:,:,4],x[:,:,6]-x[:,:,5]),(x[2],(x[0]+x[1])/2),(x[:,0,3],np.zeros_like(x[:,0,3])),(x[...,:27]@MARG,x[...,27:36]),(x[...,:27].sum(-1),np.zeros(x.shape[:-1]))]:
            err=max(err,float(np.max(np.abs(u-v))))
            np.testing.assert_allclose(u,v,atol=1e-10)
        index=pd.MultiIndex.from_product([RANGES,RANGES,SCORE_MODELS,SCORE_NAMES],names=["target_range","reference","model_or_contrast","metric"])
        y=s.set_index(index.names).loc[index,"estimate"].to_numpy().reshape(2,2,11,11)
        assert np.isfinite(y).all() and (y[:,:,:5]>=-1e-12).all()
        for k,(i,j) in enumerate(CONTRASTS):
            err=max(err,float(np.max(np.abs(y[:,:,5+k]-(y[:,:,i]-y[:,:,j])))))
            np.testing.assert_allclose(y[:,:,5+k],y[:,:,i]-y[:,:,j],atol=1e-10)
        np.testing.assert_allclose(y[...,1],y[...,2:].mean(-1),atol=1e-10)
    else:
        assert a.estimate.isna().all() and s.estimate.isna().all()
    for q in (a,s):
        assert q.valid_bootstrap.nunique()==1
        if status=="conditional_pointwise":
            assert int(q.valid_bootstrap.iloc[0])>=380 and int(p.paired_common.sum())==6
            assert np.isfinite(q[["lo","hi"]].to_numpy()).all() and (q.lo<=q.hi).all()
        else:assert q[["lo","hi"]].isna().all().all()
    if len(f):
        assert len(f)==39 and set(f.endpoint)==set(ENDPOINTS)
        np.testing.assert_allclose(f.delta,f.introduced-f.native,atol=1e-10)
    return dict(species=sp,digest=digest,members=7,decomposition_rows=len(a),score_rows=len(s),coverage_rows=len(c),
                status=status,max_identity_error=err,paired_splits=int(p.paired_common.sum()),valid_bootstrap=int(a.valid_bootstrap.iloc[0]))

if __name__=="__main__":print(json.dumps(verify(sys.argv[1],sys.argv[2]),indent=2))
