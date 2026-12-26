"""R2 historical regional projection rerun at 1 and 5 degrees."""
import json,sys
from pathlib import Path
import gc
import numpy as np
import pandas as pd
from scipy.stats import norm
from axis_join import pair,read_axis
from analysis.v5 import part1_v143_v18_regional_covariance as P

def calculate(d,raw,mp,deg,mode):
    c,_=P.geo_aggregate(d,deg,P.EXTRA)
    z,_=P.standardise_cells(c,P.EXTRA)
    taxa=P.h.eligible_taxa(z);keys=[]
    for t,(key,g) in zip(taxa,z.groupby("accepted_key",sort=True),strict=True):
        assert t["taxon"]==str(key);keys.append(key)
        t["x"]=np.column_stack([t["x"],g[["_z6","_z7"]].to_numpy()])
        t["geo"]=g[["latitude","longitude"]].to_numpy()
    if mode=="historical_full":
        assert (len(taxa),len(z),int(c.n_photos.sum()))==P.EXPECTED[deg]
    beta,L,support=P.projection(taxa)
    if mode=="historical_full":
        ref=pd.read_csv(P.REF)
        ref=ref[(ref["sample"]=="all_cells")&(ref["scale"]=="within_pair")&(ref.degrees==deg)]
        for j,axis in enumerate(P.B.AXES):
            for k,trait in enumerate(P.TRAITS):
                expected=ref[(ref.axis==axis)&(ref.trait==trait)].beta
                assert len(expected)==1
                np.testing.assert_allclose(beta[j,k],expected.iloc[0],atol=1e-10,rtol=1e-9)
    lab=P.resolve(raw,keys,mp)
    cols=c[["accepted_key","_latcell","_loncell","n_photos"]].reset_index(drop=True)
    return beta,L,taxa,lab,cols

def main():
    root=Path("work/bio18_geo/private")
    source=root/"decoded/observations.csv.gz";receipt=source.parent/"measurement_receipt.json"
    d,_=P.load_source(source,receipt,P.EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    raw=pd.read_csv(source,dtype={"obs_id":str},usecols=["obs_id","accepted_key","taxon_name"],low_memory=False)
    old,new,coverage=pair(d,raw.loc[d.index,"obs_id"],read_axis(root/"axis"))
    print("R2_MATCH",json.dumps(coverage),flush=True)
    m=pd.read_csv(P.S.MAP)
    assert len(m)==174 and m.species.is_unique
    mp=dict(zip(m.species,m.scheme+":"+m.section))
    out=Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
    rows=[]
    for deg in (1,5):
        original,*_=calculate(d,raw,mp,deg,"historical_full")
        a,La,ta,lab,ca=calculate(old,raw,mp,deg,"legacy_matched")
        b,Lb,tb,lb,cb=calculate(new,raw,mp,deg,"axis_only_matched")
        assert ca.equals(cb) and np.array_equal(lab,lb)
        np.testing.assert_allclose(a[:,:2],b[:,:2],atol=1e-10,rtol=1e-9)
        for j,axis in enumerate(P.B.AXES):
            for k,trait in enumerate(P.TRAITS):
                rows.append(dict(degrees=deg,trait=trait,axis=axis,historical_full=float(original[j,k]),
                  legacy_matched=float(a[j,k]),axis_only_matched=float(b[j,k]),taxa=len(lab),cells=len(ca),records=int(ca.n_photos.sum())))
        frame=pd.DataFrame(rows)
        frame.to_csv(out/"r2_paired_point_estimates.csv",index=False)
        for beta,L,taxa,sections,mode in [(a,La,ta,lab,"legacy_matched"),(b,Lb,tb,lb,"axis_only_matched")]:
            k=P.TRAITS.index("outline")
            seed=20261208+10000*k
            inputs=[dict(z=np.column_stack([t["x"],t["y"][:,k]]),geo=t["geo"]) for t in taxa]
            T=P.H.prepare(inputs,sections,seed,P.H.M)
            theta,det,diag,variances,scale=P.H.estimate(T,True)
            good=bool(diag["converged"] and np.isfinite(theta).all() and np.isfinite(det["nugget"]))
            model=dict(degrees=deg,mode=mode,converged=good,diagnostics=diag,coefficients=[])
            if good:
                cv,_=P.projection_cov(T,L,theta,det["nugget"],seed)
                se=np.sqrt(np.maximum(np.diag(cv),0))
                for j,axis in enumerate(P.B.AXES):
                    delta=norm.ppf(.975)*se[j]
                    model["coefficients"].append(dict(axis=axis,beta=float(beta[j,k]),lo=float(beta[j,k]-delta),hi=float(beta[j,k]+delta)))
            (out/f"r2_outline_{deg}_{mode}.json").write_text(json.dumps(model,default=str)+"\n")
            print("R2_OUTLINE",json.dumps(model,default=str),flush=True)
            del T,inputs
            gc.collect()
    (out/"coverage.json").write_text(json.dumps(coverage)+"\n")
    print("R2_POINT_ESTIMATES",pd.DataFrame(rows).to_csv(index=False),flush=True)
if __name__=="__main__":main()
