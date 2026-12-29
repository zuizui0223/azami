"""Paired old/new R1 global 3D KDE and adjusted dyadic covariance replay.
Run inside the pinned historical S1 checkout with PYTHONPATH pointing to it.
Only aggregate estimates are written, never taxa-level or observation records.
"""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from final_bridge import read_final,pair_final,S1
from analysis.v5 import r1_dyadic_refit as R
A,D,N=R.A,R.D,R.N

def fit(d,raw):
    taxa,mu,sd=D.B.prepare(d,"photo_equal")
    keys=list(d.groupby("accepted_key",sort=True).groups)
    z=[(t["z"]-mu)/sd for t in taxa];n=np.array([len(v) for v in z])
    k=len(taxa);assert k==len(keys) and k>=75
    tab=pd.read_csv(D.S.MAP)
    lab=D.resolve(raw,keys,dict(zip(tab.species,tab.scheme+":"+tab.section)))
    clim=[v[:,:5] for v in z]
    g1=D.climate_gram(clim,D.SEEDS[0]);g2=D.climate_gram(clim,D.SEEDS[1])
    C,_,_=D.normalized((g1+g2)/2);C1,_,_=D.normalized(g1);C2,_,_=D.normalized(g2)
    i,j=np.triu_indices(k,1)
    qa=D.validate_climate(clim,C);qa["bank_mean_abs"]=float(np.mean(abs(C1[i,j]-C2[i,j])))
    assert qa["rmse"]<=.03 and qa["bank_mean_abs"]<=.03
    hdr=[D.hdr(v[:,5:],.25) for v in z]
    ov=np.array([D.trait_pair(hdr[a],hdr[b])[1] for a,b in zip(i,j)])
    G,rms=A.spatial_kernel(taxa);S=A.section_kernel(lab)
    K=[np.eye(k),A.norm_kernel(G)]+([S] if S is not None else [])
    X,names,_=A.design(n,i,j,C[i,j],rms[i,j],lab)
    # Same scaling as the original global section/spatial model.
    y=A.scale(ov);o=A.fit(A.compress(X,y,i,j,k),K)
    assert o["gate"]
    point=float(o["beta"][-1])
    blocks=np.array(["section:"+s if s!="unmapped" else "taxon:"+str(h) for h,s in enumerate(lab)])
    dl=R.full_deletion(X,y,i,j,k,names,blocks,K,o)
    valid=int(dl.valid.sum())
    v=R.ci(point,dl.beta) if valid==len(dl) and valid>=A.MIN_BLOCKS else (np.nan,np.nan,np.nan)
    raw_scale=float(ov.std()/C[i,j].std())
    return dict(records=len(d),taxa=k,pairs=len(i),mean_overlap=float(ov.mean()),beta=point,lo=v[0],hi=v[1],
                raw_slope=point*raw_scale,contrast_0_to_09_pp=90*point*raw_scale,
                contrast_lo_pp=90*v[0]*raw_scale,contrast_hi_pp=90*v[1]*raw_scale,
                valid_deletions=valid,planned_deletions=len(dl),interval_gate=valid==len(dl) and valid>=A.MIN_BLOCKS)

def main(source,receipt,new,out):
    d,_=D.B.load_source(source,receipt,D.B.EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    raw=pd.read_csv(source,usecols=["obs_id","accepted_key","taxon_name"],dtype={"obs_id":str},low_memory=False)
    if "obs_id" not in d:
        np.testing.assert_array_equal(d.accepted_key.to_numpy(),raw.loc[d.index,"accepted_key"].to_numpy())
        d=d.assign(obs_id=raw.loc[d.index,"obs_id"].to_numpy())
    assert d.obs_id.is_unique
    old,shape,final,coverage=pair_final(d,read_final(new),S1,["accepted_key"])
    rows=[]
    for label,x in [("original_full",d),("original_matched",old),("outline_only_matched",shape),("final_matched",final)]:
        result=fit(x.drop(columns="obs_id"),raw)
        rows.append(dict(cohort=label,**result))
        print("R1",label,json.dumps(result),flush=True)
    out.mkdir(parents=True,exist_ok=False)
    pd.DataFrame(rows).to_csv(out/"global_density_refit.csv",index=False)
    (out/"coverage.json").write_text(json.dumps(coverage,indent=2))
    print("R1 paired aggregate output written")
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("source","receipt","new","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();main(a.source,a.receipt,a.new,a.out)
