"""Pinned R1 dyadic estimator; baseline and same-ID old/new contrast."""
import io,json,sys
from pathlib import Path
import numpy as np
import pandas as pd
from axis_join import pair,read_axis
from analysis.v5 import r1_measurement_support_validation as F
A,D,R=F.A,F.D,F.R

def fit(d,raw,reference,comparison):
    taxa,mu,sd=D.B.prepare(d,"photo_equal")
    z=[(q["z"]-mu)/sd for q in taxa]
    n=np.array([len(v) for v in z])
    keys=list(d.groupby("accepted_key",sort=True).groups)
    k=len(keys)
    lab=D.resolve(raw,keys,reference)
    blocks=np.array(["section:"+s if s!="unmapped" else "taxon:"+str(h) for h,s in enumerate(lab)])
    clim=[v[:,:5] for v in z]
    i,j=np.triu_indices(k,1)
    C,_,_=D.normalized(sum(D.climate_gram(clim,seed) for seed in D.SEEDS[:2])/2)
    G,rms=A.spatial_kernel(taxa)
    K=[np.eye(k),A.norm_kernel(G)]
    section=A.section_kernel(lab)
    if section is not None:K.append(section)
    X,names,_=A.design(n,i,j,C[i,j],rms[i,j],lab)
    Kde=[D.hdr(v[:,5:],.25) for v in z]
    yy=np.array([D.trait_pair(Kde[u],Kde[v])[F.METRICS.index("trait_density_overlap")] for u,v in zip(i,j)])
    cs,ys=float(C[i,j].std()),float(yy.std())
    assert cs>0 and ys>0
    X[:,-1]=(C[i,j]-C[i,j].mean())/cs
    y=(yy-yy.mean())/ys
    o=A.fit(A.compress(X,y,i,j,k),K)
    point=float(o["beta"][-1])
    row=dict(comparison=comparison,taxa=k,records=len(d),pairs=len(i),
             pp_per_point9=90*point*ys/cs,gate=bool(o["gate"]))
    if comparison=="historical_full":
        print("R1_HISTORICAL_GATE",json.dumps(row),flush=True)
        np.testing.assert_allclose(row["pp_per_point9"],90*0.051758321652732905,atol=.002,rtol=0)
        assert o["gate"], "R1_ARCHIVED_COVARIANCE_NOT_ADMISSIBLE"
    if o["gate"] and comparison!="historical_full":
        vals=R.full_deletion(X,y,i,j,k,names,blocks,K,o)
        row.update(deletion_fits=len(vals),valid_deletion_fits=int(vals.valid.sum()))
        if vals.valid.all() and len(vals)>=A.MIN_BLOCKS:
            lo,hi,_=R.ci(point,vals.beta)
            row.update(lo_pp=90*lo*ys/cs,hi_pp=90*hi*ys/cs)
    print("R1_AXIS",json.dumps(row),flush=True)
    return row

def main():
    root=Path("work/bio18_geo/private")
    source=root/"decoded/observations.csv.gz"; receipt=source.parent/"measurement_receipt.json"
    d,_=D.B.load_source(source,receipt,D.B.EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    raw=pd.read_csv(source,dtype={"obs_id":str},usecols=["obs_id","accepted_key","taxon_name"],low_memory=False)
    old,new,coverage=pair(d,raw.loc[d.index,"obs_id"],read_axis(root/"axis"))
    print("R1_MATCH",json.dumps(coverage),flush=True)
    table=pd.read_csv(D.S.MAP)
    assert len(table)==174 and table.species.is_unique
    mapping=dict(zip(table.species,table.scheme+":"+table.section))
    out=Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
    rows=[]
    for mode,frame in [("historical_full",d),("legacy_matched",old),("axis_only_matched",new)]:
        rows.append(fit(frame,raw,mapping,mode))
        pd.DataFrame(rows).to_csv(out/"r1_axis_overlap.csv",index=False)
    (out/"coverage.json").write_text(json.dumps(coverage)+"\n")
if __name__=="__main__":main()
