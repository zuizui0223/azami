"""R1 response comparison on identical fitted design and fixed observations."""
import io,json,sys
from pathlib import Path
import numpy as np
import pandas as pd
from axis_join import pair,read_axis
from analysis.v5 import r1_measurement_support_validation as F
A,D,R=F.A,F.D,F.R

def fit(d,raw,reference,comparison,out=None):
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
    assert (len(d),k,len(i))==(157493,241,28920)
    cs=C[i,j].std()
    X[:,-1]=(C[i,j]-C[i,j].mean())/cs
    rows=[]
    for mass in [.95,.90,.99]:
        D.Q=mass
        Kde=[D.hdr(v[:,5:],.25) for v in z]
        jac,kde,ab,ba=np.array([D.trait_pair(Kde[u],Kde[v]) for u,v in zip(i,j)]).T
        np.testing.assert_allclose(kde.mean(),.3897985171194586,atol=1e-8)
        for metric,yy in [('kde',kde),('jaccard',jac),('smaller_in_larger',np.maximum(ab,ba)),('larger_in_smaller',np.minimum(ab,ba))]:
            if mass!=.95 and metric=='kde':continue
            y=(yy-yy.mean())/yy.std()
            o=A.fit(A.compress(X,y,i,j,k),K)
            point=float(o["beta"][-1])
            row=dict(mass=mass,metric=metric,pairs=len(i),mean=yy.mean(),median=np.median(yy),rank_corr_kde=pd.Series(yy).corr(pd.Series(kde),method='spearman'),beta=point,gate=bool(o['gate']),pp=90*point*yy.std()/cs)
            if mass==.95 and metric=='kde':
                np.testing.assert_allclose(point,.03779810420022913,atol=1e-7)
            if mass==.95 and o['gate']:
                vals=R.full_deletion(X,y,i,j,k,names,blocks,K,o)
                row.update(deletions=len(vals),valid=int(vals.valid.sum()))
                if vals.valid.all() and len(vals)>=A.MIN_BLOCKS:
                    lo,hi,_=R.ci(point,vals.beta)
                    row.update(beta_lo=lo,beta_hi=hi,pp_lo=90*lo*yy.std()/cs,pp_hi=90*hi*yy.std()/cs)
            rows.append(row)
            print('R1_VOLUME',row,flush=True)
            pd.DataFrame(rows).to_csv(out/'r1_comparison.csv',index=False)
    print('PASS R1',flush=True)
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
    fit(new,raw,mapping,'axis_only_matched',out)
if __name__=='__main__':main()
